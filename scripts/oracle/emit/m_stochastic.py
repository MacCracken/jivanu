"""tests/golden/stochastic.tsv and src/stochastic_data.cyr: stochastic.rs (M6 part 1), read from rust-old's text.

Rows (model written here: stochastic.rs's loops on Python's binary64 operators, the LCG and Poisson sampler from
model_rng.py, ln correctly rounded from MPFR):
- `gillespie_ssa` and `tau_leaping` (class C). A propensity is a closure in Rust and a callback in the port (ADR 005
  row 3), so a row names one of two families that the harness implements too: mass action, a_j = c_j·x_r1·x_r2·…
  (the rate, then times each reactant's population as an f64, left to right), or a constant vector of any length.
  Inputs: `v:n i:…` the initial populations; `v:r`, then per reaction `s:<id> v:k` and its k pairs `i:species
  i:change`; the family, `s:mass v:m` then per entry `f:c v:q i:reactant…`, or `s:const v:m f:…`; then `f:t_end
  i:max_events i:seed` (SSA) or `f:tau f:t_end i:seed`. Out: `v:rows`, each row `f:time v:n i:…`, or the error.
  Cases: the Rust tests' and benchmarks' runs; every refusal (t_end and tau not positive or not finite, no reaction,
  a species index at or past the species count up to usize::MAX, a propensity count that differs, a negative, NaN or
  infinite propensity — before any event and after some); max_events 0, 1 and usize::MAX; a total of +0 and of −0
  terms; populations at u64::MAX and changes of i64::MIN and i64::MAX (saturating); no species; three constructed
  seeds — the first uniform 0 (the 1e-15 clamp), the second 0 (a zero propensity first is never selected: the
  comparison is strict), and a subnormal total whose threshold rounds up to the total, so no running sum exceeds it
  and the last positive reaction is taken (the `rposition` fallback); tau-leaping's λ just below, at and above
  PTRS_THRESHOLD, λ subnormal, huge and +∞ (a draw of 0 or u64::MAX), firings × change saturating, the last leap
  shortened to t_end; and seeded networks of 1–4 species and 1–5 reactions.
- StochasticReaction's and StochasticState's JSON (ADR 007): every distinct reaction and some states written, and
  documents read around them (a species at 2^63, which bayan cannot hold, is an ADR 007 reader-limit row).
- M6 part 2 (ADR 006's SSA row): `stochastic::gillespie_ssa [final histogram]` and `growth::gillespie_birth_death
  [final histogram]` (class C): the final population of species 0 over 2,000 runs at seeds seed0 … seed0 + 1,999, in
  unit bins from 0 and one past the last. In: the network as above (or growth's `i:n0 f:b f:d`), then `f:t_end
  i:max_events i:seed0 i:runs i:bins` (growth's without max_events); out `v:bins+1` and the counts. Pure death (its
  final population exactly binomial), pure birth (negative binomial) and linear birth–death (Kendall's law): validate.py
  sets each against the exact distribution.
The data file holds the two structs' field names (datafile.py)."""
import math

import datafile as D
import golden as g
import model_growth
import model_json as J
import model_rng
import mpfr
import rustsrc
from m_growth import Ranges, hash_seed, nxt
from m_metabolism import struct_reads

INF = math.inf
NAN = math.nan
M64 = (1 << 64) - 1
I64_MIN, I64_MAX = -(1 << 63), (1 << 63) - 1
F64_MAX = g.from_bits(0x7FEFFFFFFFFFFFFF)
STRUCTS = [("StochasticReaction", "_JVN_STOCHASTIC_REACTION_FIELDS"),
           ("StochasticState", "_JVN_STOCHASTIC_STATE_FIELDS")]
ROW_LIMIT = 1800             # rows per trajectory: (2 + n_species) tokens each, within the harness's 8,448
# Constructed seeds (found by solving the LCG backwards; `emit` checks each reaches its branch):
SEED_U1_ZERO = 11395724510695511063          # the first uniform is 0: max(u1, 1e-15) takes 1e-15
SEED_U2_ZERO = 14670989603269293346          # the second uniform is 0: the threshold is 0
SEED_FALLBACK = 254403352861450016           # u1 = 1 − 2^-31, u2 ≥ 1 − 2^-21: threshold = total at 2^-1054


class Err(Exception):
    pass


def v_positive(x):
    if x != x or x in (INF, -INF) or not x > 0.0:
        raise Err()


# ── the model ──
# A reaction is (id, [(species, change)]); a family ("mass", [(c, [reactant, …])]) or ("const", [value, …]).

def validate_reactions(rxns, n):
    if not rxns:
        raise Err()
    for _, changes in rxns:
        for s, _ in changes:
            if s >= n:
                raise Err()


def propensities(fam, state):
    kind, entries = fam
    if kind == "const":
        return list(entries)
    out = []
    for c, reactants in entries:
        a = c
        for r in reactants:
            a = a * float(state[r])
        out.append(a)
    return out


def checked(fam, state, n_reactions):
    props = propensities(fam, state)
    if len(props) != n_reactions:
        raise Err()
    total = 0.0
    for p in props:
        if not (p >= 0.0 and math.isfinite(p)):
            raise Err()
        total += p
    return props, total


def apply(state, changes, firings):
    for s, ch in changes:
        if s < len(state):
            delta = min(abs(ch) * firings, M64)
            state[s] = min(state[s] + delta, M64) if ch >= 0 else max(state[s] - delta, 0)


def gillespie_ssa(initial, rxns, fam, t_end, max_events, seed, trace=None):
    v_positive(t_end)
    validate_reactions(rxns, len(initial))
    state = list(initial)
    t = 0.0
    rng = model_rng.Lcg(seed)
    traj = [(t, tuple(state))]
    i = 0
    while i < max_events:
        i += 1
        props, total = checked(fam, state, len(rxns))
        if total <= 0.0 or t >= t_end:
            break
        u1 = max(rng.next_f64(), 1e-15)
        t += -mpfr.log(u1) / total
        if t > t_end:
            break
        threshold = rng.next_f64() * total
        cumulative = 0.0
        selected = None
        for j, p in enumerate(props):
            cumulative += p
            if cumulative > threshold:
                selected = j
                break
        if selected is None:
            selected = next((j for j in range(len(props) - 1, -1, -1) if props[j] > 0.0), None)
            if trace is not None:
                trace.append(("fallback", selected))
        if trace is not None:
            trace.append((u1, threshold, selected))
        if selected is not None:
            apply(state, rxns[selected][1], 1)
        traj.append((t, tuple(state)))
        if len(traj) > ROW_LIMIT:
            raise ValueError("a trajectory past the harness's token budget")
    return traj


def tau_leaping(initial, rxns, fam, tau, t_end, seed):
    v_positive(tau)
    v_positive(t_end)
    validate_reactions(rxns, len(initial))
    state = list(initial)
    t = 0.0
    rng = model_rng.Lcg(seed)
    traj = [(t, tuple(state))]
    while t < t_end:
        props, _ = checked(fam, state, len(rxns))
        step = min(tau, t_end - t)
        firings = []
        for p in props:
            lam = p * step
            firings.append(rng.poisson(lam) if lam > 0.0 else 0)
        for (_, changes), k in zip(rxns, firings):
            if k > 0:
                apply(state, changes, k)
        t += step
        traj.append((t, tuple(state)))
        if len(traj) > ROW_LIMIT:
            raise ValueError("a trajectory past the harness's token budget")
    return traj


# ── the cases ──

BIRTH_DEATH = [("birth", [(0, 1)]), ("death", [(0, -1)])]
PREDATOR_PREY = [("prey_birth", [(0, 1)]), ("predation", [(0, -1), (1, 1)]), ("predator_death", [(1, -1)])]


def bd(b, d):
    """birth_death_propensity(b, d): [b·x0, d·x0]."""
    return ("mass", [(b, [0]), (d, [0])])


def ssa_cases(r):
    """(initial, reactions, family, t_end, max_events, seed)."""
    pp = ("mass", [(0.5, [0]), (0.01, [0, 1]), (0.3, [1])])
    out = [([10], BIRTH_DEATH, bd(1.0, 0.0), 1.0, 10000, 42), ([100], BIRTH_DEATH, bd(0.0, 1.0), 10.0, 100000, 42),
           ([50], BIRTH_DEATH, bd(0.5, 0.1), 2.0, 10000, 123), ([100, 20], PREDATOR_PREY, pp, 5.0, 100000, 42),
           ([10], [], ("const", []), 1.0, 100, 42), ([10], BIRTH_DEATH, ("const", [1.0, 1.0, 1.0]), 1.0, 100, 1),
           ([10], BIRTH_DEATH, ("const", [-1.0, 1.0]), 1.0, 100, 1),
           ([10], BIRTH_DEATH, ("const", [NAN, 1.0]), 1.0, 100, 1),
           ([1], [("bad", [(3, 1)])], ("const", [1.0]), 1.0, 10, 1),
           ([100], BIRTH_DEATH, bd(0.5, 0.1), 1.0, 100000, 42)]                      # the benchmark's run
    out += [([5], BIRTH_DEATH, ("mass", [(0.0, []), (1.0, [0])]), 10.0, 1000, seed) for seed in range(50)]
    out += [([100], BIRTH_DEATH, bd(0.0, 1.0), 1.0, 10000, seed) for seed in range(12)]
    for te in (0.0, -0.0, -1.0, NAN, INF, -INF, -5e-324):                                    # t_end refused
        out.append(([10], BIRTH_DEATH, bd(1.0, 1.0), te, 100, 1))
    out += [
        ([10], BIRTH_DEATH, bd(1.0, 1.0), 5e-324, 100, 1),              # t_end tiny: the first wait passes it
        ([10], BIRTH_DEATH, bd(1.0, 1.0), F64_MAX, 20, 1),
        ([10], BIRTH_DEATH, ("const", [NAN]), 1.0, 0, 1),                # max_events 0: no propensity call at all
        ([10], BIRTH_DEATH, bd(1.0, 1.0), 1.0, 0, 1), ([10], BIRTH_DEATH, bd(1.0, 1.0), 100.0, 1, 1),
        ([10], BIRTH_DEATH, bd(1.0, 1.0), 100.0, 2, 1), ([10], BIRTH_DEATH, bd(1.0, 1.0), 0.5, M64, 3),
        ([10], BIRTH_DEATH, ("const", [0.0, 0.0]), 1.0, 100, 1),         # a zero total: the initial row only
        ([10], BIRTH_DEATH, ("const", [1e308, 1e308]), 1.0, 5, 3),       # a total of +inf: waits of 0, threshold inf
                                                                          # or NaN, so the fallback every event
        ([10], BIRTH_DEATH, ("const", [0.0, -0.0]), 1.0, 100, 1),        # −0 passes `p >= 0.0`; the total is +0
        ([10], BIRTH_DEATH, ("const", [-0.0, 2.0]), 1.0, 100, 1),
        ([10], BIRTH_DEATH, ("const", [INF, 1.0]), 1.0, 100, 1),
        ([10], BIRTH_DEATH, ("const", [1.0, -INF]), 1.0, 100, 1),
        ([10], BIRTH_DEATH, ("const", [-5e-324, 1.0]), 1.0, 9, 1),
        ([10], BIRTH_DEATH, ("const", [1.0]), 1.0, 100, 1), ([10], BIRTH_DEATH, ("const", []), 1.0, 100, 1),
        ([10, 0], [("make", [(1, 1)]), ("poison", [(0, -1)])],          # valid at first (−1·0 = −0), then −1: an error
         ("mass", [(1.0, [0]), (-1.0, [1])]), 100.0, 100, 4),             # after rows were produced
        ([2], [("grow", [(0, 1)])], ("mass", [(1e307, [0, 0])]), 1.0, 100, 5),  # overflows to inf at x = 5
        ([M64 - 1], BIRTH_DEATH, ("mass", [(1e-19, [0]), (0.0, [0])]), 5.0, 50, 6),        # births saturate at 2^64 − 1
        ([5, M64], [("big_down", [(0, I64_MIN)]), ("big_up", [(1, I64_MAX), (0, I64_MAX)])],
         ("const", [1.0, 1.0]), 3.0, 20, 7),
        ([0], [("noop", []), ("dup", [(0, 2), (0, -1), (0, 0)])], ("const", [0.5, 0.5]), 4.0, 30, 8),
        ([], [("tick", [])], ("const", [2.0]), 3.0, 40, 9),             # no species: rows of the time only
        ([3], [("bad", [(1, 1)])], ("const", [1.0]), 1.0, 10, 1),        # species = n: refused
        ([3], [("ok", [(0, 1)]), ("bad", [(M64, -1)])], ("const", [1.0, 1.0]), 1.0, 10, 1),   # usize::MAX
        ([3], [("ok", [(2, -1)])], ("const", [1.0]), 1.0, 10, 1),
        ([7], BIRTH_DEATH, bd(1.0, 1.0), 1e6, 3, SEED_U1_ZERO),
        ([7], [("never", [(0, 5)]), ("death", [(0, -1)])], ("const", [0.0, 1.0]), 1e6, 2, SEED_U2_ZERO),
        ([7], [("never", [(0, 5)]), ("z", [(0, 9)]), ("death", [(0, -1)])], ("const", [0.0, 0.0, 1.0]), 1e6, 2,
         SEED_U2_ZERO),
        ([9], [("a", [(0, 1)]), ("b", [(0, -1)]), ("c", [(0, 100)])], ("const", [2.0 ** -1055, 2.0 ** -1055, 0.0]),
         F64_MAX, 5, SEED_FALLBACK),
    ]
    for _ in range(40):                                                   # seeded networks
        ns = 1 + r.rng.next_u64() % 4
        nr = 1 + r.rng.next_u64() % 5
        rxns, ents = [], []
        for j in range(nr):
            changes = [(r.rng.next_u64() % ns, int(r.rng.next_u64() % 5) - 2) for _ in range(r.rng.next_u64() % 3)]
            rxns.append((f"r{j}", changes))
            ents.append((r.draw(("z", 1e-3, 2.0)), [r.rng.next_u64() % ns for _ in range(r.rng.next_u64() % 3)]))
        init = [int(r.rng.next_u64() % 200) for _ in range(ns)]
        out.append((init, rxns, ("mass", ents), r.draw(("l", 0.05, 20.0)), int(r.rng.next_u64() % 300),
                    r.rng.next_u64()))
    return out


def tau_cases(r):
    """(initial, reactions, family, tau, t_end, seed)."""
    below = nxt(30.0, -1)
    out = [([100], BIRTH_DEATH, bd(0.5, 0.1), 0.01, 1.0, 42), ([100], BIRTH_DEATH, bd(0.0, 1.0), 0.01, 1.0, 42),
           ([100], BIRTH_DEATH, bd(0.5, 0.1), 0.1, 1.0, 42), ([10], BIRTH_DEATH, ("const", [1.0]), 0.1, 1.0, 1),
           ([1], [("bad", [(3, 1)])], ("const", [1.0]), 0.1, 1.0, 1),
           ([10], BIRTH_DEATH, ("const", [INF, 1.0]), 0.1, 1.0, 1),
           ([1_000_000], BIRTH_DEATH, bd(0.0, 1.0), 0.001, 1.0, 9), ([500], BIRTH_DEATH, bd(0.6, 0.4), 0.05, 2.0, 77),
           ([1_000_000], BIRTH_DEATH, bd(0.6, 0.5), 0.1, 1.0, 7)]                    # the benchmark's run
    for bad in (0.0, -0.0, -1.0, NAN, INF, -INF):                                       # tau, then t_end, refused
        out += [([10], BIRTH_DEATH, bd(1.0, 1.0), bad, 1.0, 1), ([10], BIRTH_DEATH, bd(1.0, 1.0), 0.1, bad, 1)]
    out += [
        ([10], [], ("const", []), 0.1, 1.0, 1),
        ([10], BIRTH_DEATH, ("const", [1.0, NAN]), 0.1, 1.0, 1),
        ([10], BIRTH_DEATH, ("const", [-1.0, 0.0]), 0.1, 1.0, 1),
        ([10], BIRTH_DEATH, ("const", [-0.0, 0.0]), 0.25, 1.0, 1),        # λ = 0 and −0: no draw, no firing
        ([10], BIRTH_DEATH, bd(1.0, 1.0), 0.3, 1.0, 2),                  # the last leap shortened to t_end − t
        ([10], BIRTH_DEATH, bd(1.0, 1.0), 2.0, 1.0, 2),                  # tau past t_end: one leap of t_end
        ([10], BIRTH_DEATH, bd(1.0, 1.0), 5e-324, 1e-322, 2),            # leaps of the smallest subnormal
        ([0], [("up", [(0, 1)])], ("const", [below]), 1.0, 1.0, 11),     # λ just below PTRS_THRESHOLD: Knuth
        ([0], [("up", [(0, 1)])], ("const", [30.0]), 1.0, 1.0, 11),      # at it: PTRS
        ([0], [("up", [(0, 1)])], ("const", [nxt(30.0)]), 1.0, 1.0, 11),
        ([0], [("up", [(0, 1)])], ("const", [5e-324]), 1.0, 3.0, 12),    # λ subnormal: a Knuth draw, 0 firings
        ([0], [("up", [(0, 1)])], ("const", [1e18]), 1.0, 2.0, 13),      # λ = 1e18: PTRS, k ≈ 1e18
        ([0], [("up", [(0, 3)])], ("const", [1e300]), 1.0, 1.0, 14),     # k past 2^64: u64::MAX, × 3 saturates
        ([5], [("up", [(0, 1)]), ("down", [(0, -1)])], ("const", [1e308, 1e308]), 10.0, 30.0, 15),   # λ = +∞
        ([M64 - 3, 4], [("flip", [(0, 2), (1, -3)])], ("const", [50.0]), 0.5, 2.0, 16),
        ([3], [("noop", []), ("down", [(0, I64_MIN)])], ("const", [1.0, 1.0]), 1.0, 3.0, 17),
        ([], [("tick", [])], ("const", [2.0]), 0.5, 2.0, 18),
        ([10, 0], [("make", [(1, 1)]), ("poison", [(0, -1)])], ("mass", [(1.0, [0]), (-1.0, [1])]), 0.5, 5.0, 19),
    ]
    for seed in range(20, 26):                                         # λ = +∞ draws 0 or u64::MAX, per uniform
        out.append(([5], [("up", [(0, 1)])], ("const", [1e308]), 10.0, 20.0, seed))
    for _ in range(30):
        ns = 1 + r.rng.next_u64() % 4
        nr = 1 + r.rng.next_u64() % 5
        rxns, ents = [], []
        for j in range(nr):
            changes = [(r.rng.next_u64() % ns, int(r.rng.next_u64() % 5) - 2) for _ in range(r.rng.next_u64() % 3)]
            rxns.append((f"r{j}", changes))
            ents.append((r.draw(("z", 1e-3, 5.0)), [r.rng.next_u64() % ns for _ in range(r.rng.next_u64() % 3)]))
        init = [int(r.rng.next_u64() % 10 ** (1 + r.rng.next_u64() % 6)) for _ in range(ns)]
        t_end = r.draw(("l", 0.1, 10.0))
        out.append((init, rxns, ("mass", ents), t_end / (1 + r.rng.next_u64() % 120), t_end, r.rng.next_u64()))
    return out


# ── the final-population histograms (M6 part 2) ──

RUNS = 2000
SSA_HIST = [([20], bd(0.0, 1.0), 1.0, 10000, 70000, 24), ([5], bd(0.5, 0.0), 1.0, 10000, 80000, 60),
            ([5], bd(0.6, 0.4), 2.0, 10000, 90000, 60)]
GROWTH_HIST = [(5, 0.6, 0.4, 2.0, 100000, 60), (20, 0.0, 1.0, 1.0, 110000, 24)]


def final_histogram(finals, bins):
    counts = [0] * (bins + 1)
    for n in finals:
        counts[min(n, bins)] += 1
    return counts


def histogram_rows(m):
    for initial, fam, t_end, max_events, seed0, bins in SSA_HIST:
        finals = [gillespie_ssa(initial, BIRTH_DEATH, fam, t_end, max_events, seed0 + k)[-1][1][0] for k in range(RUNS)]
        ins = toks_initial(initial) + toks_reactions(BIRTH_DEATH) + toks_family(fam) + [
            g.f(t_end), g.u(max_events), g.u(seed0), g.i(RUNS), g.i(bins)]
        m.row("stochastic::gillespie_ssa [final histogram]", "C", ins,
              [g.v(bins + 1)] + [g.i(x) for x in final_histogram(finals, bins)],
              brief=f"<{RUNS} runs from {initial[0]}, rates {fam[1][0][0]!r} and {fam[1][1][0]!r}, to {t_end!r}>")
    for n0, b, d, t_end, seed0, bins in GROWTH_HIST:
        finals = [model_growth.gillespie_birth_death(n0, b, d, t_end, seed0 + k)[-1][1] for k in range(RUNS)]
        m.row("growth::gillespie_birth_death [final histogram]", "C",
              [g.u(n0), g.f(b), g.f(d), g.f(t_end), g.u(seed0), g.i(RUNS), g.i(bins)],
              [g.v(bins + 1)] + [g.i(x) for x in final_histogram(finals, bins)],
              brief=f"<{RUNS} runs from {n0}, rates {b!r} and {d!r}, to {t_end!r}>")


# ── tokens ──

def toks_initial(initial):
    return [g.v(len(initial))] + [g.u(x) for x in initial]


def toks_reactions(rxns):
    out = [g.v(len(rxns))]
    for rid, changes in rxns:
        out += [g.s(rid), g.v(len(changes))]
        for s, ch in changes:
            out += [g.u(s), g.i(ch)]
    return out


def toks_family(fam):
    kind, entries = fam
    if kind == "const":
        return [g.s("const"), g.v(len(entries))] + [g.f(x) for x in entries]
    out = [g.s("mass"), g.v(len(entries))]
    for c, reactants in entries:
        out += [g.f(c), g.v(len(reactants))] + [g.u(x) for x in reactants]
    return out


def toks_traj(traj):
    out = [g.v(len(traj))]
    for t, pops in traj:
        out += [g.f(t), g.v(len(pops))] + [g.u(x) for x in pops]
    return out


def brief(fam, rxns, initial):
    return f"<{len(initial)} species, {len(rxns)} reactions, {fam[0]} propensities>"


def emit():
    m = g.Module("stochastic")
    states, reactions = [], []
    r = Ranges(hash_seed("stochastic::gillespie_ssa"))
    for initial, rxns, fam, t_end, max_events, seed in ssa_cases(r):
        ins = toks_initial(initial) + toks_reactions(rxns) + toks_family(fam) + [g.f(t_end), g.u(max_events), g.u(seed)]
        trace = []
        try:
            traj = gillespie_ssa(initial, rxns, fam, t_end, max_events, seed, trace)
            out = toks_traj(traj)
            states += traj[:2] + traj[-1:]
        except Err:
            out = [g.err("ComputationError")]
        if seed == SEED_FALLBACK and initial == [9]:
            assert trace[0] == ("fallback", 1), trace             # the constructed seed reaches the fallback
        if seed == SEED_U1_ZERO:
            assert trace[0][0] == 1e-15, trace                   # max(0, 1e-15)
        if seed == SEED_U2_ZERO:
            assert trace[0][1] == 0.0 and trace[0][2] == len(rxns) - 1, trace
        reactions += rxns
        m.row("stochastic::gillespie_ssa", "C", ins, out, brief=brief(fam, rxns, initial))
    r = Ranges(hash_seed("stochastic::tau_leaping"))
    for initial, rxns, fam, tau, t_end, seed in tau_cases(r):
        ins = toks_initial(initial) + toks_reactions(rxns) + toks_family(fam) + [g.f(tau), g.f(t_end), g.u(seed)]
        try:
            traj = tau_leaping(initial, rxns, fam, tau, t_end, seed)
            out = toks_traj(traj)
            states += traj[-1:]
        except Err:
            out = [g.err("ComputationError")]
        reactions += rxns
        m.row("stochastic::tau_leaping", "C", ins, out, brief=brief(fam, rxns, initial))
    json_rows(m, reactions, states)
    histogram_rows(m)
    data = D.header("stochastic", "stochastic.rs's structs' field names", "m_stochastic.py", enums=False)
    for name, var in STRUCTS:
        data += D.fields_section("stochastic", name, var, [f for f, _ in rustsrc.struct_fields("stochastic", name)])
    return m, {"src/stochastic_data.cyr": "\n".join(data)}


# ── JSON ──

def kind_of(ty):
    """A model_json kind from a field's Rust type text."""
    ty = ty.strip()
    if ty in ("u64", "usize"):
        return "u64"
    if ty in ("f64", "i64", "String"):
        return ty
    if ty.startswith("Vec<") and ty.endswith(">"):
        return ("vec", kind_of(ty[4:-1]))
    if ty.startswith("(") and ty.endswith(")"):
        return ("tuple", [kind_of(p) for p in split_top(ty[1:-1])])
    raise KeyError(ty)


def split_top(text):
    """`usize, i64` -> [usize, i64]: the comma-separated parts outside any <…> or (…)."""
    parts, depth, cur = [], 0, ""
    for ch in text:
        if ch in "<(":
            depth += 1
        elif ch in ">)":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
        else:
            cur += ch
    return parts + [cur]


def struct_kind(name):
    return ("struct", name, [(f, kind_of(ty)) for f, ty in rustsrc.struct_fields("stochastic", name)])


def reaction_toks(rxn):
    rid, changes = rxn
    return [g.s(rid), g.v(len(changes))] + [t for s, ch in changes for t in (g.u(s), g.i(ch))]


def state_toks(st):
    t, pops = st
    return [g.f(t), g.v(len(pops))] + [g.u(x) for x in pops]


def json_rows(m, reactions, states):
    rk, sk = struct_kind("StochasticReaction"), struct_kind("StochasticState")
    extra_r = [("", []), ("é \"quoted\" \\ \n\t\u0001 ☃ 𝄞", [(0, I64_MIN), (M64, I64_MAX)]), ("x", [(1 << 63, -1)])]
    seen = set()
    for rxn in reactions + extra_r:
        key = repr(rxn)
        if key not in seen:
            seen.add(key)
            rid, changes = rxn
            m.row("serde_json::to_string<StochasticReaction>", "A", reaction_toks(rxn),
                  [g.s(J.json_value(rk, (rid, [list(c) for c in changes])))])
    extra_s = [(NAN, [1]), (INF, []), (-INF, [0, M64]), (-0.0, [1 << 63]), (5e-324, [2, 3, 5, 7]), (1e21, [1]),
               (0.1, [])]
    seen = set()
    for st in extra_s + states:                                            # the edges first, then up to 120 in all
        key = repr((g.bits(st[0]), st[1]))
        if key not in seen and len(seen) < 120:
            seen.add(key)
            m.row("serde_json::to_string<StochasticState>", "A", state_toks(st),
                  [g.s(J.json_value(sk, (st[0], list(st[1]))))])
    rdocs = ['{"id":"birth","state_change":[[0,1]]}', '["birth",[[0,1]]]', '{"state_change":[[0,-1]],"id":"death"}',
             '{"id":"a","state_change":[]}', '{"id":"a","state_change":[[0,1],[1,-1],[2,0]]}',
             '{"id":"\\u00e9\\ud834\\udd1e","state_change":[[3,-9223372036854775808]]}',
             '{"id":"a","state_change":[[18446744073709551615,9223372036854775807]]}',
             '{"id":"a","state_change":[[9223372036854775807,1]]}',
             '{"id":"a","state_change":[[9223372036854775808,1]]}',
             '{"id":"a","state_change":[[0,9223372036854775808]]}',
             '{"id":"a","state_change":[[0,-9223372036854775809]]}',
             '{"id":"a","state_change":[[-1,1]]}', '{"id":"a","state_change":[[0,1.0]]}',
             '{"id":"a","state_change":[[0.0,1]]}', '{"id":"a","state_change":[[0]]}',
             '{"id":"a","state_change":[[0,1,2]]}', '{"id":"a","state_change":[{"0":0,"1":1}]}',
             '{"id":"a","state_change":[[0,null]]}', '{"id":"a","state_change":null}', '{"id":"a"}',
             '{"state_change":[]}', '{"id":1,"state_change":[]}', '{"id":null,"state_change":[]}',
             '{"id":"\\ud800","state_change":[]}', '{"id":"a","state_change":[],"extra":{"k":[1,2]}}',
             '{"id":"a","state_change":[],"id":"b"}', '{"id":"a","state_change":[],"z":1,"z":2}',
             '["a",[]]', '["a",[],1]', '["a"]', '[]', '{}', 'null', '"a"', ' { "id" : "a" , "state_change" : [ ] } ']
    struct_reads(m, "StochasticReaction", rk, rdocs, row="ADR 005 row 17")
    sdocs = ['{"time":1.5,"populations":[42,17]}', '[1.5,[42,17]]', '{"populations":[],"time":0}',
             '{"time":-0.0,"populations":[0]}', '{"time":1e308,"populations":[9223372036854775807]}',
             '{"time":1,"populations":[9223372036854775808]}', '{"time":1,"populations":[18446744073709551615]}',
             '{"time":1,"populations":[18446744073709551616]}', '{"time":1,"populations":[-1]}',
             '{"time":1,"populations":[1.0]}', '{"time":null,"populations":[]}', '{"time":1e400,"populations":[]}',
             '{"time":"1","populations":[]}', '{"time":1,"populations":null}', '{"time":1,"populations":[[1]]}',
             '{"time":1}', '{"populations":[]}', '{"time":1,"populations":[],"time":2}',
             '{"time":1,"populations":[],"x":[{"y":null}]}', '[1,[1],2]', '[1]', '[]', '{}', 'null', '[1,[]]']
    struct_reads(m, "StochasticState", sk, sdocs, row="ADR 005 row 17")
