"""tests/golden/metabolism.tsv and src/metabolism_data.cyr: metabolism.rs (M3 part 2a), read from rust-old's source text.

Rows (model written here: Rust's expressions in its grouping on Python's binary64 operators, mpfr.pow for powf):
- the kinetics, each over 200 seeded points, every special value in each argument in turn, and its edges:
  `michaelis_menten`, the three inhibitions, `lineweaver_burk` and `lineweaver_burk_line` (out `f:x f:y`) — class B;
  `hill_equation` and `emax_model` (the fraction 1/(1 + (K/S)^n), S <= 0 -> 0) — class C, (K/S)^n correctly rounded;
  each `E:ComputationError` from error.rs's validators;
- the ATP yields (`glycolysis_atp`, `oxidative_phosphorylation_atp`, `total_aerobic_atp`, `FermentationType::atp_yield`
  for every variant), read from their `const fn` bodies (class A);
- `MetabolicNetwork::from_reactions` over the Rust tests' and benches' networks, edge networks (no reactions, empty
  stoichiometries, repeated and cancelling entries, −0, NaN and ±inf coefficients, names that differ only in case or
  hold escapes) and 120 seeded ones: in `v:n` then each Reaction's tokens, out the metabolites and the matrix — class B
  (repeated entries add);
- `net_production`, `is_steady_state` and `net_atp` on those networks and on networks edited out of shape (a row short,
  long or missing, an extra row, every row too long), with fluxes of every length — class B (`dot` folds from −0.0);
- the enums (value -> name) and the JSON (ADR 007): each enum's variants written and read; every Reaction and
  MetabolicNetwork above written, and documents read in serde's forms and refusals. A ragged `s_matrix` reads in serde;
  the port refuses it (ADR 005 row 14: the matrix is one row-major buffer), as the row's note records.
Tokens: a Reaction is `s:id v:k` then `s:name f:coeff` per entry, then `i:reversible`; a MetabolicNetwork `v:n s:…`
(metabolites), `v:n` then each Reaction, `v:rows` then `v:len f:…` per row.
Part 2b: `flux_balance_analysis` (in the network, then the objective, lower and upper bounds as `v:n f:…`; out the
FbaResult `v:n f:… f:objective i:feasible`) and `flux_variability_analysis` (the same and `f:fraction`; out `v:n` then
`f:min f:max` per reaction), class B, on model_lp.py's transcription of lp.rs, over the Rust tests' and benches'
problems, networks built from probe 3's FBA-shaped family D and its infinite-bound family B (lp_grids.py), futile
cycles whose FVA directions are unbounded (±inf endpoints), and every refusal (lengths, shape, bounds, the objective, an
unbounded or infeasible FBA, the fraction, a threshold that is not finite); FbaResult's JSON. validate.py checks each
with a second wrapper on its own transcription of lp.rs and against exact rationals (ADR 006's FBA and FVA bounds).
The data file holds the two enums, the ATP yields and the structs' field names (datafile.py)."""
import math

import datafile as D
import golden as g
import lp_grids as L
import model_json as J
import model_lp
import mpfr
import rustsrc
from m_growth import SPECIAL, Ranges, bhava_inputs, hash_seed, nxt

INF = math.inf
NAN = math.nan
ENUMS = [("InhibitionType", "JVN_INHIBITION_TYPE", "JvnInhibitionType"),
         ("FermentationType", "JVN_FERMENTATION_TYPE", "JvnFermentationType")]
STRUCTS = [("Reaction", "_JVN_REACTION_FIELDS"), ("MetabolicNetwork", "_JVN_METABOLIC_NETWORK_FIELDS"),
           ("FbaResult", "_JVN_FBA_RESULT_FIELDS")]
ATP = ["glycolysis_atp", "oxidative_phosphorylation_atp", "total_aerobic_atp"]


class Err(Exception):
    """error.rs's ComputationError."""


class Fail(Exception):
    """Another JivanuError variant (SimulationFailed: an unbounded FBA, an infeasible one under FVA, lp.rs's iteration
    limit)."""

    def __init__(self, variant):
        super().__init__(variant)
        self.variant = variant


# ── error.rs's validators ──

def _finite(x):
    if x != x or x in (INF, -INF):
        raise Err()


def _pos(x):
    _finite(x)
    if not x > 0.0:
        raise Err()


def _nonneg(x):
    _finite(x)
    if not x >= 0.0:
        raise Err()


def fdiv(a, b):
    """IEEE a / b (Python raises on a zero divisor)."""
    if b == 0.0:
        if a != a or a == 0.0:
            return NAN
        return math.copysign(INF, a) * math.copysign(1.0, b)
    return a / b


# ── the kinetics ──

def michaelis_menten(s, v_max, k_m):
    _nonneg(s)
    _pos(v_max)
    _pos(k_m)
    return fdiv(v_max * s, k_m + s)


def lineweaver_burk(v, s):
    _pos(v)
    _pos(s)
    return (fdiv(1.0, s), fdiv(1.0, v))


def lineweaver_burk_line(v_max, k_m):
    _pos(v_max)
    _pos(k_m)
    return (fdiv(k_m, v_max), fdiv(1.0, v_max))


def _inhibition_args(s, v_max, k_m, inhibitor, k_i):
    _nonneg(s)
    _pos(v_max)
    _pos(k_m)
    _nonneg(inhibitor)
    _pos(k_i)


def competitive_inhibition(s, v_max, k_m, inhibitor, k_i):
    _inhibition_args(s, v_max, k_m, inhibitor, k_i)
    apparent_km = k_m * (1.0 + fdiv(inhibitor, k_i))
    return fdiv(v_max * s, apparent_km + s)


def uncompetitive_inhibition(s, v_max, k_m, inhibitor, k_i):
    _inhibition_args(s, v_max, k_m, inhibitor, k_i)
    alpha_prime = 1.0 + fdiv(inhibitor, k_i)
    return fdiv(v_max * s, k_m + s * alpha_prime)


def noncompetitive_inhibition(s, v_max, k_m, inhibitor, k_i):
    _inhibition_args(s, v_max, k_m, inhibitor, k_i)
    alpha = 1.0 + fdiv(inhibitor, k_i)
    return fdiv(v_max * s, (k_m + s) * alpha)


def hill_fraction(s, k, n):
    if s <= 0.0:
        return 0.0
    return fdiv(1.0, 1.0 + mpfr.pow(fdiv(k, s), n))


def hill_equation(s, v_max, k, n):
    _nonneg(s)
    _pos(v_max)
    _pos(k)
    _pos(n)
    return v_max * hill_fraction(s, k, n)


def emax_model(c, e_max, ec50, n):
    _nonneg(c)
    _pos(e_max)
    _pos(ec50)
    _pos(n)
    return e_max * hill_fraction(c, ec50, n)


# ── the network ──
# A Reaction is (id, [(name, coeff)], reversible); a MetabolicNetwork (metabolites, reactions, s_matrix).

def from_reactions(reactions):
    n_rxn = len(reactions)
    metabolites, s_matrix, index = [], [], {}
    for j, (_, stoich, _) in enumerate(reactions):
        for met, coeff in stoich:
            if met not in index:
                index[met] = len(metabolites)
                metabolites.append(met)
                s_matrix.append([0.0] * n_rxn)
            i = index[met]
            s_matrix[i][j] = s_matrix[i][j] + coeff
    return (metabolites, reactions, s_matrix)


def validate_shape(net):
    mets, rxns, s = net
    if len(s) != len(mets) or any(len(row) != len(rxns) for row in s):
        raise Err()


def check_fluxes(net, fluxes):
    if len(fluxes) != len(net[1]):
        raise Err()
    validate_shape(net)


def dot(a, b):
    acc = -0.0                      # Rust's f64 Sum folds from −0.0
    for x, y in zip(a, b):
        acc = acc + x * y
    return acc


def net_production(net, fluxes):
    check_fluxes(net, fluxes)
    return [dot(row, fluxes) for row in net[2]]


def is_steady_state(net, fluxes, tolerance):
    _nonneg(tolerance)
    check_fluxes(net, fluxes)
    return all(abs(dot(row, fluxes)) < tolerance for row in net[2])


def net_atp(net, fluxes, atp):
    check_fluxes(net, fluxes)
    mets, _, s = net
    if atp not in mets:
        return 0.0
    return dot(s[mets.index(atp)], fluxes)


# ── tokens and kinds ──

CANON_NAN = 0x7FF8000000000000


def F(x):
    """An f64 output token; a NaN as the canonical quiet NaN (an x86 host's arithmetic makes the negative default NaN,
    an aarch64 host's the positive one, and the corpus digests must not depend on the host: a NaN matches any NaN)."""
    return g.fb(CANON_NAN) if x != x else g.f(x)


def rust_kind(ty):
    """A Rust field type of metabolism.rs as a model_json kind."""
    ty = ty.strip()
    if ty in ("f64", "bool", "String"):
        return ty
    if ty == "Vec<Vec<f64>>":
        return "matrix"
    if ty.startswith("Vec<") and ty.endswith(">"):
        return ("vec", rust_kind(ty[4:-1]))
    if ty.startswith("(") and ty.endswith(")"):
        return ("tuple", [rust_kind(t) for t in ty[1:-1].split(",")])
    return ("struct", ty, [(f, rust_kind(t)) for f, t in rustsrc.struct_fields("metabolism", ty)])


def toks(kind, x):
    """The golden tokens of value x of `kind`."""
    if kind == "f64":
        return [F(x)]
    if kind == "bool":
        return [g.b(x)]
    if kind == "String":
        return [g.s(x)]
    if kind == "matrix":
        return [g.v(len(x))] + [t for row in x for t in toks(("vec", "f64"), row)]
    tag = kind[0]
    if tag == "vec":
        return [g.v(len(x))] + [t for e in x for t in toks(kind[1], e)]
    if tag in ("tuple", "struct"):
        ks = kind[1] if tag == "tuple" else [k for _, k in kind[2]]
        return [t for k, e in zip(ks, x) for t in toks(k, e)]
    raise KeyError(kind)


# ── the networks ──

def rxn(id_, stoich, rev=False):
    return (id_, list(stoich), rev)


def toy_network():
    return [rxn("glycolysis", [("Glucose", -1.0), ("Pyruvate", 2.0), ("ATP", 2.0)]),
            rxn("pyruvate_decarboxylation", [("Pyruvate", -1.0), ("AcetylCoA", 1.0), ("CO2", 1.0)])]


def linear_pathway():
    return [rxn("EX_A", [("A", 1.0)]), rxn("r1", [("A", -1.0), ("B", 1.0)]), rxn("r2", [("B", -1.0), ("C", 1.0)]),
            rxn("EX_C", [("C", -1.0)])]


def parallel_pathway():
    return [rxn("EX_A", [("A", 1.0)]), rxn("iso1", [("A", -1.0), ("B", 1.0)]), rxn("iso2", [("A", -1.0), ("B", 1.0)]),
            rxn("EX_B", [("B", -1.0)])]


def core_network():
    """benches/benchmarks.rs's synthetic 17-reaction core network."""
    rxns = [rxn("EX_glc", [("glc", 1.0)])]
    prev = "glc"
    for i in range(10):
        nxt_ = f"m{i}"
        rxns.append(rxn(f"r{i}", [(prev, -1.0), (nxt_, 1.0), ("atp", 2.0 if i % 3 == 0 else 0.0)]))
        prev = nxt_
    rxns += [rxn("bypass_2_5", [("m2", -1.0), ("m5", 1.0)]), rxn("bypass_4_8", [("m4", -1.0), ("m8", 1.0), ("atp", 1.0)]),
             rxn("EX_m3", [("m3", -1.0)]), rxn("EX_m6", [("m6", -1.0)]), rxn("biomass", [("m9", -1.0), ("atp", -3.0)]),
             rxn("ATPM", [("atp", -1.0)])]
    return rxns


def named_networks():
    """(name, reactions): the Rust tests' and benches' networks, then the edges."""
    return [
        ("toy", toy_network()),
        ("linear", linear_pathway()),
        ("closed", [rxn("r1", [("A", -1.0), ("B", 1.0)]), rxn("r2", [("B", -1.0), ("C", 1.0)])]),
        ("branch", [rxn("EX_A", [("A", 1.0)]), rxn("to_B", [("A", -1.0), ("B", 1.0), ("ATP", 1.0)]),
                    rxn("to_C", [("A", -1.0), ("C", 1.0), ("ATP", 2.0)]), rxn("EX_B", [("B", -1.0)]),
                    rxn("EX_C", [("C", -1.0)]), rxn("ATPM", [("ATP", -1.0)])]),
        ("reversible", [rxn("EX_A", [("A", -1.0)]), rxn("r1", [("A", -1.0), ("B", 1.0)]), rxn("EX_B", [("B", -1.0)])]),
        ("duplicate", [rxn("test", [("ATP", 2.0), ("ATP", 1.0)])]),
        ("single", [rxn("r1", [("A", -1.0)])]),
        ("parallel", parallel_pathway()),
        ("core", core_network()),
        ("bench_net", [rxn("r1", [("A", -1.0), ("B", 2.0), ("C", 1.0)]), rxn("r2", [("B", -1.0), ("D", 1.0)])]),
        ("reversible_flag", [rxn("test", [("A", -1.0), ("B", 1.0)], True)]),
        ("empty", []),
        ("no_entries", [rxn("r0", []), rxn("r1", [])]),
        ("cancel", [rxn("r0", [("A", 1.0), ("A", -1.0), ("B", -0.0)]), rxn("r1", [("A", -0.0), ("B", 0.5)])]),
        ("specials", [rxn("r0", [("A", INF), ("A", -INF), ("B", NAN)]), rxn("r1", [("B", 1e308), ("B", 1e308)]),
                      rxn("r2", [("C", 5e-324), ("C", -5e-324), ("D", -1e-300)])]),
        ("case", [rxn("r0", [("atp", 1.0), ("ATP", 2.0), ("Atp", 3.0)]), rxn("r1", [("ATP", -1.0), ("atp", 4.0)])]),
        ("names", [rxn("r\"0\"", [("", 1.0), ("é", 2.0), ("a\\b", 3.0), ("tab\there", 4.0)], True),
                   rxn("\u0001", [("\U0001F9EB", -1.0), ("", 0.25), ("nl\n", 1.5), ("é", -2.0)])]),
        ("wide", [rxn(f"r{j}", [(f"M{(j * 7) % 5}", float(j) - 2.5), (f"M{(j * 3 + 1) % 6}", 0.1 * j)])
                  for j in range(12)]),
    ]


COEFFS = [1.0, -1.0, 2.0, -2.0, 0.5, -0.5, 3.0, -3.0, 0.25]


def seeded_networks(count):
    r = g.XorShift64Star(hash_seed("metabolism::networks"))
    out = []
    for k in range(count):
        n_rxn = 1 + r.next_u64() % 10
        pool = 2 + r.next_u64() % 9
        rxns = []
        for j in range(n_rxn):
            n_st = r.next_u64() % 5
            st = []
            for _ in range(n_st):
                met = f"x{r.next_u64() % pool}"
                pick = r.next_u64() % 4
                c = COEFFS[r.next_u64() % len(COEFFS)] if pick else r.between(-10.0, 10.0)
                st.append((met, c))
            rxns.append(rxn(f"s{k}_{j}", st, r.next_u64() % 3 == 0))
        out.append((f"seeded{k}", rxns))
    return out


def edited(net):
    """Copies of a network edited out of shape (each refused by validate_shape): the first row one short (the Rust
    test), one long, a row missing, an extra row, every row one too long."""
    mets, rxns, s = net
    out = []
    if s:
        out.append((mets, rxns, [s[0][:-1]] + [list(r) for r in s[1:]]))
        out.append((mets, rxns, [s[0] + [1.0]] + [list(r) for r in s[1:]]))
        out.append((mets, rxns, [list(r) for r in s[:-1]]))
        out.append((mets, rxns, [r + [0.0] for r in s]))
    out.append((mets, rxns, [list(r) for r in s] + [[0.0] * len(rxns)]))
    return out


def flux_sets(r, net):
    n = len(net[1])
    rand = [r.between(-10.0, 10.0) for _ in range(n)]
    sets = [rand, [0.0] * n, [-0.0] * n, [1.0] * n, [float(j + 1) for j in range(n)]]
    if n:
        sets += [[NAN] + rand[1:], [INF] + [0.0] * (n - 1), [1e308] * n]
    sets += [rand[:-1] if n else [], rand + [1.0], []]
    return sets


def steady_fluxes(name):
    """Flux vectors at steady state for the textbook networks (S·v = 0)."""
    return {"linear": [[10.0, 10.0, 10.0, 10.0], [0.1, 0.1, 0.1, 0.1]], "parallel": [[2.0, 1.0, 1.0, 2.0]],
            "closed": [[0.0, 0.0]], "reversible": [[-8.0, 8.0, 8.0]],
            "branch": [[5.0, 0.0, 5.0, 0.0, 5.0, 10.0], [5.0, 5.0, 0.0, 5.0, 0.0, 5.0]]}.get(name, [])


TOLERANCES = [1e-10, 1e-9, 0.0, -0.0, 1.0, 1e300, -1e-10, INF, NAN, 5e-324]


# ── emission ──

KINETICS = {   # name -> (model, argument ranges, class)
    "michaelis_menten": (michaelis_menten, [("z", 1e-3, 1e4), ("l", 1e-3, 1e3), ("l", 1e-3, 1e3)], "B"),
    "competitive_inhibition": (competitive_inhibition, [("z", 1e-3, 1e4), ("l", 1e-3, 1e3), ("l", 1e-3, 1e3),
                                                        ("z", 1e-3, 1e3), ("l", 1e-3, 1e3)], "B"),
    "uncompetitive_inhibition": (uncompetitive_inhibition, [("z", 1e-3, 1e4), ("l", 1e-3, 1e3), ("l", 1e-3, 1e3),
                                                            ("z", 1e-3, 1e3), ("l", 1e-3, 1e3)], "B"),
    "noncompetitive_inhibition": (noncompetitive_inhibition, [("z", 1e-3, 1e4), ("l", 1e-3, 1e3), ("l", 1e-3, 1e3),
                                                              ("z", 1e-3, 1e3), ("l", 1e-3, 1e3)], "B"),
    "lineweaver_burk": (lineweaver_burk, [("l", 1e-3, 1e3), ("l", 1e-3, 1e4)], "B"),
    "lineweaver_burk_line": (lineweaver_burk_line, [("l", 1e-3, 1e3), ("l", 1e-3, 1e3)], "B"),
    "hill_equation": (hill_equation, [("z", 1e-3, 1e4), ("l", 1e-3, 1e3), ("l", 1e-3, 1e3), ("l", 0.1, 8.0)], "C"),
    "emax_model": (emax_model, [("z", 1e-3, 1e4), ("l", 1e-3, 1e3), ("l", 1e-3, 1e3), ("l", 0.1, 8.0)], "C"),
}
_INHIB_EDGES = [(1.0, 10.0, 1.0, 1.0, 1.0), (1.0, 10.0, 1.0, 0.0, 1.0), (2.0, 10.0, 1.0, 1.0, 1.0),
                (1e6, 100.0, 1.0, 10.0, 1.0), (1e6, 100.0, 1.0, 5.0, 5.0), (0.0, 1.0, 1.0, 1.0, 1.0),
                (-0.0, 1.0, 1.0, -0.0, 1.0), (1.0, 1.0, 1.0, 1e308, 1e-308), (1e308, 1e308, 1e308, 1e308, 5e-324),
                (5e-324, 5e-324, 5e-324, 5e-324, 1e308), (1e308, 1e308, 1.0, 0.0, 1.0), (1.0, 1.0, 1e-308, 1e308, 1.0)]
_HILL_EDGES = [(1.0, 10.0, 1.0, 1.0), (5.0, 10.0, 5.0, 3.0), (0.5, 10.0, 1.0, 1.0), (0.5, 10.0, 1.0, 4.0),
               (5.0, 100.0, 5.0, 2.0), (1e6, 100.0, 5.0, 2.0), (0.0, 100.0, 5.0, 2.0), (1e200, 1.0, 1.0, 4.0),
               (1e300, 2.0, 1.0, 3.0), (0.0, 1.0, 1.0, 0.5), (-0.0, 1.0, 1.0, 0.5), (3.0, 10.0, 2.0, 2.5),
               (5e-324, 1.0, 1.0, 1.0), (5e-324, 1.0, 1e308, 0.5), (1e308, 1.0, 5e-324, 0.5), (1.0, 1.0, 1e308, 1e308),
               (1.0, 1.0, 1e-308, 1e308), (1.0, 1e308, 2.0, 1023.0), (2.0, 1.0, 1.0, 1e-300), (nxt(1.0), 1.0, 1.0, 1e15),
               (1.0, 1.0, nxt(1.0), 1e16), (4.0, 3.0, 2.0, 0.5), (8.0, 1.0, 2.0, 1.0 / 3.0), (2.0, 1.0, 4.0, 1074.0)]
EDGES = {
    "michaelis_menten": [(1.0, 10.0, 1.0), (1000.0, 10.0, 1.0), (0.0, 10.0, 1.0), (5.0, 100.0, 5.0), (2.0, 10.0, 1.0),
                         (5.0, 10.0, 2.0), (-0.0, 1.0, 1.0), (1e308, 1e308, 1.0), (5e-324, 5e-324, 5e-324),
                         (1e308, 2.0, 1e308), (1.0, 1e-308, 1e308)],
    "competitive_inhibition": _INHIB_EDGES,
    "uncompetitive_inhibition": _INHIB_EDGES,
    "noncompetitive_inhibition": _INHIB_EDGES,
    "lineweaver_burk": [(5.0, 2.0), (1.0, 1.0), (3.0, 7.0), (5e-324, 5e-324), (1e308, 1e-308), (1.0 / 3.0, 0.1)],
    "lineweaver_burk_line": [(10.0, 2.0), (1.0, 1.0), (3.0, 7.0), (5e-324, 1e308), (1e-308, 1e308), (0.1, 1.0 / 3.0)],
    "hill_equation": _HILL_EDGES,
    "emax_model": _HILL_EDGES,
}


def kinetics_rows(m):
    for fn, (model, ranges, cls) in KINETICS.items():
        r = Ranges(hash_seed("metabolism::" + fn))
        base = [r.draw(s) for s in ranges]
        pts = [tuple(r.draw(s) for s in ranges) for _ in range(200)] + EDGES[fn] + bhava_inputs("metabolism::" + fn,
                                                                                                EDGES[fn])
        for j in range(len(ranges)):
            for b in SPECIAL:
                a = list(base)
                a[j] = g.from_bits(b)
                pts.append(tuple(a))
        for args in pts:
            try:
                v = model(*args)
                out = [F(x) for x in v] if isinstance(v, tuple) else [F(v)]
            except Err:
                out = [g.err("ComputationError")]
            m.row(f"metabolism::{fn}", cls, [g.f(x) for x in args], out)


def unit_docs(names):
    a, b = names[0], names[-1]
    return [J.json_str(v) for v in names] + [f'{{"{a}":null}}', f'" {a}"', J.json_str(a.lower()), J.json_str(a.upper()),
                                            '"Unknown"', f'{{"{a}":1}}', f'{{"{a}":null,"{b}":null}}', "0", "null",
                                            f'["{a}"]', f' {J.json_str(b)} ']


def reaction_docs(kind, reactions):
    out = []
    for id_, st, rev in reactions:
        text = J.json_value(kind, (id_, st, rev))
        stj = J.json_value(kind[2][1][1], st)
        idj, revj = J.json_str(id_), J.json_bool(rev)
        out += [text, f"[{idj},{stj},{revj}]", f'{{"reversible":{revj},"stoichiometry":{stj},"id":{idj}}}',
                f'{{"id":{idj},"stoichiometry":{stj},"reversible":{revj},"note":[1,{{"x":null}}]}}',
                f'{{"id":{idj},"stoichiometry":{stj}}}', f'{{"id":{idj},"stoichiometry":{stj},"reversible":{revj},'
                f'"id":{idj}}}', f'{{"id":{idj},"stoichiometry":{stj},"reversible":{"1" if rev else "0"}}}',
                f'{{"id":{idj},"stoichiometry":null,"reversible":{revj}}}', f'[{idj},{stj}]',
                f'[{idj},{stj},{revj},1]']
    out += ['{"id":"r","stoichiometry":[["A",-1],["B",2]],"reversible":false}',
            '{"id":"r","stoichiometry":[["A",-0]],"reversible":false}',
            '{"id":"r","stoichiometry":[["A",-0.0]],"reversible":false}',
            '{"id":"r","stoichiometry":[["A",1.0,2.0]],"reversible":false}',
            '{"id":"r","stoichiometry":[["A"]],"reversible":false}',
            '{"id":"r","stoichiometry":[{"0":"A","1":1.0}],"reversible":false}',
            '{"id":"r","stoichiometry":[[1.0,"A"]],"reversible":false}',
            '{"id":"r","stoichiometry":[["A",null]],"reversible":false}',
            '{"id":"r","stoichiometry":[["A",1e400]],"reversible":false}',
            '{"id":"r","stoichiometry":[["A",1e-400]],"reversible":false}',
            '{"id":"r","stoichiometry":[["A",18446744073709551616]],"reversible":false}',
            '{"id":"r","stoichiometry":[["A",9223372036854775807]],"reversible":false}',
            '{"id":"r","stoichiometry":[["A",-9223372036854775809]],"reversible":false}',
            '{"id":"r","stoichiometry":[["\\ud83e\\uddeb",1.5]],"reversible":true}',
            '{"id":"r","stoichiometry":[["\\ud83e",1.5]],"reversible":true}',
            '{"id":"\\u0041\\n","stoichiometry":[],"reversible":true}',
            '{"id":7,"stoichiometry":[],"reversible":true}', '{"id":"r","stoichiometry":{},"reversible":true}',
            '{"id":"r","stoichiometry":[],"reversible":null}', '{"id":"r","stoichiometry":[],"reversible":"true"}',
            '{"id":"r","stoichiometry":[],"reversible":true,"x":1,"x":2}',
            '{"id":"r","stoichiometry":[],"reversible":true}x', '{"id":"r","stoichiometry":[],"reversible":true,}',
            '["r",[],true]', '[]', '{}', 'null', '"r"']
    return out


def network_docs(kind, nets):
    out = []
    for mets, rxns, s in nets:
        text = J.json_value(kind, (mets, rxns, s))
        mj = J.json_value(kind[2][0][1], mets)
        rj = J.json_value(kind[2][1][1], rxns)
        sj = J.json_value("matrix", s)
        out += [text, f"[{mj},{rj},{sj}]", f'{{"s_matrix":{sj},"reactions":{rj},"metabolites":{mj}}}',
                f'{{"metabolites":{mj},"reactions":{rj}}}', f'{{"metabolites":{mj},"reactions":{rj},"s_matrix":{sj},'
                f'"extra":{{"s_matrix":[[1]]}}}}', f'{{"metabolites":{mj},"reactions":{rj},"s_matrix":{sj},'
                f'"metabolites":{mj}}}', f'{{"metabolites":{mj},"reactions":{rj},"s_matrix":null}}']
    out += ['{"metabolites":[],"reactions":[],"s_matrix":[]}', '{"metabolites":[],"reactions":[],"s_matrix":[[]]}',
            '{"metabolites":["A"],"reactions":[],"s_matrix":[[],[]]}',
            '{"metabolites":["A","B"],"reactions":[],"s_matrix":[[1.0,2.0],[3.0]]}',
            '{"metabolites":["A","B"],"reactions":[],"s_matrix":[[1.0],[2.0,3.0]]}',
            '{"metabolites":["A","B"],"reactions":[],"s_matrix":[[],[1]]}',
            '{"metabolites":["A"],"reactions":[],"s_matrix":[[1,-2,3e2]]}',
            '{"metabolites":["A"],"reactions":[],"s_matrix":[[-0]]}',
            '{"metabolites":["A"],"reactions":[],"s_matrix":[[null]]}',
            '{"metabolites":["A"],"reactions":[],"s_matrix":[1.0]}',
            '{"metabolites":[1],"reactions":[],"s_matrix":[]}',
            '{"metabolites":["A"],"reactions":[{"id":"r","stoichiometry":[["A",1.0]]}],"s_matrix":[[1.0]]}',
            '{"metabolites":["A"],"reactions":[["r",[["A",1.0]],false]],"s_matrix":[[1.0]]}',
            '{"metabolites":["A"],"reactions":{"id":"r"},"s_matrix":[[1.0]]}',
            '{"metabolites":["A"],"reactions":[],"s_matrix":[[1.0]],"s_matrix":[[1.0]]}',
            '{"metabolites":["A"],"reactions":[],"s_matrix":[[1.0]],"zz":[1,2],"zz":3}',
            '{"metabolites":["A"],"reactions":[],"s_matrix":[[9223372036854775808]]}',
            '[["A"],[],[[1.0]]]', '[["A"],[]]', '[]', '{}', 'null', '[[],[],[],[]]']
    return out


def emit():
    m = g.Module("metabolism")
    kinetics_rows(m)
    consts = rustsrc.const_fn_values("metabolism")
    for fn in ATP:
        m.row(f"metabolism::{fn}", "A", [], [g.i(consts[fn])], "a const fn's literal, read from the source")
    enums = {e: rustsrc.enum_variants("metabolism", e) for e, _, _ in ENUMS}
    for v in enums["FermentationType"]:
        m.row("FermentationType::atp_yield", "A", [g.e("FermentationType", v)], [g.i(consts["atp_yield"])])
    for e, _, _ in ENUMS:
        for k, v in enumerate(enums[e]):
            m.row(f"enum {e}", "A", [g.i(k)], [g.s(v)], "the value of each variant, in declaration order")
    network_rows(m)
    for e, _, _ in ENUMS:
        for v in enums[e]:
            m.row(f"serde_json::to_string<{e}>", "A", [g.e(e, v)], [g.s(J.json_str(v))])
        for doc in unit_docs(enums[e]):
            raw = doc.encode("utf-8")
            m.row(f"serde_json::from_slice<{e}>", "A", [g.sb(raw)],
                  [g.Tok(t, t) for t in J.read_unit(e, enums[e], raw)])
    json_rows(m)
    fba_rows(m)
    data = D.header("metabolism", "metabolism.rs's enums with their serde names, its ATP yields, its structs' field names",
                    "m_metabolism.py")
    for e, prefix, cyr in ENUMS:
        data += D.enum_section("metabolism", e, prefix, cyr, enums[e])
    data += ["# metabolism.rs's ATP yields: the literal body of each `const fn … -> u32`."]
    for fn in ATP + ["atp_yield"]:
        name = "FERMENTATION_ATP_YIELD" if fn == "atp_yield" else fn.upper()
        data.append(f"const _JVN_{name} = {consts[fn]};")
    data.append("")
    for name, var in STRUCTS:
        data += D.fields_section("metabolism", name, var, [f for f, _ in rustsrc.struct_fields("metabolism", name)])
    return m, {"src/metabolism_data.cyr": "\n".join(data)}


def all_networks():
    """(name, reactions, network): the named networks, then the seeded ones, each built by from_reactions."""
    return [(name, rx, from_reactions(rx)) for name, rx in named_networks() + seeded_networks(120)]


N_NAMED = len(named_networks())
SHAPES = ["the first row one short", "the first row one long", "the last row missing", "every row one long",
          "an extra row"]


def _call(f):
    """f()'s output tokens, or the error's E: token."""
    try:
        return f()
    except Err:
        return [g.err("ComputationError")]
    except Fail as e:
        return [g.err(e.variant)]


def network_rows(m):
    """from_reactions on every network; net_production, is_steady_state and net_atp on each (the named ones fully: every
    flux set, every tolerance on the steady and zero fluxes, five names; the seeded ones on a random flux vector, a
    short one and their first misshapen copy), and on each misshapen copy."""
    nk = rust_kind("MetabolicNetwork")
    rk = rust_kind("Reaction")
    nets = all_networks()
    for name, rx, net in nets:
        m.row("metabolism::MetabolicNetwork::from_reactions", "B", toks(("vec", rk), rx),
              toks(nk[2][0][1], net[0]) + toks("matrix", net[2]), brief=f"<network {name}>")
    r = g.XorShift64Star(hash_seed("metabolism::fluxes"))
    for k, (name, _, net) in enumerate(nets):
        named = k < N_NAMED
        sets = flux_sets(r, net)
        steady = steady_fluxes(name)
        cases = [(net, name, fl) for fl in (sets + steady if named else [sets[0], sets[-3]])]
        cases += [(e, f"{name}, {why}", sets[0]) for e, why in zip(edited(net), SHAPES if net[2] else SHAPES[-1:])
                  ][: None if named else 1]
        for nv, label, fl in cases:
            ins = toks(nk, nv) + toks(("vec", "f64"), fl)
            brief = f"<network {label}>, <{len(fl)} fluxes>"
            m.row("metabolism::MetabolicNetwork::net_production", "B", ins,
                  _call(lambda: toks(("vec", "f64"), net_production(nv, fl))), brief=brief)
            full = nv is net and (fl in steady or fl is sets[0] or fl is sets[1])
            for tol in (TOLERANCES if named and full else TOLERANCES[:1]):
                m.row("metabolism::MetabolicNetwork::is_steady_state", "B", ins + [g.f(tol)],
                      _call(lambda: [g.b(is_steady_state(nv, fl, tol))]), brief=f"{brief}, {g.rust_debug_f64(tol)}")
            last = nv[0][-1] if nv[0] else "x"
            names = ["ATP", "atp", "NADH", "", last] if nv is net and fl is sets[0] else [last if named else "ATP"]
            for atp in names:
                m.row("metabolism::MetabolicNetwork::net_atp", "B", ins + [g.s(atp)],
                      _call(lambda: [F(net_atp(nv, fl, atp))]), brief=f"{brief}, {atp!r}")


def json_rows(m):
    """Every distinct Reaction written; every network and its rectangular misshapen copies written (the port holds no
    ragged matrix: ADR 005 row 14); documents read around the named networks' first two reactions and around the
    named networks (and the first three's misshapen copies)."""
    nk = rust_kind("MetabolicNetwork")
    rk = rust_kind("Reaction")
    nets = all_networks()
    seen = set()
    for _, rx, _ in nets:
        for x in rx:
            key = repr(x)
            if key not in seen:
                seen.add(key)
                m.row("serde_json::to_string<Reaction>", "A", toks(rk, x), [g.s(J.json_value(rk, x))])
    for k, (name, _, net) in enumerate(nets):
        copies = [e for e in edited(net) if len({len(row) for row in e[2]}) <= 1] if k < N_NAMED else []
        for nv in [net] + copies:
            text = J.json_value(nk, nv)
            m.row("serde_json::to_string<MetabolicNetwork>", "A", toks(nk, nv), [g.s(text)],
                  brief=f"<network {name}{'' if nv is net else ', misshapen'}>")
    docs = reaction_docs(rk, [x for _, rx, _ in nets[:N_NAMED] for x in rx[:2]])
    struct_reads(m, "Reaction", rk, docs)
    docs = network_docs(nk, [net for _, _, net in nets[:N_NAMED]] + [e for _, _, net in nets[:3] for e in edited(net)])
    struct_reads(m, "MetabolicNetwork", nk, docs)


def struct_reads(m, name, kind, docs, row="ADR 005 row 14"):
    """Each document read as `kind`: serde's tokens, and where the port reads otherwise its tokens in the note under
    the ADR that decides it (bayan's limit, or `row`: the port's representation; resistance passes its own row)."""
    for doc in docs:
        raw = doc.encode("utf-8")
        want = J.read_kind(kind, raw)
        port = J.read_kind(kind, raw, port=True)
        extra = None
        if port != want:
            tag = "ADR 007 reader limit" if J.read_kind(kind, raw, port="bayan") != want else row
            extra = f"{tag}: the port reads " + " ".join(port)
        brief = None if len(raw) <= 120 else f"<{len(raw)}-byte document>"
        m.row(f"serde_json::from_slice<{name}>", "A", [g.sb(raw)], [g.Tok(t, t) for t in want], extra, brief)


# ── FBA and FVA (part 2b) ──

def rust_min(a, b):
    if b != b:
        return a
    if a != a:
        return b
    return a if a < b else b


def _lp(net, c, lb, ub, extra=None):
    res = model_lp.maximize(net[2], [0.0] * len(net[0]), lb, ub, c, extra)
    if res[0] == "Err":
        if res[1] == "ComputationError":
            raise Err()
        raise Fail(res[1])
    return res


def fba_problem(net, c, lb, ub):
    n = len(net[1])
    if len(c) != n or len(lb) != n or len(ub) != n:
        raise Err()
    validate_shape(net)


def fba(net, c, lb, ub):
    """flux_balance_analysis: (fluxes, objective_value, feasible), or raises."""
    fba_problem(net, c, lb, ub)
    res = _lp(net, c, lb, ub)
    if res[0] == "Optimal":
        return (res[1], dot(res[1], c), True)
    if res[0] == "Infeasible":
        v = [model_lp.rust_clamp(0.0, lo, hi) for lo, hi in zip(lb, ub)]
        return (v, dot(v, c), False)
    raise Fail("SimulationFailed")


def fva(net, c, lb, ub, fraction):
    """flux_variability_analysis: [(min, max)] per reaction, or raises."""
    _finite(fraction)
    if not (0.0 <= fraction <= 1.0):
        raise Err()
    fl, z, feasible = fba(net, c, lb, ub)
    if not feasible:
        raise Fail("SimulationFailed")
    threshold = z - (1.0 - fraction) * abs(z) - 1e-9 * (1.0 + abs(z))
    fba_problem(net, c, lb, ub)
    n = len(net[1])
    out = []
    for j in range(n):
        unit = [0.0] * n
        unit[j] = 1.0
        r = _lp(net, unit, lb, ub, (c, threshold))
        max_v = r[1][j] if r[0] == "Optimal" else (INF if r[0] == "Unbounded" else fl[j])
        unit[j] = -1.0
        r = _lp(net, unit, lb, ub, (c, threshold))
        min_v = r[1][j] if r[0] == "Optimal" else (-INF if r[0] == "Unbounded" else fl[j])
        out.append((rust_min(min_v, max_v), model_lp.rust_max(max_v, min_v)))
    return out


def network_of(rows):
    """A network whose matrix is `rows` (metabolites × reactions): each column a reaction over the metabolites it
    touches, rebuilt by from_reactions (a metabolite no reaction touches drops out, as it would in Rust)."""
    n = len(rows[0]) if rows else 0
    rxns = [rxn(f"r{j}", [(f"m{i}", row[j]) for i, row in enumerate(rows) if row[j] != 0.0]) for j in range(n)]
    return from_reactions(rxns)


def fba_inputs(net):
    """benches/benchmarks.rs's fba_inputs on the core network."""
    n = len(net[1])
    c, lb, ub = [0.0] * n, [0.0] * n, [1000.0] * n
    ub[0] = 10.0
    lb[n - 1] = 1.0
    c[n - 2] = 1.0
    return c, lb, ub


def cycle_network():
    """Uptake A (≤ 10), A ⇌ B through two irreversible reactions with no upper bound, secretion of B: a futile cycle,
    so FVA's directions through it are unbounded."""
    return from_reactions([rxn("EX_A", [("A", 1.0)]), rxn("r_ab", [("A", -1.0), ("B", 1.0)]),
                           rxn("r_ba", [("B", -1.0), ("A", 1.0)]), rxn("EX_B", [("B", -1.0)])])


def fba_problems():
    """(label, network, c, lb, ub) for FBA, and (label, network, c, lb, ub, fraction) for FVA."""
    named = {name: from_reactions(rx) for name, rx in named_networks()}
    lin, par, core = named["linear"], named["parallel"], named["core"]
    closed, branch, rev = named["closed"], named["branch"], named["reversible"]
    cyc = cycle_network()
    two = from_reactions([rxn("r1", [("A", -1.0), ("B", 1.0)]), rxn("r2", [("B", -1.0), ("C", 1.0)])])
    single = from_reactions([rxn("r1", [("A", -1.0)])])
    ce, lb_c, ub_c = fba_inputs(core)
    fbas = [
        ("linear", lin, [0.0, 0.0, 1.0, 0.0], [0.0] * 4, [10.0, 1000.0, 1000.0, 1000.0]),
        ("closed", closed, [0.0, 1.0], [0.0, 0.0], [10.0, 10.0]),
        ("branch", branch, [0.0] * 5 + [1.0], [0.0] * 6, [5.0] + [100.0] * 5),
        ("infeasible", lin, [0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 0.0, 5.0], [1.0, 10.0, 10.0, 10.0]),
        ("unbounded", lin, [0.0, 0.0, 1.0, 0.0], [0.0] * 4, [INF] * 4),
        ("inverted bounds", lin, [1.0] * 4, [0.0, 5.0, 0.0, 0.0], [1.0] * 4),
        ("NaN bound", lin, [1.0] * 4, [NAN, 0.0, 0.0, 0.0], [1.0] * 4),
        ("NaN upper", lin, [1.0] * 4, [0.0] * 4, [1.0, NAN, 1.0, 1.0]),
        ("+inf lower", lin, [1.0] * 4, [0.0, INF, 0.0, 0.0], [INF] * 4),
        ("-inf upper", lin, [1.0] * 4, [-INF, 0.0, 0.0, 0.0], [-INF, 1.0, 1.0, 1.0]),
        ("NaN objective", lin, [1.0, NAN, 0.0, 0.0], [0.0] * 4, [1.0] * 4),
        ("inf objective", lin, [1.0, INF, 0.0, 0.0], [0.0] * 4, [1.0] * 4),
        ("reversible", rev, [0.0, 1.0, 0.0], [-8.0, 0.0, 0.0], [1000.0] * 3),
        ("dimension mismatch", single, [1.0, 2.0], [0.0], [10.0]),
        ("short lower", lin, [1.0] * 4, [0.0] * 3, [1.0] * 4),
        ("short upper", lin, [1.0] * 4, [0.0] * 4, [1.0] * 5),
        ("core", core, ce, lb_c, ub_c),
        ("core, maintenance unmet", core, ce, lb_c[:-1] + [100.0], ub_c),
        ("parallel", par, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0, 100.0, 100.0, 100.0]),
        ("cycle", cyc, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0, INF, INF, INF]),
        ("cycle, maximised", cyc, [0.0, 1.0, 0.0, 0.0], [0.0] * 4, [10.0, INF, INF, INF]),
        ("negative optimum", lin, [-1.0, 0.0, 0.0, 0.0], [2.0, 0.0, 0.0, 0.0], [10.0] * 4),
        ("free, minimised", rev, [1.0, 0.0, 0.0], [-INF, 0.0, 0.0], [5.0, 10.0, 10.0]),
        ("−0 bounds", lin, [-0.0, 0.0, 1.0, -0.0], [-0.0] * 4, [3.0] * 4),
        ("no reactions", from_reactions([]), [], [], []),
        ("no metabolites", from_reactions([rxn("r0", []), rxn("r1", [])]), [1.0, -1.0], [-2.0, -3.0], [4.0, 5.0]),
        ("an infinite coefficient", from_reactions([rxn("r0", [("A", INF)]), rxn("r1", [("A", -1.0)])]),
         [1.0, 0.0], [0.0, 0.0], [1.0, 1.0]),
        ("an overflowing objective", lin, [0.0, 0.0, 1e308, 0.0], [0.0] * 4, [10.0] * 4),
        ("tenths", lin, [0.1, 0.2, 0.3, 0.0], [0.0] * 4, [0.7, 1000.0, 1000.0, 1000.0]),
    ]
    for e, why in zip(edited(lin), SHAPES):
        fbas.append((f"linear, {why}", e, [1.0] * 4, [0.0] * 4, [1.0] * 4))
    r = L.Lcg(3000 + ord("M"))
    for k in range(200):
        rows, _, lb, ub, c, _ = L.fam_d(r)
        fbas.append((f"family D {k}", network_of(rows), c, lb, ub))
    for k in range(150):
        rows, _, lb, ub, c, _ = L.fam_b(r)
        if rows:
            fbas.append((f"family B {k}", network_of(rows), c, lb, ub))
    fvas = [
        ("two reactions", two, [0.0, 1.0], [0.0, 0.0], [10.0, 10.0], 1.0),
        ("parallel", par, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0, 100.0, 100.0, 100.0], 1.0),
        ("parallel, half", par, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0, 100.0, 100.0, 100.0], 0.5),
        ("parallel, free", par, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0, 100.0, 100.0, 100.0], 0.0),
        ("parallel, 1.5", par, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0] * 4, 1.5),
        ("parallel, NaN", par, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0] * 4, NAN),
        ("parallel, −0", par, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0] * 4, -0.0),
        ("parallel, past 1", par, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0] * 4, nxt(1.0)),
        ("parallel, below 0", par, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0] * 4, -5e-324),
        ("parallel, inf", par, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0] * 4, INF),
        ("core 0.9", core, ce, lb_c, ub_c, 0.9),
        ("core 1", core, ce, lb_c, ub_c, 1.0),
        ("core 0.5", core, ce, lb_c, ub_c, 0.5),
        ("core 0", core, ce, lb_c, ub_c, 0.0),
        ("cycle", cyc, [0.0, 0.0, 0.0, 1.0], [0.0] * 4, [10.0, INF, INF, INF], 1.0),
        ("cycle, reversible", cyc, [0.0, 0.0, 0.0, 1.0], [0.0, -INF, 0.0, 0.0], [10.0, INF, 5.0, INF], 0.5),
        ("linear", lin, [0.0, 0.0, 1.0, 0.0], [0.0] * 4, [10.0, 1000.0, 1000.0, 1000.0], 1.0),
        ("negative optimum", lin, [-1.0, 0.0, 0.0, 0.0], [2.0, 0.0, 0.0, 0.0], [10.0] * 4, 0.5),
        ("zero optimum", closed, [0.0, 1.0], [0.0, 0.0], [10.0, 10.0], 0.25),
        ("infeasible", lin, [0.0, 0.0, 0.0, 1.0], [0.0, 0.0, 0.0, 5.0], [1.0, 10.0, 10.0, 10.0], 1.0),
        ("unbounded", lin, [0.0, 0.0, 1.0, 0.0], [0.0] * 4, [INF] * 4, 1.0),
        ("dimension mismatch", single, [1.0, 2.0], [0.0], [10.0], 1.0),
        ("an overflowing objective", lin, [0.0, 0.0, 1e308, 0.0], [0.0] * 4, [10.0] * 4, 1.0),
        ("an overflowing objective, half", lin, [0.0, 0.0, 1e308, 0.0], [0.0] * 4, [10.0] * 4, 0.5),
        ("branch", branch, [0.0] * 5 + [1.0], [0.0] * 6, [5.0] + [100.0] * 5, 0.75),
        ("reversible", rev, [0.0, 1.0, 0.0], [-8.0, 0.0, 0.0], [1000.0] * 3, 0.9),
        ("no reactions", from_reactions([]), [], [], [], 1.0),
        ("linear, a row short", edited(lin)[0], [1.0] * 4, [0.0] * 4, [1.0] * 4, 1.0),
    ]
    fractions = [0.0, 0.25, 0.5, 0.9, 1.0]
    r = L.Lcg(3000 + ord("V"))
    for k in range(80):
        rows, _, lb, ub, c, _ = L.fam_d(r)
        fvas.append((f"family D {k}", network_of(rows), c, lb, ub, fractions[k % 5]))
    for k in range(30):
        rows, _, lb, ub, c, _ = L.fam_b(r)
        if rows:
            fvas.append((f"family B {k}", network_of(rows), c, lb, ub, fractions[k % 5]))
    return fbas, fvas


def fba_rows(m):
    nk = rust_kind("MetabolicNetwork")
    rk = rust_kind("FbaResult")
    vk = rust_kind("Vec<(f64, f64)>")
    fk = ("vec", "f64")
    fbas, fvas = fba_problems()
    results = []
    for label, net, c, lb, ub in fbas:
        ins = toks(nk, net) + toks(fk, c) + toks(fk, lb) + toks(fk, ub)

        def run():
            res = fba(net, c, lb, ub)
            results.append(res)
            return toks(rk, res)
        m.row("metabolism::flux_balance_analysis", "B", ins, _call(run), brief=f"<{label}>")
    for label, net, c, lb, ub, frac in fvas:
        ins = toks(nk, net) + toks(fk, c) + toks(fk, lb) + toks(fk, ub) + [g.f(frac)]
        m.row("metabolism::flux_variability_analysis", "B", ins, _call(lambda: toks(vk, fva(net, c, lb, ub, frac))),
              brief=f"<{label}>, {g.rust_debug_f64(frac)}")
    seen = set()
    for res in results + [([], -0.0, False), ([1.0, 2.0], 5.0, True), ([NAN, -INF], INF, True),
                          ([0.1, -0.0, 1e300], NAN, False)]:
        key = repr(res)
        if key not in seen:
            seen.add(key)
            m.row("serde_json::to_string<FbaResult>", "A", toks(rk, res), [g.s(J.json_value(rk, res))],
                  brief="<an FbaResult>" if len(res[0]) > 6 else None)
    docs = []
    for res in [results[0], results[3], ([], -0.0, False), ([1.0, 2.0], 5.0, True)]:
        fl, obj, feas = J.json_value(rk[2][0][1], res[0]), J.json_f64(res[1]), J.json_bool(res[2])
        docs += [J.json_value(rk, res), f"[{fl},{obj},{feas}]", f'{{"feasible":{feas},"objective_value":{obj},'
                 f'"fluxes":{fl}}}', f'{{"fluxes":{fl},"objective_value":{obj}}}', f'{{"fluxes":{fl},'
                 f'"objective_value":{obj},"feasible":{feas},"fluxes":{fl}}}', f'{{"fluxes":{fl},'
                 f'"objective_value":{obj},"feasible":{feas},"x":[{{}}]}}', f'{{"fluxes":{fl},"objective_value":null,'
                 f'"feasible":{feas}}}', f'{{"fluxes":{fl},"objective_value":{obj},"feasible":1}}',
                 f'[{fl},{obj}]', f'[{fl},{obj},{feas},null]']
    docs += ['{"fluxes":[1,-2,3e0],"objective_value":7,"feasible":true}',
             '{"fluxes":[-0],"objective_value":-0,"feasible":true}',
             '{"fluxes":[1e400],"objective_value":1.0,"feasible":true}',
             '{"fluxes":[null],"objective_value":1.0,"feasible":true}',
             '{"fluxes":[],"objective_value":1e-400,"feasible":false}',
             '{"fluxes":[18446744073709551616],"objective_value":1.0,"feasible":true}',
             '{"fluxes":{},"objective_value":1.0,"feasible":true}', '{"fluxes":[],"objective_value":"1","feasible":true}',
             '{"fluxes":[],"objective_value":1.0,"feasible":true,"y":1,"y":2}', '[[],1.0,false]', '[]', '{}', 'null']
    struct_reads(m, "FbaResult", rk, docs)
