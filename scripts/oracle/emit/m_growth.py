"""tests/golden/growth.tsv and src/growth_data.cyr: growth.rs (M2 part 1a: the closed forms; part 1b: competition,
the n-strain step, the Gillespie birth–death and the structs' JSON).

Rows (`growth::<fn>`, inputs as `f:` in Rust's argument order, out `f:` or `E:<Variant>`): exponential_growth,
logistic_growth, doubling_time, monod_kinetics, chemostat_steady_state (out `f:x f:s`), baranyi_roberts, gompertz,
ratkowsky_temperature, cardinal_temperature, cardinal_ph, maintenance_substrate_rate, apparent_yield, tilman_r_star,
r_star_competition_winner (out `i:0|1`), cross_feeding_growth, multi_species_chemostat (in `v:n f:mu… v:m f:k… f:d`,
out `i:index f:r*`). Each over 200 seeded typical points, every special value in each argument in turn, and its
branch edges. Class B for the arithmetic-only functions, C where exp or ln is on the path (0 ulp, ADR 006). Model:
model_growth.py; validate.py's second model shares none of it.

`enum GrowthPhase` / `enum CompetitionOutcome` (value → name, class A), and GrowthPhase's JSON (ADR 007): written for
each variant, read from the string and map forms and serde's refusals. The data file holds both enums as
`enum JvnGrowthPhase` / `enum JvnCompetitionOutcome` with their serde names (a NUL-terminated blob, u16 offsets).

Part 1b rows: `growth::competition_outcome` (in the six CompetitionParams fields, out `e:CompetitionOutcome.<V>`);
`growth::competition_step` and `growth::competition_step[hisab]` (in n1 n2, the six parameters, dt; out `f:n1 f:n2`;
the `[hisab]` rows are the `hisab` build, one step of hisab 1.4.0's RK4 — the Cyrius `_rk4` twin, P6);
`growth::n_strain_competition_step` and its `[hisab]` rows (in `v:n f:…` populations, rates and capacities, then
alpha as `v:rows` and each row `v:len f:…`, then dt; out `v:n f:…`); `growth::gillespie_birth_death` (in `i:n0 f:b
f:d f:t_end i:seed`, out `v:events` then each event's `f:time i:population`; class C, ln on the path). The structs'
JSON (TwoStrainState, CompetitionParams, GillespieEvent) and CompetitionOutcome's: each written, then documents read
by serde's rules (the sequence form, reordered and unknown fields, whitespace; a missing, repeated, null or mistyped
field; u64 at and past 2⁶³ and `-0`, which ADR 007's reader limits map). The data file adds each struct's field names
(NUL-separated, Rust's declaration order) for the codecs."""
import math

import golden as g
import model_growth as G
import model_json as J
import mpfr
import rustsrc

SPECIAL = [0x0, 1 << 63, 0x3FF0000000000000, 0xBFF0000000000000, 0x1, 0x8000000000000001, 0x0010000000000000,
           0x7FEFFFFFFFFFFFFF, 0xFFEFFFFFFFFFFFFF, 0x7FF0000000000000, 0xFFF0000000000000, 0x7FF8000000000000,
           0xFFF8000000000000, 0x3E112E0BE826D695, 0xBE112E0BE826D695]
ENUMS = [("GrowthPhase", "JVN_GROWTH_PHASE", "JvnGrowthPhase"),
         ("CompetitionOutcome", "JVN_COMPETITION_OUTCOME", "JvnCompetitionOutcome")]
TRANSCENDENTAL = {"exponential_growth", "logistic_growth", "baranyi_roberts", "gompertz"}
N_TYPICAL = 200


def nxt(x, k=1):
    return g.from_bits(g.bits(x) + k)


class Ranges:
    """Seeded argument generators: ('u', lo, hi) uniform, ('l', lo, hi) log-uniform, ('z', lo, hi) log-uniform or 0."""

    def __init__(self, seed):
        self.rng = g.XorShift64Star(seed)

    def draw(self, spec):
        kind, lo, hi = spec
        if kind == "u":
            return self.rng.between(lo, hi)
        if kind == "z" and self.rng.next_u64() % 8 == 0:
            return 0.0
        return self.rng.log_between(lo, hi, mpfr.exp, mpfr.log)


FUNCS = {   # name -> (model, argument ranges)
    "exponential_growth": (G.exponential_growth, [("l", 1.0, 1e9), ("u", -2.0, 2.0), ("z", 1e-3, 400.0)]),
    "logistic_growth": (G.logistic_growth, [("l", 1.0, 1e6), ("u", -1.0, 2.0), ("l", 1.0, 1e9), ("z", 1e-3, 800.0)]),
    "doubling_time": (G.doubling_time, [("l", 1e-6, 1e3)]),
    "monod_kinetics": (G.monod_kinetics, [("z", 1e-4, 1e3), ("l", 0.01, 5.0), ("l", 1e-3, 100.0)]),
    "chemostat_steady_state": (G.chemostat_steady_state, [("l", 0.01, 2.0), ("l", 0.05, 3.0), ("l", 1e-3, 10.0),
                                                          ("z", 0.1, 100.0), ("l", 0.05, 1.0)]),
    "baranyi_roberts": (G.baranyi_roberts, [("l", 1.0, 1e4), ("l", 1e3, 1e10), ("l", 0.01, 3.0), ("z", 0.1, 20.0),
                                            ("z", 0.1, 100.0)]),
    "gompertz": (G.gompertz, [("l", 1.0, 1e4), ("l", 1e5, 1e10), ("l", 0.01, 3.0), ("z", 0.1, 20.0),
                              ("z", 0.1, 100.0)]),
    "ratkowsky_temperature": (G.ratkowsky_temperature, [("l", 1e-3, 1.0), ("u", -20.0, 60.0), ("u", -10.0, 15.0)]),
    "cardinal_temperature": (G.cardinal_temperature, [("u", -10.0, 60.0), ("u", -5.0, 15.0), ("u", 20.0, 39.0),
                                                      ("u", 40.0, 60.0)]),
    "cardinal_ph": (G.cardinal_ph, [("u", 2.0, 11.0), ("u", 2.0, 5.0), ("u", 5.5, 8.0), ("u", 8.5, 11.0)]),
    "maintenance_substrate_rate": (G.maintenance_substrate_rate, [("z", 1e-3, 3.0), ("l", 0.01, 1.0),
                                                                  ("z", 1e-3, 0.5)]),
    "apparent_yield": (G.apparent_yield, [("l", 1e-3, 3.0), ("l", 0.01, 1.0), ("z", 1e-3, 0.5)]),
    "tilman_r_star": (G.tilman_r_star, [("l", 0.05, 3.0), ("l", 1e-3, 10.0), ("l", 0.01, 3.0)]),
    "r_star_competition_winner": (G.r_star_competition_winner, [("l", 0.3, 3.0), ("l", 1e-3, 10.0), ("l", 0.3, 3.0),
                                                                ("l", 1e-3, 10.0), ("l", 0.01, 0.3)]),
    "cross_feeding_growth": (G.cross_feeding_growth, [("z", 1.0, 1e9), ("z", 1e-3, 2.0), ("z", 1e-4, 1.0),
                                                      ("l", 0.01, 3.0), ("l", 1e-3, 10.0)]),
}
EDGES = {
    "exponential_growth": [(100.0, G.LN_2, 1.0), (100.0, 0.5, 0.0), (1.0, 710.0, 1.0), (1e300, 1.0, 10.0),
                           (1.0, -800.0, 1.0), (5e-324, -1.0, 0.0), (1.0, -0.0, 5.0), (1.0, 0.0, -0.0)],
    "logistic_growth": [(10.0, 0.5, 1000.0, 100.0), (100.0, 0.5, 1000.0, 0.0), (1000.0, 0.5, 1000.0, 3.0),
                        (2000.0, 0.5, 1000.0, 3.0), (1.0, -1.0, 1e300, 800.0), (5e-324, 1.0, 1e308, 1.0),
                        (1.0, 1000.0, 1.0, 1000.0), (1.0, -0.0, 10.0, -0.0)],
    "doubling_time": [(G.LN_2,), (0.693,), (5e-324,), (1.7976931348623157e308,)],
    "monod_kinetics": [(1000.0, 0.5, 1.0), (1.0, 0.5, 1.0), (0.0, 0.5, 1.0), (-0.0, 0.5, 1.0), (3.0, 2.0, 3.0),
                       (1.7976931348623157e308, 1.0, 1.7976931348623157e308)],
    "chemostat_steady_state": [(0.2, 0.5, 0.1, 10.0, 0.5), (0.6, 0.5, 0.1, 10.0, 0.5), (0.5, 0.5, 0.1, 10.0, 0.5),
                               (0.49, 0.5, 0.1, 0.0, 0.5), (0.499999, 0.5, 10.0, 1.0, 0.5),
                               (nxt(0.5, -1), 0.5, 1.0, 1.0, 1.0)],
    "baranyi_roberts": [(100.0, 1e9, 1.0, 2.0, 1.0), (100.0, 1e9, 1.0, 2.0, 5.0), (100.0, 1e6, 1.0, 1.0, 100.0),
                        (100.0, 1e6, 1.0, 2.0, 2.0), (100.0, 1e6, 1.0, 2.0, nxt(2.0)), (100.0, 50.0, 1.0, 0.0, 3.0),
                        (100.0, 100.0, 1.0, 0.0, 3.0), (100.0, 1e6, 1.0, -0.0, 0.0)],
    "gompertz": [(100.0, 1e9, 0.5, 10.0, 0.0), (100.0, 1e6, 1.0, 1.0, 0.0), (100.0, 1e6, 1.0, 1.0, 10.0),
                 (100.0, 1e6, 1.0, 1.0, 100.0), (100.0, 100.0, 1.0, 1.0, 1.0), (100.0, 50.0, 1.0, 1.0, 1.0),
                 (100.0, nxt(100.0), 1.0, 1.0, 1.0), (1e3, 1e9, 0.8, 2.0, 2.0 + mpfr.log(1e6) / (0.8 * G.E))],
    "ratkowsky_temperature": [(0.04, 0.0, 5.0), (0.04, 37.0, 5.0), (0.04, 5.0, 5.0), (0.04, nxt(5.0), 5.0),
                              (1e200, 1e200, -1e200), (0.04, -0.0, 0.0)],
    "cardinal_temperature": [(37.0, 5.0, 37.0, 45.0), (5.0, 5.0, 37.0, 45.0), (45.0, 5.0, 37.0, 45.0),
                             (37.0, 37.0, 5.0, 45.0), (37.0, 5.0, 45.0, 45.0), (37.0, 5.0, 5.0, 45.0),
                             (nxt(5.0), 5.0, 37.0, 45.0), (nxt(45.0, -1), 5.0, 37.0, 45.0), (20.0, 5.0, 37.0, 45.0),
                             (1e300, -1e300, 0.0, 1.7976931348623157e308)],
    "cardinal_ph": [(7.0, 4.0, 7.0, 9.0), (4.0, 4.0, 7.0, 9.0), (9.0, 4.0, 7.0, 9.0), (7.0, 7.0, 4.0, 9.0),
                    (7.0, 4.0, 9.0, 9.0), (nxt(4.0), 4.0, 7.0, 9.0), (nxt(9.0, -1), 4.0, 7.0, 9.0),
                    (7.000000005, 7.0, 7.00000001, 7.00000002), (7.0000000001, 7.0, 7.0000000002, 7.0000000003),
                    (nxt(7.0), 7.0, nxt(7.0, 2), nxt(7.0, 3))],
    "maintenance_substrate_rate": [(0.5, 0.5, 0.1), (0.0, 0.5, 0.1), (-0.0, 0.5, 0.0)],
    "apparent_yield": [(0.5, 0.4, 0.0), (0.5, 0.4, 0.1), (5e-324, 1.0, 1.7976931348623157e308)],
    "tilman_r_star": [(1.0, 0.5, 0.2), (0.5, 0.5, 0.6), (0.5, 0.5, 0.5), (1.0, 1e300, nxt(1.0, -1)),
                      (nxt(1.0), 1e300, 1.0)],
    "r_star_competition_winner": [(1.0, 0.1, 1.0, 0.5, 0.2), (1.0, 0.5, 1.0, 0.5, 0.2), (0.1, 0.5, 1.0, 0.5, 0.2),
                                  (1.0, 0.5, 0.1, 0.5, 0.2), (1.0, 0.5, 1.0, 0.1, 0.2)],
    "cross_feeding_growth": [(0.0, 0.5, 0.1, 1.0, 0.5), (1000.0, 0.5, 0.1, 1.0, 0.5), (1e308, 10.0, 1.0, 1.0, 1.0),
                             (-0.0, 0.5, 0.1, 1.0, 0.5)],
}
MULTI = [([1.0, 1.0, 1.0], [0.5, 0.1, 0.3], 0.2), ([], [], 0.2), ([1.0], [], 0.2), ([1.0, 2.0], [0.5], 0.2),
         ([1.0], [0.5], 0.2), ([1.0, 1.0], [0.5, 0.5], 0.2), ([1.0, 0.1, 1.0], [0.5, 0.5, 0.1], 0.2),
         ([1.0, 1.0], [0.5, -0.5], 0.2), ([nxt(1.0), nxt(1.0)], [1e300, 1e300], 1.0),
         ([nxt(1.0), 2.0], [1e300, 0.5], 1.0), ([2.0, 3.0], [0.5, 0.4], -0.0), ([2.0, 3.0], [0.5, 0.4], math.nan),
         ([2.0, math.inf], [0.5, 0.4], 1.0)]


def call(fn, args):
    """(output tokens, class) of one call."""
    model = FUNCS[fn][0] if fn in FUNCS else G.multi_species_chemostat
    try:
        r = model(*args)
    except G.Err as e:
        return [g.err(e.variant)]
    if fn == "chemostat_steady_state":
        return [g.f(r[0]), g.f(r[1])]
    if fn == "r_star_competition_winner":
        return [g.b(r)]
    if fn == "multi_species_chemostat":
        return [g.i(r[0]), g.f(r[1])]
    return [g.f(r)]


STRUCTS = [("TwoStrainState", "_JVN_TWO_STRAIN_STATE_FIELDS"), ("CompetitionParams", "_JVN_COMPETITION_PARAMS_FIELDS"),
           ("GillespieEvent", "_JVN_GILLESPIE_EVENT_FIELDS")]


def struct_fields(name):
    """[(field, Rust type)] of `pub struct <name>` in growth.rs, in declaration order."""
    lines = rustsrc.library_lines(rustsrc.SRC / "growth.rs")
    k = lines.index(next(l for l in lines if l.startswith(f"pub struct {name} {{")))
    out = []
    for l in lines[k + 1:]:
        if l.startswith("}"):
            return out
        s = l.strip()
        if s.startswith("pub "):
            f, ty = s[4:].rstrip(",").split(": ")
            out.append((f, ty))
    raise ValueError(name)


def data_file(enums):
    out = [
        "# jivanu — growth data: growth.rs's enums with their serde names",
        "#",
        "# GENERATED from jivanu 1.1.0's source (rust-old/src/growth.rs, the functional spec, read as text) by",
        "# scripts/oracle/gen.py (emit/m_growth.py). Do not edit. Checked by validate.py (every name against the source),",
        "# probe_tables.py (every cell, compiled) and the parity harness (tests/golden/growth.tsv).",
        "#",
        "# Each enum (public; ADR 005 row 6) is `enum Jvn<Enum>` with members JVN_<ENUM>_<VARIANT> in declaration order,",
        "# explicit and append-only (Rust's derived Ord is this order), JVN_<ENUM>_COUNT, and the serde variant names as",
        "# a NUL-terminated blob with u16 offsets (for the JSON codecs).",
        "",
    ]
    for enum, prefix, cyr in ENUMS:
        vs = enums[enum]
        out.append(f"# growth::{enum}: {len(vs)} variants.")
        out.append(f"enum {cyr} {{")
        out += [f"    {prefix}_{_snake(v)} = {k};" for k, v in enumerate(vs)]
        out += ["}", "", f"const {prefix}_COUNT = {len(vs)};", ""]
        out += _blob(f"_{prefix}_VARIANT", vs, f"{enum}'s serde variant names")
    for name, var in STRUCTS:
        fields = [f for f, _ in struct_fields(name)]
        data = [b for f in fields for b in list(f.encode("ascii")) + [0]]
        out.append(f"# growth::{name}'s field names, NUL-separated in declaration order: {', '.join(fields)}.")
        out.append(f"var {var}: u8[{len(data)}] = {{")
        for f in fields:
            out.append(f"    {', '.join(str(b) for b in list(f.encode('ascii')) + [0])},  # {f}")
        out += ["};", ""]
    return "\n".join(out)


def _snake(name):
    return "".join(("_" + ch if ch.isupper() and k else ch.upper()) for k, ch in enumerate(name)).upper()


def _blob(var, names, label):
    offs, data, lines = [], [], []
    for n in names:
        offs.append(len(data))
        bs = list(n.encode("ascii")) + [0]
        data += bs
        lines.append(f"    {', '.join(str(b) for b in bs)},  # {n}")
    src = [f"# {label}:", f"# the offset of each row's C string in {var}_BYTES.", f"var {var}_OFF: u16[{len(offs)}] = {{"]
    src += [f"    {o},  # {n}" for o, n in zip(offs, names)]
    src += ["};", "", f"# {label}: each row's C string, NUL-terminated.", f"var {var}_BYTES: u8[{len(data)}] = {{"]
    return src + lines + ["};", ""]


UNIT_DOCS = ['"Lag"', '{"Lag":null}', ' { "Death" : null } ', '"L\\u0061g"', '"lag"', '"LAG"', '"NoSuchPhase"', '""',
             '{"Lag":1}', '{"Lag":null,"Death":null}', '{}', '["Lag"]', '0', '3', 'null', '"Lag" x', '"Lag',
             '{"Lag":"null"}', '{"Exponential":null} ', '"Stationary"', '"Death"', '"Exponential"']


def emit():
    m = g.Module("growth")
    for fn, (model, ranges) in FUNCS.items():
        cls = "C" if fn in TRANSCENDENTAL else ("A" if fn == "r_star_competition_winner" else "B")
        name = f"growth::{fn}"
        r = Ranges(hash_seed(fn))
        base = [r.draw(s) for s in ranges]
        pts = [tuple(r.draw(s) for s in ranges) for _ in range(N_TYPICAL)] + EDGES[fn]
        for j in range(len(ranges)):
            for b in SPECIAL:
                args = list(base)
                args[j] = g.from_bits(b)
                pts.append(tuple(args))
        for args in pts:
            m.row(name, cls, [g.f(x) for x in args], call(fn, args))
    for mu, k, d in MULTI + multi_seeded():
        ins = [g.v(len(mu))] + [g.f(x) for x in mu] + [g.v(len(k))] + [g.f(x) for x in k] + [g.f(d)]
        m.row("growth::multi_species_chemostat", "B", ins, call("multi_species_chemostat", (mu, k, d)))
    enums = {e: rustsrc.enum_variants("growth", e) for e, _, _ in ENUMS}
    for e, _, _ in ENUMS:
        for k, v in enumerate(enums[e]):
            m.row(f"enum {e}", "A", [g.i(k)], [g.s(v)], "the value of each variant, in declaration order")
    phases = enums["GrowthPhase"]
    for v in phases:
        m.row("serde_json::to_string<GrowthPhase>", "A", [g.e("GrowthPhase", v)], [g.s(J.json_str(v))])
    for doc in UNIT_DOCS:
        raw = doc.encode("utf-8")
        want = J.read_unit("GrowthPhase", phases, raw)
        m.row("serde_json::from_slice<GrowthPhase>", "A", [g.sb(raw)], [g.Tok(t, t) for t in want])
    part_1b(m, enums)
    return m, {"src/growth_data.cyr": data_file(enums)}


def multi_seeded():
    r = Ranges(0x4A56474D554C5431)
    out = []
    for _ in range(60):
        n = 1 + r.rng.next_u64() % 6
        mu = [r.draw(("l", 0.2, 3.0)) for _ in range(n)]
        k = [r.draw(("l", 1e-3, 10.0)) for _ in range(n)]
        out.append((mu, k, r.draw(("l", 0.01, 0.25))))
    return out


def hash_seed(text):
    """A seed from a function's name (FNV-1a), so adding a function never moves another's points."""
    h = 0xCBF29CE484222325
    for c in text.encode("ascii"):
        h = ((h ^ c) * 0x100000001B3) & ((1 << 64) - 1)
    return h


# ── part 1b ──

KIND = {"f64": "f64", "u64": "u64"}
COMP_RANGES = [("z", 1e-2, 1e4), ("z", 1e-2, 1e4), ("l", 0.01, 2.0), ("l", 0.01, 2.0), ("l", 1.0, 1e4),
               ("l", 1.0, 1e4), ("z", 1e-3, 2.0), ("z", 1e-3, 2.0), ("l", 1e-3, 1.0)]
COMP_EDGES = [(10.0, 10.0, 0.5, 0.4, 1000.0, 800.0, 0.5, 0.5, 0.1), (1000.0, 0.0, 0.5, 0.4, 1000.0, 800.0, 0.5, 0.5, 0.1),
              (100.0, 50.0, 0.5, 0.4, 1000.0, 800.0, 0.6, 0.3, 0.1), (100.0, 100.0, 0.5, 0.4, 1000.0, 800.0, 0.5, 1.5, 0.01),
              (0.0, 0.0, 0.5, 0.4, 1000.0, 800.0, 0.5, 0.5, 0.1), (5000.0, 5000.0, 2.0, 2.0, 10.0, 10.0, 2.0, 2.0, 10.0),
              (-0.0, 1.0, 0.5, 0.4, 1000.0, 800.0, 0.5, 0.5, 0.1), (1e300, 1e300, 1.0, 1.0, 1e-300, 1e-300, 1.0, 1.0, 1.0)]


def comp_out(args, rk4):
    try:
        a, b = G.competition_step(*args, rk4=rk4)
    except G.Err as e:
        return [g.err(e.variant)]
    return [g.f(a), g.f(b)]


def n_strain_inputs(pops, rates, caps, alpha, dt):
    ins = [g.v(len(pops))] + [g.f(x) for x in pops] + [g.v(len(rates))] + [g.f(x) for x in rates]
    ins += [g.v(len(caps))] + [g.f(x) for x in caps] + [g.v(len(alpha))]
    for row in alpha:
        ins += [g.v(len(row))] + [g.f(x) for x in row]
    return ins + [g.f(dt)]


def n_strain_cases(r):
    out = [([100.0], [0.5], [1000.0], [[1.0]], 0.1),
           ([100.0, 50.0], [0.5, 0.4], [1000.0, 800.0], [[1.0, 0.6], [0.3, 1.0]], 0.1),
           ([100.0, 100.0, 100.0], [0.5, 0.4, 0.3], [1000.0, 800.0, 600.0],
            [[1.0, 0.5, 0.3], [0.4, 1.0, 0.2], [0.3, 0.3, 1.0]], 0.1),
           ([100.0, 50.0], [0.5], [1000.0, 800.0], [[1.0, 0.5], [0.5, 1.0]], 0.1),
           ([100.0, 50.0], [0.5, 0.4], [1000.0, 800.0], [[1.0, 0.5], [0.5]], 0.1),
           ([100.0, 50.0], [0.5, 0.4], [1000.0, 800.0], [[1.0, 0.5]], 0.1),
           ([100.0, 50.0], [0.5, 0.4], [1000.0], [[1.0, 0.5], [0.5, 1.0]], 0.1),
           ([100.0, 50.0], [0.5, 0.4], [1000.0, 800.0], [[1.0, 0.5, 0.1], [0.5, 1.0, 0.1]], 0.1),
           ([], [], [], [], 0.1), ([], [], [], [], 0.0),
           ([100.0, 80.0, 60.0, 40.0, 20.0], [0.5, 0.45, 0.4, 0.35, 0.3], [1000.0, 900.0, 800.0, 700.0, 600.0],
            [[1.0 if i == j else 0.3 for j in range(5)] for i in range(5)], 0.1),
           ([10.0], [0.5], [500.0], [[1.0]], 0.05), ([0.0, 0.0], [1.0, 1.0], [1.0, 1.0], [[1.0, 1.0], [1.0, 1.0]], 1.0),
           ([1e300, 1e300], [1.0, 1.0], [1e-300, 1e-300], [[1.0, 1.0], [1.0, 1.0]], 1.0)]
    base = ([100.0, 50.0], [0.5, 0.4], [1000.0, 800.0], [[1.0, 0.6], [0.3, 1.0]], 0.1)
    for b in SPECIAL:
        x = g.from_bits(b)
        out.append(([x, 50.0], base[1], base[2], base[3], 0.1))
        out.append((base[0], [0.5, x], base[2], base[3], 0.1))
        out.append((base[0], base[1], [x, 800.0], base[3], 0.1))
        out.append((base[0], base[1], base[2], [[1.0, 0.6], [x, 1.0]], 0.1))
        out.append((base[0], base[1], base[2], base[3], x))
    for _ in range(120):
        n = 1 + r.rng.next_u64() % 6
        pops = [r.draw(("z", 1.0, 1e4)) for _ in range(n)]
        rates = [r.draw(("l", 0.01, 2.0)) for _ in range(n)]
        caps = [r.draw(("l", 1.0, 1e4)) for _ in range(n)]
        alpha = [[1.0 if i == j else r.draw(("z", 1e-3, 2.0)) for j in range(n)] for i in range(n)]
        out.append((pops, rates, caps, alpha, r.draw(("l", 1e-3, 1.0))))
    return out


GILLESPIE = [(10, 1.0, 0.0, 1.0, 42), (100, 0.0, 1.0, 10.0, 42), (5, 0.0, 10.0, 10.0, 42), (50, 0.5, 0.1, 2.0, 123),
             (50, 0.5, 0.1, 5.0, 1), (50, 0.5, 0.1, 5.0, 999), (0, 1.0, 0.5, 1.0, 42), (100, 0.5, 0.1, 5.0, 42),
             (100, 0.5, 0.1, 1.0, 42), (1, 0.0, 0.0, 1.0, 7), (3, 0.0, 0.0, 5.0, 7), (1, 1.0, 1.0, 50.0, 0),
             ((1 << 64) - 1, 1.0, 0.0, 1e-17, 42), ((1 << 64) - 1, 0.0, 1.0, 1e-17, 3), ((1 << 63) + 5, 0.3, 0.7, 2e-17, 9),
             (100, 1e308, 1e308, 1.0, 11), (10, 5e-324, 0.0, 1.0, 13), (20, 2.0, 2.0, 1.0, (1 << 64) - 1),
             (10, -1.0, 0.1, 1.0, 1), (10, 0.1, -1.0, 1.0, 1), (10, 0.1, 0.1, 0.0, 1), (10, 0.1, 0.1, -1.0, 1),
             (10, math.nan, 0.1, 1.0, 1), (10, 0.1, math.inf, 1.0, 1), (10, 0.1, 0.1, math.inf, 1), (10, 0.1, 0.1, math.nan, 1),
             (10, -0.0, 0.1, 1.0, 1), (10, 0.1, 0.1, 5e-324, 1)]


def gillespie_rows(m):
    r = Ranges(0x4A56474753504931)
    cases = list(GILLESPIE)
    for _ in range(40):
        n0 = r.rng.next_u64() % 200
        b = r.draw(("z", 0.01, 2.0))
        d = r.draw(("z", 0.01, 2.0))
        cases.append((n0, b, d, r.draw(("l", 0.01, 3.0)), r.rng.next_u64()))
    for n0, b, d, te, seed in cases:
        ins = [g.u(n0), g.f(b), g.f(d), g.f(te), g.u(seed)]
        try:
            ev = G.gillespie_birth_death(n0, b, d, te, seed)
        except G.Err as e:
            m.row("growth::gillespie_birth_death", "C", ins, [g.err(e.variant)])
            continue
        if len(ev) > 2000:
            raise ValueError(f"gillespie {ins[0].wire}…: {len(ev)} events, past the harness's token budget")
        out = [g.v(len(ev))]
        for tm, pop in ev:
            out += [g.f(tm), g.u(pop)]
        m.row("growth::gillespie_birth_death", "C", ins, out)


def struct_rows(m, name, fields, values_list, docs):
    for vals in values_list:
        m.row(f"serde_json::to_string<{name}>", "A", [g.f(v) if k == "f64" else g.u(v) for (_, k), v in zip(fields, vals)],
              [g.s(J.json_struct(fields, vals))])
    for doc in docs:
        raw = doc.encode("utf-8")
        want = J.read_struct(fields, raw)
        port = J.read_struct(fields, raw, port=True)
        extra = None if port == want else "ADR 007 reader limit: the port reads " + " ".join(port)
        m.row(f"serde_json::from_slice<{name}>", "A", [g.sb(raw)], [g.Tok(t, t) for t in want], extra)


def struct_docs(fields, vals):
    """Documents of one value: as written, and serde's forms and refusals around it."""
    body = [f"{J.json_str(f)}:{J.json_f64(v) if k == 'f64' else J.json_u64(v)}" for (f, k), v in zip(fields, vals)]
    seq = "[" + ",".join(b.split(":", 1)[1] for b in body) + "]"
    return ["{" + ",".join(body) + "}", seq, "{" + ",".join(reversed(body)) + "}",
            "{" + ",".join(body + ['"zz":{"a":[1,null,"x"]}']) + "}", " { " + " , ".join(body) + " } ",
            "{" + ",".join(body[:-1]) + "}", "{" + ",".join(body + body[:1]) + "}",
            "{" + ",".join(body + ['"zz":1', '"zz":2']) + "}",
            "{" + ",".join([f'{J.json_str(fields[0][0])}:null'] + body[1:]) + "}",
            "{" + ",".join([f'{J.json_str(fields[0][0])}:"1"'] + body[1:]) + "}",
            "{" + ",".join(body) + ",}", "[" + seq[1:-1].rsplit(",", 1)[0] + "]", seq[:-1] + ",1]", "null", "[]", "{}"]


def part_1b(m, enums):
    r = Ranges(0x4A56474D434F4D50)
    co = [tuple(r.draw(s) for s in COMP_RANGES[2:8]) for _ in range(200)]
    co += [(0.5, 0.4, 1000.0, 800.0, 0.5, 0.5), (0.5, 0.4, 1000.0, 800.0, 0.5, 1.5), (0.5, 0.4, 1000.0, 800.0, 2.0, 0.5),
           (0.5, 0.4, 1000.0, 800.0, 2.0, 1.5), (0.5, 0.4, 1000.0, 800.0, 1.25, 0.8), (math.nan, -1.0, 1.0, 1.0, 0.5, 0.5)]
    base = co[0]
    for j in range(6):
        for b in SPECIAL:
            a = list(base)
            a[j] = g.from_bits(b)
            co.append(tuple(a))
    for args in co:
        try:
            out = [g.e("CompetitionOutcome", G.competition_outcome(*args))]
        except G.Err as e:
            out = [g.err(e.variant)]
        m.row("growth::competition_outcome", "A", [g.f(x) for x in args], out)
    cs = [tuple(r.draw(s) for s in COMP_RANGES) for _ in range(200)] + COMP_EDGES
    base = cs[0]
    for j in range(9):
        for b in SPECIAL:
            a = list(base)
            a[j] = g.from_bits(b)
            cs.append(tuple(a))
    for rk4, name in ((False, "growth::competition_step"), (True, "growth::competition_step[hisab]")):
        for args in cs:
            m.row(name, "B", [g.f(x) for x in args], comp_out(args, rk4))
    for rk4, name in ((False, "growth::n_strain_competition_step"), (True, "growth::n_strain_competition_step[hisab]")):
        for pops, rates, caps, alpha, dt in n_strain_cases(Ranges(0x4A56474E53545231)):
            try:
                out = G.n_strain_competition_step(pops, rates, caps, alpha, dt, rk4=rk4)
                toks = [g.v(len(out))] + [g.f(x) for x in out]
            except G.Err as e:
                toks = [g.err(e.variant)]
            m.row(name, "B", n_strain_inputs(pops, rates, caps, alpha, dt), toks)
    gillespie_rows(m)
    two = [(f, KIND[ty]) for f, ty in struct_fields("TwoStrainState")]
    params = [(f, KIND[ty]) for f, ty in struct_fields("CompetitionParams")]
    event = [(f, KIND[ty]) for f, ty in struct_fields("GillespieEvent")]
    specials = [g.from_bits(b) for b in SPECIAL]
    two_vals = [(500.0, 300.0), (0.0, -0.0), (5e-324, 1.7976931348623157e308)] + [(x, 1.0) for x in specials]
    struct_rows(m, "TwoStrainState", two, two_vals, [d for v in two_vals[:3] for d in struct_docs(two, v)])
    p_vals = [(0.5, 0.4, 1000.0, 800.0, 0.5, 0.5), (0.1, 0.2, 0.3, 1e16, 1e-5, 1e-6), tuple(specials[:6])]
    struct_rows(m, "CompetitionParams", params, p_vals, [d for v in p_vals[:2] for d in struct_docs(params, v)])
    e_vals = [(1.5, 42), (0.0, 0), (math.nan, 7), (1e-300, (1 << 63) - 1), (2.5, 1 << 63), (3.5, (1 << 64) - 1)]
    edocs = [d for v in e_vals[:2] for d in struct_docs(event, v)]
    edocs += [J.json_struct(event, v) for v in e_vals[3:]]
    edocs += ['{"time":1.0,"population":-0}', '{"time":1.0,"population":1.0}', '{"time":1.0,"population":-1}',
              '{"time":1,"population":1}', '[1.0,18446744073709551616]', '{"time":-0,"population":0}']
    struct_rows(m, "GillespieEvent", event, e_vals, edocs)
    outcomes = enums["CompetitionOutcome"]
    for v in outcomes:
        m.row("serde_json::to_string<CompetitionOutcome>", "A", [g.e("CompetitionOutcome", v)], [g.s(J.json_str(v))])
    for doc in ['"Coexistence"', '{"Unstable":null}', '"Strain1Wins"', '"Strain2Wins"', '"strain1wins"', '"Strain3Wins"',
                '{"Coexistence":0}', '[]', 'null', '1']:
        raw = doc.encode("utf-8")
        m.row("serde_json::from_slice<CompetitionOutcome>", "A", [g.sb(raw)],
              [g.Tok(t, t) for t in J.read_unit("CompetitionOutcome", outcomes, raw)])
