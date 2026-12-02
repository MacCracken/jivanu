"""tests/golden/growth.tsv and src/growth_data.cyr: growth.rs (M2 part 1a: the closed forms; part 1b adds competition,
the n-strain step and the Gillespie birth–death).

Rows (`growth::<fn>`, inputs as `f:` in Rust's argument order, out `f:` or `E:<Variant>`): exponential_growth,
logistic_growth, doubling_time, monod_kinetics, chemostat_steady_state (out `f:x f:s`), baranyi_roberts, gompertz,
ratkowsky_temperature, cardinal_temperature, cardinal_ph, maintenance_substrate_rate, apparent_yield, tilman_r_star,
r_star_competition_winner (out `i:0|1`), cross_feeding_growth, multi_species_chemostat (in `v:n f:mu… v:m f:k… f:d`,
out `i:index f:r*`). Each over 200 seeded typical points, every special value in each argument in turn, and its
branch edges. Class B for the arithmetic-only functions, C where exp or ln is on the path (0 ulp, ADR 006). Model:
model_growth.py; validate.py's second model shares none of it.

`enum GrowthPhase` / `enum CompetitionOutcome` (value → name, class A), and GrowthPhase's JSON (ADR 007): written for
each variant, read from the string and map forms and serde's refusals. The data file holds both enums as
`enum JvnGrowthPhase` / `enum JvnCompetitionOutcome` with their serde names (a NUL-terminated blob, u16 offsets)."""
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
