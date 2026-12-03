"""tests/golden/resistance.tsv and src/resistance_data.cyr: resistance.rs (M5 part 3), read from rust-old's text.

Rows (model written here: Rust's expressions in its grouping on Python's binary64 operators, exp correctly rounded
from MPFR):
- `kill_curve` and `combination_kill_curve` (class C), `resistance_transfer_rate` and `fic_index` (B),
  `classify_interaction` (A) and `fic_interaction` (B: the f64, then the class), over seeded points, every special
  value per argument and both sides of each switch: the kill curve at concentration = MIC and an ulp either side, an
  excess whose product with the kill rate underflows to −0 or overflows; the FIC classes at 0.5, 1 and 4 and an ulp
  either side, sums that round onto a threshold (0.1 + 0.4 = 0.5);
- `checkerboard` (B) on seeded grids (twofold dilution series, with and without a zero well, and log-uniform ones, 1
  to 8 concentrations each) and the edges: every refusal (a MIC, an empty series, a negative, NaN or infinite element
  in either series and at either end), an all-zero grid (min_fic 0: Synergy without classification), −0 wells, a grid
  that overflows to inf in every cell (min_fic stays f64::MAX: Antagonism), a min_fic on each threshold;
- the enums' values and JSON, and CheckerboardResult's JSON (ADR 007): every distinct checkerboard result written and
  documents read around three of them; a ragged `fic_grid`, which serde reads, keeps serde's reading and names the
  port's refusal (ADR 005 row 16: the grid is one row-major buffer).
The data file holds the two enums and CheckerboardResult's field names (datafile.py)."""
import math

import datafile as D
import golden as g
import model_json as J
import mpfr
import rustsrc
from m_growth import SPECIAL, Ranges, hash_seed, nxt
from m_metabolism import struct_reads, unit_docs

INF = math.inf
NAN = math.nan
F64_MAX = g.from_bits(0x7FEFFFFFFFFFFFFF)      # f64::MAX, checkerboard's starting min_fic
ENUMS = [("AntibioticClass", "JVN_ANTIBIOTIC_CLASS", "JvnAntibioticClass"),
         ("DrugInteraction", "JVN_DRUG_INTERACTION", "JvnDrugInteraction")]
STRUCTS = [("CheckerboardResult", "_JVN_CHECKERBOARD_RESULT_FIELDS")]


class Err(Exception):
    pass


def _finite(x):
    if x != x or x in (INF, -INF):
        raise Err()


def _pos(*xs):
    for x in xs:
        _finite(x)
        if not x > 0.0:
            raise Err()


def _nonneg(*xs):
    for x in xs:
        _finite(x)
        if not x >= 0.0:
            raise Err()


def F(x):
    return g.fb(0x7FF8000000000000) if x != x else g.f(x)


# ── the model ──

def kill_curve(c, mic, k):
    _nonneg(c)
    _pos(mic, k)
    if c <= mic:
        return 1.0
    excess = c / mic - 1.0
    return mpfr.exp(-k * excess)


def resistance_transfer_rate(donor, contact, eff):
    _nonneg(donor, contact, eff)
    return donor * contact * eff


def fic_index(a_combo, a_alone, b_combo, b_alone):
    _pos(a_combo, a_alone, b_combo, b_alone)
    return a_combo / a_alone + b_combo / b_alone


def classify_interaction(fic):
    _pos(fic)
    if fic <= 0.5:
        return "Synergy"
    if fic <= 1.0:
        return "Additive"
    if fic <= 4.0:
        return "Indifferent"
    return "Antagonism"


def fic_interaction(a_combo, a_alone, b_combo, b_alone):
    fic = fic_index(a_combo, a_alone, b_combo, b_alone)
    return fic, classify_interaction(fic)


def combination_kill_curve(ca, mic_a, ka, cb, mic_b, kb):
    return kill_curve(ca, mic_a, ka) * kill_curve(cb, mic_b, kb)


def checkerboard(conc_a, conc_b, mic_a, mic_b):
    _pos(mic_a, mic_b)
    if not conc_a or not conc_b:
        raise Err()
    min_fic = F64_MAX
    grid = []
    for ca in conc_a:
        _nonneg(ca)
        row = []
        for cb in conc_b:
            _nonneg(cb)
            fic = ca / mic_a + cb / mic_b
            if fic < min_fic:
                min_fic = fic
            row.append(fic)
        grid.append(row)
    interaction = classify_interaction(min_fic) if min_fic > 0.0 else "Synergy"
    return grid, min_fic, interaction


# ── emission ──

def _call(f):
    try:
        return f()
    except Err:
        return [g.err("ComputationError")]


def result_kind(names):
    """CheckerboardResult as a model_json kind, from its fields' Rust types."""
    types = {"Vec<Vec<f64>>": "matrix", "f64": "f64", "DrugInteraction": ("enum", "DrugInteraction", names)}
    return ("struct", "CheckerboardResult",
            [(f, types[ty.strip()]) for f, ty in rustsrc.struct_fields("resistance", "CheckerboardResult")])


def result_toks(res):
    grid, min_fic, interaction = res
    out = [g.v(len(grid))]
    for row in grid:
        out += [g.v(len(row))] + [F(x) for x in row]
    return out + [F(min_fic), g.e("DrugInteraction", interaction)]


FUNCS = {   # name -> (model, argument ranges, class, outputs)
    "kill_curve": (kill_curve, [("z", 1e-3, 100.0), ("l", 1e-3, 100.0), ("l", 1e-2, 10.0)], "C"),
    "resistance_transfer_rate": (resistance_transfer_rate, [("z", 1e-3, 1.0), ("z", 1e-3, 10.0), ("z", 1e-4, 1.0)],
                                 "B"),
    "fic_index": (fic_index, [("l", 1e-3, 100.0)] * 4, "B"),
    "classify_interaction": (classify_interaction, [("l", 1e-2, 20.0)], "A"),
    "fic_interaction": (fic_interaction, [("l", 1e-2, 10.0)] * 4, "B"),
    "combination_kill_curve": (combination_kill_curve, [("z", 1e-3, 100.0), ("l", 1e-3, 100.0), ("l", 1e-2, 10.0)] * 2,
                               "C"),
}


def _outs(fn, value):
    if fn == "classify_interaction":
        return [g.e("DrugInteraction", value)]
    if fn == "fic_interaction":
        return [F(value[0]), g.e("DrugInteraction", value[1])]
    return [F(value)]


def kill_edges():
    out = [(0.5, 1.0, 2.0), (1.0, 1.0, 2.0), (2.0, 1.0, 2.0), (10.0, 1.0, 1.0), (0.0, 1.0, 1.0), (-0.0, 1.0, 1.0),
           (1e308, 1e-308, 1.0), (2.0, 1.0, 1e308), (nxt(1.0), 1.0, 5e-324), (nxt(1.0), 1.0, 1.0),
           (1e-300, 5e-324, 1.0), (5e-324, 5e-324, 1.0), (1e-323, 5e-324, 1.0), (746.0, 1.0, 1.0), (745.0, 1.0, 1.0)]
    for mic in (1.0, 3.0, 0.125, 7.3, 1e-300, 1e300):
        out += [(mic, mic, 2.0), (nxt(mic), mic, 2.0), (nxt(mic, -1), mic, 2.0), (2.0 * mic, mic, 0.5)]
    return out


def fic_edges():
    out = [(0.25, 1.0, 0.25, 1.0), (0.5, 1.0, 0.5, 1.0), (4.0, 1.0, 2.0, 1.0), (0.125, 1.0, 0.125, 1.0),
           (0.1, 1.0, 0.4, 1.0), (0.2, 1.0, 0.3, 1.0), (0.1, 1.0, 0.2, 1.0), (2.0, 1.0, 2.0, 1.0), (0.0, 1.0, 0.5, 1.0),
           (0.5, 0.0, 0.5, 1.0), (1e308, 1e-308, 1.0, 1.0), (1e308, 1.0, 1e308, 1.0), (5e-324, 1e308, 5e-324, 1e308),
           (0.25, 0.5, 0.25, 0.5), (1.0, 2.0, nxt(1.0), 2.0), (1.0, 2.0, nxt(1.0, -1), 2.0), (3.0, 1.0, 1.0, 1.0),
           (3.0, 1.0, nxt(1.0), 1.0)]
    return out


def classify_edges():
    out = [(0.25,), (0.5,), (0.75,), (1.0,), (2.0,), (4.0,), (4.1,), (0.51,), (5e-324,), (1e308,), (F64_MAX,)]
    for t in (0.5, 1.0, 4.0):
        out += [(nxt(t),), (nxt(t, -1),)]
    return out


def combination_edges():
    return [(0.5, 1.0, 2.0, 0.5, 1.0, 2.0), (2.0, 1.0, 2.0, 0.5, 1.0, 2.0), (2.0, 1.0, 1.0, 2.0, 1.0, 1.0),
            (1.0, 1.0, 1.0, 1.0, 1.0, 1.0), (500.0, 1.0, 1.0, 500.0, 1.0, 1.0), (30.0, 1.0, 10.0, 30.0, 1.0, 10.0),
            (2.0, 1.0, 1.0, -1.0, 1.0, 1.0), (-1.0, 1.0, 1.0, 2.0, 1.0, 1.0), (2.0, 0.0, 1.0, 2.0, 1.0, 1.0),
            (nxt(1.0), 1.0, 5e-324, 2.0, 1.0, 1.0), (1e308, 1e-308, 1.0, 0.0, 1.0, 1.0)]


def board_cases(r):
    """(conc_a, conc_b, mic_a, mic_b): the Rust tests', the edges, then seeded grids."""
    out = [([0.0, 0.25, 0.5, 1.0], [0.0, 0.25, 0.5, 1.0], 1.0, 1.0), ([0.125, 0.25, 0.5], [0.125, 0.25, 0.5], 1.0, 1.0),
           ([], [0.5], 1.0, 1.0), ([0.5], [], 1.0, 1.0), ([], [], 1.0, 1.0), ([0.5], [0.5], 0.0, 1.0),
           ([0.5], [0.5], 1.0, -0.0), ([0.5], [0.5], NAN, 1.0), ([0.5], [0.5], 1.0, INF),
           ([0.25, 0.5], [0.25, 0.5], 1.0, 1.0),
           ([0.0], [0.0], 1.0, 1.0), ([0.0, 0.0], [0.0, 0.0, 0.0], 2.0, 3.0), ([-0.0], [-0.0], 1.0, 1.0),
           ([-0.0, 0.0], [-0.0], 1.0, 1.0), ([1e308], [1e308], 1e-10, 1e-10), ([1e308, 1.0], [1e308], 1e-10, 1e-10),
           ([5e-324], [0.0], 1.0, 1.0), ([0.25], [0.25], 1.0, 1.0), ([0.5], [0.5], 1.0, 1.0), ([2.0], [2.0], 1.0, 1.0),
           ([nxt(0.25)], [0.25], 1.0, 1.0), ([1.0, 2.0, 4.0], [8.0, 16.0], 0.5, 0.25), ([0.1], [0.4], 1.0, 1.0)]
    for bad in (-1.0, NAN, INF, -INF, -5e-324):         # a refused element, first or last, in either series
        out += [([bad, 0.5], [0.5], 1.0, 1.0), ([0.5, bad], [0.5], 1.0, 1.0), ([0.5], [bad, 0.5], 1.0, 1.0),
                ([0.5], [0.5, bad], 1.0, 1.0), ([0.5, 1.0], [0.25, 0.5, bad], 1.0, 1.0)]
    for k in range(120):
        na = 1 + r.next_u64() % 8
        nb = 1 + r.next_u64() % 8
        mic_a = r.log_between(1e-3, 100.0, mpfr.exp, mpfr.log)
        mic_b = r.log_between(1e-3, 100.0, mpfr.exp, mpfr.log)
        style = k % 3
        if style == 2:
            ca = [r.log_between(1e-4, 1e3, mpfr.exp, mpfr.log) for _ in range(na)]
            cb = [r.log_between(1e-4, 1e3, mpfr.exp, mpfr.log) for _ in range(nb)]
        else:                                            # twofold dilutions from 4·MIC, a zero well first in style 1
            ca = [mic_a * 4.0 / 2.0 ** i for i in range(na)]
            cb = [mic_b * 4.0 / 2.0 ** i for i in range(nb)]
            if style == 1:
                ca, cb = [0.0] + ca[:-1], [0.0] + cb[:-1]
        out.append((ca, cb, mic_a, mic_b))
    return out


def emit():
    m = g.Module("resistance")
    enums = {e: rustsrc.enum_variants("resistance", e) for e, _, _ in ENUMS}
    edges = {"kill_curve": kill_edges(), "resistance_transfer_rate": [
                 (0.1, 0.5, 0.01), (0.0, 0.5, 0.01), (-0.0, 0.5, 0.01), (1e308, 1e308, 1.0), (1e-200, 1e-200, 1e-200),
                 (1.0, 1.0, 1.0), (0.5, 0.0, 0.5)],
             "fic_index": fic_edges(), "classify_interaction": classify_edges(), "fic_interaction": fic_edges(),
             "combination_kill_curve": combination_edges()}
    for fn, (model, ranges, cls) in FUNCS.items():
        r = Ranges(hash_seed("resistance::" + fn))
        base = [r.draw(s) for s in ranges]
        pts = [tuple(r.draw(s) for s in ranges) for _ in range(200)] + edges[fn]
        for j in range(len(ranges)):
            for b in SPECIAL:
                a = list(base)
                a[j] = g.from_bits(b)
                pts.append(tuple(a))
        for args in pts:
            m.row(f"resistance::{fn}", cls, [g.f(x) for x in args], _call(lambda: _outs(fn, model(*args))))
    results = []
    rb = g.XorShift64Star(hash_seed("resistance::checkerboard"))
    for ca, cb, mic_a, mic_b in board_cases(rb):
        ins = [g.v(len(ca))] + [g.f(x) for x in ca] + [g.v(len(cb))] + [g.f(x) for x in cb] + [g.f(mic_a), g.f(mic_b)]

        def run():
            res = checkerboard(ca, cb, mic_a, mic_b)
            results.append(res)
            return result_toks(res)
        m.row("resistance::checkerboard", "B", ins, _call(run),
              brief=f"<{len(ca)} × {len(cb)} wells>" if len(ca) * len(cb) > 4 else None)
    for e, _, _ in ENUMS:
        for k, v in enumerate(enums[e]):
            m.row(f"enum {e}", "A", [g.i(k)], [g.s(v)], "the value of each variant, in declaration order")
        for v in enums[e]:
            m.row(f"serde_json::to_string<{e}>", "A", [g.e(e, v)], [g.s(J.json_str(v))])
        for doc in unit_docs(enums[e]):
            raw = doc.encode("utf-8")
            m.row(f"serde_json::from_slice<{e}>", "A", [g.sb(raw)],
                  [g.Tok(t, t) for t in J.read_unit(e, enums[e], raw)])
    json_rows(m, result_kind(enums["DrugInteraction"]), results)
    data = D.header("resistance", "resistance.rs's enums with their serde names, its struct's field names",
                    "m_resistance.py")
    for e, prefix, cyr in ENUMS:
        data += D.enum_section("resistance", e, prefix, cyr, enums[e])
    for name, var in STRUCTS:
        data += D.fields_section("resistance", name, var, [f for f, _ in rustsrc.struct_fields("resistance", name)])
    return m, {"src/resistance_data.cyr": "\n".join(data)}


def json_rows(m, kind, results):
    seen = set()
    extra = [([[NAN, INF], [-INF, -0.0]], 0.5, "Additive"), ([], F64_MAX, "Antagonism"), ([[], []], -0.0, "Synergy"),
             ([[1e-7, 1e21, 0.30000000000000004]], 5e-324, "Indifferent")]
    for res in results + extra:
        key = repr(res)
        if key not in seen:
            seen.add(key)
            m.row("serde_json::to_string<CheckerboardResult>", "A", result_toks(res), [g.s(J.json_value(kind, res))],
                  brief="<a CheckerboardResult>" if sum(len(r) for r in res[0]) > 6 else None)
    docs = []
    for res in [results[0], results[1], ([], 0.0, "Synergy")]:
        gj, mj, ij = J.json_value("matrix", res[0]), J.json_f64(res[1]), J.json_str(res[2])
        docs += [J.json_value(kind, res), f"[{gj},{mj},{ij}]", f'{{"interaction":{ij},"min_fic":{mj},"fic_grid":{gj}}}',
                 f'{{"fic_grid":{gj},"min_fic":{mj}}}', f'{{"fic_grid":{gj},"min_fic":{mj},"interaction":{ij},'
                 f'"fic_grid":{gj}}}', f'{{"fic_grid":{gj},"min_fic":{mj},"interaction":{ij},"x":[{{}}]}}',
                 f'{{"fic_grid":{gj},"min_fic":null,"interaction":{ij}}}',
                 f'{{"fic_grid":{gj},"min_fic":{mj},"interaction":{{{ij}:null}}}}', f'[{gj},{mj}]',
                 f'[{gj},{mj},{ij},null]']
    docs += ['{"fic_grid":[[0.5,1],[1,1.5]],"min_fic":0.5,"interaction":"Synergy"}',
             '{"fic_grid":[[1.0],[1.0,2.0]],"min_fic":1.0,"interaction":"Additive"}',
             '{"fic_grid":[[1.0,2.0],[3.0]],"min_fic":1.0,"interaction":"Additive"}',
             '{"fic_grid":[[],[1]],"min_fic":1.0,"interaction":"Additive"}',
             '{"fic_grid":[[1],[]],"min_fic":1.0,"interaction":"Additive"}',
             '{"fic_grid":[[]],"min_fic":0,"interaction":"Synergy"}',
             '{"fic_grid":[[],[],[]],"min_fic":0,"interaction":"Synergy"}',
             '{"fic_grid":[],"min_fic":-0,"interaction":"Synergy"}',
             '{"fic_grid":[[-0.0]],"min_fic":-0.0,"interaction":"Synergy"}',
             '{"fic_grid":[[null]],"min_fic":1.0,"interaction":"Additive"}',
             '{"fic_grid":[[1e400]],"min_fic":1.0,"interaction":"Additive"}',
             '{"fic_grid":[[1e-400]],"min_fic":1e-400,"interaction":"Synergy"}',
             '{"fic_grid":[1.0],"min_fic":1.0,"interaction":"Additive"}',
             '{"fic_grid":null,"min_fic":1.0,"interaction":"Additive"}',
             '{"fic_grid":[[9223372036854775808]],"min_fic":1.0,"interaction":"Antagonism"}',
             '{"fic_grid":[[1.0]],"min_fic":18446744073709551616,"interaction":"Antagonism"}',
             '{"fic_grid":[[1.0]],"min_fic":1.0,"interaction":"Additive","y":1,"y":2}',
             '{"fic_grid":[[1.0]],"min_fic":1.0,"interaction":"additive"}',
             '{"fic_grid":[[1.0]],"min_fic":1.0,"interaction":"Unknown"}',
             '{"fic_grid":[[1.0]],"min_fic":1.0,"interaction":0}',
             '{"fic_grid":[[1.0]],"min_fic":1.0,"interaction":{"Additive":1}}',
             '{"fic_grid":[[1.0]],"min_fic":"1","interaction":"Additive"}',
             '[[[1.0,2.0],[3.0,4.0]],1.0,"Indifferent"]', '[[[1.0],[2.0,3.0]],1.0,"Indifferent"]', '[]', '{}', 'null',
             '[[],0,"Synergy"]']
    struct_reads(m, "CheckerboardResult", kind, docs, row="ADR 005 row 16")
