"""tests/golden/biofilm.tsv and src/biofilm_data.cyr: biofilm.rs (M2 part 2), read from rust-old's source text.

Rows: `biofilm::quorum_sensing` (in signal, threshold; out `i:0|1`, class A), `biofilm::diffusion_through_matrix`
(in nutrient, thickness, diffusivity; out `f:` D·N / thickness, class B) and `biofilm::attachment_rate` (in surface
energy, flow; out `f:` clamp(energy, 0, 1) / (1 + flow), class B), or `E:ComputationError` from error.rs's validators —
each over 200 seeded points, every special value in each argument in turn, and its edges (the threshold itself and an
ulp either side, a surface energy below 0, above 1 and −0, a flow of −0, overflow). `enum BiofilmStage` (value → name)
and BiofilmStage's JSON (ADR 007). The model is written here (three expressions in Rust's grouping, Python's binary64
operators); validate.py's second model computes each with exact rationals. The data file holds BiofilmStage."""
import datafile as D
import golden as g
import model_json as J
import rustsrc
from m_growth import SPECIAL, Ranges, hash_seed

M = (1 << 64) - 1


class Err(Exception):
    pass


def _finite(x):
    if x != x or x in (float("inf"), float("-inf")):
        raise Err()


def _pos(x):
    _finite(x)
    if not x > 0.0:
        raise Err()


def _nonneg(x):
    _finite(x)
    if not x >= 0.0:
        raise Err()


def quorum_sensing(signal, threshold):
    _nonneg(signal)
    _pos(threshold)
    return signal >= threshold


def diffusion_through_matrix(nutrient, thickness, diffusivity):
    _nonneg(nutrient)
    _pos(thickness)
    _pos(diffusivity)
    return diffusivity * nutrient / thickness


def attachment_rate(surface_energy, flow_rate):
    _finite(surface_energy)
    _nonneg(flow_rate)
    se = surface_energy
    if se < 0.0:
        se = 0.0
    if se > 1.0:
        se = 1.0
    return se / (1.0 + flow_rate)


def nxt(x, k=1):
    return g.from_bits(g.bits(x) + k)


FUNCS = {
    "quorum_sensing": (quorum_sensing, [("z", 1e-3, 1e3), ("l", 1e-3, 1e3)], "A"),
    "diffusion_through_matrix": (diffusion_through_matrix, [("z", 1e-3, 1e3), ("l", 1e-3, 1e2), ("l", 1e-4, 10.0)],
                                 "B"),
    "attachment_rate": (attachment_rate, [("u", -0.5, 1.5), ("z", 1e-3, 100.0)], "B"),
}
EDGES = {
    "quorum_sensing": [(10.0, 5.0), (3.0, 5.0), (5.0, 5.0), (nxt(5.0, -1), 5.0), (nxt(5.0), 5.0), (0.0, 5e-324),
                       (-0.0, 1.0), (5e-324, 5e-324), (1.7976931348623157e308, 1.7976931348623157e308)],
    "diffusion_through_matrix": [(10.0, 2.0, 0.5), (1.0, 1.0, 0.5), (10.0, 1.0, 0.5), (0.0, 1.0, 1.0),
                                 (-0.0, 1.0, 1.0), (1e308, 1e-308, 10.0), (5e-324, 1e308, 0.5)],
    "attachment_rate": [(1.0, 0.0), (0.5, 10.0), (0.5, 0.0), (-0.5, 1.0), (1.5, 1.0), (-0.0, 1.0), (0.0, -0.0),
                        (nxt(1.0), 0.0), (5e-324, 0.0), (0.75, 1.7976931348623157e308), (1e-300, 5e-324)],
}
UNIT_DOCS = ['"Attachment"', '"Microcolony"', '"Maturation"', '"Dispersal"', '{"Maturation":null}', '"maturation"',
             '"Planktonic"', '{"Maturation":1}', '{"Attachment":null,"Dispersal":null}', '0', 'null', '["Maturation"]',
             ' "Dispersal" ', '"Matur\\u0061tion"']


def emit():
    m = g.Module("biofilm")
    for fn, (model, ranges, cls) in FUNCS.items():
        r = Ranges(hash_seed("biofilm::" + fn))
        base = [r.draw(s) for s in ranges]
        pts = [tuple(r.draw(s) for s in ranges) for _ in range(200)] + EDGES[fn]
        for j in range(len(ranges)):
            for b in SPECIAL:
                a = list(base)
                a[j] = g.from_bits(b)
                pts.append(tuple(a))
        for args in pts:
            try:
                v = model(*args)
                out = [g.b(v)] if fn == "quorum_sensing" else [g.f(v)]
            except Err:
                out = [g.err("ComputationError")]
            m.row(f"biofilm::{fn}", cls, [g.f(x) for x in args], out)
    stages = rustsrc.enum_variants("biofilm", "BiofilmStage")
    for k, v in enumerate(stages):
        m.row("enum BiofilmStage", "A", [g.i(k)], [g.s(v)], "the value of each variant, in declaration order")
    for v in stages:
        m.row("serde_json::to_string<BiofilmStage>", "A", [g.e("BiofilmStage", v)], [g.s(J.json_str(v))])
    for doc in UNIT_DOCS:
        raw = doc.encode("utf-8")
        m.row("serde_json::from_slice<BiofilmStage>", "A", [g.sb(raw)],
              [g.Tok(t, t) for t in J.read_unit("BiofilmStage", stages, raw)])
    data = D.header("biofilm", "biofilm.rs's enum with its serde names", "m_biofilm.py")
    data += D.enum_section("biofilm", "BiofilmStage", "JVN_BIOFILM_STAGE", "JvnBiofilmStage", stages)
    return m, {"src/biofilm_data.cyr": "\n".join(data)}
