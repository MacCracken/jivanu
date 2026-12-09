"""tests/golden/bridge_kimiya.tsv: bridge.rs's four kimiya bridges (M7 part 2; the [lib.kimiya] profile), read from
rust-old's text, on kimiya 1.2.0 as rust-old/spec/kimiya-1.2.0 writes it.

A module of its own, beside bridge.tsv, because its harness links kimiya (tests/parity_kimiya.tcyr), so the main
harness stays [lib] and this one links only what the four bridges call. (Until jivanu 2.0.3 a program holding kimiya's
bundle and jivanu's [lib] in full also carried two copies of the correctly rounded tables and passed the compiler's
128 KiB static-data advisory, port-parity.md §4a; kimiya 2.0.2's const literals are one stored copy.)
Rows (model written here, kimiya's three functions as 1.2.0 writes them — its expressions asserted,
GAS_CONSTANT read from element.rs —, exp and log10 correctly rounded from MPFR; what the bridges call in jivanu is its
module's model, imported; every kimiya error is Rust's ComputationError):
- `arrhenius_growth_modifier`, `h_concentration_to_growth_modifier` and `temperature_adjusted_michaelis_menten` (C),
  `chemical_half_life_to_pk` (B), over 200 seeded points each, every special value per argument and the edges: the Rust
  tests' calls, T = T_ref, an exponent −Ea/(R·T) that underflows (k(T_ref) = 0: the guard's 0) or overflows (∞ / ∞), a
  negative Ea, [H⁺] on a cardinal pH bound (10⁻⁴, 10⁻⁹) and above 1, a scaled V_max of 0 that michaelis_menten refuses,
  a rate constant whose half-life overflows or is subnormal."""
import math
import re

import golden as g
import model_growth as MG
import m_metabolism as MM
import m_pharmacokinetics as MP
import mpfr
import rustsrc
import spec
from m_bridge import F, _call, _finite, _pos, Err
from m_growth import SPECIAL, Ranges, hash_seed, nxt


# ── kimiya 1.2.0's three functions (the spec's dependency text, read here) and the four bridges on them ──

@spec.fact("m_bridge_kimiya.gas_constant")
def _gas_constant():
    """kimiya 1.2.0's GAS_CONSTANT, after the drift guard: the three functions' expressions this model transcribes are
    in its text."""
    km = spec.RUST / "spec" / "kimiya-1.2.0" / "src"
    arrhenius = "Ok(pre_exponential * (-activation_energy_j / (GAS_CONSTANT * temperature_k)).exp())"
    for f, expr in (("kinetics.rs", arrhenius),
                    ("kinetics.rs", "Ok(std::f64::consts::LN_2 / rate_constant)"),
                    ("solution.rs", "Ok(-h_molar.log10())"), ("validate.rs", "x > 0.0 && x.is_finite()")):
        assert expr in (km / f).read_text(encoding="utf-8"), f"kimiya 1.2.0's {f} no longer has: {expr}"
    return float(re.search(r"pub const GAS_CONSTANT: f64 = ([0-9.]+);",
                           (km / "element.rs").read_text(encoding="utf-8")).group(1))


GAS_CONSTANT = _gas_constant()


def _km_positive(x):
    if not (x > 0.0 and math.isfinite(x)):
        raise Err()


def arrhenius_rate(a, ea, t):
    _km_positive(t)
    _finite(a)
    _finite(ea)
    return a * mpfr.exp(-ea / (GAS_CONSTANT * t))


def ph_from_h_concentration(h):
    _km_positive(h)
    return -mpfr.log10(h)


def half_life_first_order(k):
    _km_positive(k)
    return MP.LN_2 / k


def arrhenius_growth_modifier(ea, t, t_ref):
    _pos(t, t_ref)
    k_t = arrhenius_rate(1.0, ea, t)
    k_ref = arrhenius_rate(1.0, ea, t_ref)
    if k_ref <= 0.0:
        return 0.0
    return k_t / k_ref


def h_concentration_to_growth_modifier(h, ph_min, ph_opt, ph_max):
    return MG.cardinal_ph(ph_from_h_concentration(h), ph_min, ph_opt, ph_max)


def temperature_adjusted_michaelis_menten(s, v_max_ref, k_m, ea, t, t_ref):
    modifier = arrhenius_growth_modifier(ea, t, t_ref)
    return MM.michaelis_menten(s, v_max_ref * modifier, k_m)


def chemical_half_life_to_pk(k):
    return MP.elimination_rate(half_life_first_order(k))


ARRHENIUS_EDGES = [(50000.0, 310.15, 310.15), (50000.0, 320.0, 310.15), (50000.0, 300.0, 310.15), (0.0, 300.0, 310.15),
                   (-0.0, 300.0, 310.15), (-50000.0, 300.0, 310.15), (1e7, 310.0, 310.0), (2e6, 320.0, 310.0),
                   (1.8e6, 300.0, 310.0), (1.8e6, 310.0, 300.0), (-6e6, 300.0, 310.0), (50000.0, 1e-300, 310.0),
                   (50000.0, 310.0, 1e-300), (50000.0, 1e308, 310.0), (50000.0, 310.0, 1e308), (1e308, 310.0, 300.0),
                   (50000.0, 5e-324, 5e-324), (80000.0, 273.15, 310.15)]
PH_EDGES = [(1e-7, 4.0, 7.0, 9.0), (1e-4, 4.0, 7.0, 9.0), (1e-9, 4.0, 7.0, 9.0), (nxt(1e-4), 4.0, 7.0, 9.0),
            (nxt(1e-4, -1), 4.0, 7.0, 9.0), (nxt(1e-9), 4.0, 7.0, 9.0), (nxt(1e-9, -1), 4.0, 7.0, 9.0),
            (1.0, -1.0, 0.5, 2.0), (10.0, -2.0, 0.0, 2.0), (5e-324, 300.0, 320.0, 330.0), (1e308, -310.0, -300.0, 0.0),
            (1e-7, 7.0, 7.0, 9.0), (1e-7, 4.0, 9.0, 9.0), (1e-6, 4.0, 7.0, 9.0), (3.1622776601683795e-7, 4.0, 6.5, 9.0)]
TAMM_EDGES = [(5.0, 10.0, 1.0, 50000.0, 310.15, 310.15), (5.0, 10.0, 1.0, 50000.0, 320.0, 310.15),
              (5.0, 10.0, 1.0, 1e7, 310.0, 310.0), (5.0, -10.0, 1.0, 50000.0, 300.0, 310.0),
              (5.0, 0.0, 1.0, 50000.0, 300.0, 310.0), (0.0, 10.0, 1.0, 50000.0, 300.0, 310.0),
              (5.0, 1e308, 1.0, -50000.0, 320.0, 300.0), (5.0, 10.0, 1.0, 50000.0, 0.0, 310.0),
              (5.0, 10.0, 0.0, 50000.0, 300.0, 310.0), (-1.0, 10.0, 1.0, 50000.0, 300.0, 310.0)]
HALF_LIFE_EDGES = [(MP.LN_2,), (1.0,), (2.0,), (0.1,), (5e-324,), (1e-308,), (2.2250738585072014e-308,), (1e308,),
                   (3e307,), (1.7976931348623157e308,), (6.0e-308,)]
TEMPS = [("u", -2e4, 2e5), ("u", 250.0, 350.0), ("u", 270.0, 320.0)]
KIMIYA = {   # name -> (model, argument ranges, class, edges)
    "arrhenius_growth_modifier": (arrhenius_growth_modifier, TEMPS, "C", ARRHENIUS_EDGES),
    "h_concentration_to_growth_modifier": (h_concentration_to_growth_modifier,
                                           [("l", 1e-12, 1e-2), ("u", 2.0, 5.0), ("u", 5.5, 7.5), ("u", 8.0, 10.0)],
                                           "C", PH_EDGES),
    "temperature_adjusted_michaelis_menten": (temperature_adjusted_michaelis_menten,
                                              [("z", 1e-3, 1e3), ("l", 0.1, 1e3), ("l", 1e-2, 100.0)] + TEMPS, "C",
                                              TAMM_EDGES),
    "chemical_half_life_to_pk": (chemical_half_life_to_pk, [("l", 1e-6, 1e3)], "B", HALF_LIFE_EDGES),
}


def emit():
    m = g.Module("bridge_kimiya")
    for fn, (model, ranges, cls, edge) in KIMIYA.items():
        r = Ranges(hash_seed("bridge::" + fn))
        base = [r.draw(s) for s in ranges]
        pts = [tuple(r.draw(s) for s in ranges) for _ in range(200)] + edge
        for j in range(len(ranges)):
            for b in SPECIAL:
                a = list(base)
                a[j] = g.from_bits(b)
                pts.append(tuple(a))
        for args in pts:
            m.row(f"bridge::{fn}", cls, [g.f(x) for x in args], _call(lambda: [F(model(*args))]))
    return m
