"""tests/golden/pharmacokinetics.tsv and src/pharmacokinetics_data.cyr: pharmacokinetics.rs (M5 part 2), read from
rust-old's text.

Rows (model written here: Rust's expressions in its grouping on Python's binary64 operators, exp / expm1 / ln / ln_1p
correctly rounded from MPFR, f64::min with Rust's NaN rule):
- `half_life`, `elimination_rate`, `auc_iv_bolus`, `plasma_concentration` (class B) and `iv_bolus_concentration`,
  `oral_concentration`, `oral_tmax`, `oral_cmax` (class C), over seeded points, every special value per argument and
  each switch's both sides: the Bateman shape at gap = 0, at x = gap·t just under, at and over 1 (expm1 below, exp at
  and above); Tmax at k_a = k_e, |ratio| just under, at and over 0.5 (ln_1p below, ln at and above), flip-flop
  kinetics (k_a < k_e); bioavailability at 1 and one ulp past it;
- `auc_trapezoidal` (B) on seeded series of 2 to 60 points and every refusal (lengths, too few, a non-finite time, a
  negative concentration, a decreasing time), an equal time, −0;
- `two_compartment_step` (Euler) and its `[hisab]` rows (one RK4 step), over seeded states, the edges and the
  convergence family — one state stepped at dt = 1/2 … 1/32 — which validate.py checks against the exact biexponential
  solution for each integrator's local order (Euler 2, RK4 5; ADR 006);
- the JSON (ADR 007) of TwoCompartmentState and TwoCompartmentParams.
The data file holds the two structs' field names (datafile.py)."""
import math

import datafile as D
import golden as g
import model_json as J
import model_rk4 as R
import mpfr
import rustsrc
from m_epidemiology import struct_rows
from m_growth import SPECIAL, Ranges, hash_seed, nxt
from m_metabolism import fdiv

INF = math.inf
LN_2 = g.from_bits(0x3FE62E42FEFA39EF)        # core::f64::consts::LN_2
STRUCTS = [("TwoCompartmentState", "_JVN_TWO_COMPARTMENT_STATE_FIELDS"),
           ("TwoCompartmentParams", "_JVN_TWO_COMPARTMENT_PARAMS_FIELDS")]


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


def rmax(a, b):
    if b != b:
        return a
    if a != a:
        return b
    return a if a > b else b


def rmin(a, b):
    if b != b:
        return a
    if a != a:
        return b
    return a if a < b else b


def F(x):
    return g.fb(0x7FF8000000000000) if x != x else g.f(x)


# ── the model ──

def half_life(k_e):
    _pos(k_e)
    return LN_2 / k_e


def elimination_rate(t_half):
    _pos(t_half)
    return LN_2 / t_half


def iv_bolus_concentration(dose, v_d, k_e, t):
    _pos(dose, v_d, k_e)
    _nonneg(t)
    c0 = dose / v_d
    return c0 * mpfr.exp(-k_e * t)


def oral_concentration(dose, f, v_d, k_a, k_e, t):
    _pos(dose, f)
    if f > 1.0:
        raise Err()
    _pos(v_d, k_a, k_e)
    _nonneg(t)
    k_min = rmin(k_a, k_e)
    gap = abs(k_a - k_e)
    x = gap * t
    if gap == 0.0:
        shape = t
    elif x < 1.0:
        shape = -mpfr.expm1(-x) / gap
    else:
        shape = (1.0 - mpfr.exp(-x)) / gap
    return f * dose * k_a / v_d * mpfr.exp(-k_min * t) * shape


def oral_tmax(k_a, k_e):
    _pos(k_a, k_e)
    diff = k_a - k_e
    if diff == 0.0:
        return 1.0 / k_e
    ratio = diff / k_e
    if abs(ratio) < 0.5:
        return mpfr.log1p(ratio) / diff
    return mpfr.log(k_a / k_e) / diff


def oral_cmax(dose, f, v_d, k_a, k_e):
    return oral_concentration(dose, f, v_d, k_a, k_e, oral_tmax(k_a, k_e))


def auc_trapezoidal(times, concs):
    if len(times) != len(concs) or len(times) < 2:
        raise Err()
    for t, c in zip(times, concs):
        _finite(t)
        _nonneg(c)
    auc = 0.0
    for k in range(len(times) - 1):
        dt = times[k + 1] - times[k]
        if dt < 0.0:
            raise Err()
        auc += 0.5 * (concs[k] + concs[k + 1]) * dt
    return auc


def auc_iv_bolus(dose, v_d, k_e):
    _pos(dose, v_d, k_e)
    return fdiv(dose, v_d * k_e)            # v_d·k_e can underflow to 0: IEEE's inf, not Python's exception


def two_compartment_step(central, peripheral, v_c, k_e, k_12, k_21, dt, rk4=False):
    _nonneg(central, peripheral)
    _pos(v_c, k_e)
    _nonneg(k_12, k_21)
    _pos(dt)
    if rk4:
        return [rmax(x, 0.0) for x in R.rk4(5, (k_e, k_12, k_21), 0.0, [central, peripheral], dt, 1)]
    dac = -(k_e + k_12) * central + k_21 * peripheral
    dap = k_12 * central - k_21 * peripheral
    return [rmax(central + dac * dt, 0.0), rmax(peripheral + dap * dt, 0.0)]


def plasma_concentration(central, peripheral, v_c):
    _pos(v_c)
    return central / v_c


# ── emission ──

def _call(f):
    try:
        return f()
    except Err:
        return [g.err("ComputationError")]


FUNCS = {   # name -> (model, argument ranges, class)
    "half_life": (half_life, [("l", 1e-4, 100.0)], "B"),
    "elimination_rate": (elimination_rate, [("l", 1e-2, 1e4)], "B"),
    "auc_iv_bolus": (auc_iv_bolus, [("l", 1.0, 1e4), ("l", 0.1, 1e3), ("l", 1e-3, 10.0)], "B"),
    "iv_bolus_concentration": (iv_bolus_concentration, [("l", 1.0, 1e4), ("l", 0.1, 1e3), ("l", 1e-3, 10.0),
                                                        ("z", 1e-3, 200.0)], "C"),
    "oral_concentration": (oral_concentration, [("l", 1.0, 1e4), ("u", 0.01, 1.0), ("l", 0.1, 1e3), ("l", 1e-3, 10.0),
                                                ("l", 1e-3, 10.0), ("z", 1e-3, 200.0)], "C"),
    "oral_tmax": (oral_tmax, [("l", 1e-3, 10.0), ("l", 1e-3, 10.0)], "C"),
    "oral_cmax": (oral_cmax, [("l", 1.0, 1e4), ("u", 0.01, 1.0), ("l", 0.1, 1e3), ("l", 1e-3, 10.0),
                              ("l", 1e-3, 10.0)], "C"),
    "plasma_concentration": (plasma_concentration, [("z", 1e-3, 1e4), ("z", 1e-3, 1e4), ("l", 0.1, 1e3)], "B"),
}


def oral_edges():
    out = [(500.0, 1.0, 50.0, 1.0, 0.1, 0.0), (500.0, 1.0, 50.0, 1.0, 0.1, 1.0), (500.0, 1.0, 50.0, 1.0, 0.1, 3.0),
           (500.0, 1.0, 50.0, 1.0, 0.1, 20.0), (500.0, 0.8, 50.0, 0.3, 0.3, 4.0), (500.0, 1.0, 50.0, 0.01, 10.0, 1000.0),
           (500.0, 0.8, 50.0, 1.0, 0.1, 3.0), (500.0, nxt(1.0), 50.0, 1.0, 0.1, 3.0), (500.0, 1.0, 50.0, 1.0, 0.1, -0.0),
           (1e308, 1.0, 1e-308, 1.0, 0.1, 1.0), (500.0, 5e-324, 50.0, 1.0, 0.1, 1.0), (500.0, 1.0, 50.0, 1e308, 0.1, 1.0)]
    for k_a, k_e in ((1.0, 0.1), (0.1, 1.0), (2.5, 0.7)):
        out += [(500.0, 0.9, 40.0, k_a, k_e, t) for t in (0.0, 0.5, 3.0, 24.0)]
        gap = abs(k_a - k_e)
        for x in (nxt(1.0, -1), 1.0, nxt(1.0), 0.5, 2.0):     # x = gap·t on both sides of the expm1 switch
            t = x / gap
            out.append((500.0, 0.9, 40.0, k_a, k_e, t))
            out.append((500.0, 0.9, 40.0, k_a, k_e, nxt(t, -1)))
            out.append((500.0, 0.9, 40.0, k_a, k_e, nxt(t)))
    for k in (0.3, 1.0, 1e-300, 1e300):                         # gap = 0 and gaps of an ulp
        out += [(500.0, 0.9, 40.0, k, k, 2.0), (500.0, 0.9, 40.0, nxt(k), k, 2.0), (500.0, 0.9, 40.0, k, nxt(k), 2.0)]
    return out


def tmax_edges():
    out = [(1.0, 0.1), (0.5, 0.5), (0.5 + 1e-12, 0.5), (1.2, 0.15), (0.1, 1.0), (5e-324, 1e308), (1e308, 5e-324),
           (1e-300, 1e-300), (nxt(1.0), 1.0), (1.0, nxt(1.0))]
    for k_e in (1.0, 0.2, 3.0):
        for ratio in (0.5, -0.5):                               # |ratio| = 0.5 exactly: the ln branch
            k_a = k_e * (1.0 + ratio)
            out += [(k_a, k_e), (nxt(k_a), k_e), (nxt(k_a, -1), k_e)]
    return out


def auc_series(r):
    out = [([0.0, 5.0], [10.0, 10.0]), ([0.0, 10.0], [10.0, 0.0]), ([0.0, 1.0, 2.0, 3.0], [10.0, 8.0, 4.0, 1.0]),
           ([0.0], [10.0]), ([], []), ([0.0, 2.0, 1.0], [10.0, 5.0, 3.0]), ([0.0, math.nan], [1.0, 1.0]),
           ([0.0, 1.0], [1.0, -1.0]), ([0.0, 1.0], [1.0]), ([0.0, 0.0], [5.0, 5.0]), ([-0.0, 0.0], [1.0, 1.0]),
           ([0.0, -0.0], [1.0, 1.0]), ([0.0, 1.0], [-0.0, -0.0]), ([0.0, INF], [1.0, 1.0]), ([-1e308, 1e308], [1.0, 1.0]),
           ([0.0, 1.0], [1e308, 1e308]), ([0.1, 0.2, 0.30000000000000004], [0.1, 0.2, 0.3]), ([0.0, 1.0, 1.0, 2.0],
                                                                                              [1.0, 2.0, 3.0, 4.0])]
    for _ in range(80):
        n = 2 + r.next_u64() % 59
        ts, t = [], r.between(-5.0, 5.0)
        for _ in range(n):
            ts.append(t)
            t = t + r.between(0.0, 3.0)
        out.append((ts, [r.between(0.0, 100.0) for _ in range(n)]))
    return out


TC_RANGES = [("z", 1e-3, 1e4), ("z", 1e-3, 1e4), ("l", 0.1, 1e3), ("l", 1e-3, 5.0), ("z", 1e-3, 5.0), ("z", 1e-3, 5.0),
             ("l", 1e-3, 2.0)]
TC_EDGES = [(500.0, 0.0, 50.0, 0.1, 0.2, 0.1, 0.1), (500.0, 100.0, 50.0, 0.1, 0.2, 0.1, 0.1),
            (500.0, 0.0, 50.0, 0.1, 0.0, 0.0, 0.1), (0.0, 0.0, 50.0, 0.1, 0.2, 0.1, 0.1),
            (-0.0, 100.0, 50.0, 0.1, -0.0, 0.1, 0.1), (500.0, 100.0, 50.0, 100.0, 50.0, 50.0, 10.0),
            (1e308, 1e308, 50.0, 1e308, 1e308, 1e308, 1.0), (500.0, 100.0, 50.0, 0.1, 0.2, 0.1, 1e300)]
CONVERGENCE = ((500.0, 0.0), (50.0, 0.3, 0.5, 0.2))
CONV_DT = [0.5, 0.25, 0.125, 0.0625, 0.03125]


def emit():
    m = g.Module("pharmacokinetics")
    edges = {"half_life": [(LN_2,), (0.35,), (1.0,), (5e-324,), (1e308,), (0.1,)],
             "elimination_rate": [(1.0,), (2.0,), (5e-324,), (1e308,), (LN_2,)],
             "auc_iv_bolus": [(500.0, 50.0, 0.1), (1e308, 5e-324, 5e-324), (5e-324, 1e308, 1e308)],
             "iv_bolus_concentration": [(500.0, 50.0, 0.1, 0.0), (500.0, 50.0, 0.1, 1.0), (500.0, 50.0, 0.1, 2.0),
                                        (350.0, 17.5, LN_2 / 2.0, 2.0), (500.0, 50.0, 0.1, LN_2 / 0.1),
                                        (500.0, 50.0, 0.1, -0.0), (500.0, 50.0, 10.0, 1e3), (1e308, 1e-308, 0.1, 1.0),
                                        (500.0, 50.0, 1e-300, 1e300)],
             "oral_concentration": oral_edges(), "oral_tmax": tmax_edges(),
             "oral_cmax": [(500.0, 1.0, 50.0, 1.0, 0.1), (500.0, 0.8, 50.0, 0.3, 0.3), (500.0, 0.9, 40.0, 0.1, 1.0),
                           (500.0, nxt(1.0), 50.0, 1.0, 0.1), (500.0, 1.0, 50.0, 0.5 + 1e-12, 0.5)],
             "plasma_concentration": [(500.0, 100.0, 50.0), (500.0, 0.0, 0.0), (-1.0, 0.0, 2.0), (500.0, 0.0, 5e-324)]}
    for fn, (model, ranges, cls) in FUNCS.items():
        r = Ranges(hash_seed("pharmacokinetics::" + fn))
        base = [r.draw(s) for s in ranges]
        pts = [tuple(r.draw(s) for s in ranges) for _ in range(200)] + edges[fn]
        for j in range(len(ranges)):
            for b in SPECIAL:
                a = list(base)
                a[j] = g.from_bits(b)
                pts.append(tuple(a))
        for args in pts:
            m.row(f"pharmacokinetics::{fn}", cls, [g.f(x) for x in args], _call(lambda: [F(model(*args))]))
    ra = g.XorShift64Star(hash_seed("pharmacokinetics::auc_trapezoidal"))
    for ts, cs in auc_series(ra):
        m.row("pharmacokinetics::auc_trapezoidal", "B", [g.v(len(ts))] + [g.f(x) for x in ts] + [g.v(len(cs))] +
              [g.f(x) for x in cs], _call(lambda: [F(auc_trapezoidal(ts, cs))]),
              brief=f"<{len(ts)} times, {len(cs)} concentrations>" if len(ts) > 4 else None)
    r = Ranges(hash_seed("pharmacokinetics::two_compartment_step"))
    pts = [tuple(r.draw(s) for s in TC_RANGES) for _ in range(200)] + TC_EDGES
    base = pts[0]
    for j in range(7):
        for b in SPECIAL:
            a = list(base)
            a[j] = g.from_bits(b)
            pts.append(tuple(a))
    conv = [(*CONVERGENCE[0], *CONVERGENCE[1], dt) for dt in CONV_DT]
    for rk4, suffix in ((False, ""), (True, "[hisab]")):
        for args in pts + conv:
            m.row(f"pharmacokinetics::two_compartment_step{suffix}", "B", [g.f(x) for x in args],
                  _call(lambda: [F(x) for x in two_compartment_step(*args, rk4=rk4)]),
                  "convergence: two-compartment" if args in conv else None)
    fields = {name: [(f, "f64") for f, _ in rustsrc.struct_fields("pharmacokinetics", name)] for name, _ in STRUCTS}
    samples = {"TwoCompartmentState": [(500.0, 100.0), (0.0, -0.0), (1e-7, 1e21), (0.1, 0.30000000000000004)],
               "TwoCompartmentParams": [(50.0, 0.1, 0.2, 0.1), (17.5, 0.34657359027997264, 0.0, 0.0),
                                        (1e16, 1e-5, 2.5e-308, 123456789.0)]}
    for name, _ in STRUCTS:
        struct_rows(m, name, fields[name], samples[name])
    data = D.header("pharmacokinetics", "pharmacokinetics.rs's structs' field names", "m_pharmacokinetics.py", enums=False)
    for name, var in STRUCTS:
        data += D.fields_section("pharmacokinetics", name, var, [f for f, _ in fields[name]])
    return m, {"src/pharmacokinetics_data.cyr": "\n".join(data)}
