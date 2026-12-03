"""ADR 006's closed-form accuracy reference (port plan §5.1, M5 part 4; bridge.rs's joined at M7 part 1): every closed
form of M2–M5 and M7 against its exact formula, called by validate.py for each module that has them.

A golden row is jivanu 1.1.0's algorithm evaluated accurately (binary64 operations, correctly rounded primitives), and
the port reproduces it at 0 ulp. This measures how far that answer is from the mathematical one: the function's formula
at the row's binary64 inputs, rounded nowhere. A rational formula is evaluated exactly (fractions). One with exp, ln or
a real power is evaluated in `decimal` (libmpdec, correctly rounded at any precision; mpmath is not in the stdlib-only
tooling) from 60 digits, the precision doubled until two evaluations agree to 40 digits. The formulas are the doc
comments' (attachment_rate, which has none, is its expression), and exact evaluation makes their operation order
immaterial; where one cancels, it is written in a form that does not (the logistic denominator, the Bateman difference,
c/MIC − 1, 1 − 1/R₀), so that a cancellation never decides the precision.

A row's error is e = |golden − f(x)| / ulp(f(x)), binary64's ulp at the exact value. It is weighed against the row's
condition: κ, the formula's componentwise relative condition number Σ|xᵢ·∂f/∂xᵢ| / |f| (central differences on the
exact formula), plus A, the amplification the source's own form adds where it has one:

    logistic_growth, baranyi_roberts   A = |N − K| / K    the denominator 1 + ((K − n₀)/n₀)·e^(−μt) cancels when n₀ > K
    gompertz                           A = |ln(N / n₀)|   the exponent it exponentiates, rounded first
    steady_state_trough                A = 1/(e^(k_e·τ) − 1)   its 1 − e^(−k_e·τ) cancels when k_e·τ is small
    multi_dose_concentration           A = doses summed − 1     a left-to-right sum's rounding grows with its terms

A guard the source decides on a value it rounded first (C₀ = dose / V_d against the MIC, a dose's time k·τ against t, a
biofilm stage's effective MIC) is decided as the source decides it: the reference measures the value on the branch
taken. An input that is a count or a table's factor (the doses, the stage's multiplier: FIXED) is held fixed in κ.

Each function has a fixed bound on c = e / (1 + κ + A) (BOUND: ADR 006's table, which may only tighten), and the
functions that are one correctly rounded operation on their inputs must be within 0.5 ulp (CORRECTLY_ROUNDED).

Outside the reference's domain, counted and not bounded: a value with a subnormal input; a value whose exact value is
beyond binary64's normal range (one that rounds past f64::MAX must be ±inf in the row; one below 2^-1022 is counted);
and a value where an intermediate leaves the range: ±inf or NaN where the exact value is finite, or 0 where it is not,
or nonzero where it is 0. That last kind is accepted only when an input's magnitude is beyond 2^±511, where a product or
quotient of two inputs can overflow or underflow, or where the source form's own cancellation has taken every digit
(A ≥ 2⁵³: the trough at k_e·τ below 2⁻⁵³ is ∞); anywhere else it is a failure.
"""
import decimal
import math
import struct
from decimal import Decimal as D
from fractions import Fraction as Q

MIN_NORMAL = Q(2) ** -1022
OVERFLOW = Q(2) ** 1024 - Q(2) ** 970        # an exact value at or past this rounds to ±inf
EXTREME = (2.0 ** -511, 2.0 ** 511)          # an input outside these can push a product or quotient out of range
H_Q = Q(1, 2 ** 64)                          # the relative step of the central differences
H_D = D("1e-20")


# ── the formulas ──
# Each takes its inputs as exact numbers (Fraction for a rational formula, Decimal otherwise) and returns the value or
# a tuple of values. A guard that returns a constant returns it exactly; branches on the inputs follow the doc comments.

def _max0(x):
    return x if x > 0 else x * 0


def _clamp01(x):
    return x * 0 if x < 0 else x / x if x > 1 else x


def _monod(s, mu, k):
    return mu * s / (k + s)


def _r_star(mu, k, d):
    return k * d / (mu - d)


def _ctmi(t, t_min, t_opt, t_max):
    """Rosso's cardinal temperature model with inflection."""
    if t <= t_min or t >= t_max:
        return Q(0)
    num = (t - t_max) * (t - t_min) ** 2
    den = (t_opt - t_min) * ((t_opt - t_min) * (t - t_opt) - (t_opt - t_max) * (t_opt + t_min - 2 * t))
    return _clamp01(num / den)


PH_GUARD = Q(1e-15)                          # cardinal_ph's |denominator| < 1e-15 → 0, the source's binary64 literal


def _cpm(ph, lo, opt, hi):
    """The cardinal pH model."""
    if ph <= lo or ph >= hi:
        return Q(0)
    num = (ph - lo) * (ph - hi)
    den = num - (ph - opt) ** 2
    return Q(0) if abs(den) < PH_GUARD else _clamp01(num / den)


def _fic(a, a_alone, b, b_alone):
    return a / a_alone + b / b_alone


def _trapezoid(*tc):
    n = len(tc) // 2
    t, c = tc[:n], tc[n:]
    return sum(((c[k] + c[k + 1]) / 2 * (t[k + 1] - t[k]) for k in range(n - 1)), Q(0))


def _trapezoid_grad(*tc):
    """The trapezoid sum's partials (it is linear in each input): ∂/∂cₖ = (tₖ₊₁ − tₖ₋₁)/2 and ∂/∂tₖ = (cₖ₋₁ − cₖ₊₁)/2,
    with t₋₁ = t₀, tₙ = tₙ₋₁, c₋₁ = −c₀ and cₙ = −cₙ₋₁ at the ends. κ needs a few digits, so floats; the O(n²) central
    differences cost seconds per file."""
    n = len(tc) // 2
    t, c = tc[:n], tc[n:]
    gt = [((c[k - 1] if k else -c[k]) - (c[k + 1] if k < n - 1 else -c[k])) / 2 for k in range(n)]
    gc = [((t[k + 1] if k < n - 1 else t[k]) - (t[k - 1] if k else t[k])) / 2 for k in range(n)]
    return gt + gc


GRADIENT = {"pharmacokinetics::auc_trapezoidal": _trapezoid_grad}

RATIONAL = {
    "growth::monod_kinetics": _monod,
    "growth::chemostat_steady_state": lambda d, mu, k, s_r, y: (_max0(y * (s_r - _r_star(mu, k, d))),
                                                                _r_star(mu, k, d)),
    "growth::ratkowsky_temperature": lambda b, t, t_min: Q(0) if t <= t_min else (b * (t - t_min)) ** 2,
    "growth::cardinal_temperature": _ctmi,
    "growth::cardinal_ph": _cpm,
    "growth::maintenance_substrate_rate": lambda mu, y, m: mu / y + m,
    "growth::apparent_yield": lambda mu, y, m: mu * y / (mu + m * y),
    "growth::tilman_r_star": _r_star,
    "growth::cross_feeding_growth": lambda n_a, mu_a, y, mu_b, k_b: _monod(y * n_a * mu_a, mu_b, k_b),
    "biofilm::diffusion_through_matrix": lambda n, dz, dif: dif * n / dz,
    "biofilm::attachment_rate": lambda se, flow: _clamp01(se) / (1 + flow),
    "metabolism::michaelis_menten": _monod,
    "metabolism::lineweaver_burk": lambda v, s: (1 / s, 1 / v),
    "metabolism::lineweaver_burk_line": lambda v_max, k_m: (k_m / v_max, 1 / v_max),
    "metabolism::competitive_inhibition": lambda s, v, k, i, k_i: v * s / (k * (1 + i / k_i) + s),
    "metabolism::uncompetitive_inhibition": lambda s, v, k, i, k_i: v * s / (k + s * (1 + i / k_i)),
    "metabolism::noncompetitive_inhibition": lambda s, v, k, i, k_i: v * s / ((k + s) * (1 + i / k_i)),
    "genetics::mutation_rate": lambda m, bases, gens: m / (bases * gens),
    "genetics::hardy_weinberg": lambda p: (p * p, 2 * p * (1 - p), (1 - p) ** 2),
    "genetics::selection_coefficient": lambda f_m, f_w: (f_m - f_w) / f_w,
    "epidemiology::r_naught": lambda beta, gamma: beta / gamma,
    "epidemiology::herd_immunity_threshold": lambda r0: (r0 - 1) / r0,
    "epidemiology::case_fatality_rate": lambda deaths, cases: deaths / cases,
    "epidemiology::effective_r": lambda r0, cov: r0 * (1 - cov),
    "epidemiology::critical_vaccination_coverage": lambda r0: _max0((r0 - 1) / r0),
    "pharmacokinetics::auc_iv_bolus": lambda dose, v_d, k_e: dose / (v_d * k_e),
    "pharmacokinetics::auc_trapezoidal": _trapezoid,
    "pharmacokinetics::plasma_concentration": lambda central, _peripheral, v_c: central / v_c,
    "resistance::resistance_transfer_rate": lambda donor, contact, eff: donor * contact * eff,
    "resistance::fic_index": _fic,
    "resistance::fic_interaction": _fic,
    "resistance::checkerboard": _fic,         # cell by cell (_cases)
    "bridge::cmax_mic_ratio": lambda dose, v_d, mic: dose / (v_d * mic),
    "bridge::auc_mic_ratio": lambda dose, v_d, k_e, mic: dose / (v_d * k_e * mic),
    "bridge::dose_for_cmax_mic": lambda ratio, v_d, mic: ratio * v_d * mic,
    "bridge::biofilm_limited_growth": lambda mu, k_s, s, dz, dif: _monod(dif * s / dz, mu, k_s),
    "bridge::chemical_half_life_to_pk": lambda k: k,          # ln 2 / (ln 2 / k)
}

_LN2 = {}


def _ln2():
    p = decimal.getcontext().prec
    if p not in _LN2:
        _LN2[p] = (D(2).ln(), D(1).exp())
    return _LN2[p]


def _em1(x):
    """e^x − 1 without cancellation: the series below |x| = 2⁻¹⁰ (above it the subtraction costs at most 3 digits)."""
    if abs(x) >= D(2) ** -10:
        return x.exp() - 1
    term, total, k = x, x, 1
    eps = D(10) ** -(decimal.getcontext().prec + 5)
    while abs(term) > eps * abs(total):
        k += 1
        term = term * x / k
        total += term
    return total


def _logistic(n0, cap, x):
    """K·n₀ / (n₀ + (K − n₀)·e^(−x)): for x ≥ 0 its denominator written n₀·(1 − e^(−x)) + K·e^(−x), two terms ≥ 0."""
    if cap == n0:
        return n0
    if x >= 0:
        return cap * n0 / (n0 * -_em1(-x) + cap * (-x).exp())
    return cap * n0 / (n0 + (cap - n0) * (-x).exp())


def _gompertz(n0, n_max, mu, lag, t):
    """Zwietering's modified Gompertz curve on ln N: ln N = ln n₀ + A·exp(−exp(μ·e·(λ − t)/A + 1)), A = ln(n_max/n₀)."""
    a = (n_max / n0).ln()
    x = mu * _ln2()[1] * (lag - t) / a + 1
    return n0 * (a * (-x.exp()).exp()).exp()


def _hill(s, v, k, n):
    return D(0) if s <= 0 else v / (1 + (k / s) ** n)


def _oral(dose, f, v_d, k_a, k_e, t):
    """The Bateman function F·D·k_a / (V·(k_a − k_e))·(e^(−k_e·t) − e^(−k_a·t)), its difference written as
    e^(−min·t)·(1 − e^(−|k_a − k_e|·t)); at k_a = k_e its limit F·D·k·t·e^(−k·t) / V."""
    if k_a == k_e:
        return f * dose * k_a / v_d * t * (-k_e * t).exp()
    gap = abs(k_a - k_e)
    return f * dose * k_a / v_d * (-min(k_a, k_e) * t).exp() * -_em1(-gap * t) / gap


def _tmax(k_a, k_e):
    return 1 / k_e if k_a == k_e else (k_a / k_e).ln() / (k_a - k_e)


def _kill(c, mic, k):
    return D(1) if c <= mic else (-k * (c - mic) / mic).exp()


def _fl(q):
    """The binary64 nearest the exact q, ±inf past the range: an intermediate the source rounds, then branches on."""
    q = Q(q)
    if abs(q) >= OVERFLOW:
        return math.inf if q > 0 else -math.inf
    return float(q)


def _at_most(q, limit):
    """The source's `fl(q) <= limit` for an exact q ≥ 0 (C₀ = dose / V_d, a stage's effective MIC, a dose time)."""
    r = _fl(q)
    return not math.isinf(r) and Q(r) <= Q(limit)


def _t_mic(dose, v_d, k_e, mic):
    """T>MIC = ln(C₀ / MIC) / k_e, 0 where the source's C₀ = dose / V_d is at most the MIC."""
    if _at_most(Q(dose) / Q(v_d), mic):
        return D(0)
    return (dose / (v_d * mic)).ln() / k_e


def _dq(q):
    """An exact Fraction as a Decimal at the context's precision: a difference taken exactly first, so that inputs of
    more digits than the precision (10³⁰⁸ has 309) never cancel in it."""
    return D(q.numerator) / D(q.denominator)


def _multi(dose, v_d, k_e, tau, n, t):
    """Σ (dose / V_d)·e^(−k_e·(t − k·τ)) over the doses k < n given by t (the source's k·τ ≤ t on its rounded k·τ)."""
    total = D(0)
    for k in range(int(n)):
        if not _at_most(Q(tau) * k, t):
            break
        total += dose / v_d * (-k_e * _dq(Q(t) - Q(tau) * k)).exp()
    return total


def _biofilm_kill(c, mic, k, mult):
    """The kill curve at the effective MIC = MIC·multiplier (the source's guard on its rounded product)."""
    eff = Q(mic) * Q(mult)
    if _at_most(Q(c), _fl(eff)):
        return D(1)
    return (-k * _dq(Q(c) - eff) / _dq(eff)).exp()


GAS_CONSTANT = D("8.314462618")              # kimiya 1.2.0's GAS_CONSTANT (J/(mol·K)), its literal


def _arrhenius(ea, t, t_ref):
    """k(T) / k(T_ref) = exp(−Ea/R·(1/T − 1/T_ref)), the difference written (T_ref − T)/(T·T_ref)."""
    return (-ea / GAS_CONSTANT * (t_ref - t) / (t * t_ref)).exp()


def _h_cpm(h, lo, opt, hi):
    """The cardinal pH model at pH = −log₁₀[H⁺], its bounds decided on the source's rounded pH (as `_at_most`)."""
    ph = -h.log10()
    ph_src = _fl(Q(ph))
    if Q(ph_src) <= Q(lo) or Q(ph_src) >= Q(hi):
        return D(0)
    num = (ph - lo) * (ph - hi)
    den = num - (ph - opt) ** 2
    return D(0) if abs(den) < D(1e-15) else _clamp01(num / den)


def _tk_ode(n, cap, r, c, e_max, ec50, h, dt):
    """One forward-Euler step of dN/dt = r·N·(1 − N/K) − Emax(C)·N, at least 0."""
    return _max0(n + (r * n * (1 - n / cap) - _hill(c, e_max, ec50, h) * n) * dt)


TRANSCENDENTAL = {
    "growth::exponential_growth": lambda n0, r, t: n0 * (r * t).exp(),
    "growth::logistic_growth": lambda n0, r, cap, t: _logistic(n0, cap, r * t),
    "growth::doubling_time": lambda r: _ln2()[0] / r,
    "growth::baranyi_roberts": lambda n0, n_max, mu, lag, t: n0 if t <= lag else _logistic(n0, n_max, mu * (t - lag)),
    "growth::gompertz": _gompertz,
    "metabolism::hill_equation": _hill,
    "metabolism::emax_model": _hill,
    "pharmacokinetics::half_life": lambda k_e: _ln2()[0] / k_e,
    "pharmacokinetics::elimination_rate": lambda t_half: _ln2()[0] / t_half,
    "pharmacokinetics::iv_bolus_concentration": lambda dose, v_d, k_e, t: dose / v_d * (-k_e * t).exp(),
    "pharmacokinetics::oral_concentration": _oral,
    "pharmacokinetics::oral_tmax": _tmax,
    "pharmacokinetics::oral_cmax": lambda dose, f, v_d, k_a, k_e: _oral(dose, f, v_d, k_a, k_e, _tmax(k_a, k_e)),
    "resistance::kill_curve": _kill,
    "resistance::combination_kill_curve": lambda ca, mic_a, ka, cb, mic_b, kb: (_kill(ca, mic_a, ka) *
                                                                                 _kill(cb, mic_b, kb)),
    "bridge::time_above_mic": _t_mic,
    "bridge::regrowth_time": _t_mic,
    "bridge::post_antibiotic_effect": lambda cmax, mic, pae: D(0) if cmax <= mic else pae * (cmax / mic).ln(),
    "bridge::multi_dose_concentration": _multi,
    "bridge::steady_state_trough": lambda dose, v_d, k_e, tau: dose / v_d / _em1(k_e * tau),
    "bridge::biofilm_kill_curve": _biofilm_kill,
    "bridge::time_kill_ode_step": _tk_ode,
    "bridge::arrhenius_growth_modifier": _arrhenius,
    "bridge::h_concentration_to_growth_modifier": _h_cpm,
    "bridge::temperature_adjusted_michaelis_menten": lambda s, v, k_m, ea, t, t_ref: _monod(
        s, v * _arrhenius(ea, t, t_ref), k_m),
}

_LN_MIN_NORMAL, _LN_MAX = -708.3964185322641, 709.782712893384   # ln 2⁻¹⁰²², ln f64::MAX


def _arrhenius_out(ea, t, t_ref):
    """The source's k(T) or k(T_ref) is subnormal, 0 or ∞: its exponent −Ea / (R·T), rounded as the source rounds it
    (binary64 R), outside [ln 2⁻¹⁰²², ln f64::MAX]."""
    return any(not _LN_MIN_NORMAL <= -ea / (8.314462618 * temp) <= _LN_MAX for temp in (t, t_ref))


# Rows where the source form's own intermediate leaves binary64's normal range though the value need not: counted, not
# bounded (the Arrhenius ratio of two exponentials, ADR 006's M7 part 2 amendment).
SOURCE_RANGE = {"bridge::arrhenius_growth_modifier": lambda x: _arrhenius_out(*x),
                "bridge::temperature_adjusted_michaelis_menten": lambda x: _arrhenius_out(*x[3:6])}

# Inputs held fixed in κ: a count and a stage's multiplier are no measured quantity.
FIXED = {"bridge::multi_dose_concentration": {4}, "bridge::biofilm_kill_curve": {3}}

def _doses_summed(x):
    """How many terms multi_dose_concentration's loop adds at (…, τ, n, t): k < n while the rounded k·τ ≤ t."""
    tau, n, t = x[3], x[4], x[5]
    k = 0
    while k < n and tau * k <= t:
        k += 1
    return k


# The source form's own amplification, from the inputs (floats) and the exact value (a Fraction).
AMPLIFY = {
    "growth::logistic_growth": lambda x, w: abs(float(w) - x[2]) / x[2],
    "growth::baranyi_roberts": lambda x, w: abs(float(w) - x[1]) / x[1],
    "growth::gompertz": lambda x, w: abs(_log(w) - math.log(x[0])),
    "bridge::steady_state_trough": lambda x, w: 1.0 / math.expm1(x[2] * x[3]) if x[2] * x[3] > 0 else math.inf,
    "bridge::multi_dose_concentration": lambda x, w: max(_doses_summed(x) - 1, 0),
}

CORRECTLY_ROUNDED = {"metabolism::lineweaver_burk", "metabolism::lineweaver_burk_line", "epidemiology::r_naught",
                     "pharmacokinetics::plasma_concentration"}

# c = e / (1 + κ + A) per function: ADR 006's bounds, fixed at M5 part 4 (bridge's at M7 parts 1–2) as the first step of
# 0.5, 1, 2, 5 at or above 1.5 times the worst measured c. A bound may only tighten.
BOUND = {
    "growth::exponential_growth": 1, "growth::logistic_growth": 2, "growth::doubling_time": 1,
    "growth::monod_kinetics": 1, "growth::chemostat_steady_state": 1, "growth::baranyi_roberts": 1,
    "growth::gompertz": 2, "growth::ratkowsky_temperature": 1, "growth::cardinal_temperature": 5,
    "growth::cardinal_ph": 2, "growth::maintenance_substrate_rate": 0.5, "growth::apparent_yield": 1,
    "growth::tilman_r_star": 1, "growth::cross_feeding_growth": 1,
    "biofilm::diffusion_through_matrix": 0.5, "biofilm::attachment_rate": 2,
    "metabolism::michaelis_menten": 1, "metabolism::competitive_inhibition": 1,
    "metabolism::uncompetitive_inhibition": 2, "metabolism::noncompetitive_inhibition": 2,
    "metabolism::hill_equation": 2, "metabolism::emax_model": 2,
    "genetics::mutation_rate": 0.5, "genetics::hardy_weinberg": 2, "genetics::selection_coefficient": 2,
    "epidemiology::herd_immunity_threshold": 1, "epidemiology::case_fatality_rate": 0.5,
    "epidemiology::effective_r": 0.5, "epidemiology::critical_vaccination_coverage": 1,
    "pharmacokinetics::half_life": 1, "pharmacokinetics::elimination_rate": 1,
    "pharmacokinetics::iv_bolus_concentration": 1, "pharmacokinetics::oral_concentration": 1,
    "pharmacokinetics::oral_tmax": 2, "pharmacokinetics::oral_cmax": 1, "pharmacokinetics::auc_iv_bolus": 0.5,
    "pharmacokinetics::auc_trapezoidal": 1,
    "resistance::kill_curve": 1, "resistance::resistance_transfer_rate": 0.5, "resistance::fic_index": 1,
    "resistance::fic_interaction": 0.5, "resistance::combination_kill_curve": 1, "resistance::checkerboard": 1,
    "bridge::time_above_mic": 1, "bridge::regrowth_time": 1, "bridge::cmax_mic_ratio": 0.5,
    "bridge::auc_mic_ratio": 0.5, "bridge::dose_for_cmax_mic": 0.5, "bridge::multi_dose_concentration": 1,
    "bridge::steady_state_trough": 1, "bridge::biofilm_limited_growth": 2, "bridge::biofilm_kill_curve": 0.5,
    "bridge::post_antibiotic_effect": 1, "bridge::time_kill_ode_step": 0.5,
    "bridge::arrhenius_growth_modifier": 2, "bridge::h_concentration_to_growth_modifier": 2,
    "bridge::temperature_adjusted_michaelis_menten": 2, "bridge::chemical_half_life_to_pk": 1,
}

# The golden module holding each function's rows: its Rust module, but for the four kimiya bridges (bridge_kimiya.tsv,
# replayed by the harness that links kimiya; M7 part 2).
GOLDEN = {f"bridge::{fn}": "bridge_kimiya" for fn in (
    "arrhenius_growth_modifier", "h_concentration_to_growth_modifier", "temperature_adjusted_michaelis_menten",
    "chemical_half_life_to_pk")}


def golden_module(fn):
    return GOLDEN.get(fn, fn.split("::")[0])


MODULES = sorted({golden_module(fn) for fn in list(RATIONAL) + list(TRANSCENDENTAL)})


# ── exact evaluation ──

def _ctx(prec):
    c = decimal.Context(prec=prec, Emax=decimal.MAX_EMAX, Emin=decimal.MIN_EMIN)
    c.traps[decimal.Overflow] = False           # an overflow is +inf, as binary64's
    return c


def _tuple(r):
    return r if isinstance(r, tuple) else (r,)


def _q(v):
    """A Decimal as a Fraction; one far outside binary64's range (|exponent| > 400) as a stand-in of its sign and
    side, so that an exp of −10⁸ does not become a 10⁸-digit integer: ±2·OVERFLOW, or ±10⁻⁴⁰⁰."""
    if v.is_infinite() or (v != 0 and v.adjusted() > 400):
        return 2 * OVERFLOW * (1 if v > 0 else -1)
    if v != 0 and v.adjusted() < -400:
        return Q(1 if v > 0 else -1, 10 ** 400)
    return Q(v)


def _dec_at(f, xs, prec):
    with decimal.localcontext(_ctx(prec)):
        return tuple(+v for v in _tuple(f(*xs)))


def _agree(a, b):
    return a == b or (b != 0 and abs(a - b) <= abs(b) * D("1e-40"))


def exact(fn, xs):
    """(the exact values as Fractions (_q), the decimal precision used: 0 for a rational formula)."""
    if fn in RATIONAL:
        return tuple(_tuple(RATIONAL[fn](*[Q(x) for x in xs]))), 0
    f = TRANSCENDENTAL[fn]
    ds = [D(x) for x in xs]
    p, a = 60, _dec_at(f, ds, 60)
    while p < 10_000:
        b = _dec_at(f, ds, 2 * p)
        p *= 2
        if all(_agree(x, y) for x, y in zip(a, b)):
            return tuple(_q(v) for v in b), p
        a = b
    raise ArithmeticError(f"{fn}: no agreement at {p} digits")


def kappa(fn, xs, k, w, prec):
    """Σ|xᵢ·∂f/∂xᵢ| / |f| for output k, by central differences on the exact formula; None at f = 0."""
    if w == 0:
        return None
    if fn in GRADIENT:
        return sum(abs(x * d) for x, d in zip(xs, GRADIENT[fn](*xs))) / abs(float(w))
    total = Q(0)
    if fn in RATIONAL:
        f, qs = RATIONAL[fn], [Q(x) for x in xs]
        for i, x in enumerate(qs):
            if x != 0 and i not in FIXED.get(fn, ()):
                up, dn = list(qs), list(qs)
                up[i], dn[i] = x * (1 + H_Q), x * (1 - H_Q)
                total += abs(_tuple(f(*up))[k] - _tuple(f(*dn))[k]) / (2 * H_Q)
        return float(total / abs(w))
    f, ds = TRANSCENDENTAL[fn], [D(x) for x in xs]
    with decimal.localcontext(_ctx(prec + 40)):
        s = D(0)
        for i, x in enumerate(ds):
            if x != 0 and i not in FIXED.get(fn, ()):
                up, dn = list(ds), list(ds)
                up[i], dn[i] = x * (1 + H_D), x * (1 - H_D)
                s += abs(_tuple(f(*up))[k] - _tuple(f(*dn))[k]) / (2 * H_D)
        return float(s / abs(_tuple(f(*ds))[k]))


def _log(q):
    """ln |q| for a Fraction of any size."""
    n, d = abs(q.numerator), q.denominator
    sh = n.bit_length() - d.bit_length()
    return math.log(float(Q(n, d) / Q(2) ** sh)) + sh * math.log(2)


def ulp(q):
    """binary64's ulp at the exact value q (2^-1074 below the normal range)."""
    a = abs(q)
    if a < MIN_NORMAL:
        return Q(2) ** -1074
    e = a.numerator.bit_length() - a.denominator.bit_length()
    if Q(2) ** e > a:
        e -= 1
    return Q(2) ** (e - 52)


# ── the rows ──

def _f(tok):
    return struct.unpack("<d", struct.pack("<Q", int(tok[2:], 16)))[0]


def _num(tok):
    return _f(tok) if tok.startswith("f:") else int(tok[2:])


def _vec(toks, i):
    n = int(toks[i][2:])
    return [_f(t) for t in toks[i + 1:i + 1 + n]], i + 1 + n


def _cases(fn, ins, outs, stages):
    """(inputs, output index, golden token) for each value a row checks; nothing for a refusal. `stages` maps a
    BiofilmStage to its MIC multiplier (the module's own `biofilm_mic_multiplier` rows, which validate.py checks against
    the source)."""
    if not outs or outs[0].startswith("E:"):
        return
    if fn == "pharmacokinetics::auc_trapezoidal":
        t, i = _vec(ins, 0)
        c, _ = _vec(ins, i)
        yield t + c, 0, outs[0]
    elif fn == "resistance::checkerboard":
        a, i = _vec(ins, 0)
        b, i = _vec(ins, i)
        mic_a, mic_b = _f(ins[i]), _f(ins[i + 1])
        j = 1
        for ca in a:
            j += 1                                # the row's v:<len>
            for cb in b:
                yield [ca, mic_a, cb, mic_b], 0, outs[j]
                j += 1
    elif fn == "bridge::biofilm_kill_curve":
        yield [_f(t) for t in ins[:3]] + [stages[ins[3].split(".", 1)[1]]], None, outs
    else:
        yield [_num(t) for t in ins], None, outs


def check(module, rows):
    """Every closed form of the module against its exact formula; prints the record, returns the failure count."""
    stats = {}
    bad = 0
    stages = {ins[0].split(".", 1)[1]: _f(outs[0]) for fn, _c, ins, outs in rows
              if fn == "bridge::biofilm_mic_multiplier"}
    for fn, _cls, ins, outs in rows:
        if fn not in RATIONAL and fn not in TRANSCENDENTAL:
            continue
        for xs, k_only, got_toks in _cases(fn, ins, outs, stages):
            if any(isinstance(x, float) and not math.isfinite(x) for x in xs):
                continue
            st = stats.setdefault(fn, {"n": 0, "cr": 0, "worst": (0.0, 0.0, 0.0), "c": 0.0, "sub_in": 0, "big": 0,
                                       "tiny": 0, "range": 0, "cancelled": 0, "source": 0})
            if fn in SOURCE_RANGE and SOURCE_RANGE[fn](xs):
                st["source"] += 1
                continue
            try:
                want, prec = exact(fn, xs)
            except (ArithmeticError, ZeroDivisionError) as exc:
                bad += 1
                print(f"  closed form {fn}{tuple(xs)}: {exc!r}")
                continue
            for k, w in enumerate(want):
                if k_only is not None:
                    tok = got_toks
                elif k < len(got_toks) and got_toks[k].startswith("f:"):
                    tok = got_toks[k]
                else:
                    continue
                got = _f(tok)
                why = _classify(xs, w, got)
                if why == "fail" and fn in AMPLIFY and AMPLIFY[fn](xs, w) >= 2.0 ** 53:
                    why = "cancelled"                # the source form's own cancellation took every digit (A ≥ 2⁵³)
                if why == "fail":
                    bad += 1
                    print(f"  closed form {fn}{tuple(xs)}[{k}]: golden {got!r} where the exact value is {_fl(w)!r}")
                    continue
                if why:
                    st[why] += 1
                    continue
                err = abs(Q(got) - w) / ulp(w)
                e = float(err) if err < 2 ** 1000 else math.inf
                kp = kappa(fn, xs, k, w, prec) if w != 0 else 0.0
                amp = AMPLIFY[fn](xs, w) if fn in AMPLIFY and w != 0 else 0.0
                c = e / (1.0 + kp + amp)
                st["n"] += 1
                st["cr"] += err <= Q(1, 2)
                st["worst"] = max(st["worst"], (e, kp, amp))
                st["c"] = max(st["c"], c)
                limit = BOUND.get(fn)
                if fn in CORRECTLY_ROUNDED and err > Q(1, 2):
                    bad += 1
                    print(f"  closed form {fn}{tuple(xs)}[{k}]: {e:.3g} ulp, not correctly rounded")
                elif limit is not None and c > limit:
                    bad += 1
                    print(f"  closed form {fn}{tuple(xs)}[{k}]: {e:.3g} ulp at κ {kp:.3g}, A {amp:.3g} "
                          f"(c {c:.3g}, bound {limit})")
    for fn, st in sorted(stats.items()):
        bound = "≤ 0.5 ulp" if fn in CORRECTLY_ROUNDED else f"c ≤ {BOUND.get(fn)}"
        out = [f"{st[x]} {label}" for x, label in (("sub_in", "subnormal input"), ("tiny", "subnormal value"),
                                                   ("big", "overflow"), ("range", "intermediate out of range"),
                                                   ("cancelled", "the source form cancelled"),
                                                   ("source", "the source form's intermediate out of range"))
               if st[x]]
        e, kp, amp = st["worst"]
        print(f"    {fn.split('::')[1]:30} {st['n']:5} values, {st['cr']:5} correctly rounded, worst {e:9.3g} ulp "
              f"(κ {kp:.3g}{f', A {amp:.3g}' if fn in AMPLIFY else ''}), c {st['c']:.3f} ({bound})"
              + (f"; outside: {', '.join(out)}" if out else ""))
    missing = sorted(fn for fn in list(RATIONAL) + list(TRANSCENDENTAL)
                     if golden_module(fn) == module and fn not in stats)
    for fn in missing:
        bad += 1
        print(f"  closed form {fn}: no golden row")
    for fn in sorted(stats):
        if fn not in BOUND and fn not in CORRECTLY_ROUNDED:
            bad += 1
            print(f"  closed form {fn}: no bound")
        if stats[fn]["n"] == 0:
            # Every value outside the reference's domain: the bound checked nothing (jivanu 2.0.1, audit T10).
            bad += 1
            print(f"  closed form {fn}: no golden value inside the reference's domain")
    return bad


def _classify(xs, w, got):
    """None for a row the bound covers; else why it is outside the reference's domain, or "fail"."""
    if any(isinstance(x, float) and x != 0 and abs(x) < 2.2250738585072014e-308 for x in xs):
        return "sub_in"
    if abs(w) >= OVERFLOW:
        return "big" if math.isinf(got) and (got > 0) == (w > 0) else "fail"
    if w != 0 and abs(w) < MIN_NORMAL:
        return "tiny"
    extreme = any(isinstance(x, float) and x != 0 and not EXTREME[0] <= abs(x) <= EXTREME[1] for x in xs)
    if got != got or math.isinf(got) or (got == 0) != (w == 0):
        return "range" if extreme else "fail"
    return None
