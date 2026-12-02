"""Model 1 of growth.rs (M2 part 1a): jivanu 1.1.0's closed-form growth functions in the source's operation order
(rust-old/src/growth.rs, read as text), binary64 arithmetic (Python's float operators are IEEE round-to-nearest-even)
with every transcendental correctly rounded (mpfr.py). validate.py checks every row against a second model that
shares none of this (exact rationals per operation, the decimal exp and ln).

Each function returns its Ok value or raises Err(variant). The validators are error.rs's: `validate_finite` (NaN or
±inf refused), `validate_positive` (finite and > 0), `validate_non_negative` (finite and >= 0, −0 included), each a
ComputationError. `f64::max` returns the other argument for a NaN and the second on a tie of ±0 (port-parity.md §0);
`clamp` passes NaN through; `powi(x, 2)` is `x * x`. The constants are core::f64::consts' (LN_2, E) and f64::MAX.

Part 1b: competition_outcome, competition_step and n_strain_competition_step (forward Euler; with rk4=True the
`hisab` build, one step of hisab 1.4.0's RK4 from model_rk4.py, systems 4 and 6), and gillespie_birth_death on the LCG
(model_rng.py) with MPFR's ln. A u64 population saturates at 0 and 2^64 − 1; `n as f64` is Python's correctly rounded
float(int), as Rust's `as` rounds to nearest.
"""
import math

import model_rk4 as K
import model_rng
import mpfr

LN_2 = 0.6931471805599453
E = 2.718281828459045
F64_MAX = 1.7976931348623157e308


class Err(Exception):
    def __init__(self, variant):
        super().__init__(variant)
        self.variant = variant


def v_finite(x):
    if not math.isfinite(x):
        raise Err("ComputationError")


def v_positive(x):
    v_finite(x)
    if not x > 0.0:
        raise Err("ComputationError")


def v_non_negative(x):
    v_finite(x)
    if not x >= 0.0:
        raise Err("ComputationError")


def rmax(a, b):
    """Rust's f64::max: the other argument for a NaN; on equal values (±0 included) the second."""
    if b != b:
        return a
    if a != a:
        return b
    return a if a > b else b


def rclamp(x, lo, hi):
    if x < lo:
        x = lo
    if x > hi:
        x = hi
    return x


def exponential_growth(n0, rate, time):
    v_positive(n0)
    v_finite(rate)
    v_non_negative(time)
    return n0 * mpfr.exp(rate * time)


def logistic_growth(n0, rate, capacity, time):
    v_positive(n0)
    v_finite(rate)
    v_positive(capacity)
    v_non_negative(time)
    ratio = (capacity - n0) / n0
    return capacity / (1.0 + ratio * mpfr.exp(-rate * time))


def doubling_time(rate):
    v_positive(rate)
    return LN_2 / rate


def monod_kinetics(substrate, mu_max, k_s):
    v_non_negative(substrate)
    v_positive(mu_max)
    v_positive(k_s)
    return mu_max * substrate / (k_s + substrate)


def chemostat_steady_state(dilution_rate, mu_max, k_s, substrate_feed, yield_coeff):
    v_positive(dilution_rate)
    v_positive(mu_max)
    v_positive(k_s)
    v_non_negative(substrate_feed)
    v_positive(yield_coeff)
    if dilution_rate >= mu_max:
        raise Err("SimulationFailed")
    s_ss = k_s * dilution_rate / (mu_max - dilution_rate)
    x_ss = yield_coeff * (substrate_feed - s_ss)
    return rmax(x_ss, 0.0), s_ss


def baranyi_roberts(n0, n_max, mu_max, lag, t):
    v_positive(n0)
    v_positive(n_max)
    v_positive(mu_max)
    v_non_negative(lag)
    v_non_negative(t)
    if t <= lag:
        return n0
    t_eff = t - lag
    ratio = (n_max - n0) / n0
    return n_max / (1.0 + ratio * mpfr.exp(-mu_max * t_eff))


def gompertz(n0, n_max, mu_max, lag, t):
    v_positive(n0)
    v_positive(n_max)
    v_positive(mu_max)
    v_non_negative(lag)
    v_non_negative(t)
    if n_max <= n0:
        raise Err("ComputationError")
    a = mpfr.log(n_max / n0)
    exponent = (mu_max * E / a) * (lag - t) + 1.0
    ln_ratio = a * mpfr.exp(-mpfr.exp(exponent))
    return n0 * mpfr.exp(ln_ratio)


def ratkowsky_temperature(b, t_celsius, t_min):
    v_positive(b)
    v_finite(t_celsius)
    v_finite(t_min)
    if t_celsius <= t_min:
        return 0.0
    diff = t_celsius - t_min
    return b * b * diff * diff


def cardinal_temperature(t_celsius, t_min, t_opt, t_max):
    for x in (t_celsius, t_min, t_opt, t_max):
        v_finite(x)
    if t_min >= t_opt or t_opt >= t_max:
        raise Err("ComputationError")
    if t_celsius <= t_min or t_celsius >= t_max:
        return 0.0
    d = t_celsius - t_min
    num = (t_celsius - t_max) * (d * d)
    denom = (t_opt - t_min) * ((t_opt - t_min) * (t_celsius - t_opt) - (t_opt - t_max) * (t_opt + t_min - 2.0 * t_celsius))
    return rclamp(num / denom, 0.0, 1.0)


def cardinal_ph(ph, ph_min, ph_opt, ph_max):
    for x in (ph, ph_min, ph_opt, ph_max):
        v_finite(x)
    if ph_min >= ph_opt or ph_opt >= ph_max:
        raise Err("ComputationError")
    if ph <= ph_min or ph >= ph_max:
        return 0.0
    num = (ph - ph_min) * (ph - ph_max)
    d = ph - ph_opt
    denom = num - d * d
    if abs(denom) < 1e-15:
        return 0.0
    return rclamp(num / denom, 0.0, 1.0)


def maintenance_substrate_rate(mu, y_true, m_s):
    v_non_negative(mu)
    v_positive(y_true)
    v_non_negative(m_s)
    return mu / y_true + m_s


def apparent_yield(mu, y_true, m_s):
    v_positive(mu)
    v_positive(y_true)
    v_non_negative(m_s)
    q_s = mu / y_true + m_s
    return mu / q_s


def tilman_r_star(mu_max, k_s, dilution_rate):
    v_positive(mu_max)
    v_positive(k_s)
    v_positive(dilution_rate)
    if dilution_rate >= mu_max:
        raise Err("SimulationFailed")
    return k_s * dilution_rate / (mu_max - dilution_rate)


def r_star_competition_winner(mu_max_1, k_s_1, mu_max_2, k_s_2, dilution_rate):
    r1 = tilman_r_star(mu_max_1, k_s_1, dilution_rate)
    r2 = tilman_r_star(mu_max_2, k_s_2, dilution_rate)
    return r1 < r2


def cross_feeding_growth(n_a, mu_a, yield_ab, mu_max_b, k_s_b):
    v_non_negative(n_a)
    v_non_negative(mu_a)
    v_non_negative(yield_ab)
    v_positive(mu_max_b)
    v_positive(k_s_b)
    byproduct = yield_ab * n_a * mu_a
    return monod_kinetics(byproduct, mu_max_b, k_s_b)


def multi_species_chemostat(mu_max, k_s, dilution_rate):
    if len(mu_max) != len(k_s) or not mu_max:
        raise Err("ComputationError")
    v_positive(dilution_rate)
    best_idx, best = 0, F64_MAX
    for i, (mu, k) in enumerate(zip(mu_max, k_s)):
        r = tilman_r_star(mu, k, dilution_rate)
        if r < best:
            best, best_idx = r, i
    return best_idx, best


OUTCOMES = {(True, True): "Coexistence", (True, False): "Strain1Wins", (False, True): "Strain2Wins",
            (False, False): "Unstable"}
M64 = (1 << 64) - 1


def competition_outcome(r1, r2, k1, k2, alpha12, alpha21):
    v_positive(k1)
    v_positive(k2)
    v_non_negative(alpha12)
    v_non_negative(alpha21)
    ratio_12 = k1 / k2
    ratio_21 = k2 / k1
    return OUTCOMES[(alpha12 < ratio_12, alpha21 < ratio_21)]


def competition_step(n1, n2, r1, r2, k1, k2, alpha12, alpha21, dt, rk4=False):
    v_non_negative(n1)
    v_non_negative(n2)
    v_positive(r1)
    v_positive(r2)
    v_positive(k1)
    v_positive(k2)
    v_non_negative(alpha12)
    v_non_negative(alpha21)
    v_positive(dt)
    if rk4:
        y = K.rk4(4, (r1, r2, k1, k2, alpha12, alpha21), 0.0, (n1, n2), dt, 1)
        return rmax(y[0], 0.0), rmax(y[1], 0.0)
    dn1 = r1 * n1 * (1.0 - (n1 + alpha12 * n2) / k1)
    dn2 = r2 * n2 * (1.0 - (n2 + alpha21 * n1) / k2)
    return rmax(n1 + dn1 * dt, 0.0), rmax(n2 + dn2 * dt, 0.0)


def n_strain_competition_step(pops, rates, caps, alpha, dt, rk4=False):
    n = len(pops)
    if len(rates) != n or len(caps) != n or len(alpha) != n:
        raise Err("ComputationError")
    for row in alpha:
        if len(row) != n:
            raise Err("ComputationError")
    for p, r, k, row in zip(pops, rates, caps, alpha):
        v_non_negative(p)
        v_positive(r)
        v_positive(k)
        for a in row:
            v_non_negative(a)
    v_positive(dt)
    if rk4:
        return [rmax(v, 0.0) for v in K.rk4(6, (rates, caps, alpha), 0.0, pops, dt, 1)]
    dy = K.rhs(6, (rates, caps, alpha), pops)
    return [rmax(p + d * dt, 0.0) for p, d in zip(pops, dy)]


def gillespie_birth_death(n0, birth_rate, death_rate, t_end, seed):
    v_non_negative(birth_rate)
    v_non_negative(death_rate)
    v_positive(t_end)
    events = [(0.0, n0)]
    t, n = 0.0, n0
    rng = model_rng.Lcg(seed)
    while t < t_end and n > 0:
        total = (birth_rate + death_rate) * float(n)
        if total <= 0.0:
            break
        u1 = rng.next_f64()
        u2 = rng.next_f64()
        u1c = rmax(u1, 1e-15)
        dt = -(mpfr.log(u1c)) / total
        t += dt
        if t > t_end:
            break
        if u2 < birth_rate * float(n) / total:
            n = min(n + 1, M64)
        else:
            n = max(n - 1, 0)
        events.append((t, n))
    return events
