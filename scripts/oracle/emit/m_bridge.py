"""tests/golden/bridge.tsv and src/bridge_data.cyr: bridge.rs's bridges (M7 part 1), read from rust-old's text. The
four kimiya bridges are emit/m_bridge_kimiya.py's (tests/golden/bridge_kimiya.tsv, M7 part 2).

Rows (model written here: Rust's expressions in its grouping on Python's binary64 operators, exp and ln correctly
rounded from MPFR, `max` with Rust's NaN rule; what bridge.rs calls is its module's model, imported):
- the PK/PD indices `time_above_mic`, `regrowth_time` (its `Option`: the value, or `n:` for None) and
  `post_antibiotic_effect` (class C), `cmax_mic_ratio`, `auc_mic_ratio` and `dose_for_cmax_mic` (B), over seeded
  points, every special value per argument and both sides of each guard: C₀ = dose / V_d on the MIC, an ulp either
  side, and a C₀ that rounds onto it; Cmax on the MIC; an overflowing C₀ or ratio, a zero PAE constant times ln ∞;
- `multi_dose_concentration` (C): up to 40 doses and u64::MAX (the loop stops at the first dose not yet given), t on
  a dose time, an ulp either side and on a dose time that rounds (3 · 0.1), an overflowing C₀ times an underflowing
  decay (NaN, as Rust's);
- `steady_state_trough` (C) — a decay that rounds to 1 (∞) or cancels —, `biofilm_limited_growth` (B: diffusion, then
  Monod) and `time_kill_ode_step` (C: emax_model's powf), its e_max = 0 refused by emax_model after bridge.rs's own
  validation passes it;
- `biofilm_stage_growth_modifier`, `biofilm_mic_multiplier` (A) for each stage, `biofilm_kill_curve` (C) per stage,
  the concentration on each effective MIC and an ulp either side, an effective MIC that overflows;
- `iv_time_kill` and `oral_time_kill` (C): out `v:steps+1`, then each point's time, concentration and survival (the
  trapezoidal log-survival sum, P10). Rust's tests' runs, steps 0 … 200, the capacity limit and u64::MAX, a C₀ below
  and above the MIC, a run crossing it, a time that overflows mid-run, an infinite C₀, a survival that underflows to 0,
  each argument refused; and the convergence family — one IV problem above the MIC throughout at steps 8 … 128 over the
  same span — which validate.py checks against the exact integral for the trapezoid's order (2; ADR 006);
- the JSON (ADR 007) of TimeKillPoint and OralTimeKillParams.
The data file holds the stage tables (each `match` arm's literal, from the source) and the structs' field names."""
import math

import datafile as D
import golden as g
import model_growth as MG
import m_biofilm as MB
import m_metabolism as MM
import m_pharmacokinetics as MP
import m_resistance as MR
import mpfr
import rustsrc
from m_epidemiology import CAP_LIMIT, M64, struct_rows
from m_growth import SPECIAL, Ranges, hash_seed, nxt
from m_metabolism import fdiv

INF = math.inf
NAN = math.nan
STRUCTS = [("TimeKillPoint", "_JVN_TIME_KILL_POINT_FIELDS"),
           ("OralTimeKillParams", "_JVN_ORAL_TIME_KILL_PARAMS_FIELDS")]
TABLES = [("biofilm_stage_growth_modifier", "_JVN_BIOFILM_STAGE_GROWTH_MODIFIER"),
          ("biofilm_mic_multiplier", "_JVN_BIOFILM_MIC_MULTIPLIER")]
STAGES = rustsrc.enum_variants("biofilm", "BiofilmStage")
TABLE = {fn: {v: float(t) for v, t in rustsrc.fn_match("bridge", fn, "BiofilmStage").items()} for fn, _ in TABLES}


class Err(Exception):
    pass


ERRORS = (Err, MG.Err, MB.Err, MM.Err, MP.Err, MR.Err)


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


F = MP.F


# ── the model ──

def capacity(steps):
    if steps + 1 > M64 or steps + 1 > CAP_LIMIT:
        raise Err()


def time_kill(dt, steps, mic, kill_rate, conc_at):
    """bridge.rs's time_kill_trajectory: [(t, C, S)] for steps + 1 points, ln S by the trapezoid from 0.0."""
    capacity(steps)
    out = []
    log_s = 0.0
    prev = None
    for step in range(steps + 1):
        t = dt * float(step)
        c = conc_at(t)
        log_rate = mpfr.log(MR.kill_curve(c, mic, kill_rate))
        if prev is not None:
            log_s += 0.5 * dt * (prev + log_rate)
        prev = log_rate
        out.append((t, c, mpfr.exp(log_s)))
    return out


def iv_time_kill(dose, v_d, k_e, mic, kill_rate, dt, steps):
    _pos(dose, v_d, k_e, mic, kill_rate, dt)
    return time_kill(dt, steps, mic, kill_rate, lambda t: MP.iv_bolus_concentration(dose, v_d, k_e, t))


def oral_time_kill(dose, f, v_d, k_a, k_e, mic, kill_rate, dt, steps):
    _pos(dose, f, v_d, k_a, k_e, mic, kill_rate, dt)
    return time_kill(dt, steps, mic, kill_rate, lambda t: MP.oral_concentration(dose, f, v_d, k_a, k_e, t))


def time_above_mic(dose, v_d, k_e, mic):
    _pos(dose, v_d, k_e, mic)
    c0 = dose / v_d
    if c0 <= mic:
        return 0.0
    return mpfr.log(c0 / mic) / k_e


def cmax_mic_ratio(dose, v_d, mic):
    _pos(dose, v_d, mic)
    return fdiv(dose, v_d * mic)


def auc_mic_ratio(dose, v_d, k_e, mic):
    _pos(mic)
    return MP.auc_iv_bolus(dose, v_d, k_e) / mic


def regrowth_time(dose, v_d, k_e, mic):
    _pos(dose, v_d, k_e, mic)
    c0 = dose / v_d
    if c0 <= mic:
        return None
    return mpfr.log(c0 / mic) / k_e


def dose_for_cmax_mic(target_ratio, v_d, mic):
    _pos(target_ratio, v_d, mic)
    return target_ratio * v_d * mic


def multi_dose_concentration(dose, v_d, k_e, tau, n_doses, t):
    _pos(dose, v_d, k_e, tau)
    _nonneg(t)
    c0 = dose / v_d
    total = 0.0
    for k in range(n_doses):
        t_dose = tau * float(k)
        if t < t_dose:
            break
        total += c0 * mpfr.exp(-k_e * (t - t_dose))
    return total


def steady_state_trough(dose, v_d, k_e, tau):
    _pos(dose, v_d, k_e, tau)
    c0 = dose / v_d
    decay = mpfr.exp(-k_e * tau)
    return fdiv(c0 * decay, 1.0 - decay)


def biofilm_limited_growth(mu_max, k_s, substrate_bulk, thickness, diffusivity):
    _pos(mu_max, k_s)
    _nonneg(substrate_bulk)
    _pos(thickness, diffusivity)
    flux = MB.diffusion_through_matrix(substrate_bulk, thickness, diffusivity)
    return MG.monod_kinetics(flux, mu_max, k_s)


def biofilm_kill_curve(concentration, planktonic_mic, kill_rate, stage):
    effective_mic = planktonic_mic * TABLE["biofilm_mic_multiplier"][stage]
    return MR.kill_curve(concentration, effective_mic, kill_rate)


def post_antibiotic_effect(cmax, mic, pae_constant):
    _nonneg(cmax)
    _pos(mic)
    _nonneg(pae_constant)
    if cmax <= mic:
        return 0.0
    return pae_constant * mpfr.log(cmax / mic)


def time_kill_ode_step(population, capacity_, growth_rate, concentration, e_max, ec50, hill_n, dt):
    _nonneg(population)
    _pos(capacity_)
    _nonneg(growth_rate, concentration, e_max)
    _pos(ec50, hill_n, dt)
    kill_effect = MM.emax_model(concentration, e_max, ec50, hill_n)
    growth = growth_rate * population * (1.0 - population / capacity_)
    killing = kill_effect * population
    dn = growth - killing
    return MP.rmax(population + dn * dt, 0.0)


# ── emission ──

def _call(f):
    try:
        return f()
    except ERRORS as e:
        return [g.err(getattr(e, "variant", "ComputationError"))]


def traj_out(traj):
    return [g.v(len(traj))] + [F(x) for pt in traj for x in pt]


FUNCS = {   # name -> (model, argument ranges, class)
    "time_above_mic": (time_above_mic, [("l", 1.0, 1e4), ("l", 0.1, 1e3), ("l", 1e-3, 2.0), ("l", 1e-2, 100.0)], "C"),
    "regrowth_time": (regrowth_time, [("l", 1.0, 1e4), ("l", 0.1, 1e3), ("l", 1e-3, 2.0), ("l", 1e-2, 100.0)], "C"),
    "cmax_mic_ratio": (cmax_mic_ratio, [("l", 1.0, 1e4), ("l", 0.1, 1e3), ("l", 1e-2, 100.0)], "B"),
    "auc_mic_ratio": (auc_mic_ratio, [("l", 1.0, 1e4), ("l", 0.1, 1e3), ("l", 1e-3, 2.0), ("l", 1e-2, 100.0)], "B"),
    "dose_for_cmax_mic": (dose_for_cmax_mic, [("l", 1.0, 200.0), ("l", 0.1, 1e3), ("l", 1e-2, 100.0)], "B"),
    "steady_state_trough": (steady_state_trough, [("l", 1.0, 1e4), ("l", 0.1, 1e3), ("l", 1e-3, 2.0),
                                                  ("l", 0.5, 48.0)], "C"),
    "biofilm_limited_growth": (biofilm_limited_growth, [("l", 1e-2, 5.0), ("l", 1e-3, 100.0), ("z", 1e-3, 1e3),
                                                        ("l", 1e-3, 10.0), ("l", 1e-3, 10.0)], "B"),
    "post_antibiotic_effect": (post_antibiotic_effect, [("z", 1e-2, 1e3), ("l", 1e-2, 100.0), ("z", 0.1, 3.0)], "C"),
    "time_kill_ode_step": (time_kill_ode_step, [("z", 1.0, 1e9), ("l", 1e3, 1e10), ("z", 1e-3, 3.0), ("z", 1e-3, 100.0),
                                                ("l", 1e-2, 10.0), ("l", 1e-2, 100.0), ("l", 0.3, 5.0),
                                                ("l", 1e-3, 1.0)], "C"),
}


def _outs(fn, value):
    if fn == "regrowth_time" and value is None:
        return [g.NONE]
    return [F(value)]


def mic_edges():
    """(dose, v_d, k_e, mic) on both sides of C₀ = dose / V_d against the MIC (time_above_mic, regrowth_time)."""
    third = 1.0 / 3.0                                    # C₀ = 1/3 rounds onto it: the exact ratio is above
    out = [(500.0, 50.0, 0.1, 5.0), (100.0, 50.0, 0.1, 5.0), (500.0, 50.0, 0.1, 10.0), (500.0, 50.0, 0.1, nxt(10.0)),
           (500.0, 50.0, 0.1, nxt(10.0, -1)), (1.0, 3.0, 1.0, third), (1.0, 3.0, 1.0, nxt(third, -1)),
           (1.0, 3.0, 1.0, nxt(third)), (1e308, 1e-10, 0.1, 5.0), (5e-324, 1e308, 0.1, 5e-324),
           (500.0, 50.0, 5e-324, 5.0), (500.0, 50.0, 1e308, 5.0), (350.0, 17.5, MP.LN_2 / 2.0, 2.0),
           (1e300, 1e-300, 1.0, 1e-300), (2.0, 1.0, 1.0, 1.0), (nxt(2.0), 1.0, 1.0, 2.0)]
    return out


def multi_cases(r):
    """(dose, v_d, k_e, tau, n_doses, t): Rust's tests', the edges, then seeded points."""
    out = [(500.0, 50.0, 0.1, 8.0, 1, 0.0), (500.0, 50.0, 0.1, 8.0, 1, 8.0), (500.0, 50.0, 0.1, 8.0, 2, 8.0),
           (500.0, 50.0, 0.1, 8.0, 2, 4.0), (500.0, 50.0, 0.1, 8.0, 1, 4.0), (500.0, 50.0, 0.1, 8.0, 30, 36.0),
           (500.0, 50.0, 0.1, 8.0, 0, 10.0), (500.0, 50.0, 0.1, 8.0, M64, 36.0), (500.0, 50.0, 0.1, 8.0, M64, 0.0),
           (500.0, 50.0, 0.1, 8.0, 3, -0.0), (1.0, 1.0, 1.0, 0.1, 10, 0.3), (1.0, 1.0, 1.0, 0.1, 10, nxt(0.3)),
           (1.0, 1.0, 1.0, 0.1, 10, 0.30000000000000004), (1.0, 1.0, 1.0, 0.1, 10, nxt(0.30000000000000004)),
           (1.0, 1.0, 1.0, 1e308, 5, 1e308), (1.0, 1.0, 1.0, 5e-324, 3, 0.0), (1.0, 1.0, 1.0, 5e-324, 4, 1e-323),
           (1e308, 1e-10, 1e3, 8.0, 3, 100.0), (1e308, 1e-10, 0.1, 8.0, 3, 1.0), (500.0, 50.0, 1e3, 8.0, 4, 30.0),
           (500.0, 50.0, 5e-324, 8.0, 4, 30.0), (500.0, 50.0, 0.1, 1e-300, 40, 1.0)]
    for dose, v_d, k_e, tau in ((100.0, 10.0, 0.2, 6.0), (500.0, 50.0, 0.1, 8.0)):
        for t in (0.0, 5.9, 6.0, 13.0, 100.0, 24.0, 16.0):
            out.append((dose, v_d, k_e, tau, 4, t))
        for k in range(1, 4):
            td = tau * float(k)
            out += [(dose, v_d, k_e, tau, 4, x) for x in (td, nxt(td), nxt(td, -1))]
    spec = [("l", 1.0, 1e4), ("l", 0.1, 1e3), ("l", 1e-3, 2.0), ("l", 0.5, 48.0)]
    for _ in range(200):
        a = [r.draw(s) for s in spec]
        out.append((*a, r.rng.next_u64() % 41, r.draw(("z", 1e-3, 200.0))))
    base = out[-1]
    for j in (0, 1, 2, 3, 5):
        for b in SPECIAL:
            a = list(base)
            a[j] = g.from_bits(b)
            out.append(tuple(a))
    return out


def trough_edges():
    return [(500.0, 50.0, 0.1, 8.0), (500.0, 50.0, 0.1, 4.0), (500.0, 50.0, 0.1, 12.0), (500.0, 50.0, 1e-20, 1.0),
            (500.0, 50.0, 1e-10, 1.0), (500.0, 50.0, 1e-5, 0.5), (500.0, 50.0, 10.0, 100.0), (1e308, 1e-10, 0.1, 8.0),
            (500.0, 50.0, 0.1, 1e308), (500.0, 50.0, 5e-324, 1e308), (500.0, 50.0, MP.LN_2, 1.0)]


def kill_cases(r):
    """(concentration, planktonic MIC, kill rate, stage): Rust's tests', each effective MIC's edges, seeded points."""
    out = []
    for v in STAGES:
        mult = TABLE["biofilm_mic_multiplier"][v]
        out += [(5.0, 1.0, 1.0, v), (0.0, 1.0, 1.0, v), (-0.0, 1.0, 1.0, v), (5.0, 0.1, 1.0, v), (5.0, 1e307, 1.0, v),
                (5.0, 0.0, 1.0, v), (5.0, 1.0, 0.0, v), (-1.0, 1.0, 1.0, v), (NAN, 1.0, 1.0, v), (5.0, INF, 1.0, v),
                (1e3, 0.01, 1e3, v), (5.0, 5e-324, 1.0, v)]
        for mic in (1.0, 0.3, 0.07, 3.3):
            eff = mic * mult
            out += [(eff, mic, 2.0, v), (nxt(eff), mic, 2.0, v), (nxt(eff, -1), mic, 2.0, v), (2.0 * eff, mic, 0.5, v)]
    for _ in range(200):
        out.append((r.draw(("z", 1e-3, 1e3)), r.draw(("l", 1e-3, 10.0)), r.draw(("l", 1e-2, 10.0)),
                    STAGES[r.rng.next_u64() % len(STAGES)]))
    return out


def iv_runs(r):
    """((dose, v_d, k_e, mic, kill_rate, dt), steps)."""
    out = [((500.0, 50.0, 0.1, 5.0, 1.0, 0.5), 10), ((100.0, 50.0, 0.1, 5.0, 1.0, 0.5), 5),
           ((500.0, 50.0, 0.1, 5.0, 1.0, 0.5), 40), ((1000.0, 50.0, 0.1, 5.0, 0.5, 0.01), 500),
           ((500.0, 50.0, 0.1, 5.0, 1.0, 0.25), 100), ((500.0, 50.0, 0.1, 5.0, 1.0, 0.5), M64),
           ((500.0, 50.0, 0.1, 5.0, 1.0, 0.5), 0), ((500.0, 50.0, 0.1, 5.0, 1.0, 0.5), CAP_LIMIT),
           ((500.0, 50.0, 0.1, 5.0, 1.0, 0.5), CAP_LIMIT + 1), ((500.0, 50.0, 0.1, 5.0, 1.0, 1e308), 3),
           ((1e308, 1e-10, 0.1, 5.0, 1.0, 0.5), 3), ((500.0, 50.0, 0.1, 5.0, 1e3, 0.5), 6),
           ((500.0, 50.0, 0.5, 5.0, 2.0, 0.5), 30), ((500.0, 50.0, 0.1, 10.0, 1.0, 0.5), 4),
           ((500.0, 50.0, 0.1, 5.0, 1.0, 0.30000000000000004), 7), ((500.0, 50.0, 0.1, 5.0, 1.0, 5e-324), 3)]
    for j in range(6):                                   # each argument refused, before the capacity check
        for bad in (0.0, -1.0, NAN, INF):
            a = [500.0, 50.0, 0.1, 5.0, 1.0, 0.5]
            a[j] = bad
            out.append((tuple(a), 3))
    spec = [("l", 1.0, 1e4), ("l", 0.1, 1e3), ("l", 1e-3, 2.0), ("l", 1e-2, 100.0), ("l", 1e-2, 10.0), ("l", 1e-3, 2.0)]
    for _ in range(60):
        out.append((tuple(r.draw(s) for s in spec), r.rng.next_u64() % 201))
    return out


def oral_runs(r):
    """((dose, F, v_d, k_a, k_e, mic, kill_rate, dt), steps)."""
    out = [((500.0, 0.8, 50.0, 1.0, 0.1, 5.0, 1.0, 0.5), 20), ((500.0, 1.0, 50.0, 1.0, 0.1, 5.0, 1.0, 0.5), 20),
           ((500.0, nxt(1.0), 50.0, 1.0, 0.1, 5.0, 1.0, 0.5), 20),
           ((500.0, nxt(1.0), 50.0, 1.0, 0.1, 5.0, 1.0, 0.5), M64),
           ((500.0, 0.8, 50.0, 0.3, 0.3, 5.0, 1.0, 0.5), 40), ((500.0, 0.8, 50.0, 0.1, 1.0, 1.0, 1.0, 0.5), 40),
           ((500.0, 0.8, 50.0, 1.0, 0.1, 5.0, 1.0, 0.5), 0), ((500.0, 0.8, 50.0, 1.0, 0.1, 5.0, 1.0, 0.5), M64),
           ((500.0, 0.8, 50.0, 1.0, 0.1, 5.0, 1.0, 1e308), 3), ((500.0, 0.8, 50.0, 1.0, 0.1, 5.0, 1e3, 0.5), 10),
           ((500.0, 0.8, 50.0, 1.0, 0.1, 50.0, 1.0, 0.5), 20)]
    for j in range(8):
        for bad in (0.0, -1.0, NAN, INF):
            a = [500.0, 0.8, 50.0, 1.0, 0.1, 5.0, 1.0, 0.5]
            a[j] = bad
            out.append((tuple(a), 3))
    spec = [("l", 1.0, 1e4), ("u", 0.01, 1.0), ("l", 0.1, 1e3), ("l", 1e-3, 10.0), ("l", 1e-3, 2.0), ("l", 1e-2, 100.0),
            ("l", 1e-2, 10.0), ("l", 1e-3, 2.0)]
    for _ in range(60):
        out.append((tuple(r.draw(s) for s in spec), r.rng.next_u64() % 201))
    return out


ODE_EDGES = [(100.0, 1000.0, 0.5, 0.0, 1.0, 5.0, 1.0, 0.1), (1000.0, 10000.0, 0.5, 100.0, 5.0, 5.0, 2.0, 0.1),
             (100.0, 1000.0, 0.0, 0.0, 1.0, 5.0, 1.0, 0.1), (100.0, 1000.0, 0.5, 5.0, 0.0, 5.0, 1.0, 0.1),
             (0.0, 1000.0, 0.5, 5.0, 1.0, 5.0, 1.0, 0.1), (2000.0, 1000.0, 0.5, 0.0, 1.0, 5.0, 1.0, 0.1),
             (1000.0, 1000.0, 0.5, 0.0, 1.0, 5.0, 1.0, 0.1), (100.0, 1000.0, 0.5, 50.0, 10.0, 5.0, 2.0, 10.0),
             (1e308, 1e-308, 1.0, 0.0, 1.0, 1.0, 1.0, 1.0), (100.0, 1000.0, 0.5, 1e308, 1.0, 5.0, 3.0, 0.1),
             (-0.0, 1000.0, 0.5, 5.0, 1.0, 5.0, 1.0, 0.1), (100.0, 1000.0, -0.0, -0.0, 1.0, 5.0, 1.0, 0.1)]
CONVERGENCE = ((1000.0, 50.0, 0.1, 5.0, 0.5), 5.0)     # C(5) = 20·e^−0.5 ≈ 12.1 > MIC: smooth throughout
CONV_STEPS = [8, 16, 32, 64, 128]


def emit():
    m = g.Module("bridge")
    edges = {"time_above_mic": mic_edges(), "regrowth_time": mic_edges(),
             "cmax_mic_ratio": [(500.0, 50.0, 2.0), (350.0, 17.5, 2.0), (1e308, 1e-308, 1.0), (5e-324, 1e308, 1e308),
                                (1.0, 1e-200, 1e-200), (0.1, 0.2, 0.3)],
             "auc_mic_ratio": [(500.0, 50.0, 0.1, 2.0), (1e308, 1e-300, 1e-300, 1.0), (5e-324, 1e308, 1e308, 1e308),
                               (500.0, 50.0, 0.1, 5e-324), (1e308, 1.0, 1.0, 1e-10)],
             "dose_for_cmax_mic": [(10.0, 50.0, 2.0), (1e308, 1e308, 1.0), (5e-324, 0.5, 0.5), (0.1, 0.2, 0.3)],
             "steady_state_trough": trough_edges(),
             "biofilm_limited_growth": [(1.0, 1.0, 10.0, 0.1, 0.5), (1.0, 1.0, 10.0, 1.0, 0.5),
                                        (1.0, 1.0, 0.0, 1.0, 1.0), (1.0, 1.0, -0.0, 1.0, 1.0),
                                        (1.0, 1.0, 1e308, 1e-308, 1.0), (1e308, 1e308, 1e308, 1.0, 1.0),
                                        (1.0, 1.0, 5e-324, 1e308, 1.0)],
             "post_antibiotic_effect": [(10.0, 2.0, 1.0), (1.0, 2.0, 1.0), (2.0, 2.0, 1.0), (nxt(2.0), 2.0, 1.0),
                                        (10.0, 2.0, 0.0), (10.0, 2.0, -0.0), (1e308, 1e-10, 0.0), (1e308, 1e-10, 1.0),
                                        (0.0, 2.0, 1.0), (10.0, 2.0, 1.5), (-0.0, 2.0, 1.0)],
             "time_kill_ode_step": ODE_EDGES}
    for fn, (model, ranges, cls) in FUNCS.items():
        r = Ranges(hash_seed("bridge::" + fn))
        base = [r.draw(s) for s in ranges]
        pts = [tuple(r.draw(s) for s in ranges) for _ in range(200)] + edges[fn]
        for j in range(len(ranges)):
            for b in SPECIAL:
                a = list(base)
                a[j] = g.from_bits(b)
                pts.append(tuple(a))
        for args in pts:
            m.row(f"bridge::{fn}", cls, [g.f(x) for x in args], _call(lambda: _outs(fn, model(*args))))
    for args in multi_cases(Ranges(hash_seed("bridge::multi_dose_concentration"))):
        ins = [g.f(x) for x in args[:4]] + [g.u(args[4]), g.f(args[5])]
        m.row("bridge::multi_dose_concentration", "C", ins, _call(lambda: [F(multi_dose_concentration(*args))]))
    for fn, _ in TABLES:
        for v in STAGES:
            m.row(f"bridge::{fn}", "A", [g.e("BiofilmStage", v)], [F(TABLE[fn][v])], "the stage's match arm")
    for args in kill_cases(Ranges(hash_seed("bridge::biofilm_kill_curve"))):
        m.row("bridge::biofilm_kill_curve", "C", [g.f(x) for x in args[:3]] + [g.e("BiofilmStage", args[3])],
              _call(lambda: [F(biofilm_kill_curve(*args))]))
    runs = iv_runs(Ranges(hash_seed("bridge::iv_time_kill")))
    p, span = CONVERGENCE
    runs += [((*p, span / steps), steps) for steps in CONV_STEPS]
    for args, steps in runs:
        conv = "convergence: IV above the MIC" if args[:5] == p and steps in CONV_STEPS and \
            args[5] == span / steps else None
        m.row("bridge::iv_time_kill", "C", [g.f(x) for x in args] + [g.u(steps)],
              _call(lambda: traj_out(iv_time_kill(*args, steps))), conv,
              brief=f"{', '.join(g.rust_debug_f64(x) for x in args)}, {steps}")
    for args, steps in oral_runs(Ranges(hash_seed("bridge::oral_time_kill"))):
        m.row("bridge::oral_time_kill", "C", [g.f(x) for x in args] + [g.u(steps)],
              _call(lambda: traj_out(oral_time_kill(*args, steps))),
              brief=f"{', '.join(g.rust_debug_f64(x) for x in args)}, {steps}")
    fields = {name: [(f, "f64") for f, _ in rustsrc.struct_fields("bridge", name)] for name, _ in STRUCTS}
    samples = {"TimeKillPoint": [(1.0, 5.0, 0.8), (0.0, 10.0, 1.0), (-0.0, 1e-300, 5e-324),
                                 (0.1, 0.30000000000000004, 1e21)],
               "OralTimeKillParams": [(500.0, 0.8, 50.0, 1.0, 0.1, 5.0, 1.0),
                                      (1e16, 1.0, 2.5e-308, 123456789.0, 1e-7, 0.5, 3.0)]}
    for name, _ in STRUCTS:
        struct_rows(m, name, fields[name], samples[name])
    data = D.header("bridge", "bridge.rs's stage tables, its structs' field names", "m_bridge.py", enums=False)
    for fn, var in TABLES:
        data += [f"# bridge::{fn}: each BiofilmStage's match arm, indexed by its JVN_BIOFILM_STAGE_* value.",
                 f"var {var}: f64[{len(STAGES)}] = {{"]
        data += [f"    {rustsrc.fn_match('bridge', fn, 'BiofilmStage')[v]},  # {v}" for v in STAGES]
        data += ["};", ""]
    for name, var in STRUCTS:
        data += D.fields_section("bridge", name, var, [f for f, _ in fields[name]])
    return m, {"src/bridge_data.cyr": "\n".join(data)}
