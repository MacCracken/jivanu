"""hisab 1.4.0's RK4 (rust-old/spec/hisab-1.4.0/src/num/ode.rs) and the right-hand sides jivanu 1.1.0 passes it, for the
golden rows (M1 part 2). Only + − × ÷ on the path, so Python's binary64 arithmetic (no FMA, as rustc's code) is the
accurate value. Each transcribed line is asserted to be in its source verbatim. validate.py has its own transcription.

Systems (the closures at jivanu's `hisab::num::rk4` call sites; Python's precedence equals Rust's for them):
  1 SIR            epidemiology.rs sir_step / sir_trajectory          params (beta, gamma)
  2 SEIR           epidemiology.rs seir_step / seir_trajectory        params (beta, sigma, gamma)
  3 SIRS           epidemiology.rs sirs_step                          params (beta, gamma, delta, nu)
  4 competition    growth.rs competition_step                         params (r1, r2, k1, k2, alpha12, alpha21)
  5 two-compartment pharmacokinetics.rs two_compartment_step          params (k_e, k_12, k_21)
  6 n-strain       growth.rs n_strain_competition_step                params (rates, capacities, alpha rows)
System 6's sum is Rust's `.sum()`, a left fold from −0.0."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
import spec

_ODE_EXPRS = (
    "tmp[i] = y[i] + 0.5 * h * k1[i];",
    "f(t + 0.5 * h, tmp, k2);",
    "tmp[i] = y[i] + 0.5 * h * k2[i];",
    "f(t + 0.5 * h, tmp, k3);",
    "tmp[i] = y[i] + h * k3[i];",
    "f(t + h, tmp, k4);",
    "let h6 = h / 6.0;",
    "let delta = h6 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);",
    "let new_sum = y[i] + delta;",
    "if y[i].abs() >= delta.abs() {",
    "comp[i] += (y[i] - new_sum) + delta;",
    "comp[i] += (delta - new_sum) + y[i];",
    "y[i] = new_sum + comp[i];",
    "let h = (t_end - t0) / n as f64;",
    "t += h;",
    "trajectory.push((t, y.clone()));",
)
_RHS_EXPRS = (
    ("epidemiology", "dy[0] = -beta * y[0] * y[1];"),
    ("epidemiology", "dy[1] = beta * y[0] * y[1] - gamma * y[1];"),
    ("epidemiology", "dy[2] = gamma * y[1];"),
    ("epidemiology", "dy[0] = -beta * y[0] * y[2];"),
    ("epidemiology", "dy[1] = beta * y[0] * y[2] - sigma * y[1];"),
    ("epidemiology", "dy[2] = sigma * y[1] - gamma * y[2];"),
    ("epidemiology", "dy[3] = gamma * y[2];"),
    ("epidemiology", "dy[0] = -beta * y[0] * y[1] + delta * y[2] - nu * y[0];"),
    ("epidemiology", "dy[2] = gamma * y[1] - delta * y[2] + nu * y[0];"),
    ("growth", "dy[0] = r1 * y[0] * (1.0 - (y[0] + alpha12 * y[1]) / k1);"),
    ("growth", "dy[1] = r2 * y[1] * (1.0 - (y[1] + alpha21 * y[0]) / k2);"),
    ("pharmacokinetics", "dy[0] = -(k_e + k_12) * y[0] + k_21 * y[1];"),
    ("pharmacokinetics", "dy[1] = k_12 * y[0] - k_21 * y[1];"),
    ("growth", "let sum: f64 = row.iter().zip(y).map(|(a, yj)| a * yj).sum();"),
    ("growth", "*d = r * yi * (1.0 - sum / k);"),
)


@spec.fact("model_rk4.ode_rs_and_rhs_hold_the_model")
def _spec_holds_the_model():
    """The drift guard: hisab 1.4.0's RK4 lines and the right-hand sides this model transcribes are in the spec's text
    (a spec fact: True once checked)."""
    ode = (spec.RUST / "spec" / "hisab-1.4.0" / "src" / "num" / "ode.rs").read_text(encoding="utf-8")
    for e in _ODE_EXPRS:
        assert e in ode, f"hisab 1.4.0's ode.rs changed: {e}"
    for module, e in _RHS_EXPRS:
        assert e in (spec.RUST / "src" / f"{module}.rs").read_text(encoding="utf-8"), f"a right-hand side changed: {e}"
    return True


_spec_holds_the_model()


def rhs(system, p, y):
    if system == 1:
        beta, gamma = p
        return [-beta * y[0] * y[1], beta * y[0] * y[1] - gamma * y[1], gamma * y[1]]
    if system == 2:
        beta, sigma, gamma = p
        return [-beta * y[0] * y[2], beta * y[0] * y[2] - sigma * y[1], sigma * y[1] - gamma * y[2], gamma * y[2]]
    if system == 3:
        beta, gamma, delta, nu = p
        return [-beta * y[0] * y[1] + delta * y[2] - nu * y[0], beta * y[0] * y[1] - gamma * y[1],
                gamma * y[1] - delta * y[2] + nu * y[0]]
    if system == 4:
        r1, r2, k1, k2, alpha12, alpha21 = p
        return [r1 * y[0] * (1.0 - (y[0] + alpha12 * y[1]) / k1), r2 * y[1] * (1.0 - (y[1] + alpha21 * y[0]) / k2)]
    if system == 5:
        k_e, k_12, k_21 = p
        return [-(k_e + k_12) * y[0] + k_21 * y[1], k_12 * y[0] - k_21 * y[1]]
    if system == 6:
        rates, caps, alpha = p
        out = []
        for i, yi in enumerate(y):
            s = -0.0
            for a, yj in zip(alpha[i], y):
                s += a * yj
            out.append(rates[i] * yi * (1.0 - s / caps[i]))
        return out
    raise ValueError(system)


DIM = {1: 3, 2: 4, 3: 3, 4: 2, 5: 2}


def _step(system, p, t, h, y, comp):
    k1 = rhs(system, p, y)
    tmp = [y[i] + 0.5 * h * k1[i] for i in range(len(y))]
    k2 = rhs(system, p, tmp)
    tmp = [y[i] + 0.5 * h * k2[i] for i in range(len(y))]
    k3 = rhs(system, p, tmp)
    tmp = [y[i] + h * k3[i] for i in range(len(y))]
    k4 = rhs(system, p, tmp)
    h6 = h / 6.0
    for i in range(len(y)):
        delta = h6 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
        new_sum = y[i] + delta
        if abs(y[i]) >= abs(delta):
            comp[i] += (y[i] - new_sum) + delta
        else:
            comp[i] += (delta - new_sum) + y[i]
        y[i] = new_sum + comp[i]


def rk4(system, p, t0, y0, t_end, n, trajectory=False):
    """None for n = 0 (ZeroSteps), else the final state, or with trajectory=True the points [(t, y), …]."""
    if n == 0:
        return None
    h = (t_end - t0) / float(n)
    t = t0
    y = list(y0)
    comp = [0.0] * len(y)
    pts = [(t, list(y))]
    for _ in range(n):
        _step(system, p, t, h, y, comp)
        t += h
        if trajectory:
            pts.append((t, list(y)))
    return pts if trajectory else y
