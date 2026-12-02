"""tests/golden/numerics.tsv: hisab 1.4.0's RK4 on jivanu's right-hand sides (M1 part 2; model_rk4.py). Class B.

- `hisab::num::rk4`: in `i:system v:np f:params… f:t0 v:dim f:y0… f:t_end i:steps`, out `v:dim f:y…` (the final state)
  or `E:SimulationFailed` for 0 steps (ZeroSteps, as every jivanu caller maps it).
- `hisab::num::rk4_trajectory`: the same inputs, out `v:points` then each point's `f:t f:y…`.
Systems: model_rk4.py's docstring. Grid: per system, parameter sets (typical, zero rates, fast), initial states
(typical, all zero, large), spans forward, backward and zero, 0 to 100 steps."""
import golden as g
import model_rk4 as K

PARAMS = {
    1: [(0.3, 0.1), (0.0, 0.0), (2.5, 0.05), (0.5, 1.5)],
    2: [(0.3, 0.2, 0.1), (0.0, 0.0, 0.0), (1.2, 0.5, 0.25)],
    3: [(0.3, 0.1, 0.05, 0.01), (0.0, 0.0, 0.0, 0.0), (0.9, 0.2, 0.3, 0.02)],
    4: [(0.5, 0.4, 100.0, 80.0, 0.6, 0.3), (1.0, 1.0, 1.0, 1.0, 0.0, 0.0), (0.8, 0.7, 50.0, 120.0, 1.2, 0.9)],
    5: [(0.2, 0.3, 0.1), (0.0, 0.0, 0.0), (1.5, 0.05, 2.0)],
}
STATES = {
    1: [(0.99, 0.01, 0.0), (0.0, 0.0, 0.0), (9990.0, 10.0, 0.0)],
    2: [(0.98, 0.01, 0.01, 0.0), (0.0, 0.0, 0.0, 0.0), (5000.0, 100.0, 50.0, 0.0)],
    3: [(0.9, 0.1, 0.0), (0.0, 0.0, 0.0), (900.0, 50.0, 50.0)],
    4: [(10.0, 10.0), (0.0, 0.0), (1000.0, 1.0)],
    5: [(100.0, 0.0), (0.0, 0.0), (5.0, 3.0)],
}


def inputs(system, p, t0, y0, t_end, n):
    return ([g.i(system), g.v(len(p))] + [g.f(x) for x in p] + [g.f(t0), g.v(len(y0))] + [g.f(x) for x in y0]
            + [g.f(t_end), g.i(n)])


def emit():
    m = g.Module("numerics")
    for system in sorted(PARAMS):
        for p in PARAMS[system]:
            for y0 in STATES[system]:
                for t_end in (0.1, 1.0, 10.0, -1.0, 0.0):
                    for n in (0, 1, 2, 10, 100):
                        y = K.rk4(system, p, 0.0, y0, t_end, n)
                        out = [g.err("SimulationFailed")] if y is None else [g.v(len(y))] + [g.f(x) for x in y]
                        m.row("hisab::num::rk4", "B", inputs(system, p, 0.0, y0, t_end, n), out)
        p, y0 = PARAMS[system][0], STATES[system][0]
        for t0, t_end in ((0.0, 1.0), (0.0, 30.0), (2.5, 7.5)):
            for n in (1, 10, 100):
                pts = K.rk4(system, p, t0, y0, t_end, n, trajectory=True)
                out = [g.v(len(pts))]
                for t, y in pts:
                    out += [g.f(t)] + [g.f(x) for x in y]
                m.row("hisab::num::rk4_trajectory", "B", inputs(system, p, t0, y0, t_end, n), out)
    return m
