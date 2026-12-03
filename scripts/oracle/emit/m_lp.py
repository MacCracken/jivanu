"""tests/golden/lp.tsv: lp.rs's dense two-phase simplex (M3 part 1; P10: transcribed exactly), on model_lp.py.

One row per `BoundedLp { rows, rhs, lower, upper }.maximize(c, extra_ge)`:
  in   `v:m` then each row `v:len f:…`, then `v:len f:…` for rhs, lower, upper and c, then the extra constraint as
       `v:len f:… f:h`, or `n:` for None;
  out  `e:LpOutcome.Optimal v:n f:…` (the solution), `e:LpOutcome.Infeasible`, `e:LpOutcome.Unbounded`, or
       `E:ComputationError` (an invalid problem) / `E:SimulationFailed` (the iteration limit);
  note the pivot count and the switches to Bland's rule (model_lp.Stats).
The problems: lp_grids.py's six families (A lp.rs's own test generator, 250; B and C with infinite bounds and FVA's
extra constraint, 250 each; D FBA-shaped, 250; E highly degenerate, 30; F Chvátal's cycling example, 40 — 8 rows
switch to Bland's rule, 7 of F's and 1 of E's), then the edges: every validation refusal (each length, NaN and
infinite bounds, lo > hi, a non-finite coefficient, objective or extra constraint), an empty problem, free variables
with and without an objective, negative right-hand sides, redundant rows, and lp.rs's six hand-written tests. Class
B: + − × ÷ only, every value expected bit-identical. validate.py checks each row with a second transcription and
against exact rationals (exact_lp.py, ADR 006's FBA bounds)."""
import math

import golden as g
import lp_grids as L
import model_lp

INF = math.inf
COUNTS = {"A": 250, "B": 250, "C": 250, "D": 250, "E": 30, "F": 40}

EDGES = [
    ([[3.0, 2.0, 1.0]], [18.0], [0.0, 0.0, 0.0], [4.0, 6.0, INF], [3.0, 5.0, 0.0], None),
    ([[-1.0, 1.0]], [0.0], [-INF, -INF], [3.0, INF], [0.0, 1.0], None),
    ([[-1.0, 1.0]], [0.0], [-INF, -INF], [3.0, INF], [0.0, -1.0], None),
    ([[1.0, 1.0]], [10.0], [0.0, 0.0], [2.0, 2.0], [1.0, 0.0], None),
    ([[1.0, 1.0]], [4.0], [0.0, 0.0], [10.0, 4.0], [-1.0, 0.0], ([1.0, 0.0], 1.5)),
    ([[1.0, -1.0], [2.0, -2.0]], [0.0, 0.0], [0.0, 0.0], [5.0, 7.0], [1.0, 1.0], None),
    ([], [], [1.0], [0.0], [1.0], None),
    ([], [], [math.nan], [0.0], [1.0], None),
    ([], [], [0.0], [math.nan], [1.0], None),
    ([], [], [INF], [INF], [1.0], None),
    ([], [], [-INF], [-INF], [1.0], None),
    ([], [], [0.0, 0.0], [1.0], [1.0, 1.0], None),
    ([[1.0, 1.0]], [], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], None),
    ([[1.0, 1.0], [1.0]], [1.0, 1.0], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], None),
    ([[1.0, INF]], [1.0], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], None),
    ([[1.0, 1.0]], [math.nan], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], None),
    ([[1.0, 1.0]], [1.0], [0.0, 0.0], [1.0, 1.0], [1.0], None),
    ([[1.0, 1.0]], [1.0], [0.0, 0.0], [1.0, 1.0], [1.0, math.nan], None),
    ([[1.0, 1.0]], [1.0], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], ([1.0], 0.0)),
    ([[1.0, 1.0]], [1.0], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], ([1.0, INF], 0.0)),
    ([[1.0, 1.0]], [1.0], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], ([1.0, 1.0], math.nan)),
    ([], [], [], [], [], None),
    ([], [], [-INF], [INF], [0.0], None),
    ([], [], [-INF], [INF], [1.0], None),
    ([], [], [-INF], [INF], [-1.0], None),
    ([], [], [-INF], [5.0], [1.0], None),
    ([], [], [-2.0], [INF], [-1.0], None),
    ([[1.0, 2.0, -1.0]], [-3.0], [-INF, 0.0, 0.0], [INF, 4.0, INF], [1.0, -1.0, 0.0], None),
    ([[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]], [1.0, 1.0, 2.0], [0.0, 0.0], [5.0, 5.0], [1.0, 2.0], None),
    ([[1.0, 1.0]], [1.0], [-0.0, -0.0], [1.0, 1.0], [-0.0, 1.0], ([-0.0, 1.0], -0.0)),
    ([[0.1, 0.2, 0.3]], [0.6], [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [1.0, 1.0, 1.0], None),
    ([[1e300, 1.0]], [1.0], [0.0, 0.0], [1.0, 1.0], [1.0, 1.0], None),
    ([[1e-300, 1.0]], [1e-300], [0.0, 0.0], [1.0, 1.0], [1.0, 1e-300], None),
]


def inputs(rows, rhs, lb, ub, c, ex):
    ins = [g.v(len(rows))]
    for row in rows:
        ins += [g.v(len(row))] + [g.f(x) for x in row]
    for vec in (rhs, lb, ub, c):
        ins += [g.v(len(vec))] + [g.f(x) for x in vec]
    if ex is None:
        ins.append(g.NONE)
    else:
        ins += [g.v(len(ex[0]))] + [g.f(x) for x in ex[0]] + [g.f(ex[1])]
    return ins


def outputs(res):
    if res[0] == "Err":
        return [g.err(res[1])]
    if res[0] == "Optimal":
        return [g.e("LpOutcome", "Optimal"), g.v(len(res[1]))] + [g.f(x) for x in res[1]]
    return [g.e("LpOutcome", res[0])]


def emit():
    m = g.Module("lp")
    problems = []
    for name, gen in L.FAMILIES:
        r = L.Lcg(3000 + ord(name))
        problems += [gen(r) for _ in range(COUNTS[name])]
    problems += EDGES
    for rows, rhs, lb, ub, c, ex in problems:
        st = model_lp.Stats()
        res = model_lp.maximize(rows, rhs, lb, ub, c, ex, st)
        m.row("lp::BoundedLp::maximize", "B", inputs(rows, rhs, lb, ub, c, ex), outputs(res),
              f"{st.pivots} pivots, {st.bland} switches to Bland's rule")
    return m
