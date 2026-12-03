"""The linear programs the simplex is checked on (lp.rs; M0 probe 3, then M3's golden rows), and the exact checks of a
float solution (ADR 006's FBA bounds). Shared by scripts/probes/probe_lp.py and emit/m_lp.py (moved here from the probe
at M3 part 1, its second user).

Families (deterministic, on jivanu's own LCG):
  A  lp.rs's test generator (n 2..6, m 0..3, coefficients -2..2, finite bounds, a reachable right-hand side half the
     time), without its rank-deficiency skip (the exact solver handles redundant rows);
  B  wider: n 2..8, m 0..5, coefficients in tenths (inexact in binary), a bound infinite a fifth of the time each
     side (free, reflected and unbounded problems);
  C  B with FVA's extra constraint g·v >= h;
  D  FBA-shaped: a random stoichiometric matrix (metabolites x reactions, entries -2..2 with exchange columns),
     right-hand side 0, bounds [0, 10], [-10, 10] or [0, inf);
  E  highly degenerate: n 8..16, up to 3n rows through the origin (slack form);
  F  Chvátal's cycling example and its exact variants: the only family that reaches the switch to Bland's rule."""
import math
from fractions import Fraction

M64 = (1 << 64) - 1
INF = math.inf


class Lcg:
    """rng.rs's generator (exact integers), as lp.rs's test drives it."""

    def __init__(self, seed):
        self.s = (seed + 1) & M64

    def f(self):
        self.s = (self.s * 6364136223846793005 + 1) & M64
        return (self.s >> 33) / 2147483648.0

    def int(self, lo, hi):
        return lo + int(self.f() * float(hi - lo + 1))      # `as i32` truncates toward zero


def fam_a(r):
    n = r.int(2, 6)
    m = r.int(0, min(n - 1, 3))
    rows = [[float(r.int(-2, 2)) for _ in range(n)] for _ in range(m)]
    lb = [float(r.int(-3, 1)) for _ in range(n)]
    ub = [l + float(r.int(0, 4)) for l in lb]
    if r.int(0, 1) == 0:
        p = [float(r.int(0, 2)) * 0.5 * (u - l) + l for l, u in zip(lb, ub)]
        rhs = []
        for row in rows:
            s = -0.0
            for a, x in zip(row, p):
                s = s + a * x
            rhs.append(s)
    else:
        rhs = [float(r.int(-4, 4)) for _ in range(m)]
    c = [float(r.int(-3, 3)) for _ in range(n)]
    return rows, rhs, lb, ub, c, None


def fam_b(r, extra=False):
    n = r.int(2, 8)
    m = r.int(0, 5)
    rows = [[r.int(-30, 30) / 10.0 for _ in range(n)] for _ in range(m)]
    lb, ub = [], []
    for _ in range(n):
        lo = -INF if r.int(0, 4) == 0 else r.int(-30, 10) / 10.0
        hi = INF if r.int(0, 4) == 0 else (0.0 if lo == -INF else lo) + r.int(0, 40) / 10.0
        lb.append(lo)
        ub.append(hi)
    rhs = [r.int(-40, 40) / 10.0 for _ in range(m)]
    c = [r.int(-30, 30) / 10.0 for _ in range(n)]
    ex = None
    if extra:
        ex = ([r.int(-30, 30) / 10.0 for _ in range(n)], r.int(-50, 50) / 10.0)
    return rows, rhs, lb, ub, c, ex


def fam_d(r):
    mets = r.int(2, 5)
    rxns = r.int(mets + 1, mets + 4)
    rows = [[float(r.int(-2, 2)) if r.int(0, 2) == 0 else 0.0 for _ in range(rxns)] for _ in range(mets)]
    for j in range(min(mets, rxns)):           # an exchange column per metabolite keeps most networks open
        if r.int(0, 1) == 0:
            for i in range(mets):
                rows[i][j] = 1.0 if i == j else 0.0
    lb, ub = [], []
    for _ in range(rxns):
        kind = r.int(0, 2)
        lb.append(0.0 if kind != 1 else -10.0)
        ub.append(INF if kind == 2 else 10.0)
    c = [0.0] * rxns
    c[r.int(0, rxns - 1)] = 1.0
    return rows, [0.0] * mets, lb, ub, c, None


def fam_e(r):
    """Highly degenerate: many constraints through one vertex (right-hand side 0), larger sizes, to reach the switch
    to Bland's rule after DEGENERATE_SWITCH consecutive degenerate pivots."""
    n = r.int(8, 16)
    m = r.int(n, 3 * n)
    rows = [[float(r.int(-3, 3)) for _ in range(n)] for _ in range(m)]
    lb = [0.0] * n
    ub = [INF if r.int(0, 1) == 0 else 1.0 for _ in range(n)]
    # rows as A v + s = 0 with a slack per row, so the origin is a vertex of every row: m-fold degeneracy
    full = [row + [1.0 if j == i else 0.0 for j in range(m)] for i, row in enumerate(rows)]
    return full, [0.0] * m, lb + [0.0] * m, ub + [INF] * m, [float(r.int(-3, 3)) for _ in range(n)] + [0.0] * m, None


CHVATAL_ROWS = [[0.5, -5.5, -2.5, 9.0], [0.5, -1.5, -0.5, 1.0]]
CHVATAL_C = [10.0, -57.0, -9.0, -24.0]


def fam_f(r):
    """Chvátal's cycling example (max 10x1 - 57x2 - 9x3 - 24x4, two degenerate rows, x1 <= 1), which cycles under
    lp.rs's rules (Dantzig entering, the smallest basis index leaving on a tie) until DEGENERATE_SWITCH, with its
    rows permuted and scaled by powers of two (exact, the same cycle) and x1's bound as a bound or as a row."""
    order = [0, 1] if r.int(0, 1) == 0 else [1, 0]
    scale = [2.0 ** r.int(-3, 3) for _ in range(2)]
    rows = [[scale[k] * a for a in CHVATAL_ROWS[i]] + [1.0 if j == k else 0.0 for j in range(2)]
            for k, i in enumerate(order)]
    c = CHVATAL_C + [0.0, 0.0]
    if r.int(0, 1) == 0:
        return rows, [0.0, 0.0], [0.0] * 6, [1.0] + [INF] * 5, c, None
    rows = [row + [0.0] for row in rows] + [[1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0]]
    return rows, [0.0, 0.0, 1.0], [0.0] * 7, [INF] * 7, c + [0.0], None


FAMILIES = [("A", fam_a), ("B", lambda r: fam_b(r)), ("C", lambda r: fam_b(r, True)), ("D", fam_d), ("E", fam_e),
            ("F", fam_f)]
SHARE = {"E": 20, "F": 100}                    # E's exact solves are slow at its sizes; F has few distinct cases


def exact_obj_err(c, v, z):
    obj = sum(Fraction(cj) * Fraction(vj) for cj, vj in zip(c, v))
    return abs(obj - z) / max(Fraction(1), abs(z))


def residual(rows, rhs, v, extra):
    worst = Fraction(0)
    for row, b in zip(rows, rhs):
        worst = max(worst, abs(sum(Fraction(a) * Fraction(x) for a, x in zip(row, v)) - Fraction(b)))
    if extra is not None:
        g, h = extra
        short = Fraction(h) - sum(Fraction(a) * Fraction(x) for a, x in zip(g, v))
        worst = max(worst, short)
    return worst


def tolerance_case(rows, rhs, ex, f, e):
    """A float/exact status difference that lp.rs's tolerances decide: an exactly infeasible problem the float solver
    solves with a residual inside its phase-I tolerance (1e-7 · scale); an exactly unbounded one whose ray gains less
    than EPS (1e-9) per unit, which the reduced-cost test reads as optimal; or an exactly bounded one whose only bound
    along an improving ray has a slope at most EPS, which the ratio test cannot pivot on (its optimum lies beyond
    1/EPS). Else None."""
    if f[0] == "Optimal" and e[0] == "Infeasible":
        res = residual(rows, rhs, f[1], ex)
        scale = 1 + max([abs(b) for b in rhs] + ([abs(ex[1])] if ex else []) + [0.0])
        if res <= Fraction(1, 10 ** 7) * Fraction(scale):
            return f"exactly infeasible (least violation {float(e[1]):.2e}); float residual {float(res):.2e}"
    if f[0] == "Optimal" and e[0] == "Unbounded" and e[1] <= Fraction(1, 10 ** 9):
        return f"exactly unbounded along a ray gaining {float(e[1]):.2e} per unit (below EPS)"
    if f[0] == "Unbounded" and e[0] == "Optimal" and max(abs(v) for v in e[2]) > Fraction(10 ** 9):
        # lp.rs's ratio test takes only coefficients > EPS: a ray bounded by a constraint whose slope along it is at
        # most EPS is unbounded to the solver, and such a bound lies beyond ~1/EPS (here: past 1e9 in some flux).
        return (f"exactly bounded only far out (an optimal vertex at |v| = {float(max(abs(v) for v in e[2])):.2e}, "
                f"z* = {float(e[1]):.2e}): its bounding slope is below EPS")
    return None
