"""An exact linear-programming reference (port plan P4, §5.1): rational arithmetic, never floating point.

    exact_maximize(rows, rhs, lower, upper, c, extra_ge=None)
        -> ("Optimal", z, v) | ("Infeasible", w) | ("Unbounded", rate)

Every input is a binary64 value, so `Fraction(x)` is its exact value and the answer is the LP's exact status and
optimum. Written independently of lp.rs and model_lp.py (a textbook two-phase simplex, not a transcription): each
bounded variable becomes x = v − lo ≥ 0 with an upper-bound row, a variable bounded above only becomes x = hi − v, a
free one the difference of two non-negative parts; every row gets its own artificial (no reuse of unit columns); and
every pivot follows Bland's rule (lowest index enters and leaves), which cannot cycle, with exact zero tests. No
tolerance appears anywhere. The optimum value z is unique; an optimal vertex v (one of possibly many) is returned for
reference. For an infeasible problem, w is phase I's exact optimum (the least total violation, in the normalised
standard form); for an unbounded one, rate is the exact objective gain per unit along the unbounded ray (the
entering column's reduced cost). They let a caller tell a decision a tolerance made from a wrong one."""
from fractions import Fraction
import math


def _fin(x):
    return not (math.isinf(x) or x != x)


def exact_maximize(rows, rhs, lower, upper, c, extra_ge=None):
    n = len(lower)
    # Variables: v_j = base_j + sum_i coef_ij x_i over non-negative columns x_i.
    cols = []                 # per original variable: list of (column index, coefficient)
    base = []
    ncol = 0
    ub = []                   # (column, width) rows x_col <= width
    for lo, hi in zip(lower, upper):
        if _fin(lo):
            cols.append([(ncol, Fraction(1))])
            base.append(Fraction(lo))
            if _fin(hi):
                ub.append((ncol, Fraction(hi) - Fraction(lo)))
            ncol += 1
        elif _fin(hi):
            cols.append([(ncol, Fraction(-1))])
            base.append(Fraction(hi))
            ncol += 1
        else:
            cols.append([(ncol, Fraction(1)), (ncol + 1, Fraction(-1))])
            base.append(Fraction(0))
            ncol += 2
    eq = []                   # (dict col -> coef, rhs) over x, equality rows
    for row, b in zip(rows, rhs):
        coef, const = {}, Fraction(0)
        for j, a in enumerate(row):
            a = Fraction(a)
            if a:
                const += a * base[j]
                for col, s in cols[j]:
                    coef[col] = coef.get(col, Fraction(0)) + a * s
        eq.append((coef, Fraction(b) - const))
    slack = ncol
    for k, (col, width) in enumerate(ub):
        eq.append(({col: Fraction(1), slack + k: Fraction(1)}, width))
    total = slack + len(ub)
    if extra_ge is not None:
        g, h = extra_ge
        coef, const = {}, Fraction(0)
        for j, a in enumerate(g):
            a = Fraction(a)
            if a:
                const += a * base[j]
                for col, s in cols[j]:
                    coef[col] = coef.get(col, Fraction(0)) + a * s
        coef[total] = Fraction(-1)
        eq.append((coef, Fraction(h) - const))
        total += 1
    obj = [Fraction(0)] * total          # maximize obj·x (+ constant)
    for j, cj in enumerate(c):
        for col, s in cols[j]:
            obj[col] += Fraction(cj) * s
    status, x = _simplex(eq, total, obj)
    if status != "Optimal":
        return (status, x)
    v = []
    for j in range(n):
        v.append(base[j] + sum(s * x[col] for col, s in cols[j]))
    z = sum(Fraction(cj) * vj for cj, vj in zip(c, v))
    return ("Optimal", z, v)


def _simplex(eq, nvar, obj):
    """Maximize obj·x subject to the equality rows, x >= 0: two phases, Bland's rule, exact."""
    m = len(eq)
    width = nvar + m + 1
    t = []
    for i, (coef, b) in enumerate(eq):
        row = [Fraction(0)] * width
        for col, a in coef.items():
            row[col] = a
        row[-1] = b
        if b < 0:
            row = [-x for x in row]
        row[nvar + i] = Fraction(1)
        t.append(row)
    basis = [nvar + i for i in range(m)]
    # Phase I: minimize the sum of artificials, i.e. maximize -sum.
    p1 = [Fraction(0)] * width
    for i in range(m):
        p1[nvar + i] = Fraction(-1)
    if _run(t, basis, p1, nvar + m) is not True:
        raise AssertionError("phase I cannot be unbounded")
    w = -_value(t, basis, p1)
    if w != 0:
        return "Infeasible", w
    # Drive artificials out where a real column can replace them (degenerate rows), else drop the redundant row.
    for i in range(m):
        if basis[i] >= nvar:
            k = next((k for k in range(nvar) if t[i][k] != 0), None)
            if k is not None:
                _pivot(t, basis, i, k)
    keep = [i for i in range(len(t)) if basis[i] < nvar]
    t = [t[i] for i in keep]
    basis = [basis[i] for i in keep]
    for row in t:
        for j in range(nvar, nvar + m):
            row[j] = Fraction(0)
    p2 = list(obj) + [Fraction(0)] * (width - len(obj))
    rate = _run(t, basis, p2, nvar)
    if rate is not True:
        return "Unbounded", rate
    x = [Fraction(0)] * nvar
    for i, b in enumerate(basis):
        x[b] = t[i][-1]
    return "Optimal", x


def _value(t, basis, objective):
    return sum(objective[b] * t[i][-1] for i, b in enumerate(basis))


def _pivot(t, basis, r, k):
    p = t[r][k]
    t[r] = [x / p for x in t[r]]
    for i in range(len(t)):
        if i != r and t[i][k] != 0:
            f = t[i][k]
            t[i] = [a - f * b for a, b in zip(t[i], t[r])]
    basis[r] = k


def _run(t, basis, objective, allowed):
    """Maximize objective·x over the tableau; True at an optimum, else the unbounded ray's reduced cost (> 0).
    Bland's rule throughout."""
    while True:
        # Reduced cost of column k: objective[k] - sum over basis of objective[b] * t[i][k].
        entering, erc = None, None
        for k in range(allowed):
            if k in basis:
                continue
            rc = objective[k] - sum(objective[b] * t[i][k] for i, b in enumerate(basis))
            if rc > 0:
                entering, erc = k, rc
                break
        if entering is None:
            return True
        leave, best = None, None
        for i in range(len(t)):
            a = t[i][entering]
            if a > 0:
                ratio = t[i][-1] / a
                if best is None or ratio < best or (ratio == best and basis[i] < basis[leave]):
                    leave, best = i, ratio
        if leave is None:
            return erc
        _pivot(t, basis, leave, entering)
