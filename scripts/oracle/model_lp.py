"""jivanu 1.1.0's simplex (rust-old/src/lp.rs), transcribed operation for operation in binary64 (port plan P10).

The golden model for lp's rows from M3, and probe 3's float side. Python floats are binary64 with every operation
correctly rounded and no FMA, as rustc's code (no `mul_add`, no fast-math), so the same inputs give the same bits.
Read beside lp.rs: every loop, comparison, tolerance and order below is the source's. Outcomes:
("Optimal", [v...]), ("Infeasible",), ("Unbounded",), ("Err", "ComputationError" | "SimulationFailed").
`stats` counts pivots and the switches to Bland's rule, for the probe and the golden notes."""
import math

EPS = 1e-9
DEGENERATE_SWITCH = 50


class Fail(Exception):
    def __init__(self, variant):
        super().__init__(variant)
        self.variant = variant


def rust_max(a, b):
    if b != b:
        return a
    if a != a:
        return b
    return a if a > b else b


def rust_clamp(x, lo, hi):
    if x < lo:
        x = lo
    if x > hi:
        x = hi
    return x


def finite(x):
    return x == x and x not in (math.inf, -math.inf)


class Stats:
    def __init__(self):
        self.pivots = 0
        self.bland = 0


def maximize(rows, rhs, lower, upper, c, extra_ge=None, stats=None):
    """BoundedLp { rows, rhs, lower, upper }.maximize(c, extra_ge)."""
    stats = stats if stats is not None else Stats()
    try:
        return _maximize(rows, rhs, lower, upper, c, extra_ge, stats)
    except Fail as f:
        return ("Err", f.variant)


def _validate(rows, rhs, lower, upper):
    n = len(lower)
    if len(upper) != n:
        raise Fail("ComputationError")
    if len(rhs) != len(rows):
        raise Fail("ComputationError")
    if any(len(r) != n for r in rows):
        raise Fail("ComputationError")
    for lo, hi in zip(lower, upper):
        if lo != lo or hi != hi or lo == math.inf or hi == -math.inf:
            raise Fail("ComputationError")
        if lo > hi:
            raise Fail("ComputationError")
    if any(not finite(v) for r in rows for v in r) or any(not finite(v) for v in rhs):
        raise Fail("ComputationError")
    return n


def _maximize(rows, rhs, lower, upper, c, extra_ge, stats):
    n = _validate(rows, rhs, lower, upper)
    if len(c) != n or any(not finite(v) for v in c):
        raise Fail("ComputationError")
    if extra_ge is not None:
        g, h = extra_ge
        if len(g) != n or any(not finite(v) for v in g) or not finite(h):
            raise Fail("ComputationError")

    maps = []                       # (offset, col, sign, neg)
    n_x = 0
    ub_rows = []
    for lo, hi in zip(lower, upper):
        lo_f, hi_f = finite(lo), finite(hi)
        if lo_f:
            if hi_f:
                ub_rows.append((n_x, hi - lo))
            m = (lo, n_x, 1.0, None)
        elif hi_f:
            m = (hi, n_x, -1.0, None)
        else:
            n_x += 1
            m = (0.0, n_x - 1, 1.0, n_x)
        n_x += 1
        maps.append(m)

    n_extra = 1 if extra_ge is not None else 0
    n_cols = n_x + len(ub_rows) + n_extra
    n_rows = len(rows) + len(ub_rows) + n_extra
    a = [0.0] * (n_rows * n_cols)
    d = [0.0] * n_rows

    def write_form(row, coeffs):
        constant = 0.0
        for (offset, col, sign, neg), coef in zip(maps, coeffs):
            if coef == 0.0:
                continue
            constant += coef * offset
            a[row * n_cols + col] += coef * sign
            if neg is not None:
                a[row * n_cols + neg] -= coef
        return constant

    for i, (row, b) in enumerate(zip(rows, rhs)):
        constant = write_form(i, row)
        d[i] = b - constant
    base = len(rows)
    for k, (col, width) in enumerate(ub_rows):
        r = base + k
        a[r * n_cols + col] = 1.0
        a[r * n_cols + n_x + k] = 1.0
        d[r] = width
    if extra_ge is not None:
        g, h = extra_ge
        r = n_rows - 1
        constant = write_form(r, g)
        a[r * n_cols + n_cols - 1] = -1.0
        d[r] = h - constant

    cost = [0.0] * n_cols
    for (offset, col, sign, neg), cj in zip(maps, c):
        cost[col] -= cj * sign
        if neg is not None:
            cost[neg] += cj

    out = solve_standard(a, d, cost, n_rows, n_cols, stats)
    if out[0] != "Optimal":
        return out
    x = out[1]
    v = []
    for (offset, col, sign, neg), lo, hi in zip(maps, lower, upper):
        value = offset + sign * x[col]
        if neg is not None:
            value -= x[neg]
        v.append(rust_clamp(value, lo, hi))
    return ("Optimal", v)


class Tableau:
    def __init__(self, t, z, basis, m, width, stats):
        self.t, self.z, self.basis, self.m, self.width, self.stats = t, z, basis, m, width, stats

    def rhs(self, r):
        return self.t[r * self.width + self.width - 1]

    def pivot(self, r, k):
        w, t = self.width, self.t
        self.stats.pivots += 1
        p = t[r * w + k]
        inv = 1.0 / p
        for j in range(r * w, (r + 1) * w):
            t[j] *= inv
        t[r * w + k] = 1.0
        prow = t[r * w:(r + 1) * w]
        for rr in range(self.m):
            if rr == r:
                continue
            o = rr * w
            factor = t[o + k]
            if factor != 0.0:
                for j in range(w):
                    t[o + j] -= factor * prow[j]
                t[o + k] = 0.0
                last = t[o + w - 1]
                if last < 0.0 and last > -EPS:
                    t[o + w - 1] = 0.0
        factor = self.z[k]
        if factor != 0.0:
            for j in range(w):
                self.z[j] -= factor * prow[j]
            self.z[k] = 0.0
        self.basis[r] = k

    def run(self, allowed):
        w = self.width
        max_iter = 50 * max(self.m + w, 20)
        degenerate = 0
        for _ in range(max_iter):
            bland = degenerate >= DEGENERATE_SWITCH
            if bland and degenerate == DEGENERATE_SWITCH:
                self.stats.bland += 1
            entering = None
            best = -EPS
            for k in range(allowed):
                zk = self.z[k]
                if zk < best:
                    entering = k
                    if bland:
                        break
                    best = zk
            if entering is None:
                return "Optimal"
            e = entering
            leave = None
            for r in range(self.m):
                coef = self.t[r * w + e]
                if coef > EPS:
                    ratio = self.rhs(r) / coef
                    if leave is not None and (ratio > leave[1] + EPS or (
                            abs(ratio - leave[1]) <= EPS and self.basis[r] >= self.basis[leave[0]])):
                        pass
                    else:
                        leave = (r, ratio)
            if leave is None:
                return "Unbounded"
            r, ratio = leave
            if ratio <= EPS:
                degenerate += 1
            else:
                degenerate = 0
            self.pivot(r, e)
        raise Fail("SimulationFailed")


def solve_standard(a, d, cost, m, n, stats):
    for r in range(m):
        if d[r] < 0.0:
            d[r] = -d[r]
            for j in range(r * n, (r + 1) * n):
                a[j] = -a[j]

    basis = [None] * m
    for k in range(n):
        unit_row = None
        is_unit = True
        for r in range(m):
            v = a[r * n + k]
            if v == 0.0:
                continue
            if v == 1.0 and unit_row is None:
                unit_row = r
            else:
                is_unit = False
                break
        if is_unit and unit_row is not None and basis[unit_row] is None:
            basis[unit_row] = k

    artificial_rows = [r for r in range(m) if basis[r] is None]
    n_art = len(artificial_rows)
    width = n + n_art + 1
    t = [0.0] * (m * width)
    for r in range(m):
        t[r * width:r * width + n] = a[r * n:(r + 1) * n]
        t[r * width + width - 1] = d[r]
    full_basis = [0] * m
    for r, b in enumerate(basis):
        if b is not None:
            full_basis[r] = b
    for idx, r in enumerate(artificial_rows):
        t[r * width + n + idx] = 1.0
        full_basis[r] = n + idx

    z = [0.0] * width
    for r in artificial_rows:
        for k in range(width):
            z[k] -= t[r * width + k]
    for k in range(n, n + n_art):
        z[k] = 0.0
    tab = Tableau(t, z, full_basis, m, width, stats)

    if n_art > 0:
        if tab.run(n + n_art) == "Unbounded":
            raise Fail("SimulationFailed")
        infeasibility = -tab.z[width - 1]
        acc = 0.0
        for v in d:
            acc = rust_max(acc, abs(v))
        scale = 1.0 + acc
        if infeasibility > 1e-7 * scale:
            return ("Infeasible",)
        for r in range(m):
            if tab.basis[r] >= n:
                k = next((k for k in range(n) if abs(tab.t[r * width + k]) > EPS), None)
                if k is not None:
                    tab.pivot(r, k)

    z = [0.0] * width
    z[:n] = cost
    for r in range(m):
        b = tab.basis[r]
        cb = cost[b] if b < n else 0.0
        if cb != 0.0:
            for k in range(width):
                z[k] -= cb * tab.t[r * width + k]
    for k in range(n, n + n_art):
        z[k] = 0.0
    tab.z = z

    if tab.run(n) == "Unbounded":
        return ("Unbounded",)
    x = [0.0] * n
    for r in range(m):
        b = tab.basis[r]
        if b < n:
            x[b] = rust_max(tab.rhs(r), 0.0)
    return ("Optimal", x)
