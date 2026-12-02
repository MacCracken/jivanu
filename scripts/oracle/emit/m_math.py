"""tests/golden/math.tsv: every std f64 and integer operation jivanu 1.1.0's library calls (port plan §7.1), over
special values and the ranges its call sites use (M0 step 5). The parity harness (M0 step 7) replays these rows
against the port's primitives and `_jvn_*` helpers.

Classes and references (ADR 006):
- C — `f64::exp`, `ln`, `exp_m1`, `ln_1p`, `powf`, and `log10` (kimiya 1.2.0's pH, `[lib.kimiya]`): the correctly
  rounded value, MPFR (mpfr.py).
- B — `f64::sqrt` (correctly rounded, IEEE), `f64::powi(x, 2)` (`x * x`, rustc's inline expansion).
- A — floor, abs, max, min, clamp, is_nan, is_finite, negation, `.sum()` (seeded at -0.0), `f64 as u64`
  (saturating), `u64 as f64` (round to nearest even), u64 saturating add / sub / mul, `i64::unsigned_abs`: Rust's
  semantics (port-parity.md §0). A NaN output matches any NaN (Rust specifies no payload).

Inputs: the special values; each call site's range (the comments name the sites); seeded log-uniform and uniform grids
on xorshift64*; the thresholds of each function to the ulp."""
import math

import golden as g
import mpfr

M64 = g.M64
SIGN = 1 << 63
NAN = 0x7FF8000000000000

SPECIAL = [
    0x0, SIGN, 0x3FF0000000000000, 0xBFF0000000000000, 0x4000000000000000, 0xC000000000000000,
    0x3FE0000000000000, 0xBFE0000000000000, NAN, 0xFFF8000000000000, 0x7FF0000000000001, 0xFFF8000000000001,
    0x7FF0000000000000, 0xFFF0000000000000, 0x1, 0x8000000000000001, 0x000FFFFFFFFFFFFF, 0x0010000000000000,
    0x7FEFFFFFFFFFFFFF, 0xFFEFFFFFFFFFFFFF, 0x3FEFFFFFFFFFFFFF, 0x3FF0000000000001,
]


def F(b):
    return g.from_bits(b)


def B(x):
    return g.bits(x)


def isnan_b(b):
    return (b & ~SIGN & M64) > 0x7FF0000000000000


class Inputs:
    """An ordered, de-duplicated list of input tuples (bit patterns)."""

    def __init__(self):
        self.seen = set()
        self.items = []

    def add(self, *xs):
        key = tuple(x & M64 for x in xs)
        if key not in self.seen:
            self.seen.add(key)
            self.items.append(key)


def out_f(x):
    return g.fb(NAN) if x != x else g.f(x)


def unary_c(m, fn, prim, inputs):
    for (xb,) in inputs.items:
        m.row(fn, "C", [g.fb(xb)], [out_f(prim(F(xb)))])


def near(x, k):
    """The doubles k ulps either side of x (finite x), x itself included."""
    out = [x]
    up = dn = x
    for _ in range(k):
        up = math.nextafter(up, math.inf)
        dn = math.nextafter(dn, -math.inf)
        out += [up, dn]
    return out


# ── class C ──────────────────────────────────────────────────────────────────────────────────────────────────────────

def _exp(m):
    # growth (e^(μt), e^(-μt), Gompertz/Baranyi), bridge and PK (e^(-kt)), resistance kill curves, rng (Knuth's e^-λ).
    xs = Inputs()
    for b in SPECIAL:
        xs.add(b)
    r = g.XorShift64Star(0xE1)
    for k in range(400):
        xs.add(B(-30.0 * k / 400))                       # Knuth: λ in (0, 30)
    for _ in range(1000):
        xs.add(B(r.between(-746.0, 710.0)))
    for t in (709.782712893384, -745.1332191019412, -708.3964185322641, 0.0):
        for v in near(t, 6):
            xs.add(B(v))
    for k in range(1, 1075, 7):
        xs.add(B(2.0 ** -k))
        xs.add(B(-(2.0 ** -k)))
    for _ in range(300):
        v = r.log_between(1e-12, 50.0, mpfr.exp, mpfr.log)
        xs.add(B(v))
        xs.add(B(-v))
    unary_c(m, "f64::exp", mpfr.exp, xs)


def _ln(m):
    # growth (Gompertz ln(n_max/n0), birth-death waiting time -ln u), bridge (log-survival), PK (Tmax), stochastic
    # (SSA waiting time), rng (PTRS ln λ, the acceptance test, Stirling's ln x).
    xs = Inputs()
    for b in SPECIAL:
        xs.add(b)
    for k in range(-1074, 1024, 3):
        xs.add(B(math.ldexp(1.0, k)))
    for v in near(1.0, 20):
        xs.add(B(v))
    for k in range(1, 53):
        xs.add(B(1.0 + 2.0 ** -k))
        xs.add(B(1.0 - 2.0 ** -(k + 1)))
    r = g.XorShift64Star(0x1F)
    for _ in range(1000):
        xs.add(B(r.log_between(1e-300, 1e300, mpfr.exp, mpfr.log)))
    for _ in range(300):
        xs.add(B(max(r.uniform(), 1e-15)))              # u.max(1e-15), u in [0, 1)
    for _ in range(300):
        xs.add(B(r.log_between(30.0, 1e12, mpfr.exp, mpfr.log)))            # PTRS: λ >= 30
    unary_c(m, "f64::ln", mpfr.log, xs)


def _exp_m1(m):
    # PK oral Bateman: -(-x).exp_m1() with x = gap·t, taken while x < 1, so the argument is in (-1, 0].
    xs = Inputs()
    for b in SPECIAL:
        xs.add(b)
    for k in range(1, 1075, 5):
        xs.add(B(2.0 ** -k))
        xs.add(B(-(2.0 ** -k)))
    r = g.XorShift64Star(0xE2)
    for _ in range(400):
        xs.add(B(-r.uniform()))
    for v in near(-1.0, 8):
        xs.add(B(v))
    for _ in range(400):
        xs.add(B(r.between(-50.0, 710.0)))
    for _ in range(300):
        xs.add(B(r.between(-1e-5, 1e-5)))
    for v in near(709.782712893384, 4):
        xs.add(B(v))
    unary_c(m, "f64::exp_m1", mpfr.expm1, xs)


def _ln_1p(m):
    # PK oral Tmax: ln_1p(ratio) while |ratio| < 0.5.
    xs = Inputs()
    for b in SPECIAL:
        xs.add(b)
    for k in range(1, 54):
        xs.add(B(-1.0 + 2.0 ** -k))
    for k in range(1, 1075, 5):
        xs.add(B(2.0 ** -k))
        xs.add(B(-(2.0 ** -k)))
    r = g.XorShift64Star(0x1E)
    for _ in range(600):
        xs.add(B(r.between(-0.5, 0.5)))
    for v in near(0.5, 4) + near(-0.5, 4):
        xs.add(B(v))
    for _ in range(300):
        xs.add(B(r.log_between(0.5, 1e300, mpfr.exp, mpfr.log)))
    for _ in range(200):
        xs.add(B(r.between(-1.0, -0.5)))
    unary_c(m, "f64::ln_1p", mpfr.log1p, xs)


def _powf(m):
    # metabolism's Hill fraction: (K/S).powf(n) for hill_equation and emax_model (K/S > 0, n > 0 in use).
    xs = Inputs()
    bases = SPECIAL + [B(v) for v in (0.1, 0.9, 0.999, 3.0, 10.0, 1e-300, 1e300, 9 * 2.0 ** -430, 3 * 2.0 ** -215,
                                      2.0 ** -1074, 1.5)]
    exps = SPECIAL + [B(v) for v in (0.5, 1.5, 2.5, 3.0, 4.0, 5.0, -0.5, 1074.0, 1075.0, 0.1, 100.0, 1e300)]
    for xb in bases:
        for yb in exps:
            xs.add(xb, yb)
    r = g.XorShift64Star(0x9F)
    for _ in range(1200):
        xs.add(B(r.log_between(1e-8, 1e8, mpfr.exp, mpfr.log)), B(r.between(0.1, 8.0)))
    for n in (1.0, 2.0, 3.0, 4.0):
        for _ in range(100):
            xs.add(B(r.log_between(1e-8, 1e8, mpfr.exp, mpfr.log)), B(n))
    for (xb, yb) in xs.items:
        m.row("f64::powf", "C", [g.fb(xb), g.fb(yb)], [out_f(mpfr.pow(F(xb), F(yb)))])


def _log10(m):
    # kimiya 1.2.0's ph_from_h_concentration: -[H+].log10(), [lib.kimiya] (h_concentration_to_growth_modifier).
    xs = Inputs()
    for b in SPECIAL:
        xs.add(b)
    for k in range(-323, 309):
        xs.add(B(float(f"1e{k}")))
    r = g.XorShift64Star(0x10)
    for _ in range(300):
        xs.add(B(r.log_between(1e-14, 10.0, mpfr.exp, mpfr.log)))
    for _ in range(200):
        xs.add(B(r.log_between(1e-300, 1e300, mpfr.exp, mpfr.log)))
    unary_c(m, "f64::log10", mpfr.log10, xs)


# ── class B ──────────────────────────────────────────────────────────────────────────────────────────────────────────

def _sqrt(m):
    # rng: PTRS √λ for λ >= 30.
    xs = Inputs()
    for b in SPECIAL:
        xs.add(b)
    r = g.XorShift64Star(0x5A)
    for _ in range(400):
        xs.add(B(r.log_between(30.0, 1e12, mpfr.exp, mpfr.log)))
    for _ in range(200):
        k = float(r.next_u64() >> 38)
        xs.add(B(k * k))
    for _ in range(200):
        xs.add(B(r.log_between(1e-300, 1e300, mpfr.exp, mpfr.log)))
    for (xb,) in xs.items:
        m.row("f64::sqrt", "B", [g.fb(xb)], [out_f(mpfr.sqrt(F(xb)))])


def _powi(m):
    # growth's cardinal temperature and pH models: (t - t_min).powi(2), (ph - ph_opt).powi(2).
    xs = Inputs()
    for b in SPECIAL:
        xs.add(b)
    r = g.XorShift64Star(0x92)
    for _ in range(300):
        xs.add(B(r.between(-60.0, 60.0)))
    for v in (1e154, 1.3407807929942596e154, 1e-162, 1.4916681462400413e-154):
        xs.add(B(v))
    for (xb,) in xs.items:
        x = F(xb)
        m.row("f64::powi", "B", [g.fb(xb), g.i(2)], [out_f(x * x)])


# ── class A ──────────────────────────────────────────────────────────────────────────────────────────────────────────

def rust_floor(x):
    if x != x or math.isinf(x) or x == 0.0 or abs(x) >= 2.0 ** 52:
        return x
    return float(math.floor(x))


def rust_max(a, b):
    if b != b:
        return a
    if a != a:
        return b
    return a if a > b else b


def rust_min(a, b):
    if b != b:
        return a
    if a != a:
        return b
    return a if a < b else b


def rust_clamp(x, lo, hi):
    if x < lo:
        x = lo
    if x > hi:
        x = hi
    return x


def rust_f64_as_u64(x):
    if x != x:
        return 0
    if math.isinf(x):
        return M64 if x > 0 else 0
    t = math.trunc(x)
    return 0 if t < 0 else min(t, M64)


def _floor_abs_neg(m):
    xs = Inputs()
    for b in SPECIAL:
        xs.add(b)
    for k in range(0, 51):
        for d in (0.0, 0.5, 0.3):
            xs.add(B(k + d))
            xs.add(B(-(k + d)))
        for v in near(float(k), 1):
            xs.add(B(v))
            xs.add(B(-v))
    for v in (4503599627370495.5, 4503599627370496.0, 9007199254740993.0):
        xs.add(B(v))
        xs.add(B(-v))
    r = g.XorShift64Star(0xF1)
    for _ in range(200):
        xs.add(B(r.log_between(30.0, 1e8, mpfr.exp, mpfr.log) + 0.43))       # PTRS: (… + λ + 0.43).floor()
    for (xb,) in xs.items:
        m.row("f64::floor", "A", [g.fb(xb)], [out_f(rust_floor(F(xb)))])
    for b in SPECIAL:
        m.row("f64::abs", "A", [g.fb(b)], [g.fb(b & ~SIGN & M64)])
        m.row("f64::neg", "A", [g.fb(b)], [g.fb(b ^ SIGN)])


def _max_min(m):
    xs = Inputs()
    extra = [B(1e-15), B(0.3)]
    for a in SPECIAL + extra:
        for b in SPECIAL + extra:
            xs.add(a, b)
    r = g.XorShift64Star(0x3A)
    for _ in range(300):
        xs.add(B(r.between(-1e3, 1e3)), B(r.between(-1e3, 1e3)))
    for (ab, bb) in xs.items:
        m.row("f64::max", "A", [g.fb(ab), g.fb(bb)], [out_f(rust_max(F(ab), F(bb)))])
        m.row("f64::min", "A", [g.fb(ab), g.fb(bb)], [out_f(rust_min(F(ab), F(bb)))])


def _clamp(m):
    # biofilm and growth: clamp(0.0, 1.0); lp and metabolism's infeasible path: clamp(lo, hi) on validated flux
    # bounds (lo <= hi, none NaN, either may be infinite).
    bounds = [(0.0, 1.0), (-1.0, 1.0), (-0.0, 0.0), (1.0, 1.0), (-math.inf, math.inf), (-math.inf, 0.0),
              (0.0, math.inf), (-1000.0, 1000.0), (0.0, 1.7976931348623157e308)]
    for xb in SPECIAL + [B(0.3), B(1.5), B(-1500.0)]:
        for lo, hi in bounds:
            m.row("f64::clamp", "A", [g.fb(xb), g.f(lo), g.f(hi)], [out_f(rust_clamp(F(xb), lo, hi))])


def _predicates(m):
    for b in SPECIAL + [0x7FF4000000000000, 0xFFF0000000000001, 0x7FFFFFFFFFFFFFFF]:
        x = F(b)
        m.row("f64::is_nan", "A", [g.fb(b)], [g.b(isnan_b(b))])
        m.row("f64::is_finite", "A", [g.fb(b)], [g.b(not isnan_b(b) and not math.isinf(x))])


def _casts(m):
    # rng's PTRS `k as u64`; every `n as f64` of a u64 count (populations, mutation and case counts).
    xs = Inputs()
    for b in SPECIAL:
        xs.add(b)
    for t in (1.0, -1.0, 2.0 ** 53, 2.0 ** 63, 2.0 ** 64, 1e21):
        for v in near(t, 2):
            xs.add(B(v))
    r = g.XorShift64Star(0xCA)
    for _ in range(100):
        xs.add(B(r.log_between(1.0, 1e20, mpfr.exp, mpfr.log)))
    for (xb,) in xs.items:
        m.row("f64 as u64", "A", [g.fb(xb)], [g.u(rust_f64_as_u64(F(xb)))])
    us = [0, 1, 2, 1 << 53, (1 << 53) + 1, (1 << 63) - 1, 1 << 63, (1 << 63) + 1, (1 << 63) + 1024,
          (1 << 63) + 1025, (1 << 63) + 3072, M64 - 1024, M64 - 1023, M64, M64 - 2048, M64 - 2047, 0xC000000000000600]
    for _ in range(200):
        us.append(r.next_u64())
    seen = set()
    for u in us:
        if u not in seen:
            seen.add(u)
            m.row("u64 as f64", "A", [g.u(u)], [g.f(float(u))])


def _u64_ops(m):
    # stochastic: populations saturating_add / saturating_sub by change.unsigned_abs().saturating_mul(firings);
    # growth's birth-death n.saturating_add(1) / saturating_sub(1); rng's Knuth k.saturating_sub(1).
    edges = [0, 1, 2, 0xFFFFFFFF, 1 << 32, (1 << 63) - 1, 1 << 63, M64 - 1, M64]
    pairs = [(a, b) for a in edges for b in edges]
    r = g.XorShift64Star(0x64)
    for _ in range(100):
        pairs.append((r.next_u64() >> (r.next_u64() % 64), r.next_u64() >> (r.next_u64() % 64)))
    for a, b in pairs:
        m.row("u64::saturating_add", "A", [g.u(a), g.u(b)], [g.u(min(a + b, M64))])
        m.row("u64::saturating_sub", "A", [g.u(a), g.u(b)], [g.u(max(a - b, 0))])
        m.row("u64::saturating_mul", "A", [g.u(a), g.u(b)], [g.u(min(a * b, M64))])
    for s in (0, 1, -1, -(1 << 63), (1 << 63) - 1, -(1 << 62), 7, -7):
        m.row("i64::unsigned_abs", "A", [g.i(s)], [g.u(abs(s))])


def _sum(m):
    # metabolism's dot product and growth's n-strain interaction sum: `.sum()`, a fold seeded at -0.0.
    cases = [[], [SIGN], [0], [SIGN, SIGN], [SIGN, 0], [0, SIGN], [B(1.0), B(-1.0)], [B(0.1), B(0.2), B(0.3)],
             [B(1e16), B(1.0), B(-1e16)], [NAN, B(1.0)], [0x7FF0000000000000, 0xFFF0000000000000]]
    r = g.XorShift64Star(0x5E)
    for n in range(1, 41):
        cases.append([B(r.between(-10.0, 10.0)) for _ in range(n % 9)])
    for c in cases:
        s = -0.0
        for b in c:
            s = s + F(b)
        m.row("f64::sum", "A", [g.v(len(c))] + [g.fb(b) for b in c], [out_f(s)])


def emit():
    m = g.Module("math")
    for part in (_exp, _ln, _exp_m1, _ln_1p, _powf, _log10, _sqrt, _powi, _floor_abs_neg, _max_min, _clamp,
                 _predicates, _casts, _u64_ops, _sum):
        part(m)
    return m
