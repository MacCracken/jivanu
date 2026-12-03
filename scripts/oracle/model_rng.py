"""jivanu 1.1.0's rng.rs (crate-private), transcribed for the golden rows: the accurate model (ADR 006).

The LCG with exact integers; Knuth's and PTRS's Poisson samplers and ln_factorial in rng.rs's operation order, every
transcendental through MPFR (mpfr.py), √ correctly rounded, Python's binary64 arithmetic around them (no FMA, as
rustc's code). Each transcribed expression is asserted to be in rng.rs verbatim, so a change to the spec stops the
generator instead of passing silently. validate.py's second model (decimal, its own transcription) checks every row."""
import math
from pathlib import Path

import mpfr
import spec

_EXPRS = (
    "state: seed.wrapping_add(1),",
    "self.state = self.state.wrapping_mul(LCG_MULTIPLIER).wrapping_add(1);",
    "(self.state >> 33) as f64 / TWO_POW_31",
    "if lambda < PTRS_THRESHOLD {",
    "let l = (-lambda).exp();",
    "p *= self.next_f64();",
    "if p <= l {",
    "k.saturating_sub(1)",
    "let slam = lambda.sqrt();",
    "let loglam = lambda.ln();",
    "let b = 0.931 + 2.53 * slam;",
    "let a = -0.059 + 0.02483 * b;",
    "let ln_invalpha = (1.1239 + 1.1328 / (b - 3.4)).ln();",
    "let vr = 0.9277 - 3.6224 / (b - 2.0);",
    "let u = self.next_f64() - 0.5;",
    "let v = self.next_f64();",
    "let us = 0.5 - u.abs();",
    "let k = ((2.0 * a / us + b) * u + lambda + 0.43).floor();",
    "if us >= 0.07 && v <= vr {",
    "if k < 0.0 || (us < 0.013 && v > us) {",
    "let lhs = v.ln() + ln_invalpha - (a / (us * us) + b).ln();",
    "if lhs <= -lambda + k * loglam - ln_factorial(k) {",
    "if k < 20.0 {",
    "product *= i;",
    "(x - 0.5) * x.ln() - x + 0.5 * (2.0 * core::f64::consts::PI).ln() + 1.0 / (12.0 * x)",
    "- 1.0 / (360.0 * x * x2)",
    "+ 1.0 / (1260.0 * x * x2 * x2)",
    "const LCG_MULTIPLIER: u64 = 6_364_136_223_846_793_005;",
    "const TWO_POW_31: f64 = 2_147_483_648.0;",
    "const PTRS_THRESHOLD: f64 = 30.0;",
)


@spec.fact("model_rng.rng_rs_holds_the_model")
def _rng_rs_holds_the_model():
    """The drift guard: every expression this model transcribes is in rng.rs's text (a spec fact: True once checked)."""
    src = (spec.RUST / "src" / "rng.rs").read_text(encoding="utf-8")
    for expr in _EXPRS:
        assert expr in src, f"rng.rs changed: {expr}"
    return True


_rng_rs_holds_the_model()

M64 = (1 << 64) - 1
MULT = 6_364_136_223_846_793_005


class Lcg:
    def __init__(self, seed):
        self.state = (seed + 1) & M64

    def next_f64(self):
        self.state = (self.state * MULT + 1) & M64
        return (self.state >> 33) / 2147483648.0

    def poisson(self, lam):
        return self._knuth(lam) if lam < 30.0 else self._ptrs(lam)

    def _knuth(self, lam):
        l = mpfr.exp(-lam)
        k = 0
        p = 1.0
        while True:
            k += 1
            p *= self.next_f64()
            if p <= l:
                break
        return max(k - 1, 0)

    def _ptrs(self, lam):
        slam = mpfr.sqrt(lam)
        loglam = mpfr.log(lam)
        b = 0.931 + 2.53 * slam
        a = -0.059 + 0.02483 * b
        ln_invalpha = mpfr.log(1.1239 + 1.1328 / (b - 3.4))
        vr = 0.9277 - 3.6224 / (b - 2.0)
        while True:
            u = self.next_f64() - 0.5
            v = self.next_f64()
            us = 0.5 - abs(u)
            x = (2.0 * a / us + b) * u + lam + 0.43
            k = x if not math.isfinite(x) else float(math.floor(x))   # λ = ∞ (tau-leaping): ±∞ or NaN, as Rust's floor
            if us >= 0.07 and v <= vr:
                return f64_as_u64(k)
            if k < 0.0 or (us < 0.013 and v > us):
                continue
            lhs = mpfr.log(v) + ln_invalpha - mpfr.log(a / (us * us) + b)
            if lhs <= -lam + k * loglam - ln_factorial(k):
                return f64_as_u64(k)


def f64_as_u64(x):
    """Rust's `as u64`: NaN and below 0 give 0, +∞ and above 2^64 − 1 saturate."""
    if x != x or x < 0:
        return 0
    if x == math.inf:
        return M64
    return min(int(x), M64)


def ln_factorial(k):
    if k < 20.0:
        product = 1.0
        i = 2.0
        while i <= k:
            product *= i
            i += 1.0
        return mpfr.log(product)
    x = k + 1.0
    x2 = x * x
    return ((x - 0.5) * mpfr.log(x) - x + 0.5 * mpfr.log(2.0 * math.pi) + 1.0 / (12.0 * x)
            - 1.0 / (360.0 * x * x2) + 1.0 / (1260.0 * x * x2 * x2))
