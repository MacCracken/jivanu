#!/usr/bin/env python3
"""Probe 2 (port plan §4 step 9, P11): how often a correctly rounded `ln` / `exp` / `sqrt` takes a different branch
in jivanu 1.1.0's Poisson sampler than glibc's — the decisions where a 2.0 stream would part from 1.1.0's.

    python3 -I -B scripts/probes/probe_poisson.py [draws per λ] > build/probes/p2.out

rng.rs (rust-old/src, read as text; the key expressions are asserted below) is transcribed in its operation order.
Each λ runs one seeded stream on the accurate primitives (MPFR, scripts/oracle/mpfr.py: the 2.0 path). At every
decision that depends on a transcendental, the same values go through the host libm too (Python's math module:
glibc here, the library Rust's std calls), and a decision that comes out differently is a flip. The stream follows the
accurate path; one flip would change every later draw of that stream. Python floats are binary64 without FMA, as
rustc's code (no `mul_add`, no fast-math). No Rust is run (ADR 004).

- Knuth (λ < 30): the only transcendental is l = e^-λ, computed once per draw; when the two libraries give l the same
  bits, no decision can differ, so the stream is not simulated (0 flips for every n).
- PTRS (λ >= 30): √λ is correctly rounded in glibc too, so b, a, vr, the squeeze and the rejection tests are the same
  on both; only the final test, ln v + ln(1/α) − ln(a/us² + b) <= −λ + k·ln λ − ln k!, can differ.
"""
import math
import platform
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "oracle"))
import mpfr  # noqa: E402
import spec  # noqa: E402  (the spec's facts: what this probe reads from rust-old/)

ROOT = HERE.parents[1]
_EXPRS = ("let l = (-lambda).exp();", "let b = 0.931 + 2.53 * slam;", "let a = -0.059 + 0.02483 * b;",
             "let ln_invalpha = (1.1239 + 1.1328 / (b - 3.4)).ln();", "let vr = 0.9277 - 3.6224 / (b - 2.0);",
             "let us = 0.5 - u.abs();", "let k = ((2.0 * a / us + b) * u + lambda + 0.43).floor();",
             "if us >= 0.07 && v <= vr {", "if k < 0.0 || (us < 0.013 && v > us) {",
             "let lhs = v.ln() + ln_invalpha - (a / (us * us) + b).ln();",
             "if lhs <= -lambda + k * loglam - ln_factorial(k) {", "if k < 20.0 {",
             "(x - 0.5) * x.ln() - x + 0.5 * (2.0 * core::f64::consts::PI).ln() + 1.0 / (12.0 * x)",
             "- 1.0 / (360.0 * x * x2)", "+ 1.0 / (1260.0 * x * x2 * x2)", "const PTRS_THRESHOLD: f64 = 30.0;")


@spec.fact("probe_poisson.rng_rs_holds_the_model")
def _rng_rs_holds_the_model():
    """The drift guard: the PTRS expressions this probe transcribes are in rng.rs's text (True once checked)."""
    src = (spec.RUST / "src" / "rng.rs").read_text(encoding="utf-8")
    for expr in _EXPRS:
        assert expr in src, f"rng.rs changed: {expr}"
    return True


_rng_rs_holds_the_model()

M64 = (1 << 64) - 1
MULT = 6_364_136_223_846_793_005


class Prims:
    def __init__(self, name, exp, ln, sqrt):
        self.name, self.exp, self.ln, self.sqrt = name, exp, ln, sqrt


ACC = Prims("accurate (MPFR)", mpfr.exp, mpfr.log, mpfr.sqrt)
LIBM = Prims("host libm", math.exp, math.log, math.sqrt)


def ln_factorial(k, P):
    if k < 20.0:
        product = 1.0
        i = 2.0
        while i <= k:
            product *= i
            i += 1.0
        return P.ln(product)
    x = k + 1.0
    x2 = x * x
    return ((x - 0.5) * P.ln(x) - x + 0.5 * P.ln(2.0 * math.pi) + 1.0 / (12.0 * x)
            - 1.0 / (360.0 * x * x2) + 1.0 / (1260.0 * x * x2 * x2))


def ptrs_constants(lam, P):
    slam = P.sqrt(lam)
    loglam = P.ln(lam)
    b = 0.931 + 2.53 * slam
    a = -0.059 + 0.02483 * b
    ln_invalpha = P.ln(1.1239 + 1.1328 / (b - 3.4))
    vr = 0.9277 - 3.6224 / (b - 2.0)
    return slam, loglam, b, a, ln_invalpha, vr


def ptrs_stream(lam, draws, seed):
    st = (seed + 1) & M64

    def nxt():
        nonlocal st
        st = (st * MULT + 1) & M64
        return (st >> 33) / 2147483648.0

    ca, cg = ptrs_constants(lam, ACC), ptrs_constants(lam, LIBM)
    if ca[0] != cg[0] or ca[2:4] != cg[2:4] or ca[5] != cg[5]:
        raise AssertionError("sqrt differs between the libraries: the squeeze would differ too")
    _, loglam_a, b, a, linv_a, vr = ca
    loglam_g, linv_g = cg[1], cg[4]
    iters = tests = flips = value_diffs = 0
    for _ in range(draws):
        while True:
            iters += 1
            u = nxt() - 0.5
            v = nxt()
            us = 0.5 - abs(u)
            k = math.floor((2.0 * a / us + b) * u + lam + 0.43)
            k = float(k)
            if us >= 0.07 and v <= vr:
                break
            if k < 0.0 or (us < 0.013 and v > us):
                continue
            tests += 1
            lhs_a = ACC.ln(v) + linv_a - ACC.ln(a / (us * us) + b)
            rhs_a = -lam + k * loglam_a - ln_factorial(k, ACC)
            lhs_g = LIBM.ln(v) + linv_g - LIBM.ln(a / (us * us) + b)
            rhs_g = -lam + k * loglam_g - ln_factorial(k, LIBM)
            if (lhs_a, rhs_a) != (lhs_g, rhs_g):
                value_diffs += 1
            acc_ok, libm_ok = lhs_a <= rhs_a, lhs_g <= rhs_g
            if acc_ok != libm_ok:
                flips += 1
            if acc_ok:
                break
    same_consts = (loglam_a == loglam_g) and (linv_a == linv_g)
    return iters, tests, value_diffs, flips, same_consts


def main(argv):
    draws = int(argv[1]) if len(argv) > 1 else 10_000_000
    print(f"probe_poisson: rng.rs transcribed; {draws} draws per PTRS λ; host libm {platform.libc_ver()}; "
          f"MPFR {mpfr.VERSION}")
    for lam in (1e-9, 1.0, math.nextafter(30.0, 0.0)):
        la, lg = ACC.exp(-lam), LIBM.exp(-lam)
        same = mpfr.bits(la) == mpfr.bits(lg)
        print(f"knuth λ={lam!r}: e^-λ accurate 0x{mpfr.bits(la):016x}, libm 0x{mpfr.bits(lg):016x} -> "
              + ("same bits: 0 flips for any number of draws" if same else "DIFFERENT: simulate"))
    for lam in (30.0, 100.0, 1e4, 1e6, 1e9):
        iters, tests, vdiff, flips, same = ptrs_stream(lam, draws, 2026)
        print(f"ptrs λ={lam!r}: {draws} draws, {iters} iterations, {tests} final log tests; "
              f"ln λ and ln(1/α) {'same' if same else 'DIFFER'}; {vdiff} tests with a different value, "
              f"{flips} flips")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
