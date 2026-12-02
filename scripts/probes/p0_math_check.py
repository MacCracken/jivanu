#!/usr/bin/env python3
"""Probe 0's checker (port plan §4 step 4): every line of scripts/probes/p0_math.cyr's output against Rust 1.100's
semantics, re-derived here with exact integers and IEEE binary64 (Python floats), never by running Rust (ADR 004).

    python3 -I -B scripts/probes/p0_math_check.py build/p0_math.out

H (helper) and L (literal) lines must match; S (stdlib) lines are reported as same / DIFFERS, for the record in
docs/development/port-parity.md §0. Exit status: 1 if any H or L line fails, else 0.

Rust semantics modelled (the sources each rests on):
- f64::max / min: a NaN operand is ignored (NaN only when both are); equal operands, +0 and -0 included, give the
  second operand — rustc 1.100.0's lowering, measured by rasayan's golden rows (rasayan port-parity.md §0.1); the
  Rust docs leave the ±0 case unspecified.
- f64::clamp: `if x < lo { x = lo } if x > hi { x = hi } x`; NaN passes through (core::f64::clamp's body).
- floor, comparisons, negation, + − × ÷: IEEE 754 (Python floats are binary64 with correct rounding).
- `f as u64`: truncate toward zero, NaN → 0, saturate at 0 and u64::MAX (the Rust Reference, numeric casts).
- `u as f64`: round to nearest, ties to even (the Rust Reference; Python's int → float is the same rounding).
- u64 saturating_add / sub / mul, i64::unsigned_abs, wrapping_mul / wrapping_add, `>>` on u64: exact integers.
- f64 `.sum()`: a fold seeded at -0.0 (Rust ≥ 1.83's `Sum for f64`; kimiya ADR 0003's M5b amendment records rustc
  1.100's sums folding from -0.0 against its golden rows).
"""
import math
import struct
import sys
from collections import defaultdict

M64 = (1 << 64) - 1


def f(bits):
    return struct.unpack('<d', struct.pack('<Q', bits & M64))[0]


def b(x):
    return struct.unpack('<Q', struct.pack('<d', x))[0]


def isnan(x):
    return x != x


def rmax(a, c):
    if isnan(c):
        return a
    if isnan(a):
        return c
    return a if a > c else c


def rmin(a, c):
    if isnan(c):
        return a
    if isnan(a):
        return c
    return a if a < c else c


def rclamp(x, lo, hi):
    if x < lo:
        x = lo
    if x > hi:
        x = hi
    return x


def rfloor(x):
    if isnan(x) or math.isinf(x) or x == 0.0 or abs(x) >= 2.0 ** 52:
        return x
    r = float(math.floor(x))
    if r == 0.0:
        return math.copysign(0.0, x)  # floor of (0, 1) is +0; of (-1, 0) it is -1, never a zero
    return r


def f64_to_u64(x):
    if isnan(x):
        return 0
    if math.isinf(x):
        return M64 if x > 0 else 0
    t = math.trunc(x)
    if t < 0:
        return 0
    return min(t, M64)


def u64_to_f64(u):
    return float(u & M64)


def lcg(seed, steps):
    s = (seed + 1) & M64
    for _ in range(steps):
        s = (s * 6364136223846793005 + 1) & M64
    return s


def rsum(vals):
    s = -0.0
    for v in vals:
        s = s + v
    return s


LITERALS = {
    '1e-15': b(1e-15), '1e-9': b(1e-9), '1e-7': b(1e-7), '2147483648.0': b(2147483648.0), '30.0': b(30.0),
    '18.015': b(18.015), '6364136223846793005': 6364136223846793005,
}


def expected(op, args):
    """Rust's answer for one line, as a (value bits, is_nan) pair; is_nan accepts any NaN pattern."""
    x = [f(a) for a in args]
    if op in ('max', 'min', 'clamp', 'floor', 'powi2', 'neg', 'sum', 'u64_to_f64', 'lcg_f64'):
        if op == 'max':
            v = rmax(x[0], x[1])
        elif op == 'min':
            v = rmin(x[0], x[1])
        elif op == 'clamp':
            v = rclamp(x[0], x[1], x[2])
        elif op == 'floor':
            v = rfloor(x[0])
        elif op == 'powi2':
            v = x[0] * x[0]
        elif op == 'neg':
            v = -x[0]
        elif op == 'sum':
            v = rsum(x)
        elif op == 'u64_to_f64':
            v = u64_to_f64(args[0])
        else:  # lcg_f64
            v = (lcg(args[0], args[1]) >> 33) / 2.0 ** 31
        return (b(v), isnan(v))
    if op in ('gt', 'lt', 'ge', 'le', 'eq', 'ne'):
        a, c = x
        r = {'gt': a > c, 'lt': a < c, 'ge': a >= c, 'le': a <= c, 'eq': a == c, 'ne': a != c}[op]
        return (int(r), False)
    if op == 'is_nan':
        return (int(isnan(x[0])), False)
    if op == 'is_finite':
        return (int(math.isfinite(x[0])), False)
    if op == 'f64_to_u64':
        return (f64_to_u64(x[0]), False)
    u = [a & M64 for a in args]
    if op == 'u64_lt':
        return (int(u[0] < u[1]), False)
    if op == 'u64_sat_add':
        return (min(u[0] + u[1], M64), False)
    if op == 'u64_sat_sub':
        return (max(u[0] - u[1], 0), False)
    if op == 'u64_sat_mul':
        return (min(u[0] * u[1], M64), False)
    if op == 'unsigned_abs':
        s = u[0] - (1 << 64) if u[0] >> 63 else u[0]
        return (abs(s) & M64, False)
    if op == 'lcg_state':
        return (lcg(u[0], u[1]), False)
    raise ValueError(f'unknown op {op}')


def main(path):
    tally = defaultdict(lambda: [0, 0])          # (kind, op) -> [agree, disagree]
    shown = defaultdict(list)
    for n, line in enumerate(open(path), 1):
        line = line.rstrip('\n')
        if not line:
            continue
        left, _, res = line.partition(' = ')
        toks = left.split()
        kind, op, args = toks[0], toks[1], [int(t, 16) for t in toks[2:]]
        got = int(res, 16) & M64
        if kind == 'L':
            want, want_nan = LITERALS[op], False
        else:
            want, want_nan = expected(op, args)
        ok = isnan(f(got)) if want_nan else got == (want & M64)
        tally[(kind, op)][0 if ok else 1] += 1
        if not ok and len(shown[(kind, op)]) < 4:
            shown[(kind, op)].append(f'  line {n}: {line}   (Rust: 0x{want & M64:x}{" / any NaN" if want_nan else ""})')
    bad = 0
    print(f'{"kind":4} {"op":13} {"agree":>6} {"differ":>6}')
    for (kind, op), (ok, ko) in sorted(tally.items(), key=lambda kv: (kv[0][0] != 'H', kv[0][0] != 'L', kv[0][1])):
        label = 'DIFFERS' if (ko and kind == 'S') else ('FAILED' if ko else '')
        print(f'{kind:4} {op:13} {ok:6} {ko:6}  {label}')
        for s in shown[(kind, op)]:
            print(s)
        if ko and kind in ('H', 'L'):
            bad += ko
    total = sum(a + c for a, c in tally.values())
    print(f'{total} lines; {bad} helper/literal failures')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1]))
