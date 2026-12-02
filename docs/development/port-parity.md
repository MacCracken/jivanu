# jivanu port parity — measured baselines

Measurements the port plan's parity policy (§5) and accuracy references (§5.1) rest on, recorded as they are taken.
Each section names the probe or step that produced it and how to reproduce it. No Rust is run (ADR 004): Rust's side
is always re-derived from its documented semantics or the spec's source text, in Python.

## 0. Math check: Cyrius against Rust's semantics (M0 step 4, 2026-12-02)

Probe `scripts/probes/p0_math.cyr` (Cyrius 6.7.18, x86_64 Linux), checked by `scripts/probes/p0_math_check.py`:

```sh
cyrius build scripts/probes/p0_math.cyr build/p0_math && ./build/p0_math > build/p0_math.out
python3 -I -B scripts/probes/p0_math_check.py build/p0_math.out
```

Each output line is `<kind> <op> <args> = <result>` in 64-bit patterns: **H** a candidate `_jvn_*` helper (must give
Rust's answer), **L** a literal as compiled (must be the correctly rounded binary64), **S** a stdlib builtin beside
the helper (informational). The checker re-derives Rust's answer for every line with exact integers and IEEE binary64
(its docstring names the source of each rule) and accepts any NaN pattern where Rust's result is NaN.

**Result: 1,272 lines; every H and L line agrees (0 failures).**

### 0.1 Where the stdlib differs from Rust (the S lines)

| Operation | Stdlib | Rust 1.100 | Lines that differ | Port |
|---|---|---|---|---|
| `max` / `min` | `f64_max` / `f64_min`: a NaN **second** operand is returned | a NaN operand is ignored | 20 of 144 each | `_jvn_max` / `_jvn_min` |
| ±0 in `max` / `min` | the second operand | the second operand (rasayan's measurement of rustc 1.100's lowering) | 0 | same |
| `clamp` | `f64_clamp`: the same two comparisons | NaN passes, −0 kept | 0 of 72 | either; `_jvn_clamp` written out |
| `f as u64` | `f64_to`: signed truncation (±∞ → i64::MAX/MIN, negatives kept, ≥ 2⁶³ → i64::MAX) | saturating: NaN and < 1 → 0, ≥ 2⁶⁴ → u64::MAX, [2⁶³, 2⁶⁴) exact | 10 of 20 | `_jvn_f64_to_u64` |
| `u as f64` | `f64_from`: signed (a u64 ≥ 2⁶³ reads as negative) | unsigned, round to nearest even | 11 of 16 | `_jvn_u64_to_f64` |
| negation | `0.0 - x` gives +0 for x = +0 | `-x` gives −0 | 1 of 3 | unary minus on a typed f64 |

### 0.2 What agrees as is (H lines on builtins and operators)

- **Typed f64 comparisons** are IEEE: every comparison with NaN is false except `!=`; `+0 == −0` (96 lines).
- **`f64_floor`** is IEEE floor: −0 kept, floor(−0.3) = −1, ±∞/NaN unchanged, 2⁵² − 0.5 and −(2⁵² − 0.5) exact
  (22 lines) — the port's floor for PTRS.
- **`x * x`** is `powi(x, 2)` (rustc expands it inline; jivanu's only `powi` exponent is 2).
- **`is_nan` / `is_finite`** as `x != x` and `(x − x) == 0.0` agree with Rust on every special value and a
  signalling-NaN pattern (26 lines).
- **The LCG is bit-exact on i64 words**: `*` and `+` wrap as `wrapping_mul` / `wrapping_add`, and `>>` is the logical
  shift, so `state >> 33` is Rust's. States and uniforms after steps 1, 2, 3, 10 and 1,000 for seeds 0, 1, 42, 2⁶³
  and u64::MAX all agree (50 lines).
- **`.sum()` seeded at −0.0**: the empty sum is −0, (−0) + (−0) = −0, (−0) + (+0) = +0, 1 + (−1) = +0 (6 lines).
- **Literals are correctly rounded**: `0.000000000000001`, `0.000000001`, `0.0000001` are the bits of 1e-15, 1e-9 and
  1e-7 (the spec's only exponent literals: growth, stochastic, lp, metabolism); `18.015`, `2147483648.0`, `30.0` and
  the LCG multiplier compile exactly.

### 0.3 What the port's helpers must do (M1, `src/mathx.cyr` and `src/u64.cyr`)

| Helper | Must reproduce | Form (from the probe) |
|---|---|---|
| `_jvn_max(a, b)` / `_jvn_min(a, b)` | a NaN operand ignored; equal operands give `b` | `b` NaN → `a`; else `a > b ? a : b` (`<` for min) |
| `_jvn_clamp(x, lo, hi)` | `x < lo → lo`, then `x > hi → hi`; NaN passes | the two comparisons (no panic branch: the spec's bounds are literals) |
| `_jvn_is_nan(x)` / `_jvn_is_finite(x)` | Rust's predicates on every pattern | `x != x`; `(x − x) == 0.0` |
| `_jvn_powi(x, 2)` | one rounding | `x * x` |
| `_jvn_f64_to_u64(x)` | the saturating cast | NaN or `x ≤ −1` → 0; `x < 2⁶³` → `f64_to(x)`; `x ≥ 2⁶⁴` → u64::MAX; else `f64_to(x − 2⁶³) \| 2⁶³` |
| `_jvn_u64_to_f64(u)` | one round-to-nearest-even conversion | `u ≥ 0` (signed) → `f64_from(u)`; else `h = (u >> 1) \| (u & 1)`, `f64_from(h) + f64_from(h)` |
| `_jvn_u64_lt(a, b)` | unsigned order | `(a ^ 2⁶³) < (b ^ 2⁶³)` |
| `_jvn_u64_sat_add` / `_sat_sub` / `_sat_mul` | Rust's saturating u64 ops | wrap-and-compare; compare-first; `mulh64(a, b) != 0` → u64::MAX |
| `_jvn_unsigned_abs(x)` | |x| as u64, i64::MIN → 2⁶³ | `x < 0 ? 0 − x : x` (wrapping) |
| sums | the −0.0 seed | a loop from `-z` with `z = 0.0` typed |
| negation | Rust's `-x` | unary minus on a typed f64 |

`+|` (the stdlib's saturating operator) clamps to i64, not u64, so it is never used for the spec's u64 arithmetic.

## 1. The golden corpus and its two models (M0 step 5, 2026-12-02)

`scripts/oracle/` (its README has the commands and the format). `gen.py` writes `tests/golden/` from MPFR 4.2.2
(`mpfr.py`, self-checks included); `validate.py` recomputes every row with Python's decimal module (Ziv rounding, exact
fractions for ties) and bit-level rules, sharing no model with `gen.py`.

| File | Rows | Classes | validate.py |
|---|---|---|---|
| `constants.tsv` | 5 | A | 5 agree; completeness: 5 rows = 5 items = 5 `const`/`static` lines |
| `math.tsv` | 16,706 | C 11,796 · B 1,148 · A 3,762 | 16,706 agree |

- **Mutation test**: four corrupted rows — `exp(1)` one ulp high, the exact tie `pow(9·2⁻⁴³⁰, 2.5)` rounded odd (glibc
  2.44's answer, kimiya's §8), `saturating_mul(2³², 2³²)` wrapped to 0, an `ln` row's class widened from C to D — each
  fails `validate.py` (exit 1).
- **Host independence**: the inputs are spread with MPFR's `exp`/`log`, never the host libm's, and the file header names
  no library version, so the committed digests hold on any machine with a correct MPFR (this one: glibc 2.44, MPFR
  4.2.2; CI's runner has others). `gen.py --check` regenerates byte-identical; the corpus takes 0.4 s to write.

## 2. Baselines on three targets (M0 steps 6–8, 2026-12-02)

`bash scripts/gates.sh` (12 s; logs in `build/gates/`) runs every gate one target at a time. At M0 part 3:

| Gate | x86_64 ELF | ELF `--bounds` | x86_64 PE (wine) | aarch64 (qemu) |
|---|---|---|---|---|
| parity summary | 5,213 ok, 0 failed, 11,796 pending | identical | identical | identical |
| per-function lines (shadow lines aside) | — | identical to ELF | identical to ELF | identical to ELF |
| generated cells (`probe_tables.py`) | 860 as their literals | — | 860 | 860 |

### 2a. The parity harness (M0 step 7)

`tests/parity.tcyr` replays constants (5, generated constants), genetics_tables (298, through each Rust function's
rule over the generated columns) and math (classes A and B, 4,910 rows, on the probe-verified helpers and the
builtins) — all ok at 0 ulp, signed zeros included. A mutation test (a `max(+0, −0)` row whose want differs only in
the zero's sign, a codon mapped to another amino acid, a constant off by one) fails three modules, exit 3.

### 2b. The stdlib's class-C counterparts against the accurate value (shadow lines, ungated)

| Builtin | rows | x86_64 (ELF and PE: x87) | aarch64 (the polyfill) |
|---|---|---|---|
| `f64_exp` | 2,374 | 50 at 1 ulp, the rest 0 | 159 at 1 ulp |
| `f64_ln` | 2,452 | 2 at 1 ulp | 16 at 1 ulp |

Within 1 ulp everywhere, but not correctly rounded and not the same bits on every target: the measured case for P5's
vendored primitives (M1), after which every class-C row is gated at 0 ulp.
