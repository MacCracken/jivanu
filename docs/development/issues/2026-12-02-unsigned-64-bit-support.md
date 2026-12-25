# The stdlib has no unsigned 64-bit compare, saturation or conversion — open

**File in:** cyrius (`docs/development/issues/`) · **Cyrius version:** 6.7.18 · **Discovered:** 2026-12-02, M0 step 4
of the jivanu port · **Severity:** Low (each port writes its own helpers; a wrong one is silent).

**2026-12-24, cyrius 6.7.24:** half of it is there. `f64_from_u64`, `f64_to_u64_sat` and `u64_add_sat` (`lib/math.cyr`,
6.7.21) give Rust's answers on every case of the math check, and jivanu 2.1.0 calls them in place of its own. Still
missing: a public unsigned compare, a saturating subtraction and multiplication on u64, and an unsigned decimal
formatter. jivanu keeps `_jvn_u64_lt`, `_jvn_u64_sat_sub`, `_jvn_u64_sat_mul` (`src/u64.cyr`) and `_jvn_jw_u64`
(`src/json.cyr`) until a cyrius release has them.

## Summary

Rust's `u64` is common in numeric libraries (populations, counts, RNG states). On Cyrius's i64 words, `*` and `+` wrap
identically and `>>` is the logical shift, so bit-level code ports. What the stdlib lacks:

| Rust | Cyrius today | What a port writes |
|---|---|---|
| `a < b` on u64 | nothing public (`math.cyr` has the private `_f64p_ult`) | `(a ^ 2⁶³) < (b ^ 2⁶³)` |
| `saturating_add` / `_sub` / `_mul` on u64 | `+|` / `-|` / `*|` clamp to **i64** | wrap-and-compare; compare-first; `mulh64(a, b) != 0` |
| `u as f64` | `f64_from` is signed: a u64 ≥ 2⁶³ reads as negative | halve with a sticky bit, convert, double |
| `f as u64` (saturating) | `f64_to` truncates to i64 (±∞ → i64::MAX/MIN, negatives kept) | NaN / `< 1` → 0, `≥ 2⁶⁴` → MAX, `[2⁶³, 2⁶⁴)` via `x − 2⁶³` |

jivanu's math check (`jivanu/scripts/probes/p0_math.cyr`) verified these forms on 1,272 lines (every u64 edge pair, the
cast's edges, round-to-nearest-even ties at 2⁶³ + 1024 and 2⁶⁴ − 1024), and its probe 1 ran the LCG for 10⁷ steps
from five seeds bit-identical to exact integers on x86_64, aarch64 and PE. `f64_from` differs from Rust's `as f64` on
11 of 16 probed values, `f64_to` from `as u64` on 10 of 20.

## Proposed fix

A small `lib/u64.cyr`: `u64_lt` / `u64_le`, `u64_sat_add` / `_sub` / `_mul`, `u64_to_f64`, `f64_to_u64_sat`, and
`fmt_u64` (unsigned decimal; `fmt_int` is signed). jivanu's forms (`port-parity.md` §0.3) are a starting point.
