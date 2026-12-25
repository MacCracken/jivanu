# Addendum to `ganita/docs/development/issues/archived/2026-11-09-correctly-rounded-exp-sin-cos-hypot.md`

**Status: closed in jivanu 2.1.0 (2026-12-24, cyrius 6.7.24).** ganita 1.3.0 added the correctly rounded tier this asks
for (`ganita_f64_exp_cr`, `_expm1_cr`, `_ln_cr`, `_log1p_cr`, `_log10_cr`, `_pow_cr` and the rest), and 1.5.1, the
ganita cyrius 6.7.24 bundles, gives a quiet NaN for a signaling one in `pow_cr`, which jivanu's own copy did. jivanu
calls them and its copies (`src/mathx.cyr`, `src/mathx_data.cyr`, `scripts/vendor_mathx.py`) are gone. All 10,643
class-C rows of the golden `math` module, and every other golden value, replay with the same bits.

**Another consumer, and two more functions: jivanu (2026-12-02, cyrius 6.7.18, ganita 1.2.15).** jivanu's spec calls
`exp` (14 sites), `ln` (15), `exp_m1` (1), `ln_1p` (1), `powf` (1) and, through kimiya, `log10`. Its golden values are
correctly rounded (jivanu ADR 006), so it vendors correctly rounded `exp`, `expm1`, `ln`, `pow` (rasayan's mathx) and
`log1p` (pramana's crmath_ext) — **the sixth private copy** (impetus, kimiya, ushma, rasayan, pramana, jivanu).

Measured at M0 (`jivanu/docs/development/port-parity.md` §2b): the stdlib `f64_exp` is 1 ulp off the correctly rounded
value on **50 of 2,374** golden rows on x86_64 (x87) and **159** on aarch64 (the polyfill); `f64_ln` on 2 and 16 of
2,452. Within 1 ulp everywhere, but target-dependent. ganita's `_gn_expm1` / `_gn_log1p` are private fdlibm ports. A
public correctly rounded tier in ganita covering **exp, expm1, ln, log1p, log10, pow** (and sin/cos/hypot as filed)
would serve all six projects.

**The duplication shows at link time too (jivanu M1 part 1).** A program that links kimiya's bundle and jivanu's
`[lib.kimiya]` carries two copies of the same MPFR tables (kimiya's `_KM_CR_*`, jivanu's `_JVN_KM_CR_*`): 132,040
bytes of static data, just past the compiler's 128 KiB advisory (`large static data … consider alloc()`), which
neither bundle reaches alone. One shared tier would hold one copy.
