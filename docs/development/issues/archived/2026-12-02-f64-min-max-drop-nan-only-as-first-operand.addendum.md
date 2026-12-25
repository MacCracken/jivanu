# Addendum to `cyrius/docs/development/issues/archived/2026-11-11-f64-min-max-drop-nan-only-as-first-operand.md`

**Status: closed in jivanu 2.1.0 (2026-12-24, cyrius 6.7.24).** Since cyrius 6.7.21 `f64_max` and `f64_min` ignore a
NaN on either side, as Rust's do. The math check now holds the stdlib's own two to Rust on all 144 ordered pairs, and
`f64_clamp` on all 72 cases, with no difference. jivanu calls them and `_jvn_max`, `_jvn_min` and `_jvn_clamp` are gone.

**Seen again: jivanu (2026-12-02, cyrius 6.7.18)** — M0 step 4 of the jivanu port. jivanu 1.1.0 calls Rust's `max`
46 times, `min` 3 and `clamp` 5; 41 of the `max` calls are `.max(0.0)` clamps on compartments, populations and
concentrations, where Rust's `NaN.max(0.0) = 0.0` is the behaviour the model relies on. The math check
(`jivanu/scripts/probes/p0_math.cyr`, `docs/development/port-parity.md` §0) measured `f64_max` / `f64_min` against
Rust's semantics on every ordered pair of 12 special values: **20 of 144 pairs differ for each**, exactly the pairs with
a NaN second operand. `f64_clamp` agrees on all 72 cases. jivanu carries `_jvn_max` / `_jvn_min` (rasayan's
`_ry_max` form) — the sixth private copy across the ports. A Rust-compatible pair in the stdlib (or `f64_max_ignore_nan`
beside the current one) would remove them.
