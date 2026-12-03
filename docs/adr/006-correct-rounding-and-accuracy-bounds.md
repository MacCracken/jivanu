# ADR 006: Correct rounding and fixed accuracy bounds

## Status

Accepted (2026-12-02, with ADR 004: P3, P4, P5). The bounds table is filled as M0 and M1–M7 measure each area; a
bound, once entered, may only tighten.

## Context

jivanu 1.1.0's transcendentals come from glibc through Rust std: `exp` (14 call sites), `ln` (15), `exp_m1` (1),
`ln_1p` (1), `powf` (1), and `log10` through kimiya 1.2.0's `ph_from_h_concentration`. glibc is not correctly rounded
everywhere. The Cyrius stdlib's `f64_exp` / `f64_ln` are within 1 ulp but not correctly rounded and differ by target
(x87 on x86_64, a polyfill on aarch64); ganita's `expm1` / `log1p` are private fdlibm ports (`_gn_*`, ~0.87 ulp); the
stdlib has no public `is_nan` / `is_finite`, and its `f64_min` / `f64_max` differ from Rust on NaN. The maintainer's
standing policy across the ports (kimiya ADR 0006, rasayan ADRs 0003/0005, pramana ADR 009) is to be better than
glibc and identical on every target.

A golden row's value is the source's algorithm evaluated accurately; for an approximate algorithm (forward Euler,
RK4, the simplex, the samplers) that value is not the mathematical answer, so accuracy also needs references that
bound the algorithm itself.

## Decision

1. **Every transcendental primitive jivanu calls is correctly rounded and target-independent**: private
   `_jvn_cr_exp`, `_jvn_cr_expm1`, `_jvn_cr_ln`, `_jvn_cr_pow` vendored from rasayan's `src/mathx.cyr` (kimiya →
   ushma lineage) and `_jvn_cr_log1p` from pramana's `src/crmath_ext.cyr`, unless the stdlib or ganita hosts a shared
   correctly rounded set at the pin (checked at M1; port plan §8). `f64_sqrt` and `f64_floor` are the exact builtins.
   `_jvn_min`, `_jvn_max`, `_jvn_clamp`, `_jvn_is_finite`, `_jvn_is_nan` and `_jvn_powi` reproduce Rust's semantics
   exactly. `[lib.kimiya]`'s `log10` is kimiya 2.0.1's own correctly rounded primitive.
2. **Golden values are accurate**: the source's operation order in binary64 with MPFR primitives. There is no
   "accepted misrounding" class; a port value equal to glibc's misrounded value is a failure.
3. **Class C is compared at 0 ulp** against those values, on x86_64 ELF, x86_64 PE and aarch64.
4. **Functional parity is unchanged**: results, error codes, check order and branches follow the spec; where a
   correctly rounded primitive changes a branch (a PTRS decision, a guard at a threshold), the accurate evaluation
   takes the other branch and so must the port (ADR 005 row 7).
5. **Accuracy references with fixed bounds** (port plan §5.1), each measured, then entered below:

| Area | Reference | Bound | Measured |
|---|---|---|---|
| FBA status | exact rational two-phase simplex (`exact_lp.py`) | identical, except where lp.rs's own tolerances decide (an exact infeasibility within 10⁻⁷·scale, an improving ray gaining ≤ 10⁻⁹ per unit, a bound whose slope along a ray is ≤ 10⁻⁹): those are the spec's behaviour, which the port transcribes (P10) | M0 probe 3, 2026-12-02: 101,495 of 101,500 identical, 5 within the tolerances, 0 otherwise |
| FBA objective | exact rational optimum z*; the float solution's objective evaluated exactly | relative error ≤ 10⁻¹¹ | M0 probe 3: worst 7.1·10⁻¹³ (the degenerate family) |
| FBA feasibility | every row's residual and the extra constraint's shortfall, evaluated exactly | ≤ 10⁻¹⁰ (absolute, at the data's unit scale) | M0 probe 3: worst 1.6·10⁻¹¹ |
| FVA endpoints | exact rational min and max of each flux under the threshold FVA computes (Z − (1 − fraction)·|Z| − 10⁻⁹·(1 + |Z|), a binary64 value taken exactly), each LP's exact status agreeing with the float one or inside lp.rs's tolerances | relative error ≤ 10⁻¹¹ (|e − e*| / max(1, |e*|)); ±inf exactly where that LP is unbounded | M3 part 2b, 2026-12-02: worst 9.7·10⁻¹⁴ over 135 FVA problems (1,594 exact LPs with the FBA rows), 0 status differences; the FBA rows' worst objective error 8.7·10⁻¹⁵, residual 2.9·10⁻¹⁴ |
| Closed forms (growth laws, Monod, MM, Bateman, IV, Tmax, Hill, kill curves) | mpmath, 60 digits, on the exact formula | pending, per function, in ulp | M2–M5 |
| Euler / RK4 trajectories | a reference solution: classical RK4 in Python's `decimal` at 50 digits with 8,192 steps (and 4,096, whose difference bounds its own error; mpmath is not in the stdlib-only tooling), against the golden trajectories of one SIR and one SEIR problem at 8, 16, 32, 64 and 128 steps over the same span; and the Kermack–McKendrick final size (a unit test on both twins) | observed order of each halving past the first: Euler in [0.9, 1.1], RK4 in [3.8, 4.2]; the finest error at least 1,000× the reference's | M5 part 1, 2026-12-02: SIR Euler 0.93, 0.96, 0.98 (error 2.3·10⁻³ at 128 steps), RK4 3.92, 3.96, 3.98 (1.8·10⁻¹⁰); SEIR Euler 0.97, 0.99, 0.99 (4.0·10⁻⁴), RK4 3.88, 3.91, 3.94 (1.7·10⁻¹²); final-size residual below 5·10⁻³. At 256 steps SEIR's RK4 error (7·10⁻¹⁴) is rounding, not truncation, so the family stops at 128. M5 part 2, the two-compartment model, which has a step and no trajectory: one step at dt = 1/2 … 1/32 against the exact biexponential solution (Sylvester's formula, decimal at 50 digits) gives the local order — bounds Euler [1.8, 2.2], RK4 [4.6, 5.4] — measured Euler 1.95, 1.97, 1.99 and RK4 4.97, 4.99, 4.99 (one-step error 1.8·10⁻¹ and 7.5·10⁻⁸ at 1/32). Growth's competition has no trajectory function either; its RK4 step is hisab's, which the numerics rows pin |
| Poisson samplers, SSA | exact pmf; analytic pure-death mean | goodness of fit at fixed seeds; moments | M1, M6 |
| Literature values | `tests/validation.rs` | as the Rust tests | every milestone |

## Amendment (M1 part 1, 2026-12-02): the primitives as built

- **Source.** Item 1's primitives are vendored from the root of their lineage, **kimiya 2.0.1** (tag `2.0.1`,
  `9cb3936`, `src/mathx.cyr` and `src/mathx_data.cyr`), not rasayan's copy (kimiya → ushma → rasayan): the dependency
  closure of `_km_cr_exp`, `_km_cr_expm1`, `_km_cr_ln`, `_km_cr_pow` (38 functions, 32 tables), plus **pramana
  2.0.1**'s `log1p` (tag `2.0.1`, `4a3d02e`, `src/crmath_ext.cyr`, 6 functions), which is built on kimiya's ln core
  under pramana's names for it. One lineage, both read from git tags, as pramana's own `scripts/vendor_crmath.py`.
- **Names.** kimiya's `_km_` → `_jvn_km_` (`_jvn_km_cr_exp` …), pramana's `_pmn_` → `_jvn_pmn_`
  (`_jvn_pmn_cr_log1p`), so the origin shows and nothing collides with jivanu's own helpers or with kimiya's bundle in
  `[lib.kimiya]`. The Rust-semantics helpers are jivanu's: `src/f64.cyr` and `src/u64.cyr`.
- **Verification.** `scripts/vendor_mathx.py . --check` proves both files are the tags' text, renamed, byte for byte.
  The 10,643 class-C `math` rows (exp, exp_m1, ln, ln_1p, powf) pass at **0 ulp** on x86_64 ELF, PE and aarch64. No
  separate dense MPFR sweep is run here: the code is kimiya's and pramana's unchanged, and their own sweeps cover it
  (kimiya ADR 0006; pramana `scripts/crverify/`).
- **log10.** kimiya's `ph_from_h_concentration` calls `log10` inside kimiya, not jivanu: its rows left `math.tsv`, and
  probe 6 checks kimiya's function end to end (2,018 calls, identical to the accurate value).

## Consequences

- **Positive** — results are the best binary64 can hold and identical on every target; the references show the
  algorithms are right, not only reproduced.
- **Negative** — jivanu carries a private copy of the primitives (the sixth across the ports) until upstream hosts a
  shared set; correctly rounded primitives cost more than the stdlib's (measured, not gated).
- **Neutral** — M0 probe 2 measures how often accurate primitives change a seeded stream.

## Alternatives considered

- **Stdlib polyfills (≤ 1 ulp)**: not correctly rounded, target-dependent for exp/ln, and no public expm1/log1p.
- **glibc's bits**: target-dependent and knowingly wrong in the last place; also requires running the spec.
- **Golden rows only, no independent references** (rasayan): a misreading shared by the Python model and the port
  would pass.
