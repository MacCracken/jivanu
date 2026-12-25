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
| Closed forms (growth laws, Monod, MM, Bateman, IV, Tmax, Hill, kill curves: every closed form of M2–M5; bridge.rs's PK/PD indices, multi-dosing, the trough, the biofilm bridges and the ODE step since M7 part 1) | the exact formula at the row's inputs (`closed_forms.py`): fractions for a rational one; `decimal` from 60 digits for exp, ln and real powers, the precision doubled until two evaluations agree to 40 digits (mpmath is not in the stdlib-only tooling) | per function, on c = e / (1 + κ + A), with e the golden value's error in ulp, κ the formula's componentwise condition number and A the source form's own amplification: 0.5, 1, 2 or 5 (amendment below); ≤ 0.5 ulp for the four single divisions | M5 part 4, 2026-12-02: 47 functions, 13,348 values, 79.0 % correctly rounded, every one within its bound; worst c 2.70 (cardinal_temperature); 374 outside the reference's domain (subnormal inputs or values, overflows, an intermediate out of range at an edge input); M7 part 1: bridge's 11 more, 2,459 values, 72.3 % correctly rounded, every one within its bound, worst c 0.746 (biofilm_limited_growth; amendment below); M7 part 2: the 4 kimiya bridges, 879 values, every one within its bound, worst c 0.869 (temperature_adjusted_michaelis_menten); 62 functions, 16,686 values in all |
| Euler / RK4 trajectories | a reference solution: classical RK4 in Python's `decimal` at 50 digits with 8,192 steps (and 4,096, whose difference bounds its own error; mpmath is not in the stdlib-only tooling), against the golden trajectories of one SIR and one SEIR problem at 8, 16, 32, 64 and 128 steps over the same span; and the Kermack–McKendrick final size (a unit test on both twins) | observed order of each halving past the first: Euler in [0.9, 1.1], RK4 in [3.8, 4.2]; the finest error at least 1,000× the reference's | M5 part 1, 2026-12-02: SIR Euler 0.93, 0.96, 0.98 (error 2.3·10⁻³ at 128 steps), RK4 3.92, 3.96, 3.98 (1.8·10⁻¹⁰); SEIR Euler 0.97, 0.99, 0.99 (4.0·10⁻⁴), RK4 3.88, 3.91, 3.94 (1.7·10⁻¹²); final-size residual below 5·10⁻³. At 256 steps SEIR's RK4 error (7·10⁻¹⁴) is rounding, not truncation, so the family stops at 128. M5 part 2, the two-compartment model, which has a step and no trajectory: one step at dt = 1/2 … 1/32 against the exact biexponential solution (Sylvester's formula, decimal at 50 digits) gives the local order — bounds Euler [1.8, 2.2], RK4 [4.6, 5.4] — measured Euler 1.95, 1.97, 1.99 and RK4 4.97, 4.99, 4.99 (one-step error 1.8·10⁻¹ and 7.5·10⁻⁸ at 1/32). Growth's competition has no trajectory function either; its RK4 step is hisab's, which the numerics rows pin |
| Poisson samplers, SSA | the exact law (`stats.py`): Poisson(λ) for the samplers; for the SSA's and growth's Gillespie's final population, binomial (pure death, so the analytic mean n₀e^(−dt) too), negative binomial (pure birth) and Kendall's birth–death law | per histogram row, at its fixed seed (deterministic: a pass stays a pass), Pearson's χ² p ≥ 10⁻³ and the mean's and variance's z-scores within ±4 | M6 part 2, 2026-12-02: 12 Poisson histograms of 20,000 draws (λ = 0.5 to 10⁹, both sides of PTRS_THRESHOLD) p 0.033–0.979, |z| ≤ 1.92; 5 final-population histograms of 2,000 runs p 0.39–0.95, |z| ≤ 1.16 (amendment below) |
| Time-kill survival | the exact log-survival integral of an IV run above the MIC throughout, ln S(T) = −k·[C₀/(MIC·k_e)·(1 − e^(−k_e·T)) − T] (decimal, 50 digits), against the golden curve's last point at 8, 16, 32, 64 and 128 steps over T = 5 h | the trapezoid's observed order of each halving past the first in [1.9, 2.1] | M7 part 1, 2026-12-02: 2.000, 2.000, 2.000, 2.000 (log-survival error 2.6·10⁻³ at 8 steps, 1.0·10⁻⁵ at 128, far above the golden value's own rounding); Rust's own test (500 steps within 10⁻⁵) passes on the port |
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

## Amendment (M5 part 4, 2026-12-02): the closed-form reference as built

- **What it measures.** A golden value is the source's algorithm evaluated accurately; the port reproduces it at
  0 ulp. `scripts/oracle/closed_forms.py`, run by `validate.py` on each module that has closed forms, compares it
  with the function's formula evaluated exactly at the same binary64 inputs: the doc comment's formula (Rosso's CTMI
  and CPM, Zwietering's Gompertz, the Bateman function …; attachment_rate, which documents none, by its expression),
  written where it cancels in a form that does not, so that no cancellation decides the reference's precision. A
  rational formula is evaluated in fractions; one with exp, ln or a real power in `decimal`, from 60 digits until two
  evaluations agree to 40. 47 functions: growth's 14, biofilm's 2, metabolism's 8, genetics' 3, epidemiology's 5,
  pharmacokinetics' 9 and resistance's 6 (every checkerboard cell). Outside it: the steps and trajectories (the
  order rows above), genetics' counts and table sums (`gc_content`, `protein_molecular_weight`).
- **The measure.** e = |golden − f(x)| / ulp(f(x)). An ill-conditioned input moves the exact value by more than a
  rounding does (herd immunity at R₀ = 1 − 2⁻⁵³: 4.5·10¹⁵ ulp, κ = 9·10¹⁵), so e is set against κ = Σ|xᵢ·∂f/∂xᵢ| / |f|,
  by central differences on the exact formula. Where the source's own form amplifies its roundings beyond κ, A adds
  that amplification, computed from the row: logistic_growth and baranyi_roberts, A = |N − K| / K (their denominator
  1 + ((K − n₀)/n₀)·e^(−μt) cancels when n₀ > K); gompertz, A = |ln(N/n₀)| (the exponent it exponentiates is rounded
  first). The bound is on c = e / (1 + κ + A).
- **The bounds**, each the first of 0.5, 1, 2, 5 at or above 1.5 times the worst c measured (`BOUND`; they may only
  tighten). Correctly rounded (≤ 0.5 ulp, one division of exact inputs): `lineweaver_burk`, `lineweaver_burk_line`,
  `r_naught`, `plasma_concentration`.

| c ≤ | Functions |
|---|---|
| 0.5 | maintenance_substrate_rate, diffusion_through_matrix, mutation_rate, case_fatality_rate, effective_r, auc_iv_bolus, resistance_transfer_rate, fic_interaction |
| 1 | exponential_growth, doubling_time, monod_kinetics, chemostat_steady_state, baranyi_roberts, ratkowsky_temperature, apparent_yield, tilman_r_star, cross_feeding_growth, michaelis_menten, competitive_inhibition, herd_immunity_threshold, critical_vaccination_coverage, half_life, elimination_rate, iv_bolus_concentration, oral_concentration, oral_cmax, auc_trapezoidal, kill_curve, fic_index, combination_kill_curve, checkerboard |
| 2 | logistic_growth, gompertz, cardinal_ph, attachment_rate, uncompetitive_inhibition, noncompetitive_inhibition, hill_equation, emax_model, hardy_weinberg, selection_coefficient, oral_tmax |
| 5 | cardinal_temperature |

- **Outside the reference's domain** (counted, not bounded): 222 values with a subnormal input; 97 whose exact value is
  subnormal; 29 that overflow, each ±inf in its row as required; and 26 where an intermediate leaves the range, each
  at an edge input (f64::MAX, 10³⁰⁸, ±10³⁰⁰, 2⁻¹⁰²²) — Michaelis–Menten at S = K_m = 10³⁰⁸ is ∞/∞ = NaN where the value
  is 1, oral_concentration at k_a = 10³⁰⁸ is ∞ where it is 9.05. Such a value away from an input beyond 2^±511 is a
  failure, not a range value.
- **Findings** (the source's behaviour, transcribed by P10; nothing in the port changes):
  - logistic_growth and baranyi_roberts are not backward stable when n₀ > K: at n₀/K = 6·10⁵ and t = 0, where κ = 1,
    the value is 1.4·10⁵ ulp off (relative 2.5·10⁻¹¹). The same function as K·n₀ / (n₀ + (K − n₀)·e^(−rt)) does not
    cancel; changing it changes values, so it would be a post-port change with an ADR 005 row (the roadmap's accuracy
    candidates).
  - gompertz exponentiates a rounded logarithm: its error grows with |ln(N/n₀)| (21.6 ulp at 46.8, κ = 1.04).
- **Checked.** 13 planted mutations each fail it: a correctly rounded function one ulp high, LN_2 read as 0.6931,
  Gompertz's e as 2.718, Hill's K/S inverted, the kill curve without its −1, the Bateman limit without k_a,
  Ratkowsky's guard dropped, an underflow to 0 and an overflow to ∞ at moderate inputs, values 10 and 30 ulp off at
  small κ, a checkerboard cell 3 ulp off, and a function's rows removed.

## Amendment (M6 part 2, 2026-12-02): the sampler and SSA reference as built

- **The rows.** 17 golden histogram rows hold the algorithm's counts, which both models reproduce and the port replays
  on every target: `rng::Lcg::poisson [histogram]` (20,000 draws at one seed per λ for 12 values of λ: 0.5, 1, 4, 10,
  the double below 30, 30, 31, 100, 10³, 10⁴, 10⁶, 10⁹; unit cells below λ = 40, else cells of ⌊σ/4⌋ over λ ± 6σ;
  with Σk and Σ(k − ⌊λ⌋)² for the moments) and the final population over 2,000 seeded runs of
  `stochastic::gillespie_ssa` (pure death from 20, pure birth from 5, birth–death from 5) and
  `growth::gillespie_birth_death` (birth–death from 5, pure death from 20).
- **The laws** (`scripts/oracle/stats.py`, run by `validate.py`): Poisson(λ) by the recurrence from its mode,
  normalized (good to about 10⁻¹⁰); Binomial(n₀, e^(−dt)); the Yule law n₀ + NegBin(n₀, e^(−bt)); Kendall's law from
  one ancestor, P(0) = α and P(n) = (1 − α)(1 − β)β^(n − 1), convolved n₀ times. Each law's mean and variance agree with
  the closed forms (n₀e^((b − d)t) and n₀(b + d)/(b − d)·e^((b − d)t)(e^((b − d)t) − 1)) to 10⁻¹⁵ relative.
- **The checks**, per row: Pearson's χ² over cells merged from the left to expect at least 5, its p-value from the
  regularized upper incomplete gamma, bound p ≥ 10⁻³; the sample mean's and variance's z-scores against the law's μ, σ²
  and μ₄, bound |z| ≤ 4. A row's seed is fixed, so its statistics are numbers, not chances: the bounds hold as measured.
- **Checked.** Eight planted bugs each fail it: Knuth returning k for k − 1, PTRS's squeeze bound v_r read as 1, its
  ln(1/α) dropped, its slow path accepting without the test, the SSA's waits doubled, its selection threshold scaled by
  0.8, pure birth at 1.1 times its rate, and the reference's own Yule law read from n₀ − 1. One plausible misreading is
  *not* a distribution change: PTRS's +0.43 read as +0.93 moves the fast path's mean by the shift and the slow path's
  the other way, and 10⁶ draws in unit cells still fit Poisson(100) (p 0.25); the transformed rejection absorbs it.

## Amendment (M7 part 1, 2026-12-02): bridge.rs's closed forms and the time-kill reference

- **The closed forms.** `closed_forms.py` adds bridge.rs's 11: time_above_mic and regrowth_time (ln(C₀/MIC)/k_e),
  cmax_mic_ratio, auc_mic_ratio and dose_for_cmax_mic (rational), multi_dose_concentration (the superposition),
  steady_state_trough (its form (C₀/V)/(e^(k_e·τ) − 1), which does not cancel), biofilm_limited_growth (Monod on the
  diffusion flux), biofilm_kill_curve, post_antibiotic_effect and time_kill_ode_step (one Euler step of the logistic
  and Emax ODE, at least 0). The stage tables are constants (class A rows, each against the source's `match` arm).
- **Guards on rounded values.** time_above_mic and regrowth_time compare the rounded C₀ = dose / V_d with the MIC,
  multi_dose_concentration the rounded k·τ with t, biofilm_kill_curve the concentration with the rounded effective MIC.
  The reference takes each such branch as the source does and measures the value on it: at C₀ = 1/3 rounding onto a MIC
  of 1/3, T>MIC is 0 by the source's definition, and the exact ratio's ln(1 + 2⁻⁵⁴) is no error of its value.
- **Fixed inputs and two amplifications.** A count and a table factor (the doses, the stage's multiplier) are held
  fixed in κ. steady_state_trough's 1 − e^(−k_e·τ) cancels when k_e·τ is small, A = 1/(e^(k_e·τ) − 1);
  multi_dose_concentration sums its doses left to right, A = doses summed − 1 (the recursive sum's bound). Where A
  reaches 2⁵³ the source form has no digit left; such a value is counted outside the domain (1 row: the trough at
  k_e·τ = 10⁻²⁰ is ∞).
- **Measured** (each bound the first of 0.5, 1, 2, 5 at or above 1.5 × the worst c):

| Function | Values | Correctly rounded | Worst c | Bound |
|---|---|---|---|---|
| time_above_mic | 223 | 173 | 0.541 | 1 |
| regrowth_time | 155 | 111 | 0.444 | 1 |
| cmax_mic_ratio | 211 | 171 | 0.241 | 0.5 |
| auc_mic_ratio | 213 | 137 | 0.311 | 0.5 |
| dose_for_cmax_mic | 210 | 170 | 0.286 | 0.5 |
| multi_dose_concentration | 268 | 185 | 0.487 | 1 |
| steady_state_trough | 217 | 50 | 0.451 | 1 |
| biofilm_limited_growth | 221 | 139 | 0.746 | 2 |
| biofilm_kill_curve | 272 | 209 | 0.325 | 0.5 |
| post_antibiotic_effect | 222 | 198 | 0.551 | 1 |
| time_kill_ode_step | 247 | 236 | 0.277 | 0.5 |

- **Finding** (the source's behaviour, transcribed by P10): steady_state_trough is not backward stable for small
  k_e·τ. Its (C₀·e^(−k_e·τ)) / (1 − e^(−k_e·τ)) loses about log₁₀(1/(k_e·τ)) digits — 365 ulp at k_e·τ = 1.2·10⁻³,
  inside the seeded range, 5.4·10⁸ ulp at 10⁻¹⁰ — and is ∞ below k_e·τ = 2⁻⁵³ where the trough is finite.
  C₀ / expm1(k_e·τ) does not cancel; changing it changes values, so it is a post-port change with an ADR 005 row (the
  roadmap's accuracy candidates, beside the logistic form).
- **The time-kill reference.** The trapezoid on a smooth integrand has global error O(dt²): one IV problem above the
  MIC to T = 5 h (dose 1000, V_d 50, k_e 0.1, MIC 5, k 0.5) at 8 … 128 steps gives orders 2.000 on every halving
  against the exact integral. A curve that crosses the MIC has a kink in its integrand; its order is not measured (the
  golden rows pin every such point).
- **Checked.** Six shared misreadings each fail it alone: T>MIC's ln off by 10⁻⁴, the trough without its e^(−k_e·τ)
  factor, a superposition's first dose dropped, the PAE on log₁₀, the ODE step's growth sign, and the trapezoid read as
  the left rectangle rule (observed order 1).

## Amendment (M7 part 2, 2026-12-02): the kimiya bridges

- **The closed forms.** `closed_forms.py` adds the four bridges of `[lib.kimiya]` (their rows in `bridge_kimiya.tsv`,
  `GOLDEN`): arrhenius_growth_modifier as exp(−Ea/R·(T_ref − T)/(T·T_ref)), with kimiya 1.2.0's R = 8.314462618, the
  difference written so it cannot cancel; h_concentration_to_growth_modifier as the cardinal pH model at −log₁₀[H⁺], its
  bounds decided on the source's rounded pH (the M7 part 1 rule); temperature_adjusted_michaelis_menten as Monod on the
  scaled V_max; chemical_half_life_to_pk as k itself (ln 2 / (ln 2 / k)). kimiya 2.0.1 computes 1.2.0's formulas with
  correct rounding (probe 6), so the golden values are 1.2.0's algorithm evaluated accurately, like every other row.
- **The source form's intermediates.** arrhenius_growth_modifier is k(T) / k(T_ref) of two exponentials. Where the
  source's exponent −Ea/(R·T), rounded as it rounds it, leaves [ln 2⁻¹⁰²², ln f64::MAX], its k is subnormal, 0 or ∞
  though the modifier need not be; such a value is counted outside the domain (`SOURCE_RANGE`; 19 values), as the
  trough's cancellation is.
- **Measured:**

| Function | Values | Correctly rounded | Worst c | Bound |
|---|---|---|---|---|
| arrhenius_growth_modifier | 218 | 20 | 0.843 | 2 |
| h_concentration_to_growth_modifier | 224 | 163 | 0.769 | 2 |
| temperature_adjusted_michaelis_menten | 224 | 38 | 0.869 | 2 |
| chemical_half_life_to_pk | 213 | 190 | 0.500 | 1 |

- **Finding** (the source's behaviour, transcribed by P10): the ratio form rounds each exponent before exponentiating,
  so its error grows with Ea/(R·T) — 128 ulp at κ 172; within the bound, because κ carries the same factor, but only
  20 of 218 values are correctly rounded. Outside the normal range it gives wrong answers where the modifier is
  ordinary: at Ea = 10⁷ J/mol and T = T_ref the modifier is 0, not 1 (k(T_ref) underflows and the guard returns 0); at
  Ea = −6·10⁶ it is ∞ / ∞ = NaN; at Ea = 1.8·10⁶, T = 300 K, T_ref = 310 K, the subnormal k(T) leaves it 2.8·10⁴ ulp
  off. exp(−Ea/R·(1/T − 1/T_ref)) as one exponential avoids all three; it changes values, so it is a post-port change
  with an ADR 005 row (the roadmap's accuracy candidates).
- **Checked.** Four shared misreadings each fail it alone: GAS_CONSTANT read as 8.314, the pH as −ln[H⁺], the half-life
  as 1/k, the scaled V_max with the modifier inverted.

## Amendment (2.0.3, 2026-12-08): kimiya 2.0.2 and pramana 2.0.2

- **Source.** The primitives are re-vendored from **kimiya 2.0.2** (tag `2.0.2`, `a4e70e2`) and log1p from
  **pramana 2.0.2**, which re-vendored the same kimiya. The same 38 functions and 32 data items. kimiya's contract for
  what vendors copy is its `docs/architecture/001-vendored-mathx.md`.
- **The tables are `const` string literals**, copied byte for byte with only the name renamed, so a program stores
  each once across every vendor's copy and counts none as static data (`docs/architecture/001`). A const takes no `&`:
  pramana 2.0.1's `_pmn_log1p_td` read `&_PMN_KM_CR_LN_ACC` (6 reads), and pramana 2.0.2 reads the const itself. The
  script copies the tags' text as it is (a sibling's code is fixed at its source) and refuses to write a file with an
  `&` before a const table.
- **Signaling NaN.** kimiya's NaN branches return `x + x` (`x + y` for pow), a quiet NaN with the argument's sign and
  payload, as glibc's libm and IEEE 754-2019 §6.2; pow tests for a signaling operand before `pow(x, ±0) = 1` and
  `pow(+1, y) = 1`, which §9.2.1 gives for a quiet NaN only. The oracle's pow follows (`mpfr.py`, and `validate.py`
  independently): MPFR has no signaling NaN, so its `pow(NaN, 0) = 1` had put 1 in three `math` rows, `powf(sNaN, ±0)`
  and `powf(+1, sNaN)`; they are NaN now. No public function reaches them (each validates its exponent, and a base it
  computes is already quiet), so no public result changes beyond a NaN's quiet bit. pramana 2.0.2's log1p quiets a
  signaling NaN the same way.
- **Where both operands are NaN**, the payload `x + y` keeps is the target's rule (x86 the first operand, aarch64 the
  first signaling one), so pow of two NaNs can give different NaN bits on x86_64 and aarch64; 2.0.2 returned x on
  both. Any NaN still matches any NaN in the parity rule.
- **Verified.** A seeded probe of 12 million calls of exp, expm1, ln, log1p and pow (both argument orders; raw bit
  patterns, NaN, ±∞ and subnormals included), on 2.0.2's code and 2.0.3's, on x86_64 ELF, PE and aarch64: every call
  whose arguments are no NaN gives 2.0.2's bits exactly; every result is 2.0.2's up to a NaN's bits except 18, each a
  `pow(sNaN, ±0)` or `pow(+1, sNaN)`. Every class-C row at 0 ulp on all three.

## Amendment (2.1.0, 2026-12-24): ganita's correctly rounded functions

- **Source.** Decision 1 vendored the primitives "unless the stdlib or ganita hosts a shared correctly rounded set".
  ganita does since 1.3.0, and cyrius 6.7.24 bundles ganita 1.5.1. jivanu calls `ganita_f64_exp_cr`,
  `ganita_f64_expm1_cr`, `ganita_f64_ln_cr`, `ganita_f64_log1p_cr` and `ganita_f64_pow_cr`. Its copies are gone:
  `src/mathx.cyr`, `src/mathx_data.cyr`, `scripts/vendor_mathx.py` and their check in the gates and CI.
- **The same bits.** A seeded probe of 12,000,192 calls (raw bit patterns, exponents within 9 and within 60 of 1, and
  every pair of 12 special values; NaN, ±∞, subnormals and signaling NaNs among them) on 2.0.3's code and ganita's, on
  x86_64 ELF, PE and aarch64: every result is 2.0.3's bits, but for 17 calls on aarch64 that give another NaN. Every
  class-C row stays at 0 ulp. A result can't move with ganita unnoticed: the 10,643 class-C `math` rows are replayed on
  every target, at 0 ulp, against MPFR.
- **The Rust semantics.** `max`, `min`, `clamp`, `is_nan`, `u64 as f64`, `f64 as u64` and the saturating u64 addition
  are the stdlib's `f64_max`, `f64_min`, `f64_clamp`, `f64_is_nan`, `f64_from_u64`, `f64_to_u64_sat` and
  `u64_add_sat` (cyrius 6.7.21), which the math check holds to Rust. `_jvn_is_finite` stays, inlined: a call of the
  stdlib's costs 1.7 ns more, and every validator makes one. `_jvn_powi`, `_jvn_sum`, the unsigned compare and the
  saturating subtraction and multiplication stay too: the stdlib has none.
- **Speed.** Every benchmark is faster than 2.0.3's, for the compiler's sake. ganita's public functions cost 11 to 26 ns
  a call more than the copies would (an added call and a NaN check on each result);
  `docs/benchmarks-rust-v-cyrius.md` has the figures.
- **kimiya's copy.** `[lib.kimiya]`'s `log10` is still kimiya's own (kimiya 2.1.0).
- **Static data.** ganita's tables are initialised arrays, which a program holds once however many libraries call
  them. `docs/architecture/001` has the sizes.

## Consequences

- **Positive** — results are the best binary64 can hold and identical on every target; the references show the
  algorithms are right, not only reproduced.
- **Negative** — correctly rounded primitives cost more than the stdlib's plain ones (measured, not gated). Until 2.1.0
  jivanu also carried a private copy of them, the sixth across the ports.
- **Neutral** — M0 probe 2 measures how often accurate primitives change a seeded stream.

## Alternatives considered

- **Stdlib polyfills (≤ 1 ulp)**: not correctly rounded, target-dependent for exp/ln, and no public expm1/log1p.
- **glibc's bits**: target-dependent and knowingly wrong in the last place; also requires running the spec.
- **Golden rows only, no independent references** (rasayan): a misreading shared by the Python model and the port
  would pass.
