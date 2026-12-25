# Benchmarks: Rust 1.1.0 against the Cyrius port

Speed is measured, not gated (CLAUDE.md). Each module's benchmarks join this record at its milestone, and every Rust
benchmark (27, `rust-old/benches/benchmarks.rs`) gets its Cyrius twin with the same inputs.

- **Rust:** criterion on the frozen crate, commit `73b00c5` (1.1.0's code), the latest of three runs, 2026-11-19T21:53Z
  (`rust-old/bench-history.csv`, `rust-old/benchmarks.md`).
- **Cyrius:** `cyrius bench` (`tests/jivanu.bcyr`) on cyrius 6.7.18, x86_64 ELF (2.1.0's section: 6.7.24). Each operation runs in a batch of 10⁶
  inside a plain loop whose result is added into a kept sum, so every Cyrius number includes the loop and a call that
  criterion's inlined, black-boxed loop doesn't have (the `noop` row, 3 ns).
- **Machine:** AMD Ryzen 7 5800H, Linux 7.3, both columns.

## Summary (2.0.0)

All 27 of Rust's benchmarks have their twins. Cyrius / Rust: median **5.7×**, geometric mean 5.3×, from 1.9×
(biofilm_kill_curve) to 14.0× (fva_core_17rxn). Speed is measured, not gated (CLAUDE.md); where the time goes:

- **Correctly rounded transcendentals** (ADR 006). Net of the loop, `exp` costs 43 ns and `ln` 54 ns (M7 part 1),
  where Rust's glibc calls take a few: the rows built on them sit at 5.7–10× (exponential_growth, iv_bolus, oral, Tmax,
  hill_equation, the Gillespie runs, iv_time_kill_100, multi_dose). It is the price of the same bits on every target.
- **The dense simplex.** FBA and FVA (13.7×, 14.0×) are lp.rs's tableau loops, transcribed pivot for pivot (P10); the
  pivot's loops were rewritten bit-identically at M3 part 2b (98 → 71 µs).
- **Arithmetic-only functions** (monod_kinetics, michaelis_menten, fic_index, net_production: 3.1–4.1×): the
  validations, the value-form `Result` and a call, which criterion's inlined loop doesn't have (the `noop` row is 3 ns
  of every Cyrius number). The validators are branch-free so they inline (M2 part 1a).
- **Sequence work** (genetics, 2.3–4.6×): byte loops on a generated base-index table (M4).

Candidates (the [roadmap](development/roadmap.md)): hisab's system integrators, when there are some; a sparse, revised
simplex for genome-scale FBA in 2.5.0.

## 2.1.0 (2026-12-24): cyrius 6.7.24

2.0.3 built by cyrius 6.7.18 against 2.1.0 built by 6.7.24, the same `tests/jivanu.bcyr`. Every row is faster, by 9 to
39 %, median 29 %. Most of it is the compiler's: a call saves only the registers it uses, and a loop's compare is one
instruction and a jump, so an empty loop around a call went from 5.0 to 2.7 ns.

The correctly rounded functions are ganita's now, and they are not where the gain is from. Alone, on 1,024 arguments in
(0, 8], best of 12,000 passes, ns a call:

| Function | 2.0.3's copy, cyrius 6.7.18 | the same copy, 6.7.24 | ganita's, 6.7.24 |
|---|---|---|---|
| `exp` | 73 | 33 | 57 |
| `expm1` | 87 | 40 | 65 |
| `ln` | 101 | 48 | 69 |
| `ln_1p` | 152 | 74 | 100 |
| `x^2.5` | 219 | 125 | 136 |

The kernels are the same. ganita's public functions add a call and a look at every result for a signaling NaN, 11 to
26 ns here, so the rows that call them gain less than a copy of jivanu's own would have given. A shared module is worth
that, and the place to win it back is ganita.

The method:
- The host was shared with other projects' gates (load 30–50), so the batches are short, 1/1000 of the usual, and each
  figure is the best of 960: 16 runs of each build, alternating, in both orders, on one core.
- The load also makes both columns slower than the record's below, which ran on a quieter machine. Only the change is
  to be read, not a ratio to Rust.

| Benchmark | 2.0.3 | 2.1.0 | Change |
|---|---|---|---|
| growth/monod_kinetics | 31 ns | 21 ns | −32 % |
| growth/exponential_growth | 91 ns | 73 ns | −20 % |
| growth/competition_step (RK4) | 490 ns | 368 ns | −25 % |
| growth/competition_step (Euler) | 131 ns | 89 ns | −32 % |
| growth/n_strain_step_5 (RK4) | 2.00 µs | 1.47 µs | −26 % |
| growth/n_strain_step_5 (Euler) | 526 ns | 477 ns | −9 % |
| growth/gillespie_birth_death_100 | 12.3 µs | 8.47 µs | −31 % |
| metabolism/michaelis_menten | 31 ns | 21 ns | −32 % |
| metabolism/hill_equation | 266 ns | 174 ns | −35 % |
| metabolism/net_production | 117 ns | 90 ns | −23 % |
| metabolism/fba_core_17rxn | 115 µs | 91 µs | −21 % |
| metabolism/fva_core_17rxn | 4.85 ms | 3.26 ms | −33 % |
| genetics/gc_content_32bp | 146 ns | 94 ns | −36 % |
| genetics/translate_codon_to_aa | 17 ns | 12 ns | −29 % |
| genetics/reverse_complement_32bp | 291 ns | 210 ns | −28 % |
| genetics/translate_orf_324bp | 1.81 µs | 1.18 µs | −35 % |
| epidemiology/sir_step (RK4) | 503 ns | 381 ns | −24 % |
| epidemiology/sir_step (Euler) | 90 ns | 57 ns | −37 % |
| epidemiology/sirs_step (RK4) | 600 ns | 490 ns | −18 % |
| epidemiology/sirs_step (Euler) | 111 ns | 77 ns | −31 % |
| epidemiology/sir_trajectory_1000 (RK4) | 381 µs | 297 µs | −22 % |
| epidemiology/sir_trajectory_1000 (Euler) | 68.8 µs | 45.4 µs | −34 % |
| pharmacokinetics/iv_bolus | 105 ns | 81 ns | −23 % |
| pharmacokinetics/oral_concentration | 236 ns | 168 ns | −29 % |
| pharmacokinetics/oral_tmax | 131 ns | 92 ns | −30 % |
| resistance/fic_index | 37 ns | 24 ns | −35 % |
| resistance/kill_curve | 106 ns | 84 ns | −21 % |
| stochastic/gillespie_ssa_100 | 19.8 µs | 14.4 µs | −27 % |
| stochastic/tau_leaping_1e6_pop | 8.7 µs | 6.52 µs | −25 % |
| bridge/biofilm_kill_curve | 39 ns | 26 ns | −33 % |
| bridge/iv_time_kill_100 | 40.7 µs | 29.3 µs | −28 % |
| bridge/multi_dose_concentration_30 | 585 ns | 425 ns | −27 % |
| rng/poisson_lambda_100 (port) | 449 ns | 331 ns | −26 % |
| epidemiology/seir_step (RK4, port) | 650 ns | 485 ns | −25 % |
| epidemiology/seir_step (Euler, port) | 116 ns | 72 ns | −38 % |
| epidemiology/seir_trajectory_1000 (Euler, port) | 93.2 µs | 56.4 µs | −39 % |
| metabolism/from_reactions_600 (port) | 1.17 ms | 819 µs | −30 % |
| resistance/checkerboard_8x8 (port) | 918 ns | 616 ns | −33 % |

## 2.0.1 (2026-12-03): the audit's bit-identical speed-ups

The P(-1) audit's part 4 ([`audit-2.0.1.md`](development/audit-2.0.1.md)). Every golden row replays unchanged (both
parity summaries are `tests/parity.expected`'s on every target). The method:
- 2.0.0's code (`HEAD` at the time) and 2.0.1's ran the same `tests/jivanu.bcyr`, six runs each, three of them
  interleaved with the other build;
- the host was shared with other projects' gates (load 3–7), so each row's figure is its best of six;
- the rows no change touches stay within ±2 %, and one at +4.8 % is 1 ns of quantization on 21 ns.

| Finding | Benchmark | 2.0.0 | 2.0.1 | Change | Cyrius / Rust |
|---|---|---|---|---|---|
| M1 | metabolism/from_reactions_600 (port) | 3.473 ms | 583 µs | −83 % (6.0×) | — |
| M3 | genetics/translate_orf_324bp | 1.78 µs | 1.12 µs | −37 % | 4.9× → 3.1× |
| E2 | epidemiology/sir_trajectory_1000 (Euler) | 52.6 µs | 37.8 µs | −28 % | — (Rust timed RK4) |
| E2 | epidemiology/seir_trajectory_1000 (Euler, port) | 66.3 µs | 51.5 µs | −22 % | — |
| S3 | epidemiology/seir_step (RK4, port) | 467 ns | 369 ns | −21 % | — |
| S3 | epidemiology/sirs_step (RK4) | 408 ns | 348 ns | −15 % | 3.9× → 3.3× |
| F1 | rng/poisson_lambda_100 (port) | 300 ns | 273 ns | −9 % | — |
| E5 | resistance/checkerboard_8x8 (port) | 505 ns | 460 ns | −9 % | — |
| S3 | stochastic/gillespie_ssa_100 | 12.84 µs | 12.06 µs | −6 % | 5.1× → 4.8× |
| S3 | stochastic/tau_leaping_1e6_pop | 5.58 µs | 5.33 µs | −5 % | 6.8× → 6.5× |
| G7 | growth/n_strain_step_5 (RK4) | 1.17 µs | 1.12 µs | −4 % | 6.0× → 5.7× |

The changes:
- **M1.** `from_reactions` finds metabolites through a hash table (FNV-1a, no seed, probed and never iterated), not a
  scan of the names found so far: O(entries) where it was O(entries × metabolites).
- **M3.** `translate_orf` decodes each codon once, storing as it goes.
- **E2.** The Euler trajectories check β, γ (σ) and dt once and the state at each step. Rust's `sir_step` re-checks
  all six arguments every step; the results and errors are the same.
- **S3.** The trajectory rows and the RK4 steps' state copies move words (`_jvn_copy_words`), not bytes: the stdlib
  `memcpy` is a byte loop (lib/string.cyr).
- **F1.** `ln k!` takes 0.5·ln(2π) from `src/constants.cyr` (generated, validated) instead of a correctly rounded `ln`
  per call.
- **E5.** The checkerboard divides by `mic_a` once a row.
- **G7.** The n-strain derivative takes α's row address once a row.

Not taken:
- **G7's other half**, zeroing only the RK4 scratch's compensation table: about 15 stores in a 280 ns step, against
  the guarantee that a right-hand side writing fewer than n values reads zeros, not stale scratch.
- **Moving the Euler step's arithmetic into a helper for `jvn_sir_step` and `jvn_seir_step` too:** the extra call
  cost a single step 8 % (51 → 55 ns), and `#inline` didn't recover it. The trajectories call the helper; the steps
  keep their own copy, operation for operation the same, and the golden rows pin both.

Six port-only rows join `tests/jivanu.bcyr`, marked "(port)", for code Rust never timed: the Poisson sampler, SEIR's
RK4 and Euler steps and trajectory, `from_reactions` at 600 reactions, and an 8 × 8 checkerboard.

## All 27

2.0.0's figures; the rows 2.0.1 changed are in the section above.

| Benchmark | Rust 1.1.0 | Cyrius | Cyrius / Rust | Since |
|---|---|---|---|---|
| growth/monod_kinetics | 4.16 ns | 16 ns | 3.8× | M2 part 1a |
| growth/exponential_growth | 7.11 ns | 63 ns | 8.9× | M2 part 1a |
| growth/competition_step (RK4) | 132.5 ns | 273 ns | 2.1× | M2 part 1b |
| growth/n_strain_step_5 (RK4) | 195.5 ns | 1.16 µs | 5.9× | M2 part 1b |
| growth/gillespie_birth_death_100 | 813 ns | 7.7 µs | 9.5× | M2 part 1b |
| metabolism/michaelis_menten | 4.13 ns | 16 ns | 3.9× | M3 part 2a |
| metabolism/hill_equation | 18.57 ns | 170 ns | 9.2× | M3 part 2a |
| metabolism/net_production | 19.34 ns | 59 ns | 3.1× | M3 part 2a |
| metabolism/fba_core_17rxn | 5.15 µs | 70.7 µs | 13.7× | M3 part 2b |
| metabolism/fva_core_17rxn | 195.2 µs | 2.73 ms | 14.0× | M3 part 2b |
| genetics/gc_content_32bp | 34.04 ns | 78 ns | 2.3× | M4 |
| genetics/translate_codon_to_aa | 3.81 ns | 11 ns | 2.9× | M4 |
| genetics/reverse_complement_32bp | 62.78 ns | 155 ns | 2.5× | M4 |
| genetics/translate_orf_324bp | 364.6 ns | 1.69 µs | 4.6× | M4 |
| epidemiology/sir_step (RK4) | 95.20 ns | 300 ns | 3.2× | M5 part 1 |
| epidemiology/sirs_step (RK4) | 104.49 ns | 457 ns | 4.4× | M5 part 1 |
| epidemiology/sir_trajectory_1000 (RK4) | 52.35 µs | 233 µs | 4.5× | M5 part 1 |
| pharmacokinetics/iv_bolus | 9.55 ns | 68 ns | 7.1× | M5 part 2 |
| pharmacokinetics/oral_concentration | 18.83 ns | 138 ns | 7.3× | M5 part 2 |
| pharmacokinetics/oral_tmax | 8.49 ns | 76 ns | 9.0× | M5 part 2 |
| resistance/fic_index | 5.15 ns | 21 ns | 4.1× | M5 part 3 |
| resistance/kill_curve | 13.12 ns | 78 ns | 5.9× | M5 part 3 |
| stochastic/gillespie_ssa_100 | 2.51 µs | 14.3 µs | 5.7× | M6 part 1 |
| stochastic/tau_leaping_1e6_pop | 817.73 ns | 6.07 µs | 7.4× | M6 part 1 |
| bridge/biofilm_kill_curve | 11.39 ns | 22 ns | 1.9× | M7 part 1 |
| bridge/iv_time_kill_100 | 2.65 µs | 26.6 µs | 10.0× | M7 part 1 |
| bridge/multi_dose_concentration_30 | 47.51 ns | 407 ns | 8.6× | M7 part 1 |

Rust's record ran `cargo bench --all-features` (`rust-old/scripts/bench-history.sh`), so its competition_step and
n_strain_step_5 are the `hisab` build's RK4: the rows above compare the Cyrius `_rk4` twins. The Euler functions (Rust's
default build, not in its record) measure 80 ns and 436 ns. All 27 are now ported.

## M2 part 1a (2026-12-02): growth's closed forms

- **The validators, inlined.** The first run measured monod_kinetics at 40 ns and exponential_growth at 95 ns: each
  argument went through three calls (`_jvn_validate_positive` → `_jvn_validate_finite` → `_jvn_is_finite`). `#inline`
  on `_jvn_is_finite` alone gave 30 ns / 79 ns; the validators themselves were refused by the inliner (a branch, a
  `var`, past 32 tokens). Written branch-free — `(1 − (finite & x > 0)) · JVN_ERR_COMPUTATION_ERROR`, the same codes
  for every input (error.tsv's 62 rows and every growth row unchanged) — they inline too: **17 ns / 67 ns**, three runs
  each within 1 ns.
- **What remains.** monod_kinetics is three validations, a multiply, an add, a divide and the value-form Result: the
  3 ns loop and call, then about 14 ns of work Rust's inlined code does in 4. exponential_growth's extra 50 ns is the
  correctly rounded `exp` (`_jvn_km_cr_exp`, ADR 006), which Rust's glibc `exp` (not correctly rounded, ≤ 1 ulp)
  does in a few ns: the cost of the accuracy reference, kept.

## M2 part 1b (2026-12-02): competition, the n-strain step, Gillespie

Three runs each, within a few ns (the table above).
- **gillespie_birth_death_100** (71 events): the correctly rounded `ln` costs 61 ns a call (measured alone, uniform
  arguments in (0, 1)), so 4.3 µs of the 7.7 µs is the 71 waiting times' logarithms, 0.85 µs the 142 LCG draws (6 ns
  each), and the rest about 35 ns an event of arithmetic and stores. Rust's glibc `ln` takes a few ns: the accuracy
  reference's cost (ADR 006). The Cyrius run reuses one caller buffer where Rust allocates a `Vec` per call.
- **n_strain_step_5:** of the Euler step's 436 ns, the checks of its 40 inputs take 243 ns (Rust validates the same
  40) and the derivative 141 ns; the RK4 twin evaluates the derivative four times. A tighter check loop is the place
  to look if this path matters to a consumer.
- **competition_step:** the RK4 twin is 2.1× Rust's; the stage loop of `src/numerics.cyr` is the same code M1 measured
  bit-identical against hisab 1.4.0.

## M3 part 2a (2026-12-02): the kinetics and the network

Five runs each (the gates', the audit's and three alone), within 2 ns for michaelis_menten and net_production and
165–186 ns for hill_equation; the table gives the median.
- **michaelis_menten** is monod_kinetics's shape (three validations, a multiply, an add, a divide, the Result): 16 ns
  against monod's 15.
- **hill_equation:** the correctly rounded `pow` (`_jvn_km_cr_pow`, ADR 006) costs 136 ns alone at the bench's
  (2/3)^2.5; the rest is four validations, the divide, the add, the reciprocal and the Result. Rust's glibc `powf`
  (not correctly rounded) takes a few ns: the accuracy reference's cost, kept.
- **net_production** (4 metabolites × 2 reactions) writes into a reused caller buffer where Rust allocates its
  `Vec<f64>` per call. Writing the per-row `dot` out in the loop instead of calling the shared helper measured 55 ns
  against 59, three runs each: too small a win to duplicate a loop three functions share, so the helper stays.

## M3 part 2b (2026-12-02): FBA and FVA

Three runs alone (the table gives the median; 66.6–72.5 µs and 2.60–2.94 ms): the machine was busier than at part 2a
(michaelis_menten read 18–19 ns in the same runs).
- **The core FBA** is a 29-row standard form of 34 columns (12 metabolites, 17 upper-bound rows), about 50 tableau
  columns with the artificials, and 16 pivots. A probe timed one pivot on a dense 29 × 52 tableau at 6.4 µs, about
  4.2 ns an element update: the pivots are most of the time, the rest the zeroed scratch (1.6 ns a word) and the
  setup. Rust's loop (`*x -= factor * pv` over a slice) is vectorised; the Cyrius one costs a typed load, multiply,
  subtract and store per element, with the loop's locals in memory.
- **What helped:** the pivot's inner loops written with the row as a walking `*f64` and one expression per update
  (`row[j] = row[j] - factor * pr[j]`, the same operation in the same order, every lp and metabolism golden row still
  bit for bit): FBA 98 → 71 µs, FVA 4.1 → 2.7 ms. **What didn't:** a 4-way unrolled update (6.4 → 6.0 µs a pivot:
  dropped as not worth the code) and pointer-walking both operands (7.0 µs: slower).
- **FVA** is 35 solves (FBA, then a min and a max per reaction), 38 FBAs' time, as in Rust (195 / 5.15 = 38): the
  shared scratch region costs nothing measurable, and the arena holds two blocks per call where Rust allocates a
  tableau per solve.

## M4 (2026-12-02): genetics

Three runs each, within 2 ns (1.684–1.686 µs for the ORF).
- **The first port** measured gc_content_32bp at 186 ns, translate_codon_to_aa 26 ns, reverse_complement_32bp 405 ns
  and translate_orf_324bp 5.5 µs: each base went through two calls the compiler cannot inline (`_jvn_upper` and a
  four-way base test, branches both), about 5 ns each, six per codon.
- **A generated base table:** `_JVN_BASE_INDEX` (256 cells: T, C, A, G and their lower case to the codon table's
  index, every other byte 255; generated from the codon arms' bases and Rust's ASCII case folding, checked by
  validate.py and compiled by probe_tables.py) makes a base one load: GC is the odd indices, the complement is
  `index ^ 2`, a codon three loads and the table cell. `_jvn_upper`, branch-free, inlines for the protein path.
  Every genetics and genetics_tables row unchanged; **gc_content 186 → 78 ns, translate_codon 26 → 11 ns,
  reverse_complement 405 → 155 ns, translate_orf 5.5 → 1.69 µs**.
- **What remains** is the loop itself (a load, a table load, a compare and an add per base, the loop's locals in
  memory) and the Result; Rust's is vectorised or unrolled. reverse_complement and translate_orf write into reused
  caller buffers where Rust allocates a `String` per call; translate_orf reads its codons twice (count, then write).

## M5 part 1 (2026-12-02): epidemiology

Three runs alone (the table's median; within 20 ns, 8 µs for the trajectory). Rust's record is the `hisab` build, so
the rows compare the `_rk4` twins; the Euler builds (Rust's default) measure **sir_step 55 ns, sirs_step 67 ns,
sir_trajectory_1000 57 µs**.
- **The RK4 steps** cost what growth's competition step did (part 1b): four calls through `callptr` to a right-hand
  side whose every operation is a typed local in memory, then hisab's Neumaier-compensated update. SIRS's right-hand
  side has twice SIR's operations, hence 457 ns against 300.
- **The trajectory** runs 233 ns a step against the single step's 300: the work buffer is zeroed and the context set
  once per run, not per step. Its 1,001 states go into one reused caller buffer where Rust allocates a Vec per call.

## M5 part 2 (2026-12-02): pharmacokinetics

Four runs (three alone and the gates' run; the table's median, each within 3 ns).
- **The correctly rounded primitives are the cost** (ADR 006), as for growth's exponential_growth (part 1a): at the
  benches' inputs iv_bolus is four validations and one `exp` (68 ns against exponential_growth's 63);
  oral_concentration takes the `x ≥ 1` branch (x = 2.7), so two `exp`s (138 ns); oral_tmax's ratio is 7, so the
  `ln(k_a/k_e)` branch, one `ln` (76 ns; ln alone measured 61 ns at M2 part 1b). Rust's glibc `exp` and `ln` (not
  correctly rounded) take a few ns each: the accuracy reference's cost, kept.
- **What remains** is the validations and the value-form Result, about 10–15 ns a call, as for the other closed
  forms.

## M5 part 3 (2026-12-02): resistance

Three runs alone, the table's median (fic_index 21 ns each; kill_curve 77, 78, 79 ns); the gates' three runs measured
19–20 ns and 69–74 ns.
- **fic_index** is four validations, two divisions, an add and the Result: 3 ns of loop and call, about 18 ns of
  work Rust's inlined code does in 5, as for monod_kinetics (M2 part 1a).
- **kill_curve** above the MIC is three validations, a compare, a divide, a subtract and the correctly rounded `exp`
  (ADR 006) of −1: 78 ns against iv_bolus's 68 (one `exp` too). Rust's glibc `exp` takes a few ns: the accuracy
  reference's cost, kept.

## M6 part 1 (2026-12-02): stochastic

Three runs alone, the table's median (SSA 14.0, 14.3, 14.4 µs; tau-leaping 5.97, 6.07, 6.12 µs), on a loaded host:
growth's gillespie_birth_death_100 measured 8.3–8.9 µs in the same runs against its recorded 7.7 µs.
- **gillespie_ssa_100** is the same 70 events as growth's Gillespie (the same rates, seed and stream), about 200 ns an
  event: the correctly rounded `ln` (61 ns), the propensity callback through `callptr` with its count and validation
  (31 ns), the saturating apply (28 ns), the row copy (26 ns), the two uniforms (17 ns). Rust's closure allocates a
  Vec per event and its ratio to growth's Gillespie is about the same (2.51 µs against 813 ns; here 14.3 against 8.5).
- **tau_leaping_1e6_pop** is 11 leaps of two PTRS draws at λ ≈ 6·10⁴, each draw several correctly rounded `ln`s and a
  `sqrt` (the sampler's setup is per draw, as rng.rs's): the accuracy reference's cost (ADR 006), kept.
- An earlier run on a busier host measured 25.8 µs and 10.4 µs (growth's Gillespie 8.7 µs): the record is the quieter
  runs'.

## M7 part 1 (2026-12-02): the bridges

- **biofilm_kill_curve** at a mature biofilm's effective MIC of 100 is below it: the multiplier lookup, a multiply and
  kill_curve's three validations, no `exp` — 22 ns against Rust's 11.4.
- **iv_time_kill_100** is 101 points, each an IV concentration (its four validations and an `exp`), a kill curve (an
  `exp` while C > MIC, the first 28 points), an `ln` and an `exp` for the survival: 331 correctly rounded primitives.
  Measured alone, net of the loop, `exp` costs 43 ns and `ln` 54 ns, so about 15 µs of the 26.6 µs is the primitives
  (ADR 006) and the rest the validated calls Rust makes too; its glibc `exp` and `ln` take a few ns. The points go into
  one reused caller buffer, where Rust allocates a Vec per call.
- **multi_dose_concentration_30** gives 5 of its 30 doses by t = 36 h: five `exp`s, 407 ns.

