# Benchmarks: Rust 1.1.0 against the Cyrius port

Speed is measured, not gated (CLAUDE.md). Each module's benchmarks join this record at its milestone, and every Rust
benchmark (27, `rust-old/benches/benchmarks.rs`) gets its Cyrius twin with the same inputs.

- **Rust:** criterion on the frozen crate, commit `73b00c5` (1.1.0's code), the latest of three runs, 2026-11-19T21:53Z
  (`rust-old/bench-history.csv`, `rust-old/benchmarks.md`).
- **Cyrius:** `cyrius bench` (`tests/jivanu.bcyr`) on cyrius 6.7.18, x86_64 ELF. Each operation runs in a batch of 10⁶
  inside a plain loop whose result is added into a kept sum, so every Cyrius number includes the loop and a call that
  criterion's inlined, black-boxed loop doesn't have (the `noop` row, 3 ns).
- **Machine:** AMD Ryzen 7 5800H, Linux 7.3, both columns.

## Ported so far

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

Rust's record ran `cargo bench --all-features` (`rust-old/scripts/bench-history.sh`), so its competition_step and
n_strain_step_5 are the `hisab` build's RK4: the rows above compare the Cyrius `_rk4` twins. The Euler functions (Rust's
default build, not in its record) measure 80 ns and 436 ns. The other 19 join with their modules: FBA and FVA at M3
part 2b; genetics at M4; epidemiology, pharmacokinetics and resistance at M5; stochastic at M6; bridge at M7.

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
