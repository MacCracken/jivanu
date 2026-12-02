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
| growth/monod_kinetics | 4.16 ns | 17 ns | 4.1× | M2 part 1a |
| growth/exponential_growth | 7.11 ns | 67 ns | 9.4× | M2 part 1a |

The other 25 join with their modules: growth's competition_step, n_strain_step_5 and gillespie_birth_death_100 at
M2 part 1b; metabolism at M3; genetics at M4; epidemiology, pharmacokinetics and resistance at M5; stochastic at M6;
bridge at M7.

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
