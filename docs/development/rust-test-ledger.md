# Rust-test ledger

> **Generated** by `python3 -I -B scripts/rust_test_ledger.py .`; `--check` gates it (port plan §6). Every test
> of the frozen Rust spec (`rust-old/`, jivanu 1.1.0) ports to a Cyrius test whose doc comment names it
> (`# rust <file>: <test>`), at its module's milestone. Nothing is deferred: a test not ported yet is one whose
> milestone hasn't come. The golden corpus (`tests/golden/`) checks every ported function on its grid besides.
> lib.rs's doc test and the example are ported at M8: the doc test in `tests/growth.tcyr` (`doc_example`), and
> `examples/basic.rs` as `docs/examples/basic.cyr`, its output gated against `basic.expected`.

**393 Rust tests:** 14 ported; 95 at M2, 67 at M3, 67 at M4, 95 at M5, 17 at M6, 38 at M7.

| Rust file | Tests | Ported | Due, unported | Later (milestone) |
|---|---:|---:|---:|---|
| `src/biofilm.rs` | 8 | 0 | 0 | 8 (M2) |
| `src/bridge.rs` | 37 | 0 | 0 | 37 (M7) |
| `src/epidemiology.rs` | 31 | 0 | 0 | 31 (M5) |
| `src/error.rs` | 7 | 7 | 0 | — |
| `src/genetics.rs` | 59 | 0 | 0 | 59 (M4) |
| `src/growth.rs` | 64 | 0 | 0 | 64 (M2) |
| `src/lp.rs` | 7 | 0 | 0 | 7 (M3) |
| `src/metabolism.rs` | 52 | 0 | 0 | 52 (M3) |
| `src/pharmacokinetics.rs` | 29 | 0 | 0 | 29 (M5) |
| `src/resistance.rs` | 21 | 0 | 0 | 21 (M5) |
| `src/rng.rs` | 7 | 7 | 0 | — |
| `src/stochastic.rs` | 17 | 0 | 0 | 17 (M6) |
| `src/taxonomy.rs` | 14 | 0 | 0 | 14 (M2) |
| `tests/integration.rs` | 22 | 0 | 0 | 7 (M2), 4 (M3), 4 (M4), 7 (M5) |
| `tests/validation.rs` | 18 | 0 | 0 | 2 (M2), 4 (M3), 4 (M4), 7 (M5), 1 (M7) |
| **Total** | **393** | **14** | **0** | |

## Where each is ported

| Rust test | Cyrius test |
|---|---|
| `src/error.rs` `test_all_variants_serde_roundtrip` | `tests/error.tcyr` `test_all_variants_serde_roundtrip` |
| `src/error.rs` `test_error_display` | `tests/error.tcyr` `test_error_display` |
| `src/error.rs` `test_error_serde_roundtrip` | `tests/error.tcyr` `test_error_serde_roundtrip` |
| `src/error.rs` `test_trajectory_capacity` | `tests/error.tcyr` `test_trajectory_capacity` |
| `src/error.rs` `test_validate_finite` | `tests/error.tcyr` `test_validate_finite` |
| `src/error.rs` `test_validate_non_negative` | `tests/error.tcyr` `test_validate_non_negative` |
| `src/error.rs` `test_validate_positive` | `tests/error.tcyr` `test_validate_positive` |
| `src/rng.rs` `test_ln_factorial_matches_direct_sum` | `tests/rng.tcyr` `test_ln_factorial_matches_direct_sum` |
| `src/rng.rs` `test_matches_original_inline_generator` | `tests/rng.tcyr` `test_matches_original_inline_generator` |
| `src/rng.rs` `test_poisson_large_lambda_not_capped` | `tests/rng.tcyr` `test_poisson_large_lambda_not_capped` |
| `src/rng.rs` `test_poisson_ptrs_moments` | `tests/rng.tcyr` `test_poisson_ptrs_moments` |
| `src/rng.rs` `test_poisson_small_lambda_moments` | `tests/rng.tcyr` `test_poisson_small_lambda_moments` |
| `src/rng.rs` `test_reproducible` | `tests/rng.tcyr` `test_reproducible` |
| `src/rng.rs` `test_uniform_range` | `tests/rng.tcyr` `test_uniform_range` |
