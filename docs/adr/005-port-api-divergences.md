# ADR 005: API divergences of the Cyrius port

## Status

Accepted (2026-12-02, with ADR 004). **Append-only**: each milestone adds the rows it finds; a row is never
renumbered or removed.

## Context

The Cyrius port reproduces jivanu 1.1.0's functionality (ADR 004, P1–P2), but some of its API cannot or should not
keep Rust's shape: Cyrius has no `String`-carrying error enum, no generics over closures, one global namespace, no
`cfg` features, a bump allocator without free, and no unsigned 64-bit operators. Where the spec is wrong, the port
does it right rather than copying the defect. Each difference needs one place that says what changed, why, and how
the golden rows compare it, so consumers (bhava, kiran) can migrate and reviewers can tell a divergence from a bug.

## Decision

Every observable difference between jivanu 1.1.0 and the Cyrius 2.0 is a row here; the migration guide
(`docs/guides/migration-2.0.md`, M8) is written from these rows.

| # | Rust 1.1.0 | Cyrius 2.0 | Golden comparison | Since |
|---|---|---|---|---|
| 1 | `JivanuError` (`InvalidConcentration`, `InvalidRate`, `SimulationFailed`, `ComputationError`, each with a `String`) and thiserror's Display text | `enum JvnError` codes in a value-form `Result`, append-only, `JVN_ERR_` + snake(variant) as kimiya's: `JVN_ERR_NONE` = 0, `JVN_ERR_INVALID_CONCENTRATION` = 1, `JVN_ERR_INVALID_RATE` = 2, `JVN_ERR_SIMULATION_FAILED` = 3, `JVN_ERR_COMPUTATION_ERROR` = 4, then the port's own `JVN_ERR_BUFFER_TOO_SMALL` = 5, `JVN_ERR_OUT_OF_MEMORY` = 6, `JVN_ERR_DESERIALIZE` = 7 (all in `src/error.cyr` since M1 part 1); `jvn_error_name` / `jvn_error_message` | the code, class A; message text not compared | plan §3.3 |
| 2 | the `hisab` feature switches 8 functions (`competition_step`, `n_strain_competition_step`, `sir_step`, `seir_step`, `sirs_step`, `sir_trajectory`, `seir_trajectory`, `two_compartment_step`) from Euler to RK4 | the `jvn_` names stay Euler; `jvn_*_rk4` twins are hisab 1.4.0's RK4, in every bundle (P6) | each twin against its own rows | P6 |
| 3 | closures: `impl Fn(&[u64]) -> Vec<f64>` (propensities), `impl Fn(f64) -> Result<f64>` (`concentration_at`) | a function pointer plus a context pointer, called through `callptr`; propensities are written into a caller buffer of one f64 per reaction | the call sequence and every output, per class | P12 |
| 4 | `Vec<…>` and `String` results (trajectories, time-kill points, Gillespie events, FVA ranges, `net_production`, `translate_orf`, `reverse_complement`, the network's metabolite names) | caller buffers with the count in `Ok(count)` and `JVN_ERR_BUFFER_TOO_SMALL`, or arena handles; trajectories as flat rows; strings as (ptr, len) bytes | element-wise, per class | P12 |
| 5 | `Option<f64>` (`regrowth_time`) | a presence flag and an out-pointer | presence class A, value per class | plan §3.3 |
| 6 | `#[non_exhaustive]` enums (14) | integer enums with explicit `JVN_*` values, append-only; JSON keeps serde's variant names | class A | P8 |
| 7 | seeded Poisson streams drawn with glibc's `ln` / `sqrt` | streams drawn with correctly rounded primitives; a PTRS accept/reject decision could differ where glibc misrounds. **Measured at M0 probe 2** (2026-12-02, glibc 2.44): Knuth's e^−λ has glibc's bits at λ = 1e-9, 1 and just below 30, so no Knuth decision can differ; over 5·10⁷ PTRS draws at λ = 30, 100, 10⁴, 10⁶, 10⁹, 1,923 of 14.8 M final log tests have a value an ulp from glibc's and **none changes its outcome**. No stream divergence observed; one found later is listed here | class A against the accurate model | P11 |
| 8 | the deprecated no-op features `logging` and `pramana` | not carried | — | P1 |
| 9 | `trajectory_capacity`'s `isize::MAX / 64` step limit is the only allocation guard; Rust aborts on an allocation failure below it | the same limit and error (`JVN_ERR_COMPUTATION_ERROR`); an allocation that fails below it returns `JVN_ERR_OUT_OF_MEMORY` instead of aborting | the limit's code class A | plan §2.12 |
| 10 | `features = ["kimiya"]` (and `full`) turn on the four kimiya bridges | the bridges are in the `[lib.kimiya]` bundle; its dependency resolves with `cyrius deps --features chemistry` (a feature named like its dependency never activates it at 6.7.18: upstream draft) | — (build interface) | M0 step 3 |
| 11 | `JivanuError`'s serde form, `{"<Variant>":"<payload>"}` | `jvn_error_to_json` writes the variant's name with the code's fixed message, `{"SimulationFailed":"simulation failed"}` (row 1: no payload travels with a code); `jvn_error_from_json` reads a Rust document's variant and drops its payload, and also reads the port's own three variants (`BufferTooSmall`, `OutOfMemory`, `Deserialize`), which serde_json refuses, so every code round-trips | `json.tsv`: the writer rows' message is error.rs's Display prefix, class A; a reader row naming a port-own variant keeps serde_json's refusal, and the harness accepts it under this row only when the port reads exactly the variant its note names | M1 part 3 |
| 12 | tuple results — `chemostat_steady_state`'s `(f64, f64)`, `multi_species_chemostat`'s `(usize, f64)` —, slice arguments (`&[f64]`), struct arguments and results (`&TwoStrainState` in, `TwoStrainState` out), the `&[Vec<f64>]` interaction matrix | a tuple fills the caller's `out: *f64` in Rust's order (`out[0]` = biomass, `out[1]` = substrate) with `Ok(0)`, or returns its integer as `Ok(index)` with the f64 in `out[0]`; a slice is a pointer and its own count (`mu_max, n_mu, k_s, n_k`), so Rust's length checks are kept; a struct is a pointer, a struct result fills the caller's `out` (which may be the input); a `Vec<Vec<f64>>` matrix is one row-major buffer with its row and column counts, so a ragged Rust matrix — which `n_strain_competition_step` always refuses — maps to a column count that differs from n (the same error); the RK4 twin of the n-strain step takes its scratch as a caller buffer of 6·n f64 with its capacity (`JVN_ERR_BUFFER_TOO_SMALL` below it), and the Gillespie events (row 4) go to a caller buffer, `out` = 0 counting them first | every element, per class; the error rows by code | M2 parts 1a–1b |
| 13 | a Rust enum holds only its variants | a `JVN_*` enum value is an integer and can hold any value: a property function (`jvn_domain_is_prokaryotic`, …) answers 0 for a value that is no variant, a name lookup returns 0, and a writer refuses it with `JVN_ERR_COMPUTATION_ERROR` before writing anything (a struct with such a field included) | the variants' rows, class A; the out-of-range answers in the unit tests | M2 parts 1–3 |
| 14 | `Reaction` (a `String` id, `Vec<(String, f64)>` stoichiometry, a `bool`) and `MetabolicNetwork` (`Vec<String>` metabolites, `Vec<Reaction>`, `Vec<Vec<f64>>` S) as owned values, `from_reactions` moving the reactions in; `net_production`'s `Vec<f64>`; `FbaResult` (`Vec<f64>` fluxes) and FVA's `Vec<(f64, f64)>`, each solve allocating its own tableau | `JvnReaction` (the id as (pointer, length) bytes, a `JvnStoich` array of (name bytes, coefficient), `reversible` 0 or 1) and `JvnMetabolicNetwork` (the metabolites as `Str` records over the reactions' own name bytes, the reactions borrowed, S one row-major buffer of `s_rows` × `s_cols` f64); `from_reactions` takes its arrays from the caller's allocator (`JVN_ERR_OUT_OF_MEMORY`) and finds each metabolite by a linear scan, `net_production` writes into a caller buffer (`JVN_ERR_BUFFER_TOO_SMALL`), as FBA's fluxes (`JvnFbaResult` points at them) and FVA's (min, max) pairs (`out[2j]`, `out[2j + 1]`) do; FBA and FVA take their scratch from the caller's allocator, FVA's 2n + 1 solves sharing one block of a solve's worst case (`_jvn_lp_region_a`, rewound before each): two allocations a call, not one per solve; a ragged S, which every Rust computation refuses, maps to a column count that differs from the reaction count (row 12: the same error), and a JSON document holding one, which serde reads, is refused by the reader (`JVN_ERR_DESERIALIZE`); a value no Rust one can hold — a name or id that is not UTF-8, a negative count or name length, a `reversible` or `feasible` other than 0 or 1 — is refused by the writers (`JVN_ERR_COMPUTATION_ERROR`, before writing anything) and by `from_reactions` | every element, per class; a ragged document's reader row keeps serde's reading, and the harness accepts it under this row only when the port reads exactly the error its note names (27 rows) | M3 parts 2a–2b |

## Consequences

- **Positive** — one list of every change for consumers and reviewers; a row is required before a golden row may
  differ from a straightforward reading of the spec.
- **Negative** — bhava and kiran must adapt to rows 1–5 when they move to 2.0.
- **Neutral** — rows are added as milestones find them (expected: per-type buffer sizes, out-pointer layouts).

## Alternatives considered

- **Keep Rust's API shape everywhere** (strings in errors, allocated results, closures): not expressible without
  per-call heap allocation that never frees, and Cyrius closures mistype captured f64s.
- **Record divergences only in the migration guide**: a guide is written once at the end; reviewers need the rule
  while porting.
