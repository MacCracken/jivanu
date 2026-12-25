# Migrating from jivanu 1.1.0 (Rust) to 2.0.0 (Cyrius)

jivanu 2.0.0 is the Cyrius port of the Rust crate 1.1.0. It has the same models, the same validation rules and the
same seeded streams, and every Rust test is ported (`docs/development/rust-test-ledger.md`: 393 of 393, with the doc
test and the example). This guide maps the Rust API onto the Cyrius one. [ADR 005](../adr/005-port-api-divergences.md)
lists every deliberate difference, row by row; the rows are cited below. The Rust crate stays on crates.io at 1.1.0 for
Rust consumers (kiran, and the Rust bhava; bhava's Cyrius port uses this library); it gets no further releases.

## Getting the library

Declare jivanu in your `cyrius.cyml`, naming the bundle of the profile you need. `cyrius deps` vendors it into `lib/`
with the stdlib modules it needs (its sidecar, `dist/jivanu.deps`, lists them), and `cyrius build` prepends it to your
program: no `include` is needed.

```toml
[deps.jivanu]
git = "https://github.com/MacCracken/jivanu.git"
tag = "2.1.0"
modules = ["dist/jivanu.cyr"]
```

| Profile | Bundle | Holds | Rust 1.1.0 | You also declare |
|---|---|---|---|---|
| `[lib]` | `dist/jivanu.cyr` | every module, both integrators | the default features, and `hisab` | — |
| `[lib.kimiya]` | `dist/jivanu-kimiya.cyr` | `[lib]` and the four kimiya bridges | `kimiya`, `full` | `[deps.kimiya]`, tag `2.1.0` (`modules = ["dist/kimiya.cyr"]`) |

```cyrius
fn main(): i64 {
    alloc_init();
    var t, v = jvn_monod_kinetics(1.0, 0.5, 1.0);     # Ok(0.25): μ_max / 2 at S = K_s
    if (is_ok(t) == 1) {
        var mu: f64 = v;
    }
    return 0;
}
```

[`docs/examples/basic.cyr`](../examples/basic.cyr) is Rust's `examples/basic.rs` in Cyrius, and prints its output.

jivanu's correctly rounded functions are ganita's, which the stdlib brings. Their tables are static data, held once in a
program: 65,023 bytes in all for one on `[lib]` alone, 97,095 with kimiya
([`docs/architecture/001`](../architecture/001-the-static-data-advisory-and-kimiya.md)). Neither reaches the compiler's
`warning: large static data` advisory (128 KiB), but a program that adds its own large arrays may: it is advice on
layout, not a defect, and `CYRIUS_DCE=1` drops the tables the program never reads.

## Names (P8, ADR 004)

| Rust | Cyrius |
|---|---|
| a module function, `growth::monod_kinetics(s, mu_max, k_s)` | `jvn_monod_kinetics(s, mu_max, k_s)` |
| a type, `SirState` | `JvnSirState`, the same fields in the same order |
| a method, `profile.beta_lactam_susceptible()` | `jvn_microbial_profile_beta_lactam_susceptible(&profile)` |
| an enum variant, `GrowthPhase::Lag` | `JVN_GROWTH_PHASE_LAG` (explicit, append-only values) |
| an enum's name, `format!("{:?}", phase)` | `jvn_growth_phase_name(phase)`, a C string |

The names are global in Cyrius, so every public one carries `jvn_` / `Jvn` / `JVN_`; private helpers are `_jvn_*`.
jivanu 1.1.0 has no public constants and no `Default` impls. A Rust name the rules don't cover is mapped in
`scripts/surface_parity.py`, which checks every public item has its Cyrius name.

## Results and errors (rows 1, 9, 11)

- **`Result<T, JivanuError>`** is a value-form `Result` whose `Err` carries a `JVN_ERR_*` code:

  ```cyrius
  var t, v = jvn_herd_immunity_threshold(r0);
  if (is_err_result(t) == 1) {
      # v is the code; jvn_error_name(v) is Rust's variant name ("ComputationError"), jvn_error_message(v) its text
  }
  ```

  Rust's four variants keep their meaning: `JVN_ERR_INVALID_CONCENTRATION` = 1, `JVN_ERR_INVALID_RATE` = 2,
  `JVN_ERR_SIMULATION_FAILED` = 3, `JVN_ERR_COMPUTATION_ERROR` = 4. The `String` each carried (`dose must be positive,
  got -1`) is not carried: the code is the contract. 2.0.0 adds `JVN_ERR_BUFFER_TOO_SMALL` = 5,
  `JVN_ERR_OUT_OF_MEMORY` = 6 and `JVN_ERR_DESERIALIZE` = 7. The codes are append-only.
- **No aborts.** Where Rust's allocator would abort the process, 2.0.0 returns `JVN_ERR_OUT_OF_MEMORY`. The step limit
  Rust checks before a trajectory (`isize::MAX / 64` points) is the same, with the same error.
- **A function that cannot fail** returns its value directly (`jvn_biofilm_stage_growth_modifier(stage): f64`,
  `jvn_domain_is_prokaryotic(d)`: 1 or 0).

## Arguments and results (rows 4, 5, 12, 15, 16, 18)

- **A struct** is passed by pointer, and a struct result fills the caller's record, which may be the input:
  `let st = sir_step(s, i, r, beta, gamma, dt)?` becomes `jvn_sir_step(s, i, r, beta, gamma, dt, &st)`, and
  `state = two_compartment_step(&state, &params, dt)?` becomes `jvn_two_compartment_step(&state, &params, dt,
  &state)`.
- **A tuple** fills the caller's `out` in Rust's order: `chemostat_steady_state(…)` gives `out[0]` the biomass and
  `out[1]` the substrate, with `Ok(0)`; `hardy_weinberg(p)` fills `out[0..3]`. A tuple holding an integer returns it
  in `Ok` with the f64 in `out[0]` (`jvn_fic_interaction` returns the `JVN_DRUG_INTERACTION_*` class).
- **`Option<f64>`** (`regrowth_time`) is `Ok(1)` with the value in `out[0]`, or `Ok(0)` for `None` with `out` untouched.
- **A slice** is a pointer and its own count (`jvn_auc_trapezoidal(times, n_t, concs, n_c)`), so Rust's length checks
  stay. A `Vec<Vec<f64>>` matrix is one row-major buffer with its row and column counts.
- **A `Vec` result** goes into a caller buffer: you pass the buffer and its capacity, and get `Ok(count)`, or
  `Err(JVN_ERR_BUFFER_TOO_SMALL)`. A trajectory of n steps needs n + 1 states (`jvn_sir_trajectory(…, steps, out,
  cap)`); `jvn_translate_orf` and the Gillespie events count first when `out` is 0. The buffer check comes after Rust's
  own refusals, so a bad argument still reports Rust's error.
- **Strings** are bytes: a DNA sequence is a pointer and a byte length (`jvn_gc_content(dna, n)`); a `String` result
  fills your buffer (`jvn_reverse_complement(dna, n, out, cap)`; `out` must not overlap the input; with `out` = 0
  it only checks and counts, since 2.0.1). A `char` is its Unicode scalar value. The character Rust's "invalid DNA
  character" message names is `jvn_dna_invalid_char(dna, n)`.
- **`u64` counts** (populations, mutations, `n_doses`) are words read unsigned: a value of 2⁶³ or more is not negative.

## Integrators (row 2, P6)

Rust's `hisab` feature switched eight functions from forward Euler to RK4. 2.0.0 has both in every bundle: the `jvn_`
name is Rust's default build (Euler), and `jvn_*_rk4` is the `hisab` build (hisab 1.4.0's RK4, transcribed) —
`jvn_competition_step_rk4`, `jvn_n_strain_competition_step_rk4` (its scratch a caller buffer of 6·n f64),
`jvn_sir_step_rk4`, `jvn_seir_step_rk4`, `jvn_sirs_step_rk4`, `jvn_sir_trajectory_rk4`, `jvn_seir_trajectory_rk4`,
`jvn_two_compartment_step_rk4`. Each takes the same steps as its Rust build.

## Callbacks and stochastic simulation (rows 3, 17)

A Rust closure is a function pointer and a context. `gillespie_ssa` and `tau_leaping`'s propensity closure
`|state: &[u64]| -> Vec<f64>` becomes

```cyrius
# Writes at most n_reactions propensities into props and returns how many it wrote (Rust's length check stays).
fn my_propensity(ctx, state, n_species, props: *f64, n_reactions): i64 { … }
```

passed as `&my_propensity` with your `ctx`. The reactions are a `JvnStochasticReaction` array; the trajectory fills
your buffer as rows of 1 + n_species words (the time, then the populations), and the scratch is your `work` buffer
(n_reactions + n_species words; tau-leaping 2·n_reactions + n_species). A run never takes more events or leaps than the
buffer holds rows: where Rust's `Vec` grew until memory ran out when the clock stopped advancing, 2.0.0 returns
`JVN_ERR_BUFFER_TOO_SMALL`.

## Metabolic networks (row 14)

`Reaction` is `JvnReaction` (the id as bytes, a `JvnStoich` array, `reversible` 0 or 1) and `MetabolicNetwork` is
`JvnMetabolicNetwork`, built by `jvn_metabolic_network_from_reactions(reactions, n, &net)`; the network borrows your
reactions. FBA's fluxes and FVA's (min, max) pairs go into your buffers, and both take their scratch from an allocator
(`jvn_flux_balance_analysis_a(a, …)`; FVA's 2n + 1 solves share one block). The simplex is lp.rs's, transcribed pivot
for pivot, so a problem reaches the same vertex.

## Enums (rows 6, 13)

An enum is an integer with explicit, append-only `JVN_*` values; the JSON keeps serde's variant names. A Cyrius integer
can hold a value that is no variant: a property function answers 0 (or NaN for an f64, −1 for a class), a name lookup
returns 0, and a writer refuses it with `JVN_ERR_COMPUTATION_ERROR` before writing anything.

## Randomness (row 7, P11)

The LCG and the Poisson samplers (Knuth's below λ = 30, PTRS above) are rng.rs's, so a seed gives the same stream as in
1.1.0, on every target. The samplers now use correctly rounded `ln`; over 5·10⁷ PTRS draws no accept/reject decision
changed (M0 probe 2), so no stream differs from 1.1.0's.

## JSON (rows 11, 14, 16; ADR 007)

`serde_json::to_string(&x)` becomes `jvn_<t>_to_json(sb, &x)` on a `str_builder_new()` builder, and
`serde_json::from_slice::<T>(buf)` becomes `jvn_<t>_from_json(buf, n, &out)`. The `_a` forms take an allocator; an
arena reset per document keeps nothing. The documents are serde_json's byte for byte, so files written by the Rust
crate load unchanged, and a reader follows serde's rules (unknown fields ignored, a missing or repeated field
refused, the sequence form accepted). Three readings differ: a ragged matrix (a `MetabolicNetwork`'s S, a
`CheckerboardResult`'s grid), which serde reads but every Rust computation refuses, is refused by the reader
(`JVN_ERR_DESERIALIZE`); `JivanuError`'s document carries the variant with its fixed message
(`{"SimulationFailed":"simulation failed"}`), and its reader drops Rust's payload and also reads the three new
variants. ADR 007 has the three limits the readers keep, each in a field no type has, which serde_json skips unread: text
that is not UTF-8, a lone surrogate escape and nesting past 512 levels refuse the document. 2.0.x had more of them (see
[From 2.0.x to 2.1.0](#from-20x-to-210)).

## Accuracy (ADRs 004, 006)

2.0.0 computes `exp`, `exp_m1`, `ln`, `ln_1p` and `powf` correctly rounded, and gives the same bits on x86_64, aarch64
and Windows. Rust 1.1.0 used the platform's libm, so a result can differ from 1.1.0's in its last bit wherever glibc
misrounds; everywhere else it is identical. The golden corpus — about 80,000 rows, each the source's algorithm
evaluated accurately — holds the correctly rounded values, and the port matches every one on all three targets.

The algorithms are 1.1.0's, transcribed (P10), including three that ADR 006's references found lose accuracy:
`logistic_growth` and `baranyi_roberts` when n₀ > K, `steady_state_trough` for small k_e·τ (∞ below k_e·τ = 2⁻⁵³), and
`arrhenius_growth_modifier` when −Ea/(R·T) leaves binary64's range (0 at T = T_ref for Ea = 10⁷ J/mol). Their fixes
change values, so they wait for a minor release of their own (`docs/development/roadmap.md`).

## Features

| Rust feature | 2.0.0 |
|---|---|
| `std` (default) | nothing to choose: there is no `no_std` split |
| `hisab` | the `jvn_*_rk4` twins, in every bundle |
| `kimiya` | the `[lib.kimiya]` profile, with `[deps.kimiya]` (row 10); a kimiya refusal is `JVN_ERR_COMPUTATION_ERROR` |
| `full` | `[lib.kimiya]` |
| `logging`, `pramana` | gone: they were deprecated no-ops in 1.1.0 (row 8) |

## From 2.0.x to 2.1.0

The API is 2.0.3's, and so is every computed value. Re-pin the tag, use cyrius 6.7.24 and, for `[lib.kimiya]`, kimiya
2.1.0. The bundle needs three more stdlib modules, `ganita`, `float_text` and `math`; `cyrius deps` reads them from its
sidecar.

What changes is how a `jvn_<type>_from_json` reader answers some documents. Each now follows serde_json, except the last:

| Document | 2.0.3 | 2.1.0 |
|---|---|---|
| a `u64` field from 2⁶³ to 2⁶⁴ − 1 (a population) | refused | read |
| an integer below −2⁶³ or from 2⁶³ up in an f64 field | refused | the nearest f64 |
| `-0` in an f64 field | +0.0 | −0.0 |
| `-0` in an integer field | 0 | refused |
| in a field no type has: a repeated key, an integer outside −2⁶³ to 2⁶³ − 1 | refused | skipped |
| in a field no type has: nesting from 129 to 512 levels | refused | skipped |
| in a field no type has: a string or key that is not UTF-8 | skipped | refused |

A refusal is `JVN_ERR_DESERIALIZE`. A document that a `jvn_<type>_to_json` or serde_json wrote reads as before, or reads
where it was refused.
