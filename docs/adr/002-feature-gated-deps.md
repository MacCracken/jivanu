# ADR 002: Feature-Gated Optional Dependencies

## Status

Accepted

## Context

Jivanu is consumed by multiple downstream crates (sangha, kimiya, kiran/joshua)
with different dependency budgets. Not all consumers need ODE integration (hisab),
chemistry bridges (kimiya), or statistics (pramana).

## Decision

All external AGNOS crate dependencies are optional and feature-gated:

| Feature | Dependency | Provides |
|---------|-----------|----------|
| `hisab` | hisab 1.x | RK4 ODE integration for epi/competition/PK |
| `kimiya` | kimiya 1.x | Arrhenius, pH, temperature-adjusted kinetics |
| `pramana` | pramana 1.x | Statistics/probability (planned) |
| `std` | serde/std, thiserror/std | Standard library support (default) |
| `full` | all of the above | Everything |

Core functionality (growth kinetics, enzyme kinetics, genetics, taxonomy)
works with zero optional dependencies.

## Consequences

- Downstream crates opt in to exactly the features they need
- Feature-gated code requires `#[cfg(feature = "...")]` on functions and tests
- CI must test all feature combinations (default, hisab, all-features)
- Bridge module functions are split between always-available and feature-gated

## Update (1.1.0)

`pramana` was never used by any code path and has been dropped as a
dependency, along with `tracing`/`tracing-subscriber` (`logging`). Both
feature names remain as empty, deprecated features so downstream
`features = [...]` lists keep compiling; they can be removed in 2.0.

## Update (2.0, the Cyrius port) — amended by [004](004-cyrius-port-accuracy-reference.md)

Cyrius has no feature-gated code, only optional dependencies and additive bundle profiles (P6, P7):
`hisab` becomes `jvn_*_rk4` twins in every bundle, with hisab 1.4.0's RK4 transcribed (no dependency);
`kimiya` becomes the additive `[lib.kimiya]` profile on an optional `[deps.kimiya]` (kimiya 2.0.1), turned on by the
`chemistry` feature (a feature named like its dependency never activated it at Cyrius 6.7.18; 6.7.20 cured that, and
the name stays);
`full` maps to `[lib.kimiya]`; `std` has no Cyrius counterpart; `logging` and `pramana` are not carried.
