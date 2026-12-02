# rust-old/spec — the dependency source text jivanu 1.1.0 called

The functional spec for two behaviours of jivanu 1.1.0 lives outside the crate, in the exact dependency versions its
`Cargo.lock` resolved. Their source text is copied here (port plan §1, M0 step 0, 2026-12-02) so the spec does not
depend on a cargo registry cache. Like the rest of `rust-old/`, it is read as text — never compiled, run or edited.
Both crates are GPL-3.0-only, as jivanu.

| Crate | Version | `Cargo.lock` checksum | Files | What jivanu calls |
|---|---|---|---|---|
| hisab | 1.4.0 | `7c0eb4099c6646aad6dc16023ea2bf492fa8ff8c42d142f1fdc531a3edf8a699` | `Cargo.toml`, `src/num/ode.rs`, `src/error.rs` | `num::rk4` (final state) and `num::rk4_trajectory`, both on `rk4_step` with the Neumaier-compensated increment; `HisabError::ZeroSteps` for n = 0 — 8 call sites in growth, epidemiology and pharmacokinetics under the `hisab` feature. Ported as `src/numerics.cyr` (P6), from kimiya's transcription of the same routines. |
| kimiya | 1.2.0 | `7fa2590405a63ebd1daeb337cf856e24c0d1c097e8d9e52021ae5bbce4d99bdd` | `Cargo.toml`, `src/lib.rs`, `src/kinetics.rs`, `src/solution.rs`, `src/validate.rs`, `src/error.rs`, `src/element.rs` | `arrhenius_rate` (`exp`, `GAS_CONSTANT` = 8.314462618), `kinetics::half_life_first_order` (`LN_2 / k`), `ph_from_h_concentration` (`−log10`), with `validate.rs`'s checks — 4 call sites in `bridge` under the `kimiya` feature. Called in kimiya 2.0.1 (Cyrius) through `[lib.kimiya]` (P7); the golden model evaluates these 1.2.0 formulas accurately. |

Copied from `~/.cargo/registry/src/index.crates.io-1949cf8c6b5b557f/<crate>-<version>/`, byte for byte.
