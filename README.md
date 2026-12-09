# Jivanu

> **Jivanu** (Hindi: जीवाणु — microbe, bacterium) — microbiology engine for AGNOS

> **Cyrius 2.0.3.** The Cyrius library in `src/` is the port of the Rust crate **1.1.0**, which stays on
> [crates.io](https://crates.io/crates/jivanu) for Rust consumers (its source at the tag `1.1.0`; the spec the port
> was checked against is kept as recorded facts, [ADR 008](docs/adr/008-the-reference-without-rust-old.md)). Every Rust module, public function, test, benchmark and example has a Cyrius counterpart: the
> [migration guide](docs/guides/migration-2.0.md) maps the API, and the [state](docs/development/state.md) and
> [port plan](docs/development/jivanu-port-plan.md) record how it was verified.

Computational models of microbiology: growth kinetics, metabolism and flux balance, genetics, epidemiology,
pharmacokinetics, antibiotic resistance, biofilms, taxonomy and stochastic simulation.

Part of the [AGNOS](https://github.com/MacCracken/agnosticos) science ecosystem. The Cyrius library is used by
[bhava](https://github.com/MacCracken/bhava)'s Cyrius port (its `microbiology` feature, on `[lib]`), and the Rust
crate by [kiran](https://github.com/MacCracken/kiran) and the Rust bhava; sangha (epidemiological models) and joshua
(ecosystem simulation, disease) are expected consumers, with medical and health applications.

## Modules

| Module | Description |
|--------|-------------|
| `growth` | Exponential, logistic, Gompertz and Baranyi–Roberts growth, Monod kinetics, the chemostat, Lotka–Volterra and n-strain competition, Tilman's R*, cardinal temperature and pH models, the birth–death Gillespie process |
| `metabolism` | Michaelis–Menten, the inhibitions, Lineweaver–Burk, Hill and Emax, ATP yields, stoichiometric networks, exact flux balance (FBA) and flux variability (FVA) analysis on a dense two-phase simplex |
| `genetics` | Mutation rates, Hardy–Weinberg, selection, GC content, reverse complement, codon translation and open reading frames, amino-acid properties |
| `epidemiology` | SIR, SEIR and SIRS steps and trajectories, R₀, herd immunity, vaccination coverage, case fatality |
| `pharmacokinetics` | One-compartment IV and oral (Bateman) models, T_max and C_max, AUC, half-life, the two-compartment model |
| `resistance` | Kill curves, resistance transfer, the FIC index and interaction classes, Bliss combination killing, the checkerboard assay |
| `stochastic` | Gillespie's SSA and tau-leaping for arbitrary reaction networks, on a seeded generator |
| `biofilm` | Formation stages, quorum sensing, diffusion through the matrix, attachment |
| `bridge` | PK-driven time-kill curves, PK/PD indices (T>MIC, C_max/MIC, AUC/MIC), multi-dose superposition, biofilm effects, the post-antibiotic effect; with kimiya, Arrhenius and pH modifiers |
| `taxonomy` | Domain, Gram stain, cell shape, oxygen requirement, microbial profiles and their trait queries |

Every function validates its inputs and returns a value-form `Result` (`JVN_ERR_*` codes); none aborts. Results go into
your records and buffers; the few functions that need scratch (FBA, FVA, building a network, the JSON readers) take an
allocator in their `_a` form. Seeded simulations give the same stream for a seed, on every target.

## Profiles

| Profile | Bundle | Holds | Rust 1.1.0 feature |
|---------|--------|-------|--------------------|
| `[lib]` | `dist/jivanu.cyr` | every module above, with both integrators: forward Euler (`jvn_sir_step`) and RK4 (`jvn_sir_step_rk4`) | default, `hisab` |
| `[lib.kimiya]` | `dist/jivanu-kimiya.cyr` | `[lib]` and the four chemistry bridges on [kimiya](https://github.com/MacCracken/kimiya) 2.0.1 | `kimiya`, `full` |

Names carry the `jvn_` prefix (`growth::monod_kinetics` → `jvn_monod_kinetics`, `SirState` → `JvnSirState`; ADR 004),
and [ADR 005](docs/adr/005-port-api-divergences.md) lists every deliberate difference from the Rust API.
Transcendentals are correctly rounded, with the same bits on every target
([ADR 006](docs/adr/006-correct-rounding-and-accuracy-bounds.md)).
Serde types keep serde_json's documents byte for byte ([ADR 007](docs/adr/007-serde-compatible-json.md)).

## Quick Start

Declare jivanu in `cyrius.cyml`; `cyrius deps` vendors the bundle and `cyrius build` prepends it:

```toml
[deps.jivanu]
git = "https://github.com/MacCracken/jivanu.git"
tag = "2.0.3"
modules = ["dist/jivanu.cyr"]
```

```cyrius
fn main(): i64 {
    alloc_init();
    # Monod kinetics: the growth rate at S = K_s is μ_max / 2
    var t1, v1 = jvn_monod_kinetics(1.0, 0.5, 1.0);      # Ok(0.25)
    # GC content of a sequence: (pointer, length) bytes
    var t2, v2 = jvn_gc_content("ATGC", 4);              # Ok(0.5)
    # Herd immunity for R₀ = 2.5
    var t3, v3 = jvn_herd_immunity_threshold(2.5);       # Ok(0.6)
    if (is_err_result(t3) == 1) {
        println(jvn_error_name(v3));                     # Rust's variant name, as "ComputationError"
    }
    return 0;
}

var r = main();
sys_exit_group(r);
```

[`docs/examples/basic.cyr`](docs/examples/basic.cyr) is the Rust crate's `examples/basic.rs`, with its output in
`basic.expected`. Rust 1.1.0: `jivanu = "1"` in `Cargo.toml` (its README at the tag `1.1.0`).

## Development

```bash
cyrius deps --features chemistry              # resolve dependencies (vendors lib/; chemistry: the optional kimiya)
cyrius build src/main.cyr build/jivanu        # compile
cyrius test                                   # tests/*.tcyr, the golden parity corpus among them
cyrius bench                                  # benchmarks (docs/benchmarks-rust-v-cyrius.md)
cyrius distlib --all                          # the two bundles in dist/
bash scripts/gates.sh                         # every gate, on x86_64 ELF, PE and aarch64
```

The golden corpus (`tests/golden/`, about 80,000 rows) holds each function's accurate value — the Rust source's
algorithm in binary64 with correctly rounded primitives — written by the Python models in `scripts/oracle/` on MPFR
and checked by a second, independent model; no Rust runs anywhere (ADR 004). See [CONTRIBUTING.md](CONTRIBUTING.md)
for the cleanliness check.

## License

GPL-3.0-only. See [LICENSE](LICENSE).
