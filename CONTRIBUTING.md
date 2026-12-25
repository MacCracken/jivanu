# Contributing to Jivanu

Thank you for your interest in contributing to Jivanu.

## Development Workflow

1. Fork and clone the repository
2. Create a feature branch from `main`
3. Make your changes (Cyrius sources in `src/`)
4. Run the cleanliness check below
5. Open a pull request

## Prerequisites

- The Cyrius toolchain at the version pinned in `cyrius.cyml` (`[package].cyrius`)
- Python 3 with MPFR (`libmpfr.so.6`) — the golden-row generator, its independent check and the probe references
  (`scripts/oracle/`, `scripts/probes/probe_*.py`). No Rust toolchain is needed or used (ADR 004)
- For the cross-target gates: `qemu-aarch64` and `wine`

## Cleanliness check

```sh
python3 -I -B scripts/oracle/gen.py --write .   # the golden corpus (generated, never committed) and the data files
python3 -I -B scripts/oracle/validate.py .      # every golden row against the second, independent model
cyrius deps --locked
cyrius build src/main.cyr build/jivanu
cyrius test                 # warning-free, not just passing
cyrius test --bounds
cyrius bench
cyrius coverage --exec      # target ≥ 80 %
cyrius distlib --all && cyrius distlib --check   # dist/ is committed: it must be current
cyrius audit                # check its exit status: never pipe it through tail
bash scripts/gates.sh       # all of the above, and the corpus and the example on x86_64 ELF, PE and aarch64
```

Every golden value is the accurate one: the Rust source's algorithm in binary64 with correctly rounded primitives
(ADR 004, ADR 006). The port must match each row within its class (A and C bit-identical, B within 2 ulp, expected 0),
on every target.

## Changing a module

1. A value is never typed into a golden file or a generated source: change the model in `scripts/oracle/emit/` (and
   the independent one in `validate.py`), regenerate, and both must agree with the port. Constants and tables come
   from the spec's recorded facts (`scripts/oracle/spec_facts.txt`, ADR 008), never edited by hand.
2. Keep each function's operation order: iterative and stochastic code is transcribed exactly (P10), and the seeded
   streams are part of the contract (P11).
3. A change in behaviour — a value, an error, a shape — gets an [ADR 005](docs/adr/005-port-api-divergences.md) row and
   a note in the [migration guide](docs/guides/migration-2.0.md); an accuracy fix records its measurement in
   [ADR 006](docs/adr/006-correct-rounding-and-accuracy-bounds.md), whose bounds may only tighten.
4. Add tests (`tests/<module>.tcyr`), golden rows, and a `.bcyr` benchmark for a hot path; record the change in the
   CHANGELOG and `docs/development/state.md`.

## Code Style

- `cyrius fmt` and `cyrius lint` clean; `cyrius doc --check` — every public fn documented
- Public names carry `jvn_` / `Jvn` / `JVN_`, private helpers `_jvn_`; enums are append-only with explicit values
- `#must_use` on pure functions; no aborts in library code (`+?`, `-?`, `*?`, `panic`, `unwrap`, `assert_fatal`,
  `vec_push`): errors are value-form `Result`s with `JVN_ERR_*` codes
- Rust's NaN rules through the stdlib's `f64_min` / `f64_max` / `f64_clamp`; u64 values through `f64_from_u64`,
  `f64_to_u64_sat`, `u64_add_sat` and the `_jvn_u64_*` helpers
- See `CLAUDE.md` for the f64 hygiene rules

## Testing

- `.tcyr` tests in `tests/`, run by `cyrius test`, warning-free; `cyrius test --bounds`
- The golden corpus replayed by `tests/parity.tcyr` (`[lib]`) and `tests/parity_kimiya.tcyr` (the kimiya bridges)
- The readers fuzzed by `cyrius fuzz --poison --bounds` (`tests/jivanu.fcyr`)
- Target: 80 %+ coverage (`cyrius coverage --exec`)

## Benchmarks

- `tests/jivanu.bcyr`, run by `cyrius bench`; each Rust criterion benchmark has its twin
- Performance claims in the CHANGELOG must include benchmark numbers
  ([`docs/benchmarks-rust-v-cyrius.md`](docs/benchmarks-rust-v-cyrius.md))

## Commits

- Use conventional-style messages
- One logical change per commit

## License

By contributing, you agree that your contributions will be licensed under GPL-3.0-only (see [LICENSE](LICENSE)).
