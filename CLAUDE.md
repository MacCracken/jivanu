# Jivanu — Claude Code Instructions

> **Core rule**: this file is **preferences, process, and procedures** — durable rules that change
> rarely. Volatile state (current version, module counts, port progress, test counts, consumers)
> lives in [`docs/development/state.md`](docs/development/state.md). Do not inline state here.

## Project Identity

**Jivanu** (Hindi: जीवाणु — microbe, bacterium) — Microbiology engine: growth kinetics, metabolism and flux
balance, genetics, epidemiology, pharmacokinetics, antibiotic resistance, stochastic simulation

- **Type**: Flat library (Cyrius), the port of the Rust crate 1.1.0 (released as 2.0.0)
- **License**: GPL-3.0-only
- **Language**: Cyrius. The toolchain is pinned in `cyrius.cyml` `[package].cyrius`
- **Version**: `VERSION` at the project root is the source of truth. Don't inline the number here
- **Functional spec**: jivanu 1.1.0 (tag `1.1.0`), with the dependency source it called (hisab 1.4.0, kimiya 1.2.0).
  Its source left the tree after the port (`rust-old/`, deleted 2026-12-03). What the tooling read from it is kept as
  recorded facts in `scripts/oracle/spec_facts.txt` (ADR 008). The source stays in git history: the crate at tag
  `1.1.0`, and the whole `rust-old/`, `spec/` included, at commit `3425fc7`, the last that holds it. A comment,
  generated header or record citing `rust-old/<path>` names that file as it stood there
- **Reference**: accuracy (ADR 004). Every golden value is the source's algorithm evaluated in binary64 with
  correctly rounded primitives (MPFR) in the source's operation order, never any implementation's printed bits.
  No Rust is run anywhere
- **Plan of record**: [`docs/development/jivanu-port-plan.md`](docs/development/jivanu-port-plan.md), with the ADRs
  in [`docs/adr/`](docs/adr/) (004 the method, 005 API divergences, 006 accuracy, 007 JSON)
- **Standards**: [First-Party Standards](https://github.com/MacCracken/agnosticos/blob/main/docs/development/applications/first-party-standards.md) · [First-Party Documentation](https://github.com/MacCracken/agnosticos/blob/main/docs/development/applications/first-party-documentation.md)

## Consumers

bhava's Cyrius port (of its Rust crate 2.1.0, shipping as 3.0.0 and 3.1.0) consumes `[lib]` (`dist/jivanu.cyr`)
under its optional feature `microbiology` and calls four functions: `jvn_r_naught`, `jvn_herd_immunity_threshold`,
`jvn_cardinal_temperature` and `jvn_emax_model`. A change to their values or errors changes bhava's results against
its own Rust spec (a row in bhava's ADR 009), so the CHANGELOG says so and bhava re-pins knowingly. kiran depends on the
Rust crate (optional, `jivanu = "^1"`), as the Rust bhava does; sangha (epidemiological models) and joshua (ecosystem
simulation, disease) are expected consumers, with medical and health applications. The current list, with each
consumer's pin, is in `state.md`.

## Quick Start

```sh
cyrius deps                                   # resolve dependencies (vendors lib/); --features chemistry adds kimiya
cyrius build src/main.cyr build/jivanu        # compile
cyrius test                                   # run tests/*.tcyr (tests/parity.tcyr replays the golden corpus, from M0 step 7)
cyrius bench                                  # run benchmarks
cyrius distlib --all                          # dist/jivanu.cyr ([lib]) and the [lib.kimiya] bundle
```

```sh
python3 -I -B scripts/oracle/gen.py --write .           # write the golden corpus (tests/golden/, never committed)
python3 -I -B scripts/oracle/gen.py --check .           # regenerate in memory; data files byte-identical
python3 -I -B scripts/oracle/gen.py --digests .         # the corpus matches scripts/oracle/digests.txt
python3 -I -B scripts/oracle/validate.py .              # every golden row against its second, independent model
python3 -I -B scripts/vendor_mathx.py . --check        # src/mathx*.cyr are kimiya's and pramana's tags, renamed
```


## Development Process

### P(-1): Scaffold Hardening (before any new features)

0. Read the roadmap, the port plan, the CHANGELOG and the open issues — know what was intended
   before auditing what was built
1. Test + benchmark sweep of existing code
2. Cleanliness check (below)
3. Get baseline benchmarks
4. Internal deep review — gaps, optimizations, security, errors, docs
5. External research — domain completeness, missing capabilities, best practices, world-class accuracy
6. Cleanliness check — must be clean after review
7. Additional tests/benchmarks from findings
8. Post-review benchmarks — prove the wins
9. Repeat if heavy

### Cleanliness check

```sh
cyrius fmt --check <files>
cyrius lint <files>
cyrius vet dist/jivanu.cyr && cyrius vet dist/jivanu-kimiya.cyr   # "0 untrusted, 0 missing" (vet exits 0 either way)
cyrius doc --check <files>      # every public fn documented
cyrius build src/main.cyr build/jivanu
cyrius test                     # must be warning-free, not just passing
cyrius test --bounds
cyrius bench
cyrius coverage --exec          # target ≥ 80 %
cyrius distlib --all && cyrius distlib --check   # dist/ is committed: it must be current
cyrius deps --locked
cyrius audit                    # never pipe it through tail: you would read tail's exit status
```

`bash scripts/gates.sh` (from M0 step 8) runs all of the above, plus the reference-side checks and the parity corpus
on three targets (x86_64 ELF, PE, aarch64) one at a time, with logs in `build/gates/`.

`cyrius test` must be **warning-free**. The f64 type diagnostics are warnings, not errors, and each one is a bug:
- *integer arithmetic with an f64 right operand*
- *f64 arithmetic with a non-f64 right operand*
- *an integer stored into an f64 slot*
- *comparison mixes f64 and integer*

### Work Loop / Working Loop (continuous)

1. Work phase — one module at a time, in the order the port plan gives
2. Cleanliness check
3. Test + benchmark additions: golden parity rows, single-step and trajectory rows, the accuracy references
   (port plan §5.1), reference tests, JSON rows, benches
4. Run benchmarks, recorded against the Rust numbers (`docs/benchmarks-rust-v-cyrius.md`)
5. Internal review — performance, memory (flat heap), security, correctness, and surface parity
   (`scripts/surface_parity.py`: every public Rust item keeps its `jvn_` name, against the recorded surface)
6. Cleanliness check — must be clean after review
7. Deeper tests/benchmarks from review observations
8. Run benchmarks again — prove the wins
9. If review heavy → return to step 5
10. Documentation — CHANGELOG, `state.md`, roadmap, the port plan's tracking table
11. Version check — `VERSION` and `cyrius.cyml` (`${file:VERSION}`) in sync
12. Return to step 1

### Task Sizing

- **Low/Medium effort**: Batch freely — multiple items per work loop cycle
- **Large effort**: Small bites only — break into sub-tasks, verify each before moving to the next. Never batch large items together
- **If unsure**: Treat it as large. Smaller bites are always safer than overcommitting
- Each verified milestone part ends with a summary and a request to commit before the next part starts

### Refactoring

- Refactor when the code tells you to — duplication, unclear boundaries, performance bottlenecks
- Never refactor speculatively. Wait for the third instance before extracting an abstraction
- Refactoring is part of the work loop, not a separate phase. If a review (step 5) reveals structural issues, refactor before moving to step 6
- Every refactor must pass the same cleanliness + benchmark gates as new code

## Key Principles

- **Everything ports** (P1). Every Rust module, feature, test, benchmark and the example has a Cyrius counterpart.
  If something seems to have no Cyrius counterpart, grep `lib/` and the Cyrius docs first, then show the evidence
  and ask.
- **Cyrius-native, not Rust-shaped.** Rust is the functional spec, not the design. Port each capability the way a
  Cyrius library builds it (stdlib and sibling idioms), never Rust's mechanics. Decide the Cyrius form, record it in
  an ADR.
- **The Rust crate stays at 1.1.0** (P2): no Rust fixes, no Rust releases. Where its behaviour was wrong, the port
  does it right and an ADR 005 row records the difference.
- **Accuracy is the reference** (P3, ADR 004). The correctness bar is the accurate value of the source's algorithm
  (binary64, correctly rounded primitives), within the tolerance class the port plan (§5) assigns. Two
  implementations must agree on every row: the Python model (`scripts/oracle/gen.py`, checked by `validate.py`) and
  the Cyrius port. **No Rust in the tooling**: no cargo step, no Rust crate, no Rust binary.
- **Real microbiology with known-good reference values** (P4). Beside the golden rows, every area has an
  independent accuracy reference — exact rational LP, closed forms and high-precision ODE solutions, exact Poisson
  pmfs, literature values — with the fixed bounds of ADR 006. A bound may only tighten.
- **Transcribe iterative and stochastic code exactly** (P10): same operation order, tolerances, iteration caps, pivot
  rules and termination tests — the simplex, the samplers, the SSA and tau-leaping, every Euler and RK4 step, the
  trapezoidal log-survival sum. An algebraically equal rewrite is not a transcription.
- **Seeded streams are part of the contract** (P11). The same seed gives the same stream on every target; a change
  to a stream is an ADR 005 row and a migration-guide note.
- **Rust NaN semantics are load-bearing.** `f64::max(NaN, x) = x` and `clamp` propagating NaN; use the port's
  `_jvn_min`/`_jvn_max`/`_jvn_clamp`, never the stdlib `f64_min`/`f64_max`, which differ on NaN.
- **Signed zeros.** A zero carries the spec's sign. Rust's f64 `.sum()` folds from −0.0, so the port's sums do too.
- **u64 is not i64.** Populations, Poisson counts and the LCG state are unsigned in the spec. `*` wraps and `>>` is
  the logical shift (`>>>` is arithmetic), but compares, saturation (`+|` clamps to i64) and conversions go through
  the `_jvn_u64_*` helpers.
- **Stdlib-first.** Use the Cyrius stdlib (math, bayan, …) for everything it provides. Where it falls short, file the
  gap upstream with the numbers that show it (port plan §8).
- **Accuracy over glibc parity.** Transcendentals are correctly rounded and give the same bits on every target (P5).
  Never pick a primitive because it matches glibc's bits.
- **Never skip benchmarks.** Numbers don't lie. The benchmark record is the proof. Speed is measured, not gated.
- **Tests + benchmarks are the way.** Minimum 80%+ coverage target (`cyrius coverage --exec`).
- **Own the stack.** If an AGNOS library wraps an external capability, depend on the AGNOS library (kimiya for the
  chemistry bridges).
- **No magic.** Every operation is measurable, auditable, traceable.
- **Enums are append-only** with explicit values that are never renumbered (the Cyrius form of
  `#[non_exhaustive]`). Variant names are global, so they carry the `JVN_` prefix. Property functions `match` with an
  `_ =>` arm.
- **Every serde type has a JSON codec** byte-identical to serde_json, with roundtrip tests (P9).
- **`#must_use` on all pure functions**, plus `#pure` where it applies.
- **`#inline` on hot paths** where a benchmark shows it helps.
- **`str_builder` into caller buffers over temporaries** (Rust's "`write!` over `format!`").
- **Borrow pointers over copies** (Rust's "Cow over clone"). State is passed as `p: *T` and called with `&x`,
  because a by-value struct over 8 B is a copy.
- **Column tables and sorted arrays over `hashmap`.** Never iterate a `hashmap`: its seed is random per process.
- **Profiles are additive** (P6, P7). `[lib]` is the science with both integrators; `[lib.kimiya]` adds the kimiya
  bridges. Never two bundles that define the same names differently: the namespace is global and the last definition
  wins.
- **No aborts in library code.** `src/` never uses `+?`, `-?` or `*?` (they exit the process), `assert_fatal`,
  `panic`, `unwrap` or `result_unwrap`. Errors return a value-form `Result` with a `JVN_ERR_*` code.
- **f64 hygiene.**
  - Bind every builtin/call result to a `: f64` local before using it in an operator or comparison.
  - The left operand decides the operator's type: write `0.0 - x` / `x * 2.0`, never `0 - x` / `2 * x`.
  - Wherever Rust writes a negation `-x`, write unary minus on a typed `f64` (or `f64_neg(x)`), never `0.0 - x`:
    for x = +0 Rust's `-x` is −0 but `0.0 - x` is +0. Write `0.0 - x` only where Rust itself subtracts from zero.
  - Pass f64 literals as `3.0`, never `3`, because an integer keeps its bits in an f64 slot.
  - Never put hex in a `const`: it is an integer (stored into an f64 slot it keeps its bits, with no warning).
  - No exponent notation in literals (a compile error at the pin); generated files write decimals positionally
    (literals are correctly rounded).
- **Never test an f64 for truth** (`if (x)`, `!x`): it tests the raw bits (−0.0 is true). Compare explicitly.
- **Results through out-pointers** (P12). A wide result fills the caller's `out: *T` and the function returns a
  value-form `Result`. `Vec`/`String` results go into a caller buffer, with the count in `Ok(count)` and
  `JVN_ERR_BUFFER_TOO_SMALL` for a buffer that is too small. No `vec_push` in `src/`: it aborts the process when an
  allocation fails.
- **Callbacks are a function pointer plus a context** (P12), called with `callptr`; never a Cyrius closure on a
  numeric path (a captured f64 does integer math on the left of an operator).
- **No per-call allocation on repeated paths.** SSA events, tau-leaps and trajectory steps use caller or arena
  storage; the global heap never frees.
- **Toolchain workarounds** (open issues at the pin; port plan §2.13).
  - Bind a struct-returning call to a local before storing it into a field (`s.f = g(t.e)` miscompiles).
  - Never put an attribute (`#must_use`, `#inline`) directly before a `var` or `const`; it attaches to the next fn.
  - Never `alloc_reset`; per-step scratch lives in an arena.
  - Write `?` propagation out where `#must_use` is on (it warns falsely on `f()?`).
- **Constants and tables are generated, never typed by hand.** They come from the spec's recorded facts (the codon
  table, the amino acids, every `const`; `scripts/oracle/spec_facts.txt`, ADR 008); `gen.py` writes the data files and
  `validate.py` checks every value.
- **Names.** Public names carry a written `jvn_` prefix (`jvn_*` fns; `JVN_*` constants, enum members, error codes);
  private helpers use `_jvn_` (P8; bayan already uses `jv_`).
- Build with `cyrius build`, not raw `cat file | cc5` — the manifest auto-resolves deps
- Source files only need project includes — stdlib auto-resolves from `cyrius.cyml`
- `var buf[N]` = N **bytes**, not N entries
- `p + n` on a typed pointer steps `n · sizeof(T)`, not n bytes

## DO NOT

- **Do not commit or push** — the user handles all git operations (commit, push, tag)
- **NEVER use `gh` CLI** — use `curl` to GitHub API only
- **Do not edit `scripts/oracle/spec_facts.txt` by hand** — it is 1.1.0's spec as the tooling read it before
  `rust-old/` was deleted (ADR 008). Nothing in the tree can re-record or check it: that needs `rust-old/` restored
  from commit `3425fc7` for a `JIVANU_SPEC=freeze` or `check` run, then removed again. No Rust fixes, no Rust
  releases, and never compile or run Rust
- **Do not add Rust to the tooling** — no cargo step, crate or binary in `scripts/`, CI or the gates (ADR 004)
- **Do not drop or defer Rust functionality** — everything ports
- Do not modify `lib/` files (vendored stdlib / dep snapshots)
- Do not hardcode toolchain versions in CI YAML — `cyrius = "X.Y.Z"` in `cyrius.cyml` is the source of truth
- Do not widen a parity tolerance class or an accuracy bound to make a row pass
- Do not add unnecessary dependencies — keep it lean
- Do not abort or panic in library code
- Do not break backward compatibility without a major version bump (2.0.0 is the port's; ADR 005 lists its changes)
- Do not skip benchmarks before claiming performance improvements
- Do not skip tests before claiming changes work
- Do not commit `build/` or `tests/golden/` (generated, P3)

## Documentation Structure

```
Root files (required):
  README.md          — quick start, features, dependency stack, consumers, license
  CHANGELOG.md       — per-version changes (Added/Changed/Fixed/Removed)
  CLAUDE.md          — this file (development process, principles, DO NOTs)
  CONTRIBUTING.md    — fork, branch, cleanliness check, PR workflow
  SECURITY.md        — supported versions, scope, reporting
  CODE_OF_CONDUCT.md — Contributor Covenant
  LICENSE            — GPL-3.0

docs/:
  development/jivanu-port-plan.md — the port plan of record
  development/state.md            — live state
  development/roadmap.md          — the port, then the post-port releases: 2.0.x (no API change), 2.1.x onward
  development/port-parity.md      — measured parity baselines and probes (M0 steps 8–9)
  development/rust-test-ledger.md — every Rust test and its port (generated: scripts/rust_test_ledger.py)
  development/issues/             — upstream issue drafts for the maintainer to file
  benchmarks-rust-v-cyrius.md     — Rust vs Cyrius benchmark record
  adr/NNN-title.md                — architectural decision records (template.md)
  architecture/                   — module map, data flow, non-obvious constraints
  guides/                         — task-oriented how-tos
  examples/                       — runnable Cyrius examples (M8)
scripts/oracle/spec_facts.txt     — the Rust 1.1.0 spec's facts, recorded before rust-old/ was deleted (ADR 008)
```

## CHANGELOG Format

Follow [Keep a Changelog](https://keepachangelog.com/):

```markdown
# Changelog

## [Unreleased]
### Added — new features
### Changed — changes to existing features
### Fixed — bug fixes
### Removed — removed features
### Security — vulnerability fixes
### Performance — benchmark-proven improvements (include numbers)
```

Rules:
- Every change that alters behavior gets a CHANGELOG entry
- Performance claims MUST include benchmark numbers (Rust vs Cyrius where relevant)
- Breaking changes get a **Breaking** section with a migration guide
- Group by module when multiple changes land in one release
- Link the ADR when a change was driven by an architectural decision
