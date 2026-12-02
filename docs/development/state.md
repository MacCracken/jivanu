# jivanu — Current State

> Refreshed every milestone part. [`CLAUDE.md`](../../CLAUDE.md) is preferences, process and procedures (durable);
> this file is **state** (volatile).

## Version

**1.1.0** (`VERSION`) — the frozen Rust release; the Cyrius port ships as **2.0.0** at M8. `cyrius.cyml` reads
`${file:VERSION}`.

## Port progress

Plan of record: [`jivanu-port-plan.md`](jivanu-port-plan.md); decisions P1–P12 accepted 2026-12-02 (ADR 004).

| Milestone | Status |
|---|---|
| M0 Prep + scaffold | part 1 done 2026-12-02 (steps 0–2); next: part 2 (step 3 manifest and CI, step 4 math check, step 5 oracle tooling) |
| M1–M8 | not started |

M0 part 1 (2026-12-02):
- Step 0: tag `1.1.0` = `3261a0b` on crates.io; hisab 1.4.0 and kimiya 1.2.0 source text in `rust-old/spec/`;
  crates.io reverse dependencies recorded (below).
- Step 1: `cyrius port .` on 6.7.18 moved the crate into `rust-old/` (8,839 lines of Rust, `LINES_OF_SOURCE.txt`);
  `clippy.toml`, the three Rust scripts, the Rust architecture overview, the Rust workflows (restored from git, as
  the scaffold overwrites them) and the README moved or copied by hand. `rust-old/Cargo.lock` is tracked (a
  `.gitignore` exception) as the record of the spec's dependency versions.
- Step 2: `CLAUDE.md`, the roadmap, `docs/adr/README.md` (also overwritten by the scaffold — an addendum for the
  upstream issue is drafted in `issues/`) and this file rewritten; `cyrius.cyml`'s version and `[test] stdlib`
  repaired; the scaffold's stubs documented; ADRs 005–007 written; ADR 001 superseded and 002 amended.
- Verified: the 32 moved Rust files byte-identical to `b87c2f3`; `cyrius deps` (27 locked into `lib/` and
  `cyrius.lock`, both committed as the siblings do) and `deps --locked`; `build`; `test` (the stubs); `bench`;
  `fmt --check`, `lint` (0 warnings) and `doc --check` on every `.cyr`; `audit` exit 0.

## Toolchain

- **Cyrius pin**: 6.7.18 (`cyrius.cyml` `[package].cyrius`)
- **Reference tooling**: Python 3 + MPFR (`libmpfr.so.6`) from M0 step 5; no Rust

## Source

- **Rust spec**: `rust-old/` — 3,174 code lines in `src/` (8,839 lines with tests), 118 public functions and
  methods, 34 serde types; plus `rust-old/spec/` (hisab 1.4.0, kimiya 1.2.0 text).
- **Cyrius port**: the scaffold only — `src/main.cyr` and the `tests/jivanu.{tcyr,bcyr,fcyr}` stubs.

## Tests

- Rust spec: 353 unit + 22 integration + 18 validation + 1 doc test (all to be ported; ledger from M1).
- Cyrius: the scaffold's smoke test.
- Golden corpus: none yet (M0 step 5; generated, never committed).

## Benchmarks

- Rust record: 27 criterion benchmarks, 1.1.0, 2026-11-19 (`rust-old/bench-history.csv`, `rust-old/benchmarks.md`).
- Cyrius: none yet.

## Dependencies

Declared in `cyrius.cyml` (the scaffold's list; step 3 sets the real one, with `bayan` and the optional kimiya):

- stdlib — string, fmt, alloc, vec, str, syscalls, io, args
- test stdlib — assert, bench

## Consumers

crates.io reverse dependencies of the Rust crate (2026-12-02): **bhava** 2.0.0 (`^1`, optional) and **kiran** 1.0.0
(`^1.0`, optional). Expected: sangha, joshua. No Cyrius consumer yet.

## Next

M0 part 2: step 3 (the full `cyrius.cyml` with `bayan`, `[deps.kimiya]`, `[lib]`/`[lib.kimiya]`, CI from pramana's
workflow), step 4 (the math check), step 5 (the oracle tooling).
