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
| M0 Prep + scaffold | parts 1–2 done 2026-12-02 (steps 0–5); next: part 3 (step 6 tables and constants, step 7 the parity harness, step 8 the three-target baselines and `scripts/gates.sh`) |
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

M0 part 2 (2026-12-02):
- Step 3: `cyrius.cyml` — `[deps]` stdlib leaves joining with their first caller (`math` now); kimiya 2.0.1 as
  `[deps.kimiya]`, optional, turned on by the feature `chemistry` (a same-name feature never activates its
  dependency at 6.7.18: `issues/` draft) and resolved into the committed `lib/` (34 locked); `[lib]` and
  `[lib.kimiya]` join with `src/constants.cyr` (step 6). CI (`.github/workflows/ci.yml`, after pramana): checks,
  corpus, test (plain, `--bounds`), bench; no Rust anywhere. `release.yml` is the scaffold's until M8.
- Step 4: the math check — `scripts/probes/p0_math.cyr` and `p0_math_check.py`, 1,272 lines, every candidate
  `_jvn_*` helper and literal agrees with Rust's semantics (`port-parity.md` §0).
- Step 5: `scripts/oracle/` — the golden corpus (constants 5 rows, math 16,706) from MPFR, every row checked against
  an independent decimal model (`validate.py`), digests committed, inputs and checks host-independent. Moved to
  their first users: `exact_lp.py` and `stats.py` (step 9), `surface_parity.py` and `rust_test_ledger.py` (M1).

## Toolchain

- **Cyrius pin**: 6.7.18 (`cyrius.cyml` `[package].cyrius`)
- **Reference tooling**: Python 3 (stdlib only) + MPFR (`libmpfr.so.6`; 4.2.2 here, any correct 4.x); no Rust

## Source

- **Rust spec**: `rust-old/` — 3,174 code lines in `src/` (8,839 lines with tests), 118 public functions and
  methods, 34 serde types; plus `rust-old/spec/` (hisab 1.4.0, kimiya 1.2.0 text).
- **Cyrius port**: the scaffold only — `src/main.cyr` and the `tests/jivanu.{tcyr,bcyr,fcyr}` stubs.

## Tests

- Rust spec: 353 unit + 22 integration + 18 validation + 1 doc test (all to be ported; ledger from M1).
- Cyrius: the scaffold's smoke test.
- Golden corpus (generated, never committed; `scripts/oracle/digests.txt`): constants 5, math 16,706 (C 11,796,
  B 1,148, A 3,762); `validate.py` agrees on every row. Replayed against the port from M0 step 7.
- Math check: 1,272 probe lines, 0 failures.

## Benchmarks

- Rust record: 27 criterion benchmarks, 1.1.0, 2026-11-19 (`rust-old/bench-history.csv`, `rust-old/benchmarks.md`).
- Cyrius: none yet.

## Dependencies

Declared in `cyrius.cyml`:

- stdlib — string, fmt, alloc, vec, str, syscalls, io, args, math (result, fnptr, bayan join at M1)
- optional — kimiya 2.0.1 (`--features chemistry`), with hisab 3.4.1, sakshi 2.5.10, ganita, tagged through it
- test stdlib — assert, bench

## Consumers

crates.io reverse dependencies of the Rust crate (2026-12-02): **bhava** 2.0.0 (`^1`, optional) and **kiran** 1.0.0
(`^1.0`, optional). Expected: sangha, joshua. No Cyrius consumer yet.

## Next

M0 part 3: step 6 (the constants and tables generated into `src/`, with `[lib]` and `[lib.kimiya]`), step 7 (the
parity harness, `tests/parity.tcyr`, replaying the corpus; aarch64 and PE join CI), step 8 (`scripts/gates.sh`,
the three-target baselines).
