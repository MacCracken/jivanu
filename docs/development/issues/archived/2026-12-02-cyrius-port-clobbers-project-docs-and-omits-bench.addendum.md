# Addendum to `cyrius/docs/development/issues/archived/2026-11-08-cyrius-port-clobbers-project-docs-and-omits-bench.md`

**Status: closed by cyrius 6.7.20; checked at 6.7.24 (2026-12-24).** On a one-file crate at 1.1.0 with its own
`CLAUDE.md`, roadmap, `state.md`, three `docs/` index pages, `VERSION`, `clippy.toml` and two workflows, `cyrius port .`
kept every document and `VERSION`, wrote `version = "${file:VERSION}"` and `[test] stdlib = ["assert", "bench"]`, moved
both workflows to `rust-old/.github/workflows/`, and added `!/rust-old/Cargo.lock` to `.gitignore`; `--dry-run` listed
each of those, and `target/`. Two small points of this addendum stay as they were: `docs/adr/template.md` still
numbers with four digits, and the dry run does not name the root files it leaves (`clippy.toml`, `scripts/`). Nothing
in jivanu waits for either.

**Seen again: jivanu (2026-12-02, cyrius 6.7.18)** — M0 step 1 of the jivanu Rust → Cyrius port
(`jivanu/docs/development/jivanu-port-plan.md` §4), a Rust library at 1.1.0 with `CLAUDE.md`, a roadmap, three ADRs,
`VERSION`, `clippy.toml` and Rust CI. Everything was committed first, so nothing was lost.

Items 1–5 reproduced:
- `CLAUDE.md`, `docs/development/roadmap.md` and both workflows were overwritten; `docs/development/state.md` created
  (item 1);
- `version = "0.1.0"` with `VERSION` at 1.1.0 (item 2);
- `[test] stdlib = ["assert"]`, no `bench` (item 3);
- the six stubs had no doc comments (item 4);
- `--dry-run` listed only "src/, project manifests, tests/, benches/ etc." — not the overwrites, nor the 1.6 GB
  `target/` that moved (item 5);
- the library's `.gitignore` kept ignoring `Cargo.lock` after the move (pravash's point).

New in this run:
- **`docs/adr/README.md` is overwritten too.** jivanu's index of three accepted ADRs became the template's
  "_No ADRs yet. Add the first as `0001-kebab-case-title.md`._" Item 1's list should include it (and any other
  `docs/` file the template tree writes: `docs/architecture/README.md` and `docs/guides/getting-started.md` were
  created here because they did not exist; an existing one would be lost the same way).
- **The template imposes four-digit ADR numbers** (`0001-…`, `template.md`'s `NNNN`) on a project whose ADRs are
  three-digit (`001-…`), so the restored index and the template disagree until edited by hand.
- **The Rust workflows are destroyed, not moved.** The scaffold writes its Cyrius `ci.yml` / `release.yml` over the
  Rust ones instead of moving those to `rust-old/.github/workflows/` with the rest of the crate; the Rust CI survives
  only in git history.
- **Rust-only files are left at the root without notice**: `clippy.toml` and `scripts/*.sh` (cargo-based
  `bench-history.sh`, `version-bump.sh`, `coverage-check.sh`) stay where they were, while `Makefile`, `deny.toml` and
  `codecov.yml` move. The dry run does not say which project files it leaves.
- **It now writes `rust-old/LINES_OF_SOURCE.txt`** (8839), which earlier ports' plans added by hand — worth noting
  in the issue's summary as current behaviour.

**Consumer-side workaround (jivanu):** commit before porting; after `cyrius port .`, restore `CLAUDE.md`, the roadmap
and `docs/adr/README.md` from git and merge in the scaffold's Cyrius rules; write the Rust workflows from git into
`rust-old/.github/workflows/`; move `clippy.toml` and the Rust scripts into `rust-old/` by hand; set
`version = "${file:VERSION}"`, add `bench` to `[test] stdlib`, document the six stubs; add `!/rust-old/Cargo.lock`
to `.gitignore`.

**Proposed addition to the fix**: treat every path under `docs/` and `.github/` like item 1's documents (skip if the
file exists, and say so); move existing workflows into `rust-old/.github/workflows/` before writing the Cyrius ones;
have `--dry-run` list the root files that stay behind.
