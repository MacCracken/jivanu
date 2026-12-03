# The P(-1) audit of 2.0.0, toward 2.0.1

> CLAUDE.md's P(-1) on the released 2.0.0 (`60c8740`, 2026-12-03). 2.0.x changes no API (the roadmap): a fix that
> changes a golden value is a 2.1.x item with an ADR 005 row; 2.0.1 takes robustness, security, tooling, tests, docs
> and bit-identical performance.

## Method

- **Baseline** (steps 1–3): `scripts/gates.sh` green on 2.0.0 (212 s; both parity summaries identical on ELF,
  `--bounds`, PE and aarch64; coverage 282 of 282; 0 warnings); the benchmark baseline in
  `build/bench-baseline-2.0.0.txt` (33 lines; e.g. sir_trajectory_1000 Euler 51.0 µs, translate_orf_324bp 1.72 µs,
  gillespie_ssa_100 12.5 µs).
- **Internal review** (step 4): six read-only reviews, one per area — the foundation (error, f64, u64, json, rng,
  numerics, lp); growth, biofilm, taxonomy; metabolism, genetics; epidemiology, pharmacokinetics, resistance;
  stochastic and the bridges; the verification tooling and test coverage — each against `rust-old/` and ADR 005, with
  the bug classes this port has met (untyped pointer arithmetic, NaN and signed-zero rules, buffer bounds, silent shell
  failures). Each finding below was checked against the code before it was recorded; the reviewers' scratch probes and
  measurements are cited where they confirm one.

**No module diverges from Rust** in any value, branch, operation order or error code. The findings are robustness,
one out-of-bounds write on absurd input, documentation, performance, and — most of all — holes in the verification
itself.

## Findings

| ID | Where | Kind | Finding | Disposition |
|---|---|---|---|---|
| S1 | `stochastic.cyr:130`, `:196` | **security** | `work_cap < n_reactions + n_species` (tau: `2·n_reactions + n_species`) wraps for `n_species` near 2⁶³ (only `≥ 0` is checked), so the check passes and the simulator writes past `work` (a probe wrote 101 words into 4) | fix: overflow-safe comparisons |
| E1 | `epidemiology.cyr:245`, `bridge.cyr:97`, `:137`, `numerics.cyr:110` | robustness | `cap` compared unsigned: a negative capacity is ≈ 2⁶⁴ and turns the bound off; every other module compares signed | fix: signed `cap < n` |
| G2 | `growth.cyr:563` | robustness | the n-strain step (and twin) accepts equal negative counts, `Ok(n < 0)` | fix: `n < 0` refused |
| G3 | `growth.cyr:343` | robustness | `multi_species_chemostat` with `n_mu = n_k = −1` gives `Ok(0)`, R* = f64::MAX | fix: `n_mu <= 0` refused |
| M2 | `metabolism.cyr:912` | robustness | FVA zeroes `m + 3n` words before testing the region it was refused (400 MB zeroed at n = 2²⁴ + 1) | fix: test the region first |
| M6 | `genetics.cyr:144` | robustness | `jvn_reverse_complement` with `out = 0` and `cap ≥ n` stores through address 0 (`translate_orf` counts there) | fix: count, `Ok(n)` (D2) |
| G1 | `growth.cyr:652` | robustness | `gillespie_birth_death`'s counting pass (`out = 0`) has no bound: a clock that stalls (a rate overflowing to ∞) loops forever, where filling stops at `cap` | doc: unbounded, Rust's supercritical warning (D1) |
| F4, F5 | `lp.cyr:510`, `json.cyr:69`, `:114` | robustness (unreachable) | size rounding before its bound check; reserve sizes that could wrap for impossible lengths | fix: check first |
| T1 | `tests/parity_core.cyr` `_par_main`; CI; gates | **bug** | pending rows (no dispatcher arm) and measured rows fail nothing: a golden row of an unported function passes every gate and CI (replayed: "1 pending", exit 0) | fix: fail on pending/measured; pin the summaries |
| T4 | `scripts/probes/run.sh` | **bug** | cross-target probe builds discard their status, so a failed rebuild reruns the last binary and passes; probe pipes lack pipefail; p6's exit statuses unchecked; p8's trap passes on any build failure | fix |
| T8 | `release.yml` | **bug** | an empty changelog section ships "No changelog entry"; a missing asset is hidden; locked deps without `--features chemistry`; the installer from `main`, the version never asserted | fix |
| T2, T3 | CI, gates, `run.sh` | gap | warnings counted differently: CI's fuzz and build steps don't count them, the p0 and cross probe builds are counted nowhere, the gates exclude `lib/` warnings and every probe may carry the static-data advisory | fix: one rule everywhere |
| T5 | CI, gates, release | gap | `vet`/`build` of `src/main.cyr`, a scaffold that includes no module; the release ships its "jivanu ready" binary | fix: a consumer of both bundles; the release ships the bundles (D3) |
| T6 | `vendor_*.py`, CI, gates | gap | the vendored-code checks pass as "unverified" without the sibling repos — always in CI | fix: record the vendored files' sha256 |
| T7 | CI vs gates | gap | CI, the release gate, runs a subset of the gates (no unit tests on aarch64/PE, no cross-target comparison, coverage or audit); the gates read lint/doc by grep, not exit status | fix: CI runs the gates' full content (D4) |
| T9 | gates, CI | robustness | the generated-file lists are copied by hand | fix: `git status --porcelain` after `gen.py --write` |
| T10 | `validate.py`, `stats.py`, `closed_forms.py` | gap | histograms, χ² at 0 dof and a closed form with no in-domain value pass vacuously | fix: require counts |
| T11 | tests | gap | untested: the readers' and writers' OOM paths outside metabolism, oral time-kill's BUFFER_TOO_SMALL, out-of-range enum names and writers in four modules | fix: tests |
| G4 | ADR 007, migration guide | doc | bayan refuses a repeated unknown JSON field that serde skips — noted in the golden rows, missing from the documents | fix |
| E3, M7, S4 | docs, ADR 005 | doc | what `out` holds after an error (Euler trajectories, FVA); BUFFER_TOO_SMALL comes before the first propensity call | fix |
| E4, S5, G6 | docs | doc | buffers that must not overlap (checkerboard grid, SSA rows and work, the n-strain twin) | fix |
| M4, M5, F2, F3, G5 | docs, ADR 005 row 14 | doc | refusals the docs leave out or overstate (from_reactions, negative lengths, lp's phase I, the RK4 helpers' preconditions), a wrap | fix |
| S3 | `stochastic.cyr:107` (+ `epidemiology.cyr:376`) | perf | rows copied with the stdlib `memcpy`, a byte loop: 22–60 ns → 8–14 ns a row (measured) | bit-identical; measure |
| F1 | `rng.cyr:52` | perf | 0.5·ln(2π) recomputed (correctly rounded `ln`) per `ln k!`: 121 → 70 ns, PTRS 4–8 % (measured, bits identical over 2·10⁶ k) | generate the constant |
| M3 | `genetics.cyr:159` | perf | `translate_orf` decodes every codon twice: 1.74 → 1.00 µs one-pass (measured, bytes identical) | bit-identical; measure |
| E2 | `epidemiology.cyr:264`, `:394` | perf | each Euler step re-validates β, γ, dt: 51.3 → 37.9 µs for 1,000 steps (measured, states identical) | bit-identical; measure |
| M1 | `metabolism.cyr:344` | perf | `from_reactions` finds metabolites by linear scan (125 ms for 2,600 reactions); plan §2.11 asked for an index | bit-identical; measure |
| G7, E5 | `numerics.cyr`, `growth.cyr`, `resistance.cyr` | perf nit | the RK4 scratch zeroed in full per call; loop-invariant products | measure |

## Decisions (the maintainer, 2026-12-03)

D1 document only; D2 count (`Ok(n)`); D3 the bundles, not the binary; D4 the gates' full content in CI.

- **D1** — `gillespie_birth_death`'s counting pass: document the unbounded count and Rust's supercritical warning
  (2.0.1), or also stop it at `cap` when `cap > 0` (changes what a nonzero `cap` means with `out = 0`).
- **D2** — `jvn_reverse_complement` with `out = 0`: count (`Ok(n)`, as `translate_orf`), or refuse
  (`JVN_ERR_BUFFER_TOO_SMALL`).
- **D3** — the release assets: drop the scaffold binary, ship the two bundles and their sidecars.
- **D4** — CI as the release gate: run the gates' full content (unit tests on aarch64 and PE, the cross-target
  comparison, coverage, audit), at the cost of longer runs.

## Plan

1. **The verification first** (T1–T11): the net the repairs are checked by.
2. **The code** (S1, E1, G2, G3, M2, M6, F4, F5) with a contract test for each, and the T11 tests.
3. **The documents** (G1, G4, E3–E4, S4–S5, M4–M5, M7, F2–F3, G5–G6), and step 5's external research for the
   roadmap.
4. **Performance** (S3, F1, M3, E2, M1, G7, E5), each measured against the baseline, every golden row unchanged.
5. **2.0.1**: `VERSION`, the CHANGELOG, the release rehearsed, CI read on GitHub.
