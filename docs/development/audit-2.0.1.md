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
| S1 | `stochastic.cyr:130`, `:196` | **security** | `work_cap < n_reactions + n_species` (tau: `2·n_reactions + n_species`) wraps for `n_species` near 2⁶³ (only `≥ 0` is checked), so the check passes and the simulator writes past `work` (a probe wrote 101 words into 4) | **fixed** (part 2) |
| E1 | `epidemiology.cyr:245`, `bridge.cyr:97`, `:137`, `numerics.cyr:110` | robustness | `cap` compared unsigned: a negative capacity is ≈ 2⁶⁴ and turns the bound off; every other module compares signed | **fixed** (part 2) |
| G2 | `growth.cyr:563` | robustness | the n-strain step (and twin) accepts equal negative counts, `Ok(n < 0)` | **fixed** (part 2) |
| G3 | `growth.cyr:343` | robustness | `multi_species_chemostat` with `n_mu = n_k = −1` gives `Ok(0)`, R* = f64::MAX | **fixed** (part 2) |
| M2 | `metabolism.cyr:912` | robustness | FVA zeroes `m + 3n` words before testing the region it was refused (400 MB zeroed at n = 2²⁴ + 1) | **fixed** (part 2) |
| M6 | `genetics.cyr:144` | robustness | `jvn_reverse_complement` with `out = 0` and `cap ≥ n` stores through address 0 (`translate_orf` counts there) | **fixed** (part 2, D2) |
| G1 | `growth.cyr:652` | robustness | `gillespie_birth_death`'s counting pass (`out = 0`) has no bound: a clock that stalls (a rate overflowing to ∞) loops forever, where filling stops at `cap` | **documented** (part 3, D1) |
| F4, F5 | `lp.cyr:510`, `json.cyr:69`, `:114` | robustness (unreachable) | size rounding before its bound check; reserve sizes that could wrap for impossible lengths | **fixed** (part 2) |
| T1 | `tests/parity_core.cyr` `_par_main`; CI; gates | **bug** | pending rows (no dispatcher arm) and measured rows fail nothing: a golden row of an unported function passes every gate and CI (replayed: "1 pending", exit 0) | **fixed** (part 1) |
| T4 | `scripts/probes/run.sh` | **bug** | cross-target probe builds discard their status, so a failed rebuild reruns the last binary and passes; probe pipes lack pipefail; p6's exit statuses unchecked; p8's trap passes on any build failure | **fixed** (part 1) |
| T8 | `release.yml` | **bug** | an empty changelog section ships "No changelog entry"; a missing asset is hidden; locked deps without `--features chemistry`; the installer from `main`, the version never asserted | **fixed** (part 1) |
| T2, T3 | CI, gates, `run.sh` | gap | warnings counted differently: CI's fuzz and build steps don't count them, the p0 and cross probe builds are counted nowhere, the gates exclude `lib/` warnings and every probe may carry the static-data advisory | **fixed** (part 1) |
| T5 | CI, gates, release | gap | `vet`/`build` of `src/main.cyr`, a scaffold that includes no module; the release ships its "jivanu ready" binary | **fixed** (part 1, D3) |
| T6 | `vendor_*.py`, CI, gates | gap | the vendored-code checks pass as "unverified" without the sibling repos — always in CI | **fixed** (part 1) |
| T7 | CI vs gates | gap | CI, the release gate, runs a subset of the gates (no unit tests on aarch64/PE, no cross-target comparison, coverage or audit); the gates read lint/doc by grep, not exit status | **fixed** (part 1, D4) |
| T9 | gates, CI | robustness | the generated-file lists are copied by hand | **fixed** (part 1) |
| T10 | `validate.py`, `stats.py`, `closed_forms.py` | gap | histograms, χ² at 0 dof and a closed form with no in-domain value pass vacuously | **fixed** (part 1) |
| T11 | tests | gap | untested: the readers' and writers' OOM paths outside metabolism, oral time-kill's BUFFER_TOO_SMALL, out-of-range enum names and writers in four modules | **fixed** (part 2) |
| G4 | ADR 007, migration guide | doc | bayan refuses a repeated unknown JSON field that serde skips — noted in the golden rows, missing from the documents | **fixed** (part 3) |
| E3, M7, S4 | docs, ADR 005 | doc | what `out` holds after an error (Euler trajectories, FVA); BUFFER_TOO_SMALL comes before the first propensity call | **fixed** (part 3) |
| E4, S5, G6 | docs | doc | buffers that must not overlap (checkerboard grid, SSA rows and work, the n-strain twin) | **fixed** (part 3) |
| M4, M5, F2, F3, G5 | docs, ADR 005 row 14 | doc | refusals the docs leave out or overstate (from_reactions, negative lengths, lp's phase I, the RK4 helpers' preconditions), a wrap | **fixed** (part 3) |
| S3 | `stochastic.cyr:107` (+ `epidemiology.cyr:376`) | perf | rows copied with the stdlib `memcpy`, a byte loop: 22–60 ns → 8–14 ns a row (measured) | **done** (part 4) |
| F1 | `rng.cyr:52` | perf | 0.5·ln(2π) recomputed (correctly rounded `ln`) per `ln k!`: 121 → 70 ns, PTRS 4–8 % (measured, bits identical over 2·10⁶ k) | **done** (part 4) |
| M3 | `genetics.cyr:159` | perf | `translate_orf` decodes every codon twice: 1.74 → 1.00 µs one-pass (measured, bytes identical) | **done** (part 4) |
| E2 | `epidemiology.cyr:264`, `:394` | perf | each Euler step re-validates β, γ, dt: 51.3 → 37.9 µs for 1,000 steps (measured, states identical) | **done** (part 4) |
| M1 | `metabolism.cyr:344` | perf | `from_reactions` finds metabolites by linear scan (125 ms for 2,600 reactions); plan §2.11 asked for an index | **done** (part 4) |
| G7, E5 | `numerics.cyr`, `growth.cyr`, `resistance.cyr` | perf nit | the RK4 scratch zeroed in full per call; loop-invariant products | **done** in part (part 4) |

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

## Part 1 — the verification

The gates and CI now read their logs with one script, `scripts/check_logs.py`, so the two can't hold different rules
again (T2, T3, T7: every finding in this group was a check written twice and kept apart).

- **T1.** `tests/parity_core.cyr` fails the run on a pending row (no dispatcher arm) or a measured one (class C with no
  bound), as on a failing module. `tests/parity.expected` pins both harnesses' summary lines, module and row counts
  included; `check_logs.py test` requires them on every target, with a clean summary for each test file that asserts
  and the run's own `18 passed, 0 failed` (a run wine or qemu cut short can exit 0 without them).
- **T2, T3.** One rule: any `warning:` line fails, `lib/` included, in every compile the gates and CI run — build,
  example, test, bench, fuzz, the p0 math check and every probe build on every target. The static-data advisory is
  allowed for p6 alone (ADR 006's duplicated tables).
- **T4.** `scripts/probes/run.sh` runs under `pipefail`, deletes each binary before building it, checks every build's
  status and warnings (the aarch64 and PE builds included) and every program's exit status; p6 must give its 2,018
  calls and p7 the counts `probe_json.py` wrote; p8's exponent trap must fail with the exponent's own error.
- **T5.** The gates and CI vet the two bundles, which include only `lib/` (5 modules each); `cyrius vet` exits 0 on an
  untrusted or missing include, so `check_logs.py vet` reads its summary line. The release ships the bundles (D3).
- **T6.** `vendor_mathx.py` and `vendor_fmtf.py` record their outputs' sha256 as verified against the tags; without
  the sibling repositories (CI) `--check` compares the files with it, and with them it also checks the record is
  current. "Unverified" no longer exists.
- **T7 (D4).** CI runs the whole suite on aarch64 and PE, compares the four runs line for line (a new job), probes the
  generated tables on all three targets, and runs coverage (`--min 80`), `cyrius audit` and `gen.py --check`; the gates
  run fmt, lint and doc on CI's file list by exit status. The dead `SKIP` branches are gone.
- **T8.** The release refuses a tag with no CHANGELOG section, lists its assets with `fail_on_unmatched_files`,
  resolves `--features chemistry`, and the toolchain step asserts the installed `cyrius --version` is the pin.
- **T9.** After `gen.py --write` the gates compare the whole tree's state (what git sees, and every untracked file's
  hash) and CI requires a clean `git status`: no list of outputs is kept by hand, and a new file is caught.
- **T10.** `validate.py` requires its 12 Poisson and 5 final-population histograms to reach the law checks, a χ² row
  at 0 degrees of freedom fails, and a closed form with no golden value inside the reference's domain fails.
- **Found on the way: the wine truncations.** Part 1's first full gate run lost the whole output of four PE test files
  (exit 0, no assert summary) while two other projects' gates ran wine on this machine. Every wine session shares
  `~/.wine` and its one wineserver by default. The gates and the probe runner now run wine on a prefix of their own,
  `build/wine`, created once; CI's runner creates its prefix before the tests. port-parity.md's earlier truncations
  (M7, M8), recorded while other work ran on the machine, probably had the same cause.
- **Proven by planted failures**, each failing where 2.0.0 passed or where the check is new:
  - T1: a golden row for a function no Cyrius code replays (the harness exits 1 with "1 pending"); one row fewer, a
    pending row and a truncated run in a test log.
  - T2: a compiler warning in the build (CI's build step passed it before), in a test log, in a probe build.
  - T4: every PE build failing while the last run's binaries are on disk — 2.0.0's runner ran them and printed
    "probes: every check passed", the new one fails both; p6's reference script failing; p8's trap build failing
    with another error.
  - T5: an untrusted include in a bundle.
  - T6: a vendored file edited without its sibling repositories.
  - T7: a line that differs on one target, in the gates and in CI's compare job; one undocumented function, one lint
    warning and one misformatted file among many (each fails by exit status).
  - T8: a tag with no CHANGELOG section; a missing bundle sidecar; an installed toolchain that is not the pin.
  - T9: a committed generated source gen.py rewrites differently; a new file gen.py writes.
  - T10: a histogram count short of the corpus's; a χ² row at 0 dof; a closed form with no in-domain value.
- **Replayed under CI's shell** (`bash --noprofile --norc -e -o pipefail`, each step's `run:` from the workflow file)
  on a clean, committed copy of the tree with no sibling repositories beside it, as a runner checks it out: every step
  of the checks job, the corpus job (generate, tree, `--check`, digests), the test job's steps on ELF and PE, the
  compare job (on the gates' four logs), the bench step, the release job up to its upload (version, deps, bundles,
  changelog, assets and `SHA256SUMS`, which `sha256sum -c` verifies), and the toolchain step's version assertion. All
  pass; the planted failures above fail them. What a replay can't cover: the package installs, the actions (checkout,
  artifact upload and download, the release upload) and the runner itself — read on GitHub after the push.
- **The gates**: `scripts/gates.sh` green in 235 s, every step exit 0, with three other projects' gates running on the
  machine.

## Part 2 — the code

Every fix has a contract test, and each of those fails on the 2.0.0 sources (swapped back in for one run: 14 failed
assertions in 7 files and 2 crashes — genetics' store through address 0 and the wrapped JSON reserve). No golden value
changed: both parity summaries are `tests/parity.expected`'s on every target.

- **S1.** Both simulators test their scratch as `n_reactions > work_cap || n_species > work_cap − n_reactions` (tau:
  `n_reactions > work_cap / 2 || n_species > work_cap − 2·n_reactions`), which can't wrap; the n-strain RK4 twin's
  `work_cap < 6·n` is written the same way. The test gives n_species = 2⁶³ − 2 (SSA) and 2⁶³ − 4 (tau): in 2.0.0 the
  check passed and each trajectory row r landed at out − 8·r (tau: out − 24·r), over guard words that now stay intact.
- **E1.** The four capacity compares are signed, and `_jvn_rk4_point` stores nothing for a cap of 0 or less. Tests:
  SIR and SEIR (Euler and RK4) and both time-kill curves with cap −1 refuse and write nothing; the RK4 trajectory
  helper with cap −1 and 0 stores nothing.
- **G2, G3.** A negative count is refused by the n-strain step, its twin and the multi-species chemostat.
- **M2.** FVA tests its region before asking for the work vectors: on a failing allocator it now makes one request.
- **M6 (D2).** `jvn_reverse_complement` with `out` = 0 checks and counts, `Ok(n)`, as `jvn_translate_orf` does (ADR
  005 row 15, the migration guide).
- **F4, F5.** The region's alloc bounds a size by its room before rounding it. `_jvn_jw_reserve` refuses an `n` past
  2⁶³ − 1 − len, where lib/str.cyr's `_sb_grow_a` wrapped and reported success without growing (drafted upstream, and
  closed by cyrius 6.7.21:
  [`issues/2026-12-03-sb-grow-a-length-sum-wraps.md`](issues/archived/2026-12-03-sb-grow-a-length-sum-wraps.md)); the
  string and f64-array writers bound their count before multiplying it.
- **T11.**
  - `tests/json_oom.cyr` runs the codecs of all 34 serde types on lib/alloc.cyr's test allocator, refusing
    allocation k + 1 for k = 0, 1, …. Each writer reports `OutOfMemory` until it can grow, then writes the default
    allocator's bytes. Each reader refuses without touching `out` (`DeserializeError`; `OutOfMemory` too for the six
    whose arrays are on the allocator), then reads.
  - A negative control showed the helper fails a writer that ignores its allocator, a reader that writes `out` before
    refusing, and an array reader that never reports `OutOfMemory`.
  - Also new: oral time-kill's `BufferTooSmall`, and out-of-range names, writers and properties in taxonomy, biofilm
    and metabolism. The T11 tests check behaviour that needed no source change.

## Part 3 — the documents and the external research

No code changed: comments, ADRs, the migration guide and the roadmap.

- **In the sources:**
  - G1 (D1): `jvn_gillespie_birth_death`'s counting pass has no bound. Rust's supercritical warning, and a total rate
    at +inf that stops the clock.
  - G5: taxonomy's wrapped comment and "an OxygenRequirement".
  - G6: the n-strain RK4 twin's `out` may be `populations` but must not overlap the other inputs or `work`.
  - E3: an Euler SIR or SEIR trajectory whose step refuses leaves the states before it in `out`.
  - E4: the checkerboard's `grid` must not overlap the concentration series.
  - S4: the simulators' `BufferTooSmall` comes after the argument refusals and before the first propensity call.
  - S5: their negative-count refusals, and that `out` must not overlap `work`.
  - M5: `translate_orf` refuses a negative length; `dna_invalid_char`'s "exactly when" holds for n ≥ 0 only.
  - M7: FVA's `out` is unspecified on an error.
  - F2: `_jvn_lp_maximize_a` also fails on an unbounded phase I.
  - F3: the RK4 trajectory helpers' preconditions (cap ≥ steps + 1, steps < 2⁶⁴ − 1), which their callers check.
- **ADR 005:**
  - Row 4: a run that fails part way leaves the elements before the failure (E3, M7).
  - Row 14: what `from_reactions` refuses — negative counts and lengths and a stoichiometry total past 2⁵⁹ − 1, with
    one past 2⁵⁵ − 1 out of memory — not UTF-8 or flags (M4).
  - Row 17: when `BufferTooSmall` comes (S4).
- **ADR 007 and the migration guide** (G4): the two reader limits the golden rows always noted and the documents
  left out — a repeated key refuses the document (serde skips a repeated unknown field), and an integer `-0` reads as
  0 (serde_json reads −0.0).
- **External research (P(-1) step 5)**, written into the roadmap's 2.1.x list:
  - established methods next to what 1.1.0 has: thermal inactivation (Bigelow, Weibull, Geeraerd), the gamma concept
    with a water-activity factor, linear-up/log-down AUC, the mutant selection window (MPC, AUC24/MPC), the SIR final
    size by Lambert's W, R_t by the renewal equation, Cao–Gillespie–Petzold tau selection, pFBA and loopless FBA;
  - each with its source, and ADR 006's accuracy treatment for any new closed form.
  - The roadmap's 2.0.0 heading (still "in progress") is now "released", with 2.0.1 listed under 2.0.x.

## Part 4 — performance

Every golden row replays unchanged. Measured with 2.0.0's code and 2.0.1's running the same `tests/jivanu.bcyr`, six
runs each, three interleaved, best of six on a host shared with other projects' gates (load 3–7). Rows no change
touches stay within ±2 % (the full table is in [`benchmarks-rust-v-cyrius.md`](../benchmarks-rust-v-cyrius.md)).

- **M1.** `from_reactions`: a hash table of the names (FNV-1a, no seed; probed, never iterated, so the order is first
  appearance, as ADR 005 row 14 now says). 600 reactions: 3.47 ms → 583 µs. A new test builds 602 metabolites through
  a 4,096-slot table and checks every row and column.
- **M3.** `translate_orf` in one pass: 1.78 → 1.12 µs. Its docs now say `out` is unspecified on an error.
- **E2.** The Euler trajectories check the rates and dt once and the state at each step: SIR 52.6 → 37.8 µs, SEIR
  66.3 → 51.5 µs.
  - The trajectories call the step's arithmetic as a helper.
  - `jvn_sir_step` and `jvn_seir_step` keep their own copy, because calling the helper there cost a single step 8 %
    and `#inline` didn't recover it.
  - The two copies are operation-identical (checked) and the golden rows pin both.
- **S3.** `_jvn_copy_words` (src/u64.cyr) for the trajectory rows and the RK4 steps' state copies:
  - SEIR's RK4 step 467 → 369 ns and SIRS's 408 → 348 ns;
  - the SSA 12.84 → 12.06 µs, tau-leaping 5.58 → 5.33 µs.
- **F1.** `_JVN_RNG_HALF_LN_TAU` is generated into `src/constants.cyr`. It is marked as derived and kept apart from the
  spec's named constants. `validate.py` checks it against its own correctly rounded `ln` and the spec's expression in
  rng.rs; a planted wrong digit fails. A Poisson draw at λ = 100: 300 → 273 ns.
- **E5, G7.** Loop-invariant hoists in the checkerboard (505 → 460 ns) and the n-strain derivative (n-strain RK4 1.17 →
  1.12 µs). G7's other half, zeroing only the RK4 compensation table, is not taken: about 15 stores in a 280 ns step,
  against reading zeros, not stale scratch, from a right-hand side that writes fewer than n values.
- **New benchmarks**, marked "(port)": the Poisson sampler, SEIR's steps and trajectory, `from_reactions` at 600
  reactions, an 8 × 8 checkerboard.

## Part 5 — the release

- **The version:** `VERSION` 2.0.1 (the bundles' headers follow); the README's, the getting-started guide's and the
  migration guide's dependency snippets name the tag; the CHANGELOG's section is `[2.0.1] - 2026-12-03`; `state.md`
  and the roadmap.
- **CI as it ran on GitHub** (the public API):
  - part 1's run passed every job, the new compare job included;
  - part 2's compare job failed with only "exit code 1" — every test job had passed on its own target, and the job's
    log needs admin rights;
  - part 3's run lost its two wine jobs to a 20-minute package-install stall that the other jobs didn't see, and was
    cancelled.
  - part 4's run, the same tests as part 2's, passed every job, the compare included: part 2's failure was transient.
  - The likely cause, unconfirmed without the log: `cyrius test` alone runs tests/ in the directory's listing order,
    which is the filesystem's. ext4 orders by a hash with a per-filesystem seed, so one runner from a different image
    lists the files in another order, and every line still passes its own job.
  - The gates and CI now name the files in the glob's sorted order (`cyrius test $flags tests/*.tcyr`), so the order
    is fixed in every job.
  - `scripts/check_logs.py` now also prints each failure as an `::error::` annotation in GitHub Actions. Annotations
    are public through the API, so a failing compare names its differing lines to anyone, with no admin rights needed.
- **The gates** on the release tree: green in 230 s, the four runs' logs line for line with the files in sorted order.
- **The release, rehearsed** on a clean, committed copy of the tree tagged 2.0.1, each `run:` step of `release.yml`
  under CI's shell (`bash --noprofile --norc -e -o pipefail`):
  - the version check (VERSION, `cyrius.cyml` and the tag agree), the locked deps with `--features chemistry`, and
    the current bundles;
  - the CHANGELOG's 2.0.1 section as the body;
  - the six assets, the tarball and the two bundles with their sidecars, under a `SHA256SUMS` that `sha256sum -c`
    verifies.
  - CI's new test step (the sorted file list) passes in the same replay.
- **Left to the maintainer:** commit and push this part, then read CI on GitHub (this session reads it through the
  API), then tag 2.0.1. The release workflow then reruns CI as its gate before it publishes.
- **Released** 2026-12-03: tag `2.0.1` on `2b87c95`.
  - CI on that commit passed every job, the cross-target compare included, with the sorted file order.
  - The release workflow's CI gate and its publish passed.
  - The six assets were checked after publishing: `SHA256SUMS` verifies, and the bundles and sidecars are byte for
    byte `dist/` at the tag.

