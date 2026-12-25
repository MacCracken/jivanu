# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/),
and this project adheres to [Semantic Versioning](https://semver.org/).

## [Unreleased]

## [2.1.0] - 2026-12-24

cyrius 6.7.24 and kimiya 2.1.0. The stdlib and its bundled libraries now have most of what jivanu carried copies of or
worked around, so the copies are gone: the correctly rounded functions are ganita's, the f64 text of the JSON writers is
the stdlib's, and so are `min`, `max` and `clamp` with Rust's NaN rule. The JSON readers read documents that 2.0.3
refused and serde_json reads. No function is added, removed or changed in its arguments, and every computed value and
every written JSON text is 2.0.3's. bhava's four functions (`jvn_r_naught`, `jvn_herd_immunity_threshold`,
`jvn_cardinal_temperature`, `jvn_emax_model`) give the same values and the same errors.

### Changed

- **What a `jvn_<type>_from_json` reader answers**, now that bayan (1.11.7, bundled by cyrius 6.7.24) has fixed what
  held it back ([ADR 007](docs/adr/007-serde-compatible-json.md)'s 2.1.0 amendment; the
  [migration guide](docs/guides/migration-2.0.md) has a table). The version is a minor one for this.
  - Read now, refused before: an integer from 2⁶³ to 2⁶⁴ − 1 in a `u64` field, so every population jivanu writes reads
    back; an integer of any size in an f64 field; and, in a field no type has, a repeated key, an integer of any size
    and nesting to 512 levels (it was 128).
  - `-0` is −0.0 in an f64 field (it was +0.0) and is refused in an integer field (it was 0), as in serde_json.
  - Refused now, read before: a string or key that is not UTF-8 in a field no type has. serde_json skips it unread.
  - Three limits are left where serde_json has none, each in a field no type has: that one, a lone surrogate escape,
    and nesting past 512 levels.
- **The correctly rounded `exp`, `expm1`, `ln`, `ln_1p` and `pow` are ganita's** (`ganita_f64_*_cr`, ganita 1.5.1;
  [ADR 006](docs/adr/006-correct-rounding-and-accuracy-bounds.md)'s 2.1.0 amendment). A seeded probe of 12,000,192 calls
  on 2.0.3's copies and on ganita's gives the same bits on x86_64 ELF and PE, and on aarch64 but for 17 calls that give
  another NaN. All 10,643 rows of the golden corpus that pin them stay at 0 ulp.
- **The JSON writers' f64 text is the stdlib's `fmt_float_serde_a`** (`lib/float_text.cyr`, cyrius 6.7.23). 600,000
  doubles give the same text as 2.0.3's printer.
- **`max`, `min`, `clamp`, `is_nan`, the u64 conversions and the saturating u64 addition are the stdlib's** (cyrius
  6.7.21). The math check holds them to Rust's answers.
- **What a consumer builds.** The bundles' sidecars name three more stdlib modules, `ganita`, `float_text` and `math`,
  which `cyrius deps` brings in. On x86_64 ELF a program that includes only `dist/jivanu.cyr` and calls nothing in it is
  946,048 bytes (it was 1,386,288), or 16,816 with `CYRIUS_DCE=1` (460,592). Its static data is 65,023 bytes (12,392),
  because ganita's tables are initialised arrays; with kimiya too, 97,095 bytes (51,960), below the compiler's 128 KiB
  advisory.
- **cyrius 6.7.24** (it was 6.7.18) and **`[deps.kimiya]` 2.1.0** (it was 2.0.2), with hisab 3.6.0. The four kimiya
  bridges' 1,064 golden rows are unchanged; kimiya 2.1.0 changes numbers of its own (its CHANGELOG's Migration). sakshi
  and the unicode tables are no longer resolved into `lib/`.
- **Errors propagate with `?`** in `src/`. The written-out form was there because `f()?` warned falsely under
  `#must_use` (cured in cyrius 6.7.20).
- **CI downloads the cyrius installer whole, then runs it.** It was piped into a shell, where a cut connection runs half
  a script.
- **The roadmap's planned releases move up by one**: 2.1.0 was to be accuracy, which is now 2.2.0.

### Fixed

- **The LICENSE notice says version 3 only**, as the manifest and the README always did. It had the "or any later
  version" wording.
- **The documents and comments that named the copies, the old limits or kimiya 2.0.x**: the README, SECURITY.md,
  CONTRIBUTING.md, CLAUDE.md, the guides, the ADRs, `docs/architecture/001`. SECURITY.md also named a global counter in
  the printer; the library writes no global now.
- **The epidemiology row count** in `scripts/oracle/README.md`: 2,927.
- **Probe 8's trap 11** claimed that a builtin's f64 result compared directly is always an integer compare. It is only
  when the builtin's last argument is untyped; the probe shows that case now.

### Added

- **Eight golden rows** for `TwoStrainState` documents with a field the type doesn't have (numbers past the largest
  double and past 64 bits, a repeated key, a lone surrogate, bytes that are not UTF-8, a raw control byte), and tests of
  the integer and nesting limits at their edges (`tests/growth.tcyr`, 19 more checks). `tests/parity.tcyr` has 79,039 rows ok and 36 accepted; it had
  78,923 and 144, of which 111 were reader limits (now 3).
- **A rule in the fuzz harness for the u64s a reader accepts**: each must stand in the input as a decimal number with no
  minus sign. The old rule, a value below 2⁶³, was the limit that is gone. Two seed documents with negative counts join.

### Removed

- `src/mathx.cyr`, `src/mathx_data.cyr` and `src/fmtf.cyr`, with `scripts/vendor_mathx.py`, `scripts/vendor_fmtf.py` and
  their CI steps. The names in them were private (`_jvn_*`), as were `_jvn_max`, `_jvn_min`, `_jvn_clamp`,
  `_jvn_is_nan`, `_jvn_u64_to_f64`, `_jvn_f64_to_u64`, `_jvn_u64_sat_add` and `_jvn_copy_words`.
- Seven upstream issues that are closed, moved to `docs/development/issues/archived/` with what closed each. Two stay
  open: the rest of the unsigned 64-bit functions (cyrius) and ODE integrators over a vector state (hisab).

### Performance

- **Every benchmark is faster than 2.0.3's, by 9 to 39 %, median 29 %**, 2.0.3 built by cyrius 6.7.18 against 2.1.0
  built by 6.7.24: for example `fva_core_17rxn` 4.85 → 3.26 ms, `gillespie_ssa_100` 19.8 → 14.4 µs, `hill_equation`
  266 → 174 ns (on a loaded machine; the best of 960 short batches each). The compiler does most of it. ganita's public
  functions cost 11 to 26 ns a call more than the copies would at the same compiler
  ([the record](docs/benchmarks-rust-v-cyrius.md)).
- **JSON: an f64's text takes about half the time**, 23.1 → 10.8 µs for random bits, 2.3 → 1.2 µs for a short decimal.

## [2.0.3] - 2026-12-08

A patch for bhava's Cyrius port, which consumes `[lib]` and re-pins this release (the sibling repairs of
2026-12-08). The correctly rounded primitives are re-vendored from kimiya 2.0.2 and pramana 2.0.2, which fixed at
the source what jivanu needed. The tables are kimiya 2.0.2's `const` literals, which a program stores once however
many libraries carry them, and which count as no static data. No API changes. Every call of a vendored primitive whose
arguments are no NaN gives 2.0.2's bits, on x86_64 ELF, PE and aarch64; what changes is what a signaling NaN gives.
The golden corpus gains bhava's 22 inputs, and three of its NaN rows are corrected.

### Changed

- **kimiya 2.0.2 and pramana 2.0.2, re-vendored** (`src/mathx_data.cyr`, `src/mathx.cyr`;
  [ADR 006](docs/adr/006-correct-rounding-and-accuracy-bounds.md)'s 2.0.3 amendment).
  - The four tables (`_JVN_KM_CR_EXP_T`, `_JVN_KM_CR_EXP_ACC`, `_JVN_KM_CR_LN_T`, `_JVN_KM_CR_LN_ACC`: 33,512 bytes)
    are `const` string literals, each line kimiya's byte for byte with only its name renamed. The 28 scalars stay
    `var`s. A table is read as `load64(T + o)`, with no `&`.
  - Static data on x86_64 ELF (`.bss`, cyrius 6.7.18): a program that includes only `dist/jivanu.cyr` and its stdlib
    leaves, 45,960 → 12,424 bytes (aarch64: 45,640 → 12,128); probe 6, which links `dist/jivanu-kimiya.cyr` and
    kimiya, 138,888 → 51,960 bytes.
    The literals live in the string section: probe 6's grew by 53,354 bytes, kimiya's ten tables once, because
    jivanu's four share kimiya's.
  - `scripts/vendor_mathx.py` takes the `const` items of kimiya's data file with its `var`s, copies each `const` line
    byte for byte, and pins the tags `2.0.2` of both (`OUTPUT_SHA256` updated). It refuses to write a file in which an
    `&` precedes a const table, which would not compile.
  - log1p is pramana 2.0.2's. kimiya's migration note lists one table read in jivanu's own code,
    `_jvn_pmn_log1p_td`; jivanu has none. That read is pramana's `_pmn_log1p_td`, which jivanu copies from pramana's
    tag: pramana 2.0.1's read `&_PMN_KM_CR_LN_ACC` (6 reads), the 2.0.1 array form, and pramana 2.0.2 reads the const
    itself. jivanu waited for that tag rather than edit pramana's text.
- **`[deps.kimiya]` is kimiya 2.0.2** (`[lib.kimiya]`). `lib/kimiya.cyr` is its `dist/kimiya.cyr`, and `cyrius.lock`
  changes only in kimiya's commit and hash. Its public functions are unchanged: probe 6's 2,018 lines are 2.0.2's.
- **Probe 6 is held to the no-warning rule** (`scripts/probes/run.sh`). It had been allowed the 128 KiB static-data
  advisory, which no build reaches now. `scripts/check_logs.py`'s `--allow` stays, unused.
  [`docs/architecture/001`](docs/architecture/001-the-static-data-advisory-and-kimiya.md) is rewritten with the
  measurements. The separate kimiya parity harness stays, so `tests/parity.tcyr` remains a plain `[lib]` build.
- **bhava is a Cyrius consumer.** bhava's port of its Rust crate 2.1.0 (shipping as 3.0.0 and 3.1.0) declares
  `[lib]` at tag `2.0.2` under its optional feature `microbiology` and calls `jvn_r_naught`,
  `jvn_herd_immunity_threshold`, `jvn_cardinal_temperature` and `jvn_emax_model`. CLAUDE.md, the README, the port
  plan's Dependents row, `state.md` and the migration guide said no Cyrius consumer existed. kiran stays a Rust
  consumer.

### Fixed

- **A signaling NaN argument gives a quiet NaN** in exp, expm1, ln and pow (kimiya 2.0.2) and log1p (pramana 2.0.2).
  Each NaN branch returns `x + x`, or `x + y` for pow: the NaN quieted, its sign and payload kept, as glibc's libm
  does (IEEE 754-2019 §6.2). `pow(sNaN, ±0)` and `pow(+1, sNaN)` are a quiet NaN, not 1; §9.2.1 gives 1 for a quiet
  NaN only.
  - Where both of pow's operands are NaN, the target picks the payload: x86 keeps the first operand, aarch64 the first
    signaling one. 2.0.2 returned the first on both.
  - No public function passes pow a signaling NaN: each validates the exponent, and the base it computes is already
    quiet. A public result therefore changes, if at all, only in a NaN's quiet bit.
  - Measured with a seeded probe of 12 million calls (both of pow's argument orders; raw bit patterns, NaN, ±∞ and
    subnormals included) on 2.0.2's code and 2.0.3's, on x86_64 ELF, PE and aarch64. Every call whose arguments are
    no NaN gives 2.0.2's bits. Up to a NaN's bits, every result is 2.0.2's but 18, each a `pow(sNaN, ±0)` or a
    `pow(+1, sNaN)`.
- **The oracle's pow on a signaling NaN** (`scripts/oracle/mpfr.py`, and `validate.py`'s own model independently).
  MPFR has no signaling NaN, so its `pow(NaN, 0) = 1` had put 1 in three `math` rows, `powf(sNaN, +0)`,
  `powf(sNaN, −0)` and `powf(+1, sNaN)`, which the re-vendored pow fails. They are NaN now, the value glibc's pow,
  which Rust's `powf` calls, gives. `math.tsv`'s digest changes; its row count does not.

### Added

- **bhava's call shapes as golden rows** (port plan step 14, closed). The 22 inputs of the Rust bhava 2.1.0's
  microbiology bridge (its doc and test calls) are rows of their own after each function's edges:
  `r_naught` 3, `herd_immunity_threshold` 7, `cardinal_temperature` 6 and `emax_model` 6, the refusals among them
  (`scripts/oracle/emit/m_growth.py`'s `BHAVA`). That is 21 new rows: `herd_immunity_threshold(3)` was an edge
  already. Each equals the bits the sibling survey measured. The seeded ranges, the edges and the special values
  already reached every path these inputs take; the rows pin the exact values. The digests of `epidemiology.tsv`,
  `growth.tsv` and `metabolism.tsv` change, and `tests/parity.tcyr` replays 78,923 rows (was 78,902).

### Performance

- No change. Only NaN branches and the tables' form changed; a table read is the same load from a constant address.
  Interleaved A/B runs of `cyrius bench` on 2.0.2's tree and 2.0.3's (an unpinned host at load average 10–13) agree
  within the noise: growth/exponential 78 → 69 ns, metabolism/hill 194 → 197 ns, pharmacokinetics/iv_bolus
  77 → 80 ns, oral_tmax 89 → 86 ns, bridge/iv_time_kill 30.4 → 29.5 µs.

### Migration (bhava, re-pinning)

- `[deps.jivanu]` `tag = "2.0.3"`. At cyrius 6.7.18 `cyrius deps` keeps a dependency's old commit pin while
  `cyrius.lock` holds it, and adds the new one beside it ("cyrius.lock keeps kimiya@2.0.1's pin … fail-closed; delete
  cyrius.lock to re-pin", when this release moved `[deps.kimiya]`). Delete `cyrius.lock`, run `cyrius deps` with the
  features you lock with, check that the new lock differs only in jivanu's commit and `lib/jivanu.cyr`'s hash, and
  that `cyrius deps --locked` passes.
- Nothing in bhava's code changes for jivanu: the four functions keep their names, signatures and every non-NaN bit
  (their NaN inputs are refused, as before).
- The static-data saving is shared only with copies made from the same kimiya 2.0.2 text: bhava's own vendored
  tables, re-vendored from kimiya 2.0.2, then share these bytes too.

## [2.0.2] - 2026-12-03

The first 2.0.x upkeep release. The library is unchanged: no API, no value and no generated source differs from 2.0.1
(the bundles' headers carry the new version). What changed is how jivanu is checked. The reference no longer needs the
Rust crate's source, which has left the tree, and CI runs current actions.

### Removed

- **`rust-old/`**, the frozen Rust 1.1.0 crate and the hisab 1.4.0 and kimiya 1.2.0 text it called, deleted by the
  maintainer after the port (`b8ce9b2`).
  - The crate stays on crates.io and at the tag `1.1.0`, and the whole of `rust-old/` at commit `3425fc7`.
  - A comment, generated header or record that cites `rust-old/<path>` names that file as it stood there.

### Changed

- **The reference without `rust-old/`** ([ADR 008](docs/adr/008-the-reference-without-rust-old.md); amends ADR 004).
  - What the tooling read from the Rust text is now recorded as data in `scripts/oracle/spec_facts.txt`: 126 facts
    (constants, enum variants, struct fields and types, tables, error messages, the serde shapes, the API surface,
    the test names, and the drift guards' results), written by `scripts/oracle/spec.py`. They are answers, not Rust
    text.
  - Every reader replays them. `JIVANU_SPEC=check` and `freeze` re-read the source, and now need `rust-old/`
    restored from `3425fc7`.
  - `validate.py`'s own readings are recorded apart from `gen.py`'s, so the two models stay independent.
  - Surface parity and the Rust-test ledger become frozen checks: every public Rust item keeps its `jvn_` name (API
    stability), and every Rust test keeps its port.
  - Proven before the deletion: the full gates passed on a committed copy of the tree without `rust-old/`. The corpus
    regenerated with every digest as recorded, `validate.py` printed the same report, and the probes, surface parity
    and the ledger passed.
- **CLAUDE.md and the docs** describe the tree without `rust-old/`. The rule against editing it becomes one against
  editing `spec_facts.txt` by hand. The README, CONTRIBUTING, SECURITY, the getting-started guide, the oracle's
  README, the ledger, `state.md` and the roadmap follow, and `.gitignore` drops its `rust-old/` lines.
- **CI:** `actions/checkout` and `softprops/action-gh-release` are re-pinned, by commit, to releases that run on Node
  24: checkout v7.0.1 (from v4) and action-gh-release v3.0.4 (from v2). GitHub had warned that the Node 20 actions
  were being forced onto Node 24. The artifact actions already ran on Node 24. This release is the first to run
  action-gh-release v3.

## [2.0.1] - 2026-12-03

2.0.1 is the P(-1) audit of 2.0.0 ([record](docs/development/audit-2.0.1.md)). It changes no golden value and no
function's signature; the one call whose behaviour is new crashed before (`jvn_reverse_complement` with `out` = 0).

### Added

- **genetics:** `jvn_reverse_complement` with `out` = 0 checks the bases and counts, `Ok(n)`, as `jvn_translate_orf`
  does (audit M6, decision D2). 2.0.0 stored through address 0.

### Changed

- **CI runs the local gates' full content** (D4): the whole suite on aarch64 and PE, a job that compares the four runs
  line for line, the generated tables on three targets, coverage (`--min 80`), `cyrius audit` and `gen.py --check`.
- **One rule for both CI and the gates.** They read their logs with one script, `scripts/check_logs.py`: any
  `warning:` line fails any compile, `lib/` included (T2, T3, T7). Lint and docs are read by exit status.
  In GitHub Actions the script also prints each failure as an error annotation, which the public API shows without
  the job log's admin rights. Both name the test files in sorted order (`cyrius test tests/*.tcyr`), so every
  target's log lists them alike: `cyrius test` alone follows the directory's listing order, which is the filesystem's.
- **The include audit** vets the two bundles, not the scaffold `src/main.cyr`, which includes nothing (T5).
- **The release assets** are the bundles with their `.deps` sidecars, the source tarball and `SHA256SUMS`. The
  scaffold binary is no longer an asset (D3).
- **After `gen.py --write`** the whole tree is compared, so no list of generated files is kept by hand (T9).
- **Documentation** (audit part 3):
  - the docs now say what the code does where they left it out or overstated it: the counting pass of
    `jvn_gillespie_birth_death` is unbounded (Rust's supercritical warning); which buffers must not overlap; what
    `out` holds after a run fails part way; when the simulators' `BufferTooSmall` comes; the refusals of negative
    lengths;
  - ADR 005 rows 4, 14 and 17, and ADR 007's reader limits (a repeated key, an integer `-0`), with the migration
    guide;
  - the roadmap's 2.1.x candidates from the external research, each with its source.
- **Tests** (audit part 2):
  - a contract test for each fix above, each failing on 2.0.0;
  - `tests/json_oom.cyr`, which runs the JSON codecs of all 34 serde types on an allocator that fails at each
    allocation in turn (T11);
  - oral time-kill's `BufferTooSmall`, and out-of-range enum names, writers and properties in taxonomy, biofilm and
    metabolism.

### Fixed

- **A negative capacity is short** (audit E1). Four capacity checks compared unsigned, so a negative `cap` read as
  about 2⁶⁴ and passed, and the curve was written past the caller's buffer. They are now signed:
  - the SIR and SEIR trajectories, Euler and RK4;
  - `jvn_iv_time_kill` and `jvn_oral_time_kill`;
  - the RK4 trajectory helper.
- **Negative counts are refused**:
  - the n-strain competition step and its RK4 twin, which returned `Ok(n)` with `n < 0` (audit G2);
  - `jvn_multi_species_chemostat`, which returned `Ok(0)` with R* = `f64::MAX` (audit G3).
- **metabolism:** FVA no longer zeroes its work vectors (m + 3n words) before finding its LP region refused (audit M2).
- **Size arithmetic that could wrap** (audit F4, F5):
  - the LP region's allocator now bounds a size before rounding it;
  - the JSON writers' reserve refuses a size whose sum with the builder's length wraps (lib/str.cyr's `_sb_grow_a`
    would report success without growing; drafted upstream);
  - the string and f64-array writers bound their count before multiplying it.

- **The verification** (audit part 1). A golden row that no Cyrius code replays ("pending"), or a class-C row with no
  bound ("measured"), failed nothing. Both now fail the parity harness, and `tests/parity.expected` pins the two
  harnesses' summary lines, module and row counts included, on every target (T1).
- **The probe runner** (`scripts/probes/run.sh`):
  - it could rerun a stale aarch64 or PE binary after a failed build;
  - it ignored p6's exit statuses, so two empty outputs compared equal;
  - it passed p8's exponent trap on any build failure (T4).
- **The release workflow** could ship a placeholder changelog or miss an asset without failing, and never asserted the
  installed toolchain version (T8).
- **The vendored-code checks** passed as "unverified" wherever the sibling repositories are absent, which is always
  the case in CI. They now compare the recorded sha256 (T6).
- **The statistical and closed-form checks** could pass vacuously: with no histogram row, at 0 degrees of freedom, or
  with no value in the reference's domain (T10).

### Performance

Bit-identical speed-ups (audit part 4; every golden row unchanged). Each figure is the best of six runs per build on a
shared host, with 2.0.0's code run beside it; the [benchmark record](docs/benchmarks-rust-v-cyrius.md) has the method.

- **metabolism:** `from_reactions` finds metabolites through a hash table instead of scanning the names found so far:
  600 reactions, 3.47 ms → 583 µs (6.0×; M1).
- **genetics:** `translate_orf` decodes each codon once: 1.78 → 1.12 µs at 324 bp (M3). On an error its `out` now
  holds the residues before it (unspecified).
- **epidemiology:** the Euler trajectories check the rates and dt once and the state at each step: SIR 1,000 steps
  52.6 → 37.8 µs, SEIR 66.3 → 51.5 µs (E2).
- **Copies by word, not byte** (the stdlib `memcpy` is a byte loop; S3):
  - the SEIR and SIRS RK4 steps: 467 → 369 ns and 408 → 348 ns;
  - Gillespie's SSA: 12.84 → 12.06 µs at 100;
  - tau-leaping: 5.58 → 5.33 µs.
- **rng:** `ln k!` reads a generated 0.5·ln(2π), no longer a correctly rounded `ln` per call: a Poisson draw at λ = 100
  300 → 273 ns (F1).
- **Loop-invariant hoists:**
  - the checkerboard, 8 × 8: 505 → 460 ns (E5);
  - the n-strain RK4 step: 1.17 → 1.12 µs (G7).
- Six port-only benchmarks, marked "(port)", time code Rust never benchmarked.

### Security

- **stochastic: an out-of-bounds write on absurd counts** (audit S1). `jvn_gillespie_ssa` and `jvn_tau_leaping`
  checked their scratch with `work_cap < n_reactions + n_species` (tau: `2·n_reactions + n_species`). That sum wraps
  for `n_species` near 2⁶³, so the check passed and the run wrote trajectory rows outside `out`. The checks are now
  written so they can't wrap, and so is `jvn_n_strain_competition_step_rk4`'s `work_cap < 6·n`.

## [2.0.0] - 2026-12-03

jivanu 2.0.0 is the Cyrius port of the Rust crate 1.1.0 ([port plan](docs/development/jivanu-port-plan.md)). Every Rust
module, public function (118 of 118), test (393 of 393, with the doc test and the example) and benchmark (27 of 27)
has a Cyrius counterpart. The golden corpus — about 80,000 rows, each the Rust source's algorithm evaluated accurately
(binary64 with correctly rounded primitives, MPFR; [ADR 004](docs/adr/004-cyrius-port-accuracy-reference.md)) and
checked by a second, independent model — is matched by the port on x86_64 ELF, PE and aarch64. The Rust crate stays on
crates.io at 1.1.0, frozen in `rust-old/` as the functional spec.

### Breaking

- **The library is Cyrius.** Rust consumers (bhava, kiran) stay on 1.1.0. Cyrius consumers declare jivanu
  (`[deps.jivanu]`) with a profile's bundle: `dist/jivanu.cyr`, or `dist/jivanu-kimiya.cyr` beside kimiya 2.0.1. Names
  carry `jvn_`; errors are `JVN_ERR_*` codes in a value-form `Result`; wide results fill the caller's record and `Vec`
  results a caller buffer; JSON stays serde_json's byte for byte. [ADR 005](docs/adr/005-port-api-divergences.md) lists
  every difference, and the [migration guide](docs/guides/migration-2.0.md) maps the API.
- **Transcendentals are correctly rounded** ([ADR 006](docs/adr/006-correct-rounding-and-accuracy-bounds.md)): a result
  can differ from 1.1.0's in its last bit wherever glibc misrounds, and is the same on every target. The seeded
  streams are 1.1.0's.
- **Features are profiles.** `hisab`'s RK4 is the `jvn_*_rk4` twin of each of its eight functions, in every bundle;
  `kimiya` and `full` are the `[lib.kimiya]` profile.

### Removed

- The deprecated `logging` and `pramana` features, no-ops since 1.1.0 (ADR 005 row 8).

### Changed

The port, milestone by milestone:

- **jivanu is ported to Cyrius**; the plan of record is
  [`docs/development/jivanu-port-plan.md`](docs/development/jivanu-port-plan.md), its decisions in
  [ADR 004](docs/adr/004-cyrius-port-accuracy-reference.md) and ADRs 005–007. The Rust crate 1.1.0 is frozen in
  `rust-old/` as the functional spec (read as text, never run), with the hisab 1.4.0 and kimiya 1.2.0 source it
  called in `rust-old/spec/`. M0 part 1: the `cyrius port` scaffold on Cyrius 6.7.18, with `CLAUDE.md`, the
  roadmap, `state.md` and the ADR index restored.
- M0 part 2: the manifest (kimiya 2.0.1 as the optional dependency of `[lib.kimiya]`, feature `chemistry`) and a
  Cyrius CI with no Rust in it; the math check (`scripts/probes/p0_math.cyr`, `docs/development/port-parity.md` §0);
  the reference tooling (`scripts/oracle/`): the golden corpus written from MPFR and checked row by row against an
  independent model on Python's decimal module, generated in CI and never committed, its digests committed.
- M0 part 3: the constants and genetics tables generated into `src/` (checked against the spec and compiled on three
  targets), the `[lib]` and `[lib.kimiya]` bundles, the parity harness (`tests/parity.tcyr`) and `scripts/gates.sh`:
  the same parity result on x86_64 ELF, PE and aarch64.
- M0 part 4 (M0 done): the probes (`scripts/probes/run.sh`, gated in CI) — u64 streams on three targets, Poisson
  branch flips (none in 5·10⁷ draws), the simplex against exact rational arithmetic, callbacks and trajectory buffers
  without heap growth, the kimiya 2.0.1 bundle against kimiya 1.2.0's formulas — and eight upstream issue drafts.
- M1 part 1: the error codes and validators (`src/error.cyr`); correctly rounded exp, expm1, ln, pow and log1p,
  vendored from kimiya 2.0.1 and pramana 2.0.1 (`src/mathx.cyr`; every class-C golden row at 0 ulp on three
  targets); Rust's f64 and u64 semantics (`src/f64.cyr`, `src/u64.cyr`).
- M1 part 2: the seeded generator and Poisson samplers (`src/rng.cyr`; every golden draw reproduced) and hisab
  1.4.0's RK4 over a system (`src/numerics.cyr`; 1,245 golden rows on jivanu's right-hand sides at 0 ulp).
- M1 part 3 (M1 done): JSON byte-identical to serde_json ([ADR 007](docs/adr/007-serde-compatible-json.md) and its
  amendment) — the shortest-digit printer vendored from impetus 2.0.0 (`src/fmtf.cyr`, the same code as rasayan's),
  the writer and reader helpers (`src/json.cyr`, readers on bayan), and `JivanuError`'s codec
  (`jvn_error_to_json` / `jvn_error_from_json`; ADR 005 row 11). A golden `json.tsv` of 31,404 rows checked by two
  independent Python models, probe 7 (1,155 documents of all 34 serde types, identical on three targets), a fuzz
  harness for the readers, error.rs's two serde tests; surface parity and the Rust-test ledger
  (`docs/development/rust-test-ledger.md`) gated in `scripts/gates.sh` and CI.
- M2 part 1a: growth.rs's closed forms (`src/growth.cyr`) — the growth laws, Monod, the chemostat, Baranyi–Roberts,
  Gompertz, Ratkowsky and the cardinal models, maintenance, Tilman's R* and cross-feeding — and GrowthPhase with its
  JSON codec (`src/growth_data.cyr`, generated). A golden `growth.tsv` of 4,041 rows checked by two models, every row
  at 0 ulp on three targets; 45 of growth's Rust tests and lib.rs's doc example ported. Tuple results and slice
  arguments are ADR 005 row 12. The first benchmarks against the Rust record (`docs/benchmarks-rust-v-cyrius.md`).
- M2 part 1b: the rest of growth.rs — competition_outcome, competition_step and n_strain_competition_step with their
  `_rk4` twins (Rust's `hisab` build), gillespie_birth_death into a caller buffer, the TwoStrainState,
  CompetitionParams and GillespieEvent structs and the codecs of those and of CompetitionOutcome. growth.tsv grows to
  5,671 rows, every one at 0 ulp on three targets; all 64 of growth.rs's tests (each competition test on both
  integrators); surface parity 43 of 43 for growth. Struct arguments, the interaction matrix and the integrator's
  scratch extend ADR 005 row 12.
- M2 part 2: biofilm.rs (`src/biofilm.cyr`) — quorum sensing, diffusion through the matrix, the attachment rate and
  BiofilmStage with its JSON codec (`src/biofilm_data.cyr`, generated); 754 golden rows at 0 ulp on three targets;
  biofilm.rs's 8 tests and integration.rs's 2. The unit-enum codec and the data files' writer are now shared
  (`_jvn_enum_to_json_a` / `_jvn_enum_from_json_a`, `scripts/oracle/datafile.py`).
- M2 part 3 (M2 done): taxonomy.rs (`src/taxonomy.cyr`) — MicrobialProfile, the nine predicates and the JSON codecs
  of Domain, GramStain, CellShape, OxygenRequirement and MicrobialProfile (`src/taxonomy_data.cyr`, generated); 619
  golden rows on three targets; taxonomy.rs's 14 tests and integration.rs's 1. An enum value that is no variant is
  ADR 005 row 13.
- M3 part 1: lp.rs's dense two-phase simplex transcribed exactly (`src/lp.cyr`, crate-private): 1,103 golden problems
  bit for bit on three targets, checked against exact rational arithmetic within ADR 006's FBA bounds (worst objective
  error 6.9·10⁻¹⁵, worst residual 1.9·10⁻¹³); lp.rs's 7 tests, its random-LP test with its own helpers.
- M3 part 2a: metabolism.rs's kinetics and network (`src/metabolism.cyr`) — Michaelis–Menten, the competitive,
  uncompetitive and noncompetitive inhibitions, Lineweaver–Burk's point and line, Hill and Emax on the correctly
  rounded pow, the ATP yields, InhibitionType and FermentationType with their codecs (`src/metabolism_data.cyr`,
  generated), and Reaction and MetabolicNetwork as Cyrius structs with `from_reactions`, `net_production`,
  `is_steady_state`, `net_atp` and their JSON codecs. Names are byte ranges, the stoichiometric matrix one row-major
  buffer, the network's arrays on the caller's allocator; a ragged matrix in a JSON document is refused, and the
  writers refuse what no Rust value holds ([ADR 005](docs/adr/005-port-api-divergences.md) row 14). 6,775 golden
  rows checked by two models, replayed on three targets; 38 of metabolism.rs's 52 tests (FBA and FVA come with part
  2b), integration.rs's 4 and validation.rs's 4; three more benchmarks against the Rust record.
- M3 part 2b (M3 done): flux balance and flux variability analysis (`jvn_flux_balance_analysis`,
  `jvn_flux_variability_analysis`, each with an `_a` form taking the scratch allocator) on the transcribed simplex,
  and FbaResult with its JSON codec. FBA's fluxes and FVA's (min, max) pairs go into caller buffers; FVA's 2n + 1
  solves share one scratch block of a solve's worst case, so a call allocates twice, not once per solve
  ([ADR 005](docs/adr/005-port-api-divergences.md) row 14). 368 FBA and 135 FVA golden problems replayed bit for bit
  on three targets and checked against exact rational arithmetic: FVA's endpoints within 9.7·10⁻¹⁴, now
  [ADR 006](docs/adr/006-correct-rounding-and-accuracy-bounds.md)'s fixed bound (10⁻¹¹). metabolism.rs's 52 tests
  all ported; the FBA and FVA benchmarks against the Rust record.
- M4: genetics.rs (`src/genetics.cyr`) — mutation rate, Hardy–Weinberg, selection coefficient, GC content, reverse
  complement, ORF translation and protein weight on bytes, the codon functions and codon degeneracy, AminoAcid's
  properties and the JSON codecs of AminoAcid, ChargeClass and GeneTransferMechanism. Sequences are byte ranges and
  their results go into caller buffers; a char is its Unicode scalar value; the character the Rust error message named
  is `jvn_dna_invalid_char`'s answer ([ADR 005](docs/adr/005-port-api-divergences.md) row 15; row 13 covers
  AminoAcid's out-of-range values). `src/genetics_data.cyr` writes its enums as `enum` blocks and adds the generated
  codon-degeneracy and base-index tables. 2,628 golden rows checked by two models and replayed on three targets;
  genetics.rs's 59 tests, integration.rs's 4 and validation.rs's 4.
- M5 part 1: epidemiology.rs (`src/epidemiology.cyr`) — R₀, herd immunity, case fatality, effective R and critical
  vaccination coverage; the SIR, SEIR and SIRS steps and the SIR and SEIR trajectories in Rust's default Euler with
  `_rk4` twins for its `hisab` build ([ADR 005](docs/adr/005-port-api-divergences.md) row 2); the JSON codecs of
  SirState, SeirState, SeirParams, SirsState and SirsParams. Trajectories go into caller arrays. 2,918 golden rows
  checked by two models and replayed on three targets; the first ODE accuracy reference
  ([ADR 006](docs/adr/006-correct-rounding-and-accuracy-bounds.md)): Euler's observed order 0.93–0.99 and RK4's
  3.88–3.98 against a 50-digit solution. epidemiology.rs's 31 tests (each on both integrators), integration.rs's 3
  and validation.rs's 4.
- M5 part 2: pharmacokinetics.rs (`src/pharmacokinetics.cyr`) — half-life and the elimination rate, the IV bolus,
  the oral one-compartment form (its exp_m1 switch and the k_a = k_e limit), oral Tmax and Cmax, the trapezoidal and
  IV-bolus AUCs, the two-compartment step in Rust's default Euler with an `_rk4` twin
  ([ADR 005](docs/adr/005-port-api-divergences.md) row 2), plasma_concentration, and the JSON codecs of
  TwoCompartmentState and TwoCompartmentParams. 2,893 golden rows checked by two models and replayed on three targets;
  the step's local order against the exact biexponential solution
  ([ADR 006](docs/adr/006-correct-rounding-and-accuracy-bounds.md)): Euler 1.89–1.99, RK4 4.95–4.99.
  pharmacokinetics.rs's 29 tests, integration.rs's 2 and validation.rs's 2. The test-only
  `tests/parity_systems.cyr` is gone: every right-hand side the RK4 rows use is now its module's.
- M5 part 3: resistance.rs (`src/resistance.cyr`) — the kill curve and the Bliss combination kill curve, the
  resistance transfer rate, the FIC index, its EUCAST/CLSI classes and `fic_interaction` (the class as `Ok`, the index
  in `out[0]`), the checkerboard (each series as pointer and count, the grid row-major into a caller buffer), and the
  JSON codecs of AntibioticClass, DrugInteraction and CheckerboardResult; a document whose FIC grid is ragged is
  refused by the reader ([ADR 005](docs/adr/005-port-api-divergences.md) row 16). 2,019 golden rows checked by two
  models and replayed on three targets; resistance.rs's 21 tests, integration.rs's 2 and validation.rs's 1.
- M5 part 4 (M5 done): [ADR 006](docs/adr/006-correct-rounding-and-accuracy-bounds.md)'s closed-form accuracy
  reference (`scripts/oracle/closed_forms.py`, run by `validate.py`). Every golden value of the 47 closed forms of
  M2–M5 (13,348) is set against its formula evaluated exactly (fractions, or `decimal` at adaptive precision); its
  error in ulp, over 1 + κ + A (the condition number plus the source form's own amplification), is within a fixed
  bound per function, and the four single divisions are correctly rounded. It finds that logistic_growth and
  baranyi_roberts lose up to 1.4·10⁵ ulp when n₀ > K, a cancellation in the 1.x formula that the port transcribes
  (a 2.1.x candidate on the roadmap).
- M6 part 1: stochastic.rs (`src/stochastic.cyr`) — Gillespie's direct method and tau-leaping on a reaction network,
  the propensity a callback with a context (called once per event or leap, nothing allocated), the trajectory as rows in
  a caller buffer, and the JSON codecs of StochasticReaction and StochasticState
  ([ADR 005](docs/adr/005-port-api-divergences.md) rows 3, 4 and 17). 549 golden rows (148 SSA and 75 tau-leaping
  runs, including the selection's `rposition` fallback and λ = +∞ draws) checked by two models and replayed on three
  targets; stochastic.rs's 17 tests.
- M6 part 2 (M6 done): [ADR 006](docs/adr/006-correct-rounding-and-accuracy-bounds.md)'s sampler and SSA reference
  (`scripts/oracle/stats.py`, run by `validate.py`). Golden histograms of the Poisson samplers' draws (20,000 a λ, from
  0.5 to 10⁹) and of the SSA's and growth's Gillespie's final populations (2,000 runs each), reproduced by both models
  and replayed by the port, are set against their exact laws (Poisson, binomial, the Yule law, Kendall's birth–death
  law): every row's χ² p ≥ 10⁻³ and its moments' z-scores within ±4.
- M7 part 1: bridge.rs's 15 base bridges (`src/bridge.cyr`) — the IV and oral time-kill curves (the trapezoidal
  log-survival sum, points into a caller buffer), T>MIC, Cmax/MIC, AUC/MIC, the regrowth time, the dose for a Cmax/MIC
  target, multi-dose superposition, the steady-state trough, diffusion-limited biofilm growth, the biofilm stage
  factors and kill curve, the post-antibiotic effect and the time-kill ODE step — with TimeKillPoint's and
  OralTimeKillParams' JSON codecs (`src/bridge_data.cyr`, generated, holds the stage tables from the source's `match`
  arms). A golden `bridge.tsv` of 3,357 rows, every value at 0 ulp on three targets; bridge.rs's 31 base tests and
  validation.rs's PK/PD test. The buffer, the Option and the stage values are
  [ADR 005](docs/adr/005-port-api-divergences.md) row 18. ADR 006 adds bridge's 11 closed forms (every value within
  its bound) and the time-kill trapezoid's observed order (2.000), and records that `steady_state_trough` cancels for
  small k_e·τ. The four kimiya bridges follow in part 2.
- M7 part 2 (M7 done): the four kimiya bridges in `src/bridge_kimiya.cyr`, the `[lib.kimiya]` bundle's addition —
  `arrhenius_growth_modifier`, `h_concentration_to_growth_modifier`, `temperature_adjusted_michaelis_menten` and
  `chemical_half_life_to_pk` — on kimiya 2.0.1's `arrhenius_rate`, `ph_from_h_concentration` and
  `half_life_first_order`, a kimiya refusal mapped to `JVN_ERR_COMPUTATION_ERROR` as Rust's `map_err`
  ([ADR 005](docs/adr/005-port-api-divergences.md) row 10). A golden `bridge_kimiya.tsv` of 1,064 rows against kimiya
  1.2.0's formulas, replayed at 0 ulp on three targets by a second harness that links kimiya
  (`tests/parity_kimiya.tcyr`: a program holding both bundles in full passes the compiler's static-data advisory);
  bridge.rs's 6 kimiya tests, so every one of the spec's 393 tests is ported. ADR 006 adds the four closed forms and
  records that the Arrhenius ratio of two exponentials gives 0 or NaN where its exponents leave binary64's range.
- M8 part 1: the example, `docs/examples/basic.cyr` — `examples/basic.rs` in Cyrius on the `[lib]` bundle — with its
  output `docs/examples/basic.expected` written by `gen.py` from the golden models; the gates and CI compare the two
  byte for byte on x86_64 ELF, aarch64 and PE.
- M8 part 2: the documents for Cyrius — the [migration guide](docs/guides/migration-2.0.md) from ADR 005's rows (the
  consumer's `[deps.jivanu]`, checked on a scratch consumer of each profile), the README, the getting-started guide,
  CONTRIBUTING and SECURITY; the first architecture note (the compiler's static-data advisory with kimiya); the
  benchmark record's summary (27 of 27, median 5.7× Rust's time).
- M8 part 3 (M8 done): `VERSION` 2.0.0; the release workflow installs the toolchain through CI's own step, resolves
  with `cyrius deps --locked` and checks the bundles; every step rehearsed on a clean tagged copy with the toolchain
  the installer gives CI.

### Fixed

- The bridge/iv_time_kill_100 benchmark (M7 part 1) held its buffer in an untyped variable, so `buf + 100` stepped 100
  bytes, not 100 points, and the compiler warned; CI's bench job failed on the warning while `scripts/gates.sh`, which
  did not count bench warnings, passed. The buffer is typed, and the gates now fail on any bench or fuzz warning line,
  as CI does.
- CI's test jobs failed after every test passed (since M7 part 2): the parity-summary check's `$(… | grep -vc …)`
  exits 1 when it counts 0, which the step's `bash -e -o pipefail` turned into a silent failure. The counting greps end
  `|| true`; the step was replayed under the same shell options, clean and failing.
- CI's "generated sources current" step diffed 2 of the generated data files (`src/constants.cyr`,
  `src/genetics_data.cyr`); it now diffs every one (8 at M5 part 2), so a stale `src/growth_data.cyr`,
  `biofilm_data.cyr`, `taxonomy_data.cyr`, `metabolism_data.cyr`, `epidemiology_data.cyr` or
  `pharmacokinetics_data.cyr` fails CI.

### Performance

- genetics' sequence loops look each base up in a generated 256-entry table instead of calling two case and base
  tests per byte: genetics/gc_content_32bp 186 → 78 ns, translate_codon_to_aa 26 → 11 ns, reverse_complement_32bp
  405 → 155 ns, translate_orf_324bp 5.5 → 1.69 µs (Rust 1.1.0: 34, 3.8, 63 and 365 ns), every result unchanged.
- The simplex's pivot (`src/lp.cyr`) updates each tableau row through a walking row pointer, one expression per
  element, with the same operations in the same order (all 1,103 lp and every FBA/FVA golden row unchanged):
  metabolism/fba_core_17rxn 98 → 71 µs and fva_core_17rxn 4.1 → 2.7 ms (Rust 1.1.0: 5.15 µs and 195 µs).
- The error validators are branch-free, so the compiler inlines them: growth/monod_kinetics 40 → 17 ns and
  growth/exponential_growth 95 → 67 ns (Rust 1.1.0: 4.16 ns and 7.11 ns), every result unchanged.


## [1.1.0] - 2026-11-20

Toolchain and dependency refresh plus a P(-1) audit: correctness repairs,
panic hardening, and optimizations. Most changes fix wrong results; see the
**Changed** and **Fixed** sections for differences in numeric output.

### Changed

- **MSRV raised to Rust 1.100** (from 1.89); edition 2024. Lets the resolver
  pick the latest dependency releases.
- Removed `rust-toolchain.toml`. Its `channel = "stable"` overrode the
  toolchain pinned by CI jobs, so the MSRV, build, and publish jobs ran on
  whatever stable the runner image shipped instead of the version requested.
- Dependencies: `hisab` 1.4, `kimiya` 1.2, `serde` 1.0.229, `thiserror` 2.0.21;
  dev: `criterion` 0.8.2, `serde_json` 1.0.154.
- Removed unused dependencies `tracing`, `tracing-subscriber`, and `pramana`
  (no code used them). The `logging` and `pramana` features remain as
  **deprecated no-ops** so existing feature lists keep compiling.
- `metabolism::flux_balance_analysis` now solves the linear program exactly
  with a dense two-phase simplex (Dantzig pricing, Bland anti-cycling). The
  previous gradient/projection heuristic could return infeasible or
  suboptimal fluxes. Infinite bounds are supported; an unbounded objective
  returns an error. As in standard FBA, every metabolite is balanced, so
  model uptake/secretion with exchange reactions.
- `metabolism::flux_variability_analysis` now solves a min and a max LP per
  reaction subject to `c·v ≥ Z − (1 − fraction)·|Z|`. `fraction` was
  previously ignored and the ranges were not computed from the LP.
- `pharmacokinetics::oral_concentration`, `oral_tmax`, `oral_cmax` accept
  `k_a == k_e` (exact limit) and use cancellation-free forms that stay
  accurate when the rates are close and for flip-flop kinetics at long times.
- `bridge::iv_time_kill` / `oral_time_kill`: survival is exactly 1 at `t = 0`
  and accumulates by the trapezoidal rule on the log-survival rate.
  Previously a full step of killing was applied at `t = 0`.
- `metabolism::hill_equation` / `emax_model` use the overflow-safe form
  `1 / (1 + (K/S)^n)` (one `powf` instead of two; no `inf/inf = NaN`).
- `stochastic::tau_leaping` Poisson draws use Hörmann's PTRS for `λ ≥ 30`
  (exact, constant time). Knuth's method saturated near 745 for large `λ`
  and cost O(λ). Seeded trajectories with `λ < 30` are unchanged; those with
  larger `λ` differ from 1.0. Firings within a leap are applied in one batch.
- `stochastic::gillespie_ssa` uses a strict cumulative comparison, so a
  zero-propensity reaction can never fire.
- All seeded simulators share one internal RNG; its stream is pinned by a test
  against the original generator.
- `growth::n_strain_competition_step` no longer clones its parameters every
  step; `MetabolicNetwork::from_reactions` builds the matrix in one pass.
- `genetics::gc_content`, `translate_orf`, and `reverse_complement` work on
  bytes, and their errors name the offending character.

### Performance

Criterion medians, 1.0.0 code vs 1.1.0, on the same machine (`benchmarks.md`):

| Benchmark | 1.0.0 | 1.1.0 | Change |
|-----------|-------|-------|--------|
| `metabolism/fba_core_17rxn` | 3.93 ms | 5.15 µs | ~760× faster (and now exact) |
| `metabolism/fva_core_17rxn` | 3.94 ms | 195 µs | ~20× faster (and now exact) |
| `stochastic/tau_leaping_1e6_pop` | 34.1 µs | 818 ns | ~42× faster (and no longer capped) |
| `metabolism/hill_equation` | 32.5 ns | 18.6 ns | −43% |
| `growth/n_strain_step_5` | 286 ns | 195 ns | −32% |
| `growth/gillespie_birth_death_100` | 1.19 µs | 813 ns | −32% |
| `metabolism/net_production` | 25.9 ns | 19.3 ns | −25% |
| `bridge/multi_dose_concentration_30` | 60.1 ns | 47.5 ns | −21% |
| `genetics/gc_content_32bp` | 41.7 ns | 34.0 ns | −18% |
| `pharmacokinetics/oral_concentration` | 21.6 ns | 18.8 ns | −13% |
| `stochastic/gillespie_ssa_100` | 2.39 µs | 2.51 µs | +5% (per-event propensity validation) |

Other benchmarks are within ±5%.

### Fixed

- `genetics::AminoAcid::Glycine.molecular_weight()` returned the monoisotopic
  mass (75.032 Da) while every other residue uses average mass; now 75.067 Da.
  Affects `protein_molecular_weight` for glycine-containing sequences.
- `genetics::translate_orf` panicked on non-ASCII input (byte-index slicing of
  `&str`); it now returns an error.
- `metabolism::flux_balance_analysis` panicked (inside `f64::clamp`) when a
  lower bound exceeded its upper bound or a bound was NaN; it now returns an error.
- `stochastic::gillespie_ssa` / `tau_leaping` panicked when the propensity
  function returned more values than reactions. They now return an error for
  wrong-length, negative, or non-finite propensities, and for reactions
  that reference a species index outside the state (previously silently ignored).
- `epidemiology::sir_trajectory` / `seir_trajectory` with `steps = 0` errored
  with `hisab` but not without; both now return the initial state.
- `growth::gompertz` produced NaN when `n_max == n0`; it now errors when `n_max <= n0`.
- `epidemiology::case_fatality_rate` rejects `deaths > cases`.
- `pharmacokinetics::auc_trapezoidal` rejects non-finite times and
  negative/non-finite concentrations (a NaN time silently yielded NaN).
- Trajectory functions return an error instead of overflowing on absurd step counts.
- `MetabolicNetwork` methods return an error instead of panicking when the
  public `s_matrix` field has an inconsistent shape.
- Documentation: `lineweaver_burk` claimed to return slope/intercept but
  returns plot coordinates (doc corrected; see `lineweaver_burk_line`);
  `regrowth_time`, `baranyi_roberts` (sharp-lag form), `checkerboard`
  (model grid), and `herd_immunity_threshold` (`R0 ≤ 1`) clarified.

### Added

- `metabolism::lineweaver_burk_line(v_max, k_m)` → `(slope, intercept)`.
- `PartialEq` on state, parameter, and result structs (`SirState`, `SeirState`,
  `SeirParams`, `SirsState`, `SirsParams`, `TwoStrainState`, `CompetitionParams`,
  `GillespieEvent`, `TwoCompartmentState`, `TwoCompartmentParams`,
  `TimeKillPoint`, `OralTimeKillParams`, `FbaResult`, `StochasticState`);
  `PartialEq + Eq` on `StochasticReaction`; `Copy + Eq + Hash` on
  `MicrobialProfile`; `Hash` on the taxonomy enums.
- Manifest lints: `unsafe_code = "forbid"`, `missing_docs = "warn"`, and
  `clippy::{unwrap_used, expect_used, panic} = "deny"`, which enforce
  panic-free library code (allowed in tests via `clippy.toml`).
- CI also runs the test suite with default and no-default features (the
  forward-Euler paths were previously untested in CI). GitHub Actions bumped
  (`checkout` v7, `codecov-action` v7, `action-gh-release` v3).
- 11 new benchmarks (FBA/FVA, tau-leaping at large populations, ORF
  translation, N-strain competition, SIR trajectory, Tmax, time-kill,
  multi-dose, Hill, SSA).
- 59 new tests (334 → 393), including a randomized cross-check of the simplex solver
  against brute-force vertex enumeration and analytic checks (SSA mean decay,
  SIR final-size relation, time-kill integral, Bateman agreement).

## [1.0.0] - 2026-03-31

### Added

#### Pharmacokinetics (new module)
- One-compartment IV bolus model (`iv_bolus_concentration`)
- One-compartment oral model with Bateman equation (`oral_concentration`)
- Tmax, Cmax calculation for oral dosing (`oral_tmax`, `oral_cmax`)
- AUC via trapezoidal rule and analytical IV bolus formula
- Two-compartment IV bolus model with RK4 integration (`two_compartment_step`)
- Half-life / elimination rate interconversion
- Plasma concentration helper

#### Epidemiology
- SIRS model with waning immunity and vaccination (`sirs_step`)
- Effective reproduction number with vaccination (`effective_r`)
- Critical vaccination coverage calculation
- SEIR trajectory function (parity with existing SIR trajectory)
- RK4 integration (hisab feature) for SIR, SEIR, and SIRS models
- Conservation tests verifying S+I+R drift < 1e-10 with RK4

#### Genetics
- `AminoAcid` enum — 20 standard amino acids + Stop
- Amino acid properties: molecular weight, one/three-letter codes, full name
- Biochemical properties: charge class, Kyte-Doolittle hydrophobicity, isoelectric point
- `translate_codon_to_aa` — returns `AminoAcid` (zero-alloc bytes-based)
- `codon_degeneracy` — verified sum to 64
- `ChargeClass` enum for side-chain classification
- `reverse_complement` — DNA reverse complement
- `translate_orf` — translate open reading frame to protein sequence
- `protein_molecular_weight` — estimate protein MW from sequence

#### Growth
- Two-strain Lotka-Volterra competition (`competition_step`, `competition_outcome`)
- N-strain generalized competition with interaction matrix (`n_strain_competition_step`)
- `CompetitionOutcome` enum (Coexistence, Strain1Wins, Strain2Wins, Unstable)
- RK4 integration (hisab feature) for competition ODE systems

#### Resistance
- Fractional Inhibitory Concentration index (`fic_index`, `classify_interaction`)
- Drug interaction classification (Synergy/Additive/Indifferent/Antagonism)
- Checkerboard assay model with isobologram grid
- Two-drug combination kill curve (Bliss independence model)

#### Metabolism
- Stoichiometric matrix representation (`Reaction`, `MetabolicNetwork`)
- Steady-state mass balance check (`is_steady_state`)
- Net metabolite production (`net_production` — S·v computation)
- Net ATP yield from flux distribution
- Uncompetitive enzyme inhibition
- Noncompetitive enzyme inhibition
- Hill equation / sigmoidal cooperative binding
- Emax pharmacodynamic model
- Flux balance analysis with iterative projection solver
- Flux variability analysis (FVA)

#### Growth (expanded)
- Baranyi-Roberts lag-phase growth model
- Gompertz growth model
- Ratkowsky square-root temperature model
- Cardinal temperature model (Rosso)
- Cardinal pH model (Rosso)
- Herbert-Pirt maintenance energy model and apparent yield
- Tilman R* resource competition and winner prediction
- Cross-feeding / syntrophy growth model
- Multi-species chemostat dynamics with competitive exclusion

#### Stochastic (new module)
- General Gillespie SSA for arbitrary reaction networks
- Tau-leaping approximate stochastic simulation
- Poisson-distributed event firing

#### Bridge (new module)
- PK-driven IV time-kill simulation (`iv_time_kill`)
- PK-driven oral time-kill simulation (`oral_time_kill`)
- PK/PD indices: T>MIC, Cmax/MIC, AUC/MIC
- Multi-dose IV bolus concentration with superposition
- Steady-state trough concentration
- Regrowth time prediction
- Dose calculation for target Cmax/MIC ratio
- Post-antibiotic effect (PAE) duration model
- Time-kill ODE (logistic growth + Emax killing)
- Biofilm-limited growth rate (diffusion + Monod)
- Biofilm stage growth modifiers and MIC multipliers
- Biofilm-adjusted kill curve
- Kimiya bridges (feature-gated): Arrhenius→growth modifier, pH→growth modifier,
  temperature-adjusted Michaelis-Menten, chemical half-life→PK

#### Taxonomy
- Domain trait queries (`is_eukaryotic`, `is_prokaryotic`)
- Gram stain properties (`has_outer_membrane`)
- Cell shape classification (`is_elongated`)
- Oxygen tolerance queries (`tolerates_oxygen`, `tolerates_anaerobic`)
- Microbial profile heuristics (`beta_lactam_susceptible`, `can_form_endospores`, `likely_motile`)

#### Validation
- 18 literature-validated tests with cited sources (Monod, Michaelis-Menten, measles/COVID herd immunity, gentamicin PK, Kyte-Doolittle, EUCAST FIC)

### Changed

- Epidemiology ODE integration refactored to use `hisab::num::rk4` when the
  `hisab` feature is enabled (4th-order accuracy, Neumaier-compensated
  accumulation). Forward Euler retained as fallback.
- `translate_codon` reimplemented as wrapper around `translate_codon_to_aa`
  (bytes-based, zero heap allocation)

## [0.1.0] - 2026-03-29

### Added

- Initial scaffold with all domain modules
- Full test suite with known-good reference values
- Criterion benchmarks
- CI/CD workflows
