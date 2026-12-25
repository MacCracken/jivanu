# jivanu Rust → Cyrius port plan

> **Plan of record** for porting jivanu to Cyrius. Rust **1.1.0** (tag `1.1.0` = `3261a0b`, published on crates.io)
> is the final Rust release and the **functional spec**: it says *what* to port — every module, function, constant,
> default, error, check order, branch and test. The **reference is accuracy**: every golden value is the source's
> algorithm evaluated in binary64 with correctly rounded primitives (MPFR) in the source's operation order, never
> what any implementation printed. **No Rust runs anywhere in the port's tooling** — not to generate, check or
> benchmark; `rust-old/` is read as text. The Cyrius port ships as **2.0.0**. **Everything ports.**
>
> The method is the one kimiya, rasayan and pramana finished with, adopted in its final form from M0 instead of
> being reached mid-port: rasayan's plan structure, parity harness and oracle layout; rasayan
> [ADR 0005](../../../rasayan/docs/adr/0005-accuracy-is-the-reference.md) and pramana
> [ADR 010](../../../pramana/docs/decisions/010-python-proof-rust-tooling-removed.md) (accuracy is the reference,
> Python + MPFR tooling, no Rust); pramana's uncommitted corpus; kimiya
> [ADR 0003](../../../kimiya/docs/adr/0003-transcribe-missing-hisab-routines.md) (transcribe the dependency routines
> the Cyrius libraries lack). The Rust → Cyrius mapping (§7) comes from the Cyrius 6.7.18 guide, stdlib and open
> issues, and the sibling ports' code.
>
> 🟡 **Status:** planned 2026-12-02. The maintainer **accepted P1–P12** (§0.2) the same day ("Accept all");
> [ADR 004](../adr/004-cyrius-port-accuracy-reference.md) records them, with ADRs 005–007. **M0 is done**
> (parts 1–4, steps 0–10, 2026-12-02); **M1 is done** (parts 1–3, 2026-12-02: errors, the correctly rounded
> primitives, Rust's f64 and u64 semantics, the RNG and samplers, hisab 1.4.0's RK4, JSON with probe 7, the ledgers);
> **M2 is done** (growth.rs, biofilm.rs, taxonomy.rs); **M3 is done** (the simplex; metabolism.rs's kinetics, network,
> FBA and FVA); **M4 is done** (genetics.rs); **M5 is done** (parts 1–4: epidemiology.rs, pharmacokinetics.rs,
> resistance.rs, and ADR 006's closed-form accuracy reference); **M6 is done** (stochastic.rs; ADR 006's sampler and
> SSA reference). M7 and M8 followed, and 2.0.0 shipped on 2026-12-03.
>
> The plan stands as it was carried out, on cyrius 6.7.18. Since 2.1.0 (cyrius 6.7.24) the stdlib has much of what §§2.13,
> 7 and 8 work around or ask for: the [ADRs](../adr/) 006 and 007, [`port-parity.md`](port-parity.md) §13 and
> [`issues/`](issues/) say what jivanu took up and what is still open.

| Thing | Value | Source |
|---|---|---|
| Rust source (functional spec) | jivanu **1.1.0**: **3,174** code lines in `src/` (no tests, comments or blanks), **118** public functions and methods, 14 files (12 public modules, private `lp` and `rng`, `lib.rs`), **34** serde types, 14 public enums + `JivanuError` (4 variants, all `String` payloads); features `std` (default), `hisab`, `kimiya`, `full`, and the deprecated no-ops `logging`, `pramana` | `Cargo.toml`, inventory 2026-12-02 |
| Rust health, 2026-11-20 on rustc 1.100.0 | ✅ 353 unit + 22 integration + 18 validation + 1 doc test (`--all-features`), 347 unit without default features; fmt, clippy `-D warnings` (all features and default), rustdoc `-D warnings`, `cargo audit`, `cargo deny` | local run |
| Correctness baseline | the 1.1.0 P(-1) audit: exact LP-based FBA/FVA (dense two-phase simplex), five panics turned into errors, glycine's average mass, PTRS Poisson for λ ≥ 30, trapezoidal time-kill, Gompertz at n_max = n0, oral PK at k_a = k_e, `steps = 0` trajectories | `CHANGELOG.md` 1.1.0 |
| Cyrius toolchain | **6.7.18** (installed, latest; kimiya, rasayan, pramana and vidya all pin it) | `cyrius/VERSION`, `~/.cyrius/current` |
| Cyrius libraries | stdlib `math`, `result`, `vec`, `fnptr`, `alloc`, `str`/`string`/`fmt`, `overflow`, **bayan** (JSON reads); vendored: correctly rounded primitives (P5), the shortest-digit printer `fmtf` (P9), hisab 1.4.0's RK4 (P6); optional **kimiya 2.0.1** (P7) | `~/.cyrius/lib`, sibling repos |
| Spec's math | Rust std → glibc: `exp` (14 call sites), `ln` (15), `exp_m1` (1), `ln_1p` (1), `powf` (1), `powi` (2), `sqrt` (1), `floor` (1); `min`/`max`/`clamp` (3/46/5, NaN semantics load-bearing); `is_finite`/`is_nan` (8/2); `abs` (10); `.sum()` (2, folds from −0.0); f64 → u64 casts (2). No trig, no `mul_add`. Through kimiya 1.2.0 (`[lib.kimiya]`): `exp` (Arrhenius), `log10` (pH) | `grep` of non-test `src/`; `rust-old/spec/` |
| Spec's dependencies | **hisab 1.4.0** `num::rk4` / `num::rk4_trajectory` (8 call sites: growth 2, epidemiology 5, pharmacokinetics 1); **kimiya 1.2.0** `arrhenius_rate`, `ph_from_h_concentration`, `kinetics::half_life_first_order` (4 call sites, `bridge`) | `Cargo.lock`, `src/` |
| Dependents | crates.io (M0 step 0, 2026-12-02): **bhava 2.0.0** (`jivanu = "^1"`, optional; its `microbiology` feature) and **kiran 1.0.0** (`"^1.0"`, optional). `CLAUDE.md` also names sangha and joshua (no dependency found). Cyrius (2026-12-08): **bhava**'s port of its Rust 2.1.0 (shipping as 3.0.0 and 3.1.0) pins `[lib]` (`dist/jivanu.cyr`) at tag `2.0.2` under its optional `microbiology` feature and calls `jvn_r_naught`, `jvn_herd_immunity_threshold`, `jvn_cardinal_temperature` and `jvn_emax_model`; it re-pins 2.0.3. kiran stays a Rust consumer. | crates.io reverse dependencies, `~/Repos/*/Cargo.toml` |
| Benchmarks | 27 criterion benchmarks; the Rust column is 1.1.0's recorded run (2026-11-19, rustc 1.100.0, this host) — never rerun | `bench-history.csv`, `benchmarks.md` |
| Target | jivanu **2.0.0**, Cyrius | this document |

---

## 0. Decisions

### 0.1 Already decided (maintainer, 2026-12-02)

- **jivanu ports to Cyrius** like kimiya, rasayan and pramana. Rust 1.1.0 is the last Rust release.
- **Rust is the functionality parity target**: results, error codes, check order, branches and every test carry over.
- **Accuracy is the reference, and every oracle the port creates is accurate** — MPFR, exact rational arithmetic or
  closed forms, never another implementation's bits. **No Rust in the tooling**: no cargo step, no Rust crate, no
  Rust binary; the port must not make Rust a dependency of its build, tests, CI or gates.
- **The maintainer does all git.** Each verified milestone part ends with a summary and a request to commit before
  the next part starts.

### 0.2 Accepted 2026-12-02 (maintainer: "Accept all"; ADR 004, with 005–007 written at M0 step 2)

| # | Decision | Why | Alternative |
|---|---|---|---|
| P1 | **Everything ports**: all 12 public modules and the private `lp` and `rng`; both integrators (P6); the kimiya bridges (P7); a JSON codec for every serde type (34); every unit, integration, validation and doc test (394); all 27 benchmarks; the example. The deprecated `logging` and `pramana` features gate no code and are not carried (migration guide note). | bhava and future Cyrius consumers lose nothing; the siblings proved every Rust capability jivanu uses has a Cyrius form. | Port the science only; defer the kimiya bridges or the RK4 path. |
| P2 | **The spec is frozen at 1.1.0.** Where it is wrong, the port does it right and an ADR 005 row maps the rows. No 1.1.x fix batch first. | 1.1.0 *is* the batched fix release (the P(-1) audit, 2026-11-19); the roadmap holds only new features. | Batch further model fixes into a 1.2.0 before freezing (rasayan's 1.2.0). |
| P3 | **Accuracy reference and Python tooling from M0** (rasayan ADR 0005, pramana ADR 010, from the start): `scripts/oracle/gen.py` writes each module's inputs and accurate outputs from a Python transcription of `rust-old/src` with MPFR primitives (ctypes, `libmpfr.so.6`); `validate.py` is an independent second model; `mpfr_ref.py` a second model of every class-C/-T row. **The corpus is never committed**: `tests/golden/` is gitignored, CI writes it before `cyrius test`, and a sha256 per file is committed (`scripts/oracle/digests.txt`). | rasayan and pramana both had to retire a Rust generator mid-port; pramana's committed corpus took `.git` to 212 MB and rasayan tracks 43 MB of golden files. Golden values from MPFR are glibc-independent, so the digests hold on any host. | Commit the corpus (rasayan); a Rust generator retired later (kimiya, rasayan to M6). |
| P4 | **Independent accuracy references beside the golden rows** (§5.1), each with a fixed bound measured at M0 (pramana ADR 009's fixed bounds): exact rational LP for every FBA/FVA row, closed forms and high-precision ODE solutions, exact Poisson pmfs for the samplers, the literature values of `tests/validation.rs`. | A golden row is the *algorithm's* accurate value; Euler, RK4 and the simplex only approximate the mathematical answer, and ADR 0005's stated risk is a misreading shared by the Python model and the port. These references check that the values are *right*, not only *equal*. | Parity rows plus the ported Rust tests only (rasayan). |
| P5 | **Correctly rounded primitives, vendored**: `exp`, `expm1`, `ln`, `pow` from rasayan's `src/mathx.cyr` (kimiya → ushma lineage) and `log1p` from pramana's `src/crmath_ext.cyr` (`_pmn_cr_log1p`, kimiya's Ziv two-phase method; no sibling has a public one), as private `_jvn_cr_*` (**as built, M1 part 1**: kimiya 2.0.1's code directly, `_jvn_km_cr_*`, and pramana 2.0.1's `_jvn_pmn_cr_log1p`, by `scripts/vendor_mathx.py`; ADR 006's amendment); builtin `f64_sqrt` and `f64_floor` (exact); `_jvn_min`/`_jvn_max`/`_jvn_clamp`/`_jvn_is_finite`/`_jvn_is_nan`/`_jvn_powi` with Rust's semantics. **First check upstream** (§8): if the stdlib or ganita hosts a shared correctly rounded set at the pin, use it instead. | The stdlib transcendentals are ≤ 1 ulp, not correctly rounded, and differ by target (x87 vs polyfill); ganita's `expm1`/`log1p` are private fdlibm ports (`_gn_*`, ~0.87 ulp); `f64_min`/`f64_max` differ from Rust on NaN, and 46 `max` sites (28 of them epidemiology's `.max(0.0)` clamps) rely on Rust's. | Stdlib/ganita polyfills under an accepted ulp bound. |
| P6 | **Both integrators in every bundle.** The Rust-named functions keep Rust's default build (forward Euler); `jvn_*_rk4` twins give the `hisab` build — 8 functions: `competition_step`, `n_strain_competition_step`, `sir_step`, `seir_step`, `sirs_step`, `sir_trajectory`, `seir_trajectory`, `two_compartment_step`. The RK4 is hisab 1.4.0's `rk4` / `rk4_step` / `rk4_trajectory` (Neumaier-compensated increment, `t += h`) transcribed into `src/numerics.cyr`, starting from kimiya's `_km_rk4_step` / `_km_rk4_trajectory` (**as built, M1 part 2**: transcribed from the spec's hisab text with kimiya's calling convention but caller-owned scratch, since kimiya's copy runs on its own work-table pool); no hisab dependency. hisab 1.4.0's `src/num/ode.rs` text is copied into `rust-old/spec/` so the spec does not live in a cargo cache. | Cyrius has one global namespace where the last duplicate definition wins (open issue), so two bundles giving the same names different bodies is unsafe — profiles must stay additive. hisab 3.5.0 still has only a scalar `num_rk4`, and kimiya showed hisab 3.x's bits differ from 1.4.0's. | A `[lib.rk4]` profile redefining the 8 names (mirrors the Rust feature, not additive); RK4 only; depend on Cyrius hisab. |
| P7 | **Profiles**: `[lib]` (all science, both integrators) and `[lib.kimiya]` = `[lib]` + `src/bridge_kimiya.cyr` (the four kimiya bridges) on an optional `[deps.kimiya]` tag 2.0.1, turned on by `[features] chemistry = ["kimiya"]` (a feature named like its dependency never activates it at 6.7.18; upstream draft). Rust's `full` maps to `[lib.kimiya]`. | Additive, like rasayan's `[lib.mcp]`: a consumer that only simulates does not link kimiya. Depending on kimiya (not retyping its formulas) follows "own the stack"; kimiya 2.0.1 is correctly rounded, so it meets the accuracy reference. | Always depend on kimiya; or transcribe its three formulas. |
| P8 | **Public names carry a written `jvn_` prefix**: `jvn_*` functions, `JVN_*` constants, enum members and error codes, `_jvn_*` private helpers. | One global namespace, last definition wins: kimiya's bundle defines an unprefixed `michaelis_menten` (jivanu has one), and **bayan — which the JSON readers need — already defines `_jv_*` and `JV_*`**, so `jv_` is taken. `jvn_` is unused in every `.cyr` under `~/Repos` and `~/.cyrius/lib` (pramana's `pmn_` pattern). | `jiv_`; or Rust names with renames only where they collide. |
| P9 | **JSON byte-identical to serde_json** with serde's field semantics, for all 34 types: writers on `str_builder` with the shortest-digit printer `src/fmtf.cyr` (vendored from rasayan; **as built, M1 part 3**: impetus 2.0.0's JSON form directly, identical in code to rasayan's copy, by `scripts/vendor_fmtf.py`; ADR 007's amendment), readers on bayan's value tree. serde_json's output rules come from rasayan's Python model (`scripts/probes/probe_json.py`), which was verified byte for byte against serde_json while rasayan's Rust still ran — so no Rust is needed to know serde_json's bytes. | Consumers exchange states and parameters as JSON. `#derive(Serialize)` has no `u64` (jivanu's populations), no `Vec<Str>`, no tuple or `Option` shapes, writes non-finite values as `null`, and bayan's printer is Grisu2 (round-trips, not always shortest). | `#derive(Serialize)`, compared by parsed value. |
| P10 | **Iterative and stateful code is transcribed exactly** — same operation order, tolerances, iteration caps, pivot rules and termination tests: the simplex (Dantzig pricing, Bland's rule after 50 degenerate pivots, `EPS` 1e-9, phase-I tolerance 1e-7·scale, `max_iter` = 50·max(m + w, 20), artificials driven out), the samplers, Gillespie selection (`position` with the `rposition` fallback), tau-leaping's draw-then-apply order, every Euler and RK4 step, the trapezoidal log-survival sum. Checked by single-step rows, pivot counts and trajectory rows (class T). | Pivot choice and sampler branches amplify a 1-ulp difference into a different vertex or a different random stream; an algebraically equal rewrite is not a transcription (rasayan probes 1 and 4). | Tolerance-based comparison (class D). |
| P11 | **Seeded streams are part of the contract.** The LCG (Knuth MMIX multiplier, `state >> 33`) is bit-identical (class A) on i64 words: `*` wraps and `>>` is a logical shift. Poisson draws are compared exactly against the accurate model; where a correctly rounded `ln`/`sqrt` takes a PTRS accept/reject branch glibc did not, 2.0.0 follows the accurate branch. M0 probe 2 counts such flips over 10⁷ draws; each class gets an ADR 005 row and a migration-guide note. | Users reproduce simulations by seed; an undocumented change to a seeded stream is a silent behaviour change. | Statistical equivalence only. |
| P12 | **Callbacks and wide results**: closures become a function pointer plus a context pointer called with `callptr`; the propensity function writes into a caller-owned buffer (no per-event `Vec` allocation); `concentration_at` returns a value-form `Result`. `Vec`/`String`/`Option` results go through caller buffers with counts (`JVN_ERR_BUFFER_TOO_SMALL`) or arena handles; trajectories are flat `*f64` rows. Cyrius closures are not used on numeric paths. | Cyrius closures capture into a heap environment, take untyped parameters, and a captured f64 does integer math on the left of an operator (open issue); `alloc` has no free and no scoped allocator, so per-event allocation grows without bound; small-struct `Result` payloads are misread (open issue). | Cyrius closures with typed rebinding inside every body. |

---

## 1. References

- **Cyrius 6.7.18** (`/home/macro/Repos/cyrius`): `docs/guides/cyrius-guide.md`, `docs/guides/tutorial.md`,
  `docs/guides/faq.md`, `docs/stdlib-reference.md`, `docs/stdlib-modules.md`, `docs/adr/` (002 everything is i64,
  004 convention-based dispatch, 007 traits), `docs/architecture/package-format.md`, `docs/development/issues/`
  (the open drafts; those that bind jivanu are in §2.13).
- **vidya** (`/home/macro/Repos/vidya/content/`): the Cyrius examples for structs, function pointers, closures,
  `vec`, tests and benches. Few use f64; kimiya's and rasayan's `src/` are the numeric idiom sources.
- **Process models** (method only):
  - **rasayan 2.0.0** — the plan structure; `scripts/oracle/` (`golden.py` format-1 TSV, `gen.py`, `validate.py`,
    `mpfr_ref.py`, `cr_verify.py`); the parity harness (`tests/parity.tcyr`, `tests/parity_core.cyr`, `tests/ulp.cyr`);
    `src/mathx.cyr`, `src/fmtf.cyr`, `src/json.cyr`; `scripts/gates.sh`; `scripts/surface_parity.py`,
    `scripts/rust_test_ledger.py`; ADRs 0002–0005; `CLAUDE.md`'s Rust-to-Cyrius rule translations.
  - **pramana 2.0** — ADR 010 (the uncommitted corpus and its digests, CI generation), ADR 009 (fixed accuracy bounds),
    `src/crmath_ext.cyr` (`_pmn_cr_log1p`), its CI workflow.
  - **kimiya 2.0.1** — ADR 0003 (transcribing hisab 1.4.0; `src/numerics.cyr`'s `_km_rk4_step`,
    `_km_rk4_trajectory`), ADR 0006 (correct rounding), and the Cyrius API the kimiya bridges call
    (`src/kinetics.cyr` `arrhenius_rate`, `half_life_first_order`; `src/solution.cyr` `ph_from_h_concentration`).
- **Spec text outside the crate**, copied into `rust-old/spec/` at M0 step 0: hisab 1.4.0 `src/num/ode.rs`
  (`rk4_step`, `rk4`, `rk4_trajectory`) and kimiya 1.2.0's three bridged functions.

### 1.1 What the three ports taught, applied from the start

- **Accuracy as the reference and Python tooling on day one** — rasayan switched at M6 part 4, pramana at M4, each
  retiring a Rust generator they had built and verified.
- **Don't commit the corpus** (pramana: 212 MB of history); commit its digests.
- **Range-edge sweep inside each milestone** (rasayan P3) — kimiya audited after M4 and reopened every module.
- **Transcribe the dependency's routine; don't substitute a newer library's** (kimiya ADR 0003: hisab 3.x changed
  semantics and bits).
- **Rust's NaN `min`/`max`/`clamp` and the −0.0 seed of `.sum()` are part of the behaviour** (rasayan §2.9, kimiya M5b).
- **Prefix every name**; the namespace is global and duplicates resolve silently to the last definition.
- **`cyrius port` clobbers `CLAUDE.md`, the roadmap and `state.md` and omits `bench`**: back them up first.
- **Run the targets one at a time**: wine truncates output under load and still exits 0, so every log must carry its
  summary line.

---

## 2. What this port has to handle

1. **The simplex** (`lp.rs`, 404 lines, private): the largest transcription. Bounded variables mapped to standard form
   (shift, reflect, split), upper-bound slack rows, unit columns reused as the initial basis, artificials only where
   needed, two phases, Dantzig pricing switching to Bland's rule after 50 degenerate pivots, an iteration cap,
   artificials driven out after phase I. Golden rows record the status, the pivot count, the objective and the fluxes
   (class B: + − × ÷, `abs`, comparisons). LP optima are often degenerate, so the flux *vector* is compared to the
   transcription bit for bit, while the accuracy reference (§5.1) compares the objective, the FVA ranges and
   feasibility against exact rational arithmetic.
2. **u64 on i64 words.** The LCG state (`wrapping_mul`, `wrapping_add`, `>> 33`), Poisson counts and
   `StochasticState` populations (`Vec<u64>`, `saturating_add`/`saturating_sub`) are unsigned in Rust. Cyrius `*`
   wraps and `>>` is logical, but there is no unsigned compare, no u64 saturating operator (`+|` clamps to i64) and no
   u64 → f64 conversion; `_jvn_u64_*` helpers supply them (probe 1). Rust's saturating `k as u64` from f64 (NaN → 0,
   negatives → 0, ≥ 2⁶⁴ → `u64::MAX`) is `_jvn_f64_to_u64`; `f64_to` is signed. JSON must print populations above
   2⁶³ as unsigned (bayan's i64 range, rasayan's addendum).
3. **The samplers** (`rng.rs`): Knuth's multiplication method below λ = 30 (`e^-λ`), Hörmann's PTRS at or above it
   (`√λ`, `ln λ`, the transformed-rejection test with `ln k!` by direct product below 20, Stirling series above). Each
   accept/reject branch depends on transcendental bits (P11).
4. **Stochastic simulation** (`stochastic.rs`, `growth::gillespie_birth_death`): waiting times `−ln(u)/a₀` (class C),
   selection by cumulative sum with the `rposition` fallback when rounding leaves the threshold past the total,
   tau-leaping's all-draws-then-apply order, saturating population updates. The propensity callback (P12) is called
   once per event: the Cyrius form must not allocate per event.
5. **Two integrators per ODE model** (P6): Euler (Rust default) and RK4 (`hisab`), 8 models. RK4's Neumaier
   compensation buffer persists across steps; its scratch vectors are reused, never re-zeroed (kimiya M5a).
6. **Numerically guarded closed forms**: the oral Bateman equation (the `expm1` branch at gap·t < 1, the limit at
   k_a = k_e), `oral_tmax` (`ln_1p` when |ratio| < 0.5), the Hill fraction 1/(1 + (K/S)ⁿ) with S ≤ 0 → 0, Gompertz's
   `ln(n_max/n0)`. Golden rows on both sides of every switch.
7. **NaN semantics**: 46 `max`, 3 `min`, 5 `clamp`. `NaN.max(0.0)` is 0.0 in Rust — the epidemiology clamps hide a NaN
   compartment — and the port must do the same (P5).
8. **Signed zeros**: `metabolism::dot` and `growth`'s n-strain interaction sum use `.sum()`, which folds from −0.0 in
   Rust 1.100; the port's loops seed at −0.0. A zero carries the spec's sign in every class.
9. **Sequences on bytes** (`genetics`): 1.1.0 already works on bytes (`gc_content`'s byte loop with a cold error path,
   `translate_orf`'s `as_chunks::<3>()` with a trailing partial codon ignored, `reverse_complement`), is
   case-insensitive and rejects non-ASCII input. Results (`String`) go to caller buffers (P12). Error codes are
   compared; message text (which names the offending character) is not.
10. **Constant tables, generated from the Rust source text and never retyped**: the 64-codon table, the `AminoAcid`
    records (the 20 amino acids and `Stop`: average masses incl. glycine 75.067, charge classes, one-letter codes), the taxonomy and antibiotic
    enums, every public and private `const` (with a completeness proof over all `const`/`static` items, rasayan
    part 2b).
11. **Network construction**: `MetabolicNetwork::from_reactions` assigns metabolite indices in first-seen order through
    a `HashMap` used only for lookup. The port uses a sorted index or linear probe — never iteration over a
    `hashmap`, whose seed is random per process.
12. **Results shaped as `Vec`, `String`, `Option`**: SIR/SEIR trajectories, time-kill curves, Gillespie events, FVA
    ranges, `net_production`, `translate_orf`, `reverse_complement`, `regrowth_time → Option<f64>`, the network's
    metabolite names and stoichiometric matrix. `trajectory_capacity`'s `isize::MAX / 64` limit keeps its error
    (class A on the code); a real allocation failure is a new `JVN_ERR_OUT_OF_MEMORY`.
13. **Open toolchain issues to work around** (`cyrius/docs/development/issues/`, open at 6.7.18):
    - `duplicate-fn-across-bundles-last-wins` → P6, P8;
    - `f64-min-max-drop-nan-only-as-first-operand` → P5;
    - `small-struct-result-payload-read-as-address` → out-pointers for wide results;
    - `field-store-of-struct-call-copies-a-field-argument` → bind calls to locals before storing into a field;
    - `no-scoped-allocator-for-alloc`, `vec-keeps-outgrown-buffer-and-aborts` → caller buffers, no per-step allocation;
    - `closure-captured-f64-is-untyped-in-arithmetic` → P12;
    - `exponent-literal-diagnostic-never-says-exponent` → no `1e-9` literals: generated constants write decimals
      positionally (literals are correctly rounded), never hex in a `const` (an integer; rasayan probe 12);
    - `f64-truth-test-is-not-diagnosed` → never `if (x)` on an f64;
    - `must-use-warns-on-question-mark-propagation` → write `?` out where `#must_use` is on (rasayan M1);
    - `inline-refuses-small-numeric-helpers` → expect slower helpers; measure, never gate on speed;
    - `derive-debug-and-shortest-float-digits` → P9's vendored printer;
    - `cyrius-port-clobbers-project-docs-and-omits-bench` → M0 step 2.
14. **Consumers**: bhava's `microbiology` calls get their own golden rows (its call shapes), so bhava can port onto
    2.0.0 later without surprises. ✅ Closed in 2.0.3 (2026-12-08): bhava's Cyrius port calls four functions, and the
    22 inputs of the Rust bhava 2.1.0's microbiology bridge (its doc and test calls) are rows of their own after the
    edges — `r_naught` 3, `herd_immunity_threshold` 7, `cardinal_temperature` 6 (the misordered and NaN refusals
    among them), `emax_model` 6 (`scripts/oracle/emit/m_growth.py`'s `BHAVA`; 21 new rows, `herd_immunity_threshold(3)`
    was an edge already). The seeded ranges, the edges and every special value in each argument already reached every
    path they take; the rows pin the exact values. Each equals the bits the sibling survey measured for bhava.

---

## 3. Scope

### 3.1 Everything, by milestone

| Milestone | Rust module | Code lines | Public fns | Unit tests | Cyrius module(s) |
|---|---|---|---|---|---|
| M1 | *(correctly rounded primitives, P5)* | — | — | — | `src/mathx.cyr`, `src/mathx_data.cyr` (vendored by `scripts/vendor_mathx.py`: `_jvn_km_cr_*`, `_jvn_pmn_cr_log1p`); `src/f64.cyr`, `src/u64.cyr` (Rust's semantics) |
| M1 | *(JSON infrastructure, P9)* | — | — | — | `src/fmtf.cyr` (vendored), `src/json.cyr` |
| M1 | *(hisab 1.4.0 RK4, P6)* | — | — | — | `src/numerics.cyr` (private `_jvn_rk4*`) |
| M1 | `error.rs` | 53 | — | 7 | `src/error.cyr` |
| M1 | `rng.rs` (private) | 83 | — | 7 | `src/rng.cyr` |
| M1 | *(public and private consts)* | — | (consts) | — | `src/constants.cyr` (generated) |
| M2 | `growth.rs` | 484 | 20 | 64 | `src/growth.cyr` |
| M2 | `biofilm.rs` | 33 | 3 | 8 | `src/biofilm.cyr` |
| M2 | `taxonomy.rs` | 104 | 9 | 14 | `src/taxonomy.cyr` |
| M3 | `lp.rs` (private) | 404 | — | 7 | `src/lp.cyr` |
| M3 | `metabolism.rs` | 344 | 20 | 52 | `src/metabolism.cyr` |
| M4 | `genetics.rs` | 445 | 18 | 59 | `src/genetics_data.cyr` (generated), `src/genetics.cyr` |
| M5 | `epidemiology.rs` | 411 | 10 | 31 | `src/epidemiology.cyr` |
| M5 | `pharmacokinetics.rs` | 193 | 10 | 29 | `src/pharmacokinetics.cyr` |
| M5 | `resistance.rs` | 143 | 7 | 21 | `src/resistance.cyr` |
| M6 | `stochastic.rs` | 152 | 2 | 17 | `src/stochastic.cyr` |
| M7 | `bridge.rs` | 311 | 19 | 37 | `src/bridge.cyr`; `src/bridge_kimiya.cyr` (`[lib.kimiya]`) |

**Totals:** 118 of 118 public functions and methods (+ the 8 `_rk4` twins, P6), 353 unit tests, 22 integration
tests, 18 validation tests, 1 doc test, 27 benchmarks and 1 example (`basic.rs`, M8). `lib.rs` (14 lines of module
wiring) becomes the `[lib]` / `[lib.kimiya]` module lists. Each module's serde types get their JSON codecs, and its
integration and validation tests their `.tcyr` twins, in that module's milestone.

### 3.2 Rust features → Cyrius

| Rust feature | Cyrius |
|---|---|
| `default` / `std` | `[lib]` (no `std` split in Cyrius) |
| `hisab` | the `jvn_*_rk4` twins, in every bundle (P6) |
| `kimiya` | `[lib.kimiya]`: `[lib]` + `src/bridge_kimiya.cyr`, optional `[deps.kimiya]` tag 2.0.1 (P7) |
| `full` | `[lib.kimiya]` |
| `logging`, `pramana` (deprecated no-ops) | not carried (they gate no code); migration guide note |

### 3.3 API changes in the Cyrius version (ADR 005, starting list)

| # | Rust 1.1.0 | Cyrius 2.0.0 | Golden comparison |
|---|---|---|---|
| 1 | `JivanuError` with `String` payloads and thiserror text | `JVN_ERR_*` codes (append-only: `INVALID_CONCENTRATION`, `INVALID_RATE`, `SIMULATION_FAILED`, `COMPUTATION`, then the port's `BUFFER_TOO_SMALL`, `OUT_OF_MEMORY`, `DESERIALIZE`) in the value-form `Result`; `jvn_error_name` / `jvn_error_message` | code, class A; message text not compared |
| 2 | the `hisab` feature switches 8 functions to RK4 | the Rust names stay Euler; `jvn_*_rk4` twins (P6) | each twin against its own golden rows |
| 3 | closures (`impl Fn(&[u64]) -> Vec<f64>`, `impl Fn(f64) -> Result<f64>`) | function pointer + context; propensities written into a caller buffer (P12) | call sequence and outputs, class A/B |
| 4 | `Vec<…>` / `String` results | caller buffer + count, or arena handle; trajectories as flat rows | element-wise per class |
| 5 | `Option<f64>` (`regrowth_time`) | presence flag + out-pointer | presence A, value per class |
| 6 | `#[non_exhaustive]` enums | integer `JVN_*` enums, explicit values, append-only; JSON keeps serde's variant names | class A |
| 7 | seeded streams on glibc's `ln`/`sqrt` | the accurate stream (P11) | class A against the accurate model; flips listed |
| 8 | `logging` / `pramana` features | not carried | — |

### 3.4 Not carried

Rust mechanics only: `#[inline]` (→ `#inline` where a benchmark earns it), `#[must_use]` (→ `#must_use`, `#pure`),
`#![forbid(unsafe_code)]`, the clippy lint table and `clippy.toml`, `Clone`/`Copy`/`PartialEq`/`Eq`/`Hash` derives
(→ struct copies; integer enums hash trivially), lifetimes. Nothing observable is dropped.

---

## 4. M0: prep, then initialize with `cyrius port`

0. **Freeze the spec.** *Maintainer: git only.*
   - 1.1.0 is tagged (`3261a0b`) and on crates.io; bhava keeps building on it until it ports.
   - Copy hisab 1.4.0's `src/num/ode.rs` and kimiya 1.2.0's three bridged functions into `rust-old/spec/` (§1).
   - Check crates.io reverse dependencies; record them in the header table.
   - The Rust benchmark column is the recorded 1.1.0 run (`bench-history.csv`, `benchmarks.md`); nothing is rerun.
1. **Scaffold.** Back up `CLAUDE.md`, `docs/development/roadmap.md` and the workflows; `cyrius port --dry-run .`, then
   `cyrius port .` (moves `Cargo.toml`, `Cargo.lock`, `src/`, `tests/`, `benches/`, `examples/`, `Makefile`,
   `deny.toml`, `codecov.yml`, `target/` into `rust-old/`). Move by hand into `rust-old/`: `clippy.toml`,
   `scripts/bench-history.sh`, `scripts/version-bump.sh`, `scripts/coverage-check.sh`, `benchmarks.md`,
   `bench-history.csv`, `docs/architecture/overview.md`, the Rust workflows (`rust-old/.github/workflows/`); add
   `rust-old/LINES_OF_SOURCE.txt`. `rust-old/` is text from here on: never built, run or edited.
2. **Repair what the scaffold overwrites**: restore `CLAUDE.md` (the Rust process merged with rasayan's Cyrius rule
   translations: stdlib first, typed-left-operand f64 arithmetic, append-only enums, `#must_use`, caller buffers, no
   hashmap iteration, profiles, no Rust in tooling), the roadmap, a new `state.md` (volatile state, as the siblings),
   `.gitignore` (`tests/golden/`, `build/`); set `VERSION` back to 1.1.0 until M8. Write ADR 004 (the method: P1–P12),
   005 (divergences, §3.3), 006 (correct rounding and the accuracy bounds of §5.1), 007 (JSON); mark ADR 001 (hisab
   ODE integration) superseded by P6 and ADR 002 (feature-gated dependencies) amended by P7.
3. **`cyrius.cyml`**: `version = "${file:VERSION}"`, `cyrius = "6.7.18"`; `[deps] stdlib = [...]` (every module the
   code calls, `bayan` included); `[deps.kimiya]` git + tag 2.0.1 + `optional = true`, `[features] chemistry =
   ["kimiya"]`; `[lib]` in dependency order (no `src/` file includes another), `[lib.kimiya]` as a full list;
   `[test] stdlib = ["assert", "bench"]`. **CI** (from pramana's workflow): install the pinned toolchain, `python3`
   and `libmpfr6`; `gen.py` → `validate.py` → `gen.py --digests` → `cyrius test`; no Rust job.
4. **Math check**: Rust vs Cyrius `min`/`max`/`clamp` NaN semantics, `is_finite`/`is_nan`, `powi`, `floor`, f64 →
   u64 casts, u64 compare/saturating/conversion, signed zeros (including `.sum()`'s −0.0 seed).
5. **Oracle tooling** (`scripts/oracle/`, Python 3 + MPFR via ctypes, run with `python3 -I -B`): `golden.py` (format
   1: `fn  class  inputs  outputs  note`, f64 as `f:<16 hex>`, from rasayan), `gen.py` (per-module emitters; seeded
   grids on xorshift64*; `--write`, `--check`, `--digests`), `validate.py` (second model, own MPFR binding),
   `mpfr_ref.py`, `exact_lp.py` (rational simplex and vertex enumeration on `fractions.Fraction`), `stats.py` (exact
   pmfs, goodness of fit), `surface_parity.py`, `rust_test_ledger.py`; a math sweep of every std f64 method jivanu
   calls over special values and the crate's ranges.
6. **Table and constant generation** from `rust-old/src` text: `src/constants.cyr`, `src/genetics_data.cyr`, with a
   proof that every `const`/`static` is covered; `probe_tables.py` compiles every generated value.
7. **Parity harness** (`tests/parity.tcyr`, `tests/parity_core.cyr`, `tests/ulp.cyr`) copied from rasayan: each row
   ok / FAILED / measured / pending; exit code = failing modules (since 2.0.1, plus 1 for any pending and 1 for any
   measured row, and the summary lines pinned in `tests/parity.expected`: audit T1).
8. **Baselines** on x86_64 ELF, x86_64 PE (wine) and aarch64 (qemu), one target at a time, each log checked for its
   summary line; `scripts/gates.sh` (from rasayan) runs every gate this way.
9. **Probes** (`scripts/probes/`, written up in `docs/development/port-parity.md`):
   1. u64 on i64: 10⁷ LCG draws for seeds 0, 1, 42, 2⁶³, u64::MAX vs the Python model; unsigned compare, saturating
      add/sub at `u64::MAX`, u64 → f64, `_jvn_f64_to_u64` over the cast's edges.
   2. Poisson streams: Knuth and PTRS over 10⁷ draws at λ ∈ {1e-9, 1, 29.999…, 30, 100, 10⁴, 10⁶} against the
      accurate model; count the accept/reject decisions where glibc's `ln`/`sqrt` would choose differently (P11).
   3. The simplex transcribed: 10⁵ random LPs (incl. rank-deficient, degenerate, infeasible, unbounded, free and
      reflected variables) — status, pivot count and every flux bit-identical to the Python transcription on three
      targets; objective and FVA error against `exact_lp.py`, which fixes §5.1's LP bound.
   4. Callbacks: `callptr` with a context into a caller buffer; cost per call; zero heap growth over 10⁶ SSA events.
   5. Trajectory buffers and arenas: a 10⁶-step soak of each trajectory family, zero heap growth after warm-up.
   6. `[lib.kimiya]`: the three kimiya 2.0.1 functions against the accurate model of 1.2.0's formulas, kimiya's error
      codes mapped to `JVN_ERR_*`, both bundles linked into one program with no duplicate symbol.
   7. JSON: every serde shape jivanu has (u64 above 2⁶³, unit enums as strings, `Option`, nested `Vec`, tuples, f64
      specials) byte-identical to rasayan's serde_json model; the readers' refusals. **Moved to M1's JSON part**
      (2026-12-02), the first point where the writers and the vendored printer exist to be measured, as rasayan's
      probe 11 ran with its codecs.
   8. f64 hygiene on this toolchain (ushma's probe 12): typed left operands, literals, the f64 truth test.
10. **File gaps upstream** found by the probes (§8): drafts in `docs/development/issues/`, for the maintainer to file.

**M0 gate:** `cyrius build` (both profiles) and `cyrius bench` run; the harness runs on 0 modules with no warnings;
`gen.py --check` and `validate.py` green; `lint`, `fmt --check`, `audit` clean; no cargo anywhere in `scripts/` or
the workflows.

---

## 5. Parity policy

| Class | Tolerance | jivanu examples |
|---|---|---|
| **A, exact** | bit-identical; equal integers, codes, bytes | constants and tables (codons, amino acids, taxonomy, antibiotic classes), enum values, `JVN_ERR_*` codes, LP status and pivot counts, LCG words, Poisson counts, populations, event counts, translations and reverse complements, metabolite index order, JSON documents |
| **B, arithmetic** | ≤ 2 ulp, expected 0 | `+ − × ÷ √` only: Monod, Michaelis–Menten and inhibition families, Lineweaver–Burk, chemostat, logistic steps, competition, n-strain, every Euler and RK4 step, the simplex's objective and fluxes, FVA ranges, net production, ATP yields, Hardy–Weinberg, GC fraction, molecular weight sums, CFR, herd immunity, AUC trapezoid, FIC index, PK/PD ratios |
| **C, transcendental** | **0 ulp against the accurate value** (correctly rounded primitives in the source's order) | exponential growth, Gompertz, Baranyi–Roberts, cardinal models with `exp`; IV and oral PK (`exp`, `expm1`), `oral_tmax` (`ln`, `ln_1p`), Hill and Emax (`pow`), kill curves, time-kill log-survival (`ln`), Gillespie waiting times (`ln`), PTRS (`ln`, `sqrt`), `ln k!`, the kimiya bridges |
| **D, iterative** | relative ≤ 1e-12 | only where an ADR names a path that cannot be transcribed bit for bit (none planned; P10) |
| **T, trajectory** | the full state at every frame, bit-identical; a digest per frame for runs too long to write out | SIR/SEIR/SIRS (Euler and RK4), chemostats, competition, n-strain, two-compartment PK, multi-dose, time-kill, Gillespie SSA, birth–death, tau-leaping |

- **A zero carries the spec's sign** in every class.
- **Never widen a class to make a row pass.** A failure is a port defect, an upstream defect (file it), or a spec
  defect (the port does it right, ADR 005 row — P2).
- **Reference-value tests travel with the code**: `tests/validation.rs`'s 18 literature checks and every Rust unit test
  become `.tcyr` tests in their module's milestone.
- **Test branch points on both sides**: `PTRS_THRESHOLD` (λ just below, at, above 30); `ln k!`'s switch at k = 20;
  the oral `gap·t < 1` switch and `gap == 0`; `oral_tmax`'s `|ratio| < 0.5` switch and k_a = k_e; the Hill S ≤ 0 edge;
  `DEGENERATE_SWITCH` (49, 50, 51 degenerate pivots), `EPS` and the phase-I tolerance (± 1 ulp), the iteration cap;
  FVA `fraction` 0 and 1 and the threshold formula; `trajectory_capacity`'s limit and `steps = 0`; Gompertz
  n_max ≤ n0; CFR deaths > cases; the SSA `rposition` fallback; `u64::MAX` saturation; every guard's NaN/±inf/±0/
  negative edge.

### 5.1 Accuracy references (P4)

The golden rows prove the port computes the spec's algorithm accurately. These prove the algorithm's answers are
right, with bounds measured at M0 and fixed in ADR 006 (a later bound may only tighten):

| Area | Reference | Checked |
|---|---|---|
| FBA objective, status, feasibility | exact rational simplex and vertex enumeration over the same binary64 inputs (`exact_lp.py`) | status identical; objective relative error and Sv / bound residuals within the probe-3 bound |
| FVA ranges | exact rational min/max of each flux under the exact optimum constraint | each endpoint within the bound; ±∞ exactly where the exact LP is unbounded |
| Closed forms (growth laws, Monod, MM, Bateman, IV, Tmax, Hill, kill curves: all 47 of M2–M5; bridge's 15 at M7) | the exact formula at the row's inputs (`closed_forms.py`): fractions, or `decimal` from 60 digits until two evaluations agree to 40 (mpmath is not in the stdlib-only tooling; M5 part 4) | the golden value's error e in ulp, per function, as c = e / (1 + κ + A) (κ the condition number, A the source form's own amplification) within a fixed bound; the single divisions correctly rounded |
| Euler and RK4 trajectories | mpmath ODE solutions (SIR's final-size relation, the logistic and two-compartment closed forms) | convergence order observed (1 and 4) over a step-size ladder; global error per model |
| Samplers and SSA | exact Poisson pmf; the analytic pure-death mean n₀e^(−kt) — as built (M6 part 2, `stats.py`): the exact laws of the samplers' draws and of the SSA's final population (binomial, negative binomial, Kendall's birth–death law) | goodness of fit at fixed seeds (deterministic, so a pass stays a pass): χ² p ≥ 10⁻³; moments: the mean's and variance's z-scores within ±4 |
| Time-kill survival (M7 part 1) | the exact log-survival integral of an IV run above the MIC (50-digit `decimal`) | the trapezoid's observed order over 8 … 128 steps within [1.9, 2.1] |
| Literature | `tests/validation.rs` (doubling times, glycine 75.067, the codon table, Hardy–Weinberg, R₀ and herd immunity, PK/PD indices) | as the Rust tests |

---

## 6. Milestones

Every milestone part ends with: `cyrius build` (both profiles); `cyrius test` and `test --bounds` with no warnings;
the corpus on ELF, PE and aarch64 via `scripts/gates.sh`; §5.1's references for the part's functions; `cyrius bench`
against the Rust record; `vet`, `lint`, `fmt --check`, `doc --check`, `audit`; `coverage --exec` ≥ 80 %;
`fuzz --poison --bounds` on every reader of untrusted input (DNA strings, JSON decoders, reaction lists);
`distlib --all` and `--check`; `deps --locked`; **surface parity** (every Rust `pub fn` has its `jvn_` counterpart) and
the **Rust-test ledger**; the part's range-edge sweep and JSON codecs; `CHANGELOG.md` and `state.md`. Each part is about
one module and ends with a summary and a request to commit.

| Milestone | Modules | Key work | Golden grid (minimum) |
|---|---|---|---|
| **M1 Foundation** | error, mathx, fmtf/json, numerics, rng, constants | `JVN_ERR_*`; the vendored primitives and their `cr_verify` sweep; the JSON writers and readers; RK4 transcribed (`_jvn_rk4_step`, `_jvn_rk4`, `_jvn_rk4_trajectory`); the LCG, Knuth, PTRS and `ln k!`; the u64 helpers | primitives over special values and jivanu's ranges; RK4 on linear, logistic and SIR systems incl. n = 0, t_end = t₀, backward time; 10⁶-draw streams per seed and λ; every JSON shape |
| **M2 Growth** | growth, biofilm, taxonomy | growth laws, Monod, chemostats, competition and n-strain (Euler + `_rk4`), cardinal models, birth–death Gillespie; biofilm stages; taxonomy enums and profiles | seeded grids + edges per function; trajectories; birth–death streams per seed |
| **M3 Metabolism** | lp, metabolism | the simplex (P10); FBA/FVA; MM, inhibition, Hill/Emax, Lineweaver–Burk; the network's construction and checks | probe 3's LP set; textbook, closed, branched, reversible, infeasible, unbounded networks; FVA at fraction 0 … 1; Hill over S ≤ 0 … ∞ |
| **M4 Genetics** | genetics | the generated codon and amino-acid tables; GC content, reverse complement, codon translation, ORFs; mutation rates, Hardy–Weinberg | every codon × case; every residue × field; non-ASCII, partial codons, stop codons, 10⁵-base inputs |
| **M5 Epidemiology & PK** | epidemiology, pharmacokinetics, resistance | SIR/SEIR/SIRS (Euler + `_rk4`), R₀, herd immunity, vaccination; IV/oral/two-compartment PK, AUC; kill curves, MIC, FIC, checkerboard | trajectories at several dt; the oral and Tmax switches; equal rates; flip-flop kinetics; checkerboard grids |
| **M6 Stochastic** | stochastic | SSA and tau-leaping on the callback form (P12), validation of propensities and reactions | streams per seed; the fallback; zero-propensity reactions; populations near `u64::MAX`; λ across the PTRS threshold |
| **M7 Bridges** | bridge (+ bridge_kimiya) | PK-driven time-kill (trapezoid), PK/PD indices, biofilm bridges, multi-dose; the four kimiya bridges in `[lib.kimiya]` | time-kill trajectories; multi-dose superposition; bhava's call shapes (step 14, rows added in 2.0.3); the kimiya error paths |
| **M8 Release 2.0.0** | all | Rust-test ledger (every unit, integration, validation and doc test ported or folded into golden rows); surface parity; `docs/benchmarks-rust-v-cyrius.md`; the example as `docs/examples/basic.cyr` + `.expected`; `docs/guides/migration-2.0.md` (§3.3, P6, P8, P11, profiles); README; `VERSION` 2.0.0 | full corpus green on ELF, PE, aarch64, both profiles |

Order: M1 → M8. M3 gets its own milestone for the simplex. M6 follows M2 because `gillespie_birth_death` proves the
LCG and the waiting-time path on a single reaction before the general SSA.

---

## 7. Rust → Cyrius mapping

### 7.1 Math functions

| Rust | Call sites | Cyrius | Class |
|---|---|---|---|
| `f64::exp` | 14: growth 6, bridge 3, pharmacokinetics 3, resistance 1, rng 1 (Knuth's e^−λ) | `_jvn_km_cr_exp` | C |
| `f64::ln` | 15: rng 7 (PTRS, Stirling), bridge 4 (log-survival), growth 2 (Gompertz, birth–death waiting time), pharmacokinetics 1 (Tmax), stochastic 1 (SSA waiting time) | `_jvn_km_cr_ln` | C |
| `f64::exp_m1` | 1: oral Bateman, gap·t < 1 | `_jvn_km_cr_expm1` | C |
| `f64::ln_1p` | 1: `oral_tmax`, \|ratio\| < 0.5 | `_jvn_pmn_cr_log1p` (pramana's `_pmn_cr_log1p`) | C |
| `f64::powf` | 1: the Hill fraction (K/S)ⁿ, shared by `hill_equation` and `emax_model` | `_jvn_km_cr_pow` | C |
| `f64::powi` | 2 (growth) | `_jvn_powi` (compiler-builtins' loop order) | B |
| `f64::sqrt` | 1: PTRS √λ | builtin `f64_sqrt` (correctly rounded) | B |
| `f64::floor` | 1: PTRS k | builtin `f64_floor` (exact) | A |
| `min` / `max` / `clamp` | 3 / 46 / 5 | `_jvn_min` / `_jvn_max` / `_jvn_clamp`, Rust's NaN semantics | A |
| `is_finite`, `is_nan` | 8, 2 (LP validation, error helpers, propensity checks) | `_jvn_is_finite`, `_jvn_is_nan` (bit tests) | A |
| `abs` | 10 | builtin `f64_abs` | A |
| `.sum()` on f64 | 2 (`dot`, the n-strain interaction sum) | a loop seeded at −0.0 | B |
| `as u64` from f64 | 2 (PTRS) | `_jvn_f64_to_u64`, saturating like Rust | A |
| `wrapping_mul`/`wrapping_add`, `>> 33` on u64 | the LCG | `*`, `+` (two's complement), `>>` (logical) | A |
| `saturating_add`/`saturating_sub` on u64 | populations (stochastic, birth–death) | `_jvn_u64_sat_add` / `_jvn_u64_sat_sub` (`+\|` clamps to i64, not u64) | A |

### 7.2 Libraries

| Rust | Cyrius |
|---|---|
| `serde` + `serde_json` | hand-written codecs: `str_builder` + vendored `src/fmtf.cyr` (write), bayan value tree (read) — P9 |
| `thiserror` | `JVN_ERR_*` codes, `jvn_error_name` / `jvn_error_message` (ADR 005 #1) |
| `hisab` 1.4.0 `num::rk4`, `num::rk4_trajectory` | `src/numerics.cyr`: hisab 1.4.0 transcribed, from kimiya's `_km_rk4_*` (P6) |
| `kimiya` 1.2.0 | kimiya **2.0.1** (Cyrius) through `[deps.kimiya]`: `arrhenius_rate`, `ph_from_h_concentration`, `half_life_first_order`, each returning a `Result` (P7) |
| `std::collections::HashMap` | sorted index or linear probe (never iterate a `hashmap`) |
| `criterion` | `cyrius bench` (`benches/*.bcyr`: `bench_new`, `bench_run`, `bench_report`), every Rust benchmark twinned |

### 7.3 Types and idioms

| Rust | Cyrius |
|---|---|
| plain-data structs with pub fields (`*State`, `*Params`, `FbaResult`, `TimeKillPoint`, …) | Cyrius structs with typed `f64` fields; passed as `*T`; built only in declarations (struct literals are declaration initialisers) |
| f64 arithmetic | typed `f64` locals; the left operand decides the operation, so `2.0 * x`, `0.0 - x` or `-x`, never `2 * x`; values read from `vec` or a `Result` bound to a `: f64` local first |
| f64 literals with exponents (`1e-9`, `1e-7`) | decimals written out positionally (`0.000000001`; literals are correctly rounded); never hex in a `const`, which is an integer that keeps its bits in an f64 slot |
| `#[non_exhaustive]` enums | `enum` with explicit `JVN_*` values, append-only; `match` with an `_ =>` arm |
| `Result<T, JivanuError>`, `?` | value-form `Result` (`Ok(v)` / `Err(JVN_ERR_*)`, bound as `var t, v = f();`); wide payloads by out-pointer |
| `Option<f64>` | presence flag + out-pointer |
| `Vec<T>` / `String` results | caller buffer + count, or arena handle; strings as (ptr, len) bytes |
| closures (`impl Fn`) | function pointer + context, `callptr(f, ctx, …)` (P12) |
| u64 (LCG, counts, populations) | i64 words with `_jvn_u64_*` helpers (§2.2) |
| `as_chunks::<3>()`, byte iteration | `load8` byte loops |
| `#[must_use]`, `#[inline]` | `#must_use` (+ `#pure`); `#inline` only where a benchmark shows it helps and the body fits its limits; never an attribute before a `var`/`const` |

---

## 8. Upstream (confirm at 6.7.18, link the existing issue where one is open, draft the rest)

- **A shared correctly rounded math module** with public `expm1` and `log1p`: jivanu would otherwise be the sixth
  private copy (impetus, kimiya, ushma, rasayan, pramana); ganita's `_gn_expm1` / `_gn_log1p` are private fdlibm ports.
- **Public `f64_is_nan`, `f64_is_finite`, INF/NAN/EPSILON constants, Rust-compatible `min`/`max`** (the open min/max
  issue).
- **Unsigned 64-bit support**: unsigned compare, u64 saturating add/sub, u64 → f64 conversion, a saturating f64 → u64
  cast.
- **hisab**: system ODE integrators (kimiya's request stands; hisab 3.5.0's RK4 is scalar).
- **bayan**: JSON integers above `i64::MAX` (rasayan's addendum) — jivanu's populations are `u64`.
- **A shortest round-trip f64 printer in the stdlib** (open issue) — jivanu vendors `fmtf` meanwhile.

---

## 9. After 2.0.0

2.0.x changes no API: retiring `rust-old/` (the maintainer deletes it), bhava's move to the Cyrius 2.0, filing the
upstream drafts, performance and docs; switching to a shared correctly rounded module or hisab system integrators
when they ship. 2.1.x onward takes the existing roadmap in Cyrius only: genome-scale FBA (sparse, revised simplex),
dynamic FBA, gene–reaction rules and essentiality screens, SBML import/export, diauxic growth, then the v1.3+ list.
[`roadmap.md`](roadmap.md) orders the open work by release.

---

## 10. Tracking

| Milestone | Status | Golden rows | Reference tests | Benches | Notes |
|---|---|---|---|---|---|
| M0 Prep + scaffold | ✅ part 1 done 2026-12-02 (steps 0–2): tag `1.1.0` = `3261a0b`; hisab 1.4.0 and kimiya 1.2.0 text in `rust-old/spec/`; reverse dependencies bhava 2.0.0 and kiran 1.0.0 (optional); `cyrius port .` (6.7.18) moved 8,839 lines of Rust to `rust-old/`, plus `clippy.toml`, the Rust scripts, overview, workflows and README by hand; `rust-old/Cargo.lock` tracked; `CLAUDE.md`, roadmap, `state.md`, the ADR index restored or rewritten; manifest version and `[test] stdlib` repaired; stubs documented; ADRs 005–007; 001 superseded, 002 amended. Part 2 done 2026-12-02 (steps 3–5): `cyrius.cyml` with kimiya 2.0.1 optional (feature `chemistry`: a feature named like its dependency never activates it, upstream draft) and resolved into the committed `lib/` (34 locked); CI after pramana (checks, corpus, test plain/bounds, bench; no Rust); the math check (`scripts/probes/p0_math.cyr` + `p0_math_check.py`: 1,272 lines, every candidate helper and literal agrees with Rust's semantics; `port-parity.md` §0); the oracle (`scripts/oracle/`: `golden.py`, `mpfr.py`, `rustsrc.py`, `gen.py`, `validate.py`, `digests.txt`): constants 5 rows and math 16,706, every row agreeing with the independent decimal model, a 4-of-4 mutation test, inputs and checks host-independent. Moved: `exact_lp.py` and `stats.py` to step 9 (probes 2–3, their first users); `surface_parity.py` and `rust_test_ledger.py` to M1 part 1 (the first ported module, as rasayan). Part 3 done 2026-12-02 (steps 6–8): `src/constants.cyr` and `src/genetics_data.cyr` generated from the spec's text (5 constants; the 21 amino-acid records, the 64 codons, the one-letter lookup, the three genetics enums with their serde names) with `[lib]` / `[lib.kimiya]` bundles committed; `validate.py` checks every data literal against a second reading of the source, `probe_tables.py` every compiled cell (860, identical on ELF, aarch64, PE); the parity harness (`tests/parity.tcyr`, rasayan's core copied) replays 5,213 rows ok, 0 failed, class C pending until M1, with a 3-of-3 mutation test; `scripts/gates.sh` green in 12 s with one parity summary across ELF, `--bounds`, PE and aarch64; CI replays on all three. Part 4 done 2026-12-02 (steps 9–10): the probes (`scripts/probes/run.sh`, in gates.sh and CI) — p1 u64 streams 10⁷ steps identical on three targets; p2 0 Poisson flips in 5·10⁷ PTRS draws (ADR 005 row 7); p3 `model_lp.py` vs `exact_lp.py` over 101,500 LPs, status identical but for 5 cases inside lp.rs's tolerances, objective ≤ 7.1·10⁻¹³, residual ≤ 1.6·10⁻¹¹ (ADR 006's FBA bounds), Bland's rule reached; p4/p5 0 heap growth; p6 kimiya 2.0.1 = 1.2.0's formulas on 2,018 calls; p8 the same f64 traps; p7 moved to M1's JSON part. Step 10: eight upstream drafts in `docs/development/issues/`. **M0 done.** | constants 5 (A); genetics_tables 298 (A); math 16,706 (C 11,796, B 1,148, A 3,762) | — | Rust record: 27 (1.1.0, 2026-11-19) | part 1: the scaffold also overwrote `docs/adr/README.md` (addendum drafted); part 2: the same-name feature defect (new draft); the corpus digests rest on correct rounding, so they hold on any host with a correct MPFR |
| M1 Foundation | ✅ part 1 done 2026-12-02: `src/error.cyr` (`enum JvnError`, the validators, `trajectory_capacity`), `src/mathx.cyr` + `src/mathx_data.cyr` vendored by `scripts/vendor_mathx.py` from kimiya 2.0.1 (38 functions, 32 tables) and pramana 2.0.1 (log1p, 6 functions) — ADR 006's amendment; `src/f64.cyr` and `src/u64.cyr` (the probe-verified helpers, out of the tests); every class-C row gated at 0 ulp on ELF, PE and aarch64; `log10` rows left `math.tsv` (kimiya's; probe 6); 5 of error.rs's 7 tests ported (the 2 serde ones with JSON). Part 2 done 2026-12-02: `src/rng.cyr` (the LCG, Knuth, PTRS, ln k! in rng.rs's operation order; golden `rng.tsv` 324 rows — 75 Poisson sequences, 5,700 draws — every one reproduced) and `src/numerics.cyr` (hisab 1.4.0's `rk4_step` / `rk4` / `rk4_trajectory` transcribed from the spec's text with caller-owned scratch; golden `numerics.tsv` 1,245 rows on jivanu's five right-hand sides, test-side until their modules port, all 0 ulp); all 7 of rng.rs's tests and a guard test that catches a stray write. Found and fixed: `work + n * 8` on a typed `*f64` stepped 8·n elements (CLAUDE.md's typed-pointer rule), caught by the harness's trajectory rows. Part 3 done 2026-12-02: `src/fmtf.cyr` (impetus 2.0.0's JSON form, 15 items, by `scripts/vendor_fmtf.py`; identical in code to rasayan's), `src/json.cyr` (rasayan's helpers plus bool, Vec<u64>, unit variants in both forms, newtype variants; readers on bayan, joined to `[deps] stdlib`), the error codec (ADR 005 row 11); golden `json.tsv` 31,404 rows from `model_json.py`, checked by `check_json.py` (exact fractions, a hand-written RFC 8259 parser; 9 of 9 mutations caught), every writer row byte-identical, 71 reader rows accepted against their notes (70 bayan limits, ADR 007; 1 port-own variant); probe 7: 1,155 documents of all 34 types, 0 differ on ELF, aarch64, PE; `tests/jivanu.fcyr` fuzzes the readers (50,000 inputs); error.rs's 2 serde tests; `scripts/surface_parity.py` and `scripts/rust_test_ledger.py` (`docs/development/rust-test-ledger.md`) in the gates and CI. **M1 done.** | error 62 (A); math 15,553 (C 10,643 at 0 ulp); rng 324 (A 42, C 282); numerics 1,245 (B); json 31,404 (A); harness 48,820 ok, 71 accepted, 0 pending | error.rs 7 of 7; rng.rs 7 of 7 (ledger: 14 of 393) | — | no separate dense MPFR sweep: the vendored code is byte-identical to kimiya's and pramana's (their sweeps cover it); kimiya + jivanu linked together pass the compiler's 128 KiB static-data advisory (two copies of the tables; ganita addendum) |
| M2 Growth | ✅ part 1 done 2026-12-02 (growth.rs). Part 1a: the 16 closed-form functions in `src/growth.cyr` (validators made branch-free so they inline), GrowthPhase and CompetitionOutcome generated into `src/growth_data.cyr` as `enum` blocks, GrowthPhase's codec (`_jvn_enum_name` / `_jvn_jr_enum`); `model_growth.py` and validate.py's exact-rational model agree on every row; tuple results and slices ADR 005 row 12. Part 1b: competition_outcome, competition_step and n_strain_competition_step with `_rk4` twins (the competition RHS moved into `src/`), gillespie_birth_death into a caller buffer, the three structs and four codecs; repeated keys modelled in both JSON models (bayan refuses them); ADR 005 row 12 extended (struct pointers, the flat interaction matrix, the RK4 scratch). Part 2 done 2026-12-02: biofilm.rs in `src/biofilm.cyr` with BiofilmStage generated into `src/biofilm_data.cyr`; at its third instance the data files' writer became `scripts/oracle/datafile.py` and the unit-enum codec one pair (`_jvn_enum_to_json_a` / `_jvn_enum_from_json_a`). Part 3 done 2026-12-02: taxonomy.rs in `src/taxonomy.cyr`, its four enums and the profile's field names in `src/taxonomy_data.cyr`; the predicates read from the source by both models; both JSON models read enum-valued fields; an out-of-range enum value ADR 005 row 13. **M2 done.** | growth 5,671 (C 1,155, B 3,744, A 772), biofilm 754, taxonomy 619, all at 0 ulp; harness 55,851 ok, 84 accepted | growth.rs 64 of 64 (competition and n-strain on both integrators); biofilm.rs 8 of 8; taxonomy.rs 14 of 14; integration 7, validation 2; lib.rs's doc test (ledger: 109 of 393) | monod 16 ns (Rust 4.16), exponential 63 ns (7.11), competition RK4 273 ns (132.5), n_strain_5 RK4 1.16 µs (195.5), gillespie_100 7.7 µs (813 ns) | surface parity: growth 43 of 43, biofilm 10 of 10, taxonomy 38 of 38 |
| M3 Metabolism | ✅ part 1 done 2026-12-02: lp.rs's simplex transcribed into `src/lp.cyr` (scratch from the caller's allocator); probe 3's families moved to `scripts/oracle/lp_grids.py`; `validate.py` adds a second transcription and the exact-rational check of ADR 006's bounds. Next: part 2 (metabolism.rs) Part 2a done 2026-12-02: metabolism.rs's kinetics (Michaelis–Menten, the inhibitions, Lineweaver–Burk, Hill and Emax), the ATP yields, the two enums, Reaction and MetabolicNetwork as Cyrius structs (ADR 005 row 14) with from_reactions, net_production, is_steady_state, net_atp and their codecs; `rustsrc.struct_fields` and model_json's nested kinds shared. Part 2b done 2026-12-02: FBA and FVA on src/lp.cyr, FbaResult and its codec, FVA's solves sharing one scratch block (`_jvn_lp_region_a`); the pivot's loops rewritten bit-identically (FBA 98 → 71 µs); ADR 006's FVA bound fixed. **M3 done.** | lp 1,103 (B), all bit for bit; worst objective error 6.9·10⁻¹⁵, residual 1.9·10⁻¹³; harness 56,954 ok, 84 accepted; metabolism 7,622 (C 568, B 5,110, A 1,944), every row; FBA objective ≤ 8.7·10⁻¹⁵, residual ≤ 2.9·10⁻¹⁴, FVA endpoints ≤ 9.7·10⁻¹⁴ against 1,594 exact LPs; harness 64,539 ok, 121 accepted | lp.rs 7 of 7; metabolism.rs 52 of 52, integration 4, validation 4 (ledger: 176 of 393) | michaelis_menten 16 ns, hill_equation 170 ns, net_production 59 ns, fba_core_17rxn 70.7 µs, fva_core_17rxn 2.73 ms (Rust 4.13 ns, 18.57 ns, 19.34 ns, 5.15 µs, 195 µs) | |
| M4 Genetics | ✅ done 2026-12-02: `src/genetics.cyr` (25 public functions; sequences on bytes into caller buffers, chars as scalar values, `jvn_dna_invalid_char` for the message's character: ADR 005 row 15); `src/genetics_data.cyr` with `enum` blocks, codon_degeneracy's counts and a generated base-index table (the four benches 2.4–3.3× faster); genetics_tables' rows through the ported functions | genetics 2,628 (B 1,004, A 1,624), genetics_tables 303, every row; 11 of 11 mutations caught; harness 67,172 ok, 121 accepted | genetics.rs 59 of 59, integration 4, validation 4 (ledger: 243 of 393) | gc_content_32bp 78 ns, translate_codon_to_aa 11 ns, reverse_complement_32bp 155 ns, translate_orf_324bp 1.69 µs (Rust 34, 3.8, 63, 365 ns) | |
| M5 Epidemiology & PK | ✅ part 1 done 2026-12-02: `src/epidemiology.cyr` (the closed forms; SIR, SEIR and SIRS steps and SIR/SEIR trajectories with their `_rk4` twins; the five structs' codecs), the right-hand sides moved into `src/`, `_jvn_rk4_trajectory_y`; the first ODE accuracy reference (ADR 006: observed order Euler 0.93–0.99, RK4 3.88–3.98 against a 50-digit decimal solution). Part 2 done 2026-12-02: `src/pharmacokinetics.cyr` (the closed forms with the oral exp_m1 switch, the k_a = k_e limits and Tmax's ln_1p; both AUCs; the two-compartment step with its `_rk4` twin; the two structs' codecs), `tests/parity_systems.cyr` removed; the step's local order against the exact biexponential (ADR 006: Euler 1.89–1.99, RK4 4.95–4.99). Part 3 done 2026-12-02: `src/resistance.cyr` (the kill curves, the transfer rate, the FIC index and its classes, the checkerboard into a caller buffer, the enums' and CheckerboardResult's codecs; ADR 005 row 16), `_jvn_f64p` extracted into `src/f64.cyr`. Part 4 done 2026-12-02: ADR 006's closed-form row (M2–M5) — `scripts/oracle/closed_forms.py` sets every value of the 47 closed forms against its exact formula (fractions, or decimal at adaptive precision) and bounds e / (1 + κ + A) per function; the logistic form's cancellation at n₀ > K recorded. **M5 done.** | epidemiology 2,918 (B 2,814, A 104), pharmacokinetics 2,893 (B 1,672, C 1,178, A 43), resistance 2,019 (C 585, B 976, A 458), every row; 11, 11 and 13 mutations caught; harness 74,986 ok, 137 accepted; closed forms: 13,348 values, 79.0 % correctly rounded, every one within its bound (worst c 2.70), 13 of 13 mutations caught | epidemiology.rs 31 of 31, pharmacokinetics.rs 29 of 29, resistance.rs 21 of 21, integration 7, validation 7 (ledger: 338 of 393) | sir_step 300 ns, sirs_step 457 ns, sir_trajectory_1000 233 µs on RK4 (Rust 95.2 ns, 104.5 ns, 52.4 µs); Euler 55 ns, 67 ns, 57 µs; iv_bolus 68 ns, oral_concentration 138 ns, oral_tmax 76 ns (Rust 9.55, 18.83, 8.49 ns); fic_index 21 ns, kill_curve 78 ns (Rust 5.15, 13.12 ns) | |
| M6 Stochastic | ✅ part 1 done 2026-12-02: `src/stochastic.cyr` (Gillespie's SSA and tau-leaping on the propensity callback, trajectories as rows in a caller buffer, the scratch the caller's; StochasticReaction's and StochasticState's codecs; ADR 005 row 17); both Python samplers pass a non-finite PTRS k through (tau-leaping's λ = +∞). Part 2 done 2026-12-02: ADR 006's sampler and SSA row — 17 histogram rows (the samplers' draws, the SSA's and growth's Gillespie's final populations) against their exact laws in `scripts/oracle/stats.py`, χ² p ≥ 10⁻³ and |z| ≤ 4. **M6 done.** | stochastic 549 (C 223, A 326), every row; 13 mutations caught; three constructed seeds (the clamp, the strict selection, the `rposition` fallback); harness 75,547 ok, 142 accepted; 17 histogram rows, p 0.033–0.979, |z| ≤ 1.92; 8 of 8 planted sampler and SSA bugs caught | stochastic.rs 17 of 17 (ledger: 355 of 393) | gillespie_ssa_100 14.3 µs, tau_leaping_1e6_pop 6.07 µs (Rust 2.51 µs, 817.73 ns) | surface parity: stochastic 8 of 8 |
| M7 Bridges | ✅ part 1 done 2026-12-02: `src/bridge.cyr` (bridge.rs's 15 base bridges: both time-kill curves on one trapezoid integrator into a caller buffer, the PK/PD indices, multi-dosing, the trough, the biofilm bridges, the PAE, the ODE step; TimeKillPoint's and OralTimeKillParams' codecs; ADR 005 row 18), `src/bridge_data.cyr` (the stage tables from the source's `match` arms); ADR 006: bridge's 11 closed forms and the trapezoid's order; `steady_state_trough`'s cancellation recorded. Part 2 done 2026-12-02: `src/bridge_kimiya.cyr` (the four kimiya bridges, `[lib.kimiya]`'s only addition, on kimiya 2.0.1; a kimiya refusal is `JVN_ERR_COMPUTATION_ERROR`: ADR 005 row 10), replayed by a second harness that links kimiya (`tests/parity_kimiya.tcyr`; the main one skips its module); ADR 006: their closed forms and the Arrhenius ratio's range finding; surface parity checks the feature's functions live only in the profile's file. **M7 done.** | bridge 3,357 (C 2,260, B 1,047, A 50), every row at 0 ulp; 14 + 6 mutations caught (golden), 12 (port); closed forms 2,459 values within their bounds (worst c 0.746); trapezoid order 2.000; harness 78,902 ok, 144 accepted; bridge_kimiya 1,064 (C 838, B 226) at 0 ulp, 8 + 4 golden and 7 port mutations caught, closed forms 879 values within their bounds (worst c 0.869); kimiya harness 1,064 ok | bridge.rs 37 of 37, validation 1 (ledger: 393 of 393) | biofilm_kill_curve 22 ns, iv_time_kill_100 26.6 µs, multi_dose_concentration_30 407 ns (Rust 11.39 ns, 2.65 µs, 47.51 ns); 27 of 27 twins | surface parity: bridge 25 of 25, the 4 kimiya functions in `src/bridge_kimiya.cyr` only |
| M8 Release 2.0.0 | ✅ part 1 done 2026-12-02: the example — `docs/examples/basic.cyr` (`examples/basic.rs` on `dist/jivanu.cyr`, Rust's `?` as `need`, `{:.p}` exact on the bundle's bignums) and `docs/examples/basic.expected`, written by `gen.py` (its first extra, `emit/x_example.py`) from the golden models; gated byte for byte on ELF, aarch64 and PE (`scripts/gates.sh`, CI's test jobs). Part 2 done 2026-12-02: `docs/guides/migration-2.0.md` (ADR 005's rows; the consumer's `[deps.jivanu]` checked on a scratch consumer of each profile), the README, the getting-started guide, CONTRIBUTING, SECURITY, `docs/architecture/001-…`, the benchmark summary (median 5.7×). Part 3 done 2026-12-03: `VERSION` 2.0.0, the CHANGELOG's 2.0.0 section, `release.yml` on CI's toolchain step with `--locked` deps and the bundles checked; rehearsed on a clean tagged copy with the installer's 6.7.18 (bit-identical to the local toolchain). **M8 done: the port is complete.** | basic.expected 6 lines, identical on three targets on the first run | 393 of 393 + the doc test + the example | 27 of 27 | |
