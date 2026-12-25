# scripts/oracle — jivanu's reference: the golden corpus and its checks

The reference is **accuracy** (ADR 004, ADR 006): every golden value is its function evaluated in binary64 with
correctly rounded primitives, in the operation order of jivanu 1.1.0's source — never an implementation's printed
bits. jivanu 1.1.0 is the **functional spec**: these tools read it as recorded facts (`spec_facts.txt`, below; its
source was `rust-old/` until 2026-12-03) and run no Rust; no cargo step,
crate or binary exists in the tooling. The parity harness (`tests/parity.tcyr`, M0 step 7) replays every row against
the Cyrius port; `bridge_kimiya.tsv` is replayed by the second harness, `tests/parity_kimiya.tcyr` (M7 part 2), which
links kimiya for `[lib.kimiya]`'s bridges and skips every other module, as the first skips that one.

```sh
python3 -I -B scripts/oracle/gen.py --write .         # write tests/golden/ (never committed; ~0.5 s)
python3 -I -B scripts/oracle/validate.py .            # every row against the independent model
python3 -I -B scripts/oracle/gen.py --digests .       # the corpus matches digests.txt
python3 -I -B scripts/oracle/gen.py --check .         # regenerate in memory: byte-identical to disk
python3 -I -B scripts/oracle/mpfr.py                  # the MPFR binding's self-checks
python3 -I -B scripts/oracle/probe_tables.py . --all-targets   # every generated cell, compiled, on three targets
```

After a deliberate change to an emitter: `--write`, `validate.py`, then `--write-digests` and commit `digests.txt`.

## The spec's facts (2.0.x: the reference without `rust-old/`)

`spec.py` records what the tooling reads from the frozen crate, so the reference outlives it.
- **The file:** `spec_facts.txt`, one line a call: `<reader>(<arguments>)<TAB><answer as a Python literal>`. The
  answers are numbers, names, tables and short strings, never the Rust text.
- **The readers:** each is a function decorated `@spec.fact(name)`: `rustsrc.py`'s, and those in the models and
  emitters.
- **The drift guards** (expressions asserted present in the spec's text) are facts too. They record `True` once
  checked.
- **`JIVANU_SPEC`:**
  - unset (the default) replays the record, and a call it does not hold raises;
  - `check` recomputes every fact from `rust-old/` and must equal the record (both need `rust-old/` restored from
    commit `3425fc7`: it was deleted in `b8ce9b2`);
  - `freeze` recomputes and records.
- **Status (2.0.x parts 2a–2c; [ADR 008](../../docs/adr/008-the-reference-without-rust-old.md)):** every fact the
  tooling needs is recorded (126): `gen.py`'s, `validate.py`'s, the probes', surface parity's and the ledger's.
  - `validate.py`'s readings stay its own: its line scans and text splits are separate facts (`validate.*`,
    `check_json.*`) from `rustsrc.py`'s (`rustsrc.*`). The two readings were compared when recorded and are kept
    apart.
  - On a copy of the tree without `rust-old/`, `gen.py --write` regenerates every golden file with every digest as
    recorded, and `validate.py` prints the same report as in the full tree.
  - The probes' references and the full gates run on that copy too.
  - Surface parity and the ledger now check the record: every public Rust item keeps its `jvn_` name, and every Rust
    test keeps its port.
  - `rust-old/` was deleted on 2026-12-03. The tables below still name the files each reader read; every such reading
    now replays from `spec_facts.txt`.

## Two independent models

| | `gen.py` (writes the rows) | `validate.py` (checks every row) |
|---|---|---|
| transcendentals (class C), √ | MPFR 4.x through ctypes (`mpfr.py`): 53 bits, binary64's exponent range, `mpfr_subnormalize` | Python's `decimal` (libmpdec; `exp`, `ln`, `log10`, `sqrt` correctly rounded at any precision) rounded to binary64 by Ziv's method; true ties in `pow` settled exactly with fractions (integer and dyadic exponents, `2^j`-th roots) |
| arithmetic (B), semantics (A) | Python's binary64 arithmetic and Rust's rules written out | exact rationals (`fractions`), bit-level IEEE rules and a hand-rounded `u64 → f64` |
| constants | `rustsrc.py`'s reader of `rust-old/src` | its own reader, with its own completeness count |
| JSON (serde_json's text and decisions) | `model_json.py`: Python's `repr` digits, `json.dumps`, the `json` module with serde's rules (rasayan's model) | `check_json.py`: shortest digits by exact-fraction search, a byte-level escaper, a hand-written RFC 8259 parser, decimal → binary64 by fractions; the reader-limit notes re-derived |
| growth's closed forms | `model_growth.py`: Python's binary64 operators, exp and ln from MPFR | each + − × ÷ an exact rational rounded once (IEEE's zero, infinity and NaN rules written out), the decimal exp and ln, growth.rs's formulas transcribed again |
| the simplex (lp.rs) | `model_lp.py`, lp.rs in binary64 | a second transcription (row lists, its own loops), and `exact_lp.py` for the status and ADR 006's bounds |
| epidemiology's models | `emit/m_epidemiology.py`: Python's binary64 operators for the closed forms and Euler, `model_rk4.py` for the twins | exact rationals and the bit-level max, its own RK4 (`_rk4_points`, `_deriv`), and a 50-digit `decimal` RK4 reference for the observed order |
| pharmacokinetics' models | `emit/m_pharmacokinetics.py`: Python's binary64 operators, exp, exp_m1, ln and ln_1p from MPFR, `model_rk4.py` for the two-compartment RK4 twin | exact rationals and the decimal exp, exp_m1, ln and ln_1p, its own Euler and RK4 (`_pk_two`), and the exact biexponential solution (Sylvester's formula, 50-digit `decimal`) for the local order |
| resistance's models | `emit/m_resistance.py`: Python's binary64 operators and comparisons, exp from MPFR; CheckerboardResult's JSON through `model_json.py`'s kinds (`matrix`, `enum`) | exact rationals and the decimal exp; every comparison on an IEEE ordering key of the bits; the checkerboard cell by cell from f64::MAX; the JSON by `check_json.py`'s reader of the fields' Rust type text, DrugInteraction as a unit enum |
| stochastic.rs's simulators (M6 part 1) | `emit/m_stochastic.py`: Python's binary64 operators, the LCG and Poisson sampler from `model_rng.py`, ln from MPFR; the propensities from the golden format's two families (mass action, a constant vector) | exact rationals and the decimal ln, its own LCG and sampler (`_Rng`), every comparison on the IEEE ordering key, the populations exact integers saturated by hand; the JSON by `check_json.py`'s reader and writer of the fields' Rust type text (`usize` and `i64` since M6) |
| genetics' behaviour | `emit/m_genetics.py`: Python's binary64 operators and int-to-float, byte loops, `bytes.decode` for the offending character, rustsrc.py's tables | genetics_spec's line-scan tables, exact rationals, `u64_as_f64`, its own byte loops and UTF-8 lead-byte decoder |
| metabolism's kinetics, network, FBA and FVA | `emit/m_metabolism.py`: Python's binary64 operators, `pow` from MPFR, `from_reactions` on a dict index, FBA and FVA on `model_lp.py`; the nested JSON through `model_json.py`'s kinds | exact rationals and the decimal `pow`; `from_reactions` by a list scan, each cell folded per metabolite; FBA and FVA on its own lp.rs transcription, then against `exact_lp.py` (every FVA endpoint as its own exact LP); the struct fields, `const fn` literals and enums by its own line scans; the JSON by `check_json.py`'s reader of the fields' Rust type text |
| bridge.rs's kimiya bridges (M7 part 2) | `emit/m_bridge_kimiya.py`: kimiya 1.2.0's three functions as `rust-old/spec/kimiya-1.2.0` writes them (its expressions asserted, GAS_CONSTANT read from `element.rs`), exp and log10 from MPFR; jivanu's functions from their emitters | its own reading of the spec (GAS_CONSTANT by a line scan), exact rationals and the decimal exp and log10, `_gr_eval`'s cardinal pH, `_mb_eval`'s Michaelis–Menten, `_pk_eval`'s elimination rate |
| bridge.rs's bridges (M7 part 1) | `emit/m_bridge.py`: Python's binary64 operators, exp and ln from MPFR, the models of what bridge.rs calls imported from their emitters (`m_pharmacokinetics`, `m_resistance`, `m_biofilm`, `model_growth`, `m_metabolism`); the stage tables from `rustsrc.fn_match` | exact rationals and the decimal exp and ln on this file's own models of the modules called (`_pk_eval`, `_rs_kill`, `_bf_eval`, `_gr_monod`, `_mb_eval`); every comparison on the IEEE ordering key; the stage tables by its own line scan of the `match` arms; the time-kill trapezoid's order against the exact integral (50-digit `decimal`) |
| classes | as emitted | fixed per function: a row's class may not be widened |
| ADR 006's sampler and SSA reference (M6 part 2) | — | `stats.py`: each histogram row (the samplers' draws, the SSA's and growth's Gillespie's final populations) against its exact law — Poisson, binomial, Yule, Kendall's birth–death — by χ² p ≥ 10⁻³ and the moments' z-scores within ±4 |
| ADR 006's closed-form reference (M5 part 4; bridge's at M7) | — | `closed_forms.py`: each of the 62 closed forms of M2–M5 and M7 evaluated exactly at a row's inputs (fractions, or `decimal` from 60 digits until two evaluations agree to 40; a guard the source decides on a rounded value taken as it does), the golden value's error in ulp over 1 + κ + A within its fixed bound |

Neither imports the other's models; they share only the token codec (`golden.py`). A mutation test (an `exp` output
1 ulp off, the exact tie `pow(9·2⁻⁴³⁰, 2.5)` rounded as glibc rounds it, a wrapped `saturating_mul`, a class widened
from C to D) fails `validate.py` on every one; so do nine JSON mutations (a digit, the exponent form, a hex case, a sign,
a read value, a refusal flipped, a reader-limit note dropped or wrong, an error message), and twelve metabolism ones (an
ulp in five kinetics and three network functions, a steady-state answer, a written flag, a read flag, an ATP yield, an
ADR 005 row 14 note relabelled) and eight FBA/FVA ones (a flux, an objective, a feasibility flag, each end of an FVA
range, an error variant, FbaResult's text and a read flag), eleven genetics ones, eleven epidemiology ones, eleven
pharmacokinetics ones and thirteen resistance ones (an ulp in each closed form and a checkerboard cell, a class at a
threshold, a min_fic, the zero grid's class, a written digit, a ragged read's note relabelled or dropped, an enum
refusal), and thirteen stochastic ones (an event time an ulp off, a population off by one, the `rposition` fallback and
a u2 = 0 draw choosing another reaction, an error after rows reported as a trajectory, max_events 0 calling the
propensity, a λ = ∞ draw flipped, the last leap left unshortened, a leap's row dropped, a change's sign and a NaN time
written wrong, a read species changed, a reader-limit note dropped), and fourteen bridge ones (an ulp in T>MIC,
Cmax/MIC, the trough, a time-kill survival and an oral concentration, a Some read as None, a superposition term or a
curve's last point dropped, a stage's multiplier, the kill curve at another stage's, the ODE step unclamped, a −0
written +0, a written digit, an error read as a value). Thirteen more fail `closed_forms.py` alone, as a
misreading shared by both models would (a constant misread, a formula, a guard dropped, a spurious underflow or
overflow, values past their bound, a function's rows gone), and eight fail `stats.py` (M6 part 2: Knuth's k for k − 1,
PTRS's squeeze bound, its ln(1/α), its untested slow path, the SSA's waits, its threshold, a birth rate, its own Yule
law), and six fail the bridge references alone (M7 part 1: T>MIC's ln, the trough's e^(−kτ) factor, a dose dropped,
log₁₀ for ln, the ODE's growth sign — `closed_forms.py` — and the trapezoid read as the left rectangle rule, observed
order 1). The kimiya bridges (M7 part 2): eight fail model 2 (an ulp in each, the zero-rate guard's 0 written 1, ∞/∞'s
NaN written ∞, a kimiya refusal read as a value, michaelis_menten's refusal dropped) and four `closed_forms.py` alone
(GAS_CONSTANT as 8.314, the pH as −ln[H⁺], the half-life as 1/k, the modifier inverted).

## The golden format (format 1, `golden.py`)

One row per call: `fn <TAB> class <TAB> inputs <TAB> outputs <TAB> note`. Tokens: `f:<16 hex>` an f64's bits;
`i:<decimal>` an integer (a u64 as unsigned decimal); `e:<Enum>.<Variant>`; `s:<pct>` percent-encoded bytes; `n:`
None; `E:<Variant>` an `Err(JivanuError::<Variant>)`; `v:<len>` a sequence whose elements follow. A NaN output
matches any NaN (Rust specifies no payload). The note is for review only.

The header carries no library version: a correctly rounded value is the same under every MPFR, so `digests.txt` holds
on any host with a correct MPFR (CI's runner included). A digest mismatch is a changed emitter, a changed spec reading,
or an incorrect library.

## What's generated (M0 step 5)

| File | Rows | What it is |
|---|---|---|
| `tests/golden/constants.tsv` | 5 | every `const`/`static` item of the library code (lp's `EPS`, `DEGENERATE_SWITCH`; rng's `LCG_MULTIPLIER`, `TWO_POW_31`, `PTRS_THRESHOLD`), class A, with a completeness proof (`emit/m_constants.py`) |
| `tests/golden/math.tsv` | 15,553 | every std operation the library calls (port plan §7.1), over special values and each call site's range (`emit/m_math.py`): C — `exp` 2,374, `ln` 2,452, `exp_m1` 1,575, `ln_1p` 1,618, `powf` 2,624 (`log10` is kimiya's: probe 6); B — `sqrt` 822, `powi(x, 2)` 326; A — `floor` 724, `max`/`min` 876 each, `clamp` 225, `abs`/`neg` 22 each, `is_nan`/`is_finite` 25 each, `f64 as u64` 148, `u64 as f64` 217, u64 `saturating_add`/`_sub`/`_mul` 181 each, `i64::unsigned_abs` 8, `.sum()` 51 |
| `tests/golden/error.tsv` | 62 | M1 part 1: error.rs — the four variants by code, the three validators over the special values, `trajectory_capacity` around `isize::MAX / 64` and the u64 edges (`emit/m_error.py`) |
| `tests/golden/genetics_tables.tsv` | 303 | M0 step 6: every cell of genetics.rs's tables through the Rust API's names — the seven `AminoAcid` methods × 21 variants, `translate_codon_to_aa` × 64, `from_one_letter` over both cases, `*`, invalid and (M4) non-ASCII characters, the three enums' variants by value (`emit/m_genetics_tables.py`); from M4 the harness answers each through the ported function |
| `tests/golden/epidemiology.tsv` | 2,927 | M5 part 1: epidemiology.rs (`emit/m_epidemiology.py`) — the closed forms, every step and the SIR/SEIR trajectories on both integrators (`[hisab]` rows the RK4 twins, on `model_rk4.py`), the convergence families validate.py checks for each integrator's observed order against a 50-digit `decimal` RK4 reference (ADR 006), the five structs' JSON; B 2,823, A 104 |
| `tests/golden/pharmacokinetics.tsv` | 2,893 | M5 part 2: pharmacokinetics.rs (`emit/m_pharmacokinetics.py`) — the closed forms over seeded points, every special value and both sides of each branch (oral_concentration's `x < 1` and `k_a = k_e`, oral_tmax's `|ratio| < 0.5`), auc_trapezoidal and auc_iv_bolus, two_compartment_step on both integrators (`[hisab]` rows the RK4 twin), plasma_concentration, the step family validate.py checks for each integrator's local order against the exact biexponential (ADR 006), the two structs' JSON; B 1,672, C 1,178, A 43 |
| `tests/golden/resistance.tsv` | 2,019 | M5 part 3: resistance.rs (`emit/m_resistance.py`) — the kill curve and the Bliss combination (C), the transfer rate, the FIC index and fic_interaction (B), classify_interaction (A), over seeded points, every special value and both sides of each switch (concentration = MIC, the FIC thresholds 0.5, 1 and 4, sums that round onto them); the checkerboard on 168 grids (the Rust tests', every refusal, zero and −0 wells, overflow to inf, seeded dilution series); the enums and the JSON of the enums and CheckerboardResult, a ragged grid's reader row keeping serde's reading and naming the port's (ADR 005 row 16); C 585, B 976, A 458 |
| `tests/golden/stochastic.tsv` | 554 | M6 part 1: stochastic.rs (`emit/m_stochastic.py`) — `gillespie_ssa` (148 runs) and `tau_leaping` (75), class C, each trajectory row by row from one of the golden format's two propensity families (mass action, a constant vector; the harness implements both as callbacks): the Rust tests' and benchmarks' runs, every refusal (before any event and after some), max_events 0 and usize::MAX, totals of +0, of −0 terms and of +∞, saturation at u64::MAX with changes of i64::MIN and i64::MAX, no species, three constructed seeds (u1 = 0, u2 = 0, and the `rposition` fallback at a subnormal total), tau-leaping's λ around PTRS_THRESHOLD, subnormal, 10¹⁸, past 2⁶⁴ and +∞ (a draw of 0 or u64::MAX), the shortened last leap, seeded networks; StochasticReaction's and StochasticState's JSON (A), 5 ADR 007 reader-limit rows; M6 part 2: five final-population histograms of 2,000 runs (the SSA's pure death, pure birth and birth–death, growth's Gillespie's birth–death and pure death; C), which `stats.py` sets against the exact laws; C 228, A 326 |
| `tests/golden/genetics.tsv` | 2,628 | M4: genetics.rs's behaviour (`emit/m_genetics.py`) — the closed forms (B), GC content, the offending character, reverse complement, codon translation in every case pattern, ORFs, protein weights (B) over every kind of invalid byte and 10⁵-base inputs, codon degeneracy, the enums' JSON; `validate.py` checks each on its own line-scan tables and exact rationals |
| `tests/golden/bridge.tsv` | 3,357 | M7 part 1: bridge.rs's base bridges (`emit/m_bridge.py`) — the PK/PD indices, the trough, the biofilm bridges, the PAE and the ODE step over 200 seeded points each, every special value per argument and the guards' edges (C₀ on the MIC and a C₀ that rounds onto it, Cmax on it, a dose time that rounds); `multi_dose_concentration` (329 rows, up to 40 doses and u64::MAX); the stage tables (A); `iv_time_kill` (105 runs) and `oral_time_kill` (103), every point (14,129 in all): Rust's tests' and benchmarks' runs, steps 0 to 500, the step limit, every refusal, a time or a C₀ that overflows, an underflowing survival, and the convergence family `validate.py` checks for the trapezoid's order (ADR 006); TimeKillPoint's and OralTimeKillParams' JSON (2 ADR 007 reader-limit rows); C 2,260, B 1,047, A 50 |
| `tests/golden/bridge_kimiya.tsv` | 1,064 | M7 part 2: bridge.rs's four kimiya bridges (`emit/m_bridge_kimiya.py`), `[lib.kimiya]`'s, over 200 seeded points each, every special value per argument and the edges (the Rust tests' calls; an exponent −Ea/(R·T) that underflows — the zero-rate guard's 0 at T = T_ref — or overflows; [H⁺] on a cardinal bound and above 1; a scaled V_max of 0; a half-life that overflows or is subnormal); replayed by `tests/parity_kimiya.tcyr`, the harness that links kimiya; C 838, B 226 |
| `tests/golden/rng.tsv` | 336 | M1 part 2: rng.rs on `model_rng.py` — the LCG's state and uniform after n steps (42, A), 75 Poisson sequences of 50 or 1,000 draws across λ (C), ln k! (207, C); M6 part 2: 12 Poisson histograms of 20,000 draws, λ = 0.5 … 10⁹ (C), which `stats.py` sets against the exact pmf (ADR 006) |
| `tests/golden/numerics.tsv` | 1,245 | M1 part 2: hisab 1.4.0's `rk4` (1,200) and `rk4_trajectory` (45) on jivanu's five right-hand sides (`model_rk4.py`), class B |
| `tests/golden/json.tsv` | 31,404 | M1 part 3: serde_json 1.0.154's text for f64 (25,213), String (222), u64 (355), i64 (600), bool, Vec<f64>, Vec<u64> and JivanuError, and its reading decisions on 4,992 documents (`emit/m_json.py`, `model_json.py`), class A; a reader row the port reads otherwise (ADR 007's reader limits, ADR 005 row 11's own variants) keeps serde_json's decision and names the port's tokens in its note |
| `tests/golden/growth.tsv` | 5,685 | M2 parts 1a–1b: growth.rs's 16 closed-form functions (200 seeded points each, every special value per argument, the branch edges; 73 multi-species cases), competition_outcome, competition_step and n_strain_competition_step with their `[hisab]` RK4 rows, gillespie_birth_death (68 runs, 5,300 events), the enums' values and the four types' JSON (`emit/m_growth.py`, `model_growth.py`); classes C 1,155, B 3,750, A 780 |
| `tests/golden/biofilm.tsv` | 754 | M2 part 2: biofilm.rs's quorum_sensing (A), diffusion_through_matrix and attachment_rate (B), over 200 seeded points each, every special value per argument and the edges; BiofilmStage's values and JSON (`emit/m_biofilm.py`, its model written there) |
| `tests/golden/taxonomy.tsv` | 619 | M2 part 3: every taxonomy predicate on every variant and on all 120 MicrobialProfiles (read from the source's `matches!` by both models), the enums' values, and the JSON of the four enums and the profile (`emit/m_taxonomy.py`), class A |
| `tests/golden/lp.tsv` | 1,103 | M3 part 1: lp.rs's simplex on probe 3's six families (`lp_grids.py`) and every edge (`emit/m_lp.py`, `model_lp.py`), class B; `validate.py` checks each with a second transcription and against exact rationals (ADR 006's FBA bounds) |
| `tests/golden/metabolism.tsv` | 7,628 | M3 parts 2a–2b: metabolism.rs's kinetics (200 seeded points each, every special value per argument, the edges; Michaelis–Menten, the inhibitions and Lineweaver–Burk class B, Hill and Emax class C), the ATP yields read from their `const fn`s, `from_reactions` on 138 networks, `net_production` / `is_steady_state` / `net_atp` on them and on misshapen copies, FBA on 368 problems and FVA on 135 (the Rust tests', the core network, every refusal, futile cycles, networks from probe 3's families D and B), the enums and the JSON of the enums, Reaction, MetabolicNetwork and FbaResult (`emit/m_metabolism.py`); a network row's note names the network instead of spelling it out; a ragged matrix's reader row keeps serde's reading and names the port's (ADR 005 row 14); `validate.py` checks FBA and FVA against exact rationals too (ADR 006) |
| `src/constants.cyr` (committed) | 5 | the generated constants (`_JVN_<MODULE>_<NAME>`) |
| `src/genetics_data.cyr` (committed) | 53 items | the genetics enums with their serde names (as `enum` blocks since M4), the amino-acid columns, the codon table, the one-letter lookup, codon_degeneracy's counts and each byte's base index (M4) |
| `src/growth_data.cyr` (committed) | 2 enums, 3 field lists | growth.rs's GrowthPhase and CompetitionOutcome as `enum` blocks with their serde names, and the three structs' field names |
| `src/biofilm_data.cyr` (committed) | 1 enum | biofilm.rs's BiofilmStage with its serde names (the data files' form: `datafile.py`) |
| `src/taxonomy_data.cyr` (committed) | 4 enums, 1 field list | taxonomy.rs's Domain, GramStain, CellShape and OxygenRequirement with their serde names, and MicrobialProfile's field names |
| `src/epidemiology_data.cyr` (committed) | 5 field lists | epidemiology.rs's SirState, SeirState, SeirParams, SirsState and SirsParams field names |
| `src/pharmacokinetics_data.cyr` (committed) | 2 field lists | pharmacokinetics.rs's TwoCompartmentState and TwoCompartmentParams field names |
| `src/resistance_data.cyr` (committed) | 2 enums, 1 field list | resistance.rs's AntibioticClass and DrugInteraction with their serde names, and CheckerboardResult's field names |
| `src/stochastic_data.cyr` (committed) | 2 field lists | stochastic.rs's StochasticReaction and StochasticState field names |
| `src/bridge_data.cyr` (committed) | 2 tables, 2 field lists | bridge.rs's stage tables (each `match` arm's literal, indexed by BiofilmStage) and TimeKillPoint's and OralTimeKillParams' field names |
| `src/metabolism_data.cyr` (committed) | 2 enums, 4 yields, 3 field lists | metabolism.rs's InhibitionType and FermentationType with their serde names, the ATP yields of its four `const fn`s, Reaction's, MetabolicNetwork's and FbaResult's field names |
| `tests/golden/modules.txt` | — | the modules the harness replays |
| `docs/examples/basic.expected` (committed) | 6 lines | M8 part 1: `rust-old/examples/basic.rs`'s output from the golden models (`emit/x_example.py`, an extra: basic.rs's lines asserted in its text, each value as Rust's `{:.p}`); `scripts/gates.sh` builds `docs/examples/basic.cyr` on `dist/jivanu.cyr` and compares its output byte for byte on x86_64 ELF, aarch64 and PE |

Each module from M1 on adds an emitter (`emit/m_<module>.py`): a Python transcription of the module's source in its
operation order, every primitive through `mpfr.py`, plus its data file when it has tables (`src/<module>_data.cyr`,
committed, checked by `--check`).
