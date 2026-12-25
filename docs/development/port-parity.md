# jivanu port parity — measured baselines

Measurements the port plan's parity policy (§5) and accuracy references (§5.1) rest on, recorded as they are taken.
Each section names the probe or step that produced it and how to reproduce it. No Rust is run (ADR 004): Rust's side
is always re-derived from its documented semantics or the spec's source text, in Python.

Each section stands as it was measured on its date. §13 says what 2.1.0 changed: the stdlib's own functions in place
of several helpers and of the two vendored files (`src/mathx*.cyr`, `src/fmtf.cyr`) that §§0, 2, 4 and 12 describe.

## 0. Math check: Cyrius against Rust's semantics (M0 step 4, 2026-12-02)

Probe `scripts/probes/p0_math.cyr` (Cyrius 6.7.18, x86_64 Linux), checked by `scripts/probes/p0_math_check.py`:

```sh
cyrius build scripts/probes/p0_math.cyr build/p0_math && ./build/p0_math > build/p0_math.out
python3 -I -B scripts/probes/p0_math_check.py build/p0_math.out
```

Each output line is `<kind> <op> <args> = <result>` in 64-bit patterns: **H** a candidate `_jvn_*` helper (must give
Rust's answer), **L** a literal as compiled (must be the correctly rounded binary64), **S** a stdlib builtin beside
the helper (informational). The checker re-derives Rust's answer for every line with exact integers and IEEE binary64
(its docstring names the source of each rule) and accepts any NaN pattern where Rust's result is NaN.

**Result: 1,272 lines; every H and L line agrees (0 failures).**

### 0.1 Where the stdlib differs from Rust (the S lines)

| Operation | Stdlib | Rust 1.100 | Lines that differ | Port |
|---|---|---|---|---|
| `max` / `min` | `f64_max` / `f64_min`: a NaN **second** operand is returned | a NaN operand is ignored | 20 of 144 each | `_jvn_max` / `_jvn_min` |
| ±0 in `max` / `min` | the second operand | the second operand (rasayan's measurement of rustc 1.100's lowering) | 0 | same |
| `clamp` | `f64_clamp`: the same two comparisons | NaN passes, −0 kept | 0 of 72 | either; `_jvn_clamp` written out |
| `f as u64` | `f64_to`: signed truncation (±∞ → i64::MAX/MIN, negatives kept, ≥ 2⁶³ → i64::MAX) | saturating: NaN and < 1 → 0, ≥ 2⁶⁴ → u64::MAX, [2⁶³, 2⁶⁴) exact | 10 of 20 | `_jvn_f64_to_u64` |
| `u as f64` | `f64_from`: signed (a u64 ≥ 2⁶³ reads as negative) | unsigned, round to nearest even | 11 of 16 | `_jvn_u64_to_f64` |
| negation | `0.0 - x` gives +0 for x = +0 | `-x` gives −0 | 1 of 3 | unary minus on a typed f64 |

### 0.2 What agrees as is (H lines on builtins and operators)

- **Typed f64 comparisons** are IEEE: every comparison with NaN is false except `!=`; `+0 == −0` (96 lines).
- **`f64_floor`** is IEEE floor: −0 kept, floor(−0.3) = −1, ±∞/NaN unchanged, 2⁵² − 0.5 and −(2⁵² − 0.5) exact
  (22 lines) — the port's floor for PTRS.
- **`x * x`** is `powi(x, 2)` (rustc expands it inline; jivanu's only `powi` exponent is 2).
- **`is_nan` / `is_finite`** as `x != x` and `(x − x) == 0.0` agree with Rust on every special value and a
  signalling-NaN pattern (26 lines).
- **The LCG is bit-exact on i64 words**: `*` and `+` wrap as `wrapping_mul` / `wrapping_add`, and `>>` is the logical
  shift, so `state >> 33` is Rust's. States and uniforms after steps 1, 2, 3, 10 and 1,000 for seeds 0, 1, 42, 2⁶³
  and u64::MAX all agree (50 lines).
- **`.sum()` seeded at −0.0**: the empty sum is −0, (−0) + (−0) = −0, (−0) + (+0) = +0, 1 + (−1) = +0 (6 lines).
- **Literals are correctly rounded**: `0.000000000000001`, `0.000000001`, `0.0000001` are the bits of 1e-15, 1e-9 and
  1e-7 (the spec's only exponent literals: growth, stochastic, lp, metabolism); `18.015`, `2147483648.0`, `30.0` and
  the LCG multiplier compile exactly.

### 0.3 What the port's helpers must do (M1, `src/mathx.cyr` and `src/u64.cyr`)

| Helper | Must reproduce | Form (from the probe) |
|---|---|---|
| `_jvn_max(a, b)` / `_jvn_min(a, b)` | a NaN operand ignored; equal operands give `b` | `b` NaN → `a`; else `a > b ? a : b` (`<` for min) |
| `_jvn_clamp(x, lo, hi)` | `x < lo → lo`, then `x > hi → hi`; NaN passes | the two comparisons (no panic branch: the spec's bounds are literals) |
| `_jvn_is_nan(x)` / `_jvn_is_finite(x)` | Rust's predicates on every pattern | `x != x`; `(x − x) == 0.0` |
| `_jvn_powi(x, 2)` | one rounding | `x * x` |
| `_jvn_f64_to_u64(x)` | the saturating cast | NaN or `x ≤ −1` → 0; `x < 2⁶³` → `f64_to(x)`; `x ≥ 2⁶⁴` → u64::MAX; else `f64_to(x − 2⁶³) \| 2⁶³` |
| `_jvn_u64_to_f64(u)` | one round-to-nearest-even conversion | `u ≥ 0` (signed) → `f64_from(u)`; else `h = (u >> 1) \| (u & 1)`, `f64_from(h) + f64_from(h)` |
| `_jvn_u64_lt(a, b)` | unsigned order | `(a ^ 2⁶³) < (b ^ 2⁶³)` |
| `_jvn_u64_sat_add` / `_sat_sub` / `_sat_mul` | Rust's saturating u64 ops | wrap-and-compare; compare-first; `mulh64(a, b) != 0` → u64::MAX |
| `_jvn_unsigned_abs(x)` | |x| as u64, i64::MIN → 2⁶³ | `x < 0 ? 0 − x : x` (wrapping) |
| sums | the −0.0 seed | a loop from `-z` with `z = 0.0` typed |
| negation | Rust's `-x` | unary minus on a typed f64 |

`+|` (the stdlib's saturating operator) clamps to i64, not u64, so it is never used for the spec's u64 arithmetic.

## 1. The golden corpus and its two models (M0 step 5, 2026-12-02)

`scripts/oracle/` (its README has the commands and the format). `gen.py` writes `tests/golden/` from MPFR 4.2.2
(`mpfr.py`, self-checks included); `validate.py` recomputes every row with Python's decimal module (Ziv rounding, exact
fractions for ties) and bit-level rules, sharing no model with `gen.py`.

| File | Rows | Classes | validate.py |
|---|---|---|---|
| `constants.tsv` | 5 | A | 5 agree; completeness: 5 rows = 5 items = 5 `const`/`static` lines |
| `math.tsv` | 16,706 | C 11,796 · B 1,148 · A 3,762 | 16,706 agree |

- **Mutation test**: four corrupted rows — `exp(1)` one ulp high, the exact tie `pow(9·2⁻⁴³⁰, 2.5)` rounded odd (glibc
  2.44's answer, kimiya's §8), `saturating_mul(2³², 2³²)` wrapped to 0, an `ln` row's class widened from C to D — each
  fails `validate.py` (exit 1).
- **Host independence**: the inputs are spread with MPFR's `exp`/`log`, never the host libm's, and the file header names
  no library version, so the committed digests hold on any machine with a correct MPFR (this one: glibc 2.44, MPFR
  4.2.2; CI's runner has others). `gen.py --check` regenerates byte-identical; the corpus takes 0.4 s to write.

## 2. Baselines on three targets (M0 steps 6–8, 2026-12-02)

`bash scripts/gates.sh` (12 s; logs in `build/gates/`) runs every gate one target at a time. At M0 part 3:

| Gate | x86_64 ELF | ELF `--bounds` | x86_64 PE (wine) | aarch64 (qemu) |
|---|---|---|---|---|
| parity summary | 5,213 ok, 0 failed, 11,796 pending | identical | identical | identical |
| per-function lines (shadow lines aside) | — | identical to ELF | identical to ELF | identical to ELF |
| generated cells (`probe_tables.py`) | 860 as their literals | — | 860 | 860 |

### 2a. The parity harness (M0 step 7)

`tests/parity.tcyr` replays constants (5, generated constants), genetics_tables (298, through each Rust function's
rule over the generated columns) and math (classes A and B, 4,910 rows, on the probe-verified helpers and the
builtins) — all ok at 0 ulp, signed zeros included. A mutation test (a `max(+0, −0)` row whose want differs only in
the zero's sign, a codon mapped to another amino acid, a constant off by one) fails three modules, exit 3.

### 2b. The stdlib's class-C counterparts against the accurate value (shadow lines, ungated)

| Builtin | rows | x86_64 (ELF and PE: x87) | aarch64 (the polyfill) |
|---|---|---|---|
| `f64_exp` | 2,374 | 50 at 1 ulp, the rest 0 | 159 at 1 ulp |
| `f64_ln` | 2,452 | 2 at 1 ulp | 16 at 1 ulp |

Within 1 ulp everywhere, but not correctly rounded and not the same bits on every target: the measured case for P5's
vendored primitives (M1), after which every class-C row is gated at 0 ulp.

## 3. Probes (M0 step 9, 2026-12-02)

`bash scripts/probes/run.sh` (full sizes) or `--gate` (scripts/gates.sh and CI's probes job: 12 s). References are
Python reading `rust-old/` as text; no Rust is run.

### Probe 1: u64 on i64 words (`p1_u64_stream.cyr`, `probe_u64.py`)

jivanu's LCG for 10⁷ steps from seeds 0, 1, 42, 2⁶³ and u64::MAX: the final state and an FNV-1a hash over every step's
high word and uniform are **identical to exact integers on x86_64 ELF, aarch64 and PE**. `*` wraps as `wrapping_mul`,
`>>` is the logical shift; the single-step edges are the math check's (§0).

### Probe 2: Poisson branch flips, correctly rounded vs glibc (`probe_poisson.py`, P11)

rng.rs transcribed; each stream follows the accurate path and every decision that depends on a transcendental is also
evaluated with glibc 2.44 (MPFR 4.2.2 for the accurate side), 10⁷ draws per λ:

| Sampler | λ | Transcendental decisions | Value differs | Outcome differs |
|---|---|---|---|---|
| Knuth | 1e-9, 1, 29.999999999999996 | `l = e^-λ` once per λ | none (identical bits) | 0 (cannot) |
| PTRS | 30 | 5,134,246 final log tests | 1,010 | **0** |
| PTRS | 100 | 3,576,992 | 546 | **0** |
| PTRS | 10⁴ | 2,128,032 | 169 | **0** |
| PTRS | 10⁶ | 1,995,260 | 93 | **0** |
| PTRS | 10⁹ | 1,981,075 | 105 | **0** |

√λ is correctly rounded in glibc too, so the squeeze and rejection tests never differ; ln λ and ln(1/α) are identical
at every λ. Seeded streams therefore match 1.1.0's on glibc 2.44 at every probed λ (ADR 005 row 7).

### Probe 3: the simplex against exact rational arithmetic (`probe_lp.py`, `model_lp.py`, `exact_lp.py`)

`scripts/oracle/model_lp.py` is lp.rs transcribed operation for operation (the golden model of M3); `exact_lp.py` an
independent textbook simplex on fractions (Bland's rule, every row its own artificial, no tolerance). 101,500 LPs:

| Family | LPs | Status identical | Within lp.rs's tolerances | Otherwise | Worst objective error | Worst residual | Bland switches |
|---|---|---|---|---|---|---|---|
| A (lp.rs's test generator, no rank skip) | 25,000 | 25,000 | 0 | 0 | 2.2·10⁻¹⁵ | 5.8·10⁻¹⁵ | 0 |
| B (wider, infinite bounds, tenths) | 25,000 | 25,000 | 0 | 0 | 6.2·10⁻¹⁴ | 1.0·10⁻¹² | 0 |
| C (B with FVA's extra row) | 25,000 | 24,995 | 5 | 0 | 2.1·10⁻¹³ | 1.7·10⁻¹² | 0 |
| D (FBA-shaped networks) | 25,000 | 25,000 | 0 | 0 | 1.8·10⁻¹⁵ | 1.8·10⁻¹⁴ | 0 |
| E (highly degenerate) | 1,250 | 1,250 | 0 | 0 | 7.1·10⁻¹³ | 1.6·10⁻¹¹ | 10 |
| F (Chvátal's cycling example, variants) | 250 | 250 | 0 | 0 | 0 | 0 | 49 |

The five within-tolerance cases are the spec's behaviour on data that is decimal-consistent but not binary-consistent:
three exactly infeasible problems with a violation of 1.6–3.3·10⁻¹⁶ that phase I's 10⁻⁷·scale accepts; one exactly
unbounded problem whose ray gains 9·10⁻¹⁷ per unit, below EPS; one exactly bounded problem whose only bound along an
improving ray has slope −1.1·10⁻¹⁶ (`-3 + 2.5·1.2` is 0.0 in binary64), so the ratio test (`coef > EPS`) sees none and
reports Unbounded while z* = 4.6·10¹⁷ at |v| ≈ 10¹⁷. The port transcribes these tolerances (P10); ADR 006 fixes the
bounds (objective ≤ 10⁻¹¹ relative, feasibility ≤ 10⁻¹⁰). Chvátal's example cycles under lp.rs's rules until 50
degenerate pivots, then Bland's rule reaches the exact optimum: M3's golden rows cover both sides of the switch.

### Probe 4: callbacks (`p4_callbacks.cyr`, P12)

The propensity closure as a function pointer and a context struct, writing into a caller buffer: 10⁶ birth–death SSA
events through `callptr`, **0 bytes of heap growth**. A call costs 6.75 ns through `callptr` with a context against
6.26 ns direct (lib/bench.cyr, x86_64).

### Probe 5: trajectories into caller buffers (`p5_buffers.cyr`, P12)

Forward-Euler SIR rows (t, s, i, r) for 10⁶ steps into one caller buffer, ten times: **0 bytes of heap growth** after
the buffer's own allocation. A buffer one row short is refused before any write (its sentinel intact); steps =
u64::MAX (steps + 1 wraps) and steps = 2⁶³ are refused by the unsigned check.

### Probe 6: `[lib.kimiya]` against kimiya 1.2.0 (`p6_kimiya.cyr`, `probe_kimiya.py`, P7)

Built with `--features chemistry` and including `dist/jivanu-kimiya.cyr`: **0 warnings** (no duplicate name between the
bundles; the build is 2.68 MB, kimiya and hisab included, hence the separate profile). On 2,018 calls —
`arrhenius_rate` over A × Ea × T, `ph_from_h_concentration` over m·10⁻ᵉ, `half_life_first_order` likewise, and every
invalid input (0, −0, negative, NaN, ±∞ in each argument) — kimiya 2.0.1's results are **identical** to kimiya 1.2.0's
formulas evaluated with MPFR, and its errors are 1.2.0's variants (InvalidTemperature 4, InvalidInput 5,
InvalidConcentration 3; M7 maps them to `JVN_ERR_*`).

### Probe 8: f64 hygiene (`p8_f64_hygiene.cyr`; ushma's and rasayan's probe 12)

The same results as rasayan's at 6.7.18: 8 diagnostics on the flagged traps; at run time `if (x)` is true for −0.0,
`0.0 - (+0)` is +0 where `-x` gives −0, a hex `const` keeps its bits in an f64; the exponent literal is a compile error.
CLAUDE.md's f64 rules stand as written.

### Probe 7: JSON — moved to M1's JSON part; run at M1 part 3 (§4c).

## 4. M1 Foundation

### 4a. Part 1: errors and the correctly rounded primitives (2026-12-02)

- `scripts/vendor_mathx.py` copies kimiya 2.0.1's closure of exp, expm1, ln and pow (38 functions, 32 tables) and
  pramana 2.0.1's log1p (6 functions) into `src/mathx.cyr` / `src/mathx_data.cyr`, renamed (`_jvn_km_`, `_jvn_pmn_`);
  `--check` re-derives both files from the tags byte for byte.
- The parity harness gates every class-C row at **0 ulp**: exp 2,374, ln 2,452, exp_m1 1,575, ln_1p 1,618, powf 2,624
  — all bit-identical to MPFR, with one summary line across x86_64 ELF, ELF `--bounds`, PE and aarch64 (15,918 rows
  ok, 0 pending). The stdlib shadow lines keep §2b's 50 / 2 one-ulp differences on x86_64.
- error.tsv (62 rows) through `src/error.cyr`; `tests/error.tcyr` ports 5 of error.rs's 7 tests (17 assertions).
- A program linking kimiya's bundle and jivanu's `[lib.kimiya]` holds 132,040 bytes of static data (two copies of the
  same tables), past the compiler's 128 KiB advisory, which neither reaches alone: probe 6 allows that advisory and no
  other warning (the ganita addendum records it).

### 4b. Part 2: the generator, the samplers and RK4 (2026-12-02)

- `src/rng.cyr` reproduces every rng row: 42 LCG states and uniforms, 75 Poisson sequences (5,700 draws, both
  samplers, λ from 10⁻¹² to 10¹² and to the ulp around 30), 207 ln k! at 0 ulp. validate.py's second model (the decimal
  primitives) agrees on every row, so the branch decisions are the same under two independent libraries.
- `src/numerics.cyr` reproduces every numerics row at 0 ulp: 1,200 final states and 45 trajectories (6,498 floats).
- **A bug the harness caught.** The first version passed `work + n * 8` (and `16`, …, `40`) for the stage tables on a
  typed `*f64`, which steps 8·n *elements*: the stages wrote past the 6·n-word table. The final-state rows passed (the
  stray writes landed in unused memory) and a standalone run matched by luck; the trajectory rows failed, their output
  buffer lying right after the table. Fixed to `work + j * n`. `tests/numerics.tcyr` now surrounds both tables with
  1,028 sentinel words; with the old offsets it fails, with the fix it passes.

### 4c. Part 3: JSON, probe 7 and the ledgers (2026-12-02)

- **The printer.** `src/fmtf.cyr` is impetus 2.0.0's `im_fmt_f64_json` closure (15 items), vendored by
  `scripts/vendor_fmtf.py`, whose `--check` proves it is the pinned tag's text renamed and identical in code to
  rasayan's copy (the one rasayan's probe 11 measured against serde_json 1.0.154). `src/json.cyr` holds rasayan's
  writer and reader helpers renamed, plus jivanu's: `bool`, `Vec<u64>`, unit variants in both serde forms, newtype
  variants. The error codec (`jvn_error_to_json`, `jvn_error_from_json`) is ADR 005 row 11.
- **The golden rows** (`json.tsv`, 31,404, class A; ADR 007's amendment). Writers: 25,213 f64 texts (every power of
  two and ten with neighbours, the integers to 1,000, 5,000 short decimals, 5,000 log-uniform, 6,000 bit patterns),
  222 strings (every ASCII byte, multi-byte, escape mixtures), 355 u64, 600 i64, Vecs, bools, the four error
  variants — every one **byte-identical** through src/json.cyr. Readers: 4,992 documents (every written text read
  back, then each rule's edges: `-0`, `1e400`, `1e-400`, halfway decimals, integers past 2⁶³ and 2⁶⁴, leading zeros,
  escapes and lone surrogates, raw control bytes, invalid UTF-8, trailing bytes) — every decision serde_json's but
  71, each accepted against its note: 70 bayan reader limits (an integer outside i64 refuses the document: u64 58,
  f64 7, Vec<f64> 2, Vec<u64> 2; an integer `-0` reads as +0: f64 1, i64 1, u64 1, Vec<f64> 1, Vec<u64> 1 — counted
  in those) and 1 port-own error variant. The two models agree on every row; 9 of 9 planted mutations fail
  `validate.py`.
- **Probe 7** (`probe_json.py`, `p7_json.cyr`): 1,155 documents of jivanu's 34 serde types, their fields and variants
  read from the spec's text — a typical value, the special values, 20 seeded and a u64-past-2⁶³ case per type, and
  331 mutations (the sequence form, reordered fields, an unknown field, whitespace, the map form of a unit variant;
  a missing, repeated or `null` field, a trailing comma, a short sequence, an unknown variant, a float for a u64, a
  long tuple). **824 written byte-identical; on reading, 961 back bit for bit, 189 refused as serde_json refuses
  them, 5 refused by ADR 007's reader limit; 0 differ** — the same line on x86_64 ELF, aarch64 (qemu) and PE (wine).
  Five planted mutations of its input (a written byte, a decision either way, a leaf bit, a limit) each make it fail.
- **Fuzzing**: `tests/jivanu.fcyr`, 50,000 seeded inputs through every reader and the error codec under
  `cyrius fuzz --poison --bounds`: no out-of-range value accepted; 749 accepted error documents written and read back
  to the same code.
- **The ledgers**: `scripts/surface_parity.py` (error.rs's 9 public items have their names; rng.rs and lp.rs have
  none; 286 items scheduled for M2–M7) and `scripts/rust_test_ledger.py` (393 Rust tests: error.rs's 7 and rng.rs's 7
  ported, 379 at their milestones; `docs/development/rust-test-ledger.md`), both in the gates and CI.

## 5. M2 Growth

### 5a. Part 1a: growth's closed forms (2026-12-02)

- `src/growth.cyr` ports growth.rs's 16 closed-form functions — the growth laws, Monod, the chemostat, Baranyi–Roberts,
  Gompertz, Ratkowsky and the cardinal models, maintenance and apparent yield, Tilman's R* and its winner,
  cross-feeding, the multi-species chemostat — and GrowthPhase's codec; `src/growth_data.cyr` (generated) holds the
  module's two enums with their serde names, both `enum` blocks now (`probe_tables.py` and `validate.py` read them).
- **The golden rows** (`growth.tsv`, 4,041): each function over 200 seeded typical points, all 15 special values in
  each argument in turn, and its branch edges (t at and one ulp past the lag, D at and one ulp below μ_max, the
  cardinal bounds and their order violations, the cardinal-pH denominator under 1e-15, overflow to ±inf, the ∞/∞ that
  `clamp` passes as NaN, n_max one ulp above n0, R* ties and an R* of +inf against f64::MAX), plus 73 multi-species
  cases. Model 1 (`model_growth.py`, Python binary64 and MPFR) and model 2 (`validate.py`: every operation an exact
  rational rounded once, the decimal exp and ln) agree on every row; 8 of 8 planted mutations fail validation.
- **Replay: every row ok, every float at 0 ulp** — classes C (exp/ln on the path: exponential, logistic,
  Baranyi–Roberts, Gompertz) and B (the rest) alike, on ELF, `--bounds`, PE and aarch64.
- **Tests:** growth.rs's 40 tests of these functions, integration.rs's 3 and validation.rs's 2 that call only them,
  and lib.rs's doc example (`tests/growth.tcyr`, 64 assertions). The fuzz harness reads GrowthPhase documents
  (50,000 inputs; every accepted one written and read back to the same phase).
- **Surface parity** with growth marked ported (a trial run): 28 of its 43 public items have their names; the 15
  missing are part 1b's (TwoStrainState, CompetitionParams, GillespieEvent and their codecs, CompetitionOutcome's codec,
  competition_outcome, competition_step, n_strain_competition_step, gillespie_birth_death).
- **Benchmarks** (`docs/benchmarks-rust-v-cyrius.md`): monod_kinetics 17 ns (Rust 4.16 ns), exponential_growth 67 ns
  (Rust 7.11 ns), after the validators were made branch-free so the compiler inlines them (from 40 ns and 95 ns).

### 5b. Part 1b: competition, the n-strain step, Gillespie, the structs' JSON (2026-12-02)

- `src/growth.cyr` adds competition_outcome, competition_step and n_strain_competition_step with their `_rk4` twins
  (one step of hisab 1.4.0's RK4, `src/numerics.cyr`; the competition right-hand side moved there from
  `tests/parity_systems.cyr`), gillespie_birth_death on the seeded LCG, the three structs and the codecs of
  TwoStrainState, CompetitionParams, GillespieEvent and CompetitionOutcome. The struct field names are generated into
  `src/growth_data.cyr` (1,006 compiled cells, three targets).
- **Golden rows:** growth.tsv now 5,671 (part 1b 1,630): competition_outcome 296; each competition step 343 and each
  n-strain step 209, Euler and `[hisab]` on the same inputs (seeded systems of 1–6 strains, every special value in
  each argument, ragged and mismatched shapes, n = 0, the benchmark's five strains); 68 Gillespie runs (5,300 events:
  extinction, saturation at 2⁶⁴ − 1, a first uniform of exactly 0 that takes the 1e-15 clamp, total rates of 0 and
  +inf, every invalid rate); the four types' JSON. The two models agree on every row; validation caught one bug in
  the second model on the way (it held the wrong bits for the double 1e-15, exposed by the seed whose first draw is 0).
- **Replay: every row ok, every float at 0 ulp** on ELF, `--bounds`, PE and aarch64; 11 struct reader rows accepted
  under ADR 007 against their notes — a repeated *unknown* field, which serde_json skips and bayan refuses (newly
  modelled in both JSON models: a key repeated in any object refuses the document for the port), u64 populations at
  or past 2⁶³, and `-0`.
- **Tests:** all 64 of growth.rs's tests, integration.rs's 4 and validation.rs's 2 growth tests; each competition and
  n-strain test runs on both integrators, as Rust's CI ran `cargo test` and `--all-features`; plus the event buffer's
  and the work buffer's contracts (143 assertions). The fuzz harness reads the four new codecs (2,883 accepted
  documents written and read back bit for bit in 50,000 inputs).
- **Ledgers:** growth is ported — surface parity 43 of 43; the Rust-test ledger 84 of 393, none due unported.
- **Benchmarks** (`docs/benchmarks-rust-v-cyrius.md`): Rust's numbers are its RK4 build; competition_step 273 ns
  (Rust 132.5), n_strain_step_5 1.16 µs (Rust 195.5), gillespie_birth_death_100 7.7 µs (Rust 813 ns, most of it the
  correctly rounded ln).

### 5c. Part 2: biofilm (2026-12-02)

- `src/biofilm.cyr` ports biofilm.rs: quorum_sensing, diffusion_through_matrix, attachment_rate and BiofilmStage's
  codec; `src/biofilm_data.cyr` (generated) holds BiofilmStage.
- **The third instance, extracted.** The data files' writer is now `scripts/oracle/datafile.py` (growth's output
  byte-identical through it), `validate.py` checks every generated enum with one `check_enum_data`, and the unit-enum
  codec is one pair, `_jvn_enum_to_json_a` / `_jvn_enum_from_json_a` (`src/error.cyr`), each enum's public codec a
  wrapper over it (GrowthPhase's and CompetitionOutcome's included; their rows unchanged).
- **Golden rows** (`biofilm.tsv`, 754): each function over 200 seeded points, every special value in each argument,
  and its edges (the threshold and an ulp either side, a surface energy below 0, above 1 and −0, a flow of −0, an
  overflowing flux); BiofilmStage's values and JSON. The two models agree on every row; 5 of 5 planted mutations fail
  validation. **Replay: every row ok, every float at 0 ulp**, on the four test modes.
- **Tests:** biofilm.rs's 8 and integration.rs's 2 (15 assertions); the fuzz harness reads BiofilmStage. Surface
  parity: biofilm 10 of 10; the Rust-test ledger 94 of 393. biofilm.rs has no benchmark of its own (bridge.rs's
  biofilm_kill_curve, M7, calls it).

### 5d. Part 3: taxonomy (2026-12-02; M2 done)

- `src/taxonomy.cyr` ports taxonomy.rs: MicrobialProfile, the nine predicates (`match` with a `_ =>` arm; a value that
  is no variant answers 0, ADR 005 row 13) and the codecs of the four enums and the profile; `src/taxonomy_data.cyr`
  (generated) holds the enums and the profile's field names (1,269 compiled cells across the data files).
- **Golden rows** (`taxonomy.tsv`, 619, class A): every enum method on every variant and every MicrobialProfile method
  on all 120 profiles — model 1 reads each predicate's `matches!` arms from the source, model 2 re-reads them token by
  token; the JSON: every variant and all 120 profiles written, and profile documents in serde's forms and refusals (a
  variant in its map form inside a field, a variant of the wrong enum, wrong case, a number). Both JSON models now
  read enum-valued struct fields. 6 of 6 planted mutations fail validation.
- **Replay:** every row ok, 2 accepted under ADR 007 against their notes (a repeated unknown field), on the four test
  modes.
- **Tests:** taxonomy.rs's 14 and integration.rs's 1 (39 assertions). Rust's `Copy`/`Eq`/`Hash` test checks the value
  semantics: a copy equals its source byte for byte, and a set built from the two holds one profile. The fuzz harness
  reads the five codecs. Surface parity 38 of 38.
- **M2 complete:** growth, biofilm and taxonomy ported; 109 of the 393 Rust tests (every one due); harness 55,851 ok,
  84 accepted, 0 failed; 91 public functions, all executed by the tests.

## 6. M3 Metabolism

### 6a. Part 1: the simplex (2026-12-02)

- `src/lp.cyr` transcribes lp.rs (crate-private) exactly (P10): the standard form by shifting, reflecting and splitting,
  the unit-column start, Dantzig pricing with the switch to Bland's rule after 50 degenerate pivots, the ratio test's
  tie-break on the basis index, the pivot's right-hand-side clean-up, phase I's infeasibility test, the artificials
  driven out, phase II. Its scratch comes from the caller's allocator in two allocations (an arena reset per solve:
  FVA's 2n + 1 solves never grow the heap); a refused one is `JVN_ERR_OUT_OF_MEMORY`.
- **Golden rows** (`lp.tsv`, 1,103 problems): probe 3's six families (moved to `scripts/oracle/lp_grids.py`, now
  shared with the probe) — 709 optimal, 285 infeasible, 94 unbounded — 8 of them switching to Bland's rule (7 of
  Chvátal's cycling variants, 1 degenerate), and 15 invalid problems. `model_lp.py` and a second transcription in
  `validate.py` (row lists, its own loops) agree bit for bit; 3 of 3 planted mutations fail validation.
- **Accuracy (ADR 006):** against exact rationals (`exact_lp.py`) every status agrees, the worst objective error is
  6.9·10⁻¹⁵ relative (bound 10⁻¹¹) and the worst residual 1.9·10⁻¹³ (bound 10⁻¹⁰), checked by `validate.py` on every
  run.
- **Replay: all 1,103 problems bit for bit on the first run** (4,583 solution values at 0 ulp), each on an arena reset
  per problem, on the four test modes.
- **Tests:** lp.rs's 7, the random-LP test with its own helpers (the same 400 problems from `Lcg(2026)`, rank,
  Gaussian elimination, vertex enumeration). A lesson for the tests: a Cyrius stack array is not zeroed, so every one
  is zeroed first (the `src/` code zeroes its scratch explicitly). The Rust-test ledger: 116 of 393.


### 6b. Part 2a: the kinetics, the network and its JSON (2026-12-02)

- `src/metabolism.cyr`: Michaelis–Menten, the three inhibitions, Lineweaver–Burk's point and line (class B), Hill and
  Emax on the correctly rounded `pow` (class C), the ATP yields, InhibitionType and FermentationType with their codecs
  (`src/metabolism_data.cyr`, generated, holding the ATP literals read from their `const fn`s too); Reaction and
  MetabolicNetwork as Cyrius structs (ADR 005 row 14): `from_reactions` on the caller's allocator, `net_production`
  into a caller buffer, `is_steady_state`, `net_atp`, and both codecs. `dot` folds from −0.0 (a row of −0 fluxes gives
  −0, as Rust's Sum).
- **Golden rows** (`metabolism.tsv`, 6,775: C 568, B 4,607, A 1,600): every kinetics function over 200 seeded points, every special value per
  argument and its edges; `from_reactions` on 138 networks (the Rust tests' and benches', 13 edge networks — no
  reactions, empty stoichiometries, cancelling and repeated entries, −0, NaN and ±inf coefficients, names differing in
  case or holding escapes — and 120 seeded ones); the three methods on each and on its misshapen copies (a row short,
  long or missing, an extra row, every row too long); the JSON. A NaN output is written as the canonical quiet NaN, so
  the digests do not depend on the host's default NaN. A network row's note names its network (`<network core>`)
  rather than spelling it out (`golden.note`'s `brief`): the file is 4.9 MB, not 31.
- **Model 2:** exact rationals with the decimal `pow`; `from_reactions` by a list scan, each cell folded per
  metabolite; the struct fields, the `const fn` literals and the enums from its own line scans; the JSON by
  `check_json.py`'s reader of the fields' Rust type text (`Vec<(String, f64)>`, independent of model 1's kinds).
  12 of 12 planted mutations fail validation.
- **Replay: every row on the first run once two harness bugs were fixed** (typed-pointer arithmetic: `e + 16` on a
  `*JvnStoich` steps 16 entries; the same slip was in `src/`'s Reaction reader, caught by the same rows). Kinetics at
  0 ulp; 34 reader rows accepted against their notes — 7 ADR 007 reader limits (an integer `-0`, integers past i64,
  a repeated unknown key) and 27 ragged matrices (ADR 005 row 14).
- **Tests:** 38 of metabolism.rs's 52 (the 14 FBA and FVA tests come with part 2b), integration.rs's 4 and
  validation.rs's 4, and the port's contracts (buffers, a failing allocator, edited shapes, the −0 fold, the UTF-8
  and ragged refusals, out-of-range enums); 118 assertions. The fuzz harness reads the new codecs (1,531 of its
  50,000 inputs accepted as a Reaction or a network and round-tripped bit for bit). The ledger: 162 of 393.
- **Review:** two values no Rust one holds slipped past the first draft and are now refused — a negative name length
  in `from_reactions`, a `reversible` other than 0 or 1 in the writers (ADR 005 row 14), each with a test. Writing the
  per-row `dot` out in `net_production` instead of calling the shared helper measured 55 ns against 59: kept shared.

### 6c. Part 2b: FBA and FVA (2026-12-02; M3 done)

- `src/metabolism.cyr`: `flux_balance_analysis` and `flux_variability_analysis` on `src/lp.cyr`, as metabolism.rs:
  the length and shape checks, lp.rs's own refusals, an infeasible problem's clamped zero fluxes, an unbounded one as
  SimulationFailed, FVA's threshold Z − (1 − fraction)·|Z| − 10⁻⁹·(1 + |Z|) and its (min, max) swap; FbaResult with
  its codec. FBA's fluxes and FVA's pairs go to caller buffers; FVA's 2n + 1 solves share one block of a solve's worst
  case (`_jvn_lp_scratch_bytes`, `_jvn_lp_region_a` in `src/lp.cyr`), so a call asks its allocator for two blocks
  (a test asserts the count: FBA five, FVA two) and a reset arena settles at its high-water mark (a test runs 100
  calls with no growth).
- **Golden rows** (847 more, `metabolism.tsv` now 7,622): FBA on 368 problems — the Rust tests' and bench's, every
  refusal (lengths, shape, NaN, inverted, +inf lower and −inf upper bounds, a non-finite objective or coefficient), an
  empty network (objective −0.0, Rust's empty sum), no metabolites, an overflowing objective, and networks built from
  probe 3's family D (200) and family B (infinite bounds: unbounded and free problems) — and FVA on 135: the Rust
  tests', the core at four fractions, every invalid fraction (NaN, ±inf, 1 + ulp, −denormal; −0.0 is valid), futile
  cycles with ±inf endpoints, an infeasible and an unbounded FBA, an overflowed objective whose threshold is NaN,
  and 110 family-D and B networks across five fractions. FbaResult's JSON: 291 written, 53 read.
- **Model 2:** a second FBA/FVA wrapper on `validate.py`'s own transcription of lp.rs; 8 of 8 planted mutations
  caught. **Accuracy (ADR 006):** 1,594 exact rational LPs — every status agrees (0 within lp.rs's tolerances), FBA's
  worst objective error 8.7·10⁻¹⁵ and residual 2.9·10⁻¹⁴, and FVA's worst endpoint error 9.7·10⁻¹⁴ against each
  endpoint's exact LP under the algorithm's own threshold; ADR 006's FVA bound is now fixed at 10⁻¹¹.
- **Replay: every FBA and FVA row bit for bit on the first run** (2,137 and 1,242 values at 0 ulp); 3 FbaResult reader
  rows accepted under ADR 007 (an integer `-0`, integers past i64).
- **Tests:** metabolism.rs's 14 FBA/FVA tests (52 of 52), and the contracts — buffers, ±inf endpoints, the NaN
  threshold refused, FbaResult's JSON edges, the allocation counts and the bounded arena; 190 assertions. The ledger:
  176 of 393; metabolism is PORTED in the ledger and surface parity (40 of 40). The fuzz harness reads FbaResult.
- **The pivot, faster and the same:** `_jvn_lp_pivot`'s loops rewritten (a walking row pointer, one expression per
  update): FBA 98 → 71 µs, FVA 4.1 → 2.7 ms, all 1,103 lp rows and every metabolism row unchanged
  (`docs/benchmarks-rust-v-cyrius.md`).

## 7. M4 Genetics

### 7a. genetics.rs (2026-12-02; M4 done)

- `src/genetics.cyr`: mutation_rate, hardy_weinberg, selection_coefficient (class B); gc_content,
  reverse_complement, translate_orf and protein_molecular_weight on bytes; translate_codon_to_aa, translate_codon,
  codon_degeneracy; AminoAcid's eight functions; the three enums' codecs; and `jvn_dna_invalid_char`, the character
  genetics.rs's error message names (ADR 005 row 15: no payload travels with a code). `src/genetics_data.cyr` (M0)
  now writes its enums as `enum` blocks (datafile.py's form, which surface parity checks) and adds two generated
  tables: codon_degeneracy's counts (from its `match aa`; validate.py checks them against the source's match and a
  count of the codon table) and `_JVN_BASE_INDEX`, each byte's base index.
- **Golden rows:** `genetics.tsv`, 2,628 (B 1,004, A 1,624) — the closed forms over seeded points, specials and
  edges (u64 counts past 2⁵³ and at u64::MAX); sequences of every length 0–40, 10³–10⁵-base inputs, every kind of
  invalid byte (letters, NUL, space, non-ASCII characters, bytes that are no UTF-8, surrogates, overlong forms); all 64
  codons in all 8 case patterns and every wrong length; ORFs with stops anywhere, invalid codons before and after the
  first stop, partial codons, the bench's 324-base ORF and a 10⁵-base one; proteins with stops, both cases, invalid
  codes and 10⁵ residues; the enums' JSON. `genetics_tables.tsv` (303 now: four non-ASCII characters added to
  from_one_letter, where Unicode upper-casing would wrongly map `ſ` to S and `ı` to I) answers every cell through the
  ported functions rather than the data columns.
- **Model 2:** its own line-scan tables, exact rationals and hand-rounded u64 → f64, a UTF-8 lead-byte decoder;
  11 of 11 planted mutations caught. **Replay: every row on the first run**, at 0 ulp.
- **Tests:** all 59 of genetics.rs's tests (the two that read the offending character from an error message read
  `jvn_dna_invalid_char`), integration.rs's 4 and validation.rs's 4, and the port's contracts; 265 assertions. The
  ledger: 243 of 393; genetics PORTED, surface parity 55 of 55. The fuzz harness runs every sequence function on its
  50,000 inputs and checks they agree on what a base is, that the reverse complement is an involution, and that an
  ORF's letters are codes.
- **Benchmarks:** the generated base table made the four genetics benches 2.4–3.3× faster
  (`docs/benchmarks-rust-v-cyrius.md`).

## 8. M5 Epidemiology, pharmacokinetics, resistance

### 8a. Part 1: epidemiology (2026-12-02)

- `src/epidemiology.cyr`: R₀, herd immunity, case fatality (u64 counts), effective R and critical coverage; the SIR,
  SEIR and SIRS steps and the SIR and SEIR trajectories, each in Rust's default Euler and with its `_rk4` twin
  (hisab's rk4 / rk4_trajectory, ADR 005 row 2); the five structs and their codecs. The right-hand sides moved from
  `tests/parity_systems.cyr` into `src/` (the numerics rows unchanged), and `src/numerics.cyr` gained
  `_jvn_rk4_trajectory_y` (states without t, straight into the caller's array: one loop shared with
  `_jvn_rk4_trajectory`). An Euler trajectory re-validates each step as Rust's does, so an overflow refuses the run;
  RK4 integrates unclamped and clamps each output.
- **Golden rows:** `epidemiology.tsv`, 2,918 (B 2,814, A 104): the closed forms over seeded points, specials and
  edges; every step on both integrators (overflow, NaN derivatives clamped by `max`, zero compartments); 154
  trajectories each way, steps 0 to 300, at and past the step limit, a dt whose t_end·1/steps differs from dt, and
  the convergence families; the structs' JSON.
- **Model 2:** exact rationals for the closed forms and Euler, validate.py's own RK4 for the twins; 11 of 11 planted
  mutations caught. **Replay: every row on the first run**, at 0 ulp.
- **Accuracy (ADR 006):** the first ODE reference, done here for SIR and SEIR (M2 had none): against classical RK4 in
  `decimal` at 50 digits, Euler converges at order 0.93–0.99 and RK4 at 3.88–3.98 over the halvings past the first,
  within the fixed bounds [0.9, 1.1] and [3.8, 4.2]; at 256 steps SEIR's RK4 error is rounding, so the families stop
  at 128. The Kermack–McKendrick final size holds on both twins (unit test).
- **Tests:** all 31 of epidemiology.rs's tests (each step and trajectory test on both twins, with the build's own
  tolerance where Rust has two), integration.rs's 3, validation.rs's 4, and the contracts; 69 assertions. The ledger:
  281 of 393; epidemiology PORTED, surface parity 25 of 25. The fuzz harness reads the five structs.

### 8b. Part 2: pharmacokinetics (2026-12-02)

- `src/pharmacokinetics.cyr`: half-life and the elimination rate, the IV bolus, the oral Bateman form (its
  `x < 1` switch to `exp_m1` and the `k_a = k_e` limit `t`), oral Tmax (`ln_1p` when `|ratio| < 0.5`, the `1/k_e`
  limit at `k_a = k_e`) and Cmax, the trapezoidal AUC and the IV bolus AUC; the two-compartment step in Rust's
  default Euler and its `_rk4` twin (ADR 005 row 2), plasma_concentration, the two structs and their codecs. The
  last right-hand side moved into `src/`, so `tests/parity_systems.cyr` is gone: `tests/parity.tcyr` keeps the
  five-system dispatch the numerics rows use, now over the modules' own functions.
- **Golden rows:** `pharmacokinetics.tsv`, 2,893 (B 1,672, C 1,178, A 43): the closed forms over seeded points,
  every special value and both sides of each switch; the step on both integrators; the structs' JSON.
- **Model 2:** exact rationals and the decimal exp, exp_m1, ln and ln_1p, validate.py's own Euler and RK4; 11 of
  11 planted mutations caught. **Replay: every row on the first run.**
- **Accuracy (ADR 006):** pharmacokinetics.rs has a step and no trajectory, so the reference is one step from
  (500, 0) at dt = 1/2 … 1/32 against the exact biexponential (Sylvester's formula in `decimal`, 50 digits):
  the local order, Euler 1.89–1.99 and RK4 4.95–4.99, within the fixed bounds [1.8, 2.2] and [4.6, 5.4].
- **Tests:** all 29 of pharmacokinetics.rs's tests (the step's on both twins), integration.rs's 2, validation.rs's
  2, and the contracts; 44 assertions. The ledger: 314 of 393; pharmacokinetics PORTED, surface parity 16 of 16.
  The fuzz harness reads the two structs.

### 8c. Part 3: resistance (2026-12-02)

- `src/resistance.cyr`: the kill curve and the Bliss combination kill curve, the resistance transfer rate, the FIC
  index, its EUCAST/CLSI classes and fic_interaction (the class as `Ok` with the index in `out[0]`), the checkerboard
  (each series as pointer and count, the grid row-major in a caller buffer that `JvnCheckerboardResult` points at),
  AntibioticClass's, DrugInteraction's and CheckerboardResult's codecs; `src/resistance_data.cyr` generated. ADR 005
  row 16 records the shapes and the reader's refusal of a ragged grid. The word-to-`*f64` cast lp.cyr and
  epidemiology.cyr each had is now one `_jvn_f64p` in `src/f64.cyr` (its third user), every row unchanged.
- **Golden rows:** `resistance.tsv`, 2,019 (C 585, B 976, A 458): the closed forms over seeded points, every special
  value and both sides of each switch; 168 checkerboards; the enums and the JSON, 5 ragged-grid reader rows under row
  16 and 4 under ADR 007's reader limits.
- **Model 2:** exact rationals and the decimal exp, every comparison on an IEEE ordering key, the JSON by
  `check_json.py` (which now reads a unit-enum field by its Rust type text); 13 of 13 planted mutations caught.
  **Replay: every row on the first run**, at 0 ulp.
- **Accuracy:** resistance.rs has no ODE; its closed forms joined ADR 006's closed-form row at part 4 (§8d).
- **Tests:** all 21 of resistance.rs's tests, integration.rs's 2, validation.rs's 1, and the contracts; 50
  assertions. The ledger: 338 of 393; resistance PORTED, surface parity 26 of 26. The fuzz harness reads the two
  enums and CheckerboardResult.

### 8d. Part 4: the closed forms against their exact formulas (2026-12-02; M5 done)

ADR 006's closed-form row, scheduled for M2–M5: `scripts/oracle/closed_forms.py`, which `validate.py` runs on each
module with closed forms. It sets every golden value of the 47 closed forms of M2–M5 against the formula evaluated
exactly at the same inputs — fractions for a rational formula, `decimal` from 60 digits until two evaluations agree to
40 for one with exp, ln or a real power — and bounds c = e / (1 + κ + A): e the error in ulp at the exact value, κ the
formula's componentwise relative condition number (central differences on the exact formula; the trapezoid sum's
partials analytically, checked against the differences on 200 random series), A the source form's own amplification
(logistic and Baranyi–Roberts |N − K|/K, Gompertz |ln(N/n₀)|). Each bound is the first of 0.5, 1, 2, 5 at or above
1.5 times the worst c; the four single divisions must be correctly rounded (CR). 9.6 s for the seven modules.

| Module | Function | Values | Correctly rounded | Worst e (ulp) | κ there | A there | Worst c | Bound | Outside |
|---|---|---|---|---|---|---|---|---|---|
| biofilm | attachment_rate | 222 | 184 | 1.28 | 0.00124 | — | 1.278 | 2 | 5 subnormal input, 2 subnormal value |
| biofilm | diffusion_through_matrix | 215 | 174 | 1.03 | 3 | — | 0.258 | 0.5 | 5 subnormal input, 3 subnormal value, 1 intermediate out of range |
| epidemiology | case_fatality_rate | 208 | 207 | 0.5 | 2 | — | 0.167 | 0.5 | — |
| epidemiology | critical_vaccination_coverage | 210 | 181 | 23.2 | 71.3 | — | 0.542 | 1 | 2 subnormal input |
| epidemiology | effective_r | 214 | 214 | 0.5 | 2.5 | — | 0.237 | 0.5 | 2 subnormal input, 1 subnormal value |
| epidemiology | herd_immunity_threshold | 211 | 161 | 4.5·10¹⁵ | 9·10¹⁵ | — | 0.514 | 1 | 2 subnormal input |
| epidemiology | r_naught | 209 | 209 | 0.496 | 2 | — | 0.165 | CR | 4 subnormal input, 1 subnormal value, 1 overflow |
| genetics | hardy_weinberg | 635 | 633 | 1.44 | 0.857 | — | 0.775 | 2 | 6 subnormal input, 1 subnormal value |
| genetics | mutation_rate | 210 | 209 | 0.917 | 3 | — | 0.229 | 0.5 | — |
| genetics | selection_coefficient | 215 | 180 | 1.22 | 6.8·10⁻⁹ | — | 1.223 | 2 | 6 subnormal input, 2 overflow |
| growth | apparent_yield | 213 | 161 | 1.14 | 1.71 | — | 0.520 | 1 | 4 subnormal input, 2 subnormal value, 1 intermediate out of range |
| growth | baranyi_roberts | 231 | 155 | 8.23 | 22.4 | 0.841 | 0.534 | 1 | 5 subnormal input, 1 intermediate out of range |
| growth | cardinal_ph | 225 | 171 | 1.29 | 735 | — | 0.837 | 2 | 4 subnormal input, 1 intermediate out of range |
| growth | cardinal_temperature | 229 | 126 | 10.3 | 21 | — | 2.699 | 5 | 6 subnormal input, 3 intermediate out of range |
| growth | chemostat_steady_state | 321 | 222 | 3.25 | 30.4 | — | 0.358 | 1 | 8 subnormal input, 2 subnormal value, 1 overflow |
| growth | cross_feeding_growth | 224 | 172 | 1.45 | 4.97 | — | 0.617 | 1 | 5 subnormal input, 2 subnormal value, 1 intermediate out of range |
| growth | doubling_time | 205 | 160 | 0.726 | 1 | — | 0.363 | 1 | 2 subnormal input, 2 subnormal value |
| growth | exponential_growth | 221 | 130 | 155 | 704 | — | 0.571 | 1 | 5 subnormal input, 1 subnormal value, 4 overflow |
| growth | gompertz | 225 | 71 | 21.6 | 1.04 | 46.8 | 1.211 | 2 | 4 subnormal input, 1 intermediate out of range |
| growth | logistic_growth | 228 | 124 | 1.4·10⁵ | 1 | 6.1·10⁵ | 1.285 | 2 | 6 subnormal input, 2 subnormal value |
| growth | maintenance_substrate_rate | 218 | 189 | 0.895 | 2 | — | 0.298 | 0.5 | 3 subnormal input, 1 overflow |
| growth | monod_kinetics | 216 | 145 | 1.43 | 1.22 | — | 0.647 | 1 | 3 subnormal input, 2 subnormal value, 2 intermediate out of range |
| growth | ratkowsky_temperature | 223 | 134 | 2.52 | 4.35 | — | 0.471 | 1 | 5 subnormal input, 1 subnormal value, 4 overflow |
| growth | tilman_r_star | 141 | 102 | 2.67 | 5.43 | — | 0.416 | 1 | 2 subnormal input, 1 subnormal value, 3 overflow |
| metabolism | competitive_inhibition | 227 | 150 | 1.88 | 5 | — | 0.655 | 1 | 9 subnormal input, 3 subnormal value, 2 intermediate out of range |
| metabolism | emax_model | 236 | 164 | 5.49 | 43.7 | — | 0.672 | 2 | 8 subnormal input, 2 subnormal value |
| metabolism | hill_equation | 235 | 163 | 4.29 | 49.3 | — | 0.702 | 2 | 8 subnormal input, 2 subnormal value, 1 intermediate out of range |
| metabolism | lineweaver_burk | 422 | 422 | 0.499 | 1 | — | 0.250 | CR | 8 subnormal input, 2 subnormal value |
| metabolism | lineweaver_burk_line | 421 | 421 | 0.498 | 2 | — | 0.249 | CR | 8 subnormal input, 2 subnormal value, 1 overflow |
| metabolism | michaelis_menten | 220 | 158 | 1.29 | 1 | — | 0.643 | 1 | 5 subnormal input, 1 subnormal value, 2 intermediate out of range |
| metabolism | noncompetitive_inhibition | 227 | 143 | 1.51 | 3 | — | 0.693 | 2 | 9 subnormal input, 2 subnormal value, 3 intermediate out of range |
| metabolism | uncompetitive_inhibition | 227 | 147 | 2 | 1.06 | — | 0.972 | 2 | 9 subnormal input, 1 subnormal value, 4 intermediate out of range |
| pharmacokinetics | auc_iv_bolus | 210 | 162 | 1.14 | 3 | — | 0.285 | 0.5 | 5 subnormal input, 2 subnormal value, 1 overflow |
| pharmacokinetics | auc_trapezoidal | 89 | 50 | 2.94 | 7.99 | — | 0.411 | 1 | 1 overflow, 1 intermediate out of range |
| pharmacokinetics | elimination_rate | 206 | 161 | 0.79 | 1 | — | 0.395 | 1 | 2 subnormal input, 2 subnormal value |
| pharmacokinetics | half_life | 207 | 160 | 0.748 | 1 | — | 0.374 | 1 | 2 subnormal input, 2 subnormal value |
| pharmacokinetics | iv_bolus_concentration | 223 | 143 | 108 | 401 | — | 0.429 | 1 | 5 subnormal input, 2 subnormal value, 1 overflow |
| pharmacokinetics | oral_cmax | 220 | 97 | 2.58 | 4.78 | — | 0.451 | 1 | 4 subnormal input, 1 subnormal value, 1 overflow |
| pharmacokinetics | oral_concentration | 297 | 151 | 109 | 580 | — | 0.529 | 1 | 8 subnormal input, 5 subnormal value, 1 intermediate out of range |
| pharmacokinetics | oral_tmax | 233 | 150 | 1.91 | 1 | — | 0.957 | 2 | 4 subnormal input, 1 intermediate out of range |
| pharmacokinetics | plasma_concentration | 222 | 222 | 0.499 | 2 | — | 0.166 | CR | 6 subnormal input, 1 subnormal value, 1 overflow |
| resistance | checkerboard | 2,440 | 2,249 | 1.17 | 2 | — | 0.390 | 1 | 1 subnormal input, 3 overflow |
| resistance | combination_kill_curve | 209 | 113 | 523 | 2.02e+03 | — | 0.511 | 1 | 8 subnormal input, 25 subnormal value |
| resistance | fic_index | 227 | 173 | 1 | 2 | — | 0.334 | 1 | 6 subnormal input, 3 overflow |
| resistance | fic_interaction | 228 | 187 | 0.91 | 2 | — | 0.303 | 0.5 | 2 subnormal input |
| resistance | kill_curve | 233 | 168 | 242 | 1.14e+03 | — | 0.415 | 1 | 8 subnormal input, 15 subnormal value |
| resistance | resistance_transfer_rate | 220 | 182 | 1.03 | 3 | — | 0.257 | 0.5 | 3 subnormal input, 4 subnormal value, 1 overflow |

- **Totals:** 13,348 values, 10,550 correctly rounded (79.0 %), none past its bound; the worst c is
  cardinal_temperature's 2.70 (3.3 ulp at κ = 0.23, the CTMI's ten roundings around a flat optimum).
- **Outside the domain** (374): 222 values with a subnormal input, 97 with a subnormal exact value, 29 overflows (each
  ±inf in its row), and 26 where an intermediate leaves the range, every one at an edge input — f64::MAX, 10³⁰⁸,
  ±10³⁰⁰ or 2⁻¹⁰²² (Michaelis–Menten at S = K_m = 10³⁰⁸: ∞/∞ = NaN where the value is 1; oral_concentration at
  k_a = 10³⁰⁸: ∞ where it is 9.05; uncompetitive inhibition at K_i = 2⁻¹⁰²²: 0 where it is 3.1·10⁻³⁰⁸).
- **Findings** (the source's behaviour, which the port transcribes): logistic_growth and baranyi_roberts cancel in
  1 + ((K − n₀)/n₀)·e^(−rt) when n₀ > K — at n₀/K = 6.1·10⁵ and t = 0 the value is 1.4·10⁵ ulp off (relative
  2.5·10⁻¹¹) where κ = 1, and K·n₀ / (n₀ + (K − n₀)·e^(−rt)) would not cancel (the roadmap's accuracy release);
  gompertz exponentiates a rounded logarithm, 21.6 ulp at |ln(N/n₀)| = 46.8.
- **Reference checks:** a first version computed the Bateman difference as e^(−k_e·t) − e^(−k_a·t); at
  k_a = 1.0000000000000002·10⁻³⁰⁰, k_e = 10⁻³⁰⁰ that difference is 4·10⁻³¹⁶ of 1, so it was 0 at 60 and at 120 digits
  and looked converged. The formulas that cancel were rewritten in forms that do not, and the rational ones moved to
  fractions, where nothing is rounded. An exp of −10⁸ (a kill curve at 1.6·10⁸ times its MIC) is kept as a stand-in
  far below 2⁻¹⁰⁷⁴ rather than converted into a 10⁸-digit fraction (resistance's rows 98 s → 1 s).
- **Mutations:** 13 of 13 planted mutations fail it — r_naught one ulp high, LN_2 read as 0.6931, Gompertz's e as
  2.718, Hill's K/S inverted, the kill curve without its −1, the Bateman limit without k_a, Ratkowsky's T ≤ T_min
  guard dropped, Michaelis–Menten underflowing to 0 and the IV bolus overflowing to ∞ at moderate inputs, logistic
  10 ulp off where A ≈ 0, cardinal_temperature 30 ulp off at κ < 1, a checkerboard cell 3 ulp off, tilman_r_star's
  rows removed.

## 9. M6 Stochastic

### 9a. Part 1: stochastic.rs (2026-12-02)

- `src/stochastic.cyr`: `jvn_gillespie_ssa` and `jvn_tau_leaping` on the seeded LCG and Poisson sampler, StochasticReaction
  (`JvnStochasticReaction`: the id as bytes, `JvnStateChange` pairs) and StochasticState (`JvnStochasticState`) with their
  codecs; `src/stochastic_data.cyr` generated. Rust's propensity closure is a callback with a context, `fn(ctx, state,
  n_species, props, n_reactions): count`, called once per event or leap; its count keeps Rust's length check. The
  trajectory fills the caller's buffer as rows of 1 + n_species words and the scratch is the caller's; a run never
  takes more than the buffer's rows (ADR 005 row 17).
- **Golden rows:** `stochastic.tsv`, 549 (C 223, A 326): 148 SSA and 75 tau-leaping runs (8,255 trajectory rows),
  each from one of two propensity families the harness implements as callbacks (mass action and a constant vector).
  Three seeds are constructed by solving the LCG backwards, and the emitter checks each reaches its branch: the first
  uniform 0 (the 1e-15 clamp), the second 0 (a zero propensity listed first is never chosen: the comparison is strict),
  and a subnormal total of 2⁻¹⁰⁵⁴ whose threshold rounds up to the total, so no running sum passes it and the last
  positive reaction fires (the `rposition` fallback, which needs a finite wait as well: u1 = 1 − 2⁻³¹ and t_end =
  f64::MAX). Propensities summing to +∞ make every wait 0 and every threshold ∞ or NaN: each event takes the fallback.
  Tau-leaping at λ = +∞ draws 0 or u64::MAX, by the sign of its uniform (Rust's `floor` of ±∞ or NaN, then `as u64`);
  both Python models' samplers now pass a non-finite k through as Rust does (no earlier row reaches it: every other
  corpus is byte-identical).
- **Model 2:** the loops on exact rationals and the decimal ln, its own LCG and sampler, comparisons on the IEEE
  ordering key, the JSON by `check_json.py` (`usize` and `i64` added); 13 of 13 planted mutations caught. A planted
  mutation found an emitter bug first: the edge StochasticStates (a NaN, ±∞ or −0 time, u64::MAX populations) came
  after 120 trajectory states and were cut; they are now written first. **Replay: every row on the first run**, at
  0 ulp, 5 ADR 007 reader-limit rows accepted.
- **Tests:** all 17 of stochastic.rs's tests (it has none in integration.rs or validation.rs), the 400-run pure-death
  mean within 1.5 of 100·e⁻¹ and the 10⁶-population tau-leaping mean within 1 %; the contracts (the buffers, negative
  counts, a species of usize::MAX, 2,001 callback calls for 2,000 deaths with no heap growth, saturation, the codecs'
  refusals); 43 assertions. The ledger: 355 of 393; stochastic PORTED, surface parity 8 of 8. The fuzz harness reads
  both structs (765 of 50,000 inputs, each round-tripped bit for bit).
- **Benchmarks:** gillespie_ssa_100 14.3 µs, tau_leaping_1e6_pop 6.07 µs (Rust 2.51 µs and 817.73 ns;
  `docs/benchmarks-rust-v-cyrius.md`).

### 9b. Part 2: the samplers and the SSA against their exact laws (2026-12-02; M6 done)

ADR 006's sampler and SSA row, scheduled for M1 and M6. 17 golden histogram rows (class C, their counts exact) hold the
algorithm's output: `rng::Lcg::poisson [histogram]`, 20,000 draws at one seed per λ for 12 values of λ from 0.5 through
both sides of PTRS_THRESHOLD to 10⁹ (unit cells below λ = 40, else cells of ⌊σ/4⌋ over λ ± 6σ, with Σk and Σ(k − ⌊λ⌋)²
for the moments); and the final population over 2,000 seeded runs of `stochastic::gillespie_ssa` and
`growth::gillespie_birth_death`. Both models reproduce every count (validate.py's sampler caches its per-λ constants,
the same values each draw recomputes) and the port replays every row on the first run, on every target.
`scripts/oracle/stats.py` (planned at M0, written at its first user) sets each against its exact law — Poisson(λ),
Binomial(n₀, e^(−dt)) for pure death, the Yule law for pure birth, Kendall's birth–death law convolved from one
ancestor — by Pearson's χ² (cells merged to expect ≥ 5) and the mean's and variance's z-scores. Bounds (ADR 006):
p ≥ 10⁻³ and |z| ≤ 4 per row; the seeds are fixed, so the statistics are numbers that hold as measured.

| Row | χ² | dof | p | mean z | variance z |
|---|---|---|---|---|---|
| Poisson(λ = 0.5), 20000 draws | 0.45 | 4 | 0.978 | +0.47 | +0.23 |
| Poisson(λ = 1.0), 20000 draws | 8.61 | 6 | 0.197 | +0.54 | +1.29 |
| Poisson(λ = 4.0), 20000 draws | 21.91 | 13 | 0.057 | -1.08 | +1.05 |
| Poisson(λ = 10.0), 20000 draws | 28.33 | 22 | 0.165 | +0.04 | -1.31 |
| Poisson(λ = 29.999999999999996), 20000 draws | 35.21 | 37 | 0.553 | -0.03 | +0.13 |
| Poisson(λ = 30.0), 20000 draws | 30.10 | 37 | 0.782 | +0.19 | +0.47 |
| Poisson(λ = 31.0), 20000 draws | 32.73 | 38 | 0.712 | -1.16 | +1.25 |
| Poisson(λ = 100.0), 20000 draws | 20.14 | 35 | 0.979 | +0.06 | -0.99 |
| Poisson(λ = 1000.0), 20000 draws | 30.11 | 32 | 0.562 | -0.53 | +1.40 |
| Poisson(λ = 10000.0), 20000 draws | 26.75 | 28 | 0.532 | +0.96 | -0.34 |
| Poisson(λ = 1000000.0), 20000 draws | 22.81 | 27 | 0.695 | +0.90 | +0.18 |
| Poisson(λ = 1000000000.0), 20000 draws | 42.05 | 27 | 0.033 | +1.92 | +0.28 |
| SSA from 20, b 0.0, d 1.0, t 1.0 | 11.54 | 12 | 0.483 | +0.05 | -0.72 |
| SSA from 5, b 0.5, d 0.0, t 1.0 | 5.12 | 12 | 0.954 | +0.09 | +0.05 |
| SSA from 5, b 0.6, d 0.4, t 2.0 | 22.61 | 23 | 0.484 | -0.10 | +0.15 |
| growth's Gillespie from 5, b 0.6, d 0.4, t 2.0 | 17.21 | 23 | 0.799 | -0.14 | +1.16 |
| growth's Gillespie from 20, b 0.0, d 1.0, t 1.0 | 12.67 | 12 | 0.394 | -0.30 | +0.86 |

- **Laws checked:** each exact law sums to 1 and its mean and variance match the closed forms to 10⁻¹⁵ relative; the
  Poisson cells at λ = 10⁹ summed to 1 + 4.7·10⁻⁷ before normalization (lgamma's anchor at the mode), to about 10⁻¹⁰
  after.
- **Mutations:** 8 of 8 planted bugs fail the bounds — Knuth returning k for k − 1 (χ² p ≈ 0, mean z +69.6), PTRS's
  squeeze bound v_r read as 1, its ln(1/α) dropped (variance z +4.4), its slow path accepting untested, the SSA's waits
  doubled, its threshold scaled by 0.8, pure birth at 1.1 times its rate, the Yule law read from n₀ − 1 — and a count
  moved to the next cell fails validate.py's row comparison in both files.
- **A misreading that is not a bug:** PTRS's +0.43 read as +0.93 shifts the fast path's mean by 0.49 and the slow
  path's by −1.8, and the draws still fit Poisson(100) at 10⁶ in unit cells (p 0.25): the transformed rejection's test
  absorbs the constant. The reference finds distribution changes, which this is not.
- **Cost:** validate.py 55 s in all (the histogram rows about 20 s of it); gen.py 4.5 s for rng.


## 10. M7 Bridges

### 10a. Part 1: bridge.rs's base bridges (2026-12-02)

- `src/bridge.cyr`: the 15 functions of bridge.rs outside its `kimiya` feature — `iv_time_kill` and `oral_time_kill`
  on one integrator (bridge.rs's `time_kill_trajectory`: the trapezoid on ln kill_curve(C(t)), its concentration a
  private callback with a context), the PK/PD indices, multi-dose superposition, the steady-state trough, the biofilm
  bridges, the PAE and the time-kill ODE step — with TimeKillPoint and OralTimeKillParams and their codecs;
  `src/bridge_data.cyr` generated, the two stage tables read from the source's `match` arms (`rustsrc.fn_match`). Every
  function calls the ported functions bridge.rs calls (pharmacokinetics, resistance, biofilm, growth, metabolism), so
  their checks and errors are theirs: `time_kill_ode_step` with e_max = 0 passes bridge.rs's validation and is refused
  by `emax_model`, as in Rust. The buffer and its size checks, the Option and the stage values are ADR 005 row 18.
- **Golden rows:** `bridge.tsv`, 3,357 (C 2,260, B 1,047, A 50): 200 seeded points per closed form, every special value
  per argument and each guard's edges (C₀ = dose / V_d on the MIC, an ulp either side, and 1/3 rounding onto a MIC of
  1/3; Cmax on the MIC; t on a dose time and on 3·0.1's rounded time), 329 superpositions (up to 40 doses, u64::MAX),
  the stage tables, and 208 time-kill rows (143 runs to completion, 14,129 points) with Rust's tests' and benchmarks' runs, steps 0 to 500,
  the step limit and u64::MAX, a time dt·step or a C₀ that overflows (refused part way, as Rust), a survival that
  underflows to 0 (ln 0 = −∞ carried through the sum), the oral curve's bioavailability one ulp over 1, a run crossing
  the MIC, and the convergence family.
- **Model 2:** validate.py's `check_bridge` on exact rationals and the decimal exp and ln, built on its own models of
  the modules bridge.rs calls; it reads the stage tables from bridge.rs's text with its own scan. **Replay: every row on
  the first run**, every value at 0 ulp; 2 ADR 007 reader-limit rows accepted. 14 of 14 planted golden mutations fail
  model 2, and 12 of 12 planted port bugs fail the replay (the trapezoid as the left rule, a dose at its own time
  excluded, a strict T>MIC guard — caught by the 2 rows where C₀ lands on the MIC —, the ODE step unclamped, the
  log-survival's sign, an unscaled biofilm MIC, the trough's denominator, k_a read as k_e, None as Some, a field
  dropped from the writer, the decay's sign, the PAE guard). A planted mutation found a gap in model 2 first: an `n:`
  where a value belongs raised in its comparison instead of counting; it now counts.
- **Accuracy (ADR 006, its M7 part 1 amendment):** bridge's 11 closed forms join `closed_forms.py` — 2,459 values,
  72.3 % correctly rounded, every one within its bound (worst c 0.746) — and the time-kill trapezoid's observed order
  against the exact integral is 2.000 on every halving from 8 to 128 steps. Finding: `steady_state_trough` cancels for
  small k_e·τ (365 ulp at 1.2·10⁻³; ∞ below 2⁻⁵³), an accuracy candidate. 6 shared misreadings fail the references alone.
- **Tests:** bridge.rs's 31 base tests and validation.rs's `validate_aminoglycoside_pk_pd_target` in
  `tests/bridge.tcyr`, with the contracts (the buffer's size check after the arguments', the oral bioavailability
  before it, a failed run's points left in place, 0 steps, None leaving `out` untouched, a stage that is no variant,
  u64::MAX doses, e_max = 0); 56 assertions. The ledger: 387 of 393, the 6 kimiya tests at M7 part 2; surface parity:
  bridge 21 of 21, its 4 kimiya functions scheduled for part 2 (`SCHEDULED_FEATURES` in both scripts). The fuzz
  harness reads both structs.
- **Benchmarks:** biofilm_kill_curve 22 ns, iv_time_kill_100 26.6 µs, multi_dose_concentration_30 407 ns (Rust
  11.39 ns, 2.65 µs, 47.51 ns); all 27 of Rust's benchmarks now have their twins.

### 10b. Part 2: the kimiya bridges (2026-12-02; M7 done)

- `src/bridge_kimiya.cyr`: bridge.rs's four `#[cfg(feature = "kimiya")]` functions, the `[lib.kimiya]` bundle's only
  addition, on kimiya 2.0.1's `arrhenius_rate`, `ph_from_h_concentration` and `half_life_first_order` (probe 6: equal
  to kimiya 1.2.0's formulas, correctly rounded). A kimiya refusal is `JVN_ERR_COMPUTATION_ERROR`, as Rust's
  `map_err(|e| ComputationError(e.to_string()))` (ADR 005 row 10). `cyrius distlib` names the three kimiya functions as
  the bundle's undefined names, which a consumer's `[deps.kimiya]` supplies (rasayan's optional-dependency profiles
  carry the same note).
- **A second harness.** Linked with kimiya, the full [lib] holds 131,472 bytes of static data — the two copies of the
  correctly rounded tables (§4a) — past the compiler's 131,072-byte advisory, a warning `cyrius test` may not print. So
  the kimiya rows are their own golden module, `bridge_kimiya.tsv`, replayed by `tests/parity_kimiya.tcyr`, which links
  kimiya and only the modules the bridges call (no warning); `tests/parity.tcyr` stays [lib] and skips that module
  (parity_core's `_par_skip`, first used here). The gates and CI require one clean summary per harness, the same pair on
  every target; CI's aarch64 and PE jobs run both.
- **Golden rows:** `bridge_kimiya.tsv`, 1,064 (C 838, B 226), from `emit/m_bridge_kimiya.py`: kimiya 1.2.0's three
  functions as the spec writes them (its expressions asserted, GAS_CONSTANT read from `element.rs`), 200 seeded points
  per bridge, every special value per argument and the edges. **Model 2** reads the spec on its own (GAS_CONSTANT by a
  line scan) and agrees on every row; **replay: every row on the first run**, every value at 0 ulp, on ELF, PE and
  aarch64. 8 of 8 golden mutations fail model 2, 4 of 4 shared misreadings fail `closed_forms.py`, and 7 of 7 port bugs
  fail the replay (the zero-rate guard strict, the ratio inverted, kimiya's code passed through, the pH negated, V_max
  divided by the modifier, the half-life returned, T_ref's rate taken at T).
- **Accuracy (ADR 006, its M7 part 2 amendment):** 879 values within their bounds (worst c 0.869); 19 counted outside
  where the source's own exponent leaves the normal range (`SOURCE_RANGE`). Finding: the Arrhenius ratio of two
  exponentials returns 0 at T = T_ref when k(T_ref) underflows (Ea = 10⁷ J/mol), NaN when both overflow, and is
  2.8·10⁴ ulp off on a subnormal k(T); one exponential of the difference avoids all three (an accuracy candidate).
- **Tests:** bridge.rs's 6 kimiya tests in `tests/bridge_kimiya.tcyr` with the contracts (each kimiya refusal mapped,
  the zero-rate guard at T = T_ref, cardinal_ph's refusal, a modifier of 0 refused by michaelis_menten, a half-life that
  overflows); 15 assertions. **The ledger: 393 of 393.** Surface parity 25 of 25 for bridge, and a feature's functions
  must live only in its profile's file (`FEATURE_FILES`: a planted copy in [lib] fails it). bridge.rs has no benchmark
  for these four.

## 11. M8 Release 2.0.0

### 11a. Part 1: the example (2026-12-02)

- `docs/examples/basic.cyr` is `rust-old/examples/basic.rs` on `dist/jivanu.cyr`, built as a consumer builds it. Rust's
  `?` in a `main` returning `Result` is `need`: an Err prints `Error: <Variant>` on stderr and exits 1 (checked with a
  negated rate: `Error: ComputationError`, status 1). Rust's `{:.p}` is `fixed`: the double's exact value rounded half
  to even at p decimals, from its significand and exponent on the bundle's bignums (rasayan's form, on jivanu's copy of
  the printer, `_jvn_im_*`).
- `docs/examples/basic.expected` (6 lines) comes from `gen.py`'s first extra, `emit/x_example.py`: basic.rs's 13 lines
  asserted in its text, each value from the golden models, formatted by Python's `f` (which rounds the exact value half
  to even too); `gen.py --check` and the gates' generated-file check hold it to the commit.
- The gates build the example and compare its output on x86_64 ELF, aarch64 (qemu) and PE (wine), one target at a time,
  with no warning line: identical on all three on the first run. CI's test jobs do the same on their targets.
- The first gates run with the example caught a truncated PE replay: `tests/parity.tcyr` under wine stopped after the
  biofilm module while `cyrius test --win` still counted every file passed — the hazard the per-harness summary check
  exists for. Two reruns were complete. The example's PE run now waits for wine's server to exit (`wineserver -w`) so
  no wine session overlaps the next; the gates then passed in 215 s with both summaries identical on every target.

### 11b. Part 2: the documents (2026-12-02)

- `docs/guides/migration-2.0.md` is written from ADR 005's 18 rows, in rasayan's form. Its setup was checked on a
  scratch consumer (outside the repository) of each profile: `[deps.jivanu]` with `modules = ["dist/jivanu.cyr"]` is
  vendored as `lib/jivanu.cyr`; `cyrius deps` reads the bundle's sidecar (`dist/jivanu.deps`) and pulls the stdlib
  modules it needs even when the consumer lists only five; `cyrius build` prepends the bundle, so no include is needed.
  `dist/jivanu-kimiya.cyr` with kimiya 2.0.1 builds and runs (`lib/jivanu-kimiya.cyr`, `lib/kimiya.cyr`), and prints
  the static-data advisory at 138,848 bytes — the guide says to expect it.
- The README's quick start was compiled and run as that consumer's program. Its first draft said every function is
  reentrant and none allocates behind the caller; neither is verified or exact (the vendored printer counts non-finite
  values in a global; FBA, FVA, networks and the readers allocate on the default allocator outside their `_a` forms),
  so the README says what holds instead, and SECURITY states the one global.
- `docs/architecture/001-the-static-data-advisory-and-kimiya.md` records why the kimiya rows have their own harness.
  The benchmark record's summary: 27 of 27, Cyrius / Rust median 5.7×, geometric mean 5.3×.

### 11c. Part 3: the release (2026-12-03; M8 done)

- `VERSION` 2.0.0, read by `cyrius.cyml` (`${file:VERSION}`); `cyrius distlib --all` rewrote both bundles' headers to
  v2.0.0 (`distlib --check` fails until it does). The CHANGELOG's `[2.0.0] - 2026-12-03` section is what `release.yml`
  extracts for the release body.
- `release.yml` now installs Cyrius through `.github/actions/setup-cyrius` (CI's one install step, reading the
  `cyrius.cyml` pin), resolves with `cyrius deps --locked`, and checks `cyrius distlib --check` before the build.
- **Rehearsal** (the release path is checked by running it, not by reading it). The canonical installer, fetched and
  read first, installed Cyrius 6.7.18 into a throwaway `CYRIUS_HOME`. Its `cycc`, `cycc_aarch64`, `cycc_win`, `cyrius`
  and `cyaudit` are bit-identical to the local toolchain's and its stdlib identical, so the local gates are CI's. A
  copy of exactly the tracked tree, committed and tagged `2.0.0` in a throwaway repository, then ran `release.yml`'s
  steps in order under that toolchain: the version check (`2.0.0`, cyml `${file:VERSION}`), `deps --locked` (lib/
  untouched), `distlib --check`, the build, the changelog extraction (189 lines), `git archive` and `SHA256SUMS`.
- **The full gates on the clean copy** passed every step but one: `cyrius test --win`. The machine was running another
  project's workload (load average 9: qemu, cycc_aarch64, an encoder), and wine truncated a test's output — `exit 0`,
  no assert summary — on a different file each run: lp (once with `run_wineboot boot event wait timed out`), then
  five others, then biofilm after the load fell to 3. The per-harness summary check failed the step each time, as it
  should; both parity summaries were identical on ELF, `--bounds`, PE and aarch64 in every run. Each truncated file
  then passed under PE on its own (lp 16, resistance 50, pharmacokinetics 44, metabolism 190, epidemiology 69, bridge
  56, biofilm 17 assertions: ELF's counts), and the main repository's gates had passed PE in full twice that day on the
  bit-identical toolchain. A wine truncation in CI is the same: rerun the job.
- **After the commit:** GitHub's CI had failed since M7. Its bench job failed on a compiler warning in
  `tests/jivanu.bcyr` (bridge/iv_time_kill_100's buffer untyped, so `buf + 100` stepped bytes) that the local gates
  never counted — fixed, and the gates now count bench and fuzz warnings as CI does. Its test jobs failed in every mode
  since M7 part 2 though every test passed: the job logs (plain and aarch64) show 18 of 18 files passed and both parity
  summaries clean (aarch64 under qemu: 78,902 and 1,064 rows ok), then `exit code 1` with no message. M7 part 2's
  summary check counted failing summaries with `bad=$(… | grep -vcE ' 0 failing')`: a counting grep that counts 0
  exits 1, and CI's `bash -e -o pipefail` ends the step on that assignment; `scripts/gates.sh` has no `-e`, so it never
  failed there. Every counting grep in a substitution now ends `|| true`; CI's step, replayed under `bash -e -o
  pipefail`, passes on a clean log and still fails, with its message, on a failing or missing summary. The example and
  bench steps, which never ran past it, pass the same replay.
- **2.0.1 (audit part 1): the truncations' cause.** Every wine session of a user shares `~/.wine` and its one
  wineserver unless `WINEPREFIX` says otherwise, and other projects' gates run wine on this machine. Part 1's first gate
  run lost four PE test files' whole output (genetics, bridge, pharmacokinetics, taxonomy; exit 0) while two other
  projects' gates were running; on a prefix of its own, `build/wine`, the PE suite then passed twice in a row with
  both still running. `scripts/gates.sh` and `scripts/probes/run.sh` now always use that prefix, created once outside
  every log. A CI runner runs one job, so CI needs no such prefix; it creates its prefix before the tests, so wine's
  first-run messages stay out of the test log.


## 12. 2.0.3: kimiya 2.0.2's const tables, pramana 2.0.2's log1p (2026-12-08)

- `scripts/vendor_mathx.py` copies kimiya 2.0.2's closure (tag `2.0.2`, `a4e70e2`): the same 38 functions and 32 data
  items, the four tables now `const` string literals (each line kimiya's byte for byte, only the name renamed; checked
  line by line against `git show 2.0.2:src/mathx_data.cyr`), the 28 scalars `var`s. log1p is pramana 2.0.2's, whose
  `_pmn_log1p_td` reads the const table without `&` (pramana 2.0.1's took its address 6 times, which no longer
  compiles). The measurements below were first taken on an interim tree with pramana 2.0.1's log1p (its `&` removed
  in a scratch build) and repeated at pramana's tag (`1b34d37`, 2026-12-09), whose `src/mathx.cyr` differs from the
  interim one only in log1p's NaN branch. `[deps.kimiya]` is kimiya 2.0.2 (`lib/kimiya.cyr`
  byte-identical to its `dist/kimiya.cyr`; `cyrius.lock` changes only in kimiya's commit and hash).
- Static data, x86_64 ELF `.bss` (cyrius 6.7.18; section sizes from `readelf -S`):

  | Program | 2.0.2 | 2.0.3 |
  |---|---|---|
  | `include "dist/jivanu.cyr"` and an empty `main`, built from this repository (its stdlib leaves) | 45,960 B (strings 365,192) | 12,424 B (strings 398,708) |
  | the same on aarch64 | 45,640 B | 12,128 B |
  | probe 6 (`dist/jivanu-kimiya.cyr` with kimiya 2.0.1, then 2.0.2) | 138,888 B, the advisory | 51,960 B (strings +53,354) |

  The strings grow by the literals: 33,516 bytes for `[lib]`'s four tables, and in probe 6 by 53,354, kimiya's ten
  tables stored once, jivanu's four among them. Probe 6's 2,018 output lines are 2.0.2's.
- Bit-identity, a seeded probe (scratch, not committed) of 2,000,000 calls each of exp, expm1, ln, log1p, pow(x, y)
  and pow(y, x), a fifth of the arguments raw bit patterns and a fifth special patterns (signaling and quiet NaNs of
  both signs, ±∞, ±0, ±1, subnormals), on 2.0.2's code and 2.0.3's, on x86_64 ELF, PE (wine) and aarch64 (qemu): the
  full bits of every call whose arguments are no NaN are 2.0.2's on all three; up to a NaN's bits every result is
  2.0.2's except 18 calls of pow(y, x), each `pow(sNaN, ±0)` or `pow(+1, sNaN)` (1 before, a quiet NaN now). 2.0.3
  returns no signaling NaN from any of them (2.0.2: exp 99,867, expm1 99,890, ln 100,809, log1p 100,852, pow
  199,502 and 200,569). pow(y, x)'s full NaN bits now differ between x86_64 and aarch64 (two NaN operands: the
  target's rule), where 2.0.2's agreed.
- The golden corpus: `math.tsv`'s three `powf(sNaN, ±0)` / `powf(+1, sNaN)` rows are NaN (the oracle's pow and
  `validate.py`'s now quiet a signaling operand first); without that change the parity harness fails exactly those
  three against the re-vendored pow. bhava's 22 inputs add 21 rows (epidemiology 9, growth 6, metabolism 6), each
  equal to the bits the sibling survey measured; `tests/parity.tcyr` replays 78,923 rows.
- Gates (`scripts/gates.sh`, interim tree, 2026-12-08; repeated at the tags, below): every step exited 0 in 393 s; the four test runs (ELF,
  `--bounds`, PE, aarch64) line for line identical (817 gated lines), both parity summaries as pinned. Against 2.0.2's
  ELF test log, timings aside, the only differing lines are the four functions' row counts and the parity total.
  Probe 6 builds with no warning line.
- Benchmarks, interleaved A/B on 2.0.2's tree and 2.0.3's (two alternations, an unpinned host at load average
  10–13): no change beyond the noise. Second alternation, 2.0.2 → 2.0.3: growth/exponential 78 → 69 ns,
  metabolism/hill 194 → 197 ns, pharmacokinetics/iv_bolus 77 → 80 ns, oral_concentration 154 → 157 ns, oral_tmax
  89 → 86 ns, resistance/kill_curve 79 → 82 ns, bridge/iv_time_kill 30.4 → 29.5 µs.
- At the tags (kimiya 2.0.2 `a4e70e2`, pramana 2.0.2 `1b34d37`; 2026-12-09): `vendor_mathx.py . --check` ok; the
  seeded probe again gives 2.0.2's bits for every call whose arguments are no NaN on all three targets, and no
  signaling NaN from any of the five primitives; `scripts/gates.sh` exited 0 on every step in 361 s, the four test
  runs line for line identical, the ELF test log 2.0.2's but for the 21 new rows' counts.

## 13. 2.1.0: cyrius 6.7.24, the stdlib's own functions (2026-12-24)

- **What replaced what.** ganita 1.5.1's `ganita_f64_{exp,expm1,ln,log1p,pow}_cr` for `src/mathx*.cyr`;
  `lib/float_text.cyr`'s `fmt_float_serde_a` for `src/fmtf.cyr`; `f64_max`, `f64_min`, `f64_clamp`, `f64_is_nan`,
  `f64_from_u64`, `f64_to_u64_sat` and `u64_add_sat` for the helpers of §0.3 with those meanings; `memcpy` for
  `_jvn_copy_words`.
- **Math check.** The H lines for those operations now call the stdlib's functions, so the S lines that showed the old
  stdlib beside them are gone: 912 lines, every H and L line agrees. §0.1's rows for `max` / `min` no longer hold
  (cured in cyrius 6.7.21); its rows for `f64_to`, `f64_from` and `0.0 - x` still do.
- **Correctly rounded functions**, a seeded probe (scratch, not committed) of 12,000,192 calls of 2.0.3's code and
  ganita's: raw bit patterns, exponents within 9 and within 60 of 1, every pair of 12 special values. x86_64 ELF and PE:
  the same bits in every call. aarch64 (qemu): the same but for 17 calls whose two results are different NaNs.
- **The f64 printer**, 600,000 doubles (random bits, short decimals, uniform values) through both: 0 texts differ. Time
  per f64, 2.0.3's then the stdlib's: random bits 23.1 → 10.8 µs, uniform values 4.9 → 2.3 µs, short decimals
  2.3 → 1.2 µs.
- **The golden corpus.** Every value is 2.0.3's: only notes changed, and `growth.tsv` has 8 more rows (what a skipped
  JSON field may hold). `tests/parity.tcyr`: 79,039 ok and 36 accepted (ADR 005 rows 11, 14 and 16: 1, 27 and 5;
  ADR 007's reader limits: 3), where 2.0.3 had 78,923 and 144.
- **Probe 7** makes 1,212 documents: 824 written byte-identical; read, 1,004 back bit for bit, 189 refused as serde_json
  refuses, 19 refused by a reader limit; 0 differ, the same line on x86_64 ELF, aarch64 and PE.
- **Probe 8** (f64 hygiene) has 9 diagnostics, not 8: since cyrius 6.7.20 `if (x)` on an f64 warns. The exponent
  literal is still a compile error, now named as one (`exponent notation is not supported in literals`). Its trap 11
  said that a builtin's result compared directly is always an integer compare. It is one only when the builtin's last
  argument is untyped; with a typed f64 it is an IEEE compare, at 6.7.18 too. The probe now shows the untyped case.
- **Static data:** `docs/architecture/001-the-static-data-advisory-and-kimiya.md`.
