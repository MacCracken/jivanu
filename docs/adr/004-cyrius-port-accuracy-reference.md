# ADR 004: Port to Cyrius against an accuracy reference, with no Rust in the tooling

## Status

Accepted (2026-12-02; the maintainer accepted the port plan's decisions P1–P12: "Accept all"). Amended by
[008](008-the-reference-without-rust-old.md) (2026-12-03): the spec is read as recorded facts, so the reference no
longer needs `rust-old/`.

## Context

AGNOS libraries are moving from Rust to Cyrius; kimiya, rasayan and pramana have shipped their ports as 2.0.0.
jivanu 1.1.0 (tag `1.1.0` = `3261a0b`, on crates.io) is the corrected model to port: the P(-1) audit of 2026-11-19
replaced the heuristic FBA/FVA with an exact two-phase simplex, turned five panics into errors and fixed glycine's
mass, the large-λ Poisson sampler, the time-kill integral, Gompertz at n_max = n0 and oral PK at k_a = k_e.

The sibling ports began by running the frozen Rust crate to write their golden values, then retired that tooling
mid-port (rasayan ADR 0005 at M6, pramana ADR 010 at M4): it defined "correct" as what Rust printed on glibc, and it
kept the projects unverifiable without the language they were leaving. The maintainer's instruction for jivanu:
Rust is the functional parity target, accuracy is the reference, and any oracle the port creates is accurate and not
in Rust — Rust must not become an additional dependency.

## Decision

jivanu 2.0.0 is a Cyrius library, ported by the plan of record,
[`docs/development/jivanu-port-plan.md`](../development/jivanu-port-plan.md). Its decisions P1–P12 (§0.2) are
accepted as written:

- **P1 Everything ports**: every module, both integrators, the kimiya bridges, a JSON codec per serde type, every
  test, every benchmark, the example; the no-op `logging` and `pramana` features are not carried.
- **P2 The spec is frozen at 1.1.0** in `rust-old/`, read as text, never built, run, edited or re-released; where it
  is wrong the port does it right and ADR 005 maps the rows.
- **P3 Accuracy is the reference; the tooling is Python + MPFR from M0.** Golden values are the source's algorithm in
  binary64 with correctly rounded primitives, in the source's operation order. No cargo step, Rust crate or Rust
  binary anywhere. The corpus is generated (CI and locally) and never committed; its digests are.
- **P4 Independent accuracy references** (exact rational LP, closed forms and high-precision ODE solutions, exact
  Poisson pmfs, literature values) with fixed bounds, recorded in ADR 006.
- **P5 Correctly rounded primitives** vendored (exp, expm1, ln, pow; log1p from pramana's crmath_ext), unless upstream
  hosts a shared set at the pin; Rust's NaN semantics for min/max/clamp. As built: ADR 006's amendment (kimiya 2.0.1
  directly, `_jvn_km_cr_*`, `_jvn_pmn_cr_log1p`). Since 2.1.0 upstream hosts it: ganita's correctly rounded functions
  and the stdlib's min/max/clamp (ADR 006's 2.1.0 amendment).
- **P6 Both integrators in every bundle**: Rust names stay forward Euler, `jvn_*_rk4` twins give the `hisab` build;
  hisab 1.4.0's RK4 is transcribed (from kimiya's transcription), with no hisab dependency.
- **P7 Profiles**: `[lib]` and the additive `[lib.kimiya]` on an optional kimiya 2.0.1.
- **P8 Names** carry `jvn_` / `JVN_` / `_jvn_` (bayan already uses `jv_`).
- **P9 JSON byte-identical to serde_json**, hand-written codecs on a shortest-digit printer and bayan.
- **P10 Iterative and stateful code transcribed exactly** (the simplex, the samplers, the SSA, every integrator step).
- **P11 Seeded streams are part of the contract**; branch flips from correctly rounded primitives are counted at M0
  and documented.
- **P12 Callbacks** as function pointer + context with caller-owned buffers; wide results through caller buffers or
  handles.

## Consequences

- The project verifies itself with Cyrius, Python and MPFR only, from the first milestone; no Rust generator is
  built and later retired, and the repository does not grow by a corpus copy per part.
- Without running Rust, a misreading of the source shared by the Python model and the port would pass parity. The
  ported Rust tests, `validate.py`'s second model and P4's independent references guard against it.
- Seeded stochastic runs may differ from 1.1.0's in rare draws where an accurate `ln`/`sqrt` changes a PTRS branch;
  M0 measures it and the migration guide lists it.
- ADR 001 (hisab RK4 integration) is superseded by P6 and ADR 002 (feature-gated dependencies) amended by P7; both
  are marked at M0 step 2, when ADRs 005 (API divergences), 006 (correct rounding and accuracy bounds) and 007 (JSON)
  are written.

## Alternatives considered

- **A Rust generator for the golden corpus** (kimiya; rasayan and pramana until mid-port): rejected by the maintainer —
  it makes Rust a dependency of the port and defines correct as one implementation's output.
- **Commit the corpus** (rasayan, 43 MB tracked): rejected for P3's digests (pramana ADR 010).
- **Feature-style profiles for the integrators**: rejected for P6 — two bundles defining the same names differently is
  unsafe in Cyrius's single namespace.
