# Roadmap

> Open work only, by release. What shipped is in the [CHANGELOG](../../CHANGELOG.md): 2.0.0, the Cyrius port of the
> Rust crate 1.1.0 (its record is the plan of record, [`jivanu-port-plan.md`](jivanu-port-plan.md)), and 2.0.1, the
> P(-1) audit ([`audit-2.0.1.md`](audit-2.0.1.md)). Live state is in [`state.md`](state.md).

## What every release keeps

- **Versions.**
  - 2.0.x changes no API and no value: fixes, upkeep and bit-identical speed-ups.
  - 2.y.0 adds functions. A value that changes gets an ADR 005 row and a migration note.
  - A breaking change would be 3.0; none is planned.
- **A new function arrives the way the port's did:**
  - golden rows from the Python + MPFR model, each checked by an independent second model (ADR 004);
  - an accuracy reference with a bound that may only tighten (ADR 006);
  - unit tests and a benchmark;
  - a JSON codec for a new record type (ADR 007);
  - append-only enums;
  - and no Rust anywhere.

## 2.0.x — upkeep (no API change, bit-identical values)

- **Stand the reference on its own, then retire `rust-old/`.** The inventory (2026-12-03):
  - The tooling reads 25 files of the frozen crate as text: its 14 sources, its two test files, the example, hisab
    1.4.0's `ode.rs` and four kimiya 1.2.0 files.
  - Through imports, `gen.py --write` and `--check`, `validate.py`, four probes, surface parity and the Rust-test
    ledger all need them.
  - What they extract: the named constants; enum variants; struct fields and their Rust types; the genetics, ATP and
    biofilm-stage tables; taxonomy's predicates; JivanuError's messages; kimiya 1.2.0's gas constant; the public API
    surface; the 393 test names; plus verbatim expressions asserted as drift guards.

  Progress: steps 1–5 are done (parts 2a–2c; [ADR 008](../adr/008-the-reference-without-rust-old.md)). 126 facts are
  in `scripts/oracle/spec_facts.txt`, and the full gates pass on a copy of the tree without `rust-old/`. Step 6, the
  deletion, is the maintainer's.

  The plan:
  1. A spec snapshot. A freeze script writes what the tooling extracts, once, while `rust-old/` exists. Both
     readers check it (gen.py's and validate.py's), and it is committed as data, not Rust text.
  2. The readers read the snapshot. The golden digests prove the corpus unchanged.
  3. The drift guards, which assert Rust text verbatim, go.
  4. Surface parity and the ledger become frozen checks:
     - every `jvn_` name in the snapshot's surface stays defined (API stability);
     - every ledgered test stays in `tests/`.
  5. Proven on a copy of the tree without `rust-old/`: `gen.py --check`, the digests, `validate.py`, the probes, the
     gates.
  6. Then the maintainer deletes `rust-old/`, and CLAUDE.md's references to it change.
- **CI upkeep.** `checkout` (v7.0.1) and `action-gh-release` (v3.0.4) are re-pinned to Node 24 releases, unreleased.
  CI on `754fad8` ran checkout v7 with every job green and no deprecation warning. The next release runs
  action-gh-release, and the item goes then.
- **Upstream: filed, then adopted as each ships.** As of 2026-12-03 none has shipped: every sibling's latest release
  is the version jivanu pins, and hisab 3.5.0, the one newer, still has only a scalar `num_rk4`. The maintainer files
  the drafts in [`issues/`](issues/):
  - cyrius: unsigned 64-bit support, a feature named like its dependency, `_sb_grow_a`'s wrap;
  - bayan: integers at or past 2⁶³;
  - ganita: correctly rounded `exp`, `sin`, `cos`, `hypot`;
  - hisab: system ODE integrators.

  Adopting each fix as it ships:
  - A shared correctly rounded math module replaces the vendored `src/mathx*.cyr`: the same bits by definition, with
    faster kernels as the gain (`exp` 43 ns and `ln` 54 ns today).
  - hisab's system integrators replace the transcribed RK4 wherever they give the same bits.
  - bayan's reader fixes lift ADR 007's reader limits: an integer at or past 2⁶³, a repeated key, an integer `-0`.
    Documents serde reads then read, and the golden rows' reader-limit notes go.
- **Consumers.** bhava and kiran move from the Rust 1.x to 2.0; what they find is fixed in 2.0.x.

## 2.1.0 — accuracy (values change)

Three closed forms ADR 006's references found losing digits in the 1.x form. Each one needs:
- an ADR 005 row;
- a migration note;
- regenerated golden rows;
- a tightened bound.

The three forms:
- **logistic_growth and baranyi_roberts** as K·n₀ / (n₀ + (K − n₀)·e^(−rt)). The 1.x form cancels when n₀ > K:
  1.4·10⁵ ulp at n₀/K = 6·10⁵, t = 0.
- **arrhenius_growth_modifier** as exp(−Ea/R·(1/T − 1/T_ref)), one exponential. The 1.x ratio of two
  exponentials:
  - returns 0 at T = T_ref when k(T_ref) underflows (Ea = 10⁷ J/mol);
  - returns NaN when both overflow;
  - loses digits on a subnormal k.
- **steady_state_trough** as (dose / V_d) / expm1(k_e·τ). The 1.x form's 1 − e^(−k_e·τ) cancels for small k_e·τ:
  365 ulp at 1.2·10⁻³, and ∞ below 2⁻⁵³ where the trough is finite.

## 2.2.0 — predictive microbiology and PK/PD

Established methods next to what 1.1.0 has (its growth models, AUC rule and MIC indices).

- **Inactivation under heat or stress.** 1.1.0 models growth but not death. The models, the shapes GInaFiT fits:
  - Bigelow's log-linear D and z values;
  - the Weibull survival model (Mafart et al. 2002), of which first-order kinetics is the special case;
  - Geeraerd et al.'s (2000) shoulder-and-tail model.
- **The gamma concept.** μ = μ_opt·γ(T)·γ(pH)·γ(a_w): the cardinal factors multiplied (Zwietering et al.). It needs a
  water-activity factor beside 1.1.0's cardinal temperature and pH models; Rosso & Robinson (2001) give one, for
  moulds.
- **Linear-up/log-down AUC** beside `auc_trapezoidal`'s linear rule, never in its place.
  - The linear rule overestimates a declining first-order limb.
  - Linear-up/log-down is PKNCA's default for non-compartmental analysis.
- **The mutant selection window.**
  - The mutant prevention concentration (MPC) bounds it from above, the MIC from below.
  - Dosing is keyed to AUC24/MPC (Drlica & Zhao 2007), beside bridge.rs's AUC/MIC and Cmax/MIC indices.

## 2.3.0 — epidemiology and stochastic simulation

- **The SIR final size in closed form.**
  - z = 1 + W₀(−R₀·e^(−R₀))/R₀, with Lambert's W (Kermack & McKendrick 1927).
  - It is also an exact reference for the trajectories' end state.
  - Its W is the first primitive outside the vendored correctly rounded set, so it needs a correctly rounded or
    bounded W.
- **R_t from incidence** by the renewal equation (Cori et al. 2013), beside `effective_r`.
- **Adaptive tau-leaping** (Cao, Gillespie & Petzold 2005, 2006) beside the fixed-τ `tau_leaping`.
  - Its step bounds each propensity's relative change per leap.
  - It avoids negative populations without clamping.
  - Its seeded streams are new ones (P11).
- **The chemical Langevin equation.**

## 2.4.0 — metabolism at genome scale

- **A sparse, revised simplex** for genome-scale FBA and FVA (1,000+ reactions). The exact rational LP stays the
  reference.
- **Parsimonious FBA** (Lewis et al. 2010): among FBA's optima, the one with the least total flux, found by one more LP.
- **Gene–reaction rules (GPR)** and gene-essentiality screens.
- **SBML Level 3** import and export, in its own profile.

## 2.5.0 — dynamic and community metabolism

- Dynamic FBA (FBA coupled to an ODE), and diauxic growth / substrate switching.
- Community FBA (SteadyCom), on 2.4's genome-scale solver.
- Loopless FBA (Schellenberger et al. 2011): a mixed-integer problem, so a branch-and-bound over the simplex.
- Metabolic control analysis.

## 2.6.0 onward — specialized models

One minor release each, in the order consumers (sangha, joshua) ask for them:
- spatial reaction–diffusion on a lattice (biofilms);
- agent-based models of individual cells;
- gene regulatory networks (Hill kinetics);
- population genetics: Wright–Fisher, Moran, the coalescent;
- horizontal gene transfer (conjugation, transduction) coupled to growth;
- antimicrobial resistance across scales, from within-host PK/PD to between-host epidemiology;
- whole-cell components: macromolecular budgets, growth laws.

## Sources

The 2.2.0 and 2.3.0 items come from the 2.0.1 audit's external research:
- [GInaFiT guide](https://www.food.gov.uk/sites/default/files/media/document/fs241040glnafitmodelbuildguide.pdf):
  inactivation models;
- [ComBase Predictor notes](https://combase.ars.usda.gov/Documents/ComBasePredictorUpdateDecember2025.pdf): the gamma
  concept;
- [PKNCA's AUC methods](https://ftp.fau.de/cran/web/packages/PKNCA/vignettes/v23-auc-integration-methods.html):
  linear-up/log-down AUC;
- [Zhao & Drlica 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2734085): the mutant selection window, with an
  AUC24/MPC target of 20–70 for fluoroquinolones;
- [Cao, Gillespie & Petzold 2006](https://doi.org/10.1063/1.2159468): tau-leaping step selection;
- [Schellenberger et al. 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3030201): loopless FBA;
- Cori et al. 2013, *Am. J. Epidemiol.*: R_t estimation (EpiEstim).
