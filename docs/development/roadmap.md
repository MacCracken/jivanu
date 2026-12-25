# Roadmap

> Open work only, by release. What shipped is in the [CHANGELOG](../../CHANGELOG.md): 2.0.0, the Cyrius port of the
> Rust crate 1.1.0 (its record is the plan of record, [`jivanu-port-plan.md`](jivanu-port-plan.md)), and 2.0.1, the
> P(-1) audit ([`audit-2.0.1.md`](audit-2.0.1.md)), 2.0.2, whose upkeep made the reference independent of the
> Rust source ([ADR 008](../adr/008-the-reference-without-rust-old.md)), 2.0.3, kimiya's and pramana's 2.0.2
> (`const` tables, quiet NaNs) for bhava's Cyrius port, and 2.1.0, cyrius 6.7.24 with the stdlib's own functions in
> place of jivanu's copies. Live state is in [`state.md`](state.md).

## What every release keeps

- **Versions.**
  - A patch release changes no API and no value: fixes, upkeep and bit-identical speed-ups.
  - A minor release adds functions or changes an answer. A value that changes gets an ADR 005 row and a migration note.
  - A breaking change would be 3.0; none is planned.
- **A new function arrives the way the port's did:**
  - golden rows from the Python + MPFR model, each checked by an independent second model (ADR 004);
  - an accuracy reference with a bound that may only tighten (ADR 006);
  - unit tests and a benchmark;
  - a JSON codec for a new record type (ADR 007);
  - append-only enums;
  - and no Rust anywhere.

## 2.1.x — upkeep (no API change, bit-identical values)

- **Upstream: adopted as each ships.** 2.1.0 took up what cyrius 6.7.24 and its bundled libraries have: ganita's
  correctly rounded functions, the shortest-digit f64 text, `min` and `max` with Rust's NaN rule, three of the u64
  functions, and bayan's reader fixes, which lifted ADR 007's old reader limits. Two drafts in [`issues/`](issues/) are
  open:
  - cyrius: an unsigned 64-bit compare, a saturating subtraction and multiplication, an unsigned decimal formatter.
    They would replace `_jvn_u64_lt`, `_jvn_u64_sat_sub`, `_jvn_u64_sat_mul` and `_jvn_jw_u64`.
  - hisab: ODE integrators over a vector state. They would replace the transcribed RK4 wherever they give the same bits;
    hisab 3.6.0's `num_rk4_steps` is scalar, and its digits are not 1.4.0's.
- **Consumers.** bhava's Cyrius port consumes `[lib]` (four functions, since 2.0.2); kiran stays on the Rust 1.x. What
  they find is fixed in 2.1.x.

## 2.2.0 — accuracy (values change)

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

## 2.3.0 — predictive microbiology and PK/PD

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

## 2.4.0 — epidemiology and stochastic simulation

- **The SIR final size in closed form.**
  - z = 1 + W₀(−R₀·e^(−R₀))/R₀, with Lambert's W (Kermack & McKendrick 1927).
  - It is also an exact reference for the trajectories' end state.
  - ganita has no Lambert W, so it needs a correctly rounded or bounded one.
- **R_t from incidence** by the renewal equation (Cori et al. 2013), beside `effective_r`.
- **Adaptive tau-leaping** (Cao, Gillespie & Petzold 2005, 2006) beside the fixed-τ `tau_leaping`.
  - Its step bounds each propensity's relative change per leap.
  - It avoids negative populations without clamping.
  - Its seeded streams are new ones (P11).
- **The chemical Langevin equation.**

## 2.5.0 — metabolism at genome scale

- **A sparse, revised simplex** for genome-scale FBA and FVA (1,000+ reactions). The exact rational LP stays the
  reference.
- **Parsimonious FBA** (Lewis et al. 2010): among FBA's optima, the one with the least total flux, found by one more LP.
- **Gene–reaction rules (GPR)** and gene-essentiality screens.
- **SBML Level 3** import and export, in its own profile.

## 2.6.0 — dynamic and community metabolism

- Dynamic FBA (FBA coupled to an ODE), and diauxic growth / substrate switching.
- Community FBA (SteadyCom), on 2.5's genome-scale solver.
- Loopless FBA (Schellenberger et al. 2011): a mixed-integer problem, so a branch-and-bound over the simplex.
- Metabolic control analysis.

## 2.7.0 onward — specialized models

One minor release each, in the order consumers (sangha, joshua) ask for them:
- spatial reaction–diffusion on a lattice (biofilms);
- agent-based models of individual cells;
- gene regulatory networks (Hill kinetics);
- population genetics: Wright–Fisher, Moran, the coalescent;
- horizontal gene transfer (conjugation, transduction) coupled to growth;
- antimicrobial resistance across scales, from within-host PK/PD to between-host epidemiology;
- whole-cell components: macromolecular budgets, growth laws.

## Sources

The 2.3.0 and 2.4.0 items come from the 2.0.1 audit's external research:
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
