# Roadmap

> Sequencing: what ships, in what order. Live state is in [`state.md`](state.md); the port's detail, decisions
> and tracking are in the plan of record, [`jivanu-port-plan.md`](jivanu-port-plan.md).

## 2.0.0 — the Cyrius port (released 2026-12-03)

jivanu 1.1.0 is the last Rust release and the port's functional spec (`rust-old/`). 2.0.0 is the same library in
Cyrius: every module, both integrators, the kimiya bridges, every test and benchmark, against an accuracy reference
with no Rust in the tooling (ADR 004).

| Milestone | Scope | Status |
|---|---|---|
| M0 | Prep and scaffold: the frozen spec, `cyrius port`, ADRs 004–007, the manifest and CI, the Python + MPFR oracle, the parity harness, the three-target baselines, the probes | done 2026-12-02 |
| M1 | Foundation: errors, correctly rounded primitives, JSON, the RK4 transcription, the LCG and Poisson samplers, constants | done 2026-12-02 |
| M2 | Growth, biofilm, taxonomy | done 2026-12-02 |
| M3 | Metabolism and the simplex (FBA/FVA) | done 2026-12-02 (parts 1, 2a, 2b) |
| M4 | Genetics | done 2026-12-02 |
| M5 | Epidemiology, pharmacokinetics, resistance | done 2026-12-02 (parts 1–4: epidemiology, pharmacokinetics, resistance, ADR 006's closed-form accuracy reference) |
| M6 | Stochastic simulation | done 2026-12-02 (parts 1–2: stochastic.rs, ADR 006's sampler and SSA reference) |
| M7 | Bridges, with `[lib.kimiya]` | done 2026-12-02 (parts 1–2: bridge.rs's base bridges, the kimiya bridges) |
| M8 | Release 2.0.0: ledger, surface parity, benchmark record, example, migration guide | done 2026-12-03 (parts 1–3: the example; the documents; the release, rehearsed) |

## After 2.0.0

### 2.0.x — no API change

- **2.0.1 — the P(-1) audit of 2.0.0** (in progress; [`audit-2.0.1.md`](audit-2.0.1.md)): the verification's holes
  (part 1), the code's robustness and security fixes (part 2), the documents (part 3), bit-identical speed-ups
  (part 4), the release (part 5).
- Retire `rust-old/` (the maintainer deletes it); bhava and kiran move to 2.0.
- File the upstream drafts in `issues/`; switch to a shared correctly rounded math module or hisab's system
  integrators when they ship (port plan §8).
- Performance and documentation.

### 2.1.x onward — the feature roadmap (carried from 1.x; Cyrius only)

**Accuracy** (found by ADR 006's references; each changes values, so an ADR 005 row and a migration note)
- logistic_growth and baranyi_roberts as K·n₀ / (n₀ + (K − n₀)·e^(−rt)): the 1.x form cancels when n₀ > K (1.4·10⁵
  ulp at n₀/K = 6·10⁵, t = 0; ADR 006's M5 part 4 amendment)
- arrhenius_growth_modifier as exp(−Ea/R·(1/T − 1/T_ref)), one exponential: the 1.x ratio of two returns 0 at T = T_ref
  when k(T_ref) underflows (Ea = 10⁷ J/mol), NaN when both overflow, and loses digits on a subnormal k (ADR 006's M7
  part 2 amendment)
- steady_state_trough as (dose / V_d) / expm1(k_e·τ): the 1.x form's 1 − e^(−k_e·τ) cancels for small k_e·τ (365 ulp at
  1.2·10⁻³, ∞ below 2⁻⁵³ where the trough is finite; ADR 006's M7 part 1 amendment)

**High-value extensions**
- Genome-scale FBA (1000+ reactions, sparse matrices / revised simplex)
- Dynamic FBA (dFBA) — coupled FBA + ODE
- Gene-reaction rules (GPR) and gene essentiality screens
- SBML Level 3 import/export (profile-gated)
- Diauxic growth / substrate switching

**From the 2.0.1 audit's external research** (P(-1) step 5: established methods next to what 1.1.0 already has; each
an addition, with the golden rows and an independent accuracy reference that any new function gets)
- *Predictive microbiology: inactivation.* 1.1.0 models growth (Gompertz, Baranyi–Roberts, Ratkowsky, the cardinal
  models) but not death under heat or stress. Bigelow's log-linear D and z values; the Weibull survival model
  (Mafart et al. 2002; first-order kinetics is its special case, β < 1 a tailing curve); the Geeraerd et al. (2000)
  shoulder-and-tail model (k_max, N_res), the shapes GInaFiT fits
  ([GInaFiT guide](https://www.food.gov.uk/sites/default/files/media/document/fs241040glnafitmodelbuildguide.pdf)).
- *Predictive microbiology: the gamma concept.* μ = μ_opt·γ(T)·γ(pH)·γ(a_w), the cardinal factors multiplied
  (Zwietering et al.; ComBase cites the 1996 form), with a water-activity factor beside 1.1.0's cardinal temperature
  and pH — Rosso & Robinson (2001) give a cardinal a_w model, for moulds
  ([ComBase Predictor notes](https://combase.ars.usda.gov/Documents/ComBasePredictorUpdateDecember2025.pdf)).
- *Pharmacokinetics.* `auc_trapezoidal` is the linear rule, which overestimates a declining, first-order limb;
  linear-up/log-down (linear while concentrations rise, logarithmic while they fall) is PKNCA's default and the more
  accurate NCA choice where elimination is first-order
  ([PKNCA: AUC integration methods](https://ftp.fau.de/cran/web/packages/PKNCA/vignettes/v23-auc-integration-methods.html)).
  Add it beside the linear rule, never in its place (1.x's values stay).
- *Resistance: the mutant selection window.* Between the MIC and the mutant prevention concentration (MPC, the MIC of
  the least susceptible single-step mutant); dosing keyed to AUC24/MPC (Drlica & Zhao 2007; a fluoroquinolone target
  of 20–70 in Zhao & Drlica 2008, [PMC2734085](https://pmc.ncbi.nlm.nih.gov/articles/PMC2734085)). Fits beside
  bridge.rs's AUC/MIC and Cmax/MIC indices.
- *Epidemiology.* The final size of the SIR epidemic in closed form, z = 1 + W₀(−R₀·e^(−R₀))/R₀ with Lambert's W
  (Kermack & McKendrick 1927), valid for any infectious-period distribution under homogeneous mixing (Ma & Earn) — an
  exact reference for the trajectories' end state too. The instantaneous reproduction number R_t from incidence by
  the renewal equation (Cori et al. 2013, *Am. J. Epidemiol.*; EpiEstim's gamma–Poisson update), beside 1.1.0's
  `effective_r`.
- *Stochastic simulation.* `tau_leaping` takes a fixed τ and saturates at 0; Cao, Gillespie & Petzold's step
  selection bounds each propensity's relative change per leap (J. Chem. Phys. 124, 044109, 2006,
  [doi:10.1063/1.2159468](https://doi.org/10.1063/1.2159468)), and their 2005 paper (J. Chem. Phys. 123, 054104)
  avoids negative populations without clamping. An adaptive leaper beside the fixed one (seeded streams are part of
  the contract: P11).
- *Metabolism.* FBA's optimum is rarely unique. Parsimonious FBA (Lewis et al. 2010) picks the optimum of least total
  flux — one more LP on the existing simplex — and loopless FBA (Schellenberger et al. 2011, *Biophys. J.*) removes
  thermodynamically infeasible cycles, a mixed-integer problem
  ([PMC3030201](https://pmc.ncbi.nlm.nih.gov/articles/PMC3030201)). pFBA first.
- *Accuracy practice for the above.* Each new closed form gets ADR 006's treatment: a correctly rounded (or bounded)
  primitive where it calls one (Lambert's W would be the first not in the vendored set), the source form's
  cancellation measured against an exact reference, a bound that may only tighten.

**Advanced / specialized**
- Spatial reaction-diffusion (lattice-based, for biofilm modeling)
- Agent-based individual cell modeling
- Gene regulatory networks (Hill-based transcription)
- Population genetics (Wright-Fisher, Moran, coalescent)
- HGT dynamics (conjugation/transduction kinetics coupled to growth)
- Metabolic control analysis (MCA)
- Community FBA (SteadyCom)
- Antimicrobial resistance evolution (within-host PK/PD → between-host epi)
- Chemical Langevin equation
- Whole-cell modeling components (macromolecular budgets, growth laws)

### Done in 1.x (Rust)

- Exact LP-based FBA/FVA (1.1.0: dense two-phase simplex)
