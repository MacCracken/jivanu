# Roadmap

> Sequencing: what ships, in what order. Live state is in [`state.md`](state.md); the port's detail, decisions
> and tracking are in the plan of record, [`jivanu-port-plan.md`](jivanu-port-plan.md).

## 2.0.0 — the Cyrius port (in progress)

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
| M8 | Release 2.0.0: ledger, surface parity, benchmark record, example, migration guide | parts 1–2 done 2026-12-02 (the example; the documents); part 3 (the release) next |

## After 2.0.0

### 2.0.x — no API change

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
