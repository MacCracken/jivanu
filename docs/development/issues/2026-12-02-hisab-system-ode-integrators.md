# hisab has no system ODE integrators (`rk4` over a vector state) — open

**File in:** hisab (`docs/development/issues/`) · **hisab version:** 3.5.0 · **Discovered:** first by kimiya's port
(kimiya ADR 0003, 2026-11-08: its "hisab feature request"), again by jivanu's (2026-12-02) · **Severity:** Low–Medium.

**2026-12-24, hisab 3.6.0:** still open. 3.6.0 added `num_rk4_steps(f, ctx, t0, y0, t_end, n)`, which integrates over
many steps with a compensated sum, but over one scalar, and its header says its digits are not 1.4.0's. jivanu keeps its
own system RK4 (`src/numerics.cyr`) until a hisab release integrates a vector state in 1.4.0's operation order.

## Summary

hisab 1.4.0 (Rust) had `num::rk4` and `num::rk4_trajectory` over a system `f(t, &[f64], &mut [f64])`, with a
Neumaier-compensated increment carried across steps. hisab 3.x's `num_rk4` is one **scalar** step, so every Cyrius
consumer of the old system integrators transcribes them: kimiya's `src/numerics.cyr` (`_km_rk4_step`,
`_km_rk4_trajectory`, also dopri45 and Euler–Maruyama over systems), and now jivanu (8 SIR/SEIR/SIRS, competition,
n-strain and two-compartment PK models, P6 of its port plan, transcribed from kimiya's copy).

## Proposed fix

System integrators with a function pointer and a context (`f(ctx, t, y, dy, n)`, the form kimiya's transcription uses),
writing into caller buffers, and — so consumers can switch without changing a bit — 1.4.0's operation order (the
Neumaier compensation, `t += h`) as the default or an option. kimiya's `src/numerics.cyr` is a reviewed starting point.
