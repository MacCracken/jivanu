"""tests/golden/rng.tsv: rng.rs (crate-private; M1 part 2), on the accurate model (model_rng.py).

- `rng::Lcg::next_f64` (class A): in `u:seed i:n`, out `u:state f:u` — the state and the uniform after the n-th step,
  for seeds at the u64 edges and seeded ones, n from 1 to 10^4.
- `rng::Lcg::poisson` (class C: the branches depend on ln and exp): in `u:seed f:λ i:n`, out `v:n` then the n draws as
  `u:` and the final state `u:` — λ across Knuth's range, both sides of PTRS_THRESHOLD to the ulp, and PTRS up to 1e12.
- `rng::ln_factorial` (class C): k = 0 … 200, both sides of the switch at 20, and large k.
- `rng::Lcg::poisson [histogram]` (class C; M6 part 2, ADR 006's sampler row): n = 20,000 draws at one fixed seed per
  λ, from 0.5 through both sides of PTRS_THRESHOLD to 10^9. In `u:seed f:λ i:n i:lo i:width i:bins i:c`, out `v:bins+2`
  then the counts below lo, in each of the bins [lo + j·width, lo + (j + 1)·width) and past them, then Σk and
  Σ(k − c)² (c = ⌊λ⌋; both fit a u64). validate.py reproduces the counts and sets them against the exact pmf."""
import math

import golden as g
import model_rng as R

SEEDS = [0, 1, 42, 2026, 1 << 63, (1 << 64) - 1]
LAMBDAS = [1e-12, 1e-9, 0.001, 0.5, 1.0, 4.0, 10.0, 29.0, math.nextafter(30.0, 0.0), 30.0, math.nextafter(30.0, 60.0),
           31.0, 100.0, 1000.0, 1e4, 1e6, 1e9, 1e12]


HIST_LAMBDAS = [0.5, 1.0, 4.0, 10.0, math.nextafter(30.0, 0.0), 30.0, 31.0, 100.0, 1000.0, 1e4, 1e6, 1e9]
HIST_N = 20000


def hist_bins(lam):
    """(lo, width, bins): unit bins from 0 below λ = 40, else bins of ⌊σ/4⌋ over λ ± 6σ."""
    s = math.sqrt(lam)
    if lam < 40.0:
        return 0, 1, int(math.ceil(lam + 7.0 * s + 3.0))
    width = max(1, int(s / 4.0))
    lo = max(0, int(lam - 6.0 * s))
    return lo, width, int(math.ceil(12.0 * s / width)) + 1


def histogram(seed, lam, n, lo, width, bins, c):
    """The row's outputs: the under, binned and over counts, Σk and Σ(k − c)²."""
    r = R.Lcg(seed)
    counts = [0] * (bins + 2)
    s1 = s2 = 0
    for _ in range(n):
        k = r.poisson(lam)
        counts[0 if k < lo else min(1 + (k - lo) // width, bins + 1)] += 1
        s1 += k
        s2 += (k - c) ** 2
    assert s1 < 1 << 64 and s2 < 1 << 64
    return counts, s1, s2


def emit():
    m = g.Module("rng")
    for seed in SEEDS:
        for n in (1, 2, 3, 10, 100, 1000, 10000):
            r = R.Lcg(seed)
            u = 0.0
            for _ in range(n):
                u = r.next_f64()
            m.row("rng::Lcg::next_f64", "A", [g.u(seed), g.i(n)], [g.u(r.state), g.f(u)])
    for seed in SEEDS[:4]:
        for lam in LAMBDAS:
            r = R.Lcg(seed)
            draws = [r.poisson(lam) for _ in range(50)]
            m.row("rng::Lcg::poisson", "C", [g.u(seed), g.f(lam), g.i(50)],
                  [g.v(50)] + [g.u(d) for d in draws] + [g.u(r.state)])
    for lam in (1.0, 30.0, 1e6):
        r = R.Lcg(7)
        draws = [r.poisson(lam) for _ in range(1000)]
        m.row("rng::Lcg::poisson", "C", [g.u(7), g.f(lam), g.i(1000)],
              [g.v(1000)] + [g.u(d) for d in draws] + [g.u(r.state)])
    for k in list(range(0, 201)) + [1e3, 1e4, 1e6, 1e9, 1e12, 1e15]:
        m.row("rng::ln_factorial", "C", [g.f(float(k))], [g.f(R.ln_factorial(float(k)))])
    for j, lam in enumerate(HIST_LAMBDAS):
        seed, (lo, width, bins), c = 600 + j, hist_bins(lam), int(lam)
        counts, s1, s2 = histogram(seed, lam, HIST_N, lo, width, bins, c)
        m.row("rng::Lcg::poisson [histogram]", "C", [g.u(seed), g.f(lam), g.i(HIST_N), g.i(lo), g.i(width), g.i(bins),
                                                     g.i(c)],
              [g.v(bins + 2)] + [g.i(x) for x in counts] + [g.u(s1), g.u(s2)],
              brief=f"<{HIST_N} draws at λ = {lam!r}, {bins} bins>")
    return m
