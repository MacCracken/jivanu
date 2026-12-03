"""ADR 006's sampler and SSA reference (port plan §5.1, M6 part 2): exact distributions and goodness of fit.

The golden histogram rows hold the algorithm's counts: rng.tsv's `rng::Lcg::poisson [histogram]` (20,000 draws at a
fixed seed per λ), stochastic.tsv's `stochastic::gillespie_ssa [final histogram]` and `growth::gillespie_birth_death
[final histogram]` (the final population over 2,000 seeded runs). Both models reproduce every count and the port
replays them, so these are the port's draws. This module sets each histogram against the distribution its process
follows exactly:

    Poisson(λ)                       the samplers: p_k = e^(−λ)·λ^k / k!
    Binomial(n₀, e^(−dt))            pure death: each individual survives to t independently
    n₀ + NegBin(n₀, e^(−bt))         pure birth (Yule): P(n) = C(n − 1, n₀ − 1)·p^n₀·(1 − p)^(n − n₀)
    Kendall's law, n₀-fold           linear birth–death from one ancestor: P(0) = α, P(n) = (1 − α)(1 − β)·β^(n − 1),
                                     α = d(E − 1)/(bE − d), β = b(E − 1)/(bE − d), E = e^((b − d)t); n₀ ancestors are
                                     independent, so the law from n₀ is its n₀-fold convolution

in double precision. The Poisson terms run by the recurrence p_(k+1) = p_k·λ/(k + 1) out from the mode, over λ ± 40σ,
and are divided by their sum: lgamma's anchor at the mode (relative error near 10⁻⁶ at λ = 10⁹) scales every term
alike, so the normalized cells are good to about 10⁻¹⁰, far under what 20,000 draws resolve. Two checks per row, at its fixed seed — so
deterministic, a pass stays a pass:

- Pearson's χ² over the row's cells, merged from the left until each expects at least 5 (the remainder joins the last
  group), with dof = groups − 1 and the p-value Q(dof/2, χ²/2) (the regularized upper incomplete gamma);
- the sample mean and variance against the law's, as z-scores: (m − μ)/√(σ²/n) and (s² − σ²)/√((μ₄ − σ⁴)/n).

Bounds (ADR 006): p ≥ 10⁻³ and |z| ≤ 4 for every row.
"""
import math

P_MIN = 1e-3
Z_MAX = 4.0


# ── the laws: each a function returning (cell probabilities, μ, σ², μ₄) ──

def _poisson_terms(lam, k_lo, k_hi):
    """p_k for k_lo ≤ k < k_hi, by the recurrence from the mode (one lgamma anchors it)."""
    mode = max(k_lo, min(int(lam), k_hi - 1))
    p_mode = math.exp(-lam + mode * math.log(lam) - math.lgamma(mode + 1.0)) if lam > 0 else (1.0 if mode == 0 else 0.0)
    out = {mode: p_mode}
    p = p_mode
    for k in range(mode, k_hi - 1):
        p = p * lam / (k + 1)
        out[k + 1] = p
    p = p_mode
    for k in range(mode, k_lo, -1):
        p = p * k / lam
        out[k - 1] = p
    return out


def poisson_cells(lam, lo, width, bins):
    """The probability of each histogram cell: below lo, each [lo + j·width, lo + (j + 1)·width), at or past the end."""
    s = math.sqrt(lam)
    k_lo = max(0, int(lam - 40.0 * s - 50.0))
    k_hi = int(lam + 40.0 * s + 50.0)
    terms = _poisson_terms(lam, k_lo, k_hi)
    cells = [[] for _ in range(bins + 2)]
    for k, p in terms.items():
        cells[0 if k < lo else min(1 + (k - lo) // width, bins + 1)].append(p)
    total = math.fsum(terms.values())
    return [math.fsum(c) / total for c in cells]


def _moments(pmf):
    """(μ, σ², μ₄) of a pmf given as {k: p}."""
    mu = math.fsum(k * p for k, p in pmf.items())
    var = math.fsum((k - mu) ** 2 * p for k, p in pmf.items())
    m4 = math.fsum((k - mu) ** 4 * p for k, p in pmf.items())
    return mu, var, m4


def _unit_cells(pmf, bins):
    cells = [0.0] * (bins + 1)
    for k, p in pmf.items():
        cells[min(k, bins)] += p
    return cells


def binomial_pmf(n0, p):
    return {k: math.comb(n0, k) * p ** k * (1.0 - p) ** (n0 - k) for k in range(n0 + 1)}


def yule_pmf(n0, p, k_max):
    return {n: math.comb(n - 1, n0 - 1) * p ** n0 * (1.0 - p) ** (n - n0) for n in range(n0, k_max)}


def birth_death_pmf(n0, b, d, t, k_max):
    """Kendall's law from n₀ (b ≠ d, both > 0): the one-ancestor law convolved n₀ times, truncated at k_max."""
    e = math.exp((b - d) * t)
    alpha = d * (e - 1.0) / (b * e - d)
    beta = b * (e - 1.0) / (b * e - d)
    one = [alpha] + [(1.0 - alpha) * (1.0 - beta) * beta ** (n - 1) for n in range(1, k_max)]
    law = [1.0] + [0.0] * (k_max - 1)
    for _ in range(n0):
        law = [math.fsum(law[i] * one[k - i] for i in range(k + 1)) for k in range(k_max)]
    return dict(enumerate(law))


def process_law(n0, b, d, t, k_max=400):
    """The exact law of a linear birth–death process's population at t, from n₀, as a pmf {k: p}."""
    if b == 0.0:
        return binomial_pmf(n0, math.exp(-d * t))
    if d == 0.0:
        return yule_pmf(n0, math.exp(-b * t), k_max)
    return birth_death_pmf(n0, b, d, t, k_max)


# ── the checks ──

def gamma_q(a, x):
    """The regularized upper incomplete gamma Q(a, x): the series below a + 1, Lentz's continued fraction above."""
    if x <= 0.0:
        return 1.0
    gln = math.lgamma(a)
    if x < a + 1.0:
        term = total = 1.0 / a
        ap = a
        for _ in range(10000):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) < abs(total) * 1e-16:
                break
        return max(0.0, 1.0 - total * math.exp(-x + a * math.log(x) - gln))
    tiny = 1e-300
    bb = x + 1.0 - a
    c = 1.0 / tiny
    dd = 1.0 / bb
    h = dd
    for i in range(1, 10000):
        an = -i * (i - a)
        bb += 2.0
        dd = an * dd + bb
        dd = tiny if abs(dd) < tiny else dd
        c = bb + an / c
        c = tiny if abs(c) < tiny else c
        dd = 1.0 / dd
        delta = dd * c
        h *= delta
        if abs(delta - 1.0) < 1e-16:
            break
    return math.exp(-x + a * math.log(x) - gln) * h


def chi_square(counts, cells):
    """(χ², dof, p) of observed counts against cell probabilities, cells merged from the left to expect ≥ 5 each."""
    n = sum(counts)
    groups = []
    o = e = 0.0
    for c, p in zip(counts, cells):
        o += c
        e += n * p
        if e >= 5.0:
            groups.append((o, e))
            o = e = 0.0
    if groups and (o or e):
        lo, le = groups.pop()
        groups.append((lo + o, le + e))
    chi2 = math.fsum((oo - ee) ** 2 / ee for oo, ee in groups)
    dof = len(groups) - 1
    return chi2, dof, gamma_q(dof / 2.0, chi2 / 2.0) if dof > 0 else 1.0


def z_scores(n, mean, var, mu, sigma2, m4):
    """The sample mean's and variance's z-scores against the law's μ, σ² and μ₄."""
    z_m = (mean - mu) / math.sqrt(sigma2 / n)
    z_v = (var - sigma2) / math.sqrt(max(m4 - sigma2 * sigma2, 1e-300) / n)
    return z_m, z_v


def judge(label, counts, cells, n, mean, var, law_moments):
    """One row: prints its record, returns the failure count (dof < 1, p < P_MIN or |z| > Z_MAX).

    At 0 degrees of freedom (the counts in fewer than two merged cells) the χ² test has nothing to test and its p is
    1 by convention, so the row fails rather than passing vacuously (jivanu 2.0.1, audit T10)."""
    chi2, dof, p = chi_square(counts, cells)
    z_m, z_v = z_scores(n, mean, var, *law_moments)
    bad = int(dof < 1) + int(p < P_MIN) + int(abs(z_m) > Z_MAX) + int(abs(z_v) > Z_MAX)
    print(f"    {label:58} χ² {chi2:8.2f} on {dof:3} dof, p {p:.3f}; mean z {z_m:+.2f}, variance z {z_v:+.2f}"
          + ("" if not bad else f"  FAILED (bounds dof ≥ 1, p ≥ {P_MIN}, |z| ≤ {Z_MAX})"))
    return bad


def poisson_row(lam, n, lo, width, bins, c, counts, s1, s2):
    """A `rng::Lcg::poisson [histogram]` row's checks: the cells against Poisson(λ), the moments from Σk, Σ(k − c)²."""
    mean = s1 / n
    var = s2 / n - (mean - c) ** 2
    return judge(f"Poisson(λ = {lam!r}), {n} draws", counts, poisson_cells(lam, lo, width, bins), n, mean, var,
                 (lam, lam, lam + 3.0 * lam * lam))


def final_row(label, n0, b, d, t, bins, counts):
    """A final-population histogram row's checks against the process's exact law (unit cells, the last one open)."""
    n = sum(counts)
    pmf = process_law(n0, b, d, t)
    if counts[-1]:
        print(f"    {label}: {counts[-1]} runs past the last cell; the moments need every value")
        return 1
    mean = math.fsum(k * c for k, c in enumerate(counts)) / n
    var = math.fsum((k - mean) ** 2 * c for k, c in enumerate(counts)) / n
    return judge(label, counts, _unit_cells(pmf, bins), n, mean, var, _moments(pmf))
