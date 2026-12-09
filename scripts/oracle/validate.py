"""Every golden row against a second, independent model (ADR 004: two implementations must agree on every row).

    python3 -I -B scripts/oracle/validate.py .

gen.py writes the corpus from MPFR (mpfr.py) and Python's binary64 arithmetic. This file shares none of that: it
imports only the token codec (golden.py), and recomputes every output another way —
- class C (exp, ln, exp_m1, ln_1p, powf, log10) and √: Python's decimal module (libmpdec, whose exp, ln, log10 and
  sqrt are correctly rounded at any precision), rounded to binary64 by Ziv's method: widen the precision until the
  error interval rounds to one double. A true tie (pow with an integer or dyadic exponent) is settled exactly with
  fractions, so subnormal ties and exact results round as IEEE does — the case rasayan's mpfr_ref.py warns a
  fixed-precision decimal model gets wrong;
- class A and B arithmetic: exact rationals (fractions) and bit-level IEEE rules, not Python's float operators;
- constants: its own reading of rust-old/src's text, with its own completeness count;
- json (serde_json's text and reading decisions): check_json.py — exact-fraction shortest digits, a byte-level
  escaper and a hand-written RFC 8259 parser, sharing nothing with the emitter's model_json.py.
It also fixes each function's class (a row's class may not be widened), and checks ADR 006's accuracy references: the
simplex against exact rationals (exact_lp.py), the integrators' and the time-kill trapezoid's observed orders, every
closed form of M2–M5 and M7 against its exact formula within its fixed bound (closed_forms.py), and the samplers' and
SSA's histograms against their exact laws (stats.py). Exit status 1 on any disagreement."""
import math
import struct
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import check_json  # noqa: E402  (model 2 of serde_json; see its docstring)
import closed_forms  # noqa: E402  (ADR 006's closed-form accuracy reference; see its docstring)
import stats  # noqa: E402  (ADR 006's sampler and SSA reference: exact laws, goodness of fit)
import spec  # noqa: E402  (the spec's facts, spec_facts.txt: what this file reads from rust-old/)
import golden as g  # noqa: E402  (the token codec only)

M64 = (1 << 64) - 1
SIGN = 1 << 63
MAX_HALF_UP = Fraction(2 ** 1024 - 2 ** 970)        # DBL_MAX + half an ulp: at or past it, round to nearest is inf

CLASS = {
    "const": "A",
    "f64::exp": "C", "f64::ln": "C", "f64::exp_m1": "C", "f64::ln_1p": "C", "f64::powf": "C", "f64::log10": "C",
    "f64::sqrt": "B", "f64::powi": "B",
    "f64::floor": "A", "f64::abs": "A", "f64::neg": "A", "f64::max": "A", "f64::min": "A", "f64::clamp": "A",
    "f64::is_nan": "A", "f64::is_finite": "A", "f64 as u64": "A", "u64 as f64": "A", "u64::saturating_add": "A",
    "u64::saturating_sub": "A", "u64::saturating_mul": "A", "i64::unsigned_abs": "A", "f64::sum": "A",
    "enum AminoAcid": "A", "enum ChargeClass": "A", "enum GeneTransferMechanism": "A", "AminoAcid::one_letter": "A",
    "AminoAcid::three_letter": "A", "AminoAcid::full_name": "A", "AminoAcid::molecular_weight": "A",
    "AminoAcid::charge_class": "A", "AminoAcid::hydrophobicity": "A", "AminoAcid::isoelectric_point": "A",
    "translate_codon_to_aa": "A", "AminoAcid::from_one_letter": "A",
    "enum JivanuError": "A", "error::validate_finite": "A", "error::validate_positive": "A",
    "error::validate_non_negative": "A", "error::trajectory_capacity": "A",
    "rng::Lcg::next_f64": "A", "rng::Lcg::poisson": "C", "rng::ln_factorial": "C",
    "hisab::num::rk4": "B", "hisab::num::rk4_trajectory": "B",
}
CLASS.update({f"growth::{fn}": "B" for fn in (
    "doubling_time", "monod_kinetics", "chemostat_steady_state", "ratkowsky_temperature", "cardinal_temperature",
    "cardinal_ph", "maintenance_substrate_rate", "apparent_yield", "tilman_r_star", "cross_feeding_growth",
    "multi_species_chemostat")})
CLASS.update({f"growth::{fn}": "C" for fn in ("exponential_growth", "logistic_growth", "baranyi_roberts", "gompertz")})
CLASS.update({"lp::BoundedLp::maximize": "B"})
CLASS.update({f"enum {e}": "A" for e in ("Domain", "GramStain", "CellShape", "OxygenRequirement")})
CLASS.update({f"{t_}::{m_}": "A" for t_, m_ in (
    ("Domain", "is_eukaryotic"), ("Domain", "is_prokaryotic"), ("GramStain", "has_outer_membrane"),
    ("CellShape", "is_elongated"), ("OxygenRequirement", "tolerates_oxygen"),
    ("OxygenRequirement", "tolerates_anaerobic"), ("MicrobialProfile", "beta_lactam_susceptible"),
    ("MicrobialProfile", "can_form_endospores"), ("MicrobialProfile", "likely_motile"))})
CLASS.update({f"serde_json::{op}<{ty}>": "A" for op in ("to_string", "from_slice")
              for ty in ("Domain", "GramStain", "CellShape", "OxygenRequirement", "MicrobialProfile")})
CLASS.update({"biofilm::quorum_sensing": "A", "biofilm::diffusion_through_matrix": "B", "biofilm::attachment_rate": "B",
              "enum BiofilmStage": "A", "serde_json::to_string<BiofilmStage>": "A",
              "serde_json::from_slice<BiofilmStage>": "A"})
CLASS.update({"growth::competition_outcome": "A", "growth::competition_step": "B",
              "growth::competition_step[hisab]": "B", "growth::n_strain_competition_step": "B",
              "growth::n_strain_competition_step[hisab]": "B", "growth::gillespie_birth_death": "C"})
CLASS.update({f"serde_json::{op}<{ty}>": "A" for op in ("to_string", "from_slice")
              for ty in ("TwoStrainState", "CompetitionParams", "GillespieEvent", "CompetitionOutcome")})
CLASS.update({"growth::r_star_competition_winner": "A", "enum GrowthPhase": "A", "enum CompetitionOutcome": "A",
              "serde_json::to_string<GrowthPhase>": "A", "serde_json::from_slice<GrowthPhase>": "A"})
CLASS.update({f"serde_json::{op}<{ty}>": "A" for op in ("to_string", "from_slice")
              for ty in ("f64", "String", "u64", "i64", "bool", "Vec<f64>", "Vec<u64>", "JivanuError")})
CLASS.update({f"metabolism::{fn}": "B" for fn in (
    "michaelis_menten", "competitive_inhibition", "uncompetitive_inhibition", "noncompetitive_inhibition",
    "lineweaver_burk", "lineweaver_burk_line", "MetabolicNetwork::from_reactions", "MetabolicNetwork::net_production",
    "MetabolicNetwork::is_steady_state", "MetabolicNetwork::net_atp")})
CLASS.update({"metabolism::hill_equation": "C", "metabolism::emax_model": "C", "metabolism::glycolysis_atp": "A",
              "metabolism::oxidative_phosphorylation_atp": "A", "metabolism::total_aerobic_atp": "A",
              "FermentationType::atp_yield": "A", "enum InhibitionType": "A", "enum FermentationType": "A"})
CLASS.update({f"serde_json::{op}<{ty}>": "A" for op in ("to_string", "from_slice")
              for ty in ("InhibitionType", "FermentationType", "Reaction", "MetabolicNetwork", "FbaResult")})
CLASS.update({"metabolism::flux_balance_analysis": "B", "metabolism::flux_variability_analysis": "B"})
CLASS.update({f"genetics::{fn}": "B" for fn in ("mutation_rate", "hardy_weinberg", "selection_coefficient", "gc_content",
                                                "protein_molecular_weight")})
CLASS.update({f"genetics::{fn}": "A" for fn in ("invalid_dna_char", "translate_codon_to_aa", "translate_codon",
                                                "codon_degeneracy", "reverse_complement", "translate_orf")})
CLASS.update({f"serde_json::{op}<{ty}>": "A" for op in ("to_string", "from_slice")
              for ty in ("AminoAcid", "ChargeClass", "GeneTransferMechanism")})
CLASS.update({f"epidemiology::{fn}{sfx}": "B" for fn in ("sir_step", "seir_step", "sirs_step", "sir_trajectory",
                                                          "seir_trajectory") for sfx in ("", "[hisab]")})
CLASS.update({f"epidemiology::{fn}": "B" for fn in ("r_naught", "herd_immunity_threshold", "case_fatality_rate",
                                                     "effective_r", "critical_vaccination_coverage")})
CLASS.update({f"serde_json::{op}<{ty}>": "A" for op in ("to_string", "from_slice")
              for ty in ("SirState", "SeirState", "SeirParams", "SirsState", "SirsParams", "TwoCompartmentState",
                         "TwoCompartmentParams")})
CLASS.update({f"pharmacokinetics::{fn}": "B" for fn in ("half_life", "elimination_rate", "auc_iv_bolus", "auc_trapezoidal",
                                                         "plasma_concentration", "two_compartment_step",
                                                         "two_compartment_step[hisab]")})
CLASS.update({f"pharmacokinetics::{fn}": "C" for fn in ("iv_bolus_concentration", "oral_concentration", "oral_tmax",
                                                         "oral_cmax")})
CLASS.update({f"resistance::{fn}": "C" for fn in ("kill_curve", "combination_kill_curve")})
CLASS.update({f"resistance::{fn}": "B" for fn in ("resistance_transfer_rate", "fic_index", "fic_interaction",
                                                   "checkerboard")})
CLASS.update({"resistance::classify_interaction": "A", "enum AntibioticClass": "A", "enum DrugInteraction": "A"})
CLASS.update({f"serde_json::{op}<{ty}>": "A" for op in ("to_string", "from_slice")
              for ty in ("AntibioticClass", "DrugInteraction", "CheckerboardResult")})
# The histogram rows each law check must see (jivanu 2.0.1, audit T10: with none, the checks passed vacuously).
POISSON_HISTOGRAMS = 12
FINAL_HISTOGRAMS = 5
CLASS.update({"stochastic::gillespie_ssa": "C", "stochastic::tau_leaping": "C", "rng::Lcg::poisson [histogram]": "C",
              "stochastic::gillespie_ssa [final histogram]": "C", "growth::gillespie_birth_death [final histogram]": "C"})
CLASS.update({f"serde_json::{op}<{ty}>": "A" for op in ("to_string", "from_slice")
              for ty in ("StochasticReaction", "StochasticState")})
CLASS.update({f"bridge::{fn}": "C" for fn in ("time_above_mic", "regrowth_time", "post_antibiotic_effect",
                                               "multi_dose_concentration", "steady_state_trough", "time_kill_ode_step",
                                               "biofilm_kill_curve", "iv_time_kill", "oral_time_kill")})
CLASS.update({f"bridge::{fn}": "B" for fn in ("cmax_mic_ratio", "auc_mic_ratio", "dose_for_cmax_mic",
                                               "biofilm_limited_growth")})
CLASS.update({"bridge::biofilm_stage_growth_modifier": "A", "bridge::biofilm_mic_multiplier": "A"})
CLASS.update({f"bridge::{fn}": "C" for fn in ("arrhenius_growth_modifier", "h_concentration_to_growth_modifier",
                                               "temperature_adjusted_michaelis_menten")})
CLASS.update({"bridge::chemical_half_life_to_pk": "B"})
CLASS.update({f"serde_json::{op}<{ty}>": "A" for op in ("to_string", "from_slice")
              for ty in ("TimeKillPoint", "OralTimeKillParams")})


# ── binary64 from its bits, and exact rounding to binary64 ─────────────────────────────────────────────────────────

def fbits(b):
    return struct.unpack("<d", struct.pack("<Q", b & M64))[0]


def tobits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def is_nan_bits(b):
    return (b & ~SIGN & M64) > 0x7FF0000000000000


def is_inf_bits(b):
    return (b & ~SIGN & M64) == 0x7FF0000000000000


def round_fraction(q):
    """The binary64 nearest to the exact rational q, ties to even, overflowing to ±inf (q != 0)."""
    if abs(q) >= MAX_HALF_UP:
        return math.inf if q > 0 else -math.inf
    return q.numerator / q.denominator    # CPython's integer true division is correctly rounded, subnormals included


def ziv(approx):
    """Round a value known only through `approx(p)` -> (Decimal value, Decimal error bound) to binary64."""
    for p in (40, 80, 160, 320, 640, 1280, 2560):
        with localcontext() as ctx:
            ctx.prec = p + 10
            ctx.Emin = -9999999
            ctx.Emax = 9999999
            v, err = approx(p)
            lo, hi = float(v - err), float(v + err)
        if tobits(lo) == tobits(hi):
            return lo
    raise ArithmeticError("no convergence (a tie that needs an exact treatment)")


def dec(x):
    return Decimal(x)    # exact: every binary64 is a terminating decimal


def rel(v, p):
    return abs(v) * Decimal(10) ** (3 - p)


# ── class C and √: the decimal model ────────────────────────────────────────────────────────────────────────────────

def cr_exp(x):
    if x != x:
        return math.nan
    if x == math.inf:
        return math.inf
    if x == -math.inf:
        return 0.0
    if x == 0.0:
        return 1.0
    if x >= 710.0:                         # e^710 > DBL_MAX + half an ulp: round to nearest overflows
        return math.inf
    if x <= -746.0:                        # e^-746 < 2^-1075, half the smallest subnormal: rounds to +0
        return 0.0

    def a(p):
        v = dec(x).exp()
        return v, rel(v, p)
    return ziv(a)


def cr_ln(x):
    if x != x or x < 0.0:
        return math.nan
    if x == 0.0:
        return -math.inf
    if x == math.inf:
        return math.inf
    if x == 1.0:
        return 0.0

    def a(p):
        v = dec(x).ln()
        return v, rel(v, p)
    return ziv(a)


def cr_log10(x):
    if x != x or x < 0.0:
        return math.nan
    if x == 0.0:
        return -math.inf
    if x == math.inf:
        return math.inf
    q = Fraction(x)
    k = round(math.log10(x)) if x > 0 else 0
    for kk in (k - 1, k, k + 1):           # an exact power of ten has an exact logarithm
        if q == Fraction(10) ** kk:
            return float(kk)

    def a(p):
        v = dec(x).log10()
        return v, rel(v, p)
    return ziv(a)


def cr_expm1(x):
    if x != x:
        return math.nan
    if x == math.inf:
        return math.inf
    if x == -math.inf:
        return -1.0
    if x == 0.0:
        return x
    if x >= 710.0:
        return math.inf
    if x <= -40.0:                         # e^x < 2^-54: e^x - 1 is within a quarter ulp of -1
        return -1.0

    def a(p):
        d = dec(x)
        if abs(x) < 1e-5:                  # the Taylor series, no cancellation
            term, s, k = d, d, 1
            while abs(term) > abs(d) * Decimal(10) ** (-p - 5):
                k += 1
                term = term * d / k
                s += term
            return s, rel(s, p)
        with localcontext() as c2:
            c2.prec = p + 40 + max(0, -int(math.floor(math.log10(abs(x)))))
            v = d.exp() - 1
        return v, rel(v, p)
    return ziv(a)


def cr_log1p(x):
    if x != x or x < -1.0:
        return math.nan
    if x == -1.0:
        return -math.inf
    if x == math.inf:
        return math.inf
    if x == 0.0:
        return x

    def a(p):
        with localcontext() as c2:
            c2.prec = 1200                 # 1 + x exactly (a binary64 has at most 1,074 fractional digits)
            c2.Emin = -9999999
            y = dec(x) + 1
        v = y.ln()
        return v, rel(v, p)
    return ziv(a)


def cr_sqrt(x):
    if x != x or x < 0.0:
        return math.nan
    if x == 0.0 or x == math.inf:
        return x

    def a(p):
        v = dec(x).sqrt()
        return v, rel(v, p)
    return ziv(a)


def is_int(y):
    return math.isfinite(y) and y == math.floor(y)


def is_odd_int(y):
    return is_int(y) and abs(y) < 2.0 ** 53 and int(y) % 2 == 1


def iroot(n, j):
    """The exact 2^j-th root of the integer n >= 0, or None."""
    r = n
    for _ in range(j):
        s = math.isqrt(r)
        if s * s != r:
            return None
        r = s
    return r


def cr_pow(x, y):
    # IEEE 754-2019 §6.2: a signaling NaN operand gives a quiet NaN, ahead of §9.2.1's pow(x, ±0) = 1 and
    # pow(+1, y) = 1, which hold for a quiet NaN only (glibc's pow; jivanu 2.0.3, with kimiya 2.0.2's pow).
    for b in (tobits(x), tobits(y)):
        if is_nan_bits(b) and not (b >> 51) & 1:
            return math.nan
    if y == 0.0 or x == 1.0:
        return 1.0
    if x != x or y != y:
        return math.nan
    if math.isinf(y):
        if x == -1.0:
            return 1.0
        if (abs(x) < 1.0) == (y > 0):
            return 0.0
        return math.inf
    if math.isinf(x):
        if x > 0:
            return 0.0 if y < 0 else math.inf
        if y < 0:
            return -0.0 if is_odd_int(y) else 0.0
        return -math.inf if is_odd_int(y) else math.inf
    if x == 0.0:
        neg = math.copysign(1.0, x) < 0 and is_odd_int(y)
        if y < 0:
            return -math.inf if neg else math.inf
        return -0.0 if neg else 0.0
    sign = 1.0
    if x < 0:
        if not is_int(y):
            return math.nan
        if is_odd_int(y):
            sign = -1.0
        x = -x
    q = Fraction(x)
    if is_int(y) and abs(y) <= 4096:       # exact
        r = q ** int(y)
        return sign * round_fraction(r)
    yq = Fraction(y)
    j = (yq.denominator.bit_length() - 1)
    if yq.denominator == 1 << j and j <= 12 and abs(yq.numerator) <= 1 << 14:   # a dyadic exponent: maybe exact
        r = q ** yq.numerator
        num, den = iroot(r.numerator, j), iroot(r.denominator, j)
        if num is not None and den is not None:
            return sign * round_fraction(Fraction(num, den))

    with localcontext() as c3:
        c3.prec = 60
        c3.Emax = 9999999
        t0 = dec(y) * dec(x).ln()
    if t0 >= 710:                          # |x|^y = e^t: the cutoffs of cr_exp, far from either threshold here
        return sign * math.inf
    if t0 <= -746:
        return sign * 0.0

    def a(p):
        t = dec(y) * dec(x).ln()
        v = t.exp()
        return v, abs(v) * (abs(t) + 2) * Decimal(10) ** (3 - p)
    return sign * ziv(a)


# ── classes A and B: exact rationals and bit-level rules ────────────────────────────────────────────────────────────

def ieee_add(ab, bb):
    """a + b in binary64, round to nearest even, from the bits (the IEEE zero-sign and infinity rules)."""
    if is_nan_bits(ab) or is_nan_bits(bb):
        return math.nan
    a, b = fbits(ab), fbits(bb)
    if math.isinf(a) or math.isinf(b):
        if math.isinf(a) and math.isinf(b) and (ab >> 63) != (bb >> 63):
            return math.nan
        return a if math.isinf(a) else b
    s = Fraction(a) + Fraction(b)
    if s == 0:
        return -0.0 if (ab >> 63) and (bb >> 63) else 0.0
    return round_fraction(s)


def sq(xb):
    if is_nan_bits(xb):
        return math.nan
    if is_inf_bits(xb):
        return math.inf
    q = Fraction(fbits(xb))
    return 0.0 if q == 0 else round_fraction(q * q)


def floor_exact(xb):
    if is_nan_bits(xb) or is_inf_bits(xb) or (xb & ~SIGN & M64) == 0:
        return fbits(xb)
    q = Fraction(fbits(xb))
    n = q.numerator // q.denominator
    if n == 0:
        return 0.0
    return float(n)


def order_key(b):
    """A total order on non-NaN binary64 bit patterns that agrees with numeric order (−0 and +0 tie)."""
    mag = b & ~SIGN & M64
    if mag == 0:
        return 0
    return -mag if b >> 63 else mag


def max_rust(ab, bb):
    if is_nan_bits(bb):
        return ab
    if is_nan_bits(ab):
        return bb
    return ab if order_key(ab) > order_key(bb) else bb


def min_rust(ab, bb):
    if is_nan_bits(bb):
        return ab
    if is_nan_bits(ab):
        return bb
    return ab if order_key(ab) < order_key(bb) else bb


def clamp_rust(xb, lob, hib):
    r = xb
    if not is_nan_bits(r) and order_key(r) < order_key(lob):
        r = lob
    if not is_nan_bits(r) and order_key(r) > order_key(hib):
        r = hib
    return r


def f64_as_u64(xb):
    if is_nan_bits(xb):
        return 0
    if is_inf_bits(xb):
        return 0 if xb >> 63 else M64
    q = Fraction(fbits(xb))
    t = int(q)                               # truncates toward zero
    return 0 if t < 0 else min(t, M64)


def u64_as_f64(u):
    """Round-to-nearest-even of a 64-bit unsigned integer, by hand from its bits."""
    n = u.bit_length()
    if n <= 53:
        return math.ldexp(u, 0)
    sh = n - 53
    mant, rem, half = u >> sh, u & ((1 << sh) - 1), 1 << (sh - 1)
    if rem > half or (rem == half and mant & 1):
        mant += 1
        if mant == 1 << 53:
            mant >>= 1
            sh += 1
    return math.ldexp(mant, sh)


# ── the checks ──────────────────────────────────────────────────────────────────────────────────────────────────────

def tok_f(t):
    assert t.startswith("f:") and len(t) == 18, t
    return int(t[2:], 16)


def tok_i(t):
    assert t.startswith("i:"), t
    return int(t[2:])


def same_f(got_tok, want):
    """An f64 output token against an expected float or bit pattern: bit-identical, or both NaN."""
    gb = tok_f(got_tok)
    wb = want if isinstance(want, int) else tobits(want)
    if is_nan_bits(wb):
        return is_nan_bits(gb)
    return gb == wb


UNARY_C = {"f64::exp": cr_exp, "f64::ln": cr_ln, "f64::exp_m1": cr_expm1, "f64::ln_1p": cr_log1p,
           "f64::log10": cr_log10, "f64::sqrt": cr_sqrt}


def check_math_row(fn, ins, outs):
    if fn in UNARY_C:
        return same_f(outs[0], UNARY_C[fn](fbits(tok_f(ins[0]))))
    if fn == "f64::powf":
        return same_f(outs[0], cr_pow(fbits(tok_f(ins[0])), fbits(tok_f(ins[1]))))
    if fn == "f64::powi":
        return tok_i(ins[1]) == 2 and same_f(outs[0], sq(tok_f(ins[0])))
    if fn == "f64::floor":
        return same_f(outs[0], floor_exact(tok_f(ins[0])))
    if fn == "f64::abs":
        return same_f(outs[0], tok_f(ins[0]) & ~SIGN & M64)
    if fn == "f64::neg":
        return same_f(outs[0], tok_f(ins[0]) ^ SIGN)
    if fn in ("f64::max", "f64::min"):
        r = (max_rust if fn == "f64::max" else min_rust)(tok_f(ins[0]), tok_f(ins[1]))
        return same_f(outs[0], r)
    if fn == "f64::clamp":
        return same_f(outs[0], clamp_rust(tok_f(ins[0]), tok_f(ins[1]), tok_f(ins[2])))
    if fn == "f64::is_nan":
        return tok_i(outs[0]) == int(is_nan_bits(tok_f(ins[0])))
    if fn == "f64::is_finite":
        b = tok_f(ins[0])
        return tok_i(outs[0]) == int(not is_nan_bits(b) and not is_inf_bits(b))
    if fn == "f64 as u64":
        return tok_i(outs[0]) == f64_as_u64(tok_f(ins[0]))
    if fn == "u64 as f64":
        return same_f(outs[0], u64_as_f64(tok_i(ins[0])))
    if fn.startswith("u64::saturating_"):
        a, b = tok_i(ins[0]), tok_i(ins[1])
        assert 0 <= a <= M64 and 0 <= b <= M64
        r = {"add": a + b, "sub": a - b, "mul": a * b}[fn.rsplit("_", 1)[1]]
        return tok_i(outs[0]) == max(0, min(r, M64))
    if fn == "i64::unsigned_abs":
        return tok_i(outs[0]) == abs(tok_i(ins[0]))
    if fn == "f64::sum":
        n = int(ins[0][2:])
        acc = SIGN                                   # -0.0
        for t in ins[1:1 + n]:
            acc = tobits(ieee_add(acc, tok_f(t)))
        return same_f(outs[0], acc)
    raise KeyError(fn)


def spec_consts(root):
    """spec_consts's reading, recorded as a spec fact (spec.py): `root` is the repository's."""
    return _spec_consts()


@spec.fact("validate.spec_consts")
def _spec_consts():
    """jivanu 1.1.0's const/static items, read independently of rustsrc.py: (module::NAME, type, literal text)."""
    root = spec.ROOT
    found, lines_seen = [], 0
    for path in sorted((root / "rust-old" / "src").glob("*.rs")):
        text = path.read_text(encoding="utf-8")
        lib = text.split("#[cfg(test)]\nmod tests")[0]
        for line in lib.splitlines():
            words = line.split("//")[0].replace("pub(crate)", "").replace("pub ", "").split()
            if len(words) >= 2 and words[0] in ("const", "static") and words[1][:1].isupper():
                lines_seen += 1
                name, ty = words[1].rstrip(":"), words[2].rstrip(":") if words[1].endswith(":") else words[2]
                value = line.split("=", 1)[1].strip().rstrip(";").strip()
                found.append((f"{path.stem}::{name}", ty, value))
    return found, lines_seen


def check_constants(root, rows):
    found, n = spec_consts(root)
    bad = 0
    if len(rows) != len(found) or len(found) != n:
        print(f"constants: {len(rows)} rows, {len(found)} items read, {n} const/static lines")
        bad += 1
    by_name = {name: (ty, value) for name, ty, value in found}
    for fn, cls, ins, outs in rows:
        name = g.unpct(ins[0][2:]).decode()
        ty, text = by_name.get(name, (None, None))
        t = (text or "").replace("_", "")
        if ty == "f64":
            ok = same_f(outs[0], float(t))
        elif ty in ("usize", "u64"):
            ok = tok_i(outs[0]) == int(t)
        else:
            ok = False
        if not ok:
            print(f"constants: {name} differs from the spec ({ty} {text})")
            bad += 1
    return bad


# ── genetics tables: a second reading of genetics.rs, line by line ──────────────────────────────────────────────

def genetics_spec(root):
    """genetics_spec's reading, recorded as a spec fact (spec.py): `root` is the repository's."""
    return _genetics_spec()


@spec.fact("validate.genetics_spec")
def _genetics_spec():
    """{fn-or-method: {key: value text}} and the enums' variant lists, from a line-by-line pass over genetics.rs
    (rustsrc.py reads blocks with regular expressions; this tracks the current item and its pending match arms)."""
    root = spec.ROOT
    lines = (root / "rust-old" / "src" / "genetics.rs").read_text(encoding="utf-8").split("\n")
    stop = next(k for k, l in enumerate(lines) if l.strip() == "#[cfg(test)]" and "mod tests" in lines[k + 1])
    enums, tables, cur_enum, cur_fn, pending = {}, {}, None, None, []
    for raw in lines[:stop]:
        l = raw.split("//")[0].strip()
        if l.startswith("pub enum "):
            cur_enum = l.split()[2]
            enums[cur_enum] = []
            continue
        if cur_enum:
            if l == "}":
                cur_enum = None
            elif l.endswith(",") and l[:-1].isidentifier():
                enums[cur_enum].append(l[:-1])
            continue
        if " fn " in f" {l}" and "(" in l:
            cur_fn = l.split("fn ", 1)[1].split("(", 1)[0]
            pending = []
            continue
        if cur_fn is None or not l or l.startswith(("match", "}", "_ =>")):
            continue
        lhs, sep, rhs = l.partition("=>")
        keys = [t.strip().removeprefix("Self::").removeprefix("b\"").rstrip('"').strip("'")
                for t in lhs.replace("|", " | ").split("|") if t.strip()]
        pending += keys
        if sep:
            value = rhs.strip().rstrip(",")
            for k in pending:
                tables.setdefault(cur_fn, {})[k] = value
            pending = []
    return enums, tables


def check_genetics_tables(root, rows):
    enums, t = genetics_spec(root)
    bad = 0
    for fn, cls, ins, outs in rows:
        if fn.startswith("enum "):
            want = f"e:{fn[5:]}.{enums[fn[5:]][tok_i(ins[0])]}"
            ok = outs == [want]
        elif fn.startswith("AminoAcid::") and fn != "AminoAcid::from_one_letter":
            v = ins[0].split(".", 1)[1]
            text = t[fn.split("::")[1]][v]
            if text.startswith(("'", '"')):
                ok = outs == ["s:" + g.pct_bytes(text[1:-1].encode())]
            elif text.startswith("ChargeClass::"):
                ok = outs == ["e:ChargeClass." + text.split("::")[1]]
            else:
                ok = same_f(outs[0], float(text))
        elif fn == "translate_codon_to_aa":
            codon = g.unpct(ins[0][2:]).decode()
            ok = outs == ["e:AminoAcid." + t["decode_codon"][codon].removeprefix("Ok(AminoAcid::").rstrip(")")]
        elif fn == "AminoAcid::from_one_letter":
            ch = g.unpct(ins[0][2:]).decode()
            arms = t["from_one_letter"]
            hit = arms.get(ch.upper() if ch.isascii() else ch)     # Rust's to_ascii_uppercase: ASCII letters only
            ok = outs == (["e:AminoAcid." + hit.removeprefix("Ok(Self::").rstrip(")")] if hit else ["E:ComputationError"])
        else:
            ok = False
        if not ok:
            print(f"  FAILED genetics_tables: {fn} {' '.join(ins)} -> {' '.join(outs)}")
            bad += 1
    return bad


# ── the committed data files: every literal against the spec ────────────────────────────────────────────────────

def cyr_items(path):
    """{name: value} for every `const NAME = v;`, every member `NAME = v;` of an `enum X { … }` and every
    `var NAME: T[N] = { … };` (a list) of a generated file."""
    items, cur, in_enum = {}, None, False
    for raw in path.read_text(encoding="utf-8").split("\n"):
        l = raw.split("#")[0].strip()
        if not l:
            continue
        if cur is not None:
            if l == "};":
                items[cur[0]] = cur[1]
                cur = None
            else:
                cur[1].extend(x.strip() for x in l.split(",") if x.strip())
            continue
        if in_enum:
            if l == "}":
                in_enum = False
            else:
                name, value = l.rstrip(";").split(" = ")
                items[name.strip()] = value
            continue
        if l.startswith("const "):
            name, value = l[6:].rstrip(";").split(" = ")
            items[name] = value
        elif l.startswith("var ") and l.endswith("= {"):
            cur = (l[4:].split(":")[0], [])
        elif l.startswith("enum ") and l.endswith("{"):
            in_enum = True
    return items


def cyr_num(text):
    return float(text) if "." in text else int(text)


def cstr_at(items, var, k):
    data, off = items[var + "_BYTES"], int(items[var + "_OFF"][k])
    end = data.index("0", off)
    return bytes(int(b) for b in data[off:end]).decode()


@spec.fact("validate.rng_rs_has_half_ln_tau")
def _rng_rs_has_half_ln_tau():
    """Whether rng.rs's text holds 0.5·ln(2π)'s expression (the derived constant's source)."""
    return "0.5 * (2.0 * core::f64::consts::PI).ln()" in (spec.RUST / "src" / "rng.rs").read_text(encoding="utf-8")


def check_data_files(root):
    bad = []
    c = cyr_items(root / "src" / "constants.cyr")
    found, _ = spec_consts(root)
    # The one derived constant (2.0.1, audit F1): rng.rs's 0.5·ln(2π), its expression found in the spec's text, the
    # value by this file's own correctly rounded ln.
    if not _rng_rs_has_half_ln_tau():
        bad.append("constants.cyr: rng.rs no longer holds 0.5·ln(2π)'s expression")
    half_ln_tau = c.pop("_JVN_RNG_HALF_LN_TAU", None)
    if half_ln_tau is None or tobits(float(half_ln_tau)) != tobits(0.5 * cr_ln(2.0 * math.pi)):
        bad.append(f"constants.cyr: _JVN_RNG_HALF_LN_TAU = {half_ln_tau}, not 0.5 · cr_ln(2π)")
    if len(c) != len(found):
        bad.append(f"constants.cyr: {len(c)} consts, {len(found)} spec items")
    for name, ty, value in found:
        mod, item = name.split("::")
        got = c.get(f"_JVN_{mod.upper()}_{item}", c.get(f"JVN_{mod.upper()}_{item}"))
        want = value.replace("_", "")
        if got is None or (tobits(float(got)) != tobits(float(want)) if ty == "f64" else int(got) != int(want)):
            bad.append(f"constants.cyr: {name} = {got}, spec {value}")
    d = cyr_items(root / "src" / "genetics_data.cyr")
    enums, t = genetics_spec(root)
    for enum, prefix in (("AminoAcid", "JVN_AMINO_ACID"), ("ChargeClass", "JVN_CHARGE_CLASS"),
                         ("GeneTransferMechanism", "JVN_GENE_TRANSFER_MECHANISM")):
        vs = enums[enum]
        if int(d[prefix + "_COUNT"]) != len(vs):
            bad.append(f"{prefix}_COUNT")
        for k, v in enumerate(vs):
            snake = "".join(("_" + ch if ch.isupper() and j else ch.upper()) for j, ch in enumerate(v)).upper()
            if int(d[f"{prefix}_{snake}"]) != k or cstr_at(d, f"_{prefix}_VARIANT", k) != v:
                bad.append(f"{prefix}_{snake}")
    aa = enums["AminoAcid"]
    for k, v in enumerate(aa):
        if chr(int(d["_JVN_AMINO_ACID_ONE_LETTER"][k])) != t["one_letter"][v].strip("'"):
            bad.append(f"one_letter {v}")
        for col in ("three_letter", "full_name"):
            if cstr_at(d, f"_JVN_AMINO_ACID_{col.upper()}", k) != t[col][v].strip('"'):
                bad.append(f"{col} {v}")
        for col in ("molecular_weight", "hydrophobicity", "isoelectric_point"):
            if tobits(cyr_num(d[f"_JVN_AMINO_ACID_{col.upper()}"][k])) != tobits(float(t[col][v])):
                bad.append(f"{col} {v}")
        if enums["ChargeClass"][int(d["_JVN_AMINO_ACID_CHARGE_CLASS"][k])] != t["charge_class"][v].split("::")[1]:
            bad.append(f"charge_class {v}")
    bases = "TCAG"
    for k in range(64):
        codon = bases[k // 16] + bases[(k // 4) % 4] + bases[k % 4]
        if "Ok(AminoAcid::" + aa[int(d["_JVN_CODON_AMINO_ACID"][k])] + ")" != t["decode_codon"][codon]:
            bad.append(f"codon {codon}")
    arms = t["from_one_letter"]
    for k in range(26):
        cell, ch = int(d["_JVN_AMINO_ACID_FROM_LETTER"][k]), chr(65 + k)
        want = arms.get(ch)
        if (cell == int(d["_JVN_AMINO_ACID_NO_CODE"])) != (want is None) or (
                want and "Ok(Self::" + aa[cell] + ")" != want):
            bad.append(f"from_letter {ch}")
    if chr(int(d["_JVN_AMINO_ACID_STOP_CODE"])) != "*" or arms.get("*") != "Ok(Self::Stop)":
        bad.append("STOP_CODE")
    order = [d_ for d_ in "TCAG"]
    if [chr(int(x)) for x in d["_JVN_BASE_LETTER"]] != order:
        bad.append("_JVN_BASE_LETTER")
    codon_bases = {ch for k_ in t["decode_codon"] if len(k_) == 3 and k_.isupper() for ch in k_}
    for byte in range(256):
        up = chr(byte).upper() if byte < 128 else chr(byte)
        want = order.index(up) if up in codon_bases else 255
        if int(d["_JVN_BASE_INDEX"][byte]) != want:
            bad.append(f"_JVN_BASE_INDEX[{byte}]")
    deg = {k.removeprefix("AminoAcid::"): int(v) for k, v in t["codon_degeneracy"].items()}
    for k, v in enumerate(aa):
        n_codons = sum(1 for k_, c in t["decode_codon"].items()
                       if len(k_) == 3 and set(k_) <= set("TCAG") and c == f"Ok(AminoAcid::{v})")
        if int(d["_JVN_AMINO_ACID_CODON_DEGENERACY"][k]) != deg.get(v) or deg.get(v) != n_codons:
            bad.append(f"codon_degeneracy {v}: generated, the source's match and the codon table must agree")
    for b in bad:
        print("  FAILED data file:", b)
    print(f"data files: src/constants.cyr ({len(c)} consts), src/genetics_data.cyr ({len(d)} items): "
          f"{len(bad)} disagree")
    return len(bad)


@spec.fact("validate.error_rs")
def _error_rs():
    """error.rs re-read: the variant order and trajectory_capacity's ceiling (None if its rule reads otherwise)."""
    text = (spec.RUST / "src" / "error.rs").read_text(encoding="utf-8").split("#[cfg(test)]")[0]
    enum = text[text.index("pub enum JivanuError"):].split("\n}")[0]
    names = [l.strip().split("(")[0] for l in enum.splitlines() if l.strip().endswith("(String),")]
    return names, ((2 ** 63 - 1) // 64 if "isize::MAX as usize / 64" in text else None)


def check_error(root, rows):
    """error.rs re-read: the variant order, the validators' rules and trajectory_capacity's ceiling, from the text."""
    names, ceiling = _error_rs()
    bad = 0
    for fn, cls, ins, outs in rows:
        if fn == "enum JivanuError":
            ok = outs == ["s:" + names[tok_i(ins[0]) - 1]]
        elif fn.startswith("error::validate_"):
            b = tok_f(ins[0])
            x = fbits(b)
            good = not is_nan_bits(b) and not is_inf_bits(b) and {
                "error::validate_finite": True, "error::validate_positive": x > 0,
                "error::validate_non_negative": x >= 0}[fn]
            ok = outs == ([] if good else ["E:ComputationError"])
        elif fn == "error::trajectory_capacity":
            n = tok_i(ins[0]) + 1
            ok = outs == ([f"i:{n}"] if n < 2 ** 64 and ceiling and n <= ceiling else ["E:ComputationError"])
        else:
            ok = False
        if not ok:
            print(f"  FAILED error: {fn} {' '.join(ins)} -> {' '.join(outs)}")
            bad += 1
    return bad


# ── rng.rs: a second transcription on the decimal primitives ─────────────────────────────────────────────────────

_RNG_SETUP = {}       # λ -> Knuth's e^-λ, or PTRS's (ln λ, b, a, ln(1/α), v_r): the same values each draw recomputes


class _Rng:
    """rng.rs again, written apart from model_rng.py: exact integers for the LCG, the decimal model's ln / exp / sqrt."""

    def __init__(self, seed, mult):
        self.s, self.mult = (seed + 1) % 2 ** 64, mult

    def uniform(self):
        self.s = (self.s * self.mult + 1) % 2 ** 64
        return float(Fraction(self.s >> 33, 2 ** 31))

    def draw(self, lam):
        if lam < 30.0:
            if lam not in _RNG_SETUP:                     # the per-λ constants, once (M6 part 2: 20,000 draws a λ)
                _RNG_SETUP[lam] = cr_exp(-lam)
            limit, k, p = _RNG_SETUP[lam], 0, 1.0
            while True:
                k += 1
                p = p * self.uniform()
                if p <= limit:
                    return max(k - 1, 0)
        if lam not in _RNG_SETUP:
            sl = cr_sqrt(lam)
            b = 0.931 + 2.53 * sl
            _RNG_SETUP[lam] = (cr_ln(lam), b, -0.059 + 0.02483 * b, cr_ln(1.1239 + 1.1328 / (b - 3.4)),
                               0.9277 - 3.6224 / (b - 2.0))
        ll, b, a, lia, vr = _RNG_SETUP[lam]
        while True:
            u = self.uniform() - 0.5
            v = self.uniform()
            us = 0.5 - abs(u)
            x = (2.0 * a / us + b) * u + lam + 0.43
            k = float(math.floor(x)) if math.isfinite(x) else x     # λ = ∞: ±∞ or NaN pass through floor
            if us >= 0.07 and v <= vr:
                return _rs_as_u64(k)
            if k < 0.0 or (us < 0.013 and v > us):
                continue
            if cr_ln(v) + lia - cr_ln(a / (us * us) + b) <= -lam + k * ll - _ln_fact(k):
                return _rs_as_u64(k)


def _rs_as_u64(k):
    """`k as u64` for an integer-valued f64: NaN and negatives 0, past 2^64 − 1 (+∞ included) 2^64 − 1."""
    if k != k or k < 0.0:
        return 0
    return M64 if k >= 2.0 ** 64 else int(k)


def _ln_fact(k):
    if k < 20.0:
        prod, i = 1.0, 2.0
        while i <= k:
            prod, i = prod * i, i + 1.0
        return cr_ln(prod)
    x = k + 1.0
    x2 = x * x
    return ((x - 0.5) * cr_ln(x) - x + 0.5 * cr_ln(2.0 * math.pi) + 1.0 / (12.0 * x)
            - 1.0 / (360.0 * x * x2) + 1.0 / (1260.0 * x * x2 * x2))


@spec.fact("validate.lcg_multiplier")
def lcg_multiplier():
    """rng.rs's LCG_MULTIPLIER, by a text split (not rustsrc.py's reader)."""
    text = (spec.RUST / "src" / "rng.rs").read_text(encoding="utf-8")
    return int(text.split("const LCG_MULTIPLIER: u64 = ")[1].split(";")[0].replace("_", ""))


def check_rng(root, rows):
    mult = lcg_multiplier()
    bad = 0
    hist = []
    for fn, cls, ins, outs in rows:
        if fn == "rng::Lcg::next_f64":
            r = _Rng(tok_i(ins[0]), mult)
            u = 0.0
            for _ in range(tok_i(ins[1])):
                u = r.uniform()
            ok = tok_i(outs[0]) == r.s and same_f(outs[1], u)
        elif fn == "rng::Lcg::poisson":
            r = _Rng(tok_i(ins[0]), mult)
            lam, n = fbits(tok_f(ins[1])), tok_i(ins[2])
            want = [f"v:{n}"] + [f"i:{r.draw(lam)}" for _ in range(n)]
            ok = outs == want + [f"i:{r.s}"]
        elif fn == "rng::ln_factorial":
            ok = same_f(outs[0], _ln_fact(fbits(tok_f(ins[0]))))
        elif fn == "rng::Lcg::poisson [histogram]":
            seed, lam = tok_i(ins[0]), fbits(tok_f(ins[1]))
            n, lo, width, bins, c = (tok_i(t) for t in ins[2:])
            r, counts, s1, s2 = _Rng(seed, mult), [0] * (bins + 2), 0, 0
            for _ in range(n):
                k = r.draw(lam)
                counts[0 if k < lo else min(1 + (k - lo) // width, bins + 1)] += 1
                s1, s2 = s1 + k, s2 + (k - c) ** 2
            ok = outs == [f"v:{bins + 2}"] + [f"i:{x}" for x in counts] + [f"i:{s1}", f"i:{s2}"]
            if ok:
                hist.append((lam, n, lo, width, bins, c, counts, s1, s2))
        else:
            ok = False
        if not ok:
            print(f"  FAILED rng: {fn} {' '.join(ins)}")
            bad += 1
    if len(hist) != POISSON_HISTOGRAMS:
        print(f"  FAILED rng: {len(hist)} Poisson histograms reach the law check, not {POISSON_HISTOGRAMS}")
        bad += 1
    print("  rng: the samplers' histograms against the exact Poisson pmf (ADR 006):")
    bad += sum(stats.poisson_row(*h) for h in hist)
    return bad


# ── hisab 1.4.0's RK4 on jivanu's right-hand sides: a second transcription ─────────────────────────────────────────

def _deriv(system, p, y):
    """jivanu's closures, re-entered from the Rust text: each component as Rust's precedence groups it."""
    if system == 1:
        b, g_ = p
        return [((-b) * y[0]) * y[1], ((b * y[0]) * y[1]) - (g_ * y[1]), g_ * y[1]]
    if system == 2:
        b, s_, g_ = p
        return [((-b) * y[0]) * y[2], ((b * y[0]) * y[2]) - (s_ * y[1]), (s_ * y[1]) - (g_ * y[2]), g_ * y[2]]
    if system == 3:
        b, g_, d, nu = p
        return [((((-b) * y[0]) * y[1]) + (d * y[2])) - (nu * y[0]), ((b * y[0]) * y[1]) - (g_ * y[1]),
                ((g_ * y[1]) - (d * y[2])) + (nu * y[0])]
    if system == 4:
        r1, r2, k1, k2, a12, a21 = p
        return [(r1 * y[0]) * (1.0 - ((y[0] + (a12 * y[1])) / k1)), (r2 * y[1]) * (1.0 - ((y[1] + (a21 * y[0])) / k2))]
    if system == 5:
        ke, k12, k21 = p
        return [((-(ke + k12)) * y[0]) + (k21 * y[1]), (k12 * y[0]) - (k21 * y[1])]
    if system == 6:                        # growth.rs n_strain_derivative: Σ_j α_ij·y_j folded from −0.0
        rates, caps, alpha = p
        out = []
        for i in range(len(y)):
            acc = -0.0
            for j in range(len(y)):
                acc = acc + (alpha[i][j] * y[j])
            out.append((rates[i] * y[i]) * (1.0 - (acc / caps[i])))
        return out
    raise KeyError(system)


def _rk4_points(system, p, t0, y0, t_end, n):
    h = (t_end - t0) / float(n)
    y, comp, t = list(y0), [0.0] * len(y0), t0
    pts = [(t, list(y))]
    for _ in range(n):
        half = 0.5 * h
        k1 = _deriv(system, p, y)
        k2 = _deriv(system, p, [yi + half * ki for yi, ki in zip(y, k1)])
        k3 = _deriv(system, p, [yi + half * ki for yi, ki in zip(y, k2)])
        k4 = _deriv(system, p, [yi + h * ki for yi, ki in zip(y, k3)])
        sixth = h / 6.0
        for i, yi in enumerate(y):
            d = sixth * (((k1[i] + 2.0 * k2[i]) + 2.0 * k3[i]) + k4[i])
            s = yi + d
            comp[i] += ((yi - s) + d) if abs(yi) >= abs(d) else ((d - s) + yi)
            y[i] = s + comp[i]
        t = t + h
        pts.append((t, list(y)))
    return pts


def tok_v(t):
    assert t.startswith("v:"), t
    return int(t[2:])


def check_numerics(rows):
    bad = 0
    for fn, cls, ins, outs in rows:
        system, np_ = tok_i(ins[0]), tok_v(ins[1])
        p = [fbits(tok_f(x)) for x in ins[2:2 + np_]]
        t0 = fbits(tok_f(ins[2 + np_]))
        dim = tok_v(ins[3 + np_])
        y0 = [fbits(tok_f(x)) for x in ins[4 + np_:4 + np_ + dim]]
        t_end, n = fbits(tok_f(ins[4 + np_ + dim])), tok_i(ins[5 + np_ + dim])
        if n == 0:
            ok = outs == ["E:SimulationFailed"]
        else:
            pts = _rk4_points(system, p, t0, y0, t_end, n)
            want = []
            if fn == "hisab::num::rk4":
                want = [len(pts[-1][1])] + pts[-1][1]
                ok = tok_v(outs[0]) == want[0] and all(same_f(o, w) for o, w in zip(outs[1:], want[1:]))
                ok = ok and len(outs) == 1 + dim
            else:
                flat = [x for t, y in pts for x in [t] + y]
                ok = tok_v(outs[0]) == len(pts) and len(outs) == 1 + len(flat) and all(
                    same_f(o, w) for o, w in zip(outs[1:], flat))
        if not ok:
            print(f"  FAILED numerics: {fn} {' '.join(ins)[:120]}")
            bad += 1
    return bad


# ── growth (M2 part 1a): growth.rs's closed forms, every operation an exact rational rounded once ──
#
# A second transcription of growth.rs's 16 closed-form functions, written from the Rust text again and sharing nothing
# with model_growth.py: each + − × ÷ is the exact rational sum, difference, product or quotient rounded once to
# binary64 (IEEE's rules for zeros, infinities and NaN written out), exp and ln are the decimal model's (cr_exp,
# cr_ln), max and clamp the bit-level rules above. The validators are error.rs's, as bit tests.

class _Refused(Exception):
    def __init__(self, variant):
        super().__init__(variant)
        self.variant = variant


def _neg_bit(x):
    return math.copysign(1.0, x) < 0


def x_add(a, b):
    return ieee_add(tobits(a), tobits(b))


def x_sub(a, b):
    return ieee_add(tobits(a), tobits(b) ^ SIGN)


def x_mul(a, b):
    if a != a or b != b:
        return math.nan
    s = _neg_bit(a) != _neg_bit(b)
    if math.isinf(a) or math.isinf(b):
        return math.nan if a == 0 or b == 0 else (-math.inf if s else math.inf)
    q = Fraction(a) * Fraction(b)
    return (-0.0 if s else 0.0) if q == 0 else round_fraction(q)


def x_div(a, b):
    if a != a or b != b or (math.isinf(a) and math.isinf(b)) or (a == 0 and b == 0):
        return math.nan
    s = _neg_bit(a) != _neg_bit(b)
    if math.isinf(a) or b == 0:
        return -math.inf if s else math.inf
    if math.isinf(b) or a == 0:
        return -0.0 if s else 0.0
    return round_fraction(Fraction(a) / Fraction(b))


def x_neg(a):
    return fbits(tobits(a) ^ SIGN)


def _fin(*xs):
    for x in xs:
        b = tobits(x)
        if is_nan_bits(b) or is_inf_bits(b):
            raise _Refused("ComputationError")


def _pos(*xs):
    for x in xs:
        _fin(x)
        if (tobits(x) & ~SIGN & M64) == 0 or tobits(x) >> 63:
            raise _Refused("ComputationError")


def _nonneg(*xs):
    for x in xs:
        _fin(x)
        b = tobits(x)
        if b >> 63 and (b & ~SIGN & M64) != 0:
            raise _Refused("ComputationError")


def _gr_monod(s, mu, k):
    _nonneg(s)
    _pos(mu, k)
    return x_div(x_mul(mu, s), x_add(k, s))


def _gr_rstar(mu, k, d):
    _pos(mu, k, d)
    if d >= mu:
        raise _Refused("SimulationFailed")
    return x_div(x_mul(k, d), x_sub(mu, d))


_LN2, _E, _MAX = fbits(0x3FE62E42FEFA39EF), fbits(0x4005BF0A8B145769), fbits(0x7FEFFFFFFFFFFFFF)


def _gr_eval(fn, a):
    """The Ok value of growth::<fn> on args a, or raises _Refused."""
    if fn == "exponential_growth":
        _pos(a[0]); _fin(a[1]); _nonneg(a[2])
        return x_mul(a[0], cr_exp(x_mul(a[1], a[2])))
    if fn == "logistic_growth":
        n0, r, cap, t = a
        _pos(n0); _fin(r); _pos(cap); _nonneg(t)
        e = cr_exp(x_mul(x_neg(r), t))
        return x_div(cap, x_add(1.0, x_mul(x_div(x_sub(cap, n0), n0), e)))
    if fn == "doubling_time":
        _pos(a[0])
        return x_div(_LN2, a[0])
    if fn == "monod_kinetics":
        return _gr_monod(*a)
    if fn == "chemostat_steady_state":
        d, mu, k, sf, y = a
        _pos(d, mu, k); _nonneg(sf); _pos(y)
        if d >= mu:
            raise _Refused("SimulationFailed")
        s = x_div(x_mul(k, d), x_sub(mu, d))
        return fbits(max_rust(tobits(x_mul(y, x_sub(sf, s))), 0)), s
    if fn in ("baranyi_roberts", "gompertz"):
        n0, nm, mu, lag, t = a
        _pos(n0, nm, mu); _nonneg(lag, t)
        if fn == "baranyi_roberts":
            if t <= lag:
                return n0
            e = cr_exp(x_mul(x_neg(mu), x_sub(t, lag)))
            return x_div(nm, x_add(1.0, x_mul(x_div(x_sub(nm, n0), n0), e)))
        if nm <= n0:
            raise _Refused("ComputationError")
        big_a = cr_ln(x_div(nm, n0))
        ex = x_add(x_mul(x_div(x_mul(mu, _E), big_a), x_sub(lag, t)), 1.0)
        return x_mul(n0, cr_exp(x_mul(big_a, cr_exp(x_neg(cr_exp(ex))))))
    if fn == "ratkowsky_temperature":
        b, tc, tmin = a
        _pos(b); _fin(tc, tmin)
        if tc <= tmin:
            return 0.0
        d = x_sub(tc, tmin)
        return x_mul(x_mul(x_mul(b, b), d), d)
    if fn in ("cardinal_temperature", "cardinal_ph"):
        x, lo, opt, hi = a
        _fin(x, lo, opt, hi)
        if lo >= opt or opt >= hi:
            raise _Refused("ComputationError")
        if x <= lo or x >= hi:
            return 0.0
        if fn == "cardinal_temperature":
            d = x_sub(x, lo)
            num = x_mul(x_sub(x, hi), x_mul(d, d))
            inner = x_sub(x_mul(x_sub(opt, lo), x_sub(x, opt)),
                          x_mul(x_sub(opt, hi), x_sub(x_add(opt, lo), x_mul(2.0, x))))
            den = x_mul(x_sub(opt, lo), inner)
        else:
            num = x_mul(x_sub(x, lo), x_sub(x, hi))
            d = x_sub(x, opt)
            den = x_sub(num, x_mul(d, d))
            if math.isfinite(den) and abs(Fraction(den)) < Fraction(fbits(0x3CD203AF9EE75616)):   # the double 1e-15
                return 0.0
        return fbits(clamp_rust(tobits(x_div(num, den)), 0, tobits(1.0)))
    if fn == "maintenance_substrate_rate":
        _nonneg(a[0]); _pos(a[1]); _nonneg(a[2])
        return x_add(x_div(a[0], a[1]), a[2])
    if fn == "apparent_yield":
        _pos(a[0], a[1]); _nonneg(a[2])
        return x_div(a[0], x_add(x_div(a[0], a[1]), a[2]))
    if fn == "tilman_r_star":
        return _gr_rstar(*a)
    if fn == "r_star_competition_winner":
        return _gr_rstar(a[0], a[1], a[4]) < _gr_rstar(a[2], a[3], a[4])
    if fn == "cross_feeding_growth":
        _nonneg(a[0], a[1], a[2]); _pos(a[3], a[4])
        return _gr_monod(x_mul(x_mul(a[2], a[0]), a[1]), a[3], a[4])
    raise KeyError(fn)


def _gr_multi(mu, k, d):
    if len(mu) != len(k) or not mu:
        raise _Refused("ComputationError")
    _pos(d)
    best, idx = _MAX, 0
    for i in range(len(mu)):
        r = _gr_rstar(mu[i], k[i], d)
        if r < best:
            best, idx = r, i
    return idx, best


def growth_spec(root):
    """growth.rs's two enums by a line scan of the source (not rustsrc.py's reader)."""
    return module_enums(root, "growth")


def module_enums(root, module):
    """module_enums's reading, recorded as a spec fact (spec.py): `root` is the repository's."""
    return _module_enums(module)


@spec.fact("validate.module_enums")
def _module_enums(module):
    """{enum: [variant]} of a module's pub enums, by a line scan of its source (not rustsrc.py's reader)."""
    root = spec.ROOT
    lines = (root / "rust-old" / "src" / f"{module}.rs").read_text(encoding="utf-8").split("#[cfg(test)]")[0].split("\n")
    out, cur = {}, None
    for l in lines:
        s = l.strip()
        if s.startswith("pub enum ") and s.endswith("{"):
            cur = s.split()[2]
            out[cur] = []
        elif cur is not None:
            if s == "}":
                cur = None
            elif s.endswith(",") and s[:-1].isidentifier():
                out[cur].append(s[:-1])
    return out


def check_growth(root, rows):
    enums = growth_spec(root)
    notes = {}
    for line in (root / "tests" / "golden" / "growth.tsv").read_text(encoding="utf-8").split("\n"):
        c = line.split("\t")
        if len(c) == 5 and not line.startswith("#"):
            notes[(c[0], tuple([] if c[2] == "-" else c[2].split(" ")))] = c[4]
    phases = enums["GrowthPhase"]
    bad = 0
    for fn, cls, ins, outs in rows:
        name = fn.split("::", 1)[-1]
        try:
            if fn.startswith("enum "):
                ok = outs == ["s:" + enums[fn[5:]][tok_i(ins[0])]]
            elif fn == "serde_json::to_string<GrowthPhase>":
                v = ins[0].split(".", 1)[1]
                ok = v in phases and outs == ["s:" + g.pct_bytes(check_json.text_str(v.encode()))]
            elif fn == "serde_json::from_slice<GrowthPhase>":
                ok = outs == _unit_read(check_json.unpct(ins[0][2:]), phases, "GrowthPhase")
            elif fn in _GR_JSON_STRUCTS or fn in ("serde_json::to_string<CompetitionOutcome>",
                                                    "serde_json::from_slice<CompetitionOutcome>"):
                ok = _gr_json_row(root, fn, ins, outs, notes.get((fn, tuple(ins)), ""), enums)
            elif name == "competition_outcome":
                a = [fbits(tok_f(x)) for x in ins]
                try:
                    _pos(a[2], a[3]); _nonneg(a[4], a[5])
                    s1, s2 = a[4] < x_div(a[2], a[3]), a[5] < x_div(a[3], a[2])
                    v = {(True, True): "Coexistence", (True, False): "Strain1Wins", (False, True): "Strain2Wins",
                         (False, False): "Unstable"}[(s1, s2)]
                    ok = outs == [f"e:CompetitionOutcome.{v}"]
                except _Refused as e:
                    ok = outs == [f"E:{e.variant}"]
            elif name.startswith("competition_step"):
                a = [fbits(tok_f(x)) for x in ins]
                try:
                    _nonneg(a[0], a[1]); _pos(a[2], a[3], a[4], a[5]); _nonneg(a[6], a[7]); _pos(a[8])
                    if name.endswith("[hisab]"):
                        y = _rk4_points(4, a[2:8], 0.0, a[0:2], a[8], 1)[-1][1]
                    else:
                        n1, n2, r1, r2, k1, k2, a12, a21, dt = a
                        d1 = x_mul(x_mul(r1, n1), x_sub(1.0, x_div(x_add(n1, x_mul(a12, n2)), k1)))
                        d2 = x_mul(x_mul(r2, n2), x_sub(1.0, x_div(x_add(n2, x_mul(a21, n1)), k2)))
                        y = [x_add(n1, x_mul(d1, dt)), x_add(n2, x_mul(d2, dt))]
                    y = [fbits(max_rust(tobits(v), 0)) for v in y]
                    ok = len(outs) == 2 and same_f(outs[0], y[0]) and same_f(outs[1], y[1])
                except _Refused as e:
                    ok = outs == [f"E:{e.variant}"]
            elif name.startswith("n_strain_competition_step"):
                ok = _gr_n_strain(name.endswith("[hisab]"), ins, outs)
            elif name == "gillespie_birth_death":
                ok = _gr_gillespie(root, ins, outs)
            elif name == "multi_species_chemostat":
                n = int(ins[0][2:])
                mu = [fbits(tok_f(x)) for x in ins[1:1 + n]]
                m = int(ins[1 + n][2:])
                k = [fbits(tok_f(x)) for x in ins[2 + n:2 + n + m]]
                d = fbits(tok_f(ins[2 + n + m]))
                try:
                    idx, r = _gr_multi(mu, k, d)
                    ok = len(outs) == 2 and outs[0] == f"i:{idx}" and same_f(outs[1], r)
                except _Refused as e:
                    ok = outs == [f"E:{e.variant}"]
            else:
                args = [fbits(tok_f(x)) for x in ins]
                try:
                    r = _gr_eval(name, args)
                    if name == "chemostat_steady_state":
                        ok = len(outs) == 2 and same_f(outs[0], r[0]) and same_f(outs[1], r[1])
                    elif name == "r_star_competition_winner":
                        ok = outs == [f"i:{1 if r else 0}"]
                    else:
                        ok = len(outs) == 1 and same_f(outs[0], r)
                except _Refused as e:
                    ok = outs == [f"E:{e.variant}"]
        except (ArithmeticError, ValueError, IndexError, KeyError) as exc:
            ok = False
            print(f"  growth: {fn}({' '.join(ins)[:80]}): {exc}")
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED growth: {fn} {' '.join(ins)[:100]} -> {' '.join(outs)}")
    d = cyr_items(root / "src" / "growth_data.cyr")
    for struct, var in (("TwoStrainState", "_JVN_TWO_STRAIN_STATE_FIELDS"),
                        ("CompetitionParams", "_JVN_COMPETITION_PARAMS_FIELDS"),
                        ("GillespieEvent", "_JVN_GILLESPIE_EVENT_FIELDS")):
        names = bytes(int(b) for b in d.get(var, [])).split(b"\0")[:-1]
        if [n.decode() for n in names] != [f for f, _ in growth_structs(root)[struct]]:
            bad += 1
            print(f"  growth_data.cyr: {var}")
    for enum, prefix in (("GrowthPhase", "JVN_GROWTH_PHASE"), ("CompetitionOutcome", "JVN_COMPETITION_OUTCOME")):
        bad += check_enum_data(d, "growth_data.cyr", prefix, enums[enum])
    return bad


def check_enum_data(d, label, prefix, names):
    """A generated enum against the source's variants: JVN_<ENUM>_COUNT, each member's value, each serde name."""
    bad = 0
    if int(d.get(prefix + "_COUNT", -1)) != len(names):
        bad += 1
        print(f"  {label}: {prefix}_COUNT")
    for k, v in enumerate(names):
        snake = "".join(("_" + ch if ch.isupper() and j else ch.upper()) for j, ch in enumerate(v)).upper()
        if int(d.get(f"{prefix}_{snake}", -1)) != k or cstr_at(d, f"_{prefix}_VARIANT", k) != v:
            bad += 1
            print(f"  {label}: {prefix}_{snake}")
    return bad


# ── biofilm (M2 part 2): three expressions, each operation an exact rational rounded once ──

def _bf_eval(fn, a):
    if fn == "quorum_sensing":
        _nonneg(a[0]); _pos(a[1])
        return a[0] >= a[1]
    if fn == "diffusion_through_matrix":
        _nonneg(a[0]); _pos(a[1], a[2])
        return x_div(x_mul(a[2], a[0]), a[1])
    if fn == "attachment_rate":
        _fin(a[0]); _nonneg(a[1])
        se = fbits(clamp_rust(tobits(a[0]), 0, tobits(1.0)))
        return x_div(se, x_add(1.0, a[1]))
    raise KeyError(fn)


def check_biofilm(root, rows):
    stages = module_enums(root, "biofilm")["BiofilmStage"]
    bad = 0
    for fn, cls, ins, outs in rows:
        if fn == "enum BiofilmStage":
            ok = outs == ["s:" + stages[tok_i(ins[0])]]
        elif fn == "serde_json::to_string<BiofilmStage>":
            v = ins[0].split(".", 1)[1]
            ok = v in stages and outs == ["s:" + g.pct_bytes(check_json.text_str(v.encode()))]
        elif fn == "serde_json::from_slice<BiofilmStage>":
            ok = outs == _unit_read(check_json.unpct(ins[0][2:]), stages, "BiofilmStage")
        else:
            name = fn.split("::", 1)[1]
            try:
                r = _bf_eval(name, [fbits(tok_f(x)) for x in ins])
                ok = outs == [f"i:{1 if r else 0}"] if name == "quorum_sensing" else (len(outs) == 1 and
                                                                                       same_f(outs[0], r))
            except _Refused as e:
                ok = outs == [f"E:{e.variant}"]
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED biofilm: {fn} {' '.join(ins)[:100]} -> {' '.join(outs)}")
    d = cyr_items(root / "src" / "biofilm_data.cyr")
    return bad + check_enum_data(d, "biofilm_data.cyr", "JVN_BIOFILM_STAGE", stages)



def module_structs(root, module):
    """module_structs's reading, recorded as a spec fact (spec.py): `root` is the repository's."""
    return _module_structs(module)


@spec.fact("validate.module_structs")
def _module_structs(module):
    """{struct: [(field, type text)]} of <module>.rs's pub structs, by a line scan of the source (extracted at its third
    user, epidemiology, from growth's and metabolism's readers)."""
    root = spec.ROOT
    out, cur = {}, None
    src = (root / "rust-old" / "src" / f"{module}.rs").read_text(encoding="utf-8").split("#[cfg(test)]")[0]
    for l in src.split("\n"):
        s = l.strip()
        if s.startswith("pub struct ") and s.endswith("{"):
            cur = s[len("pub struct "):-1].strip()
            out[cur] = []
        elif cur is not None:
            if s == "}":
                cur = None
            elif s.startswith("pub ") and ":" in s:
                f, ty = s[4:].rstrip(",").split(":", 1)
                out[cur].append((f.strip(), ty.strip()))
    return out


def growth_structs(root):
    return module_structs(root, "growth")


_GR_JSON_STRUCTS = {f"serde_json::{op}<{s}>" for op in ("to_string", "from_slice")
                    for s in ("TwoStrainState", "CompetitionParams", "GillespieEvent")}


def _gr_json_row(root, fn, ins, outs, note, enums):
    ty = fn.split("<", 1)[1][:-1]
    if ty == "CompetitionOutcome":
        if fn.startswith("serde_json::to_string"):
            v = ins[0].split(".", 1)[1]
            return v in enums[ty] and outs == ["s:" + g.pct_bytes(check_json.text_str(v.encode()))]
        return outs == _unit_read(check_json.unpct(ins[0][2:]), enums[ty], ty)
    fields = [(f, "u64" if t_ == "u64" else "f64") for f, t_ in growth_structs(root)[ty]]
    if fn.startswith("serde_json::to_string"):
        parts = []
        for (f, k), tok in zip(fields, ins):
            val = check_json.text_f64(tok_f(tok)) if k == "f64" else str(int(tok[2:]) & M64)
            parts.append(check_json.text_str(f.encode()) + b":" + val.encode())
        return len(ins) == len(fields) and outs == ["s:" + g.pct_bytes(b"{" + b",".join(parts) + b"}")]
    doc = check_json.unpct(ins[0][2:])
    serde = check_json.read_struct(fields, doc, False)
    port = check_json.read_struct(fields, doc, True)
    m = check_json.MARK.search(note)
    if port == serde:
        return outs == serde and m is None
    return outs == serde and m is not None and m.group(1) == "ADR 007 reader limit" and m.group(2).split(" ") == port


def _gr_vec(ins, k):
    n = int(ins[k][2:])
    return [fbits(tok_f(x)) for x in ins[k + 1:k + 1 + n]], k + 1 + n


def _gr_n_strain(rk4, ins, outs):
    pops, k = _gr_vec(ins, 0)
    rates, k = _gr_vec(ins, k)
    caps, k = _gr_vec(ins, k)
    rows = int(ins[k][2:])
    k += 1
    alpha = []
    for _ in range(rows):
        row, k = _gr_vec(ins, k)
        alpha.append(row)
    dt = fbits(tok_f(ins[k]))
    n = len(pops)
    try:
        if len(rates) != n or len(caps) != n or len(alpha) != n or any(len(r) != n for r in alpha):
            raise _Refused("ComputationError")
        for i in range(n):
            _nonneg(pops[i]); _pos(rates[i], caps[i]); _nonneg(*alpha[i])
        _pos(dt)
        if rk4:
            y = _rk4_points(6, (rates, caps, alpha), 0.0, pops, dt, 1)[-1][1] if n else []
        else:
            y = []
            for i in range(n):
                acc = -0.0
                for j in range(n):
                    acc = x_add(acc, x_mul(alpha[i][j], pops[j]))
                d = x_mul(x_mul(rates[i], pops[i]), x_sub(1.0, x_div(acc, caps[i])))
                y.append(x_add(pops[i], x_mul(d, dt)))
        y = [fbits(max_rust(tobits(v), 0)) for v in y]
        return outs[0] == f"v:{n}" and len(outs) == 1 + n and all(same_f(o, v) for o, v in zip(outs[1:], y))
    except _Refused as e:
        return outs == [f"E:{e.variant}"]


def _gr_gillespie_events(n0, b, d, te, seed, mult):
    """growth::gillespie_birth_death's events [(t, n)], the rates and t_end already validated."""
    ev = [(0.0, n0)]
    t, n, rng = 0.0, n0, _Rng(seed, mult)
    while t < te and n > 0:
        nf = round_fraction(Fraction(n))
        total = x_mul(x_add(b, d), nf)
        if total <= 0.0:
            break
        u1, u2 = rng.uniform(), rng.uniform()
        u1c = fbits(max_rust(tobits(u1), 0x3CD203AF9EE75616))     # the double 1e-15
        t = x_add(t, x_div(x_neg(cr_ln(u1c)), total))
        if t > te:
            break
        n = min(n + 1, M64) if u2 < x_div(x_mul(b, nf), total) else max(n - 1, 0)
        ev.append((t, n))
    return ev


def _gr_gillespie(root, ins, outs):
    mult = lcg_multiplier()
    n0, b, d, te, seed = int(ins[0][2:]), fbits(tok_f(ins[1])), fbits(tok_f(ins[2])), fbits(tok_f(ins[3])), int(ins[4][2:])
    try:
        _nonneg(b, d); _pos(te)
    except _Refused as e:
        return outs == [f"E:{e.variant}"]
    ev = _gr_gillespie_events(n0, b, d, te, seed, mult)
    if outs[0] != f"v:{len(ev)}" or len(outs) != 1 + 2 * len(ev):
        return False
    return all(same_f(outs[1 + 2 * i], tm) and outs[2 + 2 * i] == f"i:{pop}" for i, (tm, pop) in enumerate(ev))


# ── taxonomy (M2 part 3): the predicates re-read from the source, token by token ──

def taxonomy_predicates(root):
    """taxonomy_predicates's reading, recorded as a spec fact (spec.py): `root` is the repository's."""
    return _taxonomy_predicates()


@spec.fact("validate.taxonomy_predicates")
def _taxonomy_predicates():
    """{(type, method): [(field or None, {variants})]}: each `-> bool` method's body split on `&&`, each term's
    subject (`self` or `self.<field>`) and the `::<Variant>` names in it — a token reading, apart from the emitter's."""
    root = spec.ROOT
    text = (root / "rust-old" / "src" / "taxonomy.rs").read_text(encoding="utf-8").split("#[cfg(test)]")[0]
    text = "\n".join(l.split("//")[0] for l in text.split("\n"))
    out, ty = {}, None
    pos = 0
    while True:
        i = text.find("fn ", pos)
        if i < 0:
            return out
        head = text[text.rfind("\nimpl ", 0, i) + 6:].split()[0]
        name = text[i + 3:text.index("(", i)]
        open_ = text.index("{", i)
        depth, k = 0, open_
        while True:
            depth += {"{": 1, "}": -1}.get(text[k], 0)
            if depth == 0:
                break
            k += 1
        sig, body = text[i:open_], text[open_ + 1:k]
        pos = k
        if "-> bool" not in sig:
            continue
        terms = []
        for term in body.split("&&"):
            field = term.split("self.", 1)[1].split(",")[0].strip() if "self." in term else None
            variants = {tok.split("::")[1] for tok in term.replace("|", " ").replace(")", " ").split() if "::" in tok}
            terms.append((field, variants))
        out[(head, name)] = terms


@spec.fact("validate.taxonomy_profile_fields")
def _profile_fields():
    """MicrobialProfile's [(field, type)], by a line scan of taxonomy.rs."""
    lines = (spec.RUST / "src" / "taxonomy.rs").read_text(encoding="utf-8").split("\n")
    k = lines.index("pub struct MicrobialProfile {")
    fields = []
    for l in lines[k + 1:]:
        if l.startswith("}"):
            break
        s = l.strip()
        if s.startswith("pub "):
            f, ty = s[4:].rstrip(",").split(": ")
            fields.append((f, ty))
    return fields


def check_taxonomy(root, rows):
    enums = module_enums(root, "taxonomy")
    preds = taxonomy_predicates(root)
    structs = {}
    fields = _profile_fields()
    kinds = [(f, ("enum", ty, enums[ty])) for f, ty in fields]
    notes = {}
    for line in (root / "tests" / "golden" / "taxonomy.tsv").read_text(encoding="utf-8").split("\n"):
        c = line.split("\t")
        if len(c) == 5 and c[0] == "serde_json::from_slice<MicrobialProfile>":
            notes[tuple(c[2].split(" "))] = c[4]
    bad = 0
    for fn, cls, ins, outs in rows:
        if fn.startswith("enum "):
            ok = outs == ["s:" + enums[fn[5:]][tok_i(ins[0])]]
        elif fn.startswith("serde_json::to_string<"):
            ty = fn[len("serde_json::to_string<"):-1]
            vals = [x.split(".", 1)[1] for x in ins]
            if ty == "MicrobialProfile":
                doc = b"{" + b",".join(check_json.text_str(f.encode()) + b":" + check_json.text_str(v.encode())
                                       for (f, _), v in zip(fields, vals)) + b"}"
            else:
                doc = check_json.text_str(vals[0].encode())
            ok = outs == ["s:" + g.pct_bytes(doc)]
        elif fn.startswith("serde_json::from_slice<"):
            ty = fn[len("serde_json::from_slice<"):-1]
            doc = check_json.unpct(ins[0][2:])
            if ty == "MicrobialProfile":
                serde = check_json.read_struct(kinds, doc, False)
                port = check_json.read_struct(kinds, doc, True)
                m = check_json.MARK.search(notes.get(tuple(ins), ""))
                ok = outs == serde and ((m is None) if port == serde else
                                        (m is not None and m.group(1) == "ADR 007 reader limit"
                                         and m.group(2).split(" ") == port))
            else:
                ok = outs == _unit_read(doc, enums[ty], ty)
        else:
            ty, meth = fn.split("::")
            terms = preds[(ty, meth)]
            vals = {x[2:].split(".", 1)[0]: x.split(".", 1)[1] for x in ins}
            if ty == "MicrobialProfile":
                prof = {f: vals[t_] for f, t_ in fields}
                want = all(prof[f] in vs for f, vs in terms)
            else:
                want = all(vals[ty] in vs for _, vs in terms)
            ok = outs == [f"i:{1 if want else 0}"]
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED taxonomy: {fn} {' '.join(ins)[:100]} -> {' '.join(outs)}")
    d = cyr_items(root / "src" / "taxonomy_data.cyr")
    for enum, prefix in (("Domain", "JVN_DOMAIN"), ("GramStain", "JVN_GRAM_STAIN"), ("CellShape", "JVN_CELL_SHAPE"),
                         ("OxygenRequirement", "JVN_OXYGEN_REQUIREMENT")):
        bad += check_enum_data(d, "taxonomy_data.cyr", prefix, enums[enum])
    names = bytes(int(b) for b in d.get("_JVN_MICROBIAL_PROFILE_FIELDS", [])).split(b"\0")[:-1]
    if [n.decode() for n in names] != [f for f, _ in fields]:
        bad += 1
        print("  taxonomy_data.cyr: _JVN_MICROBIAL_PROFILE_FIELDS")
    return bad


# ── lp (M3 part 1): lp.rs transcribed a second time, and every row against exact rationals ──
#
# A second reading of lp.rs, written apart from model_lp.py (row lists for the tableau, its own loops), in binary64 (only
# + − × ÷ and comparisons are on the path). Then each row's outcome against exact_lp.py (ADR 006): the status equal or
# one of lp.rs's own tolerance cases, the objective within 1e-11 relative, every residual within 1e-10.

class _LpFail(Exception):
    def __init__(self, variant):
        super().__init__(variant)
        self.variant = variant


def _lp_finite(x):
    return not (math.isnan(x) or math.isinf(x))


def _lp_max(a, b):
    return fbits(max_rust(tobits(a), tobits(b)))


def _lp2_solve(rows_a, d, cost, m, n):
    """lp.rs's solve_standard on m rows of n coefficients (lists); ("Optimal", x) | ("Infeasible",) | ("Unbounded",)."""
    eps = 1e-9
    for r in range(m):
        if d[r] < 0.0:
            d[r] = -d[r]
            rows_a[r] = [-v for v in rows_a[r]]
    basis = [None] * m
    for k in range(n):
        unit, is_unit = None, True
        for r in range(m):
            v = rows_a[r][k]
            if v == 0.0:
                continue
            if v == 1.0 and unit is None:
                unit = r
            else:
                is_unit = False
                break
        if is_unit and unit is not None and basis[unit] is None:
            basis[unit] = k
    arts = [r for r in range(m) if basis[r] is None]
    na = len(arts)
    w = n + na + 1
    tab = []
    for r in range(m):
        row = list(rows_a[r]) + [0.0] * na + [d[r]]
        tab.append(row)
    bas = [b if b is not None else 0 for b in basis]
    for idx, r in enumerate(arts):
        tab[r][n + idx] = 1.0
        bas[r] = n + idx

    def pivot(z, r, k):
        inv = 1.0 / tab[r][k]
        tab[r] = [v * inv for v in tab[r]]
        tab[r][k] = 1.0
        pr = tab[r]
        for rr in range(m):
            if rr == r:
                continue
            f = tab[rr][k]
            if f != 0.0:
                tab[rr] = [x - f * y for x, y in zip(tab[rr], pr)]
                tab[rr][k] = 0.0
                if tab[rr][w - 1] < 0.0 and tab[rr][w - 1] > -eps:
                    tab[rr][w - 1] = 0.0
        f = z[k]
        if f != 0.0:
            for j in range(w):
                z[j] = z[j] - f * pr[j]
            z[k] = 0.0
        bas[r] = k

    def run(z, allowed):
        limit = 50 * max(m + w, 20)
        degen = 0
        for _ in range(limit):
            bland = degen >= 50
            enter, best = None, -eps
            for k in range(allowed):
                if z[k] < best:
                    enter = k
                    if bland:
                        break
                    best = z[k]
            if enter is None:
                return "Optimal"
            lv = None
            for r in range(m):
                coef = tab[r][enter]
                if coef > eps:
                    ratio = tab[r][w - 1] / coef
                    keep = lv is not None and (ratio > lv[1] + eps or
                                               (abs(ratio - lv[1]) <= eps and bas[r] >= bas[lv[0]]))
                    if not keep:
                        lv = (r, ratio)
            if lv is None:
                return "Unbounded"
            degen = degen + 1 if lv[1] <= eps else 0
            pivot(z, lv[0], enter)
        raise _LpFail("SimulationFailed")

    z = [0.0] * w
    for r in arts:
        for k in range(w):
            z[k] = z[k] - tab[r][k]
    for k in range(n, n + na):
        z[k] = 0.0
    if na > 0:
        if run(z, n + na) == "Unbounded":
            raise _LpFail("SimulationFailed")
        acc = 0.0
        for v in d:
            acc = _lp_max(acc, abs(v))
        if -z[w - 1] > 1e-7 * (1.0 + acc):
            return ("Infeasible",)
        for r in range(m):
            if bas[r] >= n:
                for k in range(n):
                    if abs(tab[r][k]) > eps:
                        pivot(z, r, k)
                        break
    z = list(cost) + [0.0] * (w - n)
    for r in range(m):
        cb = cost[bas[r]] if bas[r] < n else 0.0
        if cb != 0.0:
            for k in range(w):
                z[k] = z[k] - cb * tab[r][k]
    for k in range(n, n + na):
        z[k] = 0.0
    if run(z, n) == "Unbounded":
        return ("Unbounded",)
    x = [0.0] * n
    for r in range(m):
        if bas[r] < n:
            x[bas[r]] = _lp_max(tab[r][w - 1], 0.0)
    return ("Optimal", x)


def _lp2_maximize(rows, rhs, lo, hi, c, ex):
    n = len(lo)
    if len(hi) != n or len(rhs) != len(rows) or any(len(r) != n for r in rows):
        raise _LpFail("ComputationError")
    for a, b in zip(lo, hi):
        if math.isnan(a) or math.isnan(b) or a == math.inf or b == -math.inf or a > b:
            raise _LpFail("ComputationError")
    if not all(_lp_finite(v) for r in rows for v in r) or not all(_lp_finite(v) for v in rhs):
        raise _LpFail("ComputationError")
    if len(c) != n or not all(_lp_finite(v) for v in c):
        raise _LpFail("ComputationError")
    if ex is not None and (len(ex[0]) != n or not all(_lp_finite(v) for v in ex[0]) or not _lp_finite(ex[1])):
        raise _LpFail("ComputationError")
    off, col, sgn, neg, ubr = [], [], [], [], []
    nx = 0
    for a, b in zip(lo, hi):
        if _lp_finite(a):
            if _lp_finite(b):
                ubr.append((nx, b - a))
            off.append(a); col.append(nx); sgn.append(1.0); neg.append(None)
        elif _lp_finite(b):
            off.append(b); col.append(nx); sgn.append(-1.0); neg.append(None)
        else:
            off.append(0.0); col.append(nx); sgn.append(1.0); neg.append(nx + 1)
            nx += 1
        nx += 1
    ne = 1 if ex is not None else 0
    ncols = nx + len(ubr) + ne
    nrows = len(rows) + len(ubr) + ne
    A = [[0.0] * ncols for _ in range(nrows)]
    d = [0.0] * nrows

    def form(r, coeffs):
        k0 = 0.0
        for j, cf in enumerate(coeffs):
            if cf == 0.0:
                continue
            k0 = k0 + cf * off[j]
            A[r][col[j]] = A[r][col[j]] + cf * sgn[j]
            if neg[j] is not None:
                A[r][neg[j]] = A[r][neg[j]] - cf
        return k0

    for i, row in enumerate(rows):
        d[i] = rhs[i] - form(i, row)
    for k, (cl, wd) in enumerate(ubr):
        r = len(rows) + k
        A[r][cl] = 1.0
        A[r][nx + k] = 1.0
        d[r] = wd
    if ex is not None:
        r = nrows - 1
        k0 = form(r, ex[0])
        A[r][ncols - 1] = -1.0
        d[r] = ex[1] - k0
    cost = [0.0] * ncols
    for j, cj in enumerate(c):
        cost[col[j]] = cost[col[j]] - cj * sgn[j]
        if neg[j] is not None:
            cost[neg[j]] = cost[neg[j]] + cj
    res = _lp2_solve(A, d, cost, nrows, ncols)
    if res[0] != "Optimal":
        return res
    x = res[1]
    v = []
    for j in range(n):
        val = off[j] + sgn[j] * x[col[j]]
        if neg[j] is not None:
            val = val - x[neg[j]]
        v.append(fbits(clamp_rust(tobits(val), tobits(lo[j]), tobits(hi[j]))))
    return ("Optimal", v)


def _lp_parse(ins):
    k = 0

    def vec():
        nonlocal k
        n = int(ins[k][2:])
        out = [fbits(tok_f(x)) for x in ins[k + 1:k + 1 + n]]
        k += 1 + n
        return out
    m = int(ins[0][2:])
    k = 1
    rows = [vec() for _ in range(m)]
    rhs, lo, hi, c = vec(), vec(), vec(), vec()
    if ins[k] == "n:":
        ex = None
    else:
        g_ = vec()
        ex = (g_, fbits(tok_f(ins[k])))
    return rows, rhs, lo, hi, c, ex


def check_lp(rows_):
    import exact_lp
    import lp_grids
    bad = 0
    worst_obj, worst_res, tol_cases = Fraction(0), Fraction(0), 0
    for fn, cls, ins, outs in rows_:
        rows, rhs, lo, hi, c, ex = _lp_parse(ins)
        try:
            res = _lp2_maximize(rows, rhs, lo, hi, c, ex)
            if res[0] == "Optimal":
                ok = outs[:2] == ["e:LpOutcome.Optimal", f"v:{len(res[1])}"] and len(outs) == 2 + len(res[1]) and all(
                    same_f(o, v) for o, v in zip(outs[2:], res[1]))
            else:
                ok = outs == [f"e:LpOutcome.{res[0]}"]
        except _LpFail as e:
            res = ("Err", e.variant)
            ok = outs == [f"E:{e.variant}"]
        if ok and res[0] != "Err":
            ex_res = exact_lp.exact_maximize(rows, rhs, lo, hi, c, ex)
            if res[0] == "Optimal" and ex_res[0] == "Optimal":
                worst_obj = max(worst_obj, lp_grids.exact_obj_err(c, res[1], ex_res[1]))
                worst_res = max(worst_res, lp_grids.residual(rows, rhs, res[1], ex))
            elif res[0] != ex_res[0]:
                if lp_grids.tolerance_case(rows, rhs, ex, res, ex_res):
                    tol_cases += 1
                else:
                    ok = False
                    print(f"  lp: status {res[0]}, exactly {ex_res[0]}, outside lp.rs's tolerances")
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED lp: {' '.join(ins)[:100]} -> {' '.join(outs)[:80]}")
    if worst_obj > Fraction(1, 10 ** 11) or worst_res > Fraction(1, 10 ** 10):
        bad += 1
        print(f"  lp: past ADR 006's FBA bounds: objective {float(worst_obj):.2e}, residual {float(worst_res):.2e}")
    print(f"  lp: against exact rationals: worst objective error {float(worst_obj):.2e} (relative; bound 1e-11), "
          f"worst residual {float(worst_res):.2e} (bound 1e-10); {tol_cases} status differences within lp.rs's "
          "own tolerances")
    return bad

def _unit_read(doc, names, enum):
    """serde's unit-variant rule on check_json's parser: the name as a string, or {"Name":null} with one key."""
    try:
        v = check_json.Parser(doc).document()
        if isinstance(v, check_json.Obj):
            if len(v.members) != 1 or v.members[0][1] is not None:
                return ["E:Deserialize"]
            v = v.members[0][0]
        if not isinstance(v, check_json.Str) or not v.valid or v.raw.decode("utf-8") not in names:
            return ["E:Deserialize"]
        return [f"e:{enum}.{v.raw.decode('utf-8')}"]
    except check_json.Bad:
        return ["E:Deserialize"]


# ── metabolism (M3 part 2a): the kinetics, the ATP yields, the network and its JSON, a second time ──
#
# Written from metabolism.rs's text again, sharing nothing with m_metabolism.py: the kinetics' + − × ÷ are exact
# rationals rounded once (x_add …), powf is the decimal model's cr_pow; the validators are error.rs's, as bit tests;
# the struct fields, the `const fn` literals and the enums are this file's own line scans of the source;
# from_reactions finds the metabolites by a list scan and folds each cell over its reaction's entries in order; `dot`
# folds from −0.0 with x_mul / x_add; the JSON is check_json.py's, by the fields' Rust type text.

def metabolism_source(root):
    return (root / "rust-old" / "src" / "metabolism.rs").read_text(encoding="utf-8").split("#[cfg(test)]")[0]


def metabolism_structs(root):
    return module_structs(root, "metabolism")


def metabolism_const_fns(root):
    """metabolism_const_fns's reading, recorded as a spec fact (spec.py): `root` is the repository's."""
    return _metabolism_const_fns()


@spec.fact("validate.metabolism_const_fns")
def _metabolism_const_fns():
    """{fn: value} of every `const fn … -> u32` whose body is one literal line (comments skipped), by a line scan."""
    root = spec.ROOT
    out, cur = {}, None
    for l in metabolism_source(root).split("\n"):
        s = l.strip()
        if "const fn " in s and s.endswith("-> u32 {"):
            cur = s.split("const fn ", 1)[1].split("(", 1)[0]
        elif cur is not None and s and not s.startswith("//"):
            if s == "}":
                cur = None
            else:
                out[cur] = int(s)
    return out


def _mb_hill_fraction(s, k, n):
    if s <= 0.0:
        return 0.0
    return x_div(1.0, x_add(1.0, cr_pow(x_div(k, s), n)))


def _mb_eval(fn, a):
    """metabolism::<fn> on args a (floats): its value (a pair for the Lineweaver–Burk two), or raises _Refused."""
    if fn == "michaelis_menten":
        _nonneg(a[0]); _pos(a[1], a[2])
        return x_div(x_mul(a[1], a[0]), x_add(a[2], a[0]))
    if fn == "lineweaver_burk":
        _pos(a[0], a[1])
        return x_div(1.0, a[1]), x_div(1.0, a[0])
    if fn == "lineweaver_burk_line":
        _pos(a[0], a[1])
        return x_div(a[1], a[0]), x_div(1.0, a[0])
    if fn.endswith("_inhibition"):
        s, vmax, km, inh, ki = a
        _nonneg(s); _pos(vmax, km); _nonneg(inh); _pos(ki)
        f = x_add(1.0, x_div(inh, ki))
        num = x_mul(vmax, s)
        if fn == "competitive_inhibition":
            return x_div(num, x_add(x_mul(km, f), s))
        if fn == "uncompetitive_inhibition":
            return x_div(num, x_add(km, x_mul(s, f)))
        return x_div(num, x_mul(x_add(km, s), f))
    if fn in ("hill_equation", "emax_model"):
        _nonneg(a[0]); _pos(a[1], a[2], a[3])
        return x_mul(a[1], _mb_hill_fraction(a[0], a[2], a[3]))
    raise KeyError(fn)


def _mb_take(ty, structs, toks, i):
    """A value of Rust type `ty` from golden tokens toks[i:], and the index after it: an f64 as its bits, a String as
    its bytes, a bool as 0/1, a Vec or tuple as a list, a struct as the list of its fields' values."""
    ty = ty.strip()
    tok = toks[i]
    if ty == "f64":
        return tok_f(tok), i + 1
    if ty == "bool":
        return tok_i(tok), i + 1
    if ty == "String":
        if not tok.startswith("s:"):
            raise ValueError(tok)
        return check_json.unpct(tok[2:]), i + 1
    if ty.startswith("Vec<"):
        if not tok.startswith("v:"):
            raise ValueError(tok)
        out, i = [], i + 1
        for _ in range(int(tok[2:])):
            x, i = _mb_take(ty[4:-1], structs, toks, i)
            out.append(x)
        return out, i
    parts = check_json.split_top(ty[1:-1]) if ty.startswith("(") else [f for _, f in structs[ty]]
    out = []
    for part in parts:
        x, i = _mb_take(part, structs, toks, i)
        out.append(x)
    return out, i


def _mb_from_reactions(rxns):
    """(metabolites, s_matrix as bits) — the metabolites in first-seen order by a list scan; each cell the fold of its
    reaction's entries for that metabolite, in entry order, from +0.0."""
    mets = []
    for _, st, _ in rxns:
        for name, _ in st:
            if name not in mets:
                mets.append(name)
    s = []
    for m in mets:
        row = []
        for _, st, _ in rxns:
            acc = 0.0
            for name, cb in st:
                if name == m:
                    acc = x_add(acc, fbits(cb))
            row.append(tobits(acc))
        s.append(row)
    return mets, s


def _mb_dot(row, fl):
    acc = -0.0
    for a, b in zip(row, fl):
        acc = x_add(acc, x_mul(fbits(a), fbits(b)))
    return acc


def _mb_checked(net, fl):
    mets, rxns, s = net
    if len(fl) != len(rxns) or len(s) != len(mets) or any(len(r) != len(rxns) for r in s):
        raise _Refused("ComputationError")


def _mb_network_row(fn, net, rest, outs):
    """A net_production / is_steady_state / net_atp row: its expected outputs against outs."""
    fl = rest[0]
    try:
        if fn.endswith("net_production"):
            _mb_checked(net, fl)
            vals = [_mb_dot(r, fl) for r in net[2]]
            return outs[0] == f"v:{len(vals)}" and len(outs) == len(vals) + 1 and all(
                same_f(o, v) for o, v in zip(outs[1:], vals))
        if fn.endswith("is_steady_state"):
            tol = fbits(rest[1])
            _nonneg(tol)
            _mb_checked(net, fl)
            return outs == [f"i:{1 if all(abs(_mb_dot(r, fl)) < tol for r in net[2]) else 0}"]
        _mb_checked(net, fl)
        hit = [k for k, m in enumerate(net[0]) if m == rest[1]]
        return len(outs) == 1 and same_f(outs[0], _mb_dot(net[2][hit[0]], fl) if hit else 0.0)
    except _Refused as e:
        return outs == [f"E:{e.variant}"]


# ── FBA and FVA (M3 part 2b): a second wrapper on this file's own transcription of lp.rs (_lp2_maximize), then each
# answer against exact rationals (exact_lp.py; ADR 006): an FBA optimum's objective and residuals, an infeasible or
# unbounded verdict's exact status, and every FVA endpoint as the exact optimum of its LP under the threshold the
# algorithm computed (a binary64 value, taken exactly) — ±inf exactly where that LP is unbounded.

def _mb_lp(s, n_met, c, lb, ub, ex=None):
    try:
        return _lp2_maximize(s, [0.0] * n_met, lb, ub, c, ex)
    except _LpFail as e:
        raise _Refused(e.variant)


def _mb_fba(net, c, lb, ub):
    """(fluxes, objective_value, feasible, the LP's raw outcome) as floats, or raises _Refused."""
    mets, rxns, sb = net
    n = len(rxns)
    if len(c) != n or len(lb) != n or len(ub) != n:
        raise _Refused("ComputationError")
    if len(sb) != len(mets) or any(len(r) != n for r in sb):
        raise _Refused("ComputationError")
    s = [[fbits(x) for x in r] for r in sb]
    res = _mb_lp(s, len(mets), c, lb, ub)
    if res[0] == "Optimal":
        v = res[1]
    elif res[0] == "Infeasible":
        v = [fbits(clamp_rust(0, tobits(lo), tobits(hi))) for lo, hi in zip(lb, ub)]
    else:
        raise _Refused("SimulationFailed")
    return v, _mb_dot([tobits(x) for x in v], [tobits(x) for x in c]), res[0] == "Optimal", res


def _mb_fva(net, c, lb, ub, frac):
    """([(min, max)], threshold, [(max outcome, min outcome)]) as floats, or raises _Refused."""
    _fin(frac)
    if not (frac >= 0.0 and frac <= 1.0):
        raise _Refused("ComputationError")
    v, z, feasible, _ = _mb_fba(net, c, lb, ub)
    if not feasible:
        raise _Refused("SimulationFailed")
    az = fbits(tobits(z) & ~SIGN & M64)
    threshold = x_sub(x_sub(z, x_mul(x_sub(1.0, frac), az)), x_mul(1e-9, x_add(1.0, az)))
    s = [[fbits(x) for x in r] for r in net[2]]
    n = len(net[1])
    out, raw = [], []
    for j in range(n):
        hi_res = _mb_lp(s, len(net[0]), [1.0 if k == j else 0.0 for k in range(n)], lb, ub, (c, threshold))
        lo_res = _mb_lp(s, len(net[0]), [-1.0 if k == j else 0.0 for k in range(n)], lb, ub, (c, threshold))
        hi = hi_res[1][j] if hi_res[0] == "Optimal" else (math.inf if hi_res[0] == "Unbounded" else v[j])
        lo = lo_res[1][j] if lo_res[0] == "Optimal" else (-math.inf if lo_res[0] == "Unbounded" else v[j])
        out.append((fbits(min_rust(tobits(lo), tobits(hi))), fbits(max_rust(tobits(hi), tobits(lo)))))
        raw.append((hi_res, lo_res))
    return out, threshold, raw


class _FluxExact:
    """The exact-rational side of the FBA and FVA rows, with the worst errors seen (ADR 006)."""

    def __init__(self):
        import exact_lp
        import lp_grids
        self.exact, self.grids = exact_lp, lp_grids
        self.obj, self.res, self.end, self.tol, self.lps, self.bad = (Fraction(0),) * 3 + (0, 0, 0)

    def status(self, s, c, lb, ub, ex, f):
        """The exact LP's outcome, with float outcome f's status agreeing or inside lp.rs's tolerances."""
        e = self.exact.exact_maximize(s, [0.0] * len(s), lb, ub, c, ex)
        self.lps += 1
        if e[0] != f[0]:
            if self.grids.tolerance_case(s, [0.0] * len(s), ex, f, e):
                self.tol += 1
            else:
                self.bad += 1
                print(f"  metabolism: an LP's status {f[0]}, exactly {e[0]}, outside lp.rs's tolerances")
        return e

    def fba(self, s, c, lb, ub, raw, v):
        e = self.status(s, c, lb, ub, None, raw)
        if raw[0] == "Optimal" and e[0] == "Optimal":
            self.obj = max(self.obj, self.grids.exact_obj_err(c, v, e[1]))
            self.res = max(self.res, self.grids.residual(s, [0.0] * len(s), v, None))

    def endpoint(self, got, e, sign):
        """FVA endpoint `got` against exact outcome e of maximising sign·v_j."""
        if e[0] == "Unbounded":
            if got != sign * math.inf:
                self.bad += 1
                print(f"  metabolism: an FVA endpoint {got}, exactly unbounded")
            return
        if e[0] != "Optimal":
            return
        want = sign * e[1]
        if math.isinf(got):
            self.bad += 1
            print(f"  metabolism: an FVA endpoint {got}, exactly {float(want)}")
            return
        self.end = max(self.end, abs(Fraction(got) - want) / max(Fraction(1), abs(want)))

    def fva(self, s, c, lb, ub, threshold, raw, ranges):
        n = len(lb)
        for j, ((hi_res, lo_res), (lo, hi)) in enumerate(zip(raw, ranges)):
            unit = [1.0 if k == j else 0.0 for k in range(n)]
            neg = [-1.0 if k == j else 0.0 for k in range(n)]
            e_hi = self.status(s, unit, lb, ub, (c, threshold), hi_res)
            e_lo = self.status(s, neg, lb, ub, (c, threshold), lo_res)
            self.endpoint(hi, e_hi, 1)
            self.endpoint(lo, e_lo, -1)

    def report(self):
        over = self.obj > Fraction(1, 10 ** 11) or self.res > Fraction(1, 10 ** 10) or self.end > Fraction(1, 10 ** 11)
        if over:
            print("  metabolism: past ADR 006's FBA/FVA bounds")
        print(f"  metabolism: FBA and FVA against exact rationals ({self.lps} exact LPs): worst objective error "
              f"{float(self.obj):.2e} (relative; bound 1e-11), worst residual {float(self.res):.2e} (bound 1e-10), "
              f"worst FVA endpoint error {float(self.end):.2e} (relative; bound 1e-11); {self.tol} status differences "
              "within lp.rs's own tolerances")
        return self.bad + (1 if over else 0)


def _mb_flux_row(fn, structs, ins, outs, fx):
    net, i = _mb_take("MetabolicNetwork", structs, ins, 0)
    vecs = []
    for _ in range(3):
        vb, i = _mb_take("Vec<f64>", structs, ins, i)
        vecs.append([fbits(b) for b in vb])
    c, lb, ub = vecs
    s = [[fbits(x) for x in r] for r in net[2]]
    try:
        if fn.endswith("flux_balance_analysis"):
            if i != len(ins):
                return False
            v, z, feasible, raw = _mb_fba(net, c, lb, ub)
            ok = outs[0] == f"v:{len(v)}" and len(outs) == len(v) + 3 and all(
                same_f(o, x) for o, x in zip(outs[1:], v + [z])) and outs[-1] == f"i:{1 if feasible else 0}"
            if ok:
                fx.fba(s, c, lb, ub, raw, v)
            return ok
        frac = fbits(tok_f(ins[i]))
        if i + 1 != len(ins):
            return False
        ranges, threshold, raw = _mb_fva(net, c, lb, ub, frac)
        flat = [x for pair in ranges for x in pair]
        ok = outs[0] == f"v:{len(ranges)}" and len(outs) == len(flat) + 1 and all(
            same_f(o, x) for o, x in zip(outs[1:], flat))
        if ok:
            fx.fva(s, c, lb, ub, threshold, raw, ranges)
        return ok
    except _Refused as e:
        if outs == [f"E:{e.variant}"]:
            if e.variant == "SimulationFailed" and fn.endswith("flux_balance_analysis"):
                fx.status(s, c, lb, ub, None, ("Unbounded",))
            return True
        return False


# ── genetics (M4): genetics.rs's behaviour a second time ──
#
# On genetics_spec's line scan of the source (not rustsrc.py's readers): the codon table, the one-letter arms, the
# one-letter codes, the weights and codon_degeneracy; every + − × ÷ an exact rational rounded once, a u64 as f64 by
# u64_as_f64's hand rounding; sequences as byte loops written again; a character's scalar value by its UTF-8 lead
# byte and check_json.utf8_valid.

def _gn_upper(b):
    return b - 32 if 97 <= b <= 122 else b


def _gn_codon(t, codon):
    """decode_codon on 3 bytes: the variant, or raises _Refused."""
    key = bytes(_gn_upper(b) for b in codon)
    if len(key) != 3 or any(b not in b"TCAG" for b in key):
        raise _Refused("ComputationError")
    return t["decode_codon"][key.decode()].removeprefix("Ok(AminoAcid::").rstrip(")")


def _gn_scalar(b, i):
    """The scalar value of the character starting at byte i (U+FFFD where the bytes there are no UTF-8)."""
    lead = b[i]
    n = 1 if lead < 0x80 else 2 if lead >> 5 == 6 else 3 if lead >> 4 == 14 else 4 if lead >> 3 == 30 else 0
    piece = b[i:i + n]
    if n == 0 or len(piece) != n or not check_json.utf8_valid(piece):
        return 0xFFFD
    if n == 1:
        return lead
    v = lead & (0x7F >> n)
    for c in piece[1:]:
        v = (v << 6) | (c & 0x3F)
    return v


def _gn_eval(fn, ins, t):
    """genetics::<fn> on its input tokens: the expected output tokens, or raises _Refused."""
    if fn == "mutation_rate":
        mu, b, gens = (tok_i(x) for x in ins)
        if b == 0 or gens == 0:
            raise _Refused("ComputationError")
        return ["f", x_div(u64_as_f64(mu), x_mul(u64_as_f64(b), u64_as_f64(gens)))]
    if fn == "hardy_weinberg":
        p = fbits(tok_f(ins[0]))
        _fin(p)
        if p < 0.0 or p > 1.0:
            raise _Refused("ComputationError")
        q = x_sub(1.0, p)
        return ["f", x_mul(p, p), x_mul(x_mul(2.0, p), q), x_mul(q, q)]
    if fn == "selection_coefficient":
        fm, fw = (fbits(tok_f(x)) for x in ins)
        _fin(fm)
        _pos(fw)
        return ["f", x_div(x_sub(fm, fw), fw)]
    b = check_json.unpct(ins[0][2:]) if ins and ins[0].startswith("s:") else b""
    if fn == "gc_content":
        if not b:
            raise _Refused("ComputationError")
        gc = 0
        for c in b:
            if _gn_upper(c) in b"GC":
                gc += 1
            elif _gn_upper(c) not in b"AT":
                raise _Refused("ComputationError")
        return ["f", x_div(u64_as_f64(gc), u64_as_f64(len(b)))]
    if fn == "invalid_dna_char":
        for i, c in enumerate(b):
            if _gn_upper(c) not in b"ACGT":
                return [f"i:{_gn_scalar(b, i)}"]
        return ["i:-1"]
    if fn == "reverse_complement":
        pairs = {65: 84, 84: 65, 71: 67, 67: 71}
        out = bytearray()
        for k in range(len(b) - 1, -1, -1):
            u = _gn_upper(b[k])
            if u not in pairs:
                raise _Refused("ComputationError")
            out.append(pairs[u])
        return ["s:" + g.pct_bytes(bytes(out))]
    if fn in ("translate_codon_to_aa", "translate_codon"):
        if len(b) != 3:
            raise _Refused("ComputationError")
        v = _gn_codon(t, b)
        return [f"e:AminoAcid.{v}"] if fn == "translate_codon_to_aa" else ["s:" + g.pct_bytes(
            t["one_letter"][v].strip("'").encode())]
    if fn == "translate_orf":
        out = ""
        k = 0
        while k + 3 <= len(b):
            v = _gn_codon(t, b[k:k + 3])
            if v == "Stop":
                break
            out += t["one_letter"][v].strip("'")
            k += 3
        return ["s:" + g.pct_bytes(out.encode())]
    if fn == "protein_molecular_weight":
        if not b:
            raise _Refused("ComputationError")
        total, count = 0.0, 0
        arms = t["from_one_letter"]
        for c in b:
            if c == 42:
                continue
            hit = arms.get(chr(_gn_upper(c))) if c < 128 else None
            if hit is None:
                raise _Refused("ComputationError")
            total = x_add(total, float(t["molecular_weight"][hit.removeprefix("Ok(Self::").rstrip(")")]))
            count += 1
        if count == 0:
            raise _Refused("ComputationError")
        if count > 1:
            total = x_sub(total, x_mul(u64_as_f64(count - 1), 18.015))
        return ["f", total]
    if fn == "codon_degeneracy":
        v = ins[0].split(".", 1)[1]
        return [f"i:{t['codon_degeneracy']['AminoAcid::' + v]}"]
    raise KeyError(fn)


def check_genetics(root, rows):
    enums, t = genetics_spec(root)
    bad = 0
    for fn, cls, ins, outs in rows:
        if fn.startswith("serde_json::to_string<"):
            ty = fn[len("serde_json::to_string<"):-1]
            v = ins[0].split(".", 1)[1]
            ok = v in enums[ty] and outs == ["s:" + g.pct_bytes(check_json.text_str(v.encode()))]
        elif fn.startswith("serde_json::from_slice<"):
            ty = fn[len("serde_json::from_slice<"):-1]
            ok = outs == _unit_read(check_json.unpct(ins[0][2:]), enums[ty], ty)
        else:
            try:
                want = _gn_eval(fn.split("::", 1)[1], ins, t)
                if want[0] == "f":
                    ok = len(outs) == len(want) - 1 and all(same_f(o, x) for o, x in zip(outs, want[1:]))
                else:
                    ok = outs == want
            except _Refused as e:
                ok = outs == [f"E:{e.variant}"]
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED genetics: {fn} {' '.join(ins)[:100]} -> {' '.join(outs)[:80]}")
    return bad


# ── epidemiology (M5 part 1): epidemiology.rs a second time, and the integrators' observed order ──
#
# The closed forms and the Euler steps written again with exact rationals (x_add …) and the bit-level max; the RK4
# twins on this file's own RK4 (_rk4_points, _deriv); the trajectories as their loops (Euler re-validating each step).
# Then the convergence families: one SIR and one SEIR problem at steps 8 … 128 over the same span, each final state
# against a reference solution — classical RK4 in the decimal module at 50 digits with a step 2^-12 of the span (and
# 2^-13, whose difference bounds the reference's own error) — giving the observed order of each integrator, which must
# be 1 (Euler) and 4 (RK4) within ADR 006's bounds.

def _ep_max0(x):
    return fbits(max_rust(tobits(x), 0))


def _ep_closed(fn, a):
    if fn == "r_naught":
        _pos(a[0], a[1])
        return x_div(a[0], a[1])
    if fn == "herd_immunity_threshold":
        _pos(a[0])
        return x_sub(1.0, x_div(1.0, a[0]))
    if fn == "effective_r":
        _pos(a[0])
        if not (a[1] >= 0.0 and a[1] <= 1.0):
            raise _Refused("ComputationError")
        return x_mul(a[0], x_sub(1.0, a[1]))
    if fn == "critical_vaccination_coverage":
        _pos(a[0])
        return _ep_max0(x_sub(1.0, x_div(1.0, a[0])))
    raise KeyError(fn)


def _ep_sir(a, rk4):
    s, i, r, b, g_, dt = a
    _nonneg(s, i, r)
    _pos(b, g_, dt)
    if rk4:
        return [_ep_max0(x) for x in _rk4_points(1, (b, g_), 0.0, [s, i, r], dt, 1)[-1][1]]
    bsi = x_mul(x_mul(b, s), i)
    ds = x_mul(x_mul(x_neg(b), s), i)
    di = x_sub(bsi, x_mul(g_, i))
    dr = x_mul(g_, i)
    return [_ep_max0(x_add(s, x_mul(ds, dt))), _ep_max0(x_add(i, x_mul(di, dt))), _ep_max0(x_add(r, x_mul(dr, dt)))]


def _ep_seir(a, rk4):
    s, e, i, r, b, sg, g_, dt = a
    _nonneg(s, e, i, r)
    _pos(b, sg, g_, dt)
    if rk4:
        return [_ep_max0(x) for x in _rk4_points(2, (b, sg, g_), 0.0, [s, e, i, r], dt, 1)[-1][1]]
    bsi = x_mul(x_mul(b, s), i)
    ds = x_mul(x_mul(x_neg(b), s), i)
    de = x_sub(bsi, x_mul(sg, e))
    di = x_sub(x_mul(sg, e), x_mul(g_, i))
    dr = x_mul(g_, i)
    return [_ep_max0(x_add(v, x_mul(d, dt))) for v, d in ((s, ds), (e, de), (i, di), (r, dr))]


def _ep_sirs(a, rk4):
    s, i, r, b, g_, d, nu, dt = a
    _nonneg(s, i, r)
    _pos(b, g_)
    _nonneg(d, nu)
    _pos(dt)
    if rk4:
        return [_ep_max0(x) for x in _rk4_points(3, (b, g_, d, nu), 0.0, [s, i, r], dt, 1)[-1][1]]
    ds = x_sub(x_add(x_mul(x_mul(x_neg(b), s), i), x_mul(d, r)), x_mul(nu, s))
    di = x_sub(x_mul(x_mul(b, s), i), x_mul(g_, i))
    dr = x_add(x_sub(x_mul(g_, i), x_mul(d, r)), x_mul(nu, s))
    return [_ep_max0(x_add(v, x_mul(dv, dt))) for v, dv in ((s, ds), (i, di), (r, dr))]


_EP_CAP = ((1 << 63) - 1) // 64


def _ep_traj(kind, a, steps, rk4):
    """A trajectory as a list of states, or raises _Refused."""
    step = _ep_sir if kind == "sir" else _ep_seir
    n = 3 if kind == "sir" else 4
    y0, dt = list(a[:n]), a[-1]
    step(a, False) if steps == 0 else None            # the validation (an Euler step is pure: its value is unused)
    if steps + 1 > _EP_CAP:
        raise _Refused("ComputationError")
    if steps == 0:
        return [y0]
    if rk4:
        system, p = (1, a[3:5]) if kind == "sir" else (2, a[4:7])
        _ep_sir(a, False) if kind == "sir" else _ep_seir(a, False)
        return [[_ep_max0(x) for x in y] for _, y in _rk4_points(system, p, 0.0, y0, x_mul(dt, float(steps)), steps)]
    out, st = [y0], y0
    for _ in range(steps):
        st = step(tuple(st) + tuple(a[n:]), False)
        out.append(st)
    return out


def _ep_ref(kind, y0, p, span, n):
    """The reference solution at `span`: classical RK4 in decimal at 50 digits, n steps."""
    with localcontext() as c:
        c.prec = 50
        y = [Decimal(x) for x in y0]
        pp = [Decimal(x) for x in p]
        h = Decimal(span) / n

        def f(v):
            if kind == "sir":
                b, g_ = pp
                return [-b * v[0] * v[1], b * v[0] * v[1] - g_ * v[1], g_ * v[1]]
            b, sg, g_ = pp
            return [-b * v[0] * v[2], b * v[0] * v[2] - sg * v[1], sg * v[1] - g_ * v[2], g_ * v[2]]
        for _ in range(n):
            k1 = f(y)
            k2 = f([a + h / 2 * k for a, k in zip(y, k1)])
            k3 = f([a + h / 2 * k for a, k in zip(y, k2)])
            k4 = f([a + h * k for a, k in zip(y, k3)])
            y = [a + h / 6 * (q1 + 2 * q2 + 2 * q3 + q4) for a, q1, q2, q3, q4 in zip(y, k1, k2, k3, k4)]
        return y


EP_ORDER = {"Euler": (0.9, 1.1), "RK4": (3.8, 4.2)}


def _ep_orders(finals, problems):
    """finals: {(kind, integrator): {steps: final state}}; problems: {kind: (y0, params, span)}, read from the tagged rows.
    The observed orders against the decimal reference; returns the disagreement count and prints the record."""
    bad = 0 if set(problems) == {"sir", "seir"} else 1
    for kind, (y0, p, span) in sorted(problems.items()):
        ref = _ep_ref(kind, y0, p, span, 4096)
        ref2 = _ep_ref(kind, y0, p, span, 8192)
        ref_err = max(abs(a - b) for a, b in zip(ref, ref2))
        for integ in ("Euler", "RK4"):
            got = finals.get((kind, integ), {})
            steps = sorted(got)
            errs = [max(abs(Decimal(x) - r) for x, r in zip(got[s], ref2)) for s in steps]
            orders = [math.log2(float(a / b)) for a, b in zip(errs, errs[1:])]
            lo, hi = EP_ORDER[integ]
            ok = len(steps) == 5 and all(lo <= o <= hi for o in orders[1:]) and errs[-1] > 1000 * ref_err
            if not ok:
                bad += 1
            print(f"  epidemiology: {kind.upper()} {integ}: errors at {steps[0]}…{steps[-1]} steps "
                  f"{float(errs[0]):.2e} … {float(errs[-1]):.2e}, observed orders "
                  f"{', '.join(f'{o:.3f}' for o in orders)} (bound {lo}–{hi} past the first; reference error "
                  f"{float(ref_err):.1e}){'' if ok else ' — FAILED'}")
    return bad


def check_epidemiology(root, rows):
    structs = module_structs(root, "epidemiology")
    notes = _golden_notes(root, "epidemiology")
    finals, problems = {}, {}
    bad = 0
    for fn, cls, ins, outs in rows:
        name = fn.split("::", 1)[1] if fn.startswith("epidemiology::") else None
        try:
            if fn.startswith("serde_json::"):
                ok = _f64_struct_json(fn, ins, outs, structs, notes)
            elif name == "case_fatality_rate":
                d, c_ = tok_i(ins[0]), tok_i(ins[1])
                if c_ == 0 or d > c_:
                    raise _Refused("ComputationError")
                ok = len(outs) == 1 and same_f(outs[0], x_div(u64_as_f64(d), u64_as_f64(c_)))
            elif name in ("r_naught", "herd_immunity_threshold", "effective_r", "critical_vaccination_coverage"):
                ok = len(outs) == 1 and same_f(outs[0], _ep_closed(name, [fbits(tok_f(x)) for x in ins]))
            else:
                rk4 = name.endswith("[hisab]")
                base = name.removesuffix("[hisab]")
                if base.endswith("_step"):
                    a = [fbits(tok_f(x)) for x in ins]
                    want = {"sir_step": _ep_sir, "seir_step": _ep_seir, "sirs_step": _ep_sirs}[base](a, rk4)
                    ok = len(outs) == len(want) and all(same_f(o, w) for o, w in zip(outs, want))
                else:
                    kind = base.split("_")[0]
                    a = [fbits(tok_f(x)) for x in ins[:-1]]
                    steps = tok_i(ins[-1])
                    traj = _ep_traj(kind, a, steps, rk4)
                    flat = [x for st in traj for x in st]
                    ok = outs[0] == f"v:{len(traj)}" and len(outs) == len(flat) + 1 and all(
                        same_f(o, w) for o, w in zip(outs[1:], flat))
                    if ok and "convergence" in notes.get((fn, " ".join(ins)), ""):
                        finals.setdefault((kind, "RK4" if rk4 else "Euler"), {})[steps] = traj[-1]
                        n_y = 3 if kind == "sir" else 4
                        problem = (tuple(a[:n_y]), tuple(a[n_y:-1]), x_mul(a[-1], float(steps)))
                        if problems.setdefault(kind, problem) != problem:
                            ok = False
        except _Refused as e:
            ok = outs == [f"E:{e.variant}"]
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED epidemiology: {fn} {' '.join(ins)[:100]} -> {' '.join(outs)[:80]}")
    d = cyr_items(root / "src" / "epidemiology_data.cyr")
    for struct, fields in structs.items():
        var = "_JVN_" + "".join(("_" + ch if ch.isupper() and k else ch.upper()) for k, ch in enumerate(struct)) + \
            "_FIELDS"
        names = bytes(int(b) for b in d.get(var, [])).split(b"\0")[:-1]
        if [n.decode() for n in names] != [f for f, _ in fields]:
            bad += 1
            print(f"  epidemiology_data.cyr: {var}")
    return bad + _ep_orders(finals, problems)


def _f64_struct_json(fn, ins, outs, structs, notes):
    """A serde_json row of a struct of f64 fields (epidemiology's, pharmacokinetics'): the text from check_json's printer,
    or serde's reading and the port's, an ADR 007 note exactly where they differ. Extracted at its second user, after
    growth's own (which also has u64 fields)."""
    ty = fn[fn.index("<") + 1:-1]
    fields = [(f, "f64") for f, _ in structs[ty]]
    if fn.startswith("serde_json::to_string"):
        parts = [check_json.text_str(f.encode()) + b":" + check_json.text_f64(tok_f(x)).encode()
                 for (f, _), x in zip(fields, ins)]
        return len(ins) == len(fields) and outs == ["s:" + g.pct_bytes(b"{" + b",".join(parts) + b"}")]
    doc = check_json.unpct(ins[0][2:])
    serde = check_json.read_struct(fields, doc, False)
    port = check_json.read_struct(fields, doc, True)
    m = check_json.MARK.search(notes.get((fn, " ".join(ins)), ""))
    return outs == serde and ((m is None) if port == serde else (
        m is not None and m.group(1) == "ADR 007 reader limit" and m.group(2).split(" ") == port))


def _golden_notes(root, module):
    """{(fn, inputs wire): note} of a golden file."""
    notes = {}
    for line in (root / "tests" / "golden" / f"{module}.tsv").read_text(encoding="utf-8").split("\n"):
        c = line.split("\t")
        if len(c) == 5:
            notes[(c[0], c[2])] = c[4]
    return notes


# ── pharmacokinetics (M5 part 2): pharmacokinetics.rs a second time, and the two-compartment step's local order ──
#
# The closed forms with exact rationals and the decimal model's exp, expm1, ln and ln_1p (cr_*), min and max by the
# bit rules; the trapezoid sum folded from +0.0; the two-compartment step's Euler with exact rationals and its RK4 twin
# on this file's _rk4_points. Then the convergence family: one state stepped once at dt = 1/2 … 1/32, each step against
# the exact solution exp(A·dt)·y0 of the linear system (its two real eigenvalues, Sylvester's formula, decimal at 50
# digits): the local error of one step falls as dt² for Euler and dt⁵ for RK4.

_PK_LN2 = fbits(0x3FE62E42FEFA39EF)


def _pk_eval(fn, a):
    if fn in ("half_life", "elimination_rate"):
        _pos(a[0])
        return x_div(_PK_LN2, a[0])
    if fn == "auc_iv_bolus":
        _pos(a[0], a[1], a[2])
        return x_div(a[0], x_mul(a[1], a[2]))
    if fn == "iv_bolus_concentration":
        _pos(a[0], a[1], a[2])
        _nonneg(a[3])
        return x_mul(x_div(a[0], a[1]), cr_exp(x_mul(x_neg(a[2]), a[3])))
    if fn == "oral_tmax":
        k_a, k_e = a
        _pos(k_a, k_e)
        diff = x_sub(k_a, k_e)
        if diff == 0.0:
            return x_div(1.0, k_e)
        ratio = x_div(diff, k_e)
        if fbits(tobits(ratio) & ~SIGN & M64) < 0.5:
            return x_div(cr_log1p(ratio), diff)
        return x_div(cr_ln(x_div(k_a, k_e)), diff)
    if fn in ("oral_concentration", "oral_cmax"):
        if fn == "oral_cmax":
            a = list(a) + [_pk_eval("oral_tmax", a[3:5])]
        dose, f, v_d, k_a, k_e, t = a
        _pos(dose, f)
        if f > 1.0:
            raise _Refused("ComputationError")
        _pos(v_d, k_a, k_e)
        _nonneg(t)
        k_min = fbits(min_rust(tobits(k_a), tobits(k_e)))
        gap = fbits(tobits(x_sub(k_a, k_e)) & ~SIGN & M64)
        x = x_mul(gap, t)
        if gap == 0.0:
            shape = t
        elif x < 1.0:
            shape = x_div(x_neg(cr_expm1(x_neg(x))), gap)
        else:
            shape = x_div(x_sub(1.0, cr_exp(x_neg(x))), gap)
        lead = x_div(x_mul(x_mul(f, dose), k_a), v_d)
        return x_mul(x_mul(lead, cr_exp(x_mul(x_neg(k_min), t))), shape)
    if fn == "plasma_concentration":
        _pos(a[2])
        return x_div(a[0], a[2])
    raise KeyError(fn)


def _pk_auc(ins):
    n = tok_v(ins[0])
    ts = [fbits(tok_f(x)) for x in ins[1:1 + n]]
    m_ = tok_v(ins[1 + n])
    cs = [fbits(tok_f(x)) for x in ins[2 + n:2 + n + m_]]
    if n != m_ or n < 2:
        raise _Refused("ComputationError")
    for t_, c in zip(ts, cs):
        _fin(t_)
        _nonneg(c)
    auc = 0.0
    for k in range(n - 1):
        dt = x_sub(ts[k + 1], ts[k])
        if dt < 0.0:
            raise _Refused("ComputationError")
        auc = x_add(auc, x_mul(x_mul(0.5, x_add(cs[k], cs[k + 1])), dt))
    return auc


def _pk_two(a, rk4):
    c, p_, v_c, k_e, k12, k21, dt = a
    _nonneg(c, p_)
    _pos(v_c, k_e)
    _nonneg(k12, k21)
    _pos(dt)
    if rk4:
        return [_ep_max0(x) for x in _rk4_points(5, (k_e, k12, k21), 0.0, [c, p_], dt, 1)[-1][1]]
    dac = x_add(x_mul(x_neg(x_add(k_e, k12)), c), x_mul(k21, p_))
    dap = x_sub(x_mul(k12, c), x_mul(k21, p_))
    return [_ep_max0(x_add(c, x_mul(dac, dt))), _ep_max0(x_add(p_, x_mul(dap, dt)))]


def _pk_exact(y0, k_e, k12, k21, h):
    """exp(A·h)·y0 for A = [[−(k_e + k12), k21], [k12, −k21]], by Sylvester's formula on its two real eigenvalues."""
    with localcontext() as c:
        c.prec = 50
        a11, a12, a21, a22 = -(Decimal(k_e) + Decimal(k12)), Decimal(k21), Decimal(k12), -Decimal(k21)
        tr, det = a11 + a22, a11 * a22 - a12 * a21
        root = (tr * tr - 4 * det).sqrt()
        l1, l2 = (tr + root) / 2, (tr - root) / 2
        e1, e2 = (l1 * Decimal(h)).exp(), (l2 * Decimal(h)).exp()
        y = [Decimal(v) for v in y0]
        m1 = [[a11 - l2, a12], [a21, a22 - l2]]          # (A − λ2) e^{λ1 h} − (A − λ1) e^{λ2 h}, over λ1 − λ2
        m2 = [[a11 - l1, a12], [a21, a22 - l1]]
        return [((m1[i][0] * y[0] + m1[i][1] * y[1]) * e1 - (m2[i][0] * y[0] + m2[i][1] * y[1]) * e2) / (l1 - l2)
                for i in range(2)]


PK_LOCAL_ORDER = {"Euler": (1.8, 2.2), "RK4": (4.6, 5.4)}


def _pk_orders(steps):
    """steps: {integrator: {dt: (inputs, outputs)}}. The local order of each integrator against the exact solution."""
    bad = 0 if set(steps) == {"Euler", "RK4"} else 1
    for integ in ("Euler", "RK4"):
        got = steps.get(integ, {})
        dts = sorted(got, reverse=True)
        errs = []
        for dt in dts:
            a, out = got[dt]
            exact = _pk_exact(a[:2], a[3], a[4], a[5], dt)
            errs.append(max(abs(Decimal(x) - e) for x, e in zip(out, exact)))
        orders = [math.log2(float(x / y)) for x, y in zip(errs, errs[1:])]
        lo, hi = PK_LOCAL_ORDER[integ]
        ok = len(dts) == 5 and all(lo <= o <= hi for o in orders[1:])
        if not ok:
            bad += 1
        print(f"  pharmacokinetics: two-compartment {integ}: one-step errors at dt {dts[0]}…{dts[-1]} "
              f"{float(errs[0]):.2e} … {float(errs[-1]):.2e}, local orders {', '.join(f'{o:.3f}' for o in orders)} "
              f"(bound {lo}–{hi} past the first){'' if ok else ' — FAILED'}")
    return bad


def check_pharmacokinetics(root, rows):
    structs = module_structs(root, "pharmacokinetics")
    notes = _golden_notes(root, "pharmacokinetics")
    conv = {}
    bad = 0
    for fn, cls, ins, outs in rows:
        name = fn.split("::", 1)[1] if fn.startswith("pharmacokinetics::") else None
        try:
            if fn.startswith("serde_json::"):
                ok = _f64_struct_json(fn, ins, outs, structs, notes)
            elif name == "auc_trapezoidal":
                ok = len(outs) == 1 and same_f(outs[0], _pk_auc(ins))
            elif name.startswith("two_compartment_step"):
                a = [fbits(tok_f(x)) for x in ins]
                rk4 = name.endswith("[hisab]")
                want = _pk_two(a, rk4)
                ok = len(outs) == 2 and all(same_f(o, w) for o, w in zip(outs, want))
                if ok and "convergence" in notes.get((fn, " ".join(ins)), ""):
                    conv.setdefault("RK4" if rk4 else "Euler", {})[a[-1]] = (a, want)
            else:
                ok = len(outs) == 1 and same_f(outs[0], _pk_eval(name, [fbits(tok_f(x)) for x in ins]))
        except _Refused as e:
            ok = outs == [f"E:{e.variant}"]
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED pharmacokinetics: {fn} {' '.join(ins)[:100]} -> {' '.join(outs)[:80]}")
    d = cyr_items(root / "src" / "pharmacokinetics_data.cyr")
    for struct, fields in structs.items():
        var = "_JVN_" + "".join(("_" + ch if ch.isupper() and k else ch.upper()) for k, ch in enumerate(struct)) + \
            "_FIELDS"
        names = bytes(int(b) for b in d.get(var, [])).split(b"\0")[:-1]
        if [n.decode() for n in names] != [f for f, _ in fields]:
            bad += 1
            print(f"  pharmacokinetics_data.cyr: {var}")
    return bad + _pk_orders(conv)


# ── resistance (M5 part 3): resistance.rs a second time ──
#
# The closed forms with exact rationals (x_add …) and the decimal model's exp (cr_exp); every comparison — the kill
# curve's `concentration <= mic`, the FIC classes' thresholds, the checkerboard's running minimum and its `> 0` — on
# an IEEE ordering key of the bits (−0 equal to +0, ±inf at the ends), not Python's float compare. The checkerboard's
# grid cell by cell in Rust's loop order, f64::MAX as its starting minimum; CheckerboardResult's JSON by check_json's
# reader of the fields' Rust type text, DrugInteraction read as a unit enum; a ragged grid's note names ADR 005 row 16.

_RS_F64_MAX = fbits(0x7FEFFFFFFFFFFFFF)


def _rs_key(x):
    """A non-NaN binary64's place in IEEE order: the magnitude bits, negated for a negative sign (−0 is 0, as +0)."""
    b = tobits(x)
    mag = b & ~SIGN & M64
    return -mag if b >> 63 else mag


def _rs_kill(c, mic, k):
    _nonneg(c)
    _pos(mic, k)
    if _rs_key(c) <= _rs_key(mic):
        return 1.0
    excess = x_sub(x_div(c, mic), 1.0)
    return cr_exp(x_mul(x_neg(k), excess))


def _rs_classify(fic):
    _pos(fic)
    for limit, name in ((0.5, "Synergy"), (1.0, "Additive"), (4.0, "Indifferent")):
        if _rs_key(fic) <= _rs_key(limit):
            return name
    return "Antagonism"


def _rs_fic(a):
    _pos(*a)
    return x_add(x_div(a[0], a[1]), x_div(a[2], a[3]))


def _rs_board(ca, cb, mic_a, mic_b):
    """(grid, min_fic, interaction), or raises _Refused."""
    _pos(mic_a, mic_b)
    if not ca or not cb:
        raise _Refused("ComputationError")
    lo = _RS_F64_MAX
    grid = []
    for a in ca:
        _nonneg(a)
        row = []
        for b in cb:
            _nonneg(b)
            fic = x_add(x_div(a, mic_a), x_div(b, mic_b))
            if _rs_key(fic) < _rs_key(lo):
                lo = fic
            row.append(fic)
        grid.append(row)
    return grid, lo, (_rs_classify(lo) if _rs_key(lo) > 0 else "Synergy")


def _rs_result_take(toks, i):
    """A CheckerboardResult's value from golden tokens toks[i:] as check_json's printer takes it — ([rows of f64
    bits], min_fic's bits, the variant's name) — and the index after it."""
    grid, i = [], i + 1
    for _ in range(int(toks[i - 1][2:])):
        n = int(toks[i][2:])
        grid.append([tok_f(x) for x in toks[i + 1:i + 1 + n]])
        i += 1 + n
    if not toks[i + 1].startswith("e:DrugInteraction."):
        raise ValueError(toks[i + 1])
    return (grid, tok_f(toks[i]), toks[i + 1].split(".", 1)[1]), i + 2


def _rs_same(outs, want):
    """Output tokens against expected tokens: f64s bit-identical or both NaN, the rest equal."""
    return len(outs) == len(want) and all(
        same_f(o, tok_f(w)) if w.startswith("f:") and o.startswith("f:") else o == w for o, w in zip(outs, want))


def _rs_result_toks(res):
    grid, lo, name = res
    out = [f"v:{len(grid)}"]
    for row in grid:
        out += [f"v:{len(row)}"] + [f"f:{tobits(x):016x}" for x in row]
    return out + [f"f:{tobits(lo):016x}", f"e:DrugInteraction.{name}"]


def check_resistance(root, rows):
    structs = module_structs(root, "resistance")
    enums = module_enums(root, "resistance")
    notes = _golden_notes(root, "resistance")
    bad = 0
    for fn, cls, ins, outs in rows:
        name = fn.split("::", 1)[1] if fn.startswith("resistance::") else None
        try:
            if fn.startswith("enum "):
                ok = outs == ["s:" + enums[fn[5:]][tok_i(ins[0])]]
            elif fn.startswith("serde_json::to_string<"):
                ty = fn[len("serde_json::to_string<"):-1]
                if ty in enums:
                    v = ins[0].split(".", 1)[1]
                    ok = v in enums[ty] and outs == ["s:" + g.pct_bytes(check_json.text_str(v.encode()))]
                else:
                    val, end = _rs_result_take(ins, 0)
                    ok = end == len(ins) and outs == ["s:" + g.pct_bytes(check_json.text_type(ty, structs, val, enums))]
            elif fn.startswith("serde_json::from_slice<"):
                ty = fn[len("serde_json::from_slice<"):-1]
                doc = check_json.unpct(ins[0][2:])
                if ty in enums:
                    ok = outs == _unit_read(doc, enums[ty], ty)
                else:
                    serde = check_json.read_type(ty, structs, doc, False, enums)
                    port = check_json.read_type(ty, structs, doc, True, enums)
                    m = check_json.MARK.search(notes.get((fn, " ".join(ins)), ""))
                    if port == serde:
                        ok = outs == serde and m is None
                    else:
                        why = "ADR 005 row 16" if check_json.read_type(ty, structs, doc, "bayan", enums) == serde \
                            else "ADR 007 reader limit"
                        ok = outs == serde and m is not None and m.group(1) == why and m.group(2).split(" ") == port
            elif name == "checkerboard":
                na = int(ins[0][2:])
                ca = [fbits(tok_f(x)) for x in ins[1:1 + na]]
                nb = int(ins[1 + na][2:])
                cb = [fbits(tok_f(x)) for x in ins[2 + na:2 + na + nb]]
                mic_a, mic_b = (fbits(tok_f(x)) for x in ins[2 + na + nb:])
                ok = _rs_same(outs, _rs_result_toks(_rs_board(ca, cb, mic_a, mic_b)))
            else:
                a = [fbits(tok_f(x)) for x in ins]
                if name == "kill_curve":
                    want = [_rs_kill(*a)]
                elif name == "combination_kill_curve":
                    want = [x_mul(_rs_kill(*a[:3]), _rs_kill(*a[3:]))]
                elif name == "resistance_transfer_rate":
                    _nonneg(*a)
                    want = [x_mul(x_mul(a[0], a[1]), a[2])]
                elif name == "fic_index":
                    want = [_rs_fic(a)]
                elif name == "classify_interaction":
                    want = ["e:DrugInteraction." + _rs_classify(a[0])]
                elif name == "fic_interaction":
                    fic = _rs_fic(a)
                    want = [fic, "e:DrugInteraction." + _rs_classify(fic)]
                else:
                    raise KeyError(fn)
                ok = len(outs) == len(want) and all(
                    o == w if isinstance(w, str) else same_f(o, w) for o, w in zip(outs, want))
        except _Refused as e:
            ok = outs == [f"E:{e.variant}"]
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED resistance: {fn} {' '.join(ins)[:100]} -> {' '.join(outs)[:80]}")
    d = cyr_items(root / "src" / "resistance_data.cyr")
    for enum, prefix in (("AntibioticClass", "JVN_ANTIBIOTIC_CLASS"), ("DrugInteraction", "JVN_DRUG_INTERACTION")):
        bad += check_enum_data(d, "resistance_data.cyr", prefix, enums[enum])
    names = bytes(int(b) for b in d.get("_JVN_CHECKERBOARD_RESULT_FIELDS", [])).split(b"\0")[:-1]
    if [n.decode() for n in names] != [f for f, _ in structs["CheckerboardResult"]]:
        bad += 1
        print("  resistance_data.cyr: _JVN_CHECKERBOARD_RESULT_FIELDS")
    return bad


def check_metabolism(root, rows):
    fx = _FluxExact()
    structs = metabolism_structs(root)
    consts = metabolism_const_fns(root)
    enums = module_enums(root, "metabolism")
    notes = {}
    for line in (root / "tests" / "golden" / "metabolism.tsv").read_text(encoding="utf-8").split("\n"):
        c = line.split("\t")
        if len(c) == 5 and c[0].startswith("serde_json::from_slice<"):
            notes[(c[0], c[2])] = c[4]
    bad = 0
    for fn, cls, ins, outs in rows:
        if fn.startswith("enum "):
            ok = outs == ["s:" + enums[fn[5:]][tok_i(ins[0])]]
        elif fn == "FermentationType::atp_yield":
            ok = ins[0].split(".", 1)[1] in enums["FermentationType"] and outs == [f"i:{consts['atp_yield']}"]
        elif fn.startswith("serde_json::to_string<"):
            ty = fn[len("serde_json::to_string<"):-1]
            if ty in enums:
                v = ins[0].split(".", 1)[1]
                ok = v in enums[ty] and outs == ["s:" + g.pct_bytes(check_json.text_str(v.encode()))]
            else:
                val, end = _mb_take(ty, structs, ins, 0)
                ok = end == len(ins) and outs == ["s:" + g.pct_bytes(check_json.text_type(ty, structs, val))]
        elif fn.startswith("serde_json::from_slice<"):
            ty = fn[len("serde_json::from_slice<"):-1]
            doc = check_json.unpct(ins[0][2:])
            if ty in enums:
                ok = outs == _unit_read(doc, enums[ty], ty)
            else:
                serde = check_json.read_type(ty, structs, doc, False)
                port = check_json.read_type(ty, structs, doc, True)
                m = check_json.MARK.search(notes.get((fn, " ".join(ins)), ""))
                if port == serde:
                    ok = outs == serde and m is None
                else:
                    why = "ADR 005 row 14" if check_json.read_type(ty, structs, doc, "bayan") == serde else \
                        "ADR 007 reader limit"
                    ok = outs == serde and m is not None and m.group(1) == why and m.group(2).split(" ") == port
        elif fn in ("metabolism::flux_balance_analysis", "metabolism::flux_variability_analysis"):
            ok = _mb_flux_row(fn, structs, ins, outs, fx)
        elif fn.startswith("metabolism::MetabolicNetwork::"):
            if fn.endswith("from_reactions"):
                rxns, end = _mb_take("Vec<Reaction>", structs, ins, 0)
                mets, s = _mb_from_reactions(rxns)
                want = [f"v:{len(mets)}"] + ["s:" + g.pct_bytes(m) for m in mets] + [f"v:{len(s)}"]
                for r in s:
                    want += [f"v:{len(r)}"] + [f"f:{b:016x}" for b in r]
                ok = end == len(ins) and len(outs) == len(want) and all(
                    same_f(o, tok_f(w)) if w.startswith("f:") else o == w for o, w in zip(outs, want))
            else:
                net, i = _mb_take("MetabolicNetwork", structs, ins, 0)
                fl, i = _mb_take("Vec<f64>", structs, ins, i)
                rest = [fl] + ([tok_f(ins[i])] if fn.endswith("is_steady_state") else
                               [check_json.unpct(ins[i][2:])] if fn.endswith("net_atp") else [])
                ok = _mb_network_row(fn, net, rest, outs)
        elif fn.split("::", 1)[1] in consts:
            ok = ins == [] and outs == [f"i:{consts[fn.split('::', 1)[1]]}"]
        else:
            try:
                r = _mb_eval(fn.split("::", 1)[1], [fbits(tok_f(x)) for x in ins])
                vals = r if isinstance(r, tuple) else (r,)
                ok = len(outs) == len(vals) and all(same_f(o, v) for o, v in zip(outs, vals))
            except _Refused as e:
                ok = outs == [f"E:{e.variant}"]
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED metabolism: {fn} {' '.join(ins)[:100]} -> {' '.join(outs)[:100]}")
    d = cyr_items(root / "src" / "metabolism_data.cyr")
    for enum, prefix in (("InhibitionType", "JVN_INHIBITION_TYPE"), ("FermentationType", "JVN_FERMENTATION_TYPE")):
        bad += check_enum_data(d, "metabolism_data.cyr", prefix, enums[enum])
    for fn, var in (("glycolysis_atp", "_JVN_GLYCOLYSIS_ATP"), ("total_aerobic_atp", "_JVN_TOTAL_AEROBIC_ATP"),
                    ("oxidative_phosphorylation_atp", "_JVN_OXIDATIVE_PHOSPHORYLATION_ATP"),
                    ("atp_yield", "_JVN_FERMENTATION_ATP_YIELD")):
        if int(d.get(var, -1)) != consts[fn]:
            bad += 1
            print(f"  metabolism_data.cyr: {var}")
    for struct, var in (("Reaction", "_JVN_REACTION_FIELDS"), ("MetabolicNetwork", "_JVN_METABOLIC_NETWORK_FIELDS"),
                        ("FbaResult", "_JVN_FBA_RESULT_FIELDS")):
        names = bytes(int(b) for b in d.get(var, [])).split(b"\0")[:-1]
        if [n.decode() for n in names] != [f for f, _ in structs[struct]]:
            bad += 1
            print(f"  metabolism_data.cyr: {var}")
    return bad + fx.report()


# ── stochastic (M6 part 1): stochastic.rs a second time ──
#
# The two loops transcribed again from stochastic.rs: each + × ÷ an exact rational rounded once (x_add, x_mul, x_div),
# −ln the decimal model's (cr_ln, then the sign bit flipped), every comparison on the IEEE ordering key of the bits,
# the LCG and the Poisson draws this file's own (_Rng), the populations exact integers saturated at 0 and 2^64 − 1, a
# population's f64 the hand-rounded u64_as_f64. The two propensity families (the golden format's: mass action, a
# constant vector) on the same arithmetic. The structs' JSON by check_json's reader and writer of the fields' Rust type
# text.

def _st_gt(a, b):
    return order_key(tobits(a)) > order_key(tobits(b))


def _st_parse(ins):
    """(initial, reactions as change lists, family, the remaining tokens) of a gillespie_ssa or tau_leaping row."""
    n = int(ins[0][2:])
    init = [tok_i(t) for t in ins[1:1 + n]]
    nr = int(ins[1 + n][2:])
    k = 2 + n
    rxns = []
    for _ in range(nr):                                  # `s:<id> v:<k>`, then k pairs
        nc = int(ins[k + 1][2:])
        rxns.append([(tok_i(ins[k + 2 + 2 * j]), tok_i(ins[k + 3 + 2 * j])) for j in range(nc)])
        k += 2 + 2 * nc
    kind = check_json.unpct(ins[k][2:]).decode()
    m = int(ins[k + 1][2:])
    k += 2
    if kind == "const":
        ents = [fbits(tok_f(t)) for t in ins[k:k + m]]
        k += m
    else:
        ents = []
        for _ in range(m):
            c, q = fbits(tok_f(ins[k])), int(ins[k + 1][2:])
            ents.append((c, [tok_i(t) for t in ins[k + 2:k + 2 + q]]))
            k += 2 + q
    return init, rxns, (kind, ents), ins[k:]


def _st_checked(fam, state, n_reactions):
    kind, ents = fam
    if kind == "const":
        props = list(ents)
    else:
        props = []
        for c, reactants in ents:
            a = c
            for r in reactants:
                a = x_mul(a, u64_as_f64(state[r]))
            props.append(a)
    if len(props) != n_reactions:
        raise _Refused("ComputationError")
    total = 0.0
    for p in props:
        b = tobits(p)
        if is_nan_bits(b) or is_inf_bits(b) or (b >> 63 and b & ~SIGN & M64):   # −0 passes `p >= 0.0`
            raise _Refused("ComputationError")
        total = x_add(total, p)
    return props, total


def _st_valid(rxns, n):
    if not rxns or any(s >= n for ch in rxns for s, _ in ch):
        raise _Refused("ComputationError")


def _st_apply(state, changes, firings):
    for s, c in changes:
        d = min(abs(c) * firings, M64)
        state[s] = min(state[s] + d, M64) if c >= 0 else max(state[s] - d, 0)


def _st_ssa(init, rxns, fam, t_end, max_events, seed, mult):
    _pos(t_end)
    _st_valid(rxns, len(init))
    state, t, r = list(init), 0.0, _Rng(seed, mult)
    rows = [(t, tuple(state))]
    for _ in range(min(max_events, 10 ** 6)):
        props, total = _st_checked(fam, state, len(rxns))
        if not _st_gt(total, 0.0) or not _st_gt(t_end, t):
            break
        u = r.uniform()
        u1 = u if _st_gt(u, 1e-15) else 1e-15
        t = x_add(t, x_div(x_neg(cr_ln(u1)), total))
        if _st_gt(t, t_end):
            break
        threshold = x_mul(r.uniform(), total)
        cumulative, sel = 0.0, None
        for j, p in enumerate(props):
            cumulative = x_add(cumulative, p)
            if not math.isnan(threshold) and _st_gt(cumulative, threshold):
                sel = j
                break
        if sel is None:
            sel = max((j for j, p in enumerate(props) if _st_gt(p, 0.0)), default=None)
        if sel is not None:
            _st_apply(state, rxns[sel], 1)
        rows.append((t, tuple(state)))
    return rows


def _st_tau(init, rxns, fam, tau, t_end, seed, mult):
    _pos(tau)
    _pos(t_end)
    _st_valid(rxns, len(init))
    state, t, r = list(init), 0.0, _Rng(seed, mult)
    rows = [(t, tuple(state))]
    while _st_gt(t_end, t):
        props, _ = _st_checked(fam, state, len(rxns))
        rem = x_sub(t_end, t)
        step = rem if _st_gt(tau, rem) else tau
        counts = []
        for p in props:
            lam = x_mul(p, step)
            counts.append(r.draw(lam) if _st_gt(lam, 0.0) else 0)
        for changes, k in zip(rxns, counts):
            if k > 0:
                _st_apply(state, changes, k)
        t = x_add(t, step)
        rows.append((t, tuple(state)))
    return rows


def _st_toks(rows):
    out = [f"v:{len(rows)}"]
    for t, pops in rows:
        out += [f"f:{tobits(t):016x}", f"v:{len(pops)}"] + [f"i:{x}" for x in pops]
    return out


def _st_value(ty, ins):
    """A to_string row's input tokens as check_json.text_type's value of struct `ty`."""
    if ty == "StochasticReaction":
        n = int(ins[1][2:])
        return [check_json.unpct(ins[0][2:]), [(tok_i(ins[2 + 2 * j]), tok_i(ins[3 + 2 * j])) for j in range(n)]], \
            2 + 2 * n
    n = int(ins[1][2:])
    return [tok_f(ins[0]), [tok_i(t) for t in ins[2:2 + n]]], 2 + n


def _st_hist_toks(finals, bins):
    counts = [0] * (bins + 1)
    for n in finals:
        counts[min(n, bins)] += 1
    return [f"v:{bins + 1}"] + [f"i:{c}" for c in counts]


def check_stochastic(root, rows):
    mult = lcg_multiplier()
    structs = module_structs(root, "stochastic")
    notes = _golden_notes(root, "stochastic")
    bad = 0
    hist = []
    for fn, cls, ins, outs in rows:
        try:
            if fn.startswith("serde_json::to_string<"):
                ty = fn[len("serde_json::to_string<"):-1]
                val, end = _st_value(ty, ins)
                ok = end == len(ins) and outs == ["s:" + g.pct_bytes(check_json.text_type(ty, structs, val))]
            elif fn.startswith("serde_json::from_slice<"):
                ty = fn[len("serde_json::from_slice<"):-1]
                doc = check_json.unpct(ins[0][2:])
                serde = check_json.read_type(ty, structs, doc, False)
                port = check_json.read_type(ty, structs, doc, True)
                m = check_json.MARK.search(notes.get((fn, " ".join(ins)), ""))
                if port == serde:
                    ok = outs == serde and m is None
                else:
                    ok = outs == serde and m is not None and m.group(1) == "ADR 007 reader limit" and \
                        check_json.read_type(ty, structs, doc, "bayan") != serde and m.group(2).split(" ") == port
            elif fn == "growth::gillespie_birth_death [final histogram]":
                n0, b, d, te = tok_i(ins[0]), fbits(tok_f(ins[1])), fbits(tok_f(ins[2])), fbits(tok_f(ins[3]))
                seed0, runs, bins = (tok_i(t) for t in ins[4:])
                finals = [_gr_gillespie_events(n0, b, d, te, seed0 + k, mult)[-1][1] for k in range(runs)]
                ok = outs == _st_hist_toks(finals, bins)
                if ok:
                    hist.append((f"growth::gillespie_birth_death from {n0}, b {b!r}, d {d!r}, t {te!r}", n0, b, d, te,
                                 bins, [tok_i(t) for t in outs[1:]]))
            elif fn == "stochastic::gillespie_ssa [final histogram]":
                init, rxns, fam, rest = _st_parse(ins)
                te, max_events, seed0, runs, bins = fbits(tok_f(rest[0])), *(tok_i(t) for t in rest[1:])
                finals = [_st_ssa(init, rxns, fam, te, max_events, seed0 + k, mult)[-1][1][0] for k in range(runs)]
                ok = outs == _st_hist_toks(finals, bins)
                (b, _), (d, _) = fam[1]
                if ok and fam[0] == "mass" and len(init) == 1 and rxns == [[(0, 1)], [(0, -1)]]:
                    hist.append((f"stochastic::gillespie_ssa from {init[0]}, b {b!r}, d {d!r}, t {te!r}", init[0], b,
                                 d, te, bins, [tok_i(t) for t in outs[1:]]))
                elif ok:
                    ok = False                                # only the birth–death network has a law here
            else:
                init, rxns, fam, rest = _st_parse(ins)
                if fn == "stochastic::gillespie_ssa":
                    want = _st_ssa(init, rxns, fam, fbits(tok_f(rest[0])), tok_i(rest[1]), tok_i(rest[2]), mult)
                elif fn == "stochastic::tau_leaping":
                    want = _st_tau(init, rxns, fam, fbits(tok_f(rest[0])), fbits(tok_f(rest[1])), tok_i(rest[2]),
                                   mult)
                else:
                    raise KeyError(fn)
                ok = outs == _st_toks(want)
        except _Refused as e:
            ok = outs == [f"E:{e.variant}"]
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED stochastic: {fn} {' '.join(ins)[:100]} -> {' '.join(outs)[:80]}")
    d = cyr_items(root / "src" / "stochastic_data.cyr")
    for struct, fields in structs.items():
        var = "_JVN_" + "".join(("_" + ch if ch.isupper() and k else ch.upper()) for k, ch in enumerate(struct)) + \
            "_FIELDS"
        names = bytes(int(b) for b in d.get(var, [])).split(b"\0")[:-1]
        if [n.decode() for n in names] != [f for f, _ in fields]:
            bad += 1
            print(f"  stochastic_data.cyr: {var}")
    if len(hist) != FINAL_HISTOGRAMS:
        print(f"  FAILED stochastic: {len(hist)} final histograms reach the law check, not {FINAL_HISTOGRAMS}")
        bad += 1
    print("  stochastic: the final populations against the processes' exact laws (ADR 006):")
    bad += sum(stats.final_row(*h) for h in hist)
    return bad


# ── bridge (M7 part 1): bridge.rs's bridges a second time, and the time-kill trapezoid's order ──
#
# Each function with exact rationals (x_*) and the decimal model's exp and ln, on this file's own models of what
# bridge.rs calls (_pk_eval's IV and oral concentrations and AUC, _rs_kill, _bf_eval's diffusion, _gr_monod, _mb_eval's
# Emax); every comparison — the C₀ ≤ MIC guards, a dose not yet given, the PAE's Cmax ≤ MIC — on _rs_key. The stage
# tables are read from bridge.rs's text here (a line scan of the two match blocks) and the data file's cells compared
# with them in biofilm.rs's variant order. The time-kill rows run the trapezoid on the log-survival rate from +0.0, point
# by point. Then the convergence family, one IV problem above the MIC throughout at steps 8 … 128 over t ∈ [0, 5],
# against the exact integral ln S(T) = −k·[C₀/(MIC·k_e)·(1 − e^(−k_e·T)) − T] (decimal, 50 digits): the trapezoid's
# global error falls as dt², an observed order within ADR 006's bounds. The four kimiya bridges (M7 part 2,
# bridge_kimiya.tsv) run on this file's own kimiya 1.2.0: its three functions as rust-old/spec/kimiya-1.2.0 writes them, GAS_CONSTANT by a line scan of
# element.rs, exp and log10 the decimal model's; every kimiya refusal is Rust's ComputationError.

_BR_CAP = ((1 << 63) - 1) // 64              # error.rs's trajectory_capacity: steps + 1 ≤ isize::MAX / 64
BR_ORDER = (1.9, 2.1)


def _br_tables(root):
    """_br_tables's reading, recorded as a spec fact (spec.py): `root` is the repository's."""
    return _br_tables_read()


@spec.fact("validate.bridge_stage_tables")
def _br_tables_read():
    """{fn: {variant: value}} of the two stage functions, from bridge.rs's match arms."""
    root = spec.ROOT
    text = (root / "rust-old" / "src" / "bridge.rs").read_text(encoding="utf-8").split("#[cfg(test)]")[0]
    out = {}
    for fn in ("biofilm_stage_growth_modifier", "biofilm_mic_multiplier"):
        body = text[text.index(f"pub const fn {fn}("):]
        body = body[:body.index("\n}\n")]
        out[fn] = {}
        for line in body.split("\n"):
            if "BiofilmStage::" in line and "=>" in line:
                lhs, rhs = line.split("=>")
                out[fn][lhs.strip().split("::")[-1]] = float(rhs.strip().rstrip(","))
    return out


def _br_c0(a):
    """time_above_mic's and regrowth_time's value, None where C₀ = dose / V_d ≤ MIC."""
    _pos(*a)
    c0 = x_div(a[0], a[1])
    if _rs_key(c0) <= _rs_key(a[3]):
        return None
    return x_div(cr_ln(x_div(c0, a[3])), a[2])


_BR_GAS = []                                 # kimiya 1.2.0's GAS_CONSTANT, read by check_bridge


def _br_kimiya_gas(root):
    """_br_kimiya_gas's reading, recorded as a spec fact (spec.py): `root` is the repository's."""
    return _br_kimiya_gas_read()


@spec.fact("validate.kimiya_gas_constant")
def _br_kimiya_gas_read():
    """GAS_CONSTANT's literal in kimiya 1.2.0's element.rs, and a check that the three functions read as modelled."""
    root = spec.ROOT
    km = root / "rust-old" / "spec" / "kimiya-1.2.0" / "src"
    gas = None
    for line in (km / "element.rs").read_text(encoding="utf-8").split("\n"):
        if line.startswith("pub const GAS_CONSTANT: f64 = "):
            gas = float(line.split("=", 1)[1].strip().rstrip(";"))
    kin = (km / "kinetics.rs").read_text(encoding="utf-8")
    sol = (km / "solution.rs").read_text(encoding="utf-8")
    if "(-activation_energy_j / (GAS_CONSTANT * temperature_k)).exp()" not in kin or \
            "std::f64::consts::LN_2 / rate_constant" not in kin or "-h_molar.log10()" not in sol:
        raise ValueError("kimiya 1.2.0's source reads otherwise than this model")
    return gas


def _br_arrhenius(ea, t):
    """kimiya 1.2.0's arrhenius_rate(1.0, ea, t): t positive and finite, then ea finite (pre-exponential 1 is)."""
    _pos(t)
    _fin(ea)
    return x_mul(1.0, cr_exp(x_div(x_neg(ea), x_mul(_BR_GAS[0], t))))


def _br_eval(fn, a):
    if fn == "arrhenius_growth_modifier":
        ea, t, t_ref = a
        _pos(t, t_ref)
        k_t = _br_arrhenius(ea, t)
        k_ref = _br_arrhenius(ea, t_ref)
        if _rs_key(k_ref) <= 0:
            return 0.0
        return x_div(k_t, k_ref)
    if fn == "h_concentration_to_growth_modifier":
        _pos(a[0])
        return _gr_eval("cardinal_ph", [x_neg(cr_log10(a[0]))] + list(a[1:]))
    if fn == "temperature_adjusted_michaelis_menten":
        s_, v_ref, k_m = a[:3]
        return _mb_eval("michaelis_menten", [s_, x_mul(v_ref, _br_eval("arrhenius_growth_modifier", a[3:])), k_m])
    if fn == "chemical_half_life_to_pk":
        _pos(a[0])
        return _pk_eval("elimination_rate", [x_div(_PK_LN2, a[0])])
    if fn in ("time_above_mic", "regrowth_time"):
        v = _br_c0(a)
        return v if v is not None else (0.0 if fn == "time_above_mic" else "n:")
    if fn == "cmax_mic_ratio":
        _pos(*a)
        return x_div(a[0], x_mul(a[1], a[2]))
    if fn == "auc_mic_ratio":
        _pos(a[3])
        return x_div(_pk_eval("auc_iv_bolus", a[:3]), a[3])
    if fn == "dose_for_cmax_mic":
        _pos(*a)
        return x_mul(x_mul(a[0], a[1]), a[2])
    if fn == "steady_state_trough":
        _pos(*a)
        decay = cr_exp(x_mul(x_neg(a[2]), a[3]))
        return x_div(x_mul(x_div(a[0], a[1]), decay), x_sub(1.0, decay))
    if fn == "biofilm_limited_growth":
        mu, k_s, s, dz, dif = a
        _pos(mu, k_s)
        _nonneg(s)
        _pos(dz, dif)
        return _gr_monod(_bf_eval("diffusion_through_matrix", [s, dz, dif]), mu, k_s)
    if fn == "post_antibiotic_effect":
        cmax, mic, pae = a
        _nonneg(cmax)
        _pos(mic)
        _nonneg(pae)
        if _rs_key(cmax) <= _rs_key(mic):
            return 0.0
        return x_mul(pae, cr_ln(x_div(cmax, mic)))
    if fn == "time_kill_ode_step":
        n, cap, r, c, e_max, ec50, h, dt = a
        _nonneg(n)
        _pos(cap)
        _nonneg(r, c, e_max)
        _pos(ec50, h, dt)
        kill = _mb_eval("emax_model", [c, e_max, ec50, h])
        growth = x_mul(x_mul(r, n), x_sub(1.0, x_div(n, cap)))
        return _ep_max0(x_add(n, x_mul(x_sub(growth, x_mul(kill, n)), dt)))
    raise KeyError(fn)


def _br_multi(a, n_doses):
    dose, v_d, k_e, tau, t = a
    _pos(dose, v_d, k_e, tau)
    _nonneg(t)
    c0 = x_div(dose, v_d)
    total, k = 0.0, 0
    while k < n_doses:
        td = x_mul(tau, u64_as_f64(k))
        if _rs_key(t) < _rs_key(td):
            break
        total = x_add(total, x_mul(c0, cr_exp(x_mul(x_neg(k_e), x_sub(t, td)))))
        k += 1
    return total


def _br_time_kill(dt, steps, mic, kill, conc):
    """[(t, C, S)]: the trapezoid on ln kill_curve(C(t)) from +0.0, or raises _Refused."""
    if steps + 1 > _BR_CAP:
        raise _Refused("ComputationError")
    pts, log_s, prev = [], 0.0, None
    for step in range(steps + 1):
        t = x_mul(dt, u64_as_f64(step))
        c = conc(t)
        rate = cr_ln(_rs_kill(c, mic, kill))
        if prev is not None:
            log_s = x_add(log_s, x_mul(x_mul(0.5, dt), x_add(prev, rate)))
        prev = rate
        pts.append((t, c, cr_exp(log_s)))
    return pts


def _br_run(name, a, steps):
    if name == "iv_time_kill":
        dose, v_d, k_e, mic, kill, dt = a
        _pos(*a)
        return _br_time_kill(dt, steps, mic, kill, lambda t: _pk_eval("iv_bolus_concentration", [dose, v_d, k_e, t]))
    dose, f, v_d, k_a, k_e, mic, kill, dt = a
    _pos(*a)
    return _br_time_kill(dt, steps, mic, kill,
                         lambda t: _pk_eval("oral_concentration", [dose, f, v_d, k_a, k_e, t]))


def _br_orders(conv):
    """conv: {steps: (the problem's six inputs, the last point (t, S))}. The trapezoid's observed order against the exact
    log-survival integral."""
    steps = sorted(conv)
    errs = []
    for s in steps:
        a, (t_end, surv) = conv[s]
        dose, v_d, k_e, mic, k = (Decimal(x) for x in a[:5])
        with localcontext() as c:
            c.prec = 50
            exact = -k * (dose / v_d / (mic * k_e) * (1 - (-k_e * Decimal(t_end)).exp()) - Decimal(t_end))
            errs.append(abs(Decimal(surv).ln() - exact))
    orders = [math.log2(float(x / y)) for x, y in zip(errs, errs[1:])]
    lo, hi = BR_ORDER
    ok = len(steps) == 5 and all(lo <= o <= hi for o in orders[1:])
    print(f"  bridge: iv_time_kill's trapezoid at steps {steps[0] if steps else '-'} … {steps[-1] if steps else '-'}: "
          f"log-survival errors {float(errs[0]) if errs else 0:.2e} … {float(errs[-1]) if errs else 0:.2e}, orders "
          f"{', '.join(f'{o:.3f}' for o in orders)} (bound {lo}–{hi} past the first){'' if ok else ' — FAILED'}")
    return 0 if ok else 1


def _br_same(o, w):
    """An output token against an expected value: `n:` for None, else an f64 bit-identical (or both NaN); a token of
    the wrong kind is a disagreement, not an exception."""
    if isinstance(w, str):
        return o == w
    return o.startswith("f:") and len(o) == 18 and same_f(o, w)


def check_bridge_kimiya(root, rows):
    """bridge_kimiya.tsv (M7 part 2): the four kimiya bridges against this file's own kimiya 1.2.0."""
    _BR_GAS[:] = [_br_kimiya_gas(root)]
    bad = 0
    for fn, cls, ins, outs in rows:
        try:
            ok = len(outs) == 1 and _br_same(outs[0], _br_eval(fn.split("::", 1)[1], [fbits(tok_f(x)) for x in ins]))
        except _Refused as e:
            ok = outs == [f"E:{e.variant}"]
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED bridge_kimiya: {fn} {' '.join(ins)[:100]} -> {' '.join(outs)[:80]}")
    return bad


def check_bridge(root, rows):
    structs = module_structs(root, "bridge")
    stages = module_enums(root, "biofilm")["BiofilmStage"]
    tables = _br_tables(root)
    notes = _golden_notes(root, "bridge")
    conv = {}
    bad = 0
    for fn, cls, ins, outs in rows:
        name = fn.split("::", 1)[1] if fn.startswith("bridge::") else None
        try:
            if fn.startswith("serde_json::"):
                ok = _f64_struct_json(fn, ins, outs, structs, notes)
            elif name in tables:
                v = ins[0].split(".", 1)[1]
                ok = ins[0].startswith("e:BiofilmStage.") and v in stages and len(outs) == 1 and \
                    _br_same(outs[0], tables[name][v])
            elif name == "biofilm_kill_curve":
                c, mic, k = (fbits(tok_f(x)) for x in ins[:3])
                mult = tables["biofilm_mic_multiplier"][ins[3].split(".", 1)[1]]
                ok = len(outs) == 1 and _br_same(outs[0], _rs_kill(c, x_mul(mic, mult), k))
            elif name == "multi_dose_concentration":
                a = [fbits(tok_f(x)) for x in ins[:4]] + [fbits(tok_f(ins[5]))]
                ok = len(outs) == 1 and _br_same(outs[0], _br_multi(a, int(ins[4][2:])))
            elif name in ("iv_time_kill", "oral_time_kill"):
                a = [fbits(tok_f(x)) for x in ins[:-1]]
                steps = int(ins[-1][2:])
                pts = _br_run(name, a, steps)
                want = [f"v:{len(pts)}"] + [x for pt in pts for x in pt]
                ok = len(outs) == len(want) and outs[0] == want[0] and all(
                    _br_same(o, w) for o, w in zip(outs[1:], want[1:]))
                if ok and "convergence" in notes.get((fn, " ".join(ins)), ""):
                    conv[steps] = (a, pts[-1][::2])
            else:
                want = _br_eval(name, [fbits(tok_f(x)) for x in ins])
                ok = len(outs) == 1 and _br_same(outs[0], want)
        except _Refused as e:
            ok = outs == [f"E:{e.variant}"]
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED bridge: {fn} {' '.join(ins)[:100]} -> {' '.join(outs)[:80]}")
    d = cyr_items(root / "src" / "bridge_data.cyr")
    for fn, var in (("biofilm_stage_growth_modifier", "_JVN_BIOFILM_STAGE_GROWTH_MODIFIER"),
                    ("biofilm_mic_multiplier", "_JVN_BIOFILM_MIC_MULTIPLIER")):
        cells = d.get(var, [])
        if len(tables[fn]) != len(stages) or [tobits(cyr_num(x)) for x in cells] != \
                [tobits(tables[fn][v]) for v in stages]:
            bad += 1
            print(f"  bridge_data.cyr: {var}")
    for struct, fields in structs.items():
        var = "_JVN_" + "".join(("_" + ch if ch.isupper() and k else ch.upper()) for k, ch in enumerate(struct)) + \
            "_FIELDS"
        names = bytes(int(b) for b in d.get(var, [])).split(b"\0")[:-1]
        if [n.decode() for n in names] != [f for f, _ in fields]:
            bad += 1
            print(f"  bridge_data.cyr: {var}")
    return bad + _br_orders(conv)


def main(argv):
    root = Path(argv[1] if len(argv) > 1 else ".").resolve()
    gold = root / "tests" / "golden"
    stray = sorted(p.name for p in gold.glob("*.cr.tsv"))
    if stray:                                  # ADR 006: the golden values are the accurate ones; nothing corrects them
        print("validate: correction files must not exist:", ", ".join(stray))
        return 1
    modules = [l.strip() for l in (gold / "modules.txt").read_text().splitlines() if l.strip() and l[0] != "#"]
    unlisted = sorted(p.stem for p in gold.glob("*.tsv") if p.stem not in modules)
    if unlisted:                               # a golden file the list leaves out would never be checked
        print("validate: golden files missing from modules.txt:", ", ".join(unlisted))
        return 1
    total_bad = 0
    for name in modules:
        rows = g.read_rows((gold / f"{name}.tsv").read_text(encoding="utf-8"))
        tally = {}
        for fn, cls, ins, outs in rows:
            want_cls = CLASS.get(fn)
            ok = want_cls == cls
            if ok and name == "math":
                try:
                    ok = check_math_row(fn, ins, outs)
                except ArithmeticError as exc:
                    ok = False
                    print(f"  {fn}({' '.join(ins)}): {exc}")
            t = tally.setdefault((fn, cls), [0, 0])
            t[0 if ok else 1] += 1
            if not ok and t[1] <= 3:
                print(f"  FAILED {name}: {fn} [{cls}, expected {want_cls}] {' '.join(ins)} -> {' '.join(outs)}")
        bad = sum(v[1] for v in tally.values())
        if name == "constants":
            bad += check_constants(root, rows)
        if name == "genetics_tables":
            bad += check_genetics_tables(root, rows)
        if name == "error":
            bad += check_error(root, rows)
        if name == "rng":
            bad += check_rng(root, rows)
        if name == "numerics":
            bad += check_numerics(rows)
        if name == "growth":
            bad += check_growth(root, rows)
        if name == "biofilm":
            bad += check_biofilm(root, rows)
        if name == "taxonomy":
            bad += check_taxonomy(root, rows)
        if name == "lp":
            bad += check_lp(rows)
        if name == "metabolism":
            bad += check_metabolism(root, rows)
        if name == "genetics":
            bad += check_genetics(root, rows)
        if name == "epidemiology":
            bad += check_epidemiology(root, rows)
        if name == "pharmacokinetics":
            bad += check_pharmacokinetics(root, rows)
        if name == "resistance":
            bad += check_resistance(root, rows)
        if name == "stochastic":
            bad += check_stochastic(root, rows)
        if name == "bridge":
            bad += check_bridge(root, rows)
        if name == "bridge_kimiya":
            bad += check_bridge_kimiya(root, rows)
        if name in closed_forms.MODULES:
            print(f"  {name}: closed forms against their exact formulas (ADR 006, c = e / (1 + κ + A)):")
            bad += closed_forms.check(name, rows)
        if name == "json":
            n_json, b_json, lim = check_json.check(root, gold / "json.tsv")
            bad += b_json
            print(f"  json: {n_json} rows against model 2; {lim} rows the port reads otherwise (ADR 007's reader "
                  "limits), each named in its note")
        total_bad += bad
        print(f"{name}: {len(rows)} rows, {len(rows) - sum(v[1] for v in tally.values())} agree, {bad} disagree")
        for (fn, cls), (ok, ko) in sorted(tally.items()):
            print(f"    {fn:22} {cls}  {ok:6} ok  {ko:4} failed")
    total_bad += check_data_files(root)
    print("validate: " + ("every row agrees with the independent model" if not total_bad else
                          f"{total_bad} disagreement(s)"))
    return 1 if total_bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
