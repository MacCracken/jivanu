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
It also fixes each function's class (a row's class may not be widened). Exit status 1 on any disagreement."""
import math
import struct
import sys
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import check_json  # noqa: E402  (model 2 of serde_json; see its docstring)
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
CLASS.update({f"serde_json::{op}<{ty}>": "A" for op in ("to_string", "from_slice")
              for ty in ("f64", "String", "u64", "i64", "bool", "Vec<f64>", "Vec<u64>", "JivanuError")})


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
    """jivanu 1.1.0's const/static items, read independently of rustsrc.py: (module::NAME, type, literal text)."""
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
    """{fn-or-method: {key: value text}} and the enums' variant lists, from a line-by-line pass over genetics.rs
    (rustsrc.py reads blocks with regular expressions; this tracks the current item and its pending match arms)."""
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
            hit = arms.get(ch.upper())
            ok = outs == (["e:AminoAcid." + hit.removeprefix("Ok(Self::").rstrip(")")] if hit else ["E:ComputationError"])
        else:
            ok = False
        if not ok:
            print(f"  FAILED genetics_tables: {fn} {' '.join(ins)} -> {' '.join(outs)}")
            bad += 1
    return bad


# ── the committed data files: every literal against the spec ────────────────────────────────────────────────────

def cyr_items(path):
    """{name: value} for every `const NAME = v;` and every `var NAME: T[N] = { … };` (a list) of a generated file."""
    items, cur = {}, None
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
        if l.startswith("const "):
            name, value = l[6:].rstrip(";").split(" = ")
            items[name] = value
        elif l.startswith("var ") and l.endswith("= {"):
            cur = (l[4:].split(":")[0], [])
    return items


def cyr_num(text):
    return float(text) if "." in text else int(text)


def cstr_at(items, var, k):
    data, off = items[var + "_BYTES"], int(items[var + "_OFF"][k])
    end = data.index("0", off)
    return bytes(int(b) for b in data[off:end]).decode()


def check_data_files(root):
    bad = []
    c = cyr_items(root / "src" / "constants.cyr")
    found, _ = spec_consts(root)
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
    for b in bad:
        print("  FAILED data file:", b)
    print(f"data files: src/constants.cyr ({len(c)} consts), src/genetics_data.cyr ({len(d)} items): "
          f"{len(bad)} disagree")
    return len(bad)


def check_error(root, rows):
    """error.rs re-read: the variant order, the validators' rules and trajectory_capacity's ceiling, from the text."""
    text = (root / "rust-old" / "src" / "error.rs").read_text(encoding="utf-8").split("#[cfg(test)]")[0]
    enum = text[text.index("pub enum JivanuError"):].split("\n}")[0]
    names = [l.strip().split("(")[0] for l in enum.splitlines() if l.strip().endswith("(String),")]
    ceiling = (2 ** 63 - 1) // 64 if "isize::MAX as usize / 64" in text else None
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

class _Rng:
    """rng.rs again, written apart from model_rng.py: exact integers for the LCG, the decimal model's ln / exp / sqrt."""

    def __init__(self, seed, mult):
        self.s, self.mult = (seed + 1) % 2 ** 64, mult

    def uniform(self):
        self.s = (self.s * self.mult + 1) % 2 ** 64
        return float(Fraction(self.s >> 33, 2 ** 31))

    def draw(self, lam):
        if lam < 30.0:
            limit, k, p = cr_exp(-lam), 0, 1.0
            while True:
                k += 1
                p = p * self.uniform()
                if p <= limit:
                    return max(k - 1, 0)
        sl = cr_sqrt(lam)
        ll = cr_ln(lam)
        b = 0.931 + 2.53 * sl
        a = -0.059 + 0.02483 * b
        lia = cr_ln(1.1239 + 1.1328 / (b - 3.4))
        vr = 0.9277 - 3.6224 / (b - 2.0)
        while True:
            u = self.uniform() - 0.5
            v = self.uniform()
            us = 0.5 - abs(u)
            k = float(math.floor((2.0 * a / us + b) * u + lam + 0.43))
            if us >= 0.07 and v <= vr:
                return int(k) if k >= 0 else 0
            if k < 0.0 or (us < 0.013 and v > us):
                continue
            if cr_ln(v) + lia - cr_ln(a / (us * us) + b) <= -lam + k * ll - _ln_fact(k):
                return int(k) if k >= 0 else 0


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


def check_rng(root, rows):
    text = (root / "rust-old" / "src" / "rng.rs").read_text(encoding="utf-8")
    mult = int(text.split("const LCG_MULTIPLIER: u64 = ")[1].split(";")[0].replace("_", ""))
    bad = 0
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
        else:
            ok = False
        if not ok:
            print(f"  FAILED rng: {fn} {' '.join(ins)}")
            bad += 1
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
