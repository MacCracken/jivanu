"""Correctly rounded binary64 primitives from the system MPFR library: gen.py's reference (ADR 006).

    python3 -I -B scripts/oracle/mpfr.py          # the self-checks

Each primitive returns the IEEE-754 binary64 round-to-nearest-even value of the exact mathematical result: MPFR at 53
bits with binary64's exponent range (emin = -1073, emax = 1024) and `mpfr_subnormalize`, so subnormal results,
overflow to infinity and exact ties (pow(3·2^-215, 5)) round exactly as IEEE round-to-nearest does. Special values
follow ISO C99 Annex F, as glibc's do (pow(-1, ±inf) = 1, pow(x, ±0) = 1, expm1(-inf) = -1, log1p(-1) = -inf), and a
signaling NaN operand of pow gives a quiet NaN ahead of those rules, as glibc's pow and IEEE 754-2019 do (jivanu 2.0.3:
MPFR has no signaling NaN, so pow tests its operands' bits).

The binding is rasayan's scripts/oracle/mpfr_ref.py (ushma's, kimiya's originally), extended to every primitive
jivanu's spec calls (port plan §7.1): exp, expm1, log (`ln`), log1p (`ln_1p`), pow (`powf`), sqrt, and log10 (kimiya
1.2.0's `ph_from_h_concentration`, `[lib.kimiya]`). No Python package is needed: MPFR (libmpfr.so.6) through ctypes.
validate.py checks every row against an independent model on Python's decimal module (libmpdec), not on MPFR.
"""
import ctypes
import ctypes.util
import math
import struct
import sys

_lib = ctypes.util.find_library("mpfr") or "libmpfr.so.6"
_m = ctypes.CDLL(_lib)

# mpfr_t on LP64: _mpfr_prec (long), _mpfr_sign (int, padded), _mpfr_exp (long), _mpfr_d (limb *).
_MPFR_T = ctypes.c_byte * 32
_RNDN = 0
_P = ctypes.c_void_p

_m.mpfr_get_version.restype = ctypes.c_char_p
_m.mpfr_set_emin.argtypes = [ctypes.c_long]
_m.mpfr_set_emax.argtypes = [ctypes.c_long]
_m.mpfr_init2.argtypes = [_P, ctypes.c_long]
_m.mpfr_set_d.argtypes = [_P, ctypes.c_double, ctypes.c_int]
_m.mpfr_get_d.argtypes = [_P, ctypes.c_int]
_m.mpfr_get_d.restype = ctypes.c_double
_m.mpfr_subnormalize.argtypes = [_P, ctypes.c_int, ctypes.c_int]

_UNARY = ("exp", "expm1", "log", "log1p", "log10", "sqrt")
_BINARY = ("pow",)
for _name in _UNARY:
    getattr(_m, "mpfr_" + _name).argtypes = [_P, _P, ctypes.c_int]
for _name in _BINARY:
    getattr(_m, "mpfr_" + _name).argtypes = [_P, _P, _P, ctypes.c_int]

_m.mpfr_set_emin(-1073)
_m.mpfr_set_emax(1024)
_a = _MPFR_T()
_b = _MPFR_T()
_r = _MPFR_T()
for _v in (_a, _b, _r):
    _m.mpfr_init2(ctypes.byref(_v), 53)

VERSION = _m.mpfr_get_version().decode()


def bits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def from_bits(b):
    return struct.unpack("<d", struct.pack("<Q", b))[0]


def _finish(t):
    t = _m.mpfr_subnormalize(ctypes.byref(_r), t, _RNDN)
    return _m.mpfr_get_d(ctypes.byref(_r), _RNDN)


def cr(name, x):
    """The correctly rounded binary64 value of the unary MPFR function `name` at x (a float)."""
    if name not in _UNARY:
        raise ValueError(name)
    _m.mpfr_set_d(ctypes.byref(_a), x, _RNDN)
    t = getattr(_m, "mpfr_" + name)(ctypes.byref(_r), ctypes.byref(_a), _RNDN)
    return _finish(t)


def cr2(name, x, y):
    """The correctly rounded binary64 value of the binary MPFR function `name` (pow)."""
    if name not in _BINARY:
        raise ValueError(name)
    _m.mpfr_set_d(ctypes.byref(_a), x, _RNDN)
    _m.mpfr_set_d(ctypes.byref(_b), y, _RNDN)
    t = getattr(_m, "mpfr_" + name)(ctypes.byref(_r), ctypes.byref(_a), ctypes.byref(_b), _RNDN)
    return _finish(t)


def exp(x): return cr("exp", x)
def expm1(x): return cr("expm1", x)
def log(x): return cr("log", x)
def log1p(x): return cr("log1p", x)
def log10(x): return cr("log10", x)
def sqrt(x): return cr("sqrt", x)


def _snan(x):
    """Whether x is a signaling NaN: exponent all ones, mantissa nonzero, its quiet bit (2^51) clear."""
    b = bits(x) & 0x7FFFFFFFFFFFFFFF
    return 0x7FF0000000000000 < b < 0x7FF8000000000000


def pow(x, y):
    """RN(x^y). A signaling NaN operand gives a quiet NaN (IEEE 754-2019 §6.2) before C99's pow(x, ±0) = 1 and
    pow(+1, y) = 1, which §9.2.1 gives for a quiet NaN only; glibc's pow, which Rust's powf calls, does the same, and
    so do kimiya 2.0.2's _km_cr_pow and jivanu's copy of it (src/mathx.cyr)."""
    if _snan(x) or _snan(y):
        return math.nan
    return cr2("pow", x, y)


def self_checks():
    # Exact ties, rounded to even.
    assert bits(pow(3 * 2.0 ** -215, 5)) == 122
    assert bits(pow(9 * 2.0 ** -430, 2.5)) == 122
    assert pow(0.5, 1075) == 0.0 and bits(pow(0.5, 1074)) == 1
    # Subnormal and overflow ends.
    assert bits(exp(-745.1332191019411)) == 1 and exp(-745.2) == 0.0
    assert exp(709.78) < math.inf and exp(709.8) == math.inf
    # Signed zeros and specials.
    assert bits(expm1(-0.0)) == bits(-0.0) and bits(log(1.0)) == 0 and math.isnan(log(-1.0))
    assert log(0.0) == -math.inf and exp(-math.inf) == 0.0 and expm1(-math.inf) == -1.0
    assert expm1(math.inf) == math.inf and math.isnan(expm1(math.nan)) and log(math.inf) == math.inf
    assert bits(log1p(-0.0)) == bits(-0.0) and log1p(-1.0) == -math.inf and math.isnan(log1p(-2.0))
    assert log1p(math.inf) == math.inf and bits(sqrt(-0.0)) == bits(-0.0) and math.isnan(sqrt(-1.0))
    # expm1 and log1p of a tiny x are x, down to the subnormals.
    for x in (5e-324, -5e-324, 2.0 ** -60, -(2.0 ** -60), 2.2250738585072014e-308):
        assert bits(expm1(x)) == bits(x), x
        assert bits(log1p(x)) == bits(x), x
    # C99 Annex F special cases of pow.
    assert pow(-1.0, math.inf) == 1.0 and pow(-1.0, from_bits(0x7FEFFFFFFFFFFFFF)) == 1.0
    assert pow(math.nan, 0.0) == 1.0 and pow(1.0, math.nan) == 1.0 and pow(2.0, 0.5) == math.sqrt(2.0)
    snan = from_bits(0x7FF0000000000001)
    assert bits(snan) == 0x7FF0000000000001, "this Python quiets a signaling NaN in a float"
    assert math.isnan(pow(snan, 0.0)) and math.isnan(pow(snan, -0.0)) and math.isnan(pow(1.0, snan))
    assert bits(pow(-0.0, 3.0)) == bits(-0.0) and pow(-0.0, -1.0) == -math.inf and math.isnan(pow(-1.0, 0.5))
    # sqrt is IEEE's correctly rounded square root, as math.sqrt; pow(x, 0.5) agrees with it.
    for x in (3.0, 10.0, 1e-300, 5e-324, 1.7976931348623157e308, 30.0, 1e12):
        assert sqrt(x) == math.sqrt(x) == pow(x, 0.5), x
    # log10 of an exact power of ten is exact; 10^k through pow is the double Python's parser reads for `1ek`.
    for k in range(-323, 309):
        assert log10(float(f"1e{k}")) == float(k) or k < -307, k
        assert bits(pow(10.0, float(k))) == bits(float(f"1e{k}")), k
    # Known correctly rounded values, as literals (Python's parser is correctly rounded): no host libm is consulted,
    # so the checks, like the corpus, give the same answer on every machine.
    assert exp(1.0) == 2.718281828459045 and log(10.0) == 2.302585092994046 and log(2.0) == 0.6931471805599453


if __name__ == "__main__":
    self_checks()
    print(f"mpfr.py: self-checks pass (MPFR {VERSION})")
    sys.exit(0)
