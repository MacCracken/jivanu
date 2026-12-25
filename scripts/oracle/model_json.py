"""Model 1 of serde_json 1.0.154's text and reading decisions, for tests/golden/json.tsv (ADR 007; M1 part 3).

After rasayan's scripts/oracle/validate.py models (`json_f64`, `read_model`), which its M0 probe 11 checked against
serde_json itself while rasayan's Rust ran. No Rust is run here (ADR 004). validate.py checks every row against a
second, independent model (check_json.py: exact fractions and a hand-written RFC 8259 parser, none of what this file
uses).

Writing: an f64 is Python's `repr` digits (David Gay's dtoa: the shortest that read back, the closest to the exact
value, an exact tie to the even digit, as serde_json's zmij), positional while the decimal exponent k of the first
digit is in −5..=15 with `.0` on an integer, else `d.ddde±k`, and `null` for NaN and ±inf; a string is
`json.dumps(ensure_ascii=False)`, which escapes exactly what serde_json escapes (`"`, `\\`, the bytes below 0x20 with
`\\b \\t \\n \\f \\r` or lowercase `\\u00xx`); integers in decimal; a Vec as `[a,b]`; a newtype enum variant as
`{"Name":value}`.

Reading (serde's derive rules on Python's strict `json` parse): an f64 takes a finite number (an integer converts
correctly rounded; `-0` is −0.0); an integer reader takes a JSON integer in range (`-0` is a float to serde_json, so
refused); a bool `true` / `false`; a String valid UTF-8 (a lone surrogate escape refuses); a Vec an array whose every
element reads; a JivanuError an object of exactly one key, one of the four variant names, whose value is a String.
Invalid UTF-8 inside a string survives the decode (surrogateescape) and refuses only where a string is read.

The port's view (bayan 1.11.7's tree under the same rules, ADR 007's reader limits): a string that is not UTF-8, or has
a lone surrogate escape, refuses the document wherever it stands, where serde_json refuses it only in a field it reads.
(Nesting past 512 levels is the third limit; no document here nests so deep, and tests/growth.tcyr holds it.) A
JivanuError reader also takes the port's own three variants (ADR 005 row 11), which serde_json refuses. `read(…,
port=True)` gives the port's outcome; a row where it differs from serde_json's is an accepted divergence whose note
names the port's tokens.
"""
import json
import math
import struct

M64 = (1 << 64) - 1
VARIANTS = ["InvalidConcentration", "InvalidRate", "SimulationFailed", "ComputationError"]
PORT_VARIANTS = ["BufferTooSmall", "OutOfMemory", "Deserialize"]   # ADR 005 rows 1 and 11: the port's own codes
REFUSED = "E:Deserialize"


def bits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


# ── writing ──

def shortest(x):
    """(digits, k) of |x| > 0: the shortest round-trip digits (no leading or trailing zeros) and the decimal exponent
    of the first one, from repr."""
    r = repr(abs(x))
    m, _, e = r.partition("e")
    e = int(e) if e else 0
    ip, _, fp = m.partition(".")
    if fp == "0":
        fp = ""
    ip = ip.lstrip("0")
    if ip:
        return (ip + fp).rstrip("0"), e + len(ip) - 1
    lead = len(fp) - len(fp.lstrip("0"))
    return fp.lstrip("0").rstrip("0"), e - lead - 1


def positional(d, k):
    if k >= len(d) - 1:
        return d + "0" * (k - len(d) + 1) + ".0"
    if k >= 0:
        return d[: k + 1] + "." + d[k + 1:]
    return "0." + "0" * (-k - 1) + d


def json_f64(x):
    if math.isnan(x) or math.isinf(x):
        return "null"
    sign = "-" if math.copysign(1.0, x) < 0 else ""
    if x == 0:
        return sign + "0.0"
    d, k = shortest(x)
    if -5 <= k <= 15:
        return sign + positional(d, k)
    mant = d[0] + ("." + d[1:] if len(d) > 1 else "")
    return f"{sign}{mant}e{'+' if k > 0 else '-'}{abs(k)}"


def json_str(text):
    return json.dumps(text, ensure_ascii=False)


def json_u64(n):
    return str(n & M64)


def json_i64(n):
    return str(n)


def json_bool(b):
    return "true" if b else "false"


def json_array(texts):
    return "[" + ",".join(texts) + "]"


def json_error(variant, message):
    return "{" + json_str(variant) + ":" + json_str(message) + "}"


# ── reading ──

class NegZero(int):
    """The integer token `-0`: serde_json reads it as the float −0.0."""


class Obj:
    """A JSON object's members, in order, duplicates kept."""

    def __init__(self, pairs):
        self.pairs = pairs


def _parse(doc, port):
    def bad_constant(name):
        raise ValueError(f"{name} is no JSON number")

    def parse_int(t):
        return NegZero(0) if t == "-0" else int(t)

    text = doc.decode("utf-8", "surrogateescape")
    v = json.loads(text, parse_constant=bad_constant, parse_int=parse_int, object_pairs_hook=Obj)
    if port and not all(utf8_ok(t) for t in _strings(v)):
        raise ValueError("bayan: a string that is not UTF-8")
    return v


def _strings(v):
    """Every string of a parsed document, keys included."""
    if isinstance(v, str):
        yield v
    elif isinstance(v, list):
        for x in v:
            yield from _strings(x)
    elif isinstance(v, Obj):
        for k, x in v.pairs:
            yield k
            yield from _strings(x)


def utf8_ok(t):
    try:
        t.encode("utf-8")
        return True
    except UnicodeEncodeError:
        return False


def as_f64(v):
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise ValueError("not a number")
    if isinstance(v, NegZero):
        return -0.0
    try:
        x = float(v)
    except OverflowError:                      # an integer past f64's range: serde_json reads it as ±inf, refused
        raise ValueError("number out of range") from None
    if math.isinf(x):
        raise ValueError("number out of range")
    return x


def as_int(v, lo, hi):
    if isinstance(v, bool) or not isinstance(v, int) or isinstance(v, NegZero):
        raise ValueError("not an integer")
    if not lo <= v <= hi:
        raise ValueError("out of range")
    return v


def as_str(v):
    if not isinstance(v, str) or not utf8_ok(v):
        raise ValueError("not a valid string")
    return v


def f_tok(x):
    return f"f:{bits(x):016x}"


def s_tok(raw):
    return "s:" + "".join(chr(c) if 0x21 <= c <= 0x7E and c != 0x25 else f"%{c:02X}" for c in raw)


READERS = ("f64", "u64", "i64", "bool", "String", "Vec<f64>", "Vec<u64>", "JivanuError")


def _read(ty, v, port):
    if ty == "f64":
        return [f_tok(as_f64(v))]
    if ty == "u64":
        return [f"i:{as_int(v, 0, M64)}"]
    if ty == "i64":
        return [f"i:{as_int(v, -(1 << 63), (1 << 63) - 1)}"]
    if ty == "bool":
        if not isinstance(v, bool):
            raise ValueError("not a bool")
        return [f"i:{1 if v else 0}"]
    if ty == "String":
        return [s_tok(as_str(v).encode("utf-8"))]
    if ty in ("Vec<f64>", "Vec<u64>"):
        if not isinstance(v, list):
            raise ValueError("not a sequence")
        el = ty[4:-1]
        return [f"v:{len(v)}"] + [t for x in v for t in _read(el, x, port)]
    if ty == "JivanuError":
        if not isinstance(v, Obj) or len(v.pairs) != 1:
            raise ValueError("not one variant")
        key, val = v.pairs[0]
        if key not in VARIANTS + (PORT_VARIANTS if port else []):
            raise ValueError("unknown variant")
        as_str(val)
        return [f"e:JivanuError.{key}"]
    raise KeyError(ty)


def read(ty, doc, port=False):
    """The output tokens of reading document bytes `doc` as `ty`: serde_json's decision, or with `port` the port's
    (bayan's tree under serde's rules)."""
    try:
        return _read(ty, _parse(doc, port), port)
    except (ValueError, RecursionError):
        return [REFUSED]


def read_unit(enum, names, doc, port=False):
    """A unit enum variant read by serde's rules: the name as a string, or an object of that one key with `null` (the
    map form). The output token `e:<enum>.<Variant>`, or E:Deserialize."""
    try:
        v = _parse(doc, port)
        if isinstance(v, Obj):
            if len(v.pairs) != 1 or v.pairs[0][1] is not None:
                raise ValueError("not a unit variant")
            v = v.pairs[0][0]
        if not isinstance(v, str) or v not in names:
            raise ValueError("unknown variant")
        return [f"e:{enum}.{v}"]
    except (ValueError, RecursionError):
        return [REFUSED]


def json_struct(fields, values):
    """A struct as serde_json writes it: `{"name":value,…}` in declaration order; fields [(name, kind)] (kinds as
    json_value takes them; an enum value is the variant's name)."""
    return json_value(("struct", None, fields), values)


def read_struct(fields, doc, port=False):
    """A struct read by serde's derive rules: an object by field name (unknown fields skipped, a repeated known field
    or a key that is not UTF-8 refused, every field required) or an array of exactly its field count. The fields'
    tokens in declaration order, or E:Deserialize."""
    return read_kind(("struct", None, fields), doc, port)


# ── kinds (M2's structs; M3's nested ones: metabolism's Reaction, MetabolicNetwork, FbaResult) ──
# A kind is "f64", "u64", "i64" (M6), "bool", "String", ("vec", kind) (a Rust Vec), ("tuple", [kind, …]), ("struct", Name,
# [(field, kind), …]), ("enum", Enum, names) (a unit enum; its value is the variant's name), or "matrix": a
# Vec<Vec<f64>> that the port reads only when every row has the same length (ADR 005 row 14: its stoichiometric matrix
# is one row-major buffer). A value's tokens: an f64 `f:`, a u64 or bool `i:`, a String `s:`, a Vec `v:len` then its
# elements', a tuple or struct its elements' in order, an enum `e:<Enum>.<Variant>`.

def json_value(kind, x):
    """The text serde_json writes for value x of `kind`."""
    if kind == "f64":
        return json_f64(x)
    if kind == "u64":
        return json_u64(x)
    if kind == "i64":
        return json_i64(x)
    if kind == "bool":
        return json_bool(x)
    if kind == "String":
        return json_str(x)
    if kind == "matrix":
        return json_array([json_value(("vec", "f64"), r) for r in x])
    tag = kind[0]
    if tag == "vec":
        return json_array([json_value(kind[1], e) for e in x])
    if tag == "tuple":
        return json_array([json_value(k, e) for k, e in zip(kind[1], x)])
    if tag == "struct":
        return "{" + ",".join(json_str(f) + ":" + json_value(k, e) for (f, k), e in zip(kind[2], x)) + "}"
    if tag == "enum":
        return json_str(x)
    raise KeyError(kind)


def read_kind(kind, doc, port=False):
    """The tokens of reading document bytes `doc` as `kind` by serde's derive rules, or E:Deserialize. With `port`
    True the port's outcome (bayan's limits and its representation's, ADR 005 row 14); with "bayan" bayan's limits only
    (so a caller can tell which of the two a divergence comes from)."""
    try:
        return _read_kind(kind, _parse(doc, port), port)
    except (ValueError, RecursionError):
        return [REFUSED]


def _read_kind(kind, v, port):
    if kind == "matrix":
        if not isinstance(v, list):
            raise ValueError("not a sequence")
        out = [f"v:{len(v)}"]
        for r in v:
            out += _read_kind(("vec", "f64"), r, port)
        if port is True and len({len(r) for r in v}) > 1:
            raise ValueError("ADR 005 row 14: a ragged matrix")
        return out
    if not isinstance(kind, tuple):
        return _read(kind, v, port)
    tag = kind[0]
    if tag == "vec":
        if not isinstance(v, list):
            raise ValueError("not a sequence")
        return [f"v:{len(v)}"] + [t for e in v for t in _read_kind(kind[1], e, port)]
    if tag == "tuple":
        if not isinstance(v, list) or len(v) != len(kind[1]):
            raise ValueError("not a tuple of its length")
        return [t for k, e in zip(kind[1], v) for t in _read_kind(k, e, port)]
    if tag == "struct":
        fields = kind[2]
        names = [f for f, _ in fields]
        if isinstance(v, Obj):
            got = {}
            for k, val in v.pairs:
                if not utf8_ok(k):
                    raise ValueError("key not UTF-8")
                if k in names:
                    if k in got:
                        raise ValueError(f"duplicate field {k}")
                    got[k] = val
            if set(got) != set(names):
                raise ValueError("missing field")
            vals = [got[f] for f in names]
        elif isinstance(v, list) and len(v) == len(fields):
            vals = v
        else:
            raise ValueError("not a struct")
        return [t for (_, k), x in zip(fields, vals) for t in _read_kind(k, x, port)]
    if tag == "enum":
        _, enum, names = kind
        if isinstance(v, Obj):
            if len(v.pairs) != 1 or v.pairs[0][1] is not None:
                raise ValueError("not a unit variant")
            v = v.pairs[0][0]
        if not isinstance(v, str) or v not in names:
            raise ValueError("unknown variant")
        return [f"e:{enum}.{v}"]
    raise KeyError(kind)
