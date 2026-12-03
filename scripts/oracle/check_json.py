"""Model 2 of serde_json 1.0.154, for validate.py's check of tests/golden/json.tsv (ADR 004: two implementations agree
on every row; M1 part 3).

Independent of model_json.py (the emitter's model): nothing here calls `repr`, `float()` on decimal text, or Python's
`json` module.
- An f64's text: the shortest digits found by exact search — for n = 1, 2, …, the two n-significant-digit decimals
  either side of the exact value (Fraction), kept when they fall inside the double's rounding interval (the
  midpoints to its neighbours, a midpoint itself inside when the significand is even, as a correctly rounded parse
  ties to even); the closer wins, an exact tie to the even digit (serde_json's zmij). Then serde_json's form.
- A string's text: a byte-level escaper (the bytes below 0x20, `"` and `\\`; everything else raw).
- Reading: a hand-written RFC 8259 parser over the bytes (strict grammar, escapes and surrogate pairs decoded, a raw
  control byte refused, a lone surrogate or invalid UTF-8 marked on the string), numbers kept exact and rounded to
  binary64 here (nearest, ties to even, with subnormals and overflow), then serde's derive rules by type.
- The port's view from the same parse: bayan's ADR 007 limits (an integer literal outside i64 anywhere, or a key
  repeated in any object, refuses the document; an integer `-0` is +0) and ADR 005 row 11 (a JivanuError reader also takes the port's own three variant
  names). A golden row's note names the port's tokens, and which ADR, exactly where that view differs.
- Nested types (M3, metabolism's Reaction and MetabolicNetwork): read by their Rust type text (`Vec<(String, f64)>`),
  parsed here, with a struct's fields from the caller's reading of the source; the port reads a `Vec<Vec<f64>>` only
  when its rows have one length (ADR 005 row 14: one row-major buffer; row 16 for resistance's CheckerboardResult,
  whose `DrugInteraction` field is read as a unit enum from the caller's `enums`).
"""
import math
import re
import struct
from fractions import Fraction

import spec  # the spec's facts (spec_facts.txt): error.rs's messages, read here a second way

M64 = (1 << 64) - 1
MARK = re.compile(r"\[(ADR 007 reader limit|ADR 005 row 11|ADR 005 row 14|ADR 005 row 16): the port reads ([^\]]*)\]")
OWN = {"BufferTooSmall", "OutOfMemory", "Deserialize"}   # ADR 005 row 11: the port's own codes, read by the port only


def from_bits(b):
    return struct.unpack("<d", struct.pack("<Q", b & M64))[0]


def to_bits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


# ── binary64 from an exact rational ──

def to_binary64(q, negative):
    """The bits of the binary64 nearest |q| (ties to even), with the sign `negative`; ±inf past the range."""
    sign = (1 << 63) if negative else 0
    if q == 0:
        return sign
    e = q.numerator.bit_length() - q.denominator.bit_length()
    if Fraction(2) ** e > q:
        e -= 1
    while Fraction(2) ** (e + 1) <= q:
        e += 1
    e = max(e, -1022)                          # 2^e <= q < 2^(e+1), or the subnormal scale
    scaled = q / Fraction(2) ** (e - 52)       # the significand in units of the last place
    m = scaled.numerator // scaled.denominator
    rem = scaled - m
    if rem > Fraction(1, 2) or (rem == Fraction(1, 2) and m % 2 == 1):
        m += 1
    if m == 1 << 53:
        m >>= 1
        e += 1
    if e > 1023:
        return sign | 0x7FF0000000000000
    if m < (1 << 52):                          # subnormal (or zero after rounding)
        return sign | m
    return sign | ((e + 1023) << 52) | (m - (1 << 52))


# ── writing ──

def interval(b):
    """(lo, hi, closed) of finite x > 0 with bits b: the decimals that read back to x lie strictly between the
    midpoints to its neighbours, or on one when x's significand is even."""
    x = Fraction(from_bits(b))
    prev = Fraction(from_bits(b - 1))
    nxt = Fraction(2) ** 1024 if b + 1 == 0x7FF0000000000000 else Fraction(from_bits(b + 1))
    return (prev + x) / 2, (x + nxt) / 2, b % 2 == 0


def exp10(x):
    """k with 10^k <= x < 10^(k+1), for a Fraction x > 0, exactly."""
    k = len(str(x.numerator)) - len(str(x.denominator))
    while Fraction(10) ** k > x:
        k -= 1
    while Fraction(10) ** (k + 1) <= x:
        k += 1
    return k


def shortest_exact(b):
    """(digits, k) for finite x > 0 with bits b: the shortest decimal that reads back, the closest of them, ties to
    the even digit; k the decimal exponent of the first digit."""
    x = Fraction(from_bits(b))
    lo, hi, closed = interval(b)
    k0 = exp10(x)
    for n in range(1, 18):
        q = k0 - n + 1
        unit = Fraction(10) ** q
        c0 = (x / unit).numerator // (x / unit).denominator
        found = []
        for c in (c0, c0 + 1):
            d = c * unit
            if lo < d < hi or (closed and (d == lo or d == hi)):
                found.append((abs(d - x), c % 2, c))
        if found:
            found.sort()
            if len(found) == 2 and found[0][0] == found[1][0]:
                c = found[0][2] if found[0][2] % 2 == 0 else found[1][2]
            else:
                c = found[0][2]
            digits = str(c)
            k = q + len(digits) - 1
            return digits.rstrip("0"), k
    raise AssertionError("no 17-digit decimal reads back")


def text_f64(b):
    x = from_bits(b)
    if x != x or math.isinf(x):
        return "null"
    sign = "-" if b >> 63 else ""
    if x == 0:
        return sign + "0.0"
    d, k = shortest_exact(b & ~(1 << 63))
    if -5 <= k <= 15:
        if k < 0:
            return sign + "0." + "0" * (-k - 1) + d
        whole = d[: k + 1].ljust(k + 1, "0")
        frac = d[k + 1:] or "0"
        return sign + whole + "." + frac
    mant = d[0] + ("." + d[1:] if len(d) > 1 else "")
    return f"{sign}{mant}e{'+' if k >= 0 else '-'}{abs(k)}"


SHORT = {0x22: b'\\"', 0x5C: b"\\\\", 0x08: b"\\b", 0x0C: b"\\f", 0x0A: b"\\n", 0x0D: b"\\r", 0x09: b"\\t"}


def text_str(raw):
    out = bytearray(b'"')
    for c in raw:
        if c in SHORT:
            out += SHORT[c]
        elif c < 0x20:
            out += b"\\u00" + b"0123456789abcdef"[c >> 4:(c >> 4) + 1] + b"0123456789abcdef"[c & 15:(c & 15) + 1]
        else:
            out.append(c)
    return bytes(out + b'"')


# ── reading: an RFC 8259 parser ──

class Bad(Exception):
    pass


class Num:
    def __init__(self, text):
        self.text = text
        m = re.fullmatch(r"(-?)(0|[1-9][0-9]*)(?:\.([0-9]+))?(?:[eE]([+-]?[0-9]+))?", text)
        self.negative = m.group(1) == "-"
        self.is_int = m.group(3) is None and m.group(4) is None
        frac = m.group(3) or ""
        self.exact = Fraction(int(m.group(2) + frac)) * Fraction(10) ** (int(m.group(4) or 0) - len(frac))


class Str:
    def __init__(self, raw, valid):
        self.raw = raw            # UTF-8 bytes (escapes encoded)
        self.valid = valid        # 0 for invalid UTF-8 or a lone surrogate


class Obj:
    def __init__(self, members):
        self.members = members


WS = b" \t\n\r"
HEX = b"0123456789abcdefABCDEF"


class Parser:
    def __init__(self, data):
        self.d = data
        self.i = 0
        self.ints = []            # every integer literal, read or not (bayan's view)
        self.repeated = False     # a key repeated in some object (bayan refuses the document)

    def ws(self):
        while self.i < len(self.d) and self.d[self.i] in WS:
            self.i += 1

    def peek(self):
        return self.d[self.i] if self.i < len(self.d) else None

    def eat(self, lit):
        if self.d[self.i:self.i + len(lit)] != lit:
            raise Bad(f"expected {lit!r}")
        self.i += len(lit)

    def document(self):
        self.ws()
        v = self.value(0)
        self.ws()
        if self.i != len(self.d):
            raise Bad("trailing bytes")
        return v

    def value(self, depth):
        if depth > 1000:
            raise Bad("too deep")
        c = self.peek()
        if c == 0x7B:
            return self.obj(depth)
        if c == 0x5B:
            return self.arr(depth)
        if c == 0x22:
            return self.string()
        if c == 0x74:
            self.eat(b"true")
            return True
        if c == 0x66:
            self.eat(b"false")
            return False
        if c == 0x6E:
            self.eat(b"null")
            return None
        if c is not None and (c == 0x2D or 0x30 <= c <= 0x39):
            return self.number()
        raise Bad("no value")

    def obj(self, depth):
        self.eat(b"{")
        members = []
        self.ws()
        if self.peek() == 0x7D:
            self.i += 1
            return Obj(members)
        while True:
            self.ws()
            if self.peek() != 0x22:
                raise Bad("key")
            k = self.string()
            self.ws()
            self.eat(b":")
            self.ws()
            if any(m[0].raw == k.raw for m in members):
                self.repeated = True
            members.append((k, self.value(depth + 1)))
            self.ws()
            c = self.peek()
            if c == 0x2C:
                self.i += 1
                continue
            if c == 0x7D:
                self.i += 1
                return Obj(members)
            raise Bad("object")

    def arr(self, depth):
        self.eat(b"[")
        items = []
        self.ws()
        if self.peek() == 0x5D:
            self.i += 1
            return items
        while True:
            self.ws()
            items.append(self.value(depth + 1))
            self.ws()
            c = self.peek()
            if c == 0x2C:
                self.i += 1
                continue
            if c == 0x5D:
                self.i += 1
                return items
            raise Bad("array")

    def hex4(self):
        h = self.d[self.i:self.i + 4]
        if len(h) != 4 or any(c not in HEX for c in h):
            raise Bad("\\u escape")
        self.i += 4
        return int(h, 16)

    def string(self):
        self.eat(b'"')
        out = bytearray()
        valid = 1
        while True:
            if self.i >= len(self.d):
                raise Bad("unterminated string")
            c = self.d[self.i]
            self.i += 1
            if c == 0x22:
                break
            if c < 0x20:
                raise Bad("raw control byte")
            if c != 0x5C:
                out.append(c)
                continue
            if self.i >= len(self.d):
                raise Bad("escape")
            e = self.d[self.i]
            self.i += 1
            simple = {0x22: 0x22, 0x5C: 0x5C, 0x2F: 0x2F, 0x62: 8, 0x66: 12, 0x6E: 10, 0x72: 13, 0x74: 9}
            if e in simple:
                out.append(simple[e])
                continue
            if e != 0x75:
                raise Bad("escape")
            u = self.hex4()
            if 0xD800 <= u <= 0xDBFF and self.d[self.i:self.i + 2] == b"\\u":
                save = self.i
                self.i += 2
                lo = self.hex4()
                if 0xDC00 <= lo <= 0xDFFF:
                    u = 0x10000 + ((u - 0xD800) << 10) + (lo - 0xDC00)
                else:
                    self.i = save
            if 0xD800 <= u <= 0xDFFF:
                valid = 0
                continue
            out += utf8(u)
        return Str(bytes(out), valid and utf8_valid(bytes(out)))

    def number(self):
        m = re.match(rb"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?", self.d[self.i:])
        if not m:
            raise Bad("number")
        self.i += m.end()
        n = Num(m.group(0).decode("ascii"))
        if n.is_int:
            self.ints.append(n)
        return n


def utf8(u):
    if u < 0x80:
        return bytes([u])
    if u < 0x800:
        return bytes([0xC0 | u >> 6, 0x80 | u & 63])
    if u < 0x10000:
        return bytes([0xE0 | u >> 12, 0x80 | (u >> 6) & 63, 0x80 | u & 63])
    return bytes([0xF0 | u >> 18, 0x80 | (u >> 12) & 63, 0x80 | (u >> 6) & 63, 0x80 | u & 63])


def utf8_valid(b):
    """RFC 3629 by its byte table (no overlongs, no surrogates, nothing past U+10FFFF), without Python's codec."""
    i = 0
    while i < len(b):
        c = b[i]
        if c < 0x80:
            i += 1
            continue
        if 0xC2 <= c <= 0xDF:
            need, lo, hi = 1, 0x80, 0xBF
        elif c == 0xE0:
            need, lo, hi = 2, 0xA0, 0xBF
        elif 0xE1 <= c <= 0xEC or 0xEE <= c <= 0xEF:
            need, lo, hi = 2, 0x80, 0xBF
        elif c == 0xED:
            need, lo, hi = 2, 0x80, 0x9F
        elif c == 0xF0:
            need, lo, hi = 3, 0x90, 0xBF
        elif 0xF1 <= c <= 0xF3:
            need, lo, hi = 3, 0x80, 0xBF
        elif c == 0xF4:
            need, lo, hi = 3, 0x80, 0x8F
        else:
            return 0
        if i + need >= len(b) or not lo <= b[i + 1] <= hi:
            return 0
        if any(not 0x80 <= b[i + j] <= 0xBF for j in range(2, need + 1)):
            return 0
        i += need + 1
    return 1


# ── serde's rules ──

VARIANTS = None             # set by check(): the four variant names, read from error.rs


def ftok(b):
    return f"f:{b & M64:016x}"


def rd_f64(v, port):
    if not isinstance(v, Num):
        raise Bad("not a number")
    neg = v.negative and not (port and v.is_int and v.exact == 0)
    b = to_binary64(abs(v.exact), neg)
    if (b & 0x7FFFFFFFFFFFFFFF) == 0x7FF0000000000000:
        raise Bad("out of range")
    return [ftok(b)]


def rd_int(v, lo, hi, port):
    if not isinstance(v, Num) or not v.is_int:
        raise Bad("not an integer")
    if v.exact == 0 and v.negative and not port:
        raise Bad("-0 is a float to serde_json")
    n = int(v.exact) * (-1 if v.negative else 1)
    if not lo <= n <= hi:
        raise Bad("out of range")
    return n


def rd(ty, v, port, own=False):
    if ty == "f64":
        return rd_f64(v, port)
    if ty == "u64":
        return [f"i:{rd_int(v, 0, M64, port)}"]
    if ty == "i64":
        return [f"i:{rd_int(v, -(1 << 63), (1 << 63) - 1, port)}"]
    if ty == "bool":
        if v is not True and v is not False:
            raise Bad("not a bool")
        return [f"i:{1 if v else 0}"]
    if ty == "String":
        if not isinstance(v, Str) or not v.valid:
            raise Bad("not a string")
        return ["s:" + "".join(chr(c) if 0x21 <= c <= 0x7E and c != 0x25 else f"%{c:02X}" for c in v.raw)]
    if ty in ("Vec<f64>", "Vec<u64>"):
        if not isinstance(v, list):
            raise Bad("not a sequence")
        out = [f"v:{len(v)}"]
        for x in v:
            out += rd(ty[4:-1], x, port, own)
        return out
    if ty == "JivanuError":
        if not isinstance(v, Obj) or len(v.members) != 1:
            raise Bad("not one variant")
        k, val = v.members[0]
        if not k.valid or k.raw.decode("utf-8") not in set(VARIANTS) | (OWN if own else set()):
            raise Bad("unknown variant")
        if not isinstance(val, Str) or not val.valid:
            raise Bad("payload")
        return [f"e:JivanuError.{k.raw.decode('utf-8')}"]
    raise KeyError(ty)


def read(ty, doc, port, own=False):
    try:
        p = Parser(doc)
        v = p.document()
        if port and (p.repeated or any(not -(1 << 63) <= int(n.exact) * (-1 if n.negative else 1) < (1 << 63)
                                       for n in p.ints)):
            return ["E:Deserialize"]
        return rd(ty, v, port, own)
    except Bad:
        return ["E:Deserialize"]


# ── nested types by their Rust text (M3) ──

def split_top(text):
    """`A, B<C, D>, (E, F)` -> [A, B<C, D>, (E, F)]: the comma-separated parts at depth 0."""
    parts, depth, cur = [], 0, ""
    for ch in text:
        if ch in "<(":
            depth += 1
        elif ch in ">)":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append(cur.strip())
            cur = ""
        else:
            cur += ch
    return parts + [cur.strip()] if cur.strip() else parts


def rd_type(ty, structs, v, port, enums=None):
    """Value node v read as Rust type `ty` (text) by serde's derive rules: its tokens, or raises Bad. `structs` maps a
    struct's name to its [(field, type text)], `enums` a unit enum's name to its variants (M5 part 3: resistance's
    CheckerboardResult holds a DrugInteraction). With `port` True a Vec<Vec<f64>> of rows of different lengths refuses
    (ADR 005 rows 14 and 16: the port's matrix is one row-major buffer); "bayan" applies bayan's limits only."""
    ty = ty.strip()
    if ty == "usize":                          # a 64-bit target's usize, as serde reads it (M6: stochastic's species)
        ty = "u64"
    if ty in ("f64", "u64", "i64", "bool", "String"):
        return rd(ty, v, port)
    if enums and ty in enums:
        if isinstance(v, Obj):
            if len(v.members) != 1 or v.members[0][1] is not None:
                raise Bad("not a unit variant")
            v = v.members[0][0]
        if not isinstance(v, Str) or not v.valid or v.raw.decode("utf-8") not in enums[ty]:
            raise Bad("unknown variant")
        return [f"e:{ty}.{v.raw.decode('utf-8')}"]
    if ty.startswith("Vec<") and ty.endswith(">"):
        if not isinstance(v, list):
            raise Bad("not a sequence")
        out = [f"v:{len(v)}"]
        for x in v:
            out += rd_type(ty[4:-1], structs, x, port, enums)
        if port is True and ty[4:-1].strip() == "Vec<f64>" and len(set(map(len, v))) > 1:
            raise Bad("ragged: the port's matrix is one row-major buffer")
        return out
    if ty.startswith("(") and ty.endswith(")"):
        parts = split_top(ty[1:-1])
        if not isinstance(v, list) or len(v) != len(parts):
            raise Bad("a tuple is a sequence of its length")
        out = []
        for p, x in zip(parts, v):
            out += rd_type(p, structs, x, port, enums)
        return out
    fields = structs[ty]
    if isinstance(v, Obj):
        got = {}
        names = [f for f, _ in fields]
        for k, val in v.members:
            if not k.valid:
                raise Bad("key")
            name = k.raw.decode("utf-8")
            if name in names:
                if name in got:
                    raise Bad("repeated field")
                got[name] = val
        if len(got) != len(fields):
            raise Bad("missing field")
        vals = [got[f] for f in names]
    elif isinstance(v, list) and len(v) == len(fields):
        vals = v
    else:
        raise Bad("not a struct")
    out = []
    for (_, fty), x in zip(fields, vals):
        out += rd_type(fty, structs, x, port, enums)
    return out


def read_type(ty, structs, doc, port, enums=None):
    try:
        p = Parser(doc)
        v = p.document()
        if port and (p.repeated or any(not -(1 << 63) <= int(n.exact) * (-1 if n.negative else 1) < (1 << 63)
                                       for n in p.ints)):
            return ["E:Deserialize"]
        return rd_type(ty, structs, v, port, enums)
    except Bad:
        return ["E:Deserialize"]


def text_type(ty, structs, x, enums=None):
    """serde_json's text of value x of Rust type `ty`: an f64 given as its bits, a String as its UTF-8 bytes, a bool
    as 0/1, a unit enum (in `enums`) as its variant's name, a Vec or tuple as a list, a struct as the list of its
    fields' values."""
    ty = ty.strip()
    if enums and ty in enums:
        return text_str(x.encode())
    if ty == "f64":
        return text_f64(x).encode()
    if ty in ("u64", "usize", "i64"):
        return str(x).encode()
    if ty == "bool":
        return b"true" if x else b"false"
    if ty == "String":
        return text_str(x)
    if ty.startswith("Vec<") and ty.endswith(">"):
        return b"[" + b",".join(text_type(ty[4:-1], structs, e, enums) for e in x) + b"]"
    if ty.startswith("(") and ty.endswith(")"):
        return b"[" + b",".join(text_type(p, structs, e, enums) for p, e in zip(split_top(ty[1:-1]), x)) + b"]"
    return b"{" + b",".join(text_str(f.encode()) + b":" + text_type(fty, structs, e, enums)
                            for (f, fty), e in zip(structs[ty], x)) + b"}"


# ── the check ──

def unpct(text):
    out = bytearray()
    k = 0
    while k < len(text):
        if text[k] == "%":
            out.append(int(text[k + 1:k + 3], 16))
            k += 3
        else:
            out.append(ord(text[k]))
            k += 1
    return bytes(out)


def error_messages(root):
    """error_messages's reading, recorded as a spec fact (spec.py): `root` is the repository's."""
    return _error_messages()


@spec.fact("check_json.error_messages")
def _error_messages():
    """{variant: message} by a line scan of error.rs: an `#[error("<msg>: {0}")]` line, then the variant's line."""
    out = {}
    pending = None
    for line in (spec.RUST / "src" / "error.rs").read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s.startswith("#[error(\"") and s.endswith(": {0}\")]"):
            pending = s[len("#[error(\""):-len(": {0}\")]")]
        elif pending is not None and s.endswith("(String),"):
            out[s[:-len("(String),")]] = pending
            pending = None
    return out


def want_write(fn, ins, msgs):
    if fn == "serde_json::to_string<f64>":
        return text_f64(int(ins[0][2:], 16)).encode()
    if fn == "serde_json::to_string<String>":
        return text_str(unpct(ins[0][2:]))
    if fn in ("serde_json::to_string<u64>", "serde_json::to_string<i64>"):
        n = int(ins[0][2:])
        return str(n & M64 if fn.endswith("u64>") else n).encode()
    if fn == "serde_json::to_string<bool>":
        return {"i:1": b"true", "i:0": b"false"}[ins[0]]
    if fn == "serde_json::to_string<Vec<f64>>":
        return b"[" + b",".join(text_f64(int(t[2:], 16)).encode() for t in ins[1:]) + b"]"
    if fn == "serde_json::to_string<Vec<u64>>":
        return b"[" + b",".join(str(int(t[2:]) & M64).encode() for t in ins[1:]) + b"]"
    if fn == "serde_json::to_string<JivanuError>":
        v = ins[0].split(".", 1)[1]
        return b"{" + text_str(v.encode()) + b":" + text_str(msgs[v].encode()) + b"}"
    return None


def check(root, path):
    """Every json.tsv row against this model; returns (rows checked, disagreements, accepted-limit rows)."""
    global VARIANTS
    msgs = error_messages(root)
    VARIANTS = sorted(msgs)
    bad = limits = n = 0
    for line in path.read_text(encoding="utf-8").split("\n"):
        if not line or line.startswith("#"):
            continue
        fn, cls, ins, outs, note = line.split("\t")
        ins = [] if ins == "-" else ins.split(" ")
        outs = [] if outs == "-" else outs.split(" ")
        n += 1
        ok = cls == "A"
        if fn.startswith("serde_json::to_string<"):
            w = want_write(fn, ins, msgs)
            ok = ok and w is not None and outs == ["s:" + "".join(
                chr(c) if 0x21 <= c <= 0x7E and c != 0x25 else f"%{c:02X}" for c in w)]
            ok = ok and not MARK.search(note)
        elif fn.startswith("serde_json::from_slice<"):
            ty = fn[len("serde_json::from_slice<"):-1]
            doc = unpct(ins[0][2:])
            serde = read(ty, doc, False)
            bayan = read(ty, doc, True)
            port = read(ty, doc, True, own=True)
            m = MARK.search(note)
            ok = ok and outs == serde
            if port != serde:
                limits += 1
                adr = "ADR 007 reader limit" if bayan != serde else "ADR 005 row 11"
                ok = ok and m is not None and m.group(1) == adr and m.group(2).split(" ") == port
            else:
                ok = ok and m is None
        else:
            ok = False
        if not ok:
            bad += 1
            if bad <= 5:
                print(f"  FAILED json: {fn} {' '.join(ins)[:80]} -> {' '.join(outs)[:80]}")
    return n, bad, limits


def read_struct(fields, doc, port):
    """A struct by serde's derive rules on this parser: an object by name (unknown fields skipped, a repeated known
    field or a key that is not UTF-8 refused, every field required) or an array of exactly the field count; fields
    [(name, kind)], kind f64, u64 or ("enum", Enum, names) (a unit variant: its name, or {"Name":null}). Its tokens,
    or E:Deserialize."""
    try:
        p = Parser(doc)
        v = p.document()
        if port and (p.repeated or any(not -(1 << 63) <= int(n.exact) * (-1 if n.negative else 1) < (1 << 63)
                                       for n in p.ints)):
            return ["E:Deserialize"]
        if isinstance(v, Obj):
            got = {}
            for k, val in v.members:
                if not k.valid:
                    raise Bad("key")
                name = k.raw.decode("utf-8")
                if name in dict(fields):
                    if name in got:
                        raise Bad("repeated field")
                    got[name] = val
            if len(got) != len(fields):
                raise Bad("missing field")
            vals = [got[f] for f, _ in fields]
        elif isinstance(v, list) and len(v) == len(fields):
            vals = v
        else:
            raise Bad("not a struct")
        out = []
        for (_, kind), x in zip(fields, vals):
            if isinstance(kind, tuple):
                _, enum, names = kind
                if isinstance(x, Obj):
                    if len(x.members) != 1 or x.members[0][1] is not None:
                        raise Bad("not a unit variant")
                    x = x.members[0][0]
                if not isinstance(x, Str) or not x.valid or x.raw.decode("utf-8") not in names:
                    raise Bad("unknown variant")
                out.append(f"e:{enum}.{x.raw.decode('utf-8')}")
            else:
                out += rd(kind, x, port)
        return out
    except Bad:
        return ["E:Deserialize"]
