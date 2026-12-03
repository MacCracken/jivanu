"""Golden TSV, format 1: the token codec and the file writer (rasayan's scripts/oracle/golden.py, adapted).

One row per call:

    fn <TAB> class <TAB> inputs <TAB> outputs <TAB> note

`inputs` and `outputs` are space-separated typed tokens (`-` when empty). `note` is a human-readable rendering of the
same call, for review only; the parity harness ignores it. The format is the one every AGNOS port's harness reads
(tanmatra's, kimiya's, ushma's, rasayan's).

The reference values are accurate (ADR 004, ADR 006): each row's outputs are its function evaluated in binary64 with
correctly rounded primitives (MPFR), in the source's operation order, never any implementation's printed bits.
jivanu 1.1.0 (rust-old/) is the functional spec: it says which functions, cases and tests exist, read as text; nothing
here runs it.

Tokens:
    f:<16 hex>   an f64's IEEE-754 bits, lowercase        i:<decimal>  an integer (booleans 0 / 1; a u64 as unsigned)
    e:<E>.<V>    an enum variant by name                  s:<pct>      percent-encoded UTF-8 (or raw bytes)
    n:           None                                     E:<Variant>  Err(JivanuError::<Variant>)
    v:<len>      a sequence; its elements' tokens follow
"""

import math
import struct
import unicodedata
from decimal import Decimal

CLASSES = ("A", "B", "C", "D", "T")
M64 = (1 << 64) - 1


def bits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def from_bits(b):
    return struct.unpack("<d", struct.pack("<Q", b & M64))[0]


def rust_debug_f64(x):
    """`format!("{x:?}")` for an f64: the shortest round-trip digits, positional for 1e-4 <= |x| < 1e16 (with at
    least one fractional digit), else `<mantissa>e<exp>` with no `+` and no leading zeros; NaN, inf, -inf."""
    if x != x:
        return "NaN"
    if math.isinf(x):
        return "inf" if x > 0 else "-inf"
    r = _rust_shortest(x)
    if "e" in r:
        m, e = r.split("e")
        return f"{m}e{int(e)}"
    return r


def _rust_shortest(x):
    """Python's shortest round-trip digits, with Rust's tie rule: where the last digit could go either way at the
    same distance from x (both candidates round-trip), Rust's formatter takes the one of larger magnitude, Python's
    the even one."""
    r = repr(x)
    mant, _, exp = r.partition("e")
    neg = mant.startswith("-")
    digits = mant.lstrip("-")
    if "." in digits:
        ip, fp = digits.split(".")
    else:
        ip, fp = digits, ""
    whole = ip + fp
    if len(whole.lstrip("0")) < 2:
        return r
    exact = Decimal(x)
    here = Decimal(r)
    unit = Decimal(1).scaleb(-len(fp) + (int(exp) if exp else 0))
    up = here + unit if not neg else here - unit
    if float(up) == x and abs(up - exact) == abs(here - exact):
        text = format(abs(up), "f") if not exp else None
        if exp:
            m = (Decimal(mant) + (unit.scaleb(-int(exp)) if not neg else -unit.scaleb(-int(exp))))
            ms = format(m, "f")
            if "." in ms:
                ms = ms.rstrip("0").rstrip(".") if "." in mant else ms
            return f"{ms}e{exp}"
        if "." not in text:
            text += ".0"
        return ("-" if neg else "") + text
    return r


def rust_debug_str(t):
    """`format!("{t:?}")` for a str: quoted, with `\\` `"` `\\n` `\\r` `\\t` `\\0` escaped and other control
    characters as `\\u{..}`."""
    out = ['"']
    for ch in t:
        o = ord(ch)
        if ch == "\\":
            out.append("\\\\")
        elif ch == '"':
            out.append('\\"')
        elif ch == "\n":
            out.append("\\n")
        elif ch == "\r":
            out.append("\\r")
        elif ch == "\t":
            out.append("\\t")
        elif ch == "\0":
            out.append("\\0")
        elif not ch.isprintable() or unicodedata.category(ch) in ("Mn", "Me"):
            out.append(f"\\u{{{o:x}}}")
        else:
            out.append(ch)
    out.append('"')
    return "".join(out)


def pct_bytes(b):
    """Percent-encode every byte that is not printable ASCII, plus `%`."""
    return "".join(chr(c) if 0x21 <= c <= 0x7E and c != 0x25 else f"%{c:02X}" for c in b)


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


class Tok:
    """One typed value: its wire text and its human text."""

    __slots__ = ("wire", "human")

    def __init__(self, wire, human):
        self.wire = wire
        self.human = human


def f(x):
    x = float(x)
    return Tok(f"f:{bits(x):016x}", rust_debug_f64(x))


def fb(b):
    """An f64 token from its bit pattern (keeps NaN payloads and signed zeros exactly)."""
    return Tok(f"f:{b & M64:016x}", rust_debug_f64(from_bits(b)))


def i(x):
    return Tok(f"i:{int(x)}", f"{int(x)}")


def u(x):
    """A u64 (an i64 bit pattern is read as unsigned)."""
    return i(int(x) & M64)


def b(x):
    return i(1 if x else 0)


def s(text):
    return Tok("s:" + pct_bytes(text.encode("utf-8")), rust_debug_str(text))


def sb(raw):
    return Tok("s:" + pct_bytes(raw), rust_debug_str(raw.decode("utf-8", "replace")))


def e(name, variant):
    return Tok(f"e:{name}.{variant}", f"{name}::{variant}")


NONE = Tok("n:", "None")


def err(variant):
    return Tok(f"E:{variant}", f"Err({variant})")


def v(n):
    return Tok(f"v:{n}", f"[{n}]")


def wire_list(toks):
    return " ".join(t.wire for t in toks) if toks else "-"


def human_list(toks):
    return ", ".join(t.human for t in toks)


def note(func, ins, outs, extra=None, brief=None):
    """The row's human note. `brief` stands in for the inputs (a network row's would otherwise spell out the whole
    network), and then an output of more than 12 tokens is only counted."""
    if brief is None:
        text = f"{func}({human_list(ins)}) -> {human_list(outs)}"
    else:
        text = f"{func}({brief}) -> " + (human_list(outs) if len(outs) <= 12 else f"<{len(outs)} tokens>")
    return f"{text} [{extra}]" if extra else text


# No library version in the header: a correctly rounded value is the same under every MPFR, so the committed digests
# (gen.py --digests) hold on any host whose MPFR is correct; gen.py prints the version it ran with.
REFERENCE = ("reference: binary64 with correctly rounded primitives (MPFR); functional spec: jivanu 1.1.0 "
             "(rust-old/), read as text")


class Module:
    """The rows of one tests/golden/<name>.tsv."""

    def __init__(self, name):
        self.name = name
        self.rows = []

    def row(self, func, cls, ins, outs, extra=None, brief=None):
        if cls not in CLASSES:
            raise ValueError(f"class {cls}")
        self.rows.append(f"{func}\t{cls}\t{wire_list(ins)}\t{wire_list(outs)}\t{note(func, ins, outs, extra, brief)}")

    def __len__(self):
        return len(self.rows)

    def render(self):
        """The file: a fixed header, then the rows in emission order (deterministic, so --check compares bytes)."""
        head = [
            f"# jivanu golden corpus, format 1: {self.name}",
            "# " + REFERENCE + ". Generated by scripts/oracle/gen.py; never committed.",
            "# check: python3 -I -B scripts/oracle/validate.py .",
            "# columns: fn<TAB>class<TAB>inputs<TAB>outputs<TAB>note (tokens: scripts/oracle/golden.py)",
            f"# rows: {len(self.rows)}",
        ]
        return "\n".join(head + self.rows) + "\n"


def read_rows(text):
    """The rows of a golden file: (fn, class, input tokens, output tokens), comments skipped."""
    rows = []
    for line in text.split("\n"):
        if line and not line.startswith("#"):
            c = line.split("\t")
            rows.append((c[0], c[1], [] if c[2] == "-" else c[2].split(" "), [] if c[3] == "-" else c[3].split(" ")))
    return rows


class XorShift64Star:
    """Seeded grids (rasayan's generator): xorshift64*, its high 53 bits as a uniform in [0, 1)."""

    def __init__(self, seed):
        self.s = (seed or 0x9E3779B97F4A7C15) & M64

    def next_u64(self):
        x = self.s
        x ^= x >> 12
        x ^= (x << 25) & M64
        x ^= x >> 27
        self.s = x
        return (x * 0x2545F4914F6CDD1D) & M64

    def uniform(self):
        return (self.next_u64() >> 11) / float(1 << 53)

    def between(self, lo, hi):
        return lo + (hi - lo) * self.uniform()

    def log_between(self, lo, hi, exp, log):
        """Log-uniform in [lo, hi] for 0 < lo < hi. `exp` and `log` must be host-independent (the emitters pass
        mpfr.exp / mpfr.log): Python's math.exp / math.log are the host libm's, whose last bit can differ between
        glibc versions, which would move the inputs and so the corpus digests from one machine to the next."""
        return exp(self.between(log(lo), log(hi)))
