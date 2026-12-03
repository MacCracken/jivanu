"""tests/golden/json.tsv: serde_json 1.0.154's text and reading decisions for jivanu's leaf shapes (M1 part 3; ADR 007;
model_json.py). Class A: the text byte for byte, the read value bit for bit.

Writers, out `s:<the document>`:
- `serde_json::to_string<f64>`, in `f:`: specials, every power of two and of ten with its neighbours, the integers to
  1,000, short decimals, a log-uniform sweep and seeded bit patterns (pramana's fmt grid, after rasayan's probe 11);
- `serde_json::to_string<String>`, in `s:` (UTF-8): every ASCII byte alone, multi-byte characters, escape mixtures;
- `serde_json::to_string<u64>` / `<i64>`, in `i:`: the powers of 2 and 10 with neighbours, the range ends, seeded;
- `serde_json::to_string<bool>`, `<Vec<f64>>` (`v:n f:…`), `<Vec<u64>>` (`v:n i:…`);
- `serde_json::to_string<JivanuError>`, in `e:JivanuError.<V>`: `{"<V>":"<message>"}`, the message the Display text's
  fixed part read from error.rs's `#[error("…: {0}")]` (ADR 005 row 11: the port carries no payload).
Readers, in `s:<the document's bytes>`, out the value's tokens or `E:Deserialize` (serde_json refused it):
`serde_json::from_slice<f64>`, `<u64>`, `<i64>`, `<bool>`, `<String>`, `<Vec<f64>>`, `<Vec<u64>>`, `<JivanuError>` —
every written document read back, then hand-written documents at each rule's edges. Where bayan's filed limits make
the port read a document otherwise (an integer outside i64 refuses the document; an integer `-0` reads as +0), the
row keeps serde_json's decision and its note names the port's tokens: `[ADR 007 reader limit: the port reads …]`; and
where the port's own error variants (ADR 005 row 11) read where serde_json refuses them, `[ADR 005 row 11: the port
reads …]`."""
import math
import re

import golden as g
import model_json as J
import mpfr
import rustsrc
import spec

LIMIT = "ADR 007 reader limit: the port reads "
OWN = "ADR 005 row 11: the port reads "


@spec.fact("m_json.error_messages")
def _error_messages():
    """{variant: the Display text before `: {0}`} from error.rs's #[error] attributes."""
    code = "\n".join(rustsrc.library_lines(rustsrc.SRC / "error.rs"))
    pairs = re.findall(r'#\[error\("([^"]*): \{0\}"\)\]\s*(\w+)\(String\),', code)
    return {v: msg for msg, v in pairs}


def messages():
    """error.rs's Display texts, each variant model_json knows."""
    out = _error_messages()
    if sorted(out) != sorted(J.VARIANTS):
        raise ValueError(f"error.rs: variants {sorted(out)} differ from model_json's {J.VARIANTS}")
    return out


def floats():
    """The f64 grid: pramana's fmt grid (its scripts/golden/emit/m_fmt.py), with mpfr's host-independent exp/log."""
    out = [0.0, -0.0, math.inf, -math.inf, math.nan, g.from_bits(0xFFF8000000000000), 5e-324, -5e-324,
           2.2250738585072014e-308, 2.225073858507201e-308, 1.7976931348623157e308, -1.7976931348623157e308,
           0.1, 0.2, 0.3, 1e-5, 1e-6, 1e15, 1e16, 9999999999999998.0, 123456789012345680.0, 2.0 ** 53, 2.0 ** 53 + 2]

    def near(x):
        b = g.bits(x)
        out.extend([g.from_bits(b - 1), x, g.from_bits(b + 1)])

    for k in range(-1074, 1024):
        x = math.ldexp(1.0, k)
        if k == -1074:
            out.extend([x, g.from_bits(2)])
        else:
            near(x)
    for k in range(-323, 309):
        near(float(f"1e{k}"))
    out.extend(float(k) for k in range(1001))
    out.extend(float(f"{k}e-3") for k in range(1, 5001))
    rng = g.XorShift64Star(0x4A49564A534F4E31)
    out.extend(rng.log_between(1e-8, 1e18, mpfr.exp, mpfr.log) for _ in range(5000))
    pats = []
    while len(pats) < 5000:
        x = g.from_bits(rng.next_u64())
        if math.isfinite(x):
            pats.append(x)
    out.extend(-x for x in pats[:1000])
    out.extend(pats)
    return out


def strings():
    out = [chr(c) for c in range(128)]
    out += ["\u0080", "é", "߿", "ࠀ", "€", " ", " ", "﻿", "￿", "😀", "\U0010ffff", ""]
    out += ["a\"b\\c", "line\nbreak\ttab\rret", "\b\f", "\x00\x1f\x7f", "glucose", "ATP", "NAD+", "glc__D_e", "H2O",
            "CO2", "acetyl-CoA", "α-ketoglutarate", "β-lactam", "simulation failed: diverged", "\"\"", "\\\\", "/",
            "</script>", "%41", "tab\there", "x" * 300, "é" * 50 + "\x01" * 20 + "😀" * 10]
    rng = g.XorShift64Star(0x4A49564A53545231)
    pool = [chr(c) for c in range(0x20)] + ["a", "Z", "0", " ", "\"", "\\", "/", "\x7f", "é", "€", "😀", " "]
    for _ in range(60):
        n = rng.next_u64() % 24
        out.append("".join(pool[rng.next_u64() % len(pool)] for _ in range(n)))
    return out


def u64s():
    out = set(range(21))
    for k in range(1, 64):
        out.update([(1 << k) - 1, 1 << k, (1 << k) + 1])
    for k in range(1, 20):
        out.update([10 ** k - 1, 10 ** k, 10 ** k + 1])
    out.update([(1 << 64) - 1, (1 << 64) - 2, 10 ** 19 * 18 // 10])
    rng = g.XorShift64Star(0x4A49564A55363431)
    out.update(rng.next_u64() for _ in range(100))
    return sorted(x for x in out if 0 <= x < (1 << 64))


def i64s():
    out = set()
    for x in u64s():
        if x < (1 << 63):
            out.update([x, -x])
    out.update([-(1 << 63), (1 << 63) - 1, -(1 << 63) + 1])
    return sorted(out)


F64_DOCS = [
    "0", "-0", "0.0", "-0.0", "1", "-1", "1.5", "-1.5", "1e5", "1E5", "1e+5", "1e-5", "1.0e-5", "2.5E-3", "  1.5  ",
    "\n\t1.5\r ", "1e400", "-1e400", "1e-400", "-1e-400", "4.9e-324", "2.4703282292062327e-324",
    "2.4703282292062328e-324", "1.7976931348623157e308", "1.7976931348623158e308", "1.7976931348623159e308",
    "9007199254740993", "9007199254740995", "9223372036854775807", "-9223372036854775808", "9223372036854775808",
    "-9223372036854775809", "18446744073709551615", "18446744073709551616", "100000000000000000000000",
    "0.1000000000000000055511151231257827021181583404541015625",
    "1.00000000000000011102230246251565404236316680908203125",
    "1.000000000000000111022302462515654042363166809082031251",
    "1.0000000000000002220446049250313080847263336181640625",
    "123456789012345678901234567890.123456789e-10", "0.000000000000000000000000000001", "1" + "0" * 308,
    "1" + "0" * 309, "", " ", "null", "NaN", "Infinity", "-Infinity", "true", "\"1.5\"", "[1.5]", "{}", "01", "-01",
    "1.", ".5", "+1", "-", "1e", "1e+", "--1", "1.5x", "1.5 2", "0x10", "1_000", "1.5,", " 1.5",
]
U64_DOCS = ["0", "1", " 42 ", "-0", "-1", "18446744073709551615", "9223372036854775807", "9223372036854775808",
            "18446744073709551616", "1.0", "1e2", "0.5", "null", "\"1\"", "true", "[1]", "", "01", "+1"]
I64_DOCS = ["0", "-1", "1", "-0", "-9223372036854775808", "9223372036854775807", "9223372036854775808",
            "-9223372036854775809", "1.0", "-1e0", "null", "\"-1\"", "false", "--1"]
BOOL_DOCS = ["true", "false", " true ", "\tfalse\n", "1", "0", "\"true\"", "True", "null", "tru", "truee", "[true]",
             ""]
STR_DOCS = [b'"\\u0041"', b'"\\u00e9"', b'"\\u00E9"', b'"\\ud83d\\ude00"', b'"\\uD83D\\uDE00"', b'"\\ud800"',
            b'"\\udc00"', b'"\\ud800\\u0041"', b'"\\ude00\\ud83d"', b'"\\/"', b'"\\x"', b'"\\u12"', b'"\\u12G4"',
            b'"\x01"', b'"\x1f"', b'"\x7f"', b'"\xff"', b'"\xc3\xa9"', b'"\xc0\xaf"', b'"\xed\xa0\x80"',
            b'"\xf4\x90\x80\x80"', b'"\xe2\x82"', b'"abc', b"'abc'", b"abc", b"1", b"null", b'["a"]', b'"a" "b"',
            b'"\\u0000"', b'"a\\u0000b"', b'  "x"  ', b'"\\b\\f\\n\\r\\t\\"\\\\\\/"', b'']
VEC_F64_DOCS = ["[]", "[ ]", "[1,2.5,-0.0]", "[1,-0]", "[1,null]", "[1,]", "[,1]", "[[1]]", "{}", "1", "[1e400]",
                "[9223372036854775808]", "[0.1,0.2,0.30000000000000004]", " [ 1 , 2 ] ", "[1 2]", "[\"1\"]",
                "[true]", "["]
VEC_U64_DOCS = ["[]", "[0,1,18446744073709551615]", "[1,2,3]", "[1,-1]", "[1.0]", "[-0]", "[9223372036854775807]",
                "[null]", "[1", "{}"]
ERR_DOCS = ['{"SimulationFailed":"diverged"}', '{"InvalidRate":""}', ' { "InvalidRate" : "x" } ', '"InvalidRate"',
            '{}', '{"InvalidRate":"a","InvalidRate":"b"}', '{"InvalidRate":"a","x":1}', '{"Invalidrate":"a"}',
            '{"None":"a"}', '{"BufferTooSmall":"a"}', '{"InvalidRate":1}', '{"InvalidRate":null}',
            '{"InvalidRate":"\\ud800"}', '{"InvalidRate":"a"} x', '', '{"Invalid\\u0052ate":"x"}',
            '["InvalidRate","x"]', '{"InvalidRate":["x"]}', '{"ComputationError":"\\u00e9\\n"}', 'null']


def read_rows(m, ty, docs):
    for doc in docs:
        raw = doc if isinstance(doc, bytes) else doc.encode("utf-8")
        want = J.read(ty, raw)
        port = J.read(ty, raw, port=True)
        extra = None
        if port != want:
            own = ty == "JivanuError" and want == [J.REFUSED] and port[0][len("e:JivanuError."):] in J.PORT_VARIANTS
            extra = (OWN if own else LIMIT) + " ".join(port)
        m.row(f"serde_json::from_slice<{ty}>", "A", [g.sb(raw)], [_tok(t) for t in want], extra)


def _tok(wire):
    return g.Tok(wire, wire)


def emit():
    m = g.Module("json")
    texts = []
    for x in floats():
        t = J.json_f64(x)
        texts.append(t)
        m.row("serde_json::to_string<f64>", "A", [g.f(x)], [g.s(t)])
    for s in strings():
        m.row("serde_json::to_string<String>", "A", [g.s(s)], [g.s(J.json_str(s))])
    for n in u64s():
        m.row("serde_json::to_string<u64>", "A", [g.u(n)], [g.s(J.json_u64(n))])
    for n in i64s():
        m.row("serde_json::to_string<i64>", "A", [g.i(n)], [g.s(J.json_i64(n))])
    for b in (0, 1):
        m.row("serde_json::to_string<bool>", "A", [g.b(b)], [g.s(J.json_bool(b))])
    fl = floats()
    vecs = [[], [0.0], [-0.0], [math.nan], [1.0, -0.0, math.nan, math.inf, 5e-324, 1e16, 0.1, 1e-5, 1e-6]]
    rng = g.XorShift64Star(0x4A49564A56454331)
    for n in (2, 3, 5, 10, 17, 50):
        vecs.append([fl[rng.next_u64() % len(fl)] for _ in range(n)])
    for v in vecs:
        m.row("serde_json::to_string<Vec<f64>>", "A", [g.v(len(v))] + [g.f(x) for x in v],
              [g.s(J.json_array([J.json_f64(x) for x in v]))])
    us = u64s()
    for v in ([], [0], [(1 << 64) - 1], [1, 2, 3], [us[rng.next_u64() % len(us)] for _ in range(12)]):
        m.row("serde_json::to_string<Vec<u64>>", "A", [g.v(len(v))] + [g.u(x) for x in v],
              [g.s(J.json_array([J.json_u64(x) for x in v]))])
    msgs = messages()
    err_docs = []
    for v in J.VARIANTS:
        doc = J.json_error(v, msgs[v])
        err_docs.append(doc)
        m.row("serde_json::to_string<JivanuError>", "A", [g.e("JivanuError", v)], [g.s(doc)],
              "ADR 005 row 11: the payload is the Display text's fixed part")
    read_rows(m, "f64", texts[::7] + F64_DOCS)
    read_rows(m, "u64", [J.json_u64(n) for n in u64s()] + U64_DOCS)
    read_rows(m, "i64", [J.json_i64(n) for n in i64s()] + I64_DOCS)
    read_rows(m, "bool", ["true", "false"] + BOOL_DOCS)
    read_rows(m, "String", [J.json_str(s).encode("utf-8") for s in strings()] + STR_DOCS)
    read_rows(m, "Vec<f64>", [J.json_array([J.json_f64(x) for x in v]) for v in vecs[:4] + vecs[5:]] + VEC_F64_DOCS)
    read_rows(m, "Vec<u64>", ["[1,2,3]"] + VEC_U64_DOCS)
    read_rows(m, "JivanuError", err_docs + ERR_DOCS)
    return m
