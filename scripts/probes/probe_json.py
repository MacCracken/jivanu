#!/usr/bin/env python3
"""The reference documents for probe 7 (port plan §4 step 9.7, moved to M1 part 3; ADR 007), reproduced and read back
by scripts/probes/p7_json.cyr.

    python3 -I -B scripts/probes/probe_json.py [<out file>]       # default build/probes/p7_docs.tsv

Every one of jivanu 1.1.0's 34 serde types — their fields, field types and variant names read from rust-old/src as
text (the functional spec; nothing is run) — gets documents of its own shape: a typical value, one with the special
values (±0, NaN, ±inf, subnormals, the form thresholds 1e-5 / 1e16, u64 at and past 2⁶³, strings with every escape),
and 20 seeded ones. Each line is `type <TAB> case <TAB> W <TAB> expect <TAB> leaves <TAB> json-hex`:
- `json` (hex of its bytes) is the document; with W = 1 it is what serde_json writes for the value (model_json.py's
  forms, rasayan's model checked against serde_json 1.0.154 by its probe 11), and the probe must write it byte for
  byte from the leaves with src/json.cyr's helpers; W = 0 marks a hand-mutated document, only read;
- `leaves` is the value as serde walks it: `{` `}` a struct (`k:<hex name>` before each field), `[` `]` a Vec, `(`
  `)` a tuple, `f:<16 hex>` an f64, `u:<n>` a u64 or usize, `i:<n>` an i64, `b:<0|1>` a bool, `s:<hex>` a String,
  `e:<hex name>` a unit variant, `<` `N:<hex name>` value `>` a newtype variant;
- `expect` is serde_json's decision on reading `json` as the type, and the port's: `same` (it reads back to the
  leaves), `refuse` (serde_json refuses it: a non-finite f64 written as `null`, a missing or repeated field, a wrong
  JSON type, a trailing comma, an unknown variant, a tuple of the wrong length), or `limit` (serde_json reads it, the
  port refuses it: a lone surrogate escape in a field the type doesn't have, one of ADR 007's reader limits).
The mutations (W = 0) apply serde's derive rules: the sequence form, reordered fields, an unknown field (repeated, or
holding a number past the largest double), whitespace, and the map form of a unit variant (`{"Lag":null}`) read as the
value; the rest refuse.
"""
import math
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "scripts/oracle"))
import golden as g  # noqa: E402  (the seeded generator)
import model_json as J  # noqa: E402  (serde_json's text)
import spec  # noqa: E402  (the spec's facts: what this probe reads from rust-old/)

M64 = (1 << 64) - 1


# ── the 34 types, read from the spec's text ──

def library_text(path):
    text = path.read_text(encoding="utf-8")
    cut = text.find("#[cfg(test)]")
    return text if cut < 0 else text[:cut]


@spec.fact("probe_json.spec_types")
def spec_types():
    """{name: ("struct", [(field, type)]) | ("enum", [variant]) | ("newtype", [variant])} of every pub type that
    derives Serialize (a spec fact: recorded, replayed once rust-old/ is gone)."""
    out = {}
    for path in sorted((spec.RUST / "src").glob("*.rs")):
        lines = library_text(path).split("\n")
        for i, line in enumerate(lines):
            if not (line.startswith("#[derive(") and "Serialize" in line):
                continue
            j = i + 1
            while not lines[j].startswith("pub "):
                j += 1
            m = re.match(r"pub (struct|enum) (\w+) \{", lines[j])
            if not m:
                raise SystemExit(f"probe_json: {path.name}:{j + 1}: no braced pub struct or enum")
            body = []
            k = j + 1
            while lines[k] != "}":
                body.append(lines[k])
                k += 1
            name = m.group(2)
            if m.group(1) == "struct":
                fields = [re.fullmatch(r"\s*pub (\w+): (.+),\s*", ln) for ln in body if re.match(r"\s*pub ", ln)]
                out[name] = ("struct", [(f.group(1), f.group(2)) for f in fields])
            else:
                vs = [re.fullmatch(r"\s*(\w+)(\(String\))?,\s*", ln) for ln in body
                      if ln.strip() and not ln.strip().startswith(("//", "#["))]
                if any(v is None for v in vs):
                    raise SystemExit(f"probe_json: {name}: a variant this reader does not parse")
                kind = "newtype" if all(v.group(2) for v in vs) else "enum"
                out[name] = (kind, [v.group(1) for v in vs])
    return out


def split_args(t):
    """`A, B` at the top level of a generic or tuple argument list."""
    parts, depth, cur = [], 0, ""
    for ch in t:
        if ch in "<(":
            depth += 1
        elif ch in ">)":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append(cur.strip())
            cur = ""
        else:
            cur += ch
    return parts + [cur.strip()]


# ── values: (kind, payload) trees ──

TYPICAL_F = [0.5, 1.0, 2.0, 0.1, 100.0, 0.001, 37.0, 1e-3, 6.02e23, 0.25, 1e6, 3.5]
SPECIAL_F = [0.0, -0.0, 5e-324, -5e-324, 2.2250738585072014e-308, 1.7976931348623157e308, 1e-5, 9.999999999999999e-6,
             1e16, 9999999999999998.0, 2.0 ** 53, 0.30000000000000004, 1e21, 1e-7, 123456789.123]
NONFINITE = [math.nan, math.inf, -math.inf]
TYPICAL_S = ["glucose", "R1", "atp", "glc__D_e", "nadh", "H2O", ""]
SPECIAL_S = ["a\"b\\c", "tab\there\nnl", "\x00\x01\x1f\x7f", "é€😀", " ", "</script>", "%41", "α-β"]
SPECIAL_U = [0, 1, (1 << 63) - 1, 1 << 63, M64, 10 ** 19]
SPECIAL_I = [0, -1, 1, -(1 << 63), (1 << 63) - 1]


class Gen:
    def __init__(self, types, rng, mode):
        self.types, self.rng, self.mode = types, rng, mode

    def pick(self, xs):
        return xs[self.rng.next_u64() % len(xs)]

    def f64(self):
        r = self.rng.next_u64() % 8
        if self.mode in ("typical", "u64 past 2^63"):
            return self.pick(TYPICAL_F)
        if self.mode == "special":
            return self.pick(SPECIAL_F + NONFINITE) if r < 6 else self.pick(TYPICAL_F)
        if r < 4:
            return self.rng.log_between(1e-6, 1e9, math.exp, math.log) * (1 if r % 2 else -1)
        if r < 7:
            x = g.from_bits(self.rng.next_u64())
            return x if math.isfinite(x) else 0.0
        return self.pick(SPECIAL_F)

    def value(self, t):
        t = t.strip()
        if t == "f64":
            return ("f", self.f64())
        if t in ("u64", "usize"):
            if self.mode == "u64 past 2^63":
                return ("u", self.pick([1 << 63, M64, (1 << 63) + 12345]))
            if self.mode == "special":
                return ("u", self.pick(SPECIAL_U))
            if self.mode == "typical":
                return ("u", self.pick([0, 1, 10, 1000]))
            return ("u", self.rng.next_u64() >> (self.rng.next_u64() % 64))
        if t == "i64":
            if self.mode == "special":
                return ("i", self.pick(SPECIAL_I))
            n = self.rng.next_u64() >> (1 + self.rng.next_u64() % 63)
            return ("i", -n if self.rng.next_u64() % 2 else n)
        if t == "bool":
            return ("b", self.rng.next_u64() % 2)
        if t == "String":
            pool = SPECIAL_S if self.mode == "special" else TYPICAL_S
            return ("s", self.pick(pool))
        m = re.fullmatch(r"Vec<(.+)>", t)
        if m:
            n = {"typical": 2, "special": 3, "u64 past 2^63": 2}.get(self.mode, self.rng.next_u64() % 5)
            return ("vec", [self.value(m.group(1)) for _ in range(n)])
        m = re.fullmatch(r"\((.+)\)", t)
        if m:
            return ("tup", [self.value(a) for a in split_args(m.group(1))])
        kind, spec = self.types[t]
        if kind == "struct":
            return ("st", [(f, self.value(ft)) for f, ft in spec])
        if kind == "enum":
            return ("e", self.pick(spec))
        return ("N", self.pick(spec), ("s", self.pick(TYPICAL_S + SPECIAL_S)))


# ── rendering ──

def hexs(text):
    return text.encode("utf-8").hex()


def leaves(v):
    k = v[0]
    if k == "f":
        return f"f:{J.bits(v[1]):016x}"
    if k == "u":
        return f"u:{v[1]}"
    if k == "i":
        return f"i:{v[1]}"
    if k == "b":
        return f"b:{v[1]}"
    if k == "s":
        return "s:" + hexs(v[1])
    if k == "e":
        return "e:" + hexs(v[1])
    if k == "N":
        return f"< N:{hexs(v[1])} {leaves(v[2])} >"
    if k == "vec":
        return " ".join(["["] + [leaves(x) for x in v[1]] + ["]"])
    if k == "tup":
        return " ".join(["("] + [leaves(x) for x in v[1]] + [")"])
    return " ".join(["{"] + [f"k:{hexs(f)} {leaves(x)}" for f, x in v[1]] + ["}"])


def to_json(v, sep=""):
    k = v[0]
    if k == "f":
        return J.json_f64(v[1])
    if k in ("u", "i"):
        return str(v[1])
    if k == "b":
        return J.json_bool(v[1])
    if k in ("s", "e"):
        return J.json_str(v[1])
    if k == "N":
        return "{" + J.json_str(v[1]) + ":" + to_json(v[2], sep) + "}"
    if k in ("vec", "tup"):
        return "[" + ("," + sep).join(to_json(x, sep) for x in v[1]) + "]"
    return "{" + ("," + sep).join(f"{J.json_str(f)}:{sep}{to_json(x, sep)}" for f, x in v[1]) + "}"


def flat(v):
    """Every leaf value of a tree."""
    if v[0] in ("vec", "tup"):
        return [y for x in v[1] for y in flat(x)]
    if v[0] == "st":
        return [y for _, x in v[1] for y in flat(x)]
    if v[0] == "N":
        return flat(v[2])
    return [v]


def expect(v):
    """serde_json's decision on reading its own document, and the port's."""
    ls = flat(v)
    if any(x[0] == "f" and not math.isfinite(x[1]) for x in ls):
        return "refuse"                         # written as null, refused on read (by both)
    return "same"


def mutations(v):
    """(case, json, expect) of documents serde's rules decide, from a struct value whose read is `same`."""
    fields = v[1]
    body = [f"{J.json_str(f)}:{to_json(x)}" for f, x in fields]
    out = [("sequence form", "[" + ",".join(to_json(x) for _, x in fields) + "]", "same"),
           ("reordered", "{" + ",".join(reversed(body)) + "}", "same"),
           ("unknown field", "{" + ",".join(body + ['"zz_unknown":{"a":[1,null,"x",{"b":false}]}']) + "}", "same"),
           ("repeated unknown field", "{" + ",".join(body + ['"zz":1', '"zz":2']) + "}", "same"),
           ("1e400 in an unknown field", "{" + ",".join(body + ['"zz":1e400']) + "}", "same"),
           ("lone surrogate in an unknown field", "{" + ",".join(body + ['"zz":"\\ud800"']) + "}", "limit"),
           ("whitespace", " \n" + to_json(v, " \n\t") + "\r\n ", "same"),
           ("missing field", "{" + ",".join(body[:-1]) + "}", "refuse"),
           ("repeated field", "{" + ",".join(body + body[:1]) + "}", "refuse"),
           ("null field", "{" + ",".join([f"{J.json_str(fields[0][0])}:null"] + body[1:]) + "}", "refuse"),
           ("trailing comma", "{" + ",".join(body) + ",}", "refuse"),
           ("short sequence", "[" + ",".join(to_json(x) for _, x in fields[:-1]) + "]", "refuse"),
           ("not an object", "\"" + "x" + "\"", "refuse")]
    for i, (f, x) in enumerate(fields):
        if x[0] == "e":
            alt = [f"{J.json_str(f)}:{{{J.json_str(x[1])}:null}}" if j == i else b for j, b in enumerate(body)]
            out.append((f"map-form variant {f}", "{" + ",".join(alt) + "}", "same"))
            bad = [f"{J.json_str(f)}:\"NoSuchVariant\"" if j == i else b for j, b in enumerate(body)]
            out.append((f"unknown variant {f}", "{" + ",".join(bad) + "}", "refuse"))
        if x[0] == "u":
            bad = [f"{J.json_str(f)}:{x[1]}.0" if j == i else b for j, b in enumerate(body)]
            out.append((f"float for u64 {f}", "{" + ",".join(bad) + "}", "refuse"))
        if x[0] == "vec" and x[1] and x[1][0][0] == "tup":
            t0 = x[1][0]
            longer = "[" + ",".join(to_json(y) for y in t0[1]) + ",0]"
            rest = ",".join([longer] + [to_json(y) for y in x[1][1:]])
            bad = [f"{J.json_str(f)}:[{rest}]" if j == i else b for j, b in enumerate(body)]
            out.append((f"long tuple {f}", "{" + ",".join(bad) + "}", "refuse"))
    return out


def documents():
    types = spec_types()
    if len(types) != 34:
        raise SystemExit(f"probe_json: {len(types)} serde types, the plan counts 34")
    rows = []
    rng = g.XorShift64Star(0x4A49564A50374A53)
    for name in sorted(types):
        kind, spec = types[name]
        cases = [("typical", "typical"), ("special", "special")] + [(f"seeded {k}", "seeded") for k in range(20)]
        for case, mode in cases + [("u64 past 2^63", "u64 past 2^63")]:
            v = Gen(types, rng, mode).value(name)
            if mode == "u64 past 2^63" and not any(x[0] == "u" for x in flat(v)):
                continue
            rows.append((name, case, 1, expect(v), leaves(v), to_json(v)))
            if case == "typical" and kind == "struct" and expect(v) == "same":
                for mcase, doc, ex in mutations(v):
                    rows.append((name, mcase, 0, ex, leaves(v), doc))
        if kind == "enum":
            for var in spec:
                v = ("e", var)
                rows.append((name, f"variant {var}", 1, "same", leaves(v), to_json(v)))
                rows.append((name, f"map form {var}", 0, "same", leaves(v), "{" + J.json_str(var) + ":null}"))
            v = ("e", spec[0])
            for case, doc in (("unknown variant", '"NoSuchVariant"'), ("map form with a value", f'{{"{spec[0]}":1}}'),
                              ("two keys", f'{{"{spec[0]}":null,"{spec[-1]}":null}}'), ("number", "0")):
                rows.append((name, case, 0, "refuse", leaves(v), doc))
        if kind == "newtype":
            for var in spec:
                v = ("N", var, ("s", "diverged"))
                rows.append((name, f"variant {var}", 1, "same", leaves(v), to_json(v)))
            v = ("N", spec[0], ("s", "x"))
            for case, doc in (("unit form", J.json_str(spec[0])), ("two keys", f'{{"{spec[0]}":"x","{spec[1]}":"y"}}'),
                              ("payload not a string", f'{{"{spec[0]}":1}}')):
                rows.append((name, case, 0, "refuse", leaves(v), doc))
    return rows


def main(argv):
    out = pathlib.Path(argv[1] if len(argv) > 1 else ROOT / "build/probes/p7_docs.tsv")
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = documents()
    lines = [f"{t}\t{c}\t{w}\t{e}\t{lv}\t{doc.encode('utf-8').hex()}" for t, c, w, e, lv, doc in rows]
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    tally = {}
    for _, _, w, e, _, _ in rows:
        tally[(w, e)] = tally.get((w, e), 0) + 1
    print(f"probe_json: {len(rows)} documents of 34 types to {out.relative_to(ROOT) if out.is_relative_to(ROOT) else out}"
          f" — written {sum(v for (w, _), v in tally.items() if w)}, mutated {sum(v for (w, _), v in tally.items() if not w)};"
          f" expect same {sum(v for (_, e), v in tally.items() if e == 'same')}, refuse "
          f"{sum(v for (_, e), v in tally.items() if e == 'refuse')}, limit {sum(v for (_, e), v in tally.items() if e == 'limit')}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
