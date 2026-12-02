"""tests/golden/taxonomy.tsv and src/taxonomy_data.cyr: taxonomy.rs (M2 part 3), read from rust-old's source text.

taxonomy.rs is four enums (Domain, GramStain, CellShape, OxygenRequirement), the MicrobialProfile struct of one of
each, and boolean predicates written as `matches!`. The model reads each predicate from the source: an enum method is
`matches!(self, Self::A | Self::B …)`, a MicrobialProfile method a conjunction of `matches!(self.<field>, <Enum>::A | …)`
terms; nothing is retyped. Rows (class A):
- `enum <Enum>`: each variant's value → its name;
- `<Enum>::<method>` for every variant (in `e:<Enum>.<V>`, out `i:0|1`), and `MicrobialProfile::<method>` for all
  120 profiles (in the four fields' `e:` tokens);
- the JSON (ADR 007): each enum's variants written and documents read (the name, the map form `{"Name":null}`, wrong
  case, unknown names, other JSON types); MicrobialProfile written for all 120 profiles and read in serde's forms and
  refusals (the sequence form, reordered and unknown fields, a variant in its map form, a missing, repeated, null,
  misnamed or mistyped field; a repeated unknown field, which ADR 007's reader limit maps).
The data file holds the four enums and MicrobialProfile's field names (datafile.py)."""
import itertools
import re

import datafile as D
import golden as g
import model_json as J
import rustsrc

ENUMS = [("Domain", "JVN_DOMAIN", "JvnDomain"), ("GramStain", "JVN_GRAM_STAIN", "JvnGramStain"),
         ("CellShape", "JVN_CELL_SHAPE", "JvnCellShape"),
         ("OxygenRequirement", "JVN_OXYGEN_REQUIREMENT", "JvnOxygenRequirement")]


def predicates():
    """{(type, method): [(subject, enum, {variants})]} — each predicate as the conjunction of its matches! terms;
    subject is None for `self` (an enum method) or the MicrobialProfile field."""
    code = rustsrc._code("taxonomy")
    out = {}
    for im in re.finditer(r"impl (\w+) \{", code):
        ty = im.group(1)
        body = rustsrc._block(code, im.end() - 1)
        for fm in re.finditer(r"pub (?:const )?fn (\w+)\(&?self\) -> bool \{", body):
            fbody = rustsrc._block(body, fm.end() - 1)
            terms = []
            for mm in re.finditer(r"matches!\(\s*self(?:\.(\w+))?\s*,\s*([^)]*)\)", fbody):
                field = mm.group(1)
                arms = [a.strip() for a in mm.group(2).split("|")]
                enum = ty if field is None else arms[0].split("::")[0]
                vs = {a.split("::")[1] for a in arms}
                terms.append((field, enum, vs))
            rest = re.sub(r"matches!\([^)]*\)", "", fbody).replace("&&", "").strip()
            if not terms or rest:
                raise ValueError(f"taxonomy.rs: {ty}::{fm.group(1)} is not a conjunction of matches! ({rest!r})")
            out[(ty, fm.group(1))] = terms
    return out


def profile_fields():
    lines = rustsrc.library_lines(rustsrc.SRC / "taxonomy.rs")
    k = lines.index(next(l for l in lines if l.startswith("pub struct MicrobialProfile {")))
    out = []
    for l in lines[k + 1:]:
        if l.startswith("}"):
            return out
        s = l.strip()
        if s.startswith("pub "):
            f, ty = s[4:].rstrip(",").split(": ")
            out.append((f, ty))
    raise ValueError("MicrobialProfile")


def unit_docs(names):
    a, b = names[0], names[-1]
    return [J.json_str(v) for v in names] + [f'{{"{a}":null}}', f'" {a}"', J.json_str(a.lower()), J.json_str(a.upper()),
                                            '"Unknown"', f'{{"{a}":1}}', f'{{"{a}":null,"{b}":null}}', "0", "null",
                                            f'["{a}"]']


def emit():
    m = g.Module("taxonomy")
    enums = {e: rustsrc.enum_variants("taxonomy", e) for e, _, _ in ENUMS}
    for e, _, _ in ENUMS:
        for k, v in enumerate(enums[e]):
            m.row(f"enum {e}", "A", [g.i(k)], [g.s(v)], "the value of each variant, in declaration order")
    preds = predicates()
    fields = profile_fields()
    for (ty, meth), terms in preds.items():
        if ty in enums:
            for v in enums[ty]:
                m.row(f"{ty}::{meth}", "A", [g.e(ty, v)], [g.b(all(v in vs for _, _, vs in terms))])
    combos = list(itertools.product(*[enums[ty] for _, ty in fields]))
    for (ty, meth), terms in preds.items():
        if ty != "MicrobialProfile":
            continue
        for combo in combos:
            prof = {f: v for (f, _), v in zip(fields, combo)}
            want = all(prof[field] in vs for field, _, vs in terms)
            m.row(f"{ty}::{meth}", "A", [g.e(t, v) for (_, t), v in zip(fields, combo)], [g.b(want)])
    for e, _, _ in ENUMS:
        for v in enums[e]:
            m.row(f"serde_json::to_string<{e}>", "A", [g.e(e, v)], [g.s(J.json_str(v))])
        for doc in unit_docs(enums[e]):
            raw = doc.encode("utf-8")
            m.row(f"serde_json::from_slice<{e}>", "A", [g.sb(raw)],
                  [g.Tok(t, t) for t in J.read_unit(e, enums[e], raw)])
    kinds = [(f, ("enum", ty, enums[ty])) for f, ty in fields]
    for combo in combos:
        m.row("serde_json::to_string<MicrobialProfile>", "A", [g.e(t, v) for (_, t), v in zip(fields, combo)],
              [g.s(J.json_struct(kinds, combo))])
    for doc in profile_docs(fields, enums, kinds):
        raw = doc.encode("utf-8")
        want = J.read_struct(kinds, raw)
        port = J.read_struct(kinds, raw, port=True)
        extra = None if port == want else "ADR 007 reader limit: the port reads " + " ".join(port)
        m.row("serde_json::from_slice<MicrobialProfile>", "A", [g.sb(raw)], [g.Tok(t, t) for t in want], extra)
    data = D.header("taxonomy", "taxonomy.rs's enums with their serde names, MicrobialProfile's field names",
                    "m_taxonomy.py")
    for e, prefix, cyr in ENUMS:
        data += D.enum_section("taxonomy", e, prefix, cyr, enums[e])
    data += D.fields_section("taxonomy", "MicrobialProfile", "_JVN_MICROBIAL_PROFILE_FIELDS", [f for f, _ in fields])
    return m, {"src/taxonomy_data.cyr": "\n".join(data)}


def profile_docs(fields, enums, kinds):
    out = []
    for combo in (("Bacteria", "Negative", "Bacillus", "Facultative"), ("Eukarya", "Positive", "Spirochete",
                                                                         "Microaerophilic")):
        body = [f"{J.json_str(f)}:{J.json_str(v)}" for (f, _), v in zip(fields, combo)]
        seq = "[" + ",".join(J.json_str(v) for v in combo) + "]"
        out += [J.json_struct(kinds, combo), seq, "{" + ",".join(reversed(body)) + "}",
                "{" + ",".join(body + ['"zz":[1,{"a":null}]']) + "}", " { " + " , ".join(body) + " } ",
                "{" + ",".join(body[:-1]) + "}", "{" + ",".join(body + body[:1]) + "}",
                "{" + ",".join(body + ['"zz":1', '"zz":2']) + "}",
                "{" + ",".join([f'{J.json_str(fields[0][0])}:null'] + body[1:]) + "}",
                "{" + ",".join([f'{J.json_str(fields[0][0])}:{{{J.json_str(combo[0])}:null}}'] + body[1:]) + "}",
                "{" + ",".join(body[:1] + [f'{J.json_str(fields[1][0])}:{J.json_str(combo[0])}'] + body[2:]) + "}",
                "{" + ",".join(body[:2] + [f'{J.json_str(fields[2][0])}:{J.json_str(combo[2].lower())}'] + body[3:])
                + "}",
                "{" + ",".join(body[:3] + [f'{J.json_str(fields[3][0])}:3']) + "}",
                "{" + ",".join(body) + ",}", "[" + ",".join(J.json_str(v) for v in combo[:3]) + "]",
                "[" + ",".join(J.json_str(v) for v in reversed(combo)) + "]"]
    return out + ["null", "{}", "[]", '"Bacteria"']
