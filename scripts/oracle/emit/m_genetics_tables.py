"""tests/golden/genetics_tables.tsv and src/genetics_data.cyr: genetics.rs's tables (M0 step 6), read from rust-old's
source text, never retyped.

The golden rows pin every cell through the Rust API's names (class A): each `AminoAcid` method for each of the 21
variants, `translate_codon_to_aa` for the 64 codons, `AminoAcid::from_one_letter` over every ASCII letter in both
cases, `*` and invalid characters, and each enum's variants by value (the order the generated constants number them).
M4 adds the module's behaviour rows (lowercase codons, errors, translation)."""
from decimal import Decimal

import golden as g
import rustsrc

ENUMS = [("AminoAcid", "JVN_AMINO_ACID"), ("ChargeClass", "JVN_CHARGE_CLASS"),
         ("GeneTransferMechanism", "JVN_GENE_TRANSFER_MECHANISM")]
F64_COLUMNS = ["molecular_weight", "hydrophobicity", "isoelectric_point"]
STR_COLUMNS = ["three_letter", "full_name"]


def snake(name):
    out = ""
    for k, ch in enumerate(name):
        if ch.isupper() and k:
            out += "_"
        out += ch.upper()
    return out


def positional(x):
    """A round-trip decimal for an f64, written positionally (no exponent: the compiler has none)."""
    t = format(Decimal(repr(float(x))), "f")
    return t if "." in t else t + ".0"


def rust_str(text):
    assert text.startswith('"') and text.endswith('"') and "\\" not in text, text
    return text[1:-1]


def rust_char(text):
    assert len(text) == 3 and text[0] == text[2] == "'", text
    return text[1]


def blob(var, rows, label):
    """A NUL-terminated byte blob and its u16 offsets: (offsets var, bytes var) as Cyrius source."""
    offs, data, lines = [], [], []
    for name, text in rows:
        offs.append(len(data))
        bs = list(text.encode("ascii")) + [0]
        data += bs
        lines.append(f"    {', '.join(str(b) for b in bs)},  # {name}")
    src = [f"# {label}:", f"# the offset of each row's C string in {var}_BYTES.",
           f"var {var}_OFF: u16[{len(offs)}] = {{"]
    src += [f"    {o},  # {name}" for o, (name, _) in zip(offs, rows)]
    src += ["};", "", f"# {label}: each row's C string, NUL-terminated.", f"var {var}_BYTES: u8[{len(data)}] = {{"]
    src += lines + ["};", ""]
    return src


def data_file(variants, cols, codons, letters):
    aa = variants["AminoAcid"]
    out = [
        "# jivanu — genetics data: the AminoAcid table, the codon table, the one-letter lookup, the genetics enums",
        "#",
        "# GENERATED from jivanu 1.1.0's source (rust-old/src/genetics.rs, the functional spec, read as text) by",
        "# scripts/oracle/gen.py (emit/m_genetics_tables.py). Do not edit. Checked by validate.py (every value against the",
        "# source), probe_tables.py (every cell, compiled) and the parity harness (tests/golden/genetics_tables.tsv).",
        "#",
        "# Enums (public; ADR 005 row 6): JVN_<ENUM>_<VARIANT> in declaration order, explicit and append-only, with",
        "# JVN_<ENUM>_COUNT and the serde variant names as a NUL-terminated blob with u16 offsets (for the JSON codecs).",
        "# Tables (private _JVN_AMINO_ACID_*): one column per AminoAcid method, indexed by JVN_AMINO_ACID_*. A char is its",
        "# ASCII byte, a string a blob with offsets, an f64 a positional decimal (literals are correctly rounded), a",
        "# ChargeClass its JVN_CHARGE_CLASS_* value.",
        "",
    ]
    for enum, prefix in ENUMS:
        vs = variants[enum]
        out.append(f"# genetics::{enum}: {len(vs)} variants.")
        out.append(f"const {prefix}_COUNT = {len(vs)};")
        for k, v in enumerate(vs):
            out.append(f"const {prefix}_{snake(v)} = {k};")
        out.append("")
        out += blob(f"_{prefix}_VARIANT", [(v, v) for v in vs], f"{enum}'s serde variant names")
    out.append("# AminoAcid::one_letter: the IUPAC code, as its ASCII byte.")
    out.append(f"var _JVN_AMINO_ACID_ONE_LETTER: u8[{len(aa)}] = {{")
    out += [f"    {ord(rust_char(cols['one_letter'][v]))},  # {v} {rust_char(cols['one_letter'][v])}" for v in aa]
    out += ["};", ""]
    for c in STR_COLUMNS:
        out += blob(f"_JVN_AMINO_ACID_{c.upper()}", [(v, rust_str(cols[c][v])) for v in aa], f"AminoAcid::{c}")
    for c in F64_COLUMNS:
        out.append(f"# AminoAcid::{c}.")
        out.append(f"var _JVN_AMINO_ACID_{c.upper()}: f64[{len(aa)}] = {{")
        out += [f"    {positional(float(cols[c][v]))},  # {v}" for v in aa]
        out += ["};", ""]
    cc = variants["ChargeClass"]
    out.append("# AminoAcid::charge_class, as JVN_CHARGE_CLASS_* values.")
    out.append(f"var _JVN_AMINO_ACID_CHARGE_CLASS: u8[{len(aa)}] = {{")
    for v in aa:
        target = cols["charge_class"][v].removeprefix("ChargeClass::")
        out.append(f"    {cc.index(target)},  # {v} -> {target}")
    out += ["};", ""]
    out += ["# decode_codon (translate_codon_to_aa): the 64 codons, indexed 16·b1 + 4·b2 + b3 with T = 0, C = 1, A = 2,",
            "# G = 3 (the standard table's order); each cell a JVN_AMINO_ACID_* value.",
            f"var _JVN_CODON_AMINO_ACID: u8[64] = {{"]
    for k, codon in enumerate(codon_order()):
        out.append(f"    {aa.index(codons[codon])},  # {k:2} {codon} -> {codons[codon]}")
    out += ["};", ""]
    out += ["# Sentinel in _JVN_AMINO_ACID_FROM_LETTER for a letter that is no amino acid code.",
            "const _JVN_AMINO_ACID_NO_CODE = 255;", "",
            "# AminoAcid::from_one_letter, after to_ascii_uppercase: 'A'..'Z' minus 'A' -> JVN_AMINO_ACID_* (or NO_CODE).",
            "# '*' is Stop (_JVN_AMINO_ACID_STOP_CODE); every other character is an error.",
            "var _JVN_AMINO_ACID_FROM_LETTER: u8[26] = {"]
    for k in range(26):
        ch = chr(65 + k)
        out.append(f"    {aa.index(letters[ch]) if ch in letters else 255},  # {ch}" +
                   (f" -> {letters[ch]}" if ch in letters else " (none)"))
    out += ["};", "", "# The one non-letter code from_one_letter accepts, as its ASCII byte.",
            f"const _JVN_AMINO_ACID_STOP_CODE = {ord('*')};", ""]
    extra = set(letters) - {chr(65 + k) for k in range(26)}
    if extra != {"*"} or letters["*"] != "Stop":
        raise AssertionError(f"from_one_letter's non-letter arms changed: {sorted(extra)}")
    return "\n".join(out)


def codon_order():
    bases = "TCAG"
    return [a + b + c for a in bases for b in bases for c in bases]


def emit():
    variants = {e: rustsrc.enum_variants("genetics", e) for e, _ in ENUMS}
    aa = variants["AminoAcid"]
    methods = ["one_letter"] + STR_COLUMNS + F64_COLUMNS + ["charge_class"]
    cols = {mt: rustsrc.method_match("genetics", "AminoAcid", mt) for mt in methods}
    for mt, table in cols.items():
        if set(table) != set(aa):
            raise AssertionError(f"AminoAcid::{mt} covers {sorted(set(table) ^ set(aa))} wrongly")
    codons = rustsrc.codon_arms()
    letters = rustsrc.one_letter_arms()

    m = g.Module("genetics_tables")
    for enum, _ in ENUMS:
        for k, v in enumerate(variants[enum]):
            m.row(f"enum {enum}", "A", [g.i(k)], [g.e(enum, v)], "declaration order")
    for v in aa:
        ins = [g.e("AminoAcid", v)]
        m.row("AminoAcid::one_letter", "A", ins, [g.s(rust_char(cols["one_letter"][v]))])
        for c in STR_COLUMNS:
            m.row(f"AminoAcid::{c}", "A", ins, [g.s(rust_str(cols[c][v]))])
        for c in F64_COLUMNS:
            m.row(f"AminoAcid::{c}", "A", ins, [g.f(float(cols[c][v]))])
        m.row("AminoAcid::charge_class", "A", ins, [g.e("ChargeClass", cols["charge_class"][v].split("::")[1])])
    for codon in codon_order():
        m.row("translate_codon_to_aa", "A", [g.s(codon)], [g.e("AminoAcid", codons[codon])])
    chars = [chr(c) for c in range(65, 91)] + [chr(c) for c in range(97, 123)] + ["*", "1", "@", " ", "-", "_", "["]
    for ch in chars:
        up = ch.upper() if ch.isascii() else ch
        out = g.e("AminoAcid", letters[up]) if up in letters else g.err("ComputationError")
        m.row("AminoAcid::from_one_letter", "A", [g.s(ch)], [out])
    return m, {"src/genetics_data.cyr": data_file(variants, cols, codons, letters)}
