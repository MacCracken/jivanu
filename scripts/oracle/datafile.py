"""The generated data files' shared form (src/<module>_data.cyr): a module's public enums with their serde names, and its
structs' field names, for the JSON codecs (M2; extracted at its third user, biofilm, after growth).

Each enum (public; ADR 005 row 6) is `enum Jvn<Enum>` with members JVN_<ENUM>_<VARIANT> in declaration order, explicit
and append-only (Rust's derived Ord is this order), then JVN_<ENUM>_COUNT and the serde variant names as a
NUL-terminated blob with u16 offsets. A struct's field names are one NUL-separated byte list in declaration order.
validate.py reads every generated item back (its own reading of the source), probe_tables.py compiles every cell.
genetics_data.cyr (M0) took this enum form at M4."""


def snake(name):
    """`Strain1Wins` -> `STRAIN1_WINS`."""
    return "".join(("_" + ch if ch.isupper() and k else ch.upper()) for k, ch in enumerate(name)).upper()


def header(module, what, emitter, enums=True):
    """The data file's header; the enum paragraph only where the file has enums."""
    out = [
        f"# jivanu — {module} data: {what}",
        "#",
        f"# GENERATED from jivanu 1.1.0's source (rust-old/src/{module}.rs, the functional spec, read as text) by",
        f"# scripts/oracle/gen.py (emit/{emitter}). Do not edit. Checked by validate.py (every name against the",
        f"# source), probe_tables.py (every cell, compiled) and the parity harness (tests/golden/{module}.tsv).",
    ]
    if enums:
        out += [
            "#",
            "# Each enum (public; ADR 005 row 6) is `enum Jvn<Enum>` with members JVN_<ENUM>_<VARIANT> in declaration "
            "order,",
            "# explicit and append-only (Rust's derived Ord is this order), JVN_<ENUM>_COUNT, and the serde variant names "
            "as",
            "# a NUL-terminated blob with u16 offsets (for the JSON codecs).",
        ]
    return out + [""]


def blob(var, names, label):
    """A NUL-terminated byte blob of `names` and their u16 offsets, as Cyrius source lines."""
    offs, data, lines = [], [], []
    for n in names:
        offs.append(len(data))
        bs = list(n.encode("ascii")) + [0]
        data += bs
        lines.append(f"    {', '.join(str(b) for b in bs)},  # {n}")
    src = [f"# {label}:", f"# the offset of each row's C string in {var}_BYTES.", f"var {var}_OFF: u16[{len(offs)}] = {{"]
    src += [f"    {o},  # {n}" for o, n in zip(offs, names)]
    src += ["};", "", f"# {label}: each row's C string, NUL-terminated.", f"var {var}_BYTES: u8[{len(data)}] = {{"]
    return src + lines + ["};", ""]


def enum_section(module, enum, prefix, cyr, names):
    out = [f"# {module}::{enum}: {len(names)} variants.", f"enum {cyr} {{"]
    out += [f"    {prefix}_{snake(v)} = {k};" for k, v in enumerate(names)]
    out += ["}", "", f"const {prefix}_COUNT = {len(names)};", ""]
    return out + blob(f"_{prefix}_VARIANT", names, f"{enum}'s serde variant names")


def fields_section(module, struct, var, fields):
    data = [b for f in fields for b in list(f.encode("ascii")) + [0]]
    head = f"# {module}::{struct}'s field names, NUL-separated in declaration order: {', '.join(fields)}."
    if len(head) > 120:                     # lint's width (bridge's OralTimeKillParams, M7): the list on its own line
        head = f"# {module}::{struct}'s field names, NUL-separated in declaration order:\n# {', '.join(fields)}."
    out = [head, f"var {var}: u8[{len(data)}] = {{"]
    out += [f"    {', '.join(str(b) for b in list(f.encode('ascii')) + [0])},  # {f}" for f in fields]
    return out + ["};", ""]
