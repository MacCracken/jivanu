"""tests/golden/constants.tsv: every `const` / `static` item of jivanu 1.1.0's library code, class A (M0 step 5).

Row: `const <TAB> A <TAB> s:<module>::<NAME> <TAB> f:<bits> | i:<value>`. The items are read from rust-old/src's text
(rustsrc.consts), and the emitter proves completeness: the rows are exactly the items the reader found, and the
reader raises on any const/static line it cannot parse. Inline literals in function bodies are each module's (their
data files and golden rows, M1–M7)."""
import golden as g
import rustsrc


def emit():
    m = g.Module("constants")
    items = rustsrc.consts()
    for module, line, vis, name, ty, value in items:
        out = g.f(value) if isinstance(value, float) else g.i(value)
        m.row("const", "A", [g.s(f"{module}::{name}")], [out], f"{ty}, {vis}, rust-old/src/{module}.rs:{line}")
    if len(m) != len(items) or not items:
        raise AssertionError("constants: every item found must be one row")
    return m, {"src/constants.cyr": data_file(items)}


def positional(x):
    from decimal import Decimal
    t = format(Decimal(repr(float(x))), "f")
    return t if "." in t else t + ".0"


def data_file(items):
    """src/constants.cyr: each item as a Cyrius const named _JVN_<MODULE>_<NAME> (JVN_ when Rust's is public), an f64
    as a positional decimal (no exponent form; literals are correctly rounded), an integer as its decimal."""
    out = ["# jivanu — the spec's named constants (every const/static item of jivanu 1.1.0's library code)",
           "#",
           "# GENERATED from rust-old/src (the functional spec, read as text) by scripts/oracle/gen.py",
           "# (emit/m_constants.py). Do not edit. Checked by validate.py, probe_tables.py and the parity harness",
           "# (tests/golden/constants.tsv). A private Rust item is _JVN_<MODULE>_<NAME>; a public one JVN_<MODULE>_<NAME>.",
           ""]
    for module, line, vis, name, ty, value in items:
        prefix = "JVN" if vis.startswith("pub") else "_JVN"
        lit = positional(value) if isinstance(value, float) else str(value)
        out.append(f"# Rust: {module}::{name}: {ty} ({vis}), rust-old/src/{module}.rs:{line}")
        out.append(f"const {prefix}_{module.upper()}_{name} = {lit};")
        out.append("")
    return "\n".join(out)
