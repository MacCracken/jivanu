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
    return m
