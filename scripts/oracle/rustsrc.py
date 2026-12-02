"""Reads jivanu 1.1.0's source text in rust-old/src (the functional spec; ADR 004): it is never compiled or run.

Every reader fails loudly on what it does not understand, so nothing the spec defines is skipped silently.
"""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "rust-old" / "src"


def library_lines(path):
    """The lines of one source file before its `#[cfg(test)] mod tests` block (the library code)."""
    lines = path.read_text(encoding="utf-8").splitlines()
    for k, line in enumerate(lines):
        if line.strip() == "#[cfg(test)]" and k + 1 < len(lines) and re.match(r"\s*mod tests\b", lines[k + 1]):
            return lines[:k]
    return lines


_ITEM = re.compile(r"^\s*(pub(?:\([a-z]+\))?\s+)?(const|static)\s+([A-Z][A-Z0-9_]*)\s*:\s*([A-Za-z0-9_]+)\s*=\s*(.+);\s*$")
_ANY = re.compile(r"^\s*(pub(?:\([a-z]+\))?\s+)?(const|static)\s+[A-Z]")


def consts():
    """Every `const` / `static` item of the library code: (module, line, visibility, name, type, value).

    The value is the literal evaluated as Rust reads it: an f64 literal through Python's correctly rounded parser
    (Rust's is correctly rounded too), an integer exactly. Anything else raises: a new kind of item needs a reader."""
    out = []
    for path in sorted(SRC.glob("*.rs")):
        for n, line in enumerate(library_lines(path), 1):
            code = line.split("//")[0]
            if not _ANY.match(code):
                continue
            m = _ITEM.match(code)
            if not m:
                raise ValueError(f"{path.name}:{n}: a const/static item this reader does not parse: {line.strip()}")
            vis, _, name, ty, lit = m.groups()
            out.append((path.stem, n, (vis or "").strip() or "private", name, ty, literal(ty, lit.strip(), path, n)))
    return out


def literal(ty, text, path, n):
    t = text.replace("_", "")
    if ty in ("f64", "f32"):
        if not re.fullmatch(r"-?[0-9]+(\.[0-9]*)?([eE][-+]?[0-9]+)?(f64)?", t):
            raise ValueError(f"{path.name}:{n}: f64 literal {text!r}")
        return float(t.removesuffix("f64"))
    if ty in ("usize", "u64", "u32", "i64", "i32", "u8"):
        if not re.fullmatch(r"-?[0-9]+", t):
            raise ValueError(f"{path.name}:{n}: integer literal {text!r}")
        return int(t)
    raise ValueError(f"{path.name}:{n}: type {ty}")
