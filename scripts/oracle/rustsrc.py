"""Reads jivanu 1.1.0's source text in rust-old/src (the functional spec; ADR 004): it is never compiled or run.

Every reader fails loudly on what it does not understand, so nothing the spec defines is skipped silently. The public
readers are spec facts (spec.py): their answers are recorded in spec_facts.txt and replayed from there, so they work
once rust-old/ is gone; library_lines, _code and _block read the text itself and run only inside a fact's live reading.
"""
import re
from pathlib import Path

import spec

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


@spec.fact("rustsrc.consts")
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


def _block(text, start):
    """The text from `start` (an opening brace's index) to its matching closing brace, exclusive of both."""
    depth = 0
    for k in range(start, len(text)):
        c = text[k]
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return text[start + 1:k]
    raise ValueError("unbalanced braces")


def _code(module):
    """A module's library code with line comments removed (doc comments included)."""
    return "\n".join(l.split("//")[0] for l in library_lines(SRC / f"{module}.rs"))


@spec.fact("rustsrc.enum_variants")
def enum_variants(module, enum):
    """The variants of `pub enum <enum>` in declaration order (unit variants only; anything else raises)."""
    code = _code(module)
    m = re.search(r"pub enum " + enum + r"\s*\{", code)
    if not m:
        raise ValueError(f"{module}: no enum {enum}")
    body = re.sub(r"#\[[^\]]*\]", "", _block(code, m.end() - 1))
    names = [t.strip() for t in body.split(",") if t.strip()]
    for n in names:
        if not re.fullmatch(r"[A-Z][A-Za-z0-9]*", n):
            raise ValueError(f"{module}::{enum}: variant {n!r} is not a unit variant")
    return names


@spec.fact("rustsrc.struct_fields")
def struct_fields(module, name):
    """[(field, Rust type)] of `pub struct <name>` in <module>.rs, in declaration order (every field `pub`; extracted at
    its third user, metabolism, from growth's and taxonomy's emitters)."""
    lines = library_lines(SRC / f"{module}.rs")
    k = lines.index(next(l for l in lines if l.startswith(f"pub struct {name} {{")))
    out = []
    for l in lines[k + 1:]:
        if l.startswith("}"):
            return out
        s = l.split("//")[0].strip()
        if s.startswith("pub "):
            f, ty = s[4:].rstrip(",").split(": ", 1)
            out.append((f, ty))
        elif s and not s.startswith("#["):
            raise ValueError(f"{module}::{name}: a field this reader does not parse: {s!r}")
    raise ValueError(f"{module}::{name}: unterminated")


@spec.fact("rustsrc.const_fn_values")
def const_fn_values(module):
    """{name: value} of every `pub const fn <name>(…) -> u32` in <module>.rs whose body is one integer literal (comments
    removed); a `const fn -> u32` with any other body raises."""
    code = _code(module)
    out = {}
    for m in re.finditer(r"pub const fn (\w+)\((?:self)?\) -> u32\s*\{", code):
        body = _block(code, m.end() - 1).strip()
        if not re.fullmatch(r"[0-9]+", body):
            raise ValueError(f"{module}::{m.group(1)}: a const fn body that is no literal: {body!r}")
        out[m.group(1)] = int(body)
    return out


@spec.fact("rustsrc.method_match")
def method_match(module, ty, method):
    """`match self { Self::A | Self::B => value, … }` in `impl <ty>`'s `fn <method>(self)`: {variant: value text}.
    Every arm must name variants by `Self::`; a wildcard arm raises."""
    code = _code(module)
    m = re.search(r"pub (?:const )?fn " + method + r"\(self\)[^{]*\{", code)
    if not m:
        raise ValueError(f"{module}: no fn {method}(self)")
    body = _block(code, m.end() - 1)
    mm = re.search(r"match self\s*\{", body)
    arms = _block(body, mm.end() - 1)
    out = {}
    for lhs, rhs in re.findall(r"((?:\|?\s*Self::[A-Za-z0-9]+\s*)+)=>\s*([^,]+),", arms):
        for v in re.findall(r"Self::([A-Za-z0-9]+)", lhs):
            if v in out:
                raise ValueError(f"{module}::{ty}::{method}: {v} twice")
            out[v] = rhs.strip()
    if "_ =>" in arms:
        raise ValueError(f"{module}::{ty}::{method}: a wildcard arm")
    return out


@spec.fact("rustsrc.fn_match")
def fn_match(module, fn, enum):
    """`match <arg> { <path>::<enum>::A | … => value, … }` in the free function `pub (const) fn <fn>(…)`: {variant:
    value text}. Every arm names its variants by `<enum>::`; a wildcard arm raises (bridge.rs's stage tables, M7
    part 1)."""
    code = _code(module)
    m = re.search(r"pub (?:const )?fn " + fn + r"\([^)]*\)[^{]*\{", code)
    if not m:
        raise ValueError(f"{module}: no fn {fn}")
    body = _block(code, m.end() - 1)
    mm = re.search(r"match \w+\s*\{", body)
    arms = _block(body, mm.end() - 1)
    out = {}
    for lhs, rhs in re.findall(r"((?:\|?\s*(?:\w+::)*" + enum + r"::[A-Za-z0-9]+\s*)+)=>\s*([^,]+),", arms):
        for v in re.findall(enum + r"::([A-Za-z0-9]+)", lhs):
            if v in out:
                raise ValueError(f"{module}::{fn}: {v} twice")
            out[v] = rhs.strip()
    if "_ =>" in arms:
        raise ValueError(f"{module}::{fn}: a wildcard arm")
    return out


@spec.fact("rustsrc.codon_arms")
def codon_arms():
    """genetics::decode_codon's arms: {codon (uppercase ASCII): AminoAcid variant}; every one of the 64 exactly once."""
    code = _code("genetics")
    m = re.search(r"fn decode_codon\([^)]*\)[^{]*\{", code)
    body = _block(code, m.end() - 1)
    out = {}
    for lhs, variant in re.findall(r"((?:\|?\s*b\"[ACGT]{3}\"\s*)+)=>\s*Ok\(AminoAcid::([A-Za-z]+)\)", body):
        for codon in re.findall(r"b\"([ACGT]{3})\"", lhs):
            if codon in out:
                raise ValueError(f"codon {codon} twice")
            out[codon] = variant
    if len(out) != 64:
        raise ValueError(f"decode_codon covers {len(out)} codons, not 64")
    return out


@spec.fact("rustsrc.one_letter_arms")
def one_letter_arms():
    """AminoAcid::from_one_letter's arms (after `to_ascii_uppercase`): {char: variant}."""
    code = _code("genetics")
    m = re.search(r"pub fn from_one_letter\([^)]*\)[^{]*\{", code)
    body = _block(code, m.end() - 1)
    if "code.to_ascii_uppercase()" not in body:
        raise ValueError("from_one_letter no longer upper-cases its input")
    return dict(re.findall(r"'(.)'\s*=>\s*Ok\(Self::([A-Za-z]+)\)", body))
