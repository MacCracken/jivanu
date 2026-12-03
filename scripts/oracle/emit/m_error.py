"""tests/golden/error.tsv: error.rs (M1 part 1), read from rust-old's source text.

Rows (class A): the four JivanuError variants by code (ADR 005 row 1: the codes follow Rust's variant order from 1);
the crate-private validators `validate_finite`, `validate_positive` and `validate_non_negative` over the special
values and their edges (Ok(()) is an empty output list; a failure is `E:ComputationError`, as Rust's); and
`trajectory_capacity` over step counts around its ceiling, `isize::MAX as usize / 64`, and the u64 edges (a step count
is a u64, written as unsigned decimal)."""
import math
import re

import golden as g
import rustsrc
import spec

SPECIAL = [0x0, 1 << 63, 0x3FF0000000000000, 0xBFF0000000000000, 0x1, 0x8000000000000001, 0x0010000000000000,
           0x7FEFFFFFFFFFFFFF, 0xFFEFFFFFFFFFFFFF, 0x7FF0000000000000, 0xFFF0000000000000, 0x7FF8000000000000,
           0xFFF8000000000000, 0x3E112E0BE826D695, 0xBE112E0BE826D695]


@spec.fact("m_error.variants")
def variants():
    """JivanuError's variants in declaration order."""
    code = "\n".join(rustsrc.library_lines(rustsrc.SRC / "error.rs"))
    body = code[code.index("pub enum JivanuError"):]
    body = body[:body.index("\n}")]
    names = re.findall(r"^\s+([A-Z][A-Za-z]+)\(String\),", body, re.M)
    if len(names) != body.count("(String)"):
        raise ValueError("error.rs: a JivanuError variant this reader does not parse")
    return names


@spec.fact("m_error.error_rs_rules_hold")
def _rules_hold():
    """The drift guard: error.rs's capacity rule and validators are the ones modelled (a spec fact: True once
    checked)."""
    code = "\n".join(rustsrc.library_lines(rustsrc.SRC / "error.rs"))
    if ".filter(|&n| n <= isize::MAX as usize / 64)" not in code or ".checked_add(1)" not in code:
        raise ValueError("error.rs: trajectory_capacity changed")
    for fn, rule in (("validate_finite", "if value.is_finite() {"), ("validate_positive", "if value > 0.0 {"),
                     ("validate_non_negative", "if value >= 0.0 {")):
        if rule not in code:
            raise ValueError(f"error.rs: {fn} changed")
    return True


def ceiling():
    """trajectory_capacity's limit, isize::MAX / 64."""
    _rules_hold()
    return ((1 << 63) - 1) // 64


def emit():
    m = g.Module("error")
    for k, name in enumerate(variants(), 1):
        m.row("enum JivanuError", "A", [g.i(k)], [g.s(name)], "ADR 005 row 1: the code of each Rust variant")
    err = [g.err("ComputationError")]
    for b in SPECIAL:
        x = g.from_bits(b)
        fin = math.isfinite(x)
        m.row("error::validate_finite", "A", [g.fb(b)], [] if fin else err)
        m.row("error::validate_positive", "A", [g.fb(b)], [] if fin and x > 0.0 else err)
        m.row("error::validate_non_negative", "A", [g.fb(b)], [] if fin and x >= 0.0 else err)
    cap = ceiling()
    m64 = (1 << 64) - 1
    for steps in (0, 1, 10, 1000, cap - 2, cap - 1, cap, cap + 1, 1 << 62, (1 << 63) - 1, 1 << 63, m64 - 1, m64):
        n = steps + 1
        out = [g.u(n)] if n <= m64 and n <= cap else err
        m.row("error::trajectory_capacity", "A", [g.u(steps)], out, f"ceiling isize::MAX as usize / 64 = {cap}")
    return m
