#!/usr/bin/env python3
"""The Rust-test ledger (port plan §6, M8): every test of the Rust spec is ported, with nothing deferred.

    python3 -I -B scripts/rust_test_ledger.py .           # write docs/development/rust-test-ledger.md
    python3 -I -B scripts/rust_test_ledger.py . --check   # exit 1 if the ledger is stale or a due test is unported

Adapted from rasayan's scripts/rust_test_ledger.py (ushma's before it). It lists each `#[test]` of jivanu 1.1.0's
src/*.rs and tests/{integration,validation}.rs, as recorded in the spec's facts (spec_facts.txt; the source was
rust-old/ until 2026-12-03, ADR 008). A Cyrius test function names the Rust tests it ports in its doc
comment, one or more lines of

    # rust <file under rust-old/>: <test>, <test>, ...

and a Rust test whose assertions are spread over several groups is named by each. A test is due when its module's
milestone has come (PORTED); a test of rust-old/tests/ when every module it calls is PORTED, read from its body (a
`module::` path: both files write `growth::monod_kinetics` or `jivanu::growth::doubling_time`). A due test with no
port is an error, as is a marker naming no Rust test. Tests not yet due are counted under their milestone. Outside
this ledger: lib.rs's doc test (Monod kinetics and the doubling time), ported at M2 part 1a in tests/growth.tcyr
(`doc_example`), and the example (`examples/basic.rs`), ported at M8 as docs/examples/basic.cyr with its output in
basic.expected.
"""
import re
import sys
from pathlib import Path

root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(Path(__file__).resolve().parent / "oracle"))
import spec  # noqa: E402  (the spec's facts: the Rust tests read from rust-old/, in spec_facts.txt)
check = "--check" in sys.argv[2:]
out_path = root / "docs/development/rust-test-ledger.md"

PORTED = ["error", "rng", "growth", "biofilm", "taxonomy", "lp", "metabolism", "genetics", "epidemiology", "pharmacokinetics",
          "resistance", "stochastic", "bridge"]
MILESTONE = {
    "error": "M1", "rng": "M1",
    "growth": "M2", "biofilm": "M2", "taxonomy": "M2",
    "lp": "M3", "metabolism": "M3",
    "genetics": "M4",
    "epidemiology": "M5", "pharmacokinetics": "M5", "resistance": "M5",
    "stochastic": "M6",
    "bridge": "M7",
}
TEST_FILES = ["tests/integration.rs", "tests/validation.rs"]
MODULE_RE = re.compile(r"\b(" + "|".join(MILESTONE) + r")::")


@spec.fact("rust_test_ledger.rust_tests")
def rust_tests(rel):
    """(name, [the jivanu modules its body calls, sorted]) of each #[test] in rust-old/<rel> (a `#[cfg(feature = …)]`
    between them is allowed). A spec fact: the names and the modules are recorded, never the body."""
    src = (spec.RUST / rel).read_text()
    out = []
    for m in re.finditer(r"#\[test\]\s*\n(?:\s*#\[[^\]]*\]\s*\n)*\s*fn (\w+)\(\)[^{]*\{", src):
        depth, i = 1, m.end()
        while depth and i < len(src):
            depth += {"{": 1, "}": -1}.get(src[i], 0)
            i += 1
        out.append((m.group(1), sorted(set(MODULE_RE.findall(src[m.end():i])))))
    return out


@spec.fact("rust_test_ledger.rust_files")
def rust_files():
    """rust-old/src/*.rs below rust-old/, sorted."""
    return sorted(str(p.relative_to(spec.RUST)) for p in (spec.RUST / "src").glob("*.rs"))


def markers():
    """(rust file, test) -> [(cyrius file, fn)], and the markers' own problems."""
    found, problems = {}, []
    for path in sorted((root / "tests").glob("*.tcyr")):
        pending = []
        for n, line in enumerate(path.read_text().splitlines(), 1):
            m = re.match(r"# rust (\S+): (.+)$", line)
            if m:
                pending += [(m.group(1), t.strip(), n) for t in m.group(2).split(",") if t.strip()]
                continue
            fm = re.match(r"fn (\w+)\(", line)
            if fm and pending:
                for rel, t, at in pending:
                    found.setdefault((rel, t), []).append((path.name, fm.group(1)))
                pending = []
            elif not line.startswith("#") and pending:
                problems.append(f"tests/{path.name}:{pending[0][2]}: a `# rust` marker not followed by its fn")
                pending = []
    return found, problems


ported, errors = markers()
files = rust_files() + TEST_FILES
rows, all_tests = [], set()
for rel in files:
    tests = rust_tests(rel)
    if not tests:
        continue
    mod = rel[len("src/"):-3] if rel.startswith("src/") else None
    counts = {"ported": 0, "due": 0, "later": {}}
    for name, used_modules in tests:
        all_tests.add((rel, name))
        if mod is not None:
            due, ms = mod in PORTED, MILESTONE[mod]
        else:
            used = set(used_modules)
            due = used <= set(PORTED)
            ms = max((MILESTONE[u] for u in used), default="M1")
        if (rel, name) in ported:
            counts["ported"] += 1
        elif due:
            counts["due"] += 1
            errors.append(f"rust-old/{rel}: {name} is due ({ms}) and has no `# rust` marker")
        else:
            counts["later"][ms] = counts["later"].get(ms, 0) + 1
    rows.append((rel, len(tests), counts))
for (rel, name), where in sorted(ported.items()):
    if (rel, name) not in all_tests:
        errors.append(f"tests/{where[0][0]} {where[0][1]}: names rust-old/{rel} {name}, which is no Rust test")

total = sum(r[1] for r in rows)
n_ported = sum(r[2]["ported"] for r in rows)
later = {}
for _, _, c in rows:
    for ms, k in c["later"].items():
        later[ms] = later.get(ms, 0) + k
md = [
    "# Rust-test ledger",
    "",
    "> **Generated** by `python3 -I -B scripts/rust_test_ledger.py .`; `--check` gates it (port plan §6). Every test",
    "> of the Rust spec (jivanu 1.1.0; its tests as recorded facts, ADR 008) ports to a Cyrius test whose doc comment",
    "> names it (`# rust <file>: <test>`), at its module's milestone. Nothing is deferred: a test not ported yet is one",
    "> whose milestone hasn't come. The golden corpus (`tests/golden/`) checks every ported function on its grid",
    "> besides.",
    "> Outside it: lib.rs's doc test, ported in `tests/growth.tcyr` (`doc_example`, M2 part 1a), and",
    "> `examples/basic.rs`, ported at M8 as `docs/examples/basic.cyr`, its output gated against `basic.expected`.",
    "",
    f"**{total} Rust tests:** {n_ported} ported; "
    + (", ".join(f"{k} at {ms}" for ms, k in sorted(later.items())) or "none left") + ".",
    "",
    "| Rust file | Tests | Ported | Due, unported | Later (milestone) |",
    "|---|---:|---:|---:|---|",
]
for rel, n, c in rows:
    lt = ", ".join(f"{k} ({ms})" for ms, k in sorted(c["later"].items())) or "—"
    md.append(f"| `{rel}` | {n} | {c['ported']} | {c['due']} | {lt} |")
n_due = sum(r[2]["due"] for r in rows)
md += [f"| **Total** | **{total}** | **{n_ported}** | **{n_due}** | |", "", "## Where each is ported", ""]
md += ["| Rust test | Cyrius test |", "|---|---|"]
for (rel, name), where in sorted(ported.items()):
    if (rel, name) in all_tests:
        md.append(f"| `{rel}` `{name}` | " + ", ".join(f"`tests/{f}` `{fn}`" for f, fn in where) + " |")
md.append("")
text = "\n".join(md)

for e in errors:
    print("LEDGER  ", e)
if check:
    old = out_path.read_text() if out_path.exists() else ""
    if old != text:
        print(f"STALE    {out_path.relative_to(root)} (regenerate: python3 -I -B scripts/rust_test_ledger.py .)")
        errors.append("stale")
else:
    out_path.write_text(text)
print(f"rust-test ledger: {total} Rust tests, {n_ported} ported, {sum(later.values())} later; {len(errors)} problem(s)")
sys.exit(1 if errors else 0)
