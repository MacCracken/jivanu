"""Checks the output of jivanu's gates and CI: one rule for both (jivanu 2.0.1, audit T1, T2, T3, T5, T7).

scripts/gates.sh and .github/workflows/ci.yml run the same compiles and test runs; each reads their logs here, so the
two can't drift into different rules (the M7 CI failures were a check written twice). Usage, from the repo root:

    python3 -I -B scripts/check_logs.py warnings LOG... [--allow REGEX]   # no `warning:` line (bar REGEX's)
    python3 -I -B scripts/check_logs.py test LOG                           # one whole `cyrius test` run, clean
    python3 -I -B scripts/check_logs.py compare LOG LOG...                 # the same run on every target
    python3 -I -B scripts/check_logs.py vet LOG...                         # `cyrius vet`: nothing untrusted or missing

- warnings: any line carrying `warning:` fails, wherever it comes from (lib/ included): a compiler warning is a bug
  (CLAUDE.md). `--allow` exempts the lines one probe is known to carry; none uses it since jivanu 2.0.3 (p6's
  static-data advisory, which kimiya 2.0.2's const tables took away).
- test: no warning line; one "N passed, 0 failed (N total)" line for each test file that asserts (every tests/*.tcyr
  but the parity harnesses) and the run's own "F passed, 0 failed" with F the number of test files — a wine or qemu run
  cut short under load can exit 0 without them; and the parity summary lines exactly tests/parity.expected's.
- compare: the first log against each other one, line for line, apart from the build notes, the timings, wine's own
  `wine:` messages (a fresh prefix announces itself) and the f64_exp / f64_ln builtin shadow lines (x87 on x86_64,
  the polyfills on aarch64; port-parity.md §2).
- vet: each log has the summary line `N deps, 0 untrusted, 0 missing` (`cyrius vet` exits 0 either way).

Exit status 0 when every check holds, 1 when one fails, 2 on a usage error. In GitHub Actions (GITHUB_ACTIONS=true)
each failure is also printed as an `::error::` workflow command: annotations are public through the REST API, where a
job's log needs admin rights, so a failing CI step says what failed to anyone (2.0.1). Stdlib only."""

import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXPECTED = os.path.join(ROOT, "tests", "parity.expected")
WARNING = "warning:"
FILE_SUMMARY = re.compile(r"^(\d+) passed, (\d+) failed \((\d+) total\)$")
RUN_SUMMARY = re.compile(r"^(\d+) passed, (\d+) failed$")
PARITY = re.compile(r"^=== parity summary: ")
UNGATED = re.compile(r"^note:|^ +note: CYRIUS_TARGET_WIN|^wine: |~ f64_(exp|ln) builtin|\([0-9.]+ ?m?s\)")
VET = re.compile(r"^\d+ deps, 0 untrusted, 0 missing$")
ANNOTATE = os.environ.get("GITHUB_ACTIONS") == "true"
ANNOTATIONS = 10              # GitHub keeps 10 error annotations a step


def fail(msg):
    """Prints a failure, and in GitHub Actions also as an error annotation (escaped as workflow commands require)."""
    global ANNOTATIONS
    print(msg)
    if ANNOTATE and ANNOTATIONS > 0:
        ANNOTATIONS -= 1
        esc = msg.replace("%", "%25").replace("\r", "%0D").replace("\n", "%0A")
        print(f"::error title=check_logs::{esc}")


def lines(path):
    """The log's lines, without the carriage returns wine leaves."""
    with open(path, encoding="utf-8", errors="replace") as f:
        return [ln.rstrip("\r\n").rstrip("\r") for ln in f]


def warnings(paths, allow):
    bad = 0
    for path in paths:
        for k, ln in enumerate(lines(path), 1):
            if WARNING in ln and not (allow and re.search(allow, ln)):
                fail(f"{path}:{k}: {ln}")
                bad += 1
    print(f"check_logs: {bad} warning line(s) in {len(paths)} log(s)")
    return 1 if bad else 0


def test(path):
    text = lines(path)
    with open(EXPECTED, encoding="utf-8") as f:
        expected = sorted(ln.rstrip("\n") for ln in f if ln.strip() and not ln.startswith("#"))
    files = sorted(glob.glob(os.path.join(ROOT, "tests", "*.tcyr")))
    problems = []
    warns = [ln for ln in text if WARNING in ln]
    if warns:
        problems.append(f"{len(warns)} warning line(s), the first: {warns[0]}")
    per_file = [FILE_SUMMARY.match(ln) for ln in text]
    per_file = [m for m in per_file if m]
    want = len(files) - len(expected)
    if len(per_file) != want:
        problems.append(f"{len(per_file)} test-file summaries, not {want} (tests/*.tcyr bar the parity harnesses)")
    for m in per_file:
        if m.group(2) != "0" or m.group(1) != m.group(3):
            problems.append(f"a test file's summary: {m.group(0)}")
    runs = [m for m in (RUN_SUMMARY.match(ln) for ln in text) if m]
    if len(runs) != 1 or runs[0].group(1) != str(len(files)) or runs[0].group(2) != "0":
        got = "; ".join(m.group(0) for m in runs) or "none"
        problems.append(f"the run's summary is {got}, not \"{len(files)} passed, 0 failed\"")
    parity = sorted(ln for ln in text if PARITY.match(ln))
    if parity != expected:
        problems.append("the parity summaries differ from tests/parity.expected:")
        problems += [f"  got:  {ln}" for ln in parity] + [f"  want: {ln}" for ln in expected]
    for p in problems:
        fail(f"{path}: {p}")
    if problems:
        return 1
    print(f"check_logs: {path}: {len(files)} test files clean, {len(expected)} parity summaries as expected")
    return 0


def compare(paths):
    base = [ln for ln in lines(paths[0]) if not UNGATED.search(ln)]
    bad = 0
    for path in paths[1:]:
        other = [ln for ln in lines(path) if not UNGATED.search(ln)]
        if other == base:
            print(f"check_logs: {path} is {paths[0]} line for line ({len(base)} gated lines)")
            continue
        bad += 1
        k = next((i for i, (a, b) in enumerate(zip(base, other)) if a != b), min(len(base), len(other)))
        fail(f"check_logs: {path} differs from {paths[0]} at gated line {k + 1} ({len(other)} lines against "
             f"{len(base)}):\n  {paths[0]}: {base[k] if k < len(base) else '(end)'}\n"
             f"  {path}: {other[k] if k < len(other) else '(end)'}")
    return 1 if bad else 0


def vet(paths):
    bad = 0
    for path in paths:
        summary = [ln for ln in lines(path) if VET.match(ln)]
        if len(summary) == 1:
            print(f"check_logs: {path}: {summary[0]}")
        else:
            fail(f"check_logs: {path}: no `N deps, 0 untrusted, 0 missing` line")
            bad += 1
    return 1 if bad else 0


def main(argv):
    if len(argv) < 2:
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    cmd, args = argv[0], argv[1:]
    if cmd == "warnings":
        allow = None
        if "--allow" in args:
            k = args.index("--allow")
            if k + 1 >= len(args):
                return 2
            allow = args[k + 1]
            args = args[:k] + args[k + 2:]
        return warnings(args, allow) if args else 2
    if cmd == "test" and len(args) == 1:
        return test(args[0])
    if cmd == "compare" and len(args) >= 2:
        return compare(args)
    if cmd == "vet":
        return vet(args)
    print(f"check_logs: unknown command or arguments: {' '.join(argv)}", file=sys.stderr)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
