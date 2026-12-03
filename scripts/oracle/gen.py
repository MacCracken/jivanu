"""Writes the golden corpus, tests/golden/<module>.tsv, from accurate Python models of jivanu 1.1.0 (ADR 004): the
spec's operation order in binary64, every primitive correctly rounded (MPFR, mpfr.py). No Rust is run.

    python3 -I -B scripts/oracle/gen.py --write .               # write tests/golden/ and the generated src/*.cyr data
    python3 -I -B scripts/oracle/gen.py --write . --only math   # some modules
    python3 -I -B scripts/oracle/gen.py --check .               # regenerate in memory; byte-identical to what is on disk
    python3 -I -B scripts/oracle/gen.py --digests .             # tests/golden/ against scripts/oracle/digests.txt
    python3 -I -B scripts/oracle/gen.py --write-digests .       # record them (after --write and validate.py)

The corpus is generated, never committed (tests/golden/ is in .gitignore); its digests are (P3). One emitter per
golden module, scripts/oracle/emit/m_<module>.py, each returning a golden.Module. The extras, emit/x_<name>.py, write
committed files outside the corpus (the example's expected output, M8), checked byte for byte as the data files are."""
import hashlib
import importlib
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE / "emit"))

import mpfr  # noqa: E402  (after the path set-up)

# Emission order; tests/golden/modules.txt lists them for the parity harness.
MODULES = ["biofilm", "bridge", "bridge_kimiya", "constants", "epidemiology", "error", "genetics", "genetics_tables",
           "growth", "json", "lp", "math",
           "metabolism", "numerics", "pharmacokinetics", "resistance", "rng", "stochastic", "taxonomy"]

# Committed files from the same models, outside the corpus: emit/x_<name>.py's files() -> {path: text}.
EXTRAS = ["example"]

DIGEST_HEAD = ("# sha256 of every file gen.py writes to tests/golden/ (ADR 004, P3). The corpus is never committed;\n"
               "# these digests are. Its values are correctly rounded, so they do not depend on the host's libm or\n"
               "# MPFR version: a mismatch is a changed generator, a changed spec reading, or an incorrect library.\n")


def emit(name):
    return importlib.import_module(f"m_{name}").emit()


def modules_txt():
    return "# jivanu golden corpus: one module per line; tests/parity.tcyr replays each\n" + "".join(
        f"{n}\n" for n in MODULES)


def digests(root):
    out = root / "tests" / "golden"
    return [f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n"
            for p in sorted(out.iterdir(), key=lambda p: p.name) if p.is_file()]


def check_digests(root, write):
    path = HERE / "digests.txt"
    got = digests(root)
    if write:
        path.write_text(DIGEST_HEAD + "".join(got), encoding="utf-8")
        print(f"wrote scripts/oracle/digests.txt ({len(got)} files)")
        return 0
    want = [l for l in path.read_text(encoding="utf-8").splitlines(keepends=True) if not l.startswith("#")]
    if got == want:
        print(f"tests/golden/: {len(got)} files, every digest as recorded")
        return 0
    names = {l.split()[1]: l for l in want}
    for l in got:
        if names.pop(l.split()[1], None) != l:
            print("differs or unrecorded:", l.split()[1])
    for n in names:
        print("missing:", n)
    return 1


def main(argv):
    args = [a for a in argv[1:] if not a.startswith("--")]
    root = Path(args[0] if args else ".").resolve()
    if "--digests" in argv or "--write-digests" in argv:
        return check_digests(root, "--write-digests" in argv)
    write = "--write" in argv
    check = "--check" in argv
    if write == check:
        print(__doc__)
        return 2
    only = argv[argv.index("--only") + 1].split(",") if "--only" in argv else MODULES
    mpfr.self_checks()
    print(f"MPFR {mpfr.VERSION}: self-checks pass")
    out = root / "tests" / "golden"
    out.mkdir(parents=True, exist_ok=True)
    files = {}
    for name in [n for n in only if n in MODULES]:
        t0 = time.time()
        m = emit(name)
        if isinstance(m, tuple):              # (rows, {committed data file: text})
            m, data = m
            for rel, text in data.items():
                files[root / rel] = text if text.endswith("\n") else text + "\n"
        files[out / f"{name}.tsv"] = m.render()
        print(f"{name}: {len(m)} rows ({time.time() - t0:.1f} s)")
    for name in EXTRAS:
        if "--only" not in argv or name in only:
            for rel, text in importlib.import_module(f"x_{name}").files().items():
                files[root / rel] = text
    # Always the full list (with --only too): the harness and validate.py replay exactly these modules.
    files[out / "modules.txt"] = modules_txt()
    bad = 0
    for path, text in files.items():
        rel = path.relative_to(root)
        if write:
            path.write_text(text, encoding="utf-8")
            print(f"wrote {rel}")
        elif not path.exists():
            print(f"missing: {rel} (run --write)")
            bad += 1
        elif path.read_text(encoding="utf-8") != text:
            print(f"differs: {rel}")
            bad += 1
    if check:
        print("check: " + ("every file byte-identical" if not bad else f"{bad} file(s) differ"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
