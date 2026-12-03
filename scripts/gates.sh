#!/usr/bin/env bash
# jivanu — the full gate run (port plan §4 step 8, §6): the reference side, the build and bundles, the parity corpus on
# three targets, benchmarks, hygiene, the lock and the audit. Adapted from rasayan's scripts/gates.sh (ushma's and
# kimiya's before it). CI (.github/workflows/ci.yml) runs the same steps, split into jobs (audit D4). No Rust is run
# anywhere (ADR 004).
#
#   bash scripts/gates.sh                                   # logs in build/gates/ (gitignored)
#   bash scripts/gates.sh > build/gates/gates.log 2>&1      # the whole run in one file
#
# Rules (CLAUDE.md, port plan §4 step 8):
# - everything is written under the repo (build/ is gitignored), never /tmp;
# - steps run one at a time: never two wine or qemu processes at once, and wine on its own prefix (build/wine);
# - a wine run can be truncated under load and still exit 0, so every test log must carry its summary lines, and the
#   parity summaries — one per harness: tests/parity.tcyr ([lib]) and tests/parity_kimiya.tcyr ([lib.kimiya]'s
#   bridges, which link kimiya; M7 part 2) — must be tests/parity.expected's lines on every target;
# - one warning rule for every compile (any `warning:` line fails), and the logs are read by scripts/check_logs.py,
#   which CI calls too, so the gates and CI can't drift apart (jivanu 2.0.1, audit T2, T3, T7);
# - nothing is staged: the maintainer does all git.
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
OUT="${OUT:-$ROOT/build/gates}"
case "$OUT" in
    /*) ;;
    *) OUT="$ROOT/$OUT" ;;
esac
case "$OUT" in
    "$ROOT"/*) ;;
    *) echo "gates.sh: OUT must be under the repo ($ROOT), not $OUT"; exit 2 ;;
esac
mkdir -p "$OUT"
cd "$ROOT" || exit 2

# wine runs on a prefix of its own under build/. By default every wine session of the user shares ~/.wine and its one
# wineserver, so another project's gates running wine at the same time cut this run's PE output short: four test files
# printed nothing and exited 0 while two other projects' gates ran (jivanu 2.0.1). Created once, outside every log.
export WINEPREFIX="$ROOT/build/wine" WINEDEBUG=-all
if [ ! -f "$WINEPREFIX/system.reg" ]; then
    WINEDLLOVERRIDES='mscoree=;mshtml=' wine wineboot --init > "$OUT/wineboot.log" 2>&1 \
        || { echo "gates.sh: wineboot failed (build/gates/wineboot.log)"; exit 2; }
    wineserver -w
fi

# Every Cyrius source CI's checks job formats, lints and doc-checks (the same list, read by exit status).
shopt -s nullglob
SOURCES=(src/*.cyr tests/*.cyr tests/*.tcyr tests/*.bcyr tests/*.fcyr scripts/probes/*.cyr docs/examples/*.cyr)
shopt -u nullglob

FAILED=()
TIMES=()
T0=$(date +%s)
now() { date +%s.%N; }
elapsed() { awk -v a="$1" -v b="$2" 'BEGIN { printf "%.1f", b - a }'; }
run() { # PAT=<grep -E> [TAILN=n] run <cmd...>
    echo "=== $*"
    local s e rc
    s=$(now)
    "$@" > "$OUT/step.out" 2>&1
    rc=$?
    e=$(now)
    grep -v '^note:' "$OUT/step.out" | grep -iE "${PAT:-.}" | tail -"${TAILN:-4}"
    echo "--- exit $rc ($(elapsed "$s" "$e") s)"
    TIMES+=("$(elapsed "$s" "$e") s  $*")
    [ "$rc" -eq 0 ] || FAILED+=("$* (exit $rc)")
}
# The last step's output carries no `warning:` line (scripts/check_logs.py: the rule CI applies).
nowarn() { # nowarn <label>
    python3 -I -B scripts/check_logs.py warnings "$OUT/step.out" || FAILED+=("$1 (warning lines)")
}
# What git sees of the tree, and every untracked file's hash: gen.py --write must leave it as it found it.
tree_state() {
    git status --porcelain=v1 --untracked-files=all
    git diff HEAD
    git ls-files -z -o --exclude-standard | xargs -0 -r sha256sum
}

# ── 1. The reference: the corpus from Python + MPFR, checked against the independent model (ADR 004) ───────────────
PAT='self-checks|Error|assert' run python3 -I -B scripts/oracle/mpfr.py
# gen.py --write rewrites the committed generated sources: they must come out byte-identical (the spec reading and
# the emitters have not drifted from what is committed), and it may write no file beyond the gitignored corpus. The
# whole tree is compared, so no list of its outputs is kept by hand (audit T9).
tree_state > "$OUT/tree.before"
PAT='rows|wrote|error|Traceback' TAILN=6 run python3 -I -B scripts/oracle/gen.py --write .
tree_state > "$OUT/tree.after"
tree_same() {
    if cmp -s "$OUT/tree.before" "$OUT/tree.after"; then
        echo "gen.py --write: the tree is as it was"
    else
        echo "gen.py --write changed the tree:"
        diff "$OUT/tree.before" "$OUT/tree.after" | head -20
        return 1
    fi
}
PAT='tree|^[<>]' TAILN=12 run tree_same
PAT='check:|differs|missing' run python3 -I -B scripts/oracle/gen.py --check .
PAT='rows|disagree|validate:' TAILN=6 run python3 -I -B scripts/oracle/validate.py .
PAT='digest|differs|missing' run python3 -I -B scripts/oracle/gen.py --digests .
PAT='cells|differ|failed' run python3 -I -B scripts/oracle/probe_tables.py . --all-targets
# The vendored primitives are kimiya 2.0.1's and pramana 2.0.1's, renamed (src/mathx*.cyr; ADR 006); against the tags
# where the siblings are checked out, against the recorded sha256 where not (as in CI; audit T6).
PAT='vendor_mathx|stale|differ' run python3 -I -B scripts/vendor_mathx.py . --check
# The shortest-digit printer is impetus 2.0.0's JSON form, renamed, and the same code as rasayan's (src/fmtf.cyr; ADR 007).
PAT='vendor_fmtf|stale|differ' run python3 -I -B scripts/vendor_fmtf.py . --check
math_check() {
    rm -f build/p0_math
    cyrius build scripts/probes/p0_math.cyr build/p0_math || return 1
    ./build/p0_math > build/p0_math.out || return 1
    python3 -I -B scripts/probes/p0_math_check.py build/p0_math.out
}
PAT='lines;|FAILED|warn|error' run math_check
nowarn math_check

# ── 2. Build and bundles ────────────────────────────────────────────────────────────────────────────────────────────
PAT='OK|error|warn|FAIL' run cyrius build src/main.cyr build/jivanu
nowarn "cyrius build"
# Every bundle: [lib] (dist/jivanu.cyr) and [lib.kimiya] (dist/jivanu-kimiya.cyr). --check is read-only: dist/ is
# committed and must be current.
PAT='current|stale|differ|error|checked' TAILN=4 run cyrius distlib --check
# The include audit of what a consumer vendors: each bundle includes only lib/, nothing untrusted or missing (audit
# T5; src/main.cyr, the scaffold, includes nothing). `cyrius vet` exits 0 either way, so its summary line is read.
vet_bundles() {
    local b rc=0
    for b in dist/jivanu.cyr dist/jivanu-kimiya.cyr; do
        cyrius vet "$b" > "$OUT/vet.$(basename "$b" .cyr).log" 2>&1 || rc=1
    done
    python3 -I -B scripts/check_logs.py vet "$OUT/vet.jivanu.log" "$OUT/vet.jivanu-kimiya.log" || rc=1
    return $rc
}
PAT='check_logs' run vet_bundles
# The example (M8 part 1): docs/examples/basic.cyr (rust-old/examples/basic.rs) on dist/jivanu.cyr, as a consumer
# builds it, with no warning line, its output byte-identical to docs/examples/basic.expected (gen.py writes it from
# the same calls on the golden models) on x86_64 ELF, aarch64 (qemu) and PE (wine), one target at a time.
mkdir -p build/examples
example() {
    local t exe flag rc=0
    for t in elf aarch64 win; do
        case $t in
            elf) flag=(); exe=(build/examples/basic.elf) ;;
            aarch64) flag=(--aarch64); exe=(qemu-aarch64 build/examples/basic.aarch64) ;;
            win) flag=(--win); exe=(wine build/examples/basic.win) ;;
        esac
        rm -f "build/examples/basic.$t"
        cyrius build "${flag[@]}" docs/examples/basic.cyr "build/examples/basic.$t" > "build/examples/build.$t" 2>&1 \
            || return 1
        cat "build/examples/build.$t"
        WINEDEBUG=-all "${exe[@]}" > "build/examples/basic.$t.out" 2> /dev/null || return 1
        # Wine's server outlives the program by a few seconds; wait it out, so no wine session overlaps the next.
        [ "$t" = win ] && wineserver -w
        if cmp -s "build/examples/basic.$t.out" docs/examples/basic.expected; then
            echo "basic.expected: identical on $t"
        else
            echo "basic.expected: differs on $t"
            rc=1
        fi
    done
    return $rc
}
PAT='identical|differs|warn|error' TAILN=6 run example
nowarn "docs/examples/basic.cyr"

# ── 3. The parity corpus on every target, one at a time: ELF, ELF --bounds, PE (wine), aarch64 (qemu) ─────────────
for t in '' --bounds --win --aarch64; do
    log="$OUT/test${t:-_elf}.log"
    echo "=== cyrius test $t"
    s=$(now)
    # The files named in the glob's sorted order: `cyrius test` alone walks tests/ in the directory's listing order,
    # which is the filesystem's (ext4 hashes names with a per-filesystem seed), so two runs' logs could differ in order
    # alone (jivanu 2.0.1).
    cyrius test $t tests/*.tcyr > "$log" 2>&1
    rc=$?
    e=$(now)
    echo "--- exit $rc ($(elapsed "$s" "$e") s)"
    TIMES+=("$(elapsed "$s" "$e") s  cyrius test $t")
    [ "$rc" -eq 0 ] || FAILED+=("cyrius test $t (exit $rc)")
    # No warning line, every test file's summary clean, the parity summaries tests/parity.expected's (audit T1).
    python3 -I -B scripts/check_logs.py test "$log" || FAILED+=("cyrius test $t (scripts/check_logs.py test)")
done
# The same run on every target: the same lines apart from the build notes, the timings and the ungated f64_exp /
# f64_ln builtin shadow lines (x87 on x86_64, the polyfills on aarch64: port-parity.md §2).
echo "=== four runs, three targets: the same lines"
python3 -I -B scripts/check_logs.py compare "$OUT/test_elf.log" "$OUT/test--bounds.log" "$OUT/test--win.log" \
    "$OUT/test--aarch64.log" || FAILED+=("cyrius test output differs across targets")

# ── 4. Benchmarks, fuzzing, coverage, hygiene, lock, audit ───────────────────────────────────────────────────────
PAT='passed|failed|ns avg' TAILN=6 run cyrius bench
grep -qE '[1-9][0-9]* passed, 0 failed' "$OUT/step.out" || FAILED+=("cyrius bench (no clean summary)")
nowarn "cyrius bench"
PAT='passed|failed|FAIL|fuzz:' run cyrius fuzz --poison --bounds
nowarn "cyrius fuzz"
PAT='Functions executed|failed|below' run cyrius coverage --exec --min 80
# Format, lint and docs on CI's file list, each read by its exit status (audit T7: a crash no longer passes a grep).
fmt_sources() { cyrius fmt --check "${SOURCES[@]}"; }
lint_sources() { cyrius lint --exit-with-count "${SOURCES[@]}"; }
doc_sources() { cyrius doc --check "${SOURCES[@]}"; }
PAT='.' TAILN=2 run fmt_sources
PAT='warnings total|warn line' TAILN=4 run lint_sources
PAT='[1-9][0-9]* undocumented|undocumented:' TAILN=4 run doc_sources
PAT='.' TAILN=2 run cyrius deps --features chemistry --locked
# Read by its own exit status: never piped (a pipe would report the last command's status).
PAT='ok:|FAIL|error|passed|failed' TAILN=6 run cyrius audit

# ── 5. The probes (M0 step 9) and parity bookkeeping (M1) ───────────────────────────────────────────────────────────
# The M0 step 9 probes (scripts/probes/run.sh says what each checks): p1 and p7 (JSON, M1 part 3) on three targets, p3
# against exact rationals, p4 / p5 / p6 their own claims, p8's diagnostics exactly.
PAT='probes:|FAILED|differ|identical|ok|mismatch' TAILN=15 run bash scripts/probes/run.sh --gate
PAT='MISSING|STALE|UNKNOWN|surface parity' run python3 -I -B scripts/surface_parity.py .
PAT='LEDGER|STALE|rust-test ledger' run python3 -I -B scripts/rust_test_ledger.py . --check

echo "=== staged (must be empty: the maintainer does all git)"
git diff --cached --name-only
[ -z "$(git diff --cached --name-only)" ] || FAILED+=("staged files (the maintainer does all git)")

echo "=== step times"
printf '  %s\n' "${TIMES[@]}"
echo "=== total $(( $(date +%s) - T0 )) s"
if [ "${#FAILED[@]}" -gt 0 ]; then
    echo "=== FAILED: ${#FAILED[@]} step(s)"
    printf '  %s\n' "${FAILED[@]}"
    exit 1
fi
echo "=== all steps exited 0"
