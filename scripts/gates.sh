#!/usr/bin/env bash
# jivanu — the full gate run (port plan §4 step 8, §6): the reference side, the build and bundles, the parity corpus on
# three targets, benchmarks, hygiene, the lock and the audit. Adapted from rasayan's scripts/gates.sh (ushma's and
# kimiya's before it). A step whose tooling doesn't exist yet is reported as SKIP with the milestone that brings it,
# never silently passed. No Rust is run anywhere (ADR 004).
#
#   bash scripts/gates.sh                                   # logs in build/gates/ (gitignored)
#   bash scripts/gates.sh > build/gates/gates.log 2>&1      # the whole run in one file
#
# Rules (CLAUDE.md, port plan §4 step 8):
# - everything is written under the repo (build/ is gitignored), never /tmp;
# - steps run one at a time: never two wine or qemu processes at once;
# - a wine run can be truncated under load and still exit 0, so every test log must carry its summary lines, and the
#   parity summaries — one per harness: tests/parity.tcyr ([lib]) and tests/parity_kimiya.tcyr ([lib.kimiya]'s
#   bridges, which link kimiya; M7 part 2) — must be the same lines on every target;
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

# Diagnostics that come from vendored lib/ (none at the pin so far). Anything else is jivanu's and fails the count.
KNOWN='^warning:lib/'
# The parity harnesses: [lib]'s and [lib.kimiya]'s (M7 part 2); each prints one summary line.
HARNESSES=2
# The generated sources gen.py writes (committed; the corpus beside them is not), and the example's expected output.
GENERATED='src/constants.cyr src/genetics_data.cyr src/growth_data.cyr src/biofilm_data.cyr src/taxonomy_data.cyr
           src/metabolism_data.cyr src/epidemiology_data.cyr src/pharmacokinetics_data.cyr
           src/resistance_data.cyr src/stochastic_data.cyr src/bridge_data.cyr docs/examples/basic.expected'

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
skip() { echo "=== SKIP: $*"; }

# ── 1. The reference: the corpus from Python + MPFR, checked against the independent model (ADR 004) ───────────────
PAT='self-checks|Error|assert' run python3 -I -B scripts/oracle/mpfr.py
# gen.py --write rewrites the committed generated sources: they must come out byte-identical (the spec reading and
# the emitters have not drifted from what is committed).
sha256sum $GENERATED > "$OUT/generated.sha256"
PAT='rows|wrote|error|Traceback' TAILN=6 run python3 -I -B scripts/oracle/gen.py --write .
PAT='OK|FAILED' run sha256sum -c "$OUT/generated.sha256"
PAT='check:|differs|missing' run python3 -I -B scripts/oracle/gen.py --check .
PAT='rows|disagree|validate:' TAILN=6 run python3 -I -B scripts/oracle/validate.py .
PAT='digest|differs|missing' run python3 -I -B scripts/oracle/gen.py --digests .
PAT='cells|differ|failed' run python3 -I -B scripts/oracle/probe_tables.py . --all-targets
# The vendored primitives are kimiya 2.0.1's and pramana 2.0.1's, renamed (src/mathx*.cyr; ADR 006).
PAT='vendor_mathx|stale|unverified' run python3 -I -B scripts/vendor_mathx.py . --check
# The shortest-digit printer is impetus 2.0.0's JSON form, renamed, and the same code as rasayan's (src/fmtf.cyr; ADR 007).
PAT='vendor_fmtf|stale|unverified|differs' run python3 -I -B scripts/vendor_fmtf.py . --check
math_check() {
    cyrius build scripts/probes/p0_math.cyr build/p0_math || return 1
    ./build/p0_math > build/p0_math.out || return 1
    python3 -I -B scripts/probes/p0_math_check.py build/p0_math.out
}
PAT='lines;|FAILED|warn|error' run math_check

# ── 2. Build and bundles ────────────────────────────────────────────────────────────────────────────────────────────
PAT='OK|error|warn|FAIL' run cyrius build src/main.cyr build/jivanu
bw=$(grep -i warning "$OUT/step.out" | grep -viE "$KNOWN" | wc -l)
echo "jivanu warning lines (build): $bw"
[ "$bw" -eq 0 ] || FAILED+=("cyrius build ($bw warning lines)")
# Every bundle: [lib] (dist/jivanu.cyr) and [lib.kimiya] (dist/jivanu-kimiya.cyr). --check is read-only: dist/ is
# committed and must be current.
PAT='current|stale|differ|error|checked' TAILN=4 run cyrius distlib --check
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
ew=$(grep -i warning "$OUT/step.out" | grep -viE "$KNOWN" | wc -l)
echo "jivanu warning lines (example): $ew"
[ "$ew" -eq 0 ] || FAILED+=("docs/examples/basic.cyr ($ew warning lines)")

# ── 3. The parity corpus on every target, one at a time: ELF, ELF --bounds, PE (wine), aarch64 (qemu) ─────────────
for t in '' --bounds --win --aarch64; do
    log="$OUT/test${t:-_elf}.log"
    echo "=== cyrius test $t"
    s=$(now)
    cyrius test $t > "$log" 2>&1
    rc=$?
    e=$(now)
    echo "--- exit $rc ($(elapsed "$s" "$e") s)"
    TIMES+=("$(elapsed "$s" "$e") s  cyrius test $t")
    grep -E 'parity summary' "$log"
    grep -E '^[0-9]+ passed, [0-9]+ failed' "$log" | tail -1
    warns=$(grep -i warning "$log" | grep -viE "$KNOWN" | wc -l)
    echo "jivanu warning lines: $warns"
    [ "$rc" -eq 0 ] || FAILED+=("cyrius test $t (exit $rc)")
    # `|| true`: a counting grep that counts 0 exits 1 (harmless here, fatal under CI's `bash -e -o pipefail`).
    nsum=$(grep -cE 'parity summary' "$log" || true)
    badsum=$(grep -E 'parity summary' "$log" | grep -vcE ' 0 failing' || true)
    [ "$nsum" -eq "$HARNESSES" ] && [ "$badsum" -eq 0 ] || FAILED+=("cyrius test $t (parity summaries)")
    grep -qE '^[1-9][0-9]* passed, 0 failed' "$log" || FAILED+=("cyrius test $t (no clean file summary)")
    [ "$warns" -eq 0 ] || FAILED+=("cyrius test $t ($warns jivanu warning lines)")
done
# The same corpus result on every target: one summary line, and the same per-function lines apart from the ungated
# f64_exp / f64_ln builtin shadow lines (x87 on x86_64, the polyfills on aarch64: port-parity.md §2).
echo "=== three targets: parity summaries and per-function lines"
sums=$(for t in _elf --bounds --win --aarch64; do
           grep -E 'parity summary' "$OUT/test$t.log" | sort | tr '\n' ' '
           echo
       done | sort -u | wc -l)
echo "distinct sets of parity summary lines across ELF, --bounds, PE, aarch64: $sums"
[ "$sums" -eq 1 ] || FAILED+=("parity summaries differ across targets ($sums distinct)")
gated() { grep -vE '^note:|^ +note: CYRIUS_TARGET_WIN|^warning:lib/|~ f64_(exp|ln) builtin|\([0-9.]+ ?m?s\)' "$1"; }
for t in --bounds --win --aarch64; do
    if ! diff <(gated "$OUT/test_elf.log") <(gated "$OUT/test$t.log") > "$OUT/diff$t.out"; then
        echo "test $t differs from ELF beyond the builtin shadow lines:"
        head -10 "$OUT/diff$t.out"
        FAILED+=("cyrius test $t output differs from ELF")
    fi
done

# ── 4. Benchmarks, fuzzing, coverage, hygiene, lock, audit ───────────────────────────────────────────────────────
PAT='passed|failed|ns avg' TAILN=6 run cyrius bench
grep -qE '[1-9][0-9]* passed, 0 failed' "$OUT/step.out" || FAILED+=("cyrius bench (no clean summary)")
# The bench and fuzz compiles must be warning-free too, as CI's bench job checks: any `warning:` line, as CI greps it.
bw=$(grep -c 'warning:' "$OUT/step.out" || true)
echo "warning lines (bench): $bw"
[ "$bw" -eq 0 ] || FAILED+=("cyrius bench ($bw warning lines)")
PAT='passed|failed|FAIL|fuzz:' run cyrius fuzz --poison --bounds
fw=$(grep -c 'warning:' "$OUT/step.out" || true)
echo "warning lines (fuzz): $fw"
[ "$fw" -eq 0 ] || FAILED+=("cyrius fuzz ($fw warning lines)")
if grep -qE '^fn jvn_' src/*.cyr; then
    PAT='Functions executed|failed|below' run cyrius coverage --exec --min 80
else
    skip "cyrius coverage --exec --min 80 (no public jvn_ fn in src/ until M1: nothing to measure)"
fi
echo "=== fmt/lint/doc per file"
s=$(now)
fails=0
for f in src/*.cyr tests/*.tcyr tests/*.bcyr tests/*.fcyr tests/*.cyr scripts/probes/*.cyr docs/examples/*.cyr; do
    [ -f "$f" ] || continue
    cyrius fmt --check "$f" > /dev/null 2>&1 || { echo "fmt FAIL $f"; fails=$((fails + 1)); }
    cyrius lint "$f" 2>&1 | grep -E '^[1-9][0-9]* warnings?$|: warning' && { echo "  ^ lint $f"; fails=$((fails + 1)); }
done
for f in src/*.cyr tests/*.cyr tests/*.tcyr scripts/probes/*.cyr docs/examples/*.cyr; do
    [ -f "$f" ] || continue
    cyrius doc --check "$f" 2>&1 | grep -E '[1-9][0-9]* undocumented' && { echo "  ^ doc $f"; fails=$((fails + 1)); }
done
e=$(now)
echo "--- fmt/lint/doc failures $fails ($(elapsed "$s" "$e") s)"
TIMES+=("$(elapsed "$s" "$e") s  fmt/lint/doc per file")
[ "$fails" -eq 0 ] || FAILED+=("fmt/lint/doc ($fails)")
PAT='.' run cyrius vet src/main.cyr
PAT='.' TAILN=2 run cyrius deps --features chemistry --locked
# Read by its own exit status: never piped (a pipe would report the last command's status).
PAT='ok:|FAIL|error|passed|failed' TAILN=6 run cyrius audit

# ── 5. The probes (M0 step 9) and parity bookkeeping (M1) ───────────────────────────────────────────────────────────
# The M0 step 9 probes (scripts/probes/run.sh says what each checks): p1 and p7 (JSON, M1 part 3) on three targets, p3
# against exact rationals, p4 / p5 / p6 their own claims, p8's diagnostics exactly.
PAT='probes:|FAILED|differ|identical|ok|mismatch' TAILN=15 run bash scripts/probes/run.sh --gate
if [ -f scripts/surface_parity.py ]; then
    PAT='MISSING|STALE|UNKNOWN|surface parity' run python3 -I -B scripts/surface_parity.py .
else
    skip "scripts/surface_parity.py (M1, with the first public fn)"
fi
if [ -f scripts/rust_test_ledger.py ]; then
    PAT='LEDGER|STALE|rust-test ledger' run python3 -I -B scripts/rust_test_ledger.py . --check
else
    skip "scripts/rust_test_ledger.py (M1)"
fi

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
