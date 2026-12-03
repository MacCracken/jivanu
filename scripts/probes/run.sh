#!/usr/bin/env bash
# jivanu — the M0 step 9 probes (port plan §4 step 9; write-ups in docs/development/port-parity.md §3). Adapted from
# rasayan's scripts/probes/run.sh.
#
#   bash scripts/probes/run.sh            # every probe at its full size (p1 at 10^7 steps; p2 and p3 their recorded
#                                         # runs, minutes), on x86_64 ELF, and p1 and p7 on aarch64 and PE
#   bash scripts/probes/run.sh --gate     # what scripts/gates.sh runs: the same checks, p1 at 10^6, p2 and p3 small
#
# The references are Python (1.1.0's spec as recorded facts, ADR 008; nothing run in Rust): probe_u64.py (p1), probe_poisson.py (p2,
# Python only), probe_lp.py (p3, Python only), probe_kimiya.py (p6), probe_json.py (p7, M1 part 3). Checks:
# - every probe builds, on every target it runs on, with no warning line (scripts/check_logs.py, the rule the gates and
#   CI apply), except p8, which holds the f64 traps on purpose and must give exactly its 8 diagnostics, and p6, which
#   may carry the compiler's 128 KiB static-data advisory (kimiya's and jivanu's copies of the correctly rounded tables
#   together) and nothing else; p8's exponent-literal trap (-D P8_EXPONENT) must be that compile error;
# - p1 (u64 streams) must equal its reference on x86_64 ELF, aarch64 (qemu) and PE (wine), one target at a time;
# - p3 (the simplex against exact rationals) must report no status mismatch beyond lp.rs's own tolerances;
# - p4 (callbacks), p5 (trajectory buffers) check their own claims and exit 1 if one fails;
# - p6 ([lib.kimiya], built with --features chemistry) must equal its reference on every one of its P6_CALLS lines;
# - p7 (every serde shape of the 34 types, written and read with src/json.cyr) must report the documents probe_json.py
#   wrote, with 0 differing, on x86_64 ELF, aarch64 (qemu) and PE (wine), one target at a time;
# - p0 (the math check) runs in scripts/gates.sh's reference section.
# Every binary is deleted before it is built, so a failed build can't leave the last one to run; every program's exit
# status is read (jivanu 2.0.1, audit T4). Everything is written under build/ (gitignored), never /tmp.
set -u -o pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 2
OUT=build/probes
mkdir -p "$OUT"
# wine on a prefix of its own (scripts/gates.sh says why; it exports the same one), created once.
export WINEPREFIX="$ROOT/build/wine" WINEDEBUG=-all
if [ ! -f "$WINEPREFIX/system.reg" ]; then
    WINEDLLOVERRIDES='mscoree=;mshtml=' wine wineboot --init > "$OUT/wineboot.log" 2>&1 || { echo "wineboot failed"; exit 2; }
    wineserver -w
fi
GATE=0
[ "${1:-}" = "--gate" ] && GATE=1
FAILED=()
P6_CALLS=2018
N1=10000000
N2=10000000
N3=25000
if [ "$GATE" = 1 ]; then
    N1=1000000
    N2=20000
    N3=300
fi

# build <exe> <flags...> <source>: a fresh build, its status and its warning lines checked; 1 when it can't be run.
build() {
    local exe="$1"
    shift
    rm -f "$exe"
    if ! cyrius build "$@" "$exe" > "$exe.build" 2>&1; then
        FAILED+=("build $*")
        grep -vE '^note' "$exe.build" | head -5
        return 1
    fi
    return 0
}

# Every probe builds; only p8 warns, and exactly as often as it has diagnosed traps.
for p in p1_u64_stream p4_callbacks p5_buffers p6_kimiya p7_json p8_f64_hygiene; do
    feat=()
    [ "$p" = p6_kimiya ] && feat=(--features chemistry)
    build "$OUT/$p" "${feat[@]}" "scripts/probes/$p.cyr" || continue
    case "$p" in
        p8_f64_hygiene)
            w=$(grep -c 'warning:' "$OUT/$p.build" || true)
            echo "build $p: $w warning line(s) (expected 8)"
            [ "$w" -eq 8 ] || FAILED+=("build $p ($w warnings, expected 8)")
            ;;
        p6_kimiya)
            # kimiya's bundle and jivanu's each carry their copy of the correctly rounded tables (ADR 006's accepted
            # duplication until ganita hosts them), which puts a program linking both just past the compiler's 128 KiB
            # static-data advisory; an advisory on layout, not a defect, allowed here alone. Any other warning fails.
            if python3 -I -B scripts/check_logs.py warnings "$OUT/$p.build" --allow '^warning: large static data' \
                > /dev/null; then
                echo "build $p: no warning line but the 128 KiB static-data advisory (ADR 006)"
            else
                FAILED+=("build $p (warning lines)")
            fi
            ;;
        *)
            if python3 -I -B scripts/check_logs.py warnings "$OUT/$p.build" > /dev/null; then
                echo "build $p: no warning line"
            else
                FAILED+=("build $p (warning lines)")
            fi
            ;;
    esac
done
# Trap 10: the parser stops at the exponent's `e` (p8_f64_hygiene.cyr says so); any other failure is not the trap.
rm -f "$OUT/p8e"
if cyrius build -D P8_EXPONENT scripts/probes/p8_f64_hygiene.cyr "$OUT/p8e" > "$OUT/p8e.build" 2>&1; then
    FAILED+=("p8's exponent literal compiled")
elif grep -qE "^error:.*expected ';', got identifier 'e'$" "$OUT/p8e.build"; then
    echo "p8 exponent literal: the compile error, as expected"
else
    grep -vE '^note' "$OUT/p8e.build" | head -3
    FAILED+=("p8's exponent build failed, but not with the exponent's error")
fi

# p1: u64 streams on three targets against the reference.
# cross <name> <target>: the probe built for aarch64 or PE (warning-free, as on x86_64); sets exe and runner.
cross() {
    case "$2" in
        elf) exe="$OUT/$1"; runner=(); [ -x "$exe" ] ;;
        aarch64) exe="$OUT/$1.a64"; runner=(qemu-aarch64); build "$exe" --aarch64 "scripts/probes/$1.cyr" ;;
        win) exe="$OUT/$1.exe"; runner=(wine); build "$exe" --win "scripts/probes/$1.cyr" ;;
    esac || return 1
    python3 -I -B scripts/check_logs.py warnings "$exe.build" > /dev/null || FAILED+=("build $1 $2 (warnings)")
}
python3 -I -B scripts/probes/probe_u64.py "$N1" > "$OUT/p1.ref" || FAILED+=("p1 (probe_u64.py)")
for t in elf aarch64 win; do
    cross p1_u64_stream "$t" || { FAILED+=("p1 ($t): no binary"); continue; }
    "${runner[@]}" "$exe" "$N1" 2>/dev/null | tr -d '\r' > "$OUT/p1.$t.out" || FAILED+=("p1 ($t) exit status")
    if cmp -s "$OUT/p1.$t.out" "$OUT/p1.ref" && [ "$(wc -l < "$OUT/p1.ref")" -eq 5 ]; then
        echo "p1 ($t): 5 seeds x $N1 steps, identical to the reference"
    else
        FAILED+=("p1 ($t) differs from the reference")
    fi
done

# p7: JSON — serde_json's documents for every serde shape, written and read back, on three targets.
python3 -I -B scripts/probes/probe_json.py "$OUT/p7_docs.tsv" > "$OUT/p7.gen" || FAILED+=("p7 (probe_json.py)")
# The summary p7 must print: probe_json.py's own counts (the documents it wrote, the outcome each expects), 0 differing.
pat='^probe_json: ([0-9]+) documents of ([0-9]+) types .* written ([0-9]+), .* expect same ([0-9]+), '
pat+='refuse ([0-9]+), limit ([0-9]+)$'
sub="p7: \1 documents of \2 types: \3 written byte-identical; read: \4 back bit for bit, \5 refused as "
sub+="serde_json refuses, \6 refused by ADR 007's reader limit; 0 differ"
want7=$(sed -nE "s/$pat/$sub/p" "$OUT/p7.gen")
[ -n "$want7" ] || FAILED+=("p7 (probe_json.py printed no counts)")
for t in elf aarch64 win; do
    cross p7_json "$t" || { FAILED+=("p7 ($t): no binary"); continue; }
    "${runner[@]}" "$exe" 2>/dev/null | tr -d '\r' > "$OUT/p7.$t.out" || FAILED+=("p7 ($t) exit status")
    last=$(tail -1 "$OUT/p7.$t.out")
    if [ -n "$want7" ] && [ "$last" = "$want7" ]; then
        echo "${last/p7:/p7 ($t):}"
    else
        grep -E 'differs' "$OUT/p7.$t.out" | head -5
        FAILED+=("p7 ($t): ${last:-no summary}, not ${want7:-the counts probe_json.py printed}")
    fi
done

# p2: the Poisson flip count (a measurement; Python only).
if python3 -I -B scripts/probes/probe_poisson.py "$N2" > "$OUT/p2.$N2.out" 2>&1; then
    grep -E '^ptrs' "$OUT/p2.$N2.out" | sed 's/^/p2 /' | cut -c1-140
else
    FAILED+=("p2 (probe_poisson.py)")
fi

# p3: the simplex against exact rationals.
if python3 -I -B scripts/probes/probe_lp.py "$N3" > "$OUT/p3.$N3.out" 2>&1; then
    grep -E '^probe_lp:' "$OUT/p3.$N3.out" | tail -1
else
    grep -E 'MISMATCH|probe_lp:' "$OUT/p3.$N3.out" | head -5
    FAILED+=("p3 (probe_lp.py: a status mismatch beyond lp.rs's tolerances)")
fi

# p4, p5: their own claims.
for p in p4_callbacks p5_buffers; do
    if "$OUT/$p" > "$OUT/$p.out" 2>&1; then
        grep -E '^p[45]: ' "$OUT/$p.out" | tail -1
    else
        cat "$OUT/$p.out"
        FAILED+=("$p")
    fi
done

# p6: [lib.kimiya] against the MPFR model of kimiya 1.2.0 (NaN inputs printed as any NaN: compared canonically).
python3 -I -B scripts/probes/probe_kimiya.py > "$OUT/p6.ref" || FAILED+=("p6 (probe_kimiya.py)")
if [ -x "$OUT/p6_kimiya" ]; then
    "$OUT/p6_kimiya" | sed 's/0xfff8000000000000/0x7ff8000000000000/g' > "$OUT/p6.out" || FAILED+=("p6 exit status")
else
    : > "$OUT/p6.out"
fi
calls=$(wc -l < "$OUT/p6.ref")
if [ "$calls" -eq "$P6_CALLS" ] && cmp -s "$OUT/p6.out" "$OUT/p6.ref"; then
    echo "p6: $calls kimiya 2.0.1 calls, identical to kimiya 1.2.0's formulas with correct rounding"
else
    FAILED+=("p6: $(wc -l < "$OUT/p6.out") lines against a reference of $calls (expected $P6_CALLS), or they differ")
fi

if [ "${#FAILED[@]}" -gt 0 ]; then
    echo "probes: FAILED: ${#FAILED[@]}"
    printf '  %s\n' "${FAILED[@]}"
    exit 1
fi
echo "probes: every check passed"
