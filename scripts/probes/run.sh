#!/usr/bin/env bash
# jivanu — the M0 step 9 probes (port plan §4 step 9; write-ups in docs/development/port-parity.md §3). Adapted from
# rasayan's scripts/probes/run.sh.
#
#   bash scripts/probes/run.sh            # every probe at its full size (p1 at 10^7 steps; p2 and p3 their recorded
#                                         # runs, minutes), on x86_64 ELF, and p1 and p7 on aarch64 and PE
#   bash scripts/probes/run.sh --gate     # what scripts/gates.sh runs: the same checks, p1 at 10^6, p2 and p3 small
#
# The references are Python (rust-old/ read as text; nothing run in Rust): probe_u64.py (p1), probe_poisson.py (p2,
# Python only), probe_lp.py (p3, Python only), probe_kimiya.py (p6), probe_json.py (p7, M1 part 3). Checks:
# - every probe builds on x86_64 with no warning line, except p8, which holds the f64 traps on purpose and must give
#   exactly its 8 diagnostics, and p6, which may carry the compiler's 128 KiB static-data advisory (kimiya's and
#   jivanu's copies of the correctly rounded tables together); p8's exponent-literal trap (-D P8_EXPONENT) must be a
#   compile error;
# - p1 (u64 streams) must equal its reference on x86_64 ELF, aarch64 (qemu) and PE (wine), one target at a time;
# - p3 (the simplex against exact rationals) must report no status mismatch beyond lp.rs's own tolerances;
# - p4 (callbacks), p5 (trajectory buffers) check their own claims and exit 1 if one fails;
# - p6 ([lib.kimiya], built with --features chemistry) must equal its reference on every line;
# - p7 (every serde shape of the 34 types, written and read with src/json.cyr) must report 0 differing documents on
#   x86_64 ELF, aarch64 (qemu) and PE (wine), one target at a time;
# - p0 (the math check) runs in scripts/gates.sh's reference section.
# Everything is written under build/ (gitignored), never /tmp.
set -u
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 2
OUT=build/probes
mkdir -p "$OUT"
GATE=0
[ "${1:-}" = "--gate" ] && GATE=1
FAILED=()
N1=10000000
N2=10000000
N3=25000
if [ "$GATE" = 1 ]; then
    N1=1000000
    N2=20000
    N3=300
fi

# Every probe builds; only p8 warns, and exactly as often as it has diagnosed traps.
for p in p1_u64_stream p4_callbacks p5_buffers p6_kimiya p7_json p8_f64_hygiene; do
    feat=()
    [ "$p" = p6_kimiya ] && feat=(--features chemistry)
    if ! cyrius build "${feat[@]}" "scripts/probes/$p.cyr" "$OUT/$p" > "$OUT/$p.build" 2>&1; then
        FAILED+=("build $p")
        grep -vE '^note' "$OUT/$p.build" | head -5
        continue
    fi
    w=$(grep 'warning' "$OUT/$p.build" | grep -vc "large static data")
    if [ "$p" = p6_kimiya ] && grep -q "large static data" "$OUT/$p.build"; then
        # kimiya's bundle and jivanu's each carry their copy of the correctly rounded tables (ADR 006's accepted
        # duplication until ganita hosts them), which puts a program linking both just past the compiler's 128 KiB
        # static-data advisory; an advisory on layout, not a defect. Any other warning still fails.
        echo "build $p: the 128 KiB static-data advisory (kimiya and jivanu each carry the tables; ADR 006)"
    fi
    expect=0
    [ "$p" = p8_f64_hygiene ] && expect=8
    echo "build $p: $w warning line(s) (expected $expect)"
    [ "$w" -eq "$expect" ] || FAILED+=("build $p ($w warnings, expected $expect)")
done
if cyrius build -D P8_EXPONENT scripts/probes/p8_f64_hygiene.cyr "$OUT/p8e" > "$OUT/p8e.build" 2>&1; then
    FAILED+=("p8's exponent literal compiled")
else
    echo "p8 exponent literal: a compile error, as expected"
fi

# p1: u64 streams on three targets against the reference.
python3 -I -B scripts/probes/probe_u64.py "$N1" > "$OUT/p1.ref"
for t in elf aarch64 win; do
    case "$t" in
        elf) exe="$OUT/p1_u64_stream"; runner=() ;;
        aarch64) cyrius build --aarch64 scripts/probes/p1_u64_stream.cyr "$OUT/p1_a64" > /dev/null 2>&1; exe="$OUT/p1_a64"; runner=(qemu-aarch64) ;;
        win) cyrius build --win scripts/probes/p1_u64_stream.cyr "$OUT/p1.exe" > /dev/null 2>&1; exe="$OUT/p1.exe"; runner=(wine) ;;
    esac
    "${runner[@]}" "$exe" "$N1" 2>/dev/null | tr -d '\r' > "$OUT/p1.$t.out"
    if cmp -s "$OUT/p1.$t.out" "$OUT/p1.ref" && [ "$(wc -l < "$OUT/p1.ref")" -eq 5 ]; then
        echo "p1 ($t): 5 seeds x $N1 steps, identical to the reference"
    else
        FAILED+=("p1 ($t) differs from the reference")
    fi
done

# p7: JSON — serde_json's documents for every serde shape, written and read back, on three targets.
python3 -I -B scripts/probes/probe_json.py "$OUT/p7_docs.tsv" > "$OUT/p7.gen" || FAILED+=("p7 (probe_json.py)")
for t in elf aarch64 win; do
    case "$t" in
        elf) exe="$OUT/p7_json"; runner=() ;;
        aarch64) cyrius build --aarch64 scripts/probes/p7_json.cyr "$OUT/p7_a64" > /dev/null 2>&1; exe="$OUT/p7_a64"; runner=(qemu-aarch64) ;;
        win) cyrius build --win scripts/probes/p7_json.cyr "$OUT/p7.exe" > /dev/null 2>&1; exe="$OUT/p7.exe"; runner=(wine) ;;
    esac
    "${runner[@]}" "$exe" 2>/dev/null | tr -d '\r' > "$OUT/p7.$t.out"
    last=$(tail -1 "$OUT/p7.$t.out")
    if echo "$last" | grep -qE '^p7: .*; 0 differ$'; then
        echo "${last/p7:/p7 ($t):}"
    else
        grep -E 'differs' "$OUT/p7.$t.out" | head -5
        FAILED+=("p7 ($t): ${last:-no summary}")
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
python3 -I -B scripts/probes/probe_kimiya.py > "$OUT/p6.ref"
"$OUT/p6_kimiya" | sed 's/0xfff8000000000000/0x7ff8000000000000/g' > "$OUT/p6.out"
if cmp -s "$OUT/p6.out" "$OUT/p6.ref"; then
    echo "p6: $(wc -l < "$OUT/p6.ref") kimiya 2.0.1 calls, identical to kimiya 1.2.0's formulas with correct rounding"
else
    FAILED+=("p6 differs from the reference")
fi

if [ "${#FAILED[@]}" -gt 0 ]; then
    echo "probes: FAILED: ${#FAILED[@]}"
    printf '  %s\n' "${FAILED[@]}"
    exit 1
fi
echo "probes: every check passed"
