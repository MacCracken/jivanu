#!/usr/bin/env python3
"""Probe 3 (port plan §4 step 9, P4, P10): jivanu 1.1.0's simplex, transcribed in binary64 (scripts/oracle/model_lp.py),
against exact rational arithmetic (scripts/oracle/exact_lp.py) over random linear programs. It measures what ADR 006's
FBA bounds rest on: whether the float solver reports the exact status, how far its objective is from the exact optimum,
and how far its solution is from feasibility (every residual evaluated exactly). No Rust is run (ADR 004).

    python3 -I -B scripts/probes/probe_lp.py [LPs per family] > build/probes/p3.out

The families are scripts/oracle/lp_grids.py's (A lp.rs's own test generator; B, C wider with infinite bounds and FVA's
extra constraint; D FBA-shaped; E highly degenerate; F Chvátal's cycling example). The Cyrius transcription replays
model_lp.py's bits in tests/golden/lp.tsv (M3 part 1); this probe fixes the accuracy side."""
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "oracle"))
import exact_lp  # noqa: E402
import model_lp  # noqa: E402

from lp_grids import FAMILIES, SHARE, Lcg, exact_obj_err, residual, tolerance_case  # noqa: E402


def main(argv):
    per = int(argv[1]) if len(argv) > 1 else 25000
    only = argv[2] if len(argv) > 2 else "ABCDEF"
    print(f"probe_lp: {per} LPs per family; model_lp.py (lp.rs in binary64) against exact_lp.py (rationals)")
    bad = 0
    for name, gen in FAMILIES:
        if name not in only:
            continue
        r = Lcg(2026 + ord(name))
        count = max(1, per // SHARE.get(name, 1))
        t0 = time.time()
        tally, worst_obj, worst_res, pivots, bland, mism = {}, Fraction(0), Fraction(0), 0, 0, []
        tol_cases = []
        for _ in range(count):
            rows, rhs, lb, ub, c, ex = gen(r)
            st = model_lp.Stats()
            f = model_lp.maximize(rows, rhs, lb, ub, c, ex, st)
            e = exact_lp.exact_maximize(rows, rhs, lb, ub, c, ex)
            pivots += st.pivots
            bland += st.bland
            key = (f[0] if f[0] != "Err" else f"Err:{f[1]}", e[0])
            tally[key] = tally.get(key, 0) + 1
            if f[0] == "Optimal" and e[0] == "Optimal":
                worst_obj = max(worst_obj, exact_obj_err(c, f[1], e[1]))
                worst_res = max(worst_res, residual(rows, rhs, f[1], ex))
            elif key[0] != key[1]:
                why = tolerance_case(rows, rhs, ex, f, e)
                if why:
                    tol_cases.append(why)
                elif len(mism) < 3:
                    mism.append((rows, rhs, lb, ub, c, ex, f, e[0]))
                if not why:
                    tally[("REAL", key)] = tally.get(("REAL", key), 0) + 1
        agree = sum(v for (a, b), v in tally.items() if a == b)
        real = sum(v for k, v in tally.items() if k[0] == "REAL")
        bad += real
        print(f"family {name}: {count} LPs, status agrees on {agree}, differs within lp.rs's tolerances on "
              f"{len(tol_cases)}, differs otherwise on {real}; "
              + ", ".join(f"{a}/{b} {v}" for (a, b), v in sorted(tally.items()) if a != "REAL")
              + f"; worst objective error {float(worst_obj):.3e} (relative, exact), worst residual "
              f"{float(worst_res):.3e}; {pivots} pivots, {bland} switches to Bland's rule ({time.time() - t0:.0f} s)")
        for why in tol_cases[:3]:
            print("  within tolerance:", why)
        for case in mism:
            print("  MISMATCH:", case)
    print(f"probe_lp: {bad} status mismatches beyond lp.rs's own tolerances")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
