#!/usr/bin/env python3
"""Probe 6's reference: kimiya 1.2.0's three bridged functions (rust-old/spec/kimiya-1.2.0, read as text) evaluated
with MPFR in their operation order, and their error variants mapped to the Cyrius kimiya's codes (lib/kimiya.cyr's
KM_ERR_* values, read as text). Prints the lines scripts/probes/p6_kimiya.cyr prints. No Rust is run (ADR 004).

    python3 -I -B scripts/probes/probe_kimiya.py > build/probes/p6.ref"""
import math
import re
import struct
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / "oracle"))
import mpfr  # noqa: E402
import spec  # noqa: E402  (the spec's facts: what this probe reads from rust-old/)


@spec.fact("probe_kimiya.gas_constant")
def _gas_constant():
    """kimiya 1.2.0's GAS_CONSTANT, after the drift guard: the functions this probe transcribes read as modelled."""
    km = spec.RUST / "spec" / "kimiya-1.2.0" / "src"
    kin = (km / "kinetics.rs").read_text(encoding="utf-8")
    sol = (km / "solution.rs").read_text(encoding="utf-8")
    val = (km / "validate.rs").read_text(encoding="utf-8")
    for text, expr in ((kin, "Ok(pre_exponential * (-activation_energy_j / (GAS_CONSTANT * temperature_k)).exp())"),
                       (kin, "Ok(std::f64::consts::LN_2 / rate_constant)"), (sol, "Ok(-h_molar.log10())"),
                       (val, "x > 0.0 && x.is_finite()"),
                       (kin, 'require_finite(pre_exponential, "pre-exponential factor")?;'),
                       (kin, 'require_finite(activation_energy_j, "activation energy")?;')):
        assert expr in text, f"kimiya 1.2.0's source no longer has: {expr}"
    ele = (km / "element.rs").read_text(encoding="utf-8")
    return float(re.search(r"pub const GAS_CONSTANT: f64 = ([0-9.]+);", ele).group(1))


R = _gas_constant()
LN_2 = math.log(2.0)   # the constant std::f64::consts::LN_2 (0x3FE62E42FEFA39EF), not a computed log
assert struct.unpack("<Q", struct.pack("<d", LN_2))[0] == 0x3FE62E42FEFA39EF
codes = dict(re.findall(r"(KM_ERR_[A-Z_]+) = (\d+);", (ROOT / "lib" / "kimiya.cyr").read_text(encoding="utf-8")))
ERR = {"InvalidTemperature": int(codes["KM_ERR_INVALID_TEMPERATURE"]),
       "InvalidInput": int(codes["KM_ERR_INVALID_INPUT"]),
       "InvalidConcentration": int(codes["KM_ERR_INVALID_CONCENTRATION"])}


def b(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def positive(x):
    return x > 0.0 and math.isfinite(x)


def ok(x):
    return f"0 0x{b(x):x}"


def err(variant):
    return f"1 0x{ERR[variant]:x}"


def arrhenius(a, ea, t):
    if not positive(t):
        return err("InvalidTemperature")
    if not math.isfinite(a) or not math.isfinite(ea):
        return err("InvalidInput")
    return ok(a * mpfr.exp(-ea / (R * t)))


def ph(h):
    return ok(-mpfr.log10(h)) if positive(h) else err("InvalidConcentration")


def half_life(k):
    return ok(LN_2 / k) if positive(k) else err("InvalidInput")


def dec(m, e):
    p = 1.0
    for _ in range(e):
        p = p * 10.0
    return float(m) / p


def main():
    out = []
    nan, inf = math.nan, math.inf
    for a in (1.0, 0.5, 10000000000000.0, -2.0):
        for j in range(21):
            for i in range(21):
                ea, t = float(j * 1000), float(200 + 10 * i)
                out.append(f"arrhenius 0x{b(a):x} 0x{b(ea):x} 0x{b(t):x} = {arrhenius(a, ea, t)}")
    for a, ea, t in ((1.0, 50000.0, 0.0), (1.0, 50000.0, -0.0), (1.0, 50000.0, -1.0), (1.0, 50000.0, nan),
                     (1.0, 50000.0, inf), (1.0, 50000.0, -inf), (nan, 50000.0, 300.0), (inf, 50000.0, 300.0),
                     (1.0, nan, 300.0), (1.0, -inf, 300.0), (nan, nan, nan)):
        bits = [b(x) if x == x else 0x7FF8000000000000 for x in (a, ea, t)]
        out.append(f"arrhenius 0x{bits[0]:x} 0x{bits[1]:x} 0x{bits[2]:x} = {arrhenius(a, ea, t)}")
    for m in range(1, 10):
        for e in range(15):
            h = dec(m, e)
            out.append(f"ph 0x{b(h):x} = {ph(h)}")
    for h in (0.0, -0.0, -1.0, nan, inf):
        out.append(f"ph 0x{b(h) if h == h else 0x7FF8000000000000:x} = {ph(h)}")
    for m in range(1, 10):
        for e in range(10):
            k = dec(m, e)
            out.append(f"half_life 0x{b(k):x} = {half_life(k)}")
        k = float(m * 1000)
        out.append(f"half_life 0x{b(k):x} = {half_life(k)}")
    for k in (0.0, -1.0, nan, inf):
        out.append(f"half_life 0x{b(k) if k == k else 0x7FF8000000000000:x} = {half_life(k)}")
    print("\n".join(out))


if __name__ == "__main__":
    main()
