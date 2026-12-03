#!/usr/bin/env python3
"""Probe 1's reference: jivanu 1.1.0's LCG (rust-old/src/rng.rs, read as text) with exact integers.

    python3 -I -B scripts/probes/probe_u64.py 10000000 > build/probes/p1.ref

Prints the lines scripts/probes/p1_u64_stream.cyr prints: per seed, the state after n steps and an FNV-1a hash over
every step's high word (state >> 33) and the bits of its uniform (state >> 33) / 2^31. The multiplier and the seed
offset are read from rng.rs, so a change to the spec changes the reference. No Rust is run (ADR 004)."""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "oracle"))
import spec  # noqa: E402  (the spec's facts: what this probe reads from rust-old/)

M64 = (1 << 64) - 1


@spec.fact("probe_u64.lcg_multiplier")
def _lcg_multiplier():
    """rng.rs's LCG_MULTIPLIER, after the drift guard: the seeding and step this probe transcribes are in its text."""
    src = (spec.RUST / "src" / "rng.rs").read_text(encoding="utf-8")
    assert "state: seed.wrapping_add(1)" in src and "wrapping_mul(LCG_MULTIPLIER).wrapping_add(1)" in src
    assert "(self.state >> 33) as f64 / TWO_POW_31" in src
    return int(re.search(r"const LCG_MULTIPLIER: u64 = ([0-9_]+);", src).group(1).replace("_", ""))


MULT = _lcg_multiplier()


def uniform_bits(k):
    """The bits of k / 2^31 for 0 <= k < 2^31 (exact: k is an integer below 2^53, the divisor a power of two)."""
    if k == 0:
        return 0
    e = k.bit_length() - 1
    return ((e - 31 + 1023) << 52) | ((k << (52 - e)) & ((1 << 52) - 1))


def stream(seed, n):
    st = (seed + 1) & M64
    h = 0xCBF29CE484222325
    for _ in range(n):
        st = (st * MULT + 1) & M64
        k = st >> 33
        h = ((h ^ k) * 0x100000001B3) & M64
        h = ((h ^ uniform_bits(k)) * 0x100000001B3) & M64
    return f"seed 0x{seed:x} n {n} state 0x{st:x} hash 0x{h:x}"


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10_000_000
    for s in (0x0, 0x1, 0x2A, 0x8000000000000000, M64):
        print(stream(s, n))
