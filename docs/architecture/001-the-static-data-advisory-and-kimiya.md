# 001 — The compiler's static-data advisory, and why the kimiya rows have their own harness

The Cyrius compiler prints `warning: large static data (N bytes) — consider alloc() for buffers >4KB` once a
program's static data passes 128 KiB (`_warn_large_static` in the compiler's `src/frontend/parse/fn/def.cyr`: the test
is `totvar > 131072`). Module-level data counts; a function-local array is on the stack (since cyrius 6.3.15, up to a
per-function frame budget of about 120 KB, past which the compiler makes it static and says so).

jivanu's own module-level data is mostly the correctly rounded primitives' tables (`src/mathx_data.cyr`, about 33.5 KB,
vendored from kimiya 2.0.1 under `_jvn_km_` names: ADR 006). kimiya's bundle carries its own copy of the same tables,
under `_km_` names, with its element and solution data. So a program holding both crosses the line though neither does
alone:

- a consumer of `[lib]`: under it;
- a consumer of `[lib.kimiya]` with kimiya 2.0.1 (a scratch consumer, 2026-12-02): 138,848 bytes — the advisory
  prints. It is advice on layout, not a defect; the migration guide tells `[lib.kimiya]` consumers to expect it;
- `tests/parity.tcyr` with kimiya linked: 131,472 bytes — over by 400 bytes.

`scripts/gates.sh` and CI fail a run on any warning line that is not a library's, and this one names no file. So the
four kimiya bridges' golden rows are their own module, `tests/golden/bridge_kimiya.tsv`, replayed by
`tests/parity_kimiya.tcyr`, which links kimiya and only the modules those bridges call (no genetics or epidemiology
tables), and `tests/parity.tcyr` stays `[lib]` and skips that module (`_par_skip`). `tests/bridge_kimiya.tcyr` includes
the same short list. Probe 6, which links both bundles in full, allows this one advisory and no other warning.

A new module-level table of a few KB in a file those two builds include can push them over; keep large buffers on the
heap. The line goes away when a shared module holds one copy of the tables (`docs/development/issues/`, the ganita
addendum).
