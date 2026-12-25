# 001 — The compiler's static-data advisory, and why the kimiya rows have their own harness

The Cyrius compiler prints `warning: large static data (N bytes) — consider alloc() for buffers >4KB` once a
program's static data passes 128 KiB (`_warn_large_static` in the compiler's `src/frontend/parse/fn/def.cyr`: the test
is `totvar > 131072`). Module-level data counts; a function-local array is on the stack (since cyrius 6.3.15, up to a
per-function frame budget of about 120 KB, past which the compiler makes it static and says so). A string literal does
not count, and the compiler stores identical literals once: a `const` naming a literal has no storage of its own.

## Since 2.1.0: ganita's tables, held once

jivanu's correctly rounded functions are ganita's (ADR 006). Their tables (exp's, ln's, sine's and arctangent's, and
the constants beside them) are initialised module-level arrays in `lib/ganita.cyr`, so they are static data, in the
`.data` section, and a program holds them once however many of its libraries call ganita. jivanu carries no table of its
own.

Measured on x86_64 ELF (section sizes from `readelf -S`). The first program's `main` is empty, called as
`var rc = main();`:

| Program | 2.0.3 (cyrius 6.7.18) | 2.1.0 (cyrius 6.7.24) |
|---|---|---|
| a consumer of `dist/jivanu.cyr` alone, with its stdlib leaves: static data (`.data` + `.bss`) | 12,392 B | 65,023 B |
| the same: file size | 1,386,288 B | 946,048 B |
| the same with `CYRIUS_DCE=1`: file size | 460,592 B | 16,816 B |
| probe 6, `dist/jivanu-kimiya.cyr` with kimiya: static data | 51,960 B | 97,095 B |

So neither profile reaches the advisory, but a `[lib.kimiya]` program has about 34 KB left before it does (it had
79 KB). `CYRIUS_DCE=1` drops the tables no code reaches, and the advisory then counts only what is kept (cyrius
6.7.21). Probe 6 is held to the no-warning rule every other build keeps.

kimiya 2.1.0 still has its own copy of the primitives, as `const` string literals (`const _KM_CR_EXP_T = "\x00…"`):
those are stored once and are not static data. jivanu 2.0.3 had the same literals, copied; before it, writable arrays.

## The kimiya harness

Until 2.0.3 the tables were writable arrays, kimiya's bundle carried its own copy under `_km_` names, and a program
holding both crossed the line though neither did alone: a `[lib.kimiya]` consumer with kimiya 2.0.1 held 138,848 bytes
(2026-12-02), and `tests/parity.tcyr` with kimiya linked 131,472 bytes. `scripts/gates.sh` and CI fail a run on any
warning line that is not a library's, and this one names no file. So the four kimiya bridges' golden rows became their
own module, `tests/golden/bridge_kimiya.tsv`, replayed by `tests/parity_kimiya.tcyr`, which links kimiya and only the
modules those bridges call, and `tests/parity.tcyr` skips that module (`_par_skip`). `tests/bridge_kimiya.tcyr`
includes the same short list.

The advisory no longer forces the split, and it stays: `tests/parity.tcyr` is a plain `[lib]` build, as a `[lib]`
consumer builds it, and the kimiya harness is the `[lib.kimiya]` profile's.

A module-level table of a few KB is static data, so keep large buffers on the heap (the parity harness's token and
statistics buffers are).
