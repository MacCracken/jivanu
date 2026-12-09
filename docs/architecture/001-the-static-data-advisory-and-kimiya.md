# 001 — The compiler's static-data advisory, and why the kimiya rows have their own harness

The Cyrius compiler prints `warning: large static data (N bytes) — consider alloc() for buffers >4KB` once a
program's static data passes 128 KiB (`_warn_large_static` in the compiler's `src/frontend/parse/fn/def.cyr`: the test
is `totvar > 131072`). Module-level data counts; a function-local array is on the stack (since cyrius 6.3.15, up to a
per-function frame budget of about 120 KB, past which the compiler makes it static and says so). A string literal does
not count, and the compiler stores identical literals once: a `const` naming a literal has no storage of its own.

## Since 2.0.3: the tables are `const` literals

jivanu's correctly rounded primitives read four tables (`src/mathx_data.cyr`, 33,512 bytes: 2^(j/512), ln's, and their
accurate series), vendored from kimiya under `_JVN_KM_` names (ADR 006). Since kimiya 2.0.2 each is a `const` string
literal, `const _KM_CR_EXP_T = "\x00…";   #skip-lint`, its 64-bit words little-endian, word i = `load64(NAME + 8·i)`
with no `&` (kimiya's `docs/architecture/001-vendored-mathx.md`). `scripts/vendor_mathx.py` copies each line byte for
byte and renames only the name, so jivanu's literals are kimiya's, and every other vendor's copied from the same tag:
however many copies a program includes — kimiya's bundle, jivanu's, bhava's own, jantu's — the bytes are stored once
and count as no static data. The 28 scalars stay `var`s (8 bytes each).

Measured on cyrius 6.7.18, x86_64 ELF (the `.bss`; the literals move to the string section):

| Program | 2.0.2 (arrays) | 2.0.3 (consts) |
|---|---|---|
| a consumer of `dist/jivanu.cyr` alone, with its stdlib leaves | 45,960 B | 12,424 B |
| probe 6: `dist/jivanu-kimiya.cyr` with kimiya (2.0.1 then 2.0.2) | 138,888 B — the advisory | 51,960 B |

Probe 6's string section grew by 53,354 bytes, exactly kimiya's ten tables once: jivanu's four share kimiya's. So no
profile reaches the advisory any more, and probe 6 is held to the no-warning rule every other build keeps.

Two rules follow. Never edit a vendored literal, nor let a script re-escape one: a changed text is a second stored copy
(and a same-named table with other bytes is another library's). And a table read takes no `&`: the compiler refuses
the address of a const ("a const has no storage"), so a stale `load64(&T + o)` fails to compile rather than reading
the wrong bytes.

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

The line still exists for other data: a module-level table of a few KB is static data; keep large buffers on the heap
(the parity harness's token and statistics buffers are). A shared correctly rounded module would replace the vendored
copies altogether (`docs/development/issues/`, the ganita addendum).
