# ADR 007: JSON byte-identical to serde_json

## Status

Accepted (2026-12-02, with ADR 004: P9).

## Context

Every jivanu 1.1.0 public type derives `Serialize` and `Deserialize` (34 types: states, parameters, results, the
network, the enums), and the 1.x rule was a serde roundtrip test for each. Consumers persist and exchange these as
JSON, in practice serde_json's. Cyrius's `#derive(Serialize)` (on bayan) lacks serde's semantics: no `u64` (jivanu's
populations), no `Vec<Str>` (the network's metabolite names), no tuple or `Option` shapes, a missing key reads as 0,
and its f64 text is Grisu2 (round-trips, not always shortest). rasayan settled the same question (its ADR 0004) and
built the pieces: a vendored shortest-digit printer and serde-rule readers on bayan, verified byte for byte against
serde_json 1.0.154 on 330,628 doubles and 1,234 documents while its Rust still ran.

## Decision

- **Writers** produce documents byte-identical to serde_json: fields in Rust's declaration order; a unit enum
  variant as `"Name"`; `None` as `null`; tuples and fixed arrays as JSON arrays; `u64` as unsigned decimal (above
  2⁶³ too); strings escaped as serde_json escapes them; f64s through the shortest-digit printer `src/fmtf.cyr`,
  vendored from rasayan (impetus → ushma → rasayan) with `_jvn_` names; non-finite f64s as `null`, as serde_json
  writes them. Each writer reserves its worst case before writing, so the stdlib's aborting builder never grows; a
  refused reserve is `JVN_ERR_OUT_OF_MEMORY`.
- **Readers** parse with bayan's value tree and apply serde's derive rules: a missing or mistyped field is
  `JVN_ERR_DESERIALIZE`; numbers are read correctly rounded (Rust's serde_json, without `float_roundtrip`, can misread
  by 1–2 ulp; the golden read rows hold the bits that were written).
- **Known reader limits until bayan fixes them** (rasayan's drafted issues; bayan has, and the 2.1.0 amendment below
  lists what is left): integers at or above 2⁶³ refuse the
  document — jivanu writes such populations exactly but reads them back only below 2⁶³; serde_json's `null` for a
  non-finite f64 is refused on read, as serde_json itself refuses it. Two more, which the golden rows have always
  noted and this list left out until 2.0.1: a key repeated in any object refuses the document, where serde skips a
  repeated unknown field (a repeated known field both refuse); and an integer `-0` reads as 0, where serde_json reads
  the float −0.0, so an integer field takes it (serde_json refuses it) and an f64 field gets +0.0 (serde_json's −0.0).
- **The reference for serde_json's bytes is rasayan's Python model** (`scripts/probes/probe_json.py`), verified
  against serde_json while rasayan's Rust ran; jivanu runs no Rust to know them (ADR 004).
- **Golden rows**: every type's documents (default, perturbed, edge and special-f64 values) are class A; every type
  has a write → read roundtrip test (the 1.x rule).

## Consequences

- **Positive** — documents interoperate between the Rust 1.x and Cyrius 2.0 versions for consumers moving across.
- **Negative** — a hand-written codec per type (34), spread over the milestones that port each type.
- **Neutral** — the codec helpers match rasayan's, easing a future shared module.

## Alternatives considered

- **`#derive(Serialize)` compared by parsed value**: different semantics, unsupported field kinds, open issues.
- **Run serde_json to produce the reference documents**: makes Rust a dependency of the tooling (ADR 004).

## Amendment (M1 part 3, 2026-12-02): as built

- **The printer comes from impetus, not through rasayan.** `scripts/vendor_fmtf.py` copies, from impetus's tag
  2.0.0 (its file's sha256 pinned), the dependency closure of `im_fmt_f64_json` only — 15 items, as pramana vendors
  it — renamed `_jvn_im_*`, the printer `_jvn_fmt_f64_json`. Its `--check` proves the copy is that tag's text renamed
  and, where `../rasayan` is checked out, **identical in code to rasayan's `src/fmtf.cyr`**, the copy rasayan's probe 11
  measured against serde_json 1.0.154. Rust's Display form is not vendored: no output the port keeps uses it (ADR 005
  row 1: errors carry no formatted payload).
- **Two models, not one.** The golden `json.tsv` (31,404 rows, class A) is written by `scripts/oracle/model_json.py`
  (rasayan's model: Python's `repr` digits, `json.dumps`, the `json` module with serde's rules) and checked row by row
  by `check_json.py`, which shares none of it: the shortest digits by exact-fraction search over the rounding
  interval, a byte-level escaper, a hand-written RFC 8259 parser, correctly rounded decimal-to-binary64 by fractions.
  Nine of nine planted mutations (a digit, the exponent form, a hex case, a sign, a read value, a refusal, a limit
  note dropped or wrong, a message) fail validation.
- **The reader limits are measured rows, not prose.** A reader row keeps serde_json's decision; where bayan makes the
  port read otherwise — an integer at or past 2⁶³ (or below −2⁶³) anywhere refuses the document; an integer `-0`
  reads as +0 — the note names the port's tokens (`[ADR 007 reader limit: the port reads …]`). `check_json.py` derives
  the same notes independently, and the harness accepts such a row only when the port gives exactly those tokens:
  70 rows (u64 58, f64 7, Vec<f64> 2, Vec<u64> 2, i64 1). The port-own error variants are ADR 005 row 11 (1 row).
- **Unit variants** also read in serde's map form, `{"Lag":null}`, which serde_json accepts; a newtype variant only as
  an object of exactly one key.
- **No `Option` shape.** None of the 34 types has an `Option` field (P9 listed one from rasayan's types), so no Option
  helper is written; `null` appears only as a non-finite f64, written as serde_json writes it and refused on read.
- **Probe 7** (`scripts/probes/probe_json.py`, `p7_json.cyr`): 1,155 documents of all 34 types — the field names and
  types read from the spec's text; typical, special and seeded values; serde-rule mutations — every written one
  byte-identical, every read decision serde_json's, on x86_64 ELF, aarch64 and PE (port-parity.md §4c).
- **Fuzzing**: `tests/jivanu.fcyr` runs every reader and the error codec on 50,000 seeded inputs under
  `cyrius fuzz --poison --bounds`; an accepted value is always in range, and an accepted error round-trips.

## Amendment (2.1.0, 2026-12-24): the stdlib's printer, bayan's fixed readers

- **The printer is the stdlib's.** cyrius 6.7.23 added `lib/float_text.cyr`, whose `fmt_float_serde_a` writes
  serde_json's text for an f64. jivanu's writers call it, and `src/fmtf.cyr` and `scripts/vendor_fmtf.py` are gone. The
  25,213 f64 texts of `json.tsv` and 600,000 more doubles (random bits, short decimals, uniform values) come out the
  same, in about half the time.
- **What a reader now reads, as serde_json does.** cyrius 6.7.24 bundles bayan 1.11.7, and the readers take each of
  its fixes:
  - an integer from 2⁶³ to 2⁶⁴ − 1 in a `u64` field, so every population jivanu writes reads back;
  - an integer of any size in an f64 field, rounded to the nearest f64;
  - a repeated key among the fields a reader skips, and an integer of any size there;
  - nesting to 512 levels there (`_JVN_JR_MAX_DEPTH`; it was bayan's default, 128).
- **What it now refuses or reads otherwise, as serde_json does.** An integer `-0` is −0.0 in an f64 field and is refused
  in an integer field; it was +0 in both. A repeated field of the type's own is refused, as before, and so is a number
  past the largest double in an f64 field.
- **The reader limits that are left** are three, each in a field no type has, which serde_json skips unread:
  - a string or a key that is not UTF-8. This one is new: jivanu 2.0.3 read such a document, because the bayan it used
    did not look. No JSON writer that keeps to RFC 8259 makes one;
  - a lone surrogate escape (`"\ud800"`), as before;
  - nesting past 512 levels. bayan descends by recursion, just under 1 KiB of stack a level at worst, so there has to
    be an end.
- **The rows.** 111 reader rows of the corpus carried a reader-limit note; 3 do now, new ones in `growth.tsv` for the
  first two limits (`tests/growth.tcyr` holds the third, at 512 levels and at 513). Eight new `TwoStrainState` rows
  pin what a skipped field may hold. Both models changed on their own: `model_json.py`'s port view and
  `check_json.py`'s parser. Probe 7 writes and reads 1,212 documents (it was 1,155) with 0 differing on the three
  targets, 19 of them under a reader limit.
