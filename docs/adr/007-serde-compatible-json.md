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
- **Known reader limits until bayan fixes them** (rasayan's drafted issues): integers at or above 2⁶³ refuse the
  document — jivanu writes such populations exactly but reads them back only below 2⁶³; serde_json's `null` for a
  non-finite f64 is refused on read, as serde_json itself refuses it.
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
