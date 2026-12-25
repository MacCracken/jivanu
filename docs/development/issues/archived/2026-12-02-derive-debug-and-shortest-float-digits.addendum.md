# Addendum to `cyrius/docs/development/issues/archived/2026-11-13-derive-debug-and-shortest-float-digits.md`

**Status: closed in jivanu 2.1.0 (2026-12-24, cyrius 6.7.24).** cyrius 6.7.23 added `lib/float_text.cyr`, whose
`fmt_float_serde_a` writes serde_json's text. jivanu's writers call it and its copy (`src/fmtf.cyr`,
`scripts/vendor_fmtf.py`) is gone. The 25,213 f64 texts of the golden `json` module replay byte for byte, 600,000 more
doubles (random bits, short decimals, uniform values) gave the same text in both printers, and the new one takes about
half the time (`docs/benchmarks-rust-v-cyrius.md`).

**Another consumer: jivanu (2026-12-02, cyrius 6.7.18).** jivanu's 34 serde types must serialize byte-identically to
serde_json (jivanu ADR 007), whose f64 text is the shortest round-trip form. Like rasayan and pramana, jivanu will vendor
impetus's `fmtf.cyr` (through rasayan) for it, because bayan's printer is Grisu2 (round-trips, not always shortest;
rasayan measured 18,350 of 330,628 doubles differ). A stdlib shortest-digits printer would end four vendored copies.
