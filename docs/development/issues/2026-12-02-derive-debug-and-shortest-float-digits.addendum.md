# Addendum to `cyrius/docs/development/issues/2026-11-13-derive-debug-and-shortest-float-digits.md`

**Another consumer: jivanu (2026-12-02, cyrius 6.7.18).** jivanu's 34 serde types must serialize byte-identically to
serde_json (jivanu ADR 007), whose f64 text is the shortest round-trip form. Like rasayan and pramana, jivanu will vendor
impetus's `fmtf.cyr` (through rasayan) for it, because bayan's printer is Grisu2 (round-trips, not always shortest;
rasayan measured 18,350 of 330,628 doubles differ). A stdlib shortest-digits printer would end four vendored copies.
