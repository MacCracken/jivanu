# Addendum to `bayan/docs/development/issues/archived/2026-11-09-json-integer-above-i64-max-refuses-the-document.md`

**Status: closed in jivanu 2.1.0 (2026-12-24, cyrius 6.7.24).** bayan 1.11.2 reads an integer in [2⁶³, 2⁶⁴) as a
`JTAG_UINT` node; cyrius 6.7.24 bundles 1.11.7. jivanu's readers take it for a `u64` field and for an f64 field, so a
population up to `u64::MAX` reads back (`tests/growth.tcyr`, `port_json_integers`; `tests/stochastic.tcyr`), and ADR 007
no longer lists it as a reader limit.

**Another consumer: jivanu (2026-12-02).** jivanu's `StochasticState` holds populations as `u64` (`Vec<u64>` in Rust
1.1.0), updated with saturating arithmetic that reaches `u64::MAX` by design. serde_json writes them as unsigned
decimals; jivanu's writers will too (jivanu ADR 007). Until bayan reads integers in [2⁶³, 2⁶⁴), a jivanu document whose
population is past `i64::MAX` is refused on read (recorded as a reader limit in jivanu's ADR 007). A u64-range integer
(or the raw digits, for the caller to convert) would close it.
