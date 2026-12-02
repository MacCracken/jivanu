# Addendum to `bayan/docs/development/issues/2026-11-09-json-integer-above-i64-max-refuses-the-document.md`

**Another consumer: jivanu (2026-12-02).** jivanu's `StochasticState` holds populations as `u64` (`Vec<u64>` in Rust
1.1.0), updated with saturating arithmetic that reaches `u64::MAX` by design. serde_json writes them as unsigned
decimals; jivanu's writers will too (jivanu ADR 007). Until bayan reads integers in [2⁶³, 2⁶⁴), a jivanu document whose
population is past `i64::MAX` is refused on read (recorded as a reader limit in jivanu's ADR 007). A u64-range integer
(or the raw digits, for the caller to convert) would close it.
