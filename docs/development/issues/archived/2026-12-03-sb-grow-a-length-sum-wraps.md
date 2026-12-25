# `lib/str.cyr`: `_sb_grow_a` reports success without growing when `len + n` wraps — closed

**Status: closed by cyrius 6.7.21; checked at 6.7.24 (2026-12-24).** `_sb_grow_a` refuses a negative `n` and a length
past what a builder may hold, before it adds. jivanu 2.1.0 removed the check of its own that this led to:
`_jvn_jw_reserve` is the stdlib's call, and `tests/error.tcyr`'s `test_audit_json_reserve` holds the refusals.

**File in:** cyrius (`docs/development/issues/`)
**Cyrius version:** 6.7.18
**Discovered:** 2026-12-03, the P(-1) audit of jivanu 2.0.0 toward 2.0.1 (`jivanu/docs/development/audit-2.0.1.md`,
finding F5)
**Severity:** Low. No real document is near 2⁶³ bytes, so a caller only reaches it with a corrupt or hostile length;
but the function's contract (0 means the room is there) is broken exactly where a caller can't check it.

## Summary

```cyr
fn _sb_grow_a(a, sb, n): i64 {
    var len = load64(sb + 8);
    var cap = load64(sb + 16);
    if (len + n <= cap) { return 0; }
    ...
```

For `len + n` past 2⁶³ − 1 the sum wraps negative, `len + n <= cap` holds, and the function returns 0 — success —
without growing. The caller then writes `n` bytes into a buffer of `cap`. The same wrap reaches `new_cap = len + n +
64` and `cap * 2` for a builder already past 2⁶² bytes.

## Reproduction

```cyr
var sb = str_builder_new();
str_builder_add_cstr(sb, "0123456789");                       # len 10, cap 64
var rc = _sb_grow_a(default_alloc(), sb, 9223372036854775807 - 4);
# rc == 0, and load64(sb + 16) is still 64
```

## Suggested fix

Refuse an `n` the length can't hold before adding, e.g. `if (n < 0 || n > 0x7FFFFFFFFFFFFFFF - len) { return 0 - 1; }`,
and compute the doubled capacity only when `cap` is below 2⁶².

## jivanu's workaround

jivanu's JSON writers reserve through one function, `_jvn_jw_reserve` (`src/json.cyr`), which since 2.0.1 refuses
`n > 2⁶³ − 1 − len` before calling `_sb_grow_a`, and its two count-scaled reserves bound the count before multiplying
(`tests/error.tcyr`, `test_audit_json_reserve`).
