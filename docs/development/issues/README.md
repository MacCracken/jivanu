# Upstream issue drafts

Gaps and defects the jivanu port found in the Cyrius toolchain and libraries, drafted here for the maintainer to file
(port plan §4 step 10, §8). A `.addendum.md` adds jivanu's evidence to an issue already open upstream; a plain `.md`
is a new issue. Each says where to file it and how to reproduce. One that is settled says what settled it and in which
release, and moves to `archived/`.

## Open

| Draft | Upstream | Kind | Found | Waits for |
|---|---|---|---|---|
| [2026-12-02-unsigned-64-bit-support.md](2026-12-02-unsigned-64-bit-support.md) | cyrius | new | M0 step 4 | a public unsigned compare, saturating subtraction and multiplication, and an unsigned decimal formatter (the conversions and the addition came with 6.7.21) |
| [2026-12-02-hisab-system-ode-integrators.md](2026-12-02-hisab-system-ode-integrators.md) | hisab | new | M0 step 10 | RK4 over a vector state in hisab 1.4.0's operation order |

## Archived

| Draft | Upstream | Closed by |
|---|---|---|
| [2026-12-02-correctly-rounded-exp-sin-cos-hypot.addendum.md](archived/2026-12-02-correctly-rounded-exp-sin-cos-hypot.addendum.md) | ganita `2026-11-09-correctly-rounded-exp-sin-cos-hypot.md` | ganita 1.3.0 and 1.5.1; taken up in jivanu 2.1.0 |
| [2026-12-02-cyrius-port-clobbers-project-docs-and-omits-bench.addendum.md](archived/2026-12-02-cyrius-port-clobbers-project-docs-and-omits-bench.addendum.md) | cyrius `2026-11-08-cyrius-port-clobbers-project-docs-and-omits-bench.md` | cyrius 6.7.20 |
| [2026-12-02-deps-feature-named-like-its-optional-dep-never-activates-it.md](archived/2026-12-02-deps-feature-named-like-its-optional-dep-never-activates-it.md) | cyrius `2026-12-03-feature-naming-its-own-optional-dep-never-activates-it.md` | cyrius 6.7.20 |
| [2026-12-02-derive-debug-and-shortest-float-digits.addendum.md](archived/2026-12-02-derive-debug-and-shortest-float-digits.addendum.md) | cyrius `2026-11-13-derive-debug-and-shortest-float-digits.md` | cyrius 6.7.23; taken up in jivanu 2.1.0 |
| [2026-12-02-f64-min-max-drop-nan-only-as-first-operand.addendum.md](archived/2026-12-02-f64-min-max-drop-nan-only-as-first-operand.addendum.md) | cyrius `2026-11-11-f64-min-max-drop-nan-only-as-first-operand.md` | cyrius 6.7.21; taken up in jivanu 2.1.0 |
| [2026-12-02-json-integer-above-i64-max-refuses-the-document.addendum.md](archived/2026-12-02-json-integer-above-i64-max-refuses-the-document.addendum.md) | bayan `2026-11-09-json-integer-above-i64-max-refuses-the-document.md` | bayan 1.11.2; taken up in jivanu 2.1.0 |
| [2026-12-03-sb-grow-a-length-sum-wraps.md](archived/2026-12-03-sb-grow-a-length-sum-wraps.md) | cyrius | cyrius 6.7.21; the check removed in jivanu 2.1.0 |
