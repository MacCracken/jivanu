# Architecture notes

Non-obvious constraints, quirks, and invariants that a reader cannot derive from the code alone. Numbered chronologically — never renumber.

Not decisions (those live in [`../adr/`](../adr/)) and not guides (those live in [`../guides/`](../guides/)). An item here describes *how the world is*, not *what we chose* or *how to do something*.

## Items

- [001 — The compiler's static-data advisory, and why the kimiya rows have their own
  harness](001-the-static-data-advisory-and-kimiya.md)

The module map is `src/`'s file list in `cyrius.cyml`'s `[lib]` (dependency order) and the module table of
[`../../README.md`](../../README.md); the Rust crate's own overview is `docs/architecture/overview.md` at the tag
`1.1.0`.
