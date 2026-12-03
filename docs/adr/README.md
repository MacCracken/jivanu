# Architecture Decision Records

Decisions about jivanu — what we chose, the context, and the consequences we accept. Use these when a future reader
would reasonably ask *"why did we do it this way?"*

## Conventions

- **Filename**: `NNN-kebab-case-title.md`, zero-padded to three digits (jivanu's numbering since 001). Never renumber.
- **One decision per ADR.** If a decision supersedes a prior one, add a new ADR and set the old one's status to
  `Superseded by NNN`.
- **Status lifecycle**: `Proposed` → `Accepted` → (optionally) `Superseded`, `Amended` or `Deprecated`.
- Use [`template.md`](template.md) as the starting point.

## ADR vs. architecture note vs. guide

| Kind | Lives in | Answers |
|---|---|---|
| ADR | `docs/adr/` | *Why did we choose X over Y?* |
| Architecture note | `docs/architecture/` | *What non-obvious constraint is true about the code?* |
| Guide | `docs/guides/` | *How do I do X?* |

## Index

| ADR | Title | Status |
|-----|-------|--------|
| [001](001-hisab-ode-integration.md) | Hisab RK4 ODE integration | Superseded by 004 (P6) for 2.0 |
| [002](002-feature-gated-deps.md) | Feature-gated optional dependencies | Amended by 004 (P7) for 2.0 |
| [003](003-bridge-module-pattern.md) | Cross-module bridge pattern | Accepted |
| [004](004-cyrius-port-accuracy-reference.md) | Port to Cyrius against an accuracy reference, with no Rust in the tooling | Accepted; amended by 008 (the spec read as recorded facts) |
| [005](005-port-api-divergences.md) | API divergences of the Cyrius port | Accepted |
| [006](006-correct-rounding-and-accuracy-bounds.md) | Correct rounding and fixed accuracy bounds | Accepted |
| [007](007-serde-compatible-json.md) | JSON byte-identical to serde_json | Accepted |
| [008](008-the-reference-without-rust-old.md) | The reference without `rust-old/`: the spec's facts | Accepted |
