# ADR 008: The reference without `rust-old/`: the spec's facts

## Status

Accepted (2026-12-03, the 2.0.x upkeep, parts 2a–2c). Amends ADR 004's "the spec is read as text": after this, it
is read as recorded facts. Carried out: the maintainer deleted `rust-old/` the same day (`b8ce9b2`; the last commit
holding it is `3425fc7`). Released in 2.0.2.

## Context

jivanu 1.1.0, frozen in `rust-old/`, is the port's functional spec: the Python tooling reads its text and runs no Rust
(ADR 004). The port is done, and CLAUDE.md has the maintainer delete `rust-old/` then. But the tooling still read it
every run, through 25 files: the crate's 14 sources and two test files, its example, hisab 1.4.0's `ode.rs` and four
kimiya 1.2.0 files. The readers were:
- `gen.py`'s, through `rustsrc.py` and the emitters;
- `validate.py`'s second, independent reading;
- four probes' references;
- surface parity;
- the Rust-test ledger.

Deleting `rust-old/` would have broken the corpus, the validation, the probes, the gates and CI.

The constraint that shapes the choice: the two oracle models must stay independent (ADR 004). `validate.py` reads
the spec its own way (line scans, text splits) so that a reading mistake in `gen.py`'s readers is caught. And the
port moves away from Rust, so keeping the crate's text under another name does not count as retiring it.

## Decision

Every function that reads the spec becomes a **spec fact**: `@spec.fact(name)` in `scripts/oracle/spec.py`.

**The record.**
- Its answers are kept in `scripts/oracle/spec_facts.txt`, one line a call: `<reader>(<arguments>)<TAB><answer>`.
  The answer is a Python literal, written canonically: a set's members sorted, a dict in its insertion order.
- Arguments are strings and integers only, so a key names one call everywhere.
- The answers are numbers, names, tables and short strings. The crate's text is not kept.
- Each reader keeps its own logic. gen.py's facts (`rustsrc.*` and the emitters') and validate.py's (`validate.*`,
  `check_json.*`) are recorded apart, so the two readings stay two. They were compared, row by row, when they were
  recorded.

**`JIVANU_SPEC`.**
- Unset (the default): the record. A call it does not hold raises, naming the call.
- `check`: each answer is recomputed from `rust-old/` and must equal the record.
- `freeze`: each answer is recomputed and recorded.

**The drift guards** (expressions asserted present in the spec's text: the RK4 and right-hand-side lines, rng.rs's
sampler, error.rs's rules, kimiya 1.2.0's functions, the example) are facts that record `True` once they held. They
run again under `check` while `rust-old/` exists.

**Surface parity and the ledger keep working from the record**, so they become frozen checks:
- every public Rust item still has its `jvn_` name in `src/`: API stability for 2.x;
- every Rust test still has its `# rust` marker in `tests/`;
- the ledger's document is still current.

The ledger records each test's name and the jivanu modules its body calls, never the body.

**Scope.** The record holds 126 facts (68 KB): 55 gen.py's, 23 validate.py's, 48 the probes', surface parity's and
the ledger's. One answer carries incidental text. validate.py's line scan of `genetics.rs` keys a few table entries
by the code line before a `=>`, such as `let buf = codon.map(`, which the validator never looks up. The record keeps
the reader's answer exactly, rather than prune it and change the reading.

## Consequences

- **Positive:**
  - The reference no longer needs `rust-old/`. On a committed copy of the tree without it:
    - `gen.py --write` regenerates every golden file with every digest as recorded, and every generated source the
      same;
    - `validate.py` prints the same report;
    - the probes, surface parity, the ledger and the full gates pass.
  - The maintainer can delete `rust-old/`.
- **Negative:**
  - The spec can no longer be re-read. A reader that needs a new fact after `rust-old/` is gone has no source to
    record it from. But the spec is frozen and the port complete, so no new fact is expected; a 2.x feature has its
    own models (the roadmap), not a reading of 1.1.0.
  - The drift guards stop guarding once `rust-old/` is gone, since there is no text left to drift from.
- **Neutral:**
  - While `rust-old/` exists, `JIVANU_SPEC=check` re-proves the record. When the maintainer deletes it, the comments
    and docs that cite `rust-old/` paths stay as provenance, and CLAUDE.md's rules about `rust-old/` change.

## Alternatives considered

- **Keep the crate's text under another path** (`scripts/oracle/spec/*.rs`). That is the least code change, but it
  keeps the Rust, which retiring `rust-old/` means to drop.
- **Extract one structured schema** (constants, enums, structs, tables) and rewrite every reader against it. That is
  cleaner data, but it is one reading for both models, which loses validate.py's independence. It would also mean
  rewriting about 40 call sites, each a chance to change a reading.
- **Retire the readers' checks along with `rust-old/`.** surface parity and the ledger would lose their value as
  API-stability and test-retention checks, and validate.py has no other source for the facts its models compute
  with (the field types, taxonomy's predicates, the gas constant).
