# Getting started with jivanu

## Using the library

Declare jivanu in your `cyrius.cyml` with the bundle of the profile you need — `dist/jivanu.cyr` for the science,
`dist/jivanu-kimiya.cyr` with the chemistry bridges (declare kimiya 2.0.1 beside it) — and run `cyrius deps`: the
bundle is vendored into `lib/` and prepended to your builds.

```toml
[deps.jivanu]
git = "https://github.com/MacCracken/jivanu.git"
tag = "2.0.2"
modules = ["dist/jivanu.cyr"]
```

Every function returns a value-form `Result`: `var t, v = jvn_monod_kinetics(5.0, 0.5, 1.0);`, then `is_ok(t)` and
the value in `v`, or a `JVN_ERR_*` code in `v` (`jvn_error_name(v)` names it). Wide results fill your record or
buffer. [`../examples/basic.cyr`](../examples/basic.cyr) is a complete program, run from this repository as:

```sh
cyrius build docs/examples/basic.cyr build/examples/basic && ./build/examples/basic
```

Coming from the Rust crate 1.1.0? [`migration-2.0.md`](migration-2.0.md) maps its API onto this one.

## Building and testing

```sh
cyrius deps --features chemistry                # resolve dependencies (chemistry: the optional kimiya)
cyrius build src/main.cyr build/jivanu          # compile
python3 -I -B scripts/oracle/gen.py --write .   # write the golden corpus (generated, never committed)
cyrius test                                     # tests/*.tcyr, the two golden parity harnesses among them
cyrius bench                                    # benchmarks
bash scripts/gates.sh                           # every gate, on x86_64 ELF, PE and aarch64
```

## Layout

- `src/` — one file per Rust module (`src/growth.cyr`), its generated enums, field names and tables beside it
  (`src/growth_data.cyr`), listed in dependency order in `cyrius.cyml`'s profiles; the vendored correctly rounded
  primitives (`src/mathx*.cyr`) and JSON printer (`src/fmtf.cyr`); `src/main.cyr` is the scaffold.
- `tests/` — the Rust tests, ported (`tests/<module>.tcyr`, each `# rust …` marker naming the Rust test it ports); the
  golden corpus (`tests/golden/*.tsv`, generated) and its replays (`tests/parity.tcyr` for `[lib]`,
  `tests/parity_kimiya.tcyr` for the kimiya bridges); the fuzz (`*.fcyr`) and benchmark (`*.bcyr`) harnesses.
- `scripts/oracle/` — the Python models that write the golden rows and the generated files (`gen.py`) and the second,
  independent model that checks them (`validate.py`), on MPFR, with the accuracy references of ADR 006.
- `scripts/oracle/spec_facts.txt` — the functional spec, the Rust crate 1.1.0, as the tooling read it: its constants,
  tables, names and shapes, recorded before its source left the tree (ADR 008). Never edited by hand.

## Changing something

1. Follow the work loop in [`../../CLAUDE.md`](../../CLAUDE.md): one module at a time, then the cleanliness check.
2. A golden value is the function's accurate value: change the model in `scripts/oracle/` and regenerate
   (`python3 -I -B scripts/oracle/gen.py --write .`), never the golden file by hand; `validate.py` must agree.
3. Add the tests and benchmarks, run `bash scripts/gates.sh`, and record the change in the CHANGELOG and
   `docs/development/state.md`.

See [`../adr/template.md`](../adr/template.md) when a non-trivial design choice deserves an ADR.
