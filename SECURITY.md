# Security Policy

## Scope

Jivanu 2.x is a Cyrius library of microbiology computation: growth kinetics, metabolism and flux balance, genetics,
epidemiology, pharmacokinetics, antibiotic resistance, biofilms, taxonomy and stochastic simulation. It does no I/O: no
network, no filesystem, no logging. The `[lib.kimiya]` profile adds four functions on kimiya, a pure computation library
too. The Rust crate stays at 1.1.0 on crates.io, the port's functional spec, and gets no further releases.

## Attack Surface

| Area | Risk | Mitigation |
|------|------|------------|
| Floating-point computation | NaN or infinity spreading from edge-case inputs | Every public function validates its arguments first (finite, positive or non-negative as each requires) and refuses with `JVN_ERR_*`; `min`, `max` and `clamp` keep Rust's NaN rules (the stdlib's `f64_min`, `f64_max`, `f64_clamp`) |
| Trajectories and simulations | Unbounded memory from a large step count, or a stochastic run whose clock stops advancing | A trajectory writes into the caller's buffer of a stated capacity (`JVN_ERR_BUFFER_TOO_SMALL`), after Rust's own step limit; the SSA and tau-leaping never take more events or leaps than the buffer holds rows; their scratch is the caller's |
| Linear programming (FBA, FVA) | A degenerate or unbounded problem cycling | lp.rs's simplex, transcribed: Bland's rule after 50 degenerate pivots and an iteration cap, so every solve ends |
| Sequences | Long or malformed DNA and protein strings | Sequences are (pointer, length) bytes, read in linear time; any non-ASCII byte is an invalid character (`JVN_ERR_COMPUTATION_ERROR`); a result buffer is checked before any write |
| JSON documents | Crafted input | The `jvn_<type>_from_json` readers refuse what serde_json refuses, and also a ragged matrix and, in a field no type has, text that is not UTF-8, a lone surrogate escape and nesting past 512 levels ([ADR 007](docs/adr/007-serde-compatible-json.md)); reading 512 levels takes less than 512 KiB of stack (x86_64); they are fuzzed with 50,000 inputs under `cyrius fuzz --poison --bounds`, every accepted value written back and read again bit for bit. The `_a` forms parse on the caller's allocator (an arena reset per document) |
| Dependencies | Supply-chain compromise | `cyrius deps --locked` checks the committed, sha256-pinned `cyrius.lock`; the stdlib and the optional kimiya are vendored in `lib/`. No Rust toolchain is used ([ADR 004](docs/adr/004-cyrius-port-accuracy-reference.md)) |

## Supported Versions

| Version | Supported |
|---------|-----------|
| 2.1.x (Cyrius) | Yes — the current release; fixes land here |
| 2.0.x (Cyrius) | No — 2.1.0 keeps its API and its values; upgrade |
| 1.1.x (Rust) | Final release, frozen as the port's functional spec; no further Rust releases |
| < 1.1 | No |

## Reporting a Vulnerability

If you discover a security vulnerability in jivanu, please report it responsibly through
**GitHub Security Advisories**:

1. Go to the [Security tab](../../security/advisories) of this repository.
2. Click **"Report a vulnerability"**.
3. Fill in the details and submit.

**Do not open a public issue for security vulnerabilities.**

## Response Timeline

| Action | Target |
|---|---|
| Acknowledgement | Within **48 hours** |
| Initial assessment | Within **5 business days** |
| Fix for critical severity | Within **14 days** |
| Fix for high severity | Within **30 days** |
| Fix for moderate/low severity | Next scheduled release |

## Design Principles

- **No aborts in library code.** `src/` uses no `+?`, `-?`, `*?`, `panic`, `unwrap`, `assert_fatal` or `vec_push`.
  Errors are value-form `Result`s carrying `JVN_ERR_*` codes; an allocation that fails returns
  `JVN_ERR_OUT_OF_MEMORY`.
- **No allocation on repeated paths.** Steps, trajectories and stochastic events use the caller's records and buffers,
  because the default allocator never frees. Functions whose scratch depends on the input take an allocator (their
  `_a` form).
- **No global state.** The library writes no global of its own. A record is plain memory with no lock: stepping one
  record from two threads at once is a data race, where Rust's `&mut` made it a compile error.
- **Correctly rounded transcendentals** ([ADR 006](docs/adr/006-correct-rounding-and-accuracy-bounds.md)): the same
  bits on every target.

## Disclosure

We follow coordinated disclosure. Once a fix is released, we will publish a security advisory crediting the reporter
(unless anonymity is requested).
