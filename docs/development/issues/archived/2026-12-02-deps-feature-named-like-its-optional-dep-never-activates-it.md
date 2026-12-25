# `cyrius deps`: a feature named like the optional dependency it turns on never activates it — closed

**Status: closed by cyrius 6.7.20** (its issue `2026-12-03-feature-naming-its-own-optional-dep-never-activates-it.md`);
**checked at 6.7.24 (2026-12-24).** The reproduction below, with `cyrius = "6.7.24"`: `cyrius deps -v --features kimiya`
resolves kimiya and its own dependencies, and `cyrius deps -v` without the feature still prints `skip optional dep (no
active feature): kimiya`. jivanu keeps the name `chemistry`: its recorded commands, its guides and CI use it.

**File in:** cyrius (`docs/development/issues/`)
**Cyrius version:** 6.7.18
**Discovered:** 2026-12-02, M0 step 3 of the jivanu Rust → Cyrius port (`jivanu/docs/development/jivanu-port-plan.md`)
**Severity:** Low–Medium. The optional dependency is silently skipped; a consumer that follows Cargo's habit
(`kimiya = ["dep:kimiya"]` there, a feature per optional dependency named after it) gets a bundle without it and no
error.

## Summary

With

```toml
[deps.kimiya]
git = "https://github.com/MacCracken/kimiya.git"
tag = "2.0.1"
modules = ["dist/kimiya.cyr"]
optional = true

[features]
default = []
kimiya = ["kimiya"]
```

`cyrius deps -v --features kimiya` prints `skip optional dep (no active feature): kimiya`, exits 0 and resolves
nothing. Renaming only the feature (`chemistry = ["kimiya"]`) and running `cyrius deps -v --features chemistry`
fetches kimiya 2.0.1 and its own dependencies (hisab 3.4.1, sakshi 2.5.10). The guide's manifest table
(`docs/guides/cyrius-guide.md`, the `[features] *` row: "a feature and the optional deps it turns on") does not say a
feature's name must differ from its dependencies' names.

## Reproduction

```sh
mkdir -p /tmp/f/src && cd /tmp/f
printf 'fn main() { return 0; }\nvar r = main();\nsys_exit_group(r);\n' > src/main.cyr
cat > cyrius.cyml <<'EOF'
[package]
name = "f"
version = "0.1.0"
language = "cyrius"
cyrius = "6.7.18"
[build]
entry = "src/main.cyr"
output = "build/f"
[deps]
stdlib = ["syscalls"]
[deps.kimiya]
git = "https://github.com/MacCracken/kimiya.git"
tag = "2.0.1"
modules = ["dist/kimiya.cyr"]
optional = true
[features]
default = []
kimiya = ["kimiya"]
EOF
cyrius deps -v --features kimiya      # "skip optional dep (no active feature): kimiya"; lib/ has no kimiya.cyr
sed -i 's/^kimiya = /chem = /' cyrius.cyml
cyrius deps -v --features chem        # fetches kimiya 2.0.1, hisab 3.4.1, sakshi 2.5.10
```

## Proposed fix

Activate an optional dependency whenever an active feature lists it, whatever the feature's name (a feature and a
dependency are different namespaces). If the overlap is meant to be refused, refuse it in the manifest check with an
error naming both, and say so in the guide's `[features]` row.

## Consumer-side workaround (jivanu)

Name the feature after the capability: `chemistry = ["kimiya"]`, as rasayan names `mcp = ["bote"]`.
