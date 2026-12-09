"""Vendors jivanu's correctly rounded primitives into src/mathx_data.cyr and src/mathx.cyr (port plan P5, ADR 006).

jivanu's spec calls exp, exp_m1, ln, ln_1p and powf; its golden values are correctly rounded, so the port needs those
five correctly rounded and target-independent. kimiya 2.0.2 has exp, expm1, ln and pow — two-phase (Ziv) on
MPFR-generated tables, from + − × ÷, `f64_sqrt` and integer bit operations only. pramana 2.0.2 adds log1p on kimiya's
ln core (its src/crmath_ext.cyr, over its own copy of kimiya's code, src/crmath.cyr). No sibling has a public one, and
ganita's tier is not correctly rounded (the upstream drafts in docs/development/issues/).

After pramana's scripts/vendor_crmath.py: this copies, from each project's git tag (not its working tree),
- from kimiya's src/mathx.cyr and src/mathx_data.cyr: the dependency closure of ROOTS and of every kimiya name
  pramana's log1p calls, in kimiya's source order, renamed `_km_` → `_jvn_km_` and `_KM_` → `_JVN_KM_`;
- from pramana's src/crmath_ext.cyr: log1p's own functions (LOG1P), renamed `_pmn_km_` → `_jvn_km_` (pramana's names
  for kimiya's code, so they land on the same functions) and `_pmn_` → `_jvn_pmn_`.
Each function keeps its doc comment, proofs and error bounds. A comment line the longer prefix pushes past 120 columns
is wrapped at its last space (lint's limit); nothing else changes.

Since kimiya 2.0.2 the ten tables of src/mathx_data.cyr are `const` string literals and the scalars stay `var`s
(kimiya's docs/architecture/001-vendored-mathx.md), so the data items are both kinds. Each `const` line is copied byte
for byte with only its name renamed: the compiler stores identical literals once, so jivanu's copy, kimiya's and every
other vendor's in one program share one stored copy of the bytes. A const has no storage and takes no `&`. The tags'
code is copied as it is: a sibling's code is fixed at its source, never here. So a tag whose code takes the address of
a const table (pramana 2.0.1's `_pmn_log1p_td` read `&_PMN_KM_CR_LN_ACC`; pramana 2.0.2 reads the const) is refused
rather than written, since the file would not compile. Usage, from the repo root:

    python3 -I -B scripts/vendor_mathx.py .            # write src/mathx_data.cyr and src/mathx.cyr
    python3 -I -B scripts/vendor_mathx.py . --check    # exit 1 when either differs from what the tags give

Without ../kimiya and ../pramana (CI checks out jivanu alone), `--check` compares the two files with OUTPUT_SHA256,
their sha256 when this script last verified them against the tags (jivanu 2.0.1, audit T6: until then it reported
"unverified" and passed). With the siblings it also checks OUTPUT_SHA256 is current, so a re-vendoring updates it in
the same commit. Stdlib only.
"""

import hashlib
import os
import re
import subprocess
import sys

ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else ".")
CHECK = "--check" in sys.argv
KIMIYA = os.path.join(os.path.dirname(ROOT), "kimiya")
PRAMANA = os.path.join(os.path.dirname(ROOT), "pramana")
KIMIYA_TAG = "2.0.2"
PRAMANA_TAG = "2.0.2"
ROOTS = ["_km_cr_exp", "_km_cr_expm1", "_km_cr_ln", "_km_cr_pow"]
LOG1P = ["_pmn_log1p_special", "_pmn_log1p_small_core", "_pmn_cr_log1p_fast", "_pmn_log1p_td", "_pmn_cr_log1p_acc",
         "_pmn_cr_log1p"]
OUT_DATA = os.path.join(ROOT, "src", "mathx_data.cyr")
OUT_FNS = os.path.join(ROOT, "src", "mathx.cyr")
OUTPUT_SHA256 = {
    "src/mathx_data.cyr": "6e9974698c197e06e1ee53c4b500defc35b89c3227b147ee8f2c84c3858cf644",
    "src/mathx.cyr": "a0f278b9de28eb3fc004808471340f4e7160104db23226a8351d87f9ba3cbd45",
}


def sha256_of(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def check_pinned():
    """Without the siblings: the committed files against OUTPUT_SHA256."""
    bad = []
    for rel, want in OUTPUT_SHA256.items():
        try:
            with open(os.path.join(ROOT, rel), "rb") as f:
                got = hashlib.sha256(f.read()).hexdigest()
        except FileNotFoundError:
            got = "missing"
        if got != want:
            bad.append(rel)
    if bad:
        print(f"vendor_mathx: {', '.join(bad)}: not the sha256 recorded at the last verification against the tags")
        return 1
    print("vendor_mathx: ok (the sha256 recorded at the last verification against the tags; ../kimiya and "
          "../pramana not checked out)")
    return 0


def items(text, kind):
    """{name: (start, end)} of the top-level `fn`, `var` or `const` items of text, each starting at its doc comment."""
    out = {}
    lines = text.split("\n")
    offs = [0]
    for ln in lines:
        offs.append(offs[-1] + len(ln) + 1)
    pat = re.compile({"fn": r"^fn (\w+)\(", "var": r"^var (\w+)", "const": r"^const (\w+)"}[kind])
    for i, ln in enumerate(lines):
        m = pat.match(ln)
        if not m:
            continue
        j = i
        while j > 0 and lines[j - 1].startswith("#"):
            j -= 1
        k = i
        if kind == "fn":
            while lines[k] != "}":
                k += 1
        elif "{" in ln and "}" not in ln:
            while not lines[k].startswith("}"):
                k += 1
        out[m.group(1)] = (offs[j], offs[k + 1])
    return out


def git_show(repo, tag, path):
    return subprocess.run(["git", "-C", repo, "show", f"{tag}:{path}"], capture_output=True, text=True,
                          check=True).stdout


def short(repo, tag):
    return subprocess.run(["git", "-C", repo, "rev-parse", "--short", f"{tag}^{{commit}}"], capture_output=True,
                          text=True, check=True).stdout.strip()


def wrap(text):
    out = []
    for line in text.split("\n"):
        stripped = line.lstrip()
        if len(line) <= 120 or not stripped.startswith("#"):
            out.append(line)
            continue
        lead = line[: len(line) - len(stripped)] + "# "
        cut = line.rfind(" ", 0, 121)
        out.append(line[:cut])
        out.append(lead + line[cut + 1:])
    return "\n".join(out)


def rename_kimiya(text):
    return wrap(re.sub(r"\b_KM_", "_JVN_KM_", re.sub(r"\b_km_", "_jvn_km_", text)))


def rename_pramana(text):
    text = re.sub(r"\b_pmn_km_", "_jvn_km_", text)
    text = re.sub(r"\b_PMN_KM_", "_JVN_KM_", text)
    text = re.sub(r"\b_pmn_", "_jvn_pmn_", text)
    text = re.sub(r"\b_PMN_", "_JVN_PMN_", text)
    return wrap(text)


def build():
    src = git_show(KIMIYA, KIMIYA_TAG, "src/mathx.cyr")
    data = git_show(KIMIYA, KIMIYA_TAG, "src/mathx_data.cyr")
    ext = git_show(PRAMANA, PRAMANA_TAG, "src/crmath_ext.cyr")
    # The data file's items: the scalars are `var`s and, since kimiya 2.0.2, the tables `const` literals.
    dconsts = items(data, "const")
    fns, dvars, consts = items(src, "fn"), {**items(data, "var"), **dconsts}, items(src, "const")
    efns = items(ext, "fn")
    missing = [r for r in ROOTS if r not in fns] + [r for r in LOG1P if r not in efns]
    if missing:
        raise SystemExit(f"vendor_mathx: missing at the tags: {', '.join(missing)}")
    # log1p's own references: kimiya's code under pramana's names, which must exist in kimiya, and pramana's own.
    roots = list(ROOTS)
    for name in LOG1P:
        a, b = efns[name]
        body = ext[a:b]
        for ref in re.findall(r"\b_(?:pmn_km|PMN_KM)_\w+\b", body):
            km = re.sub(r"^_pmn_km_", "_km_", re.sub(r"^_PMN_KM_", "_KM_", ref))
            if km in fns:
                roots.append(km)
            elif km not in dvars and km not in consts:
                raise SystemExit(f"vendor_mathx: pramana's log1p calls {ref}, which kimiya {KIMIYA_TAG} lacks")
        for ref in re.findall(r"\b_pmn_(?!km_)\w+\b", body):
            if ref not in LOG1P:
                raise SystemExit(f"vendor_mathx: pramana's log1p calls {ref}, outside the vendored set")
    seen, need, cneed, stack = set(), set(), set(), list(roots)
    log1p_text = "".join(ext[efns[n][0]:efns[n][1]] for n in LOG1P)
    for ref in re.findall(r"\b_(?:PMN_KM)_\w+\b", log1p_text):
        km = "_KM_" + ref[len("_PMN_KM_"):]
        if km in dvars:
            need.add(km)
        elif km in consts:
            cneed.add(km)
    while stack:
        name = stack.pop()
        if name in seen:
            continue
        seen.add(name)
        a, b = fns[name]
        body = src[src.index("fn " + name + "(", a):b]
        for ref in re.findall(r"\b(_[kK][mM]_\w+)\b", body):
            if ref in fns and ref not in seen:
                stack.append(ref)
            elif ref in dvars:
                need.add(ref)
            elif ref in consts:
                cneed.add(ref)
    order_fns = sorted(seen, key=lambda n: fns[n][0])
    order_vars = sorted(need, key=lambda n: dvars[n][0])
    order_consts = sorted(cneed, key=lambda n: consts[n][0])
    ntab = sum(1 for n in order_vars if n in dconsts)
    korigin = f"kimiya {KIMIYA_TAG} (tag {KIMIYA_TAG}, {short(KIMIYA, KIMIYA_TAG)})"
    porigin = f"pramana {PRAMANA_TAG} (tag {PRAMANA_TAG}, {short(PRAMANA, PRAMANA_TAG)})"
    data_head = [
        "# mathx_data.cyr — the tables of jivanu's correctly rounded primitives, vendored from",
        f"# {korigin} src/mathx_data.cyr, where they are generated from MPFR.",
        "# GENERATED by scripts/vendor_mathx.py: do not edit. Regenerate: python3 -I -B scripts/vendor_mathx.py .",
        "# (--check verifies it against ../kimiya)",
        "#",
        f"# The {ntab} tables and {len(order_vars) - ntab} scalars src/mathx.cyr reads, renamed `_KM_` → `_JVN_KM_`. "
        "kimiya is GPL-3.0-only, as jivanu is.",
        "# Each table is a `const` string literal, copied byte for byte with only its name renamed: word i is",
        "# load64(NAME + 8·i), with no `&`. A program stores identical literals once, so this copy, kimiya's and every",
        "# other vendor's share one stored copy of the bytes (kimiya's docs/architecture/001-vendored-mathx.md).",
        "# UPSTREAM: ganita:docs/development/issues/2026-11-09-correctly-rounded-exp-sin-cos-hypot.md (jivanu's addendum)",
        "#   replace with ganita's correctly rounded tier once it has one; parity: every class C row at 0 ulp",
        "",
        "",
    ]
    fns_head = [
        f"# mathx.cyr — jivanu's correctly rounded f64 primitives, vendored from {korigin}",
        f"# src/mathx.cyr and {porigin} src/crmath_ext.cyr.",
        "# GENERATED by scripts/vendor_mathx.py: do not edit. Regenerate: python3 -I -B scripts/vendor_mathx.py .",
        "# (--check verifies it against ../kimiya and ../pramana)",
        "#",
        "# Port plan P5, ADR 006: `_jvn_km_cr_exp`, `_jvn_km_cr_expm1`, `_jvn_km_cr_ln` and `_jvn_km_cr_pow` are kimiya's",
        "# `_km_cr_*` (`_km_` → `_jvn_km_`, `_KM_` → `_JVN_KM_`); `_jvn_pmn_cr_log1p` is pramana's `_pmn_cr_log1p`",
        "# (`_pmn_` → `_jvn_pmn_`), on kimiya's ln core under the same renaming. Each is two-phase (Ziv): a fast path with",
        "# a proven error bound and a rounding test, then a triple-double accurate path; the same bits on every target.",
        f"# {len(order_fns)} of kimiya's functions in its source order, then pramana's {len(LOG1P)}; the ADR and section",
        "# numbers in the comments are the source projects'. The tables are src/mathx_data.cyr. kimiya and pramana are",
        "# GPL-3.0-only, as jivanu is. Rust's semantics for min / max / clamp and the rest are jivanu's own (src/f64.cyr).",
        "",
        "",
    ]
    data_text = "\n".join(data_head) + rename_kimiya("".join(data[dvars[n][0]:dvars[n][1]] + "\n" for n in order_vars))
    fns_text = ("\n".join(fns_head)
                + rename_kimiya("".join(src[consts[n][0]:consts[n][1]] + "\n" for n in order_consts)
                                + "".join(src[fns[n][0]:fns[n][1]] + "\n" for n in order_fns))
                + rename_pramana("".join(ext[efns[n][0]:efns[n][1]] + "\n" for n in LOG1P)))
    stale = sorted(set(re.findall(r"&(_JVN_KM_\w+)\b", fns_text)) & {"_JVN_KM_" + t[len("_KM_"):] for t in dconsts})
    if stale:
        raise SystemExit(f"vendor_mathx: the tags' code takes the address of a const table, which has no storage: "
                         f"{', '.join(stale)} (renamed). Fix it at its source and re-vendor from that tag")
    return (data_text.rstrip("\n") + "\n", fns_text.rstrip("\n") + "\n", len(order_fns), len(order_vars), ntab,
            korigin, porigin)


def main():
    for repo in (KIMIYA, PRAMANA):
        if not os.path.isdir(os.path.join(repo, ".git")):
            if CHECK:
                return check_pinned()
            print(f"vendor_mathx: {repo} not found", file=sys.stderr)
            return 1
    try:
        data_text, fns_text, nf, nv, ntab, korigin, porigin = build()
    except (OSError, subprocess.CalledProcessError) as e:
        print(f"vendor_mathx: can't read the tags: {e}", file=sys.stderr)
        return 1
    if CHECK:
        stale = []
        for path, text in ((OUT_DATA, data_text), (OUT_FNS, fns_text)):
            try:
                with open(path, encoding="utf-8") as f:
                    if f.read() != text:
                        stale.append(os.path.relpath(path, ROOT))
            except FileNotFoundError:
                stale.append(os.path.relpath(path, ROOT))
        if stale:
            print(f"vendor_mathx: {', '.join(stale)} stale (regenerate: python3 -I -B scripts/vendor_mathx.py .)")
            return 1
        pins = {"src/mathx_data.cyr": sha256_of(data_text), "src/mathx.cyr": sha256_of(fns_text)}
        if pins != OUTPUT_SHA256:
            print(f"vendor_mathx: OUTPUT_SHA256 is stale; the tags give {pins}")
            return 1
        print(f"vendor_mathx: ok ({korigin}: {nf} functions, {ntab} tables, {nv - ntab} scalars; {porigin}: "
              f"{len(LOG1P)} functions)")
        return 0
    for path, text in ((OUT_DATA, data_text), (OUT_FNS, fns_text)):
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        print(f"wrote {os.path.relpath(path, ROOT)}: {text.count(chr(10))} lines, sha256 {sha256_of(text)}")
    print(f"{nf} functions, {ntab} tables and {nv - ntab} scalars from {korigin}; {len(LOG1P)} functions from "
          f"{porigin}")
    if {"src/mathx_data.cyr": sha256_of(data_text), "src/mathx.cyr": sha256_of(fns_text)} != OUTPUT_SHA256:
        print("vendor_mathx: set OUTPUT_SHA256 to the sha256 above (--check fails until it is)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
