"""Vendors impetus's serde_json f64 printer into src/fmtf.cyr (port plan P9, ADR 007; M1 part 3).

jivanu writes serde_json's text byte for byte (ADR 007), and an f64's text is the shortest digits that read back,
which neither the stdlib nor bayan gives (bayan's printer is Grisu2: it round-trips, but is not always shortest).
impetus 2.0.0's src/fmtf.cyr computes the shortest round-trip digits with Burger & Dybvig's free-format algorithm on
a small bignum (impetus's ADR 0010), and `im_fmt_f64_json` writes them in serde_json's form. rasayan and pramana
vendor the same file (rasayan whole, with its M0 probe 11 checking the JSON form against serde_json 1.0.154 itself
on 330,628 doubles while its Rust still ran; pramana only the JSON form). After pramana's scripts/vendor_fmtf.py,
this copies the dependency closure of `im_fmt_f64_json` (functions and globals with their doc comments, in impetus's
source order) from impetus's git tag (not its working tree), renaming `_im_` → `_jvn_im_`, `_IM_` → `_JVN_IM_` and
`im_fmt_f64_json` → `_jvn_fmt_f64_json`. Rust's Display form is not vendored: jivanu's errors carry no formatted
payload (ADR 005 row 1), so no output the port keeps uses it. impetus takes an f64's bits from its own mathx.cyr
(`_im_bits`), so the header defines `_jvn_im_bits`. A comment line the longer prefix pushes past 120 columns is
wrapped at its last space (lint's limit); nothing else changes.

Two pins: the tag's file must have SOURCE_SHA256 (a moved tag is refused), and with ../rasayan checked out, every
vendored item must be rasayan's src/fmtf.cyr item of the same name with `_ry_` read as `_jvn_im_` — the copy whose
JSON form was measured against serde_json. Usage, from the repo root:

    python3 -I -B scripts/vendor_fmtf.py .            # write src/fmtf.cyr from ../impetus
    python3 -I -B scripts/vendor_fmtf.py . --check    # exit 1 when src/fmtf.cyr differs from what ../impetus gives

Without ../impetus (CI checks out jivanu alone), `--check` compares src/fmtf.cyr with OUTPUT_SHA256, its sha256 when
this script last verified it against the tag (jivanu 2.0.1, audit T6: until then it reported "unverified" and passed).
With ../impetus it also checks OUTPUT_SHA256 is current, so a re-vendoring updates it in the same commit. Stdlib only.
"""

import hashlib
import os
import re
import subprocess
import sys

ROOT = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("-") else ".")
CHECK = "--check" in sys.argv
IMPETUS = os.path.join(os.path.dirname(ROOT), "impetus")
RASAYAN = os.path.join(os.path.dirname(ROOT), "rasayan", "src", "fmtf.cyr")
VERSION = "2.0.0"
SOURCE_SHA256 = "1d925be3b48c274e52f22b20360a929ed1237278e40307f7649031356ba19d57"
ROOTS = ["im_fmt_f64_json"]
OUT = os.path.join(ROOT, "src", "fmtf.cyr")
OUTPUT_SHA256 = "14fead0ad757094dfdb00366185d18839dd889063804dfcaa329501e3663412a"


def items(text):
    """{name: (start, end)} of the top-level `fn` and `var` items of text, each starting at its doc comment."""
    out = {}
    lines = text.split("\n")
    offs = [0]
    for ln in lines:
        offs.append(offs[-1] + len(ln) + 1)
    pat = re.compile(r"^(?:fn (\w+)\(|var (\w+))")
    for i, ln in enumerate(lines):
        m = pat.match(ln)
        if not m:
            continue
        j = i
        while j > 0 and lines[j - 1].startswith("#"):
            j -= 1
        k = i
        if m.group(1):
            while lines[k] != "}":
                k += 1
        elif "{" in ln and "}" not in ln:
            while not lines[k].startswith("}"):
                k += 1
        out[m.group(1) or m.group(2)] = (offs[j], offs[k + 1])
    return out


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


def rename(text):
    text = re.sub(r"\bim_fmt_f64_json\b", "_jvn_fmt_f64_json", text)
    text = re.sub(r"\b_im_", "_jvn_im_", text)
    return re.sub(r"\b_IM_", "_JVN_IM_", text)


def from_rasayan(text):
    """rasayan's text with its names read as this file's (`_ry_fmt_f64_json` is impetus's public printer)."""
    text = re.sub(r"\b_ry_fmt_f64_json\b", "_jvn_fmt_f64_json", text)
    text = re.sub(r"\b_ry_", "_jvn_im_", text)
    return re.sub(r"\b_RY_", "_JVN_IM_", text)


def code_of(text):
    """The code lines of an item, comments and blank lines dropped (rasayan's comments may name rasayan)."""
    return [ln for ln in text.split("\n") if ln.strip() and not ln.lstrip().startswith("#")]


def main():
    if not os.path.isdir(os.path.join(IMPETUS, ".git")):
        if CHECK:
            try:
                with open(OUT, "rb") as f:
                    got = hashlib.sha256(f.read()).hexdigest()
            except FileNotFoundError:
                got = "missing"
            if got != OUTPUT_SHA256:
                print("vendor_fmtf: src/fmtf.cyr differs from the sha256 recorded when it was last verified")
                return 1
            print("vendor_fmtf: ok (the sha256 recorded at the last verification against the tag; ../impetus not "
                  "checked out)")
            return 0
        print("vendor_fmtf: ../impetus not found", file=sys.stderr)
        return 1
    try:
        src = subprocess.run(["git", "-C", IMPETUS, "show", f"{VERSION}:src/fmtf.cyr"], capture_output=True,
                             text=True, check=True).stdout
        commit = subprocess.run(["git", "-C", IMPETUS, "rev-parse", "--short", VERSION], capture_output=True,
                                text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError) as e:
        print(f"vendor_fmtf: can't read impetus's tag {VERSION}: {e}", file=sys.stderr)
        return 1
    sha = hashlib.sha256(src.encode("utf-8")).hexdigest()
    if sha != SOURCE_SHA256:
        print(f"vendor_fmtf: impetus {VERSION}'s src/fmtf.cyr is {sha[:16]}…, not the pinned {SOURCE_SHA256[:16]}…")
        return 1
    defs = items(src)
    seen, stack = set(), list(ROOTS)
    while stack:
        name = stack.pop()
        if name in seen:
            continue
        seen.add(name)
        a, b = defs[name]
        for ref in re.findall(r"\b(_?[iI][mM]_\w+)\b", src[a:b]):
            if ref in defs and ref not in seen:
                stack.append(ref)
    order = sorted(seen, key=lambda n: defs[n][0])
    renamed = {n: rename(src[defs[n][0]:defs[n][1]]) for n in order}
    if os.path.exists(RASAYAN):
        ry = open(RASAYAN, encoding="utf-8").read()
        ry_defs = items(ry)
        for n in order:
            ry_name = re.sub(r"^_im_", "_ry_", re.sub(r"^_IM_", "_RY_", n))
            if n == "im_fmt_f64_json":
                ry_name = "_ry_fmt_f64_json"
            if ry_name not in ry_defs:
                print(f"vendor_fmtf: rasayan's src/fmtf.cyr has no {ry_name}")
                return 1
            a, b = ry_defs[ry_name]
            if code_of(from_rasayan(ry[a:b])) != code_of(renamed[n]):
                print(f"vendor_fmtf: {n} differs from rasayan's {ry_name}")
                return 1
        ry_note = f"identical in code to rasayan's copy ({len(order)} items)"
    else:
        ry_note = "rasayan's copy unchecked (no ../rasayan)"
    if re.search(r"\b_?[iI][mM]_", "".join(renamed.values()).replace("_jvn_im_", "").replace("_JVN_IM_", "")):
        print("vendor_fmtf: an impetus name survived the rename")
        return 1
    origin = f"impetus {VERSION} (tag {VERSION}, {commit})"
    head = [
        f"# fmtf.cyr — an f64 as serde_json 1.0.154 writes it, vendored from {origin} src/fmtf.cyr.",
        "# GENERATED by scripts/vendor_fmtf.py: do not edit. Regenerate: python3 -I -B scripts/vendor_fmtf.py .",
        "# (--check verifies it against ../impetus's tag and, where checked out, rasayan's copy)",
        "#",
        "# ADR 007: jivanu's JSON writes serde_json's text byte for byte, and bayan's Grisu2 printer is not",
        "# always shortest. `_jvn_fmt_f64_json(sb, x)` is impetus's `im_fmt_f64_json`: the shortest round-trip",
        "# digits by Burger & Dybvig on a small bignum (impetus ADR 0010), the closest to the exact value, an exact",
        "# tie to the even digit as serde_json's zmij, positional for decimal exponents −5 … 15 with \".0\" on an",
        "# integer, otherwise d.ddde±x, and `null` for NaN and ±∞. rasayan's M0 probe 11 measured this code against",
        "# serde_json 1.0.154 itself; jivanu's tests/golden/json.tsv pins it against two Python models (ADR 004).",
        "# The caller reserves room first, so the puts never grow the builder (src/json.cyr).",
        f"# {len(order)} items, in impetus's source order, renamed `_im_` → `_jvn_im_`, `_IM_` → `_JVN_IM_`; the",
        "# comments below are impetus's. impetus is GPL-3.0-only, as jivanu is.",
        "",
        "# An f64's bits as a word (impetus takes `_im_bits` from its mathx.cyr): an untyped parameter, an i64 return.",
        "#must_use",
        "fn _jvn_im_bits(x): i64 {",
        "    return x;",
        "}",
        "",
        "",
    ]
    text = "\n".join(head) + wrap("".join(renamed[n] + "\n" for n in order))
    text = text.rstrip("\n") + "\n"
    if CHECK:
        try:
            with open(OUT, encoding="utf-8") as f:
                old = f.read()
        except FileNotFoundError:
            old = None
        if old != text:
            print("vendor_fmtf: src/fmtf.cyr is stale (regenerate: python3 -I -B scripts/vendor_fmtf.py .)")
            return 1
        sha = hashlib.sha256(text.encode("utf-8")).hexdigest()
        if sha != OUTPUT_SHA256:
            print(f"vendor_fmtf: OUTPUT_SHA256 is stale; the tag gives {sha}")
            return 1
        print(f"vendor_fmtf: ok ({origin}: {len(order)} items; {ry_note})")
        return 0
    with open(OUT, "w", encoding="utf-8") as f:
        f.write(text)
    sha = hashlib.sha256(text.encode("utf-8")).hexdigest()
    print(f"wrote src/fmtf.cyr: {len(order)} items, {text.count(chr(10))} lines, from {origin}; {ry_note}")
    print(f"sha256 {sha}")
    if sha != OUTPUT_SHA256:
        print("vendor_fmtf: set OUTPUT_SHA256 to the sha256 above (--check fails until it is)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
