#!/usr/bin/env python3
"""Surface parity (port plan §6, every milestone's gate): every public item of the Rust spec has its Cyrius name.

    python3 -I -B scripts/surface_parity.py .

Adapted from rasayan's scripts/surface_parity.py (ushma's before it). For each Rust module whose milestone has come
(`PORTED`), it lists 1.1.0's src/<module>.rs's public items before `#[cfg(test)]` (recorded in the spec's facts,
spec_facts.txt: the source was rust-old/ until 2026-12-03, ADR 008) and checks that src/*.cyr defines
the name the port's rules (P8, the written `jvn_` prefix) give:

- `pub fn f`                                -> `fn jvn_f(`
- `impl T { pub fn m }`                     -> `fn jvn_<t>_m(`, with <t> from TYPES
- `pub struct T` / `pub enum T`             -> `struct <TYPES[T]>` / `enum <TYPES[T]>`
- `#[derive(Serialize)]` / `Deserialize`    -> `fn jvn_<t>_to_json(` / `fn jvn_<t>_from_json(` (P9, ADR 007)
- `impl Default for T`                      -> `fn jvn_<t>_default(`
- `pub const X: f64 | u32 | usize`          -> `const JVN_<MODULE>_X =` (src/constants.cyr, generated)
- `JivanuError::Variant`                    -> `JVN_ERR_<SNAKE>` in `enum JvnError` (ADR 005 row 1)
- `T::Variant`, another public enum         -> `JVN_<T>_<SNAKE>` in `enum <TYPES[T]>`

Where the rules give no single name, MAPPED lists the names that carry the item, and they are checked too: there are
no exemptions (`stdlib <file> <decl>` names a declaration of the vendored stdlib, lib/<file>.cyr). Every file under
rust-old/src is PORTED, SCHEDULED (its milestone not yet come; counted) or WIRING (module declarations, which Cyrius's
flat namespace and the [lib] module lists replace); a `pub fn` behind a `#[cfg(feature = …)]` must be defined in that
feature's profile file (FEATURE_FILES) and in no file of `[lib]` (bridge.rs's kimiya bridges, M7 part 2). The
crate-private modules (`rng`, `lp`) have no public item; their functions are checked by the golden corpus and the Rust-test ledger. Exits 1 on a missing name, an unaccounted file or
a MAPPED entry that names no Rust item.
"""
import re
import sys
from pathlib import Path

root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(Path(__file__).resolve().parent / "oracle"))
import spec  # noqa: E402  (the spec's facts: the Rust items read from rust-old/, recorded in spec_facts.txt)

# The modules whose milestone has come.
PORTED = ["error", "rng", "growth", "biofilm", "taxonomy", "lp", "metabolism", "genetics", "epidemiology", "pharmacokinetics",
          "resistance", "stochastic", "bridge"]
# The rest, with their milestone (port plan §3.1).
SCHEDULED = {}
# A Rust feature's items and the profile file that carries them (P7): bridge.rs's four `#[cfg(feature = "kimiya")]`
# functions must be defined in src/bridge_kimiya.cyr — the [lib.kimiya] bundle's addition — and in no file of [lib].
FEATURE_FILES = {"kimiya": "src/bridge_kimiya.cyr"}
WIRING = {
    "lib": "module declarations, the `pub use` re-export and the features: the [lib] / [lib.kimiya] lists",
}
# Rust type -> (Cyrius type, the `jvn_<t>_` prefix of its functions). Each module adds its types at its milestone.
TYPES = {
    "JivanuError": ("JvnError", "error"),
    "GrowthPhase": ("JvnGrowthPhase", "growth_phase"),
    "CompetitionOutcome": ("JvnCompetitionOutcome", "competition_outcome"),
    "TwoStrainState": ("JvnTwoStrainState", "two_strain_state"),
    "CompetitionParams": ("JvnCompetitionParams", "competition_params"),
    "GillespieEvent": ("JvnGillespieEvent", "gillespie_event"),
    "BiofilmStage": ("JvnBiofilmStage", "biofilm_stage"),
    "Domain": ("JvnDomain", "domain"),
    "GramStain": ("JvnGramStain", "gram_stain"),
    "CellShape": ("JvnCellShape", "cell_shape"),
    "OxygenRequirement": ("JvnOxygenRequirement", "oxygen_requirement"),
    "MicrobialProfile": ("JvnMicrobialProfile", "microbial_profile"),
    "InhibitionType": ("JvnInhibitionType", "inhibition_type"),
    "FermentationType": ("JvnFermentationType", "fermentation_type"),
    "Reaction": ("JvnReaction", "reaction"),
    "MetabolicNetwork": ("JvnMetabolicNetwork", "metabolic_network"),
    "FbaResult": ("JvnFbaResult", "fba_result"),
    "AminoAcid": ("JvnAminoAcid", "amino_acid"),
    "ChargeClass": ("JvnChargeClass", "charge_class"),
    "GeneTransferMechanism": ("JvnGeneTransferMechanism", "gene_transfer_mechanism"),
    "SirState": ("JvnSirState", "sir_state"),
    "SeirState": ("JvnSeirState", "seir_state"),
    "SeirParams": ("JvnSeirParams", "seir_params"),
    "SirsState": ("JvnSirsState", "sirs_state"),
    "SirsParams": ("JvnSirsParams", "sirs_params"),
    "TwoCompartmentState": ("JvnTwoCompartmentState", "two_compartment_state"),
    "TwoCompartmentParams": ("JvnTwoCompartmentParams", "two_compartment_params"),
    "AntibioticClass": ("JvnAntibioticClass", "antibiotic_class"),
    "DrugInteraction": ("JvnDrugInteraction", "drug_interaction"),
    "CheckerboardResult": ("JvnCheckerboardResult", "checkerboard_result"),
    "StochasticReaction": ("JvnStochasticReaction", "stochastic_reaction"),
    "StochasticState": ("JvnStochasticState", "stochastic_state"),
    "TimeKillPoint": ("JvnTimeKillPoint", "time_kill_point"),
    "OralTimeKillParams": ("JvnOralTimeKillParams", "oral_time_kill_params"),
}
# Rust item -> the Cyrius names that carry it, where the rules give none.
MAPPED = {
    # Display: the fixed part of the message, and the variant's name (ADR 005 row 1: no payload).
    "error::JivanuError: Display": ["fn jvn_error_message", "fn jvn_error_name"],
    # `Result<T>` is the stdlib's value-form Result, its Err payload a JVN_ERR_* code (ADR 005 row 1).
    "error::type Result": ["stdlib result enum Result"],
}
# Public scalar constants: the Rust types src/constants.cyr carries as `const`.
SCALAR = ("f64", "u32", "usize", "u64")


def snake(camel):
    return re.sub(r"(?<!^)([A-Z])", r"_\1", camel).lower()


def rust_source(module):
    src = (spec.RUST / "src" / f"{module}.rs").read_text()
    cut = src.find("#[cfg(test)]")
    return src if cut < 0 else src[:cut]


@spec.fact("surface_parity.rust_items")
def rust_items(module):
    """(label, kind, type, name) for each public item (`pub`, not `pub(crate)`)."""
    src = rust_source(module)
    items = []
    impl = None
    depth = 0
    derives = []
    for line in src.splitlines():
        s = line.strip()
        dm = re.match(r"#\[derive\(([^)]*)\)\]", s)
        if dm and depth == 0:
            derives = [d.strip().split("::")[-1] for d in dm.group(1).split(",")]
        if depth == 0:
            im = re.match(r"impl(?:<[^>]*>)?\s+(?:(\w+(?:::\w+)*)\s+for\s+)?(\w+)", s)
            if im:
                impl = im.group(2) if im.group(1) is None else None
            tm = re.match(r"pub (struct|enum) (\w+)", s)
            if tm:
                kind, ty = tm.groups()
                items.append((f"{kind} {ty}", kind, ty, ty))
                for d in ("Serialize", "Deserialize"):
                    if d in derives:
                        items.append((f"{ty}: {d}", d, ty, ty))
                if "Error" in derives:
                    items.append((f"{ty}: Display", "Display", ty, ty))
                derives = []
            cm = re.match(r"pub const ([A-Z][A-Z0-9_]*)\s*:\s*(&?\[?&?(?:'static\s+)?\w+)", s)
            if cm:
                name, ty = cm.groups()
                items.append((f"const {name}", "const", ty.lstrip("&[").replace("'static ", ""), name))
            am = re.match(r"pub type (\w+)", s)
            if am:
                items.append((f"type {am.group(1)}", "type", None, am.group(1)))
        tr = re.match(r"impl(?:<[^>]*>)?\s+(?:std::fmt::|core::fmt::)?(Default|Display)\s+for\s+(\w+)", s)
        if tr and depth == 0:
            items.append((f"{tr.group(2)}: {tr.group(1)}", tr.group(1), tr.group(2), tr.group(2)))
        fm = re.match(r"pub (?:const |async )?fn (\w+)", s)
        if fm:
            if impl and depth >= 1:
                items.append((f"{impl}::{fm.group(1)}", "method", impl, fm.group(1)))
            elif depth == 0:
                items.append((fm.group(1), "fn", None, fm.group(1)))
        depth += line.count("{") - line.count("}")
        if depth == 0 and s.endswith("}"):
            impl = None
    if module == "error":
        body = src[src.index("pub enum JivanuError"):]
        body = body[: body.index("\n}")]
        for v in re.findall(r"^\s{4}([A-Z]\w+)", body, re.M):
            items.append((f"JivanuError::{v}", "variant", "JivanuError", v))
    for em in re.finditer(r"^pub enum (\w+) \{\n(.*?)^\}", src, re.M | re.S):
        if em.group(1) == "JivanuError":
            continue
        for v in re.findall(r"^\s{4}([A-Z]\w+)", em.group(2), re.M):
            items.append((f"{em.group(1)}::{v}", "member", em.group(1), v))
    return items


cyr = "\n".join(p.read_text() for p in sorted((root / "src").glob("*.cyr")))


@spec.fact("surface_parity.feature_gated")
def feature_gated(module):
    """{fn name: feature} of the `pub fn`s right after a `#[cfg(feature = "<feature>")]` (attributes between
    allowed)."""
    out, feature = {}, None
    for line in rust_source(module).splitlines():
        s = line.strip()
        m = re.match(r'#\[cfg\(feature = "(\w+)"\)\]', s)
        if m:
            feature = m.group(1)
            continue
        fm = re.match(r"pub (?:const )?fn (\w+)", s)
        if fm and feature:
            out[fm.group(1)] = feature
        if s and not s.startswith("#[") and not s.startswith("///"):
            feature = None
    return out


def defined(spec):
    """`fn x`, `const X`, `struct X`, `enum X` defined at the start of a line of src/*.cyr, or `stdlib <file> <kind>
    <name>` in lib/<file>.cyr."""
    if spec.startswith("stdlib "):
        _, f, kind, name = spec.split(" ")
        path = root / "lib" / f"{f}.cyr"
        return path.exists() and re.search(rf"^{kind} {name}\b", path.read_text(), re.M) is not None
    kind, name = spec.split(" ", 1)
    pat = {"fn": rf"^fn {name}\(", "const": rf"^(?:const|var) {name}\s*(?::\s*\w+\s*)?=",
           "struct": rf"^struct {name}\b", "enum": rf"^enum {name}\b"}[kind]
    return re.search(pat, cyr, re.M) is not None


def const_name(module, name):
    return f"const JVN_{module.upper()}_{name}"


def counterpart(module, kind, ty, name):
    """The Cyrius names an item's rule gives, or None when the rule gives none."""
    t = TYPES.get(ty)
    if kind == "fn":
        return [f"fn jvn_{name}"]
    if kind == "method" and t:
        return [f"fn jvn_{t[1]}_{name}"]
    if kind in ("struct", "enum") and t:
        return [f"{kind} {t[0]}"]
    if kind == "Serialize" and t:
        return [f"fn jvn_{t[1]}_to_json"]
    if kind == "Deserialize" and t:
        return [f"fn jvn_{t[1]}_from_json"]
    if kind == "Default" and t:
        return [f"fn jvn_{t[1]}_default"]
    if kind == "const" and ty in SCALAR:
        return [const_name(module, name)]
    if kind == "variant":
        return [f"const JVN_ERR_{snake(name).upper()}"]
    if kind == "member" and t:
        return [f"{t[0]} JVN_{t[1].upper()}_{snake(name).upper()}"]
    return None


def variant_defined(spec, enum="JvnError"):
    """An error code is a member of `enum JvnError`; an enum value of its enum."""
    head, name = spec.split(" ", 1)
    if head != "const":
        enum = head
    m = re.search(rf"^enum {enum} \{{(.*?)^\}}", cyr, re.M | re.S)
    return m is not None and re.search(rf"\b{name}\s*=", m.group(1)) is not None


lib_files = re.search(r"^\[lib\]\nmodules = \[(.*?)\]", (root / "cyrius.cyml").read_text(), re.M | re.S).group(1)
lib_cyr = "\n".join((root / f).read_text() for f in re.findall(r'"([^"]+)"', lib_files))
missing = 0
seen_mapped = set()
gated_seen = {}
for module in PORTED:
    items = rust_items(module)
    gated = feature_gated(module)
    found = 0
    for label, kind, ty, name in items:
        key = f"{module}::{label}"
        if kind == "fn" and name in gated:
            feature = gated[name]
            home = (root / FEATURE_FILES[feature]).read_text() if feature in FEATURE_FILES else ""
            where = [] if re.search(rf"^fn jvn_{name}\(", home, re.M) else [f"not in {FEATURE_FILES.get(feature)}"]
            where += [f"in [lib]"] if re.search(rf"^fn jvn_{name}\(", lib_cyr, re.M) else []
            if where:
                missing += 1
                print(f"MISSING  {key} (feature `{feature}`): fn jvn_{name} " + ", ".join(where))
            else:
                found += 1
                gated_seen.setdefault((module, feature), []).append(name)
            continue
        names = MAPPED.get(key)
        if names is not None:
            seen_mapped.add(key)
        else:
            names = counterpart(module, kind, ty, name)
        if names is None:
            missing += 1
            print(f"MISSING  {key}: no rule gives its Cyrius name and MAPPED has no entry")
            continue
        absent = [n for n in names if not (variant_defined(n) if kind in ("variant", "member") else defined(n))]
        if absent:
            missing += 1
            print(f"MISSING  {key}: {', '.join(absent)}")
        else:
            found += 1
    print(f"{module:<20} {found}/{len(items)} Rust public items have their Cyrius names")
for key in MAPPED:
    module, label = key.split("::", 1)
    if key in seen_mapped:
        continue
    if module in SCHEDULED and label in {lab for lab, *_ in rust_items(module)}:
        continue  # mapped ahead of its milestone; checked once the module is PORTED
    missing += 1
    print(f"STALE    MAPPED names {key}, which is no public Rust item")
# Public scalar constants would be generated for every module at once (src/constants.cyr), so they are checked
# everywhere; jivanu 1.1.0 has none (its five constants are private: rng.rs's three, lp.rs's two).
consts = 0
for module in SCHEDULED:
    for label, kind, ty, name in rust_items(module):
        if kind == "const" and ty in SCALAR:
            consts += 1
            if not defined(const_name(module, name)):
                missing += 1
                print(f"MISSING  {module}::{label}: {const_name(module, name)}")
print(f"{'constants':<20} {consts} public scalar constants of the scheduled modules have their Cyrius names")
for module, ms in SCHEDULED.items():
    print(f"{module:<20} {len(rust_items(module))} Rust public items, scheduled for {ms}")
for (module, feature), names in sorted(gated_seen.items()):
    print(f"{module:<20} {len(names)} behind feature `{feature}`, in {FEATURE_FILES[feature]} only: "
          + ", ".join(names))
known = set(PORTED) | set(SCHEDULED) | set(WIRING)
@spec.fact("surface_parity.rust_modules")
def rust_modules():
    """Every module of rust-old/src, by its path below src/ without `.rs`."""
    return [str(p.relative_to(spec.RUST / "src"))[:-3] for p in sorted((spec.RUST / "src").rglob("*.rs"))]


for mod in rust_modules():
    if mod not in known:
        missing += 1
        print(f"UNKNOWN  rust-old/src/{mod}.rs is not ported, scheduled or wiring")
for mod, why in WIRING.items():
    print(f"{mod:<20} wiring: {why}")
print(f"surface parity: {missing} missing")
sys.exit(1 if missing else 0)
