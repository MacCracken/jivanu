"""tests/golden/genetics.tsv: genetics.rs's behaviour (M4), read from rust-old's source text; the tables themselves are
emit/m_genetics_tables.py's (genetics_tables.tsv and src/genetics_data.cyr).

Rows (model written here, on genetics.rs's operation order; Python's binary64 operators; a u64 as f64 is Python's
correctly rounded int-to-float, as Rust's `as f64`):
- `genetics::mutation_rate` (u64 mutations, bases, generations; class B), `genetics::hardy_weinberg` (p; out
  `f:p² f:2pq f:q²`, B), `genetics::selection_coefficient` (B), each over seeded points, every special value and edge;
- `genetics::gc_content` (B) and `genetics::invalid_dna_char` (A: the character genetics.rs's error message names, as
  the port's `jvn_dna_invalid_char` reports it — its scalar value, U+FFFD for a byte sequence that is no UTF-8, -1 for
  none) on sequences of every length from 0 to 10⁵ bases, both cases, and every kind of invalid byte;
- `genetics::translate_codon_to_aa` and `genetics::translate_codon` (A) on all 64 codons in all 8 case patterns, every
  wrong length and invalid base, multi-byte characters; `genetics::codon_degeneracy` (A) on the 21 amino acids;
- `genetics::reverse_complement`, `genetics::translate_orf` (A) and `genetics::protein_molecular_weight` (B) on seeded
  sequences — stops at every position, partial trailing codons, invalid codons before and after the first stop,
  non-ASCII input, 10⁵-base inputs;
- the JSON (ADR 007) of AminoAcid, ChargeClass and GeneTransferMechanism: every variant written, documents read.
A sequence is an `s:` token of its bytes; a char output an `s:` of its UTF-8."""
import math

import golden as g
import model_json as J
import rustsrc
from m_genetics_tables import codon_degeneracy, codon_order
from m_growth import SPECIAL, Ranges, hash_seed, nxt

INF = math.inf
M64 = (1 << 64) - 1
ENUMS = ["AminoAcid", "ChargeClass", "GeneTransferMechanism"]
WATER = 18.015


class Err(Exception):
    pass


def _finite(x):
    if x != x or x in (INF, -INF):
        raise Err()


def _pos(x):
    _finite(x)
    if not x > 0.0:
        raise Err()


class Tables:
    """genetics.rs's tables, read from the source by rustsrc.py (as m_genetics_tables.py writes them)."""

    def __init__(self):
        self.aa = rustsrc.enum_variants("genetics", "AminoAcid")
        self.codons = rustsrc.codon_arms()
        self.letters = rustsrc.one_letter_arms()
        self.one = {v: t[1] for v, t in rustsrc.method_match("genetics", "AminoAcid", "one_letter").items()}
        self.mw = {v: float(t) for v, t in rustsrc.method_match("genetics", "AminoAcid", "molecular_weight").items()}
        self.degeneracy = codon_degeneracy(self.aa)


# ── the functions ──

def mutation_rate(mutations, bases, generations):
    if bases == 0 or generations == 0:
        raise Err()
    return float(mutations) / (float(bases) * float(generations))


def hardy_weinberg(p):
    _finite(p)
    if not (0.0 <= p <= 1.0):
        raise Err()
    q = 1.0 - p
    return (p * p, 2.0 * p * q, q * q)


def gc_content(dna):
    if not dna:
        raise Err()
    gc = 0
    for b in dna:
        u = b - 32 if 97 <= b <= 122 else b
        if u in (71, 67):
            gc += 1
        elif u not in (65, 84):
            raise Err()
    return float(gc) / float(len(dna))


def invalid_dna_char(dna):
    """The first character not A, C, G or T (either case): its scalar value (decoded as Rust's from_utf8_lossy would
    decode the bytes there: U+FFFD for an invalid sequence), or -1."""
    for i, b in enumerate(dna):
        if chr(b) in "ACGTacgt":
            continue
        for n in (1, 2, 3, 4):
            try:
                return ord(dna[i:i + n].decode("utf-8"))
            except UnicodeDecodeError:
                continue
        return 0xFFFD
    return -1


def selection_coefficient(fm, fw):
    _finite(fm)
    _pos(fw)
    return (fm - fw) / fw


def decode_codon(t, codon):
    up = bytes(b - 32 if 97 <= b <= 122 else b for b in codon)
    try:
        key = up.decode("ascii")
    except UnicodeDecodeError:
        raise Err() from None
    if key not in t.codons:
        raise Err()
    return t.codons[key]


def translate_codon_to_aa(t, codon):
    if len(codon) != 3:
        raise Err()
    return decode_codon(t, codon)


COMPLEMENT = {65: 84, 84: 65, 71: 67, 67: 71}


def reverse_complement(dna):
    out = []
    for b in reversed(dna):
        u = b - 32 if 97 <= b <= 122 else b
        if u not in COMPLEMENT:
            raise Err()
        out.append(COMPLEMENT[u])
    return bytes(out)


def translate_orf(t, dna):
    protein = []
    for k in range(len(dna) // 3):
        aa = decode_codon(t, dna[3 * k:3 * k + 3])
        if aa == "Stop":
            break
        protein.append(t.one[aa])
    return "".join(protein).encode("ascii")


def protein_molecular_weight(t, seq):
    if not seq:
        raise Err()
    total = 0.0
    count = 0
    for b in seq:                       # on bytes: a non-ASCII byte starts no amino acid code, as no non-ASCII char is
        if b == 42:                     # one in Rust (to_ascii_uppercase leaves it, no arm matches)
            continue
        up = chr(b - 32 if 97 <= b <= 122 else b)
        if b >= 128 or up not in t.letters:
            raise Err()
        total += t.mw[t.letters[up]]
        count += 1
    if count == 0:
        raise Err()
    if count > 1:
        total -= float(count - 1) * WATER
    return total


# ── inputs ──

def dna_seqs(r):
    """Sequences: every length 0..40, both cases mixed, a few long ones (up to 10⁵ bases), and invalid ones."""
    out = [b""]
    for n in range(1, 41):
        out.append(bytes(b"ACGTacgt"[r.next_u64() % 8] for _ in range(n)))
        out.append(bytes(b"ACGT"[r.next_u64() % 4] for _ in range(n)))
    for n in (64, 255, 1000, 4096, 100000):
        out.append(bytes(b"ACGTacgt"[r.next_u64() % 8] for _ in range(n)))
    out += [b"ATGC", b"GGCC", b"AATT", b"gcGC", b"ATGCATGCATGC", b"ATGCATGCATGCATGCATGCATGCATGCATGC", b"GGGG" * 25,
            b"aaaa" * 25]
    bad = [b"ATXG", b"N", b"ACGTN", b"ACGU", b"ACGT\xc3\xa9", "AÉTGGG".encode(), "日本語".encode(), b"ACG T", b"\x00",
           b"ACGT\x00", b"\xff", b"AC\xffGT", b"AC\xc3", b"AC\xe6\x97", b"\xed\xa0\x80", b"\xf0\x9f\x98\x80AC",
           b"ACGX", b"ACGXT", b"-", b"acgtn", "ATGÉAA".encode(), b"\xf4\x90\x80\x80", b"\xc0\xaf"]
    for _ in range(40):
        n = 1 + r.next_u64() % 30
        s = bytearray(b"ACGTacgt"[r.next_u64() % 8] for _ in range(n))
        s[r.next_u64() % n] = [88, 78, 85, 32, 0xC3, 0xFF, 42][r.next_u64() % 7]
        bad.append(bytes(s))
    return out + bad


def orf_seqs(r, t):
    """ORFs: random codons with a stop at a random place (or none), trailing partial codons, invalid codons before
    and after the first stop, both cases, non-ASCII, the bench's 324-base ORF and a 10⁵-base one."""
    coding = [c for c in codon_order() if t.codons[c] != "Stop"]
    stops = [c for c in codon_order() if t.codons[c] == "Stop"]
    out = [b"", b"ATG", b"ATGGCTTAA", b"ATGGCTGCT", b"ATGGC", b"XYZ", b"ATGGCTTGGTAA", b"atgGCCtg",
           "ATGÉAA".encode(), "AÉTGGG".encode(), "日本語".encode(), b"ATGTAAXYZ", b"XYZTAA", b"TAA", b"TAAATG",
           b"ATGGCTAAAGGTCTGCGTTCTGAAGATACCCAGTGGATTCACTATTTCAACCCG" * 6, b"AT", b"A"]
    for k in range(120):
        n = r.next_u64() % 40
        codons = [coding[r.next_u64() % len(coding)] for _ in range(n)]
        if k % 3 == 0 and n:
            codons[r.next_u64() % n] = stops[r.next_u64() % 3]
        s = "".join(codons)
        if k % 4 == 1:
            s = "".join(ch.lower() if r.next_u64() % 2 else ch for ch in s)
        s += "ACGT"[: r.next_u64() % 3]
        b = bytearray(s.encode())
        if k % 7 == 2 and b:
            b[r.next_u64() % len(b)] = [88, 0xC3, 78, 32][r.next_u64() % 4]
        out.append(bytes(b))
    out.append("".join(coding[r.next_u64() % len(coding)] for _ in range(33333)).encode() + b"A")
    return out


def protein_seqs(r, t):
    letters = [ch for ch in t.letters if ch != "*"]
    out = [b"", b"G", b"GA", b"GA*", b"GXA", b"*", b"**", b"MA", b"MAW", b"*G*", b"g", b"ga", "Gé".encode(),
           "日".encode(), b"G\x00", b"\xff", b"G A", b"ACDEFGHIKLMNPQRSTVWY", b"acdefghiklmnpqrstvwy*"]
    for k in range(150):
        n = 1 + r.next_u64() % 60
        s = [letters[r.next_u64() % len(letters)] for _ in range(n)]
        if k % 5 == 0:
            s[r.next_u64() % n] = "*"
        if k % 3 == 1:
            s = [c.lower() if r.next_u64() % 2 else c for c in s]
        if k % 11 == 4:
            s[r.next_u64() % n] = "XBJOUZ#é"[r.next_u64() % 8]
        out.append("".join(s).encode())
    out.append("".join(letters[r.next_u64() % len(letters)] for _ in range(100000)).encode())
    return out


def codons_in(t):
    out = []
    for c in codon_order():
        for mask in range(8):
            out.append(bytes(ord(ch.lower()) if mask >> k & 1 else ord(ch) for k, ch in enumerate(c)))
    out += [b"", b"A", b"AT", b"XX", b"ATGC", b"ATGA", b"AUG", b"NNN", b"AT ", b"A\x00G", "é".encode(), "日".encode(),
            b"\xff\xff\xff", b"ATG\x00", "Aé".encode(), b"tga", b"TGa"]
    return out


def F(x):
    return g.fb(0x7FF8000000000000) if x != x else g.f(x)


def _call(f):
    try:
        return f()
    except Err:
        return [g.err("ComputationError")]


def brief_of(b):
    return None if len(b) <= 80 else f"<{len(b)} bytes>"


def unit_docs(names):
    a, b = names[0], names[-1]
    return [J.json_str(v) for v in names] + [f'{{"{a}":null}}', f'" {a}"', J.json_str(a.lower()), J.json_str(a.upper()),
                                            '"Unknown"', f'{{"{a}":1}}', f'{{"{a}":null,"{b}":null}}', "0", "null",
                                            f'["{a}"]', f' {J.json_str(b)} ', '"Alanine\\u0000"']


def emit():
    t = Tables()
    m = g.Module("genetics")
    r = g.XorShift64Star(hash_seed("genetics::mutation_rate"))
    mr = [(10, 1000, 100), (1, 0, 1), (1, 1, 0), (0, 0, 0), (0, 5, 7), (M64, 1, 1), (M64, M64, M64), (1, M64, M64),
          ((1 << 53) + 1, 1, 1), ((1 << 63), 3, 1), (7, (1 << 53) + 1, 3), (1, 1, 1), (3, 7, 11)]
    for _ in range(200):
        mr.append((r.next_u64() % 10 ** (r.next_u64() % 12), 1 + r.next_u64() % 10 ** (1 + r.next_u64() % 9),
                   1 + r.next_u64() % 10 ** (1 + r.next_u64() % 6)))
    for args in mr:
        m.row("genetics::mutation_rate", "B", [g.u(x) for x in args], _call(lambda: [F(mutation_rate(*args))]))
    rr = Ranges(hash_seed("genetics::hardy_weinberg"))
    hw = [rr.draw(("u", 0.0, 1.0)) for _ in range(200)] + [0.6, 0.3, 0.0, -0.0, 1.0, nxt(1.0), -5e-324, 5e-324,
                                                          nxt(1.0, -1), 0.5, 1.5, -0.1] + [g.from_bits(b) for b in SPECIAL]
    for p in hw:
        m.row("genetics::hardy_weinberg", "B", [g.f(p)], _call(lambda: [F(x) for x in hardy_weinberg(p)]))
    rs = Ranges(hash_seed("genetics::selection_coefficient"))
    sc = [(rs.draw(("u", -2.0, 3.0)), rs.draw(("l", 1e-3, 10.0))) for _ in range(200)]
    sc += [(1.0, 1.0), (1.1, 1.0), (0.9, 1.0), (-0.0, 1.0), (1e308, 5e-324), (-1e308, 5e-324), (5e-324, 1e308)]
    base = sc[0]
    for j in range(2):
        for b in SPECIAL:
            a = list(base)
            a[j] = g.from_bits(b)
            sc.append(tuple(a))
    for args in sc:
        m.row("genetics::selection_coefficient", "B", [g.f(x) for x in args],
              _call(lambda: [F(selection_coefficient(*args))]))
    rd = g.XorShift64Star(hash_seed("genetics::dna"))
    for dna in dna_seqs(rd):
        m.row("genetics::gc_content", "B", [g.sb(dna)], _call(lambda: [F(gc_content(dna))]), brief=brief_of(dna))
        m.row("genetics::invalid_dna_char", "A", [g.sb(dna)], [g.i(invalid_dna_char(dna))], brief=brief_of(dna))
        m.row("genetics::reverse_complement", "A", [g.sb(dna)], _call(lambda: [g.sb(reverse_complement(dna))]),
              brief=brief_of(dna))
    for codon in codons_in(t):
        m.row("genetics::translate_codon_to_aa", "A", [g.sb(codon)],
              _call(lambda: [g.e("AminoAcid", translate_codon_to_aa(t, codon))]))
        m.row("genetics::translate_codon", "A", [g.sb(codon)],
              _call(lambda: [g.s(t.one[translate_codon_to_aa(t, codon)])]))
    for v in t.aa:
        m.row("genetics::codon_degeneracy", "A", [g.e("AminoAcid", v)], [g.i(t.degeneracy[v])])
    ro = g.XorShift64Star(hash_seed("genetics::orf"))
    for dna in orf_seqs(ro, t):
        m.row("genetics::translate_orf", "A", [g.sb(dna)], _call(lambda: [g.sb(translate_orf(t, dna))]),
              brief=brief_of(dna))
    rp = g.XorShift64Star(hash_seed("genetics::protein"))
    for seq in protein_seqs(rp, t):
        m.row("genetics::protein_molecular_weight", "B", [g.sb(seq)],
              _call(lambda: [F(protein_molecular_weight(t, seq))]), brief=brief_of(seq))
    for e in ENUMS:
        names = rustsrc.enum_variants("genetics", e)
        for v in names:
            m.row(f"serde_json::to_string<{e}>", "A", [g.e(e, v)], [g.s(J.json_str(v))])
        for doc in unit_docs(names):
            raw = doc.encode("utf-8")
            m.row(f"serde_json::from_slice<{e}>", "A", [g.sb(raw)], [g.Tok(x, x) for x in J.read_unit(e, names, raw)])
    return m
