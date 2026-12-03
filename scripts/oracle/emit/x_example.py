"""docs/examples/basic.expected: rust-old/examples/basic.rs's output (M8 part 1), committed beside its Cyrius port,
docs/examples/basic.cyr, which scripts/gates.sh builds on dist/jivanu.cyr and compares with this file byte for byte.

The program's calls on the golden models (the same functions the corpus is written from: Python's binary64 operators,
MPFR where a primitive is transcendental), each value formatted as Rust's `{:.p}`: the double's exact value rounded half
to even at p decimals, which Python's `f` format does too. basic.rs's lines are asserted present in its text, so a
changed example fails here instead of drifting."""
import model_growth as MG
import m_epidemiology as ME
import m_genetics as MGEN
import m_metabolism as MM
import rustsrc
import spec

BASIC_TEXT = (
    'let mu = jivanu::growth::monod_kinetics(5.0, 0.5, 1.0)?;',
    'println!("Monod growth rate (S=5, mu_max=0.5, K_s=1): {mu:.3} /hr");',
    'let td = jivanu::growth::doubling_time(mu)?;',
    'println!("Doubling time: {td:.2} hr");',
    'let v = jivanu::metabolism::michaelis_menten(2.0, 10.0, 1.0)?;',
    'println!("Michaelis-Menten rate (S=2, Vmax=10, Km=1): {v:.2}");',
    'let gc = jivanu::genetics::gc_content("ATGCATGCATGC")?;',
    'println!("GC content of ATGCATGCATGC: {:.1}%", gc * 100.0);',
    'let r0 = jivanu::epidemiology::r_naught(0.5, 0.2)?;',
    'let h = jivanu::epidemiology::herd_immunity_threshold(r0)?;',
    'println!("R0 = {r0:.1}, herd immunity = {:.1}%", h * 100.0);',
    'let (p2, pq2, q2) = jivanu::genetics::hardy_weinberg(0.6)?;',
    'println!("Hardy-Weinberg (p=0.6): AA={p2:.2}, Aa={pq2:.2}, aa={q2:.2}");',
)


@spec.fact("x_example.basic_rs_holds_the_lines")
def _basic_rs_holds_the_lines():
    """The drift guard: examples/basic.rs holds every line modelled below (a spec fact: True once checked)."""
    text = (spec.RUST / "examples" / "basic.rs").read_text(encoding="utf-8")
    squashed = "".join(text.split())
    for line in BASIC_TEXT:
        if "".join(line.split()) not in squashed:
            raise SystemExit(f"gen: examples/basic.rs no longer holds the modelled line {line!r}")
    return True


def files():
    _basic_rs_holds_the_lines()
    mu = MG.monod_kinetics(5.0, 0.5, 1.0)
    td = MG.doubling_time(mu)
    v = MM.michaelis_menten(2.0, 10.0, 1.0)
    gc = MGEN.gc_content(b"ATGCATGCATGC")
    r0 = ME.r_naught(0.5, 0.2)
    h = ME.herd_immunity_threshold(r0)
    p2, pq2, q2 = MGEN.hardy_weinberg(0.6)
    out = [f"Monod growth rate (S=5, mu_max=0.5, K_s=1): {mu:.3f} /hr",
           f"Doubling time: {td:.2f} hr",
           f"Michaelis-Menten rate (S=2, Vmax=10, Km=1): {v:.2f}",
           f"GC content of ATGCATGCATGC: {gc * 100.0:.1f}%",
           f"R0 = {r0:.1f}, herd immunity = {h * 100.0:.1f}%",
           f"Hardy-Weinberg (p=0.6): AA={p2:.2f}, Aa={pq2:.2f}, aa={q2:.2f}"]
    return {"docs/examples/basic.expected": "\n".join(out) + "\n"}
