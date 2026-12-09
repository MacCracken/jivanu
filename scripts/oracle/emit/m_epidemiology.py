"""tests/golden/epidemiology.tsv and src/epidemiology_data.cyr: epidemiology.rs (M5 part 1), read from rust-old's text.

Rows (model written here: Rust's expressions in its grouping on Python's binary64 operators; the RK4 twins on
model_rk4.py, hisab 1.4.0's rk4 / rk4_trajectory transcribed; `.max(0.0)` with Rust's NaN rule):
- the closed forms `r_naught`, `herd_immunity_threshold`, `case_fatality_rate` (u64 deaths and cases),
  `effective_r`, `critical_vaccination_coverage` — 200 seeded points each, every special value, the edges and, for
  `r_naught` and `herd_immunity_threshold`, bhava's inputs (m_growth.BHAVA; class B);
- `sir_step`, `seir_step`, `sirs_step` (Euler, Rust's default build) and their `[hisab]` rows (RK4, one step), over
  seeded points and the edges — overflow to inf, NaN derivatives clamped to 0 by `max`, a zero compartment — (B);
- `sir_trajectory` and `seir_trajectory` with their `[hisab]` rows: out `v:steps+1` then each state's fields. Euler
  re-validates each step (an inf compartment refuses the run, as Rust's `sir_step(...)?`); RK4 integrates unclamped to
  t_end = dt·steps (h = t_end / steps, not always dt) and clamps each output. Steps 0 … 300, the capacity limit and
  u64::MAX, and the convergence families: one problem at steps 16 … 256 over the same span, which validate.py checks
  against a high-precision solution for the observed order (Euler 1, RK4 4; ADR 006);
- the JSON (ADR 007) of SirState, SeirState, SeirParams, SirsState and SirsParams, written and read.
The data file holds the five structs' field names (datafile.py)."""
import math

import datafile as D
import golden as g
import model_json as J
import model_rk4 as R
import rustsrc
from m_growth import SPECIAL, Ranges, bhava_inputs, hash_seed, nxt, struct_docs

INF = math.inf
M64 = (1 << 64) - 1
STRUCTS = [("SirState", "_JVN_SIR_STATE_FIELDS"), ("SeirState", "_JVN_SEIR_STATE_FIELDS"),
           ("SeirParams", "_JVN_SEIR_PARAMS_FIELDS"), ("SirsState", "_JVN_SIRS_STATE_FIELDS"),
           ("SirsParams", "_JVN_SIRS_PARAMS_FIELDS")]
CAP_LIMIT = ((1 << 63) - 1) // 64            # trajectory_capacity: steps + 1 <= isize::MAX as usize / 64


class Err(Exception):
    pass


def _finite(x):
    if x != x or x in (INF, -INF):
        raise Err()


def _pos(*xs):
    for x in xs:
        _finite(x)
        if not x > 0.0:
            raise Err()


def _nonneg(*xs):
    for x in xs:
        _finite(x)
        if not x >= 0.0:
            raise Err()


def rmax(a, b):
    """f64::max: a NaN operand gives the other."""
    if b != b:
        return a
    if a != a:
        return b
    return a if a > b else b


def F(x):
    return g.fb(0x7FF8000000000000) if x != x else g.f(x)


# ── the closed forms ──

def r_naught(beta, gamma):
    _pos(beta, gamma)
    return beta / gamma


def herd_immunity_threshold(r0):
    _pos(r0)
    return 1.0 - 1.0 / r0


def case_fatality_rate(deaths, cases):
    if cases == 0 or deaths > cases:
        raise Err()
    return float(deaths) / float(cases)


def effective_r(r0, coverage):
    _pos(r0)
    if not (0.0 <= coverage <= 1.0):
        raise Err()
    return r0 * (1.0 - coverage)


def critical_vaccination_coverage(r0):
    _pos(r0)
    return rmax(1.0 - 1.0 / r0, 0.0)


# ── the steps ──

def sir_check(s, i, r, beta, gamma, dt):
    _nonneg(s, i, r)
    _pos(beta, gamma, dt)


def sir_step(s, i, r, beta, gamma, dt, rk4=False):
    sir_check(s, i, r, beta, gamma, dt)
    if rk4:
        return [rmax(x, 0.0) for x in R.rk4(1, (beta, gamma), 0.0, [s, i, r], dt, 1)]
    ds = -beta * s * i
    di = beta * s * i - gamma * i
    dr = gamma * i
    return [rmax(s + ds * dt, 0.0), rmax(i + di * dt, 0.0), rmax(r + dr * dt, 0.0)]


def seir_check(st, p):
    _nonneg(*st)
    _pos(*p)


def seir_step(st, p, rk4=False):
    seir_check(st, p)
    s, e, i, r = st
    beta, sigma, gamma, dt = p
    if rk4:
        return [rmax(x, 0.0) for x in R.rk4(2, (beta, sigma, gamma), 0.0, list(st), dt, 1)]
    ds = -beta * s * i
    de = beta * s * i - sigma * e
    di = sigma * e - gamma * i
    dr = gamma * i
    return [rmax(s + ds * dt, 0.0), rmax(e + de * dt, 0.0), rmax(i + di * dt, 0.0), rmax(r + dr * dt, 0.0)]


def sirs_step(st, p, rk4=False):
    _nonneg(*st)
    beta, gamma, delta, nu, dt = p
    _pos(beta, gamma)
    _nonneg(delta, nu)
    _pos(dt)
    s, i, r = st
    if rk4:
        return [rmax(x, 0.0) for x in R.rk4(3, (beta, gamma, delta, nu), 0.0, list(st), dt, 1)]
    ds = -beta * s * i + delta * r - nu * s
    di = beta * s * i - gamma * i
    dr = gamma * i - delta * r + nu * s
    return [rmax(s + ds * dt, 0.0), rmax(i + di * dt, 0.0), rmax(r + dr * dt, 0.0)]


# ── the trajectories ──

def capacity(steps):
    n = steps + 1
    if n > M64 or n > CAP_LIMIT:
        raise Err()


def sir_trajectory(s0, i0, r0, beta, gamma, dt, steps, rk4=False):
    sir_check(s0, i0, r0, beta, gamma, dt)
    capacity(steps)
    if steps == 0:
        return [[s0, i0, r0]]
    if rk4:
        pts = R.rk4(1, (beta, gamma), 0.0, [s0, i0, r0], dt * float(steps), steps, trajectory=True)
        return [[rmax(x, 0.0) for x in y] for _, y in pts]
    out = [[s0, i0, r0]]
    st = [s0, i0, r0]
    for _ in range(steps):
        st = sir_step(*st, beta, gamma, dt)
        out.append(st)
    return out


def seir_trajectory(st0, p, steps, rk4=False):
    seir_check(st0, p)
    capacity(steps)
    if steps == 0:
        return [list(st0)]
    if rk4:
        beta, sigma, gamma, dt = p
        pts = R.rk4(2, (beta, sigma, gamma), 0.0, list(st0), dt * float(steps), steps, trajectory=True)
        return [[rmax(x, 0.0) for x in y] for _, y in pts]
    out = [list(st0)]
    st = list(st0)
    for _ in range(steps):
        st = seir_step(st, p)
        out.append(st)
    return out


# ── emission ──

def _call(f):
    try:
        return f()
    except Err:
        return [g.err("ComputationError")]


def traj_out(traj):
    return [g.v(len(traj))] + [F(x) for st in traj for x in st]


CLOSED = {
    "r_naught": (r_naught, [("l", 1e-3, 10.0), ("l", 1e-3, 10.0)]),
    "herd_immunity_threshold": (herd_immunity_threshold, [("l", 0.05, 50.0)]),
    "effective_r": (effective_r, [("l", 0.05, 50.0), ("u", 0.0, 1.0)]),
    "critical_vaccination_coverage": (critical_vaccination_coverage, [("l", 0.05, 50.0)]),
}
CLOSED_EDGES = {
    "r_naught": [(0.5, 0.2), (1.0, 1.0), (5e-324, 1e308), (1e308, 5e-324), (0.1, 0.3)],
    "herd_immunity_threshold": [(2.5,), (3.0,), (1.0,), (0.5,), (5e-324,), (1e308,), (nxt(1.0),), (nxt(1.0, -1),)],
    "effective_r": [(3.0, 0.6), (3.0, 1.0), (3.0, 0.0), (3.0, -0.0), (3.0, 1.5), (3.0, -0.1), (3.0, nxt(1.0)),
                    (3.0, -5e-324), (1e308, 0.5), (2.0, 0.1)],
    "critical_vaccination_coverage": [(3.0,), (0.5,), (1.0,), (nxt(1.0),), (nxt(1.0, -1),), (5e-324,), (1e308,)],
}
SIR_RANGES = [("u", 0.0, 1.0), ("z", 1e-6, 1.0), ("z", 1e-6, 1.0), ("l", 1e-3, 5.0), ("l", 1e-3, 5.0), ("l", 1e-3, 1.0)]
SIR_EDGES = [(0.99, 0.01, 0.0, 0.5, 0.1, 0.01), (0.99, 0.01, 0.0, 0.1, 0.5, 0.1), (1.0, 0.0, 0.0, 0.5, 0.1, 0.1),
             (0.0, 1.0, 0.0, 0.5, 0.1, 0.1), (-0.0, 0.5, 0.5, 0.5, 0.1, 0.1), (0.99, 0.01, 0.0, 1e308, 0.1, 10.0),
             (1e308, 1e308, 0.0, 1e308, 1e308, 1.0), (0.5, 0.5, 0.0, 1e300, 1e300, 1e300), (0.99, 0.01, 0.0, 50.0, 0.1, 5.0),
             (5e-324, 5e-324, 5e-324, 5e-324, 5e-324, 5e-324), (0.9, 0.1, 0.0, 3.0, 2.0, 2.0)]


def struct_rows(m, name, fields, values_list):
    for vals in values_list:
        m.row(f"serde_json::to_string<{name}>", "A", [g.f(v) for v in vals], [g.s(J.json_struct(fields, vals))])
    for doc in struct_docs(fields, values_list[0]) + struct_docs(fields, values_list[-1])[:2]:
        raw = doc.encode("utf-8")
        want = J.read_struct(fields, raw)
        port = J.read_struct(fields, raw, port=True)
        extra = None if port == want else "ADR 007 reader limit: the port reads " + " ".join(port)
        m.row(f"serde_json::from_slice<{name}>", "A", [g.sb(raw)], [g.Tok(t, t) for t in want], extra)


CONVERGENCE = {"sir": ((0.99, 0.01, 0.0), (0.5, 0.2), 8.0), "seir": ((0.97, 0.02, 0.01, 0.0), (0.5, 0.25, 0.2), 8.0)}
CONV_STEPS = [8, 16, 32, 64, 128]


def emit():
    m = g.Module("epidemiology")
    for fn, (model, ranges) in CLOSED.items():
        r = Ranges(hash_seed("epidemiology::" + fn))
        base = [r.draw(s) for s in ranges]
        pts = ([tuple(r.draw(s) for s in ranges) for _ in range(200)] + CLOSED_EDGES[fn]
               + bhava_inputs("epidemiology::" + fn, CLOSED_EDGES[fn]))
        for j in range(len(ranges)):
            for b in SPECIAL:
                a = list(base)
                a[j] = g.from_bits(b)
                pts.append(tuple(a))
        for args in pts:
            m.row(f"epidemiology::{fn}", "B", [g.f(x) for x in args], _call(lambda: [F(model(*args))]))
    rc = g.XorShift64Star(hash_seed("epidemiology::case_fatality_rate"))
    cfr = [(10, 1000), (0, 0), (11, 10), (10, 10), (0, 5), (M64, M64), (M64 - 1, M64), (1, M64), ((1 << 53) + 1, M64),
           (0, M64), (M64, 1), (7, 3)]
    for _ in range(200):
        cases = 1 + rc.next_u64() % 10 ** (1 + rc.next_u64() % 15)
        cfr.append((rc.next_u64() % (cases + 1), cases))
    for d, c in cfr:
        m.row("epidemiology::case_fatality_rate", "B", [g.u(d), g.u(c)], _call(lambda: [F(case_fatality_rate(d, c))]))

    r = Ranges(hash_seed("epidemiology::steps"))
    sir_pts = [tuple(r.draw(s) for s in SIR_RANGES) for _ in range(150)] + SIR_EDGES
    base = sir_pts[0]
    for j in range(6):
        for b in SPECIAL:
            a = list(base)
            a[j] = g.from_bits(b)
            sir_pts.append(tuple(a))
    seir_pts = [((r.draw(("u", 0.0, 1.0)), r.draw(("z", 1e-6, 0.5)), r.draw(("z", 1e-6, 0.5)), r.draw(("z", 1e-6, 1.0))),
                 tuple(r.draw(("l", 1e-3, 5.0)) for _ in range(3)) + (r.draw(("l", 1e-3, 1.0)),)) for _ in range(150)]
    seir_pts += [((0.98, 0.01, 0.01, 0.0), (0.5, 0.2, 0.1, 0.01)), ((0.97, 0.02, 0.01, 0.0), (0.5, 0.2, 0.1, 0.1)),
                 ((1.0, 0.0, 0.0, 0.0), (0.5, 0.2, 0.1, 0.1)), ((0.5, 0.5, 1e308, 0.0), (1e308, 1e308, 1e308, 1.0)),
                 ((0.9, 0.1, 0.0, 0.0), (0.5, 0.2, 0.1, -0.0)), ((0.9, 0.1, 0.0, -0.0), (0.5, 0.2, 0.1, 0.5))]
    for j in range(8):
        for b in SPECIAL[::2]:
            st, p = list(seir_pts[0][0]), list(seir_pts[0][1])
            (st if j < 4 else p)[j % 4] = g.from_bits(b)
            seir_pts.append((tuple(st), tuple(p)))
    sirs_pts = [((r.draw(("u", 0.0, 1.0)), r.draw(("z", 1e-6, 1.0)), r.draw(("z", 1e-6, 1.0))),
                 (r.draw(("l", 1e-3, 5.0)), r.draw(("l", 1e-3, 5.0)), r.draw(("z", 1e-3, 1.0)), r.draw(("z", 1e-3, 1.0)),
                  r.draw(("l", 1e-3, 1.0)))) for _ in range(150)]
    sirs_pts += [((0.1, 0.0, 0.9), (0.5, 0.1, 0.05, 0.0, 1.0)), ((0.9, 0.0, 0.1), (0.5, 0.1, 0.0, 0.1, 0.1)),
                 ((0.8, 0.1, 0.1), (0.5, 0.1, 0.05, 0.02, 0.01)), ((0.99, 0.01, 0.0), (0.5, 0.1, 0.0, 0.0, 0.01)),
                 ((0.5, 0.5, 0.5), (0.5, 0.1, -0.0, -0.0, 0.1)), ((0.5, 0.5, 0.5), (0.5, 0.1, -0.1, 0.0, 0.1)),
                 ((1e308, 1e308, 1e308), (1e308, 1e308, 1e308, 1e308, 1.0))]
    for j in range(8):
        for b in SPECIAL[::2]:
            st, p = list(sirs_pts[0][0]), list(sirs_pts[0][1])
            (st if j < 3 else p)[j if j < 3 else j - 3] = g.from_bits(b)
            sirs_pts.append((tuple(st), tuple(p)))
    for rk4, suffix in ((False, ""), (True, "[hisab]")):
        for args in sir_pts:
            m.row(f"epidemiology::sir_step{suffix}", "B", [g.f(x) for x in args],
                  _call(lambda: [F(x) for x in sir_step(*args, rk4=rk4)]))
        for st, p in seir_pts:
            m.row(f"epidemiology::seir_step{suffix}", "B", [g.f(x) for x in st + p],
                  _call(lambda: [F(x) for x in seir_step(st, p, rk4)]))
        for st, p in sirs_pts:
            m.row(f"epidemiology::sirs_step{suffix}", "B", [g.f(x) for x in st + p],
                  _call(lambda: [F(x) for x in sirs_step(st, p, rk4)]))

    rt = g.XorShift64Star(hash_seed("epidemiology::trajectories"))
    sir_tr = [((0.99, 0.01, 0.0, 0.5, 0.1, 0.1), 10), ((0.99, 0.01, 0.0, 0.5, 0.1, 0.1), 100),
              ((0.99, 0.01, 0.0, 0.3, 0.1, 0.1), 0), ((0.99, 0.01, 0.0, 0.3, 0.1, 0.1), M64),
              ((0.99, 0.01, 0.0, 0.3, 0.1, 0.1), CAP_LIMIT), ((0.99, 0.01, 0.0, 0.3, 0.1, 0.1), CAP_LIMIT + 1),
              ((0.99, 0.01, 0.0, 1e308, 0.1, 10.0), 3), ((0.99, 0.01, 0.0, 0.5, 0.1, 0.30000000000000004), 7),
              ((0.999999, 0.000001, 0.0, 0.25, 0.1, 0.05), 300), ((-0.0, 0.0, 0.0, 0.5, 0.1, 0.1), 2),
              ((0.99, 0.01, 0.0, 0.5, 0.1, -0.1), 5), ((0.99, 0.01, 0.0, 50.0, 0.1, 5.0), 4)]
    for _ in range(60):
        sir_tr.append((tuple(Ranges(rt.next_u64()).draw(s) for s in SIR_RANGES), rt.next_u64() % 120))
    seir_tr = [(((0.97, 0.02, 0.01, 0.0), (0.5, 0.2, 0.1, 0.1)), 10), (((0.97, 0.02, 0.01, 0.0), (0.5, 0.2, 0.1, 0.1)), 5),
               (((0.9, 0.05, 0.05, 0.0), (0.5, 0.2, 0.1, 0.1)), 0), (((0.97, 0.02, 0.01, 0.0), (0.5, 0.2, 0.1, 0.1)), 100),
               (((0.97, 0.02, 0.01, 0.0), (0.5, 0.2, 0.1, 0.1)), M64),
               (((0.5, 0.5, 0.5, 0.0), (1e308, 0.2, 0.1, 10.0)), 3), (((0.9, 0.05, 0.05, 0.0), (0.5, 0.2, 0.1, 0.0)), 2)]
    for _ in range(60):
        rr = Ranges(rt.next_u64())
        seir_tr.append((((rr.draw(("u", 0.0, 1.0)), rr.draw(("z", 1e-6, 0.5)), rr.draw(("z", 1e-6, 0.5)), 0.0),
                         tuple(rr.draw(("l", 1e-3, 5.0)) for _ in range(3)) + (rr.draw(("l", 1e-3, 1.0)),)),
                        rt.next_u64() % 100))
    for name, (y0, p, span) in CONVERGENCE.items():
        for steps in CONV_STEPS:
            dt = span / steps
            if name == "sir":
                sir_tr.append(((*y0, *p, dt), steps))
            else:
                seir_tr.append(((y0, (*p, dt)), steps))
    for rk4, suffix in ((False, ""), (True, "[hisab]")):
        for args, steps in sir_tr:
            conv = "convergence: SIR" if steps in CONV_STEPS and args[:5] == (*CONVERGENCE["sir"][0],
                                                                                *CONVERGENCE["sir"][1]) else None
            m.row(f"epidemiology::sir_trajectory{suffix}", "B", [g.f(x) for x in args] + [g.u(steps)],
                  _call(lambda: traj_out(sir_trajectory(*args, steps, rk4))), conv,
                  brief=f"{', '.join(g.rust_debug_f64(x) for x in args)}, {steps}")
        for (st, p), steps in seir_tr:
            conv = "convergence: SEIR" if steps in CONV_STEPS and st == CONVERGENCE["seir"][0] and \
                p[:3] == CONVERGENCE["seir"][1] else None
            m.row(f"epidemiology::seir_trajectory{suffix}", "B", [g.f(x) for x in st + p] + [g.u(steps)],
                  _call(lambda: traj_out(seir_trajectory(st, p, steps, rk4))), conv,
                  brief=f"{', '.join(g.rust_debug_f64(x) for x in st + p)}, {steps}")

    fields = {name: [(f, "f64") for f, _ in rustsrc.struct_fields("epidemiology", name)] for name, _ in STRUCTS}
    samples = {"SirState": [(0.9, 0.05, 0.05), (0.99, 0.01, 0.0), (-0.0, 1e-300, 1e308), (0.1, 0.2, 0.30000000000000004)],
               "SeirState": [(0.9, 0.03, 0.05, 0.02), (1.0, 0.0, 0.0, 0.0), (5e-324, -0.0, 1e21, 1e-7)],
               "SeirParams": [(0.5, 0.2, 0.1, 0.01), (1e16, 1e15, 0.001, 1e-5)],
               "SirsState": [(0.8, 0.1, 0.1), (0.0, 1.0, 0.0), (123456789.0, 1e-5, 2.5e-308)],
               "SirsParams": [(0.5, 0.1, 0.05, 0.02, 0.01), (1.0, 2.0, 0.0, 0.0, 1e300)]}
    for name, _ in STRUCTS:
        struct_rows(m, name, fields[name], samples[name])
    data = D.header("epidemiology", "epidemiology.rs's structs' field names", "m_epidemiology.py", enums=False)
    for name, var in STRUCTS:
        data += D.fields_section("epidemiology", name, var, [f for f, _ in fields[name]])
    return m, {"src/epidemiology_data.cyr": "\n".join(data)}
