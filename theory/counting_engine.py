"""The counting engine: every small set of light states, counted and, where the count allows, solved.

A hypothesis is the SM plus a set of light multiplets (each with its own unknown mass) below SU(5)-like unification
(X,Y vectors at M_GUT with their MS-bar constants T = (5, 3, 2), unknown M_GUT and alpha_GUT). The conditions that
kill unknowns here:
  - gauge unification: three equations;
  - dark matter: a candidate whose gauge interactions alone fix its mass by freeze-out at the measured Omega_c h^2
    (the sim's Part AA3); at most one candidate per hypothesis, and it is all of the dark matter.
So conditions - unknowns = 1 + d - n (n multiplets, d = 0 or 1). surplus < 0: a family, no prediction (counted, not
solved); surplus = 0: every unknown is fixed (solved, then tested against the inequalities); surplus = 1: one more
condition than unknowns, a test the hypothesis can fail outright (unification must land on the freeze-out mass).
Inequalities, never used to fix anything: p -> e+ pi0 (dimension six, M_GUT), M < M_GUT < M_P, every mass above
M_Z, a long-lived colour octet above the LHC bound. Two-loop gauge running (Yukawa two-loop terms not included).
    python3 theory/counting_engine.py
"""
import itertools
import math
import sys

sys.path.insert(0, '.'); sys.path.insert(0, 'theory'); sys.path.insert(0, 'sims')
import su5_24f as U
import split_susy as SS

S = SS.SIM
P = U.P
Fr = P.Fr
HALF = Fr(1, 2)
# name: (fields added to the running, DM candidate name in the sim's catalogue or None, colour octet?)
CATALOGUE = {
    "Higgsino-like doublet (1,2,1/2) Dirac": ([((HALF, 2, 1), "weyl", 1), ((-HALF, 2, 1), "weyl", 1)],
                                             "fermion doublet (10's (1,2,+-1/2), Dirac)", False),
    "wino-like triplet (1,3,0) Majorana": ([((Fr(0), 3, 1), "weyl", 1)], "fermion triplet (45's (1,3,0), Majorana)", False),
    "inert scalar doublet (1,2,1/2)": ([((HALF, 2, 1), "scalar", 1)], "scalar doublet (16's (1,2,-1/2), inert)", False),
    "gluino-like octet (8,1,0) Majorana": ([((Fr(0), 1, 8), "weyl", 1)], None, True),
    "real scalar triplet (1,3,0)": ([((Fr(0), 3, 1), "scalar", HALF)], None, False),
    "real scalar octet (8,1,0)": ([((Fr(0), 1, 8), "scalar", HALF)], None, False),
    "vector-like quark doublet (3,2,1/6)": ([((Fr(1, 6), 2, 3), "weyl", 1), ((Fr(-1, 6), 2, 3), "weyl", 1)], None, False),
    "vector-like down quark (3,1,-1/3)": ([((Fr(-1, 3), 1, 3), "weyl", 1), ((Fr(1, 3), 1, 3), "weyl", 1)], None, False),
}
MAX_SET = 3
SCAN = 60


_B = {}


def _b(fields):
    key = repr(fields)
    if key not in _B:
        _B[key] = U.b_with(fields)
    return _B[key]


def run(pts):
    """1/alpha_i at ln mu = t with the multiplets switched on at their masses (two loops)."""
    b_sm = [float(v) for v in P.sm_gauge_b()]
    s2 = [[float(v) for v in r] for r in P.sm_two_loop_b()]
    pts = sorted(pts, key=lambda p: p[0])
    segs, extra = [], []
    for m, f in pts:
        extra = extra + f
        segs.append((math.log(m), _b(extra)))

    def at(tg):
        v = U.inv_at(0, 2); t0 = math.log(U.x["M_Z"]); b1, b2 = b_sm, s2
        for tm, bb in segs + [(tg, None)]:
            tm = min(tm, tg)
            if tm > t0:
                v = P._run_inv(v, b1, b2, t0, tm, 2); t0 = tm
            if bb:
                b1, b2 = bb
        return v
    return at


def _bisect(f, a, b, n=60):
    fa = f(a)
    for _ in range(n):
        m = (a + b) / 2
        fm = f(m)
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    return (a + b) / 2


def solve(free, fixed):
    """free: the one multiplet whose mass unification sets; fixed: [(mass, fields)]. Every root M (with its M_GUT,
    alpha_G) on a scan in ln M from M_Z to M_P: at each M, M_GUT is where 1/alpha_1 and 1/alpha_2 meet (bracketed), and
    a root is a sign change of the remaining condition. Empty if unification never closes."""
    sh = U.vec_shift(True)
    lo_t, hi_t = math.log(U.x["M_Z"]) + 1e-6, math.log(1.22e19)

    def gut(lm):
        """March up from M_Z one unification step at a time; at the first crossing of 1/alpha_1 = 1/alpha_2 (+ shift),
        refine within the step by bisection."""
        pts = sorted(fixed + [(math.exp(lm), free)], key=lambda p: p[0])
        b = [([float(v) for v in P.sm_gauge_b()], [[float(v) for v in r] for r in P.sm_two_loop_b()])]
        cuts, extra = [], []
        for m, f in pts:
            extra = extra + f
            cuts.append(math.log(m)); b.append(_b(extra))
        h = float(P.num("unif_step"))
        t, v = lo_t, U.inv_at(0, 2)
        f1 = lambda w: w[0] - w[1] + sh[0]
        prev = f1(v)
        while t < hi_t:
            k = sum(1 for c in cuts if c <= t)
            nxt = min([c for c in cuts if c > t] + [t + h, hi_t])
            w = P._run_inv(v, b[k][0], b[k][1], t, nxt, 2)
            if (f1(w) > 0) != (prev > 0):
                a_, b_ = t, nxt
                for _ in range(40):
                    m = (a_ + b_) / 2
                    wm = P._run_inv(v, b[k][0], b[k][1], t, m, 2)
                    if (f1(wm) > 0) == (prev > 0):
                        a_ = m
                    else:
                        b_ = m
                wm = P._run_inv(v, b[k][0], b[k][1], t, (a_ + b_) / 2, 2)
                return (a_ + b_) / 2, wm[2] - wm[1] + sh[1]
            t, v, prev = nxt, w, f1(w)
        return None, None
    grid = [math.log(U.x["M_Z"]) + i * (hi_t - math.log(U.x["M_Z"])) / SCAN for i in range(SCAN + 1)]
    vals = [gut(lm)[1] for lm in grid]
    roots = []
    for (a, fa), (b, fb) in zip(zip(grid, vals), zip(grid[1:], vals[1:])):
        if fa is None or fb is None or (fa > 0) == (fb > 0):
            continue
        lm = _bisect(lambda u: gut(u)[1], a, b, 50)
        t, _ = gut(lm)
        if t is None:
            continue
        v = run(fixed + [(math.exp(lm), free)])(t)
        roots.append({"M": math.exp(lm), "M_GUT": math.exp(t), "inv_alpha_GUT": v[1] + U.VEC_T[1] / (12 * math.pi)})
    return roots


def report():
    steps = int(P.num("rg_steps_per_efold"))
    runner = P.FlavourRunner(U.x, steps)
    a_l = P.proton_long_distance(runner, U.x)
    lim_p = P._comparison("tau_p_e_pi0")[0]
    lim_g = S._comparison("m_gluino_lhc_GeV")[0]
    m_p = P.planck_units()["E_P_GeV"]
    omega = S._comparison("Omega_c_h2")[0]
    dm_mass = {n: S.dm_relic_mass(c[1], omega)["M_GeV"] for n, c in CATALOGUE.items() if c[1]}
    names = list(CATALOGUE)
    out = ["The counting engine: SM + light multiplets, SU(5) vectors at M_GUT; conditions: unification (3), dark matter by",
           "freeze-out (1, at most one candidate); unknowns: each mass, M_GUT, alpha_GUT. Freeze-out masses:"]
    for n, m in dm_mass.items():
        out.append("  %-40s %7.0f GeV" % (n, m))
    tally = {}
    rows = []
    for k in range(1, MAX_SET + 1):
        for combo in itertools.combinations(names, k):
            dms = [n for n in combo if CATALOGUE[n][1]]
            if len(dms) > 1:
                tally["two DM candidates (not counted)"] = tally.get("two DM candidates (not counted)", 0) + 1
                continue
            d = len(dms)
            surplus = 1 + d - k
            tally[surplus] = tally.get(surplus, 0) + 1
            if surplus >= 0:
                rows.append((surplus, combo, dms))
    out.append("hypotheses with up to %d multiplets from %d: surplus (conditions - unknowns) tally:" % (MAX_SET, len(names)))
    for key in sorted(tally, key=str):
        out.append("  %-34s %3d" % (key if isinstance(key, str) else "surplus %+d" % key, tally[key]))
    out.append("solved (surplus >= 0):")
    survivors = []
    for surplus, combo, dms in sorted(rows, key=lambda r: (-r[0], r[1])):
        fixed = [(dm_mass[n], CATALOGUE[n][0]) for n in dms] if surplus == 0 else []
        f = [n for n in combo if surplus == 1 or n not in dms][0]
        label = " + ".join(("%s @ %.0f GeV" % (n, dm_mass[n])) if (n in dms and surplus == 0) else n for n in combo)
        roots = solve(CATALOGUE[f][0], fixed)
        if not roots:
            out.append("  [%+d] %s: unification never closes" % (surplus, label)); continue
        for s in roots:
            tau = P.proton_lifetime(U.x, s["M_GUT"], 1 / s["inv_alpha_GUT"], None, a_l)
            fails = []
            if not (U.x["M_Z"] < s["M"] < s["M_GUT"] < m_p):
                fails.append("mass order")
            if CATALOGUE[f][2] and s["M"] < lim_g:
                fails.append("LHC octet bound")
            if tau < lim_p:
                fails.append("p -> e+ pi0")
            if surplus == 1 and abs(math.log(s["M"] / dm_mass[f])) > math.log(1.1):
                fails.append("freeze-out wants %.0f GeV" % dm_mass[f])
            out.append("  [%+d] %s: %s at %.3e GeV, M_GUT = %.2e, 1/aG = %.1f, tau_p = %.1e yr: %s"
                       % (surplus, label, f.split(" (")[0], s["M"], s["M_GUT"], s["inv_alpha_GUT"], tau,
                          "FAIL: " + ", ".join(fails) if fails else "ok"))
            if not fails:
                survivors.append("%s (%s at %.2e GeV)" % (label, f.split(" (")[0], s["M"]))
    ref = U.solve_family(2, dm_mass["wino-like triplet (1,3,0) Majorana"], True)
    eng = solve(CATALOGUE["gluino-like octet (8,1,0) Majorana"][0],
                [(dm_mass["wino-like triplet (1,3,0) Majorana"], CATALOGUE["wino-like triplet (1,3,0) Majorana"][0])])[0]
    dev = max(abs(eng["M"] / ref["M_8"] - 1), abs(eng["M_GUT"] / ref["M_GUT"] - 1))
    out.append("check: the engine's wino + octet root against theory/su5_24f.py's Newton solve: largest relative difference "
               "%.0e: %s" % (dev, "PASS" if dev < 1e-4 else "FAIL"))
    out.append("RESULT: %d of the solved hypotheses pass every condition and inequality:" % len(survivors))
    out += ["  " + s for s in survivors]
    return "\n".join(out)


if __name__ == "__main__":
    print(report())
