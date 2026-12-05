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
    "fermion quintuplet (1,5,0) Majorana": ([((Fr(0), 5, 1), "weyl", 1)], "fermion quintuplet (1,5,0), Majorana", False),
    "vector-like up quark (3,1,2/3)": ([((Fr(2, 3), 1, 3), "weyl", 1), ((Fr(-2, 3), 1, 3), "weyl", 1)], None, False),
    "vector-like charged lepton (1,1,1)": ([((Fr(1), 1, 1), "weyl", 1), ((Fr(-1), 1, 1), "weyl", 1)], None, False),
    "scalar leptoquark (3,2,1/6)": ([((Fr(1, 6), 2, 3), "scalar", 1)], None, False),
    "scalar colour triplet (3,1,-1/3)": ([((Fr(-1, 3), 1, 3), "scalar", 1)], None, False),
}
# SU(2) representations beyond the tables (production_v2_2's _rep_info): spin j = (d - 1)/2 has
# T = j (j + 1) (2 j + 1)/3, C2 = j (j + 1); the tabulated doublet and triplet are reproduced (self-check below)
_REP = P._rep_info


def _rep_su2(group, dim):
    if group == "SU2" and dim > 3:
        j = Fr(dim - 1, 2)
        return j * (j + 1) * (2 * j + 1) / 3, j * (j + 1)
    return _REP(group, dim)


def _rep_su2_formula(dim):
    j = Fr(dim - 1, 2)
    return j * (j + 1) * (2 * j + 1) / 3, j * (j + 1)


assert all(_REP("SU2", d) == _rep_su2_formula(d) for d in (2, 3))
P._rep_info = _rep_su2
# the quintuplet ("minimal dark matter") joins the sim's catalogue of gauge-fixed candidates, same formula (Part AA3):
# SU(2) n = 5, Y = 0, a Majorana fermion, g_X = 10 internal states
S.DM_CANDIDATES.setdefault("fermion quintuplet (1,5,0), Majorana", (5, Fr(0), "fermion", 10, [((Fr(0), 5, 1), "weyl", 1)]))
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
            cands = [n for n in combo if CATALOGUE[n][1]]
            # a candidate is the dark matter or a heavier state that decays into it: the dark matter is one of them
            for dm in (cands or [None]):
                d = 1 if dm else 0
                surplus = 1 + d - k
                tally[surplus] = tally.get(surplus, 0) + 1
                if surplus >= 0:
                    rows.append((surplus, combo, dm))
    out.append("hypotheses with up to %d multiplets from %d (each choice of which candidate is the dark matter counted once):"
               % (MAX_SET, len(names)))
    for key in sorted(tally):
        out.append("  surplus (conditions - unknowns) %+d: %4d" % (key, tally[key]))
    out.append("solved (surplus >= 0):")
    survivors = []
    for surplus, combo, dm in sorted(rows, key=lambda r: (-r[0], r[1], str(r[2]))):
        fixed = [(dm_mass[dm], CATALOGUE[dm][0])] if (dm and surplus == 0) else []
        f = [n for n in combo if surplus == 1 or n != dm][0]
        label = " + ".join(("%s = DM @ %.0f GeV" % (n, dm_mass[n])) if (n == dm and surplus == 0) else n for n in combo)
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
            if surplus == 0 and dm and CATALOGUE[f][1] and s["M"] < dm_mass[dm]:
                fails.append("lighter than the dark matter")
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
    out += susy_report(dm_mass, a_l, lim_p, lim_g)
    return "\n".join(out)


# --- SUSY completing at M_S, with R (resistance) fixing M_S and tan beta -----------------------------------------
# With the option "SUSY at M_S", everything of the MSSM not already light switches on at M_S (sfermions, the second
# Higgs doublet, and any Higgsino, wino or gluino not light): two more unknowns (M_S, tan beta), two more conditions
# (R: lambda(M_S) = (g^2 + g'^2) cos^2(2 beta)/8 = 0, so tan beta = 1 and lambda = 0 at M_S). The light states may only
# be the MSSM's own fermions (another light multiplet would need its superpartner placed too). The gaugino Yukawas act
# on lambda where both their states are light: the bino's (gpu, gpd) with the Higgsinos (the bino, a singlet, sits
# with them), the wino's (gu, gd) with the Higgsinos and the wino; they are fixed at M_S by the matching.
import split_susy_resistance as SR
import split_susy_checks as SC

HIG, WIN, GLU = "Higgsino-like doublet (1,2,1/2) Dirac", "wino-like triplet (1,3,0) Majorana", "gluino-like octet (8,1,0) Majorana"
MSSM_FERMIONS = {HIG: SS.HIGGSINOS, WIN: SC.WINO, GLU: SC.GLUINO}
TIED = "Higgsino + wino at one mass"
STEPS = int(S.num("crit_steps_per_efold"))


def at_ms(light):
    """The fields that switch on at M_S, given the light MSSM fermions."""
    out = list(SS.SFERM) + list(SS.H2)
    for n, f in MSSM_FERMIONS.items():
        if n not in light:
            out += f
    return out


def r_rhs(fields, wino_on, bino_on):
    sm = S.sm_rge(3)
    b1s = [float(v) for v in P.sm_gauge_b()]
    b2s = [[float(v) for v in r] for r in P.sm_two_loop_b()]
    b1, b2 = U.b_with(fields) if fields else (b1s, b2s)
    db1 = [a - b for a, b in zip(b1, b1s)]
    db2 = [[a - b for a, b in zip(r, q)] for r, q in zip(b2, b2s)]
    rt = math.sqrt(float(S.GUT_NORM))
    mask = [1.0 if wino_on else 0.0, 1.0 if bino_on else 0.0] * 2       # gu, gpu, gd, gpd

    def rhs(v, nf):
        out = sm(v[:7], nf)
        a = [g * g for g in v[:3]]
        for i, g in enumerate(v[:3]):
            out[i] += db1[i] * g ** 3 / SR.K16 + g ** 3 * sum(db2[i][j] * a[j] for j in range(3)) / SR.K16 ** 2
        if not bino_on:
            return out + [0.0] * 4
        g1, g2, g3, yt, _, _, lam, gu, gpu, gd, gpd = v
        full = SR.split_one_loop(lam, g3, g2, g1 * rt, yt, gu, gpu, gd, gpd)
        out[3] += SR.delta_yt(yt, gu, gpu, gd, gpd) / SR.K16
        out[6] += SR.delta_lambda(lam, gu, gpu, gd, gpd) / SR.K16
        return out + [m * b / SR.K16 for m, b in zip(mask, full[2:])]
    return rhs


def r_lambda(low, light, m_s):
    """lambda(M_S) at tan beta = 1 for the light MSSM fermions {name: mass}, the gaugino Yukawas shot to the matching."""
    big_mt, state = low
    pts = sorted((m, n) for n, m in light.items() if m < m_s)
    first = pts[0][0] if pts else m_s
    st = S.integrate_ln_mu(state, big_mt, first, S.sm_rge(3), [], STEPS) + [0.0] * 4
    guess = SR.boundary(st, 1.0)
    for _ in range(int(S.num("crit_iterations"))):
        y, mu, on, fields = list(st), first, set(), []
        for m, n in pts + [(m_s, None)]:
            if m > mu:
                y = S.integrate_ln_mu(y, mu, m, r_rhs(fields, HIG in on and WIN in on, HIG in on), [], STEPS)
                mu = m
            if n:
                before = (HIG in on and WIN in on, HIG in on)
                on.add(n); fields = fields + CATALOGUE[n][0]
                after = (HIG in on and WIN in on, HIG in on)
                if after[0] and not before[0]:
                    y[7], y[9] = guess[0], guess[2]
                if after[1] and not before[1]:
                    y[8], y[10] = guess[1], guess[3]
        if HIG not in on:
            return y[6]
        want = SR.boundary(y, 1.0)
        idx = [0, 1, 2, 3] if WIN in on else [1, 3]
        if max(abs(y[7 + i] / want[i] - 1) for i in idx) < SR.TOL / 10:
            return y[6]
        for i in idx:
            guess[i] *= want[i] / y[7 + i]
    return y[6]


def r_scale_general(low, light):
    """M_S where lambda = 0 at tan beta = 1 (bisection in ln mu above every light mass), or NaN."""
    lo, hi = math.log(max(list(light.values()) + [low[0]]) * 1.0001), math.log(1e19)
    if r_lambda(low, light, math.exp(lo)) < 0 or r_lambda(low, light, math.exp(hi)) > 0:
        return math.nan
    while hi - lo > SR.TOL:
        mid = (lo + hi) / 2
        if r_lambda(low, light, math.exp(mid)) > 0:
            lo = mid
        else:
            hi = mid
    return math.exp((lo + hi) / 2)


def unif_ms(light):
    """M_S (with M_GUT, alpha_G) from unification for the light MSSM fermions {name: mass}: every root."""
    fixed = [(m, CATALOGUE[n][0]) for n, m in light.items()]
    return solve(at_ms(light), fixed)


def susy_sets(dm_mass):
    """(label, light names, which is DM (or None), the free light names, tied?) for every SUSY spectrum: a light
    Higgsino or wino is the dark matter or heavier than it."""
    out = []
    for k in range(0, 4):
        for combo in itertools.combinations([HIG, WIN, GLU], k):
            cands = [n for n in combo if CATALOGUE[n][1]]
            for dm in (cands or [None]):
                frees = [n for n in combo if n != dm]
                lab = " + ".join(("%s = DM" % n) if n == dm else n for n in combo) or "nothing light"
                out.append((lab, combo, dm, frees, False))
    for extra in ((), (GLU,)):
        out.append((TIED + "".join(" + " + e for e in extra), (HIG, WIN) + extra, HIG, list(extra), True))
    return out


def susy_case(case, low, dm_mass):
    """Solve one SUSY spectrum: surplus = 1 + d - n_free_light (R adds two conditions and two unknowns)."""
    label, combo, dm, frees, tied = case

    def light_for(m_free):
        lt = {}
        if dm:
            lt[dm] = dm_mass[dm]
            if tied:
                lt[WIN] = dm_mass[dm]
        for n in frees:
            lt[n] = m_free
        return lt
    if not frees:                       # surplus +1 (or +0 with no DM): unification and R each give M_S
        lt = light_for(None)
        roots = unif_ms(lt)
        r = r_scale_general(low, lt)
        return {"label": label, "surplus": 1, "light": lt, "unif": roots, "R": r}
    if len(frees) > 1:
        return {"label": label, "surplus": 1 - len(frees), "family": True}
    f = frees[0]

    def gap(lm):
        lt = light_for(math.exp(lm))
        roots = unif_ms(lt)
        r = r_scale_general(low, lt)
        if not roots or not math.isfinite(r):
            return math.nan
        return math.log(roots[0]["M"]) - math.log(r)
    grid = [math.log(10.0 ** (2 + 0.5 * i)) for i in range(15)]           # 100 GeV to 1e9 GeV
    vals = [gap(g) for g in grid]
    sols = []
    for (a, fa), (b, fb) in zip(zip(grid, vals), zip(grid[1:], vals[1:])):
        if not (math.isfinite(fa) and math.isfinite(fb)) or (fa > 0) == (fb > 0):
            continue
        while b - a > SR.TOL:
            m = (a + b) / 2
            fm = gap(m)
            if not math.isfinite(fm):
                break
            if (fm > 0) == (fa > 0):
                a, fa = m, fm
            else:
                b, fb = m, fm
        lt = light_for(math.exp((a + b) / 2))
        sols.append({"light": lt, "unif": unif_ms(lt), "R": r_scale_general(low, lt)})
    return {"label": label, "surplus": 0, "free": f, "sols": sols}


def susy_report(dm_mass, a_l, lim_p, lim_g):
    anchor = S.smdr_offsets()
    big_mt, _, full = S.anchored_state(None, S._comparison("m_h")[0], anchor)
    low = (big_mt, full)
    cases = susy_sets(dm_mass)
    res = S._parallel_map(lambda i: susy_case(cases[i], low, dm_mass), len(cases))
    out = ["with SUSY completing at M_S and R fixing M_S and tan beta = 1 (two conditions, two unknowns): %d spectra" % len(cases)]
    surv = []
    for r in res:
        if r.get("family"):
            out.append("  [%+d] %s: a family (two free masses), not solved" % (r["surplus"], r["label"]))
            continue
        if "sols" not in r:
            u = r["unif"]
            if not u or not math.isfinite(r["R"]):
                out.append("  [+1] %s: %s" % (r["label"], "unification never closes" if not u else "lambda never reaches zero"))
                continue
            out.append("  [+1] %s: unification puts M_S at %.2e GeV, R at %.2e GeV (ratio %.1e)%s"
                       % (r["label"], u[0]["M"], r["R"], u[0]["M"] / r["R"],
                          ": agree" if abs(math.log(u[0]["M"] / r["R"])) < math.log(2) else ": FAIL"))
            if abs(math.log(u[0]["M"] / r["R"])) < math.log(2):
                surv.append(r["label"])
            continue
        if not r["sols"]:
            out.append("  [ 0] %s: no %s mass between 100 GeV and 1e9 GeV makes unification's M_S equal R's"
                       % (r["label"], r["free"].split(" (")[0]))
            continue
        for sol in r["sols"]:
            u = sol["unif"][0]
            m = sol["light"][r["free"]]
            tau = P.proton_lifetime(U.x, u["M_GUT"], 1 / u["inv_alpha_GUT"], u["M"], a_l)
            fails = []
            if CATALOGUE[r["free"]][2] and m < lim_g:
                fails.append("LHC octet bound")
            dmn = [n for n, mm in sol["light"].items() if CATALOGUE[n][1] and n != r["free"]]
            if CATALOGUE[r["free"]][1] and dmn and m < sol["light"][dmn[0]]:
                fails.append("lighter than the dark matter")
            if tau < lim_p:
                fails.append("p -> e+ pi0")
            out.append("  [ 0] %s: %s at %.3e GeV, M_S = %.2e GeV, M_GUT = %.2e GeV, 1/aG = %.1f, tau(e+ pi0) = %.1e yr: %s"
                       % (r["label"], r["free"].split(" (")[0], m, u["M"], u["M_GUT"], u["inv_alpha_GUT"], tau,
                          "FAIL: " + ", ".join(fails) if fails else "ok"))
            if not fails:
                surv.append("%s (%s at %.2f TeV, M_S = %.1e GeV)" % (r["label"], r["free"].split(" (")[0], m / 1e3, u["M"]))
    out.append("RESULT (SUSY with R): %d spectra pass:" % len(surv))
    out += ["  " + x for x in surv]
    return out


if __name__ == "__main__":
    print(report())
