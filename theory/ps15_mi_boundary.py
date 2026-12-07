"""A theory sim: can a boundary principle fix PS+15's intermediate scale M_I?

In PS+15, M_I = 5.66e10 GeV comes out of two-loop unification, but only up to the GUT-scale thresholds (Part T7: 1.7e9
to 1.3e12 GeV; Part T15h's potentials: 2.5e10 to 1.3e12 GeV, 1/6 to 5/6). Unification spends its three conditions
on M_I, M_GUT and alpha_GUT, so it predicts nothing (ROADMAP, Round 6, item 2). A principle that fixes M_I by
itself would be a fourth condition: it would pick the thresholds and make the proton lifetime a prediction.
The candidate the repository points at is the vacuum: the SM's lambda turns negative at mu_0 = 6.2e10 GeV, next to
M_I, and the edge principle (Froggatt-Nielsen 1996: the world sits on a boundary of the allowed region) would put
M_I there. This script asks the question of PS+15's own light content, which is the SM plus the inert doublet of a
16 (Part T15i), not the SM alone. Nothing is fitted.

    B1  the vacuum edge: M_I = mu_c, the scale where the light theory's lambda_1 first turns negative. lambda_1 is
        the SM's three-loop lambda (Part L) plus the doublet's one-loop shift (theory/ps15_inert_theory.py's engine:
        the difference of its flows with and without the doublet), over the doublet's quartics, its mass from the
        relic density, and the top mass from its measured value up to +3 sigma (a heavier top lowers mu_0).
        Boundedness is tested on this lambda_1 (the inert theory sim tests it on its flow's own one-loop lambda_1;
        the difference is reported, with that sim's numbers reproduced).
    B2  criticality of the quartic above M_I: Part T6's tree matching lambda_SM(M_I) = lambda_H - lambda_HS^2/lambda_S
        gives lambda_H >= lambda_SM, so lambda_H(M_I) = 0 with a bounded potential below M_I is B1's edge.
    B3  the left-right edge g_L = g_R at M_I (D-parity's boundary): read from PS+15's two-loop solution.
"""
import math
import os
import re
import sys
import time

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import so10_flavour as S  # noqa: E402
import ps15_inert_theory as T  # noqa: E402

L2_FINE = (0.01, 0.02, 0.05, 0.1, 0.15, 0.2)                 # lambda_2 > 0, small values included
L34_FINE = tuple(round(-0.3 + 0.05 * i, 2) for i in range(13))  # -0.3 to 0.3 in steps of 0.05
MT_SIGMAS = (0, 1, 2, 3)
LAM_GRID = tuple(10 ** (2.5 + 0.25 * j) for j in range(67))    # 316 GeV to 1e19 GeV, for the SM's lambda


def unified_refs():
    with open(os.path.join(ROOT, "results", "unified", "so10_ps15.txt"), encoding="utf-8") as fh:
        flat = re.sub(r"\s+", " ", fh.read())
    t7 = re.search(r"Thresholds \(Part T7.*?M_I ([0-9.e+]+)-([0-9.e+]+) GeV", flat)
    t15h = re.search(r"M_I: ([0-9.e+]+), ([0-9.e+]+), ([0-9.e+]+) GeV \(threshold-free", flat)
    mu0 = re.search(r"lambda_SM turns negative at mu_0 = ([0-9.e+]+) GeV", flat)
    return {"M_I": T.m_i_unified(), "T7": (float(t7.group(1)), float(t7.group(2))),
            "T15h": tuple(float(t15h.group(k)) for k in (1, 2, 3)), "mu0": float(mu0.group(1))}


def sm_lambda_grid(crit, mh, mt):
    big_mt, _, full = S.anchored_state({"M_t": mt}, mh, crit["smdr"])
    steps = int(S.num("crit_steps_per_efold"))
    lam = [S.run_sm(full[:6] + [full[6]], big_mt, mu, 3, steps)[6] for mu in LAM_GRID]
    return big_mt, full, lam


def lam_interp(lam, mu):
    x = (math.log10(mu) - 2.5) / 0.25
    j = min(max(int(x), 0), len(LAM_GRID) - 2)
    f = x - j
    return lam[j] * (1 - f) + lam[j + 1] * f


def first_crossing(lam):
    """mu where the tabulated lambda first turns negative (linear in log mu between grid points), or None."""
    for (a, la), (b, lb) in zip(zip(LAM_GRID, lam), zip(LAM_GRID[1:], lam[1:])):
        if la > 0 >= lb:
            return 10 ** (math.log10(a) + (math.log10(b) - math.log10(a)) * la / (la - lb))
    return None


class OneLoop:
    """theory/ps15_inert_theory.py's one-loop engine: state (g1, g2, g3, y_t, l1..l5); without the doublet, l1 only."""

    def __init__(self, inert):
        self.inert = inert

    def integrate(self, state, t0, t1):
        if self.inert:
            return T.integrate(state, t0, t1, True)
        return T.integrate(list(state) + [0.0] * 4, t0, t1, False)


def doublet_points(l2s, l34s):
    """The doublet's starting quartics at its relic mass, with T15i's floor on the portal couplings."""
    for l2 in l2s:
        for l3 in l34s:
            for l4 in l34s:
                try:
                    m_phi = T.relic_mass(l3, l4)
                except Exception:
                    continue
                if not (l3 + l4) / 2 > -math.sqrt(0.13 * l2) or (l3 / 2) <= -math.sqrt(0.13 * l2):
                    continue
                yield (l2, l3, l4), m_phi


def edge_scan(crit, mh, mt, m_i, ceiling, l2s, l34s, flows=None):
    """For each doublet point, lambda_1 = lambda_SM (three loops) + the doublet's shift (the difference of the two
    flows, SM + doublet and SM alone, from the doublet's mass) and the doublet's own quartics along the way, up to
    M_P. Each point is followed until its potential first fails: 'edge' if lambda_1 reaches zero first (a vacuum edge
    at mu_c), 'portal' if the doublet's own boundedness or perturbativity fails first. P0 = safe up to M_I.
    'old' repeats theory/ps15_inert_theory.py's test, which checks boundedness on the flow's own lambda_1."""
    idm, sm = flows or (OneLoop(True), OneLoop(False))
    big_mt, full, lam = sm_lambda_grid(crit, mh, mt)
    steps = int(S.num("crit_steps_per_efold"))
    m_p = S.planck_units()["E_P_GeV"]
    pts = []
    for (l2, l3, l4), m_phi in doublet_points(l2s, l34s):
        st_m = S.run_sm(full, big_mt, m_phi, 3, steps)
        t0, t1 = math.log(m_phi), math.log(m_p)
        _, pw = idm.integrate(list(st_m[:4]) + [st_m[6], l2, l3, l4, 0.0], t0, t1)
        _, ps = sm.integrate(list(st_m[:4]) + [st_m[6]], t0, t1)
        old = all(T.stable(p[4:9]) and max(abs(x) for x in p[4:9]) < 4 * math.pi for t, p in pw if t <= math.log(m_i))
        fail, kind, low, at_mi = None, None, None, None
        for (t, p), (_, q) in zip(pw, ps):
            mu = math.exp(t)
            l1 = lam_interp(lam, mu) + p[4] - q[4]
            quart = [l1] + list(p[5:9])
            if at_mi is None and mu >= m_i:
                at_mi = l1
            if not (T.stable(quart) and max(abs(x) for x in quart) < 4 * math.pi):
                fail, kind = mu, ("edge" if l1 <= 0 and T.stable([1.0] + quart[1:]) else "portal")
                break
            if mu <= ceiling and (low is None or l1 < low[0]):
                low = (l1, mu)
        pts.append({"q": (l2, l3, l4), "M": m_phi, "old": old, "fail": fail, "kind": kind, "low": low,
                    "at_mi": at_mi, "safe_mi": fail is None or fail > m_i})
    p0 = [p for p in pts if p["safe_mi"]]
    edges = [p for p in pts if p["kind"] == "edge"]
    return {"M_t": mt, "points": pts, "n": len(pts), "n_old": sum(p["old"] for p in pts), "n_p0": len(p0),
            "min_at_mi": min((p["at_mi"], p["q"]) for p in p0) if p0 else None,
            "edges": sorted((p["fail"], p["q"]) for p in edges),
            "edges_band": sorted((p["fail"], p["q"]) for p in edges if ceiling >= p["fail"]),
            "sm_mu0": first_crossing(lam), "lam_at_mi": lam_interp(lam, m_i)}


def inert_refs():
    with open(os.path.join(ROOT, "results", "theory", "ps15_inert_theory.txt"), encoding="utf-8") as fh:
        flat = re.sub(r"\s+", " ", fh.read())
    old = re.search(r"The old test .*? keeps \d+ points, with smallest shift \+([0-9.]+) and m_h <= ([0-9.]+) GeV", flat)
    return {"p1_shift": float(old.group(1)),
            "slope": float(re.search(r"d lambda_SM\(M_I\)/d m_h = ([0-9.]+) per GeV", flat).group(1)),
            "sigma": float(re.search(r"measured [0-9.]+, error ([0-9]+\.[0-9]+)", flat).group(1)),
            "p1_bound": float(old.group(2))}


def run(flows=None, sigmas=MT_SIGMAS):
    t0 = time.time()
    ref = unified_refs()
    mh = S._comparison("m_h")[0]
    mt0, mt_err = S.inp("M_t"), S.sig("M_t")
    crit = S.sm_criticality(S.planck_units()["E_P_GeV"])
    checks = []
    m_i, ceiling = ref["M_I"], ref["T7"][1]
    inert = inert_refs()

    scans = [edge_scan(crit, mh, mt0 + k * mt_err, m_i, ceiling, L2_FINE, L34_FINE, flows) for k in sigmas]
    central = scans[0]
    checks.append(("B1: the SM alone (no doublet) crosses zero on this grid at the unified sim's mu_0 (to 10 %)",
                   central["sm_mu0"] is not None and abs(central["sm_mu0"] / ref["mu0"] - 1) < 0.1,
                   f"{central['sm_mu0']:.3e}"))
    checks.append(("B1: the SM's mu_0 falls as M_t rises",
                   all(a["sm_mu0"] > b["sm_mu0"] for a, b in zip(scans, scans[1:])), ""))
    # the theory sim's own test, on its own coarse grid, reproduces its smallest shift at M_I
    big_mt, _, full = S.anchored_state(None, mh, crit["smdr"])
    steps = int(S.num("crit_steps_per_efold"))
    shifts = []
    for (l2, l3, l4), m_phi in doublet_points(T.LAM2, T.GRID):
        st_m = S.run_sm(full, big_mt, m_phi, 3, steps)
        # the old test (boundedness on the flow's own lambda_1); lambda_SM's path is not needed for it
        d, _, ok, _, _ = T.shift_at_mi(st_m, m_phi, m_i, l2, l3, l4, lambda t: 0.0)
        if ok:
            shifts.append((d, m_phi, st_m))
    d_min, m_min, st_min = min(shifts, key=lambda x: x[0])
    checks.append(("old test: the inert theory sim's boundedness test on its coarse grid reproduces its smallest shift (to 1e-4)",
                   abs(d_min - inert["p1_shift"]) < 1e-4, f"{d_min:.5f} vs {inert['p1_shift']:.5f}"))
    sm1 = OneLoop(False).integrate([st_min[0], st_min[1], st_min[2], st_min[3], st_min[6]], math.log(m_min),
                                   math.log(m_i))[0][4]
    gap = central["lam_at_mi"] - sm1
    checks.append(("old test: it needs its flow's one-loop lambda_1(M_I) > 0, so its smallest shift is just above "
                   "-lambda_1loop(M_I) (within 0.002)", 0 < d_min + sm1 < 0.002, f"{-sm1:.5f}"))
    checks.append(("every scan found points safe to M_I", all(s["n_p0"] > 0 for s in scans), ""))
    gauge_only = [p for p in central["points"] if p["q"][1] == 0 and p["q"][2] == 0]
    checks.append(("a doublet with no portal couplings at its mass raises lambda_1 (gauge loops), but by less than "
                   "the old test's minimum", all(p["at_mi"] is not None and central["lam_at_mi"] < p["at_mi"]
                                                 < central["lam_at_mi"] + inert["p1_shift"] for p in gauge_only), ""))

    sol = S.solve_chain(S.so10_chains()["PS+15"], S._float_inputs(), 2)
    inv = [float(v) for v in sol["inv_alpha_MI"]]
    checks.append(("B3: PS+15's two-loop solution reproduces the unified sim's M_I (to 1e-3, its printed digits)",
                   abs(sol["M_I"] / m_i - 1) < 1e-3, f"{sol['M_I']:.4e}"))
    return {"ref": ref, "inert": inert, "scans": scans, "sigmas": sigmas, "mt": (mt0, mt_err), "mh": mh,
            "thr": 1 / (16 * math.pi ** 2), "inv_mi": inv, "gap": gap, "sm1": sm1, "checks": checks, "elapsed": time.time() - t0}


def criticality(res, scan):
    """P1 with the accurate lambda_1: the Higgs mass at which lambda_1(M_I) = 0 at the smallest allowed shift."""
    inert = res["inert"]
    low = scan["min_at_mi"][0]
    bound = res["mh"] - low / inert["slope"]
    return bound, (res["mh"] - bound) / inert["sigma"]


def body(res, title):
    ref, inert = res["ref"], res["inert"]
    L = ["=" * 78, title, "=" * 78]
    L.append(f"  M_I = {ref['M_I']:.3e} GeV (unified sim, two loops); the GUT thresholds move it over {ref['T7'][0]:.1e}-"
             f"{ref['T7'][1]:.1e} GeV (Part T7),")
    L.append(f"  {ref['T15h'][0]:.1e}, {ref['T15h'][1]:.1e}, {ref['T15h'][2]:.1e} GeV at 1/6, 1/2, 5/6 of the potentials (Part T15h).")
    L.append("  Unification spends its three conditions on M_I, M_GUT, alpha_GUT: a principle fixing M_I would be a fourth.")
    L.append(f"  The SM alone: lambda turns negative at mu_0 = {ref['mu0']:.1e} GeV, next to M_I (the scale cluster).")
    L.append("")
    L.append("The doublet's points: lambda_2 in " + str(L2_FINE) + ", lambda_3, lambda_4 from -0.3 to 0.3 in steps of 0.05,")
    L.append("  mass from the relic density; lambda_1 = lambda_SM (three loops) + the doublet's shift, followed until the")
    L.append("  potential first fails: 'edge' if lambda_1 reaches zero first, 'portal' if the doublet's own terms do.")
    L.append("    M_t (GeV)     points  safe to M_I (old test)  smallest lambda_1(M_I)   edges below M_P (first, last)        "
             f"edges <= {ref['T7'][1]:.1e}")
    for s, k in zip(res["scans"], res["sigmas"]):
        e = s["edges"]
        rng_ = f"{e[0][0]:.1e}, {e[-1][0]:.1e}" if e else "none"
        L.append(f"    {s['M_t']:.2f} (+{k} sig) {s['n']:4d}   {s['n_p0']:4d} ({s['n_old']:4d})            "
                 f"{s['min_at_mi'][0]:+.5f}               {len(e):4d} ({rng_})              {len(s['edges_band'])}")
    c = res["scans"][0]
    e0 = c["edges"][0] if c["edges"] else None
    L.append("")
    L.append("  The old test (theory/ps15_inert_theory.py's P0) checks boundedness on its flow's own lambda_1, whose SM part")
    L.append(f"  runs at one loop from the doublet's mass and reaches M_I at {res['sm1']:+.5f}, {res['gap']:.4f} below the three-loop")
    L.append(f"  lambda_SM: it keeps only doublets that lift lambda_1 by more than {-res['sm1']:.5f}, and its smallest shift")
    L.append(f"  (+{inert['p1_shift']:.5f}) is that cut. With the accurate lambda_1, doublets with small portal couplings stay")
    L.append("  bounded below and lift it far less.")
    L.append("")
    L.append("B1. The vacuum edge: M_I = mu_c, where lambda_1 first turns negative.")
    if e0:
        L.append(f"  At the measured top mass {len(c['edges'])} of {c['n']} points have an edge below M_P, the earliest at "
                 f"{e0[0]:.1e} GeV ({e0[1]}); {len(c['edges_band'])} lie inside")
        L.append(f"  Part T7's band. B1 does not fix M_I: it trades it for the doublet's quartics (one condition, three unknowns),")
        L.append(f"  and bounds it from below, M_I >= {e0[0]:.1e} GeV, against unification's threshold-free {ref['M_I']:.2e}.")
    else:
        L.append("  No point has an edge below M_P: B1 has no scale to give.")
    L.append("")
    L.append("B2. Criticality of the quartic above M_I, lambda_H(M_I) = 0 (Part T6: lambda_H = lambda_SM + lambda_HS^2/lambda_S).")
    L.append("  Below M_I the potential must be bounded (lambda_1 > 0), so lambda_H(M_I) = 0 needs lambda_1(M_I) = 0 and")
    L.append("  lambda_HS = 0 at tree level: B2 is B1's edge, M_I = mu_c. At unification's own M_I, P1 (the inert theory sim)")
    bound, pull = criticality(res, c)
    L.append(f"  with the accurate lambda_1: smallest lambda_1(M_I) {c['min_at_mi'][0]:+.5f} at {c['min_at_mi'][1]}, so criticality"
             f" predicts m_h <= {bound:.2f} GeV,")
    L.append(f"  {pull:.2f} sigma below the measured {res['mh']:.2f} (the old test: m_h <= {inert['p1_bound']:.2f}, 3.0 sigma).")
    L.append("")
    L.append("B3. The left-right edge (g_L = g_R at M_I, D-parity's boundary)")
    i4, i2l, i2r = res["inv_mi"]
    L.append(f"  PS+15 at M_I: 1/alpha_4 = {i4:.2f}, 1/alpha_2L = {i2l:.2f}, 1/alpha_2R = {i2r:.2f}: g_L = g_R misses by "
             f"{abs(i2l - i2r):.2f} in 1/alpha;")
    L.append("  imposing it is the PS+D chain, which Part T5 excludes by proton decay.")
    return L


def report(res):
    L = body(res, "THEORY SIM: CAN A BOUNDARY PRINCIPLE FIX PS+15's M_I?")
    c = res["scans"][0]
    L.append("")
    L.append("Verdict")
    L.append("  No boundary fixes M_I by itself. The vacuum edge exists for doublets with small portal couplings, so B1 and")
    L.append("  B2 (the same condition at tree level) trade M_I for the doublet's quartics and bound it from below; B3 is")
    L.append("  excluded. Criticality at unification's own M_I survives: the old test's 3-sigma exclusion came from checking")
    L.append("  boundedness on a one-loop lambda_1.")
    L.append("")
    ok = sum(1 for _, x, _ in res["checks"] if x)
    L.append(f"SELF-CHECKS: {ok}/{len(res['checks'])} checks pass")
    for name, x, detail in res["checks"]:
        L.append(f"  [{'PASS' if x else 'FAIL'}] {name}" + (f" ({detail})" if detail else ""))
    L.append(f"Elapsed: {res['elapsed']:.1f} s")
    return "\n".join(L)


def main():
    res = run()
    print(report(res))
    return 0 if all(c for _, c, _ in res["checks"]) else 1


if __name__ == "__main__":
    sys.exit(main())
