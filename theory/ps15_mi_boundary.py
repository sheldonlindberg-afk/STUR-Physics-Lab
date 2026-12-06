"""A theory sim: can a boundary principle fix PS+15's intermediate scale M_I?

In PS+15, M_I = 5.66e10 GeV comes out of two-loop unification, but only up to the GUT-scale thresholds (Part T7: 1.7e9
to 1.3e12 GeV; Part T15h's potentials: 2.5e10 to 1.3e12 GeV, 1/6 to 5/6). Unification spends its three conditions
on M_I, M_GUT and alpha_GUT, so it predicts nothing (ROADMAP, Round 6, item 2). A principle that fixes M_I by
itself would be a fourth condition: it would pick the thresholds and make the proton lifetime a prediction.
The candidate the repository points at is the vacuum: the SM's lambda turns negative at mu_0 = 6.2e10 GeV, next to
M_I, and the edge principle (Froggatt-Nielsen 1996: the world sits on a boundary of the allowed region) would put
M_I there. This script asks the question of PS+15's own light content, which is the SM plus the inert doublet of a
16 (Part T15i), not the SM alone. Nothing is fitted.

    B1  the vacuum edge: M_I = mu_0', the scale where the light theory's lambda_1 first turns negative. lambda_1 is
        the SM's three-loop lambda (Part L) plus the doublet's one-loop shift (theory/ps15_inert_theory.py's engine),
        over the doublet's quartics that keep it bounded below and perturbative to M_I, its mass from the relic
        density, and the top mass from its measured value up to +3 sigma (a heavier top lowers mu_0).
    B2  criticality of the quartic above M_I: Part T6's tree matching lambda_SM(M_I) = lambda_H - lambda_HS^2/lambda_S
        gives lambda_H >= lambda_SM, so lambda_H(M_I) = 0 at any M_I needs lambda_1(M_I) <= 0: B1's floor decides it.
        Part T15g's unknown one-loop threshold (|delta lambda| <= 1/16 pi^2) is set against the floor.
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

L2_FINE = (0.01, 0.02, 0.05, 0.1, 0.15, 0.2)                 # lambda_2 > 0; P0 leaves 0.05-0.2 on the coarse grid
L34_FINE = tuple(round(-0.3 + 0.05 * i, 2) for i in range(13))  # -0.3 to 0.3: P0's minimum shift lies inside
MT_SIGMAS = (0, 1, 2, 3)
LAM_GRID = tuple(10 ** (8 + 0.25 * j) for j in range(45))      # 1e8 to 1e19 GeV, for the SM's lambda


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
    x = (math.log10(mu) - 8) / 0.25
    j = min(max(int(x), 0), len(LAM_GRID) - 2)
    f = x - j
    return lam[j] * (1 - f) + lam[j + 1] * f


def first_crossing(lam):
    """mu where the tabulated lambda first turns negative (linear in log mu between grid points), or None."""
    for (a, la), (b, lb) in zip(zip(LAM_GRID, lam), zip(LAM_GRID[1:], lam[1:])):
        if la > 0 >= lb:
            return 10 ** (math.log10(a) + (math.log10(b) - math.log10(a)) * la / (la - lb))
    return None


def edge_scan(crit, mh, mt, m_i, ceiling, l2s, l34s):
    """Over the doublet's allowed quartics: the smallest lambda_1 = lambda_SM + (doublet shift) on [1e8 GeV, M_P]
    (as long as the doublet stays perturbative) and on [1e8 GeV, ceiling]; and every crossing found."""
    big_mt, full, lam = sm_lambda_grid(crit, mh, mt)
    steps = int(S.num("crit_steps_per_efold"))
    m_p = S.planck_units()["E_P_GeV"]
    n, low_all, low_ceil, crossings = 0, None, None, []
    for l2 in l2s:
        for l3 in l34s:
            for l4 in l34s:
                try:
                    m_phi = T.relic_mass(l3, l4)
                except Exception:
                    continue
                if not (l3 + l4) / 2 > -math.sqrt(0.13 * l2) or (l3 / 2) <= -math.sqrt(0.13 * l2):
                    continue                                          # T15i's floor on the portal couplings
                st_m = S.run_sm(full, big_mt, m_phi, 3, steps)
                st = list(st_m[:4]) + [st_m[6], l2, l3, l4, 0.0]
                _, pw = T.integrate(st, math.log(m_phi), math.log(m_p), True)
                _, ps = T.integrate(st, math.log(m_phi), math.log(m_p), False)
                if not all(T.stable(p[4:9]) and max(abs(x) for x in p[4:9]) < 4 * math.pi
                           for t, p in pw if t <= math.log(m_i)):
                    continue                                          # P0: bounded below and perturbative to M_I
                n += 1
                for (t, p), (_, q) in zip(pw, ps):
                    mu = math.exp(t)
                    if mu < LAM_GRID[0]:
                        continue
                    if max(abs(x) for x in p[4:9]) >= 4 * math.pi or not p[5] > 0:
                        break
                    val = lam_interp(lam, mu) + p[4] - q[4]
                    if low_all is None or val < low_all[0]:
                        low_all = (val, mu, (l2, l3, l4), m_phi)
                    if mu <= ceiling and (low_ceil is None or val < low_ceil[0]):
                        low_ceil = (val, mu, (l2, l3, l4), m_phi)
                    if val <= 0:
                        crossings.append((mu, (l2, l3, l4)))
                        break
    return {"M_t": mt, "n": n, "low_all": low_all, "low_ceil": low_ceil, "crossings": crossings,
            "sm_mu0": first_crossing(lam), "lam_at_mi": lam_interp(lam, m_i)}


def run():
    t0 = time.time()
    ref = unified_refs()
    mh = S._comparison("m_h")[0]
    mt0, mt_err = S.inp("M_t"), S.sig("M_t")
    crit = S.sm_criticality(S.planck_units()["E_P_GeV"])
    checks = []
    m_i, ceiling = ref["M_I"], ref["T7"][1]
    thr = 1 / (16 * math.pi ** 2)

    # B1 / B2: the floor of lambda_1 at each top mass
    scans = [edge_scan(crit, mh, mt0 + k * mt_err, m_i, ceiling, L2_FINE, L34_FINE) for k in MT_SIGMAS]
    central = scans[0]
    checks.append(("B1: the SM alone (no doublet) crosses zero on this grid at the unified sim's mu_0 (to 10 %)",
                   central["sm_mu0"] is not None and abs(central["sm_mu0"] / ref["mu0"] - 1) < 0.1,
                   f"{central['sm_mu0']:.3e}"))
    checks.append(("B1: the SM's mu_0 falls as M_t rises (the scan reaches the heavy-top edge)",
                   all(a["sm_mu0"] > b["sm_mu0"] for a, b in zip(scans, scans[1:])), ""))
    # the engine on the theory sim's own coarse grid reproduces its P1 minimum shift at M_I
    big_mt, _, full = S.anchored_state(None, mh, crit["smdr"])
    steps = int(S.num("crit_steps_per_efold"))
    shifts = []
    for l2 in T.LAM2:
        for l3 in T.GRID:
            for l4 in T.GRID:
                try:
                    m_phi = T.relic_mass(l3, l4)
                except Exception:
                    continue
                if not (l3 + l4) / 2 > -math.sqrt(0.13 * l2) or (l3 / 2) <= -math.sqrt(0.13 * l2):
                    continue
                d, ok, _ = T.shift_at_mi(S.run_sm(full, big_mt, m_phi, 3, steps), m_phi, m_i, l2, l3, l4)
                if ok:
                    shifts.append(d)
    with open(os.path.join(ROOT, "results", "theory", "ps15_inert_theory.txt"), encoding="utf-8") as fh:
        p1 = float(re.search(r"shifts lambda_1\(M_I\) by \+([0-9.]+) to", fh.read()).group(1))
    checks.append(("B1: the coarse grid reproduces the inert theory sim's smallest shift at M_I (to 1e-4)",
                   abs(min(shifts) - p1) < 1e-4, f"{min(shifts):.5f} vs {p1:.5f}"))
    fine_mi = central["lam_at_mi"] + min(shifts)
    checks.append(("B1: every scan found allowed points", all(s["n"] > 0 for s in scans), ""))

    # B3: the left-right edge at PS+15's solution
    sol = S.solve_chain(S.so10_chains()["PS+15"], S._float_inputs(), 2)
    inv = [float(v) for v in sol["inv_alpha_MI"]]
    checks.append(("B3: PS+15's two-loop solution reproduces the unified sim's M_I (to 1e-3, its printed digits)",
                   abs(sol["M_I"] / m_i - 1) < 1e-3, f"{sol['M_I']:.4e}"))
    return {"ref": ref, "scans": scans, "thr": thr, "mt": (mt0, mt_err), "inv_mi": inv, "coarse_min_shift": min(shifts),
            "fine_mi": fine_mi, "checks": checks, "elapsed": time.time() - t0}


def report(res):
    ref, thr = res["ref"], res["thr"]
    L = ["=" * 78, "THEORY SIM: CAN A BOUNDARY PRINCIPLE FIX PS+15's M_I?", "=" * 78]
    L.append(f"  M_I = {ref['M_I']:.3e} GeV (unified sim, two loops); the GUT thresholds move it over {ref['T7'][0]:.1e}-"
             f"{ref['T7'][1]:.1e} GeV (Part T7),")
    L.append(f"  {ref['T15h'][0]:.1e}, {ref['T15h'][1]:.1e}, {ref['T15h'][2]:.1e} GeV at 1/6, 1/2, 5/6 of the potentials (Part T15h).")
    L.append(f"  Unification spends its three conditions on M_I, M_GUT, alpha_GUT: a principle fixing M_I would be a fourth.")
    L.append(f"  The SM alone: lambda turns negative at mu_0 = {ref['mu0']:.1e} GeV, next to M_I (the scale cluster).")
    L.append("")
    L.append("B1. The vacuum edge of PS+15's own light content (SM + the inert doublet, relic mass, P0's quartics)")
    L.append(f"  grid: lambda_2 in {L2_FINE}, lambda_3, lambda_4 from -0.3 to 0.3 in steps of 0.05; lambda_SM at three loops,")
    L.append("  the doublet's shift at one loop, followed to M_P while the doublet stays perturbative.")
    L.append("    M_t (GeV)      points  SM mu_0 (GeV)  smallest lambda_1 (where, GeV)     on mu <= "
             f"{ref['T7'][1]:.1e} GeV   crossings")
    for s, k in zip(res["scans"], MT_SIGMAS):
        la, lc = s["low_all"], s["low_ceil"]
        L.append(f"    {s['M_t']:.2f} (+{k} sig)  {s['n']:4d}    {s['sm_mu0']:.1e}        {la[0]:+.4f} ({la[1]:.1e})"
                 f"                 {lc[0]:+.4f} ({lc[1]:.1e})       {len(s['crossings'])}")
    n_cross = sum(len(s["crossings"]) for s in res["scans"])
    lows = [s["low_all"][0] for s in res["scans"]]
    ceils = [s["low_ceil"][0] for s in res["scans"]]
    L.append(f"  Crossings: {n_cross}. With the doublet, lambda_1 stays above {min(lows):+.4f} at every scale up to M_P and every")
    L.append(f"  top mass to +{MT_SIGMAS[-1]} sigma: PS+15's light theory has no vacuum edge, so B1 has no scale to give M_I.")
    L.append(f"  mu_0 = {ref['mu0']:.1e} GeV belongs to the SM alone: the doublet that PS+15 needs for its dark matter removes it.")
    L.append(f"  At M_I itself lambda_1 >= {res['fine_mi']:+.4f} (the inert theory sim's smallest shift, {res['coarse_min_shift']:+.5f}, plus lambda_SM).")
    L.append("")
    L.append("B2. Criticality of the quartic above M_I (lambda_H(M_I) = 0, at any M_I the thresholds allow)")
    L.append(f"  Tree matching (Part T6) gives lambda_H >= lambda_SM; the floor of lambda_1 over mu <= {ref['T7'][1]:.1e} GeV is "
             f"{min(ceils):+.4f}, against")
    L.append(f"  Part T15g's unknown one-loop threshold 1/16 pi^2 = {thr:.4f}: excluded at every M_I, by a factor {min(ceils) / thr:.2f}"
             " (thin: a two-loop")
    L.append("  doublet shift or a larger threshold could close it). Above the thresholds' range the floor drops to "
             f"{min(lows):+.4f} (below {thr:.4f}),")
    L.append("  but M_I cannot reach it there without leaving Part T7's band.")
    L.append("")
    L.append("B3. The left-right edge (g_L = g_R at M_I, D-parity's boundary)")
    i4, i2l, i2r = res["inv_mi"]
    L.append(f"  PS+15 at M_I: 1/alpha_4 = {i4:.2f}, 1/alpha_2L = {i2l:.2f}, 1/alpha_2R = {i2r:.2f}: g_L = g_R misses by "
             f"{abs(i2l - i2r):.2f} in 1/alpha;")
    L.append("  imposing it is the PS+D chain, which Part T5 excludes by proton decay.")
    L.append("")
    L.append("Verdict")
    L.append("  None of the three boundaries fixes M_I in PS+15. The vacuum edge that made M_I = mu_0 look like a principle")
    L.append("  is the SM's alone: with the inert doublet, which the same model needs for its dark matter, it disappears.")
    L.append("  The scale cluster loses that member; M_I stays where unification and the unknown GUT thresholds put it.")
    L.append("")
    ok = sum(1 for _, c, _ in res["checks"] if c)
    L.append(f"SELF-CHECKS: {ok}/{len(res['checks'])} checks pass")
    for name, c, detail in res["checks"]:
        L.append(f"  [{'PASS' if c else 'FAIL'}] {name}" + (f" ({detail})" if detail else ""))
    L.append(f"Elapsed: {res['elapsed']:.1f} s")
    return "\n".join(L)


def main():
    res = run()
    print(report(res))
    return 0 if all(c for _, c, _ in res["checks"]) else 1


if __name__ == "__main__":
    sys.exit(main())
