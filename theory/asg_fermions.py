"""Gravity fixes the top if there are a few more fermions: then what is the Higgs mass? A registered joint test.

Written before the numbers this script reports were computed (the commit that adds this file has no output). Independent
work, not peer reviewed. DISCLOSED: this test exists because of a post-run diagnostic of theory/asg_content.py, whose
numbers were seen before this was written. Adding Dirac fermions to the Standard Model (scalars and vectors fixed),
continued from the SM fixed point and run through asg_prediction.predict (central inputs, 3 loops, transition at M_P):
  N_D = 24 (SM + 3 nu_R):  G f_y = +0.00029, quarks massless (as in asg_content.py)
  N_D = 24.5: M_t 122 / 108 (1L / full), m_h below 40      N_D = 25: M_t 156.3 / 150.7, m_h 94.2 / 80.5
  N_D = 25.25: 1L 165.8, 115.6; full 161.7, 106.6          N_D = 25.5: 1L 172.86, 130.94; full 169.77, 124.37
  N_D = 25.75: 1L 178.4, 142.5; full 176.0, 137.5          N_D = 26: M_t 182.9 / 180.9, m_h 151.6 / 147.6
So one number, the fermion count seen by gravity, moves the top through its measured value, and the Higgs comes with
it: the Higgs at the measured top is a prediction (by eye about 130 GeV in both schemes; this was seen). What was not
seen, and is fixed here before computing: the theory error and the verdict.

H-F1 (the joint test). In each scheme (1L-II, full-II), (M_t, m_h) at N_D = 25.25, 25.5, 25.75 are fitted by a
quadratic in N_D; N_D* is where M_t = 172.57 and m_h* is the quadratic m_h there. Repeated for the variations
alpha_s +/- 1 sigma, transition at the reduced Planck mass M_P/sqrt(8 pi), and 2-loop running. The prediction is the
mean of the two schemes; its theory error is the quadrature sum of: half the scheme difference, the larger alpha_s
shift, the transition shift, the loop shift, and the slope dm_h/dM_t times the measured top error. Rule: the pull
(125.20 - m_h*) / sqrt(theory^2 + 0.11^2). |pull| < 3: SURVIVES; otherwise EXCLUDED. Stated: the extra fermions'
effect on the running below M_P is left out (exact if they are heavy, near M_P; if light, a separate calculation).
H-F2 (counting). N_D is a multiple of 1/2 (one Weyl fermion each). The SM with 3 nu_R has 48 Weyl. Reported: N_D*'s
Weyl count 2 N_D*, the Weyl fermions beyond SM + 3 nu_R, and whether an integer count is within the theory error of
N_D* (the spread of N_D* over the variations, added in quadrature).
H-F3 (the repo's own content, not computed before this). SM + 3 nu_R + PS+15's inert doublet (N_S 8, N_D 24, N_V 12):
fixed point by continuation in both schemes, G f_y, and if negative (M_t, m_h) with the 3-sigma rule on the measured
errors and the H-F1 theory error. Not seen before this commit.
Not included, and stated: type Ia, truncations beyond Einstein-Hilbert, which fields the extra fermions are.
    python3 theory/asg_fermions.py > results/theory/asg_fermions.txt
"""
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import production_v2_2 as P  # noqa: E402
import asg_gravity as AG  # noqa: E402
import asg_prediction as AP  # noqa: E402
import asg_content as AC  # noqa: E402

ND_GRID = (25.25, 25.5, 25.75)
SM_WEYL_NU = 48


def quad(xs, ys):
    """Coefficients of the quadratic through three points (Lagrange)."""
    (x0, x1, x2), (y0, y1, y2) = xs, ys

    def f(x):
        return (y0 * (x - x1) * (x - x2) / ((x0 - x1) * (x0 - x2)) + y1 * (x - x0) * (x - x2) / ((x1 - x0) * (x1 - x2))
                + y2 * (x - x0) * (x - x1) / ((x2 - x0) * (x2 - x1)))
    return f


def solve(f, target, lo, hi):
    a, b = lo, hi
    for _ in range(80):
        m = 0.5 * (a + b)
        if (f(a) - target) * (f(m) - target) <= 0:
            b = m
        else:
            a = m
    return 0.5 * (a + b)


def main():
    t0 = time.time()
    lines, checks = [], []
    w = lines.append
    planck = P.planck_units()
    crit = P.sm_criticality(planck["E_P_GeV"])
    m_p = crit["planck"]["M_P"]
    mt_meas, s_mt = P.inp("M_t"), P.sig("M_t")
    mh_meas, s_mh, _ = P._comparison("m_h")
    a_s, s_as = P.inp("alpha_s_MZ"), P.sig("alpha_s_MZ")
    variants = {"central": (None, m_p, 3), "alpha_s +1s": ({"alpha_s_MZ": a_s + s_as}, m_p, 3),
                "alpha_s -1s": ({"alpha_s_MZ": a_s - s_as}, m_p, 3),
                "reduced M_P": (None, m_p / math.sqrt(8 * math.pi), 3), "2-loop": (None, m_p, 2)}
    fps = {(mode, nd): AC.continuation(AC.counts(4, nd, 12), mode)[0] for mode in ("1L", "full") for nd in ND_GRID}
    jobs = [(mode, nd, v) for mode in ("1L", "full") for v in variants for nd in ND_GRID]
    f3 = {mode: AC.continuation(AC.counts(8, 24, 12), mode)[0] for mode in ("1L", "full")}
    f3jobs = [(mode, v) for mode in ("1L", "full") for v in variants
              if f3[mode] and f3[mode][0] * AG.f_y(f3[mode][1]) < 0]
    allj = [("F1",) + j for j in jobs] + [("F3",) + j for j in f3jobs]

    def one(i):
        j = allj[i]
        if j[0] == "F1":
            _, mode, nd, v = j
            over, mu, loops = variants[v]
            return AP.predict(fps[(mode, nd)], over, crit, mu, loops)
        _, mode, v = j
        over, mu, loops = variants[v]
        return AP.predict(f3[mode], over, crit, mu, loops)
    res = dict(zip(allj, P._parallel_map(one, len(allj))))

    w("=" * 78)
    w("GRAVITY FIXES THE TOP WITH A FEW MORE FERMIONS: THEN WHAT IS THE HIGGS MASS? (type II, Einstein-Hilbert)")
    w("=" * 78)
    w(f"Measured M_t = {mt_meas:.2f} +/- {s_mt:.2f}, m_h = {mh_meas:.2f} +/- {s_mh:.2f} GeV; alpha_s = {a_s:.4f} +/- {s_as:.4f}.")
    w("")
    w("H-F1  (M_t, m_h) along the fermion count N_D (N_S = 4, N_V = 12)")
    w("  scheme  variant        " + "   ".join(f"N_D={nd:<5g} M_t    m_h " for nd in ND_GRID) + "  N_D*     m_h*")
    sol = {}
    ok_all = True
    for mode in ("1L", "full"):
        for v in variants:
            rs = [res[("F1", mode, nd, v)] for nd in ND_GRID]
            good = all(("M_t" in r and "m_h" in r and not r.get("fail")) for r in rs)
            cells = "   ".join(f"G*={fps[(mode, nd)][0]:.3f} {r.get('M_t', float('nan')):6.2f} {r.get('m_h', float('nan')):6.2f}"
                               for nd, r in zip(ND_GRID, rs))
            if not good:
                ok_all = False
                w(f"  {mode:5s}   {v:13s}  {cells}  (a point failed: {[r.get('fail') or r.get('higgs_below') for r in rs]})")
                continue
            fmt, fmh = quad(ND_GRID, [r["M_t"] for r in rs]), quad(ND_GRID, [r["m_h"] for r in rs])
            lo, hi = 24.75, 26.25
            if (fmt(lo) - mt_meas) * (fmt(hi) - mt_meas) > 0:
                ok_all = False
                w(f"  {mode:5s}   {v:13s}  {cells}  (M_t = {mt_meas} not reached on [{lo}, {hi}])")
                continue
            nd_s = solve(fmt, mt_meas, lo, hi)
            h = 1e-4
            slope = (fmh(nd_s + h) - fmh(nd_s - h)) / (fmt(nd_s + h) - fmt(nd_s - h))
            sol[(mode, v)] = (nd_s, fmh(nd_s), slope, (fmt(nd_s + h) - fmt(nd_s - h)) / (2 * h))
            w(f"  {mode:5s}   {v:13s}  {cells}  {nd_s:.4f}  {fmh(nd_s):7.2f}")
    w("")
    if not ok_all or ("1L", "central") not in sol or ("full", "central") not in sol:
        verdict = "NOT COMPUTABLE"
        w("  H-F1: a variant failed; the joint test is not computable as registered")
    else:
        c1, cf = sol[("1L", "central")], sol[("full", "central")]
        pred = 0.5 * (c1[1] + cf[1])
        nd_pred = 0.5 * (c1[0] + cf[0])

        def shift(v, k):
            return 0.5 * ((sol[("1L", v)][k] - c1[k]) + (sol[("full", v)][k] - cf[k])) if all(
                (m, v) in sol for m in ("1L", "full")) else float("nan")
        budget = {"scheme (half the 1L-full difference)": (0.5 * abs(c1[1] - cf[1]), 0.5 * abs(c1[0] - cf[0])),
                  "alpha_s (larger shift)": (max(abs(shift("alpha_s +1s", 1)), abs(shift("alpha_s -1s", 1))),
                                             max(abs(shift("alpha_s +1s", 0)), abs(shift("alpha_s -1s", 0)))),
                  "transition at the reduced M_P": (abs(shift("reduced M_P", 1)), abs(shift("reduced M_P", 0))),
                  "2-loop vs 3-loop": (abs(shift("2-loop", 1)), abs(shift("2-loop", 0))),
                  "measured top error x dm_h/dM_t": (0.5 * (c1[2] + cf[2]) * s_mt, s_mt / (0.5 * (c1[3] + cf[3])))}
        th = math.sqrt(sum(b[0] ** 2 for b in budget.values()))
        th_nd = math.sqrt(sum(b[1] ** 2 for b in budget.values()))
        pull = (mh_meas - pred) / math.sqrt(th ** 2 + s_mh ** 2)
        verdict = "SURVIVES" if abs(pull) < 3 else "EXCLUDED"
        w("  Theory error budget on m_h* (GeV) and on N_D*:")
        for k, (a, b) in budget.items():
            w(f"    {k:38s} {a:6.2f}   {b:.4f}")
        w(f"  1L: N_D* = {c1[0]:.4f}, m_h* = {c1[1]:.2f}; full: N_D* = {cf[0]:.4f}, m_h* = {cf[1]:.2f}"
          f"; dm_h/dM_t = {0.5 * (c1[2] + cf[2]):.2f}")
        w(f"  PREDICTION: m_h = {pred:.2f} +/- {th:.2f} (theory) GeV at the measured top; measured {mh_meas:.2f} +/- {s_mh:.2f}")
        w(f"  pull = {pull:+.2f} -> H-F1 {verdict}")
        w("")
        weyl = 2 * nd_pred
        w("H-F2  Counting")
        w(f"  N_D* = {nd_pred:.4f} +/- {th_nd:.4f}: {weyl:.2f} +/- {2 * th_nd:.2f} Weyl fermions,"
          f" {weyl - SM_WEYL_NU:.2f} beyond SM + 3 nu_R")
        near = [k / 2 for k in range(int(2 * (nd_pred - 3 * th_nd)), int(2 * (nd_pred + 3 * th_nd)) + 2)
                if abs(k / 2 - nd_pred) <= 3 * th_nd]
        w(f"  whole Weyl counts within 3 sigma: {[int(2 * x) for x in near]} (N_D = {near})")
        w(f"  whole Weyl counts within 1 sigma: {[int(2 * x) for x in near if abs(x - nd_pred) <= th_nd]}")
        checks.append(("the central 1L and full points at N_D = 25.5 reproduce the disclosed diagnostic (172.86/130.94,"
                       " 169.77/124.37)",
                       abs(res[("F1", "1L", 25.5, "central")]["M_t"] - 172.86) < 0.02
                       and abs(res[("F1", "full", 25.5, "central")]["m_h"] - 124.37) < 0.02,
                       f"{res[('F1', '1L', 25.5, 'central')]['M_t']:.2f}, {res[('F1', 'full', 25.5, 'central')]['m_h']:.2f}"))
        globals().update(TH=th)
    w("")
    w("H-F3  SM + 3 nu_R + PS+15's inert doublet (N_S 8, N_D 24, N_V 12)")
    for mode in ("1L", "full"):
        fp = f3[mode]
        if fp is None:
            w(f"  {mode}: no fixed point on the track from the SM")
            continue
        gfy = fp[0] * AG.f_y(fp[1])
        if gfy >= 0:
            w(f"  {mode}: (G*, Lambda*) = ({fp[0]:.3f}, {fp[1]:+.3f}), G f_y = {gfy:+.6f} >= 0: quarks massless: EXCLUDED")
            continue
        r = res[("F3", mode, "central")]
        if r.get("fail") or r.get("higgs_below"):
            w(f"  {mode}: ({fp[0]:.3f}, {fp[1]:+.3f}), G f_y = {gfy:+.6f}: {r.get('fail') or 'Higgs below the floor'}"
              f", M_t = {r.get('M_t', float('nan')):.2f}: EXCLUDED")
            continue
        th = globals().get("TH", 0.0)
        pt, ph = (mt_meas - r["M_t"]) / s_mt, (mh_meas - r["m_h"]) / math.sqrt(s_mh ** 2 + th ** 2)
        w(f"  {mode}: ({fp[0]:.3f}, {fp[1]:+.3f}), G f_y = {gfy:+.6f}: M_t = {r['M_t']:.2f} (pull {pt:+.1f}),"
          f" m_h = {r['m_h']:.2f} (pull {ph:+.1f} with the H-F1 theory error) ->"
          f" {'SURVIVES' if abs(pt) < 3 and abs(ph) < 3 else 'EXCLUDED'}")

    sm = AC.continuation(AC.counts(4, 22.5, 12), "1L")[0]
    checks.append(("the continuation starts on Table III's SM point", abs(sm[0] - 1.762) < 0.0015 and abs(sm[1] + 2.399) < 0.0015,
                   f"({sm[0]:.4f}, {sm[1]:.4f})"))
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    for name, ok, detail in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name} ({detail})")
    w("=" * 78)
    w(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    w("=" * 78)
    print("\n".join(lines))
    print(f"Elapsed: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
