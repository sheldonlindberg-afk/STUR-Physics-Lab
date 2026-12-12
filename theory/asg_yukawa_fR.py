"""New physics: gravity's push on the top Yukawa coupling at the f(R) fixed point that survives beyond Einstein-Hilbert.

Written before the numbers this script reports were computed (the commit that adds this file has no output). Independent
work, not peer reviewed. As far as a literature search (INSPIRE, December 2026) shows, this push has not been computed
in this setting: f(R) gravity with matter at its Type I fixed point (Alkofer-Saueressig 1802.00498, which converges
in theory/asg_fR.py), exponential metric split, physical gauge. Related published work: Einstein-Hilbert in the linear
split (Eichhorn-Held-Pawlowski 1604.02041, Eichhorn-Held 1705.02342, proper-time 2604.03033, next-to-leading order
2510.09572).

ENGINE: theory/yukawa_gravity.py, a one-loop diagram engine that reproduces Eichhorn-Held 1705.02342's D_y, D_eta_psi
and D_eta_phi to 1e-6 at seven points of (mu_h, a, b, c, d, eta_h) (results/theory/yukawa_gravity.txt), hence the
f_y(Lambda) used elsewhere in the repo. Disclosed: two engine conventions were fixed during that validation (the loop
momentum flows through the line with the regulator insertion; the RG-adjusted cutoff lets dimensionful couplings run
inside R_k).

THE SETTING. Exponential split g = delta e^h and physical gauge (beta -> -infinity, alpha -> 0) leave h traceless, so
sqrt(g) = 1: the Yukawa and Higgs-quartic vertices carry no graviton. Gravity acts through the scalar and fermion
kinetic terms only: G f_y = eta_psi + eta_phi/2 + D_y (D_y: the graviton exchanged between the two fermion legs), and
the quartic push is G f_lambda = 2 eta_phi. The graviton is the TT mode (K = -f'/2 (Delta)) and the traceless scalar
s-mode (K = (9/16) Delta (f'' Delta + f'/3)), with f'_k = k^2 g_1/(4 pi)^2, f''_k = 2 g_2/(4 pi)^2 from the f(R)
fixed point, Type I Litim regulators as in the gravity flow. The cosmological constant does not enter.

INPUTS: the Type I fixed points of theory/fR_gravity.py for SM (orders N = 1, 2, 4, 6, 8), and at N = 8 for SM + 3 nu_R,
SM + inert doublet, the closest case (8, 24, 12), the extra fermions (4, 25.5, 12), minimal SU(5) (34, 22.5, 24).
SCHEMES: A (main) TT + s, TT regulator RG-adjusted (d_t f'_k = 2 f'_k at the fixed point, as in the gravity flow);
B TT + s without the adjustment; C TT only (spin-2 approximation). B and C at the SM, N = 8.
VERDICTS (fixed here):
  H-Y1: at the SM fixed point, N = 8, scheme A: G f_y < 0 -> "gravity allows a massive top in this setting";
        G f_y >= 0 -> "gravity drives the top massless in this setting".
  H-Y2 (robustness): the sign of G f_y is the same at N = 2, 4, 6, 8 and in schemes B and C; and |change| from N = 6
        to 8 is below 5%. Otherwise the H-Y1 answer is "not robust".
  H-Y3: the sign of G f_y for each other content (N = 8, scheme A).
  H-Y4: the quartic push G f_lambda = 2 eta_phi at the SM: > 0 makes lambda irrelevant, pulled to 0 at the Planck scale
        (the Shaposhnikov-Wetterich condition); < 0 makes it relevant.
NOT DONE HERE, stated: the push on the gauge couplings in this setting (needed for a top mass number), and the top mass
itself; if H-Y1 says "massive top", that is the next registered step.
    python3 theory/asg_yukawa_fR.py > results/theory/asg_yukawa_fR.txt
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import production_v2_2 as P  # noqa: E402
import fR_gravity as F  # noqa: E402
import yukawa_gravity as Y  # noqa: E402

CONTENTS = [("SM", (4, 22.5, 12)), ("SM + 3 nu_R", (4, 24, 12)), ("SM + inert doublet", (8, 22.5, 12)),
            ("the closest case", (8, 24, 12)), ("the extra fermions", (4, 25.5, 12)), ("minimal SU(5)", (34, 22.5, 24))]
SM_ORDERS = (1, 2, 4, 6, 8)


def main():
    t0 = time.time()
    lines, checks = [], []
    w = lines.append
    towers = {name: F.tower(nm, F.TYPE_I, 8) for name, nm in CONTENTS}
    jobs = []
    for n in SM_ORDERS:
        jobs.append(("SM", n, "A"))
    jobs += [("SM", 8, "B"), ("SM", 8, "C")]
    jobs += [(name, 8, "A") for name, _ in CONTENTS[1:]]

    def one(i):
        name, n, sch = jobs[i]
        g = towers[name][n - 1][1]
        g2 = g[2] if len(g) > 2 else 0.0
        model = Y.ExpFR(g[1], g2, adjust=(sch != "B"), modes=("TT",) if sch == "C" else ("TT", "s"))
        out = Y.push(model)
        out.update(g1=g[1], g2=g2, g_newton=-3.141592653589793 / g[1])
        return out
    res = dict(zip(jobs, P._parallel_map(one, len(jobs))))

    w("=" * 78)
    w("GRAVITY'S PUSH ON THE TOP YUKAWA AT THE f(R) FIXED POINT (exponential split, physical gauge, Type I)")
    w("=" * 78)
    w("  content               N  scheme   g_1       g_2      G*     eta_psi    eta_phi/2    D_y       G f_y     G f_lambda")
    for job in jobs:
        r = res[job]
        w(f"  {job[0]:20s} {job[1]:2d}  {job[2]:5s}  {r['g1']:+.4f}  {r['g2']:+.4f}  {r['g_newton']:.3f}"
          f"  {r['eta_psi']:+.5f}  {r['eta_phi'] / 2:+.5f}  {r['D_y']:+.5f}  {r['Gf_y']:+.5f}  {r['Gf_lambda_eta']:+.5f}")
    w("")
    a8 = res[("SM", 8, "A")]
    h1 = "gravity allows a massive top in this setting" if a8["Gf_y"] < 0 else "gravity drives the top massless in this setting"
    signs = [res[("SM", n, "A")]["Gf_y"] < 0 for n in SM_ORDERS[1:]] + [res[("SM", 8, s)]["Gf_y"] < 0 for s in "BC"]
    a6 = res[("SM", 6, "A")]["Gf_y"]
    change = abs(a8["Gf_y"] - a6) / abs(a8["Gf_y"])
    robust = len(set(signs)) == 1 and signs[0] == (a8["Gf_y"] < 0) and change < 0.05
    w(f"H-Y1: SM, N = 8, scheme A: G f_y = {a8['Gf_y']:+.5f} -> {h1}")
    w(f"H-Y2: sign the same at N = 2..8 and in schemes B, C: {len(set(signs)) == 1 and signs[0] == (a8['Gf_y'] < 0)};"
      f" change N = 6 -> 8: {change:.2%} -> {'ROBUST' if robust else 'NOT ROBUST'}")
    w("H-Y3: " + "; ".join(f"{name}: G f_y = {res[(name, 8, 'A')]['Gf_y']:+.5f}"
                           f" ({'massive top allowed' if res[(name, 8, 'A')]['Gf_y'] < 0 else 'massless'})"
                           for name, _ in CONTENTS[1:]))
    w(f"H-Y4: SM quartic push G f_lambda = 2 eta_phi = {a8['Gf_lambda_eta']:+.5f} -> "
      + ("lambda irrelevant, pulled to 0 at the Planck scale" if a8["Gf_lambda_eta"] > 0 else "lambda relevant"))
    w("")
    w("For comparison, the Einstein-Hilbert linear-split value the repo used (Eichhorn-Held f_y at the SM type II fixed")
    w("point, theory/asg_gravity.py): G f_y = +0.0042 (1L-II), -0.0011 (1L-Ia, quoted fixed point).")
    checks.append(("the SM tower is the converged Type I fixed point of fR_gravity (g1 at N = 8 = -5.2646)",
                   abs(a8["g1"] + 5.2646) < 6e-4, f"{a8['g1']:.4f}"))
    import numpy as np
    lt = np.array([[0.3, -0.7, 0.2, 0.5]])
    tr = max(abs(np.einsum("aacd->", Y.p_tt(lt)[0])), abs(np.einsum("aacd->", Y.t_sigma(lt)[0])))
    checks.append(("both graviton modes are traceless, so sqrt(g) = 1 and no vertex carries sqrt(g)", tr < 1e-12,
                   f"max trace {tr:.1e}"))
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
