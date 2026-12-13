"""The closest case, with a theory error on the top: SM + 3 nu_R + PS+15's inert doublet under asymptotically safe gravity.

Written before the numbers this script reports were computed (the commit that adds this file has no output). Independent
work, not peer reviewed. DISCLOSED, already seen (theory/asg_fermions.py H-F3, central inputs): the 1L-II scheme gives
M_t = 170.26, m_h = 125.30; full-II gives 164.78, 113.41. H-F3 judged the top on its measured error alone (0.29 GeV)
and excluded both. The two schemes differ by 5.5 GeV on the top, so the truncation error, not the measurement, sets the
size of the test. Not seen before this commit: the variations below and the joint test.

PREDICTION (fixed here). Central value = the mean of the 1L-II and full-II results, for (M_t, m_h). Theory errors, as
vectors in (M_t, m_h), each the mean over the two schemes of the shift from that scheme's central result:
  s1  scheme: half the 1L - full difference (a vector: the schemes move M_t and m_h together)
  s2  alpha_s: the larger of the +1 sigma and -1 sigma shifts
  s3  transition at the reduced Planck mass M_P/sqrt(8 pi) instead of M_P
  s4  2-loop instead of 3-loop running below M_P
Measured errors: M_t 0.29, m_h 0.11 GeV (uncorrelated).
VERDICT (H-C1, the one that counts): the covariance C = sum_i s_i s_i^T + diag(0.29^2, 0.11^2) (each theory vector a
fully correlated one-sigma shift). chi^2 = d^T C^-1 d with d = measured - predicted, 2 degrees of freedom.
chi^2 < 11.83 (p > 0.0027, the 3-sigma equivalent): SURVIVES; otherwise EXCLUDED.
REPORTED, NOT THE VERDICT: (H-C2) the separate pulls on M_t and m_h with all errors in quadrature (which ignores that the
schemes move both together and is therefore looser); (H-C3) where the measured point lies along the scheme direction:
the scheme coordinate t with prediction(t) = central + t s1 nearest the data in the C metric (t = +1 is 1L, -1 full).
Stated: the doublet's and the neutrinos' effect on running below M_P is left out (as in asg_fermions.py); the inert
doublet's mass and couplings play no role here; type Ia and truncations beyond Einstein-Hilbert are not included, which
is the point of the scheme error.
    python3 theory/asg_closest.py > results/theory/asg_closest.txt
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

CONTENT = (8, 24, 12)
CHI2_3SIGMA_2DOF = 11.829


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
    fps = {mode: AC.continuation(AC.counts(*CONTENT), mode)[0] for mode in ("1L", "full")}
    jobs = [(mode, v) for mode in ("1L", "full") for v in variants]
    out = P._parallel_map(lambda i: AP.predict(fps[jobs[i][0]], variants[jobs[i][1]][0], crit,
                                               variants[jobs[i][1]][1], variants[jobs[i][1]][2]), len(jobs))
    r = dict(zip(jobs, out))

    w("=" * 78)
    w("THE CLOSEST CASE WITH A THEORY ERROR ON THE TOP: SM + 3 nu_R + PS+15's inert doublet (N_S 8, N_D 24, N_V 12)")
    w("=" * 78)
    w(f"Measured M_t = {mt_meas:.2f} +/- {s_mt:.2f}, m_h = {mh_meas:.2f} +/- {s_mh:.2f} GeV;"
      f" alpha_s = {a_s:.4f} +/- {s_as:.4f}.")
    w("")
    w("  scheme  (G*, Lambda*)       G f_y      variant        M_t       m_h")
    bad = []
    for mode in ("1L", "full"):
        g, lam = fps[mode]
        for v in variants:
            c = r[(mode, v)]
            if c.get("fail") or c.get("higgs_below") or "m_h" not in c:
                bad.append((mode, v, c.get("fail") or "Higgs below the floor"))
            w(f"  {mode:5s}   ({g:.4f}, {lam:+.4f})  {g * AG.f_y(lam):+.6f}  {v:13s}"
              f"  {c.get('M_t', float('nan')):7.2f}  {c.get('m_h', float('nan')):7.2f}")
    w("")
    if bad:
        w(f"  NOT COMPUTABLE as registered: {bad}")
        verdict = "NOT COMPUTABLE"
    else:
        def vec(mode, v):
            return (r[(mode, v)]["M_t"], r[(mode, v)]["m_h"])
        c1, cf = vec("1L", "central"), vec("full", "central")
        pred = tuple(0.5 * (a + b) for a, b in zip(c1, cf))

        def shift(v):
            return tuple(0.5 * ((vec("1L", v)[k] - c1[k]) + (vec("full", v)[k] - cf[k])) for k in (0, 1))
        ap, am = shift("alpha_s +1s"), shift("alpha_s -1s")
        sv = {"s1 scheme (half 1L - full)": tuple(0.5 * (a - b) for a, b in zip(c1, cf)),
              "s2 alpha_s (larger shift)": ap if math.hypot(*ap) >= math.hypot(*am) else am,
              "s3 transition at the reduced M_P": shift("reduced M_P"),
              "s4 2-loop vs 3-loop": shift("2-loop")}
        cov = [[s_mt ** 2, 0.0], [0.0, s_mh ** 2]]
        for s in sv.values():
            for i in (0, 1):
                for j in (0, 1):
                    cov[i][j] += s[i] * s[j]
        det = cov[0][0] * cov[1][1] - cov[0][1] * cov[1][0]
        inv = [[cov[1][1] / det, -cov[0][1] / det], [-cov[1][0] / det, cov[0][0] / det]]
        d = (mt_meas - pred[0], mh_meas - pred[1])
        chi2 = sum(d[i] * inv[i][j] * d[j] for i in (0, 1) for j in (0, 1))
        p = math.exp(-chi2 / 2)          # survival function of chi^2 with 2 degrees of freedom
        verdict = "SURVIVES" if chi2 < CHI2_3SIGMA_2DOF else "EXCLUDED"
        w("  Theory error vectors (dM_t, dm_h) in GeV:")
        for k, s in sv.items():
            w(f"    {k:34s} ({s[0]:+7.3f}, {s[1]:+7.3f})")
        sig_t, sig_h = math.sqrt(cov[0][0]), math.sqrt(cov[1][1])
        rho = cov[0][1] / (sig_t * sig_h)
        w(f"  PREDICTION: M_t = {pred[0]:.2f} +/- {sig_t:.2f}, m_h = {pred[1]:.2f} +/- {sig_h:.2f} GeV"
          f" (correlation {rho:+.3f}; errors include the measured ones)")
        w("")
        w(f"H-C1 (the verdict): chi^2 = {chi2:.2f} for 2 degrees of freedom, p = {p:.2g} -> {verdict}")
        w(f"H-C2 (reported, looser): pull on M_t = {d[0] / sig_t:+.2f}, on m_h = {d[1] / sig_h:+.2f}")
        s1 = sv["s1 scheme (half 1L - full)"]
        # Recomputed after the first run (disclosed in the output) in the metric without s1; by Sherman-Morrison the
        # projection is the same as in the metric of C. H-C3 is reported, not the verdict.
        cov_n = [[s_mt ** 2, 0.0], [0.0, s_mh ** 2]]
        for k, s in sv.items():
            if not k.startswith("s1"):
                for i in (0, 1):
                    for j in (0, 1):
                        cov_n[i][j] += s[i] * s[j]
        detn = cov_n[0][0] * cov_n[1][1] - cov_n[0][1] ** 2
        inv_n = [[cov_n[1][1] / detn, -cov_n[0][1] / detn], [-cov_n[1][0] / detn, cov_n[0][0] / detn]]
        num = sum(s1[i] * inv_n[i][j] * d[j] for i in (0, 1) for j in (0, 1))
        den = sum(s1[i] * inv_n[i][j] * s1[j] for i in (0, 1) for j in (0, 1))
        t = num / den
        dperp = (d[0] - t * s1[0], d[1] - t * s1[1])
        chi2_n = sum(dperp[i] * inv_n[i][j] * dperp[j] for i in (0, 1) for j in (0, 1))
        w("  (H-C3 recomputed after the first run in the metric without the scheme error; identical, as it must be: C = N + s1 s1^T)")
        w(f"H-C3 (reported): the data sit at scheme coordinate t = {t:+.2f} (+1 = 1L, -1 = full); the miss off the"
          f" scheme line is chi^2 = {chi2_n:.2f} on the other errors, at M_t, m_h ="
          f" ({pred[0] + t * s1[0]:.2f}, {pred[1] + t * s1[1]:.2f}) on the line")
        checks.append(("the central points reproduce asg_fermions' H-F3 (170.26/125.30, 164.78/113.41)",
                       abs(c1[0] - 170.26) < 0.02 and abs(c1[1] - 125.30) < 0.02 and abs(cf[0] - 164.78) < 0.02
                       and abs(cf[1] - 113.41) < 0.02, f"{c1[0]:.2f}/{c1[1]:.2f}, {cf[0]:.2f}/{cf[1]:.2f}"))
        checks.append(("the covariance is positive definite", det > 0 and cov[0][0] > 0, f"det = {det:.3g}"))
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
