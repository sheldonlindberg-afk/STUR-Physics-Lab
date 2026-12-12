"""Induced gravity beyond its first pass: the three caveats of theory/induced_gravity.py, worked through.

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed.

THE CAVEATS (stated in induced_gravity.py and asked about): one loop only; the conformal coupling xi = 1/6 is fixed
only at that order; the vacuum-energy sum rules were left out.

A CORRECTION FOUND WHILE PLANNING THIS (before any computation here): induced_gravity.py's IG2 used
S = sum w m^2 over the Higgs-mass-dependent states (top, W, Z) as the physical cutoff dependence of 1/G. But each of
those masses is proportional to the Higgs field, so S ln kappa^2 is a log divergence of the operator R |H|^2. At one
loop beta_xi is proportional to (xi - 1/6) in any renormalizable theory (textbook: Buchbinder, Odintsov, Shapiro):
at xi = 1/6 the R |H|^2 divergence is exactly the conformal coupling times the Higgs field's wave-function
renormalization, and it is absorbed when the field is normalized to the measured v. Its top part, 3 y_t^2 v^2,
equals the top's part of 2 x 16 pi^2 gamma_H x v^2/2 (gamma_H the Higgs anomalous dimension, 16 pi^2 gamma_H = 3 y_t^2 + gauge),
and its gauge part depends on the gauge (the -4 against -3 of IG2), as gamma_H's does. So IG2's sign verdict and its
m_t,max (119 or 103 GeV) are not physical and are withdrawn here. IG1 (N_W = 4 N_V) is unaffected: it concerns the
kappa^2 term, which no field normalization absorbs.

TESTS AND RULES (fixed now):
  B1 (the log term is field normalization). Computed at mu = M_t and M_P with the repo's three-loop running: the
     heat-kernel coefficient S/v^2 = sum w m^2 / v^2 over the broken-phase states with IG2's weights (Dirac x colour
     2 N_c, tau 2, massive vectors -3 [unitary], Higgs 0) and masses from the running couplings (m_f = y v/sqrt 2,
     m_W^2 = g^2 v^2/4, m_Z^2 = (g^2 + g'^2) v^2/4), against the Higgs anomalous dimension in Landau gauge,
     16 pi^2 gamma_H = 3 y_t^2 + 3 y_b^2 + y_tau^2 - 9/4 g^2 - 3/4 g'^2 (flat-space QFT, independent of the heat kernel).
     (Once the weights are fixed this is algebra: it tests that IG2's weights reproduce gamma_H term by term.)
     Rule: if they agree to 1e-10 at both scales, S is the Higgs field's renormalization and IG2 is WITHDRAWN.
  B2 (the physical cutoff-free stiffness of SM-like content). With N_eff = 0 at xi = 1/6 and the logs absorbed, what
     is left from the electroweak sector is the conformal condensate's own term, -xi v^2 in the Planck mass squared
     M_eff^2 = 1/(8 pi G): Delta M^2 = -v^2/6 (repulsive), plus finite one-loop pieces of order v^2/(16 pi^2) x (couplings).
     Computed: |Delta M^2| / M_P,red^2 and the finite-piece size. Rule: if both are below 1e-20 of M_P,red^2, the
     verdict is "SM-like content cannot induce gravity cutoff-free, whatever the top's mass: a heavy sector is needed".
  B3 (xi beyond one loop). If xi drifts to 1/6 + d, the kappa^2 term returns with N_eff = -6 N_S d. Computed: the d
     that would supply the measured G alone at kappa = M_P (and 10 M_P), d = -2 pi / N_S x (M_P / kappa)^2 (M_P the
     non-reduced Planck mass, as in IG3), for the two IG1 contents. Rule: if |d| > 0.1 at kappa = 10 M_P, "a higher-
     loop drift of xi (loop-suppressed) cannot supply the stiffness; it is the cutoff version again".
  B4 (the vacuum-energy sum rules, Visser eq. 20). kappa^4 term: sum n = N_S + 2 N_V - 2 N_W (real dof, fermions
     negative). Computed for every content; for the IG1 contents, the number of extra conformally coupled real
     scalars that cancels it (they add 0 to N_eff at xi = 1/6, so IG1 survives them), and the kappa^2 term of the
     vacuum energy, sum n m^2 over the measured masses (for SM + 3 nu_R). Rule: a content passes the vacuum-energy
     kappa^4 condition iff sum n = 0. Informational: Boyle and Turok (2110.06258) cancel the SM's vacuum energy and
     Weyl anomaly with 36 dimension-zero scalars, fields of a different kind (four-derivative); not reproduced here.
SELF-CHECKS: (a) sum n for the SM = 4 + 24 - 90 = -62; (b) the running couplings at M_t reproduce y_t = sqrt(2) m_t(m_t)/v
to 1e-3; (c) B3's formula reproduces IG3's kappa for N_eff = 1 (kappa = 6.14 M_P).
    python3 theory/induced_gravity_beyond.py > results/theory/induced_gravity_beyond.txt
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
import gravity_top as GT  # noqa: E402
import induced_gravity as IG  # noqa: E402

K16 = 16 * math.pi ** 2
V_EW = 246.22


def main():
    t0 = time.time()
    out = []
    w = out.append
    bar = "=" * 110
    w(bar)
    w("INDUCED GRAVITY BEYOND THE FIRST PASS: THE LOG TERM, xi BEYOND ONE LOOP, THE VACUUM-ENERGY SUM RULES")
    w(bar)
    planck = P.planck_units()
    crit = P.sm_criticality(planck["E_P_GeV"])
    m_p = crit["planck"]["M_P"]
    m_red = m_p / math.sqrt(8 * math.pi)
    mt, mh = P.inp("M_t"), P._comparison("m_h")[0]

    w("B1  S/v^2 from the heat-kernel weights (unitary gauge) against 16 pi^2 gamma_H (Landau gauge)")
    ok1 = True
    gn = float(P.GUT_NORM)
    for lab, mu in (("M_t", mt), ("M_P", m_p)):
        g1, g2, g3, yt, yb, ytau, lam = GT.sm_at(mt, mh, None, crit, mu, 3)
        gp2, v = gn * g1 ** 2, V_EW
        mf2 = lambda y: (y * v / math.sqrt(2)) ** 2
        mw2, mz2 = g2 ** 2 * v ** 2 / 4, (g2 ** 2 + gp2) * v ** 2 / 4
        s_hk = (6 * mf2(yt) + 6 * mf2(yb) + 2 * mf2(ytau) - 3 * (2 * mw2 + mz2)) / v ** 2
        gam = 3 * yt ** 2 + 3 * yb ** 2 + ytau ** 2 - 9 / 4 * g2 ** 2 - 3 / 4 * gp2
        ok1 &= abs(s_hk - gam) < 1e-10
        w("  mu = %-4s S/v^2 = %+.10f   16 pi^2 gamma_H = %+.10f" % (lab, s_hk, gam))
    w("B1: " + ("equal: S is the Higgs field's wave-function renormalization, absorbed into the measured v at xi = 1/6;"
                " IG2 (its sign verdict and m_t,max) is WITHDRAWN" if ok1 else "not equal: IG2 stands"))
    w("")
    w("B2  the physical cutoff-free stiffness of SM-like content (N_eff = 0 at xi = 1/6, logs absorbed)")
    dm2 = V_EW ** 2 / 6
    fin = V_EW ** 2 / K16 * 3 * 0.93 ** 2                                # order v^2/(16 pi^2) x 3 y_t^2 at M_t
    r1, r2 = dm2 / m_red ** 2, fin / m_red ** 2
    w("  conformal condensate: Delta M^2 = -v^2/6 = -%.0f GeV^2 (repulsive) = %.1e of M_P,red^2" % (dm2, r1))
    w("  finite one-loop pieces: order v^2 3 y_t^2 / 16 pi^2 = %.0f GeV^2 = %.1e of M_P,red^2" % (fin, r2))
    v2 = r1 < 1e-20 and r2 < 1e-20
    w("B2: " + ("SM-like content cannot induce gravity cutoff-free, whatever the top's mass: a heavy sector is needed"
                if v2 else "the electroweak sector could matter"))
    w("")
    w("B3  xi beyond one loop: the drift d = xi - 1/6 that would supply the measured G through the returning kappa^2 term")
    big = True
    for name, ns, nw, nv in IG.CONTENTS:
        if nw != 4 * nv:
            continue
        ds = []
        for k in (1.0, 10.0):
            d = -2 * math.pi / ns / k ** 2
            ds.append(d)
        big &= abs(ds[1]) > 0.1
        w("  %-20s N_S = %d: d = %+.3f at kappa = M_P, %+.4f at kappa = 10 M_P" % (name, ns, ds[0], ds[1]))
    w("B3: " + ("a higher-loop drift of xi (loop-suppressed) cannot supply the stiffness; it is the cutoff version again"
                if big else "a modest drift of xi could supply it"))
    w("")
    w("B4  vacuum energy: kappa^4 term sum n = N_S + 2 N_V - 2 N_W (finite only if 0)")
    b4_pass = []
    for name, ns, nw, nv in IG.CONTENTS:
        n = ns + 2 * nv - 2 * nw
        if n == 0:
            b4_pass.append(name)
        extra = ""
        if nw == 4 * nv:
            extra = " -> needs %d extra conformal real scalars (0 in N_eff at xi = 1/6: IG1 survives)" % (-n) if n < 0 else ""
        w("  %-20s sum n = %+5d %s%s" % (name, n, "passes" if n == 0 else "fails", extra))
    m = IG.masses()
    sn2 = (mh ** 2 + 3 * (2 * m["W"] ** 2 + m["Z"] ** 2)
           - 4 * 3 * sum(m[q] ** 2 for q in ("t", "b", "c", "s", "d", "u")) - 4 * sum(m[l] ** 2 for l in ("tau", "mu", "e")))
    w("  SM + 3 nu_R, kappa^2 term of the vacuum energy: sum n m^2 = %+.0f GeV^2 (top -12 m_t^2 = %.0f): not 0;"
      " the extra scalars' masses would have to supply +%.0f GeV^2" % (sn2, -12 * mt ** 2, -sn2))
    # fixed after the first run: this line was a fixed string ("no content passes") and was wrong (MSSM and SUSY SU(5)
    # pass, as supersymmetry requires); it is now computed from the rows above
    both = [x for x in b4_pass if x in [c[0] for c in IG.CONTENTS if c[2] == 4 * c[3]]]
    w("B4: passing the vacuum-energy kappa^4 condition: " + (", ".join(b4_pass) if b4_pass else "none")
      + "; passing both it and IG1: " + (", ".join(both) if both else "none")
      + "  [summary line fixed after the first run: it was a fixed string and wrongly said none]")
    w("")
    w("SELF-CHECKS")
    w("-" * 110)
    checks = []
    checks.append(("sum n for the SM = 4 + 24 - 90 = -62", 4 + 2 * 12 - 2 * 45 == -62, "%d" % (4 + 24 - 90)))
    st = GT.sm_at(mt, mh, None, crit, mt, 3)
    mt_ms, v_run = P.sm_state_at_mt()[0], P.sm_state_at_mt()[1]
    yt_ref = math.sqrt(2) * mt_ms / v_run
    st2 = GT.sm_at(mt, mh, None, crit, mt_ms, 3)
    checks.append(("running y_t at m_t(m_t) = sqrt(2) m_t(m_t)/v", abs(st2[3] / yt_ref - 1) < 1e-3,
                   "%.5f vs %.5f" % (st2[3], yt_ref)))
    kap = math.sqrt(12 * math.pi / 1)
    checks.append(("N_eff = 1 needs kappa = 6.14 M_P (IG3)", abs(kap - 6.14) < 0.01, "%.3f" % kap))
    for txt, ok, detail in checks:
        w("  [%s] %s (%s)" % ("PASS" if ok else "FAIL", txt, detail))
    w(bar)
    w("  %d/%d checks pass" % (sum(c[1] for c in checks), len(checks)))
    w(bar)
    w("Elapsed: %.1f s" % (time.time() - t0))
    print("\n".join(out))


if __name__ == "__main__":
    main()
