"""Gravity without a graviton: Sakharov's induced gravity, made cutoff-free, tested on the repo's field contents.

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed.

WHY. Every graviton calculation in the repo has now failed for the top: the Einstein-Hilbert fixed point gives the
wrong Higgs when it gives the top (asg_closest), its Type II fixed point is unstable beyond Einstein-Hilbert (asg_fR),
and at the stable Type I f(R) point gravity drives the top massless (asg_yukawa_fR). Here gravity is not a quantum
field at all. Spacetime's stiffness 1/(16 pi G) is the quantum fields' resistance to being curved (Sakharov 1967;
review: Visser gr-qc/0204062). This is STUR's H9 read literally. H9 left G traded for a cutoff, so the test below asks
what the cutoff-free version demands of the particle content and the masses.

THE FORMULA (one loop, heat kernel, Visser eqs. 14-21, normalized so a minimally coupled real scalar gives the
repo's H9 value 1/G = kappa^2/(12 pi)):
    1/G = (1/12 pi) sum_i w_i [ kappa^2 - m_i^2 ln(kappa^2/m_i^2) ] + (kappa-independent)
  weights w: real scalar 1 - 6 xi, Weyl fermion +1 (Dirac +2), massless vector -4 (vector -2, two ghosts -2),
  massive vector in Feynman gauge -2 (vector) + (1 - 6 xi) (Goldstone, same xi as the Higgs) - 2 (ghosts) = -3 - 6 xi;
  in unitary gauge (Proca) -3. Both are used for masses; their difference is the gauge dependence of this step.
  N_eff(xi) = sum w = N_S (1 - 6 xi) + N_W - 4 N_V in the unbroken phase.

HYPOTHESES AND VERDICT RULES (fixed now):
  IG1 (no cutoff in the leading term). The kappa^2 term cancels for every regulator only if N_eff = 0. At one loop xi
      runs as beta_xi proportional to (xi - 1/6), so xi = 1/6 (conformal) is the only value that stays put; any other
      xi that zeroes N_eff at one scale fails at the next. Rule: a content passes IG1 iff N_W = 4 N_V exactly (N_eff at
      xi = 1/6 is 0, integer arithmetic). xi_req = (N_S + N_W - 4 N_V)/(6 N_S) is printed for every content.
  IG2 (sign of the stiffness), for contents that pass IG1. With N_eff = 0 the leading cutoff dependence is
      1/G = -(1/12 pi) S ln kappa^2, with S = sum_i w_i m_i^2 over the broken-phase states (coefficient
      regulator-independent). Gravity attracts only if S < 0. S is computed from measured masses at xi = 1/6 (Higgs,
      inert-doublet scalars weight 0; light Dirac neutrinos; heavy Majorana nu_R would add +M_R^2 each and is shown).
      Rule: "attractive" if S < 0 with the vector weight -4 and with -3; "repulsive (antigravity)" if S > 0 with both;
      "gauge-dependent" otherwise. Also printed: m_t,max, the top mass at which S = 0 (above it S > 0), for both weights.
  IG3 (the cutoff version, H9, for every content), at xi = 0 and xi = 1/6: N_eff; if N_eff > 0 the cutoff the
      measured G needs, kappa = M_P sqrt(12 pi / N_eff); if N_eff <= 0 "antigravity" (no cutoff gives the measured G
      from the leading term). Informational: this version's coefficient depends on the regulator (stated).
  WHAT IT NEEDS (informational): the value of -S that gives the measured G with ln(kappa^2/m^2) = 2, and the mass of
      33 extra heavy vectors (SO(10)'s beyond the SM 12, weight -4 each, without partners) that would supply it.
CONTENTS (N_S real scalars, N_W Weyl fermions, N_V vectors), as in asg_content / asg_fR: SM (4, 45, 12), SM + 3 nu_R
(4, 48, 12), SM + inert doublet (8, 45, 12), the closest case = SM + 3 nu_R + inert doublet (8, 48, 12), the extra
fermions (4, 51, 12), MSSM (98, 61, 12), SUSY SU(5) (158, 103, 24), minimal SU(5) (34, 45, 24), SO(10) PS+15 (514, 48, 45).
SELF-CHECKS: (a) SM at xi = 0: N_eff = 1 and kappa = 6.14 M_P, the repo's H9; (b) the broken-phase weights with the
Feynman-gauge vector weight sum to the unbroken N_eff(xi) for the SM at xi = 0 and 1/6 (the counting is consistent);
(c) the proper-time integral, done numerically, for a set of fields with sum w = 0, equals -(sum w m^2) ln(kappa^2)
+ const to 1e-6 relative accuracy in the kappa-dependence (the formula used in IG2).
Not included, and stated: two-loop running of xi (beta_xi is not proportional to xi - 1/6 beyond one loop), the
cosmological constant's sum rules (Visser eq. 20), the R^2 and C^2 terms, and any non-perturbative contribution.
    python3 theory/induced_gravity.py > results/theory/induced_gravity.txt
"""
import math
import os
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
import production_v2_2 as P  # noqa: E402

CONTENTS = [("SM", 4, 45, 12), ("SM + 3 nu_R", 4, 48, 12), ("SM + inert doublet", 8, 45, 12),
            ("the closest case", 8, 48, 12), ("the extra fermions", 4, 51, 12), ("MSSM", 98, 61, 12),
            ("SUSY SU(5)", 158, 103, 24), ("minimal SU(5)", 34, 45, 24), ("SO(10) PS+15", 514, 48, 45)]
M_P = 1.2209e19
XI_C = Fr(1, 6)


def n_eff(ns, nw, nv, xi):
    return ns * (1 - 6 * xi) + nw - 4 * nv


def masses():
    mt = P.inp("M_t")
    return {"t": mt, "b": P.inp("m_b"), "c": P.inp("m_c"), "s": P.inp("m_s"), "d": P.inp("m_d"), "u": P.inp("m_u"),
            "tau": P.inp("m_tau_MeV") / 1e3, "mu": P.inp("m_mu_MeV") / 1e3,
            "e": 0.51099895e-3, "W": P.inp("M_W"), "Z": P.inp("M_Z"), "h": P._comparison("m_h")[0]}


def broken_states(m, xi, vec_w, mt=None):
    """(weight, mass) of the SM's broken-phase states; vec_w is the massive-vector weight."""
    mt = m["t"] if mt is None else mt
    st = [(2 * 3, mt), (2 * 3, m["b"]), (2 * 3, m["c"]), (2 * 3, m["s"]), (2 * 3, m["d"]), (2 * 3, m["u"]),
          (2, m["tau"]), (2, m["mu"]), (2, m["e"]), (3, 0.0),           # 3 massless left-handed neutrinos (Weyl)
          (2 * vec_w, m["W"]), (vec_w, m["Z"]), (-4 * 9, 0.0),          # W+, W-, Z; photon + 8 gluons
          (float(1 - 6 * xi), m["h"])]
    return st


def S_sum(states):
    return sum(w * mm ** 2 for w, mm in states)


def check_c():
    """Proper-time integral int_{1/k^2}^inf ds/s^2 e^{-s m^2}, numerically; for sum w = 0 the k-dependence is
    -(sum w m^2) ln k^2. Returns the relative mismatch of the slope d/d ln k^2 between k = 1e3 and 1e4."""
    fields = [(2.0, 1.0), (1.0, 2.0), (-3.0, 1.5)]                      # sum w = 0
    assert abs(sum(w for w, _ in fields)) < 1e-15

    def total(k):
        # substitute s = e^u: int e^{-u} sum_i w_i expm1(-e^u m_i^2) du (sum w = 0 lets expm1 replace exp), Simpson
        a, b, n = math.log(1.0 / k ** 2), math.log(60.0), 40000
        h = (b - a) / n
        tot = 0.0
        for i in range(n + 1):
            u = a + i * h
            f = math.exp(-u) * sum(wt * math.expm1(-math.exp(u) * mm ** 2) for wt, mm in fields)
            tot += f * (1 if i in (0, n) else (4 if i % 2 else 2))
        return tot * h / 3
    slope = (total(1e4) - total(1e3)) / (math.log(1e8) - math.log(1e6))
    want = -sum(w * mm ** 2 for w, mm in fields)
    return abs(slope / want - 1), slope, want


def main():
    t0 = time.time()
    out = []
    w = out.append
    bar = "=" * 110
    w(bar)
    w("GRAVITY WITHOUT A GRAVITON: SAKHAROV'S INDUCED GRAVITY, CUTOFF-FREE, ON THE REPO'S CONTENTS")
    w(bar)
    m = masses()
    w("IG1  N_eff = N_S (1 - 6 xi) + N_W - 4 N_V; cutoff-free leading term needs N_eff = 0 at xi = 1/6, i.e. N_W = 4 N_V")
    w("  %-20s %5s %5s %4s   %9s %10s   %s" % ("content", "N_S", "N_W", "N_V", "N_eff(0)", "N_eff(1/6)", "xi_req / verdict"))
    passing = []
    for name, ns, nw, nv in CONTENTS:
        e0, e6 = n_eff(ns, nw, nv, 0), n_eff(ns, nw, nv, XI_C)
        xr = Fr(ns + nw - 4 * nv, 6 * ns)
        ok = e6 == 0
        if ok:
            passing.append(name)
        w("  %-20s %5d %5d %4d   %9s %10s   xi_req = %s = %.4f -> %s" % (
            name, ns, nw, nv, e0, e6, xr, float(xr), "PASSES IG1 (conformal Higgs)" if ok else "fails IG1"))
    w("IG1: contents with a cutoff-free leading term: " + (", ".join(passing) if passing else "none"))
    w("")
    w("IG2  sign of the stiffness, S = sum w m^2 over broken-phase states at xi = 1/6 (S < 0 attractive)")
    verdicts = {}
    for vw, label in ((-4.0, "Feynman gauge, vector weight -4"), (-3.0, "unitary gauge, vector weight -3")):
        st = broken_states(m, XI_C, vw)
        s = S_sum(st)
        rest = S_sum([x for x in st if x[1] != m["t"]])
        mtmax = math.sqrt(-rest / 6) if rest < 0 else 0.0
        verdicts[vw] = s
        w("  %-34s S = %+.1f GeV^2 (top alone +%.1f; W, Z %+.1f); m_t,max = %.1f GeV vs measured %.2f" % (
            label + ":", s, 6 * m["t"] ** 2, vw * (2 * m["W"] ** 2 + m["Z"] ** 2), mtmax, m["t"]))
    for mr in (1e10, 1e14):
        w("  with 3 Majorana nu_R at M_R = %.0e GeV: S increases by +%.2e GeV^2 (more repulsive)" % (mr, 3 * mr ** 2))
    if all(v < 0 for v in verdicts.values()):
        v2 = "attractive"
    elif all(v > 0 for v in verdicts.values()):
        v2 = "repulsive (antigravity)"
    else:
        v2 = "gauge-dependent"
    w("IG2: for " + (", ".join(passing) if passing else "(no content passes IG1)") + ": stiffness is " + v2
      + " with the measured masses (the inert doublet is conformal: weight 0, same S)")
    w("")
    w("IG3  the cutoff version (H9): kappa the measured G needs from the leading term, kappa = M_P sqrt(12 pi / N_eff)")
    for name, ns, nw, nv in CONTENTS:
        parts = []
        for xi, lab in ((Fr(0), "xi = 0"), (XI_C, "xi = 1/6")):
            e = n_eff(ns, nw, nv, xi)
            parts.append("%s: %s" % (lab, ("kappa = %.3f M_P" % math.sqrt(12 * math.pi / float(e))) if e > 0
                                     else "antigravity (N_eff = %s)" % e))
        w("  %-20s %s" % (name, "; ".join(parts)))
    w("")
    need = 12 * math.pi * M_P ** 2 / 2.0
    mv = math.sqrt(need / (4 * 33))
    w("WHAT IT NEEDS: -S = 12 pi M_P^2 / ln(kappa^2/m^2) = %.2e GeV^2 at ln = 2; from 33 extra heavy vectors alone"
      % need)
    w("  (weight -4, no partners at their mass) that is M_V = %.2e GeV = %.2f M_P; the EW states give -S < %.1e GeV^2"
      % (mv, mv / M_P, 4 * (2 * m["W"] ** 2 + m["Z"] ** 2)))
    w("")
    w("SELF-CHECKS")
    w("-" * 110)
    checks = []
    e = n_eff(4, 45, 12, 0)
    kap = math.sqrt(12 * math.pi / e)
    checks.append(("SM at xi = 0: N_eff = 1 and kappa = 6.14 M_P (the repo's H9)", e == 1 and abs(kap - 6.14) < 0.01,
                   "N_eff = %s, kappa = %.3f M_P" % (e, kap)))
    ok_b, det = True, []
    for xi in (Fr(0), XI_C):
        st = broken_states(m, xi, float(-3 - 6 * xi))
        target = float(n_eff(4, 45, 12, xi))
        tot = sum(wt for wt, _ in st)
        ok_b &= abs(tot - target) < 1e-12
        det.append("%s: %.3f vs %.3f" % (xi, tot, target))
    checks.append(("broken-phase weights (Feynman gauge) sum to the unbroken N_eff for the SM", ok_b, "; ".join(det)))
    rel, slope, want = check_c()
    checks.append(("proper-time integral: with sum w = 0 the cutoff dependence is -(sum w m^2) ln kappa^2", rel < 1e-6,
                   "slope %.8f vs %.8f (rel %.1e)" % (slope, want, rel)))
    for txt, ok, detail in checks:
        w("  [%s] %s (%s)" % ("PASS" if ok else "FAIL", txt, detail))
    w(bar)
    w("  %d/%d checks pass" % (sum(c[1] for c in checks), len(checks)))
    w(bar)
    w("Elapsed: %.1f s" % (time.time() - t0))
    print("\n".join(out))


if __name__ == "__main__":
    main()
