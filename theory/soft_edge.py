"""The soft edge: does the vacuum's edge at the first threshold predict how far nature sits past the Planck-scale edge?

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed. Routines are imported unchanged from production_v2_2.py and theory/edge_principle.py.

WHY. theory/edge_principle.py finds the measured top 1.55 GeV past the stability edge of the Standard Model run to
M_P: "exactly on the edge" is excluded at 3.03 sigma, yet the closeness has a null probability of 0.003-0.017. A
soft-edge principle is worth having only if it predicts that offset. The resistance principle R
(resistance/resistance_principle.py) is one: the edge sits where the particle content first changes, so the Standard
Model's lambda vanishes at the first threshold, lambda_SM(M_I) = 0, not at M_P. For PS+15, the one hypothesis that
fails no other condition, M_I comes from gauge unification alone (results/theory/ps15_mi_boundary.txt): it does not
know the Higgs or the top mass, so the edge at M_I is a prediction.

HYPOTHESIS S, fixed here. lambda_SM(M_I) = 0 with M_I from PS+15's two-loop unification, the Standard Model below M_I.
  * Point prediction: the top mass M_t^S at the measured m_h and alpha_s, with M_I at its threshold-free value.
    Errors: m_h and alpha_s propagated; theory from the last order of the running (two loops) and of QCD (three
    loops), as in theory/edge_principle.py. Reported as a pull.
  * Band prediction: M_t^S over M_I's threshold band (GUT thresholds, Part T7), read from the same file.
  * The offset it predicts, M_t^S - M_t^stab(M_P), with M_t^stab read from results/theory/edge_principle.txt.
Verdict rules: S survives if the measured top lies inside its band widened at each end by three times the point
prediction's total error. Its point prediction is reported but does not decide survival, because the thresholds are
real and unknown. How much S predicts is the band's width against the window PRIOR_A of theory/edge_principle.py
(M_t uniform up to the instability edge): the chance a top mass with no principle lands inside S's band.

Assumed, and stated: the Standard Model alone below M_I. PS+15's dark-matter doublet runs with the Higgs below M_I and
only raises lambda(M_I) (resistance sim, R2), so with it the edge needs a heavier top: S's M_t is then a floor, not a
value. Not included: Planck-suppressed operators, the bounce's prefactor.
"""
import math
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import production_v2_2 as P  # noqa: E402
import edge_principle as E  # noqa: E402

MI_FILE = os.path.join(ROOT, "results", "theory", "ps15_mi_boundary.txt")
EDGE_FILE = os.path.join(ROOT, "results", "theory", "edge_principle.txt")


def read_mi():
    text = open(MI_FILE, encoding="utf-8").read()
    m = re.search(r"M_I = ([0-9.e+]+) GeV \(unified sim, two loops\); the GUT thresholds move it over "
                  r"([0-9.e+]+)-([0-9.e+]+) GeV", text)
    return float(m.group(1)), float(m.group(2)), float(m.group(3))


def read_edges():
    text = open(EDGE_FILE, encoding="utf-8").read()
    stab, inst = (float(v) for v in re.findall(r"edge\s+\(.*?\): M_t = ([0-9.]+) GeV", text))
    return stab, inst


def lambda_at(mt, mh, alpha_s, crit, mu, loops=3, qcd_loops=4):
    big_mt, st = E.matched(mt, mh, alpha_s, crit, qcd_loops)
    return P.run_sm(st, big_mt, mu, loops, int(P.num("crit_steps_per_efold")))[6]


def edge_mt(mh, alpha_s, crit, mu, loops=3, qcd_loops=4):
    return E.bisect(lambda m: lambda_at(m, mh, alpha_s, crit, mu, loops, qcd_loops), *E.MT_BRACKET)


def main():
    t_start = time.time()
    lines, checks = [], []
    w = lines.append
    planck = P.planck_units()
    crit = P.sm_criticality(planck["E_P_GeV"])
    mt, s_mt = P.inp("M_t"), P.sig("M_t")
    a_s, s_as = P.inp("alpha_s_MZ"), P.sig("alpha_s_MZ")
    mh, s_mh, _ = P._comparison("m_h")
    mi, mi_lo, mi_hi = read_mi()
    stab_mp, inst_mp = read_edges()

    m_s = edge_mt(mh, a_s, crit, mi)
    d_h = (edge_mt(mh + s_mh, a_s, crit, mi) - edge_mt(mh - s_mh, a_s, crit, mi)) / 2
    d_a = (edge_mt(mh, a_s + s_as, crit, mi) - edge_mt(mh, a_s - s_as, crit, mi)) / 2
    th_run = edge_mt(mh, a_s, crit, mi, loops=2) - m_s
    th_qcd = edge_mt(mh, a_s, crit, mi, qcd_loops=3) - m_s
    s_in = math.sqrt(s_mt ** 2 + d_h ** 2 + d_a ** 2)
    s_th = math.hypot(th_run, th_qcd)
    s_tot = math.hypot(s_in, s_th)
    pull = (mt - m_s) / s_tot
    band = sorted([edge_mt(mh, a_s, crit, mi_lo), edge_mt(mh, a_s, crit, mi_hi)])
    lo_ok, hi_ok = band[0] - 3 * s_tot, band[1] + 3 * s_tot
    survives = lo_ok <= mt <= hi_ok
    p_band = (band[1] - band[0]) / inst_mp

    at_point = lambda_at(m_s, mh, a_s, crit, mi)
    checks.append(("at M_t^S, lambda_SM(M_I) = 0 (to the bisection's resolution)", abs(at_point) < 1e-6,
                   f"lambda {at_point:.1e}"))
    checks.append(("a lower threshold needs a heavier top (lambda falls with mu above its maximum)",
                   band[1] == edge_mt(mh, a_s, crit, mi_lo), f"{band[0]:.2f} at {mi_hi:.1e}, {band[1]:.2f} at {mi_lo:.1e}"))
    at_mp = edge_mt(mh, a_s, crit, crit["planck"]["M_P"])
    checks.append(("lambda(M_P) = 0 gives a top mass above the min-lambda edge of theory/edge_principle.py (lambda's"
                   " minimum lies below M_P)", at_mp >= stab_mp - 0.01, f"{at_mp:.2f} against {stab_mp:.2f}"))
    checks.append(("the threshold-free M_I lies inside its band", mi_lo < mi < mi_hi, f"{mi_lo:.1e} < {mi:.1e} < {mi_hi:.1e}"))

    w("=" * 78)
    w("THE SOFT EDGE: THE VACUUM'S EDGE AT THE FIRST THRESHOLD (PS+15's M_I)")
    w("=" * 78)
    w(f"Measured: M_t = {mt:.2f} +/- {s_mt:.2f} GeV, m_h = {mh:.2f} +/- {s_mh:.2f} GeV, alpha_s = {a_s:.4f} +/- {s_as:.4f}.")
    w(f"M_I = {mi:.3e} GeV (threshold band {mi_lo:.1e}-{mi_hi:.1e} GeV), from {os.path.relpath(MI_FILE, ROOT)}.")
    w(f"Edges at M_P from {os.path.relpath(EDGE_FILE, ROOT)}: stability {stab_mp:.2f} GeV, instability {inst_mp:.2f} GeV.")
    w("")
    w("S: lambda_SM(M_I) = 0")
    w("-" * 78)
    w(f"  point prediction (threshold-free M_I): M_t^S = {m_s:.2f} GeV")
    w(f"      inputs: M_t {s_mt:.2f}, m_h {d_h:+.2f}, alpha_s {d_a:+.2f}; theory: 2-loop running {th_run:+.2f}, 3-loop QCD"
      f" {th_qcd:+.2f};")
    w(f"      total {s_tot:.2f} GeV. Measured {mt:.2f}: pull {pull:+.2f} sigma")
    w(f"  band over M_I's thresholds: M_t^S = {band[0]:.2f} to {band[1]:.2f} GeV")
    w(f"  offset from the Planck-scale stability edge: predicted {m_s - stab_mp:+.2f} GeV"
      f" ({band[0] - stab_mp:+.2f} to {band[1] - stab_mp:+.2f} over the band), measured {mt - stab_mp:+.2f} GeV")
    w("")
    w("VERDICT (rules fixed in the docstring)")
    w("-" * 78)
    w(f"  survival band, widened by 3 x {s_tot:.2f} GeV: {lo_ok:.2f} to {hi_ok:.2f} GeV; measured {mt:.2f}:"
      f" {'survives' if survives else 'excluded'}")
    w(f"  how much S predicts: a top mass with no principle (PRIOR_A, uniform up to {inst_mp:.2f} GeV) lands inside S's")
    w(f"  threshold band with probability {p_band:.3f}")
    w("  with PS+15's dark-matter doublet below M_I, S's top mass becomes a floor (the doublet only raises lambda(M_I))")
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    for name, ok, detail in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name} ({detail})")
    w("=" * 78)
    w(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    w("=" * 78)
    print("\n".join(lines))
    print(f"Elapsed: {time.time() - t_start:.1f} s")


if __name__ == "__main__":
    main()
