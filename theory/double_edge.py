"""The double edge: can the vacuum's edge fix the Higgs AND the top mass, with neither measured?

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed. Routines are imported unchanged from production_v2_2.py and theory/edge_principle.py.

WHY. Every edge test so far takes the measured Higgs or top mass as an input and predicts one number. A principle that
is to calculate nature's numbers has to need fewer inputs than it returns. The edge in its strongest form does: at
the first threshold the Higgs vacuum is not only on the edge (lambda = 0) but flat there (beta_lambda = 0), two
degenerate vacua at one scale (the multiple-point principle of Froggatt and Nielsen 1996, here placed at the first
threshold instead of the Planck mass). Two conditions, two unknowns: m_h and M_t both become outputs, fixed by the
gauge couplings and the scale alone. Part L of production_v2_2.py does this at M_P and gives 128.3 and 174.3 GeV
against 125.20 and 172.57; it has never been done at PS+15's M_I, which comes from unification and knows neither mass.

HYPOTHESIS DD, fixed here. lambda_SM(M_I) = 0 and beta_lambda(M_I) = 0, the Standard Model below M_I, M_I the
threshold-free two-loop value read from results/theory/ps15_mi_boundary.txt; alpha_s at its measured value.
  * Point prediction (m_h, M_t). Errors: alpha_s propagated; theory from the last order of the running (two loops
    against three) and of QCD matching (three loops against four), as in theory/edge_principle.py.
  * Over M_I's threshold band (same file), both masses at the band's ends.
  * The same conditions at M_P, computed here with the same code, for comparison with Part L.
Verdict rules: DD's pulls are (measured - predicted) / total error for each mass, the measured errors included.
DD survives if both |pulls| < 3 at the threshold-free M_I, or if the measured pair lies inside the band's range of
predictions widened by three total errors in each mass. It is excluded otherwise. Either way the predicted pair is
reported against the measured one; no input from the Higgs sector enters.

Assumed, and stated: the Standard Model alone below M_I (PS+15's dark-matter doublet would raise lambda(M_I); with it
the conditions are not lambda_SM = 0 but its shifted value, a separate hypothesis). beta_lambda is the three-loop
Standard Model beta function, taken as the slope of the running lambda in ln mu at M_I.
    python3 theory/double_edge.py > results/theory/double_edge.txt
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
import edge_principle as E  # noqa: E402
import soft_edge as SE  # noqa: E402

MH_WIDE = (60.0, 220.0)       # Higgs-mass bracket for lambda(mu) = 0 at a given top mass
MT_WIDE = (150.0, 200.0)      # top-mass bracket for beta_lambda = 0
SLOPE_STEP = 1e-3
POST_MT, POST_MH = (60.0, 200.0), (5.0, 220.0)   # widened after the first run found no solution (stated in the output)
SCAN_POINTS = 15             # grid in M_t before bisection (added after the second run: the ends alone missed roots)             # half-width in ln mu of the slope's central difference


def lam_beta(mt, mh, alpha_s, crit, mu, loops=3, qcd_loops=4):
    """(lambda(mu), d lambda / d ln mu at mu) from the matched state."""
    big_mt, st = E.matched(mt, mh, alpha_s, crit, qcd_loops)
    steps = int(P.num("crit_steps_per_efold"))
    try:
        s0 = P.run_sm(st, big_mt, mu * math.exp(-SLOPE_STEP), loops, steps)
        s1 = P.run_sm(s0, mu * math.exp(-SLOPE_STEP), mu, loops, steps)
        s2 = P.run_sm(s1, mu, mu * math.exp(SLOPE_STEP), loops, steps)
    except OverflowError:          # a heavy Higgs drives lambda to a Landau pole below mu: lambda(mu) is +infinity
        return math.inf, math.nan
    return s1[6], (s2[6] - s0[6]) / (2 * SLOPE_STEP)


def mh_on_edge(mt, alpha_s, crit, mu, loops=3, qcd_loops=4):
    """The Higgs mass with lambda(mu) = 0 at this top mass (lambda(mu) rises with m_h), or NaN."""
    f = lambda mh: lam_beta(mt, mh, alpha_s, crit, mu, loops, qcd_loops)[0]
    lo, hi = MH_WIDE
    if f(lo) > 0 or f(hi) < 0:
        return math.nan
    return E.bisect(f, lo, hi)


def double_edge(alpha_s, crit, mu, loops=3, qcd_loops=4):
    """(m_h, M_t) with lambda(mu) = beta_lambda(mu) = 0, or (NaN, NaN) if beta never changes sign on MT_WIDE."""
    def g(mt):
        mh = mh_on_edge(mt, alpha_s, crit, mu, loops, qcd_loops)
        return lam_beta(mt, mh, alpha_s, crit, mu, loops, qcd_loops)[1] if math.isfinite(mh) else math.nan
    lo, hi = MT_WIDE
    n = SCAN_POINTS
    grid = [hi - i * (hi - lo) / (n - 1) for i in range(n)]       # from the heavy end down (where mh_on_edge exists)
    vals = [g(m) for m in grid]
    for a, b, ga, gb in zip(grid, grid[1:], vals, vals[1:]):
        if math.isfinite(ga) and math.isfinite(gb) and ga * gb <= 0:
            mt = E.bisect(g, b, a)
            return mh_on_edge(mt, alpha_s, crit, mu, loops, qcd_loops), mt
    return math.nan, math.nan


def main():
    t0 = time.time()
    lines, checks = [], []
    w = lines.append
    planck = P.planck_units()
    crit = P.sm_criticality(planck["E_P_GeV"])
    mt_meas, s_mt = P.inp("M_t"), P.sig("M_t")
    a_s, s_as = P.inp("alpha_s_MZ"), P.sig("alpha_s_MZ")
    mh_meas, s_mh, _ = P._comparison("m_h")
    mi, mi_lo, mi_hi = SE.read_mi()
    m_p = crit["planck"]["M_P"]

    jobs = [(a_s, mi, 3, 4), (a_s + s_as, mi, 3, 4), (a_s - s_as, mi, 3, 4), (a_s, mi, 2, 4), (a_s, mi, 3, 3),
            (a_s, mi_lo, 3, 4), (a_s, mi_hi, 3, 4), (a_s, m_p, 3, 4)]
    res = P._parallel_map(lambda i: double_edge(jobs[i][0], crit, jobs[i][1], jobs[i][2], jobs[i][3]), len(jobs))
    (h0, t0_), (hp, tp), (hm, tm), (h2, t2), (h3, t3), (hb1, tb1), (hb2, tb2), (hP, tP) = res

    w("=" * 78)
    w("THE DOUBLE EDGE: LAMBDA = 0 AND BETA_LAMBDA = 0 AT THE FIRST THRESHOLD (PS+15's M_I)")
    w("=" * 78)
    w(f"Inputs: the gauge couplings (alpha_s = {a_s:.4f} +/- {s_as:.4f}) and M_I = {mi:.3e} GeV (band {mi_lo:.1e}-{mi_hi:.1e}).")
    w("Neither the Higgs nor the top mass is an input.")
    w("")
    if not all(map(math.isfinite, (h0, t0_))):
        w(f"  no solution: beta_lambda does not vanish with lambda = 0 at M_I for M_t in {MT_WIDE} GeV")
        ends = [(m, mh_on_edge(m, a_s, crit, mi)) for m in MT_WIDE + (mt_meas,)]
        betas = [lam_beta(m, h, a_s, crit, mi)[1] for m, h in ends]
        for (m, h), b in zip(ends, betas):
            w(f"    M_t = {m:.2f}: lambda(M_I) = 0 needs m_h = {h:.2f} GeV, and there beta_lambda = {b:+.2e}")
        verdict = "excluded"
        w("")
        w("VERDICT (rules fixed in the docstring)")
        w("-" * 78)
        w("  the measured top lies inside the searched range, and on the lambda = 0 curve beta_lambda keeps one sign:")
        w("  DD excluded (no pair of masses with both conditions near the measured ones)")
        w("")
        w("ADDED AFTER THE FIRST RUN (not registered): where the double edge would put the masses")
        w("-" * 78)
        globals().update(MT_WIDE=POST_MT, MH_WIDE=POST_MH)     # the brackets the solver reads
        post = P._parallel_map(lambda i: double_edge(a_s, crit, (mi, mi_lo, mi_hi, m_p)[i]), 4)
        for lab, (h, t) in zip(("M_I", "M_I band low", "M_I band high", "M_P"), post):
            w(f"  {lab:14s} m_h = {h:7.2f} GeV, M_t = {t:7.2f} GeV" if math.isfinite(t) else f"  {lab:14s} no solution on {POST_MT}")
        checks.append(("on the lambda = 0 curve beta_lambda has one sign over the registered top range",
                       betas[0] * betas[1] > 0, f"{betas[0]:+.2e}, {betas[1]:+.2e}"))
        ref = crit["central"]["m_h"]
        got = mh_on_edge(mt_meas, a_s, crit, m_p)
        checks.append(("lambda(M_P) = 0 at the measured top reproduces Part L's critical Higgs mass", abs(got - ref) < 0.05,
                       f"{got:.2f} against {ref:.2f}"))
        hP_, tP_ = post[3]
        checks.append(("the widened solver at M_P lands within 1 GeV of Part L's double criticality",
                       math.isfinite(tP_) and abs(tP_ - crit["double"]["M_t"]) < 1.0,
                       f"M_t {tP_:.2f} against Part L's {crit['double']['M_t']:.2f}, which uses its own matching order"))
        h, t = post[0]
        if math.isfinite(t):
            lam, beta = lam_beta(t, h, a_s, crit, mi)
            checks.append(("at the extended solution lambda(M_I) and beta_lambda(M_I) both vanish",
                           abs(lam) < 1e-6 and abs(beta) < 1e-6, f"lambda {lam:.1e}, beta {beta:.1e}"))
    else:
        dh_a, dt_a = (hp - hm) / 2, (tp - tm) / 2
        th_h, th_t = math.hypot(h2 - h0, h3 - h0), math.hypot(t2 - t0_, t3 - t0_)
        sh = math.sqrt(dh_a ** 2 + th_h ** 2 + s_mh ** 2)
        st = math.sqrt(dt_a ** 2 + th_t ** 2 + s_mt ** 2)
        ph, pt = (mh_meas - h0) / sh, (mt_meas - t0_) / st
        w("DD AT THE THRESHOLD-FREE M_I")
        w("-" * 78)
        w(f"  predicted m_h = {h0:.2f} GeV   (alpha_s {dh_a:+.2f}; 2-loop running {h2 - h0:+.2f}, 3-loop QCD {h3 - h0:+.2f})")
        w(f"  predicted M_t = {t0_:.2f} GeV   (alpha_s {dt_a:+.2f}; 2-loop running {t2 - t0_:+.2f}, 3-loop QCD {t3 - t0_:+.2f})")
        w(f"  measured  m_h = {mh_meas:.2f} +/- {s_mh:.2f}: pull {ph:+.2f} sigma (total error {sh:.2f} GeV)")
        w(f"  measured  M_t = {mt_meas:.2f} +/- {s_mt:.2f}: pull {pt:+.2f} sigma (total error {st:.2f} GeV)")
        w("")
        w("OVER M_I's THRESHOLD BAND")
        w("-" * 78)
        w(f"  M_I = {mi_lo:.1e} GeV: m_h = {hb1:.2f}, M_t = {tb1:.2f} GeV")
        w(f"  M_I = {mi_hi:.1e} GeV: m_h = {hb2:.2f}, M_t = {tb2:.2f} GeV")
        hs, ts = sorted([hb1, hb2, h0]), sorted([tb1, tb2, t0_])
        in_band = (hs[0] - 3 * sh <= mh_meas <= hs[-1] + 3 * sh) and (ts[0] - 3 * st <= mt_meas <= ts[-1] + 3 * st)
        point_ok = abs(ph) < 3 and abs(pt) < 3
        verdict = "survives" if (point_ok or in_band) else "excluded"
        w("")
        w("FOR COMPARISON: THE SAME CONDITIONS AT M_P (Part L's criticality, this code)")
        w("-" * 78)
        w(f"  m_h = {hP:.2f} GeV, M_t = {tP:.2f} GeV")
        w("")
        w("VERDICT (rules fixed in the docstring)")
        w("-" * 78)
        w(f"  point: |pulls| {abs(ph):.2f}, {abs(pt):.2f} {'< 3' if point_ok else '>= 3 in at least one'};"
          f" band widened by 3 sigma {'contains' if in_band else 'misses'} the measured pair: DD {verdict}")

        lam, beta = lam_beta(t0_, h0, a_s, crit, mi)
        checks.append(("at the solution lambda(M_I) and beta_lambda(M_I) both vanish", abs(lam) < 1e-6 and abs(beta) < 1e-6,
                       f"lambda {lam:.1e}, beta {beta:.1e}"))
        ref = crit["central"]["m_h"]
        checks.append(("lambda(M_P) = 0 at the measured top reproduces Part L's critical Higgs mass",
                       abs(mh_on_edge(mt_meas, a_s, crit, m_p) - ref) < 0.05, f"{mh_on_edge(mt_meas, a_s, crit, m_p):.2f} against {ref:.2f}"))
        _, b_lo = lam_beta(t0_ - 1, mh_on_edge(t0_ - 1, a_s, crit, mi), a_s, crit, mi)
        _, b_hi = lam_beta(t0_ + 1, mh_on_edge(t0_ + 1, a_s, crit, mi), a_s, crit, mi)
        checks.append(("on the lambda = 0 curve, beta_lambda changes sign through the solution", b_lo * b_hi < 0,
                       f"{b_lo:+.2e} at M_t - 1, {b_hi:+.2e} at M_t + 1"))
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
