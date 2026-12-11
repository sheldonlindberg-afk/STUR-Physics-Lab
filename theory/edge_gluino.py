"""A second test of the edge principle: the split-SUSY gluino, its mass and its lifetime.

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed. Routines are imported unchanged from theory/split_susy_resistance.py and theory/split_susy_checks.py.

WHY. theory/edge_principle.py and theory/soft_edge.py test the edge (the Higgs quartic vanishes at the first threshold
where the particle content changes) with one number, the top mass. A principle tested with one number is a
coincidence until it fixes a second one. In split supersymmetry the edge fixes two things at once: tan beta = 1
(the tree-level matching lambda(M_S) = (g^2 + g'^2) cos^2(2 beta)/8 must vanish) and M_S (where the running lambda
crosses zero). theory/split_susy_resistance.py already turns that into a gluino mass, 2.46 +- 0.64 TeV, through gauge
unification. This file asks what part of that number the edge is responsible for, and whether the edge has an
observable of its own.

HYPOTHESIS G, fixed here. The central spectrum of theory/split_susy_resistance.py: wino and Higgsinos at the
freeze-out mass M_DM, the colour-triplet Higgs at M_GUT, the measured m_h and M_t, the light states' running below M_S.
  G1  What the edge adds. Without the edge, tan beta is free. For tan beta in TB_GRID, M_S is where the running lambda
      meets the matching value at that tan beta, and the gluino mass is where unification's M_S equals it (the same
      bisection as split_susy_resistance.predict, with tan beta free). The edge is the row tan beta = 1. If M_g
      moves by more than the edge row's own error over the grid, the gluino mass is a prediction of the edge (not of
      unification alone).
  G2  The edge's own observable: the gluino lifetime, tau = 4 s N (M_S / 1e9 GeV)^4 (1 TeV / M_g)^5 (Gambino,
      Giudice, Slavich, hep-ph/0506214, eq. 63; N of order one, mildly dependent on tan beta; N_BAND brackets it).
      Classes by c tau: prompt below 1 mm, displaced up to 10 m, detector-stable above (R-hadrons). Prediction
      registered: at the edge the gluino is detector-stable for every N in N_BAND. The lifetime must also stay below
      the nucleosynthesis bound of 100 s (Arvanitaki et al., hep-ph/0506242).
  G3  The LHC. The limit M_G_LHC of theory/split_susy_checks.py (long-lived R-hadrons, arXiv:2502.06694) applies
      when G2 says detector-stable. Pull (M_g - limit) / sigma with sigma the total error printed in
      results/theory/split_susy_resistance.txt. Verdict: the edge's gluino is excluded if the pull is below -3; it is
      reported as "under pressure" if the Gaussian probability below the limit exceeds one half.
  G4  Independence from the top mass: the share of the edge row's error that comes from M_t (the +-1 sigma rows of
      results/theory/split_susy_resistance.txt). Registered: independent if below one third.

Not included (as in split_susy_resistance.py): one-loop thresholds at M_S and M_DM, the gaugino Yukawas' two-loop
terms. G1's rows at tan beta > 1 carry the same approximations as the edge row, so the comparison is like for like.
    python3 theory/edge_gluino.py > results/theory/edge_gluino.txt
"""
import math
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
os.chdir(ROOT)
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import split_susy_resistance as SR  # noqa: E402

S, SC, P = SR.S, SR.SC, SR.P
RES_FILE = os.path.join(ROOT, "results", "theory", "split_susy_resistance.txt")

# LITERATURE (stated once, with sources)
TB_GRID = (1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 50.0)
TAU_REF_S, MS_REF_GEV, MG_REF_GEV = 4.0, 1e9, 1e3     # hep-ph/0506214, eq. 63
N_BAND = (1 / 3, 3.0)                                 # N "of order unity"; radiative corrections 50-100 % (same paper)
CTAU_PROMPT_M, CTAU_STABLE_M = 1e-3, 10.0             # classes by c tau
TAU_BBN_S = 100.0                                     # hep-ph/0506242: M_g > 500 GeV needs tau < 100 s
SHARE_INDEPENDENT = 1 / 3                             # G4's registered threshold


def r_scale_tb(low, m_dm, m_g, tan_beta, steps):
    """M_S where lambda(M_S) equals the tree-level matching value at tan beta (bisection in ln mu), or NaN. At
    tan beta = 1 this is split_susy_resistance.r_scale."""
    c2b = (1 - tan_beta ** 2) / (1 + tan_beta ** 2)
    rt = math.sqrt(float(S.GUT_NORM))

    def f(lmu):
        y = SR.run_split(low, m_dm, m_g, math.exp(lmu), tan_beta, steps)
        return y[6] - (y[1] ** 2 + (y[0] * rt) ** 2) * c2b ** 2 / 8
    lo, hi = math.log(max(m_g, m_dm)), math.log(1e19)
    if f(lo) < 0 or f(hi) > 0:
        return math.nan
    while hi - lo > SR.TOL:
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return math.exp((lo + hi) / 2)


def predict_tb(low, m_dm, steps, tan_beta, lo_g, hi_g, n):
    """The gluino mass where unification's M_S equals the matching scale at tan beta: a grid in ln M_g, then
    bisection inside the first bracket (as split_susy_resistance.predict_scan)."""
    def f(lg):
        m_g = math.exp(lg)
        u, r = SR.unif_ms(m_dm, m_g), r_scale_tb(low, m_dm, m_g, tan_beta, steps)
        return math.log(u) - math.log(r) if (math.isfinite(u) and math.isfinite(r)) else math.nan
    grid = [math.log(lo_g) + i * (math.log(hi_g) - math.log(lo_g)) / (n - 1) for i in range(n)]
    vals = [f(g) for g in grid]
    for a, b, fa, fb in zip(grid, grid[1:], vals, vals[1:]):
        if math.isfinite(fa) and math.isfinite(fb) and fa * fb <= 0:
            while b - a > SR.TOL:
                m = (a + b) / 2
                fm = f(m)
                if not math.isfinite(fm):
                    return None
                if (fm > 0) == (fa > 0):
                    a, fa = m, fm
                else:
                    b, fb = m, fm
            m_g = math.exp((a + b) / 2)
            return {"M_g": m_g, "M_S": r_scale_tb(low, m_dm, m_g, tan_beta, steps), "M_S_unif": SR.unif_ms(m_dm, m_g)}
    return None


def lifetime_s(m_s, m_g, n=1.0):
    return TAU_REF_S * n * (m_s / MS_REF_GEV) ** 4 * (MG_REF_GEV / m_g) ** 5


def ctau_class(ctau):
    return "prompt" if ctau < CTAU_PROMPT_M else ("displaced" if ctau < CTAU_STABLE_M else "detector-stable")


def read_published():
    """The edge row's central value, total error and M_t rows from results/theory/split_susy_resistance.txt."""
    text = open(RES_FILE, encoding="utf-8").read()
    central = float(re.search(r"central: M_g = ([0-9.]+) TeV", text).group(1))
    total = float(re.search(r"AT M_HC = M_GUT: M_g = [0-9.]+ .*?= [0-9.]+ \+- ([0-9.]+) TeV", text).group(1))
    mt = [float(v) for v in re.findall(r"M_t\s+[+-]1 sigma ([0-9.]+)", text)]
    inputs = float(re.search(r"M_g = [0-9.]+ \+- ([0-9.]+) \(inputs", text).group(1))
    return central, total, inputs, mt


def report():
    t0 = time.time()
    P._derived_vub_over_vcb()
    steps = int(S.num("crit_steps_per_efold"))
    anchor = S.smdr_offsets()
    m_h = S._comparison("m_h")[0]
    m_dm = S.dm_relic_mass("fermion doublet (10's (1,2,+-1/2), Dirac)", S._comparison("Omega_c_h2")[0])["M_GeV"]
    big_mt, _, full = S.anchored_state(None, m_h, anchor)
    low = (big_mt, full)
    c_light = float(S._float_inputs()["c"])
    pub_c, pub_total, pub_inputs, pub_mt = read_published()
    checks = []

    rows = S._parallel_map(lambda i: predict_tb(low, m_dm, steps, TB_GRID[i], SC.M_G_LHC / 2, 1e7, 16), len(TB_GRID))
    out = ["A second test of the edge principle: the split-SUSY gluino (registered in the docstring before computing)",
           "spectrum: wino + Higgsinos at M_DM = %.0f GeV, colour-triplet Higgs at M_GUT, measured m_h and M_t" % m_dm,
           "",
           "G1  WHAT THE EDGE ADDS: tan beta free, M_S from the matching at each tan beta, M_g from unification",
           "  tan beta   M_S (GeV)    M_g (TeV)   tau (s, N=1)   c tau (m)   class"]
    for tb, r in zip(TB_GRID, rows):
        if not r:
            out.append("  %8.1f   no solution with M_g between %.1f TeV and %.0f TeV" % (tb, SC.M_G_LHC / 2e3, 1e7 / 1e3))
            continue
        tau = lifetime_s(r["M_S"], r["M_g"])
        out.append("  %8.1f  %10.3e  %10.2f  %13.2e  %10.2e   %s%s" % (
            tb, r["M_S"], r["M_g"] / 1e3, tau, c_light * tau, ctau_class(c_light * tau), "   <- the edge" if tb == 1 else ""))
    edge = rows[0]
    ok = [(tb, r) for tb, r in zip(TB_GRID, rows) if r]
    if edge:
        spread = max(r["M_g"] for _, r in ok) - min(r["M_g"] for _, r in ok)
        out.append("  M_g over the grid: %.2f to %.2f TeV; spread %.2f TeV against the edge row's error %.2f TeV: %s" % (
            min(r["M_g"] for _, r in ok) / 1e3, max(r["M_g"] for _, r in ok) / 1e3, spread / 1e3, pub_total,
            "the gluino mass is a prediction of the edge" if spread / 1e3 > pub_total else
            "unification fixes it with or without the edge"))
        lightest = min(ok, key=lambda p: p[1]["M_g"])[0]
        out.append("  the lightest gluino on the grid is at tan beta = %.1f" % lightest)

    out += ["", "G2  THE EDGE'S OWN OBSERVABLE: the gluino lifetime (hep-ph/0506214 eq. 63, N from %.2f to %.0f)" % N_BAND]
    if edge:
        taus = [lifetime_s(edge["M_S"], edge["M_g"], n) for n in N_BAND]
        classes = {ctau_class(c_light * t) for t in taus}
        out.append("  at the edge: tau = %.2e to %.2e s, c tau = %.2e to %.2e m: %s" % (
            taus[0], taus[1], c_light * taus[0], c_light * taus[1], " / ".join(sorted(classes))))
        stable = classes == {"detector-stable"}
        out.append("  registered prediction (detector-stable for every N): %s" % ("holds" if stable else "FAILS"))
        out.append("  nucleosynthesis (tau < %.0f s): %s" % (TAU_BBN_S, "ok" if max(taus) < TAU_BBN_S else "FAIL"))
        others = sorted({ctau_class(c_light * lifetime_s(r["M_S"], r["M_g"])) for tb, r in ok if tb != 1})
        out.append("  without the edge (tan beta > 1 on the grid, N = 1): %s" % (", ".join(others) or "no rows"))

    out += ["", "G3  THE LHC (long-lived R-hadrons, M_g > %.1f TeV, arXiv:2502.06694)" % (SC.M_G_LHC / 1e3)]
    pull = (pub_c - SC.M_G_LHC / 1e3) / pub_total
    p_below = 0.5 * math.erfc(pull / math.sqrt(2))
    verdict = "excluded" if pull < -3 else ("under pressure" if p_below > 0.5 else "allowed")
    out.append("  edge row: M_g = %.2f +- %.2f TeV; pull above the limit %+.2f sigma; probability below the limit %.2f: %s"
               % (pub_c, pub_total, pull, p_below, verdict))
    if ok:
        above = sum(1 for _, r in ok if r["M_g"] > SC.M_G_LHC)
        out.append("  without the edge: %d of %d grid rows lie above the limit (central values)" % (above, len(ok)))

    out += ["", "G4  INDEPENDENCE FROM THE TOP MASS"]
    if len(pub_mt) == 2:
        d_mt = abs(pub_mt[0] - pub_mt[1]) / 2
        share = d_mt / pub_total
        out.append("  M_t +-1 sigma moves M_g by +-%.3f TeV, %.0f%% of the total error %.2f TeV: %s" % (
            d_mt, 100 * share, pub_total, "independent" if share < SHARE_INDEPENDENT else "NOT independent"))

    out += ["", "CHECKS"]
    if edge:
        checks.append(("the tan beta = 1 row reproduces split_susy_resistance.txt's central M_g (%.3f against %.2f TeV)"
                       % (edge["M_g"] / 1e3, pub_c), abs(edge["M_g"] / 1e3 - pub_c) < 0.01))
        r1 = SR.r_scale(low, m_dm, edge["M_g"], steps)
        checks.append(("r_scale_tb at tan beta = 1 equals split_susy_resistance.r_scale",
                       abs(math.log(r1 / edge["M_S"])) < 10 * SR.TOL))
        checks.append(("at the solution unification's M_S equals the matching scale",
                       abs(math.log(edge["M_S_unif"] / edge["M_S"])) < 100 * SR.TOL))
    else:
        checks.append(("the tan beta = 1 row has a solution", False))
    ms = [r["M_S"] for _, r in ok]
    checks.append(("M_S falls as tan beta grows (a larger matching lambda is met lower)",
                   all(a > b for a, b in zip(ms, ms[1:]))))
    checks.append(("the lifetime formula returns 4 s at its reference point", abs(lifetime_s(MS_REF_GEV, MG_REF_GEV) - TAU_REF_S) < 1e-12))
    for name, good in checks:
        out.append("  [%s] %s" % ("ok" if good else "FAIL", name))
    out.append("  %d/%d checks pass" % (sum(g for _, g in checks), len(checks)))
    out.append("Elapsed: %.0f s" % (time.time() - t0))
    return "\n".join(out)


if __name__ == "__main__":
    print(report())
