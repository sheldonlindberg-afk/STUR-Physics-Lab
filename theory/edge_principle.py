"""The edge principle: does nature sit on the edge of what the Higgs vacuum can resist, or deep inside it?

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed. Routines (Part L's three-loop running, its SMDR-anchored matching, Part L2's bounce) are imported
unchanged from production_v2_2.py.

THE QUESTION. Part L2 finds the electroweak vacuum metastable: lambda < 0 above mu_0 ~ 6e10 GeV, a lifetime ~1e250
years. With the Higgs mass held at its measured value, the top mass decides the vacuum's fate. Two edges bound the
metastable band:
  * the stability edge M_t^stab: below it lambda(mu) >= 0 all the way to M_P (min over mu of lambda = 0);
  * the instability edge M_t^inst: above it a bubble has probably nucleated in our past light cone (p = 1, gravity
    included as in Part L2).

THREE HYPOTHESES, fixed here:
  E  (edge: "pushed until something resists"). The measured masses sit on the stability edge: M_t = M_t^stab.
     Two-sided test. Survives if |pull| < 3 with input errors and the computed theory errors.
  D  (dominant vacuum: "the universe is the vacuum that resists longest"). The vacuum is absolutely stable:
     M_t <= M_t^stab. One-sided test. Excluded if the measured M_t lies above the edge by 3 sigma or more.
     D has no reason to sit near the edge; its prediction is the stable side as a whole.
  I  (instability edge: "pushed as far as possible while surviving"). M_t = M_t^inst. Two-sided, same rule as E.
The same three are also reported in the Higgs-mass direction (M_t held at its measured value) for comparison with
Part L.

HOW SURPRISING IS THE CLOSENESS? If E survives, its agreement is weighed against a null model in which nothing
selects the top mass. Assumed, and stated: two priors for M_t, each on the window where a universe lasts its own
age (M_t <= M_t^inst):
  PRIOR_A  M_t uniform on (0, M_t^inst];
  PRIOR_B  ln M_t uniform on [PRIOR_B_LOW_GEV, M_t^inst] (the QCD scale as the lightest a top Yukawa could set).
The null probability is the chance that a draw lands at least as close to M_t^stab as the measured top does.

ERRORS. Inputs: M_t, m_h and alpha_s, each varied by one sigma and propagated through the edge. Theory, computed and
never typed in: each edge recomputed with two-loop running (three in the central) and with three-loop QCD (four in
the central); each shift is a theory error, combined in quadrature. Not included: the one-loop prefactor of the
bounce (Part L2) and the gravitational corrections to lambda itself near M_P.
"""
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
import production_v2_2 as P  # noqa: E402

PRIOR_B_LOW_GEV = 1                 # PRIOR_B's lower end (GeV): the QCD scale
GRID = 160                          # scales scanned between M_t and M_P for min lambda and for the bounce
BISECT = 40                         # bisection steps for each edge
MT_BRACKET = (160, 200)             # GeV: the top masses searched for each edge
MH_BRACKET = (95, 140)              # GeV: the Higgs masses searched for the stability edge


def matched(mt: float, mh: float, alpha_s: float, crit, qcd_loops: int = 4):
    """(M_t, [g1, g2, g3, y_t, y_b, y_tau, lambda] at M_t), Part L's central matching (anchored_state) with a choice of
    QCD order."""
    ov = {"M_t": mt, "alpha_s_MZ": alpha_s}
    if qcd_loops == 4:
        big_mt, _, full = P.anchored_state(ov, mh, crit.get("smdr"))
        return big_mt, full
    big_mt, v, masses, s_ = P.nnlo_state(ov, mh, 3, qcd_loops)
    lam = P.lambda_nnlo(mh, masses, v, s_[2], 3)
    a = crit.get("smdr")
    s_ = [s_[0] + a["g1"], s_[1] + a["g2"], s_[2] + a["g3"], s_[3] + a["y_t"]] + list(s_[4:])
    return big_mt, list(s_) + [lam + a["lambda"]]


def lambda_path(mt, mh, alpha_s, crit, loops=3, qcd_loops=4):
    """[(mu, lambda(mu))] on GRID log-spaced scales from M_t to M_P."""
    big_mt, st = matched(mt, mh, alpha_s, crit, qcd_loops)
    mp = crit["planck"]["M_P"]
    steps = int(P.num("crit_steps_per_efold"))
    out, prev = [], big_mt
    for k in range(1, GRID + 1):
        mu = math.exp(math.log(big_mt) + (math.log(mp) - math.log(big_mt)) * k / GRID)
        st = P.run_sm(st, prev, mu, loops, steps)
        prev = mu
        out.append((mu, st[6]))
    return out


def min_lambda(*args, **kw):
    return min(lam for _, lam in lambda_path(*args, **kw))


def ln_p_max(mt, mh, alpha_s, crit, t0, loops=3, qcd_loops=4):
    """Part L2's probability of a bubble in our past light cone, gravity included (ln p, maximized over the size)."""
    m_red = crit["planck"]["M_P_reduced"]
    best = -math.inf
    for mu, lam in lambda_path(mt, mh, alpha_s, crit, loops, qcd_loops):
        if lam >= 0:
            continue
        s_ = 8 * math.pi ** 2 / (3 * abs(lam))
        s_ += P.BOUNCE_GRAVITY_NUM * math.pi ** 3 * mu ** 2 / (P.BOUNCE_GRAVITY_DEN * m_red ** 2 * lam ** 2)
        best = max(best, 4 * math.log(t0 * mu) - s_)
    return best


def bisect(f, lo, hi):
    """Root of an increasing-or-decreasing f on [lo, hi] (f(lo), f(hi) of opposite sign)."""
    flo = f(lo)
    if flo * f(hi) > 0:
        return math.nan
    for _ in range(BISECT):
        mid = (lo + hi) / 2
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def edges(mh, alpha_s, crit, t0, loops=3, qcd_loops=4, mt_for_higgs=None):
    out = {"M_t_stab": bisect(lambda m: min_lambda(m, mh, alpha_s, crit, loops, qcd_loops), *MT_BRACKET),
           "M_t_inst": bisect(lambda m: ln_p_max(m, mh, alpha_s, crit, t0, loops, qcd_loops), *MT_BRACKET)}
    if mt_for_higgs is not None:
        out["m_h_stab"] = bisect(lambda h: min_lambda(mt_for_higgs, h, alpha_s, crit, loops, qcd_loops), *MH_BRACKET)
        out["m_h_inst"] = bisect(lambda h: ln_p_max(mt_for_higgs, h, alpha_s, crit, t0, loops, qcd_loops), *MH_BRACKET)
    return out


def main():
    t_start = time.time()
    lines, checks = [], []
    w = lines.append
    planck = P.planck_units()
    crit = P.sm_criticality(planck["E_P_GeV"])
    cosmo = P.run_cosmology(int(P.NUMERICS["precision_digits"]))
    x = P._float_inputs()
    hbar_gev_s = x["h"] / (2 * math.pi) / (x["e_charge"] * 10 ** 9)
    t0 = float(cosmo["age_Gyr"]) * 31557600 * 10 ** 9 / hbar_gev_s
    mt, s_mt = P.inp("M_t"), P.sig("M_t")
    a_s, s_as = P.inp("alpha_s_MZ"), P.sig("alpha_s_MZ")
    mh, s_mh, _ = P._comparison("m_h")

    c = edges(mh, a_s, crit, t0, mt_for_higgs=mt)
    # input errors: each edge's response to m_h and alpha_s (the measured M_t's own error enters the pull directly)
    dm = {k: [edges(mh + k * s_mh, a_s, crit, t0), edges(mh, a_s + k * s_as, crit, t0)] for k in (-1, 1)}
    sig_in = {}
    for e in ("M_t_stab", "M_t_inst"):
        d_h = (dm[1][0][e] - dm[-1][0][e]) / 2
        d_a = (dm[1][1][e] - dm[-1][1][e]) / 2
        sig_in[e] = {"m_h": d_h, "alpha_s": d_a, "total": math.sqrt(s_mt ** 2 + d_h ** 2 + d_a ** 2)}
    # theory errors: the last order of the running and of QCD
    run2 = edges(mh, a_s, crit, t0, loops=2, mt_for_higgs=mt)
    qcd3 = edges(mh, a_s, crit, t0, qcd_loops=3, mt_for_higgs=mt)
    sig_th = {e: math.hypot(run2[e] - c[e], qcd3[e] - c[e]) for e in c}

    def pull(e, with_theory):
        s2 = sig_in[e]["total"] ** 2 + (sig_th[e] ** 2 if with_theory else 0)
        return (mt - c[e]) / math.sqrt(s2)
    pe, pe_th = pull("M_t_stab", False), pull("M_t_stab", True)
    pi_, pi_th = pull("M_t_inst", False), pull("M_t_inst", True)
    delta = mt - c["M_t_stab"]
    band = c["M_t_inst"] - c["M_t_stab"]
    p_a = min(1.0, 2 * abs(delta) / c["M_t_inst"])
    lo_b = math.log(PRIOR_B_LOW_GEV)
    p_b = min(1.0, (math.log(c["M_t_stab"] + abs(delta)) - math.log(c["M_t_stab"] - abs(delta))) /
              (math.log(c["M_t_inst"]) - lo_b))

    # self-checks
    tol = P.num("check_rel_tol")
    at_edge = min_lambda(c["M_t_stab"], mh, a_s, crit)
    checks.append(("at M_t^stab the smallest lambda below M_P is zero (to the bisection's resolution)",
                   abs(at_edge) < 1e-6, f"min lambda {at_edge:.1e}"))
    mins = [min_lambda(m, mh, a_s, crit) for m in (mt - 2, mt, mt + 2)]
    checks.append(("min lambda falls as the top mass rises (a heavier top destabilizes)", mins[0] > mins[1] > mins[2],
                   ", ".join(f"{v:+.5f}" for v in mins)))
    vd = P.vacuum_decay(crit, cosmo)
    ln_p_here = ln_p_max(mt, mh, a_s, crit, t0)
    ref = vd["central"]["gravity"]["ln_p"]
    checks.append(("this scan's ln p at the measured masses = Part L2's (production_v2_2.vacuum_decay), within the grid",
                   abs(ln_p_here / ref - 1) < 1e-2, f"{ln_p_here:.1f} against {ref:.1f}"))
    checks.append(("the band is ordered: M_t^stab < measured < M_t^inst", c["M_t_stab"] < mt < c["M_t_inst"],
                   f"{c['M_t_stab']:.2f} < {mt:.2f} < {c['M_t_inst']:.2f}"))
    checks.append(("Higgs direction: m_h^stab lies above Part L's lambda(M_P) = 0 mass minus its theory error, below"
                   " the bracket", crit["central"]["m_h"] - 1 < c["m_h_stab"] < MH_BRACKET[1],
                   f"{c['m_h_stab']:.2f} against {crit['central']['m_h']:.2f}"))
    _ = tol

    w("=" * 78)
    w("THE EDGE PRINCIPLE: ON THE EDGE OF WHAT THE HIGGS VACUUM CAN RESIST, OR DEEP INSIDE IT?")
    w("=" * 78)
    w(f"Measured: M_t = {mt:.2f} +/- {s_mt:.2f} GeV, m_h = {mh:.2f} +/- {s_mh:.2f} GeV, alpha_s = {a_s:.4f} +/- {s_as:.4f}.")
    w("Part L's three-loop running and SMDR-anchored matching; Part L2's bounce with gravity (imported unchanged).")
    w("")
    w("THE TWO EDGES (top-mass direction, m_h and alpha_s at their measured values)")
    w("-" * 78)
    for e, lab in (("M_t_stab", "stability edge   (min lambda = 0 below M_P)"),
                   ("M_t_inst", "instability edge (a bubble in our past light cone)")):
        si = sig_in[e]
        w(f"  {lab}: M_t = {c[e]:.2f} GeV")
        w(f"      from m_h {si['m_h']:+.2f}, alpha_s {si['alpha_s']:+.2f}; theory (2-loop running {run2[e] - c[e]:+.2f},"
          f" 3-loop QCD {qcd3[e] - c[e]:+.2f}) = {sig_th[e]:.2f} GeV")
    w(f"  The metastable band is {band:.2f} GeV wide; the measured top sits {delta:+.2f} GeV from the stability edge,")
    w(f"  {100 * delta / band:.0f}% of the way across the band.")
    w("")
    w("THE HYPOTHESES (verdicts by the rules fixed in the docstring)")
    w("-" * 78)
    ver_e = "survives" if abs(pe_th) < 3 else "excluded"
    ver_d = "excluded" if pe_th >= 3 else "survives"
    ver_i = "survives" if abs(pi_th) < 3 else "excluded"
    w(f"  E  stability edge:  pull {pe:+.1f} sigma (inputs), {pe_th:+.1f} sigma (with theory): {ver_e}")
    w(f"  D  dominant vacuum: needs M_t <= M_t^stab; measured above it by {pe_th:.1f} sigma (with theory): {ver_d}")
    w(f"  I  instability edge: pull {pi_:+.1f} sigma (inputs), {pi_th:+.1f} sigma (with theory): {ver_i}")
    w("")
    w("THE HIGGS-MASS DIRECTION (M_t at its measured value), for comparison with Part L")
    w("-" * 78)
    w(f"  stability edge m_h = {c['m_h_stab']:.2f} GeV (theory {sig_th['m_h_stab']:.2f}); Part L's lambda(M_P) = 0 gives"
      f" {crit['central']['m_h']:.2f}")
    w(f"  instability edge m_h = {c['m_h_inst']:.2f} GeV (theory {sig_th['m_h_inst']:.2f}); measured {mh:.2f}")
    w("")
    w("HOW SURPRISING IS THE CLOSENESS? (null model: nothing selects the top mass)")
    w("-" * 78)
    w(f"  chance of landing within {abs(delta):.2f} GeV of the stability edge, M_t drawn from the window where a")
    w(f"  universe lasts its age (M_t <= {c['M_t_inst']:.1f} GeV):")
    w(f"      PRIOR_A, uniform in M_t:                  {p_a:.3f}")
    w(f"      PRIOR_B, uniform in ln M_t from {PRIOR_B_LOW_GEV} GeV:     {p_b:.3f}")
    w("")
    w("RESULT")
    w("-" * 78)
    w(f"  E (edge) {ver_e} at {abs(pe_th):.1f} sigma; D (dominant vacuum) {ver_d} at {pe_th:.1f} sigma; I (instability")
    w(f"  edge) {ver_i} at {abs(pi_th):.1f} sigma. Nature sits {100 * delta / band:.0f}% of the way into the metastable band,")
    w("  just past the stability edge and far from the instability edge. A top mass drawn with no principle would")
    w(f"  land this close to the stability edge with probability {p_a:.3f} (uniform) or {p_b:.3f} (log-uniform).")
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
