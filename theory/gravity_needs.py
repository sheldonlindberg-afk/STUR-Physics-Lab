"""What gravity needs: the gravitational strengths the measured top and Higgs require, and whether they hang together.

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed. The Standard Model below M_P is production_v2_2.py's; the trans-Planckian system is
theory/gravity_top.py's, extended by the Higgs quartic.

WHY. theory/gravity_top.py put the top and bottom Yukawas both at interacting fixed points (the branch with no free
gravitational strength) and found M_t = 182 GeV. The published 171 GeV (Eichhorn and Held, arXiv:1707.01107) is on the
other branch: the bottom Yukawa is asymptotically free (its value at M_P is free and set by m_b), the top sits at an
interacting fixed point, and the gravitational strength f_y on the Yukawas is a free parameter. There the top is not
predicted until quantum gravity computes f_y. This file reverses the question and asks what the measurements demand.

HYPOTHESIS AS2, fixed here. Above mu_tr = M_P: one-loop (g1, g2, g3, y_t, lambda) with -f_g g, -f_y y_t and
+f_lambda lambda (corrected after the first run: the registered text had -f_lambda lambda, which contradicts its
  own rule that f_lambda > 0 means lambda irrelevant; the rule is kept, the formula fixed); f_g from the hypercharge fixed point at its measured-run value (as in gravity_top.py); the bottom and
tau Yukawas are below 0.006 at M_P and are left out of the trans-Planckian running of y_t and lambda (stated).
  Q1  TOP. f_y such that the critical trajectory's y_t(M_P) equals the value the measured top reaches. Error from
      M_t +- 1 sigma. Reported with its sign and size.
  Q2  BOTTOM. At that f_y, the bottom Yukawa's linear coefficient at the UV fixed point,
          c_b = (3/2 y_t*^2 - 5/12 g'^2 + y_tau^2)/16 pi^2 - f_y.
      A nonzero bottom mass needs y_b = 0 to be UV-attractive (c_b < 0; y_b relevant, its value at M_P free). Verdict
      rule: "bottom allowed" if c_b < 0, otherwise "the measured top forbids a bottom mass (one loop)".
  Q3  HIGGS. f_lambda such that the critical trajectory's lambda(M_P) equals the value the measured Higgs and top
      reach (lambda_SM(M_P)). Verdict rule: if a solution with f_lambda > 0 exists (lambda irrelevant, the case explicit
      gravity computations favour per arXiv:0912.0208), the measured Higgs is reachable as a prediction of gravity at
      that strength; if not, the measured Higgs needs lambda relevant (f_lambda <= 0) and gravity predicts no Higgs mass.
  The limit f_lambda -> infinity is lambda(M_P) = 0, Part L's critical Higgs mass, reported for reference.
Not included, and stated: trans-Planckian running beyond one loop, any running of the f's, matching at M_P; whether
one gravitational fixed point gives the f_y and f_lambda found here is a question for quantum gravity, not this file.
    python3 theory/gravity_needs.py > results/theory/gravity_needs.txt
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
import gravity_top as GT  # noqa: E402

K16 = GT.K16
FY_HI = 0.05                 # upper end of the f_y search; the lower end keeps y_t*^2 > 0 (computed in main)
FL_RANGE = (1e-5, 1.0)


def rhs_all(fg, fy, fl):
    gn2 = float(P.GUT_NORM)

    def rhs(v):
        g1, g2, g3, yt, lam = v
        gp2 = gn2 * g1 ** 2
        by = yt * (9 / 2 * yt ** 2 - 8 * g3 ** 2 - 9 / 4 * g2 ** 2 - 17 / 12 * gp2) / K16 - fy * yt
        bl = (24 * lam ** 2 - 3 * lam * (3 * g2 ** 2 + gp2) + 12 * lam * yt ** 2 - 6 * yt ** 4
              + 3 / 8 * (2 * g2 ** 4 + (g2 ** 2 + gp2) ** 2)) / K16 + fl * lam
        return [GT.B1 * g1 ** 3 / K16 - fg * g1, GT.B2 * g2 ** 3 / K16 - fg * g2, GT.B3 * g3 ** 3 / K16 - fg * g3, by, bl]
    return rhs


def uv_point(g, fy, fl):
    """(y_t*, lambda*) at the UV end: y_t's interacting fixed point and lambda's IR-attractive root, or None."""
    gp2 = float(P.GUT_NORM) * g[0] ** 2
    yt2 = 2 / 9 * (K16 * fy + 8 * g[2] ** 2 + 9 / 4 * g[1] ** 2 + 17 / 12 * gp2)
    if yt2 <= 0:
        return None
    yt = math.sqrt(yt2)
    a = 24.0
    b = -3 * (3 * g[1] ** 2 + gp2) + 12 * yt2 + K16 * fl
    c = -6 * yt2 ** 2 + 3 / 8 * (2 * g[1] ** 4 + (g[1] ** 2 + gp2) ** 2)
    disc = b * b - 4 * a * c
    if disc < 0:
        return None
    roots = [(-b + s * math.sqrt(disc)) / (2 * a) for s in (1, -1)]
    good = [r for r in roots if (2 * a * r + b) > 0]      # d(beta)/d(lambda) > 0: attractive towards the IR
    return (yt, good[0]) if good else None


def critical(g_tr, fy, fl, efolds=GT.UV_EFOLDS, kick=1.0):
    """(y_t, lambda) at M_P on the critical trajectory, or None."""
    fg = GT.B1 * g_tr[0] ** 2 / K16
    n = int(efolds / GT.UV_STEP)
    rhs = rhs_all(fg, fy, fl)
    up = lambda v: rhs(v + [0.0, 0.0])[:3]
    g_uv = GT.rk4(up, list(g_tr), GT.UV_STEP, n)
    p = uv_point(g_uv, fy, fl)
    if not p:
        return None
    v = GT.rk4(rhs, g_uv + [p[0] * kick, p[1] * kick if p[1] else kick - 1], -GT.UV_STEP, n)
    return v[3], v[4], p


def solve(f, target, lo, hi):
    """x in [lo, hi] with f(x) = target for monotonic f (None outside the range or where f fails)."""
    flo, fhi = f(lo), f(hi)
    if flo is None or fhi is None or (flo - target) * (fhi - target) > 0:
        return None
    for _ in range(E.BISECT + 10):
        mid = (lo + hi) / 2
        fm = f(mid)
        if fm is None:
            return None
        if (fm - target) * (flo - target) > 0:
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def main():
    t0 = time.time()
    lines, checks = [], []
    w = lines.append
    planck = P.planck_units()
    crit = P.sm_criticality(planck["E_P_GeV"])
    m_p = crit["planck"]["M_P"]
    mt, s_mt = P.inp("M_t"), P.sig("M_t")
    mh, _, _ = P._comparison("m_h")

    def needs(mt_):
        st = GT.sm_at(mt_, mh, None, crit, m_p)
        g_tr, yt_tr, ytau, lam_tr = st[:3], st[3], st[5], st[6]
        fy_lo = -(17 / 12) * float(P.GUT_NORM) * g_tr[0] ** 2 / K16 * 0.999
        fy = solve(lambda x: (critical(g_tr, x, 1.0) or (None,))[0], yt_tr, fy_lo, FY_HI)
        out = {"g": g_tr, "yt": yt_tr, "lam": lam_tr, "ytau": ytau, "fy": fy}
        if fy is None:
            return out
        fl = solve(lambda x: (critical(g_tr, fy, x) or (None, None))[1], lam_tr, *FL_RANGE)
        out["fl"] = fl
        g_uv = GT.rk4(lambda v: rhs_all(GT.B1 * g_tr[0] ** 2 / K16, fy, 1.0)(v + [0.0, 0.0])[:3], list(g_tr), GT.UV_STEP,
                      int(GT.UV_EFOLDS / GT.UV_STEP))
        yt_star = uv_point(g_uv, fy, 1.0)[0]
        gp2_uv = float(P.GUT_NORM) * g_uv[0] ** 2
        out["c_b"] = (3 / 2 * yt_star ** 2 - 5 / 12 * gp2_uv + ytau ** 2) / K16 - fy
        out["yt_star"] = yt_star
        out["lam_inf"] = (critical(g_tr, fy, FL_RANGE[1]) or (None, None))[1]
        return out

    res = P._parallel_map(lambda i: needs((mt, mt + s_mt, mt - s_mt)[i]), 3)
    c, up, dn = res
    w("=" * 78)
    w("WHAT GRAVITY NEEDS: THE STRENGTHS THE MEASURED TOP AND HIGGS REQUIRE (asymptotic safety, one loop above M_P)")
    w("=" * 78)
    w("Sign of the quartic's gravity term corrected after the first run (+f_lambda lambda, f_lambda > 0 = irrelevant, as")
    w("the registered rule states; the registered formula had the opposite sign). Q1 and Q2 do not involve it.")
    w(f"Measured: M_t = {mt:.2f} +/- {s_mt:.2f} GeV, m_h = {mh:.2f} GeV. At M_P they reach y_t = {c['yt']:.4f},"
      f" lambda = {c['lam']:+.5f}.")
    w("")
    w("Q1  TOP: the gravitational strength on the Yukawas")
    w("-" * 78)
    if c["fy"] is None:
        w(f"  no f_y up to {FY_HI} puts the critical y_t(M_P) at the measured value")
        verdict_b, verdict_h = "not reached", "not reached"
    else:
        e = (abs(up["fy"] - dn["fy"]) / 2) if (up.get("fy") is not None and dn.get("fy") is not None) else math.nan
        w(f"  f_y = {c['fy']:+.6f} +- {e:.6f} (from M_t +- 1 sigma); the top's UV fixed point y_t* = {c['yt_star']:.4f}")
        w(f"  for comparison, the branch with both quarks at fixed points (theory/gravity_top.py) needs no f_y and gives"
          f" 182 GeV")
        w("")
        w("Q2  BOTTOM: can the bottom have a mass at this f_y?")
        w("-" * 78)
        verdict_b = "bottom allowed" if c["c_b"] < 0 else "the measured top forbids a bottom mass (one loop)"
        w(f"  c_b = {c['c_b']:+.2e} ({'< 0: y_b = 0 is UV-attractive, y_b(M_P) free' if c['c_b'] < 0 else '>= 0: y_b = 0 attracts towards the IR, y_b(M_P) = 0'}):"
          f" {verdict_b}")
        w("")
        w("Q3  HIGGS: the gravitational strength on the quartic")
        w("-" * 78)
        if c.get("fl") is not None:
            verdict_h = "the measured Higgs is reachable with lambda irrelevant"
            w(f"  f_lambda = {c['fl']:.5f} puts the critical lambda(M_P) at {c['lam']:+.5f}: {verdict_h}")
            w(f"  (M_t +1 sigma: f_lambda = {up.get('fl') if up.get('fl') is None else format(up['fl'], '.5f')};"
              f" -1 sigma: {dn.get('fl') if dn.get('fl') is None else format(dn['fl'], '.5f')})")
        else:
            verdict_h = "the measured Higgs needs lambda relevant: gravity predicts no Higgs mass"
            w(f"  no f_lambda in {FL_RANGE} gives lambda(M_P) = {c['lam']:+.5f} on the critical trajectory: {verdict_h}")
        w(f"  f_lambda -> {FL_RANGE[1]:.0f}: lambda(M_P) = {c['lam_inf']:+.5f} (the limit lambda* -> 0, Part L's"
          f" {crit['central']['m_h']:.2f} GeV)")

        g_tr = c["g"]
        a = critical(g_tr, c["fy"], c.get("fl") or 1.0)
        b = critical(g_tr, c["fy"], c.get("fl") or 1.0, kick=1.1)
        cc = critical(g_tr, c["fy"], c.get("fl") or 1.0, efolds=GT.UV_EFOLDS * 3 // 2)
        checks.append(("the trajectory is critical: a 10% UV kick and a longer UV run leave y_t and lambda at M_P unchanged",
                       abs(a[0] - b[0]) < 1e-5 and abs(a[0] - cc[0]) < 1e-5 and abs(a[1] - b[1]) < 1e-5 and abs(a[1] - cc[1]) < 1e-5,
                       f"y_t {a[0]:.6f}/{b[0]:.6f}/{cc[0]:.6f}, lambda {a[1]:+.6f}/{b[1]:+.6f}/{cc[1]:+.6f}"))
        checks.append(("at f_y the critical y_t(M_P) equals the measured-run value", abs(a[0] - c["yt"]) < 1e-6,
                       f"{a[0]:.6f} against {c['yt']:.6f}"))
        g_uv = GT.rk4(lambda v: rhs_all(GT.B1 * g_tr[0] ** 2 / K16, c["fy"], 0.0)(v + [0.0, 0.0])[:3], list(g_tr),
                      GT.UV_STEP, int(GT.UV_EFOLDS / GT.UV_STEP))
        fl_ = c.get("fl") or 1.0
        p_ = uv_point(g_uv, c["fy"], fl_)
        r_ = rhs_all(GT.B1 * g_tr[0] ** 2 / K16, c["fy"], fl_)(g_uv + [p_[0], p_[1]])
        checks.append(("the UV point is a fixed point: y_t's and lambda's betas vanish there", abs(r_[3]) < 1e-12 and abs(r_[4]) < 1e-12,
                       f"{r_[3]:.1e}, {r_[4]:.1e}"))
    w("")
    w("RESULT")
    w("-" * 78)
    w(f"  Q2: {verdict_b}. Q3: {verdict_h}.")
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
