"""Spacetime's resistance fixes the top: the top and Higgs masses from asymptotically safe gravity plus the edge.

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed. The Standard Model below the Planck scale is production_v2_2.py's (Part L's three-loop running and
SMDR-anchored matching), imported unchanged.

WHY. theory/double_edge.py found that the edge fixes one number, not two. A second condition has to come from
elsewhere. Above the Planck scale, quantum gravity adds to every running coupling a term proportional to the coupling
itself: beta_g -> beta_g - f_g g for the gauge couplings, beta_y -> beta_y - f_y y for the Yukawas, the same f for
every field because gravity is blind to flavour and charge (asymptotic safety; Eichhorn and Held, arXiv:1707.01107 and
arXiv:1803.04027). Gravity resists the couplings' running and can stop it: the top and bottom Yukawas then sit at
fixed points, and because top and bottom differ only in hypercharge, the one-loop fixed-point equations give
    y_t^2 - y_b^2 = g'^2 / 3
whatever f_y is (subtract the two equations; the gluon, W and gravity terms cancel). The Higgs quartic is driven to
zero at the Planck scale (Shaposhnikov and Wetterich, arXiv:0912.0208): that is the edge, at M_P.

HYPOTHESIS AS, fixed here.
  Above mu_tr = M_P: one-loop running of (g1, g2, g3, y_t, y_b) plus -f_g g and -f_y y, y_tau held at its Standard Model
  value at mu_tr (its effect on y_t is below 1e-4). f_g is set so that the hypercharge coupling sits at its fixed
  point with the value the measured couplings reach at mu_tr (g_Y is an input, not a prediction, here). f_y is set so
  that y_b(mu_tr) equals the value the measured bottom mass reaches. The trajectory is the critical one: started at
  the fixed point UV_EFOLDS above mu_tr (where g2, g3 have run to near zero) and integrated down; the top Yukawa
  along it is the prediction y_t(mu_tr).
  Below mu_tr: the Standard Model. M_t is the pole mass whose y_t reaches that value at mu_tr; m_h is the Higgs mass
  with lambda(mu_tr) = 0 at that top (iterated together, since y_t's running depends weakly on m_h).
  Inputs: the gauge couplings and the bottom mass. Neither the top nor the Higgs mass is an input.
  Errors: alpha_s and m_b propagated; theory from the transition scale (M_P against the reduced M_P = M_P/sqrt(8 pi)),
  and the Standard Model's last order (two-loop running against three) below it.
Verdict rules: pull_t = (M_t,meas - M_t^AS) / sigma_t with sigma_t the measured, input and theory errors in quadrature;
pull_h likewise for m_h, with the predicted top's error carried into it. AS's top survives if |pull_t| < 3; the Higgs
if |pull_h| < 3; the hypothesis (gravity + the edge at M_P) survives if both do.
Not included, and stated: the trans-Planckian running beyond one loop, any running of f_g and f_y, threshold effects
at mu_tr. These are the scheme's real uncertainties and are not given a number; the transition-scale variation is
the proxy.
    python3 theory/gravity_top.py > results/theory/gravity_top.txt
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

K16 = 16 * math.pi ** 2
B1, B2, B3 = 41 / 10, -19 / 6, -7.0        # one-loop SM gauge coefficients (g1 GUT-normalized)
UV_EFOLDS = 3000                             # how far above mu_tr the critical trajectory starts
UV_STEP = 0.5                                # RK4 step in ln mu above mu_tr
MT_BRACKET = (120.0, 220.0)
MH_BRACKET = (40.0, 220.0)


def as_rhs(fg, fy, ytau):
    gn = math.sqrt(float(P.GUT_NORM))

    def rhs(v):
        g1, g2, g3, yt, yb = v
        gp2 = (gn * g1) ** 2
        common = ytau ** 2 - 8 * g3 ** 2 - 9 / 4 * g2 ** 2
        return [B1 * g1 ** 3 / K16 - fg * g1, B2 * g2 ** 3 / K16 - fg * g2, B3 * g3 ** 3 / K16 - fg * g3,
                yt * (9 / 2 * yt ** 2 + 3 / 2 * yb ** 2 + common - 17 / 12 * gp2) / K16 - fy * yt,
                yb * (3 / 2 * yt ** 2 + 9 / 2 * yb ** 2 + common - 5 / 12 * gp2) / K16 - fy * yb]
    return rhs


def rk4(rhs, v, h, n):
    for _ in range(n):
        k1 = rhs(v)
        k2 = rhs([a + h / 2 * b for a, b in zip(v, k1)])
        k3 = rhs([a + h / 2 * b for a, b in zip(v, k2)])
        k4 = rhs([a + h * b for a, b in zip(v, k3)])
        v = [a + h / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(v, k1, k2, k3, k4)]
    return v


def fixed_yukawas(g, fy, ytau):
    """(y_t, y_b) at the one-loop fixed point for gauge couplings g (both nonzero), or None."""
    gp2 = float(P.GUT_NORM) * g[0] ** 2
    f = K16 * fy + 8 * g[2] ** 2 + 9 / 4 * g[1] ** 2 - ytau ** 2
    a_plus_b = f / 3 + 11 / 36 * gp2
    a_minus_b = gp2 / 3
    a, b = (a_plus_b + a_minus_b) / 2, (a_plus_b - a_minus_b) / 2
    return (math.sqrt(a), math.sqrt(b)) if b > 0 else None


def critical_yukawas(g_tr, fy, ytau, efolds=UV_EFOLDS, kick=1.0):
    """(y_t, y_b) at mu_tr on the critical trajectory: gauge couplings run up, Yukawas start at the fixed point (times
    kick, to test the attraction) and the whole system runs down."""
    fg = B1 * g_tr[0] ** 2 / K16
    n = int(efolds / UV_STEP)
    rhs = as_rhs(fg, fy, ytau)
    up = lambda v: rhs(v + [0.0, 0.0])[:3]
    g_uv = rk4(up, list(g_tr), UV_STEP, n)
    y0 = fixed_yukawas(g_uv, fy, ytau)
    if not y0:
        return None
    v = rk4(rhs, g_uv + [y0[0] * kick, y0[1] * kick], -UV_STEP, n)
    return v[3], v[4], v[:3]


def sm_at(mt, mh, over, crit, mu, loops=3):
    ov = dict(over or {}, M_t=mt)
    big_mt, _, st = P.anchored_state(ov, mh, crit.get("smdr"))
    try:
        return P.run_sm(st, big_mt, mu, loops, int(P.num("crit_steps_per_efold")))
    except OverflowError:          # a Landau pole below mu (very heavy top or Higgs): the couplings there are +infinity
        return [math.inf] * 7


def solve_fy(g_tr, yb_target, ytau):
    gp2 = float(P.GUT_NORM) * g_tr[0] ** 2
    lo, hi = gp2 / 12 / K16 * 1.001, 0.2
    yb = lambda fy: (critical_yukawas(g_tr, fy, ytau) or (0, 0))[1]
    for _ in range(E.BISECT):
        mid = (lo + hi) / 2
        if yb(mid) < yb_target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def predict(over, crit, mu_tr, loops=3):
    """(M_t, m_h, details): the iterated solution of the gravity condition on y_t and lambda(mu_tr) = 0."""
    mt, mh = P.inp("M_t"), P._comparison("m_h")[0]
    det = {}
    for it in range(4):
        st = sm_at(mt, mh, over, crit, mu_tr, loops)
        g_tr, yb_tr, ytau = st[:3], st[4], st[5]
        fy = solve_fy(g_tr, yb_tr, ytau)
        yt_pred, yb_got, _ = critical_yukawas(g_tr, fy, ytau)
        f = lambda m: sm_at(m, mh, over, crit, mu_tr, loops)[3] - yt_pred
        mt_new = E.bisect(f, *MT_BRACKET)
        g = lambda h: sm_at(mt_new, h, over, crit, mu_tr, loops)[6]
        mh_new = E.bisect(g, *MH_BRACKET)
        det = {"yt": yt_pred, "yb": yb_got, "yb_target": yb_tr, "fy": fy, "fg": B1 * g_tr[0] ** 2 / K16,
               "g": g_tr, "gp2": float(P.GUT_NORM) * g_tr[0] ** 2, "yt_meas": st[3] if it == 0 else det.get("yt_meas")}
        done = abs(mt_new - mt) < 1e-3 and abs(mh_new - mh) < 1e-3
        mt, mh = mt_new, mh_new
        if done:
            break
    return mt, mh, det


def main():
    t0 = time.time()
    lines, checks = [], []
    w = lines.append
    planck = P.planck_units()
    crit = P.sm_criticality(planck["E_P_GeV"])
    m_p = crit["planck"]["M_P"]
    m_red = m_p / math.sqrt(8 * math.pi)
    mt_meas, s_mt = P.inp("M_t"), P.sig("M_t")
    mh_meas, s_mh, _ = P._comparison("m_h")
    a_s, s_as = P.inp("alpha_s_MZ"), P.sig("alpha_s_MZ")
    m_b, s_mb = P.inp("m_b"), P.sig("m_b")

    jobs = [(None, m_p, 3), ({"alpha_s_MZ": a_s + s_as}, m_p, 3), ({"alpha_s_MZ": a_s - s_as}, m_p, 3),
            ({"m_b": m_b + s_mb}, m_p, 3), ({"m_b": m_b - s_mb}, m_p, 3), (None, m_red, 3), (None, m_p, 2)]
    res = P._parallel_map(lambda i: predict(jobs[i][0], crit, jobs[i][1], jobs[i][2]), len(jobs))
    (t, h, d), (tap, hap, _), (tam, ham, _), (tbp, hbp, _), (tbm, hbm, _), (tr, hr, _), (t2, h2, _) = res

    dt_a, dh_a = (tap - tam) / 2, (hap - ham) / 2
    dt_b, dh_b = (tbp - tbm) / 2, (hbp - hbm) / 2
    th_t, th_h = math.hypot(tr - t, t2 - t), math.hypot(hr - h, h2 - h)
    s_t = math.sqrt(s_mt ** 2 + dt_a ** 2 + dt_b ** 2 + th_t ** 2)
    s_h = math.sqrt(s_mh ** 2 + dh_a ** 2 + dh_b ** 2 + th_h ** 2)
    pt, ph = (mt_meas - t) / s_t, (mh_meas - h) / s_h
    top_ok, higgs_ok = abs(pt) < 3, abs(ph) < 3

    w("=" * 78)
    w("SPACETIME'S RESISTANCE FIXES THE TOP: ASYMPTOTICALLY SAFE GRAVITY + THE EDGE AT M_P")
    w("=" * 78)
    w(f"Inputs: gauge couplings (alpha_s = {a_s:.4f} +/- {s_as:.4f}) and m_b(m_b) = {m_b:.3f} +/- {s_mb:.3f} GeV.")
    w("Neither the top nor the Higgs mass is an input.")
    w("")
    w("GRAVITY ABOVE M_P (one loop, the critical trajectory)")
    w("-" * 78)
    w(f"  f_g = {d['fg']:.5f} (hypercharge at its fixed point g1 = {d['g'][0]:.4f}), f_y = {d['fy']:.5f} (from m_b)")
    w(f"  at M_P: y_b = {d['yb']:.5f} (target {d['yb_target']:.5f}), y_t = {d['yt']:.4f}"
      f" (the measured top reaches {d['yt_meas']:.4f})")
    w(f"  y_t^2 - y_b^2 = {d['yt'] ** 2 - d['yb'] ** 2:.4f} against g'^2/3 = {d['gp2'] / 3:.4f} (the fixed-point relation;"
      " g2, g3 are not yet zero at M_P)")
    w("")
    w("PREDICTIONS")
    w("-" * 78)
    w(f"  M_t = {t:.2f} GeV  (alpha_s {dt_a:+.2f}, m_b {dt_b:+.2f}; transition at the reduced M_P {tr - t:+.2f},"
      f" 2-loop running {t2 - t:+.2f})")
    w(f"  m_h = {h:.2f} GeV  (alpha_s {dh_a:+.2f}, m_b {dh_b:+.2f}; transition at the reduced M_P {hr - h:+.2f},"
      f" 2-loop running {h2 - h:+.2f})")
    w(f"  measured M_t = {mt_meas:.2f} +/- {s_mt:.2f}: pull {pt:+.2f} sigma (total error {s_t:.2f} GeV)")
    w(f"  measured m_h = {mh_meas:.2f} +/- {s_mh:.2f}: pull {ph:+.2f} sigma (total error {s_h:.2f} GeV)")
    w("")
    w("VERDICT (rules fixed in the docstring)")
    w("-" * 78)
    w(f"  top: {'survives' if top_ok else 'excluded'}; Higgs: {'survives' if higgs_ok else 'excluded'};"
      f" gravity + the edge at M_P: {'survives' if top_ok and higgs_ok else 'excluded'}")

    st = sm_at(t, h, None, crit, m_p)
    checks.append(("the Standard Model run of the predicted pair meets both conditions at M_P",
                   abs(st[3] - d["yt"]) < 1e-5 and abs(st[6]) < 1e-6, f"y_t {st[3]:.5f} against {d['yt']:.5f}, lambda {st[6]:.1e}"))
    g_tr = d["g"]
    a = critical_yukawas(g_tr, d["fy"], st[5], kick=1.0)
    b = critical_yukawas(g_tr, d["fy"], st[5], kick=1.1)
    c = critical_yukawas(g_tr, d["fy"], st[5], efolds=UV_EFOLDS * 3 // 2)
    checks.append(("the trajectory is critical: a 10% kick at the UV start and a longer UV run leave y_t(M_P) unchanged",
                   abs(a[0] - b[0]) < 1e-4 and abs(a[0] - c[0]) < 1e-4,
                   f"{a[0]:.6f}, {b[0]:.6f} (kick), {c[0]:.6f} (longer)"))
    checks.append(("the gauge couplings run up and back down to their M_P values",
                   max(abs(x - y) for x, y in zip(a[2], g_tr)) < 1e-6, f"max change {max(abs(x - y) for x, y in zip(a[2], g_tr)):.1e}"))
    fp = fixed_yukawas([g_tr[0], 0.0, 0.0], d["fy"], 0.0)
    checks.append(("the fixed-point algebra: y_t^2 - y_b^2 = g'^2/3 exactly where g2 = g3 = 0",
                   fp is not None and abs(fp[0] ** 2 - fp[1] ** 2 - d["gp2"] / 3) < 1e-12, "algebra"))
    checks.append(("m_b +1 sigma raises f_y's target (the bottom input reaches the Yukawa)",
                   tbp != tbm, f"M_t {tbm:.3f} / {tbp:.3f}"))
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
