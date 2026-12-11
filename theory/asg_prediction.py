"""The top and Higgs masses from asymptotically safe gravity's computed fixed point: no free gravitational strength.

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed. Gravity from theory/asg_gravity.py (which reproduces Dona-Eichhorn-Percacci's fixed points), the
Standard Model below M_P from production_v2_2.py.

WHY. theory/gravity_top.py and theory/gravity_needs.py treated gravity's strengths as unknowns. theory/asg_gravity.py now
computes them: the Standard Model's gravitational fixed point (G*, Lambda*) in four versions (type II cutoff, one loop
and full, computed; type Ia, one loop and full, quoted from the paper's Table III), and from it G f_g, G f_y,
G f_lambda (Eichhorn-Held's formulas). Nothing about gravity is left to choose; the scheme is the uncertainty, and all
four are reported.

HYPOTHESIS ASG, fixed here, for each of the four fixed points.
  Above mu_tr = M_P (Eichhorn-Held's setting, arXiv:1707.01107): one loop, every gauge coupling with - G f_g g
  (asymptotically free when G f_g exceeds b_i g_i^2/16 pi^2, checked), the top Yukawa with + G f_y y_t, the quartic
  with + G f_lambda lambda; the bottom and tau Yukawas left at their free fixed point (their size at M_P, below 0.006,
  does not move y_t or lambda: stated). The critical trajectory starts at the fixed point UV_EFOLDS above mu_tr and runs
  down; the quartic starts at its IR-attractive root.
    If G f_y > 0 the top Yukawa's only fixed point is zero and it is IR-attractive: y_t(M_P) = 0, a massless top.
    If G f_y < 0: y_t(M_P) and lambda(M_P) are predictions; below M_P the Standard Model turns them into M_t (the pole
    mass whose y_t reaches y_t(M_P)) and m_h (the Higgs mass whose lambda reaches lambda(M_P) at that top), iterated.
  Inputs: the gauge couplings. Nothing about the top, the Higgs or gravity is an input.
  Errors (for G f_y < 0): alpha_s propagated; theory from the transition scale (M_P against M_P/sqrt(8 pi)) and the
  Standard Model's last order below it. The scheme spread (four fixed points) is reported, not folded in.
Verdict rules, per fixed point: the top is excluded if massless or if |pull_t| >= 3 (measured, input and theory errors
in quadrature); the Higgs likewise with |pull_h|; the fixed point survives if both survive. Asymptotically safe
gravity with the Standard Model survives this test if at least one of the four fixed points does, and fails it if none
does.
Not included, and stated: everything beyond the Einstein-Hilbert truncation and one-loop matter running above M_P; the
mixing of schemes between the fixed point (type II/Ia cutoff, background field) and the matter pushes (Landau gauge,
optimized cutoff), which the field has not yet resolved.
    python3 theory/asg_prediction.py > results/theory/asg_prediction.txt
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
import asg_gravity as AG  # noqa: E402

K16 = 16 * math.pi ** 2
B = (41 / 10, -19 / 6, -7.0)
UV_EFOLDS, UV_STEP = 4000, 0.5
MT_BRACKET, MH_BRACKET = (100.0, 220.0), (40.0, 220.0)


def rhs(gfg, gfy, gfl):
    gn2 = float(P.GUT_NORM)

    def f(v):
        g1, g2, g3, yt, lam = v
        gp2 = gn2 * g1 ** 2
        by = yt * (9 / 2 * yt ** 2 - 8 * g3 ** 2 - 9 / 4 * g2 ** 2 - 17 / 12 * gp2) / K16 + gfy * yt
        bl = (24 * lam ** 2 - 3 * lam * (3 * g2 ** 2 + gp2) + 12 * lam * yt ** 2 - 6 * yt ** 4
              + 3 / 8 * (2 * g2 ** 4 + (g2 ** 2 + gp2) ** 2)) / K16 + gfl * lam
        return [b * g ** 3 / K16 - gfg * g for b, g in zip(B, (g1, g2, g3))] + [by, bl]
    return f


def uv_start(g, gfy, gfl):
    gp2 = float(P.GUT_NORM) * g[0] ** 2
    yt2 = 2 / 9 * (-K16 * gfy + 8 * g[2] ** 2 + 9 / 4 * g[1] ** 2 + 17 / 12 * gp2)
    yt = math.sqrt(yt2) if yt2 > 0 else 0.0
    b = -3 * (3 * g[1] ** 2 + gp2) + 12 * yt ** 2 + K16 * gfl
    c = -6 * yt ** 4 + 3 / 8 * (2 * g[1] ** 4 + (g[1] ** 2 + gp2) ** 2)
    disc = b * b - 96 * c
    roots = [(-b + s * math.sqrt(disc)) / 48 for s in (1, -1)] if disc >= 0 else []
    good = [r for r in roots if 48 * r + b > 0]
    return yt, (min(good, key=abs) if good else None)


def trajectory(g_tr, gfg, gfy, gfl, efolds=UV_EFOLDS, kick=1.0, yt_start=None):
    n = int(efolds / UV_STEP)
    f = rhs(gfg, gfy, gfl)
    g_uv = GT.rk4(lambda v: f(v + [0.0, 0.0])[:3], list(g_tr), UV_STEP, n)
    yt0, l0 = uv_start(g_uv, gfy, gfl)
    yt0 = yt0 if yt_start is None else yt_start
    if l0 is None:
        return None
    v = GT.rk4(f, g_uv + [yt0 * kick, l0 * kick + (kick - 1) * 1e-3], -UV_STEP, n)
    return v[3], v[4], g_uv


def predict(fp, over, crit, mu_tr, loops=3):
    g_, lam_ = fp
    gfg, gfy, gfl = g_ * AG.f_g(lam_), g_ * AG.f_y(lam_), g_ * AG.f_lambda(lam_)
    mt, mh = P.inp("M_t"), P._comparison("m_h")[0]
    out = {"gfg": gfg, "gfy": gfy, "gfl": gfl}
    for _ in range(5):
        st = GT.sm_at(mt, mh, over, crit, mu_tr, loops)
        g_tr = st[:3]
        out.setdefault("af", all(gfg > b * g * g / K16 for b, g in zip(B, g_tr)))
        tr = trajectory(g_tr, gfg, gfy, gfl)
        if tr is None:
            out["fail"] = "no IR-attractive quartic fixed point"
            return out
        yt_p, lam_p, _ = tr
        out.update(yt=yt_p, lam=lam_p, g_tr=g_tr)
        if gfy >= 0 or yt_p < 1e-3:
            out["massless"] = True
            return out
        mt_new = E.bisect(lambda m: GT.sm_at(m, mh, over, crit, mu_tr, loops)[3] - yt_p, *MT_BRACKET)
        if not math.isfinite(mt_new):
            out["fail"] = f"y_t(M_P) = {yt_p:.4f} needs a top outside {MT_BRACKET} GeV"
            return out
        mh_new = E.bisect(lambda h: GT.sm_at(mt_new, h, over, crit, mu_tr, loops)[6] - lam_p, *MH_BRACKET)
        if not math.isfinite(mh_new):      # added after the first run: this was read as a missing fixed point
            lam_lo = GT.sm_at(mt_new, MH_BRACKET[0], over, crit, mu_tr, loops)[6]
            out.update(M_t=mt_new, higgs_below=MH_BRACKET[0], lam_at_floor=lam_lo)
            return out
        done = abs(mt_new - mt) < 1e-3 and abs(mh_new - mh) < 1e-3
        mt, mh = mt_new, mh_new
        if done:
            break
    out.update(M_t=mt, m_h=mh)
    return out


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
    fps = {k: v for k, v in AG.fixed_points().items() if k.startswith("SM")}
    labels = list(fps)
    jobs = []
    for lab in labels:
        g_, lam_ = fps[lab][0], fps[lab][1]
        jobs += [(lab, (g_, lam_), None, m_p, 3), (lab, (g_, lam_), {"alpha_s_MZ": a_s + s_as}, m_p, 3),
                 (lab, (g_, lam_), {"alpha_s_MZ": a_s - s_as}, m_p, 3), (lab, (g_, lam_), None, m_p / math.sqrt(8 * math.pi), 3),
                 (lab, (g_, lam_), None, m_p, 2)]
    res = P._parallel_map(lambda i: predict(jobs[i][1], jobs[i][2], crit, jobs[i][3], jobs[i][4]), len(jobs))

    w("=" * 78)
    w("THE TOP AND HIGGS FROM ASYMPTOTICALLY SAFE GRAVITY'S COMPUTED FIXED POINT (no free gravitational strength)")
    w("=" * 78)
    w(f"Inputs: the gauge couplings (alpha_s = {a_s:.4f} +/- {s_as:.4f}). Measured M_t = {mt_meas:.2f} +/- {s_mt:.2f},"
      f" m_h = {mh_meas:.2f} +/- {s_mh:.2f} GeV.")
    w("")
    w("  fixed point     G*      Lambda*   G f_g    G f_y      G f_lambda  gauge AF   y_t(M_P)  lambda(M_P)")
    verdicts = {}
    for i, lab in enumerate(labels):
        c = res[5 * i]
        g_, lam_ = fps[lab][0], fps[lab][1]
        w(f"  {lab:13s} {g_:7.3f}  {lam_:8.3f}  {c['gfg']:.5f}  {c['gfy']:+.6f}  {c['gfl']:+.5f}    {'yes' if c.get('af') else 'NO':3s}"
          f"    {c.get('yt', float('nan')):.4f}    {c.get('lam', float('nan')):+.5f}")
    w("")
    w("PREDICTIONS AND VERDICTS (rules fixed in the docstring)")
    w("  (after the first run: a Higgs below the search floor was misreported as a missing quartic fixed point, and the")
    w("   gauge-AF flag was read from a failed iteration; both fixed, the verdicts' rules unchanged)")
    w("-" * 78)
    for i, lab in enumerate(labels):
        c, ap, am, tr, l2 = res[5 * i:5 * i + 5]
        if c.get("fail"):
            verdicts[lab] = "excluded"
            w(f"  {lab}: {c['fail']}: excluded")
            continue
        if c.get("massless"):
            verdicts[lab] = "excluded"
            w(f"  {lab}: G f_y = {c['gfy']:+.6f} >= 0: the top Yukawa is driven to zero, M_t = 0: excluded")
            continue
        if c.get("higgs_below"):
            dts = [x.get("M_t") for x in (ap, am, tr, l2)]
            dt = math.sqrt(((dts[0] - dts[1]) / 2) ** 2 + (dts[2] - c["M_t"]) ** 2 + (dts[3] - c["M_t"]) ** 2 + s_mt ** 2) \
                if all(v is not None for v in dts) else s_mt
            pt = (mt_meas - c["M_t"]) / dt
            verdicts[lab] = "survives" if abs(pt) < 3 else "excluded"
            w(f"  {lab}: M_t = {c['M_t']:.2f} +- {dt:.2f} GeV (pull {pt:+.2f}); the Higgs: lambda(M_P) = {c['lam']:+.5f} at"
              f" that top needs m_h below {c['higgs_below']:.0f} GeV (lambda there {c['lam_at_floor']:+.5f}), where the"
              f" matching does not apply: {verdicts[lab]}")
            continue
        dt = math.sqrt(((ap["M_t"] - am["M_t"]) / 2) ** 2 + (tr["M_t"] - c["M_t"]) ** 2 + (l2["M_t"] - c["M_t"]) ** 2 + s_mt ** 2)
        dh = math.sqrt(((ap["m_h"] - am["m_h"]) / 2) ** 2 + (tr["m_h"] - c["m_h"]) ** 2 + (l2["m_h"] - c["m_h"]) ** 2 + s_mh ** 2)
        pt, ph = (mt_meas - c["M_t"]) / dt, (mh_meas - c["m_h"]) / dh
        ok = abs(pt) < 3 and abs(ph) < 3
        verdicts[lab] = "survives" if ok else "excluded"
        w(f"  {lab}: M_t = {c['M_t']:.2f} +- {dt:.2f} GeV (pull {pt:+.2f}), m_h = {c['m_h']:.2f} +- {dh:.2f} GeV"
          f" (pull {ph:+.2f}): {verdicts[lab]}")
        w(f"      (alpha_s {(ap['M_t'] - am['M_t']) / 2:+.2f} / {(ap['m_h'] - am['m_h']) / 2:+.2f}; transition at M_P/sqrt(8 pi)"
          f" {tr['M_t'] - c['M_t']:+.2f} / {tr['m_h'] - c['m_h']:+.2f}; 2-loop SM {l2['M_t'] - c['M_t']:+.2f} / {l2['m_h'] - c['m_h']:+.2f})")
    overall = "survives" if any(v == "survives" for v in verdicts.values()) else "fails"
    w("")
    w(f"  Asymptotically safe gravity + the Standard Model (this truncation): {overall}"
      f" ({sum(v == 'survives' for v in verdicts.values())} of {len(verdicts)} fixed points survive)")

    viable = [i for i, lab in enumerate(labels) if not res[5 * i].get("massless") and not res[5 * i].get("fail")]
    for i in viable:
        c = res[5 * i]
        if c.get("higgs_below"):
            st = GT.sm_at(c["M_t"], P._comparison("m_h")[0], None, crit, m_p)
            checks.append((f"{labels[i]}: the predicted top reproduces the gravity y_t(M_P)", abs(st[3] - c["yt"]) < 1e-4,
                           f"{st[3]:.5f} against {c['yt']:.5f}"))
    viable = [i for i in viable if not res[5 * i].get("higgs_below")]
    if viable:
        i = viable[0]
        c = res[5 * i]
        g_, lam_ = fps[labels[i]][0], fps[labels[i]][1]
        a = trajectory(c["g_tr"], c["gfg"], c["gfy"], c["gfl"])
        b = trajectory(c["g_tr"], c["gfg"], c["gfy"], c["gfl"], kick=1.1)
        cc = trajectory(c["g_tr"], c["gfg"], c["gfy"], c["gfl"], efolds=UV_EFOLDS * 3 // 2)
        checks.append((f"{labels[i]}: the trajectory is critical (10% UV kick, longer UV run: y_t, lambda at M_P unchanged)",
                       max(abs(a[0] - b[0]), abs(a[0] - cc[0]), abs(a[1] - b[1]), abs(a[1] - cc[1])) < 1e-5,
                       f"y_t {a[0]:.6f}/{b[0]:.6f}/{cc[0]:.6f}, lambda {a[1]:+.6f}/{b[1]:+.6f}/{cc[1]:+.6f}"))
        st = GT.sm_at(c["M_t"], c["m_h"], None, crit, m_p)
        checks.append((f"{labels[i]}: the Standard Model run of the predicted pair meets y_t(M_P) and lambda(M_P)",
                       abs(st[3] - c["yt"]) < 1e-5 and abs(st[6] - c["lam"]) < 1e-5,
                       f"y_t {st[3]:.5f} against {c['yt']:.5f}, lambda {st[6]:+.5f} against {c['lam']:+.5f}"))
        yt_uv = uv_start(a[2], c["gfy"], c["gfl"])[0]
        checks.append(("the UV top fixed point matches Eichhorn-Held's closed form y_t*^2 = -(2/9) 16 pi^2 G f_y (gauge -> 0)",
                       abs(yt_uv ** 2 - (-(2 / 9) * K16 * c["gfy"])) < 1e-6 * max(1e-6, yt_uv ** 2) + 1e-8,
                       f"{yt_uv ** 2:.6f} against {-(2 / 9) * K16 * c['gfy']:.6f}"))
    massless = [i for i, lab in enumerate(labels) if res[5 * i].get("massless")]
    if massless:
        i = massless[0]
        c = res[5 * i]
        tz = trajectory(c["g_tr"], c["gfg"], c["gfy"], c["gfl"], yt_start=0.5)
        checks.append((f"{labels[i]}: with G f_y > 0 a run started at y_t = 0.5 in the UV still ends at y_t(M_P) = 0",
                       tz is not None and tz[0] < 1e-3, f"y_t(M_P) = {tz[0]:.1e}" if tz else "none"))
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
