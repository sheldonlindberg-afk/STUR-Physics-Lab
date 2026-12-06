"""A theory sim: which principles can fix the inert doublet's quartics (lambda_2, lambda_3, lambda_4), computed.

The open item (ROADMAP: "a principle that fixes lambda_3, lambda_4") is answered here by running candidate principles
through the same algorithm and reading off what each one predicts; nothing is fitted. It sits on the repository's own
pieces (sims/so10_flavour.py: the SM running and matching of Part L, the relic mass of the inert doublet of Part T15i)
and adds only the one-loop running of the inert doublet's five quartics above its mass, whose closed forms
(theory/inert_running.py) are derived from the general Machacek-Vaughn formula and checked to 1e-12 by
tools/review_idm_betas.py. M_I is read from the unified sim's expected output (PS+15's two-loop M_I).

    P0  none: the allowed region. The doublet's potential must be bounded below at every scale from its mass to M_I
        (lambda_1, lambda_2 > 0, lambda_3 > -2 sqrt(lambda_1 lambda_2), lambda_3 + lambda_4 - |lambda_5| > the same)
        and the couplings must stay perturbative (|lambda| < 4 pi). lambda_1 there is the SM's three-loop lambda (Part L)
        plus the doublet's one-loop shift, the difference of the two flows from the doublet's mass. The flow's own
        lambda_1 would not do: its SM part runs at one loop from the doublet's mass and reaches M_I near -0.009, against
        the three-loop +0.00015, and a test on it keeps only doublets whose shift exceeds that gap (the report gives
        that old test's numbers too).
    P1  criticality: lambda_1 = 0 at M_I (Part L's principle applied at PS+15's own scale). The doublet's quartics
        feed lambda_1's running, so the Higgs mass the principle predicts becomes a function of (lambda_2, 3, 4);
        the points that reproduce the measured m_h are the ones the principle allows.
    P2  infrared attraction: if the flow from M_I down to the doublet's mass forgets its starting point, the quartics
        are predicted. The spread over the whole box of starting values, before and after the flow, says how far.
"""
import math
import os
import re
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import so10_flavour as S  # noqa: E402
import inert_running as I  # noqa: E402

K16 = 16 * math.pi ** 2


def m_i_unified():
    with open(os.path.join(ROOT, "results", "unified", "so10_ps15.txt"), encoding="utf-8") as fh:
        flat = re.sub(r"\s+", " ", fh.read())
    return float(re.search(r"Two loops: M_I = ([0-9.e+]+) GeV", flat).group(1))


def rge(state, inert=True):
    """16 pi^2 d/dt of (g1 [GUT-normalized], g2, g3, y_t, l1..l5); one loop, the inert doublet in the gauge running if inert."""
    g1, g2, g3, yt = state[:4]
    l = list(state[4:9])
    gp = g1 * math.sqrt(3 / 5)
    b1, b2 = (42 / 10, -3.0) if inert else (41 / 10, -19 / 6)
    d = [b1 * g1 ** 3, b2 * g2 ** 3, -7 * g3 ** 3,
         yt * (4.5 * yt ** 2 - 17 / 20 * g1 ** 2 - 9 / 4 * g2 ** 2 - 8 * g3 ** 2)]
    bl = I.beta(l, g2, gp, yt)
    if not inert:
        bl = [bl[0], 0, 0, 0, 0]
        bl[0] = I.beta([l[0], 0, 0, 0, 0], g2, gp, yt)[0]
    return [x / K16 for x in d + bl]


def integrate(state, t0, t1, inert=True, per_efold=8):
    """RK4 in t = ln mu."""
    n = max(int(abs(t1 - t0) * per_efold), 4)
    h = (t1 - t0) / n
    s = list(state)
    path = [(t0, list(s))]
    for _ in range(n):
        if max(abs(x) for x in s[4:9]) > 50:                 # a Landau pole: stop, the caller sees it in the path
            path.append((path[-1][0], list(s)))
            break
        k1 = rge(s, inert)
        k2 = rge([a + h / 2 * b for a, b in zip(s, k1)], inert)
        k3 = rge([a + h / 2 * b for a, b in zip(s, k2)], inert)
        k4 = rge([a + h * b for a, b in zip(s, k3)], inert)
        s = [a + h / 6 * (b + 2 * c + 2 * d_ + e) for a, b, c, d_, e in zip(s, k1, k2, k3, k4)]
        path.append((path[-1][0] + h, list(s)))
    return s, path


def stable(l):
    l1, l2, l3, l4, l5 = l
    if l1 <= 0 or l2 <= 0:
        return False
    r = 2 * math.sqrt(l1 * l2)
    return l3 > -r and l3 + l4 - abs(l5) > -r


def relic_mass(l3, l4):
    om = S._comparison("Omega_c_h2")[0]
    q = 2 * S._state_average(S.inert_quartic_table(l3, l4, 0), range(4)) / (32 * math.pi)
    return S.dm_relic_mass(S.PS15_DM, om, q)["M_GeV"]


def sm_lambda_path(full, big_mt, m_i, steps, per_efold=8):
    """lambda_SM(mu) at three loops (Part L) from M_t to M_I, tabulated every 1/per_efold of an e-fold, linear between."""
    t0, dt = math.log(big_mt), 1 / per_efold
    n = int((math.log(m_i) - t0) / dt) + 2
    st, lam = list(full), []
    for k in range(n):
        if k:
            st = S.run_sm(st, math.exp(t0 + (k - 1) * dt), math.exp(t0 + k * dt), 3, steps)
        lam.append(st[6])

    def at(t):
        x = min(max((t - t0) / dt, 0.0), n - 1.0)
        j = min(int(x), n - 2)
        return lam[j] + (x - j) * (lam[j + 1] - lam[j])
    return at


def _bounded(l):
    return stable(l) and max(abs(x) for x in l) < 4 * math.pi


def shift_at_mi(sm_state_at_M, m_phi, m_i, l2, l3, l4, lam_sm):
    """lambda_1(M_I) with the doublet minus lambda_1(M_I) without it, one loop each from the doublet's mass; whether the
    potential stays bounded below and perturbative to M_I with lambda_1 = lambda_SM (three loops) + that shift; and the
    old test's answer, on the flow's own lambda_1."""
    t0, t1 = math.log(m_phi), math.log(m_i)
    st = list(sm_state_at_M[:4]) + [sm_state_at_M[6], l2, l3, l4, 0.0]
    with_i, path = integrate(st, t0, t1, True)
    sm_only, sm_path = integrate(st, t0, t1, False)
    ok = all(_bounded([lam_sm(t) + p[4] - q[4]] + p[5:9]) for (t, p), (_, q) in zip(path, sm_path))
    old = all(_bounded(p[4:9]) for _, p in path)
    return with_i[4] - sm_only[4], ok, old, with_i, sm_only


GRID = (-0.3, -0.2, -0.1, 0.0, 0.1, 0.2, 0.3, 0.5, 1.0)   # inside the repo's perturbative box |lambda| <= potential_lambda_max
LAM2 = (0.05, 0.1, 0.2, 0.5, 1.0)                                  # lambda_2 > 0 (stability); the box's upper edge is 1


def interp_bound(xs, ys, target):
    """m_h at which lambda_SM(M_I) = target: linear about the middle point (lambda_SM(M_I) is straight in m_h over a few
    GeV; the doublet's shifts of 0.01 and more put the answer far below, which is all the report says of them)."""
    slope = (ys[2] - ys[0]) / (xs[2] - xs[0])
    return xs[1] + (target - ys[1]) / slope


def main():
    mh, mh_err, _ = S._comparison("m_h")
    crit = S.sm_criticality(S.planck_units()["E_P_GeV"])
    m_i = m_i_unified()
    sig_b = math.hypot(crit["sigma_total"], mh_err)
    big_mt, _, full = S.anchored_state(None, mh, crit["smdr"])
    steps = int(S.num("crit_steps_per_efold"))
    # the SM's own bound at M_I (Part T15g's), and lambda_SM(M_I) on three equally spaced Higgs masses for inversion
    ms = (mh - 3.0, mh, mh + 3.0)
    lam_mi = [S.lambda_at_scale(crit, m, m_i) for m in ms]
    b_sm = interp_bound(ms, lam_mi, 0.0)
    out = {"M_I": m_i, "m_h": mh, "sigma": sig_b, "b_sm": b_sm, "lambda_SM_MI": lam_mi[1]}
    # engine check: the one-loop engine without the doublet follows the repo's own one-loop SM running closely
    s7 = S.run_sm(full, big_mt, m_i, 1, steps)
    st0 = [full[0], full[1], full[2], full[3], full[6], 0, 0, 0, 0]
    e, _ = integrate(st0, math.log(big_mt), math.log(m_i), False)
    out["engine_dev"] = max(abs(e[k] / s7[k] - 1) for k in (0, 1, 2, 3))
    lam_sm = sm_lambda_path(full, big_mt, m_i, steps)
    out["path_dev"] = abs(lam_sm(math.log(m_i)) - lam_mi[1]) / full[6]
    # P0 / P1 over the box
    rows = []
    for l2 in LAM2:
        for l3 in GRID:
            for l4 in GRID:
                try:
                    m_phi = relic_mass(l3, l4)
                except Exception:
                    continue
                if not (l3 + l4) / 2 > -math.sqrt(0.13 * l2) or (l3 / 2) <= -math.sqrt(0.13 * l2):
                    continue                                          # T15i's floor on the portal couplings
                st_m = S.run_sm(full, big_mt, m_phi, 3, steps)
                d, ok, old, fin, sm_fin = shift_at_mi(st_m, m_phi, m_i, l2, l3, l4, lam_sm)
                rows.append({"l2": l2, "l3": l3, "l4": l4, "M": m_phi, "dlam": d, "ok": ok, "old": old,
                             "bound": interp_bound(ms, lam_mi, -d), "l2_MI": fin[5], "l1_loop_MI": sm_fin[4]})
    out["rows"] = rows
    out["slope"] = (lam_mi[2] - lam_mi[0]) / (ms[2] - ms[0])
    good = [r for r in rows if r["ok"]]
    out["n"], out["n_ok"] = len(rows), len(good)
    out["pulls"] = [(mh - r["bound"]) / sig_b for r in good]
    old = [r for r in rows if r["old"]]
    out["n_old"] = len(old)
    o_min = min(old, key=lambda r: r["dlam"])
    out["old_shift"] = o_min["dlam"]
    out["old_bound"] = max(r["bound"] for r in old)
    out["l1_loop_MI"] = o_min["l1_loop_MI"]       # the flow's own lambda_1 at M_I without the doublet, at that point
    # P2: the flow from M_I down to 1 TeV from the corners of the box
    g_mi = S.run_sm(full, big_mt, m_i, 3, steps)
    base = [g_mi[0], g_mi[1], g_mi[2], g_mi[3], max(lam_mi[1], 1e-6)]
    t_hi, t_lo = math.log(m_i), math.log(1000.0)
    start, end = [], []
    for l2 in (0.1, 0.5, 1.0):
        for l3 in (0.0, 0.5, 1.0):
            for l4 in (-1.0, -0.5, 0.0, 0.5, 1.0):
                st = base + [l2, l3, l4, 0.0]
                if not stable(st[4:9]) or l3 + l4 < 0:
                    continue
                fin, path = integrate(st, t_hi, t_lo, True)
                if max(abs(x) for x in fin[4:9]) > 50:
                    continue
                start.append((l2, l3, l4))
                end.append((fin[5], fin[6], fin[7]))
    out["p2_start"], out["p2_end"] = start, end
    return out


def report(o):
    w = []
    w.append("=" * 78)
    w.append("THEORY SIM: PRINCIPLES FOR THE INERT DOUBLET'S QUARTICS (PS+15)")
    w.append("=" * 78)
    good = [r for r in o["rows"] if r["ok"]]
    sh = [r["dlam"] for r in good]
    bd = [r["bound"] for r in good]
    w.append(f"  M_I = {o['M_I']:.3e} GeV (unified sim); the one-loop engine without the doublet follows the repository's one-loop SM running to M_I to {o['engine_dev']:.1e}.")
    w.append(f"  SM bound at M_I (Part T15g): m_h >= {o['b_sm']:.2f} GeV (lambda_SM(M_I) = {o['lambda_SM_MI']:+.5f}); measured {o['m_h']:.2f}, error {o['sigma']:.2f}.")
    w.append(f"  P0. {o['n_ok']} of {o['n']} grid points (lambda_2 in {LAM2}, lambda_3, lambda_4 on {GRID}, lambda_5 = 0,")
    w.append("      M from the relic density) keep the potential bounded below and perturbative from the doublet's mass to M_I, with lambda_1 =")
    w.append("      lambda_SM (three loops) + the doublet's shift. What is left:")
    for nm, k in (("lambda_2", "l2"), ("lambda_3", "l3"), ("lambda_4", "l4"), ("M_phi (GeV)", "M")):
        w.append(f"        {nm}: {min(r[k] for r in good):.3g} to {max(r[k] for r in good):.3g}")
    w.append(f"  P1. d lambda_SM(M_I)/d m_h = {o['slope']:.5f} per GeV: lambda_1(M_I) = 0 at the measured m_h needs the doublet to shift it by {-o['lambda_SM_MI']:+.5f}.")
    w.append(f"      The doublet shifts lambda_1(M_I) by {min(sh):+.5f} to {max(sh):+.5f} over the allowed points: always upward (its quartics enter")
    w.append("      beta_lambda_1 squared, and the gauge loops drive lambda_3 up even from zero).")
    w.append(f"      Criticality then predicts m_h <= {max(bd):.2f} GeV (the best case, the smallest shift; the SM's {o['b_sm']:.2f} without the doublet); measured {o['m_h']:.2f}.")
    n1 = sum(abs((o["m_h"] - b_) / o["sigma"]) <= 1 for b_ in bd)
    n2 = sum(abs((o["m_h"] - b_) / o["sigma"]) <= 2 for b_ in bd)
    w.append(f"      Within 1 sigma ({o['sigma']:.2f} GeV) of the measured mass: {n1} of {len(good)} points; within 2 sigma: {n2}; the closest is {(o['m_h'] - max(bd)) / o['sigma']:.1f} sigma away.")
    mh_ = o["m_h"]
    w.append(f"  PS+15's Higgs row with the doublet: the vacuum needs lambda_1(M_I) > 0 (T15g's one-sided test, now with the doublet's running).")
    w.append(f"      Without it: m_h >= {o['b_sm']:.2f} GeV, the measured {mh_:.2f} passing by {(mh_ - o['b_sm']) / o['sigma']:+.2f} sigma.")
    w.append(f"      With it: m_h >= {max(bd):.2f} GeV or lower over the {len(good)} allowed points (the bound moves down by at least {o['b_sm'] - max(bd):.1f} GeV): the measured mass passes by at least {(mh_ - max(bd)) / o['sigma']:.1f} sigma.")
    w.append(f"      The other {o['n'] - len(good)} grid points fail already: the flow leaves the stable, perturbative region before M_I.")
    w.append(f"  The old test (boundedness on the one-loop flow's own lambda_1, which without the doublet reaches M_I at {o['l1_loop_MI']:+.5f}")
    w.append(f"      at its smallest-shift point, instead of {o['lambda_SM_MI']:+.5f}) keeps {o['n_old']} points, with smallest shift +{o['old_shift']:.5f} and m_h <= {o['old_bound']:.2f} GeV:")
    w.append(f"      it drops every doublet whose shift is below the gap, so its bound was the gap's, not the doublet's.")
    w.append("  P2. Flow from M_I down to 1 TeV from the stable starting points (lambda_2, lambda_3, lambda_4):")
    for s_, e_ in zip(o["p2_start"], o["p2_end"]):
        w.append("      " + ", ".join(f"{v:+.2f}" for v in s_) + "  ->  " + ", ".join(f"{v:+.3f}" for v in e_))
    for k, nm in enumerate(("lambda_2", "lambda_3", "lambda_4")):
        a0 = [s_[k] for s_ in o["p2_start"]]
        a1 = [e_[k] for e_ in o["p2_end"]]
        w.append(f"      {nm}: spread {max(a0) - min(a0):.2f} at M_I -> {max(a1) - min(a1):.2f} at 1 TeV")
    checks = [("the one-loop engine without the doublet follows the repository's SM running (< 1e-3)", o["engine_dev"] < 1e-3),
              ("the tabulated three-loop lambda_SM path meets lambda_SM(M_I) (< 1e-3 of lambda(M_t))", o["path_dev"] < 1e-3),
              ("the doublet only raises lambda_1(M_I)", all(d > 0 for d in sh)),
              ("the old test's smallest shift sits just above the gap -lambda_1loop(M_I) (within 0.002)",
               0 < o["old_shift"] + o["l1_loop_MI"] < 0.002),
              ("the old test's points all pass the accurate test", o["n_ok"] >= o["n_old"]
               and all(r["ok"] for r in o["rows"] if r["old"])),
              ("the grid keeps a non-empty allowed region", len(good) > 0)]
    w.append("")
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    return "\n".join(w)


if __name__ == "__main__":
    import time
    t0 = time.perf_counter()
    out = report(main())
    print(out)
    print(f"Elapsed: {time.perf_counter() - t0:.1f} s")
