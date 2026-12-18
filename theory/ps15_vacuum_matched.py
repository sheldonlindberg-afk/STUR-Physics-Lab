"""PS+15's two-loop vacuum at M_I with the light theory matched at one loop (registered before any run).

WHY. theory/ps15_vacuum_two_loop_ambiguity.py left every draw undecided (results/theory/ps15_vacuum_two_loop_ambiguity.txt):
the matched coupling L, read from Q(h) = 4 [V(h) - V(0) - V_SM,loops(h)]/h^4 with the SM side matched at tree level, had
ambiguities (|L(F3) - L(F4)|, F4 adding a term e ln h^2) up to 1e-2. Diagnosis after that run (smoke scripts, disclosed in
ROADMAP), three causes:
  1. Round-off. theory/martin_v2.py's V2 carries noise of about 1e-12 of its size at small h: its vector functions lose
     digits where a light vector (W, Z: m^2 ~ g^2 h^2/4) sits beside a heavy state, and they switch to 50-digit arithmetic
     only below a mass ratio COND = 1e-6. In Q that noise is 4 x 1e-14/h^4: 1e-3 at h = 3e-3. With COND = 1e-2 (a numerics
     setting; 0.4 s instead of 0.2 s per V2) the noise falls to 1e-16 (smoke: 11 points near h = 5e-3).
  2. The fit form. Q's corrections at small h are powers with logarithms (h^2, h^2 ln h^2, h^4: the light states' masses
     move at O(h^4/M^2), and the heavy valley shifts), not a pure e ln h^2: at one loop, where the method of regions leaves
     no logarithm, F4 still found one (1e-4 to 6e-4) and moved L by up to 6e-3. F3 - F4 measured the fit form, not the
     matching.
  3. The SM side's order. The run iterated the SM side's loops with L itself, mixing orders; and its couplings were the tree
     ones, so the light W, Z, top and Higgs did not carry the full theory's one-loop thresholds into the two-loop terms.

THE ONE-LOOP MATCHING (theory/martin_se.py: Martin's one-loop self-energies of a general theory, Landau gauge, MS-bar, at
zero momentum; hep-ph/0312092 for scalars, hep-ph/0509115 for fermions). At mu = M_I, per draw, the hard part (every loop
with a line heavier than HARD = 1e-4 M_I^2; light masses at most ~1e-5 where it is evaluated):
  Z_h = 1 - Pi'_hh(0)/(16 pi^2) at (h, s) = (0, s0): the light Higgs's field normalisation, h_e = sqrt(Z_h) h;
  gauge: 1/g_e^2 = 1/g_tree^2 - sum_heavy b_k ln(M_k/mu)/(8 pi^2) - T_V/(48 pi^2) per SM factor (Hall 1981; the sim's
      vector constant, sims/so10_flavour.py 5c), b_k = T/3 per real scalar set (T = -Tr(theta^2)/2), 2T/3 per Weyl fermion,
      -21/6 T per heavy vector (T = -Tr(ad^2), its Goldstone included), with each heavy eigenstate's own mass and index
      computed from the generators (Y = T3R + (B-L)/2, SU(2)_L's T3, a colour generator);
  y_t: the light top's mass squared with its hard self-energy, m_e^2 = m_t^2 + Pi_hard/(16 pi^2) (Sigma'(0), Omega(0)) at
      a small background h_b = 2e-3 on the tree valley, y_e^2 = 2 m_e^2/(Z_h h_b^2).
THE READINGS, orders kept apart:
  A1 (one loop): SM side V_SM,1 at tree couplings, lambda_tree and h; L1 in EFT units L1/Z_h^2.
  A2 (two loops, the answer): SM side V_SM,1(g_e, g'_e, g3_e, y_e; lambda = L1/Z_h^2; h_e) + V_SM,2(tree couplings;
      lambda_tree; h), Q in h_e. L1 here is A1's estimator at A2's critical point.
  A2t (comparison): the same with the SM side's one-loop part at tree couplings, L1 and h (the matching off).
THE ESTIMATOR. Q on 17 points in ln h from h_s/8 to 2 h_s (h_s as before), fitted on three windows of nine points (low,
middle, high), each with 2a/h^2 + L + c h^2 + d h^2 ln h^2 + e h^4. L = the middle window's; its ambiguity u = the larger
of |L_low - L_mid|, |L_high - L_mid| plus the middle fit's largest residual (round-off shows at the low end, power
corrections at the high end).
CRITICAL POINTS. theory/ps15_vacuum_two_loop.py's cached lambda_tree = lt_c (region I's minimum at h >= 0.2 and region II's
flow: independent of how L is read). Stability kappa1 from theory/ps15_vacuum_two_loop_ambiguity.py's cache.

THE NEUTRINO SECTOR. Each of the run's neutrino tasks (fit, draw) is re-read the same way with the fit's own matching (the
heavy N_R in Z_h, f's colour-sextet and the leptoquarks in y_t); delta_nu(fit) = the median over its draws (kappa1 > 0)
of L(fit, d) - L(top, d), with ambiguity max over d of (u(fit, d) + u(top, d)) plus half the range. Check (g) tests this
additive model against the run's six full calculations.

READING (per potential p; as registered before). Region S cached. Per draw k and fit: unstable (kappa1 <= 0): fail;
margin m = lambda_SM(M_I)_p - L(k) - delta_nu(fit), ambiguity u(k) + amb_nu(fit): pass if m > u, fail if m < -u, else
undecided; the draw passes if some fit passes, fails if every fit fails. Verdict: PASSED if some potential passes every
draw; FAILED if region S fails for every potential or every draw fails for every potential; otherwise TRADED.
A2 decides; A1 and A2t are reported beside.

LEFT OUT, STATED. The full theory's couplings stay the reference (tree-matched to the SM's at M_I): the matched g_e, y_e
then differ from the SM's running couplings by the thresholds (reported); a refit would move L at two-loop order.
Two-loop matching; light-heavy kinetic mixing (zero at h = 0 by SU(2)_L); the hard parts' O(h^2/M^2) terms; as before:
the (15,2,2), directions off the (h, s) plane, three loops.

SELF-CHECKS (tolerances set here, before the run).
  (a) theory/martin_se.py on the SM: Pi_hh(0) = d^2 V1/dh^2 (finite differences, 1e-5 relative, two scales); Pi'_hh's
      scale dependence equals Landau gauge's -(3 y_t^2 - 9/4 g^2 - 3/4 g'^2) and the top's Pi that of its running mass,
      -(3/2) y_t^2 m_t^2 at g' = g3 = 0 (1e-9).
  (b) the loop functions' s-derivatives at s = 0 against numerical derivatives of Martin's general-s formulas (B, B_SV,
      B_VV, B_FS, B_FV, B_FF; six mass pairs; 1e-6 relative).
  (c) the gauge thresholds' indices: every state together gives Pati-Salam's b (SU(2)_L -19/6, colour -23/3, Y 7/2 - 46/9)
      and the light states the SM's (-19/6, -7, 41/6), at every draw (1e-9); the heavy vectors' T_V equal the sim's
      vector_threshold_constants (GUT-normalised Y, SU(2)_L, SU(3); 1e-9).
  (d) y_e at h_b and h_b/2 agree (1e-6 relative) and the light top's six Weyl states have one hard self-energy (1e-5
      relative; a fit's charm-top mixing splits them at ~1e-7), at every draw and neutrino task.
  (e) round-off: on the w = 0.1 test draw, V2 at 11 points within 5 % of h = 5e-3 departs from a quartic in h^2 by
      < 1e-15 with COND = 1e-2.
  (f) the matching does not worsen the h-independence: on the three test draws, A2's window spread <= A2t's + 1e-5.
  (g) the additive neutrino model against the six full calculations (kappa1 > 0), within their ambiguities + 3e-4.

    python theory/ps15_vacuum_matched.py --cache RUN_CACHE --amb AMB_CACHE --out OUT --yuk YUK --fine FINE [--part P]
P: draws:J:N, nu:J:N, holdout, checks; none: the report. RUN_CACHE, AMB_CACHE: theory/ps15_vacuum_two_loop.py's and
theory/ps15_vacuum_two_loop_ambiguity.py's caches from their full runs (read only).
"""
import argparse
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import ps15_vacuum_two_loop as V  # noqa: E402
import ps15_vacuum_two_loop_ambiguity as AM  # noqa: E402
import martin_se as SE  # noqa: E402

NUMERICS = {"cond": 1e-2, "hard": 1e-4, "h_b": 2e-3, "n_q": 17, "win": 9, "lo": 1 / 8, "hi": 2.0}
V.MV.COND = NUMERICS["cond"]
K16 = V.K16
HARD = NUMERICS["hard"]
READ = (("A1", 1), ("A2", 2))
B_PS = {"L": -19 / 6, "c": -23 / 3, "Y": 3.5 - 46 / 9}
B_SM = {"L": -19 / 6, "c": -7.0, "Y": 41 / 6}


# ====================================================================== the matching
def light_generators(t):
    """The SM's generators on the scalars and the Weyl fermions, coupling-free: Y = T3R + (B - L)/2, SU(2)_L's T3, a colour one."""
    g4, g2l, g2r = t.ps
    th, tf = t.th, t.tf
    c = math.sqrt(2 / 3)
    return {"Y": (th[20] / g2r + c * th[14] / g4, tf[20] / g2r + c * tf[14] / g4),
            "L": (th[15] / g2l, tf[15] / g2l), "c": (th[V.SU3[0]] / g4, tf[V.SU3[0]] / g4)}


def gauge_thresholds(t, sp):
    th = t.th
    flat = th.reshape(len(th), -1).T
    ws, ns_, wv, nv = sp["w_s"], sp["n_s"], sp["w_v"], sp["n_v"]
    wf, nf = sp["w_f"], sp["n_f"]
    hv, hs, hf = wv > HARD, ws > HARD, wf > HARD
    ln = lambda w, m: 0.5 * np.log(np.where(m, w, 1.0))
    out = {}
    for k, (G, Gf) in light_generators(t).items():
        comm = (np.einsum("ij,ajk->aik", G, th) - np.einsum("aij,jk->aik", th, G)).reshape(len(th), -1).T
        R = np.linalg.lstsq(flat, comm, rcond=None)[0]                    # [G, theta_B] = sum_C R[C, B] theta_C
        Rm = nv @ R @ nv.T
        Tv = -np.diag(Rm @ Rm)
        Gs = ns_ @ G @ ns_.T
        Ts = -np.diag(Gs @ Gs) / 2
        Gm = nf @ Gf @ nf.conj().T
        Tf = np.real(np.diag(Gm @ Gm.conj().T))
        b_ln = -21 / 6 * np.sum(Tv * ln(wv, hv) * hv) + np.sum(Ts * ln(ws, hs) * hs) / 3 + 2 / 3 * np.sum(Tf * ln(wf, hf) * hf)
        t_v = float(np.sum(Tv * hv))
        b_all = float(-11 / 3 * Tv.sum() + Ts.sum() / 3 + 2 / 3 * Tf.sum())
        b_heavy = float(-21 / 6 * t_v + np.sum(Ts * hs) / 3 + 2 / 3 * np.sum(Tf * hf))
        out[k] = {"d_inv": float(-b_ln / (8 * math.pi ** 2) - t_v / (48 * math.pi ** 2)), "T_V": t_v, "b_all": b_all,
                  "b_light": b_all - b_heavy, "comm_res": float(np.abs(flat @ R - comm).max())}
    return out


def top_hard(t, pt, h):
    """The light top's mass squared and its hard self-energy (the mean over its Weyl states, and their spread)."""
    s = math.sqrt(t.s0 ** 2 - pt.C * h * h / (2 * pt.B))
    c = SE.Couplings(pt.background(h, s))
    mf = c.mf
    light = mf[mf < HARD]
    top = light.max()
    st = [i for i, w in enumerate(mf) if abs(w - top) < 1e-6 * top]
    pi = SE.fermion_pi(c, st, hard=HARD)
    ev = np.linalg.eigvalsh(0.5 * (pi + pi.conj().T))
    return top, float(ev.mean()), float((ev.max() - ev.min()) / max(abs(ev.mean()), 1e-300)), len(st)


def matching(t, lam):
    pt = V.Point(t, lam, 0.0)
    c0 = SE.Couplings(pt.background(0.0, t.s0))
    zp = float(SE.scalar_pi(c0, [t.sc.e_h], hard=HARD, deriv=True)[0, 0])
    Z = 1 - zp / K16
    gt = gauge_thresholds(t, c0.sp)
    g, gp, g3, yt = t.sm
    sm_e = [1 / math.sqrt(1 / g ** 2 + gt["L"]["d_inv"]), 1 / math.sqrt(1 / gp ** 2 + gt["Y"]["d_inv"]),
            1 / math.sqrt(1 / g3 ** 2 + gt["c"]["d_inv"])]
    hb = NUMERICS["h_b"]
    ys, spreads, nst = [], [], []
    for h in (hb, hb / 2):
        m2, pi, spread, n = top_hard(t, pt, h)
        ys.append(math.sqrt(2 * (m2 + pi / K16) / (Z * h * h)))
        spreads.append(spread)
        nst.append(n)
    sm_e.append(ys[0])
    heavy = np.concatenate([c0.ms[c0.ms > HARD], c0.mv[c0.mv > HARD]])
    light = np.concatenate([np.abs(c0.ms[c0.ms <= HARD]), c0.mv[c0.mv <= HARD]])
    return {"Z": Z, "sm_e": sm_e, "gauge": gt, "y_dev": abs(ys[0] - ys[1]) / ys[0], "top_spread": max(spreads),
            "top_states": nst, "gap": [float(light.max()), float(heavy.min())]}


# ====================================================================== the reading
def vsm(sm, h, lam, order):
    g, gp, g3, yt = sm
    bg = V.sm_background(h, lam, 0.0, yt, g, gp, g3)
    sp = V.MV.spectrum(bg)
    return V.MV.v1(bg, sp) / K16 if order == 1 else V.MV.v2(bg, sp) / K16 ** 2


def windows(q, hh):
    n, k = NUMERICS["n_q"], NUMERICS["win"]
    los = (0, (n - k) // 2, n - k)
    fits = []
    for lo in los:
        h = hh[lo:lo + k]
        A = np.stack([2 / h ** 2, np.ones(k), h ** 2, h ** 2 * np.log(h ** 2), h ** 4], axis=1)
        c = np.linalg.lstsq(A, q[lo:lo + k], rcond=None)[0]
        fits.append((float(c[1]), float(np.max(np.abs(q[lo:lo + k] - A @ c)))))
    L, r = fits[1]
    spread = max(abs(fits[0][0] - L), abs(fits[2][0] - L))
    return {"L": L, "u": spread + r, "spread": spread, "windows": [f_[0] for f_ in fits]}


def grid(pt):
    hs_ = AM.h_small(pt)
    return np.geomspace(hs_ * NUMERICS["lo"], hs_ * NUMERICS["hi"], NUMERICS["n_q"])


def dvs(pt, order, hs):
    v00 = V.smin(pt, 0.0, order)[0]
    return np.array([V.smin(pt, float(h), order)[0] - v00 for h in hs])


def read_one(t, lam, lt):
    """A1's estimator at lt: L1 in full-theory units."""
    pt = V.point_at(t, lam, lt, 1)
    hs = grid(pt)
    q = 4 * (dvs(pt, 1, hs) - np.array([vsm(t.sm, h, lt, 1) for h in hs])) / hs ** 4
    return windows(q, hs)


def read_draw(t, lam, lt1, lt2, mt):
    Z = mt["Z"]
    out = {}
    if math.isfinite(lt1):
        r1 = read_one(t, lam, lt1)
        out["A1"] = dict(r1, L=r1["L"] / Z ** 2, L_full_h=r1["L"])
    else:
        out["A1"] = None
    if not math.isfinite(lt2):
        out["A2"] = out["A2t"] = None
        return out
    l1 = read_one(t, lam, lt2)["L"]
    pt = V.point_at(t, lam, lt2, 2)
    hs = grid(pt)
    he = math.sqrt(Z) * hs
    d2 = dvs(pt, 2, hs)
    v2t = np.array([vsm(t.sm, h, lt2, 2) for h in hs])
    sub_m = np.array([vsm(mt["sm_e"], x, l1 / Z ** 2, 1) for x in he]) + v2t
    sub_t = np.array([vsm(t.sm, x, l1, 1) for x in hs]) + v2t
    out["A2"] = dict(windows(4 * (d2 - sub_m) / he ** 4, he), L1=l1 / Z ** 2)
    out["A2t"] = windows(4 * (d2 - sub_t) / hs ** 4, hs)
    return out


def match_row(mt):
    g = mt["gauge"]
    return {"Z": mt["Z"], "sm_e": mt["sm_e"], "y_dev": mt["y_dev"], "top_spread": mt["top_spread"], "gap": mt["gap"],
            "top_states": mt["top_states"], "b_all": {k: g[k]["b_all"] for k in g}, "b_light": {k: g[k]["b_light"] for k in g},
            "T_V": {k: g[k]["T_V"] for k in g}, "d_inv": {k: g[k]["d_inv"] for k in g}}


# ====================================================================== the parts
def part_draws(rc, out, yuk, j, n):
    t = V.base_theory(V.Scalars(), rc["sel"])
    rows = []
    for i_, d_ in enumerate(rc["scans"]):
        if i_ % n != j:
            continue
        mt = matching(t, d_["lam"])
        r_ = {"w": d_["w"], "draw": d_["draw"], "match": match_row(mt)}
        r_.update(read_draw(t, d_["lam"], d_["A1"]["lt_c"], d_["A2"]["lt_c"], mt))
        rows.append(r_)
        V.dump(out, f"draws_{j}of{n}", {"rows": rows})
    V.dump(out, f"draws_{j}of{n}", {"rows": rows, "complete": True})


def part_nu(rc, out, yuk, j, n):
    sc = V.Scalars()
    sel = rc["sel"]
    ref = sel["reference"]
    fi = AM.firsts(rc["scans"])
    rows = []
    for i_, row in enumerate(rc["nu"]):
        if i_ % n != j:
            continue
        fit = row["fit"]
        t = V.Theory(sc, ref["ps"], ref["yt"], V.fit_mats(yuk, *fit), V.m_i_of_run(sel, fit[0]))
        lam = fi[row["d"]]["lam"]
        mt = matching(t, lam)
        r_ = {"fit": fit, "d": row["d"], "match": match_row(mt)}
        r_.update(read_draw(t, lam, row["A1"]["lt_c"], row["A2"]["lt_c"], mt))
        rows.append(r_)
        V.dump(out, f"nu_{j}of{n}", {"rows": rows})
    V.dump(out, f"nu_{j}of{n}", {"rows": rows, "complete": True})


def part_holdout(rc, out, yuk):
    sc = V.Scalars()
    sel = rc["sel"]
    pots = {p_["index"]: p_ for p_ in sel["potentials"]}
    fi = AM.firsts(rc["scans"])
    rows = []
    for row in rc["hold"]:
        p_ = pots[row["index"]]
        fit = row["fit"]
        t = V.Theory(sc, p_["ps"], V.sm_yt(p_["M_I"]), V.fit_mats(yuk, *fit), p_["M_I"])
        lam = fi[row["d"]]["lam"]
        mt = matching(t, lam)
        r_ = {"index": row["index"], "fit": fit, "d": row["d"], "match": match_row(mt),
              "A2": read_draw(t, lam, math.nan, row["A2"]["lt_c"], mt)["A2"],
              "kappa1": AM.kappa(t, lam, row["A2"]["lt_c"], 1)}
        rows.append(r_)
    V.dump(out, "holdout", {"rows": rows, "complete": True})


def check_functions():
    """(b): the s-derivatives at s = 0 against Martin's general-s formulas, differentiated numerically."""
    from scipy.integrate import quad
    q = 0.3
    A = lambda x: 0.0 if x == 0 else x * (math.log(x) - q - 1)

    def B(x, y, s):
        if x == 0 and y == 0 and s == 0:
            return 0.0
        return -quad(lambda u: math.log(abs(u * x + (1 - u) * y - u * (1 - u) * s)) - q, 0, 1, limit=200)[0]
    Lx = lambda f, x: (f(x) - f(0.0)) / x

    def bsv(x, y, s):
        return (2 * x - y + 2 * s) * B(x, y, s) + A(x) - 2 * A(y) + Lx(lambda yy: (x + yy - s) * A(yy) - (x - s) ** 2 * B(x, yy, s), y)

    def bvv(x, y, s):
        G = lambda a, b: 0.0 if (a == 0 and b == 0 and s == 0) else a * A(b) + b * A(a) + (2 * s * (a + b) - a * a - b * b - s * s) * B(a, b, s)
        return (-3.5 * B(x, y, s) + 2 + 0.5 * Lx(lambda a: a * B(a, y, s), x) + 0.5 * Lx(lambda b: b * B(x, b, s), y)
                + 0.25 * (G(x, y) - G(0, y) - G(x, 0) + G(0, 0)) / (x * y))

    def bfv(x, v, s):
        return (v - x - s) * B(x, v, s) + A(v) - A(x) + s + Lx(lambda vv: (vv * (s + x) - (x - s) ** 2) * B(x, vv, s) + (x - s) * A(vv), v) / 2
    bfs = lambda x, y, s: ((y - x - s) * B(x, y, s) - A(x) + A(y)) / 2
    bff = lambda x, y, s: (x + y - s) * B(x, y, s) - A(x) - A(y)
    e = 1e-3
    d = lambda f, x, y: (f(x, y, e) - f(x, y, -e)) / (2 * e)
    dev = 0.0
    rel = lambda a, b: abs(a - b) / max(abs(b), 1e-3)
    for x, y in ((2.0, 3.5), (0.7, 5.0), (3.0, 3.0), (5.0, 0.7), (0.0, 4.0), (1.3, 0.2)):
        dev = max(dev, rel(SE.B1(x, y), d(B, x, y)), rel(SE.bfs_d(x, y, q), d(bfs, x, y)), rel(SE.bff(x, y, q)[1], d(bff, x, y)),
                  rel(SE.bsv(x, y, q)[1], d(bsv, x, y)), rel(SE.bfv_d(x, y, q), d(bfv, x, y)), rel(SE.bsv(x, y, q)[0], bsv(x, y, 0.0)))
        if x > 0:
            dev = max(dev, rel(SE.bvv(x, y, q)[1], d(bvv, x, y)), rel(SE.bvv(x, y, q)[0], bvv(x, y, 0.0)))
    return dev


def check_sm():
    """(a): the self-energies on the SM."""
    lam, m2, yt, g, gp, gs = 0.13, -0.3, 0.9, 0.62, 0.36, 1.1
    phi, eh = 1.3, np.array([0.0, 1.0, 0.0, 0.0])
    bg = lambda p, gp_=gp, gs_=gs: V.sm_background(p, lam, m2, yt, g, gp_, gs_)
    dev_pi = 0.0
    for q in (0.0, 0.7):
        e = 1e-3
        f = lambda p: V.MV.v1(bg(p), q=q)
        d2 = (f(phi + e) - 2 * f(phi) + f(phi - e)) / e ** 2
        pi = SE.scalar_pi(SE.Couplings(bg(phi)), [eh], q=q)[0, 0]
        dev_pi = max(dev_pi, abs(pi - d2) / abs(d2))
    c = SE.Couplings(bg(phi))
    dz = SE.scalar_pi(c, [eh], q=1.0, deriv=True)[0, 0] - SE.scalar_pi(c, [eh], q=0.0, deriv=True)[0, 0]
    dev_z = abs(dz + (3 * yt ** 2 - 9 / 4 * g ** 2 - 3 / 4 * gp ** 2))
    c = SE.Couplings(bg(phi, 0.0, 0.0))
    mt2 = yt ** 2 * phi ** 2 / 2
    st = [i for i, w in enumerate(c.mf) if abs(w - mt2) < 1e-9]
    dp = SE.fermion_pi(c, st, q=1.0) - SE.fermion_pi(c, st, q=0.0)
    ev = np.linalg.eigvalsh(0.5 * (dp + dp.conj().T))
    dev_t = float(np.max(np.abs(ev + 1.5 * yt ** 2 * mt2)))
    return {"pi": dev_pi, "z": dev_z, "top": dev_t, "n_top": len(st)}


def part_checks(rc, out, yuk):
    sc = V.Scalars()
    t = V.base_theory(sc, rc["sel"])
    res = {"a": check_sm(), "b": check_functions()}
    import so10_flavour as S
    vc = S.vector_threshold_constants(S.so10_chains()["PS+15"])["M_I"]
    res["c_sim"] = [float(x) for x in vc]
    fi = AM.firsts(rc["scans"])
    d0 = fi[0]
    pt = V.point_at(t, d0["lam"], d0["A2"]["lt_c"], 2)
    h0 = 5e-3
    hs = h0 * (1 + np.linspace(-0.05, 0.05, 11))
    y = np.array([pt.w2(h, t.s0, insertion=False) for h in hs])
    x = (hs / h0) ** 2
    res["e"] = float(np.max(np.abs(y - np.polyval(np.polyfit(x, y, 4), x))))
    V.dump(out, "checks", res)


# ====================================================================== the report
def report(rc, out):
    t0 = time.perf_counter()
    sel = rc["sel"]
    pots = sel["potentials"]
    draws = {(r_["w"], r_["draw"]): r_ for r_ in AM.gather(out, "draws")}
    nu = AM.gather(out, "nu")
    amb = rc["amb"]
    stab = {tuple(r_["fit"]): r_["kappa1"] for r_ in amb["stab"]}
    k_nu = {(tuple(r_["fit"]), r_["d"]): r_["kappa1"] for r_ in amb["nu"]}
    hold = V.load(out, "holdout")["rows"]
    ck = V.load(out, "checks")
    scans = {(d_["w"], d_["draw"]): d_ for d_ in rc["scans"]}
    fi = AM.firsts(rc["scans"])
    lines = []
    w_ = lines.append
    bar = "=" * 110
    w_(bar)
    w_("PS+15's VACUUM AT M_I AT TWO LOOPS WITH THE LIGHT THEORY MATCHED AT ONE LOOP (theory/ps15_vacuum_matched.py)")
    w_(bar)
    w_(f"  The full run of theory/ps15_vacuum_two_loop.py (its cache): {len(scans)} heavy-quartic draws, {len(rc['nu'])}"
       f" neutrino tasks, {len(rc['hold'])} full calculations; {len(pots)} potentials, {len(AM.all_fits(sel))} fits.")
    w_("")
    w_("THE ONE-LOOP MATCHING AT M_I (top alone, every draw)")
    w_("-" * 110)
    ms = [draws[k]["match"] for k in scans]
    sm_t = rc["sm_tree"]
    arr = lambda f: np.array([f(m_) for m_ in ms])
    for name, i_ in (("g", 0), ("g'", 1), ("g3", 2), ("y_t", 3)):
        r = arr(lambda m_: m_["sm_e"][i_] / sm_t[i_] - 1)
        w_(f"  {name:3s}: tree {sm_t[i_]:.5f}; matched/tree - 1 from {r.min():+.2e} to {r.max():+.2e} (median {np.median(r):+.2e})")
    z = arr(lambda m_: m_["Z"] - 1)
    w_(f"  Z_h - 1 from {z.min():+.2e} to {z.max():+.2e} (median {np.median(z):+.2e})")
    gap = arr(lambda m_: m_["gap"][1])
    w_(f"  the lightest heavy mass^2 (M_I units) from {gap.min():.2e}; light masses^2 at h = 0 at most {arr(lambda m_: m_['gap'][0]).max():.1e}")
    w_("")
    w_("THE MATCHED COUPLING L AND ITS AMBIGUITY u AT EACH DRAW'S CRITICAL POINT (top alone)")
    w_("-" * 110)
    ok_crit = {key: {k: (d_[k]["region"] == "II" or abs(d_[k].get("pmin", math.inf)) < AM.NUMERICS["pmin_ok"])
                     for k, _ in READ} for key, d_ in scans.items()}
    for w in V.WIDTHS:
        ks = [key for key in scans if key[0] == w]
        w_(f"  w = {w}: {len(ks)} draws")
        for k in ("A1", "A2", "A2t"):
            u = np.array([draws[key][k]["u"] for key in ks if draws[key][k] is not None])
            w_(f"    {k:3s}: u 1/6, 1/2, 5/6 quantiles {V.q_(u, 1/6):.1e} {V.q_(u, .5):.1e} {V.q_(u, 5/6):.1e}")
        dm = np.array([draws[key]["A2"]["L"] - draws[key]["A2t"]["L"] for key in ks if draws[key]["A2"] is not None])
        w_(f"    the matching's shift A2 - A2t: quantiles {V.q_(dm, 1/6):+.1e} {V.q_(dm, .5):+.1e} {V.q_(dm, 5/6):+.1e}")
        old = np.array([amb["draws"][key]["A2"]["delta"] for key in ks if amb["draws"][key]["A2"] is not None])
        w_(f"    (the earlier reading's delta, A2: median {V.q_(old, .5):.1e})")
    w_("")
    w_("THE NEUTRINO SECTOR (additive, where kappa1 > 0): delta_nu(fit) and its ambiguity")
    w_("-" * 110)
    dnu = {}
    for k in ("A1", "A2", "A2t"):
        per = {}
        for r_ in nu:
            b_ = draws[(fi[r_["d"]]["w"], fi[r_["d"]]["draw"])]
            if k_nu[(tuple(r_["fit"]), r_["d"])] <= 0 or r_[k] is None or b_[k] is None:
                continue
            per.setdefault(tuple(r_["fit"]), []).append((r_[k]["L"] - b_[k]["L"], r_[k]["u"] + b_[k]["u"]))
        dnu[k] = {}
        for f_, v_ in per.items():
            x = np.array([a for a, _ in v_])
            dnu[k][f_] = (float(np.median(x)), max(b for _, b in v_) + (x.max() - x.min()) / 2)
        x = np.array([v_[0] for v_ in dnu[k].values()])
        u = np.array([v_[1] for v_ in dnu[k].values()])
        w_(f"  {k:3s}: {len(x)} of {len(AM.all_fits(sel))} fits have delta_nu; delta_nu {V.q_(x, 0):+.1e} to {V.q_(x, 1):+.1e}"
           f" (median {V.q_(x, .5):+.1e}); ambiguity median {V.q_(u, .5):.1e}, max {V.q_(u, 1):.1e}")
    w_("")
    w_("REGION S (cached)")
    w_("-" * 110)
    rs = rc["rs"]
    s_ok = {}
    for p_ in pots:
        sub = [r_ for r_ in rs if r_["h"] <= 0.2 * p_["M_I"] * (1 + 1e-9)]
        s_ok[p_["index"]] = (min(r_["leff2"] for r_ in sub) >= 0, min(r_["leff1"] for r_ in sub) >= 0)
    w_(f"  holds for {sum(a for a, _ in s_ok.values())} of {len(pots)} potentials at two loops,"
       f" {sum(b for _, b in s_ok.values())} at one loop")
    w_("")
    w_("THE VERDICT PER POTENTIAL AND DRAW: pass (margin above the ambiguity), fail, or undecided")
    w_("-" * 110)
    word = {}
    for k in ("A1", "A2", "A2t"):
        crit = "A1" if k == "A1" else "A2"
        n_all, n_none, counts = 0, 0, []
        for p_ in pots:
            s_good = s_ok[p_["index"]][1 if k == "A1" else 0]
            st = []
            for key in scans:
                if not s_good:
                    st.append("fail")
                    continue
                if draws[key][k] is None or not ok_crit[key][crit]:
                    st.append("undecided")
                    continue
                lk, uk = draws[key][k]["L"], draws[key][k]["u"]
                fs = []
                for f_ in p_["fits"]:
                    f_ = tuple(f_)
                    if stab[f_][f"{key[0]}:{key[1]}"] <= 0:
                        fs.append("fail")
                    elif f_ not in dnu[k]:
                        fs.append("undecided")
                    else:
                        m = p_["lambda_SM"] - lk - dnu[k][f_][0]
                        u = uk + dnu[k][f_][1]
                        fs.append("pass" if m > u else "fail" if m < -u else "undecided")
                st.append("pass" if "pass" in fs else "fail" if all(x == "fail" for x in fs) else "undecided")
            c = (st.count("pass"), st.count("fail"), st.count("undecided"))
            counts.append(c)
            n_all += c[0] == len(st)
            n_none += c[1] == len(st)
        cp = np.array(counts, float) / len(scans)
        w_(f"  {k:3s}: per potential, the fraction of draws passing {cp[:, 0].min():.2f}-{cp[:, 0].max():.2f}"
           f" (median {np.median(cp[:, 0]):.2f}), failing {cp[:, 1].min():.2f}-{cp[:, 1].max():.2f}"
           f" (median {np.median(cp[:, 1]):.2f}), undecided {cp[:, 2].min():.2f}-{cp[:, 2].max():.2f}"
           f" (median {np.median(cp[:, 2]):.2f})")
        w_(f"      every draw passes for {n_all} of {len(pots)} potentials; every draw fails for {n_none}")
        n_s = sum(a for a, _ in s_ok.values()) if k != "A1" else sum(b for _, b in s_ok.values())
        word[k] = "FAILED" if n_s == 0 or n_none == len(pots) else "PASSED" if n_all > 0 else "TRADED"
    w_(f"  RESULT: the neutrino row is {word['A2']} at two loops with the one-loop matching (reading A2): "
       + {"FAILED": "no potential keeps the vacuum at any decided draw.",
          "PASSED": "some potential keeps the vacuum at every draw, beyond the ambiguity.",
          "TRADED": "no potential keeps the vacuum at every draw beyond the ambiguity, and not every draw fails;"
                    " the heavy quartics absorb it."}[word["A2"]])
    w_(f"  (A1: {word['A1']}; A2t, the matching off: {word['A2t']})")
    w_("")
    w_("SELF-CHECKS")
    w_("-" * 110)
    res = []

    def add(name, ok, detail):
        res.append((name, bool(ok), detail))
    a = ck["a"]
    add("(a) martin_se on the SM: Pi(0) = V1'' (1e-5 rel.), Pi''s and the top's scale dependence (1e-9)",
        a["pi"] < 1e-5 and a["z"] < 1e-9 and a["top"] < 1e-9 and a["n_top"] == 6,
        f"{a['pi']:.1e}, {a['z']:.1e}, {a['top']:.1e}")
    add("(b) the loop functions' s-derivatives against Martin's general-s formulas (1e-6 rel.)", ck["b"] < 1e-6, f"max {ck['b']:.1e}")
    all_m = ms + [r_["match"] for r_ in nu]
    dev_b = max(max(abs(m_["b_all"][k] - B_PS[k]), abs(m_["b_light"][k] - B_SM[k])) for m_ in all_m for k in B_PS)
    tv = ms[0]["T_V"]
    gut = [0.6 * tv["Y"], tv["L"], tv["c"]]
    dev_t = max(abs(x - y) for x, y in zip(gut, ck["c_sim"]))
    dev_tv = max(abs(m_["T_V"][k] - ms[0]["T_V"][k]) for m_ in all_m for k in B_PS)
    add("(c) the indices: Pati-Salam's b from every state, the SM's from the light ones (every draw and task), T_V = the sim's (1e-9)",
        dev_b < 1e-9 and dev_t < 1e-9 and dev_tv < 1e-9, f"{dev_b:.1e}, {dev_t:.1e}, {dev_tv:.1e}")
    yd = max(m_["y_dev"] for m_ in all_m)
    ts = max(m_["top_spread"] for m_ in all_m)
    add("(d) y_e at h_b and h_b/2 (1e-6 rel.) and one hard self-energy for the top's six states (1e-5 rel.)",
        yd < 1e-6 and ts < 1e-5 and all(m_["top_states"] == [6, 6] for m_ in all_m), f"{yd:.1e}, {ts:.1e}")
    add("(e) round-off: V2 near h = 5e-3 departs from a quartic in h^2 by < 1e-15 (COND = 1e-2)", ck["e"] < 1e-15, f"{ck['e']:.1e}")
    dev_f = [(draws[(d_["w"], d_["draw"])]["A2"]["spread"], draws[(d_["w"], d_["draw"])]["A2t"]["spread"]) for d_ in fi.values()]
    add("(f) the matching does not worsen the h-independence: A2's window spread <= A2t's + 1e-5 (three test draws)",
        all(a_ <= b_ + 1e-5 for a_, b_ in dev_f), "; ".join(f"{a_:.1e} vs {b_:.1e}" for a_, b_ in dev_f))
    dev_g, n_un = [], 0
    for r_ in hold:
        b_ = draws[(fi[r_["d"]]["w"], fi[r_["d"]]["draw"])]
        f_ = tuple(r_["fit"])
        if r_["kappa1"] <= 0 or r_["A2"] is None or f_ not in dnu["A2"]:
            n_un += 1
            continue
        tol = r_["A2"]["u"] + b_["A2"]["u"] + dnu["A2"][f_][1] + 3e-4
        dev_g.append((abs(r_["A2"]["L"] - b_["A2"]["L"] - dnu["A2"][f_][0]), tol))
    add("(g) the additive neutrino model against the six full calculations (kappa1 > 0), within their ambiguities + 3e-4",
        len(dev_g) > 0 and all(a_ <= b_ for a_, b_ in dev_g),
        f"{len(dev_g)} compared, {n_un} without a vacuum or delta_nu; " + "; ".join(f"{a_:.1e} vs {b_:.1e}" for a_, b_ in dev_g))
    for name, ok, detail in res:
        w_(f"  [{'PASS' if ok else 'FAIL'}] {name}  ({detail})")
    w_(bar)
    w_(f"  {sum(ok for _, ok, _ in res)}/{len(res)} checks pass")
    w_(bar)
    w_(f"Elapsed: {time.perf_counter() - t0:.0f} s")
    print("\n".join(lines))


def run_cache(cache, amb_dir):
    rc = AM.run_cache(cache)
    rc["amb"] = {"draws": {(r_["w"], r_["draw"]): r_ for r_ in AM.gather(amb_dir, "draws")},
                 "nu": AM.gather(amb_dir, "nu"), "stab": AM.gather(amb_dir, "stab")}
    return rc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True, help="theory/ps15_vacuum_two_loop.py's run cache (read only)")
    ap.add_argument("--amb", required=True, help="theory/ps15_vacuum_two_loop_ambiguity.py's cache (read only)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--yuk", required=True)
    ap.add_argument("--fine", required=True)
    ap.add_argument("--part")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rc = run_cache(a.cache, a.amb)
    if a.part is None:
        rc["sm_tree"] = list(V.sm_from_ps(rc["sel"]["reference"]["ps"], rc["sel"]["reference"]["yt"]))
        report(rc, a.out)
        return 0
    kind, *rest = a.part.split(":")
    if kind in ("draws", "nu"):
        {"draws": part_draws, "nu": part_nu}[kind](rc, a.out, a.yuk, int(rest[0]), int(rest[1]))
    elif kind == "holdout":
        part_holdout(rc, a.out, a.yuk)
    elif kind == "checks":
        part_checks(rc, a.out, a.yuk)
    else:
        raise SystemExit(f"unknown part {a.part}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
