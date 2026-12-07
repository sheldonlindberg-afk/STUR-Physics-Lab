"""PS+15's GUT spectrum with the 126's and the 10's couplings to the 210 in the 210's loops and running.

theory/ps15_one_loop_masses.py and theory/ps15_planck_running.py left out the 126's and the 10's portal couplings.
This script puts them in (theory/so10_portal_one_loop.py), with T15h's own couplings (the 126's cubic, D and E, the
10's kappa_10 and the 126-10 mixing) and the two the tree masses never needed: F, which is the 126's universal
coupling (|phi|^2 S^dag S; F = 0.1 n exactly on the self-dual 126), and the 10's (|phi|^2 H^dag H), each drawn as T15h
draws the others, uniform in its box. The universal couplings move only the radial (1,1,1).

  1. T15h's 384 viable points with the 210's masses at one loop, the 126 and 10 loops now included;
  2. their running up from M_GUT with the portals' part of the 210's beta functions, the portals held at their M_GUT
     values: how far up each stays perturbative and bounded (the 210 alone: within a fraction of an e-fold);
  3. the box-at-M_P draws (rescue) and the Planck-conditioned shells of theory/ps15_one_loop_masses.py, the one-loop
     masses now with the portal loops.

Assumed, and stated: the portals do not run (in 2 over the fraction of an e-fold where the 210 fails; their own beta
functions need the 126's and the 10's self-couplings, not part of T15h's potential); the Planck condition in 3 is the
210's alone; the 126's and the 10's own masses stay at tree level; the global-vacuum test is not applied.
"""
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ps15_one_loop_masses as OL  # noqa: E402
import ps15_planck_running as P  # noqa: E402
import ps15_vacuum_spectrum as VS  # noqa: E402
import so10_210_one_loop as L  # noqa: E402
import so10_portal_one_loop as PL  # noqa: E402

U = P.U
THRESH = OL.THRESH
SEED_F, SEED_UNI = 31, 37         # offsets from potential_seed for the new couplings' streams


class PortalRunner(P.Runner):
    """Part A's runner with a constant extra term (the frozen portals' part) in 16 pi^2 beta_a."""

    extra = np.zeros(4)

    def rhs(self, y):
        out = super().rhs(y)
        out[:4] += self.extra / (16 * math.pi ** 2)
        return out


def portal_beta(pcoef, w):
    """16 pi^2 delta beta_a = sum P[a][(k,l)] w_k w_l (w over PL.QUART)."""
    return sum(np.asarray(c) * w[k] * w[l] for (k, l), c in pcoef.items())


def weights(pt, k126, k10, k_f, k_n, k_10n):
    w, _, _ = pt.couplings(k126, k10, 0.0, k_f)
    return {"D": w["D"], "E": w["E"], "F": w["F"], "n": k_n, "10": k10, "10n": k_10n}


def main():
    t0 = time.perf_counter()
    bet, b = P.exact_betas(), P.gauge_b()
    (pts, dirs, t15h, lim), base, args, kw = P.gut_base()
    m_gut, a_gut = base["M_GUT"], base["alpha_GUT"]
    g0 = math.sqrt(4 * math.pi * a_gut)
    ol = L.OneLoop(g0)
    pt = PL.Portal(ol)
    vac = VS.Vacua()
    dirs_n = [[d_[q] / d_["S2"] ** 2 for q in U.QUARTICS_210] for d_ in dirs]
    grid_n = [[inv[q] / inv["S2"] ** 2 for q in U.QUARTICS_210] for _, inv in vac.grid]
    t_gut, t_p = math.log(m_gut), math.log(U.planck_units()["E_P_GeV"])
    steps = int(U.NUMERICS["rg_steps_per_efold"])
    ctx, draws = P.replay_draws(args[0], args[1], int(kw["points"]))
    dirs_d1 = [dict(d_, D1=0.0) for d_ in ctx["dirs"]]
    mt_of = VS.r_curve()
    lmax, emax = U.num("potential_lambda_max"), U.num("potential_eta_max")
    rng_f = U._UniformStream(int(U.num("potential_seed")) + SEED_F)
    rng_u = U._UniformStream(int(U.num("potential_seed")) + SEED_UNI)

    # checks on one T15h point
    prm = pts[0]["params"]
    lam_c = [prm["lam"][q] for q in U.QUARTICS_210]
    o_c, _, _ = ol.masses(lam_c, prm["eta"])
    mt_c = {n_: v[0] for n_, v in o_c.items()}
    k_f_c = 0.5
    spec = np.sort(pt.tree_spectrum(prm["k126"], prm["k10"], prm["mix10"], k_f_c))
    c126, light = pt.c126, pt.light
    m126 = {r_: sum(prm["k126"][k] * (c126[r_][k] - c126[light][k]) / pt.scale[k] for k in prm["k126"]) for r_ in c126}
    m_h6, m_s6 = -prm["k10"], m126["(6,1,1)"]
    tr_, det_ = m_h6 + m_s6, m_h6 * m_s6 - prm["mix10"] ** 2
    root = math.sqrt(max(tr_ * tr_ / 4 - det_, 0))
    expect = np.sort([0.0] * 34 + [m126["(15,2,2)"]] * 60 + [m126["(10,3,1)"]] * 30
                     + [tr_ / 2 - root] * 6 + [tr_ / 2 + root] * 6)
    spec_dev = float(np.max(np.abs(spec - expect)))
    sh_c, _, light_c = pt.shifts(prm["k126"], prm["k10"], prm["mix10"], k_f_c, mt_c)
    sh_u, _, _ = pt.shifts(prm["k126"], prm["k10"], prm["mix10"], k_f_c, mt_c, universal=(0.8, -0.6))
    uni_dev = max(abs(sh_u[n_] - sh_c[n_]) for n_ in sh_c if n_ != "(1,1,1)")
    uni_radial = abs(sh_u["(1,1,1)"] - sh_c["(1,1,1)"])
    sh_n, _, _ = pt.shifts(prm["k126"], prm["k10"], prm["mix10"], 0.0, mt_c, universal=(k_f_c, 0.0))
    f_is_n = max(abs(sh_n[n_] - sh_c[n_]) for n_ in sh_c)
    gold_dev = abs(sh_c["(6,2,2)"])
    an, fd = PL.fd_check(pt, prm["k126"], prm["k10"], prm["mix10"], k_f_c)
    pcoef, p_res = PL.beta_portal(pt)
    grid_dev = max(abs(float(x) * 18 - round(float(x) * 18)) / 18 for c in pcoef.values() for x in c)
    pcoef = {kl: np.array([round(float(x) * 18) / 18 for x in c]) for kl, c in pcoef.items()}
    dims = (pcoef[("n", "n")][0], pcoef[("10n", "10n")][0])

    # 1. T15h's points at one loop with the portal loops
    rows, extra_draw = [], []
    for p_ in pts:
        q = p_["params"]
        lam = [q["lam"][x] for x in U.QUARTICS_210]
        o1, _, _ = ol.masses(lam, q["eta"])
        mt = {n_: v[0] for n_, v in o1.items()}
        k_f = rng_f.uniform(-lmax, lmax)
        k_10n = rng_u.uniform(-lmax, lmax)
        extra_draw.append((k_f, k_10n))
        sh, _, _ = pt.shifts(q["k126"], q["k10"], q["mix10"], k_f, mt, universal=(0.0, k_10n))
        sh0, _, _ = pt.shifts(q["k126"], q["k10"], q["mix10"], 0.0, mt)
        dm210 = {n_: v[1] - v[0] for n_, v in o1.items()}
        dm_all = {n_: dm210[n_] + sh[n_] for n_ in dm210}
        dm_f0 = {n_: dm210[n_] + sh0[n_] for n_ in dm210}
        res = {k: OL.point(ctx, dirs_d1, lam, q["eta"], q["k126"], q["k10"], q["mix10"], args, d)
               for k, d in (("one210", dm210), ("all", dm_all), ("allF0", dm_f0))}
        rows.append({"res": res, "sh": sh, "dm210": dm210, "tree": mt})
    tr15 = [p_ for p_ in pts]

    def usum(sel):
        return {"n": len(sel), "M_I": P.quantiles([p_["M_I"] for p_ in sel]), "tau": P.quantiles([p_["tau_p"] for p_ in sel]),
                "superk": sum(p_["tau_p"] > lim for p_ in sel) / len(sel) if sel else math.nan,
                "M_t": P.quantiles([mt_of(p_["M_I"]) for p_ in sel])}
    part1 = {"tree": usum(tr15)}
    for k in ("one210", "all", "allF0"):
        part1[k] = usum([r_["res"][k] for r_ in rows if r_["res"][k] is not None])
    part1["portal_shift"] = {n_: P.quantiles([r_["sh"][n_] for r_ in rows]) for n_ in THRESH + ("(1,1,1)",)}
    part1["portal_vs_210"] = {n_: P.quantiles([abs(r_["sh"][n_]) / max(abs(r_["dm210"][n_]), 1e-300) for r_ in rows])
                              for n_ in THRESH}

    # 2. running up with the frozen portals
    run = PortalRunner(bet, b, dirs_n, grid_n)
    reach = {"none": [], "portal": [], "portal_uni": []}
    ratio = []
    for p_, (k_f, k_10n) in zip(pts, extra_draw):
        q = p_["params"]
        lam = [q["lam"][x] for x in U.QUARTICS_210]
        lam_a = np.array(lam)
        quad = np.array([lam_a[i] * lam_a[j] for i, j in bet["pairs"]])
        self_b = bet["M"] @ quad
        for key, (kf, k10n) in (("none", (None, None)), ("portal", (0.0, 0.0)), ("portal_uni", (k_f, k_10n))):
            run.extra = np.zeros(4) if kf is None else portal_beta(pcoef, weights(pt, q["k126"], q["k10"], kf, 0.0, k10n))
            if key == "portal_uni":
                ratio.append(float(np.max(np.abs(run.extra)) / np.max(np.abs(self_b))))
            fail, _ = run.run(lam, g0, t_gut, t_p)
            box = [f for f in (fail["box"], fail["bounded"]) if f is not None]
            loose = [f for f in (fail["loose"], fail["bounded"]) if f is not None]
            reach[key].append((min(box) if box else math.inf, min(loose) if loose else math.inf))
    part2 = {}
    for key, v in reach.items():
        part2[key] = {"box": P.quantiles([math.exp(x[0]) for x in v]), "loose": P.quantiles([math.exp(x[1]) for x in v]),
                      "reach_box": sum(x[0] == math.inf for x in v), "reach_loose": sum(x[1] == math.inf for x in v)}
    part2["ratio"] = P.quantiles(ratio)

    # 3a. rescue of the box-at-M_P sets, with the portals (T15h's draws, cycling; F drawn)
    lam_p = np.array([d_[0] for d_ in draws])
    lam_g, alive = P.run_down(bet, b, lam_p, g0, t_gut, t_p, dirs_n, grid_n, steps, bound=P.LOOSE)
    idx = np.nonzero(alive)[0][:OL.SAMPLE["rescue_sets"]]
    resc = {"tested": len(idx), "tree": 0, "one210": 0, "all": 0, "gap": []}
    for c_, i in enumerate(idx):
        _, _, k126, k10, mix10 = draws[c_ % len(draws)]
        k_f, k_10n = rng_f.uniform(-lmax, lmax), rng_u.uniform(-lmax, lmax)
        o1, _, _ = ol.masses(list(lam_g[i]), 0.0)
        mt = {n_: v[0] for n_, v in o1.items()}
        sh, _, _ = pt.shifts(k126, k10, mix10, k_f, mt, universal=(0.0, k_10n))
        names = ("(15,1,1)", "(10,2,2)", "(1,1,1)")
        resc["tree"] += all(o1[n_][0] > 0 for n_ in names)
        resc["one210"] += all(o1[n_][1] > 0 for n_ in names)
        resc["all"] += all(o1[n_][1] + sh[n_] > 0 for n_ in names)
        resc["gap"].append(min(o1[n_][1] + sh[n_] for n_ in ("(15,1,1)", "(10,2,2)")))

    # 3b. the Planck-conditioned shells (theory/ps15_one_loop_masses.py's Part 3), the portal loops added
    rng = U._UniformStream(int(U.num("potential_seed")) + 29)
    stats, cpts, cyc, prev = [], [], 0, 0.0
    for s_, n_draw in zip(P.SHELLS, P.N_SHELL):
        lam = np.array([[rng.uniform(-s_, s_) for _ in range(4)] for _ in range(n_draw)])
        shell = np.max(np.abs(lam), axis=1) > prev
        n_shell = int(shell.sum())
        vol = (2 * s_) ** 4 - (2 * prev) ** 4
        pre = shell & (np.min(lam @ np.array(dirs_n).T, axis=1) > 0)
        cand = np.nonzero(pre)[0]
        ok = P.run_up(bet, b, lam[cand], g0, t_gut, t_p, dirs_n, grid_n, steps, P.LOOSE) if len(cand) else np.zeros(0, bool)
        surv = cand[ok]
        used = surv[:OL.SAMPLE["shell_sets"]]
        w = vol / n_shell * (len(surv) / len(used)) / OL.SAMPLE["pair"] if len(used) else 0.0
        cnt = {"one210": 0, "all": 0}
        for i in used:
            for _ in range(OL.SAMPLE["pair"]):
                _, eta, k126, k10, mix10 = draws[cyc % len(draws)]
                cyc += 1
                k_f, k_10n = rng_f.uniform(-lmax, lmax), rng_u.uniform(-lmax, lmax)
                o1, _, _ = ol.masses(list(lam[i]), eta)
                mt = {n_: v[0] for n_, v in o1.items()}
                sh, _, _ = pt.shifts(k126, k10, mix10, k_f, mt, universal=(0.0, k_10n))
                dm210 = {n_: v[1] - v[0] for n_, v in o1.items()}
                p1 = OL.point(ctx, dirs_d1, lam[i], eta, k126, k10, mix10, args, dm210)
                p2 = OL.point(ctx, dirs_d1, lam[i], eta, k126, k10, mix10, args,
                              {n_: dm210[n_] + sh[n_] for n_ in dm210})
                cnt["one210"] += p1 is not None
                if p2 is not None:
                    cnt["all"] += 1
                    cpts.append({"M_I": p2["M_I"], "tau_p": p2["tau_p"], "w": w})
        stats.append({"s": s_, "planck": len(surv), "pairs": len(used) * OL.SAMPLE["pair"], **cnt})
        prev = s_
    ws = [p_["w"] for p_ in cpts]
    cond = {"n": len(cpts), "n_eff": (sum(ws) ** 2 / sum(x * x for x in ws)) if cpts else 0.0,
            "M_I": P.wquantiles([p_["M_I"] for p_ in cpts], ws), "tau": P.wquantiles([p_["tau_p"] for p_ in cpts], ws),
            "superk": sum(p_["w"] for p_ in cpts if p_["tau_p"] > lim) / sum(ws) if cpts else math.nan,
            "M_t": P.wquantiles([mt_of(p_["M_I"]) for p_ in cpts], ws)}
    return {"spec_dev": spec_dev, "uni_dev": uni_dev, "uni_radial": uni_radial, "f_is_n": f_is_n, "gold_dev": gold_dev, "fd": (an, fd), "p_res": p_res,
            "grid_dev": grid_dev, "dims": dims, "pcoef": pcoef, "mix_sv": pt.mix_sv, "n": len(pts), "part1": part1,
            "part2": part2, "rescue": resc, "alive_down": int(alive.sum()), "stats": stats, "cond": cond,
            "t_gut": t_gut, "m_p": math.exp(t_p), "elapsed": time.perf_counter() - t0}


def _q(v, fmt):
    return ", ".join(format(x, fmt) for x in v)


def _fr(x):
    n = round(x * 18)
    from fractions import Fraction
    f = Fraction(n, 18)
    return str(f.numerator) if f.denominator == 1 else f"{f.numerator}/{f.denominator}"


def report(o):
    w = ["=" * 78, "PS+15: THE 126's AND THE 10's COUPLINGS TO THE 210 IN ITS LOOPS AND ITS RUNNING", "=" * 78]
    w.append("  The 126 (self-dual 5-form) and the complex 10 at S = H = 0: one Hermitian 136 x 136 mass matrix on (S, H*),"
             " with T15h's couplings (cubic, D, E, kappa_10, mix) and two it never needed: F (the 126's universal coupling)"
             " and the 10's universal one.")
    w.append("  The portals' part of the 210's beta functions, 16 pi^2 delta beta_a = sum P_a[k,l] w_k w_l (w: the couplings"
             " in T15h's units; nonzero entries, Q1..Q4):")
    for (k, l), c in o["pcoef"].items():
        if np.any(np.abs(c) > 0):
            w.append(f"     {k:3s} {l:3s}  " + ", ".join(f"{_fr(float(x)):>5s}" for x in c))
    w.append("  (the sum is Tr M_126^2 + Tr M_10^2 >= 0: along every 210 direction the portals push the quartic potential up"
             " as mu grows.)")
    w.append("  (F and n are one coupling, F = 0.1 n on the self-dual 126: in these units their rows coincide; only F is drawn.)")
    w.append("")
    p1 = o["part1"]
    w.append(f"  1. T15h's {o['n']} viable points, the 210's masses at one loop with the portal loops (F and the 10's"
             " universal coupling drawn uniform in the box; they move only the (1,1,1)):")
    w.append("     the portal loops' part of m^2 (v^2), 1/6, 1/2, 5/6, and its size against the 210 + gauge loops' part:")
    for n_, q in p1["portal_shift"].items():
        rel = p1["portal_vs_210"].get(n_)
        w.append(f"       {n_:9s} {_q(q, '+.4f')}" + (f"    |portal| / |210 + gauge|: {_q(rel, '.2f')}" if rel else ""))
    w.append("     condition                n    M_I (GeV) 1/6, 1/2, 5/6       tau_p (yr) 1/6, 1/2, 5/6      >SK    R's M_t")
    for nm, k in (("tree (T15h)", "tree"), ("one loop, 210 + gauge", "one210"), ("+ portal loops", "all"),
                  ("+ portal loops, no universal", "allF0")):
        s = p1[k]
        w.append(f"     {nm:22s} {s['n']:4d}   {_q(s['M_I'], '.1e')}   {_q(s['tau'], '.1e')}   {100 * s['superk']:3.0f} %  "
                 + _q(s["M_t"], ".2f"))
    a, c = p1["tree"], p1["all"]
    w.append(f"     median tau_p {a['tau'][1]:.1e} -> {c['tau'][1]:.1e} yr; ln tau's 1/6-5/6 width"
             f" {math.log(a['tau'][2] / a['tau'][0]):.2f} -> {math.log(c['tau'][2] / c['tau'][0]):.2f}.")
    w.append("")
    p2 = o["part2"]
    w.append("  2. T15h's points run up from M_GUT, the portals held at their M_GUT values. Where each first leaves the box"
             " (|lambda| <= 1) or 4 pi, or becomes unbounded, 1/6, 1/2, 5/6 (GeV), and how many reach M_P:")
    for nm, k in (("210 alone", "none"), ("+ T15h's portals", "portal"), ("+ the universal ones", "portal_uni")):
        s = p2[k]
        w.append(f"     {nm:24s} box {_q(s['box'], '.2e')} ({s['reach_box']} reach M_P);  4 pi {_q(s['loose'], '.2e')}"
                 f" ({s['reach_loose']})")
    w.append(f"     The portals' part of beta at M_GUT against the 210's own quartic part (largest entries), 1/6, 1/2, 5/6:"
             f" {_q(p2['ratio'], '.2f')}.")
    held = p2["portal_uni"]["reach_loose"] == 0 and p2["none"]["reach_loose"] == 0
    if held:
        w.append("     With the portals none of the points reaches M_P either: T15h's order-one 210 is still not"
                 " Planck-consistent. (Holding the portals is good to the fraction of an e-fold in which the 210 fails.)")
    w.append("")
    r_ = o["rescue"]
    w.append(f"  3. The box at M_P ({o['alive_down']} draws perturbative down to M_GUT; the first {r_['tested']}, eta = 0, each with"
             " one of T15h's portal draws and F): (15,1,1), (10,2,2), (1,1,1) all non-tachyonic")
    w.append(f"     at tree level {r_['tree']}, one loop (210 + gauge) {r_['one210']}, with the portal loops {r_['all']};"
             " the larger shortfall with the portals, 1/6, 1/2, 5/6: "
             + _q(P.quantiles([-x for x in r_["gap"]]), ".3f") + " v^2.")
    w.append("     T15h's prior conditioned on the 210 staying perturbative and bounded up to M_P (its own running), with the"
             " portal loops:")
    w.append("       shell   sets reaching M_P   pairs tested   viable (210 + gauge)   viable (+ portals)")
    for s in o["stats"]:
        w.append(f"       {s['s']:5g}   {s['planck']:16d}   {s['pairs']:12d}   {s['one210']:20d}   {s['all']:17d}")
    c = o["cond"]
    if c["n"]:
        w.append(f"     {c['n']} viable with the portal loops (n_eff {c['n_eff']:.1f}): M_I {_q(c['M_I'], '.1e')} GeV,"
                 f" tau_p {_q(c['tau'], '.1e')} yr, R's M_t {_q(c['M_t'], '.2f')} GeV.")
    else:
        w.append("     None is viable with the portal loops.")
    if c["n_eff"] < 20:
        w.append("     Too few points for a band. A Planck-consistent PS+15 needs the portals' own running"
                 " (the 126's and the 10's self-couplings) before it can say more.")
    w.append("")
    w.append("  T15h counts the colour triplets as for a real 10 (three real 6's: two mixed, one at the 126's mass);"
             " PS+15's 10 is complex (Part V2), and the mass matrix above gives four real 6's, two at each mixed"
             f" eigenvalue (the mixing's singular values: {_q(o['mix_sv'], '.0f')}). Its proton band uses the former.")
    w.append("")
    checks = [
        ("the 136 x 136 tree spectrum reproduces T15h's 126 masses and the 10-126 triplet mixing (< 1e-9)",
         o["spec_dev"] < 1e-9),
        (f"the universal couplings move only the radial (1,1,1) (others < 1e-12 v^2; the (1,1,1) by {o['uni_radial']:.3f})",
         o["uni_dev"] < 1e-12 and o["uni_radial"] > 1e-6),
        (f"F is the 126's universal coupling: k_F and k_n = k_F give the same masses ({o['f_is_n']:.0e} v^2)",
         o["f_is_n"] < 1e-12),
        ("the Goldstones (6,2,2) stay massless with the portal loops (< 1e-12 v^2)", o["gold_dev"] < 1e-12),
        (f"the complex divided-difference second derivative matches a finite difference ({o['fd'][0]:.5f} vs"
         f" {o['fd'][1]:.5f}; < 1e-4 relative)", abs(o["fd"][0] - o["fd"][1]) < 1e-4 * abs(o["fd"][1])),
        (f"the portals' beta closes on Q1..Q4 (residual {o['p_res']:.0e}) on the 1/18 grid (deviation {o['grid_dev']:.0e})",
         o["p_res"] < 1e-10 and o["grid_dev"] < 1e-8),
        (f"the universal portals' Q1 coefficients are the fields' dimensions ({o['dims'][0]:g}, {o['dims'][1]:g} = 126, 10)",
         o["dims"] == (126.0, 10.0)),
    ]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
