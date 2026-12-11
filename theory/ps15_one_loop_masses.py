"""PS+15's GUT spectrum with the 210's heavy masses at one loop.

Part T15h and theory/ps15_planck_running.py take the 210's Pati-Salam multiplets at their tree masses. Where the
quartics are small, as the Planck-consistent ones are (|lambda| <~ 0.1 at M_GUT), the one-loop corrections, from the
SO(10) gauge bosons above all, are of the tree size. This script computes them (theory/so10_210_one_loop.py:
Coleman-Weinberg, Landau gauge, MS-bar at mu = M_GUT, v held, the mass term re-fixed by the one-loop minimum) and:

  1. recomputes T15h's 384 viable points with the one-loop masses (unified/so10_ps15.py's own potential_point, its
     multiplet masses shifted by the one-loop corrections, everything else unchanged): how much the tree band moves;
  2. asks whether one loop rescues the draws that are perturbative from M_P down but tachyonic at tree level
     (theory/ps15_planck_running.py's box at M_P);
  3. redoes the Planck-conditioned sample of T15h's prior (theory/ps15_planck_running.py's Part C: nested shells,
     the 210 perturbative and bounded up to M_P) with the one-loop masses: which points hold the Pati-Salam vacuum, and
     M_I, tau_p and R's M_t over them.

Assumed, and stated: the 126's and the 10's portal loops are left out (as in the running); the masses are the
effective potential's curvatures (zero momentum) except the Goldstone bubble (at p^2 = m^2); the global-vacuum test
stays at tree level and is not applied here; sampling settings (SAMPLE) as stated.
"""
import math
import os
import sys
import time
from contextlib import contextmanager

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ps15_planck_running as P  # noqa: E402
import ps15_vacuum_spectrum as VS  # noqa: E402
import so10_210_one_loop as L  # noqa: E402

U = P.U
SAMPLE = {"rescue_sets": 100000,          # Part 2: box-at-M_P sets tested (of those that stay perturbative)
          "shell_sets": 400,             # Part 3: per shell, at most this many quartic sets that reach M_P
          "pair": 25}                    # Part 3: T15h's draws of the other couplings per set
THRESH = ("(15,1,1)", "(15,3,1)", "(15,1,3)", "(10,2,2)")


@contextmanager
def _extra_invariant():
    old = U.QUARTICS_210
    U.QUARTICS_210 = old + ("D1",)
    try:
        yield
    finally:
        U.QUARTICS_210 = old


def point(ctx, dirs_d1, lam, eta, k126, k10, mix10, args, dm):
    """potential_point with each 210 multiplet's m^2 shifted by dm[name] (one loop), through an extra invariant D1
    (coupling 1, curvature dm, zero along the bounded-below directions)."""
    c2 = dict(ctx)
    c2["curv"] = {n_: dict(c_, D1=dm.get(n_, 0.0)) for n_, c_ in ctx["curv"].items()}
    c2["dirs"] = dirs_d1
    ld = dict(zip(U.QUARTICS_210, (float(x) for x in lam)))
    ld["D1"] = 1.0
    with _extra_invariant():
        return U.potential_point(c2, ld, eta, dict(k126), k10, mix10, args[2], args[3])[2]


def main():
    t0 = time.perf_counter()
    bet, b = P.exact_betas(), P.gauge_b()
    (pts, dirs, t15h, lim), base, args, kw = P.gut_base()
    m_gut, a_gut = base["M_GUT"], base["alpha_GUT"]
    g0 = math.sqrt(4 * math.pi * a_gut)
    ol = L.OneLoop(g0)
    vac = VS.Vacua()
    dirs_n = [[d_[q] / d_["S2"] ** 2 for q in U.QUARTICS_210] for d_ in dirs]
    grid_n = [[inv[q] / inv["S2"] ** 2 for q in U.QUARTICS_210] for _, inv in vac.grid]
    t_gut, t_p = math.log(m_gut), math.log(U.planck_units()["E_P_GeV"])
    steps = int(U.NUMERICS["rg_steps_per_efold"])
    ctx, draws = P.replay_draws(args[0], args[1], int(kw["points"]))
    dirs_d1 = [dict(d_, D1=0.0) for d_ in ctx["dirs"]]
    mt_of = VS.r_curve()

    # checks of the machinery on one T15h point
    p_chk = pts[0]["params"]
    lam_chk = [p_chk["lam"][q] for q in U.QUARTICS_210]
    out_chk, _, _ = ol.masses(lam_chk, p_chk["eta"])
    tree_dev = max(abs(v[0] - (sum(lam_chk[i] * ctx["curv"][n_][q] for i, q in enumerate(U.QUARTICS_210))
                               + p_chk["eta"] * ctx["curv"][n_]["eta"])) for n_, v in out_chk.items())
    gold_dev = max(abs(v[1]) for n_, v in out_chk.items() if n_ == "(6,2,2)")
    an, fd = L.fd_check(ol, lam_chk, p_chk["eta"])

    # 1. T15h's points at one loop
    rows = []
    for p_ in pts:
        lam = [p_["params"]["lam"][q] for q in U.QUARTICS_210]
        eta = p_["params"]["eta"]
        o1, _, _ = ol.masses(lam, eta)
        dm = {n_: v[1] - v[0] for n_, v in o1.items()}
        prm = p_["params"]
        p0 = point(ctx, dirs_d1, lam, eta, prm["k126"], prm["k10"], prm["mix10"], args, {})
        p1 = point(ctx, dirs_d1, lam, eta, prm["k126"], prm["k10"], prm["mix10"], args, dm)
        rows.append({"tree": p0, "one": p1, "rel": {n_: (o1[n_][1] - o1[n_][0]) / o1[n_][0] for n_ in THRESH},
                     "gauge_frac": {n_: o1[n_][2] / (o1[n_][1] - o1[n_][0]) if o1[n_][1] != o1[n_][0] else math.nan
                                    for n_ in THRESH}})
    repro = all(r_["tree"] is not None and abs(r_["tree"]["tau_p"] / p_["tau_p"] - 1) < 1e-12
                and abs(r_["tree"]["M_I"] / p_["M_I"] - 1) < 1e-12 for r_, p_ in zip(rows, pts))
    one = [r_["one"] for r_ in rows if r_["one"] is not None]

    # 2. rescue of the box-at-M_P sets
    lam_p = np.array([d_[0] for d_ in draws])
    lam_g, alive = P.run_down(bet, b, lam_p, g0, t_gut, t_p, dirs_n, grid_n, steps, bound=P.LOOSE)
    idx = np.nonzero(alive)[0][:SAMPLE["rescue_sets"]]
    resc = {"tested": len(idx), "eta_free_ok_tree": 0, "eta_free_ok_one": 0, "worst_gap": []}
    for i in idx:
        o1, _, _ = ol.masses(list(lam_g[i]), 0.0)
        tree_ok = all(o1[n_][0] > 0 for n_ in ("(15,1,1)", "(10,2,2)", "(1,1,1)"))
        one_ok = all(o1[n_][1] > 0 for n_ in ("(15,1,1)", "(10,2,2)", "(1,1,1)"))
        resc["eta_free_ok_tree"] += tree_ok
        resc["eta_free_ok_one"] += one_ok
        resc["worst_gap"].append(min(o1[n_][1] for n_ in ("(15,1,1)", "(10,2,2)")))

    # 3. the Planck-conditioned sample with one-loop masses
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
        used = surv[:SAMPLE["shell_sets"]]
        w = vol / n_shell * (len(surv) / len(used)) / SAMPLE["pair"] if len(used) else 0.0
        n_tree = n_one = 0
        for i in used:
            for _ in range(SAMPLE["pair"]):
                _, eta, k126, k10, mix10 = draws[cyc % len(draws)]
                cyc += 1
                o1, _, _ = ol.masses(list(lam[i]), eta)
                dm = {n_: v[1] - v[0] for n_, v in o1.items()}
                pt = point(ctx, dirs_d1, lam[i], eta, k126, k10, mix10, args, {})
                p1 = point(ctx, dirs_d1, lam[i], eta, k126, k10, mix10, args, dm)
                n_tree += pt is not None
                if p1 is not None:
                    n_one += 1
                    cpts.append({"M_I": p1["M_I"], "tau_p": p1["tau_p"], "w": w, "tree": pt is not None})
        stats.append({"s": s_, "planck": len(surv), "used": len(used), "pairs": len(used) * SAMPLE["pair"],
                      "tree": n_tree, "one": n_one})
        prev = s_

    def wsum(sel):
        ws = [p_["w"] for p_ in sel]
        return {"n": len(sel), "n_eff": (sum(ws) ** 2 / sum(x * x for x in ws)) if sel else 0.0,
                "M_I": P.wquantiles([p_["M_I"] for p_ in sel], ws), "tau": P.wquantiles([p_["tau_p"] for p_ in sel], ws),
                "superk": sum(p_["w"] for p_ in sel if p_["tau_p"] > lim) / sum(ws) if sel else math.nan,
                "M_t": P.wquantiles([mt_of(p_["M_I"]) for p_ in sel], ws)}

    def usum(sel):
        return {"n": len(sel), "M_I": P.quantiles([p_["M_I"] for p_ in sel]), "tau": P.quantiles([p_["tau_p"] for p_ in sel]),
                "superk": sum(p_["tau_p"] > lim for p_ in sel) / len(sel) if sel else math.nan,
                "M_t": P.quantiles([mt_of(p_["M_I"]) for p_ in sel])}
    return {"g": g0, "mu2": ol.mu2, "n_broken": ol.n_broken, "broken_spread": ol.broken_spread,
            "gauge": {n_: 3 * (ol.gauge[n_][1] - ol.gauge["r"][0]) / (64 * math.pi ** 2) for n_ in THRESH + ("(1,1,1)",)},
            "tree_dev": tree_dev, "gold_dev": gold_dev, "fd": (an, fd), "repro": repro,
            "n": len(pts), "t15h_tree": usum([p_ for p_ in pts]), "t15h_one": usum(one),
            "rel": {n_: P.quantiles([r_["rel"][n_] for r_ in rows]) for n_ in THRESH},
            "rescue": resc, "alive_down": int(alive.sum()), "stats": stats,
            "cond_one": wsum(cpts), "cond_one_tree_too": wsum([p_ for p_ in cpts if p_["tree"]]),
            "cond_one_only": sum(1 for p_ in cpts if not p_["tree"]), "lim": lim,
            "elapsed": time.perf_counter() - t0}


def _q(v, fmt):
    return ", ".join(format(x, fmt) for x in v)


def report(o):
    w = ["=" * 78, "PS+15's GUT SPECTRUM WITH THE 210's MASSES AT ONE LOOP", "=" * 78]
    w.append(f"  Coleman-Weinberg, Landau gauge, MS-bar at mu = M_V: the broken (6,2,2) vectors, {o['n_broken']} of them,"
             f" at M_V^2 = {o['mu2']:.6f} v^2 = g^2/2 (T9's M_V).")
    w.append("  The gauge loops' part of the one-loop m^2 (v^2 units; independent of the quartics): "
             + ", ".join(f"{n_} {v:+.5f}" for n_, v in o["gauge"].items()) + ".")
    w.append("  So no 210 multiplet can sit below about sqrt(2 x 0.0018 / g^2) M_V ~ 0.1 M_GUT once the gauge loops are in,"
             " and small tree tachyons can be lifted.")
    w.append("")
    w.append(f"  1. T15h's {o['n']} viable points at one loop. Relative shift of each multiplet's m^2, 1/6, 1/2, 5/6:")
    for n_, q in o["rel"].items():
        w.append(f"       {n_:9s} {_q(q, '+.3f')}")
    a, b = o["t15h_tree"], o["t15h_one"]
    w.append("     condition                n    M_I (GeV) 1/6, 1/2, 5/6       tau_p (yr) 1/6, 1/2, 5/6      >SK    R's M_t")
    for nm, s in (("tree (T15h)", a), ("one loop", b)):
        w.append(f"     {nm:22s} {s['n']:4d}   {_q(s['M_I'], '.1e')}   {_q(s['tau'], '.1e')}   {100 * s['superk']:3.0f} %  "
                 + _q(s["M_t"], ".2f"))
    w.append(f"     ln tau's 1/6-5/6 width {math.log(a['tau'][2] / a['tau'][0]):.2f} ->"
             f" {math.log(b['tau'][2] / b['tau'][0]):.2f}, median {a['tau'][1]:.1e} -> {b['tau'][1]:.1e} yr.")
    w.append("")
    r_ = o["rescue"]
    w.append(f"  2. The box at M_P (theory/ps15_planck_running.py): of {o['alive_down']} draws perturbative down to M_GUT,"
             f" the first {r_['tested']} at eta = 0:")
    w.append(f"     (15,1,1), (10,2,2) and (1,1,1) all non-tachyonic: {r_['eta_free_ok_tree']} at tree level,"
             f" {r_['eta_free_ok_one']} at one loop; the larger of the (15,1,1) and (10,2,2) shortfalls, 1/6, 1/2, 5/6: "
             + _q(P.quantiles([-x for x in r_["worst_gap"]]), ".3f") + " v^2,")
    w.append("     against a gauge lift of 0.002-0.003: " + ("one loop rescues none; order-one quartics at M_P stay excluded."
                                                    if r_["eta_free_ok_one"] == 0 else
                                                    f"one loop rescues {r_['eta_free_ok_one'] - r_['eta_free_ok_tree']}."))
    w.append("")
    w.append("  3. T15h's prior conditioned on the 210 perturbative (|lambda| <= 4 pi) and bounded up to M_P, with one-loop"
             f" masses ({SAMPLE['shell_sets']} sets per shell at most, {SAMPLE['pair']} draws of the other couplings each):")
    w.append("       shell   sets reaching M_P   pairs tested   viable at tree   viable at one loop")
    for st in o["stats"]:
        w.append(f"       {st['s']:5g}   {st['planck']:12d}   {st['pairs']:12d}   {st['tree']:12d}   {st['one']:12d}")
    c, ct = o["cond_one"], o["cond_one_tree_too"]
    w.append(f"     viable at one loop but not at tree level: {o['cond_one_only']}.")
    w.append("     condition                n    M_I (GeV) 1/6, 1/2, 5/6       tau_p (yr) 1/6, 1/2, 5/6      >SK    R's M_t   n_eff")
    for nm, s in (("one loop", c), ("one loop and tree", ct)):
        if s["n"]:
            w.append(f"     {nm:22s} {s['n']:4d}   {_q(s['M_I'], '.1e')}   {_q(s['tau'], '.1e')}   {100 * s['superk']:3.0f} %  "
                     + _q(s["M_t"], ".2f") + f"   {s['n_eff']:.1f}")
        else:
            w.append(f"     {nm:22s} {s['n']:4d}")
    w.append("     As at tree level, the weighted bands rest on a few points near the box's edge (n_eff above): they are set by"
             " the prior, not a prediction.")
    an, fd = o["fd"]
    checks = [("the tree masses equal T9's curvatures at a T15h point (largest deviation < 1e-9)", o["tree_dev"] < 1e-9),
              (f"the broken vectors are 24 and degenerate, at M_V^2 = g^2/2 (spread {o['broken_spread']:.0e})",
               o["n_broken"] == 24 and o["broken_spread"] < 1e-9 and abs(o["mu2"] / (o["g"] ** 2 / 2) - 1) < 1e-12),
              ("the Goldstones (6,2,2) stay massless at one loop (< 1e-12 v^2)", o["gold_dev"] < 1e-12),
              (f"the divided-difference second derivative matches a finite difference ({an:.5f} vs {fd:.5f}; < 1e-4 relative)",
               abs(an / fd - 1) < 1e-4),
              ("with no one-loop shift the patched potential_point reproduces T15h's 384 points exactly", o["repro"])]
    w.append("")
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    return "\n".join(w)


if __name__ == "__main__":
    o = main()
    print(report(o))
    print(f"Elapsed: {o['elapsed']:.1f} s")
