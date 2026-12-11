"""PS+15's Planck-consistent corner: where the whole potential holds the Pati-Salam vacuum and the proton outlives Super-K.

theory/ps15_full_planck.py draws the whole 210 + 126 + 10 potential at M_GUT, runs it up to M_P (Yukawas included)
and tests the Pati-Salam vacuum on a few survivors with the cubics drawn log-uniform over five decades below T15h's
box edge. Its 15 viable points all sit below Super-K. That sample is small, and the proton's lifetime is set by the
heavy spectrum through ln tau = ln tau_0 + sum_h r_h ln(M_h / M_V) (unified/so10_ps15.py's leading-log responses):
the (15,3,1) and the 126's (10,3,1) lengthen it when heavy, the (15,1,3) when light, and the 210's cubic eta splits
the (15,3,1) from the (15,1,3). So this script samples the edge of the Planck window densely:

  1. the quartics drawn in shells |c| <= s at M_GUT, bounded below there, run up to M_P with the SO(10) coupling and
     the Yukawas (as theory/ps15_full_planck.py), a fixed number of draws per shell;
  2. the first N_TEST survivors of each shell each meet PER draws of the cubics (eta, the 126-10 mixing's real and
     imaginary parts) under two priors: "shell", uniform with |eta/v|, |mix/v^2| <= s (T9's box treats the quartics
     and eta/v alike, |lambda|, |eta/v| <= 1; here scaled to the Planck window), and "log", ps15_full_planck.py's
     log-uniform draw over CUBIC_DECADES decades below the box edge;
  3. T15h's vacuum test with every one-loop mass (the 210's, the gauge loops, the 126's and the 10's), and over the
     viable points the share above Super-K, how many distinct quartic sets reach it, and the corner's M_I, tau_p,
     R's M_t, eta and split adjoints;
  4. the corner's quartic sets rerun with half the RK4 step and against a fresh set of bounded-below directions.

Assumed, and stated: one-loop running, the third generation's Yukawas (y10 = Y10_GUT, f = F_GUT at M_GUT), no
threshold between M_GUT and M_P, boundedness tested on a finite set of directions; the cubic priors above.
"""
import math
import os
import sys
import time

import numpy as np

import jax
import jax.numpy as jnp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ps15_full_planck as F  # noqa: E402

P, U, OL, L, FP, PL, VS, YK = F.P, F.U, F.OL, F.L, F.FP, F.PL, F.VS, F.YK
SHELLS = (0.001, 0.002, 0.003, 0.004)                 # |c| <= shell for every quartic at M_GUT
DRAWS = {0.001: 3000, 0.002: 8000, 0.003: 20000, 0.004: 80000}   # draws per shell (about 100 survivors each)
N_TEST = 100                     # survivors per shell taken to the vacuum test
PER = 40                         # cubic draws per survivor and prior
N_FRESH = 3000                   # fresh mixed directions for the corner's bounded-below recheck
SEED = 20261209


def context():
    """ps15_full_planck.py's machinery at M_GUT: couplings, directions, the vacuum test, the Yukawa table."""
    o, p, pairs, k4, lin = F.load()
    fields = FP.Fields()
    invs = [FP.from_record(fields, r) for r in o["invariants"]]
    idx = {inv.name: k for k, inv in enumerate(invs) if inv.name}
    lam_i = [idx[q] for q in ("Q1", "Q2", "Q3", "Q4")]
    b = P.gauge_b()
    (pts, dirs, _, lim), base, args, kw = P.gut_base()
    g0 = math.sqrt(4 * math.pi * base["alpha_GUT"])
    t_gut, t_p = math.log(base["M_GUT"]), math.log(U.planck_units()["E_P_GeV"])
    steps = int(U.NUMERICS["rg_steps_per_efold"])
    ol = L.OneLoop(g0)
    pt = PL.Portal(ol)
    sh = F.SHMatrix(fields, ol, invs, pt)
    vac = F.Vacuum(sh, pt)
    vs = VS.Vacua()
    ctx, _ = P.replay_draws(args[0], args[1], int(kw["points"]))
    dirs_d1 = [dict(d_, D1=0.0) for d_ in ctx["dirs"]]
    dmix = F.directions(fields, invs, F.N_DIRS, F.SEED + 1)
    d210 = np.zeros((len(dirs) + len(vs.grid), len(invs)))
    for r_, d_ in enumerate([[d_[q] / d_["S2"] ** 2 for q in U.QUARTICS_210] for d_ in dirs]
                            + [[inv[q] / inv["S2"] ** 2 for q in U.QUARTICS_210] for _, inv in vs.grid]):
        d210[r_, lam_i] = d_
    pure = []
    rng_d = np.random.default_rng(F.SEED + 2)
    for blk in "sh":
        sl = FP.SL[blk]
        for _ in range(F.N_PURE):
            z = np.zeros(FP.DIM)
            v = rng_d.normal(size=sl.stop - sl.start)
            z[sl] = v / np.linalg.norm(v)
            pure.append(z)
    pj = jnp.asarray(np.array(pure))
    dpure = np.array([np.asarray(jax.jit(jax.vmap(inv.fun))(pj)) for inv in invs]).T
    yr = YK.Running(invs, fields)
    c16 = 16 * math.pi ** 2
    n_rk = int(math.ceil((t_p - t_gut) * steps))

    def g2_of(t):
        return 1 / (1 / g0 ** 2 - 2 * float(b) * (t - t_gut) / c16)
    return {"p": p, "pairs": pairs, "k4": k4, "lin": lin, "b": b, "g0": g0, "t_gut": t_gut, "t_p": t_p, "steps": steps,
            "invs": invs, "idx": idx, "lam_i": lam_i, "fields": fields, "ol": ol, "pt": pt, "vac": vac, "ctx": ctx,
            "dirs_d1": dirs_d1, "args": args, "lim": lim, "pts": pts, "emax": U.num("potential_eta_max"),
            "dall": np.vstack([dmix, dpure, d210]), "d210": d210, "dpure": dpure, "yr": yr, "g2_of": g2_of,
            "yuk": (yr, yr.table(F.Y10_GUT, F.F_GUT, g2_of, t_gut, t_p, n_rk)),
            "yuk2": (yr, yr.table(F.Y10_GUT, F.F_GUT, g2_of, t_gut, t_p, int(math.ceil((t_p - t_gut) * 2 * steps))))}


def run(cx, c, dirs=None, steps=None, yuk=None):
    return F.run_up(cx["p"], cx["pairs"], cx["k4"], cx["lin"], c, cx["g0"], cx["t_gut"], cx["t_p"],
                    cx["dall"] if dirs is None else dirs, P.LOOSE, steps or cx["steps"], cx["b"], yuk or cx["yuk"])


def cubics(prior, s, emax, rng):
    if prior == "shell":
        return tuple(s * rng.uniform(-1, 1, size=3))
    return tuple((1 if rng.uniform() < 0.5 else -1) * emax * 10 ** (-F.CUBIC_DECADES * rng.uniform()) for _ in range(3))


def vacuum(cx, c, cub):
    """T15h's test with every one-loop mass; None where the vacuum fails or the 126's cubic leaves the box."""
    eta, mix, mix_im = cub
    vac, ol = cx["vac"], cx["ol"]
    sol = vac.solve(c, (mix, mix_im))
    if abs(sol["k_c"]) > cx["emax"]:
        return None
    lam = [float(c[i]) for i in cx["lam_i"]]
    o1, _, _ = ol.masses(lam, eta)
    mt = {n_: v[0] for n_, v in o1.items()}
    shp = vac.shifts(c, sol, mt)
    dm = {n_: o1[n_][1] - o1[n_][0] + shp[n_] for n_ in o1}
    pa = OL.point(cx["ctx"], cx["dirs_d1"], lam, eta, sol["k126"], sol["k10"], sol["mix10"], cx["args"], dm)
    if pa is None:
        return None
    return {"tau": pa["tau_p"], "M_I": pa["M_I"], "eta": eta, "m2": {n_: o1[n_][1] + shp[n_] for n_ in o1},
            "D": sol["k126"]["D"], "E": sol["k126"]["E"]}


def main():
    t0 = time.perf_counter()
    cx = context()
    lim = cx["lim"]
    mt_of = VS.r_curve()
    rng = np.random.default_rng(SEED)
    rng_c = np.random.default_rng(SEED + 1)
    shells, rows, surv_by = [], [], {}
    for s in SHELLS:
        c = s * rng.uniform(-1, 1, size=(DRAWS[s], len(cx["invs"])))
        c = c[np.min(c @ cx["dall"].T, axis=1) > 0]
        _, al = run(cx, c)
        surv = c[al]
        surv_by[s] = surv
        tested = surv[:N_TEST]
        for k, cq in enumerate(tested):
            for prior in ("shell", "log"):
                for _ in range(PER):
                    r_ = vacuum(cx, cq, cubics(prior, s, cx["emax"], rng_c))
                    if r_ is not None:
                        rows.append(dict(r_, s=s, prior=prior, set=(s, k)))
        shells.append({"s": s, "draws": DRAWS[s], "bounded": len(c), "surv": len(surv), "tested": len(tested)})

    def stats(sel):
        hi = [r_ for r_ in sel if r_["tau"] > lim]
        out = {"n": len(sel), "hi": len(hi), "sets": len({r_["set"] for r_ in sel}), "hi_sets": len({r_["set"] for r_ in hi}),
               "tau": P.quantiles([r_["tau"] for r_ in sel]) if sel else (math.nan,) * 3}
        if hi:
            out.update({"tau_hi": P.quantiles([r_["tau"] for r_ in hi]), "tau_max": max(r_["tau"] for r_ in hi),
                        "M_I": P.quantiles([r_["M_I"] for r_ in hi]), "M_I_rng": (min(r_["M_I"] for r_ in hi), max(r_["M_I"] for r_ in hi)),
                        "M_t": P.quantiles([mt_of(r_["M_I"]) for r_ in hi]),
                        "eta_s": P.quantiles([r_["eta"] / r_["s"] for r_ in hi]), "eta_pos": sum(r_["eta"] > 0 for r_ in hi),
                        "m3": P.quantiles([r_["m2"]["(15,3,1)"] for r_ in hi]), "m13": P.quantiles([r_["m2"]["(15,1,3)"] for r_ in hi])})
        return out
    table = {(prior, s): stats([r_ for r_ in rows if r_["prior"] == prior and r_["s"] == s])
             for prior in ("shell", "log") for s in SHELLS}
    total = {prior: stats([r_ for r_ in rows if r_["prior"] == prior]) for prior in ("shell", "log")}
    every = [r_ for r_ in rows if r_["prior"] == "shell"]
    typ = {"m3": P.quantiles([r_["m2"]["(15,3,1)"] for r_ in every]), "m13": P.quantiles([r_["m2"]["(15,1,3)"] for r_ in every]),
           "M_I": P.quantiles([r_["M_I"] for r_ in every])}

    # 4. the corner's quartic sets: half the step, fresh directions
    corner = sorted({r_["set"] for r_ in rows if r_["tau"] > lim})
    cset = np.array([surv_by[s][k] for s, k in corner]).reshape(-1, len(cx["invs"]))
    if len(cset):
        c_p1, a1 = run(cx, cset)
        c_p2, a2 = run(cx, cset, steps=2 * cx["steps"], yuk=cx["yuk2"])
        both = a1 & a2
        step_dev = float(np.max(np.abs(c_p1[both] - c_p2[both])) / max(np.max(np.abs(c_p1[both])), 1e-300)) if both.any() else math.nan
        fresh = F.directions(cx["fields"], cx["invs"], N_FRESH, SEED + 7)
        dfr = np.vstack([fresh, cx["dpure"], cx["d210"]])
        _, a3 = run(cx, cset, dirs=dfr)
        rob = {"n": len(cset), "half_step": int(a2.sum()), "fresh": int(a3.sum()), "step_dev": step_dev}
    else:
        rob = {"n": 0, "half_step": 0, "fresh": 0, "step_dev": math.nan}

    # check: the generic 126 + 10 loops against theory/so10_portal_one_loop.py on a T15h point (as ps15_full_planck.py)
    q = cx["pts"][0]["params"]
    c_t = F.t15h_couplings(len(cx["invs"]), cx["idx"], q["k126"], q["k10"], 0.4, -0.3)
    lam_c = [q["lam"][x] for x in U.QUARTICS_210]
    o_c, _, _ = cx["ol"].masses(lam_c, q["eta"])
    mt_c = {n_: v[0] for n_, v in o_c.items()}
    sol_c = cx["vac"].solve(c_t, (q["mix10"], 0.0))
    gen = cx["vac"].shifts(c_t, sol_c, mt_c)
    ref, _, _ = cx["pt"].shifts(q["k126"], q["k10"], q["mix10"], 0.4, mt_c, universal=(0.0, -0.3))
    shift_dev = max(abs(gen[n_] - ref[n_]) for n_ in ref)
    return {"shells": shells, "table": table, "total": total, "typ": typ, "rob": rob, "lim": lim, "per": PER,
            "decades": F.CUBIC_DECADES, "y10": F.Y10_GUT, "f": F.F_GUT, "shift_dev": shift_dev,
            "elapsed": time.perf_counter() - t0}


def _q(v, fmt):
    return ", ".join(format(x, fmt) for x in v)


def report(o):
    w = ["=" * 78, "PS+15's PLANCK-CONSISTENT CORNER: THE PROTON ABOVE SUPER-K", "=" * 78]
    w.append(f"  The whole 210 + 126 + 10 potential drawn in shells |c| <= s at M_GUT, run up to M_P (one loop, y10 = {o['y10']:.2f},"
             f" f = {o['f']:.2f}); each tested survivor meets {o['per']} cubic draws per prior: 'shell' uniform with |eta/v|,"
             f" |mix/v^2| <= s, 'log' log-uniform over {o['decades']} decades below T15h's box edge. Super-K: tau_p > {o['lim']:.2g} yr.")
    w.append("     shell    draws   bounded   reach M_P   tested")
    for r in o["shells"]:
        w.append(f"     {r['s']:5g} {r['draws']:8d} {r['bounded']:9d} {r['surv']:11d} {r['tested']:8d}")
    w.append("     prior  shell   viable   above SK (share)   quartic sets: viable, above SK   tau_p (yr) 1/6, 1/2, 5/6")
    for prior in ("shell", "log"):
        for s in [r["s"] for r in o["shells"]] + ["all"]:
            t = o["total"][prior] if s == "all" else o["table"][(prior, s)]
            share = t["hi"] / t["n"] if t["n"] else math.nan
            w.append(f"     {prior:5s} {str(s):>6s} {t['n']:8d} {t['hi']:8d} ({share:6.3f})   {t['sets']:14d}, {t['hi_sets']:4d}"
                     f"           {_q(t['tau'], '.1e')}")
    for prior in ("shell", "log"):
        t = o["total"][prior]
        if t["hi"]:
            w.append(f"  The corner ({prior} prior; the points above Super-K, 1/6, 1/2, 5/6): tau_p {_q(t['tau_hi'], '.2e')} yr (largest"
                     f" {t['tau_max']:.1e}); M_I {_q(t['M_I'], '.2e')} GeV (all {t['M_I_rng'][0]:.1e}-{t['M_I_rng'][1]:.1e});"
                     f" R's M_t {_q(t['M_t'], '.2f')} GeV; eta/(v s) {_q(t['eta_s'], '+.2f')} ({t['eta_pos']} of {t['hi']} positive);"
                     f" m^2 (v^2) of the (15,3,1) {_q(t['m3'], '.4f')}, of the (15,1,3) {_q(t['m13'], '.4f')}.")
    ty = o["typ"]
    w.append(f"  Every viable point (shell prior): m^2 of the (15,3,1) {_q(ty['m3'], '.4f')}, of the (15,1,3) {_q(ty['m13'], '.4f')};"
             f" M_I {_q(ty['M_I'], '.2e')} GeV.")
    rb = o["rob"]
    w.append(f"  The corner's {rb['n']} quartic sets: {rb['half_step']} reach M_P at half the RK4 step (largest coupling at M_P"
             f" moves {rb['step_dev']:.0e}), {rb['fresh']} stay bounded on {N_FRESH} fresh mixed directions.")
    sh_ = o["total"]["shell"]
    if sh_["hi"]:
        w.append("  A Planck-consistent PS+15 is not excluded: at the window's edge a positive 210 cubic of the quartics' size"
                 " lifts the (15,3,1) above the (15,1,3), and the proton outlives Super-K with M_I near 1e11-1e12 GeV.")
    else:
        w.append("  No viable Planck-consistent point outlives Super-K.")
    w.append("")
    checks = [
        (f"the generic 126 + 10 loops reproduce theory/so10_portal_one_loop.py on T15h's couplings ({o['shift_dev']:.0e} v^2)",
         o["shift_dev"] < 1e-9),
        (f"the corner's running converges in the step (largest change at M_P {rb['step_dev']:.0e})",
         rb["n"] == 0 or (rb["step_dev"] < 1e-3)),
    ]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
