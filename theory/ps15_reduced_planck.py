"""PS+15's GUT scalars up to the reduced Planck mass: is the proton band the same at one and at two loops?

theory/ps15_planck_two_loop.py and theory/ps15_strong_scale.py: the 29 quartics of the whole 210 + 126 + 10
potential have a pole set by the gauge terms, at 1.3-1.6e19 GeV at one loop and 2.4-2.6e18 GeV at two, so asking
them to stay perturbative to M_P = 1.22e19 GeV selects at one loop and excludes everything at two: no selection
that survives the loop order. Here the cutoff is the reduced Planck mass M_P / sqrt(8 pi) = 2.4e18 GeV, the scale
where gravity's own couplings (E / M_P,red)^2 reach one, and the question is whether, with it, one and two loops
give the same window and the same proton:

  1. the corner script's procedure (theory/ps15_planck_corner.py: shells |c| <= s at M_GUT, bounded below there,
     run up with the Yukawas, |c| <= 4 pi and bounded below all the way) with the run ending at M_P,red, at one loop
     and at two (theory/so10_full_beta2.json's gauge and gauge-scalar terms, the coupling's b2);
  2. up to N_TEST survivors per shell and order meet PER cubic draws in the quartics' shell (the corner's prior),
     the same cubics for a quartic set whichever order it survives, and T15h's vacuum test with one-loop masses.

Assumed, and stated: the cutoff (the reduced Planck mass; theory/ps15_planck_two_loop.py has M_P); two-loop gauge
and gauge-scalar terms only (no lambda^3, no two-loop Yukawa terms); the couplings at M_GUT as at one loop; no
threshold between M_GUT and the cutoff; boundedness on a finite set of directions; the cubic prior.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
import ps15_planck_corner as C  # noqa: E402
import ps15_planck_two_loop as T  # noqa: E402

F, P, U, VS = C.F, C.P, C.U, C.VS
BETA2 = T.BETA2
SHELLS = (0.002, 0.004, 0.007, 0.01, 0.015, 0.02)   # |c| <= s for every quartic at M_GUT
DRAWS = 6000                       # draws per shell (about 3 % are bounded below, whatever s)
N_TEST = 100                       # survivors per shell and order taken to the vacuum test
PER = 40                           # cubic draws per quartic set (the quartics' shell)
SEED = 20261211


def cutoff_context(cx, t_cut, g2_two):
    """The corner context with the run ending at t_cut: one-loop and two-loop Yukawa tables on [t_GUT, t_cut]."""
    yr, t_gut, steps = cx["yr"], cx["t_gut"], cx["steps"]
    n1 = int(math.ceil((t_cut - t_gut) * steps))
    n2 = int(math.ceil((t_cut - t_gut) * 2 * steps))
    one = dict(cx, t_p=t_cut, yuk=(yr, yr.table(F.Y10_GUT, F.F_GUT, cx["g2_of"], t_gut, t_cut, n1)),
               yuk2=(yr, yr.table(F.Y10_GUT, F.F_GUT, cx["g2_of"], t_gut, t_cut, n2)))
    two = {"yuk": (yr, yr.table(F.Y10_GUT, F.F_GUT, g2_two, t_gut, t_cut, n1)),
           "yuk2": (yr, yr.table(F.Y10_GUT, F.F_GUT, g2_two, t_gut, t_cut, n2))}
    return one, two


def main():
    t0 = time.perf_counter()
    with open(BETA2, encoding="utf-8") as fh:
        b2j = json.load(fh)
    cx = C.context()
    n = len(cx["invs"])
    assert [inv.label() for inv in cx["invs"]] == b2j["labels"], "the two-loop betas belong to another invariant set"
    two = (np.array(b2j["K2"]), np.array(b2j["L2"]), np.array(b2j["P2"]))
    zero = (np.zeros(n), np.zeros((n, n)), np.zeros_like(two[2]))
    t_gut, t_p = cx["t_gut"], cx["t_p"]
    t_cut = t_p - 0.5 * math.log(8 * math.pi)
    g2_two = T.coupling(cx["g0"], t_gut, t_p, float(cx["b"]), float(b2j["b2"]))
    c1, y2 = cutoff_context(cx, t_cut, g2_two)
    lim = cx["lim"]
    mt_of = VS.r_curve()
    rng = np.random.default_rng(SEED)
    shells, rows = [], []
    cache = {}
    zero_dev, probe = 0.0, []
    for si, s in enumerate(SHELLS):
        c = s * rng.uniform(-1, 1, size=(DRAWS, n))
        c = c[np.min(c @ cx["dall"].T, axis=1) > 0]
        _, a1 = C.run(c1, c)
        _, a2 = T.run_up2(c1, two, c, g2_two, y2["yuk"])
        if si == 0:
            cz, az = T.run_up2(c1, zero, c, cx["g2_of"], c1["yuk"])
            c_ref, _ = C.run(c1, c)
            zero_dev = float(np.max(np.abs(cz - c_ref))) + float(np.sum(az != a1))
        probe.extend(c[k] for k in np.flatnonzero(a2)[:20])          # step-convergence probe: 20 two-loop survivors
        tested = {"one": np.flatnonzero(a1)[:N_TEST], "two": np.flatnonzero(a2)[:N_TEST]}
        for k in sorted(set(tested["one"].tolist()) | set(tested["two"].tolist())):
            rng_c = np.random.default_rng([SEED + 1, si, int(k)])
            res = []
            for _ in range(PER):
                r_ = C.vacuum(cx, c[k], C.cubics("shell", s, cx["emax"], rng_c))
                if r_ is not None:
                    res.append(r_)
            cache[(si, int(k))] = res
        for order in ("one", "two"):
            for k in tested[order]:
                for r_ in cache[(si, int(k))]:
                    rows.append(dict(r_, s=s, order=order, set=(si, int(k))))
        shells.append({"s": s, "bounded": len(c), "one": int(a1.sum()), "two": int(a2.sum()), "both": int((a1 & a2).sum()),
                       "t_one": len(tested["one"]), "t_two": len(tested["two"])})

    def stats(sel):
        hi = [r_ for r_ in sel if r_["tau"] > lim]
        out = {"n": len(sel), "hi": len(hi), "sets": len({r_["set"] for r_ in sel}), "hi_sets": len({r_["set"] for r_ in hi}),
               "tau": P.quantiles([r_["tau"] for r_ in sel]) if sel else (math.nan,) * 3}
        if hi:
            out.update({"tau_hi": P.quantiles([r_["tau"] for r_ in hi]), "M_I": P.quantiles([r_["M_I"] for r_ in hi]),
                        "M_t": P.quantiles([mt_of(r_["M_I"]) for r_ in hi]), "eta_pos": sum(r_["eta"] > 0 for r_ in hi)})
        return out
    table = {(o_, s): stats([r_ for r_ in rows if r_["order"] == o_ and r_["s"] == s]) for o_ in ("one", "two") for s in SHELLS}
    total = {o_: stats([r_ for r_ in rows if r_["order"] == o_]) for o_ in ("one", "two")}
    # step convergence of the two-loop run on some survivors
    if probe:
        pr = np.array(probe)
        p1, q1 = T.run_up2(c1, two, pr, g2_two, y2["yuk"])
        p2_, q2 = T.run_up2(c1, two, pr, g2_two, y2["yuk2"], steps=2 * cx["steps"])
        both = q1 & q2
        step_dev = float(np.max(np.abs(p1[both] - p2_[both])) / max(np.max(np.abs(p1[both])), 1e-300)) if both.any() else math.nan
        step_lost = int(np.sum(q1 != q2))
    else:
        step_dev, step_lost = math.nan, 0
    return {"shells": shells, "table": table, "total": total, "lim": lim, "t_gut": t_gut, "t_cut": t_cut, "t_p": t_p,
            "zero_dev": zero_dev, "step_dev": step_dev, "step_lost": step_lost, "n_probe": len(probe),
            "g_cut": (math.sqrt(cx["g2_of"](t_cut)), math.sqrt(g2_two(t_cut))), "elapsed": time.perf_counter() - t0}


def _q(v, fmt):
    return ", ".join(format(x, fmt) for x in v)


def report(o):
    w = ["=" * 78, "PS+15's GUT SCALARS TO THE REDUCED PLANCK MASS: ONE LOOP AGAINST TWO", "=" * 78]
    w.append(f"  Cutoff M_P / sqrt(8 pi) = {math.exp(o['t_cut']):.2e} GeV ({o['t_cut'] - o['t_gut']:.2f} e-folds above M_GUT"
             f" {math.exp(o['t_gut']):.2e}); g there {o['g_cut'][0]:.3f} at one loop, {o['g_cut'][1]:.3f} at two. {DRAWS} draws"
             f" per shell, the bounded-below ones run up; up to {N_TEST} survivors per shell and order meet {PER} cubic draws"
             " in the quartics' shell (the same cubics for a set whichever order it survives).")
    w.append("     shell  bounded  reach the cutoff: one loop, two loops, both    viable (above Super-K): one loop, two loops")
    for r in o["shells"]:
        a, b = o["table"][("one", r["s"])], o["table"][("two", r["s"])]
        w.append(f"     {r['s']:5g} {r['bounded']:8d} {r['one']:22d} {r['two']:10d} {r['both']:6d}"
                 f"   {a['n']:16d} ({a['hi']:4d}) {b['n']:9d} ({b['hi']:4d})")
    for o_, nm in (("one", "one loop"), ("two", "two loops")):
        t = o["total"][o_]
        line = (f"  {nm}: {t['n']} viable from {t['sets']} quartic sets, tau_p (1/6, 1/2, 5/6) {_q(t['tau'], '.2e')} yr;"
                f" {t['hi']} above Super-K ({t['hi_sets']} sets)")
        if t["hi"]:
            line += (f": tau_p {_q(t['tau_hi'], '.2e')} yr, M_I {_q(t['M_I'], '.2e')} GeV, R's M_t {_q(t['M_t'], '.2f')} GeV,"
                     f" {t['eta_pos']} with eta > 0")
        w.append(line + ".")
    w.append("")
    checks = [
        (f"with the two-loop terms off the two-loop integrator reproduces the one-loop run to the cutoff ({o['zero_dev']:.0e})",
         o["zero_dev"] < 1e-12),
        (f"the two-loop running converges in the step ({o['n_probe']} survivors: largest change at the cutoff"
         f" {o['step_dev']:.0e}, {o['step_lost']} change fate)",
         o["n_probe"] == 0 or (o["step_dev"] < 1e-3 and o["step_lost"] == 0)),
    ]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
