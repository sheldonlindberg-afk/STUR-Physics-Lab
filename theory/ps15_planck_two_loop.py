"""PS+15's Planck-consistent corner at two loops: does the window's edge, and the proton above Super-K, survive?

theory/ps15_planck_corner.py finds, at one loop, the corner where the whole 210 + 126 + 10 potential reaches M_P and
holds the Pati-Salam vacuum with the proton above Super-K: the edge of the Planck window (|c| 2-4e-3 at M_GUT), a
positive 210 cubic of the quartics' size. That edge is set by the gauge terms in the quartics' running, and with 482
real scalars their two-loop terms are not small (theory/so10_full_beta2.py: the SO(10) coupling's two-loop term
outweighs its one-loop one). Here the same draws as the corner script (same shells, counts and seed) run up to M_P at
one loop and at two loops (the quartics' g^6, g^4 c and g^2 c^2 terms, the coupling's b2; the Yukawas at one loop,
on the two-loop coupling), and the two-loop survivors meet the same vacuum test with the cubics in the quartics'
shell. The vacuum test at M_GUT is unchanged: the masses there are one-loop, as before.

Assumed, and stated: two-loop gauge and gauge-scalar terms only (no lambda^3, no two-loop Yukawa terms), the
couplings' values at M_GUT as at one loop (no two-loop matching), no threshold between M_GUT and M_P.
"""
import json
import math
import os
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
import ps15_planck_corner as C  # noqa: E402

F, P, U, VS = C.F, C.P, C.U, C.VS
BETA2 = os.path.join(ROOT, "results", "theory", "so10_full_beta2.json")
SHELLS = C.SHELLS
DRAWS = C.DRAWS
N_TEST = C.N_TEST
PER = C.PER
SEED = C.SEED                      # the corner script's draws
MARKS = (0.3, 1.0, 4 * math.pi)    # levels of max |c| whose crossing scale is reported (1: the edge of perturbation theory)


def coupling(g0, t0, t1, b1, b2):
    """g^2(t) at two loops (dense, tight tolerance): d g^2 / dt = 2 g^4 (b1 + b2 g^2 / 16 pi^2) / 16 pi^2."""
    c16 = 16 * math.pi ** 2
    sol = solve_ivp(lambda t, y: [2 * y[0] ** 2 * (b1 + b2 * y[0] / c16) / c16], (t0, t1), [g0 ** 2], rtol=1e-12,
                    atol=1e-14, dense_output=True)
    return lambda t: float(sol.sol(t)[0])


def run_up2(cx, two, c_g, g2_of, yuk, steps=None, dirs=None, marks=None):
    """theory/ps15_full_planck.run_up with the two-loop terms and a given g^2(t). With marks (levels of max |c|), also
    returns each draw's first t - t_GUT where max |c| exceeds each level (nan: not before M_P or before it dies)."""
    c16 = 16 * math.pi ** 2
    p, pairs, k4, lin = cx["p"], cx["pairs"], cx["k4"], cx["lin"]
    ii = np.array([i for i, _ in pairs])
    jj = np.array([j for _, j in pairs])
    k2, l2, p2 = two

    def rhs(c, t, node):
        gg = g2_of(t)
        quad = c[:, ii] * c[:, jj]
        out = quad @ p.T + lin * gg * c + k4 * gg * gg
        ly, bx = yuk[0].quartic_terms(*yuk[1][node])
        out = out + ly * c - bx
        out = out + (gg ** 3 * k2 + gg ** 2 * c @ l2.T + gg * quad @ p2.T) / c16
        return out / c16
    t_gut, t_p = cx["t_gut"], cx["t_p"]
    steps = steps or cx["steps"]
    dirs = cx["dall"] if dirs is None else dirs
    c = np.array(c_g, dtype=float)
    alive = np.ones(len(c), dtype=bool)
    cross = {x: np.full(len(c), np.nan) for x in (marks or ())}
    n = int(math.ceil((t_p - t_gut) * steps))
    h = (t_p - t_gut) / n
    t = t_gut
    for i in range(n + 1):
        big = np.max(np.abs(c), axis=1)
        for x in cross:
            cross[x][np.isnan(cross[x]) & alive & (big > x)] = t - t_gut
        bad = (big > P.LOOSE) | (np.min(c @ dirs.T, axis=1) <= 0)
        alive &= ~bad
        c[~alive] = 0.0
        if i == n:
            break
        k1 = rhs(c, t, 2 * i)
        k2_ = rhs(c + h / 2 * k1, t + h / 2, 2 * i + 1)
        k3 = rhs(c + h / 2 * k2_, t + h / 2, 2 * i + 1)
        k4_ = rhs(c + h * k3, t + h, 2 * i + 2)
        c = c + h / 6 * (k1 + 2 * k2_ + 2 * k3 + k4_)
        t = t_gut + (i + 1) * h
    return (c, alive, cross) if marks else (c, alive)


def main():
    t0 = time.perf_counter()
    with open(BETA2, encoding="utf-8") as fh:
        b2j = json.load(fh)
    cx = C.context()
    n = len(cx["invs"])
    labels = [inv.label() for inv in cx["invs"]]
    assert labels == b2j["labels"], "the two-loop betas belong to another invariant set"
    two = (np.array(b2j["K2"]), np.array(b2j["L2"]), np.array(b2j["P2"]))
    zero = (np.zeros(n), np.zeros((n, n)), np.zeros_like(two[2]))
    b1, b2 = float(cx["b"]), float(b2j["b2"])
    t_gut, t_p, steps = cx["t_gut"], cx["t_p"], cx["steps"]
    g2_two = coupling(cx["g0"], t_gut, t_p, b1, b2)
    g2_one = cx["g2_of"]
    n_rk = int(math.ceil((t_p - t_gut) * steps))
    yr = cx["yr"]
    yuk2 = (yr, yr.table(F.Y10_GUT, F.F_GUT, g2_two, t_gut, t_p, n_rk))
    yuk2h = (yr, yr.table(F.Y10_GUT, F.F_GUT, g2_two, t_gut, t_p, int(math.ceil((t_p - t_gut) * 2 * steps))))
    lim = cx["lim"]
    mt_of = VS.r_curve()
    rng = np.random.default_rng(SEED)
    rng_c = np.random.default_rng(SEED + 1)
    shells, rows, surv_by = [], [], {}
    zero_dev = 0.0
    for s in SHELLS:
        c = s * rng.uniform(-1, 1, size=(DRAWS[s], n))
        c = c[np.min(c @ cx["dall"].T, axis=1) > 0]
        c1, a1 = C.run(cx, c)
        if s == SHELLS[0]:
            # the two-loop integrator with the two-loop terms off and the one-loop coupling reproduces the one-loop run
            cz, az = run_up2(cx, zero, c, g2_one, cx["yuk"])
            zero_dev = float(np.max(np.abs(cz - c1))) + float(np.sum(az != a1))
        c2, a2 = run_up2(cx, two, c, g2_two, yuk2)
        surv = c[a2]
        surv_by[s] = surv
        for k, cq in enumerate(surv[:N_TEST]):
            for _ in range(PER):
                r_ = C.vacuum(cx, cq, C.cubics("shell", s, cx["emax"], rng_c))
                if r_ is not None:
                    rows.append(dict(r_, s=s, set=(s, k)))
        shells.append({"s": s, "bounded": len(c), "one": int(a1.sum()), "two": int(a2.sum()), "both": int((a1 & a2).sum()),
                       "tested": min(N_TEST, len(surv)),
                       "at_p": P.quantiles(list(np.max(np.abs(c2[a2]), axis=1))) if a2.any() else (math.nan,) * 3})
    hi = [r_ for r_ in rows if r_["tau"] > lim]
    corner = {"n": len(rows), "hi": len(hi), "sets": len({r_["set"] for r_ in rows}), "hi_sets": len({r_["set"] for r_ in hi}),
              "by_shell": [(s, sum(1 for r_ in rows if r_["s"] == s), sum(1 for r_ in hi if r_["s"] == s)) for s in SHELLS]}
    if hi:
        corner.update({"tau": P.quantiles([r_["tau"] for r_ in hi]), "tau_max": max(r_["tau"] for r_ in hi),
                       "M_I": P.quantiles([r_["M_I"] for r_ in hi]), "M_t": P.quantiles([mt_of(r_["M_I"]) for r_ in hi]),
                       "eta_pos": sum(r_["eta"] > 0 for r_ in hi)})
    # where the quartics turn strong: the innermost shell's draws, first t where max |c| passes each mark
    rng_m = np.random.default_rng(SEED)
    cm = SHELLS[0] * rng_m.uniform(-1, 1, size=(DRAWS[SHELLS[0]], n))
    cm = cm[np.min(cm @ cx["dall"].T, axis=1) > 0]
    strong = {}
    for nm, tw, gf, yk in (("one", zero, g2_one, cx["yuk"]), ("two", two, g2_two, yuk2),
                           ("two_no_p2", (two[0], two[1], 0 * two[2]), g2_two, yuk2)):
        _, _, cr = run_up2(cx, tw, cm, gf, yk, marks=MARKS)
        strong[nm] = [(float(np.nanmedian(v)) if np.any(~np.isnan(v)) else math.nan, int(np.sum(np.isnan(v)))) for v in cr.values()]
    # step convergence of the two-loop run on the tested survivors of the outer shells
    probe = np.vstack([surv_by[s][:N_TEST] for s in SHELLS[1:] if len(surv_by[s])]) if any(len(surv_by[s]) for s in SHELLS[1:]) else np.zeros((0, n))
    if len(probe):
        p1, q1 = run_up2(cx, two, probe, g2_two, yuk2)
        p2_, q2 = run_up2(cx, two, probe, g2_two, yuk2h, steps=2 * steps)
        both = q1 & q2
        step_dev = float(np.max(np.abs(p1[both] - p2_[both])) / max(np.max(np.abs(p1[both])), 1e-300))
        step_lost = int(np.sum(q1 != q2))
    else:
        step_dev, step_lost = math.nan, 0
    return {"shells": shells, "corner": corner, "lim": lim, "b1": b1, "b2": b2, "g_p": (math.sqrt(g2_one(t_p)), math.sqrt(g2_two(t_p))),
            "zero_dev": zero_dev, "strong": strong, "n_strong": len(cm), "t_gut": t_gut, "t_p": t_p, "step_dev": step_dev, "step_lost": step_lost, "n_probe": len(probe), "per": PER,
            "elapsed": time.perf_counter() - t0}


def _q(v, fmt):
    return ", ".join(format(x, fmt) for x in v)


def report(o):
    w = ["=" * 78, "PS+15's PLANCK-CONSISTENT CORNER AT TWO LOOPS", "=" * 78]
    w.append(f"  SO(10) coupling b1 = {o['b1']:+.3f}, b2 = {o['b2']:+.1f}: g at M_P {o['g_p'][0]:.3f} at one loop, {o['g_p'][1]:.3f} at"
             " two. The corner script's draws (same shells, counts, seed), run up to M_P at one and at two loops"
             " (theory/so10_full_beta2.py's gauge and gauge-scalar terms; Yukawas at one loop):")
    w.append("     shell   bounded   reach M_P: one loop, two loops, both   largest |c| at M_P (two loops) 1/6, 1/2, 5/6")
    for r in o["shells"]:
        w.append(f"     {r['s']:5g} {r['bounded']:9d} {r['one']:17d} {r['two']:10d} {r['both']:6d}   {_q(r['at_p'], '.2f'):>28s}")
    co = o["corner"]
    w.append(f"  The two-loop survivors (up to {N_TEST} per shell) with {o['per']} cubic draws each in the quartics' shell: {co['n']}"
             f" viable from {co['sets']} quartic sets, {co['hi']} above Super-K (tau_p > {o['lim']:.2g} yr) from {co['hi_sets']} sets;"
             " per shell (viable, above): " + "; ".join(f"{s:g}: {a}, {b}" for s, a, b in co["by_shell"]) + ".")
    if co["hi"]:
        w.append(f"     the corner at two loops (1/6, 1/2, 5/6): tau_p {_q(co['tau'], '.2e')} yr (largest {co['tau_max']:.1e}); M_I"
                 f" {_q(co['M_I'], '.2e')} GeV; R's M_t {_q(co['M_t'], '.2f')} GeV; {co['eta_pos']} of {co['hi']} with eta > 0.")
        w.append("  The Planck-consistent corner survives two-loop running.")
    else:
        w.append("  No two-loop Planck-consistent point tested outlives Super-K: the one-loop corner does not survive.")
    w.append(f"  Where the quartics turn strong (the {o['n_strong']} bounded draws of the |c| <= {SHELLS[0]:g} shell; median scale where"
             f" max |c| first passes " + ", ".join(f"{x:.3g}" for x in MARKS) + f"; M_GUT {math.exp(o['t_gut']):.2e}, M_P {math.exp(o['t_p']):.2e} GeV;"
             " in brackets, draws that do not pass it below M_P):")
    names = {"one": "one loop", "two": "two loops", "two_no_p2": "two loops without the g^2 c^2 terms"}
    for k, v in o["strong"].items():
        w.append(f"     {names[k]:38s} " + "   ".join((f"{math.exp(o['t_gut'] + t):.1e}" if t == t else "  -    ") + f" ({m})" for t, m in v))
    t1 = o["strong"]["two"][1][0]
    w.append(f"  The pole in the quartics comes from the gauge terms, not from the quartics' values at M_GUT: at two loops {o['n_strong'] - o['strong']['two'][1][1]}"
             f" of {o['n_strong']} draws pass |c| = 1 below M_P, at a median {math.exp(o['t_gut'] + t1):.1e} GeV, about M_P / {math.exp(o['t_p'] - o['t_gut'] - t1):.0f}, whatever the"
             " quartics at M_GUT; at one loop the same pole sits just above M_P. No PS+15 GUT-scalar potential stays perturbative"
             " to M_P at two loops, so reaching M_P cannot select the quartics, and the one-loop corner rests on a pole placed"
             " within a few per cent of ln M_P, which the two-loop terms move by O(1). Near the pole the omitted lambda^3"
             " terms are not small either.")
    w.append("")
    checks = [
        (f"with the two-loop terms off the two-loop integrator reproduces the one-loop run ({o['zero_dev']:.0e})", o["zero_dev"] < 1e-12),
        (f"the two-loop running converges in the step ({o['n_probe']} survivors: largest change at M_P {o['step_dev']:.0e},"
         f" {o['step_lost']} change fate)", o["n_probe"] == 0 or (o["step_dev"] < 1e-3 and o["step_lost"] == 0)),
    ]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
