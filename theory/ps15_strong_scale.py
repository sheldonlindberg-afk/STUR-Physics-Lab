"""Where PS+15's GUT scalars turn strong, and what moves that scale: the 210 + 126 + 10 quartics above M_GUT.

theory/ps15_planck_two_loop.py finds that the 29 quartics of the whole GUT-scalar potential pass |c| = 1 near
2e18 GeV at two loops, whatever their values at M_GUT, while at one loop the same pole sits just above M_P. Here that
scale is mapped against each ingredient of the running, nothing tuned or fitted:

  1. the trajectory that starts at c = 0 at M_GUT (the pole is driven by the gauge terms, so this is the pole of the
     sector) and the median over draws |c| <= 1e-3, at one loop, at two loops, with each two-loop piece alone (the
     coupling's b2; the quartics' g^6, g^4 c and g^2 c^2 terms), without the Yukawas, with the Yukawas at their own
     Planck bounds, without the scalar 16 in the gauge running, and at half the RK4 step;
  2. how large the quartics may be at M_GUT and still stay below 4 pi up to the reduced Planck mass
     M_P / sqrt(8 pi) and up to M_P, at one and at two loops (boundedness below is not tested here: this is the
     running alone).

Scales: M_GUT and alpha_GUT from PS+15's two-loop unification (theory/ps15_planck_running.gut_base), M_P from
G, hbar, c (unified's planck_units), the betas from results/theory/so10_full_beta.json (one loop) and
so10_full_beta2.json (two loops: gauge and gauge-scalar terms; no lambda^3, no two-loop Yukawa terms).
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
import ps15_full_planck as F  # noqa: E402
import ps15_planck_two_loop as T  # noqa: E402
import so10_full_beta2 as B2  # noqa: E402
import two_loop_contracted as TL  # noqa: E402

P, U, FP, YK = F.P, F.U, F.FP, F.YK
BETA2 = os.path.join(ROOT, "results", "theory", "so10_full_beta2.json")
SEED = 20261210
N_DRAW = 200                       # draws per shell
SHELLS = (0.001, 0.003, 0.01, 0.03, 0.1, 0.3)     # |c| <= s for every quartic at M_GUT (part 2)
MARKS = (0.3, 1.0, 4 * math.pi)    # levels of max |c| whose first crossing is reported (1: perturbation theory's edge)
Y_BOUND = (1.01, 0.75)             # y10, f at their own Planck bounds (results/theory/ps15_full_planck.txt)
LOOSE = 4 * math.pi                # a coupling past this is a pole (the corner scripts' bound)
OVER = 1.0                         # the cutoff's span past M_P, in e-folds, so a pole just above M_P is still seen


class Run:
    """The 29 quartics from M_GUT up (RK4 in ln mu): one-loop terms (with the Yukawas) plus the two-loop ones."""

    def __init__(self, one, two, invs, fields):
        self.p, self.k4, self.lin = np.array(one["P"]), np.array(one["K"]), np.array(one["lin"])
        pairs = [tuple(x) for x in one["pairs"]]
        assert pairs == [tuple(x) for x in two["pairs"]], "the one- and two-loop pair orders differ"
        self.ii = np.array([i for i, _ in pairs])
        self.jj = np.array([j for _, j in pairs])
        self.two = (np.array(two["K2"]), np.array(two["L2"]), np.array(two["P2"]))
        self.yr = YK.Running(invs, fields)

    def __call__(self, c0, g2_of, t0, t1, steps, yuk, parts=(1, 1, 1), extra=None, record=None):
        """First t - t0 at which max |c| passes each mark (nan: not before t1); yuk = (y10, f) at t0 or None.
        extra(c): a further term of (16 pi^2)^2 beta_c (e.g. lambda^3); record: levels of max |c| at whose first
        passing the first draw's c and t - t0 are kept (returned after the crossings)."""
        c16 = 16 * math.pi ** 2
        n = int(math.ceil((t1 - t0) * steps))
        h = (t1 - t0) / n
        tab = self.yr.table(yuk[0], yuk[1], g2_of, t0, t1, n) if yuk else None
        k2, l2, p2 = (w * x for w, x in zip(parts, self.two))

        def rhs(c, t, node):
            gg = g2_of(t)
            quad = c[:, self.ii] * c[:, self.jj]
            out = quad @ self.p.T + self.lin * gg * c + self.k4 * gg * gg
            if tab is not None:
                y, f = tab[node]
                if not (math.isfinite(y) and math.isfinite(f)):
                    return np.full_like(c, np.inf)
                ly, bx = self.yr.quartic_terms(y, f)
                out = out + ly * c - bx
            out = out + (gg ** 3 * k2 + gg ** 2 * c @ l2.T + gg * quad @ p2.T) / c16
            if extra is not None:
                out = out + extra(c) / c16
            return out / c16
        c = np.array(c0, dtype=float)
        snaps = {}
        cross = np.full((len(MARKS), len(c)), np.nan)
        alive = np.ones(len(c), dtype=bool)
        t = t0
        prev = np.max(np.abs(c), axis=1)
        for i in range(n + 1):
            big = np.max(np.abs(c), axis=1)
            big[~np.isfinite(big)] = np.inf
            for m, x in enumerate(MARKS):
                new = np.isnan(cross[m]) & (big > x)
                if i == 0:
                    cross[m][new] = 0.0
                    continue
                # the crossing interpolated in ln max |c| between the two grid points (on the grid if either is 0 or inf)
                lo, hi = np.log(np.maximum(prev[new], 1e-300)), np.log(big[new])
                frac = np.where(np.isfinite(hi) & (hi > lo), (math.log(x) - lo) / np.where(hi > lo, hi - lo, 1.0), 1.0)
                cross[m][new] = t - t0 - h * (1 - np.clip(frac, 0.0, 1.0))
            for x in (record or ()):
                if x not in snaps and big[0] > x and np.isfinite(big[0]):
                    snaps[x] = (c[0].copy(), t - t0)
            prev = np.where(alive, big, prev)
            alive &= big <= LOOSE
            c[~alive] = 0.0
            if i == n:
                break
            k1 = rhs(c, t, 2 * i)
            k2_ = rhs(c + h / 2 * k1, t + h / 2, 2 * i + 1)
            k3 = rhs(c + h / 2 * k2_, t + h / 2, 2 * i + 1)
            k4_ = rhs(c + h * k3, t + h, 2 * i + 2)
            c = c + h / 6 * (k1 + 2 * k2_ + 2 * k3 + k4_)
            c[~alive] = 0.0
            t = t0 + (i + 1) * h
        return (cross, snaps) if record else cross


def main():
    t_start = time.perf_counter()
    with open(F.COEF, encoding="utf-8") as fh:
        one = json.load(fh)
    with open(BETA2, encoding="utf-8") as fh:
        two = json.load(fh)
    fields = FP.Fields()
    invs = [FP.from_record(fields, r) for r in one["invariants"]]
    assert [inv.label() for inv in invs] == two["labels"], "the two-loop betas belong to another invariant set"
    n = len(invs)
    run = Run(one, two, invs, fields)
    _, base, _, _ = P.gut_base()
    g0 = math.sqrt(4 * math.pi * base["alpha_GUT"])
    m_gut = base["M_GUT"]
    m_p = U.planck_units()["E_P_GeV"]
    m_red = m_p / math.sqrt(8 * math.pi)
    t0, t_red, t_p = math.log(m_gut), math.log(m_red), math.log(m_p)
    t1 = t_p + OVER
    steps = int(U.NUMERICS["rg_steps_per_efold"])
    # the gauge coefficients: b1 from ps15_planck_running.gauge_b; b2 from the same scalar list with and without the 16
    b1 = float(P.gauge_b())
    scal = B2.scalar_list()
    fermions = [(B2.INDEX["16"], B2.casimir("16"))] * B2.N_FAMILIES
    b2 = TL.gauge_b2(B2.C2G, fermions, scal)
    t16 = 2 * B2.INDEX["16"]
    b1_no16 = b1 - t16 / 6
    b2_no16 = TL.gauge_b2(B2.C2G, fermions, scal[:-1])
    g_one = lambda b: (lambda t: 1 / (1 / g0 ** 2 - 2 * b * (t - t0) / (16 * math.pi ** 2)))  # noqa: E731
    g2_1 = g_one(b1)
    g2_2 = T.coupling(g0, t0, t1, b1, b2)
    g2_1n = g_one(b1_no16)
    g2_2n = T.coupling(g0, t0, t1, b1_no16, b2_no16)
    g2_2b1 = T.coupling(g0, t0, t1, b1, 0.0)
    yk = (F.Y10_GUT, F.F_GUT)
    rng = np.random.default_rng(SEED)
    small = np.vstack([np.zeros((1, n)), 1e-3 * rng.uniform(-1, 1, size=(N_DRAW, n))])
    variants = [
        ("one loop", g2_1, (0, 0, 0), yk, steps),
        ("two loops", g2_2, (1, 1, 1), yk, steps),
        ("two loops, coupling's b2 only", g2_2, (0, 0, 0), yk, steps),
        ("two loops, quartics' terms only (b2 off)", g2_2b1, (1, 1, 1), yk, steps),
        ("two loops, g^6 only (b2 on)", g2_2, (1, 0, 0), yk, steps),
        ("two loops, g^4 c only (b2 on)", g2_2, (0, 1, 0), yk, steps),
        ("two loops, g^2 c^2 only (b2 on)", g2_2, (0, 0, 1), yk, steps),
        ("one loop, no Yukawas", g2_1, (0, 0, 0), None, steps),
        ("two loops, no Yukawas", g2_2, (1, 1, 1), None, steps),
        ("one loop, Yukawas at their Planck bounds", g2_1, (0, 0, 0), Y_BOUND, steps),
        ("two loops, Yukawas at their Planck bounds", g2_2, (1, 1, 1), Y_BOUND, steps),
        ("one loop, no scalar 16", g2_1n, (0, 0, 0), yk, steps),
        ("two loops, no scalar 16", g2_2n, (1, 1, 1), yk, steps),
        ("two loops, half the step", g2_2, (1, 1, 1), yk, 2 * steps),
    ]
    rows = []
    for name, g2f, parts, y, st in variants:
        cr = run(small, g2f, t0, t1, st, y, parts)
        rows.append({"name": name, "zero": [float(x) for x in cr[:, 0]],
                     "median": [float(np.nanmedian(x)) if np.any(~np.isnan(x)) else math.nan for x in cr[:, 1:]],
                     "spread": [float(np.nanmax(x) - np.nanmin(x)) if np.sum(~np.isnan(x)) > 1 else math.nan for x in cr[:, 1:]],
                     "missing": [int(np.sum(np.isnan(x))) for x in cr[:, 1:]]})
    # part 2: how large the quartics may be at M_GUT and still stay below 4 pi to each cutoff
    reach = []
    for s in SHELLS:
        c = s * rng.uniform(-1, 1, size=(N_DRAW, n))
        frac = {}
        for nm, g2f, parts in (("one", g2_1, (0, 0, 0)), ("two", g2_2, (1, 1, 1))):
            cr = run(c, g2f, t0, t1, steps, yk, parts)[-1]
            pole = np.where(np.isnan(cr), np.inf, cr)
            frac[nm] = (int(np.sum(pole > t_red - t0)), int(np.sum(pole > t_p - t0)))
        reach.append({"s": s, **frac})
    g_at = {"one": (math.sqrt(g2_1(t_red)), math.sqrt(g2_1(t_p))), "two": (math.sqrt(g2_2(t_red)), math.sqrt(g2_2(t_p)))}
    return {"rows": rows, "reach": reach, "t0": t0, "t_red": t_red, "t_p": t_p, "t1": t1, "m_gut": m_gut, "g0": g0,
            "b": (b1, b2, b1_no16, b2_no16, float(two["b2"])), "g_at": g_at, "n": len(small) - 1,
            "elapsed": time.perf_counter() - t_start}


def _gev(t0, dt):
    return f"{math.exp(t0 + dt):.1e}" if dt == dt else "  >cut "


def report(o):
    t0, t_red, t_p = o["t0"], o["t_red"], o["t_p"]
    w = ["=" * 78, "WHERE PS+15's GUT SCALARS TURN STRONG, AND WHAT MOVES IT", "=" * 78]
    b1, b2, b1n, b2n, b2j = o["b"]
    w.append(f"  M_GUT {o['m_gut']:.2e} GeV (g = {o['g0']:.3f}), reduced Planck mass {math.exp(t_red):.2e} GeV"
             f" ({t_red - t0:.2f} e-folds up), M_P {math.exp(t_p):.2e} GeV ({t_p - t0:.2f}); runs go on to"
             f" {math.exp(o['t1']):.1e} GeV. SO(10): b1 {b1:+.3f}, b2 {b2:+.1f}; without the scalar 16 {b1n:+.3f}, {b2n:+.1f}.")
    w.append(f"  g at the reduced Planck mass and at M_P: one loop {o['g_at']['one'][0]:.3f}, {o['g_at']['one'][1]:.3f};"
             f" two loops {o['g_at']['two'][0]:.3f}, {o['g_at']['two'][1]:.3f}.")
    w.append("  1. Scale (GeV) where max |c| first passes " + ", ".join(f"{x:.3g}" for x in MARKS)
             + f": from c = 0 at M_GUT, and the median over {o['n']} draws |c| <= 1e-3 [largest spread in e-folds]:")
    w.append(f"     {'':44s} {'from c = 0':^27s}   {'draws |c| <= 1e-3 (median)':^27s}")
    for r in o["rows"]:
        w.append(f"     {r['name']:44s} " + " ".join(_gev(t0, x) for x in r["zero"]) + "   "
                 + " ".join(_gev(t0, x) for x in r["median"]) + f"  [{np.nanmax(r['spread']):.2f}]")
    rw = {r["name"]: r for r in o["rows"]}
    one1, two1 = rw["one loop"]["zero"][1], rw["two loops"]["zero"][1]
    two_all = [r["zero"][1] for r in o["rows"] if r["name"].startswith("two loops") and "only" not in r["name"]
               and "b2 off" not in r["name"]]
    w.append(f"  From c = 0, the quartics pass |c| = 1 at {_gev(t0, one1)} GeV at one loop and {_gev(t0, two1)} GeV at"
             f" two; over the two-loop variants (Yukawas off or at their bounds, no scalar 16, half step)"
             f" {_gev(t0, min(two_all))}-{_gev(t0, max(two_all))} GeV.")
    w.append("  2. Draws |c| <= s at M_GUT that stay below 4 pi up to the reduced Planck mass and up to M_P"
             f" (of {N_DRAW} each; the running alone, boundedness below not tested):")
    w.append("        s      one loop: M_P/sqrt(8 pi), M_P    two loops: M_P/sqrt(8 pi), M_P")
    for r in o["reach"]:
        w.append(f"     {r['s']:6g}   {r['one'][0]:12d} {r['one'][1]:8d}   {r['two'][0]:14d} {r['two'][1]:8d}")
    w.append("")
    checks = [
        (f"b2 from the scalar list reproduces so10_full_beta2.json ({b2:.6f} vs {b2j:.6f})", abs(b2 - b2j) < 1e-9),
        (f"the two-loop running converges in the step (|c| = 1 from c = 0: {two1:.4f} vs"
         f" {rw['two loops, half the step']['zero'][1]:.4f} e-folds)",
         abs(two1 - rw["two loops, half the step"]["zero"][1]) < 1e-3),
        (f"a larger coupling brings the pole down: b2 alone passes |c| = 1 no later than one loop"
         f" ({rw[chr(116) + 'wo loops, coupling' + chr(39) + 's b2 only']['zero'][1]:.3f} vs {one1:.3f} e-folds)",
         rw["two loops, coupling's b2 only"]["zero"][1] <= one1 + 1e-9),
    ]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
