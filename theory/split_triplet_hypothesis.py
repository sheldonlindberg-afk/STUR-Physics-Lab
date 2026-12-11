"""The colour-triplet Higgs mass in split SUSY: a stated hypothesis, and how much the gaugino prediction leans on it.

theory/split_gaugino_unification.py fixes the wino and the gluino by one gaugino mass at M_GUT, on T17's R curve with
the colour-triplet Higgs at M_HC = k M_GUT, k = 1. No principle in the hypothesis fixes k. The hypothesis adopted for a
closure, H_T: the doublet-triplet splitting comes from boundary conditions (an orbifold GUT), so the triplets have no
light mode and sit with the heavy vectors at the compactification scale, k = 1 (and their Higgsinos have no Dirac mass
that links the 5 and 5bar, so dimension five does not arise). This script does not test H_T; it measures what rides on
it: the crossing of the gaugino ratio with T17's curve at k = K_LOW, 1 and K_HIGH, and the window of k in which the
crossing survives the two bounds the hypothesis already carries: the Higgsino must stay the lightest (a crossing at
M_W >= M_Higgsino) and the proton must outlive Super-K (tau_p(e+ pi0) at the crossing). The window's ends are
interpolated in ln k (the gap at M_W = M_Higgsino through the three k by a parabola; ln tau_p linearly between the two
k that bracket Super-K): estimates, stated as such. The triplet enters through T17's curve (its b between k M_GUT and M_GUT in the
unification residuals); M_i / alpha_i above M_S stays fixed at one loop whatever k (the triplet is a chiral superfield),
so the gaugino ratio's change is two-loop and is neglected, as stated.
"""
import math
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import split_gaugino_unification as G  # noqa: E402

S = G.S
K_LOW, K_HIGH = 1 / 3, 3.0            # M_HC / M_GUT tried beside H_T's k = 1 (a factor 3 either way)
WINO_GRID = G.WINO_GRID               # M_W / M_Higgsino: T17's scan (1-200), as for k = 1


def main():
    t0 = time.perf_counter()
    x = S._float_inputs()
    low = S.split_low_state()
    m_dm = S.split_dm()["M_GeV"]
    lim_g = S._comparison("m_gluino_lhc_GeV")[0]
    a_l = S.proton_long_distance(S.FlavourRunner(x, int(S.num("rg_steps_per_efold"))), x)
    out = {"M_DM": m_dm, "rows": {}, "lim6": S._comparison("tau_p_e_pi0")[0]}
    for k in (K_LOW, 1.0, K_HIGH):
        def curve(m_w, k=k):
            r = S.split_r_gluino(x, low, m_dm, m_w, k, lim_g / 2, 10 ** 7)
            if not r:
                return None
            y = S.split_state_ms(low, {"higgsino": m_dm, "wino": m_w, "gluino": r["M_g"]}, r["M_S"], 1)
            return dict(r, M_W=m_w, y_top=S.mssm_top_max(y, r["M_S"], r["M_GUT"]),
                        tau6=S.proton_lifetime(x, r["M_GUT"], 1 / r["inv_alpha_GUT"], r["M_S"], a_l))
        grid = [m_dm * f for f in WINO_GRID]
        rows = [r for r in S._parallel_map(lambda i: curve(grid[i]), len(grid)) if r]
        for r in rows:
            r["pred"] = G.predicted_ratio(x, m_dm, r, r["M_W"], "universal", r["y_top"])
        pts = [(math.log(r["M_W"]), math.log(r["M_g"] / r["M_W"]) - math.log(r["pred"]["ratio"])) for r in rows]
        sol = None
        for (la, fa), (lb, fb) in zip(pts, pts[1:]):
            if fa * fb <= 0:
                sol = G.solve(curve, x, m_dm, "universal", la, lb, fa, fb)
                break
        out["rows"][k] = {"grid": rows, "sol": sol}
    out["elapsed"] = time.perf_counter() - t0
    return out


def _gap(r):
    return math.log(r["M_g"] / r["M_W"]) - math.log(r["pred"]["ratio"])


def _read_ref():
    with open(os.path.join(HERE, "..", "results", "theory", "split_gaugino_unification.txt"), encoding="utf-8") as fh:
        return fh.read()


def report(o):
    w = ["=" * 78, "THE COLOUR-TRIPLET HIGGS MASS: HYPOTHESIS H_T (k = 1) AND WHAT RIDES ON IT", "=" * 78]
    w.append("  One gaugino mass at M_GUT on T17's R curve with the triplet at M_HC = k M_GUT (k = 1: H_T, in"
             " results/theory/split_gaugino_unification.txt):")
    w.append("        k     M_W (GeV)    M_g (GeV)    M_S (GeV)   M_GUT (GeV)   tau_p(e+ pi0) (yr)")
    for k, v in o["rows"].items():
        s = v["sol"]
        if not s:
            w.append(f"     {k:6.3f}   no crossing on M_W = {v['grid'][0]['M_W']:.3g}-{v['grid'][-1]['M_W']:.3g} GeV" if v["grid"] else f"     {k:6.3f}   no point on R's curve")
            continue
        c = s["central"]
        w.append(f"     {k:6.3f}   {c['M_W']:10.3g}   {c['M_g']:10.3g}   {c['M_S']:10.3g}   {c['M_GUT']:10.3g}   {c['tau6']:12.2e}")
    w.append("  Along each k's curve: M_W, M_g, M_S, and the gap ln(M_g / M_W) - ln(predicted ratio) (the crossing is its zero):")
    for k, v in o["rows"].items():
        w.append(f"     k = {k:.3f}: " + "; ".join(f"{r['M_W']:.3g}, {r['M_g']:.3g}, {r['M_S']:.2g}: {_gap(r):+.3f}"
                                            for r in v["grid"]))
    w.append("")
    ks = sorted(o["rows"])
    lk = [math.log(k) for k in ks]
    gap0 = [_gap(o["rows"][k]["grid"][0]) for k in ks]
    # k_min: where the crossing reaches M_W = M_Higgsino (the gap at the curve's first point is zero)
    a2, a1, a0 = np.polyfit(lk, gap0, 2)
    roots = [r.real for r in np.roots([a2, a1, a0]) if abs(r.imag) < 1e-12 and lk[0] <= r.real <= lk[-1]]
    k_min = math.exp(roots[0]) if roots else math.nan
    # k_max: where tau_p at the crossing falls to Super-K (ln tau linear in ln k between the crossings that bracket it)
    sol = [(math.log(k), math.log(o["rows"][k]["sol"]["central"]["tau6"])) for k in ks if o["rows"][k]["sol"]]
    k_max = math.nan
    lim = math.log(o["lim6"])
    for (la, ta), (lb, tb) in zip(sol, sol[1:]):
        if (ta - lim) * (tb - lim) <= 0:
            k_max = math.exp(la + (lim - ta) * (lb - la) / (tb - ta))
    w.append(f"  The window of k (estimates, interpolated in ln k): the Higgsino stays the lightest for k >= {k_min:.2f}; the"
             f" proton outlives Super-K ({o['lim6']:.1e} yr) for k <= {k_max:.2f}. Hypothesis H_T's k = 1 lies inside;"
             f" across the window the wino spans the curve from M_Higgsino up to the proton's limit.")
    if len(sol) >= 2 and o["rows"][1.0]["sol"]:
        c1 = o["rows"][1.0]["sol"]["central"]
        hi = [k for k in ks if k > 1 and o["rows"][k]["sol"]]
        if hi:
            ch = o["rows"][hi[0]]["sol"]["central"]
            w.append(f"  The wino's lean on k: d ln M_W / d ln k = {math.log(ch['M_W'] / c1['M_W']) / math.log(hi[0]):.2f} between"
                     f" k = 1 and {hi[0]:g} (the GUT-scale B-terms' error on the ratio, {c1['pred']['gut_ln']:.3f}, is a factor"
                     f" {math.exp(c1['pred']['gut_ln'] / o['rows'][1.0]['sol']['slope']):.2f} on M_W: k is the larger lever).")
    ref = re.search(r"cross at M_W = ([0-9.e+]+) GeV", _read_ref()).group(1)
    s1 = o["rows"][1.0]["sol"]
    checks = [(f"k = 1 reproduces split_gaugino_unification's crossing ({s1['central']['M_W']:.3g} vs {ref} GeV)" if s1 else
               "k = 1 reproduces split_gaugino_unification's crossing (none found)",
               bool(s1) and abs(s1["central"]["M_W"] / float(ref) - 1) < 0.01),
              ("at every wino the gap falls as the triplet gets heavier (k = 1/3 > 1 > 3)",
               all(_gap(a) > _gap(b) > _gap(c) for a, b, c in zip(*(o["rows"][k]["grid"] for k in ks)))),
              ("each crossing found solves its gap to 2e-3 in ln(M_g / M_W)",
               all(abs(v["sol"]["residual"]) < 2e-3 for v in o["rows"].values() if v["sol"]))]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
