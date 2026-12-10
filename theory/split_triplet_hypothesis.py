"""The colour-triplet Higgs mass in split SUSY: a stated hypothesis, and how much the gaugino prediction leans on it.

theory/split_gaugino_unification.py fixes the wino and the gluino by one gaugino mass at M_GUT, on T17's R curve with
the colour-triplet Higgs at M_HC = k M_GUT, k = 1. No principle in the hypothesis fixes k. The hypothesis adopted for a
closure, H_T: the doublet-triplet splitting comes from boundary conditions (an orbifold GUT), so the triplets have no
light mode and sit with the heavy vectors at the compactification scale, k = 1 (and their Higgsinos have no Dirac mass
that links the 5 and 5bar, so dimension five does not arise). This script does not test H_T; it measures what rides on
it: the crossing of the gaugino ratio with T17's curve at k = K_LOW and K_HIGH, beside k = 1 (results/theory/
split_gaugino_unification.txt). The triplet enters through T17's curve (its b between k M_GUT and M_GUT in the
unification residuals); M_i / alpha_i above M_S stays fixed at one loop whatever k (the triplet is a chiral superfield),
so the gaugino ratio's change is two-loop and is neglected, as stated.
"""
import math
import os
import sys
import time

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
    out = {"M_DM": m_dm, "rows": {}}
    for k in (K_LOW, K_HIGH):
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
        w.append(f"     k = {k:.3f}: " + "; ".join(f"{r['M_W']:.3g}, {r['M_g']:.3g}, {r['M_S']:.2g}: {math.log(r['M_g'] / r['M_W']) - math.log(r['pred']['ratio']):+.3f}"
                                            for r in v["grid"]))
    w.append("")
    checks = [(f"each k's crossing is found inside its grid ({sum(1 for v in o['rows'].values() if v['sol'])} of {len(o['rows'])})",
               all(v["sol"] for v in o["rows"].values())),
              ("each crossing solves its gap to 2e-3 in ln(M_g / M_W)",
               all(v["sol"] and abs(v["sol"]["residual"]) < 2e-3 for v in o["rows"].values()))]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
