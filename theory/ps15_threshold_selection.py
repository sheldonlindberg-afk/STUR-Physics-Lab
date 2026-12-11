"""What R and the measured top mass say about PS+15's GUT-scale thresholds, and so about the proton.

PS+15's M_I is fixed by unification only up to its heavy spectrum: over the viable potentials of Part T15h it spreads
over 2.4e10-1.4e12 GeV (1/6-5/6), and the proton lifetime with it over three decades. R at M_I with the gauge-only
dark-matter doublet (theory/ps15_top_mass.py) ties M_I to the top pole mass: M_t falls as M_I rises. So the measured
M_t, read through R, is a measurement of M_I, and it selects among the potentials. This script:

  1. reruns the unified sim's stages up to Part T15h (unified/so10_ps15.py, imported unchanged) and keeps each viable
     potential's M_I and tau(p -> e+ pi0);
  2. computes R's M_t on a grid in ln M_I (the top-mass script's solver) and interpolates;
  3. weighs each potential by how well its R-predicted M_t meets the measured one (inputs and theory errors of the
     top-mass script, the measurement's error, and optionally an interpretation error), and reads the proton lifetime
     and M_I over the potentials within 2 sigma.

Assumed, and stated: R itself and the gauge-only doublet (as in the top-mass script); the potentials are weighed as
T15h samples them (uniform in its coupling box), the same prior the unified sim uses. The measured M_t enters only as
the comparison that selects, never in a calculation.
"""
import math
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "unified"))
sys.path.insert(0, HERE)
import so10_ps15 as U  # noqa: E402
import ps15_top_mass as TM  # noqa: E402

N_GRID = 9                     # M_I grid for R's M_t (log-spaced over the potentials' full range)
SELECT_SIGMA = 2.0             # the selection: |pull| <= 2
INTERP = (0.0, 0.5)            # GeV: the top mass's interpretation error, none and middling (theory/resistance_mt_interpretation.py)
FUTURE_SIGMA = 0.1             # GeV: a projection, total error on M_t - M_t,R (FCC-ee's M_t with alpha_s and theory improved)


class _Done(Exception):
    pass


def t15h_points():
    """The viable potentials (with the 126 and the 10) of Part T15h: (M_I, tau_p) each."""
    store = {}
    orig_scan, orig_t15h = U.potential_210_scan, U.ps15_gut_thresholds

    def scan(*a, **k):
        out = orig_scan(*a, **k)
        store["scan"] = out
        return out

    def t15h(*a, **k):
        store["t15h"] = orig_t15h(*a, **k)
        raise _Done
    U.potential_210_scan, U.ps15_gut_thresholds = scan, t15h
    try:
        prec = int(U.NUMERICS["precision_digits"])
        steps = int(U.NUMERICS["rg_steps_per_efold"])
        U._TRACE.update(stage=None, inputs={}, uses={}, keys={}, set={})
        cosmo = U.run_cosmology(prec)
        flav = U.flavour_core(steps)
        planck = U.planck_units()
        crit = U.sm_criticality(planck["E_P_GeV"])
        scp = U.strong_cp_core()
        nus = U.neutrinos(cosmo, flav, {}, planck)
        pdk = U.proton_core(flav)
        bau = U.baryon_asymmetry(cosmo, flav, nus, planck)
        s10 = U.so10_ps15(flav, scp, bau, pdk, crit)
        s10y = U.so10_yukawa_ps15(flav, s10)
        try:
            U.so10_ps15_scan(s10, s10y, flav, scp, planck, bau, pdk, crit)
        except _Done:
            pass
    finally:
        U.potential_210_scan, U.ps15_gut_thresholds = orig_scan, orig_t15h
    w10 = store["scan"]["with_10"]
    return [(p["M_I"], p["tau_p"]) for p in w10["points"]], store["t15h"], pdk["limit_e_pi0"]


def quantiles(v):
    v = sorted(v)
    return (v[len(v) // 6], v[len(v) // 2], v[(5 * len(v)) // 6]) if v else (math.nan,) * 3


def main():
    t0 = time.perf_counter()
    pts, t15h, lim = t15h_points()
    lo, hi = min(p[0] for p in pts), max(p[0] for p in pts)
    s = TM.Solver()
    mh = TM.R._comparison("m_h")[0]
    mt_meas, mt_sig = TM.R.inp("M_t"), TM.R.sig("M_t")
    grid = [math.exp(math.log(lo) + (math.log(hi) - math.log(lo)) * k / (N_GRID - 1)) for k in range(N_GRID)]
    curve = []
    for m_i in grid:
        mt, d, ok = s.solve(mh, m_i, TM.L2_SPREAD[0])
        curve.append((math.log(m_i), mt, ok))
    with open(os.path.join(ROOT, "results", "theory", "ps15_top_mass.txt"), encoding="utf-8") as fh:
        tm = re.search(r"LEDGER: M_t = ([0-9.]+) \+/- ([0-9.]+) \(inputs\) \+/- ([0-9.]+) \(theory\)", fh.read())
    s_in, s_th = float(tm.group(2)), float(tm.group(3))

    def mt_of(m_i):
        t = math.log(m_i)
        for (a, ma, _), (b, mb, _) in zip(curve, curve[1:]):
            if a <= t <= b:
                return ma + (t - a) * (mb - ma) / (b - a)
        return curve[0][1] if t < curve[0][0] else curve[-1][1]
    sel = {}
    for dlt in INTERP:
        sig = math.sqrt(s_in ** 2 + s_th ** 2 + mt_sig ** 2 + dlt ** 2)
        keep = [p for p in pts if abs(mt_meas - mt_of(p[0])) <= SELECT_SIGMA * sig]
        sel[dlt] = {"sigma": sig, "n": len(keep), "M_I_q": quantiles([p[0] for p in keep]),
                    "tau_q": quantiles([p[1] for p in keep]),
                    "frac_superk": sum(p[1] > lim for p in keep) / len(keep) if keep else math.nan,
                    "M_I_range": (min(p[0] for p in keep), max(p[0] for p in keep)) if keep else None}
    # a projection: the same selection if the total error were FUTURE_SIGMA, centred where R meets today's M_t
    keep = [p for p in pts if abs(mt_meas - mt_of(p[0])) <= SELECT_SIGMA * FUTURE_SIGMA]
    sel["future"] = {"sigma": FUTURE_SIGMA, "n": len(keep), "M_I_q": quantiles([p[0] for p in keep]),
                     "tau_q": quantiles([p[1] for p in keep]),
                     "frac_superk": sum(p[1] > lim for p in keep) / len(keep) if keep else math.nan,
                     "M_I_range": (min(p[0] for p in keep), max(p[0] for p in keep)) if keep else None}
    # where R puts M_I exactly at the measured M_t (the curve's crossing)
    cross = None
    for (a, ma, _), (b, mb, _) in zip(curve, curve[1:]):
        if (ma - mt_meas) * (mb - mt_meas) <= 0 and ma != mb:
            cross = math.exp(a + (mt_meas - ma) * (b - a) / (mb - ma))
    return {"n": len(pts), "M_I_q": quantiles([p[0] for p in pts]), "tau_q": quantiles([p[1] for p in pts]),
            "frac_superk": sum(p[1] > lim for p in pts) / len(pts), "limit": lim, "curve": curve, "sel": sel,
            "cross": cross, "t15h_tau_q": t15h["tau_p_quantiles"], "t15h_M_I_q": t15h["M_I_quantiles"],
            "M_t_meas": mt_meas, "elapsed": time.perf_counter() - t0}


def report(o):
    w = ["=" * 78, "PS+15's GUT THRESHOLDS SELECTED BY R AND THE MEASURED TOP MASS", "=" * 78]
    w.append(f"  Part T15h's viable potentials (with the 126 and the 10): {o['n']}; M_I 1/6, 1/2, 5/6: "
             + ", ".join(f"{v:.1e}" for v in o["M_I_q"]) + " GeV; tau(p -> e+ pi0): " + ", ".join(f"{v:.1e}" for v in o["tau_q"])
             + f" yr; above Super-K ({o['limit']:.1e}): {100 * o['frac_superk']:.0f} %.")
    w.append("  R's top mass along M_I (gauge-only doublet, measured m_h):")
    for t, mt, ok in o["curve"]:
        w.append(f"      M_I = {math.exp(t):.2e} GeV: M_t = {mt:.3f} GeV" + ("" if ok else "  (potential not bounded to M_I)"))
    if o["cross"]:
        w.append(f"  At the measured M_t = {o['M_t_meas']:.2f} GeV, R puts M_I at {o['cross']:.2e} GeV.")
    for dlt, r_ in o["sel"].items():
        if dlt == "future":
            w.append(f"  Projection (a stated assumption, not today's data): a total error of {FUTURE_SIGMA} GeV, centred at today's"
                     f" M_t: {r_['n']} of {o['n']} potentials")
        else:
            w.append(f"  Selected (|M_t,R - M_t,measured| <= {SELECT_SIGMA:.0f} sigma, sigma = {r_['sigma']:.2f} GeV, interpretation"
                     f" error {dlt:.1f}): {r_['n']} of {o['n']} potentials")
        if r_["n"]:
            w.append("      M_I 1/6, 1/2, 5/6: " + ", ".join(f"{v:.1e}" for v in r_["M_I_q"])
                     + f" GeV (all within {r_['M_I_range'][0]:.1e}-{r_['M_I_range'][1]:.1e})")
            w.append("      tau(p -> e+ pi0) 1/6, 1/2, 5/6: " + ", ".join(f"{v:.1e}" for v in r_["tau_q"])
                     + f" yr; above Super-K: {100 * r_['frac_superk']:.0f} %")
            wid0 = math.log(o["tau_q"][2] / o["tau_q"][0])
            wid1 = math.log(r_["tau_q"][2] / r_["tau_q"][0])
            w.append(f"      the 1/6-5/6 band in ln tau: {wid0:.2f} -> {wid1:.2f} ({100 * (1 - wid1 / wid0):.0f} % narrower)")
    ok_curve = all(ok for _, _, ok in o["curve"])
    mono = all(a[1] >= b[1] for a, b in zip(o["curve"], o["curve"][1:]))
    checks = [("the captured potentials reproduce Part T15h's quantiles (tau_p and M_I)",
               all(abs(a / b - 1) < 1e-9 for a, b in zip(o["tau_q"], o["t15h_tau_q"]))
               and all(abs(a / b - 1) < 1e-9 for a, b in zip(o["M_I_q"], o["t15h_M_I_q"]))),
              ("R's M_t falls monotonically along M_I (one M_I per M_t)", mono),
              ("the doublet's potential stays bounded to M_I along the whole grid", ok_curve)]
    w.append("")
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    return "\n".join(w)


if __name__ == "__main__":
    o = main()
    print(report(o))
    print(f"Elapsed: {o['elapsed']:.1f} s")
