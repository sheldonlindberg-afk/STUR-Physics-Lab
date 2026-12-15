"""PS+15's proton floor against the size of the potential's coupling box (registered before any run).

QUESTION. The inverse sim (inverse/so10_ps15_inverse.py, stages I3-I7) finds a floor on tau(p -> e+ pi0) by searching
T9-T11's potential with every quartic in |lambda| <= potential_lambda_max and every cubic in |eta/v| <=
potential_eta_max, both 1: a convention, not a bound. Heavy scalar masses grow like sqrt(lambda) v while the heavy
vectors that set M_GUT stay at g v, so a larger box moves every scalar threshold against the vectors and widens the
spread the cancellations can reach. How far do the floor, I6's crossings (the top mass where the floor meets Super-K's
limit and Hyper-K's reach) and I7's chances move when the box is 2, sqrt(4 pi) or 4 pi instead of 1?

METHOD. The inverse sim's own stages, unchanged, run once per box with potential_lambda_max = potential_eta_max = box
(the scan's points, seeds and compass search as in the inverse sim; the cancellation floor stays relative to the
box, heavy masses^2 >= 10^-n box, n = 1..3). Stage I5 (the neutrino fits) does not depend on the box and is not run.
4 pi is where one-loop corrections to a quartic are of its own size: shown, but outside the range where the
leading-log thresholds the scan uses can be trusted.

SELF-CHECKS. (a) Box 1 reproduces the committed inverse output (results/inverse/so10_ps15_inverse.txt): its floors at
the central M_t and its crossings, as printed. (b) At every box, every extreme the searches report satisfies its
constraints when re-evaluated and none lies beyond a feasible scan point; (c) the (15,2,2)'s light condition holds at
every scan point; (d) I7's MS-bar crossings are I6's own.

    python theory/ps15_coupling_box.py            (about five minutes on four cores)
"""
import concurrent.futures as cf
import importlib.util
import math
import os
import re
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INVERSE = os.path.join(ROOT, "inverse", "so10_ps15_inverse.py")
EXPECTED = os.path.join(ROOT, "results", "inverse", "so10_ps15_inverse.txt")
BOXES = (("1", 1.0), ("2", 2.0), ("sqrt(4 pi)", math.sqrt(4 * math.pi)), ("4 pi", 4 * math.pi))
TOL = 1e-9


def _load():
    spec = importlib.util.spec_from_file_location("so10_ps15_inverse", INVERSE)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["so10_ps15_inverse"] = mod
    spec.loader.exec_module(mod)
    return mod


def one_box(label: str, box: float) -> dict:
    m = _load()
    m.NUMERICS["potential_lambda_max"] = repr(box)
    m.NUMERICS["potential_eta_max"] = repr(box)
    st = m._stage
    t0 = time.perf_counter()
    prec, steps = int(m.NUMERICS["precision_digits"]), int(m.NUMERICS["rg_steps_per_efold"])
    m._TRACE.update(stage=None, inputs={}, uses={}, keys={})
    cosmo = st("cosmology", lambda: m.run_cosmology(prec))
    flav = st("flavour", lambda: m.flavour_core(steps))
    planck = st("planck_units", m.planck_units)
    crit = st("criticality", lambda: m.sm_criticality(planck["E_P_GeV"]))
    nus = st("neutrinos", lambda: m.neutrinos(cosmo, flav, {}, planck))
    pdk = st("proton_decay", lambda: m.proton_core(flav))
    bau = st("baryon_asymmetry", lambda: m.baryon_asymmetry(cosmo, flav, nus, planck))
    gauge = st("inverse_gauge", lambda: m.inverse_gauge(pdk))
    window = st("inverse_window", lambda: m.inverse_window(crit, bau, gauge))
    pot = st("inverse_potential", lambda: m.inverse_potential(gauge, window, pdk))
    chn = st("inverse_channels", lambda: m.inverse_channels(gauge, pdk, pot))
    top = st("inverse_topmass", lambda: m.inverse_topmass(gauge, window, pot, chn, pdk))
    ceil = st("inverse_ceiling", lambda: m.inverse_ceiling(crit, window, top))
    rows = [{"n": r_["n"], "eps": r_["eps"], "window": r_["window"], "feasible": r_["feasible"],
             "min": r_["min"]["tau_p"] if "min" in r_ else None, "max": r_["max"]["tau_p"] if "max" in r_ else None,
             "ok": ("min" not in r_) or (r_["min"]["feasible_again"] and r_["max"]["feasible_again"]
                                         and r_["min"]["tau_p"] <= r_["scan_min"] and r_["max"]["tau_p"] >= r_["scan_max"])}
            for r_ in pot["rows"]]
    grid_ok = all(g_["min"]["feasible_again"] and g_["min"]["tau_p"] <= g_["scan_min"] for g_ in pot["mt_rows"] if "min" in g_)
    deep_t, deep_c = top["rows"][-1], ceil["rows"][-1]
    same = max((abs(c_["by_def"]["lambda = 0 (MS-bar; I2-I6)"]["k"] - deep_t["cross"][lab]["k"])
                for lab, c_ in deep_c["cross"].items()), default=0.0)
    return {"label": label, "box": box, "tried": pot["tried"], "viable": pot["viable"], "in_window": pot["in_window"],
            "light15_residual": pot["light15"]["residual"], "rows": rows, "grid_ok": grid_ok,
            "grid": [(k_, t_) for k_, t_, _ in deep_t["grid"]], "kappa": deep_t["kappa"],
            "slope": deep_t["slope_per_sigma"],
            "cross": {lab: {"M_t": c_["M_t"], "k": c_["k"]} for lab, c_ in deep_t["cross"].items()},
            "chance": {lab: c_["chance"]["lambda = 0 (MS-bar; I2-I6)"] for lab, c_ in deep_c["cross"].items()},
            "sigma_total": {lab: c_["sigma_total_GeV"] for lab, c_ in deep_c["cross"].items()},
            "same_I6": same, "M_t": top["M_t"], "sigma_M_t": top["sigma_M_t"], "eps_deep": deep_t["eps"],
            "seconds": time.perf_counter() - t0}


def _fmt_rows(r: dict, window: str) -> str:
    return ", ".join(f">= {x_['min']:.1e}" if x_["min"] is not None else "none"
                     for x_ in r["rows"] if x_["window"] == window)


def main() -> int:
    t0 = time.perf_counter()
    with cf.ProcessPoolExecutor(max_workers=len(BOXES)) as ex:
        res = list(ex.map(one_box, *zip(*BOXES)))
    out = []
    w = out.append
    bar = "=" * 78
    w(bar)
    w("PS+15's proton floor against the potential's coupling box (theory/ps15_coupling_box.py)")
    w(bar)
    w("The inverse sim's stages I3, I6 and I7 with |lambda|, |eta/v| <= box; the cancellation floor relative to the box.")
    w("")
    w("  box          points  viable  in window   tau(e+ pi0) floor, central M_t (m2 >= 1e-1, 1e-2, 1e-3 of the box)")
    for r in res:
        w(f"  {r['label']:<11s} {r['tried']:7d} {r['viable']:7d} {r['in_window']:9d}   {_fmt_rows(r, 'data')}")
    w("")
    w("  box          floor at M_t - 1 sigma                  floor without the data's window")
    for r in res:
        w(f"  {r['label']:<11s}  {_fmt_rows(r, 'M_t-1s'):<38s}  {_fmt_rows(r, 'none')}")
    w("")
    base = res[0]
    w("  The floor along the top mass (I6; heavy masses^2 >= 1e-3 of the box), tau_min in years:")
    w("      M_t (GeV)   " + "  ".join(f"{base['M_t'] + k_ * base['sigma_M_t']:7.2f}" for k_, _ in base["grid"]))
    for r in res:
        w(f"      {r['label']:<11s} " + "  ".join(f"{t_:7.1e}" for _, t_ in r["grid"]))
    w("")
    w("  box          crossings (I6): M_t where the floor meets ...          chance the pole mass is below (I7, pole = MC)")
    for r in res:
        cr = "; ".join(f"{lab} {c_['M_t']:.2f}" if math.isfinite(c_["k"]) else
                       f"{lab} {'< grid' if c_['k'] < 0 else '> grid'}" for lab, c_ in r["cross"].items())
        ch = ", ".join(f"{lab} {100 * v_['pole = MC']:.0f} %" for lab, v_ in r["chance"].items())
        w(f"  {r['label']:<11s}  {cr}")
        w(f"  {'':<11s}  {ch or 'no crossing on the grid'}")
    w("")
    lnshift = []
    for r in res[1:]:
        d_ = [math.log(t_ / t0_) for (_, t_), (_, t0_) in zip(r["grid"], base["grid"])]
        lnshift.append((r["label"], min(d_), max(d_)))
        w(f"  box {r['label']} against box 1: ln tau_min moves by {min(d_):+.2f} to {max(d_):+.2f} over the grid"
          f" ({min(d_) / base['slope']:+.2f} to {max(d_) / base['slope']:+.2f} sigma(M_t) of I6's slope)")
    w("")
    # self-checks
    exp = open(EXPECTED, encoding="utf-8").read()
    want_c = re.search(r"tau\(p -> e\+ pi0\), M_t central: (.*?) yr for", exp).group(1)
    want_x = re.search(r"the top mass where the e\+ pi0 floor meets each experiment: (.*?) \(M_t now", exp).group(1)
    got_c = _fmt_rows(base, "data")
    got_x = "; ".join(f"{lab} at M_t = {c_['M_t']:.2f} GeV" for lab, c_ in base["cross"].items())
    want_x_bare = re.sub(r" \(other inputs: [^)]*\)", "", want_x)
    checks = [
        ("(a) box 1 reproduces the committed inverse output: floors at the central M_t and the crossings",
         got_c == want_c and got_x == want_x_bare, f"{got_c} | {got_x}"),
        ("(b) at every box every reported extreme re-evaluates as feasible and none lies beyond a feasible scan point",
         all(x_["ok"] for r in res for x_ in r["rows"]) and all(r["grid_ok"] for r in res), ""),
        ("(c) the (15,2,2)'s light condition holds at every scan point, every box",
         all(r["light15_residual"] < TOL for r in res), f"max residual {max(r['light15_residual'] for r in res):.0e}"),
        ("(d) I7's MS-bar crossings are I6's own, every box", all(r["same_I6"] < TOL for r in res),
         f"max |dk| {max(r['same_I6'] for r in res):.1e}"),
    ]
    w("SELF-CHECKS")
    w("-" * 78)
    for name, ok, det in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" ({det})" if det else ""))
    w(bar)
    w(f"  {sum(1 for _, ok, _ in checks if ok)}/{len(checks)} checks pass")
    w(bar)
    print("\n".join(out))
    print(f"Elapsed: {time.perf_counter() - t0:.0f} s (per box: " + ", ".join(f"{r['seconds']:.0f}" for r in res) + ")")
    return 0 if all(ok for _, ok, _ in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
