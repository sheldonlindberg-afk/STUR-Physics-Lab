"""Theory sim, part 3: the neutrino fits of PS+15 redone at each (15,2,2) mass instead of at M_I.

T15b scans the (15,2,2) mass M_15 = r M_I; as r rises the chain's M_I rises, but its table reuses T15's neutrino fits,
which were made with the charged-fermion masses at r = 1. This script makes the fits again at each r: the masses and quark
mixing at M_I(r) (SM matrix running below it, as T15), the same search (so10_sum_rule: type I, type I + II, the same seeds
and polish), then T15b's own test on the new fits: a fit needs v_R >= its perturbative floor and, at the chain's v_R =
M_I/g_R, the light Higgs's 126 share f, which needs the one quartic lambda = sqrt(f/(1 - f)) (M_15/v_R)^2 / 0.866.
Each r takes about twelve minutes (the fit search is the cost); the output is written as each r finishes.

    python3 theory/ps15_neutrino_refit.py            r = 10^(k/4), k = 0..4
"""
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "sims"))
import so10_flavour as S  # noqa: E402

C_MIX = math.sqrt(3) / 2      # T15c's Clebsch (delta = 0.866 lambda v_R^2)


def main(ks=(0, 1, 2, 3, 4)):
    steps = int(S.NUMERICS["rg_steps_per_efold"])
    grid = int(S.NUMERICS["phase_grid"])
    S._derived_vub_over_vcb()
    runner = S.FlavourRunner(S._float_inputs(), steps)
    flav = S.run_flavour([runner.mt_msbar], steps, grid)
    flav["evaluation_scales"] = [runner.mt_msbar]
    x = S._float_inputs()
    defs = S.so10_chains()
    ch = defs["PS+15"]
    k_vev = flav["runner"].v / math.sqrt(2)
    lam_max = S.num("potential_lambda_max")
    rows = []
    print("=" * 78)
    print("THEORY SIM: PS+15's NEUTRINO FITS REDONE AT EACH (15,2,2) MASS")
    print("=" * 78)
    print("  r = M_15/M_I    M_I (GeV)   g_R    fits (I / I+II)   lambda needed (T15b's test on the new fits)")
    sys.stdout.flush()
    for k in ks:
        r = 10 ** (k / S.num("t15_steps_per_decade"))
        base = dict(defs["PS"], step=(r, ch["b1"], ch["b2"]), sm_step=ch["sm_step"])
        q = S.solve_chain(base, x, 2)
        g_r = math.sqrt(4 * math.pi / q["inv_alpha_MI"][2])
        y = S.yukawas_at_scale(flav, q["M_I"])
        sr = S.so10_sum_rule(flav, q["M_I"], q["M_I"], y["masses"], y["V"], g_r)
        v_r = q["M_I"] / g_r
        m15 = r * q["M_I"]
        pts = [p_ for t_ in (sr["type1"], sr["type12"]) if t_.get("fits_found") for p_ in t_["fit_points"]]
        best = None
        for p_ in pts:
            floor = p_["M_R_over_M_I"] * q["M_I"] / (2 * math.sqrt(4 * math.pi))
            f_need = (v_r / (4 * k_vev * p_["M_R_per_dm"])) ** 2 * (1 + p_["r126"] ** 2)
            if v_r < floor or f_need >= 1:
                continue
            lam = math.sqrt(f_need / (1 - f_need)) * (m15 / v_r) ** 2 / C_MIX
            if best is None or lam < best[0]:
                best = (lam, f_need)
        rows.append({"r": r, "M_I": q["M_I"], "g_R": g_r, "n1": sr["type1"]["fits_found"], "n12": sr["type12"]["fits_found"],
                     "lam": best[0] if best else None, "f": best[1] if best else None, "ok": bool(best) and best[0] <= lam_max})
        lam_txt = f"{best[0]:.4f} (f = {best[1]:.1e})" if best else "no fit passes"
        print(f"  {r:8.2f}      {q['M_I']:.3e}  {g_r:.3f}   {sr['type1']['fits_found']:3d} / {sr['type12']['fits_found']:3d}      {lam_txt}   "
              f"{'within' if rows[-1]['ok'] else 'outside'} |lambda| <= {lam_max:g}")
        sys.stdout.flush()
    return rows


if __name__ == "__main__":
    t0 = time.perf_counter()
    main()
    print(f"Elapsed: {time.perf_counter() - t0:.1f} s")
