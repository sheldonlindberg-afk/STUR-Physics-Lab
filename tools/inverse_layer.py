#!/usr/bin/env python3
"""
STUR Physics Lab: the inverse sim. The one hypothesis that fails no condition, SO(10) via Pati-Salam with the 126's
(15,2,2) near the intermediate scale (PS+15), run backwards: every measured number is a constraint, solved for the
theory's unknowns, and whatever the data leave free is mapped onto what is still to be measured.

  I1. alpha_1, alpha_2, alpha_3 at M_Z  -> M_I, M_GUT, alpha_GUT            (three data, three unknowns: solved exactly)
  I2. m_h, M_t (with alpha_s)          -> lambda_SM(M_I), and the vacuum's ceiling M_I < mu_0
      eta_B (leptogenesis)             -> the floor M_I >= M_1,min g_R / (2 sqrt(4 pi))
  I3. that window in M_I, pulled back through the potential's heavy spectrum
                                        -> the range of tau(p -> e+ pi0) the data allow
  I4. the three dimension-six channels -> ratios fixed by the CKM matrix and the lattice alone
  I5. the lepton masses and the PMNS data -> the 10 + 126 Yukawas (type I + II fits) -> the Dirac CP phase

A forward scan draws the unknowns from a box and reports how often a prediction comes out; this file instead asks
which values of the unknowns the data allow and reports the extremes of every prediction over that set. Where the
extremes depend on an assumption (the size of the couplings, how far a heavy mass may be tuned below its natural
value), the assumption is a stated parameter and the result is given as a function of it.

THE SAME ROUTINES. Every routine and table below the marker is copied unchanged from sims/so10_flavour.py by
tools/build_inverse.py, and tests/test_inverse.py fails if any copy differs. Only the inverse stages, the self-checks
and the report are written here. Why every other route is excluded is computed in production_v2_2.py and
sims/so10_flavour.py; why PS+15 fails no condition is computed in unified/so10_ps15.py.

One self-contained script. Python 3.8+, standard library only.

THE RULE: NOTHING IN THIS FILE IS TUNED OR FITTED.
  * Every measured number is in INPUTS, with its uncertainty and its source.
  * Every measured number used only to judge the results is in COMPARISONS. Those never enter a calculation.
  * Every numerical-method setting is in NUMERICS; published coefficients are in LITERATURE, each with a self-check.
  tests/test_inverse.py enforces the rule as tests/test_sims.py does for the sims.
"""
import cmath
from decimal import Decimal, localcontext
from fractions import Fraction as Fr
import itertools
import argparse
import json
import math
import sys
import time
from typing import Any, Callable, Dict, List, Sequence, Tuple

VERSION = "inverse v1 (SO(10) via Pati-Salam with a light (15,2,2), solved from the data; routines from sims/so10_flavour.py)"

# @@SHARED@@

# =============================================================================
# I. THE INVERSE STAGES
# =============================================================================
CHAIN = "PS+15"
HYPOTHESIS = "SO(10) via PS+15"
GAUGE_INPUTS = ("alpha_em_inv_MZ", "s2_hat_Z", "alpha_s_MZ")

STAGES: Dict[str, Dict[str, Any]] = {
    "cosmology": {"part": "A", "level": "conditional", "assumes": "flat LambdaCDM (for the leptogenesis floor's g_s)"},
    "flavour": {"part": "B", "level": "numerical", "assumes": "QCD running of the quark masses; the SM's matrix running"},
    "planck_units": {"part": "H1", "level": "exact", "assumes": "none"},
    "criticality": {"part": "L", "level": "conditional", "assumes": "the SM's three-loop running and matching below M_I"},
    "neutrinos": {"part": "P", "level": "numerical", "assumes": "three light neutrinos"},
    "proton_decay": {"part": "Q", "level": "conditional", "assumes": "Super-K's limits; A_L at two loops"},
    "baryon_asymmetry": {"part": "S", "level": "conditional",
                         "assumes": "leptogenesis: hierarchical right-handed neutrinos, thermal, efficiency kappa <= 1"},
    "inverse_gauge": {"part": "I1", "level": "conditional",
                      "assumes": "SO(10) -> Pati-Salam -> SM, the (15,2,2) at M_I, the inert doublet at its freeze-out "
                                 "mass; two-loop running with MS-bar vector constants"},
    "inverse_window": {"part": "I2", "level": "conditional",
                       "assumes": "the vacuum condition lambda_SM(M_I) > 0 (Part T15g), the SM alone below M_I (no inert "
                                  "doublet in the cap) and no threshold at M_I; M_1 <= 2 sqrt(4 pi) M_I/g_R"},
    "inverse_potential": {"part": "I3", "level": "conditional",
                          "assumes": "T9-T11's potential with the (15,2,2) light; leading-log thresholds; the coupling "
                                     "box and the cancellation floor stated with each result"},
    "inverse_channels": {"part": "I4", "level": "conditional",
                         "assumes": "dimension six only; symmetric Yukawas (10 + 126); mixings at one for e+ pi0"},
    "inverse_topmass": {"part": "I6", "level": "conditional",
                        "assumes": "I3's potential, box and cancellation floor; the vacuum ceiling at each M_t; the other "
                                   "inputs' effects at leading order (linear in ln tau and ln mu0)"},
    "inverse_ceiling": {"part": "I7", "level": "conditional",
                        "assumes": "I6's floors; the theory errors shift the ceiling by one factor over the grid; "
                                   "Gaussian errors for the chances (the definitions of the scale are shown apart)"},
    "inverse_neutrinos": {"part": "I5", "level": "numerical",
                          "assumes": "the 10 + 126 sum rule at M_I; type I + II fits from seeded starts; M_R = 2 f v_R "
                                     "with f perturbative at M_I only (its running to M_GUT is shown apart: the fits "
                                     "need f above its ceiling, theory/ps15_majorana.py)"},
    "self_checks": {"part": "-", "level": "validation", "assumes": "tests the calculation, not the physics"},
}
CROSS_EDGES: Dict[Tuple[str, str], str] = {}


def flavour_core(steps: int) -> Dict[str, Any]:
    """Part B's running alone: the quark masses run to m_t(m_t)."""
    central = FlavourRunner(_float_inputs(), steps)
    return {"runner": central, "ratios": central.ratios_at([central.mt_msbar])}


def proton_core(flav: Dict[str, Any]) -> Dict[str, Any]:
    """Part Q's long-distance factor and Super-K's limits."""
    return {"A_L": proton_long_distance(flav["runner"], _float_inputs()),
            "A_L_one_loop": proton_long_distance(flav["runner"], _float_inputs(), 1),
            "limit_e_pi0": _comparison("tau_p_e_pi0")[0], "limit_K_nu": _comparison("tau_p_K_nu")[0],
            "limit_pi_nu": _comparison("tau_p_pi_nu")[0]}


def inverse_gauge(pdk: Dict[str, Any]) -> Dict[str, Any]:
    """I1. The three couplings at M_Z solved for M_I, M_GUT and alpha_GUT (two loops), each input moved by its sigma."""
    x0 = _float_inputs()
    ch = so10_chains()[CHAIN]
    a_l = pdk["A_L"]

    def solve(x: Dict[str, float]) -> Dict[str, Any]:
        s_ = solve_chain(ch, x, 2)
        s_["tau_p_years"] = proton_lifetime(x, s_["M_GUT"], s_["alpha_GUT"], None, a_l, ch, s_)
        return s_
    sol = solve(x0)
    keys = {"ln M_I": lambda s_: math.log(s_["M_I"]), "ln M_GUT": lambda s_: math.log(s_["M_GUT"]),
            "1/alpha_GUT": lambda s_: 1 / s_["alpha_GUT"], "ln tau_p": lambda s_: math.log(s_["tau_p_years"])}
    jac: Dict[str, Dict[str, float]] = {k_: {} for k_ in keys}
    for name in GAUGE_INPUTS:
        hi, lo = (solve(_float_inputs({name: inp(name) + k_ * sig(name)})) for k_ in (1, -1))
        for k_, f_ in keys.items():
            jac[k_][name] = (f_(hi) - f_(lo)) / 2
    sigma = {k_: math.sqrt(sum(v_ ** 2 for v_ in jac[k_].values())) for k_ in keys}
    return {"chain": ch, "sol": sol, "per_input": jac, "sigma": sigma, "consistent": sol["consistent"]}


def inverse_window(crit: Dict[str, Any], bau: Dict[str, Any], gauge: Dict[str, Any]) -> Dict[str, Any]:
    """I2. What m_h, M_t and eta_B allow for M_I: the vacuum's ceiling mu_0 (Part T15g) and leptogenesis's floor."""
    sol = gauge["sol"]
    vac = chain_vacuum(crit, {CHAIN: {"loop2": sol}})
    mh = _comparison("m_h")[0]
    lg = bau["leptogenesis"]
    m1_full, m1_nat = min(r_["M1_min"] for r_ in lg["rows"]), lg["M1_min_natural"][0]
    per_mi = m_r_ceiling(sol) / sol["M_I"]                         # M_1 <= per_mi * M_I
    s_t, step = sig("M_t"), num("inverse_mt_step")
    grid = []                                                        # I6: the ceiling over the top mass's range
    for j_ in range(-int(num("inverse_mt_below")), int(num("inverse_mt_above")) + 1):
        k_ = j_ * step
        mt_ = inp("M_t") + k_ * s_t
        grid.append({"k": k_, "M_t": mt_, "mu0": vac["mu0"] if j_ == 0 else instability_scale(crit, mh, {"M_t": mt_})})
    s_mh, s_as = _comparison("m_h")[1], sig("alpha_s_MZ")
    mu0_mh = [instability_scale(crit, mh + k_ * s_mh) for k_ in (-1, 1)]
    mu0_as = [instability_scale(crit, mh, {"alpha_s_MZ": inp("alpha_s_MZ") + k_ * s_as}) for k_ in (-1, 1)]
    return {"mt_grid": grid, "mu0_m_h": mu0_mh, "mu0_alpha_s": mu0_as, "M_I": sol["M_I"], "lambda_SM_at_MI": vac["rows"][CHAIN]["lambda_SM_at_MI"], "mu0": vac["mu0"],
            "mu0_band": vac["mu0_band_Mt"], "lambda_at_mu0": lambda_at_scale(crit, mh, vac["mu0"]),
            "M1_min": m1_full, "M1_min_natural": m1_nat, "M1_per_M_I": per_mi,
            "floor": m1_full / per_mi, "floor_natural": m1_nat / per_mi,
            "ceiling": vac["mu0"], "ceiling_band": vac["mu0_band_Mt"]}


def _free_couplings(ctx: Dict[str, Any]) -> List[Tuple[str, str]]:
    """The free couplings of one potential point, in a fixed order (the 126's fixed coupling left out)."""
    free126 = [k_ for k_ in ("cubic", "D", "E") if k_ != ctx["k_fix"]]
    return ([("lam", q) for q in QUARTICS_210] + [("eta", "")] + [("k126", k_) for k_ in free126]
            + [("k10", ""), ("mix10", "")])


def inverse_potential(gauge: Dict[str, Any], window: Dict[str, Any], pdk: Dict[str, Any]) -> Dict[str, Any]:
    """I3. The window in M_I pulled back through T9-T11's potential with the (15,2,2) light: the extremes of tau(e+ pi0)
    over every coupling point inside the box whose heavy masses^2 are at least 10^-n of the box (n = 1, 2, ...) and whose
    M_I is inside the window; compass searches from the scan's extreme points, the scan's own extremes kept."""
    x0 = _float_inputs()
    ch, base = gauge["chain"], gauge["sol"]
    a_l = pdk["A_L"]
    heavy = heavy_spectrum_band(ch, x0, base, a_l)
    nonlin = 0.0
    for r_, (_, rep, kind) in zip(heavy["rows"], PS_GUT_HEAVY):
        delta = [float(v_) / (2 * math.pi) for v_ in heavy_b(rep, kind)]
        q_ = solve_chain(ch, x0, 2, [-(delta[0] - delta[1]), -(delta[2] - delta[1])])
        dn = math.log(proton_lifetime(x0, q_["M_GUT"], q_["alpha_GUT"], None, a_l, ch, q_) / base["tau_p_years"])
        nonlin = max(nonlin, abs(dn + r_["dlntau"]) / max(abs(r_["dlntau"]), num("check_rel_tol")))
    kappa = [{"multiplet": r_["multiplet"], "kappa": -r_["dlntau"] / r_["dlnMI"]} for r_ in heavy["rows"]
             if "(15,2,2)" not in r_["multiplet"]]
    scan = potential_210_scan(heavy, base["alpha_GUT"], base["tau_p_years"], base["M_I"], pdk["limit_e_pi0"],
                              window["ceiling"], window["floor"], light15=True, points=int(num("t15h_points")),
                              keep_params=True)
    pts = scan["with_10"]["points"]
    ctx = potential_context(heavy, base["alpha_GUT"], _UniformStream(int(num("potential_seed"))), True)
    lam_max, eta_max = num("potential_lambda_max"), num("potential_eta_max")
    order = _free_couplings(ctx)
    bound = [eta_max if g_ in ("eta", "mix10") or (g_ == "k126" and k_ == "cubic") else lam_max for g_, k_ in order]
    fix_bound = eta_max if ctx["k_fix"] == "cubic" else lam_max

    def unpack(vec: Sequence[float]) -> Dict[str, Any]:
        p_: Dict[str, Any] = {"lam": {}, "k126": {}}
        for (g_, k_), v_ in zip(order, vec):
            if g_ in ("lam", "k126"):
                p_[g_][k_] = v_
            else:
                p_[g_] = v_
        c15, kf = ctx["c15"], ctx["k_fix"]
        p_["k126"][kf] = -sum(p_["k126"][k_] * c15[k_] for k_ in p_["k126"] if k_ != kf) / c15[kf]
        return p_

    def pack(p_: Dict[str, Any]) -> List[float]:
        return [p_[g_][k_] if g_ in ("lam", "k126") else p_[g_] for g_, k_ in order]

    def point(vec: Sequence[float], eps: float, lo: float, hi: float) -> Dict[str, Any] | None:
        if any(abs(v_) > b_ for v_, b_ in zip(vec, bound)):
            return None
        p_ = unpack(vec)
        if abs(p_["k126"][ctx["k_fix"]]) > fix_bound:
            return None
        p3 = potential_point(ctx, p_["lam"], p_["eta"], p_["k126"], p_["k10"], p_["mix10"], base["tau_p_years"],
                             base["M_I"])[2]
        if p3 is None or p3["m2_min"] < eps or not lo <= p3["M_I"] <= hi:
            return None
        return p3
    n_seeds, steps0 = int(num("inverse_seeds")), [b_ / num("inverse_step_div") for b_ in bound]
    min_step = min(bound) / num("inverse_min_step_div")
    rows = []
    windows = (("data", window["floor"], window["ceiling"]), ("M_t-1s", window["floor"], max(window["ceiling_band"])),
               ("none", 0.0, math.inf))

    def extreme(sense: str, seeds: List[Dict[str, Any]], eps: float, lo: float, hi: float) -> Dict[str, Any]:
        sgn = 1 if sense == "min" else -1
        best = None

        def f_(vec: List[float]) -> float:
            p3 = point(vec, eps, lo, hi)
            return math.inf if p3 is None else sgn * math.log(p3["tau_p"])
        for sd in seeds:
            v_, fv = _minimize(f_, pack(sd["params"]), steps0, min_step)
            if best is None or fv < best[1]:
                best = (v_, fv)
        p3 = point(best[0], eps, lo, hi)
        return {"tau_p": p3["tau_p"], "M_I": p3["M_I"], "m2_min": p3["m2_min"], "triplet_light": p3["triplet_light"],
                "params": unpack(best[0]), "feasible_again": point(best[0], eps, lo, hi) is not None}

    def feasible(eps: float, lo: float, hi: float) -> List[Dict[str, Any]]:
        return sorted((p_ for p_ in pts if p_["m2_min"] >= eps and lo <= p_["M_I"] <= hi), key=lambda p_: p_["tau_p"])
    for n_ in range(1, int(num("inverse_cancellations")) + 1):
        eps = 10.0 ** -n_ * lam_max
        for wname, lo, hi in windows:
            feas = feasible(eps, lo, hi)
            row: Dict[str, Any] = {"n": n_, "eps": eps, "window": wname, "feasible": len(feas)}
            if feas:
                row["scan_min"], row["scan_max"] = feas[0]["tau_p"], feas[-1]["tau_p"]
                for sense, seeds in (("min", feas[:n_seeds]), ("max", feas[-n_seeds:])):
                    row[sense] = extreme(sense, seeds, eps, lo, hi)
            rows.append(row)
    mt_rows = []                                                     # I6: the floor at each top mass's ceiling
    for g_ in window["mt_grid"]:
        for n_ in range(1, int(num("inverse_cancellations")) + 1):
            eps = 10.0 ** -n_ * lam_max
            feas = feasible(eps, window["floor"], g_["mu0"])
            row = {"n": n_, "eps": eps, "k": g_["k"], "M_t": g_["M_t"], "mu0": g_["mu0"], "feasible": len(feas)}
            if feas:
                row["scan_min"] = feas[0]["tau_p"]
                row["min"] = extreme("min", feas[:n_seeds], eps, window["floor"], g_["mu0"])
            mt_rows.append(row)
    in_window = [p_ for p_ in pts if window["floor"] <= p_["M_I"] <= window["ceiling"]]

    def quant(sample: List[Dict[str, Any]]) -> Tuple[float, float, float]:
        v_ = sorted(p_["tau_p"] for p_ in sample)
        return (v_[len(v_) // 6], v_[len(v_) // 2], v_[(5 * len(v_)) // 6]) if v_ else (math.nan,) * 3
    return {"responses": heavy["rows"], "kappa": kappa, "nonlinearity": nonlin, "tried": scan["tried"],
            "viable": len(pts), "light15": scan["with_10"]["light15"], "rows": rows, "mt_rows": mt_rows,
            "in_window": len(in_window),
            "quantiles_all": quant(pts), "quantiles_window": quant(in_window),
            "frac_window_proton_ok": (sum(1 for p_ in in_window if p_["tau_p"] > pdk["limit_e_pi0"]) / len(in_window)
                                      if in_window else math.nan),
            "frac_window_hk": (sum(1 for p_ in in_window if p_["tau_p"] > _comparison("tau_p_e_pi0_HK")[0]) / len(in_window)
                               if in_window else math.nan),
            "base_tau_p": base["tau_p_years"], "base_M_I": base["M_I"], "lambda_max": lam_max, "eta_max": eta_max}


def inverse_channels(gauge: Dict[str, Any], pdk: Dict[str, Any], pot: Dict[str, Any]) -> Dict[str, Any]:
    """I4. e+ pi0, nubar K+, nubar pi+ at the solution, and their ratios over every heavy multiplet's solve."""
    x0 = _float_inputs()
    ch, base, a_l = gauge["chain"], gauge["sol"], pdk["A_L"]
    at = proton_channels(x0, base, a_l, ch, pdk)
    spread = {c_: [at["ratio"][c_], at["ratio"][c_]] for c_ in ("nu_K", "nu_pi")}
    for _, rep, kind in PS_GUT_HEAVY:
        delta = [float(v_) / (2 * math.pi) for v_ in heavy_b(rep, kind)]
        q_ = solve_chain(ch, x0, 2, [delta[0] - delta[1], delta[2] - delta[1]])
        r_ = proton_channels(x0, q_, a_l, ch, pdk)["ratio"]
        for c_ in spread:
            spread[c_] = [min(spread[c_][0], r_[c_]), max(spread[c_][1], r_[c_])]
    sig_r = {c_: _propagate(lambda x, c_=c_: proton_channels(x, base, a_l, ch, pdk)["ratio"][c_],
                            ("W_pi0_RL", "W_pi0_LL", "W_K_usR_dL", "W_K_udR_sL", "W_pip_duR_dL", "V_ud", "CKM_lambda"))
             for c_ in ("nu_K", "nu_pi")}
    qw = pot["quantiles_window"]
    lo_ = min((r_["min"]["tau_p"] for r_ in pot["rows"] if r_["window"] == "data" and "min" in r_), default=math.nan)
    return {"at_solution": at, "ratio_spread": spread, "ratio_sigma": sig_r,
            "median_window": {c_: at["ratio"][c_] * qw[1] for c_ in at["ratio"]},
            "lowest": {c_: at["ratio"][c_] * lo_ for c_ in at["ratio"]}}


def _crossing(grid: List[Tuple[float, float]], target: float) -> float:
    """The k where ln tau_min(k) crosses ln target (linear in k between grid points); -inf/+inf if outside the grid."""
    lt = math.log(target)
    for (k0, t0), (k1, t1) in zip(grid, grid[1:]):
        if (math.log(t0) - lt) * (math.log(t1) - lt) <= 0 and t0 != t1:
            return k0 + (k1 - k0) * (lt - math.log(t0)) / (math.log(t1) - math.log(t0))
    return -math.inf if math.log(grid[0][1]) > lt else math.inf


def inverse_topmass(gauge: Dict[str, Any], window: Dict[str, Any], pot: Dict[str, Any], chn: Dict[str, Any],
                    pdk: Dict[str, Any]) -> Dict[str, Any]:
    """I6. The floor on tau(e+ pi0) as a function of the top mass: I3's search at the vacuum ceiling of each M_t on a
    grid, made monotone (a lower M_t raises the ceiling, so its feasible set holds every higher M_t's); the M_t where the
    floor meets Super-K's limit and Hyper-K's reach; alpha_s, the other gauge inputs, m_h and the lattice matrix
    elements propagated at leading order (each moves ln tau of every point and the ceiling against M_I)."""
    x0 = _float_inputs()
    ch, base, a_l = gauge["chain"], gauge["sol"], pdk["A_L"]
    targets = {"Super-K": pdk["limit_e_pi0"], "Hyper-K 3 sigma": _comparison("tau_p_e_pi0_HK_3sigma")[0],
               "Hyper-K 90 % CL": _comparison("tau_p_e_pi0_HK")[0]}
    s_t = sig("M_t")
    # one input's leading-order shift of ln tau_min: d ln tau - kappa (d ln mu0 - d ln M_I)
    jac = gauge["per_input"]
    lat = {n_: (math.log(proton_lifetime(_float_inputs({n_: inp(n_) + sig(n_)}), base["M_GUT"], base["alpha_GUT"], None,
                                         a_l, ch, base))
                - math.log(proton_lifetime(_float_inputs({n_: inp(n_) - sig(n_)}), base["M_GUT"], base["alpha_GUT"], None,
                                           a_l, ch, base))) / 2 for n_ in ("W_pi0_RL", "W_pi0_LL")}
    d_mu0 = {"alpha_s_MZ": (math.log(window["mu0_alpha_s"][1]) - math.log(window["mu0_alpha_s"][0])) / 2,
             "m_h": (math.log(window["mu0_m_h"][1]) - math.log(window["mu0_m_h"][0])) / 2}
    out_rows = []
    for n_ in range(1, int(num("inverse_cancellations")) + 1):
        raw = sorted(((r_["k"], r_["min"]["tau_p"], r_["mu0"]) for r_ in pot["mt_rows"] if r_["n"] == n_ and "min" in r_))
        if len(raw) < 2:
            continue
        env, run_min, repaired = [], math.inf, 0
        for k_, t_, mu_ in reversed(raw):                            # from the highest M_t down: the running minimum
            if t_ > run_min:
                repaired += 1
            run_min = min(run_min, t_)
            env.append((k_, run_min, mu_))
        env.reverse()
        kap = -((math.log(env[-1][1]) - math.log(env[0][1])) / (math.log(env[-1][2]) - math.log(env[0][2])))
        shifts = {nm: jac["ln tau_p"][nm] + kap * jac["ln M_I"][nm] - kap * d_mu0.get(nm, 0.0) for nm in GAUGE_INPUTS}
        shifts["m_h"] = -kap * d_mu0["m_h"]
        shifts.update(lat)
        sigma_ln = math.sqrt(sum(v_ ** 2 for v_ in shifts.values()))
        slope = (math.log(env[-1][1]) - math.log(env[0][1])) / (env[-1][0] - env[0][0])   # d ln tau_min / d k
        grid = [(k_, t_) for k_, t_, _ in env]
        cross = {}
        for lab, tv in targets.items():
            k_c = _crossing(grid, tv)
            band = [_crossing(grid, tv * math.exp(sgn * sigma_ln)) for sgn in (1, -1)]
            cross[lab] = {"tau": tv, "k": k_c, "M_t": inp("M_t") + k_c * s_t if math.isfinite(k_c) else k_c,
                          "k_band": band}
        out_rows.append({"n": n_, "eps": 10.0 ** -n_ * pot["lambda_max"], "grid": env, "repaired": repaired,
                         "kappa": kap, "slope_per_sigma": slope, "shifts": shifts, "sigma_ln": sigma_ln, "cross": cross})
    deep = out_rows[-1] if out_rows else None
    k_lowest = chn["at_solution"]["ratio"]["nu_K"] * min(t_ for _, t_, _ in deep["grid"]) if deep else math.nan
    k_k = (_crossing([(k_, t_) for k_, t_, _ in deep["grid"]],
                     _comparison("tau_p_K_nu_HK")[0] / chn["at_solution"]["ratio"]["nu_K"]) if deep else math.nan)
    return {"nu_K_cross_k": k_k, "nu_K_cross_M_t": inp("M_t") + k_k * s_t if math.isfinite(k_k) else k_k, "rows": out_rows, "targets": targets, "M_t": inp("M_t"), "sigma_M_t": s_t,
            "nu_K_ratio": chn["at_solution"]["ratio"]["nu_K"], "nu_K_lowest": k_lowest,
            "nu_K_reach": _comparison("tau_p_K_nu_HK")[0], "grid_k": [g_["k"] for g_ in window["mt_grid"]]}


def _k_at_ln_mu(grid: List[Tuple[float, float]], ln_mu: float) -> float:
    """The k where ln mu0(k) = ln_mu (mu0 falls with k; linear in k between grid points); -inf/+inf outside the grid."""
    for (k0, m0), (k1, m1) in zip(grid, grid[1:]):
        if (m0 - ln_mu) * (m1 - ln_mu) <= 0 and m0 != m1:
            return k0 + (k1 - k0) * (ln_mu - m0) / (m1 - m0)
    return -math.inf if ln_mu > grid[0][1] else math.inf


def _phi(x: float) -> float:
    return (1 + math.erf(x / math.sqrt(2))) / 2


def inverse_ceiling(crit: Dict[str, Any], window: Dict[str, Any], top: Dict[str, Any]) -> Dict[str, Any]:
    """I7. How well the vacuum's ceiling is known, and so how sharp I6's test is: the RGEs' theory errors on lambda and
    y_t at M_t (Buttazzo et al.), which instability scale the condition means, and what the measured top mass is
    (Hoang). Each moves I6's crossings; together with the inputs' errors they give the chance that Super-K's limit
    already conflicts with PS+15 and that Hyper-K sees e+ pi0."""
    mh = _comparison("m_h")[0]
    bz = crit["buttazzo"]
    mu_c = window["mu0"]
    th = {}
    for key, d_ in (("lambda", bz["lambda_th"]), ("y_t", bz["yt_th"])):
        mus = []
        for sgn in (1, -1):
            c2 = dict(crit)
            c2["smdr"] = dict(crit["smdr"])
            c2["smdr"][key] += sgn * d_
            mus.append(instability_scale(c2, mh))
        th[key] = {"shift": d_, "mu0": mus, "d_ln_mu0": (math.log(mus[0]) - math.log(mus[1])) / 2}
    s_th = math.sqrt(sum(v_["d_ln_mu0"] ** 2 for v_ in th.values()))
    dfn = LITERATURE["instability_scale_definitions"]["value"]
    l_v, i_v = lit_num(dfn["lambda_over_V"]), lit_num(dfn["I_over_V"])
    defs = {"lambda = 0 (MS-bar; I2-I6)": 1.0, "the barrier, Lambda_V": 1 / l_v, "lambda_eff = 0, Lambda_I": i_v / l_v}
    tmi = LITERATURE["top_mass_interpretation"]["value"]
    s_int, s_ren, msr = (lit_num(tmi[k_]) for k_ in ("interpretation_GeV", "renormalon_GeV", "msr_shift_GeV"))
    s_t = top["sigma_M_t"]
    s_meas = math.sqrt(s_t ** 2 + s_int ** 2 + s_ren ** 2)
    lgrid = [(g_["k"], math.log(g_["mu0"])) for g_ in window["mt_grid"]]

    def ln_mu_at(k_: float) -> float:
        for (k0, m0), (k1, m1) in zip(lgrid, lgrid[1:]):
            if k0 <= k_ <= k1:
                return m0 + (m1 - m0) * (k_ - k0) / (k1 - k0)
        return math.nan
    rows = []
    for r_ in top["rows"]:
        cr = {}
        for lab, c_ in r_["cross"].items():
            if not math.isfinite(c_["k"]):
                continue
            star = ln_mu_at(c_["k"])                         # the ceiling at which the floor meets the target
            by_def = {}
            for dname, ratio in defs.items():                # the true ceiling is ratio x the MS-bar one
                k_d = _k_at_ln_mu(lgrid, star - math.log(ratio))
                edge = lgrid[-1][0] if k_d > 0 else lgrid[0][0]      # off the grid: a bound at its edge
                by_def[dname] = {"k": k_d, "bound": not math.isfinite(k_d),
                                 "M_t": top["M_t"] + (k_d if math.isfinite(k_d) else edge) * s_t}
            k_th = [_k_at_ln_mu(lgrid, star - sgn * s_th) for sgn in (1, -1)]
            s_k_th = abs(k_th[0] - k_th[1]) / 2 if all(math.isfinite(x_) for x_ in k_th) else math.inf
            b0, b1 = c_["k_band"]
            s_k_in = abs(b1 - b0) / 2 if math.isfinite(b0) and math.isfinite(b1) else math.inf
            s_cross = math.sqrt(s_k_th ** 2 + s_k_in ** 2) * s_t
            tot = math.sqrt(s_meas ** 2 + s_cross ** 2)
            chance = {}
            for dname, v_ in by_def.items():
                chance[dname] = {sch: _phi((v_["M_t"] - (top["M_t"] + sh_)) / tot)
                                 for sch, sh_ in (("pole = MC", 0.0), ("MSR(1.3 GeV) = MC", msr))}
            cr[lab] = {"M_t": c_["M_t"], "by_def": by_def, "sigma_theory_GeV": s_k_th * s_t,
                       "sigma_inputs_GeV": s_k_in * s_t, "sigma_total_GeV": tot, "chance": chance,
                       "gap_sigma": (c_["M_t"] - top["M_t"]) / tot}
        rows.append({"n": r_["n"], "eps": r_["eps"], "cross": cr})
    at_ = dfn["at"]
    mu_ref = instability_scale(crit, lit_num(at_["M_h"]), {"M_t": lit_num(at_["M_t"]), "alpha_s_MZ": lit_num(at_["alpha_s_MZ"])})
    ref_dev = math.log10(mu_ref) - (lit_num(dfn["log10_Lambda_V_GeV"]) + math.log10(l_v))
    fn_ = tmi["footnote_12_GeV"]
    return {"ref_mu0": mu_ref, "ref_dev_log10": ref_dev, "msr_in_footnote": abs(msr - lit_num(fn_[0])) <= lit_num(fn_[1]),
            "theory": th, "sigma_ln_mu0_theory": s_th, "definitions": defs, "interpretation_GeV": s_int,
            "renormalon_GeV": s_ren, "msr_shift_GeV": msr, "sigma_M_t_exp": s_t, "sigma_M_t_pole": s_meas,
            "rows": rows, "M_t": top["M_t"], "mu0": mu_c}


def inverse_neutrinos(flav: Dict[str, Any], gauge: Dict[str, Any]) -> Dict[str, Any]:
    """I5. Part Y at the solution's M_I: the sum rule (charged leptons) and the type I + II fits (neutrinos)."""
    sol = gauge["sol"]
    y_ = yukawas_at_scale(flav, sol["M_I"])
    out = so10_sum_rule(flav, sol["M_I"], sol["M_I"], y_["masses"], y_["V"], math.sqrt(4 * math.pi / sol["inv_alpha_MI"][2]))
    out["v_R"] = own_chain_v_r(out, flav)
    out["majorana"] = majorana_ceiling(sol)
    return out


MAJORANA_K, MAJORANA_C4, MAJORANA_C2 = 17.0, 45 / 4, 9 / 2      # theory/ps15_majorana.py: Pati-Salam's f RGE


def majorana_ceiling(sol: Dict[str, Any], n: int = 4000) -> Dict[str, Any]:
    """The largest f_3(M_I) that stays <= sqrt(4 pi) up to M_GUT: 16 pi^2 df/dt = 17 f^3 - (45/4 g4^2 + 9/2 g_R^2) f
    (theory/ps15_majorana.py derives it), the solution's couplings at M_I run up at one loop with the chain's b's;
    then M_R,3 <= 2 f_max v_R = 2 f_max M_I / g_R."""
    inv0 = [float(a_) for a_ in sol["inv_alpha_MI"]]
    b1 = [float(b_) for b_ in so10_chains()[CHAIN]["b1"]]
    t0, t1 = math.log(sol["M_I"]), math.log(sol["M_GUT"])
    k16 = 16 * math.pi ** 2

    def rhs(t: float, f: float) -> float:
        g4s, grs = (4 * math.pi / (inv0[i_] - b1[i_] / (2 * math.pi) * (t - t0)) for i_ in (0, 2))
        return f * (MAJORANA_K * f * f - MAJORANA_C4 * g4s - MAJORANA_C2 * grs) / k16

    def stays(f0: float, steps: int) -> bool:
        h_, t, f = (t1 - t0) / steps, t0, f0
        for _ in range(steps):
            k1 = rhs(t, f)
            k2 = rhs(t + h_ / 2, f + h_ / 2 * k1)
            k3 = rhs(t + h_ / 2, f + h_ / 2 * k2)
            k4 = rhs(t + h_, f + h_ * k3)
            f += h_ / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            t += h_
            if not math.isfinite(f) or f > PERTURBATIVE_LIMIT:
                return False
        return True

    def bisect(steps: int) -> float:
        lo, hi = 0.0, PERTURBATIVE_LIMIT
        for _ in range(50):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if stays(mid, steps) else (lo, mid)
        return lo
    f_max = bisect(n)
    g_r = math.sqrt(4 * math.pi / inv0[2])
    return {"f_max": f_max, "f_max_2n": bisect(2 * n), "M_R_max_over_M_I": 2 * f_max / g_r, "g_R": g_r}


def predictions(res: Dict[str, Any]) -> List[Dict[str, str]]:
    """Every number the inverse solve leaves to be measured, with what fixes it and what it still depends on."""
    g, w_, pot, chn, nu = (res["inverse_gauge"], res["inverse_window"], res["inverse_potential"], res["inverse_channels"],
                          res["inverse_neutrinos"])
    out = []
    for wname, lab in (("data", "M_t central"), ("M_t-1s", "M_t - 1 sigma")):
        data = [r_ for r_ in pot["rows"] if r_["window"] == wname and "min" in r_]
        if data:
            out.append({"quantity": f"tau(p -> e+ pi0), {lab}",
                        "value": ", ".join(f">= {r_['min']['tau_p']:.1e}" for r_ in data) + " yr for heavy masses^2 >= "
                                 + ", ".join(f"{r_['eps']:.0e}" for r_ in data) + " of the box",
                        "fixed_by": "alpha_i(M_Z), m_h, M_t, eta_B through the window in M_I (I1-I3)",
                        "depends_on": "how far a heavy mass may be tuned below its natural value; |couplings| <= "
                                      f"{pot['lambda_max']:.0f}; alpha_s moves ln tau by +/- {g['sigma']['ln tau_p']:.2f}; I2's SM-only"
                                      " cap (a small doublet portal)"})
    top = res["inverse_topmass"]
    if top["rows"]:
        deep = top["rows"][-1]
        parts = []
        for lab, c_ in deep["cross"].items():
            if math.isfinite(c_["k"]):
                b0, b1 = sorted(c_["k_band"])
                err = (f" (other inputs: {top['M_t'] + b0 * top['sigma_M_t']:.2f}-{top['M_t'] + b1 * top['sigma_M_t']:.2f})"
                       if math.isfinite(b0) and math.isfinite(b1) else "")
                parts.append(f"{lab} at M_t = {c_['M_t']:.2f} GeV{err}")
        out.append({"quantity": "the top mass where the e+ pi0 floor meets each experiment",
                    "value": "; ".join(parts) + f" (M_t now {top['M_t']:.2f} +/- {top['sigma_M_t']:.2f})",
                    "fixed_by": "the vacuum ceiling at each M_t through I3's potential (I6)",
                    "depends_on": f"heavy masses^2 >= {deep['eps']:.0e} of the box; |couplings| <= {pot['lambda_max']:.0f};"
                                  " the other inputs at leading order; I2's SM-only cap"})
    ce = res["inverse_ceiling"]
    if ce["rows"]:
        dc = ce["rows"][-1]["cross"]
        base_ = "lambda = 0 (MS-bar; I2-I6)"
        parts = [f"{lab} {100 * c_['chance'][base_]['pole = MC']:.0f} % ({100 * c_['chance'][base_]['MSR(1.3 GeV) = MC']:.0f} %"
                 " with the MSR reading)" for lab, c_ in dc.items() if base_ in c_["chance"]]
        out.append({"quantity": "chance that the top's pole mass lies below each crossing (Super-K: PS+15 already in"
                                " conflict; Hyper-K: e+ pi0 seen in ten years)",
                    "value": "; ".join(parts),
                    "fixed_by": "I6's crossings with the RGEs', the inputs' and the top mass's interpretation errors (I7)",
                    "depends_on": f"Gaussian errors; heavy masses^2 >= {ce['rows'][-1]['eps']:.0e} of the box; the MS-bar"
                                  " lambda = 0 reading of the vacuum condition (the other readings move each crossing)"})
    for c_, lab in (("nu_K", "tau(p -> nubar K+)/tau(e+ pi0)"), ("nu_pi", "tau(p -> nubar pi+)/tau(e+ pi0)")):
        sp_ = chn["ratio_spread"][c_]
        out.append({"quantity": lab, "value": f"{chn['at_solution']['ratio'][c_]:.3g} +/- {chn['ratio_sigma'][c_]:.2g}"
                                              f" (over the heavy spectrum {sp_[0]:.3g}-{sp_[1]:.3g})",
                    "fixed_by": "the CKM matrix and the lattice matrix elements (I4)",
                    "depends_on": "nothing of the potential or the fits (symmetric Yukawas); e+ pi0 takes the mixings at one"})
    t12 = nu["type12"]
    if t12.get("delta_deg_range"):
        out.append({"quantity": "Dirac CP phase delta (PMNS)",
                    "value": f"{t12['delta_deg_range'][0]:.0f}-{t12['delta_deg_range'][1]:.0f} deg over {t12['fits_found']} fits",
                    "fixed_by": "the lepton masses and the PMNS angles through the 10 + 126 Yukawas (I5)",
                    "depends_on": f"{t12['unknowns']} unknowns for {t12['data_points']} data: a range, not a value; "
                                  "M_R,3 above the Majorana coupling's perturbative ceiling (I5): Y126 non-perturbative "
                                  "below M_GUT"})
    out.append({"quantity": "M_I", "value": f"{w_['floor']:.1e}-{w_['ceiling']:.1e} GeV (solution {g['sol']['M_I']:.2e})",
                "fixed_by": "eta_B (floor) and m_h, M_t (ceiling)",
                "depends_on": "leptogenesis at efficiency <= 1; the tree-level vacuum condition with the SM alone below"
                              " M_I (the inert doublet and the threshold at M_I condition the ceiling: see I2)"})
    return out


# =============================================================================
# SELF-CHECKS
# =============================================================================
def self_checks_inverse(res: Dict[str, Any], steps: int) -> List[Tuple[str, bool, str]]:
    """The checks of so10_flavour that validate a routine the inverse stages use, and the inverse stages' own."""
    tol = num("check_rel_tol")
    checks: List[Tuple[str, bool, str]] = []

    def add(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))
    flav, crit = res["flavour"], res["criticality"]
    mj = res["inverse_neutrinos"]["majorana"]
    add("I5: the Majorana coupling's ceiling is converged (RK4 steps doubled, relative to check_rel_tol)",
        abs(mj["f_max"] - mj["f_max_2n"]) <= tol * mj["f_max"],
        f"f_max {mj['f_max']:.6f}, {abs(mj['f_max'] - mj['f_max_2n']):.1e}")
    b0, b1 = qcd_beta(5)
    add("QCD beta coefficients from Casimirs: b0(nf=5) = 23/3, b1(nf=5) = 116/3", b0 == Fr(23, 3) and b1 == Fr(116, 3),
        f"b0 = {b0}, b1 = {b1}")
    bsm = sm_gauge_b()
    add("SM gauge b_i from field content = (41/10, -19/6, -7)", bsm == (Fr(41, 10), Fr(-19, 6), Fr(-7)),
        f"b = {tuple(str(b) for b in bsm)}")
    mt = flav["runner"].mt_msbar
    fine = FlavourRunner(_float_inputs(), 2 * steps).ratios_at([mt])
    worst_rg = max(abs(fine[mt][k] / flav["ratios"][mt][k] - 1) for k in ("r_uc", "r_ct", "r_ds", "r_sb"))
    add("RG running converged (step count doubled)", worst_rg < num("check_rg_tol"), f"max rel change {worst_rg:.1e}")
    bz = crit["buttazzo"]
    tol_l = num("check_lit_tol")
    add("Three-loop RGEs: Buttazzo et al.'s couplings at M_t reproduce their Planck-scale values (two loops must miss)",
        bz["dev_3L"] < tol_l < bz["dev_2L"], f"max dev {bz['dev_3L']:.1e} at 3 loops, {bz['dev_2L']:.1e} at 2")
    sm_ = crit["smdr"]
    add("This script's own matching = SMDR's at its reference point, within Buttazzo et al.'s theory errors",
        abs(sm_["lambda"]) < bz["lambda_th"] and abs(sm_["y_t"]) < bz["yt_th"], f"lambda {sm_['lambda']:+.1e}, y_t {sm_['y_t']:+.1e}")
    pr_ = LITERATURE["proton_decay_d6"]["value"]["printed_exponents"]
    worst_q = max(abs(a_ - float(Fr(b_))) for m_ in ("SM", "MSSM") for o_ in ("S1", "S2")
                  for a_, b_ in zip(proton_exponents(m_, o_), pr_[m_][o_]))
    add("Proton decay: operator-running exponents -2 c_i/b_i from the script's b_i = Ellis et al.'s eq. 17", worst_q < tol,
        f"max abs diff {worst_q:.1e}")
    pa_ = LITERATURE["proton_decay_AL_two_loop"]["value"]["printed_exponents"]
    add("A_L at two loops: one gamma_1 (Nihei-Arafune) with the script's QCD beta gives their printed exponents"
        " for n_f = 4 and 5 exactly",
        all(proton_al_exponents(int(nf_)) == (Fr(2, 1) / qcd_beta(int(nf_))[0], Fr(v_)) for nf_, v_ in pa_.items()),
        f"A_L = {res['proton_decay']['A_L']:.4f}")
    nu_dev = so10_nu_sum_check(_float_inputs(), int(num("potential_seed")) + 13, int(num("nu_sum_check_draws")))
    add("Part Q1b: Nath-Fileviez Perez's eq. 22 with random symmetric-Yukawa mixings gives the closed forms (nubar K+:"
        " k1, |V_ud|, |V_us| only, no cross term; nubar pi+: eq. 549)", nu_dev < tol, f"max rel dev {nu_dev:.1e}")
    g = res["inverse_gauge"]
    add("I1: the two-loop solve is consistent (M_Z < M_I < M_GUT < M_P) and every input's sigma moves it smoothly",
        g["consistent"] and all(math.isfinite(v_) for v_ in g["sigma"].values()),
        ", ".join(f"sigma({k_}) = {v_:.2g}" for k_, v_ in g["sigma"].items()))
    w_ = res["inverse_window"]
    lam_tol = 1 / (16 * math.pi ** 2) * num("check_rel_tol") * 10 ** 3
    add("I2: lambda_SM vanishes at the ceiling mu_0 (the bisection's root)", abs(w_["lambda_at_mu0"]) < lam_tol,
        f"lambda_SM(mu_0) = {w_['lambda_at_mu0']:+.1e}")
    pot = res["inverse_potential"]
    add("I3: the leading-log responses are linear (a two-loop solve at the opposite sign) and the (15,2,2) light condition"
        " holds at every scan point", pot["nonlinearity"] < num("t15h_linear_tol") and pot["light15"]["residual"] < tol,
        f"nonlinearity {100 * pot['nonlinearity']:.0f} %, residual {pot['light15']['residual']:.0e}")
    ext_ok = all(r_[s_]["feasible_again"] for r_ in pot["rows"] for s_ in ("min", "max") if s_ in r_)
    brk_ok = all(r_["min"]["tau_p"] <= r_["scan_min"] and r_["max"]["tau_p"] >= r_["scan_max"]
                 for r_ in pot["rows"] if "min" in r_)
    nest_ok = all(a_["feasible"] <= b_["feasible"] for a_, b_ in zip(pot["rows"], pot["rows"][1:])
                  if a_["n"] == b_["n"] and a_["window"] != "none")
    add("I3: every reported extreme satisfies its constraints when re-evaluated, no feasible scan point lies beyond it, and"
        " the data's window only removes points", ext_ok and brk_ok and nest_ok,
        f"{sum(1 for r_ in pot['rows'] if 'min' in r_)} constrained searches")
    top = res["inverse_topmass"]
    same = []
    for wname, k_ in (("data", 0.0), ("M_t-1s", -1.0)):
        for r_ in pot["rows"]:
            if r_["window"] == wname and "min" in r_:
                g_ = [m_ for m_ in pot["mt_rows"] if m_["k"] == k_ and m_["n"] == r_["n"] and "min" in m_]
                same.append(abs(g_[0]["min"]["tau_p"] / r_["min"]["tau_p"] - 1) if g_ else math.inf)
    feas_ok = all(m_["min"]["feasible_again"] and m_["min"]["tau_p"] <= m_["scan_min"] for m_ in pot["mt_rows"] if "min" in m_)
    add("I6: the top-mass grid's rows at the central M_t and at M_t - 1 sigma are I3's own minima, and every grid minimum"
        " satisfies its constraints when re-evaluated", bool(same) and max(same) < tol and feas_ok,
        f"{len(same)} rows, max rel dev {max(same) if same else math.nan:.1e}")
    mu_ = [g_["mu0"] for g_ in w_["mt_grid"]]
    mono_mu = all(a_ > b_ for a_, b_ in zip(mu_, mu_[1:]))
    signs_ok = w_["mu0_m_h"][1] > w_["mu0_m_h"][0] and w_["mu0_alpha_s"][1] > w_["mu0_alpha_s"][0]
    add("I6: the vacuum's ceiling falls as M_t rises and rises with m_h and alpha_s (each override reaches the running)",
        mono_mu and signs_ok, f"mu0 {mu_[0]:.1e} -> {mu_[-1]:.1e} over the grid")
    ce = res["inverse_ceiling"]
    same_c = [abs(c_["by_def"]["lambda = 0 (MS-bar; I2-I6)"]["k"] - top_r["cross"][lab]["k"])
              for r_, top_r in zip(ce["rows"], top["rows"]) for lab, c_ in r_["cross"].items()]
    th_ = ce["theory"]
    signs_c = th_["lambda"]["d_ln_mu0"] > 0 > th_["y_t"]["d_ln_mu0"]
    order_c = all(c_["chance"][d_]["MSR(1.3 GeV) = MC"] <= c_["chance"][d_]["pole = MC"] + tol
                  for r_ in ce["rows"] for c_ in r_["cross"].values() for d_ in c_["chance"])
    add("I7: with the MS-bar reading the crossings are I6's own; a larger lambda at M_t raises the ceiling and a larger"
        " y_t lowers it; a higher pole mass (the MSR reading) never makes a crossing more likely",
        bool(same_c) and max(same_c) < tol and signs_c and order_c,
        f"{len(same_c)} crossings, max |dk| {max(same_c) if same_c else math.nan:.1e}")
    add("I7: Buttazzo et al.'s scale ratio: at their inputs this script's lambda = 0 scale is 2 x their eq. 67's Lambda_V,"
        " and Hoang's MSR shift is his footnote 12's", abs(ce["ref_dev_log10"]) < num("inverse_lambda_v_tol")
        and ce["msr_in_footnote"], f"{ce['ref_dev_log10']:+.2f} in log10")
    chn = res["inverse_channels"]
    var = max((sp_[1] - sp_[0]) / chn["at_solution"]["ratio"][c_] for c_, sp_ in chn["ratio_spread"].items())
    add("I4: the channel ratios do not depend on the GUT-scale thresholds (every heavy multiplet's two-loop solve)",
        var < num("ratio_stability_tol"), f"max relative spread {var:.1e}")
    xn = _float_inputs()
    worst_p = 0.0
    for o in NU_ORDERINGS:
        q_ = nu_params(xn, o)
        back_ = pmns_angles(pmns(q_["s12sq"], q_["s13sq"], q_["s23sq"], q_["delta"]))
        worst_p = max(worst_p, *(abs(back_[k] / q_[k] - 1) for k in ("s12sq", "s13sq", "s23sq", "delta")))
    add("PMNS matrix: angles and delta recovered exactly from the matrix built from them", worst_p < tol, f"max rel dev {worst_p:.1e}")
    return checks


def run(prec: int | None = None) -> Dict[str, Any]:
    prec = int(prec or NUMERICS["precision_digits"])
    steps = int(NUMERICS["rg_steps_per_efold"])
    _TRACE.update(stage=None, inputs={}, uses={}, keys={})
    cosmo = _stage("cosmology", lambda: run_cosmology(prec))
    flav = _stage("flavour", lambda: flavour_core(steps))
    planck = _stage("planck_units", planck_units)
    crit = _stage("criticality", lambda: sm_criticality(planck["E_P_GeV"]))
    nus = _stage("neutrinos", lambda: neutrinos(cosmo, flav, {}, planck))
    pdk = _stage("proton_decay", lambda: proton_core(flav))
    bau = _stage("baryon_asymmetry", lambda: baryon_asymmetry(cosmo, flav, nus, planck))
    gauge = _stage("inverse_gauge", lambda: inverse_gauge(pdk))
    window = _stage("inverse_window", lambda: inverse_window(crit, bau, gauge))
    pot = _stage("inverse_potential", lambda: inverse_potential(gauge, window, pdk))
    chn = _stage("inverse_channels", lambda: inverse_channels(gauge, pdk, pot))
    top = _stage("inverse_topmass", lambda: inverse_topmass(gauge, window, pot, chn, pdk))
    ceil = _stage("inverse_ceiling", lambda: inverse_ceiling(crit, window, top))
    nu = _stage("inverse_neutrinos", lambda: inverse_neutrinos(flav, gauge))
    res = {"cosmology": cosmo, "flavour": flav, "planck": planck, "criticality": crit, "neutrinos": nus,
           "proton_decay": pdk, "baryon_asymmetry": bau, "inverse_gauge": gauge, "inverse_window": window,
           "inverse_potential": pot, "inverse_channels": chn, "inverse_neutrinos": nu, "inverse_topmass": top,
           "inverse_ceiling": ceil, "changed_inputs": dict(_TRACE.get("set", {})), "precision": prec}
    res["predictions"] = predictions(res)
    _TRACE["stage"] = "self_checks"
    _TRACE["inputs"].setdefault("self_checks", set())
    res["checks"] = self_checks_inverse(res, steps)
    return res


# =============================================================================
# REPORT
# =============================================================================
def report(res: Dict[str, Any]) -> str:
    out: List[str] = []
    w = out.append
    bar = "=" * 78
    g, win, pot, chn, nu = (res["inverse_gauge"], res["inverse_window"], res["inverse_potential"], res["inverse_channels"],
                            res["inverse_neutrinos"])
    sol, pdk = g["sol"], res["proton_decay"]
    w(bar)
    w(f"STUR Physics Lab, {VERSION}: nothing tuned, nothing fitted")
    w(bar)
    w(f"Inputs: {len(INPUTS)} measured or defined constants (INPUTS). Comparisons: {len(COMPARISONS)} measured results,"
      " never used in a calculation.")
    for name, val in res["changed_inputs"].items():
        w(f"  CHANGED INPUT (--set): {name} = {val} instead of {INPUTS[name]['value']}; every stage it reaches is recalculated")
    w(_wrap("SO(10) -> SU(4) x SU(2)_L x SU(2)_R at M_GUT -> SM at M_I, with the 126's (15,2,2) near M_I, the inert "
            "doublet of a 16 as the dark matter and a PQ singlet for strong CP (PS+15: the hypothesis that fails no "
            "condition, unified/so10_ps15.py), run backwards: the data are constraints, the unknowns are solved for, and "
            "what the data leave free is mapped onto what is still to be measured.", 0))
    w("")
    w("I1. THE GAUGE COUPLINGS -> THE SCALES (three data, three unknowns)")
    w("-" * 78)
    w(f"  M_I = {sol['M_I']:.3e} GeV, M_GUT = {sol['M_GUT']:.3e} GeV, 1/alpha_GUT = {1 / sol['alpha_GUT']:.2f} (two loops; the"
      " (15,2,2) at M_I, the inert doublet in the SM stage).")
    for k_, v_ in g["per_input"].items():
        w(f"    {k_:<12s} +/- {g['sigma'][k_]:.3f}: " + ", ".join(f"{n_} {d_:+.3f}" for n_, d_ in v_.items()))
    w(_wrap("Exactly determined: no prediction here, but the inputs' errors fix how sharply every later number is known "
            "(alpha_s dominates).", 2))
    w("")
    w("I2. THE HIGGS, THE TOP AND THE BARYON ASYMMETRY -> A WINDOW FOR M_I")
    w("-" * 78)
    w(f"  At the solution's M_I the measured m_h and M_t need lambda_SM(M_I) = {win['lambda_SM_at_MI']:+.5f}: positive, so"
      " the vacuum holds (Part T15g).")
    w(f"  Ceiling: lambda_SM turns negative at mu_0 = {win['ceiling']:.2e} GeV (M_t +- 1 sigma: {win['ceiling_band'][0]:.1e}-"
      f"{win['ceiling_band'][-1]:.1e}); the vacuum needs M_I < mu_0.")
    w(f"  Floor: leptogenesis needs M_1 >= {win['M1_min']:.1e} GeV (efficiency 1; {win['M1_min_natural']:.1e} for strong"
      f" washout) and the chain allows M_1 <= {win['M1_per_M_I']:.1f} M_I, so M_I >= {win['floor']:.1e} GeV"
      f" ({win['floor_natural']:.1e}).")
    w(f"  Window: {win['floor']:.1e} <= M_I <= {win['ceiling']:.2e} GeV; the threshold-free solution sits"
      f" {math.log(win['ceiling'] / sol['M_I']):.2f} in ln M_I below the ceiling.")
    w(_wrap("The SM-only cap. Two things condition it: the light theory's inert doublet lifts lambda_1 unless its portal "
            "couplings are small (theory/ps15_doublet_ceiling.py), and the one-loop threshold at M_I, positive wherever "
            "computed, would lower the cap in the tree-level reading (theory/ps15_mi_matching.py), but the one-loop "
            "potential itself needs only lambda_SM(M_I) > L_crit, about 0 and inside T15g's +/- 1/(16 pi^2) at most "
            "quartic points (theory/ps15_vacuum_potential.py).", 2))
    w("")
    w("I3. THE WINDOW PULLED BACK THROUGH THE POTENTIAL -> THE PROTON LIFETIME")
    w("-" * 78)
    w(_wrap("Every heavy multiplet of the potential moves the proton lifetime and M_I in opposite directions: d ln tau ="
            " -kappa d ln M_I with " + ", ".join(f"{k_['multiplet'].replace(' + conj.', '')} {k_['kappa']:.2f}"
                                                for k_ in pot["kappa"]) +
            " (leading log, linear to " + f"{100 * pot['nonlinearity']:.0f} %). So the vacuum's ceiling on M_I is a floor on"
            " tau, and the leptogenesis floor a ceiling. Along one multiplet alone that is tight; two multiplets tuned light"
            " together can trade M_I against tau, so the bound depends on how far a heavy mass may fall below its natural"
            " value: the cancellation floor, stated with each row.", 2))
    w(f"  T9-T11's potential with the (15,2,2) light (the {pot['light15']['fixed']} coupling fixed), couplings |lambda| <="
      f" {pot['lambda_max']:.0f}, |eta| <= {pot['eta_max']:.0f}: {pot['tried']} points, {pot['viable']} viable, {pot['in_window']}"
      " inside the data's window.")
    w("    m2_min >=   window   points   tau_p min (yr)   M_I there   tau_p max (yr)   [scan: min, max]")
    for r_ in pot["rows"]:
        if "min" not in r_:
            w(f"    {r_['eps']:8.0e}   {r_['window']:<6s}   {r_['feasible']:6d}   none")
            continue
        w(f"    {r_['eps']:8.0e}   {r_['window']:<6s}   {r_['feasible']:6d}   {r_['min']['tau_p']:12.2e}   {r_['min']['M_I']:9.2e}"
          f"   {r_['max']['tau_p']:12.2e}   [{r_['scan_min']:.1e}, {r_['scan_max']:.1e}]")
    qw = pot["quantiles_window"]
    w(f"  Inside the window the scan's tau_p is {qw[0]:.1e}, {qw[1]:.1e}, {qw[2]:.1e} years at 1/6, 1/2, 5/6 of the points"
      f" (all viable points: {pot['quantiles_all'][1]:.1e} at the median); {100 * pot['frac_window_proton_ok']:.0f} % pass"
      f" Super-K's {pdk['limit_e_pi0']:.1e}.")
    data_rows = [r_ for r_ in pot["rows"] if r_["window"] == "data" and "min" in r_]
    hk, hk_k = _comparison("tau_p_e_pi0_HK")[0], _comparison("tau_p_K_nu_HK")[0]
    w(f"  Hyper-K (one tank, 10 years) reaches {hk:.1e} years in e+ pi0 and {hk_k:.1e} in nubar K+ (90 % CL): inside the"
      f" window {100 * pot['frac_window_hk']:.0f} % of the scan's potentials lie beyond its e+ pi0 reach.")
    mt_rows = [r_ for r_ in pot["rows"] if r_["window"] == "M_t-1s" and "min" in r_]
    if data_rows and mt_rows:
        lo_c, lo_m = min(r_["min"]["tau_p"] for r_ in data_rows), min(r_["min"]["tau_p"] for r_ in mt_rows)
        free_ = min(r_["min"]["tau_p"] for r_ in pot["rows"] if r_["window"] == "none" and "min" in r_)

        def vs(t_: float) -> str:
            return ("above Hyper-K's reach" if t_ > hk else "above Super-K's limit, within Hyper-K's reach"
                    if t_ > pdk["limit_e_pi0"] else "below Super-K's limit")
        w(_wrap(f"RESULT (I3): the measured gauge couplings, Higgs and top masses and baryon asymmetry need tau(p -> e+ pi0)"
                f" >= {lo_c:.1e} years at the central M_t ({vs(lo_c)}) and >= {lo_m:.1e} at M_t - 1 sigma ({vs(lo_m)}), down"
                f" to a heavy mass^2 of {data_rows[-1]['eps']:.0e} of the box; without the data's window the same"
                f" potentials reach {free_:.0e}. The prediction is a floor, not a value, and the top mass sets it: the"
                " couplings the data leave free span the rest.", 2))
    w("")
    w("I4. THE THREE CHANNELS (dimension six, SO(10)'s (X, Y) and (X', Y'))")
    w("-" * 78)
    at = chn["at_solution"]
    for c_, lab in (("e_pi0", "p -> e+ pi0"), ("nu_K", "p -> nubar K+"), ("nu_pi", "p -> nubar pi+")):
        extra = "" if c_ == "e_pi0" else (f"; ratio {at['ratio'][c_]:.3g} +/- {chn['ratio_sigma'][c_]:.2g} (lattice, CKM),"
                                          f" {chn['ratio_spread'][c_][0]:.4g}-{chn['ratio_spread'][c_][1]:.4g} over the heavy spectrum")
        w(f"  {lab:<15s} tau = {at['tau'][c_]:.2e} yr at the solution, {chn['median_window'][c_]:.1e} at the window's median"
          f" (limit {at['limit'][c_]:.1e})" + extra)
    w(_wrap("With symmetric Yukawas the nubar K+ rate depends on k1 = g_GUT/sqrt2 M_GUT, |V_ud| and |V_us| alone, the nubar"
            " pi+ rate on k1 = k2 and |V_ud| (Nath and Fileviez Perez 2007, eqs. 545, 549): no unknown mixing enters. The"
            " ratios to e+ pi0 are therefore fixed by measured numbers and lattice QCD: a discovery in e+ pi0 predicts"
            " the other two, and nubar K+ far below e+ pi0 is a signature that tells SO(10)'s gauge bosons from SUSY's"
            " dimension-five operators (which favour nubar K+).", 2))
    w("")
    w("I5. THE FERMION MASSES -> THE YUKAWAS (Part Y at the solution's M_I)")
    w("-" * 78)
    w("  Sum rule M_e = c1 M_d + c2 M_u (8 unknowns, 3 masses): " + ("reaches the charged-lepton masses" if nu["reaches"]
                                                                       else "misses") + f" (worst miss {100 * nu['worst_rel_miss']:.2f} %).")
    for k_, lab in (("type2", "type II"), ("type1", "type I"), ("type12", "types I + II")):
        t_ = nu[k_]
        w(f"    {lab:<13s} best chi^2 {t_['chi2_min']:8.1f} for {t_['data_points']} data, {t_['unknowns']} unknowns; fits within"
          f" 3 sigma: {t_['fits_found']}")
    t12 = nu["type12"]
    if t12.get("delta_deg_range"):
        w(f"  The fits leave the Dirac CP phase between {t12['delta_deg_range'][0]:.0f} and {t12['delta_deg_range'][1]:.0f} deg:"
          " more unknowns than data, so a range.")
    mj = nu["majorana"]
    if t12.get("M_R_over_M_I_range"):
        lo_ = t12["M_R_over_M_I_range"][0]
        w(_wrap(f"The fits need M_R,3 = {lo_:.0f}-{t12['M_R_over_M_I_range'][1]:.0f} M_I, so f_3(M_I) >= "
                f"{lo_ * mj['g_R'] / 2:.2f} (M_R = 2 f v_R). Above M_I f runs as 16 pi^2 df/dt = 17 f^3 - gauge "
                f"(theory/ps15_majorana.py): it stays perturbative to M_GUT only for f_3(M_I) <= {mj['f_max']:.3f}, "
                f"M_R,3 <= {mj['M_R_max_over_M_I']:.2f} M_I, {lo_ / mj['M_R_max_over_M_I']:.1f} times below the fits. "
                "So the neutrino fits hold only with SO(10)'s Y126 non-perturbative between M_I and M_GUT.", 2))
    w("")
    top = res["inverse_topmass"]
    w("I6. THE TOP MASS -> THE PROTON FLOOR (I3 at the vacuum ceiling of each M_t)")
    w("-" * 78)
    w(_wrap("A lower top mass keeps lambda_SM positive higher up, so it raises the vacuum's ceiling on M_I and lowers the "
            "floor on tau(e+ pi0). I3's search, repeated at the ceiling of each M_t on a grid (a lower M_t's feasible set "
            "holds every higher one's, so the floors are made monotone), gives the floor as a function of M_t; where it "
            "meets an experiment's reach is the top mass below which that experiment can see PS+15's proton decay. The "
            "floor is conditional, as the ceiling is (I2): a small doublet portal (the threshold at M_I within T15g's band).", 2))
    for r_ in top["rows"]:
        w(f"  heavy masses^2 >= {r_['eps']:.0e} of the box: d ln tau_min / d ln mu0 = -{r_['kappa']:.2f}; "
          f"{r_['slope_per_sigma']:.2f} in ln tau per sigma(M_t); monotone repairs {r_['repaired']}")
        w("      M_t (GeV)   " + "  ".join(f"{top['M_t'] + k_ * top['sigma_M_t']:7.2f}" for k_, _, _ in r_["grid"]))
        w("      mu0 (GeV)   " + "  ".join(f"{mu_:7.1e}" for _, _, mu_ in r_["grid"]))
        w("      tau_min (yr)" + "  ".join(f"{t_:7.1e}" for _, t_, _ in r_["grid"]))
        sh = r_["shifts"]
        w(f"      other inputs, 1 sigma each, in ln tau_min: alpha_s {sh['alpha_s_MZ']:+.2f}, alpha_em {sh['alpha_em_inv_MZ']:+.2f},"
          f" sin2 {sh['s2_hat_Z']:+.2f}, m_h {sh['m_h']:+.2f}, lattice {sh['W_pi0_RL']:+.2f} / {sh['W_pi0_LL']:+.2f};"
          f" together {r_['sigma_ln']:.2f}")
        for lab, c_ in r_["cross"].items():
            if math.isfinite(c_["k"]):
                b0, b1 = sorted(c_["k_band"])
                band = (f"{top['M_t'] + b0 * top['sigma_M_t']:.2f}-{top['M_t'] + b1 * top['sigma_M_t']:.2f}"
                        if math.isfinite(b0) and math.isfinite(b1) else "beyond the grid")
                w(f"      floor = {lab} ({c_['tau']:.1e} yr) at M_t = {c_['M_t']:.2f} GeV ({c_['k']:+.2f} sigma; "
                  f"the other inputs: {band})")
            else:
                w(f"      floor = {lab} ({c_['tau']:.1e} yr): not on the grid ("
                  + ("the floor is above it everywhere" if c_["k"] < 0 else "the floor is below it everywhere") + ")")
    kc = top["nu_K_cross_k"]
    where = (f"its floor reaches Hyper-K's nubar K+ reach ({top['nu_K_reach']:.1e} yr) only at M_t = {top['nu_K_cross_M_t']:.2f}"
             f" GeV ({kc:+.2f} sigma)" if math.isfinite(kc) else
             f"its floor stays above Hyper-K's nubar K+ reach ({top['nu_K_reach']:.1e} yr) over the whole grid" if kc < 0 else
             f"its floor is below Hyper-K's nubar K+ reach ({top['nu_K_reach']:.1e} yr) over the whole grid")
    w(_wrap(f"nubar K+: tau = {top['nu_K_ratio']:.1f} x tau(e+ pi0) whatever the potential (I4), so {where} (grid's lowest"
            f" M_t: >= {top['nu_K_lowest']:.1e} yr). Hyper-K reaches e+ pi0 {top['targets']['Hyper-K 90 % CL'] / top['nu_K_reach']:.1f}"
            f" times further than nubar K+ while PS+15 puts nubar K+ {top['nu_K_ratio']:.0f} times further out: e+ pi0 must come"
            " first, and a nubar K+ signal without it is not PS+15's dimension-six decay.", 2))
    w("")
    ce = res["inverse_ceiling"]
    w("I7. HOW WELL THE CEILING IS KNOWN -> HOW SHARP I6'S TEST IS")
    w("-" * 78)
    w(_wrap("I6's crossings sit a fraction of a GeV below the measured top mass; three things not yet known move them: the "
            "RGEs' own errors, which scale the vacuum condition means, and what the measured M_t is.", 2))
    w("  The RGEs (Buttazzo et al.'s theory errors at M_t): " + ", ".join(
        f"{k_} +/- {v_['shift']:.4f} moves ln mu0 by {v_['d_ln_mu0']:+.2f}" for k_, v_ in ce["theory"].items())
      + f"; together +/- {ce['sigma_ln_mu0_theory']:.2f}.")
    w(_wrap("Which scale: the vacuum condition (I2) asks lambda_SM > 0 in MS-bar up to M_I; Buttazzo et al. put the "
            f"gauge-independent barrier Lambda_V {1 / ce['definitions']['the barrier, Lambda_V']:.0f} times lower and the "
            f"Landau-gauge zero of lambda_eff {ce['definitions']['lambda_eff = 0, Lambda_I']:.1f} times higher. At their inputs"
            f" this script's lambda = 0 scale is {ce['ref_mu0']:.2e} GeV, {ce['ref_dev_log10']:+.2f} in log10 from"
            " 2 x their eq. 67.", 2))
    w(_wrap(f"What M_t is: the measured {ce['M_t']:.2f} +/- {ce['sigma_M_t_exp']:.2f} GeV is the event generators' mass;"
            f" taken as the pole mass (as I2-I6 do), Hoang adds {ce['interpretation_GeV']:.2f} GeV for the interpretation and"
            f" {ce['renormalon_GeV']:.2f} for the pole mass's ambiguity: +/- {ce['sigma_M_t_pole']:.2f} GeV together. Taken as"
            f" MSR(1.3 GeV) instead, the pole mass is {ce['msr_shift_GeV']:.2f} GeV higher.", 2))
    for r_ in ce["rows"]:
        w(f"  heavy masses^2 >= {r_['eps']:.0e} of the box:")
        for lab, c_ in r_["cross"].items():
            d_ = c_["by_def"]
            alt = ", ".join(f"{dn.split(',')[-1].strip()} " + ("" if not v_["bound"] else "> " if v_["k"] > 0 else "< ")
                            + f"{v_['M_t']:.2f}" for dn, v_ in list(d_.items())[1:])
            w(f"    {lab:<16s} M_t = {c_['M_t']:.2f} GeV (+/- {c_['sigma_theory_GeV']:.2f} RGEs, +/- {c_['sigma_inputs_GeV']:.2f}"
              f" other inputs; {alt}); {c_['gap_sigma']:+.2f} sigma from today's M_t with every error")
            ch_ = c_["chance"]
            for dn, v_ in ch_.items():
                rel = "" if not d_[dn]["bound"] else ">= " if d_[dn]["k"] > 0 else "<= "
                w(f"      chance the pole mass lies below it, {dn.split(',')[-1].strip()}: "
                  + ", ".join(f"{rel}{100 * p_:.0f} % ({sch})" for sch, p_ in v_.items()))
    w(_wrap("Below Super-K's crossing PS+15 already conflicts with Super-K (at this cancellation floor); below Hyper-K's,"
            " Hyper-K sees e+ pi0 in ten years. The chances take Gaussian errors and today's M_t; the scale's definition"
            " is not an error with a known distribution and is shown apart.", 2))
    w("")
    w("PREDICTIONS: WHAT THE DATA LEAVE TO BE MEASURED")
    w("-" * 78)
    for p_ in res["predictions"]:
        w(f"  {p_['quantity']}: {p_['value']}")
        w(_wrap(f"fixed by: {p_['fixed_by']}; still depends on: {p_['depends_on']}", 6, 100))
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    for n, ok, d in res["checks"]:
        w(_wrap(f"[{'PASS' if ok else 'FAIL'}] {n}" + (f" ({d})" if d else ""), 2, 100))
    n_ok = sum(1 for _, ok, _ in res["checks"] if ok)
    w(bar)
    w(f"  {n_ok}/{len(res['checks'])} checks pass")
    w(bar)
    return "\n".join(out)


def to_jsonable(res: Dict[str, Any]) -> Dict[str, Any]:
    def conv(o: Any) -> Any:
        if isinstance(o, (Decimal, Fr)):
            return str(o)
        if isinstance(o, dict):
            return {str(k): conv(v) for k, v in o.items() if k not in ("runner", "chain")}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        if isinstance(o, float) and not math.isfinite(o):
            return str(o)
        return o
    keep = {k: v for k, v in res.items() if k not in ("flavour", "lineage")}
    keep["checks"] = [{"name": n, "pass": ok, "detail": d} for n, ok, d in res["checks"]]
    return conv({"version": VERSION, "inputs": INPUTS, "comparisons": COMPARISONS, "numerics": NUMERICS,
                 "model": {"stages": STAGES}, **keep})


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=f"STUR Physics Lab {VERSION}")
    ap.add_argument("--precision", type=int, default=None, help="Decimal digits for the cosmology")
    ap.add_argument("--json-out", type=str, default=None, help="write every number to this JSON file")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="change one measured input (repeatable); the whole inverse solve is redone")
    args = ap.parse_args(argv)
    _TRACE["set"] = {}
    for item in args.set:
        name, _, value = item.partition("=")
        if name not in INPUTS:
            ap.error(f"--set: unknown input {name!r}")
        Decimal(value)
        _TRACE["set"][name] = value
    t0 = time.perf_counter()
    res = run(args.precision)
    print(report(res))
    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as fh:
            json.dump(to_jsonable(res), fh, indent=2)
    print(f"Elapsed: {time.perf_counter() - t0:.1f} s")
    return 0 if all(ok for _, ok, _ in res["checks"]) else 1


if __name__ == "__main__":
    sys.exit(main())
