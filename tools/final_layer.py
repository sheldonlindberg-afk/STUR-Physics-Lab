#!/usr/bin/env python3
"""
STUR Physics Lab: the final sim. Everything in one run: the one hypothesis that fails no condition, the principle
that fixes its Higgs mass, and the dark matter that principle selects.

THE HYPOTHESIS. SO(10) via Pati-Salam with the 126's (15,2,2) near the intermediate scale (PS+15):
  M_GUT:  SO(10) -> SU(4) x SU(2)_L x SU(2)_R          (the 210's D-odd singlet)
  M_I:    -> SU(3) x SU(2)_L x U(1)_Y                   (the 126's (10bar,1,3), B - L broken by two units)
  near M_I: the 126's (15,2,2) (the 10 + 126 sum rule at M_I)
  ~600 GeV: the inert scalar doublet of a 16 (R-odd: the dark matter, by freeze-out)
  a PQ singlet sigma: an invisible axion for the strong CP problem
Its every condition (unification, the proton, fermion masses, neutrinos, the baryon asymmetry, strong CP, the dark
matter's abundance, cosmology, the W mass, the scorecard and the ledger) is the unified sim's, run here unchanged.

THE PRINCIPLE. R: nature is pushed until something resists, and the measured values sit on that wall. For the Higgs
vacuum: at the scale where a hypothesis's particle content changes, lambda_low(threshold) = 0, the vacuum exactly on
the edge of stability. It adds no free number and predicts the Higgs mass.
  R1-R4: R at every hypothesis's threshold, PS+15's dark matter as a ceiling, look-elsewhere, R on the scorecard
         (the resistance sim's stages, unchanged).
  F1: PS+15's full error budget: every error the sim computes for R at M_I, each one sigma (the GUT thresholds' spread
      of M_I from the potential's spectrum, the order of the chain's solve, the unknown one-loop matching at M_I).
  F2: the dark matter under direct detection: R along the strip LZ 2024 allows, with every limit on the doublet,
      the neutral H0-A0 splitting included; the Higgs band there and the doublet the measured m_h selects.
  F3: gravity: PS+15's heavy vectors against what induced gravity needs (they fall far short).

THE SAME ALGORITHM, STREAMLINED. Every routine and every table below is copied unchanged from
sims/so10_flavour.py by tools/build_final.py, and tests/test_final.py fails if any copy differs. Only
the stages that weighed several hypotheses against each other are rewritten here for this one hypothesis
(the SO(10) stage, the Yukawa tests, the dark matter, the scorecard, the joint chi^2's caller, the ledger,
the self-checks and the report). Why every other route is excluded (the SM to the Planck scale, minimal
SUSY SU(5), 3-3-1, minimal Pati-Salam, the left-right chains with and without D-parity, the two-step
chain, the abelian flavour symmetries) is computed in production_v2_2.py and sims/so10_flavour.py, and
summarized on the website: this file does not repeat it.

One self-contained script. Python 3.8+, standard library only. Copy it, paste it into any Python runner,
notebook or AI assistant's code tool, and run it.

THE RULE: NOTHING IN THIS FILE IS TUNED OR FITTED.
  * Every measured number is in INPUTS, with its uncertainty and its source.
  * Every measured number used only to judge the results is in COMPARISONS. Those never enter a
    calculation.
  * Every numerical-method setting (step counts, grid sizes, precision) is in NUMERICS.
  * Published coefficients are in LITERATURE, each with a self-check.
  * Where the inputs cannot fix a quantity, the script does not choose a value: it is an unknown,
    counted as a trade in the scorecard and the ledger.
  tests/test_final.py enforces the rule as tests/test_sims.py does for the sims.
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

VERSION = "final v1 (PS+15, the resistance principle and its dark matter, scored; routines from sims/so10_flavour.py)"

# @@SHARED@@

# =============================================================================
# U. THE ONE HYPOTHESIS: STAGES REWRITTEN FOR PS+15 ALONE
# =============================================================================
CHAIN = "PS+15"
HYPOTHESIS = "SO(10) via PS+15"

STAGES: Dict[str, Dict[str, Any]] = {
    "cosmology": {"part": "A", "level": "conditional",
                  "assumes": "flat LambdaCDM: Omega_Lambda = 1 - Omega_m - Omega_r"},
    "flavour": {"part": "B", "level": "numerical",
                "assumes": "QCD running of the quark masses (four loops) and the SM's matrix running above m_t"},
    "planck_units": {"part": "H1", "level": "exact", "assumes": "none; nothing derives G"},
    "criticality": {"part": "L", "level": "conditional",
                    "assumes": "the SM's three-loop running and matching below M_I (used for lambda(M_I), the "
                               "instability scale and the Higgs-mass anchor; the Planck-scale condition itself is "
                               "the SM-to-M_P hypothesis's and is not used)"},
    "strong_cp": {"part": "O", "level": "conditional",
                  "assumes": "leading-order chiral perturbation theory for d_n and m_a; theta-bar the only source of d_n"},
    "neutrinos": {"part": "P", "level": "numerical",
                  "assumes": "three light neutrinos; lightest mass and Majorana phases scanned"},
    "proton_decay": {"part": "Q", "level": "conditional",
                     "assumes": "Super-K's limits; the long-distance factor from the script's QCD running"},
    "anomalies": {"part": "R", "level": "exact", "assumes": "one family of SO(10)'s 16"},
    "baryon_asymmetry": {"part": "S", "level": "conditional",
                         "assumes": "leptogenesis: hierarchical right-handed neutrinos, thermal, efficiency kappa <= 1"},
    "so10": {"part": "T", "level": "conditional",
             "assumes": "SO(10) -> Pati-Salam -> SM with the (15,2,2) at M_I and the inert doublet at its freeze-out "
                        "mass; two-loop running with MS-bar vector constants; thresholds |delta| <= threshold_band"},
    "so10_yukawa": {"part": "Y", "level": "numerical",
                    "assumes": "the 10 + 126 sum rule at M_I (SM matrix running below); type I + II neutrino fits from "
                               "seeded starts (an exclusion means no point was found)"},
    "so10_ps15_scan": {"part": "T15b", "level": "conditional",
                       "assumes": "the (15,2,2) entering at M_15 >= M_I (two-loop running with a step); the doublet mixing "
                                  "from the PQ-allowed quartics with T15c's Clebsch, |lambda| <= potential_lambda_max"},
    "dark_matter": {"part": "V2, AA3", "level": "conditional",
                    "assumes": "the PQ charges the Yukawas allow; misalignment; the plateau inflation's H_I for "
                               "isocurvature; freeze-out of the inert doublet (tree-level s-wave)"},
    "w_mass": {"part": "W", "level": "conditional",
               "assumes": "the SM's two-loop M_W and sin^2 theta_eff (published parametrizations); heavy states decouple"},
    "scorecard": {"part": "U", "level": "conditional",
                  "assumes": "each condition judged by the stage that computes it; a condition an unknown absorbs is a "
                             "trade, one the theory does not impose is open; the neutrino row asks Y126 to stay "
                             "perturbative up to M_GUT (theory/ps15_majorana.py), which sims/so10_flavour.py's Part U, "
                             "not rerun, does not yet"},
    "global_chi2": {"part": "M2", "level": "conditional",
                    "assumes": "the scorecard's labels as terms of one chi^2; proton limit with T7's band as +-1 sigma in "
                               "ln tau; M_W and sin^2 theta_eff at the measured m_h, no oblique corrections"},
    "closed_cosmology": {"part": "X", "level": "conditional",
                         "assumes": "Omega_m from Omega_b, the chain's dark matter and the minimal neutrino masses"},
    "ledger": {"part": "Z", "level": "conditional", "assumes": "every free number given the status its stage computed"},
    "gauge_unification": {"part": "I", "level": "conditional", "assumes": "the MSSM above M_S (for its threshold only)"},
    "resistance_thresholds": {"part": "R1", "level": "conditional",
                              "assumes": "each hypothesis's own field content: SM to M_P, the MSSM above M_S, the SO(10) "
                                         "chains of Part T5 (PS+15 with the inert doublet in its SM stage)"},
    "resistance_higgs": {"part": "R1", "level": "conditional",
                         "assumes": "R: lambda_low(threshold) = 0; Part L's central order, its last orders as theory errors"},
    "resistance_doublet": {"part": "R2", "level": "conditional",
                           "assumes": "the inert doublet at its freeze-out mass; one-loop running of its quartics to M_I; "
                                      "its couplings in Part T9's box; lambda_5 = 0"},
    "resistance_scan": {"part": "R3", "level": "conditional",
                        "assumes": "a threshold uniform in ln mu over [M_t, M_P] (the look-elsewhere prior)"},
    "final_budget": {"part": "F1", "level": "conditional",
                     "assumes": "R at PS+15's M_I; the threshold's position spread by the potential's GUT spectrum (T15h); "
                                "an unknown one-loop matching |delta lambda| <= 1/16 pi^2 at M_I (T15g); each error one sigma"},
    "final_direct_detection": {"part": "F2", "level": "conditional",
                               "assumes": "R2's doublet; T15i's charged-partner conditions and LZ 2024; lambda_5 = 0"},
    "final_gravity": {"part": "F3", "level": "conditional",
                      "assumes": "induced gravity's one-loop stiffness, generous logs (results/theory/induced_gravity.txt)"},
    "self_checks": {"part": "-", "level": "validation", "assumes": "tests the calculation, not the physics"},
}
CROSS_EDGES: Dict[Tuple[str, str], str] = {}


def flavour_core(steps: int) -> Dict[str, Any]:
    """Part B's running alone: the quark masses run to m_t(m_t) (the textures of Parts B-C are not this hypothesis's)."""
    central = FlavourRunner(_float_inputs(), steps)
    return {"runner": central, "ratios": central.ratios_at([central.mt_msbar])}


def strong_cp_core() -> Dict[str, Any]:
    """Part O's bound on theta-bar and the axion's m_a f_a (the same code as so10_flavour's strong_cp, O1 and O2b)."""
    x0 = _float_inputs()
    had = ("m_u", "m_d", "m_s", "delta_mN_QCD_MeV", "f_pi_MeV", "g_A", "m_n", "m_pi_MeV")
    co = theta_coefficient(x0)
    co["d_n_per_theta_sigma"] = _propagate(lambda x: theta_coefficient(x)["d_n_per_theta"], had)
    lim = inp("d_n_limit")
    co["d_n_limit"] = lim
    co["theta_max"] = lim / co["d_n_per_theta"]
    maf = axion_mass_times_fa(x0)
    maf_sig = _propagate(axion_mass_times_fa, ("m_u", "m_d", "f_pi_MeV", "m_pi0_MeV"))
    return {"bound": co, "axion": {"ma_fa_MeV2": maf, "ma_fa_sigma": maf_sig}}


def proton_core(flav: Dict[str, Any]) -> Dict[str, Any]:
    """Part Q's ingredients this hypothesis uses: the long-distance factor and Super-K's limits."""
    return {"A_L": proton_long_distance(flav["runner"], _float_inputs()),
            "A_L_one_loop": proton_long_distance(flav["runner"], _float_inputs(), 1),
            "limit_e_pi0": _comparison("tau_p_e_pi0")[0], "limit_K_nu": _comparison("tau_p_K_nu")[0],
            "limit_pi_nu": _comparison("tau_p_pi_nu")[0]}


def so10_ps15(flav: Dict[str, Any], scp: Dict[str, Any], bau: Dict[str, Any], pdk: Dict[str, Any],
              crit: Dict[str, Any]) -> Dict[str, Any]:
    """Part T for the one chain: T1 (B - L, sin^2 theta_W), T5 (one and two loops), T6 (vacuum), T7 (thresholds)."""
    x0 = _float_inputs()
    out: Dict[str, Any] = {"bl_anomalies_with_nu_c": bl_anomalies(True), "bl_anomalies_without_nu_c": bl_anomalies(False),
                           "weinberg": weinberg_angle_at_unification()}
    a_l = pdk["A_L"]
    lg = bau["leptogenesis"]["rows"]
    m1_min, top = min(r_["M1_min"] for r_ in lg), min(r_["window_top"] for r_ in lg)
    ch = so10_chains()[CHAIN]
    rec = {"b1": ch["b1"], "b2": ch["b2"], "D_parity": ch["D"], "groups": ch["groups"]}
    for loops in (1, 2):
        rec[f"loop{loops}"] = solve_chain(ch, x0, loops)
    rec["loop2_tree_matching"] = solve_chain(ch, x0, 2, vector_constants=False)
    rec["vector_constants"] = vector_threshold_constants(ch)
    two = rec["loop2"]
    two["tau_p_years"] = proton_lifetime(x0, two["M_GUT"], two["alpha_GUT"], None, a_l, ch, two)
    two["tau_p_allowed"] = two["tau_p_years"] > pdk["limit_e_pi0"]
    two["m_h_lambda_MI_zero"] = predict_higgs_mass_nnlo(None, two["M_I"], 3, crit["central"]["m_h"],
                                                         anchor=crit["smdr"])["m_h"]
    two["in_leptogenesis_window"] = m1_min < two["M_I"] < top
    out["chains"] = {CHAIN: rec}
    out["vacuum"] = chain_vacuum(crit, out["chains"])
    out["thresholds"] = {CHAIN: chain_thresholds(ch, x0, two, a_l, pdk["limit_e_pi0"], out["vacuum"]["mu0"],
                                                 bau["leptogenesis"]["M1_min_natural"][0])}
    return out


def so10_yukawa_ps15(flav: Dict[str, Any], s10: Dict[str, Any]) -> Dict[str, Any]:
    """Part Y at the chain's M_I: the sum rule (Y2) and the neutrino fits (Y3, Y4), then SO(10)'s v_R."""
    t15 = s10["chains"][CHAIN]["loop2"]
    y15 = yukawas_at_scale(flav, t15["M_I"])
    out = so10_sum_rule(flav, t15["M_I"], t15["M_I"], y15["masses"], y15["V"], math.sqrt(4 * math.pi / t15["inv_alpha_MI"][2]))
    out["v_R"] = own_chain_v_r(out, flav)
    out["masses_M_I"] = y15["masses"]
    return {CHAIN: out}


def dark_matter_ps15(scp: Dict[str, Any], s10: Dict[str, Any], planck: Dict[str, float], bau: Dict[str, Any],
                     t15b: Dict[str, Any]) -> Dict[str, Any]:
    """Part V2 (the axion from its PQ charges) and Part AA3's candidate, the inert doublet, at the working point."""
    maf = scp["axion"]["ma_fa_MeV2"]
    m_p = planck["E_P_GeV"]
    g_s0 = float(bau["leptogenesis"]["g_s_today"])
    om_c, om_c_s, _ = _comparison("Omega_c_h2")
    wp = t15b.get("working_point") or {}
    m_i = wp.get("M_I", s10["chains"][CHAIN]["loop2"]["M_I"])
    k_ = math.sqrt(2 / 3)
    pl = [slow_roll(lambda c: (1 - math.exp(-k_ * c)) ** 2, lambda c: 2 * k_ * math.exp(-k_ * c) * (1 - math.exp(-k_ * c)),
                    lambda c: 2 * k_ ** 2 * math.exp(-k_ * c) * (2 * math.exp(-k_ * c) - 1), n_, num("check_rel_tol"), 100.0)["r"]
          for n_ in (num("inflation_efolds_lo"), num("inflation_efolds_hi"))]
    pq = pq_axion(maf, m_p, g_s0, m_i, pl)
    rm = dm_relic_mass(PS15_DM, om_c)
    m_eta = so10_chains()[CHAIN]["sm_step"][0]
    ax_f = pq["axion_dm_allowed_fraction"]
    return {"Omega_c_h2": om_c, "Omega_c_h2_sigma": om_c_s, "pq": pq, "relic": rm,
            "PS15_candidate": {"name": PS15_DM, "M_GeV": m_eta},
            "chains": {CHAIN: {"f_a": None, "axion_allowed_fraction": ax_f, "candidate": PS15_DM,
                               "Omega_h2_dm": ax_f * om_c + om_c}}}


MAJORANA_K, MAJORANA_C4, MAJORANA_C2 = 17.0, 45 / 4, 9 / 2      # theory/ps15_majorana.py: Pati-Salam's f RGE


def majorana_ceiling(sol: Dict[str, Any], n: int = 4000) -> Dict[str, Any]:
    """The largest f_3(M_I) that stays <= sqrt(4 pi) up to M_GUT: 16 pi^2 df/dt = 17 f^3 - (45/4 g4^2 + 9/2 g_R^2) f
    (theory/ps15_majorana.py derives it), the chain's couplings at M_I run up at one loop with its b's; then
    M_R,3 <= 2 f_max v_R = 2 f_max M_I / g_R. The same routine as the inverse sim's I5."""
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


def scorecard_ps15(crit: Dict[str, Any], pdk: Dict[str, Any], bau: Dict[str, Any], s10: Dict[str, Any],
                   dm: Dict[str, Any], s10y: Dict[str, Any], t15b: Dict[str, Any]) -> Dict[str, Any]:
    """Part U's row for this hypothesis, each entry built as so10_flavour's scorecard builds it for PS+15."""
    mh, mh_s, _ = _comparison("m_h")

    def entry(status: str, detail: str, sigma: float | None = None) -> Dict[str, Any]:
        return {"status": status, "detail": detail, "sigma": sigma}
    wp = t15b.get("working_point")
    two = dict(s10["chains"][CHAIN]["loop2"])
    working = {}
    if wp:
        two.update({"M_I": wp["M_I"], "M_GUT": wp["M_GUT"], "alpha_GUT": wp["alpha_GUT"], "inv_alpha_MI": wp["inv_alpha_MI"],
                    "tau_p_years": wp["tau_p_years"], "tau_p_allowed": wp["proton_ok"],
                    "m_h_lambda_MI_zero": predict_higgs_mass_nnlo(None, wp["M_I"], 3, crit["central"]["m_h"],
                                                                  anchor=crit["smdr"])["m_h"]})
        working[CHAIN] = {k_: two[k_] for k_ in ("M_I", "M_GUT", "alpha_GUT", "inv_alpha_MI", "tau_p_years")}
        working[CHAIN]["r"] = wp["r"]
    m_i = two["M_I"]
    sig_h = math.hypot(crit["sigma_total"], mh_s)
    pull_h = (two["m_h_lambda_MI_zero"] - mh) / sig_h
    sr = s10y[CHAIN]
    # neutrinos (so10_flavour's own_fit_neutrino_entry, PS+15 branch)
    t2, t1, t12 = sr["type2"], sr["type1"], sr["type12"]
    lead = f"type II from the sum rule at M_I misses by {t2['n_sigma_worst']:.0f} sigma (Part T15)"
    fit_ = [t_ for t_ in (t1, t12) if t_["fits_found"]]
    vr_ = sr["v_R"]
    lift_max = s10["thresholds"][CHAIN]["M_I"][1] / s10["chains"][CHAIN]["loop2"]["M_I"]
    win = t15b.get("window")
    # the Majorana coupling's running above M_I: perturbative to M_GUT, not at M_I only (theory/ps15_majorana.py)
    mj = majorana_ceiling(two)
    run_floor = vr_["floor"] * PERTURBATIVE_LIMIT / mj["f_max"]
    run_ratio = run_floor / vr_["v_R_chain"]
    f_need = PERTURBATIVE_LIMIT * vr_["floor_ratio"]
    run_rows = [r_ for r_ in t15b.get("rows", []) if r_["v_R"] >= run_floor and r_["neutrino_ok"]]
    if t2["reaches"]:
        n_row = entry("trade", "type II from the 10 + 126 sum rule at M_I reaches the PMNS data (Part T15)")
    elif not fit_:
        n_row = entry("open", lead + f"; types I and I + II not reached (best chi^2 {t1['chi2_min']:.0f}, {t12['chi2_min']:.0f})")
    elif run_ratio > lift_max:
        n_row = entry("fail", lead + f"; the fits need f_3(M_I) >= {f_need:.2f} (M_R = 2 f v_R), and f stays perturbative"
                                     f" to M_GUT only below {mj['f_max']:.2f} (theory/ps15_majorana.py): v_R >="
                                     f" {run_floor:.0e} GeV, {run_ratio:.0f} times the chain's, beyond its thresholds"
                                     f" (x{lift_max:.0f})")
    elif run_ratio > 1 and not run_rows:
        n_row = entry("open", lead + f"; {sum(t_['fits_found'] for t_ in fit_)} type I (+ II) fits reach the data, but they"
                                     f" need f_3(M_I) >= {f_need:.2f} (M_R = 2 f v_R) and f stays perturbative to M_GUT only"
                                     f" below {mj['f_max']:.2f} (16 pi^2 df/dt = 17 f^3 - gauge, theory/ps15_majorana.py):"
                                     f" Y126 non-perturbative between M_I and M_GUT, or v_R >= {run_floor:.0e} GeV,"
                                     f" {run_ratio:.1f} times the chain's, which only thresholds (up to x{lift_max:.0f})"
                                     " could supply; no (15,2,2) mass of Part T15b's scan reaches it with |lambda| <= 1")
    elif vr_["floor_ratio"] > lift_max:
        n_row = entry("fail", lead + f"; a perturbative Y126,3 needs v_R >= {vr_['floor']:.0e} GeV, {vr_['floor_ratio']:.0f}"
                                     f" times the chain's, beyond its thresholds (x{lift_max:.0f})")
    elif vr_["floor_ratio"] > 1 and win:
        w0, w1 = win[0], win[-1]
        span = f"{w0['r']:.0f}" if w0 is w1 else f"{w0['r']:.0f}-{w1['r']:.0f}"
        n_row = entry("trade", lead + f"; with the (15,2,2) at M_15 = {span} M_I (an unknown, Part T15b) the chain's v_R"
                                      f" clears the fits' floor; at the working point (M_15 = {wp['r']:.0f} M_I, v_R ="
                                      f" {wp['v_R']:.1e} GeV) the doublet mixing needs lambda = {wp['neutrino']['lambda']:.2f}"
                                      f" (box {t15b['lambda_max']:.0f})")
    elif vr_["floor_ratio"] > 1:
        n_row = entry("open", lead + f"; the fits need v_R >= {vr_['floor']:.0e} GeV, {vr_['floor_ratio']:.1f} times the"
                                     f" chain's: only thresholds (up to x{lift_max:.0f}) could supply it")
    else:
        f_txt = ("any 126 share" if vr_["f_max_range"][1] >= 1 else
                 f"a light-Higgs 126 share f <= {vr_['f_max_range'][1]:.1e} (the best fit)")
        n_ = sum(t_["fits_found"] for t_ in fit_)
        n_row = entry("trade", lead + f"; {n_} type I (+ II) fits ({t12['unknowns']} unknowns, {t12['data_points']} data)"
                                      f" reach the data, and with M_R = Y126 v_R they fit the chain's own v_R ="
                                      f" {vr_['v_R_chain']:.0e} GeV for {f_txt}; the potential that would fix f is not computed")
    # leptogenesis (the B - L ceiling M_1 <= 2 sqrt(4 pi) M_I/g_R)
    lg_ = bau["leptogenesis"]
    m1_full, m1_nat = min(r_["M1_min"] for r_ in lg_["rows"]), lg_["M1_min_natural"][0]
    m_c = m_r_ceiling(two)
    cap = f"M_1 <= 2 sqrt(4 pi) M_I/g_R = {m_c:.0e} GeV"
    a_row = (entry("fail", cap + f" is below even the full-efficiency bound {m1_full:.0e} GeV") if m_c < m1_full else
             entry("open", cap + f" needs weak washout: the natural range needs M_1 >= {m1_nat:.0e} GeV") if m_c < m1_nat else
             entry("trade", cap + f" covers the natural range (M_1 >= {m1_nat:.0e} GeV); M_1 itself is unknown"))
    pq_ = dm["pq"]
    sg_ = pq_["singlet"]["sigma 10 10"]
    td = t15b.get("t15d") or {}
    pqq_ = td.get("pq_quality")
    t_row = entry("trade", f"an axion from a PQ singlet (sigma 10 10: f_a = {sg_['f_a_over_v_sigma']:.2f} v_sigma >= 1e8 GeV,"
                           " a new unknown)" + (f"; PQ quality needs PQ breaking absent below dimension {pqq_['rows'][0]['n_min']}"
                                               " (Part T15d)" if pqq_ else "")
                  + f"; the minimal PQ content's axion has f_a <= {pq_['minimal']['f_a_max']:.0f} GeV (visible, excluded: Part V2)")
    ax_txt = (f"the axion cannot be it: after inflation N_DW = {min(v_['N_DW_eff'] for v_ in pq_['singlet'].values())} leaves"
              f" stable domain walls, before it isocurvature with the plateau (H_I = {pq_['H_I'][0]:.0e} GeV) allows at"
              f" most {pq_['axion_dm_allowed_fraction']:.0e} of Omega_c (Part V2)")
    sp_ = td.get("splitting")
    qi_ = t15b.get("t15i") or {}
    d_row = entry("trade", f"the inert doublet of a scalar 16 (R-odd), gauge interactions only, freezes out to all of Omega_c"
                           f" at M = {dm['PS15_candidate']['M_GeV']:.0f} GeV (Part AA3): a predicted mass for an assumed field"
                           + (f"; with its quartics (Part T15i) {qi_['M_dd'][0]:.0f}-{qi_['M_dd'][1]:.0f} GeV, LZ needing"
                              f" |lambda_L| < {qi_['lambda_L_cap'][0][1]:.3f}" if qi_.get("M_dd") else "")
                           + (f"; its neutral splitting needs k126 k10^2 >= {sp_['k_product_min']:.0e} for direct detection"
                              " (Part T15d)" if sp_ else "") + "; " + ax_txt)
    stab = wp["stabilizable"] if wp else s10["vacuum"]["rows"][CHAIN]["stabilizable"]
    v_row = (entry("trade", f"M_I = {m_i:.1e} GeV below mu_0 = {s10['vacuum']['mu0']:.1e} GeV: a scalar threshold of unknown"
                            " size can stabilize the vacuum (Part T6)") if stab else
             entry("open", f"metastable between mu_0 and M_I = {m_i:.1e} GeV"))
    row = {
        "U": entry("trade" if two["consistent"] else "fail",
                   f"M_I = {m_i:.1e}, M_GUT = {two['M_GUT']:.1e} GeV solve the three couplings (three unknowns, no prediction)"),
        "B": entry("trade", "the 10 + 126 sum rule imposes no b-tau equality: c1, c2 absorb it ((m_b - m_tau)/m_b"
                            f" = {t2['b_tau_mismatch']:+.2f} at M_I, Part T15)"),
        "H": entry("open", f"lambda(M_I) = 0 would give m_h = {two['m_h_lambda_MI_zero']:.2f} GeV ({pull_h:+.1f} sigma), but the"
                           " theory does not impose it: the heavy scalar shifts lambda at M_I by an unknown amount (Part T6)",
                   abs(pull_h)),
        "N": n_row,
        "P": entry("pass" if two["tau_p_allowed"] else "fail",
                   f"p -> e+ pi0 in {two['tau_p_years']:.0e} years against {pdk['limit_e_pi0']:.1e}"),
        "A": a_row, "T": t_row, "V": v_row, "D": d_row,
        "F": entry("trade" if sr["reaches"] else "fail",
                   "M_e = c1 M_d + c2 M_u at M_I (the (15,2,2) lets the doublets mix, Part T15) reaches the lepton masses"
                   + ("" if sr["reaches"] else f" only within {100 * sr['worst_rel_miss']:.0f} %") + " (8 unknowns, 3 masses)")}
    if t15b.get("t15g"):
        row["H"], row["V"] = vacuum_condition_entries(t15b["t15g"], entry)
    if t15b.get("t15h") and t15b["t15h"].get("viable"):
        row["P"] = proton_potential_entry(t15b["t15h"], entry)
    conditions = {"U": "gauge unification", "B": "b-tau unification", "H": "Higgs mass", "N": "neutrino masses",
                  "P": "proton decay", "A": "baryon asymmetry", "T": "strong CP", "V": "vacuum stability",
                  "D": "dark matter", "F": "fermion masses"}
    verdict = {s_: [c for c, e in row.items() if e["status"] == s_] for s_ in ("fail", "trade", "pass", "open")}
    return {"majorana": dict(mj, run_floor=run_floor, run_ratio=run_ratio, f_need=f_need),
            "rows": {HYPOTHESIS: row}, "conditions": conditions, "verdict": verdict,
            "survivors": [HYPOTHESIS] if not verdict["fail"] else [], "closest_chains": [CHAIN],
            "working_points": working, "chain_higgs": {CHAIN: {"m_h": two["m_h_lambda_MI_zero"], "sigma": sig_h,
                                                               "pull": pull_h, "M_I": m_i}}}


def ledger_ps15(score: Dict[str, Any], s10y: Dict[str, Any], scp: Dict[str, Any], bau: Dict[str, Any],
                anom: Dict[str, Any], t15b: Dict[str, Any]) -> Dict[str, Any]:
    """Part Z for this hypothesis: every free number of the SM plus cosmology with the status its stage computed."""
    row = score["rows"][HYPOTHESIS]
    two = score["working_points"].get(CHAIN) or {}
    st_ = {"trade": "traded", "pass": "related"}
    fam = anom["so10_families"]["allowed"]
    hg = ((t15b.get("t15d") or {}).get("higgs") or {})
    rows = [
        ("hypercharges and electric charge", "5 per family", "calculated",
         "anomaly cancellation plus Yukawas fix them uniquely; charge is quantized (Part R, exact)"),
        ("number of families", "1 integer", "calculated" if len(fam) == 1 else ("bounded" if fam else "open"),
         "SO(10): anomaly-free for any number; " + (f"{fam[0]} to {fam[-1]} families keep the SO(10) coupling asymptotically"
                                                    " free with the chain's scalars and allow CKM CP violation (Part R)"
                                                    if fam else "no number allowed (Part R)")),
        ("gauge couplings", "3", "traded",
         f"the three fix M_I = {two.get('M_I', math.nan):.1e}, M_GUT = {two.get('M_GUT', math.nan):.1e} GeV and alpha_GUT (Part T)"),
        ("weak mixing angle at unification", "1", "calculated", "sin^2 theta_W = 3/8 from the 16 (Part T1, exact)"),
        ("Higgs mass", "1", "bounded", row["H"]["detail"]) if row["H"].get("joint") else
        ("Higgs mass", "1", "open",
         (f"the measured mass needs lambda_SM(M_I) = {hg['lambda_SM_at_MI']:+.4f}; the tree threshold lambda_H -"
          " lambda_HS^2/lambda_S has three unfixed quartics (Part T15d)") if hg else "no condition fixes lambda at M_I (Part T6)"),
        ("Higgs vacuum value", "1", "input", "from G_F"),
        ("quark masses", "6", "input", "run to every scale (Part B)"),
        ("quark mixing (CKM)", "4", "input",
         "no texture of SO(10)'s symmetric couplings predicts it; abelian flavour symmetries with up to three Higgs fields"
         " are excluded (sims/so10_flavour.py, Parts D-F)"),
        ("charged-lepton masses", "3", "traded" if s10y[CHAIN]["reaches"] else "open",
         "the 10 + 126 sum rule at M_I reaches them with 8 unknowns (Part T15)"),
        ("neutrino masses and mixing", "7-9", st_.get(row["N"]["status"], "open"), row["N"]["detail"]),
        ("strong CP angle", "1", st_.get(row["T"]["status"], "bounded"),
         f"|theta-bar| < {scp['bound']['theta_max']:.1e} (Part O); " + row["T"]["detail"]),
        ("dark-matter density", "1", st_.get(row["D"]["status"], "open"), row["D"]["detail"]),
        ("baryon asymmetry", "1", st_.get(row["A"]["status"], "open"),
         f"leptogenesis needs M_1 >= {bau['leptogenesis']['rows'][0]['M1_min']:.0e} GeV (Part S); " + row["A"]["detail"]),
        ("cosmological constant", "1", "open", "Omega_Lambda follows from flatness; rho_Lambda is not calculated"),
        ("Newton's constant", "1", "input", "M_P is calculated from it (Part H1)"),
    ]
    counts: Dict[str, int] = {}
    for r_ in rows:
        counts[r_[2]] = counts.get(r_[2], 0) + 1
    return {"chain": CHAIN, "rows": [{"quantity": a_, "count": b_, "status": c_, "how": d_} for a_, b_, c_, d_ in rows],
            "counts": counts}


def self_checks_ps15(res: Dict[str, Any], steps: int) -> List[Tuple[str, bool, str]]:
    """The checks of so10_flavour that validate a routine this hypothesis uses (the same code, the same tolerances)."""
    tol = num("check_rel_tol")
    checks: List[Tuple[str, bool, str]] = []

    def add(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))
    flav, cosmo, crit, s10 = res["flavour"], res["cosmology"], res["criticality"], res["so10"]
    mj = res["scorecard"]["majorana"]
    add("The Majorana coupling's ceiling is converged (RK4 steps doubled, relative to check_rel_tol)",
        abs(mj["f_max"] - mj["f_max_2n"]) <= tol * mj["f_max"],
        f"f_max {mj['f_max']:.6f}, {abs(mj['f_max'] - mj['f_max_2n']):.1e}")
    b0, b1 = qcd_beta(5)
    add("QCD beta coefficients from Casimirs: b0(nf=5) = 23/3, b1(nf=5) = 116/3", b0 == Fr(23, 3) and b1 == Fr(116, 3),
        f"b0 = {b0}, b1 = {b1}")
    g0, g1 = qcd_gamma_m(5)
    add("Quark-mass anomalous dimension: g0 = 4, g1(nf=5) = 202/3 - 100/9", g0 == 4 and g1 == Fr(202, 3) - Fr(100, 9),
        f"g0 = {g0}, g1 = {g1}")
    bsm = sm_gauge_b()
    add("SM gauge b_i from field content = (41/10, -19/6, -7)", bsm == (Fr(41, 10), Fr(-19, 6), Fr(-7)),
        f"b = {tuple(str(b) for b in bsm)}")
    cy = top_yukawa_gauge_coeffs()
    add("Top-Yukawa gauge coefficients from Casimirs = (17/20, 9/4, 8)", cy == (Fr(17, 20), Fr(9, 4), Fr(8)),
        f"c = {tuple(str(c) for c in cy)}")
    mt = flav["runner"].mt_msbar
    fine = FlavourRunner(_float_inputs(), 2 * steps).ratios_at([mt])
    worst_rg = max(abs(fine[mt][k] / flav["ratios"][mt][k] - 1) for k in ("r_uc", "r_ct", "r_ds", "r_sb"))
    add("RG running converged (step count doubled)", worst_rg < num("check_rg_tol"), f"max rel change {worst_rg:.1e}")
    add("Romberg quadrature of the age converged",
        cosmo["romberg_error"] <= Decimal(NUMERICS["romberg_rel_tol"]) * cosmo["age_integral"],
        f"{cosmo['romberg_levels']} levels, error {float(cosmo['romberg_error']):.1e}")
    rel = abs(cosmo["age_float_check_Gyr"] / float(cosmo["age_Gyr"]) - 1)
    add("Age agrees with an independent float quadrature in ln a", rel < num("check_age_tol"), f"rel diff {rel:.1e}")
    add("Flatness holds exactly", cosmo["Omega_r"] + cosmo["Omega_m"] + cosmo["Omega_Lambda"] == 1)
    bl = so10_yukawa_bilinears()
    fm = bl["forms"]
    add("SO(10) spinors: Clifford algebra, 32 = 16 + 16bar, and the 16 x 16 bilinears: 10 symmetric (k = 1), 120"
        " antisymmetric (k = 3), 126 symmetric (k = 5): the Yukawa matrices of the 10 and 126 are symmetric (exact, mod p)",
        bl["clifford"] and bl["chirality_diagonal"] and bl["dim_16"] == 16 and fm["10"]["symmetric"]
        and fm["10"]["independent"] == 10 and fm["120"]["antisymmetric"] and fm["126 + 126bar"]["symmetric"]
        and fm["126 + 126bar"]["independent"] == 126 and bl["symmetric_total"] == bl["symmetric_space"],
        f"10: {fm['10']['independent']}, 126: {fm['126 + 126bar']['independent']}, symmetric span {bl['symmetric_total']}")
    fb = so10_family_bound(SO10_CHAIN_SCALARS)
    add("SO(10) group theory from weights: T(16) = 2, T(45) = 8 = C2(adjoint), T(10) = 1, the 16's cubic anomaly vanishes",
        fb["T16"] == 2 and fb["T45"] == 8 and so10_decomposition_index(10)[0] == 1 and fb["cubic_anomaly_16"] == 0,
        f"T16 = {fb['T16']}, T45 = {fb['T45']}")
    k16 = 16 * math.pi ** 2
    hr = sm_higgs_rhs()
    gn = float(GUT_NORM)
    got_l = [hr([0, 0, 0, 1, 0, 0, 0], 6)[6] * k16, hr([0, 0, 0, 0, 0, 0, 1], 6)[6] * k16,
             hr([0, 1, 0, 0, 0, 0, 0], 6)[6] * k16, hr([1 / math.sqrt(gn), 0, 0, 0, 0, 0, 0], 6)[6] * k16]
    add("SM beta_lambda coefficients: -12 y_t^4, 12 lambda^2, (9/4) g^4, (3/4) g'^4",
        all(abs(a - b) < tol for a, b in zip(got_l, [-12, 12, 9 / 4, 3 / 4])), ", ".join(f"{a:.4f}" for a in got_l))
    lam_terms = {tuple(p): a for a, *p in LAMBDA_2L}
    conv = [2 * lam_terms[(3, 0, 0, 0, 0)], 2 * lam_terms[(1, 0, 0, 0, 2)] / GUT_NORM ** 2,
            2 * lam_terms[(0, 0, 0, 0, 3)] / GUT_NORM ** 3, 2 * lam_terms[(2, 0, 0, 0, 1)] / GUT_NORM,
            2 * lam_terms[(0, 1, 0, 1, 1)] / GUT_NORM]
    add("Two-loop beta_lambda coefficients agree with the hypercharge-normalized literature form",
        conv == [Fr(-312), Fr(629, 24), Fr(-379, 48), Fr(36), Fr(21, 2)], " ".join(str(v_) for v_ in conv))
    bz = crit["buttazzo"]
    tol_l = num("check_lit_tol")
    add("Three-loop RGEs: Buttazzo et al.'s couplings at M_t reproduce their Planck-scale values (two loops must miss)",
        bz["dev_3L"] < tol_l < bz["dev_2L"], f"max dev {bz['dev_3L']:.1e} at 3 loops, {bz['dev_2L']:.1e} at 2")
    qc = crit["qcd_checks"]
    add("Four-loop QCD beta function: RunDec's alpha_s(M_b) (7 digits) and alpha_s(1 GeV) at 3, 4 loops",
        qc["dev_alpha_Mb"] < tol_l / 10 and qc["dev_alpha_1GeV"] < tol_l / 2,
        f"alpha_s(M_b) = {qc['alpha_Mb_4L']:.7f}, alpha_s(1 GeV) = {qc['alpha_1GeV_4L']:.4f}")
    add("Four-loop mass anomalous dimension = Chetyrkin's numerical form; B4; decoupling inverted exactly",
        qc["dev_gamma"] < tol_l / 10 and qc["dev_B4"] < num("check_lit_b4_tol") and qc["dev_roundtrip"] < tol,
        f"max rel dev {qc['dev_gamma']:.1e}, B4 dev {qc['dev_B4']:.1e}")
    sm_ = crit["smdr"]
    add("This script's own matching = SMDR's at its reference point, within Buttazzo et al.'s theory errors",
        abs(sm_["lambda"]) < bz["lambda_th"] and abs(sm_["y_t"]) < bz["yt_th"], f"lambda {sm_['lambda']:+.1e}, y_t {sm_['y_t']:+.1e}")
    xn = _float_inputs()
    worst_p = 0.0
    for o in NU_ORDERINGS:
        q_ = nu_params(xn, o)
        back_ = pmns_angles(pmns(q_["s12sq"], q_["s13sq"], q_["s23sq"], q_["delta"]))
        worst_p = max(worst_p, *(abs(back_[k] / q_[k] - 1) for k in ("s12sq", "s13sq", "s23sq", "delta")))
    add("PMNS matrix: angles and delta recovered exactly from the matrix built from them", worst_p < tol,
        f"max rel diff {worst_p:.1e}")
    pr_ = LITERATURE["proton_decay_d6"]["value"]["printed_exponents"]
    worst_q = max(abs(a_ - float(Fr(b_))) for o_ in ("S1", "S2") for a_, b_ in zip(proton_exponents("SM", o_), pr_["SM"][o_]))
    ell_ok = all([-g_ / 4 for g_ in operator_gamma("SM", o_)] == [Fr(v_) for v_ in LITERATURE["proton_decay_d6"]["value"]["SM"][o_]]
                 for o_ in ("S1", "S2"))
    add("Proton decay: exponents -2 c_i/b_i from the script's b_i = Ellis et al.'s eq. 17; the derived anomalous dimensions"
        " (6 T_i.T_j inside each Lorentz bilinear) = their SM coefficients", worst_q < tol and ell_ok, f"max abs diff {worst_q:.1e}")
    sph_ = sphaleron_conversion(3, 1)
    add("Sphaleron conversion: B/(B - L) = 28/79 and L/(B - L) = -51/79 (exact, three families, one Higgs)",
        (sph_["B_over_BminusL"], sph_["L_over_BminusL"]) == (Fr(28, 79), Fr(-51, 79)))
    worst_z = 0.0
    for e_ in res["baryon_asymmetry"]["leptogenesis"]["efficiency"]:
        z_, k_ = e_["z_B"], e_["K"]
        worst_z = max(worst_z, abs(k_ / 4 * z_ ** 3 * math.exp(-z_) * (1 + math.sqrt(math.pi * z_ / 2)) - (z_ - 1)) / z_)
    add("Leptogenesis efficiency: z_B solves its freeze-out equation", worst_z < num("check_survey_tol"),
        f"max rel residual {worst_z:.1e}")
    lw = LITERATURE["w_mass_fit"]["value"]
    xr = dict(xn)
    xr.update({"M_t": float(lw["reference"]["m_t"]), "M_Z": float(lw["reference"]["M_Z"]),
               "alpha_s_MZ": float(lw["reference"]["alpha_s"]),
               "delta_alpha_had5": float(lw["reference"]["delta_alpha"]) - float(lw["delta_alpha_lept"])})
    w_ref = w_mass(xr, float(lw["reference"]["M_H"]))
    add("M_W parametrization returns M_W^0 at its reference point (transcription check)",
        abs(w_ref - float(lw["coefficients"]["MW0"])) < tol * 100, f"{w_ref:.5f} GeV")
    ls_ = LITERATURE["sin2_eff_fit"]["value"]
    xs_ = dict(xn)
    xs_.update({"M_t": float(ls_["reference"]["m_t"]), "M_Z": float(ls_["reference"]["M_Z"]),
                "alpha_s_MZ": float(ls_["reference"]["alpha_s"]),
                "delta_alpha_had5": float(ls_["reference"]["delta_alpha"]) - float(lw["delta_alpha_lept"])})
    s_ref = sin2_eff(xs_, float(ls_["reference"]["M_H"]))
    add("sin^2 theta_eff parametrization returns s0 at its reference point (transcription check)",
        abs(s_ref - float(ls_["coefficients"]["s0"])) < tol * 100, f"{s_ref:.7f}")
    cl_ = res["closed_cosmology"]["age_with_all_dm_Gyr"]
    add("Part X with all of Omega_c reproduces Part A's age (the same Friedmann equation)",
        abs(cl_ / float(cosmo["age_Gyr"]) - 1) < num("check_axion_tol") / 10, f"{cl_:.3f} against {float(cosmo['age_Gyr']):.3f} Gyr")
    idx_ok = all(so10_decomposition_index(r_) == [Fr(SO10_INDEX[r_])] * 3 for r_ in SO10_TO_PS)
    add("SO(10) -> Pati-Salam decompositions of 10, 126, 210: component indices add up to the SO(10) index under every factor",
        idx_ok, ", ".join(f"{r_}: {SO10_INDEX[r_]}" for r_ in SO10_TO_PS))
    c126_ = so10_126_coefficients()
    add("126: the self-dual basis is self-dual, (10,3,1) and (10bar,1,3) do not mix, every D-even invariant is equal on them",
        max(c126_["selfdual_dev"], c126_["p3_mixing"], c126_["d_even_dev"]) < tol)
    mt_ = [[complex(2, 0), complex(1, 1), complex(0, 2)], [complex(1, -1), complex(3, 0), complex(1, 0)],
           [complex(0, -2), complex(1, 0), complex(1, 0)]]
    ev_ = _herm3_eigvals(mt_)
    add("Closed-form 3x3 Hermitian eigenvalues: trace preserved and every eigenvector satisfies A v = lambda v",
        abs(sum(ev_) - 6) < tol and all(max(abs(sum(mt_[i][k] * v_[k] for k in range(3)) - e_ * v_[i]) for i in range(3)) < tol
                                        for e_ in ev_ for v_ in [_herm3_eigvec(mt_, e_)]))
    mrc = matrix_rge_checks(int(num("potential_seed")))
    add("Matrix Yukawa RGE of the SM = the general one-loop formula written over every component", mrc["SM"] < tol,
        f"max rel dev {mrc['SM']:.1e}")
    vc_ok = all(vector_threshold_constants(so10_chains()[CHAIN])["M_GUT"][i_] == (10 - 2) - _rep_info(g_, {"SU4": 15, "SU2": 3}[g_])[1]
                for i_, g_ in enumerate(so10_chains()[CHAIN]["groups"]))
    add("MS-bar vector thresholds: the broken generators' Dynkin indices equal C2(SO(10)) - C2(H_i) for every factor", vc_ok)
    dev_d = so10_dirac_identity(int(num("potential_seed")))
    add("SO(10) 10 + 126: the sum rule M_e = c1 M_d + c2 M_u and M_D = M_u + (3 + c1)/c2 (M_d - M_e) hold exactly at a random point",
        dev_d < tol, f"max rel dev {dev_d:.1e}")
    sm_c1, sm_c2 = sm_as_chain()
    add("SO(10) chains: the general two-loop formula on the SM content = sm_gauge_b, sm_two_loop_b",
        sm_c1 == list(sm_gauge_b()) and sm_c2 == sm_two_loop_b())
    worst_tab = max(abs(dm_relic_mass(n_, float(LITERATURE["minimal_dm"]["value"]["Omega_h2"]))["M_GeV"]
                        / (float(LITERATURE["minimal_dm"]["value"][k_]) * 1000) - 1)
                    for n_, k_ in zip(DM_CANDIDATES, ("fermion_doublet_TeV", "fermion_triplet_TeV", "scalar_doublet_TeV")))
    add("AA3: freeze-out from CFS eqs. 11-13 reproduces their table-1 masses at their Omega h^2",
        worst_tab < num("check_axion_tol"), f"max rel dev {worst_tab:.3f}")
    pq_c = res["dark_matter"]["pq"]
    iso_dev = abs(pq_c["H_I_bound_coefficient"] / float(LITERATURE["isocurvature_bound"]["value"]["H_I_coefficient_GeV"]) - 1)
    fpq_dev = abs(pq_c["minimal"]["f_PQ_max"] / pq_c["minimal"]["f_PQ_formula"] - 1)
    add("V2: the orthogonalized PQ current of the minimal content is 4 v sin(b) cos(b); the isocurvature bound reproduces"
        " Di Luzio et al.'s eq. 189 coefficient", fpq_dev < tol * 100 and iso_dev < num("check_axion_tol"),
        f"f_PQ {fpq_dev:.1e}, eq. 189 {iso_dev:.3f}")
    t15b = res["so10_ps15_scan"]
    if t15b.get("mixing"):
        mx_, et_ = t15b["mixing"], t15b["eta"]
        add("T15c: the two 10* 126bar 126 126bar contractions are Pati-Salam invariant, PQ-neutral, and mix the doublets with"
            " Clebsch sqrt3/2; chi chi 10 fixes q_chi = 1, R-parity forbids psi chi 10, the centre forbids (H^dag chi)^2",
            mx_["invariance_dev"] < tol and mx_["pq_charge"] == 0 and abs(mx_["clebsch"] - mx_["exact"]) < tol
            and et_["q_chi"] == 1 and et_["psi_chi_10_R"] == -1 and not et_["splitting_renormalizable"],
            f"invariance {mx_['invariance_dev']:.1e}, c = {mx_['clebsch']:.6f}")
    if t15b.get("rows"):
        dev15 = max(t15b["edge_check"], t15b["tau_edge_check"])
        add("T15b: the stepped running (and the proton operators' running) at M_15 = M_I equals the chain",
            dev15 < num("check_survey_tol"), f"max rel dev {dev15:.1e}")
    g15c = t15b.get("t15g")
    if g15c:
        dev_b = abs(g15c["m_h_bound"] / res["scorecard"]["chain_higgs"][CHAIN]["m_h"] - 1)
        add("T15g: on random two-field potentials the two-vev stationary point is a minimum exactly when"
            " lambda_H - lambda_HS^2/(4 lambda_S) > 0, which is the valley's h^4 coefficient; the m_h bound"
            " (lambda_SM(M_I) = 0 by bisection) equals Part U's m_h(lambda(M_I) = 0)",
            g15c["hessian_agree"] == g15c["draws"] and g15c["valley_dev"] < tol * 100 and dev_b < num("check_survey_tol") * 10,
            f"{g15c['hessian_agree']}/{g15c['draws']} agree, valley {g15c['valley_dev']:.0e}, bound {dev_b:.0e}")
    h15c = t15b.get("t15h")
    if h15c and h15c.get("viable"):
        add("T15h: the (15,2,2) light condition holds at every kept point, and the leading-log responses the scan"
            " uses are linear (a full two-loop solve at the opposite sign)",
            h15c["light15"]["residual"] < tol and h15c["nonlinearity"] < num("t15h_linear_tol"),
            f"residual {h15c['light15']['residual']:.0e}, nonlinearity {h15c['nonlinearity']:.2f}")
    i15c = t15b.get("t15i")
    if i15c:
        dev_g, su2_dev, fac_ok = inert_quartic_check(i15c["M_gauge"])
        add("T15i: Hambye et al.'s eq. 32 averaged over H0, A0, H+, H- is their eq. 25, and the sim's CFS sigma v is twice"
            " it (the normalization the quartic term takes); eq. 34 averaged equals the SU(2) contraction of lambda_3"
            " |H|^2 |eta|^2 + lambda_4 |H^dag eta|^2 / 8; 4 |<T->|^2 gives CFS's n^2 - 1 for n = 3, 5, 7 and 4 for the doublet",
            dev_g < tol and su2_dev < tol and fac_ok, f"gauge {dev_g:.0e}, quartic {su2_dev:.0e}")
    pa_ = LITERATURE["proton_decay_AL_two_loop"]["value"]["printed_exponents"]
    add("A_L at two loops: one gamma_1 (Nihei-Arafune) with the script's QCD beta gives their printed exponents"
        " for n_f = 4 and 5 exactly, and the leading one is Part Q's 2 c_3/b0",
        all(proton_al_exponents(int(nf_)) == (Fr(2, 1) / qcd_beta(int(nf_))[0], Fr(v_)) for nf_, v_ in pa_.items()),
        f"A_L = {res['proton_decay']['A_L']:.4f} (one loop {res['proton_decay']['A_L_one_loop']:.4f})")
    nu_dev = so10_nu_sum_check(_float_inputs(), int(num("potential_seed")) + 13, int(num("nu_sum_check_draws")))
    add("Part Q1b: Nath-Fileviez Perez's eq. 22 with random symmetric-Yukawa mixings (V_DE, V_EN, five phase matrices,"
        " k1, k2) gives the closed forms: nubar K+ needs only k1, |V_ud| and |V_us|, no cross term; nubar pi+ is eq. 549",
        nu_dev < tol, f"max rel dev {nu_dev:.1e}")
    two = s10["chains"][CHAIN]["loop2"]
    add("PS+15 at two loops: the solved M_I, M_GUT and alpha_GUT satisfy the matching conditions", two["consistent"]
        and two["residual"] < num("unif_tol") * 100, f"residual {two['residual']:.1e}")
    _TRACE["stage"] = None
    lin = model_lineage()
    add("Model graph: every stage registered, acyclic, and run in dependency order",
        lin["registered"] and lin["acyclic"] and lin["in_order"],
        f"{len(lin['order'])} stages, {sum(len(u) for u in lin['uses'].values())} edges")
    res["lineage"] = lin
    return checks


def run_unified(prec: int | None = None) -> Dict[str, Any]:
    prec = int(prec or NUMERICS["precision_digits"])
    steps = int(NUMERICS["rg_steps_per_efold"])
    _TRACE.update(stage=None, inputs={}, uses={}, keys={})
    cosmo = _stage("cosmology", lambda: run_cosmology(prec))
    flav = _stage("flavour", lambda: flavour_core(steps))
    planck = _stage("planck_units", planck_units)
    crit = _stage("criticality", lambda: sm_criticality(planck["E_P_GeV"]))
    scp = _stage("strong_cp", strong_cp_core)
    nus = _stage("neutrinos", lambda: neutrinos(cosmo, flav, {}, planck))
    pdk = _stage("proton_decay", lambda: proton_core(flav))
    anom = _stage("anomalies", anomaly_constraints)
    bau = _stage("baryon_asymmetry", lambda: baryon_asymmetry(cosmo, flav, nus, planck))
    s10 = _stage("so10", lambda: so10_ps15(flav, scp, bau, pdk, crit))
    s10y = _stage("so10_yukawa", lambda: so10_yukawa_ps15(flav, s10))
    t15b = _stage("so10_ps15_scan", lambda: so10_ps15_scan(s10, s10y, flav, scp, planck, bau, pdk, crit))
    dm = _stage("dark_matter", lambda: dark_matter_ps15(scp, s10, planck, bau, t15b))
    mw = _stage("w_mass", lambda: {**w_mass_test(crit), "z_pole": sin2_eff_test(crit)})
    score = _stage("scorecard", lambda: scorecard_ps15(crit, pdk, bau, s10, dm, s10y, t15b))
    gchi = _stage("global_chi2", lambda: global_chi2(score, None, s10, s10y, pdk, mw))
    closed = _stage("closed_cosmology", lambda: closed_cosmology(cosmo, dm, nus, CHAIN))
    ledger = _stage("ledger", lambda: ledger_ps15(score, s10y, scp, bau, anom, t15b))
    res = {"cosmology": cosmo, "flavour": flav, "planck": planck, "criticality": crit, "strong_cp": scp, "neutrinos": nus,
           "proton_decay": pdk, "anomalies": anom, "baryon_asymmetry": bau, "so10": s10, "so10_yukawa": s10y,
           "so10_ps15_scan": t15b, "dark_matter": dm, "w_mass": mw, "scorecard": score, "global_chi2": gchi,
           "closed_cosmology": closed, "ledger": ledger, "changed_inputs": dict(_TRACE.get("set", {})), "precision": prec}
    _TRACE["stage"] = "self_checks"
    _TRACE["inputs"].setdefault("self_checks", set())
    res["checks"] = self_checks_ps15(res, steps)
    return res


def report_unified(res: Dict[str, Any]) -> str:
    out: List[str] = []
    w = out.append
    bar = "=" * 78
    cos, s10, t15b = res["cosmology"], res["so10"], res["so10_ps15_scan"]
    c15 = s10["chains"][CHAIN]
    t15, o15 = c15["loop2"], res["so10_yukawa"][CHAIN]
    sc_, gc_, lg_ = res["scorecard"], res["global_chi2"], res["ledger"]
    wp = t15b.get("working_point") or {}
    dm, pdk = res["dark_matter"], res["proton_decay"]
    w(bar)
    w(f"STUR Physics Lab, {VERSION}: nothing tuned, nothing fitted")
    w(bar)
    w(f"Inputs: {len(INPUTS)} measured or defined constants (INPUTS). Comparisons: {len(COMPARISONS)} measured results,"
      " never used in a calculation.")
    for name, val in res["changed_inputs"].items():
        w(f"  CHANGED INPUT (--set): {name} = {val} instead of {INPUTS[name]['value']}; every stage it reaches is recalculated")
    w(_wrap("The one hypothesis that fails no condition (sims/so10_flavour.py, Part U): SO(10) -> SU(4) x SU(2)_L x "
            "SU(2)_R at M_GUT -> SM at M_I, with the 126's (15,2,2) near M_I, an inert scalar doublet of a 16 as the dark "
            "matter and a PQ singlet for strong CP. Why every other route is excluded is computed in production_v2_2.py "
            "and sims/so10_flavour.py.", 0))
    w("")
    w("1. COSMOLOGY (Part A: flat Lambda-CDM, Friedmann equation)")
    w("-" * 78)
    age = float(cos["age_Gyr"])
    a_meas, a_up, _ = _comparison("age_Gyr")
    w(f"  Omega_r = {float(cos['Omega_r']):.4e}, Omega_Lambda = 1 - Omega_m - Omega_r = {float(cos['Omega_Lambda']):.6f}")
    w(f"  Age t0 = {age:.4f} Gyr +/- {cos['age_sigma_uncorrelated_Gyr']:.3f} (Planck: {a_meas} +/- {a_up} Gyr)")
    w("")
    w("2. THE CHAIN (Part T): SO(10) -> PATI-SALAM -> SM, THE (15,2,2) AT M_I")
    w("-" * 78)
    w(f"  sin^2 theta_W at unification = {s10['weinberg'].get('sin2_theta_W', Fr(3, 8))} (exact, from the 16); B - L anomaly-free"
      f" with nu^c: {all(v_ == 0 for v_ in s10['bl_anomalies_with_nu_c'].values())}")
    w("  One-loop b: " + ", ".join(str(b_) for b_ in c15["b1"]) + " (SU(4), SU(2)_L, SU(2)_R), with the inert doublet at"
      f" {dm['PS15_candidate']['M_GeV']:.0f} GeV in the SM stage.")
    w(f"  Two loops: M_I = {t15['M_I']:.2e} GeV, M_GUT = {t15['M_GUT']:.2e} GeV, 1/alpha_GUT = {1 / t15['alpha_GUT']:.2f}"
      f" (one loop: {c15['loop1']['M_I']:.1e}, {c15['loop1']['M_GUT']:.1e}; tree matching:"
      f" {c15['loop2_tree_matching']['M_I']:.2e}, {c15['loop2_tree_matching']['M_GUT']:.2e}).")
    th_ = s10["thresholds"][CHAIN]
    w(f"  Thresholds (Part T7, |delta| <= {th_['band']:.0f} in 1/alpha, {th_['corners']} corners): M_I {th_['M_I'][0]:.1e}-"
      f"{th_['M_I'][1]:.1e} GeV, M_GUT {th_['M_GUT'][0]:.1e}-{th_['M_GUT'][1]:.1e} GeV, tau_p {th_['tau_p'][0]:.0e}-"
      f"{th_['tau_p'][1]:.0e} yr; the proton verdict {'can' if th_['proton_flips'] else 'cannot'} flip.")
    vac = s10["vacuum"]
    w(f"  Vacuum (Part T6): lambda_SM turns negative at mu_0 = {vac['mu0']:.1e} GeV; at M_I lambda_SM ="
      f" {vac['rows'][CHAIN]['lambda_SM_at_MI']:+.4f}: " + ("a positive threshold can stabilize it." if vac["rows"][CHAIN]["stabilizable"]
                                                          else "metastable."))
    w("")
    w("3. PROTON DECAY (Part Q at the chain's scales)")
    w("-" * 78)
    w(f"  p -> e+ pi0: tau = {t15['tau_p_years']:.1e} years at M_I (working point: {wp.get('tau_p_years', math.nan):.1e}),"
      f" against Super-K's {pdk['limit_e_pi0']:.1e} (A_L = {pdk['A_L']:.3f}, two loops).")
    ch_ = ((res.get("so10_ps15_scan") or {}).get("t15h") or {}).get("channels")
    if ch_:
        w(f"  With SO(10)'s (X', Y') vectors (Part Q1b); p -> nubar K+ and nubar pi+ at {ch_['ratio']['nu_K']:.0f} and"
          f" {ch_['ratio']['nu_pi']:.2f} times tau(e+ pi0), against Super-K's {ch_['limit']['nu_K']:.1e} and {ch_['limit']['nu_pi']:.1e}.")
    h15r = (res.get("so10_ps15_scan") or {}).get("t15h")
    if h15r and h15r.get("viable"):
        tq_ = h15r["tau_p_quantiles"]
        w(f"  Over the potential's GUT spectrum (Part T15h, section 5): median {tq_[1]:.1e} years ({tq_[0]:.0e}-{tq_[2]:.0e}),"
          f" {100 * h15r['frac_proton_ok']:.0f} % of viable potentials above Super-K.")
    w("")
    w("4. THE FERMION MASSES (Part Y at M_I)")
    w("-" * 78)
    ms_ = o15["masses_M_I"]
    w("  SM matrix running to M_I = " + f"{t15['M_I']:.2e} GeV: m_u,c,t = " + ", ".join(f"{m_:.3g}" for m_ in ms_["u"])
      + "; m_d,s,b = " + ", ".join(f"{m_:.3g}" for m_ in ms_["d"]) + "; m_e,mu,tau = " + ", ".join(f"{m_:.3g}" for m_ in ms_["e"]) + " GeV")
    w("  Sum rule M_e = c1 M_d + c2 M_u (8 unknowns): " + ("reaches the charged-lepton masses" if o15["reaches"] else "misses")
      + f" (worst miss {100 * o15['worst_rel_miss']:.2f} %).")
    for k_, lab in (("type2", "type II"), ("type1", "type I"), ("type12", "types I + II")):
        t_ = o15[k_]
        w(f"    {lab:<13s} best chi^2 {t_['chi2_min']:8.1f} for {t_['data_points']} data, {t_['unknowns']} unknowns; fits within"
          f" 3 sigma: {t_['fits_found']}" + (f"; M_R,3/M_I {t_['M_R_over_M_I_range'][0]:.0f}-{t_['M_R_over_M_I_range'][1]:.0f},"
                                              f" M_1 {t_['M_1_range_GeV'][0]:.1e}-{t_['M_1_range_GeV'][1]:.1e} GeV"
                                              if t_.get("M_R_over_M_I_range") else ""))
    t12 = o15["type12"]
    if t12.get("delta_deg_range"):
        w(f"    the fits leave the Dirac CP phase delta between {t12['delta_deg_range'][0]:.0f} and {t12['delta_deg_range'][1]:.0f} deg")
    v_ = o15["v_R"]
    w(f"  SO(10)'s v_R (M_R = Y126 v_R): the chain's own v_R = M_I/g_R = {v_['v_R_chain']:.1e} GeV; a perturbative Y126,3 needs"
      f" v_R >= {v_['floor']:.1e} GeV ({v_['floor_ratio']:.2f} times the chain's).")
    mj_ = res["scorecard"]["majorana"]
    w(f"  Perturbative to M_GUT, not at M_I only: Y126 = 2 f, 16 pi^2 df/dt = 17 f^3 - gauge (theory/ps15_majorana.py) keeps"
      f" f_3(M_I) <= {mj_['f_max']:.3f}, M_R,3 <= {mj_['M_R_max_over_M_I']:.2f} M_I; the fits need f_3 >= {mj_['f_need']:.2f},"
      f" so v_R >= {mj_['run_floor']:.1e} GeV ({mj_['run_ratio']:.1f} times the chain's).")
    w("")
    w("5. THE (15,2,2) AND THE POTENTIAL (Parts T15b-d)")
    w("-" * 78)
    if t15b.get("rows"):
        w("    r = M_15/M_I    M_I (GeV)   v_R (GeV)   tau_p (yr)  vacuum   lambda needed")
        for r_ in t15b["rows"]:
            nb = r_["neutrino"]
            w(f"    {r_['r']:10.1f}   {r_['M_I']:9.2e}   {r_['v_R']:9.2e}   {r_['tau_p_years']:8.1e}   "
              f"{'stab.' if r_['stabilizable'] else 'meta.':<6s}  " + (f"{nb['lambda']:.2g}" if nb else "below the fits' floor"))
        win = t15b.get("window") or []
        if win:
            w(f"  Window with |lambda| <= {t15b['lambda_max']:.0f}: r = {win[0]['r']:.0f}" + ("" if len(win) == 1 else f"-{win[-1]['r']:.0f}")
              + f"; working point r = {wp['r']:.0f}, M_I = {wp['M_I']:.2e} GeV (every row below is read there).")
        mx_ = t15b.get("mixing")
        if mx_:
            w(f"  T15c: 10* 126bar 126 126bar (PQ charge {mx_['pq_charge']}) mixes the doublets with Clebsch {mx_['clebsch']:.3f}"
              f" (sqrt3/2); invariance dev {mx_['invariance_dev']:.0e}.")
        td = t15b.get("t15d") or {}
        cp = td.get("components")
        if cp:
            for k_, v2 in cp.items():
                if isinstance(v2, str):
                    w(_wrap(v2, 4))
        if td.get("splitting"):
            sp_ = td["splitting"]
            w(f"  Inert-doublet splitting: direct detection needs k126 k10^2 >= {sp_['k_product_min']:.0e} (Part T15d).")
        if td.get("higgs"):
            hg = td["higgs"]
            w(f"  The Higgs: the measured mass needs lambda_SM(M_I) = {hg['lambda_SM_at_MI']:+.4f} at M_I = {hg['M_I']:.1e} GeV.")
        if t15b.get("t15h") and t15b["t15h"].get("viable"):
            for ln_ in report_t15h(t15b["t15h"]):
                w(ln_)
        if t15b.get("t15g"):
            for ln_ in report_t15g(t15b["t15g"]):
                w(ln_)
        if t15b.get("tuning"):
            w("  Cancellations at the working point (assumed): " + ", ".join(f"{k_} {v3:.0e}" for k_, v3 in t15b["tuning"].items()) + ".")
    w("")
    w("6. STRONG CP, THE AXION, AND THE DARK MATTER (Parts O, V2, AA3, X)")
    w("-" * 78)
    pq = dm["pq"]
    w(f"  |theta-bar| < {res['strong_cp']['bound']['theta_max']:.1e} (Part O). The minimal PQ content's axion: f_a <="
      f" {pq['minimal']['f_a_max']:.0f} GeV, " + ("excluded (visible)." if pq["minimal"]["excluded"] else "allowed."))
    for lab, v4 in pq["singlet"].items():
        w(f"    {lab:<14s} f_a = {v4['f_a_over_v_sigma']:.3f} v_sigma, N_DW = {v4['N_DW_eff']} after SO(10)'s centre")
    w(f"  Before inflation (plateau H_I = {pq['H_I'][0]:.1e}-{pq['H_I'][1]:.1e} GeV) isocurvature lets the axion be at most"
      f" {pq['axion_dm_allowed_fraction']:.0e} of the dark matter.")
    rl = dm["relic"]
    w(f"  The inert doublet of a 16 by freeze-out: all of Omega_c h^2 = {dm['Omega_c_h2']} at M = {rl['M_GeV']:.0f} GeV"
      f" (x_f = {rl['x_f']:.1f}); the chain runs with it at {dm['PS15_candidate']['M_GeV']:.0f} GeV.")
    if t15b.get("t15i"):
        for ln_ in report_t15i(t15b["t15i"]):
            w("  " + ln_[2:] if ln_.startswith("    ") else ln_)
    cc_ = res["closed_cosmology"]
    w(f"  Part X: Omega_m = {cc_['Omega_m']:.4f} (Part A's input {cc_['Omega_m_input']:.4f}), age = {cc_['age_Gyr']:.3f} Gyr,"
      f" {cc_['age_pull']:+.1f} sigma against Planck.")
    w("")
    w("7. ELECTROWEAK PRECISION (Part W)")
    w("-" * 78)
    for t_ in gc_["electroweak"]["at the measured m_h"]:
        w(f"  {t_['condition']:<16s} pull {t_['pull']:+.2f} (inputs), {t_['pull_th']:+.2f} (with the fit accuracy): {t_['detail']}")
    w("")
    w("8. THE SCORECARD (Part U) AND THE JOINT CHI^2 (Part M2)")
    w("-" * 78)
    for c, e in sc_["rows"][HYPOTHESIS].items():
        sg = f" ({e['sigma']:.1f} sigma)" if e["sigma"] is not None else ""
        w(_wrap(f"{sc_['conditions'][c]:<18s} {e['status']:<6s}{sg}: {e['detail']}", 2, 100))
    v5 = gc_["rows"][HYPOTHESIS]
    w(f"  Joint chi^2: tests {', '.join(v5['tests'])}; chi^2 = {v5['inputs']['chi2']:.3g} (inputs), {v5['theory']['chi2']:.3g}"
      f" (with theory) for {v5['theory']['dof']} degrees of freedom: {v5['theory']['n_sigma']:.1f} sigma;"
      f" hard fails: {', '.join(v5['hard_fails']) or 'none'}.")
    own_ = [t_ for t_ in v5["terms"] if t_["kind"] == "limit"]
    if own_:
        w(_wrap("Its own tests beyond the shared electroweak pair: " + "; ".join(
            f"{t_['condition']}, {t_['detail']}, a margin of {t_['margin_sigma']:.1f} sigma" for t_ in own_) + ".", 2))
    w(_wrap("RESULT: " + ("the hypothesis fails no condition; " if not sc_["verdict"]["fail"] else "it fails: "
                          + ", ".join(sc_["conditions"][c] for c in sc_["verdict"]["fail"]) + "; ")
            + f"{len(sc_['verdict']['trade'])} conditions are traded for unknowns, {len(sc_['verdict']['open'])} open, "
            f"{len(sc_['verdict']['pass'])} passed (" + ", ".join(sc_["conditions"][c] for c in sc_["verdict"]["pass"])
            + "). The Higgs and top masses now meet a bound the theory imposes; the rest is consistency, not yet"
              " prediction.", 2))
    w("")
    w("9. THE LEDGER (Part Z): EVERY FREE NUMBER")
    w("-" * 78)
    for r_ in lg_["rows"]:
        w(f"  {r_['quantity']:<34s} {r_['count']:<13s} {r_['status']}")
        w(_wrap(r_["how"], 6, 100))
    w("  Totals: " + ", ".join(f"{k} {v}" for k, v in sorted(lg_["counts"].items())))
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



# =============================================================================
# R AND F. THE RESISTANCE PRINCIPLE AND THE FINAL STAGES
# =============================================================================
RES_GAUGE_INPUTS = ("alpha_em_inv_MZ", "s2_hat_Z", "alpha_s_MZ")     # what fixes the SO(10) chains' M_I (Part T5)
RES_HIGGS_INPUTS = ("M_t", "alpha_s_MZ", "M_W")                        # Part L's input errors
RES_CHAIN_LABELS = {"PS": "SO(10) via Pati-Salam", "PS+D": "SO(10) via Pati-Salam + D", "LR": "SO(10) via left-right",
                    "LR+D": "SO(10) via left-right + D", "PS+15": "SO(10) via PS+15"}
# Each hypothesis's failed conditions other than the Higgs mass, as Part U of sims/so10_flavour.py computes them (the
# Higgs row is the one R replaces). Not recomputed here: tests/test_resistance.py fails if this differs from that output.
RES_OTHER_FAILS = {
    "SM to M_P": ("gauge unification", "b-tau unification", "baryon asymmetry"),
    "minimal SUSY SU(5)": ("proton decay", "fermion masses"),
    "SO(10) via PS": ("fermion masses",),
    "SO(10) via PS+D": ("proton decay", "fermion masses"),
    "SO(10) via LR": ("neutrino masses",),
    "SO(10) via LR+D": ("proton decay",),
    "SO(10) via PS+15": (),
}


def res_flavour(steps: int) -> Dict[str, Any]:
    """Part B's running alone (the self-checks use it)."""
    central = FlavourRunner(_float_inputs(), steps)
    return {"runner": central, "ratios": central.ratios_at([central.mt_msbar])}


def resistance_thresholds(planck: Dict[str, Any], unif: Dict[str, Any]) -> Dict[str, Any]:
    """R1. Each hypothesis's first threshold, from its own stage; for the chains also the threshold with each gauge input
    moved by one sigma (alpha_s then moves the Higgs and the threshold together)."""
    ms = unif["M_S_for_measured_alpha"]
    rows = [{"label": "SM to M_P", "kind": "M_P", "mu": planck["E_P_GeV"], "shifted": {}, "ln_sigma": 0.0},
            {"label": "minimal SUSY SU(5)", "kind": "M_S", "mu": ms["M_S_GeV"], "shifted": {}, "ln_sigma": ms["ln_sigma"]}]
    x0 = _float_inputs()
    consistent = True
    for nm, ch in so10_chains().items():
        sol = solve_chain(ch, x0, 2)
        consistent = consistent and sol["consistent"]
        shifted = {n_: solve_chain(ch, _float_inputs({n_: inp(n_) + sig(n_)}), 2)["M_I"] for n_ in RES_GAUGE_INPUTS}
        rows.append({"label": f"SO(10) via {nm}", "chain": nm, "kind": "M_I", "mu": sol["M_I"], "shifted": shifted,
                     "ln_sigma": 0.0})
    return {"rows": rows, "consistent": consistent}


def _res_solve(crit: Dict[str, Any], task: Tuple[float, Dict[str, float] | None, int, int, int, bool]) -> float:
    mu, ov, loops, matching, qcd, anchored = task
    return predict_higgs_mass_nnlo(ov, mu, loops, crit["central"]["m_h"], matching, qcd,
                                   anchor=crit["smdr"] if anchored else None)["m_h"]


def resistance_higgs(crit: Dict[str, Any], thr: Dict[str, Any], planck: Dict[str, Any]) -> Dict[str, Any]:
    """R1 and R3. m_h from lambda(threshold) = 0 for every hypothesis, each input moved by its sigma, each ingredient
    one order lower (Part M's theory errors); then the same condition at scales spread evenly in ln mu."""
    tasks: List[Tuple[Any, ...]] = []
    plan = []
    for r_ in thr["rows"]:
        names = sorted(set(RES_HIGGS_INPUTS) | set(r_["shifted"]))
        k0 = len(tasks)
        tasks.append((r_["mu"], None, 3, 3, 4, True))
        for n_ in names:
            ov = {n_: inp(n_) + sig(n_)} if n_ in RES_HIGGS_INPUTS else None
            tasks.append((r_["shifted"].get(n_, r_["mu"]), ov, 3, 3, 4, True))
        tasks += [(r_["mu"], None, 2, 3, 4, True), (r_["mu"], None, 3, 3, 4, False), (r_["mu"], None, 3, 3, 3, True)]
        plan.append((k0, names))
    t_lo, t_hi = math.log(inp("M_t")), math.log(planck["E_P_GeV"])
    n_scan = int(num("resistance_scan_points"))
    grid = [t_lo + (t_hi - t_lo) * k_ / (n_scan - 1) for k_ in range(1, n_scan)]   # at M_t itself there is no Higgs
    k_scan = len(tasks)
    tasks += [(math.exp(t_), None, 3, 3, 4, True) for t_ in grid]
    res = _parallel_map(lambda i: _res_solve(crit, tasks[i]), len(tasks))
    rows = []
    for r_, (k0, names) in zip(thr["rows"], plan):
        c_ = res[k0]
        d_in = {n_: res[k0 + 1 + j_] - c_ for j_, n_ in enumerate(names)}
        run2, own, qcd3 = res[k0 + 1 + len(names): k0 + 4 + len(names)]
        rows.append({"label": r_["label"], "kind": r_["kind"], "mu": r_["mu"], "m_h": c_, "d_in": d_in,
                     "th": {"running": c_ - run2, "matching": c_ - own, "QCD": c_ - qcd3}, "ln_sigma": r_["ln_sigma"]})
    scan = list(zip(grid, res[k_scan:]))
    mh, mh_err, _ = _comparison("m_h")
    for r_ in rows:
        if r_["ln_sigma"]:                                   # M_S's own error (Part I) through the local slope
            (ta, ma), (tb, mb) = min(zip(scan, scan[1:]), key=lambda p_: abs((p_[0][0] + p_[1][0]) / 2 - math.log(r_["mu"])))
            r_["slope"] = (mb - ma) / (tb - ta)
            r_["d_in"]["M_S (Part I)"] = r_["slope"] * r_["ln_sigma"]
        r_["s_in"] = math.sqrt(sum(v_ ** 2 for v_ in r_["d_in"].values()))
        r_["s_th"] = math.sqrt(sum(v_ ** 2 for v_ in r_["th"].values()))
        r_["sig_in"] = math.hypot(r_["s_in"], mh_err)
        r_["sig_th"] = math.sqrt(r_["s_in"] ** 2 + r_["s_th"] ** 2 + mh_err ** 2)
        r_["pull_in"] = (r_["m_h"] - mh) / r_["sig_in"]
        r_["pull_th"] = (r_["m_h"] - mh) / r_["sig_th"]
    return {"rows": rows, "scan": scan, "m_h": mh, "m_h_err": mh_err}


# --- R2. The inert doublet's quartics run with the Higgs's: V = l1 |H|^4 + l2 |Phi|^4 + l3 |H|^2 |Phi|^2 + l4 |H^dag Phi|^2
# + (l5/2)[(H^dag Phi)^2 + h.c.] (Part L's normalization for l1). One-loop closed forms, derived from the general
# Machacek-Vaughn formula and checked tensor by tensor to 1e-12 in tools/review_idm_betas.py.
def inert_beta(l: Sequence[float], g2: float, g1: float, yt: float) -> List[float]:
    """16 pi^2 d(l1..l5)/d ln mu at one loop (g1: hypercharge, SM normalization)."""
    l1, l2, l3, l4, l5 = l
    gg = 3 * g2 ** 2 + g1 ** 2
    quart = 2 * l3 ** 2 + 2 * l3 * l4 + l4 ** 2 + l5 ** 2
    box = Fr(3, 8) * (2 * g2 ** 4 + (g2 ** 2 + g1 ** 2) ** 2)
    return [24 * l1 ** 2 + quart + 12 * l1 * yt ** 2 - 6 * yt ** 4 - 3 * l1 * gg + float(box),
            24 * l2 ** 2 + quart - 3 * l2 * gg + float(box),
            (l1 + l2) * (12 * l3 + 4 * l4) + 4 * l3 ** 2 + 2 * l4 ** 2 + 2 * l5 ** 2 + 6 * yt ** 2 * l3 - 3 * l3 * gg
            + float(Fr(3, 4)) * (3 * g2 ** 4 + g1 ** 4 - 2 * g2 ** 2 * g1 ** 2),
            4 * (l1 + l2) * l4 + 8 * l3 * l4 + 4 * l4 ** 2 + 8 * l5 ** 2 + 6 * yt ** 2 * l4 - 3 * l4 * gg + 3 * g2 ** 2 * g1 ** 2,
            l5 * (4 * (l1 + l2) + 8 * l3 + 12 * l4 + 6 * yt ** 2 - 3 * gg)]


def inert_rge(state: Sequence[float], with_doublet: bool) -> List[float]:
    """d/d ln mu of (g1 [GUT-normalized], g2, g3, y_t, l1..l5) at one loop; the gauge b_i from the field content, with the
    doublet's contribution if with_doublet, and the doublet's quartics frozen without it."""
    g1, g2, g3, yt = state[:4]
    l = list(state[4:9])
    gp = g1 * math.sqrt(float(GUT_NORM))                 # g1^2 = (5/3) g'^2
    b = [float(v_) for v_ in (dm_candidate_running(PS15_DM)[0] if with_doublet else sm_gauge_b())]
    k16 = 16 * math.pi ** 2
    d = [b[0] * g1 ** 3, b[1] * g2 ** 3, b[2] * g3 ** 3,
         yt * (Fr(9, 2) * yt ** 2 - float(Fr(17, 20)) * g1 ** 2 - float(Fr(9, 4)) * g2 ** 2 - 8 * g3 ** 2)]
    bl = inert_beta(l, g2, gp, yt)
    if not with_doublet:
        bl = [inert_beta([l[0], 0, 0, 0, 0], g2, gp, yt)[0], 0, 0, 0, 0]
    return [float(x_) / k16 for x_ in d + bl]


def inert_stable(l: Sequence[float]) -> bool:
    l1, l2, l3, l4, l5 = l
    if l1 <= 0 or l2 <= 0:
        return False
    r_ = 2 * math.sqrt(l1 * l2)
    return l3 > -r_ and l3 + l4 - abs(l5) > -r_ and max(abs(x_) for x_ in l) < 4 * math.pi


def inert_integrate(state: Sequence[float], t0: float, t1: float, with_doublet: bool) -> Tuple[List[float], bool]:
    """RK4 in ln mu (the doublet's one-loop running, or the SM's alone)."""
    n = max(int(abs(t1 - t0) * num("resistance_inert_steps")), 4)
    h = (t1 - t0) / n
    s = list(state)
    for _ in range(n):
        s = _inert_step(s, h, with_doublet)
    return s, True


def _inert_step(s: Sequence[float], h: float, with_doublet: bool) -> List[float]:
    k1 = inert_rge(s, with_doublet)
    k2 = inert_rge([a + h / 2 * b for a, b in zip(s, k1)], with_doublet)
    k3 = inert_rge([a + h / 2 * b for a, b in zip(s, k2)], with_doublet)
    k4 = inert_rge([a + h * b for a, b in zip(s, k3)], with_doublet)
    return [a + h / 6 * (b + 2 * c + 2 * d_ + e) for a, b, c, d_, e in zip(s, k1, k2, k3, k4)]


def inert_pair(state: Sequence[float], t0: float, t1: float, lam_sm: Callable[[float], float]
               ) -> Tuple[List[float], List[float], bool]:
    """The two flows, SM + doublet and SM alone, side by side from the doublet's mass; and whether the potential stays
    bounded below and perturbative all the way, tested on lambda_1 = lambda_SM (three loops, measured m_h) + the
    doublet's shift (the difference of the two flows), not on the one-loop flow's own lambda_1, which runs low by
    about 0.009 at M_I and would drop every doublet with a smaller shift."""
    n = max(int(abs(t1 - t0) * num("resistance_inert_steps")), 4)
    h = (t1 - t0) / n
    sw, so = list(state), list(state)
    for k_ in range(n + 1):
        if not inert_stable([lam_sm(t0 + k_ * h) + sw[4] - so[4]] + sw[5:9]):
            return sw, so, False
        if k_ < n:
            sw, so = _inert_step(sw, h, True), _inert_step(so, h, False)
    return sw, so, True


def _sm_lambda_path(full: Sequence[float], big_mt: float, mu1: float, steps: int) -> Callable[[float], float]:
    """lambda_SM(mu) at three loops from M_t to mu1, tabulated at the doublet's own step spacing in ln mu and linear
    in between."""
    t0, dt = math.log(big_mt), 1 / num("resistance_inert_steps")
    n = int((math.log(mu1) - t0) / dt) + 2
    st, lam = list(full), []
    for k_ in range(n):
        if k_:
            st = run_sm(st, math.exp(t0 + (k_ - 1) * dt), math.exp(t0 + k_ * dt), 3, steps)
        lam.append(st[6])

    def at(t: float) -> float:
        x = min(max((t - t0) / dt, 0.0), n - 1.0)
        j = min(int(x), n - 2)
        return lam[j] + (x - j) * (lam[j + 1] - lam[j])
    return at


def _invert_table(table: Sequence[Tuple[float, float]], target: float) -> float:
    """m_h at which lambda_SM(M_I) = target, linear between tabulated masses (lambda falls as m_h falls); -inf below."""
    pts = sorted(table)
    for (m0, y0), (m1, y1) in zip(pts, pts[1:]):
        if y0 <= target <= y1:
            return m0 + (target - y0) * (m1 - m0) / (y1 - y0)
    return -math.inf if target < pts[0][1] else math.inf


def resistance_doublet(crit: Dict[str, Any], higgs: Dict[str, Any], thr: Dict[str, Any]) -> Dict[str, Any]:
    """R2. PS+15 with its dark-matter doublet: the doublet's quartics feed lambda_1 between its mass and M_I, so R at M_I
    gives m_h as a function of (lambda_2, lambda_3, lambda_4). Over every point that keeps the potential bounded below
    and perturbative to M_I, the largest such m_h is R's ceiling for the complete hypothesis."""
    m_i = [r_ for r_ in thr["rows"] if r_["label"] == "SO(10) via PS+15"][0]["mu"]
    mh = higgs["m_h"]
    big_mt, _, full = anchored_state(None, mh, crit["smdr"])
    steps = int(num("crit_steps_per_efold"))
    n_tab, step = int(num("resistance_mh_table")), num("resistance_mh_step")
    masses = [mh * (1 - k_ * step) for k_ in range(n_tab)]
    table = list(zip(masses, _parallel_map(lambda i: lambda_at_scale(crit, masses[i], m_i), n_tab)))
    v_ew = 1 / math.sqrt(math.sqrt(2) * inp("G_F"))
    lam1 = mh ** 2 / (2 * v_ew ** 2)
    lam_max = num("potential_lambda_max")
    n_g = int(num("resistance_quartic_grid"))
    q_grid = [lam_max * (2 * k_ / (n_g - 1) - 1) for k_ in range(n_g)]
    l2_grid = [lam_max / 2 ** k_ for k_ in range(int(num("resistance_l2_halvings")))]
    omega = _comparison("Omega_c_h2")[0]
    pts = [(l2, l3, l4) for l2 in l2_grid for l3 in q_grid for l4 in q_grid]
    lam_path = _sm_lambda_path(full, big_mt, m_i, steps)

    def one(i: int) -> Dict[str, Any] | None:
        l2, l3, l4 = pts[i]
        floor = -math.sqrt(lam1 * l2)                          # bounded below at the doublet's mass (tree level)
        if l3 / 2 <= floor or (l3 + l4) / 2 <= floor:
            return None
        q_ = 2 * _state_average(inert_quartic_table(l3, l4, 0), range(4)) / (32 * math.pi)
        m_phi = dm_relic_mass(PS15_DM, omega, q_)["M_GeV"]
        st_m = run_sm(full, big_mt, m_phi, 3, steps)
        st = list(st_m[:4]) + [st_m[6], l2, l3, l4, 0.0]
        t0, t1 = math.log(m_phi), math.log(m_i)
        with_d, without, ok = inert_pair(st, t0, t1, lam_path)
        d_ = with_d[4] - without[4]
        return {"l2": l2, "l3": l3, "l4": l4, "M": m_phi, "ok": ok, "dlam": d_,
                "bound": _invert_table(table, -d_) if ok else math.nan}
    rows = [r_ for r_ in _parallel_map(one, len(pts)) if r_ is not None]
    good = [r_ for r_ in rows if r_["ok"]]
    # the engine without the doublet against the repository's one-loop SM running to M_I
    s7 = run_sm(full, big_mt, m_i, 1, steps)
    e_, _ = inert_integrate([full[0], full[1], full[2], full[3], full[6], 0, 0, 0, 0], math.log(big_mt), math.log(m_i), False)
    engine = max(abs(e_[k_] / s7[k_] - 1) for k_ in range(4))
    engine_lam = abs(e_[4] - s7[6]) / full[6]                  # lambda too, against its size at M_t (it nearly vanishes at M_I)
    path_dev = abs(lam_path(math.log(m_i)) - table[0][1]) / full[6]    # the tabulated path against R's own table at M_I
    ceiling = max(r_["bound"] for r_ in good) if good else math.nan
    best = max(good, key=lambda r_: r_["bound"]) if good else None
    return {"M_I": m_i, "table": table, "lambda_SM_MI": table[0][1], "rows": rows, "n": len(pts), "n_tried": len(rows),
            "n_ok": len(good), "ceiling": ceiling, "best": best, "engine_dev": engine, "engine_lam": engine_lam,
            "path_dev": path_dev, "lambda_1loop_MI": e_[4],
            "bound_no_doublet": _invert_table(table, 0.0),
            "dlam_range": (min(r_["dlam"] for r_ in good), max(r_["dlam"] for r_ in good)) if good else None}


def _fraction_within(scan: Sequence[Tuple[float, float]], m_h: float, band: float) -> float:
    """Fraction of the ln mu range where |m_h(lambda(mu) = 0) - m_h| <= band (linear between scan points)."""
    inside = 0.0
    for (t0, a), (t1, b) in zip(scan, scan[1:]):
        lo, hi = m_h - band, m_h + band
        if a == b:
            inside += (t1 - t0) if lo <= a <= hi else 0.0
            continue
        s0, s1 = sorted(((lo - a) / (b - a), (hi - a) / (b - a)))
        u0, u1 = max(0.0, s0), min(1.0, s1)
        if u1 > u0:
            inside += (u1 - u0) * (t1 - t0)
    return inside / (scan[-1][0] - scan[0][0])


def resistance_scan(higgs: Dict[str, Any], doublet: Dict[str, Any]) -> Dict[str, Any]:
    """R3 and R4. The look-elsewhere probabilities and R as a scorecard row."""
    rows, scan, mh = higgs["rows"], [(math.log(inp("M_t")), math.nan)] + higgs["scan"], higgs["m_h"]
    scan = [p_ for p_ in scan if math.isfinite(p_[1])]
    best = min(rows, key=lambda r_: abs(r_["pull_in"]))
    band = abs(best["m_h"] - mh)
    f1 = _fraction_within(scan, mh, band)
    n_h = len(rows)
    s3 = num("survival_sigma")
    f3 = _fraction_within(scan, mh, s3 * best["sig_in"])
    within = [math.exp(t_) for t_, m_ in scan if abs(m_ - mh) <= s3 * best["sig_in"]]
    ps15 = [r_ for r_ in rows if r_["label"] == "SO(10) via PS+15"][0]
    card = []
    for r_ in rows:
        complete_pull_in, complete_pull_th = r_["pull_in"], r_["pull_th"]
        if r_["label"] == "SO(10) via PS+15":              # the complete hypothesis carries its doublet: R is a ceiling
            complete_pull_in = (mh - doublet["ceiling"]) / ps15["sig_in"]
            complete_pull_th = (mh - doublet["ceiling"]) / ps15["sig_th"]
        verdict = ("pass" if abs(complete_pull_in) <= s3 else "pass with theory errors" if abs(complete_pull_th) <= s3
                   else "fail")
        others = RES_OTHER_FAILS[r_["label"]]
        card.append({"label": r_["label"], "R": verdict, "pull": complete_pull_in, "others": list(others),
                     "survives": verdict != "fail" and not others})
    return {"best": best["label"], "band": band, "f1": f1, "fn": 1 - (1 - f1) ** n_h, "n_h": n_h, "f3": f3,
            "within": (min(within), max(within)) if within else None, "card": card,
            "survivors": [c_["label"] for c_ in card if c_["survives"]],
            "peak": max(scan, key=lambda p_: p_[1]), "curve": scan}


# =============================================================================
# F. THE FINAL STAGES: PS+15 SCORED, ITS DARK MATTER UNDER DIRECT DETECTION, GRAVITY
# =============================================================================
def final_budget(crit: Dict[str, Any], thr: Dict[str, Any], higgs: Dict[str, Any], t15b: Dict[str, Any]) -> Dict[str, Any]:
    """F1. PS+15's R1 Higgs mass with every error the sim computes for it, each taken as one sigma:
    (a) the GUT-scale thresholds' spread of M_I, read from the potential's spectrum (Part T15h's 1/6 and 5/6 quantiles,
        R solved there by Part T15g): the larger distance from the threshold-free m_h, since the spectrum also shifts the
        median (Part T7's +-1 box is the fallback when T15h has no viable potential, and is reported alongside);
    (b) the order of the chain's solve: the one-loop M_I against the two-loop one;
    (c) the unknown one-loop matching of lambda at M_I, |delta lambda| <= 1/(16 pi^2) (Part T15g's size, either sign):
        R solved with lambda_SM(M_I) = +-delta, half the difference;
    plus R1's input and theory errors and the measured error. (Before this version F1 moved M_I by a factor 2 only and
    left (c) out, which made its sigma about half of what the sim's own stages compute.)"""
    ps_t = [r_ for r_ in thr["rows"] if r_["label"] == "SO(10) via PS+15"][0]
    ps_h = [r_ for r_ in higgs["rows"] if r_["label"] == "SO(10) via PS+15"][0]
    g15 = t15b["t15g"]
    m_i = ps_t["mu"]
    sol2 = solve_chain(so10_chains()["PS+15"], _float_inputs(), 2)
    sol1 = solve_chain(so10_chains()["PS+15"], _float_inputs(), 1)
    c_ = ps_h["m_h"]
    mh = higgs["m_h"]
    delta = g15["delta"]
    iters, tol = int(num("crit_iterations")), num("crit_tol")

    def r_at(target: float, at: float) -> float:
        return _bracketed_root(lambda m_: lambda_at_scale(crit, m_, at) - target, mh * 9 / 10, mh * 11 / 10, tol, iters)
    tasks = [(sol1["M_I"], None, 3, 3, 4, True)]
    one = _parallel_map(lambda i: _res_solve(crit, tasks[i]), len(tasks))[0]
    m_up, m_dn = _parallel_map(lambda i: r_at((delta, -delta)[i], m_i), 2)
    t7 = g15.get("thresholds")
    pot = g15.get("potential")
    src = pot or t7
    ends = (src["m_h_bound"][0], src["m_h_bound"][-1])
    pos = max(abs(e_ - c_) for e_ in ends)
    order = c_ - one
    match = (m_up - m_dn) / 2
    sig_full = math.sqrt(ps_h["s_in"] ** 2 + ps_h["s_th"] ** 2 + pos ** 2 + order ** 2 + match ** 2
                         + higgs["m_h_err"] ** 2)
    pull = (mh - c_) / sig_full
    return {"M_I": m_i, "M_I_1loop": sol1["M_I"], "M_GUT": sol2["M_GUT"], "m_h": c_, "s_in": ps_h["s_in"],
            "s_th": ps_h["s_th"], "position": pos, "position_src": "T15h" if pot else "T7",
            "position_M_I": (src["M_I"][0], src["M_I"][-1]), "position_m_h": ends,
            "t7_M_I": tuple(t7["M_I"]) if t7 else None, "t7_m_h": tuple(t7["m_h_bound"]) if t7 else None,
            "order": order, "match": match, "delta": delta, "m_h_match": (m_dn, m_up), "g15_M_I": g15["M_I"],
            "g15_m_h": g15["m_h_bound"], "sig": sig_full, "pull": pull, "survives": abs(pull) < num("survival_sigma")}


def _final_setup(crit: Dict[str, Any], m_h: float, m_i: float) -> Dict[str, Any]:
    """R2's set-up (resistance_doublet), for one more set of coupling points."""
    big_mt, _, full = anchored_state(None, m_h, crit["smdr"])
    steps = int(num("crit_steps_per_efold"))
    n_tab, step = int(num("resistance_mh_table")), num("resistance_mh_step")
    masses = [m_h * (1 - k_ * step) for k_ in range(n_tab)]
    table = list(zip(masses, _parallel_map(lambda i: lambda_at_scale(crit, masses[i], m_i), n_tab)))
    v_ew = 1 / math.sqrt(math.sqrt(2) * inp("G_F"))
    return {"big_mt": big_mt, "full": full, "steps": steps, "table": table, "v": v_ew, "m_i": m_i,
            "lam1": m_h ** 2 / (2 * v_ew ** 2), "omega": _comparison("Omega_c_h2")[0],
            "path": _sm_lambda_path(full, big_mt, m_i, steps)}


def _final_point(su: Dict[str, Any], l2: float, l3: float, l4: float) -> Dict[str, Any] | None:
    """R2's per-point routine, line for line (a self-check compares the two), plus the freeze-out's x_f."""
    floor = -math.sqrt(su["lam1"] * l2)
    if l3 / 2 <= floor or (l3 + l4) / 2 <= floor:
        return None
    q_ = 2 * _state_average(inert_quartic_table(l3, l4, 0), range(4)) / (32 * math.pi)
    rl = dm_relic_mass(PS15_DM, su["omega"], q_)
    m_phi = rl["M_GeV"]
    st_m = run_sm(su["full"], su["big_mt"], m_phi, 3, su["steps"])
    st = list(st_m[:4]) + [st_m[6], l2, l3, l4, 0.0]
    with_d, without, ok = inert_pair(st, math.log(m_phi), math.log(su["m_i"]), su["path"])
    d_ = with_d[4] - without[4]
    return {"l2": l2, "l3": l3, "l4": l4, "M": m_phi, "x_f": rl["x_f"], "ok": ok, "dlam": d_,
            "bound": _invert_table(su["table"], -d_) if ok else math.nan}


def final_direct_detection(crit: Dict[str, Any], higgs: Dict[str, Any], dbl: Dict[str, Any],
                           budget: Dict[str, Any], t15b: Dict[str, Any]) -> Dict[str, Any]:
    """F2. R along the strip LZ allows, |lambda_L| <= final_strip_lambda_L, with T15i's conditions: the charged
    partner heavier (tree splitting from lambda_4 plus the radiative one) and not within M/x_f (no co-annihilation the
    relic calculation leaves out); Higgs-portal scattering against LZ 2024; and the neutral splitting (Part T15d).
    The strip has lambda_5 = 0, so H0 and A0 are degenerate at tree level and Z exchange would scatter them on xenon far
    above LZ. PS+15 splits them at second order, Delta m = k126 k10^2 x 2 <H>^2 v_R/(M_I M) (T15d, M_s = M_I); a point
    passes only if some k126 k10^2 inside the couplings' box (|k| <= potential_lambda_max) puts Delta m above xenon's
    inelastic threshold mu v_max^2/2 and below T_f = M/x_f (the freeze-out assumed a degenerate doublet)."""
    mh = higgs["m_h"]
    su = _final_setup(crit, mh, budget["M_I"])
    x = _float_inputs()
    gev = x["e_charge"] * 10 ** 9
    m_nuc = (x["m_p"] + x["m_n"]) / 2 * x["c"] ** 2 / gev
    hbar_c_cm = x["h"] / (2 * math.pi) * x["c"] / gev * 100
    s2 = x["s2_hat_Z"]
    cw = math.sqrt(1 - s2)
    d_rad = 1 / x["alpha_em_inv_MZ"] / s2 * x["M_W"] * (1 - cw) / 2 * (1 + 1 / cw)     # CFS eqs. 8-9 (T15i)

    def s_si(lam_l: float, m_: float) -> float:
        mu = m_ * m_nuc / (m_ + m_nuc)
        return lam_l ** 2 * x["f_N_higgs"] ** 2 * mu ** 2 * m_nuc ** 2 / (math.pi * mh ** 4 * m_ ** 2) * hbar_c_cm ** 2
    lam_max = num("potential_lambda_max")
    n3, edge = int(num("final_strip_l3")), num("final_strip_lambda_L")
    l2_grid = [lam_max / 2 ** k_ for k_ in range(int(num("resistance_l2_halvings")))]
    l3_grid = [lam_max * (2 * k_ / (n3 - 1) - 1) for k_ in range(n3)]
    pts = [(l2, l3, 2 * ll - l3, ll) for l2 in l2_grid for l3 in l3_grid for ll in (-edge, 0, edge)]
    res = _parallel_map(lambda i: _final_point(su, *pts[i][:3]), len(pts))
    count = {"unbounded at its mass": 0, "unbounded or non-perturbative before M_I": 0, "charged state not heavier": 0,
             "splitting >= M/x_f": 0, "neutral splitting out of reach": 0, "above LZ": 0}
    sp_ = t15b["t15d"]["splitting"]
    unit_m = sp_["delta_at_unit_GeV"] * sp_["M_eta"]       # Delta m x M at k126 k10^2 = 1 (T15d's working point M_I)
    m_xe = x["A_r_Xe"] * x["u_kg"] * x["c"] ** 2 / gev
    v_max = (x["v_esc_km_s"] + x["v_earth_km_s"]) * 1000 / x["c"]
    k_box = lam_max ** 3

    def neutral(m_: float, x_f: float) -> Tuple[float, float]:
        """The k126 k10^2 range that splits H0 from A0 past xenon's threshold and below T_f, at mass m_."""
        unit = unit_m / m_
        return m_ * m_xe / (m_ + m_xe) * v_max ** 2 / 2 / unit, m_ / x_f / unit
    passing = []
    for (l2, l3, l4, ll), r_ in zip(pts, res):
        if r_ is None:
            count["unbounded at its mass"] += 1
            continue
        if not r_["ok"]:
            count["unbounded or non-perturbative before M_I"] += 1
            continue
        m2c = r_["M"] ** 2 - l4 * su["v"] ** 2 / 2
        delta = (math.sqrt(m2c) - r_["M"] + d_rad) if m2c > 0 else -1
        if delta <= 0:
            count["charged state not heavier"] += 1
            continue
        if delta >= r_["M"] / r_["x_f"]:
            count["splitting >= M/x_f"] += 1
            continue
        k_lo, k_hi = neutral(r_["M"], r_["x_f"])
        if not k_lo < min(k_hi, k_box):
            count["neutral splitting out of reach"] += 1
            continue
        sv = s_si(ll, r_["M"])
        if sv >= lz_limit(r_["M"]):
            count["above LZ"] += 1
            continue
        passing.append(dict(r_, lam_l=ll, delta=delta, sigma_SI=sv, k_lo=k_lo, k_hi=k_hi))
    fin = [p_ for p_ in passing if math.isfinite(p_["bound"])]
    sig = budget["sig"]
    out = {"n": len(pts), "count": count, "n_pass": len(passing), "n_low": len(passing) - len(fin), "sig": sig,
           "l2_grid": l2_grid, "n3": n3, "edge": edge, "k_box": k_box,
           "k_needed": ((min(p_["k_lo"] for p_ in passing), max(p_["k_lo"] for p_ in passing)) if passing else None),
           "k_ceiling": (min(p_["k_hi"] for p_ in passing) if passing else None)}
    # check: at T15d's own mass and x_f the per-point routine gives T15d's k126 k10^2 floor (same formula, rescaled)
    k_ref = neutral(sp_["M_eta"], sp_["M_eta"] / sp_["delta_max_GeV"])
    out["k_dev"] = max(abs(k_ref[0] / sp_["k_product_min"] - 1), abs(k_ref[1] / sp_["k_product_max"] - 1))
    if fin:
        lo, hi = min(p_["bound"] for p_ in fin), max(p_["bound"] for p_ in fin)
        pull = 0.0 if lo <= mh <= hi else (mh - (hi if mh > hi else lo)) / sig
        out.update(band=(lo, hi), pull=pull, survives=abs(pull) < num("survival_sigma"))
    else:
        out.update(band=None, pull=math.inf, survives=False)
    groups = {}
    for k_, w_ in (("3 sigma", num("survival_sigma")), ("1 sigma", 1)):
        g_ = [p_ for p_ in fin if abs(p_["bound"] - mh) < w_ * sig]
        rng = lambda key: (min(p_[key] for p_ in g_), max(p_[key] for p_ in g_))
        groups[k_] = ({"n": len(g_), "M": rng("M"), "l2": rng("l2"), "l3": rng("l3"), "delta": rng("delta"),
                       "m_h": rng("bound")} if g_ else {"n": 0})
    out["groups"] = groups
    lit_ = LITERATURE["inert_doublet_loop_dd"]["value"]
    loop_max = float(lit_["sigma_SI_loop_max_pb"]) * float(lit_["pb_in_cm2"])
    if groups["1 sigma"]["n"]:
        out["loop_margin"] = [lz_limit(m_) / loop_max for m_ in groups["1 sigma"]["M"]]
    out["loop_max"] = loop_max
    # checks: the rebuilt routine against R2's own rows; the LZ points; the strip's premise
    by = {(round(r_["l2"], 6), round(r_["l3"], 6), round(r_["l4"], 6)): r_ for r_ in dbl["rows"]}
    dev, found = 0.0, 0
    for r_ in [r_ for r_ in dbl["rows"] if r_["ok"]][:: max(1, dbl["n_ok"] // 5)][:5]:
        mine = _final_point(su, r_["l2"], r_["l3"], r_["l4"])
        ref = by[(round(r_["l2"], 6), round(r_["l3"], 6), round(r_["l4"], 6))]
        found += 1
        dev = max(dev, abs(mine["dlam"] - ref["dlam"]) / abs(ref["dlam"]))
    out["routine_dev"], out["routine_n"] = dev, found
    out["lz_dev"] = max(abs(lz_limit(k_) / _comparison(f"sigma_SI_LZ_{k_}")[0] - 1) for k_ in (508, 1008, 2000))
    caps = [math.sqrt(lz_limit(m_) / s_si(1, m_)) for m_ in sorted({p_["M"] for p_ in passing})]
    out["caps"] = (caps[0], caps[-1]) if caps else None
    out["caps_rise"] = all(b_ >= a_ for a_, b_ in zip(caps, caps[1:]))
    return out


def final_gravity(planck: Dict[str, Any], budget: Dict[str, Any]) -> Dict[str, Any]:
    """F3. Induced gravity's stiffness from PS+15's heavy vectors (weight -4 each): the 24 of SO(10)/PS at M_GUT and
    the 9 of PS/SM at M_I, with the generous log ln(M_P^2/m^2), against 12 pi M_P^2 / 2 (theory/induced_gravity.py)."""
    m_p = planck["E_P_GeV"]
    n_so10, n_ps, n_sm = 45, 15 + 3 + 3, 8 + 3 + 1                    # adjoint dimensions
    n_g, n_i = n_so10 - n_ps, n_ps - n_sm
    need = 12 * math.pi * m_p ** 2 / 2
    supply = 4 * (n_g * budget["M_GUT"] ** 2 * math.log(m_p ** 2 / budget["M_GUT"] ** 2)
                  + n_i * budget["M_I"] ** 2 * math.log(m_p ** 2 / budget["M_I"] ** 2)) / 2
    return {"n_gut": n_g, "n_i": n_i, "need": need, "supply": supply, "ratio": supply / need}


def predictions(res: Dict[str, Any]) -> List[Dict[str, str]]:
    """What R fixes, hypothesis by hypothesis: one number each (m_h), and what it would need to say more."""
    h, d = res["resistance_higgs"], res["resistance_doublet"]
    out = []
    for r_ in h["rows"]:
        out.append({"quantity": f"m_h, {r_['label']}",
                    "value": f"{r_['m_h']:.2f} +/- {r_['s_in']:.2f} (inputs) +/- {r_['s_th']:.2f} (theory) GeV",
                    "fixed_by": f"lambda = 0 at {r_['kind']} = {r_['mu']:.3e} GeV"})
    out.append({"quantity": "m_h, SO(10) via PS+15 with its dark-matter doublet",
                "value": f"<= {d['ceiling']:.2f} GeV (a ceiling: the doublet's couplings are free)",
                "fixed_by": f"lambda_1 = 0 at M_I over {d['n_ok']} allowed coupling points"})
    b_, dd = res["final_budget"], res["final_direct_detection"]
    out.append({"quantity": "m_h, SO(10) via PS+15, full error budget (F1)",
                "value": f"{b_['m_h']:.2f} +/- {b_['sig']:.2f} GeV",
                "fixed_by": "R1's errors plus the threshold's position (the potential's GUT spectrum), the order of its "
                            "solve and the one-loop matching at M_I"})
    g1 = dd["groups"]["1 sigma"]
    if g1["n"]:
        out.append({"quantity": "the dark-matter doublet the measured m_h selects (F2, within 1 sigma)",
                    "value": f"M = {g1['M'][0]:.0f}-{g1['M'][1]:.0f} GeV, charged partner {g1['delta'][0]:.2f}-"
                             f"{g1['delta'][1]:.2f} GeV heavier, lambda_2 {g1['l2'][0]:g}-{g1['l2'][1]:g}, lambda_3 "
                             f"{g1['l3'][0]:+.3f} to {g1['l3'][1]:+.3f}",
                    "fixed_by": "R at M_I with every limit on the doublet, LZ 2024 and the neutral splitting included"})
    return out


def self_checks_resistance(res: Dict[str, Any], steps: int) -> List[Tuple[str, bool, str]]:
    """The checks of so10_flavour that validate a routine these stages use, and the resistance stages' own."""
    tol, tol_l = num("check_rel_tol"), num("check_lit_tol")
    checks: List[Tuple[str, bool, str]] = []

    def add(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))
    crit, h, d, sc = res["criticality"], res["resistance_higgs"], res["resistance_doublet"], res["resistance_scan"]
    b0, b1 = qcd_beta(5)
    add("QCD beta coefficients from Casimirs: b0(nf=5) = 23/3, b1(nf=5) = 116/3", b0 == Fr(23, 3) and b1 == Fr(116, 3),
        f"b0 = {b0}, b1 = {b1}")
    bsm = sm_gauge_b()
    add("SM gauge b_i from field content = (41/10, -19/6, -7)", bsm == (Fr(41, 10), Fr(-19, 6), Fr(-7)),
        f"b = {tuple(str(b) for b in bsm)}")
    bd = dm_candidate_running(PS15_DM)[0]
    add("The inert doublet adds (1/10, 1/6, 0) to the SM's b_i (a complex scalar doublet, hypercharge 1/2)",
        tuple(a_ - b_ for a_, b_ in zip(bd, bsm)) == (Fr(1, 10), Fr(1, 6), Fr(0)), f"b = {tuple(str(b) for b in bd)}")
    bz = crit["buttazzo"]
    add("Three-loop RGEs: Buttazzo et al.'s couplings at M_t reproduce their Planck-scale values (two loops must miss)",
        bz["dev_3L"] < tol_l < bz["dev_2L"], f"max dev {bz['dev_3L']:.1e} at 3 loops, {bz['dev_2L']:.1e} at 2")
    sm_ = crit["smdr"]
    add("This script's own matching = SMDR's at its reference point, within Buttazzo et al.'s theory errors",
        abs(sm_["lambda"]) < bz["lambda_th"] and abs(sm_["y_t"]) < bz["yt_th"], f"lambda {sm_['lambda']:+.1e}, y_t {sm_['y_t']:+.1e}")
    mp_row = [r_ for r_ in h["rows"] if r_["kind"] == "M_P"][0]
    add("R at M_P is Part L's criticality: the same Higgs mass", abs(mp_row["m_h"] / crit["central"]["m_h"] - 1) < tol_l,
        f"{mp_row['m_h']:.4f} against {crit['central']['m_h']:.4f} GeV")
    add("R1: every SO(10) chain's two-loop solve is consistent (M_Z < M_I < M_GUT < M_P)", res["resistance_thresholds"]["consistent"])
    ps = [r_ for r_ in h["rows"] if r_["label"] == "SO(10) via PS+15"][0]
    add("R2: the tabulated lambda_SM(M_I), inverted at zero, gives R1's PS+15 Higgs mass (two independent routes)",
        abs(d["bound_no_doublet"] / ps["m_h"] - 1) < tol_l, f"{d['bound_no_doublet']:.3f} against {ps['m_h']:.3f} GeV")
    add("R2: the doublet's one-loop engine without the doublet follows the repository's one-loop SM running to M_I"
        " (gauge, top and the Higgs quartic)", max(d["engine_dev"], d["engine_lam"]) < num("resistance_engine_tol"),
        f"couplings {d['engine_dev']:.1e}, lambda {d['engine_lam']:.1e} of lambda(M_t)")
    add("R2: the tabulated three-loop lambda_SM path the boundedness test uses meets R's own table at M_I",
        d["path_dev"] < num("resistance_engine_tol"), f"{d['path_dev']:.1e} of lambda(M_t)")
    add("R2: the doublet only raises lambda_1(M_I), so R gives a ceiling", d["n_ok"] > 0 and d["dlam_range"][0] > 0,
        f"shift {d['dlam_range'][0]:+.4f} to {d['dlam_range'][1]:+.4f}" if d["dlam_range"] else "no allowed point")
    curve = [m_ for _, m_ in sc["curve"]]
    top = curve.index(max(curve))
    add("R3: m_h(lambda(mu) = 0) rises monotonically from M_t to the SM's turnover",
        all(b_ > a_ for a_, b_ in zip(curve[:top + 1], curve[1:top + 1])), f"peak {max(curve):.2f} GeV")
    add("R3: the look-elsewhere fractions lie in [0, 1] and grow with the band", 0 <= sc["f1"] <= sc["f3"] <= 1,
        f"{sc['f1']:.4f} <= {sc['f3']:.3f}")
    xn = _float_inputs()
    worst_p = 0.0
    for o in NU_ORDERINGS:
        q_ = nu_params(xn, o)
        back_ = pmns_angles(pmns(q_["s12sq"], q_["s13sq"], q_["s23sq"], q_["delta"]))
        worst_p = max(worst_p, *(abs(back_[k] / q_[k] - 1) for k in ("s12sq", "s13sq", "s23sq", "delta")))
    add("PMNS matrix: angles and delta recovered exactly from the matrix built from them", worst_p < tol, f"max rel dev {worst_p:.1e}")
    b_, dd = res["final_budget"], res["final_direct_detection"]
    add("F1: the spectrum's low and high M_I bracket R's Higgs mass (the curve rises below its peak), and lambda(M_I) = "
        "-delta, +delta bracket it too",
        b_["position_m_h"][0] < b_["m_h"] < b_["position_m_h"][1] and b_["m_h_match"][0] < b_["m_h"] < b_["m_h_match"][1],
        f"{b_['position_m_h'][0]:.2f} < {b_['m_h']:.2f} < {b_['position_m_h'][1]:.2f}; {b_['m_h_match'][0]:.2f} < "
        f"{b_['m_h']:.2f} < {b_['m_h_match'][1]:.2f} GeV")
    add("F1: T15g's working point is R1's PS+15 threshold, and its lambda_SM(M_I) = 0 mass is R1's (two routes)",
        abs(b_["g15_M_I"] / b_["M_I"] - 1) < tol and abs(b_["g15_m_h"] / b_["m_h"] - 1) < tol_l,
        f"M_I {b_['g15_M_I']:.4e} against {b_['M_I']:.4e} GeV; m_h {b_['g15_m_h']:.3f} against {b_['m_h']:.3f} GeV")
    add("F2: the per-point neutral-splitting window at T15d's mass and x_f is T15d's k126 k10^2 window", dd["k_dev"] < tol,
        f"max rel dev {dd['k_dev']:.1e}")
    add("F2: the rebuilt per-point routine reproduces R2's lambda_1 shift", dd["routine_n"] >= 3 and dd["routine_dev"] < tol,
        f"{dd['routine_n']} points, max rel dev {dd['routine_dev']:.1e}")
    add("F2: the LZ interpolation returns the three published limits", dd["lz_dev"] < tol, f"max rel dev {dd['lz_dev']:.1e}")
    add("F2: every strip point passing the other conditions passes LZ (the strip's premise)",
        dd["count"]["above LZ"] == 0, f"{dd['count']['above LZ']} above LZ")
    add("F2: LZ's cap on |lambda_L| rises with the doublet's mass", dd["caps_rise"] and dd["caps"] is not None,
        f"{dd['caps'][0]:.4f} to {dd['caps'][1]:.4f}" if dd["caps"] else "no point")
    return checks



def report_resistance(res: Dict[str, Any]) -> str:
    out: List[str] = []
    w = out.append
    bar = "=" * 78
    h, d, sc, crit = res["resistance_higgs"], res["resistance_doublet"], res["resistance_scan"], res["criticality"]
    mh, mh_err = h["m_h"], h["m_h_err"]
    s3 = num("survival_sigma")
    w(bar)
    w(f"STUR Physics Lab, {VERSION}: nothing tuned, nothing fitted")
    w(bar)
    w(f"Inputs: {len(INPUTS)} measured or defined constants (INPUTS). Comparisons: {len(COMPARISONS)} measured results,"
      " never used in a calculation.")
    for name, val in res["changed_inputs"].items():
        w(f"  CHANGED INPUT (--set): {name} = {val} instead of {INPUTS[name]['value']}; every stage it reaches is recalculated")
    w(_wrap("The principle R: at the scale where a hypothesis's particle content changes, the Higgs vacuum sits exactly on "
            "the edge of stability, lambda_low(threshold) = 0. It is the boundary of the vacuum condition (Part T15g) taken "
            "as an equality, and at the Planck mass it is Part L's criticality. It adds no free number and predicts one "
            f"per hypothesis, the Higgs mass, measured at {mh:.2f} +/- {mh_err:.2f} GeV.", 0))
    w("")
    b_, dd, gr = res["final_budget"], res["final_direct_detection"], res["final_gravity"]
    mp_row = [r_ for r_ in h["rows"] if r_["kind"] == "M_P"][0]
    w("THE RESULT")
    w("-" * 78)
    w(_wrap(f"Survives. At PS+15's threshold, M_I = {b_['M_I']:.2e} GeV, R gives m_h = {b_['m_h']:.2f} +/- {b_['sig']:.2f} GeV "
            f"against the measured {mh:.2f}: {b_['pull']:+.2f} sigma (F1). The same condition at the Planck mass gives "
            f"{mp_row['m_h']:.2f} GeV, {mp_row['pull_th']:+.1f} sigma, like every published Planck-scale condition.", 2))
    if dd["band"]:
        g1, g3 = dd["groups"]["1 sigma"], dd["groups"]["3 sigma"]
        w(_wrap(f"With its dark matter, under direct detection: {dd['n_pass']} of {dd['n']} points on LZ 2024's strip pass "
                f"every limit and none fails LZ, the neutral splitting included (it needs k126 k10^2 >= "
                f"{dd['k_needed'][1]:.0e}, a coupling product the theory allows but does not fix); R's Higgs band there is "
                f"{dd['band'][0]:.2f}-{dd['band'][1]:.2f} GeV, {dd['pull']:+.2f} sigma from the measured mass (F2).", 2))
        if g1["n"]:
            w(_wrap(f"What it predicts: {g3['n']} of {dd['n_pass']} allowed points land within 3 sigma. Within 1 sigma the "
                    f"dark-matter particle weighs {g1['M'][0]:.0f}-{g1['M'][1]:.0f} GeV, near the light end of what its "
                    f"abundance allows, with a charged partner {g1['delta'][0]:.1f}-{g1['delta'][1]:.1f} GeV heavier and small "
                    "couplings to the Higgs: the simplest version of this dark matter, interacting almost only through the "
                    "weak force.", 2))
            w(_wrap(f"Testable: its scattering is then loop-level, at most {dd['loop_max']:.0e} cm^2, "
                    f"{min(dd['loop_margin']):.1f}-{max(dd['loop_margin']):.1f}x below LZ 2024 at those masses; the "
                    "few-GeV charged partner leaves a disappearing track at colliders.", 2))
    w(_wrap(f"Not yet significant: a random threshold does as well with probability {sc['f1']:.3f}, the best of "
            f"{sc['n_h']} with {sc['fn']:.3f} (R3). Gravity is not explained: PS+15's heavy vectors supply {gr['ratio']:.1e} of "
            "what induced gravity needs (F3).", 2))
    w("")
    w("R1. EACH HYPOTHESIS'S THRESHOLD -> ITS HIGGS MASS")
    w("-" * 78)
    w("  Hypothesis                   threshold  scale (GeV)   m_h (GeV)  inputs  theory   pull (inputs / + theory)")
    for r_ in h["rows"]:
        w(f"  {r_['label']:<28} {r_['kind']:<5} {r_['mu']:>13.3e}  {r_['m_h']:>10.2f}  {r_['s_in']:>6.2f}  {r_['s_th']:>6.2f}"
          f"   {r_['pull_in']:+6.1f} / {r_['pull_th']:+5.1f}")
    w("  Input errors, per input (GeV; alpha_s moves the Higgs and the threshold together):")
    for r_ in h["rows"]:
        w(_wrap(f"{r_['label']}: " + ", ".join(f"{k_} {v_:+.2f}" for k_, v_ in r_["d_in"].items()), 4, 100))
    w("  Theory errors, the last order of each ingredient (GeV):")
    for r_ in h["rows"]:
        w(_wrap(f"{r_['label']}: " + ", ".join(f"{k_} {v_:+.2f}" for k_, v_ in r_["th"].items()), 4, 100))
    ms = [r_ for r_ in h["rows"] if r_["kind"] == "M_S"][0]
    w(_wrap("In the MSSM the quartic at M_S is fixed by the gauge couplings: lambda_SM(M_S) = (g^2 + g'^2)/4 cos^2 2beta "
            "plus the stop threshold, which vanishes only at tan beta = 1 with X_t = 0 or X_t^2 = 12 M_S^2, so R is an "
            f"extra condition there; M_S's own error enters through dm_h/dln mu = {ms['slope']:.2f} GeV per e-fold.", 2))
    w("")
    w("R2. THE SURVIVOR'S DARK MATTER: PS+15 WITH THE INERT DOUBLET")
    w("-" * 78)
    w(f"  At M_I = {d['M_I']:.3e} GeV the measured m_h needs lambda_SM(M_I) = {d['lambda_SM_MI']:+.5f}; without the doublet R"
      f" gives m_h = {d['bound_no_doublet']:.2f} GeV.")
    w(_wrap(f"The doublet (mass from its freeze-out at each coupling point) runs with the Higgs from its mass to M_I. Of "
            f"{d['n']} grid points (lambda_2 = {', '.join(f'{v_:g}' for v_ in sorted({r_['l2'] for r_ in d['rows']}))}; "
            f"lambda_3, lambda_4 over the box; lambda_5 = 0), {d['n_tried']} are bounded below at the doublet's mass and "
            f"{d['n_ok']} stay bounded below and perturbative to M_I (lambda_1 taken as lambda_SM at three loops plus the "
            f"doublet's shift; the one-loop flow's own lambda_1 reaches M_I at {d['lambda_1loop_MI']:+.5f} without the doublet "
            "and would drop every doublet with a smaller shift).", 2))
    if d["dlam_range"]:
        b_ = d["best"]
        w(_wrap(f"Over those the doublet shifts lambda_1(M_I) by {d['dlam_range'][0]:+.4f} to {d['dlam_range'][1]:+.4f}, "
                "always upward (its quartics enter beta_lambda_1 squared, and its gauge loops drive lambda_3 up even from "
                f"zero). R then gives m_h <= {d['ceiling']:.2f} GeV (the smallest shift, at lambda_2 = {b_['l2']:g}, "
                f"lambda_3 = {b_['l3']:g}, lambda_4 = {b_['l4']:g}, M = {b_['M']:.0f} GeV), against the measured {mh:.2f}: "
                f"{(mh - d['ceiling']) / ([r_ for r_ in h['rows'] if r_['label'] == 'SO(10) via PS+15'][0]['sig_in']):+.1f} "
                "sigma above the ceiling.", 2))
    w("")
    w("R3. LOOK-ELSEWHERE: HOW OFTEN DOES A RANDOM THRESHOLD DO AS WELL?")
    w("-" * 78)
    w("  The curve R draws, m_h from lambda(mu) = 0 (log10 mu: m_h in GeV):")
    line = []
    for t_, m_ in sc["curve"]:
        line.append(f"{t_ / math.log(10):5.2f}: {m_:6.2f}")
        if len(line) == 4:
            w("    " + "   ".join(line))
            line = []
    if line:
        w("    " + "   ".join(line))
    w(_wrap(f"Best hypothesis: {sc['best']}, |m_h - measured| = {sc['band']:.2f} GeV. A threshold drawn uniformly in ln mu "
            f"over [M_t, M_P] does as well with probability {sc['f1']:.3f}; the best of {sc['n_h']} such draws (as many as "
            f"hypotheses tested) with probability {sc['fn']:.2f}.", 2))
    if sc["within"]:
        w(_wrap(f"Within {s3:.0f} sigma of the measured mass the curve spans mu = {sc['within'][0]:.1e} to "
                f"{sc['within'][1]:.1e} GeV, {100 * sc['f3']:.0f}% of the ln mu range: the SM's lambda is so flat above about "
                f"1e10 GeV (the curve peaks at {sc['peak'][1]:.2f} GeV) that R at any high threshold lands within a few GeV.", 2))
    w("")
    w("R4. R AS A ROW OF THE SCORECARD")
    w("-" * 78)
    w(f"  Each hypothesis against R ({s3:.0f} sigma; PS+15 with its doublet) and its other failures (Part U of the SO(10) sim):")
    for c_ in sc["card"]:
        w(f"    {c_['label']:<28} R: {c_['R']:<24} ({c_['pull']:+5.1f} sigma)   other fails: "
          f"{', '.join(c_['others']) if c_['others'] else 'none'}")
    surv = sc["survivors"]
    w(_wrap("RESULT: " + (f"{', '.join(surv)} passes R and every other condition: R turns its Higgs row into a prediction."
                          if surv else
                          "no hypothesis passes R and every other condition. The chains R accepts fail elsewhere; PS+15, the "
                          "one that fails nothing else, fails R once its dark-matter doublet runs. Without the doublet "
                          f"PS+15 would meet R to {abs([r_ for r_ in h['rows'] if r_['label'] == 'SO(10) via PS+15'][0]['m_h'] - mh):.2f}"
                          " GeV, but it would then have no dark matter (the sim's Parts V2 and AA3)."), 2))
    w(_wrap("R fixes one continuous number per hypothesis and nothing else; the exact walls (anomaly cancellation: the "
            "hypercharges, charge quantization, sin^2 theta_W = 3/8) are the ones the main script already calculates.", 2))
    w("")
    b_ = res["final_budget"]                           # (b_ above is R2's best point)
    w("F1. PS+15'S FULL ERROR BUDGET")
    w("-" * 78)
    src_txt = ("the potential's GUT spectrum (Part T15h, 1/6 and 5/6 of the viable potentials)" if b_["position_src"] == "T15h"
               else "Part T7's threshold box")
    w(_wrap(f"R1's PS+15 row: m_h = {b_['m_h']:.2f} GeV, inputs {b_['s_in']:.2f}, theory {b_['s_th']:.2f}. The threshold's "
            f"position: {src_txt} puts M_I at {b_['position_M_I'][0]:.1e}-{b_['position_M_I'][1]:.1e} GeV and R at "
            f"{b_['position_m_h'][0]:.2f}-{b_['position_m_h'][1]:.2f} GeV, {b_['position']:.2f} at the farther end"
            + (f" (T7's box, {b_['t7_M_I'][0]:.1e}-{b_['t7_M_I'][1]:.1e} GeV, would give {b_['t7_m_h'][0]:.2f}-"
               f"{b_['t7_m_h'][1]:.2f})" if b_["t7_M_I"] and b_["position_src"] == "T15h" else "")
            + f". The order of its solve: the one-loop M_I = {b_['M_I_1loop']:.2e} GeV moves it by {b_['order']:+.2f}. "
            f"The matching at M_I: an unknown one-loop threshold |delta lambda| <= 1/16 pi^2 = {b_['delta']:.4f} (T15g) "
            f"gives {b_['m_h_match'][0]:.2f}-{b_['m_h_match'][1]:.2f} GeV ({b_['match']:.2f}). Each taken as one sigma: total "
            f"{b_['sig']:.2f} GeV with the measured error, pull {b_['pull']:+.2f} -> "
            f"{'SURVIVES' if b_['survives'] else 'EXCLUDED'} ({s3:.0f} sigma).", 2))
    w("")
    w("F2. THE DARK MATTER UNDER DIRECT DETECTION")
    w("-" * 78)
    w(_wrap(f"The strip: lambda_2 in {{{', '.join(f'{v_:g}' for v_ in dd['l2_grid'])}}}, lambda_3 over {dd['n3']} points in "
            f"the box, lambda_L in {{-{dd['edge']:g}, 0, +{dd['edge']:g}}}, lambda_4 = 2 lambda_L - lambda_3; {dd['n']} points. "
            + "; ".join(f"{k_} {v_}" for k_, v_ in dd["count"].items()) + f"; passing every condition {dd['n_pass']}.", 2))
    if dd["k_needed"]:
        w(_wrap("The neutral splitting (lambda_5 = 0 leaves H0 and A0 degenerate at tree level; Z exchange would then scatter "
                "far above LZ): PS+15 splits them at second order (T15d), and every passing point needs k126 k10^2 >= "
                f"{dd['k_needed'][0]:.1e}-{dd['k_needed'][1]:.1e} (at most {dd['k_ceiling']:.1e} to stay below T_f), inside "
                f"the couplings' box ({dd['k_box']:g}). The couplings are not computed: this is an assumption the theory can "
                "meet, not a prediction.", 2))
    if dd["band"]:
        w(_wrap(f"R's m_h over them: {dd['band'][0]:.2f}-{dd['band'][1]:.2f} GeV"
                + (f" ({dd['n_low']} more far lower)" if dd["n_low"] else "")
                + f"; pull {dd['pull']:+.2f} with F1's sigma -> {'SURVIVES' if dd['survives'] else 'EXCLUDED'}.", 2))
    for k_ in ("3 sigma", "1 sigma"):
        g_ = dd["groups"][k_]
        if g_["n"]:
            w(_wrap(f"Within {k_}: {g_['n']} points; M = {g_['M'][0]:.0f}-{g_['M'][1]:.0f} GeV, lambda_2 {g_['l2'][0]:g}-"
                    f"{g_['l2'][1]:g}, lambda_3 {g_['l3'][0]:+.3f} to {g_['l3'][1]:+.3f}, charged splitting "
                    f"{g_['delta'][0]:.2f}-{g_['delta'][1]:.2f} GeV, R's m_h {g_['m_h'][0]:.2f}-{g_['m_h'][1]:.2f} GeV.", 2))
    w("")
    w("F3. GRAVITY")
    w("-" * 78)
    w(_wrap(f"PS+15's heavy vectors ({gr['n_gut']} at M_GUT = {b_['M_GUT']:.2e} GeV, {gr['n_i']} at M_I) give induced gravity "
            f"a stiffness of {gr['supply']:.2e} GeV^2 against the {gr['need']:.2e} needed: {gr['ratio']:.1e}. Gravity needs "
            "something else.", 2))
    w("")
    w("PREDICTIONS")
    w("-" * 78)
    for p_ in res["predictions"]:
        w(f"  {p_['quantity']}: {p_['value']}")
        w(_wrap(f"fixed by: {p_['fixed_by']}", 6, 100))
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    for n, ok, dt in res["checks"]:
        w(_wrap(f"[{'PASS' if ok else 'FAIL'}] {n}" + (f" ({dt})" if dt else ""), 2, 100))
    n_ok = sum(1 for _, ok, _ in res["checks"] if ok)
    w(bar)
    w(f"  {n_ok}/{len(res['checks'])} checks pass")
    w(bar)
    return "\n".join(out)



def run(prec: int | None = None) -> Dict[str, Any]:
    """The unified sim's stages (PS+15, every condition), then the resistance and final stages on the same run."""
    res = run_unified(prec)
    steps = int(NUMERICS["rg_steps_per_efold"])
    checks_u = res.pop("checks")
    planck, crit = res["planck"], res["criticality"]
    unif = _stage("gauge_unification", alpha_from_unification)
    thr = _stage("resistance_thresholds", lambda: resistance_thresholds(planck, unif))
    higgs = _stage("resistance_higgs", lambda: resistance_higgs(crit, thr, planck))
    dbl = _stage("resistance_doublet", lambda: resistance_doublet(crit, higgs, thr))
    scan = _stage("resistance_scan", lambda: resistance_scan(higgs, dbl))
    budget = _stage("final_budget", lambda: final_budget(crit, thr, higgs, res["so10_ps15_scan"]))
    dd = _stage("final_direct_detection", lambda: final_direct_detection(crit, higgs, dbl, budget, res["so10_ps15_scan"]))
    grav = _stage("final_gravity", lambda: final_gravity(planck, budget))
    res.update({"gauge_unification": unif, "resistance_thresholds": thr, "resistance_higgs": higgs,
                "resistance_doublet": dbl, "resistance_scan": scan, "final_budget": budget,
                "final_direct_detection": dd, "final_gravity": grav})
    res["predictions"] = predictions(res)
    _TRACE["stage"] = "self_checks"
    # run_unified opened the self-checks stage before the stages above ran: move it to the end of the run order
    _TRACE["inputs"]["self_checks"] = _TRACE["inputs"].pop("self_checks", set())
    seen = {n for n, _, _ in checks_u}
    checks = checks_u + [c_ for c_ in self_checks_resistance(res, steps) if c_[0] not in seen]
    # the unified sim's graph check ran before the resistance and final stages existed: redo it on the whole run
    _TRACE["stage"] = None
    lin = model_lineage()
    graph = "Model graph: every stage registered, acyclic, and run in dependency order"
    checks = [(graph, lin["registered"] and lin["acyclic"] and lin["in_order"],
               f"{len(lin['order'])} stages, {sum(len(u) for u in lin['uses'].values())} edges")
              if c_[0] == graph else c_ for c_ in checks]
    res["lineage"] = lin
    res["checks"] = checks
    return res


def report(res: Dict[str, Any]) -> str:
    """The result first (the principle, PS+15 scored, its dark matter, gravity), then the complete hypothesis's every
    condition and every self-check (the unified sim's report)."""
    first = report_resistance(res).split("\n")
    first = first[:first.index("SELF-CHECKS")]
    while first and not first[-1].strip():
        first.pop()
    second = report_unified(res).split("\n")[4:]
    bar = "=" * 78
    return "\n".join(first + ["", bar, "PART II. THE COMPLETE HYPOTHESIS: EVERY CONDITION (the unified sim's stages)", bar]
                     + second)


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
    keep = {k: v for k, v in res.items() if k not in ("flavour", "lineage", "criticality", "gauge_unification")}
    keep["checks"] = [{"name": n, "pass": ok, "detail": d} for n, ok, d in res["checks"]]
    return conv({"version": VERSION, "inputs": INPUTS, "comparisons": COMPARISONS, "numerics": NUMERICS,
                 "model": {"stages": STAGES}, **keep})


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=f"STUR Physics Lab {VERSION}")
    ap.add_argument("--precision", type=int, default=None, help="Decimal digits for the cosmology")
    ap.add_argument("--json-out", type=str, default=None, help="write every number to this JSON file")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="change one measured input (repeatable); the whole model is recalculated")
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
