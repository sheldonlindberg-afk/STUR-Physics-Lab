#!/usr/bin/env python3
"""
STUR Physics Lab: the split sim. The resistance principle where it does predict: split supersymmetry inside SU(5).

  R.  At the scale where a hypothesis's particle content changes, the Higgs quartic of the theory below vanishes
      (resistance/resistance_principle.py). In split supersymmetry the Higgs's first threshold is M_S, where the
      sfermions and the second Higgs doublet sit, and the matching there is lambda(M_S) = (g^2 + g'^2) cos^2(2 beta)/8.
      R sets it to zero: tan(beta) = 1, and M_S where the running lambda crosses zero.

The light states are fixed by physics, not chosen: the Higgsinos (and the bino) at the dark-matter mass, from freeze-out
at the measured Omega_c h^2 (Part AA3); the wino with them (S1), or free above them (S3); the gluino from gauge
unification (two conditions, SU(5) vectors with their MS-bar constants, the colour-triplet Higgs at M_HC = k M_GUT).
Below M_S the light states run with lambda: their gauge terms, and the gaugino Yukawas the MSSM's gauge interactions
leave behind, matched at M_S (Part T17's 6t17b; every coefficient derived by tools/review_split_susy_betas.py from the
general Machacek-Vaughn formulas).

  S1. The gluino mass with the wino at the Higgsino mass and M_HC = M_GUT, with its input errors (M_t, alpha_s, the
      dark-matter mass) and its theory error (R's matching scale from M_S/2 to 2 M_S).
  S2. The colour-triplet Higgs mass is not fixed: the gluino as a function of k = M_HC/M_GUT, each point against
      p -> K+ nubar (dimension five) and the LHC.
  S3. The wino's mass, untied from the Higgsinos: the gluino as a function of it, each point against p -> e+ pi0
      (dimension six).
  S4. The band, and what stays fixed whatever the two free masses are.

THE SAME ROUTINES. Every routine and table below the marker is copied unchanged from sims/so10_flavour.py by
tools/build_split.py, and tests/test_split.py fails if any copy differs. Only the split stages, the self-checks and the
report are written here.

One self-contained script. Python 3.8+, standard library only.

THE RULE: NOTHING IN THIS FILE IS TUNED OR FITTED.
  * Every measured number is in INPUTS, with its uncertainty and its source.
  * Every measured number used only to judge the results is in COMPARISONS. Those never enter a calculation.
  * Every numerical-method setting is in NUMERICS; published coefficients are in LITERATURE, each with a self-check.
  * Assumed, and stated: the grids of the two free masses (SPLIT_K, SPLIT_WINO) and the theory-error proxy (SPLIT_KAPPA).
  tests/test_split.py enforces the rule as tests/test_sims.py does for the sims.
"""
from __future__ import annotations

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

VERSION = "split v1 (the resistance principle in split supersymmetry; routines from sims/so10_flavour.py)"

# @@SHARED@@

# =============================================================================
# S. THE SPLIT STAGES
# =============================================================================
STAGES: Dict[str, Dict[str, Any]] = {
    "planck_units": {"part": "H1", "level": "exact", "assumes": "none"},
    "split_dm": {"part": "S1", "level": "conditional",
                 "assumes": "the Higgsinos are the dark matter: tree-level freeze-out of a Dirac doublet (Part AA3)"},
    "split_central": {"part": "S1", "level": "conditional",
                      "assumes": "R at M_S (tan beta = 1); the wino at the Higgsino mass; M_HC = M_GUT; the light states' "
                                 "one-loop terms in the running of lambda, the SM's three-loop running otherwise"},
    "split_k": {"part": "S2", "level": "conditional", "assumes": "the colour-triplet Higgs on the grid SPLIT_K"},
    "split_wino": {"part": "S3", "level": "conditional", "assumes": "the wino on the grid SPLIT_WINO, heavier than the Higgsinos"},
    "self_checks": {"part": "-", "level": "validation", "assumes": "tests the calculation, not the physics"},
}
CROSS_EDGES: Dict[Tuple[str, str], str] = {}

SPLIT_K = (Fr(1, 100), Fr(3, 100), Fr(1, 10), Fr(3, 10), Fr(1), Fr(3), Fr(10))       # M_HC / M_GUT tried (S2)
SPLIT_WINO = (Fr(1), Fr(2), Fr(5), Fr(10), Fr(20), Fr(50), Fr(100))                  # M_wino / M_Higgsino tried (S3)
SPLIT_KAPPA = (Fr(1, 2), Fr(2))                                                       # R's matching scale / M_S (S1)
SPLIT_DM_SHIFT = (Fr(9, 10), Fr(11, 10))      # the dark-matter mass +- 10%: Sommerfeld and mixing are not in freeze-out
SPLIT_INPUTS = ("M_t", "alpha_s_MZ")          # the inputs whose errors move the gluino most (S1)
SPLIT_DM_NAME = "fermion doublet (10's (1,2,+-1/2), Dirac)"


def split_dm() -> Dict[str, float]:
    return dm_relic_mass(SPLIT_DM_NAME, _comparison("Omega_c_h2")[0])


def _split_case(case: Tuple[str, Any], m_dm: float) -> Dict[str, Any] | None:
    """One S1 solve: ("central", None), (input name, sign), ("M_DM", factor) or ("kappa", factor)."""
    name, f_ = case
    x = _float_inputs()
    over = {name: x[name] + f_ * sig(name)} if name in SPLIT_INPUTS else None
    xs = _float_inputs(over)
    m = m_dm * float(f_) if name == "M_DM" else m_dm
    lim_g = _comparison("m_gluino_lhc_GeV")[0]
    return split_r_gluino(xs, split_low_state(over), m, m, 1.0, lim_g / 2, 10 ** 4,
                          kappa=float(f_) if name == "kappa" else 1)


def mssm_top_max(state: List[float], m_s: float, m_gut: float) -> float:
    """Largest MSSM top Yukawa between M_S and M_GUT at tan beta = 1 (y_t/sin b, y_b/cos b, y_tau/cos b at M_S)."""
    r2 = math.sqrt(2)
    y = list(state[:3]) + [state[3] * r2, state[4] * r2, state[5] * r2]
    rhs = yukawa_rhs("MSSM")
    best, mu = y[3], m_s
    n = int(num("split_scan_points"))
    for i in range(1, n + 1):
        nxt = m_s * (m_gut / m_s) ** (i / n)
        y = integrate_ln_mu(y, mu, nxt, rhs, [], int(num("rg_steps_per_efold")))
        mu = nxt
        best = max(best, y[3])
    return best


def split_central(dm: Dict[str, float]) -> Dict[str, Any]:
    m_dm = dm["M_GeV"]
    cases: List[Tuple[str, Any]] = [("central", 0)] + [(n, s_) for n in SPLIT_INPUTS for s_ in (1, -1)]
    cases += [("M_DM", f_) for f_ in SPLIT_DM_SHIFT] + [("kappa", f_) for f_ in SPLIT_KAPPA]
    sols = _parallel_map(lambda i: _split_case(cases[i], m_dm), len(cases))
    c = sols[0]
    out: Dict[str, Any] = {"M_DM": m_dm, "cases": list(zip(cases, sols)), "c": c}
    if not c:
        return out
    low = split_low_state()
    y = split_state_ms(low, {"higgsino": m_dm, "wino": m_dm, "gluino": c["M_g"]}, c["M_S"], 1)
    d = [s_["M_g"] - c["M_g"] if s_ else math.nan for s_ in sols[1:]]
    n_in = len(SPLIT_INPUTS)
    err_in = math.sqrt(sum(((d[2 * i] - d[2 * i + 1]) / 2) ** 2 for i in range(n_in + 1)))
    err_th = abs(d[2 * n_in + 2] - d[2 * n_in + 3]) / 2
    sm_mu = split_r_scale(low, {})
    x = _float_inputs()
    steps, grid = int(num("rg_steps_per_efold")), int(num("phase_grid"))
    flav = run_flavour(sorted([FlavourRunner(x, steps).mt_msbar, c["M_S"]]), steps, grid)
    try:
        tau5 = proton_decay_d5(flav, c["M_S"], c["M_GUT"], 1.0)["tau_max"]
    except OverflowError:
        tau5 = math.nan
    out.update(state_ms=y, err_in=err_in, err_th=err_th, sm_mu=sm_mu, tau5=tau5, top=mssm_top_max(y, c["M_S"], c["M_GUT"]))
    return out


def split_k(dm: Dict[str, float]) -> Dict[str, Any]:
    m_dm = dm["M_GeV"]
    x = _float_inputs()
    lim_g = _comparison("m_gluino_lhc_GeV")[0]
    steps, grid = int(num("rg_steps_per_efold")), int(num("phase_grid"))

    def one(i: int) -> Dict[str, Any] | None:
        k = float(SPLIT_K[i])
        r = split_r_gluino(x, split_low_state(), m_dm, m_dm, k, lim_g / 2, 10 ** 6)
        if not r:
            return None
        flav = run_flavour(sorted([FlavourRunner(x, steps).mt_msbar, r["M_S"]]), steps, grid)
        try:
            tau = proton_decay_d5(flav, r["M_S"], r["M_GUT"] * k, 1.0)["tau_max"]
        except OverflowError:
            tau = math.nan
        return dict(r, k=k, tau5=tau)
    return {"rows": _parallel_map(one, len(SPLIT_K))}


def split_wino(dm: Dict[str, float]) -> Dict[str, Any]:
    m_dm = dm["M_GeV"]
    x = _float_inputs()
    lim_g = _comparison("m_gluino_lhc_GeV")[0]
    a_l = proton_long_distance(FlavourRunner(x, int(num("rg_steps_per_efold"))), x)

    def one(i: int) -> Dict[str, Any] | None:
        m_w = m_dm * float(SPLIT_WINO[i])
        r = split_r_gluino(x, split_low_state(), m_dm, m_w, 1.0, lim_g / 2, 10 ** 6)
        if not r:
            return None
        return dict(r, M_W=m_w, tau6=proton_lifetime(x, r["M_GUT"], 1 / r["inv_alpha_GUT"], r["M_S"], a_l))
    return {"rows": _parallel_map(one, len(SPLIT_WINO))}


def split_band(cen: Dict[str, Any], kk: Dict[str, Any], ww: Dict[str, Any]) -> Dict[str, Any]:
    lim_g, lim5, lim6 = (_comparison(n)[0] for n in ("m_gluino_lhc_GeV", "tau_p_K_nu", "tau_p_e_pi0"))
    ok = [r for r in kk["rows"] if r and r["M_g"] >= lim_g and math.isfinite(r["tau5"]) and r["tau5"] >= lim5]
    ok += [r for r in ww["rows"] if r and r["M_g"] >= lim_g and r["tau6"] >= lim6]
    if not ok:
        return {"ok": []}
    return {"ok": ok, "g_lo": min(r["M_g"] for r in ok), "g_hi": max(r["M_g"] for r in ok),
            "s_lo": min(r["M_S"] for r in ok), "s_hi": max(r["M_S"] for r in ok),
            "gut_lo": min(r["M_GUT"] for r in ok), "gut_hi": max(r["M_GUT"] for r in ok)}


def predictions(res: Dict[str, Any]) -> List[Dict[str, str]]:
    c, b = res["split_central"], res["split_band"]
    out = [{"quantity": "tan(beta)", "value": "1", "fixed_by": "R at M_S: lambda(M_S) = (g^2 + g'^2) cos^2(2 beta)/8 = 0"},
           {"quantity": "Higgsino dark matter", "value": f"{c['M_DM']:.0f} GeV", "fixed_by": "freeze-out (Part AA3)"}]
    if c["c"]:
        out.append({"quantity": "gluino mass (wino at the Higgsino mass, M_HC = M_GUT)",
                    "value": f"{c['c']['M_g'] / 1e3:.2f} +- {math.hypot(c['err_in'], c['err_th']) / 1e3:.2f} TeV",
                    "fixed_by": "R's M_S and the two unification conditions"})
    if b["ok"]:
        out.append({"quantity": "gluino mass, the two free masses anywhere allowed", "value":
                    f"{b['g_lo'] / 1e3:.2f} to {b['g_hi'] / 1e3:.1f} TeV",
                    "fixed_by": "the same, with the LHC and the proton bounding the colour-triplet and wino masses"})
        out.append({"quantity": "M_S", "value": f"{b['s_lo']:.1e} to {b['s_hi']:.1e} GeV", "fixed_by": "R"})
    return out


def self_checks_split(res: Dict[str, Any]) -> List[Tuple[str, bool, str]]:
    out: List[Tuple[str, bool, str]] = []
    add = lambda n, ok, d="": out.append((n, bool(ok), d))
    c = res["split_central"]
    tol = num("resistance_engine_tol")
    if c["c"]:
        cc = c["c"]
        add("S1: at the solution unification's M_S and R's agree (to the bisection's tolerance in ln M_g, times the slope)",
            abs(math.log(cc["M_S"] / cc["M_S_R"])) < 10 * tol,
            f"{cc['M_S']:.4e} vs {cc['M_S_R']:.4e} GeV")
        g2s = c["state_ms"][1] ** 2 + float(GUT_NORM) * c["state_ms"][0] ** 2
        add("S1: at M_S the quartic is on R's wall (|lambda| small against the tree-level scale (g^2 + g'^2)/8)",
            abs(c["state_ms"][6]) < tol * g2s / 8 * 10, f"lambda = {c['state_ms'][6]:.1e}")
        add("S1: the light states move R's scale below the SM's (the SM alone: lambda = 0 at its instability scale)",
            c["sm_mu"] > cc["M_S_R"], f"SM {c['sm_mu']:.3e} GeV, split {cc['M_S_R']:.3e} GeV")
        add("S1: the MSSM top Yukawa stays perturbative from M_S to M_GUT at tan beta = 1", c["top"] < PERTURBATIVE_LIMIT,
            f"largest {c['top']:.3f}")
        k1 = [r for r in res["split_k"]["rows"] if r and r["k"] == 1]
        add("S2 against S1: the k = 1 row is the central solution", k1 and abs(k1[0]["M_g"] / cc["M_g"] - 1) < 10 * tol,
            f"{k1[0]['M_g']:.1f} vs {cc['M_g']:.1f} GeV" if k1 else "no row")
        w1 = [r for r in res["split_wino"]["rows"] if r and r["M_W"] == c["M_DM"]]
        add("S3 against S1: the wino-at-the-Higgsino-mass row is the central solution",
            w1 and abs(w1[0]["M_g"] / cc["M_g"] - 1) < 10 * tol, f"{w1[0]['M_g']:.1f} vs {cc['M_g']:.1f} GeV" if w1 else "no row")
    # the shared split running
    rt, kk = math.sqrt(float(GUT_NORM)), 16 * math.pi ** 2
    v = [g * (1 + (i + 1) / 10) for i, g in enumerate([1 / 2, 2 / 3, 1, 9 / 10, 0, 0, 1 / 8])]
    one = sm_rge(1)(v, 6)
    sp = split_one_loop(v[6], v[2], v[1], v[0] * rt, v[3], 0, 0, 0, 0)
    add("the split one-loop betas with the gaugino Yukawas off are the SM's lambda and y_t",
        max(abs(sp[0] - kk * one[6]), abs(sp[1] - kk * one[3])) < num("check_lit_tol"))
    sym = split_one_loop(v[6], v[2], v[1], v[0] * rt, v[3], 1 / 3, 1 / 5, 2 / 3, 1 / 7)
    mir = split_one_loop(v[6], v[2], v[1], v[0] * rt, v[3], 2 / 3, 1 / 7, 1 / 3, 1 / 5)
    add("the split betas are symmetric under H~u <-> H~d (gu <-> gd, gpu <-> gpd)",
        max(abs(sym[0] - mir[0]), abs(sym[1] - mir[1]), abs(sym[2] - mir[4]), abs(sym[3] - mir[5])) < num("check_lit_tol"))
    add("the dark-matter mass is Part AA3's freeze-out", abs(res["split_dm"]["M_GeV"] - c["M_DM"]) == 0)
    return out


def run(prec: int | None = None) -> Dict[str, Any]:
    prec = int(prec or NUMERICS["precision_digits"])
    _TRACE.update(stage=None, inputs={}, uses={}, keys={})
    _derived_vub_over_vcb()
    planck = _stage("planck_units", planck_units)
    dm = _stage("split_dm", split_dm)
    cen = _stage("split_central", lambda: split_central(dm))
    kk = _stage("split_k", lambda: split_k(dm))
    ww = _stage("split_wino", lambda: split_wino(dm))
    res = {"planck": planck, "split_dm": dm, "split_central": cen, "split_k": kk, "split_wino": ww,
           "split_band": split_band(cen, kk, ww), "changed_inputs": dict(_TRACE.get("set", {})), "precision": prec}
    res["predictions"] = predictions(res)
    _TRACE["stage"] = "self_checks"
    _TRACE["inputs"].setdefault("self_checks", set())
    res["checks"] = self_checks_split(res)
    return res


# =============================================================================
# REPORT
# =============================================================================
def report(res: Dict[str, Any]) -> str:
    out: List[str] = []
    w = out.append
    bar = "=" * 78
    c, kk, ww, b = res["split_central"], res["split_k"], res["split_wino"], res["split_band"]
    lim_g, lim5, lim6 = (_comparison(n)[0] for n in ("m_gluino_lhc_GeV", "tau_p_K_nu", "tau_p_e_pi0"))
    w(bar)
    w(f"STUR Physics Lab, {VERSION}: nothing tuned, nothing fitted")
    w(bar)
    w(f"Inputs: {len(INPUTS)} measured or defined constants (INPUTS). Comparisons: {len(COMPARISONS)} measured results,"
      " never used in a calculation.")
    for name, val in res["changed_inputs"].items():
        w(f"  CHANGED INPUT (--set): {name} = {val} instead of {INPUTS[name]['value']}; every stage it reaches is recalculated")
    w(_wrap("The principle R: at a hypothesis's first threshold the Higgs quartic of the theory below vanishes. In split "
            "supersymmetry that threshold is M_S and the matching is lambda(M_S) = (g^2 + g'^2) cos^2(2 beta)/8, so R gives "
            "tan(beta) = 1 and puts M_S where lambda crosses zero; gauge unification then gives the gluino. The Higgsinos are "
            f"the dark matter at M_DM = {c['M_DM']:.0f} GeV (freeze-out).", 0))
    w("")
    w("S1. THE GLUINO, WINO AT THE HIGGSINO MASS, COLOUR-TRIPLET HIGGS AT M_GUT")
    w("-" * 78)
    cc = c["c"]
    if not cc:
        w("  no gluino mass between the LHC bound / 2 and 10 TeV satisfies R and unification together")
    else:
        w(f"  M_g = {cc['M_g'] / 1e3:.2f} TeV, M_S = {cc['M_S']:.3e} GeV (R: {cc['M_S_R']:.3e}), M_GUT = {cc['M_GUT']:.3e} GeV,"
          f" 1/alpha_GUT = {cc['inv_alpha_GUT']:.1f}")
        y = c["state_ms"]
        w(f"  at M_S: lambda = {y[6]:.1e}, y_t = {y[3]:.4f}, gu = gd = {y[7]:.4f}, gpu = gpd = {y[8]:.4f}")
        w(f"  the SM alone: lambda = 0 at {c['sm_mu']:.3e} GeV; the light states move R's scale down by a factor "
          f"{c['sm_mu'] / cc['M_S_R']:.0f}")
        w("  sensitivity (M_g in TeV):")
        for (name, f_), s_ in c["cases"][1:]:
            lab = f"{f_:+d} sigma" if name in SPLIT_INPUTS else f"x {float(f_):.2f}"
            w(f"    {name:<10} {lab:<8} {'no solution' if not s_ else format(s_['M_g'] / 1e3, '.3f')}")
        w(_wrap("Theory error: R's matching scale from M_S/2 to 2 M_S (the missing one-loop matching and two-loop gaugino "
                "terms); the stop threshold adds nothing, since R at tan(beta) = 1 needs it to vanish too (X_t/M_S = 0 or "
                "sqrt 12).", 2))
        w(f"  M_g = {cc['M_g'] / 1e3:.2f} +- {c['err_in'] / 1e3:.2f} (inputs, dark-matter mass) +- {c['err_th'] / 1e3:.2f} "
          f"(theory) TeV = {cc['M_g'] / 1e3:.2f} +- {math.hypot(c['err_in'], c['err_th']) / 1e3:.2f} TeV")
        w(f"  checks: MSSM top Yukawa at tan beta = 1 up to M_GUT at most {c['top']:.3f} (limit {PERTURBATIVE_LIMIT:.3f}); "
          f"LHC M_g > {lim_g / 1e3:.1f} TeV: {'ok' if cc['M_g'] > lim_g else 'FAIL'}; p -> K+ nubar {c['tau5']:.1e} yr "
          f"(limit {lim5:.1e}): {'ok' if c['tau5'] >= lim5 else 'FAIL'}")
    w("")
    w("S2. THE COLOUR-TRIPLET HIGGS MASS M_HC = k M_GUT, NOT FIXED BY ANYTHING HERE")
    w("-" * 78)
    w(f"  {'k':>7} {'M_g (TeV)':>10} {'M_S (GeV)':>11} {'M_GUT (GeV)':>12} {'d5 tau (yr)':>12}")
    for k_, r in zip(SPLIT_K, kk["rows"]):
        if not r:
            w(f"  {float(k_):7.2f}   no solution with M_g between {lim_g / 2e3:.1f} and 1000 TeV")
            continue
        tag = ", ".join(t for t, bad in (("LHC-excluded", r["M_g"] < lim_g),
                                         ("p decay FAIL", not (math.isfinite(r["tau5"]) and r["tau5"] >= lim5))) if bad)
        w(f"  {r['k']:7.2f} {r['M_g'] / 1e3:10.2f} {r['M_S']:11.2e} {r['M_GUT']:12.2e} {r['tau5']:12.1e} {tag or 'ok'}")
    w("")
    w("S3. THE WINO UNTIED FROM THE HIGGSINOS (HEAVIER), M_HC = M_GUT")
    w("-" * 78)
    w(f"  {'M_W (GeV)':>9} {'M_g (TeV)':>10} {'M_S (GeV)':>11} {'M_GUT (GeV)':>12} {'d6 tau (yr)':>12}")
    for f_, r in zip(SPLIT_WINO, ww["rows"]):
        if not r:
            w(f"  {float(f_) * c['M_DM']:9.0f}   no solution with M_g between {lim_g / 2e3:.1f} and 1000 TeV")
            continue
        tag = ", ".join(t for t, bad in (("LHC-excluded", r["M_g"] < lim_g), ("p decay FAIL", r["tau6"] < lim6)) if bad)
        w(f"  {r['M_W']:9.0f} {r['M_g'] / 1e3:10.2f} {r['M_S']:11.2e} {r['M_GUT']:12.2e} {r['tau6']:12.1e} {tag or 'ok'}")
    w("")
    w("S4. THE BAND")
    w("-" * 78)
    if b["ok"]:
        w(_wrap(f"RESULT: the gluino lies between {b['g_lo'] / 1e3:.2f} and {b['g_hi'] / 1e3:.1f} TeV where the LHC and the "
                "proton allow, its lightest value with the wino at the Higgsino mass and the colour-triplet Higgs at "
                f"M_GUT. Fixed throughout: tan(beta) = 1, Higgsino dark matter at {c['M_DM']:.0f} GeV, M_S between "
                f"{b['s_lo']:.1e} and {b['s_hi']:.1e} GeV, M_GUT between {b['gut_lo']:.1e} and {b['gut_hi']:.1e} GeV. "
                "Nothing here gives neutrino masses, an axion or the baryon asymmetry: split SUSY with R is a prediction "
                "for the gluino, not a complete hypothesis.", 2))
    else:
        w("  RESULT: no point passes the LHC and the proton")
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
    keep = dict(res)
    keep["checks"] = [{"name": n, "pass": ok, "detail": d} for n, ok, d in res["checks"]]
    return conv({"version": VERSION, "inputs": INPUTS, "comparisons": COMPARISONS, "numerics": NUMERICS,
                 "model": {"stages": STAGES}, **keep})


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=f"STUR Physics Lab {VERSION}")
    ap.add_argument("--precision", type=int, default=None, help="Decimal digits for the cosmology")
    ap.add_argument("--json-out", type=str, default=None, help="write every number to this JSON file")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="change one measured input (repeatable); every stage it reaches is redone")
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
