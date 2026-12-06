#!/usr/bin/env python3
"""
STUR Physics Lab: the resistance sim. One principle, stated once and put to every hypothesis the repository builds:

  R.  Nature is pushed until something resists, and the measured values sit on that wall. For the one continuous
      wall the algorithm knows, the stability of the Higgs vacuum, that reads: at the scale where a hypothesis's
      particle content changes (its first threshold above the electroweak scale), the Higgs quartic of the theory
      below is marginal, lambda_low(threshold) = 0. The vacuum sits exactly on the edge of stability.

R is the boundary of the vacuum condition the repository already imposes (Part T15g: lambda_SM(M_I) > 0 whatever the
quartics), turned from an inequality into an equality; at the Planck mass it is Part L's criticality (Froggatt and
Nielsen 1996). It adds no free number: every threshold is computed by an earlier stage, and R then predicts one number
per hypothesis, the Higgs mass.

  R1. The thresholds: the Planck mass (SM to M_P), Part I's superpartner scale (minimal SUSY SU(5)), each SO(10)
      chain's two-loop M_I (Part T5), and the m_h that lambda(threshold) = 0 gives, with input and theory errors.
  R2. The survivor's dark matter: PS+15 carries the inert doublet of a 16 (Part AA3), whose quartics run with the
      Higgs's above the doublet's freeze-out mass. Over every allowed point of its couplings, R gives a ceiling on m_h.
  R3. The look-elsewhere test: lambda = 0 at a scale drawn uniformly in ln mu between M_t and M_P. How often does a
      random threshold do as well as the best hypothesis?
  R4. R as one more row of the scorecard, against each hypothesis's other failures (Part U of sims/so10_flavour.py).

THE SAME ROUTINES. Every routine and table below the marker is copied unchanged from sims/so10_flavour.py by
tools/build_resistance.py, and tests/test_resistance.py fails if any copy differs. Only the resistance stages, the
doublet's one-loop running (derived in tools/review_idm_betas.py from the general Machacek-Vaughn formula), the
self-checks and the report are written here.

One self-contained script. Python 3.8+, standard library only.

THE RULE: NOTHING IN THIS FILE IS TUNED OR FITTED.
  * Every measured number is in INPUTS, with its uncertainty and its source.
  * Every measured number used only to judge the results is in COMPARISONS. Those never enter a calculation.
  * Every numerical-method setting is in NUMERICS; published coefficients are in LITERATURE, each with a self-check.
  * Assumed, and stated: the prior for the look-elsewhere test (uniform in ln mu over [M_t, M_P]) and the box for the
    doublet's couplings (Part T9's |lambda| <= potential_lambda_max).
  tests/test_resistance.py enforces the rule as tests/test_sims.py does for the sims.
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

VERSION = "resistance v1 (the Higgs vacuum on the edge at every threshold; routines from sims/so10_flavour.py)"

# @@SHARED@@

# =============================================================================
# R. THE RESISTANCE STAGES
# =============================================================================
STAGES: Dict[str, Dict[str, Any]] = {
    "flavour": {"part": "B", "level": "numerical", "assumes": "QCD running of the quark masses; the SM's matrix running"},
    "planck_units": {"part": "H1", "level": "exact", "assumes": "none"},
    "gauge_unification": {"part": "I", "level": "conditional", "assumes": "the MSSM above M_S (for its threshold only)"},
    "criticality": {"part": "L", "level": "conditional", "assumes": "the SM's three-loop running and matching below each threshold"},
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
    "self_checks": {"part": "-", "level": "validation", "assumes": "tests the calculation, not the physics"},
}
CROSS_EDGES: Dict[Tuple[str, str], str] = {}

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
    return checks


def run(prec: int | None = None) -> Dict[str, Any]:
    prec = int(prec or NUMERICS["precision_digits"])
    steps = int(NUMERICS["rg_steps_per_efold"])
    _TRACE.update(stage=None, inputs={}, uses={}, keys={})
    flav = _stage("flavour", lambda: res_flavour(steps))
    planck = _stage("planck_units", planck_units)
    unif = _stage("gauge_unification", alpha_from_unification)
    crit = _stage("criticality", lambda: sm_criticality(planck["E_P_GeV"]))
    thr = _stage("resistance_thresholds", lambda: resistance_thresholds(planck, unif))
    higgs = _stage("resistance_higgs", lambda: resistance_higgs(crit, thr, planck))
    dbl = _stage("resistance_doublet", lambda: resistance_doublet(crit, higgs, thr))
    scan = _stage("resistance_scan", lambda: resistance_scan(higgs, dbl))
    res = {"flavour": flav, "planck": planck, "gauge_unification": unif, "criticality": crit,
           "resistance_thresholds": thr, "resistance_higgs": higgs, "resistance_doublet": dbl, "resistance_scan": scan,
           "changed_inputs": dict(_TRACE.get("set", {})), "precision": prec}
    res["predictions"] = predictions(res)
    _TRACE["stage"] = "self_checks"
    _TRACE["inputs"].setdefault("self_checks", set())
    res["checks"] = self_checks_resistance(res, steps)
    return res


# =============================================================================
# REPORT
# =============================================================================
def report(res: Dict[str, Any]) -> str:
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
    keep = {k: v for k, v in res.items() if k not in ("flavour", "criticality", "gauge_unification")}
    keep["checks"] = [{"name": n, "pass": ok, "detail": d} for n, ok, d in res["checks"]]
    return conv({"version": VERSION, "inputs": INPUTS, "comparisons": COMPARISONS, "numerics": NUMERICS,
                 "model": {"stages": STAGES}, **keep})


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=f"STUR Physics Lab {VERSION}")
    ap.add_argument("--precision", type=int, default=None, help="Decimal digits for the cosmology")
    ap.add_argument("--json-out", type=str, default=None, help="write every number to this JSON file")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="change one measured input (repeatable); every threshold and Higgs mass is redone")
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
