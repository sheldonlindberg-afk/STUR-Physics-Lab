"""PS+15's GUT-scale thresholds and the neutrino row: does a lifted M_I let neutrino fits meet the Majorana ceiling, with
the proton, the vacuum and the doublet mixing all holding at the same potential? (Registered before any run.)

QUESTION. Part U's PS+15 neutrino row is open: the type I + II fits need M_R,3 >= ~6e11 GeV (fixed in GeV by the sum
rule), while f perturbative to M_GUT allows M_R,3 <= 2 f_max v_R = 3.08 M_I = 1.7e11 GeV at the chain (theory/
ps15_majorana.py); a search capped at the ceiling finds none there (theory/ps15_capped_neutrinos.py). The sim says only
thresholds could supply the missing factor 3.8 (Part T7 moves M_I up to x23). But the same thresholds move the proton
lifetime and the vacuum (lambda_SM(M_I) > 0 needs M_I below mu_0 = 6.2e10 GeV, Part T15g). Here the thresholds are
taken one potential at a time and every condition is asked at once.

THE THRESHOLDS. Two sets, both at the (15,2,2) at M_I (r = 1):
    T7   the assumed box, |delta| <= threshold_band in 1/alpha on each of PS's two matching conditions: its 9 corners,
         each solved at two loops (the sim's chain_thresholds; check (c));
    T15h the potential's own GUT spectrum: the sim's T15h draws replayed in their order (potential_context, then
         potential_point per try; check (a): the viable count and the M_I quantiles the sim prints). For each viable
         potential the heavy multiplets' logs ln(M_h/M_GUT) give the shift of each matching condition (b_h/2 pi, PS's
         two residuals, as heavy_spectrum_band), and the chain is solved at two loops with that shift (not the scan's
         linear model; check (b) compares).
For each point: M_I, g_R, M_GUT, alpha_GUT; tau(p -> e+ pi0) (the sim's proton_lifetime); the Majorana ceiling C =
2 f_max v_R (the sim's majorana_ceiling on that solution); lambda_SM(M_I) at the measured m_h (lambda_at_scale).

THE FITS. The fits depend on M_I only through the masses and mixing run to it (so10_sum_rule at mu = M_I), so they are
made on a grid M_I,k = 2^k M_I,0, k = 0, 1, ..., up to the first 2^k at or above the largest M_I among the points with the
proton allowed (a rule fixed here, before the points are seen). Each grid run is the capped search of theory/
ps15_capped_neutrinos.py (the sim's routine with the two marked insertions; check (e)), capped at kappa_max M_I,k where
kappa_max = the largest 2 f_max/g_R among the points with the proton allowed: a cap no point's own ceiling exceeds at
that M_I. A point at M_I,p takes the fits of the grid run with the smallest M_I,k >= M_I,p (the top run above the grid),
admits those with M_R,3 <= its own C, and puts them to T15b's mixing test at r = 1 (M_15 = M_I, v_R = M_I/g_R: f_need =
(v_R/(4 k M_R_per_dm))^2 (1 + r126^2) < 1 and lambda = sqrt(f/(1 - f)) (M_15/v_R)^2/c_mix <= potential_lambda_max).

READING. A point passes the neutrinos when some admitted fit meets the mixing test, and the proton (tau > Super-K).
Its vacuum: strict, lambda_SM(M_I) > 0 (T15g); with the one-loop band, lambda_SM(M_I) > -1/16 pi^2 (L_crit within
|L_crit| < 1/16 pi^2, theory/ps15_vacuum_potential.py). Reported: for T15h the fraction of potentials with each
combination (neutrinos, proton, vacuum strict, vacuum with the band), and the same for T7's corners. A T15h potential
with all three (strict vacuum) puts Part U's neutrino row back to traded, the thresholds being the potential's; with
the band only, traded at the vacuum's theory error; none: the row stays open, now with the thresholds counted.

LEFT OUT, STATED. The (15,2,2) above M_I (r > 1) combined with the thresholds; the fits between grid points (the M_R,3 floor
across the grid, in GeV, is printed: its change measures this); f_1, f_2 and the other Yukawas in f's running (C is an
upper bound); thresholds at M_I itself beyond the vacuum band (theory/ps15_mi_matching.py); two-loop f; inverted ordering.

SELF-CHECKS. (a) the replayed T15h draws give the sim's viable count and M_I quantiles (two digits); (b) the full
two-loop M_I at each T15h potential against the scan's linear model: median |ln ratio| < 0.06 (the sim's stated
linearity); (c) T7's corners give the sim's printed PS+15 M_I range (two digits); (d) zero shift returns T15's chain
(M_I 5.659e10, f_max 0.738325 to 1e-6, tau as T15h's threshold-free 5.1e35); (e) the capped routine is the sim's with
only the marked insertions; (f) every counted fit of every grid run is under its run's cap with chi^2 < survival_sigma^2.

    python theory/ps15_threshold_neutrinos.py --part points --cache DIR       (the thresholds: a few minutes)
    python theory/ps15_threshold_neutrinos.py --part fit:K --cache DIR        (grid run K, after points)
    python theory/ps15_threshold_neutrinos.py --cache DIR                     (missing parts, then the report)
"""
import argparse
import itertools
import json
import math
import os
import re
import statistics
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, HERE)
import so10_flavour as S  # noqa: E402
import ps15_capped_neutrinos as C  # noqa: E402

SIM_OUT = os.path.join(ROOT, "results", "sims", "so10_flavour.txt")
LIN_TOL = 0.06                       # (b): the sim's stated linearity of the T15h response


# ------------------------------------------------------------------ one threshold point, solved
def point(ch, x, a_l, crit, mh, shift):
    q = S.solve_chain(ch, x, 2, shift)
    if not q["consistent"]:
        return None
    g_r = math.sqrt(4 * math.pi / q["inv_alpha_MI"][2])
    mj = S.majorana_ceiling(q, "PS+15")
    return {"M_I": q["M_I"], "M_GUT": q["M_GUT"], "g_R": g_r, "f_max": mj["f_max"],
            "cap_GeV": 2 * mj["f_max"] * q["M_I"] / g_r, "kappa": 2 * mj["f_max"] / g_r,
            "tau_p": S.proton_lifetime(x, q["M_GUT"], q["alpha_GUT"], None, a_l, ch, q),
            "lambda_SM": S.lambda_at_scale(crit, mh, q["M_I"]), "shift": list(shift)}


def residual_per_log(rep, kind):
    """PS's two matching residuals (inv4 - inv2L, inv2R - inv2L) per unit ln(M_h/M_GUT) of one multiplet."""
    d_ = [float(v_) / (2 * math.pi) for v_ in S.heavy_b(rep, kind)]
    return [d_[0] - d_[1], d_[2] - d_[1]]


def t15h_draws(heavy, alpha_gut, tau0, m_i0):
    """The sim's T15h scan (potential_210_scan, light15) replayed in its order; for each viable potential (the 10 too)
    its multiplets' logs, the linear model's M_I and tau, and its shift on PS's two matching conditions."""
    rng = S._UniformStream(int(S.num("potential_seed")))
    lam_max, eta_max = S.num("potential_lambda_max"), S.num("potential_eta_max")
    ctx = S.potential_context(heavy, alpha_gut, rng, True)
    c15, k_fix = ctx["c15"], ctx["k_fix"]
    per_name = {nm: residual_per_log(rep, kind) for nm, rep, kind in S.PS_GUT_HEAVY}
    out = []
    for _ in range(int(S.num("t15h_points"))):
        lam = {q: rng.uniform(-lam_max, lam_max) for q in S.QUARTICS_210}
        eta = rng.uniform(-eta_max, eta_max)
        k126 = {"cubic": rng.uniform(-eta_max, eta_max), "D": rng.uniform(-lam_max, lam_max),
                "E": rng.uniform(-lam_max, lam_max)}
        k10, mix10 = rng.uniform(-lam_max, lam_max), rng.uniform(-eta_max, eta_max)
        k126[k_fix] = -sum(k126[k] * c15[k] for k in k126 if k != k_fix) / c15[k_fix]
        if abs(k126[k_fix]) > (eta_max if k_fix == "cubic" else lam_max):
            continue
        _, p2, p3 = S.potential_point(ctx, lam, eta, k126, k10, mix10, tau0, m_i0)
        if p3 is None:
            continue
        ell = p2["ell"]
        # the 10's doublet light: the two colour-triplet 6's (the 10's and the 126's, mixed) replace the 126's (6,1,1)
        m126_6 = sum(k126[k] * (ctx["c126"]["(6,1,1)"][k] - ctx["c126"][ctx["light"]][k]) / ctx["scale"][k] for k in k126)
        m_h6 = k10 * ctx["split10"]
        tr_, det_ = m_h6 + m126_6, m_h6 * m126_6 - mix10 ** 2
        root = math.sqrt(max(tr_ * tr_ / 4 - det_, 0))
        ell6 = [math.log(math.sqrt(2 * e_ / ctx["g2"])) for e_ in (tr_ / 2 - root, tr_ / 2 + root)]
        terms = [(ctx["names"][r_], ell[r_]) for r_ in ctx["names"]]
        terms += [(ctx["names126"][r_], ell[r_]) for r_ in ctx["names126"] if r_ != "(6,1,1)"]
        terms += [("10: (6,1,1)", e_) for e_ in ell6]
        shift = [sum(per_name[nm][i_] * l_ for nm, l_ in terms) for i_ in (0, 1)]
        out.append({"M_I_lin": p3["M_I"], "tau_lin": p3["tau_p"], "shift": shift})
    return out


def setup():
    flav, x, defs, t15 = C.setup()
    a_l = S.proton_long_distance(flav["runner"], x)
    return flav, x, defs, t15, a_l


def run_points(cache):
    t0 = time.perf_counter()
    flav, x, defs, t15, a_l = setup()
    ch = defs["PS+15"]
    crit = S.sm_criticality(S.planck_units()["E_P_GeV"])
    mh = S._comparison("m_h")[0]
    base = dict(t15)
    base["tau_p_years"] = S.proton_lifetime(x, base["M_GUT"], base["alpha_GUT"], None, a_l, ch, base)
    zero = point(ch, x, a_l, crit, mh, [0.0, 0.0])
    band = S.num("threshold_band")
    t7 = [p_ for p_ in (point(ch, x, a_l, crit, mh, [s_ * band for s_ in sg])
                        for sg in itertools.product((-1, 0, 1), repeat=2)) if p_]
    heavy = S.heavy_spectrum_band(ch, x, base, a_l)
    draws = t15h_draws(heavy, base["alpha_GUT"], base["tau_p_years"], base["M_I"])
    t15h = []
    for d_ in draws:
        p_ = point(ch, x, a_l, crit, mh, d_["shift"])
        if p_:
            p_.update(M_I_lin=d_["M_I_lin"], tau_lin=d_["tau_lin"])
            t15h.append(p_)
    rec = {"M_I0": t15["M_I"], "g_R0": math.sqrt(4 * math.pi / t15["inv_alpha_MI"][2]), "base_tau": base["tau_p_years"],
           "limit": S._comparison("tau_p_e_pi0")[0], "lambda_band": 1 / (16 * math.pi ** 2), "zero": zero,
           "f_max_sim": S.majorana_ceiling(t15, "PS+15")["f_max"], "t7": t7, "t15h": t15h, "draws": len(draws),
           "unsolved": len(draws) - len(t15h), "M_I_lin_all": [d_["M_I_lin"] for d_ in draws]}
    rec["elapsed"] = time.perf_counter() - t0
    dump(cache, "points", rec)


def grid(pts_rec):
    """The fit grid, by the rule in the docstring: 2^k M_I,0 up to the first at or above the largest proton-allowed M_I;
    the cap per run from kappa_max."""
    allowed = [p_ for p_ in pts_rec["t7"] + pts_rec["t15h"] if p_["tau_p"] > pts_rec["limit"]]
    m0 = pts_rec["M_I0"]
    top = max(p_["M_I"] for p_ in allowed)
    k_top = max(0, math.ceil(math.log2(top / m0) - 1e-12))
    kappa = max(p_["kappa"] for p_ in allowed)
    return [{"k": k, "M_I": m0 * 2 ** k, "cap_GeV": kappa * m0 * 2 ** k} for k in range(k_top + 1)], kappa


def run_fit(k, cache):
    t0 = time.perf_counter()
    pts_rec = load(cache, "points")
    g_ = {r_["k"]: r_ for r_ in grid(pts_rec)[0]}
    if k not in g_:
        raise RuntimeError(f"grid run {k} is outside the grid (0-{max(g_)})")
    flav, x, defs, t15, _ = setup()
    m_i, cap = g_[k]["M_I"], g_[k]["cap_GeV"]
    y = S.yukawas_at_scale(flav, m_i)
    sr = C.capped_sum_rule()(flav, m_i, m_i, y["masses"], y["V"], pts_rec["g_R0"], m_r_cap=cap)
    rec = C.summarize(sr, m_i, cap)
    rec["k"] = k
    rec["elapsed"] = time.perf_counter() - t0
    dump(cache, f"fit{k}", rec)


def dump(cache, name, rec):
    os.makedirs(cache, exist_ok=True)
    with open(os.path.join(cache, name + ".json"), "w", encoding="utf-8") as fh:
        json.dump(rec, fh)
    print(f"[{name}] done in {rec['elapsed']:.0f} s", file=sys.stderr, flush=True)


def load(cache, name):
    with open(os.path.join(cache, name + ".json"), encoding="utf-8") as fh:
        return json.load(fh)


# ------------------------------------------------------------------ the report
def sim_reference():
    txt = open(SIM_OUT, encoding="utf-8").read()
    t7 = re.search(r"PS\+15 +M_I ([\d.e+]+) - ([\d.e+]+), M_GUT", txt)
    h = re.search(r"(\d+) points: (\d+) with a viable 210, (\d+) with the 126 and 10 too", txt)
    q = re.search(r"M_I: ([\d.e+]+), ([\d.e+]+), ([\d.e+]+) GeV \(threshold-free ([\d.e+]+)\)", txt)
    tau0 = re.search(r"years \(threshold-free ([\d.e+]+)\); ln tau within", txt)
    return {"t7": (float(t7.group(1)), float(t7.group(2))), "viable": int(h.group(3)),
            "mi_q": tuple(float(q.group(i_)) for i_ in (1, 2, 3)), "tau0": float(tau0.group(1))}


def quantiles(v_):
    v_ = sorted(v_)
    return (v_[len(v_) // 6], v_[len(v_) // 2], v_[(5 * len(v_)) // 6]) if v_ else (math.nan,) * 3


def mixing(p_, fits, k_, c_mix, lam_max):
    """T15b's test at r = 1 for one threshold point: the smallest lambda over its admitted fits."""
    v_r = p_["M_I"] / p_["g_R"]
    best, admitted = None, 0
    for f_ in fits:
        if f_["M_R3_GeV"] > p_["cap_GeV"]:
            continue
        admitted += 1
        f_need = (v_r / (4 * k_ * f_["M_R_per_dm"])) ** 2 * (1 + f_["r126"] ** 2)
        if f_need >= 1:
            continue
        lam = math.sqrt(f_need / (1 - f_need)) * (p_["M_I"] / v_r) ** 2 / c_mix
        if best is None or lam < best["lambda"]:
            best = {"lambda": lam, "f": f_need}
    return {"admitted": admitted, "best": best, "ok": bool(best) and best["lambda"] <= lam_max}


def report(cache):
    t0 = time.perf_counter()
    pr = load(cache, "points")
    gr, kappa = grid(pr)
    fits = {g_["k"]: load(cache, f"fit{g_['k']}") for g_ in gr}
    flav, x, defs, t15, a_l = setup()
    ref = sim_reference()
    k_ = flav["runner"].v / math.sqrt(2)
    c_mix = S.ps_doublet_mixing(int(S.num("potential_seed")) + 5)["clebsch"]
    lam_max = S.num("potential_lambda_max")
    cut = S.num("survival_sigma") ** 2
    m0, lim, band = pr["M_I0"], pr["limit"], pr["lambda_band"]
    checks = []

    def add(name, ok, detail):
        checks.append((name, bool(ok), detail))
    w = print
    w("=" * 78)
    w("THEORY SIM: PS+15's GUT-SCALE THRESHOLDS AND THE NEUTRINO ROW")
    w("=" * 78)
    z = pr["zero"]
    w(f"  The chain (no threshold): M_I = {m0:.3e} GeV, g_R = {pr['g_R0']:.4f}, f_max = {z['f_max']:.4f}, ceiling"
      f" C = {z['cap_GeV']:.3e} GeV ({z['kappa']:.2f} M_I), tau_p = {z['tau_p']:.1e} yr, lambda_SM(M_I) = {z['lambda_SM']:+.5f}")
    w(f"  Super-K: tau > {lim:.1e} yr. Vacuum: lambda_SM(M_I) > 0 (strict), > -{band:.4f} (the one-loop band).")
    w("")

    def fits_for(p_):
        k = next((g_["k"] for g_ in gr if g_["M_I"] >= p_["M_I"] * (1 - 1e-12)), gr[-1]["k"])
        f_ = fits[k]
        return f_["type12"].get("points", []) + f_["type1"].get("points", [])

    def judge(p_):
        mx = mixing(p_, fits_for(p_), k_, c_mix, lam_max)
        return {"nu": mx["ok"], "proton": p_["tau_p"] > lim, "vac": p_["lambda_SM"] > 0, "vac_band": p_["lambda_SM"] > -band,
                "mx": mx}
    # the fit grid
    w(f"  The fit grid (capped search at kappa_max M_I, kappa_max = {kappa:.3f}: the largest 2 f_max/g_R with the proton allowed):")
    w("     k   M_I (GeV)    cap (GeV)    type I chi^2   I+II chi^2   fits (I, I+II)   M_R,3 lowest (GeV)   search (s)")
    floors = []
    for g_ in gr:
        f_ = fits[g_["k"]]
        pts = f_["type12"].get("points", []) + f_["type1"].get("points", [])
        lo = min((q_["M_R3_GeV"] for q_ in pts), default=None)
        if lo:
            floors.append(lo)
        w(f"  {g_['k']:4d}   {g_['M_I']:.3e}   {g_['cap_GeV']:.3e}   {f_['type1']['chi2_min']:12.1f}   {f_['type12']['chi2_min']:10.2f}"
          f"   {f_['type1']['fits']:4d}, {f_['type12']['fits']:4d}       {('%.3e' % lo) if lo else '   -     '}          {f_['elapsed']:.0f}")
    if len(floors) > 1:
        w(f"  The lowest M_R,3 across the grid runs with fits: {min(floors):.3e}-{max(floors):.3e} GeV (the fits' M_I dependence).")
    w("")
    # each set
    verdicts = {}
    for name, pts in (("T7 (the box's corners)", pr["t7"]), ("T15h (the potential's spectrum)", pr["t15h"])):
        js = [judge(p_) for p_ in pts]
        n = len(pts)
        w(f"  {name}: {n} points" + (f" ({pr['unsolved']} of {pr['draws']} draws without a consistent chain)"
                                       if name.startswith("T15h") and pr["unsolved"] else ""))
        mi_q = quantiles([p_["M_I"] for p_ in pts])
        w(f"    M_I {min(p_['M_I'] for p_ in pts):.1e}-{max(p_['M_I'] for p_ in pts):.1e} GeV (1/6, 1/2, 5/6: {mi_q[0]:.1e}, {mi_q[1]:.1e},"
          f" {mi_q[2]:.1e}); ceiling C/M_I {min(p_['kappa'] for p_ in pts):.2f}-{max(p_['kappa'] for p_ in pts):.2f}")

        def cnt(f):
            return sum(1 for j_ in js if f(j_))
        rows = [("neutrinos (an admitted fit with |lambda| <= 1)", lambda j_: j_["nu"]),
                ("  some fit admitted under the ceiling", lambda j_: j_["mx"]["admitted"] > 0),
                ("proton", lambda j_: j_["proton"]),
                ("vacuum, strict", lambda j_: j_["vac"]),
                ("vacuum, with the one-loop band", lambda j_: j_["vac_band"]),
                ("neutrinos and proton", lambda j_: j_["nu"] and j_["proton"]),
                ("neutrinos, proton and vacuum (band)", lambda j_: j_["nu"] and j_["proton"] and j_["vac_band"]),
                ("neutrinos, proton and vacuum (strict)", lambda j_: j_["nu"] and j_["proton"] and j_["vac"]),
                ("proton and vacuum (strict), as T15h", lambda j_: j_["proton"] and j_["vac"])]
        for lab, f in rows:
            c_ = cnt(f)
            w(f"    {lab:48s} {c_:4d} of {n}  ({100 * c_ / n:5.1f} %)")
        nu_pts = [(p_, j_) for p_, j_ in zip(pts, js) if j_["nu"]]
        if nu_pts:
            mis = [p_["M_I"] for p_, _ in nu_pts]
            w(f"    where the neutrinos pass: M_I {min(mis):.1e}-{max(mis):.1e} GeV, tau_p {min(p_['tau_p'] for p_, _ in nu_pts):.1e}-"
              f"{max(p_['tau_p'] for p_, _ in nu_pts):.1e} yr, lambda_SM(M_I) {min(p_['lambda_SM'] for p_, _ in nu_pts):+.4f} to"
              f" {max(p_['lambda_SM'] for p_, _ in nu_pts):+.4f}; smallest lambda {min(j_['mx']['best']['lambda'] for _, j_ in nu_pts):.3g}")
        adm = [(p_, j_) for p_, j_ in zip(pts, js) if j_["mx"]["admitted"]]
        if adm:
            w(f"    where a fit is admitted: lowest M_I {min(p_['M_I'] for p_, _ in adm):.2e} GeV; tau_p there up to"
              f" {max(p_['tau_p'] for p_, _ in adm):.1e} yr; lambda_SM(M_I) at most {max(p_['lambda_SM'] for p_, _ in adm):+.4f}")
        verdicts[name[:4].strip()] = {
            "all_strict": cnt(lambda j_: j_["nu"] and j_["proton"] and j_["vac"]),
            "all_band": cnt(lambda j_: j_["nu"] and j_["proton"] and j_["vac_band"]),
            "nu_proton": cnt(lambda j_: j_["nu"] and j_["proton"]), "nu": cnt(lambda j_: j_["nu"]),
            "admitted": cnt(lambda j_: j_["mx"]["admitted"] > 0), "n": n}
        w("")
    v15, v7 = verdicts["T15h"], verdicts["T7"]
    if v15["all_strict"]:
        res = (f"{v15['all_strict']} of {v15['n']} T15h potentials keep the neutrinos (a fit under their own ceiling, |lambda| <= 1),"
               " the proton and the strict vacuum at once: with the potential's own thresholds Part U's neutrino row can go back to"
               " traded")
    elif v15["all_band"]:
        res = (f"no T15h potential keeps the neutrinos, the proton and the strict vacuum at once; {v15['all_band']} of {v15['n']} do"
               " within the vacuum's one-loop band: the neutrinos are traded only at the vacuum's theory error; Part U's row stays"
               " open")
    elif v15["nu_proton"]:
        res = (f"{v15['nu_proton']} of {v15['n']} T15h potentials keep the neutrinos and the proton, but none of them the vacuum,"
               " even with its one-loop band: the thresholds that lift M_I far enough put it above mu_0; Part U's row stays open,"
               " now with the thresholds counted")
    elif v15["nu"]:
        res = (f"{v15['nu']} of {v15['n']} T15h potentials admit a neutrino fit with |lambda| <= 1, but none with the proton"
               " allowed: Part U's row stays open, now with the thresholds counted")
    else:
        res = (f"no T15h potential admits a neutrino fit that meets the mixing test ({v15['admitted']} admit a fit under their"
               " ceiling): Part U's row stays open, now with the thresholds counted")
    res += (f"; T7's box: {v7['all_strict']} of {v7['n']} corners with all (strict), {v7['all_band']} with the band,"
            f" {v7['nu_proton']} with the neutrinos and the proton")
    w("  RESULT: " + res + ".")
    # self-checks
    h = pr["t15h"]
    q_lin = quantiles(pr["M_I_lin_all"])          # over every viable draw, as the sim (solved or not)
    add("(a) the replayed T15h draws give the sim's viable count and M_I quantiles",
        pr["draws"] == ref["viable"] and all(float(f"{a_:.1e}") == b_ for a_, b_ in zip(q_lin, ref["mi_q"])),
        f"{pr['draws']} (sim {ref['viable']}); {', '.join(f'{v_:.1e}' for v_ in q_lin)} (sim {', '.join(f'{v_:.1e}' for v_ in ref['mi_q'])})")
    dev = statistics.median(abs(math.log(p_["M_I"] / p_["M_I_lin"])) for p_ in h) if h else math.nan
    add(f"(b) full two-loop M_I against the scan's linear model, median |ln ratio| < {LIN_TOL}", dev < LIN_TOL,
        f"median {dev:.3f}, worst {max(abs(math.log(p_['M_I'] / p_['M_I_lin'])) for p_ in h):.3f}")
    t7r = (min(p_["M_I"] for p_ in pr["t7"]), max(p_["M_I"] for p_ in pr["t7"]))
    add("(c) T7's corners give the sim's PS+15 M_I range", all(float(f"{a_:.1e}") == b_ for a_, b_ in zip(t7r, ref["t7"])),
        f"{t7r[0]:.1e}-{t7r[1]:.1e} (sim {ref['t7'][0]:.1e}-{ref['t7'][1]:.1e})")
    add("(d) zero shift returns T15's chain (M_I, f_max, tau)",
        abs(z["M_I"] / 5.659e10 - 1) < 1e-3 and abs(z["f_max"] / pr["f_max_sim"] - 1) < 1e-6
        and float(f"{z['tau_p']:.1e}") == ref["tau0"],
        f"M_I {z['M_I']:.4e}, f_max {z['f_max']:.6f} (sim {pr['f_max_sim']:.6f}), tau {z['tau_p']:.1e} (sim {ref['tau0']:.1e})")
    ok_b, n_rm, n_add = C.patch_check()
    add("(e) the capped routine is the sim's with only the marked insertions", ok_b, f"{n_rm} lines replaced, {n_add} added")
    bad = [(g_["k"], q_["M_R3_GeV"]) for g_ in gr for t_ in ("type1", "type12")
           for q_ in fits[g_["k"]][t_].get("points", []) if q_["M_R3_GeV"] > fits[g_["k"]]["cap_GeV"]]
    chi_ok = all(fits[g_["k"]][t_]["chi2_min"] < cut for g_ in gr for t_ in ("type1", "type12") if fits[g_["k"]][t_]["fits"])
    add("(f) every counted fit of every grid run is under its cap, with chi^2 under the cut", not bad and chi_ok, f"{len(bad)} over")
    w("")
    w("  SELF-CHECKS")
    for n_, ok, d_ in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {n_}  ({d_})")
    w(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    w(f"  Times: points {pr['elapsed']:.0f} s; grid runs " + ", ".join(f"{g_['k']}: {fits[g_['k']]['elapsed']:.0f} s" for g_ in gr))
    w(f"Elapsed: {time.perf_counter() - t0:.1f} s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part")
    ap.add_argument("--cache", required=True)
    a = ap.parse_args()
    if a.part == "points":
        run_points(a.cache)
    elif a.part and a.part.startswith("fit:"):
        run_fit(int(a.part[4:]), a.cache)
    elif a.part:
        raise SystemExit(f"unknown part {a.part!r}")
    else:
        if not os.path.exists(os.path.join(a.cache, "points.json")):
            run_points(a.cache)
        for g_ in grid(load(a.cache, "points"))[0]:
            if not os.path.exists(os.path.join(a.cache, f"fit{g_['k']}.json")):
                run_fit(g_["k"], a.cache)
        report(a.cache)
