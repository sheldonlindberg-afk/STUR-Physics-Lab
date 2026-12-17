"""PS+15's neutrino fits searched again with the heaviest right-handed neutrino held under the Majorana coupling's
ceiling (registered before any run).

QUESTION. T15's type I + II fits (sims/so10_flavour.py, Part Y4 at the PS+15 chain's M_I) all put M_R,3 at 12-72 M_I.
theory/ps15_majorana.py showed that the Majorana coupling (M_N = 2 f v_R) stays perturbative up to M_GUT only for
f_3(M_I) <= 0.74, so M_R,3 <= 2 f_max v_R, about 3 M_I at the chain's own v_R; Part U's neutrino row is open on that
ground. But the search that found the 62 fits never knew the ceiling: it was not asked whether fits exist below it.
Here it is asked. Does the same search, told to keep M_R,3 under the ceiling, find fits?

THE CAP. M_R,3 is fixed in GeV by each fit point (M_D is fixed by the sum rule, so m_nu = M_D M_R^-1 M_D sets M_R's
scale; seesaw_scales in the sim). T15b (sims/so10_flavour.py, so10_ps15_scan) moves v_R = M_I/g_R by scanning the
(15,2,2) mass M_15 = r M_I; each of its rows has its own couplings, so its own ceiling f_max(r) (the sim's
majorana_ceiling, the same routine Part U uses). The physical cap is the loosest one any row allows:
    C_phys = max over T15b's rows with the proton allowed of 2 f_max(r) v_R(r)    (GeV).
A fit found under C_phys then meets T15b's own test with the ceiling added: some row with the proton allowed where
M_R,3 <= 2 f_max(r) v_R(r), the 126 share it needs is below one, and the doublet mixing needs |lambda| <=
potential_lambda_max (T15b's formula, its Clebsch). The fits are made at the r = 1 chain's M_I, as T15b reuses T15's.
The vacuum is a separate condition: T15g's Higgs row needs M_15 <= 1.38 M_I, and T15b's rows above r = 1 are metastable
(its table). So a second cap, C_vac = the same maximum over the rows that are also stabilizable (as the sim prints
them), and each passing row is reported with its vacuum: a pass on a metastable row trades the neutrinos against the
vacuum and Higgs rows.

THE SEARCH. The sim's own so10_sum_rule, unchanged except for two inserted pieces (taken from its source at run time;
self-check (b) proves nothing else differs): for type I and types I + II one more residual,
max(0, ln(M_R,3/C))/CAP_WIDTH (an overshoot of CAP_WIDTH costs chi^2 = 1), and a hard filter: a counted fit has chi^2 <
survival_sigma^2 with that residual included and M_R,3 <= C. Same starts, seeds, cross-starts, polish and budgets as the
sim. Type II has no M_R and is not capped (it fails at 391 anyway). Five runs:
    baseline  the sim's so10_sum_rule itself, uncapped (must give T15's 62 fits, M_R,3/M_I 12-72: check (a));
    recovery  C = the baseline fits' median M_R,3 (fits exist below it: the capped search must find some, check (c));
    middle    C = sqrt(C_recovery C_phys);
    physical  C = C_phys;
    vacuum    C = C_vac.
Reported for each: the best chi^2 of type I and of types I + II, the fits found, their M_R,3/M_I, M_1 and delta; for
the physical and vacuum caps, T15b's test on their fits row by row.

READING. Fits under C_vac that pass T15b's test on a stabilizable row: Part U's neutrino row can go back to traded,
with these fits' delta and M_1. Fits that pass only on metastable rows (under C_phys): the neutrinos are bought with the
vacuum; the row stays open unless the vacuum row is given up. Fits under C_phys that fail it (|lambda| > 1 at every row whose ceiling admits them): the row stays open, now
on the mixing. No fits under C_phys while (c) passes: no perturbative fit exists for this search; the row stays open
on firmer ground (a search, not a proof).

LEFT OUT, STATED. The fits stay at the r = 1 chain's M_I (as T15b); f_1, f_2 and every other Yukawa in f's running
(they lower the ceiling: C_phys is an upper bound); the thresholds that could lift M_I (Part T7, up to x23); two-loop
running of f; inverted ordering.

SELF-CHECKS. (a) baseline reproduces results/sims/so10_flavour.txt's PS+15 neutrino line (fits found, M_R,3/M_I range,
type I and I + II best chi^2 to 0.1); (b) the patched routine's source equals the sim's with only the marked
insertions; (c) recovery finds at least one fit, every fit at or under its cap; (d) every counted fit of every capped
run has M_R,3 <= C and chi^2 (with the cap residual) < survival_sigma^2; (e) T15b's rows rebuilt here match the sim's
printed table (M_I, v_R at r = 1 and the last row with lambda <= 1, three digits); (f) f_max at r = 1 equals the
sim's own ceiling at the chain (0.738, to 1e-6 relative).

    python theory/ps15_capped_neutrinos.py --part baseline|recovery|middle|physical|vacuum --cache DIR   (one run each)
    python theory/ps15_capped_neutrinos.py --cache DIR                                            (missing parts, then the report)
"""
import argparse
import difflib
import inspect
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
import so10_flavour as S  # noqa: E402

CAP_WIDTH = 0.05                   # an overshoot of 5 % in M_R,3 costs chi^2 = 1 (the hard filter still holds the cap)
SIM_OUT = os.path.join(ROOT, "results", "sims", "so10_flavour.txt")
PARTS = ("baseline", "recovery", "middle", "physical", "vacuum")

# ------------------------------------------------------------------ the patched search (the sim's, plus two insertions)
_SIG_OLD = "v_ckm: List[List[complex]] | None = None, g_r: float = 1) -> Dict[str, Any]:"
_SIG_NEW = ("v_ckm: List[List[complex]] | None = None, g_r: float = 1,\n"
            "                   m_r_cap: float | None = None) -> Dict[str, Any]:")
_RES_OLD = "        return res + [(n_[\"ratio\"] - r_meas) / r_sig] + list(u[len(core) - 1:])\n"
_RES_NEW = ("        out_ = res + [(n_[\"ratio\"] - r_meas) / r_sig] + list(u[len(core) - 1:])\n"
            "        if m_r_cap is not None and kind != \"II\":   # CAPPED: one-sided wall on M_R,3\n"
            "            out_.append(max(0.0, math.log(seesaw_scales(core, kind)[\"M_R_GeV\"][2] / m_r_cap)) / CAP_WIDTH)\n"
            "        return out_\n")
_FIT_OLD = "        fits = [(neutrinos(split(u, kind)[0], kind), seesaw_scales(split(u, kind)[0], kind)) for u in fit_us]\n"
_FIT_NEW = ("        if m_r_cap is not None and kind != \"II\":   # CAPPED: a counted fit is under the cap\n"
            "            fit_us = [u for u in fit_us if seesaw_scales(split(u, kind)[0], kind)[\"M_R_GeV\"][2] <= m_r_cap]\n"
            + _FIT_OLD)
_PATCHES = ((_SIG_OLD, _SIG_NEW), (_RES_OLD, _RES_NEW), (_FIT_OLD, _FIT_NEW))


def patched_source():
    src = inspect.getsource(S.so10_sum_rule)
    new = src
    for a, b in _PATCHES:
        if new.count(a) != 1:
            raise RuntimeError(f"so10_sum_rule changed: cannot place the patch at {a.strip()[:60]!r}")
        new = new.replace(a, b)
    return src, new


def capped_sum_rule():
    _, new = patched_source()
    ns = dict(vars(S))
    ns["CAP_WIDTH"] = CAP_WIDTH
    exec(compile(new, "<so10_sum_rule, capped>", "exec"), ns)
    return ns["so10_sum_rule"]


def patch_check():
    """(b): the lines the patch removes are the marked originals, and the lines it adds are the marked insertions."""
    src, new = patched_source()
    diff = list(difflib.ndiff(src.splitlines(), new.splitlines()))
    removed = [l_[2:] for l_ in diff if l_.startswith("- ")]
    added = [l_[2:] for l_ in diff if l_.startswith("+ ")]
    olds = {l_.strip() for a, _ in _PATCHES for l_ in a.splitlines()}
    news = {l_.strip() for _, b in _PATCHES for l_ in b.splitlines()}
    return (all(l_.strip() in olds for l_ in removed) and all(l_.strip() in news for l_ in added),
            len(removed), len(added))


# ------------------------------------------------------------------ the chain, T15b's rows and the ceilings
def setup():
    steps = int(S.NUMERICS["rg_steps_per_efold"])
    grid = int(S.NUMERICS["phase_grid"])
    S._derived_vub_over_vcb()
    runner = S.FlavourRunner(S._float_inputs(), steps)
    flav = S.run_flavour([runner.mt_msbar], steps, grid)
    flav["evaluation_scales"] = [runner.mt_msbar]
    x = S._float_inputs()
    defs = S.so10_chains()
    t15 = S.solve_chain(defs["PS+15"], x, 2)
    return flav, x, defs, t15


def t15b_rows(flav, x, defs):
    """T15b's rows as so10_ps15_scan builds them (r grid, two-loop chain with the step, proton), with each row's
    Majorana ceiling."""
    a_l = S.proton_long_distance(flav["runner"], x)
    lim = S._comparison("tau_p_e_pi0")[0]
    rows, k = [], 0
    while True:
        r = 10 ** (k / S.num("t15_steps_per_decade"))
        ch = dict(defs["PS"], step=(r, defs["PS+15"]["b1"], defs["PS+15"]["b2"]), sm_step=defs["PS+15"]["sm_step"])
        q = S.solve_chain(ch, x, 2)
        if not q["consistent"] or r * q["M_I"] >= q["M_GUT"]:
            break
        g_r = math.sqrt(4 * math.pi / q["inv_alpha_MI"][2])
        tau = S.proton_lifetime(x, q["M_GUT"], q["alpha_GUT"], None, a_l, ch, q)
        mj = S.majorana_ceiling(q, "PS+15")
        rows.append({"r": r, "M_I": q["M_I"], "v_R": q["M_I"] / g_r, "M_15": r * q["M_I"], "tau_p_years": tau,
                     "proton_ok": tau > lim, "f_max": mj["f_max"], "cap_GeV": 2 * mj["f_max"] * q["M_I"] / g_r})
        k += 1
    return rows


def t15b_test(pts, rows, flav):
    """T15b's neutrino test with the ceiling: per row, the smallest lambda over the fits that the row's ceiling admits."""
    k_ = flav["runner"].v / math.sqrt(2)
    c_mix = S.ps_doublet_mixing(int(S.num("potential_seed")) + 5)["clebsch"]
    out = []
    for row in rows:
        best = None
        for p_ in pts:
            if p_["M_R3_GeV"] > row["cap_GeV"]:
                continue
            f_need = (row["v_R"] / (4 * k_ * p_["M_R_per_dm"])) ** 2 * (1 + p_["r126"] ** 2)
            if f_need >= 1:
                continue
            lam = math.sqrt(f_need / (1 - f_need)) * (row["M_15"] / row["v_R"]) ** 2 / c_mix
            if best is None or lam < best["lambda"]:
                best = {"lambda": lam, "f": f_need}
        out.append({"r": row["r"], "admitted": sum(p_["M_R3_GeV"] <= row["cap_GeV"] for p_ in pts), "best": best,
                    "ok": bool(best) and best["lambda"] <= S.num("potential_lambda_max") and row["proton_ok"]})
    return out


# ------------------------------------------------------------------ one run
def summarize(sr, m_i, cap):
    def kind(t_):
        rec = {"chi2_min": t_["chi2_min"], "fits": t_["fits_found"], "starts": t_["starts"]}
        if t_["fits_found"]:
            rec["M_R_over_M_I"] = list(t_["M_R_over_M_I_range"])
            rec["M_1_GeV"] = list(t_["M_1_range_GeV"])
            rec["delta_deg"] = list(t_["delta_deg_range"])
            rec["points"] = [{"M_R3_GeV": p_["M_R_over_M_I"] * m_i, "M_R_per_dm": p_["M_R_per_dm"], "r126": p_["r126"]}
                             for p_ in t_["fit_points"]]
        return rec
    return {"cap_GeV": cap, "M_I": m_i, "type2_chi2": sr["type2"]["chi2_min"],
            "type1": kind(sr["type1"]), "type12": kind(sr["type12"])}


def run_part(part, cache):
    t0 = time.perf_counter()
    flav, x, defs, t15 = setup()
    m_i = t15["M_I"]
    g_r = math.sqrt(4 * math.pi / t15["inv_alpha_MI"][2])
    y = S.yukawas_at_scale(flav, m_i)
    if part == "baseline":
        cap = None
        sr = S.so10_sum_rule(flav, m_i, m_i, y["masses"], y["V"], g_r)
    else:
        if part in ("physical", "middle", "vacuum"):
            rows = with_vacuum(t15b_rows(flav, x, defs))
            c_phys = max(r_["cap_GeV"] for r_ in rows if r_["proton_ok"])
            c_vac = max(r_["cap_GeV"] for r_ in rows if r_["proton_ok"] and r_["stabilizable"])
        if part in ("recovery", "middle"):
            base = load(cache, "baseline")
            if not base["type12"]["fits"]:
                raise RuntimeError("the baseline found no fits: no recovery cap (check (a) fails first)")
            c_rec = statistics.median(p_["M_R3_GeV"] for p_ in base["type12"]["points"])
        cap = {"recovery": lambda: c_rec, "middle": lambda: math.sqrt(c_rec * c_phys), "physical": lambda: c_phys,
               "vacuum": lambda: c_vac}[part]()
        sr = capped_sum_rule()(flav, m_i, m_i, y["masses"], y["V"], g_r, m_r_cap=cap)
    rec = summarize(sr, m_i, cap)
    rec["elapsed"] = time.perf_counter() - t0
    os.makedirs(cache, exist_ok=True)
    with open(os.path.join(cache, part + ".json"), "w", encoding="utf-8") as fh:
        json.dump(rec, fh)
    print(f"[{part}] done in {rec['elapsed']:.0f} s", file=sys.stderr, flush=True)


def load(cache, part):
    with open(os.path.join(cache, part + ".json"), encoding="utf-8") as fh:
        return json.load(fh)


# ------------------------------------------------------------------ the report
def sim_reference():
    txt = open(SIM_OUT, encoding="utf-8").read()
    blk = txt[txt.index("Two loops: M_I = 5.66e+10"):]
    t1 = re.search(r"type I +best chi\^2 +([\d.]+) .*?fits within 3 sigma: (\d+)", blk)
    t12 = re.search(r"types I \+ II +best chi\^2 +([\d.]+) .*?fits within 3 sigma: (\d+); M_R,3/M_I ([\d.]+)-([\d.]+)", blk)
    tab = re.findall(r"^ +([\d.]+) +([\d.e+]+) +([\d.e+]+) +([\d.e+]+) +([\d.e+]+) +(stab|meta)\. +([\d.e+]+)$",
                     txt[txt.index("T15b. The (15,2,2) mass scanned"):], re.M)
    return {"t1_chi2": float(t1.group(1)), "t1_fits": int(t1.group(2)), "t12_chi2": float(t12.group(1)),
            "t12_fits": int(t12.group(2)), "lo": float(t12.group(3)), "hi": float(t12.group(4)),
            "table": [{"r": float(a), "M_I": float(b), "v_R": float(d), "stab": g == "stab", "lambda": float(h)}
                      for a, b, c, d, e, g, h in tab]}


def with_vacuum(rows):
    """Each row's vacuum as the sim prints it (stab. or meta.; T15b's stabilizable)."""
    stab = {round(t_["r"], 1): t_["stab"] for t_ in sim_reference()["table"]}
    for r_ in rows:
        r_["stabilizable"] = stab[round(r_["r"], 1)]
    return rows


def report(cache):
    t0 = time.perf_counter()
    res = {p_: load(cache, p_) for p_ in PARTS}
    flav, x, defs, t15 = setup()
    rows = with_vacuum(t15b_rows(flav, x, defs))
    ref = sim_reference()
    m_i = res["baseline"]["M_I"]
    lam_max = S.num("potential_lambda_max")
    cut = S.num("survival_sigma") ** 2
    checks = []

    def add(name, ok, detail):
        checks.append((name, bool(ok), detail))
    w = print
    w("=" * 78)
    w("THEORY SIM: PS+15's NEUTRINO FITS WITH M_R,3 UNDER THE MAJORANA CEILING")
    w("=" * 78)
    w(f"  The chain (r = 1): M_I = {m_i:.3e} GeV. T15b's rows, each with its own ceiling f_max(r) (perturbative to M_GUT):")
    w("      r      M_I (GeV)   v_R (GeV)   tau_p (yr)  proton  vacuum   f_max    2 f_max v_R (GeV)  (/M_I at r = 1)")
    for r_ in rows:
        w(f"  {r_['r']:7.1f}   {r_['M_I']:.3e}   {r_['v_R']:.3e}   {r_['tau_p_years']:.1e}   {'ok  ' if r_['proton_ok'] else 'fail'}"
          f"   {'stab.' if r_['stabilizable'] else 'meta.'}   {r_['f_max']:.4f}   {r_['cap_GeV']:.3e}          {r_['cap_GeV'] / m_i:6.2f}")
    c_phys = max(r_["cap_GeV"] for r_ in rows if r_["proton_ok"])
    c_vac = max(r_["cap_GeV"] for r_ in rows if r_["proton_ok"] and r_["stabilizable"])
    w(f"  C_phys = {c_phys:.3e} GeV = {c_phys / m_i:.2f} M_I (the loosest row with the proton allowed);")
    w(f"  C_vac  = {c_vac:.3e} GeV = {c_vac / m_i:.2f} M_I (the loosest row with the proton allowed and the vacuum stable).")
    w("")
    w("  The searches (the sim's so10_sum_rule; capped: one-sided residual ln(M_R,3/C)/" f"{CAP_WIDTH:g} and a hard filter):")
    w("  run        cap (GeV)   cap/M_I   type I chi^2   I+II chi^2   I+II fits   M_R,3/M_I        M_1 (GeV)            delta (deg)")
    for p_ in PARTS:
        r_ = res[p_]
        t12 = r_["type12"]
        cap_txt = "none      " if r_["cap_GeV"] is None else f"{r_['cap_GeV']:.2e}"
        capm = "   -  " if r_["cap_GeV"] is None else f"{r_['cap_GeV'] / m_i:6.2f}"
        rng = (f"{t12['M_R_over_M_I'][0]:6.2f}-{t12['M_R_over_M_I'][1]:6.2f}   {t12['M_1_GeV'][0]:.1e}-{t12['M_1_GeV'][1]:.1e}"
               f"   {t12['delta_deg'][0]:.0f}-{t12['delta_deg'][1]:.0f}" if t12["fits"] else "-")
        w(f"  {p_:9s}  {cap_txt}  {capm}   {r_['type1']['chi2_min']:12.1f}   {t12['chi2_min']:10.2f}   {t12['fits']:9d}   {rng}")
    tests = {}
    for p_ in ("physical", "vacuum"):
        pts = res[p_]["type12"].get("points", []) + res[p_]["type1"].get("points", [])
        tests[p_] = t15b_test(pts, rows, flav) if pts else []
        if pts:
            w("")
            w(f"  T15b's test on the {p_} run's {len(pts)} fits, each row with its own ceiling (fits admitted, smallest lambda):")
            for t_, r_ in zip(tests[p_], rows):
                lam = f"{t_['best']['lambda']:.3g} (f = {t_['best']['f']:.1e})" if t_["best"] else "none admitted or f >= 1"
                w(f"  {r_['r']:7.1f}   {'stab.' if r_['stabilizable'] else 'meta.'}   admitted {t_['admitted']:3d}   lambda {lam}"
                  f"   {'PASSES' if t_['ok'] else 'fails'}")
    stab_of = {r_["r"]: r_["stabilizable"] for r_ in rows}
    pass_vac = [t_["r"] for p_ in ("physical", "vacuum") for t_ in tests[p_] if t_["ok"] and stab_of[t_["r"]]]
    pass_meta = sorted({t_["r"] for p_ in ("physical", "vacuum") for t_ in tests[p_] if t_["ok"] and not stab_of[t_["r"]]})
    n_phys = res["physical"]["type12"]["fits"] + res["physical"]["type1"]["fits"]
    n_vac = res["vacuum"]["type12"]["fits"] + res["vacuum"]["type1"]["fits"]
    w("")
    if pass_vac:
        src = res["vacuum"]["type12"] if res["vacuum"]["type12"]["fits"] else res["physical"]["type12"]
        verdict = (f"fits under the ceiling pass T15b's test on a stable row (r = {', '.join(f'{r:.1f}' for r in sorted(set(pass_vac)))}):"
                   " Part U's neutrino row can return to traded"
                   + (f" (delta {src['delta_deg'][0]:.0f}-{src['delta_deg'][1]:.0f} deg, M_1 {src['M_1_GeV'][0]:.1e}-"
                      f"{src['M_1_GeV'][1]:.1e} GeV)" if src["fits"] else ""))
    elif pass_meta:
        verdict = (f"{n_vac} fits under C_vac = {c_vac / m_i:.2f} M_I; {n_phys} under C_phys = {c_phys / m_i:.2f} M_I pass T15b's"
                   f" test only on metastable rows (r = {', '.join(f'{r:.1f}' for r in pass_meta)}): the neutrinos are bought"
                   " with the vacuum (T15g needs M_15 <= 1.38 M_I); Part U's row stays open")
    elif n_phys or n_vac:
        verdict = (f"{n_phys} fits under C_phys and {n_vac} under C_vac, but none passes T15b's test at a row whose ceiling"
                   f" admits it (the 126 share, or |lambda| <= {lam_max:g}): Part U's row stays open, on the doublet mixing")
    else:
        verdict = (f"no fit under C_phys = {c_phys / m_i:.2f} M_I or C_vac = {c_vac / m_i:.2f} M_I (best types I + II chi^2"
                   f" {res['physical']['type12']['chi2_min']:.1f} and {res['vacuum']['type12']['chi2_min']:.1f} against the"
                   f" cut {cut:g}): with the Majorana coupling perturbative to M_GUT this search finds no neutrino fit;"
                   " Part U's row stays open")
    w("  RESULT: " + verdict + ".")
    # self-checks
    b = res["baseline"]
    add("(a) baseline reproduces the sim's PS+15 neutrino line",
        b["type12"]["fits"] == ref["t12_fits"] and b["type1"]["fits"] == ref["t1_fits"]
        and abs(b["type1"]["chi2_min"] - ref["t1_chi2"]) < 0.1 and abs(b["type12"]["chi2_min"] - ref["t12_chi2"]) < 0.1
        and round(b["type12"]["M_R_over_M_I"][0]) == round(ref["lo"]) and round(b["type12"]["M_R_over_M_I"][1]) == round(ref["hi"]),
        f"fits {b['type12']['fits']} (sim {ref['t12_fits']}), M_R,3/M_I {b['type12'].get('M_R_over_M_I')}"
        f" (sim {ref['lo']:g}-{ref['hi']:g})")
    ok_b, n_rm, n_add = patch_check()
    add("(b) the capped routine is the sim's with only the marked insertions", ok_b, f"{n_rm} lines replaced, {n_add} added")
    rc = res["recovery"]["type12"]
    add("(c) recovery: fits below the baseline median are found again",
        rc["fits"] >= 1 and all(p_["M_R3_GeV"] <= res["recovery"]["cap_GeV"] for p_ in rc.get("points", [])),
        f"{rc['fits']} fits under {res['recovery']['cap_GeV'] / m_i:.1f} M_I")
    bad = [(p_, q_["M_R3_GeV"]) for p_ in PARTS[1:] for t_ in ("type1", "type12")
           for q_ in res[p_][t_].get("points", []) if q_["M_R3_GeV"] > res[p_]["cap_GeV"]]
    chi_ok = all(res[p_][t_]["chi2_min"] < cut for p_ in PARTS[1:] for t_ in ("type1", "type12") if res[p_][t_]["fits"])
    add("(d) every counted capped fit is under its cap, with chi^2 under the cut", not bad and chi_ok, f"{len(bad)} over")
    tab = ref["table"]
    last = max((t_ for t_ in tab if t_["lambda"] <= lam_max), key=lambda t_: t_["r"])
    mine = {round(r_["r"], 1): r_ for r_ in rows}
    dev = [abs(float(f"{mine[round(t_['r'], 1)][k_]:.2e}") / t_[k_] - 1) for t_ in (tab[0], last) for k_ in ("M_I", "v_R")]
    add("(e) T15b's rows rebuilt here match the sim's table (r = 1 and the last row with lambda <= 1)", max(dev) < 1e-9,
        f"r = 1 and {last['r']:g}, worst {max(dev):.1e}")
    f_sim = S.majorana_ceiling(t15, "PS+15")["f_max"]
    add("(f) f_max at r = 1 is the sim's ceiling at the chain", abs(rows[0]["f_max"] / f_sim - 1) < 1e-6 and abs(f_sim - 0.738) < 5e-4,
        f"{rows[0]['f_max']:.6f} vs {f_sim:.6f}")
    w("")
    w("  SELF-CHECKS")
    for n_, ok, d_ in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {n_}  ({d_})")
    w(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    w(f"  Search time: " + ", ".join(f"{p_} {res[p_]['elapsed']:.0f} s" for p_ in PARTS))
    w(f"Elapsed: {time.perf_counter() - t0:.1f} s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=PARTS)
    ap.add_argument("--cache", required=True)
    a = ap.parse_args()
    if a.part:
        run_part(a.part, a.cache)
    else:
        for p_ in PARTS:
            if not os.path.exists(os.path.join(a.cache, p_ + ".json")):
                run_part(p_, a.cache)
        report(a.cache)
