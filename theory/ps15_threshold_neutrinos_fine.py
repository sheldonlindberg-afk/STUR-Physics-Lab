"""PS+15's thresholds and the neutrino row, refined: a finer fit grid at the edge, and the ceiling with f_1 and f_2 in f's
running (registered before any run). A follow-up to theory/ps15_threshold_neutrinos.py, whose result stands as recorded.

QUESTION. theory/ps15_threshold_neutrinos.py found 42 of T15h's 381 potentials with the neutrinos (a capped fit under
the potential's own Majorana ceiling, T15b's mixing test passed) and the proton together, none with the strict vacuum.
Two of its stated omissions could move that count: (1) the fit grid steps by 2 in M_I, and the edge lies between
2 M_I,0 (no fits) and 4 M_I,0 (3 fits); (2) the ceiling took f_1 = f_2 = 0, while Pati-Salam's RGE is
    16 pi^2 df_i/dt = 15 f_i^3 + 2 (f_1^2 + f_2^2 + f_3^2) f_i - (45/4 g4^2 + 9/2 g_R^2) f_i
(diagonal f; theory/ps15_majorana.py: 15 f f^dag f + 2 Tr(f f^dag) f), so f_1 and f_2 lower f_3's ceiling.

THE CALCULATION. The same threshold points (T7's corners, T15h's potentials; the first script's points stage, the same
code). The fit grid in half steps, M_I,0 2^k for k = 1, 1.5, 2, 2.5, 3, each the capped search of the first script at
kappa_max M_I,k (the same kappa_max), with one more marked insertion in the sim's routine: each fit point also keeps its
three M_R (fit_points gains "M_R_GeV"; check (b)). Each point takes the grid run with the smallest M_I,k >= its M_I (the
top run above it). For each point and fit the ceiling is solved with that fit's ratios rho_i = M_i/M_3 = f_i/f_3 at M_I:
the largest f_3(M_I) with every f_i <= sqrt(4 pi) up to M_GUT, the three f_i run together at one loop on the point's
couplings (RK4, bisection; vectorised over the fits). A fit is admitted if M_R,3 <= 2 f_3,max v_R; then T15b's mixing
test at r = 1 as before.

READING. As the first script: a T15h potential with neutrinos, proton and strict vacuum puts the row back to traded on
its own; with the one-loop band only, traded at the vacuum's theory error (Part U's present reading); none: open.
Reported against the first script's counts.

LEFT OUT, STATED. The off-diagonal f (f taken diagonal in the M_R basis: f f^dag f and Tr keep it diagonal); everything
else the first script leaves out.

SELF-CHECKS. (a) with rho = 0 the vectorised ceiling equals the sim's majorana_ceiling at the zero-shift chain (1e-6
relative); (b) the routine is the sim's with only the marked insertions (the first script's two and this one);
(c) the grid runs at k = 1, 2, 3 reproduce the first script's runs there (fit counts, best chi^2 to 1e-6); (d) every
counted fit is under its run's cap with chi^2 < survival_sigma^2; (e) for every point and fit the ceiling with f_1, f_2
is at or below the one without (the trace term only adds); (f) the points are the first script's (point counts and M_I
ranges as its result file prints them).

    python theory/ps15_threshold_neutrinos_fine.py --part fit:K --cache DIR     (K in 1, 1.5, 2, 2.5, 3; points first)
    python theory/ps15_threshold_neutrinos_fine.py --cache DIR                  (missing parts, then the report)
DIR may start with the first script's points.json (the same stage); otherwise it is made here.
"""
import argparse
import difflib
import inspect
import math
import os
import sys
import re
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, HERE)
import so10_flavour as S  # noqa: E402
import ps15_capped_neutrinos as C  # noqa: E402
import ps15_threshold_neutrinos as T  # noqa: E402

GRID = (1.0, 1.5, 2.0, 2.5, 3.0)
FIRST_OUT = os.path.join(ROOT, "results", "theory", "ps15_threshold_neutrinos.txt")
N_STEPS = 4000                         # as the sim's majorana_ceiling
BETA = [float(b_) for b_ in S.so10_chains()["PS+15"]["b1"]]
_FP_OLD = ('            rec["fit_points"] = [{"r10": r_["r10"], "r126": r_["r126"], "M_R_per_dm": s_["M_R_per_dm"],\n'
           '                                  "M_R_over_M_I": s_["M_R_over_M_I"]} for (_, s_), r_ in zip(fits, ratios_)]\n')
_FP_NEW = ('            rec["fit_points"] = [{"r10": r_["r10"], "r126": r_["r126"], "M_R_per_dm": s_["M_R_per_dm"],\n'
           '                                  "M_R_over_M_I": s_["M_R_over_M_I"],\n'
           '                                  "M_R_GeV": list(s_["M_R_GeV"])}   # FINE: the three M_R kept\n'
           '                                 for (_, s_), r_ in zip(fits, ratios_)]\n')
PATCHES = C._PATCHES + ((_FP_OLD, _FP_NEW),)


def patched_source():
    src = inspect.getsource(S.so10_sum_rule)
    new = src
    for a, b in PATCHES:
        if new.count(a) != 1:
            raise RuntimeError(f"so10_sum_rule changed: cannot place the patch at {a.strip()[:60]!r}")
        new = new.replace(a, b)
    return src, new


def fine_sum_rule():
    _, new = patched_source()
    ns = dict(vars(S))
    ns["CAP_WIDTH"] = C.CAP_WIDTH
    exec(compile(new, "<so10_sum_rule, capped, fine>", "exec"), ns)
    return ns["so10_sum_rule"]


def patch_check():
    src, new = patched_source()
    diff = list(difflib.ndiff(src.splitlines(), new.splitlines()))
    removed = [l_[2:] for l_ in diff if l_.startswith("- ")]
    added = [l_[2:] for l_ in diff if l_.startswith("+ ")]
    olds = {l_.strip() for a, _ in PATCHES for l_ in a.splitlines()}
    news = {l_.strip() for _, b in PATCHES for l_ in b.splitlines()}
    return (all(l_.strip() in olds for l_ in removed) and all(l_.strip() in news for l_ in added),
            len(removed), len(added))


def tag(k):
    return f"fit{k:g}".replace(".", "p")


def grid(pts_rec):
    _, kappa = T.grid(pts_rec)
    m0 = pts_rec["M_I0"]
    return [{"k": k, "M_I": m0 * 2 ** k, "cap_GeV": kappa * m0 * 2 ** k} for k in GRID], kappa


def run_fit(k, cache):
    t0 = time.perf_counter()
    pts_rec = T.load(cache, "points")
    g_ = {r_["k"]: r_ for r_ in grid(pts_rec)[0]}
    if k not in g_:
        raise RuntimeError(f"grid run {k} is not on the grid {GRID}")
    flav, x, defs, t15, _ = T.setup()
    m_i, cap = g_[k]["M_I"], g_[k]["cap_GeV"]
    y = S.yukawas_at_scale(flav, m_i)
    sr = fine_sum_rule()(flav, m_i, m_i, y["masses"], y["V"], pts_rec["g_R0"], m_r_cap=cap)
    rec = C.summarize(sr, m_i, cap)
    for t_ in ("type1", "type12"):       # the three M_R of each fit, in the summary's order
        if sr[t_]["fits_found"]:
            for p_, q_ in zip(rec[t_]["points"], sr[t_]["fit_points"]):
                p_["M_R_GeV"] = q_["M_R_GeV"]
    rec["k"] = k
    rec["elapsed"] = time.perf_counter() - t0
    T.dump(cache, tag(k), rec)


# ------------------------------------------------------------------ the ceiling with f_1, f_2
def ceilings(pairs, n=N_STEPS):
    """f_3,max(M_I) for every (couplings, rho_1, rho_2) pair at once: all f_i <= sqrt(4 pi) up to M_GUT, one loop, RK4 in
    s = (t - t_I)/(t_GUT - t_I) with n steps, bisection (as the sim's majorana_ceiling, vectorised over pairs)."""
    k16 = 16 * math.pi ** 2
    lim = S.PERTURBATIVE_LIMIT
    inv4 = np.array([q_[0][0] for q_ in pairs])
    inv2r = np.array([q_[0][2] for q_ in pairs])
    span = np.array([q_[2] - q_[1] for q_ in pairs])
    rho = np.array([[q_[3], q_[4], 1.0] for q_ in pairs])
    b4, b2r = BETA[0], BETA[2]

    def rhs(s_, f):
        dt = s_ * span
        g4s = 4 * math.pi / (inv4 - b4 / (2 * math.pi) * dt)
        grs = 4 * math.pi / (inv2r - b2r / (2 * math.pi) * dt)
        tr = np.sum(f * f, axis=1, keepdims=True)
        gauge = (S.MAJORANA_C4 * g4s + S.MAJORANA_C2 * grs)[:, None]
        return span[:, None] * f * ((S.MAJORANA_K - 2) * f * f + 2 * tr - gauge) / k16

    def stays(f3):
        h_, s_ = 1.0 / n, 0.0
        f = rho * f3[:, None]
        ok = np.ones(len(f3), dtype=bool)
        for _ in range(n):
            k1 = rhs(s_, f)
            k2 = rhs(s_ + h_ / 2, f + h_ / 2 * k1)
            k3 = rhs(s_ + h_ / 2, f + h_ / 2 * k2)
            k4 = rhs(s_ + h_, f + h_ * k3)
            f = f + h_ / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            s_ += h_
            bad = ~np.isfinite(f).all(axis=1) | (f.max(axis=1) > lim)
            ok &= ~bad
            f[bad] = 0.0
        return ok
    lo, hi = np.zeros(len(rho)), np.full(len(rho), lim)
    for _ in range(50):
        mid = (lo + hi) / 2
        s_ = stays(mid)
        lo, hi = np.where(s_, mid, lo), np.where(s_, hi, mid)
    return lo


def couplings(p_, ch, x):
    q = S.solve_chain(ch, x, 2, p_["shift"])
    return [float(a_) for a_ in q["inv_alpha_MI"]], math.log(q["M_I"]), math.log(q["M_GUT"])


def report(cache):
    t_start = time.perf_counter()
    pr = T.load(cache, "points")
    gr, kappa = grid(pr)
    fits = {g_["k"]: T.load(cache, tag(g_["k"])) for g_ in gr}
    flav, x, defs, t15, a_l = T.setup()
    ch = defs["PS+15"]
    k_ = flav["runner"].v / math.sqrt(2)
    c_mix = S.ps_doublet_mixing(int(S.num("potential_seed")) + 5)["clebsch"]
    lam_max = S.num("potential_lambda_max")
    cut = S.num("survival_sigma") ** 2
    lim, band = pr["limit"], pr["lambda_band"]
    checks = []

    def add(name, ok, detail):
        checks.append((name, bool(ok), detail))

    def fits_for(p_):
        k = next((g_["k"] for g_ in gr if g_["M_I"] >= p_["M_I"] * (1 - 1e-12)), gr[-1]["k"])
        f_ = fits[k]
        return f_["type12"].get("points", []) + f_["type1"].get("points", [])
    w = print
    w("=" * 78)
    w("THEORY SIM: PS+15's THRESHOLDS AND THE NEUTRINO ROW, REFINED (HALF-STEP GRID, f_1 AND f_2 IN f's RUNNING)")
    w("=" * 78)
    w(f"  Points: the first script's ({len(pr['t7'])} T7 corners, {len(pr['t15h'])} T15h potentials). kappa_max = {kappa:.3f}.")
    w("  The fit grid (capped search at kappa_max M_I):")
    w("     k    M_I (GeV)    cap (GeV)    type I chi^2   I+II chi^2   fits (I, I+II)   M_R,3 lowest (GeV)   M_2/M_3, M_1/M_3 (max)   search (s)")
    for g_ in gr:
        f_ = fits[g_["k"]]
        pts = f_["type12"].get("points", []) + f_["type1"].get("points", [])
        lo = min((q_["M_R3_GeV"] for q_ in pts), default=None)
        r2 = max((q_["M_R_GeV"][1] / q_["M_R_GeV"][2] for q_ in pts), default=None)
        r1 = max((q_["M_R_GeV"][0] / q_["M_R_GeV"][2] for q_ in pts), default=None)
        w(f"  {g_['k']:4.1f}   {g_['M_I']:.3e}   {g_['cap_GeV']:.3e}   {f_['type1']['chi2_min']:12.1f}   {f_['type12']['chi2_min']:10.2f}"
          f"   {f_['type1']['fits']:4d}, {f_['type12']['fits']:4d}       {('%.3e' % lo) if lo else '   -     '}"
          f"          {('%.3f, %.4f' % (r2, r1)) if pts else '      -       '}             {f_['elapsed']:.0f}")
    w("")
    # the ceilings, per point and fit, all pairs in one vectorised bisection
    worst_up, res, pairs, owner = 0.0, {}, [], []
    sets = (("T7", pr["t7"]), ("T15h", pr["t15h"]))
    for si, (name, pts) in enumerate(sets):
        for pi, p_ in enumerate(pts):
            fl = fits_for(p_)
            if fl:
                cp = couplings(p_, ch, x)
                for fi, q_ in enumerate(fl):
                    pairs.append((cp[0], cp[1], cp[2], q_["M_R_GeV"][0] / q_["M_R_GeV"][2], q_["M_R_GeV"][1] / q_["M_R_GeV"][2]))
                    owner.append((si, pi, fi))
    f3_all = ceilings(pairs) if pairs else np.array([])
    f3_of = {o_: float(v_) for o_, v_ in zip(owner, f3_all)}
    n_pairs = len(pairs)
    for si, (name, pts) in enumerate(sets):
        out = []
        for pi, p_ in enumerate(pts):
            fl = fits_for(p_)
            rec = {"p": p_, "adm0": 0, "adm": 0, "best0": None, "best": None}
            v_r = p_["M_I"] / p_["g_R"]
            for fi, q_ in enumerate(fl):
                f3_ = f3_of[(si, pi, fi)]
                worst_up = max(worst_up, f3_ / p_["f_max"] - 1)
                f_need = (v_r / (4 * k_ * q_["M_R_per_dm"])) ** 2 * (1 + q_["r126"] ** 2)
                lam = (math.sqrt(f_need / (1 - f_need)) * (p_["M_I"] / v_r) ** 2 / c_mix) if f_need < 1 else math.inf
                for key, c_ in (("0", 2 * p_["f_max"] * v_r), ("", 2 * f3_ * v_r)):
                    if q_["M_R3_GeV"] <= c_:
                        rec["adm" + key] += 1
                        if lam < (rec["best" + key] or math.inf):
                            rec["best" + key] = lam
            rec["nu0"] = rec["best0"] is not None and rec["best0"] <= lam_max
            rec["nu"] = rec["best"] is not None and rec["best"] <= lam_max
            rec["proton"] = p_["tau_p"] > lim
            rec["vac"], rec["vac_band"] = p_["lambda_SM"] > 0, p_["lambda_SM"] > -band
            out.append(rec)
        res[name] = out
    for name, out in res.items():
        n = len(out)
        w(f"  {name}: {n} points        without f_1, f_2 (this grid)   with f_1, f_2")

        def cnt(f, key):
            return sum(1 for r_ in out if f(r_, key))
        rows = [("neutrinos", lambda r_, k: r_["nu" + k]),
                ("some fit admitted", lambda r_, k: r_["adm" + k] > 0),
                ("neutrinos and proton", lambda r_, k: r_["nu" + k] and r_["proton"]),
                ("neutrinos, proton, vacuum (band)", lambda r_, k: r_["nu" + k] and r_["proton"] and r_["vac_band"]),
                ("neutrinos, proton, vacuum (strict)", lambda r_, k: r_["nu" + k] and r_["proton"] and r_["vac"])]
        for lab, f in rows:
            a0, a1 = cnt(f, "0"), cnt(f, "")
            w(f"    {lab:36s} {a0:4d} of {n} ({100 * a0 / n:5.1f} %)     {a1:4d} of {n} ({100 * a1 / n:5.1f} %)")
        sel = [r_ for r_ in out if r_["nu"] and r_["proton"]]
        if sel:
            w(f"    with f_1, f_2, neutrinos and proton: M_I {min(r_['p']['M_I'] for r_ in sel):.2e}-{max(r_['p']['M_I'] for r_ in sel):.2e} GeV,"
              f" tau_p {min(r_['p']['tau_p'] for r_ in sel):.2e}-{max(r_['p']['tau_p'] for r_ in sel):.2e} yr, lambda_SM(M_I)"
              f" {min(r_['p']['lambda_SM'] for r_ in sel):+.4f} to {max(r_['p']['lambda_SM'] for r_ in sel):+.4f},"
              f" mixing lambda {min(r_['best'] for r_ in sel):.2g}-{max(r_['best'] for r_ in sel):.2g}")
        w("")
    first = open(FIRST_OUT, encoding="utf-8").read()
    m42 = re.search(r"T15h \(the potential's spectrum\).*?neutrinos and proton +(\d+) of", first, re.S)
    v15 = res["T15h"]
    n_np = sum(1 for r_ in v15 if r_["nu"] and r_["proton"])
    n_st = sum(1 for r_ in v15 if r_["nu"] and r_["proton"] and r_["vac"])
    n_bd = sum(1 for r_ in v15 if r_["nu"] and r_["proton"] and r_["vac_band"])
    if n_st:
        verdict = (f"{n_st} of {len(v15)} T15h potentials keep the neutrinos, the proton and the strict vacuum: the row can go back"
                   " to traded on the potential alone")
    elif n_bd:
        verdict = (f"{n_bd} of {len(v15)} T15h potentials keep the neutrinos and the proton within the vacuum's one-loop band"
                   f" (the first script: {m42.group(1) if m42 else '?'}), none with the strict vacuum: Part U's reading, traded at the"
                   " vacuum's theory error, stands")
    else:
        verdict = (f"with the finer grid and f_1, f_2, no T15h potential keeps the neutrinos and the proton ({n_np}): the trade"
                   " does not survive; the row goes back to open")
    w("  RESULT: " + verdict + ".")
    # self-checks
    z = pr["zero"]
    cz = couplings(z, ch, x)
    f0 = float(ceilings([(cz[0], cz[1], cz[2], 0.0, 0.0)])[0])
    add("(a) rho = 0 gives the sim's majorana_ceiling at the chain", abs(f0 / pr["f_max_sim"] - 1) < 1e-6,
        f"{f0:.6f} vs {pr['f_max_sim']:.6f}")
    ok_b, n_rm, n_add = patch_check()
    add("(b) the routine is the sim's with only the marked insertions", ok_b, f"{n_rm} lines replaced, {n_add} added")
    rep = []
    for k in (1.0, 2.0, 3.0):
        f_ = fits[k]
        rep.append((k, f_["type12"]["fits"], f_["type1"]["fits"], f_["type12"]["chi2_min"], f_["type1"]["chi2_min"]))
    ref = re.findall(r"^ +(\d) +[\d.e+]+ +[\d.e+]+ +([\d.]+) +([\d.]+) +(\d+), +(\d+)", first, re.M)
    ref = {float(a_): (int(e_), int(d_), float(c_), float(b_)) for a_, b_, c_, d_, e_ in ref}
    ok_c = all(k in ref and ref[k][0] == n12 and ref[k][1] == n1 and abs(ref[k][2] - round(c12, 2)) < 1e-6
               and abs(ref[k][3] - round(c1, 1)) < 1e-6 for k, n12, n1, c12, c1 in rep)
    add("(c) the runs at k = 1, 2, 3 reproduce the first script's", ok_c,
        "; ".join(f"k {k:g}: {n1}, {n12} fits (first: {ref.get(k, ('?', '?'))[1]}, {ref.get(k, ('?', '?'))[0]})" for k, n12, n1, _, _ in rep))
    bad = [(g_["k"], q_["M_R3_GeV"]) for g_ in gr for t_ in ("type1", "type12")
           for q_ in fits[g_["k"]][t_].get("points", []) if q_["M_R3_GeV"] > fits[g_["k"]]["cap_GeV"]]
    chi_ok = all(fits[g_["k"]][t_]["chi2_min"] < cut for g_ in gr for t_ in ("type1", "type12") if fits[g_["k"]][t_]["fits"])
    add("(d) every counted fit is under its run's cap, chi^2 under the cut", not bad and chi_ok, f"{len(bad)} over")
    add("(e) f_1, f_2 only lower the ceiling", worst_up <= 1e-9, f"{n_pairs} point-fit pairs, largest rise {worst_up:.1e}")
    rng_ = re.findall(r"^  (T7|T15h) \(.*?\): (\d+) points.*?\n +M_I ([\d.e+]+)-([\d.e+]+) GeV", first, re.M)
    mine = {"T7": pr["t7"], "T15h": pr["t15h"]}
    same = len(rng_) == 2 and all(int(n_) == len(mine[nm]) and float(a_) == float(f"{min(p_['M_I'] for p_ in mine[nm]):.1e}")
                                  and float(b_) == float(f"{max(p_['M_I'] for p_ in mine[nm]):.1e}") for nm, n_, a_, b_ in rng_)
    add("(f) the points are the first script's (counts and M_I ranges as it printed them)", same,
        ", ".join(f"{nm} {n_}: {a_}-{b_}" for nm, n_, a_, b_ in rng_))
    w("")
    w("  SELF-CHECKS")
    for n_, ok, d_ in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {n_}  ({d_})")
    w(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    w("  Times: grid runs " + ", ".join(f"{g_['k']:g}: {fits[g_['k']]['elapsed']:.0f} s" for g_ in gr))
    w(f"Elapsed: {time.perf_counter() - t_start:.1f} s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part")
    ap.add_argument("--cache", required=True)
    a = ap.parse_args()
    if a.part and a.part.startswith("fit:"):
        run_fit(float(a.part[4:]), a.cache)
    elif a.part:
        raise SystemExit(f"unknown part {a.part!r}")
    else:
        if not os.path.exists(os.path.join(a.cache, "points.json")):
            T.run_points(a.cache)
        for g_ in grid(T.load(a.cache, "points"))[0]:
            if not os.path.exists(os.path.join(a.cache, tag(g_["k"]) + ".json")):
                run_fit(g_["k"], a.cache)
        report(a.cache)
