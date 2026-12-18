"""PS+15's vacuum at M_I at two loops, re-read with each draw's own matching ambiguity (registered before any run).

WHY. theory/ps15_vacuum_two_loop.py's full run failed four of its nine checks and its verdict line is void
(results/theory/ps15_vacuum_two_loop.txt, ROADMAP). Diagnosis after that run (smoke scripts, disclosed in ROADMAP):
  1. The matched coupling L is read from Q(h) = 4 [V(h) - V(0) - V_SM,loops(h)]/h^4 at small h, assuming
     Q = 2a/h^2 + L + c h^2. Q also carries a term e ln h^2: the full theory's light states (the Higgs, its Goldstones;
     the top and the light vectors at two loops) do not have the SM side's couplings, because the SM side is matched at
     tree level (g, g', g3, y_t) and its light quartic is the tree one. That term is a two-loop-order mismatch, but it
     grows with the critical tree quartic lambda_tree (the one-loop threshold, large where Delta's own quartic B is small
     next to the portal C, as theory/ps15_mi_matching.py already warned): about 1e-6 at lambda_tree ~ 0, 1e-4 to 4e-4 at
     |lambda_tree| ~ 0.01-0.03, 1e-2 at |lambda_tree| ~ 0.2 at one loop, and up to ten times more at two loops. Where it
     is large, "L" depends on the field values it is read at, which is what checks (f), (g) and (h) saw.
  2. For some neutrino fits the Majorana coupling f (M_R up to 4 M_I, so f up to ~2) makes Delta's radial curvature at
     the Pati-Salam vacuum negative at one loop (d^2V/ds^2 at (0, s0) < 0): there is no vacuum at s0 for that draw and
     fit, the s-minimisation leaves the valley, and the run's L for it (up to 1e19) means nothing.
The critical tree quartics lambda_tree = lt_c the run found do not depend on how L is read (they come from region I's
minimum at h >= 0.2 and region II's flow), so this script keeps them (the run's cache, read only) and re-reads L at
each one with its ambiguity, and tests the vacuum's s-curvature per draw and fit.

METHOD. Per draw and reading (B1, A1, A2) at the cached lt_c: Q on N_FIT = 8 points in ln h from h_s/8 to h_s (h_s as
before), the SM side's loops iterated as before; fitted twice, F3: 2a/h^2 + L + c h^2 and F4: 2a/h^2 + L + e ln h^2 +
c h^2. L = F3's L (the run's form, on more points), and its ambiguity delta = |L_F3 - L_F4| + max |F3 residual|: where
reading L at h ~ h_s or extrapolating the log to h ~ M_I (mu) differ, the matching itself is not settled. A draw's
critical point counts only if the run's secant converged (|min P| < 1e-6, cached), else the draw is undecided.
Stability: kappa1 = d^2 V/ds^2 at (0, s0), one loop, after the retune, for every draw with the top alone and with every
fit (at the draw's A1 lt_c); kappa2 the same at two loops for the top alone and for the run's neutrino tasks. A draw
and fit with kappa1 <= 0 has no vacuum at s0: that pair fails.
The neutrino sector, as registered before (additive): delta_nu(fit, d) = L(fit, d) - L(top, d) on the run's three draws
per fit, taken where kappa1 > 0; delta_nu(fit) their median, with ambiguity max(delta(fit, d) + delta(top, d)) plus half
their range.

READING (per potential p, reading A2; A1 and B1 reported alike). Region S as before (cached): where it fails, every draw
fails. Else per draw k and fit: unstable (kappa1 <= 0): fail; margin m = lambda_SM(M_I)_p - L(k) - delta_nu(fit),
ambiguity u = delta(k) + amb_nu(fit): pass if m > u, fail if m < -u, else undecided. The draw passes for p if some fit
passes, fails if every fit fails, else is undecided. Verdict: PASSED if some potential passes every draw (all widths);
FAILED if region S fails for every potential or every draw fails for every potential; otherwise TRADED, with the
fractions of draws decided either way.

CHECKS (tolerances set here, before the run).
  (a) the run's three-point estimator, re-run at each cached lt_c, reproduces the cached L for every draw and reading
      (< 1e-9): the cache and the code agree.
  (b) the cached min P at lt_c is reproduced on six draws (two per width, readings A1 and A2) to 1e-8.
  (c) the ambiguity covers the h range: on the three test draws (first kept per width), readings A1 and A2, L on
      [h_s/16, h_s/2] differs from L on [h_s/8, h_s] by at most the larger of the two deltas + 5e-5.
  (d) the additive neutrino model against the run's six full calculations (own couplings and M_I; those with kappa1 > 0),
      within the sum of their ambiguities + 3e-4.
  (e) kappa1 with the step halved agrees to 1e-6 on ten draw-fit pairs.
  (f) the clean case: on the w = 0.1 test draw (lt_c ~ 0), B1's and A1's delta < 1e-5.

    python theory/ps15_vacuum_two_loop_ambiguity.py --cache RUN_CACHE --out OUT --yuk YUK --fine FINE [--part P]
P: draws:J:N, nu:J:N, stab:J:N, holdout, checks; none: the report (about twenty minutes in all on four cores).
RUN_CACHE is theory/ps15_vacuum_two_loop.py's cache from its full run (read only).
"""
import argparse
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import ps15_vacuum_two_loop as V  # noqa: E402

NUMERICS = {"n_fit": 8, "fit_span": 8.0, "pmin_ok": 1e-6, "kappa_step": V.RETUNE_STEP}
N_FIT = NUMERICS["n_fit"]
READ = (("B1", 1, True), ("A1", 1, False), ("A2", 2, False))


# ====================================================================== L with its ambiguity
def h_small(pt):
    t = pt.t
    es = np.sort(np.abs(np.linalg.eigvalsh(t.s0 ** 2 * pt.Hss + pt.mass)))
    return min(V.H_SMALL, 0.2 * math.sqrt(es[V.MM.N_LIGHT_S]))


def read_l(pt, order, hs):
    """L (F3), L (F4) and F3's largest residual, on the field values hs; the SM side's loops iterated as in
    theory/ps15_vacuum_two_loop.py's profile. With three hs, F3 is that script's estimator exactly."""
    t = pt.t
    v00 = V.smin(pt, 0.0, order)[0]
    dv = np.array([V.smin(pt, float(h), order)[0] - v00 for h in hs])
    lg = np.log(hs ** 2)
    big_l, l4, res = pt.lt, math.nan, math.nan
    for _ in range(1 if pt.light_off else 2):
        sub = np.zeros(len(hs)) if pt.light_off else np.array([V.v_sm_loops(t.sm, float(h), big_l, order) for h in hs])
        q = 4 * (dv - sub) / hs ** 4
        a3 = np.stack([2 / hs ** 2, np.ones(len(hs)), hs ** 2], axis=1)
        c3 = np.linalg.lstsq(a3, q, rcond=None)[0]
        res = float(np.max(np.abs(q - a3 @ c3)))
        if len(hs) > 4:
            a4 = np.stack([2 / hs ** 2, np.ones(len(hs)), lg, hs ** 2], axis=1)
            l4 = float(np.linalg.lstsq(a4, q, rcond=None)[0][1])
        big_l = float(c3[1])
    return big_l, l4, res


def read_point(pt, order, span=(1.0, 1.0 / NUMERICS["fit_span"])):
    hs_ = h_small(pt)
    hs = np.geomspace(hs_ * span[1], hs_ * span[0], N_FIT)
    l3, l4, res = read_l(pt, order, hs)
    old = read_l(pt, order, np.array([hs_, hs_ / math.sqrt(2), hs_ / 2]))[0]
    return {"L": l3, "L4": l4, "res": res, "delta": abs(l3 - l4) + res, "L_old": old}


def kappa(t, lam, lt, order, e=None):
    """d^2 V/ds^2 at (0, s0) after the retune (order 1 or 2)."""
    e = NUMERICS["kappa_step"] if e is None else e
    pt = V.point_at(t, lam, lt, order)
    s0 = t.s0
    f = lambda s: pt.vtot(0.0, s, order)
    return (f(s0 + e) - 2 * f(s0) + f(s0 - e)) / e ** 2


# ====================================================================== the cached run
def run_cache(cache):
    scans = []
    for i_w, w in enumerate(V.WIDTHS):
        pts = []
        for f_ in sorted(os.listdir(cache)):
            if f_.startswith(f"scan{i_w}_") and f_.endswith(".json"):
                pts += V.load(cache, f_[:-5])["points"]
        for d_ in pts:
            d_["w"] = w
        scans += sorted(pts, key=lambda d_: d_["draw"])
    nu = []
    for f_ in sorted(os.listdir(cache)):
        if f_.startswith("nu_") and f_.endswith(".json"):
            nu += V.load(cache, f_[:-5])["rows"]
    return {"sel": V.load(cache, "selection"), "scans": scans, "nu": nu, "hold": V.load(cache, "holdout")["rows"],
            "rs": V.load(cache, "regionS")["rows"]}


def firsts(scans):
    """The first kept draw of each width (the run's test draws and the neutrino tasks' draws d = 0, 1, 2)."""
    out = {}
    for d_ in scans:
        i_w = V.WIDTHS.index(d_["w"])
        if i_w not in out or d_["draw"] < out[i_w]["draw"]:
            out[i_w] = d_
    return out


def part_draws(rc, out, yuk, j, n):
    sc = V.Scalars()
    t = V.base_theory(sc, rc["sel"])
    rows = []
    for i_, d_ in enumerate(rc["scans"]):
        if i_ % n != j:
            continue
        r_ = {"w": d_["w"], "draw": d_["draw"]}
        for k, order, lo in READ:
            lt = d_[k]["lt_c"]
            if not math.isfinite(lt):
                r_[k] = None
                continue
            r_[k] = read_point(V.point_at(t, d_["lam"], lt, order, lo), order)
        r_["kappa1"] = kappa(t, d_["lam"], d_["A1"]["lt_c"], 1)
        r_["kappa2"] = kappa(t, d_["lam"], d_["A2"]["lt_c"], 2)
        rows.append(r_)
        V.dump(out, f"draws_{j}of{n}", {"rows": rows})
    V.dump(out, f"draws_{j}of{n}", {"rows": rows, "complete": True})


def part_nu(rc, out, yuk, j, n):
    sc = V.Scalars()
    sel = rc["sel"]
    ref = sel["reference"]
    fi = firsts(rc["scans"])
    rows = []
    for i_, row in enumerate(rc["nu"]):
        if i_ % n != j:
            continue
        fit = row["fit"]
        t = V.Theory(sc, ref["ps"], ref["yt"], V.fit_mats(yuk, *fit), V.m_i_of_run(sel, fit[0]))
        lam = fi[row["d"]]["lam"]
        r_ = {"fit": fit, "d": row["d"]}
        for k, order, lo in READ:
            lt = row[k]["lt_c"]
            r_[k] = read_point(V.point_at(t, lam, lt, order, lo), order) if math.isfinite(lt) else None
        r_["kappa1"] = kappa(t, lam, row["A1"]["lt_c"], 1)
        r_["kappa2"] = kappa(t, lam, row["A2"]["lt_c"], 2)
        rows.append(r_)
        V.dump(out, f"nu_{j}of{n}", {"rows": rows})
    V.dump(out, f"nu_{j}of{n}", {"rows": rows, "complete": True})


def all_fits(sel):
    return sorted({tuple(f_) for p_ in sel["potentials"] for f_ in p_["fits"]})


def part_stab(rc, out, yuk, j, n):
    """kappa1 for every draw and fit (one loop, at the draw's A1 lt_c, reference couplings)."""
    sc = V.Scalars()
    sel = rc["sel"]
    ref = sel["reference"]
    rows = []
    for i_, fit in enumerate(all_fits(sel)):
        if i_ % n != j:
            continue
        t = V.Theory(sc, ref["ps"], ref["yt"], V.fit_mats(yuk, *fit), V.m_i_of_run(sel, fit[0]))
        ks = {f"{d_['w']}:{d_['draw']}": kappa(t, d_["lam"], d_["A1"]["lt_c"], 1) for d_ in rc["scans"]}
        rows.append({"fit": list(fit), "kappa1": ks})
        V.dump(out, f"stab_{j}of{n}", {"rows": rows})
    V.dump(out, f"stab_{j}of{n}", {"rows": rows, "complete": True})


def part_holdout(rc, out, yuk):
    sc = V.Scalars()
    sel = rc["sel"]
    pots = {p_["index"]: p_ for p_ in sel["potentials"]}
    fi = firsts(rc["scans"])
    rows = []
    for row in rc["hold"]:
        p_ = pots[row["index"]]
        fit = row["fit"]
        t = V.Theory(sc, p_["ps"], V.sm_yt(p_["M_I"]), V.fit_mats(yuk, *fit), p_["M_I"])
        lam = fi[row["d"]]["lam"]
        lt = row["A2"]["lt_c"]
        r_ = {"index": row["index"], "fit": fit, "d": row["d"],
              "A2": read_point(V.point_at(t, lam, lt, 2), 2) if math.isfinite(lt) else None,
              "kappa1": kappa(t, lam, lt, 1)}
        rows.append(r_)
    V.dump(out, "holdout", {"rows": rows, "complete": True})


def part_checks(rc, out, yuk):
    sc = V.Scalars()
    sel = rc["sel"]
    t = V.base_theory(sc, sel)
    res = {}
    # (b) the cached min P at lt_c, six draws
    by_w = {}
    for d_ in rc["scans"]:
        by_w.setdefault(d_["w"], []).append(d_)
    dev_b = []
    for w in V.WIDTHS:
        for d_ in by_w[w][:2]:
            for k, order in (("A1", 1), ("A2", 2)):
                r_ = d_[k]
                if r_["region"] != "I" or "pmin" not in r_:
                    continue
                br = None
                if order >= 2:
                    br = V.profile(V.point_at(t, d_["lam"], r_["lt_c"], 1), 1)[3]
                pm = V.profile(V.point_at(t, d_["lam"], r_["lt_c"], order), order, bracket=br)[1]
                dev_b.append(abs(pm - r_["pmin"]))
    res["b"] = dev_b
    # (c) the h range
    fi = firsts(rc["scans"])
    dev_c = []
    for i_w in sorted(fi):
        d_ = fi[i_w]
        for k, order in (("A1", 1), ("A2", 2)):
            pt = V.point_at(t, d_["lam"], d_[k]["lt_c"], order)
            a_ = read_point(pt, order)
            b_ = read_point(pt, order, span=(0.5, 1.0 / 16))
            dev_c.append([abs(a_["L"] - b_["L"]), max(a_["delta"], b_["delta"])])
    res["c"] = dev_c
    # (e) kappa1's step, ten pairs
    dev_e = []
    ref = sel["reference"]
    fits = all_fits(sel)
    for i_ in range(10):
        fit = fits[(7 * i_) % len(fits)]
        d_ = rc["scans"][(13 * i_) % len(rc["scans"])]
        tf = V.Theory(sc, ref["ps"], ref["yt"], V.fit_mats(yuk, *fit), V.m_i_of_run(sel, fit[0]))
        e = NUMERICS["kappa_step"]
        dev_e.append(abs(kappa(tf, d_["lam"], d_["A1"]["lt_c"], 1, e) - kappa(tf, d_["lam"], d_["A1"]["lt_c"], 1, e / 2)))
    res["e"] = dev_e
    V.dump(out, "checks", res)


# ====================================================================== the report
def gather(out, prefix):
    rows = []
    for f_ in sorted(os.listdir(out)):
        if f_.startswith(prefix + "_") and f_.endswith(".json"):
            r_ = V.load(out, f_[:-5])
            if not r_.get("complete"):
                raise SystemExit(f"{f_} is not complete")
            rows += r_["rows"]
    return rows


def report(rc, out):
    t0 = time.perf_counter()
    sel = rc["sel"]
    pots = sel["potentials"]
    draws = {(r_["w"], r_["draw"]): r_ for r_ in gather(out, "draws")}
    nu = gather(out, "nu")
    stab = {tuple(r_["fit"]): r_["kappa1"] for r_ in gather(out, "stab")}
    hold = V.load(out, "holdout")["rows"]
    ck = V.load(out, "checks")
    scans = {(d_["w"], d_["draw"]): d_ for d_ in rc["scans"]}
    fi = firsts(rc["scans"])
    lines = []
    w_ = lines.append
    bar = "=" * 110
    w_(bar)
    w_("PS+15's VACUUM AT M_I AT TWO LOOPS, RE-READ WITH EACH DRAW'S MATCHING AMBIGUITY (theory/ps15_vacuum_two_loop_ambiguity.py)")
    w_(bar)
    w_(f"  The full run of theory/ps15_vacuum_two_loop.py (its cache): {len(scans)} heavy-quartic draws, {len(rc['nu'])}"
       f" neutrino tasks, {len(rc['hold'])} full calculations; {len(pots)} potentials, {len(all_fits(sel))} fits.")
    w_("")
    w_("THE MATCHED COUPLING'S AMBIGUITY delta = |L(F3) - L(F4)| + residual, AT EACH DRAW'S CRITICAL POINT (top alone)")
    w_("-" * 110)
    ok_crit = {}
    for key, d_ in scans.items():
        ok_crit[key] = {k: (d_[k]["region"] == "II" or abs(d_[k].get("pmin", math.inf)) < NUMERICS["pmin_ok"])
                        for k, _, _ in READ}
    for w in V.WIDTHS:
        ks = [key for key in scans if key[0] == w]
        w_(f"  w = {w}: {len(ks)} draws")
        for k, _, _ in READ:
            dl = np.array([draws[key][k]["delta"] for key in ks if draws[key][k] is not None])
            lt = np.array([abs(scans[key][k]["lt_c"]) for key in ks])
            nc = sum(1 for key in ks if not ok_crit[key][k])
            w_(f"    {k}: delta 1/6, 1/2, 5/6 quantiles {V.q_(dl, 1/6):.1e} {V.q_(dl, .5):.1e} {V.q_(dl, 5/6):.1e};"
               f" |lambda_tree| median {np.median(lt):.3f}; secant not converged: {nc}")
        dd = np.array([draws[key]["A2"]["L"] - draws[key]["A1"]["L"] for key in ks])
        w_(f"    A2 - A1 quantiles {V.q_(dd, 1/6):+.1e} {V.q_(dd, .5):+.1e} {V.q_(dd, 5/6):+.1e}")
    w_("")
    w_("THE PATI-SALAM VACUUM'S s-CURVATURE kappa = d^2V/ds^2 at (0, s0)")
    w_("-" * 110)
    k1 = np.array([draws[key]["kappa1"] for key in scans])
    k2 = np.array([draws[key]["kappa2"] for key in scans])
    w_(f"  top alone: kappa1 > 0 for {int(np.sum(k1 > 0))} of {len(k1)} draws, kappa2 > 0 for {int(np.sum(k2 > 0))}")
    n_pairs = sum(len(v_) for v_ in stab.values())
    n_bad = sum(1 for v_ in stab.values() for x in v_.values() if x <= 0)
    w_(f"  with a fit (one loop): {n_pairs - n_bad} of {n_pairs} draw-fit pairs keep kappa1 > 0;"
       f" fits stable at every draw: {sum(1 for v_ in stab.values() if all(x > 0 for x in v_.values()))} of {len(stab)}")
    nk = [(r_["kappa1"] > 0, r_["kappa2"] > 0) for r_ in nu]
    w_(f"  the {len(nu)} neutrino tasks: kappa1 > 0 for {sum(a for a, _ in nk)}, kappa2 > 0 for {sum(b for _, b in nk)},"
       f" the two agree for {sum(a == b for a, b in nk)}")
    w_("")
    w_("THE NEUTRINO SECTOR (additive, where kappa1 > 0): delta_nu(fit) and its ambiguity")
    w_("-" * 110)
    dnu = {}
    for k, _, _ in READ:
        per = {}
        for r_ in nu:
            b_ = draws[(fi[r_["d"]]["w"], fi[r_["d"]]["draw"])]
            if r_["kappa1"] <= 0 or r_[k] is None or b_[k] is None:
                continue
            per.setdefault(tuple(r_["fit"]), []).append((r_[k]["L"] - b_[k]["L"], r_[k]["delta"] + b_[k]["delta"]))
        dnu[k] = {}
        for f_, v_ in per.items():
            x = np.array([a for a, _ in v_])
            dnu[k][f_] = (float(np.median(x)), max(b for _, b in v_) + (x.max() - x.min()) / 2)
        x = np.array([v_[0] for v_ in dnu[k].values()])
        u = np.array([v_[1] for v_ in dnu[k].values()])
        w_(f"  {k}: {len(x)} of {len(all_fits(sel))} fits have delta_nu; delta_nu {V.q_(x, 0):+.1e} to {V.q_(x, 1):+.1e}"
           f" (median {V.q_(x, .5):+.1e}); ambiguity median {V.q_(u, .5):.1e}, max {V.q_(u, 1):.1e}")
    w_("")
    w_("REGION S (cached): the SM's two-loop lambda_eff from 1e6 GeV to 0.2 M_I")
    w_("-" * 110)
    rs = rc["rs"]
    s_ok = {}
    for p_ in pots:
        sub = [r_ for r_ in rs if r_["h"] <= 0.2 * p_["M_I"] * (1 + 1e-9)]
        s_ok[p_["index"]] = (min(r_["leff2"] for r_ in sub) >= 0, min(r_["leff1"] for r_ in sub) >= 0)
    w_(f"  holds for {sum(a for a, _ in s_ok.values())} of {len(pots)} potentials at two loops,"
       f" {sum(b for _, b in s_ok.values())} at one loop")
    w_("")
    w_("THE VERDICT PER POTENTIAL AND DRAW: pass (margin above the ambiguity), fail, or undecided")
    w_("-" * 110)
    word = {}
    for k, order, _ in READ:
        n_all, n_none, counts = 0, 0, []
        for p_ in pots:
            s_good = s_ok[p_["index"]][0 if order == 2 else 1]
            st = []
            for key, d_ in scans.items():
                if not s_good:
                    st.append("fail")
                    continue
                if draws[key][k] is None or not ok_crit[key][k]:
                    st.append("undecided")
                    continue
                lk, uk = draws[key][k]["L"], draws[key][k]["delta"]
                fs = []
                for f_ in p_["fits"]:
                    f_ = tuple(f_)
                    if stab[f_][f"{key[0]}:{key[1]}"] <= 0:
                        fs.append("fail")
                    elif f_ not in dnu[k]:
                        fs.append("undecided")
                    else:
                        m = p_["lambda_SM"] - lk - dnu[k][f_][0]
                        u = uk + dnu[k][f_][1]
                        fs.append("pass" if m > u else "fail" if m < -u else "undecided")
                st.append("pass" if "pass" in fs else "fail" if all(x == "fail" for x in fs) else "undecided")
            c = (st.count("pass"), st.count("fail"), st.count("undecided"))
            counts.append(c)
            n_all += c[0] == len(st)
            n_none += c[1] == len(st)
        cp = np.array(counts, float) / len(scans)
        w_(f"  {k}: per potential, the fraction of draws passing {cp[:, 0].min():.2f}-{cp[:, 0].max():.2f}"
           f" (median {np.median(cp[:, 0]):.2f}), failing {cp[:, 1].min():.2f}-{cp[:, 1].max():.2f}"
           f" (median {np.median(cp[:, 1]):.2f}), undecided {cp[:, 2].min():.2f}-{cp[:, 2].max():.2f}"
           f" (median {np.median(cp[:, 2]):.2f})")
        w_(f"      every draw passes for {n_all} of {len(pots)} potentials; every draw fails for {n_none}")
        if order == 2:
            n_s2 = sum(a for a, _ in s_ok.values())
            word[k] = ("FAILED" if n_s2 == 0 or n_none == len(pots) else "PASSED" if n_all > 0 else "TRADED")
    w_(f"  RESULT: the neutrino row is {word['A2']} at two loops (reading A2) once each draw's matching ambiguity is"
       f" carried: " + {"FAILED": "no potential keeps the vacuum at any decided draw.",
                        "PASSED": "some potential keeps the vacuum at every draw, beyond the ambiguity.",
                        "TRADED": "no potential keeps the vacuum at every draw beyond the ambiguity, and not every draw fails;"
                                  " the heavy quartics and the matching ambiguity absorb it."}[word["A2"]])
    w_("")
    w_("SELF-CHECKS")
    w_("-" * 110)
    res = []

    def add(name, ok, detail):
        res.append((name, bool(ok), detail))
    dev_a = max(abs(draws[key][k]["L_old"] - scans[key][k]["L_crit"]) for key in scans for k, _, _ in READ
                if draws[key][k] is not None)
    add("(a) the run's three-point estimator at each cached lt_c reproduces the cached L (every draw and reading, 1e-9)",
        dev_a < 1e-9, f"max {dev_a:.1e}")
    add("(b) the cached min P at lt_c is reproduced (six draws, A1 and A2, 1e-8)",
        len(ck["b"]) >= 6 and max(ck["b"]) < 1e-8, f"{len(ck['b'])} compared, max {max(ck['b']):.1e}")
    add("(c) the ambiguity covers the h range: L on [h_s/16, h_s/2] within delta + 5e-5 of L on [h_s/8, h_s] (3 draws, A1, A2)",
        all(a <= b + 5e-5 for a, b in ck["c"]), "; ".join(f"{a:.1e} vs {b:.1e}" for a, b in ck["c"]))
    dev_d, n_d, n_un = [], 0, 0
    for r_ in hold:
        b_ = draws[(fi[r_["d"]]["w"], fi[r_["d"]]["draw"])]
        f_ = tuple(r_["fit"])
        if r_["kappa1"] <= 0 or r_["A2"] is None or f_ not in dnu["A2"]:
            n_un += 1
            continue
        add_l = b_["A2"]["L"] + dnu["A2"][f_][0]
        tol = r_["A2"]["delta"] + b_["A2"]["delta"] + dnu["A2"][f_][1] + 3e-4
        dev_d.append((abs(r_["A2"]["L"] - add_l), tol))
        n_d += 1
    add("(d) the additive neutrino model against the six full calculations (kappa1 > 0), within their ambiguities + 3e-4",
        n_d > 0 and all(a <= b for a, b in dev_d),
        f"{n_d} compared, {n_un} without a vacuum or delta_nu; " + "; ".join(f"{a:.1e} vs {b:.1e}" for a, b in dev_d))
    add("(e) kappa1 with the step halved agrees to 1e-6 (ten draw-fit pairs)", max(ck["e"]) < 1e-6, f"max {max(ck['e']):.1e}")
    b0 = draws[(fi[0]["w"], fi[0]["draw"])]
    add("(f) the clean case: on the w = 0.1 test draw, B1's and A1's delta < 1e-5",
        b0["B1"]["delta"] < 1e-5 and b0["A1"]["delta"] < 1e-5, f"{b0['B1']['delta']:.1e}, {b0['A1']['delta']:.1e}")
    for name, ok, detail in res:
        w_(f"  [{'PASS' if ok else 'FAIL'}] {name}  ({detail})")
    w_(bar)
    w_(f"  {sum(ok for _, ok, _ in res)}/{len(res)} checks pass")
    w_(bar)
    w_(f"Elapsed: {time.perf_counter() - t0:.0f} s")
    print("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True, help="theory/ps15_vacuum_two_loop.py's run cache (read only)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--yuk", required=True)
    ap.add_argument("--fine", required=True)
    ap.add_argument("--part")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rc = run_cache(a.cache)
    if a.part is None:
        report(rc, a.out)
        return 0
    kind, *rest = a.part.split(":")
    if kind in ("draws", "nu", "stab"):
        {"draws": part_draws, "nu": part_nu, "stab": part_stab}[kind](rc, a.out, a.yuk, int(rest[0]), int(rest[1]))
    elif kind == "holdout":
        part_holdout(rc, a.out, a.yuk)
    elif kind == "checks":
        part_checks(rc, a.out, a.yuk)
    else:
        raise SystemExit(f"unknown part {a.part}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
