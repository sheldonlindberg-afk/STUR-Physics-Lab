"""A theory sim: the resistance principle, stated once and applied to every hypothesis the repository builds.

The idea behind the earlier STUR "resistance" work, restated so that it adds no free number: nature is pushed until
something resists, and the measured values sit on that wall. The walls already in the algorithm are the exact ones
(anomaly cancellation, Parts R and T, in production_v2_2.py) and one continuous one, the stability of the Higgs vacuum.
The continuous version is a condition on the Higgs quartic:

    R.  At the scale where a hypothesis's field content changes (its first threshold above the electroweak scale),
        the low-energy theory's Higgs quartic is marginal: lambda_low(threshold) = 0.

R is the boundary of the vacuum condition the repository already imposes (Part T15g: lambda_SM(M_I) > 0 whatever the
quartics), turned from an inequality into an equality: the vacuum is exactly on the edge of stability. At the Planck
mass it is Part L's criticality (Froggatt-Nielsen 1996). Nothing new is fitted: every threshold is computed by the
repository's own stages, and R then predicts one number per hypothesis, the Higgs mass.

    1. Each hypothesis's threshold (M_P; the MSSM's M_S; each SO(10) chain's two-loop M_I) is taken from its stage.
    2. m_h from lambda(threshold) = 0, Part L's central order (three-loop running, three-loop matching anchored to
       SMDR, four-loop QCD), with input errors (M_t, alpha_s, M_W at the Higgs; alpha_s, alpha_em, sin^2 theta at the
       threshold, coherently) and theory errors (the last order of each ingredient, as Part M).
    3. PS+15 with its dark-matter doublet: the doublet's portal couplings are free, so R gives a ceiling, read from
       theory/ps15_inert_theory.py's expected output.
    4. The strong form at M_P (lambda = beta_lambda = 0), which fixes m_h and M_t together (Part L).
    5. The look-elsewhere test: lambda = 0 at a scale drawn uniformly in ln mu between M_t and M_P. How often does a
       random threshold do as well as the best hypothesis, once for one draw and once for the best of as many draws as
       hypotheses were tested?

The prior range [M_t, M_P] and uniform-in-ln-mu are assumptions, stated; nothing else is chosen here.
"""
import math
import os
import re
import sys
import multiprocessing
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
import so10_flavour as S  # noqa: E402

SCAN_POINTS = 25            # numerical setting: points in ln mu for the look-elsewhere curve (M_t to M_P)
HIGGS_INPUTS = ("M_t", "alpha_s_MZ", "M_W")                       # Part L's input errors
GAUGE_INPUTS = ("alpha_s_MZ", "alpha_em_inv_MZ", "s2_hat_Z")      # what fixes the SO(10) chains' M_I
CRIT = None                                                       # Part L's criticality record, shared with workers


def _mh(task):
    """m_h from lambda(mu) = 0. task = (mu, overrides, loops, matching, qcd, anchored)."""
    mu, ov, loops, matching, qcd, anchored = task
    return S.predict_higgs_mass_nnlo(ov, mu, loops, CRIT["central"]["m_h"], matching, qcd,
                                     anchor=CRIT["smdr"] if anchored else None)["m_h"]


def _central(mu, ov=None):
    return (mu, ov, 3, 3, 4, True)


def inert_ceiling():
    with open(os.path.join(ROOT, "results", "theory", "ps15_inert_theory.txt"), encoding="utf-8") as fh:
        text = re.sub(r"\s+", " ", fh.read())
    return float(re.search(r"Criticality then predicts m_h <= ([0-9.]+) GeV", text).group(1))


def fraction_within(scan, m_h, band):
    """Fraction of the ln mu range where |m_h(lambda(mu) = 0) - m_h| <= band (linear between scan points)."""
    inside = 0.0
    for (t0, a), (t1, b) in zip(scan, scan[1:]):
        lo, hi = m_h - band, m_h + band
        # the part of [t0, t1] where the straight line from a to b lies in [lo, hi]
        if a == b:
            inside += (t1 - t0) if lo <= a <= hi else 0.0
            continue
        s0, s1 = sorted(((lo - a) / (b - a), (hi - a) / (b - a)))
        u0, u1 = max(0.0, s0), min(1.0, s1)
        if u1 > u0:
            inside += (u1 - u0) * (t1 - t0)
    return inside / (scan[-1][0] - scan[0][0])


def main():
    global CRIT
    mp = S.planck_units()["E_P_GeV"]
    CRIT = S.sm_criticality(mp)
    mh_meas, mh_err, _ = S._comparison("m_h")
    mt_meas, mt_err, _ = S._comparison("M_t") if "M_t" in S.COMPARISONS else (S.inp("M_t"), S.sig("M_t"), None)
    x0 = S._float_inputs()
    au = S.alpha_from_unification()["M_S_for_measured_alpha"]
    chains = S.so10_chains()

    # 1. thresholds, and the same thresholds with each gauge input moved by one sigma
    hyp = [("SM to M_P", "M_P", mp, {}), ("MSSM above M_S", "M_S", au["M_S_GeV"], {})]
    for nm, ch in chains.items():
        shifted = {}
        for name in GAUGE_INPUTS:
            x = dict(x0)
            x[name] = S.inp(name) + S.sig(name)
            shifted[name] = S.solve_chain(ch, x, 2)["M_I"]
        hyp.append((f"SO(10) via {nm}", "M_I", S.solve_chain(ch, x0, 2)["M_I"], shifted))

    # 2. every Higgs-mass solve, in parallel
    tasks = []
    for _, _, mu, shifted in hyp:
        tasks.append(_central(mu))
        for name in sorted(set(HIGGS_INPUTS) | set(shifted)):
            ov = {name: S.inp(name) + S.sig(name)} if name in HIGGS_INPUTS else None
            tasks.append(_central(shifted.get(name, mu), ov))
        tasks += [(mu, None, 2, 3, 4, True), (mu, None, 3, 3, 4, False), (mu, None, 3, 3, 3, True)]
    t_lo, t_hi = math.log(S.inp("M_t")), math.log(mp)
    grid = [t_lo + (t_hi - t_lo) * k / (SCAN_POINTS - 1) for k in range(SCAN_POINTS)]
    tasks += [_central(math.exp(t)) for t in grid[1:]]          # at mu = M_t itself lambda = 0 has no Higgs
    workers = min(4, os.cpu_count() or 1)
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("fork")) as pool:
        res = list(pool.map(_mh, tasks, chunksize=1))

    rows, k = [], 0
    for label, kind, mu, shifted in hyp:
        c = res[k]
        k += 1
        names = sorted(set(HIGGS_INPUTS) | set(shifted))
        d_in = {}
        for name in names:
            d_in[name] = res[k] - c
            k += 1
        run2, own, qcd3 = res[k:k + 3]
        k += 3
        s_in = math.sqrt(sum(v * v for v in d_in.values()))
        s_th = math.sqrt((c - run2) ** 2 + (c - own) ** 2 + (c - qcd3) ** 2)
        rows.append({"label": label, "kind": kind, "mu": mu, "m_h": c, "d_in": d_in, "s_in": s_in,
                     "s_th": s_th, "th": {"running": c - run2, "matching": c - own, "QCD": c - qcd3}})
    scan = [(grid[0], float("nan"))] + list(zip(grid[1:], res[k:]))
    scan = [(t, m) for t, m in scan if math.isfinite(m)]
    # the MSSM's M_S error (Part I) through the local slope dm_h/dln mu (alpha_s's correlation with M_S neglected)
    ms = [r for r in rows if r["kind"] == "M_S"][0]
    tm = math.log(ms["mu"])
    (ta, ma), (tb, mb) = min(zip(scan, scan[1:]), key=lambda p: abs((p[0][0] + p[1][0]) / 2 - tm))
    ms["slope"] = (mb - ma) / (tb - ta)
    ms["d_in"]["M_S (Part I)"] = ms["slope"] * au["ln_sigma"]
    ms["s_in"] = math.sqrt(sum(v * v for v in ms["d_in"].values()))

    for r in rows:
        r["sig_in"] = math.hypot(r["s_in"], mh_err)
        r["sig_th"] = math.sqrt(r["s_in"] ** 2 + r["s_th"] ** 2 + mh_err ** 2)
        r["pull_in"] = (r["m_h"] - mh_meas) / r["sig_in"]
        r["pull_th"] = (r["m_h"] - mh_meas) / r["sig_th"]
    ps15 = [r for r in rows if r["label"] == "SO(10) via PS+15"][0]
    ceiling = inert_ceiling()

    # 5. look-elsewhere: the best hypothesis's agreement, against a threshold placed at random in ln mu
    best = min(rows, key=lambda r: abs(r["pull_in"]))
    band = abs(best["m_h"] - mh_meas)
    f1 = fraction_within(scan, mh_meas, band)
    n_h = len(rows)
    f_n = 1 - (1 - f1) ** n_h
    f_3 = fraction_within(scan, mh_meas, 3 * best["sig_in"])
    mu_range = [math.exp(t) for t, m in scan if abs(m - mh_meas) <= 3 * best["sig_in"]]
    return {"rows": rows, "mh": mh_meas, "mh_err": mh_err, "mt": mt_meas, "mt_err": mt_err, "double": CRIT["double"],
            "ceiling": ceiling, "ps15": ps15, "scan": scan, "best": best, "band": band, "f1": f1, "fn": f_n, "n_h": n_h,
            "f3": f_3, "mu_range": (min(mu_range), max(mu_range)) if mu_range else None,
            "msbar_mp": CRIT["central"]["m_h"]}


def report(o):
    w = []
    w.append("=" * 78)
    w.append("THEORY SIM: THE RESISTANCE PRINCIPLE (THE HIGGS VACUUM ON THE EDGE AT EACH THRESHOLD)")
    w.append("=" * 78)
    w.append("  R. At a hypothesis's first threshold above the electroweak scale the Higgs quartic is marginal:")
    w.append("     lambda_low(threshold) = 0, the boundary of the vacuum condition (Part T15g), as an equality.")
    w.append("     One prediction per hypothesis, m_h; thresholds from the repository's own stages; nothing fitted.")
    w.append(f"  Measured m_h = {o['mh']:.2f} +- {o['mh_err']:.2f} GeV.")
    w.append("")
    w.append("  Hypothesis              threshold       scale (GeV)   m_h (GeV)  input err  theory err   pull (in / +th)")
    for r in o["rows"]:
        w.append(f"  {r['label']:<22}  {r['kind']:<6}  {r['mu']:>15.3e}  {r['m_h']:>10.2f}  {r['s_in']:>9.2f}  {r['s_th']:>10.2f}"
                 f"   {r['pull_in']:+6.1f} / {r['pull_th']:+5.1f}")
    w.append("")
    w.append("  Input errors, per input (GeV; alpha_s moves the Higgs and the threshold together):")
    for r in o["rows"]:
        w.append(f"    {r['label']:<22} " + ", ".join(f"{k} {v:+.2f}" for k, v in r["d_in"].items()))
    w.append("  Theory errors, the last order of each ingredient (GeV):")
    for r in o["rows"]:
        w.append(f"    {r['label']:<22} " + ", ".join(f"{k} {v:+.2f}" for k, v in r["th"].items()))
    ms = [r for r in o["rows"] if r["kind"] == "M_S"][0]
    w.append(f"  The MSSM's matching makes R an extra condition: lambda_SM(M_S) = (g^2 + g'^2)/4 cos^2 2beta + the stop")
    w.append(f"    threshold vanishes only at tan beta = 1 with X_t = 0 or X_t^2 = 12 M_S^2; its M_S error enters through")
    w.append(f"    dm_h/dln mu = {ms['slope']:.2f} GeV per e-fold there.")
    p = o["ps15"]
    w.append("")
    w.append(f"  PS+15 with its dark-matter doublet (theory/ps15_inert_theory.py): the doublet only raises lambda_1(M_I),")
    w.append(f"    so R gives a ceiling, m_h <= {o['ceiling']:.2f} GeV, against {p['m_h']:.2f} without it: the measured mass sits")
    w.append(f"    {(o['mh'] - o['ceiling']) / p['sig_in']:+.1f} sigma above the ceiling. With the doublet the hypothesis fails R.")
    d = o["double"]
    w.append(f"  The strong form at M_P (lambda = beta_lambda = 0, Part L, two-loop running): m_h = {d['m_h']:.1f} GeV and")
    w.append(f"    M_t = {d['M_t']:.1f} GeV, against {o['mh']:.2f} and {o['mt']:.2f} +- {o['mt_err']:.2f}: the top mass alone misses by"
             f" {(d['M_t'] - o['mt']) / o['mt_err']:.1f} sigma.")
    w.append("")
    w.append("  The curve R draws: m_h from lambda(mu) = 0, mu from M_t to M_P (log10 mu: m_h in GeV)")
    for t, m in o["scan"]:
        w.append(f"    {t / math.log(10):6.2f}: {m:7.2f}")
    b = o["best"]
    w.append("")
    w.append(f"  Look-elsewhere. Best hypothesis: {b['label']}, |m_h - measured| = {o['band']:.2f} GeV ({b['pull_in']:+.2f} sigma).")
    w.append(f"    A threshold drawn uniformly in ln mu over [M_t, M_P] does as well with probability {o['f1']:.3f};")
    w.append(f"    the best of {o['n_h']} such draws (as many as hypotheses tested) with probability {o['fn']:.2f}.")
    if o["mu_range"]:
        w.append(f"    Within 3 sigma of the measured mass the curve spans mu = {o['mu_range'][0]:.1e} to {o['mu_range'][1]:.1e} GeV,")
        w.append(f"    {100 * o['f3']:.0f}% of the ln mu range: the SM's lambda is so flat above ~1e10 GeV that R at any high")
        w.append("    threshold lands within a few GeV of the measured mass.")
    # R as one more row of the scorecard: each hypothesis's other failures, read from the SO(10) sim's Part U
    other = scorecard_fails()
    p_in = {r["label"]: r["pull_in"] for r in o["rows"]}
    p_in["SO(10) via PS+15"] = (o["mh"] - o["ceiling"]) / o["ps15"]["sig_in"]       # the complete hypothesis: with the doublet
    p_th = {r["label"]: r["pull_th"] for r in o["rows"]}
    p_th["SO(10) via PS+15"] = (o["mh"] - o["ceiling"]) / o["ps15"]["sig_th"]
    w.append("")
    w.append("  R as a scorecard row (3 sigma; PS+15 with its dark-matter doublet), against Part U's other failures:")
    both = []
    for r in o["rows"]:
        lab = r["label"]
        u_lab = "minimal SUSY SU(5)" if r["kind"] == "M_S" else lab
        ok_in, ok_th = abs(p_in[lab]) < 3, abs(p_th[lab]) < 3
        fails = other.get(u_lab, "?")
        rest = [f for f in fails if f != "Higgs mass"] if fails != "?" else fails
        verdict = "pass" if ok_in else ("pass with theory errors" if ok_th else "fail")
        w.append(f"    {lab:<22} R: {verdict:<24} ({p_in[lab]:+.1f} sigma)   other fails: {', '.join(rest) if rest else 'none'}")
        if ok_th and not rest:
            both.append(lab)
    w.append(f"  Hypotheses that pass R and every other condition: {', '.join(both) if both else 'none'}.")
    w.append("    The chains that pass R fail elsewhere (fermion masses, proton decay, the neutrinos); the one hypothesis")
    w.append("    that fails nothing else, PS+15, fails R once its dark-matter doublet runs. Without the doublet PS+15")
    w.append("    would match R to 0.05 GeV, but it would then have no dark matter (Parts V2, AA3).")
    w.append("    R predicts one number per hypothesis and nothing else among the continuous parameters.")
    checks = [("the central order at M_P reproduces Part L's critical Higgs mass (to 0.01 GeV)",
               abs([r for r in o["rows"] if r["kind"] == "M_P"][0]["m_h"] - o["msbar_mp"]) < 0.01),
              ("PS+15's m_h equals the repository's SM bound at M_I (theory/ps15_inert_theory.py, to 0.05 GeV)",
               abs(o["ps15"]["m_h"] - _sm_bound_inert()) < 0.05),
              ("each chain's m_h equals the SO(10) sim's lambda(M_I) = 0 value (Part T6, to 0.01 GeV)", _agrees_with_t6(o["rows"])),
              ("m_h(lambda(mu) = 0) rises monotonically from M_t to the SM's turnover", _monotone_below_peak(o["scan"])),
              ("the look-elsewhere fraction lies in [0, 1] and grows with the band",
               0 <= o["f1"] <= o["f3"] <= 1)]
    w.append("")
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    return "\n".join(w)


def scorecard_fails():
    """Each hypothesis's failed conditions in Part U of the SO(10) sim's expected output."""
    with open(os.path.join(ROOT, "results", "sims", "so10_flavour.txt"), encoding="utf-8") as fh:
        text = re.sub(r"\s+", " ", fh.read())
    out = {}
    for m in re.finditer(r"(SM to M_P|minimal SUSY SU\(5\)|SO\(10\) via [A-Z+0-9]+): fails ([^;]+);", text):
        out[m.group(1)] = [] if m.group(2).strip() == "nothing" else [f.strip() for f in m.group(2).split(",")]
    return out


def _sm_bound_inert():
    with open(os.path.join(ROOT, "results", "theory", "ps15_inert_theory.txt"), encoding="utf-8") as fh:
        text = re.sub(r"\s+", " ", fh.read())
    return float(re.search(r"SM bound at M_I \(Part T15g\): m_h >= ([0-9.]+) GeV", text).group(1))


def _agrees_with_t6(rows):
    with open(os.path.join(ROOT, "results", "sims", "so10_flavour.txt"), encoding="utf-8") as fh:
        t6 = dict(re.findall(r"^\s+(PS\+15|PS\+D|LR\+D|PS|LR)\s+M_I = [0-9.e+]+ GeV: m_h = ([0-9.]+) \+/-", fh.read(), re.M))
    mine = {r["label"][len("SO(10) via "):]: r["m_h"] for r in rows if r["kind"] == "M_I"}
    return len(t6) == len(mine) and all(abs(float(t6[k]) - v) < 0.01 for k, v in mine.items())


def _monotone_below_peak(scan):
    ms = [m for _, m in scan]
    top = ms.index(max(ms))
    return all(b > a for a, b in zip(ms[:top + 1], ms[1:top + 1]))


if __name__ == "__main__":
    import time
    t0 = time.perf_counter()
    out = report(main())
    print(out)
    print(f"Elapsed: {time.perf_counter() - t0:.1f} s")
