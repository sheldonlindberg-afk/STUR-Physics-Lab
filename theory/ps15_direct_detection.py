"""PS+15's dark-matter doublet under direct detection, with the resistance principle (registered before any output).

QUESTION. ps15_scored.py found that R (lambda_1(M_I) = 0 at PS+15's threshold) with the inert doublet gives a band of
Higgs masses, and that only 32 of the 473 allowed coupling points (6.8%) land within 3 sigma of the measured m_h.
Direct detection was not applied there. The repository's own T15i (sims/so10_flavour.py) shows LZ 2024 caps the
doublet's Higgs coupling, |lambda_L| = |lambda_3 + lambda_4| / 2 < 0.013 (573 GeV) to 0.068 (1776 GeV), a strip the
R2 grid (spacing 0.1 in lambda_3 and lambda_4) barely samples. Here R is evaluated along that strip with every limit
the repository has on the doublet, and the question is whether the Higgs mass R predicts there still matches.

METHOD (no new physics, no fitting). Per point (lambda_2, lambda_3, lambda_4, lambda_5 = 0):
  bounded below at the doublet's mass and perturbative and bounded to M_I, the doublet's mass from freeze-out, and
  lambda_1's shift at M_I: resistance_principle.resistance_doublet's per-point routine, rebuilt here line for line
  from its own pieces (self-check (a)); R's m_h by inverting its lambda_SM(M_I) table;
  the charged partner: m_H+ - m_H0 = sqrt(M^2 - lambda_4 v^2 / 2) - M + Delta_rad > 0 and < M / x_f (T15i's two
  conditions: the charged state must be heavier, and not so close it co-annihilates outside the relic calculation);
  Higgs-portal scattering sigma_SI = lambda_L^2 f_N^2 mu^2 m_N^2 / (pi m_h^4 M^2) (T15i's formula and inputs) against
  LZ 2024 (T15i's lz_limit: log-log through the published 90% CL points at 508, 1008, 2000 GeV).
The scan: lambda_2 over R2's five values, lambda_3 over 81 points in [-1, 1], lambda_L in {-0.01, 0, +0.01}
(inside LZ's smallest cap, so the strip is allowed by construction and checked), lambda_4 = 2 lambda_L - lambda_3.
H1's sigma (1.35 GeV) is read from results/theory/ps15_scored.txt.

HYPOTHESES AND VERDICT RULES (fixed now)
  D1  Every strip point that passes the stability and perturbativity conditions and the charged-partner conditions
      also passes LZ (the strip's premise). Reported: how many pass each condition.
  D2  (the verdict) PS+15 with its doublet, R, LZ and the charged-partner conditions: R's m_h over the points passing
      every condition is a band; pull = distance of the measured m_h from the band over H1's sigma (0 inside);
      SURVIVES iff |pull| < 3, else EXCLUDED. If no point passes every condition: EXCLUDED.
  D3  (the prediction, informational) Among the points passing every condition with |m_h - measured| < 3 sigma
      (and < 1 sigma), the ranges of the doublet's mass M, lambda_2, lambda_3 and the charged splitting; the fraction
      of passing points within 3 sigma, against ps15_scored's 6.8% without direct detection. At lambda_L = 0 the
      tree-level scattering vanishes and the electroweak loops (T15i: <= 1e-47 cm^2) set the signal; quoted, not
      recomputed.
SELF-CHECKS: (a) the rebuilt per-point routine reproduces resistance_doublet's lambda_1 shift at five R2 grid points to
1e-12 relative; (b) the LZ interpolation returns the three published limits (to 1e-12 relative: FIXED AFTER THE
FIRST RUN, which asked for exact equality and failed on the log-exp round trip's rounding; nothing else changed and
every number of that run is in the commit message); (c) the cross-section formula
gives T15i's caps, |lambda_L| < 0.013 at 573 GeV and 0.068 at 1776 GeV (two digits).
    python3 theory/ps15_direct_detection.py > results/theory/ps15_direct_detection.txt
"""
import math
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
for p_ in (ROOT, HERE, os.path.join(ROOT, "resistance")):
    sys.path.insert(0, p_)
import theory_sweep as T  # noqa: E402
import resistance_principle as RP  # noqa: E402

N_L3 = 81
LAM_L = (-0.01, 0.0, 0.01)
LZ_PTS = (508, 1008, 2000)


def lz_limit(m):
    """T15i's lz_limit (sims/so10_flavour.py), unchanged: log-log through LZ 2024 at 508, 1008, 2000 GeV."""
    pts = [(float(k), RP._comparison("sigma_SI_LZ_%d" % k)[0]) for k in LZ_PTS]
    (m1, s1), (m2, s2) = pts[:2] if m < pts[1][0] else pts[1:]
    return math.exp(math.log(s1) + (math.log(m) - math.log(m1)) * (math.log(s2) - math.log(s1))
                    / (math.log(m2) - math.log(m1)))


def setup(crit, m_i):
    """resistance_doublet's set-up, unchanged."""
    mh = RP._comparison("m_h")[0]
    big_mt, _, full = RP.anchored_state(None, mh, crit["smdr"])
    steps = int(RP.num("crit_steps_per_efold"))
    n_tab, step = int(RP.num("resistance_mh_table")), RP.num("resistance_mh_step")
    masses = [mh * (1 - k * step) for k in range(n_tab)]
    table = list(zip(masses, RP._parallel_map(lambda i: RP.lambda_at_scale(crit, masses[i], m_i), n_tab)))
    v_ew = 1 / math.sqrt(math.sqrt(2) * RP.inp("G_F"))
    return {"mh": mh, "big_mt": big_mt, "full": full, "steps": steps, "table": table, "v": v_ew,
            "lam1": mh ** 2 / (2 * v_ew ** 2), "omega": RP._comparison("Omega_c_h2")[0],
            "path": RP._sm_lambda_path(full, big_mt, m_i, steps), "m_i": m_i}


def point(s, l2, l3, l4):
    """resistance_doublet's per-point routine (its inner one()), unchanged, plus x_f."""
    floor = -math.sqrt(s["lam1"] * l2)
    if l3 / 2 <= floor or (l3 + l4) / 2 <= floor:
        return None
    q_ = 2 * RP._state_average(RP.inert_quartic_table(l3, l4, 0), range(4)) / (32 * math.pi)
    rl = RP.dm_relic_mass(RP.PS15_DM, s["omega"], q_)
    m_phi = rl["M_GeV"]
    st_m = RP.run_sm(s["full"], s["big_mt"], m_phi, 3, s["steps"])
    st = list(st_m[:4]) + [st_m[6], l2, l3, l4, 0.0]
    with_d, without, ok = RP.inert_pair(st, math.log(m_phi), math.log(s["m_i"]), s["path"])
    d_ = with_d[4] - without[4]
    return {"l2": l2, "l3": l3, "l4": l4, "M": m_phi, "x_f": rl["x_f"], "ok": ok, "dlam": d_,
            "bound": RP._invert_table(s["table"], -d_) if ok else math.nan}


def nucleon():
    x = RP._float_inputs()
    gev = x["e_charge"] * 10 ** 9
    m_nuc = (x["m_p"] + x["m_n"]) / 2 * x["c"] ** 2 / gev
    hbar_c_cm = x["h"] / (2 * math.pi) * x["c"] / gev * 100
    return x, m_nuc, hbar_c_cm


def sigma_si(lam_l, m, m_h, x, m_nuc, hbar_c_cm):
    mu = m * m_nuc / (m + m_nuc)
    return lam_l ** 2 * x["f_N_higgs"] ** 2 * mu ** 2 * m_nuc ** 2 / (math.pi * m_h ** 4 * m ** 2) * hbar_c_cm ** 2


def main():
    t0 = time.time()
    out = []
    w = out.append
    bar = "=" * 112
    crit = T.crit()
    mh_m, s_mh, _ = T.P._comparison("m_h")
    with open(os.path.join(ROOT, "results", "theory", "ps15_scored.txt"), encoding="utf-8") as fh:
        sig = float(re.search(r"R AT M_I .*?\n  m_h = [0-9.]+ \+/- ([0-9.]+) GeV", fh.read()).group(1))
    m_i = RP.solve_chain(RP.so10_chains()["PS+15"], RP._float_inputs(), 2)["M_I"]
    s = setup(crit, m_i)
    x, m_nuc, hbar_c_cm = nucleon()
    a_em, s2 = 1 / x["alpha_em_inv_MZ"], x["s2_hat_Z"]
    cw = math.sqrt(1 - s2)
    d_rad = a_em / s2 * x["M_W"] * (1 - cw) / 2 * (1 + 1 / cw)      # T15i's radiative splitting (CFS eqs. 8-9)
    w(bar)
    w("PS+15'S DARK-MATTER DOUBLET UNDER DIRECT DETECTION, WITH THE RESISTANCE PRINCIPLE")
    w(bar)
    w("measured m_h = %.2f +/- %.2f GeV; H1's sigma (ps15_scored.txt) = %.2f GeV; M_I = %.4e GeV" % (mh_m, s_mh, sig, m_i))
    w("")

    l2_grid = [RP.num("potential_lambda_max") / 2 ** k for k in range(int(RP.num("resistance_l2_halvings")))]
    l3_grid = [2 * k / (N_L3 - 1) - 1 for k in range(N_L3)]
    pts = [(l2, l3, 2 * ll - l3, ll) for l2 in l2_grid for l3 in l3_grid for ll in LAM_L]
    res = RP._parallel_map(lambda i: point(s, *pts[i][:3]), len(pts))
    n_unb = n_pert = n_chg = n_split = n_dd = 0
    passing = []
    for (l2, l3, l4, ll), r in zip(pts, res):
        if r is None:
            n_unb += 1
            continue
        if not r["ok"]:
            n_pert += 1
            continue
        m_ = r["M"]
        if m_ ** 2 - l4 * s["v"] ** 2 / 2 <= 0:
            n_chg += 1
            continue
        delta = math.sqrt(m_ ** 2 - l4 * s["v"] ** 2 / 2) - m_ + d_rad
        if delta <= 0:
            n_chg += 1
            continue
        if delta >= m_ / r["x_f"]:
            n_split += 1
            continue
        sv = sigma_si(ll, m_, mh_m, x, m_nuc, hbar_c_cm)
        if sv >= lz_limit(m_):
            n_dd += 1
            continue
        passing.append(dict(r, lam_l=ll, delta=delta, sigma_SI=sv))
    n_pts = len(pts)
    w("THE STRIP: lambda_2 in {%s}, lambda_3 over %d points in [-1, 1], lambda_L in {%s}, lambda_4 = 2 lambda_L - lambda_3"
      % (", ".join("%g" % v for v in l2_grid), N_L3, ", ".join("%g" % v for v in LAM_L)))
    w("  %d points: unbounded at the doublet's mass %d; unbounded or non-perturbative before M_I %d; charged state not "
      "heavier %d; splitting >= M/x_f %d; above LZ %d; passing every condition %d"
      % (n_pts, n_unb, n_pert, n_chg, n_split, n_dd, len(passing)))
    v1 = "HOLDS" if n_dd == 0 else "FAILS"
    w("D1  every strip point passing the other conditions also passes LZ: %s (%d above LZ)" % (v1, n_dd))
    w("")

    fin = [p for p in passing if math.isfinite(p["bound"])]
    n_low = len(passing) - len(fin)
    if fin:
        lo_b, hi_b = min(p["bound"] for p in fin), max(p["bound"] for p in fin)
        pull = 0.0 if lo_b <= mh_m <= hi_b else (mh_m - (hi_b if mh_m > hi_b else lo_b)) / sig
        v2 = "SURVIVES" if abs(pull) < 3 else "EXCLUDED"
        w("D2  R's m_h over the %d passing points: [%.2f, %.2f] GeV%s; pull %+.2f -> %s" % (
            len(passing), lo_b, hi_b, (" (%d more fall below the table, m_h far lower)" % n_low) if n_low else "",
            pull, v2))
    else:
        lo_b = hi_b = math.nan
        v2 = "EXCLUDED"
        w("D2  no point passes every condition with m_h on the table -> EXCLUDED")
    w("")

    in3 = [p for p in fin if abs(p["bound"] - mh_m) < 3 * sig]
    in1 = [p for p in fin if abs(p["bound"] - mh_m) < sig]
    frac = 100.0 * len(in3) / max(1, len(passing))
    w("D3  THE PREDICTION: points passing every condition with R's m_h within 3 sigma (%.2f GeV): %d of %d (%.1f%%; "
      "6.8%% in ps15_scored without direct detection); within 1 sigma: %d" % (3 * sig, len(in3), len(passing), frac, len(in1)))
    for lab, grp in (("within 3 sigma", in3), ("within 1 sigma", in1)):
        if grp:
            rg = lambda k: (min(p[k] for p in grp), max(p[k] for p in grp))
            w("  %s: M = %.0f-%.0f GeV; lambda_2 = %g-%g; lambda_3 = %+.3f to %+.3f; charged splitting %.2f-%.2f GeV; "
              "R's m_h %.2f-%.2f GeV" % ((lab,) + rg("M") + rg("l2") + rg("l3") + rg("delta") + rg("bound")))
    w("  at lambda_L = 0 the tree-level scattering vanishes; the electroweak loops (T15i, Klasen et al. 2013:"
      " <= 1e-47 cm^2) lie 1.7-5.1x below LZ 2024 across 573-1776 GeV")
    w("")

    checks = []
    dbl_pts = [(0.0625, 0.0, 0.0), (0.25, 0.5, -0.3), (1.0, 0.2, 0.4), (0.125, -0.2, 0.6), (0.5, 0.9, -0.9)]
    dev = 0.0
    thr = {"rows": [{"label": "SO(10) via PS+15", "mu": m_i}]}
    dbl = RP.resistance_doublet(crit, {"m_h": mh_m}, thr)
    by = {(round(r["l2"], 6), round(r["l3"], 6), round(r["l4"], 6)): r for r in dbl["rows"]}
    found = 0
    for l2, l3, l4 in dbl_pts:
        ref = by.get((round(l2, 6), round(l3, 6), round(l4, 6)))
        mine = point(s, l2, l3, l4)
        if ref is None or mine is None:
            continue
        found += 1
        dev = max(dev, abs(mine["dlam"] - ref["dlam"]) / max(abs(ref["dlam"]), 1e-30))
    checks.append(("the rebuilt per-point routine reproduces resistance_doublet's lambda_1 shift at R2 grid points",
                   found >= 3 and dev < 1e-12, "%d points, max rel dev %.1e" % (found, dev)))
    lz_dev = max(abs(lz_limit(k) / RP._comparison("sigma_SI_LZ_%d" % k)[0] - 1) for k in LZ_PTS)
    checks.append(("the LZ interpolation returns the three published limits to 1e-12 (fixed after the first run)",
                   lz_dev < 1e-12, "508, 1008, 2000 GeV, max rel dev %.1e" % lz_dev))
    caps = [math.sqrt(lz_limit(m) / sigma_si(1.0, m, mh_m, x, m_nuc, hbar_c_cm)) for m in (573.0, 1776.0)]
    checks.append(("the cross-section formula gives T15i's caps 0.013 (573 GeV) and 0.068 (1776 GeV)",
                   round(caps[0], 3) == 0.013 and round(caps[1], 3) == 0.068, "%.4f, %.4f" % tuple(caps)))
    w("SELF-CHECKS")
    w("-" * 112)
    for name, ok, det in checks:
        w("  [%s] %s (%s)" % ("PASS" if ok else "FAIL", name, det))
    w(bar)
    w("  %d/%d checks pass" % (sum(ok for _, ok, _ in checks), len(checks)))
    w(bar)
    w("Elapsed: %.1f s" % (time.time() - t0))
    print("\n".join(out))


if __name__ == "__main__":
    main()
