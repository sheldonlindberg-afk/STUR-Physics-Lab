"""PS+15 and the resistance principle, scored by the theory sweep's engine and rules (registered before any output).

QUESTION. theory_sweep.py scored every published condition that fixes the top or Higgs mass at one high scale and
found no survivor; the closest (lambda(M_P) = 0, stability, SUSY at M_P) all ask for a Higgs about 3 GeV heavier.
The repository's own candidate, SO(10) via PS+15 with the resistance principle R (lambda_SM(M_I) = 0 at its first
threshold M_I; resistance/resistance_principle.py), was scored only in its own script with its own errors. Here it is
put through the sweep's engine (theory_sweep.state, GT.sm_at: three-loop SM running, the repo's anchored matching)
and the sweep's verdict rules, as further rows of the same wash.

INPUTS. M_I and M_GUT from resistance_principle.solve_chain (PS+15's two-loop chain solve, unchanged); the doublet's
coupling scan from resistance_principle.resistance_doublet (unchanged: 2205 grid points, the doublet's mass from its
freeze-out at each point, bounded below and perturbative to M_I). Nothing here is fitted.

HYPOTHESES AND VERDICT RULES (fixed now)
  H1  R at M_I, PS+15 without its doublet: m_h from lambda(M_I) = 0 at the measured M_t. Errors, each a separate item
      in quadrature with the measured m_h error: alpha_s +/- 1 sigma (half the difference; M_I recomputed, so alpha_s
      moves the threshold and the Higgs together); alpha_em_inv_MZ and s2_hat_Z + 1 sigma (they move M_I only); M_t
      +/- 1 sigma (half the difference); the threshold's position, M_I x 2 and M_I / 2 (half the difference; the
      sweep's M_P -> reduced M_P has no analogue at a threshold, whose matching scale is conventionally varied by 2);
      the Higgs running, three against two loops; the threshold's solve, two against one loop. Pull = (measured -
      predicted) / sigma; SURVIVES iff |pull| < 3 (the sweep's one-condition rule). Reported, not used in the verdict:
      the same with M_I / sqrt(8 pi) (the sweep's own scale variation, applied literally).
  H2  The multiple-point principle at M_I instead of M_P: lambda(M_I) = 0 and beta_lambda(M_I) = 0 predict M_t and m_h
      (the sweep's nested solve, unchanged). Errors: alpha_s +/- 1 sigma (M_I recomputed), M_I x 2 and / 2, loops three
      against two; covariance plus the measured errors; chi^2 for 2 dof; SURVIVES iff p >= 0.0027 (the sweep's rule).
  H3  Vacuum stability up to M_I: lambda > 0 on [M_t, M_I] is a lower bound on m_h, the H1 number (lambda falls
      monotonically below ~1e17 GeV, checked here); H1's sigma; pull 0 above the bound; SURVIVES iff |pull| < 3.
  H4  PS+15 with its dark-matter doublet (the complete survivor): over the allowed coupling points R gives a band of
      m_h, [lowest, ceiling]. Pull = distance of the measured m_h from the band over H1's sigma (0 inside);
      SURVIVES iff |pull| < 3. Reported: the band, and the fraction of allowed points whose m_h lies within 3 sigma
      of the measured one (how much of the coupling space the measured mass selects). Not applied: direct detection,
      which constrains lambda_3 + lambda_4 and is not in the repository's doublet scan; stated in the output.
  H5  Look-elsewhere (informational, no wash row): the fraction of ln mu in [M_t, M_P] where R's m_h lies as close to
      the measured m_h as H1's does (the sweep engine's own curve, 24 points, linear between), and the best of 7
      draws, 1 - (1 - f)^7 (seven hypotheses were offered to R in resistance_principle.py). "SIGNIFICANT" iff the
      best-of-7 probability < 0.0027, else "NOT SIGNIFICANT".
  H6  Gravity (informational, no wash row): can PS+15's heavy vectors be induced gravity's heavy sector? Supply:
      -S = 4 (24 M_GUT^2 ln(M_P^2/M_GUT^2) + 9 M_I^2 ln(M_P^2/M_I^2)) / 2 (24 vectors of SO(10)/PS at M_GUT, 9 of PS/SM
      at M_I, weight -4 each, with the generous log ln(M_P^2/m^2) in place of induced_gravity.py's ln = 2, normalised
      to it); need: 12 pi M_P^2 / 2 (induced_gravity.py's WHAT IT NEEDS). CAN iff supply >= need. Heavy scalars at
      xi = 1/6 have weight 0; heavy fermions (nu_R) have positive weight and only add to the need. PS+15 also fails
      induced_gravity.py's IG1 (the cutoff term does not cancel); stated, not re-tested.
  THE WASH: the sweep's rows (read from results/theory/theory_sweep.txt) plus H1-H4, ordered by p (one-condition pulls
  as two-sided p), and the SURVIVORS line.
SELF-CHECKS: (a) the central M_I equals resistance_principle.txt's 5.659e+10 GeV within 0.1%; (b) H1's central m_h
equals its 125.15 GeV within 0.1 GeV (two routes to the same condition); (c) the doublet scan reproduces its 473
allowed points and its ceiling 125.01 GeV within 0.02; (d) at H2's central solution both conditions hold to 1e-6 (or
it has none); (e) lambda falls monotonically on [M_t, M_I] at the central point (the premise of H3).
SOLVER (tested before registration on a case outside this test only, the existing sweep): theory_sweep's scan_root,
mh_for and nested solve, unchanged. With SWEEP_CACHE set, H2's solves are stored and resumed as in the sweep.
    python3 theory/ps15_scored.py > results/theory/ps15_scored.txt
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

P = T.P
P_CUT = T.P_CUT
N_HYP = 7


def m_i_for(over=None, loops=2):
    s = RP.solve_chain(RP.so10_chains()["PS+15"], RP._float_inputs(over or {}), loops)
    return s["M_I"], s["M_GUT"]


def r_mh(mt, over, mu, loops=3):
    return T.mh_for(lambda st: st[6], mt, over, mu, loops)


def two_sided(pull):
    return math.erfc(abs(pull) / math.sqrt(2))


def mpp_at(mu, over, loops):
    """The sweep's nested solve with the scale fixed at mu: lambda(mu) = 0 and beta_lambda(mu) = 0."""
    def fh(h, t, edge):
        st = T.state(t, h, over, mu, loops)
        if T.finite(st):
            return st[6]
        return -math.inf if h < edge else math.inf     # the sweep's fix (5)

    def ft(t, h):
        st = T.state(t, h, over, mu, loops)
        return T.beta_lambda(st, loops) if T.finite(st) else -math.inf
    cache = {}

    def h_of(t):
        if t not in cache:
            ok = [h for h in (1.0 + 44.9 * i for i in range(11)) if T.finite(T.state(t, h, over, mu, loops))]
            cache[t] = T.scan_root(lambda h: fh(h, t, ok[0]), 1.0, 450.0, 10) if ok else math.nan
        return cache[t]

    def F(t):
        h = h_of(t)
        if math.isnan(h):
            st = T.state(t, P._comparison("m_h")[0], over, mu, loops)
            return math.nan if T.finite(st) else -math.inf
        return ft(t, h)
    mt = T.scan_root(F, 60.0, 300.0, 16)
    if math.isnan(mt):
        return {"fail": "no top mass in 60-300 GeV meets both conditions"}
    mh = h_of(mt)
    st = T.state(mt, mh, over, mu, loops)
    return {"M_t": mt, "m_h": mh, "mu": mu, "res": [abs(T.beta_lambda(st, loops)), abs(st[6])]}


def sweep_wash():
    path = os.path.join(ROOT, "results", "theory", "theory_sweep.txt")
    rows = []
    with open(path, encoding="utf-8") as fh:
        txt = fh.read()
    block = txt.split("THE WASH")[1].split("SURVIVORS")[0]
    for m in re.finditer(r"^  (\S+) +p = +([0-9.e+-]+)   (.*?) +(SURVIVES|EXCLUDED)$", block, re.M):
        rows.append((float(m.group(2)), m.group(1), m.group(3).strip(), m.group(4)))
    return rows


def published(name, rx):
    with open(os.path.join(ROOT, "results", "resistance", "resistance_principle.txt"), encoding="utf-8") as fh:
        return float(re.search(rx, fh.read()).group(1))


def main():
    t0 = time.time()
    out = []
    w = out.append
    bar = "=" * 112
    crit = T.crit()
    m_p = crit["planck"]["M_P"]
    mt_m, s_mt = P.inp("M_t"), P.sig("M_t")
    mh_m, s_mh, _ = P._comparison("m_h")
    a_s, s_as = P.inp("alpha_s_MZ"), P.sig("alpha_s_MZ")
    up, dn = {"alpha_s_MZ": a_s + s_as}, {"alpha_s_MZ": a_s - s_as}
    w(bar)
    w("PS+15 AND THE RESISTANCE PRINCIPLE, SCORED BY THE SWEEP'S ENGINE AND RULES")
    w(bar)
    w("measured: M_t = %.2f +/- %.2f, m_h = %.2f +/- %.2f GeV; alpha_s = %.4f +/- %.4f" % (mt_m, s_mt, mh_m, s_mh, a_s, s_as))

    mi0, mg0 = m_i_for()
    mi_up, _ = m_i_for({"alpha_s_MZ": RP.inp("alpha_s_MZ") + RP.sig("alpha_s_MZ")})
    mi_dn, _ = m_i_for({"alpha_s_MZ": RP.inp("alpha_s_MZ") - RP.sig("alpha_s_MZ")})
    mi_em, _ = m_i_for({"alpha_em_inv_MZ": RP.inp("alpha_em_inv_MZ") + RP.sig("alpha_em_inv_MZ")})
    mi_s2, _ = m_i_for({"s2_hat_Z": RP.inp("s2_hat_Z") + RP.sig("s2_hat_Z")})
    mi_1l, _ = m_i_for(loops=1)
    w("PS+15: M_I = %.4e GeV (two-loop chain; one loop %.3e), M_GUT = %.4e GeV" % (mi0, mi_1l, mg0))
    w("  M_I with alpha_s +/- 1 sigma: %.3e / %.3e; alpha_em_inv + 1 sigma: %.3e; s2_hat_Z + 1 sigma: %.3e"
      % (mi_up, mi_dn, mi_em, mi_s2))
    w("")

    # H1 (and H3, H5's curve): one-condition solves, run in parallel
    t_lo, t_hi = math.log(mt_m), math.log(m_p)
    grid = [t_lo + (t_hi - t_lo) * k / 24 for k in range(1, 25)]
    jobs = [(mt_m, None, mi0, 3), (mt_m, up, mi_up, 3), (mt_m, dn, mi_dn, 3), (mt_m, None, mi_em, 3),
            (mt_m, None, mi_s2, 3), (mt_m + s_mt, None, mi0, 3), (mt_m - s_mt, None, mi0, 3),
            (mt_m, None, 2 * mi0, 3), (mt_m, None, mi0 / 2, 3), (mt_m, None, mi0, 2), (mt_m, None, mi_1l, 3),
            (mt_m, None, mi0 / math.sqrt(8 * math.pi), 3)]
    jobs += [(mt_m, None, math.exp(t), 3) for t in grid]
    res = P._parallel_map(lambda i: r_mh(*jobs[i]), len(jobs))
    c = res[0]
    items = [("alpha_s (M_I moved)", (res[1] - res[2]) / 2), ("alpha_em_inv (M_I)", res[3] - c),
             ("s2_hat_Z (M_I)", res[4] - c), ("M_t", (res[5] - res[6]) / 2), ("M_I x 2 / 2", (res[7] - res[8]) / 2),
             ("Higgs running 3 vs 2 loops", c - res[9]), ("M_I solve 2 vs 1 loop", c - res[10])]
    sig = math.sqrt(s_mh ** 2 + sum(v ** 2 for _, v in items))
    pull1 = (mh_m - c) / sig
    v1 = "SURVIVES" if abs(pull1) < 3 else "EXCLUDED"
    w("H1  R AT M_I (PS+15 WITHOUT ITS DOUBLET): lambda(M_I) = 0 at the measured M_t")
    w("  m_h = %.2f +/- %.2f GeV: pull %+.2f -> %s" % (c, sig, pull1, v1))
    w("  error items (GeV): " + "; ".join("%s %+.2f" % (n, v) for n, v in items) + "; measured %.2f" % s_mh)
    stress = (mh_m - res[11]) / math.sqrt(sig ** 2 + (res[11] - c) ** 2)
    w("  stress (not in the verdict): M_I / sqrt(8 pi) gives m_h = %.2f GeV; with that shift as one more item, pull %+.2f"
      % (res[11], stress))
    w("")

    # H5's curve and H3's monotonicity premise
    curve = list(zip(grid, res[12:]))
    # (e) lambda falls on [M_t, M_I]: sample lambda along the central path
    lam_path = []
    for k in range(13):
        mu = mt_m * (mi0 / mt_m) ** (k / 12) if k else mt_m * 1.0001
        lam_path.append(T.state(mt_m, c, None, mu, 3)[6])
    mono = all(b <= a for a, b in zip(lam_path, lam_path[1:]))
    w("H3  STABILITY UP TO M_I: m_h >= %.2f +/- %.2f GeV (lambda falls monotonically on [M_t, M_I]: %s)"
      % (c, sig, "yes" if mono else "NO"))
    pull3 = 0.0 if mh_m >= c else (mh_m - c) / sig
    v3 = "SURVIVES" if abs(pull3) < 3 else "EXCLUDED"
    w("  pull %+.2f -> %s" % (pull3, v3))
    w("")

    # H2: MPP at M_I
    j2 = [(None, mi0, 3), (up, mi_up, 3), (dn, mi_dn, 3), (None, 2 * mi0, 3), (None, mi0 / 2, 3), (None, mi0, 2)]
    r2 = P._parallel_map(lambda i: T.cached_job(("PS15MPP",) + tuple(map(repr, j2[i])),
                                               lambda: mpp_at(j2[i][1], j2[i][0], j2[i][2])), len(j2))
    w("H2  THE MULTIPLE-POINT PRINCIPLE AT M_I: lambda(M_I) = 0 and beta_lambda(M_I) = 0")
    c2 = r2[0]
    if "fail" in c2:
        p2, v2, d2, res_ok = 0.0, "EXCLUDED", "no solution", True
        w("  %s -> EXCLUDED (no solution)" % c2["fail"])
    else:
        res_ok = max(c2["res"]) < 1e-6
        vecs = []
        if "fail" not in r2[1] and "fail" not in r2[2]:
            vecs.append(((r2[1]["M_t"] - r2[2]["M_t"]) / 2, (r2[1]["m_h"] - r2[2]["m_h"]) / 2))
        if "fail" not in r2[3] and "fail" not in r2[4]:
            vecs.append(((r2[3]["M_t"] - r2[4]["M_t"]) / 2, (r2[3]["m_h"] - r2[4]["m_h"]) / 2))
        if "fail" not in r2[5]:
            vecs.append((c2["M_t"] - r2[5]["M_t"], c2["m_h"] - r2[5]["m_h"]))
        a = s_mt ** 2 + sum(x * x for x, _ in vecs)
        d_ = s_mh ** 2 + sum(y * y for _, y in vecs)
        b = sum(x * y for x, y in vecs)
        dt, dh = mt_m - c2["M_t"], mh_m - c2["m_h"]
        det = a * d_ - b * b
        chi2 = (d_ * dt * dt - 2 * b * dt * dh + a * dh * dh) / det
        p2 = math.exp(-chi2 / 2)
        v2 = "SURVIVES" if p2 >= P_CUT else "EXCLUDED"
        d2 = "M_t %.1f, m_h %.1f" % (c2["M_t"], c2["m_h"])
        w("  M_t = %.2f +/- %.2f, m_h = %.2f +/- %.2f GeV: pulls %+.2f, %+.2f; chi^2 = %.2f, p = %.2e -> %s"
          % (c2["M_t"], math.sqrt(a - s_mt ** 2), c2["m_h"], math.sqrt(d_ - s_mh ** 2), dt / math.sqrt(a),
             dh / math.sqrt(d_), chi2, p2, v2))
        w("  residuals at the central solution: %.1e, %.1e" % tuple(c2["res"]))
    w("")

    # H4: the doublet
    higgs = {"m_h": mh_m}
    thr = {"rows": [{"label": "SO(10) via PS+15", "mu": mi0}]}
    dbl = RP.resistance_doublet(crit, higgs, thr)
    good = [r for r in dbl["rows"] if r["ok"] and math.isfinite(r["bound"])]
    lo_b = min(r["bound"] for r in good)
    hi_b = max(r["bound"] for r in good)
    n_bad = sum(1 for r in dbl["rows"] if r["ok"] and not math.isfinite(r["bound"]))
    within = sum(1 for r in good if abs(r["bound"] - mh_m) < 3 * sig)
    pull4 = 0.0 if lo_b <= mh_m <= hi_b else (mh_m - (hi_b if mh_m > hi_b else lo_b)) / sig
    v4 = "SURVIVES" if abs(pull4) < 3 else "EXCLUDED"
    w("H4  PS+15 WITH ITS DARK-MATTER DOUBLET (the complete survivor)")
    w("  allowed coupling points: %d of %d (bounded below, perturbative to M_I, mass from freeze-out)"
      % (dbl["n_ok"], dbl["n"]))
    w("  R's m_h over them: [%.2f, %.2f] GeV%s; pull %+.2f -> %s" % (
        lo_b, hi_b, (" (%d more fall below the table, m_h far lower)" % n_bad) if n_bad else "", pull4, v4))
    w("  points within 3 sigma (%.2f GeV) of the measured m_h: %d of %d (%.1f%%)"
      % (3 * sig, within, len(good) + n_bad, 100.0 * within / max(1, len(good) + n_bad)))
    w("  not applied: direct detection (constrains lambda_3 + lambda_4; not in the repository's doublet scan)")
    w("")

    # H5: look-elsewhere
    dev = abs(c - mh_m)
    inside = 0.0
    for (ta, ma), (tb, mb) in zip(curve, curve[1:]):
        if not (math.isfinite(ma) and math.isfinite(mb)):
            continue
        lo, hi = mh_m - dev, mh_m + dev
        if ma == mb:
            inside += (tb - ta) if lo <= ma <= hi else 0.0
            continue
        s0, s1 = sorted(((lo - ma) / (mb - ma), (hi - ma) / (mb - ma)))
        u0, u1 = max(0.0, s0), min(1.0, s1)
        if u1 > u0:
            inside += (u1 - u0) * (tb - ta)
    f_le = inside / (curve[-1][0] - curve[0][0])
    best7 = 1 - (1 - f_le) ** N_HYP
    v5 = "SIGNIFICANT" if best7 < P_CUT else "NOT SIGNIFICANT"
    w("H5  LOOK-ELSEWHERE: R's curve m_h(lambda(mu) = 0), this engine (log10 mu: m_h GeV)")
    w("    " + "  ".join("%5.2f: %6.2f" % (t / math.log(10), m) for t, m in curve[::3]))
    w("  |m_h(R at M_I) - measured| = %.2f GeV; a threshold uniform in ln mu on [M_t, M_P] does as well with probability"
      " %.4f; best of %d: %.3f -> %s" % (dev, f_le, N_HYP, best7, v5))
    w("")

    # H6: gravity
    need = 12 * math.pi * m_p ** 2 / 2.0
    supply = 4 * (24 * mg0 ** 2 * math.log(m_p ** 2 / mg0 ** 2) + 9 * mi0 ** 2 * math.log(m_p ** 2 / mi0 ** 2)) / 2
    v6 = "CAN" if supply >= need else "CANNOT"
    w("H6  GRAVITY: PS+15's heavy vectors as induced gravity's heavy sector")
    w("  supply -S = %.2e GeV^2 (24 at M_GUT, 9 at M_I, generous logs); need %.2e GeV^2: ratio %.1e -> %s"
      % (supply, need, supply / need, v6))
    w("  (PS+15 also fails induced_gravity.py's IG1: its cutoff term does not cancel)")
    w("")

    # THE WASH
    rows = sweep_wash()
    rows += [(two_sided(pull1), "R@M_I", "m_h %.2f (PS+15, no doublet)" % c, v1),
             (p2, "MPP@M_I", d2, v2),
             (two_sided(pull3), "STAB@M_I", "m_h >= %.2f" % c, v3),
             (two_sided(pull4), "PS15+D", "m_h %.1f-%.1f (band)" % (lo_b, hi_b), v4)]
    rows.sort(key=lambda r: -r[0])
    w("THE WASH (the sweep's rows plus PS+15's, best first)")
    for p_, nm, d, v in rows:
        w("  %-9s p = %9.2e   %-30s %s" % (nm, p_, d, v))
    surv = [nm for _, nm, _, v in rows if v == "SURVIVES"]
    w("SURVIVORS: " + (", ".join(surv) if surv else "none"))
    w("")

    checks = []
    pub_mi = published("mi", r"SO\(10\) via PS\+15 +M_I +([0-9.e+]+)")
    pub_mh = published("mh", r"SO\(10\) via PS\+15 +M_I +[0-9.e+]+ +([0-9.]+)")
    pub_ceil = published("ceil", r"R then gives m_h <= ([0-9.]+) GeV")
    checks.append(("central M_I equals resistance_principle.txt's within 0.1%", abs(mi0 / pub_mi - 1) < 1e-3,
                   "%.4e vs %.4e" % (mi0, pub_mi)))
    checks.append(("H1's central m_h equals resistance_principle.txt's within 0.1 GeV", abs(c - pub_mh) < 0.1,
                   "%.3f vs %.2f" % (c, pub_mh)))
    checks.append(("the doublet scan reproduces 473 allowed points and the ceiling within 0.02 GeV",
                   dbl["n_ok"] == 473 and abs(hi_b - pub_ceil) < 0.02, "%d, %.3f vs %.2f" % (dbl["n_ok"], hi_b, pub_ceil)))
    checks.append(("H2's central solution meets both conditions to 1e-6 (or has none)", res_ok,
                   d2))
    checks.append(("lambda falls monotonically on [M_t, M_I] at the central point (H3's premise)", mono,
                   "%.5f -> %.5f" % (lam_path[0], lam_path[-1])))
    w("SELF-CHECKS")
    w("-" * 112)
    for name, ok, det_ in checks:
        w("  [%s] %s (%s)" % ("PASS" if ok else "FAIL", name, det_))
    w(bar)
    w("  %d/%d checks pass" % (sum(ok for _, ok, _ in checks), len(checks)))
    w(bar)
    w("Elapsed: %.1f s" % (time.time() - t0))
    print("\n".join(out))


if __name__ == "__main__":
    main()
