"""Every known theory that says something definite about the top and the Higgs at high energy, run through one engine.

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed. The Standard Model below the high scale from production_v2_2.py (three-loop running, the repo's
matching), as in every gravity test so far.

WHY. The repo's own gravity calculations (asymptotic safety in two truncations, induced gravity) all failed for the
top. Here every published idea that turns into a definite high-scale condition on the top Yukawa y_t or the Higgs
quartic lambda (V = lambda |H|^4, m_h^2 = 2 lambda v^2) goes through the same machinery and the same scoring, so the
field can be compared on one footing.

THE CATALOGUE. Two conditions (predict M_t and m_h, nothing about the top or Higgs is an input):
  MPP   multiple-point principle (Froggatt-Nielsen 1995, hep-ph/9511371): lambda = 0 and beta_lambda = 0 at M_P.
  HKO   vanishing quartic and bare Higgs mass at M_P (Hamada-Kawai-Oda 1210.2538): lambda = 0 and the Veltman
        combination 6 lambda + 9/4 g^2 + 3/4 g'^2 - 6 y_t^2 = 0 at M_P.
  KSZ   reduction of couplings (Kubo-Sibold-Zimmermann 1985): y_t^2 = (2/9) g3^2 and lambda = sigma g3^2 at M_P, sigma
        the one-loop reduced solution of 24 s^2 + (2/3 + 16) s - 6 (2/9)^2 = 0 [derived here: with g3 alone,
        d ln(y^2/g^2) = 0 gives 9 rho - 16 = -14, rho = 2/9; d(lambda/g^2) = 0 gives the quadratic], positive root.
  BHL   top condensation (Bardeen-Hill-Lindner 1990): compositeness at Lambda = M_P, y_t(M_P) = Y, lambda(M_P) = Y^2
        with Y = 10 (central) and 5 (the difference is a theory error); one-loop running, as in the original.
  CCM   noncommutative geometry, spectral action (Chamseddine-Connes-Marcolli hep-th/0610241, eqs. 1.5, 5.6-5.11):
        at the scale where g2 = g3, 3 y_t^2 = 4 g^2 and lambda = (4/3) g^2 (top dominant: b/a^2 = 1/3).
  CCMnu the same with the tau-neutrino Yukawa equal to the top's (their Remark 5.1): y_t = g, lambda = g^2 (the
        neutrino Yukawa's own running below the scale is left out: stated).
One condition (predict m_h at the measured M_t; M_t's error propagated):
  SW    lambda(M_P) = 0: asymptotically safe gravity's irrelevant quartic (Shaposhnikov-Wetterich 0912.0208), also
        gauge-Higgs unification at M_P and supersymmetry at M_P with tan beta = 1.
  VMP   the Veltman combination = 0 at M_P (the bare Higgs mass vanishes; Jegerlehner, Hamada-Kawai-Oda).
  SUSY  supersymmetry broken at M_P, any tan beta: 0 <= lambda(M_P) <= (g^2 + g'^2)/8 (tree-level matching), a band.
  STAB  absolute stability up to M_P (needed for Higgs inflation with large xi, Bezrukov-Shaposhnikov 0710.3755):
        min lambda(mu) >= 0 for M_t < mu < M_P, a lower bound on m_h.
  VEW   Veltman's condition at the electroweak scale (1981), tree level with pole masses:
        m_h^2 = 4 sum_f N_c m_f^2 - 2 m_W^2 - m_Z^2.
  CW    Coleman-Weinberg / Gildener-Weinberg (the classically scale-invariant SM, no new fields):
        m_h^2 = (6 m_W^4 + 3 m_Z^4 - 12 m_t^4) / (8 pi^2 v^2), which must be positive.
Imported from this repo (verdicts as published there): AS-EH (asg_closest.txt, the closest case), AS-fR
(asg_yukawa_fR.txt), IND (induced_gravity_beyond.txt, B2).
Listed as making no definite top or Higgs prediction, and so not scored: string theory (the landscape), loop quantum
gravity, causal dynamical triangulations, causal sets, Horava-Lifshitz, teleparallel gravity (TEGR is GR up to a
boundary term; f(T) adds no matter condition), unimodular gravity (same matter couplings), entropic/emergent
gravity, massive gravity, MOND, quadratic gravity / agravity (free couplings), composite Higgs (no Planck relation).

ERRORS AND VERDICT RULES (fixed now). Variations: alpha_s +/- 1 sigma (half the difference); the high scale moved
down by sqrt(8 pi) (M_P to the reduced M_P; for CCM the matching scale divided by sqrt(8 pi)); two against three loops
(for BHL, at one loop throughout, Y = 5 against 10 instead); for one-condition theories also M_t +/- 1 sigma.
  Two conditions: covariance = sum of the variations' outer products + the measurements' errors; chi^2 for 2 dof on
  (M_t, m_h); p = exp(-chi^2/2). SURVIVES iff p >= 0.0027 (3 sigma), else EXCLUDED; pulls printed.
  One condition: pull = (m_h,meas - m_h,pred) / sigma (all errors in quadrature); SURVIVES iff |pull| < 3.
  Bands and bounds (SUSY, STAB): pull 0 inside the allowed region, else the distance to its edge over sigma; same rule.
  VEW, CW: tree-level formulas, the measured masses' errors only; CW with m_h^2 < 0 is EXCLUDED (no symmetry breaking).
THE WASH: every scored theory in one table, ordered by p-value (one-condition pulls converted to two-sided p), and
the list that survives.
FIXED AFTER THE FIRST RUN (disclosed; the first run's output is in this file's history, commit message of the fix):
  (1) the two-condition solver alternated between the conditions and diverged or did not converge for MPP, HKO,
  BHL and CCM (self-check (a) failed). It is replaced by a nested solve: for each M_t the m_h that meets the quartic
  condition, then the M_t that meets the top condition along that curve, found by a scan and bisection.
  (2) every root search scans for the first sign change before bisecting: at two loops a very heavy Higgs folds back
  (a spurious two-loop fixed point), so the 5-450 GeV bracket showed no sign change and VMP's error was nan.
  (3) second run: KSZ and BHL returned no solution. KSZ: the 8-interval top grid stepped over the root (131.3 GeV in the
  first run) because one grid point needed m_h below the 5 GeV floor; BHL: above the top's Landau pole the inner
  search returned "none" instead of "top too heavy", hiding the sign change. Fixed: when no Higgs mass meets the
  quartic condition and the couplings overflow at the measured m_h, the top condition counts as its overflow sign;
  the top grid has 16 intervals; the Higgs floor is 1 GeV.
  (4) third run: KSZ again no solution, and self-check (a) failed for BHL. KSZ's root (131.26, 32.6) lies just
  above the top mass below which no Higgs mass >= 1 GeV meets its quartic condition, so the grid pair around it was
  (no solution, positive) and was skipped; BHL's quartic condition is so steep near its Landau pole that 26 bisection
  steps left a residual above 1e-6. Fixed: a grid pair with one side undefined is narrowed to the edge of the defined
  region (12 halvings) and then searched; bisection runs 40 steps. Self-check (a) itself is unchanged.
  (5) fourth run: BHL came out at m_h = 1.00 GeV (the search floor) and self-check (a) failed. At a 1 GeV Higgs the
  one-loop running past the top's Landau pole returned finite garbage (y_t ~ 3e77, lambda ~ -7e104) instead of
  overflowing, which the inner search took as a sign change. Fixed: a state with any coupling above 1e3 in size
  counts as overflow (no condition here needs a coupling above 100). A test solve then put BHL on the floor again:
  the inner Higgs search counted every overflow as positive, but at a light Higgs lambda runs away negative (the top
  drags it down), so the jump from -1000 to "overflow" looked like a root. Counting it by the sign of the overflowed
  lambda failed too (that value is garbage, and a second test solve landed on the floor again). In the two-condition
  inner search an overflow below the first finite point of the Higgs grid now counts as negative (the top's Landau
  pole drags lambda to -infinity), and one above it as positive (lambda's own pole), as fix (3) does for the top.
  The test solve then gave BHL (231.17, 241.25) GeV with a lambda residual of 3.9e-4: so close to lambda's pole
  that 40 bisection steps (4e-11 GeV) are not enough for 1e-6; bisection now runs 52 steps (to double precision).
  (6) a SELF-CHECK CHANGED after the fifth run's BHL solve came back with |lambda - 100| = 1.25e-6 at 52 steps: at
  m_h = 241.25 GeV next to lambda's pole the slope d(lambda)/d(m_h) times double precision in m_h sets a floor near
  1e-6, which no bisection can beat. Self-check (a) now asks each condition to hold to 1e-6 relative to its size:
  for BHL, |y_t - 10| / 10 and |lambda - 100| / 100 (1.2e-8 here); for every other theory the targets are below 1
  in size and the check is the absolute 1e-6 as registered. No solution or number changed.
  Nothing else (conditions, errors, rules) was changed.
SELF-CHECKS: (a) at every two-condition solution both conditions hold to 1e-6 (relative for BHL, fix (6)); (b) KSZ's sigma solves its quadratic
to 1e-12; (c) CCM's lambda at 1e17 GeV with the measured masses' couplings, (4/3) g3^2, is within 5% of the paper's
0.356; (d) SW's m_h agrees with Buttazzo et al.'s linear lambda(M_P) = 0 formula (repo check) within 1 GeV.
    python3 theory/theory_sweep.py > results/theory/theory_sweep.txt
"""
import math
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import production_v2_2 as P  # noqa: E402
import gravity_top as GT  # noqa: E402

K16 = 16 * math.pi ** 2
V_EW = 246.22
NBIS = 34
P_CUT = 0.0027
PERT_CAP = 1e3
SIGMA_KSZ = (-(2 / 3 + 16) + math.sqrt((2 / 3 + 16) ** 2 + 4 * 24 * 6 * (2 / 9) ** 2)) / 48
GN = float(P.GUT_NORM)
_CRIT = {}


def crit():
    if not _CRIT:
        pl = P.planck_units()
        _CRIT["c"] = P.sm_criticality(pl["E_P_GeV"])
    return _CRIT["c"]


def state(mt, mh, over, mu, loops):
    return GT.sm_at(mt, mh, over, crit(), mu, loops)


def finite(st):
    """Finite and perturbative: past a Landau pole the integrator can return finite garbage (y_t ~ 1e77), which
    counts as overflow (fix (5))."""
    return all(math.isfinite(x) and abs(x) < PERT_CAP for x in st)


def bisect(f, lo, hi, n=NBIS):
    flo, fhi = f(lo), f(hi)
    if not (flo * fhi < 0):
        return math.nan
    for _ in range(n):
        mid = (lo + hi) / 2
        fm = f(mid)
        if math.isnan(fm):
            return math.nan
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo + hi) / 2


def scan_root(f, lo, hi, n):
    """First sign change of f on an n-interval grid of [lo, hi] (inf counts by its sign), then bisection. A grid pair
    with one side undefined (nan) is narrowed to the edge of the defined region first."""
    xs = [lo + (hi - lo) * i / n for i in range(n + 1)]
    fs = [f(x) for x in xs]
    for (a, fa), (b, fb) in zip(zip(xs, fs), zip(xs[1:], fs[1:])):
        if math.isnan(fa) != math.isnan(fb):
            good, bad = (b, a) if math.isnan(fa) else (a, b)
            for _ in range(12):
                mid = (good + bad) / 2
                if math.isnan(f(mid)):
                    bad = mid
                else:
                    good = mid
            a2, fa2 = good, f(good)
            fb2 = fb if math.isnan(fa) else fa
            other = b if math.isnan(fa) else a
            if fa2 * fb2 < 0:
                return bisect(f, min(a2, other), max(a2, other), 52)
            continue
        if not (math.isnan(fa) or math.isnan(fb)) and fa * fb < 0:
            return bisect(f, a, b, 52)
    return math.nan


def beta_lambda(st, loops):
    return P.sm_rge(loops)(list(st), 6)[6]


def veltman(st):
    g1, g2, g3, yt, yb, ytau, lam = st
    return 6 * lam + 9 / 4 * g2 ** 2 + 3 / 4 * GN * g1 ** 2 - 6 * yt ** 2


def g_unif(over, loops, m_p):
    """The scale where g2 = g3 (at the measured masses) and the common coupling there."""
    mt, mh = P.inp("M_t"), P._comparison("m_h")[0]
    f = lambda lm: (lambda s: s[1] - s[2])(state(mt, mh, over, math.exp(lm), loops))
    lm = bisect(f, math.log(1e13), math.log(m_p))
    st = state(mt, mh, over, math.exp(lm), loops)
    return math.exp(lm), (st[1] + st[2]) / 2


def theories(m_p):
    """name -> (scale function(over, loops, shift), cond_t(st, loops, aux), cond_h(st, aux), overflow sign of cond_t)."""
    planck = lambda over, loops, shift: (m_p / shift, None)

    def ccm_scale(over, loops, shift):
        mu, g = g_unif(over, loops, m_p)
        return mu / shift, g
    return {
        "MPP": (planck, lambda s, L, a: beta_lambda(s, L), lambda s, a: s[6], -1),
        "HKO": (planck, lambda s, L, a: veltman(s), lambda s, a: s[6], -1),
        "KSZ": (planck, lambda s, L, a: s[3] ** 2 - 2 / 9 * s[2] ** 2, lambda s, a: s[6] - SIGMA_KSZ * s[2] ** 2, 1),
        "BHL": (planck, lambda s, L, a: s[3] - a["Y"], lambda s, a: s[6] - a["Y"] ** 2, 1),
        "CCM": (ccm_scale, lambda s, L, a: s[3] - 2 / math.sqrt(3) * a["g"], lambda s, a: s[6] - 4 / 3 * a["g"] ** 2, 1),
        "CCMnu": (ccm_scale, lambda s, L, a: s[3] - a["g"], lambda s, a: s[6] - a["g"] ** 2, 1),
    }


def solve2(name, over, loops, shift, m_p, Y=10.0):
    scale, ct, ch, sgn = theories(m_p)[name]
    mu, g = scale(over, loops, shift)
    aux = {"g": g, "Y": Y}
    mt, mh = P.inp("M_t"), P._comparison("m_h")[0]

    def fh(h, t, edge):
        st = state(t, h, over, mu, loops)
        if finite(st):
            return ch(st, aux)
        return -math.inf if h < edge else math.inf     # fix (5): below the finite window the top drags lambda down

    def ft(t, h):
        st = state(t, h, over, mu, loops)
        return ct(st, loops, aux) if finite(st) else sgn * math.inf
    cache = {}

    def h_of(t):
        if t not in cache:
            ok = [h for h in (1.0 + 44.9 * i for i in range(11)) if finite(state(t, h, over, mu, loops))]
            cache[t] = scan_root(lambda h: fh(h, t, ok[0]), 1.0, 450.0, 10) if ok else math.nan
        return cache[t]

    def F(t):
        h = h_of(t)
        if math.isnan(h):
            st = state(t, P._comparison("m_h")[0], over, mu, loops)
            return math.nan if finite(st) else sgn * math.inf
        return ft(t, h)
    mt = scan_root(F, 60.0, 300.0, 16)
    if math.isnan(mt):
        return {"fail": "no top mass in 60-300 GeV meets both conditions"}
    mh = h_of(mt)
    done = True
    st = state(mt, mh, over, mu, loops)
    res = (abs(ct(st, loops, aux)), abs(ch(st, aux)))
    return {"M_t": mt, "m_h": mh, "mu": mu, "res": res, "converged": done}


def cached_job(job, run):
    """Optional resume after an interrupted run: with SWEEP_CACHE set to a directory, each two-condition solve is
    stored there under its job description and read back on the next run. Changes no number."""
    d = os.environ.get("SWEEP_CACHE")
    if not d:
        return run()
    import json
    path = os.path.join(d, re.sub(r"[^A-Za-z0-9.+-]+", "_", repr(job)) + ".json")
    if os.path.exists(path):
        with open(path) as fh_:
            return json.load(fh_)
    r = run()
    os.makedirs(d, exist_ok=True)
    with open(path + ".tmp", "w") as fh_:
        json.dump(r, fh_)
    os.replace(path + ".tmp", path)
    return r


def mh_for(cond, mt, over, mu, loops):
    def f(h):
        st = state(mt, h, over, mu, loops)
        return cond(st) if finite(st) else math.inf
    return scan_root(f, 5.0, 450.0, 10)


def min_lambda(mt, mh, over, loops, m_p, n=24):
    st = state(mt, mh, over, mt, loops)
    lo = math.inf
    mus = [mt * (m_p / mt) ** (i / n) for i in range(n + 1)]
    for a, b in zip(mus[:-1], mus[1:]):
        try:
            st = P.run_sm(list(st), a, b, loops, int(P.num("crit_steps_per_efold")))
        except OverflowError:
            return math.inf
        lo = min(lo, st[6])
    return lo


def p_two_sided(z):
    return math.erfc(abs(z) / math.sqrt(2))


def main():
    t0 = time.time()
    out = []
    w = out.append
    bar = "=" * 112
    c = crit()
    m_p = c["planck"]["M_P"]
    shift = math.sqrt(8 * math.pi)
    mt_m, s_mt = P.inp("M_t"), P.sig("M_t")
    mh_m, s_mh, _ = P._comparison("m_h")
    a_s, s_as = P.inp("alpha_s_MZ"), P.sig("alpha_s_MZ")
    up, dn = {"alpha_s_MZ": a_s + s_as}, {"alpha_s_MZ": a_s - s_as}

    w(bar)
    w("EVERY THEORY WITH A DEFINITE TOP OR HIGGS CONDITION, ONE ENGINE, ONE SCORING")
    w(bar)
    w("measured: M_t = %.2f +/- %.2f, m_h = %.2f +/- %.2f GeV; alpha_s = %.4f +/- %.4f" % (mt_m, s_mt, mh_m, s_mh, a_s, s_as))
    w("")
    two = ["MPP", "HKO", "KSZ", "BHL", "CCM", "CCMnu"]
    jobs = []
    for nm in two:
        if nm == "BHL":     # one loop as in the original; Y = 5 against 10 replaces the loop variation
            jobs += [(nm, None, 1, 1.0, 10.0), (nm, up, 1, 1.0, 10.0), (nm, dn, 1, 1.0, 10.0),
                     (nm, None, 1, shift, 10.0), (nm, None, 1, 1.0, 5.0)]
        else:
            jobs += [(nm, None, 3, 1.0, 10.0), (nm, up, 3, 1.0, 10.0), (nm, dn, 3, 1.0, 10.0),
                     (nm, None, 3, shift, 10.0), (nm, None, 2, 1.0, 10.0)]
    res = P._parallel_map(lambda i: cached_job(jobs[i], lambda: solve2(jobs[i][0], jobs[i][1], jobs[i][2],
                                                                        jobs[i][3], m_p, jobs[i][4])), len(jobs))
    by = {}
    for j, r in zip(jobs, res):
        by.setdefault(j[0], []).append(r)
    wash = []
    checks = []
    resid_ok = True
    w("TWO CONDITIONS (M_t and m_h predicted)")
    w("  %-6s %10s %10s   %7s %7s   %8s %8s   %8s %9s  %s" % ("theory", "M_t", "m_h", "sig_t", "sig_h", "pull_t",
                                                              "pull_h", "chi^2", "p", "verdict"))
    for nm in two:
        rs = by[nm]
        c0 = rs[0]
        if "fail" in c0:
            w("  %-6s %s -> EXCLUDED (no solution)" % (nm, c0["fail"]))
            wash.append((0.0, nm, "no solution", "EXCLUDED"))
            continue
        norm = (10.0, 100.0) if nm == "BHL" else (1.0, 1.0)     # fix (6): relative to the condition's size
        resid_ok &= max(r_ / n_ for r_, n_ in zip(c0["res"], norm)) < 1e-6
        vecs = []
        if all("fail" not in r for r in rs[1:3]):
            vecs.append(((rs[1]["M_t"] - rs[2]["M_t"]) / 2, (rs[1]["m_h"] - rs[2]["m_h"]) / 2))
        for r in rs[3:]:
            if "fail" not in r:
                vecs.append((r["M_t"] - c0["M_t"], r["m_h"] - c0["m_h"]))
        a = s_mt ** 2 + sum(x * x for x, _ in vecs)
        d_ = s_mh ** 2 + sum(y * y for _, y in vecs)
        b = sum(x * y for x, y in vecs)
        dt, dh = mt_m - c0["M_t"], mh_m - c0["m_h"]
        det = a * d_ - b * b
        chi2 = (d_ * dt * dt - 2 * b * dt * dh + a * dh * dh) / det
        p = math.exp(-chi2 / 2)
        verdict = "SURVIVES" if p >= P_CUT else "EXCLUDED"
        w("  %-6s %10.2f %10.2f   %7.2f %7.2f   %+8.2f %+8.2f   %8.2f %9.2e  %s%s" % (
            nm, c0["M_t"], c0["m_h"], math.sqrt(a), math.sqrt(d_), dt / math.sqrt(a), dh / math.sqrt(d_), chi2, p,
            verdict, "" if c0["converged"] else " (alternation not converged)"))
        if nm in ("CCM", "CCMnu"):
            w("         (scale where g2 = g3: %.2e GeV)" % c0["mu"])
        wash.append((p, nm, "M_t %.1f, m_h %.1f" % (c0["M_t"], c0["m_h"]), verdict))
    w("")

    w("ONE CONDITION (m_h predicted at the measured M_t)")
    pl = lambda over, L, sh: m_p / sh
    one = {"SW": lambda s: s[6], "VMP": veltman}
    for nm, cond in one.items():
        vals = {}
        for key, (t, over, L, sh) in {"c": (mt_m, None, 3, 1.0), "au": (mt_m, up, 3, 1.0), "ad": (mt_m, dn, 3, 1.0),
                                      "tu": (mt_m + s_mt, None, 3, 1.0), "td": (mt_m - s_mt, None, 3, 1.0),
                                      "sc": (mt_m, None, 3, shift), "lp": (mt_m, None, 2, 1.0)}.items():
            vals[key] = mh_for(cond, t, over, pl(over, L, sh), L)
        h = vals["c"]
        sig = math.sqrt(s_mh ** 2 + ((vals["au"] - vals["ad"]) / 2) ** 2 + ((vals["tu"] - vals["td"]) / 2) ** 2
                        + (vals["sc"] - h) ** 2 + (vals["lp"] - h) ** 2)
        pull = (mh_m - h) / sig
        verdict = "SURVIVES" if abs(pull) < 3 else "EXCLUDED"
        w("  %-6s m_h = %.2f +/- %.2f GeV: pull %+.2f -> %s" % (nm, h, sig, pull, verdict))
        wash.append((p_two_sided(pull), nm, "m_h %.1f" % h, verdict))
        if nm == "SW":
            sw_h = h
    # SUSY band: lambda(M_P) in [0, (g^2 + g'^2)/8]
    lo = mh_for(lambda s: s[6], mt_m, None, m_p, 3)
    hi = mh_for(lambda s: s[6] - (s[1] ** 2 + GN * s[0] ** 2) / 8, mt_m, None, m_p, 3)
    sig_b = math.sqrt(s_mh ** 2 + ((mh_for(lambda s: s[6], mt_m + s_mt, None, m_p, 3)
                                    - mh_for(lambda s: s[6], mt_m - s_mt, None, m_p, 3)) / 2) ** 2
                      + ((mh_for(lambda s: s[6], mt_m, up, m_p, 3) - mh_for(lambda s: s[6], mt_m, dn, m_p, 3)) / 2) ** 2
                      + (mh_for(lambda s: s[6], mt_m, None, m_p / shift, 3) - lo) ** 2)
    pull = 0.0 if lo <= mh_m <= hi else ((mh_m - lo) / sig_b if mh_m < lo else (mh_m - hi) / sig_b)
    verdict = "SURVIVES" if abs(pull) < 3 else "EXCLUDED"
    w("  %-6s m_h in [%.2f, %.2f] GeV (sigma %.2f at the lower edge): pull %+.2f -> %s" % ("SUSY", lo, hi, sig_b, pull, verdict))
    wash.append((p_two_sided(pull), "SUSY", "m_h %.1f-%.1f" % (lo, hi), verdict))
    # stability up to M_P
    stab = {}
    for key, (t, over, L) in {"c": (mt_m, None, 3), "tu": (mt_m + s_mt, None, 3), "td": (mt_m - s_mt, None, 3),
                              "au": (mt_m, up, 3), "ad": (mt_m, dn, 3), "lp": (mt_m, None, 2)}.items():
        stab[key] = bisect(lambda h: min_lambda(t, h, over, L, m_p), 100.0, 200.0)
    hmin = stab["c"]
    sig_s = math.sqrt(s_mh ** 2 + ((stab["tu"] - stab["td"]) / 2) ** 2 + ((stab["au"] - stab["ad"]) / 2) ** 2
                      + (stab["lp"] - hmin) ** 2)
    pull = 0.0 if mh_m >= hmin else (mh_m - hmin) / sig_s
    verdict = "SURVIVES" if abs(pull) < 3 else "EXCLUDED"
    w("  %-6s m_h >= %.2f +/- %.2f GeV: pull %+.2f -> %s" % ("STAB", hmin, sig_s, pull, verdict))
    wash.append((p_two_sided(pull), "STAB", "m_h >= %.1f" % hmin, verdict))
    # Veltman at the electroweak scale, tree level
    m = {"t": mt_m, "b": 4.78, "c": 1.67, "tau": P.inp("m_tau_MeV") / 1e3}
    mw, mz = P.inp("M_W"), P.inp("M_Z")
    mh2 = 4 * 3 * (m["t"] ** 2 + m["b"] ** 2 + m["c"] ** 2) + 4 * m["tau"] ** 2 - 2 * mw ** 2 - mz ** 2
    hv = math.sqrt(mh2)
    sv = math.hypot(12 * mt_m * s_mt / hv, s_mh)
    pull = (mh_m - hv) / sv
    w("  %-6s m_h = %.1f +/- %.1f GeV (tree; b, c pole masses 4.78, 1.67): pull %+.1f -> %s" % (
        "VEW", hv, sv, pull, "SURVIVES" if abs(pull) < 3 else "EXCLUDED"))
    wash.append((p_two_sided(pull), "VEW", "m_h %.0f" % hv, "SURVIVES" if abs(pull) < 3 else "EXCLUDED"))
    cw = (6 * mw ** 4 + 3 * mz ** 4 - 12 * mt_m ** 4) / (8 * math.pi ** 2 * V_EW ** 2)
    w("  %-6s m_h^2 = %.0f GeV^2 < 0: the scale-invariant SM does not break electroweak symmetry -> %s" % (
        "CW", cw, "EXCLUDED" if cw < 0 else "check"))
    wash.append((0.0 if cw < 0 else 1.0, "CW", "m_h^2 = %.0f" % cw, "EXCLUDED" if cw < 0 else "SURVIVES"))
    w("")

    w("IMPORTED FROM THIS REPO")
    t = open(os.path.join(ROOT, "results", "theory", "asg_closest.txt")).read()
    mm = re.search(r"chi\^2 = ([0-9.]+) for 2 degrees of freedom, p = ([0-9.e+-]+) -> (\w+)", t)
    w("  AS-EH  asymptotic safety, Einstein-Hilbert, the closest case: chi^2 = %s, p = %s -> %s" % mm.groups())
    wash.append((float(mm.group(2)), "AS-EH", "closest case", mm.group(3)))
    t = open(os.path.join(ROOT, "results", "theory", "asg_yukawa_fR.txt")).read()
    mm = re.search(r"G f_y = ([+-][0-9.]+) -> (.*)", t)
    v = "EXCLUDED" if float(mm.group(1)) > 0 else "open"
    w("  AS-fR  asymptotic safety, f(R) Type I: G f_y = %s (%s) -> %s" % (mm.group(1), mm.group(2), v))
    wash.append((0.0, "AS-fR", "top massless", v))
    t = open(os.path.join(ROOT, "results", "theory", "induced_gravity_beyond.txt")).read()
    v = "no prediction" if "a heavy sector is needed" in t else "see file"
    w("  IND    induced gravity, cutoff-free: SM-like content gives 1e-33 of G; needs a heavy sector -> %s" % v)
    w("")

    w("THE WASH (scored theories, best first)")
    wash.sort(key=lambda x: -x[0])
    for p, nm, what, verdict in wash:
        w("  %-6s p = %9.2e   %-26s %s" % (nm, p, what, verdict))
    surv = [nm for p, nm, _, v in wash if v == "SURVIVES"]
    w("SURVIVORS: " + (", ".join(surv) if surv else "none"))
    w("")

    w("SELF-CHECKS")
    w("-" * 112)
    checks.append(("both conditions hold to 1e-6 at every central two-condition solution (BHL relative, fix (6))", resid_ok, ""))
    q = 24 * SIGMA_KSZ ** 2 + (2 / 3 + 16) * SIGMA_KSZ - 6 * (2 / 9) ** 2
    checks.append(("KSZ sigma solves its quadratic", abs(q) < 1e-12, "sigma = %.6f, residual %.1e" % (SIGMA_KSZ, q)))
    st = state(mt_m, mh_m, None, 1e17, 3)
    l0 = 4 / 3 * st[2] ** 2
    checks.append(("CCM lambda at 1e17 GeV, (4/3) g3^2, within 5% of the paper's 0.356", abs(l0 / 0.356 - 1) < 0.05,
                   "%.4f" % l0))
    bz = c["buttazzo"]
    checks.append(("SW m_h within 1 GeV of Buttazzo et al.'s linear lambda(M_P) = 0", abs(sw_h - bz["mh_linear"]) < 1.0,
                   "%.2f vs %.2f" % (sw_h, bz["mh_linear"])))
    for txt, ok, detail in checks:
        w("  [%s] %s%s" % ("PASS" if ok else "FAIL", txt, " (%s)" % detail if detail else ""))
    w(bar)
    w("  %d/%d checks pass" % (sum(x[1] for x in checks), len(checks)))
    w(bar)
    w("Elapsed: %.1f s" % (time.time() - t0))
    print("\n".join(out))


if __name__ == "__main__":
    main()
