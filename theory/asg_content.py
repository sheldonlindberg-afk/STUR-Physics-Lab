"""Which particle content lets asymptotically safe gravity give the top? The repo's models put into the gravity solver.

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed. Gravity from theory/asg_gravity.py (type II cutoff, one loop and full: the scheme whose equations are
published and reproduced); predictions as in theory/asg_prediction.py.

WHY. theory/asg_prediction.py found that with Standard Model matter no gravitational fixed point gives the top. The
fixed point moves with the field content (every scalar, fermion and vector loop enters beta_G and beta_Lambda), and
the top needs Lambda* below about -3.28 (where G f_y turns negative). So the field content is testable by gravity.

CONTENTS at the Planck scale (N_S real scalars, N_D Dirac = Weyl/2, N_V vectors), each from the repo's models:
  SM                       4, 22.5, 12     the Standard Model (Part L)
  SM + 3 nu_R              4, 24,   12     with right-handed neutrinos (the seesaw, Part P)
  SM + inert doublet       8, 22.5, 12     PS+15's dark matter kept as a light doublet
  MSSM / split SUSY above M_S  98, 30.5, 12   45 complex sfermions + 2 Higgs doublets; 45 + 12 gauginos + 4 Higgsinos Weyl
  SUSY SU(5) (Part I)     158, 51.5, 24    sfermions 90, chiral 24 48, 5 + 5bar 20 real; 45 + 24 + 24 + 10 Weyl
  minimal SU(5)            34, 22.5, 24    real 24 + complex 5
  SO(10) PS+15            514, 24,   45    complex 10 (20) + complex 126 (252) + real 210 + complex 16 (32); 3 x 16 Weyl
For each, in each approximation (1L-II, full-II):
  * (G* > 1e-4 counts as non-Gaussian) the fixed point by continuation from the Standard Model's (the counts moved linearly in CONT_STEPS steps, Newton at
    each step from the last; the track is lost if Newton fails, G* <= 0 or Lambda* >= 1/2), and a multi-start search on
    a grid of (G, Lambda) for any fixed point with G* > 0 and Lambda* < 1/2;
  * at every fixed point found: G f_y (Eichhorn-Held), the necessary condition for massive quarks being G f_y < 0.
Verdict rules: a content has "no fixed point" if neither search finds one; "quarks impossible" if G f_y >= 0 at every
fixed point found; "quarks possible" otherwise. For the three Standard-Model-like contents with quarks possible, the
top and Higgs are predicted as in asg_prediction.py (Standard Model running below M_P; the right-handed neutrinos'
and the inert doublet's effect below M_P is left out: stated) and judged by the 3-sigma rule. For the SUSY and GUT
contents the running below M_P is the model's own and is not built here: only the necessary condition is judged.
Not included, and stated: the type Ia cutoff (its full equations are not printed), truncations beyond Einstein-Hilbert,
matter self-interactions in the gravity sector (as in the paper).
    python3 theory/asg_content.py > results/theory/asg_content.txt
"""
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import production_v2_2 as P  # noqa: E402
import asg_gravity as AG  # noqa: E402
import asg_prediction as AP  # noqa: E402

CONTENTS = [("SM", 4, 22.5, 12), ("SM + 3 nu_R", 4, 24, 12), ("SM + inert doublet", 8, 22.5, 12),
            ("MSSM / split SUSY", 98, 30.5, 12), ("SUSY SU(5)", 158, 51.5, 24), ("minimal SU(5)", 34, 22.5, 24),
            ("SO(10) PS+15", 514, 24, 45)]
SM_LIKE = ("SM", "SM + 3 nu_R", "SM + inert doublet")
CONT_STEPS = 400
G_GRID = [0.05 * 1.35 ** i for i in range(22)]
L_GRID = [-30 + 1.5 * i for i in range(20)] + [-1.0, -0.5, -0.2, 0.0, 0.2, 0.4]


def counts(ns, nd, nv):
    return {"N_S": ns, "N_D": nd, "N_V": nv}


def newton(n, mode, g, lam, iters=60):
    for _ in range(iters):
        try:
            f = AG.betas(g, lam, n, mode)
            h = 1e-7
            jg = [(a - b) / h for a, b in zip(AG.betas(g + h, lam, n, mode), f)]
            jl = [(a - b) / h for a, b in zip(AG.betas(g, lam + h, n, mode), f)]
        except (ZeroDivisionError, OverflowError, ValueError):
            return None
        det = jg[0] * jl[1] - jl[0] * jg[1]
        if not math.isfinite(det) or abs(det) < 1e-300:
            return None
        dg = (f[0] * jl[1] - jl[0] * f[1]) / det
        dl = (jg[0] * f[1] - f[0] * jg[1]) / det
        step = max(1.0, (abs(dg) / max(g, 1e-3) + abs(dl)) / 0.5)       # damped
        g, lam = g - dg / step, lam - dl / step
        if not (math.isfinite(g) and math.isfinite(lam)) or lam >= 0.5 or abs(g) > 1e4:
            return None
        if abs(dg) + abs(dl) < 1e-12:
            res = AG.betas(g, lam, n, mode)
            return (g, lam) if max(map(abs, res)) < 1e-9 else None
    return None


def continuation(target, mode):
    """Track the fixed point from the Standard Model's to the target counts; (G*, Lambda*) or (None, fraction lost)."""
    sm = counts(4, 22.5, 12)
    lam_t, g_t, _, _ = AG.TABLE_III[mode + "-II"]
    p = newton(sm, mode, g_t, lam_t)
    if p is None:
        return None, 0.0
    for i in range(1, CONT_STEPS + 1):
        x = i / CONT_STEPS
        n = {k: sm[k] + x * (target[k] - sm[k]) for k in sm}
        q = newton(n, mode, *p)
        if q is None or q[0] <= 0:
            return None, x
        p = q
    return p, 1.0


def multistart(n, mode):
    found = []
    for g in G_GRID:
        for lam in L_GRID:
            q = newton(n, mode, g, lam)
            if q and q[0] > 1e-4 and q[1] < 0.5 and not any(abs(q[0] - a) < 1e-6 and abs(q[1] - b) < 1e-6 for a, b in found):
                found.append(q)
    return sorted(found)


def main():
    t0 = time.time()
    lines, checks = [], []
    w = lines.append
    planck = P.planck_units()
    crit = P.sm_criticality(planck["E_P_GeV"])
    m_p = crit["planck"]["M_P"]
    mt_meas, s_mt = P.inp("M_t"), P.sig("M_t")
    mh_meas, s_mh, _ = P._comparison("m_h")

    jobs = [(c, mode) for c in CONTENTS for mode in ("1L", "full")]

    def one(i):
        (name, ns, nd, nv), mode = jobs[i]
        n = counts(ns, nd, nv)
        cont, frac = continuation(n, mode)
        ms = multistart(n, mode)
        fps = ([cont] if cont else []) + [q for q in ms if not (cont and abs(q[0] - cont[0]) < 1e-5 and abs(q[1] - cont[1]) < 1e-5)]
        return {"cont": cont, "frac": frac, "fps": fps,
                "theta": [AG.critical_exponents(g, l, n, mode) for g, l in fps]}
    res = P._parallel_map(one, len(jobs))

    w("=" * 78)
    w("WHICH PARTICLE CONTENT LETS ASYMPTOTICALLY SAFE GRAVITY GIVE THE TOP? (Einstein-Hilbert, type II cutoff)")
    w("=" * 78)
    w("  content               N_S    N_D    N_V   approx  fixed points (G*, Lambda*; G f_y)            verdict")
    verdict = {}
    predict_jobs = []
    for (c, mode), r in zip(jobs, res):
        name, ns, nd, nv = c
        if not r["fps"]:
            v = "no fixed point"
            desc = f"none (track lost at {r['frac']:.2f} of the way from the SM)"
        else:
            parts = []
            neg = False
            for (g, lam) in r["fps"]:
                gfy = g * AG.f_y(lam)
                neg = neg or gfy < 0
                tag = "cont" if r["cont"] and (g, lam) == r["cont"] else "other"
                parts.append(f"({g:.3f}, {lam:+.3f}; {gfy:+.5f}) [{tag}]")
                if gfy < 0 and name in SM_LIKE:
                    predict_jobs.append((name, mode, (g, lam)))
            v = "quarks possible" if neg else "quarks impossible"
            desc = " ".join(parts)
            if not r["cont"]:
                desc += f"; track from the SM lost at {r['frac']:.2f}"
        verdict[(name, mode)] = v
        w(f"  {name:21s} {ns:5g}  {nd:5g}  {nv:4g}   {mode:5s}  {desc}  -> {v}")

    w("")
    w("TOP AND HIGGS FOR THE STANDARD-MODEL-LIKE CONTENTS WITH QUARKS POSSIBLE (rules as in asg_prediction.py)")
    w("-" * 78)
    if not predict_jobs:
        w("  none: no Standard-Model-like content has a fixed point with G f_y < 0")
    else:
        pr = P._parallel_map(lambda i: AP.predict(predict_jobs[i][2], None, crit, m_p), len(predict_jobs))
        for (name, mode, fp), c in zip(predict_jobs, pr):
            if c.get("fail"):
                w(f"  {name} {mode} {fp}: {c['fail']}: excluded")
                continue
            pt = (mt_meas - c["M_t"]) / s_mt
            tail = (f"m_h below {c['higgs_below']:.0f} GeV" if c.get("higgs_below") else f"m_h = {c['m_h']:.2f} GeV"
                    f" (pull {(mh_meas - c['m_h']) / s_mh:+.1f} on the measured error)")
            w(f"  {name} {mode} at (G*, Lambda*) = ({fp[0]:.3f}, {fp[1]:+.3f}): M_t = {c['M_t']:.2f} GeV"
              f" (pull {pt:+.1f} on the measured error alone), {tail}")

    w("")
    w("RESULT")
    w("-" * 78)
    for name, *_ in CONTENTS:
        w(f"  {name:21s} 1L-II: {verdict[(name, '1L')]:18s} full-II: {verdict[(name, 'full')]}")

    sm1 = res[0]["cont"]
    checks.append(("the continuation starts on Table III's Standard-Model fixed point (1L-II)",
                   sm1 is not None and abs(sm1[1] - AG.TABLE_III["1L-II"][0]) < 0.0015 and abs(sm1[0] - AG.TABLE_III["1L-II"][1]) < 0.0015,
                   f"{sm1}"))
    nr = [r for (c, m), r in zip(jobs, res) if c[0] == "SM + 3 nu_R" and m == "1L"][0]
    checks.append(("SM + 3 nu_R keeps a fixed point (Dona-Eichhorn-Percacci: 'the standard model and its extensions"
                   " accommodating right-handed neutrinos' are compatible)", bool(nr["fps"]), f"{nr['fps'][:1]}"))
    none_m = AG.fixed_point({"N_S": 0, "N_D": 0, "N_V": 0}, "1L", (0.85, 0.03))
    checks.append(("the pure-gravity fixed point is found by the multi-start too",
                   any(abs(a - none_m[0]) < 1e-5 and abs(b - none_m[1]) < 1e-5 for a, b in multistart(counts(0, 0, 0), "1L")),
                   f"({none_m[0]:.3f}, {none_m[1]:.3f})"))
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    for name, ok, detail in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name} ({detail})")
    w("=" * 78)
    w(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    w("=" * 78)
    print("\n".join(lines))
    print(f"Elapsed: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
