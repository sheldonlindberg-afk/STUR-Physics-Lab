"""PS+15's neutrino fits with their Yukawa matrices kept: the data stage of the two-loop vacuum at M_I (registered
before any run; it decides nothing on its own).

WHY. theory/ps15_threshold_neutrinos_fine.py counts 41 of T15h's 381 potentials that keep the neutrinos and the proton,
all with lambda_SM(M_I) = -0.0023 to -0.0015. Whether their vacuum holds is the next question
(theory/ps15_vacuum_two_loop.py), and on exactly these potentials the right-handed neutrinos sit near M_I with the
Majorana coupling near its ceiling, while their Dirac Yukawa is of the top's size: both enter the potential at M_I at one
loop. The earlier runs kept each fit's three M_R but not the matrices. The Dirac matrix follows from each fit's unknowns
(the sim's neutrino_matrix: M_D = M_u + r (M_d - M_e), r = (3 + c1)/c2, in the basis where M_u is real diagonal) and the
Majorana matrix is M_R = (M_d - M_e) M_R_per_dm (seesaw_scales), so only the unknowns need keeping.

THE CALCULATION. theory/ps15_threshold_neutrinos_fine.py's grid runs at k = 2, 2.5, 3 (the ones with fits; the same
code, seeds and caps), with one more marked insertion in the sim's routine: each fit point also keeps its unknowns
(the 11 numbers of the type I + II core) and its quark masses. The CKM matrix at the run's scale is stored beside them.
From these the script rebuilds, per fit, M_u, M_d, M_e, M_D and M_R (complex 3x3, GeV, at the run's scale).

SELF-CHECKS. (a) the routine is the sim's with only the marked insertions (the first two scripts' and this one);
(b) each run reproduces the fine run's fit count and best chi^2 at the same k (1e-6), when that run's file is given;
(c) for every fit the rebuilt M_R's singular values equal its stored M_R_GeV (1e-8 relative), and the rebuilt M_e's
singular values the charged-lepton masses to the fit's tolerance (the rebuild is the sim's); (d) the rebuilt M_D's
largest singular value is reported against m_t(M_I) (no pass mark: a number for the next script).

    python theory/ps15_neutrino_yukawas.py --part fit:K --cache DIR     (K in 2, 2.5, 3; DIR holds points.json)
    python theory/ps15_neutrino_yukawas.py --cache DIR [--fine DIR2]    (missing parts, then the report)
"""
import argparse
import cmath
import difflib
import inspect
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, HERE)
import so10_flavour as S  # noqa: E402
import ps15_capped_neutrinos as C  # noqa: E402
import ps15_threshold_neutrinos as T  # noqa: E402
import ps15_threshold_neutrinos_fine as FN  # noqa: E402

GRID = (2.0, 2.5, 3.0)
_FP_YUK = ('            rec["fit_points"] = [{"r10": r_["r10"], "r126": r_["r126"], "M_R_per_dm": s_["M_R_per_dm"],\n'
           '                                  "M_R_over_M_I": s_["M_R_over_M_I"],\n'
           '                                  "M_R_GeV": list(s_["M_R_GeV"]),   # FINE: the three M_R kept\n'
           '                                  "core": list(split(u_, kind)[0][:-1]),   # YUK: the fit\'s unknowns kept\n'
           '                                  "quarks": split(u_, kind)[0][-1]}   # YUK: and its quark masses\n'
           '                                 for (_, s_), r_, u_ in zip(fits, ratios_, fit_us)]   # YUK\n')
PATCHES = C._PATCHES + ((FN._FP_OLD, _FP_YUK),)


def patched_source():
    src = inspect.getsource(S.so10_sum_rule)
    new = src
    for a, b in PATCHES:
        if new.count(a) != 1:
            raise RuntimeError(f"so10_sum_rule changed: cannot place the patch at {a.strip()[:60]!r}")
        new = new.replace(a, b)
    return src, new


def yuk_sum_rule():
    _, new = patched_source()
    ns = dict(vars(S))
    ns["CAP_WIDTH"] = C.CAP_WIDTH
    exec(compile(new, "<so10_sum_rule, capped, Yukawas kept>", "exec"), ns)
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
    return f"yuk{k:g}".replace(".", "p")


def run_fit(k, cache):
    t0 = time.perf_counter()
    pts_rec = T.load(cache, "points")
    g_ = {r_["k"]: r_ for r_ in FN.grid(pts_rec)[0]}
    if k not in g_ or k not in GRID:
        raise RuntimeError(f"run {k} is not on the grid {GRID}")
    flav, x, defs, t15, _ = T.setup()
    m_i, cap = g_[k]["M_I"], g_[k]["cap_GeV"]
    y = S.yukawas_at_scale(flav, m_i)
    sr = yuk_sum_rule()(flav, m_i, m_i, y["masses"], y["V"], pts_rec["g_R0"], m_r_cap=cap)
    rec = C.summarize(sr, m_i, cap)
    for t_ in ("type1", "type12"):
        if sr[t_]["fits_found"]:
            for p_, q_ in zip(rec[t_]["points"], sr[t_]["fit_points"]):
                p_["M_R_GeV"], p_["core"], p_["quarks"] = q_["M_R_GeV"], q_["core"], q_["quarks"]
    rec["k"] = k
    rec["ckm"] = [[[complex(v_).real, complex(v_).imag] for v_ in row] for row in y["V"]]
    rec["elapsed"] = time.perf_counter() - t0
    T.dump(cache, tag(k), rec)


# ------------------------------------------------------------------ rebuilding the matrices (the sim's formulas)
def rebuild(core, quarks, ckm, m_r_per_dm):
    """M_u, M_d, M_e, M_D, M_R (numpy complex 3x3, GeV) at a type I + II fit point: the sim's matrices() and
    neutrino_matrix() for kind 'I+II', and seesaw_scales' M_R = (M_d - M_e)/lambda."""
    v = np.array([[complex(*e_) for e_ in row] for row in ckm])
    c1, c2 = cmath.rect(math.exp(core[0]), core[1]), cmath.rect(math.exp(core[2]), core[3])
    ph = np.array([cmath.exp(2j * core[4]), cmath.exp(2j * core[5]), 1])
    psi = np.array([cmath.exp(1j * core[6]), cmath.exp(1j * core[7]), cmath.exp(1j * core[8])])
    dd = np.array(quarks["d"]) * ph
    md = np.outer(psi, psi) * (v @ np.diag(dd) @ v.T)
    mu = np.diag(np.array(quarks["u"], dtype=complex))
    me = c1 * md + c2 * mu
    dm = md - me
    r_ = (3 + c1) / c2
    m_d = mu + r_ * dm
    return {"M_u": mu, "M_d": md, "M_e": me, "M_D": m_d, "M_R": dm * m_r_per_dm}


def fits_of(cache, k):
    rec = T.load(cache, tag(k))
    out = []
    for p_ in rec["type12"].get("points", []):
        m = rebuild(p_["core"], p_["quarks"], rec["ckm"], p_["M_R_per_dm"])
        out.append({"k": k, "M_I": rec["M_I"], "M_R_GeV": p_["M_R_GeV"], "mats": m})
    return rec, out


def load_all(cache):
    return {k: fits_of(cache, k) for k in GRID}


def report(cache, fine):
    t0 = time.perf_counter()
    for k in GRID:
        if not os.path.exists(os.path.join(cache, tag(k) + ".json")):
            run_fit(k, cache)
    checks = []

    def add(name, ok, detail):
        checks.append((name, ok, detail))
    rows = []
    worst_r, worst_e, n_fits, d_max = 0.0, 0.0, 0, []
    flav = T.setup()[0]
    for k in GRID:
        rec, fits = fits_of(cache, k)
        ms = S.yukawas_at_scale(flav, rec["M_I"])["masses"]
        mt = ms["u"][2]
        for f_ in fits:
            n_fits += 1
            sv = np.linalg.svd(f_["mats"]["M_R"], compute_uv=False)[::-1]
            worst_r = max(worst_r, max(abs(a_ / b_ - 1) for a_, b_ in zip(sv, f_["M_R_GeV"])))
            se = np.linalg.svd(f_["mats"]["M_e"], compute_uv=False)[::-1]
            worst_e = max(worst_e, max(abs(a_ / b_ - 1) for a_, b_ in zip(se, ms["e"])))
            d_max.append(np.linalg.svd(f_["mats"]["M_D"], compute_uv=False)[0] / mt)
        t12 = rec["type12"]
        rows.append((k, rec["M_I"], t12["fits"], t12["chi2_min"], rec["elapsed"],
                     (min(d_max[-len(fits):]), max(d_max[-len(fits):])) if fits else None))
    ok_p, n_rem, n_add = patch_check()
    add("(a) the routine is the sim's with only the marked insertions", ok_p, f"{n_rem} lines replaced, {n_add} added")
    if fine:
        same = []
        for k in GRID:
            a_ = T.load(cache, tag(k))["type12"]
            b_ = T.load(fine, FN.tag(k))["type12"]
            same.append(a_["fits"] == b_["fits"] and abs(a_["chi2_min"] - b_["chi2_min"]) <= 1e-6 * max(1, b_["chi2_min"]))
        add("(b) each run reproduces the fine run's fit count and best chi^2", all(same),
            "; ".join(f"k {k:g}: {T.load(cache, tag(k))['type12']['fits']} fits" for k in GRID))
    tol = S.num("yukawa_fit_mass_rel") * S.num("survival_sigma")
    add("(c) the rebuilt M_R's singular values are the stored M_R, and M_e's the lepton masses (the fit's tolerance)",
        worst_r < 1e-8 and worst_e < tol, f"M_R {worst_r:.1e}, M_e {worst_e:.1e} against {tol:.1e}; {n_fits} fits")
    print("=" * 110)
    print("THEORY SIM: PS+15's NEUTRINO FITS WITH THEIR YUKAWA MATRICES (DATA FOR THE TWO-LOOP VACUUM AT M_I)")
    print("=" * 110)
    print("     k    M_I (GeV)    I+II fits   best chi^2   run (s)   largest singular value of M_D / m_t(M_I)")
    for k, m_i, n_, c_, el_, dr in rows:
        d_s = f"{dr[0]:.3f}-{dr[1]:.3f}" if dr else "-"
        print(f"  {k:4.1f}  {m_i:11.4e}   {n_:6d}      {c_:9.2e}  {el_:8.0f}   {d_s}")
    print()
    print("  SELF-CHECKS")
    for name, ok, detail in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name}  ({detail})")
    print(f"  {sum(c_[1] for c_ in checks)}/{len(checks)} checks pass")
    print(f"Elapsed: {time.perf_counter() - t0:.1f} s")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part")
    ap.add_argument("--cache", required=True)
    ap.add_argument("--fine")
    a = ap.parse_args()
    os.makedirs(a.cache, exist_ok=True)
    if a.part:
        kind, k = a.part.split(":")
        if kind != "fit":
            raise SystemExit("--part fit:K")
        run_fit(float(k), a.cache)
        print(f"[{tag(float(k))}] done")
    else:
        report(a.cache, a.fine)


if __name__ == "__main__":
    main()
