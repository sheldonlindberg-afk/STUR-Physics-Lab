"""PS+15's proton floor with its dark-matter doublet in the light theory (registered before any run).

QUESTION. The inverse sim (inverse/so10_ps15_inverse.py) bounds the proton lifetime from below because the vacuum
caps M_I: Part T15g's matching needs lambda_SM(M_I) > 0, and I2-I7 put the cap where the SM's three-loop lambda turns
negative, mu_0 = 6.2e10 GeV at the central top mass. But PS+15's theory below M_I is the SM plus the inert doublet of a
16 (the dark matter, T15i), and the doublet always lifts the light quartic lambda_1: theory/ps15_mi_boundary.py finds
no edge below M_P at most of its quartics. Where is the cap, and so the floor on tau(p -> e+ pi0), I6's crossings
(the top mass where the floor meets Super-K's limit and Hyper-K's reach) and I7's chances, over the doublet's
quartics, and on LZ's slice in particular?

METHOD. (1) The inverse sim's stages to I7, unchanged: I6's floor (heavy masses^2 >= 1e-3 of the box) as a function of
the cap mu_0 on its grid (it is a function of the cap alone: the potential's points do not depend on M_t), and I7's
total error on each crossing. (2) For each top mass of I6's grid and each doublet point of theory/ps15_mi_boundary.py
(lambda_2 in 0.01-0.2, lambda_3, lambda_4 in -0.3..0.3 by 0.05, lambda_5 = 0, its mass from the relic density):
lambda_1 = the SM's three-loop lambda + the doublet's one-loop shift (that script's construction), followed from the
doublet's mass to M_P; the cap is the first scale where the light potential stops being bounded below (T15i's
conditions on lambda_1..lambda_5) or a quartic leaves |lambda| < 4 pi. T15g's unknown one-loop threshold at M_I lets
lambda_1(M_I) be off by +/- 1/(16 pi^2): the cap is also found with lambda_1 shifted by +1/(16 pi^2) (a threshold that
helps) and -1/(16 pi^2). (3) The floor at each cap from I6's table (linear in ln tau against ln mu_0; outside the
table only a bound); the crossings in M_t; the chances with I7's errors (pole mass = the measured mass, MS-bar reading).
LZ: the doublet's spin-independent scattering is set by lambda_L = (lambda_3 + lambda_4 + lambda_5)/2, capped at
0.013-0.068 over its mass range (T15i, theory/ps15_direct_detection.py), so on this grid LZ keeps lambda_4 = -lambda_3.

SELF-CHECKS. (a) Without the doublet this script's cap is the inverse sim's mu_0 at the central M_t (within 10 %: a
grid in log mu); (b) I6's table, interpolated, returns I6's own floors at its own caps; (c) a doublet with no portal
couplings raises the cap above the SM's (gauge loops lift lambda_1); (d) the central scan reproduces
theory/ps15_mi_boundary.py's earliest edge (as printed, to 10 %).

    python theory/ps15_doublet_ceiling.py
"""
import concurrent.futures as cf
import importlib.util
import math
import os
import re
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import so10_flavour as S  # noqa: E402
import ps15_inert_theory as T  # noqa: E402
import ps15_mi_boundary as B  # noqa: E402

INVERSE = os.path.join(ROOT, "inverse", "so10_ps15_inverse.py")
THR = 1 / (16 * math.pi ** 2)
SHIFTS = (("0", 0.0), ("+1/16pi^2", THR), ("-1/16pi^2", -THR))


def _load_inverse():
    spec = importlib.util.spec_from_file_location("so10_ps15_inverse", INVERSE)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["so10_ps15_inverse"] = mod
    spec.loader.exec_module(mod)
    return mod


def inverse_side() -> dict:
    """The inverse sim's stages to I7 (as theory/ps15_coupling_box.py runs them, box 1)."""
    m = _load_inverse()
    st = m._stage
    prec, steps = int(m.NUMERICS["precision_digits"]), int(m.NUMERICS["rg_steps_per_efold"])
    m._TRACE.update(stage=None, inputs={}, uses={}, keys={})
    cosmo = st("cosmology", lambda: m.run_cosmology(prec))
    flav = st("flavour", lambda: m.flavour_core(steps))
    planck = st("planck_units", m.planck_units)
    crit = st("criticality", lambda: m.sm_criticality(planck["E_P_GeV"]))
    nus = st("neutrinos", lambda: m.neutrinos(cosmo, flav, {}, planck))
    pdk = st("proton_decay", lambda: m.proton_core(flav))
    bau = st("baryon_asymmetry", lambda: m.baryon_asymmetry(cosmo, flav, nus, planck))
    gauge = st("inverse_gauge", lambda: m.inverse_gauge(pdk))
    window = st("inverse_window", lambda: m.inverse_window(crit, bau, gauge))
    pot = st("inverse_potential", lambda: m.inverse_potential(gauge, window, pdk))
    chn = st("inverse_channels", lambda: m.inverse_channels(gauge, pdk, pot))
    top = st("inverse_topmass", lambda: m.inverse_topmass(gauge, window, pot, chn, pdk))
    ceil = st("inverse_ceiling", lambda: m.inverse_ceiling(crit, window, top))
    deep, dc = top["rows"][-1], ceil["rows"][-1]
    return {"table": [(k_, t_, mu_) for k_, t_, mu_ in deep["grid"]], "eps": deep["eps"], "M_t": top["M_t"],
            "sigma_M_t": top["sigma_M_t"], "targets": dict(top["targets"]), "mu0": window["mu0"],
            "lepto_floor": window["floor"],
            "cross": {lab: c_["M_t"] for lab, c_ in deep["cross"].items()},
            "sigma_total": {lab: c_["sigma_total_GeV"] for lab, c_ in dc["cross"].items()}}


def floor_at(table, mu):
    """I6's floor at cap mu: linear in ln tau against ln mu_0 inside the table; outside it a bound (flag)."""
    pts = sorted((math.log(mu_), math.log(t_)) for _, t_, mu_ in table)
    x = math.log(mu)
    if x < pts[0][0]:
        return math.exp(pts[0][1]), ">"                   # a lower cap than the table's: a higher floor
    if x > pts[-1][0]:
        return math.exp(pts[-1][1]), "<"
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if x0 <= x <= x1:
            return math.exp(y0 + (y1 - y0) * (x - x0) / (x1 - x0)), ""
    return math.nan, "?"


def caps_at(mt: float) -> dict:
    """Every doublet point's cap at this top mass, for each threshold shift; and the SM's own."""
    mh = S._comparison("m_h")[0]
    crit = S.sm_criticality(S.planck_units()["E_P_GeV"])
    big_mt, full, lam = B.sm_lambda_grid(crit, mh, mt)
    steps = int(S.num("crit_steps_per_efold"))
    m_p = S.planck_units()["E_P_GeV"]
    idm, sm = B.OneLoop(True), B.OneLoop(False)
    sm_cap = {lab: None for lab, _ in SHIFTS}
    for (a, la), (b, lb) in zip(zip(B.LAM_GRID, lam), zip(B.LAM_GRID[1:], lam[1:])):
        for lab, s_ in SHIFTS:
            if sm_cap[lab] is None and la + s_ > 0 >= lb + s_:
                sm_cap[lab] = 10 ** (math.log10(a) + (math.log10(b) - math.log10(a)) * (la + s_) / (la - lb))
    pts = []
    for (l2, l3, l4), m_phi in B.doublet_points(B.L2_FINE, B.L34_FINE):
        st_m = S.run_sm(full, big_mt, m_phi, 3, steps)
        t0, t1 = math.log(m_phi), math.log(m_p)
        _, pw = idm.integrate(list(st_m[:4]) + [st_m[6], l2, l3, l4, 0.0], t0, t1)
        _, ps = sm.integrate(list(st_m[:4]) + [st_m[6]], t0, t1)
        cap = {lab: None for lab, _ in SHIFTS}
        for (t, p), (_, q) in zip(pw, ps):
            l1 = B.lam_interp(lam, math.exp(t)) + p[4] - q[4]
            for lab, s_ in SHIFTS:
                quart = [l1 + s_] + list(p[5:9])
                if cap[lab] is None and not (T.stable(quart) and max(abs(x) for x in quart) < 4 * math.pi):
                    cap[lab] = math.exp(t)
            if all(v_ is not None for v_ in cap.values()):
                break
        pts.append({"q": (l2, l3, l4), "M": m_phi, "cap": cap})
    return {"M_t": mt, "sm_cap": sm_cap, "points": pts}


def crossing_k(ks, floors, target):
    """k where ln floor(k) meets ln target (floors rise with k); +-inf outside."""
    lt = math.log(target)
    for (k0, f0), (k1, f1) in zip(zip(ks, floors), zip(ks[1:], floors[1:])):
        a, b = math.log(f0) - lt, math.log(f1) - lt
        if a <= 0 <= b and a != b:
            return k0 + (k1 - k0) * (-a) / (b - a)
    return -math.inf if math.log(floors[0]) > lt else math.inf


def _phi(x):
    return (1 + math.erf(x / math.sqrt(2))) / 2


def main() -> int:
    t_start = time.perf_counter()
    inv = inverse_side()
    ks = [k_ for k_, _, _ in inv["table"]]
    mts = [inv["M_t"] + k_ * inv["sigma_M_t"] for k_ in ks]
    with cf.ProcessPoolExecutor(max_workers=4) as ex:
        scans = list(ex.map(caps_at, mts))
    ci = ks.index(0.0)
    central = scans[ci]
    hk, sk = inv["targets"]["Hyper-K 90 % CL"], inv["targets"]["Super-K"]
    # per point and shift: the floor along M_t, the crossings and the chances
    per = {}
    for j, p_ in enumerate(central["points"]):
        q = p_["q"]
        per[q] = {"M": p_["M"]}
        for lab, _ in SHIFTS:
            fl, flags, caps = [], [], []
            for sc in scans:
                c_ = sc["points"][j]["cap"][lab]
                caps.append(c_)
                if c_ is None:
                    fl.append(None)
                    flags.append("none")
                else:
                    f_, g_ = floor_at(inv["table"], c_)
                    fl.append(f_)
                    flags.append(g_)
            row = {"caps": caps, "floors": fl, "flags": flags}
            if all(f_ is not None for f_ in fl):
                for tl, tv in (("Super-K", sk), ("Hyper-K 90 % CL", hk)):
                    kc = crossing_k(ks, fl, tv)
                    mc = inv["M_t"] + kc * inv["sigma_M_t"] if math.isfinite(kc) else kc
                    ch = (_phi((mc - inv["M_t"]) / inv["sigma_total"][tl]) if math.isfinite(kc) else (0.0 if kc < 0 else 1.0))
                    row[tl] = {"k": kc, "M_t": mc, "chance": ch}
            per[q][lab] = row
    out = []
    w = out.append
    bar = "=" * 98
    w(bar)
    w("PS+15's proton floor with the dark-matter doublet in the light theory (theory/ps15_doublet_ceiling.py)")
    w(bar)
    w(f"  The inverse sim (heavy masses^2 >= {inv['eps']:.0e} of the box): the floor against the cap, I6's table:")
    w("      cap mu_0 (GeV)  " + "  ".join(f"{mu_:7.1e}" for _, _, mu_ in inv["table"]))
    w("      floor (yr)      " + "  ".join(f"{t_:7.1e}" for _, t_, _ in inv["table"]))
    w(f"  SM alone at the central M_t ({inv['M_t']:.2f} GeV): cap {central['sm_cap']['0']:.2e} GeV (inverse sim {inv['mu0']:.2e});"
      f" crossings Super-K {inv['cross']['Super-K']:.2f}, Hyper-K 90 % {inv['cross']['Hyper-K 90 % CL']:.2f} GeV.")
    w("")

    def bucket(f_, g_, c_):
        if f_ is None:
            return "none"
        if c_ < inv["lepto_floor"]:
            return "no window"
        if g_ == "<" or f_ < sk:
            return "below Super-K"
        if f_ < hk:
            return "Hyper-K"
        return "beyond Hyper-K"
    names = ("beyond Hyper-K", "Hyper-K", "below Super-K", "none", "no window")
    w("  At the central M_t, the floor over the doublet's points (counts): beyond Hyper-K's reach / within it /"
      " below Super-K's limit / no cap below M_P (no floor) / cap below leptogenesis's floor on M_I (no window)")
    for subset, pred in (("all points", lambda q: True), ("LZ's slice lambda_4 = -lambda_3", lambda q: q[2] == -q[1])):
        for lab, _ in SHIFTS:
            qs = [q for q in per if pred(q)]
            cnt = {n_: 0 for n_ in names}
            for q in qs:
                r_ = per[q][lab]
                cnt[bucket(r_["floors"][ci], r_["flags"][ci], r_["caps"][ci])] += 1
            w(f"    {subset:<33s} threshold {lab:<10s} {len(qs):4d}: " + " / ".join(f"{cnt[n_]}" for n_ in names))
    w("")
    w("  LZ's slice (lambda_4 = -lambda_3, lambda_L = 0), threshold 0: the cap (GeV) and the floor (yr) at the central M_t;")
    w("  then the M_t where the floor meets Hyper-K's 90 % reach ('-' : no cap, no floor)")
    l3s = sorted({q[1] for q in per if q[2] == -q[1]})
    w("    lambda_2 \\ lambda_3 " + "".join(f"{l3:>10.2f}" for l3 in l3s))
    for l2 in B.L2_FINE:
        caps, fls, crs = [], [], []
        for l3 in l3s:
            q = (l2, l3, round(-l3, 2) if l3 else 0.0)
            r_ = per.get(q, per.get((l2, l3, -l3)))
            if r_ is None:
                caps.append("   n/a"), fls.append("   n/a"), crs.append("   n/a")
                continue
            r0 = r_["0"]
            c_, f_, g_ = r0["caps"][ci], r0["floors"][ci], r0["flags"][ci]
            caps.append(f"{c_:.1e}" if c_ else "-")
            fls.append((g_ + f"{f_:.1e}") if f_ else "-")
            h_ = r0.get("Hyper-K 90 % CL")
            crs.append("-" if h_ is None else (f"{h_['M_t']:.2f}" if math.isfinite(h_["k"]) else ("<grid" if h_["k"] < 0 else ">grid")))
        w(f"    {l2:<6.2f} cap      " + "".join(f"{x_:>10s}" for x_ in caps))
        w(f"    {'':<6s} floor    " + "".join(f"{x_:>10s}" for x_ in fls))
        w(f"    {'':<6s} HK M_t   " + "".join(f"{x_:>10s}" for x_ in crs))
    w("")
    for lab, _ in SHIFTS:
        rows = [per[q][lab] for q in per if q[2] == -q[1] and "Hyper-K 90 % CL" in per[q][lab]
                and per[q][lab]["caps"][ci] >= inv["lepto_floor"]]
        if rows:
            chs = sorted(r_["Hyper-K 90 % CL"]["chance"] for r_ in rows)
            chs_s = sorted(r_["Super-K"]["chance"] for r_ in rows)
            w(f"  LZ slice, threshold {lab:<10s}: {len(rows)} points with a window and a cap at every M_t; chance Hyper-K"
              f" sees e+ pi0 {100 * chs[0]:.0f}-{100 * chs[-1]:.0f} % (median {100 * chs[len(chs) // 2]:.0f} %), that"
              f" Super-K already conflicts {100 * chs_s[0]:.0f}-{100 * chs_s[-1]:.0f} % (median {100 * chs_s[len(chs_s) // 2]:.0f} %)")
        else:
            w(f"  LZ slice, threshold {lab:<10s}: no point has a cap at every M_t")
    w("")
    # self-checks
    ref_edge = re.search(r"the earliest at ([0-9.e+]+) GeV \(\(([-0-9., ]+)\)\)",
                         open(os.path.join(ROOT, "results", "theory", "ps15_mi_boundary.txt"), encoding="utf-8").read())
    want_edge, want_q = float(ref_edge.group(1)), tuple(float(x_) for x_ in ref_edge.group(2).split(","))
    got = per.get(want_q)
    got_edge = got["0"]["caps"][ci] if got else None
    tab_ok = all(abs(floor_at(inv["table"], mu_)[0] / t_ - 1) < 1e-9 for _, t_, mu_ in inv["table"])
    gauge_only = [per[q]["0"]["caps"][ci] for q in per if q[1] == 0 and q[2] == 0]
    checks = [
        ("(a) without the doublet the cap is the inverse sim's mu_0 at the central M_t (to 10 %)",
         abs(central["sm_cap"]["0"] / inv["mu0"] - 1) < 0.1, f"{central['sm_cap']['0']:.3e} vs {inv['mu0']:.3e}"),
        ("(b) I6's table, interpolated, returns its own floors at its own caps", tab_ok, ""),
        ("(c) a doublet with no portal couplings raises the cap above the SM's",
         all(c_ is None or c_ > central["sm_cap"]["0"] for c_ in gauge_only), f"{len(gauge_only)} points"),
        ("(d) theory/ps15_mi_boundary.py's earliest edge (to 10 %)",
         got_edge is not None and abs(got_edge / want_edge - 1) < 0.1,
         f"{got_edge:.2e} vs {want_edge:.2e} at {want_q}" if got_edge else "missing"),
    ]
    w("SELF-CHECKS")
    w("-" * 98)
    for name, ok, det in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" ({det})" if det else ""))
    w(bar)
    w(f"  {sum(1 for _, ok, _ in checks if ok)}/{len(checks)} checks pass")
    w(bar)
    print("\n".join(out))
    print(f"Elapsed: {time.perf_counter() - t_start:.0f} s")
    return 0 if all(ok for _, ok, _ in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
