"""PS+15's GUT spectrum with the Pati-Salam vacuum required to be the global minimum of the 210's potential.

Part T15h keeps a coupling point of the 210 + 126 + 10 potential when the Pati-Salam vacuum is a local minimum (every
heavy mass^2 positive) and the quartic part is positive along a fixed set of random directions. A local minimum need
not be the vacuum the universe sits in: if another direction of the 210 holds a deeper minimum, the Pati-Salam vacuum
is at best metastable. This script adds that condition and recomputes T15h's distribution over it.

The 210 holds three Standard-Model singlets: p, the Pati-Salam singlet phi_789,10 (T15h's vacuum); a, the (15,1,1)
singlet (the B - L direction J wedge J of SO(6), J = e01 + e23 + e45); omega, the (15,1,3) singlet (J wedge T3R,
T3R = e67 - e89, the sign Part T9 uses for the (15,1,3)). Every vacuum that leaves the Standard Model unbroken (the
left-right, flipped and SU(5)-type ones among them) is a point of their span. With the mass term fixed by the
Pati-Salam vacuum at v = 1, the potential along a unit direction n of that span is
    V(r) = -2 c_p r^2 + eta sqrt(24) C(n) r^3 + c(n) r^4,    c(n) = sum_a lambda_a Q_a(n),
(T9's normalization: V = -mu^2 S2/48 + eta C/24 + sum lambda_a Q_a/576, S2 = 24 at the vacuum), and its minimum over
real r is closed-form. The test: no direction of a grid on the sphere of singlet directions (then refined locally
around the deepest), and none of T9's random directions, reaches below V_PS = -c_p.

Assumed, and stated: the 126 and the 10 carry no GUT-scale vev (the 126's breaks B - L at M_I, far below), so the
vacuum question is the 210's alone; the grid (SPHERE) and the local refinement (REFINE) are numerical settings.
Then T15h's distribution (M_I, tau_p) over the potentials that pass, and R's top mass along it (the curve of
theory/ps15_threshold_selection.py).
"""
import math
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "unified"))
sys.path.insert(0, HERE)
import so10_ps15 as U  # noqa: E402

SPHERE = (61, 120)             # grid in (theta, phi) on the sphere of singlet directions
REFINE = (12, 0.05)            # local refinement: halvings of a coordinate step starting at this angle (radians)
J = ((0, 1), (2, 3), (4, 5))


def _tensor(terms):
    out = {}
    for key, c in terms:
        idx = tuple(sorted(key))
        s = U._perm_sign([key.index(i) for i in idx])
        out[idx] = out.get(idx, 0) + s * c
    return out


def singlet_basis():
    p = _tensor([((6, 7, 8, 9), 1)])
    a = _tensor([(J[i] + J[j], 1) for i, j in ((0, 1), (0, 2), (1, 2))])
    w = _tensor([(pq + (6, 7), 1) for pq in J] + [(pq + (8, 9), -1) for pq in J])
    out = []
    for t in (p, a, w):
        s = U.so10_210_invariants(t)["S2"]
        out.append({k: v / math.sqrt(s) for k, v in t.items()})
    return out


class Vacua:
    def __init__(self):
        self.basis = singlet_basis()
        self.cache = {}
        n_t, n_f = SPHERE
        self.grid = []
        for i in range(n_t):
            th = math.pi * i / (n_t - 1)
            for j in range(n_f if 0 < i < n_t - 1 else 1):
                f = 2 * math.pi * j / n_f
                self.grid.append(((th, f), self.inv(th, f)))
        self.q_p = U.so10_210_invariants(self.basis[0])

    def inv(self, th, f):
        key = (round(th, 12), round(f, 12))
        if key not in self.cache:
            x = (math.cos(th), math.sin(th) * math.cos(f), math.sin(th) * math.sin(f))
            phi = {}
            for t, c in zip(self.basis, x):
                for k, v in t.items():
                    phi[k] = phi.get(k, 0) + c * v
            self.cache[key] = U.so10_210_invariants(phi)
        return self.cache[key]

    @staticmethod
    def radial_min(a2, b, c):
        """min over real r of a2 r^2 + b r^3 + c r^4 (c > 0)."""
        best = 0.0
        disc = 9 * b * b - 32 * a2 * c
        if disc >= 0:
            for sgn in (1, -1):
                r = (-3 * b + sgn * math.sqrt(disc)) / (8 * c)
                best = min(best, a2 * r * r + b * r ** 3 + c * r ** 4)
        return best

    def depth(self, lam, eta, inv, cp):
        """The radial minimum along a direction, its invariants scaled to a unit S2 (T9's random directions have S2 = 24)."""
        s2 = inv["S2"]
        c = sum(lam[q] * inv[q] for q in U.QUARTICS_210) / s2 ** 2
        if c <= 0:
            return -math.inf
        return self.radial_min(-2 * cp, eta * math.sqrt(24) * inv.get("C", 0.0) / s2 ** 1.5, c)

    def test(self, lam, eta, dirs):
        """(the deepest V found / V_PS, where): > 1 means a deeper vacuum than Pati-Salam's."""
        cp = sum(lam[q] * self.q_p[q] for q in U.QUARTICS_210)
        v_ps = -cp
        best, at = v_ps, None
        for (th, f), inv in self.grid:
            v = self.depth(lam, eta, inv, cp)
            if v < best:
                best, at = v, (th, f)
        if at is not None:                    # refine around the deepest grid point (coordinate steps, halving)
            th, f = at
            step = REFINE[1]
            for _ in range(REFINE[0]):
                moved = True
                while moved:
                    moved = False
                    for dth, df in ((step, 0), (-step, 0), (0, step), (0, -step)):
                        v = self.depth(lam, eta, self.inv(th + dth, f + df), cp)
                        if v < best:
                            best, th, f, moved = v, th + dth, f + df, True
                step /= 2
            at = (th, f)
        for d_ in dirs:                       # T9's random directions
            v = self.depth(lam, eta, d_, cp)
            if v < best:
                best, at = v, "random"
        return best / v_ps, at


class _Done(Exception):
    pass


def scan_with_params():
    """Rerun the unified sim's stages up to Part T15h and repeat its scan with every point's couplings kept."""
    store = {}
    orig_scan, orig_t15h = U.potential_210_scan, U.ps15_gut_thresholds

    def scan(*a, **k):
        if k.get("light15"):
            store["args"], store["kw"] = a, dict(k)
        return orig_scan(*a, **k)

    def t15h(*a, **k):
        store["t15h"] = orig_t15h(*a, **k)
        raise _Done
    U.potential_210_scan, U.ps15_gut_thresholds = scan, t15h
    try:
        prec, steps = int(U.NUMERICS["precision_digits"]), int(U.NUMERICS["rg_steps_per_efold"])
        U._TRACE.update(stage=None, inputs={}, uses={}, keys={}, set={})
        cosmo = U.run_cosmology(prec)
        flav = U.flavour_core(steps)
        planck = U.planck_units()
        crit = U.sm_criticality(planck["E_P_GeV"])
        scp = U.strong_cp_core()
        nus = U.neutrinos(cosmo, flav, {}, planck)
        pdk = U.proton_core(flav)
        bau = U.baryon_asymmetry(cosmo, flav, nus, planck)
        s10 = U.so10_ps15(flav, scp, bau, pdk, crit)
        s10y = U.so10_yukawa_ps15(flav, s10)
        try:
            U.so10_ps15_scan(s10, s10y, flav, scp, planck, bau, pdk, crit)
        except _Done:
            pass
    finally:
        U.potential_210_scan, U.ps15_gut_thresholds = orig_scan, orig_t15h
    kw = dict(store["kw"], keep_params=True)
    full = orig_scan(*store["args"], **kw)
    # the random directions of T9's bounded-below test, regenerated as the scan draws them (same seed, same order)
    rng = U._UniformStream(int(U.num("potential_seed")))
    ctx = U.potential_context(store["args"][0], store["args"][1], rng, True)
    return full["with_10"]["points"], ctx["dirs"], store["t15h"], pdk["limit_e_pi0"]


def quantiles(v):
    v = sorted(v)
    return (v[len(v) // 6], v[len(v) // 2], v[(5 * len(v)) // 6]) if v else (math.nan,) * 3


def r_curve():
    """R's top mass along M_I, from theory/ps15_threshold_selection.py's expected output."""
    with open(os.path.join(ROOT, "results", "theory", "ps15_threshold_selection.txt"), encoding="utf-8") as fh:
        text = fh.read()
    pts = [(math.log(float(a)), float(b)) for a, b in re.findall(r"M_I = ([0-9.e+]+) GeV: M_t = ([0-9.]+) GeV", text)]

    def mt_of(m_i):
        t = math.log(m_i)
        for (a, ma), (b, mb) in zip(pts, pts[1:]):
            if a <= t <= b:
                return ma + (t - a) * (mb - ma) / (b - a)
        return pts[0][1] if t < pts[0][0] else pts[-1][1]
    return mt_of


def main():
    t0 = time.perf_counter()
    pts, dirs, t15h, lim = scan_with_params()
    vac = Vacua()
    rows = []
    for p_ in pts:
        ratio, at = vac.test(p_["params"]["lam"], p_["params"]["eta"], dirs)
        rows.append({"M_I": p_["M_I"], "tau_p": p_["tau_p"], "ratio": ratio, "at": at})
    keep = [r_ for r_ in rows if r_["ratio"] <= 1 + 1e-9]
    mt_of = r_curve()
    out = {"n": len(rows), "n_keep": len(keep), "lim": lim,
           "all": {"M_I": quantiles([r_["M_I"] for r_ in rows]), "tau": quantiles([r_["tau_p"] for r_ in rows]),
                   "superk": sum(r_["tau_p"] > lim for r_ in rows) / len(rows),
                   "M_t": quantiles([mt_of(r_["M_I"]) for r_ in rows])},
           "keep": {"M_I": quantiles([r_["M_I"] for r_ in keep]), "tau": quantiles([r_["tau_p"] for r_ in keep]),
                    "superk": sum(r_["tau_p"] > lim for r_ in keep) / len(keep) if keep else math.nan,
                    "M_t": quantiles([mt_of(r_["M_I"]) for r_ in keep])},
           "t15h": {"M_I": t15h["M_I_quantiles"], "tau": t15h["tau_p_quantiles"]},
           "deeper_where": {"grid": sum(1 for r_ in rows if r_["ratio"] > 1 + 1e-9 and r_["at"] != "random"),
                            "random": sum(1 for r_ in rows if r_["at"] == "random")},
           "elapsed": time.perf_counter() - t0}
    # stationarity of the Pati-Salam vacuum inside the singlet space (a check of the basis)
    e = 1e-4
    st = 0.0
    for k in (1, 2):
        x = [1.0, 0.0, 0.0]
        vals = []
        for s_ in (1, -1):
            x[k] = s_ * e
            phi = {}
            for t, c in zip(vac.basis, x):
                for kk, v in t.items():
                    phi[kk] = phi.get(kk, 0) + c * v
            vals.append(U.so10_210_invariants(phi))
        st = max(st, max(abs(vals[0][q] - vals[1][q]) / (2 * e) for q in ("S2", "C", "Q1", "Q2", "Q3", "Q4")))
    out["stationarity"] = st
    return out


def report(o):
    w = ["=" * 78, "PS+15's GUT SPECTRUM WITH THE PATI-SALAM VACUUM AS THE GLOBAL MINIMUM", "=" * 78]
    a, k = o["all"], o["keep"]
    w.append(f"  Part T15h's viable potentials (local minimum, bounded along T9's directions): {o['n']}.")
    w.append(f"  Of those, the Pati-Salam vacuum is the global minimum of the 210's potential (no deeper vacuum on the sphere of")
    w.append(f"  Standard-Model singlet directions, {SPHERE[0]} x {SPHERE[1]} grid refined locally, nor along T9's random"
             f" directions) in {o['n_keep']}")
    w.append(f"  ({100 * o['n_keep'] / o['n']:.0f} %); a deeper vacuum is found on the singlet sphere in {o['deeper_where']['grid']},"
             f" along a random direction in {o['deeper_where']['random']}.")
    w.append("                              all viable                      Pati-Salam vacuum global")
    w.append("  M_I (GeV) 1/6, 1/2, 5/6:     " + ", ".join(f"{v:.1e}" for v in a["M_I"]) + "        "
             + ", ".join(f"{v:.1e}" for v in k["M_I"]))
    w.append("  tau_p (yr) 1/6, 1/2, 5/6:    " + ", ".join(f"{v:.1e}" for v in a["tau"]) + "        "
             + ", ".join(f"{v:.1e}" for v in k["tau"]))
    w.append(f"  above Super-K ({o['lim']:.1e} yr): {100 * a['superk']:.0f} %                           {100 * k['superk']:.0f} %")
    w.append("  R's M_t (GeV) 1/6, 1/2, 5/6: " + ", ".join(f"{v:.2f}" for v in a["M_t"]) + "         "
             + ", ".join(f"{v:.2f}" for v in k["M_t"]))
    wa, wk = math.log(a["tau"][2] / a["tau"][0]), math.log(k["tau"][2] / k["tau"][0])
    ma, mk = math.log(a["M_I"][2] / a["M_I"][0]), math.log(k["M_I"][2] / k["M_I"][0])
    w.append(f"  The 1/6-5/6 band: ln tau {wa:.2f} -> {wk:.2f}, ln M_I {ma:.2f} -> {mk:.2f}"
             f" ({100 * (1 - wk / wa):.0f} % and {100 * (1 - mk / ma):.0f} % narrower).")
    checks = [("the replayed scan reproduces Part T15h's quantiles", all(abs(x / y - 1) < 1e-9 for x, y in
               list(zip(a["M_I"], o["t15h"]["M_I"])) + list(zip(a["tau"], o["t15h"]["tau"])))),
              ("the Pati-Salam vacuum is stationary inside the singlet space (basis check, < 1e-6)", o["stationarity"] < 1e-6),
              ("the condition keeps a non-empty set", o["n_keep"] > 0)]
    w.append("")
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    return "\n".join(w)


if __name__ == "__main__":
    o = main()
    print(report(o))
    print(f"Elapsed: {o['elapsed']:.1f} s")
