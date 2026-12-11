"""A theory sim: B1 and B2 of theory/ps15_mi_boundary.py with the inert doublet's running at two loops.

B1 (the vacuum edge M_I = mu_c) and B2 (lambda_H(M_I) = 0, the same edge at tree level) rest on the doublet's shift of
lambda_1 = lambda_SM + shift. That script computes the shift at one loop; here it is computed at two loops and the
same scan is repeated (the boundedness test on the accurate lambda_1, the top mass at 0 and +2 sigma).

The two-loop betas are not quoted from a paper: they are derived from the general two-loop formulas
(theory/general_rge.py) applied to the field content (theory/sm_models.py), fitted to exact rational polynomials, and
checked: (1) the O(N) model's two-loop beta -(3N + 14)/3 for N = 1-4 (the pure-scalar terms); (2) the Standard
Model's two-loop beta_lambda and beta_yt equal the repository's quoted LAMBDA_2L and YT_2L coefficient by coefficient
(gauge, Yukawa and mixed terms); (3) the doublet's one-loop betas equal theory/inert_running.py's; (4) the doublet's
two-loop betas close on its five quartics (gauge covariance) and are symmetric under H <-> Phi when y_t = 0.

The shift is the difference of two runs at two loops (SM + doublet, SM alone, both from the doublet's relic mass with
the same couplings there), added to the repository's three-loop lambda_SM. Matching at the doublet's mass is at tree
level: in MS-bar at mu = M the one-loop heavy-doublet bubble has no constant, and the doublet's mass splittings
(lambda_4,5 v^2/M) are a few GeV.
"""
import math
import os
import re
import sys
import time
from fractions import Fraction

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import so10_flavour as S  # noqa: E402
import general_rge as R  # noqa: E402
import sm_models as SM  # noqa: E402
import inert_running as I  # noqa: E402
import ps15_inert_theory as T  # noqa: E402
import ps15_mi_boundary as B  # noqa: E402

K16 = 16 * math.pi ** 2
SEED = 20261206
MAX_DEN = 100000


def fit_betas(inert, rng):
    """Exact rational two-loop (and one-loop) polynomials in z = (l1..ln, g1^2, g2^2, g3^2, y_t^2): for each quartic
    and for beta_yt / y_t. Returns ({name: {monomial: Fraction}}, largest closure residual, largest rounding miss)."""
    nl = 5 if inert else 1
    nv = nl + 4
    mons = {d: R.monomials(nv, d) for d in (1, 2, 3)}
    pts = rng.uniform(0.3, 1.3, size=(len(mons[3]) + 25, nv))
    rows, closure = [], 0.0
    for z in pts:
        lam = list(z[:nl]) + [0.0] * (5 - nl)
        yt = math.sqrt(z[nl + 3])
        o = SM.betas(inert, tuple(np.sqrt(z[nl:nl + 3])), yt, lam)
        closure = max(closure, o["closure"])
        rows.append([*o["lam"][0][:nl], *o["lam"][1][:nl], o["yt"][0] / yt, o["yt"][1] / yt])
    rows = np.array(rows).real
    out, miss = {}, 0.0
    names = [(f"l{k + 1}_1", k, 2) for k in range(nl)] + [(f"l{k + 1}_2", nl + k, 3) for k in range(nl)]
    names += [("yt_1", 2 * nl, 1), ("yt_2", 2 * nl + 1, 2)]
    for name, col, deg in names:
        A = np.array([[np.prod(z ** np.array(p)) for p in mons[deg]] for z in pts])
        c, *_ = np.linalg.lstsq(A, rows[:, col], rcond=None)
        fr = {p: Fraction(float(x)).limit_denominator(MAX_DEN) for p, x in zip(mons[deg], c)}
        miss = max(miss, max(abs(float(fr[p]) - x) for p, x in zip(mons[deg], c)))
        out[name] = {p: f for p, f in fr.items() if f != 0}
    return out, closure, miss


class Poly:
    """sum_k c_k prod_i z_i^e_ki, vectorized."""

    def __init__(self, coef):
        self.e = np.array(list(coef.keys()), dtype=float)
        self.c = np.array([float(v) for v in coef.values()])

    def __call__(self, z):
        return float(self.c @ np.prod(np.power(z, self.e), axis=1))


class Flow:
    """Two-loop running of (g1, g2, g3, y_t, l1..ln) with the fitted betas and the gauge b's of the field content."""

    def __init__(self, polys, inert):
        self.nl = 5 if inert else 1
        self.p1 = [Poly(polys[f"l{k + 1}_1"]) for k in range(self.nl)]
        self.p2 = [Poly(polys[f"l{k + 1}_2"]) for k in range(self.nl)]
        self.y1, self.y2 = Poly(polys["yt_1"]), Poly(polys["yt_2"])
        if inert:
            b1, b2 = S.dm_candidate_running(S.PS15_DM)
        else:
            b1, b2 = S.sm_gauge_b(), S.sm_two_loop_b()
        self.b1 = [float(v) for v in b1]
        self.b2 = [[float(v) for v in r] for r in b2]
        self.dt = [float(v) for v in S.GAUGE_2L_YT]

    def rhs(self, s):
        g, yt, l = s[:3], s[3], s[4:4 + self.nl]
        a = [x * x for x in g]
        z = np.array(list(l) + a + [yt * yt])
        dg = [g[i] ** 3 / K16 * (self.b1[i] + (sum(self.b2[i][j] * a[j] for j in range(3)) - self.dt[i] * yt * yt) / K16)
              for i in range(3)]
        dy = yt * (self.y1(z) + self.y2(z) / K16) / K16
        dl = [(p1(z) + p2(z) / K16) / K16 for p1, p2 in zip(self.p1, self.p2)]
        return dg + [dy] + dl

    def integrate(self, state, t0, t1, per_efold=8):
        n = max(int(abs(t1 - t0) * per_efold), 4)
        h = (t1 - t0) / n
        s = list(state)
        path = [(t0, list(s))]
        for _ in range(n):
            if max(abs(x) for x in s[4:]) > 50:
                path.append((path[-1][0], list(s)))
                break
            k1 = self.rhs(s)
            k2 = self.rhs([a + h / 2 * b for a, b in zip(s, k1)])
            k3 = self.rhs([a + h / 2 * b for a, b in zip(s, k2)])
            k4 = self.rhs([a + h * b for a, b in zip(s, k3)])
            s = [a + h / 6 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(s, k1, k2, k3, k4)]
            path.append((path[-1][0] + h, list(s)))
        return s, path


def run():
    t_start = time.time()
    rng = np.random.default_rng(SEED)
    checks = []
    # (1) O(N)
    on = []
    for n in (1, 2, 3, 4):
        b1, b2 = R.quartic_beta(SM.on_model(n, 1.0), 2)
        on.append(abs(b1[0, 0, 0, 0] - (n + 8) / 3) + abs(b2[0, 0, 0, 0] + (3 * n + 14) / 3))
    checks.append(("engine: the O(N) model's betas (N + 8)/3 and -(3N + 14)/3, N = 1-4 (to 1e-12)", max(on) < 1e-12,
                   f"{max(on):.1e}"))
    # (2) the SM's two-loop betas against the repository's quoted coefficients
    smp, sm_clos, sm_miss = fit_betas(False, rng)
    quoted = {}
    for a, pl, py, p3, p2, p1 in S.LAMBDA_2L:                 # d/d ln mu^2: times 2; z = (l, g1^2, g2^2, g3^2, yt^2)
        quoted[(pl, p1, p2, p3, py)] = 2 * a
    lam_ok = quoted == smp["l1_2"]
    c = S.YT_2L
    yq = {(0, 0, 0, 0, 2): c[0], (1, 0, 0, 0, 1): c[1], (0, 0, 0, 1, 1): c[2], (0, 0, 1, 0, 1): c[3],
          (0, 1, 0, 0, 1): c[4], (2, 0, 0, 0, 0): c[5], (0, 0, 0, 2, 0): c[6], (0, 0, 2, 0, 0): c[7],
          (0, 2, 0, 0, 0): c[8], (0, 0, 1, 1, 0): c[9], (0, 1, 0, 1, 0): c[10], (0, 1, 1, 0, 0): c[11]}
    yq = {k: Fraction(v) for k, v in yq.items() if v != 0}
    checks.append(("engine: the SM's two-loop beta_lambda equals LAMBDA_2L term by term (21 rational coefficients)",
                   lam_ok, f"{len(smp['l1_2'])} terms"))
    checks.append(("engine: the SM's two-loop beta_yt equals YT_2L term by term (12 rational coefficients)",
                   yq == smp["yt_2"], f"{len(smp['yt_2'])} terms"))
    # (3), (4) the doublet
    idp, id_clos, id_miss = fit_betas(True, rng)
    dev1 = 0.0
    for _ in range(5):
        lam = list(rng.uniform(-0.5, 0.5, 5))
        g = list(rng.uniform(0.4, 1.2, 3))
        yt = float(rng.uniform(0.5, 1.0))
        z = np.array(lam + [x * x for x in g] + [yt * yt])
        ref = I.beta(lam, g[1], g[0] * math.sqrt(3 / 5), yt)
        mine = [Poly(idp[f"l{k + 1}_1"])(z) for k in range(5)]
        dev1 = max(dev1, max(abs(a - b) for a, b in zip(mine, ref)))
    checks.append(("engine: the doublet's one-loop betas equal theory/inert_running.py's (to 1e-12)", dev1 < 1e-12,
                   f"{dev1:.1e}"))
    checks.append(("engine: the doublet's two-loop betas close on its five quartics (gauge covariance, to 1e-10)",
                   max(sm_clos, id_clos) < 1e-10, f"{max(sm_clos, id_clos):.1e}"))
    swap = {(e[1], e[0]) + e[2:]: v for e, v in idp["l1_2"].items() if e[8] == 0}
    sym_ok = swap == {e: v for e, v in idp["l2_2"].items() if e[8] == 0}
    checks.append(("engine: at y_t = 0 beta_l1(l1, l2) = beta_l2(l2, l1) at two loops (H <-> Phi)", sym_ok, ""))
    checks.append(("engine: every fitted coefficient is rational to 1e-9 (denominators <= 1e5)",
                   max(sm_miss, id_miss) < 1e-9, f"{max(sm_miss, id_miss):.1e}"))

    # the scan of theory/ps15_mi_boundary.py with the two-loop flows
    res = B.run(flows=(Flow(idp, True), Flow(smp, False)), sigmas=(0, 2))
    checks.extend(res["checks"])
    with open(os.path.join(ROOT, "results", "theory", "ps15_mi_boundary.txt"), encoding="utf-8") as fh:
        one = {m.group(1): m.groups() for m in re.finditer(
            r"^\s+([0-9.]+) \(\+\d sig\)\s+(\d+)\s+(\d+) \(\s*(\d+)\)\s+([+-][0-9.]+)\s+(\d+) \(([0-9.e+]+), ([0-9.e+]+)\)\s+(\d+)",
            fh.read(), re.M)}
    res.update({"idp": idp, "smp": smp, "one_loop": one, "elapsed": time.time() - t_start})
    res["checks"] = checks
    return res


def term_count(poly):
    return len(poly)


def report(res):
    L = ["=" * 78, "THEORY SIM: B1/B2 WITH THE INERT DOUBLET AT TWO LOOPS (PS+15)", "=" * 78]
    idp = res["idp"]
    L.append("  Two-loop betas from the general formulas (theory/general_rge.py), fitted to exact rationals:")
    L.append("    " + ", ".join(f"beta_{k}: {term_count(idp[k + '_2'])} terms" for k in ("l1", "l2", "l3", "l4", "l5", "yt")))
    nd = [e for e in idp["l1_2"] if any(e[1:5])]
    L.append(f"    beta_l1 at two loops has {len(nd)} terms with the doublet's quartics (the SM's beta_lambda has "
             f"{term_count(res['smp']['l1_2'])} in all).")
    L.append("")
    L.append("  theory/ps15_mi_boundary.py's scan with the doublet's shift at two loops (one loop from that script's output):")
    L.append("    M_t (GeV)  loops  safe to M_I  smallest lambda_1(M_I)  edges below M_P (first)   edges <= "
             f"{res['ref']['T7'][1]:.1e}")
    for s_, k in zip(res["scans"], res["sigmas"]):
        key = f"{s_['M_t']:.2f}"
        o = res["one_loop"].get(key)
        if o:
            L.append(f"    {key}   one     {int(o[2]):4d}        {o[4]}                {int(o[5]):4d} ({float(o[6]):.1e})"
                     f"            {int(o[8])}")
        e = s_["edges"]
        L.append(f"    {key}   two     {s_['n_p0']:4d}        {s_['min_at_mi'][0]:+.5f}                {len(e):4d} "
                 f"({e[0][0]:.1e})            {len(s_['edges_band'])}")
    c = res["scans"][0]
    bound, pull = B.criticality(res, c)
    o = res["one_loop"].get(f"{c['M_t']:.2f}")
    d = c["min_at_mi"][0] - float(o[4]) if o else float("nan")
    L.append(f"  The two-loop terms move the smallest lambda_1(M_I) by {d:+.5f}; criticality at M_I (P1) predicts m_h <= "
             f"{bound:.2f} GeV,")
    L.append(f"  {pull:.2f} sigma below the measured {res['mh']:.2f}. The earliest vacuum edge, {c['edges'][0][0]:.1e} GeV at "
             f"{c['edges'][0][1]}, is where B1 and B2")
    L.append("  would put M_I: a lower bound, the doublet's quartics an unknown traded for M_I.")
    L.append("")
    ok = sum(1 for _, x, _ in res["checks"] if x)
    L.append(f"SELF-CHECKS: {ok}/{len(res['checks'])} checks pass")
    for name, x, detail in res["checks"]:
        L.append(f"  [{'PASS' if x else 'FAIL'}] {name}" + (f" ({detail})" if detail else ""))
    L.append(f"Elapsed: {res['elapsed']:.1f} s")
    return "\n".join(L)


def main():
    res = run()
    print(report(res))
    return 0 if all(x for _, x, _ in res["checks"]) else 1


if __name__ == "__main__":
    sys.exit(main())
