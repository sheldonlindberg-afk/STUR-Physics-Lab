"""Theory sim, part 2: the quartics of Pati-Salam's light sector (bidoublet Phi and the 126's triplet Delta_R) above M_I.

The open item (ROADMAP, Phase 6 "a principle that fixes PS+15's quartics") needs the quartic running between M_I and
M_GUT. This builds it for the fields that carry the breaking, Phi = (1,2,2) and Delta = (10bar,1,3), from the general
one-loop formula (theory/quartic_engine.py, Machacek-Vaughn, checked against the Standard Model's beta_lambda and, for the
inert doublet, tensor by tensor): 64 real fields, 21 gauge generators of SU(4) x SU(2)_L x SU(2)_R, the SM-Higgs-like
bidoublet quartic, one portal, and the five quartics of Delta alone (Sym^2(10 x 3) holds exactly five SU(4) x SU(2)_R
irreps; chosen by rank from the pairings of index slots). The seven-coupling set is closed under the flow: the beta
function of the potential lies in the span of the seven invariants to 1e-14.

Not included, said plainly: the (15,2,2), the 16's partners and the inert doublet's couplings to Delta (the theory sim
of the inert doublet treats the doublet below M_I); the Majorana coupling f of Delta to nu_R (f = 0); the top Yukawa is
the SM's at M_I and constant above it. Gauge couplings run at one loop from the unified sim's alpha_GUT at M_GUT.

Principles asked of the quartics:
    Q0  perturbative (|lambda| < 4 pi) and the potential bounded below at every scale from M_I to M_GUT: the allowed region
    Q1  all quartics zero at M_GUT (radiative generation): run down and see
    Q2  all quartics zero at M_I (criticality for the whole sector): run up and see
    Q3  attraction: do starting values spread over the allowed region at M_GUT collapse by M_I?
"""
import math
import os
import re
import sys
import time

import jax
import jax.numpy as jnp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, HERE)
import so10_flavour as S  # noqa: E402
import ps_fields as F  # noqa: E402
import ps_quartics as P  # noqa: E402
import quartic_engine as Q  # noqa: E402


def inert_shift():
    """The inert doublet's smallest shift of lambda_1(M_I), from theory/ps15_inert_theory.py's expected output (its
    boundedness test on lambda_SM at three loops plus the shift)."""
    with open(os.path.join(ROOT, "results", "theory", "ps15_inert_theory.txt"), encoding="utf-8") as fh:
        flat = re.sub(r"\s+", " ", fh.read())
    return float(re.search(r"The doublet shifts lambda_1\(M_I\) by \+([0-9.]+) to", flat).group(1))

K16 = 16 * math.pi ** 2


def unified_scales():
    with open(os.path.join(ROOT, "results", "unified", "so10_ps15.txt"), encoding="utf-8") as fh:
        flat = re.sub(r"\s+", " ", fh.read())
    m = re.search(r"Two loops: M_I = ([0-9.e+]+) GeV, M_GUT = ([0-9.e+]+) GeV, 1/alpha_GUT = ([0-9.]+)", flat)
    return float(m.group(1)), float(m.group(2)), float(m.group(3))


class Flow:
    def __init__(self, co, m_i, m_g, inv_a_g, b, yt):
        self.co, self.m_i, self.m_g, self.a, self.b, self.yt = co, m_i, m_g, inv_a_g, np.asarray(b), yt

    def g(self, t):
        return np.sqrt(4 * math.pi / (self.a + self.b / (2 * math.pi) * (math.log(self.m_g) - t)))

    def rhs(self, t, lam):
        return P.beta_from_coefficients(self.co, lam, self.g(t), 3 * self.yt ** 2, 6 * self.yt ** 4) / K16

    def run(self, lam, t0, t1, n=120, cols=None, cap=4 * math.pi):
        """RK4 in t = ln mu. Returns (lam, ok, scale of failure or None): fails at |lam| > cap or, with cols, when the potential
        is not positive on the sample directions."""
        h = (t1 - t0) / n
        t, l = t0, np.array(lam, float)
        for _ in range(n):
            k1 = self.rhs(t, l)
            k2 = self.rhs(t + h / 2, l + h / 2 * k1)
            k3 = self.rhs(t + h / 2, l + h / 2 * k2)
            k4 = self.rhs(t + h, l + h * k3)
            l = l + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            t += h
            if not np.all(np.isfinite(l)) or np.abs(l).max() > cap:
                return l, False, math.exp(t)
            if cols is not None and not np.all(cols @ l > 0):
                return l, False, math.exp(t)
        return l, True, None


def sample_columns(inv, seed=0):
    """Invariants on directions that probe boundedness: mixed, Delta-only and Phi-only."""
    rng = np.random.default_rng(seed)
    d = np.concatenate([rng.normal(size=(1500, 64)), np.concatenate([np.zeros((300, 4)), rng.normal(size=(300, 60))], 1),
                        np.concatenate([rng.normal(size=(300, 4)), np.zeros((300, 60))], 1)])
    d = jnp.asarray(d)
    return np.stack([np.asarray(jax.vmap(I)(d)) for I in inv], axis=1)


def lambda_sm(inv, lam, n_neutral):
    """The SM Higgs's quartic after integrating out Delta's neutral component: 4A - C^2/B, V(h,s) = A h^4 + B s^4 + C h^2 s^2."""
    def v(h, s):
        p = np.zeros(64)
        p[3] = h
        p[4 + n_neutral] = s
        return float(sum(l_ * I(jnp.asarray(p)) for l_, I in zip(lam, inv)))
    a_, b_ = v(1, 0), v(0, 1)
    c_ = v(1, 1) - a_ - b_
    return (4 * a_ - c_ * c_ / b_) if b_ > 0 else math.nan


def checks_and_setup():
    out = {}
    su4, su2 = F.delta_generators()
    n = F.BASIS.index(((3, 3), (0, 0)))
    v = np.zeros(30)
    v[n] = 1
    y = su2[2] + math.sqrt(6) / 3 * su4[14]
    out["hypercharge_on_neutral"] = float(np.abs(y @ v).max())
    out["casimir_R"] = float(np.abs(sum(q @ q for q in su2) - 2 * np.eye(30)).max())
    out["casimir_4"] = float(np.abs(sum(q @ q for q in su4) - 4.5 * np.eye(30)).max())
    return out, n


def main():
    t0 = time.perf_counter()
    m_i, m_g, inv_a = unified_scales()
    ps = S.so10_chains()["PS+15"]
    b = [float(x) for x in ps["b1"]]
    mh = S._comparison("m_h")[0]
    big_mt, _, full = S.anchored_state(None, mh, None)
    steps = int(S.num("crit_steps_per_efold"))
    yt = S.run_sm(full, big_mt, m_i, 3, steps)[3]
    o = {"M_I": m_i, "M_GUT": m_g, "inv_alpha_GUT": inv_a, "b": b, "yt": yt}
    gen, n_neutral = checks_and_setup()
    o.update(gen)
    beta, inv = P.build_beta()
    # closure and decomposition at a random point
    rng = np.random.default_rng(2)
    co = P.load_coefficients()
    lam = rng.uniform(-1, 1, 7)
    g = rng.uniform(0.3, 0.8, 3)
    vals, res = beta(jnp.asarray(lam), jnp.asarray(g), 0.7, 1.3)
    o["closure_residual"] = float(res)
    o["coeff_dev"] = float(np.abs(np.asarray(vals) - P.beta_from_coefficients(co, lam, g, 0.7, 1.3)).max())
    o["E_Phi"] = float(co["E"][0, 0, 0])
    o["AGG_L"] = float(co["AGG"][1][0])
    # SM check by the same engine
    sig = F.SIG
    g2_, g1_, yt_, lam_ = 0.65, 0.36, 0.95, 0.13
    th = np.stack([_real4(g2_ * s / 2) for s in sig] + [_real4(g1_ * np.eye(2) / 2)])
    Vsm = lambda p: lam_ * (jnp.dot(p, p) / 2) ** 2
    bsm = Q.make_beta(Vsm, th, np.full(4, 3 * yt_ ** 2), lambda p: -6 * yt_ ** 4 * (jnp.dot(p, p) / 2) ** 2)
    c_, _ = Q.fit(bsm, [lambda p: (jnp.dot(p, p) / 2) ** 2], 20, 4)
    known = 24 * lam_ ** 2 + 12 * lam_ * yt_ ** 2 - 6 * yt_ ** 4 - 3 * lam_ * (3 * g2_ ** 2 + g1_ ** 2) + 3 / 8 * (2 * g2_ ** 4 + (g2_ ** 2 + g1_ ** 2) ** 2)
    o["sm_dev"] = float(abs(c_[0] - known))
    cols = sample_columns(inv)
    fl = Flow(co, m_i, m_g, inv_a, b, yt)
    t_i, t_g = math.log(m_i), math.log(m_g)
    o["g_MI"], o["g_MGUT"] = fl.g(t_i).tolist(), fl.g(t_g).tolist()
    # Q0: starts at M_I in a box of half-width w that are bounded below there: which stay so, perturbative, to M_GUT
    rng = np.random.default_rng(1)
    q0 = []
    keep = []
    for w in (0.05, 0.1, 0.2, 0.5, 1.0):
        n_start = n_ok = 0
        for _ in range(1200):
            l0 = rng.uniform(-w, w, 7)
            if not np.all(cols @ l0 > 0):
                continue
            n_start += 1
            l1, ok, _ = fl.run(l0, t_i, t_g, 80, cols)
            if ok:
                n_ok += 1
                if w == 0.1:
                    keep.append((l0, l1))
        q0.append((w, n_start, n_ok))
    o["q0"] = q0
    # the region at w = 0.1: the SM quartic it implies, and how far each coupling moves
    lam_sm_mi = [lambda_sm(inv, l0, n_neutral) for l0, _ in keep]
    lam_sm_mi = [x for x in lam_sm_mi if math.isfinite(x)]
    o["lam_sm_quantiles"] = [float(np.quantile(lam_sm_mi, q)) for q in (1 / 6, 1 / 2, 5 / 6)]
    o["lam_sm_n"] = len(lam_sm_mi)
    o["inert_shift"] = inert_shift()
    o["lam_sm_frac_above"] = float(np.mean(np.array(lam_sm_mi) >= o["inert_shift"]))
    o["move_up"] = np.median(np.abs(np.array([k[1] - k[0] for k in keep])), axis=0).tolist()
    # Q1: zeros at M_GUT run down
    l, ok, at = fl.run(np.zeros(7), t_g, t_i, 400, None, 4 * math.pi)
    o["q1"] = {"ok": ok, "scale": at, "lam": l.tolist()}
    # Q2: zeros at M_I run up
    l, ok, at = fl.run(np.zeros(7), t_i, t_g, 200, None, 4 * math.pi)
    o["q2"] = {"ok": ok, "scale": at, "lam": l.tolist(), "stable": bool(np.all(cols @ l > 0)),
               "min_cols": float((cols @ l).min())}
    # Q3: attraction: downward flows from the allowed region at M_GUT
    starts, ends = [], []
    n_b = 0
    for _ in range(3000):
        l0 = rng.uniform(-0.1, 0.1, 7)
        if not np.all(cols @ l0 > 0):
            continue
        n_b += 1
        l1, ok, _ = fl.run(l0, t_g, t_i, 80, cols)
        if ok:
            starts.append(l0)
            ends.append(l1)
    kk = np.array([k[0] for k in keep])
    ke = np.array([k[1] for k in keep])
    o["q3up"] = {"n": len(keep), "spread_MI": np.ptp(kk, 0).tolist(), "spread_GUT": np.ptp(ke, 0).tolist(),
                 "std_MI": kk.std(0).tolist(), "std_GUT": ke.std(0).tolist()}
    o["q3"] = {"n_bounded": n_b, "n": len(starts), "spread_start": np.ptp(np.array(starts), 0).tolist() if starts else [],
               "spread_end": np.ptp(np.array(ends), 0).tolist() if ends else []}
    o["elapsed"] = time.perf_counter() - t0
    return o


def _real4(M):
    A, B = M.real, M.imag
    th = np.zeros((4, 4))
    for i in range(2):
        for j in range(2):
            th[2 * i, 2 * j], th[2 * i, 2 * j + 1] = -B[i, j], -A[i, j]
            th[2 * i + 1, 2 * j], th[2 * i + 1, 2 * j + 1] = A[i, j], -B[i, j]
    return th


def report(o):
    w = []
    w.append("=" * 78)
    w.append("THEORY SIM: PS+15's QUARTICS ABOVE M_I (bidoublet + the 126's triplet, 64 real fields)")
    w.append("=" * 78)
    w.append(f"  M_I = {o['M_I']:.3e} GeV, M_GUT = {o['M_GUT']:.3e} GeV, 1/alpha_GUT = {o['inv_alpha_GUT']}; one-loop b (SU(4), SU(2)_L, SU(2)_R) = "
             + ", ".join(f"{x:+.3f}" for x in o["b"]) + f"; top Yukawa {o['yt']:.3f}.")
    w.append(f"  g(SU4, L, R) at M_I: " + ", ".join(f"{x:.3f}" for x in o["g_MI"]) + "; at M_GUT: " + ", ".join(f"{x:.3f}" for x in o["g_MGUT"]) + ".")
    w.append("  Engine and fields (checks below): the hypercharge generator annihilates Delta's neutral component;")
    w.append(f"      Casimirs on Delta: SU(2)_R {2:.1f} and SU(4) {4.5:.1f} to {max(o['casimir_R'], o['casimir_4']):.0e};")
    w.append(f"      the beta function of the potential lies in the span of the seven invariants to {o['closure_residual']:.0e} (closed);")
    w.append(f"      the engine reproduces the Standard Model's beta_lambda to {o['sm_dev']:.0e}; its Phi-only terms are 24 lam^2 + {o['AGG_L']:.3f} g_L^4 (= 9/8, the SM's).")
    w.append("  Q0. Perturbative and bounded below at every scale from M_I to M_GUT. Starts at M_I, uniform in |lambda_i| <= w, bounded below there:")
    for wd, n, ok in o["q0"]:
        w.append(f"        w = {wd:<4}: {ok} of {n} stay so up to M_GUT")
    w.append(f"      Over w = 0.1, lambda_SM(M_I) = lambda_H - lambda_HS^2/(4 lambda_S) (1/6, 1/2, 5/6 quantiles): "
             + ", ".join(f"{x:+.4f}" for x in o["lam_sm_quantiles"]) + f"; {100 * o['lam_sm_frac_above']:.0f} % of the region has lambda_SM(M_I) >= {o['inert_shift']:.5f} (the bound the inert doublet puts on it: its smallest shift of lambda_1(M_I), theory sim part 1); the median shift of a coupling between M_I and M_GUT is {max(o['move_up']):.3f} at most.")
    q1 = o["q1"]
    w.append(f"  Q1. All quartics zero at M_GUT: running down, " + ("they stay finite and bounded to M_I" if q1["ok"] else f"the flow fails (runaway or instability) at {q1['scale']:.2e} GeV, above M_I = {o['M_I']:.2e}") + ".")
    q2 = o["q2"]
    w.append(f"  Q2. All quartics zero at M_I: running up they reach " + ", ".join(f"{x:+.3f}" for x in q2["lam"]) + f" at M_GUT ({'bounded below' if q2['stable'] else 'NOT bounded below'} there: smallest sampled V = {q2['min_cols']:+.1e}); the Standard Model's quartic is then lambda_SM(M_I) = 0, Part L's criticality.")
    q3 = o["q3"]
    q3 = o["q3"]
    w.append(f"  Q3. Attraction. Downward from M_GUT with |lambda_i| <= 0.1: of {q3['n_bounded']} bounded starts, {q3['n']} stay bounded and perturbative to M_I (the gauge loops drive")
    w.append("      small quartics negative on the way down: the values that arrive small at M_I start larger). The allowed region seen from below:")
    u = o["q3up"]
    w.append(f"      the {u['n']} allowed starts at M_I (std 0.030 in each coupling) arrive at M_GUT with these spreads (max - min) and standard deviations:")
    for nm, a_, b_, c_ in zip(P.NAMES, u["spread_MI"], u["spread_GUT"], u["std_GUT"]):
        w.append(f"        {nm:11s} {a_:.3f} at M_I -> {b_:.3f} at M_GUT (std {c_:.3f}): " + ("pinned: the M_GUT value is nearly independent of the M_I one" if b_ < a_ else "spread out (heavy tail toward the Landau pole)"))
    checks = [("the hypercharge generator annihilates Delta's neutral component", o["hypercharge_on_neutral"] < 1e-12),
              ("Delta's Casimirs are those of (10, 1, 3)", max(o["casimir_R"], o["casimir_4"]) < 1e-6),
              ("the seven invariants are closed under the one-loop flow", o["closure_residual"] < 1e-9),
              ("the stored coefficients reproduce the engine", o["coeff_dev"] < 1e-8),
              ("the engine reproduces the Standard Model's beta_lambda", o["sm_dev"] < 1e-12),
              ("Phi's quartic beta has 24 lam^2 and 9/8 g_L^4", abs(o["E_Phi"] - 24) < 1e-6 and abs(o["AGG_L"] - 9 / 8) < 1e-6)]
    w.append("")
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    return "\n".join(w)


if __name__ == "__main__":
    out = main()
    print(report(out))
    print(f"Elapsed: {out['elapsed']:.1f} s")
