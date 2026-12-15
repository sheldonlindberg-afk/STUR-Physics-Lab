"""PS+15's one-loop matching at M_I: the threshold in the light Higgs quartic (registered before any run).

QUESTION. Part T15g's vacuum condition is tree-level: integrating out the 126's B - L breaking field along the valley of
the potential gives lambda_SM(M_I) = lambda_H - lambda_HS^2/(4 lambda_S) (Elias-Miro et al. 2012), and the vacuum needs
that to be positive. At one loop the light theory's coupling is lambda_SM(M_I) = lambda_tree + Delta, so the condition
reads lambda_1(M_I) > Delta, and T15g put |Delta| <= 1/(16 pi^2) for couplings of one. theory/ps15_doublet_ceiling.py
showed that band moves the proton floor's counts as much as the dark-matter doublet does. What is Delta?

THE LIGHT SECTOR ABOVE M_I. theory/ps15_quartics_theory.py's fields: the bidoublet Phi = (1,2,2) (a real 4-vector) and
the 126's triplet Delta = (10bar,1,3) (30 complex), with SU(4) x SU(2)_L x SU(2)_R (theory/ps_fields.py), and its seven
quartics (theory/ps_quartics.py: lam_Phi, the portal, five of Delta alone), plus the two mass terms. Delta's neutral
component takes the vev s0 (v_R), set so that M_WR = M_I; Phi's mass term is tuned so that the light Higgs is massless
at tree level (the hierarchy), which leaves its quartic lambda_tree = 4A - C^2/B on the valley
V(h, s) = A h^4 + B s^4 + C h^2 s^2 + mass terms (the minimum over s at each h). At the vacuum's edge lambda_tree = 0.

THE MATCHING. Landau gauge, MS-bar, the effective potential V_1 = 1/(64 pi^2) [sum_scalars f(m^2, 3/2) + 3 sum_vectors
f(M^2, 5/6)], f(x, c) = x^2 (ln x/mu^2 - c), at mu = M_I, along the tree valley phi(h) = h e_H + s(h) e_N. The full
theory's light states (the Higgs, the three would-be Goldstones of W and Z, W, Z, photon, gluons; and the nine
Goldstones eaten by W_R, Z' and the leptoquarks, massless in Landau gauge) have masses equal to the SM's at O(h^2), so
their f's match the SM's up to O(h^6 ln h): in the method of regions the loops with only light lines are scaleless
and vanish. What is left, the threshold, is the heavy states' part:
    Delta = 4 x [h^4 coefficient of V_1 restricted to the heavy eigenvalues]  (V = lambda h^4 / 4),
heavy-light mixing included (the heavy eigenvalues' shifts). The heavy sum is analytic in h while the heavy and light
eigenvalues stay apart, so its h^4 coefficient is taken as a Cauchy integral on a circle in complex h (the mass
matrices are bilinear in the fields, so they continue analytically): no small difference of large numbers.

LEFT OUT, STATED. The (15,2,2) near M_I (no quartic model of it yet; it would add its own threshold); the right-handed
neutrinos' Majorana coupling to Delta (f = 0, as in theory/ps15_quartics_theory.py), so no heavy fermion; the top is light
on both sides; the inert doublet's heavy partners. The Pati-Salam vacuum is asked to be a local minimum (every
non-Goldstone mass^2 positive), not the global one.

THE QUARTICS. Uniform in |lambda_i| <= w (w = 0.1, 0.3, 1), kept when B > 0, the neutral vev is a local minimum, the
quartic potential is positive on theory/ps15_quartics_theory.py's sample directions at M_I, and lam_Phi is then set to
the edge, lam_Phi = C^2/B; also reported: the subset that stays bounded and perturbative to M_GUT (that script's flow).
Gauge couplings at M_I from PS+15's two-loop solution.

THEN. Delta's distribution, and the dark-matter doublet's caps (theory/ps15_doublet_ceiling.py) with lambda_1 held
above Delta in place of 0: shifts of minus the small-'scale' subset's median and 5/6 quantile (all widths pooled) and
of minus w = 0.1's 1/6 quantile and median (all kept points), against the +/- 1/(16 pi^2) band; counts at the central
M_t and, on LZ's slice, the chance that Hyper-K sees e+ pi0.

SELF-CHECKS. (a) The light vectors: M_W^2 = g_L^2 h^2/4 and M_Z^2 = (g_L^2 + g'^2) h^2/4 with 1/g'^2 = 1/g_R^2 + 2/(3 g_4^2),
12 massless at h = 0, 9 heavy; (b) 13 scalar zero modes at h = 0 (4 of Phi, 9 Goldstones) at every kept point, and at
the edge the light Higgs's mass^2 is O(h^4); (c) a toy (one light field and a heavy singlet with a vev, lambda_tree
> 0): the Cauchy heavy-state coefficient equals a 50-digit brute force of V_1(full) - V_1(EFT) fitted at small h;
(d) Delta moves by less than 1e-6 x max(1, |Delta|) when the points double and the radius halves or doubles (a smaller radius
costs round-off, a larger one nears the next singularity); (e) the portal invariant used
for derivatives, (|Phi|^2/2)(|Delta|^2/2), equals theory/ps_quartics.py's at random points (that one is written with
|T|, whose second derivative at zero entries is undefined); (f) the RG: Delta's numerical d/d ln mu equals
(beta_SM - beta_tree)/(16 pi^2), beta_SM the SM's gauge part at lambda = y_t = 0 and beta_tree that of 4A - C^2/B from
theory/ps_quartics.py's one-loop betas, an independent test of every log in the heavy sum, mixing included.

RELIABILITY, REPORTED. Delta is large where B is small next to C (the tree elimination divides by B, and the gauge
loops shift the heavy field's own quartic B by about g^4/(16 pi^2)); and the heavy masses can spread over decades, so
one-loop matching at the single mu = M_I leaves logs unsummed. Two subsets are reported beside all points: |Delta| <
(C^2/B)/2, and 'scale' = |d Delta/d ln mu| x ln(heaviest/lightest heavy mass) < 1/(16 pi^2).

    python theory/ps15_mi_matching.py        (about sixteen minutes on four cores; MM_DRAWS sets the draws per width)
"""
import concurrent.futures as cf
import math
import multiprocessing as mp
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, HERE)
import jax  # noqa: E402
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp  # noqa: E402
import mpmath  # noqa: E402
import so10_flavour as S  # noqa: E402
import ps_fields as F  # noqa: E402
import ps_quartics as P  # noqa: E402

K64 = 64 * math.pi ** 2
N_LIGHT_S, N_LIGHT_V = 13, 12
WIDTHS = (0.1, 0.3, 1.0)
DRAWS = int(os.environ.get("MM_DRAWS", 60000))                 # per width
N_CAUCHY, RHO = 64, 0.1        # points on the circle; radius = RHO x the lightest heavy mass (and <= RHO)
SEED = 20261215


# --------------------------------------------------------------------------- the model's pieces
def invariants():
    inv = list(P.invariants())
    inv[1] = lambda p: (jnp.dot(p[:4], p[:4]) / 2) * (jnp.dot(p[4:], p[4:]) / 2)
    return inv


def setup():
    inv = invariants()
    n = F.BASIS.index(((3, 3), (0, 0)))
    e_h, e_n = np.zeros(64), np.zeros(64)
    e_h[3], e_n[4 + n] = 1.0, 1.0
    hs = [jax.jit(jax.hessian(I)) for I in inv]
    H = lambda k, v: np.asarray(hs[k](jnp.asarray(v)))
    hhh = np.stack([H(k, e_h) for k in range(7)])
    hss = np.stack([H(k, e_n) for k in range(7)])
    hhs = np.stack([H(k, e_h + e_n) for k in range(7)]) - hhh - hss
    ival = lambda v: np.array([float(I(jnp.asarray(v))) for I in inv])
    i_h, i_n, i_hn = ival(e_h), ival(e_n), ival(e_h + e_n)
    sol = S.solve_chain(S.so10_chains()["PS+15"], S._float_inputs(), 2)
    g4, g2l, g2r = (math.sqrt(4 * math.pi / float(x)) for x in sol["inv_alpha_MI"])
    th = F.all_generators(g4, g2l, g2r)
    a_v, b_v = th @ e_h, th @ e_n                                  # (21, 64): theta_A e_H, theta_A e_N
    mwr2_unit = float(b_v[18] @ b_v[18])                           # SU(2)_R's T1 on the unit neutral vev: M_WR^2 / s^2
    pr = np.random.default_rng(0).normal(size=(5, 64))
    port_dev = max(abs(float(P.invariants()[1](jnp.asarray(p))) - float(inv[1](jnp.asarray(p)))) for p in pr)
    return {"hhh": hhh, "hss": hss, "hhs": hhs, "i_h": i_h, "i_n": i_n, "i_hn": i_hn, "a": a_v, "b": b_v,
            "g": (g4, g2l, g2r), "s0": 1 / math.sqrt(mwr2_unit), "M_I": sol["M_I"], "port_dev": port_dev, "inv": inv}


def abc(m, lam):
    a_ = float(lam @ m["i_h"])
    b_ = float(lam @ m["i_n"])
    return a_, b_, float(lam @ m["i_hn"]) - a_ - b_


class Point:
    """One quartic point: the valley, the field-dependent mass matrices (complex h allowed), the heavy sums."""

    def __init__(self, m, lam):
        self.m, self.lam = m, np.asarray(lam, float)
        self.A, self.B, self.C = abc(m, self.lam)
        s0 = m["s0"]
        self.s0 = s0
        self.mdel2, self.mphi2 = 4 * self.B * s0 ** 2, 2 * self.C * s0 ** 2
        self.lam_tree = 4 * self.A - self.C ** 2 / self.B
        self.Hhh = np.tensordot(self.lam, m["hhh"], 1)
        self.Hss = np.tensordot(self.lam, m["hss"], 1)
        self.Hhs = np.tensordot(self.lam, m["hhs"], 1)
        self.mass = np.diag([-self.mphi2] * 4 + [-self.mdel2] * 60)

    def s(self, h):
        return self.s0 * np.sqrt(1 - self.C * h * h / (2 * self.B * self.s0 ** 2) + 0j)

    def scalar(self, h):
        s = self.s(h)
        return h * h * self.Hhh + h * s * self.Hhs + s * s * self.Hss + self.mass

    def vector(self, h):
        v = h * self.m["a"] + self.s(h) * self.m["b"]
        return v @ v.T

    def spectra(self, h):
        return np.linalg.eigvals(self.scalar(h)), np.linalg.eigvals(self.vector(h))


def f(x, c, lnmu2=0.0):
    return x * x * (np.log(x) - lnmu2 - c)


def heavy_sum(pt, h, lnmu2=0.0):
    es, ev = pt.spectra(h)
    hs_ = es[np.argsort(np.abs(es))][N_LIGHT_S:]
    hv_ = ev[np.argsort(np.abs(ev))][N_LIGHT_V:]
    return np.sum(f(hs_, 1.5, lnmu2)) + 3 * np.sum(f(hv_, 5 / 6, lnmu2))


def cauchy_c4(fun, r, n=N_CAUCHY):
    """h^4 coefficient of an even analytic fun(h): (1/n) sum fun(r e^{i t}) e^{-4 i t} / r^4."""
    t = 2 * math.pi * np.arange(n) / n
    vals = np.array([fun(r * np.exp(1j * tt)) for tt in t])
    return float(np.real(np.mean(vals * np.exp(-4j * t))) / r ** 4)


def threshold(pt, rho=RHO, n=N_CAUCHY, lnmu2=0.0):
    """Delta = 4 c4 / (64 pi^2) of the heavy states (units: M_I = M_WR = 1; mu^2 = e^lnmu2)."""
    es, _ = pt.spectra(0.0)
    heavy0 = np.sort(np.abs(es))[N_LIGHT_S:]
    r = min(rho, rho * math.sqrt(heavy0[0]))
    return 4 * cauchy_c4(lambda h: heavy_sum(pt, h, lnmu2), r, n) / K64, r


def slope(pt, co):
    """d Delta / d ln mu that the RG demands: (beta_SM(lambda = 0, y_t = 0) - beta of 4A - C^2/B) / (16 pi^2)."""
    g4, g2l, g2r = pt.m["g"]
    gp2 = 1 / (1 / g2r ** 2 + 2 / (3 * g4 ** 2))
    bl = np.asarray(P.beta_from_coefficients(co, pt.lam, np.array([g4, g2l, g2r]), 0.0, 0.0))
    b_a, b_b = float(bl @ pt.m["i_h"]), float(bl @ pt.m["i_n"])
    b_c = float(bl @ pt.m["i_hn"]) - b_a - b_b
    b_tree = 4 * b_a - 2 * pt.C * b_c / pt.B + pt.C ** 2 * b_b / pt.B ** 2
    b_sm = 3 / 8 * (2 * g2l ** 4 + (g2l ** 2 + gp2) ** 2)
    return (b_sm - b_tree) / (16 * math.pi ** 2)


def heavy_range(pt):
    """ln of the lightest and heaviest heavy mass (scalars and vectors at h = 0)."""
    es, ev = pt.spectra(0.0)
    hs_ = np.sort(np.abs(es))[N_LIGHT_S:]
    hv_ = np.sort(np.abs(ev))[N_LIGHT_V:]
    return 0.5 * math.log(min(hs_[0], hv_[0])), 0.5 * math.log(max(hs_[-1], hv_[-1]))


# --------------------------------------------------------------------------- the toy check (c)
def toy_check():
    """V = -mh2 h^2/2 - ms2 s^2/2 + A h^4 + B s^4 + C h^2 s^2 with s0 = 1, mh2 tuned (light massless at O(h^0)),
    lambda_tree = 4A - C^2/B > 0. Cauchy on the heavy eigenvalue vs mp brute force of f(full) - f(EFT)."""
    A_, B_, C_ = 0.05, 0.2, 0.1
    s0 = 1.0
    ms2, mh2 = 4 * B_ * s0 ** 2, 2 * C_ * s0 ** 2
    lam_t = 4 * A_ - C_ ** 2 / B_

    def mats(h, sq):
        s = sq(s0 ** 2 - C_ * h * h / (2 * B_))
        return [[-mh2 + 12 * A_ * h * h + 2 * C_ * s * s, 4 * C_ * h * s],
                [4 * C_ * h * s, -ms2 + 12 * B_ * s * s + 2 * C_ * h * h]]

    def heavy(h):
        M = np.array(mats(h, lambda x: np.sqrt(x + 0j)), complex)
        e = np.linalg.eigvals(M)
        return f(e[np.argmax(np.abs(e))], 1.5)
    c4_cauchy = cauchy_c4(heavy, 0.1)
    mpmath.mp.dps = 60

    def diff(h):
        M = mpmath.matrix(mats(h, mpmath.sqrt))
        ev = mpmath.eigsy(M)[0]
        tot = sum(e * e * (mpmath.log(abs(e)) - mpmath.mpf(3) / 2) for e in ev if e != 0)
        x = 3 * lam_t * h * h
        return tot - x * x * (mpmath.log(x) - mpmath.mpf(3) / 2)
    hs = [mpmath.mpf(k) * mpmath.mpf("1e-6") for k in (1, 2, 3, 4, 5, 6)]
    # D(h) = c0 + c2 h^2 + c4 h^4 + O(h^6 ln h): fit c0, c2, c4, c6 on the six points (the log term is far below)
    Mx = mpmath.matrix([[h ** (2 * k) for k in range(4)] for h in hs[:4]])
    coef = mpmath.lu_solve(Mx, mpmath.matrix([diff(h) for h in hs[:4]]))
    return {"cauchy": c4_cauchy, "brute": float(coef[2]), "lam_tree": lam_t}


# --------------------------------------------------------------------------- sampling
def keep_point(m, lam, cols):
    """B > 0, the edge (lam_Phi = C^2/B), a local minimum with exactly 13 scalar zero modes, bounded on the columns."""
    lam = np.array(lam, float)
    _, b_, c_ = abc(m, lam)
    if b_ <= 0:
        return None
    lam[0] = c_ * c_ / b_ / (4 * m["i_h"][0])                      # 4A = lam_Phi * 4 I0(e_H) = C^2/B
    pt = Point(m, lam)
    es = np.linalg.eigvalsh(np.real(pt.scalar(0.0)))
    scale = np.abs(es).max()
    if (es < -1e-10 * scale).any() or int((np.abs(es) <= 1e-10 * scale).sum()) != N_LIGHT_S:
        return None
    if cols is not None and not np.all(cols @ lam > 0):
        return None
    return pt


def run_width(args):
    w, seed, draws = args
    import ps15_quartics_theory as QT
    m = setup()
    cols = QT.sample_columns(m["inv"])
    co = P.load_coefficients()
    mh = S._comparison("m_h")[0]
    big_mt, _, full = S.anchored_state(None, mh, None)
    yt = S.run_sm(full, big_mt, m["M_I"], 3, int(S.num("crit_steps_per_efold")))[3]
    m_i, m_g, inv_a = QT.unified_scales()
    fl = QT.Flow(co, m_i, m_g, inv_a, [float(x) for x in S.so10_chains()["PS+15"]["b1"]], yt)
    rng = np.random.default_rng(seed)
    out = []
    tried = kept_b = 0
    for _ in range(draws):
        tried += 1
        pt = keep_point(m, rng.uniform(-w, w, 7), cols)
        if pt is None:
            continue
        kept_b += 1
        d_, r_ = threshold(pt)
        _, ok, _ = fl.run(pt.lam, math.log(m_i), math.log(m_g), 80, cols)
        sl = slope(pt, co)
        lo, hi = heavy_range(pt)
        out.append({"lam": pt.lam.tolist(), "delta": d_, "to_gut": bool(ok), "r": r_, "slope": sl, "lo": lo, "hi": hi,
                    "spread": abs(sl) * (hi - lo), "lam_phi": pt.C ** 2 / pt.B, "c_over_b": pt.C / pt.B})
    return {"w": w, "tried": tried, "kept": kept_b, "points": out}


# --------------------------------------------------------------------------- the doublet feed
def caps_with(args):
    """theory/ps15_doublet_ceiling.py's caps at one top mass, with this script's shifts on lambda_1."""
    mt, shifts = args
    import ps15_doublet_ceiling as DC
    DC.SHIFTS = tuple(shifts)
    return DC.caps_at(mt)


def doublet_feed(shifts, w):
    import ps15_doublet_ceiling as DC
    inv = DC.inverse_side()
    ks = [k_ for k_, _, _ in inv["table"]]
    mts = [inv["M_t"] + k_ * inv["sigma_M_t"] for k_ in ks]
    with cf.ProcessPoolExecutor(max_workers=4, mp_context=mp.get_context("spawn")) as ex:
        scans = list(ex.map(caps_with, [(mt, shifts) for mt in mts]))
    ci = ks.index(0.0)
    hk, sk = inv["targets"]["Hyper-K 90 % CL"], inv["targets"]["Super-K"]
    names = ("beyond Hyper-K", "Hyper-K", "below Super-K", "none", "no window")

    def bucket(f_, g_, c_):
        if f_ is None:
            return "none"
        if c_ < inv["lepto_floor"]:
            return "no window"
        if g_ == "<" or f_ < sk:
            return "below Super-K"
        return "Hyper-K" if f_ < hk else "beyond Hyper-K"
    w(f"  theory/ps15_doublet_ceiling.py's points (lambda_2, lambda_3, lambda_4 with M_Phi), I6's floor table (heavy"
      f" masses^2 >= {inv['eps']:.0e} of the box), lambda_1 held above Delta at M_I. Counts at the central M_t"
      f" ({inv['M_t']:.2f} GeV):")
    w("  beyond Hyper-K's reach / within it / below Super-K's limit / no cap below M_P / no window (cap below "
      f"leptogenesis's {inv['lepto_floor']:.1e} GeV)")
    summary = {}
    for subset, pred in (("all points", lambda q: True), ("LZ's slice", lambda q: q[2] == -q[1])):
        for lab, s_ in shifts:
            cnt = {n_: 0 for n_ in names}
            chs = []
            for j, p_ in enumerate(scans[ci]["points"]):
                if not pred(p_["q"]):
                    continue
                c_ = p_["cap"][lab]
                f_, g_ = DC.floor_at(inv["table"], c_) if c_ is not None else (None, None)
                cnt[bucket(f_, g_, c_)] += 1
                caps = [sc["points"][j]["cap"][lab] for sc in scans]
                if subset == "LZ's slice" and all(x_ is not None for x_ in caps) and c_ >= inv["lepto_floor"]:
                    fl = [DC.floor_at(inv["table"], x_)[0] for x_ in caps]
                    kc = DC.crossing_k(ks, fl, hk)
                    mc = inv["M_t"] + kc * inv["sigma_M_t"]
                    chs.append(DC._phi((mc - inv["M_t"]) / inv["sigma_total"]["Hyper-K 90 % CL"])
                               if math.isfinite(kc) else (0.0 if kc < 0 else 1.0))
            n_ = sum(cnt.values())
            w(f"    {subset:<11s} shift {lab:<34s} ({s_:+.4f}) {n_:4d}: " + " / ".join(f"{cnt[x_]}" for x_ in names))
            summary[(subset, lab)] = cnt
            if subset == "LZ's slice":
                chs.sort()
                summary[("chance", lab)] = chs
    w("  LZ's slice, the chance Hyper-K sees e+ pi0 (points with a window and a cap at every M_t):")
    for lab, _ in shifts:
        chs = summary[("chance", lab)]
        w(f"    shift {lab:<34s}: " + (f"{len(chs)} points, {100 * chs[0]:.0f}-{100 * chs[-1]:.0f} %"
                                        f" (median {100 * chs[len(chs) // 2]:.0f} %)" if chs else "no point"))
    return {"inv": inv, "summary": summary, "sm_cap": scans[ci]["sm_cap"]}


# --------------------------------------------------------------------------- the checks on single points
def light_vectors(m, pt, h=1e-2):
    g4, g2l, g2r = m["g"]
    gp2 = 1 / (1 / g2r ** 2 + 2 / (3 * g4 ** 2))
    ev0 = np.sort(np.abs(np.linalg.eigvals(pt.vector(0.0))))
    ev = np.sort(np.abs(np.linalg.eigvals(pt.vector(h))))
    want = sorted([g2l ** 2 * h * h / 4] * 2 + [(g2l ** 2 + gp2) * h * h / 4])
    got = sorted(ev[ev > 1e-12])[:3]
    dev = max(abs(a_ / b_ - 1) for a_, b_ in zip(got, want))
    return dev, int((ev0 < 1e-12).sum()), int((ev0 >= 1e-12).sum())


def valley_zero_modes(pt, h=1e-2):
    es = np.abs(np.linalg.eigvals(pt.scalar(h)))
    return int((es <= 1e-9 * es.max()).sum())


def q(x, p):
    return float(np.quantile(x, p)) if len(x) else math.nan


def main() -> int:
    t_start = time.perf_counter()
    m = setup()
    co = P.load_coefficients()
    with cf.ProcessPoolExecutor(max_workers=3, mp_context=mp.get_context("spawn")) as ex:
        runs = list(ex.map(run_width, [(w_, SEED + i, DRAWS) for i, w_ in enumerate(WIDTHS)]))
    thr = 1 / (16 * math.pi ** 2)
    out = []
    w = out.append
    bar = "=" * 110
    w(bar)
    w("PS+15's one-loop matching at M_I: the threshold Delta in the light Higgs quartic (theory/ps15_mi_matching.py)")
    w(bar)
    g4, g2l, g2r = m["g"]
    w(f"  M_I = {m['M_I']:.3e} GeV = M_WR = mu (units of 1); g_4, g_2L, g_2R = {g4:.4f}, {g2l:.4f}, {g2r:.4f} (PS+15's"
      f" two-loop solution); the neutral vev s0 = {m['s0']:.4f}")
    w("  Delta = lambda_SM(M_I) - (4A - C^2/B), the heavy states' one-loop part; the vacuum needs lambda_SM(M_I) > Delta"
      f" (T15g's band: |Delta| <= 1/(16 pi^2) = {thr:.4f})")
    w("  Kept: B > 0, a local minimum with 13 zero modes, positive on the sample directions; lam_Phi at the edge C^2/B.")
    w("  'scale' = |d Delta / d ln mu| x ln(heaviest / lightest heavy mass): how far Delta moves as mu goes across the")
    w("  heavy spectrum, the logs one-loop matching at a single mu leaves unsummed (the RG check (f) fixes the slope).")
    w("")
    pool_rel = []
    for r_ in runs:
        pts = r_["points"]
        d = np.array([p_["delta"] for p_ in pts])
        w(f"  w = {r_['w']}: {r_['tried']} draws, {r_['kept']} kept ({100 * r_['kept'] / r_['tried']:.1f} %)")
        rows = (("all kept", pts),
                ("bounded and perturbative to M_GUT", [p_ for p_ in pts if p_["to_gut"]]),
                ("|Delta| < C^2/B / 2 (loop below tree)", [p_ for p_ in pts if abs(p_["delta"]) < p_["lam_phi"] / 2]),
                ("scale < 1/(16 pi^2) (logs small)", [p_ for p_ in pts if p_["spread"] < thr]))
        for name, sub in rows:
            ds = np.array([p_["delta"] for p_ in sub])
            if len(ds) == 0:
                w(f"    {name:<40s}    0")
                continue
            w(f"    {name:<40s} {len(ds):4d}: Delta 1/6, 1/2, 5/6 quantiles {q(ds, 1/6):+.2e} {q(ds, .5):+.2e}"
              f" {q(ds, 5/6):+.2e}; > 0 {100 * np.mean(ds > 0):3.0f} %; > 1/(16 pi^2) {100 * np.mean(ds > thr):3.0f} %;"
              f" C^2/B median {q([p_['lam_phi'] for p_ in sub], .5):.2e}")
        sc = np.array([p_["spread"] for p_ in pts])
        w(f"    scale over all kept: quantiles {q(sc, 1/6):.2e} {q(sc, .5):.2e} {q(sc, 5/6):.2e};"
          f" |C/B| median {q(np.abs([p_['c_over_b'] for p_ in pts]), .5):.2f}")
        pool_rel += [p_["delta"] for p_ in pts if p_["spread"] < thr]
        del d
    w("")
    # the gauge-only reference: the first kept point at w = 0.1 with the portal (and so C and lam_Phi) set to zero
    lam0 = np.array(runs[0]["points"][0]["lam"])
    lam0[0] = lam0[1] = 0.0
    p0 = Point(m, lam0)
    d0, _ = threshold(p0)
    w(f"  No portal (C = 0, lam_Phi = 0, the first w = 0.1 point's Delta quartics): Delta = {d0:+.3e}, the heavy vectors'"
      f" and Delta's own part with no h-dependence in s")
    w("")
    # the doublet feed
    d01 = np.array([p_["delta"] for p_ in runs[0]["points"]])
    rel = np.array(pool_rel)
    shifts = [("0 (tree)", 0.0)]
    if len(rel):
        shifts += [("-Delta median, scale < 1/16pi^2", -q(rel, .5)), ("-Delta 5/6, scale < 1/16pi^2", -q(rel, 5 / 6))]
    shifts += [("-Delta 1/6, w = 0.1 all", -q(d01, 1 / 6)), ("-Delta median, w = 0.1 all", -q(d01, .5))]
    w("THE DARK-MATTER DOUBLET'S CAPS WITH THE THRESHOLD")
    w("-" * 110)
    feed = doublet_feed(shifts, w)
    w("  SM alone (no doublet), the cap at the central M_t: " + ", ".join(
        f"{lab} {c_:.2e} GeV" if c_ else f"{lab} none" for lab, c_ in feed["sm_cap"].items()))
    w("")
    # self-checks
    pa = Point(m, np.array(runs[0]["points"][0]["lam"]))
    dev, n0, nh = light_vectors(m, pa)
    firsts = [Point(m, np.array(p_["lam"])) for p_ in runs[0]["points"][:20]]
    zm = [valley_zero_modes(p_) for p_ in firsts]
    toy = toy_check()
    stab = []
    for p_ in firsts:
        a_, _ = threshold(p_)
        stab.append(max(abs(threshold(p_, rr, 2 * N_CAUCHY)[0] - a_) for rr in (RHO / 2, 2 * RHO)) / max(1.0, abs(a_)))
    rg = []
    for p_ in firsts[:6]:
        e_ = 1e-3
        num = (threshold(p_, lnmu2=2 * e_)[0] - threshold(p_, lnmu2=-2 * e_)[0]) / (2 * e_)
        rg.append(abs(num - slope(p_, co)) / max(abs(slope(p_, co)), 1e-6))
    checks = [
        ("(a) the light vectors: M_W, M_Z from g_L, g' (h = 0.01), 12 massless and 9 heavy at h = 0",
         dev < 1e-3 and n0 == N_LIGHT_V and nh == 9, f"max deviation {dev:.1e}; {n0} massless, {nh} heavy"),
        ("(b) 13 zero modes at every kept point; along the valley at the edge (h = 0.01) the Higgs stays massless with"
         " the 12 Goldstones", all(z_ == N_LIGHT_S for z_ in zm), f"{min(zm)}-{max(zm)} over {len(zm)} points"),
        ("(c) the toy: the Cauchy heavy-state coefficient equals the 60-digit brute force",
         abs(toy["cauchy"] / toy["brute"] - 1) < 1e-6, f"{toy['cauchy']:.10e} vs {toy['brute']:.10e}"),
        ("(d) Delta moves by < 1e-6 x max(1, |Delta|) (the band is 6e-3) when the points double and the radius halves"
         " or doubles", max(stab) < 1e-6, f"max change {max(stab):.1e} over {len(stab)} points"),
        ("(e) the portal invariant equals theory/ps_quartics.py's", m["port_dev"] < 1e-10, f"{m['port_dev']:.1e}"),
        ("(f) RG: d Delta / d ln mu (numerical) = (beta_SM - beta_tree)/(16 pi^2) from theory/ps_quartics.py's betas",
         max(rg) < 1e-4, f"max relative deviation {max(rg):.1e} over {len(rg)} points"),
    ]
    w("SELF-CHECKS")
    w("-" * 110)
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
