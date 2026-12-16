"""PS+15's vacuum at one loop across M_I: what lambda_SM(M_I) the full one-loop potential needs (registered before any run).

QUESTION. theory/ps15_mi_matching.py found the one-loop threshold Delta = lambda_SM(M_I) - (4A - C^2/B) positive at every
quartic point, and large (about 0.05) at typical ones, so that T15g's tree-level condition 4A - C^2/B > 0 would read
lambda_SM(M_I) > Delta and close the dark-matter doublet's window at most points. But there the heavy vectors' loops
shift the 126's own quartic B by about as much as B, and the tree-level condition is not a statement about the one-loop
potential. This asks the potential itself: along the light-Higgs direction, with the 126's neutral component free, is
the Pati-Salam vacuum the deepest point, and for which lambda_SM(M_I)?

THE POTENTIAL. theory/ps15_mi_matching.py's fields, quartics and gauge couplings (units M_WR = M_I = mu = 1). The
one-loop effective potential (Landau gauge, MS-bar, mu = M_I) on the plane (h e_H + s e_N):
    V(h, s) = A h^4 + B s^4 + C h^2 s^2 - m_Phi^2 h^2/2 - m_Delta^2 s^2/2
              + [sum_scalars f(m^2, 3/2) + 3 sum_vectors f(M^2, 5/6) - 3 (2 f(M_W^2, 5/6) + f(M_Z^2, 5/6))] / (64 pi^2),
f(x, c) = x^2 (ln|x| - c) (the real part where a mass^2 is negative). The two mass terms in the tree part are retuned at
one loop: dV/ds = 0 at (0, s0), so that M_WR stays M_I, and d^2V/dh^2 = 0 there, so that the light Higgs stays
massless (the hierarchy, tuned at the order computed). Inside the loop the field-dependent masses take the tree-tuned
mass terms: the difference is two-loop order, and with the retuned ones the Goldstones' and the light Higgs's O(loop)
masses make the curvature at the origin IR-sensitive (x^2 ln|x| at small x). Every state is in the loop at every h (at
h ~ s0 light and heavy mix fully, so no split is made); the light SM's W, Z (as g^2 h^2/4) and top are taken off, so
the test is in the MS-bar lambda = 0 reading the repo uses (I7 shows the other readings apart).

THE TEST, FOR EACH QUARTIC POINT. lambda_tree = 4A - C^2/B is scanned (A moves; the other quartics fixed). For each:
    L         = lim 4 [V(h, s_min) - V(0, s_min)] / h^4 at small h (from h and h/2, Richardson in h^2, h = 0.05 or
                a fifth of the lightest heavy mass if smaller): the light theory's
                lambda_SM(M_I), resummed (the s-minimum is the one-loop one, so the heavy field's quartic includes its
                loops); to first order L = lambda_tree + Delta;
    region I  : P(h) = 4 [V(h, s_min(h)) - V(0, s_min(0))] / h^4 > 0 for h from 0.2 to 2 s0 (16 points in ln h, the
                minimum refined by golden section; s minimized on a grid and by golden section; one loop at
                mu = M_I, logs at most about 3.5);
    region II : above 2 s0 M_I, the running quartics (theory/ps15_quartics_theory.py's flow, one loop, the top Yukawa
                constant) keep the large-field quartic on the plane positive: 4A - C^2/B where C < 0, A where C >= 0,
                up to M_GUT, or up to where the flow leaves perturbation theory (|lambda| > 4 pi; counted apart).
The critical lambda_tree is where the test first fails (secant method for region I, bisection for region II); its L is
L_crit, and the vacuum needs lambda_SM(M_I) > L_crit in place of > Delta (tree-level reading: > 0 with lambda_tree >
0). Reported: L_crit against Delta and against L at lambda_tree = 0 (the resummed threshold), which region binds.

THE QUARTICS. theory/ps15_mi_matching.py's sampling (B > 0, a local minimum with 13 zero modes, positive on the sample
directions), w = 0.1, 0.3, 1, fewer draws.

THEN. The dark-matter doublet's caps (theory/ps15_doublet_ceiling.py) with lambda_1 held above L_crit (its quantiles;
max(L_crit, 0), since the SM side already needs lambda_SM > 0 below M_I), beside the tree and the linear Delta.

LEFT OUT, STATED. As in theory/ps15_mi_matching.py: the (15,2,2), nu_R's Majorana coupling, the doublet's heavy
partners; and here: directions off the (h, s) plane, two loops (the retuned light-scalar masses enter the loop at that
order), gauge dependence of comparing V at different h, the mass terms' running in region II.

SELF-CHECKS. (a) Tree limit: with the loops off, the critical lambda_tree is 0 and L = lambda_tree (at every tested
point); (b) the retuning converges: dV/ds and d^2V/dh^2 at (0, s0) vanish, and s_min(0) = s0; (c) the linear limit: with
the whole loop term scaled by k (k -> 0 from k = 1e-3 and 2e-3), L(lambda_tree = 0)/k equals, to 1 %, theory/ps15_mi_matching.py's Cauchy Delta (the
retuning, the s-minimum and the light subtraction against an independent calculation; at k = 1 no sampled point is
linear: the gauge loops, g^4/(16 pi^2), and at w = 1 the scalar loops are comparable to B);
(d) L_crit is stable when the h grid and the s grid are doubled and the small-h point halved; (e) region II's flow is
converged: its minimum quartic moves < 1e-5 when the step count doubles.

    python theory/ps15_vacuum_potential.py        (about fifty-five minutes on four cores; VP_DRAWS sets the draws per width)
"""
import concurrent.futures as cf
import math
import multiprocessing as mp
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")                         # small matrices, one process per width: no BLAS threads
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, HERE)
import ps15_mi_matching as MM  # noqa: E402
import so10_flavour as S  # noqa: E402
import ps_quartics as P  # noqa: E402

WIDTHS = (0.1, 0.3, 1.0)
DRAWS = int(os.environ.get("VP_DRAWS", 30000))         # per width
SEED = 20261216
H_SMALL = 0.05
N_H, N_S, N_GOLD, N_GOLD_H = 16, 41, 40, 14
N_FLOW = 200
THR = 1 / (16 * math.pi ** 2)


# --------------------------------------------------------------------------- the potential
class Model:
    def __init__(self):
        self.m = MM.setup()
        mh = S._comparison("m_h")[0]
        big_mt, _, full = S.anchored_state(None, mh, None)
        self.yt = S.run_sm(full, big_mt, self.m["M_I"], 3, int(S.num("crit_steps_per_efold")))[3]
        g4, g2l, g2r = self.m["g"]
        self.g2l, self.gp2 = g2l, 1 / (1 / g2r ** 2 + 2 / (3 * g4 ** 2))
        self.k = 1.0                                       # the loop factor (check (c) takes it small)


def fr(x, c):
    x = np.real(np.asarray(x, float))
    a = np.abs(x)
    return np.where(a > 0, x * x * (np.log(np.where(a > 0, a, 1.0)) - c), 0.0)


def veff(md, pt, h, s, loops=True):
    """The potential on the plane: the tree part with the retuned mass terms, the loop part over every state with the
    field-dependent masses from the tree-tuned ones (the difference is two-loop order), less the light SM's W, Z, top."""
    v = pt.A * h ** 4 + pt.B * s ** 4 + pt.C * h * h * s * s - pt.mphi2 * h * h / 2 - pt.mdel2 * s * s / 2
    if not loops:
        return float(v)
    ms = np.linalg.eigvalsh(h * h * pt.Hhh + h * s * pt.Hhs + s * s * pt.Hss + pt.mass_tree)
    vv = h * md.m["a"] + s * md.m["b"]
    mv = np.linalg.eigvalsh(vv @ vv.T)
    w2, z2 = md.g2l ** 2 * h * h / 4, (md.g2l ** 2 + md.gp2) * h * h / 4
    light = 3 * (2 * fr(w2, 5 / 6) + fr(z2, 5 / 6))
    return float(v + md.k * (np.sum(fr(ms, 1.5)) + 3 * np.sum(fr(mv, 5 / 6)) - light) / MM.K64)


def retune(md, pt, loops=True, n=40):
    e = 1e-2                                               # with Richardson: truncation ~e^4, round-off ~1e-15/e^2
    g1 = g2 = 0.0
    for _ in range(n):
        d1 = lambda k: (veff(md, pt, 0, pt.s0 + k, loops) - veff(md, pt, 0, pt.s0 - k, loops)) / (2 * k)
        d2 = lambda k: (veff(md, pt, k, pt.s0, loops) - 2 * veff(md, pt, 0, pt.s0, loops) + veff(md, pt, -k, pt.s0, loops)) / k ** 2
        g1 = (4 * d1(e) - d1(2 * e)) / 3                      # Richardson: the step's e^2 error removed
        g2 = (4 * d2(e) - d2(2 * e)) / 3
        pt.mdel2 += g1 / pt.s0
        pt.mphi2 += g2
        pt.mass = np.diag([-pt.mphi2] * 4 + [-pt.mdel2] * 60)
        if abs(g1) < 1e-14 and abs(g2) < 1e-12:
            break
    return g1, g2


def smin(md, pt, h, loops=True, ns=N_S):
    ss = np.linspace(0, 2.5 * pt.s0 + h, ns)
    vs = [veff(md, pt, h, s, loops) for s in ss]
    i = int(np.argmin(vs))
    a, b = ss[max(i - 1, 0)], ss[min(i + 1, ns - 1)]
    for _ in range(N_GOLD):
        c1, c2 = a + (b - a) * 0.381966, a + (b - a) * 0.618034
        if veff(md, pt, h, c1, loops) < veff(md, pt, h, c2, loops):
            b = c2
        else:
            a = c1
    s = (a + b) / 2
    return veff(md, pt, h, s, loops), s


def point_at(md, lam, lt, loops=True):
    """The quartic point with A set so that 4A - C^2/B = lt, mass terms retuned (at one loop when loops)."""
    l = np.array(lam, float)
    l[0] = 0.0
    _, b_, c_ = MM.abc(md.m, l)
    l[0] = (lt + c_ * c_ / b_) / (4 * md.m["i_h"][0])
    pt = MM.Point(md.m, l)
    pt.mass_tree = pt.mass.copy()
    res = retune(md, pt, loops)
    return pt, res


def profile(md, pt, loops=True, n_h=N_H, ns=N_S, h_small=H_SMALL):
    """L (the small-h coefficient) and min over region I of P(h)."""
    v0, s00 = smin(md, pt, 0.0, loops, ns)
    es = np.sort(np.abs(np.linalg.eigvalsh(pt.s0 ** 2 * pt.Hss + pt.mass_tree)))
    hsm = min(h_small, 0.2 * math.sqrt(es[MM.N_LIGHT_S]))                       # below the lightest heavy mass
    p_s = [4 * (smin(md, pt, x, loops, ns)[0] - v0) / x ** 4 for x in (hsm, hsm / 2)]
    big_l = (4 * p_s[1] - p_s[0]) / 3                                           # Richardson in h^2
    hs = np.geomspace(0.2, 2 * pt.s0, n_h)
    pf = lambda h: 4 * (smin(md, pt, h, loops, ns)[0] - v0) / h ** 4
    prof = [pf(h) for h in hs]
    j = int(np.argmin(prof))
    a, b = math.log(hs[max(j - 1, 0)]), math.log(hs[min(j + 1, n_h - 1)])      # refine the minimum in ln h
    for _ in range(N_GOLD_H):
        c1, c2 = a + (b - a) * 0.381966, a + (b - a) * 0.618034
        if pf(math.exp(c1)) < pf(math.exp(c2)):
            b = c2
        else:
            a = c1
    hm = math.exp((a + b) / 2)
    pm = pf(hm)
    if pm > prof[j]:
        pm, hm = prof[j], float(hs[j])
    return big_l, pm, hm, s00


# --------------------------------------------------------------------------- region II
class Region2:
    def __init__(self, md):
        import ps15_quartics_theory as QT
        co = P.load_coefficients()
        m_i, m_g, inv_a = QT.unified_scales()
        self.fl = QT.Flow(co, m_i, m_g, inv_a, [float(x) for x in S.so10_chains()["PS+15"]["b1"]], md.yt)
        self.t0, self.t1 = math.log(m_i), math.log(m_g)
        self.md = md

    def quartic(self, lam):
        a_, b_, c_ = MM.abc(self.md.m, lam)
        if b_ <= 0:
            return -math.inf
        return 4 * a_ - c_ * c_ / b_ if c_ < 0 else 4 * a_

    def min_quartic(self, lam, s0, n=N_FLOW):
        """The smallest large-field quartic for mu from 2 s0 M_I to M_GUT (RK4 in ln mu), and the scale where the flow
        leaves perturbation theory (|lambda| > 4 pi) if it does: the test stops there (that is not an instability)."""
        t_start = self.t0 + math.log(2 * s0)
        n_a = max(4, math.ceil(n * (t_start - self.t0) / (self.t1 - self.t0)))
        t, l = self.t0, np.array(lam, float)
        worst = math.inf
        for seg, (ta, tb, ns) in enumerate(((self.t0, t_start, n_a), (t_start, self.t1, n))):
            h = (tb - ta) / ns
            t = ta
            if seg == 1:
                worst = self.quartic(l)
            for _ in range(ns):
                k1 = self.fl.rhs(t, l)
                k2 = self.fl.rhs(t + h / 2, l + h / 2 * k1)
                k3 = self.fl.rhs(t + h / 2, l + h / 2 * k2)
                k4 = self.fl.rhs(t + h, l + h * k3)
                l = l + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
                t += h
                if not np.all(np.isfinite(l)) or np.abs(l).max() > 4 * math.pi:
                    return worst, t
                if seg == 1:
                    worst = min(worst, self.quartic(l))
        return worst, None


# --------------------------------------------------------------------------- the critical lambda_SM(M_I)
def critical(md, r2, lam, loops=True, n_h=N_H, ns=N_S, h_small=H_SMALL):
    """Region I: secant on lambda_tree for min P = 0; region II: bisection for the flow's minimum quartic = 0.
    Returns the binding critical lambda_tree, its L, which region binds, and L at lambda_tree = 0."""
    def f1(lt):
        pt, _ = point_at(md, lam, lt, loops)
        big_l, pmin, hmin, _ = profile(md, pt, loops, n_h, ns, h_small)
        return pmin, big_l, hmin
    x0, x1 = 0.0, -0.05
    y0, l0, _ = f1(x0)
    y1, _, _ = f1(x1)
    for _ in range(12):
        if y1 == y0:
            break
        x2 = x1 - y1 * (x1 - x0) / (y1 - y0)
        x0, y0 = x1, y1
        x1 = x2
        y1, _, _ = f1(x1)
        if abs(y1) < 1e-7:
            break
    lt1 = x1
    # region II: the flow's minimum quartic rises with lambda_tree
    def f2(lt):
        pt, _ = point_at(md, lam, lt, False)
        return r2.min_quartic(pt.lam, pt.s0)[0]
    lo, hi = -1.0, 0.5
    if f2(hi) < 0:
        lt2 = math.inf
    elif f2(lo) >= 0:
        lt2 = -math.inf
    else:
        for _ in range(30):
            mid = (lo + hi) / 2
            if f2(mid) < 0:
                lo = mid
            else:
                hi = mid
        lt2 = hi
    lt_c = max(lt1, lt2)
    region = "I" if lt1 >= lt2 else "II"
    if not math.isfinite(lt_c):
        return {"lt_c": lt_c, "L_crit": math.inf, "region": region, "L0": l0, "lt1": lt1, "lt2": lt2}
    pt, _ = point_at(md, lam, lt_c, loops)
    big_l, pmin, hmin, _ = profile(md, pt, loops, n_h, ns, h_small)
    return {"lt_c": lt_c, "L_crit": big_l, "region": region, "L0": l0, "lt1": lt1, "lt2": lt2, "pmin": pmin,
            "hmin": hmin}


def run_width(args):
    w, seed, draws = args
    import ps15_quartics_theory as QT
    md = Model()
    r2 = Region2(md)
    cols = QT.sample_columns(md.m["inv"])
    rng = np.random.default_rng(seed)
    out, kept = [], 0
    for _ in range(draws):
        pt = MM.keep_point(md.m, rng.uniform(-w, w, 7), cols)
        if pt is None:
            continue
        kept += 1
        d_, _ = MM.threshold(pt)
        c_ = critical(md, r2, pt.lam)
        c_.update({"lam": pt.lam.tolist(), "delta": d_, "c_over_b": pt.C / pt.B, "lam_phi": pt.C ** 2 / pt.B})
        out.append(c_)
    return {"w": w, "draws": draws, "kept": kept, "points": out}


def q(x, p):
    return float(np.quantile(x, p)) if len(x) else math.nan


def main() -> int:
    t_start = time.perf_counter()
    with cf.ProcessPoolExecutor(max_workers=3, mp_context=mp.get_context("spawn")) as ex:
        runs = list(ex.map(run_width, [(w_, SEED + i, DRAWS) for i, w_ in enumerate(WIDTHS)]))
    md = Model()
    r2 = Region2(md)
    out = []
    w = out.append
    bar = "=" * 110
    w(bar)
    w("PS+15's vacuum at one loop across M_I: the lambda_SM(M_I) the full potential needs (theory/ps15_vacuum_potential.py)")
    w(bar)
    w(f"  M_I = M_WR = mu = 1; region I: h = 0.2 to 2 s0 = {2 * md.m['s0']:.2f} at one loop (heavy states' loops; the light"
      f" SM's are lambda_SM's); region II: the flow's large-field quartic from 2 s0 M_I to M_GUT (y_t = {md.yt:.4f}).")
    w("  Per point: Delta (linear, theory/ps15_mi_matching.py); L0 = L at lambda_tree = 0 (the resummed threshold);")
    w("  L_crit = the lambda_SM(M_I) below which the Pati-Salam vacuum is no longer the deepest point (the vacuum needs")
    w(f"  lambda_SM(M_I) > L_crit; T15g's band is +/- 1/(16 pi^2) = {THR:.4f}).")
    w("")
    allc = []
    for r_ in runs:
        pts = [p_ for p_ in r_["points"] if math.isfinite(p_["L_crit"])]
        w(f"  w = {r_['w']}: {r_['draws']} draws, {r_['kept']} kept; {len(pts)} with a finite L_crit"
          f" ({r_['kept'] - len(pts)} where region II fails for every lambda_tree <= 0.5)")
        if not pts:
            continue
        for name, key in (("Delta (linear)", "delta"), ("L0 (resummed threshold)", "L0"), ("L_crit", "L_crit")):
            x = np.array([p_[key] for p_ in pts])
            w(f"    {name:<26s} 1/6, 1/2, 5/6 quantiles {q(x, 1/6):+.2e} {q(x, .5):+.2e} {q(x, 5/6):+.2e};"
              f" |.| < 1/(16 pi^2) {100 * np.mean(np.abs(x) < THR):3.0f} %; > 0 {100 * np.mean(x > 0):3.0f} %")
        reg = [p_["region"] for p_ in pts]
        w(f"    binding: region I {reg.count('I')}, region II {reg.count('II')};"
          f" L0/Delta median {q([p_['L0'] / p_['delta'] for p_ in pts if p_['delta'] > 0], .5):.2f};"
          f" L0 < C^2/B at {100 * np.mean([p_['L0'] < p_['lam_phi'] for p_ in pts]):.0f} %")
        allc += [p_["L_crit"] for p_ in pts]
    w("")
    # the doublet feed
    allc = np.array(allc)
    d01 = np.array([p_["delta"] for p_ in runs[0]["points"]])
    shifts = [("0 (tree)", 0.0), ("-Delta median, w = 0.1 (linear)", -q(d01, .5))]
    for lab, p_ in (("1/6", 1 / 6), ("median", .5), ("5/6", 5 / 6)):
        shifts.append((f"-max(L_crit, 0) {lab}, all", -max(q(allc, p_), 0.0)))
    w("THE DARK-MATTER DOUBLET'S CAPS WITH L_crit")
    w("-" * 110)
    feed = MM.doublet_feed(shifts, w)
    w("  SM alone (no doublet), the cap at the central M_t: " + ", ".join(
        f"{lab} {c_:.2e} GeV" if c_ else f"{lab} none" for lab, c_ in feed["sm_cap"].items()))
    w("")
    # self-checks on the first points of w = 0.1
    firsts = runs[0]["points"][:6]
    tree = [critical(md, r2, p_["lam"], loops=False) for p_ in firsts[:3]]
    tree_ok = all(abs(t_["lt1"]) < 1e-6 and abs(t_["L0"]) < 1e-6 for t_ in tree)
    rt = []
    for p_ in firsts:
        pt, (g1, g2) = point_at(md, p_["lam"], 0.0)
        rt.append(max(abs(g1), abs(g2) * 1e-2, abs(smin(md, pt, 0.0)[1] - pt.s0)))
    lin = []
    for p_ in firsts[:4]:
        r_ = []
        for kk in (1e-3, 2e-3):
            md.k = kk
            pt, _ = point_at(md, p_["lam"], 0.0)
            r_.append(profile(md, pt)[0] / kk)
        lin.append(abs(2 * r_[0] - r_[1] - p_["delta"]) / max(abs(p_["delta"]), 1e-4))   # k -> 0 (Richardson)
    md.k = 1.0
    conv = []
    for p_ in firsts[:3]:
        a_ = critical(md, r2, p_["lam"])
        b_ = critical(md, r2, p_["lam"], n_h=2 * N_H, ns=2 * N_S - 1, h_small=H_SMALL / 2)
        if math.isfinite(a_["L_crit"]):
            conv.append(abs(a_["L_crit"] - b_["L_crit"]))
    fl = []
    for p_ in firsts[:3]:
        pt, _ = point_at(md, p_["lam"], 0.0, False)
        a_, b_ = r2.min_quartic(pt.lam, pt.s0)[0], r2.min_quartic(pt.lam, pt.s0, 2 * N_FLOW)[0]
        if math.isfinite(a_):
            fl.append(abs(a_ - b_))
    checks = [
        ("(a) tree limit: with the loops off the critical lambda_tree is 0 and L = lambda_tree",
         tree_ok, f"max |lt_c|, |L0| {max(max(abs(t_['lt1']), abs(t_['L0'])) for t_ in tree):.1e} over {len(tree)} points"),
        ("(b) the one-loop retuning: dV/ds, d^2V/dh^2 at (0, s0) vanish and s_min(0) = s0", max(rt) < 1e-6,
         f"max {max(rt):.1e} over {len(rt)} points"),
        ("(c) linear limit: L0/k with the loops scaled by k, taken to k -> 0 from k = 1e-3 and 2e-3, equals"
         " theory/ps15_mi_matching.py's Cauchy Delta to 1 %", max(lin) < 0.01, f"max relative difference {max(lin):.1e} over {len(lin)} points"),
        ("(d) L_crit moves < 1e-3 with the grids doubled and the small h halved", bool(conv) and max(conv) < 1e-3,
         f"max {max(conv):.1e} over {len(conv)} points" if conv else "no finite point"),
        ("(e) region II's flow converged (steps doubled)", bool(fl) and max(fl) < 1e-5,
         f"max {max(fl):.1e}" if fl else "none"),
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
