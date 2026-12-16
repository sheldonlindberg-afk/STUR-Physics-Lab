"""PS+15 with the right-handed neutrinos' Majorana coupling f: its running above M_I, and the vacuum with it
(registered before any run).

QUESTION. Every calculation of the M_I vacuum so far (theory/ps15_mi_matching.py, theory/ps15_vacuum_potential.py) set
f = 0, where -L = f_ij psi^c_i Delta psi^c_j (psi^c = (4bar,1,2), Delta = (10bar,1,3)) gives M_N = 2 f v_R. The neutrino
fits of T15 (types I + II, results/unified/so10_ps15.txt) need M_R,3 = 12 to 72 M_I, so f_3(M_I) = M_R,3 g_R / (2 M_I),
about 3; the repo asked only that Y126,3 = 2 f_3 be perturbative at M_I (v_R >= 0.79 times the chain's). Above M_I f runs
in Pati-Salam, where colour joins the leptons in psi^c. Two questions:
  A. how large may f_3(M_I) be and stay perturbative (f <= sqrt(4 pi), Part Y4's bound) up to M_GUT, and is that
     enough for the fits' M_R,3?
  B. with f_3 at or below that ceiling, does the vacuum condition of theory/ps15_vacuum_potential.py (lambda_SM(M_I) >
     L_crit) move: N_3's loop at M_I (its mass sqrt2 f s depends on the 126's neutral field) and f in the running
     quartics above (Delta's wave function and the box -Tr[(M_F^dag M_F)^2], which lowers Delta's quartics)?

A. f's one-loop beta is derived, not assumed: the Weyl mass matrix of one generation's psi^c (8 components) is
M_F = 2 f T*(Delta) (T the canonically normalised tensor of theory/ps_fields.py), Y^a = dM_F/dphi_a over Delta's 60 real
fields, and the general formula (the conventions of theory/quartic_engine.py, which give the top's 6 y_t^4 and 3 y_t^2)
    16 pi^2 beta(Y^a) = (1/2)[Y2(F)^T Y^a + Y^a Y2(F)] + 2 Y^b Y^a* Y^b + Tr(Y^a* Y^b) Y^b - 3 g^2 {C2(F), Y^a}
restricted to the lepton components must give the repo's left-right RGE (16 pi^2 df/dt = 6 f f^dag f + 2 Tr(f f^dag) f,
8 f^3 for one generation; sims/so10_flavour.py, 5c); over all of psi^c it gives Pati-Salam's. Only f_3 is kept (the
fits' f_1, f_2 are small), and no other Yukawa: the Dirac couplings and the (15,2,2)'s Y126 only add to psi^c's wave
function, so leaving them out makes f's ceiling an upper bound. Gauge couplings: the PS+15 chain's (one loop from the
unified point, as theory/ps15_quartics_theory.py's flow; variant: the two-loop chain's values at M_I, run up at one
loop). Reported: f_3,max(M_I) (bisection; variant: the bound 4 pi), the largest M_R,3 = 2 f_3,max v_R it allows against
the fits' smallest M_R,3, and where f leaves perturbation theory for the fits' f_3.

B. theory/ps15_vacuum_potential.py's test, unchanged but for f_3 = 0, f_max/2, f_max (f_max from A):
    V gains -2 f(M_N^2, 3/2)/(64 pi^2), M_N^2 = 2 f^2 s^2 (one Weyl fermion; h-independent, so it moves the 126's
    radial potential, retuned to keep M_WR = M_I);
    region II's flow gains, from M_I, 16 pi^2 dlambda_i/dt += y2_Delta d_i lambda_i + f^4 a_i (d_i Delta's degree in
    I_i, y2_Delta = Tr(Y^a* Y^a) per real component, a_i the box projected on the five Delta quartics), with f running.
For each quartic point (theory/ps15_mi_matching.py's sampling, w = 0.1, 0.3, 1): L_crit at each f, the shift from
f = 0, which region binds, and the points where region II fails for every lambda_tree (the 126's own quartic turned
negative by the box); then the doublet's counts with lambda_1 above max(L_crit(f_max), 0).

LEFT OUT, STATED. The (15,2,2) (next), f_1, f_2 and the Dirac and Y126 bidoublet Yukawas (they would lower f's ceiling
further), two loops; and B's own omissions (theory/ps15_vacuum_potential.py). f at the fits' values is not
perturbative and B is not computed there.

SELF-CHECKS. (a) The general formula over the lepton components gives 8 f^3 (the repo's 6 + 2), over all of psi^c
beta(Y^a) = c Y^a for every a with one c; (b) the Casimirs from the generators: C2(4) = 15/8, C2(2) = 3/4; (c) the f
terms of the quartic beta, from theory/quartic_engine.py's make_beta with Y2 and the box over the 64 fields, fitted on
the seven invariants (residual < 1e-10), equal the analytic d_i y2_Delta lambda_i + f^4 a_i; (d) f_3,max is converged
(RK4 steps doubled: < 1e-6); (e) with f = 0 the region-II flow and the potential are theory/ps15_vacuum_potential.py's
exactly; (f) region II's f at M_GUT equals A's integration from the same f(M_I).

    python theory/ps15_majorana.py        (about an hour on four cores; MJ_DRAWS sets the draws per width)
"""
import concurrent.futures as cf
import math
import multiprocessing as mp
import os
import re
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, HERE)
import ps15_mi_matching as MM  # noqa: E402
import ps15_vacuum_potential as VP  # noqa: E402
import ps_fields as F  # noqa: E402
import ps_quartics as P  # noqa: E402
import so10_flavour as S  # noqa: E402

WIDTHS = VP.WIDTHS
DRAWS = int(os.environ.get("MJ_DRAWS", 12000))         # per width, in CHUNKS pieces
CHUNKS = 4
SEED = 20261217
K16 = 16 * math.pi ** 2
F_CAP = math.sqrt(4 * math.pi)
N_RUN = 4000
UNIFIED = os.path.join(ROOT, "results", "unified", "so10_ps15.txt")


# --------------------------------------------------------------------------- A: f's beta from the general formula
def yukawas(leptons_only=False):
    """Y^a (60, n, n) for f = 1: M_F = 2 T*(Delta) on psi^c_{a alpha} (a = 0..3, 3 the lepton; alpha = 0, 1)."""
    idx = [(a, al) for a in range(4) for al in range(2)]
    ys = []
    for n in range(60):
        x = np.zeros(60)
        x[n] = 1.0
        T = np.asarray(F.tensor_from_z((x[:30] + 1j * x[30:]) / math.sqrt(2)))
        ys.append(np.array([[2 * np.conj(T[a, b, al, be]) for (b, be) in idx] for (a, al) in idx]))
    ys = np.array(ys)
    if leptons_only:
        keep = [i for i, (a, _) in enumerate(idx) if a == 3]
        ys = ys[:, keep][:, :, keep]
    return ys


def yukawa_beta(ys):
    """The Yukawa part of the general one-loop formula (theory/quartic_engine.py's conventions), for every a."""
    y2f = np.einsum("bji,bjk->ik", ys.conj(), ys)
    y2s = np.einsum("aji,bji->ab", ys.conj(), ys).real                      # Tr(Y^a* Y^b), real fields
    return (0.5 * (np.einsum("ji,ajk->aik", y2f, ys) + np.einsum("aij,jk->aik", ys, y2f))
            + 2 * np.einsum("bij,ajk,bkl->ail", ys, ys.conj(), ys) + 0.5 * np.einsum("ab,bij->aij", y2s + y2s.T, ys)), y2s


def beta_ratio(ys):
    """c with beta(Y^a) = c Y^a for every a, and the largest deviation from that form."""
    b, _ = yukawa_beta(ys)
    c = np.vdot(ys.ravel(), b.ravel()).real / np.vdot(ys.ravel(), ys.ravel()).real
    return c, float(np.abs(b - c * ys).max())


def casimirs():
    c4 = sum(t @ t for t in F.su4_generators())
    c2 = sum((s / 2) @ (s / 2) for s in F.SIG)
    return float(c4[0, 0].real), float(np.abs(c4 - c4[0, 0] * np.eye(4)).max()), float(c2[0, 0].real)


class FRun:
    """16 pi^2 df/dt = k_f f^3 - (6 C2(4) g4^2 + 6 C2(2) g_R^2) f, from M_I to M_GUT."""

    def __init__(self, k_f, c4, c2, gfun, t0, t1):
        self.k, self.c4, self.c2, self.g, self.t0, self.t1 = k_f, 6 * c4, 6 * c2, gfun, t0, t1

    def rhs(self, t, f):
        g4, _, gr = self.g(t)
        return f * (self.k * f * f - self.c4 * g4 * g4 - self.c2 * gr * gr) / K16

    def run(self, f0, cap=F_CAP, n=N_RUN):
        """f at M_GUT, or None and the scale (in M_I) where f passes the cap."""
        h = (self.t1 - self.t0) / n
        t, f = self.t0, f0
        for _ in range(n):
            k1 = self.rhs(t, f)
            k2 = self.rhs(t + h / 2, f + h / 2 * k1)
            k3 = self.rhs(t + h / 2, f + h / 2 * k2)
            k4 = self.rhs(t + h, f + h * k3)
            f += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            t += h
            if not math.isfinite(f) or f > cap:
                return None, math.exp(t - self.t0)
        return f, None

    def f_max(self, cap=F_CAP, n=N_RUN):
        lo, hi = 0.0, cap
        for _ in range(50):
            mid = (lo + hi) / 2
            if self.run(mid, cap, n)[0] is None:
                hi = mid
            else:
                lo = mid
        return lo


def two_loop_gfun(m, t0, b):
    """The two-loop chain's couplings at M_I, run up at one loop with the PS+15 b's."""
    inv0 = [4 * math.pi / g ** 2 for g in m["g"]]
    return lambda t: np.array([math.sqrt(4 * math.pi / (a - bb / (2 * math.pi) * (t - t0))) for a, bb in zip(inv0, b)])


def fits_from_results(path=UNIFIED):
    """The PS+15 type I + II fits' M_R,3/M_I range and the chain's v_R, as results/unified/so10_ps15.txt prints them."""
    txt = open(path, encoding="utf-8").read()
    m = re.search(r"types I \+ II .*?fits within 3 sigma: (\d+); M_R,3/M_I ([\d.]+)-([\d.]+)", txt)
    v = re.search(r"the chain's own v_R = M_I/g_R = ([\d.e+]+) GeV", txt)
    return {"n": int(m.group(1)), "lo": float(m.group(2)), "hi": float(m.group(3)), "v_R": float(v.group(1))}


# --------------------------------------------------------------------------- B: f in the quartic beta and the potential
def quartic_f_terms(m=None, seed=3):
    """y2_Delta (per real component, f = 1), the Delta-degree d_i of each invariant, the box -Tr[(M_F^dag M_F)^2] (f = 1)
    projected on the seven invariants (a_i), the fit's residual; and check (c) against theory/quartic_engine.py."""
    import jax
    import jax.numpy as jnp
    import quartic_engine as Q
    ys = yukawas()
    _, y2s = yukawa_beta(ys)
    y2d = float(y2s[0, 0])
    inv = P.invariants()
    ysj = jnp.asarray(ys)

    def box(phi):
        mf = jnp.einsum("a,aij->ij", phi[4:], ysj)
        mm = mf.conj().T @ mf
        return -jnp.real(jnp.trace(mm @ mm))
    a_box, res_box = Q.fit(jax.jit(box), inv, 120, 64, seed)
    d = np.array([0, 2, 4, 4, 4, 4, 4], float)
    # (c): the engine's beta with only Y2 on Delta and the box (gauge off, zero quartic part removed), at a random lam
    lam = np.random.default_rng(seed).normal(size=7) * 0.1
    V = lambda p: sum(l * I(p) for l, I in zip(lam, inv))
    y2v = np.concatenate([np.zeros(4), np.full(60, y2d)])
    full = Q.make_beta(V, np.zeros((1, 64, 64)), y2v, box)
    bare = Q.make_beta(V, np.zeros((1, 64, 64)), np.zeros(64))
    c_full, r1 = Q.fit(lambda p: full(p) - bare(p), inv, 120, 64, seed + 1)
    dev = float(np.abs(c_full - (d * y2d * lam + a_box)).max())
    return {"y2d": y2d, "d": d, "a": np.asarray(a_box), "res_box": float(res_box), "res_c": float(r1), "dev_c": dev}


class Region2F(VP.Region2):
    """theory/ps15_vacuum_potential.py's region II with f: the quartics' beta gains y2 d_i lambda_i f^2 + a_i f^4, f runs."""

    def __init__(self, md, qf, frun, f0):
        super().__init__(md)
        self.qf, self.frun, self.f0 = qf, frun, f0

    def rhs_lf(self, t, l, f):
        extra = (self.qf["y2d"] * f * f * self.qf["d"] * l + self.qf["a"] * f ** 4) / K16
        return self.fl.rhs(t, l) + extra, self.frun.rhs(t, f)

    def min_quartic(self, lam, s0, n=VP.N_FLOW, f_end=False):
        if self.f0 == 0 and not f_end:
            return super().min_quartic(lam, s0, n)
        t_start = self.t0 + math.log(2 * s0)
        n_a = max(4, math.ceil(n * (t_start - self.t0) / (self.t1 - self.t0)))
        l, f = np.array(lam, float), self.f0
        worst = math.inf
        for seg, (ta, tb, ns) in enumerate(((self.t0, t_start, n_a), (t_start, self.t1, n))):
            h = (tb - ta) / ns
            t = ta
            if seg == 1:
                worst = self.quartic(l)
            for _ in range(ns):
                k1 = self.rhs_lf(t, l, f)
                k2 = self.rhs_lf(t + h / 2, l + h / 2 * k1[0], f + h / 2 * k1[1])
                k3 = self.rhs_lf(t + h / 2, l + h / 2 * k2[0], f + h / 2 * k2[1])
                k4 = self.rhs_lf(t + h, l + h * k3[0], f + h * k3[1])
                l = l + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
                f = f + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
                t += h
                if not np.all(np.isfinite(l)) or np.abs(l).max() > 4 * math.pi or not math.isfinite(f) or f > F_CAP:
                    return (worst, t, f) if f_end else (worst, t)
                if seg == 1:
                    worst = min(worst, self.quartic(l))
        return (worst, None, f) if f_end else (worst, None)


_VEFF0 = VP.veff


def veff_f(md, pt, h, s, loops=True):
    """theory/ps15_vacuum_potential.py's potential plus N_3's loop (one Weyl fermion, M_N^2 = 2 f^2 s^2)."""
    v = _VEFF0(md, pt, h, s, loops)
    fN = getattr(md, "f", 0.0)
    if loops and fN:
        v += md.k * (-2 * float(VP.fr(2 * fN * fN * s * s, 1.5))) / MM.K64
    return v


VP.veff = veff_f                                           # every caller in VP looks it up at call time


def setup_a():
    import ps15_quartics_theory as QT
    co = P.load_coefficients()
    m_i, m_g, inv_a = QT.unified_scales()
    b1 = [float(x) for x in S.so10_chains()["PS+15"]["b1"]]
    fl = QT.Flow(co, m_i, m_g, inv_a, b1, 0.0)
    c4, _, c2 = casimirs()
    k_ps, _ = beta_ratio(yukawas())
    t0, t1 = math.log(m_i), math.log(m_g)
    return {"fr": FRun(k_ps, c4, c2, fl.g, t0, t1), "fl": fl, "b1": b1, "t0": t0, "t1": t1, "m_i": m_i, "m_g": m_g,
            "k": k_ps, "c4": c4, "c2": c2}


def run_chunk(args):
    w, seed, draws, fs = args
    import ps15_quartics_theory as QT
    md = VP.Model()
    a = setup_a()
    qf = quartic_f_terms()
    r2s = {f: Region2F(md, qf, a["fr"], f) for f in fs}
    cols = QT.sample_columns(md.m["inv"])
    rng = np.random.default_rng(seed)
    out, kept = [], 0
    for _ in range(draws):
        pt = MM.keep_point(md.m, rng.uniform(-w, w, 7), cols)
        if pt is None:
            continue
        kept += 1
        rec = {"lam": pt.lam.tolist(), "c_over_b": pt.C / pt.B, "B": pt.B, "per_f": {}}
        for f in fs:
            md.f = f
            c_ = VP.critical(md, r2s[f], pt.lam)
            rec["per_f"][f] = {k: c_[k] for k in ("L_crit", "region", "lt1", "lt2", "L0")}
        md.f = 0.0
        out.append(rec)
    return {"w": w, "draws": draws, "kept": kept, "points": out}


def q(x, p):
    return float(np.quantile(x, p)) if len(x) else math.nan


def main() -> int:
    t_start = time.perf_counter()
    md = VP.Model()
    a = setup_a()
    fr = a["fr"]
    out = []
    w = out.append
    bar = "=" * 110
    w(bar)
    w("PS+15 with the Majorana coupling f: its running above M_I and the vacuum with it (theory/ps15_majorana.py)")
    w(bar)
    # ---------------- A
    k_lr, dev_lr = beta_ratio(yukawas(True))
    k_ps, dev_ps = beta_ratio(yukawas())
    c4, c4dev, c2 = casimirs()
    gI = a["fl"].g(a["t0"])
    f_max = fr.f_max()
    f_max_2n = fr.f_max(n=2 * N_RUN)
    f_max_4pi = fr.f_max(cap=4 * math.pi)
    fr2 = FRun(k_ps, c4, c2, two_loop_gfun(md.m, a["t0"], a["b1"]), a["t0"], a["t1"])
    f_max_tl = fr2.f_max()
    fits = fits_from_results()
    g_r = md.m["g"][2]
    mr_max = 2 * f_max / g_r                                   # M_R,3,max / M_I, v_R = M_I / g_R
    f_fit = fits["lo"] * g_r / 2
    w("A. f'S RUNNING ABOVE M_I")
    w("-" * 110)
    w(f"  The general formula: 16 pi^2 df/dt = {k_lr:.4f} f^3 over the lepton components (the repo's left-right 6 + 2),"
      f" {k_ps:.4f} f^3 over all of psi^c = (4bar,1,2)")
    w(f"  (Pati-Salam: 15 f f^dag f + 2 Tr(f f^dag) f; colour adds the leptoquark and diquark components of Delta to"
      f" psi^c's wave function); gauge: -(6 C2(4) g4^2 + 6 C2(2) g_R^2) f = -({6 * c4:.3f} g4^2 + {6 * c2:.3f} g_R^2) f.")
    w(f"  Couplings at M_I = {a['m_i']:.3e} GeV (one loop from the unified point): g4, g2L, g2R = "
      + ", ".join(f"{x:.4f}" for x in gI) + f"; two-loop chain's: " + ", ".join(f"{x:.4f}" for x in md.m["g"]) + ".")
    w(f"  f_3,max(M_I), f <= sqrt(4 pi) up to M_GUT = {a['m_g']:.2e} GeV: {f_max:.4f}"
      f" (two-loop chain's couplings at M_I: {f_max_tl:.4f}; bound 4 pi: {f_max_4pi:.4f}).")
    w(f"  So M_R,3 = 2 f_3 v_R <= {mr_max:.2f} M_I (v_R = M_I/g_R, g_R = {g_r:.4f}): {mr_max * a['m_i']:.2e} GeV at this M_I.")
    w(f"  The fits (results/unified/so10_ps15.txt, types I + II, {fits['n']} fits): M_R,3/M_I {fits['lo']:g} to"
      f" {fits['hi']:g}, so f_3(M_I) >= {f_fit:.2f}; {fits['lo'] / mr_max:.1f} times the ceiling.")
    for f0 in (f_fit, F_CAP):
        _, mu = fr.run(f0)
        _, mu_pole = fr.run(f0, cap=1e6)
        w(f"    f_3(M_I) = {f0:.3f}: f passes sqrt(4 pi) at {mu:.3f} M_I and diverges near {mu_pole:.2f} M_I.")
    w(f"  With M_R,3 fixed in GeV, the fits would need M_I (so v_R) >= {fits['lo'] / mr_max:.1f} times the chain's,"
      f" {fits['lo'] / mr_max * a['m_i']:.1e} GeV.")
    w(f"  The other Yukawas (Dirac, the (15,2,2)'s Y126) were left out; each only raises f's beta, so the ceiling is an"
      " upper bound.")
    w("")
    # ---------------- B
    qf = quartic_f_terms()
    w("B. THE VACUUM WITH f <= f_3,max")
    w("-" * 110)
    w(f"  The quartics' beta gains y2_Delta d_i lambda_i f^2 + a_i f^4: y2_Delta = {qf['y2d']:.4f},"
      f" a = (" + ", ".join(f"{x:+.3f}" for x in qf["a"]) + f") (fit residual {qf['res_box']:.1e});"
      f" N_3's loop -2 f(2 f^2 s^2, 3/2)/(64 pi^2) in V.")
    fs = (0.0, round(f_max / 2, 4), round(f_max, 4))
    tasks = [(w_, SEED + 10 * i + j, DRAWS // CHUNKS, fs) for i, w_ in enumerate(WIDTHS) for j in range(CHUNKS)]
    with cf.ProcessPoolExecutor(max_workers=4, mp_context=mp.get_context("spawn")) as ex:
        chunks = list(ex.map(run_chunk, tasks))
    runs = []
    for w_ in WIDTHS:
        cs = [c_ for c_ in chunks if c_["w"] == w_]
        runs.append({"w": w_, "draws": sum(c_["draws"] for c_ in cs), "kept": sum(c_["kept"] for c_ in cs),
                     "points": [p_ for c_ in cs for p_ in c_["points"]]})
    w(f"  f_3 = " + ", ".join(f"{f:g}" for f in fs) + " (0, f_max/2, f_max), on the same points:")
    allc = []
    for r_ in runs:
        pts = r_["points"]
        w(f"  w = {r_['w']}: {r_['draws']} draws, {r_['kept']} kept")
        for f in fs:
            fin = [p_ for p_ in pts if math.isfinite(p_["per_f"][f]["L_crit"])]
            x = np.array([p_["per_f"][f]["L_crit"] for p_ in fin])
            reg = [p_["per_f"][f]["region"] for p_ in fin]
            line = (f"    f = {f:<7g} L_crit 1/6, 1/2, 5/6 {q(x, 1/6):+.2e} {q(x, .5):+.2e} {q(x, 5/6):+.2e};"
                    f" |.| < 1/(16 pi^2) {100 * np.mean(np.abs(x) < VP.THR) if len(x) else math.nan:3.0f} %;"
                    f" region II binds {reg.count('II')}; region II fails for every lambda_tree {len(pts) - len(fin)}")
            w(line)
            if f > 0:
                d_ = np.array([p_["per_f"][f]["L_crit"] - p_["per_f"][0.0]["L_crit"] for p_ in fin
                               if math.isfinite(p_["per_f"][0.0]["L_crit"])])
                w(f"      shift from f = 0: 1/6, 1/2, 5/6 {q(d_, 1/6):+.2e} {q(d_, .5):+.2e} {q(d_, 5/6):+.2e}")
        allc += [p_["per_f"][fs[-1]]["L_crit"] for p_ in pts]
    w("")
    allc = np.array(allc)
    fin_all = allc[np.isfinite(allc)]
    shifts = [("0 (tree)", 0.0)]
    for lab, p_ in (("1/6", 1 / 6), ("median", .5), ("5/6", 5 / 6)):
        shifts.append((f"-max(L_crit(f_max), 0) {lab}, all", -max(q(fin_all, p_), 0.0)))
    w("THE DARK-MATTER DOUBLET'S CAPS WITH L_crit AT f_max")
    w("-" * 110)
    MM.doublet_feed(shifts, w)
    w("")
    # ---------------- self-checks
    r2_0 = Region2F(md, qf, fr, 0.0)
    r2_vp = VP.Region2(md)
    firsts = [p_ for r_ in runs for p_ in r_["points"]][:3]           # the first kept points, whatever the width
    e_dev = 0.0 if firsts else math.inf
    for p_ in firsts:
        pt, _ = VP.point_at(md, p_["lam"], 0.0, False)
        flow0 = Region2F(md, qf, fr, 0.0).min_quartic(pt.lam, pt.s0, f_end=True)[0]
        e_dev = max(e_dev, abs(flow0 - r2_vp.min_quartic(pt.lam, pt.s0)[0]) if math.isfinite(flow0) else 0.0)
        md.f = 0.0
        e_dev = max(e_dev, abs(veff_f(md, pt, 0.7, pt.s0) - _VEFF0(md, pt, 0.7, pt.s0)))
        e_dev = max(e_dev, abs(VP.critical(md, r2_0, p_["lam"])["L_crit"] - p_["per_f"][0.0]["L_crit"]))
    f_dev = math.inf
    if firsts:
        pt, _ = VP.point_at(md, firsts[0]["lam"], 0.0, False)
        r2h = Region2F(md, dict(qf, y2d=0.0, a=np.zeros(7)), fr, fs[1])
        _, stop, f_end = r2h.min_quartic(pt.lam, pt.s0, n=2000, f_end=True)
        f_a, _ = fr.run(fs[1])
        f_dev = abs(f_end - f_a) if stop is None and f_a is not None else math.inf
    checks = [
        ("(a) the general formula: 8 f^3 over the leptons (the repo's 6 + 2); beta(Y^a) = c Y^a for every a over psi^c",
         abs(k_lr - 8) < 1e-10 and dev_lr < 1e-10 and dev_ps < 1e-10, f"{k_lr:.12f}, deviations {dev_lr:.1e}, {dev_ps:.1e}"),
        ("(b) Casimirs from the generators: C2(4) = 15/8, C2(2) = 3/4", abs(c4 - 15 / 8) < 1e-12 and c4dev < 1e-12
         and abs(c2 - 0.75) < 1e-12, f"{c4:.12f}, {c2:.12f}"),
        ("(c) the f terms of the quartic beta from theory/quartic_engine.py equal y2 d_i lambda_i + a_i",
         qf["res_box"] < 1e-10 and qf["res_c"] < 1e-10 and qf["dev_c"] < 1e-10,
         f"residuals {qf['res_box']:.1e}, {qf['res_c']:.1e}; difference {qf['dev_c']:.1e}"),
        ("(d) f_3,max converged (RK4 steps doubled)", abs(f_max - f_max_2n) < 1e-6, f"{abs(f_max - f_max_2n):.1e}"),
        ("(e) f = 0 is theory/ps15_vacuum_potential.py exactly (flow, potential, L_crit)", e_dev < 1e-12,
         f"max difference {e_dev:.1e}"),
        ("(f) region II's f at M_GUT equals A's integration", f_dev < 1e-6, f"{f_dev:.1e}"),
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
