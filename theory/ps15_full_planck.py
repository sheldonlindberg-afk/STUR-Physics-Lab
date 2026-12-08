"""PS+15's whole GUT-scalar potential from the Planck mass down: does the Pati-Salam vacuum survive?

theory/so10_full_potential.py lists every quartic of the 210, the 126 and the complex 10 that SO(10) and PQ allow (29
real couplings); theory/so10_full_beta.py gives their exact one-loop beta functions (results/theory/so10_full_beta.json).
Here:

  1. every quartic is drawn in a shell |c| <= s at M_GUT (the 210's four in T9's normalization, T15h's portals in its
     units, the rest normalized to their largest value on unit field directions), and the draws that are bounded
     below there (on fixed field directions: mixing the 210, the 126 and the 10, pure 126, pure 10, and T15h's 210
     directions) are run up to M_P with the SO(10) coupling; a draw is Planck-consistent if every coupling stays
     within 4 pi and the potential stays bounded all the way. Drawing at M_P and running down finds nothing: the
     gauge loops drive the quartics negative below M_P, and with 482 real fields order-one couplings run by order
     one per e-fold, so the flow squeezes the viable set into a sliver no uniform draw at M_P hits; running up
     samples the same set directly. The 29 fixed-ratio equations c = x g^2 have no real root (no potential stays
     perturbative for ever), so only small couplings at M_GUT reach M_P, and the shells scan that edge;
  2. at M_GUT the first N_TEST survivors of each shell meet PAIR draws of the cubic couplings (the 210's eta and the 126-10 mixing's real and
     imaginary parts, log-uniform over CUBIC_DECADES decades below T15h's box edge with random signs: the cubics do
     not enter the quartics' running, so Planck consistency leaves their size free, and quartics near 1e-3 need
     cubics far below the box edge; the 126's cubic is fixed by the (15,2,2) being light), the mass terms are
     fixed by PS+15's light states ((10bar,1,3), the 10's doublet), and the Pati-Salam vacuum is tested as T15h tests
     it (unified/so10_ps15.py's potential_point, through the couplings that reproduce the vacuum spectrum), at tree
     level and with the 210's masses at one loop: the 210's and the gauge loops (theory/so10_210_one_loop.py) and the
     126's and the 10's, now from the whole field-dependent mass matrix (every portal invariant, the new ones included).

  3. the Yukawas (theory/so10_yukawa.py: 16 16 10 and 16 16 126*, the third generation dominant) run with the
     quartics: their bound from their own perturbativity, a grid of their values at M_GUT against the survivors per
     shell, and the shells above at the top's y10 (Y10_GUT) and an assumed f (F_GUT).

Assumed, and stated: one-loop running, the third generation's Yukawas only, no threshold between M_GUT and M_P; boundedness tested on a finite set of directions (necessary, not sufficient); the
126's and the 10's masses at tree level; the global-vacuum test is not applied.
"""
import json
import math
import os
import sys
import time

import numpy as np

import jax
import jax.numpy as jnp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
import ps15_one_loop_masses as OL  # noqa: E402
import ps15_planck_running as P  # noqa: E402
import ps15_vacuum_spectrum as VS  # noqa: E402
import so10_210_one_loop as L  # noqa: E402
import so10_full_potential as FP  # noqa: E402
import so10_portal_one_loop as PL  # noqa: E402
import so10_yukawa as YK  # noqa: E402

U = P.U
COEF = os.path.join(ROOT, "results", "theory", "so10_full_beta.json")
SHELLS = (0.0005, 0.001, 0.002, 0.003, 0.005, 0.007, 0.01)   # |c| <= shell for every quartic at M_GUT
N_DRAW = 20000                   # draws per shell
N_DIRS = 1500                    # mixed field directions for the bounded-below test
N_PURE = 100                     # pure-126 and pure-10 directions
N_FIXED = 40                     # least-squares starts for the fixed-ratio equations
N_TEST = 60                      # survivors per shell taken to the vacuum test
PAIR = 5                         # cubic-coupling draws per survivor
CUBIC_DECADES = 5                # |eta/v|, |mix/v^2| drawn log-uniform over this many decades below T15h's box edge
Y10_GUT = 0.35                   # the 10's Yukawa at M_GUT: the top's (0.515 at M_I, Pati-Salam one loop to M_GUT)
F_GUT = 0.5                      # the 126's Majorana Yukawa at M_GUT (assumed; its own Planck bound is near 0.6)
YUK_GRID = ((0.0, 0.0), (0.3, 0.0), (0.5, 0.0), (0.5, 0.3), (0.5, 0.5), (0.3, 0.55), (0.7, 0.4))
YUK_SHELLS = (0.001, 0.003, 0.005, 0.01)
N_YUK = 5000                     # draws per grid shell
SEED = 20261210
CHUNK = 20000
PORTAL_KINDS = ("p2SSc", "p2HHc", "p2HHcodd", "p2SH")
SH = slice(210, 482)             # the 126's and the 10's real coordinates


def load():
    with open(COEF, encoding="utf-8") as fh:
        o = json.load(fh)
    pairs = [tuple(p) for p in o["pairs"]]
    return o, np.array(o["P"]), pairs, np.array(o["K"]), np.array(o["lin"])


def directions(fields, invs, n, seed):
    """I_k / N_k on n field directions: each block a random unit vector, the blocks weighted by a random point on the
    positive octant of the sphere (pure-block directions included through small weights)."""
    rng = np.random.default_rng(seed)
    zs = []
    for _ in range(n):
        w = np.abs(rng.normal(size=3)) ** 2
        w /= np.linalg.norm(w)
        z = np.zeros(FP.DIM)
        for b, wb in zip("psh", w):
            sl = FP.SL[b]
            v = rng.normal(size=sl.stop - sl.start)
            z[sl] = wb * v / np.linalg.norm(v)
        zs.append(z)
    zj = jnp.asarray(np.array(zs))
    out = np.zeros((n, len(invs)))
    for k, inv in enumerate(invs):
        f = jax.jit(jax.vmap(inv.fun))
        out[:, k] = np.concatenate([np.asarray(f(zj[i:i + 100])) for i in range(0, n, 100)])
    return out


def fixed_ratio(p, pairs, k4, lin, b, n_start, seed):
    """The smallest |F(x)| over n_start least-squares starts, F(x) = P(x, x) + (lin - 2b) x + K: a real root x would be
    a potential c = x g^2 that stays perturbative at every scale (the gauge coupling is asymptotically free)."""
    from scipy.optimize import least_squares
    ii = np.array([i for i, _ in pairs])
    jj = np.array([j for _, j in pairs])
    a = lin - 2 * float(b)

    def f(x):
        return (x[ii] * x[jj]) @ p.T + a * x + k4
    rng = np.random.default_rng(seed)
    best = math.inf
    for _ in range(n_start):
        x0 = rng.normal(size=len(k4)) * 10 ** rng.uniform(-1, 1.5)
        r = least_squares(f, x0, xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=2000)
        best = min(best, float(np.linalg.norm(r.fun)))
    return best, float(np.linalg.norm(k4))


def run_up(p, pairs, k4, lin, c_g, g_gut, t_gut, t_p, dirs, bound, steps, b, yuk=None):
    """All draws from M_GUT up to M_P (RK4 in ln mu); alive where every |c| <= bound and dirs . c > 0 throughout.
    yuk = (so10_yukawa.Running, its (y10, f) table on the half-step nodes): the Yukawas' legs and box added."""
    c16 = 16 * math.pi ** 2
    ii = np.array([i for i, _ in pairs])
    jj = np.array([j for _, j in pairs])

    def g2(t):
        return 1 / (1 / g_gut ** 2 - 2 * float(b) * (t - t_gut) / c16)

    def rhs(c, t, node):
        gg = g2(t)
        out = (c[:, ii] * c[:, jj]) @ p.T + lin * gg * c + k4 * gg * gg
        if yuk is not None:
            ly, bx = yuk[0].quartic_terms(*yuk[1][node])
            out = out + ly * c - bx
        return out / c16
    c = np.array(c_g, dtype=float)
    alive = np.ones(len(c), dtype=bool)
    n = int(math.ceil((t_p - t_gut) * steps))
    h = (t_p - t_gut) / n
    t = t_gut
    for i in range(n + 1):
        bad = (np.max(np.abs(c), axis=1) > bound) | (np.min(c @ dirs.T, axis=1) <= 0)
        alive &= ~bad
        c[~alive] = 0.0
        if i == n:
            break
        k1 = rhs(c, t, 2 * i)
        k2 = rhs(c + h / 2 * k1, t + h / 2, 2 * i + 1)
        k3 = rhs(c + h / 2 * k2, t + h / 2, 2 * i + 1)
        k4_ = rhs(c + h * k3, t + h, 2 * i + 2)
        c = c + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4_)
        t = t_gut + (i + 1) * h
    return c, alive


class SHMatrix:
    """The 126's and the 10's real mass matrix (272 x 272) as a function of the 210 field, per unit coupling of every
    portal invariant (and the cubics), along each 210 multiplet direction: M(phi0 + t e) = M0 + t A + t^2/2 B."""

    def __init__(self, fields, ol, invs, pt):
        self.ol = ol
        cub = FP.Invariant(fields, "pSSc", ("p", "S", "Sc"), {(0, 1): 2, (0, 2): 2, (1, 2): 3}, "re",
                           120.0 * pt.scale["cubic"], "cubic")
        mre = FP.Invariant(fields, "pSH", ("p", "S", "H"), {(0, 1): 4, (1, 2): 1}, "re", pt.s0 / 2, "mix")
        mim = FP.Invariant(fields, "pSH", ("p", "S", "H"), {(0, 1): 4, (1, 2): 1}, "im", pt.s0 / 2, "mix_im")
        self.cubics = [cub, mre, mim]
        self.quart = [(k, inv) for k, inv in enumerate(invs) if inv.kind in PORTAL_KINDS]
        self.fns = {}
        self.pieces = {}
        for nm, e in ol.dirs.items():
            p0, ej = ol.phi0, e
            for key, inv in [(("q", k), inv) for k, inv in self.quart] + [(("c", i), inv) for i, inv in enumerate(self.cubics)]:
                m0 = self.block(inv, p0)
                me = self.block(inv, ej)
                if key[0] == "q":
                    mp = self.block(inv, p0 + ej)
                    self.pieces[(nm, key)] = (m0, mp - m0 - me, 2 * me)
                else:
                    self.pieces[(nm, key)] = (m0, me, np.zeros_like(me))

    def block(self, inv, phi):
        if inv.label() not in self.fns:
            def f(zz, vs, inv=inv):
                def sub(w):
                    return inv.fun(zz.at[SH].set(w))
                return jax.vmap(lambda v: jax.jvp(jax.grad(sub), (jnp.zeros(272),), (v,))[1])(vs)
            self.fns[inv.label()] = jax.jit(f)
        z = np.zeros(FP.DIM)
        z[FP.SL["p"]] = phi
        zj = jnp.asarray(z)
        eye = np.eye(272)
        return np.vstack([np.asarray(self.fns[inv.label()](zj, jnp.asarray(eye[i:i + 34]))) for i in range(0, 272, 34)])

    def matrix(self, c, cub, mu126, mu10, nm):
        """M0, A, B along nm for the couplings c (all of them; the portal ones used) and cub = (cubic, mix, mix_im)."""
        m0 = np.zeros((272, 272))
        a = np.zeros((272, 272))
        b = np.zeros((272, 272))
        for k, _ in self.quart:
            p_ = self.pieces[(nm, ("q", k))]
            m0 += c[k] * p_[0]
            a += c[k] * p_[1]
            b += c[k] * p_[2]
        for i, w in enumerate(cub):
            p_ = self.pieces[(nm, ("c", i))]
            m0 += w * p_[0]
            a += w * p_[1]
        m0[:252, :252] += mu126 * np.eye(252)
        m0[252:, 252:] += mu10 * np.eye(20)
        return m0, a, b


def real_dir(u_vec):
    """A 126 state (complex coefficients on the self-dual basis) as a unit direction of the 272 (x, y, h1, h2)."""
    d = np.zeros(272)
    d[:126], d[126:252] = u_vec.real, u_vec.imag
    return d / np.linalg.norm(d)


def h_dir(i):
    d = np.zeros(272)
    d[252 + i] = 1.0
    return d


class Vacuum:
    """The tree spectrum of the 126 and the 10 at the Pati-Salam vacuum, the light conditions, and T15h's equivalent
    couplings (cubic, D, E; kappa_10; |mix|) that reproduce it."""

    def __init__(self, sh, pt):
        self.sh, self.pt = sh, pt
        ub = pt.u
        a1, a2 = U._selfdual((0, 1, 2, 6, 7)), U._selfdual((0, 1, 2, 8, 9))
        reps = {"(6,1,1)": U._selfdual((0, 1, 2, 3, 4)), "(15,2,2)": U._selfdual((0, 1, 2, 3, 6)),
                "(10,3,1)": U._combine(a1, a2, 1), "(10bar,1,3)": U._combine(a1, a2, -1)}
        self.d = {}
        for r, v in reps.items():
            w = np.zeros(252, complex)
            for k, x in v.items():
                w[k] = x
            self.d[r] = real_dir(ub.conj().T @ w)
        self.d["H6"], self.d["H2"] = h_dir(5), h_dir(6)
        # the (6,1,1) partner of H_5 (H_i S_i6789): the state e_01234 +- i e_56789; its imaginary partner too
        u6 = ub.conj().T @ self._vec(reps["(6,1,1)"])
        self.trip = [self.d["H6"], h_dir(15), real_dir(u6), real_dir(1j * u6)]
        c126 = pt.c126
        self.cdiff = np.array([[(c126[r][k] - c126["(10bar,1,3)"][k]) / pt.scale[k] for k in ("cubic", "D", "E")]
                               for r in ("(6,1,1)", "(15,2,2)", "(10,3,1)")])

    @staticmethod
    def _vec(v):
        w = np.zeros(252, complex)
        for k, x in v.items():
            w[k] = x
        return w

    def ray(self, m, r):
        return float(self.d[r] @ m @ self.d[r])

    def solve(self, c, eta_mix):
        """mu_126, mu_10 and the 126's cubic from the light conditions; the vacuum matrix; T15h's equivalents."""
        mix, mix_im = eta_mix
        base, _, _ = self.sh.matrix(c, (0.0, mix, mix_im), 0.0, 0.0, "r")
        unit, _, _ = self.sh.matrix(np.zeros(len(c)), (1.0, 0.0, 0.0), 0.0, 0.0, "r")
        # (15,2,2) light with (10bar,1,3): cubic; then mu_126 sets both to zero; mu_10 the doublet
        k_c = -(self.ray(base, "(15,2,2)") - self.ray(base, "(10bar,1,3)")) / (
            self.ray(unit, "(15,2,2)") - self.ray(unit, "(10bar,1,3)"))
        m0 = base + k_c * unit
        mu126 = -self.ray(m0, "(10bar,1,3)")
        mu10 = -self.ray(m0, "H2")
        m0[:252, :252] += mu126 * np.eye(252)
        m0[252:, 252:] += mu10 * np.eye(20)
        m = {r: self.ray(m0, r) for r in ("(6,1,1)", "(15,2,2)", "(10,3,1)", "(10bar,1,3)", "H6", "H2")}
        t = np.array(self.trip)
        blk = t @ m0 @ t.T
        leak = float(np.max(np.abs(m0 @ t.T - t.T @ blk)))
        ev = np.linalg.eigvalsh(blk)
        # T15h's equivalents: (cubic, D, E) from the three heavy 126 masses; kappa_10; |mix| from the triplet pair
        k126 = np.linalg.solve(self.cdiff, np.array([m["(6,1,1)"], m["(15,2,2)"], m["(10,3,1)"]]))
        k10 = -m["H6"]
        mix2 = m["H6"] * m["(6,1,1)"] - ev[0] * ev[-1]
        return {"m0": m0, "mu126": mu126, "mu10": mu10, "k_c": k_c, "m": m, "leak": leak, "trip_ev": ev,
                "k126": {"cubic": float(k126[0]), "D": float(k126[1]), "E": float(k126[2])}, "k10": k10,
                "mix10": math.sqrt(max(mix2, 0.0)), "cub": (k_c, mix, mix_im)}

    def shifts(self, c, sol, m_tree):
        """The 126 + 10 loops' part of each 210 multiplet's one-loop m^2 (real fields: 1/(64 pi^2) Tr f)."""
        mu2 = self.sh.ol.mu2
        x, v = np.linalg.eigh(sol["m0"])
        light = np.abs(x) <= 1e-9 * max(np.max(np.abs(x)), 1e-300)
        _, a_r, _ = self.sh.matrix(c, sol["cub"], sol["mu126"], sol["mu10"], "r")
        d1r = L.d1_trace(x, v, a_r, L.C_SCALAR, mu2)
        k = 1 / (64 * math.pi ** 2)
        out = {}
        for nm in self.sh.ol.dirs:
            if nm == "r":
                continue
            _, a_e, b_e = self.sh.matrix(c, sol["cub"], sol["mu126"], sol["mu10"], nm)
            gdd = 2 * math.log(max(abs(m_tree.get(nm, 0.0)), 1e-12) / mu2) - 4
            out[nm] = k * (L.d2_trace(x, v, a_e, b_e, L.C_SCALAR, mu2, gold=light, gold_dd=gdd) - d1r)
        return out


def t15h_couplings(n, idx, k126, k10, k_f, k_10n):
    """T15h's portals as a coupling vector (its units; F is the 126's universal coupling n)."""
    c = np.zeros(n)
    c[idx["D"]], c[idx["E"]], c[idx["10"]] = k126["D"], k126["E"], k10
    c[idx["n"]], c[idx["10n"]] = k_f, k_10n
    return c


def test_pairs(surv, rows, rng2, vac, ol, ctx, dirs_d1, args, lam_i, emax):
    """Each survivor at M_GUT with PAIR draws of eta and the 126-10 mixing: T15h's vacuum test at tree level, with the
    210's one-loop masses, and with the 126's and the 10's loops too."""
    for c in surv:
        lam = [float(c[i]) for i in lam_i]
        for _ in range(PAIR):
            eta, mix, mix_im = [(1 if rng2.uniform(0, 1) < 0.5 else -1) * emax * 10 ** (-CUBIC_DECADES * rng2.uniform(0, 1))
                                for _ in range(3)]
            sol = vac.solve(c, (mix, mix_im))
            if abs(sol["k_c"]) > emax:
                rows.append({"cubic_box": False})
                continue
            o1, _, _ = ol.masses(lam, eta)
            mt = {n_: v[0] for n_, v in o1.items()}
            dm210 = {n_: v[1] - v[0] for n_, v in o1.items()}
            shp = vac.shifts(c, sol, mt)
            args_ = (sol["k126"], sol["k10"], sol["mix10"])
            p_t = OL.point(ctx, dirs_d1, lam, eta, *args_, args, {})
            p_1 = OL.point(ctx, dirs_d1, lam, eta, *args_, args, dm210)
            p_a = OL.point(ctx, dirs_d1, lam, eta, *args_, args, {n_: dm210[n_] + shp[n_] for n_ in dm210})
            rows.append({"cubic_box": True, "eta": eta, "mix": math.hypot(mix, mix_im), "tree": p_t, "one210": p_1, "all": p_a,
                         "m2": {n_: o1[n_][1] + shp[n_] for n_ in o1}})


def main():
    t0 = time.perf_counter()
    o, p, pairs, k4, lin = load()
    fields = FP.Fields()
    invs = [FP.from_record(fields, r) for r in o["invariants"]]
    idx = {inv.name: k for k, inv in enumerate(invs) if inv.name}
    lam_i = [idx[q] for q in ("Q1", "Q2", "Q3", "Q4")]
    b = P.gauge_b()
    (pts, dirs, t15h, lim), base, args, kw = P.gut_base()
    m_gut, a_gut = base["M_GUT"], base["alpha_GUT"]
    g0 = math.sqrt(4 * math.pi * a_gut)
    t_gut, t_p = math.log(m_gut), math.log(U.planck_units()["E_P_GeV"])
    steps = int(U.NUMERICS["rg_steps_per_efold"])
    ol = L.OneLoop(g0)
    pt = PL.Portal(ol)
    sh = SHMatrix(fields, ol, invs, pt)
    vac = Vacuum(sh, pt)
    vs = VS.Vacua()
    ctx, draws = P.replay_draws(args[0], args[1], int(kw["points"]))
    dirs_d1 = [dict(d_, D1=0.0) for d_ in ctx["dirs"]]
    mt_of = VS.r_curve()
    lmax, emax = U.num("potential_lambda_max"), U.num("potential_eta_max")

    # the bounded-below directions: mixed ones, and T15h's and the vacuum grid's 210 directions on the 210's couplings
    dmix = directions(fields, invs, N_DIRS, SEED + 1)
    d210 = np.zeros((len(dirs) + len(vs.grid), len(invs)))
    for r_, d_ in enumerate([[d_[q] / d_["S2"] ** 2 for q in U.QUARTICS_210] for d_ in dirs]
                            + [[inv[q] / inv["S2"] ** 2 for q in U.QUARTICS_210] for _, inv in vs.grid]):
        d210[r_, lam_i] = d_
    pure = []
    rng_d = np.random.default_rng(SEED + 2)
    for blk in "sh":
        sl = FP.SL[blk]
        for _ in range(N_PURE):
            z = np.zeros(FP.DIM)
            v = rng_d.normal(size=sl.stop - sl.start)
            z[sl] = v / np.linalg.norm(v)
            pure.append(z)
    pj = jnp.asarray(np.array(pure))
    dpure = np.array([np.asarray(jax.jit(jax.vmap(inv.fun))(pj)) for inv in invs]).T
    dall = np.vstack([dmix, dpure, d210])

    # checks: the generic (S, H) matrix against theory/so10_portal_one_loop.py on a T15h point
    q = pts[0]["params"]
    k_f, k_10n = 0.4, -0.3
    c_t = t15h_couplings(len(invs), idx, q["k126"], q["k10"], k_f, k_10n)
    lam_c = [q["lam"][x] for x in U.QUARTICS_210]
    o_c, _, _ = ol.masses(lam_c, q["eta"])
    mt_c = {n_: v[0] for n_, v in o_c.items()}
    sol_c = vac.solve(c_t, (q["mix10"], 0.0))
    gen = vac.shifts(c_t, sol_c, mt_c)
    ref, _, _ = pt.shifts(q["k126"], q["k10"], q["mix10"], k_f, mt_c, universal=(0.0, k_10n))
    shift_dev = max(abs(gen[n_] - ref[n_]) for n_ in ref)
    k126_dev = max(abs(sol_c["k126"][k] - q["k126"][k]) for k in ("cubic", "D", "E"))
    mix_dev = abs(sol_c["mix10"] - abs(q["mix10"])) + abs(sol_c["k10"] - q["k10"])

    fr_min, fr_k = fixed_ratio(p, pairs, k4, lin, b, N_FIXED, SEED + 3)

    # the Yukawas: their own Planck bounds, the survival grid, and the table at (Y10_GUT, F_GUT)
    yr = YK.Running(invs, fields)
    sm = YK.sm_check()
    c16 = 16 * math.pi ** 2
    n_rk = int(math.ceil((t_p - t_gut) * steps))

    def g2_of(t):
        return 1 / (1 / g0 ** 2 - 2 * float(b) * (t - t_gut) / c16)

    def y_bound(which):
        lo, hi = 0.0, 3.0
        for _ in range(30):
            mid = (lo + hi) / 2
            tab_ = yr.table(mid if which == 0 else 0.0, mid if which == 1 else 0.0, g2_of, t_gut, t_p, n_rk)
            ok_ = np.all(np.isfinite(tab_)) and np.max(np.abs(tab_)) < math.sqrt(4 * math.pi)
            lo, hi = (mid, hi) if ok_ else (lo, mid)
        return lo
    y_max, f_max = y_bound(0), y_bound(1)
    grid = []
    rng_y = np.random.default_rng(SEED + 4)
    draws_y = {s_: s_ * rng_y.uniform(-1, 1, size=(N_YUK, len(invs))) for s_ in YUK_SHELLS}
    for y0, f0 in YUK_GRID:
        tab_ = yr.table(y0, f0, g2_of, t_gut, t_p, n_rk)
        row = {"y": y0, "f": f0, "at_p": tuple(tab_[-1]), "n": []}
        for s_ in YUK_SHELLS:
            cg = draws_y[s_][np.min(draws_y[s_] @ dall.T, axis=1) > 0]
            _, al = run_up(p, pairs, k4, lin, cg, g0, t_gut, t_p, dall, P.LOOSE, steps, b, (yr, tab_))
            row["n"].append((int(al.sum()), len(cg)))
        grid.append(row)
    yuk = (yr, yr.table(Y10_GUT, F_GUT, g2_of, t_gut, t_p, n_rk))

    # 1. the shells at M_GUT, run up
    rng = np.random.default_rng(SEED)
    shells, surv_all, rows = [], [], []
    rng2 = U._UniformStream(int(U.num("potential_seed")) + 41)
    for sh_ in SHELLS:
        surv, n_bounded_p, at_p = [], 0, []
        for c0 in range(0, N_DRAW, CHUNK):
            c_g = sh_ * rng.uniform(-1, 1, size=(CHUNK, len(invs)))
            ok_g = np.min(c_g @ dall.T, axis=1) > 0
            n_bounded_p += int(ok_g.sum())
            if ok_g.any():
                c_p, alive = run_up(p, pairs, k4, lin, c_g[ok_g], g0, t_gut, t_p, dall, P.LOOSE, steps, b, yuk)
                surv.extend(list(c_g[ok_g][alive]))
                at_p.extend(list(np.max(np.abs(c_p[alive]), axis=1)))
        surv = np.array(surv).reshape(-1, len(invs))
        surv_all.extend(list(surv))
        n_rows0 = len(rows)
        # 2. the Pati-Salam vacuum at M_GUT
        test_pairs(surv[:N_TEST], rows, rng2, vac, ol, ctx, dirs_d1, args, lam_i, emax)
        mine = rows[n_rows0:]
        shells.append({"shell": sh_, "bounded": n_bounded_p, "surv": len(surv), "pairs": len(mine),
                       "cubic_box": sum(1 for r_ in mine if r_.get("cubic_box")),
                       **{k: sum(1 for r_ in mine if r_.get("cubic_box") and r_[k] is not None) for k in ("tree", "one210", "all")},
                       "at_p": P.quantiles(at_p) if at_p else (math.nan,) * 3,
                       "lam": P.quantiles(list(np.max(np.abs(surv[:, lam_i]), axis=1))) if len(surv) else (math.nan,) * 3})
    surv = np.array(surv_all).reshape(-1, len(invs))
    def summ(key):
        sel = [r_[key] for r_ in rows if r_.get("cubic_box") and r_[key] is not None]
        return {"n": len(sel), "M_I": P.quantiles([p_["M_I"] for p_ in sel]), "tau": P.quantiles([p_["tau_p"] for p_ in sel]),
                "superk": sum(p_["tau_p"] > lim for p_ in sel) / len(sel) if sel else math.nan,
                "M_t": P.quantiles([mt_of(p_["M_I"]) for p_ in sel])}
    vi = [r_ for r_ in rows if r_.get("cubic_box") and r_["all"] is not None]
    cub_viable = (P.quantiles([abs(r_["eta"]) for r_ in vi]), P.quantiles([r_["mix"] for r_ in vi])) if vi else None
    worst = [min(r_["m2"][n_] for n_ in ("(15,1,1)", "(10,2,2)", "(1,1,1)")) for r_ in rows if r_.get("cubic_box")]
    size = {k: P.quantiles(list(np.abs(surv[:, k]))) if len(surv) else (math.nan,) * 3 for k in range(len(invs))}
    return {"n_inv": len(invs), "labels": [inv.label() for inv in invs], "n_draw": N_DRAW, "shells": shells,
            "surv": len(surv), "pairs": len(rows),
            "cubic_box": sum(1 for r_ in rows if r_.get("cubic_box")), "tree": summ("tree"), "one210": summ("one210"),
            "all": summ("all"), "worst": P.quantiles(worst) if worst else (math.nan,) * 3, "size": size,
            "yuk": {"y_max": y_max, "f_max": f_max, "grid": grid, "y10": Y10_GUT, "f": F_GUT, "ca": tuple(yr.ca),
                    "cb": tuple(yr.cb), "g10": yr.g10, "g126": yr.g126, "box_res": yr.box_res, "proj_res": yr.proj_res,
                    "inv10": yr.info["inv10"], "s_vs_sc": yr.info["s_vs_sc"], "sm": sm},
            "fr_min": fr_min, "fr_k": fr_k, "n_fixed": N_FIXED, "cub_viable": cub_viable, "decades": CUBIC_DECADES, "shift_dev": shift_dev, "k126_dev": k126_dev, "mix_dev": mix_dev, "leak": sol_c["leak"],
            "lam_size": P.quantiles(list(np.max(np.abs(surv[:, lam_i]), axis=1))) if len(surv) else (math.nan,) * 3,
            "elapsed": time.perf_counter() - t0}


def _q(v, fmt):
    return ", ".join(format(x, fmt) for x in v)


def report(o):
    w = ["=" * 78, "PS+15's WHOLE GUT-SCALAR POTENTIAL, CONSISTENT UP TO THE PLANCK MASS", "=" * 78]
    w.append(f"  {o['n_inv']} real quartic couplings (theory/so10_full_beta.py), drawn in shells |c| <= s at M_GUT ({o['n_draw']}"
             " per shell), run up to M_P; the first survivors of each shell meet the cubic draws at M_GUT"
             f" (eta and the 126-10 mixing log-uniform over {o['decades']} decades below T15h's box edge):")
    w.append("     shell    bounded at M_GUT   perturbative + bounded to M_P   largest |c| at M_P 1/6, 1/2, 5/6"
             "   largest 210 quartic at M_GUT   pairs (cubic in box)   viable: tree, 210 + gauge, all")
    for r in o["shells"]:
        w.append(f"     {r['shell']:6g}   {r['bounded']:16d}   {r['surv']:29d}   {_q(r['at_p'], '.2f'):>32s}"
                 f"   {_q(r['lam'], '.4f'):>28s}"
                 f"   {r['pairs']:5d} ({r['cubic_box']:5d})        {r['tree']:4d}, {r['one210']:4d}, {r['all']:4d}")
    w.append(f"  The fixed-ratio equations c = x g^2 (29 real): smallest |F| over {o['n_fixed']} starts {o['fr_min']:.3g}"
             f" (|K| = {o['fr_k']:.3g}): "
             + ("no real root, so no potential stays perturbative at every scale." if o["fr_min"] > 1e-6 * o["fr_k"]
                else "a real root: a potential that stays perturbative at every scale exists."))
    y = o["yuk"]
    w.append(f"  The Yukawas (theory/so10_yukawa.py; third generation): 16 pi^2 beta(y10) = y10 ({y['ca'][0]:.2f} y10^2 +"
             f" {y['ca'][1]:.2f} f^2 - 33.75 g^2), 16 pi^2 beta(f) = f ({y['cb'][0]:.2f} f^2 + {y['cb'][1]:.2f} y10^2 -"
             f" 33.75 g^2); each 10 leg gains {y['g10']:.2f} y10^2, each 126 leg {y['g126']:.2f} f^2, and the fermion box"
             " -Tr[(M+ M)^2] lowers the 10's and the 126's own quartics.")
    w.append(f"     perturbative to M_P on their own: y10 <= {y['y_max']:.2f}, f <= {y['f_max']:.2f} at M_GUT (the top's"
             f" y10 there is {y['y10']:.2f}). Planck-consistent draws per shell with the Yukawas at M_GUT:")
    w.append("        y10     f    at M_P      " + "".join(f"{s_:>12g}" for s_ in YUK_SHELLS))
    for r in y["grid"]:
        w.append(f"       {r['y']:4.2f}  {r['f']:4.2f}   {r['at_p'][0]:4.2f} {r['at_p'][1]:4.2f}  "
                 + "".join(f"{a:>7d}/{b_:<4d}" for a, b_ in r["n"]))
    w.append(f"     the Yukawas' box does not widen the window: it falls on the 10's and the 126's own quartics, and past"
             " the gauge loops' lift (y10 ~ 0.5) leaves the 10's direction unbounded. The shells above run with"
             f" y10 = {y['y10']:.2f}, f = {y['f']:.2f}.")
    w.append(f"  Over all shells, {o['pairs']} survivor x cubic draws, {o['cubic_box']} with the 126's cubic (fixed by the"
             " light (15,2,2)) inside T15h's box:")
    w.append("     condition                n    M_I (GeV) 1/6, 1/2, 5/6       tau_p (yr) 1/6, 1/2, 5/6      >SK    R's M_t")
    for nm, k in (("tree", "tree"), ("one loop, 210 + gauge", "one210"), ("one loop, all", "all")):
        s = o[k]
        if s["n"]:
            w.append(f"     {nm:22s} {s['n']:4d}   {_q(s['M_I'], '.1e')}   {_q(s['tau'], '.1e')}   {100 * s['superk']:3.0f} %  "
                     + _q(s["M_t"], ".2f"))
        else:
            w.append(f"     {nm:22s}    0")
    if o["cub_viable"]:
        w.append(f"     the viable points' |eta/v| {_q(o['cub_viable'][0], '.1e')}; |126-10 mixing| {_q(o['cub_viable'][1], '.1e')}")
    w.append(f"     the smallest of the (15,1,1), (10,2,2), (1,1,1) m^2 at one loop (v^2), 1/6, 1/2, 5/6: {_q(o['worst'], '+.3f')}")
    if o["all"]["n"] == 0 and o["cubic_box"]:
        w.append("  No Planck-consistent potential of the whole 210 + 126 + 10 system tested holds PS+15's Pati-Salam vacuum"
                 " at one loop.")
    w.append("")
    checks = [
        (f"the generic 126 + 10 loops reproduce theory/so10_portal_one_loop.py on T15h's couplings ({o['shift_dev']:.0e} v^2)",
         o["shift_dev"] < 1e-9),
        (f"the vacuum spectrum maps back onto T15h's couplings (cubic, D, E to {o['k126_dev']:.0e}; kappa_10, |mix|"
         f" {o['mix_dev']:.0e})", o["k126_dev"] < 1e-9 and o["mix_dev"] < 1e-9),
        (f"the colour-triplet block decouples from the rest ({o['leak']:.0e})", o["leak"] < 1e-9),
        (f"the Yukawa formulas on the SM: beta(y_t)/y_t {y['sm']['bt']:.4f} (expected {y['sm']['bt_exp']:.4f}),"
         f" beta(y_b)/y_b {y['sm']['bb']:.4f} ({y['sm']['bb_exp']:.4f}), gamma_H {y['sm']['gamma']:.4f}"
         f" ({y['sm']['gamma_exp']:.4f}), the box -6(y_t^4 + y_b^4) to {y['sm']['box_dev']:.0e}",
         max(abs(y['sm']['bt'] - y['sm']['bt_exp']), abs(y['sm']['bb'] - y['sm']['bb_exp']),
             abs(y['sm']['gamma'] - y['sm']['gamma_exp']), y['sm']['box_dev']) < 1e-9),
        (f"16 16 S vanishes and 16 16 S* does not (PQ: |S| {y['s_vs_sc'][0]:.0e}, |S*| {y['s_vs_sc'][1]:.0f}); the 10's"
         f" coupling SO(10)-invariant to {y['inv10']:.0e}", y["s_vs_sc"][0] < 1e-9 < y["s_vs_sc"][1] and y["inv10"] < 1e-9),
        (f"the Yukawa betas project onto y10 and f ({y['proj_res']:.0e}) and the box closes on the quartics"
         f" ({y['box_res']:.0e})", y["proj_res"] < 1e-9 and y["box_res"] < 1e-8),
    ]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
