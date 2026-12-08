"""SO(10)'s Yukawa couplings of the three 16's to PS+15's 10 and 126, and their one-loop effect on the running.

Peccei-Quinn (16 -> 1, 10 -> -2, 126 -> +2) allows 16 16 10 and 16 16 126*; built here from explicit gamma matrices
(5 qubits: Gamma_2k = Z^k X, Gamma_2k+1 = Z^k Y; the 16 the +1 chirality states, C the product of the five
imaginary gammas): psi^T C Gamma_i psi H_i and psi^T C Gamma_[ijklm] psi S*_ijklm on the self-dual basis of
so10_full_potential.py. With the third generation dominant (Y10 = y10 E33, Y126 = f E33; the lighter Yukawas below
1e-2 are dropped) the Weyl mass matrix is 16 x 16: M(z) = y10 A10(z) + f A126(z), normalized as the SM's: per unit
real amplitude of any real 10 direction the top's Dirac mass is y10/sqrt2 (m_t = y_t v/sqrt2), and per unit real
amplitude along the 126's SU(5)-singlet direction the nu^c Majorana mass is sqrt2 f (M_N = 2 f v_R, Delta^0 =
v_R canonical).

One loop, Weyl fermions, real scalars (Machacek-Vaughn; Luo, Wang, Xiao), L = -1/2 Y^a_ij psi_i psi_j z_a + h.c.:
  16 pi^2 beta(Y^a) = 1/2 (Y2F^T Y^a + Y^a Y2F) + 2 Y^b Y^a* Y^b + Y^b Y2S_ba - 3 g^2 {C2(F), Y^a},
     Y2F = Y^b+ Y^b, Y2S_ab = 1/2 Tr(Y^a+ Y^b + Y^b+ Y^a);
  16 pi^2 beta(V) gains  sum_ab Y2S_ab z_b dV/dz_a - Tr[(M+ M)^2]:
the legs' anomalous dimension (Y2S is gamma_10 on the 10's coordinates, gamma_126 on the 126's, zero on the 210) and
the fermion box. Both are checked on the SM (top and bottom): beta(y_t) = y_t (9/2 y_t^2 + 3/2 y_b^2) and
beta(lambda) gains 12 lambda (y_t^2 + y_b^2) - 6 (y_t^4 + y_b^4).
"""
import itertools
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import so10_full_potential as FP  # noqa: E402

C2_16 = 45 / 8                   # SO(10) Casimir of the 16 (C2(10) = 9/2, C2(126) = 25/2, C2(210) = 12)
N_SH = 272                       # the 126's and the 10's real coordinates (z[210:482])

_X = np.array([[0, 1], [1, 0]], complex)
_Y = np.array([[0, -1j], [1j, 0]], complex)
_Z = np.diag([1.0 + 0j, -1.0])
_I = np.eye(2, dtype=complex)


def _kron(ms):
    out = np.ones((1, 1), complex)
    for m in ms:
        out = np.kron(out, m)
    return out


def gammas():
    g = []
    for k in range(5):
        for s in (_X, _Y):
            g.append(_kron([_Z] * k + [s] + [_I] * (4 - k)))
    return g


class Spinor:
    """The 16 and the SO(10)-invariant bilinears psi^T K psi of 16 x 16 (10 and 126 pieces)."""

    def __init__(self):
        g = gammas()
        self.g = g
        chi = _kron([_Z] * 5)
        self.p16 = np.eye(32)[:, np.isclose(np.diag(chi).real, 1.0)]          # 32 x 16
        c = g[1] @ g[3] @ g[5] @ g[7] @ g[9]
        self.c = c
        r = self.p16
        self.k10 = np.array([r.T @ c @ gi @ r for gi in g])                      # 10 x 16 x 16
        self.combos = list(itertools.combinations(range(10), 5))
        self.k5 = np.array([r.T @ c @ g[a] @ g[b] @ g[cc] @ g[d] @ g[e] @ r for a, b, cc, d, e in self.combos])

    def generator(self, i, j):
        """The 16's SO(10) generator Sigma_ij = 1/4 [Gamma_i, Gamma_j] restricted (chirality commutes with it)."""
        s = (self.g[i] @ self.g[j] - self.g[j] @ self.g[i]) / 4
        return self.p16.T @ s @ self.p16


def couplings(fields=None):
    """A10[a], A126[a] (a over the 272 real coordinates of the 126 and the 10): dM/dz_a for unit y10 and f, the PQ
    pieces (16 16 H and 16 16 S*), normalized as in the docstring; and the checks' numbers."""
    sp = Spinor()
    fields = fields or FP.Fields()
    us5 = np.asarray(fields.us5)                                                  # 126 x 10^5
    flat = np.array([np.ravel_multi_index(cmb, (10,) * 5) for cmb in sp.combos])
    w = us5.reshape(126, -1)[:, flat]                                             # 126 x 252 (sorted entries)
    g_s = np.einsum("uc,cij->uij", w, sp.k5)                                     # coupling to S
    g_sc = np.einsum("uc,cij->uij", np.conj(w), sp.k5)                           # coupling to S*
    a10 = np.zeros((N_SH, 16, 16), complex)
    a126 = np.zeros((N_SH, 16, 16), complex)
    r2 = math.sqrt(2)
    for u in range(126):                     # s_u = (x_u + i y_u)/sqrt2; S*: conj(s_u) = (x_u - i y_u)/sqrt2
        a126[u] = g_sc[u] / r2
        a126[126 + u] = -1j * g_sc[u] / r2
    for i in range(10):                      # H_i = (h1_i + i h2_i)/sqrt2
        a10[252 + i] = sp.k10[i] / r2
        a10[262 + i] = 1j * sp.k10[i] / r2
    # normalization: the 10 along one real axis gives m = 1/sqrt2 per unit amplitude
    n10 = np.max(np.linalg.svd(a10[252], compute_uv=False)) * math.sqrt(2)
    a10 /= n10
    # the 126's SU(5) singlet: the nu^c state is |00000> (the 16's first basis state); its Majorana entry is linear
    # in z, L(z) = sum_a z_a w_a; the real unit z maximizing |L|, then normalized to sqrt2 per unit amplitude
    wv = a126[:, 0, 0]
    th = np.linspace(0, math.pi, 3601)
    best = max(th, key=lambda t: np.linalg.norm(np.real(np.exp(-1j * t) * wv)))
    zs = np.real(np.exp(-1j * best) * wv)
    zs /= np.linalg.norm(zs)
    m_s = np.einsum("a,aij->ij", zs, a126)
    sv = np.linalg.svd(m_s, compute_uv=False)
    a126 /= sv[0] / math.sqrt(2)
    info = {"s_vs_sc": (float(np.linalg.norm(g_s)), float(np.linalg.norm(g_sc))),
            "singlet_rank1": float(sv[1] / sv[0]), "sym": float(max(np.max(np.abs(a - a.T)) for a in (a10[252], a126[0]))),
            "z_singlet": zs}
    # SO(10) invariance of psi^T K_i psi H_i: delta psi = 1/2 w_ij Sigma_ij psi, delta H = w H
    rng = np.random.default_rng(5)
    om = rng.normal(size=(10, 10))
    om = om - om.T
    sig = sum(0.5 * om[i, j] * sp.generator(i, j) for i in range(10) for j in range(10) if i != j)
    k = sp.k10
    var = sig.T[None] @ k + k @ sig[None] + np.einsum("ji,jab->iab", om, k)
    info["inv10"] = float(np.max(np.abs(var)) / np.max(np.abs(k)))
    return a10, a126, info


def mass(a10, a126, y10, f, z_sh):
    return y10 * np.einsum("a,aij->ij", z_sh, a10) + f * np.einsum("a,aij->ij", z_sh, a126)


def y2s(ya):
    """Y2S_ab for the listed Y^a (n x d x d)."""
    t = np.einsum("aji,bjk->abik", np.conj(ya), ya).trace(axis1=2, axis2=3)
    return np.real(t + t.T) / 2


def beta_y(ya, reps, c2f, g2):
    """16 pi^2 beta(Y^a) for a in reps (all Y^b given)."""
    y2f = np.einsum("bji,bjk->ik", np.conj(ya), ya)
    y2s_ = y2s(ya)
    out = []
    for a in reps:
        ya_ = ya[a]
        t1 = 0.5 * (y2f.T @ ya_ + ya_ @ y2f)
        t2 = 2 * np.einsum("bij,jk,bkl->il", ya, np.conj(ya_), ya)
        t3 = np.einsum("b,bij->ij", y2s_[:, a], ya)
        t4 = -3 * g2 * (c2f @ ya_ + ya_ @ c2f)
        out.append(t1 + t2 + t3 + t4)
    return out


def box(m):
    mm = np.conj(m).T @ m
    return float(np.real(np.trace(mm @ mm)))


def sm_check(yt=0.7, yb=0.3, lam=0.2):
    """The SM's top and bottom through the general formulas: beta(y_t), beta(y_b) and beta(lambda)'s Yukawa part."""
    # Weyl fermions: q (colour c, isospin u/d) 0..5, u^c 6..8, d^c 9..11; H = (H+, H0), 4 real
    def qi(c, s):
        return 2 * c + s
    ya = np.zeros((4, 12, 12), complex)
    r2 = math.sqrt(2)
    dh = {0: np.array([1, 0]) / r2, 1: np.array([1j, 0]) / r2, 2: np.array([0, 1]) / r2, 3: np.array([0, 1j]) / r2}
    for a, hv in dh.items():                  # dH/dz_a
        hp, h0 = hv
        for c in range(3):
            # y_t u^c (u H0 - d H+), y_b d^c (u H+* + d H0*)
            for (i, j, v) in ((6 + c, qi(c, 0), yt * h0), (6 + c, qi(c, 1), -yt * hp),
                              (9 + c, qi(c, 0), yb * np.conj(hp)), (9 + c, qi(c, 1), yb * np.conj(h0))):
                ya[a, i, j] += v
                ya[a, j, i] += v
    b = beta_y(ya, [2], np.zeros((12, 12)), 0.0)[0]
    bt = b[6, 0] / (ya[2][6, 0])
    bb = b[9, 1] / (ya[2][9, 1])
    rng = np.random.default_rng(3)
    devs = []
    for _ in range(5):
        z = rng.normal(size=4)
        m = np.einsum("a,aij->ij", z, ya)
        hh = float(z @ z) / 2
        devs.append(box(m) / hh ** 2 - 6 * (yt ** 4 + yb ** 4))
    g = y2s(ya)
    return {"bt": float(np.real(bt)), "bt_exp": yt ** 2 * 4.5 + 1.5 * yb ** 2, "bb": float(np.real(bb)),
            "bb_exp": yb ** 2 * 4.5 + 1.5 * yt ** 2, "box_dev": float(max(abs(d) for d in devs)),
            "gamma": float(g[0, 0]), "gamma_exp": 3 * (yt ** 2 + yb ** 2),
            "gamma_diag": float(np.max(np.abs(g - g[0, 0] * np.eye(4))))}


class Running:
    """The Yukawas' one-loop running (y10, f) and their terms in the 29 quartics' betas."""

    def __init__(self, invs, fields=None, n_pts=60, seed=7):
        fields = fields or FP.Fields()
        self.a10, self.a126, self.info = couplings(fields)
        self.c2f = C2_16 * np.eye(16)
        self.r10 = 252
        self.r126 = int(np.argmax([np.linalg.norm(a) for a in self.a126]))
        # beta(y10) = y10 (a1 y10^2 + a2 f^2) - 6 C2(16) g^2 y10, beta(f) = f (b1 f^2 + b2 y10^2) - ...: fitted
        rows, rhs10, rhs126, self.proj_res = [], [], [], 0.0
        for y, f in ((1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (0.7, 1.3)):
            b10, b126, res = self._beta_raw(y, f, 0.0)
            self.proj_res = max(self.proj_res, res)
            rows.append((y, f))
            rhs10.append(b10)
            rhs126.append(b126)
        a = np.array([[y ** 3, y * f * f] for y, f in rows])
        b = np.array([[f ** 3, f * y * y] for y, f in rows])
        self.ca, r1, _, _ = np.linalg.lstsq(a, np.array(rhs10), rcond=None)
        self.cb, r2, _, _ = np.linalg.lstsq(b, np.array(rhs126), rcond=None)
        self.fit_res = float(max(np.max(np.abs(a @ self.ca - rhs10)), np.max(np.abs(b @ self.cb - rhs126))))
        g10, g126 = self._gammas(1.0, 1.0)
        self.g10, self.g126 = g10, g126
        # legs: the 10's and the 126's per invariant
        self.n_h = np.array([sum(x in ("H", "Hc") for x in inv.slots) for inv in invs], float)
        self.n_s = np.array([sum(x in ("S", "Sc") for x in inv.slots) for inv in invs], float)
        # the box on the invariants with only 126 and 10 legs: monomials y^(4-m) f^m, m = 0..4
        sel = [k for k, inv in enumerate(invs) if not any(x in ("p", "pd") for x in inv.slots)]
        rng = np.random.default_rng(seed)
        zs = rng.normal(size=(n_pts, N_SH))
        import jax.numpy as jnp
        zf = np.zeros((n_pts, FP.DIM))
        zf[:, 210:] = zs
        imat = np.array([[float(invs[k].fun(jnp.asarray(z))) for k in sel] for z in zf])
        pinv = np.linalg.pinv(imat)
        yf = [(1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (1.0, -1.0), (1.0, 2.0)]
        vals = np.array([[box(mass(self.a10, self.a126, y, f, z)) for z in zs] for y, f in yf])
        mono = np.array([[y ** (4 - m) * f ** m for m in range(5)] for y, f in yf])
        per_m = np.linalg.solve(mono, vals)                                       # 5 x n_pts
        self.box_m = np.zeros((5, len(invs)))
        self.box_res = 0.0
        for m in range(5):
            cf = pinv @ per_m[m]
            self.box_m[m, sel] = cf
            self.box_res = max(self.box_res, float(np.max(np.abs(imat @ cf - per_m[m]))) / max(1.0, float(np.max(np.abs(per_m[m])))))
        self.sel = sel

    def _ya(self, y, f):
        return y * self.a10 + f * self.a126

    def _beta_raw(self, y, f, g2):
        ya = self._ya(y, f)
        b10, b126 = beta_y(ya, [self.r10, self.r126], self.c2f, g2)
        p10, p126 = self.a10[self.r10], self.a126[self.r126]
        x10 = np.vdot(p10, b10) / np.vdot(p10, p10)
        x126 = np.vdot(p126, b126) / np.vdot(p126, p126)
        res = max(np.max(np.abs(b10 - x10 * p10)), np.max(np.abs(b126 - x126 * p126)), abs(x10.imag), abs(x126.imag))
        return float(x10.real), float(x126.real), float(res)

    def _gammas(self, y, f):
        ya = self._ya(y, f)
        d = np.diag(y2s(ya))
        self.gamma_spread = float(max(np.ptp(d[252:]), np.ptp(d[:252])))
        return float(d[252]), float(d[0])

    def beta(self, y, f, g2):
        """16 pi^2 d(y10, f)/d ln mu."""
        return (y ** 3 * self.ca[0] + y * f * f * self.ca[1] - 6 * C2_16 * g2 * y,
                f ** 3 * self.cb[0] + f * y * y * self.cb[1] - 6 * C2_16 * g2 * f)

    def quartic_terms(self, y, f):
        """16 pi^2 d c_k/d ln mu gains lin_k c_k - box_k: lin = n_10 gamma_10 + n_126 gamma_126, box from Tr[(M+M)^2]."""
        lin = self.n_h * self.g10 * y * y + self.n_s * self.g126 * f * f
        bx = sum(y ** (4 - m) * f ** m * self.box_m[m] for m in range(5))
        return lin, bx

    def table(self, y0, f0, g2_of, t0, t1, n):
        """(y10, f) on the 2n + 1 half-step nodes of [t0, t1] (RK4 on h/2), and where either passes sqrt(4 pi)."""
        k16 = 16 * math.pi ** 2
        hh = (t1 - t0) / (2 * n)
        ys = [(y0, f0)]
        y, f, t = y0, f0, t0

        def rhs(y_, f_, t_):
            a, b = self.beta(y_, f_, g2_of(t_))
            return a / k16, b / k16
        for _ in range(2 * n):
            if max(abs(y), abs(f)) > 1e3:                 # past a Landau pole: the rest is infinite
                ys.extend([(math.inf, math.inf)] * (2 * n + 1 - len(ys)))
                break
            k1 = rhs(y, f, t)
            k2 = rhs(y + hh / 2 * k1[0], f + hh / 2 * k1[1], t + hh / 2)
            k3 = rhs(y + hh / 2 * k2[0], f + hh / 2 * k2[1], t + hh / 2)
            k4 = rhs(y + hh * k3[0], f + hh * k3[1], t + hh)
            y += hh / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            f += hh / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            t += hh
            ys.append((y, f))
        return np.array(ys)
