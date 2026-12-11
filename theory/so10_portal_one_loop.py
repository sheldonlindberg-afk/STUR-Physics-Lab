"""The 126's and the 10's couplings to the 210: their loops in the 210's one-loop masses, and their part of the 210's
quartic beta functions.

Field content and potential (Part T10-T11 of unified/so10_ps15.py, PS+15's Peccei-Quinn charges of Part V2: the 16 has
charge 1, the 10 -2, the 126 +2, so H H, S S and their quartics with the 210 are forbidden). The 126 is the self-dual
part of a complex 5-form S_ijklm (126 complex fields), the 10 a complex vector H_i (10 complex fields), and at S = H = 0
their mass terms as functions of the 210 field phi are

    S^dag M_126(phi) S,   M_126 = mu_126^2 + [k_c cubic(phi) + k_D D(phi) + k_E E(phi) + k_F F(phi)] / 120 + k_n |phi|^2,
    H^dag M_10(phi) H,    M_10  = mu_10^2 + k_10 A(phi) / 6 + k_10n |phi|^2,
    mix (H_i S_ijklm phi_jklm + h.c.) / s0,

with T10's invariants (cubic = phi_ijkl S*_ijopq S_klopq, D = (phi phi)_kl,mn S*_klopq S_mnopq with (phi phi)_kl,mn =
phi_ijkl phi_ijmn, E = phi_ijkl phi_mnop S*_ijmnq S_klopq, F = A_lm S*_lopqr S_mopqr, A_lm = phi_ijkl phi_ijkm) and
T11's A_ij H*_i H_j. The couplings are T15h's, in its units: each divided by the largest coefficient it has on a 126
multiplet at the vacuum (T15h's `scale`), so k = 1 shifts some multiplet's m^2 by v^2; mix is normalized so that at the
vacuum the colour-triplet mixing entry is mix v^2 (T15h's mix10). mu_126^2 and mu_10^2 are fixed, as in T15h, by the
126's (10bar,1,3) and the 10's (1,2,2) being light (massless at M_GUT). T15h's tree masses do not depend on F, nor on the two universal couplings k_n, k_10n. F is in fact the 126's
universal coupling: on self-dual 5-forms A_lm S*_lopqr S_mopqr = (S2/10)-weighted |S|^2, i.e. F(phi)/120 = 2.4 |phi|^2
(checked in theory/so10_full_potential.py's invariant count), so k_F and k_n are one coupling (k_n = k_F).

The 126 and 10 mix (H with S*), so the field-dependent mass matrix is one Hermitian 136 x 136 matrix on (S, H*):

    M(phi) = [[M_126, mix X^dag], [mix X, M_10]],  each complex field two real ones: V_1 = 2/(64 pi^2) Tr f(M, 3/2).

A 210 multiplet's mass^2 gets, from these loops, 2/(64 pi^2) [d^2 Tr f/de^2 - d Tr f/dr] (theory/so10_210_one_loop.py:
v held at 1, the 210's mass term re-fixed). A universal coupling drops out of every multiplet but the radial (1,1,1),
whose direction is the vev's own (checked). The light states
(the 126's (10bar,1,3), the 10's doublet) are massless here: a pair of them is taken at the multiplet's momentum,
B0(m_e^2; 0, 0), as the 210's Goldstones are.

The beta functions: at S = H = 0, Machacek-Vaughn's 1/2 Tr V''^2 gains Tr_C M_126(phi)^2 + Tr_C M_10(phi)^2, whose
part quartic in phi is the portal quartics' square (the cubic and mix terms only renormalize the mass term). Projected
onto T9's Q_1..Q_4 / 576 (theory/so10_210_betas.py), it adds sum_kl P_a[k, l] k_k k_l to 16 pi^2 beta_a.
"""
import itertools
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import so10_210_betas as B  # noqa: E402
import so10_210_one_loop as L  # noqa: E402

U = L.U
FIVE = list(itertools.combinations(range(10), 5))
INV126 = ("cubic", "D", "E", "F")
QUART = ("D", "E", "F", "n", "10", "10n")          # the quartic portals (the beta functions' variables)
N126, N10 = 126, 10


def _sign(seq):
    return B._perm_sign(seq)


def five_forms():
    """E5[A]: the full antisymmetric 5-tensor of basis 5-form A (252 x 10^5)."""
    e = np.zeros((len(FIVE),) + (10,) * 5)
    for a, key in enumerate(FIVE):
        for p in itertools.permutations(range(5)):
            e[(a,) + tuple(key[q] for q in p)] = _sign(p)
    return e


def selfdual_basis():
    """The 126: u_A = (e_A + i sigma e_Ac)/sqrt2 over the 5-sets A that hold index 0 (unified/so10_ps15.py's _selfdual)."""
    idx = {a: n for n, a in enumerate(FIVE)}
    cols = []
    for a in FIVE:
        if 0 not in a:
            continue
        comp = tuple(x for x in range(10) if x not in a)
        u = np.zeros(len(FIVE), dtype=complex)
        u[idx[a]] = 1 / math.sqrt(2)
        u[idx[comp]] = 1j * U._signed(a + comp) / math.sqrt(2)
        cols.append(u)
    return np.array(cols).T


class Portal:
    """The 126's and the 10's field-dependent masses at the Pati-Salam vacuum, along the 210's multiplet directions."""

    def __init__(self, ol):
        self.ol = ol
        self.e5 = five_forms()
        self.flat = self.e5.reshape(len(FIVE), -1)
        self.u = selfdual_basis()
        c126 = U.so10_126_coefficients()["coefficients"]
        self.c126 = c126
        self.scale = {k: max(abs(c126[r][k]) for r in c126) for k in INV126}
        self.light = "(10bar,1,3)"
        # the mixing's normalization: the colour-triplet entry at the vacuum
        x0 = self.mix_raw(self.ol.phi0)
        sv = np.linalg.svd(x0, compute_uv=False)
        self.s0 = float(sv.max())
        self.mix_sv = sv / self.s0
        # per direction (and r): the unit-coupling pieces (M0, A, B) of each coupling on the 136 x 136 matrix
        self.dir = {nm: self._pieces(self.ol.phi0, e) for nm, e in self.ol.dirs.items()}

    # --- the invariants as matrices at a 210 field phi (canonical components)
    def tensor(self, phi):
        return np.asarray(np.einsum("a,aijkl->ijkl", phi, np.asarray(B.E)))

    def mats126(self, phi):
        """cubic, D, E, F as Hermitian 126 x 126 matrices on the self-dual basis, divided by the norm (120)."""
        f = self.tensor(phi)
        f2 = f.reshape(100, 100)
        s = self.e5.reshape(len(FIVE), 100, 1000)
        out = {}
        out["cubic"] = np.matmul(f2, s)
        out["D"] = np.matmul(f2.T @ f2, s)
        a = f.reshape(10, 1000) @ f.reshape(10, 1000).T
        out["F"] = np.matmul(a, self.e5.reshape(len(FIVE), 10, 10000))
        s4 = self.e5.reshape(len(FIVE), 100, 100, 10)
        t = np.einsum("mo,bkoq->bkmq", f2, s4, optimize=True)
        out["E"] = np.einsum("ik,bkmq->bimq", f2, t, optimize=True)
        res = {}
        for k, v in out.items():
            m = self.flat @ v.reshape(len(FIVE), -1).T / 120
            res[k] = self.u.conj().T @ m @ self.u
        return res

    def mat10(self, phi):
        f = self.tensor(phi)
        return f.reshape(10, 1000) @ f.reshape(10, 1000).T / 6

    def mix_raw(self, phi):
        """X[i, u] = H_i S_ijklm phi_jklm on the self-dual basis (10 x 126)."""
        f = self.tensor(phi)
        x = np.einsum("aijklm,jklm->ai", self.e5, f, optimize=True)      # [A, i]
        return (self.u.T @ x).T                                          # holomorphic in S: u, not u*

    def _embed(self, m126=None, m10=None, x=None):
        z = np.zeros((N126 + N10, N126 + N10), dtype=complex)
        if m126 is not None:
            z[:N126, :N126] = m126
        if m10 is not None:
            z[N126:, N126:] = m10
        if x is not None:
            z[N126:, :N126] = x
            z[:N126, N126:] = x.conj().T
        return z

    def _pieces(self, p0, e):
        """{coupling: (M0, A, B)} with M(p0 + t e) = M0 + t A + t^2/2 B per unit coupling (e = None: M0 only)."""
        m0 = self.mats126(p0)
        h0 = self.mat10(p0)
        x0 = self.mix_raw(p0) / self.s0
        out = {}
        me, mp = self.mats126(e), self.mats126(p0 + e)
        he, hp = self.mat10(e), self.mat10(p0 + e)
        out["cubic"] = (self._embed(m126=m0["cubic"]), self._embed(m126=me["cubic"]), 0 * self._embed())
        for k in ("D", "E", "F"):
            out[k] = (self._embed(m126=m0[k]), self._embed(m126=mp[k] - m0[k] - me[k]), self._embed(m126=2 * me[k]))
        out["10"] = (self._embed(m10=h0), self._embed(m10=hp - h0 - he), self._embed(m10=2 * he))
        out["mix"] = (self._embed(x=x0), self._embed(x=self.mix_raw(e) / self.s0), 0 * self._embed())
        return out

    # --- a point
    def couplings(self, k126, k10, mix, k_f):
        """The unit-coupling weights (T15h's normalization) and the mass terms that keep (10bar,1,3) and (1,2,2) light."""
        w = {k: k126.get(k, 0.0) / self.scale[k] for k in ("cubic", "D", "E")}
        w["F"] = k_f / self.scale["F"]
        w["10"], w["mix"] = k10, mix
        mu126 = -sum(w[k] * self.c126[self.light][k] for k in INV126)
        mu10 = -k10                       # A/6 is 1 on the SO(4) indices: the doublet massless
        return w, mu126, mu10

    def matrix(self, w, mu126, mu10, which):
        """M0, A, B along `which` (a direction name or "r")."""
        pcs = self.dir[which]
        const = self._embed(m126=mu126 * np.eye(N126), m10=mu10 * np.eye(N10))
        m0 = const + sum(w[k] * pcs[k][0] for k in pcs)
        a = sum(w[k] * pcs[k][1] for k in pcs)
        b = sum(w[k] * pcs[k][2] for k in pcs)
        return m0, a, b

    def shifts(self, k126, k10, mix, k_f, m_tree, universal=(0.0, 0.0)):
        """Per 210 multiplet: the 126 + 10 loops' part of the one-loop m^2 (v^2 units). m_tree: the 210's tree m^2 per
        multiplet (the light pairs' momentum). universal: (k_n, k_10n), the |phi|^2 S^dag S and |phi|^2 H^dag H couplings."""
        w, mu126, mu10 = self.couplings(k126, k10, mix, k_f)
        kn, k10n = universal
        uni0 = self._embed(m126=kn * np.eye(N126), m10=k10n * np.eye(N10))
        m0, a_r, _ = self.matrix(w, mu126, mu10, "r")    # (k_n |phi|^2 at the vacuum is in the mass terms)
        a_r = a_r + 2 * uni0                      # |phi|^2 = 1 + 2 t + t^2 along r
        x, v = np.linalg.eigh(m0)
        scale = max(np.max(np.abs(x)), 1e-300)
        light = np.abs(x) <= 1e-9 * scale
        mu2 = self.ol.mu2
        d1r = d1_trace_c(x, v, a_r, L.C_SCALAR, mu2)
        k = 2 / (64 * math.pi ** 2)
        out = {}
        for nm in self.ol.dirs:
            if nm == "r":
                continue
            _, a_e, b_e = self.matrix(w, mu126, mu10, nm)
            e = self.ol.dirs[nm]
            a_e = a_e + 2 * float(self.ol.phi0 @ e) * uni0      # |phi0 + t e|^2 = 1 + 2 t phi0.e + t^2 e.e
            b_e = b_e + 2 * float(e @ e) * uni0
            gdd = 2 * math.log(max(abs(m_tree.get(nm, 0.0)), 1e-12) / mu2) - 4
            out[nm] = k * (d2_trace_c(x, v, a_e, b_e, L.C_SCALAR, mu2, light, gdd) - d1r)
        return out, x, light

    def tree_spectrum(self, k126, k10, mix, k_f):
        w, mu126, mu10 = self.couplings(k126, k10, mix, k_f)
        m0, _, _ = self.matrix(w, mu126, mu10, "r")
        return np.linalg.eigvalsh(m0)


def d2_trace_c(x, v, a_mat, b_mat, c, mu2, light=None, light_dd=0.0):
    """L.d2_trace for a Hermitian matrix line M + t A + t^2/2 B (eigenvectors v, complex)."""
    a = v.conj().T @ a_mat @ v
    b = v.conj().T @ b_mat @ v
    f1 = L._f1(x, c, mu2)
    scale = max(np.max(np.abs(x)), 1e-300)
    dx = x[:, None] - x[None, :]
    near = np.abs(dx) <= L.DEGEN * scale
    with np.errstate(divide="ignore", invalid="ignore"):
        dd = np.where(near, L._f2((x[:, None] + x[None, :]) / 2, c, mu2, L.DEGEN * scale), (f1[:, None] - f1[None, :]) / dx)
    if light is not None:
        dd = np.where(light[:, None] & light[None, :], light_dd, dd)
    return float(np.sum(f1 * np.real(np.diag(b))) + np.sum(dd * np.abs(a) ** 2))


def d1_trace_c(x, v, a_mat, c, mu2):
    return float(np.sum(L._f1(x, c, mu2) * np.real(np.diag(v.conj().T @ a_mat @ v))))


def trace_f_c(m, c, mu2):
    x = np.linalg.eigvalsh(m)
    ax = np.maximum(np.abs(x), 1e-300)
    return float(np.sum(np.where(np.abs(x) > 0, x * x * (np.log(ax / mu2) - c), 0.0)))


def fd_check(pt, k126, k10, mix, k_f, nm="(15,1,1)", h=1e-3):
    """The complex divided-difference second derivative against a finite difference along the exact matrix line, away
    from the light states' logarithm (their mass terms moved off zero by 0.05 v^2)."""
    w, mu126, mu10 = pt.couplings(k126, k10, mix, k_f)
    m0, a, b = pt.matrix(w, mu126 + 0.05, mu10 - 0.05, nm)
    x, v = np.linalg.eigh(m0)
    an = d2_trace_c(x, v, a, b, L.C_SCALAR, pt.ol.mu2)
    fd = (trace_f_c(m0 + h * a + h * h / 2 * b, L.C_SCALAR, pt.ol.mu2) - 2 * trace_f_c(m0, L.C_SCALAR, pt.ol.mu2)
          + trace_f_c(m0 - h * a + h * h / 2 * b, L.C_SCALAR, pt.ol.mu2)) / h ** 2
    return an, fd


def beta_portal(pt, n_pts=12, seed=20261208):
    """P[a][(k, l)], k <= l over QUART: 16 pi^2 beta_a gains sum P[a][(k,l)] w_k w_l (w in the units of `couplings`;
    k_n, k_10n multiply |phi|^2), from Tr_C M_126(phi)^2 + Tr_C M_10(phi)^2 projected onto Q_a/576. Returns P and the
    projection's relative residual."""
    rng = np.random.default_rng(seed)
    rows, vals = [], {kl: [] for kl in itertools.combinations_with_replacement(QUART, 2)}
    for _ in range(n_pts):
        phi = rng.normal(size=len(B.KEYS))
        inv = B.invariants(phi)
        rows.append([float(inv[q]) / 576 for q in ("Q1", "Q2", "Q3", "Q4")])
        m = pt.mats126(phi)
        r2 = float(phi @ phi)
        h = pt.mat10(phi)
        q = {"D": m["D"] / pt.scale["D"], "E": m["E"] / pt.scale["E"], "F": m["F"] / pt.scale["F"],
             "n": r2 * np.eye(N126)}
        q10 = {"10": h, "10n": r2 * np.eye(N10)}
        for k, l in vals:
            if k in q and l in q:
                t = np.trace(q[k] @ q[l]).real
            elif k in q10 and l in q10:
                t = np.trace(q10[k] @ q10[l]).real
            else:
                t = 0.0
            vals[(k, l)].append(t * (1 if k == l else 2))
    a = np.array(rows)
    p, res = {}, 0.0
    for kl, y in vals.items():
        y = np.array(y)
        coef, *_ = np.linalg.lstsq(a, y, rcond=None)
        if np.max(np.abs(y)) > 0:
            res = max(res, float(np.max(np.abs(a @ coef - y)) / np.max(np.abs(y))))
        p[kl] = coef
    return p, res
