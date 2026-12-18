"""One-loop self-energies of a general renormalizable theory at zero external momentum, MS-bar, Landau gauge, for the
one-loop matching of the light theory at M_I (theory/ps15_vacuum_matched.py).

SCALARS (Martin, Phys. Rev. D 70 (2004) 016005, hep-ph/0312092, eq. 3.1-3.8, xi = 0, delta_MSbar = 1):
    Pi_ij = 1/2 l^ijkk A_S(k) + 1/2 l^ikl l^jkl B_SS(k, l) + Re[y^KLi y_KLj] B_FF(K, L)
            + Re[y^KLi y^K'L'j M_KK' M_LL'] B_FbFb(K, L) + g^aik g^ajk B_SV(k, a) + 1/2 g^aaij A_V(a)
            + 1/2 g^abi g^abj B_VV(a, b),
    the pole condition s = m^2 + Pi(s)/(16 pi^2), s = -p^2; so the kinetic term is (1 - Pi'(0)/(16 pi^2)) (d R)^2 / 2.
FERMIONS (Martin, Phys. Rev. D 72 (2005) 096008, hep-ph/0509115, eq. 3.1-3.14):
    Sigma^J_I = y_IKi y^JKi B_FS(K, i) + g^aK_I g^aJ_K B_FV(K, a),
    Omega^IJ  = y^IKi y^JK'i m_KK' B_FbS(K, i) - g^aI_K g^aJ_K' m^KK' B_FbV(K, a),
    Pi^J_I    = Sigma^J_I m_J^2/s + m_II' Sigma^I'_J' m^JJ'/s + m_II' Omega^JI' + Omega_IJ' m^JJ',
    and the pole squared mass s = m_I^2 + Pi^I_I/(16 pi^2). At s -> 0, Sigma(s)/s -> Sigma'(0) (Sigma(0) = 0).
The basis functions at s = 0 (Q^2 = e^q, logarithms ln(x/Q^2)):
    A(x) = x (ln x - 1),   B(x, y) = -[(x ln x - y ln y)/(x - y) - 1],
    B'(x, y) = dB/ds = int_0^1 t (1 - t)/(t x + (1 - t) y) dt = [(x^2 - y^2)/2 - x y ln(x/y)]/(x - y)^3.
Landau gauge: L_x f(x) = [f(x) - f(0)]/x. A loop is 'hard' when one of its lines is heavier than `hard` (its other lines
then enter with their masses, whose effect is O(light/heavy)); with hard=None every loop is kept.

Couplings in the mass bases come from theory/martin_v2.py's Background and spectrum (the same conventions as its V2,
which reproduces Degrassi et al.'s SM potential).
"""
import math

import numpy as np

import martin_v2 as MV

ZERO_LINK = 1e-8        # a massless (unbroken) vector links only states of equal mass: smaller couplings are round-off
GL_T, GL_W = np.polynomial.legendre.leggauss(40)
GL_T, GL_W = 0.5 * (GL_T + 1), 0.5 * GL_W


def lg(x, q):
    return math.log(x) - q


def A(x, q=0.0):
    return 0.0 if x == 0 else x * (lg(abs(x), q) - 1)


def B0(x, y, q=0.0):
    """B(x, y) at s = 0 (x, y >= 0, not both zero)."""
    x, y = abs(x), abs(y)
    if x < y:
        x, y = y, x
    if y == 0:
        return -(lg(x, q) - 1)
    if x - y < 1e-6 * x:
        return -(lg(0.5 * (x + y), q))
    return -((x * lg(x, q) - y * lg(y, q)) / (x - y) - 1)


def B1(x, y):
    """dB/ds at s = 0."""
    x, y = abs(x), abs(y)
    if x < y:
        x, y = y, x
    if y == 0:
        return 1 / (2 * x)
    if x - y < 1e-2 * x:
        return float(np.sum(GL_W * GL_T * (1 - GL_T) / (GL_T * x + (1 - GL_T) * y)))
    return ((x * x - y * y) / 2 - x * y * math.log(x / y)) / (x - y) ** 3


# ---------------------------------------------------------------- the scalar loop functions at s = 0 and d/ds there
def bss(x, y, q):
    return -B0(x, y, q), -B1(x, y)


def bff(x, y, q):
    b, b1 = B0(x, y, q), B1(x, y)
    return (x + y) * b - A(x, q) - A(y, q), -b + (x + y) * b1


def bfbfb(x, y, q):
    return 2 * B0(x, y, q), 2 * B1(x, y)


def bsv(x, y, q):
    """B_SV(x = scalar, y = vector) and its s-derivative at s = 0 (Landau gauge)."""
    if y == 0:                                     # Martin eq. 3.11 at xi = 0
        if x == 0:
            raise ValueError("B_SV(0, 0): a soft loop")
        b, b1 = B0(0, x, q), B1(0, x)
        return 3 * x * b + 3 * A(x, q), 3 * b + 3 * x * b1 - 2
    b, b1 = B0(x, y, q), B1(x, y)
    if x == 0:
        bx0, bx01 = 0.0, 0.0                       # (x - s)^2 B(x, 0) at x = s = 0, and its derivative
    else:
        bx0, bx01 = B0(x, 0, q), B1(x, 0)
    val = (2 * x - y) * b + A(x, q) - 2 * A(y, q) + ((x + y) * A(y, q) - x * x * b + x * x * bx0) / y
    der = (2 * b + (2 * x - y) * b1
           + (-A(y, q) + 2 * x * b - x * x * b1 - (2 * x * bx0 - x * x * bx01)) / y)
    return val, der


def av(x, q):
    return 3 * A(x, q) + 2 * x


def bvv(x, y, q):
    """B_VV(x, y) and its s-derivative at s = 0 (Landau gauge, both vectors massive)."""
    if x == 0 or y == 0:
        raise ValueError("B_VV with a massless vector")
    b, b1 = B0(x, y, q), B1(x, y)
    G = x * A(y, q) + y * A(x, q) - (x * x + y * y) * b
    G0y = -y * y * B0(0, y, q)
    Gx0 = -x * x * B0(x, 0, q)
    val = -3.5 * b + 2 + 0.5 * b + 0.5 * b + 0.25 * (G - G0y - Gx0) / (x * y)
    dG = 2 * (x + y) * b - (x * x + y * y) * b1
    dG0y = 2 * y * B0(0, y, q) - y * y * B1(0, y)
    dGx0 = 2 * x * B0(x, 0, q) - x * x * B1(x, 0)
    der = -3.5 * b1 + 0.5 * b1 + 0.5 * b1 + 0.25 * (dG - dG0y - dGx0) / (x * y)
    return val, der


# ---------------------------------------------------------------- the fermion loop functions
def bfs_d(x, y, q):
    """d B_FS / ds at s = 0 (B_FS(0) = 0)."""
    return (-B0(x, y, q) + (y - x) * B1(x, y)) / 2


def bfbs(x, y, q):
    return -B0(x, y, q)


def bfv_d(x, v, q):
    """d B_FV / ds at s = 0 (Landau gauge, massive vector; B_FV(0) = 0)."""
    if v == 0:
        raise ValueError("B_FV with a massless vector")
    b, b1 = B0(x, v, q), B1(x, v)
    bx0 = B0(x, 0, q) if x != 0 else 0.0
    bx01 = B1(x, 0) if x != 0 else 0.0
    return (-b + (v - x) * b1 + 1
            + ((v + 2 * x) * b + (v * x - x * x) * b1 - A(v, q) - (2 * x * bx0 - x * x * bx01)) / (2 * v))


def bfbv(x, v, q):
    if v == 0:
        raise ValueError("B_FbV with a massless vector")
    return 3 * B0(x, v, q) - 2


# ---------------------------------------------------------------- couplings in the mass bases
class Couplings:
    """theory/martin_v2.py's Background in Martin's mass-basis couplings."""

    def __init__(self, bg, vzero=1e-11):
        sp = MV.spectrum(bg, vzero)
        self.bg, self.sp = bg, sp
        ns_, nv = sp["n_s"], sp["n_v"]
        self.ms, self.mv = sp["w_s"], sp["w_v"]
        self.l3 = np.einsum("pqr,ip,jq,kr->ijk", bg.l3, ns_, ns_, ns_, optimize=True)
        self.g3 = np.einsum("ab,bpq,ip,jq->aij", nv, bg.theta, ns_, ns_, optimize=True)          # g^aij
        tm = np.einsum("ab,bpq->apq", nv, bg.theta)
        tpm = nv @ np.einsum("aij,j->ai", bg.theta, bg.phi)
        gabi = np.einsum("apq,bp->abq", tm, tpm) + np.einsum("ap,bpq->abq", tpm, tm)
        self.gabi = np.einsum("abq,iq->abi", gabi, ns_)
        self.tn = np.einsum("apq,iq->api", tm, ns_)                                              # theta_a n_i
        self.fermions = bg.mf is not None
        if self.fermions:
            nf = sp["n_f"]
            self.mf, self.M = sp["w_f"], sp["M"]
            self.y = np.einsum("IK,JL,KLp,ip->IJi", nf.conj(), nf.conj(), bg.yf, ns_, optimize=True)
            self.gf = np.einsum("ab,IK,bKL,JL->aIJ", nv, nf, bg.tf, nf.conj(), optimize=True)    # g^aJ_I = gf[a, I, J]


def _hard(hard, *m):
    return hard is None or max(abs(v) for v in m) > hard


def scalar_pi(c, dirs, q=0.0, hard=None, deriv=False):
    """Pi_uv(s = 0) (deriv False) or Pi'_uv(0) (deriv True) for field-basis directions u, v (rows of dirs)."""
    ns_ = c.sp["n_s"]
    U = np.asarray(dirs, float) @ ns_.T                                                     # u in the mass basis
    n = len(U)
    out = np.zeros((n, n))
    k_ = 1 if deriv else 0
    ms, mv = c.ms, c.mv
    # 1/2 l^ijkk A(k): no s-dependence
    if not deriv:
        for i in range(n):
            for j in range(i, n):
                up, um = dirs[i] + dirs[j], dirs[i] - dirs[j]
                lp = c.bg.l4(up[:, None], ns_.T)[0]
                lm = c.bg.l4(um[:, None], ns_.T)[0]
                lijkk = (lp - lm) / 4
                v = 0.5 * sum(lijkk[k] * A(ms[k], q) for k in range(len(ms)) if _hard(hard, ms[k]))
                out[i, j] += v
                if j != i:
                    out[j, i] += v
    # 1/2 l^ikl l^jkl B_SS
    lu = np.einsum("ijk,ui->ujk", c.l3, U)
    for k in range(len(ms)):
        for l_ in range(len(ms)):
            w = lu[:, k, l_]
            if not np.any(w) or not _hard(hard, ms[k], ms[l_]):
                continue
            out += 0.5 * np.outer(w, w) * bss(ms[k], ms[l_], q)[k_]
    # vectors: g^aik g^ajk B_SV, 1/2 g^aaij A_V, 1/2 g^abi g^abj B_VV
    gu = np.einsum("aik,ui->uak", c.g3, U)
    for a in range(len(mv)):
        for k in range(len(ms)):
            w = gu[:, a, k]
            if np.max(np.abs(w)) < 1e-14 or not _hard(hard, ms[k], mv[a]):
                continue
            if mv[a] == 0 and ms[k] != 0 and np.max(np.abs(w)) < ZERO_LINK:
                continue
            out += np.outer(w, w) * bsv(ms[k], mv[a], q)[k_]
    if not deriv:
        tu = np.einsum("api,ui->uap", c.tn, U)                                             # theta_a u
        for a in range(len(mv)):
            if not _hard(hard, mv[a]) or mv[a] == 0:
                continue
            gaa = 2 * tu[:, a, :] @ tu[:, a, :].T
            out += 0.5 * gaa * av(mv[a], q)
    gb = np.einsum("abi,ui->uab", c.gabi, U)
    for a in range(len(mv)):
        for b in range(len(mv)):
            w = gb[:, a, b]
            if np.max(np.abs(w)) < 1e-14 or not _hard(hard, mv[a], mv[b]):
                continue
            if (mv[a] == 0 or mv[b] == 0) and np.max(np.abs(w)) < ZERO_LINK:
                continue
            out += 0.5 * np.outer(w, w) * bvv(mv[a], mv[b], q)[k_]
    if c.fermions:
        mf, y, M = c.mf, c.y, c.M
        yu = np.einsum("KLi,ui->uKL", y, U)
        mym = np.einsum("KA,uAB,LB->uKL", M.conj(), yu, M.conj())                                # (M* y_u M*^T)_KL
        for K in range(len(mf)):
            for L in range(len(mf)):
                if not _hard(hard, mf[K], mf[L]):
                    continue
                w = yu[:, K, L]
                if np.max(np.abs(w)) > 1e-14:
                    out += np.real(np.outer(w, w.conj())) * bff(mf[K], mf[L], q)[k_]
                w2 = mym[:, K, L]
                if np.max(np.abs(w2)) > 1e-14 or np.max(np.abs(w)) > 1e-14:
                    out += np.real(np.outer(w, w2)) * bfbfb(mf[K], mf[L], q)[k_]
    return 0.5 * (out + out.T)


def fermion_pi(c, states, q=0.0, hard=None):
    """Pi^J_I at s -> 0 for the fermion mass-basis states I, J in `states` (Sigma'(0) and Omega(0))."""
    mf, y, M, gf = c.mf, c.y, c.M, c.gf
    ms, mv = c.ms, c.mv
    nF = len(mf)
    sig = np.zeros((nF, nF), complex)                                                      # Sigma'^J_I as [I, J]
    om = np.zeros((nF, nF), complex)                                                       # Omega^IJ
    Mb = M.conj()
    for K in range(nF):
        for i in range(len(ms)):
            if not _hard(hard, mf[K], ms[i]):
                continue
            yk = y[:, K, i]
            if np.max(np.abs(yk)) < 1e-14:
                continue
            sig += np.outer(yk.conj(), yk) * bfs_d(mf[K], ms[i], q)
    for K in range(nF):
        for Kp in range(nF):
            if abs(Mb[K, Kp]) < 1e-14:
                continue
            for i in range(len(ms)):
                if not _hard(hard, mf[K], ms[i]):
                    continue
                om += np.outer(y[:, K, i], y[:, Kp, i]) * Mb[K, Kp] * bfbs(mf[K], ms[i], q)
    for a in range(len(mv)):
        g = gf[a]
        for K in range(nF):
            if not _hard(hard, mf[K], mv[a]):
                continue
            gmax = max(np.max(np.abs(g[:, K])), np.max(np.abs(g[K, :])))
            if gmax < 1e-14 or (mv[a] == 0 and gmax < ZERO_LINK):
                continue
            sig += np.outer(g[:, K], g[K, :]) * bfv_d(mf[K], mv[a], q)
            for Kp in range(nF):
                if abs(M[K, Kp]) < 1e-14:
                    continue
                om -= np.outer(g[K, :], g[Kp, :]) * M[K, Kp] * bfbv(mf[K], mv[a], q)
    m2 = mf
    pi = sig * m2[None, :] + Mb @ sig.T @ M.T + Mb @ om.T + om.conj() @ M.T
    idx = np.asarray(states)
    return pi[np.ix_(idx, idx)]
