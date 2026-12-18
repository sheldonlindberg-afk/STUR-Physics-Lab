"""The two-loop effective potential of a general renormalizable theory (Martin, Phys. Rev. D 65 (2002) 116003,
hep-ph/0111209), MS-bar scheme, Landau gauge, for theory/ps15_vacuum_two_loop.py.

V = V0 + V1/(16 pi^2) + V2/(16 pi^2)^2 with, in the squared-mass eigenstate bases of real scalars R_i, Weyl fermions
psi_I and real vectors A_a (Martin's eqs. 2.1-2.13, 3.1-3.5, 4.1-4.27):
    V1 = sum_i F(m_i^2, 3/2) - 2 sum_I F(m_I^2, 3/2) + 3 sum_a F(m_a^2, 5/6),     F(x, c) = x^2 (ln x/Q^2 - c)/4,
    V2 = 1/12 (l^ijk)^2 f_SSS + 1/8 l^iijj f_SS + 1/2 |y^IJk|^2 f_FFS + [1/4 y^IJk y^I'J'k M*_II' M*_JJ' f_FFbS + c.c.]
       + 1/4 (g^aij)^2 f_SSV + 1/4 g^aaii f_VS + 1/4 (g^abi)^2 f_VVS + 1/2 |g^aJ_I|^2 f_FFV
       + 1/2 g^aJ_I g^aJ'_I' M^II' M*_JJ' f_FFbV + 1/12 (g^abc)^2 f_gauge.
The loop functions are Martin's (his eq. 4.12-4.22, with the massless-vector limits of eqs. 4.23-4.28), built from
J(x) = x (ln x - 1), Jhat(x, y) = J(x) J(y) and Ihat(x, y, z) (Ford, Jack and Jones; Davydychev and Tausk's dilogarithm
form of xi). Logarithms are ln(x/Q^2); the caller works in units with Q = 1 and passes Q^2 as lnq2 = ln Q^2 otherwise.

A theory is given at one background field by its field-basis data (Background below): the scalar mass matrix, the
scalar cubic couplings l^pqr, the quartic couplings as a callable (u, v) -> l(u, u, v, v) on direction vectors, the real
antisymmetric scalar generators theta_A (couplings included), the structure constants c_ABC of [theta_A, theta_B] =
c_ABC theta_C, the Weyl fermions' symmetric mass matrix m^IJ, its derivative Y^IJp (Yukawas), and their Hermitian
generators T_A (couplings included). Negative squared masses (tachyonic directions off a minimum) enter by the
continuation x + i0 of every logarithm and dilogarithm; the potential is the real part (V1's terms are then x^2 (ln|x| - c)/4).
"""
import math

import numpy as np
import mpmath as mp
from scipy.special import spence

PI2 = math.pi ** 2


def li2(z):
    """Li2 for complex z (scipy: spence(w) = Li2(1 - w))."""
    return spence(1 - np.asarray(z, complex))


def lnb(x, lnq2=0.0):
    """ln(x/Q^2) continued to x < 0 as ln(x + i0) (complex); 0 at x = 0 (where it is multiplied by x)."""
    x = np.asarray(x)
    xc = np.where(x != 0, x, 1.0).astype(complex)
    return np.where(x != 0, np.log(xc) - lnq2, 0.0)


def J(x, lnq2=0.0):
    x = np.asarray(x)
    return np.where(x != 0, x * (lnb(x, lnq2) - 1), 0.0)


def Jh(x, y, lnq2=0.0):
    return J(x, lnq2) * J(y, lnq2)


def _i0xy(x, y, lnq2):
    """Ihat(0, x, y) for |x| > |y| > 0 (Martin eq. 2.25)."""
    x, y = x + 0j, y + 0j
    lx, ly = np.log(x) - lnq2, np.log(y) - lnq2
    d = x - y
    return (d * (li2(y / x) - np.log(x / y) * (np.log(d) - lnq2) + 0.5 * lx ** 2 - PI2 / 6)
            - 2.5 * (x + y) + 2 * x * lx + 2 * y * ly - x * lx * ly)


def Ih(x, y, z, lnq2=0.0, tie=1e-12):
    """Martin's Ihat(x, y, z), symmetric in its arguments; a negative argument by its continuation x + i0 (complex
    result: the potential keeps its real part)."""
    x, y, z = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float), np.asarray(z, float))
    st = np.stack([x, y, z])
    o = np.argsort(np.abs(st), axis=0)
    s = np.take_along_axis(st, o, axis=0)
    a, b, c = s[0], s[1], s[2]                                 # |a| <= |b| <= |c|
    out = np.zeros(a.shape, complex)
    scale = np.where(c != 0, np.abs(c), 1.0)
    za, zb = np.abs(a) <= tie * scale, np.abs(b) <= tie * scale
    lc = lnb(c, lnq2)
    m = za & zb & (c != 0)                                     # (0, 0, c)
    out = np.where(m, -0.5 * c * lc ** 2 + 2 * c * lc - 2.5 * c - PI2 / 6 * c, out)
    m2 = za & ~zb                                              # (0, b, c), b = c and b != c
    eq = m2 & (np.abs(c - b) <= tie * scale)
    out = np.where(eq, -c * lc ** 2 + 4 * c * lc - 5 * c, out)
    ne = m2 & ~eq
    if ne.any():
        out[ne] = _i0xy(c[ne], b[ne], lnq2)
    g = ~za                                                    # general: Davydychev-Tausk's xi (Martin eq. 2.20)
    if g.any():
        A, B, C = a[g] + 0j, b[g] + 0j, c[g] + 0j
        R = np.sqrt(A * A + B * B + C * C - 2 * A * B - 2 * A * C - 2 * B * C)
        u = 2 * A / (C + A - B + R)                            # = (C + A - B - R)/(2C), without its cancellation
        v = 2 * B / (C + B - A + R)
        xi = R * (2 * np.log(u) * np.log(v) - np.log(A / C) * np.log(B / C) - 2 * li2(u) - 2 * li2(v) + PI2 / 3)
        la, lb_, lc_ = np.log(A) - lnq2, np.log(B) - lnq2, np.log(C) - lnq2
        out[g] = (0.5 * (A - B - C) * lb_ * lc_ + 0.5 * (B - A - C) * la * lc_ + 0.5 * (C - A - B) * la * lb_
                  + 2 * A * la + 2 * B * lb_ + 2 * C * lc_ - 2.5 * (A + B + C) - 0.5 * xi)
    return out


# ------------------------------------------------------------------ Martin's loop functions (eqs. 4.12-4.28)
def f_sss(x, y, z, q=0.0):
    return -Ih(x, y, z, q)


def f_ss(x, y, q=0.0):
    return Jh(x, y, q)


def f_ffs(x, y, z, q=0.0):
    return Jh(x, y, q) - Jh(x, z, q) - Jh(y, z, q) + (x + y - z) * Ih(x, y, z, q)


def f_ffbs(x, y, z, q=0.0):
    return 2 * Ih(x, y, z, q)


# The functions with a vector's squared mass in a denominator lose digits when that vector is light beside heavy states
# (f_VVS divides by 4xy: at x, y ~ 1e-6 of the heaviest mass, about twelve digits). Their bodies are written once, on a
# backend B (B.I = Ihat, B.J, B.Jh), and evaluated in double precision, or with mpmath (MP_DPS digits) for the triples whose
# lightest massive vector is below COND times the heaviest argument (_mp_fix).
class _NP:
    def __init__(self, q):
        self.I = lambda x, y, z: Ih(x, y, z, q)
        self.J = lambda x: J(x, q)
        self.Jh = lambda x, y: Jh(x, y, q)


def _ssv_gen(B, x, y, z):
    return ((-x * x - y * y - z * z + 2 * x * y + 2 * x * z + 2 * y * z) * B.I(x, y, z)
            + (x - y) ** 2 * B.I(0 * x, x, y) + (y - x - z) * B.Jh(x, z) + (x - y - z) * B.Jh(y, z)
            + z * B.Jh(x, y)) / z + 2 * (x + y - z / 3) * B.J(z)


def _vvs_gen(B, x, y, z):
    o = 0 * z
    return ((-x * x - y * y - z * z - 10 * x * y + 2 * x * z + 2 * y * z) * B.I(x, y, z)
            + (x - z) ** 2 * B.I(o, x, z) + (y - z) ** 2 * B.I(o, y, z) - z * z * B.I(o, o, z)
            + (z - x - y) * B.Jh(x, y) + y * B.Jh(x, z) + x * B.Jh(y, z)) / (4 * x * y) \
        + 0.5 * B.J(x) + 0.5 * B.J(y) + 2 * B.J(z) - x - y - z


def _vvs_one(B, x, z):                                          # f_VVS(x, 0, z)
    o = 0 * z
    return (-0.75 * x - 0.5 * z - 0.75 * z / x * B.I(o, o, z) + (0.75 * z / x - 2.25) * B.I(o, x, z)
            + 0.75 / x * B.Jh(x, z) + 2 * B.J(z))


def _ffv_gen(B, x, y, z):
    return ((x * x + y * y - 2 * z * z - 2 * x * y + x * z + y * z) * B.I(x, y, z) - (x - y) ** 2 * B.I(0 * x, x, y)
            + (x - y - 2 * z) * B.Jh(x, z) + (y - x - 2 * z) * B.Jh(y, z) + 2 * z * B.Jh(x, y)) / z \
        + 2 * (-x - y + z / 3) * B.J(z) - 2 * x * B.J(x) - 2 * y * B.J(y) + (x + y) ** 2 - z * z


def _fg_term(B, x, y, z):
    o = 0 * x
    return ((-x ** 4 - 8 * x ** 3 * y - 8 * x ** 3 * z + 32 * x * x * y * z + 18 * y * y * z * z) * B.I(x, y, z)
            + (y - z) ** 2 * (y * y + 10 * y * z + z * z) * B.I(o, y, z) + x * x * (2 * y * z - x * x) * B.I(o, o, x)
            + (x * x - 9 * y * y - 9 * z * z + 9 * x * y + 9 * x * z + 14 * y * z) * x * B.Jh(y, z)
            + 4 * x ** 3 * y * z + 48 * x * y * y * z * z + (22 * y + 22 * z - 16 * x / 3) * x * y * z * B.J(x)) / (4 * x * y * z)


def _fg_three(B, x, y, z):
    return _fg_term(B, x, y, z) + _fg_term(B, y, x, z) + _fg_term(B, z, y, x)


def _fg_one(B, a, b):                                           # f_gauge(a, b, 0)
    o = 0 * a
    return ((43 * a * a * b + 43 * a * b * b - 7 * a ** 3 - 7 * b ** 3) * B.I(o, a, b)
            + (2 * b + 7 * a) * a * a * B.I(o, o, a) + (2 * a + 7 * b) * b * b * B.I(o, o, b)
            + (34 * a * b - 7 * a * a - 7 * b * b) * B.Jh(a, b)) / (4 * a * b) \
        + 4 * a * a + 4 * b * b + 17.5 * a * b - 19 / 3 * (a * B.J(a) + b * B.J(b)) + 5 * (b * B.J(a) + a * B.J(b))


# ------------------------------------------------------------------ the same at extended precision
MP_DPS = 50
COND = 1e-6


class _MP:
    def __init__(self, q, tie=1e-12):
        self.q, self.tie = mp.mpf(q), tie

    def J(self, x):
        return mp.mpf(0) if x == 0 else x * (mp.log(mp.mpc(x)) - self.q - 1)

    def Jh(self, x, y):
        return self.J(x) * self.J(y)

    def I(self, x, y, z):
        a, b, c = sorted((mp.mpf(x), mp.mpf(y), mp.mpf(z)), key=abs)
        q, tie = self.q, self.tie
        if c == 0:
            return mp.mpf(0)
        ln = lambda w: mp.log(mp.mpc(w)) - q
        lc = ln(c)
        za, zb = abs(a) <= tie * abs(c), abs(b) <= tie * abs(c)
        if za and zb:
            return -c * lc ** 2 / 2 + 2 * c * lc - mp.mpf(5) / 2 * c - mp.pi ** 2 / 6 * c
        if za:
            if abs(c - b) <= tie * abs(c):
                return -c * lc ** 2 + 4 * c * lc - 5 * c
            x_, y_ = mp.mpc(c), mp.mpc(b)
            lx, ly = ln(x_), ln(y_)
            d = x_ - y_
            return (d * (mp.polylog(2, y_ / x_) - mp.log(x_ / y_) * ln(d) + lx ** 2 / 2 - mp.pi ** 2 / 6)
                    - mp.mpf(5) / 2 * (x_ + y_) + 2 * x_ * lx + 2 * y_ * ly - x_ * lx * ly)
        A, B, C = mp.mpc(a), mp.mpc(b), mp.mpc(c)
        R = mp.sqrt(A * A + B * B + C * C - 2 * A * B - 2 * A * C - 2 * B * C)
        u = 2 * A / (C + A - B + R)
        v = 2 * B / (C + B - A + R)
        xi = R * (2 * mp.log(u) * mp.log(v) - mp.log(A / C) * mp.log(B / C) - 2 * mp.polylog(2, u) - 2 * mp.polylog(2, v)
                  + mp.pi ** 2 / 3)
        la, lb, lc_ = mp.log(A) - q, mp.log(B) - q, mp.log(C) - q
        return ((A - B - C) * lb * lc_ / 2 + (B - A - C) * la * lc_ / 2 + (C - A - B) * la * lb / 2
                + 2 * A * la + 2 * B * lb + 2 * C * lc_ - mp.mpf(5) / 2 * (A + B + C) - xi / 2)


def _mp_fix(vals, ill, fn, q, *args):
    """vals with the entries marked ill recomputed by fn on the mpmath backend."""
    if not np.any(ill):
        return vals
    out = np.array(vals, complex)
    with mp.workdps(MP_DPS):
        B = _MP(q)
        for i in np.flatnonzero(ill):
            out[i] = complex(fn(B, *(mp.mpf(float(a_[i])) for a_ in args)))
    return out


def _light(v, zero, *others):
    """A massive vector light beside the heaviest argument (the triples _mp_fix recomputes)."""
    top = np.maximum.reduce([np.abs(np.asarray(o_, float)) for o_ in others] + [np.asarray(v, float)])
    return (~zero) & (v > 0) & (v < COND * top)


# ------------------------------------------------------------------ Martin's vector functions
def f_ssv(x, y, z, q=0.0, zero=None):
    """z the vector's squared mass; z = 0 by its limit (eq. 4.23)."""
    zero = (z == 0) if zero is None else zero
    zs = np.where(zero, 1.0, z)
    gen = _mp_fix(_ssv_gen(_NP(q), x, y, zs), _light(z, zero, x, y), _ssv_gen, q, x, y, zs)
    lim = (x + y) ** 2 + 3 * (x + y) * Ih(x, y, 0 * x, q) + 3 * Jh(x, y, q) - 2 * x * J(x, q) - 2 * y * J(y, q)
    return np.where(zero, lim, gen)


def f_vs(x, y, q=0.0):
    return 3 * Jh(x, y, q) + 2 * x * J(y, q)


def f_vvs(x, y, z, q=0.0, zx=None, zy=None):
    """x, y the vectors' squared masses (either may vanish: eqs. 4.24, 4.25), z the scalar's."""
    zx = (x == 0) if zx is None else zx
    zy = (y == 0) if zy is None else zy
    xs, ys = np.where(zx, 1.0, x), np.where(zy, 1.0, y)
    B = _NP(q)
    gen = _vvs_gen(B, xs, ys, z)
    gen = _mp_fix(gen, ~zx & ~zy & (_light(x, zx, y, z) | _light(y, zy, x, z)), _vvs_gen, q, xs, ys, z)
    one_x = _mp_fix(_vvs_one(B, xs, z), _light(x, zx, z), _vvs_one, q, xs, z)
    one_y = _mp_fix(_vvs_one(B, ys, z), _light(y, zy, z), _vvs_one, q, ys, z)
    both = -3 * Ih(0 * z, 0 * z, z, q) + 3.5 * J(z, q) - 1.25 * z
    return np.where(zx & zy, both, np.where(zy, one_x, np.where(zx, one_y, gen)))


def f_ffv(x, y, z, q=0.0, zero=None):
    zero = (z == 0) if zero is None else zero
    zs = np.where(zero, 1.0, z)
    gen = _mp_fix(_ffv_gen(_NP(q), x, y, zs), _light(z, zero, x, y), _ffv_gen, q, x, y, zs)
    return np.where(zero, 0.0, gen)


def f_ffbv(x, y, z, q=0.0):
    return 6 * Ih(x, y, z, q) + 2 * (x + y + z) - 4 * J(x, q) - 4 * J(y, q)


def f_gauge(x, y, z, q=0.0, zeros=None):
    """Symmetric in x, y, z; zeros (bool arrays) mark massless vectors (eqs. 4.27, 4.28)."""
    x, y, z = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float), np.asarray(z, float))
    if zeros is None:
        zeros = (x == 0, y == 0, z == 0)
    zx, zy, zz = (np.broadcast_to(z_, x.shape) for z_ in zeros)
    nz = zx.astype(int) + zy.astype(int) + zz.astype(int)
    out = np.zeros(x.shape, complex)
    B = _NP(q)
    m0 = nz == 0
    if m0.any():
        X, Y, Z = x[m0], y[m0], z[m0]
        f0 = np.zeros(X.shape, bool)
        ill = _light(X, f0, Y, Z) | _light(Y, f0, X, Z) | _light(Z, f0, X, Y)
        out[m0] = _mp_fix(_fg_three(B, X, Y, Z), ill, _fg_three, q, X, Y, Z)
    srt = np.sort(np.stack([x, y, z]), axis=0)                  # massless entries are exactly 0: the smallest
    m1 = nz == 1
    if m1.any():                                                 # f_gauge(a, b, 0): the two massive ones
        a, b = srt[2][m1], srt[1][m1]
        out[m1] = _mp_fix(_fg_one(B, a, b), _light(b, np.zeros(b.shape, bool), a), _fg_one, q, a, b)
    m2 = nz == 2
    if m2.any():                                                 # f_gauge(a, 0, 0)
        a = srt[2][m2]
        out[m2] = 13 * a * Ih(0 * a, 0 * a, a, q) - 59 / 6 * a * J(a, q) + 23 / 4 * a * a
    return out


# ------------------------------------------------------------------ one loop
def F1(x, c, q=0.0):
    """x^2 (ln|x|/Q^2 - c)/4: the real part where x < 0."""
    ax = np.abs(x)
    with np.errstate(divide="ignore", invalid="ignore"):
        lg = np.where(ax > 0, np.log(np.where(ax > 0, ax, 1.0)) - q, 0.0)
    return x * x * (lg - c) / 4


class Background:
    """Field-basis data at one background field (see the module docstring).
    ms2     (ns, ns) real symmetric scalar mass matrix
    l3      (ns, ns, ns) cubic couplings l^pqr = d^3 V0
    l4      callable (U, W) -> array l(u_i, u_i, w_j, w_j) for the columns u_i of U and w_j of W (shape (len_i, len_j))
    theta   (nv, ns, ns) real antisymmetric generators, couplings included: D R = d R - A_A theta_A R
    cabc    (nv, nv, nv) [theta_A, theta_B] = c_ABC theta_C
    phi     (ns,) the background (for the vector masses (theta_A phi).(theta_B phi))
    mf      (nf, nf) complex symmetric Weyl mass matrix m^IJ, or None
    yf      (nf, nf, ns) its derivative Y^IJp = d m^IJ / d R_p
    tf      (nv, nf, nf) Hermitian generators on the Weyl fermions, couplings included
    """

    def __init__(self, ms2, l3, l4, theta, cabc, phi, mf=None, yf=None, tf=None):
        self.ms2, self.l3, self.l4, self.theta, self.cabc, self.phi = ms2, l3, l4, theta, cabc, phi
        self.mf, self.yf, self.tf = mf, yf, tf


def _eig_real(m):
    w, v = np.linalg.eigh(0.5 * (m + m.T))
    return w, v.T                                              # rows: eigenvectors (Martin's N)


def spectrum(bg, vzero=1e-11):
    """Masses and rotations: scalars (w_s, N_s), vectors (w_v, N_v, massless mask), fermions (w_f, N_f, M)."""
    w_s, n_s = _eig_real(bg.ms2)
    tp = np.einsum("aij,j->ai", bg.theta, bg.phi)
    mv2 = tp @ tp.T
    w_v, n_v = _eig_real(mv2)
    scale = max(np.abs(w_v).max(), np.abs(w_s).max(), 1e-300)
    zv = w_v <= vzero * scale
    w_v = np.where(zv, 0.0, w_v)
    out = {"w_s": w_s, "n_s": n_s, "w_v": w_v, "n_v": n_v, "zv": zv, "mv2": mv2}
    if bg.mf is not None:
        m2f = bg.mf.conj().T @ bg.mf                           # m^2_IJ = m*_IK m^KJ
        w_f, v = np.linalg.eigh(0.5 * (m2f + m2f.conj().T))
        n_f = v.conj().T                                       # Martin's N m2 N^dag = diag (m2 = m^dag m): N = V^dag
        w_f = np.clip(w_f, 0.0, None)
        M = n_f.conj() @ bg.mf @ n_f.conj().T                  # M^IJ = N*_IK m^KL N*_JL
        out.update({"w_f": w_f, "n_f": n_f, "M": M})
    return out


def v1(bg, sp=None, q=0.0):
    sp = sp or spectrum(bg)
    v = np.sum(F1(sp["w_s"], 1.5, q)) + 3 * np.sum(F1(sp["w_v"], 5 / 6, q))
    if bg.mf is not None:
        v -= 2 * np.sum(F1(sp["w_f"], 1.5, q))
    return float(v)


def _classes(w, rel=1e-9, floor=1e-15):
    """Group equal squared masses: (class index per state, the class values). Equal: within rel of each other (relative to
    the larger), or both below floor times the largest (zeros)."""
    order = np.argsort(w)
    idx = np.empty(len(w), int)
    vals = []
    scale = max(np.abs(w).max(), 1e-300)
    for k, i in enumerate(order):
        if not vals or abs(w[i] - vals[-1]) > max(rel * max(abs(w[i]), abs(vals[-1])), floor * scale):
            vals.append(w[i])
        idx[i] = len(vals) - 1
    return idx, np.array(vals)


def _bin(weights, idxs, ns):
    """Sum an array over states into mass-class bins: weights has one axis per index array in idxs."""
    flat = np.zeros(weights.shape, int)
    mult = 1
    for ax in reversed(range(len(idxs))):
        shape = [1] * weights.ndim
        shape[ax] = -1
        flat = flat + idxs[ax].reshape(shape) * mult
        mult *= ns[ax]
    return np.bincount(flat.ravel(), weights=weights.ravel(), minlength=mult).reshape(ns)


def v2(bg, sp=None, q=0.0, parts=False):
    """Martin's V2 (to be divided by (16 pi^2)^2). Negative scalar squared masses enter by |m^2|. The couplings are
    summed over states of equal mass first, so each loop function is evaluated once per distinct mass triple."""
    sp = sp or spectrum(bg)
    ws, ns_ = sp["w_s"], sp["n_s"]
    wv, nv, zv = sp["w_v"], sp["n_v"], sp["zv"]
    cs, vs = _classes(ws)
    cv, vv = _classes(wv)
    zvc = np.zeros(len(vv), bool)
    zvc[cv[zv]] = True
    nS, nV = len(vs), len(vv)
    res = {}
    l3m = np.einsum("pqr,ip,jq,kr->ijk", bg.l3, ns_, ns_, ns_, optimize=True)
    b = _bin(l3m ** 2, (cs, cs, cs), (nS, nS, nS))
    X, Y, Z = np.meshgrid(vs, vs, vs, indexing="ij")
    nzm = b != 0
    res["SSS"] = float(np.real(np.sum(b[nzm] * f_sss(X[nzm], Y[nzm], Z[nzm], q)))) / 12
    l4m = bg.l4(ns_.T, ns_.T)
    b = _bin(l4m, (cs, cs), (nS, nS))
    X2, Y2 = np.meshgrid(vs, vs, indexing="ij")
    res["SS"] = float(np.real(np.sum(b * f_ss(X2, Y2, q)))) / 8
    th_m = np.einsum("ab,bpq,ip,jq->aij", nv, bg.theta, ns_, ns_, optimize=True)     # g^aij
    b = _bin(th_m ** 2, (cv, cs, cs), (nV, nS, nS))
    A3, X3, Y3 = np.meshgrid(vv, vs, vs, indexing="ij")
    Z3 = np.broadcast_to(zvc[:, None, None], A3.shape)
    nzm = b != 0
    res["SSV"] = float(np.real(np.sum(b[nzm] * f_ssv(X3[nzm], Y3[nzm], A3[nzm], q, zero=Z3[nzm])))) / 4
    tp = np.einsum("aij,j->ai", bg.theta, bg.phi)
    tm = np.einsum("ab,bpq->apq", nv, bg.theta)                                     # theta_a (vector mass basis)
    tpm = nv @ tp                                                                   # theta_a phi
    # g^abi = d m^2_ab / d R_i = (theta_a e_i).(theta_b phi) + (theta_a phi).(theta_b e_i)
    gabi = np.einsum("apq,bp->abq", tm, tpm) + np.einsum("ap,bpq->abq", tpm, tm)
    gabi = np.einsum("abq,iq->abi", gabi, ns_)
    tn = np.einsum("apq,iq->api", tm, ns_)
    gaaii = 2 * np.einsum("api,api->ai", tn, tn)                                   # g^aaii = 2 |theta_a n_i|^2
    b = _bin(gaaii, (cv, cs), (nV, nS))
    Av, Si = np.meshgrid(vv, vs, indexing="ij")
    res["VS"] = float(np.real(np.sum(b * f_vs(Av, Si, q)))) / 4
    b = _bin(gabi ** 2, (cv, cv, cs), (nV, nV, nS))
    Va, Vb, Sk = np.meshgrid(vv, vv, vs, indexing="ij")
    za = np.broadcast_to(zvc[:, None, None], Va.shape)
    zb = np.broadcast_to(zvc[None, :, None], Va.shape)
    nzm = b != 0
    res["VVS"] = float(np.real(np.sum(b[nzm] * f_vvs(Va[nzm], Vb[nzm], Sk[nzm], q, zx=za[nzm], zy=zb[nzm])))) / 4
    gabc = np.einsum("ABC,aA,bB,cC->abc", bg.cabc, nv, nv, nv, optimize=True)
    b = _bin(gabc ** 2, (cv, cv, cv), (nV, nV, nV))
    Ga, Gb, Gc = np.meshgrid(vv, vv, vv, indexing="ij")
    zz = (np.broadcast_to(zvc[:, None, None], Ga.shape), np.broadcast_to(zvc[None, :, None], Ga.shape),
          np.broadcast_to(zvc[None, None, :], Ga.shape))
    nzm = b > 1e-28 * max(1.0, b.max())
    res["gauge"] = float(np.real(np.sum(b[nzm] * f_gauge(Ga[nzm], Gb[nzm], Gc[nzm], q, zeros=tuple(z_[nzm] for z_ in zz))))) / 12
    if bg.mf is not None:
        wf, nf, M = sp["w_f"], sp["n_f"], sp["M"]
        cf, vf = _classes(wf)
        nF = len(vf)
        y = np.einsum("IK,JL,KLp,ip->IJi", nf.conj(), nf.conj(), bg.yf, ns_, optimize=True)
        FI, FJ, Sk = np.meshgrid(vf, vf, vs, indexing="ij")
        b = _bin(np.abs(y) ** 2, (cf, cf, cs), (nF, nF, nS))
        nzm = b != 0
        res["FFS"] = float(np.real(np.sum(b[nzm] * f_ffs(FI[nzm], FJ[nzm], Sk[nzm], q)))) / 2
        mym = np.einsum("IK,KLi,JL->IJi", M.conj(), y, M.conj(), optimize=True)    # (M* y_k M*^T)_IJ
        b = _bin(np.real(y * mym), (cf, cf, cs), (nF, nF, nS))
        nzm = b != 0
        res["FFbS"] = 2 * float(np.real(np.sum(b[nzm] * f_ffbs(FI[nzm], FJ[nzm], Sk[nzm], q)))) / 4
        # (g_a)_IJ = sum_b N^V_ab (N^F T_b N^F^dag)_IJ, Martin's g^aJ_I
        gf = np.einsum("ab,IK,bKL,JL->aIJ", nv, nf, bg.tf, nf.conj(), optimize=True)
        Fa, FI2, FJ2 = np.meshgrid(vv, vf, vf, indexing="ij")
        zf = np.broadcast_to(zvc[:, None, None], Fa.shape)
        b = _bin(np.abs(gf) ** 2, (cv, cf, cf), (nV, nF, nF))
        nzm = b != 0
        res["FFV"] = float(np.real(np.sum(b[nzm] * f_ffv(FI2[nzm], FJ2[nzm], Fa[nzm], q, zero=zf[nzm])))) / 2
        # 1/2 g^aJ_I g^aJ'_I' M^II' M*_JJ' = 1/2 sum (g_a)_IJ (M g_a M^dag)_IJ f(m_I, m_J, m_a)
        mgm = np.einsum("IK,aKL,LJ->aIJ", M, gf, M.conj().T, optimize=True)
        b = _bin(np.real(gf * mgm), (cv, cf, cf), (nV, nF, nF))
        nzm = b != 0
        res["FFbV"] = float(np.real(np.sum(b[nzm] * f_ffbv(FI2[nzm], FJ2[nzm], Fa[nzm], q)))) / 2
    tot = float(sum(res.values()))
    return (tot, res) if parts else tot
