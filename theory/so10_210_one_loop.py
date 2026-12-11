"""One-loop (Coleman-Weinberg) masses of the 210's Pati-Salam multiplets at the Pati-Salam vacuum.

The one-loop effective potential in Landau gauge, MS-bar (Coleman-Weinberg), with the 210's own loops and the SO(10)
gauge bosons' (no fermion couples to the 210; the 126's and the 10's portals are left out, as in theory/so10_210_betas.py):

    V_1(phi) = 1/(64 pi^2) [ Tr f(M_S^2(phi), 3/2) + 3 Tr f(M_V^2(phi), 5/6) ],   f(x, c) = x^2 (ln|x|/mu^2 - c),
    M_S^2 = V_0''(phi) (210 x 210),   M_V^2_AB = g^2 (theta^A phi).(theta^B phi) (45 x 45),

V_0 = -mu^2/2 sum phi_a^2 + eta C/24 + sum lambda_a Q_a/576 (T9's normalization, canonical fields, vev phi_6789 = v = 1).
With v held at 1, the one-loop minimum fixes mu^2 anew, and a multiplet's mass^2 along its unit direction e is

    m^2 = m^2_tree + d^2 V_1/de^2 - dV_1/dr     (r: the vev's own direction, v = 1),

the second term being the mass term's shift. V_0's Hessian is quadratic in phi, so M_S^2 along phi_0 + t e is exactly
M + t A + t^2/2 B with A, B its first two derivatives; d^2 Tr f/dt^2 at t = 0 is then
    sum_i f'(x_i) B_ii + sum_ij f'[x_i, x_j] A_ij^2   (eigenbasis of M; f'[,] the divided difference of f'),
and the same for the vectors. The Hessian's derivatives are linear in (eta, lambda_a), so they are computed once per
invariant (jax) and a point costs one 210 x 210 eigendecomposition. Goldstone pairs: their divided difference is
logarithmically divergent at zero momentum (the effective potential's infrared artefact), and the cubic coupling of a
direction e to two Goldstones is -(V'' theta^A theta^B phi_0).e, of the size m_e^2: it does not vanish. The Goldstone
bubble is therefore taken at the multiplet's own momentum, p^2 = m_e^2 (tree): B0(p^2; 0, 0) = 2 - ln(p^2/mu^2) in
place of B0(0; 0, 0) = -ln 0, i.e. the Goldstone pairs' divided difference is 2 ln(m_e^2/mu^2) - 4. That term is of
order m_e^4/(32 pi^2) and is reported apart; every other loop is taken at zero momentum (the effective potential). Tree-level tachyons enter through ln|x|
(the real part).

The scale: mu = the mass of the broken (6,2,2) vectors, M_GUT, where the couplings are given. The multiplet
directions are T9's (unified/so10_ps15.py's PS_210_DIRECTIONS).
"""
import math
import os
import sys

import numpy as np

import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "unified"))
import so10_210_betas as B  # noqa: E402
import so10_ps15 as U  # noqa: E402

INVS = ("C", "Q1", "Q2", "Q3", "Q4")
NORM = {"C": 24, "Q1": 576, "Q2": 576, "Q3": 576, "Q4": 576}
C_SCALAR, C_VECTOR = 1.5, 5 / 6
DEGEN = 1e-9                      # eigenvalues closer than this (relative to the largest) are treated as equal


def _f1(x, c, mu2):
    """f'(x) for f = x^2 (ln|x|/mu^2 - c)."""
    ax = np.maximum(np.abs(x), 1e-300)
    return np.where(np.abs(x) > 0, 2 * x * (np.log(ax / mu2) - c) + x, 0.0)


def _f2(x, c, mu2, floor):
    ax = np.maximum(np.abs(x), floor)
    return 2 * np.log(ax / mu2) - 2 * c + 3


def d2_trace(x, u, a_mat, b_mat, c, mu2, gold=None, gold_dd=0.0):
    """d^2/dt^2 Tr f(M + t A + t^2/2 B) at t = 0, from M's eigenvalues x and eigenvectors u (gold: a mask of the massless
    modes, whose mutual divided differences are replaced by gold_dd)."""
    a = u.T @ a_mat @ u
    b = u.T @ b_mat @ u
    f1 = _f1(x, c, mu2)
    scale = max(np.max(np.abs(x)), 1e-300)
    dx = x[:, None] - x[None, :]
    near = np.abs(dx) <= DEGEN * scale
    with np.errstate(divide="ignore", invalid="ignore"):
        dd = np.where(near, _f2((x[:, None] + x[None, :]) / 2, c, mu2, DEGEN * scale), (f1[:, None] - f1[None, :]) / dx)
    if gold is not None:
        dd = np.where(gold[:, None] & gold[None, :], gold_dd, dd)
    return float(np.sum(f1 * np.diag(b)) + np.sum(dd * a * a))


def d1_trace(x, u, a_mat, c, mu2):
    return float(np.sum(_f1(x, c, mu2) * np.diag(u.T @ a_mat @ u)))


def trace_f(m, c, mu2):
    x = np.linalg.eigvalsh(m)
    ax = np.maximum(np.abs(x), 1e-300)
    return float(np.sum(np.where(np.abs(x) > 0, x * x * (np.log(ax / mu2) - c), 0.0)))


def unit_vector(pairs):
    v = np.zeros(len(B.KEYS))
    idx = {k: i for i, k in enumerate(B.KEYS)}
    for key, c_ in pairs:
        v[idx[key]] += c_
    return v / np.linalg.norm(v)


class OneLoop:
    """The lambda-independent pieces at the Pati-Salam vacuum, and the one-loop masses of a point."""

    def __init__(self, g):
        self.g = g
        self.phi0 = unit_vector([(U.PS_SINGLET_210, 1.0)])
        self.dirs = {"r": self.phi0}
        for name, d_ in U.PS_210_DIRECTIONS.items():
            self.dirs[name] = unit_vector(d_)
        p0 = jnp.asarray(self.phi0)
        self.grad, self.hess, self.d1, self.d2 = {}, {}, {}, {}
        for q in INVS:
            fun = (lambda q_: lambda p: B.invariants(p)[q_] / NORM[q_])(q)
            hfun = jax.hessian(fun)
            self.grad[q] = np.asarray(jax.grad(fun)(p0))
            self.hess[q] = np.asarray(hfun(p0))
            for nm, e in self.dirs.items():
                ej = jnp.asarray(e)
                first = lambda p, ej=ej: jax.jvp(hfun, (p,), (ej,))[1]
                self.d1[(q, nm)] = np.asarray(first(p0))
                self.d2[(q, nm)] = np.asarray(jax.jvp(first, (p0,), (ej,))[1])
        # the vectors: theta^A phi rows; M_V^2 = g^2 Phi Phi^T
        self.theta = B.generators_210()
        self.phi_rows = np.einsum("Aab,b->Aa", self.theta, self.phi0)
        self.mv = g * g * self.phi_rows @ self.phi_rows.T
        xv, uv = np.linalg.eigh(self.mv)
        self.xv, self.uv = xv, uv
        broken = xv[xv > 1e-9 * xv.max()]
        self.mu2 = float(np.mean(broken))
        self.n_broken = len(broken)
        self.broken_spread = float((broken.max() - broken.min()) / broken.mean())
        self.gauge = {}
        for nm, e in self.dirs.items():
            te = np.einsum("Aab,b->Aa", self.theta, e)
            a_mat = g * g * (te @ self.phi_rows.T + self.phi_rows @ te.T)
            b_mat = 2 * g * g * te @ te.T
            self.gauge[nm] = (d1_trace(xv, uv, a_mat, C_VECTOR, self.mu2), d2_trace(xv, uv, a_mat, b_mat, C_VECTOR, self.mu2))

    def mu2_tree(self, lam, eta):
        """The mass term from the tree minimum at v = 1: mu^2 = d(cubic + quartic)/dr."""
        cp = {"C": eta, "Q1": lam[0], "Q2": lam[1], "Q3": lam[2], "Q4": lam[3]}
        return float(sum(cp[q] * self.grad[q] @ self.phi0 for q in INVS))

    def masses(self, lam, eta, scalar=True):
        """Per multiplet: (tree m^2, one-loop m^2, gauge part, scalar part, of it the Goldstone pairs') in v^2 units."""
        cp = {"C": eta, "Q1": lam[0], "Q2": lam[1], "Q3": lam[2], "Q4": lam[3]}
        mu2 = self.mu2_tree(lam, eta)
        m = -mu2 * np.eye(len(self.phi0)) + sum(cp[q] * self.hess[q] for q in INVS)
        x, u = np.linalg.eigh(m)
        k = 1 / (64 * math.pi ** 2)
        scal = {}
        gold = {}
        if scalar:
            zero = np.abs(x) <= 1e-7 * np.max(np.abs(x))
            for nm, e in self.dirs.items():
                a_mat = sum(cp[q] * self.d1[(q, nm)] for q in INVS)
                b_mat = sum(cp[q] * self.d2[(q, nm)] for q in INVS)
                # the Goldstone bubble at p^2 = m_e^2 (tree): B0(p^2; 0, 0) = 2 - ln(p^2/mu^2)
                m_e = abs(float(e @ m @ e)) if nm != "r" else 0.0
                gdd = 2 * math.log(max(m_e, 1e-12) / self.mu2) - 4
                full = d2_trace(x, u, a_mat, b_mat, C_SCALAR, self.mu2, gold=zero, gold_dd=gdd)
                none = d2_trace(x, u, a_mat, b_mat, C_SCALAR, self.mu2, gold=zero, gold_dd=0.0)
                scal[nm] = (d1_trace(x, u, a_mat, C_SCALAR, self.mu2), full)
                gold[nm] = full - none
        out = {}
        for nm, e in self.dirs.items():
            if nm == "r":
                continue
            tree = float(e @ m @ e)
            g1 = k * 3 * (self.gauge[nm][1] - self.gauge["r"][0])
            s1 = k * (scal[nm][1] - scal["r"][0]) if scalar else 0.0
            out[nm] = (tree, tree + g1 + s1, g1, s1, k * gold.get(nm, 0.0))
        return out, gold, x


def fd_check(ol, lam, eta, nm="(15,1,1)", h=1e-3):
    """The divided-difference second derivative against a finite difference of Tr f along the exact matrix line."""
    cp = {"C": eta, "Q1": lam[0], "Q2": lam[1], "Q3": lam[2], "Q4": lam[3]}
    mu2 = ol.mu2_tree(lam, eta)
    m = -mu2 * np.eye(len(ol.phi0)) + sum(cp[q] * ol.hess[q] for q in INVS)
    a_mat = sum(cp[q] * ol.d1[(q, nm)] for q in INVS)
    b_mat = sum(cp[q] * ol.d2[(q, nm)] for q in INVS)
    x, u = np.linalg.eigh(m)
    an = d2_trace(x, u, a_mat, b_mat, C_SCALAR, ol.mu2)
    fd = (trace_f(m + h * a_mat + h * h / 2 * b_mat, C_SCALAR, ol.mu2) - 2 * trace_f(m, C_SCALAR, ol.mu2)
          + trace_f(m - h * a_mat + h * h / 2 * b_mat, C_SCALAR, ol.mu2)) / h ** 2
    return an, fd
