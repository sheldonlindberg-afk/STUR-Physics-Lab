"""Field content for theory/general_rge.py: the Standard Model with the top Yukawa, optionally with the inert doublet,
and the O(N) model (a check). Real-scalar basis H_i = (Pi_i + i Sigma_i)/sqrt2; left-handed Weyl fermions q, u^c, d^c,
L, e^c in three generations; hypercharge generator Y with g_Y^2 = (3/5) g1^2 (GUT-normalized g1).
"""
import itertools
import math

import numpy as np

import general_rge as R

S2 = [np.array([[0, 1], [1, 0]]) / 2, np.array([[0, -1j], [1j, 0]]) / 2, np.array([[1, 0], [0, -1]]) / 2]
GM = [np.array(m, dtype=complex) / 2 for m in (
    [[0, 1, 0], [1, 0, 0], [0, 0, 0]], [[0, -1j, 0], [1j, 0, 0], [0, 0, 0]], [[1, 0, 0], [0, -1, 0], [0, 0, 0]],
    [[0, 0, 1], [0, 0, 0], [1, 0, 0]], [[0, 0, -1j], [0, 0, 0], [1j, 0, 0]], [[0, 0, 0], [0, 0, 1], [0, 1, 0]],
    [[0, 0, 0], [0, 0, -1j], [0, 1j, 0]], [[1 / math.sqrt(3), 0, 0], [0, 1 / math.sqrt(3), 0], [0, 0, -2 / math.sqrt(3)]])]
N_GEN = 12                                                   # 1 (U1) + 3 (SU2) + 8 (SU3)
C2G = [0] + [2] * 3 + [3] * 8

# left-handed Weyl: (name, colour rep '3'/'3b'/None, SU2 doublet, hypercharge)
WEYL = (("q", "3", True, 1 / 6), ("uc", "3b", False, -2 / 3), ("dc", "3b", False, 1 / 3), ("L", None, True, -1 / 2),
        ("ec", None, False, 1.0))


def fermions():
    """Generators tf[A] on the 45 Weyl components, and an index map (generation, name, colour, isospin) -> position."""
    comps = []
    for gen in range(3):
        for name, col, dbl, y in WEYL:
            for c in range(3 if col else 1):
                for s in range(2 if dbl else 1):
                    comps.append((gen, name, c, s, col, dbl, y))
    n = len(comps)
    tf = np.zeros((N_GEN, n, n), dtype=complex)
    for i, (gi, ni, ci, si, col, dbl, y) in enumerate(comps):
        tf[0, i, i] = y
        for j, (gj, nj, cj, sj, *_r) in enumerate(comps):
            if (gi, ni) != (gj, nj):
                continue
            if dbl and ci == cj:
                for A in range(3):
                    tf[1 + A, i, j] = S2[A][si, sj]
            if col and si == sj:
                for A in range(8):
                    m = GM[A] if col == "3" else -GM[A].conj()
                    tf[4 + A, i, j] = m[ci, cj]
    index = {(g, nm, c, s): k for k, (g, nm, c, s, *_r) in enumerate(comps)}
    return tf, index


def doublet_block(ts, off, y):
    """A complex hypercharge-y doublet on real fields off..off+3 (Pi_1, Pi_2, Sigma_1, Sigma_2)."""
    for A, t in [(0, y * np.eye(2))] + [(1 + k, S2[k]) for k in range(3)]:
        blk = 1j * np.block([[t.imag, t.real], [-t.real, t.imag]])
        ts[A, off:off + 4, off:off + 4] = blk


def embed(off, n_s):
    """E[i, a]: the complex doublet component i in terms of the real fields."""
    e = np.zeros((2, n_s), dtype=complex)
    for i in range(2):
        e[i, off + i] = 1 / math.sqrt(2)
        e[i, off + 2 + i] = 1j / math.sqrt(2)
    return e


def quad(ex, ey):
    """Symmetric matrix M with X^dag Y = phi^T M phi (complex in general)."""
    m = ex.conj().T @ ey
    return (m + m.T) / 2


def product_tensor(a, b):
    """lambda_abcd of (phi A phi)(phi B phi): the fourth derivative."""
    t = np.zeros(a.shape * 2, dtype=complex)
    for p, q in (("ab", "cd"), ("ac", "bd"), ("ad", "bc")):
        t += np.einsum(f"{p},{q}->abcd", a, b) + np.einsum(f"{p},{q}->abcd", b, a)
    return 4 * t


def model(inert, g, yt, lam):
    """g = (g1 GUT-normalized, g2, g3); lam = (l1, ..., l5) in V = l1|H|^4 + l2|P|^4 + l3|H|^2|P|^2 + l4|H^dag P|^2
    + (l5/2)[(H^dag P)^2 + h.c.]; without the inert doublet only l1."""
    n_s = 8 if inert else 4
    ts = np.zeros((N_GEN, n_s, n_s), dtype=complex)
    doublet_block(ts, 0, 0.5)
    eh = embed(0, n_s)
    hh = quad(eh, eh)
    l = lam[0] * product_tensor(hh, hh)
    if inert:
        doublet_block(ts, 4, 0.5)
        ep = embed(4, n_s)
        pp, hp, ph = quad(ep, ep), quad(eh, ep), quad(ep, eh)
        l = l + lam[1] * product_tensor(pp, pp) + lam[2] * product_tensor(hh, pp) + lam[3] * product_tensor(hp, ph)
        l = l + lam[4] / 2 * (product_tensor(hp, hp) + product_tensor(ph, ph))
    tf, idx = fermions()
    n_w = tf.shape[1]
    y = np.zeros((n_s, n_w, n_w), dtype=complex)
    # -L = y_t u^c (H_2 q_1 - H_1 q_2) + h.c. (third generation, colour diagonal): y^a for the pair (u^c, q)
    for c in range(3):
        u = idx[(2, "uc", c, 0)]
        for s, (comp, sign) in enumerate(((1, 1), (0, -1))):
            qq = idx[(2, "q", c, s)]
            for a in range(n_s):
                y[a, u, qq] = y[a, qq, u] = sign * yt * eh[comp, a]
    g2 = [3 / 5 * g[0] ** 2] + [g[1] ** 2] * 3 + [g[2] ** 2] * 8
    return R.Model(ts, tf, np.array(g2), np.array(C2G, dtype=float), l.real, y)


def basis(inert):
    """The quartic tensors of each coupling (unit value) and the Yukawa tensor of y_t = 1."""
    n = 5 if inert else 1
    out = []
    for k in range(n):
        lam = [0.0] * 5
        lam[k] = 1.0
        out.append(model(inert, (0, 0, 0), 0.0, lam).l.real)
    return out, model(inert, (0, 0, 0), 1.0, [0] * 5).y


def on_model(n, lam):
    """O(N): V = lam/24 (phi.phi)^2, no gauge fields, no fermions."""
    d = np.eye(n)
    t = (np.einsum("ab,cd->abcd", d, d) + np.einsum("ac,bd->abcd", d, d) + np.einsum("ad,bc->abcd", d, d)) * lam / 3
    return R.Model(np.zeros((1, n, n)), np.zeros((1, 1, 1)), np.zeros(1), np.zeros(1), t, np.zeros((n, 1, 1)))


def betas(inert, g, yt, lam, loops=2):
    """Each coupling's beta (16 pi^2)^L-normalized, per loop order: {'lam': [[l1..], [l1..]], 'yt': [b1, b2]}."""
    m = model(inert, g, yt, lam)
    qb = R.quartic_beta(m, loops)
    yb = R.yukawa_beta(m, loops)
    lb, ybasis = basis(inert)
    out = {"lam": [], "yt": [], "closure": 0.0}
    for b in qb:
        c, res = R.project(b, lb)
        out["lam"].append(list(c))
        out["closure"] = max(out["closure"], res)
    for b in yb:
        c, res = R.project(b, [ybasis])
        out["yt"].append(float(c[0].real))
        out["closure"] = max(out["closure"], res)
    return out


__all__ = ["model", "betas", "on_model", "basis", "itertools"]
