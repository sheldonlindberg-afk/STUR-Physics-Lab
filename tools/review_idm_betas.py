"""One-loop beta functions of the inert-doublet quartics, derived from the general scalar formula (numpy only).

Machacek-Vaughn (1984) for real scalars phi_a, V = (1/4!) lambda_abcd phi_a phi_b phi_c phi_d, Weyl fermions (kappa = 1/2):
    16 pi^2 beta_abcd = L2 + Ly - 3 LS + 3 A - 4 H
    L2 = (1/8) sum over the 24 permutations of lambda_abef lambda_efcd
    LS = sum over the four legs of (sum_A theta^A theta^A, sign-flipped) acting on that leg      (theta^A carries its g)
    A  = (1/8) sum over the 24 permutations of {theta^A, theta^B}_ab {theta^A, theta^B}_cd
    Ly = sum over legs of Y2 acting on that leg;  H = the fermion box.
Only the top quark couples to the scalars, and only to H: Y2 = 3 y_t^2 on H's four real components, and the box adds
-6 y_t^4 |H|^4 (what the formula gives; checked below against the Standard Model, whose beta_lambda is known).
Fields: x = (H: x1 y1 x2 y2, Phi: x1 y1 x2 y2), z = (x + i y)/sqrt2, hypercharge 1/2.
V = l1 |H|^4 + l2 |Phi|^4 + l3 |H|^2 |Phi|^2 + l4 |H^dag Phi|^2 + (l5/2) [(H^dag Phi)^2 + h.c.]
The tensor beta is fitted back onto those five couplings; the residual proves the flow stays in the model. The result
is compared with the closed forms in theory/inert_running.py.
    python3 tools/review_idm_betas.py
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "theory"))

PH = np.diag([1, 1, 1, 1, 0, 0, 0, 0.0])
PP = np.diag([0, 0, 0, 0, 1, 1, 1, 1.0])
Pa = np.zeros((8, 8))     # a = x_H . x_Phi (real parts and imaginary parts alike)
Pb = np.zeros((8, 8))     # b = (x_H1 y_P1 - y_H1 x_P1) + (same for 2)
for k in range(4):
    Pa[k, 4 + k] = Pa[4 + k, k] = 0.5
for k in (0, 2):
    Pb[k, 4 + k + 1] = Pb[4 + k + 1, k] = 0.5
    Pb[k + 1, 4 + k] = Pb[4 + k, k + 1] = -0.5


def pair_tensor(M, N):
    """d^4 [(x^T M x)(x^T N x)] / dx_a dx_b dx_c dx_d for symmetric M, N."""
    t = (np.einsum("ab,cd->abcd", M, N) + np.einsum("ab,cd->abcd", N, M)
         + np.einsum("ac,bd->abcd", M, N) + np.einsum("ac,bd->abcd", N, M)
         + np.einsum("ad,bc->abcd", M, N) + np.einsum("ad,bc->abcd", N, M))
    return 4 * t


def tensor(l):
    l1, l2, l3, l4, l5 = l
    # |H|^2 = x^T PH x / 2, |Phi|^2 = x^T PP x / 2, |H^dag Phi|^2 = (a^2 + b^2)/4, Re (H^dag Phi)^2 = (a^2 - b^2)/4
    # with a = x^T Pa x * 2 / 2 ...: H^dag Phi = (a + i b)/2 and a = x^T (2 Pa) x / 1: handled by the explicit factors
    A, B = 2 * Pa, 2 * Pb
    return (l1 / 4 * pair_tensor(PH, PH) + l2 / 4 * pair_tensor(PP, PP) + l3 / 4 * pair_tensor(PH, PP)
            + l4 / 4 * (pair_tensor(A, A) + pair_tensor(B, B)) / 4 * 1 + l5 / 2 * (pair_tensor(A, A) - pair_tensor(B, B)) / 4 / 2)


def poly(t, x):
    return np.einsum("abcd,a,b,c,d->", t, x, x, x, x) / 24


def potential(l, x):
    l1, l2, l3, l4, l5 = l
    z = (x[0::2] + 1j * x[1::2]) / np.sqrt(2)
    H, P = z[0:2], z[2:4]
    h2, p2, hp = np.sum(abs(H) ** 2), np.sum(abs(P) ** 2), np.sum(H.conj() * P)
    return l1 * h2 ** 2 + l2 * p2 ** 2 + l3 * h2 * p2 + l4 * abs(hp) ** 2 + l5 / 2 * (hp ** 2 + hp.conj() ** 2).real


def check_tensor():
    rng = np.random.default_rng(3)
    l = rng.uniform(-1, 1, 5)
    t = tensor(l)
    worst = max(abs(poly(t, x) - potential(l, x)) for x in rng.normal(size=(20, 8)))
    return worst


def generators(g2, g1):
    sig = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]])]
    mats = [g2 * s / 2 for s in sig] + [g1 * np.eye(2) / 2]
    out = []
    for M in mats:
        A, B = M.real, M.imag
        th = np.zeros((4, 4))
        # coordinates (x1, y1, x2, y2); delta z = i M z  ->  x' = -B x - A y, y' = A x - B y
        for i in range(2):
            for j in range(2):
                th[2 * i, 2 * j] = -B[i, j]
                th[2 * i, 2 * j + 1] = -A[i, j]
                th[2 * i + 1, 2 * j] = A[i, j]
                th[2 * i + 1, 2 * j + 1] = -B[i, j]
        full = np.zeros((8, 8))
        full[:4, :4] = th
        full[4:, 4:] = th
        out.append(full)
    return out


def sym4(t):
    """sum over the 24 permutations of the index slots, divided by 8 (the MV normalization of L2 and A)."""
    return sum(np.transpose(t, p) for p in itertools.permutations(range(4))) / 8


def beta_tensor(l, g2, g1, yt):
    lam = tensor(l)
    L2 = sym4(np.einsum("abef,efcd->abcd", lam, lam))
    th = generators(g2, g1)
    S2 = -sum(t @ t for t in th)                      # (g^2 C2) as a matrix on the 8 real fields
    LS = (np.einsum("ae,ebcd->abcd", S2, lam) + np.einsum("be,aecd->abcd", S2, lam)
          + np.einsum("ce,abed->abcd", S2, lam) + np.einsum("de,abce->abcd", S2, lam))
    anti = [[a @ b + b @ a for b in th] for a in th]
    A = sym4(sum(np.einsum("ab,cd->abcd", anti[i][j], anti[i][j]) for i in range(4) for j in range(4)))
    Y2 = np.diag([3 * yt ** 2] * 4 + [0.0] * 4)
    Ly = (np.einsum("ae,ebcd->abcd", Y2, lam) + np.einsum("be,aecd->abcd", Y2, lam)
          + np.einsum("ce,abed->abcd", Y2, lam) + np.einsum("de,abce->abcd", Y2, lam))
    box = -6 * yt ** 4 * tensor((1, 0, 0, 0, 0))
    return L2 + Ly - 3 * LS + 3 * A + box


def fit(t):
    """Couplings (l1..l5) whose tensor best matches t, and the residual (outside the model)."""
    basis = [tensor(e) for e in np.eye(5)]
    M = np.stack([b.ravel() for b in basis], axis=1)
    sol, *_ = np.linalg.lstsq(M, t.ravel(), rcond=None)
    return sol, np.abs(M @ sol - t.ravel()).max()


def closed_form(l, g2, g1, yt):
    import inert_running as I
    return np.array(I.beta(list(l), g2, g1, yt))


def main():
    print("tensor reproduces the potential to", check_tensor())
    # the Standard Model: l1 only, no Phi
    g2, g1, yt, lam = 0.65, 0.36, 0.95, 0.13
    sol, res = fit(beta_tensor((lam, 0, 0, 0, 0), g2, g1, yt))
    sm = 24 * lam ** 2 + 12 * lam * yt ** 2 - 6 * yt ** 4 - 3 * lam * (3 * g2 ** 2 + g1 ** 2) + 3 / 8 * (2 * g2 ** 4 + (g2 ** 2 + g1 ** 2) ** 2)
    print(f"SM:  beta_l1 from the tensor formula {sol[0]:.12f}, known one-loop SM {sm:.12f}, difference {abs(sol[0] - sm):.1e}")
    assert abs(sol[0] - sm) < 1e-12
    rng = np.random.default_rng(11)
    worst, wres = 0.0, 0.0
    for _ in range(5):
        l = rng.uniform(-0.6, 0.6, 5)
        g2, g1, yt = rng.uniform(0.3, 0.7), rng.uniform(0.2, 0.5), rng.uniform(0.4, 1.0)
        sol, res = fit(beta_tensor(l, g2, g1, yt))
        cf = closed_form(l, g2, g1, yt)
        worst, wres = max(worst, np.abs(sol - cf).max()), max(wres, res)
    print(f"inert doublet: largest |tensor - closed form| over 5 random points {worst:.1e}; largest residual off the model {wres:.1e}")
    assert wres < 1e-12 and worst < 1e-10


if __name__ == "__main__":
    main()
