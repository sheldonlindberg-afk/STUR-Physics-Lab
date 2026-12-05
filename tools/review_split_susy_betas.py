"""One-loop split-SUSY beta functions below M_S, derived from the general formulas (numpy only).

Below M_S the theory is the SM plus Higgsinos H~u (2, +1/2), H~d (2, -1/2), the wino W~ (3, 0) and the bino B~ (1, 0),
with the gaugino Yukawas the MSSM's gauge interactions leave behind (-L = sqrt2 g phi^dag T^a psi lambda^a, with
H_u = sin(beta) H, H_d = cos(beta) eps H*):
    -L = (1/sqrt2) H^dag (gu sigma^a W~^a + gpu B~) H~u + (1/sqrt2) H^T eps (-gd sigma^a W~^a + gpd B~) H~d + h.c.
    matching at M_S: gu = g sin b, gpu = g' sin b, gd = g cos b, gpd = g' cos b.
The quartic's beta is the Machacek-Vaughn formula over the four real components of H (two-component fermions,
kappa = 1/2): 16 pi^2 beta_abcd = L2 + Ly - 4 H - 3 LS + 3 A, with Ly the legs' Y2(S) and
H_abcd = (1/4) sum over the 24 permutations of Tr(Y^a Y^b+ Y^c Y^d+). The Yukawa betas are the general formula
(the sim's mv_yukawa_beta) plus -3 {C2(F), Y^a}. Each tensor is fitted back onto the model's couplings (the residual
proves the flow stays in the model) and compared with the closed forms in theory/split_susy_resistance.py and in the SO(10) sim (6t17b, copied into
split/split_susy_resistance.py); the
Standard Model's own lambda and y_t betas are reproduced first.
    python3 tools/review_split_susy_betas.py
"""
import itertools
import os
import sys

import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "theory"))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "sims"))

S1 = np.array([[0, 1], [1, 0]], dtype=complex)
S2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
S3 = np.array([[1, 0], [0, -1]], dtype=complex)
SIG = [S1, S2, S3]
EPS = np.array([[0, 1], [-1, 0]], dtype=complex)
# Weyl fermions: t_c, b_c (Q3, colours c), T_c (top singlet), H~u (+, 0), H~d (0, -), W~1..3, B~
T_, B_, TC = (0, 1, 2), (3, 4, 5), (6, 7, 8)
HU, HD, WI, BI = (9, 10), (11, 12), (13, 14, 15), 16
NF = 17


def yukawas(yt, gu, gpu, gd, gpd):
    """Y^a (a over H's four real components x+, y+, x0, y0), -L = (1/2) Y^a_IJ psi_I psi_J phi_a, built from
    -L = c psi_I psi_J S_k (or S_k*), S_k = (phi_2k + i phi_2k+1)/sqrt2, as the sim's mv_yukawa_beta does."""
    terms = []
    for c in range(3):                                   # y_t eps_ij Q^i H^j t^c = y_t (t H0 - b H+) T
        terms += [(yt, T_[c], TC[c], 1, False), (-yt, B_[c], TC[c], 0, False)]
    for a in range(3):
        for i in range(2):
            for j in range(2):
                terms.append((gu / np.sqrt(2) * SIG[a][i, j], HU[j], WI[a], i, True))
                terms.append((-gd / np.sqrt(2) * (EPS @ SIG[a])[i, j], HD[j], WI[a], i, False))
    for i in range(2):
        terms.append((gpu / np.sqrt(2), HU[i], BI, i, True))
        for j in range(2):
            terms.append((gpd / np.sqrt(2) * EPS[i, j], HD[j], BI, i, False))
    Y = np.zeros((4, NF, NF), dtype=complex)
    for c, i, j, k, conj in terms:
        for a, d in ((2 * k, 1), (2 * k + 1, -1j if conj else 1j)):
            w = c * d / np.sqrt(2)
            if i != j:
                Y[a, i, j] += w
                Y[a, j, i] += w
            else:
                Y[a, i, i] += 2 * w
    return Y


def pair_tensor(M, N):
    t = (np.einsum("ab,cd->abcd", M, N) + np.einsum("ab,cd->abcd", N, M) + np.einsum("ac,bd->abcd", M, N)
         + np.einsum("ac,bd->abcd", N, M) + np.einsum("ad,bc->abcd", M, N) + np.einsum("ad,bc->abcd", N, M))
    return 4 * t


def quartic(lam):
    """V = lam |H|^4 = (1/4!) lam_abcd x_a x_b x_c x_d, |H|^2 = x.x/2."""
    return lam / 4 * pair_tensor(np.eye(4), np.eye(4))


def sym4(t):
    return sum(np.transpose(t, p) for p in itertools.permutations(range(4))) / 8


def generators(g2, gp):
    mats = [g2 * s / 2 for s in SIG] + [gp * np.eye(2) / 2]
    out = []
    for M in mats:
        A, B = M.real, M.imag
        th = np.zeros((4, 4))
        for i in range(2):
            for j in range(2):
                th[2 * i, 2 * j], th[2 * i, 2 * j + 1] = -B[i, j], -A[i, j]
                th[2 * i + 1, 2 * j], th[2 * i + 1, 2 * j + 1] = A[i, j], -B[i, j]
        out.append(th)
    return out


def y2s(Y):
    n = len(Y)
    return np.array([[0.5 * np.trace(Y[a].conj().T @ Y[b] + Y[b].conj().T @ Y[a]).real for b in range(n)] for a in range(n)])


def beta_quartic(lam, g2, gp, Y):
    l_ = quartic(lam)
    L2 = sym4(np.einsum("abef,efcd->abcd", l_, l_))
    th = generators(g2, gp)
    S2m = -sum(t @ t for t in th)
    legs = lambda M: (np.einsum("ae,ebcd->abcd", M, l_) + np.einsum("be,aecd->abcd", M, l_)
                      + np.einsum("ce,abed->abcd", M, l_) + np.einsum("de,abce->abcd", M, l_))
    anti = [[a @ b + b @ a for b in th] for a in th]
    A = sym4(sum(np.einsum("ab,cd->abcd", anti[i][j], anti[i][j]) for i in range(4) for j in range(4)))
    Yd = np.conj(np.transpose(Y, (0, 2, 1)))
    tr = np.einsum("aij,bjk,ckl,dli->abcd", Y, Yd, Y, Yd)
    H = sum(np.transpose(tr, p) for p in itertools.permutations(range(4))).real / 4
    return L2 + legs(y2s(Y)) - 4 * H - 3 * legs(S2m) + 3 * A


def c2_fermions(g3, g2, gp):
    """C2(F) times the couplings, per Weyl fermion (hypercharges Y with g'^2 Y^2)."""
    c = np.zeros(NF)
    for i in T_ + B_:
        c[i] = 4 / 3 * g3 ** 2 + 3 / 4 * g2 ** 2 + (1 / 6) ** 2 * gp ** 2
    for i in TC:
        c[i] = 4 / 3 * g3 ** 2 + (2 / 3) ** 2 * gp ** 2
    for i in HU + HD:
        c[i] = 3 / 4 * g2 ** 2 + gp ** 2 / 4
    for i in WI:
        c[i] = 2 * g2 ** 2
    return np.diag(c)


def beta_yukawa(Y, g3, g2, gp):
    Yd = np.conj(np.transpose(Y, (0, 2, 1)))
    y2f = sum(Yd[b] @ Y[b] for b in range(len(Y)))
    s = y2s(Y)
    C = c2_fermions(g3, g2, gp)
    return np.array([0.5 * (y2f.conj() @ Y[a] + Y[a] @ y2f) + sum(2 * Y[b] @ Yd[a] @ Y[b] + s[a, b] * Y[b] for b in range(4))
                     - 3 * (C @ Y[a] + Y[a] @ C) for a in range(4)])


def fit_yukawas(bY):
    basis = [yukawas(*e) for e in np.eye(5)]
    M = np.stack([b.ravel() for b in basis], axis=1)
    sol, *_ = np.linalg.lstsq(M, bY.ravel(), rcond=None)
    return sol.real, np.abs(M @ sol - bY.ravel()).max()


def fit_lambda(t):
    b = quartic(1.0).ravel()
    c = b @ t.ravel() / (b @ b)
    return c, np.abs(c * b - t.ravel()).max()


def main():
    import split_susy_resistance as R          # the theory script
    import so10_flavour as S                    # the SO(10) sim's Part T17 (6t17b), copied into the split sim
    # the Standard Model: no gaugino Yukawas
    lam, g3, g2, gp, yt = 0.13, 1.1, 0.65, 0.36, 0.95
    Y = yukawas(yt, 0, 0, 0, 0)
    c, res = fit_lambda(beta_quartic(lam, g2, gp, Y))
    sm = 24 * lam ** 2 + 12 * lam * yt ** 2 - 6 * yt ** 4 - 3 * lam * (3 * g2 ** 2 + gp ** 2) + 3 / 8 * (2 * g2 ** 4 + (g2 ** 2 + gp ** 2) ** 2)
    sol, r2 = fit_yukawas(beta_yukawa(Y, g3, g2, gp))
    smt = yt * (9 / 2 * yt ** 2 - 8 * g3 ** 2 - 9 / 4 * g2 ** 2 - 17 / 12 * gp ** 2)
    print(f"SM: beta_lambda {c:.12f} vs known {sm:.12f}; beta_yt {sol[0]:.12f} vs known {smt:.12f}; residuals {res:.0e} {r2:.0e}")
    assert abs(c - sm) < 1e-12 and abs(sol[0] - smt) < 1e-12 and res < 1e-12 and r2 < 1e-12
    rng = np.random.default_rng(7)
    worst, wres = 0.0, 0.0
    for _ in range(6):
        lam, g3, g2, gp, yt = rng.uniform(-0.3, 0.3), *rng.uniform(0.3, 1.1, 4)
        gt = rng.uniform(-0.7, 0.7, 4)
        Y = yukawas(yt, *gt)
        c, res = fit_lambda(beta_quartic(lam, g2, gp, Y))
        sol, r2 = fit_yukawas(beta_yukawa(Y, g3, g2, gp))
        got = [c] + list(sol)
        for cf in (R.split_one_loop(lam, g3, g2, gp, yt, *gt), S.split_one_loop(lam, g3, g2, gp, yt, *gt)):
            worst = max(worst, max(abs(a - b) for a, b in zip(got, cf)))
        wres = max(wres, res, r2)
    print(f"split SUSY: largest |general formula - closed form| over 6 random points {worst:.1e}; residual off the model {wres:.1e}")
    assert wres < 1e-12 and worst < 1e-12


if __name__ == "__main__":
    main()
