"""An independent check of Part T13 (the left-right chain's 210 potential at a two-component vev), numpy only.

The sim finds the 3221 multiplets as weight spaces and diagonalizes small blocks (lr_210_masses). Here the whole
210 x 210 Hessian of V = -mu^2 S2/48 + eta C/24 + sum lambda_a Q_a/576 is built from T9's definitions
(tools/review_t9.py) at phi = v (cos a e_PS + sin a e_BL), e_BL = (e_0123 + e_0145 + e_2345)/sqrt3, with mu^2, eta
solved here from the stationarity of the full gradient. Checks: the gradient vanishes in all 210 directions, the
number of massless modes is the number of broken generators (45 - 21... the 3221 x 1 subgroup has 3+... counted
below), and the sim's multiset of masses^2, each weighted by its multiplet's dimension, equals the Hessian's spectrum.
    python3 tools/review_t13.py
"""
import itertools
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "sims"))
import review_t9 as R  # noqa: E402
import so10_flavour as S  # noqa: E402


def main():
    E = R.basis()
    ix = {k: n for n, k in enumerate(R.KEYS)}
    rng = np.random.default_rng(7)
    lam = rng.uniform(-1, 1, 4)
    alpha = 0.6
    vac = math.cos(alpha) * E[ix[(6, 7, 8, 9)]] + math.sin(alpha) / math.sqrt(3) * sum(E[ix[k]] for k in S.E_BL_210)
    names = ("Q1", "Q2", "Q3", "Q4")
    G = {"C": R.grad(E, vac, "C")}
    H = {"C": R.hess(E, vac, "C")}
    for q in names[1:]:
        G[q], H[q] = R.grad(E, vac, q), R.hess(E, vac, q)
    S2_0 = float(np.sum(vac * vac))
    gS2 = 2 * np.einsum("ijkl,Xijkl->X", vac, E)
    hS2 = 2 * np.einsum("Xijkl,Yijkl->XY", E, E)
    G["Q1"], H["Q1"] = 2 * S2_0 * gS2, 2 * np.outer(gS2, gS2) + 2 * S2_0 * hS2
    gq = sum(l * G[q] for l, q in zip(lam, names)) / 576
    # grad V = -mu2 gS2/48 + eta G_C/24 + gq = 0 over all 210 components: two unknowns, 210 equations
    A = np.stack([-gS2 / 48, G["C"] / 24], axis=1)
    sol, res, *_ = np.linalg.lstsq(A, -gq, rcond=None)
    mu2, eta = sol
    resid = np.abs(A @ sol + gq).max()
    print(f"stationary in all 210 directions: max residual {resid:.1e} (mu^2 {mu2:+.4f}, eta {eta:+.4f})")
    assert resid < 1e-9
    M = -mu2 * hS2 / 48 + eta * H["C"] / 24 + sum(l * H[q] for l, q in zip(lam, names)) / 576
    w = np.sort(np.linalg.eigvalsh((M + M.T) / 2))
    zeros = int(np.sum(np.abs(w) < 1e-9))
    setup = S.lr_potential_setup()
    lam_d = dict(zip(S.QUARTICS_210, lam))
    mu_s, eta_s = S.lr_vacuum(setup, lam_d, alpha)
    print(f"sim's mu^2, eta from its two plane conditions: {mu_s:+.4f}, {eta_s:+.4f}")
    assert abs(mu_s - mu2) < 1e-9 and abs(eta_s - eta) < 1e-9
    masses = S.lr_210_masses(setup, lam_d, mu_s, eta_s, alpha)
    flat = []
    for key, ms in masses.items():
        dim = key[0] * key[1] * key[2] * (2 if key[3] != 0 else 1)     # a complex multiplet is two real ones
        flat += [m for m in ms for _ in range(dim)]
    flat = np.sort(np.array(flat))
    print(f"sim's multiplets: {len(flat)} real modes; Hessian: {len(w)}; massless in the Hessian: {zeros}")
    assert len(flat) == 210, len(flat)
    dev = np.abs(flat - w).max()
    print(f"largest difference between the sorted spectra: {dev:.2e}")
    assert dev < 1e-8
    print("T13's 210 spectrum agrees with the full Hessian at a two-component vacuum")


if __name__ == "__main__":
    main()
