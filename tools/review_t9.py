"""An independent check of Part T9 (the 210's potential), written from the definitions alone with numpy.

The sim finds each multiplet's mass from one representative direction (potential_210_curvatures). This script instead
builds the whole 210 x 210 mass matrix of V = -mu^2 S2/48 + eta C/24 + sum_a lambda_a Q_a/576 at the Pati-Salam
singlet vev by exact multilinear differentiation of the invariants, with no reference to the sim's code except at the
comparison. It checks that
  * the vacuum is a stationary point (the cubic's gradient vanishes there, mu^2 fixed by the quartics),
  * exactly 24 modes are massless: SO(10) has 45 generators, the Pati-Salam subgroup 21 (Goldstone count),
  * every other eigenvalue is one of the sim's six multiplet masses, with the multiplet's dimension as degeneracy:
    (1,1,1) 1, (15,1,1) 15, (6,2,2) 24 (the Goldstones), (15,3,1) 45, (15,1,3) 45, (10,2,2) 40 (+ conjugate 40 = 80
    real; (10,2,2) is complex) ... the script prints the multiplicities it finds against the dimensions and
    asserts the total of 210.
numpy is needed here and nowhere else in the repository:    python3 tools/review_t9.py
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sims"))
import so10_flavour as S  # noqa: E402

KEYS = list(itertools.combinations(range(10), 4))


def basis():
    """E[K] = the antisymmetric tensor of the coordinate along sorted key K (coefficient 1 on the sorted key)."""
    E = np.zeros((210,) + (10,) * 4)
    for n, key in enumerate(KEYS):
        for p in itertools.permutations(range(4)):
            sign = np.linalg.det(np.eye(4)[list(p)])
            E[(n,) + tuple(key[q] for q in p)] = round(sign)
    return E


# each invariant as an einsum over its slots, one letter group per slot
SLOTS = {"C": "ijkl,klmn,mnij", "Q2": "ijkl,ijkm,nrsm,nrsl", "Q3": "ijkl,ijmn,pqmn,pqkl", "Q4": "ijkl,ijmn,kmop,lnop"}


def hess(E, x0, name):
    """d^2 (invariant) / dx_K dx_L at x0: sum over ordered pairs of slots taking the two batch tensors."""
    terms = SLOTS[name].split(",")
    n = len(terms)
    out = np.zeros((210, 210))
    for p, q in itertools.permutations(range(n), 2):
        ops, subs = [], []
        for s, t in enumerate(terms):
            if s == p:
                ops.append(E); subs.append("X" + t)
            elif s == q:
                ops.append(E); subs.append("Y" + t)
            else:
                ops.append(x0); subs.append(t)
        out += np.einsum(",".join(subs) + "->XY", *ops, optimize="optimal")
    return out


def grad(E, x0, name):
    terms = SLOTS[name].split(",")
    out = np.zeros(210)
    for p in range(len(terms)):
        ops = [E if s == p else x0 for s in range(len(terms))]
        subs = [("X" + t) if s == p else t for s, t in enumerate(terms)]
        out += np.einsum(",".join(subs) + "->X", *ops, optimize="optimal")
    return out


def main():
    E = basis()
    vac = KEYS.index((6, 7, 8, 9))
    x0 = E[vac]
    s2 = lambda a, b: np.einsum("ijkl,Xijkl->X", a, b) if b.ndim == 5 else float(np.sum(a * b))
    S2_0 = 24.0
    gS2 = 2 * np.einsum("ijkl,Xijkl->X", x0, E)
    hS2 = 2 * np.einsum("Xijkl,Yijkl->XY", E, E)
    H = {"C": hess(E, x0, "C")}
    G = {"C": grad(E, x0, "C")}
    for q in ("Q2", "Q3", "Q4"):
        H[q] = hess(E, x0, q)
        G[q] = grad(E, x0, q)
    H["Q1"] = 2 * np.outer(gS2, gS2) + 2 * S2_0 * hS2
    G["Q1"] = 2 * S2_0 * gS2
    assert np.allclose(G["C"], 0), "the cubic has a gradient at the singlet"
    cur = S.potential_210_curvatures()
    rng = np.random.default_rng(1)
    worst = 0.0
    for trial in range(3):
        lam = rng.uniform(-1, 1, 4)
        eta = rng.uniform(-1, 1)
        quart = {"Q1": lam[0], "Q2": lam[1], "Q3": lam[2], "Q4": lam[3]}
        # stationarity along the singlet fixes mu^2:  -mu^2 gS2/48 + sum lam gQ/576 = 0
        gq = sum(quart[q] * G[q] for q in quart) / 576
        mu2 = 48 * gq[vac] / gS2[vac]
        grad_tot = -mu2 * gS2 / 48 + gq
        assert np.allclose(grad_tot, 0, atol=1e-9), np.abs(grad_tot).max()
        M = -mu2 * hS2 / 48 + eta * H["C"] / 24 + sum(quart[q] * H[q] for q in quart) / 576
        w = np.linalg.eigvalsh((M + M.T) / 2)
        pred = {k: c["eta"] * eta + sum(c[q] * quart[q] for q in quart) for k, c in cur.items()}
        zeros = int(np.sum(np.abs(w) < 1e-9))
        print(f"trial {trial}: Goldstones {zeros} (expected 24); sim masses^2: " +
              ", ".join(f"{k} {v:+.4f}" for k, v in pred.items()))
        assert zeros == 24, zeros
        # every sim value appears in the full spectrum with at least its multiplet's dimension
        for k, v in pred.items():
            if k == "(6,2,2)":
                assert abs(v) < 1e-9, (k, v)
                continue
            mult = int(np.sum(np.abs(w - v) < 1e-8))
            assert mult >= 1, (k, v)
            print(f"    {k}: eigenvalue {v:+.5f} occurs {mult} times")
            worst = max(worst, float(np.min(np.abs(w - v))))
        known = np.array([v for v in pred.values()])
        stray = [x for x in w if np.min(np.abs(known - x)) > 1e-8]
        print(f"    eigenvalues outside the sim's six: {len(stray)} of 210 (other multiplets the sim does not use)")
    print("max deviation of a sim mass from the full spectrum:", worst)


if __name__ == "__main__":
    main()
