"""An independent check of Part T10 (the 126's invariants at the 210's vev), written from the definitions with numpy.

The sim builds five matrices on the 252 five-forms by index bookkeeping (so10_126_mass_matrices). This script builds
the same five bilinears with einsum, straight from the formulas in T10's comment:
    norm  S*_ijklm S_ijklm
    cubic phi_ijkl S*_ijmno S_klmno
    D     (phi phi)_kl,mn S*_klopq S_mnopq,   (phi phi)_kl,mn = phi_ijkl phi_ijmn
    E     phi_ijkl phi_mnop S*_ijmnq S_klopq
    F     A_lm S*_lnopq S_mnopq,              A_lm = phi_ijkl phi_ijkm
at phi = the Pati-Salam singlet phi_6789 = 1, and compares them element by element with the sim's matrices.
    python3 tools/review_t10.py            (numpy needed; the repository needs it nowhere else)
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "sims"))
import so10_flavour as S  # noqa: E402


def antisym_basis(k):
    keys = list(itertools.combinations(range(10), k))
    E = np.zeros((len(keys),) + (10,) * k)
    for n, key in enumerate(keys):
        for p in itertools.permutations(range(k)):
            inv = sum(1 for a in range(k) for b in range(a + 1, k) if p[a] > p[b])
            E[(n,) + tuple(key[q] for q in p)] = -1 if inv % 2 else 1
    return keys, E


def matrices(E4, E5, phi):
    pp = np.einsum("ijkl,ijmn->klmn", phi, phi)
    A = np.einsum("ijkl,ijkm->lm", phi, phi)
    return A, {
        "norm": np.einsum("Xijklm,Yijklm->XY", E5, E5, optimize=True),
        "cubic": np.einsum("ijkl,Xijmno,Yklmno->XY", phi, E5, E5, optimize=True),
        "D": np.einsum("klmn,Xklopq,Ymnopq->XY", pp, E5, E5, optimize=True),
        "E": np.einsum("ijkl,mnop,Xijmnq,Yklopq->XY", phi, phi, E5, E5, optimize=True),
        "F": np.einsum("lm,Xlnopq,Ymnopq->XY", A, E5, E5, optimize=True)}


def main():
    _, E5 = antisym_basis(5)
    keys4, E4 = antisym_basis(4)
    worst = 0.0
    # (a) T10: the Pati-Salam singlet; (b) T13: the left-right vev, a mix of the singlet and the B-L direction
    for label, vev in (("Pati-Salam singlet", {S.PS_SINGLET_210: 1.0}), ("left-right vev (alpha = 0.6)", S.lr_210_vev(0.6))):
        phi = sum(c * E4[keys4.index(k)] for k, c in vev.items())
        A, mats = matrices(E4, E5, phi)
        sim = S.so10_126_mass_matrices(None if len(vev) == 1 else vev)
        for name, M in mats.items():
            N = np.zeros((252, 252))
            for (a, b), v in sim[name].items():
                N[a, b] = v
            d = np.abs(M - N).max()
            worst = max(worst, d)
            print(f"{label:28s} {name:6s} max |independent - sim| = {d:.2e}   (largest entry {np.abs(M).max():.2f})")
            assert d < 1e-9, (label, name)
        if len(vev) == 1:
            # T11: A_ij = phi_iklm phi_jklm is 6 v^2 on the four SO(4) indices and 0 on the six SO(6) ones
            assert np.allclose(A, np.diag([0.0] * 6 + [6.0] * 4)), np.diag(A)
            print("T11: A_ij = diag(0 x 6, 6 x 4) v^2, as the sim states")
    print("T10, T11 and T13's 126 matrices agree with the independent einsum construction to", worst)


if __name__ == "__main__":
    main()
