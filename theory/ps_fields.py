"""The scalar fields of Pati-Salam's light sector above M_I as real fields, with their gauge generators.

Phi = (1,2,2): the bidoublet of the 10, a real 4-vector of SO(4) = SU(2)_L x SU(2)_R.
Delta = (10bar,1,3): the 126's triplet, T_{ab,alpha beta} symmetric in the two SU(4) indices and in the two SU(2)_R
indices, 30 complex components z = (x + i y)/sqrt2, canonically normalized (sum over all indices of |T|^2 = sum |z|^2).
Generators: SU(4) (15, on both indices), SU(2)_L (3, on Phi), SU(2)_R (3, on Phi's second index and on Delta's triplet).
Couplings g4, g2L, g2R are put into the real antisymmetric matrices theta_A acting on the 64 real fields
(Phi: 4, then Delta: x_1..x_30, y_1..y_30).
"""
import itertools

import jax
import numpy as np

jax.config.update("jax_enable_x64", True)

SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]


def su4_generators():
    """15 Hermitian, tr(t_A t_B) = delta/2: the Gell-Mann matrices of SU(3) embedded, plus the 6 mixing with the 4th and the
    diagonal B - L-like one."""
    gens = []
    for i, j in itertools.combinations(range(4), 2):
        for k in (0, 1):
            m = np.zeros((4, 4), complex)
            if k == 0:
                m[i, j] = m[j, i] = 0.5
            else:
                m[i, j], m[j, i] = -0.5j, 0.5j
            gens.append(m)
    for n in range(1, 4):
        d = np.zeros(4)
        d[:n] = 1
        d[n] = -n
        gens.append(np.diag(d / np.sqrt(2 * n * (n + 1))).astype(complex))
    return gens


PAIRS4 = [(a, b) for a in range(4) for b in range(a, 4)]      # 10 SU(4) pair indices
PAIRS2 = [(a, b) for a in range(2) for b in range(a, 2)]      # 3 SU(2) pair indices
BASIS = [(p, q) for p in PAIRS4 for q in PAIRS2]              # 30 complex fields


def tensor_from_z(z):
    """T[a,b,al,be] from the 30 complex components (z_{(ab)(al be)}), symmetric, canonical normalization."""
    import jax.numpy as jnp
    T = jnp.zeros((4, 4, 2, 2), dtype=complex)
    for n, ((a, b), (al, be)) in enumerate(BASIS):
        c = (1 / np.sqrt(2) if a != b else 1.0) * (1 / np.sqrt(2) if al != be else 1.0)
        for (i, j) in {(a, b), (b, a)}:
            for (k, l) in {(al, be), (be, al)}:
                T = T.at[i, j, k, l].set(c * z[n])
    return T


def _hermitian_on_z(act):
    """The 30 x 30 Hermitian matrix of a generator given as a map on tensors T -> T' (linear): Q_{nm} = <n|act|m>."""
    Q = np.zeros((30, 30), complex)
    basis = []
    for n in range(30):
        z = np.zeros(30, complex)
        z[n] = 1
        basis.append(np.asarray(tensor_from_z(z)))
    for m in range(30):
        out = act(basis[m])
        for n in range(30):
            Q[n, m] = np.sum(basis[n].conj() * out)
    return Q


def delta_generators():
    """Hermitian 30 x 30 matrices: SU(4) (15), SU(2)_R (3). delta T = i eps (t T + T t^T) on each pair of indices."""
    su4, su2 = [], []
    for t in su4_generators():
        su4.append(_hermitian_on_z(lambda T, t=t: np.einsum("ac,cbij->abij", t, T) + np.einsum("bc,acij->abij", t, T)))
    for s in SIG:
        h = s / 2
        su2.append(_hermitian_on_z(lambda T, h=h: np.einsum("ic,abcj->abij", h, T) + np.einsum("jc,abic->abij", h, T)))
    return su4, su2


def real_rep_complex(Q):
    """Real antisymmetric 60 x 60 for a Hermitian Q acting as delta z = i Q z, on (x_1..x_n, y_1..y_n)."""
    A, B = Q.real, Q.imag
    return np.block([[-B, -A], [A, -B]])


def so4_generators():
    """SU(2)_L and SU(2)_R on the real 4-vector (selfdual / anti-selfdual 't Hooft matrices, J = (1/2) eta)."""
    eta = np.zeros((3, 4, 4))
    etab = np.zeros((3, 4, 4))
    for a in range(3):
        for b in range(3):
            for c in range(3):
                e = _eps(a, b, c)
                eta[a, b, c] = e
                etab[a, b, c] = e
        eta[a, a, 3], eta[a, 3, a] = 1, -1
        etab[a, a, 3], etab[a, 3, a] = -1, 1
    return 0.5 * eta, 0.5 * etab


def _eps(a, b, c):
    return (a - b) * (b - c) * (c - a) / 2


def all_generators(g4, g2l, g2r):
    """(21, 64, 64): the real antisymmetric theta_A of Phi (4) + Delta (60), couplings included."""
    su4, su2 = delta_generators()
    jl, jr = so4_generators()
    out = []
    for Q in su4:
        m = np.zeros((64, 64))
        m[4:, 4:] = g4 * real_rep_complex(Q)
        out.append(m)
    for a in range(3):
        m = np.zeros((64, 64))
        m[:4, :4] = g2l * jl[a]
        out.append(m)
    for a in range(3):
        m = np.zeros((64, 64))
        m[:4, :4] = g2r * jr[a]
        m[4:, 4:] = g2r * real_rep_complex(su2[a])
        out.append(m)
    return np.stack(out)
