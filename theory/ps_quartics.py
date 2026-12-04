"""The quartic potential of Pati-Salam's light sector (Phi = (1,2,2), Delta = (10bar,1,3)) and its one-loop running.

Invariants (all couplings real, V = sum_i lam_i I_i):
  I_0 = (phi^2/2)^2                         the bidoublet's quartic (the SM Higgs's lambda)
  I_1 = (phi^2/2) (Delta^dag Delta)         the portal between them
  I_2..I_6                                  the five quartics of Delta alone
The count is not assumed: Sym^2(10 x 3) = (35,1) + (35,5) + (20',1) + (20',5) + (45,3) holds five SU(4) x SU(2)_R
irreps, so five independent (2,2) quartics exist; they are chosen from the pool of all pairings of the index slots,
by rank (pool_rank). Phi is real, so phi_{i alpha} phi_{i beta} is proportional to delta_{alpha beta}: one portal only.
"""
import itertools
import os
import sys

import jax
import jax.numpy as jnp
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ps_fields as F  # noqa: E402
import quartic_engine as Q  # noqa: E402


def delta_tensor(x):
    """T from the 60 reals of Delta (x then y)."""
    z = (x[:30] + 1j * x[30:]) / jnp.sqrt(2.0)
    return F.tensor_from_z(z)


def _pairing_invariant(perm4, perm2):
    """sum over indices of conj(T1) T2 conj(T3) T4 with the SU(4) index pairs matched by perm4 and the SU(2) ones by perm2.
    Slot s in (0..3): s = 0, 2 are conjugates (carry upper indices), 1, 3 are Delta's (lower). Each slot has 2 indices of
    SU(4) and 2 of SU(2)_R; a pairing sends every lower index to an upper one (4 lower, 4 upper)."""
    letters = "abcdefghijklmnop"

    def build(perm, base):
        # lower index positions: slot 1 (2), slot 3 (2) -> 4 labels; upper: slot 0, slot 2 -> labels permuted
        lower = [chr(ord(base) + k) for k in range(4)]                 # for slots 1 and 3
        upper = [lower[p] for p in perm]                     # slots 0 and 2
        return upper[:2], lower[:2], upper[2:], lower[2:]
    u4 = build(perm4, "a")
    u2 = build(perm2, "e")
    subs = []
    for slot in range(4):
        subs.append("".join(u4[slot]) + "".join(u2[slot]))
    return ",".join(subs) + "->"


def make_invariant_from_pairing(perm4, perm2):
    spec = _pairing_invariant(perm4, perm2)

    def inv(x):
        T = delta_tensor(x)
        return jnp.einsum(spec, jnp.conj(T), T, jnp.conj(T), T).real
    return inv


def pool():
    perms = list(itertools.permutations(range(4)))
    return [(p4, p2) for p4 in perms for p2 in perms]


def pool_rank(n_samples=40, seed=0, subset=None):
    """The rank of the pool of pairing invariants on random Delta, and the indices of an independent subset."""
    rng = np.random.default_rng(seed)
    pts = jnp.asarray(rng.normal(size=(n_samples, 60)))
    funcs = pool() if subset is None else subset
    cols = []
    for p4, p2 in funcs:
        f = make_invariant_from_pairing(p4, p2)
        cols.append(np.asarray(jax.vmap(f)(pts)))
    M = np.stack(cols, axis=1)
    u, s, vt = np.linalg.svd(M, full_matrices=False)
    rank = int(np.sum(s > 1e-9 * s[0]))
    # greedy independent subset (Gram-Schmidt on the columns)
    chosen, basis = [], []
    for j in range(M.shape[1]):
        v = M[:, j].copy()
        for b in basis:
            v -= b * np.dot(b, v)
        nrm = np.linalg.norm(v)
        if nrm > 1e-9 * np.linalg.norm(M[:, j]):
            basis.append(v / nrm)
            chosen.append(j)
        if len(chosen) == rank:
            break
    return rank, chosen, funcs


# the five Delta invariants, chosen by rank from the pool of pairings (pool_rank on the 144 pairings with the first six SU(2)
# pairings has rank 5, as the representation count says; the full pool of 576 is checked in tests/test_review.py)
_PERMS = list(itertools.permutations(range(4)))
_SUB = [(p4, p2) for p4 in _PERMS for p2 in _PERMS[:6]]
DELTA_PAIRINGS = [_SUB[j] for j in (0, 2, 12, 14, 96)]
NAMES = ("lam_Phi", "lam_portal", "lam_D1", "lam_D2", "lam_D3", "lam_D4", "lam_D5")


def invariants():
    dl = [make_invariant_from_pairing(*pr) for pr in DELTA_PAIRINGS]
    i0 = lambda p: (jnp.dot(p[:4], p[:4]) / 2) ** 2
    i1 = lambda p: (jnp.dot(p[:4], p[:4]) / 2) * jnp.sum(jnp.abs(delta_tensor(p[4:])) ** 2)
    return [i0, i1] + [(lambda f: (lambda p: f(p[4:])))(f) for f in dl]


UNIT = None


def unit_generators():
    """theta_A with unit couplings, and the index ranges of the three groups (SU(4): 15, SU(2)_L: 3, SU(2)_R: 3)."""
    global UNIT
    if UNIT is None:
        UNIT = F.all_generators(1.0, 1.0, 1.0)
    return UNIT


def build_beta(n_pts=16, seed=5):
    """A jitted function (lam[7], g[3], y2phi, ybox) -> 7 betas (16 pi^2 d lam_i / d t), fitted on fixed random points."""
    inv = invariants()
    th0 = jnp.asarray(unit_generators())
    gscale = jnp.concatenate([jnp.full(15, 0.0), jnp.zeros(3), jnp.zeros(3)])   # placeholder for shape
    rng = np.random.default_rng(seed)
    pts = jnp.asarray(rng.normal(size=(n_pts, 64)))
    cols = jnp.stack([jax.vmap(I)(pts) for I in inv], axis=1)
    pinv = jnp.linalg.pinv(cols)

    def V(phi, lam):
        return sum(l * I(phi) for l, I in zip(lam, inv))

    def beta_V(phi, lam, g, y2phi, ybox):
        th = th0 * jnp.concatenate([jnp.full(15, g[0]), jnp.full(3, g[1]), jnp.full(3, g[2])])[:, None, None]
        s2 = -jnp.einsum("Aab,Abc->ac", th, th)
        anti = jnp.einsum("Aab,Bbc->ABac", th, th) + jnp.einsum("Bab,Abc->ABac", th, th)
        Vf = lambda p: V(p, lam)
        h = jax.hessian(Vf)(phi)
        gr = jax.grad(Vf)(phi)
        y2 = jnp.concatenate([jnp.full(4, y2phi), jnp.zeros(60)])
        mv = jnp.einsum("a,ABab,b->AB", phi, anti, phi)
        box = -ybox * (jnp.dot(phi[:4], phi[:4]) / 2) ** 2
        return 0.5 * jnp.sum(h * h) - 3 * jnp.dot(s2 @ phi, gr) + jnp.dot(y2 * phi, gr) + 3.0 / 8.0 * jnp.sum(mv * mv) + box

    @jax.jit
    def beta(lam, g, y2phi, ybox):
        vals = jax.vmap(lambda p: beta_V(p, lam, g, y2phi, ybox))(pts)
        return pinv @ vals, jnp.max(jnp.abs(cols @ (pinv @ vals) - vals)) / jnp.maximum(jnp.max(jnp.abs(vals)), 1e-300)
    return beta, inv


def beta_coefficients(beta=None):
    """beta_i = E_ijk lam_j lam_k + sum_G g_G^2 B^G_ij lam_j + y2 B^Y_ij lam_j + sum_{G<=H} g_G^2 g_H^2 A^{GH}_i + ybox A^Y_i,
    every array read off the engine exactly (the quartic part is homogeneous of degree 2 in lam, the rest of degree 1 or 0)."""
    beta = beta or build_beta()[0]
    n = 7
    z = jnp.zeros(3)

    def b(lam, g=z, y2=0.0, yb=0.0):
        return np.asarray(beta(jnp.asarray(lam, dtype=float), jnp.asarray(g, dtype=float), y2, yb)[0])
    eye = np.eye(n)
    E = np.zeros((n, n, n))
    d = [b(eye[i]) for i in range(n)]
    for i in range(n):
        E[:, i, i] = d[i]
        for j in range(i + 1, n):
            E[:, i, j] = E[:, j, i] = (b(eye[i] + eye[j]) - d[i] - d[j]) / 2
    quad = lambda lam: np.einsum("ijk,j,k->i", E, lam, lam)
    BG, AGG = [], []
    for k in range(3):
        g = np.zeros(3)
        g[k] = 1.0
        a0 = b(np.zeros(n), g)
        AGG.append(a0)
        BG.append(np.stack([b(eye[j], g) - a0 - quad(eye[j]) for j in range(n)], axis=1))
    AGH = {}
    for k, l in ((0, 1), (0, 2), (1, 2)):
        g = np.zeros(3)
        g[k] = g[l] = 1.0
        AGH[(k, l)] = b(np.zeros(n), g) - AGG[k] - AGG[l]
    BY = np.stack([b(eye[j], z, 1.0) - quad(eye[j]) for j in range(n)], axis=1)
    AY = b(np.zeros(n), z, 0.0, 1.0)
    return {"E": E, "BG": BG, "BY": BY, "AGG": AGG, "AGH": AGH, "AY": AY}


def beta_from_coefficients(co, lam, g, y2, ybox):
    g2 = np.asarray(g) ** 2
    out = np.einsum("ijk,j,k->i", co["E"], lam, lam) + y2 * co["BY"] @ lam + ybox * co["AY"]
    for k in range(3):
        out = out + g2[k] * (co["BG"][k] @ lam) + g2[k] ** 2 * co["AGG"][k]
    for (k, l), a in co["AGH"].items():
        out = out + g2[k] * g2[l] * a
    return out


COEFFS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ps_quartic_coefficients.json")


def _to_json(co):
    return {"E": co["E"].tolist(), "BG": [m.tolist() for m in co["BG"]], "BY": co["BY"].tolist(),
            "AGG": [a.tolist() for a in co["AGG"]], "AGH": {f"{k}{l}": a.tolist() for (k, l), a in co["AGH"].items()},
            "AY": co["AY"].tolist()}


def load_coefficients(path=COEFFS):
    import json
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    return {"E": np.array(d["E"]), "BG": [np.array(m) for m in d["BG"]], "BY": np.array(d["BY"]),
            "AGG": [np.array(a) for a in d["AGG"]], "AGH": {(int(k[0]), int(k[1])): np.array(a) for k, a in d["AGH"].items()},
            "AY": np.array(d["AY"])}


if __name__ == "__main__":
    if "--coefficients" in sys.argv:
        import json
        co = beta_coefficients()
        for key in ("E", "BY", "AY"):
            co[key] = np.round(co[key], 9) + 0.0
        co["BG"] = [np.round(m, 9) + 0.0 for m in co["BG"]]
        co["AGG"] = [np.round(a, 9) + 0.0 for a in co["AGG"]]
        co["AGH"] = {k: np.round(a, 9) + 0.0 for k, a in co["AGH"].items()}
        with open(COEFFS, "w", encoding="utf-8") as fh:
            json.dump(_to_json(co), fh, indent=0)
        print("wrote", COEFFS)
