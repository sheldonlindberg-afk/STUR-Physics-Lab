"""One-loop beta functions of the SO(10) 210's four quartic couplings, from the general formula.

For real scalars phi_a with V = lambda_abcd phi^4/24 and real antisymmetric generators theta^A (gauge coupling folded
in), Machacek-Vaughn's one-loop quartic beta function reads, in functional form,

    16 pi^2 beta_V(phi) = 1/2 Tr[V''(phi)^2] + 3/2 sum_AB (phi theta^A theta^B phi)^2 - 3 (C phi) . grad V,
    C = sum_A theta^A^T theta^A (C2 on an irreducible representation),

(Yukawa terms absent: the 210 has no Yukawa coupling to the 16s). The 210's quartic part is V = sum_a lambda_a Q_a/576
in Part T9's invariants (unified/so10_ps15.py), its canonical real fields the 210 independent components phi_ijkl,
i < j < k < l (T9's mass term is -mu^2 S2/48 = -mu^2/2 sum phi_a^2). beta_V is evaluated with jax's exact Hessians at
random field points and projected onto the four invariants; that the projection closes (the residual) checks that the
four are complete. The same code is run on the SM Higgs doublet and must give the known beta_lambda.

Generators: SO(10)'s (ij) generator acts on the 10 as (delta_ik delta_jl - delta_il delta_jk)/sqrt(2), so Tr_10 = 1
(T9's normalization, index 1 on the 10); on the 210 its index is 56 and its Casimir 12 (both checked).
"""
import itertools
import math
import os
import sys

import numpy as np

import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

HERE = os.path.dirname(os.path.abspath(__file__))
KEYS = list(itertools.combinations(range(10), 4))


def _perm_sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def embedding():
    """E[a, i, j, k, l]: the full antisymmetric tensor of the independent component a."""
    e = np.zeros((len(KEYS), 10, 10, 10, 10))
    for a, key in enumerate(KEYS):
        for p in itertools.permutations(range(4)):
            e[(a,) + tuple(key[q] for q in p)] = _perm_sign(p)
    return jnp.asarray(e)


E = embedding()


def invariants(phi):
    """T9's S2, C, Q1-Q4 of the 210 vector phi (jax; equal to so10_210_invariants on the same components)."""
    f = jnp.einsum("a,aijkl->ijkl", phi, E)
    s2 = jnp.sum(f * f)
    a = jnp.einsum("ijkl,ijkm->lm", f, f)
    b = jnp.einsum("ijkl,ijmn->klmn", f, f)
    return {"S2": s2, "C": jnp.einsum("ijkl,klmn,mnij->", f, f, f), "Q1": s2 * s2, "Q2": jnp.sum(a * a.T),
            "Q3": jnp.einsum("klmn,mnkl->", b, b), "Q4": jnp.einsum("klmn,kmln->", b, b)}


def quartic(lam):
    return lambda phi: sum(lam[k] * invariants(phi)[q] for k, q in enumerate(("Q1", "Q2", "Q3", "Q4"))) / 576


def generators_210():
    """theta^A on the 210 (real antisymmetric 210 x 210), A = (i < j), Tr_10 normalization 1."""
    e = np.asarray(E)
    idx = tuple(np.array(KEYS).T)
    out = []
    for i, j in itertools.combinations(range(10), 2):
        t = np.zeros((10, 10))
        t[i, j], t[j, i] = 1 / math.sqrt(2), -1 / math.sqrt(2)
        # (theta phi)_ijkl = sum over the four slots of t acting on that index, for every component a at once
        g = (np.einsum("im,amjkl->aijkl", t, e) + np.einsum("jm,aimkl->aijkl", t, e)
             + np.einsum("km,aijml->aijkl", t, e) + np.einsum("lm,aijkm->aijkl", t, e))
        out.append(g[(slice(None),) + idx].T)            # [b, a]: component b of theta acting on unit vector a
    return np.array(out)


def beta_functional(vfun, thetas, phi):
    """16 pi^2 beta_V at phi: 1/2 Tr V''^2 + 3/2 sum (phi th th phi)^2 - 3 (C phi).grad V (thetas include g)."""
    h = jax.hessian(vfun)(phi)
    grad = jax.grad(vfun)(phi)
    u = jnp.einsum("Aab,b->Aa", thetas, phi)
    gram = u @ u.T
    c_phi = jnp.einsum("Aba,Abc,c->a", thetas, thetas, phi)
    return 0.5 * jnp.trace(h @ h) + 1.5 * jnp.sum(gram * gram) - 3 * jnp.dot(c_phi, grad)


def project(fun, basis_funs, dim, n_pts, seed):
    """Least-squares coefficients of fun(phi) in the span of basis_funs(phi), and the relative residual."""
    rng = np.random.default_rng(seed)
    rows, rhs = [], []
    for _ in range(n_pts):
        phi = jnp.asarray(rng.normal(size=dim))
        rows.append([float(b(phi)) for b in basis_funs])
        rhs.append(float(fun(phi)))
    a, b = np.array(rows), np.array(rhs)
    coef, *_ = np.linalg.lstsq(a, b, rcond=None)
    return coef, float(np.max(np.abs(a @ coef - b)) / np.max(np.abs(b)))


def sm_check():
    """The same functional on the SM Higgs (4 real fields): beta_lambda for V = lambda (H^dag H)^2 must be
    24 lambda^2 - lambda (9 g^2 + 3 g'^2) + 3/8 (2 g^4 + (g^2 + g'^2)^2)."""
    sys.path.insert(0, HERE)
    import sm_models as M  # noqa: E402
    lam, g, gp = 0.13, 0.65, 0.36
    ts = np.zeros((4, 4, 4), dtype=complex)
    M.doublet_block(ts, 0, 0.5)
    th = np.array([np.real(t / 1j) for t in ts])
    th = jnp.asarray(np.array([gp * th[0], g * th[1], g * th[2], g * th[3]]))

    def hh(phi):
        return 0.5 * jnp.sum(phi * phi)                      # H^dag H for H = (Pi + i Sigma)/sqrt2
    beta = project(lambda p: beta_functional(lambda q: lam * hh(q) ** 2, th, p), [lambda p: hh(p) ** 2], 4, 6, 3)
    expect = 24 * lam ** 2 - lam * (9 * g ** 2 + 3 * gp ** 2) + 3 / 8 * (2 * g ** 4 + (g ** 2 + gp ** 2) ** 2)
    return beta[0][0], expect, beta[1]


def coefficients(n_pts=10, seed=20261207):
    """beta_a(lambda, g) = sum_{b<=c} M[a][(b,c)] lambda_b lambda_c - 3 C2 * 4 g^2 lambda_a + K[a] g^4 (each 16 pi^2 x)."""
    thetas = jnp.asarray(generators_210())
    basis = [lambda p, q=q: invariants(p)[q] / 576 for q in ("Q1", "Q2", "Q3", "Q4")]
    zero = jnp.zeros_like(thetas)
    res = 0.0

    def proj(lam, th):
        nonlocal res
        c, r = project(lambda p: beta_functional(quartic(lam), th, p), basis, 210, n_pts, seed)
        res = max(res, r)
        return c
    unit = np.eye(4)
    sq = {b: proj(unit[b], zero) for b in range(4)}
    m = {}
    for b in range(4):
        m[(b, b)] = sq[b]
        for c in range(b + 1, 4):
            m[(b, c)] = proj(unit[b] + unit[c], zero) - sq[b] - sq[c]
    k = proj(np.zeros(4), thetas)
    lin = proj(unit[0], thetas) - sq[0] - k                 # the gauge-quartic term for lambda_1 = 1, g = 1
    tr = float(np.einsum("Aab,Aab->", thetas, thetas))
    cas = np.einsum("Aba,Abc->ac", thetas, thetas)
    off = float(np.max(np.abs(cas - np.diag(np.diag(cas)))))
    return {"M": m, "K": k, "lin": lin, "index_210": tr / 45, "casimir": (float(np.min(np.diag(cas))),
            float(np.max(np.diag(cas))), off), "residual": res}


if __name__ == "__main__":
    print(sm_check())
    print(coefficients())
