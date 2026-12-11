"""Two-loop quartic beta functions contracted with a field point: theory/general_rge.py's formulas without its tensors.

general_rge.py builds lambda_abcd and the generators as full tensors, which for PS+15's 482 real GUT scalars would hold
482^4 entries. A quartic beta is fixed by its values on field points, beta_V(z) = beta_abcd z^a z^b z^c z^d / 24, and
every gauge and gauge-scalar term contracts to objects of one field point: the potential's gradient v = V'(z), its
Hessian H = V''(z), the generators' action w_A = theta^A z (theta^A real antisymmetric, T^A = i theta^A hermitian) and
the Casimir matrix C = sum_A theta^A^T theta^A. Dictionary (V = lambda z^4 / 24): lambda_abcd z^b z^c z^d = 6 v_a,
lambda_abcd z^c z^d = 2 H_ab, z^T T^A T^C z = w_A . w_C. The term with lambda between two generator actions,
lambda_efgh w_e w_f, follows from gauge invariance: H(R z) = R H R^T for a rotation R = exp(e theta), so

    sum_A lambda_ghef w_Ae w_Af = sum_A [theta^A, [theta^A, H]] + (C z) . grad H,

and (C z) . grad H needs no new derivative where C is constant on blocks in which V is homogeneous (Euler):
((C z) . grad H)_gh = (kappa - C_g - C_h) H_gh, kappa the sum of the Casimirs over the invariant's legs.

Terms 1-15 of general_rge.Q2 (the g^6, g^4 lambda and g^2 lambda^2 terms) are evaluated here; the pure-scalar
lambda^3 terms (16-18) need lambda with three free indices and are computed only on the small check model; the
Yukawa terms (19-33) are not included. A simple gauge group with one coupling g is assumed (S2(S), S2(F) and C2(G)
proportional to the identity). The check model (SU(2) with a real triplet and a complex doublet, three quartics,
two Weyl doublets) is run through general_rge.py's full tensors and must agree term by term.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import general_rge as GR  # noqa: E402

Q1 = [float(x) for x in GR.Q1]
Q2 = [float(x) for x in GR.Q2]


def gauge_pieces(z, th):
    """w_A = theta^A z, the Gram matrix w_A . w_C, u[C, A] = theta^C w_A, the Casimir matrix."""
    w = np.einsum("Aab,b->Aa", th, z)
    gm = w @ w.T
    u = np.einsum("Cab,Ab->CAa", th, w)
    cas = np.einsum("Aba,Abc->ac", th, th)
    return w, gm, u, cas


def mul(sp, a, m):
    """theta^a @ m, through the sparse copy where one is given."""
    return sp[a] @ m if sp is not None else _TH[0][a] @ m


_TH = [None]


def two_loop(z, th, c2g, s2s, s2f, hs, vs, dhc, sp=None):
    """Coefficients of 24 * (16 pi^2)^2 beta_V^(2)(z) / 24 split by powers of g: returns (g6, g4[k], g2[k, l]), with
    beta_V^(2)(z) = g^6 g6 + g^4 sum_k c_k g4[k] + g^2 sum_kl c_k c_l g2[k, l] for V = sum_k c_k V_k.
    hs, vs: each V_k's Hessian and gradient at z; dhc: each (C z) . grad H_k; sp: theta^A as sparse matrices (optional)."""
    _TH[0] = th
    w, gm, u, cas = gauge_pieces(z, th)
    cz = cas @ z
    # g^6: terms 1-5
    r = np.einsum("CAa,EAa->CE", u, u)                                   # sum_A (theta^C w_A).(theta^E w_A)
    wc = np.einsum("Aab,b->Aa", th, cz)
    t1 = float(np.sum(gm * r))
    t2 = float(np.sum((wc @ w.T) * gm))
    sg = float(np.sum(gm * gm))
    g6 = (Q2[0] * t1 + Q2[1] * t2 + Q2[2] * c2g * sg + Q2[3] * s2s * sg + Q2[4] * s2f * sg) / 24
    # g^4 lambda: terms 6-12
    xa = np.einsum("AC,Cbc->Abc", gm, th)
    qm = sum(mul(sp, a, xa[a]) for a in range(len(th)))                  # sum_AC Gm[A, C] theta^A theta^C
    uu = u.reshape(-1, len(z))
    n = len(hs)
    g4 = np.zeros(n)
    for k in range(n):
        h, v = hs[k], vs[k]
        t6 = 2 * float(np.einsum("ia,ab,ib->", uu, h, uu, optimize=True))
        t7 = -2 * float(np.sum(qm * h.T))
        t8 = 2 * float(cz @ h @ cz)
        t9 = 6 * float((cas @ cz) @ v)
        base = 6 * float(cz @ v)
        g4[k] = (Q2[5] * t6 + Q2[6] * t7 + Q2[7] * t8 + Q2[8] * t9 + (Q2[9] * c2g + Q2[10] * s2s + Q2[11] * s2f) * base) / 24
    # g^2 lambda^2: terms 13-15
    wk = []
    for k in range(n):
        h = hs[k]
        sth = sum(mul(sp, a, mul(sp, a, h).T).T * -1 for a in range(len(th)))   # theta H theta = -(theta (theta H)^T)^T
        wk.append(-cas @ h - h @ cas - 2 * sth + dhc[k])
    g2 = np.zeros((n, n))
    for k in range(n):
        for l in range(n):
            t13 = -2 * float(np.sum(wk[k] * hs[l]))
            t14 = 4 * float(np.sum((hs[k] @ cas) * hs[l]))
            t15 = 2 * float(np.sum(dhc[k] * hs[l]))
            g2[k, l] = (Q2[12] * t13 + Q2[13] * t14 + Q2[14] * t15) / 24
    return g6, g4, g2


def one_loop(z, th, hs, vs):
    """The one-loop pieces the same way: (g4, g2[k], q[k, l]) with 16 pi^2 beta_V^(1) = g^4 g4 + g^2 sum c g2 + sum c c q."""
    w, gm, u, cas = gauge_pieces(z, th)
    cz = cas @ z
    g4 = Q1[0] * float(np.sum(gm * gm)) / 24
    g2 = np.array([Q1[1] * 6 * float(cz @ v) / 24 for v in vs])
    q = np.array([[Q1[2] * 4 * float(np.sum(hk * hl)) / 24 for hl in hs] for hk in hs])
    return g4, g2, q


def gauge_b2(c2g, fermions, scalars):
    """Two-loop coefficient of a simple group's coupling (Machacek-Vaughn, Yukawas left out):
    returns b2 in beta(g) = g^3 b1 / 16 pi^2 + g^5 b2 / (16 pi^2)^2. fermions: (index, Casimir) per Weyl multiplet;
    scalars: (index, Casimir) per real multiplet (a complex one counts twice its complex index)."""
    return -(34 / 3 * c2g ** 2 - sum((2 * c + 10 / 3 * c2g) * t for t, c in fermions)
             - sum((2 * c + c2g / 3) * t for t, c in scalars))


# ---------------------------------------------------------------- the check model: SU(2), real triplet + complex doublet
def check_model(seed=5):
    """Compares two_loop / one_loop on SU(2) (real triplet phi, complex doublet H, two Weyl doublets, three quartics)
    with general_rge.py's full tensors at random points: returns the largest relative deviation of each piece."""
    import jax
    import jax.numpy as jnp
    jax.config.update("jax_enable_x64", True)
    rng = np.random.default_rng(seed)
    eps = np.zeros((3, 3, 3))
    for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        eps[a, b, c], eps[a, c, b] = 1, -1
    sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]

    def realify(m):                                       # complex 2 x 2 acting on (re, im) stacked
        return np.block([[m.real, -m.imag], [m.imag, m.real]])
    n = 7                                                 # phi (3), H re (2), H im (2)
    th = np.zeros((3, n, n))
    for a in range(3):
        th[a, :3, :3] = -eps[a]
        th[a, 3:, 3:] = realify(1j * sig[a] / 2)
    g2v = 0.7
    c2g = 2.0
    tf = np.zeros((3, 4, 4), complex)
    for a in range(3):
        tf[a, :2, :2] = sig[a] / 2
        tf[a, 2:, 2:] = sig[a] / 2
    s2f = 2 * 2 * 0.5                                     # two Weyl doublets, doubled with their conjugates
    s2s = float(np.einsum("ab,ba->", th[0], -th[0]))      # Tr(T^1 T^1) over the real scalars

    def inv(k):
        def f(x):
            phi2 = jnp.sum(x[:3] ** 2)
            hh = jnp.sum(x[3:] ** 2) / 2
            return [phi2 ** 2, hh ** 2, phi2 * hh][k]
        return f
    c = rng.uniform(-1, 1, 3)
    fs = [inv(k) for k in range(3)]

    def vfun(x):
        return sum(c[k] * fs[k](x) for k in range(3))
    lam = np.asarray(jax.hessian(jax.hessian(vfun))(jnp.ones(n))) * 1.0
    m = GR.Model(1j * th, tf, np.full(3, g2v), np.full(3, c2g), lam, np.zeros((n, 4, 4)))
    b1, b2 = GR.quartic_beta(m, 2)
    dev = {"one": 0.0, "two": 0.0}
    for _ in range(4):
        z = rng.normal(size=n)
        zj = jnp.asarray(z)
        hs = [np.asarray(jax.hessian(f)(zj)) for f in fs]
        vs = [np.asarray(jax.grad(f)(zj)) for f in fs]
        _, _, _, cas = gauge_pieces(z, th)
        cz = cas @ z
        dhc = [np.asarray(jax.jvp(jax.hessian(f), (zj,), (jnp.asarray(cz),))[1]) for f in fs]
        g6, g4, g2 = two_loop(z, th, c2g, s2s, s2f, hs, vs, dhc)
        l3 = lam3(lam, z)
        mine2 = g2v ** 3 * g6 + g2v ** 2 * float(c @ g4) + g2v * float(c @ g2 @ c) + l3
        ref2 = float(np.einsum("abcd,a,b,c,d->", b2, z, z, z, z)) / 24
        o4, o2, oq = one_loop(z, th, hs, vs)
        mine1 = g2v ** 2 * o4 + g2v * float(c @ o2) + float(c @ oq @ c)
        ref1 = float(np.einsum("abcd,a,b,c,d->", b1, z, z, z, z)) / 24
        dev["one"] = max(dev["one"], abs(mine1 - ref1) / abs(ref1))
        dev["two"] = max(dev["two"], abs(mine2 - ref2) / abs(ref2))
        # Euler's form of (C z) . grad H: kappa = the legs' Casimirs (phi: 2, H: 3/4)
        cdiag = np.diag(cas)
        for k, kap in enumerate((4 * 2.0, 4 * 0.75, 2 * 2.0 + 2 * 0.75)):
            dev["euler"] = max(dev.get("euler", 0.0), float(np.max(np.abs(euler(hs[k], kap, cdiag) - dhc[k])))
                               / float(np.max(np.abs(dhc[k]))))
    return dev


def euler(h, kappa, cdiag):
    """(C z) . grad H for an invariant homogeneous on blocks of constant Casimir: (kappa - C_g - C_h) H_gh."""
    return (kappa - cdiag[:, None] - cdiag[None, :]) * h


def sm_b2():
    """The two-loop gauge coefficients of the SM's SU(2) and SU(3) (no Yukawas, no mixing): 35/6 and -26."""
    su2 = gauge_b2(2.0, [(0.5, 0.75)] * 12, [(1.0, 0.75)])
    su3 = gauge_b2(3.0, [(0.5, 4 / 3)] * 12, [])
    return su2, su3


def lam3(lam, z):
    """Terms 16-18 (pure scalar, lambda^3) from the full tensor: the check model only."""
    t16 = np.einsum("aefg,efgh,hbcd,a,b,c,d->", lam, lam, lam, z, z, z, z, optimize=True)
    t17 = np.einsum("abef,eghc,fghd,a,b,c,d->", lam, lam, lam, z, z, z, z, optimize=True)
    t18 = np.einsum("abef,efgh,ghcd,a,b,c,d->", lam, lam, lam, z, z, z, z, optimize=True)
    return float(Q2[15] * t16 + Q2[16] * t17 + Q2[17] * t18) / 24


if __name__ == "__main__":
    print(check_model(), sm_b2())
