"""The general two-loop beta functions of a renormalizable gauge theory, for quartic and Yukawa couplings, in tensor form.

The formulas are those of Poole and Thomsen (arXiv:1906.04625; earlier Machacek-Vaughn 1983-85 and Luo-Wang-Xiao 2003)
in the term-by-term layout of PyR@TE 3 (Sartore-Schienbein, arXiv:2007.12700, src/Core/BetaFunctions): real scalars
phi_a with V = lambda_abcd phi_a phi_b phi_c phi_d / 24, Weyl fermions doubled with their conjugates (psi, psi-bar), so
a fermion trace counts both, Yukawas -L = y^a_ij phi_a psi_i psi_j / 2 + h.c., gauge couplings G^AB = g_A^2 delta^AB.
Nothing here is specific to a model: a model is its generators, its quartic tensors and its Yukawa tensors. The
coefficient lists are checked, not trusted: the callers reproduce the Standard Model's two-loop betas (the
repository's quoted ones), the inert doublet's one-loop betas (theory/inert_running.py) and the O(N) model's
two-loop beta, -(3N + 14)/3, which separates the pure-scalar terms.

Each beta is returned as a tensor; `fit_polynomial` turns a coupling's beta into exact rational coefficients of its
monomials, so the running itself is a short polynomial and the tensors are evaluated only while fitting.
"""
import itertools
from fractions import Fraction

import numpy as np

# two-loop quartic coefficients (q2_1 .. q2_33) and one-loop (q1_1 .. q1_5), unsymmetrized, then 1/24 sum over perms
Q1 = (36, -12, 3, 2, -12)
Q2 = (324, -684, 646, -28, -32, 12, 60, 0, 6, Fraction(-143, 3), Fraction(11, 3), Fraction(10, 3), -18, 24, -18,
      Fraction(1, 3), -6, 0, -144, 60, 10, 0, -3, 0, 24, -48, 12, 0, -2, -3, 48, 24, 24)
# Yukawa (y1_1 .. y1_5; y2_1 .. y2_33), then (B_ij + B_ji)/2
Y1 = (0, -6, 2, 1, Fraction(1, 2))
Y2 = (Fraction(-21, 2), 12, 0, -3, Fraction(49, 4), Fraction(-1, 4), Fraction(-1, 2), Fraction(-97, 3), Fraction(11, 6),
      Fraction(5, 3), Fraction(1, 12), 12, 0, 6, -12, 10, 6, Fraction(5, 2), 9, Fraction(-1, 2), Fraction(-7, 2), 0,
      -2, 2, 0, -2, 0, Fraction(-1, 2), -2, Fraction(-1, 4), Fraction(-3, 4), -1, Fraction(-3, 4))


_PATHS = {}


def es(spec, *ops):
    """einsum along a pairwise path; numpy's default caps intermediates at the largest input's size, which forces
    six-index fermion chains into one naive loop."""
    key = (spec,) + tuple(o.shape for o in ops)
    if key not in _PATHS:
        _PATHS[key] = np.einsum_path(spec, *ops, optimize=("greedy", 2 ** 27))[0]
    return np.einsum(spec, *ops, optimize=_PATHS[key])


class Model:
    """ts[A] (n_s x n_s), tf[A] (n_w x n_w, left-handed Weyl), g2[A] (g_A^2 for each generator), c2g[A] (the adjoint
    Casimir of A's group), lam (n_s^4 quartic tensor), y (n_s x n_w x n_w, symmetric in the fermions)."""

    def __init__(self, ts, tf, g2, c2g, lam, y):
        n_w = tf.shape[1]
        self.ts = ts.astype(complex)
        z = np.zeros_like(tf, dtype=complex)
        self.t = np.block([[tf, z], [z, -tf.conj()]])                     # psi, psi-bar
        self.tt = self.tilde2(self.t)
        self.G = np.diag(g2).astype(complex)
        self.c2g_ = np.diag(c2g).astype(complex)
        self.l = lam.astype(complex)
        zy = np.zeros_like(y, dtype=complex)
        self.y = np.concatenate([np.concatenate([y, zy], 2), np.concatenate([zy, y.conj()], 2)], 1)
        self.yt = self.tilde2(self.y)
        self.n_w = n_w

    def tilde2(self, x):
        n = self.n_w if hasattr(self, "n_w") else x.shape[-1] // 2
        idx = np.r_[n:2 * n, 0:n]
        return x[..., idx, :][..., :, idx]


def _tensors(m):
    G, Ts, T, y, yt = m.G, m.ts, m.t, m.y, m.yt
    d = {}
    d["S2F"] = es("Aij,Bji->AB", T, T)
    d["S2S"] = es("Aij,Bji->AB", Ts, Ts)
    d["C2G"] = m.c2g_
    d["C2F"] = es("AB,Aik,Bkj->ij", G, T, T)
    d["C2Ft"] = m.tilde2(d["C2F"])
    d["Y2F"] = es("aik,akj->ij", y, yt)
    d["Y2Ft"] = m.tilde2(d["Y2F"])
    d["C2S"] = es("AB,Aac,Bcb->ab", G, Ts, Ts)
    d["Y2S"] = es("aij,bji->ab", y, yt)
    GC = es("AC,CD,DB->AB", G, d["C2G"], G)
    GS = es("AC,CD,DB->AB", G, d["S2S"], G)
    GF = es("AC,CD,DB->AB", G, d["S2F"], G)
    d["C2FG"] = es("AB,Aij,Bjk->ik", GC, T, T)
    d["C2FS"] = es("AB,Aij,Bjk->ik", GS, T, T)
    d["C2FF"] = es("AB,Aij,Bjk->ik", GF, T, T)
    d["Y2FCF"] = es("aij,jk,akl->il", y, d["C2F"], yt)
    d["Y2FCS"] = es("aij,bjk,ab->ik", y, yt, d["C2S"])
    d["Y2FYF"] = es("aij,jk,akl->il", y, d["Y2Ft"], yt)
    d["Y2FYFt"] = m.tilde2(d["Y2FYF"])
    d["Y2FYS"] = es("ab,aij,bjk->ik", d["Y2S"], y, yt)
    d["Y4F"] = es("aij,bjk,akl,blm->im", y, yt, y, yt)
    d["C2SG"] = es("AB,Aab,Bbc->ac", GC, Ts, Ts)
    d["C2SS"] = es("AB,Aab,Bbc->ac", GS, Ts, Ts)
    d["C2SF"] = es("AB,Aab,Bbc->ac", GF, Ts, Ts)
    d["Y2SCF"] = es("aij,jk,bki->ab", y, d["C2F"], yt)
    d["Y2SYF"] = es("aij,jk,bki->ab", y, d["Y2Ft"], yt)
    d["Y4S"] = es("aij,cjk,bkl,cli->ab", y, yt, y, yt)
    return d


def quartic_beta(m, loops):
    """(16 pi^2)^loops-normalized coefficient tensors: returns (beta1, beta2) of lambda_abcd."""
    G, Ts, T, y, yt, l = m.G, m.ts, m.t, m.y, m.yt, m.l
    d = _tensors(m)
    Tf = T
    C2S, Y2S = d["C2S"], d["Y2S"]
    TT = es("Aai,Cib->ACab", Ts, Ts)                                     # (Ts^A Ts^C)_ab
    q1 = [es("AB,CD,ACab,BDcd->abcd", G, G, TT, TT),
          es("ae,ebcd->abcd", C2S, l),
          es("abef,efcd->abcd", l, l),
          es("ae,ebcd->abcd", Y2S, l),
          es("aij,bjk,ckl,dli->abcd", y, yt, y, yt)]
    out = [sum(complex(c) * t for c, t in zip(Q1, q1))]
    if loops >= 2:
        T4 = es("Aai,Cij,Ejk,Bkb->ACEBab", Ts, Ts, Ts, Ts)                # (Ts^A Ts^C Ts^E Ts^B)_ab
        GCG = es("AC,CD,DB->AB", G, d["C2G"], G)
        GSG = es("AC,CD,DB->AB", G, d["S2S"], G)
        GFG = es("AC,CD,DB->AB", G, d["S2F"], G)
        q2 = [
            es("AB,CD,EF,ACEBab,DFcd->abcd", G, G, G, T4, TT),                                  # 1
            es("ai,AB,CD,ACib,BDcd->abcd", C2S, G, G, TT, TT),                                  # 2
            es("AB,CD,ACab,BDcd->abcd", G, GCG, TT, TT),                                        # 3
            es("AB,CD,ACab,BDcd->abcd", G, GSG, TT, TT),                                        # 4
            es("AB,CD,ACab,BDcd->abcd", G, GFG, TT, TT),                                        # 5
            es("AB,CD,ACae,BDbf,efcd->abcd", G, G, TT, TT, l),                                  # 6
            es("AB,CD,ACab,BDef,efcd->abcd", G, G, TT, TT, l),                                  # 7
            es("ae,bf,efcd->abcd", C2S, C2S, l),                                                # 8
            es("ae,ef,fbcd->abcd", C2S, C2S, l),                                                # 9
            es("ae,ebcd->abcd", d["C2SG"], l),                                                  # 10
            es("ae,ebcd->abcd", d["C2SS"], l),                                                  # 11
            es("ae,ebcd->abcd", d["C2SF"], l),                                                  # 12
            es("AB,Aae,Bbf,efgh,ghcd->abcd", G, Ts, Ts, l, l),                                  # 13
            es("abef,fg,egcd->abcd", l, C2S, l),                                                # 14
            es("ae,ebfg,fgcd->abcd", C2S, l, l),                                                # 15
            es("aefg,efgh,hbcd->abcd", l, l, l),                                                # 16
            es("abef,eghc,fghd->abcd", l, l, l),                                                # 17
            es("abef,efgh,ghcd->abcd", l, l, l),                                                # 18
            es("AB,CD,ACab,Dij,Bjk,ckl,dli->abcd", G, G, TT, m.tt, m.tt, y, yt),                # 19 (conjugate generators)
            es("ae,AB,CD,ACeb,BDcd->abcd", Y2S, G, G, TT, TT),                                  # 20
            es("ae,ebcd->abcd", d["Y2SCF"], l),                                                 # 21
            es("ae,ef,fbcd->abcd", C2S, Y2S, l),                                                # 22
            es("abef,fg,egcd->abcd", l, Y2S, l),                                                # 23
            es("aij,Ajk,bkl,clm,AB,Bmn,dni->abcd", y, Tf, yt, y, G, Tf, yt),                    # 24
            es("ae,eij,bjk,ckl,dli->abcd", C2S, y, yt, y, yt),                                  # 25
            es("aij,bjk,ckl,dlm,mi->abcd", y, yt, y, yt, d["C2F"]),                             # 26
            es("aij,ejk,bkl,fli,efcd->abcd", y, yt, y, yt, l),                                  # 27
            es("aij,bjk,ekl,fli,efcd->abcd", y, yt, y, yt, l),                                  # 28
            es("ae,ebcd->abcd", d["Y4S"], l),                                                   # 29
            es("ae,ebcd->abcd", d["Y2SYF"], l),                                                 # 30
            es("aij,bjk,ckl,elm,dmn,eni->abcd", y, yt, y, yt, y, yt),                           # 31
            es("aij,bjk,ekl,clm,dmn,eni->abcd", y, yt, y, yt, y, yt),                           # 32
            es("aij,bjk,ckl,dlm,mi->abcd", y, yt, y, yt, d["Y2F"]),                             # 33
        ]
        out.append(sum(complex(c) * t for c, t in zip(Q2, q2)))
    sym = []
    for b in out:
        s = sum(np.transpose(b, p) for p in itertools.permutations(range(4)))
        sym.append((s / 24).real)
    return sym


def yukawa_beta(m, loops):
    G, Ts, T, Tt, y, yt, l = m.G, m.ts, m.t, m.tt, m.y, m.yt, m.l
    d = _tensors(m)
    C2S, C2F, Y2S = d["C2S"], d["C2F"], d["Y2S"]
    y1 = [es("ba,bij->aij", C2S, y),
          es("kj,aik->aij", C2F, y),
          es("bik,akl,blj->aij", y, yt, y),
          es("aik,kj->aij", y, d["Y2Ft"]),
          es("ba,bij->aij", Y2S, y)]
    out = [sum(complex(c) * t for c, t in zip(Y1, y1))]
    if loops >= 2:
        y2 = [
            es("ba,cb,cij->aij", C2S, C2S, y),                       # 1
            es("ba,kj,bik->aij", C2S, C2F, y),                       # 2
            es("ik,lj,akl->aij", d["C2Ft"], C2F, y),                 # 3
            es("lj,kl,aik->aij", C2F, C2F, y),                       # 4
            es("ba,bij->aij", d["C2SG"], y),                         # 5
            es("ba,bij->aij", d["C2SS"], y),                         # 6
            es("ba,bij->aij", d["C2SF"], y),                         # 7
            es("aik,kj->aij", y, d["C2FG"]),                         # 8
            es("aik,kj->aij", y, d["C2FS"]),                         # 9
            es("aik,kj->aij", y, d["C2FF"]),                         # 10
            es("bij,cdea,bcde->aij", y, l, l),                       # 11
            es("bik,Akl,AB,blm,Bnj,amn->aij", y, T, G, yt, T, y),    # 12
            np.zeros_like(y),                                        # 13 (coefficient 0)
            es("bik,akl,bc,clj->aij", y, yt, C2S, y),                # 14
            es("ca,bik,ckl,blj->aij", C2S, y, yt, y),                # 15
            es("bik,kl,alm,bmj->aij", y, C2F, yt, y),                # 16
            es("bik,akl,blm,mj->aij", y, yt, y, C2F),                # 17
            es("ba,bij->aij", d["Y2SCF"], y),                        # 18
            es("ik,akj->aij", d["Y2FCS"], y),                        # 19
            es("ik,akj->aij", d["Y2FCF"], y),                        # 20
            es("aik,kl,lj->aij", y, d["Y2Ft"], C2F),                 # 21
            es("ba,cb,cij->aij", C2S, Y2S, y),                       # 22
            es("bcda,bik,ckl,dlj->aij", l, y, yt, y),                # 23
            es("bik,ckl,alm,bmn,cnj->aij", y, yt, y, yt, y),         # 24
            es("bik,akl,clm,bmn,cnj->aij", y, yt, y, yt, y),         # 25
            es("bik,ckl,alm,cmn,bnj->aij", y, yt, y, yt, y),         # 26
            es("ik,akj->aij", d["Y4F"], y),                          # 27
            es("ba,bij->aij", d["Y4S"], y),                          # 28
            es("bik,akl,lm,bmj->aij", y, yt, d["Y2F"], y),           # 29
            es("aik,kj->aij", y, d["Y2FYFt"]),                       # 30
            es("ba,bij->aij", d["Y2SYF"], y),                        # 31
            es("bik,bc,akl,clj->aij", y, Y2S, yt, y),                # 32
            es("ik,akj->aij", d["Y2FYS"], y),                        # 33
        ]
        out.append(sum(complex(c) * t for c, t in zip(Y2, y2)))
    return [(b + np.transpose(b, (0, 2, 1))) / 2 for b in out]


def project(beta, basis):
    """Coefficients c_k with beta = sum_k c_k basis_k (least squares) and the relative residual (closure)."""
    A = np.array([b.ravel() for b in basis]).T
    v = beta.ravel()
    c, *_ = np.linalg.lstsq(A, v, rcond=None)
    res = np.linalg.norm(A @ c - v) / max(np.linalg.norm(v), 1e-300)
    return c, res


def monomials(nvar, degree):
    return [p for p in itertools.product(range(degree + 1), repeat=nvar) if sum(p) == degree]


def fit_polynomial(f, nvar, degree, rng, max_den=4000, extra=20):
    """f(z) -> value, homogeneous of the given degree in z: exact rational coefficients by least squares on random
    points, rounded, and verified on fresh points (returns the coefficients and the largest relative miss)."""
    mons = monomials(nvar, degree)
    pts = rng.uniform(0.3, 1.3, size=(len(mons) + extra, nvar))
    A = np.array([[np.prod(z ** np.array(p)) for p in mons] for z in pts])
    v = np.array([f(z) for z in pts])
    c, *_ = np.linalg.lstsq(A, v, rcond=None)
    coef = {p: Fraction(x).limit_denominator(max_den) for p, x in zip(mons, c)}
    coef = {p: x for p, x in coef.items() if x != 0}
    test = rng.uniform(0.3, 1.3, size=(10, nvar))
    miss = max(abs(sum(float(x) * np.prod(z ** np.array(p)) for p, x in coef.items()) - f(z)) / max(abs(f(z)), 1e-12)
               for z in test)
    return coef, miss
