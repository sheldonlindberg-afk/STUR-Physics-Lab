"""Gravity's push on the Yukawa coupling, computed from Feynman diagrams in a functional-RG scheme of one's choice.

Independent work, not peer reviewed. This is a one-loop diagram engine on flat space (Euclidean), built from the matter
actions (scalar, Dirac fermion, Yukawa coupling) expanded to second order in the metric fluctuation h, with Wick
contractions done numerically, Litim regulators for matter, and the scale derivative d~_t acting on each regulated
internal line in turn. It computes
    eta_phi, eta_psi   (the graviton-loop anomalous dimensions of the scalar and fermion)
    D_y                 (the graviton correction to the Yukawa vertex at zero momenta)
so that beta_y = y (eta_psi + eta_phi / 2) + y D_y + (pure matter terms), and gravity's push is
    G f_y = eta_psi + eta_phi / 2 + D_y        (Eichhorn-Held's normalisation: beta_y contains + G f_y y).
It also gives the quartic push for a quartic coupling with no metric in its vertex: beta_lambda contains + 2 eta_phi lambda.

Two settings:
  LINEAR: g = delta + h, graviton = TT mode + trace mode (gauge alpha = beta = 0), spectrally adjusted cutoff, any
          (mu_h, a, b, c, d, eta_h) of Eichhorn-Held 1705.02342. Used to VALIDATE the engine against their published
          D_y, D_eta_psi, D_eta_phi (which together give the f_y(Lambda) of 1707.01107 used elsewhere in the repo).
  EXP_FR: g = delta e^h (exponential split), physical gauge (beta -> -infinity, alpha -> 0: h is traceless, so
          sqrt(g) = 1 and the Yukawa and quartic vertices carry no graviton), graviton = TT mode + the traceless scalar
          sigma-mode s, with the f(R) Hessian and Type I Litim regulators of Alkofer-Saueressig 1802.00498 (the
          setting of theory/fR_gravity.py). Inputs: g_1, g_2 of the f(R) fixed point (phi(r) = (g_0 + g_1 r + g_2 r^2
          + ...)/(4 pi)^2), and the graviton RG adjustment (d~_t f'_k = 2 f'_k at the fixed point).
Momentum routing: the loop momentum q flows through the line carrying the regulator insertion (the other line carries
q shifted by the external momentum p); derivatives in p act on vertices, on graviton tensor structures and on the
direction of a regulated fermion propagator; regulated propagators are taken inside |q| < k (boundary shells of width
p dropped). This is the prescription that reproduces 1705.02342 exactly (found while validating: routing the external
momentum through the graviton for every insertion gave 72/1024 instead of their 117/1024 for one term).
The spin connection does not contribute at this order (its linear term is the totally antisymmetric part of
d h, zero for symmetric h; its quadratic term is odd in the loop momentum in the tadpole).
    python3 theory/yukawa_gravity.py > results/theory/yukawa_gravity.txt     (the validation)
"""
import math
import time

import numpy as np

K = 1.0  # the RG scale; everything dimensionless in units of k
DELTA = np.eye(4)


# ---------------------------------------------------------------- gamma matrices (Euclidean, Hermitian) ---------------
def _gammas():
    s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
    z = np.zeros((2, 2), complex)
    g = [np.block([[z, -1j * sk], [1j * sk, z]]) for sk in s]
    g.append(np.block([[z, np.eye(2)], [np.eye(2), z]]))
    return np.array(g)


GAM = _gammas()
assert all(np.allclose(GAM[a] @ GAM[b] + GAM[b] @ GAM[a], 2 * (a == b) * np.eye(4)) for a in range(4) for b in range(4))


def slash(v):
    """v: (..., 4) -> (..., 4, 4)."""
    return np.einsum("...m,mij->...ij", v, GAM)


# ---------------------------------------------------------------- expansions of metric functions to second order ------
def expansions(split):
    """First- and second-order coefficient tensors of the matrix functions the matter actions need, in the 16 entries
    of h: F(h)_{mn} = F0 + J_{mn,ab} h_ab + (1/2) H_{mn,ab,cd} h_ab h_cd. Returns dict name -> (J, H) for
    'ginv' (g^{mn}), 'sqrtg' (scalar, as J_{ab}, H_{ab,cd}) and 'E' (inverse vielbein e_a^mu, symmetric gauge)."""
    d = DELTA
    lin = np.einsum("ma,nb->mnab", d, d)                       # h_mn
    hh = np.einsum("ma,bc,dn->mnabcd", d, d, d) + np.einsum("mc,da,bn->mnabcd", d, d, d)   # Hessian of (h h)_mn
    t1 = np.einsum("ab->ab", d)                                # tr h
    tt = 2 * np.einsum("ab,cd->abcd", d, d)                    # Hessian of (tr h)^2
    s2 = 2 * np.einsum("ad,bc->abcd", d, d)                    # Hessian of tr(h h)
    if split == "linear":
        ginv = (-lin, 2 * hh / 2 * 1.0)                        # g^-1 = 1 - h + h h  (Hessian of h h is hh)
        ginv = (-lin, hh)
        sq = (0.5 * t1, 0.125 * tt - 0.25 * s2)                # sqrt(g) = 1 + t/2 + t^2/8 - s2/4
        E = (-0.5 * lin, 0.375 * hh)                           # (1 + h)^(-1/2) = 1 - h/2 + 3/8 h h
    elif split == "exp":
        ginv = (-lin, 0.5 * hh)                                # e^-h = 1 - h + h h / 2
        sq = (0.5 * t1, 0.125 * tt)                            # e^(t/2)
        E = (-0.5 * lin, 0.125 * hh)                           # e^(-h/2) = 1 - h/2 + h h / 8
    else:
        raise ValueError(split)
    return {"ginv": ginv, "sqrtg": sq, "E": E}


def times_sqrtg(F, sq):
    """(sqrt(g) F) to second order, F a matrix function with F0 = identity: J = J_F + J_s delta, H = H_F + H_s delta +
    (J_F J_s + J_s J_F) cross terms."""
    JF, HF = F
    Js, Hs = sq
    J = JF + np.einsum("mn,ab->mnab", DELTA, Js)
    H = HF + np.einsum("mn,abcd->mnabcd", DELTA, Hs) + np.einsum("mnab,cd->mnabcd", JF, Js) \
        + np.einsum("ab,mncd->mnabcd", Js, JF)
    return J, H


# ---------------------------------------------------------------- graviton modes --------------------------------------
def p_tt(l):
    """TT projector P_{mn,rs}(l), l: (..., 4) complex allowed."""
    ll = np.einsum("...m,...m->...", l, l)
    P = DELTA - np.einsum("...m,...n->...mn", l, l) / ll[..., None, None]
    return 0.5 * (np.einsum("...mr,...ns->...mnrs", P, P) + np.einsum("...ms,...nr->...mnrs", P, P)) \
        - np.einsum("...mn,...rs->...mnrs", P, P) / 3.0


def t_trace(l):
    shape = l.shape[:-1]
    return np.broadcast_to(np.einsum("mn,rs->mnrs", DELTA, DELTA) / 16.0, shape + (4, 4, 4, 4))


def t_sigma(l):
    """h_mn = -S_mn(l) s with S = l l / l^2 - delta / 4: tensor S_mn S_rs."""
    ll = np.einsum("...m,...m->...", l, l)
    S = np.einsum("...m,...n->...mn", l, l) / ll[..., None, None] - DELTA / 4.0
    return np.einsum("...mn,...rs->...mnrs", S, S)


class Linear:
    """1705.02342 setting: TT and trace modes, spectrally adjusted cutoff, couplings (g, mu_h, a, b, c, d, eta_h)."""
    split = "linear"

    def __init__(self, g, mu=0.0, a=0.0, b=0.0, c=0.0, d=0.0, eta_h=0.0):
        self.g, self.mu, self.a, self.b, self.c, self.d, self.eta = g, mu, a, b, c, d, eta_h

    def modes(self, l, qabs):
        """[(tensor(l), G, D)] for each mode, inside the regulated region (k = 1). Spectrally and RG adjusted cutoff
        (their eq. 13): R = [Gamma(k^2) - Gamma(l^2)] theta, d_t at fixed dimensionless (g, mu_h, a, b, c, d), so the
        dimensionful b-bar ~ k^-2, d-bar ~ k^-4 run inside R, and -eta_h R."""
        g, mu, a, b, c, d, eta = self.g, self.mu, self.a, self.b, self.c, self.d, self.eta
        x = np.einsum("...m,...m->...", l, l)
        k_tt = (1 + mu + b - d) / (32 * math.pi * g) * np.ones(x.shape)
        r_tt = ((1 - x) + b * (1 - x ** 2) - d * (1 - x ** 3)) / (32 * math.pi * g)
        dr_tt = (2 + b * (4 - 2 * (1 - x ** 2)) - d * (6 - 4 * (1 - x ** 3))) / (32 * math.pi * g) - eta * r_tt
        k_tr = -(3 + 2 * mu - 6 * (3 * a + b) + 6 * (3 * c + d)) / (256 * math.pi * g) * np.ones(x.shape)
        r_tr = -(3 * (1 - x) - 6 * (3 * a + b) * (1 - x ** 2) + 6 * (3 * c + d) * (1 - x ** 3)) / (256 * math.pi * g)
        dr_tr = -(6 - 6 * (3 * a + b) * (4 - 2 * (1 - x ** 2)) + 6 * (3 * c + d) * (6 - 4 * (1 - x ** 3))) \
            / (256 * math.pi * g) - eta * r_tr
        return [(p_tt(l), 1 / k_tt, -dr_tt / k_tt ** 2), (t_trace(l), 1 / k_tr, -dr_tr / k_tr ** 2)]


class ExpFR:
    """Exponential split, physical gauge, f(R) Hessian with Type I Litim regulators (Alkofer-Saueressig).
    f'_k = k^2 g1 / (16 pi^2), f''_k = 2 g2 / (16 pi^2); graviton RG adjustment: d_t f'_k = 2 f'_k (fixed point)."""
    split = "exp"

    def __init__(self, g1, g2, adjust=True, modes=("TT", "s")):
        self.f1 = g1 / (16 * math.pi ** 2)
        self.f2 = 2 * g2 / (16 * math.pi ** 2)
        self.adjust, self.which = adjust, modes

    def modes(self, l, qabs):
        """Inside |q| < k with |l| ~ |q|: TT: K = -f'/2 P_k = -f'/2; d_t R_TT = -1/2 d_t(f'_k R_k(l^2)) evaluated
        with R_k = 1 - l^2, d_t R_k = 2: -1/2 f' (2 (1 - l^2) [adjust] + 2). s-mode: K = (9/16) l^2 (f'' + f'/3),
        d_t R = (9/16) l^2 f'' 2."""
        ll = np.einsum("...m,...m->...", l, l)
        f1, f2 = self.f1, self.f2
        out = []
        if "TT" in self.which:
            kt = -0.5 * f1 * np.ones(ll.shape)
            drt = -0.5 * f1 * ((2 * (1 - ll) if self.adjust else 0) + 2)
            out.append((p_tt(l), 1 / kt, -drt / kt ** 2))
        if "s" in self.which:
            ks = 9 / 16 * ll * (f2 + f1 / 3)
            drs = 9 / 16 * ll * f2 * 2
            out.append((t_sigma(l), 1 / ks, -drs / ks ** 2))
        return out


# ---------------------------------------------------------------- quadrature on the 4-ball |q| < 1 --------------------
def ball_rule(nr=20, nchi=8, nth=8, nph=16):
    xr, wr = np.polynomial.legendre.leggauss(nr)
    Q = 0.5 * (xr + 1)
    wQ = 0.5 * wr * Q ** 3
    # chi in (0, pi), weight sin^2 chi: Gauss-Chebyshev of the second kind in x = cos chi
    j = np.arange(1, nchi + 1)
    xc = np.cos(j * np.pi / (nchi + 1))
    wc = np.pi / (nchi + 1) * np.sin(j * np.pi / (nchi + 1)) ** 2   # Gauss-Chebyshev II: f(x) sqrt(1-x^2) dx
    xt, wt = np.polynomial.legendre.leggauss(nth)                                          # cos theta
    ph = 2 * np.pi * np.arange(nph) / nph
    wp = 2 * np.pi / nph * np.ones(nph)
    C, T, F = np.meshgrid(xc, xt, ph, indexing="ij")
    W = np.einsum("i,j,k->ijk", wc, wt, wp)
    sc, st = np.sqrt(1 - C ** 2), np.sqrt(1 - T ** 2)
    n = np.stack([C, sc * T, sc * st * np.cos(F), sc * st * np.sin(F)], -1).reshape(-1, 4)
    W = W.reshape(-1)
    assert abs(W.sum() - 2 * math.pi ** 2) < 1e-10
    return Q, wQ, n, W


RULE = ball_rule()
NORM = 1 / (2 * math.pi) ** 4


def cauchy_coeff(fun, m, rho, npts=16):
    """Taylor coefficient of order m of fun(eps) (array-valued, analytic in |eps| <= rho) from a circle."""
    z = rho * np.exp(2j * np.pi * np.arange(npts) / npts)
    acc = 0
    for zi in z:
        acc = acc + fun(zi) * zi ** (-m)
    return acc / npts


# ---------------------------------------------------------------- the three quantities --------------------------------
def contract_mode(J1, T, J2):
    """J1_{..ab} T_{abcd} J2_{..cd} over the graviton indices, T: (N,4,4,4,4)."""
    return np.einsum("...ab,Nabcd,...cd->N...", J1, T, J2) if False else None


def eta_phi(model):
    """eta_phi = - d~_t (coefficient of p^2 in delta Z_phi), delta Z p^2 = p.<M2>.p - int_q G_phi(q) p M1 G_h(p-q) M1 p
    with M = sqrt(g) g^-1, q.q contracted on the second indices."""
    ex = expansions(model.split)
    J, H = times_sqrtg(ex["ginv"], ex["sqrtg"])
    Q, wQ, n, W = RULE
    e = np.array([1.0, 0, 0, 0])
    total = 0.0
    for qi, wq in zip(Q, wQ):
        q = qi * n                                            # (N, 4)

        def f(eps):
            p = eps * e
            l = p[None, :] - q
            res = 0
            # tadpole: <M2> = 1/2 H contracted with the graviton propagator at l (loop momentum, graviton only line)
            for T, G, D in model.modes(q, np.full(len(q), qi)):
                tad = 0.5 * np.einsum("mnabcd,Nabcd->Nmn", H, T)
                res = res + D * np.einsum("m,Nmn,n->N", p, tad, p)
            # bubble: - G_phi [p_m r_n J_{mn,ab}] T_{abcd}(l) [p_r r_s J_{rs,cd}], r the scalar momentum. The loop
            # momentum flows through the line carrying the regulator insertion: insertion on the scalar: r = q,
            # l = p - q; insertion on the graviton: l = -q, r = p + q.
            g_phi, d_phi = 1.0, -2.0                          # Litim: G = 1/k^2, -G d_tR G = -2/k^2
            v = np.einsum("m,Nn,mnab->Nab", p, q, J)
            for T, G, D in model.modes(l, np.full(len(q), qi)):
                res = res - G * d_phi * np.einsum("Nab,Nabcd,Ncd->N", v, T, v)
            r = p[None, :] + q
            v = np.einsum("m,Nn,mnab->Nab", p, r, J)
            for T, G, D in model.modes(-q, np.full(len(q), qi)):
                res = res - D * g_phi * np.einsum("Nab,Nabcd,Ncd->N", v, T, v)
            return res
        c2 = cauchy_coeff(f, 2, 0.25 * qi)
        total += wq * np.sum(W * c2.real)
    return -NORM * total


def fermion_vertex(J, mom):
    """-1/2 gamma^a J_{a mu, h-indices} mom_mu : (N, 4, 4 spinor, 4, 4 graviton)."""
    return -0.5 * np.einsum("aij,amxy,Nm->Nijxy", GAM, J, mom)


def eta_psi(model):
    """Sigma(p) = -gamma^a <M2_a^mu> p_mu - int_q X(p+q) G_psi(q) X(p+q) contracted with G_h(p-q); eta_psi = coefficient
    of pslash in d~_t Sigma. M = sqrt(g) E (inverse vielbein)."""
    ex = expansions(model.split)
    J, H = times_sqrtg(ex["E"], ex["sqrtg"])
    Q, wQ, n, W = RULE
    e = np.array([1.0, 0, 0, 0])
    total = 0.0
    for qi, wq in zip(Q, wQ):
        q = qi * n
        qs = slash(q)
        g_psi = -qs / (K * qi)                                 # regulated fermion propagator
        d_psi = qs / (K * qi)                                  # -G d_tR G

        def f(eps):
            p = eps * e
            l = p[None, :] - q
            res = 0
            for T, G, D in model.modes(q, np.full(len(q), qi)):
                tad = 0.5 * np.einsum("amxyzw,Nxyzw->Nam", H, T)
                res = res + D[:, None, None] * (-np.einsum("aij,Nam,m->Nij", GAM, tad, p))
            # insertion on the fermion: fermion q, graviton p - q
            X = fermion_vertex(J, p[None, :] + q)               # (N,4,4,4,4)
            for T, G, D in model.modes(l, np.full(len(q), qi)):
                XT = np.einsum("Nijab,Nabcd->Nijcd", X, T)
                res = res - G[:, None, None] * np.einsum("Nijcd,Njk,Nklcd->Nil", XT, d_psi, X)
            # insertion on the graviton: graviton -q, fermion r = p + q (regulated propagator -rslash / (k |r|))
            r = p[None, :] + q
            rr = np.sqrt(np.einsum("Nm,Nm->N", r, r))
            g_r = -slash(r) / (K * rr[:, None, None])
            X = fermion_vertex(J, p[None, :] + r)
            for T, G, D in model.modes(-q, np.full(len(q), qi)):
                XT = np.einsum("Nijab,Nabcd->Nijcd", X, T)
                res = res - D[:, None, None] * np.einsum("Nijcd,Njk,Nklcd->Nil", XT, g_r, X)
            return np.einsum("ji,Nij->N", GAM[0], res) / 4    # coefficient of gamma^1 (p along axis 1)
        c1 = cauchy_coeff(f, 1, 0.25 * qi)
        total += wq * np.sum(W * c1.real)
    return NORM * total


def d_yukawa(model):
    """Graviton corrections to the Yukawa vertex i y sqrt(g) phi psibar psi at zero momenta, divided by y:
    tadpole <sqrt(g)_2>, two bubbles (sqrt(g)_1 at the Yukawa vertex, kinetic vertex on a leg), the triangle (graviton
    between the legs), each under d~_t."""
    ex = expansions(model.split)
    J, H = times_sqrtg(ex["E"], ex["sqrtg"])
    Js, Hs = ex["sqrtg"]
    Q, wQ, n, W = RULE
    total = 0.0
    for qi, wq in zip(Q, wQ):
        q = qi * n
        qs = slash(q)
        g_psi = -qs / (K * qi)
        d_psi = qs / (K * qi)
        l = -q
        res = 0
        X = fermion_vertex(J, q)
        for T, G, D in model.modes(l, np.full(len(q), qi)):
            # tadpole
            res = res + D * 0.5 * np.einsum("abcd,Nabcd->N", Hs, T) * 1.0 + 0j
            # bubbles: - [ X G_psi (sqrt g)_1 + (sqrt g)_1 G_psi X ] contracted, projected on the identity
            Xs = np.einsum("Nijab,Nabcd,cd->Nij", X, T, Js)
            sX = np.einsum("ab,Nabcd,Nijcd->Nij", Js, T, X)
            for gp, gh in ((g_psi, D), (d_psi, G)):
                b = np.einsum("Nij,Nji->N", Xs, gp) + np.einsum("Nij,Nji->N", gp, sX)
                res = res - gh * b / 4
            # triangle: X G_psi G_psi X (the Yukawa vertex i y c in the middle; divide by i y c)
            XT = np.einsum("Nijab,Nabcd->Nijcd", X, T)
            for g1, g2, gh in ((g_psi, g_psi, D), (d_psi, g_psi, G), (g_psi, d_psi, G)):
                tri = np.einsum("Nijcd,Njk,Nkl,Nlmcd->Nim", XT, g1, g2, X)
                res = res + gh * np.einsum("Nii->N", tri) / 4
        total += wq * np.sum(W * np.real(res))
    return NORM * total


def push(model):
    ep, es, dy = eta_phi(model), eta_psi(model), d_yukawa(model)
    return {"eta_phi": ep, "eta_psi": es, "D_y": dy, "Gf_y": es + ep / 2 + dy, "Gf_lambda_eta": 2 * ep}


# ---------------------------------------------------------------- published values (1705.02342) ----------------------
def published(g, mu=0.0, a=0.0, b=0.0, c=0.0, d=0.0, eta_h=0.0):
    """D_y, D_eta_psi, D_eta_phi of Eichhorn-Held 1705.02342 eqs. (D.9)-(D.12) with their threshold integrals, times g."""
    def I(ntt, ntr, npsi, nphi, npw, skip=()):
        pre = 2 ** (8 * ntr + 5 * ntt - 3) * math.pi ** (ntr + ntt - 2) / (npw + 4) * (1 / (b - d + mu + 1)) ** ntt \
            * (1 / (18 * a + 6 * b - 18 * c - 6 * d - 2 * mu - 3)) ** ntr
        br = 0.0
        if "TT" not in skip:
            br += -2 * ntt * (2 * b * (npw + 6) * (npw + 10) - (npw + 8) * (3 * d * (npw + 6) - npw - 10)) \
                * (-eta_h + npw + 6) / ((npw + 6) * (npw + 8) * (npw + 10) * (b - d + mu + 1))
        if "Tr" not in skip:
            br += -6 * ntr * (-eta_h + npw + 6) * (12 * a * (npw + 6) * (npw + 10) + 4 * b * (npw + 6) * (npw + 10)
                                                   - (npw + 8) * (18 * c * (npw + 6) + 6 * d * (npw + 6) + npw + 10)) \
                / ((npw + 6) * (npw + 8) * (npw + 10) * (18 * a + 6 * b - 18 * c - 6 * d - 2 * mu - 3))
        if "psi" not in skip:
            br += -npsi * (npw + 5) / (npw + 5)
        if "phi" not in skip:
            br += -2 * nphi * (npw + 6) / (npw + 6)
        return pre * br
    dy = -5 / 4 * I(1, 0, 0, 0, 0) + 1 / 16 * I(0, 1, 0, 0, 0) - 3 / 16 * I(0, 1, 1, 0, 1) + (3 / 16) ** 2 * I(0, 1, 2, 0, 2)
    dpsi = 25 / 32 * I(1, 0, 0, 0, 0) - 3 / 128 * I(0, 1, 0, 0, 0) + 117 / 1024 * I(0, 1, 1, 0, 1, skip=("psi",)) \
        + 9 / 128 * I(0, 1, 1, 0, 1, skip=("Tr",))
    dphi = 1 / 64 * I(0, 1, 0, 1, 2)
    return {"D_y": g * dy, "eta_psi": g * dpsi, "eta_phi": g * dphi, "Gf_y": g * (dy + dpsi + dphi / 2)}


def main():
    t0 = time.time()
    lines, checks = [], []
    w = lines.append
    w("=" * 78)
    w("GRAVITY'S PUSH ON THE YUKAWA COUPLING: THE DIAGRAM ENGINE AND ITS VALIDATION")
    w("=" * 78)
    w("Linear split, TT + trace modes (gauge alpha = beta = 0), against Eichhorn-Held 1705.02342 (times g = 1):")
    w("  point (mu_h, a, b, c, d, eta_h)          quantity    engine        published")
    pts = [(0, 0, 0, 0, 0, 0), (-0.4, 0, 0, 0, 0, 0), (0.3, 0, 0, 0, 0, 0), (0.1, 0.05, 0.1, 0, 0, 0),
           (-0.2, 0, 0.15, 0.02, 0.03, 0), (0.2, 0, 0, 0, 0, 1.3), (0.0, -0.1, -0.05, 0.01, -0.02, -0.7)]
    for pt in pts:
        m = Linear(1.0, *pt)
        mine, ref = push(m), published(1.0, *pt)
        for key in ("eta_phi", "eta_psi", "D_y", "Gf_y"):
            ok = abs(mine[key] - ref[key]) < 1e-6 * (1 + abs(ref[key]))
            w(f"  {str(pt):38s}  {key:9s}  {mine[key]:+.9f}  {ref[key]:+.9f}  {'ok' if ok else 'MISMATCH'}")
            checks.append((f"{key} at {pt}", ok, f"{mine[key]:+.6e} vs {ref[key]:+.6e}"))
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    npass = sum(ok for _, ok, _ in checks)
    for name, ok, detail in checks:
        if not ok:
            w(f"  [FAIL] {name} ({detail})")
    w(f"  {npass}/{len(checks)} engine-vs-published comparisons agree to 1e-6")
    w("=" * 78)
    w(f"  {npass}/{len(checks)} checks pass")
    w("=" * 78)
    print("\n".join(lines))
    print(f"Elapsed: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
