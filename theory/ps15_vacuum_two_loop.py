"""PS+15's vacuum at M_I at two loops, with the right-handed neutrinos, read as 'no deeper point' (registered before
any run).

QUESTION. theory/ps15_threshold_neutrinos_fine.py leaves 41 of T15h's 381 potentials that keep the neutrinos and the proton,
all with lambda_SM(M_I) = -0.0023 to -0.0015: negative, so the strict vacuum condition (lambda_SM(M_I) > 0, MS-bar) fails,
and Part U trades the neutrino row at the vacuum's one-loop theory error (+/- 1/16 pi^2). Three things could decide it:
  (1) the reading. lambda(M_I) > 0 is a scheme statement. The physical condition, independent of the gauge because it
      concerns the potential's values at its extrema (Nielsen; Buttazzo et al. 2013), is that no field value lies below
      the vacuum. The earlier scripts took the light SM's W, Z and top off the potential (the MS-bar reading).
  (2) the right-handed neutrinos: on these potentials M_R,3 ~ 2-3 M_I and the third family's Dirac Yukawa is 1.06-1.21
      times the top's (theory/ps15_neutrino_yukawas.py): a one-loop effect at M_I both earlier scripts left out.
  (3) two loops: the general two-loop effective potential (Martin 2002) of the theory at M_I.

THE THEORY AT M_I. Units M_I = M_WR = mu = 1. theory/ps15_mi_matching.py's scalars (the bidoublet Phi and the 126's triplet
Delta: 64 real fields, seven quartics, two mass terms) and the 21 Pati-Salam vectors, with the 48 Weyl fermions of three
families, (4,2,1) + (4bar,1,2), their gauge generators, and two Yukawa structures, each the unique invariant one:
    the light Higgs's, F_L Phi F^c with the bidoublet's invariant tensor; its matrix is split by F^c's SU(2)_R index and
        by quark / lepton (which keeps SU(3) x SU(2)_L x U(1)_Y exact) into M_u, M_d, M_D, M_e / v; the base
        configuration has the top alone (the SM's y_t at M_I); a fit's matrices are scaled so its top Yukawa is that y_t;
    Delta's Majorana coupling f F^c F^c T(Delta) (Pati-Salam invariant), f fixed by the fit's M_R at s0 (M_R = f s/sqrt2).

THE POTENTIAL. Landau gauge, MS-bar at mu = M_I: V = V0 + V1/(16 pi^2) + V2/(16 pi^2)^2, V1 and V2 from
theory/martin_v2.py over every state. The loops take the tree-tuned masses (the light Higgs massless at h = 0, s0 the tree
minimum); the two mass terms are retuned at one loop (S1) and at two loops (S2) so that the light Higgs stays massless and
M_WR stays M_I (finite differences in h and s at (0, s0), Richardson, step 1e-2). The infrared terms of the light Higgs
and the Goldstones (V2's (1/2) Pi_ii J(m_i^2), Pi the one-loop self-energies) are resummed (Martin 2014; Elias-Miro,
Espinosa and Konstandin 2014): with the tuned masses in the loops, S1's first-order insertion is kept,
    V_res = V0 + (S1 + S2) terms + V1(tuned)/(16 pi^2) + [V2(tuned) + 16 pi^2 (1/2) sum_i (S1)_ii Re J(m_i^2)]/(16 pi^2)^2,
which is the fixed-order potential up to O(S1^2) and cancels the logarithms where S1 = -Pi (check (c)). Negative squared
masses (light states off the tree valley) enter every function by their continuation m^2 + i0, the real part kept.
The s-direction: the one-loop valley (Newton from the tree valley), then one Newton step on the full two-loop potential
(error O(g^3), g its slope there: O(h^6) at small h).

THE LIGHT THEORY'S COUPLING. L = lambda_SM(M_I), matched at the level of the potential:
    Q(h) = 4 [V_res(h) - V_res(0) - V_SM,loops(h)]/h^4 = 2a/h^2 + L + c h^2,  fitted at h = h_s, h_s/sqrt2, h_s/2,
V_SM,loops the SM's one- and two-loop potential at mu = M_I (theory/martin_v2.py on the SM's fields; g, g', g3 tree-matched
to Pati-Salam's, the SM's y_t), h_s = 0.05 or 0.2 x the lightest heavy mass; a, the light Higgs's mass left by the
retune's finite differences, is fitted out rather than trusted to vanish. The couplings are matched at tree level, so a
two-loop-order logarithm of h remains in L (about 4e-5 per e-fold in the smoke test): the matching's ambiguity, below
check (f)'s tolerance.

THE VACUUM: NO DEEPER POINT.
  region S (h from 1e6 GeV to 0.2 M_I(p)): the SM's two-loop potential at mu = h with the sim's three-loop running from
      M_t and the measured m_h (the running that gives each potential its lambda_SM(M_I)): lambda_eff(h) >= 0. Per
      potential; independent of the heavy quartics.
  region I (h = 0.2 to 2 s0): P(h) = 4 [V_res(h) - V_res(0)]/h^4 >= 0 (16 points in ln h, golden section about the lowest;
      at two loops within the one-loop profile's bracket).
  region II: theory/ps15_vacuum_potential.py's flow (one loop, the chain's couplings; unchanged).
For each heavy-quartic draw the critical lambda_tree (secant on min P = 0, against region II) gives L_crit in three
readings: A2 (every state, two loops: the answer), A1 (every state, one loop), B1 (light W, Z, top off, one loop: the earlier
reading, check (e)).

THE NEUTRINO SECTOR, ADDITIVELY. The scan has the top alone, at reference couplings (the Pati-Salam couplings of the
median-M_I neutrino potential's two-loop chain, the SM's y_t at its M_I). Each admitted fit's shift delta_nu = L_crit(fit) -
L_crit(top alone) is the median over three draws (the first kept of each width), at the reference couplings with M_R/M_I at
the median M_I of the potentials using its grid run. A potential p keeps the vacuum for a draw if region S holds and, for
some fit it admits (the fine script's admission with f_1, f_2 and T15b's mixing test),
    lambda_SM(M_I(p)) > L_crit^A2(draw) + delta_nu(fit).
Check (g) tests this model against full calculations at the potential's own couplings and fit.

READING (fixed now). Over the 41 potentials: if region S fails for all, or none keeps the vacuum for any draw, the neutrino
row is FAILED at two loops; if some potential keeps it for every draw, PASSED; otherwise TRADED, with the heavy quartics as
the unknown that absorbs it (not the vacuum's theory error). Potentials whose every passing margin is below the median
|A2 - A1| are counted as within the two-loop error. The A1 and B1 counts are reported beside.

THE QUARTICS. theory/ps15_mi_matching.py's sampling at w = 0.1, 0.3, 1 with theory/ps15_vacuum_potential.py's seeds, the
first VT_DRAWS draws per width (default 5000, a sixth of that script's, so its points are a subset).

LEFT OUT, STATED. The (15,2,2) and the doublet's heavy partners (as before); directions off the (h, s) plane; mu fixed at
M_I in region I (logs up to about 5 at h = 0.2); region II at one loop and without f; the one-loop thresholds of y_t and
the gauge couplings at M_I (tree matching; see above); the light quarks' and leptons' Yukawas on the SM side (the top
alone; y_b^4-size); three loops; the field's anomalous dimension in region S (a positive factor and an O(gamma) shift of mu).

SELF-CHECKS. (a) theory/martin_v2.py reproduces Degrassi et al.'s two-loop SM potential (arXiv:1205.6497, appendix) at four
random points and two scales, and its gaugeless lambda_eff their eq. (lambdaeff) (1e-10 relative); (b) the two Yukawa
structures are invariant (the bidoublet's under SU(3) x SU(2)_L x U(1)_Y, the Majorana coupling under Pati-Salam; 1e-12),
and at a generic (h, s) nine vectors are massless and leave the fermion mass matrix invariant, for the top alone and a fit;
(c) the resummed two-loop part's h-curvature at (0, s0) converges (steps 4e-3, 2e-3, 1e-3 within 1 %); (d) after S1 + S2,
dV/ds, d^2V/dh^2 at (0, s0) and s_min(0) - s0 vanish (< 1e-6, six points); (e) reading B1 at the chain's couplings with
that script's L estimator reproduces theory/ps15_vacuum_potential.py's L_crit (three points, 1e-6); (f) the two-loop L
moves < 5e-5 when h_s halves (three points); (g) the additive model reproduces six full calculations (three potentials,
two draws, each potential's own couplings, first admitted fit and M_R/M_I) within 3e-4; (h) L_crit^A2 moves < 1e-4 with
the h grid doubled and h_s halved (three points); (i) the selection is the fine script's 41 potentials and every admitted
fit is found in the Yukawa runs.

    python theory/ps15_vacuum_two_loop.py --cache DIR --yuk DIR2 --fine DIR3 [--part stage | scan:W:J:N | nu:J:N | holdout]
DIR2: theory/ps15_neutrino_yukawas.py's cache; DIR3: theory/ps15_threshold_neutrinos_fine.py's (points and fits). Parts
resume from their files; without --part, the report (computing the checks once).
"""
import argparse
import json
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
sys.path.insert(0, HERE)
import jax  # noqa: E402
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp  # noqa: E402
import so10_flavour as S  # noqa: E402
import ps_fields as F  # noqa: E402
import ps15_mi_matching as MM  # noqa: E402
import martin_v2 as MV  # noqa: E402
import ps15_vacuum_potential as VP  # noqa: E402

K16 = 16 * math.pi ** 2
SU3 = [0, 1, 2, 3, 6, 7, 12, 13]                  # ps_fields.su4_generators: the ones inside the colour block
WIDTHS = (0.1, 0.3, 1.0)
SEED = 20261216                                   # theory/ps15_vacuum_potential.py's
DRAWS = int(os.environ.get("VT_DRAWS", 5000))
H_SMALL = 0.05
N_H, N_S, N_GOLD, N_GOLD_H = 16, 41, 40, 14
H_S_LO = 1e6                                      # GeV: region S's lowest field value
N_REGION_S = 60
N_DELTA = 3
N_NEWTON = 8
W2_STEP = 1e-3                                    # the two-loop step's differences in s (units of s0)


# ====================================================================== the field content
def fabc_herm(ts):
    n = len(ts)
    f = np.zeros((n, n, n))
    for a in range(n):
        for b in range(n):
            cm = ts[a] @ ts[b] - ts[b] @ ts[a]
            for c in range(n):
                f[a, b, c] = np.real(-1j * np.trace(cm @ ts[c]) / np.trace(ts[c] @ ts[c]))
    return f


def ps_cabc(g4, g2l, g2r):
    c = np.zeros((21, 21, 21))
    c[:15, :15, :15] = g4 * fabc_herm(F.su4_generators())
    s2 = [s / 2 for s in F.SIG]
    c[15:18, 15:18, 15:18] = g2l * fabc_herm(s2)
    c[18:, 18:, 18:] = g2r * fabc_herm(s2)
    return c


def fl(fam, a, al):
    return 16 * fam + 2 * a + al


def fc(fam, a, al):
    return 16 * fam + 8 + 2 * a + al


def fermion_generators(g4, g2l, g2r):
    """48 Weyl fields: per family F_L (a, al) at 16 f + 2a + al and F^c (a, al') at 16 f + 8 + 2a + al' (a = 3: lepton;
    al, al' = 0: up). Hermitian T_A in Pati-Salam's order (15 SU(4), 3 SU(2)_L, 3 SU(2)_R), couplings included."""
    t4 = F.su4_generators()
    T = np.zeros((21, 48, 48), complex)
    for f_ in range(3):
        for A in range(15):
            for a in range(4):
                for b in range(4):
                    for al in range(2):
                        T[A, fl(f_, a, al), fl(f_, b, al)] = g4 * t4[A][a, b]
                        T[A, fc(f_, a, al), fc(f_, b, al)] = -g4 * t4[A][b, a]
        for k in range(3):
            for a in range(4):
                for al in range(2):
                    for be in range(2):
                        T[15 + k, fl(f_, a, al), fl(f_, a, be)] = g2l * F.SIG[k][al, be] / 2
                        T[18 + k, fc(f_, a, al), fc(f_, a, be)] = -g2r * F.SIG[k][be, al] / 2
    return T


def invariance_residual(Y, T, th, gens):
    """max |i (T^T Y^p + Y^p T) + sum_q Y^q theta_qp| over the generators: zero for an invariant Yukawa tensor."""
    worst = 0.0
    for A in gens:
        r = 1j * (np.einsum("KI,KJp->IJp", T[A], Y) + np.einsum("IKp,KJ->IJp", Y, T[A])) + np.einsum("IJq,qp->IJp", Y, th[A])
        worst = max(worst, float(np.abs(r).max()))
    return worst


def bidoublet_tensor(th, T):
    """The bidoublet's invariant coupling E_p[al, al'] (p = 0..3) to F_L^al F^c_al' (one lepton block; unique: a
    one-dimensional null space of the SU(2)_L x SU(2)_R conditions)."""
    I_ = [fl(0, 3, al) for al in range(2)]
    J_ = [fc(0, 3, al) for al in range(2)]
    unk = [(p, i, j) for p in range(4) for i in range(2) for j in range(2)]
    cols = []
    for p, i, j in unk:
        Y = np.zeros((48, 48, 64), complex)
        Y[I_[i], J_[j], p] = Y[J_[j], I_[i], p] = 1
        res = []
        for A in range(15, 21):
            r = 1j * (np.einsum("KI,KJp->IJp", T[A], Y) + np.einsum("IKp,KJ->IJp", Y, T[A])) + np.einsum("IJq,qp->IJp", Y, th[A])
            res.append(r[np.ix_(I_ + J_, I_ + J_, range(64))].ravel())
        cols.append(np.concatenate(res))
    _, sv, vh = np.linalg.svd(np.array(cols).T, full_matrices=False)
    null = vh[np.sum(sv > 1e-9 * sv.max()):].conj()
    if len(null) != 1:
        raise RuntimeError(f"bidoublet coupling: null space of dimension {len(null)}")
    E = np.zeros((4, 2, 2), complex)
    for (p, i, j), v in zip(unk, null[0]):
        E[p, i, j] = v
    return E / E[3, 0, 0]                    # the light Higgs's direction (component 3) couples up to up with 1


def delta_tensor():
    """T(e_p) for Delta's 60 real fields (z = (x + i y)/sqrt2): (60, 4, 4, 2, 2)."""
    out = np.zeros((60, 4, 4, 2, 2), complex)
    for p in range(60):
        v = np.zeros(60)
        v[p] = 1
        out[p] = np.asarray(F.tensor_from_z((v[:30] + 1j * v[30:]) / math.sqrt(2)))
    return out


def yukawa_tensor(E, DT, mats, f):
    """Y^IJp (48, 48, 64): the light Higgs's couplings (mats: dict of 3x3 matrices M/v, in M_I units per unit h, for
    'u', 'd' (quarks) and 'D', 'e' (leptons); E[3] has unit up-up entry, and E[3][1,1] scales the down-type) and Delta's
    Majorana coupling f (3x3 symmetric, per unit of the T(Delta) tensor)."""
    Y = np.zeros((48, 48, 64), complex)
    for i in range(3):
        for j in range(3):
            for a in range(4):
                q = a < 3
                for al in range(2):
                    for alp in range(2):
                        key = ("u" if alp == 0 else "d") if q else ("D" if alp == 0 else "e")
                        k = mats[key][i, j] / E[3, alp, alp]
                        if k == 0:
                            continue
                        I, J = fl(i, a, al), fc(j, a, alp)
                        for p in range(4):
                            if E[p, al, alp] != 0:
                                Y[I, J, p] += E[p, al, alp] * k
                                Y[J, I, p] += E[p, al, alp] * k
            if f is not None and f[i, j] != 0:
                for a in range(4):
                    for b in range(4):
                        for al in range(2):
                            for be in range(2):
                                I, J = fc(i, a, al), fc(j, b, be)
                                Y[I, J, 4:] += f[i, j] * DT[:, a, b, al, be]
    return Y


# ====================================================================== the scalar sector
class Scalars:
    """theory/ps15_mi_matching.py's setup (Hessians, invariants, the chain), with the third derivatives on the plane and
    the quartic polar form l(u, u, w, w) theory/martin_v2.py needs."""

    def __init__(self):
        self.m = MM.setup()
        m = self.m
        self.inv = m["inv"]
        self.e_h, self.e_n = np.zeros(64), np.zeros(64)
        self.e_h[3] = 1.0
        self.e_n[4 + F.BASIS.index(((3, 3), (0, 0)))] = 1.0
        d3 = [jax.jit(jax.jacfwd(jax.hessian(I))) for I in self.inv]
        self.d3h = np.stack([np.asarray(d(jnp.asarray(self.e_h))) for d in d3])
        self.d3n = np.stack([np.asarray(d(jnp.asarray(self.e_n))) for d in d3])
        self.hhh, self.hss, self.hhs = m["hhh"], m["hss"], m["hhs"]
        self.i_h, self.i_n, self.i_hn = m["i_h"], m["i_n"], m["i_hn"]
        inv = self.inv

        def polar(lam, u, w):
            Q = lambda p: sum(lam[k] * inv[k](p) for k in range(7))
            return 4 * ((Q(u + w) + Q(u - w)) / 2 - Q(u) - Q(w))
        self._pol = jax.jit(jax.vmap(jax.vmap(polar, in_axes=(None, None, 1)), in_axes=(None, 1, None)))

    def l4(self, lam):
        lj = jnp.asarray(lam)
        return lambda U, W: np.asarray(self._pol(lj, jnp.asarray(U), jnp.asarray(W)))


def sm_from_ps(ps, yt):
    """The light theory's couplings at M_I from Pati-Salam's (tree-level matching): (g, g', g3, y_t)."""
    g4, g2l, g2r = ps
    return (g2l, 1 / math.sqrt(1 / g2r ** 2 + 2 / (3 * g4 ** 2)), g4, yt)


# ====================================================================== a theory at one set of couplings
class Theory:
    """The full theory at M_I: Pati-Salam couplings ps = (g4, g2L, g2R), the light SM's sm = (g, g', g3, y_t) (tree-matched),
    and the fermions: the top alone (fit None) or a fit's matrices (GeV) scaled so that the top's Yukawa is y_t, with
    M_R / M_I = m_r_scale x the fit's M_R in GeV."""

    def __init__(self, sc, ps, yt, fit=None, m_i=None):
        self.sc = sc
        g4, g2l, g2r = ps
        self.ps, self.sm = tuple(ps), sm_from_ps(ps, yt)
        self.th = F.all_generators(g4, g2l, g2r)
        self.cabc = ps_cabc(g4, g2l, g2r)
        self.tf = fermion_generators(g4, g2l, g2r)
        self.a_v, self.b_v = self.th @ sc.e_h, self.th @ sc.e_n
        self.s0 = 1 / math.sqrt(float(self.b_v[18] @ self.b_v[18]))
        self.E = bidoublet_tensor(self.th, self.tf)
        z3 = np.zeros((3, 3), complex)
        if fit is None:
            mats, f = {"u": np.diag([0, 0, yt / math.sqrt(2)]).astype(complex), "d": z3, "D": z3, "e": z3}, None
        else:
            c = yt / math.sqrt(2) / np.linalg.svd(fit["M_u"], compute_uv=False)[0]
            mats = {"u": c * fit["M_u"], "d": c * fit["M_d"], "D": c * fit["M_D"], "e": c * fit["M_e"]}
            f = fit["M_R"] / m_i * math.sqrt(2) / self.s0          # M_R = f s / sqrt2 at s = s0 (M_I units)
        self.fit = fit
        self.yf = yukawa_tensor(self.E, delta_tensor(), mats, f)
        self.y_h = np.einsum("IJp,p->IJ", self.yf, sc.e_h)
        self.y_n = np.einsum("IJp,p->IJ", self.yf, sc.e_n)

    def check_invariance(self):
        """(b): the bidoublet's Yukawas under SU(3) x SU(2)_L x U(1)_Y, the Majorana coupling under Pati-Salam, and the
        massless vectors at a generic (h, s) leave the fermion mass matrix invariant."""
        Yh, Yd = self.yf.copy(), self.yf.copy()
        Yh[:, :, 4:] = 0
        Yd[:, :, :4] = 0
        r_h = invariance_residual(Yh, self.tf, self.th, SU3 + [15, 16, 17])
        g4, g2l, g2r = self.ps
        TY = self.tf[20] / g2r + math.sqrt(2 / 3) * self.tf[14] / g4             # T3R + (B - L)/2
        thY = self.th[20] / g2r + math.sqrt(2 / 3) * self.th[14] / g4
        r_y = invariance_residual(Yh, TY[None], thY[None], [0])
        r_d = invariance_residual(Yd, self.tf, self.th, range(21))
        phi = 0.37 * self.sc.e_h + 0.9 * self.s0 * self.sc.e_n
        tp = self.th @ phi
        w, n = np.linalg.eigh(tp @ tp.T)
        zero = w < 1e-12 * w.max()
        mf = np.einsum("IJp,p->IJ", self.yf, phi)
        rm = 0.0
        for k in np.where(zero)[0]:
            Tk = np.einsum("a,aIJ->IJ", n[:, k], self.tf)
            rm = max(rm, float(np.abs(Tk.T @ mf + mf @ Tk).max()))
        return {"bidoublet": max(r_h, r_y), "majorana": r_d, "massless": int(zero.sum()), "mass_matrix": rm}


# ====================================================================== a quartic point
class Point:
    """A quartic point (MM's sampling) with lambda_tree = lt: tree-tuned mass terms; the retunes d1 (one loop), d2 (two
    loops) on the bidoublet's and Delta's mass terms."""

    def __init__(self, t, lam, lt):
        sc = t.sc
        self.t, self.lt = t, lt
        l_ = np.array(lam, float)
        l_[0] = 0.0
        _, b_, c_ = self._abc(l_)
        l_[0] = (lt + c_ * c_ / b_) / (4 * sc.i_h[0])
        self.lam = l_
        self.A, self.B, self.C = self._abc(l_)
        s0 = t.s0
        self.mdel2, self.mphi2 = 4 * self.B * s0 ** 2, 2 * self.C * s0 ** 2
        self.Hhh = np.tensordot(l_, sc.hhh, 1)
        self.Hss = np.tensordot(l_, sc.hss, 1)
        self.Hhs = np.tensordot(l_, sc.hhs, 1)
        self.D3h = np.tensordot(l_, sc.d3h, 1)
        self.D3n = np.tensordot(l_, sc.d3n, 1)
        self.mass = np.diag([-self.mphi2] * 4 + [-self.mdel2] * 60)
        self.l4 = sc.l4(l_)
        self.d1, self.d2 = np.zeros(2), np.zeros(2)
        self.light_off = False

    def _abc(self, l_):
        sc = self.t.sc
        a_, b_ = float(l_ @ sc.i_h), float(l_ @ sc.i_n)
        return a_, b_, float(l_ @ sc.i_hn) - a_ - b_

    def ms2(self, h, s):
        return h * h * self.Hhh + h * s * self.Hhs + s * s * self.Hss + self.mass

    def v0(self, h, s, with_d2=True):
        d = self.d1 + self.d2 if with_d2 else self.d1
        return (self.A * h ** 4 + self.B * s ** 4 + self.C * h * h * s * s - (self.mphi2 - d[0]) * h * h / 2
                - (self.mdel2 - d[1]) * s * s / 2)

    def v1(self, h, s):
        t = self.t
        ms = np.linalg.eigvalsh(self.ms2(h, s))
        vv = h * t.a_v + s * t.b_v
        mv = np.linalg.eigvalsh(vv @ vv.T)
        mf = np.linalg.svd(h * t.y_h + s * t.y_n, compute_uv=False) ** 2
        v = np.sum(MV.F1(ms, 1.5)) + 3 * np.sum(MV.F1(mv, 5 / 6)) - 2 * np.sum(MV.F1(mf, 1.5))
        if self.light_off:                         # reading B: the light SM's W, Z and top off
            g, gp, _, yt = t.sm
            w2, z2, t2 = g * g * h * h / 4, (g * g + gp * gp) * h * h / 4, yt * yt * h * h / 2
            v -= 6 * MV.F1(w2, 5 / 6) + 3 * MV.F1(z2, 5 / 6) - 12 * MV.F1(t2, 1.5)
        return float(v) / K16

    def background(self, h, s):
        t = self.t
        phi = h * t.sc.e_h + s * t.sc.e_n
        return MV.Background(self.ms2(h, s), h * self.D3h + s * self.D3n, self.l4, t.th, t.cabc, phi,
                             h * t.y_h + s * t.y_n, t.yf, t.tf)

    def w2(self, h, s, insertion=True):
        """[V2 + 16 pi^2 (1/2) sum_i (S1)_ii J(m_i^2)]/(16 pi^2)^2 at the tuned masses (S1 = d1 on the bidoublet's block
        and on Delta's; the insertion, as V1's first-order response to S1 in the loop masses)."""
        bg = self.background(h, s)
        sp = MV.spectrum(bg)
        v2 = MV.v2(bg, sp)
        if not insertion:
            return v2 / K16 ** 2
        wphi = np.sum(sp["n_s"][:, :4] ** 2, axis=1)
        sii = self.d1[0] * wphi + self.d1[1] * (1 - wphi)
        ws = sp["w_s"]
        ins = 0.5 * float(np.sum(sii * np.real(MV.J(ws))))     # Re J(m^2 + i0), as V1 and V2 continue
        return v2 / K16 ** 2 + ins / K16

    def vtot(self, h, s, order, with_d2=True):
        v = self.v0(h, s, with_d2)
        if order >= 1:
            v += self.v1(h, s)
        if order >= 2:
            v += self.w2(h, s)
        return v


def _d1(f, x0, e):
    d = lambda k: (f(x0 + k) - f(x0 - k)) / (2 * k)
    return (4 * d(e) - d(2 * e)) / 3


def _d2(f, e):
    d = lambda k: (f(k) - 2 * f(0.0) + f(-k)) / k ** 2
    return (4 * d(e) - d(2 * e)) / 3


RETUNE_STEP = 1e-2


def retune(pt, order):
    """d1 from V1, d2 from the resummed two-loop part: dV/ds = 0 and d^2V/dh^2 = 0 at (0, s0). The loops take the tuned
    masses, so each condition is linear in its shift (one step)."""
    s0, e = pt.t.s0, RETUNE_STEP
    pt.d1[:] = 0.0
    pt.d2[:] = 0.0
    if order >= 1:
        pt.d1[:] = (-_d2(lambda h: pt.v1(h, s0), e), -_d1(lambda s: pt.v1(0.0, s), s0, e) / s0)
    if order >= 2:
        pt.d2[:] = (-_d2(lambda h: pt.w2(h, s0), e), -_d1(lambda s: pt.w2(0.0, s), s0, e) / s0)


def smin(pt, h, order):
    """The potential's minimum over s at h. One loop: Newton on V0 + V1 (central differences) from the tree-tuned valley
    s^2 = s0^2 - C h^2/(2B), to |step| < 1e-10 s0 (else grid and golden section). Two loops: at that s (the one-loop
    valley, d2 left out, so s = s0 at h = 0), one Newton step on the rest (d2's terms and W2): V - g^2/(2H) with g, H
    the full potential's slope and curvature in s there (error O(g^3): g vanishes at h = 0, so O(h^6) at small h).
    Returns (V, s at the one-loop valley)."""
    s0 = pt.t.s0
    f = lambda s: pt.vtot(h, s, min(order, 1), with_d2=False)
    e = 1e-4 * s0
    s2 = s0 * s0 - pt.C * h * h / (2 * pt.B)
    s, fpp = (math.sqrt(s2) if s2 > 0 else None), None
    if s is not None:
        for _ in range(N_NEWTON):
            fm, f0, fp = f(s - e), f(s), f(s + e)
            fpp = (fp - 2 * f0 + fm) / e ** 2
            if fpp <= 0:
                s = None
                break
            step = (fp - fm) / (2 * e) / fpp
            s -= step
            if abs(step) < 1e-10 * s0:
                break
        else:
            s = None
    if s is None:                                   # off the valley: grid and golden section
        ss = np.linspace(0, 2.5 * s0 + h, N_S)
        vs = [f(x) for x in ss]
        i = int(np.argmin(vs))
        a, b = ss[max(i - 1, 0)], ss[min(i + 1, N_S - 1)]
        for _ in range(N_GOLD):
            c1, c2 = a + (b - a) * 0.381966, a + (b - a) * 0.618034
            if f(c1) < f(c2):
                b = c2
            else:
                a = c1
        s = (a + b) / 2
    v = f(s)
    if order >= 2:
        e2 = W2_STEP * s0
        fm, f0, fp = f(s - e2), v, f(s + e2)
        wm, w0, wp = (pt.w2(h, x) + pt.d2[0] * h * h / 2 + pt.d2[1] * x * x / 2 for x in (s - e2, s, s + e2))
        g = (fp - fm + wp - wm) / (2 * e2)
        H = (fp - 2 * f0 + fm + wp - 2 * w0 + wm) / e2 ** 2
        v += w0
        if H > 0:
            v -= g * g / (2 * H)
    return v, s


# ====================================================================== the SM side
def sm_background(phi, lam, m2, yt, g, gp, gs, nfam=3):
    """The SM's fields for theory/martin_v2.py: the Higgs doublet (4 real scalars R = sqrt2 (Re H+, Re H0, Im H+, Im H0),
    background on Re H0), 12 vectors, 15 Weyl fermions per family with the top's Yukawa. V0 = -m2 R^2/2 + lam (R^2)^2/4."""
    ph = np.zeros(4)
    ph[1] = phi
    ms2 = (-m2 + lam * phi * phi) * np.eye(4) + 2 * lam * np.outer(ph, ph)
    e = np.eye(4)
    l3 = 2 * lam * (np.einsum("pq,r->pqr", e, ph) + np.einsum("pr,q->pqr", e, ph) + np.einsum("qr,p->pqr", e, ph))

    def l4(U, W):
        uu, ww, uw = np.sum(U * U, 0), np.sum(W * W, 0), U.T @ W
        return 2 * lam * (np.outer(uu, ww) + 2 * uw ** 2)
    rr = lambda Q: np.block([[-Q.imag, -Q.real], [Q.real, -Q.imag]])
    th = np.zeros((12, 4, 4))
    for a in range(3):
        th[8 + a] = g * rr(F.SIG[a] / 2)
    th[11] = gp * rr(np.eye(2) * 0.5)
    t3 = [F.su4_generators()[i][:3, :3] for i in SU3]
    c = np.zeros((12, 12, 12))
    c[:8, :8, :8] = gs * fabc_herm(t3)
    c[8:11, 8:11, 8:11] = g * fabc_herm([s_ / 2 for s_ in F.SIG])
    nf = 15 * nfam
    tf = np.zeros((12, nf, nf), complex)
    yf = np.zeros((nf, nf, 4), complex)
    s2 = math.sqrt(2)
    for fam in range(nfam):
        o = 15 * fam
        iQ = lambda col, w: o + 2 * col + w
        iU, iD, iL, iE = (lambda col: o + 6 + col), (lambda col: o + 9 + col), (lambda w: o + 12 + w), o + 14
        for a in range(8):
            for c1 in range(3):
                for c2 in range(3):
                    for w in range(2):
                        tf[a, iQ(c1, w), iQ(c2, w)] = gs * t3[a][c1, c2]
                    tf[a, iU(c1), iU(c2)] = -gs * t3[a][c2, c1]
                    tf[a, iD(c1), iD(c2)] = -gs * t3[a][c2, c1]
        for a in range(3):
            for w1 in range(2):
                for w2 in range(2):
                    for col in range(3):
                        tf[8 + a, iQ(col, w1), iQ(col, w2)] = g * F.SIG[a][w1, w2] / 2
                    tf[8 + a, iL(w1), iL(w2)] = g * F.SIG[a][w1, w2] / 2
        for col in range(3):
            for w in range(2):
                tf[11, iQ(col, w), iQ(col, w)] = gp / 6
            tf[11, iU(col), iU(col)] = -gp * 2 / 3
            tf[11, iD(col), iD(col)] = gp / 3
        for w in range(2):
            tf[11, iL(w), iL(w)] = -gp / 2
        tf[11, iE, iE] = gp
        if fam == nfam - 1:                         # y_t (t H0* - b H-) u^c
            for col in range(3):
                t_, b_, u_ = iQ(col, 0), iQ(col, 1), iU(col)
                for (I, J) in ((t_, u_), (u_, t_)):
                    yf[I, J, 1] += yt / s2
                    yf[I, J, 3] += -1j * yt / s2
                for (I, J) in ((b_, u_), (u_, b_)):
                    yf[I, J, 0] += -yt / s2
                    yf[I, J, 2] += 1j * yt / s2
    return MV.Background(ms2, l3, l4, th, c, ph, np.einsum("IJp,p->IJ", yf, ph), yf, tf)


def v_sm_loops(sm, h, lam, order, q=0.0):
    g, gp, g3, yt = sm
    bg = sm_background(h, lam, 0.0, yt, g, gp, g3)
    sp = MV.spectrum(bg)
    v = MV.v1(bg, sp, q) / K16
    if order >= 2:
        v += MV.v2(bg, sp, q) / K16 ** 2
    return v


def degrassi_v2(phi, lam, m2, yt, g, gp, gs, q=0.0):
    """Degrassi et al. (arXiv:1205.6497), appendix: the SM's two-loop potential V_Y + V_S + V_V + V_FV + V_SV (Landau
    gauge, MS-bar), with the top's Yukawa alone, typed from the paper for check (a)."""
    J, Jh, Ih = (lambda x: MV.J(np.asarray(x, float), q)), (lambda x, y: MV.Jh(np.asarray(x, float), np.asarray(y, float), q)), \
        (lambda x, y, z: MV.Ih(x, y, z, q))
    A = J
    G2 = g * g + gp * gp
    e2 = g * g * gp * gp / G2
    t, w, z = yt * yt * phi * phi / 2, g * g * phi * phi / 4, G2 * phi * phi / 4
    h, x = -m2 + 3 * lam * phi * phi, -m2 + lam * phi * phi
    L = lambda v: math.log(v) - q
    VY = 1.5 * yt ** 2 * (2 * Jh(t, t) - 4 * Jh(t, x) - 2 * Jh(t, h) + (4 * t - h) * Ih(t, t, h) + 2 * (t - x) * Ih(t, x, 0) - x * Ih(t, t, x))
    VS = 0.75 * lam * (5 * Jh(x, x) + 2 * Jh(h, x) + Jh(h, h) - 4 * lam * phi ** 2 * (Ih(h, x, x) + Ih(h, h, h)))
    VV = (e2 / (4 * z) * (z - w) * (Jh(z, w) + w * (Ih(z, w, 0) - Ih(w, 0, 0)))
          - e2 / 4 * w * (2 * (11 * A(z) - 25 * A(w)) + (24 * Jh(w, w) + 25 * Jh(z, w)) / w + 24 * Ih(z, w, w) + 10 * Ih(z, w, 0) - 9 * Ih(w, 0, 0) + 49 * w)
          + g * g / 4 * w * (58 / 3 * (A(z) + 2 * A(w)) + (7 * Jh(w, w) + 15 * Jh(z, w)) / w + 58 * Ih(z, w, w) - 9 * Ih(z, w, 0) + Ih(z, 0, 0) + Ih(w, 0, 0) + 76 * w)
          + G2 / 8 * (Jh(w, w) - (16 * w + z) * Ih(z, w, w) + 2 * (8 * w + z) * Ih(z, w, 0) - z * Ih(z, 0, 0) + 4 * w * w))
    VFV = (8 * gs * gs * t * t * (3 * L(t) ** 2 - 8 * L(t) + 9) + 16 / 3 * e2 * (t * A(z) + Jh(t, z) - t * Ih(t, t, 0) + t * Ih(t, t, z))
           + g * g / 6 * (9 * t * t - 16 * t * w - 36 * w * w - 26 * t * A(t) + 6 * (4 * w - 3 * t) * A(w) + 8 * (t + 4 * w) * A(z) - 4 * Jh(t, t) + 8 * Jh(t, z)
                          + 8 * (t - 2 * w) * Ih(t, t, z) - 54 * w * Ih(w, 0, 0) - 80 * w * Ih(z, 0, 0)
                          + 9 / w * ((t - 2 * w) * Jh(t, w) + (t - w) * (t + 2 * w) * Ih(t, w, 0) - t * t * Ih(t, 0, 0)))
           + G2 / 6 * (-t * A(t) - (17 * t + 40 * w - 20 * z) * A(z) + 8.5 * Jh(t, t) - 17 * Jh(t, z) - 0.5 * (7 * t - 40 * w + 17 * z) * Ih(t, t, z)
                       + (100 * w - 51.5 * z) * Ih(z, 0, 0) + 9 * t * t + 20 * t * w - 48 * w * w - 4 * t * z + 60 * w * z - 30 * z * z))

    def sv(gg, a, other):                           # the W term, and the Z term with {w <-> z} inside
        return gg * (((h + 3 * x + other) / 2 - a / 3) * A(a) + 1.5 * a * (A(h) + A(x)) + 0.25 * (Jh(x, x) + Jh(h, x)) + (h - a) ** 2 / (4 * a) * Ih(a, h, 0)
                     + (0.5 * (h - 2 * a) * Jh(a, a) + (3 * a + x - h) * Jh(a, h) + (h + 5 * a + other - x) * Jh(a, x)) / (4 * a) - (a / 4 - x) * Ih(a, x, x)
                     - (h * h - 4 * h * a + 12 * a * a) / (8 * a) * Ih(a, a, h) - ((h + a - x) ** 2 / (4 * a) - h) * Ih(a, h, x) - a * (a + h / 2))
    VSV = (sv(g * g, w, z) + 0.5 * sv(G2, z, w) + 3 * g * g / (16 * w) * (8 * lam ** 2 * phi ** 4 * Ih(h, x, 0) - h * h * Ih(h, 0, 0))
           - e2 / (4 * w * z) * (z - w) * ((w + z - x) * Jh(z, w) - w * Jh(z, x) + ((w + z - x) ** 2 + 8 * w * z) * Ih(z, w, x)
                                         - (w - x) ** 2 * Ih(w, x, 0) - (z - x) ** 2 * Ih(z, x, 0) + x * x * Ih(x, 0, 0))
           - e2 / 2 * ((4 * x + w - 5 / 3 * z - z * z / (2 * w)) * A(z) + w * A(w) - Jh(w, x) + (4 - z / (4 * w)) * Jh(z, x) + 1.5 * x * x + 2 * z * (z + x)
                       - w / 2 * (w + 2 * x) - 0.25 * x * x * (6 + math.pi ** 2) + (4 * x - z) * Ih(z, x, x) - 3.25 * x * Ih(x, x, 0) + 1.5 * (3 * w - x) * Ih(w, x, 0)))
    return float(np.real(VY + VS + VV + VFV + VSV))


def degrassi_lambda_eff(yt, gs):
    """Their eq. (lambdaeff) at mu = h, gaugeless and with lambda = 0 (Gamma = 0): the top's one- and two-loop terms."""
    kt = yt * yt / 2
    r = math.log(kt)
    return (-12 * kt * kt * (r - 1.5) / K16
            + yt ** 4 * (8 * gs * gs * (3 * r * r - 8 * r + 9) - 1.5 * yt * yt * (3 * r * r - 16 * r + 23 + math.pi ** 2 / 3)) / K16 ** 2)


# ====================================================================== the profile and the critical coupling
def profile(pt, order, n_h=N_H, h_small=H_SMALL, estimator="fit", bracket=None):
    """L (the matched light coupling) and min over region I of P(h) = 4 [V(h) - V(0)]/h^4.
    L: Q(h) = 4 [V(h) - V(0) - V_SM,loops(h)]/h^4 = 2a/h^2 + L + c h^2 fitted at h = h_s, h_s/sqrt2, h_s/2 (a: the light
    Higgs's mass left by the retune's finite differences, removed rather than trusted to vanish); estimator "vp":
    theory/ps15_vacuum_potential.py's (4 Q(h_s/2) - Q(h_s))/3, for check (e).
    Region I: the grid of n_h points in ln h from 0.2 to 2 s0 and golden section about its lowest; with bracket (the grid
    index of the one-loop profile's lowest point), golden section within that bracket only."""
    t = pt.t
    v00, s00 = smin(pt, 0.0, order)
    cache = {}

    def vh(h):
        if h not in cache:
            cache[h] = smin(pt, h, order)[0] - v00
        return cache[h]
    es = np.sort(np.abs(np.linalg.eigvalsh(t.s0 ** 2 * pt.Hss + pt.mass)))
    hsm = min(h_small, 0.2 * math.sqrt(es[MM.N_LIGHT_S]))

    def q_of(h, lam):
        sub = 0.0 if pt.light_off else v_sm_loops(t.sm, h, lam, order)
        return 4 * (vh(h) - sub) / h ** 4
    big_l = pt.lt
    for _ in range(1 if pt.light_off else 2):      # the SM side's own scalar masses take L: one iteration
        if estimator == "vp":
            big_l = (4 * q_of(hsm / 2, big_l) - q_of(hsm, big_l)) / 3
        else:
            hh = np.array([hsm, hsm / math.sqrt(2), hsm / 2])
            A = np.stack([2 / hh ** 2, np.ones(3), hh ** 2], axis=1)
            big_l = float(np.linalg.solve(A, np.array([q_of(x, big_l) for x in hh]))[1])
    pf = lambda h: 4 * vh(h) / h ** 4
    hs = np.geomspace(0.2, 2 * t.s0, n_h)
    if bracket is None:
        prof = [pf(h) for h in hs]
        j = int(np.argmin(prof))
        best = (prof[j], float(hs[j]))
    else:
        j = bracket
        best = (pf(float(hs[j])), float(hs[j]))
    a, b = math.log(hs[max(j - 1, 0)]), math.log(hs[min(j + 1, n_h - 1)])
    c1, c2 = a + (b - a) * 0.381966, a + (b - a) * 0.618034
    p1, p2 = pf(math.exp(c1)), pf(math.exp(c2))
    for _ in range(N_GOLD_H):
        if p1 < p2:
            b, c2, p2 = c2, c1, p1
            c1 = a + (b - a) * 0.381966
            p1 = pf(math.exp(c1))
        else:
            a, c1, p1 = c1, c2, p2
            c2 = a + (b - a) * 0.618034
            p2 = pf(math.exp(c2))
    cand = min((p1, math.exp(c1)), (p2, math.exp(c2)), best)
    return big_l, cand[0], cand[1], j


def point_at(t, lam, lt, order, light_off=False):
    pt = Point(t, lam, lt)
    pt.light_off = light_off
    retune(pt, order)
    return pt


def critical(t, lam, lt2, order, light_off=False, n_h=N_H, h_small=H_SMALL, start=(0.0, -0.05), estimator="fit"):
    """The critical lambda_tree of region I (secant on min P = 0), against region II's lt2 (one loop, given), and the L
    of the binding one at this order and reading. At two loops region I's minimum is sought within the one-loop
    profile's bracket at the same lambda_tree."""
    def f1(lt):
        br = None
        if order >= 2:
            br = profile(point_at(t, lam, lt, 1, light_off), 1, n_h, h_small, estimator)[3]
        return profile(point_at(t, lam, lt, order, light_off), order, n_h, h_small, estimator, br)
    x0, x1 = start
    y0 = f1(x0)[1]
    y1 = f1(x1)[1]
    for _ in range(12):
        if y1 == y0:
            break
        x0, x1, y0 = x1, x1 - y1 * (x1 - x0) / (y1 - y0), y1
        y1 = f1(x1)[1]
        if abs(y1) < 1e-8:
            break
    lt1 = x1
    lt_c = max(lt1, lt2)
    if not math.isfinite(lt_c):
        return {"lt_c": lt_c, "L_crit": math.inf, "region": "II", "lt1": lt1}
    big_l, pm, hm, _ = f1(lt_c)
    return {"lt_c": lt_c, "L_crit": big_l, "region": "I" if lt1 >= lt2 else "II", "lt1": lt1, "pmin": pm, "hmin": hm}


class Region2:
    """theory/ps15_vacuum_potential.py's region II (the one-loop flow from 2 s0 M_I to M_GUT, the chain's couplings)."""

    def __init__(self, sc):
        self.md = VP.Model()
        self.r2 = VP.Region2(self.md)

    def lt2(self, lam):
        def f2(lt):
            pt, _ = VP.point_at(self.md, lam, lt, False)
            return self.r2.min_quartic(pt.lam, pt.s0)[0]
        lo, hi = -1.0, 0.5
        if f2(hi) < 0:
            return math.inf
        if f2(lo) >= 0:
            return -math.inf
        for _ in range(30):
            mid = (lo + hi) / 2
            if f2(mid) < 0:
                lo = mid
            else:
                hi = mid
        return hi


def draw_points(sc, w, seed, draws):
    """The kept quartic points of theory/ps15_vacuum_potential.py's sampling (its first `draws` draws at width w)."""
    import ps15_quartics_theory as QT
    cols = QT.sample_columns(sc.inv)
    rng = np.random.default_rng(seed)
    out = []
    for i in range(draws):
        pt = MM.keep_point(sc.m, rng.uniform(-w, w, 7), cols)
        if pt is not None:
            out.append((i, pt.lam.tolist()))
    return out


def all_readings(t, r2, lam):
    """B1 (light W, Z, top off, one loop), A1 and A2 (every state, one and two loops) for one quartic point."""
    lt2 = r2.lt2(lam)
    b1 = critical(t, lam, lt2, 1, True)
    a1 = critical(t, lam, lt2, 1)
    s_ = a1["lt1"]
    a2 = critical(t, lam, lt2, 2, start=(s_, s_ + 2e-3))
    return {"lam": list(lam), "lt2": lt2, "B1": b1, "A1": a1, "A2": a2}


# ====================================================================== the neutrino potentials and their fits
def selection(fine, yuk):
    """The fine script's report for T15h, with f_1, f_2: the potentials that keep the neutrinos and the proton, each with
    the fits it admits whose mixing test passes (as indices into theory/ps15_neutrino_yukawas.py's runs), its couplings at
    M_I, M_I, lambda_SM(M_I) and tau_p."""
    import ps15_threshold_neutrinos as T
    import ps15_threshold_neutrinos_fine as FN
    import ps15_neutrino_yukawas as NY
    pr = T.load(fine, "points")
    gr, _ = FN.grid(pr)
    fits = {g_["k"]: T.load(fine, FN.tag(g_["k"])) for g_ in gr}
    flav, x, defs, _, _ = T.setup()
    ch = defs["PS+15"]
    k_ = flav["runner"].v / math.sqrt(2)
    c_mix = S.ps_doublet_mixing(int(S.num("potential_seed")) + 5)["clebsch"]
    lam_max = S.num("potential_lambda_max")
    lim = pr["limit"]

    def fits_for(p_):
        k = next((g_["k"] for g_ in gr if g_["M_I"] >= p_["M_I"] * (1 - 1e-12)), gr[-1]["k"])
        f_ = fits[k]
        return k, f_["type12"].get("points", []) + f_["type1"].get("points", [])
    pairs, owner, cps = [], [], {}
    for pi, p_ in enumerate(pr["t15h"]):
        _, fl = fits_for(p_)
        if fl:
            cps[pi] = FN.couplings(p_, ch, x)
            for fi, q_ in enumerate(fl):
                cp = cps[pi]
                pairs.append((cp[0], cp[1], cp[2], q_["M_R_GeV"][0] / q_["M_R_GeV"][2], q_["M_R_GeV"][1] / q_["M_R_GeV"][2]))
                owner.append((pi, fi))
    f3_of = {o_: float(v_) for o_, v_ in zip(owner, FN.ceilings(pairs))}
    yfits = {k: NY.fits_of(yuk, k)[1] for k in NY.GRID}
    out, unmatched = [], 0
    for pi, p_ in enumerate(pr["t15h"]):
        k, fl = fits_for(p_)
        v_r = p_["M_I"] / p_["g_R"]
        good = []
        for fi, q_ in enumerate(fl):
            if q_["M_R3_GeV"] > 2 * f3_of[(pi, fi)] * v_r:
                continue
            f_need = (v_r / (4 * k_ * q_["M_R_per_dm"])) ** 2 * (1 + q_["r126"] ** 2)
            lam = (math.sqrt(f_need / (1 - f_need)) * (p_["M_I"] / v_r) ** 2 / c_mix) if f_need < 1 else math.inf
            if lam <= lam_max:
                j = next((j for j, y_ in enumerate(yfits.get(k, []))
                          if all(abs(a_ / b_ - 1) < 1e-9 for a_, b_ in zip(y_["M_R_GeV"], q_["M_R_GeV"]))), None)
                if j is None:
                    unmatched += 1
                else:
                    good.append([k, j])
        if good and p_["tau_p"] > lim:
            inv_a = cps[pi][0]
            out.append({"index": pi, "M_I": p_["M_I"], "lambda_SM": p_["lambda_SM"], "tau_p": p_["tau_p"],
                        "ps": [math.sqrt(4 * math.pi / a_) for a_ in inv_a], "fits": good})
    return {"potentials": out, "unmatched": unmatched}


def sm_yt(m_i):
    mh = S._comparison("m_h")[0]
    big_mt, _, full = S.anchored_state(None, mh, None)
    return S.run_sm(full, big_mt, m_i, 3, int(S.num("crit_steps_per_efold")))[3]


def reference(sel):
    """The reference couplings: the potential with the median M_I (lower middle), its Pati-Salam couplings and the SM's
    y_t at its M_I."""
    ps_ = sorted(sel["potentials"], key=lambda r_: r_["M_I"])
    p_ = ps_[(len(ps_) - 1) // 2]
    return {"index": p_["index"], "M_I": p_["M_I"], "ps": p_["ps"], "yt": sm_yt(p_["M_I"])}


def fit_mats(yuk, k, j):
    import ps15_neutrino_yukawas as NY
    return NY.fits_of(yuk, k)[1][j]["mats"]


def m_i_of_run(sel, k):
    return float(np.median([p_["M_I"] for p_ in sel["potentials"] if any(f_[0] == k for f_ in p_["fits"])]))


# ====================================================================== region S
def region_s(m_top):
    """lambda_eff(h) = 4 V(h)/h^4 of the SM at two loops with mu = h (the sim's three-loop running from M_t, the
    measured m_h), at N_REGION_S field values from H_S_LO to m_top (GeV), and at one loop."""
    mh = S._comparison("m_h")[0]
    crit = S.sm_criticality(S.planck_units()["E_P_GeV"])
    big_mt, _, full = S.anchored_state(None, mh, crit.get("smdr"))
    st, mu = full[:6] + [full[6]], big_mt
    rows = []
    for h in np.geomspace(H_S_LO, m_top, N_REGION_S):
        st = S.run_sm(st, mu, float(h), 3, int(S.num("crit_steps_per_efold")))
        mu = float(h)
        g1, g2, g3, yt, _, _, lam = st
        sm = (g2, math.sqrt(3 / 5) * g1, g3, yt)
        l1 = lam + 4 * v_sm_loops(sm, 1.0, lam, 1)
        l2 = lam + 4 * v_sm_loops(sm, 1.0, lam, 2)
        rows.append({"h": float(h), "lambda": lam, "leff1": l1, "leff2": l2})
    return rows


# ====================================================================== the parts
def dump(cache, name, obj):
    tmp = os.path.join(cache, name + ".json.tmp")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(obj, fh)
    os.replace(tmp, os.path.join(cache, name + ".json"))


def load(cache, name):
    with open(os.path.join(cache, name + ".json"), encoding="utf-8") as fh:
        return json.load(fh)


def stage(cache, fine, yuk):
    """selection.json and regionS.json (once)."""
    if not os.path.exists(os.path.join(cache, "selection.json")):
        sel = selection(fine, yuk)
        sel["reference"] = reference(sel)
        dump(cache, "selection", sel)
    sel = load(cache, "selection")
    if not os.path.exists(os.path.join(cache, "regionS.json")):
        top = 0.2 * max(p_["M_I"] for p_ in sel["potentials"])
        dump(cache, "regionS", {"rows": region_s(top)})
    return sel


def base_theory(sc, sel):
    ref = sel["reference"]
    return Theory(sc, ref["ps"], ref["yt"])


def run_scan(cache, w, j, n, sel):
    sc = Scalars()
    t = base_theory(sc, sel)
    r2 = Region2(sc)
    i_w = WIDTHS.index(w)
    pts = draw_points(sc, w, SEED + i_w, DRAWS)
    name = f"scan{i_w}_{j}of{n}"
    done = load(cache, name)["points"] if os.path.exists(os.path.join(cache, name + ".json")) else []
    have = {d_["draw"] for d_ in done}
    for i_, (draw, lam) in enumerate(pts):
        if i_ % n != j or draw in have:
            continue
        r_ = all_readings(t, r2, lam)
        r_["draw"] = draw
        done.append(r_)
        dump(cache, name, {"w": w, "kept": len(pts), "points": done})
    dump(cache, name, {"w": w, "kept": len(pts), "points": done, "complete": True})


def nu_tasks(sc, sel):
    """(fit, draw) pairs: every fit some potential admits, the first kept draw of each width."""
    fl = sorted({tuple(f_) for p_ in sel["potentials"] for f_ in p_["fits"]})
    dr = []
    for i_w, w in enumerate(WIDTHS):
        pts = draw_points(sc, w, SEED + i_w, 400)
        dr.append(pts[0][1])
    return [(list(f_), d_, lam) for f_ in fl for d_, lam in enumerate(dr[:N_DELTA])]


def run_nu(cache, yuk, j, n, sel):
    sc = Scalars()
    r2 = Region2(sc)
    ref = sel["reference"]
    tasks = nu_tasks(sc, sel)
    name = f"nu_{j}of{n}"
    done = load(cache, name)["rows"] if os.path.exists(os.path.join(cache, name + ".json")) else []
    have = {(tuple(d_["fit"]), d_["d"]) for d_ in done}
    for i_, (fit, d_, lam) in enumerate(tasks):
        if i_ % n != j or (tuple(fit), d_) in have:
            continue
        t = Theory(sc, ref["ps"], ref["yt"], fit_mats(yuk, *fit), m_i_of_run(sel, fit[0]))
        lt2 = r2.lt2(lam)
        a1 = critical(t, lam, lt2, 1)
        s_ = a1["lt1"]
        a2 = critical(t, lam, lt2, 2, start=(s_, s_ + 2e-3))
        b1 = critical(t, lam, lt2, 1, True)
        done.append({"fit": fit, "d": d_, "A2": a2, "A1": a1, "B1": b1})
        dump(cache, name, {"rows": done})
    dump(cache, name, {"rows": done, "complete": True})


def holdout_tasks(sel):
    """Six full calculations: the potentials with the lowest, median and highest M_I, each with its first admitted fit,
    at the first kept draw of w = 0.1 and of w = 1."""
    ps_ = sorted(sel["potentials"], key=lambda r_: r_["M_I"])
    pick = [ps_[0], ps_[(len(ps_) - 1) // 2], ps_[-1]]
    return [(p_, d_) for p_ in pick for d_ in (0, 2)]


def run_holdout(cache, yuk, sel):
    sc = Scalars()
    r2 = Region2(sc)
    out = []
    dr = [draw_points(sc, w, SEED + i_w, 400)[0][1] for i_w, w in enumerate(WIDTHS)]
    for p_, d_ in holdout_tasks(sel):
        fit = p_["fits"][0]
        lam = dr[d_]
        lt2 = r2.lt2(lam)
        t = Theory(sc, p_["ps"], sm_yt(p_["M_I"]), fit_mats(yuk, *fit), p_["M_I"])
        a1 = critical(t, lam, lt2, 1)
        a2 = critical(t, lam, lt2, 2, start=(a1["lt1"], a1["lt1"] + 2e-3))
        out.append({"index": p_["index"], "fit": fit, "d": d_, "A2": a2})
        dump(cache, "holdout", {"rows": out})
    dump(cache, "holdout", {"rows": out, "complete": True})


# ====================================================================== the report
def q_(x, p):
    return float(np.quantile(x, p)) if len(x) else math.nan


def checks_run(cache, yuk, sel, scans):
    """The self-checks' calculations (once; checks.json)."""
    path = os.path.join(cache, "checks.json")
    if os.path.exists(path):
        return load(cache, "checks")
    out = {}
    rng = np.random.default_rng(7)
    worst = 0.0
    for _ in range(4):
        lam, m2, yt, g, gp, gs = (rng.uniform(0.01, 0.15), rng.uniform(-0.05, 0.05), rng.uniform(0.4, 1.0),
                                  rng.uniform(0.4, 0.7), rng.uniform(0.3, 0.5), rng.uniform(0.5, 1.2))
        for q in (0.0, 0.7):
            a_ = MV.v2(sm_background(1.0, lam, m2, yt, g, gp, gs), q=q)
            b_ = degrassi_v2(1.0, lam, m2, yt, g, gp, gs, q)
            worst = max(worst, abs(a_ - b_) / abs(b_))
    bg = sm_background(1.0, 0.0, 0.0, 0.55, 0.0, 0.0, 0.6)
    sp = MV.spectrum(bg)
    le = 4 * (MV.v1(bg, sp) / K16 + MV.v2(bg, sp) / K16 ** 2)
    out["a"] = [worst, abs(le / degrassi_lambda_eff(0.55, 0.6) - 1)]
    sc = Scalars()
    t = base_theory(sc, sel)
    ref = sel["reference"]
    fit = sel["potentials"][0]["fits"][0]
    t_nu = Theory(sc, ref["ps"], ref["yt"], fit_mats(yuk, *fit), m_i_of_run(sel, fit[0]))
    out["b"] = [t.check_invariance(), t_nu.check_invariance()]
    firsts = [draw_points(sc, w, SEED + i_w, 400)[0][1] for i_w, w in enumerate(WIDTHS)]
    pt = point_at(t, firsts[0], 0.0, 1)
    curv = {}
    for ins in (True, False):
        curv[str(ins)] = [(pt.w2(e, t.s0, ins) - 2 * pt.w2(0.0, t.s0, ins) + pt.w2(-e, t.s0, ins)) / e ** 2
                          for e in (4e-3, 2e-3, 1e-3)]
    out["c"] = curv
    res_d = 0.0
    for lam in firsts:
        for lt in (0.0, -0.01):
            p2 = point_at(t, lam, lt, 2)
            e = RETUNE_STEP
            ds = _d1(lambda s: p2.vtot(0.0, s, 2), t.s0, e)
            dh = _d2(lambda h: p2.vtot(h, t.s0, 2), e)
            res_d = max(res_d, abs(ds), abs(dh), abs(smin(p2, 0.0, 2)[1] - t.s0))
    out["d"] = res_d
    r2 = Region2(sc)
    md = r2.md
    t_ch = Theory(sc, md.m["g"], md.yt)
    dev_e = []
    for lam in firsts:
        lt2 = r2.lt2(lam)
        mine = critical(t_ch, lam, lt2, 1, True, estimator="vp")
        theirs = VP.critical(md, r2.r2, np.array(lam))
        dev_e.append(abs(mine["L_crit"] - theirs["L_crit"]))
    out["e"] = dev_e
    dev_f = []
    for lam in firsts:
        p2 = point_at(t, lam, 0.0, 2)
        dev_f.append(abs(profile(p2, 2, h_small=H_SMALL)[0] - profile(p2, 2, h_small=H_SMALL / 2)[0]))
    out["f"] = dev_f
    dev_h = []
    by_draw = {(r_["w"], d_["draw"]): d_ for r_ in scans for d_ in r_["points"]}
    for i_w, w in enumerate(WIDTHS):
        d0 = by_draw.get((w, draw_points(sc, w, SEED + i_w, 400)[0][0]))
        if d0 is None or not math.isfinite(d0["A2"]["L_crit"]):
            continue
        lam = firsts[i_w]
        s_ = d0["A1"]["lt1"]
        fine = critical(t, lam, d0["lt2"], 2, n_h=2 * N_H, h_small=H_SMALL / 2, start=(s_, s_ + 2e-3))
        dev_h.append(abs(fine["L_crit"] - d0["A2"]["L_crit"]))
    out["h"] = dev_h
    dump(cache, "checks", out)
    return out


def report(cache, fine, yuk):
    t_start = time.perf_counter()
    sel = stage(cache, fine, yuk)
    scans = []
    for i_w, w in enumerate(WIDTHS):
        pts, kept = [], None
        for f_ in sorted(os.listdir(cache)):
            if f_.startswith(f"scan{i_w}_") and f_.endswith(".json"):
                r_ = load(cache, f_[:-5])
                pts += r_["points"]
                kept = r_["kept"]
        scans.append({"w": w, "kept": kept, "points": sorted(pts, key=lambda d_: d_["draw"])})
    nu_rows = []
    for f_ in sorted(os.listdir(cache)):
        if f_.startswith("nu_") and f_.endswith(".json"):
            nu_rows += load(cache, f_[:-5])["rows"]
    hold = load(cache, "holdout")["rows"]
    rs = load(cache, "regionS")["rows"]
    ck = checks_run(cache, yuk, sel, scans)
    ref = sel["reference"]
    pots = sel["potentials"]
    out = []
    w_ = out.append
    bar = "=" * 110
    w_(bar)
    w_("PS+15's VACUUM AT M_I AT TWO LOOPS, WITH THE RIGHT-HANDED NEUTRINOS: NO DEEPER POINT (theory/ps15_vacuum_two_loop.py)")
    w_(bar)
    g4, g2l, g2r = ref["ps"]
    w_(f"  {len(pots)} potentials keep the neutrinos and the proton (theory/ps15_threshold_neutrinos_fine.py, with f_1, f_2):"
       f" M_I {min(p_['M_I'] for p_ in pots):.2e}-{max(p_['M_I'] for p_ in pots):.2e} GeV, lambda_SM(M_I)"
       f" {min(p_['lambda_SM'] for p_ in pots):+.4f} to {max(p_['lambda_SM'] for p_ in pots):+.4f};"
       f" {len({tuple(f_) for p_ in pots for f_ in p_['fits']})} distinct fits admitted.")
    w_(f"  Reference couplings (the median-M_I potential, M_I = {ref['M_I']:.3e} GeV): g4 = {g4:.4f}, g2L = {g2l:.4f},"
       f" g2R = {g2r:.4f}, y_t = {ref['yt']:.4f}.")
    w_("")
    w_("REGION S: THE SM'S lambda_eff(h) AT mu = h, FROM 1e6 GeV TO 0.2 M_I (the sim's running from M_t, measured m_h)")
    w_("-" * 110)
    for r_ in rs[:: max(1, len(rs) // 8)] + [rs[-1]]:
        w_(f"    h = {r_['h']:.3e} GeV   lambda {r_['lambda']:+.5f}   lambda_eff one loop {r_['leff1']:+.5f}   two loops {r_['leff2']:+.5f}")
    s_ok = {}
    for p_ in pots:
        sub = [r_ for r_ in rs if r_["h"] <= 0.2 * p_["M_I"] * (1 + 1e-9)]
        s_ok[p_["index"]] = (min(r_["leff2"] for r_ in sub), min(r_["leff1"] for r_ in sub))
    n_s2 = sum(1 for v_ in s_ok.values() if v_[0] >= 0)
    n_s1 = sum(1 for v_ in s_ok.values() if v_[1] >= 0)
    w_(f"  Smallest lambda_eff up to 0.2 M_I(p): two loops {min(v_[0] for v_ in s_ok.values()):+.5f} to"
       f" {max(v_[0] for v_ in s_ok.values()):+.5f}; region S holds for {n_s2} of {len(pots)} potentials at two loops"
       f" ({n_s1} at one loop).")
    w_("")
    w_("REGIONS I AND II: THE CRITICAL lambda_SM(M_I) PER HEAVY-QUARTIC DRAW (reference couplings, the top alone)")
    w_("-" * 110)
    w_("  B1: light W, Z, top off, one loop (theory/ps15_vacuum_potential.py's reading); A1: every state, one loop;")
    w_("  A2: every state, two loops. The vacuum needs lambda_SM(M_I) > L_crit.")
    all_d = []
    for r_ in scans:
        pts = r_["points"]
        fin = [d_ for d_ in pts if all(math.isfinite(d_[k]["L_crit"]) for k in ("A2", "A1", "B1"))]
        all_d += [(r_["w"], d_) for d_ in pts]
        w_(f"  w = {r_['w']}: {len(pts)} kept points of {DRAWS} draws; {len(fin)} with every L_crit finite")
        for k in ("B1", "A1", "A2"):
            x = np.array([d_[k]["L_crit"] for d_ in fin])
            w_(f"    L_crit {k}    1/6, 1/2, 5/6 quantiles {q_(x, 1/6):+.2e} {q_(x, .5):+.2e} {q_(x, 5/6):+.2e}")
        dd = np.array([d_["A2"]["L_crit"] - d_["A1"]["L_crit"] for d_ in fin])
        de = np.array([d_["A1"]["L_crit"] - d_["B1"]["L_crit"] for d_ in fin])
        w_(f"    A2 - A1 (two loops) quantiles {q_(dd, 1/6):+.2e} {q_(dd, .5):+.2e} {q_(dd, 5/6):+.2e};"
           f" A1 - B1 (the light states) {q_(de, 1/6):+.2e} {q_(de, .5):+.2e} {q_(de, 5/6):+.2e}")
        reg = [d_["A2"]["region"] for d_ in fin]
        w_(f"    binding (A2): region I {reg.count('I')}, region II {reg.count('II')}")
    w_("")
    w_("THE NEUTRINO SECTOR: delta_nu = L_crit(fit) - L_crit(top alone), median over three draws")
    w_("-" * 110)
    dnu = {}
    for k in ("A2", "A1", "B1"):
        firsts = {}
        for r_ in scans:
            if r_["points"]:
                firsts[WIDTHS.index(r_["w"])] = r_["points"][0]
        per = {}
        for row in nu_rows:
            b0 = firsts.get(row["d"])
            if b0 is None or not (math.isfinite(row[k]["L_crit"]) and math.isfinite(b0[k]["L_crit"])):
                continue
            per.setdefault(tuple(row["fit"]), []).append(row[k]["L_crit"] - b0[k]["L_crit"])
        dnu[k] = {f_: float(np.median(v_)) for f_, v_ in per.items()}
        x = np.array(list(dnu[k].values()))
        w_(f"  {k}: {len(x)} fits, delta_nu {x.min() if len(x) else math.nan:+.2e} to {x.max() if len(x) else math.nan:+.2e}"
           f" (median {q_(x, .5):+.2e})")
    w_("")
    w_("THE VERDICT PER POTENTIAL: the fraction of heavy-quartic draws with lambda_SM(M_I) > L_crit + min over its fits delta_nu")
    w_("-" * 110)
    verdict = {}
    for k in ("A2", "A1", "B1"):
        fr = []
        for p_ in pots:
            dm = [dnu[k][tuple(f_)] for f_ in p_["fits"] if tuple(f_) in dnu[k]]
            if not dm or (k == "A2" and s_ok[p_["index"]][0] < 0) or (k == "A1" and s_ok[p_["index"]][1] < 0):
                fr.append(0.0)
                continue
            ds = [d_ for _, d_ in all_d if math.isfinite(d_[k]["L_crit"])] + [d_ for _, d_ in all_d if not math.isfinite(d_[k]["L_crit"])]
            ok = [p_["lambda_SM"] > d_[k]["L_crit"] + min(dm) for d_ in ds]
            fr.append(float(np.mean(ok)) if ok else 0.0)
        fr = np.array(fr)
        verdict[k] = fr
        w_(f"  {k}: some draw passes for {int(np.sum(fr > 0))} of {len(pots)} potentials, every draw for {int(np.sum(fr >= 1))};"
           f" the passing fraction {fr.min():.2f}-{fr.max():.2f} (median {np.median(fr):.2f})")
    fr = verdict["A2"]
    if n_s2 == 0 or np.all(fr == 0):
        word = "FAILED"
    elif np.any(fr >= 1):
        word = "PASSED"
    else:
        word = "TRADED"
    # within the two-loop error: every passing draw's margin below the median |A2 - A1|
    shift = float(np.median([abs(d_["A2"]["L_crit"] - d_["A1"]["L_crit"]) for _, d_ in all_d
                             if math.isfinite(d_["A2"]["L_crit"]) and math.isfinite(d_["A1"]["L_crit"])]))
    near = 0
    for p_, f_ in zip(pots, fr):
        if f_ <= 0:
            continue
        dm = min(dnu["A2"][tuple(x)] for x in p_["fits"] if tuple(x) in dnu["A2"])
        margins = [p_["lambda_SM"] - d_["A2"]["L_crit"] - dm for _, d_ in all_d if math.isfinite(d_["A2"]["L_crit"])]
        if max(margins) < shift:
            near += 1
    w_(f"  RESULT: the neutrino row is {word} at two loops (reading A2): "
       + {"FAILED": "no potential keeps the vacuum for any heavy-quartic draw.",
          "PASSED": "some potential keeps the vacuum for every heavy-quartic draw.",
          "TRADED": "potentials keep the vacuum for some heavy-quartic draws and not all; the heavy quartics absorb it."}[word])
    w_(f"  Of the potentials with a passing draw, {near} pass only within the median two-loop shift |A2 - A1| = {shift:.1e}.")
    w_("")
    w_("SELF-CHECKS")
    w_("-" * 110)
    res = []

    def add(name, ok, detail):
        res.append((name, bool(ok), detail))
    add("(a) theory/martin_v2.py reproduces Degrassi et al.'s two-loop SM potential (4 points, 2 scales) and their gaugeless"
        " lambda_eff", ck["a"][0] < 1e-10 and ck["a"][1] < 1e-10, f"{ck['a'][0]:.1e}, {ck['a'][1]:.1e}")
    bb = ck["b"]
    add("(b) the Yukawa structures are invariant, nine massless vectors at a generic (h, s) leave the fermion masses invariant",
        all(b_["bidoublet"] < 1e-12 and b_["majorana"] < 1e-12 and b_["massless"] == 9 and b_["mass_matrix"] < 1e-12 for b_ in bb),
        "; ".join(f"{b_['bidoublet']:.0e}, {b_['majorana']:.0e}, {b_['massless']}, {b_['mass_matrix']:.0e}" for b_ in bb))
    cr, cb = ck["c"]["True"], ck["c"]["False"]
    spread = lambda c_: (max(c_) - min(c_)) / abs(np.mean(c_))
    add("(c) the resummed two-loop part's h-curvature at (0, s0) converges (steps 4e-3, 2e-3, 1e-3 within 1 %)",
        spread(cr) < 0.01, f"resummed spread {spread(cr):.1e}; unsubtracted {spread(cb):.1e}")
    add("(d) after S1 + S2, dV/ds and d^2V/dh^2 at (0, s0) and s_min(0) - s0 vanish (< 1e-6; six points)", ck["d"] < 1e-6,
        f"{ck['d']:.1e}")
    add("(e) reading B1 at the chain's couplings reproduces theory/ps15_vacuum_potential.py's L_crit (three points, 1e-6)",
        max(ck["e"]) < 1e-6, f"max {max(ck['e']):.1e}")
    add("(f) the two-loop L moves < 5e-5 when the small h halves (three points)", max(ck["f"]) < 5e-5, f"max {max(ck['f']):.1e}")
    dev_g = []
    for row in hold:
        p_ = next(p for p in pots if p["index"] == row["index"])
        b0 = next((d_ for w, d_ in all_d if w == WIDTHS[row["d"]]), None)
        if b0 is None or tuple(row["fit"]) not in dnu["A2"]:
            continue
        model = b0["A2"]["L_crit"] + dnu["A2"][tuple(row["fit"])]
        dev_g.append(abs(row["A2"]["L_crit"] - model))
    add("(g) the additive model reproduces six full calculations (own couplings, fit, M_R/M_I) within 3e-4",
        len(dev_g) == 6 and max(dev_g) < 3e-4, f"{len(dev_g)} compared, max {max(dev_g) if dev_g else math.nan:.1e}")
    add("(h) L_crit (A2) moves < 1e-4 with the h grid doubled and the small h halved (three points)",
        len(ck["h"]) == 3 and max(ck["h"]) < 1e-4, f"max {max(ck['h']) if ck['h'] else math.nan:.1e}")
    add("(i) the selection reproduces the fine script's 41 potentials, every admitted fit found in the Yukawa runs",
        len(pots) == 41 and sel["unmatched"] == 0, f"{len(pots)} potentials, {sel['unmatched']} unmatched")
    for name, ok, detail in res:
        w_(f"  [{'PASS' if ok else 'FAIL'}] {name}  ({detail})")
    w_(bar)
    w_(f"  {sum(r_[1] for r_ in res)}/{len(res)} checks pass")
    w_(bar)
    w_(f"Elapsed: {time.perf_counter() - t_start:.0f} s")
    print("\n".join(out))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("--yuk", required=True)
    ap.add_argument("--fine", required=True)
    ap.add_argument("--part")
    a = ap.parse_args()
    os.makedirs(a.cache, exist_ok=True)
    sel = stage(a.cache, a.fine, a.yuk)
    if a.part is None:
        report(a.cache, a.fine, a.yuk)
        return 0
    kind, *rest = a.part.split(":")
    if kind == "scan":
        w, j, n = float(rest[0]), int(rest[1]), int(rest[2])
        run_scan(a.cache, w, j, n, sel)
    elif kind == "nu":
        run_nu(a.cache, a.yuk, int(rest[0]), int(rest[1]), sel)
    elif kind == "holdout":
        run_holdout(a.cache, a.yuk, sel)
    elif kind == "stage":
        pass
    else:
        raise SystemExit(f"unknown part {a.part}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
