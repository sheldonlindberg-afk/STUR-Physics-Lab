"""PS+15 with a modular family symmetry (A4 = Gamma_3, S4 = Gamma_4): every class, fitted (registered before any fit
was run).

QUESTION. theory/ps15_family_symmetry.py showed that no residual-symmetry class of A4, S4 or Delta(27) acting on the
three 16s makes PS+15's flavour sector predictive and fits the data: every class that relates the 13 charged-fermion
observables misses by at least 19.4 sigma. The remaining class of family symmetries the SO(10) literature uses is
modular: the Yukawa couplings are modular forms of one complex modulus tau, whose value is the only flavon
(Feruglio 2017; SO(10) x modular A4 with a 10 and a 126bar: Ding, King and Lu, arXiv:2108.09655). Does any such
model with PS+15's minimal Yukawa content predict relations among the masses and mixing, and do the data allow them?
Where it does, what does it predict for delta, the lightest neutrino mass and m_bb?

DEVELOPMENT RUNS (before registration, disclosed). The ranks of every class were computed while the 60-digit rank
code was tested (862 viable). To time and debug the fits, seven single classes were fitted to the real data (viable
indices 0, 200, 300, 400, 600, 650 and 800; one, index 600, an S4 class with r_c = 13, fitted exactly), and
one end-to-end pass with all other fits stubbed ran self-check (h) on two badly fitting classes: their synthetic data
were not recovered (best-fit points with large, cancelling couplings, where 400 LM iterations do not climb back from a
1e-3 perturbation; the scalar LM stalls at the same chi^2). No search setting was changed after those runs.
POST-REGISTRATION FIX (disclosed). The first registered run stopped in its first batch: at the tau a data seed's
W-and-tau fit reached, one class's coupling matrices were linearly dependent and the seed's final projection had no
unique solution. Such a seed is now replaced by an ordinary random start (data_seed). The second stalled: LAPACK's
complex SVD (OpenBLAS) never returns on a mass matrix that has overflowed to inf, which the scalar code scored as an
infinite cost (OverflowError); such a matrix now gets NaN masses, the same infinite cost, without the SVD. A class
whose fit raises now stops the run. After all 862 fits, the report stopped on a membership test that compared class
records (which now hold numpy arrays) with ==; it counts survivors from the verdicts instead. Nothing else changed.

THE FRAMEWORK. PS+15 is not supersymmetric, so the couplings are not required to be holomorphic: they are
polyharmonic Maass forms of level N (Qu and Ding, arXiv:2406.02527, "non-holomorphic modular flavor symmetry"),
which at weight k >= 3 are the ordinary modular forms and at k <= 2 add non-holomorphic ones (E2hat at k = 2, the
lifts of weight 2 - k forms at k <= 0, negative weights included). theory/modular_forms.py builds every multiplet
of weight -4, -2, 0, 2, 4, 6, 8, 10 at level 3 (A4) and level 4 (S4): the holomorphic ones from the eta and theta
functions and their products (up to weight 10, Ding-King-Lu's range), the non-holomorphic ones by Qu-Ding's lift
(their tabulated range, -4 to 2); its sources and checks are in its docstring.
  The three 16s form a triplet of Gamma_N with a common weight; the 10 and the 126 are singlets with their own
weights. Then 16 16 10 is invariant iff its coupling matrix is Y10(tau) = sum_s alpha_s B_s(tau), the B_s spanning
the invariant contractions of the weight k10 = 2 k_16 + k_H10 multiplets with the triplet's symmetric square and
the 10's singlet (theory/modular_forms.couplings), and the same for the 126 (weight k126); the field weights are
free, so every pair (k10, k126) occurs. Kinetic terms minimal (Qu-Ding Eq. (3.8)): with the three 16s in one
triplet the rescaling is family-universal and is absorbed into alpha (non-minimal Kahler terms would weaken any
prediction; not considered). Optionally generalized CP (Qu-Ding Section 3, tau -> -tau*, X = 1 in this basis): every
alpha real, tau the only source of CP violation in the couplings. A class is (Gamma_N; the 10's and the 126's
singlets; k10; k126; with or without gCP).
  Equivalences used to count classes, each checked (self-check (e)): for A4, 3 x 1' = 3 by a cyclic family
permutation, so only the 126's singlet relative to the 10's matters (the 10 is taken as 1); for S4, a triplet 3'
gives the same couplings as 3. The 10 and 126 Higgs singlets of S4 (1 or 1') are all kept.
  tau ranges over the fundamental domain of SL(2, Z) (|Re tau| <= 1/2, |tau| >= 1): a modular transformation of tau
changes the couplings by a family rotation and a factor (c tau + d)^k on each of Y10, Y126 (absorbed into alpha and,
with gCP, into the 126's phase and c, d below), so the observables are those of a point in the domain.

THE MASS MATRICES: PS+15's sum rule at M_I (Part T15), as in theory/ps15_family_symmetry.py (same code):
  M_u = Y10 + Y126, M_d = c Y10 + d Y126, M_e = c Y10 - 3 d Y126, M_D = Y10 - 3 Y126, M_R ~ Y126, M_L ~ Y126,
with c, d complex (the doublet mixing; kept complex with gCP too, as the earlier scan did on residual-CP spaces, so an
exclusion is not overstated) and, with gCP, a phase on Y126 relative to Y10. Neutrinos type I or types I + II in
Part Y4's direction parametrization. The couplings are imposed at M_I, as the earlier scan imposed its residual
symmetries (running from the modular-symmetric scale to M_I is not included).

METHOD (the earlier scan's, unchanged where not stated).
  1. The classes; for each the ranks of the same invariants (13 charged, r_c; plus six lepton ones, r_I and r_II)
     in all the class's real parameters, tau included, from forward-mode derivatives at 60 significant digits
     (theory/modular_ranks.py: the forms, lifts and couplings rebuilt from exact integer q-series with mpmath; tau
     derivatives analytic), at two random points that must agree, with every singular-value gap at least 1e20
     (double precision is not enough: its Jacobians are too ill-conditioned to give stable ranks). mpmath is
     needed only for this step. Viable as before (M_u, M_d, M_e, Y126 nonsingular, quark CP violation possible, at
     a random point; relative thresholds 1e-30 at 60 digits).
  2. Charged fit of every viable class, 13 data at PS+15's M_I with each observable's error (the earlier scan's
     data_at_mi): the earlier search (64 random starts, 400 iterations, best 8 refined by 20 kicks) plus 32 starts
     built from exact solutions of the general sum rule (the same pool), each placed in the family basis W and at
     the tau that bring it closest to the class (W and tau optimized together, 60 LM iterations) and projected.
     tau is a fit parameter: Re tau = sin(p)/2, Im tau = sqrt(1 - Re tau^2) + exp(p') (p' <= 3).
  3. Full fit of every class that survives step 2, 17 data, NO and IO, type I and I + II: the earlier full search
     (4 charged seeds, 16 fresh starts, 8 seeds from the general neutrino fits, best 4 refined by 8 kicks).
  Steps 2 and 3 evaluate the residuals and the Levenberg-Marquardt steps in numpy, all n + 1 points of a
  forward-difference Jacobian at once (the earlier scan's pure-Python LM, step for step), and take masses and mixing
  from singular value decompositions (the earlier scan's closed-form eigenvalues of M M^dagger lose up to a few per
  cent of the lightest mass to rounding; self-check (i)).

HYPOTHESES AND VERDICT RULES (fixed now; the earlier scan's N1-N5 with modular classes)
  M1  (counts, informational) Per group: classes, viable, r_c < 13, r_I < 19, r_II < 19.
  M2  (charged verdict) A class survives step 2 iff its best chi^2 gives n_sigma <= 3 by the sim's _joint_verdict
      with 13 data and r_c effective parameters.
  M3  (full verdict) A class survives iff for some (ordering, type) its best chi^2 gives n_sigma <= 3 with 17 data
      and min(r, 17) parameters (r = r_I or r_II): the dof are a lower bound, an exclusion never overstated.
  M4  (the answer) If no class survives M3 with dof >= 1: no modular A4 or S4 symmetry (in this framework: triplet
      16s, singlet 10 and 126, weights -4 to 10, minimal Kahler, with or without gCP) makes PS+15's flavour sector
      predictive and consistent with the data. If classes survive with dof >= 1, each is a prediction, listed with
      its group, singlets, weights, couplings and best tau.
  M5  (predictions, informational) For each surviving class: over its fits with chi^2 < 9, the ranges of delta,
      the lightest mass, sum m_nu and m_bb (dof = 0 classes are listed as consistent, not predictive).
SELF-CHECKS: (a) the representation matrices satisfy S^2 = (ST)^3 = T^N = 1, generate groups of order 12 and 24,
and sum d_r^2 = |G| with every irrep irreducible (sum |chi|^2 over the image = its order); (b) the weight-2 forms transform as their
multiplets under S at sample points (residual < 1e-12) and lead with Qu-Ding's q-expansion coefficients (1, -6, -18;
1, -8 sqrt3, 1, -4 sqrt2, -16 sqrt2); (c) holomorphic dimensions k + 1 (level 3) and 2k + 1 (level 4) for k = 2..10
and the multiplet content of Qu-Ding's tables at k = 4, 6; (d) every lift is modular under S (residual < 1e-10) and
its constant term equals Qu-Ding's printed value (13 constants: -9 ln3/(4 pi), -pi zeta(3)/(12 zeta(4)), ...); (e)
every coupling matrix is covariant under S (B(S tau) = tau^k rho_H(S)^-1 S B(tau) S), real under gCP (B(-tau*) =
conj B(tau)), Ding-King-Lu's coupling counts for A4 with a trivial 10 (3, 5, 5 at weights 6, 8, 10), S4's 3' = 3, and
A4's (1', h x 1') = (1, h) up to a family permutation, and the double-precision couplings span the independent 60-digit
ones; (f) the 60-digit rank reproduces the exact ranks of
theory/family_rank.py on the earlier scan's A4 classes (fixed bases), and agrees at two points with gap >= 1e20 for
every class; (g) the PMNS extraction and J > 0 (as before); (h) the pipeline recovers an exact solution: for the
three predictive classes closest to the data, synthetic data made at each one's best charged point (same errors) are
refitted by the whole step 2 (general solutions of the synthetic data as seeds, new random starts): chi^2 < 1;
(i) the vectorized fit code's residuals agree with a 40-digit evaluation within 1e-4 sigma wherever they are well
posed in double precision (>= 90% of random starts; the earlier scan's closed-form eigenvalues are shown alongside),
and its W-fit pieces with the scalar code within 1e-9.
    python3 theory/ps15_modular_symmetry.py > results/theory/ps15_modular_symmetry.txt
(long: run it in chunks with MODULAR_FIT_CACHE=<file> and MODULAR_FIT_BUDGET=<seconds>; each class is seeded by
its own index, so the result does not depend on how the run is split.)
"""
import cmath
import math
import os
import random
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ps15_family_symmetry as P  # noqa: E402
import modular_forms as MF  # noqa: E402
import modular_ranks as MR  # noqa: E402

S, F, R = P.S, P.F, P.R
SEED = 20261214
GROUPS = {"A4": 3, "S4": 4}
HIGGS = {"A4": [("1", "1"), ("1", "1'"), ("1", "1''")],
         "S4": [("1", "1"), ("1", "1'"), ("1'", "1"), ("1'", "1'")]}
P_MAX = 3.0


# ---------------------------------------------------------------------------------------------------------------------
# classes

def _tau_str(t_):
    return "none (every start failed)" if t_ is None else f"{t_.real:+.3f} + {t_.imag:.3f}i"


def tau_of(p0, p1):
    x = 0.5 * math.sin(p0)
    return complex(x, math.sqrt(1 - x * x) + math.exp(min(p1, P_MAX)))


def build_classes():
    out, mults, invs = [], {}, {}
    for g, lev in GROUPS.items():
        mults[g] = MF.all_multiplets(lev)
        for h in sorted({h_ for pair in HIGGS[g] for h_ in pair}):
            for k in MF.WEIGHTS:
                invs[(g, h, k)] = MF.couplings(mults[g]["out"][k], lev, "3", h)
        for h10, h126 in HIGGS[g]:
            for k10 in MF.WEIGHTS:
                for k126 in MF.WEIGHTS:
                    for kind in ("C", "R"):
                        f10 = {"kind": kind, "dim": len(invs[(g, h10, k10)]), "inv": invs[(g, h10, k10)],
                               "mults": mults[g]["out"][k10], "h": h10, "k": k10}
                        f126 = {"kind": kind, "dim": len(invs[(g, h126, k126)]), "inv": invs[(g, h126, k126)],
                                "mults": mults[g]["out"][k126], "h": h126, "k": k126}
                        out.append({"group": g, "level": lev, "f10": f10, "f126": f126, "kind": kind})
    return out, mults


def describe(c_):
    def part(f):
        names = sorted({f["mults"][i_["mult"]]["name"] for i_ in f["inv"]})
        return f"{f['h']}, weight {f['k']} ({f['dim']}: {', '.join(names)})"
    return f"{c_['group']}{' + gCP' if c_['kind'] == 'R' else ''}: 10 ~ {part(c_['f10'])}; 126 ~ {part(c_['f126'])}"


def bases(cls, tau):
    """The coupling matrices of the 10 and the 126 at tau (nested lists), memoized per class."""
    memo = cls.setdefault("_memo", {})
    key = (round(tau.real, 15), round(tau.imag, 15))
    if key not in memo:
        if len(memo) > 256:
            memo.clear()
        if "_fast" not in cls:
            cls["_fast"] = [MF.FastBasis(f["inv"], f["mults"], cls["level"]) for f in (cls["f10"], cls["f126"])]
        memo[key] = [fb_(tau).tolist() for fb_ in cls["_fast"]]
    return memo[key]


def tau_at(cls):
    return 2 * cls["layout"]["pairs"] + (1 if cls["layout"]["phi126"] else 0)


def matrices(u, cls):
    i = tau_at(cls)
    fb = bases(cls, tau_of(u[i], u[i + 1]))
    return P.matrices(list(u[:i]) + list(u[i + 2:]), cls, fb)


def resid_charged(u, cls, dat):
    o = P.charged_obs(matrices(u, cls))
    ms, rel, t = dat["ms"], dat["rel"], dat["targets"]
    r = [math.log(o[s_][i] / ms[s_][i]) / rel[s_][i] for s_ in "ude" for i in range(3)]
    r += [math.log(o[k_] / t[k_]) / rel[k_] for k_ in ("V_us", "V_cb", "V_ub")]
    r.append((o["J"] - t["J"]) / (rel["J"] * abs(t["J"])))
    return r


def resid_full(u, cls, dat, kind, order):
    mats = matrices(u, cls)
    r = resid_charged(u, cls, dat)
    lo = P.lepton_obs(P.nu_matrix(u, mats, cls, kind), mats["e"], order)
    nd = dat["nu"][order]
    r += [(lo["angles"][k_] - nd[k_][0]) / nd[k_][1] for k_ in ("s12sq", "s13sq", "s23sq")]
    r.append((lo["ratio"] - nd["ratio"][0]) / nd["ratio"][1])
    return r


# ---------------------------------------------------------------------------------------------------------------------
# the same residuals and Levenberg-Marquardt, vectorized over points (numpy): a forward-difference Jacobian is one call.
# Same layout, same observables, same cost rules, same damping schedule as resid_charged / resid_full and
# so10_flavour._levenberg_marquardt; eigenvectors from numpy's eigh. Self-check (i) compares them point by point.

def _bases_np(cls, taus):
    """Coupling matrices at each row's tau: arrays (B, n10, 3, 3), (B, n126, 3, 3)."""
    if "_fast" not in cls:
        cls["_fast"] = [MF.FastBasis(f["inv"], f["mults"], cls["level"]) for f in (cls["f10"], cls["f126"])]
    memo = cls.setdefault("_npmemo", {})
    if len(memo) > 512:
        memo.clear()
    out10, out126 = [], []
    for p0, p1 in taus:
        key = (float(p0), float(p1))
        if key not in memo:
            t = tau_of(*key)
            memo[key] = (cls["_fast"][0](t), cls["_fast"][1](t))
        out10.append(memo[key][0])
        out126.append(memo[key][1])
    return np.array(out10), np.array(out126)


def _coef_np(l_, a_, kind):
    return np.exp(l_) * (np.exp(1j * a_) if kind == "C" else np.cos(a_))


def matrices_np(U, cls):
    lay = cls["layout"]
    n10, n126 = lay["n10"], lay["n126"]
    i = tau_at(cls)
    b10, b126 = _bases_np(cls, U[:, i:i + 2])
    z10 = _coef_np(U[:, 0:2 * n10:2], U[:, 1:2 * n10:2], cls["f10"]["kind"])
    z126 = _coef_np(U[:, 2 * n10:2 * (n10 + n126):2], U[:, 2 * n10 + 1:2 * (n10 + n126):2], cls["f126"]["kind"])
    y10 = np.einsum("bn,bnij->bij", z10, b10.reshape(len(U), n10, 3, 3))
    y126 = np.einsum("bn,bnij->bij", z126, b126.reshape(len(U), n126, 3, 3))
    k = 2 * (n10 + n126)
    c = (np.exp(U[:, k]) * np.exp(1j * U[:, k + 1]))[:, None, None]
    d = (np.exp(U[:, k + 2]) * np.exp(1j * U[:, k + 3]))[:, None, None]
    if lay["phi126"]:
        y126 = y126 * np.exp(1j * U[:, 2 * lay["pairs"]])[:, None, None]
    return {"u": y10 + y126, "d": c * y10 + d * y126, "e": c * y10 - 3 * d * y126, "D": y10 - 3 * y126, "126": y126}


def _svd_asc(m):
    """Singular values (ascending) and the matching left singular vectors (columns): the masses and the
    eigenvectors of M M^dagger, accurate for hierarchical masses (eigenvalues of M M^dagger in closed form, as the
    scalar code does, lose the lightest mass to rounding: up to a few per cent for m_u at large m_t)."""
    ok = np.isfinite(m).all(axis=(1, 2))  # LAPACK's zgesdd (OpenBLAS) never returns on an overflowed matrix
    if not ok.all():
        s_ = np.full((len(m), 3), np.nan)
        u_ = np.full((len(m), 3, 3), np.nan + 0j)
        if ok.any():
            u_[ok], s_[ok], _ = np.linalg.svd(m[ok])
    else:
        u_, s_, _ = np.linalg.svd(m)
    return s_[:, ::-1], u_[:, :, ::-1]


def charged_obs_np(U, cls, mats=None):
    mats = matrices_np(U, cls) if mats is None else mats
    out, vec = {}, {}
    for s_ in "ude":
        out[s_], vec[s_] = _svd_asc(mats[s_])
    V = np.conj(np.swapaxes(vec["u"], 1, 2)) @ vec["d"]
    out.update({"V_us": np.abs(V[:, 0, 1]), "V_cb": np.abs(V[:, 1, 2]), "V_ub": np.abs(V[:, 0, 2]),
                "J": (V[:, 0, 1] * V[:, 1, 2] * np.conj(V[:, 0, 2]) * np.conj(V[:, 1, 1])).imag, "V": V})
    return out


def resid_charged_np(U, cls, dat, mats=None):
    o = charged_obs_np(U, cls, mats)
    ms, rel, t = dat["ms"], dat["rel"], dat["targets"]
    cols = [np.log(o[s_][:, i] / ms[s_][i]) / rel[s_][i] for s_ in "ude" for i in range(3)]
    cols += [np.log(o[k_] / t[k_]) / rel[k_] for k_ in ("V_us", "V_cb", "V_ub")]
    cols.append((o["J"] - t["J"]) / (rel["J"] * abs(t["J"])))
    return np.stack(cols, 1)


def _smax_np(m):
    return _svd_asc(m)[0][:, -1]


def resid_full_np(U, cls, dat, kind, order):
    mats = matrices_np(U, cls)
    r = resid_charged_np(U, cls, dat, mats)
    ok = np.isfinite(mats["126"]).all(axis=(1, 2))
    det = np.zeros(len(U), complex)
    det[ok] = np.linalg.det(mats["126"][ok])
    ok &= np.isfinite(det) & (det != 0)
    inv = np.full_like(mats["126"], np.nan)
    if ok.any():
        inv[ok] = np.linalg.inv(mats["126"][ok])
    K = mats["D"] @ inv @ np.swapaxes(mats["D"], 1, 2)
    if kind == "I":
        mn = K
    else:
        th, ph = U[:, -2], U[:, -1]
        mn = (np.cos(th) / _smax_np(K))[:, None, None] * K + \
            (np.sin(th) * np.exp(1j * ph) / _smax_np(mats["126"]))[:, None, None] * mats["126"]
    _, ue = _svd_asc(mats["e"])
    sn, un = _svd_asc(mn)
    en = sn ** 2
    cols = [0, 1, 2] if order == "NO" else [1, 2, 0]
    pm = np.conj(np.swapaxes(ue, 1, 2)) @ un[:, :, cols]
    ue3 = np.abs(pm[:, 0, 2]) ** 2
    ang = {"s12sq": np.abs(pm[:, 0, 1]) ** 2 / (1 - ue3), "s13sq": ue3, "s23sq": np.abs(pm[:, 1, 2]) ** 2 / (1 - ue3)}
    m2 = en[:, cols]
    ratio = (m2[:, 1] - m2[:, 0]) / ((m2[:, 2] - m2[:, 0]) if order == "NO" else (m2[:, 1] - m2[:, 2]))
    nd = dat["nu"][order]
    extra = [(ang[k_] - nd[k_][0]) / nd[k_][1] for k_ in ("s12sq", "s13sq", "s23sq")]
    extra.append((ratio - nd["ratio"][0]) / nd["ratio"][1])
    return np.concatenate([r, np.stack(extra, 1)], 1)


def _unitary_np(W):
    """ps15_family_symmetry._unitary for each row of W (B, 18)."""
    cols = []
    for j in range(3):
        v = W[:, 6 * j:6 * j + 6:2] + 1j * W[:, 6 * j + 1:6 * j + 6:2]
        for q in cols:
            v = v - (np.conj(q) * v).sum(1)[:, None] * q
        cols.append(v / np.sqrt((np.abs(v) ** 2).sum(1))[:, None])
    return np.stack(cols, 2)


def _project_np(bas, Y, kind, phase):
    """ps15_family_symmetry._project's residual matrix for each row: bas (B, n, 3, 3), Y (B, 3, 3)."""
    g = np.einsum("baij,bcij->bac", np.conj(bas), bas)
    h = np.einsum("baij,bij->ba", np.conj(bas), Y)
    ph = np.zeros(len(Y))
    if kind == "C":
        z = np.linalg.solve(g, h[..., None])[..., 0]
    else:
        if phase:
            zc = np.linalg.solve(g, h[..., None])[..., 0]
            ph = np.angle((zc * zc).sum(1)) / 2
        hr = (h * np.exp(-1j * ph)[:, None]).real
        z = np.linalg.solve(g.real, hr[..., None])[..., 0]
    fit = np.einsum("ba,baij->bij", z, bas) * np.exp(1j * ph)[:, None, None]
    return Y - fit


def lm_np(resid_b, u, iters):
    """so10_flavour._levenberg_marquardt, step for step, with the n + 1 points of each Jacobian in one call."""
    lmax, mu, h = S.num("yukawa_lm_log_max"), S.num("yukawa_lm_mu0"), S.num("yukawa_lm_step")
    floor, mu_max, stop = S.num("yukawa_lm_diag_floor"), S.num("yukawa_lm_mu_max"), S.num("yukawa_lm_chi2_stop")

    def cost(Y):
        with np.errstate(all="ignore"):
            try:
                R = resid_b(Y)
            except (ZeroDivisionError, ValueError, OverflowError, TypeError, np.linalg.LinAlgError):
                R = np.full((len(Y), 1), np.inf)
            c_ = (R * R).sum(1)
        c_[~np.isfinite(c_)] = np.inf
        c_[np.maximum(np.abs(Y[:, 0]), np.abs(Y[:, 2])) > lmax] = np.inf
        return c_, R
    u = np.array(u, float)
    n = len(u)
    cs, rs = cost(u[None, :])
    c, r = cs[0], rs[0]
    if not math.isfinite(c):
        return list(u), float(c)
    for _ in range(iters):
        cy, ry = cost(u[None, :] + h * np.eye(n))
        if not np.isfinite(cy).all():
            return list(u), float(c)
        jac = (ry - r[None, :]) / h
        jtj = jac @ jac.T
        g = jac @ r
        dg = np.diag(jtj)
        while True:
            a_ = jtj + np.diag(mu * np.maximum(dg, floor))
            try:
                step = np.linalg.solve(a_, -g)
            except np.linalg.LinAlgError:
                step = None
            if step is not None:
                cs, rs = cost((u + step)[None, :])
                cy1 = cs[0]
            else:
                cy1 = math.inf
            if cy1 < c:
                u, r, c, mu = u + step, rs[0], cy1, mu / 3
                break
            mu *= 4
            if mu > mu_max:
                return list(u), float(c)
        if c < stop:
            break
    return list(u), float(c)


def _search_np(resid_b, starts, rng, polish, kicks):
    """ps15_family_symmetry._search with lm_np."""
    lm = lambda u0: lm_np(resid_b, u0, int(S.num("so10_texture_fit_iters")))
    found = sorted(((c, u) for u, c in (lm(u0) for u0 in starts)), key=lambda t: t[0])
    hits = [u for c, u in found if c < 9]
    best = found[0] if found else (math.inf, None)
    for c0, u0 in found[:polish]:
        cur = (c0, u0)
        if cur[1] is None or not math.isfinite(c0):
            continue
        for _ in range(kicks):
            u, c = lm([v_ + rng.uniform(-1, 1) for v_ in cur[1]])
            if c < 9:
                hits.append(u)
            if c < cur[0]:
                cur = (c, u)
        if cur[0] < best[0]:
            best = cur
    return best, found, hits


# ---------------------------------------------------------------------------------------------------------------------
# ranks at 60 digits (theory/modular_ranks.py)

def class_rank(cls, rng):
    lev, g = cls["level"], cls["group"]
    mm = MP_MULTS[g]["out"]

    def basis_fn(tau):
        return tuple(MR.basis_at(MP_INVS[(g, f["h"], f["k"])], mm[f["k"]], tau, lev) for f in (cls["f10"], cls["f126"]))
    out = MR.mp_rank(cls["f10"], cls["f126"], basis_fn, rng)
    for k in ("gap_c", "gap_I", "gap_II", "low_c"):
        out[k] = float(out[k]) if out.get(k) is not None else None
    return out


def _ranks(cls_all):
    """Both rank points of every class with nonzero spaces (in parallel; each class seeded by its index)."""
    todo = [n for n, c_ in enumerate(cls_all) if c_["f10"]["dim"] and c_["f126"]["dim"]]

    def one(j_):
        c_ = cls_all[todo[j_]]
        rng = random.Random(SEED + 31 * todo[j_])
        return class_rank(c_, rng), class_rank(c_, rng)
    return dict(zip(todo, S._parallel_map(one, len(todo))))


MP_MULTS, MP_INVS = {}, {}


def build_mp():
    for g, lev in GROUPS.items():
        MP_MULTS[g] = MR.all_multiplets(lev)
        for h in sorted({h_ for pair in HIGGS[g] for h_ in pair}):
            for k in MF.WEIGHTS:
                MP_INVS[(g, h, k)] = MR.couplings(MP_MULTS[g]["out"][k], lev, "3", h)


# ---------------------------------------------------------------------------------------------------------------------
# fits

def data_seed(sol, cls, rng, extra, dat):
    """A general solution, in the family basis and at the tau that bring it closest to the class, projected."""
    y10, y126, c_, d_ = sol[:4]
    kd = cls["kind"]
    ph = cls["layout"]["phi126"]
    n10 = math.sqrt(sum(abs(x) ** 2 for r in y10 for x in r))
    n126 = math.sqrt(sum(abs(x) ** 2 for r in y126 for x in r))
    rot = lambda w, y: (lambda W: [[sum(W[k][i] * y[k][l] * W[l][j] for k in range(3) for l in range(3))
                                    for j in range(3)] for i in range(3)])(P._unitary(w))

    ys = (np.array(y10, complex), np.array(y126, complex))

    def resid(Wb):
        b10, b126 = _bases_np(cls, Wb[:, 18:20])
        Ub = _unitary_np(Wb[:, :18])
        r = []
        for y, b, p_, nn in ((ys[0], b10, False, n10), (ys[1], b126, ph, n126)):
            res = _project_np(b, np.swapaxes(Ub, 1, 2) @ y[None] @ Ub, kd, p_)
            r += [res[:, iu[0], iu[1]].real / nn, res[:, iu[0], iu[1]].imag / nn]
        return np.concatenate(r, 1)
    iu = np.triu_indices(3)
    w0 = [rng.uniform(-1, 1) for _ in range(18)] + [rng.uniform(-math.pi / 2, math.pi / 2), rng.uniform(-4, 0.7)]
    w, _ = lm_np(resid, w0, P.W_ITERS)
    fb = bases(cls, tau_of(w[18], w[19]))
    lmax = S.num("yukawa_lm_log_max") - 1
    u = []
    phi126 = 0.0
    for y, b, p_ in ((y10, fb[0], False), (y126, fb[1], ph)):
        try:
            z, phi, _ = P._project(b, rot(w, y), kd, p_)
        except TypeError:  # the scalar solver found the Gram matrix singular (it returns None)
            z = None
        if z is None or not all(cmath.isfinite(x) for x in z):
            # post-registration fix: the class's couplings are linearly dependent at the tau the seed fit reached
            # (no unique projection); the seed becomes an ordinary random start, so every class keeps its count
            return _start(cls, dat, rng, extra)
        for x in z:
            u += [max(math.log(abs(x)) if x != 0 else -lmax, -lmax), cmath.phase(x) if kd == "C" else (0.0 if x >= 0 else math.pi)]
        if p_:
            phi126 = phi
    u += [math.log(abs(c_)), cmath.phase(c_), math.log(abs(d_)), cmath.phase(d_)]
    if ph:
        u.append(phi126)
    u += [w[18], min(w[19], P_MAX)]
    if extra and len(sol) > 4:
        return u + list(sol[4])[:extra]
    return u + [rng.uniform(0, math.pi), rng.uniform(0, 2 * math.pi)][:extra]


def _start(cls, dat, rng, extra):
    ms = dat["ms"]
    lo, hi = math.log(ms["u"][0]), math.log(ms["u"][2])
    lc_lo, lc_hi = math.log(ms["d"][0] / ms["u"][2]), math.log(ms["d"][2] / ms["u"][0])
    lay = cls["layout"]
    u0 = []
    for _ in range(lay["n10"] + lay["n126"]):
        u0 += [rng.uniform(lo, hi), rng.uniform(0, 2 * math.pi)]
    for _ in range(2):
        u0 += [rng.uniform(lc_lo, lc_hi), rng.uniform(0, 2 * math.pi)]
    if lay["phi126"]:
        u0.append(rng.uniform(0, 2 * math.pi))
    u0 += [rng.uniform(-math.pi / 2, math.pi / 2), rng.uniform(-4, 0.7)]
    return u0 + [rng.uniform(0, math.pi), rng.uniform(0, 2 * math.pi)][:extra]


def charged_search(cls, dat, rng, sols):
    rc = lambda U: resid_charged_np(U, cls, dat)
    seeded = [data_seed(sols[j_ % len(sols)], cls, rng, 0, dat) for j_ in range(P.DATA_SEEDS)] if sols else []
    starts = [_start(cls, dat, rng, 0) for _ in range(int(S.num("so10_texture_fit_starts")))] + seeded
    return _search_np(rc, starts, rng, int(S.num("so10_texture_fit_polish")), int(S.num("so10_texture_fit_kicks")))


def fit_class(n, cls, dat):
    rng = S._UniformStream(SEED + 7919 * n)
    sols = dat["general"]
    rot = sols[n % len(sols):] + sols[:n % len(sols)] if sols else []
    (c_best, u_best), found, _ = charged_search(cls, dat, rng, rot)
    v_c = S._joint_verdict(c_best, 13, cls["rank"]["rank_c"])
    i = tau_at(cls)
    out = {"chi2_c": c_best, "verdict_c": v_c, "full": {}, "u_c": u_best,
           "tau_c": tau_of(u_best[i], u_best[i + 1]) if u_best is not None else None}
    if not v_c["survives"]:
        return out
    seeds = [u for c, u in found[:P.SEEDS_N] if u is not None and math.isfinite(c)]
    for kind in ("I", "I+II"):
        r_ = cls["rank"]["rank_I" if kind == "I" else "rank_II"]
        for order in ("NO", "IO"):
            extra = 2 if kind == "I+II" else 0
            st = [list(s_) + _start(cls, dat, rng, extra)[len(s_):] for s_ in seeds]
            st += [_start(cls, dat, rng, extra) for _ in range(P.STARTS_N)]
            pool = dat["general_full"][(kind, order)]["sols"]
            st += [data_seed(pool[(n + j_) % len(pool)], cls, rng, extra, dat) for j_ in range(P.DATA_SEEDS_N)] if pool else []
            rf = lambda U, kind=kind, order=order: resid_full_np(U, cls, dat, kind, order)
            (c_, u_), _, hits = _search_np(rf, st, rng, P.POLISH_N, P.KICKS_N)
            v_ = S._joint_verdict(c_, 17, min(r_, 17))
            preds = []
            for h_ in hits:
                try:
                    mats = matrices(h_, cls)
                    lo_ = P.lepton_obs(P.nu_matrix(h_, mats, cls, kind), mats["e"], order)
                except (ZeroDivisionError, ValueError):
                    continue
                preds.append(P._physical(lo_, dat["nu"][order], order))
            out["full"][(kind, order)] = {"chi2": c_, "verdict": v_, "rank": r_, "n_hits": len(preds),
                                          "preds": P._ranges(preds, dat["nu"][order]),
                                          "tau": tau_of(u_[i], u_[i + 1]) if u_ is not None else None}
    return out


def _guarded(n, cls, dat):
    try:
        return fit_class(n, cls, dat)
    except Exception:
        import traceback
        return traceback.format_exc()


def _fits(via, dat):
    """As theory/ps15_family_symmetry._fits, with MODULAR_FIT_CACHE and MODULAR_FIT_BUDGET."""
    path = os.environ.get("MODULAR_FIT_CACHE")
    if not path:
        return S._parallel_map(lambda k_: fit_class(k_, via[k_], dat), len(via))
    import pickle
    done = {}
    if os.path.exists(path):
        with open(path, "rb") as fh:
            done = pickle.load(fh)
    budget, t0 = float(os.environ.get("MODULAR_FIT_BUDGET", "inf")), time.time()
    todo = [k_ for k_ in range(len(via)) if k_ not in done]
    batch = 4 * (os.cpu_count() or 1)
    while todo and time.time() - t0 < budget:
        part, todo = todo[:batch], todo[batch:]
        for k_, f_ in zip(part, S._parallel_map(lambda j_: _guarded(part[j_], via[part[j_]], dat), len(part))):
            if isinstance(f_, str):  # stop rather than let the parallel map fall back to refitting serially
                print(f"[cache] class {k_} failed:\n{f_}", file=sys.stderr, flush=True)
                sys.exit(4)
            done[k_] = f_
        with open(path + ".tmp", "wb") as fh:
            pickle.dump(done, fh)
        os.replace(path + ".tmp", path)
        print(f"[cache] {len(done)} of {len(via)} classes fitted ({time.time() - t0:.0f} s)", file=sys.stderr, flush=True)
    if len(done) < len(via):
        print(f"[cache] incomplete: {len(done)} of {len(via)}; run again to continue", file=sys.stderr)
        sys.exit(3)
    return [done[k_] for k_ in range(len(via))]


# ---------------------------------------------------------------------------------------------------------------------
# self-checks

PAPER_C0 = {  # Qu-Ding's constant terms c+_1(0) of the lifted multiplets (Eqs. (C.32)-(C.37), (C.46)-(C.54))
    ("A4", 0, "3"): -9 * math.log(3) / (4 * math.pi),
    ("A4", -2, "1"): -math.pi * 1.2020569031595942 / (12 * 1.0823232337111382),
    ("A4", -2, "3"): math.pi * 1.2020569031595942 / (40 * 1.0823232337111382),
    ("A4", -4, "1"): math.pi * 1.0369277551433699 / (80 * 1.0173430619844491),
    ("A4", -4, "3"): -3 * math.pi * 1.0369277551433699 / (728 * 1.0173430619844491),
    ("S4", 0, "2"): -4 * math.log(2) / math.pi,
    ("S4", 0, "3"): -2 * math.log(2) / math.pi,
    ("S4", -2, "1"): -math.pi * 1.2020569031595942 / (12 * 1.0823232337111382),
    ("S4", -2, "2"): math.pi * 1.2020569031595942 / (30 * 1.0823232337111382),
    ("S4", -2, "3"): math.pi * 1.2020569031595942 / (240 * 1.0823232337111382),
    ("S4", -4, "1"): math.pi * 1.0369277551433699 / (80 * 1.0173430619844491),
    ("S4", -4, "2"): -math.pi * 1.0369277551433699 / (168 * 1.0173430619844491),
    ("S4", -4, "3"): -math.pi * 1.0369277551433699 / (5376 * 1.0173430619844491),
}
PAPER_TABLES = {("A4", 4): ["1", "1'", "3"], ("A4", 6): ["1", "3", "3"], ("S4", 4): ["1", "2", "3", "3'"],
                ("S4", 6): ["1", "1'", "2", "3", "3", "3'"]}


def _span_equal(a, b):
    """Row spaces of two complex matrices (rows: stacked coupling matrices) coincide."""
    if len(a) != len(b):
        return False
    if not len(a):
        return True
    ra = np.linalg.matrix_rank(np.array(a), tol=1e-8)
    rb = np.linalg.matrix_rank(np.array(b), tol=1e-8)
    rab = np.linalg.matrix_rank(np.array(list(a) + list(b)), tol=1e-8)
    return ra == rb == rab


def self_checks(cls_all, mults, dat):
    checks = []
    add = lambda name, ok, detail: checks.append((name, bool(ok), detail))
    # (a)
    ok, det = True, []
    for g, lev in GROUPS.items():
        reps = MF.irreps(lev)
        sizes = []
        for lab, r in reps.items():
            s_, t_ = r["S"].astype(complex), MF.t_matrix(r["c"], lev)
            d = len(r["c"])
            e = np.eye(d)
            ok &= np.allclose(s_ @ s_, e) and np.allclose(np.linalg.matrix_power(s_ @ t_, 3), e) and \
                np.allclose(np.linalg.matrix_power(t_, lev), e)
            els = MF.group_elements(r, lev)
            sizes.append(len(els))
            chi2 = sum(abs(np.trace(x)) ** 2 for x in els)
            if d > 1:  # irreducible: sum |chi|^2 over the image = its order (S4's 2 is not faithful: image S3)
                ok &= abs(chi2 - len(els)) < 1e-8
        order = 12 if g == "A4" else 24
        ok &= max(sizes) == order and sum(len(r["c"]) ** 2 for r in reps.values()) == order
        det.append(f"{g}: order {max(sizes)}, sum d^2 {sum(len(r['c']) ** 2 for r in reps.values())}")
    add("(a) S^2 = (ST)^3 = T^N = 1 in every irrep; orders 12 (A4), 24 (S4); sum d_r^2 = |G|; irreducible", ok,
        "; ".join(det))
    # (b)
    worst, lead_ok = 0.0, True
    want = {3: [1.0, -6.0, -18.0], 4: [1.0, -8 * math.sqrt(3), 1.0, -4 * math.sqrt(2), -16 * math.sqrt(2)]}
    for lev in (3, 4):
        comps, _ = MF.weight2(lev)
        s2, _ = MF.weight2_s(lev)
        fns = [MF.Fn(c) for c in comps]
        for tau in MF.SAMPLE:
            v1, _, _ = MF.evaluate(fns, -1 / tau, lev)
            v0, _, _ = MF.evaluate(fns, tau, lev)
            worst = max(worst, float(np.abs(v1 - tau ** 2 * (s2 @ v0)).max()))
        leads = [c[np.nonzero(np.abs(c) > 1e-12)[0][0]] for c in comps]
        lead_ok &= np.allclose(leads, want[lev], rtol=1e-12)
    add("(b) weight-2 forms: S covariance at sample points; Qu-Ding's leading q-coefficients", worst < 1e-12 and lead_ok,
        f"max S residual {worst:.1e}")
    # (c)
    ok, det = True, []
    for g, lev in GROUPS.items():
        for k, h in mults[g]["hol"].items():
            ok &= h["dim"] == (k + 1 if lev == 3 else 2 * k + 1) and h["S_resid"] < 1e-10
            if (g, k) in PAPER_TABLES:
                ok &= h["reps"] == sorted(PAPER_TABLES[(g, k)])
        det.append(f"{g} dims " + ", ".join(str(h['dim']) for h in mults[g]["hol"].values()))
    add("(c) holomorphic dimensions k + 1 (level 3), 2k + 1 (level 4), k = 2..10; Qu-Ding's multiplets at k = 4, 6", ok,
        "; ".join(det))
    # (d)
    worst, dev, n_ = 0.0, 0.0, 0
    for g in GROUPS:
        for (k, lab), v in mults[g]["lifts"].items():
            worst = max(worst, v["resid"])
            ref = PAPER_C0.get((g, k, lab))
            if ref is not None:
                dev = max(dev, abs(v["c0"].real - ref) / abs(ref) + abs(v["c0"].imag))
                n_ += 1
    add("(d) lifts (Qu-Ding Eq. (2.47)) modular under S; constant terms equal Qu-Ding's printed values",
        worst < 1e-10 and dev < 1e-9 and n_ == len(PAPER_C0), f"{n_} lifts, max S residual {worst:.1e}, max constant "
        f"deviation {dev:.1e}")
    # (e)
    rng = random.Random(SEED)
    cov, cpw = 0.0, 0.0
    for g, lev in GROUPS.items():
        reps = MF.irreps(lev)
        sf = reps["3"]["S"]
        for h in sorted({h_ for pair in HIGGS[g] for h_ in pair}):
            for k in MF.WEIGHTS:
                invs = MF.couplings(mults[g]["out"][k], lev, "3", h)
                tau = complex(rng.uniform(-0.3, 0.3), rng.uniform(1.0, 1.3))
                b0 = MF.basis_at(invs, mults[g]["out"][k], tau, lev)
                b1 = MF.basis_at(invs, mults[g]["out"][k], -1 / tau, lev)
                bc = MF.basis_at(invs, mults[g]["out"][k], -tau.conjugate(), lev)
                sh = reps[h]["S"][0, 0]
                for (x0, _, _), (x1, _, _), (xc, _, _) in zip(b0, b1, bc):
                    sc = max(np.abs(x0).max(), 1e-300)
                    cov = max(cov, np.abs(x1 - tau ** k / sh * (sf @ x0 @ sf)).max() / sc)
                    cpw = max(cpw, np.abs(xc - x0.conj()).max() / sc)
    dkl = [len(MF.couplings(mults["A4"]["out"][k], 3, "3", "1")) for k in (6, 8, 10)]
    s4p = all(_span_equal([b.flatten() for b, _, _ in MF.basis_at(MF.couplings(mults["S4"]["out"][k], 4, "3'", h),
                                                                  mults["S4"]["out"][k], 0.13 + 1.07j, 4)],
                          [b.flatten() for b, _, _ in MF.basis_at(MF.couplings(mults["S4"]["out"][k], 4, "3", h),
                                                                  mults["S4"]["out"][k], 0.13 + 1.07j, 4)])
              for k in MF.WEIGHTS for h in ("1", "1'"))
    fdev = 0.0
    span_ok, span_n = 0, 0  # the float couplings span what the 60-digit ones span (the fits use the former)
    for (g, h, k), mi in sorted(MP_INVS.items()):
        lev = GROUPS[g]
        fi = MF.couplings(mults[g]["out"][k], lev, "3", h)
        for tau in (0.17 + 1.09j, -0.29 + 1.21j):
            bf = [b.flatten() for b, _, _ in MF.basis_at(fi, mults[g]["out"][k], tau, lev)]
            fast = MF.FastBasis(fi, mults[g]["out"][k], lev)(tau)
            fdev = max([fdev] + [float(np.abs(x - y.reshape(3, 3)).max() / max(np.abs(y).max(), 1e-300))
                                 for x, y in zip(fast, bf)])
            bm = [np.array([complex(x) for row in b for x in row]) for b, _, _ in
                  MR.basis_at(mi, MP_MULTS[g]["out"][k], MR.mp.mpc(tau.real, tau.imag), lev)]
            nrm = lambda v: v / max(np.abs(v).max(), 1e-300)
            span_n += 1
            span_ok += _span_equal([nrm(v) for v in bf], [nrm(v) for v in bm])
    perm_ok = True
    nxt = {"1": "1'", "1'": "1''", "1''": "1"}
    for k in MF.WEIGHTS:
        for h in ("1", "1'", "1''"):
            a_ = MF.couplings(mults["A4"]["out"][k], 3, "3", h)
            b_ = MF.couplings(mults["A4"]["out"][k], 3, "3", nxt[h])
            good = False
            for sh_ in (1, 2):
                pm = np.roll(np.eye(3), sh_, axis=0)
                rows_a, rows_b = [], []
                for tau in (0.11 + 1.04j, -0.23 + 1.31j):
                    ba = MF.basis_at(a_, mults["A4"]["out"][k], tau, 3)
                    bb = MF.basis_at(b_, mults["A4"]["out"][k], tau, 3)
                    rows_a.append([(pm.T @ x @ pm).flatten() for x, _, _ in ba])
                    rows_b.append([x.flatten() for x, _, _ in bb])
                st_a = [np.concatenate([r[i] for r in rows_a]) for i in range(len(a_))]
                st_b = [np.concatenate([r[i] for r in rows_b]) for i in range(len(b_))]
                good |= _span_equal(st_a, st_b)
            perm_ok &= good
    add("(e) couplings: S covariance B(S tau) = tau^k rho_H(S)^-1 S B S; gCP B(-tau*) = conj B; Ding-King-Lu's counts "
        "(A4, trivial 10: 3, 5, 5 at weights 6, 8, 10); S4 3' = 3; A4 (1', h x 1') = (1, h) up to a family permutation; "
        "the double-precision couplings span the 60-digit ones (theory/modular_ranks.py, built independently); the fits' "
        "vectorized evaluation (FastBasis) = basis_at",
        cov < 1e-9 and cpw < 1e-12 and dkl == [3, 5, 5] and s4p and perm_ok and span_ok == span_n and fdev < 1e-12,
        f"covariance {cov:.1e}, gCP {cpw:.1e}, counts {dkl}, 3'=3 {s4p}, permutation {perm_ok}, "
        f"float = mp spans {span_ok} of {span_n}, FastBasis deviation {fdev:.1e}")
    # (f) the mp rank against the exact one (theory/family_rank.py), on the earlier scan's A4 classes (fixed
    # bases, converted exactly from Q(zeta12) to 60 digits)
    from fractions import Fraction
    def qmp(e):
        a_, b_, c_, d_ = e.comps() if hasattr(e, "comps") else (e.a, e.b, Fraction(0), Fraction(0))
        f_ = lambda q: MR.mp.mpf(q.numerator) / q.denominator
        w = MR.mp.mpc(-0.5, MR.mp.sqrt(3) / 2)
        return f_(a_) + f_(b_) * w + MR.mp.mpc(0, 1) * (f_(c_) + f_(d_) * w)
    def fixed(o):
        z = [[0] * 3 for _ in range(3)]
        return [(F.sym_from_vec([qmp(e) for e in b]), z, z) for b in o["basis"]]
    reps = F.family_reps()
    a4 = reps["A4 (3)"]
    a4["subgroups"] = F.subgroups(a4["els"])
    opts = F.field_options(a4)
    rr = random.Random(SEED + 5)
    draw = lambda: rr.randrange(R.P)
    agree, tried, fgap = 0, 0, float("inf")
    keys = ("rank_c", "rank_I", "rank_II", "masses", "y126_invertible", "cp")
    for o10 in opts[::3]:
        for o126 in opts[::4]:
            ex = R.class_rank(o10, o126, draw)
            b10, b126 = fixed(o10), fixed(o126)
            got = MR.mp_rank(o10, o126, lambda tau: (b10, b126), random.Random(SEED + tried), with_tau=False)
            tried += 1
            agree += all(got[k] == ex[k] for k in keys)
            fgap = min([fgap] + [float(got[k]) for k in ("gap_c", "gap_I", "gap_II") if got.get(k) is not None])
    gaps = min(min(c_["rank"]["gap_c"], c_["rank"]["gap_I"], c_["rank"]["gap_II"]) for c_ in cls_all if c_["viable"])
    add("(f) 60-digit rank = exact rank (theory/family_rank.py) on the earlier scan's A4 classes; every viable "
        "class's ranks agree at two points; every singular-value gap >= 1e20",
        agree == tried and all(c_["rank_agree"] for c_ in cls_all) and min(gaps, fgap) >= 1e20,
        f"{agree} of {tried} agree (smallest gap {fgap:.1e}); scan's smallest gap {gaps:.1e}")
    # (g)
    x = S._float_inputs()
    worst = 0.0
    for o in ("NO", "IO"):
        p_ = S.nu_params(x, o)
        u_ = S.pmns(p_["s12sq"], p_["s13sq"], p_["s23sq"], p_["delta"])
        ms_ = S.nu_masses(p_, o, 0.01)
        mn = [[sum(u_[i][k] * ms_[k] * u_[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
        me = [[complex(v_) if i == j else 0j for j, v_ in enumerate((1, 2, 3))] for i in range(3)]
        a_ = P.lepton_obs(mn, me, o)["angles"]
        worst = max(worst, *(abs(a_[k] / p_[k] - 1) for k in ("s12sq", "s13sq", "s23sq")),
                    abs((a_["delta"] - p_["delta"] + math.pi) % (2 * math.pi) - math.pi))
    add("(g) the PMNS extraction recovers NuFIT's angles and delta; the data's J at M_I > 0",
        worst < 1e-9 and dat["targets"]["J"] > 0, f"max dev {worst:.1e}; J = {dat['targets']['J']:.3e}")
    # (i) the vectorized residuals (used by every fit) against a 40-digit evaluation of the same observables from
    # the same double-precision mass matrices; the scalar code of the earlier scan alongside, for information
    # Points where the observables are ill-posed in double precision (a relative change of 1e-14 in the parameters
    # moves a residual by more than 1e-6 sigma: near-degenerate masses at random starts) are counted, not compared.
    rng = random.Random(SEED + 9)
    gen = np.random.default_rng(SEED)
    dn, ds, dw, n_ok, n_all = 0.0, 0.0, 0.0, 0, 0
    for c_ in [c_ for c_ in cls_all if c_["viable"]][::20]:
        for _ in range(4):
            u = _start(c_, dat, rng, 2)
            for kind, order in ((None, None), ("I", "NO"), ("I", "IO"), ("I+II", "NO"), ("I+II", "IO")):
                uu = u if kind == "I+II" else u[:-2]
                if kind is None:
                    f_np = lambda U: resid_charged_np(U, c_, dat)
                    sca = np.array(resid_charged(uu, c_, dat))
                else:
                    f_np = lambda U, kind=kind, order=order: resid_full_np(U, c_, dat, kind, order)
                    sca = np.array(resid_full(uu, c_, dat, kind, order))
                Up = np.array([uu]) * (1 + 1e-14 * gen.standard_normal((8, len(uu))))
                with np.errstate(all="ignore"):
                    spread = float(np.ptp(f_np(np.vstack([np.array([uu]), Up])), 0).max())
                n_all += 1
                if not spread < 1e-6:
                    continue
                n_ok += 1
                mats = {k_: v_[0] for k_, v_ in matrices_np(np.array([uu]), c_).items()}
                ref = _resid_mp(mats, uu, dat, kind, order)
                dn = max(dn, float(np.abs(f_np(np.array([uu]))[0] - ref).max()))
                ds = max(ds, float(np.abs(sca - ref).max()))
            w = [rng.uniform(-1, 1) for _ in range(18)] + [rng.uniform(-1.5, 1.5), rng.uniform(-4, 0.7)]
            fb = bases(c_, tau_of(w[18], w[19]))
            b10, b126 = _bases_np(c_, np.array([w[18:20]]))
            dw = max(dw, float(np.abs(_unitary_np(np.array([w[:18]]))[0] - np.array(P._unitary(w))).max()))
            y = np.array([[rng.uniform(-1, 1) + 1j * rng.uniform(-1, 1) for _ in range(3)] for _ in range(3)])
            y = y + y.T
            for b_s, b_n, ph in ((fb[0], b10, False), (fb[1], b126, c_["layout"]["phi126"])):
                r1 = np.array(P._project(b_s, y.tolist(), c_["kind"], ph)[2])
                r2 = _project_np(b_n, y[None], c_["kind"], ph)[0]
                dw = max(dw, float(np.abs(r1 - r2).max() / np.abs(y).max()))
    add("(i) the vectorized fit code (numpy, singular value decompositions): residuals at random starts within 1e-4 "
        "sigma of a 40-digit evaluation wherever they are well posed in double precision (at least 90% of the points); "
        "its W-fit pieces = the scalar code's within 1e-9",
        dn < 1e-4 and dw < 1e-9 and n_ok >= 0.9 * n_all,
        f"numpy {dn:.1e} sigma at {n_ok} of {n_all} points; W fit {dw:.1e}; the earlier scan's scalar code "
        f"(closed-form eigenvalues) {ds:.1e} sigma")
    return checks


def _resid_mp(mats, u, dat, kind, order):
    """resid_charged / resid_full at 40 digits from the given double-precision matrices (self-check (i))."""
    mp = MR.mp
    with mp.workdps(40):
        M = {k_: mp.matrix([[mp.mpc(complex(x)) for x in row] for row in v_]) for k_, v_ in mats.items()}

        def svd_asc(m):
            u_, s_, _ = mp.svd_c(m)
            o = sorted(range(3), key=lambda k: s_[k])
            return [s_[k] for k in o], [[u_[i, k] for i in range(3)] for k in o]  # vec[k][i]
        ms, rel, t = dat["ms"], dat["rel"], dat["targets"]
        r, vec = [], {}
        for s_ in "ude":
            sv, vec[s_] = svd_asc(M[s_])
            r += [mp.log(sv[i] / ms[s_][i]) / rel[s_][i] for i in range(3)]
        v = [[mp.fsum(mp.conj(vec["u"][i][k]) * vec["d"][j][k] for k in range(3)) for j in range(3)] for i in range(3)]
        r += [mp.log(abs(v[i][j]) / t[k_]) / rel[k_] for k_, (i, j) in (("V_us", (0, 1)), ("V_cb", (1, 2)),
                                                                        ("V_ub", (0, 2)))]
        jj = mp.im(v[0][1] * v[1][2] * mp.conj(v[0][2]) * mp.conj(v[1][1]))
        r.append((jj - t["J"]) / (rel["J"] * abs(t["J"])))
        if kind is not None:
            K = M["D"] * mp.inverse(M["126"]) * M["D"].T
            if kind == "I":
                mn = K
            else:
                smax = lambda m: max(mp.svd_c(m, compute_uv=False))
                mn = (mp.cos(u[-2]) / smax(K)) * K + (mp.sin(u[-2]) * mp.expj(u[-1]) / smax(M["126"])) * M["126"]
            _, ue = svd_asc(M["e"])
            sn, un = svd_asc(mn)
            cols = (0, 1, 2) if order == "NO" else (1, 2, 0)
            pm = [[mp.fsum(mp.conj(ue[i][k]) * un[cols[j]][k] for k in range(3)) for j in range(3)] for i in range(3)]
            ue3 = abs(pm[0][2]) ** 2
            ang = {"s12sq": abs(pm[0][1]) ** 2 / (1 - ue3), "s13sq": ue3, "s23sq": abs(pm[1][2]) ** 2 / (1 - ue3)}
            m2 = [sn[c] ** 2 for c in cols]
            ratio = (m2[1] - m2[0]) / ((m2[2] - m2[0]) if order == "NO" else (m2[1] - m2[2]))
            nd = dat["nu"][order]
            r += [(ang[k_] - nd[k_][0]) / nd[k_][1] for k_ in ("s12sq", "s13sq", "s23sq")]
            r.append((ratio - nd["ratio"][0]) / nd["ratio"][1])
        return np.array([float(x) for x in r])


def recovery_check(via, dat):
    """(h): synthetic data at the best charged point of the three predictive classes closest to the data, refitted."""
    pred = sorted([c_ for c_ in via if c_["rank"]["rank_c"] < 13 and c_["fit"]["u_c"] is not None],
                  key=lambda c_: c_["fit"]["chi2_c"])[:3]
    res = []
    for n, c_ in enumerate(pred):
        o = charged_obs_np(np.array([c_["fit"]["u_c"]]), c_)  # the observables the fits use
        d2 = dict(dat)
        d2["ms"] = {s_: [float(x) for x in o[s_][0]] for s_ in "ude"}
        d2["targets"] = {k_: float(o[k_][0]) for k_ in ("V_us", "V_cb", "V_ub", "J")}
        d2["V"] = None
        sols = synthetic_general(c_, d2)
        rng = S._UniformStream(SEED + 104729 * (n + 1))
        (c2, _), _, _ = charged_search(c_, d2, rng, sols)
        res.append((describe(c_), c_["fit"]["chi2_c"], c2, len(sols)))
    return res


def synthetic_general(c_, d2):
    """Exact general solutions for synthetic data (Part Y2's construction, which takes the CKM matrix in the
    standard form): the standard-form matrix with the synthetic point's |V_us|, |V_cb|, |V_ub|, J and |V_cd|."""
    v = charged_obs_np(np.array([c_["fit"]["u_c"]]), c_)["V"][0].tolist()
    s13 = abs(v[0][2])
    c13 = math.sqrt(1 - s13 ** 2)
    s12, s23 = abs(v[0][1]) / c13, abs(v[1][2]) / c13
    c12, c23 = math.sqrt(1 - s12 ** 2), math.sqrt(1 - s23 ** 2)
    j_ = (v[0][1] * v[1][2] * v[0][2].conjugate() * v[1][1].conjugate()).imag
    cosd = (abs(v[1][0]) ** 2 - (s12 * c23) ** 2 - (c12 * s23 * s13) ** 2) / (2 * s12 * c23 * c12 * s23 * s13)
    sind = j_ / (c12 * c23 * c13 ** 2 * s12 * s23 * s13)
    d2["V"] = S.pmns(s12 ** 2, s13 ** 2, s23 ** 2, math.atan2(sind, cosd))
    return P.general_solutions(d2)


# ---------------------------------------------------------------------------------------------------------------------

def main():
    t0 = time.perf_counter()
    print("=" * 78)
    print("PS+15 WITH A MODULAR FAMILY SYMMETRY (A4 = Gamma_3, S4 = Gamma_4): EVERY CLASS, FITTED")
    print("=" * 78)
    cls_all, mults = build_classes()
    build_mp()
    rk = _ranks(cls_all)
    for i, c_ in enumerate(cls_all):
        c_["layout"] = P.layout(c_)
        if i not in rk:
            c_["rank"], c_["rank_agree"], c_["viable"] = None, True, False
            continue
        a_, b_ = rk[i]
        c_["rank"] = a_
        c_["rank_agree"] = all(a_[k] == b_[k] for k in ("rank_c", "rank_I", "rank_II", "masses", "cp",
                                                        "y126_invertible"))
        c_["viable"] = a_["masses"] and a_["cp"] and a_["y126_invertible"]
    dat = P.data_at_mi()
    pools = os.environ.get("MODULAR_FIT_CACHE", "") and os.environ["MODULAR_FIT_CACHE"] + ".pools"
    if pools and os.path.exists(pools):
        import pickle
        with open(pools, "rb") as fh:
            dat["general"], dat["general_full"] = pickle.load(fh)
    else:
        dat["general"] = P.general_solutions(dat)
        dat["general_full"] = {(k_, o_): P.general_full_solutions(dat, k_, o_) for k_ in ("I", "I+II")
                               for o_ in ("NO", "IO")}
        if pools:
            import pickle
            with open(pools, "wb") as fh:
                pickle.dump((dat["general"], dat["general_full"]), fh)
    print(f"General sum rule (no family symmetry): {len(dat['general'])} exact charged solutions of {P.GEN_STARTS} "
          "starts; with the neutrinos " + ", ".join(f"{o_} type {k_} {len(g_['sols'])} fits (best chi^2 {g_['best']:.3g})"
                                                     for (k_, o_), g_ in dat["general_full"].items()))
    print(f"PS+15's M_I = {dat['M_I']:.3e} GeV (two loops); data there: SM matrix running, each observable at its error")
    print()
    print("M1. THE CLASSES")
    print("-" * 78)
    print("  group (16 ~ 3)        Higgs pairs  weights  classes  viable  r_c<13  r_I<19  r_II<19")
    for g in GROUPS:
        mine = [c_ for c_ in cls_all if c_["group"] == g]
        via = [c_ for c_ in mine if c_["viable"]]
        print(f"  {g:<22}{len(HIGGS[g]):>8}{len(MF.WEIGHTS):>9}{len(mine):>9}{len(via):>8}"
              f"{sum(c_['rank']['rank_c'] < 13 for c_ in via):>8}{sum((c_['rank']['rank_I'] or 19) < 19 for c_ in via):>8}"
              f"{sum((c_['rank']['rank_II'] or 19) < 19 for c_ in via):>9}")
    via = [c_ for c_ in cls_all if c_["viable"]]
    print(f"  all: {len(cls_all)} classes, {len(via)} viable ({sum(c_['rank']['rank_c'] < 13 for c_ in via)} relate the "
          "charged-fermion observables)")
    sys.stdout.flush()
    print()
    print("M2-M3. THE FITS (charged: 13 data at M_I; full: 17 with the neutrinos, NO and IO, type I and I + II)")
    print("-" * 78)
    fits = _fits(via, dat)
    surv_c, surv = [], []
    for c_, f_ in zip(via, fits):
        c_["fit"] = f_
        if f_["verdict_c"]["survives"]:
            surv_c.append(c_)
            if any(v_["verdict"]["survives"] for v_ in f_["full"].values()):
                surv.append(c_)
    pred_c = [c_ for c_ in via if c_["rank"]["rank_c"] < 13]
    print(f"  M2: {len(surv_c)} of {len(via)} viable classes reach the charged-fermion data within 3 sigma; of the "
          f"{len(pred_c)} that relate them, {sum(c_['fit']['verdict_c']['survives'] for c_ in pred_c)} survive")
    for c_ in sorted(pred_c, key=lambda c_: c_["fit"]["verdict_c"]["n_sigma"])[:5]:
        t_ = c_["fit"]["tau_c"]
        print(f"      {c_['fit']['verdict_c']['n_sigma']:6.1f} sigma (r_c {c_['rank']['rank_c']}, tau = {_tau_str(t_)}): "
              f"{describe(c_)}")
    n_pred = [c_ for c_ in surv if any(v_["verdict"]["survives"] and v_["verdict"]["dof"] >= 1
                                       for v_ in c_["fit"]["full"].values())]
    print(f"  M3: {len(surv)} classes survive with the neutrinos; {len(n_pred)} of them with dof >= 1 (a prediction)")
    near = sorted(surv_c, key=lambda c_: min((v_["verdict"]["n_sigma"] for v_ in c_["fit"]["full"].values()),
                                              default=math.inf))[:10]
    if near:
        print("  The closest classes with the neutrinos (best of NO/IO, type I/I+II):")
    for c_ in near:
        k_, v_ = min(c_["fit"]["full"].items(), key=lambda t: t[1]["verdict"]["n_sigma"])
        print(f"    {v_['verdict']['n_sigma']:6.1f} sigma ({k_[1]}, type {k_[0]}, chi^2 {v_['chi2']:.1f}, dof "
              f"{v_['verdict']['dof']}): {describe(c_)}")
    print()
    print("M4-M5. THE ANSWER")
    print("-" * 78)
    if not n_pred:
        print("  No class survives with dof >= 1: no modular A4 or S4 symmetry (triplet 16s, singlet 10 and 126,")
        print("  weights -4 to 10, minimal Kahler, with or without gCP) makes PS+15's flavour sector predictive and")
        print("  consistent with the data. PS+15's flavour sector stays traded.")
    for c_ in surv:
        print(f"  {describe(c_)}; ranks r_c {c_['rank']['rank_c']}, r_I {c_['rank']['rank_I']}, r_II {c_['rank']['rank_II']}")
        for (kind, order), v_ in sorted(c_["fit"]["full"].items()):
            if not v_["verdict"]["survives"]:
                continue
            p_ = v_["preds"]
            t_ = v_["tau"]
            tag = "PREDICTS" if v_["verdict"]["dof"] >= 1 else "consistent, no prediction"
            line = (f"    {order}, type {kind}: chi^2 {v_['chi2']:.2f}, dof {v_['verdict']['dof']}, "
                    f"{v_['verdict']['n_sigma']:.1f} sigma: {tag}; tau = {_tau_str(t_)}")
            if p_:
                line += (f"; {v_['n_hits']} fits: delta {p_['delta'][0]:.0f}-{p_['delta'][1]:.0f} deg (pull "
                         f"{p_['delta_pull'][0]:.1f}-{p_['delta_pull'][1]:.1f}), m_light {p_['m_light'][0]:.1e}-"
                         f"{p_['m_light'][1]:.1e} eV, sum {p_['sum'][0]:.3f}-{p_['sum'][1]:.3f} eV, m_bb "
                         f"{p_['mbb'][0]:.1e}-{p_['mbb'][1]:.1e} eV")
            print(line)
    print()
    print("SELF-CHECKS")
    print("-" * 78)
    checks = self_checks(cls_all, mults, dat)
    rec = recovery_check(via, dat)
    checks.insert(len(checks) - 1, ("(h) the pipeline recovers an exact solution: synthetic data at the best charged point of the three "
                   "predictive classes closest to the data, refitted by the whole step 2: chi^2 < 1",
                   len(rec) == 3 and all(r_[2] < 1 for r_ in rec),
                   "; ".join(f"real-data chi^2 {r_[1]:.3g} -> synthetic refit {r_[2]:.2g} ({r_[3]} general solutions)"
                             for r_ in rec)))
    for name, ok, detail in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name} ({detail})")
    print(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    print(f"Elapsed: {time.perf_counter() - t0:.1f} s")


if __name__ == "__main__":
    main()
