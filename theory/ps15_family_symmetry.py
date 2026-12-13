"""PS+15 with a non-abelian family symmetry: every class, fitted (registered before any fit was run).

QUESTION. Part E of sims/so10_flavour.py showed that no abelian Z_N (N <= 6, with up to one Higgs field more) makes
PS+15's flavour sector predictive and fits the data (closest class 34 sigma at PS+15's M_I). The ROADMAP's next step is
a non-abelian family symmetry G on the three 16s: A4, S4 or Delta(27), the groups the SO(10) x G literature uses.
Does any such G, acting on PS+15's minimal Yukawa content (one complex 10, one 126bar), predict relations among the
masses and mixing, and do the data allow them? Where it does, what does it predict for the leptonic CP phase delta,
the lightest neutrino mass and neutrinoless double beta decay?

THE CLASS, MODEL-INDEPENDENT. Every published SO(10) x G model is supersymmetric and most use other Higgs content than
PS+15 (Dev-Dutta-Mohapatra-Severson 2012: two 10s and a 126; Bjorkeroth-de Anda-King-Perdomo 2017: two 10s, no 126;
Ding-King-Lu 2021, modular A4: 10 + 126bar, but modular forms assume supersymmetry), so none is ported. Instead: the 10
and the 126 are G-singlets and their Yukawa matrices come from flavon insertions (16 16 H phi.../Lambda^n), as in the
modern constructions. If the vevs that enter the 10's couplings leave a subgroup K10 of G unbroken, then to every order
in the flavons rho(k)^T Y10 rho(k) = Y10 for k in K10, and nothing else is implied: Y10 is any symmetric matrix in
Inv(K10). The same for the 126 with K126; and because the 126 is one G-singlet field, the same Y126 sets its doublets'
share of the charged masses, M_R (its (10bar,1,3) vev) and M_L (its (10,3,1) vev). Optionally each coupling also keeps
a residual generalized CP, X^T Y X = conj(Y), with X = rho(h) (canonical CP composed with a group element; consistent
with K: X rho(k)* X^-1 in rho(K), X X* in rho(K)), which makes Y a real combination of fixed matrices: the phases are
then fixed too. A class is (G's family representation; K10 with or without CP; K126 with or without CP), up to a
common family rotation by G, with classes merged when the two spaces coincide. A concrete model with any flavons at
any order lies inside its class, so an excluded class excludes every such model; a surviving class is a necessary
condition for one, not a model.
  Family representations: A4 (3); S4 (3) and (3') (they give the same classes: a check); S4 (2+1) and (2+1') (S4 acts
  through S3 there); Delta(27) (3) and (3bar) (the same classes: a check). A4's 1+1'+1'' acts as Z3, which Part E
  covers. Generators: Altarelli-Feruglio (A4), King-Luhn (S4), Ishimori et al. (Delta(27)); their orders, classes,
  irreducibility and subgroups are computed and checked, not assumed (theory/family_groups.py, exact in Q(omega)).

THE MASS MATRICES (PS+15's sum rule at M_I, Part T15; complex 10, so a, b, c, d are independent):
  M_u = Y10 + Y126, M_d = c Y10 + d Y126, M_e = c Y10 - 3 d Y126, M_D = Y10 - 3 Y126, M_R ~ Y126, M_L ~ Y126
(the vevs a, b absorbed into the Yukawas; on a residual-CP space Y126 carries a phase e^(i phi) that it cannot
absorb). Neutrinos: type I, M_nu ~ K = M_D Y126^-1 M_D^T; types I + II, M_nu ~ cos(theta) K/s(K) + sin(theta) e^(i phi)
Y126/s(Y126) (s: largest singular value; Part Y4's direction parametrization). Mixing matrices from the eigenvectors
of M M^dagger in both sectors, the CKM's convention (Parts E4, Y4), so delta is compared in the same convention as
the fitted quark J (self-check (g): the data's J at M_I is positive).

METHOD.
  1. Enumerate the classes (exact). For each: the ranks (exact, modulo a prime p = 11 mod 12, theory/family_rank.py)
     of the 13 charged-fermion invariants of Part E3 (r_c), and of those plus six scale-free lepton invariants (r_I
     for type I, r_II for types I + II). Viable: M_u, M_d, M_e and Y126 nonsingular and quark CP violation possible
     (Im det[H_u, H_d] != 0), at a random point.
  2. Charged fit: every viable class, against the 13 data at PS+15's M_I = 5.66e10 GeV (two loops, the final sim's
     chain): the nine masses and |V_us|, |V_cb|, |V_ub|, J from the SM matrix running (yukawas_at_scale, as Part E5),
     every observable at Part Y's relative tolerance (yukawa_fit_mass_rel); Levenberg-Marquardt (the sim's) with
     Part E4's own search (64 seeded starts, 400 iterations, the best 8 refined by 20 random kicks each).
  3. Full fit: every class that survives step 2, with neutrinos added: sin^2 theta_12, theta_13, theta_23 and the
     ratio of the mass splittings (NuFIT 6.0, the sim's INPUTS), for normal and inverted ordering, type I and types
     I + II; starts from the class's 4 best charged points plus 16 fresh ones, the best 4 refined by 8 kicks
     (a lighter search than step 2: four fits per class). 17 data. delta, the lightest mass and the
     Majorana phases are not fitted: they are the predictions.
  CHANGED AFTER THE REGISTERED RUN (commits 8d5d1ad, fc662f0, 07cd2f5; the registered run's output is not recorded):
  that run excluded every class, the unconstrained one included (charged chi^2 5308), which the general sum rule
  provably reaches (a point built from an exact solution: 4.7): a search failure, which self-check (h) now catches.
  (i) Errors: the quark masses at their input errors with Part Y's 2 % running floor (as Part Y4 floats them), the
  CKM entries at errors propagated from the Wolfenstein inputs, each at least yukawa_fit_mass_rel (1 %); the lepton
  masses at 1 %. The registration held all 13 at 1 %, tighter than m_u, m_d, m_s are known.
  (ii) Starts built from the data, added to the ones above: exact solutions of the general sum rule (Part Y2's
  structured starts for the charged data; Part Y4's own search for all 17), each placed in the family basis W that
  brings it closest to the class's space and projected onto it: 32 per class (charged), 8 per class and fit.

HYPOTHESES AND VERDICT RULES (fixed now)
  N1  (counts, informational) Per representation: classes, viable classes, and how many relate the charged-fermion
      observables (r_c < 13) or the lepton ones (r_I < 19, r_II < 19).
  N2  (charged verdict) A class survives step 2 iff its best chi^2 gives n_sigma <= 3 by the sim's _joint_verdict with
      13 data and r_c effective parameters (Part E4's rule; r_c = 13 means no prediction, judged by whether the fit
      reaches the data, sqrt(chi^2) <= 3).
  N3  (full verdict) A class survives iff for some (ordering, type I or I + II) its best chi^2 gives n_sigma <= 3 by
      _joint_verdict with 17 data and min(r, 17) effective parameters, r = r_I or r_II. min(r, 17) bounds from above
      the rank of the fitted observables (delta and a mass ratio are not fitted), so the dof are a lower bound and an
      exclusion is never overstated.
  N4  (the answer) If no class survives N3: a non-abelian family symmetry of this kind cannot make PS+15's flavour
      sector consistent with the data while constraining it; PS+15's flavour sector stays traded. If classes survive:
      each with dof >= 1 is a prediction, listed with its group, residual symmetries and basis matrices.
  N5  (predictions, informational) For each surviving class with dof >= 1: over its fit points with chi^2 < 9 (the
      sim's cut for "fits within 3 sigma"), the ranges of delta, the lightest mass, sum m_nu and m_bb, and delta's
      pull against NuFIT (indicative: its distribution is far from Gaussian). Surviving classes with dof = 0 are
      listed as consistent but not predictive.
SELF-CHECKS: (a) group orders 12, 24, 24, 27 (S4's 2+1 companion 24, image S3 of order 6), conjugacy classes 4, 5, 3,
11, sum |chi|^2 = |G| for the triplets (irreducible) and 2|G| for 2+1, Delta(27)'s exponent 3; (b) subgroup counts 10,
30, 6, 19, and closures of triples add none; (c) Inv(G) = span(1) for A4 and S4's triplet, Inv(Delta(27)) = 0,
Inv(1) = all six; (d) every class from S4 (3) also comes from S4 (3') and every class from Delta(27) (3) from (3bar);
(e) the exact rank: Part E3's routine on the diagonal supports gives the same r_c as the class of diagonal spaces,
the unconstrained class gives (13, 18, 19), and two random points agree for every class; p is prime and = 11 mod 12;
(f) the PMNS extraction recovers NuFIT's angles and delta from M_nu = U diag(m) U^T (the fits' convention); (g) J of the data's CKM at
M_I is positive (the convention delta is read in); (h) (added) the unconstrained class reaches the charged data, and the
full data wherever the general search finds fits.
    python3 theory/ps15_family_symmetry.py > results/theory/ps15_family_symmetry.txt
"""
import cmath
import math
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "sims"))
import so10_flavour as S  # noqa: E402
import family_groups as F  # noqa: E402
import family_rank as R  # noqa: E402

STARTS_N, SEEDS_N, POLISH_N, KICKS_N = 16, 4, 4, 8      # full fit: fresh starts, charged seeds, refined, kicks each
# the charged fit uses Part E4's own search (NUMERICS so10_texture_fit_starts, _iters, _polish, _kicks: 64, 400, 8, 20)
SEED = 20261213
# added after the registered run (see the Result commit): starts built from the data. GEN_STARTS structured starts
# (Part Y2's) for exact solutions of the general sum rule; DATA_SEEDS starts per class, each one of those solutions
# in the family basis W that brings it closest to the class (W_ITERS LM iterations), projected onto it
GEN_STARTS, DATA_SEEDS, W_ITERS = 512, 32, 60
# and for the neutrino fits: general solutions found by Part Y4's own search (NUMERICS yukawa_nu_starts, _polish,
# _kicks, _kick), DATA_SEEDS_N of them per class and fit, placed as above
DATA_SEEDS_N = 8


# ---------------------------------------------------------------------------------------------------------------------
# the class's matrices, as floats

def float_basis(f):
    return [F.sym_from_vec([e.cx() for e in b]) for b in f["basis"]]


def layout(cls):
    """(ln|coef|, angle) pairs: the 10's coefficients, the 126's, c, d; then single angles (the 126's phase on a CP
    space) and the type I + II direction. Even slots hold logs (the sim's LM guards |u[0]|, |u[2]|)."""
    n10, n126 = cls["f10"]["dim"], cls["f126"]["dim"]
    return {"n10": n10, "n126": n126, "pairs": n10 + n126 + 2, "phi126": cls["f126"]["kind"] == "R"}


def _coef(l_, a_, kind):
    return math.exp(l_) * (cmath.exp(1j * a_) if kind == "C" else math.cos(a_))


def matrices(u, cls, fb):
    lay = cls["layout"]
    k = 0
    y10 = [[0j] * 3 for _ in range(3)]
    for n in range(lay["n10"]):
        z = _coef(u[2 * k], u[2 * k + 1], cls["f10"]["kind"])
        k += 1
        y10 = [[y10[i][j] + z * fb[0][n][i][j] for j in range(3)] for i in range(3)]
    y126 = [[0j] * 3 for _ in range(3)]
    for n in range(lay["n126"]):
        z = _coef(u[2 * k], u[2 * k + 1], cls["f126"]["kind"])
        k += 1
        y126 = [[y126[i][j] + z * fb[1][n][i][j] for j in range(3)] for i in range(3)]
    c = cmath.rect(math.exp(u[2 * k]), u[2 * k + 1])
    d = cmath.rect(math.exp(u[2 * k + 2]), u[2 * k + 3])
    rest = 2 * lay["pairs"]
    if lay["phi126"]:
        ph = cmath.exp(1j * u[rest])
        y126 = [[ph * x for x in r] for r in y126]
    mu = [[y10[i][j] + y126[i][j] for j in range(3)] for i in range(3)]
    md = [[c * y10[i][j] + d * y126[i][j] for j in range(3)] for i in range(3)]
    me = [[c * y10[i][j] - 3 * d * y126[i][j] for j in range(3)] for i in range(3)]
    mdir = [[y10[i][j] - 3 * y126[i][j] for j in range(3)] for i in range(3)]
    return {"u": mu, "d": md, "e": me, "D": mdir, "126": y126}


def _inv3(a):
    det = (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
           + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))
    if det == 0:
        raise ZeroDivisionError
    cof = [[(a[(i + 1) % 3][(j + 1) % 3] * a[(i + 2) % 3][(j + 2) % 3]
             - a[(i + 1) % 3][(j + 2) % 3] * a[(i + 2) % 3][(j + 1) % 3]) for j in range(3)] for i in range(3)]
    return [[cof[j][i] / det for j in range(3)] for i in range(3)]


def _mm(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def _smax(m):
    return math.sqrt(max(S._herm3_eigvals(S._mm_dag(m))))


def charged_obs(mats):
    out, vecs = {}, {}
    for s_ in "ude":
        h = S._mm_dag(mats[s_])
        ev = S._herm3_eigvals(h)
        out[s_] = [math.sqrt(max(e_, 0)) for e_ in ev]
        if s_ != "e":
            vecs[s_] = [S._herm3_eigvec(h, e_) for e_ in ev]
    v = [[sum(vecs["u"][i][k].conjugate() * vecs["d"][j][k] for k in range(3)) for j in range(3)] for i in range(3)]
    out.update({"V_us": abs(v[0][1]), "V_cb": abs(v[1][2]), "V_ub": abs(v[0][2]),
                "J": (v[0][1] * v[1][2] * v[0][2].conjugate() * v[1][1].conjugate()).imag})
    return out


def nu_matrix(u, mats, cls, kind):
    k_ = _mm(_mm(mats["D"], _inv3(mats["126"])), [[mats["D"][j][i] for j in range(3)] for i in range(3)])
    if kind == "I":
        return k_
    th, ph = u[-2], u[-1]
    sk, sy = _smax(k_), _smax(mats["126"])
    return [[math.cos(th) * k_[i][j] / sk + math.sin(th) * cmath.exp(1j * ph) * mats["126"][i][j] / sy
             for j in range(3)] for i in range(3)]


def lepton_obs(mn, me, order):
    he, hn = S._mm_dag(me), S._mm_dag(mn)
    ee, en = S._herm3_eigvals(he), S._herm3_eigvals(hn)
    ue = [S._herm3_eigvec(he, e_) for e_ in ee]
    un = [S._herm3_eigvec(hn, e_) for e_ in en]
    cols = (0, 1, 2) if order == "NO" else (1, 2, 0)
    pm = [[sum(ue[i][k].conjugate() * un[cols[j]][k] for k in range(3)) for j in range(3)] for i in range(3)]
    ang = S.pmns_angles(pm)
    m2 = [en[c_] for c_ in cols]                                # m1^2, m2^2, m3^2 (relative)
    if order == "NO":
        ratio = (m2[1] - m2[0]) / (m2[2] - m2[0])
    else:
        ratio = (m2[1] - m2[0]) / (m2[1] - m2[2])
    # m_bb: |(U_e^T M_nu U_e)_11| in the charged-lepton mass basis (U_e = conj of ue's columns), relative to the largest
    e1 = [x.conjugate() for x in ue[0]]
    mee = abs(sum(e1[i] * mn[i][j] * e1[j] for i in range(3) for j in range(3)))
    return {"angles": ang, "ratio": ratio, "m2_rel": m2, "mee_rel": mee / math.sqrt(max(en))}


# ---------------------------------------------------------------------------------------------------------------------
# data at M_I

def data_at_mi():
    steps = int(S.NUMERICS["rg_steps_per_efold"])
    grid = int(S.NUMERICS["phase_grid"])
    S._derived_vub_over_vcb()
    runner = S.FlavourRunner(S._float_inputs(), steps)
    flav = S.run_flavour([runner.mt_msbar], steps, grid)
    flav["evaluation_scales"] = [runner.mt_msbar]
    x = S._float_inputs()
    sol = S.solve_chain(S.so10_chains()["PS+15"], x, 2)
    y = S.yukawas_at_scale(flav, sol["M_I"])
    v_t = y["V"]
    nu = {}
    for o in ("NO", "IO"):
        p_ = S.nu_params(x, o)
        s3 = S.sig("nu_dm3l_" + o)
        r_ = p_["dm21"] / abs(p_["dm3l"])
        nu[o] = {"s12sq": (p_["s12sq"], S.sig("nu_s12sq")), "s13sq": (p_["s13sq"], S.sig("nu_s13sq_" + o)),
                 "s23sq": (p_["s23sq"], S.sig("nu_s23sq_" + o)),
                 "ratio": (r_, r_ * math.hypot(S.sig("nu_dm21") / p_["dm21"], s3 / abs(p_["dm3l"]))),
                 "dm3l": abs(p_["dm3l"]), "dm21": p_["dm21"], "delta": (S.inp("nu_delta_" + o), S.sig("nu_delta_" + o))}
    # each observable's error (added after the registered run, which held all 13 to tol = 1 %): the quark masses'
    # input errors with Part Y's running floor, as Part Y4 floats them; the CKM entries' from the Wolfenstein inputs
    # (leading order); every error at least tol (the lepton masses are held at tol, as in Part Y)
    tol, floor = S.num("yukawa_fit_mass_rel"), S.num("yukawa_ratio_theory_rel")
    q_ = lambda n_: max(tol, math.hypot(S.sig(n_) / S.inp(n_), floor))
    lam, a_, rho, eta = (S.inp(n_) for n_ in ("CKM_lambda", "CKM_A", "CKM_rhobar", "CKM_etabar"))
    e_lam, e_a, e_eta = (S.sig(n_) / S.inp(n_) for n_ in ("CKM_lambda", "CKM_A", "CKM_etabar"))
    r_ = math.hypot(rho, eta)
    e_r = math.hypot(rho * S.sig("CKM_rhobar"), eta * S.sig("CKM_etabar")) / r_ ** 2
    rel = {"u": [q_(n_) for n_ in ("m_u", "m_c", "M_t")], "d": [q_(n_) for n_ in ("m_d", "m_s", "m_b")],
           "e": [tol] * 3, "V_us": max(tol, e_lam), "V_cb": max(tol, math.hypot(e_a, 2 * e_lam)),
           "V_ub": max(tol, math.hypot(e_a, 3 * e_lam, e_r)), "J": max(tol, math.hypot(2 * e_a, 6 * e_lam, e_eta))}
    return {"M_I": sol["M_I"], "ms": y["masses"], "V": v_t, "rel": rel,
            "targets": {"V_us": abs(v_t[0][1]), "V_cb": abs(v_t[1][2]), "V_ub": abs(v_t[0][2]),
                        "J": (v_t[0][1] * v_t[1][2] * v_t[0][2].conjugate() * v_t[1][1].conjugate()).imag},
            "nu": nu, "tol": S.num("yukawa_fit_mass_rel")}


# ---------------------------------------------------------------------------------------------------------------------
# fits

def resid_charged(u, cls, fb, dat):
    o = charged_obs(matrices(u, cls, fb))
    ms, rel, t = dat["ms"], dat["rel"], dat["targets"]
    r = [math.log(o[s_][i] / ms[s_][i]) / rel[s_][i] for s_ in "ude" for i in range(3)]
    r += [math.log(o[k_] / t[k_]) / rel[k_] for k_ in ("V_us", "V_cb", "V_ub")]
    r.append((o["J"] - t["J"]) / (rel["J"] * abs(t["J"])))
    return r


def resid_full(u, cls, fb, dat, kind, order):
    mats = matrices(u, cls, fb)
    r = resid_charged(u, cls, fb, dat)
    lo = lepton_obs(nu_matrix(u, mats, cls, kind), mats["e"], order)
    nd = dat["nu"][order]
    r += [(lo["angles"][k_] - nd[k_][0]) / nd[k_][1] for k_ in ("s12sq", "s13sq", "s23sq")]
    r.append((lo["ratio"] - nd["ratio"][0]) / nd["ratio"][1])
    return r


def _search(resid, starts, rng, polish, kicks):
    lm = lambda u0: S._levenberg_marquardt(resid, u0, int(S.num("so10_texture_fit_iters")))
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
# starts built from the data (added after the registered run: its random starts miss even the unconstrained class)

def quark_mats(dat, w):
    """M_u real diagonal; M_d = Psi V diag(m_d e^{2ia}, m_s e^{2ib}, m_b) V^T Psi (Part Y2); w = (a, b, psi1, psi2[,
    psi3]) (Part Y3 adds the third up-quark phase)."""
    ms, V = dat["ms"], dat["V"]
    a, b, p1, p2 = w[:4]
    D = [ms["d"][0] * cmath.exp(2j * a), ms["d"][1] * cmath.exp(2j * b), ms["d"][2]]
    ps = [cmath.exp(1j * p1), cmath.exp(1j * p2), cmath.exp(1j * w[4]) if len(w) > 4 else 1]
    mu = [[(ms["u"][i] if i == j else 0) for j in range(3)] for i in range(3)]
    md = [[ps[i] * sum(V[i][k] * D[k] * V[j][k] for k in range(3)) * ps[j] for j in range(3)] for i in range(3)]
    return mu, md


def _lepton_resid(u, dat):
    c1, c2 = cmath.rect(math.exp(u[0]), u[1]), cmath.rect(math.exp(u[2]), u[3])
    mu, md = quark_mats(dat, u[4:8])
    me = [[c1 * md[i][j] + c2 * mu[i][j] for j in range(3)] for i in range(3)]
    m = [math.sqrt(max(e_, 0)) for e_ in S._herm3_eigvals(S._mm_dag(me))]
    return [math.log(m[i] / dat["ms"]["e"][i]) / dat["tol"] for i in range(3)]


def general_solutions(dat):
    """Exact solutions of the general sum rule (quarks exact, M_e = c1 M_d + c2 M_u within tolerance) from Part Y2's
    structured starts, as (Y10, Y126, c, d): c = c2/(1 - c1), d = -c2/(3 + c1)."""
    rng = S._UniformStream(SEED + 1)
    ms = dat["ms"]
    starts = []
    for _ in range(GEN_STARTS):
        c1m = rng.uniform(1, 8) * ms["e"][1] / ms["d"][1] / 3
        a1 = rng.uniform(0, 2 * math.pi)
        c2m = abs(c1m * ms["d"][2] - ms["e"][2]) / ms["u"][2] * rng.uniform(1 / 2, 2)
        starts.append([math.log(c1m), a1, math.log(c2m), a1 + math.pi + rng.uniform(-1 / 2, 1 / 2),
                       rng.uniform(0, math.pi), rng.uniform(0, math.pi), rng.uniform(0, 2 * math.pi),
                       rng.uniform(0, 2 * math.pi)])
    res = S._parallel_map(lambda k_: S._levenberg_marquardt(lambda x: _lepton_resid(x, dat), starts[k_],
                                                            int(S.num("so10_texture_fit_iters"))), len(starts))
    sols = []
    for u, c in res:
        if not c < 1:
            continue
        c1, c2 = cmath.rect(math.exp(u[0]), u[1]), cmath.rect(math.exp(u[2]), u[3])
        mu, md = quark_mats(dat, u[4:8])
        c_, d_ = c2 / (1 - c1), -c2 / (3 + c1)
        y126 = [[(md[i][j] - c_ * mu[i][j]) / (d_ - c_) for j in range(3)] for i in range(3)]
        y10 = [[mu[i][j] - y126[i][j] for j in range(3)] for i in range(3)]
        sols.append((y10, y126, c_, d_))
    return sols


def _reduced(u, dat, kind):
    """Part Y4's reduced point: c1, c2 (log, arg), a, b, psi1, psi2, psi3, [theta, phi], six quark-mass pulls (each in
    units of its error). Returns the matrices, (Y10, Y126, c, d), the pulls."""
    n_ = 11 if kind == "I+II" else 9
    pull = u[n_:n_ + 6]
    d2 = dict(dat)
    d2["ms"] = {"u": [dat["ms"]["u"][i] * math.exp(dat["rel"]["u"][i] * pull[i]) for i in range(3)],
                "d": [dat["ms"]["d"][i] * math.exp(dat["rel"]["d"][i] * pull[3 + i]) for i in range(3)]}
    c1, c2 = cmath.rect(math.exp(u[0]), u[1]), cmath.rect(math.exp(u[2]), u[3])
    mu, md = quark_mats(d2, u[4:9])
    c, d = c2 / (1 - c1), -c2 / (3 + c1)
    y126 = [[(md[i][j] - c * mu[i][j]) / (d - c) for j in range(3)] for i in range(3)]
    y10 = [[mu[i][j] - y126[i][j] for j in range(3)] for i in range(3)]
    mats = {"u": mu, "d": md, "e": [[c * y10[i][j] - 3 * d * y126[i][j] for j in range(3)] for i in range(3)],
            "D": [[y10[i][j] - 3 * y126[i][j] for j in range(3)] for i in range(3)], "126": y126}
    return mats, (y10, y126, c, d), pull


def _reduced_resid(u, dat, kind, order):
    mats, _, pull = _reduced(u, dat, kind)
    m = [math.sqrt(max(e_, 0)) for e_ in S._herm3_eigvals(S._mm_dag(mats["e"]))]
    r = [math.log(m[i] / dat["ms"]["e"][i]) / dat["rel"]["e"][i] for i in range(3)]
    lo = lepton_obs(nu_matrix(u[9:11], mats, None, kind), mats["e"], order)
    nd = dat["nu"][order]
    r += [(lo["angles"][k_] - nd[k_][0]) / nd[k_][1] for k_ in ("s12sq", "s13sq", "s23sq")]
    r.append((lo["ratio"] - nd["ratio"][0]) / nd["ratio"][1])
    return r + list(pull)


def general_full_solutions(dat, kind, order):
    """Fits of the general sum rule to all 17 data (CKM exact, quark masses floated within errors), by Part Y4's
    search: yukawa_nu_starts starts (structured as Y2's, every yukawa_nu_generic_every-th generic), the best
    yukawa_nu_polish refined by yukawa_nu_kicks kicks of up to yukawa_nu_kick. Returns (Y10, Y126, c, d, w) with w
    the type I + II direction."""
    rng = S._UniformStream(SEED + 2 + 4 * ("I", "I+II").index(kind) + ("NO", "IO").index(order))
    ms = dat["ms"]

    def start(k_):
        if k_ % int(S.num("yukawa_nu_generic_every")) == 0:
            u0 = [math.log(10) * rng.uniform(-1, 3 / 2), rng.uniform(0, 2 * math.pi), math.log(10) * rng.uniform(-6, 0),
                  rng.uniform(0, 2 * math.pi)]
        else:
            c1m = rng.uniform(1, 8) * ms["e"][1] / ms["d"][1] / 3
            a1 = rng.uniform(0, 2 * math.pi)
            c2m = abs(c1m * ms["d"][2] - ms["e"][2]) / ms["u"][2] * rng.uniform(1 / 2, 2)
            u0 = [math.log(c1m), a1, math.log(c2m), a1 + math.pi + rng.uniform(-1 / 2, 1 / 2)]
        u0 += [rng.uniform(0, math.pi), rng.uniform(0, math.pi)] + [rng.uniform(0, 2 * math.pi) for _ in range(3)]
        if kind == "I+II":
            u0 += [rng.uniform(0, math.pi), rng.uniform(0, 2 * math.pi)]
        return u0 + [0.0] * 6
    starts = [start(k_) for k_ in range(int(S.num("yukawa_nu_starts")))]
    rf = lambda x: _reduced_resid(x, dat, kind, order)
    iters, cut = int(S.num("yukawa_lm_iters")), S.num("survival_sigma") ** 2
    ranked = sorted(((c, u) for u, c in S._parallel_map(lambda k_: S._levenberg_marquardt(rf, starts[k_], iters),
                                                        len(starts))), key=lambda t: t[0])
    hits = [u for c, u in ranked if c < cut]
    base = rng.s

    def polish(j_):
        r_ = S._UniformStream(base + j_ + 1)
        cur, hs = ranked[j_], []
        kick = S.num("yukawa_nu_kick")
        for _ in range(int(S.num("yukawa_nu_kicks"))):
            u, c = S._levenberg_marquardt(rf, [v_ + r_.uniform(-kick, kick) for v_ in cur[1]], iters)
            if c < cut:
                hs.append(u)
            if c < cur[0]:
                cur = (c, u)
        return cur[0], hs
    best = ranked[0][0] if ranked else math.inf
    for c_, hs in S._parallel_map(polish, min(int(S.num("yukawa_nu_polish")), len(ranked))):
        hits += hs
        best = min(best, c_)
    out = []
    for u in hits:
        _, (y10, y126, c, d), _ = _reduced(u, dat, kind)
        out.append((y10, y126, c, d, list(u[9:11])))
    return {"sols": out, "best": best}


def _unitary(w):
    """Gram-Schmidt of the complex matrix with entries w[2k] + i w[2k+1] (columns)."""
    cols = []
    for j in range(3):
        v = [complex(w[6 * j + 2 * i], w[6 * j + 2 * i + 1]) for i in range(3)]
        for q in cols:
            p_ = sum(x.conjugate() * y for x, y in zip(q, v))
            v = [y - p_ * x for x, y in zip(q, v)]
        nv = math.sqrt(sum(abs(x) ** 2 for x in v))
        cols.append([x / nv for x in v])
    return [[cols[j][i] for j in range(3)] for i in range(3)]


def _project(basis, y, kind, phase):
    """Least-squares coefficients of y on the basis: complex (kind C) or real (kind R; with phase, real ones times
    one common phase). Returns (coefficients, phase, residual matrix)."""
    n = len(basis)
    if n == 0:
        return [], 0.0, y
    ip = lambda a, b: sum(a[i][j].conjugate() * b[i][j] for i in range(3) for j in range(3))
    g = [[ip(basis[a], basis[b]) for b in range(n)] for a in range(n)]
    h = [ip(basis[a], y) for a in range(n)]
    z = S._solve_linear(g, h) if kind == "C" else None
    ph = 0.0
    if kind == "R":
        if phase:
            zc = S._solve_linear(g, h)
            ph = cmath.phase(sum(x * x for x in zc)) / 2
        hr = [(x * cmath.exp(-1j * ph)).real for x in h]
        z = S._solve_linear([[x.real for x in r] for r in g], hr)
    fit = [[sum(z[k] * basis[k][i][j] for k in range(n)) * cmath.exp(1j * ph) for j in range(3)] for i in range(3)]
    return z, ph, [[y[i][j] - fit[i][j] for j in range(3)] for i in range(3)]


def data_seed(sol, cls, fb, rng, extra):
    """One general solution, in the family basis that brings it closest to the class, projected onto the class."""
    y10, y126, c_, d_ = sol[:4]
    k10, k126, ph = cls["f10"]["kind"], cls["f126"]["kind"], cls["layout"]["phi126"]
    n10 = math.sqrt(sum(abs(x) ** 2 for r in y10 for x in r))
    n126 = math.sqrt(sum(abs(x) ** 2 for r in y126 for x in r))
    rot = lambda w, y: (lambda W: [[sum(W[k][i] * y[k][l] * W[l][j] for k in range(3) for l in range(3))
                                    for j in range(3)] for i in range(3)])(_unitary(w))

    def resid(w):
        r = []
        for y, b, kd, p_, nn in ((y10, fb[0], k10, False, n10), (y126, fb[1], k126, ph, n126)):
            res = _project(b, rot(w, y), kd, p_)[2]
            r += [x.real / nn for i in range(3) for x in res[i][i:]] + [x.imag / nn for i in range(3) for x in res[i][i:]]
        return r
    w0 = [rng.uniform(-1, 1) for _ in range(18)]
    w, _ = S._levenberg_marquardt(resid, w0, W_ITERS)
    lmax = S.num("yukawa_lm_log_max") - 1
    u = []
    for y, b, kd, p_ in ((y10, fb[0], k10, False), (y126, fb[1], k126, ph)):
        z, phi, _ = _project(b, rot(w, y), kd, p_)
        for x in z:
            u += [max(math.log(abs(x)) if x != 0 else -lmax, -lmax), cmath.phase(x) if kd == "C" else (0.0 if x >= 0 else math.pi)]
        if p_:
            phi126 = phi
    u += [math.log(abs(c_)), cmath.phase(c_), math.log(abs(d_)), cmath.phase(d_)]
    if ph:
        u.append(phi126)
    if extra and len(sol) > 4:
        return u + list(sol[4])[:extra]
    return u + [rng.uniform(0, math.pi), rng.uniform(0, 2 * math.pi)][:extra]


def fit_class(n, cls, dat):
    rng = S._UniformStream(SEED + 7919 * n)
    fb = (float_basis(cls["f10"]), float_basis(cls["f126"]))
    lay = cls["layout"]
    ms = dat["ms"]
    lo, hi = math.log(ms["u"][0]), math.log(ms["u"][2])
    lc_lo, lc_hi = math.log(ms["d"][0] / ms["u"][2]), math.log(ms["d"][2] / ms["u"][0])

    def start(extra):
        u0 = []
        for _ in range(lay["n10"] + lay["n126"]):
            u0 += [rng.uniform(lo, hi), rng.uniform(0, 2 * math.pi)]
        for _ in range(2):
            u0 += [rng.uniform(lc_lo, lc_hi), rng.uniform(0, 2 * math.pi)]
        if lay["phi126"]:
            u0.append(rng.uniform(0, 2 * math.pi))
        return u0 + [rng.uniform(0, math.pi), rng.uniform(0, 2 * math.pi)][:extra]
    rc = lambda u: resid_charged(u, cls, fb, dat)
    sols = dat["general"]
    seeded = [data_seed(sols[(n + j_) % len(sols)], cls, fb, rng, 0) for j_ in range(DATA_SEEDS)] if sols else []
    (c_best, u_best), found, _ = _search(rc, [start(0) for _ in range(int(S.num("so10_texture_fit_starts")))] + seeded, rng,
                                         int(S.num("so10_texture_fit_polish")), int(S.num("so10_texture_fit_kicks")))
    v_c = S._joint_verdict(c_best, 13, cls["rank"]["rank_c"])
    out = {"chi2_c": c_best, "verdict_c": v_c, "full": {}}
    if not v_c["survives"]:
        return out
    seeds = [u for c, u in found[:SEEDS_N] if u is not None and math.isfinite(c)]
    for kind in ("I", "I+II"):
        r_ = cls["rank"]["rank_I" if kind == "I" else "rank_II"]
        for order in ("NO", "IO"):
            extra = 2 if kind == "I+II" else 0
            st = [list(s_) + start(extra)[len(s_):] for s_ in seeds] + [start(extra) for _ in range(STARTS_N)]
            pool = dat["general_full"][(kind, order)]["sols"]
            st += [data_seed(pool[(n + j_) % len(pool)], cls, fb, rng, extra) for j_ in range(DATA_SEEDS_N)] if pool else []
            rf = lambda u, kind=kind, order=order: resid_full(u, cls, fb, dat, kind, order)
            (c_, u_), _, hits = _search(rf, st, rng, POLISH_N, KICKS_N)
            v_ = S._joint_verdict(c_, 17, min(r_, 17))
            preds = []
            for h_ in hits:
                try:
                    mats = matrices(h_, cls, fb)
                    lo_ = lepton_obs(nu_matrix(h_, mats, cls, kind), mats["e"], order)
                except (ZeroDivisionError, ValueError):
                    continue
                preds.append(_physical(lo_, dat["nu"][order], order))
            out["full"][(kind, order)] = {"chi2": c_, "verdict": v_, "rank": r_, "n_hits": len(preds),
                                          "preds": _ranges(preds, dat["nu"][order])}
    return out


def _physical(lo, nd, order):
    """Absolute masses from the relative ones and the measured largest splitting."""
    m2 = lo["m2_rel"]
    if order == "NO":
        scale = nd["dm3l"] / (m2[2] - m2[0])
        light = math.sqrt(max(m2[0], 0) * scale)
    else:
        scale = nd["dm3l"] / (m2[1] - m2[2])
        light = math.sqrt(max(m2[2], 0) * scale)
    ms_ = [math.sqrt(max(x, 0) * scale) for x in m2]
    return {"delta": math.degrees(lo["angles"]["delta"]) % 360, "m_light": light, "sum": sum(ms_),
            "mbb": lo["mee_rel"] * math.sqrt(max(m2) * scale)}


def _ranges(preds, nd):
    if not preds:
        return None
    rng_ = lambda k: (min(p[k] for p in preds), max(p[k] for p in preds))
    d0, ds = nd["delta"]
    pulls = [abs((p["delta"] - d0 + 180) % 360 - 180) / ds for p in preds]
    return {"delta": rng_("delta"), "m_light": rng_("m_light"), "sum": rng_("sum"), "mbb": rng_("mbb"),
            "delta_pull": (min(pulls), max(pulls))}


# ---------------------------------------------------------------------------------------------------------------------
# self-checks

def _miller_rabin(n):
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def self_checks(reps, cls_all, dat):
    checks = []
    add = lambda name, ok, detail: checks.append((name, bool(ok), detail))
    facts = {lab: F.group_facts(r["els"]) for lab, r in reps.items()}
    want = {"A4 (3)": (12, 4, 12), "S4 (3)": (24, 5, 24), "S4 (3')": (24, 5, 24), "S4 (2+1)": (6, 3, 12),
            "S4 (2+1')": (6, 3, 12), "Delta(27) (3)": (27, 11, 27), "Delta(27) (3bar)": (27, 11, 27)}
    got = {lab: (f_["order"], f_["classes"], int(f_["sum_chi2"])) for lab, f_ in facts.items()}
    comp = all(reps[l_].get("companion_order") == 24 for l_ in ("S4 (2+1)", "S4 (2+1')"))
    add("(a) groups: order, classes, sum |chi|^2 (irreducible triplets), S4's 2+1 companion order 24, Delta(27) "
        "exponent 3", got == want and comp and facts["Delta(27) (3)"]["exponent"] == 3,
        "; ".join(f"{l_} {v_}" for l_, v_ in got.items()))
    n_sub = {lab: len(r["subgroups"]) for lab, r in reps.items()}
    extra = 0
    for lab in ("A4 (3)", "S4 (3)", "S4 (2+1)", "Delta(27) (3)"):
        els = reps[lab]["els"]
        table = F.mult_table(els)
        e = [n for n, g in enumerate(els) if F.mkey(g) == F.mkey(F.identity(3))][0]
        have = set(reps[lab]["subgroups"])
        for trip in _triples(len(els)):
            if F._closure(table, trip, e) not in have:
                extra += 1
    add("(b) subgroups: 10 (A4), 30 (S4), 6 (S3), 19 (Delta(27)); closures of triples add none",
        [n_sub[l_] for l_ in ("A4 (3)", "S4 (3)", "S4 (2+1)", "Delta(27) (3)")] == [10, 30, 6, 19] and extra == 0,
        f"{n_sub}; new from triples {extra}")
    dims = {}
    for lab in ("A4 (3)", "S4 (3)", "Delta(27) (3)"):
        els = reps[lab]["els"]
        full = frozenset(range(len(els)))
        triv = frozenset(n for n, g in enumerate(els) if F.mkey(g) == F.mkey(F.identity(3)))
        dims[lab] = (len(F.invariant_space(full, els)), len(F.invariant_space(triv, els)))
    ident = F.invariant_space(frozenset(range(12)), reps["A4 (3)"]["els"])
    is_one = len(ident) == 1 and F.mkey(F.sym_from_vec(ident[0])) == F.mkey(F.identity(3))
    add("(c) Inv(G) = span(1) for A4 and S4, 0 for Delta(27); Inv(1) = all six",
        dims == {"A4 (3)": (1, 6), "S4 (3)": (1, 6), "Delta(27) (3)": (0, 6)} and is_one, f"{dims}")
    pair_ok = all(("S4 (3')" in c_["reps"]) == ("S4 (3)" in c_["reps"])
                  and ("Delta(27) (3bar)" in c_["reps"]) == ("Delta(27) (3)" in c_["reps"]) for c_ in cls_all)
    add("(d) S4 (3) and (3') give the same classes; Delta(27) (3) and (3bar) the same", pair_ok, f"{len(cls_all)} classes")
    # (e) the exact rank against Part E3 on diagonal supports, the general class, the prime
    rng = random.Random(SEED)
    draw = lambda: rng.randrange(R.P)
    diag = [o for o in reps["A4 (3)"]["options"] if o["kind"] == "C" and o["K"] == "Z2xZ2"][0]
    gen = [o for o in reps["A4 (3)"]["options"] if o["kind"] == "C" and o["dim"] == 6][0]
    mine = R.class_rank(diag, diag, draw)["rank_c"]
    sup = {(0, 0), (1, 1), (2, 2)}
    parte = S.so10_flavour_rank([(sup, 1), (sup, -3)], S._IntStream(SEED))["rank"]
    g_ = R.class_rank(gen, gen, draw)
    add("(e) exact rank: Part E3 on diagonal supports = the diagonal class; the unconstrained class (13, 18, 19); p "
        "prime, 11 mod 12, sqrt(3) exists; two random points agree (every class)",
        mine == parte and (g_["rank_c"], g_["rank_I"], g_["rank_II"]) == (13, 18, 19) and _miller_rabin(R.P)
        and R.P % 12 == 11 and (2 * R.SQRT3_HALF) ** 2 % R.P == 3 and all(c_["rank_agree"] for c_ in cls_all),
        f"diagonal {mine} against {parte}; general {(g_['rank_c'], g_['rank_I'], g_['rank_II'])}")
    # (f) PMNS round trip
    x = S._float_inputs()
    worst = 0.0
    for o in ("NO", "IO"):
        p_ = S.nu_params(x, o)
        u_ = S.pmns(p_["s12sq"], p_["s13sq"], p_["s23sq"], p_["delta"])
        ms_ = S.nu_masses(p_, o, 0.01)
        # in the convention of the fits (the eigenvectors of M M^dagger are the mixing matrix's columns): U diag U^T
        mn = [[sum(u_[i][k] * ms_[k] * u_[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
        me = [[complex(v_) if i == j else 0j for j, v_ in enumerate((1, 2, 3))] for i in range(3)]
        lo = lepton_obs(mn, me, o)
        a_ = lo["angles"]
        worst = max(worst, *(abs(a_[k] / p_[k] - 1) for k in ("s12sq", "s13sq", "s23sq")),
                    abs((a_["delta"] - p_["delta"] + math.pi) % (2 * math.pi) - math.pi))
    add("(f) the PMNS extraction recovers NuFIT's angles and delta (NO, IO) from M_nu = U diag(m) U^T",
        worst < 1e-9, f"max dev {worst:.1e}")
    add("(g) the data's CKM at M_I has J > 0 (the convention delta is read in)", dat["targets"]["J"] > 0,
        f"J = {dat['targets']['J']:.3e}")
    return checks


def _triples(n):
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                yield (i, j, k)


# ---------------------------------------------------------------------------------------------------------------------

def describe(f):
    cp = "" if f["kind"] == "C" else " x CP"
    return f"{f['K']}{cp} (dim {f['dim']})"


def basis_text(f):
    def num(z):
        re, im = round(z.real, 6) + 0.0, round(z.imag, 6) + 0.0
        if im == 0:
            return f"{re:g}"
        if re == 0:
            return f"{im:g}i"
        return f"{re:g}{im:+g}i"
    out = []
    for b in f["basis"]:
        m = F.sym_from_vec([e.cx() for e in b])
        out.append("[" + "; ".join(" ".join(num(z) for z in r) for r in m) + "]")
    return ", ".join(out)


def _fits(via, dat):
    """Every viable class's fit. With FAMILY_FIT_CACHE set to a file, fits are kept there class by class and a
    run stops after FAMILY_FIT_BUDGET seconds (resume by running again); each class's fit is seeded by its own
    index, so the results are the same however the run is split."""
    path = os.environ.get("FAMILY_FIT_CACHE")
    if not path:
        return S._parallel_map(lambda k_: fit_class(k_, via[k_], dat), len(via))
    import pickle
    done = {}
    if os.path.exists(path):
        with open(path, "rb") as fh:
            done = pickle.load(fh)
    budget, t0 = float(os.environ.get("FAMILY_FIT_BUDGET", "inf")), time.time()
    todo = [k_ for k_ in range(len(via)) if k_ not in done]
    batch = 4 * (os.cpu_count() or 1)
    while todo and time.time() - t0 < budget:
        part, todo = todo[:batch], todo[batch:]
        for k_, f_ in zip(part, S._parallel_map(lambda j_: fit_class(part[j_], via[part[j_]], dat), len(part))):
            done[k_] = f_
        with open(path + ".tmp", "wb") as fh:
            pickle.dump(done, fh)
        os.replace(path + ".tmp", path)
        print(f"[cache] {len(done)} of {len(via)} classes fitted ({time.time() - t0:.0f} s)", file=sys.stderr, flush=True)
    if len(done) < len(via):
        print(f"[cache] incomplete: {len(done)} of {len(via)}; run again to continue", file=sys.stderr)
        sys.exit(3)
    return [done[k_] for k_ in range(len(via))]


def main():
    t0 = time.perf_counter()
    print("=" * 78)
    print("PS+15 WITH A NON-ABELIAN FAMILY SYMMETRY: EVERY CLASS, FITTED")
    print("=" * 78)
    reps = F.family_reps()
    for lab, r in reps.items():
        r["subgroups"] = F.subgroups(r["els"])
        r["options"] = F.field_options(r)
    cls_all = F.classes(reps)
    rng = random.Random(SEED)
    draw = lambda: rng.randrange(R.P)
    for c_ in cls_all:
        a_, b_ = R.class_rank(c_["f10"], c_["f126"], draw), R.class_rank(c_["f10"], c_["f126"], draw)
        c_["rank"], c_["rank_agree"] = a_, a_ == b_
        c_["viable"] = a_["masses"] and a_["cp"] and a_["y126_invertible"]
        c_["layout"] = layout(c_)
    dat = data_at_mi()
    pools = os.environ.get("FAMILY_FIT_CACHE", "") and os.environ["FAMILY_FIT_CACHE"] + ".pools"
    if pools and os.path.exists(pools):
        import pickle
        with open(pools, "rb") as fh:
            dat["general"], dat["general_full"] = pickle.load(fh)
    else:
        dat["general"] = general_solutions(dat)
        dat["general_full"] = {(k_, o_): general_full_solutions(dat, k_, o_) for k_ in ("I", "I+II")
                               for o_ in ("NO", "IO")}
        if pools:
            import pickle
            with open(pools, "wb") as fh:
                pickle.dump((dat["general"], dat["general_full"]), fh)
    print(f"General sum rule (no family symmetry), fitted first: {len(dat['general'])} charged solutions of "
          f"{GEN_STARTS} starts; with the neutrinos (Part Y4's search) "
          + ", ".join(f"{o_} type {k_} {len(g_['sols'])} fits (best chi^2 {g_['best']:.3g})"
                      for (k_, o_), g_ in dat["general_full"].items()))
    print(f"PS+15's M_I = {dat['M_I']:.3e} GeV (two loops); data there: SM matrix running, tolerance {dat['tol']:g}")
    print()
    print("N1. THE CLASSES")
    print("-" * 78)
    print("  representation        subgroups  options (complex / with CP)  classes  viable  r_c<13  r_I<19  r_II<19")
    for lab, r in reps.items():
        mine = [c_ for c_ in cls_all if lab in c_["reps"]]
        via = [c_ for c_ in mine if c_["viable"]]
        nc = sum(o["kind"] == "C" for o in r["options"])
        print(f"  {lab:<22}{len(r['subgroups']):>6}     {len(r['options']):>4} ({nc} / {len(r['options']) - nc})"
              f"{len(mine):>18}{len(via):>8}{sum(c_['rank']['rank_c'] < 13 for c_ in via):>8}"
              f"{sum((c_['rank']['rank_I'] or 19) < 19 for c_ in via):>8}{sum((c_['rank']['rank_II'] or 19) < 19 for c_ in via):>9}")
    via = [c_ for c_ in cls_all if c_["viable"]]
    print(f"  all, merged: {len(cls_all)} classes, {len(via)} viable "
          f"({sum(c_['rank']['rank_c'] < 13 for c_ in via)} relate the charged-fermion observables)")
    sys.stdout.flush()
    print()
    print("N2-N3. THE FITS (charged: 13 data at M_I; full: 17 with the neutrinos, NO and IO, type I and I + II)")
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
    print(f"  N2: {len(surv_c)} of {len(via)} viable classes reach the charged-fermion data within 3 sigma; of the "
          f"{len(pred_c)} that relate them, {sum(c_ in surv_c for c_ in pred_c)} survive")
    if pred_c:
        best = min(pred_c, key=lambda c_: c_["fit"]["verdict_c"]["n_sigma"])
        print(f"      closest predictive class: {best['fit']['verdict_c']['n_sigma']:.1f} sigma "
              f"(10: {describe(best['f10'])}; 126: {describe(best['f126'])}; {', '.join(best['reps'])})")
    n_pred = [c_ for c_ in surv if any(v_["verdict"]["survives"] and v_["verdict"]["dof"] >= 1
                                       for v_ in c_["fit"]["full"].values())]
    print(f"  N3: {len(surv)} classes survive with the neutrinos; {len(n_pred)} of them with dof >= 1 (a prediction)")
    near = sorted(surv_c, key=lambda c_: min((v_["verdict"]["n_sigma"] for v_ in c_["fit"]["full"].values()),
                                              default=math.inf))[:10]
    print("  The closest classes with the neutrinos (best of NO/IO, type I/I+II):")
    for c_ in near:
        k_, v_ = min(c_["fit"]["full"].items(), key=lambda t: t[1]["verdict"]["n_sigma"])
        print(f"    {v_['verdict']['n_sigma']:6.1f} sigma ({k_[1]}, type {k_[0]}, chi^2 {v_['chi2']:.1f}, dof "
              f"{v_['verdict']['dof']})  10: {describe(c_['f10'])}; 126: {describe(c_['f126'])}; {c_['reps'][0]}")
    print()
    print("N4-N5. THE ANSWER")
    print("-" * 78)
    if not surv:
        print("  No class survives: a non-abelian family symmetry (A4, S4, Delta(27); residual symmetries of the 10's")
        print("  and the 126's couplings, with or without residual CP) cannot constrain PS+15's minimal flavour sector")
        print("  and fit the data. PS+15's flavour sector stays traded.")
    for c_ in surv:
        print(f"  10: {describe(c_['f10'])}; 126: {describe(c_['f126'])}; from {', '.join(c_['reps'])}; ranks "
              f"r_c {c_['rank']['rank_c']}, r_I {c_['rank']['rank_I']}, r_II {c_['rank']['rank_II']}")
        print(f"    Y10 basis: {basis_text(c_['f10'])}")
        print(f"    Y126 basis: {basis_text(c_['f126'])}")
        for (kind, order), v_ in sorted(c_["fit"]["full"].items()):
            if not v_["verdict"]["survives"]:
                continue
            p_ = v_["preds"]
            tag = "PREDICTS" if v_["verdict"]["dof"] >= 1 else "consistent, no prediction"
            line = f"    {order}, type {kind}: chi^2 {v_['chi2']:.2f}, dof {v_['verdict']['dof']}, {v_['verdict']['n_sigma']:.1f} sigma: {tag}"
            if p_:
                line += (f"; {v_['n_hits']} fits: delta {p_['delta'][0]:.0f}-{p_['delta'][1]:.0f} deg (pull "
                         f"{p_['delta_pull'][0]:.1f}-{p_['delta_pull'][1]:.1f}), m_light {p_['m_light'][0]:.1e}-"
                         f"{p_['m_light'][1]:.1e} eV, sum {p_['sum'][0]:.3f}-{p_['sum'][1]:.3f} eV, m_bb "
                         f"{p_['mbb'][0]:.1e}-{p_['mbb'][1]:.1e} eV")
            print(line)
    print()
    print("SELF-CHECKS")
    print("-" * 78)
    checks = self_checks(reps, cls_all, dat)
    gen_ = [c_ for c_ in via if c_["f10"]["dim"] == 6 and c_["f126"]["dim"] == 6 and c_["f10"]["kind"] == "C"
            and c_["f126"]["kind"] == "C"]
    checks.append(("(h) the search reaches the data where it must: the unconstrained class (the general sum rule, "
                   "which Part Y2 fits) within 3 sigma",
                   len(gen_) == 1 and gen_[0]["fit"]["verdict_c"]["survives"] and len(dat["general"]) > 0
                   and all(gen_[0]["fit"]["full"][k_]["chi2"] < 9 for k_, g_ in dat["general_full"].items() if g_["sols"]),
                   f"{len(dat['general'])} exact general solutions of {GEN_STARTS} starts; unconstrained class charged chi^2 "
                   + ", ".join(f"{c_['fit']['chi2_c']:.2g}" for c_ in gen_) + "; with the neutrinos, where the general "
                   "search finds fits: " + ", ".join(f"{k_[1]} {k_[0]} {gen_[0]['fit']['full'][k_]['chi2']:.2g}"
                                                     for k_, g_ in dat["general_full"].items() if g_["sols"] and gen_)))
    for name, ok, detail in checks:
        print(f"  [{'PASS' if ok else 'FAIL'}] {name} ({detail})")
    print(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    print(f"Elapsed: {time.perf_counter() - t0:.1f} s")


if __name__ == "__main__":
    main()
