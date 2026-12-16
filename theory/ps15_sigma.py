"""PS+15's light (15,2,2) at M_I: its quartic couplings, its one-loop threshold and its effect on the vacuum condition
(registered before any run).

QUESTION. theory/ps15_vacuum_potential.py found that the Pati-Salam vacuum needs lambda_SM(M_I) > L_crit ~ 0, with
the light sector above M_I the bidoublet Phi and the 126's Delta = (10bar,1,3). PS+15 also keeps the 126's
Sigma = (15,2,2) near M_I (M_15 = r M_I, r <= 1.38 for M_I below the vacuum's ceiling), and it had no quartic model:
T15g's text says that any other heavy field coupled to the Higgs only subtracts a further square (tree level), and
T15c that its tree-level mixing with the light Higgs is ~1e-5. At one loop its 120 real states are in the potential
and in the running above M_15. Does L_crit move?

THE MODEL. Sigma: 60 complex fields, S_{ab alpha adot} = sqrt2 sum_A (t_A)_{ab} z_{A alpha adot} (t_A the SU(4)
generators, so S is traceless; SU(2)_L on alpha, SU(2)_R on adot as on Delta's indices). Its Hermitian quartics:
  with Delta: every pairing of the index slots of S* S Delta* Delta (SU(4): S's upper with lower indices, Delta's
    symmetric pair; SU(2)_R: delta pairings span), real parts, ranked: the count is found, not assumed (the group
    theory says 8: Sigma^dag Sigma and Delta^dag Delta share (1,1), (1,3), (15,1) x 2, (15,3) x 2, (84,1), (84,3) of
    SU(4) x SU(2)_R; T15d took 1 + 5); the first is the universal |S|^2 |Delta|^2; each other one is normalised so
    that its Sigma mass^2 matrix at the vev (Delta = e_N, unit) has RMS eigenvalue 1;
  with Phi: |S|^2 phi^2/2 and sum_A |Tr(M^dag S_A)|^2, M = Phi's bidoublet; on the light-Higgs direction
    M = (h/sqrt2) eps (the neutral bidoublet in the convention where SU(2)_R acts on Sigma and Delta alike);
    the holomorphic S S Phi Phi and S S Delta* Delta* (they split each complex state in two) and the 10-126 mixing
    (T15c) are left out, as in T15d.
Sigma's mass matrix on the plane (h e_H + s e_N): m^2(h, s) = mu^2 + s^2 sum_k lambda_k H_k + h^2 sum kappa_j G_j, with
mu^2 set so that the universal part at (0, s0) is M_15^2 = r^2 (units M_I = 1): T15d's convention, the other seven
split the components about it.

THE TEST. theory/ps15_vacuum_potential.py's (L, regions I and II, L_crit) with, in addition:
  region I: Sigma's 120 states in the one-loop potential, sum f(m^2, 3/2)/(64 pi^2) (the mass terms retuned as there);
  region II: from mu = M_15 up, Sigma's loop in the running quartics, its part of (1/2) Tr(V''^2): (1/2) Tr K(phi)^2,
    K = the Sigma block of V'' (quadratic in Phi and Delta), projected on the seven invariants (on Phi = h e_H, where
    the seven are independent); Sigma's own couplings held fixed (its self-quartics, which run them, are not
    modelled). This term is a sum of squares: on every direction of (Phi, Delta) it only raises the quartic.
For each quartic point (theory/ps15_mi_matching.py's sampling, w = 0.1, 0.3, 1) one draw of Sigma's ten couplings,
uniform in [-w, w], kept if every Sigma mass^2 at (0, s0) is positive at r = 1 (T15d's rule); L_crit at r = 1 and
r = 1.38 against L_crit without Sigma, on the same points, over the points where Sigma stays massive; the points where
a Sigma mass^2 turns negative on the plane inside region I (Sigma would condense: the vacuum leaves the plane; counted
apart); the linear threshold
Delta_Sigma (Sigma's h^4 coefficient along the tree valley, Cauchy) beside the shift.

LEFT OUT, STATED. Sigma's self-quartics and its couplings' running (so no boundedness in Sigma's directions beyond the
mass^2 test), the holomorphic quartics, the 10-126 mixing (T15c), the Majorana coupling (theory/ps15_majorana.py),
two loops; and theory/ps15_vacuum_potential.py's own omissions.

SELF-CHECKS. (a) Every chosen invariant and both portals are invariant under SU(4) x SU(2)_L x SU(2)_R (infinitesimal,
< 1e-10); the rank of the pairing pool is 8; (b) the Sigma block's real form equals jax's Hessian of the invariants;
(c) linear limit: with the loops scaled by k -> 0 (k = min(1e-3, 1e-3/|Delta_Sigma|) and 2k: Sigma's loop is often
far larger than B, so k must shrink with it), the shift of L at lambda_tree = 0 over k equals the Cauchy Delta_Sigma
to 1 %; (d) with Sigma's couplings zero (its constant mass adds a constant to V), L and min P at lambda_tree = 0 are
unchanged within the retuning's noise (< 1e-4: its 1e-12 residual over h^4 at the small h); (e) region II's projection fits the seven invariants (residual < 1e-10) and is
>= 0 on random directions; (f) L_crit moves < 1e-3 with the grids doubled.

    python theory/ps15_sigma.py        (about an hour on four cores; SG_DRAWS sets the draws per width)
"""
import concurrent.futures as cf
import itertools
import math
import multiprocessing as mp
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
import ps15_mi_matching as MM  # noqa: E402
import ps15_vacuum_potential as VP  # noqa: E402
import ps_fields as F  # noqa: E402
import ps_quartics as P  # noqa: E402

WIDTHS = VP.WIDTHS
DRAWS = int(os.environ.get("SG_DRAWS", 5000))          # per width, in CHUNKS pieces
CHUNKS = 4
SEED = 20261218
RS = (1.0, 1.38)
N_PROJ = 48
K16 = 16 * math.pi ** 2
EPS = np.array([[0.0, 1.0], [-1.0, 0.0]])
LET = "abcdefghijklmnopqrstuvwxyz"


# --------------------------------------------------------------------------- fields and invariants
def sigma_basis():
    """B[m] (60 complex basis tensors S_{ab alpha adot}), canonically normalised."""
    t4 = np.array(F.su4_generators())
    out = []
    for A in range(15):
        for al in range(2):
            for ad in range(2):
                e = np.zeros((2, 2))
                e[al, ad] = 1.0
                out.append(math.sqrt(2) * np.einsum("ab,ij->abij", t4[A], e))
    return np.array(out, complex)


_DBASIS = None


def delta_np(x):
    """Delta's tensor from its 60 reals (theory/ps_quartics.py's delta_tensor, as a precomputed linear map)."""
    global _DBASIS
    if _DBASIS is None:
        _DBASIS = np.array([np.asarray(F.tensor_from_z(np.eye(30)[n].astype(complex))) for n in range(30)])
    x = np.asarray(x, float)
    return np.einsum("n,nabij->abij", (x[:30] + 1j * x[30:]) / math.sqrt(2), _DBASIS)


def pairing_specs():
    """einsum specs for S*[a b al ad] S[c d be bd] D*[e f ga de] D[g h ep ze] -> scalar: SU(4) U-type slots
    (S*'s lower b, S's upper c, D's g, h) paired with U*-type ones (S*'s a, S's d, D*'s e, f), S's own trace excluded;
    SU(2)_L al-be; SU(2)_R V-type (S's bd, D's ep, ze) with V*-type (S*'s ad, D*'s ga, de)."""
    U, Us = ["Sb", "Sc", "Dg", "Dh"], ["Sa", "Sd", "De", "Df"]
    V, Vs = ["Sbd", "Dep", "Dze"], ["Sad", "Dga", "Dde"]
    specs = set()
    for p in itertools.permutations(range(4)):
        pairs = dict(zip(U, [Us[i] for i in p]))
        if pairs["Sb"] == "Sa" or pairs["Sc"] == "Sd":
            continue
        for q in itertools.permutations(range(3)):
            lab = {}
            for n, (k, v) in enumerate(list(pairs.items()) + list(zip(V, [Vs[i] for i in q]))):
                lab[k] = lab[v] = LET[n]
            lab["Sal"] = lab["Sbe"] = LET[7]
            specs.add(f"{lab['Sa']}{lab['Sb']}{lab['Sal']}{lab['Sad']},{lab['Sc']}{lab['Sd']}{lab['Sbe']}{lab['Sbd']},"
                      f"{lab['De']}{lab['Df']}{lab['Dga']}{lab['Dde']},{lab['Dg']}{lab['Dh']}{lab['Dep']}{lab['Dze']}->")
    return sorted(specs)


def _qspec(spec):
    a, b, c, d = spec.split("->")[0].split(",")
    return f"m{a},n{b},{c},{d}->mn"


def real_form(Q):
    """The real 120 x 120 Hessian of z^dag Q z, z = (x + i y)/sqrt2: [[Re Q, -Im Q], [Im Q, Re Q]]."""
    R, I_ = Q.real, Q.imag
    return np.block([[R, -I_], [I_, R]])


class Model:
    """The chosen Sigma-Delta invariants (their Hessian blocks at e_N, per unit s^2) and the portals (at e_H)."""

    def __init__(self, n_samples=60, seed=11):
        self.basis = sigma_basis()
        specs = pairing_specs()
        rng = np.random.default_rng(seed)
        samples = [(rng.normal(size=120), rng.normal(size=60)) for _ in range(n_samples)]
        st = lambda x: np.einsum("m,mabij->abij", (x[:60] + 1j * x[60:]) / math.sqrt(2), self.basis)
        fields = [(st(a), delta_np(b)) for a, b in samples]
        vals = np.array([[np.einsum(sp, S_.conj(), S_, D_.conj(), D_, optimize=True) for sp in specs]
                         for S_, D_ in fields])
        self.imag_max = float(np.abs(vals.imag).max())
        re = vals.real
        sv = np.linalg.svd(re, compute_uv=False)
        self.rank = int(np.sum(sv > 1e-9 * sv[0]))
        univ = "abhc,abhc,defg,defg->"                                      # |S|^2 |D|^2 (one of the pool)
        u_col = np.array([np.sum(np.abs(S_) ** 2) * np.sum(np.abs(D_) ** 2) for S_, D_ in fields])
        chosen, cols = [univ], [u_col]
        for j, sp in enumerate(specs):                                          # greedy by rank
            trial = np.stack(cols + [re[:, j]], 1)
            if np.linalg.matrix_rank(trial, tol=1e-9 * np.abs(trial).max() * len(samples)) > len(cols):
                chosen.append(sp)
                cols.append(re[:, j])
            if len(chosen) == self.rank:
                break
        self.specs = chosen
        n = F.BASIS.index(((3, 3), (0, 0)))
        e_n = np.zeros(60)
        e_n[n] = 1.0
        self.norm = [1.0] * self.rank                                          # the universal one: |S|^2 |D|^2
        rms = [math.sqrt(np.mean(np.linalg.eigvalsh(self.block(k, delta_np(e_n))) ** 2)) for k in range(self.rank)]
        self.rms_at_vev = rms
        self.norm = [1.0] + [1 / r_ for r_ in rms[1:]]                         # the others: RMS mass^2 1 at the vev
        self.H = np.array([self.block(k, delta_np(e_n)) for k in range(self.rank)])     # (8, 120, 120) at s = 1
        Mv = EPS / math.sqrt(2)                                                           # h = 1
        Q1 = 0.5 * np.eye(60)                                                             # |S|^2 phi^2/2 at phi = e_H
        Q2 = _portal2(self.basis, Mv)
        self.G = np.array([real_form(Q1), real_form(Q2)])

    def block(self, k, D):
        Q = np.einsum(_qspec(self.specs[k]), self.basis.conj(), self.basis, D.conj(), D, optimize=True)
        return self.norm[k] * real_form(Q)

    def mass2(self, lam, kap, r, s0):
        """(mu^2 1, K_s, K_h): m^2(h, s) = mu^2 + s^2 K_s + h^2 K_h."""
        ks = np.tensordot(lam, self.H, 1)
        kh = np.tensordot(kap, self.G, 1)
        univ = lam[0] * self.H[0][0, 0]
        return r * r - univ * s0 * s0, ks, kh


def _portal2(basis, Mv):
    """sum_A |Tr(M^dag S_A)|^2 as a Hermitian form on z: Tr over the SU(4) pair (S_A = its A-th component via t_A)."""
    t4 = np.array(F.su4_generators())
    # S_A (2 x 2) = Tr_4(t_A S) * sqrt2 / ... ; for canonical S = sqrt2 t_A z_A, Tr(t_B S) = z_B/sqrt2
    proj = np.einsum("Aba,mabij->mAij", t4, basis) * math.sqrt(2)                       # z_A components of basis m
    v = np.einsum("mAij,ij->mA", proj, Mv.conj())
    return np.einsum("mA,nA->mn", v.conj(), v)


# --------------------------------------------------------------------------- the potential with Sigma
_VEFF0 = VP.veff


def veff_s(md, pt, h, s, loops=True):
    v = _VEFF0(md, pt, h, s, loops)
    sg = getattr(pt, "sigma", None)
    if loops and sg is not None:
        mu2, ks, kh = sg
        ms = np.linalg.eigvalsh(mu2 * np.eye(120) + s * s * ks + h * h * kh)
        v += md.k * float(np.sum(VP.fr(ms, 1.5))) / MM.K64
    return v


VP.veff = veff_s


def sigma_min_mass2(pt, h, s):
    mu2, ks, kh = pt.sigma
    return float(np.linalg.eigvalsh(mu2 * np.eye(120) + s * s * ks + h * h * kh)[0])


def cauchy_delta_sigma(pt, rad=0.1, n=MM.N_CAUCHY):
    """Sigma's h^4 coefficient along the tree valley: 4 c4 / (64 pi^2)."""
    mu2, ks, kh = pt.sigma

    def fun(h):
        s = pt.s(h)
        ev = np.linalg.eigvals(mu2 * np.eye(120) + s * s * ks + h * h * kh)
        return np.sum(ev * ev * (np.log(ev) - 1.5))
    return 4 * MM.cauchy_c4(fun, rad, n) / MM.K64


class Projector:
    """Sigma's region-II term (1/2) Tr K(phi)^2 on N_PROJ random (h e_H, Delta), fitted on the seven invariants."""

    def __init__(self, sm, n=N_PROJ, seed=13):
        import jax.numpy as jnp
        rng = np.random.default_rng(seed)
        inv = P.invariants()
        self.hs = rng.normal(size=n)
        self.ds = rng.normal(size=(n, 60))
        phis = np.concatenate([np.zeros((n, 3)), self.hs[:, None], self.ds], 1)
        self.cols = np.stack([np.array([float(I(jnp.asarray(p))) for p in phis]) for I in inv], 1)
        self.pinv = np.linalg.pinv(self.cols)
        self.Hd = np.array([[sm.block(k, delta_np(d)) for k in range(sm.rank)] for d in self.ds])   # (n, 8, 120, 120)
        self.G = sm.G

    def coefficients(self, lam, kap):
        K = np.einsum("k,nkij->nij", lam, self.Hd) + np.einsum("j,jab->ab", kap, self.G)[None] * (self.hs ** 2)[:, None, None]
        vals = 0.5 * np.einsum("nij,nji->n", K, K)
        c = self.pinv @ vals
        return c, float(np.abs(self.cols @ c - vals).max() / max(np.abs(vals).max(), 1e-300))


class Region2S(VP.Region2):
    def __init__(self, md, add, t_on):
        super().__init__(md)
        self.add, self.t_on = np.asarray(add, float), t_on
        fl0 = self.fl.rhs
        self.fl.rhs = lambda t, l: fl0(t, l) + (self.add / K16 if t >= self.t_on else 0.0)


# --------------------------------------------------------------------------- the scan
def run_chunk(args):
    w, seed, draws = args
    import ps15_quartics_theory as QT
    md = VP.Model()
    sm = Model()
    pj = Projector(sm)
    r2_0 = VP.Region2(md)
    cols = QT.sample_columns(md.m["inv"])
    rng = np.random.default_rng(seed)
    out, kept, neg0 = [], 0, 0
    for _ in range(draws):
        pt = MM.keep_point(md.m, rng.uniform(-w, w, 7), cols)
        if pt is None:
            continue
        lam_s, kap = rng.uniform(-w, w, sm.rank), rng.uniform(-w, w, 2)
        kept += 1
        if min(np.linalg.eigvalsh(sm.mass2(lam_s, kap, 1.0, pt.s0)[0] * np.eye(120)
                                  + pt.s0 ** 2 * sm.mass2(lam_s, kap, 1.0, pt.s0)[1])) <= 0:
            neg0 += 1
            continue
        add, res = pj.coefficients(lam_s, kap)
        c0 = VP.critical(md, r2_0, pt.lam)
        rec = {"lam": pt.lam.tolist(), "lam_s": lam_s.tolist(), "kap": kap.tolist(), "L_crit0": c0["L_crit"],
               "portal_pos": bool(kap[0] >= 0 and kap[0] / 2 + kap[1] >= 0),           # K_h >= 0
               "region0": c0["region"], "proj_res": res, "per_r": {}}
        for r in RS:
            r2 = Region2S(md, add, r2_0.t0 + math.log(r))
            ms = sm.mass2(lam_s, kap, r, pt.s0)
            orig = MM.Point.__init__

            def init(self, m, lam, _o=orig, _ms=ms):
                _o(self, m, lam)
                self.sigma = _ms
            MM.Point.__init__ = init
            try:
                c_ = VP.critical(md, r2, pt.lam)
                pt0, _ = VP.point_at(md, pt.lam, 0.0)
                d_s = cauchy_delta_sigma(pt0)
                # Sigma condensing on the plane in region I (the s-minimum at each h)
                worst = min(sigma_min_mass2(pt0, h, VP.smin(md, pt0, h)[1]) for h in np.geomspace(0.2, 2 * pt.s0, 8))
            finally:
                MM.Point.__init__ = orig
            rec["per_r"][r] = {"L_crit": c_["L_crit"], "region": c_["region"], "L0": c_["L0"], "delta_sigma": d_s,
                               "min_m2": worst}
        out.append(rec)
    return {"w": w, "draws": draws, "kept": kept, "neg0": neg0, "points": out}


def q(x, p):
    return float(np.quantile(x, p)) if len(x) else math.nan


def invariance_check(sm, seed=5):
    """d/d eps of each invariant under every generator: SU(4) on S (adjoint), D (both indices); SU(2)_L on S's alpha;
    SU(2)_R on S's adot and D's two; M (on the h direction: eps) as S."""
    rng = np.random.default_rng(seed)
    S = np.einsum("m,mabij->abij", rng.normal(size=60) + 1j * rng.normal(size=60), sm.basis)
    D = delta_np(rng.normal(size=60))
    M = EPS * 0.7
    worst = 0.0
    gens = []
    for t in F.su4_generators():
        gens.append((lambda S_, t=t: 1j * (np.einsum("ac,cbij->abij", t, S_) - np.einsum("cb,acij->abij", t, S_)),
                     lambda D_, t=t: 1j * (np.einsum("ac,cbij->abij", t, D_) + np.einsum("bc,acij->abij", t, D_)),
                     lambda M_: 0 * M_))
    for s_ in F.SIG:
        h = s_ / 2
        gens.append((lambda S_, h=h: 1j * np.einsum("ic,abcj->abij", h, S_), lambda D_: 0 * D_,
                     lambda M_, h=h: 1j * h @ M_))
        gens.append((lambda S_, h=h: 1j * np.einsum("jc,abic->abij", h, S_),
                     lambda D_, h=h: 1j * (np.einsum("ic,abcj->abij", h, D_) + np.einsum("jc,abic->abij", h, D_)),
                     lambda M_, h=h: 1j * M_ @ h.T))
    for gS, gD, gM in gens:
        dS, dD, dM = gS(S), gD(D), gM(M)
        for sp, nm in zip(sm.specs, sm.norm):
            ev = lambda S_, D_: np.einsum(sp, S_.conj(), S_, D_.conj(), D_, optimize=True).real
            e = 1e-6
            d = (ev(S + e * dS, D + e * dD) - ev(S - e * dS, D - e * dD)) / (2 * e)
            worst = max(worst, abs(d) / max(abs(ev(S, D)), 1e-12))
        p2 = lambda S_, M_: float(np.sum(np.abs(np.einsum("abij,ij->ab", S_, M_.conj()) - 0) ** 2))
        d = (p2(S + 1e-6 * dS, M + 1e-6 * dM) - p2(S - 1e-6 * dS, M - 1e-6 * dM)) / 2e-6
        worst = max(worst, abs(d) / p2(S, M))
    return worst


def hessian_check(sm, seed=6):
    """The real form of invariant k at a random Delta against a finite-difference Hessian of its value."""
    rng = np.random.default_rng(seed)
    D = delta_np(rng.normal(size=60))
    x = rng.normal(size=120)
    worst = 0.0
    for k in (0, sm.rank - 1):
        Hk = sm.block(k, D)
        val = lambda y: sm.norm[k] * np.einsum(sm.specs[k], *(lambda S_: (S_.conj(), S_))(
            np.einsum("m,mabij->abij", (y[:60] + 1j * y[60:]) / math.sqrt(2), sm.basis)), D.conj(), D, optimize=True).real
        worst = max(worst, abs(0.5 * x @ Hk @ x - val(x)) / abs(val(x)))
    return worst


def main() -> int:
    t_start = time.perf_counter()
    md = VP.Model()
    sm = Model()
    out = []
    w = out.append
    bar = "=" * 110
    w(bar)
    w("PS+15's light (15,2,2) at M_I: its couplings, threshold and the vacuum condition (theory/ps15_sigma.py)")
    w(bar)
    w(f"  Sigma = (15,2,2), 120 real fields; Sigma^dag Sigma Delta^dag Delta pairings: rank {sm.rank} (T15d took 6),"
      f" imaginary parts {sm.imag_max:.1e}; portals to Phi: 2. M_15 = r M_I, r = " + ", ".join(f"{r:g}" for r in RS) + ".")
    tasks = [(w_, SEED + 10 * i + j, DRAWS // CHUNKS) for i, w_ in enumerate(WIDTHS) for j in range(CHUNKS)]
    with cf.ProcessPoolExecutor(max_workers=4, mp_context=mp.get_context("spawn")) as ex:
        chunks = list(ex.map(run_chunk, tasks))
    runs = []
    for w_ in WIDTHS:
        cs = [c_ for c_ in chunks if c_["w"] == w_]
        runs.append({"w": w_, "draws": sum(c_["draws"] for c_ in cs), "kept": sum(c_["kept"] for c_ in cs),
                     "neg0": sum(c_["neg0"] for c_ in cs), "points": [p_ for c_ in cs for p_ in c_["points"]]})
    w("")
    w("L_crit WITH SIGMA AGAINST WITHOUT, ON THE SAME POINTS")
    w("-" * 110)
    allc = []
    for r_ in runs:
        pts = r_["points"]
        w(f"  w = {r_['w']}: {r_['draws']} draws, {r_['kept']} quartic points, {r_['neg0']} with a Sigma mass^2 <= 0 at"
          f" (0, s0) (dropped, T15d's rule), {len(pts)} tested")
        x0 = np.array([p_["L_crit0"] for p_ in pts if math.isfinite(p_["L_crit0"])])
        w(f"    no Sigma     L_crit 1/6, 1/2, 5/6 {q(x0, 1/6):+.2e} {q(x0, .5):+.2e} {q(x0, 5/6):+.2e}")
        for r in RS:
            fin = [p_ for p_ in pts if math.isfinite(p_["per_r"][r]["L_crit"]) and math.isfinite(p_["L_crit0"])
                   and p_["per_r"][r]["min_m2"] >= 0]                     # Sigma condensing: counted apart
            x = np.array([p_["per_r"][r]["L_crit"] for p_ in fin])
            d_ = np.array([p_["per_r"][r]["L_crit"] - p_["L_crit0"] for p_ in fin])
            ds = np.array([p_["per_r"][r]["delta_sigma"] for p_ in pts])
            cond = sum(p_["per_r"][r]["min_m2"] < 0 for p_ in pts)
            pp = [p_ for p_ in pts if p_["portal_pos"]]
            cond_pp = sum(p_["per_r"][r]["min_m2"] < 0 for p_ in pp)
            w(f"    r = {r:<5g}    ({len(fin)} where Sigma stays massive on the plane) L_crit 1/6, 1/2, 5/6 {q(x, 1/6):+.2e} {q(x, .5):+.2e} {q(x, 5/6):+.2e};"
              f" |.| < 1/(16 pi^2) {100 * np.mean(np.abs(x) < VP.THR) if len(x) else math.nan:3.0f} %")
            w(f"                 shift {q(d_, 1/6):+.2e} {q(d_, .5):+.2e} {q(d_, 5/6):+.2e}; Delta_Sigma (Cauchy)"
              f" {q(ds, 1/6):+.2e} {q(ds, .5):+.2e} {q(ds, 5/6):+.2e}; Sigma condenses on the plane at {cond}"
              f" ({cond_pp} of the {len(pp)} with the Higgs portal K_h >= 0)")
            if r == RS[0]:
                allc += [p_["per_r"][r]["L_crit"] for p_ in pts if p_["per_r"][r]["min_m2"] >= 0]
    w("")
    allc = np.array([c for c in allc if math.isfinite(c)])
    shifts = [("0 (tree)", 0.0)] + ([(f"-max(L_crit with Sigma, 0) {lab}, r = 1", -max(q(allc, p_), 0.0))
                                     for lab, p_ in (("1/6", 1 / 6), ("median", .5), ("5/6", 5 / 6))] if len(allc) else [])
    w("THE DARK-MATTER DOUBLET'S CAPS WITH L_crit (SIGMA AT r = 1)")
    w("-" * 110)
    MM.doublet_feed(shifts, w)
    w("")
    # self-checks
    pj = Projector(sm)
    firsts = [p_ for r_ in runs for p_ in r_["points"]][:4]          # the first tested points, whatever the width
    inv_dev = invariance_check(sm)
    h_dev = hessian_check(sm)
    lin, zero, conv, pos, pres = [], [], [], [], []
    r2_0 = VP.Region2(md)
    orig = MM.Point.__init__
    for p_ in firsts:
        lam_s, kap = np.array(p_["lam_s"]), np.array(p_["kap"])
        ms = sm.mass2(lam_s, kap, 1.0, md.m["s0"])
        for mass, store in ((ms, "lin"), ((ms[0], 0 * ms[1], 0 * ms[2]), "zero")):
            def init(self, m, lam, _o=orig, _ms=mass):
                _o(self, m, lam)
                self.sigma = _ms
            MM.Point.__init__ = init
            if store == "lin":
                pt, _ = VP.point_at(md, p_["lam"], 0.0)
                d_s = cauchy_delta_sigma(pt)
                k1 = min(1e-3, 1e-3 / max(abs(d_s), 1e-12))            # k Delta ~ 1e-3: above the noise, still linear
                r_ = []
                for kk in (k1, 2 * k1):
                    md.k = kk
                    pt, _ = VP.point_at(md, p_["lam"], 0.0)                          # retuned with Sigma
                    with_s = VP.profile(md, pt)[0]
                    MM.Point.__init__ = orig
                    pt_n, _ = VP.point_at(md, p_["lam"], 0.0)                        # retuned without
                    MM.Point.__init__ = init
                    r_.append((with_s - VP.profile(md, pt_n)[0]) / kk)
                md.k = 1.0
                lin.append(abs(2 * r_[0] - r_[1] - d_s) / max(abs(d_s), 1e-4))
            else:                                                          # a constant in V: the profile unchanged
                pt, _ = VP.point_at(md, p_["lam"], 0.0)
                a_ = VP.profile(md, pt)[:2]
                MM.Point.__init__ = orig
                pt, _ = VP.point_at(md, p_["lam"], 0.0)
                b_ = VP.profile(md, pt)[:2]
                zero.append(max(abs(a_[0] - b_[0]), abs(a_[1] - b_[1])))
            MM.Point.__init__ = orig
        add, res = pj.coefficients(lam_s, kap)
        pres.append(res)
        rng = np.random.default_rng(1)
        import jax.numpy as jnp
        inv = P.invariants()
        for _ in range(20):
            ph = np.concatenate([np.zeros(3), rng.normal(size=61)])
            pos.append(sum(a_ * float(I(jnp.asarray(ph))) for a_, I in zip(add, inv)))
    for p_ in firsts[:2]:
        lam_s, kap = np.array(p_["lam_s"]), np.array(p_["kap"])
        ms = sm.mass2(lam_s, kap, 1.0, md.m["s0"])

        def init(self, m, lam, _o=orig, _ms=ms):
            _o(self, m, lam)
            self.sigma = _ms
        MM.Point.__init__ = init
        add, _ = pj.coefficients(lam_s, kap)
        r2 = Region2S(md, add, r2_0.t0)
        a_ = VP.critical(md, r2, p_["lam"])
        b_ = VP.critical(md, r2, p_["lam"], n_h=2 * VP.N_H, ns=2 * VP.N_S - 1, h_small=VP.H_SMALL / 2)
        MM.Point.__init__ = orig
        if math.isfinite(a_["L_crit"]):
            conv.append(abs(a_["L_crit"] - b_["L_crit"]))
    checks = [
        ("(a) the invariants and portals are SU(4) x SU(2)_L x SU(2)_R invariant; the pool's rank is 8",
         inv_dev < 1e-8 and sm.rank == 8, f"max relative derivative {inv_dev:.1e}, rank {sm.rank}"),
        ("(b) Sigma's real-form blocks reproduce the invariants' values", h_dev < 1e-10, f"{h_dev:.1e}"),
        ("(c) linear limit: Sigma's shift of L at lambda_tree = 0, over k -> 0 (k = min(1e-3, 1e-3/|Delta_Sigma|) and"
         " twice that), equals the Cauchy Delta_Sigma to 1 %",
         bool(lin) and max(lin) < 0.01, f"max relative difference {max(lin):.1e}" if lin else "none"),
        ("(d) Sigma with zero couplings (a constant in V) leaves L and min P at lambda_tree = 0 unchanged within the"
         " retuning's noise (< 1e-4)", bool(zero) and max(zero) < 1e-4,
         f"max {max(zero):.1e}" if zero else "none"),
        ("(e) region II's projection fits the seven invariants and is >= 0 on random directions",
         bool(pres) and max(pres) < 1e-10 and min(pos) >= -1e-10,
         f"residual {max(pres):.1e}, min {min(pos):.1e}" if pres else "none"),
        ("(f) L_crit with Sigma moves < 1e-3 with the grids doubled", bool(conv) and max(conv) < 1e-3,
         f"max {max(conv):.1e}" if conv else "no finite point"),
    ]
    w("SELF-CHECKS")
    w("-" * 110)
    for name, ok, det in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" ({det})" if det else ""))
    w(bar)
    w(f"  {sum(1 for _, ok, _ in checks if ok)}/{len(checks)} checks pass")
    w(bar)
    print("\n".join(out))
    print(f"Elapsed: {time.perf_counter() - t_start:.0f} s")
    return 0 if all(ok for _, ok, _ in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
