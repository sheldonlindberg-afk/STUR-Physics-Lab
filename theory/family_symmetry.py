"""Can a non-abelian family symmetry make SO(10)'s flavour predictive? (Part E, generalized.)

Part E asked this for abelian symmetries: a Z_N charge per family and per Higgs field allows or forbids each Yukawa
entry, the allowed entries are texture zeros, and every class with a relation among the 13 charged-fermion
observables misses the data at PS+15's M_I by 33 sigma or more (E5, up to three Higgs fields). The ROADMAP's next
step is a non-abelian family symmetry. This script takes it.

The setup is Part E's, with one change. The three families (each a whole 16) carry a three-dimensional
representation F of a finite group G; each Higgs field (a 10 or a 126-bar) carries an irreducible representation
rho of G, one doublet per component. The renormalizable Yukawa 16_i 16_j H_m is allowed exactly along the
G-invariant tensors T_ij^m, symmetric in ij: the intertwiners from rho to Sym^2(F). A Higgs multiplet that meets
rho's isotypic part of Sym^2(F) n times has n couplings y_1..y_n, and component m's Yukawa matrix is
Y^m = sum_j y_j T_j^m. Where an abelian charge zeroes entries, a non-abelian group ties them: the same y_j appear in
every component and, through the light Higgs, in every sector. As in Part E (and Part T13), the one light Higgs
is a mixture of every Higgs doublet with free coefficients (up: a_hm, down: c_hm), so
    M_u = sum_hm a_hm Y_h^m,   M_d = sum_hm c_hm Y_h^m,   M_e = sum_hm kappa_h c_hm Y_h^m,
kappa = 1 for a 10 and -3 for a 126-bar (the sum rule of Part T15). No vacuum alignment is assumed: the
components' vevs are free, which is the most a renormalizable theory allows.

The groups and family representations, a list fixed here (finite groups up to order 60 with a three-dimensional
or two-plus-one-dimensional family representation, the ones flavour models commonly use):
    irreducible 3:  A4 (12), S4 (24), Delta(27) (27), Delta(54) (54), A5 (60, both of its 3s)
    2 + 1:          S3 (6), D4 (8), Q8 (8), T' (24), with the 1 every one-dimensional representation of G
Each is built from explicit generators; its order is checked by closure. Sym^2(F) is decomposed into
irreducibles with the commutant of the group action (a group-averaged random Hermitian matrix); the
irreducibles are grouped by character, and each isotypic part's intertwiners are solved for as a null space.

    CLASSES  For each (G, F): every set of Higgs multiplets (rho, kind), kind 10 or 126-bar, at most one per
             (rho, kind), with every rho that meets Sym^2(F), and at most three Higgs doublets in all (Part E5's
             cap). A class is viable if it gives three nonzero masses in every sector and CP violation
             (Im det [H_u, H_d] != 0), at random points. Its relations are 13 minus the rank of the Jacobian of
             Part E's 13 invariants (tr H_u, tr H_u^2, det H_u, the same for d, tr H_u H_d, tr H_u^2 H_d,
             tr H_u H_d^2, tr H_u^2 H_d^2, tr H_e, tr H_e^2, det H_e) in the couplings and coefficients,
             numerically (central differences, RANK_POINTS random points, the largest rank at relative
             tolerance RANK_TOL). A class is predictive if it makes at least one relation.

    FIT      Every viable predictive class against Part E5's data: the nine masses and |V_us|, |V_cb|, |V_ub|, J
             at PS+15's two-loop M_I (SM running), each within yukawa_fit_mass_rel, with Part E's seeded
             Levenberg-Marquardt. Two stages, fixed here: stage 1 fits every class from STAGE1_STARTS starts
             (no polish); stage 2 refits the STAGE2_CLASSES classes with the smallest stage-1 chi^2 with Part E4's
             full budget (so10_texture_fit_starts, _iters, _polish, _kicks). chi^2 is converted with Part E's
             _joint_verdict (13 conditions, the class's rank as its parameters). A class survives at
             survival_sigma (3 sigma). Stated: a class excluded in stage 1 only had the smaller search.

    CONTROL  The trivial group with both a 10 and a 126-bar on all of Sym^2 (the minimal 10 + 126 theory, rank
             13: no relation) must reach the data (chi^2 < CONTROL_CHI2) with stage 2's budget; if it does not,
             the fit cannot be trusted and every verdict below is INCONCLUSIVE.

Scope, stated: renormalizable couplings only and no vacuum alignment (every Higgs component's vev free). Published
SO(10) x S4 / A4 models add flavon fields whose vevs point along chosen directions; those are further assumptions,
each from a source, and are a separate test if this one excludes. With at most three Higgs doublets, a Higgs
multiplet larger than three cannot enter (A5's Sym^2(3) is 1 + 5), as in Part E5's cap.

Hypotheses and verdict rules, fixed before any fit is run (the structure part, which uses no data, was run once
to check the code: 112 viable predictive classes):

    H1  Structure. Some non-abelian class is viable and predictive. (Counted; no data.)
    H2  The test. Some viable predictive class reaches the data at PS+15's M_I within 3 sigma, its relations
        counted as degrees of freedom. If so: DERIVES, for that class, that many relations among the 13
        observables. If no class does: EXCLUDED, a non-abelian family symmetry from this list, renormalizable,
        with up to three Higgs doublets, cannot make SO(10)'s charged-fermion flavour predictive (as Part E5 for
        abelian ones), and the closest class is reported with its worst observable.
    H3  Neutrinos, for each H2 survivor at its best-fit point (no new coupling: the 126-bar's own y_j). Type II:
        M_nu ~ sum t_hm Y_h^m over the 126-bar multiplets (t free: the triplet components' vevs). Type I: M_D =
        sum kappa_h a_hm Y_h^m, M_R ~ sum s_hm Y_h^m over the 126-bar multiplets (s free), M_nu = M_D M_R^-1 M_D^T.
        Against s12^2, s13^2, s23^2 and dm21^2/dm31^2 (normal ordering, the repository's inputs) with
        2 (n - 1) free real numbers for n 126-bar components (the overall scale drops out); _joint_verdict at
        3 sigma. A survivor with no 126-bar has no renormalizable seesaw and fails H3. A survivor PREDICTS
        neutrinos if it passes H3 with 2 (n - 1) < 4. (At the best-fit point only; stated.)

Overall verdict: DERIVES FLAVOUR if some class passes H2 and H3; DERIVES QUARK-LEPTON RELATIONS ONLY if H2 passes
and H3 fails for every survivor; EXCLUDED if H2 fails; INCONCLUSIVE if the control fails.

Self-checks: (a) every group's order by closure (6, 8, 8, 24, 12, 24, 27, 54, 60, 60) and every one-dimensional
character a homomorphism; (b) every intertwiner satisfies g T^m g^T = sum_m' rho(g)_m'm T^m' on every group element,
every isotypic part's null space has its multiplicity's dimension, and the multiplicities times dimensions sum to
6; (c) the numerical rank reproduces Part E1's exact ranks on its abelian classes (Z_2: rank 10, Z_3: rank 8, Z_4:
rank 6), written as coordinate-matrix multiplets; (d) the control.

    python3 theory/family_symmetry.py
"""
import cmath
import itertools
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "sims"))
import so10_flavour as S  # noqa: E402

RANK_POINTS = 3          # random points for the numerical rank (the largest is kept)
RANK_TOL = 1e-7          # relative pivot tolerance of the numerical rank
RANK_STEP = 1e-6         # central-difference step of the Jacobian
STAGE1_STARTS = 16       # stage 1: seeded starts per class, no polish
STAGE2_CLASSES = 10      # stage 2: the classes refitted with Part E4's full budget
CONTROL_CHI2 = 1.0       # the minimal 10 + 126 control must reach chi^2 below this
NULL_TOL = 1e-9          # null-space and eigenvalue-cluster tolerance
SEED = 20261213          # the random points, the commutant matrix and the fits' starts

OMEGA = cmath.exp(2j * math.pi / 3)
PHI = (1 + math.sqrt(5)) / 2


# ---------------------------------------------------------------------------------------------------------------
# small complex linear algebra
def mm(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]


def tr_(a):
    return [list(r) for r in zip(*a)]


def dag(a):
    return [[z.conjugate() for z in r] for r in zip(*a)]


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def inv3(m):
    d = det3(m)
    c = [[(m[(j + 1) % 3][(i + 1) % 3] * m[(j + 2) % 3][(i + 2) % 3]
           - m[(j + 1) % 3][(i + 2) % 3] * m[(j + 2) % 3][(i + 1) % 3]) / d for j in range(3)] for i in range(3)]
    return c


def nullspace(rows, ncols):
    """Basis of {x: rows x = 0} (complex), by Gaussian elimination with a relative pivot tolerance."""
    a = [list(r) for r in rows]
    scale = max((abs(z) for r in a for z in r), default=1.0) or 1.0
    piv_cols, r = [], 0
    for c in range(ncols):
        p = max(range(r, len(a)), key=lambda i: abs(a[i][c]), default=None)
        if p is None or abs(a[p][c]) <= NULL_TOL * scale:
            continue
        a[r], a[p] = a[p], a[r]
        pv = a[r][c]
        a[r] = [z / pv for z in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c] != 0:
                f = a[i][c]
                a[i] = [x - f * y for x, y in zip(a[i], a[r])]
        piv_cols.append(c)
        r += 1
        if r == len(a):
            break
    free = [c for c in range(ncols) if c not in piv_cols]
    basis = []
    for fc in free:
        v = [complex(0)] * ncols
        v[fc] = complex(1)
        for i, pc in enumerate(piv_cols):
            v[pc] = -a[i][fc]
        basis.append(v)
    return basis


def herm_eig(h):
    """Eigenvalues and orthonormal eigenvectors of a Hermitian matrix, through the real symmetric [[A, -B], [B, A]]
    (each eigenvalue twice; the complex eigenspace of a cluster is rebuilt by Gram-Schmidt)."""
    n = len(h)
    big = [[0.0] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            a, b = h[i][j].real, h[i][j].imag
            big[i][j], big[i][j + n], big[i + n][j], big[i + n][j + n] = a, -b, b, a
    ev, o = S.jacobi_eigh(big, NULL_TOL ** 2)
    order = sorted(range(2 * n), key=lambda k: ev[k])
    clusters = []
    for k in order:
        vec = [complex(o[i][k], o[i + n][k]) for i in range(n)]
        if clusters and abs(ev[k] - clusters[-1][0]) <= 1e-7 * max(1.0, abs(ev[k])):
            clusters[-1][1].append(vec)
        else:
            clusters.append([ev[k], [vec]])
    out = []
    for val, vecs in clusters:
        basis = []
        for v in vecs:
            w = list(v)
            for b in basis:
                p = sum(x.conjugate() * y for x, y in zip(b, w))
                w = [y - p * x for x, y in zip(b, w)]
            nrm = math.sqrt(sum(abs(z) ** 2 for z in w))
            if nrm > 1e-6:
                basis.append([z / nrm for z in w])
        out.append((val, basis))
    return out


# ---------------------------------------------------------------------------------------------------------------
# groups and family representations
def _key(m):
    return tuple((round(z.real, 7) + 0.0, round(z.imag, 7) + 0.0) for r in m for z in r)


def closure(gens, cap=200):
    n = len(gens[0])
    e = [[complex(i == j) for j in range(n)] for i in range(n)]
    seen = {_key(e): e}
    front = [e]
    while front:
        nxt = []
        for a in front:
            for g in gens:
                c = mm(a, g)
                k = _key(c)
                if k not in seen:
                    seen[k] = c
                    nxt.append(c)
                    if len(seen) > cap:
                        return None
        front = nxt
    return list(seen.values())


def _c(m):
    return [[complex(z) for z in r] for r in m]


CYC = _c([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
DIAG_S = _c([[1, 0, 0], [0, -1, 0], [0, 0, -1]])
A5_R = _c([[-0.5, PHI / 2, -1 / PHI / 2], [PHI / 2, 1 / PHI / 2, -0.5], [-1 / PHI / 2, -0.5, -PHI / 2]])
A5P_R = _c([[-0.5, -1 / PHI / 2, PHI / 2], [-1 / PHI / 2, -PHI / 2, -0.5], [PHI / 2, -0.5, 1 / PHI / 2]])
IRREDUCIBLE_3 = {          # name: (generators, expected order)
    "A4": ([DIAG_S, CYC], 12),
    "S4": ([CYC, _c([[1, 0, 0], [0, 0, -1], [0, 1, 0]])], 24),
    "Delta(27)": ([CYC, _c([[1, 0, 0], [0, OMEGA, 0], [0, 0, OMEGA ** 2]])], 27),
    "Delta(54)": ([CYC, _c([[1, 0, 0], [0, OMEGA, 0], [0, 0, OMEGA ** 2]]), _c([[-1, 0, 0], [0, 0, -1], [0, -1, 0]])], 54),
    "A5 (3)": ([DIAG_S, CYC, A5_R], 60),
    "A5 (3')": ([DIAG_S, CYC, A5P_R], 60),
}
TWO_DIM = {
    "S3": ([_c([[OMEGA, 0], [0, OMEGA ** 2]]), _c([[0, 1], [1, 0]])], 6),
    "D4": ([_c([[0, -1], [1, 0]]), _c([[1, 0], [0, -1]])], 8),
    "Q8": ([_c([[1j, 0], [0, -1j]]), _c([[0, 1], [-1, 0]])], 8),
    "T'": ([_c([[1j, 0], [0, -1j]]), _c([[(1 + 1j) / 2, (1 + 1j) / 2], [(-1 + 1j) / 2, (1 - 1j) / 2]])], 24),
}


def _order(g):
    e = [[complex(i == j) for j in range(len(g))] for i in range(len(g))]
    p, k = g, 1
    while _key(p) != _key(e):
        p, k = mm(p, g), k + 1
    return k


def family_reps():
    """[(label, generators of F (3x3), group elements, expected order, homomorphism ok)]."""
    out = []
    for name, (gens, order) in IRREDUCIBLE_3.items():
        els = closure(gens)
        out.append({"label": f"{name}: 3", "group": name, "gens": gens, "elements": els, "order": order,
                    "closes": els is not None and len(els) == order})
    for name, (gens, order) in TWO_DIM.items():
        base = closure(gens)
        seen = set()
        for vals in itertools.product(*[[cmath.exp(2j * math.pi * k / _order(g)) for k in range(_order(g))]
                                        for g in gens]):
            g3 = [[[g[0][0], g[0][1], 0], [g[1][0], g[1][1], 0], [0, 0, v]] for g, v in zip(gens, vals)]
            els = closure(g3)
            if els is None or len(els) != len(base):
                continue                         # not a homomorphism: the 1 would enlarge the group
            key = tuple(round(cmath.phase(v), 6) for v in vals)
            if key in seen:
                continue
            seen.add(key)
            lab = ", ".join(f"{cmath.phase(v) / math.pi:+.2f}pi" for v in vals)
            out.append({"label": f"{name}: 2 + 1 ({lab})", "group": name, "gens": g3, "elements": els,
                        "order": order, "closes": len(base) == order})
    return out


# ---------------------------------------------------------------------------------------------------------------
# Sym^2(F): decomposition and intertwiners
SYM = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def sym_mat(v):
    m = [[complex(0)] * 3 for _ in range(3)]
    for (i, j), z in zip(SYM, v):
        if i == j:
            m[i][i] += z
        else:
            m[i][j] += z / math.sqrt(2)
            m[j][i] += z / math.sqrt(2)
    return m


def sym_vec(m):
    return [m[i][j] if i == j else (m[i][j] + m[j][i]) / math.sqrt(2) for i, j in SYM]


def rho6(g):
    """The action S -> g S g^T on Sym^2 in the orthonormal basis SYM (columns: images of the basis)."""
    cols = []
    for k in range(6):
        e = [complex(k == q) for q in range(6)]
        cols.append(sym_vec(mm(mm(g, sym_mat(e)), tr_(g))))
    return [[cols[c][r] for c in range(6)] for r in range(6)]


def decompose(fam, rng):
    """Isotypic parts of Sym^2(F): [{dim, mult, T: [[T_j^m matrices] for each copy j]}], and check numbers."""
    reps = [rho6(g) for g in fam["elements"]]
    x = [[complex(0)] * 6 for _ in range(6)]
    for i in range(6):
        for j in range(i, 6):
            z = complex(rng.uniform(-1, 1), rng.uniform(-1, 1) if i != j else 0)
            x[i][j], x[j][i] = z, z.conjugate()
    p = [[complex(0)] * 6 for _ in range(6)]
    for r in reps:
        q = mm(mm(r, x), dag(r))
        p = [[a + b / len(reps) for a, b in zip(ra, rb)] for ra, rb in zip(p, q)]
    spaces = [b for _, b in herm_eig(p)]
    chars, irreducible = [], True
    for sp in spaces:
        ch = [sum(sum(w[a].conjugate() * sum(r[a][b] * w[b] for b in range(6)) for a in range(6)) for w in sp)
              for r in reps]
        norm2 = sum(abs(c) ** 2 for c in ch) / len(reps)
        irreducible &= abs(norm2 - 1) < 1e-6
        chars.append(ch)
    groups = []
    for sp, ch in zip(spaces, chars):
        for gr in groups:
            if all(abs(a - b) < 1e-6 for a, b in zip(gr["char"], ch)):
                gr["count"] += 1
                break
        else:
            groups.append({"char": ch, "space": sp, "count": 1})
    parts, dev, null_ok = [], 0.0, True
    for gr in groups:
        sp = gr["space"]
        d = len(sp)

        def rho_w(r):
            return [[sum(sp[mp][a].conjugate() * sum(r[a][b] * sp[m][b] for b in range(6)) for a in range(6))
                     for m in range(d)] for mp in range(d)]
        rows = []
        for g in fam["gens"]:
            r6, rw = rho6(g), rho_w(rho6(g))
            for m in range(d):
                for a in range(6):
                    row = [complex(0)] * (6 * d)
                    for b in range(6):
                        row[6 * m + b] += r6[a][b]
                    for mp in range(d):
                        row[6 * mp + a] -= rw[mp][m]
                    rows.append(row)
        null = nullspace(rows, 6 * d)
        null_ok &= len(null) == gr["count"]
        copies = [[sym_mat(v[6 * m:6 * m + 6]) for m in range(d)] for v in null]
        for g, r in zip(fam["elements"], reps):
            rw = rho_w(r)
            for cp in copies:
                for m in range(d):
                    lhs = mm(mm(g, cp[m]), tr_(g))
                    rhs = [[sum(rw[mp][m] * cp[mp][i][j] for mp in range(d)) for j in range(3)] for i in range(3)]
                    dev = max(dev, max(abs(a - b) for ra, rb in zip(lhs, rhs) for a, b in zip(ra, rb)))
        parts.append({"dim": d, "mult": gr["count"], "T": copies,
                      "trivial": d == 1 and all(abs(c - 1) < 1e-6 for c in gr["char"])})
    total = sum(p_["dim"] * p_["mult"] for p_ in parts)
    return parts, {"irreducible": irreducible, "intertwiner_dev": dev, "null_dims_ok": null_ok, "total": total}


# ---------------------------------------------------------------------------------------------------------------
# a class: Higgs multiplets, their mass matrices, invariants, rank
def classes_of(parts):
    opts = [(k, kap) for k in range(len(parts)) for kap in (1, -3)]
    out = []
    for n in range(1, 4):
        for sub in itertools.combinations(opts, n):
            if sum(parts[k]["dim"] for k, _ in sub) <= 3:
                out.append([{"T": parts[k]["T"], "dim": parts[k]["dim"], "mult": parts[k]["mult"], "kappa": kap,
                             "part": k} for k, kap in sub])
    return out


def layout(cls):
    """Complex parameters: (kind, multiplet, index): y_j for j >= 1 (y_0 = 1), a_m, c_m."""
    lay = []
    for h, mul in enumerate(cls):
        lay += [("y", h, j) for j in range(1, mul["mult"])]
        lay += [("a", h, m) for m in range(mul["dim"])] + [("c", h, m) for m in range(mul["dim"])]
    return lay


def yukawas(cls, z):
    """Y_h^m = sum_j y_hj T_hj^m."""
    out = []
    for h, mul in enumerate(cls):
        ys = [complex(1)] + [z[("y", h, j)] for j in range(1, mul["mult"])]
        out.append([[[sum(ys[j] * mul["T"][j][m][r][c] for j in range(mul["mult"])) for c in range(3)]
                     for r in range(3)] for m in range(mul["dim"])])
    return out


def mass_matrices(cls, z):
    ys = yukawas(cls, z)
    mats = {s_: [[complex(0)] * 3 for _ in range(3)] for s_ in "ude"}
    for h, mul in enumerate(cls):
        for m in range(mul["dim"]):
            for s_, co in (("u", z[("a", h, m)]), ("d", z[("c", h, m)]), ("e", mul["kappa"] * z[("c", h, m)])):
                for r in range(3):
                    for c in range(3):
                        mats[s_][r][c] += co * ys[h][m][r][c]
    return mats, ys


def invariants(mats):
    hu, hd, he = (mm(mats[s_], dag(mats[s_])) for s_ in "ude")
    hu2, hd2, he2 = mm(hu, hu), mm(hd, hd), mm(he, he)

    def t(a):
        return (a[0][0] + a[1][1] + a[2][2]).real
    return [t(hu), t(hu2), det3(hu).real, t(hd), t(hd2), det3(hd).real, t(mm(hu, hd)), t(mm(hu2, hd)),
            t(mm(hu, hd2)), t(mm(hu2, hd2)), t(he), t(he2), det3(he).real]


def _z_of(lay, u):
    return {k: complex(u[2 * n], u[2 * n + 1]) for n, k in enumerate(lay)}


def numeric_rank(rows):
    a = [list(r) for r in rows]
    a = [[x / (max(abs(y) for y in r) or 1.0) for x in r] for r in a]
    rank, ncols = 0, len(a[0])
    for c in range(ncols):
        p = max(range(rank, len(a)), key=lambda i: abs(a[i][c]), default=None)
        if p is None or abs(a[p][c]) <= RANK_TOL:
            continue
        a[rank], a[p] = a[p], a[rank]
        for i in range(len(a)):
            if i != rank:
                f = a[i][c] / a[rank][c]
                a[i] = [x - f * y for x, y in zip(a[i], a[rank])]
        rank += 1
        if rank == len(a):
            break
    return rank


def structure(cls, rng):
    """Rank of the 13 invariants (largest over RANK_POINTS points), three nonzero masses, CP violation."""
    lay = layout(cls)
    best, masses, cp = 0, False, False
    for _ in range(RANK_POINTS):
        u = [rng.uniform(-1, 1) for _ in range(2 * len(lay))]
        f0 = invariants(mass_matrices(cls, _z_of(lay, u))[0])
        cols = []
        for d in range(len(u)):
            up, dn = list(u), list(u)
            up[d] += RANK_STEP
            dn[d] -= RANK_STEP
            fp = invariants(mass_matrices(cls, _z_of(lay, up))[0])
            fm = invariants(mass_matrices(cls, _z_of(lay, dn))[0])
            cols.append([(a - b) / (2 * RANK_STEP) for a, b in zip(fp, fm)])
        rows = [[cols[d][i] for d in range(len(u))] for i in range(13)]
        best = max(best, numeric_rank(rows))
        mats = mass_matrices(cls, _z_of(lay, u))[0]
        scale = {s_: max(abs(x) for r in mats[s_] for x in r) or 1.0 for s_ in "ude"}
        masses |= all(abs(det3(mats[s_])) > 1e-6 * scale[s_] ** 3 for s_ in "ude")
        hu, hd = mm(mats["u"], dag(mats["u"])), mm(mats["d"], dag(mats["d"]))
        com = [[a - b for a, b in zip(ra, rb)] for ra, rb in zip(mm(hu, hd), mm(hd, hu))]
        cs = max(abs(x) for r in com for x in r) or 1.0
        cp |= abs(det3(com).imag) > 1e-9 * cs ** 3
    return {"rank": best, "relations": 13 - best, "masses": masses, "cp": cp, "parameters": 2 * len(lay)}


def abelian_class(fields):
    """Part E's abelian class as coordinate-matrix multiplets: each field one singlet with one copy per entry."""
    out = []
    for sup, kap in fields:
        cps = []
        for i, j in sup:
            m = [[complex(0)] * 3 for _ in range(3)]
            m[i][j] = m[j][i] = complex(1)
            cps.append([m])
        out.append({"T": cps, "dim": 1, "mult": len(cps), "kappa": kap, "part": None})
    return out


# ---------------------------------------------------------------------------------------------------------------
# the fit (Part E4's, with the class's own matrices)
def fit_class(cls, rank, ms, v_t, seed, starts, polish, kicks):
    tol = S.num("yukawa_fit_mass_rel")
    lay = layout(cls)
    j_t = (v_t[0][1] * v_t[1][2] * v_t[0][2].conjugate() * v_t[1][1].conjugate()).imag
    targets = {"V_us": abs(v_t[0][1]), "V_cb": abs(v_t[1][2]), "V_ub": abs(v_t[0][2])}

    def zs(u):
        return {key: cmath.rect(math.exp(u[2 * n]), u[2 * n + 1]) for n, key in enumerate(lay)}

    def observables(u):
        mats, _ = mass_matrices(cls, zs(u))
        out, vecs = {}, {}
        for s_ in "ude":
            h = S._mm_dag(mats[s_])
            ev = S._herm3_eigvals(h)
            out[s_] = [math.sqrt(max(e_, 0)) for e_ in ev]
            if s_ != "e":
                vecs[s_] = [S._herm3_eigvec(h, e_) for e_ in ev]
        v = [[sum(vecs["u"][i][k].conjugate() * vecs["d"][j][k] for k in range(3)) for j in range(3)]
             for i in range(3)]
        out.update({"V_us": abs(v[0][1]), "V_cb": abs(v[1][2]), "V_ub": abs(v[0][2]),
                    "J": (v[0][1] * v[1][2] * v[0][2].conjugate() * v[1][1].conjugate()).imag})
        return out

    def resid(u):
        o = observables(u)
        r = [math.log(o[s_][i] / ms[s_][i]) / tol for s_ in "ude" for i in range(3)]
        r += [math.log(o[k_] / targets[k_]) / tol for k_ in ("V_us", "V_cb", "V_ub")]
        r.append((o["J"] - j_t) / (tol * abs(j_t)))
        return r
    rng = S._UniformStream(seed)
    lu = (math.log(ms["u"][0]), math.log(ms["u"][2]))
    ld = (math.log(ms["d"][0]), math.log(ms["d"][2]))
    ly = (math.log(ms["d"][0] / ms["u"][2]), math.log(ms["d"][2] / ms["u"][0]))
    starts_u = []
    for _ in range(starts):
        u0 = []
        for kind, _, _ in lay:
            lo, hi = {"a": lu, "c": ld, "y": ly}[kind]
            u0 += [rng.uniform(lo, hi), rng.uniform(0, 2 * math.pi)]
        starts_u.append(u0)
    iters = int(S.num("so10_texture_fit_iters"))
    found = sorted(((c, u) for u, c in (S._levenberg_marquardt(resid, u0, iters) for u0 in starts_u)),
                   key=lambda t: t[0])
    best = found[0] if found else (math.inf, None)
    for c0, u0 in found[:polish]:
        cur = (c0, u0)
        for _ in range(kicks):
            u, c = S._levenberg_marquardt(resid, [v_ + rng.uniform(-1, 1) for v_ in cur[1]], iters)
            if c < cur[0]:
                cur = (c, u)
        if cur[0] < best[0]:
            best = cur
    verdict = S._joint_verdict(best[0], 13, rank)
    worst = None
    if best[1] is not None and math.isfinite(best[0]):
        r_ = resid(best[1])
        names = [f"m_{s_}{i + 1}" for s_ in "ude" for i in range(3)] + ["V_us", "V_cb", "V_ub", "J"]
        worst = max(zip((abs(x_) for x_ in r_), names))
    return {"chi2": best[0], "verdict": verdict, "worst": worst, "u": best[1], "z": zs(best[1]) if best[1] else None}


# ---------------------------------------------------------------------------------------------------------------
# H3: neutrinos at a survivor's best fit
def neutrino_test(cls, z, x):
    p_no = S.nu_params(x, "NO")
    data = {"s12sq": (p_no["s12sq"], S.sig("nu_s12sq")), "s13sq": (p_no["s13sq"], S.sig("nu_s13sq_NO")),
            "s23sq": (p_no["s23sq"], S.sig("nu_s23sq_NO"))}
    r_meas = p_no["dm21"] / p_no["dm3l"]
    r_sig = r_meas * math.hypot(S.sig("nu_dm21") / p_no["dm21"], S.sig("nu_dm3l_NO") / p_no["dm3l"])
    mats, ys = mass_matrices(cls, z)
    comps = [(h, m) for h, mul in enumerate(cls) if mul["kappa"] == -3 for m in range(mul["dim"])]
    if not comps:
        return {"type II": None, "type I": None, "n126": 0}
    md = [[sum(cls[h]["kappa"] * z[("a", h, m)] * ys[h][m][r][c] for h, mul in enumerate(cls)
               for m in range(mul["dim"])) for c in range(3)] for r in range(3)]
    he = S._mm_dag(mats["e"])
    ue = [S._herm3_eigvec(he, e_) for e_ in S._herm3_eigvals(he)]

    def mnu(t, kind):
        y126 = [[sum(t[k] * ys[h][m][r][c] for k, (h, m) in enumerate(comps)) for c in range(3)] for r in range(3)]
        if kind == "II":
            return y126
        return mm(mm(md, inv3(y126)), tr_(md))

    def obs(t, kind):
        mn = mnu(t, kind)
        hn = S._mm_dag(mn)
        en = S._herm3_eigvals(hn)
        un = [S._herm3_eigvec(hn, e_) for e_ in en]
        pm = [[sum(ue[i][k].conjugate() * un[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
        ang = S.pmns_angles(pm)
        ratio = (en[1] - en[0]) / (en[2] - en[0])
        return ang, ratio

    def resid(u, kind):
        t = [complex(1)] + [cmath.rect(math.exp(u[2 * k]), u[2 * k + 1]) for k in range((len(u)) // 2)]
        ang, ratio = obs(t, kind)
        r = [(ang[k_] - v_) / s_ for k_, (v_, s_) in data.items()]
        r.append((ratio - r_meas) / r_sig)
        return r
    out = {"n126": len(comps)}
    n_free = 2 * (len(comps) - 1)
    rng = S._UniformStream(SEED + 3)
    for kind in ("II", "I"):
        best = (math.inf, None)
        tries = 1 if n_free == 0 else int(S.num("so10_texture_fit_starts"))
        for _ in range(tries):
            u0 = [v_ for _ in range(len(comps) - 1) for v_ in (rng.uniform(-3, 3), rng.uniform(0, 2 * math.pi))]
            try:
                if n_free == 0:
                    c = sum(v_ * v_ for v_ in resid([], kind))
                    u = []
                else:
                    u, c = S._levenberg_marquardt(lambda y_: resid(y_, kind), u0, int(S.num("so10_texture_fit_iters")))
            except (ZeroDivisionError, ValueError, OverflowError, TypeError):
                continue
            if c < best[0]:
                best = (c, u)
        v_ = S._joint_verdict(best[0], 4, n_free)
        ang = None
        if best[1] is not None:
            t = [complex(1)] + [cmath.rect(math.exp(best[1][2 * k]), best[1][2 * k + 1]) for k in range(len(best[1]) // 2)]
            ang = obs(t, kind)
        out["type " + kind] = {"chi2": best[0], "verdict": v_, "free": n_free, "obs": ang,
                               "predicts": v_["survives"] and n_free < 4}
    return out


# ---------------------------------------------------------------------------------------------------------------
def main():
    t0 = time.perf_counter()
    rng = S._UniformStream(SEED)
    steps = int(S.NUMERICS["rg_steps_per_efold"])
    grid = int(S.NUMERICS["phase_grid"])
    S._derived_vub_over_vcb()
    x = S._float_inputs()
    runner = S.FlavourRunner(x, steps)
    flav = S.run_flavour([runner.mt_msbar], steps, grid)
    flav["evaluation_scales"] = [runner.mt_msbar]
    defs = S.so10_chains()
    ch = defs["PS+15"]
    q = S.solve_chain(dict(defs["PS"], step=(1.0, ch["b1"], ch["b2"]), sm_step=ch["sm_step"]), x, 2)
    m_i = q["M_I"]
    y15 = S.yukawas_at_scale(flav, m_i)
    ms, v_t = y15["masses"], y15["V"]

    w = print
    bar = "=" * 78
    w(bar)
    w("THEORY SIM: A NON-ABELIAN FAMILY SYMMETRY FOR SO(10)'s FLAVOUR (Part E, generalized)")
    w(bar)
    w(f"PS+15's two-loop M_I = {m_i:.3e} GeV; the data: SM running of the masses and mixing to M_I (Part E5's).")
    w("")
    # ---- structure
    fams = family_reps()
    all_classes, struct_rows, checks = [], [], []
    dec_ok = {"irreducible": True, "dev": 0.0, "null": True, "total": True}
    for fam in fams:
        if not fam["closes"]:
            struct_rows.append((fam["label"], "group does not close", 0, 0, 0))
            continue
        parts, chk = decompose(fam, rng)
        dec_ok["irreducible"] &= chk["irreducible"]
        dec_ok["dev"] = max(dec_ok["dev"], chk["intertwiner_dev"])
        dec_ok["null"] &= chk["null_dims_ok"]
        dec_ok["total"] &= chk["total"] == 6
        cls_list = classes_of(parts)
        n_v = n_p = 0
        for cls in cls_list:
            st = structure(cls, rng)
            viable = st["masses"] and st["cp"]
            n_v += viable
            if viable and st["relations"] > 0:
                n_p += 1
                all_classes.append({"family": fam["label"], "cls": cls, "struct": st})
        dec = " + ".join(f"{p_['mult']}x{p_['dim']}" + ("(1)" if p_["trivial"] else "") for p_ in parts)
        struct_rows.append((fam["label"], dec, len(cls_list), n_v, n_p))
    w("STRUCTURE (no data): Sym^2(F) into irreducibles (multiplicity x dimension; (1) the trivial one), the classes")
    w("(Higgs multiplets, at most three doublets), the viable ones (three masses per sector, CP violation), and the")
    w("predictive ones (at least one relation among the 13 observables).")
    w(f"  {'family representation':40s} {'Sym^2(F)':22s} {'classes':>8s} {'viable':>7s} {'predictive':>11s}")
    for lab, dec, n_c, n_v, n_p in struct_rows:
        w(f"  {lab:40s} {dec:22s} {n_c:8d} {n_v:7d} {n_p:11d}")
    w(f"  In all: {len(all_classes)} viable predictive classes.")
    h1 = len(all_classes) > 0
    w(f"  H1 (structure): {'some non-abelian class is viable and predictive' if h1 else 'no class is viable and predictive'}.")
    w("")

    def describe(c_):
        names = []
        for mul in c_["cls"]:
            names.append(f"{'10' if mul['kappa'] == 1 else '126b'}[part {mul['part']}: {mul['mult']}x{mul['dim']}]")
        return f"{c_['family']}; " + ", ".join(names)

    # ---- control
    triv = [{"T": [[sym_mat([complex(k == q_) for q_ in range(6)])] for k in range(6)], "dim": 1, "mult": 6,
             "kappa": kap, "part": "all"} for kap in (1, -3)]
    st_c = structure(triv, rng)
    full = (int(S.num("so10_texture_fit_starts")), int(S.num("so10_texture_fit_polish")),
            int(S.num("so10_texture_fit_kicks")))
    ctrl = fit_class(triv, st_c["rank"], ms, v_t, SEED + 1, *full)
    control_ok = ctrl["chi2"] < CONTROL_CHI2
    w("CONTROL: the minimal 10 + 126 (trivial group, both on all of Sym^2), Part E4's full budget:")
    w(f"  rank {st_c['rank']} ({st_c['relations']} relations); chi^2 = {ctrl['chi2']:.3g} "
      f"({'reaches the data' if control_ok else 'DOES NOT reach the data: the fit is not trustworthy'})")
    w("")
    # ---- stage 1
    seed0 = SEED + 100

    def stage1(k):
        c_ = all_classes[k]
        return fit_class(c_["cls"], c_["struct"]["rank"], ms, v_t, seed0 + k, STAGE1_STARTS, 0, 0)
    fits1 = S._parallel_map(stage1, len(all_classes))
    for c_, f_ in zip(all_classes, fits1):
        c_["fit1"] = {k_: f_[k_] for k_ in ("chi2", "verdict", "worst")}
    ranked = sorted(range(len(all_classes)), key=lambda k: all_classes[k]["fit1"]["chi2"])
    w(f"STAGE 1: every viable predictive class, {STAGE1_STARTS} starts each, no polish ({len(all_classes)} classes). "
      "The 25 closest:")
    w(f"  {'class':66s} {'rel':>3s} {'chi^2':>10s} {'sigma':>7s}  worst")
    for k in ranked[:25]:
        c_ = all_classes[k]
        f_ = c_["fit1"]
        wst = f"{f_['worst'][1]} ({f_['worst'][0]:.0f} tol)" if f_["worst"] else "-"
        w(f"  {describe(c_)[:66]:66s} {c_['struct']['relations']:3d} {f_['chi2']:10.3g} "
          f"{f_['verdict']['n_sigma']:7.1f}  {wst}")
    w("")
    # ---- stage 2
    top = ranked[:STAGE2_CLASSES]

    def stage2(i):
        k = top[i]
        c_ = all_classes[k]
        return fit_class(c_["cls"], c_["struct"]["rank"], ms, v_t, seed0 + 10000 + k, *full)
    fits2 = S._parallel_map(stage2, len(top))
    w(f"STAGE 2: the {len(top)} closest refitted with Part E4's full budget ({full[0]} starts, polish {full[1]}, kicks {full[2]}):")
    w(f"  {'class':66s} {'rel':>3s} {'chi^2':>10s} {'sigma':>7s}  worst")
    survivors = []
    for k, f_ in zip(top, fits2):
        c_ = all_classes[k]
        c_["fit2"] = f_
        wst = f"{f_['worst'][1]} ({f_['worst'][0]:.0f} tol)" if f_["worst"] else "-"
        w(f"  {describe(c_)[:66]:66s} {c_['struct']['relations']:3d} {f_['chi2']:10.3g} "
          f"{f_['verdict']['n_sigma']:7.1f}  {wst}")
        if f_["verdict"]["survives"]:
            survivors.append(c_)
    stage1_surv = [c_ for c_ in all_classes if c_["fit1"]["verdict"]["survives"]]
    h2 = bool(survivors) or bool(stage1_surv)
    w("")
    w("H2 (the test): " + (f"{len(survivors) + len([c_ for c_ in stage1_surv if c_ not in survivors])} class(es) "
                           "reach the data within 3 sigma: DERIVES their relations." if h2 else
                           "no viable predictive class reaches the data within 3 sigma: EXCLUDED."))
    if not h2 and all_classes:
        best = min(all_classes, key=lambda c_: c_.get("fit2", c_["fit1"])["chi2"])
        f_ = best.get("fit2", best["fit1"])
        w(f"  Closest: {describe(best)}: {f_['verdict']['n_sigma']:.1f} sigma, worst {f_['worst'][1] if f_['worst'] else '-'}.")
    w("")
    # ---- H3
    h3_any, predicts_nu = False, False
    if h2:
        w("H3 (neutrinos, at each survivor's best fit):")
        for c_ in survivors + [c_ for c_ in stage1_surv if c_ not in survivors]:
            f_ = c_.get("fit2") or fit_class(c_["cls"], c_["struct"]["rank"], ms, v_t, SEED + 7, *full)
            nt = neutrino_test(c_["cls"], f_["z"], x)
            if nt["n126"] == 0:
                w(f"  {describe(c_)}: no 126-bar, no renormalizable seesaw: fails H3.")
                continue
            for kind in ("type II", "type I"):
                r_ = nt[kind]
                ok = r_["verdict"]["survives"]
                h3_any |= ok
                predicts_nu |= r_["predicts"]
                ang = r_["obs"]
                txt = (f"s12^2 {ang[0]['s12sq']:.3f}, s13^2 {ang[0]['s13sq']:.4f}, s23^2 {ang[0]['s23sq']:.3f}, "
                       f"ratio {ang[1]:.4f}" if ang else "-")
                w(f"  {describe(c_)}: {kind}, {r_['free']} free: chi^2 {r_['chi2']:.3g}, "
                  f"{r_['verdict']['n_sigma']:.1f} sigma ({'passes' if ok else 'fails'}); {txt}")
        w("")
    if not control_ok:
        overall = "INCONCLUSIVE (the control does not reach the data)"
    elif not h2:
        overall = "EXCLUDED"
    elif h3_any:
        overall = "DERIVES FLAVOUR" + (" (and predicts the neutrinos)" if predicts_nu else "")
    else:
        overall = "DERIVES QUARK-LEPTON RELATIONS ONLY"
    w(f"VERDICT: {overall}")
    w("")
    # ---- self-checks
    orders_ok = all(f_["closes"] for f_ in fams)
    checks.append(("(a) every group closes to its order (6, 8, 8, 24, 12, 24, 27, 54, 60, 60) and every 1 of 2 + 1 is a "
                   "homomorphism", orders_ok, f"{len(fams)} family representations"))
    checks.append(("(b) Sym^2(F) splits into irreducibles; the intertwiners hold on every group element; null-space "
                   "dimensions equal the multiplicities; dimensions sum to 6",
                   dec_ok["irreducible"] and dec_ok["null"] and dec_ok["total"] and dec_ok["dev"] < 1e-9,
                   f"max deviation {dec_ok['dev']:.1e}"))
    e1 = [([(0, 0), (0, 1), (1, 1), (2, 2)], [(0, 2), (1, 2)], 10), ([(0, 0), (0, 1), (1, 1)], [(0, 2), (1, 2)], 8),
          ([(0, 0), (1, 2)], [(0, 1)], 6)]
    got = [structure(abelian_class([(a_, 1), (b_, 1)]), rng)["rank"] for a_, b_, _ in e1]
    checks.append(("(c) the numerical rank reproduces Part E1's exact ranks (Z_2: 10, Z_3: 8, Z_4: 6)",
                   got == [r_ for _, _, r_ in e1], f"got {got}"))
    checks.append(("(d) the control (minimal 10 + 126) reaches the data", control_ok, f"chi^2 {ctrl['chi2']:.2g}"))
    w("SELF-CHECKS")
    for name, ok, det in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name} ({det})")
    w(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    w(f"Elapsed: {time.perf_counter() - t0:.1f} s")
    return 0 if all(ok for _, ok, _ in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
