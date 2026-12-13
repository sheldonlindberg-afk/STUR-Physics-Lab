"""Modular forms and polyharmonic Maass forms of level 3 (Gamma_3 = A4) and level 4 (Gamma_4 = S4), for
theory/ps15_modular_symmetry.py: every multiplet of weight k = -4, -2, 0, 2, 4, 6, 8, 10, evaluated with its first
derivatives in x = Re tau and y = Im tau, and the Yukawa couplings each weight allows.

SOURCES. Qu and Ding, "Non-holomorphic modular flavor symmetry", arXiv:2406.02527 (JHEP 2024): the framework (the
Yukawa couplings of a non-supersymmetric theory are polyharmonic Maass forms of level N, of any integer weight), the
representation matrices of A4 and S4 in the T-diagonal basis where S and T are symmetric and unitary (their Eqs.
(C.22), (C.39)), the weight-2 forms (A4: Eqs. (C.26)-(C.28), from the eta function; S4: Eqs. (C.41)-(C.43), from
Jacobi theta functions), the modified Eisenstein series E2hat (their Eq. (2.16)), and the lift of a weight 2 - k
modular-form multiplet to a weight k <= 0 polyharmonic Maass form multiplet (their Eq. (2.47)). Their printed
constant terms of the lifted forms (Eqs. (C.32)-(C.37), (C.46)-(C.54)) are not used: they are a check (the
constant is computed here from modularity).

WHAT IS COMPUTED, NOT COPIED.
  - Holomorphic forms of weight k >= 4: every monomial of degree k/2 in the weight-2 components (the ring is
    generated in weight 2 at these levels for even k; the dimension, k + 1 at level 3 and 2k + 1 at level 4, is
    checked), with S acting by substituting rho(S) into the monomial (exact polynomial algebra) and the result
    expressed in a basis of independent monomials through their q-expansions.
  - The multiplets: for each irreducible representation r, the real solutions X of rho_M(S)^T X = X rho_r(S) with
    X's columns supported on the right T eigenvalue (Hom(r, M)); no Clebsch-Gordan table is transcribed.
  - The lifts for k = 0, -2, -4 of the weight 2 - k multiplets whose first component has a constant term (the
    others are cusp forms and cannot be lifted); where a representation occurs twice (weight 6: A4's and S4's
    triplet), the combination that lifts is the one whose lift is modular, solved for together with the constant
    term from the S transformation at sample points.
Series are truncated at q^NQ (|q| <= exp(-sqrt(3) pi) = 0.0043 in the fundamental domain).
"""
import cmath
import math
from typing import Dict, List, Tuple

import numpy as np

NQ = 30
SQ2, SQ3 = math.sqrt(2.0), math.sqrt(3.0)
W3 = cmath.exp(2j * math.pi / 3)
WEIGHTS = (-4, -2, 0, 2, 4, 6, 8, 10)


# ---------------------------------------------------------------------------------------------------------------------
# the groups (Qu-Ding (C.22), (C.39)); T is diagonal, entries exp(2 pi i c/L) with c recorded

def irreps(level: int) -> Dict[str, Dict]:
    if level == 3:
        s3 = np.array([[-1, 2, 2], [2, -1, 2], [2, 2, -1]], float) / 3
        return {"1": {"S": np.eye(1), "c": [0]}, "1'": {"S": np.eye(1), "c": [1]}, "1''": {"S": np.eye(1), "c": [2]},
                "3": {"S": s3, "c": [0, 1, 2]}}
    s2 = np.array([[-1, SQ3], [SQ3, 1]]) / 2
    s3 = np.array([[0, SQ2, SQ2], [SQ2, -1, 1], [SQ2, 1, -1]]) / 2
    return {"1": {"S": np.eye(1), "c": [0]}, "1'": {"S": -np.eye(1), "c": [2]}, "2": {"S": s2, "c": [0, 2]},
            "3": {"S": s3, "c": [0, 1, 3]}, "3'": {"S": -s3, "c": [2, 3, 1]}}


def t_matrix(c, level):
    return np.diag([cmath.exp(2j * math.pi * x / level) for x in c])


def group_elements(rep: Dict, level: int) -> List[np.ndarray]:
    s, t = rep["S"].astype(complex), t_matrix(rep["c"], level)
    els = [np.eye(len(rep["c"]), dtype=complex)]
    frontier = list(els)
    while frontier:
        new = []
        for g in frontier:
            for h in (s, t):
                x = g @ h
                if not any(np.allclose(x, e, atol=1e-9) for e in els):
                    els.append(x)
                    new.append(x)
        frontier = new
    return els


# ---------------------------------------------------------------------------------------------------------------------
# q-series in t = q^(1/L), as numpy arrays of coefficients of t^0 .. t^(L NQ)

def _mul(a, b):
    return np.convolve(a, b)[:len(a)]


def _inv(a):
    out = np.zeros_like(a)
    out[0] = 1 / a[0]
    for m in range(1, len(a)):
        out[m] = -np.dot(a[1:m + 1], out[m - 1::-1][:m]) / a[0]
    return out


def _euler(step, n):
    out = np.zeros(n)
    out[0] = 1.0
    k = 1
    while step * k < n:
        f = np.zeros(n)
        f[0], f[step * k] = 1.0, -1.0
        out = _mul(out, f)
        k += 1
    return out


def _shift(a, m):
    out = np.zeros_like(a)
    out[m:] = a[:len(a) - m]
    return out


def weight2(level: int) -> Tuple[List[np.ndarray], List[str]]:
    """The weight-2 components and the representation each block carries."""
    n = level * NQ + 1
    if level == 3:
        p1, p3, p9 = _euler(1, n), _euler(3, n), _euler(9, n)
        r3 = _mul(_mul(_mul(p9, p9), p9), _inv(p3))
        theta = 3 * SQ2 * _shift(r3, 1)
        eps = -(3 * _shift(r3, 1) + _mul(_mul(_mul(p1, p1), p1), _inv(p3)))
        return [_mul(eps, eps), SQ2 * _mul(theta, eps), -_mul(theta, theta)], ["3"]
    th1, th2 = np.zeros(n), np.zeros(n)
    m = 0
    while 4 * m * m < n:
        th1[4 * m * m] += 1 if m == 0 else 2
        m += 1
    m = 0
    while (2 * m + 1) ** 2 < n:
        th2[(2 * m + 1) ** 2] -= 2
        m += 1
    pw = {}
    for i in range(5):
        for j in range(5):
            if i + j == 4:
                x = np.zeros(n)
                x[0] = 1.0
                for _ in range(i):
                    x = _mul(x, th1)
                for _ in range(j):
                    x = _mul(x, th2)
                pw[(i, j)] = x
    return [pw[(4, 0)] + pw[(0, 4)], -2 * SQ3 * pw[(2, 2)], pw[(4, 0)] - pw[(0, 4)], 2 * SQ2 * pw[(3, 1)],
            2 * SQ2 * pw[(1, 3)]], ["2", "3"]


def weight2_s(level):
    reps = irreps(level)
    blocks = weight2(level)[1]
    n = sum(len(reps[b]["c"]) for b in blocks)
    s = np.zeros((n, n))
    o = 0
    for b in blocks:
        d = len(reps[b]["c"])
        s[o:o + d, o:o + d] = reps[b]["S"]
        o += d
    c = sum((reps[b]["c"] for b in blocks), [])
    return s, c


# ---------------------------------------------------------------------------------------------------------------------
# a function: holomorphic series in t, plus non-holomorphic terms coef * Gamma(s, A y) * t^m and coef * y^p

class Fn:
    __slots__ = ("hol", "gam", "ypow", "name")

    def __init__(self, hol, gam=(), ypow=(), name=""):
        self.hol, self.gam, self.ypow, self.name = np.asarray(hol, float), list(gam), list(ypow), name

    def scaled(self, f):
        return Fn(self.hol * f, [(c * f, s, a, m) for c, s, a, m in self.gam], [(c * f, p) for c, p in self.ypow],
                  self.name)

    def plus(self, o, f=1.0):
        return Fn(self.hol + f * o.hol, self.gam + [(c * f, s, a, m) for c, s, a, m in o.gam],
                  self.ypow + [(c * f, p) for c, p in o.ypow], self.name)


def _ginc(s, z):
    """Gamma(s, z) for integer s >= 1, and its derivative in z."""
    tot, term = 0.0, 1.0
    for j in range(s):
        if j:
            term *= z / j
        tot += term
    f = math.factorial(s - 1)
    return f * math.exp(-z) * tot, -(z ** (s - 1)) * math.exp(-z)


def evaluate(fns: List[Fn], tau: complex, level: int):
    """Values and derivatives d/dx, d/dy of every function at tau."""
    n = len(fns[0].hol)
    m = np.arange(n)
    t = cmath.exp(2j * math.pi * tau / level)
    pw = np.empty(n, complex)
    pw[0] = 1.0
    for k in range(1, n):
        pw[k] = pw[k - 1] * t
    hol = np.array([f.hol for f in fns])
    val = hol @ pw
    dx = hol @ (pw * (2j * math.pi * m / level))
    dy = hol @ (pw * (-2 * math.pi * m / level))
    y = tau.imag
    for i, f in enumerate(fns):
        for c, s, a, mm in f.gam:
            g, dg = _ginc(s, a * y)
            e = cmath.exp(2j * math.pi * mm * tau / level)
            val[i] += c * g * e
            dx[i] += c * g * e * (2j * math.pi * mm / level)
            dy[i] += c * (a * dg * e + g * e * (-2 * math.pi * mm / level))
        for c, p in f.ypow:
            val[i] += c * y ** p
            dy[i] += c * p * y ** (p - 1)
    return val, dx, dy


# ---------------------------------------------------------------------------------------------------------------------
# holomorphic modules and their multiplets

def _poly_mul(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            out[k] = out.get(k, 0.0) + va * vb
    return out


def _monomials(nv, deg):
    if nv == 1:
        return [(deg,)]
    return [(i,) + r for i in range(deg, -1, -1) for r in _monomials(nv - 1, deg - i)]


def _scale(n, level):
    return 0.6 ** (np.arange(n) / level)


def holomorphic_module(level: int, k: int):
    """A basis of independent monomials of weight k, their series, T classes and rho(S) on them."""
    comps, _ = weight2(level)
    s2, c2 = weight2_s(level)
    nv, n = len(comps), len(comps[0])
    cache = {}

    def series(mono):
        if mono not in cache:
            x = np.zeros(n)
            x[0] = 1.0
            for i, e in enumerate(mono):
                for _ in range(e):
                    x = _mul(x, comps[i])
            cache[mono] = x
        return cache[mono]
    monos = _monomials(nv, k // 2)
    sc = _scale(n, level)
    basis, mat = [], np.zeros((0, n))
    for mo in monos:
        v = series(mo) * sc
        if mat.shape[0]:
            coef, *_ = np.linalg.lstsq(mat.T, v, rcond=None)
            r = v - mat.T @ coef
        else:
            r = v
        if np.linalg.norm(r) > 1e-8 * np.linalg.norm(v):
            basis.append(mo)
            mat = np.vstack([mat, v])
    # lin[i] is the image of component i: sum_j S_ij Y_j, as a polynomial
    lin = [{tuple(1 if jj == j else 0 for jj in range(nv)): s2[i][j] for j in range(nv) if s2[i][j] != 0}
           for i in range(nv)]
    rs = np.zeros((len(basis), len(basis)))
    worst = 0.0
    for b, mo in enumerate(basis):
        poly = {tuple([0] * nv): 1.0}
        for i, e in enumerate(mo):
            for _ in range(e):
                poly = _poly_mul(poly, lin[i])
        v = sum(c * series(m_) for m_, c in poly.items()) * sc
        coef, *_ = np.linalg.lstsq(mat.T, v, rcond=None)
        worst = max(worst, np.linalg.norm(v - mat.T @ coef) / max(np.linalg.norm(v), 1e-300))
        rs[b] = coef
    cls = [sum(e * c2[i] for i, e in enumerate(mo)) % level for mo in basis]
    return {"monos": basis, "series": [series(m_) for m_ in basis], "S": rs, "c": cls, "resid": worst}


def multiplets(mod, level: int, k: int):
    """Decompose a module (series, S, classes) into multiplets of the irreducible representations: real X with
    S^T X = X rho_r(S)^T (f(S tau) = tau^k S f(tau), multiplet Y = X^T f) and column i supported on class c_i."""
    reps = irreps(level)
    nb = len(mod["series"])
    out = []
    for lab, r in reps.items():
        d = len(r["c"])
        idx = [(b, i) for i in range(d) for b in range(nb) if mod["c"][b] == r["c"][i]]
        if not idx:
            continue
        pos = {bi: n_ for n_, bi in enumerate(idx)}
        rows = []
        for b in range(nb):
            for i in range(d):
                row = np.zeros(len(idx))
                for bb in range(nb):                       # (S^T X)_{b i} = sum_bb S[bb, b] X[bb, i]
                    if (bb, i) in pos:
                        row[pos[(bb, i)]] += mod["S"][bb, b]
                for j in range(d):                         # (X rho^T)_{b i} = sum_j X[b, j] rho[i, j]
                    if (b, j) in pos:
                        row[pos[(b, j)]] -= r["S"][i, j]
                rows.append(row)
        a = np.array(rows)
        _, sv, vt = np.linalg.svd(a)
        null = [vt[j] for j in range(len(idx)) if j >= len(sv) or sv[j] < 1e-9 * max(sv.max(), 1)]
        for v in null:
            x = np.zeros((nb, d))
            for (b, i), n_ in pos.items():
                x[b, i] = v[n_]
            comps = [sum(x[b, i] * mod["series"][b] for b in range(nb)) for i in range(d)]
            out.append({"rep": lab, "comps": comps, "k": k})
    return out


def _real_span(vs):
    """A real basis of the span of the given real vectors (orthonormal)."""
    if not vs:
        return []
    a = np.array(vs)
    u, sv, vt = np.linalg.svd(a, full_matrices=False)
    return [vt[j] for j in range(len(sv)) if sv[j] > 1e-9 * sv[0]]


def _orient(mult):
    """Normalize a multiplet: first component's constant term 1 when it has one, else its largest leading
    coefficient 1 (sign and scale are free)."""
    c0 = mult["comps"][0]
    lead = c0[0] if abs(c0[0]) > 1e-9 * max(np.abs(c0).max(), 1e-300) else c0[np.nonzero(np.abs(c0) > 1e-12)[0][0]]
    mult["comps"] = [x / lead for x in mult["comps"]]
    return mult


# ---------------------------------------------------------------------------------------------------------------------
# lifts to weight k <= 0 (Qu-Ding Eq. (2.47))

def _lift_raw(comps, cl, level, k):
    """The lift with the constant c+_1(0) = 0 and the factor b1(0)/a1(0) replaced by 1 (linear in the multiplet)."""
    n = len(comps[0])
    L = level
    a = lambda i, nn: comps[i][cl[i] + L * nn] if cl[i] + L * nn < n else 0.0
    sig = [next(j for j in range(len(cl)) if (cl[i] + cl[j]) % L == 0) for i in range(len(cl))]
    b = lambda i, nn: (a(0, nn) if i == 0 else (a(sig[i], nn - 1) if nn >= 1 else 0.0))
    fk = math.factorial(-k)
    out = []
    nmax = NQ - 1
    for i in range(len(cl)):
        hol = np.zeros(n)
        gam, yp = [], []
        r = cl[i] / L
        if i == 0:
            yp.append((b(0, 0) / (1 - k), 1 - k))
            for nn in range(1, nmax):
                hol[L * nn] += -(4 * math.pi * nn) ** (k - 1) * (-1) ** k * fk * a(0, nn)
                if b(0, nn):
                    gam.append((-(4 * math.pi * nn) ** (k - 1) * b(0, nn), 1 - k, 4 * math.pi * nn, -L * nn))
        else:
            for nn in range(0, nmax):
                if cl[i] + L * nn < n:
                    hol[cl[i] + L * nn] += (-4 * math.pi * (nn + r)) ** (k - 1) * fk * a(i, nn)
            for nn in range(1, nmax):
                if b(i, nn):
                    gam.append((-(4 * math.pi * (nn - r)) ** (k - 1) * b(i, nn), 1 - k, 4 * math.pi * (nn - r),
                                cl[i] - L * nn))
        out.append(Fn(hol, gam, yp))
    return out


SAMPLE = [1.05 * cmath.exp(1j * math.radians(a_)) for a_ in (64, 75, 83, 90, 97, 106, 116)]


def _s_resid_terms(fns, rep, level, k):
    """For each sample tau: F(S tau) - tau^k rho(S) F(tau), as a flat complex vector (linear in the functions)."""
    out = []
    for tau in SAMPLE:
        v1, _, _ = evaluate(fns, -1 / tau, level)
        v0, _, _ = evaluate(fns, tau, level)
        out.append(v1 - tau ** k * (rep["S"] @ v0))
    return np.concatenate(out)


def lift(mults, level, k):
    """Lift the weight 2 - k multiplets of one representation (one or two copies) to weight k. Returns the lifted
    multiplets (as Fn lists) with their S-residuals, constants and (for two copies) the combination."""
    rep = irreps(level)[mults[0]["rep"]]
    cl = rep["c"]
    one = Fn(np.zeros(len(mults[0]["comps"][0])))
    e1 = [Fn(np.eye(1, len(one.hol), 0)[0])] + [one] * (len(cl) - 1)
    raws = [_lift_raw(m_["comps"], cl, level, k) for m_ in mults]
    cols = [_s_resid_terms(r_, rep, level, k) for r_ in raws]
    ce = _s_resid_terms(e1, rep, level, k)
    if len(raws) == 1:
        a = np.array([ce]).T
        rhs = -cols[0]
        sol, *_ = np.linalg.lstsq(a, rhs, rcond=None)
        lam, c0 = None, sol[0]
        comb = mults[0]["comps"]
        base = raws[0]
    else:
        a = np.array([cols[1], ce]).T
        rhs = -cols[0]
        sol, *_ = np.linalg.lstsq(a, rhs, rcond=None)
        lam, c0 = sol[0], sol[1]
        comb = [x + lam.real * y for x, y in zip(mults[0]["comps"], mults[1]["comps"])]
        base = [f.plus(g, lam.real) for f, g in zip(raws[0], raws[1])]
    resid = np.linalg.norm(a @ sol - rhs) / max(np.linalg.norm(rhs), 1e-300)
    a10 = comb[0][0]
    fns = [f.scaled(1 / a10) for f in base]
    fns[0] = fns[0].plus(e1[0], c0.real / a10)
    return {"rep": mults[0]["rep"], "fns": fns, "resid": resid, "c0": c0 / a10, "lam": lam, "k": k,
            "imag": abs(c0.imag) + (abs(lam.imag) if lam is not None else 0.0)}


# ---------------------------------------------------------------------------------------------------------------------
# every multiplet of every weight

def all_multiplets(level: int) -> Dict[int, List[Dict]]:
    """weight -> list of {rep, fns (Fn per component), name, info}."""
    out: Dict[int, List[Dict]] = {}
    info: Dict[str, object] = {"hol": {}, "lifts": {}}
    hol = {}
    for k in (2, 4, 6, 8, 10):
        mod = holomorphic_module(level, k)
        ms = [_orient(m_) for m_ in multiplets(mod, level, k)]
        hol[k] = ms
        info["hol"][k] = {"dim": len(mod["monos"]), "S_resid": mod["resid"],
                          "reps": sorted(m_["rep"] for m_ in ms)}
        out[k] = []
        cnt: Dict[str, int] = {}
        for m_ in ms:
            cnt[m_["rep"]] = cnt.get(m_["rep"], 0) + 1
        seen: Dict[str, int] = {}
        for m_ in ms:
            seen[m_["rep"]] = seen.get(m_["rep"], 0) + 1
            tag = "" if cnt[m_["rep"]] == 1 else "abcde"[seen[m_["rep"]] - 1]
            out[k].append({"rep": m_["rep"], "fns": [Fn(c_) for c_ in m_["comps"]], "name": f"Y{m_['rep']}({k}){tag}"})
    n = len(hol[2][0]["comps"][0])
    # weight 2: E2hat = 1 - 24 sum sigma_1(n) q^n - 3/(pi y)
    e2 = np.zeros(n)
    e2[0] = 1.0
    for q_ in range(1, NQ + 1):
        if level * q_ < n:
            e2[level * q_] = -24 * sum(d for d in range(1, q_ + 1) if q_ % d == 0)
    out[2].append({"rep": "1", "fns": [Fn(e2, [], [(-3 / math.pi, -1)])], "name": "E2hat"})
    # weight 0: the constant, and the lifts of weight 2
    out[0] = [{"rep": "1", "fns": [Fn(np.eye(1, n, 0)[0])], "name": "1"}]
    for k in (0, -2, -4):
        src = hol[2 - k]
        out.setdefault(k, [])
        by_rep: Dict[str, List[Dict]] = {}
        for m_ in src:
            if abs(m_["comps"][0][0]) > 1e-9:               # a constant term: not a cusp form
                by_rep.setdefault(m_["rep"], []).append(m_)
        for lab, ms in by_rep.items():
            if len(ms) == 2:
                # the cusp combination has no constant term; work with one that has, plus the cusp one
                a0, b0 = ms[0]["comps"][0][0], ms[1]["comps"][0][0]
                cusp = {"rep": lab, "comps": [x - (a0 / b0) * y for x, y in zip(ms[0]["comps"], ms[1]["comps"])]}
                ms = [ms[0], cusp]
            lf = lift(ms, level, k)
            info["lifts"][(k, lab)] = {"resid": lf["resid"], "c0": lf["c0"], "imag": lf["imag"]}
            out[k].append({"rep": lab, "fns": lf["fns"], "name": f"Y{lab}({k})"})
    info["out"] = out
    return info


# ---------------------------------------------------------------------------------------------------------------------
# Yukawa couplings: 16_i 16_j H with the three 16s in a triplet, H in a singlet

def couplings(mults: List[Dict], level: int, frep: str, hrep: str):
    """Symmetric matrices C_a (one per component of each multiplet) with rho_H sum_a rho_M,ab rho_3^T C_a rho_3 = C_b
    for S and T. Returns a list of invariants, each {mult index, C (list over components of 3x3)}: a real basis."""
    reps = irreps(level)
    f, h = reps[frep], reps[hrep]
    up = [(i, j) for i in range(3) for j in range(i, 3)]
    out = []
    for mi, m_ in enumerate(mults):
        r = reps[m_["rep"]]
        d = len(r["c"])
        nunk = 6 * d
        eqs = []
        for g in ("S", "T"):
            if g == "S":
                rf, rh, rm = f["S"].astype(complex), complex(h["S"][0, 0]), r["S"].astype(complex)
            else:
                rf, rh, rm = t_matrix(f["c"], level), t_matrix(h["c"], level)[0, 0], t_matrix(r["c"], level)
            for b in range(d):
                for (i, j) in up:
                    row = np.zeros(nunk, complex)
                    # (rho_H sum_a rho_M[a, b] rho_f^T C_a rho_f)_{ij} - C_b,ij
                    for a in range(d):
                        if rm[a, b] == 0:
                            continue
                        for n_, (k_, l_) in enumerate(up):
                            coef = rf[k_, i] * rf[l_, j] + (rf[l_, i] * rf[k_, j] if k_ != l_ else 0)
                            row[6 * a + n_] += rh * rm[a, b] * coef
                    row[6 * b + up.index((i, j))] -= 1
                    eqs.append(row)
        a = np.array(eqs)
        _, sv, vt = np.linalg.svd(a)
        null = [vt[j].conj() for j in range(nunk) if j >= len(sv) or sv[j] < 1e-9]
        if not null:
            continue
        # the complex span's real structure: closed under conjugation iff real vectors span it with dim = len(null)
        reals = _real_span([v.real for v in null] + [v.imag for v in null])
        for v in reals:
            cs = []
            for a_ in range(d):
                cm = np.zeros((3, 3))
                for n_, (i, j) in enumerate(up):
                    cm[i, j] = cm[j, i] = v[6 * a_ + n_]
                cs.append(cm)
            out.append({"mult": mi, "C": cs})
        if len(reals) != len(null):
            raise ValueError("coupling space not closed under conjugation")
    return out


class FastBasis:
    """basis_at's values alone (no derivatives), vectorized over every function the couplings use: the fits call
    this once per residual. Agrees with basis_at to rounding (theory/ps15_modular_symmetry.py, self-check (e))."""

    def __init__(self, invs, mults, level):
        used = sorted({inv["mult"] for inv in invs})
        off, fns = {}, []
        for mi in used:
            off[mi] = len(fns)
            fns += list(mults[mi]["fns"])
        self.level, self.n = level, len(invs)
        nf = len(fns)
        nq = max(len(f.hol) for f in fns) if fns else 1
        self.hol = np.zeros((nf, nq))
        for i, f in enumerate(fns):
            self.hol[i, :len(f.hol)] = f.hol
        self.m = np.arange(nq)
        g = [(i, c, s, a, mm) for i, f in enumerate(fns) for c, s, a, mm in f.gam]
        self.g_i = np.array([t[0] for t in g], int)
        self.g_c = np.array([t[1] for t in g], float)
        self.g_s = np.array([t[2] for t in g], int)
        self.g_a = np.array([t[3] for t in g], float)
        self.g_m = np.array([t[4] for t in g], float)
        self.g_fact = np.array([math.factorial(s - 1) for s in self.g_s], float)
        smax = int(self.g_s.max()) if len(g) else 1
        self.g_mask = (np.arange(smax)[None, :] < self.g_s[:, None]).astype(float)
        self.g_ifact = np.array([1.0 / math.factorial(j) for j in range(smax)])
        yp = [(i, c, p) for i, f in enumerate(fns) for c, p in f.ypow]
        self.p_i = np.array([t[0] for t in yp], int)
        self.p_c = np.array([t[1] for t in yp], float)
        self.p_p = np.array([t[2] for t in yp], float)
        self.C = np.zeros((len(invs), nf, 3, 3))
        for s_, inv in enumerate(invs):
            o = off[inv["mult"]]
            for a, cm in enumerate(inv["C"]):
                self.C[s_, o + a] = cm

    def __call__(self, tau):
        lv = self.level
        t = cmath.exp(2j * math.pi * tau / lv)
        val = self.hol @ (t ** self.m)
        y = tau.imag
        if len(self.g_i):
            z = self.g_a * y
            zp = z[:, None] ** np.arange(self.g_mask.shape[1])[None, :] * self.g_ifact[None, :]
            # Gamma(s, z) e^{2 pi i m tau / N} with the exponents combined (each factor alone overflows at large y)
            ex = np.exp(-z + 2j * math.pi * self.g_m * tau / lv)
            np.add.at(val, self.g_i, self.g_c * self.g_fact * (zp * self.g_mask).sum(1) * ex)
        if len(self.p_i):
            np.add.at(val, self.p_i, self.p_c * y ** self.p_p)
        return np.einsum("sfij,f->sij", self.C, val)


def basis_at(invs, mults, tau, level):
    """The coupling matrices B_s(tau) = sum_a Y_a(tau) C_s,a and their x, y derivatives."""
    out = []
    cache = {}
    for inv in invs:
        mi = inv["mult"]
        if mi not in cache:
            cache[mi] = evaluate(mults[mi]["fns"], tau, level)
        v, dx, dy = cache[mi]
        b = sum(v[a] * inv["C"][a] for a in range(len(inv["C"])))
        bx = sum(dx[a] * inv["C"][a] for a in range(len(inv["C"])))
        by = sum(dy[a] * inv["C"][a] for a in range(len(inv["C"])))
        out.append((b, bx, by))
    return out
