"""High-precision ranks for theory/ps15_modular_symmetry.py (mpmath, 60 digits).

Why: the ranks of the observables' map are decided by singular values, and in double precision the invariants'
Jacobian is too ill-conditioned to tell a genuine small singular value (down to ~1e-13 here) from a zero (~1e-17):
even the earlier scan's fixed-basis classes are ambiguous there. At 60 digits the zeros fall to ~1e-50.

Everything the ranks use is rebuilt here at that precision, independently of theory/modular_forms.py (which is in
double precision and serves the fits), following the same construction: the weight-2 q-series are exact integers
times sqrt2, sqrt3 or 6, 18 (eta and theta products in integer arithmetic), the higher holomorphic weights are
products, rho(S) on them comes from substituting the exact rho(S) of weight 2, the multiplets and the couplings are
null spaces, the lifts are Qu-Ding's Eq. (2.47) with the constant and (for two copies) the combination solved from S
modularity. Only the choice of independent monomials is taken from theory/modular_forms.py (a combinatorial choice;
the basis's rank is rechecked here). The scan checks that the coupling spaces built here and there coincide.
"""
import math
from typing import Dict

import mpmath as mp

import modular_forms as MF

mp.mp.dps = 60
NQ = MF.NQ
ROWS = 14                       # powers of q used to identify forms (above the Sturm bounds at these weights)
ZERO_REL = mp.mpf("1e-30")


# ---------------------------------------------------------------------------------------------------------------------
# exact representations

def irreps(level: int) -> Dict[str, Dict]:
    s2, s3 = mp.sqrt(2), mp.sqrt(3)
    if level == 3:
        m3 = mp.matrix([[-1, 2, 2], [2, -1, 2], [2, 2, -1]]) / 3
        return {"1": {"S": mp.matrix([[1]]), "c": [0]}, "1'": {"S": mp.matrix([[1]]), "c": [1]},
                "1''": {"S": mp.matrix([[1]]), "c": [2]}, "3": {"S": m3, "c": [0, 1, 2]}}
    m2 = mp.matrix([[-1, s3], [s3, 1]]) / 2
    m3 = mp.matrix([[0, s2, s2], [s2, -1, 1], [s2, 1, -1]]) / 2
    return {"1": {"S": mp.matrix([[1]]), "c": [0]}, "1'": {"S": mp.matrix([[-1]]), "c": [2]},
            "2": {"S": m2, "c": [0, 2]}, "3": {"S": m3, "c": [0, 1, 3]}, "3'": {"S": -m3, "c": [2, 3, 1]}}


def t_diag(c, level):
    return [mp.expjpi(mp.mpf(2 * x) / level) for x in c]


# ---------------------------------------------------------------------------------------------------------------------
# integer series

def _imul(a, b):
    n = len(a)
    out = [0] * n
    for i, x in enumerate(a):
        if x:
            for j in range(n - i):
                if b[j]:
                    out[i + j] += x * b[j]
    return out


def _iinv(a):
    assert a[0] == 1
    out = [0] * len(a)
    out[0] = 1
    for m in range(1, len(a)):
        out[m] = -sum(a[k] * out[m - k] for k in range(1, m + 1))
    return out


def _ieuler(step, n):
    out = [1] + [0] * (n - 1)
    k = 1
    while step * k < n:
        f = [0] * n
        f[0], f[step * k] = 1, -1
        out = _imul(out, f)
        k += 1
    return out


def weight2(level):
    """Components as (integer series, scale)."""
    n = level * NQ + 1
    if level == 3:
        p1, p3, p9 = _ieuler(1, n), _ieuler(3, n), _ieuler(9, n)
        r3 = _imul(_imul(_imul(p9, p9), p9), _iinv(p3))
        th = [0] + r3[:-1]
        c1 = _imul(_imul(_imul(p1, p1), p1), _iinv(p3))
        eps = [-(3 * a + b) for a, b in zip(th, c1)]
        return [(_imul(eps, eps), mp.mpf(1)), (_imul(th, eps), mp.mpf(6)), (_imul(th, th), mp.mpf(-18))]
    th1, th2 = [0] * n, [0] * n
    m = 0
    while 4 * m * m < n:
        th1[4 * m * m] += 1 if m == 0 else 2
        m += 1
    m = 0
    while (2 * m + 1) ** 2 < n:
        th2[(2 * m + 1) ** 2] -= 2
        m += 1
    pw = lambda i, j: _ipow2(th1, th2, i, j)
    a40, a04 = pw(4, 0), pw(0, 4)
    return [([x + y for x, y in zip(a40, a04)], mp.mpf(1)), (pw(2, 2), -2 * mp.sqrt(3)),
            ([x - y for x, y in zip(a40, a04)], mp.mpf(1)), (pw(3, 1), 2 * mp.sqrt(2)), (pw(1, 3), 2 * mp.sqrt(2))]


def _ipow2(a, b, i, j):
    out = [1] + [0] * (len(a) - 1)
    for _ in range(i):
        out = _imul(out, a)
    for _ in range(j):
        out = _imul(out, b)
    return out


def weight2_s(level):
    reps = irreps(level)
    blocks = ["3"] if level == 3 else ["2", "3"]
    n = sum(len(reps[b]["c"]) for b in blocks)
    s = mp.zeros(n, n)
    o = 0
    for b in blocks:
        d = len(reps[b]["c"])
        for i in range(d):
            for j in range(d):
                s[o + i, o + j] = reps[b]["S"][i, j]
        o += d
    return s, sum((reps[b]["c"] for b in blocks), [])


# ---------------------------------------------------------------------------------------------------------------------
# functions: holomorphic part (mp list over t^m), Gamma terms, y powers

class Fn:
    __slots__ = ("hol", "gam", "ypow")

    def __init__(self, hol, gam=(), ypow=()):
        self.hol, self.gam, self.ypow = list(hol), list(gam), list(ypow)

    def scaled(self, f):
        return Fn([x * f for x in self.hol], [(c * f, s, a, m) for c, s, a, m in self.gam],
                  [(c * f, p) for c, p in self.ypow])

    def plus(self, o, f=1):
        return Fn([x + f * y for x, y in zip(self.hol, o.hol)], self.gam + [(c * f, s, a, m) for c, s, a, m in o.gam],
                  self.ypow + [(c * f, p) for c, p in o.ypow])


def _ginc(s, z):
    tot, term = mp.mpf(0), mp.mpf(1)
    for j in range(s):
        if j:
            term *= z / j
        tot += term
    return math.factorial(s - 1) * mp.exp(-z) * tot, -(z ** (s - 1)) * mp.exp(-z)


def evaluate(fns, tau, level):
    tau = mp.mpc(tau)
    n = len(fns[0].hol)
    t = mp.exp(2j * mp.pi * tau / level)
    pw = [mp.mpc(1)]
    for _ in range(1, n):
        pw.append(pw[-1] * t)
    y = tau.imag
    out = []
    for f in fns:
        v = dx = dy = mp.mpc(0)
        for m, c in enumerate(f.hol):
            if c:
                term = c * pw[m]
                v += term
                dx += term * (2j * mp.pi * m / level)
                dy += term * (-2 * mp.pi * m / level)
        for c, s, a, mm in f.gam:
            g, dg = _ginc(s, a * y)
            e = mp.exp(2j * mp.pi * mm * tau / level)
            v += c * g * e
            dx += c * g * e * (2j * mp.pi * mm / level)
            dy += c * (a * dg * e + g * e * (-2 * mp.pi * mm / level))
        for c, p in f.ypow:
            v += c * y ** p
            dy += c * p * y ** (p - 1)
        out.append((v, dx, dy))
    return out


# ---------------------------------------------------------------------------------------------------------------------
# linear algebra

def nullspace(rows, ncols, cplx=False):
    """Orthonormal null space of the given rows (lists), by SVD; returns the vectors and the gap ratio."""
    if not rows:
        return [mp.matrix([[1 if i == j else 0] for i in range(ncols)]) for j in range(ncols)], mp.inf
    a = mp.matrix(rows)
    nr = len(rows)
    if nr < ncols:
        a = mp.matrix(rows + [[0] * ncols for _ in range(ncols - nr)])
    u, s, v = (mp.svd_c if cplx else mp.svd_r)(a)
    smax = max(abs(s[i]) for i in range(len(s))) or 1
    null = [j for j in range(ncols) if abs(s[j]) < ZERO_REL * smax]
    keep = [abs(s[j]) for j in range(ncols) if abs(s[j]) >= ZERO_REL * smax]
    zero = [abs(s[j]) for j in null]
    gap = (min(keep) / max(zero)) if keep and zero and max(zero) > 0 else mp.inf
    vecs = []
    for j in null:
        vecs.append([(mp.conj(v[j, i]) if cplx else v[j, i]) for i in range(ncols)])
    return vecs, gap


def lstsq(a_rows, b):
    """Least squares by the normal equations (well within 60 digits at these sizes)."""
    n = len(a_rows[0])
    conj = lambda x: mp.conj(x) if isinstance(x, mp.mpc) else x
    ata = mp.matrix([[sum(conj(r[i]) * r[j] for r in a_rows) for j in range(n)] for i in range(n)])
    atb = mp.matrix([sum(conj(r[i]) * bb for r, bb in zip(a_rows, b)) for i in range(n)])
    return mp.lu_solve(ata, atb)


# ---------------------------------------------------------------------------------------------------------------------
# modules, multiplets, lifts

def _poly_mul(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            out[k] = out.get(k, 0) + va * vb
    return out


def holomorphic(level, k, monos):
    comps = weight2(level)
    s2, c2 = weight2_s(level)
    nv, n = len(comps), len(comps[0][0])
    cache = {}

    def series(mono):
        if mono not in cache:
            x = [1] + [0] * (n - 1)
            sc = mp.mpf(1)
            for i, e in enumerate(mono):
                for _ in range(e):
                    x = _imul(x, comps[i][0])
                    sc *= comps[i][1]
            cache[mono] = [sc * v for v in x]
        return cache[mono]
    rows = level * ROWS
    basis = [series(mo) for mo in monos]
    a_rows = [[basis[b][m] for b in range(len(monos))] for m in range(rows)]
    # the basis is independent (its rank is the number of monomials)
    _, sv, _ = mp.svd_r(mp.matrix(a_rows))
    indep = min(abs(sv[i]) for i in range(len(monos))) / max(abs(sv[i]) for i in range(len(monos)))
    lin = [{tuple(1 if jj == j else 0 for jj in range(nv)): s2[i, j] for j in range(nv) if s2[i, j] != 0}
           for i in range(nv)]
    rs = mp.zeros(len(monos), len(monos))
    worst = mp.mpf(0)
    for b, mo in enumerate(monos):
        poly = {tuple([0] * nv): mp.mpf(1)}
        for i, e in enumerate(mo):
            for _ in range(e):
                poly = _poly_mul(poly, lin[i])
        v = [mp.mpf(0)] * n
        for m_, c in poly.items():
            sm = series(m_)
            v = [x + c * y for x, y in zip(v, sm)]
        coef = lstsq(a_rows, [v[m] for m in range(rows)])
        full = [sum(coef[bb] * basis[bb][m] for bb in range(len(monos))) for m in range(n)]
        worst = max(worst, max(abs(x - y) for x, y in zip(full, v)) / max(abs(x) for x in v))
        for bb in range(len(monos)):
            rs[b, bb] = coef[bb]
    cls = [sum(e * c2[i] for i, e in enumerate(mo)) % level for mo in monos]
    return {"series": basis, "S": rs, "c": cls, "resid": worst, "indep": indep}


def multiplets(mod, level, k):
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
                row = [mp.mpf(0)] * len(idx)
                for bb in range(nb):
                    if (bb, i) in pos:
                        row[pos[(bb, i)]] += mod["S"][bb, b]
                for j in range(d):
                    if (b, j) in pos:
                        row[pos[(b, j)]] -= r["S"][i, j]
                rows.append(row)
        null, _ = nullspace(rows, len(idx))
        for v in null:
            comps = []
            for i in range(d):
                acc = [mp.mpf(0)] * len(mod["series"][0])
                for b in range(nb):
                    if (b, i) in pos and v[pos[(b, i)]] != 0:
                        acc = [x + v[pos[(b, i)]] * y for x, y in zip(acc, mod["series"][b])]
                comps.append(acc)
            c0 = comps[0]
            nz = [x for x in c0 if abs(x) > mp.mpf("1e-40")]
            lead = c0[0] if abs(c0[0]) > mp.mpf("1e-40") else nz[0]
            out.append({"rep": lab, "comps": [[x / lead for x in c] for c in comps]})
    return out


SAMPLE = [mp.mpf("1.05") * mp.expjpi(mp.mpf(a_) / 180) for a_ in (64, 75, 83, 90, 97, 106, 116)]


def _lift_raw(comps, cl, level, k):
    n = len(comps[0])
    L = level
    a = lambda i, nn: comps[i][cl[i] + L * nn] if cl[i] + L * nn < n else mp.mpf(0)
    sig = [next(j for j in range(len(cl)) if (cl[i] + cl[j]) % L == 0) for i in range(len(cl))]
    b = lambda i, nn: (a(0, nn) if i == 0 else (a(sig[i], nn - 1) if nn >= 1 else mp.mpf(0)))
    fk = math.factorial(-k)
    out = []
    for i in range(len(cl)):
        hol = [mp.mpf(0)] * n
        gam, yp = [], []
        r = mp.mpf(cl[i]) / L
        if i == 0:
            yp.append((b(0, 0) / (1 - k), 1 - k))
            for nn in range(1, NQ - 1):
                hol[L * nn] += -(4 * mp.pi * nn) ** (k - 1) * (-1) ** k * fk * a(0, nn)
                if b(0, nn):
                    gam.append((-(4 * mp.pi * nn) ** (k - 1) * b(0, nn), 1 - k, 4 * mp.pi * nn, -L * nn))
        else:
            for nn in range(0, NQ - 1):
                if cl[i] + L * nn < n:
                    hol[cl[i] + L * nn] += (-4 * mp.pi * (nn + r)) ** (k - 1) * fk * a(i, nn)
            for nn in range(1, NQ - 1):
                if b(i, nn):
                    gam.append((-(4 * mp.pi * (nn - r)) ** (k - 1) * b(i, nn), 1 - k, 4 * mp.pi * (nn - r),
                                cl[i] - L * nn))
        out.append(Fn(hol, gam, yp))
    return out


def _s_resid(fns, rep, level, k):
    out = []
    d = len(rep["c"])
    for tau in SAMPLE:
        v1 = [x[0] for x in evaluate(fns, -1 / tau, level)]
        v0 = [x[0] for x in evaluate(fns, tau, level)]
        for i in range(d):
            out.append(v1[i] - tau ** k * sum(rep["S"][i, j] * v0[j] for j in range(d)))
    return out


def lift(mults, level, k):
    rep = irreps(level)[mults[0]["rep"]]
    cl = rep["c"]
    n = len(mults[0]["comps"][0])
    zero = Fn([0] * n)
    e1 = [Fn([1] + [0] * (n - 1))] + [zero] * (len(cl) - 1)
    raws = [_lift_raw(m_["comps"], cl, level, k) for m_ in mults]
    cols = [_s_resid(r_, rep, level, k) for r_ in raws]
    ce = _s_resid(e1, rep, level, k)
    if len(raws) == 1:
        a = [[x] for x in ce]
        sol = lstsq(a, [-x for x in cols[0]])
        lam, c0 = None, sol[0]
        comb, base = mults[0]["comps"], raws[0]
    else:
        a = [[x, y] for x, y in zip(cols[1], ce)]
        sol = lstsq(a, [-x for x in cols[0]])
        lam, c0 = sol[0], sol[1]
        comb = [[x + lam.real * y for x, y in zip(p, q)] for p, q in zip(mults[0]["comps"], mults[1]["comps"])]
        base = [f.plus(g, lam.real) for f, g in zip(raws[0], raws[1])]
    res = max(abs(sum(a[i][j] * sol[j] for j in range(len(a[0]))) + cols[0][i]) for i in range(len(a)))
    a10 = comb[0][0]
    fns = [f.scaled(1 / a10) for f in base]
    fns[0] = fns[0].plus(e1[0], c0.real / a10)
    return {"rep": mults[0]["rep"], "fns": fns, "resid": res / max(abs(x) for x in cols[0]), "c0": c0 / a10}


def all_multiplets(level):
    out, info = {}, {"lifts": {}, "hol": {}}
    hol = {}
    for k in (2, 4, 6, 8, 10):
        monos = MF.holomorphic_module(level, k)["monos"]
        mod = holomorphic(level, k, monos)
        ms = multiplets(mod, level, k)
        hol[k] = ms
        info["hol"][k] = {"resid": mod["resid"], "indep": mod["indep"], "reps": sorted(m_["rep"] for m_ in ms)}
        out[k] = [{"rep": m_["rep"], "fns": [Fn(c) for c in m_["comps"]]} for m_ in ms]
    n = len(hol[2][0]["comps"][0])
    e2 = [mp.mpf(0)] * n
    e2[0] = mp.mpf(1)
    for q_ in range(1, NQ + 1):
        if level * q_ < n:
            e2[level * q_] = -24 * sum(d for d in range(1, q_ + 1) if q_ % d == 0)
    out[2].append({"rep": "1", "fns": [Fn(e2, [], [(-3 / mp.pi, -1)])]})
    out[0] = [{"rep": "1", "fns": [Fn([1] + [0] * (n - 1))]}]
    for k in (0, -2, -4):
        out.setdefault(k, [])
        by_rep = {}
        for m_ in hol[2 - k]:
            if abs(m_["comps"][0][0]) > mp.mpf("1e-40"):
                by_rep.setdefault(m_["rep"], []).append(m_)
        for lab, ms in by_rep.items():
            if len(ms) == 2:
                a0, b0 = ms[0]["comps"][0][0], ms[1]["comps"][0][0]
                ms = [ms[0], {"rep": lab, "comps": [[x - (a0 / b0) * y for x, y in zip(p, q)]
                                                    for p, q in zip(ms[0]["comps"], ms[1]["comps"])]}]
            lf = lift(ms, level, k)
            info["lifts"][(k, lab)] = {"resid": lf["resid"], "c0": lf["c0"]}
            out[k].append({"rep": lab, "fns": lf["fns"]})
    info["out"] = out
    return info


# ---------------------------------------------------------------------------------------------------------------------
# couplings

def couplings(mults, level, frep, hrep):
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
                rf = [[mp.mpc(f["S"][i, j]) for j in range(3)] for i in range(3)]
                rh = mp.mpc(h["S"][0, 0])
                rm = [[mp.mpc(r["S"][i, j]) for j in range(d)] for i in range(d)]
            else:
                tf = t_diag(f["c"], level)
                rf = [[tf[i] if i == j else mp.mpc(0) for j in range(3)] for i in range(3)]
                rh = t_diag(h["c"], level)[0]
                tm = t_diag(r["c"], level)
                rm = [[tm[i] if i == j else mp.mpc(0) for j in range(d)] for i in range(d)]
            for b in range(d):
                for (i, j) in up:
                    row = [mp.mpc(0)] * nunk
                    for a in range(d):
                        if rm[a][b] == 0:
                            continue
                        for n_, (k_, l_) in enumerate(up):
                            coef = rf[k_][i] * rf[l_][j] + (rf[l_][i] * rf[k_][j] if k_ != l_ else 0)
                            row[6 * a + n_] += rh * rm[a][b] * coef
                    row[6 * b + up.index((i, j))] -= 1
                    eqs.append(row)
        null, _ = nullspace(eqs, nunk, cplx=True)
        if not null:
            continue
        reals, _ = _real_basis(null)
        if len(reals) != len(null):
            raise ValueError("coupling space not closed under conjugation")
        for v in reals:
            cs = []
            for a_ in range(d):
                cm = [[mp.mpf(0)] * 3 for _ in range(3)]
                for n_, (i, j) in enumerate(up):
                    cm[i][j] = cm[j][i] = v[6 * a_ + n_]
                cs.append(cm)
            out.append({"mult": mi, "C": cs})
    return out


def _real_basis(null):
    vs = [[x.real for x in v] for v in null] + [[x.imag for x in v] for v in null]
    n = len(vs[0])
    a = mp.matrix(vs + [[0] * n for _ in range(max(0, n - len(vs)))])
    u, s, v = mp.svd_r(a)
    smax = max(abs(s[i]) for i in range(len(s)))
    keep = [j for j in range(len(s)) if abs(s[j]) > ZERO_REL * smax]
    return [[v[j, i] for i in range(n)] for j in keep], None


def basis_at(invs, mults, tau, level):
    cache, out = {}, []
    for inv in invs:
        mi = inv["mult"]
        if mi not in cache:
            cache[mi] = evaluate(mults[mi]["fns"], tau, level)
        ev = cache[mi]
        mats = []
        for which in range(3):
            mats.append([[sum(ev[a][which] * inv["C"][a][i][j] for a in range(len(inv["C"]))) for j in range(3)]
                         for i in range(3)])
        out.append(tuple(mats))
    return out


# ---------------------------------------------------------------------------------------------------------------------
# ranks: forward mode at 60 digits

class Dl:
    __slots__ = ("v", "g")

    def __init__(self, v, g):
        self.v, self.g = v, g

    def __add__(self, o):
        return Dl(self.v + o.v, [a + b for a, b in zip(self.g, o.g)])

    def __sub__(self, o):
        return Dl(self.v - o.v, [a - b for a, b in zip(self.g, o.g)])

    def __mul__(self, o):
        sv, ov = self.v, o.v
        return Dl(sv * ov, [sv * b + ov * a for a, b in zip(self.g, o.g)])

    def conj(self):
        return Dl(mp.conj(self.v), [mp.conj(a) for a in self.g])

    def inv(self):
        iv = 1 / self.v
        f = -iv * iv
        return Dl(iv, [a * f for a in self.g])


def _mm(a, b):
    return [[a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j] for j in range(3)] for i in range(3)]


def _dag(a):
    return [[a[j][i].conj() for j in range(3)] for i in range(3)]


def _tr(a):
    return a[0][0] + a[1][1] + a[2][2]


def _det(a):
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


def _inv3(a):
    d = _det(a).inv()
    cof = [[(a[(i + 1) % 3][(j + 1) % 3] * a[(i + 2) % 3][(j + 2) % 3]
             - a[(i + 1) % 3][(j + 2) % 3] * a[(i + 2) % 3][(j + 1) % 3]) for j in range(3)] for i in range(3)]
    return [[cof[j][i] * d for j in range(3)] for i in range(3)]


def _rank(rows):
    """Rank and gap of the real Jacobian rows (equilibrated: rows and columns scaled, which keeps the rank)."""
    a = [[mp.mpf(x) for x in r] for r in rows]
    # rows and columns that vanish analytically are ~1e-60 here: drop them before scaling (scaling would blow the
    # rounding up to O(1))
    big = max(abs(x) for r in a for x in r)
    a = [r for r in a if max(abs(x) for x in r) > mp.mpf("1e-40") * big]
    keep = [j for j in range(len(a[0])) if max(abs(r[j]) for r in a) > mp.mpf("1e-40") * big]
    a = [[r[j] for j in keep] for r in a]
    m = len(a[0])
    for _ in range(4):
        a = [[x / (mp.sqrt(sum(y * y for y in r)) or 1) for x in r] for r in a]
        cn = [mp.sqrt(sum(a[i][j] ** 2 for i in range(len(a)))) or 1 for j in range(m)]
        a = [[r[j] / cn[j] for j in range(m)] for r in a]
    mat = mp.matrix(a)
    s = mp.svd_r(mat, compute_uv=False)
    sv = sorted([abs(s[i]) for i in range(len(s))], reverse=True)
    r = sum(1 for x in sv if x > ZERO_REL * sv[0])
    gap = sv[r - 1] / sv[r] if r < len(sv) and sv[r] > 0 else mp.inf
    return r, gap, sv[r - 1] / sv[0]


def mp_rank(f10, f126, basis_fn, rng, with_tau=True):
    """As theory/family_rank.class_rank at 60 digits; basis_fn(tau) gives for the 10 and the 126 lists of (B, dB/dx,
    dB/dy) (3x3 nested lists)."""
    var = []
    for name, f in (("A", f10), ("B", f126)):
        for k in range(f["dim"]):
            var.append((name, k, "r"))
            if f["kind"] == "C":
                var.append((name, k, "i"))
    if f126["kind"] == "R":
        var += [("b", 0, "r"), ("b", 0, "i")]
    var += [("c", 0, "r"), ("c", 0, "i"), ("d", 0, "r"), ("d", 0, "i"), ("w", 0, "r"), ("w", 0, "i")]
    if with_tau:
        var += [("t", 0, "x"), ("t", 0, "y")]
    m = len(var)
    z = mp.mpc(0)
    zero = lambda: [z] * m
    vals = {}
    for n, (t, k, part) in enumerate(var):
        if t == "t":
            continue
        cur = vals.get((t, k), Dl(mp.mpc(0), zero()))
        x = mp.mpf(rng.uniform(-1, 1))
        g = list(cur.g)
        g[n] = mp.mpc(1) if part == "r" else mp.mpc(0, 1)
        vals[(t, k)] = Dl(cur.v + (x if part == "r" else mp.mpc(0, x)), g)
    x_ = rng.uniform(-0.45, 0.45)
    tau = mp.mpc(x_, math.sqrt(1 - x_ * x_) + rng.uniform(0.05, 0.3))
    b10, b126 = basis_fn(tau)

    def lift(b):
        out = []
        for v, dx, dy in b:
            mat = [[None] * 3 for _ in range(3)]
            for i in range(3):
                for j in range(3):
                    g = zero()
                    if with_tau:
                        g = list(g)
                        g[m - 2], g[m - 1] = dx[i][j], dy[i][j]
                    mat[i][j] = Dl(mp.mpc(v[i][j]), g)
            out.append(mat)
        return out

    def lin(mats, coefs):
        acc = [[Dl(z, zero()) for _ in range(3)] for _ in range(3)]
        for mt, c in zip(mats, coefs):
            acc = [[acc[i][j] + c * mt[i][j] for j in range(3)] for i in range(3)]
        return acc
    y10 = lin(lift(b10), [vals[("A", k)] for k in range(f10["dim"])])
    y126 = lin(lift(b126), [vals[("B", k)] for k in range(f126["dim"])])
    if f126["kind"] == "R":
        y126 = [[vals[("b", 0)] * x for x in r] for r in y126]
    c_, d_, w_ = vals[("c", 0)], vals[("d", 0)], vals[("w", 0)]
    cst = lambda v: Dl(mp.mpc(v), zero())
    add = lambda p, q: [[p[i][j] + q[i][j] for j in range(3)] for i in range(3)]
    sc = lambda s, p: [[s * p[i][j] for j in range(3)] for i in range(3)]
    mu = add(y10, y126)
    md = add(sc(c_, y10), sc(d_, y126))
    me = add(sc(c_, y10), sc(cst(-3) * d_, y126))
    mdir = add(y10, sc(cst(-3), y126))
    hu, hd, he = _mm(mu, _dag(mu)), _mm(md, _dag(md)), _mm(me, _dag(me))
    hu2, hd2, he2 = _mm(hu, hu), _mm(hd, hd), _mm(he, he)
    f = [_tr(hu), _tr(hu2), _det(hu), _tr(hd), _tr(hd2), _det(hd), _tr(_mm(hu, hd)), _tr(_mm(hu2, hd)),
         _tr(_mm(hu, hd2)), _tr(_mm(hu2, hd2)), _tr(he), _tr(he2), _det(he)]
    rows = [[x.real for x in y.g] for y in f]
    smax = lambda a: max(abs(s_) for s_ in mp.svd_c(mp.matrix([[x.v for x in r] for r in a]), compute_uv=False))
    rel = lambda a: abs(_det(a).v) / smax(a) ** 3
    rc, gap_c, low_c = _rank(rows)
    out = {"rank_c": rc, "gap_c": gap_c, "low_c": low_c, "masses": all(rel(x) > ZERO_REL for x in (mu, md, me)),
           "y126_invertible": rel(y126) > ZERO_REL, "tau": complex(tau)}
    comm = [[_mm(hu, hd)[i][j] - _mm(hd, hu)[i][j] for j in range(3)] for i in range(3)]
    out["cp"] = abs(_det(comm).v.imag) > ZERO_REL * (smax(hu) * smax(hd)) ** 3
    out["rank_I"] = out["rank_II"] = None
    out["gap_I"] = out["gap_II"] = mp.inf
    if not out["y126_invertible"]:
        return out
    k_ = _mm(_mm(mdir, _inv3(y126)), [[mdir[j][i] for j in range(3)] for i in range(3)])
    for lab, mn in (("I", k_), ("II", add(k_, sc(w_, y126)))):
        hn = _mm(mn, _dag(mn))
        t = _tr(hn).inv()
        n_ = [[x * t for x in r] for r in hn]
        n2 = _mm(n_, n_)
        g_ = [_tr(n2), _det(n_), _tr(_mm(n_, he)), _tr(_mm(n2, he)), _tr(_mm(n_, he2)), _tr(_mm(n2, he2))]
        out["rank_" + lab], out["gap_" + lab], _ = _rank(rows + [[x.real for x in y.g] for y in g_])
    return out
