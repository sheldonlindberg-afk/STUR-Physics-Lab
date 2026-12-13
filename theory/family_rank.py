"""Exact ranks for theory/ps15_family_symmetry.py: how many independent combinations of the observables a class's
parameters move, computed with forward-mode derivatives in exact arithmetic modulo a prime (as so10_flavour_rank,
Part E3 of sims/so10_flavour.py, but on spans of fixed matrices instead of supports, and with omega = exp(2 pi i/3)).

The prime is 11 mod 12: then 3 is a square (omega = -1/2 + i sqrt(3)/2 exists with i formal) and -1 is not, so a
complex number r + i s is zero only when r = s = 0 and complex division is always defined. A rank at a random point
equals the generic rank except with probability about (degree)/p ~ 1e-16; two points are drawn and must agree.
"""
from fractions import Fraction as Fr
from typing import Any, Dict, List, Sequence, Tuple

P = 2305843009213693907                       # prime, = 11 mod 12 (checked by Miller-Rabin in the script)
SQRT3_HALF = pow(3, (P + 1) // 4, P) * pow(2, P - 2, P) % P


class D:
    """Value and gradient modulo P."""
    __slots__ = ("v", "g")

    def __init__(self, v: int, g: List[int]):
        self.v, self.g = v % P, g

    def __add__(self, o: "D") -> "D":
        return D(self.v + o.v, [(a + b) % P for a, b in zip(self.g, o.g)])

    def __sub__(self, o: "D") -> "D":
        return D(self.v - o.v, [(a - b) % P for a, b in zip(self.g, o.g)])

    def __mul__(self, o: "D") -> "D":
        return D(self.v * o.v, [(self.v * b + o.v * a) % P for a, b in zip(self.g, o.g)])

    def inv(self) -> "D":
        if self.v == 0:
            raise ZeroDivisionError
        iv = pow(self.v, P - 2, P)
        f = -iv * iv % P
        return D(iv, [a * f % P for a in self.g])


class C:
    """Complex number over D."""
    __slots__ = ("r", "i")

    def __init__(self, r: D, i: D):
        self.r, self.i = r, i

    def __add__(self, o: "C") -> "C":
        return C(self.r + o.r, self.i + o.i)

    def __sub__(self, o: "C") -> "C":
        return C(self.r - o.r, self.i - o.i)

    def __mul__(self, o: "C") -> "C":
        return C(self.r * o.r - self.i * o.i, self.r * o.i + self.i * o.r)

    def conj(self) -> "C":
        return C(self.r, D(0, [0] * len(self.i.g)) - self.i)

    def inv(self) -> "C":
        n = (self.r * self.r + self.i * self.i).inv()
        return C(self.r * n, (D(0, [0] * len(self.i.g)) - self.i) * n)


def frac_p(x: Fr) -> int:
    return x.numerator % P * pow(x.denominator % P, P - 2, P) % P


def q12_p(e: Any) -> Tuple[int, int]:
    """A Q(zeta_12) number (or Q(omega)) as (re, im) modulo P."""
    if hasattr(e, "comps"):
        a, b, c, d = e.comps()
    else:
        a, b, c, d = e.a, e.b, Fr(0), Fr(0)
    a, b, c, d = (frac_p(x) for x in (a, b, c, d))
    half = pow(2, P - 2, P)
    re = (a - b * half - d * SQRT3_HALF) % P
    im = (b * SQRT3_HALF + c - d * half) % P
    return re, im


def _const(re: int, im: int, m: int) -> C:
    return C(D(re, [0] * m), D(im, [0] * m))


def mm(a: List[List[C]], b: List[List[C]]) -> List[List[C]]:
    return [[a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j] for j in range(3)] for i in range(3)]


def dag(a: List[List[C]]) -> List[List[C]]:
    return [[a[j][i].conj() for j in range(3)] for i in range(3)]


def tr(a: List[List[C]]) -> D:
    return a[0][0].r + a[1][1].r + a[2][2].r


def det(a: List[List[C]]) -> C:
    def t(p, q, r, s):
        return p * s - q * r
    return (a[0][0] * t(a[1][1], a[1][2], a[2][1], a[2][2]) - a[0][1] * t(a[1][0], a[1][2], a[2][0], a[2][2])
            + a[0][2] * t(a[1][0], a[1][1], a[2][0], a[2][1]))


def inv3(a: List[List[C]]) -> List[List[C]]:
    d = det(a).inv()
    cof = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r = [x for x in range(3) if x != i]
            c = [x for x in range(3) if x != j]
            m = a[r[0]][c[0]] * a[r[1]][c[1]] - a[r[0]][c[1]] * a[r[1]][c[0]]
            cof[i][j] = m if (i + j) % 2 == 0 else _neg(m)
    return [[cof[j][i] * d for j in range(3)] for i in range(3)]


def _neg(x: C) -> C:
    z = D(0, [0] * len(x.r.g))
    return C(z - x.r, z - x.i)


def lin(mats: Sequence[List[List[C]]], coefs: Sequence[C]) -> List[List[C]]:
    out = None
    for m, c in zip(mats, coefs):
        t = [[c * m[i][j] for j in range(3)] for i in range(3)]
        out = t if out is None else [[out[i][j] + t[i][j] for j in range(3)] for i in range(3)]
    return out


def _rank(rows: List[List[int]]) -> int:
    rows = [list(r) for r in rows]
    rank, m = 0, len(rows[0]) if rows else 0
    for c in range(m):
        p = next((r for r in range(rank, len(rows)) if rows[r][c]), None)
        if p is None:
            continue
        rows[rank], rows[p] = rows[p], rows[rank]
        inv = pow(rows[rank][c], P - 2, P)
        for r in range(len(rows)):
            if r != rank and rows[r][c]:
                f = rows[r][c] * inv % P
                rows[r] = [(x - f * y) % P for x, y in zip(rows[r], rows[rank])]
        rank += 1
    return rank


def class_rank(f10: Dict[str, Any], f126: Dict[str, Any], draw) -> Dict[str, Any]:
    """Ranks of the 13 charged-fermion invariants (Part E3's set), and of those plus six scale-free lepton-mixing
    invariants of N = H_nu/tr H_nu (tr N^2, det N, tr N He, tr N^2 He, tr N He^2, tr N^2 He^2: two mass ratios, three
    angles, cos delta), for type I and for types I + II; and the viability tests (nonsingular M_u, M_d, M_e, Y126;
    quark CP violation possible: Im det[H_u, H_d] != 0). Parameters as in the fits: complex coefficients on a complex
    space, real ones on a residual-CP space (with a complex factor b on the 126 then), c and d complex, w complex for
    type II."""
    var: List[Tuple[str, int, str]] = []
    for name, f in (("A", f10), ("B", f126)):
        for k in range(f["dim"]):
            var.append((name, k, "r"))
            if f["kind"] == "C":
                var.append((name, k, "i"))
    if f126["kind"] == "R":
        var += [("b", 0, "r"), ("b", 0, "i")]
    var += [("c", 0, "r"), ("c", 0, "i"), ("d", 0, "r"), ("d", 0, "i"), ("w", 0, "r"), ("w", 0, "i")]
    m = len(var)
    vals: Dict[Tuple[str, int], C] = {}
    for n, (t, k, part) in enumerate(var):
        g = [0] * m
        g[n] = 1
        cur = vals.get((t, k), C(D(0, [0] * m), D(0, [0] * m)))
        if part == "r":
            cur = C(D(draw(), g), cur.i)
        else:
            cur = C(cur.r, D(draw(), g))
        vals[(t, k)] = cur

    def basis_mats(f: Dict[str, Any]) -> List[List[List[C]]]:
        out = []
        for b in f["basis"]:
            v = [q12_p(e) for e in b]
            mtx = [[None] * 3 for _ in range(3)]
            for (i, j), (re, im) in zip(UPPER, v):
                mtx[i][j] = mtx[j][i] = _const(re, im, m)
            out.append(mtx)
        return out
    a_m, b_m = basis_mats(f10), basis_mats(f126)
    y10 = lin(a_m, [vals[("A", k)] for k in range(f10["dim"])])
    y126 = lin(b_m, [vals[("B", k)] for k in range(f126["dim"])])
    if f126["kind"] == "R":
        y126 = [[vals[("b", 0)] * x for x in r] for r in y126]
    c_, d_, w_ = vals[("c", 0)], vals[("d", 0)], vals[("w", 0)]
    three = _const(3, 0, m)
    one = _const(1, 0, m)
    add = lambda p, q: [[p[i][j] + q[i][j] for j in range(3)] for i in range(3)]
    sc = lambda s, p: [[s * p[i][j] for j in range(3)] for i in range(3)]
    mu = add(y10, y126)
    md = add(sc(c_, y10), sc(d_, y126))
    me = add(sc(c_, y10), sc(_neg(three * d_), y126))
    mdir = add(y10, sc(_neg(three), y126))
    hu, hd, he = mm(mu, dag(mu)), mm(md, dag(md)), mm(me, dag(me))
    hu2, hd2, he2 = mm(hu, hu), mm(hd, hd), mm(he, he)
    f = [tr(hu), tr(hu2), det(hu).r, tr(hd), tr(hd2), det(hd).r, tr(mm(hu, hd)), tr(mm(hu2, hd)), tr(mm(hu, hd2)),
         tr(mm(hu2, hd2)), tr(he), tr(he2), det(he).r]
    out = {"rank_c": _rank([list(x.g) for x in f]),
           "masses": all(det(x).r.v or det(x).i.v for x in (mu, md, me)),
           "y126_invertible": bool(det(y126).r.v or det(y126).i.v)}
    comm = [[mm(hu, hd)[i][j] - mm(hd, hu)[i][j] for j in range(3)] for i in range(3)]
    out["cp"] = det(comm).i.v != 0
    if not out["y126_invertible"]:
        out.update(rank_I=None, rank_II=None)
        return out
    k_ = mm(mm(mdir, inv3(y126)), [[mdir[j][i] for j in range(3)] for i in range(3)])
    for lab, mn in (("rank_I", k_), ("rank_II", add(k_, sc(w_, y126)))):
        hn = mm(mn, dag(mn))
        t = tr(hn)
        if t.v == 0:
            out[lab] = None
            continue
        n_ = [[C(x.r * t.inv(), x.i * t.inv()) for x in r] for r in hn]
        n2 = mm(n_, n_)
        g_ = [tr(n2), det(n_).r, tr(mm(n_, he)), tr(mm(n2, he)), tr(mm(n_, he2)), tr(mm(n2, he2))]
        out[lab] = _rank([list(x.g) for x in f + g_])
    return out


UPPER = [(i, j) for i in range(3) for j in range(i, 3)]
