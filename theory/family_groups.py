"""Exact group theory for theory/ps15_family_symmetry.py: the family groups, their subgroups, the Yukawa matrices each
subgroup (and each residual CP) allows, and the classes of PS+15's two Yukawa matrices up to conjugation.

Numbers are exact: Q(omega) (omega = exp(2 pi i/3)) for group matrices and invariant subspaces, Q(zeta_12) = Q(omega)
+ i Q(omega) for the real subspaces that residual CP leaves, Fractions throughout. Nothing here is fitted or measured.
"""
from fractions import Fraction as Fr
import itertools
from typing import Any, Dict, List, Sequence, Tuple

# ---------------------------------------------------------------------------------------------------------------------
# Q(omega): a + b omega, omega^2 = -1 - omega


class Qw:
    __slots__ = ("a", "b")

    def __init__(self, a: Any = 0, b: Any = 0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(self, o: "Qw") -> "Qw":
        return Qw(self.a + o.a, self.b + o.b)

    def __sub__(self, o: "Qw") -> "Qw":
        return Qw(self.a - o.a, self.b - o.b)

    def __neg__(self) -> "Qw":
        return Qw(-self.a, -self.b)

    def __mul__(self, o: "Qw") -> "Qw":
        return Qw(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a - self.b * o.b)

    def conj(self) -> "Qw":
        return Qw(self.a - self.b, -self.b)

    def inv(self) -> "Qw":
        n = self.a * self.a - self.a * self.b + self.b * self.b
        c = self.conj()
        return Qw(c.a / n, c.b / n)

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0

    def key(self) -> Tuple[Fr, Fr]:
        return (self.a, self.b)

    def __eq__(self, o: object) -> bool:
        return isinstance(o, Qw) and self.a == o.a and self.b == o.b

    def __hash__(self) -> int:
        return hash((self.a, self.b))

    def cx(self) -> complex:
        return complex(float(self.a) - float(self.b) / 2, float(self.b) * 3 ** 0.5 / 2)


ZERO, ONE, OMEGA = Qw(0), Qw(1), Qw(0, 1)
OMEGA2 = OMEGA * OMEGA


# Q(zeta_12) = z1 + i z2 with z1, z2 in Q(omega): only + - * and conjugation are needed
class Q12:
    __slots__ = ("re", "im")

    def __init__(self, re: Qw, im: Qw | None = None):
        self.re, self.im = re, (im if im is not None else Qw())

    def __add__(self, o: "Q12") -> "Q12":
        return Q12(self.re + o.re, self.im + o.im)

    def __sub__(self, o: "Q12") -> "Q12":
        return Q12(self.re - o.re, self.im - o.im)

    def __mul__(self, o: "Q12") -> "Q12":
        return Q12(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def conj(self) -> "Q12":
        return Q12(self.re.conj(), -self.im.conj())

    def comps(self) -> Tuple[Fr, Fr, Fr, Fr]:
        """Rational coordinates on the Q-basis 1, omega, i, i omega."""
        return (self.re.a, self.re.b, self.im.a, self.im.b)

    def cx(self) -> complex:
        return self.re.cx() + 1j * self.im.cx()


# ---------------------------------------------------------------------------------------------------------------------
# matrices over Qw (lists of lists)

def mat(rows: Sequence[Sequence[Any]]) -> List[List[Qw]]:
    return [[x if isinstance(x, Qw) else Qw(x) for x in r] for r in rows]


def mmul(a: List[List[Qw]], b: List[List[Qw]]) -> List[List[Qw]]:
    n, m, k = len(a), len(b[0]), len(b)
    out = []
    for i in range(n):
        row = []
        for j in range(m):
            acc = Qw()
            for t in range(k):
                if not a[i][t].is_zero() and not b[t][j].is_zero():
                    acc = acc + a[i][t] * b[t][j]
            row.append(acc)
        out.append(row)
    return out


def mtrans(a: List[List[Qw]]) -> List[List[Qw]]:
    return [list(r) for r in zip(*a)]


def mconj(a: List[List[Qw]]) -> List[List[Qw]]:
    return [[x.conj() for x in r] for r in a]


def mkey(a: List[List[Qw]]) -> Tuple:
    return tuple(x.key() for r in a for x in r)


def block(a: List[List[Qw]], b: List[List[Qw]]) -> List[List[Qw]]:
    n, m = len(a), len(b)
    return [list(a[i]) + [ZERO] * m for i in range(n)] + [[ZERO] * n + list(b[j]) for j in range(m)]


def identity(n: int) -> List[List[Qw]]:
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


# ---------------------------------------------------------------------------------------------------------------------
# the groups, from generators (the bases of Altarelli-Feruglio, Rev. Mod. Phys. 82 (2010) 2701 for A4; King-Luhn,
# Rept. Prog. Phys. 76 (2013) 056201 for S4; Ishimori et al., Prog. Theor. Phys. Suppl. 183 (2010) 1 for Delta(27)).
# Every statement about them used below (order, classes, irreducibility, exponent) is checked, not assumed.

S_GEN = mat([[1, 0, 0], [0, -1, 0], [0, 0, -1]])
T_GEN = mat([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
U_GEN = mat([[-1, 0, 0], [0, 0, -1], [0, -1, 0]])
D_GEN = mat([[1, 0, 0], [0, OMEGA, 0], [0, 0, OMEGA2]])
# S4's doublet in the same presentation: S -> 1, T -> diag(omega, omega^2), U -> swap
S2, T2, U2 = identity(2), mat([[OMEGA, 0], [0, OMEGA2]]), mat([[0, 1], [1, 0]])


def generate(gens: Sequence[List[List[Qw]]]) -> List[List[List[Qw]]]:
    n = len(gens[0])
    els = {mkey(identity(n)): identity(n)}
    frontier = [identity(n)]
    while frontier:
        new = []
        for g in frontier:
            for h in gens:
                p = mmul(g, h)
                k = mkey(p)
                if k not in els:
                    els[k] = p
                    new.append(p)
        frontier = new
    return [els[k] for k in sorted(els)]


def family_reps() -> Dict[str, Dict[str, Any]]:
    """Each family representation: the 3 x 3 matrices of every group element, in a fixed order, with the abstract
    group's multiplication carried by the generators (the S4 2 + 1 forms are built as block-diagonal companions of
    S4's 3, so they represent the same group: a check confirms the companion group has order 24)."""
    out: Dict[str, Dict[str, Any]] = {}
    a4 = generate([S_GEN, T_GEN])
    s4 = generate([S_GEN, T_GEN, U_GEN])
    s4p = generate([S_GEN, T_GEN, [[-x for x in r] for r in U_GEN]])
    out["A4 (3)"] = {"group": "A4", "els": a4}
    out["S4 (3)"] = {"group": "S4", "els": s4}
    out["S4 (3')"] = {"group": "S4", "els": s4p}
    for lab, sgn in (("S4 (2+1)", 1), ("S4 (2+1')", -1)):
        comp = generate([block(S_GEN, block(S2, mat([[1]]))), block(T_GEN, block(T2, mat([[1]]))),
                         block(U_GEN, block(U2, mat([[sgn]])))])
        image = {mkey(m_): m_ for m_ in ([r[3:] for r in g[3:]] for g in comp)}
        # not faithful (kernel Z2 x Z2): S4 acts on the families through its image, S3, which is what is kept
        out[lab] = {"group": "S4 via S3", "els": [image[k] for k in sorted(image)], "companion_order": len(comp)}
    d27 = generate([T_GEN, D_GEN])
    out["Delta(27) (3)"] = {"group": "Delta(27)", "els": d27}
    out["Delta(27) (3bar)"] = {"group": "Delta(27)", "els": [mconj(g) for g in d27]}
    return out


def group_facts(els: List[List[List[Qw]]]) -> Dict[str, Any]:
    """Order, number of conjugacy classes, sum |chi|^2 (= order iff irreducible), exponent, of the matrix group."""
    keys = [mkey(g) for g in els]
    idx = {k: n for n, k in enumerate(keys)}
    inv = [idx[mkey(_inverse(g))] for g in els]
    seen, classes = set(), 0
    for n, g in enumerate(els):
        if n in seen:
            continue
        classes += 1
        for m, h in enumerate(els):
            seen.add(idx[mkey(mmul(mmul(h, g), els[inv[m]]))])
    chi2 = Fr(0)
    for g in els:
        t = g[0][0] + g[1][1] + g[2][2]
        chi2 += (t * t.conj()).a                      # |t|^2 is rational for t in Q(omega)
    ident = mkey(identity(len(els[0])))
    expo = 1
    for g in els:
        k, p = 1, g
        while mkey(p) != ident:
            p = mmul(p, g)
            k += 1
        expo = expo * k // _gcd(expo, k)
    return {"order": len(els), "classes": classes, "sum_chi2": chi2, "exponent": expo}


def _gcd(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return a


def _inverse(g: List[List[Qw]]) -> List[List[Qw]]:
    """Inverse of a group element: the matrices here are unitary, so it is the conjugate transpose."""
    return mtrans(mconj(g))


# ---------------------------------------------------------------------------------------------------------------------
# subgroups

def subgroups(els: List[List[List[Qw]]]) -> List[frozenset]:
    """Every subgroup, as a frozenset of element indices: the closures of all pairs (each subgroup of A4, S4 and
    Delta(27) is generated by two elements; a check confirms triples add none)."""
    keys = [mkey(g) for g in els]
    idx = {k: n for n, k in enumerate(keys)}
    table = [[idx[mkey(mmul(a, b))] for b in els] for a in els]
    e = idx[mkey(identity(len(els[0])))]
    found = set()
    for i in range(len(els)):
        for j in range(i, len(els)):
            found.add(_closure(table, (i, j), e))
    return sorted(found, key=lambda s: (len(s), sorted(s)))


def _closure(table: List[List[int]], gens: Sequence[int], e: int) -> frozenset:
    sub = {e} | set(gens)
    frontier = list(sub)
    while frontier:
        new = []
        for a in frontier:
            for b in list(sub):
                for c in (table[a][b], table[b][a]):
                    if c not in sub:
                        sub.add(c)
                        new.append(c)
        frontier = new
    return frozenset(sub)


def mult_table(els: List[List[List[Qw]]]) -> List[List[int]]:
    keys = [mkey(g) for g in els]
    idx = {k: n for n, k in enumerate(keys)}
    return [[idx[mkey(mmul(a, b))] for b in els] for a in els]


def subgroup_name(sub: frozenset, els: List[List[List[Qw]]]) -> str:
    """Its isomorphism type from its order and element orders (enough for every subgroup that occurs here)."""
    ident = mkey(identity(len(els[0])))
    orders = []
    for n in sub:
        g, p, k = els[n], els[n], 1
        while mkey(p) != ident:
            p = mmul(p, g)
            k += 1
        orders.append(k)
    n, mx = len(sub), max(orders)
    if n == 1:
        return "1"
    if mx == n:
        return f"Z{n}"
    names = {4: "Z2xZ2", 6: "S3", 8: "D4", 9: "Z3xZ3", 12: "A4", 24: "S4", 27: "Delta(27)"}
    return names.get(n, f"order {n}")


# ---------------------------------------------------------------------------------------------------------------------
# the Yukawa matrices a residual symmetry allows

UPPER = [(i, j) for i in range(3) for j in range(i, 3)]


def sym_from_vec(v: Sequence[Any]) -> List[List[Any]]:
    m = [[None] * 3 for _ in range(3)]
    for (i, j), x in zip(UPPER, v):
        m[i][j] = m[j][i] = x
    return m


def vec_from_sym(m: List[List[Any]]) -> List[Any]:
    return [m[i][j] for i, j in UPPER]


def rref_qw(rows: List[List[Qw]]) -> List[List[Qw]]:
    rows = [list(r) for r in rows]
    out, col, n = [], 0, len(rows[0]) if rows else 0
    for col in range(n):
        piv = next((r for r in rows if not r[col].is_zero()), None)
        if piv is None:
            continue
        rows.remove(piv)
        inv = piv[col].inv()
        piv = [x * inv for x in piv]
        rows = [[x - r[col] * y for x, y in zip(r, piv)] for r in rows]
        out = [[x - r[col] * y for x, y in zip(r, piv)] for r in out]
        out.append(piv)
    out.sort(key=lambda r: next(k for k, x in enumerate(r) if not x.is_zero()))
    return out


def rref_q(rows: List[List[Fr]]) -> List[List[Fr]]:
    rows = [list(r) for r in rows]
    out, n = [], len(rows[0]) if rows else 0
    for col in range(n):
        piv = next((r for r in rows if r[col] != 0), None)
        if piv is None:
            continue
        rows.remove(piv)
        piv = [x / piv[col] for x in piv]
        rows = [[x - r[col] * y for x, y in zip(r, piv)] for r in rows]
        out = [[x - r[col] * y for x, y in zip(r, piv)] for r in out]
        out.append(piv)
    out.sort(key=lambda r: next(k for k, x in enumerate(r) if x != 0))
    return out


def transform(y: List[List[Any]], g: List[List[Qw]]) -> List[List[Any]]:
    """g^T Y g."""
    return mmul(mmul(mtrans(g), y), g)


def invariant_space(sub: frozenset, els: List[List[List[Qw]]]) -> List[List[Qw]]:
    """Inv(K) = {Y symmetric: rho(k)^T Y rho(k) = Y for k in K}: the Reynolds average of each symmetric unit matrix,
    reduced (complex dimension = number of rows; each row is the 6 upper entries of a basis matrix)."""
    imgs = []
    for (i, j) in UPPER:
        e = [[ZERO] * 3 for _ in range(3)]
        e[i][j] = e[j][i] = ONE
        acc = [[ZERO] * 3 for _ in range(3)]
        for n in sub:
            t = transform(e, els[n])
            acc = [[a + b for a, b in zip(r, s)] for r, s in zip(acc, t)]
        imgs.append(vec_from_sym(acc))
    return rref_qw(imgs)


def cp_space(basis: List[List[Qw]], x: List[List[Qw]]) -> List[List[Q12]]:
    """The real subspace {Y = sum (s_n + i t_n) B_n: X^T Y X = conj(Y)} of Inv(K), residual CP Y -> X^T conj... as
    real-coefficient basis matrices (each a list of 6 Q12 entries). Solved over Q in the coordinates 1, w, i, iw."""
    n = len(basis)
    if n == 0:
        return []
    cols = []                                      # one column per real unknown: s_1..s_n, t_1..t_n
    for k in range(2 * n):
        b = basis[k % n]
        unit = Q12(ONE) if k < n else Q12(ZERO, ONE)
        y = sym_from_vec([Q12(e) * unit for e in b])
        lhs = _mmul12(_mmul12(_lift(mtrans(x)), y), _lift(x))
        rhs = [[e.conj() for e in r] for r in y]
        cols.append([c for i, j in UPPER for c in (lhs[i][j] - rhs[i][j]).comps()])
    eqs = [[cols[k][r] for k in range(2 * n)] for r in range(len(cols[0]))]
    null = _nullspace_q(eqs, 2 * n)
    out = []
    for v in null:
        out.append([sum((Q12(b[e]) * Q12(Qw(v[k]), Qw(v[n + k])) for k, b in enumerate(basis)), Q12(ZERO))
                    for e in range(6)])
    return out


def _lift(m: List[List[Qw]]) -> List[List[Q12]]:
    return [[Q12(x) for x in r] for r in m]


def _mmul12(a: List[List[Q12]], b: List[List[Q12]]) -> List[List[Q12]]:
    return [[sum((a[i][t] * b[t][j] for t in range(3)), Q12(ZERO)) for j in range(3)] for i in range(3)]


def _nullspace_q(eqs: List[List[Fr]], n: int) -> List[List[Fr]]:
    r = rref_q([e for e in eqs if any(x != 0 for x in e)]) if eqs else []
    pivots = [next(k for k, x in enumerate(row) if x != 0) for row in r]
    free = [k for k in range(n) if k not in pivots]
    out = []
    for f in free:
        v = [Fr(0)] * n
        v[f] = Fr(1)
        for row, p in zip(r, pivots):
            v[p] = -row[f]
        out.append(v)
    return out


def space_key(kind: str, basis: List[List[Any]]) -> Tuple:
    """A canonical key of a subspace: complex ('C': RREF over Q(omega)) or real ('R': RREF over Q of the rational
    coordinates)."""
    if kind == "C":
        return ("C", tuple(tuple(x.key() for x in r) for r in rref_qw(basis))) if basis else ("C", ())
    rows = [[c for e in r for c in e.comps()] for r in basis]
    return ("R", tuple(tuple(r) for r in rref_q(rows))) if rows else ("R", ())


def act(kind: str, basis: List[List[Any]], g: List[List[Qw]]) -> List[List[Any]]:
    """The subspace moved by a family rotation g: Y -> g^T Y g."""
    if kind == "C":
        return [vec_from_sym(transform(sym_from_vec(b), g)) for b in basis]
    gl = _lift(g)
    return [vec_from_sym(_mmul12(_mmul12(_lift(mtrans(g)), sym_from_vec(b)), gl)) for b in basis]


# ---------------------------------------------------------------------------------------------------------------------
# field options and classes

def field_options(rep: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Every (K, residual CP) a Yukawa matrix can keep in this family representation: K any subgroup; CP either
    absent or X = rho(h) for h in G (canonical CP composed with a group element; these bases have rho(G)* = rho(G)),
    kept when consistent with K (X rho(k)* X^-1 in rho(K) for every k in K, and (CP)^2 = X X* in rho(K)). The real
    space is kept only if its real dimension equals Inv(K)'s complex dimension (CP consistent on the space)."""
    els = rep["els"]
    keys = [mkey(g) for g in els]
    idx = {k: n for n, k in enumerate(keys)}
    opts: Dict[Tuple, Dict[str, Any]] = {}
    for sub in rep["subgroups"]:
        basis = invariant_space(sub, els)
        name = subgroup_name(sub, els)
        if not basis:
            continue
        k_c = space_key("C", basis)
        opts.setdefault(k_c, {"kind": "C", "basis": basis, "key": k_c, "K": name, "K_order": len(sub), "cp": None,
                              "dim": len(basis)})
        for h, x in enumerate(els):
            xinv = _inverse(x)
            if not all(idx.get(mkey(mmul(mmul(x, mconj(els[k])), xinv))) in sub for k in sub):
                continue
            if idx.get(mkey(mmul(x, mconj(x)))) not in sub:
                continue
            real = cp_space(basis, x)
            if len(real) != len(basis):
                continue
            k_r = space_key("R", real)
            opts.setdefault(k_r, {"kind": "R", "basis": real, "key": k_r, "K": name, "K_order": len(sub),
                                  "cp": h, "dim": len(real)})
    return list(opts.values())


def classes(reps: Dict[str, Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Every pair (10's option, 126's option) in every representation, up to a common family rotation by the group
    (both spaces moved together), and merged across representations when the pair of spaces is the same."""
    seen: Dict[Tuple, Dict[str, Any]] = {}
    for lab, rep in reps.items():
        opts = rep["options"]
        moved = [[space_key(o["kind"], act(o["kind"], o["basis"], g)) for g in rep["els"]] for o in opts]
        for a, b in itertools.product(range(len(opts)), repeat=2):
            canon = min((moved[a][g], moved[b][g]) for g in range(len(rep["els"])))
            if canon in seen:
                if lab not in seen[canon]["reps"]:
                    seen[canon]["reps"].append(lab)
                continue
            seen[canon] = {"reps": [lab], "f10": opts[a], "f126": opts[b]}
    return list(seen.values())
