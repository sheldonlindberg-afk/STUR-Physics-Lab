"""The whole renormalizable potential of PS+15's GUT scalars (the 210, the 126, the complex 10) and its one-loop running.

Fields, as real coordinates z (482 of them): the 210's canonical phi_a (T9), the 126 as s = (x + i y)/sqrt2 on the
self-dual basis of unified/so10_ps15.py's T10 (126 complex), the 10 as H = (h1 + i h2)/sqrt2. Peccei-Quinn charges
(Part V2): 16 -> 1, 10 -> -2, 126 -> +2, 210 -> 0. Every quartic invariant is a full index contraction of four of
phi_ijkl, S_ijklm, S*_ijklm, H_i, H*_i, or parity-odd, with one epsilon (with the 126 self-dual, an epsilon
next to it reduces, so these are only phi^4 (none survive) and phi phi H H* (one), written with *phi); for each
monomial type allowed by SO(10) and PQ, every contraction pattern is enumerated, its real and imaginary parts
evaluated at random fields, and an independent set kept (greedily, preferring T9's Q_1..Q_4 and T15h's D, E, F,
kappa_10 and the two universal couplings, in their own normalizations). That the beta functions then close on the
set (theory/so10_full_beta.py) checks that nothing is missing.

Normalizations: V_4 = sum_k c_k I_k / N_k. T9's quartics N = 576; T15h's couplings their T15h units (so the 126's
D, E, F are k / scale, the mass shift of the most affected multiplet per unit coupling; kappa_10 the doublet-triplet
splitting); every other invariant is divided by its largest |I| over a fixed set of unit field directions, so c = 1
is an order-one coupling there too.
"""
import itertools
import math
import os
import sys

import numpy as np

import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import so10_210_betas as B  # noqa: E402
import so10_portal_one_loop as PL  # noqa: E402

U = PL.U
N_PHI, N_S, N_H = 210, 126, 10
SL = {"p": slice(0, 210), "s": slice(210, 462), "h": slice(462, 482)}
DIM = 482
RANK = {"p": 4, "pd": 6, "S": 5, "Sc": 5, "H": 1, "Hc": 1}
FIELD = {"p": "p", "pd": "p", "S": "s", "Sc": "s", "H": "h", "Hc": "h"}
# the quartic monomial types SO(10) x PQ allows (one of each conjugate pair; the real and imaginary parts are both kept)
TYPES = {"p4": ("p", "p", "p", "p"), "p2SSc": ("p", "p", "S", "Sc"), "p2HHc": ("p", "p", "H", "Hc"),
         "p2SH": ("p", "p", "S", "H"), "SScSSc": ("S", "Sc", "S", "Sc"), "HHcHHc": ("H", "Hc", "H", "Hc"),
         "SScHHc": ("S", "Sc", "H", "Hc"), "SSHH": ("S", "S", "H", "H"), "SSScH": ("S", "S", "Sc", "H"),
         "SHHHc": ("S", "H", "H", "Hc"),
         # parity-odd (one epsilon): Lambda^4 x det = Lambda^6, so they are the plain contractions with one phi replaced by
         # its Hodge dual *phi; with the 126 present an epsilon reduces (S = i *S), so only these two types have them
         "p4odd": ("pd", "p", "p", "p"), "p2HHcodd": ("pd", "p", "H", "Hc")}
# T15h's couplings, by their contraction counts (slot pairs (i, j): number of shared indices) and N
NAMED = {"p2SSc": [("n", {(0, 1): 4, (2, 3): 5}, 2880.0), ("D", {(0, 1): 2, (0, 3): 2, (1, 2): 2, (2, 3): 3}, None),
                   ("E", {(0, 2): 2, (0, 3): 2, (1, 2): 2, (1, 3): 2, (2, 3): 1}, None),
                   ("F", {(0, 1): 3, (0, 3): 1, (1, 2): 1, (2, 3): 4}, None)],
         "p2HHc": [("10n", {(0, 1): 4, (2, 3): 1}, 24.0), ("10", {(0, 1): 3, (0, 3): 1, (1, 2): 1}, 6.0)]}
SEED = 20261207
N_DIRS = 400                                 # unit field directions for the normalization of the other invariants


def patterns(slots):
    """Every symmetric matrix of shared-index counts between the slots (no self-contraction: all antisymmetric)."""
    n = len(slots)
    r = [RANK[s] for s in slots]
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    out = []

    def rec(k, rem, cur):
        if k == len(pairs):
            if all(x == 0 for x in rem):
                out.append({p: c for p, c in cur.items() if c})
            return
        i, j = pairs[k]
        for c in range(min(rem[i], rem[j]) + 1):
            rem[i] -= c
            rem[j] -= c
            cur[(i, j)] = c
            rec(k + 1, rem, cur)
            rem[i] += c
            rem[j] += c
        del cur[(i, j)]
    rec(0, r[:], {})
    return out


def einstr(slots, pat):
    letters = "abcdefghijklmnopqrstuvwxyz"
    subs = [[] for _ in slots]
    li = 0
    for (i, j), c in sorted(pat.items()):
        for _ in range(c):
            subs[i].append(letters[li])
            subs[j].append(letters[li])
            li += 1
    return ",".join("".join(s) for s in subs) + "->"


def _perm_sign(p):
    p, sg = list(p), 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]
            p[i], p[j] = p[j], p[i]
            sg = -sg
    return sg


class Fields:
    """The tensors of a field point z."""

    def __init__(self):
        self.e4 = B.E
        e5 = PL.five_forms()
        self.ub = PL.selfdual_basis()
        self.us5 = jnp.asarray(np.einsum("Au,Aijklm->uijklm", self.ub, e5))
        # the Hodge dual (*f)_{i1..i6} = 1/4! eps_{i1..i6 abcd} f_abcd: every ordered 6-tuple, its complement sorted
        pos, src, sgn = [], [], []
        for six in itertools.combinations(range(10), 6):
            comp = tuple(k for k in range(10) if k not in six)
            for perm in itertools.permutations(six):
                pos.append(np.ravel_multi_index(perm, (10,) * 6))
                src.append(np.ravel_multi_index(comp, (10,) * 4))
                sgn.append(_perm_sign(perm + comp))
        self.dual = (np.array(pos), np.array(src), np.array(sgn, dtype=float))

    def tensors(self, z):
        phi = z[SL["p"]]
        s = (z[210:336] + 1j * z[336:462]) / math.sqrt(2)
        h = (z[462:472] + 1j * z[472:482]) / math.sqrt(2)
        f = jnp.einsum("a,aijkl->ijkl", phi, self.e4)
        pos, src, sgn = self.dual
        fd = jnp.zeros(10 ** 6).at[pos].set(sgn * f.ravel()[src]).reshape((10,) * 6)
        S = jnp.einsum("u,uijklm->ijklm", s, self.us5)
        return {"p": f, "pd": fd, "S": S, "Sc": jnp.conj(S), "H": h, "Hc": jnp.conj(h)}


class Invariant:
    def __init__(self, fields, kind, slots, pat, part, norm=None, name=None):
        self.kind, self.slots, self.pat, self.part, self.name = kind, slots, pat, part, name
        self.es = (pat if isinstance(pat, str) else einstr(slots, pat)) if pat is not None else None
        self.coords = np.concatenate([np.arange(DIM)[SL[f]] for f in sorted({FIELD[s] for s in slots}, key="psh".index)])
        self.norm = norm
        if kind == "p4":                                      # T9's own Q_a (theory/so10_210_betas.py)
            q = name

            def raw(z):
                return B.invariants(z[SL["p"]])[q]
        else:
            es, sl = self.es, slots

            def raw(z):
                t = fields.tensors(z)
                v = jnp.einsum(es, *[t[x] for x in sl], optimize="optimal")
                return jnp.real(v) if part == "re" else jnp.imag(v)
        self.raw = raw
        self.fun = jax.jit(lambda z: raw(z) / self.norm) if norm is not None else None

    def set_norm(self, n):
        self.norm = float(n)
        raw = self.raw
        self.fun = jax.jit(lambda z: raw(z) / self.norm)

    def label(self):
        return self.name or f"{self.kind}[{self.es}]{'' if self.part == 're' else ' Im'}"


def random_points(n, seed, blocks="psh"):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        z = np.zeros(DIM)
        for b in blocks:
            sl = SL[b]
            z[sl] = rng.normal(size=sl.stop - sl.start)
        out.append(z)
    return out


def from_record(fields, rec):
    """An invariant rebuilt from theory/so10_full_beta.py's record (its contraction string and normalization)."""
    if rec["kind"] == "p4":
        return Invariant(fields, "p4", tuple(rec["slots"]), None, "re", rec["norm"], rec["name"])
    return Invariant(fields, rec["kind"], tuple(rec["slots"]), rec["es"], rec["part"], rec["norm"], rec["name"])


def unit_directions(n, seed):
    """Unit field directions: each field block of unit norm, times a random weight (all three blocks present)."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        z = np.zeros(DIM)
        for b in "psh":
            sl = SL[b]
            v = rng.normal(size=sl.stop - sl.start)
            z[sl] = v / np.linalg.norm(v)
        out.append(z)
    return out


def basis(fields, n_pts=48, seed=SEED, verbose=False):
    """The independent quartic invariants, type by type, and each type's count of candidates and rank."""
    pts = [jnp.asarray(z) for z in random_points(n_pts, seed)]
    dirs = [jnp.asarray(z) for z in unit_directions(N_DIRS, seed + 1)]
    c126 = U.so10_126_coefficients()["coefficients"]
    scale = {k: max(abs(c126[r][k]) for r in c126) for k in ("D", "E", "F")}
    chosen, summary = [], {}
    for kind, slots in TYPES.items():
        if kind == "p4":
            cands = [Invariant(fields, kind, slots, None, "re", 576.0, q) for q in ("Q1", "Q2", "Q3", "Q4")]
        else:
            named = NAMED.get(kind, [])
            cands = []
            for nm, pat, n in named:
                if n is None:
                    n = 120.0 * scale[nm]
                cands.append(Invariant(fields, kind, slots, pat, "re", n, nm))
            for pat in patterns(slots):
                for part in ("re", "im"):
                    cands.append(Invariant(fields, kind, slots, pat, part))
        rows, keep = [], []
        for c in cands:
            f = jax.jit(c.raw)
            v = np.array([float(f(z)) for z in pts])
            if not np.any(np.abs(v) > 1e-9 * max(1.0, float(np.max(np.abs(v))))):
                continue
            trial = np.array(rows + [v])
            sv = np.linalg.svd(trial / np.max(np.abs(trial), axis=1, keepdims=True), compute_uv=False)
            if np.sum(sv > 1e-9 * sv[0]) == len(trial):
                rows.append(v)
                keep.append(c)
        for c in keep:
            if c.norm is None:
                f = jax.jit(c.raw)
                c.set_norm(max(abs(float(f(z))) for z in dirs))
            elif c.fun is None:
                c.set_norm(c.norm)
        summary[kind] = (len(cands), len(keep))
        chosen.extend(keep)
        if verbose:
            print(kind, len(cands), "candidates,", len(keep), "independent:", [c.label() for c in keep], flush=True)
    return chosen, summary
