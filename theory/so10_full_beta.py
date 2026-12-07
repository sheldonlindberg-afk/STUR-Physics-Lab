"""One-loop beta functions of every quartic coupling of PS+15's GUT scalars (the 210, the 126, the complex 10).

Machacek-Vaughn's general formula in functional form (theory/so10_210_betas.py, there checked on the SM Higgs and
here run on the whole field space, 482 real fields):

    16 pi^2 beta_V(z) = 1/2 Tr V''(z)^2 + 3/2 sum_AB (z theta^A theta^B z)^2 - 3 (C z) . grad V,

the generators block-diagonal (the 210's, the 126's on its self-dual 5-forms, the 10's on H; index 1 on the 10), C the
Casimir on each block (12, 25/2, 9/2: checked). With V_4 = sum_k c_k I_k / N_k (theory/so10_full_potential.py),
1/2 Tr V''^2 = sum_kl c_k c_l 1/2 Tr(H_k H_l), H_k the Hessian of I_k / N_k; each Tr(H_k H_l), and the gauge term, is
projected onto the invariants at random field points. The last term is -3 sum_legs C2(leg) c_k I_k / N_k exactly
(each invariant is homogeneous in each field): checked against the projection. Yukawa couplings (the 10's and the
126's to the 16s) are left out: they enter only the 126's and the 10's own couplings and wave-function terms.

The projection closing on the invariants (relative residual ~1e-12) checks the invariant set is complete (it first
failed by 2 %: the 126's chirality generates the parity-odd eps phi phi H H*, now in the set); the 210's
part must reproduce theory/so10_210_betas.py's exact coefficients, and the portals' part theory/so10_portal_one_loop.py's.
Writes results/theory/so10_full_beta.json (the coefficients) and prints the checks.
"""
import itertools
import json
import math
import os
import sys
import time

import numpy as np

import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
import so10_210_betas as B  # noqa: E402
import so10_full_potential as FP  # noqa: E402
import so10_portal_one_loop as PL  # noqa: E402

OUT = os.path.join(ROOT, "results", "theory", "so10_full_beta.json")
CKPT = os.path.join(os.environ.get("FULL_BETA_CKPT_DIR", "/tmp"), "so10_full_beta_ckpt.npz")
N_EXTRA = 14                       # projection points beyond the number of invariants
SEED = 20261209
CHUNK = 24                         # Hessian-vector products per batch


def five_form_generators():
    """SO(10)'s 45 generators on the 252 5-forms (index 1 on the 10), as in so10_210_betas.generators_210."""
    e = PL.five_forms()
    keys = PL.FIVE
    idx = tuple(np.array(keys).T)
    out = []
    for i, j in itertools.combinations(range(10), 2):
        t = np.zeros((10, 10))
        t[i, j], t[j, i] = 1 / math.sqrt(2), -1 / math.sqrt(2)
        g = (np.einsum("in,anjklm->aijklm", t, e) + np.einsum("jn,ainklm->aijklm", t, e)
             + np.einsum("kn,aijnlm->aijklm", t, e) + np.einsum("ln,aijknm->aijklm", t, e)
             + np.einsum("mn,aijkln->aijklm", t, e))
        out.append(g[(slice(None),) + idx].T)
    return np.array(out)


def generators(fields):
    """theta^A on the 482 real coordinates, and the leakage of the 126's off its self-dual subspace (must vanish)."""
    th = np.zeros((45, FP.DIM, FP.DIM))
    th[:, FP.SL["p"], FP.SL["p"]] = B.generators_210()
    g5 = five_form_generators()
    ub = fields.ub
    t = np.einsum("au,Aab,bv->Auv", ub.conj(), g5, ub)
    leak = float(np.max(np.abs(np.einsum("Aab,bv->Aav", g5, ub) - np.einsum("au,Auv->Aav", ub, t))))
    x, y = slice(210, 336), slice(336, 462)
    th[:, x, x], th[:, x, y] = t.real, -t.imag
    th[:, y, x], th[:, y, y] = t.imag, t.real
    t10 = []
    for i, j in itertools.combinations(range(10), 2):
        m = np.zeros((10, 10))
        m[i, j], m[j, i] = 1 / math.sqrt(2), -1 / math.sqrt(2)
        t10.append(m)
    t10 = np.array(t10)
    th[:, 462:472, 462:472] = t10
    th[:, 472:482, 472:482] = t10
    return th, leak


CASIMIR = {"p": 12.0, "pd": 12.0, "S": 12.5, "Sc": 12.5, "H": 4.5, "Hc": 4.5}


def hessian(inv, z):
    """The Hessian of inv.fun on its own coordinates at z (one compiled Hessian-vector product per invariant)."""
    c = inv.coords
    if not hasattr(inv, "_hvp"):
        ci = jnp.asarray(c)

        def f(zz, vs):
            def sub(w):
                return inv.fun(zz.at[ci].set(w))
            w0 = zz[ci]
            return jax.vmap(lambda v: jax.jvp(jax.grad(sub), (w0,), (v,))[1])(vs)
        inv._hvp = jax.jit(f)
    zj = jnp.asarray(z)
    eye = np.eye(len(c))
    rows = []
    for i in range(0, len(c), CHUNK):
        blk = eye[i:i + CHUNK]
        pad = CHUNK - len(blk)
        if pad:
            blk = np.vstack([blk, np.zeros((pad, len(c)))])
        rows.append(np.asarray(inv._hvp(zj, jnp.asarray(blk)))[:CHUNK - pad])
    return np.vstack(rows)


def main():
    t0 = time.perf_counter()
    fields = FP.Fields()
    invs, summary = FP.basis(fields)
    n = len(invs)
    th, leak = generators(fields)
    cas = np.einsum("Aba,Abc->ac", th, th)
    cas_blocks = {b: (float(np.min(np.diag(cas)[FP.SL[b]])), float(np.max(np.diag(cas)[FP.SL[b]]))) for b in "psh"}
    cas_off = float(np.max(np.abs(cas - np.diag(np.diag(cas)))))
    pts = FP.random_points(n + N_EXTRA, SEED)
    a = np.zeros((len(pts), n))
    pairs = [(k, l) for k in range(n) for l in range(k, n)]
    tgt = np.zeros((len(pts), len(pairs)))
    g4 = np.zeros(len(pts))
    lin_num = np.zeros((len(pts), n))
    # each point's traces are kept in a checkpoint (scratch, not an output), so an interrupted run resumes
    labels = [inv.label() for inv in invs]
    done = 0
    if os.path.exists(CKPT):
        ck = np.load(CKPT, allow_pickle=False)
        if list(ck["labels"]) == labels and ck["a"].shape == a.shape:
            done = int(ck["done"])
            a[:done], tgt[:done], g4[:done], lin_num[:done] = ck["a"][:done], ck["tgt"][:done], ck["g4"][:done], ck["lin_num"][:done]
    for ip, z in enumerate(pts):
        if ip < done:
            continue
        zj = jnp.asarray(z)
        hs = []
        for k, inv in enumerate(invs):
            a[ip, k] = float(inv.fun(zj))
            hs.append(hessian(inv, z))
            gk = np.asarray(jax.grad(inv.fun)(zj))
            lin_num[ip, k] = -3 * float((cas @ z) @ gk)
        for ip2, (k, l) in enumerate(pairs):
            ck, cl = invs[k].coords, invs[l].coords
            common, ik, il = np.intersect1d(ck, cl, return_indices=True)
            if len(common) == 0:
                continue
            hk = hs[k][np.ix_(ik, ik)]
            hl = hs[l][np.ix_(il, il)]
            tr = float(np.sum(hk * hl))
            tgt[ip, ip2] = 0.5 * tr if k == l else tr
        u = np.einsum("Aab,b->Aa", th, z)
        gram = u @ u.T
        g4[ip] = 1.5 * float(np.sum(gram * gram))
        np.savez(CKPT, labels=np.array(labels), a=a, tgt=tgt, g4=g4, lin_num=lin_num, done=ip + 1)
        print(f"  point {ip + 1}/{len(pts)}  {time.perf_counter() - t0:.0f} s", file=sys.stderr, flush=True)
    sc = np.max(np.abs(a), axis=0)
    an = a / sc

    def proj(y):
        coef, *_ = np.linalg.lstsq(an, y, rcond=None)
        r = float(np.max(np.abs(an @ coef - y)) / max(np.max(np.abs(y)), 1e-300))
        return coef / sc, r
    p = np.zeros((n, len(pairs)))
    res = 0.0
    zero_tol = 1e-12 * float(np.max(np.abs(tgt)))     # a pair whose trace is rounding-sized everywhere does not run
    n_zero = 0
    for j in range(len(pairs)):
        if np.max(np.abs(tgt[:, j])) > zero_tol:
            p[:, j], r = proj(tgt[:, j])
            res = max(res, r)
        else:
            n_zero += 1
    k4, r4 = proj(g4)
    res = max(res, r4)
    lin = np.array([-3 * sum(CASIMIR[s] for s in inv.slots) for inv in invs])
    lin_dev = float(np.max(np.abs(lin_num - a * lin[None, :])) / np.max(np.abs(lin_num)))
    out = {"invariants": [{"label": inv.label(), "kind": inv.kind, "slots": list(inv.slots), "es": inv.es,
                           "part": inv.part, "name": inv.name, "norm": inv.norm} for inv in invs],
           "summary": {k: list(v) for k, v in summary.items()}, "pairs": pairs, "P": p.tolist(), "K": k4.tolist(),
           "lin": lin.tolist(), "residual": res, "lin_dev": lin_dev, "leak": leak, "casimir": cas_blocks,
           "casimir_off": cas_off, "n_points": len(pts), "n_zero_pairs": n_zero}
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    out["elapsed"] = time.perf_counter() - t0
    return out


def coefficient(o, m, k, l):
    k, l = min(k, l), max(k, l)
    return o["P"][m][o["pairs"].index([k, l]) if isinstance(o["pairs"][0], list) else o["pairs"].index((k, l))]


def report(o):
    inv = o["invariants"]
    names = [i["label"] for i in inv]
    w = ["=" * 78, "ONE-LOOP BETA FUNCTIONS OF THE WHOLE 210 + 126 + 10 POTENTIAL (PS+15, PQ)", "=" * 78]
    w.append("  Independent quartic invariants per type (candidates' real and imaginary parts -> kept):")
    for k, (c, r) in o["summary"].items():
        w.append(f"     {k:7s} {c:4d} -> {r}")
    w.append(f"  {len(inv)} real quartic couplings in all; the projection used {o['n_points']} random field points;"
             f" {o['n_zero_pairs']} of the {len(o['pairs'])} coupling pairs give no running (their traces are rounding-sized).")
    w.append("  The invariants (N: the normalization, V_4 = sum c I / N):")
    for i in inv:
        w.append(f"     {i['label']:42s} N = {i['norm']:.6g}")
    idx = {i["name"]: n for n, i in enumerate(inv) if i["name"]}
    lam = [idx[q] for q in ("Q1", "Q2", "Q3", "Q4")]
    # the 210's part against theory/so10_210_betas.py
    c210 = B.coefficients()
    dev210 = 0.0
    for a_, m in enumerate(lam):
        for (b_, c_), v in c210["M"].items():
            dev210 = max(dev210, abs(coefficient(o, m, lam[b_], lam[c_]) - float(v[a_])))
        dev210 = max(dev210, abs(o["K"][m] - float(c210["K"][a_])))
    lin210 = max(abs(o["lin"][m] - float(c210["lin"][0])) for m in lam)
    # the portals' part against theory/so10_portal_one_loop.py (its units: the same N)
    import so10_210_one_loop as L
    ol = L.OneLoop(math.sqrt(4 * math.pi / 33.47))
    pcoef, _ = PL.beta_portal(PL.Portal(ol))
    devp = 0.0
    for (k, l), c in pcoef.items():
        if "F" in (k, l):                      # F is n (F = 0.1 n on the self-dual 126), not a separate invariant
            continue
        for a_, m in enumerate(lam):
            devp = max(devp, abs(coefficient(o, m, idx[k], idx[l]) - float(c[a_])))
    w.append(f"  The 210's own coefficients (theory/so10_210_betas.py) reproduced to {dev210:.1e}; the gauge-quartic"
             f" term {lin210:.1e}; the portals' part of the 210's betas (theory/so10_portal_one_loop.py) to {devp:.1e}.")
    checks = [
        (f"the 126's generators keep it self-dual (leakage {o['leak']:.0e})", o["leak"] < 1e-12),
        ("the Casimirs are 12, 25/2, 9/2 on the 210, the 126 and the 10 ("
         + ", ".join(f"{v[0]:.6g}-{v[1]:.6g}" for v in o["casimir"].values()) + f"; off-diagonal {o['casimir_off']:.0e})",
         all(abs(v[0] - c) < 1e-9 and abs(v[1] - c) < 1e-9 for v, c in zip(o["casimir"].values(), (12, 12.5, 4.5)))
         and o["casimir_off"] < 1e-12),
        (f"the beta functions close on the {len(inv)} invariants (residual {o['residual']:.0e} < 1e-8)", o["residual"] < 1e-8),
        (f"-3 (C z).grad V is -3 sum C2 per leg times each invariant (deviation {o['lin_dev']:.0e})", o["lin_dev"] < 1e-10),
        ("the 210's part reproduces theory/so10_210_betas.py (< 1e-6) and its -144 g^2", dev210 < 1e-6 and lin210 < 1e-9),
        ("the portals' part of the 210's betas reproduces theory/so10_portal_one_loop.py (< 1e-6)", devp < 1e-6),
    ]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
