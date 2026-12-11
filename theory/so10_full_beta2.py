"""Two-loop beta functions of every quartic coupling of PS+15's GUT scalars (the 210, the 126, the complex 10).

theory/so10_full_beta.py gives the one-loop betas of the 29 real quartics (results/theory/so10_full_beta.json). Here the
two-loop gauge and gauge-scalar terms, from theory/two_loop_contracted.py (theory/general_rge.py's general formulas,
contracted with a field point; checked there term by term against the full tensors on an SU(2) model), at the same
kind of random field points, projected onto the 29 invariants:

    (16 pi^2)^2 beta^(2)(c_m) = g^6 K2_m + g^4 sum_k L2_mk c_k + g^2 sum_{k<=l} P2_m,kl c_k c_l,

and the SO(10) coupling's two-loop coefficient b2 over the same fields as the one-loop b (three families of 16s, the
210, the 126, the complex 10 and the complex scalar 16). Left out, and stated: the pure-scalar lambda^3 terms (they
need lambda with three free indices; at the Planck window's |c| ~ 1e-3 they are ~(c / g^2)^2 ~ 1e-5 of the g^6
terms), every two-loop Yukawa term, and the 16's quartics (as at one loop). The scalar 16 enters only through
S2(S), as in the one-loop b.

Checks: the small-model agreement; the SM's two-loop gauge coefficients; the projections closing on the invariants;
the one-loop pieces of the same pipeline reproducing so10_full_beta.json; Euler's form of (C z) . grad H against the
direct derivative on the full model.
Writes results/theory/so10_full_beta2.json.
"""
import json
import math
import os
import sys
import time

import numpy as np
import scipy.sparse as sps

import jax
import jax.numpy as jnp

jax.config.update("jax_enable_x64", True)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
import so10_full_beta as FB  # noqa: E402
import so10_full_potential as FP  # noqa: E402
import two_loop_contracted as TL  # noqa: E402

OUT = os.path.join(ROOT, "results", "theory", "so10_full_beta2.json")
ONE = os.path.join(ROOT, "results", "theory", "so10_full_beta.json")
CKPT = os.path.join(os.environ.get("FULL_BETA_CKPT_DIR", "/tmp"), "so10_full_beta2_ckpt.npz")
ZERO_TOL = 1e-12                   # columns below this fraction of the largest entry are roundoff of exact zeros
N_EXTRA = 14                       # projection points beyond the number of invariants
SEED = 20261210
C2G = 8.0                          # SO(10)'s adjoint Casimir (index 1 on the 10)
N_FAMILIES = 3
INDEX = {"10": 1.0, "16": 2.0, "126": 35.0, "210": 56.0}      # Dynkin indices (index 1 on the 10)
DIMS = {"10": 10, "16": 16, "126": 126, "210": 210}


def casimir(rep):
    return INDEX[rep] * 45 / DIMS[rep]


def scalar_list():
    """(real-field index, Casimir) per scalar multiplet above M_GUT, as theory/ps15_planck_running.gauge_b counts them."""
    return [(INDEX["210"], casimir("210")), (2 * INDEX["126"], casimir("126")), (2 * INDEX["10"], casimir("10")),
            (2 * INDEX["16"], casimir("16"))]


def main():
    t0 = time.perf_counter()
    with open(ONE, encoding="utf-8") as fh:
        one = json.load(fh)
    fields = FP.Fields()
    invs = [FP.from_record(fields, r) for r in one["invariants"]]
    n = len(invs)
    th, _ = FB.generators(fields)
    sp = [sps.csr_matrix(t) for t in th]
    cas = np.einsum("Aba,Abc->ac", th, th)
    cdiag = np.diag(cas)
    kappa = [sum(FB.CASIMIR[s] for s in inv.slots) for inv in invs]
    scal = scalar_list()
    s2s = sum(t for t, _ in scal)
    s2f = 2 * N_FAMILIES * INDEX["16"]                     # Weyl 16s doubled with their conjugates
    fermions = [(INDEX["16"], casimir("16"))] * N_FAMILIES
    b2 = TL.gauge_b2(C2G, fermions, scal)
    b1 = -11 / 3 * C2G + 2 / 3 * N_FAMILIES * INDEX["16"] + sum(t for t, _ in scal) / 6
    pairs = [(k, l) for k in range(n) for l in range(k, n)]
    pts = FP.random_points(n + N_EXTRA, SEED)
    a = np.zeros((len(pts), n))
    k2 = np.zeros(len(pts))
    l2 = np.zeros((len(pts), n))
    p2 = np.zeros((len(pts), len(pairs)))
    o4 = np.zeros(len(pts))
    o2 = np.zeros((len(pts), n))
    oq = np.zeros((len(pts), len(pairs)))
    labels = [inv.label() for inv in invs]
    done = 0
    if os.path.exists(CKPT):
        ck = np.load(CKPT, allow_pickle=False)
        if list(ck["labels"]) == labels and ck["a"].shape == a.shape:
            done = int(ck["done"])
            for nm, arr in (("a", a), ("k2", k2), ("l2", l2), ("p2", p2), ("o4", o4), ("o2", o2), ("oq", oq)):
                arr[:done] = ck[nm][:done]
    euler_dev = math.nan
    for ip, z in enumerate(pts):
        if ip < done and ip > 0:
            continue
        zj = jnp.asarray(z)
        hs, vs = [], []
        for k, inv in enumerate(invs):
            a[ip, k] = float(inv.fun(zj))
            h = np.zeros((FP.DIM, FP.DIM))
            c = inv.coords
            h[np.ix_(c, c)] = FB.hessian(inv, z)
            hs.append(h)
            vs.append(np.asarray(jax.grad(inv.fun)(zj)))
        dhc = [TL.euler(hs[k], kappa[k], cdiag) for k in range(n)]
        if ip == 0:
            # Euler's form against the direct derivative of the Hessian along C z, on two invariants
            cz = jnp.asarray(cas @ z)
            dev = 0.0
            for k in (0, n - 1):
                f = invs[k].fun
                direct = np.asarray(jax.jvp(lambda x: jax.hessian(f)(x), (zj,), (cz,))[1])
                dev = max(dev, float(np.max(np.abs(direct - dhc[k])) / np.max(np.abs(direct))))
            euler_dev = dev
            if ip < done:
                continue
        g6, g4, g2 = TL.two_loop(z, th, C2G, s2s, s2f, hs, vs, dhc, sp=sp)
        q4, q2, qq = TL.one_loop(z, th, hs, vs)
        k2[ip], l2[ip], o4[ip], o2[ip] = g6, g4, q4, q2
        for j, (k, l) in enumerate(pairs):
            p2[ip, j] = g2[k, l] + g2[l, k] if k != l else g2[k, k]
            oq[ip, j] = qq[k, l] + qq[l, k] if k != l else qq[k, k]
        np.savez(CKPT, labels=np.array(labels), a=a, k2=k2, l2=l2, p2=p2, o4=o4, o2=o2, oq=oq, done=ip + 1)
        print(f"  point {ip + 1}/{len(pts)}  {time.perf_counter() - t0:.0f} s", file=sys.stderr, flush=True)
    sc = np.max(np.abs(a), axis=0)
    an = a / sc
    res = {"two": 0.0, "one": 0.0}
    zeroed = {"two": 0, "one": 0}
    scale = {"two": max(np.max(np.abs(k2)), np.max(np.abs(l2)), np.max(np.abs(p2))),
             "one": max(np.max(np.abs(o4)), np.max(np.abs(o2)), np.max(np.abs(oq)))}

    def proj(y, key):
        # a column below ZERO_TOL of its loop order's largest entry is roundoff of a term that vanishes identically
        # (e.g. two invariants whose legs cannot pair, such as (p p S Sc) with (S S H H)): it is set to zero, and counted
        if np.max(np.abs(y)) <= ZERO_TOL * scale[key]:
            zeroed[key] += int(np.max(np.abs(y)) > 0)
            return np.zeros(n)
        coef, *_ = np.linalg.lstsq(an, y, rcond=None)
        res[key] = max(res[key], float(np.max(np.abs(an @ coef - y)) / np.max(np.abs(y))))
        return coef / sc
    K2 = proj(k2, "two")
    L2 = np.array([proj(l2[:, k], "two") for k in range(n)]).T              # L2[m, k]
    P2 = np.array([proj(p2[:, j], "two") for j in range(len(pairs))]).T     # P2[m, pair]
    K1 = proj(o4, "one")
    L1 = np.array([proj(o2[:, k], "one") for k in range(n)]).T
    P1 = np.array([proj(oq[:, j], "one") for j in range(len(pairs))]).T
    p_one, k_one, lin_one = np.array(one["P"]), np.array(one["K"]), np.array(one["lin"])
    pair_one = [tuple(x) for x in one["pairs"]]
    order = [pair_one.index(pr) for pr in pairs]
    one_dev = max(float(np.max(np.abs(P1 - p_one[:, order])) / np.max(np.abs(p_one))),
                  float(np.max(np.abs(K1 - k_one)) / np.max(np.abs(k_one))),
                  float(np.max(np.abs(L1 - np.diag(lin_one))) / np.max(np.abs(lin_one))))
    chk = TL.check_model()
    sm = TL.sm_b2()
    out = {"labels": labels, "pairs": pairs, "K2": K2.tolist(), "L2": L2.tolist(), "P2": P2.tolist(), "b1": b1, "b2": b2,
           "s2s": s2s, "s2f": s2f, "c2g": C2G, "residual": res, "zeroed": zeroed, "one_dev": one_dev, "euler_dev": euler_dev,
           "check": chk, "sm_b2": list(sm), "n_points": len(pts)}
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    out["elapsed"] = time.perf_counter() - t0
    out["K1"], out["lin"] = k_one, lin_one
    return out


def report(o):
    w = ["=" * 78, "TWO-LOOP BETAS OF PS+15's WHOLE GUT-SCALAR POTENTIAL (gauge and gauge-scalar terms)", "=" * 78]
    c16 = 16 * math.pi ** 2
    g2 = 0.375                                               # g^2 at M_GUT, for the size comparison only
    w.append(f"  SO(10) coupling: 16 pi^2 beta(g) = g^3 ({o['b1']:+.3f}) + g^5 ({o['b2']:+.1f}) / 16 pi^2; at g^2 = {g2} the"
             f" two-loop term is {o['b2'] * g2 / c16 / o['b1']:+.2f} times the one-loop one.")
    w.append(f"  S2(S) {o['s2s']:.0f} (real fields), S2(F) {o['s2f']:.0f} (Weyl, doubled), C2(G) {o['c2g']:.0f}.")
    k1, k2 = np.array(o["K1"]), np.array(o["K2"])
    big = int(np.argmax(np.abs(k1)))
    ratio = k2 * g2 / c16 / np.where(np.abs(k1) > 1e-12 * np.max(np.abs(k1)), k1, np.nan)
    w.append(f"  The gauge driving term, two loop over one loop at g^2 = {g2} (g^2 K2 / (16 pi^2 K)): the largest one-loop"
             f" entry ({o['labels'][big]}) {ratio[big]:+.3f}; over the entries 1/6, 1/2, 5/6: "
             + ", ".join(f"{x:+.3f}" for x in np.nanquantile(ratio, [1 / 6, 0.5, 5 / 6])))
    l2 = np.array(o["L2"])
    lin = np.array(o["lin"])
    w.append(f"  The g^4 c terms, two loop over one loop on the diagonal (g^2 L2_kk / (16 pi^2 lin_k)) 1/6, 1/2, 5/6: "
             + ", ".join(f"{x:+.3f}" for x in np.quantile(np.diag(l2) * g2 / c16 / lin, [1 / 6, 0.5, 5 / 6])))
    w.append("")
    ch = o["check"]
    checks = [
        (f"the contracted formulas reproduce theory/general_rge.py's full tensors on SU(2) with a triplet and a doublet"
         f" (one loop {ch['one']:.0e}, two loops {ch['two']:.0e}, Euler {ch['euler']:.0e})",
         max(ch["one"], ch["two"], ch["euler"]) < 1e-12),
        (f"the SM's two-loop gauge coefficients: SU(2) {o['sm_b2'][0]:.4f} (35/6), SU(3) {o['sm_b2'][1]:.4f} (-26)",
         abs(o["sm_b2"][0] - 35 / 6) < 1e-12 and abs(o["sm_b2"][1] + 26) < 1e-12),
        (f"the two-loop betas close on the 29 invariants (relative residual {o['residual']['two']:.0e}; "
         f"{o['zeroed']['two']} pair columns below {ZERO_TOL:.0e} of the largest entry taken as exact zeros)",
         o["residual"]["two"] < 1e-8),
        (f"the same pipeline's one-loop pieces reproduce results/theory/so10_full_beta.json ({o['one_dev']:.0e})",
         o["one_dev"] < 1e-8),
        (f"Euler's (C z) . grad H against the direct derivative on the full model ({o['euler_dev']:.0e})", o["euler_dev"] < 1e-10),
        (f"the one-loop b matches theory/ps15_planck_running.gauge_b ({o['b1']:+.4f}, -10/3)", abs(o["b1"] + 10 / 3) < 1e-12),
    ]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
