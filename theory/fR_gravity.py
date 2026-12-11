"""f(R) gravity coupled to scalars, Dirac fermions and vectors: the functional-RG solver beyond Einstein-Hilbert.

Independent work, not peer reviewed. Implements Alkofer and Saueressig, "Asymptotically safe f(R)-gravity coupled to
matter I: the polynomial case", arXiv:1802.00498, eq. (4.13) ["pdf4d"] with the traces (4.14)-(4.15): exponential
metric split, physical gauge, Litim regulator, spectral sums with the averaged interpolation, d = 4, coarse-graining
operators of Type I and Type II (their eq. 3.10) and the interpolating Type i (eq. 3.11, c from 0 to 1).
The fixed function phi(r) = (4 pi)^-2 sum_n g_n r^n is expanded to order N (their eq. 5.1); the beta functions are
solved order by order from the linear system the flow equation gives, by truncated power-series arithmetic.
Einstein-Hilbert dictionary (their eq. 5.4): g_1 = -pi/g, g_0 = 2 pi lambda / g.
This file is the engine and reproduces the paper's published numbers (checks below). Its use on the repo's particle
contents is the registered script theory/asg_fR.py.
    python3 theory/fR_gravity.py > results/theory/fR_gravity.txt
"""
import math
import time

import numpy as np

TYPE_I = dict(aT=0.0, aS=0.0, aV=0.0, aD=0.0, aV1=0.0, aV2=0.0, aSM=0.0)


def coarse_graining(c):
    """Type i of eq. (3.11): c = 0 is Type I, c = 1 is Type II."""
    return dict(aT=-c / 6, aS=c / 3, aV=c / 4, aD=-c / 4, aV1=-c / 4, aV2=0.0, aSM=0.0)


TYPE_II = coarse_graining(1.0)


# ---- truncated power series in r: numpy arrays of length K + 1 -------------------------------------------------------
def s_mul(a, b):
    return np.convolve(a, b)[:len(a)]


def s_inv(a):
    out = np.zeros_like(a)
    out[0] = 1.0 / a[0]
    for n in range(1, len(a)):
        out[n] = -sum(a[k] * out[n - k] for k in range(1, n + 1)) / a[0]
    return out


def s_lin(c0, c1, k):
    out = np.zeros(k + 1)
    out[0] = c0
    if k >= 1:
        out[1] = c1
    return out


def s_deriv(a):
    out = np.zeros_like(a)
    out[:-1] = a[1:] * np.arange(1, len(a))
    return out


def s_shift(a):
    """r * a(r)."""
    out = np.zeros_like(a)
    out[1:] = a[:-1]
    return out


def rhs(g, b, n_mat, a):
    """(4 pi)^2 times the right-hand side of eq. (4.13), as a series to order K = len(g) - 1, for couplings g and
    beta functions b (the flow is linear in b)."""
    k = len(g) - 1
    one = lambda c: s_lin(1.0, c, k)  # noqa: E731
    ph = np.array(g, dtype=float)
    d1, d2 = s_deriv(ph), s_deriv(s_deriv(ph))
    d3 = s_deriv(d2)
    bd1, bd2 = s_deriv(np.array(b, dtype=float)), s_deriv(s_deriv(np.array(b, dtype=float)))
    aT, aS, aV = a["aT"], a["aS"], a["aV"]
    tt = (2.5 * s_mul(s_mul(one(aT - 1 / 6), one(aT - 1 / 12)), s_inv(one(aT + 1 / 6)))
          + 5 / 12 * s_mul(s_mul(bd1 + 2 * d1 - 2 * s_shift(d2), s_inv(d1)), s_mul(one(aT - 2 / 3), one(aT - 1 / 6))))
    den = s_mul(one(aS - 1 / 3), d2) + d1 / 3
    iden = s_inv(den)
    sinv = (0.5 * s_mul(s_mul(d2, iden), s_mul(one(aS - 0.5), one(aS + 11 / 12)))
            + 1 / 12 * s_mul(s_mul(bd2 - 2 * s_shift(d3), iden),
                             s_mul(s_mul(one(aS + 1.5), one(aS - 1 / 3)), one(aS - 5 / 6))))
    num = np.zeros(k + 1)
    num[0] = 72
    if k >= 1:
        num[1] = 18 * (1 + 8 * aV)
    if k >= 2:
        num[2] = -(19 - 18 * aV - 72 * aV ** 2)
    ghost = -1 / 48 * s_mul(num, s_inv(one(aV - 0.25)))
    ns, nd, nv = n_mat
    sc = ns / 2 * s_mul(s_mul(one(a["aSM"] + 0.25), one(a["aSM"] + 1 / 6)), s_inv(one(a["aSM"])))
    di = -2 * nd * one(a["aD"] + 1 / 6)
    v1, v2 = a["aV1"], a["aV2"]
    ve = nv / 2 * (3 * s_mul(s_mul(one(v1 + 1 / 6), one(v1 + 1 / 12)), s_inv(one(v1 + 0.25)))
                   - s_mul(s_mul(one(v2 + 0.5), one(v2 - 1 / 12)), s_inv(one(v2))))
    return tt + sinv + ghost + sc + di + ve


def betas(g, n_mat, a):
    """beta_{g_n}, n = 0..N: b_n + (4 - 2n) g_n = [rhs]_n, solved for b (linear)."""
    k = len(g) - 1
    r0 = rhs(g, np.zeros(k + 1), n_mat, a)
    m = np.zeros((k + 1, k + 1))
    for j in range(k + 1):
        e = np.zeros(k + 1)
        e[j] = 1.0
        m[:, j] = rhs(g, e, n_mat, a) - r0
    lhs = np.eye(k + 1) - m
    return np.linalg.solve(lhs, r0 - (4 - 2 * np.arange(k + 1)) * np.asarray(g, dtype=float))


def jacobian(g, n_mat, a, h=1e-7):
    g = np.asarray(g, dtype=float)
    f0 = betas(g, n_mat, a)
    jac = np.zeros((len(g), len(g)))
    for j in range(len(g)):
        gp = g.copy()
        gp[j] += h * max(1.0, abs(g[j]))
        jac[:, j] = (betas(gp, n_mat, a) - f0) / (gp[j] - g[j])
    return jac


def fixed_point(guess, n_mat, a, iters=100, tol=1e-12):
    g = np.asarray(guess, dtype=float)
    for _ in range(iters):
        try:
            f = betas(g, n_mat, a)
            step = np.linalg.solve(jacobian(g, n_mat, a), f)
        except (np.linalg.LinAlgError, ZeroDivisionError, FloatingPointError):
            return None
        lam = 1.0
        while lam > 1e-4:
            gn = g - lam * step
            try:
                if np.all(np.isfinite(gn)) and np.linalg.norm(betas(gn, n_mat, a)) < np.linalg.norm(f) * (1 - 0.3 * lam):
                    break
            except (np.linalg.LinAlgError, ZeroDivisionError, FloatingPointError):
                pass
            lam /= 2
        g = g - lam * step
        if not np.all(np.isfinite(g)):
            return None
        if np.linalg.norm(lam * step) < tol * (1 + np.linalg.norm(g)):
            return g if np.linalg.norm(betas(g, n_mat, a)) < 1e-8 else None
    return g if np.linalg.norm(betas(g, n_mat, a)) < 1e-8 else None


def thetas(g, n_mat, a):
    """Stability coefficients: minus the eigenvalues of the stability matrix, sorted by real part (largest first)."""
    ev = -np.linalg.eigvals(jacobian(g, n_mat, a))
    return sorted(ev, key=lambda z: -z.real)


def eh_seed(n_mat, a):
    """The Einstein-Hilbert (N = 1) fixed point, found from a scan of seeds; g_1 < 0 (positive Newton constant)."""
    best = None
    for g1 in (-0.5, -1.0, -2.0, -4.0, -6.0, -10.0, -20.0):
        for g0 in (-20.0, -8.0, -2.0, 0.0, 0.5, 2.0, 8.0):
            q = fixed_point([g0, g1], n_mat, a)
            if q is not None and q[1] < 0:
                best = q
                break
        if best is not None:
            break
    return best


def tower(n_mat, a, n_max):
    """Fixed points at N = 1..n_max, each seeded by the previous one with g_N = 0. Returns a list of (N, g*, theta) or
    (N, None, None) once the track is lost."""
    out = []
    g = eh_seed(n_mat, a)
    if g is None:
        return [(1, None, None)]
    out.append((1, g, thetas(g, n_mat, a)))
    for n in range(2, n_max + 1):
        q = None
        for seed_last in (0.0, 0.1, -0.1, 1.0, -1.0):
            q = fixed_point(np.append(g, seed_last), n_mat, a)
            if q is not None and q[1] < 0:
                break
            q = None
        if q is None:
            out.append((n, None, None))
            return out
        g = q
        out.append((n, g, thetas(g, n_mat, a)))
    return out


def c_continue(g, n_mat, c_to=1.0, steps=200):
    """Deform the Type I fixed point g (any N) along Type i, c = 0 -> c_to (their Sect. 5.3). Returns (g at c_to, None)
    or (None, the last c reached) if the fixed point is lost (annihilation, or g_1 >= 0)."""
    g = np.asarray(g, dtype=float)
    c_prev = 0.0
    for i in range(1, steps + 1):
        c = c_to * i / steps
        q = fixed_point(g, n_mat, coarse_graining(c))
        if q is None or q[1] >= 0 or np.linalg.norm(q - g) > 0.5 * (1 + np.linalg.norm(g)):
            return None, c_prev
        g, c_prev = q, c
    return g, None


def all_roots(prev, n_mat, a, seeds=np.linspace(-3, 3, 31)):
    """Distinct fixed points with g_1 < 0 at order len(prev), seeded by the order-(N-1) point with g_N on a grid."""
    roots = []
    for s in seeds:
        q = fixed_point(np.append(prev, s), n_mat, a)
        if q is not None and q[1] < 0 and not any(np.linalg.norm(q - r) < 1e-6 for r in roots):
            roots.append(q)
    return roots


def gravity_type_tower(n_mat, n_max, c_to=1.0):
    """The Type I tower deformed to Type i (c = c_to) at each N: [(N, g*, theta or None, c_lost)]."""
    out = []
    for n, g, _ in tower(n_mat, TYPE_I, n_max):
        if g is None:
            out.append((n, None, None, 0.0))
            break
        q, lost = c_continue(g, n_mat, c_to)
        out.append((n, q, None if q is None else thetas(q, n_mat, coarse_graining(c_to)), lost))
    return out


def eh_dictionary(g):
    """(g_Newton, lambda) from (g_0, g_1)."""
    gn = -math.pi / g[1]
    return gn, g[0] * gn / (2 * math.pi)


# published values used by the checks
TAB3 = {  # (N_S, N_D, N_V): Type I (g* lambda*, theta_1), Type II (g* lambda*, theta_1); None where g* < 0
    "pure gravity": ((0, 0, 0), (0.47, 2.78), (0.23, 2.75)),
    "SM": ((4, 22.5, 12), (-0.34, 2.13), (-1.28, 2.39)),
    "SM, dm": ((5, 22.5, 12), (-0.34, 2.13), (-1.36, 2.41)),
    "SM, 3 nu": ((4, 24, 12), (-0.34, 2.12), (-1.54, 2.41)),
    "SM, 3 nu, dm, axion": ((6, 24, 12), (-0.36, 2.13), (-1.74, 2.45)),
    "SO(10) GUT (theirs)": ((97, 24, 45), None, (2.37, 2.42)),
}
SM_TYPE_I = {1: (-7.2917, -5.8264, None, 2.127), 2: (-6.7744, -5.2122, 1.1455, 2.339), 6: (-6.7755, -5.2611, 1.1571, 2.279),
             9: (-6.7781, -5.2657, 1.1599, 2.276)}
GRAV_I_8 = (0.70, -0.74, 0.26, 2.11, -1.90)
GRAV_II_8 = (0.64, -1.06, 0.53, 1.77, -1.48)


def main():
    t0 = time.time()
    lines, checks = [], []
    w = lines.append
    w("=" * 78)
    w("f(R) GRAVITY WITH MATTER (Alkofer-Saueressig 1802.00498): THE ENGINE AND ITS CHECKS")
    w("=" * 78)
    w("Einstein-Hilbert (N = 1), their Table 3:")
    w("  model                   type   g* lambda* (paper, here)   theta_1 (paper, here)")
    for name, (nm, t1, t2) in TAB3.items():
        for lab, a, ref in (("I", TYPE_I, t1), ("II", TYPE_II, t2)):
            g = eh_seed(nm, a)
            if ref is None:
                ok = g is None or eh_dictionary(g)[0] < 0
                w(f"  {name:22s}  {lab:3s}   no NGFP with g* > 0 (here: {'none' if g is None else 'found'})")
                checks.append((f"{name} Type {lab}: no NGFP with g* > 0", ok, ""))
                continue
            gn, lam = eh_dictionary(g)
            th = thetas(g, nm, a)
            th1 = sorted([z.real for z in th])[0] if False else [z.real for z in th if abs(z.real - 4) > 1e-6][0]
            w(f"  {name:22s}  {lab:3s}   {ref[0]:+.2f}  {gn * lam:+.4f}            {ref[1]:.2f}  {th1:.4f}")
            checks.append((f"{name} Type {lab}: g* lambda* and theta_1 match Table 3",
                           abs(gn * lam - ref[0]) < 0.006 and abs(th1 - ref[1]) < 0.006, f"{gn * lam:+.3f}, {th1:.3f}"))
    w("")
    w("Standard Model, Type I, up to N = 9 (their Table 5):")
    tw = tower((4, 22.5, 12), TYPE_I, 9)
    for n, g, th in tw:
        thr = [z.real for z in th if abs(z - 4) > 1e-6]
        w(f"  N = {n}: g0..g2 = {', '.join(f'{x:+.4f}' for x in g[:3])}; theta = "
          + ", ".join(f"{z.real:+.3f}" + (f"{z.imag:+.3f}i" if abs(z.imag) > 1e-9 else "") for z in th))
        if n in SM_TYPE_I:
            ref = SM_TYPE_I[n]
            ok = abs(g[0] - ref[0]) < 6e-4 and abs(g[1] - ref[1]) < 6e-4 and (ref[2] is None or abs(g[2] - ref[2]) < 6e-4) \
                and abs(thr[0] - ref[3]) < 2e-3
            checks.append((f"SM Type I N = {n} matches Table 5", ok, f"{g[0]:.4f}, {g[1]:.4f}, theta_1 {thr[0]:.3f}"))
    w("")
    w("Pure gravity at N = 8 (their Tables 6 and 7):")
    for lab, a, ref in (("I", TYPE_I, GRAV_I_8), ("II", TYPE_II, GRAV_II_8)):
        tw = tower((0, 0, 0), a, 8) if lab == "I" else [t[:3] for t in gravity_type_tower((0, 0, 0), 8)]
        n, g, th = tw[-1]
        if g is None:
            checks.append((f"pure gravity Type {lab} N = 8 found", False, f"lost at N = {n}"))
            continue
        thr = [z.real for z in th if abs(z - 4) > 1e-6]
        w(f"  Type {lab}: g0, g1, g2 = {g[0]:.3f}, {g[1]:.3f}, {g[2]:.3f}; theta_1, theta_2 = {thr[0]:.3f}, {thr[1]:.3f}"
          f" (paper {ref})")
        ok = all(abs(x - y) < 0.006 for x, y in zip((g[0], g[1], g[2], thr[0], thr[1]), ref))
        checks.append((f"pure gravity Type {lab} N = 8 matches the paper", ok, ""))
    w("")
    w("Type I to Type II deformation at N = 2 (their Fig. 6): where the gravity-type fixed point is lost")
    for name, nm in (("pure gravity", (0, 0, 0)), ("SM", (4, 22.5, 12))):
        g2 = tower(nm, TYPE_I, 2)[-1][1]
        q, lost = c_continue(g2, nm, 1.0, 400)
        w(f"  {name}: " + ("reaches Type II" if q is not None else f"lost at c = {lost:.3f}"))
        checks.append((f"{name}: the gravity-type fixed point {'reaches' if name == 'pure gravity' else 'does not reach'}"
                       " Type II (the paper: annihilation at c > 1 for d_beta <= 7, before c = 1 for d_beta >= 8)",
                       (q is not None) == (name == "pure gravity"), ""))
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    for name, ok, detail in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" ({detail})" if detail else ""))
    w("=" * 78)
    w(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    w("=" * 78)
    print("\n".join(lines))
    print(f"Elapsed: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
