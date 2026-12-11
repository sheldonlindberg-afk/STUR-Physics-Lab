"""Asymptotically safe gravity with matter: the gravitational fixed point and its push on the Standard Model couplings.

Infrastructure, not a hypothesis. Independent work, not peer reviewed. It implements published functional-RG results and
is accepted only where it reproduces the papers' own numbers (the self-checks below).

  1. The gravitational fixed point (G*, Lambda*) with N_S scalars, N_D Dirac fermions and N_V vectors: Dona, Eichhorn,
     Percacci, arXiv:1311.2898, eqs. (21)-(34): Einstein-Hilbert truncation, type II cutoff, background field method,
     anomalous dimensions of the graviton, ghosts and matter. "1L": the anomalous dimensions at one loop (eta = eta_1,
     their eq. (48) with A = 0); "full": the linear system eta = eta_1 + A eta solved (their "RG improvement").
     Checked against their Table I (no matter) and Table III (Standard Model).
  2. The gravitational contributions to the matter couplings, Eichhorn and Held, arXiv:1707.01107, eqs. (3)-(5)
     (Landau gauge, optimized cutoff): beta_x contains + G f_x(Lambda) x for x = y (Yukawas), lambda (the quartic),
     and - G f_g(Lambda) g for every gauge coupling. Different schemes from part 1: that is the field's state (the paper
     itself treats G*, Lambda* as free), and it is stated wherever the two are combined.
    python3 theory/asg_gravity.py > results/theory/asg_gravity.txt
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

D = 4
NORM = (4 * math.pi) ** (D / 2) * math.gamma(D / 2)       # (4 pi)^{d/2} Gamma(d/2)
SM = {"N_S": 4, "N_D": 45 / 2, "N_V": 12}                # 45 Weyl fermions = 22.5 Dirac (as in the paper)
TWO_D2 = 2 ** (D // 2)                                    # 2^[d/2]: Dirac components

# Published values used as checks or, for the type Ia cutoff (whose full equations the paper does not print), as inputs
TABLE_I = {"1L-II": (0.010, 0.772, 0.269, -0.806), "full-II": (0.009, 0.776, 0.299, -0.814)}   # Lambda*, G*, eta_h, eta_c
THETA = {"no matter 1L-II": (3.298, 1.954), "no matter full-II": (3.317, 1.925), "SM 1L-II": (3.961, 1.644),
         "SM full-II": (3.922, 1.651)}                                                          # theta_1, theta_2
TABLE_III = {"1L-II": (-2.399, 1.762, 2.983, -0.139), "full-II": (-2.348, 1.735, 2.914, -0.129),
             "1L-Ia": (-3.591, 2.627, 4.434, -0.137), "full-Ia": (-3.504, 2.580, 4.319, -0.125)}


def eta_system(g, lam, n):
    """(eta_1, A): eta = eta_1 + A eta for eta = (h, c, S, D, V), eqs. (23)-(34) at d = 4."""
    d, x = D, 1 - 2 * lam
    a_poly = (-4 * math.pi * (d - 2) * (-896 + 264 * d + 1076 * d ** 2 - 434 * d ** 3 + 21 * d ** 4 + d ** 5)
              + 16 * math.pi * (d - 2) * (-2048 + 2552 * d - 318 * d ** 2 - 125 * d ** 3 + 2 * d ** 4 + d ** 5) * lam
              - 16 * math.pi * (12544 - 25760 * d + 16968 * d ** 2 - 4228 * d ** 3 + 354 * d ** 4 - 17 * d ** 5 + d ** 6) * lam ** 2
              + 4096 * math.pi * (d - 2) * (-32 + 50 * d - 19 * d ** 2 + 2 * d ** 3) * lam ** 3
              - 2048 * math.pi * (d - 2) * (-32 + 50 * d - 19 * d ** 2 + 2 * d ** 3) * lam ** 4)
    a = a_poly / (NORM * d ** 2 * (d ** 2 - 4) * (3 * d - 2) * x ** 4)
    c = 8 * math.pi * (d - 1) * (128 + 720 * d - 350 * d ** 2 + 29 * d ** 3 + 32 * (d - 2) * (d + 4) * lam) / (
        NORM * d ** 2 * (d + 2) * (d + 4) * (3 * d - 2) * x ** 3)
    e = -128 * math.pi * (32 - 50 * d + 23 * d ** 2) / (NORM * d ** 2 * (d + 2) * (d + 4) * (3 * d - 2))
    k = 32 * math.pi * g / NORM
    # graviton: gravity part (23) and matter part (27)
    mh0 = (-n["N_S"] * k / (d ** 2 * (d + 2) * (3 * d - 2)) * (d - 2) ** 3
           + n["N_D"] * TWO_D2 * (k / 2) * (d - 1) * (d - 2) / (d ** 3 * (3 * d - 2)) * 2
           - n["N_V"] * k * (d - 1) * (d - 2) / (d ** 2 * (d + 2) * (3 * d - 2)) * (d ** 2 - 12 * d + 8))
    h_S = -n["N_S"] * k / (d ** 2 * (d + 2) * (3 * d - 2)) * 2 * (8 - 10 * d + d ** 2) / (d + 4)
    h_D = n["N_D"] * TWO_D2 * (k / 2) * (d - 1) * (d - 2) / (d ** 3 * (3 * d - 2)) * (d - 2) / (d + 1)
    h_V = -n["N_V"] * k * (d - 1) * (d - 2) / (d ** 2 * (d + 2) * (3 * d - 2)) * (-2 * (16 - d) / (d + 4))
    # ghosts (28)-(31)
    b = 64 * math.pi * (-8 + 4 * d + 18 * d ** 2 - 7 * d ** 3 + 2 * (4 - 9 * d ** 2 + 3 * d ** 3) * lam) / (
        NORM * d ** 2 * (d ** 2 - 4) * x ** 2)
    dd = 64 * math.pi * (4 - 4 * d - 9 * d ** 2 + 4 * d ** 3) / (NORM * d ** 2 * (d ** 2 - 4) * (d + 4) * x ** 2)
    ff = 64 * math.pi * (4 - 9 * d ** 2 + 3 * d ** 3) / (NORM * d ** 2 * (d ** 2 - 4) * (d + 4) * x)
    # matter (32)-(34): each term is coefficient * (1 - eta/(d + m)) = coefficient - coefficient/(d + m) * eta
    s1, s2, s3 = 2 / (d + 2) / x ** 2, 2 / (d + 2) / x, (d + 1) * (d - 4) / (2 * d) / x ** 2
    d1 = (d - 1) * (d ** 2 + 9 * d - 8) / (8 * d * (d - 2) * (d + 1)) / x ** 2
    d2 = (d - 1) ** 2 / (2 * d * (d + 1) * (d - 2)) / x
    d3 = -(d - 1) * (2 * d ** 2 - 3 * d - 4) / (4 * d * (d - 2)) / x ** 2
    v1 = (d - 1) * (16 + 10 * d - 9 * d ** 2 + d ** 3) / (2 * d ** 2 * (d - 2)) / x ** 2
    v2 = 4 * (d - 1) * (2 * d - 5) / (d * (d ** 2 - 4)) / x
    v3 = 4 * (d - 1) * (2 * d - 5) / (d * (d ** 2 - 4)) / x ** 2
    eta1 = [a * g + mh0, b * g, -k * (s1 + s2 + s3), k * (d1 + d2 + d3), -k * (v1 + v2 + v3)]
    A = [[c * g, e * g, h_S, h_D, h_V],
         [dd * g, ff * g, 0, 0, 0],
         [-k * (-s1 / (d + 4) - s3 / (d + 2)), 0, -k * (-s2 / (d + 4)), 0, 0],
         [k * (-d1 / (d + 3) - d3 / (d + 2)), 0, 0, k * (-d2 / (d + 2)), 0],
         [-k * (-v1 / (d + 2) - v3 / (d + 4)), 0, 0, 0, -k * (-v2 / (d + 4))]]
    return eta1, A


def solve_linear(m, v):
    n = len(v)
    a = [row[:] + [v[i]] for i, row in enumerate(m)]
    for i in range(n):
        p = max(range(i, n), key=lambda r: abs(a[r][i]))
        a[i], a[p] = a[p], a[i]
        for r in range(n):
            if r != i:
                f = a[r][i] / a[i][i]
                a[r] = [x - f * y for x, y in zip(a[r], a[i])]
    return [a[i][n] / a[i][i] for i in range(n)]


def etas(g, lam, n, mode):
    eta1, A = eta_system(g, lam, n)
    if mode == "1L":
        return eta1
    m = [[(1 if i == j else 0) - A[i][j] for j in range(5)] for i in range(5)]
    return solve_linear(m, eta1)


def betas(g, lam, n, mode):
    """(beta_G, beta_Lambda), eqs. (21)-(22) at d = 4."""
    d = D
    eh, ec, es, ed, ev = etas(g, lam, n, mode)
    x = 1 - 2 * lam
    br1 = (d * (d + 1) * (d + 2 - eh) / x - 4 * d * (d + 2 - ec) + 2 * n["N_S"] * (2 + d - es)
           - 2 * n["N_D"] * TWO_D2 * (2 + d - ed) + 2 * n["N_V"] * (d ** 2 - 4 - d * ev))
    br2 = (d * (5 * d - 7) * (d - eh) / x + 4 * (d + 6) * (d - ec) - 2 * n["N_S"] * (d - es)
           - n["N_D"] * TWO_D2 * (d - ed) + 2 * n["N_V"] * (d * (8 - d) - (6 - d) * ev))
    b_lam = -2 * lam + 8 * math.pi * g / (NORM * d * (d + 2)) * br1 - 4 * math.pi * g * lam / (3 * d * NORM) * br2
    b_g = (d - 2) * g - 4 * math.pi * g ** 2 / (3 * d * NORM) * br2
    return b_g, b_lam


def fixed_point(n, mode, guess):
    """Newton's method on (beta_G, beta_Lambda) = 0 from a guess (G, Lambda)."""
    g, lam = guess
    for _ in range(200):
        f = betas(g, lam, n, mode)
        h = 1e-7
        jg = [(a - b) / h for a, b in zip(betas(g + h, lam, n, mode), f)]
        jl = [(a - b) / h for a, b in zip(betas(g, lam + h, n, mode), f)]
        det = jg[0] * jl[1] - jl[0] * jg[1]
        dg = (f[0] * jl[1] - jl[0] * f[1]) / det
        dl = (jg[0] * f[1] - f[0] * jg[1]) / det
        g, lam = g - dg, lam - dl
        if abs(dg) + abs(dl) < 1e-13:
            break
    return g, lam


def critical_exponents(g, lam, n, mode):
    """Eigenvalues of -d(beta)/d(G, Lambda) at the fixed point: (theta', theta'') for a complex pair, else both real."""
    h = 1e-6
    f0 = betas(g, lam, n, mode)
    jg = [(a - b) / h for a, b in zip(betas(g + h, lam, n, mode), f0)]
    jl = [(a - b) / h for a, b in zip(betas(g, lam + h, n, mode), f0)]
    m = [[-jg[0], -jl[0]], [-jg[1], -jl[1]]]
    tr, det = m[0][0] + m[1][1], m[0][0] * m[1][1] - m[0][1] * m[1][0]
    disc = tr * tr / 4 - det
    if disc < 0:
        return tr / 2, math.sqrt(-disc), "complex"
    return tr / 2 + math.sqrt(disc), tr / 2 - math.sqrt(disc), "real"


def f_g(lam):
    return 5 * (1 - 4 * lam) / (18 * math.pi * (1 - 2 * lam) ** 2)


def f_y(lam):
    return (96 + lam * (-235 + lam * (103 + 56 * lam))) / (12 * math.pi * (3 + 2 * lam * (-5 + 4 * lam)) ** 2)


def f_lambda(lam):
    return (165 - 8 * lam * (61 + lam * (-49 + 4 * lam))) / (6 * math.pi * (3 + 2 * lam * (-5 + 4 * lam)) ** 2)


def fixed_points():
    """{label: (G*, Lambda*, eta_h, eta_c, source)} for no matter and the Standard Model, computed (type II) or quoted
    (type Ia)."""
    out = {}
    none = {"N_S": 0, "N_D": 0, "N_V": 0}
    for mode in ("1L", "full"):
        lam_t, g_t, _, _ = TABLE_I[mode + "-II"]
        g, lam = fixed_point(none, mode, (g_t * 1.1, lam_t + 0.02))
        e = etas(g, lam, none, mode)
        out["no matter " + mode + "-II"] = (g, lam, e[0], e[1], "computed")
        lam_t, g_t, _, _ = TABLE_III[mode + "-II"]
        g, lam = fixed_point(SM, mode, (g_t * 1.1, lam_t * 0.9))
        e = etas(g, lam, SM, mode)
        out["SM " + mode + "-II"] = (g, lam, e[0], e[1], "computed")
    for mode in ("1L", "full"):
        lam_t, g_t, eh, ec = TABLE_III[mode + "-Ia"]
        out["SM " + mode + "-Ia"] = (g_t, lam_t, eh, ec, "quoted (Table III; the paper prints type II's equations only)")
    return out


def main():
    lines, checks = [], []
    w = lines.append
    fps = fixed_points()
    w("=" * 78)
    w("ASYMPTOTICALLY SAFE GRAVITY WITH MATTER: FIXED POINTS AND THE PUSH ON MATTER COUPLINGS")
    w("=" * 78)
    w("Fixed points (Dona, Eichhorn, Percacci 1311.2898, Einstein-Hilbert truncation; SM: N_S = 4, N_D = 22.5, N_V = 12)")
    w("  case                 G*        Lambda*    eta_h     eta_c    theta (source)")
    for lab, (g, lam, eh, ec, src) in fps.items():
        th = ""
        if src == "computed":
            n = SM if lab.startswith("SM") else {"N_S": 0, "N_D": 0, "N_V": 0}
            t1, t2, kind = critical_exponents(g, lam, n, "1L" if "1L" in lab else "full")
            th = f"{t1:.3f}, {t2:.3f} ({kind}) "
        w(f"  {lab:18s} {g:8.3f}  {lam:9.3f}  {eh:8.3f}  {ec:8.3f}   {th}({src})")
    w("")
    w("The push on the matter couplings (Eichhorn, Held 1707.01107; G f_x enters beta_x, sign as there):")
    w("  case                 G f_g      G f_y      G f_lambda   (f_y < 0: Yukawas can be nonzero)")
    for lab, (g, lam, *_r) in fps.items():
        if lab.startswith("SM"):
            w(f"  {lab:18s} {g * f_g(lam):+.5f}  {g * f_y(lam):+.6f}  {g * f_lambda(lam):+.5f}")
    root = None
    lo, hi = -5.0, -1.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if (96 + mid * (-235 + mid * (103 + 56 * mid))) > 0:
            hi = mid
        else:
            lo = mid
    root = (lo + hi) / 2
    w(f"  f_y changes sign at Lambda = {root:.3f}: below it (more negative) a nonzero top is possible")

    for mode, tab in (("1L", TABLE_I["1L-II"]), ("full", TABLE_I["full-II"])):
        g, lam, eh, ec, _ = fps["no matter " + mode + "-II"]
        checks.append((f"no matter, {mode}-II: reproduces Table I (Lambda*, G*, eta_h, eta_c to the printed digits)",
                       all(abs(a - b) <= 0.0015 for a, b in zip((lam, g, eh, ec), tab)),
                       f"{lam:.3f}, {g:.3f}, {eh:.3f}, {ec:.3f} against {tab}"))
    for mode in ("1L", "full"):
        tab = TABLE_III[mode + "-II"]
        g, lam, eh, ec, _ = fps["SM " + mode + "-II"]
        checks.append((f"Standard Model, {mode}-II: reproduces Table III",
                       all(abs(a - b) <= 0.0015 for a, b in zip((lam, g, eh, ec), tab)),
                       f"{lam:.3f}, {g:.3f}, {eh:.3f}, {ec:.3f} against {tab}"))
    for lab, (t1_, t2_) in THETA.items():
        g, lam, *_r = fps[lab]
        n = SM if lab.startswith("SM") else {"N_S": 0, "N_D": 0, "N_V": 0}
        t1, t2, _k = critical_exponents(g, lam, n, "1L" if "1L" in lab else "full")
        checks.append((f"{lab}: critical exponents reproduce the paper's (within 0.005)", abs(t1 - t1_) < 0.005 and abs(t2 - t2_) < 0.005,
                       f"{t1:.3f}, {t2:.3f} against {t1_}, {t2_}"))
    checks.append(("f_y's sign change sits where Eichhorn-Held place the viable boundary (Lambda* about -3.3)",
                   -3.4 < root < -3.0, f"{root:.3f}"))
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    for name, ok, detail in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name} ({detail})")
    w("=" * 78)
    w(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    w("=" * 78)
    print("\n".join(lines))


if __name__ == "__main__":
    main()
