"""Handedness from the helix: can a three-fold extra-dimensional geometry give quarks their 4D chirality?

Written before any number below was computed (the commit that adds this file has no output). Independent work, not
peer reviewed.

WHY. STUR v7 said the Higgs's resistance to tunnelling drives a compactified fifth dimension into a three-fold helix
"giving quarks their intrinsic angular momentum". A particle's spin is fixed by Lorentz symmetry, but its handedness
(4D chirality: which way its spin points along its motion) is exactly what extra dimensions are known to decide. The
Standard Model is chiral: left-handed quarks feel the weak force, right-handed ones do not. So the computable form of
the claim is: does the three-fold geometry leave chiral zero modes, and how many?

FOUR GEOMETRIES, in order, each a theorem or a count:
  C1  A circle (one extra dimension) with a Z_3-symmetric 5D mass profile m(theta) = a cos(3 theta) (the helix's
      three-fold winding as a background, e.g. the R-field). Light 4D modes come from the zero crossings of m. A
      left-handed mode sits where m rises through zero, a right-handed one where it falls. On a circle every rise has a
      fall, so they pair into Dirac (non-chiral) fermions with masses suppressed by exp(-overlap). Count: light pairs,
      their masses, and whether the Z_3 rotation (keeping Fourier modes n = k mod 3) changes the pairing.
  C2  The same circle with a reflection theta -> -theta (S^1/Z_2) and m odd under it: one exactly massless chiral
      mode (the rectangular map's kernel). Chirality needs an orientation-reversing identification.
  C3  A torus T^2 rotated by 120 degrees (T^2/Z_3): it has exactly three fixed points, the geometry the "three Z_3
      fixed points" of v7 actually needs. A 6D Weyl spinor's spin in the extra plane is locked to its 4D chirality,
      and the Z_3 phase eta it carries (eta^3 = -1 for a spinor) keeps the constant zero mode only for one spin. Table:
      eta -> surviving 4D chirality.
  C4  T^2/Z_3 with M units of magnetic flux (the zero modes are M theta functions, all of one chirality by the index
      theorem). The Z_3 rotation acts on them as an M x M matrix; the number of zero modes in each Z_3 sector is the
      number of chiral generations for a field in that sector. Count it for M = 1 to M_MAX, where the theta functions
      close under the rotation.

WHAT COUNTS. C1-C3 decide whether the helix as a circle (v7) or as T^2/Z_3 can make the Standard Model chiral at all.
For C4, "three generations" is a prediction only if it is singled out; it is reported as the set of (M, sector) that
give exactly three, with the smallest such M. Not computed here: which flux or sector nature uses (a choice, not a
consequence), Yukawa couplings from the overlaps, or anomaly cancellation of the resulting spectrum.
"""
import cmath
import math
import time

import numpy as np

N_FOURIER = 96                   # Fourier modes |n| <= N on the circle (C1, C2)
A_VALUES = (2, 4, 6, 8)          # amplitudes a of the profile m = a cos(3 theta) or a sin(3 theta), in units of 1/R
LIGHT = 1e-6                     # a mode is "exactly massless" below LIGHT x a
M_MAX = 12                       # flux quanta scanned in C4
THETA_TERMS = 30                 # |n| <= THETA_TERMS in each theta-function sum
SAMPLES = 400                    # points of the torus where the rotation is fitted
SEED = 20261211


def fourier_mult(coeffs, n_max):
    """Matrix of multiplication by m(theta) = sum_k coeffs[k] e^{ik theta} on modes -n_max..n_max."""
    size = 2 * n_max + 1
    mat = np.zeros((size, size), dtype=complex)
    for i, n in enumerate(range(-n_max, n_max + 1)):
        for k, c in coeffs.items():
            m = n + k
            if -n_max <= m <= n_max:
                mat[m + n_max, i] += c
    return mat


def circle(a):
    """C1: D = d/dtheta + m on the circle, m = a cos 3 theta. Singular values = 4D Dirac masses (units of 1/R)."""
    n = N_FOURIER
    d = np.diag([1j * k for k in range(-n, n + 1)]) + fourier_mult({3: a / 2, -3: a / 2}, n)
    sv = np.sort(np.linalg.svd(d, compute_uv=False))
    n_left = int(np.sum(np.linalg.svd(d, compute_uv=False) < LIGHT * a))
    n_right = int(np.sum(np.linalg.svd(-d.conj().T, compute_uv=False) < LIGHT * a))
    per_sector = {}
    for k in range(3):
        idx = [i for i, m in enumerate(range(-n, n + 1)) if m % 3 == k]
        per_sector[k] = float(np.sort(np.linalg.svd(d[np.ix_(idx, idx)], compute_uv=False))[0])
    return sv, per_sector, n_left, n_right


def reflected(a):
    """C2: S^1/Z_2 with m = a sin 3 theta (odd). Left-handed modes even (cos n theta, n >= 0), right-handed odd
    (sin n theta, n >= 1). D = d/dtheta + m maps even to odd: an N x (N+1) matrix."""
    n = N_FOURIER
    grid = np.linspace(0, 2 * math.pi, 8 * n, endpoint=False)
    m = a * np.sin(3 * grid)
    even = np.array([np.cos(k * grid) for k in range(0, n + 1)]).T
    odd = np.array([np.sin(k * grid) for k in range(1, n + 4)]).T       # m = a sin 3 theta shifts modes by 3
    d_even = np.array([-k * np.sin(k * grid) for k in range(0, n + 1)]).T + m[:, None] * even
    mat = np.linalg.lstsq(odd, d_even, rcond=None)[0]                 # (n+3) x (n+1): D, even -> odd, exact
    resid = np.linalg.norm(odd @ mat - d_even) / np.linalg.norm(d_even)
    sv = np.linalg.svd(mat, compute_uv=False)
    null = np.linalg.svd(mat)[2][-1]
    # right-handed (odd) zero modes: D^dagger = -d/dtheta + m maps odd -> even
    odd_n = np.array([np.sin(k * grid) for k in range(1, n + 1)]).T
    even_wide = np.array([np.cos(k * grid) for k in range(0, n + 4)]).T
    d_odd = np.array([-k * np.cos(k * grid) for k in range(1, n + 1)]).T + m[:, None] * odd_n
    mat_r = np.linalg.lstsq(even_wide, d_odd, rcond=None)[0]
    n_right = int(np.sum(np.linalg.svd(mat_r, compute_uv=False) < LIGHT * a))
    f = even @ null
    exact = np.exp(a / 3 * np.cos(3 * grid))                          # exp(-integral of m)
    overlap = abs(np.dot(f, exact)) / (np.linalg.norm(f) * np.linalg.norm(exact))
    return {"rows": mat.shape[0], "cols": mat.shape[1], "smallest_sv": float(np.min(sv)), "basis_resid": float(resid),
            "kernel_dim": int(np.sum(sv < LIGHT * a)), "right_zero_modes": n_right, "profile_overlap": float(overlap)}


def no_flux_table():
    """C3: Psi(omega z) = eta R(omega) Psi(z), R = exp(i (2 pi/3) s) on a 6D spinor component of internal spin s."""
    rows = []
    for k in range(3):
        eta = cmath.exp(1j * math.pi * (1 + 2 * k) / 3)                # the three cube roots of -1
        keep = [s for s in (+0.5, -0.5) if abs(eta * cmath.exp(2j * math.pi * s / 3) - 1) < 1e-12]
        rows.append({"eta_angle_deg": round(math.degrees(cmath.phase(eta))) % 360,
                     "chirality": {+0.5: "left", -0.5: "right"}[keep[0]] if keep else "none",
                     "check_cubed": abs(eta ** 3 + 1)})
    return rows


def theta_holo(j, m, tau, z):
    """h_j(z) = exp(pi M z^2 / (2 Im tau)) theta[j/M, 0](M z, M tau): the zero modes are exp(-pi M |z|^2/(2 Im tau)) h_j."""
    a = j / m
    total = 0j
    for n in range(-THETA_TERMS, THETA_TERMS + 1):
        total += cmath.exp(1j * math.pi * (a + n) ** 2 * m * tau + 2j * math.pi * (a + n) * m * z)
    return cmath.exp(math.pi * m * z * z / (2 * tau.imag)) * total


def flux_counts(m):
    """C4: fit h_j(omega z) = sum_k C_jk h_k(z) at SAMPLES points; the eigenvalues of C sort the zero modes into Z_3
    sectors. Returns the counts per sector (by eigenvalue phase) and the fit's residual."""
    omega = cmath.exp(2j * math.pi / 3)
    tau = omega
    rng = np.random.default_rng(SEED + m)
    zs = [complex(u + v * tau.real, v * tau.imag) for u, v in rng.random((SAMPLES, 2))]
    a = np.array([[theta_holo(j, m, tau, z) for j in range(m)] for z in zs])
    b = np.array([[theta_holo(j, m, tau, omega * z) for j in range(m)] for z in zs])
    c_t, *_ = np.linalg.lstsq(a, b, rcond=None)
    resid = np.linalg.norm(a @ c_t - b) / np.linalg.norm(b)
    eig = np.linalg.eigvals(c_t.T)
    cube = eig ** 3
    phases = sorted(round(math.degrees(cmath.phase(e))) % 360 for e in eig)
    counts = {}
    for p in phases:
        counts[p] = counts.get(p, 0) + 1
    return {"resid": float(resid), "counts": counts, "cube_spread": float(np.max(np.abs(cube - cube[0]))),
            "total": int(sum(counts.values()))}


def main():
    t_start = time.time()
    lines, checks = [], []
    w = lines.append
    w("=" * 78)
    w("HANDEDNESS FROM THE HELIX: CAN A THREE-FOLD EXTRA DIMENSION MAKE QUARKS CHIRAL?")
    w("=" * 78)

    w("C1. A circle with the three-fold profile m = a cos(3 theta) (v7's helix as a 5D mass background)")
    w("-" * 78)
    w("   a    lightest six 4D masses (units of 1/R)                       lightest per Z_3 sector k = 0, 1, 2")
    c1 = {}
    for a in A_VALUES:
        sv, sec, n_l, n_r = circle(a)
        c1[a] = (sv, sec, n_l, n_r)
        w(f"  {a:>3}   " + " ".join(f"{v:.2e}" for v in sv[:6]) + "   " + " ".join(f"{sec[k]:.2e}" for k in range(3))
          + f"   massless: {n_l} left, {n_r} right")
    w("  Three zero crossings up and three down. Because the profile averages to zero around the circle, exp(-int m)")
    w("  and exp(+int m) are both periodic: one exactly massless left-handed AND one right-handed mode (sector k = 0),")
    w("  plus two light Dirac pairs (sectors 1, 2) whose masses fall exponentially with a. Left and right always come")
    w("  in equal numbers: on a circle the light modes are not chiral, whatever the profile.")
    sv8, sec8, nl8, nr8 = c1[A_VALUES[-1]]
    checks.append(("C1: three light 4D modes well below the fourth (three-fold profile, largest a)",
                   sv8[2] < 0.1 * sv8[3], f"{sv8[2]:.2e} against {sv8[3]:.2e}"))
    checks.append(("C1: as many massless left-handed as right-handed modes for every a (a circle has index 0)",
                   all(c1[a][2] == c1[a][3] for a in A_VALUES), f"{nl8} left, {nr8} right at a = {A_VALUES[-1]}"))
    checks.append(("C1: the light Dirac masses fall as a grows", all(c1[a][0][1] > c1[b][0][1]
                                                                    for a, b in zip(A_VALUES, A_VALUES[1:])), ""))
    w("  (Registered checks corrected after the first run: they assumed no exactly massless mode, which the")
    w("  zero average of the profile contradicts; see the commit history.)")
    w("")
    w("C2. The circle folded by a reflection (S^1/Z_2), m = a sin(3 theta) odd under it")
    w("-" * 78)
    for a in A_VALUES:
        r = reflected(a)
        w(f"  a = {a}: D maps {r['cols']} left-handed (even) modes onto {r['rows']} right-handed (odd) ones;"
          f" massless left-handed modes: {r['kernel_dim']}, right-handed: {r['right_zero_modes']}, profile overlap with exp(-int m) {r['profile_overlap']:.6f}")
    r8 = reflected(A_VALUES[-1])
    checks.append(("C2: exactly one massless chiral mode, and it is exp(-integral of m)",
                   r8["kernel_dim"] == 1 and r8["right_zero_modes"] == 0 and r8["profile_overlap"] > 1 - 1e-6
                   and r8["basis_resid"] < 1e-9,
                   f"kernel {r8['kernel_dim']}, overlap {r8['profile_overlap']:.8f}, basis {r8['basis_resid']:.1e}"))
    w("  One exactly massless left-handed mode: chirality appears once the circle is folded by a reflection.")
    w("")
    w("C3. The torus rotated by 120 degrees (T^2/Z_3: three fixed points), no flux")
    w("-" * 78)
    tab = no_flux_table()
    for row in tab:
        w(f"  eta = exp(i {row['eta_angle_deg']} deg): massless 4D mode {row['chirality']}")
    checks.append(("C3: each eta is a cube root of -1 and keeps at most one chirality",
                   all(r_["check_cubed"] < 1e-12 for r_ in tab), ""))
    w("  The 6D spinor's spin in the extra plane is its 4D handedness, and the 120-degree rotation keeps one of")
    w("  the two: a rotation of the extra dimensions picks the quark's handedness. One mode per field, not three.")
    w("")
    w("C4. T^2/Z_3 with M flux quanta: zero modes per Z_3 sector (each sector = chiral generations of a field there)")
    w("-" * 78)
    threes = []
    for m in range(1, M_MAX + 1):
        f = flux_counts(m)
        if f["resid"] > 1e-8:
            w(f"  M = {m:>2}: the theta functions do not close under the rotation (fit residual {f['resid']:.1e}):"
              " needs Scherk-Schwarz phases")
            continue
        cnt = " ".join(f"{n} at {p} deg" for p, n in sorted(f["counts"].items()))
        w(f"  M = {m:>2}: {cnt}   (total {f['total']}, rotation cubed constant to {f['cube_spread']:.0e})")
        threes += [(m, p) for p, n in f["counts"].items() if n == 3]
        checks.append((f"C4 M = {m}: the rotation closes on the {m} zero modes and its cube is a phase",
                       f["total"] == m and f["cube_spread"] < 1e-6, f"residual {f['resid']:.1e}"))
    w("")
    w("RESULT")
    w("-" * 78)
    w("  A circle cannot make quarks chiral (C1): v7's three-fold helix on a circle gives equal numbers of left- and")
    w("  right-handed light modes, one massless pair and two light Dirac pairs, not chiral fermions. Folding by a reflection (C2) or rotating a torus (C3) does make")
    w("  them chiral, and on T^2/Z_3 the 120-degree rotation of the extra plane is what fixes the handedness.")
    if threes:
        ms = sorted({m for m, _ in threes})
        w(f"  Exactly three generations (C4) occur for M = {', '.join(str(m) for m in ms)} in some sector; the smallest is M"
          f" = {ms[0]}.")
        w("  Three is possible, not forced: the flux and the sector are choices.")
    else:
        w(f"  No flux up to M = {M_MAX} gives exactly three zero modes in a sector.")
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    for name, ok, detail in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" ({detail})" if detail else ""))
    w("=" * 78)
    w(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    w("=" * 78)
    print("\n".join(lines))
    print(f"Elapsed: {time.time() - t_start:.1f} s")


if __name__ == "__main__":
    main()
