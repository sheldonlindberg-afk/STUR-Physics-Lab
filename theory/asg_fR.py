"""Beyond Einstein-Hilbert: do the gravity fixed points behind the repo's top predictions survive R^2, R^3, ...?

Written before the numbers this script reports were computed (the commit that adds this file has no output). Independent
work, not peer reviewed. Engine: theory/fR_gravity.py (Alkofer-Saueressig 1802.00498, f(R) to order N with matter;
20/20 checks against their tables).

WHY. Every top prediction in theory/asg_prediction.py, asg_content.py, asg_fermions.py and asg_closest.py uses the
Einstein-Hilbert truncation with a Type II cutoff, and the scheme spread (1L vs full) is already larger than the
measured top error. Going beyond Einstein-Hilbert asks first whether the fixed point itself is real: does it persist,
and converge, as R^2 ... R^N are added? The paper reports that for the SM and its small extensions the Type II fixed
point is "matter-dominated" (not continuously connected to the Type I one) and does not converge in N.
What this cannot do, stated: predict the top in the f(R) setting. With the exponential split and physical gauge the
cosmological constant drops out of the propagators, so Eichhorn-Held's f_y(Lambda) has no counterpart there, and the
gravitational push on the Yukawa coupling in f(R) is not published. Also stated: this Type II is the paper's
(exponential split, physical gauge, spectral sums), not Dona-Eichhorn-Percacci's (linear split, harmonic gauge, heat
kernel); a failure here is evidence about the coarse-graining class, not a proof about the other scheme.

CONTENTS (N_S, N_D, N_V), as in asg_content.py plus the two cases found there:
  SM (4, 22.5, 12); SM + 3 nu_R (4, 24, 12); SM + inert doublet (8, 22.5, 12); SM + 3 nu_R + PS+15 doublet (8, 24, 12)
  ["the closest case"]; SM + 51 Weyl (4, 25.5, 12) ["the extra fermions"]; MSSM / split SUSY (98, 30.5, 12);
  SUSY SU(5) (158, 51.5, 24); minimal SU(5) (34, 22.5, 24); SO(10) PS+15 (514, 24, 45).
TESTS for each, orders N = 1..N_MAX (= 8):
  R1 Type I: the tower of fixed points (each order seeded by the last). CONVERGES if it exists at every order with
     g_1 < 0 (Newton's constant positive), the relative changes of g_0 and g_1 from N = 6 to 7 and from 7 to 8 are below
     1%, and the number of stability coefficients with positive real part is the same at N = 6, 7, 8.
  R2 Type II, gravity-type: the Type I fixed point at each N deformed along Type i (c from 0 to 1); reports c where it
     is lost (annihilation), or that it reaches Type II, and then the same convergence test.
  R3 Type II, matter-dominated: the Type II Einstein-Hilbert fixed point and its tower, each order taking the root
     nearest the last in (g_0, g_1) among all roots found from a grid of seeds; the same convergence test.
VERDICT per content: "Type I stable" if R1 converges. For the Type II scheme behind the top predictions: "Type II
stable" if R2 or R3 converges; otherwise "Type II unstable beyond Einstein-Hilbert". HEADLINE rule: if the closest case
and the extra-fermions case are both "Type II unstable", the repo's top predictions from gravity rest on a fixed point
that does not survive beyond Einstein-Hilbert in this scheme; reported as such.
    python3 theory/asg_fR.py > results/theory/asg_fR.txt
"""
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)
import production_v2_2 as P  # noqa: E402
import fR_gravity as F  # noqa: E402

N_MAX = 8
CONTENTS = [("SM", (4, 22.5, 12)), ("SM + 3 nu_R", (4, 24, 12)), ("SM + inert doublet", (8, 22.5, 12)),
            ("the closest case", (8, 24, 12)), ("the extra fermions", (4, 25.5, 12)),
            ("MSSM / split SUSY", (98, 30.5, 12)), ("SUSY SU(5)", (158, 51.5, 24)), ("minimal SU(5)", (34, 22.5, 24)),
            ("SO(10) PS+15", (514, 24, 45))]


def converged(tw):
    """tw: [(N, g, theta)] for N = 1..N_MAX. (bool, reason)."""
    if len(tw) < N_MAX or any(g is None for _, g, _ in tw):
        lost = next((n for n, g, _ in tw if g is None), len(tw) + 1)
        return False, f"lost at N = {lost}"
    if any(g[1] >= 0 for _, g, _ in tw):
        return False, "g_1 >= 0 at some order"
    g6, g7, g8 = (tw[i][1] for i in (5, 6, 7))
    rel = max(abs(g7[k] - g6[k]) / abs(g7[k]) for k in (0, 1)), max(abs(g8[k] - g7[k]) / abs(g8[k]) for k in (0, 1))
    npos = [sum(1 for z in tw[i][2] if z.real > 0) for i in (5, 6, 7)]
    ok = rel[0] < 0.01 and rel[1] < 0.01 and len(set(npos)) == 1
    return ok, f"rel. changes {rel[0]:.2%}, {rel[1]:.2%}; relevant directions {npos}"


def matter_tower(nm):
    g = F.eh_seed(nm, F.TYPE_II)
    if g is None:
        return [(1, None, None)]
    out = [(1, g, F.thetas(g, nm, F.TYPE_II))]
    for n in range(2, N_MAX + 1):
        roots = F.all_roots(g, nm, F.TYPE_II)
        if not roots:
            out.append((n, None, None))
            return out
        q = min(roots, key=lambda r: abs(r[0] - g[0]) / (1 + abs(g[0])) + abs(r[1] - g[1]) / (1 + abs(g[1])))
        g = q
        out.append((n, g, F.thetas(g, nm, F.TYPE_II)))
    return out


def fmt_theta(th):
    return ", ".join(f"{z.real:+.2f}" + (f"{z.imag:+.2f}i" if abs(z.imag) > 1e-9 else "") for z in th[:4])


def main():
    t0 = time.time()
    lines, checks = [], []
    w = lines.append

    def one(i):
        name, nm = CONTENTS[i]
        t1 = F.tower(nm, F.TYPE_I, N_MAX)
        gt = F.gravity_type_tower(nm, N_MAX)
        mt = matter_tower(nm)
        return t1, gt, mt
    res = P._parallel_map(one, len(CONTENTS))

    w("=" * 78)
    w("BEYOND EINSTEIN-HILBERT: DO THE GRAVITY FIXED POINTS SURVIVE R^2 ... R^8? (f(R) with matter, 1802.00498)")
    w("=" * 78)
    verdict = {}
    for (name, nm), (t1, gt, mt) in zip(CONTENTS, res):
        w("")
        w(f"{name}  (N_S, N_D, N_V) = {nm}")
        c1, why1 = converged(t1)
        last = next((x for x in reversed(t1) if x[1] is not None), None)
        if last:
            gn, lam = F.eh_dictionary(last[1])
            w(f"  R1 Type I: N = {last[0]}: g0, g1, g2 = {', '.join(f'{x:+.4f}' for x in last[1][:3])}"
              f" (EH dictionary g* = {gn:.3f}, lambda* = {lam:+.3f}); theta = {fmt_theta(last[2])}")
        w(f"     -> {'CONVERGES' if c1 else 'does not converge'} ({why1})")
        lost = [(n, cl) for n, g, _, cl in gt if g is None]
        gt3 = [(n, g, th) for n, g, th, _ in gt]
        if lost:
            w("  R2 Type II gravity-type: lost on the way to Type II at "
              + "; ".join(f"N = {n}: c = {cl:.3f}" for n, cl in lost))
            c2 = False
        else:
            c2, why2 = converged(gt3)
            w(f"  R2 Type II gravity-type: reaches Type II at every N; theta(N = {N_MAX}) = {fmt_theta(gt3[-1][2])}"
              f" -> {'CONVERGES' if c2 else 'does not converge'} ({why2})")
        c3, why3 = converged(mt)
        seq = [(n, g) for n, g, _ in mt if g is not None]
        w("  R3 Type II matter-dominated: g1 by order = " + ", ".join(f"{g[1]:+.3f}" for _, g in seq)
          + (f"; lost at N = {mt[-1][0]}" if mt[-1][1] is None else ""))
        if seq:
            gn, lam = F.eh_dictionary(seq[0][1])
            w(f"     (EH: g* = {gn:.3f}, lambda* = {lam:+.3f})")
        w(f"     -> {'CONVERGES' if c3 else 'does not converge'} ({why3})")
        v1 = "Type I stable" if c1 else "Type I unstable"
        v2 = "Type II stable" if (c2 or c3) else "Type II unstable beyond Einstein-Hilbert"
        verdict[name] = (v1, v2)
        w(f"  VERDICT: {v1}; {v2}")

    w("")
    w("SUMMARY")
    w("-" * 78)
    for name, _ in CONTENTS:
        w(f"  {name:22s} {verdict[name][0]:16s} {verdict[name][1]}")
    head = all(verdict[k][1].startswith("Type II unstable") for k in ("the closest case", "the extra fermions"))
    w("")
    w("HEADLINE: " + ("the closest case and the extra-fermions case are both Type II unstable: the repo's top predictions"
                      " from gravity rest on a fixed point that does not survive beyond Einstein-Hilbert in this scheme"
                      if head else "at least one of the closest case and the extra-fermions case keeps a stable Type II"
                      " fixed point beyond Einstein-Hilbert"))
    sm1 = res[0][0]
    checks.append(("the SM Type I tower reproduces Table 5 at N = 8 (g0 -6.7775, g1 -5.2646)",
                   sm1[7][1] is not None and abs(sm1[7][1][0] + 6.7775) < 6e-4 and abs(sm1[7][1][1] + 5.2646) < 6e-4,
                   f"{sm1[7][1][0]:.4f}, {sm1[7][1][1]:.4f}" if sm1[7][1] is not None else "lost"))
    checks.append(("the SM verdict agrees with the paper's Table 9 (Type I converges, Type II does not)",
                   verdict["SM"] == ("Type I stable", "Type II unstable beyond Einstein-Hilbert"), f"{verdict['SM']}"))
    nu = verdict["SM + 3 nu_R"]
    checks.append(("SM + 3 nu_R agrees with the paper's Table 9 (Type I converges, Type II does not)",
                   nu == ("Type I stable", "Type II unstable beyond Einstein-Hilbert"), f"{nu}"))
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    for name, ok, detail in checks:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name} ({detail})")
    w("=" * 78)
    w(f"  {sum(ok for _, ok, _ in checks)}/{len(checks)} checks pass")
    w("=" * 78)
    print("\n".join(lines))
    print(f"Elapsed: {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
