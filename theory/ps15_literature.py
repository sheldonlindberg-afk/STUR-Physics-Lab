"""PS+15 against the published analyses of the same chains (registered before the full run).

QUESTION. Is the sim's Pati-Salam running the literature's, and where does PS+15's M_I = 5.7e10 GeV sit against the
published model closest to it? Two papers:
  * Mambrini, Nagata, Olive, Quevillon, Zheng, Phys. Rev. D 91 (2015) 095010, arXiv:1502.06929 (MNOQZ): two-loop
    unification for SO(10)'s intermediate groups with the minimal Higgs content (their App. B, b's from PyR@TE), Table 4
    giving log10 M_int, log10 M_GUT and g_GUT at one and two loops, their inputs (Table 7: alpha_s = 0.1185,
    1/alpha = 127.944, sin^2 theta_W = 0.23126, m_Z = 91.1876 GeV), tree-level matching (DR-bar), the top Yukawa in the
    SM's two-loop gauge running only. Their PS, PS x D, 3221 and 3221 x D contents are the sim's PS, PS+D, LR, LR+D.
  * Altarelli and Meloni, JHEP 08 (2013) 021, arXiv:1305.1001 (AM): SO(10) -> PS with the 126's (10,1,3) and (15,2,2)
    and a 45's (1,1,3) at M_I (their Table 2), one loop, inputs alpha_1Y = 0.016946, alpha_2L = 0.033812, alpha_3 =
    0.1176 at m_Z; M_I = (1.3 +- 0.2)e11 GeV, M_GUT = (1.9 +- 0.6)e16 GeV, 1/alpha_U ~ 36.4 (their eq. 8), and their
    Table 3's b's (SM 41/10, -19/6, -7; PS -7/3, 2, 28/3). PS+15 is AM's model without the (1,1,3), with the inert
    doublet in the SM stage, at two loops.

METHOD. The sim's own solver (sims/so10_flavour.py's solve_chain, chain_b's b's) with the papers' inputs, vector
matching constants off (the papers' tree-level matching); the papers' b's typed in below, as published.

SELF-CHECKS (registered).
  (a) the published b's (MNOQZ eqs. 43, 45, 47 for PS and PS x D; AM's Table 3, the (1,1,3) taken complex as its 28/3
      requires) equal chain_b's exactly;
  (b) one loop, MNOQZ's inputs: log10 M_int and log10 M_GUT within 0.02 of their Table 4 for PS, PS x D, 3221, 3221 x D;
  (c) two loops, the same: within 0.06 (their top-Yukawa term, c_a = (17/10, 3/2, 2) y_t^2, is not in the sim's gauge
      running; its size is part of the tolerance);
  (d) AM's model at one loop, their inputs: M_I and M_GUT inside their stated errors, 1/alpha_U within 0.5 of 36.4;
  (e) the decomposition below ends exactly (1e-9) at the sim's PS+15 working point.
REPORTED. The path from AM's M_I to the sim's: drop the (1,1,3); the sim's inputs; the inert doublet in the SM stage (from
its freeze-out mass, AA3); two loops; the vector bosons' MS-bar constants (5c). And MNOQZ's two-loop scales against the
sim's own PS and PS+D (its inputs and constants).

DISCLOSED. Before registration a scratch calculation reproduced, at one loop, MNOQZ's PS and PS x D and AM's
scales from these b's (agreeing to 0.003 in log10), and the sim's solver was run on its own inputs for PS, PS+D and PS+15
at one and two loops (PS+15: M_I = 5.6e11 at one loop, 5.66e10 at two). Not seen: the LR chains, every two-loop
reproduction with MNOQZ's inputs, and the decomposition's intermediate steps.

LEFT OUT. MNOQZ's threshold and Yukawa uncertainties; AM's fermion fits and leptogenesis (PS+15's own fits are T15's);
Bertolini, Di Luzio and Malinsky (arXiv:0903.4049), whose two-loop b's MNOQZ follow.

    python theory/ps15_literature.py        (a few seconds)
"""
import math
import os
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
import so10_flavour as S  # noqa: E402

F = Fr
# MNOQZ, App. B: b1 and b2 in their order (2L, 2R, 4); the SM's in (1, 2, 3)
MNOQZ_B = {
    "SM": ([F(41, 10), F(-19, 6), F(-7)],
           [[F(199, 50), F(27, 10), F(44, 5)], [F(9, 10), F(35, 6), F(12)], [F(11, 10), F(9, 2), F(-26)]]),
    "PS": ([F(-3), F(11, 3), F(-23, 3)],
           [[F(8), F(3), F(45, 2)], [F(3), F(584, 3), F(765, 2)], [F(9, 2), F(153, 2), F(643, 6)]]),
    "PS+D": ([F(11, 3), F(11, 3), F(-14, 3)],
             [[F(584, 3), F(3), F(765, 2)], [F(3), F(584, 3), F(765, 2)], [F(153, 2), F(153, 2), F(1759, 6)]]),
}
MNOQZ_INPUTS = {"alpha_em_inv_MZ": 127.944, "s2_hat_Z": 0.23126, "alpha_s_MZ": 0.1185, "M_Z": 91.1876}
# Table 4: (log10 M_int, log10 M_GUT, g_GUT) at two loops, then one loop
MNOQZ_T4 = {"PS": ((11.17, 15.929, 0.52738), (11.740, 16.07, 0.5241)),
            "PS+D": ((13.664, 14.95, 0.5559), (13.708, 15.23, 0.5520)),
            "LR": ((9.46, 16.20, 0.52612), (8.993, 16.68, 0.52124)),
            "LR+D": ((10.51, 15.38, 0.53880), (10.090, 15.77, 0.53478))}
AM_IN = (0.016946, 0.033812, 0.1176)                      # alpha_1Y (GUT-normalized), alpha_2L, alpha_3 at m_Z
AM_B = {"SM": [F(41, 10), F(-19, 6), F(-7)], "PS": [F(-7, 3), F(2), F(28, 3)]}    # Table 3: a3 a2L a1Y | a4 a'2L a2R
AM_RESULT = {"M_I": (1.3e11, 0.2e11), "M_GUT": (1.9e16, 0.6e16), "inv_alpha_U": 36.4}


def am_inputs():
    a1, a2, a3 = AM_IN
    inv_em = 1 / a2 + 1 / (float(S.GUT_NORM) * a1)    # 1/alpha = 1/alpha_2 + 1/alpha_Y, alpha_Y = (3/5) alpha_1
    return {"alpha_em_inv_MZ": inv_em, "s2_hat_Z": (1 / a2) / inv_em, "alpha_s_MZ": a3, "M_Z": 91.1876}


def chain(name, extra=(), dm=False):
    c = dict(S.so10_chains()[name])
    c.pop("sm_step", None)
    if extra:
        c["fields"] = list(c["fields"]) + list(extra)
        c["b1"], c["b2"] = S.chain_b(c["groups"], c["fields"])
    if dm:
        c["sm_step"] = S.so10_chains()[name]["sm_step"]
    return c


def solve(c, x, loops, vc=False):
    r = S.solve_chain(c, x, loops, None, vc)
    assert r["consistent"], r
    return r


def reorder_ps(b1, b2):
    """chain_b's (SU4, SU2L, SU2R) into MNOQZ's (2L, 2R, 4)."""
    p = [1, 2, 0]
    return [b1[i] for i in p], [[b2[i][j] for j in p] for i in p]


def main():
    t0 = time.time()
    lines = []
    w = lines.append
    w("PS+15 against the published analyses (theory/ps15_literature.py)")
    w("")
    w("A. The published b's against chain_b")
    ok_a = True
    sm1, sm2 = list(S.sm_gauge_b()), S.sm_two_loop_b()
    m = [F(v) for v in sm1] == MNOQZ_B["SM"][0] and [[F(v) for v in r] for r in sm2] == MNOQZ_B["SM"][1]
    ok_a &= m
    w(f"  SM (MNOQZ eq. 43): b1 and b2 {'equal' if m else 'DIFFER from'} the sim's")
    for nm in ("PS", "PS+D"):
        c = S.so10_chains()[nm]
        b1, b2 = reorder_ps(c["b1"], c["b2"])
        m = b1 == MNOQZ_B[nm][0] and b2 == MNOQZ_B[nm][1]
        ok_a &= m
        w(f"  {nm} (MNOQZ eq. {45 if nm == 'PS' else 47}): b1 {b1}, b2 {'equal' if m else 'DIFFER from'} the sim's")
    am = chain("PS+15", [((1, 1, 3), "scalar", 1)])
    m = [F(v) for v in am["b1"]] == AM_B["PS"] and MNOQZ_B["SM"][0] == AM_B["SM"]
    ok_a &= m
    w(f"  AM Table 3 (PS+15 + complex (1,1,3)): SU(4), SU(2)_L, SU(2)_R = {[str(v) for v in am['b1']]} "
      f"{'equal' if m else 'DIFFER from'} theirs (-7/3, 2, 28/3)")
    w("")
    w("B. MNOQZ's Table 4 reproduced with the sim's solver, their inputs, tree-level matching")
    w("  chain   loops  log10 M_int (theirs)   log10 M_GUT (theirs)   g_GUT (theirs)")
    dev = {1: 0.0, 2: 0.0}
    for nm, (two, one) in MNOQZ_T4.items():
        for loops, ref in ((1, one), (2, two)):
            r = solve(chain(nm), MNOQZ_INPUTS, loops)
            li, lg, gg = math.log10(r["M_I"]), math.log10(r["M_GUT"]), math.sqrt(4 * math.pi * r["alpha_GUT"])
            dev[loops] = max(dev[loops], abs(li - ref[0]), abs(lg - ref[1]))
            w(f"  {nm:6s}  {loops}      {li:7.3f} ({ref[0]:.3f})        {lg:7.3f} ({ref[1]:.3f})       "
              f"{gg:.4f} ({ref[2]:.4f})")
    w(f"  largest |difference| in log10 M: {dev[1]:.3f} at one loop, {dev[2]:.3f} at two")
    x = S._float_inputs()
    w("  the sim's own two-loop PS and PS+D (its inputs, MS-bar vector constants): " + "; ".join(
        f"{nm} log10 M_I = {math.log10(r['M_I']):.3f}, log10 M_GUT = {math.log10(r['M_GUT']):.3f}"
        for nm, r in ((n_, solve(chain(n_), x, 2, True)) for n_ in ("PS", "PS+D"))))
    w("")
    w("C. Altarelli-Meloni's model (PS + (10,1,3) + (15,2,2) + (1,1,3) at M_I), one loop, their inputs")
    r = solve(am, am_inputs(), 1)
    inv_u = 1 / r["alpha_GUT"]
    w(f"  M_I = {r['M_I']:.3g} GeV (theirs {AM_RESULT['M_I'][0]:.2g} +- {AM_RESULT['M_I'][1]:.1g}), M_GUT = "
      f"{r['M_GUT']:.3g} GeV (theirs {AM_RESULT['M_GUT'][0]:.2g} +- {AM_RESULT['M_GUT'][1]:.1g}), 1/alpha_U = {inv_u:.2f} "
      f"(theirs {AM_RESULT['inv_alpha_U']})")
    ok_d = (abs(r["M_I"] - AM_RESULT["M_I"][0]) <= AM_RESULT["M_I"][1]
            and abs(r["M_GUT"] - AM_RESULT["M_GUT"][0]) <= AM_RESULT["M_GUT"][1]
            and abs(inv_u - AM_RESULT["inv_alpha_U"]) <= 0.5)
    w("")
    w("D. From AM's M_I to PS+15's, one change at a time")
    steps = [
        ("AM: + (1,1,3), their inputs, one loop", am, am_inputs(), 1, False),
        ("without the (1,1,3) (PS+15's content above M_I)", chain("PS+15"), am_inputs(), 1, False),
        ("the sim's inputs", chain("PS+15"), x, 1, False),
        ("the inert doublet in the SM stage (from its freeze-out mass)", chain("PS+15", dm=True), x, 1, False),
        ("two loops", chain("PS+15", dm=True), x, 2, False),
        ("the vector bosons' MS-bar constants: the sim's PS+15", chain("PS+15", dm=True), x, 2, True),
    ]
    prev = None
    for label, c, xx, loops, vc in steps:
        r = solve(c, xx, loops, vc)
        fac = f" (x{r['M_I'] / prev:.2f})" if prev else ""
        w(f"  {label}: M_I = {r['M_I']:.3g} GeV{fac}, M_GUT = {r['M_GUT']:.3g} GeV, 1/alpha_GUT = "
          f"{1 / r['alpha_GUT']:.2f}")
        prev = r["M_I"]
    ref = S.solve_chain(S.so10_chains()["PS+15"], x, 2)
    ok_e = abs(r["M_I"] / ref["M_I"] - 1) < 1e-9 and abs(r["M_GUT"] / ref["M_GUT"] - 1) < 1e-9
    w(f"  the sim's PS+15 working point: M_I = {ref['M_I']:.4g}, M_GUT = {ref['M_GUT']:.4g} GeV")
    checks = [
        ("(a) the published b's equal chain_b's", ok_a),
        ("(b) MNOQZ's one-loop scales within 0.02 in log10", dev[1] <= 0.02),
        ("(c) MNOQZ's two-loop scales within 0.06 in log10", dev[2] <= 0.06),
        ("(d) AM's M_I, M_GUT inside their errors, 1/alpha_U within 0.5", ok_d),
        ("(e) the decomposition ends at the sim's PS+15 (1e-9)", ok_e),
    ]
    w("")
    w("SELF-CHECKS")
    for nm, ok in checks:
        w(f"  {'PASS' if ok else 'FAIL'} {nm}")
    n_ok = sum(ok for _, ok in checks)
    w(f"  {n_ok}/{len(checks)} checks pass")
    w(f"Elapsed: {time.time() - t0:.1f} s")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
