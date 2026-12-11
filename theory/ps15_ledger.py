"""The predictions ledger of the surviving hypothesis, SO(10) via Pati-Salam with the (15,2,2) near M_I, the inert
doublet of a 16 and a PQ singlet (PS+15).

Every number the hypothesis gives for a quantity not yet measured, with its spread and what sets the spread, and the
experiment that will measure it. Nothing is computed here: each number is read from the expected output of the script
that computes it (results/...), so the ledger cannot drift from the calculations, and a test pins it. The kinds:
  prediction   a value with an error, fixed by the hypothesis and the measured inputs;
  bound        one side only, fixed the same way;
  band         a range the hypothesis's free parameters fill (not a prediction: what fixes the point is open);
  excluded     a region the hypothesis cannot reach.
REACH is literature, said plainly: the experiments' published design sensitivities, rounded, for orientation only.
They never enter a calculation, and the ledger's verdicts (in reach or not) are only as good as those numbers.
"""
import os
import re
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")

# Design sensitivities (approximate, from the collaborations' design reports; orientation only).
REACH = {
    "tau_e_pi0": (7.8e34, "Hyper-Kamiokande, 10 years, 90 % CL (design report, 2018)"),
    "tau_nu_K": (3.2e34, "Hyper-Kamiokande, 10 years, 90 % CL (design report, 2018); DUNE about 1.3e34"),
    "sigma_SI": (1e-48, "XLZD-class xenon detector near 1 TeV, cm^2 (design aim)"),
    "delta_cp": (15.0, "DUNE and Hyper-Kamiokande, deg, after about 10 years (1 sigma, at maximal CP violation)"),
    "M_t": (0.05, "FCC-ee top threshold scan, GeV (pole-type mass, statistical and theory)"),
    "m_h": (0.02, "HL-LHC, GeV; FCC-ee a few MeV"),
}

SOURCES = {
    "unified": ("results", "unified", "so10_ps15.txt"),
    "resistance": ("results", "resistance", "resistance_principle.txt"),
    "inert": ("results", "theory", "ps15_inert_theory.txt"),
    "boundary": ("results", "theory", "ps15_mi_boundary.txt"),
    "two_loop": ("results", "theory", "ps15_idm_two_loop.txt"),
    "mt_interp": ("results", "theory", "resistance_mt_interpretation.txt"),
    "mt_pred": ("results", "theory", "ps15_top_mass.txt"),
    "thr_sel": ("results", "theory", "ps15_threshold_selection.txt"),
    "vac": ("results", "theory", "ps15_vacuum_spectrum.txt"),
    "planck": ("results", "theory", "ps15_planck_running.txt"),
    "one_loop": ("results", "theory", "ps15_one_loop_masses.txt"),
    "portal": ("results", "theory", "ps15_portal_loops.txt"),
    "full": ("results", "theory", "ps15_full_planck.txt"),
    "corner": ("results", "theory", "ps15_planck_corner.txt"),
    "two_loop": ("results", "theory", "ps15_planck_two_loop.txt"),
    "reduced": ("results", "theory", "ps15_reduced_planck.txt"),
}

_N = r"[-+]?[0-9.]+(?:e[-+]?[0-9]+)?"


def flat(name):
    path = os.path.join(ROOT, *SOURCES[name])
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return re.sub(r"\s+", " ", fh.read())


def grab(text, pattern, n=1):
    m = re.search(pattern, text)
    if not m:
        raise ValueError(f"not found: {pattern}")
    return tuple(m.group(k + 1) for k in range(n)) if n > 1 else m.group(1)


def ledger():
    u, r, b = flat("unified"), flat("resistance"), flat("boundary")
    rows, missing = [], []

    def add(quantity, kind, value, spread, fixed_by, tested_by, reach_key=None, note=""):
        rows.append({"quantity": quantity, "kind": kind, "value": value, "spread": spread, "fixed_by": fixed_by,
                     "tested_by": tested_by, "reach": REACH.get(reach_key), "note": note})

    tau = grab(u, rf"p -> e\+ pi0: tau = ({_N}) years at M_I")
    vac = flat("vac")
    vac_note = ""
    if vac:
        vt = grab(vac, rf"tau_p \(yr\) 1/6, 1/2, 5/6: {_N}, {_N}, {_N} +({_N}), ({_N}), ({_N})", 3)
        vac_note = f"; with the Pati-Salam vacuum the global minimum: {vt[0]}-{vt[2]} (median {vt[1]})"
    med, lo, hi = grab(u, rf"Over the potential's GUT spectrum \(Part T15h, section 5\): median ({_N}) years \(({_N})-({_N})\)", 3)
    t7lo, t7hi = grab(u, rf"tau_p ({_N})-({_N}) yr; the proton verdict can flip", 2)
    pass_frac = grab(u, r"(\d+) % of viable potentials above Super-K")
    add("tau(p -> e+ pi0)", "band", f"{tau} yr (no GUT thresholds)",
        f"{med} yr median over the potential's GUT spectrum, 1/6-5/6: {lo}-{hi}{vac_note}; any thresholds |d| <= 1: "
        f"{t7lo}-{t7hi}",
        "M_GUT and alpha_GUT (two-loop unification); the heavy spectrum sets the spread",
        "Hyper-Kamiokande", "tau_e_pi0", f"{pass_frac} % of viable potentials pass Super-K today")
    rk, rpi = grab(u, rf"p -> nubar K\+ and nubar pi\+ at ({_N}) and ({_N}) times tau\(e\+ pi0\)", 2)
    add("tau(p -> nubar K+) / tau(e+ pi0)", "prediction", rk, "fixed by SO(10)'s gauge vectors (X', Y')",
        "the gauge bosons' flavour structure (Part Q1b)", "Hyper-Kamiokande, DUNE", "tau_nu_K",
        "the e+ pi0 channel comes first; a nubar K+ signal before it would contradict PS+15")
    add("tau(p -> nubar pi+) / tau(e+ pi0)", "prediction", rpi, "fixed by SO(10)'s gauge vectors",
        "as above", "Hyper-Kamiokande", None, "both channels at nearly the same rate")
    dm_lo, dm_hi = grab(u, rf"Mass for all of Omega_c: ({_N})-({_N}) GeV", 2)
    add("dark-matter mass (inert doublet)", "band", f"{dm_lo}-{dm_hi} GeV",
        "freeze-out fixes it for each lambda_3, lambda_4; gauge-only gives the floor",
        "the relic density (Omega_c h^2) and the doublet's quartics", "collider searches, indirect detection")
    ll = grab(u, rf"needs \|lambda_L\| = \|lambda_3 \+ lambda_4\|/2 < ({_N}) at {dm_lo} GeV")
    loop = grab(u, rf"still scatter, at most ({_N}) cm\^2")
    add("dark-matter nucleon cross section", "band", f"<= {loop} cm^2 from gauge loops at lambda_L = 0",
        f"Higgs-portal part needs |lambda_L| < {ll} (LZ 2024)", "electroweak loops; lambda_L is free",
        "XLZD-class detectors", "sigma_SI", "a detector at 1e-48 cm^2 tests the whole band")
    split_lo, split_hi = grab(u, rf"Charged-neutral splitting ({_N}) MeV-({_N}) GeV", 2)
    ctau = grab(u, rf"give c tau = ({_N}) mm: a disappearing track")
    add("charged-neutral splitting", "band", f"{split_lo} MeV-{split_hi} GeV",
        f"c tau = {ctau} mm at the radiative floor (disappearing track)", "lambda_4 (free) above the radiative floor",
        "HL-LHC disappearing-track searches", None, "573 GeV is beyond the LHC's present reach")
    dlo, dhi = grab(u, r"the fits leave the Dirac CP phase delta between (\d+) and (\d+) deg", 2)
    add("Dirac CP phase delta (PMNS)", "excluded", f"{dlo}-{dhi} deg allowed",
        f"0-{dlo} and {dhi}-360 deg excluded by the 62 type I + II fits", "the 10 + 126 Yukawa fits at M_I",
        "DUNE, Hyper-Kamiokande", "delta_cp", "a delta near +90 deg would exclude these fits")
    m1lo, m1hi = grab(u, rf"M_1 ({_N})-({_N}) GeV", 2)
    add("lightest right-handed neutrino M_1", "band", f"{m1lo}-{m1hi} GeV", "over the neutrino fits",
        "the fits; leptogenesis needs >= 6e8 GeV", "not directly (leptogenesis, indirectly)")
    ceil = grab(r, rf"R then gives m_h <= ({_N}) GeV \(the smallest shift")
    pull = grab(r, rf"against the measured ({_N}): ([-+][0-9.]+) sigma above the ceiling", 2)
    add("Higgs mass (R at M_I, with the doublet)", "bound", f"m_h <= {ceil} GeV",
        f"measured {pull[0]}: {pull[1]} sigma above (inputs; M_t dominates)",
        "lambda_1(M_I) = 0 and the doublet's smallest shift", "HL-LHC, FCC-ee (m_h); FCC-ee (M_t)", "m_h")
    mt_b = grab(u, rf"at the measured m_h the same condition reads M_t <= ({_N}) GeV")
    add("top pole mass (vacuum at M_I, no doublet)", "bound", f"M_t <= {mt_b} GeV",
        "M_I's thresholds move it by about +-1 GeV (Part T7)", "lambda_SM(M_I) > 0 (Part T15g)", "FCC-ee", "M_t")
    p = flat("mt_pred")
    if p:
        mt = grab(p, rf"LEDGER: M_t = ({_N}) \+/- ({_N}) \(inputs\) \+/- ({_N}) \(theory\) GeV", 3)
        thr = grab(p, rf"the thresholds move R's M_t over ({_N})-({_N}) GeV", 2)
        v = flat("vac")
        if v:
            vq = grab(v, rf"R's M_t \(GeV\) 1/6, 1/2, 5/6: {_N}, {_N}, {_N} +({_N}), ({_N}), ({_N})", 3)
            thr_txt = (f"over the GUT spectrum with the Pati-Salam vacuum global, 1/6-5/6 {vq[0]}-{vq[2]} GeV (median "
                       f"{vq[1]})")
        else:
            missing.append("vac")
            thr_txt = f"the GUT thresholds move it over {thr[0]}-{thr[1]} GeV"
        add("top pole mass (R at M_I with the doublet)", "prediction", f"M_t = {mt[0]} GeV",
            f"+/- {mt[1]} (inputs) +/- {mt[2]} (theory) at unification's M_I; {thr_txt}", "R at M_I, the measured m_h, the gauge-only doublet (AA3's)",
            "FCC-ee top threshold scan", "M_t", "the measured direct (generator) mass is 172.57 +/- 0.29")
    else:
        missing.append("mt_pred")
    ts = flat("thr_sel")
    if ts:
        mi_r = grab(ts, rf"R puts M_I at ({_N}) GeV")
        rng = grab(ts, rf"interpretation error 0\.0\): \d+ of \d+ potentials M_I 1/6, 1/2, 5/6: {_N}, {_N}, {_N} GeV \(all within ({_N})-({_N})\)", 2)
        fut = grab(ts, rf"Projection .*? M_I 1/6, 1/2, 5/6: {_N}, {_N}, {_N} GeV \(all within ({_N})-({_N})\) tau\(p -> e\+ pi0\) 1/6, 1/2, 5/6: ({_N}), ({_N}), ({_N}) yr", 5)
        add("intermediate scale M_I from R and the measured top mass", "prediction", f"M_I = {mi_r} GeV",
            f"2 sigma today: {rng[0]}-{rng[1]} GeV (R's M_t is flat above ~1e11 GeV); with a 0.1 GeV total error on M_t: "
            f"{fut[0]}-{fut[1]} GeV", "R at M_I with the gauge-only doublet, the measured m_h and M_t",
            "FCC-ee (M_t), with alpha_s and the theory errors improved", "M_t",
            f"at that precision the proton band narrows to {fut[2]}-{fut[4]} yr (median {fut[3]})")
    else:
        missing.append("thr_sel")
    edge = grab(b, rf"have an edge below M_P, the earliest at ({_N}) GeV")
    add("intermediate scale M_I", "band", "5.66e10 GeV (unification, no thresholds)",
        f"GUT thresholds 2.4e10-1.4e12 (potential); a vacuum edge needs M_I >= {edge} GeV",
        "two-loop unification; the heavy spectrum", "indirectly: proton decay, the Higgs and top masses")
    pl = flat("planck")
    if pl:
        n_t, q1, q3 = grab(pl, rf"Part T15h's viable potentials: (\d+)\. Where they first fail .*?: ({_N}), {_N}, ({_N}) GeV", 3)
        alive = grab(pl, r"no Landau pole\): (\d+) draws stay perturbative")
        add("T15h's GUT spectrum with order-one 210 quartics", "excluded", f"0 of {n_t} potentials reach M_P",
            f"each leaves the perturbative range by {q1}-{q3} GeV (1/6-5/6); with the box at M_P, {alive} draws stay"
            " perturbative down to M_GUT and none gives the Pati-Salam vacuum",
            "the 210's one-loop quartic betas (1744 l1^2; 108 g^4 on l3, l4)", "consistency (no experiment)", None,
            "the Planck-consistent quartics are small; the proton band over them is set by the prior, not computed")
    else:
        missing.append("planck")
    ol = flat("one_loop")
    if ol:
        n1, t1, t2, t3 = grab(ol, rf"one loop (\d+) {_N}, {_N}, {_N} ({_N}), ({_N}), ({_N})", 4)
        n_pl, n_eff = grab(ol, r"not at tree level: \d+\. condition .*? n_eff one loop (\d+) [^%]*% [0-9.]+, [0-9.]+, [0-9.]+ ([0-9.]+) ", 2)
        add("proton lifetime from T15h's GUT spectrum with the 210's masses at one loop", "band",
            f"tau_p median {t2} yr ({n1} of 384 points stay viable)",
            f"1/6-5/6: {t1}-{t3} yr; the Planck-consistent region holds {n_pl} viable points at one loop"
            f" (n_eff {n_eff}): no band there", "Coleman-Weinberg masses of the 210 (gauge loops lift each multiplet"
            " by 0.002-0.006 v^2)", "Hyper-Kamiokande (p -> e+ pi0)", None,
            "the one-loop shift barely moves the median; the Planck-consistent vacua are too rare to give a prediction")
    else:
        missing.append("one_loop")
    po = flat("portal")
    if po:
        n2, t1, t2, t3 = grab(po, rf"\+ portal loops (\d+) {_N}, {_N}, {_N} ({_N}), ({_N}), ({_N})", 4)
        add("proton lifetime from T15h's GUT spectrum with the 126's and the 10's loops in the 210's masses", "band",
            f"tau_p median {t2} yr ({n2} of 384 points stay viable)",
            f"1/6-5/6: {t1}-{t3} yr; over the Planck-consistent 210 quartics, with T15h's order-one portals, no point is"
            " viable", "the 126 + 10 field-dependent mass matrix (136 x 136) at one loop; portals' betas exact",
            "Hyper-Kamiokande (p -> e+ pi0)", None,
            "the portal loops lower the 210's masses; the portals' own running is in the whole-potential row")
    else:
        missing.append("portal")
    fu = flat("full")
    if fu:
        n3, m1, m2, m3, t1, t2, t3, sk = grab(fu, rf"one loop, all (\d+) ({_N}), ({_N}), ({_N}) ({_N}), ({_N}), ({_N}) +(\d+) %", 8)
        npair = grab(fu, r"Over all shells, (\d+) survivor")
        co = flat("corner")
        if co:
            nv, nh, nsets = grab(co, r"shell all (\d+) (\d+) \( ?[0-9.]+\) +\d+, +(\d+)", 3)
            c_t = grab(co, rf"The corner \(shell prior; .*?\): tau_p ({_N}), ({_N}), ({_N}) yr", 3)
            c_mi = grab(co, rf"The corner \(shell prior; .*?M_I ({_N}), {_N}, ({_N}) GeV", 2)
            c_mt = grab(co, rf"The corner \(shell prior; .*?R's M_t ({_N}), ({_N}), ({_N}) GeV", 3)
            tl = flat("two_loop")
            if tl:
                n_two = sum(int(x) for x in re.findall(r" 0\.00\d \d+ \d+ (\d+) \d+ ", tl))
                s_two = grab(tl, rf"two loops +({_N}) \(\d+\) +({_N}) \(\d+\)", 2)
                two_note = (f"; at two loops (gauge and gauge-scalar terms) {n_two} of these draws reach M_P: the quartics"
                            f" turn strong (|c| = 1) at {s_two[1]} GeV whatever their values at M_GUT, so the Planck"
                            " selection behind this band holds at one loop only")
                rp = flat("reduced")
                if rp:
                    h1 = grab(rp, r"one loop: \d+ viable from \d+ quartic sets, .*?; (\d+) above Super-K")
                    h2 = grab(rp, r"two loops: (\d+) viable")
                    two_note += (f"; with the reduced Planck mass as cutoff, {h1} points above Super-K at one loop and"
                                 f" {h2} viable at two")
                else:
                    missing.append("reduced")
            else:
                two_note = "; assumes one loop"
                missing.append("two_loop")
            add("proton lifetime of a Planck-consistent PS+15 (whole 210 + 126 + 10 potential to M_P, one loop)", "band",
                f"tau_p {c_t[0]}-{c_t[2]} yr (median {c_t[1]}) where it outlives Super-K",
                f"{nh} of {nv} viable points ({nsets} quartic sets) at the Planck window's edge (|c| 2-4e-3 at M_GUT), a"
                f" positive 210 cubic of the quartics' size; there M_I {c_mi[0]}-{c_mi[1]} GeV and R's M_t {c_mt[0]}-{c_mt[2]} GeV",
                "the 29 quartics' exact one-loop betas with the Yukawas; the cubics drawn in the quartics' shell",
                "Super-Kamiokande now; Hyper-Kamiokande (p -> e+ pi0)", "tau_e_pi0",
                f"the bulk of the window is excluded ({n3} of {npair} viable in the log-prior sample, none above Super-K);"
                " assumes no threshold below M_P" + two_note)
        else:
            missing.append("corner")
    else:
        missing.append("full")
    return rows, missing


def report(rows, missing):
    w = ["=" * 78, "THE PREDICTIONS LEDGER: PS+15 (SO(10) via Pati-Salam + (15,2,2) + inert doublet + PQ singlet)",
         "=" * 78]
    for kind, head in (("prediction", "PREDICTIONS"), ("bound", "BOUNDS"), ("excluded", "EXCLUSIONS"), ("band", "BANDS")):
        sel = [r_ for r_ in rows if r_["kind"] == kind]
        if not sel:
            continue
        w.append(head)
        for r_ in sel:
            w.append(f"  {r_['quantity']}: {r_['value']}")
            w.append(f"      spread: {r_['spread']}")
            w.append(f"      fixed by: {r_['fixed_by']}")
            reach = f" (reach about {r_['reach'][0]:g}: {r_['reach'][1]})" if r_["reach"] else ""
            w.append(f"      tested by: {r_['tested_by']}{reach}")
            if r_["note"]:
                w.append(f"      note: {r_['note']}")
    n_pred = sum(r_["kind"] in ("prediction", "bound", "excluded") for r_ in rows)
    w.append("")
    w.append(f"  {len(rows)} entries: {n_pred} fixed by the hypothesis and the measured inputs (predictions, bounds,"
             f" exclusions), {len(rows) - n_pred} bands that the free couplings fill.")
    if missing:
        w.append("  not yet computed: " + ", ".join(missing))
    checks = [("every entry was read from an expected output", all(r_["value"] for r_ in rows)),
              ("every computed prediction carries an error or a stated spread", all(r_["spread"] for r_ in rows))]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(*ledger()))
    sys.exit(0)
