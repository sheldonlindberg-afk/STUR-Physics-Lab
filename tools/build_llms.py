"""Writes llms.txt: a short orientation for AI readers whose every number is read from an expected output.

The old llms.txt typed ~150 numbers by hand and drifted from the reports (ROADMAP, "Audit fixes", item 4). Now the
text below holds no measured or computed number except through a {placeholder}; RULES says which line of which
expected output each one comes from. A placeholder that matches nothing is an error. tests/test_docs.py checks that
llms.txt equals this script's output.

    python3 tools/build_llms.py            rewrite llms.txt
    python3 tools/build_llms.py --check    exit 1 if llms.txt is not what the outputs give
"""
import os
import re
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
FILES = {"prod": "results/production_v2_2.txt", "sim": "results/sims/so10_flavour.txt",
         "uni": "results/unified/so10_ps15.txt", "inv": "results/inverse/so10_ps15_inverse.txt",
         "ssr": "results/split/split_susy_resistance.txt", "gau": "results/theory/split_gaugino_unification.txt",
         "trip": "results/theory/split_triplet_hypothesis.txt", "lam3": "results/theory/ps15_lambda3.txt",
         "edge": "results/theory/edge_principle.txt", "soft": "results/theory/soft_edge.txt",
         "egl": "results/theory/edge_gluino.txt"}
N = r"[0-9.]+(?:e[+-]?\d+)?"
RULES = {
    "g_lo": ("ssr", r"gluino lies between ([0-9.]+) and"),
    "g_hi": ("ssr", r"gluino lies between [0-9.]+ and ([0-9.]+) TeV"),
    "g_dm": ("ssr", r"Higgsino dark matter at (\d+) GeV"),
    "g_c": ("ssr", r"M_g = ([0-9.]+) \+- [0-9.]+ \(inputs"),
    "g_err": ("ssr", r"\(theory\) TeV = [0-9.]+ \+- ([0-9.]+) TeV"),
    "w_c": ("gau", r"cross at M_W = ({n}) GeV".format(n=N)),
    "w_lo": ("gau", r"M_W ({n})-{n} GeV, M_g".format(n=N)),
    "w_hi": ("gau", r"M_W {n}-({n}) GeV, M_g".format(n=N)),
    "gg_c": ("gau", r"cross at M_W = {n} GeV, M_g = ({n}) GeV".format(n=N)),
    "k_min": ("trip", r"lightest for k >= ([0-9.]+);"),
    "k_max": ("trip", r"for k <= ([0-9.]+)\. Hypothesis"),
    "s_base": ("lam3", r"without lambda\^3: +{n}, ({n}),".format(n=N)),
    "s_l3": ("lam3", r"nearest reference\): {n}, ({n}),".format(n=N)),
    "s_r1": ("lam3", r"max \|c\| = 1\.0: at {n} GeV; lambda\^3 against the whole one-loop beta on the field points: ([0-9.]+)".format(n=N)),
    "age": ("prod", r"Age of the universe t0 ([0-9.]+) Gyr"),
    "survivors": ("prod", r"RESULT: (\d+) of 83 predictive patterns survive"),
    "excluded": ("prod", r"survive at every scale; (\d+) are excluded"),
    "checks": ("prod", r"(\d+/\d+) checks pass"),
    "mh": ("prod", r"four-loop QCD: M_h = ([0-9.]+) GeV \+/- [0-9.]+"),
    "mh_err": ("prod", r"four-loop QCD: M_h = [0-9.]+ GeV \+/- ([0-9.]+)"),
    "mh2": ("prod", r"M_h = ([0-9.]+) GeV and M_t = [0-9.]+ GeV \(measured"),
    "mt2": ("prod", r"M_h = [0-9.]+ GeV and M_t = ([0-9.]+) GeV \(measured"),
    "lamP": ("prod", r"lambda\(M_P\) = (-[0-9.]+), beta_lambda"),
    "ms": ("prod", r"M_S = ([0-9.]+) TeV \("),
    "mw": ("prod", r"M_W = ([0-9.]+) \+/- [0-9.]+ GeV \(MeV"),
    "mw_err": ("prod", r"M_W = [0-9.]+ \+/- ([0-9.]+) GeV \(MeV"),
    "s2": ("prod", r"sin\^2 theta_eff = ([0-9.]+) \+/-"),
    "etaB": ("prod", r"\(([0-9.]+) \+/- [0-9.]+\) x 10\^-10"),
    "mnu": ("prod", r"sum = ([0-9.]+) \+/- [0-9.]+ meV \(the smallest"),
    "tau_msusy": ("prod", r"MSSM above M_S \(Part I\) [0-9.e+]+ [0-9.]+ [0-9.]+ [0-9.]+ ({n}) \+/-".format(n=N)),
    "l2_tau": ("prod", r"with gravity [0-9.e+]+ -[0-9.]+ [0-9.]+ -\d+ (\d+) "),
    "h9_cut": ("prod", r"SM, Higgs minimally coupled \(xi = 0\) N_eff = \d+: Lambda = ([0-9.]+) M_P"),
    "e_stab": ("edge", r"stability edge \(min lambda = 0 below M_P\): M_t = ([0-9.]+) GeV"),
    "e_inst": ("edge", r"instability edge \(a bubble in our past light cone\): M_t = ([0-9.]+) GeV"),
    "e_E": ("edge", r"E stability edge: pull \+[0-9.]+ sigma \(inputs\), \+([0-9.]+) sigma"),
    "s_mt": ("soft", r"point prediction \(threshold-free M_I\): M_t\^S = ([0-9.]+) GeV"),
    "s_err": ("soft", r"total ([0-9.]+) GeV\. Measured"),
    "eg_mg": ("egl", r"edge row: M_g = ([0-9.]+) \+-"),
    "eg_err": ("egl", r"edge row: M_g = [0-9.]+ \+- ([0-9.]+) TeV"),
    "eg_ct": ("egl", r"c tau = ([0-9.e+]+ to [0-9.e+]+) m: detector-stable"),
    "ps_MI": ("prod", r"\bPS (?:-?[0-9.]+ )+?[^ ]*?\s*"),  # replaced below by the chain parser
}
del RULES["ps_MI"]
CHAIN = re.compile(r"^\s+(PS\+D|PS|LR\+D|LR)\s{2,}-?\d.*\d+\.\d+\s+[0-9.]+e[+-]\d+\s+(?:ok|EXCLUDED)\s*$", re.M)
UNI = {
    "uMI": r"Two loops: M_I = ({n}) GeV, M_GUT = {n} GeV".format(n=N),
    "uMG": r"Two loops: M_I = {n} GeV, M_GUT = ({n}) GeV".format(n=N),
    "utau": r"p -> e\+ pi0: tau = ({n}) years at M_I".format(n=N),
    "uchi2": r"\(inputs\), ([0-9.]+) \(with theory\) for 4 degrees",
}
INV = {
    "ifloor": r"tau\(p -> e\+ pi0\) >= ({n}) years at the central M_t".format(n=N),
    "ifloor1": r">= ({n}) at M_t - 1 sigma".format(n=N),
}


def sci(x, digits=2):
    """'5.66e+10' -> '5.7e10'-style: the report's own digits, exponent without + or leading zeros."""
    m, e = f"{float(x):.{digits - 1}e}".split("e")
    return f"{m}e{int(e)}"


def flat(key):
    with open(os.path.join(ROOT, FILES[key]), encoding="utf-8") as fh:
        return re.sub(r"\s+", " ", fh.read())


def values():
    v = {}
    texts = {k: flat(k) for k in FILES}
    for name, (f, rx) in RULES.items():
        m = re.search(rx, texts[f])
        if not m:
            raise LookupError(f"{name}: matches nothing in {FILES[f]}: {rx}")
        v[name] = m.group(1)
    for table, f in ((UNI, "uni"), (INV, "inv")):
        for name, rx in table.items():
            m = re.search(rx, texts[f])
            if not m:
                raise LookupError(f"{name}: matches nothing in {FILES[f]}: {rx}")
            v[name] = m.group(1)
    with open(os.path.join(ROOT, FILES["prod"]), encoding="utf-8") as fh:
        for m in CHAIN.finditer(fh.read()):
            c = re.findall(r"[0-9.]+e[+-]\d+", m.group(0))
            k = m.group(1).replace("+", "p")
            v[f"{k}_MI"], v[f"{k}_MG"], v[f"{k}_tau"] = sci(c[2]), sci(c[3]), sci(c[4])
    for k in ("PS", "PSpD", "LR", "LRpD"):
        if f"{k}_MI" not in v:
            raise LookupError(f"chain {k} not found in Part T5")
    for k in ("uMI", "uMG", "utau"):
        v[k] = sci(v[k], 3)
    for k in ("ifloor", "ifloor1", "tau_msusy", "s_base", "s_l3"):
        v[k] = sci(v[k])
    for k in ("w_c", "w_lo", "w_hi", "gg_c"):
        v[k] = f"{float(v[k]) / 1000:.3g}"
    return v


TEMPLATE = """\
# STUR Physics Lab: one simulation. Information for AI and LLM readers.

> Pure-Python (3.8+, standard library only) simulations with nothing tuned and nothing fitted. Measured inputs
> (PDG 2024, Planck 2018, CODATA, SI) are in INPUTS, measured results used only for judging in COMPARISONS, numerical
> settings in NUMERICS; everything else is calculated, and a test fails if a non-integer number appears outside those
> tables. Every number below is read from an expected output in results/ by tools/build_llms.py (a test checks it);
> the reasoning and the full tables are in README.md, the open items in ROADMAP.md.

## Headline results (production_v2_2.py, Parts A-Z)
- Cosmology: flat LambdaCDM age {age} Gyr from the inputs.
- Texture survey: of the 83 predictive quark mass-matrix texture-zero pairs {survivors} survives and {excluded} are excluded.
  Texture zeros calculate no CKM number in the SM, in 3-3-1 or in left-right models (Parts E-G).
- SM criticality (Part L): lambda(M_P) = 0 predicts M_h = {mh} +/- {mh_err} GeV against the measured 125.20; with
  lambda = beta_lambda = 0 at two loops, M_h = {mh2} GeV and M_t = {mt2} GeV. The measured M_h gives lambda(M_P) = {lamP}.
- Unification (Part I): the SM cannot unify; the MSSM reads alpha as a function of the superpartner scale (M_S ~ {ms} TeV).
- Proton decay (Part Q): minimal-SUSY-style p -> e+ pi0 gives {tau_msusy} yr against Super-K's 2.4e34.
- SO(10) chains at two loops (Part T5; M_I, M_GUT in GeV; tau_p in yr):
  PS {PS_MI}, {PS_MG}, {PS_tau}; PS+D {PSpD_MI}, {PSpD_MG}, {PSpD_tau}; LR {LR_MI}, {LR_MG}, {LR_tau};
  LR+D {LRpD_MI}, {LRpD_MG}, {LRpD_tau}. Part U scores every hypothesis against every condition: none of these survives them all.
- Baryon asymmetry (Part S): eta_B = {etaB}e-10 from Omega_b h^2 and T_CMB. Neutrinos (Part P): smallest mass sum {mnu} meV (NO).
- W mass (Part W): M_W = {mw} +/- {mw_err} GeV; sin^2 theta_eff = {s2}.
- Self-checks: {checks} pass.

## The one hypothesis that fails no tested condition (unified/so10_ps15.py)
- SO(10) via Pati-Salam with a light (15,2,2) (PS+15): M_I = {uMI} GeV, M_GUT = {uMG} GeV, tau(p -> e+ pi0) = {utau} yr,
  joint chi^2 {uchi2} for 4 degrees of freedom.
- inverse/so10_ps15_inverse.py runs it from the data to the unknowns: the vacuum's ceiling on M_I is a floor of {ifloor} yr
  on tau(p -> e+ pi0) at the central M_t ({ifloor1} yr at M_t - 1 sigma).

## Files
- final/stur_final.py: the final sim, everything in one run (PS+15 with every condition, the resistance principle at every
  threshold, PS+15's full error budget, its dark matter under LZ 2024, gravity), built by tools/build_final.py; output in results/final/
- production_v2_2.py: the simulation (Parts A-Z); expected output results/production_v2_2.txt, with proofs in results/production_v2_2_certified.txt
- sims/so10_flavour.py: the same script with SO(10) in place of 3-3-1, plus PS+15; sims/so10_flavour.diff is its exact diff; output in results/sims/
- unified/so10_ps15.py and inverse/so10_ps15_inverse.py: PS+15 alone and run backwards, built by tools/build_unified.py and tools/build_inverse.py
- resistance/resistance_principle.py: one principle (the Higgs vacuum on the edge of stability at every threshold) put to every
  hypothesis, built by tools/build_resistance.py; no hypothesis passes it and every other condition (results/resistance/)
- split/split_susy_resistance.py (built by tools/build_split.py) and theory/counting_engine.py: where R does predict. In split
  SUSY it fixes tan beta = 1 and M_S; with unification the gluino is {g_c} +- {g_err} TeV with the colour-triplet Higgs at
  M_GUT and lies between {g_lo} and {g_hi} TeV wherever the two free masses are allowed; the dark matter is a Higgsino at
  {g_dm} GeV; the engine's search over light multiplets finds this spectrum as the only survivor (results/split/, results/theory/)
- theory/split_gaugino_unification.py and theory/split_triplet_hypothesis.py: the two free masses closed. One gaugino mass at
  M_GUT (an SU(5)-singlet spurion) fixes the wino at {w_c} TeV ({w_lo}-{w_hi}) and the gluino at {gg_c} TeV; the colour triplet
  is placed at M_GUT by a stated hypothesis (orbifold doublet-triplet splitting), and the proton and a Higgsino LSP confine
  it to {k_min}-{k_max} M_GUT
- theory/ps15_lambda3.py: PS+15's GUT-scalar quartics turn strong at the reduced Planck mass at two loops (|c| = 1 at
  {s_base} GeV, {s_l3} GeV with the lambda^3 terms, which are {s_r1} of the one-loop running there)
- Parts H8, H9, L2 of production_v2_2.py: alpha = Z_0/(2 R_K); spacetime's stiffness induced by the SM's loops needs a cutoff
  of {h9_cut} M_P (G traded, not derived); the electroweak vacuum is metastable with lifetime 1e{l2_tau} yr (bounce with gravity)
- theory/edge_principle.py, soft_edge.py, edge_gluino.py (each registered before computing): the vacuum is stable for
  M_t < {e_stab} GeV and decays within the universe's age above {e_inst}; "exactly on the edge" at M_P is excluded at {e_E}
  sigma; the edge at PS+15's M_I predicts M_t = {s_mt} +- {s_err} GeV; in split SUSY the edge fixes the gluino at {eg_mg} +-
  {eg_err} TeV with c tau = {eg_ct} m (detector-stable), a number unification alone does not fix
- theory/helix_chirality.py: a three-fold helix on a circle is never chiral; S^1/Z_2 or T^2/Z_3 is, three generations at flux 6
- tests/: the no-tuning rule, the pinned numbers, and tests/test_docs.py (the documents agree with the outputs)
- index.html: the home page, the headline result and the final sim (final/stur_final.py, output results/final/stur_final.txt)
- map.html, assets/site-data.js: the site map, every other sim and result, and the numbers it shows (tools/site_data.py, tools/sim_values.py)
- archive/: notes and the 3-3-1 paper from the earlier codebase
"""


def build():
    return TEMPLATE.format(**values())


if __name__ == "__main__":
    path = os.path.join(ROOT, "llms.txt")
    out = build()
    if "--check" in sys.argv:
        with open(path, encoding="utf-8") as fh:
            ok = fh.read() == out
        print("llms.txt is current" if ok else "llms.txt differs from tools/build_llms.py")
        sys.exit(0 if ok else 1)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(out)
    print(f"llms.txt: {len(out.splitlines())} lines")
