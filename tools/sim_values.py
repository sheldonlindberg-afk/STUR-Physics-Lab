"""The numbers on the website's sim cards, each tied to the expected output that prints it.

Every number on a card is a span  <span data-sim="NAME" data-key="KEY">text</span>.  RULES[NAME][KEY] is a regular
expression with one group, searched in that sim's expected output (whitespace collapsed to single spaces); the span's
text must equal what it captures. A typed value that drifts from the output therefore fails, not just a value that is
missing from it.

    python3 tools/sim_values.py           rewrite every span from its rule (after the expected outputs change)
    python3 tools/sim_values.py --check   exit 1 if any span disagrees (tests/test_docs.py does this)
"""
import os
import re
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
FILES = {"so10_flavour": "results/sims/so10_flavour.txt",
         "unified": "results/unified/so10_ps15.txt",
         "inverse": "results/inverse/so10_ps15_inverse.txt",
         "resistance": "results/resistance/resistance_principle.txt",
         "split": "results/split/split_susy_resistance.txt",
         "gauginos": "results/theory/split_gaugino_unification.txt",
         "triplet": "results/theory/split_triplet_hypothesis.txt",
         "lambda3": "results/theory/ps15_lambda3.txt",
         "main": "results/production_v2_2.txt",
         "edge": "results/theory/edge_principle.txt",
         "soft": "results/theory/soft_edge.txt",
         "egluino": "results/theory/edge_gluino.txt",
         "chiral": "results/theory/helix_chirality.txt",
         "dedge": "results/theory/double_edge.txt",
         "gtop": "results/theory/gravity_top.txt",
         "gneeds": "results/theory/gravity_needs.txt",
         "asgp": "results/theory/asg_prediction.txt",
         "asgg": "results/theory/asg_gravity.txt",
         "asgc": "results/theory/asg_content.txt",
         "asgf": "results/theory/asg_fermions.txt",
         "asgx": "results/theory/asg_closest.txt",
         "fRg": "results/theory/fR_gravity.txt",
         "asgfr": "results/theory/asg_fR.txt",
         "ygr": "results/theory/yukawa_gravity.txt",
         "asgy": "results/theory/asg_yukawa_fR.txt",
         "indg": "results/theory/induced_gravity.txt",
         "igb": "results/theory/induced_gravity_beyond.txt",
         "swp": "results/theory/theory_sweep.txt",
         "p15": "results/theory/ps15_scored.txt",
         "pdd": "results/theory/ps15_direct_detection.txt",
         "fin": "results/final/stur_final.txt"}
SPAN = re.compile(r'<span data-sim="(\w+)" data-key="([^"]+)">([^<]*)</span>')

_N = r"[0-9.e+]+"        # a number as the reports print it: 5.66e+10, 125.15
_TWO_LOOP = rf"Two loops: M_I = ({_N}) GeV, M_GUT = ({_N}) GeV, 1/alpha_GUT = [0-9.]+ \(one loop: {_N}, {_N}"
_HB = rf"m_h >= ([0-9.]+) \+/- ([0-9.]+) GeV at M_I = {_N} GeV \(M_t"
_TAU3 = r"tau_p \(1/6, 1/2, 5/6 of the potentials\): ({n}), ({n}), ({n}) years".format(n=_N)

RULES = {
    "so10_flavour": {
        "ps15.MI": _TWO_LOOP.replace("(" + _N + ") GeV, M_GUT = (" + _N + ")", "(" + _N + ") GeV, M_GUT = " + _N) + r"\)\. Proton: p -> e\+ pi0 in",
        "ps15.MGUT": _TWO_LOOP.replace("M_I = (" + _N + ") GeV, M_GUT = (" + _N + ")", "M_I = " + _N + " GeV, M_GUT = (" + _N + ")") + r"\)\. Proton: p -> e\+ pi0 in",
        "ps15.tau": rf"Proton: p -> e\+ pi0 in ({_N}) years against",
        "ps15.fits": r"(\d+) type I \(\+ II\) fits need f_3\(M_I\) >= [0-9.]+ at the chain\'s v_R",
        "c331.need": r"M_331 = 3e\+03 GeV: db_L = ([0-9.]+)",
        "c331.menu": r"each once\) gives ([0-9.]+): no closure",
        "c331.n": r"At two loops: .*?first holds for n = ([0-9]+):",
        "c331.mgut": r"At two loops: .*?M_GUT = ([0-9.e+]+) GeV\.",
        "s17.mh": r"M_h = ([0-9]+) GeV \(freeze-out of a Dirac doublet",
        "s17.lo": r"hold together for M_g from ([0-9.]+) TeV up to",
        "s17.r": r"M_S, so tan\(beta\) = 1\): .*? and the gluino at ([0-9.]+) TeV \(wino at",
        "s17.ms": r"2\.20e\+03 ([0-9.e+]+) [0-9.e+]+ [0-9.]+ [0-9.]+ [0-9.]+ [0-9.]+ ",
        "s17.mgut": r"2\.20e\+03 [0-9.e+]+ ([0-9.e+]+) [0-9.]+ [0-9.]+ [0-9.]+ [0-9.]+ ",
        "s17.tb": r"2\.20e\+03 [0-9.e+]+ [0-9.e+]+ [0-9.]+ [0-9.]+ ([0-9.]+) [0-9.]+ ",
        "s17.d5": r"2\.20e\+03 [0-9.e+]+ [0-9.e+]+ [0-9.]+ [0-9.]+ [0-9.]+ [0-9.]+ ([0-9.e+]+) ",
        "ps15.lam": r"the measured mass needs lambda_SM\(M_I\) = ([+-][0-9.]+) at M_I",
        "dm.mass": r"Mass for all of Omega_c: (\d+)-\d+ GeV",
        "hb.bound": _HB.replace("([0-9.]+) \\+/- ([0-9.]+)", "([0-9.]+) \\+/- [0-9.]+", 1),
        "hb.err": _HB.replace("([0-9.]+) \\+/- ([0-9.]+)", "[0-9.]+ \\+/- ([0-9.]+)", 1),
        "hb.pull": r"measured [0-9.]+ \+/- [0-9.]+: ([+-][0-9.]+) sigma above",
        "hb.mt": r"M_t <= ([0-9.]+) GeV \([0-9.]+ with the threshold\)",
        "hb.r15": r"needs M_15 <= ([0-9.]+) M_I",
        "hb.loop": r"\|delta lambda\| <= 1/16 pi\^2 = [0-9.]+\): m_h >= ([0-9.]+) GeV",
        "hb.gut": r"the bound rises to ([0-9.]+) \+/- [0-9.]+ GeV and the measured mass sits",
        "hb.gut.err": r"the bound rises to [0-9.]+ \+/- ([0-9.]+) GeV and the measured mass sits",
        "hb.gut.pull": r"the measured mass sits ([-+0-9.]+) sigma from it",
        "ax.fa": r"strong CP open : the minimal PQ content's axion has f_a <= (\d+) GeV",
        "ax.NDW": r"after inflation N_DW = (\d+) leaves stable",
        "ax.iso": r"allows at most ([0-9.e-]+) of",
        "flav.nsym": r"physical parameters (\d+) \(proved\): 0 prediction",
        "flav.n15": r"(\d+) of those make relations",
        "flav.n81": r"(\d+) classes fitted, 0 within 3 sigma",
        "flav.miss": r"the closest misses by ([0-9.]+) sigma \(1 relation",
        "fam.range": r"leaves (\d+ to \d+):",
        "win.r": r"Window with \|lambda\| <= 1 \(T9's box\): r = (\d+-\d+)",
        "tune.doublet": r"doublet ([0-9.e-]+), \(15,2,2\) [0-9.e-]+, inert doublet [0-9.e-]+\.",
        "tune.152": r"doublet [0-9.e-]+, \(15,2,2\) ([0-9.e-]+), inert doublet [0-9.e-]+\.",
        "tune.inert": r"doublet [0-9.e-]+, \(15,2,2\) [0-9.e-]+, inert doublet ([0-9.e-]+)\.",
        "dd.thresh": r"Delta m > (\d+) keV",
        "pq.dim": r"below dimension (\d+) \(f_a",
        "gut.viable": r"300000 points: \d+ with a viable 210, (\d+) with the 126 and 10 too",
        "gut.draws": r"(\d+) points: \d+ with a viable 210",
        "gut.lo": _TAU3.replace("({n}), ({n}), ({n})".format(n=_N), "(" + _N + "), " + _N + ", " + _N),
        "gut.med": _TAU3.replace("({n}), ({n}), ({n})".format(n=_N), _N + ", (" + _N + "), " + _N),
        "gut.hi": _TAU3.replace("({n}), ({n}), ({n})".format(n=_N), _N + ", " + _N + ", (" + _N + ")"),
        "gut.pass": r"(\d+) % of viable potentials pass",
        "m2.chi2": r"SO\(10\) via PS\+15 \d+ [0-9.e+]+ \d+ [0-9.]+ ([0-9.]+) ",
        "m2.hmargin": r"a margin of (-?[0-9.]+) sigma; proton decay",
        "m2.pmargin": r"ln tau within \+-[0-9.]+, a margin of ([0-9.]+) sigma",
        "t14.vR": r"v_R <= ({n}) GeV everywhere on the family".format(n=_N),
        "t14.short": r"Short by (\d+ times) at the floor",
    },
    "unified": {
        "MI": _TWO_LOOP.replace("(" + _N + ") GeV, M_GUT = (" + _N + ")", "(" + _N + ") GeV, M_GUT = " + _N),
        "MGUT": _TWO_LOOP.replace("M_I = (" + _N + ") GeV, M_GUT = (" + _N + ")", "M_I = " + _N + " GeV, M_GUT = (" + _N + ")"),
        "tau": rf"p -> e\+ pi0: tau = ({_N}) years at M_I",
        "limit": rf"against Super-K's ({_N}) \(A_L",
        "rK": r"nubar K\+ and nubar pi\+ at ([0-9.]+) and [0-9.]+ times",
        "rPi": r"nubar K\+ and nubar pi\+ at [0-9.]+ and ([0-9.]+) times",
        "fits": r"misses by \d+ sigma \(Part T15\); (\d+) type I \(\+ II\) fits",
        "dlo": r"Dirac CP phase delta between (\d+) and \d+ deg",
        "dhi": r"Dirac CP phase delta between \d+ and (\d+) deg",
        "mass": r"all of Omega_c h\^2 = 0\.12 at M = (\d+) GeV",
        "axion": r"isocurvature lets the axion be at most ([0-9.e-]+) of the dark matter",
        "chi2": r"\(inputs\), ([0-9.]+) \(with theory\) for 4 degrees",
        "hbound": r"m_h >= ([0-9.]+) \+/- [0-9.]+ GeV at M_I",
        "mt": r"M_t <= ([0-9.]+) GeV \([0-9.]+ with the threshold\)",
        "hgut": r"the bound rises to ([0-9.]+) \+/- [0-9.]+ GeV and the measured mass sits",
        "median": rf"Part T15h, section 5\): median ({_N}) years",
    },
    "inverse": {
        "MI": rf"M_I = ({_N}) GeV, M_GUT = {_N} GeV, 1/alpha_GUT = [0-9.]+ \(two loops",
        "MGUT": rf"M_I = {_N} GeV, M_GUT = ({_N}) GeV, 1/alpha_GUT = [0-9.]+ \(two loops",
        "ainv": r"1/alpha_GUT = ([0-9.]+) \(two loops; the \(15,2,2\)",
        "dlntau": r"ln tau_p \+/- ([0-9.]+):",
        "mu0": rf"mu_0 = ({_N}) GeV \(M_t \+- 1 sigma: {_N}-{_N}\)",
        "mu0band": rf"mu_0 = {_N} GeV \(M_t \+- 1 sigma: ({_N}-{_N})\)",
        "floor": rf"so M_I >= ({_N}) GeV \(",
        "tau_c": rf"tau\(p -> e\+ pi0\) >= ({_N}) years at the central M_t",
        "hyperk": rf"Hyper-K \(one tank, 10 years\) reaches ({_N}) years in e\+ pi0",
        "tau_m1": rf">= ({_N}) at M_t - 1 sigma",
        "nowindow": rf"without the data's window the same potentials reach ({_N})\.",
        "rK": r"tau\(p -> nubar K\+\)/tau\(e\+ pi0\): ([0-9.]+) \+/-",
        "rPi": r"tau\(p -> nubar pi\+\)/tau\(e\+ pi0\): ([0-9.]+) \+/-",
        "fits": r"Dirac CP phase delta \(PMNS\): \d+-\d+ deg over (\d+) fits",
        "dlo": r"The fits leave the Dirac CP phase between (\d+) and \d+ deg",
        "dhi": r"The fits leave the Dirac CP phase between \d+ and (\d+) deg",
    },
    "resistance": {
        "mp": r"SM to M_P M_P [0-9.e+]+ ([0-9.]+) ",
        "mp_pull": r"SM to M_P M_P [0-9.e+]+ [0-9.]+ [0-9.]+ [0-9.]+ \+([0-9.]+) /",
        "mssm": r"minimal SUSY SU\(5\) M_S [0-9.e+]+ ([0-9.]+) ",
        "ps": r"SO\(10\) via PS M_I [0-9.e+]+ ([0-9.]+) ",
        "lr": r"SO\(10\) via LR M_I [0-9.e+]+ ([0-9.]+) ",
        "lrd": r"SO\(10\) via LR\+D M_I [0-9.e+]+ ([0-9.]+) ",
        "ps15": r"SO\(10\) via PS\+15 M_I [0-9.e+]+ ([0-9.]+) ",
        "ps15_mi": r"SO\(10\) via PS\+15 M_I ([0-9.e+]+) ",
        "n_ok": r"are bounded below at the doublet's mass and (\d+) stay bounded below",
        "shift": r"the doublet shifts lambda_1\(M_I\) by \+([0-9.]+) to",
        "ceil": r"R then gives m_h <= ([0-9.]+) GeV \(the smallest shift",
        "cpull": r"against the measured [0-9.]+: \+([0-9.]+) sigma above the ceiling",
        "band": r"\|m_h - measured\| = ([0-9.]+) GeV\.",
        "f1": r"does as well with probability ([0-9]+\.[0-9]+);",
        "fn": r"hypotheses tested\) with probability ([0-9]+\.[0-9]+)\.",
        "f3": r"GeV, (\d+)% of the ln mu range",
        "checks": r"(\d+/\d+) checks pass",
    },
    "split": {
        "dm": r"the dark matter at M_DM = (\d+) GeV",
        "mg": r"M_g = ([0-9.]+) \+- [0-9.]+ \(inputs",
        "err": r"\(theory\) TeV = [0-9.]+ \+- ([0-9.]+) TeV",
        "err_in": r"M_g = [0-9.]+ \+- ([0-9.]+) \(inputs",
        "err_th": r"\(inputs, dark-matter mass\) \+- ([0-9.]+) \(theory\)",
        "ms": rf"M_S = ({_N}) GeV \(R:",
        "mgut": rf"\(R: {_N}\), M_GUT = ({_N}) GeV",
        "sm_mu": rf"lambda = 0 at ({_N}) GeV; the light",
        "factor": r"down by a factor (\d+)",
        "tau5": rf"p -> K\+ nubar ({_N}) yr \(limit",
        "top": r"up to M_GUT at most ([0-9.]+) \(limit",
        "k_lo": r" 0\.01 ([0-9.]+) ",
        "k_hi": r" 3\.00 ([0-9.]+) ",
        "w_hi": r" 59152 ([0-9.]+) ",
        "g_lo": r"gluino lies between ([0-9.]+) and",
        "g_hi": r"gluino lies between [0-9.]+ and ([0-9.]+) TeV",
        "s_lo": rf"M_S between ({_N}) and",
        "s_hi": rf"M_S between {_N} and ({_N}) GeV",
        "checks": r"(\d+/\d+) checks pass",
    },
    "gauginos": {
        "mw": rf"cross at M_W = ({_N}) GeV",
        "mg": rf"cross at M_W = {_N} GeV, M_g = ({_N}) GeV",
        "tau": rf"tau_p\(e\+ pi0\) = ({_N}) yr \(Super-K",
        "bino": rf"the bino at ({_N}) GeV",
        "mw_lo": rf"M_W ({_N})-{_N} GeV, M_g",
        "mw_hi": rf"M_W {_N}-({_N}) GeV, M_g",
        "mg_lo": rf"GeV, M_g ({_N})-{_N} GeV, tau_p",
        "mg_hi": rf"GeV, M_g {_N}-({_N}) GeV, tau_p",
        "hino": r"the Higgsino-Higgs loop (-[0-9.]+) of the wino",
        "sig": r"mu > 0 .*?sigma_SI = ([0-9.e+-]+) cm\^2",
        "lzx": r"excluded \(([0-9.]+) of the limit\)",
        "checks": r"(\d+/\d+) checks pass",
    },
    "triplet": {
        "k_min": r"lightest for k >= ([0-9.]+);",
        "k_max": r"for k <= ([0-9.]+)\. Hypothesis",
        "lean": r"d ln M_W / d ln k = ([0-9.]+)",
        "w3": rf"3\.000 +({_N}) ",
        "tau3": rf"3\.000 +{_N} +{_N} +{_N} +{_N} +({_N})",
        "checks": r"(\d+/\d+) checks pass",
    },
    "lambda3": {
        "r1": r"max \|c\| = 1\.0: at [0-9.e+]+ GeV; lambda\^3 against the whole one-loop beta on the field points: ([0-9.]+)",
        "lev": r"equals the whole one-loop beta at max \|c\| = ([0-9.]+)",
        "mu_eq": rf"reached at ({_N}) GeV: there",
        "base": rf"without lambda\^3: +{_N}, ({_N}),",
        "base_pole": rf"without lambda\^3: +{_N}, {_N}, ({_N})",
        "with": rf"nearest reference\): {_N}, ({_N}),",
        "lo": rf"1 sigma of T: {_N}-{_N}, ({_N})-{_N},",
        "hi": rf"1 sigma of T: {_N}-{_N}, {_N}-({_N}),",
        "pole": rf"nearest reference\): {_N}, {_N}, ({_N})",
        "checks": r"(\d+/\d+) checks pass",
    },
    "main": {
        "alpha": r"Z_0 / \(2 R_K\) = ([0-9.e+-]+) = alpha",
        "ag_p": r"proton alpha_G = ([0-9.e+-]+)",
        "neff": r"SM, Higgs minimally coupled \(xi = 0\) N_eff = (\d+):",
        "cut": r"SM, Higgs minimally coupled \(xi = 0\) N_eff = \d+: Lambda = ([0-9.]+) M_P",
        "vac": r"too large by 10\^(\d+)\.",
        "mu0": r"lambda < 0 from mu_0 = ([0-9.e+]+) GeV to M_P",
        "S": r"with gravity [0-9.e+]+ -[0-9.]+ ([0-9.]+) ",
        "logp": r"with gravity [0-9.e+]+ -[0-9.]+ [0-9.]+ (-\d+) ",
        "tau": r"with gravity [0-9.e+]+ -[0-9.]+ [0-9.]+ -\d+ (\d+) ",
        "tau_lo": r"M_t (\d+) / \d+ alpha_s_MZ",
        "tau_hi": r"M_t \d+ / (\d+) alpha_s_MZ",
        "checks": r"(\d+/\d+) checks pass",
    },
    "edge": {
        "stab": r"stability edge \(min lambda = 0 below M_P\): M_t = ([0-9.]+) GeV",
        "inst": r"instability edge \(a bubble in our past light cone\): M_t = ([0-9.]+) GeV",
        "pct": r"(\d+)% of the way across the band",
        "E": r"E stability edge: pull \+[0-9.]+ sigma \(inputs\), \+([0-9.]+) sigma \(with theory\)",
        "I": r"I \(instability edge\) excluded at ([0-9.]+) sigma",
        "pa": r"PRIOR_A, uniform in M_t: ([0-9.]+)",
        "pb": r"PRIOR_B, uniform in ln M_t from 1 GeV: ([0-9.]+)",
        "checks": r"(\d+/\d+) checks pass",
    },
    "soft": {
        "mt": r"point prediction \(threshold-free M_I\): M_t\^S = ([0-9.]+) GeV",
        "err": r"total ([0-9.]+) GeV\. Measured",
        "pull": r"pull (-?[0-9.]+) sigma",
        "lo": r"band over M_I's thresholds: M_t\^S = ([0-9.]+) to",
        "hi": r"band over M_I's thresholds: M_t\^S = [0-9.]+ to ([0-9.]+) GeV",
        "off": r"offset from the Planck-scale stability edge: predicted (\+[0-9.]+) GeV",
        "p": r"threshold band with probability ([0-9.]+)",
        "checks": r"(\d+/\d+) checks pass",
    },
    "egluino": {
        "mg": r"1\.0 [0-9.e+]+ ([0-9.]+) [0-9.e+-]+ [0-9.e+-]+ detector-stable <- the edge",
        "ms": r"1\.0 ([0-9.e+]+) [0-9.]+ [0-9.e+-]+ [0-9.e+-]+ detector-stable <- the edge",
        "g15": r"1\.5 [0-9.e+]+ ([0-9.]+) ",
        "g3": r"3\.0 [0-9.e+]+ ([0-9.]+) ",
        "spread": r"spread ([0-9.]+) TeV against",
        "ct_lo": r"c tau = ([0-9.e+]+) to [0-9.e+]+ m: detector-stable",
        "ct_hi": r"c tau = [0-9.e+]+ to ([0-9.e+]+) m: detector-stable",
        "err": r"edge row: M_g = [0-9.]+ \+- ([0-9.]+) TeV",
        "pull": r"pull above the limit (\+[0-9.]+) sigma",
        "pbelow": r"probability below the limit ([0-9.]+):",
        "mt": r"moves M_g by \+-([0-9.]+) TeV",
        "checks": r"(\d+/\d+) checks pass",
    },
    "chiral": {
        "checks": r"(\d+/\d+) checks pass",
    },
    "asgg": {
        "checks": r"(\d+/\d+) checks pass",
    },
    "asgp": {
        "lam2": r"SM 1L-II [0-9.]+ (-[0-9.]+) ",
        "lamIa": r"SM 1L-Ia [0-9.]+ (-[0-9.]+) ",
        "mt1": r"SM 1L-Ia: M_t = ([0-9.]+) \+-",
        "mt2": r"SM full-Ia: M_t = ([0-9.]+) \+-",
        "n": r"\((\d+ of 4) fixed points survive\)",
    },
    "asgc": {
        "nur": r"SM \+ 3 nu_R +4 +24 +12 +1L +\([0-9.]+, (-[0-9.]+);",
    },
    "fRg": {
        "checks": r"(\d+/\d+) checks pass",
    },
    "ygr": {
        "checks": r"(\d+/\d+) checks pass",
    },
    "asgy": {
        "fy": r"H-Y1: SM, N = 8, scheme A: G f_y = ([+-][0-9.]+)",
        "chg": r"change N = 6 -> 8: ([0-9.]+%)",
        "fyc": r"the closest case: G f_y = ([+-][0-9.]+)",
        "flam": r"G f_lambda = 2 eta_phi = ([+-][0-9.]+)",
    },
    "fin": {
        "mh": r"Survives\. At PS\+15's threshold, M_I = [0-9.e+]+ GeV, R gives m_h = ([0-9.]+) \+/-",
        "sig": r"R gives m_h = [0-9.]+ \+/- ([0-9.]+) GeV against",
        "pull": r"against the measured [0-9.]+: ([+-][0-9.]+) sigma \(F1\)",
        "mi": r"At PS\+15's threshold, M_I = ([0-9.e+]+) GeV",
        "mp": r"The same condition at the Planck mass gives ([0-9.]+) GeV",
        "npass": r"under direct detection: ([0-9]+) of [0-9]+ points",
        "blo": r"R's Higgs band there is ([0-9.]+)-[0-9.]+ GeV",
        "bhi": r"R's Higgs band there is [0-9.]+-([0-9.]+) GeV",
        "bpull": r"GeV, ([+-][0-9.]+) sigma from the measured mass \(F2\)",
        "n3": r"What it predicts: ([0-9]+) of [0-9]+ allowed points",
        "npass2": r"What it predicts: [0-9]+ of ([0-9]+) allowed points",
        "mlo": r"Within 1 sigma the dark-matter particle weighs ([0-9]+)-[0-9]+ GeV",
        "mhi": r"Within 1 sigma the dark-matter particle weighs [0-9]+-([0-9]+) GeV",
        "mlo2": r"Within 1 sigma the dark-matter particle weighs ([0-9]+)-[0-9]+ GeV",
        "mhi2": r"Within 1 sigma the dark-matter particle weighs [0-9]+-([0-9]+) GeV",
        "dlo": r"with a charged partner ([0-9.]+)-[0-9.]+ GeV heavier",
        "dhi": r"with a charged partner [0-9.]+-([0-9.]+) GeV heavier",
        "llo": r"at most [0-9.e+-]+ cm\^2, ([0-9.]+)-[0-9.]+x below LZ",
        "lhi": r"at most [0-9.e+-]+ cm\^2, [0-9.]+-([0-9.]+)x below LZ",
        "f1": r"a random threshold does as well with probability ([0-9.]+), the best of",
        "fn": r"the best of [0-9]+ with ([0-9.]+) \(R3\)",
        "grav": r"heavy vectors supply ([0-9.e+-]+) of what induced gravity needs",
        "checks": r"(\d+/\d+) checks pass",
    },
    "pdd": {
        "frac": r"within 3 sigma \([0-9.]+ GeV\): [0-9]+ of [0-9]+ \(([0-9.]+%);",
        "mlo": r"within 1 sigma: M = ([0-9]+)-[0-9]+ GeV",
        "mhi": r"within 1 sigma: M = [0-9]+-([0-9]+) GeV",
        "pull": r"D2 .*? pull ([+-][0-9.]+) ->",
    },
    "p15": {
        "mh": r"R AT M_I .*? m_h = ([0-9.]+) \+/- [0-9.]+ GeV: pull",
        "sig": r"R AT M_I .*? m_h = [0-9.]+ \+/- ([0-9.]+) GeV: pull",
        "pull": r"R AT M_I .*? GeV: pull ([+-][0-9.]+) ->",
        "mppt": r"THE MULTIPLE-POINT PRINCIPLE AT M_I.*? M_t = ([0-9.]+) \+/-",
        "mpph": r"THE MULTIPLE-POINT PRINCIPLE AT M_I.*? m_h = ([0-9.]+) \+/-",
        "frac": r"of the measured m_h: [0-9]+ of [0-9]+ \(([0-9.]+%)\)",
        "le": r"best of 7: ([0-9.]+) ->",
        "grav": r"need [0-9.e+]+ GeV\^2: ratio ([0-9.e+-]+) ->",
        "surv": r"SURVIVORS: ([^ ]+, [^ ]+, \S+)",
    },
    "swp": {
        "sw": r"SW m_h = ([0-9.]+) \+/- [0-9.]+ GeV: pull",
        "swpull": r"SW m_h = [0-9.]+ \+/- [0-9.]+ GeV: pull (-[0-9.]+)",
        "mppt": r"\(M_t and m_h predicted\) .*? MPP ([0-9.]+) [0-9.]+ ",
        "mpph": r"\(M_t and m_h predicted\) .*? MPP [0-9.]+ ([0-9.]+) ",
        "mppp": r"MPP p = ([0-9.e+-]+) ",
        "surv": r"SURVIVORS: (\w+)",
    },
    "igb": {
        "ratio": r"Delta M\^2 = -v\^2/6 = -[0-9]+ GeV\^2 \(repulsive\) = ([0-9.e-]+) of M_P",
        "d10": r"SM \+ 3 nu_R +N_S = 4: d = [+-][0-9.]+ at kappa = M_P, ([+-][0-9.]+) at kappa = 10 M_P",
    },
    "indg": {
        "mtf": r"vector weight -4: +S = [+-][0-9.]+ GeV\^2 .*?m_t,max = ([0-9.]+) GeV",
        "mtu": r"vector weight -3: +S = [+-][0-9.]+ GeV\^2 .*?m_t,max = ([0-9.]+) GeV",
        "ps": r"SO\(10\) PS\+15 +xi = 0: kappa = ([0-9.]+) M_P",
    },
    "asgfr": {
        "c2": r"the closest case \(N_S.*? R2 Type II gravity-type: lost on the way to Type II at N = 2: c = ([0-9.]+)",
        "g1a": r"the closest case \(N_S.*? R3 Type II matter-dominated: g1 by order = (-[0-9.]+),",
        "g1b": r"the closest case \(N_S.*? R3 Type II matter-dominated: g1 by order = [-0-9., ]*?(-[0-9.]+) \(EH",
    },

    "asgx": {
        "mt": r"PREDICTION: M_t = ([0-9.]+) \+/-",
        "mh": r"PREDICTION: M_t = [0-9.]+ \+/- [0-9.]+, m_h = ([0-9.]+)",
        "chi2": r"chi\^2 = ([0-9.]+) for 2 degrees",
    },
    "asgf": {
        "mh": r"PREDICTION: m_h = ([0-9.]+) \+/-",
        "err": r"PREDICTION: m_h = [0-9.]+ \+/- ([0-9.]+)",
        "pull": r"pull = ([+-][0-9.]+) -> H-F1",
        "weyl": r": ([0-9.]+) \+/- [0-9.]+ Weyl fermions",
        "f3mt": r"1L: \([0-9.]+, -[0-9.]+\), G f_y = -[0-9.]+: M_t = ([0-9.]+)",
        "f3mh": r"1L: \([0-9.]+, -[0-9.]+\), G f_y = -[0-9.]+: M_t = [0-9.]+ \(pull [+-][0-9.]+\), m_h = ([0-9.]+)",
        "f3mtf": r"full: \([0-9.]+, -[0-9.]+\), G f_y = -[0-9.]+: M_t = ([0-9.]+)",
    },
    "gneeds": {
        "fy": r"f_y = ([+-][0-9.]+) \+-",
        "cb": r"c_b = ([+-][0-9.e+-]+)",
        "checks": r"(\d+/\d+) checks pass",
    },
    "gtop": {
        "mt": r"M_t = ([0-9.]+) GeV \(alpha_s",
        "mh": r"m_h = ([0-9.]+) GeV \(alpha_s",
        "pt": r"measured M_t = [0-9.]+ \+/- [0-9.]+: pull -?([0-9.]+) sigma",
        "ph": r"measured m_h = [0-9.]+ \+/- [0-9.]+: pull -?([0-9.]+) sigma",
        "checks": r"(\d+/\d+) checks pass",
    },
    "dedge": {
        "mh": r"M_I m_h = ([0-9.]+) GeV, M_t = [0-9.]+ GeV M_I band",
        "mt": r"M_I m_h = [0-9.]+ GeV, M_t = ([0-9.]+) GeV M_I band",
        "mh_lo": r"band low m_h = ([0-9.]+) GeV",
        "mh_hi": r"band high m_h = ([0-9.]+) GeV",
        "mt_lo": r"band low m_h = [0-9.]+ GeV, M_t = ([0-9.]+) GeV",
        "mt_hi": r"band high m_h = [0-9.]+ GeV, M_t = ([0-9.]+) GeV",
        "checks": r"(\d+/\d+) checks pass",
    },
}


def extract(name):
    """{key: text} for one sim: every rule applied to its expected output; a rule that does not match is an error."""
    with open(os.path.join(ROOT, FILES[name]), encoding="utf-8") as fh:
        flat = re.sub(r"\s+", " ", fh.read())
    out = {}
    for key, rx in RULES[name].items():
        m = re.search(rx, flat)
        if not m:
            raise LookupError(f"{name}/{key}: rule matches nothing in {FILES[name]}: {rx}")
        out[key] = m.group(1)
    return out


PAGES = ("index.html", "map.html")      # the home page and the site map


def page(path=None):
    """One page, or (no path) every page of the site joined, as the checks read them."""
    if path:
        with open(path, encoding="utf-8") as fh:
            return fh.read()
    return "\n".join(page(os.path.join(ROOT, p_)) for p_ in PAGES)


def mismatches(html):
    """(name, key, shown, printed) for every span that disagrees with its rule, and every span without a rule."""
    want = {n: extract(n) for n in RULES}
    bad = []
    for m in SPAN.finditer(html):
        name, key, shown = m.groups()
        if name not in want or key not in want[name]:
            bad.append((name, key, shown, None))
        elif want[name][key] != shown:
            bad.append((name, key, shown, want[name][key]))
    return bad


def rewrite(html):
    want = {n: extract(n) for n in RULES}
    return SPAN.sub(lambda m: m.group(0) if m.group(1) not in want or m.group(2) not in want[m.group(1)] else
                    f'<span data-sim="{m.group(1)}" data-key="{m.group(2)}">{want[m.group(1)][m.group(2)]}</span>', html)


if __name__ == "__main__":
    bad_all, n_spans = [], 0
    for name_ in PAGES:
        path = os.path.join(ROOT, name_)
        html = page(path)
        if "--check" in sys.argv:
            bad_all += [(name_,) + b for b in mismatches(html)]
            continue
        new = rewrite(html)
        n_spans += len(SPAN.findall(new))
        if new != html:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(new)
    if "--check" in sys.argv:
        for b in bad_all:
            print("MISMATCH", b)
        sys.exit(1 if bad_all else 0)
    print(f"{n_spans} spans, {sum(len(v) for v in RULES.values())} rules")
