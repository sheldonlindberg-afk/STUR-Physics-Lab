"""The numbers the prose quotes (README, ROADMAP, llms.txt, index.html) agree with the expected outputs.

The simulations' own tests pin their reports; this file pins the *documents about them*. It reads text only, so it
runs in a second. Each case ties one quoted number to the line of an expected output that prints it. Every case
here was a real mismatch found by the December 2026 audit (ROADMAP, "Audit fixes", item 1).
"""
import os
import re
from decimal import Decimal, ROUND_HALF_UP

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-")


def read(*path):
    with open(os.path.join(ROOT, *path), encoding="utf-8") as f:
        return f.read()


def sci(text):
    """'9.1×10³⁴' -> 9.1e34."""
    m = re.fullmatch(r"\s*([0-9.]+)\s*×\s*10([⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+)\s*", text)
    assert m, text
    return float(m.group(1) + "e" + m.group(2).translate(SUP))


def _round(x, digits):
    """x to `digits` significant figures, halves rounded up (as a reader rounds), as (mantissa digits, exponent)."""
    d = Decimal(repr(x))
    exp = d.adjusted()
    return d.scaleb(-exp).quantize(Decimal(1).scaleb(1 - digits), rounding=ROUND_HALF_UP), exp


def same(doc, out, digits):
    """doc and out agree when both are written to `digits` significant figures."""
    return _round(doc, digits) == _round(out, digits)


PROD = read("results", "production_v2_2.txt")
SIM = read("results", "sims", "so10_flavour.txt")
README = read("README.md")
ROADMAP = read("ROADMAP.md")
LLMS = read("llms.txt")
INDEX = read("index.html") + "\n" + read("map.html")     # the home page and the site map

# the chain table of Part T5 in the report: name, then M_I and M_GUT at one loop, at two loops, and tau_p
CHAINS = {}
for m in re.finditer(r"^\s+(PS\+D|PS|LR\+D|LR)\s{2,}-?\d.*\d+\.\d+\s+[0-9.]+e[+-]\d+\s+(?:ok|EXCLUDED)\s*$", PROD, re.M):
    CHAINS[m.group(1)] = [float(x) for x in re.findall(r"[0-9.]+e[+-]\d+", m.group(0))]
    assert len(CHAINS[m.group(1)]) == 5, m.group(0)
ROWS = {"PS": "Pati–Salam", "PS+D": "Pati–Salam + D-parity",
        "LR": "SU(3)×SU(2)²×U(1)_{B−L}", "LR+D": "same + D-parity"}


def test_report_has_every_chain():
    assert set(CHAINS) == set(ROWS), CHAINS


def test_readme_chain_table_matches_part_t5():
    """The README's Part T5 table: two-loop M_I, M_GUT and the proton lifetime, per chain."""
    for key, label in ROWS.items():
        row = re.search(r"^\| " + re.escape(label) + r" \| [^|]+\| ([^|]+) \| ([0-9.]+×10[⁰¹²³⁴⁵⁶⁷⁸⁹]+) yr", README, re.M)
        assert row, label
        m_i, m_gut = (sci(x) for x in row.group(1).split(","))
        m_i2, m_g2, tau = CHAINS[key][2], CHAINS[key][3], CHAINS[key][4]
        assert same(m_i, m_i2, 2) and same(m_gut, m_g2, 2), (label, row.group(1), CHAINS[key])
        assert same(sci(row.group(2)), tau, 2), (label, row.group(2), tau)


def test_readme_scorecard_proton_row_matches_part_t5():
    row = re.search(r"^\| proton decay \| pass \(no GUT\) \| \*\*fail\*\* \(p → ν̄K⁺\) \| pass \(([^)]+) yr\) \| "
                    r"pass \(([^)]+) yr\) \| \*\*fail\*\* \(([^)]+) yr\) \|", README, re.M)
    assert row
    for text, key in zip(row.groups(), ("PS", "LR", "LR+D")):
        assert same(sci(text), CHAINS[key][4], 1), (key, text, CHAINS[key][4])


def test_bottom_tau_mismatch_after_left_right_running():
    """-0.60 with SM running to -0.42 with left-right running, in the report, README and ROADMAP."""
    want = re.search(r"\(m_b - m_tau\)/m_b: -0\.60 with SM running, (-0\.\d+) with left-right running", PROD).group(1)
    want = want.replace("-", "−")
    assert f"from −0.60 (SM running) to {want}" in README
    assert f"-0.60 -> {want.replace('−', '-')}" in ROADMAP


def test_llms_txt_is_generated_from_the_outputs():
    """llms.txt holds no typed number: tools/build_llms.py reads each from an expected output (ROADMAP, Audit fixes 4)."""
    import sys
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    import build_llms
    assert LLMS == build_llms.build(), "run python3 tools/build_llms.py"


def test_roadmap_joint_chi2_line_matches_part_m2():
    row = re.search(r"SO\(10\) via PS\+15\s+\d+\s+[0-9.e+]+\s+(\d+)\s+([0-9.]+)", SIM)
    doc = re.search(r"only PS\+15\s+survives \(chi\^2 [0-9.]+, (\d+) dof, ([0-9.]+) sigma", ROADMAP.replace("\n  ", " "))
    assert row and doc, (row, doc)
    assert doc.groups() == row.groups(), (doc.groups(), row.groups())


def test_certified_report_is_for_the_current_model():
    """results/production_v2_2_certified.txt is the same run plus the certificates: same inputs, checks, stages."""
    cert = read("results", "production_v2_2_certified.txt")
    for pat in (r"Inputs: (\d+) measured", r"Comparisons: (\d+) measured", r"(\d+)/\d+ checks pass"):
        assert re.search(pat, cert).group(1) == re.search(pat, PROD).group(1), pat
    # the certified run has exactly one more stage (survey_certificates)
    stages = lambda s: int(re.search(r"\((\d+) stages, \d+ edges\)", s).group(1))
    assert stages(cert) == stages(PROD) + 1
    assert re.search(r"Certificates \(at m_t\(m_t\)\): 80 of 82", cert)


def test_every_number_on_a_sim_card_is_the_one_its_output_prints():
    """tools/sim_values.py: each span on the sim cards (and the theory results they quote) equals what its rule captures from the expected output
    (the old test only asked that the text appear somewhere, which let a wrong 0.4 pass). After the expected outputs change:
    python3 tools/sim_values.py"""
    import sys
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    import sim_values
    bad = sim_values.mismatches(INDEX)
    assert not bad, bad
    # every number on the cards is marked: none of the old unchecked forms is left
    assert "<span data-unified>" not in INDEX and "<span data-inverse>" not in INDEX
    assert not re.search(r'<span data-sim="\w+">', INDEX)
    counts = {n: len(re.findall(rf'<span data-sim="{n}" data-key=', INDEX)) for n in sim_values.RULES}
    assert counts == {"so10_flavour": 61, "unified": 16, "inverse": 16, "resistance": 17, "split": 20,
                      "gauginos": 12, "triplet": 6, "lambda3": 10, "main": 12, "edge": 8,
                      "soft": 8, "egluino": 12, "chiral": 1, "dedge": 7, "gtop": 5, "gneeds": 3, "asgg": 1, "asgp": 5, "asgc": 1, "asgf": 7, "asgx": 3, "fRg": 1, "asgfr": 3, "ygr": 1, "asgy": 4, "indg": 1, "igb": 2, "swp": 7, "p15": 9, "pdd": 4, "fin": 23}, counts


def test_unification_sigmas_are_quoted_to_one_decimal():
    """Part U prints 78.8 and 78.5; the documents once said 79 for both (ROADMAP, Audit fixes 6)."""
    u = re.search(r"gauge unification fail \(([0-9.]+) sigma\)", PROD).group(1)
    b = re.search(r"b-tau unification fail \(([0-9.]+) sigma\)", PROD).group(1)
    assert f"unification by {u}σ, b-τ by {b}σ" in README
    assert f"| gauge unification | fail ({u}σ)" in README and f"| b–τ unification | fail ({b}σ)" in README
    assert f'data-v="jt.smU">{u}<' in INDEX and f'data-v="jt.smB">{b}<' in INDEX


def test_certified_report_body_is_the_plain_report():
    """Beyond the header counts: the two reports differ only in the certificate section, the stage lists that now include
    survey_certificates, the model-graph line and the timing (ROADMAP, Audit fixes 5). A changed number anywhere else
    means the committed certified report is stale."""
    import difflib
    cert = read("results", "production_v2_2_certified.txt").splitlines()
    plain = PROD.splitlines()
    expected = re.compile(
        r"Certificat|exclusions are proved|whole parameter space|interval bounds|matrix entries|^\s+\d+ s\.$|Not proved|"
        r"survival needs|survey_certificates|inputs: none|takes: texture_survey|assumes: only with|^\s+m_t\(m_t\)$|"
        r"several minutes|Model graph|^Elapsed|^\s+([A-Za-z_0-9]+: )?[a-z_0-9]+(, [a-z_0-9]+)*,?$")
    odd = []
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, plain, cert, autojunk=False).get_opcodes():
        if tag != "equal":
            odd += [l for l in plain[i1:i2] + cert[j1:j2] if not expected.search(l)]
    assert not odd, odd[:5]


def test_left_right_with_d_parity_neutrino_claims_match_the_sim_output():
    """README and ROADMAP say LR+D has 28 type I + II fits, M_R/M_I 18 to 63, and needs v_R >= 8.3e10 against 5.6e10 GeV
    (a factor 1.5): the sim's report now prints those numbers (ROADMAP, Audit fixes 2)."""
    flat = re.sub(r"\s+", " ", SIM)
    m = re.search(r"Left-right with D-parity, at its own scales .*?types I \+ II: (\d+) fit\(s\) within 3 sigma .*?"
                  r"M_R,3/M_I ([0-9.]+) to ([0-9.]+), delta .*?needs v_R >= ([0-9.e+]+) GeV against the chain's own "
                  r"M_I/g_R = ([0-9.e+]+) GeV: a factor ([0-9.]+)", flat)
    assert m, "the LR+D own-scale lines are missing from results/sims/so10_flavour.txt"
    fits, lo, hi, floor, chain, ratio = m.groups()
    road = re.sub(r"\s+", " ", ROADMAP)
    assert f"({fits}, M_R/M_I = {round(float(lo))} to {round(float(hi))})" in road
    assert f"v_R >= {float(floor) / 1e10:.1f}e10 GeV" in road and f"chain's {float(chain) / 1e10:.1f}e10 GeV" in road
    assert f"a factor {ratio[:3]}" in road or f"by a factor {float(ratio):.1f}" in road
