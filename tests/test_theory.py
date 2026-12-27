"""The theory sim (theory/ps15_inert_theory.py): its report is pinned, and the roadmap quotes it.

The full run takes about two minutes (Part L's matching is rebuilt): STUR_THEORY=1 runs it and compares with the expected
output; without it the committed output is checked against the roadmap, which is instant.
"""
import os
import re
import subprocess
import sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
OUT = os.path.join(ROOT, "results", "theory", "ps15_inert_theory.txt")


def _read(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def test_expected_output_passes_its_checks():
    text = _read(OUT)
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2), text[-300:]
    assert "[FAIL]" not in text


def test_roadmap_quotes_the_theory_sim():
    text = re.sub(r"\s+", " ", _read(OUT))
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    bound = re.search(r"Criticality then predicts m_h <= ([0-9.]+) GeV", text).group(1)
    pull = re.search(r"the closest is ([0-9.]+) sigma away", text).group(1)
    assert f"{bound} GeV" in road and f"{pull} sigma" in road, (bound, pull)


def test_full_run_reproduces_the_expected_output():
    import pytest
    if not os.environ.get("STUR_THEORY"):
        pytest.skip("set STUR_THEORY=1 to run the theory sim in full")
    run = subprocess.run([sys.executable, os.path.join(ROOT, "theory", "ps15_inert_theory.py")], capture_output=True, text=True,
                         check=True)
    strip = lambda t: re.sub(r"Elapsed: .*", "", t).strip()
    assert strip(run.stdout) == strip(_read(OUT))


def test_ps_quartics_expected_output_passes_its_checks():
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_quartics_theory.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text


def test_ps_quartics_roadmap_quotes_the_output():
    text = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "ps15_quartics_theory.txt")))
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    runaway = re.search(r"fails \(runaway or instability\) at ([0-9.e+]+) GeV", text).group(1)
    w05 = re.search(r"w = 0\.5 : (\d+) of (\d+) stay", text).groups()
    w10 = re.search(r"w = 1\.0 : (\d+) of (\d+) stay", text).groups()
    assert runaway in road, runaway
    assert f"{w05[0]} of {w05[1]}" in road and f"{w10[0]} of {w10[1]}" in road, (w05, w10)


def test_ps_quartics_full_run(tmp_path):
    import pytest
    if not os.environ.get("STUR_THEORY"):
        pytest.skip("set STUR_THEORY=1 (needs jax; about three minutes)")
    pytest.importorskip("jax")
    run = subprocess.run([sys.executable, os.path.join(ROOT, "theory", "ps15_quartics_theory.py")], capture_output=True,
                         text=True, check=True)
    strip = lambda t: re.sub(r"Elapsed: .*", "", t).strip()
    assert strip(run.stdout) == strip(_read(os.path.join(ROOT, "results", "theory", "ps15_quartics_theory.txt")))


def test_neutrino_refit_agrees_with_t15b_and_the_roadmap():
    """The refit (theory/ps15_neutrino_refit.py, an hour) of the neutrino fits at each (15,2,2) mass gives the quartic that T15b's
    table (fits at r = 1 only) gave, to about 15 %; the roadmap quotes the refit."""
    refit = _read(os.path.join(ROOT, "results", "theory", "ps15_neutrino_refit.txt"))
    rows = re.findall(r"^\s+([0-9.]+)\s+[0-9.e+]+\s+[0-9.]+\s+\d+ /\s+(\d+)\s+([0-9.]+) \(f", refit, re.M)
    assert len(rows) == 5, rows
    sim = _read(os.path.join(ROOT, "results", "sims", "so10_flavour.txt"))
    for r, fits, lam in rows:
        assert int(fits) > 0
        old = re.search(rf"^\s+{float(r):.1f}\s+[0-9.e+]+\s+[0-9.e+]+\s+[0-9.e+]+\s+[0-9.e+]+\s+\w+\.\s+([0-9.e+-]+)\s*$", sim, re.M)
        assert old, r
        assert abs(float(lam) / float(old.group(1)) - 1) < 0.15, (r, lam, old.group(1))
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "0.0523" in road and "0.1673" in road


def test_ps331_extension_expected_output():
    import subprocess, sys, pathlib
    out = subprocess.run([sys.executable, "theory/ps331_extension.py"], capture_output=True, text=True, check=True).stdout
    assert out.strip() == pathlib.Path("results/theory/ps331_extension.txt").read_text().strip()


def test_ps331_trinification_expected_output():
    import subprocess, sys, pathlib
    out = subprocess.run([sys.executable, "theory/ps331_trinification.py"], capture_output=True, text=True, check=True).stdout
    assert out.strip() == pathlib.Path("results/theory/ps331_trinification.txt").read_text().strip()


def test_ps331_su6_expected_output():
    import subprocess, sys, pathlib
    out = subprocess.run([sys.executable, "theory/ps331_su6.py"], capture_output=True, text=True, check=True).stdout
    assert out.strip() == pathlib.Path("results/theory/ps331_su6.txt").read_text().strip()


def test_sim_t331_b_values_match_production():
    """The sim's Part T16 hardcodes b_X; its b_C, b_L come from the field count: all three equal Part R's gauge_b_331."""
    import sys
    sys.path.insert(0, ROOT_DIR) if "ROOT_DIR" in globals() else sys.path.insert(0, ".")
    import production_v2_2 as P
    b = P.gauge_b_331(-1)
    from fractions import Fraction as Fr
    assert (b["SU3C"], b["SU3L"], b["X"]) == (Fr(-5), Fr(-13, 2), Fr(26, 3))


def test_su5_24f_expected_output():
    import subprocess, sys, pathlib
    out = subprocess.run([sys.executable, "theory/su5_24f.py"], capture_output=True, text=True, check=True).stdout
    assert out.strip() == pathlib.Path("results/theory/su5_24f.txt").read_text().strip()


def test_split_susy_expected_output():
    import subprocess, sys, pathlib
    out = subprocess.run([sys.executable, "theory/split_susy.py"], capture_output=True, text=True, check=True).stdout
    assert out.strip() == pathlib.Path("results/theory/split_susy.txt").read_text().strip()


def test_split_susy_checks_expected_output():
    """Needs the flavour stage and the dimension-five proton decay (about four minutes): STUR_THEORY=1."""
    import os, subprocess, sys, pathlib
    import pytest
    if not os.environ.get("STUR_THEORY"):
        pytest.skip("set STUR_THEORY=1 (about four minutes)")
    out = subprocess.run([sys.executable, "theory/split_susy_checks.py"], capture_output=True, text=True, check=True).stdout
    assert out.strip() == pathlib.Path("results/theory/split_susy_checks.txt").read_text().strip()



def test_split_susy_betas_match_the_general_formula():
    """The closed-form split-SUSY betas in theory/split_susy_resistance.py equal the Machacek-Vaughn derivation."""
    import subprocess, sys
    import pytest
    pytest.importorskip("numpy")
    subprocess.run([sys.executable, os.path.join(ROOT, "tools", "review_split_susy_betas.py")], check=True, cwd=ROOT)


def test_split_susy_resistance_expected_output():
    """R applied to split SUSY (the gluino mass, as a function of M_HC), about thirty-five minutes: STUR_THEORY=1."""
    import subprocess, sys, pathlib
    import pytest
    text = _read(os.path.join(ROOT, "results", "theory", "split_susy_resistance.txt"))
    assert "AT M_HC = M_GUT: M_g" in text and "M_g as a function of k" in text
    if not os.environ.get("STUR_THEORY"):
        pytest.skip("set STUR_THEORY=1 (about thirty-five minutes)")
    out = subprocess.run([sys.executable, "theory/split_susy_resistance.py"], capture_output=True, text=True, check=True).stdout
    assert out.strip() == pathlib.Path("results/theory/split_susy_resistance.txt").read_text().strip()


def test_counting_engine_expected_output():
    """The counting engine's committed output: its self-check passes, and with SUSY and R it finds exactly one spectrum,
    the gluino mass theory/split_susy_resistance.py predicts. The full run (about nine minutes) needs STUR_THEORY=1."""
    import subprocess, sys, pathlib
    import pytest
    text = _read(os.path.join(ROOT, "results", "theory", "counting_engine.txt"))
    assert "check: " in text and ": PASS" in text
    assert "RESULT (SUSY with R): 1 spectra pass:" in text
    eng = float(re.search(r"gluino-like octet at ([0-9.]+) TeV, M_S", text).group(1))
    ssr = float(re.search(r"AT M_HC = M_GUT: M_g = ([0-9.]+) \+-", _read(os.path.join(ROOT, "results", "theory", "split_susy_resistance.txt"))).group(1))
    assert abs(eng - ssr) <= 0.01, (eng, ssr)
    if not os.environ.get("STUR_THEORY"):
        pytest.skip("set STUR_THEORY=1 (about nine minutes)")
    out = subprocess.run([sys.executable, "theory/counting_engine.py"], capture_output=True, text=True, check=True).stdout
    assert out.strip() == pathlib.Path("results/theory/counting_engine.txt").read_text().strip()


def test_site_quotes_the_counting_engine():
    """index.html's #gluino card: its split-SUSY numbers are data-sim spans (tests/test_docs.py checks them against the
    split sim's output); the counting engine's are quoted in prose and checked here."""
    html = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "map.html")))
    sec = html[html.index('id="gluino"'):html.index("<footer>")]
    eng = _read(os.path.join(ROOT, "results", "theory", "counting_engine.txt"))
    assert re.search(r"from 13 \(", sec) and "from 13 (each choice" in eng
    n_listed = len(re.findall(r"^  \[[+-][01]\] ", eng.split("with SUSY completing")[0], re.M))
    assert f"{n_listed} sets are solved" in sec, n_listed
    assert "RESULT: 0 of the solved" in eng and "RESULT (SUSY with R): 1 spectra pass" in eng
    assert "12 spectra" in eng and "12 spectra, one survivor" in sec
    g = re.search(r"gluino-like octet at ([0-9.]+) TeV, M_S", eng).group(1)
    assert f"with a gluino at {g} TeV" in sec


def test_theory_script_and_split_sim_agree():
    """Two implementations of R in split SUSY: theory/split_susy_resistance.py (the theory scripts' unification) and the
    split sim (the SO(10) sim's routines). Their gluino, its errors and the band agree to the printed digits."""
    ssr = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "split_susy_resistance.txt")))
    sim = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "split", "split_susy_resistance.txt")))
    a = re.search(r"AT M_HC = M_GUT: M_g = ([0-9.]+) \+- ([0-9.]+) \(inputs, dark-matter mass\) \+- ([0-9.]+) \(theory\) TeV", ssr)
    b = re.search(r"M_g = ([0-9.]+) \+- ([0-9.]+) \(inputs, dark-matter mass\) \+- ([0-9.]+) \(theory\) TeV", sim)
    for x, y in zip(a.groups(), b.groups()):
        assert abs(float(x) - float(y)) <= 0.02, (a.groups(), b.groups())
    fa = re.search(r"FINAL: the lightest gluino, ([0-9.]+) TeV.*?up to ([0-9.]+) TeV.*?Higgsino dark matter at (\d+) GeV", ssr)
    fb = re.search(r"gluino lies between ([0-9.]+) and ([0-9.]+) TeV.*?Higgsino dark matter at (\d+) GeV", sim)
    assert fa.groups() == fb.groups(), (fa.groups(), fb.groups())




def test_singlet_expected_output():
    """One singlet at the B-L scale (theory/ps15_singlet.py): its self-checks pass, no domain-wall-free completion meets
    every condition, and the roadmap quotes its counts. The full run (about forty minutes) needs STUR_THEORY=1."""
    import pytest
    out = os.path.join(ROOT, "results", "theory", "ps15_singlet.txt")
    text = _read(out)
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2), text[-300:]
    assert "[FAIL]" not in text
    flat = re.sub(r"\s+", " ", text)
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    good = re.search(r"Points that meet all four at rho = 1: (\d+) of (\d+)", flat)
    edge = re.search(r"Sets with rho_need <= rho_max, the proton above Super-K and M_I < mu_0: (\d+) of (\d+)", flat)
    top = re.search(r"(\d+) of \d+ sets lose two-loop unification as soon as the quarks are below M_GUT", flat)
    ones = re.search(r"N_DW = 1 after SO\(10\)'s centre: (\d+) sets", flat)
    assert good.group(1) == "0" and edge.group(1) == "0", (good.group(0), edge.group(0))
    for quoted in (f"{ones.group(1)} sets", f"0 of {good.group(2)}", f"{top.group(1)} of {edge.group(2)}"):
        assert quoted in road, quoted
    if not os.environ.get("STUR_THEORY"):
        pytest.skip("set STUR_THEORY=1 (about forty minutes)")
    run = subprocess.run([sys.executable, os.path.join(ROOT, "theory", "ps15_singlet.py")], capture_output=True, text=True,
                         check=True)
    strip = lambda t: re.sub(r"Elapsed: .*", "", t).strip()
    assert strip(run.stdout) == strip(text)


def test_mi_boundary_expected_output():
    """Boundary principles for PS+15's M_I (theory/ps15_mi_boundary.py): its self-checks pass, and the roadmap quotes
    its earliest vacuum edge and the criticality bound. Full run (about three minutes): STUR_THEORY=1."""
    import pytest
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_mi_boundary.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2), text[-300:]
    assert "[FAIL]" not in text
    flat = re.sub(r"\s+", " ", text)
    edge = re.search(r"the earliest at ([0-9.e+]+) GeV", flat).group(1)
    bound = re.search(r"criticality predicts m_h <= ([0-9.]+) GeV", flat).group(1)
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    edge_road = f"{float(edge):.1e}".replace("+", "")
    assert edge_road in road and f"{bound} GeV" in road, (edge_road, bound)
    if not os.environ.get("STUR_THEORY"):
        pytest.skip("set STUR_THEORY=1 (about three minutes)")
    run = subprocess.run([sys.executable, os.path.join(ROOT, "theory", "ps15_mi_boundary.py")], capture_output=True, text=True,
                         check=True)
    strip = lambda t: re.sub(r"Elapsed: .*", "", t).strip()
    assert strip(run.stdout) == strip(text)


def test_idm_two_loop_expected_output():
    """The inert doublet at two loops (theory/ps15_idm_two_loop.py, betas from theory/general_rge.py): every self-check
    passes (the SM's quoted two-loop coefficients reproduced exactly among them), and the roadmap quotes the two-loop
    criticality bound. Full run (about seven minutes): STUR_THEORY=1."""
    import pytest
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_idm_two_loop.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2), text[-300:]
    assert "[FAIL]" not in text
    flat = re.sub(r"\s+", " ", text)
    bound = re.search(r"criticality at M_I \(P1\) predicts m_h <= ([0-9.]+) GeV", flat).group(1)
    move = re.search(r"move the smallest lambda_1\(M_I\) by ([+-][0-9.]+)", flat).group(1)
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert f"{bound} GeV" in road and move in road, (bound, move)
    if not os.environ.get("STUR_THEORY"):
        pytest.skip("set STUR_THEORY=1 (about seven minutes)")
    run = subprocess.run([sys.executable, os.path.join(ROOT, "theory", "ps15_idm_two_loop.py")], capture_output=True,
                         text=True, check=True)
    strip = lambda t: re.sub(r"Elapsed: .*", "", t).strip()
    assert strip(run.stdout) == strip(text)


def test_new_theory_outputs_pass_their_checks():
    """The top-mass prediction, the top-mass interpretation rerun, the threshold selection, the multiple-point principle
    and the ledger: each expected output passes its own self-checks."""
    for name in ("ps15_top_mass", "ps15_threshold_selection", "ps15_mpp", "ps15_ledger", "ps15_vacuum_spectrum",
                 "ps15_planck_running", "ps15_one_loop_masses",
                 "ps15_portal_loops", "so10_full_beta", "ps15_full_planck", "ps15_planck_corner",
                 "so10_full_beta2", "ps15_planck_two_loop",
                 "ps15_strong_scale", "ps15_reduced_planck", "split_gaugino_unification", "split_triplet_hypothesis", "ps15_lambda3"):
        text = _read(os.path.join(ROOT, "results", "theory", f"{name}.txt"))
        m = re.search(r"(\d+)/(\d+) checks pass", text)
        assert m and m.group(1) == m.group(2) and "[FAIL]" not in text, name
    text = _read(os.path.join(ROOT, "results", "theory", "resistance_mt_interpretation.txt"))
    assert "the sim's self-checks FAIL" not in text and "survivors" in text


def test_roadmap_quotes_the_full_planck_sample():
    """The whole-potential Planck sample: the ROADMAP quotes its viable count, M_I and proton medians."""
    text = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "ps15_full_planck.txt")))
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    m = re.search(r"one loop, all (\d+) ([0-9.e+]+), ([0-9.e+]+), ([0-9.e+]+) ([0-9.e+]+), ([0-9.e+]+), ([0-9.e+]+) +(\d+) %", text)
    n, mi_lo, mi_med, mi_hi, t_lo, t_med, t_hi, sk = m.groups()
    pairs = re.search(r"Over all shells, (\d+) survivor", text).group(1)
    assert f"{n} of {pairs} tested pairs are viable at one loop" in road
    for x in (mi_lo, mi_med, mi_hi, t_lo, t_med, t_hi):
        assert x.replace("e+", "e") in road, x
    assert sk == "0" and "none above Super-K" in road


def test_roadmap_quotes_the_planck_corner():
    """The Planck-consistent corner: the ROADMAP quotes its count above Super-K and the corner's proton band, M_I, M_t."""
    text = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "ps15_planck_corner.txt")))
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    nv, nh, sets = re.search(r"shell all (\d+) (\d+) \( ?[0-9.]+\) +\d+, +(\d+)", text).groups()
    assert f"{nh} of {nv} viable points ({sets} quartic sets)" in road
    c = re.search(r"The corner \(shell prior; .*?tau_p ([0-9.e+]+), ([0-9.e+]+), ([0-9.e+]+) yr .*?M_I ([0-9.e+]+), "
                  r"[0-9.e+]+, ([0-9.e+]+) GeV .*?R's M_t ([0-9.]+), [0-9.]+, ([0-9.]+) GeV", text).groups()
    def short(x):
        return x.replace("e+", "e")
    assert f"tau_p {short(c[0])} / {short(c[1])} / {short(c[2])} yr" in road
    assert f"M_I {short(c[3])}-{short(c[4])}" in road and f"R's M_t {c[5]}-{c[6]} GeV" in road
    assert "at one loop a Planck-consistent PS+15 is not excluded" in road


def test_roadmap_quotes_the_two_loop_potential():
    """The whole potential at two loops: the ROADMAP quotes b2, g at M_P, where the quartics turn strong and the counts."""
    beta2 = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "so10_full_beta2.txt")))
    text = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "ps15_planck_two_loop.txt")))
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    b2 = re.search(r"g\^5 \(\+([0-9.]+)\)", beta2).group(1)
    assert f"b2 = +{round(float(b2))}" in road
    g1, g2 = re.search(r"g at M_P ([0-9.]+) at one loop, ([0-9.]+) at two", text).groups()
    assert f"g grows to {g2} at M_P ({g1} at one loop)" in road
    rows = re.findall(r" 0\.00\d (\d+) (\d+) (\d+) \d+ ", text)
    assert f"{sum(int(r[0]) for r in rows)} bounded draws reaches M_P at two loops ({sum(int(r[1]) for r in rows)} at one" in road
    assert sum(int(r[2]) for r in rows) == 0
    one = re.search(r"one loop ([0-9.e+]+) \(\d+\)", text).group(1)
    two = re.search(r"two loops ([0-9.e+]+) \(\d+\) ([0-9.e+]+) \(\d+\)", text).groups()
    nop2 = re.search(r"without the g\^2 c\^2 terms ([0-9.e+]+) \(\d+\) ([0-9.e+]+)", text).group(2)
    short = lambda x: x.replace("e+", "e")  # noqa: E731
    assert f"passes 0.3 at {short(one)} GeV" in road and f"passes 1 at {short(two[1])} GeV" in road
    assert f"({short(nop2)} without them)" in road


def test_roadmap_quotes_the_strong_scale_and_reduced_planck():
    """Where the GUT scalars turn strong, and the reduced-Planck cutoff at one and two loops: the ROADMAP's numbers."""
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    st = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "ps15_strong_scale.txt")))
    one = re.search(r" one loop ([0-9.e+]+) ([0-9.e+]+) ([0-9.e+]+) ", st).groups()
    two = re.search(r" two loops ([0-9.e+]+) ([0-9.e+]+) ([0-9.e+]+) ", st).groups()
    short = lambda x: x.replace("e+", "e")  # noqa: E731
    assert f"|c| = 1 at {short(one[1])} GeV at one loop and {short(two[1])} GeV at two" in road
    assert f"the pole itself at {short(one[2])} and {short(two[2])}" in road
    rp = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "ps15_reduced_planck.txt")))
    n1, h1, t = re.search(r"one loop: (\d+) viable .*?; (\d+) above Super-K \(\d+ sets\): tau_p ([0-9.e+]+, [0-9.e+]+, [0-9.e+]+) yr", rp).groups()
    assert f"{h1} of {n1} viable points above Super-K" in road
    assert "tau_p " + " / ".join(short(x) for x in t.split(", ")) + " yr" in road
    assert re.search(r"two loops: 0 viable", rp)
    rows = re.findall(r" (0\.0\d+) (\d+) (\d+) (\d+) (\d+) ", rp)
    assert f"{rows[0][3]} of the {rows[0][1]} bounded draws at |c| <= 2e-3 reach" in road
    assert all(r[3] == "0" for r in rows[1:])


def test_roadmap_quotes_the_gaugino_principle():
    """One gaugino mass at M_GUT on T17's curve: the ROADMAP quotes the crossing, its band and the LZ verdicts."""
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    t = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "split_gaugino_unification.txt")))
    short = lambda v: v.replace("e+0", "e").replace("e+", "e")  # noqa: E731
    w, g, ms, mg, tau = re.search(r"cross at M_W = ([0-9.e+]+) GeV, M_g = ([0-9.e+]+) GeV .*?M_S = ([0-9.e+]+) GeV,"
                                  r" M_GUT = ([0-9.e+]+) GeV, .*?tau_p\(e\+ pi0\) = ([0-9.e+]+) yr", t).groups()
    band = re.search(r"M_W ([0-9.e+]+)-([0-9.e+]+) GeV, M_g ([0-9.e+]+)-([0-9.e+]+) GeV, tau_p ([0-9.e+]+)-([0-9.e+]+) yr", t).groups()
    bino = re.search(r"the bino at ([0-9.e+]+) GeV", t).group(1)
    assert (f"wino {short(w)} GeV ({short(band[0])}-{short(band[1])}), gluino {short(g)} GeV ({short(band[2])}-{short(band[3])}),"
            f" bino {short(bino)} GeV, M_S {short(ms)} GeV, M_GUT {short(mg)} GeV, tau_p(e+ pi0) {short(tau)} yr"
            f" ({short(band[4])}-{short(band[5])})") in road
    s_pos, frac = re.search(r"mu > 0 .*?sigma_SI = ([0-9.e+-]+) cm\^2 against LZ 2024's [0-9.e+-]+: excluded \(([0-9.]+) of", t).groups()
    assert f"sigma_SI {s_pos} cm^2, {frac} times LZ 2024's limit: excluded" in road
    assert re.search(r"mu < 0 .*?: allowed", t) and "Anomaly mediation: no crossing" in t


def test_roadmap_quotes_the_triplet_window():
    """Hypothesis H_T for the colour triplet: the ROADMAP quotes the window of k and the crossing at k = 3."""
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    t = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "split_triplet_hypothesis.txt")))
    k_min, k_max = re.search(r"lightest for k >= ([0-9.]+);.*? for k <= ([0-9.]+)\.", t).groups()
    lean = re.search(r"d ln M_W / d ln k = ([0-9.]+)", t).group(1)
    w3, tau3 = re.search(r"3\.000 +([0-9.e+]+) +[0-9.e+]+ +[0-9.e+]+ +[0-9.e+]+ +([0-9.e+]+)", t).groups()
    assert f"{k_min} <= M_HC / M_GUT <= {k_max}" in road and f"M_W as k^{lean}" in road
    assert f"wino {w3.replace('e+0', 'e')} GeV and tau_p {tau3.replace('e+', 'e')} yr" in road


def test_roadmap_quotes_the_lambda3_terms():
    """The lambda^3 terms: the ROADMAP quotes their ratio to one loop, the equality point and the shifted |c| = 1 scale."""
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    t = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "ps15_lambda3.txt")))
    rho = re.findall(r"max \|c\| = ([0-9.]+): at [0-9.e+]+ GeV; lambda\^3 against the whole one-loop beta on the field points: ([0-9.]+)", t)
    assert f"is {rho[0][1]} at max |c| = 0.1, {rho[1][1]} at 0.3 and {rho[2][1]} at 1" in road
    lev, mu = re.search(r"equals the whole one-loop beta at max \|c\| = ([0-9.]+) .*?reached at ([0-9.e+]+) GeV", t).groups()
    assert f"max |c| = {lev}, reached at {mu.replace('e+', 'e')} GeV" in road
    base = re.search(r"without lambda\^3: +[0-9.e+]+, ([0-9.e+]+),", t).group(1)
    near, pole = re.search(r"nearest reference\): [0-9.e+]+, ([0-9.e+]+), ([0-9.e+]+) +\[", t).groups()
    lo, hi = re.search(r"1 sigma of T: [0-9.e+-]+, ([0-9.e+]+)-([0-9.e+]+),", t).groups()
    sh = lambda v: v.replace("e+", "e")  # noqa: E731
    assert (f"pass |c| = 1 at {sh(near)} GeV (1 sigma of the estimate {sh(lo)}-{sh(hi)}; {sh(base)} without) and the pole stays"
            f" at {sh(pole)} GeV") in road
    assert "the roadmap is closed" in road


def test_ledger_reproduces_from_the_expected_outputs():
    """The ledger only reads expected outputs, so it runs in a second and must equal its own expected output."""
    run = subprocess.run([sys.executable, os.path.join(ROOT, "theory", "ps15_ledger.py")], capture_output=True, text=True,
                         check=True)
    assert run.stdout.strip() == _read(os.path.join(ROOT, "results", "theory", "ps15_ledger.txt")).strip()


def test_roadmap_quotes_the_top_mass_prediction():
    text = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "results", "theory", "ps15_top_mass.txt")))
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    mt = re.search(r"LEDGER: M_t = ([0-9.]+) \+/- ([0-9.]+) \(inputs\) \+/- ([0-9.]+) \(theory\)", text).groups()
    assert f"M_t = {mt[0]} +/- {mt[1]} (inputs) +/- {mt[2]} (theory) GeV" in road, mt


def test_edge_principle_output():
    """theory/edge_principle.py (registered before computing): its committed output passes its checks, and the verdicts
    follow the registered rules from the printed pulls."""
    text = _read(os.path.join(ROOT, "results", "theory", "edge_principle.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    e = re.search(r"E  stability edge:  pull \+?(-?[0-9.]+) sigma \(inputs\), \+?(-?[0-9.]+) sigma \(with theory\): (\w+)",
                  text)
    assert e and (e.group(3) == "excluded") == (abs(float(e.group(2))) >= 3)
    stab, inst = (float(v) for v in re.findall(r"edge\s+\(.*?\): M_t = ([0-9.]+) GeV", text))
    assert stab < 172.57 < inst


def test_soft_edge_output():
    """theory/soft_edge.py (registered before computing): checks pass; the verdict follows the registered band rule."""
    text = _read(os.path.join(ROOT, "results", "theory", "soft_edge.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    lo, hi, meas, verdict = re.search(r"survival band, widened by .*?: ([0-9.]+) to ([0-9.]+) GeV; measured ([0-9.]+):"
                                      r" (\w+)", text).groups()
    assert (verdict == "survives") == (float(lo) <= float(meas) <= float(hi))


def test_edge_gluino_output():
    """theory/edge_gluino.py (registered before computing): checks pass; G2 and G3 follow their registered rules from
    the printed numbers."""
    text = _read(os.path.join(ROOT, "results", "theory", "edge_gluino.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    lo, hi = (float(v) for v in re.search(r"c tau = ([0-9.e+-]+) to ([0-9.e+-]+) m", text).groups())
    holds = re.search(r"registered prediction \(detector-stable for every N\): (\w+)", text).group(1)
    assert (holds == "holds") == (min(lo, hi) >= 10)
    pull, verdict = re.search(r"pull above the limit ([+-][0-9.]+) sigma; probability below the limit [0-9.]+: ([\w ]+)",
                              text).groups()
    assert (verdict == "excluded") == (float(pull) < -3)


def test_double_edge_output():
    """theory/double_edge.py (registered before computing): checks pass; the registered verdict follows from the printed
    slopes (one sign over the searched range, which contains the measured top)."""
    text = _read(os.path.join(ROOT, "results", "theory", "double_edge.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    slopes = [float(v) for v in re.findall(r"and there beta_lambda = ([+-][0-9.e+-]+)", text)]
    assert len(slopes) == 3 and (all(b < 0 for b in slopes) or all(b > 0 for b in slopes))
    assert "DD excluded" in text


def test_gravity_top_output():
    """theory/gravity_top.py (registered before computing): checks pass; each verdict follows from its printed pull."""
    text = _read(os.path.join(ROOT, "results", "theory", "gravity_top.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    pt, ph = (float(v) for v in re.findall(r"measured \w+ = [0-9.]+ \+/- [0-9.]+: pull ([+-][0-9.]+) sigma", text))
    top, higgs = re.search(r"top: (\w+); Higgs: (\w+);", text).groups()
    assert (top == "survives") == (abs(pt) < 3) and (higgs == "survives") == (abs(ph) < 3)


def test_gravity_needs_output():
    """theory/gravity_needs.py (registered before computing): checks pass; Q2's verdict follows the sign of c_b."""
    text = _read(os.path.join(ROOT, "results", "theory", "gravity_needs.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    cb = float(re.search(r"c_b = ([+-][0-9.e+-]+)", text).group(1))
    assert ("bottom allowed" in text) == (cb < 0)


def test_asg_gravity_output():
    """theory/asg_gravity.py: reproduces the published fixed points and exponents (every check passes)."""
    text = _read(os.path.join(ROOT, "results", "theory", "asg_gravity.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and int(m.group(1)) >= 9 and "[FAIL]" not in text


def test_asg_prediction_output():
    """theory/asg_prediction.py (registered before computing): checks pass; every top pull printed obeys the 3-sigma
    rule and the overall verdict counts the survivors."""
    text = _read(os.path.join(ROOT, "results", "theory", "asg_prediction.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    for pull, verdict in re.findall(r"\(pull ([+-][0-9.]+)\).*?: (survives|excluded)", text):
        if abs(float(pull)) >= 3:
            assert verdict == "excluded"
    n = int(re.search(r"\((\d+) of 4 fixed points survive\)", text).group(1))
    assert ("): fails (" in text) == (n == 0)


def test_helix_chirality_output():
    """theory/helix_chirality.py: checks pass; the circle is never chiral, the reflection gives one chiral mode, and
    every flux sector's counts add up to M."""
    text = _read(os.path.join(ROOT, "results", "theory", "helix_chirality.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    for left, right in re.findall(r"massless: (\d+) left, (\d+) right", text):
        assert left == right
    assert all(r == "0" for r in re.findall(r"right-handed: (\d+)", text))
    for flux, counts in re.findall(r"M = +(\d+): ((?:\d+ at \d+ deg ?)+)", text):
        assert sum(int(n) for n in re.findall(r"(\d+) at", counts)) == int(flux)


def test_asg_content_output():
    """theory/asg_content.py (registered before computing): checks pass; every verdict follows its rule (a content
    with a fixed point where G f_y < 0 is 'quarks possible')."""
    text = _read(os.path.join(ROOT, "results", "theory", "asg_content.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    for line in re.findall(r"^  \S.*(?:1L|full)  .*-> .*$", text, re.M):
        gfys = [float(x) for x in re.findall(r"; ([+-][0-9.]+)\)", line)]
        if not gfys:
            assert line.endswith("no fixed point")
        else:
            assert line.endswith("quarks possible") == any(x < 0 for x in gfys)


def test_asg_fermions_output():
    """theory/asg_fermions.py (registered before computing): checks pass; H-F1's verdict follows the 3-sigma rule and
    every H-F3 verdict follows its pulls."""
    text = _read(os.path.join(ROOT, "results", "theory", "asg_fermions.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    pull, verdict = re.search(r"pull = ([+-][0-9.]+) -> H-F1 (SURVIVES|EXCLUDED)", text).groups()
    assert (verdict == "SURVIVES") == (abs(float(pull)) < 3)
    for pt, ph, v in re.findall(r"\(pull ([+-][0-9.]+)\), m_h = [0-9.]+ \(pull ([+-][0-9.]+) .*-> (SURVIVES|EXCLUDED)", text):
        assert (v == "SURVIVES") == (abs(float(pt)) < 3 and abs(float(ph)) < 3)


def test_asg_closest_output():
    """theory/asg_closest.py (registered before computing): checks pass and H-C1's verdict follows chi^2 < 11.83."""
    text = _read(os.path.join(ROOT, "results", "theory", "asg_closest.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    chi2, verdict = re.search(r"chi\^2 = ([0-9.]+) for 2 degrees of freedom.*-> (SURVIVES|EXCLUDED)", text).groups()
    assert (verdict == "SURVIVES") == (float(chi2) < 11.83)


def test_fR_gravity_output():
    """theory/fR_gravity.py: the f(R)-with-matter engine reproduces Alkofer-Saueressig's tables."""
    text = _read(os.path.join(ROOT, "results", "theory", "fR_gravity.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text


def test_asg_fR_output():
    """theory/asg_fR.py (registered before computing): checks pass; each verdict follows its R1-R3 lines and the
    headline follows the two named cases."""
    text = _read(os.path.join(ROOT, "results", "theory", "asg_fR.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    blocks = re.split(r"\n\n(?=\S.*\(N_S, N_D, N_V\))", text.split("SUMMARY")[0])[1:]
    for b in blocks:
        conv = re.findall(r"-> (CONVERGES|does not converge)", b)
        v = re.search(r"VERDICT: (Type I \w+); (Type II .*)", b).groups()
        assert (v[0] == "Type I stable") == (conv[0] == "CONVERGES")
        assert v[1].startswith("Type II stable") == ("CONVERGES" in conv[1:])
    unstable = all(re.search(name + r" +Type I \w+ +Type II unstable", text) for name in ("the closest case", "the extra fermions"))
    assert ("both Type II unstable" in text) == bool(unstable)


def test_yukawa_gravity_output():
    """theory/yukawa_gravity.py: the diagram engine reproduces Eichhorn-Held 1705.02342 at every comparison point."""
    text = _read(os.path.join(ROOT, "results", "theory", "yukawa_gravity.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text


def test_asg_yukawa_fR_output():
    """theory/asg_yukawa_fR.py (registered before computing): checks pass; H-Y1 follows the sign of G f_y; H-Y2
    follows its sign-and-1% rule; H-Y3 labels follow each sign; H-Y4 follows the sign of G f_lambda."""
    text = _read(os.path.join(ROOT, "results", "theory", "asg_yukawa_fR.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    fy = float(re.search(r"H-Y1: SM, N = 8, scheme A: G f_y = ([+-][0-9.]+)", text).group(1))
    assert ("drives the top massless" in text) == (fy > 0)
    rows = re.findall(r"^  SM +(\d) +([ABC]) .* ([+-][0-9.]+) +[+-][0-9.]+$", text, re.M)
    signs = {float(v) > 0 for n, s, v in rows if int(n) >= 2}
    vals = {(int(n), s): float(v) for n, s, v in rows}
    chg = abs(vals[(8, "A")] / vals[(6, "A")] - 1)
    robust = len(signs) == 1 and chg < 0.01
    assert ("-> ROBUST" in text) == robust
    for name, v, lab in re.findall(r"([\w +()]+?): G f_y = ([+-][0-9.]+) \((\w+)\)", text.split("H-Y3:")[1].split("\n")[0]):
        assert (lab == "massless") == (float(v) > 0)
    fl = float(re.search(r"G f_lambda = 2 eta_phi = ([+-][0-9.]+)", text).group(1))
    assert ("lambda irrelevant" in text) == (fl > 0)


def test_induced_gravity_output():
    """theory/induced_gravity.py (registered before computing): checks pass; IG1 passes exactly the contents with
    N_W = 4 N_V; IG2 follows the signs of S in both gauges; m_t,max lies below the measured top iff S > 0."""
    text = _read(os.path.join(ROOT, "results", "theory", "induced_gravity.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    for name, ns, nw, nv, verdict in re.findall(r"^  (\S.*?) +(\d+) +(\d+) +(\d+) +-?\d+ +-?\d+ +xi_req .*-> (\w+ IG1)", text, re.M):
        assert (verdict == "PASSES IG1") == (int(nw) == 4 * int(nv)), name
    s = [float(x) for x in re.findall(r"vector weight -[34]: +S = ([+-][0-9.]+) GeV", text)]
    mts = re.findall(r"m_t,max = ([0-9.]+) GeV vs measured ([0-9.]+)", text)
    assert len(s) == 2 and len(mts) == 2
    for sv, (mx, meas) in zip(s, mts):
        assert (sv > 0) == (float(mx) < float(meas))
    if all(x > 0 for x in s):
        assert "stiffness is repulsive (antigravity)" in text
    elif all(x < 0 for x in s):
        assert "stiffness is attractive" in text


def test_induced_gravity_beyond_output():
    """theory/induced_gravity_beyond.py (registered before computing): checks pass; B1 withdraws IG2 iff the two
    coefficients agree; B4's summary follows its rows."""
    text = _read(os.path.join(ROOT, "results", "theory", "induced_gravity_beyond.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    pairs = re.findall(r"S/v\^2 = ([+-][0-9.]+) +16 pi\^2 gamma_H = ([+-][0-9.]+)", text)
    assert len(pairs) == 2
    assert ("IG2 (its sign verdict and m_t,max) is WITHDRAWN" in text) == all(abs(float(a) - float(b)) < 1e-9 for a, b in pairs)
    passing = re.findall(r"^  (\S.*?) +sum n = +\+?0 passes", text, re.M)
    line = re.search(r"B4: passing the vacuum-energy kappa\^4 condition: (.*?);", text).group(1)
    assert line == (", ".join(passing) if passing else "none")


def test_theory_sweep_output():
    """theory/theory_sweep.py (registered before computing): checks pass; every verdict follows its rule (p >= 0.0027
    for two conditions, |pull| < 3 for one); the survivors line lists exactly the theories marked SURVIVES."""
    text = _read(os.path.join(ROOT, "results", "theory", "theory_sweep.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    for p, v in re.findall(r"^  \w+ +[0-9.]+ +[0-9.]+ .* ([0-9.e+-]+)  (SURVIVES|EXCLUDED)$", text, re.M):
        assert (v == "SURVIVES") == (float(p) >= 0.0027)
    for pull, v in re.findall(r"pull ([+-][0-9.]+) -> (SURVIVES|EXCLUDED)", text):
        assert (v == "SURVIVES") == (abs(float(pull)) < 3)
    wash = text.split("THE WASH")[1].split("SURVIVORS")[0]
    surv = re.findall(r"^  (\S+) +p = .* SURVIVES$", wash, re.M)
    line = re.search(r"SURVIVORS: (.*)", text).group(1)
    assert line == (", ".join(surv) if surv else "none")


def test_ps15_scored_output():
    """theory/ps15_scored.py (registered before computing): checks pass; one-condition verdicts follow |pull| < 3,
    MPP at M_I follows p >= 0.0027, the look-elsewhere label follows its rule, and the survivors line lists exactly
    the rows marked SURVIVES."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_scored.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    for pull, v in re.findall(r"pull ([+-][0-9.]+) -> (SURVIVES|EXCLUDED)", text):
        assert (v == "SURVIVES") == (abs(float(pull)) < 3)
    p, v = re.search(r"chi\^2 = [0-9.]+, p = ([0-9.e+-]+) -> (SURVIVES|EXCLUDED)", text).groups()
    assert (v == "SURVIVES") == (float(p) >= 0.0027)
    b7, lab = re.search(r"best of 7: ([0-9.]+) -> (SIGNIFICANT|NOT SIGNIFICANT)", text).groups()
    assert (lab == "SIGNIFICANT") == (float(b7) < 0.0027)
    wash = text.split("THE WASH")[1].split("SURVIVORS")[0]
    surv = re.findall(r"^  (\S+) +p = .* SURVIVES$", wash, re.M)
    assert re.search(r"SURVIVORS: (.*)", text).group(1) == (", ".join(surv) if surv else "none")


def test_ps15_direct_detection_output():
    """theory/ps15_direct_detection.py (registered before computing): checks pass; D2's verdict follows |pull| < 3;
    D1's label follows its count; the passing count is the strip minus every listed failure."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_direct_detection.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) and "[FAIL]" not in text
    pull, v = re.search(r"D2 .*pull ([+-][0-9.]+) -> (SURVIVES|EXCLUDED)", text).groups()
    assert (v == "SURVIVES") == (abs(float(pull)) < 3)
    n_dd, lab = re.search(r"also passes LZ: (HOLDS|FAILS) \((\d+) above LZ\)", text).groups()[::-1]
    assert (lab == "HOLDS") == (n_dd == "0")
    nums = [int(k) for k in re.search(r"(\d+) points: unbounded at the doublet's mass (\d+); unbounded or non-perturbative "
                                      r"before M_I (\d+); charged state not heavier (\d+); splitting >= M/x_f (\d+); above "
                                      r"LZ (\d+); passing every condition (\d+)", text).groups()]
    assert nums[0] == sum(nums[1:])


def test_family_symmetry_scan_result_and_roadmap():
    """The family-symmetry scan (theory/ps15_family_symmetry.py, about eleven hours in chunks): all checks pass, no class
    that relates the charged-fermion observables survives, and the roadmap quotes it."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_family_symmetry.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and m.group(1) == m.group(2) == "8"
    assert "[FAIL]" not in text
    assert "of the 222 that relate them, 0 survive" in text
    assert "0 of them with dof >= 1" in text
    assert "closest predictive class: 19.4 sigma" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "closest 19.4 sigma" in road


def test_modular_symmetry_scan_result_and_roadmap():
    """The modular A4/S4 scan (theory/ps15_modular_symmetry.py, about eight hours in chunks): recorded as run, with its
    failed recovery check (h) in the output, and the roadmap calls it inconclusive rather than an exclusion."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_modular_symmetry.txt"))
    m = re.search(r"(\d+)/(\d+) checks pass", text)
    assert m and (m.group(1), m.group(2)) == ("8", "9")
    fails = re.findall(r"\[FAIL\] \((\w)\)", text)
    assert fails == ["h"]
    assert "all: 896 classes, 862 viable (360 relate the charged-fermion observables)" in text
    assert "of the 360 that relate them, 0 survive" in text
    assert "38.6 sigma (r_c 12" in text
    assert "M3: 80 classes survive with the neutrinos; 0 of them with dof >= 1" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "closest 38.6 sigma" in road
    assert "The exclusion is therefore not established: inconclusive." in road


def test_coupling_box_result_and_roadmap():
    """The proton floor against the potential's coupling box (theory/ps15_coupling_box.py, about five minutes on four
    cores): recorded as run, box 1 equal to the inverse sim's output, and the roadmap's reading of it."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_coupling_box.txt"))
    assert "4/4 checks pass" in text and "[FAIL]" not in text
    assert "1            Super-K 172.27; Hyper-K 3 sigma 172.39; Hyper-K 90 % CL 172.42" in text
    assert "4 pi         Super-K 172.33; Hyper-K 3 sigma 172.46; Hyper-K 90 % CL 172.50" in text
    inv = _read(os.path.join(ROOT, "results", "inverse", "so10_ps15_inverse.txt"))
    assert "Super-K at M_t = 172.27 GeV" in inv and "Hyper-K 90 % CL at M_t = 172.42 GeV" in inv
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "The box is not the prediction's weak point" in road


def test_doublet_ceiling_result_and_roadmap():
    """The proton floor with the dark-matter doublet (theory/ps15_doublet_ceiling.py, about fifteen minutes): recorded as
    run, and the roadmap and README call the floor conditional."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_doublet_ceiling.txt"))
    assert "4/4 checks pass" in text and "[FAIL]" not in text
    assert "all points                        threshold 0           693: 66 / 25 / 93 / 372 / 137" in text
    assert "LZ's slice lambda_4 = -lambda_3   threshold 0            63: 16 / 6 / 11 / 19 / 11" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "So the proton floor is a conditional prediction" in road
    assert "The floor is conditional on the dark-matter doublet." in _read(os.path.join(ROOT, "README.md"))


def test_mi_matching_result_and_roadmap():
    """The one-loop matching at M_I (theory/ps15_mi_matching.py, about sixteen minutes): recorded as run, with the roadmap
    and README carrying the result."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_mi_matching.txt"))
    assert "6/6 checks pass" in text and "[FAIL]" not in text
    assert "w = 0.1: 60000 draws, 796 kept (1.3 %)" in text
    assert "all points  shift -Delta median, w = 0.1 all         (-0.0478)  693: 1 / 0 / 12 / 28 / 652" in text
    assert text.count("> 0 100 %") == 11              # every non-empty subset (w = 1 has none to M_GUT)
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] The one-loop matching at M_I (theory/ps15_mi_matching.py)." in road
    assert "Delta > 0 at every one of 2394 kept points" in road
    assert "**The threshold at M_I, computed.**" in _read(os.path.join(ROOT, "README.md"))


def test_vacuum_potential_result_and_roadmap():
    """The vacuum at one loop across M_I (theory/ps15_vacuum_potential.py, about fifty-five minutes): recorded as run,
    with the roadmap and README carrying the result."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_vacuum_potential.txt"))
    assert "5/5 checks pass" in text and "[FAIL]" not in text
    assert "w = 0.1: 30000 draws, 409 kept; 409 with a finite L_crit" in text
    assert "all points  shift -max(L_crit, 0) median, all        (-0.0000)  693: 66 / 25 / 93 / 372 / 137" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] The vacuum at one loop across M_I (theory/ps15_vacuum_potential.py)." in road
    assert "So the small-C/B condition above is withdrawn" in road
    assert "**The vacuum at one loop.**" in _read(os.path.join(ROOT, "README.md"))


def test_majorana_result_and_roadmap():
    """The Majorana coupling in PS+15 (theory/ps15_majorana.py, about an hour): recorded as run, with the roadmap and
    README carrying the result."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_majorana.txt"))
    assert "6/6 checks pass" in text and "[FAIL]" not in text
    assert "8.0000 f^3 over the lepton components" in text and "17.0000 f^3 over all of psi^c" in text
    assert "f_3,max(M_I), f <= sqrt(4 pi) up to M_GUT = 1.51e+16 GeV: 0.7504" in text
    assert "so f_3(M_I) >= 2.87; 3.8 times the ceiling" in text
    assert "region II fails for every lambda_tree 170" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] The right-handed neutrinos' Majorana coupling in PS+15 (theory/ps15_majorana.py)." in road
    assert "3.8 times the ceiling" in road
    assert "**The Majorana coupling above M_I.**" in _read(os.path.join(ROOT, "README.md"))


def test_capped_neutrinos_result_and_roadmap():
    """PS+15's neutrino fits with M_R,3 under the Majorana ceiling (theory/ps15_capped_neutrinos.py, about two hours):
    recorded as run, with the roadmap and README carrying the result."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_capped_neutrinos.txt"))
    assert "6/6 checks pass" in text and "[FAIL]" not in text
    assert "fits 62 (sim 62)" in text
    assert "C_phys = 6.096e+11 GeV = 10.77 M_I" in text and "C_vac  = 1.744e+11 GeV = 3.08 M_I" in text
    assert "RESULT: 1 fits under C_phys and 0 under C_vac" in text and "stays open" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] PS+15's neutrino fits with M_R,3 under the Majorana ceiling (theory/ps15_capped_neutrinos.py)." in road
    assert "the neutrino row stays open, now on firmer ground" in road
    assert "**The neutrino fits under the ceiling.**" in _read(os.path.join(ROOT, "README.md"))


def test_threshold_neutrinos_result_and_roadmap():
    """PS+15's GUT-scale thresholds and the neutrino row (theory/ps15_threshold_neutrinos.py, about two hours): recorded
    as run (5/6, check (b)'s miss explained in the roadmap), with the roadmap and README carrying the result."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_threshold_neutrinos.txt"))
    assert "5/6 checks pass" in text and text.count("[FAIL]") == 1 and "[FAIL] (b) full two-loop M_I" in text
    assert re.search(r"neutrinos, proton and vacuum \(band\) +42 of 381", text)
    assert re.search(r"neutrinos, proton and vacuum \(strict\) +0 of 381", text)
    assert "RESULT: no T15h potential keeps the neutrinos, the proton and the strict vacuum at once" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] PS+15's GUT-scale thresholds and the neutrino row (theory/ps15_threshold_neutrinos.py)." in road
    assert "Left as run, not re-toleranced. Two fixes after registration" in road
    assert "**The thresholds and the neutrinos.**" in _read(os.path.join(ROOT, "README.md"))


def test_threshold_neutrinos_fine_result_and_roadmap():
    """The thresholds and the neutrinos, refined (theory/ps15_threshold_neutrinos_fine.py, about three hours): every
    registered check passed, 41 of 381 with f_1, f_2 and none strict, with the roadmap and README carrying the result."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_threshold_neutrinos_fine.txt"))
    assert "6/6 checks pass" in text and "FAIL" not in text
    assert re.search(r"neutrinos, proton, vacuum \(band\) +42 of 381 \( 11.0 %\) +41 of 381", text)
    assert re.search(r"neutrinos, proton, vacuum \(strict\) +0 of 381 \(  0.0 %\) +0 of 381", text)
    assert "Part U's reading, traded at the vacuum's theory error, stands." in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] The thresholds and the neutrinos, refined (theory/ps15_threshold_neutrinos_fine.py)." in road
    assert "theory/ps15_threshold_neutrinos_fine.py" in _read(os.path.join(ROOT, "README.md"))

def test_neutrino_yukawas_result_and_roadmap():
    """PS+15's neutrino fits with their Yukawa matrices (theory/ps15_neutrino_yukawas.py, three one-hour runs): every
    registered check passed, the fine run's fits reproduced, with the roadmap and README carrying the result."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_neutrino_yukawas.txt"))
    assert "3/3 checks pass" in text and "FAIL" not in text
    assert "(k 2: 3 fits; k 2.5: 40 fits; k 3: 60 fits)" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] PS+15's neutrino fits with their Yukawa matrices (theory/ps15_neutrino_yukawas.py)" in road
    assert "theory/ps15_neutrino_yukawas.py" in _read(os.path.join(ROOT, "README.md"))


def test_vacuum_two_loop_result_and_roadmap():
    """PS+15's vacuum at M_I at two loops (theory/ps15_vacuum_two_loop.py, about four hours): recorded as run with four
    failed checks (e, f, g, h), its verdict line void, and the roadmap and README saying so; the ledger is unchanged."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_vacuum_two_loop.txt"))
    assert "5/9 checks pass" in text and text.count("[FAIL]") == 4
    for c in "efgh":
        assert f"[FAIL] ({c})" in text, c
    assert "region S holds for 41 of 41 potentials at two loops" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] PS+15's vacuum at M_I at two loops, with the right-handed neutrinos (theory/ps15_vacuum_two_loop.py" in road
    assert "its verdict line (\"PASSED at two loops\") is void and the neutrino row stays traded" in road
    assert "Left as run, not re-toleranced." in road
    readme = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "README.md")))
    assert "Its verdict line is therefore void, and the neutrino row stays traded." in readme


def test_vacuum_two_loop_ambiguity_result_and_roadmap():
    """The two-loop vacuum re-read with each draw's matching ambiguity (theory/ps15_vacuum_two_loop_ambiguity.py):
    recorded as run with two failed checks (a, e), every draw undecided, the row traded, and the docs saying so."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_vacuum_two_loop_ambiguity.txt"))
    assert "4/6 checks pass" in text and text.count("[FAIL]") == 2
    assert "[FAIL] (a)" in text and "[FAIL] (e)" in text
    assert "RESULT: the neutrino row is TRADED at two loops" in text
    assert text.count("every draw passes for 0 of 41 potentials; every draw fails for 0") == 3
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] PS+15's two-loop vacuum re-read with each draw's matching ambiguity" in road
    assert "every draw of every potential is undecided in all three readings" in road
    readme = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "README.md")))
    assert "so every draw is undecided: the neutrino row stays traded." in readme


def test_vacuum_matched_result_and_roadmap():
    """The two-loop vacuum with the light theory matched at one loop (theory/ps15_vacuum_matched.py): recorded as run
    with check (d) failed, every A2 draw undecided, the row traded, and the docs saying so."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_vacuum_matched.txt"))
    assert "6/7 checks pass" in text and text.count("[FAIL]") == 1 and "[FAIL] (d)" in text
    assert "RESULT: the neutrino row is TRADED at two loops with the one-loop matching" in text
    assert "undecided 1.00-1.00 (median 1.00)" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] PS+15's two-loop vacuum with the light theory matched at one loop" in road
    assert "RESULT: TRADED, unchanged" in road and "Left as run, not re-toleranced." in road
    readme = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "README.md")))
    assert "every draw stays undecided and the row stays traded" in readme


def test_vacuum_nu_direct_result_and_roadmap():
    """The two-loop vacuum with the neutrino sector solved per draw (theory/ps15_vacuum_nu_direct.py): recorded as run
    with checks (a) and (d) failed, the row traded, and the docs naming check (d) and the next step."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_vacuum_nu_direct.txt"))
    assert "3/5 checks pass" in text and text.count("[FAIL]") == 2
    assert "[FAIL] (a)" in text and "[FAIL] (d)" in text
    assert "RESULT: the neutrino row is TRADED at two loops with the neutrino sector solved per draw" in text
    assert "failing 0.50-0.92 (median 0.86)" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] PS+15's two-loop vacuum with the neutrino sector solved per draw" in road
    assert "left as run, not re-toleranced" in road and "Next: each potential at its own couplings" in road
    readme = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "README.md")))
    assert "for every potential most draws fail" in readme


def test_vacuum_nu_own_result_and_roadmap():
    """The two-loop vacuum with the neutrino sector at each potential's own couplings (theory/ps15_vacuum_nu_own.py):
    recorded as run, all checks passed, the row traded with no potential passing every draw, and the docs saying so."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_vacuum_nu_own.txt"))
    assert "3/3 checks pass" in text and "[FAIL]" not in text
    assert "potentials passing all 12 draws: 0; failing all 12: 11 of 29" in text
    assert "RESULT: the neutrino row is TRADED at two loops with the neutrino sector at each potential's own couplings" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] PS+15's two-loop vacuum with the neutrino sector at each potential's own couplings" in road
    assert "stopped once by a container restart" in road
    readme = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "README.md")))
    assert "no potential keeps the vacuum on more than one draw in twelve" in readme


def test_vacuum_nu_own25_result_and_roadmap():
    """The k = 2.5 potentials at their own couplings (theory/ps15_vacuum_nu_own25.py): recorded as run, all checks
    passed, the set traded with no potential passing or failing every draw, the restarts disclosed, the docs saying so."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_vacuum_nu_own25.txt"))
    assert "3/3 checks pass" in text and "[FAIL]" not in text
    assert "pairs solved: 2303 of at most 2484" in text
    assert "potentials passing all 12 draws: 0; failing all 12: 0 of 12" in text
    assert "RESULT: the neutrino row is TRADED at two loops with the neutrino sector at each potential's own couplings" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] PS+15's two-loop vacuum with the neutrino sector at own couplings for the 12 potentials at k = 2.5" in road
    assert "stopped twice by container restarts" in road
    readme = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "README.md")))
    assert "every k = 2.5 potential keeps the vacuum on 1 to 3 draws in twelve" in readme


def test_edge_weak_angle_result_and_roadmap():
    """sin^2 theta_W from R at PS+15's M_I (theory/ps15_edge_weak_angle.py): recorded as run, check (c) failed on the
    open upper band end and kept as failed, the fixes and restarts disclosed, and the docs saying so."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_edge_weak_angle.txt"))
    assert "4/5 checks pass" in text
    assert "[FAIL] (c) the direct band closes" in text
    assert "RESULT: sin^2 theta_W(M_Z) = 0.23108 +/- 0.01243 (linear carry)" in text
    assert "READING: CONSISTENT (|pull| < 3), NOT SHARPER than the measurement." in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] The weak mixing angle from R (theory/ps15_edge_weak_angle.py)." in road
    assert "Second fix, after intermediate values were seen (disclosed)" in road
    assert "check (c) FAILS on that open end" in road
    readme = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "README.md")))
    assert "0.23108 ± 0.0124, against 0.23129 ± 0.00004 measured (+0.02σ)" in readme


def test_dm_scan_result_and_roadmap():
    """Every minimal dark-matter candidate in the PS+15 chain (theory/dm_scan.py): recorded as run, the inert doublet
    the only survivor of 52 configurations, the two post-registration fixes disclosed, and the docs saying so."""
    text = _read(os.path.join(ROOT, "results", "theory", "dm_scan.txt"))
    assert "4/4 checks pass" in text and "[FAIL]" not in text
    assert "4 of 52 configurations survive U, P and H (4 robustly)" in text
    assert "RESULT: the inert scalar doublet as PS+15's dark matter is FORCED" in text
    for f_ in ("1", "0.5", "0.25", "0.1"):
        assert f"f = {f_:>4s}: 1 of 13: complex scalar (2, 1/2)" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] Which dark matter PS+15 can carry, every minimal candidate counted" in road
    assert "Two fixes after registration, before any output, disclosed" in road and "Post-hoc diagnostic" in road
    readme = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "README.md")))
    assert "4 of 52 survive, all of them the inert scalar doublet" in readme


def test_sigma_result_and_roadmap():
    """The light (15,2,2) at M_I (theory/ps15_sigma.py, about thirty-five minutes): recorded as run (5/6, check (c)'s
    miss explained in the roadmap), with the roadmap and README carrying the result."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_sigma.txt"))
    assert "5/6 checks pass" in text and text.count("[FAIL]") == 1 and "[FAIL] (c) linear limit" in text
    assert "rank 8 (T15d took 6)" in text
    assert text.count("(0 of the") == 6
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] The light (15,2,2) at M_I (theory/ps15_sigma.py)." in road
    assert "Left as run, not re-toleranced." in road
    assert "**The light (15,2,2).**" in _read(os.path.join(ROOT, "README.md"))



def test_pyrate_check_result_and_roadmap():
    """PS+15's RGEs against PyR@TE 3 (theory/ps15_pyrate_check.py; needs PyR@TE, so only the recorded output is checked):
    every registered check passed, and the roadmap and README carry the result."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_pyrate_check.txt"))
    assert "6/6 checks pass" in text and "FAIL" not in text
    assert "PS+15 ('SU4', 'SU2', 'SU2'): b1 (-7/3, 2, 26/3) = sim (-7/3, 2, 26/3)" in text
    assert "one generation 17 f^3 (sim: MAJORANA_K = 17.0)" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] PS+15's RGEs against PyR@TE 3 (theory/ps15_pyrate_check.py)." in road
    assert "One fix after registration, disclosed" in road
    assert "theory/ps15_pyrate_check.py" in _read(os.path.join(ROOT, "README.md"))


def test_literature_result_and_roadmap():
    """PS+15 against the published analyses (theory/ps15_literature.py, seconds): every registered check passed, and the
    roadmap and README carry the result."""
    text = _read(os.path.join(ROOT, "results", "theory", "ps15_literature.txt"))
    assert "5/5 checks pass" in text and "FAIL" not in text
    assert "M_I = 1.31e+11 GeV (theirs 1.3e+11 +- 2e+10)" in text
    assert "two loops: M_I = 5.32e+10 GeV (x0.09)" in text
    road = re.sub(r"\s+", " ", _read(os.path.join(ROOT, "ROADMAP.md")))
    assert "- [x] PS+15 against the published analyses (theory/ps15_literature.py)." in road
    assert "One fix after registration, disclosed: 1/alpha_Y = (5/3)/alpha_1" in road
    assert "**PS+15 in the literature.**" in _read(os.path.join(ROOT, "README.md"))
