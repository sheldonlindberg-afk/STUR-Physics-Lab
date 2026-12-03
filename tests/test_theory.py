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
