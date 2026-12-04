"""The independent numpy re-derivations of the SO(10) potentials (tools/review_t9.py, review_t10.py, review_t13.py).

Skipped when numpy is absent (the repository itself is standard-library only). Each script builds the 210 x 210 (or the
252 x 252) mass matrices from the invariants' definitions and compares them with the sim's own multiplet masses.
"""
import os
import sys

import pytest

np = pytest.importorskip("numpy")
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "theory"))


def test_t9_210_spectrum(capsys):
    import review_t9
    review_t9.main()


def test_t10_t11_126_and_10_matrices(capsys):
    import review_t10
    review_t10.main()


def test_t13_left_right_210_spectrum(capsys):
    import review_t13
    review_t13.main()


def test_inert_doublet_betas_follow_from_the_general_formula(capsys):
    import review_idm_betas
    review_idm_betas.main()


def test_ps_quartic_coefficients_and_invariant_count():
    """theory/ps_quartic_coefficients.json is what the engine gives now, and the 576 pairings of Delta's index slots span exactly
    the five invariants that Sym^2(10 x 3) = (35,1)+(35,5)+(20',1)+(20',5)+(45,3) allows (needs jax; about two minutes)."""
    pytest.importorskip("jax")
    import ps_quartics as P
    fresh = P.beta_coefficients()
    stored = P.load_coefficients()
    assert np.abs(fresh["E"] - stored["E"]).max() < 1e-8
    assert max(np.abs(a - b).max() for a, b in zip(fresh["AGG"], stored["AGG"])) < 1e-8
    rank, _, _ = P.pool_rank(60, 1)
    assert rank == 5, rank
