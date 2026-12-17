#!/usr/bin/env python3
"""
STUR Physics Lab: the final sim. Everything in one run: the one hypothesis that fails no condition, the principle
that fixes its Higgs mass, and the dark matter that principle selects.

THE HYPOTHESIS. SO(10) via Pati-Salam with the 126's (15,2,2) near the intermediate scale (PS+15):
  M_GUT:  SO(10) -> SU(4) x SU(2)_L x SU(2)_R          (the 210's D-odd singlet)
  M_I:    -> SU(3) x SU(2)_L x U(1)_Y                   (the 126's (10bar,1,3), B - L broken by two units)
  near M_I: the 126's (15,2,2) (the 10 + 126 sum rule at M_I)
  ~600 GeV: the inert scalar doublet of a 16 (R-odd: the dark matter, by freeze-out)
  a PQ singlet sigma: an invisible axion for the strong CP problem
Its every condition (unification, the proton, fermion masses, neutrinos, the baryon asymmetry, strong CP, the dark
matter's abundance, cosmology, the W mass, the scorecard and the ledger) is the unified sim's, run here unchanged.

THE PRINCIPLE. R: nature is pushed until something resists, and the measured values sit on that wall. For the Higgs
vacuum: at the scale where a hypothesis's particle content changes, lambda_low(threshold) = 0, the vacuum exactly on
the edge of stability. It adds no free number and predicts the Higgs mass.
  R1-R4: R at every hypothesis's threshold, PS+15's dark matter as a ceiling, look-elsewhere, R on the scorecard
         (the resistance sim's stages, unchanged).
  F1: PS+15's full error budget: every error the sim computes for R at M_I, each one sigma (the GUT thresholds' spread
      of M_I from the potential's spectrum, the order of the chain's solve, the unknown one-loop matching at M_I).
  F2: the dark matter under direct detection: R along the strip LZ 2024 allows, with every limit on the doublet,
      the neutral H0-A0 splitting included; the Higgs band there and the doublet the measured m_h selects.
  F3: gravity: PS+15's heavy vectors against what induced gravity needs (they fall far short).

THE SAME ALGORITHM, STREAMLINED. Every routine and every table below is copied unchanged from
sims/so10_flavour.py by tools/build_final.py, and tests/test_final.py fails if any copy differs. Only
the stages that weighed several hypotheses against each other are rewritten here for this one hypothesis
(the SO(10) stage, the Yukawa tests, the dark matter, the scorecard, the joint chi^2's caller, the ledger,
the self-checks and the report). Why every other route is excluded (the SM to the Planck scale, minimal
SUSY SU(5), 3-3-1, minimal Pati-Salam, the left-right chains with and without D-parity, the two-step
chain, the abelian flavour symmetries) is computed in production_v2_2.py and sims/so10_flavour.py, and
summarized on the website: this file does not repeat it.

One self-contained script. Python 3.8+, standard library only. Copy it, paste it into any Python runner,
notebook or AI assistant's code tool, and run it.

THE RULE: NOTHING IN THIS FILE IS TUNED OR FITTED.
  * Every measured number is in INPUTS, with its uncertainty and its source.
  * Every measured number used only to judge the results is in COMPARISONS. Those never enter a
    calculation.
  * Every numerical-method setting (step counts, grid sizes, precision) is in NUMERICS.
  * Published coefficients are in LITERATURE, each with a self-check.
  * Where the inputs cannot fix a quantity, the script does not choose a value: it is an unknown,
    counted as a trade in the scorecard and the ledger.
  tests/test_final.py enforces the rule as tests/test_sims.py does for the sims.
"""
import cmath
from decimal import Decimal, localcontext
from fractions import Fraction as Fr
import itertools
import argparse
import json
import math
import sys
import time
from typing import Any, Callable, Dict, List, Sequence, Tuple

VERSION = "final v1 (PS+15, the resistance principle and its dark matter, scored; routines from sims/so10_flavour.py)"

# Everything from here to the layer's own stages is copied unchanged from sims/so10_flavour.py by tools/build_final.py.

# =============================================================================
# 1. MEASURED INPUTS (the only physics numbers that enter a calculation)
# =============================================================================
# Values are strings so that the high-precision cosmology sees them exactly.
INPUTS: Dict[str, Dict[str, str]] = {
    # --- SI defining constants (exact) and astronomical unit (exact, IAU 2012)
    "c": {"value": "299792458", "sigma": "0", "unit": "m/s", "source": "SI, exact"},
    "h": {"value": "6.62607015e-34", "sigma": "0", "unit": "J s", "source": "SI, exact"},
    "k_B": {"value": "1.380649e-23", "sigma": "0", "unit": "J/K", "source": "SI, exact"},
    "au": {"value": "149597870700", "sigma": "0", "unit": "m", "source": "IAU 2012, exact"},
    "G": {"value": "6.67430e-11", "sigma": "0.00015e-11", "unit": "m^3/(kg s^2)",
          "source": "CODATA 2018"},
    # --- cosmology
    "T_CMB": {"value": "2.7255", "sigma": "0.0006", "unit": "K", "source": "Fixsen 2009 (COBE/FIRAS)"},
    "N_eff": {"value": "3.044", "sigma": "0", "unit": "",
              "source": "Standard Model calculation of N_eff (Bennett et al. 2021); not measured"},
    "H0": {"value": "67.36", "sigma": "0.54", "unit": "km/s/Mpc",
           "source": "Planck 2018 VI, TT,TE,EE+lowE+lensing"},
    "Omega_m": {"value": "0.3153", "sigma": "0.0073", "unit": "",
                "source": "Planck 2018 VI, TT,TE,EE+lowE+lensing"},
    "Omega_b_h2": {"value": "0.02237", "sigma": "0.00015", "unit": "",
                   "source": "Planck 2018 VI, table 2, TT,TE,EE+lowE+lensing (Part S)"},
    "ln_1e10_A_s": {"value": "3.044", "sigma": "0.014", "unit": "",
                    "source": "Planck 2018 VI, table 2, TT,TE,EE+lowE+lensing: ln(10^10 A_s) (Part AA)"},
    # --- electroweak
    "G_F": {"value": "1.1663788e-5", "sigma": "0.0000006e-5", "unit": "GeV^-2", "source": "PDG 2024"},
    "M_Z": {"value": "91.1876", "sigma": "0.0021", "unit": "GeV", "source": "PDG (LEP Z pole)"},
    "M_W": {"value": "80.3692", "sigma": "0.0133", "unit": "GeV", "source": "PDG 2024, world average (pole)"},
    "alpha_em_inv_MZ": {"value": "127.951", "sigma": "0.009", "unit": "",
                        "source": "PDG 2024, MS-bar at M_Z"},
    "delta_alpha_had5": {"value": "0.02783", "sigma": "0.00006", "unit": "",
                         "source": "PDG 2024, Electroweak review: Delta alpha_had^(5)(M_Z) (Part W)"},
    # --- QCD
    "alpha_s_MZ": {"value": "0.1180", "sigma": "0.0009", "unit": "", "source": "PDG 2024"},
    # --- quark masses: u, d, s MS-bar at 2 GeV; c, b MS-bar at their own mass; t pole (direct)
    "m_u": {"value": "0.00216", "sigma": "0.00007", "unit": "GeV", "source": "PDG 2024, MS-bar(2 GeV)"},
    "m_d": {"value": "0.00470", "sigma": "0.00007", "unit": "GeV", "source": "PDG 2024, MS-bar(2 GeV)"},
    "m_s": {"value": "0.0935", "sigma": "0.0008", "unit": "GeV", "source": "PDG 2024, MS-bar(2 GeV)"},
    "mu_light": {"value": "2", "sigma": "0", "unit": "GeV", "source": "PDG convention for u, d, s"},
    "m_c": {"value": "1.2730", "sigma": "0.0046", "unit": "GeV", "source": "PDG 2024, m_c(m_c)"},
    "m_b": {"value": "4.183", "sigma": "0.007", "unit": "GeV", "source": "PDG 2024, m_b(m_b)"},
    "M_t": {"value": "172.57", "sigma": "0.29", "unit": "GeV", "source": "PDG 2024, direct measurements"},
    "s2_hat_Z": {"value": "0.23129", "sigma": "0.00004", "unit": "",
                 "source": "PDG 2024 (rev. April 2024) global fit, MS-bar sin^2 theta_W(M_Z)"},
    # --- atomic and astronomical constants (Part H)
    "e_charge": {"value": "1.602176634e-19", "sigma": "0", "unit": "C", "source": "SI, exact"},
    "alpha_em": {"value": "7.2973525693e-3", "sigma": "0.0000000011e-3", "unit": "",
                 "source": "CODATA 2018, fine-structure constant at zero momentum"},
    "m_p": {"value": "1.67262192369e-27", "sigma": "0.00000000051e-27", "unit": "kg", "source": "CODATA 2018"},
    "u_kg": {"value": "1.66053906892e-27", "sigma": "0.00000000052e-27", "unit": "kg",
             "source": "CODATA 2022: atomic mass constant (Part T15d)"},
    "A_r_Xe": {"value": "131.293", "sigma": "0.006", "unit": "", "source": "CIAAW 2017: standard atomic weight of Xe (Part T15d)"},
    "f_N_higgs": {"value": "0.30", "sigma": "0.03", "unit": "",
                  "source": "Cline, Kainulainen, Scott, Weniger 2013 (PRD 88, 055025): Higgs-nucleon coupling f_N (Part T15i)"},
    "v_esc_km_s": {"value": "544", "sigma": "40", "unit": "km/s",
                   "source": "Smith et al. 2007 (RAVE, MNRAS 379, 755): Galactic escape speed at the Sun (Part T15d)"},
    "v_earth_km_s": {"value": "232", "sigma": "15", "unit": "km/s",
                     "source": "standard halo model: Earth's speed in the Galactic frame, v_0 = 220 plus the Sun's peculiar and "
                               "Earth's orbital motion (Lewin, Smith 1996) (Part T15d)"},
    "m_e": {"value": "9.1093837015e-31", "sigma": "0.0000000028e-31", "unit": "kg", "source": "CODATA 2018"},
    "m_mu_MeV": {"value": "105.6583755", "sigma": "0.0000023", "unit": "MeV", "source": "PDG 2024 (pole)"},
    "m_tau_MeV": {"value": "1776.93", "sigma": "0.09", "unit": "MeV", "source": "PDG 2024 (pole)"},
    "GM_sun": {"value": "1.3271244e20", "sigma": "0", "unit": "m^3/s^2", "source": "IAU 2015 B3, nominal (exact)"},
    "GM_earth": {"value": "3.986004418e14", "sigma": "0.000000008e14", "unit": "m^3/s^2", "source": "IERS 2010"},
    "R_earth": {"value": "6378137", "sigma": "0", "unit": "m", "source": "WGS 84 equatorial radius (defined)"},
    "m_pi_MeV": {"value": "139.57039", "sigma": "0.00018", "unit": "MeV", "source": "PDG 2024, charged pion"},
    # --- hadronic inputs of the strong CP angle (Part O)
    "m_pi0_MeV": {"value": "134.9768", "sigma": "0.0005", "unit": "MeV", "source": "PDG 2024, neutral pion"},
    "m_n": {"value": "1.67492749804e-27", "sigma": "0.00000000095e-27", "unit": "kg", "source": "CODATA 2018"},
    "f_pi_MeV": {"value": "130.2", "sigma": "0.8", "unit": "MeV",
                 "source": "PDG 2024, f_pi+ (130 MeV normalization; F_pi = f_pi/sqrt2)"},
    "g_A": {"value": "1.2754", "sigma": "0.0013", "unit": "", "source": "PDG 2024, |lambda| = |g_A/g_V|"},
    "delta_mN_QCD_MeV": {"value": "2.49", "sigma": "0.17", "unit": "MeV",
                         "source": "strong (quark-mass) part of m_n - m_p, lattice QCD average: de Vries, "
                                   "Mereghetti, Walker-Loud 2015 (arXiv:1506.06247), eq. 118"},
    "d_n_limit": {"value": "1.8e-26", "sigma": "0", "unit": "e cm",
                  "source": "Abel et al. 2020 (PSI), PRL 124, 081803: |d_n| < 1.8e-26 e cm, 90% CL"},
    # --- proton decay (Part Q): lattice matrix elements (stat and syst errors combined in quadrature)
    "W_pi0_RL": {"value": "-0.131", "sigma": "0.0136", "unit": "GeV^2",
                 "source": "<pi0|(ud)_R u_L|p>, MS-bar NDR at 2 GeV: Aoki, Izubuchi, Shintani, Soni 2017 "
                           "(arXiv:1705.01338), table 4: -0.131(4)(13)"},
    "W_pi0_LL": {"value": "0.134", "sigma": "0.0168", "unit": "GeV^2",
                 "source": "<pi0|(ud)_L u_L|p>, same: 0.134(5)(16)"},
    "W_K_usR_dL": {"value": "-0.049", "sigma": "0.0054", "unit": "GeV^2",
                   "source": "<K+|(us)_R d_L|p>, same table: -0.049(2)(5) (the nubar K+ channels, Part Q1b)"},
    "W_K_udR_sL": {"value": "-0.134", "sigma": "0.0146", "unit": "GeV^2",
                   "source": "<K+|(ud)_R s_L|p>, same table: -0.134(4)(14)"},
    "W_pip_duR_dL": {"value": "-0.186", "sigma": "0.0190", "unit": "GeV^2",
                     "source": "<pi+|(du)_R d_L|p>, same table: -0.186(6)(18) (the nubar pi+ channel)"},
    "m_pip_MeV": {"value": "139.57039", "sigma": "0.00018", "unit": "MeV", "source": "PDG 2024, charged pion"},
    "V_ud": {"value": "0.97367", "sigma": "0.00032", "unit": "", "source": "PDG 2024, superallowed beta decays"},
    "CKM_lambda": {"value": "0.22501", "sigma": "0.00068", "unit": "", "source": "PDG 2024 CKM fit, Wolfenstein lambda"},
    "CKM_A": {"value": "0.826", "sigma": "0.0155", "unit": "", "source": "PDG 2024 CKM fit: +0.016 -0.015"},
    "CKM_rhobar": {"value": "0.1591", "sigma": "0.0094", "unit": "", "source": "PDG 2024 CKM fit"},
    "CKM_etabar": {"value": "0.3523", "sigma": "0.0072", "unit": "", "source": "PDG 2024 CKM fit: +0.0073 -0.0071"},
    "alpha_p_lattice": {"value": "-0.0144", "sigma": "0.0021", "unit": "GeV^3",
                        "source": "Aoki, Izubuchi, Shintani, Soni 2017 (arXiv:1705.01338), eq. 23: -0.0144(3)(21)"},
    "beta_p_lattice": {"value": "0.0144", "sigma": "0.0021", "unit": "GeV^3", "source": "same: 0.0144(3)(21)"},
    "baryon_D": {"value": "0.80", "sigma": "0", "unit": "", "source": "chiral Lagrangian D, as used by Hisano et al. 2013"},
    "baryon_F": {"value": "0.47", "sigma": "0", "unit": "", "source": "chiral Lagrangian F, as used by Hisano et al. 2013"},
    "m_K_MeV": {"value": "493.677", "sigma": "0.015", "unit": "MeV", "source": "PDG 2024, charged kaon"},
    "m_Sigma0_MeV": {"value": "1192.642", "sigma": "0.024", "unit": "MeV", "source": "PDG 2024"},
    "m_Lambda_MeV": {"value": "1115.683", "sigma": "0.006", "unit": "MeV", "source": "PDG 2024"},
    # --- neutrino oscillations (Part P): NuFIT 6.0 (arXiv:2410.05380, JHEP 12 (2024) 216), global fit
    # IC24 with SK atmospheric data; asymmetric 1 sigma errors symmetrized (mean of the two sides).
    # Delta m^2_3l = Delta m^2_31 > 0 for normal ordering (NO), Delta m^2_32 < 0 for inverted (IO).
    "nu_s12sq": {"value": "0.308", "sigma": "0.0115", "unit": "", "source": "NuFIT 6.0 (NO and IO): +0.012 -0.011"},
    "nu_dm21": {"value": "7.49e-5", "sigma": "0.19e-5", "unit": "eV^2", "source": "NuFIT 6.0 (NO and IO)"},
    "nu_s13sq_NO": {"value": "0.02215", "sigma": "0.00057", "unit": "", "source": "NuFIT 6.0 NO: +0.00056 -0.00058"},
    "nu_s23sq_NO": {"value": "0.470", "sigma": "0.015", "unit": "", "source": "NuFIT 6.0 NO: +0.017 -0.013"},
    "nu_delta_NO": {"value": "212", "sigma": "33.5", "unit": "deg",
                    "source": "NuFIT 6.0 NO: +26 -41 (far from Gaussian; 3 sigma range 124 to 364)"},
    "nu_dm3l_NO": {"value": "2.513e-3", "sigma": "0.020e-3", "unit": "eV^2",
                   "source": "NuFIT 6.0 NO, Delta m^2_31: +0.021 -0.019"},
    "nu_s13sq_IO": {"value": "0.02231", "sigma": "0.00056", "unit": "", "source": "NuFIT 6.0 IO: +-0.00056"},
    "nu_s23sq_IO": {"value": "0.550", "sigma": "0.0135", "unit": "", "source": "NuFIT 6.0 IO: +0.012 -0.015"},
    "nu_delta_IO": {"value": "274", "sigma": "23.5", "unit": "deg",
                    "source": "NuFIT 6.0 IO: +22 -25 (3 sigma range 201 to 335)"},
    "nu_dm3l_IO": {"value": "-2.484e-3", "sigma": "0.020e-3", "unit": "eV^2",
                   "source": "NuFIT 6.0 IO, Delta m^2_32: +-0.020"},
}


COSMO_UNCERTAIN = ("H0", "Omega_m", "T_CMB")


# =============================================================================
# 2. COMPARISONS (measured results; used only to judge the output)
# =============================================================================
# (value, +sigma, -sigma)
COMPARISONS: Dict[str, Dict[str, Any]] = {
    "V_us": {"value": ("0.22501", "0.00068", "0.00068"), "source": "PDG 2024 CKM global fit, eq. 12.27"},
    "V_cb": {"value": ("0.04183", "0.00079", "0.00069"), "source": "PDG 2024 CKM global fit, eq. 12.27"},
    "V_ub": {"value": ("0.003732", "0.000090", "0.000085"), "source": "PDG 2024 CKM global fit, eq. 12.27"},
    "J": {"value": ("3.12e-5", "0.13e-5", "0.12e-5"), "source": "PDG 2024 CKM global fit"},
    "V_td/V_ts": {"value": ("0.207", "0.0032", "0.0032"),
                  "source": "PDG 2024 eq. 12.14, from Delta m_d / Delta m_s: "
                            "0.207 +/- 0.001 +/- 0.003, the two errors combined in quadrature"},
    "age_Gyr": {"value": ("13.787", "0.020", "0.020"), "source": "Planck 2018 VI, TT,TE,EE+lowE+lensing"},
    "Omega_Lambda": {"value": ("0.6847", "0.0073", "0.0073"), "source": "Planck 2018 VI, TT,TE,EE+lowE+lensing"},
    "m_h": {"value": ("125.20", "0.11", "0.11"), "source": "PDG 2024, Higgs boson mass (combined)"},
    # lower limits (Part Q): the value is the limit, the sigmas are zero
    "tau_p_e_pi0": {"value": ("2.4e34", "0", "0"),
                    "source": "Super-Kamiokande, Takenaka et al. 2020 (PRD 102, 112011): tau/B(p -> e+ pi0), "
                              "years, 90% CL"},
    "n_s": {"value": ("0.9649", "0.0042", "0.0042"),
            "source": "Planck 2018 VI, table 2, TT,TE,EE+lowE+lensing: scalar spectral index (Part AA)"},
    "beta_iso": {"value": ("0.038", "0", "0"),
                 "source": "Planck 2018 X: uncorrelated CDM isocurvature fraction (CDI, n = 1) at k = 0.05/Mpc, 95% upper "
                           "limit, TT,TE,EE+lowE+lensing, as tabulated by Di Luzio et al. 2020 (arXiv:2003.01100), table 1 (Part V2)"},
    "f_a_min_astro": {"value": ("1e8", "0", "0"),
                      "source": "Di Luzio et al. 2020 (arXiv:2003.01100), sec. 2.x: the astrophysical lower bound f_a >~ 1e8 "
                                "GeV (stellar cooling, SN 1987A; sec. 4) (Part V2)"},
    "r_limit": {"value": ("0.036", "0", "0"),
                "source": "BICEP/Keck 2021 (PRL 127, 151301): tensor-to-scalar ratio r_0.05, 95% upper limit (Part AA)"},
    "tau_p_e_pi0_HK": {"value": ("7.8e34", "0", "0"),
                       "source": "Hyper-Kamiokande Design Report (arXiv:1805.04163), Table 1: p -> e+ pi0, 90% CL "
                                 "sensitivity for one tank, 10 years (1.9 Mton yr); 3 sigma discovery 6.3e34"},
    "tau_p_e_pi0_HK_3sigma": {"value": ("6.3e34", "0", "0"),
                              "source": "Hyper-Kamiokande Design Report (arXiv:1805.04163), Table 1: p -> e+ pi0, 3 sigma "
                                        "discovery reach for one tank, 10 years (1.9 Mton yr)"},
    "tau_p_K_nu_HK": {"value": ("3.2e34", "0", "0"),
                      "source": "same, Table 1: p -> nubar K+, 90% CL sensitivity; 3 sigma discovery 2.0e34"},
    "tau_p_pi_nu": {"value": ("3.9e32", "0", "0"),
                    "source": "Super-Kamiokande, Abe et al. 2014 (PRL 113, 121802): tau/B(p -> nubar pi+), years, 90% CL"},
    "tau_p_K_nu": {"value": ("5.9e33", "0", "0"),
                   "source": "Super-Kamiokande, Abe et al. 2014 (PRD 90, 072005): tau/B(p -> nubar K+), "
                             "years, 90% CL"},
    "m_gluino_lhc_GeV": {"value": ("2200", "0", "0"),
                         "source": "ATLAS 13 TeV, 140 fb^-1, long-lived gluino R-hadrons (arXiv:2502.06694): m < 2.2 TeV excluded "
                                   "for lifetimes above 200 ns, 95 % CL (split supersymmetry's gluino decays through "
                                   "sfermions at M_S, so it is long-lived)"},
    "disappearing_track_higgsino_GeV": {"value": ("210", "0", "0"),
                                        "source": "ATLAS 2022 (EPJC 82, 606, arXiv:2201.02472), abstract: pure higgsinos "
                                                  "excluded up to 210 GeV (95 % CL); sec. 1: higgsino splittings 280-350 MeV, "
                                                  "c tau 14-7 mm (Part T15i)"},
    "sigma_SI_LZ_508": {"value": ("1.546e-47", "0", "0"),
                        "source": "LZ 2024 (WS2022 + WS2024, PRL 135, 011802; HEPData ins2841863, table 'SI cross section'): "
                                  "90 % CL spin-independent WIMP-nucleon limit (cm^2) at 508 GeV (Part T15i)"},
    "sigma_SI_LZ_1008": {"value": ("3.056e-47", "0", "0"), "source": "LZ 2024, as above, at 1008 GeV (Part T15i)"},
    "sigma_SI_LZ_2000": {"value": ("5.733e-47", "0", "0"), "source": "LZ 2024, as above, at 2000 GeV (Part T15i)"},
    "M_W_noCDF": {"value": ("80.360", "0.012", "0.012"),
                  "source": "PDG 2024, Electroweak review eq. 10.63: average without CDF II"},
    "M_W_SM_fit": {"value": ("80.353", "0.006", "0.006"),
                   "source": "PDG 2024, Electroweak review: global SM fit without the M_W measurements"},
    "Gamma_Z_LEP": {"value": ("2.4955", "0.0023", "0.0023"), "source": "PDG 2024, Z boson: total width (GeV) (Part W)"},
    "sigma_had_LEP": {"value": ("41.4802", "0.0325", "0.0325"),
                      "source": "PDG 2024, Z boson: sigma_had^0 (nb), with the Bhabha luminosity correction (Part W)"},
    "R_l_LEP": {"value": ("20.767", "0.025", "0.025"), "source": "PDG 2024, Z boson: R_l, lepton universality (Part W)"},
    "R_b_LEP": {"value": ("0.21629", "0.00066", "0.00066"), "source": "PDG 2024, Z boson: R_b (Part W)"},
    "R_c_LEP": {"value": ("0.1721", "0.0030", "0.0030"), "source": "PDG 2024, Z boson: R_c (Part W)"},
    "sin2_eff_LEP_SLC": {"value": ("0.23151", "0.00016", "0.00016"),
                         "source": "PDG 2024, Electroweak review: sin^2 theta_eff^lept, LEP + SLC"},
    "sin2_eff_colliders": {"value": ("0.23149", "0.00013", "0.00013"),
                           "source": "PDG 2024, Electroweak review: sin^2 theta_eff^lept, hadron-collider average"},
    "Omega_c_h2": {"value": ("0.1200", "0.0012", "0.0012"),
                   "source": "Planck 2018 VI, table 2, TT,TE,EE+lowE+lensing (Part V)"},
    # upper limits (Part P): the value is the limit, the sigmas are zero
    "sum_mnu_Planck": {"value": ("0.12", "0", "0"),
                       "source": "Planck 2018 VI, TT,TE,EE+lowE+lensing+BAO, 95% upper limit (LambdaCDM)"},
    "sum_mnu_DESI": {"value": ("0.064", "0", "0"),
                     "source": "DESI DR2 BAO + CMB (arXiv:2503.14738), 95% upper limit (LambdaCDM)"},
    "m_beta_KATRIN": {"value": ("0.45", "0", "0"), "source": "KATRIN 2025, Science 388, 180: 90% CL"},
    "m_bb_KLZ_low": {"value": ("0.028", "0", "0"),
                     "source": "KamLAND-Zen 2025 (arXiv:2406.11438, PRL 135, 262501): 90% CL, most favourable "
                               "nuclear matrix element"},
    "m_bb_KLZ_high": {"value": ("0.122", "0", "0"),
                      "source": "KamLAND-Zen 2025: 90% CL, least favourable nuclear matrix element"},
}


# =============================================================================
# 3. NUMERICS (method settings only; the self-checks vary them)
# =============================================================================
NUMERICS: Dict[str, Any] = {
    "precision_digits": 50,           # Decimal digits for the cosmology
    "romberg_max_levels": 22,
    "romberg_rel_tol": "1e-30",
    "friedmann_check_steps": 20000,   # independent float quadrature of the age
    "inflation_efolds_lo": 50,        # Part AA: e-folds between horizon exit and the end of inflation (reheating
    "inflation_efolds_hi": 60,        #   unknown): the standard band, an assumption
    "friedmann_check_lna_min": -40,
    "rg_steps_per_efold": 200,        # RK4 steps per unit of ln(mu)
    "phase_grid": 120,                # coarse grid per phase (both phases in [0, 2 pi))
    "pattern_search_min_step": "1e-12",
    "jacobi_tol": "1e-30",
    "check_rel_tol": "1e-9",
    "check_eq19_factor": "1.5",       # Part Q: eq. 19 is a one-digit approximation with 2013 inputs
    "check_lit_tol": "1e-4",          # two units of the last digit the literature prints (Part L checks)
    "check_lit_b4_tol": "1e-6",       # B4 is printed to six decimals
    "check_rg_tol": "1e-7",
    "check_age_tol": "1e-8",
    "survey_min_zeros": 5,            # 5 or 6 zeros: the patterns with at least one prediction
    "survey_curve_grid": 24,          # starting grid along a one-parameter family
    "survey_phase_grid": 16,          # starting grid per phase
    "survey_starts": 3,               # best grid points refined by compass search
    "survey_sigma_iterations": 3,     # re-evaluations of the input-induced errors at the point found
    "survey_min_step": "1e-9",
    "survey_residual_tol": "1e-6",    # relative mismatch of trace, minors, det for an accepted matrix
    "check_survey_eig_tol": "1e-6",   # float cancellation in hierarchical matrices; masses are known to ~1e-2
    "root_trim_rel": "1e-14",
    "root_merge_rel": "1e-13",
    "survival_sigma": 3,              # a pattern survives if its p-value is above the 3-sigma level
    "cert_round_rel": "1e-12",        # Part C certificates: outward widening of interval bounds (rounding)
    "cert_eval_rel": "1e-14",         # Part C certificates: rounding of one polynomial evaluation, relative
    "cert_min_width": "1e-12",        # Part C certificates: narrowest cell along a family
    "cert_budget": 1000000,           # Part C certificates: cells per variant before giving up
    "check_survey_tol": "1e-6",
    "symmetry_max_N": 6,              # Z_N searched exhaustively for N = 2 .. this
    "so10_flavour_max_fields": 2,     # Part E: Higgs fields of the minimal theory with Yukawas (a 10 and a 126)
    "so10_flavour_extra_fields": 3,   # Part E3: one Higgs field more (fitted in E5, at PS+15's M_I)
    "so10_texture_fit_starts": 64,    # Part E4: seeded Levenberg-Marquardt starts per class
    "so10_texture_fit_iters": 400,    # Part E4: iterations per start
    "so10_texture_fit_polish": 8,     # Part E4: best starts refined by iterated local search
    "so10_texture_fit_kicks": 20,     # Part E4: random kicks per refined start
    "lr2_scan_points": 14,            # Part T14: M_BL values from 10^lr2_log10_m_bl_min to 10^16 GeV
    "lr2_log10_m_bl_min": 3,          # Part T14: the lowest B - L scale scanned (GeV, as a power of ten)
    "lr2_bisect_steps": 40,           # Part T14: bisection for the one-step edge M_BL = M_R
    "joint_ms_points": 20,            # Part M: grid in ln M_S from m_t(m_t) to Part I's scan top
    "joint_tan_beta_points": 20,      # Part M: grid in ln tan(beta) over its perturbative range
    "joint_bisections": 20,           # Part M: bisection steps for b-tau roots and perturbativity edges
    "joint_chi2_zero": "1e-6",        # Part M: a chi^2 below this is bisection residue, printed as 0
    "closure_seed": 20261123,         # integer points for the exact Jacobian ranks (any seed works)
    "closure_points": 2,              # points per pattern; the largest rank found is kept
    "unif_step": "0.02",              # RK4 step in ln(mu) for the gauge running
    "unif_bracket_lo": 20,            # search interval for 1/alpha(M_Z)
    "unif_bracket_hi": 200,
    "unif_iterations": 60,
    "unif_ms_deriv_step": "0.05",     # step in ln(M_S) for the slope
    "unif_tol": "1e-7",
    "unif_grid_points": 8,            # M_S scan: geometric grid from M_Z to the SM unification point
    "yukawa_tan_beta_points": 16,     # tan(beta) scan: geometric grid between its perturbative bounds
    "higgs_xt_points": 13,            # stop-mixing grid X_t/M_S from 0 to sqrt(12) (Part K)
    "higgs_ms_search_efolds": 40,     # search range in ln(M_S) above m_t for the backwards reading
    "higgs_iterations": 50,           # bisection steps for that reading
    "crit_tol": "1e-10",              # relative tolerance of the root solves (Part L)
    "crit_iterations": 40,
    "crit_steps_per_efold": 50,       # RK4 steps per e-fold for Part L's runs to the Planck scale
    "check_b0_points": 200000,       # midpoint quadrature points for the B0 check
    "check_b0_tol": "1e-5",          # (the integrand has integrable log singularities above threshold)
    "crit_yt_step": "1e-2",           # first relative step in y_t when bracketing beta_lambda = 0
    "check_fd_rel_step": "1e-5",      # finite-difference step for the first-law check
    "check_fd_tol": "1e-8",
    "nu_m0_min": "1e-5",              # Part P: smallest lightest-neutrino mass on the grid (eV); 0 is also used
    "nu_m0_points": 25,               # Part P: geometric grid of the lightest mass up to the cosmology limit
    "nu_phase_grid": 360,             # Part P: grid of the free phase of a corrected pattern, then bisection
    "nu_bisections": 80,
    "check_phase_grid": 96,           # Part P check: brute-force Majorana phases against the exact band
    "proton_phase_grid": 36,          # Part Q: grid per unknown GUT phase (phi_2, phi_3) for the dimension-five band
    "check_axion_tol": "0.05",        # Part V: eq. 170 is an approximation (their words); agreement within 5 %
    "report_top_heavy": 8,            # Part T12: multiplets listed in the report (all are in the JSON)
    "lr_potential_points": 300000,    # Part T13: (quartics, alpha) points tried for the left-right 210 vacuum
    "lr_126_draws": 20,               # Part T13: 126 coupling sets per viable 210 vacuum
    "heavy_mass_spread": 10,          # Part T8: each heavy GUT multiplet's mass within this factor of M_GUT (assumed)
    "potential_seed": 20261125,       # Part T9: any seed works; the scan is deterministic
    "potential_points": 30000,        # Parts T9-T11: coupling points tried
    "t15h_linear_tol": "0.1",         # Part T15h: the responses' allowed nonlinearity at ln(M_h/M_GUT) = -1 (a check)
    "t15h_points": 300000,            # Part T15h: coupling points tried for PS+15's GUT spectrum (T9-T11's box)
    "nu_sum_check_draws": 20,         # Part Q1b: random symmetric-Yukawa mixings for the antineutrino-sum self-check
    "inverse_seeds": 6,               # inverse sim, I3: scan points (lowest and highest tau) each compass search starts from
    "inverse_step_div": 8,            # inverse sim, I3: first compass step = box / this
    "inverse_min_step_div": 4096,     # inverse sim, I3: last compass step = box / this
    "inverse_cancellations": 3,       # inverse sim, I3: smallest heavy mass^2 >= 10^-n of the box, n = 1 .. this
    "inverse_mt_step": "0.5",         # inverse sim, I6: the top-mass grid's step, in units of sigma(M_t)
    "inverse_mt_below": 6,            # inverse sim, I6: grid steps below the central M_t
    "inverse_mt_above": 2,            # inverse sim, I6: grid steps above the central M_t
    "inverse_lambda_v_tol": "0.3",    # inverse sim, I7: this script's lambda = 0 scale vs Buttazzo et al.'s eq. 67 x 2, in log10 (a check)
    "ratio_stability_tol": "0.05",    # inverse sim, I4: the channel ratios may vary this much over the heavy spectrum (a check)
    "resistance_scan_points": 25,     # resistance sim, R3: points in ln mu from M_t to M_P for the look-elsewhere curve
    "resistance_quartic_grid": 21,    # resistance sim, R2: grid points per inert quartic (lambda_3, lambda_4) over T9's box
    "resistance_l2_halvings": 5,      # resistance sim, R2: lambda_2 = box / 2^k, k = 0 .. this - 1
    "resistance_inert_steps": 8,      # resistance sim, R2: RK4 steps per e-fold for the doublet's one-loop running
    "resistance_mh_table": 5,         # resistance sim, R2: Higgs masses tabulated for inverting lambda_SM(M_I)
    "resistance_mh_step": "0.025",    # resistance sim, R2: their relative spacing, downward from the measured m_h
    "resistance_engine_tol": "1e-3",  # resistance sim: the one-loop doublet engine must follow the SM running this closely (a check)
    "final_strip_l3": 81,             # final sim, F2: lambda_3 points in the perturbative box along LZ's strip
    "final_strip_lambda_L": "0.01",   # final sim, F2: |lambda_L| on the strip's edges (inside LZ 2024's smallest cap)
    "final_threshold_factor": 2,      # final sim, F1: a threshold's position varied by this factor up and down
    "split_scan_points": 14,          # Part T17 and the split sim: grid points in ln M_g before bisecting for R's gluino
    "t15g_draws": 200,                # Part T15g: random two-field potentials checking the vacuum condition
    "potential_lambda_max": 1,        # Part T9: |lambda_a| (normalized quartics) at most this (perturbative box, assumed)
    "t15_steps_per_decade": 4,
    "v2_fa_points": 90,
    "t15d_points": 4000,              # Part T15d: quartic draws for the (15,2,2) component masses
    "t15d_n_max": 40,                 # Part T15d: largest operator dimension tried for PQ quality               # Part V2: f_a grid for the isocurvature bound, 1e8 GeV to M_P (log-spaced)
    "t17_tb_floor": "1.5",            # Part T17: lowest tan(beta) the dimension-five integration is run at (the MSSM top Yukawa has a Landau pole below it)
    "t17_fd": "1e-4",                 # Part T17: finite-difference step in ln(mu) for the Newton solve
    "t16_x_tol": "0.05",              # Part T16: accepted residual of the SU(6) X-matching in 1/alpha (a root, not a sign flip)
    "t16_spread": "0.01",             # Part T16: allowed relative spread of the C = L requirement over M_331
    "t15i_grid": 41,                  # Part T15i: grid points per quartic (lambda_3, lambda_4) of the inert doublet
    "aa3_mass_bisections": 80,        # Part AA3: bisection steps for the relic mass        # Part T15b: grid in M_15/M_I (any density works; the window's edges move by one step)
    "potential_eta_max": 1,           # Part T9: |eta / v| at most this (assumed)
    "potential_directions": 32,       # Part T9: random directions for the bounded-below test
    "yukawa_fit_mass_rel": "0.01",    # Part Y: tolerance on the fitted lepton masses (one-loop running at M_GUT)
    "yukawa_ratio_theory_rel": "0.02",  # Part Y: floor on the error of a lepton/down mass ratio at M_I (running)
    "yukawa_fit_starts": 600,         # Part Y: seeded starts of the sum-rule search (half structured)
    "yukawa_fit_evals": 60000,        # Part Y: evaluation budget per start
    "yukawa_fit_polish": 12,          # Part Y: best starts refined by iterated local search
    "yukawa_fit_kicks": 25,           # Part Y: random kicks per refined start
    "yukawa_nu_seeds": 3,             # Part Y3: charged-lepton solutions the type-II fit starts from
    "yukawa_nu_starts": 1000,         # Parts Y3, Y4: fresh Levenberg-Marquardt starts per seesaw type (in parallel)
    "yukawa_w_decades": 2,            # Part Y4: types I + II cross-starts at tan(theta) = 10^-2 (type I) and 10^2 (type II)
    "yukawa_nu_generic_every": 4,     # Parts Y3, Y4: every 4th fresh start generic, the rest structured (as in Y2)
    "yukawa_cross_seeds": 10,         # Part Y4: best type-I and type-II points that also start the I + II fit
    "yukawa_nu_polish": 32,           # Parts Y3, Y4: best points refined by kicks (iterated local search)
    "yukawa_nu_kicks": 16,            # kicks per refined point
    "yukawa_nu_kick": "0.15",         # largest kick per unknown (larger kicks leave the basin)
    "yukawa_lm_iters": 400,           # Levenberg-Marquardt: iterations per start
    "yukawa_lm_step": "1e-5",         # forward-difference step (log-magnitudes, phases, pulls)
    "yukawa_lm_mu0": "1e-2",          # initial damping
    "yukawa_lm_mu_max": "1e10",       # damping at which a start is abandoned (no downhill step left)
    "yukawa_lm_diag_floor": "1e-12",  # damping floor for a flat direction
    "yukawa_lm_chi2_stop": "1e-6",
    "yukawa_lm_log_max": 30,          # |ln c1|, |ln c2| beyond this is outside any physical range
    "lr_running_phase_samples": 4,
    "lr_f_bisect_steps": 16,
    "lr_complex10_draws": 8,          # T13: complex-10 coupling draws per kept 126 draw          # Part Y (5c): bisection steps for the largest perturbative Delta_R coupling
    "check_matrix_running_rel": "0.01",  # matrix SM running vs Part J's third-generation running plus ratios    # Part Y: random Takagi phases at M_I, to show how much they move b - tau
    "yukawa_fit_min_step": "1e-6",    # Part Y: smallest compass step (in log-magnitudes and phases)
    "threshold_band": 1,              # Part T7: largest one-loop threshold per matching condition, in 1/alpha (an
                                      # assumption: one heavy multiplet with b ~ 2 a factor e off gives ~0.3)
    "report_sci_below": "1e-3",       # print in scientific notation below / above these
    "report_sci_above": "1e5",
}


# =============================================================================
# 3a. LITERATURE (published calculations the script quotes instead of repeating)
# =============================================================================
# Coefficients of calculations too long to reproduce here, each with its source. They
# are neither measured nor tuned. Self-checks reproduce published results with them.
# Rational coefficients are written as fractions; the others are as printed in the source.
LITERATURE: Dict[str, Dict[str, Any]] = {
    "sm_beta_3loop": {
        "source": "Buttazzo et al. 2013 (arXiv:1307.3536v2), appendix B: three-loop terms of the SM RGEs "
                  "(Mihaila-Salomon-Steinhauser; Chetyrkin-Zoller; Bednyakov et al.), for d/d ln(mu^2), "
                  "times (4 pi)^-6; y_b, y_tau neglected at three loops. Each term: (coefficient, powers of "
                  "lambda, y_t^2, g3^2, g2^2, g1^2), multiplying g1^4, g2^4, g3^4, y_t^2 or 1.",
        "value": {
             "g1": ["g1^4", [("189/16",0,2,0,0,0),("-29/5",0,1,1,0,0),("-471/32",0,1,0,1,0),("-2827/800",0,1,0,0,1),
                    ("-9/5",2,0,0,0,0),("9/10",1,0,0,1,0),("27/50",1,0,0,0,1),
                    ("297/5",0,0,2,0,0),("789/64",0,0,0,2,0),("-388613/24000",0,0,0,0,2),("-3/5",0,0,1,1,0),
                    ("-137/75",0,0,1,0,1),("123/160",0,0,0,1,1)]],
             "g2": ["g2^4", [("147/16",0,2,0,0,0),("-7",0,1,1,0,0),("-729/32",0,1,0,1,0),("-593/160",0,1,0,0,1),
                    ("-3",2,0,0,0,0),("3/2",1,0,0,1,0),("3/10",1,0,0,0,1),
                    ("81",0,0,2,0,0),("324953/1728",0,0,0,2,0),("-5597/1600",0,0,0,0,2),("39",0,0,1,1,0),
                    ("-1/5",0,0,1,0,1),("873/160",0,0,0,1,1)]],
             "g3": ["g3^4", [("15",0,2,0,0,0),("-40",0,1,1,0,0),("-93/8",0,1,0,1,0),("-101/40",0,1,0,0,1),
                    ("65/2",0,0,2,0,0),("109/8",0,0,0,2,0),("-523/120",0,0,0,0,2),("21",0,0,1,1,0),
                    ("77/15",0,0,1,0,1),("-3/40",0,0,0,1,1)]],
             "yt": ["yt^2", [("58.6028",0,3,0,0,0),("198",1,2,0,0,0),("-157",0,2,1,0,0),("-1593/16",0,2,0,1,0),("-2437/80",0,2,0,0,1),
                    ("15/4",2,1,0,0,0),("16",1,1,1,0,0),("-135/2",1,1,0,1,0),("-127/10",1,1,0,0,1),
                    ("363.764",0,1,2,0,0),("16.990",0,1,0,2,0),("-24.422",0,1,0,0,2),("48.370",0,1,1,1,0),("18.074",0,1,1,0,1),("34.829",0,1,0,1,1),
                    ("-36",3,0,0,0,0),("45",2,0,0,1,0),("9",2,0,0,0,1),
                    ("-171/16",1,0,0,2,0),("-1089/400",1,0,0,0,2),("117/40",1,0,0,1,1),
                    ("-619.35",0,0,3,0,0),("169.829",0,0,0,3,0),("16.099",0,0,0,0,3),("73.654",0,0,2,1,0),("-15.096",0,0,2,0,1),
                    ("-21.072",0,0,1,2,0),("-22.319",0,0,1,0,2),("-321/20",0,0,1,1,1),("-4.743",0,0,0,2,1),("-4.442",0,0,0,1,2)]],
             "lam": ["1", [("6011.35",4,0,0,0,0),("873",3,1,0,0,0),("-387.452",3,0,0,1,0),("-77.490",3,0,0,0,1),
                    ("1768.26",2,2,0,0,0),("160.77",2,1,1,0,0),("-359.539",2,1,0,1,0),("-63.869",2,1,0,0,1),
                    ("-790.28",2,0,0,2,0),("-185.532",2,0,0,0,2),("-316.64",2,0,0,1,1),
                    ("-223.382",1,3,0,0,0),("-662.866",1,2,1,0,0),("-5.470",1,2,0,1,0),("-21.015",1,2,0,0,1),
                    ("356.968",1,1,2,0,0),("-319.664",1,1,0,2,0),("-74.8599",1,1,0,0,2),("15.1443",1,1,1,1,0),("17.454",1,1,1,0,1),("5.615",1,1,0,1,1),
                    ("-57.144",1,0,1,2,0),("865.483",1,0,0,3,0),("79.638",1,0,0,2,1),
                    ("-8.381",1,0,1,0,2),("61.753",1,0,0,1,2),("28.168",1,0,0,0,3),
                    ("-243.149",0,4,0,0,0),("250.494",0,3,1,0,0),("74.138",0,3,0,1,0),("33.930",0,3,0,0,1),
                    ("-50.201",0,2,2,0,0),("15.884",0,2,0,2,0),("15.948",0,2,0,0,2),("13.349",0,2,1,1,0),("17.570",0,2,1,0,1),("-70.356",0,2,0,1,1),
                    ("16.464",0,1,1,2,0),("1.016",0,1,1,0,2),("11.386",0,1,1,1,1),
                    ("62.500",0,1,0,3,0),("13.041",0,1,0,2,1),
                    ("10.627",0,1,0,1,2),("11.117",0,1,0,0,3),
                    ("7.536",0,0,1,3,0),("0.663",0,0,1,0,3),("1.507",0,0,1,2,1),("1.105",0,0,1,1,2),
                    ("-114.091",0,0,0,4,0),("-1.508",0,0,0,0,4),("-37.889",0,0,0,3,1),("6.500",0,0,0,2,2),("-1.543",0,0,0,1,3)]],
            },
    },
    "g3_beta_4loop": {"source": "same, pure QCD: g3^10 (4 pi)^-8 x this, in d g3^2/d ln(mu^2)",
                      "value": "-2472.28"},
    "top_mass_3loop": {
        "source": "Melnikov, van Ritbergen 2000 (hep-ph/9912391), eq. (polethrms): the a^3 term of "
                  "M/m(m), a = alpha_s(m)/pi: c2 N_L^2 + c1 N_L + c0",
        "value": {"c2": "0.6527", "c1": "-26.655", "c0": "190.595"}},
    "lambda_2loop_matching": {
        "source": "Buttazzo et al. 2013, section 2.1: lambda^(2)(mu = M_t) = (4 pi)^-4 [g3^2 (a0 + a1 dM_h"
                  " + a2 dM_t) + (b0 + b1 dM_h + b2 dM_t)], dM_h = M_h/GeV - 125, dM_t = M_t/GeV - 173 "
                  "(their interpolation of the full two-loop result)",
        "value": {"qcd": ("-23.88", "0.12", "-0.64"), "ew": ("-9.45", "-0.12", "-0.21"),
                  "M_h0": "125", "M_t0": "173"}},
    "yt_2loop_matching": {
        "source": "Buttazzo et al. 2013, section 2.3: the electroweak and mixed QCD-electroweak two-loop "
                  "parts of y_t(mu = M_t), same form (the pure QCD part is the two-loop pole/MS-bar "
                  "conversion, already in this script)",
        "value": {"ew": ("6.48", "-0.01", "0.18"), "qcd_ew": ("-7.53", "0.09", "-0.23"),
                  "M_h0": "125", "M_t0": "173"}},
    "qcd_beta_3_4loop": {
        "source": "Chetyrkin, Kuehn, Steinhauser 2000, RunDec (hep-ph/0004189), eq. (betafct) "
                  "(van Ritbergen, Vermaseren, Larin 1997): mu^2 d(a)/d mu^2 = -sum beta_i a^(i+2), "
                  "a = alpha_s/pi. Terms (coefficient, power of n_f, zeta value), times norm",
        "value": {"beta2": {"norm": "1/64", "terms": [("2857/2", 0, ""), ("-5033/18", 1, ""), ("325/54", 2, "")]},
                  "beta3": {"norm": "1/256", "terms": [("149753/6", 0, ""), ("3564", 0, "z3"),
                                                       ("-1078361/162", 1, ""), ("-6508/27", 1, "z3"),
                                                       ("50065/162", 2, ""), ("6472/81", 2, "z3"),
                                                       ("1093/729", 3, "")]}}},
    "qcd_gamma_3_4loop": {
        "source": "RunDec, eq. after (defgamma) (Chetyrkin 1997; Vermaseren, Larin, van Ritbergen 1997): "
                  "mu^2 d m/d mu^2 = -m sum gamma_i a^(i+1), same form",
        "value": {"gamma2": {"norm": "1/64", "terms": [("1249", 0, ""), ("-2216/27", 1, ""), ("-160/3", 1, "z3"),
                                                        ("-140/81", 2, "")]},
                  "gamma3": {"norm": "1/256", "terms": [("4603055/162", 0, ""), ("135680/27", 0, "z3"),
                                                         ("-8800", 0, "z5"), ("-91723/27", 1, ""),
                                                         ("-34192/9", 1, "z3"), ("880", 1, "z4"),
                                                         ("18400/9", 1, "z5"), ("5242/243", 2, ""),
                                                         ("800/9", 2, "z3"), ("-160/3", 2, "z4"),
                                                         ("-332/243", 3, ""), ("64/27", 3, "z3")]}}},
    "qcd_decoupling": {
        "source": "RunDec eqs. (zetagSI), (zetamSI) at mu = mu_h = m_h(m_h), where every logarithm vanishes "
                  "(Chetyrkin, Kniehl, Steinhauser 1997, 1998): alpha_s^(n_l) = zeta_g^2 alpha_s^(n_f), "
                  "m^(n_l) = zeta_m m^(n_f), series in a = alpha_s^(n_f)/pi; terms (coefficient, power of "
                  "n_l, constant). B4 = 16 Li4(1/2) - 13/2 zeta4 - 4 zeta2 ln^2 2 + 2/3 ln^4 2",
        "value": {"g2": [("11/72", 0, "")],
                  "g3": [("564731/124416", 0, ""), ("-82043/27648", 0, "z3"), ("-2633/31104", 1, "")],
                  "m2": [("89/432", 0, "")],
                  "m3": [("2951/2916", 0, ""), ("-407/864", 0, "z3"), ("5/4", 0, "z4"), ("-1/36", 0, "B4"),
                         ("1327/11664", 1, ""), ("-2/27", 1, "z3")]}},
    "top_mass_4loop": {
        "source": "Marquard, Smirnov, Smirnov, Steinhauser 2015 (arXiv:1502.01030), eq. (cm4): the a^4 term "
                  "of M/m(m) for n_l = 5, a = alpha_s^(6)(m)/pi (+-21.5)",
        "value": {"c4_nl5": "827.37", "sigma": "21.5"}},
    "lambda_3loop_qcd": {
        "source": "Buttazzo et al. 2013, footnote in section 3.1 (from Martin 2013's three-loop effective "
                  "potential): lambda^(3)_QCD(mu = M_t) = norm g3^4 G_mu^2 M_t^4 (4 pi)^-6 [sum], leading "
                  "order in g3 and y_t, M_h, M_W, M_Z << M_t. Terms (coefficient, constant)",
        "value": {"norm": "-8/135",
                  "terms": [("176", "pi4"), ("720", "pi2"), ("960", "pi2_ln2sq"), ("1440", "pi2_ln2"),
                            ("9105", ""), ("-960", "ln2_4"), ("-23040", "li4half"), ("8640", "z3")]}},
    "smdr_reference": {
        "source": "Martin, Robertson 2019 (arXiv:1907.02500v5, SMDR), eqs. (referencemodelOS) and "
                  "(referencemodelMSbar): on-shell inputs and the MS-bar couplings at Q0 = 173.1 GeV that "
                  "reproduce them, with full two-loop plus leading three-loop matching and four-loop QCD. "
                  "Part L anchors its matching to this point and carries it to the measured inputs",
        "value": {"inputs": {"M_t": "173.1", "M_h": "125.1", "alpha_s_MZ": "0.1181", "G_F": "1.1663787e-5",
                             "M_Z": "91.1876"},
                  "Q0": "173.1",
                  "couplings": {"lambda": "0.12603842", "g3": "1.1636241", "g2": "0.64765961",
                                "gp": "0.35853877", "y_t": "0.93480082"}}},
    "check_rundec": {
        "source": "RunDec section 2 and table (alsMb), eq. (numdef): alpha_s^(5)(mu) from alpha_s^(5)(M_Z) "
                  "= 0.118 by exact integration, five flavours, at 3 and 4 loops; B4; Chetyrkin 1997 "
                  "(hep-ph/9703278), numerical gamma_m: gamma_2, gamma_3 coefficients of n_f^k",
        "value": {"alpha_MZ": "0.118", "M_Z": "91.18", "M_b": "4.7",
                  "alpha_Mb_4L": "0.2169467", "alpha_1GeV_3L": "0.4029", "alpha_1GeV_4L": "0.4065",
                  "B4": "-1.762800",
                  "gamma2": ("19.5156", "-2.28412", "-0.0270062"),
                  "gamma3": ("98.9434", "-19.1075", "0.276163", "0.00579322")}},
    "top_mass_interpretation": {
        "source": "A. H. Hoang, What is the top quark mass?, Annu. Rev. Nucl. Part. Sci. 70 (2020) 225 (arXiv:2004.12915), "
                  "sec. 6: with m_t^MC taken as the pole mass, add 0.5 GeV for the interpretation problem plus 250 MeV "
                  "for the pole mass's renormalon ambiguity; with m_t^MC = m_t^MSR(1.3 GeV) the pole mass's central value "
                  "moves by 350 MeV (footnote 12: m_pole - m_MSR(1.3 GeV) = 360 +- 250 MeV, so upwards). Inverse sim, I7",
        "value": {"interpretation_GeV": "0.5", "renormalon_GeV": "0.25", "msr_shift_GeV": "0.35",
                  "footnote_12_GeV": ("0.36", "0.25")}},
    "instability_scale_definitions": {
        "source": "Buttazzo et al. 2013 (arXiv:1307.3536), section 4.3 after eq. 67: the scale where the MS-bar lambda "
                  "vanishes is Lambda_lambda ~ 2 Lambda_V (Lambda_V: the effective potential's barrier, gauge "
                  "independent); where lambda_eff vanishes, Lambda_I ~ 13 Lambda_V (Landau gauge). Inverse sim, I7",
        "value": {"lambda_over_V": "2", "I_over_V": "13", "log10_Lambda_V_GeV": "9.5",
                  "at": {"M_h": "125.15", "M_t": "173.34", "alpha_s_MZ": "0.1184"}}},
    "check_buttazzo": {
        "source": "Buttazzo et al. 2013: inputs (table 'values'), couplings at mu = M_t (section 3, with "
                  "the three-loop QCD part of y_t) and at the Planck mass (eq. sys:Pl); used only by "
                  "self-checks of the transcriptions above",
        "value": {"inputs": {"M_h": "125.15", "M_t": "173.34", "alpha_s_MZ": "0.1184", "M_W": "80.384",
                             "M_Z": "91.1876", "G_F": "1.1663787e-5"},
                  "at_Mt": {"lambda": "0.12604", "y_t": "0.93690", "g2": "0.64779", "gY": "0.35830",
                            "g3": "1.1666"},
                  "at_MPl": {"g1": "0.6154", "g2": "0.5055", "g3": "0.4873", "y_t": "0.3825",
                             "lambda": "-0.0143"},
                  "M_Pl": "1.2209e19", "lambda_th": "0.00030", "yt_th": "0.00050",
                  # lambda(M_Pl) = l0 + lt (M_t - 173.34) + la (alpha_s - 0.1184)/0.0007 + lh (M_h - 125.15),
                  # eq. (sys:Pl), and d lambda(M_t)/d M_h (section 3.1)
                  "lambda_MPl": {"l0": "-0.0143", "lt": "-0.0066", "la": "0.0018", "lh": "0.0029",
                                 "alpha_step": "0.0007"},
                  "dlambda_Mt_dMh": "0.00206"}},
    "dn_theta": {
        "source": "Full calculations of d_n / theta-bar, quoted to compare with Part O's chiral log: QCD sum "
                  "rules, Pospelov-Ritz 2000 (hep-ph/9908508v4), eq. 5; lattice QCD, Dragos et al. 2019 "
                  "(arXiv:1902.03254), -0.00152(71) theta e fm. Units: e cm per unit theta-bar",
        "value": {"QCD sum rules (Pospelov-Ritz)": ("2.4e-16", "1.0e-16"),
                  "lattice QCD (Dragos et al.)": ("1.52e-16", "0.71e-16")}},
    "proton_decay_d6": {
        "source": "Dimension-six proton decay through the SU(5) gauge bosons (Ellis, Garcia, Nagata, "
                  "Nanopoulos, Olive 2020, arXiv:2003.03285, eqs. 17, 20, 45). The two operators (lepton "
                  "doublet, lepton singlet) run as C ~ prod_i alpha_i^(-2 c_i / b_i): the one-loop "
                  "anomalous-dimension coefficients c_i (d ln C / d ln mu = -sum c_i alpha_i / pi) for SU(3), "
                  "SU(2), U(1)_GUT, in the SM and the MSSM; with the script's b_i they must reproduce the "
                  "printed exponents (a self-check). Below M_Z the QCD coefficient is the same c_3 = 1. "
                  "Two-loop long-distance factor A_L = 1.247, quoted only to compare",
        "value": {"SM": {"S1": ("11/40", "9/8", "1"), "S2": ("23/40", "9/8", "1")},
                  "MSSM": {"S1": ("11/60", "3/4", "2/3"), "S2": ("23/60", "3/4", "2/3")},
                  "printed_exponents": {"SM": {"S1": ("-11/82", "27/38", "2/7"), "S2": ("-23/82", "27/38", "2/7")},
                                        "MSSM": {"S1": ("-1/18", "-3/2", "4/9"), "S2": ("-23/198", "-3/2", "4/9")}},
                  "A_L_two_loop": "1.247"}},
    "proton_decay_so10_vectors": {
        "source": "Nath and Fileviez Perez 2007, Phys. Rept. 441, 191 (hep-ph/0601023), eqs. 12-22 and 540-552: "
                  "SO(10) has both SU(5)'s (X, Y) = (3, 2, -5/6) and flipped SU(5)'s (X', Y') = (3, 2, 1/6), "
                  "k1 = g_GUT/sqrt2 M_(X,Y), k2 = g_GUT/sqrt2 M_(X',Y'); c(e, d^c) = k1^2 V1^11 V3 + k2^2 (V4 V_UD^+)"
                  "(V1 V_UD V4^+ V3) (eq. 21), c(nu_l, d_a, d^c_b) = k1^2 (V1 V_UD)^1a (V3 V_EN)^bl + k2^2 V4^ba "
                  "(V1 V_UD V4^+ V3 V_EN)^1l (eq. 22); with symmetric Yukawas V1 = Ku*, V3 = Kd* V_DE, V4 = Kd* "
                  "(eqs. 540-543), and the nubar K+ sum depends on k1 alone (eq. 545), the nubar pi+ sum is "
                  "k2^4 + 2 k1^2 k2^2 |V_ud|^2 + k1^4 |V_ud|^2 (eq. 549)",
        "value": {"k2_over_k1_in_SO10": "1"}},
    "proton_decay_AL_two_loop": {
        "source": "Nihei and Arafune 1995, Prog. Theor. Phys. 93, 665: the two-loop QCD anomalous dimension of the "
                  "dimension-six proton-decay operators, d ln C/d ln mu = gamma_0 a + gamma_1 a^2 (a = alpha_s/4 pi), "
                  "gamma_0 = -4, gamma_1 = -(14/3 + 4 n_f/9 + Delta), Delta = -10/3. Their printed long-distance "
                  "exponents, -173/825 (n_f = 4) and -430/2001 (n_f = 5), must both follow from this one gamma_1 with "
                  "the script's QCD beta (a self-check)",
        "value": {"gamma0": "-4", "gamma1": ("14/3", "4/9", "-10/3"),
                  "printed_exponents": {"4": "-173/825", "5": "-430/2001"}}},
    "proton_decay_d5_scaling": {
        "source": "Hisano, Kobayashi, Kuwahara, Nagata 2013 (arXiv:1304.3651), eq. 19: the higgsino-exchange "
                  "lifetime tau ~ C sin^4(2 beta) (0.1/Abar_R)^2 (M_S/100 TeV)^2 (M_HC/1e16 GeV)^2 years at "
                  "mu_H = M_S; C, quoted only to compare with Part Q's full calculation. Their hadronic matrix "
                  "element (eqs. 45-46): alpha_p = -0.0112 GeV^3 (RBC-UKQCD 2008), against this script's -0.0144",
        "value": "4e35", "alpha_p": "-0.0112"},
    "ew_transition": {
        "source": "Lattice: the SM electroweak transition is first order only below the endpoint Higgs mass, "
                  "72.4 +/- 1.7 GeV (Csikor, Fodor, Heitger 1999, hep-ph/9809291); above it a crossover at "
                  "T_c = 159.5 +/- 1.5 GeV (D'Onofrio, Rummukainen 2016, arXiv:1508.07161)",
        "value": {"endpoint_m_h": ("72.4", "1.7"), "T_c": ("159.5", "1.5")}},
    "z_pole_fit": {
        "source": "Freitas 2014 (JHEP 1404:070, arXiv:1401.2447v4), appendix B, eq. 46 and table 7: the full two-loop "
                  "fermionic SM partial widths (MeV), R_l, R_c, R_b (units 1e-3) and sigma_had^0 (pb) as X0 + a1 L_H + a2 L_H^2 + "
                  "a3 D_H + a4 D_H^2 + a5 D_t + a6 D_t^2 + a7 D_t L_H + a8 D_t L_H^2 + a9 D_as + a10 D_as^2 + a11 D_as L_H + "
                  "a12 D_as D_t + a13 D_a + a14 D_a L_H + a15 D_Z, L_H = ln(M_H/125.7 GeV), D_H = M_H/125.7 GeV - 1, D_t = "
                  "(m_t/173.2 GeV)^2 - 1, D_as = alpha_s/0.1184 - 1, D_a = Delta alpha/0.059 - 1, D_Z = M_Z/91.1876 GeV - 1; "
                  "valid for 70 < M_H < 1000 GeV, 165 < m_t < 190 GeV; max. deviation per observable (table 7)",
        "value": {"reference": {"M_H": "125.7", "m_t": "173.2", "alpha_s": "0.1184", "delta_alpha": "0.059",
                                "M_Z": "91.1876"},
                  "coefficients": {
                                   "Gamma_emu": "83.966 -0.1017 -0.06352 0.05500 -0.00145 0.8051 -0.027 -0.017 0.0066 -0.095 -0.010 -0.015 0.23 -1.1 0.064 285",
                                   "Gamma_tau": "83.776 -0.1016 -0.06339 0.05488 -0.00145 0.8036 -0.026 -0.017 0.0066 -0.095 -0.010 -0.015 0.23 -1.1 0.064 285",
                                   "Gamma_nu": "167.157 -0.1567 -0.1194 0.1031 -0.00269 1.258 -0.13 -0.020 0.0133 -0.19 -0.018 -0.021 0.34 -0.084 0.064 503",
                                   "Gamma_u": "299.936 -0.5681 -0.2636 0.2334 -0.00592 4.057 -0.50 -0.058 0.0352 14.26 1.6 -0.081 1.7 -11.1 0.19 1251",
                                   "Gamma_c": "299.859 -0.5680 -0.2635 0.2334 -0.00592 4.056 -0.50 -0.058 0.0352 14.26 1.6 -0.081 1.7 -11.1 0.19 1251",
                                   "Gamma_ds": "382.770 -0.6199 -0.3182 0.2800 -0.00711 3.810 -0.25 -0.060 0.0420 10.20 -2.4 -0.083 0.65 -10.1 0.19 1468",
                                   "Gamma_b": "375.723 -0.5744 -0.3074 0.2725 -0.00703 -2.292 -0.027 -0.013 0.0428 10.53 -2.4 -0.088 1.2 -10.1 0.19 1456",
                                   "Gamma_Z": "2494.24 -3.725 -2.019 1.773 -0.04554 19.63 -2.0 -0.36 0.257 58.60 -4.1 -0.53 7.6 -56.0 1.3 9256",
                                   "R_l": "20750.9 -10.00 -1.83 1.878 -0.0343 -38.8 -11 1.2 0.72 732.1 -44 -0.64 5.6 -357 -4.7 11771",
                                   "R_c": "172.23 -0.034 -0.0058 0.0054 -0.00012 1.00 -0.15 -0.0074 0.00091 2.3 1.3 -0.0013 0.35 -1.2 0.014 37",
                                   "R_b": "215.80 0.036 0.0057 -0.0044 6.2e-5 -2.98 0.20 0.020 -0.00036 -1.3 -0.84 -0.0019 0.054 0.73 -0.011 -18",
                                   "sigma_had_pb": "41488.4 3.88 0.829 -0.911 0.0076 61.10 16 -2.0 -0.59 -579.4 38 -0.26 6.5 84 9.5 -86152",
                  },
                  "max_dev": {"Gamma_emu": "0.0015", "Gamma_tau": "0.0015", "Gamma_nu": "0.002", "Gamma_u": "0.006", "Gamma_c": "0.006", "Gamma_ds": "0.006", "Gamma_b": "0.006", "Gamma_Z": "0.04", "R_l": "0.15", "R_c": "0.01", "R_b": "0.01", "sigma_had_pb": "0.25"}}},
    "w_mass_fit": {
        "source": "Awramik, Czakon, Freitas, Weiglein 2004 (hep-ph/0311148v3), eqs. 6-8: parametrization of the "
                  "full two-loop SM prediction of M_W, better than 0.5 MeV for 10 GeV <= M_H <= 1 TeV; "
                  "Delta alpha_lept from Steinhauser (their text)",
        "value": {"coefficients": {"MW0": "80.3779", "c1": "0.05427", "c2": "0.008931", "c3": "0.0000882",
                                   "c4": "0.000161", "c5": "1.070", "c6": "0.5237", "c7": "0.0679", "c8": "0.00179",
                                   "c9": "0.0000664", "c10": "0.0795", "c11": "114.9"},
                  "reference": {"M_H": "100", "m_t": "174.3", "M_Z": "91.1875", "delta_alpha": "0.05907",
                                "alpha_s": "0.119"},
                  "delta_alpha_lept": "0.0314977", "fit_accuracy": "0.0005"}},
    "sin2_eff_fit": {
        "source": "Awramik, Czakon, Freitas 2006 (hep-ph/0608099v2), eqs. 48-49 and table 5 (leptons): the SM's "
                  "two-loop sin^2 theta_eff^lept, maximal deviation 4.5e-6 for 10 GeV <= M_H <= 1 TeV",
        "value": {"coefficients": {"s0": "0.2312527", "d1": "4.729e-4", "d2": "2.07e-5", "d3": "3.85e-6",
                                   "d4": "-1.85e-6", "d5": "2.07e-2", "d6": "-2.851e-3", "d7": "1.82e-4",
                                   "d8": "-9.74e-6", "d9": "3.98e-4", "d10": "-6.55e-1"},
                  "reference": {"M_H": "100", "m_t": "178.0", "M_Z": "91.1876", "delta_alpha": "0.05907",
                                "alpha_s": "0.117"},
                  "fit_accuracy": "4.5e-6"}},
    "inert_doublet_quartics": {
        "source": "Hambye, Ling, Lopez Honorez, Rocher 2009 (JHEP 0907:090, arXiv:0903.4010), sec. 3.2: m_H0^2 = mu2^2 + "
                  "lambda_H0 v0^2, m_A0^2 = mu2^2 + lambda_A0 v0^2, m_H+^2 = mu2^2 + lambda_Hc v0^2, lambda_Hc = lambda_3/2, "
                  "lambda_H0,A0 = (lambda_3 + lambda_4 +- lambda_5)/2, v0 = 246 GeV (eqs. 3-6); stability lambda_H0, "
                  "lambda_A0, lambda_Hc > -sqrt(lambda_1 lambda_2) (eq. 7); sigma_eff over the four states with equal "
                  "weights (eq. 19); pure gauge A_0 = (3 - 2 s_w^4) pi alpha_2^2/(32 c_w^4 m^2) (eq. 25) from eq. 32's "
                  "channels; the quartic part sigma_lambda^ij = Lambda^ij/(32 pi m^2) with eq. 34's Lambda (read from the "
                  "TeX source); eq. 38's unbroken-phase sum omits the lambda_3 lambda_4 cross term that SU(2) requires "
                  "(not used: the freeze-out here is in the broken phase)",
        "value": {"A0_gauge": "(3 - 2 s^4) pi alpha2^2/(32 c^4 m^2)",
                  "A_11=A_22=A_34": "(1 + 2 c^4) g^4/(128 pi c^4 m^2)", "A_13=A_14=A_23=A_24": "s^2 g^4/(64 pi c^2 m^2)",
                  "Lambda_00=Lambda_11": "2(lH0^2 + lA0^2 + 2 lHc^2)", "Lambda_22=Lambda_33=2 Lambda_01": "2(lH0 - lA0)^2",
                  "Lambda_02=Lambda_03=Lambda_12=Lambda_13": "(lH0 - lHc)^2 + (lA0 - lHc)^2",
                  "Lambda_23": "(lH0 + lA0)^2 + 4 lHc^2"}},
    "inert_doublet_oblique": {
        "source": "Barbieri, Hall, Rychkov 2006 (PRD 74, 015007, hep-ph/0603188): Delta T = [F(m_H, m_A) + F(m_H, m_S) - "
                  "F(m_A, m_S)]/(32 pi^2 alpha v^2), F(m1, m2) = (m1^2 + m2^2)/2 - m1^2 m2^2 ln(m1^2/m2^2)/(m1^2 - m2^2), "
                  "v = 174 GeV (eqs. 27-28); Delta S = (1/2 pi) int_0^1 x(1 - x) ln[(x m_S^2 + (1 - x) m_A^2)/m_H^2] dx "
                  "(eq. 65); m_H the charged state. M_W from S and T: Peskin and Takeuchi 1992 (PRD 46, 381), "
                  "Delta M_W^2/M_W^2 = alpha/(c^2 - s^2) (-S/2 + c^2 T) at U = 0",
        "value": {"T_prefactor": "1/(32 pi^2 alpha v^2)", "v_GeV": "174"}},
    "inert_doublet_loop_dd": {
        "source": "Klasen, Yaguna, Ruiz-Alvarez 2013 (PRD 87, 075025, arXiv:1302.1657), sec. 3, fig. 2-3: at lambda = 0 'the "
                  "electroweak corrections give a cross section of order 10^-11 pb - 10^-12 pb depending slightly on the "
                  "dark matter mass and on the mass splitting', constant at large M_H0 (Part T15i)",
        "value": {"sigma_SI_loop_max_pb": "1e-11", "sigma_SI_loop_min_pb": "1e-12", "pb_in_cm2": "1e-36"}},
    "minimal_dm_splitting": {
        "source": "Cirelli, Fornengo, Strumia 2006 (hep-ph/0512090): M_Q - M_0 = Q(Q + 2Y/cos theta_W) Delta M, Delta M = "
                  "alpha_2 M_W sin^2(theta_W/2) = 166 MeV for M >> M_W (eqs. 8-9; for a scalar the loop constant is "
                  "absorbed into lambda_4, so the radiative part only moves lambda_4's origin); Gamma_pi = (n^2 - 1) G_F^2 "
                  "V_ud^2 Delta M^3 f_pi^2 sqrt(1 - m_pi^2/Delta M^2)/(4 pi), Gamma_e = (n^2 - 1) G_F^2 Delta M^5/(60 pi^3) "
                  "for Y = 0 (eq. 25). The factor n^2 - 1 is 4 |<T->|^2 summed over the neutral states (a self-check); "
                  "for the Y = 1/2 doublet it is 4 (two real neutral states at |<T->|^2 = 1/2 each). Higgs-portal "
                  "scattering sigma_SI = lambda_L^2 f_N^2 mu^2 m_N^2/(pi m_h^4 M^2), lambda_L = (lambda_3 + lambda_4 + "
                  "lambda_5)/2: Lopez Honorez, Nezri, Oliver, Tytgat 2007 (JCAP 0702:028, hep-ph/0612275)",
        "value": {"Delta_M_MeV": "166", "scalar_doublet_MeV_table1": "350"}},
    "minimal_dm": {
        "source": "Cirelli, Fornengo, Strumia 2006 (hep-ph/0512090): eqs. 11-13 (freeze-out; tree-level s-wave sigma_A v for "
                  "scalar and fermion SU(2)_L n-plets) and table 1 (the masses those give for Omega h^2 = 0.110), quoted only to "
                  "check Part AA3's calculation",
        "value": {"Omega_h2": "0.110", "fermion_doublet_TeV": "1.1", "fermion_triplet_TeV": "2.4",
                  "scalar_doublet_TeV": "0.54"}},
    "isocurvature_bound": {
        "source": "Di Luzio et al. 2020 (arXiv:2003.01100), eqs. 187-189: Delta_a = F H_I/(pi theta_i f_a), beta = Delta_a^2/"
                  "(Delta_R^2 + Delta_a^2) < 0.038 gives H_I <~ 0.9e7 GeV (theta_i/pi)(f_a/1e11 GeV)/F; quoted only to check "
                  "Part V2",
        "value": {"H_I_coefficient_GeV": "0.9e7"}},
    "axion_misalignment": {
        "source": "Di Luzio, Giannotti, Nardi, Visinelli 2020 (arXiv:2003.01100), sec. 3.3: m_a(T) = beta m_a "
                  "(T_C/T)^gamma (eq. 150, dilute instanton gas, beta from their ref. 184), g* at oscillation, "
                  "b = 1, the post-inflation <theta_i^2> = 2.15^2 with anharmonic terms; eq. 170, Omega h^2 = 0.12 "
                  "at f_a = 2.0e11 GeV, quoted only to check the calculation",
        "value": {"beta": "0.026", "gamma": "4", "T_C_GeV": "0.160", "g_star_osc": "61.75", "b": "1",
                  "theta_post": "2.15", "eq170_f_a_GeV": "2.0e11", "eq170_Omega_h2": "0.12"}},
    "axion_mass_nlo": {
        "source": "QCD axion mass at NLO in chiral perturbation theory with lattice input, Gorghetto-Villadoro "
                  "2019 (refining Grilli di Cortona et al. 2016): m_a = 5.69(5) micro-eV x (1e12 GeV / f_a)",
        "value": ("5.69", "0.05")},
}


def lit_num(v: str) -> float:
    """A LITERATURE coefficient as a float (fractions exactly)."""
    return float(Fr(v)) if "/" in v else float(v)


_TRACE: Dict[str, Any] = {"stage": None, "inputs": {}, "uses": {}, "keys": {}, "set": {}}


def _note_input(name: str) -> None:
    if _TRACE["stage"]:
        _TRACE["inputs"].setdefault(_TRACE["stage"], set()).add(name)


def _note_use(producer: str, key: Any = "*") -> None:
    s = _TRACE["stage"]
    if s and s != producer:
        _TRACE["uses"].setdefault(s, set()).add(producer)
        _TRACE["keys"].setdefault((producer, str(key)), set()).add(s)


def _input_value(name: str) -> str:
    """The one place a measured value is read: recorded, and replaced if --set changed it."""
    _note_input(name)
    return _TRACE["set"].get(name, INPUTS[name]["value"])


def inp(name: str) -> float:
    return float(_input_value(name))


def sig(name: str) -> float:
    _note_input(name)
    return float(INPUTS[name]["sigma"])


def sig_decimal(name: str) -> Decimal:
    _note_input(name)
    return Decimal(INPUTS[name]["sigma"])


class _InputView(dict):
    """All measured inputs as floats; each read is recorded for the stage that makes it."""

    def __getitem__(self, k: str) -> float:
        _note_input(k)
        return dict.__getitem__(self, k)


class _Output(dict):
    """A stage's result. Reading it from inside another stage records that dependency."""
    producer = ""

    def __getitem__(self, k: Any) -> Any:
        _note_use(self.producer, k)
        return dict.__getitem__(self, k)

    def get(self, k: Any, d: Any = None) -> Any:
        _note_use(self.producer, k)
        return dict.get(self, k, d)

    def items(self):
        _note_use(self.producer)
        return dict.items(self)

    def values(self):
        _note_use(self.producer)
        return dict.values(self)

    def __iter__(self):
        _note_use(self.producer)
        return dict.__iter__(self)


def _stage(name: str, thunk: Callable[[], Any]) -> Any:
    """Run one stage of the model with its reads recorded under its name."""
    prev, _TRACE["stage"] = _TRACE["stage"], name
    _TRACE["inputs"].setdefault(name, set())
    try:
        out = thunk()
    finally:
        _TRACE["stage"] = prev
    if isinstance(out, dict):
        out = _Output(out)
        out.producer = name
    return out


def num(name: str) -> float:
    return float(NUMERICS[name])


# =============================================================================
# 4. GROUP THEORY: every coefficient is computed, then cross-checked
# =============================================================================
def su_n_casimirs(n: int) -> Tuple[Fr, Fr, Fr]:
    """C_A, C_F, T_F of SU(N) with fundamental Dynkin index T_F = 1/2."""
    return Fr(n), Fr(n * n - 1, 2 * n), Fr(1, 2)


def qcd_beta(nf: int) -> Tuple[Fr, Fr]:
    """d a / d ln mu^2 = -b0 a^2 - b1 a^3 with a = alpha_s / (4 pi)."""
    ca, cf, tf = su_n_casimirs(3)
    b0 = Fr(11, 3) * ca - Fr(4, 3) * tf * nf
    b1 = Fr(34, 3) * ca * ca - 4 * cf * tf * nf - Fr(20, 3) * ca * tf * nf
    return b0, b1


def qcd_gamma_m(nf: int) -> Tuple[Fr, Fr]:
    """d ln m / d ln mu^2 = -(g0 a + g1 a^2) with a = alpha_s / (4 pi)."""
    ca, cf, tf = su_n_casimirs(3)
    g0 = 3 * cf
    g1 = cf * (Fr(3, 2) * cf + Fr(97, 6) * ca - Fr(10, 3) * tf * nf)
    return g0, g1


# Standard Model field content: (name, SU(3) dim, SU(2) dim, hypercharge Y, kind, copies)
SM_FIELDS = (
    ("Q", 3, 2, Fr(1, 6), "weyl", 3),
    ("u^c", 3, 1, Fr(-2, 3), "weyl", 3),
    ("d^c", 3, 1, Fr(1, 3), "weyl", 3),
    ("L", 1, 2, Fr(-1, 2), "weyl", 3),
    ("e^c", 1, 1, Fr(1, 1), "weyl", 3),
    ("H", 1, 2, Fr(1, 2), "complex_scalar", 1),
)


GUT_NORM = Fr(3, 5)  # g1^2 = (5/3) g'^2: the SU(5)-normalized hypercharge


def dynkin_fund(dim: int) -> Fr:
    return Fr(1, 2) if dim > 1 else Fr(0)


def casimir_fund(group_n: int, dim: int) -> Fr:
    return su_n_casimirs(group_n)[1] if dim > 1 else Fr(0)


def sm_gauge_b() -> Tuple[Fr, Fr, Fr]:
    """One-loop b_i in d g_i / d ln mu = b_i g_i^3 / (16 pi^2), from the field content."""
    b = [Fr(0), -Fr(11, 3) * su_n_casimirs(2)[0], -Fr(11, 3) * su_n_casimirs(3)[0]]
    for _, d3, d2, y, kind, copies in SM_FIELDS:
        w = Fr(2, 3) if kind == "weyl" else Fr(1, 3)
        b[0] += w * copies * GUT_NORM * y * y * d3 * d2
        b[1] += w * copies * dynkin_fund(d2) * d3
        b[2] += w * copies * dynkin_fund(d3) * d2
    return b[0], b[1], b[2]


def top_yukawa_gauge_coeffs() -> Tuple[Fr, Fr, Fr]:
    """c_i in 16 pi^2 d ln y_t / d ln mu  contains  -c_i g_i^2: 3 [C2(Q) + C2(u^c)] per group."""
    q = SM_FIELDS[0]
    u = SM_FIELDS[1]
    c1 = 3 * GUT_NORM * (q[3] ** 2 + u[3] ** 2)
    c2 = 3 * (casimir_fund(2, q[2]) + casimir_fund(2, u[2]))
    c3 = 3 * (casimir_fund(3, q[1]) + casimir_fund(3, u[1]))
    return c1, c2, c3


YUKAWA_SPLIT = Fr(3, 2)  # coefficient of (Y_u Y_u^dag - Y_d Y_d^dag) in the SM Yukawa RGE


def zeta3() -> float:
    """Apery's constant from zeta(3) = (5/2) sum (-1)^(n+1) / (n^3 binom(2n, n))."""
    total = 0.0
    for n in range(1, 40):
        total += (-1) ** (n + 1) / (n ** 3 * math.comb(2 * n, n))
    return 5 * total / 2


def zeta_int(n: int) -> float:
    """Riemann zeta(n), integer n >= 2: twenty terms plus the Euler-Maclaurin tail."""
    big = 20
    head = sum(k ** -n for k in range(1, big))
    return (head + big ** (1 - n) / (n - 1) + big ** -n / 2 + n * big ** (-n - 1) / 12
            - n * (n + 1) * (n + 2) * big ** (-n - 3) / 720)


def li4_half() -> float:
    """Li_4(1/2) = sum 1/(2^k k^4)."""
    return sum(1 / (2 ** k * k ** 4) for k in range(1, 60))


def qcd_constant(tag: str) -> float:
    """The transcendental constants the quoted QCD and matching coefficients multiply."""
    l2, z2, z4 = math.log(2), math.pi ** 2 / 6, math.pi ** 4 / 90
    return {"": 1.0, "z3": zeta3(), "z4": z4, "z5": zeta_int(5),
            "B4": 16 * li4_half() - 13 * z4 / 2 - 4 * z2 * l2 ** 2 + 2 * l2 ** 4 / 3,
            "pi4": math.pi ** 4, "pi2": math.pi ** 2, "pi2_ln2sq": math.pi ** 2 * l2 ** 2,
            "pi2_ln2": math.pi ** 2 * l2, "ln2_4": l2 ** 4, "li4half": li4_half()}[tag]


def _lit_poly(terms: Sequence[Tuple[str, int, str]], n: int) -> float:
    return sum(lit_num(c) * n ** p * qcd_constant(z) for c, p, z in terms)


def qcd_beta_pi(nf: int, loops: int) -> List[float]:
    """beta_i with a = alpha_s/pi: one and two loops from the Casimirs (b_i/4^(i+1)), three and
    four from LITERATURE."""
    b0, b1 = qcd_beta(nf)
    out = [float(b0) / 4, float(b1) / 16]
    for key in ("beta2", "beta3"):
        e = LITERATURE["qcd_beta_3_4loop"]["value"][key]
        out.append(lit_num(e["norm"]) * _lit_poly(e["terms"], nf))
    return out[:loops]


def qcd_gamma_pi(nf: int, loops: int) -> List[float]:
    """gamma_m,i with a = alpha_s/pi, the same way."""
    g0, g1 = qcd_gamma_m(nf)
    out = [float(g0) / 4, float(g1) / 16]
    for key in ("gamma2", "gamma3"):
        e = LITERATURE["qcd_gamma_3_4loop"]["value"][key]
        out.append(lit_num(e["norm"]) * _lit_poly(e["terms"], nf))
    return out[:loops]


def decoupling_g2(alpha_f: float, n_l: int, loops: int) -> float:
    """zeta_g^2 at mu = m_h(m_h): alpha_s^(n_l) / alpha_s^(n_f); (loops - 1)-loop matching
    for loops-loop running, so nothing below three loops."""
    e = LITERATURE["qcd_decoupling"]["value"]
    a = alpha_f / math.pi
    z = 1.0
    if loops >= 3:
        z += _lit_poly(e["g2"], n_l) * a * a
    if loops >= 4:
        z += _lit_poly(e["g3"], n_l) * a ** 3
    return z


def decoupling_m(alpha_f: float, n_l: int, loops: int) -> float:
    """zeta_m at mu = m_h(m_h): m^(n_l) / m^(n_f) for a lighter quark."""
    e = LITERATURE["qcd_decoupling"]["value"]
    a = alpha_f / math.pi
    z = 1.0
    if loops >= 3:
        z += _lit_poly(e["m2"], n_l) * a * a
    if loops >= 4:
        z += _lit_poly(e["m3"], n_l) * a ** 3
    return z


def alpha_up(alpha_l: float, n_l: int, loops: int) -> float:
    """alpha_s^(n_f) from alpha_s^(n_l) at the threshold: the downward relation, inverted exactly."""
    a_f = alpha_l
    for _ in range(50):
        new = alpha_l / decoupling_g2(a_f, n_l, loops)
        if new == a_f:
            break
        a_f = new
    return a_f


def pole_to_msbar_coeffs(n_light: int) -> Tuple[float, float]:
    """M / m(m) = 1 + k1 a + k2 a^2 with a = alpha_s(m)/pi (Gray, Broadhurst, Grafe, Schilcher 1990),
    light-quark masses in the loop neglected."""
    ca, cf, tf = su_n_casimirs(3)
    z2 = math.pi ** 2 / 6
    k1 = float(cf)
    k2 = (307 / 32 + 2 * z2 + 2 * z2 * math.log(2) / 3 - zeta3() / 6
          - n_light * (71 / 144 + z2 / 3))
    return k1, k2


def pole_to_msbar_k(n_light: int, loops: int) -> List[float]:
    """M / m(m) = 1 + sum k_i a^i, a = alpha_s^(n_l + 1)(m)/pi: two loops analytic (above), three
    (Melnikov-van Ritbergen) and four (Marquard et al., n_l = 5 only) from LITERATURE."""
    k1, k2 = pole_to_msbar_coeffs(n_light)
    c = LITERATURE["top_mass_3loop"]["value"]
    k3 = lit_num(c["c2"]) * n_light ** 2 + lit_num(c["c1"]) * n_light + lit_num(c["c0"])
    ks = [k1, k2, k3]
    if loops >= 4:
        if n_light != 5:
            raise ValueError("the four-loop coefficient is quoted for n_l = 5 only")
        ks.append(lit_num(LITERATURE["top_mass_4loop"]["value"]["c4_nl5"]))
    return ks[:loops]


# =============================================================================
# 5. RENORMALIZATION-GROUP RUNNING
# =============================================================================
def _rk4(f: Callable[[List[float]], List[float]], y: List[float], h: float) -> List[float]:
    k1 = f(y)
    k2 = f([a + h / 2 * b for a, b in zip(y, k1)])
    k3 = f([a + h / 2 * b for a, b in zip(y, k2)])
    k4 = f([a + h * b for a, b in zip(y, k3)])
    return [a + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4) for a, b1, b2, b3, b4 in zip(y, k1, k2, k3, k4)]


def _nf_at(mu: float, thresholds: Sequence[float]) -> int:
    return 3 + sum(1 for m in thresholds if mu > m)


def integrate_ln_mu(y0: List[float], mu0: float, mu1: float,
                    rhs: Callable[[List[float], int], List[float]],
                    thresholds: Sequence[float], steps_per_efold: int,
                    match: Callable[[List[float], float, int, int], List[float]] | None = None) -> List[float]:
    """RK4 in ln(mu), split exactly at the flavour thresholds; match(y, mu, nf_from, nf_to)
    applies the decoupling relations where a threshold is crossed."""
    l0, l1 = math.log(mu0), math.log(mu1)
    cuts = sorted(math.log(m) for m in thresholds if min(l0, l1) < math.log(m) < max(l0, l1))
    if l1 < l0:
        cuts.reverse()
    pts = [l0] + cuts + [l1]
    y = list(y0)
    nf_prev = None
    for a, b in zip(pts[:-1], pts[1:]):
        if b == a:
            continue
        nf = _nf_at(math.exp((a + b) / 2), thresholds)
        if match is not None and nf_prev is not None and nf != nf_prev:
            y = match(y, math.exp(a), nf_prev, nf)
        nf_prev = nf
        n = max(1, math.ceil(abs(b - a) * steps_per_efold))
        h = (b - a) / n
        for _ in range(n):
            y = _rk4(lambda v: rhs(v, nf), y, h)
    return y


class FlavourRunner:
    """Runs alpha_s and the quark masses from the measured inputs. No free parameters."""

    def __init__(self, x: Dict[str, float], steps_per_efold: int, qcd_loops: int = 4):
        """QCD at qcd_loops loops: the beta function and the mass anomalous dimension at that
        order, (qcd_loops - 1)-loop decoupling at the quark thresholds, the top pole/MS-bar
        conversion at qcd_loops loops. Lowering it by one is Part M's estimate of the error
        from the orders not calculated."""
        self.x = x
        self.steps = steps_per_efold
        self.loops = qcd_loops
        self.alpha_em = 1 / x["alpha_em_inv_MZ"]
        self.beta = {nf: qcd_beta_pi(nf, qcd_loops) for nf in range(3, 7)}
        self.gamma = {nf: qcd_gamma_pi(nf, qcd_loops) for nf in range(3, 7)}
        self.thresholds: List[float] = [x["m_c"], x["m_b"]]
        self.mt_msbar = self._top_msbar()
        self.thresholds = [x["m_c"], x["m_b"], self.mt_msbar]

    @property
    def v(self) -> float:
        """v = (sqrt 2 G_F)^(-1/2), read from the inputs at each use (so the input tracer sees G_F)."""
        return (math.sqrt(2) * self.x["G_F"]) ** (-1 / 2)

    # d alpha_s / d ln mu and d ln m / d ln mu (two-loop QCD, one-loop QED)
    def _qcd_rhs(self, y: List[float], nf: int, q2: float) -> List[float]:
        """d alpha_s / d ln mu and d ln m / d ln mu (QCD at self.loops loops, one-loop QED)."""
        a = y[0] / math.pi
        dal = -2 * math.pi * sum(b * a ** (i + 2) for i, b in enumerate(self.beta[nf]))
        dlnm = (-2 * sum(g * a ** (i + 1) for i, g in enumerate(self.gamma[nf]))
                - 3 * q2 * self.alpha_em / (2 * math.pi))
        return [dal, dlnm]

    def _match(self, y: List[float], mu: float, nf_from: int, nf_to: int) -> List[float]:
        """Decouple (downward) or re-couple (upward) alpha_s and a light mass at a threshold."""
        if nf_to < nf_from:
            al_f = y[0]
            return [al_f * decoupling_g2(al_f, nf_to, self.loops),
                    y[1] + math.log(decoupling_m(al_f, nf_to, self.loops))]
        al_f = alpha_up(y[0], nf_from, self.loops)
        return [al_f, y[1] - math.log(decoupling_m(al_f, nf_from, self.loops))]

    def alpha_s(self, mu: float) -> float:
        y = integrate_ln_mu([self.x["alpha_s_MZ"], 0.0], self.x["M_Z"], mu,
                            lambda v, nf: self._qcd_rhs(v, nf, 0.0), self.thresholds, self.steps,
                            self._match)
        return y[0]

    def run_mass(self, m0: float, mu0: float, mu1: float, charge: Fr) -> float:
        y = integrate_ln_mu([self.alpha_s(mu0), math.log(m0)], mu0, mu1,
                            lambda v, nf: self._qcd_rhs(v, nf, float(charge) ** 2),
                            self.thresholds, self.steps, self._match)
        return math.exp(y[1])

    def _top_msbar(self) -> float:
        """Solve M_t = m (1 + sum_i k_i a(m)^i) for the MS-bar mass m = m_t(m_t), with
        a = alpha_s^(6)(m)/pi, to self.loops loops."""
        ks = pole_to_msbar_k(5, self.loops)
        big_m = self.x["M_t"]
        m = big_m
        for _ in range(100):
            a = alpha_up(self.alpha_s(m), 5, self.loops) / math.pi
            m_new = big_m / (1 + sum(k * a ** (i + 1) for i, k in enumerate(ks)))
            if abs(m_new - m) <= abs(m) * float(NUMERICS["check_rel_tol"]) / 1000:
                m = m_new
                break
            m = m_new
        return m

    def _base(self) -> Dict[str, float]:
        """The quark masses run (QCD) to m_t(m_t) and their same-type ratios there. Not cached: the input tracer
        must see every stage that reads them."""
        x = self.x
        mu0 = self.mt_msbar
        up, dn = Fr(2, 3), Fr(-1, 3)
        m = {
            "u": self.run_mass(x["m_u"], x["mu_light"], mu0, up),
            "d": self.run_mass(x["m_d"], x["mu_light"], mu0, dn),
            "s": self.run_mass(x["m_s"], x["mu_light"], mu0, dn),
            "c": self.run_mass(x["m_c"], x["m_c"], mu0, up),
            "b": self.run_mass(x["m_b"], x["m_b"], mu0, dn),
            "t": mu0,
        }
        return {"mu": mu0, "m_u": m["u"], "m_d": m["d"], "m_s": m["s"], "m_c": m["c"], "m_b": m["b"],
                "m_t": m["t"], "r_uc": m["u"] / m["c"], "r_ct": m["c"] / m["t"],
                "r_ds": m["d"] / m["s"], "r_sb": m["s"] / m["b"],
                "alpha_s": alpha_up(self.alpha_s(mu0), 5, self.loops),      # six flavours from here up
                "y_t": math.sqrt(2) * mu0 / self.v}

    def matrix_start(self) -> Tuple[float, List[float], List[List[List[complex]]]]:
        """(m_t(m_t), [g1, g2, g3], [Y_u, Y_d, Y_e]) at m_t(m_t): the one starting point of every Yukawa run."""
        mt = self.mt_msbar
        _, _, _, st = sm_state_at_mt(runner=self)
        lep = lepton_masses_gev()
        lr = [lepton_running_mass(lep[k], mt, inp("alpha_em")) for k in ("e", "mu", "tau")]
        mats = sm_yukawas_at_mt(st, self._base(), [lr[0] / lr[2], lr[1] / lr[2]], ckm_from_wolfenstein(self.x))
        return mt, list(st[:3]), mats

    def ratios_at(self, scales: Sequence[float]) -> Dict[float, Dict[str, float]]:
        """Same-type mass ratios at m_t(m_t) (QCD running of each mass) and at each scale above it (the one
        matrix running: SM gauge couplings and the three Yukawa matrices, every generation and the mixing)."""
        mu0 = self.mt_msbar
        base = self._base()
        out = {mu0: base}
        others = sorted(mu for mu in scales if mu != mu0)
        if not others:
            return out
        # below m_t(m_t) the running is only continued across the top-mass uncertainty (input variations shift
        # m_t(m_t) itself); anything lower is refused
        if others[0] < mu0 * (1 - 3 * sig("M_t") / inp("M_t")):
            raise ValueError(f"evaluation scale {others[0]} GeV is below m_t(m_t) = {mu0:.2f} GeV")
        _, g, mats = self.matrix_start()
        mu_prev = mu0
        for mu in others:
            g, mats = run_yukawa_matrices(g, mats, mu_prev, mu, "SM", steps=self.steps)
            mu_prev = mu
            su, sd = _sing_vals(mats[0]), _sing_vals(mats[1])
            out[mu] = {"mu": mu, "alpha_s": g[2] ** 2 / (4 * math.pi), "y_t": su[2], "r_uc": su[0] / su[1],
                       "r_ct": su[1] / su[2], "r_ds": sd[0] / sd[1], "r_sb": sd[1] / sd[2]}
        return out


def chi2_pvalue(chi2: float, dof: int) -> float:
    """Upper tail of the chi^2 distribution for integer dof (closed forms)."""
    if dof <= 0:
        return math.nan
    h = chi2 / 2
    if dof % 2 == 0:
        return math.exp(-h) * sum(h ** j / math.factorial(j) for j in range(dof // 2))
    tail = sum(h ** (j - 1 / 2) / math.gamma(j + 1 / 2) for j in range(1, (dof - 1) // 2 + 1))
    return math.erfc(math.sqrt(h)) + math.exp(-h) * tail


def pvalue_to_sigma(p: float) -> float:
    """Two-sided Gaussian equivalent: erfc(n / sqrt2) = p."""
    if p <= 0:
        return math.inf
    lo, hi = 0.0, 40.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if math.erfc(mid / math.sqrt(2)) > p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


# =============================================================================
# 6c. WHAT SO(10) SAYS ABOUT THE QUARK MASS MATRICES (from the spinor algebra)
# =============================================================================
# Every family is one 16, the chiral half of the 32-component spinor of SO(10). The 32 x 32
# gamma matrices are built from Pauli matrices (entries 0, +-1, +-i), so every statement below
# is exact: the bilinear psi^T C Gamma_[k] chi of two 16s, with Gamma_[k] the antisymmetrized
# product of k gammas, is the Yukawa coupling to a k-form Higgs (k = 1: the 10; k = 3: the 120;
# k = 5: the 126 and its conjugate). Whether each is symmetric or antisymmetric in the family
# indices, and how many independent couplings each gives, is computed by elimination modulo a
# prime p = 1 mod 4 (where i exists), with the dimension of the symmetric (136) and
# antisymmetric (120) 16 x 16 spaces as upper bounds.
_P_I = 998244353                               # prime, = 1 mod 4: sqrt(-1) exists mod p


# A gamma matrix here has one nonzero entry per row, so it is stored as (column, value) for every
# row: a "monomial" matrix. Products and Kronecker products of monomial matrices are monomial.
def _mono_kron(a: Tuple[Tuple[int, ...], Tuple[complex, ...]],
               b: Tuple[Tuple[int, ...], Tuple[complex, ...]]) -> Tuple[Tuple[int, ...], Tuple[complex, ...]]:
    nb = len(b[0])
    cols = tuple(ca * nb + cb for ca in a[0] for cb in b[0])
    vals = tuple(va * vb for va in a[1] for vb in b[1])
    return cols, vals


def _mono_mul(a: Tuple[Tuple[int, ...], Tuple[complex, ...]],
              b: Tuple[Tuple[int, ...], Tuple[complex, ...]]) -> Tuple[Tuple[int, ...], Tuple[complex, ...]]:
    return tuple(b[0][c] for c in a[0]), tuple(v * b[1][c] for c, v in zip(a[0], a[1]))


def _mono_dense(a: Tuple[Tuple[int, ...], Tuple[complex, ...]]) -> List[List[complex]]:
    n = len(a[0])
    out = [[0] * n for _ in range(n)]
    for i, (c, v) in enumerate(zip(*a)):
        out[i][c] = v
    return out


def so10_gammas() -> List[Tuple[Tuple[int, ...], Tuple[complex, ...]]]:
    """The ten 32 x 32 gamma matrices, {G_a, G_b} = 2 delta_ab, as Jordan-Wigner products of Pauli
    matrices (sigma_z ... sigma_z sigma_{x or y} 1 ... 1)."""
    pauli = {"1": ((0, 1), (1, 1)), "x": ((1, 0), (1, 1)), "y": ((1, 0), (-1j, 1j)), "z": ((0, 1), (1, -1))}
    out = []
    for k in range(5):
        for t in ("x", "y"):
            m: Tuple[Tuple[int, ...], Tuple[complex, ...]] = ((0,), (1,))
            for j in range(5):
                m = _mono_kron(m, pauli["z"] if j < k else (pauli[t] if j == k else pauli["1"]))
            out.append(m)
    return out


def _gauss_int(z: Any, i_p: int) -> int:
    """A Gaussian integer modulo _P_I, with i -> i_p (i_p^2 = -1 mod p)."""
    z = complex(z)
    return (int(z.real) + int(z.imag) * i_p) % _P_I


def _rank_mod_p(rows: List[List[int]]) -> int:
    rows = [list(r) for r in rows]
    rank = 0
    for c in range(len(rows[0]) if rows else 0):
        p = next((r for r in range(rank, len(rows)) if rows[r][c]), None)
        if p is None:
            continue
        rows[rank], rows[p] = rows[p], rows[rank]
        inv = pow(rows[rank][c], _P_I - 2, _P_I)
        for r in range(len(rows)):
            if r != rank and rows[r][c]:
                f = rows[r][c] * inv % _P_I
                rows[r] = [(x - f * y) % _P_I for x, y in zip(rows[r], rows[rank])]
        rank += 1
    return rank


def so10_yukawa_bilinears() -> Dict[str, Any]:
    """Symmetry and multiplicity of the 16 x 16 Yukawa bilinears, exact."""
    g = so10_gammas()
    n = len(g[0][0])
    ident = (tuple(range(n)), tuple(1 for _ in range(n)))

    def dense_sum(a, b, s_):
        da, db = _mono_dense(a), _mono_dense(b)
        return [[da[i][j] + s_ * db[i][j] for j in range(n)] for i in range(n)]
    clifford = all(dense_sum(_mono_mul(g[a], g[b]), _mono_mul(g[b], g[a]), 1)
                   == [[(2 if a == b and i == j else 0) for j in range(n)] for i in range(n)]
                   for a in range(10) for b in range(a, 10))
    # chirality: G11 = (-i)^5 G_1 ... G_10, diagonal with entries +-1 in this basis
    prod = ident
    for m in g:
        prod = _mono_mul(prod, m)
    diag_ok = prod[0] == ident[0]
    chir = [((-1j) ** 5) * v for v in prod[1]]
    plus = [i for i in range(n) if chir[i] == 1]
    # charge conjugation: C = product of the antisymmetric gammas (the sigma_y ones)
    def antisymmetric(m) -> bool:
        d = _mono_dense(m)
        return all(d[i][j] == -d[j][i] for i in range(n) for j in range(n))
    cc = ident
    for m in g:
        if antisymmetric(m):
            cc = _mono_mul(cc, m)
    i_p = pow(3, (_P_I - 1) // 4, _P_I)          # 3 is a primitive root of 998244353
    out: Dict[str, Any] = {"clifford": clifford, "chirality_diagonal": diag_ok,
                           "chirality_squares_to_one": all(c * c == 1 for c in chir), "dim_16": len(plus),
                           "i_mod_p_ok": i_p * i_p % _P_I == _P_I - 1, "forms": {}}
    pos = {r: k for k, r in enumerate(plus)}
    sym_rows: List[List[int]] = []
    for k, name in ((1, "10"), (3, "120"), (5, "126 + 126bar")):
        mats = []
        for idx in itertools.combinations(range(10), k):
            m = cc
            for a in idx:
                m = _mono_mul(m, g[a])
            ent = {(pos[r], pos[c]): v for r, (c, v) in enumerate(zip(*m)) if r in pos and c in pos}
            if ent:
                mats.append(ent)
        sym = all(e.get((j, i)) == v for e in mats for (i, j), v in e.items())
        asym = all(e.get((j, i)) == -v for e in mats for (i, j), v in e.items())
        vecs = []
        for e in mats:
            row = [0] * 256
            for (i, j), v in e.items():
                row[16 * i + j] = _gauss_int(v, i_p)
            vecs.append(row)
        rank = _rank_mod_p(vecs) if vecs else 0
        if sym:
            sym_rows += vecs
        out["forms"][name] = {"k": k, "nonzero": len(mats), "symmetric": sym, "antisymmetric": asym,
                              "independent": rank}
    out["symmetric_total"] = _rank_mod_p(sym_rows)
    out["symmetric_space"], out["antisymmetric_space"] = 16 * 17 // 2, 16 * 15 // 2
    return out


def so10_weights(rep: str) -> List[Tuple[Fr, ...]]:
    """Weights of the 10 (+-e_i), the 16 (all (+-1/2)^5 with an even number of minus signs) and the
    45 (+-e_i +- e_j and five zeros) in the orthonormal basis of the Cartan subalgebra."""
    if rep == "10":
        return [tuple(Fr(s) if j == i else Fr(0) for j in range(5)) for i in range(5) for s in (1, -1)]
    if rep == "16":
        return [tuple(Fr(s, 2) for s in sg) for sg in itertools.product((1, -1), repeat=5)
                if sum(1 for s in sg if s < 0) % 2 == 0]
    if rep == "45":
        out = [tuple(Fr(0) for _ in range(5))] * 5
        for i, j in itertools.combinations(range(5), 2):
            for si, sj in itertools.product((1, -1), repeat=2):
                out.append(tuple(Fr(si) if t == i else (Fr(sj) if t == j else Fr(0)) for t in range(5)))
        return out
    raise ValueError(rep)


def so10_index_from_weights(rep: str) -> Fr:
    """Dynkin index T(R) = sum over weights of (w . e_1)^2, normalized to T(10) = 1."""
    def raw(r: str) -> Fr:
        return sum((w[0] ** 2 for w in so10_weights(r)), Fr(0))
    return raw(rep) / raw("10")


def so10_cubic_anomaly(rep: str) -> Fr:
    """Largest |sum_w w_a w_b w_c| over all a, b, c: the SO(10) cubic anomaly of rep (zero for every
    SO(10) representation; checked here for the 16)."""
    ws = so10_weights(rep)
    return max(abs(sum((w[a] * w[b] * w[c] for w in ws), Fr(0)))
               for a, b, c in itertools.combinations_with_replacement(range(5), 3))


def so10_family_bound(scalars: Sequence[Tuple[int, str]]) -> Dict[str, Any]:
    """Which family numbers SO(10) allows. Anomalies: none (the 16 is anomaly-free), so any N_f.
    Asymptotic freedom of the SO(10) coupling with the chain's scalars: b = -(11/3) C2(45)
    + (2/3) T(16) N_f + sum over scalars (1/3 T complex, 1/6 T real) < 0. CP violation in the quark
    mixing needs (N_f - 1)(N_f - 2)/2 >= 1 phases (Kobayashi-Maskawa)."""
    t16, t45 = so10_index_from_weights("16"), so10_index_from_weights("45")
    t_s = sum(((Fr(1, 3) if kind == "complex" else Fr(1, 6)) * so10_decomposition_index(rep)[0]
               for rep, kind in scalars), Fr(0))
    rows = []
    for nf in range(1, 41):
        b = -Fr(11, 3) * t45 + Fr(2, 3) * t16 * nf + t_s
        phases = (nf - 1) * (nf - 2) // 2
        rows.append({"families": nf, "b_SO10": b, "asymptotically_free": b < 0, "ckm_phases": phases})
    allowed = [r["families"] for r in rows if r["asymptotically_free"] and r["ckm_phases"] >= 1]
    return {"T16": t16, "T45": t45, "scalar_sum": t_s, "rows": rows, "cubic_anomaly_16": so10_cubic_anomaly("16"),
            "allowed": allowed}


def planck_units() -> Dict[str, float]:
    """H1. Planck units from G, hbar, c, k_B: calculated once, here, and handed to every stage
    that needs the Planck scale (Parts H, J, L)."""
    x = _float_inputs()
    c, g, kb = x["c"], x["G"], x["k_B"]
    hbar = x["h"] / (2 * math.pi)
    gev = x["e_charge"] * 10 ** 9                     # J per GeV
    lp, mp_planck = math.sqrt(hbar * g / c ** 3), math.sqrt(hbar * c / g)
    return {"l_P_m": lp, "t_P_s": lp / c, "m_P_kg": mp_planck, "E_P_GeV": mp_planck * c ** 2 / gev,
            "T_P_K": mp_planck * c ** 2 / kb, "rho_P_kg_m3": c ** 5 / (hbar * g ** 2)}


# =============================================================================
# 6g. PART I: CAN ALPHA BE CALCULATED FROM THE OTHER NUMBERS?
# =============================================================================
# No accepted theory derives alpha. One established framework relates it to other
# measured numbers: grand unification. If the three gauge couplings meet at one
# scale, alpha(M_Z) follows from alpha_s(M_Z) and sin^2 theta_W(M_Z) alone. The
# script runs the couplings at one and two loops (coefficients computed from the
# field content and checked against the textbook matrices) and solves for the
# alpha at which all three meet. It does this for the Standard Model and for its
# minimal supersymmetric extension (MSSM). The MSSM's superpartner mass scale M_S
# is unknown, so it is scanned over its whole range, not chosen. alpha is never
# used: the measured value is only a comparison. Threshold corrections at M_S and
# at the unification scale are unknown and are not included.
def _rep_indices(field) -> Tuple[List[Fr], List[Fr]]:
    """S_i(R) times the dimension under the other groups (summed over copies), and C2_i(R)."""
    _, d3, d2, y, _, copies = field
    s = [GUT_NORM * y * y * d3 * d2, dynkin_fund(d2) * d3, dynkin_fund(d3) * d2]
    c = [GUT_NORM * y * y, casimir_fund(2, d2), casimir_fund(3, d3)]
    return [v * copies for v in s], c


def sm_two_loop_b() -> List[List[Fr]]:
    """Gauge two-loop coefficients b_ij (Machacek-Vaughn, gauge part) from the SM content."""
    ca = [Fr(0), su_n_casimirs(2)[0], su_n_casimirs(3)[0]]
    b = [[Fr(0)] * 3 for _ in range(3)]
    for i in range(3):
        b[i][i] -= Fr(34, 3) * ca[i] ** 2
    for f in SM_FIELDS:
        s, c = _rep_indices(f)
        for i in range(3):
            for j in range(3):
                if f[4] == "weyl":
                    b[i][j] += s[i] * (2 * c[j] + (Fr(10, 3) * ca[i] if i == j else 0))
                else:
                    b[i][j] += s[i] * (4 * c[j] + (Fr(2, 3) * ca[i] if i == j else 0))
    return b


MSSM_HIGGS = (("H_u", 1, 2, Fr(1, 2), "chiral", 1), ("H_d", 1, 2, Fr(-1, 2), "chiral", 1))


def mssm_b() -> Tuple[List[Fr], List[List[Fr]]]:
    """One- and two-loop gauge coefficients of a supersymmetric theory from its chiral superfields:
    b_i = -3 C_A + sum S(R);  b_ij = -6 C_A^2 delta_ij + sum S_i(R) [2 C_A delta_ij + 4 C2_j(R)]."""
    ca = [Fr(0), su_n_casimirs(2)[0], su_n_casimirs(3)[0]]
    chiral = [f for f in SM_FIELDS if f[4] == "weyl"] + list(MSSM_HIGGS)
    b1 = [-3 * ca[i] for i in range(3)]
    b2 = [[Fr(0)] * 3 for _ in range(3)]
    for i in range(3):
        b2[i][i] -= 6 * ca[i] ** 2
    for f in chiral:
        s, c = _rep_indices(f)
        for i in range(3):
            b1[i] += s[i]
            for j in range(3):
                b2[i][j] += s[i] * (4 * c[j] + (2 * ca[i] if i == j else 0))
    return b1, b2


def _gauge_rhs(inv: List[float], b1: List[float], b2: List[List[float]], loops: int) -> List[float]:
    """d(1/alpha_i)/d ln mu = -b_i/(2 pi) - sum_j b_ij alpha_j / (8 pi^2)."""
    alphas = [1 / v for v in inv]
    out = []
    for i in range(3):
        d = -b1[i] / (2 * math.pi)
        if loops == 2:
            d -= sum(b2[i][j] * alphas[j] for j in range(3)) / (8 * math.pi ** 2)
        out.append(d)
    return out


def unification_mismatch(inv_alpha_em: float, s2: float, alpha_s: float, mz: float, m_s: float,
                         loops: int, step: float) -> Tuple[float, float, float]:
    """Run 1/alpha_i up; where 1/alpha_1 = 1/alpha_2, return (1/alpha_3 - 1/alpha_1, M_GUT, alpha_GUT)."""
    sm1 = [float(v) for v in sm_gauge_b()]
    sm2 = [[float(v) for v in r] for r in sm_two_loop_b()]
    ms1_f, ms2_f = mssm_b()
    ms1 = [float(v) for v in ms1_f]
    ms2 = [[float(v) for v in r] for r in ms2_f]
    ca = [0, float(su_n_casimirs(2)[0]), float(su_n_casimirs(3)[0])]
    inv = [float(GUT_NORM) * (1 - s2) * inv_alpha_em, s2 * inv_alpha_em, 1 / alpha_s]
    t, t_s = math.log(mz), math.log(m_s)
    switched = m_s <= mz
    if switched:   # MS-bar -> DR-bar at the start
        inv = [inv[i] - ca[i] / (12 * math.pi) for i in range(3)]
    prev = None
    while t < math.log(mz) + 60:
        if not switched and t + step >= t_s:
            h = t_s - t
            if h > 0:
                inv = _rk4(lambda v: _gauge_rhs(v, sm1, sm2, loops), inv, h)
            t = t_s
            inv = [inv[i] - ca[i] / (12 * math.pi) for i in range(3)]
            switched = True
            continue
        b1, b2 = (ms1, ms2) if switched else (sm1, sm2)
        new = _rk4(lambda v: _gauge_rhs(v, b1, b2, loops), inv, step)
        d_old, d_new = inv[0] - inv[1], new[0] - new[1]
        if d_old > 0 >= d_new:
            f = d_old / (d_old - d_new)
            cross = [a + f * (b - a) for a, b in zip(inv, new)]
            return cross[2] - cross[0], math.exp(t + f * step), 1 / cross[0]
        inv, t = new, t + step
        if any(v <= 0 for v in inv):
            break
    return math.nan, math.nan, math.nan


def predict_alpha(s2: float, alpha_s: float, mz: float, m_s: float, loops: int) -> Dict[str, float]:
    """The 1/alpha(M_Z) at which all three couplings meet (secant iteration on the mismatch)."""
    step = num("unif_step")
    lo, hi = num("unif_bracket_lo"), num("unif_bracket_hi")
    f_lo = unification_mismatch(lo, s2, alpha_s, mz, m_s, loops, step)[0]
    f_hi = unification_mismatch(hi, s2, alpha_s, mz, m_s, loops, step)[0]
    if not (f_lo * f_hi < 0):
        return {"inv_alpha": math.nan, "M_GUT": math.nan, "alpha_GUT": math.nan}
    root, side = lo, 0
    for _ in range(int(num("unif_iterations"))):          # Illinois variant of regula falsi
        mid = hi - f_hi * (hi - lo) / (f_hi - f_lo)
        f_mid = unification_mismatch(mid, s2, alpha_s, mz, m_s, loops, step)[0]
        if abs(mid - root) < num("unif_tol"):
            root = mid
            break
        root = mid
        if (f_mid < 0) == (f_lo < 0):
            lo, f_lo = mid, f_mid
            if side == -1:
                f_hi /= 2
            side = -1
        else:
            hi, f_hi = mid, f_mid
            if side == 1:
                f_lo /= 2
            side = 1
    _, m_gut, a_gut = unification_mismatch(root, s2, alpha_s, mz, m_s, loops, step)
    return {"inv_alpha": root, "M_GUT": m_gut, "alpha_GUT": a_gut}


def alpha_from_unification() -> Dict[str, Any]:
    x = _float_inputs()
    s2, s2_sig = x["s2_hat_Z"], sig("s2_hat_Z")
    a_s, a_s_sig, mz = x["alpha_s_MZ"], sig("alpha_s_MZ"), x["M_Z"]
    out: Dict[str, Any] = {"rows": []}
    # scan M_S from M_Z up to the scale where pure-SM couplings, forced to unify, meet (one loop):
    # above it there is no supersymmetric range left and every row is the SM row
    m12 = predict_alpha(s2, a_s, mz, mz * 10 ** 30, 1)["M_GUT"]
    n_pts = int(num("unif_grid_points"))
    grid = [mz * (m12 / mz) ** (k / (n_pts - 1)) for k in range(n_pts)] + [math.inf]
    out["scan_top_GeV"] = m12
    for m_s in grid:
        row: Dict[str, Any] = {"M_S": m_s}
        for loops in (1, 2):
            ms_eff = m_s if math.isfinite(m_s) else mz * 10 ** 30   # beyond M_GUT: pure SM
            c = predict_alpha(s2, a_s, mz, ms_eff, loops)
            if loops == 2:
                var = 0.0
                for name, val, sg in (("s2", s2, s2_sig), ("as", a_s, a_s_sig)):
                    p = predict_alpha(s2 + sg if name == "s2" else s2, a_s + sg if name == "as" else a_s,
                                      mz, ms_eff, loops)["inv_alpha"]
                    var += (p - c["inv_alpha"]) ** 2
                c["sigma_inputs"] = math.sqrt(var)
            row[f"loop{loops}"] = c
        out["rows"].append(row)
    out["measured_inv_alpha_MZ"] = x["alpha_em_inv_MZ"]
    out["measured_sigma"] = sig("alpha_em_inv_MZ")
    # read backwards: the superpartner scale at which the two-loop prediction equals the measurement
    def gap(log_ms: float, s2v: float = s2, asv: float = a_s, target: float = x["alpha_em_inv_MZ"]) -> float:
        return predict_alpha(s2v, asv, mz, math.exp(log_ms), 2)["inv_alpha"] - target
    lo, hi = math.log(mz), math.log(m12)
    if gap(lo) * gap(hi) < 0:
        for _ in range(int(num("unif_iterations"))):
            mid = (lo + hi) / 2
            if (gap(mid) > 0) == (gap(lo) > 0):
                lo = mid
            else:
                hi = mid
        l_ms = (lo + hi) / 2
        h = num("unif_ms_deriv_step")
        slope = (gap(l_ms + h) - gap(l_ms - h)) / (2 * h)            # d(1/alpha)/d ln M_S
        d_s2 = (gap(l_ms, s2v=s2 + s2_sig) - gap(l_ms)) / slope
        d_as = (gap(l_ms, asv=a_s + a_s_sig) - gap(l_ms)) / slope
        sig_ln = math.hypot(d_s2, d_as)
        at_ms = predict_alpha(s2, a_s, mz, math.exp(l_ms), 2)
        out["M_S_for_measured_alpha"] = {"M_S_GeV": math.exp(l_ms), "ln_sigma": sig_ln,
                                         "M_GUT_GeV": at_ms["M_GUT"], "alpha_GUT": at_ms["alpha_GUT"],
                                         "low_GeV": math.exp(l_ms - sig_ln), "high_GeV": math.exp(l_ms + sig_ln),
                                         "slope_per_efold": slope}
    return out


# =============================================================================
# 6h. PART J: CAN THE YUKAWA COUPLINGS BE CALCULATED FROM THE OTHER NUMBERS?
# =============================================================================
# No accepted theory gives the Yukawa couplings. Two established ideas relate them:
#   * grand unification puts quarks and leptons in one multiplet, which fixes
#     quark/lepton mass ratios at the unification scale by group theory
#     (minimal SU(5): m_b = m_tau, m_s = m_mu, m_d = m_e; Georgi-Jarlskog with a
#     45-dimensional Higgs: m_s = m_mu/3, m_d = 3 m_e);
#   * a large top coupling at high scales is driven by running to an infrared
#     quasi-fixed point, set by the gauge couplings (Pendleton-Ross, Hill).
# Unknowns (the unification scale, the MSSM's tan(beta) and its superpartner
# scale) are scanned or taken from Part I; nothing is fitted.
PERTURBATIVE_LIMIT = math.sqrt(4 * math.pi)   # a coupling above sqrt(4 pi) is not perturbative


def lepton_masses_gev() -> Dict[str, float]:
    x = _float_inputs()
    me = x["m_e"] * x["c"] ** 2 / (x["e_charge"] * 10 ** 9)
    return {"e": me, "mu": x["m_mu_MeV"] / 1000, "tau": x["m_tau_MeV"] / 1000}


def lepton_running_mass(pole: float, mu: float, alpha: float) -> float:
    """One-loop QED: m(m) = M / (1 + alpha/pi), then d ln m / d ln mu = -3 alpha/(2 pi) (charge 1)."""
    m_m = pole / (1 + alpha / math.pi)
    return m_m * (mu / m_m) ** (-3 * alpha / (2 * math.pi))


def _pair_gauge_coeffs(left, right) -> Tuple[float, float, float]:
    """16 pi^2 d ln y/d ln mu contains -c_i g_i^2 with c_i = 3 [C2_i(left) + C2_i(right)] (SM)."""
    return (float(3 * GUT_NORM * (left[3] ** 2 + right[3] ** 2)),
            float(3 * (casimir_fund(2, left[2]) + casimir_fund(2, right[2]))),
            float(3 * (casimir_fund(3, left[1]) + casimir_fund(3, right[1]))))


def _susy_gauge_coeffs(fields) -> Tuple[float, float, float]:
    """MSSM: 16 pi^2 d ln y/d ln mu contains -2 sum over the three fields of C2_i g_i^2."""
    return (float(2 * sum(GUT_NORM * f[3] ** 2 for f in fields)),
            float(2 * sum(casimir_fund(2, f[2]) for f in fields)),
            float(2 * sum(casimir_fund(3, f[1]) for f in fields)))


def _fields() -> Dict[str, Any]:
    named = {f[0]: f for f in SM_FIELDS}
    named.update({f[0]: f for f in MSSM_HIGGS})
    return named


def yukawa_rhs(model: str):
    """Right-hand side for (g1, g2, g3, y_t, y_b, y_tau) in d/d ln mu, one loop."""
    f = _fields()
    k = 16 * math.pi ** 2
    nc = float(su_n_casimirs(3)[0])
    if model == "SM":
        gb = [float(v) for v in sm_gauge_b()]
        ct = _pair_gauge_coeffs(f["Q"], f["u^c"])
        cb = _pair_gauge_coeffs(f["Q"], f["d^c"])
        cl = _pair_gauge_coeffs(f["L"], f["e^c"])
        split = float(YUKAWA_SPLIT)

        def rhs(v: List[float], nf: int) -> List[float]:
            g1, g2, g3, yt, yb, yl = v
            y2 = nc * yt ** 2 + nc * yb ** 2 + yl ** 2
            gs = (g1 ** 2, g2 ** 2, g3 ** 2)
            return [gb[0] * g1 ** 3 / k, gb[1] * g2 ** 3 / k, gb[2] * g3 ** 3 / k,
                    yt * (split * (yt ** 2 - yb ** 2) + y2 - sum(c * g for c, g in zip(ct, gs))) / k,
                    yb * (split * (yb ** 2 - yt ** 2) + y2 - sum(c * g for c, g in zip(cb, gs))) / k,
                    yl * (split * yl ** 2 + y2 - sum(c * g for c, g in zip(cl, gs))) / k]
        return rhs
    gb = [float(v) for v in mssm_b()[0]]
    ct = _susy_gauge_coeffs((f["H_u"], f["Q"], f["u^c"]))
    cb = _susy_gauge_coeffs((f["H_d"], f["Q"], f["d^c"]))
    cl = _susy_gauge_coeffs((f["H_d"], f["L"], f["e^c"]))
    # anomalous dimensions: a superpotential term with N invariant terms gives each field
    # (N / its number of components) x y^2
    dims = {"H_u": 2, "H_d": 2, "Q": 6, "u^c": 3, "d^c": 3, "L": 2, "e^c": 1}
    terms = {"t": ("H_u", "Q", "u^c", 6), "b": ("H_d", "Q", "d^c", 6), "l": ("H_d", "L", "e^c", 2)}

    def rhs(v: List[float], nf: int) -> List[float]:
        g1, g2, g3, yt, yb, yl = v
        y = {"t": yt, "b": yb, "l": yl}
        gam = {name: 0.0 for name in dims}
        for key, (a, b, c, n) in terms.items():
            for fld in (a, b, c):
                gam[fld] += n / dims[fld] * y[key] ** 2
        gs = (g1 ** 2, g2 ** 2, g3 ** 2)
        out = [gb[0] * g1 ** 3 / k, gb[1] * g2 ** 3 / k, gb[2] * g3 ** 3 / k]
        for key, cc in (("t", ct), ("b", cb), ("l", cl)):
            a, b, c, _ = terms[key]
            out.append(y[key] * (gam[a] + gam[b] + gam[c] - sum(ci * g for ci, g in zip(cc, gs))) / k)
        return out
    return rhs


# =============================================================================
# 6b. PART K: THE HIGGS MASS IN THE MSSM, FROM THE SCALES OF PARTS I AND J
# =============================================================================
# Effective theory: the MSSM above M_S, the SM below. Convention V = (lambda/2) (H^dag H)^2,
# so m_h^2 = lambda v^2 at tree level.
def sm_higgs_rhs():
    """(g1, g2, g3, y_t, y_b, y_tau, lambda) in d/d ln mu, one loop (lambda adds nothing to
    the others at one loop). 16 pi^2 beta_lambda = 12 lambda^2 - 3 lambda (3 g^2 + g'^2)
    + 12 lambda y_t^2 - 12 y_t^4 + (3/4) [2 g^4 + (g^2 + g'^2)^2]."""
    base = yukawa_rhs("SM")
    gn = float(GUT_NORM)
    k = 16 * math.pi ** 2

    def rhs(v: List[float], nf: int) -> List[float]:
        out = base(v[:6], nf)
        g1, g2, _, yt, _, _, lam = v
        gp2, g22 = gn * g1 ** 2, g2 ** 2
        out.append((12 * lam ** 2 - 3 * lam * (3 * g22 + gp2) + 12 * lam * yt ** 2 - 12 * yt ** 4
                    + 3 * (2 * g22 ** 2 + (g22 + gp2) ** 2) / 4) / k)
        return out
    return rhs


# =============================================================================
# 6c. PART L: STANDARD MODEL CRITICALITY AT THE PLANCK SCALE (two-loop running)
# =============================================================================
# Convention of Buttazzo et al. 2013 (arXiv:1307.3536): V = lambda (|H|^2 - v^2/2)^2,
# m_h^2 = 2 lambda v^2 at tree level. Quoted two-loop coefficients (their appendix B,
# top Yukawa only at two loops; y_b and y_tau enter at one loop), in GUT normalization
# and d/d ln(mu^2), so each term below is (4 pi)^-4 x [coefficient]:
GAUGE_2L_YT = (Fr(17, 10), Fr(3, 2), Fr(2))             # -d_i y_t^2 in g_i^3 [...]


# top Yukawa: y_t [y_t^2 (c0 y_t^2 + c1 lambda + c2 g3^2 + c3 g2^2 + c4 g1^2) + c5 lambda^2
#                  + c6 g3^4 + c7 g2^4 + c8 g1^4 + c9 g3^2 g2^2 + c10 g3^2 g1^2 + c11 g2^2 g1^2]
YT_2L = (Fr(-12), Fr(-12), Fr(36), Fr(225, 16), Fr(393, 80), Fr(6), Fr(-108), Fr(-23, 4),
         Fr(1187, 600), Fr(9), Fr(19, 15), Fr(-9, 20))


# Higgs quartic, as (coefficient, powers of lambda, y_t^2, g3^2, g2^2, g1^2)
LAMBDA_2L = ((Fr(-156), 3, 0, 0, 0, 0), (Fr(-72), 2, 1, 0, 0, 0), (Fr(54), 2, 0, 0, 1, 0),
             (Fr(54, 5), 2, 0, 0, 0, 1), (Fr(-3, 2), 1, 2, 0, 0, 0), (Fr(40), 1, 1, 1, 0, 0),
             (Fr(45, 4), 1, 1, 0, 1, 0), (Fr(17, 4), 1, 1, 0, 0, 1), (Fr(-73, 16), 1, 0, 0, 2, 0),
             (Fr(1887, 400), 1, 0, 0, 0, 2), (Fr(117, 40), 1, 0, 0, 1, 1), (Fr(15), 0, 3, 0, 0, 0),
             (Fr(-16), 0, 2, 1, 0, 0), (Fr(-4, 5), 0, 2, 0, 0, 1), (Fr(-9, 8), 0, 1, 0, 2, 0),
             (Fr(-171, 200), 0, 1, 0, 0, 2), (Fr(63, 20), 0, 1, 0, 1, 1), (Fr(305, 32), 0, 0, 0, 3, 0),
             (Fr(-3411, 4000), 0, 0, 0, 0, 3), (Fr(-289, 160), 0, 0, 0, 2, 1), (Fr(-1677, 800), 0, 0, 0, 1, 2))


def sm_rge(loops: int):
    """(g1, g2, g3, y_t, y_b, y_tau, lambda) in d/d ln mu. One loop from the field content
    (Part J's Yukawa equations; lambda in this Part's convention), two loops from the
    quoted coefficients above plus the gauge b_ij from the field content, three loops (and
    the four-loop pure QCD term of g3) from LITERATURE["sm_beta_3loop"]."""
    base = yukawa_rhs("SM")
    gn = float(GUT_NORM)
    k = 16 * math.pi ** 2
    b2 = [[float(c) for c in row] for row in sm_two_loop_b()]
    dt = [float(c) for c in GAUGE_2L_YT]
    c = [float(v) for v in YT_2L]
    l2 = [(float(a), p) for a, *p in LAMBDA_2L]
    b3 = {key: [(lit_num(a), p) for a, *p in terms[1]] for key, terms in LITERATURE["sm_beta_3loop"]["value"].items()}
    g3_4 = lit_num(LITERATURE["g3_beta_4loop"]["value"])

    def rhs(v: List[float], nf: int) -> List[float]:
        g1, g2, g3, yt, _, _, lam = v
        out = base(v[:6], nf)
        a1, a2, a3, y2 = g1 ** 2, g2 ** 2, g3 ** 2, yt ** 2
        gp2 = gn * a1
        dl = (24 * lam ** 2 - 3 * lam * (3 * a2 + gp2) + 12 * lam * y2 - 6 * y2 ** 2
              + 3 * (2 * a2 ** 2 + (a2 + gp2) ** 2) / 8) / k
        if loops >= 2:
            for i, g in enumerate((g1, g2, g3)):
                out[i] += g ** 3 * (sum(b2[i][j] * a for j, a in enumerate((a1, a2, a3))) - dt[i] * y2) / k ** 2
            out[3] += yt * (y2 * (c[0] * y2 + c[1] * lam + c[2] * a3 + c[3] * a2 + c[4] * a1) + c[5] * lam ** 2
                            + c[6] * a3 ** 2 + c[7] * a2 ** 2 + c[8] * a1 ** 2 + c[9] * a3 * a2
                            + c[10] * a3 * a1 + c[11] * a2 * a1) / k ** 2
            # the quoted lambda coefficients are for d/d ln(mu^2): times 2 for d/d ln mu
            dl += 2 * sum(a * lam ** p[0] * y2 ** p[1] * a3 ** p[2] * a2 ** p[3] * a1 ** p[4]
                          for a, p in l2) / k ** 2
        if loops >= 3:
            pw = [[1.0, x, x * x, x ** 3, x ** 4] for x in (lam, y2, a3, a2, a1)]
            pl_, py_, p3_, p2_, p1_ = pw

            def bracket(key: str) -> float:
                return sum(a * pl_[p[0]] * py_[p[1]] * p3_[p[2]] * p2_[p[3]] * p1_[p[4]] for a, p in b3[key])
            # d g/d ln mu = (1/g) d g^2/d ln(mu^2), and the prefactor is g^4: g^3 [...]
            out[0] += g1 ** 3 * bracket("g1") / k ** 3
            out[1] += g2 ** 3 * bracket("g2") / k ** 3
            out[2] += g3 ** 3 * (bracket("g3") / k ** 3 + g3_4 * a3 ** 3 / k ** 4)
            out[3] += yt * bracket("yt") / k ** 3
            dl += 2 * bracket("lam") / k ** 3
        out.append(dl)
        return out
    return rhs


def sm_state_at_mt(overrides: Dict[str, float] | None = None, runner: "FlavourRunner | None" = None,
                   qcd_loops: int = 4) -> Tuple[float, float, float, List[float]]:
    """(m_t(m_t), v, M_t/m_t(m_t), [g1, g2, g3, y_t, y_b, y_tau]) at m_t(m_t), from the inputs
    (with optional changes, for propagating their errors). The one derivation of these
    couplings: pass a runner to reuse running that is already done."""
    if runner is None:
        runner = FlavourRunner(_float_inputs(overrides), int(num("rg_steps_per_efold")), qcd_loops)
    x = runner.x
    mt = runner.mt_msbar
    base = runner.ratios_at([mt])[mt]
    a_em, s2 = 1 / x["alpha_em_inv_MZ"], x["s2_hat_Z"]
    sm1 = [float(b) for b in sm_gauge_b()]
    k = 16 * math.pi ** 2
    lt = math.log(mt / x["M_Z"])
    g1 = math.sqrt(1 / (float(GUT_NORM) / (4 * math.pi * a_em / (1 - s2)) - 2 * sm1[0] / k * lt))
    g2 = math.sqrt(1 / (s2 / (4 * math.pi * a_em) - 2 * sm1[1] / k * lt))
    g3 = math.sqrt(4 * math.pi * base["alpha_s"])
    m_tau = lepton_running_mass(lepton_masses_gev()["tau"], mt, inp("alpha_em"))
    rt2 = math.sqrt(2)
    return mt, runner.v, x["M_t"] / mt, [g1, g2, g3, rt2 * mt / runner.v, rt2 * base["m_b"] / runner.v,
                                         rt2 * m_tau / runner.v]


def run_sm(state: List[float], mu0: float, mu1: float, loops: int, steps: int | None = None) -> List[float]:
    return integrate_ln_mu(state, mu0, mu1, sm_rge(loops), [], steps or int(num("rg_steps_per_efold")))


def _bracketed_root(f: Callable[[float], float], a: float, b: float, tol: float, iters: int) -> float:
    """Root of f in [a, b] with f(a), f(b) of opposite sign (Illinois false position)."""
    fa, fb = f(a), f(b)
    side = 0
    for _ in range(iters):
        c = b - fb * (b - a) / (fb - fa)
        fc = f(c)
        if abs(c - b) < tol * abs(c) or fc == 0:
            return c
        if (fc > 0) == (fb > 0):
            b, fb = c, fc
            if side == -1:
                fa /= 2
            side = -1
        else:
            a, fa = c, fc
            if side == 1:
                fb /= 2
            side = 1
    return c


def _lambda_at(state: List[float], lam0: float, mu0: float, mu1: float, loops: int,
               steps: int | None = None) -> float:
    """lambda(mu1); +inf if it runs into a Landau pole on the way."""
    try:
        out = run_sm(state + [lam0], mu0, mu1, loops, steps)[6]
    except OverflowError:
        return math.inf
    return out if math.isfinite(out) else math.inf


def critical_lambda(state: List[float], mt: float, mu: float, loops: int, steps: int | None = None,
                    guess: float | None = None) -> float:
    """The lambda(m_t) for which lambda(mu) = 0. Bracket: lambda = 0 (it runs negative) and the
    smallest of y_t^2 / 2^n, n = 1, 2, ..., above which lambda(mu) is positive; or, from a guess,
    guess (1 -+ crit_yt_step 2^n) until the sign changes."""
    steps = steps or int(num("crit_steps_per_efold"))

    def f(lam0: float) -> float:
        return _lambda_at(state, lam0, mt, mu, loops, steps)
    if guess:
        d = num("crit_yt_step")
        lo, hi = guess * (1 - d), guess * (1 + d)
        flo, fhi = f(lo), f(hi)
        while flo > 0 or fhi < 0:
            d *= 2
            if flo > 0:
                lo = guess * max(1 - d, 0)
                flo = f(lo)
            if fhi < 0:
                hi = guess * (1 + d)
                fhi = f(hi)
        return _bracketed_root(f, lo, hi, num("crit_tol"), int(num("crit_iterations")))
    lo, hi = 0, state[3] ** 2
    while f(hi / 2) > 0:
        hi /= 2
    def capped(lam0: float) -> float:
        return min(f(lam0), 1)                 # a Landau pole counts as "positive", finitely
    return _bracketed_root(capped, lo, hi, num("crit_tol"), int(num("crit_iterations")))


# --- one-loop matching of lambda and y_t to the pole masses (Buttazzo et al. 2013, appendix A,
# eqs. (89), (90), (93); M_b = M_tau = 0). Self-check: their mu dependence is the one-loop RGE.
def pv_a0(m2: float, mu2: float) -> float:
    """Finite part of A0: M^2 (1 - ln(M^2/mu^2))."""
    return 0 if m2 == 0 else m2 * (1 - math.log(m2 / mu2))


def _int_ln_abs(r: float) -> float:
    """int_0^1 ln|x - r| dx."""
    def f(t: float) -> float:
        return 0 if t == 0 else t * math.log(abs(t))
    return f(1 - r) + f(r) - 1


def pv_b0(p2: float, m12: float, m22: float, mu2: float) -> float:
    """Real part of the finite B0(p; M1, M2) = -int_0^1 ln[(x M1^2 + (1-x) M2^2 - x(1-x) p^2)/mu^2] dx,
    in closed form: the argument is the quadratic p^2 x^2 + (M1^2 - M2^2 - p^2) x + M2^2."""
    a, b, c = p2, m12 - m22 - p2, m22
    if a == 0:
        val = math.log(abs(c)) if b == 0 else math.log(abs(b)) + _int_ln_abs(-c / b)
    else:
        d = b * b - 4 * a * c
        if d >= 0:
            sq = math.sqrt(d)
            val = math.log(abs(a)) + _int_ln_abs((-b + sq) / (2 * a)) + _int_ln_abs((-b - sq) / (2 * a))
        else:
            u, w = -b / (2 * a), math.sqrt(-d) / (2 * a)

            def F(x: float) -> float:
                return (x - u) * math.log((x - u) ** 2 + w * w) - 2 * (x - u) + 2 * w * math.atan((x - u) / w)
            val = math.log(abs(a)) + F(1) - F(0)
    return math.log(mu2) - val


def lambda_one_loop(mh: float, mt: float, mw: float, mz: float, v: float, mu: float) -> float:
    """lambda^(1)(mu): lambda(mu) = M_h^2/(2 V^2) + this, V = (sqrt2 G_F)^(-1/2)."""
    h, t, w, z, m = mh * mh, mt * mt, mw * mw, mz * mz, mu * mu

    def A(x: float) -> float:
        return pv_a0(x, m)

    def B(p: float, x: float, y: float) -> float:
        return pv_b0(p, x, y, m)
    s = (3 * t * (h - 4 * t) * B(h, t, t) + 3 * h * A(t)
         + (h * h - 4 * h * z + 12 * z * z) / 4 * B(h, z, z) + h * (7 * w - 4 * z) / (2 * (z - w)) * A(z)
         + (h * h - 4 * h * w + 12 * w * w) / 2 * B(h, w, w) - 3 * h * w / (2 * (h - w)) * A(h)
         + h / 2 * (-11 + 3 * h / (h - w) - 3 * w / (z - w)) * A(w)
         + 9 * h * h / 4 * B(h, h, h) + (h * h + h * (z + 2 * w - 6 * t) - 8 * (z * z + 2 * w * w)) / 4)
    return s / (16 * math.pi ** 2 * v ** 4)


def yt_ew_one_loop(mh: float, mt: float, mw: float, mz: float, v: float, mu: float) -> float:
    """Electroweak part of y_t^(1)(mu) (eq. 93 without its g3^2 term; QCD is in the m_t conversion)."""
    h, t, w, z, m = mh * mh, mt * mt, mw * mw, mz * mz, mu * mu

    def A(x: float) -> float:
        return pv_a0(x, m)

    def B(p: float, x: float, y: float) -> float:
        return pv_b0(p, x, y, m)
    s = (-(h - 4 * t) * B(t, h, t)
         + (t * (80 * w * z - 64 * w * w - 7 * z * z) + 40 * w * z * z - 32 * w * w * z - 17 * z ** 3)
         / (9 * t * z) * B(t, t, z)
         + (t * w + t * t - 2 * w * w) / t * B(t, 0, w)
         + (3 * h / (h - w) + 2 * w / t + 3 * w / (w - z) - 10) * A(w) + (3 * w / (w - h) + 1) * A(h)
         + (36 * t * z - 56 * w * z + 64 * w * w - 17 * z * z) / (9 * t * z) * A(t)
         + (3 * w / (z - w) + (32 * w * w - 40 * w * z + 17 * z * z) / (9 * t * z) - 3) * A(z)
         + h / 2 - 3 * t - 9 * w + 7 * z / 18 + 64 * w * w / (9 * z))
    return mt / (math.sqrt(2) * v ** 3 * 16 * math.pi ** 2) * s


def higgs_mass_from_lambda(lam: float, mt: float, mw: float, mz: float, v: float, mu: float,
                           matched: bool, extra: Callable[[float], float] | None = None) -> float:
    """Invert lambda(mu) = M_h^2/(2V^2) [+ lambda^(1) [+ extra(M_h), the two-loop part]] for M_h."""
    tree = math.sqrt(2 * lam) * v
    if not matched:
        return tree

    def f(mh: float) -> float:
        return (mh * mh / (2 * v * v) + lambda_one_loop(mh, mt, mw, mz, v, mu)
                + (extra(mh) if extra else 0) - lam)
    lo, hi = tree, tree
    step = num("crit_yt_step")
    while f(lo) > 0:
        lo *= 1 - step
    while f(hi) < 0:
        hi *= 1 + step
    return _bracketed_root(f, lo, hi, num("crit_tol"), int(num("crit_iterations")))


def matched_couplings(overrides: Dict[str, float] | None, mh: float, matched: bool, qcd_loops: int = 4):
    """State at m_t(m_t) with y_t matched to the pole mass (QCD conversion of the script plus the
    one-loop electroweak part, which depends on M_h), and the mass inputs for the lambda matching."""
    mt, v, pole_ratio, st = sm_state_at_mt(overrides, qcd_loops=qcd_loops)
    x = _float_inputs(overrides)
    masses = (x["M_t"], x["M_W"], x["M_Z"])
    if matched:
        st = list(st)
        st[3] += yt_ew_one_loop(mh, masses[0], masses[1], masses[2], v, mt)
    return mt, v, pole_ratio, st, masses


def predict_higgs_mass(overrides: Dict[str, float] | None, mu: float, loops: int, matched: bool,
                       steps: int | None = None, mh_start: float | None = None) -> Dict[str, float]:
    """M_h from lambda(mu) = 0. With matching, y_t depends on M_h: iterate to the fixed point
    (from the tree-level answer, or from mh_start)."""
    mh = mh_start or 0
    lam = 0.0
    if not mh:
        mt, v, _, st, ms_ = matched_couplings(overrides, 0, False)
        lam = critical_lambda(st, mt, mu, loops, steps)
        mh = math.sqrt(2 * lam) * v
        if not matched:                  # tree level: that is the answer
            return {"m_h": mh, "lambda_mt": lam, "yt_mt": st[3]}
    for _ in range(int(num("crit_iterations")) if matched else 1):
        mt, v, _, st, ms_ = matched_couplings(overrides, mh, matched)
        # warm start from the last root (or the tree-level lambda of this M_h)
        lam = critical_lambda(st, mt, mu, loops, steps, guess=lam or mh * mh / (2 * v * v))
        new = higgs_mass_from_lambda(lam, ms_[0], ms_[1], ms_[2], v, mt, matched)
        done = abs(new - mh) < num("crit_tol") * mh
        mh = new
        if done:
            break
    return {"m_h": mh, "lambda_mt": lam, "yt_mt": st[3]}


def _fit_2loop(name: str, part: str, mh: float, mt: float) -> float:
    val = LITERATURE[name]["value"]
    c0, ch, ct = (lit_num(a) for a in val[part])
    return c0 + ch * (mh - lit_num(val["M_h0"])) + ct * (mt - lit_num(val["M_t0"]))


def lambda_two_loop(mh: float, mt_pole: float, g3: float) -> float:
    """lambda^(2)(mu = M_t): QCD and electroweak two-loop thresholds (LITERATURE)."""
    k2 = (16 * math.pi ** 2) ** 2
    return (g3 ** 2 * _fit_2loop("lambda_2loop_matching", "qcd", mh, mt_pole)
            + _fit_2loop("lambda_2loop_matching", "ew", mh, mt_pole)) / k2


def yt_two_loop(mh: float, mt_pole: float, g3: float) -> float:
    """The electroweak and mixed two-loop parts of y_t(mu = M_t) (LITERATURE)."""
    k2 = (16 * math.pi ** 2) ** 2
    return (_fit_2loop("yt_2loop_matching", "ew", mh, mt_pole)
            + g3 ** 2 * _fit_2loop("yt_2loop_matching", "qcd_ew", mh, mt_pole)) / k2


def lambda_three_loop_qcd(g3: float, v: float, mt_pole: float) -> float:
    """lambda^(3)(mu = M_t), its leading QCD part (LITERATURE); G_mu = 1/(sqrt2 V^2)."""
    e = LITERATURE["lambda_3loop_qcd"]["value"]
    g_mu = 1 / (math.sqrt(2) * v * v)
    bracket = sum(lit_num(c) * qcd_constant(t) for c, t in e["terms"])
    return lit_num(e["norm"]) * g3 ** 4 * g_mu ** 2 * mt_pole ** 4 / (16 * math.pi ** 2) ** 3 * bracket


def nnlo_state(overrides: Dict[str, float] | None, mh: float, loops: int, qcd_loops: int = 4):
    """(M_t, v, pole masses, [g1, g2, g3, y_t, y_b, y_tau] at mu = M_t) with two-loop matching:
    y_t from the QCD conversion (qcd_loops loops, in the flavour running) and the one-loop
    electroweak part at m_t(m_t) (Part L), run to mu = M_t, plus the two-loop electroweak and
    mixed parts."""
    mt, v, _, st, masses = matched_couplings(overrides, mh, True, qcd_loops)
    big_mt = masses[0]
    s_ = run_sm(list(st) + [mh * mh / (2 * v * v)], mt, big_mt, loops)[:6]
    s_[3] += yt_two_loop(mh, big_mt, s_[2])
    return big_mt, v, masses, s_


def lambda_nnlo(mh: float, masses: Tuple[float, float, float], v: float, g3: float, matching: int = 3) -> float:
    """lambda(mu = M_t) for a Higgs pole mass: tree + one loop + two loops (+ the leading QCD
    part of three loops)."""
    big_mt = masses[0]
    return (mh * mh / (2 * v * v) + lambda_one_loop(mh, big_mt, masses[1], masses[2], v, big_mt)
            + lambda_two_loop(mh, big_mt, g3) + (lambda_three_loop_qcd(g3, v, big_mt) if matching >= 3 else 0))


def smdr_offsets() -> Dict[str, float]:
    """SMDR's couplings at its reference point minus this script's (three-loop matching, four-loop
    QCD) at the same inputs: the electroweak and mixed higher-order thresholds this script lacks,
    plus its simpler electroweak inputs. Indices into the state: g1, g2, g3, y_t; and lambda."""
    c = LITERATURE["smdr_reference"]["value"]
    ins = {k: lit_num(v) for k, v in c["inputs"].items()}
    mh = ins.pop("M_h")
    big_mt, v, masses, st = nnlo_state(ins, mh, 3)
    q0 = lit_num(c["Q0"])
    st = run_sm(st + [lambda_nnlo(mh, masses, v, st[2], 3)], big_mt, q0, 3)
    ref = {k: lit_num(x) for k, x in c["couplings"].items()}
    return {"g1": ref["gp"] / math.sqrt(float(GUT_NORM)) - st[0], "g2": ref["g2"] - st[1],
            "g3": ref["g3"] - st[2], "y_t": ref["y_t"] - st[3], "lambda": ref["lambda"] - st[6],
            "ours": {"lambda": st[6], "y_t": st[3], "g3": st[2], "g2": st[1],
                     "gp": st[0] * math.sqrt(float(GUT_NORM))}, "smdr": ref}


def anchored_state(overrides: Dict[str, float] | None, mh: float, anchor: Dict[str, float] | None,
                   loops: int = 3):
    """(M_t, v, [g1, g2, g3, y_t, y_b, y_tau, lambda] at mu = M_t) for a Higgs pole mass, at Part L's
    central order: three-loop matching, four-loop QCD, shifted by SMDR's offsets if anchor."""
    big_mt, v, masses, s_ = nnlo_state(overrides, mh, loops)
    lam = lambda_nnlo(mh, masses, v, s_[2], 3)
    if anchor:
        s_ = [s_[0] + anchor["g1"], s_[1] + anchor["g2"], s_[2] + anchor["g3"], s_[3] + anchor["y_t"]] + s_[4:]
        lam += anchor["lambda"]
    return big_mt, v, list(s_) + [lam]


def predict_higgs_mass_nnlo(overrides: Dict[str, float] | None, mu: float, loops: int, mh_start: float,
                            matching: int = 3, qcd_loops: int = 4, steps: int | None = None,
                            anchor: Dict[str, float] | None = None) -> Dict[str, float]:
    """M_h from lambda(mu) = 0 with two- or three-loop matching at mu = M_t (iterated: y_t and
    the thresholds depend on M_h). With anchor (smdr_offsets()), the couplings at M_t are shifted
    by SMDR's offsets: its matching, carried to these inputs by this script's."""
    steps = steps or int(num("crit_steps_per_efold"))
    mh, lam, s_ = mh_start, 0.0, []
    for _ in range(int(num("crit_iterations"))):
        big_mt, v, masses, s_ = nnlo_state(overrides, mh, loops, qcd_loops)
        if anchor:
            s_ = [s_[0] + anchor["g1"], s_[1] + anchor["g2"], s_[2] + anchor["g3"], s_[3] + anchor["y_t"]] + s_[4:]
        lam = critical_lambda(s_, big_mt, mu, loops, steps, guess=lam or mh * mh / (2 * v * v))
        l3 = lambda_three_loop_qcd(s_[2], v, big_mt) if matching >= 3 else 0
        if anchor:
            l3 += anchor["lambda"]
        new = higgs_mass_from_lambda(lam, masses[0], masses[1], masses[2], v, big_mt, True,
                                     extra=lambda m: lambda_two_loop(m, big_mt, s_[2]) + l3)
        done = abs(new - mh) < num("crit_tol") * mh
        mh = new
        if done:
            break
    return {"m_h": mh, "lambda_Mt": lam, "yt_Mt": s_[3]}


def sm_criticality(planck_gev: float) -> Dict[str, Any]:
    """lambda(M_P) = 0 (Froggatt-Nielsen 1996; Shaposhnikov-Wetterich 2010): one condition at the
    Planck scale fixes m_h from the measured top mass and alpha_s. Both Planck masses (G only)."""
    out: Dict[str, Any] = {}
    m_red = planck_gev / math.sqrt(8 * math.pi)
    out["planck"] = {"M_P": planck_gev, "M_P_reduced": m_red}
    rows = []
    c_steps = int(num("crit_steps_per_efold"))
    for name, mu in (("M_P", planck_gev), ("M_P reduced", m_red)):
        for loops in (1, 2, 3):
            r = predict_higgs_mass(None, mu, loops, False, steps=c_steps if loops == 3 else None)
            rows.append({"scale": name, "mu": mu, "loops": loops, "matching": "tree", "matched": False, **r})
    out["tree_matching"] = [r for r in rows if r["scale"] == "M_P" and r["loops"] == 2][0]
    start = out["tree_matching"]["m_h"]
    for loops in (2, 3):              # one-loop matching at mu = m_t(m_t)
        rows.append({"scale": "M_P", "mu": planck_gev, "loops": loops, "matching": "one loop", "matched": True,
                     **predict_higgs_mass(None, planck_gev, loops, True, mh_start=start,
                                          steps=c_steps if loops == 3 else None)})
    for loops, matching, qcd, label in ((2, 2, 4, "two loops"), (3, 2, 3, "two loops, QCD 3"), (3, 2, 4, "two loops"),
                                        (2, 3, 4, "three loops"), (3, 3, 3, "three loops, QCD 3"),
                                        (3, 3, 4, "three loops")):
        r = predict_higgs_mass_nnlo(None, planck_gev, loops, start, matching, qcd)
        rows.append({"scale": "M_P", "mu": planck_gev, "loops": loops, "matching": label, "matched": True,
                     "lambda_mt": r["lambda_Mt"], **r})
    out["rows"] = rows

    def row(loops: int, matching: str) -> Dict[str, Any]:
        return [r for r in rows if r["scale"] == "M_P" and r["loops"] == loops and r["matching"] == matching][0]
    out["row"] = {f"{lp}L/{m}": row(lp, m) for lp, m in ((1, "tree"), (2, "tree"), (3, "tree"), (2, "one loop"),
                                                          (3, "one loop"), (2, "two loops"), (3, "two loops"),
                                                          (3, "two loops, QCD 3"), (2, "three loops"),
                                                          (3, "three loops, QCD 3"), (3, "three loops"))}
    out["two_loop_one_loop"] = row(2, "one loop")         # two-loop running, one-loop matching
    anchor = smdr_offsets()
    out["smdr"] = anchor
    r = predict_higgs_mass_nnlo(None, planck_gev, 3, row(3, "three loops")["m_h"], 3, 4, anchor=anchor)
    rows.append({"scale": "M_P", "mu": planck_gev, "loops": 3, "matching": "SMDR-anchored", "matched": True,
                 "lambda_mt": r["lambda_Mt"], **r})
    out["row"]["3L/SMDR-anchored"] = rows[-1]
    central = rows[-1]
    # input errors: M_t and alpha_s dominate; M_W enters only through the matching
    var = {}
    for name in ("M_t", "alpha_s_MZ", "M_W"):
        var[name] = predict_higgs_mass_nnlo({name: inp(name) + sig(name)}, planck_gev, 3,
                                            central["m_h"], 3, anchor=anchor)["m_h"] - central["m_h"]
    out["sigma_inputs"] = var
    out["sigma_total"] = math.sqrt(sum(d ** 2 for d in var.values()))
    out["central"] = central
    # both conditions at once, lambda(M_P) = 0 and beta_lambda(M_P) = 0: solve for lambda(m_t) and y_t(m_t)
    # (at two-loop running and one-loop matching)
    central = out["two_loop_one_loop"]
    mt, v, pole_ratio, st, masses = matched_couplings(None, central["m_h"], True)
    rhs2 = sm_rge(2)

    def beta_at_crit(yt0: float) -> Tuple[float, float]:
        s = list(st)
        s[3] = yt0
        lam = critical_lambda(s, mt, planck_gev, 2, guess=central["lambda_mt"])
        top = run_sm(s + [lam], mt, planck_gev, 2, int(num("crit_steps_per_efold")))
        return rhs2(top, 6)[6], lam
    # bracket in y_t: step from the measured value towards smaller |beta_lambda| until it changes sign
    step = num("crit_yt_step")
    y0, b0 = st[3], beta_at_crit(st[3])[0]
    y1, b1 = y0 * (1 + step), beta_at_crit(y0 * (1 + step))[0]
    sgn = 1 if abs(b1) < abs(b0) else -1
    while (b1 > 0) == (b0 > 0):
        y0, b0 = y1, b1
        step *= 2
        y1 = st[3] * (1 + sgn * step)
        b1 = beta_at_crit(y1)[0]
    yt_c = _bracketed_root(lambda y: beta_at_crit(y)[0], y0, y1, num("crit_tol"), int(num("crit_iterations")))
    lam_c = beta_at_crit(yt_c)[1]
    # translate (y_t, lambda) at m_t(m_t) back to pole masses: y_t = sqrt2 M_t/(r v) + y_t^EW(M_h, M_t),
    # r = M_t/m_t(m_t) of the measured top (QCD), and lambda = M_h^2/(2 v^2) + lambda^(1)(M_h, M_t)
    mh_c, mtp_c = central["m_h"], masses[0]
    for _ in range(int(num("crit_iterations"))):
        def g(mtp: float) -> float:
            return math.sqrt(2) * mtp / (pole_ratio * v) + yt_ew_one_loop(mh_c, mtp, masses[1], masses[2], v, mt) - yt_c
        lo, hi = mtp_c * (1 - step), mtp_c * (1 + step)
        mtp_new = _bracketed_root(g, lo, hi, num("crit_tol"), int(num("crit_iterations")))
        mh_new = higgs_mass_from_lambda(lam_c, mtp_new, masses[1], masses[2], v, mt, True)
        done = abs(mh_new - mh_c) < num("crit_tol") * mh_c and abs(mtp_new - mtp_c) < num("crit_tol") * mtp_c
        mh_c, mtp_c = mh_new, mtp_new
        if done:
            break
    out["double"] = {"yt_mt": yt_c, "lambda_mt": lam_c, "m_h": mh_c, "M_t": mtp_c}
    out["buttazzo"] = buttazzo_checks()
    out["qcd_checks"] = qcd_checks()
    out["state_mt"] = (mt, v, masses)
    return out


def qcd_checks() -> Dict[str, float]:
    """The quoted four-loop QCD coefficients against published numbers (LITERATURE["check_rundec"])."""
    c = LITERATURE["check_rundec"]["value"]
    steps = int(num("rg_steps_per_efold"))

    def run5(loops: int, mu: float) -> float:          # five flavours, exact integration
        beta = qcd_beta_pi(5, loops)
        return integrate_ln_mu([lit_num(c["alpha_MZ"])], lit_num(c["M_Z"]), mu,
                               lambda v, nf: [-2 * math.pi * sum(b * (v[0] / math.pi) ** (i + 2)
                                                                  for i, b in enumerate(beta))], [], steps)[0]
    out = {"alpha_Mb_4L": run5(4, lit_num(c["M_b"])), "alpha_1GeV_3L": run5(3, 1), "alpha_1GeV_4L": run5(4, 1)}
    out["dev_alpha_Mb"] = abs(out["alpha_Mb_4L"] / lit_num(c["alpha_Mb_4L"]) - 1)
    out["dev_alpha_1GeV"] = max(abs(out["alpha_1GeV_3L"] - lit_num(c["alpha_1GeV_3L"])),
                                abs(out["alpha_1GeV_4L"] - lit_num(c["alpha_1GeV_4L"])))
    dev_g = 0.0                                          # coefficient of each power of n_f
    for key in ("gamma2", "gamma3"):
        e = LITERATURE["qcd_gamma_3_4loop"]["value"][key]
        for k, want in enumerate(c[key]):
            got = lit_num(e["norm"]) * sum(lit_num(a) * qcd_constant(z) for a, p, z in e["terms"] if p == k)
            dev_g = max(dev_g, abs(got / lit_num(want) - 1))
    out["dev_gamma"] = dev_g
    out["dev_B4"] = abs(qcd_constant("B4") - lit_num(c["B4"]))
    al_f = lit_num(c["alpha_Mb_4L"])
    out["dev_roundtrip"] = abs(alpha_up(al_f * decoupling_g2(al_f, 4, 4), 4, 4) / al_f - 1)
    return out


def buttazzo_checks() -> Dict[str, float]:
    """Reproduce Buttazzo et al. 2013 with the quoted coefficients: (1) their couplings at M_t run
    to M_Pl at three loops (and at two, which must miss); (2) lambda(M_t) and y_t(M_t) from their
    inputs through this script's matching."""
    c = LITERATURE["check_buttazzo"]["value"]
    at, pl = {k: lit_num(v) for k, v in c["at_Mt"].items()}, {k: lit_num(v) for k, v in c["at_MPl"].items()}
    inputs = {k: lit_num(v) for k, v in c["inputs"].items()}
    g1 = at["gY"] / math.sqrt(float(GUT_NORM))
    st = [g1, at["g2"], at["g3"], at["y_t"], 0.0, 0.0, at["lambda"]]
    out: Dict[str, float] = {}
    for loops in (2, 3):
        top = run_sm(st, inputs["M_t"], lit_num(c["M_Pl"]), loops, int(num("crit_steps_per_efold")))
        out[f"dev_{loops}L"] = max(abs(top[i] - pl[k]) for i, k in ((0, "g1"), (1, "g2"), (2, "g3"),
                                                                     (3, "y_t"), (6, "lambda")))
    mh = inputs.pop("M_h")
    # at the paper's own order: two-loop matching, QCD (running, top mass) at three loops
    big_mt, v, masses, s_ = nnlo_state(inputs, mh, 3, qcd_loops=3)
    out["lambda_Mt"], out["yt_Mt"] = lambda_nnlo(mh, masses, v, s_[2], 2), s_[3]
    out["dev_lambda"], out["dev_yt"] = abs(out["lambda_Mt"] - at["lambda"]), abs(out["yt_Mt"] - at["y_t"])
    out["lambda_th"], out["yt_th"] = lit_num(c["lambda_th"]), lit_num(c["yt_th"])
    # their linear lambda(M_Pl) = 0, solved for M_h at this script's M_t and alpha_s
    lm = {k: lit_num(v) for k, v in c["lambda_MPl"].items()}
    lam_pl = (lm["l0"] + lm["lt"] * (inp("M_t") - lit_num(c["inputs"]["M_t"]))
              + lm["la"] * (inp("alpha_s_MZ") - lit_num(c["inputs"]["alpha_s_MZ"])) / lm["alpha_step"])
    out["mh_linear"] = mh - lam_pl / lm["lh"]
    out["mh_linear_tol"] = out["lambda_th"] / lit_num(c["dlambda_Mt_dMh"])     # their theory error, in GeV
    return out


# =============================================================================
# 6i. PART M: WHICH HIGH-ENERGY HYPOTHESIS SURVIVES EVERY CONDITION AT ONCE?
# =============================================================================
# The field content above the electroweak scale is not fixed by the inputs, so it
# is not chosen: every hypothesis is run against every combination of the
# conditions the other parts impose, and the data decide. Conditions:
#   U  gauge unification         predicts 1/alpha(M_Z)        (measured input)
#   B  b-tau unification         predicts y_b/y_tau = 1 at M_GUT (SM: where g1 = g2)
#   H  Higgs mass                SM: lambda(M_P) = 0 (Part L); MSSM: matching at M_S
# The MSSM has three unknowns (M_S, tan beta, the stop mixing X_t). They are scanned
# and the smallest chi^2 is found only to decide survival, as in Part C: the point
# is never reported or used. X_t enters only the stop threshold, and m_h rises with
# it, so for X_t in [0, sqrt12] m_h covers exactly [m_h(X_t = 0), m_h(X_t^2 = 6 M_S^2)].
# Every MSSM point must keep its Yukawa couplings perturbative up to M_GUT, the scale where
# the three gauge couplings meet for that M_S; b-tau unification is tested there (as in Part J).
# Errors, two ways, so each verdict is bracketed:
#   inputs           the measured inputs' errors only: the strongest exclusion
#   inputs + theory  plus, for every ingredient, the change from the last order the script
#                    calculates to the order below it (running: 2 loops vs 1; low-scale
#                    matching: one loop vs tree). The next order is usually much smaller
#                    than the last step, so this is the weakest exclusion.
# Not estimated: the two-loop stop threshold (the code has only the one-loop one, which is
# the leading effect, not a correction), GUT and superpartner thresholds of unification.
JOINT_CONDITIONS = ("U", "B", "H")


def _joint_verdict(chi2: float, n_cond: int, n_par: int) -> Dict[str, Any]:
    dof = n_cond - n_par
    if dof >= 1:
        p = chi2_pvalue(chi2, dof)
        n_sig = pvalue_to_sigma(p) if p > 0 else math.sqrt(chi2)     # beyond float range: asymptotic
    else:                            # no prediction: how far the data lie outside what it can reach
        n_sig = math.sqrt(max(chi2, 0.0))
    return {"chi2": chi2, "dof": dof, "n_sigma": n_sig, "survives": n_sig <= num("survival_sigma"),
            "predicts": dof >= 1}


# =============================================================================
# 6k. SHARED HELPERS FOR PARTS N, O, P
# =============================================================================
def _propagate(f: Callable[[Dict[str, float]], float], names: Sequence[str]) -> float:
    """Input-induced error of f(x): central differences, each input moved by its own sigma."""
    v2 = 0.0
    for name in names:
        s_ = sig(name)
        if s_ == 0:
            continue
        hi = f(_float_inputs({name: inp(name) + s_}))
        lo = f(_float_inputs({name: inp(name) - s_}))
        v2 += ((hi - lo) / 2) ** 2
    return math.sqrt(v2)


def _mev_per_kg(x: Dict[str, float]) -> float:
    return x["c"] ** 2 / (x["e_charge"] * 10 ** 6)


# =============================================================================
# 6m. PART O: THE STRONG CP ANGLE THETA-BAR
# =============================================================================
# QCD allows a term theta (g^2/32 pi^2) G G~ that violates P and CP. Only the combination
#   theta-bar = theta - arg det(M_u M_d)
# is physical: a chiral rotation of the quarks moves phase between the two pieces. The
# Standard Model gives it no value. It would give the neutron an electric dipole moment:
#   O1. d_n from theta-bar, calculated with the leading chiral logarithm (Crewther, Di Vecchia,
#       Veneziano, Witten 1979): theta-bar makes a CP-odd pion-nucleon coupling g0, fixed at
#       leading order by the strong part of the neutron-proton mass difference,
#         g0 = delta m_N m* theta / (m-bar eps),  eps = (m_d - m_u)/(m_d + m_u),
#         m* = m_u m_d m_s / (m_s (m_u + m_d) + m_u m_d)   (de Vries et al. 2015, eq. 33),
#       and the pion loop gives d_n = e g_piNN g0/(2 F_pi) ln(m_N/m_pi) / (4 pi^2 m_N),
#       with g_piNN = g_A m_N / F_pi (Goldberger-Treiman). The measured limit on d_n then
#       bounds theta-bar. The chiral log has an unknown counterterm beside it, so the
#       coefficient is compared with the full calculations (LITERATURE).
#   O2. The proposed explanations, each tested:
#       a massless up quark (theta-bar would be unphysical): against the measured m_u;
#       the axion (Peccei-Quinn): theta-bar relaxes to zero, but the decay constant f_a is
#       new; m_a f_a is calculated (leading-order chiral perturbation theory);
#       parity (Hermitian mass matrices by symmetry, theta = 0 by P): arg det M is 0 or pi.
#   O3. Can the Standard Model's own CP violation feed theta-bar? Only through the flavour
#       invariant Im det[H_u, H_d], whose size is calculated.
def theta_coefficient(x: Dict[str, float]) -> Dict[str, float]:
    """d_n per unit theta-bar from the chiral logarithm, in e cm; every factor from inputs."""
    hbar_c_mev_cm = x["h"] / (2 * math.pi) * x["c"] / (x["e_charge"] * 10 ** 6) * 100
    m_n = x["m_n"] * _mev_per_kg(x)
    f_pi = x["f_pi_MeV"] / math.sqrt(2)
    mu_, md_, ms_ = x["m_u"], x["m_d"], x["m_s"]
    eps = (md_ - mu_) / (md_ + mu_)
    mbar = (mu_ + md_) / 2
    mstar = mu_ * md_ * ms_ / (ms_ * (mu_ + md_) + mu_ * md_)
    g0 = x["delta_mN_QCD_MeV"] * mstar / (mbar * eps)            # MeV per unit theta-bar
    gbar = g0 / (2 * f_pi)                                        # the CP-odd pi-N coupling
    g_pinn = x["g_A"] * m_n / f_pi
    log = math.log(m_n / x["m_pi_MeV"])
    dn = g_pinn * gbar * log / (4 * math.pi ** 2 * m_n) * hbar_c_mev_cm
    return {"eps": eps, "m_star_GeV": mstar, "g0_MeV": g0, "gbar": gbar, "g_piNN": g_pinn,
            "chiral_log": log, "d_n_per_theta": dn, "F_pi_MeV": f_pi}


def axion_mass_times_fa(x: Dict[str, float]) -> float:
    """m_a f_a = sqrt(z)/(1 + z) m_pi F_pi at leading order, z = m_u/m_d; in MeV^2."""
    z = x["m_u"] / x["m_d"]
    return math.sqrt(z) / (1 + z) * x["m_pi0_MeV"] * x["f_pi_MeV"] / math.sqrt(2)


# =============================================================================
# 6n. PART P: NEUTRINO MASSES AND MIXING
# =============================================================================
# Oscillations measure two mass-squared differences and the PMNS matrix (three angles and a
# Dirac phase, delta). Not measured: the lightest mass m_0, the ordering (normal: m1 < m2 <
# m3; inverted: m3 < m1 < m2), two Majorana phases if neutrinos are their own antiparticles,
# and the origin of the masses. Each unknown is scanned, never set:
#   P1. the spectrum against m_0 (from 0 up): the smallest possible sum of the masses in each
#       ordering, against the cosmological limits (which assume the same flat LambdaCDM as
#       Part A), and the neutrinos' share of Omega_m, calculated from T_CMB;
#   P2. the beta-decay mass m_beta = sqrt(sum |U_ei|^2 m_i^2) against KATRIN;
#   P3. the double-beta mass m_bb = |sum U_ei^2 m_i|: with the two free phases its exact band is
#       [max(0, 2 max c - sum c), sum c], c_i = |U_ei|^2 m_i (the band of Part C);
#   P4. mixing patterns from discrete flavour symmetries, tested like Part C's textures:
#       fixed patterns (tribimaximal, bimaximal, golden ratio, hexagonal) predict all three
#       angles; the corrected ones (TM1, TM2: one column of the tribimaximal matrix kept, a
#       rotation with angle and phase added) have two unknowns, which the measured theta13 and
#       theta23 fix exactly: they then predict theta12 and delta. Also quark-lepton
#       complementarity, theta12 + theta_C = 45 degrees.
#   P5. what the masses say about new physics: the seesaw scale, against Part I's M_GUT and
#       Part H's M_P, and the Dirac alternative.
NU_ORDERINGS = ("NO", "IO")


def nu_params(x: Dict[str, float], o: str) -> Dict[str, float]:
    return {"s12sq": x["nu_s12sq"], "s13sq": x["nu_s13sq_" + o], "s23sq": x["nu_s23sq_" + o],
            "delta": math.radians(x["nu_delta_" + o]), "dm21": x["nu_dm21"], "dm3l": x["nu_dm3l_" + o]}


def nu_masses(p: Dict[str, float], o: str, m0: float) -> List[float]:
    """(m1, m2, m3) in eV for lightest mass m0."""
    if o == "NO":
        return [m0, math.sqrt(m0 ** 2 + p["dm21"]), math.sqrt(m0 ** 2 + p["dm3l"])]
    m2 = math.sqrt(m0 ** 2 - p["dm3l"])                      # dm3l = dm32 < 0
    return [math.sqrt(m2 ** 2 - p["dm21"]), m2, m0]


def pmns(s12sq: float, s13sq: float, s23sq: float, delta: float) -> List[List[complex]]:
    """Standard parametrization (PDG)."""
    s12, s13, s23 = math.sqrt(s12sq), math.sqrt(s13sq), math.sqrt(s23sq)
    c12, c13, c23 = math.sqrt(1 - s12sq), math.sqrt(1 - s13sq), math.sqrt(1 - s23sq)
    e = cmath.exp(1j * delta)
    return [[c12 * c13, s12 * c13, s13 / e],
            [-s12 * c23 - c12 * s23 * s13 * e, c12 * c23 - s12 * s23 * s13 * e, s23 * c13],
            [s12 * s23 - c12 * c23 * s13 * e, -c12 * s23 - s12 * c23 * s13 * e, c23 * c13]]


def pmns_angles(u: List[List[complex]]) -> Dict[str, float]:
    """s12^2, s13^2, s23^2, delta (radians, [0, 2 pi)) and J from any unitary matrix."""
    ue3 = abs(u[0][2]) ** 2
    s12sq = abs(u[0][1]) ** 2 / (1 - ue3)
    s23sq = abs(u[1][2]) ** 2 / (1 - ue3)
    s12, s13, s23 = math.sqrt(s12sq), math.sqrt(ue3), math.sqrt(s23sq)
    c12, c13, c23 = math.sqrt(1 - s12sq), math.sqrt(1 - ue3), math.sqrt(1 - s23sq)
    jj = (u[0][0] * u[1][1] * u[0][1].conjugate() * u[1][0].conjugate()).imag
    norm = c12 * s12 * c23 * s23 * c13 ** 2 * s13
    if norm == 0:
        return {"s12sq": s12sq, "s13sq": ue3, "s23sq": s23sq, "delta": math.nan, "J": jj}
    cosd = (abs(u[1][0]) ** 2 - s12sq * c23 ** 2 - c12 ** 2 * s23sq * ue3) / (2 * s12 * c12 * s23 * c23 * s13)
    sind = jj / norm
    return {"s12sq": s12sq, "s13sq": ue3, "s23sq": s23sq,
            "delta": math.atan2(sind, cosd) % (2 * math.pi), "J": jj}


def _matmul(a: List[List[complex]], b: List[List[complex]]) -> List[List[complex]]:
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def tribimaximal() -> List[List[complex]]:
    r2, r3, r6 = math.sqrt(2), math.sqrt(3), math.sqrt(6)
    return [[2 / r6, 1 / r3, 0], [-1 / r6, 1 / r3, -1 / r2], [-1 / r6, 1 / r3, 1 / r2]]


def corrected_tbm(kind: str, theta: float, phi: float) -> List[List[complex]]:
    """TM1: U_TBM R_23(theta, phi) keeps the first column; TM2: U_TBM R_13 keeps the second."""
    c, s = math.cos(theta), math.sin(theta)
    e = cmath.exp(1j * phi)
    i, j = (1, 2) if kind == "TM1" else (0, 2)
    r: List[List[complex]] = [[1 if a == b else 0 for b in range(3)] for a in range(3)]
    r[i][i], r[j][j], r[i][j], r[j][i] = c, c, s / e, -s * e
    return _matmul(tribimaximal(), r)


def _angle_pull(pred: float, meas: float, sig_: float) -> float:
    return (pred - meas) / sig_


def solve_corrected(kind: str, s13sq: float, s23sq: float) -> List[Tuple[float, float]]:
    """Every (theta, phi) with the measured theta13 and theta23 (exactly: bisection)."""
    iters = int(num("nu_bisections"))

    def ue3(th: float) -> float:
        return abs(corrected_tbm(kind, th, 0)[0][2]) ** 2
    lo, hi = 0.0, math.pi / 4                                   # |U_e3|^2 rises on [0, pi/4]
    if not ue3(lo) <= s13sq <= ue3(hi):
        return []
    for _ in range(iters):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ue3(mid) < s13sq else (lo, mid)
    th = (lo + hi) / 2

    def g(ph: float) -> float:
        return pmns_angles(corrected_tbm(kind, th, ph))["s23sq"] - s23sq
    n = int(num("nu_phase_grid"))
    grid = [2 * math.pi * k / n for k in range(n + 1)]
    sols = []
    for a, b in zip(grid[:-1], grid[1:]):
        ga, gb = g(a), g(b)
        if ga == 0:
            sols.append((th, a))
        elif ga * gb < 0:
            for _ in range(iters):
                mid = (a + b) / 2
                if g(a) * g(mid) <= 0:
                    b = mid
                else:
                    a = mid
            sols.append((th, (a + b) / 2))
    return sols


def nu_patterns(o: str) -> Dict[str, Any]:
    x0 = _float_inputs()
    p = nu_params(x0, o)
    meas = {k: (p[k], sig(f"nu_{k}" if k == "s12sq" else f"nu_{k}_{o}")) for k in ("s12sq", "s13sq", "s23sq")}
    d_meas, d_sig = inp("nu_delta_" + o), sig("nu_delta_" + o)
    phi_g = (1 + math.sqrt(5)) / 2
    fixed = (("tribimaximal", 1 / 3), ("bimaximal", 1 / 2), ("golden ratio, tan theta12 = 1/phi", 1 / (1 + phi_g ** 2)),
             ("golden ratio, cos theta12 = phi/2", 1 - phi_g ** 2 / 4), ("hexagonal, theta12 = 30 deg", 1 / 4))
    rows = []
    for name, s12 in fixed:
        pred = {"s12sq": s12, "s13sq": 0, "s23sq": 1 / 2}
        pulls = {k: _angle_pull(pred[k], *meas[k]) for k in pred}
        chi2 = sum(v * v for v in pulls.values())
        rows.append({"pattern": name, "unknowns": 0, "predictions": 3, "pred": pred, "pulls": pulls,
                     "chi2": chi2, "n_sigma": pvalue_to_sigma(chi2_pvalue(chi2, 3))})
    for kind in ("TM1", "TM2"):
        sols = solve_corrected(kind, p["s13sq"], p["s23sq"])
        preds = []
        for th, ph in sols:
            a = pmns_angles(corrected_tbm(kind, th, ph))
            preds.append({"theta": th, "phi": ph, "s12sq": a["s12sq"], "delta_deg": math.degrees(a["delta"])})
        rec: Dict[str, Any] = {"pattern": kind + (": first column of TBM kept" if kind == "TM1"
                                                  else ": second column of TBM kept"),
                               "unknowns": 2, "predictions": 2, "solutions": preds}
        if preds:
            # errors propagated from the two measured angles that fix the unknowns
            def pred_of(x: Dict[str, float], which: str, k: int) -> float:
                q = nu_params(x, o)
                ss = solve_corrected(kind, q["s13sq"], q["s23sq"])
                # follow the same solution (nearest phase)
                th, ph = min(ss, key=lambda t: abs(math.remainder(t[1] - preds[k]["phi"], 2 * math.pi)))
                a = pmns_angles(corrected_tbm(kind, th, ph))
                return a["s12sq"] if which == "s12sq" else math.degrees(a["delta"])
            names = ("nu_s13sq_" + o, "nu_s23sq_" + o)
            for k, pr in enumerate(preds):
                pr["s12sq_sigma"] = _propagate(lambda x: pred_of(x, "s12sq", k), names)
                pr["delta_sigma"] = _propagate(lambda x: pred_of(x, "delta", k), names)
                pr["s12_pull"] = (pr["s12sq"] - meas["s12sq"][0]) / math.hypot(pr["s12sq_sigma"], meas["s12sq"][1])
                dd = math.remainder(pr["delta_deg"] - d_meas, 360)
                pr["delta_pull"] = dd / math.hypot(pr["delta_sigma"], d_sig)
            # survival is decided by theta12, the Gaussian prediction; delta is far from Gaussian
            best = min(preds, key=lambda q_: abs(q_["s12_pull"]))
            rec["chi2"] = best["s12_pull"] ** 2
            rec["n_sigma"] = abs(best["s12_pull"])
        else:
            rec["chi2"], rec["n_sigma"] = math.inf, math.inf
        rows.append(rec)
    for r in rows:
        r["survives"] = r["n_sigma"] <= num("survival_sigma")
    # quark-lepton complementarity: theta12 + theta_C = pi/4 (theta_C from |V_us|, a comparison)
    vus = _comparison("V_us")[0]
    th12 = math.asin(math.sqrt(p["s12sq"]))
    th12_sig = meas["s12sq"][1] / (2 * math.sqrt(p["s12sq"] * (1 - p["s12sq"])))
    qlc = math.degrees(th12 + math.asin(vus))
    qlc_sig = math.degrees(th12_sig)
    return {"rows": rows, "qlc": {"sum_deg": qlc, "sigma_deg": qlc_sig, "n_sigma": abs(qlc - 45) / qlc_sig},
            "delta_meas": d_meas, "delta_sigma": d_sig}


def neutrino_cosmology_unit(x: Dict[str, float]) -> float:
    """The sum of neutrino masses (eV) that gives Omega_nu h^2 = 1: relic number density from
    T_CMB, T_nu = (4/11)^(1/3) T_gamma (instantaneous decoupling), three species of nu + nu-bar."""
    hbar = x["h"] / (2 * math.pi)
    kt = x["k_B"] * x["T_CMB"]
    n_gamma = 2 * zeta3() / math.pi ** 2 * (kt / (hbar * x["c"])) ** 3      # per m^3
    n_nu = Fr(3, 11) * n_gamma                                             # per species (nu + nu-bar)
    mpc = x["au"] * 648000 / math.pi * 10 ** 6
    h100 = 100 * 1000 / mpc
    rho_c = 3 * h100 ** 2 / (8 * math.pi * x["G"])                         # kg/m^3 for h = 1
    return rho_c * x["c"] ** 2 / (float(n_nu) * x["e_charge"])            # eV


def neutrinos(cosmo: Dict[str, Any], flav: Dict[str, Any], alpha_unif: Dict[str, Any],
              planck: Dict[str, float]) -> Dict[str, Any]:
    out: Dict[str, Any] = {"orderings": {}}
    x0 = _float_inputs()
    unit = neutrino_cosmology_unit(x0)
    h_ = inp("H0") / 100
    om_m = float(cosmo["Omega_m"])
    lims = {k: _comparison(k)[0] for k in ("sum_mnu_Planck", "sum_mnu_DESI")}
    n_m0 = int(num("nu_m0_points"))
    m0_min = num("nu_m0_min")
    v = flav["runner"].v
    for o in NU_ORDERINGS:
        names = ["nu_s12sq", "nu_dm21"] + [f"nu_{k}_{o}" for k in ("s13sq", "s23sq", "delta", "dm3l")]
        p = nu_params(x0, o)
        u = pmns(p["s12sq"], p["s13sq"], p["s23sq"], p["delta"])
        ue2 = [abs(u[0][i]) ** 2 for i in range(3)]

        def total(m0: float, x: Dict[str, float] = x0) -> float:
            return sum(nu_masses(nu_params(x, o), o, m0))

        def mbeta(m0: float, x: Dict[str, float] = x0) -> float:
            q = nu_params(x, o)
            uu = pmns(q["s12sq"], q["s13sq"], q["s23sq"], q["delta"])
            return math.sqrt(sum(abs(uu[0][i]) ** 2 * m ** 2 for i, m in enumerate(nu_masses(q, o, m0))))

        def mbb_band(m0: float, x: Dict[str, float] = x0) -> Tuple[float, float]:
            q = nu_params(x, o)
            uu = pmns(q["s12sq"], q["s13sq"], q["s23sq"], q["delta"])
            c = [abs(uu[0][i]) ** 2 * m for i, m in enumerate(nu_masses(q, o, m0))]
            return max(0.0, 2 * max(c) - sum(c)), sum(c)

        rec: Dict[str, Any] = {"masses_at_m0_0": nu_masses(p, o, 0), "sum_min": total(0),
                               "sum_min_sigma": _propagate(lambda x: total(0, x), names),
                               "U_e_sq": ue2}
        # largest m0 each cosmological limit allows (bisection), or None if even m0 = 0 is above it
        rec["m0_max"] = {}
        for k, lim in lims.items():
            if total(0) > lim:
                rec["m0_max"][k] = None
                continue
            lo, hi = 0.0, lim
            for _ in range(int(num("nu_bisections"))):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if total(mid) < lim else (lo, mid)
            rec["m0_max"][k] = (lo + hi) / 2
        rec["vs_cosmology"] = {k: {"limit": lim, "allowed": total(0) <= lim, "sum_min_minus_limit": total(0) - lim}
                               for k, lim in lims.items()}
        rec["Omega_nu_h2_at_min"] = total(0) / unit
        rec["Omega_nu_over_Omega_m_at_min"] = total(0) / unit / h_ ** 2 / om_m
        # P2, P3 over the lightest mass: 0, then a geometric grid up to the loosest cosmology limit
        top = max(m for m in rec["m0_max"].values() if m is not None) if any(
            m is not None for m in rec["m0_max"].values()) else m0_min
        grid = [0.0] + [m0_min * (top / m0_min) ** (k / (n_m0 - 1)) for k in range(n_m0)]
        rec["scan"] = [{"m0": m0, "sum": total(m0), "m_beta": mbeta(m0),
                        "m_bb_lo": mbb_band(m0)[0], "m_bb_hi": mbb_band(m0)[1]} for m0 in grid]
        rec["m_beta_min"] = mbeta(0)
        rec["m_beta_max_cosmology"] = {k: (mbeta(m) if m is not None else None) for k, m in rec["m0_max"].items()}
        lo0, hi0 = mbb_band(0)
        rec["m_bb_at_m0_0"] = (lo0, hi0)
        rec["m_bb_at_m0_0_sigma"] = (_propagate(lambda x: mbb_band(0, x)[0], names),
                                     _propagate(lambda x: mbb_band(0, x)[1], names))
        # the range of m0 where full cancellation (m_bb = 0) is possible
        # the range of m0 where full cancellation (m_bb = 0) is possible: grid, then bisection at each edge
        sc_ = rec["scan"]
        edges = []
        for a_, b_ in zip(sc_[:-1], sc_[1:]):
            za, zb = a_["m_bb_lo"] == 0, b_["m_bb_lo"] == 0
            if za != zb:
                lo, hi = a_["m0"], b_["m0"]
                for _ in range(int(num("nu_bisections"))):
                    mid = (lo + hi) / 2
                    lo, hi = (mid, hi) if (mbb_band(mid)[0] == 0) == za else (lo, mid)
                edges.append((lo + hi) / 2)
        rec["m_bb_cancellation_m0"] = (min(edges), max(edges)) if len(edges) >= 2 else None
        rec["m_bb_max_cosmology"] = {k: (mbb_band(m)[1] if m is not None else None) for k, m in rec["m0_max"].items()}
        # P5. heaviest mass at m0 = 0 sets the seesaw scale: m = y^2 v^2 / (2 M)
        m_heavy = max(nu_masses(p, o, 0)) * 10 ** -9                       # GeV
        rec["seesaw"] = {"m_heaviest_eV": m_heavy * 10 ** 9,
                         "M_for_y_1": v ** 2 / (2 * m_heavy),
                         "M_max_perturbative": PERTURBATIVE_LIMIT ** 2 * v ** 2 / (2 * m_heavy),
                         "M_for_y_top": flav["ratios"][flav["runner"].mt_msbar]["y_t"] ** 2 * v ** 2 / (2 * m_heavy),
                         "dirac_yukawa": [math.sqrt(2) * m * 10 ** -9 / v for m in nu_masses(p, o, 0)]}
        rec["patterns"] = nu_patterns(o)
        out["orderings"][o] = rec
    au_ms = alpha_unif.get("M_S_for_measured_alpha", {})
    out["M_GUT"] = au_ms.get("M_GUT_GeV")
    out["M_P"] = planck["E_P_GeV"]
    out["sum_for_omega_h2_1_eV"] = unit
    me = inp("m_e") * _mev_per_kg(x0) / 1000
    out["electron_yukawa"] = math.sqrt(2) * me / v
    return out


# =============================================================================
# 6o. PART Q: PROTON DECAY, THE DIRECT TEST OF UNIFICATION
# =============================================================================
# If the gauge couplings unify (Part I), the quarks and leptons share multiplets and the heavy
# gauge bosons X, Y of SU(5) turn quarks into leptons: the proton decays. Dimension-six exchange
# gives p -> e+ pi0 with (Ellis et al. 2020, eq. 45, minimal SU(5))
#   Gamma = m_p/(32 pi) (1 - m_pi^2/m_p^2)^2 A_L^2 (g_GUT^2/M_X^2)^2
#           x [A_S1^2 W_RL^2 + (1 + |V_ud|^2)^2 A_S2^2 W_LL^2],
# W = lattice matrix elements at 2 GeV, A_S = the two operators' running from M_X to M_Z (one
# loop, exponents -2 c_i/b_i with the script's own b_i), A_L = their QCD running from M_Z to 2 GeV.
# Every scale comes from the algorithm: M_X = M_GUT and alpha_GUT from Part I (MSSM above M_S);
# for the SM, which does not unify, the point where g1 = g2 (Part J). GUT thresholds unknown.
# Q1b. SO(10) has more heavy vectors than SU(5): its 45 holds both (X, Y) = (3, 2, -5/6) and flipped SU(5)'s
# (X', Y') = (3, 2, 1/6), both in Pati-Salam's (6,2,2) and so both at M_GUT (k2 = k1; Nath and Fileviez Perez 2007,
# eqs. 12-22). (X', Y') add to the lepton-doublet operator: c(e, d^c) = k1^2 + k2^2 |V_ud|^2 (eq. 21, mixings at one as
# above), so every SO(10) chain's A_S1 term carries (1 + |V_ud|^2)^2, as the A_S2 term already does. The same operator
# (A_S1 running) gives the antineutrino channels, and with symmetric Yukawas (10 + 126) every unknown mixing drops
# out of the sum over neutrino flavours (eqs. 540-549; C = 2c, the Fierz factor of the width above):
#   p -> nubar K+:  (g^2/M_X^2)^2 A_S1^2 [|V_ud|^2 W(K+; (us)_R d_L)^2 + |V_us|^2 W(K+; (ud)_R s_L)^2]   (k1 alone)
#   p -> nubar pi+: (g^2/M_X^2)^2 A_S1^2 (k2^4 + 2 k1^2 k2^2 |V_ud|^2 + k1^4 |V_ud|^2)/k1^4 W(pi+; (du)_R d_L)^2
# A self-check builds random symmetric-Yukawa mixings from eq. 22 and recovers both sums and the vanishing cross term.
def _alpha_one_loop(mu: float, x: Dict[str, float], m_s: float | None) -> List[float]:
    """alpha_1 (GUT-normalized), alpha_2, alpha_3 at mu: one loop from M_Z, MSSM above m_s if given."""
    a, s2 = 1 / x["alpha_em_inv_MZ"], x["s2_hat_Z"]
    inv = [float(GUT_NORM) * (1 - s2) / a, s2 / a, 1 / x["alpha_s_MZ"]]
    b_sm = [float(b) for b in sm_gauge_b()]
    b_ms = [float(b) for b in mssm_b()[0]]
    lo = min(mu, m_s) if m_s else mu
    out = [i - b / (2 * math.pi) * math.log(lo / x["M_Z"]) for i, b in zip(inv, b_sm)]
    if m_s and mu > m_s:
        out = [i - b / (2 * math.pi) * math.log(mu / m_s) for i, b in zip(out, b_ms)]
    return [1 / v for v in out]


def proton_exponents(model: str, op: str) -> List[float]:
    """-2 c_i / b_i for (alpha_1, alpha_2, alpha_3): the running of one dimension-six operator."""
    c = [float(Fr(v)) for v in LITERATURE["proton_decay_d6"]["value"][model][op]]
    b = [float(v) for v in (sm_gauge_b() if model == "SM" else mssm_b()[0])]
    return [-2 * ci / bi for ci, bi in zip(c, b)]


def proton_short_distance(x: Dict[str, float], m_x: float, m_s: float | None, op: str) -> float:
    """A_S: the operator's coefficient at M_Z over its value at M_X."""
    steps = [("MSSM", m_x, m_s), ("SM", m_s, x["M_Z"])] if m_s else [("SM", m_x, x["M_Z"])]
    a_s = 1.0
    for model, hi, lo in steps:
        a_hi, a_lo = _alpha_one_loop(hi, x, m_s), _alpha_one_loop(lo, x, m_s)
        for e, al, ah in zip(proton_exponents(model, op), a_lo, a_hi):
            a_s *= (al / ah) ** e
    return a_s


# Above M_I the operators run with the chain's own gauge group. Their anomalous dimensions are derived, not
# quoted: in Landau gauge the fermion wave functions are not renormalized, and for an operator (psi psi)(chi chi)^+
# only gauge exchanges inside a Lorentz-scalar bilinear count, each 6 T_i.T_j (the value that gives a mass its
# -6 C2), while exchanges between a left- and a right-handed leg cancel. For fundamentals of SU(N) contracted by
# epsilon, T_i.T_j = -(N+1)/(2N); for a U(1), the product of the normalized charges. So
# d ln C/d ln mu = (G_g g_g^2/16 pi^2), C ~ prod alpha_g^(G_g/2 b_g). A self-check: the SM's G reproduces Ellis et
# al.'s c_i (G = -4 c) for both operators.
PROTON_OPERATORS = {
    # each operator: its two Lorentz bilinears, every leg as (dimension under each factor..., U(1) charge)
    "SM": {"groups": ("U1", "SU2", "SU3"), "norm": "GUT_NORM",
           "S1": (((1, 1, 3, Fr(2, 3)), (1, 1, 3, Fr(-1, 3))), ((1, 2, 3, Fr(1, 6)), (1, 2, 1, Fr(-1, 2)))),
           "S2": (((1, 2, 3, Fr(1, 6)), (1, 2, 3, Fr(1, 6))), ((1, 1, 3, Fr(2, 3)), (1, 1, 1, Fr(-1))))},
    "SU3": {"groups": ("SU3", "SU2", "SU2", "U1"), "norm": "BL_NORM",
            "S1": (((3, 1, 2, Fr(1, 3)), (3, 1, 2, Fr(1, 3))), ((3, 2, 1, Fr(1, 3)), (1, 2, 1, Fr(-1)))),
            "S2": (((3, 2, 1, Fr(1, 3)), (3, 2, 1, Fr(1, 3))), ((3, 1, 2, Fr(1, 3)), (1, 1, 2, Fr(-1))))},
    "SU4": {"groups": ("SU4", "SU2", "SU2"), "norm": None,
            "S1": (((4, 1, 2), (4, 1, 2)), ((4, 2, 1), (4, 2, 1))),
            "S2": (((4, 2, 1), (4, 2, 1)), ((4, 1, 2), (4, 1, 2)))}}


def operator_gamma(model: str, op: str) -> List[Fr]:
    """G_g per gauge factor (d ln C / d ln mu = G_g g_g^2 / 16 pi^2) of a baryon-number-violating operator."""
    spec = PROTON_OPERATORS[model]
    out = []
    for g_i, grp in enumerate(spec["groups"]):
        tot = Fr(0)
        for a_, b_ in spec[op]:
            if grp == "U1":
                tot += {"GUT_NORM": GUT_NORM, "BL_NORM": BL_NORM}[spec["norm"]] * a_[-1] * b_[-1]   # charge: last entry
            else:
                n_ = {"SU2": 2, "SU3": 3, "SU4": 4}[grp]
                if a_[g_i] == n_ and b_[g_i] == n_:
                    tot += -Fr(n_ + 1, 2 * n_)
        out.append(6 * tot)
    return out


def _proton_sm_factor(x: Dict[str, float], sol: Dict[str, Any], op: str) -> float:
    """The SM part of A_S, from M_I to M_Z (one loop)."""
    a_s = 1.0
    a_hi, a_lo = _alpha_one_loop(sol["M_I"], x, None), _alpha_one_loop(x["M_Z"], x, None)
    for e, al, ah in zip(proton_exponents("SM", op), a_lo, a_hi):
        a_s *= (al / ah) ** e
    return a_s


def proton_short_distance_chain(x: Dict[str, float], chain: Dict[str, Any], sol: Dict[str, Any], op: str) -> float:
    """A_S for a non-supersymmetric SO(10) chain: the chain's group from M_GUT to M_I (couplings from the chain's
    solution), the SM from M_I to M_Z (one loop)."""
    model = chain["groups"][0]
    gam = operator_gamma(model, op)
    inv_lo = sol["inv_alpha_MI"]
    a_s = 1.0
    step = chain.get("step")
    m_s = step[0] * sol["M_I"] if step else None
    if step and m_s < sol["M_GUT"]:
        # T15b: two segments, the chain's b from M_I to M_step and the step's b above it (one loop in the exponent)
        l_lo = math.log(m_s / sol["M_I"])
        for g_, b_, bh_, il in zip(gam, chain["b1"], step[1], inv_lo):
            inv_s = il - float(b_) / (2 * math.pi) * l_lo                                 # 1/alpha at M_step, up from M_I
            a_s *= (1 / (sol["alpha_GUT"] * inv_s)) ** (float(g_) / (2 * float(bh_)))    # (alpha(M_s)/alpha(M_GUT))^(G/2b_hi)
            a_s *= (inv_s / il) ** (float(g_) / (2 * float(b_)))                         # (alpha(M_I)/alpha(M_s))^(G/2b)
        return a_s * _proton_sm_factor(x, sol, op)
    for g_, b_, il in zip(gam, chain["b1"], inv_lo):
        a_s *= (1 / (sol["alpha_GUT"] * il)) ** (float(g_) / (2 * float(b_)))   # (alpha(M_I)/alpha(M_GUT))^(G/2b)
    a_hi, a_lo = _alpha_one_loop(sol["M_I"], x, None), _alpha_one_loop(x["M_Z"], x, None)
    for e, al, ah in zip(proton_exponents("SM", op), a_lo, a_hi):
        a_s *= (al / ah) ** e
    return a_s


def proton_al_exponents(nf: int) -> Tuple[Fr, Fr]:
    """The two exponents of A_L per flavour region: C(lo)/C(hi) = (a_lo/a_hi)^e1 ((b0 + b1 a_lo)/(b0 + b1 a_hi))^e2,
    from d ln C/d ln mu = gamma_0 a + gamma_1 a^2 and d a/d ln mu = -2 (b0 a^2 + b1 a^3) (a = alpha_s/4 pi):
    e1 = -gamma_0/(2 b0), e2 = gamma_0/(2 b0) - gamma_1/(2 b1) (Nihei-Arafune's two-loop gamma_1)."""
    lit = LITERATURE["proton_decay_AL_two_loop"]["value"]
    b0, b1 = qcd_beta(nf)
    g0 = Fr(lit["gamma0"])
    k0, kn, dl = (Fr(v_) for v_ in lit["gamma1"])
    g1 = -(k0 + kn * nf + dl)
    return -g0 / (2 * b0), g0 / (2 * b0) - g1 / (2 * b1)


def proton_long_distance(runner: "FlavourRunner", x: Dict[str, float], loops: int = 2) -> float:
    """A_L: QCD running of the operators from M_Z to the matrix elements' scale per flavour region, alpha_s from the
    script's four-loop running. Two loops (default): Nihei-Arafune's gamma_1 (proton_al_exponents); one loop: the
    exponent 2 c_3 / b0 alone, c_3 = 1 (the same as -gamma_0/(2 b0))."""
    c3 = float(Fr(LITERATURE["proton_decay_d6"]["value"]["SM"]["S1"][2]))
    pts = [(x["M_Z"], 5), (x["m_b"], 4), (x["mu_light"], 4)]
    a_l = 1.0
    for (hi, nf), (lo, _) in zip(pts[:-1], pts[1:]):
        b0, b1 = (float(v_) for v_ in qcd_beta(nf))
        a_lo, a_hi = runner.alpha_s(lo), runner.alpha_s(hi)
        a_l *= (a_lo / a_hi) ** (2 * c3 / b0)
        if loops == 2:
            e2 = float(proton_al_exponents(nf)[1])
            a_l *= ((b0 + b1 * a_lo / (4 * math.pi)) / (b0 + b1 * a_hi / (4 * math.pi))) ** e2
    return a_l


def proton_lifetime(x: Dict[str, float], m_x: float, alpha_gut: float, m_s: float | None, a_l: float,
                    chain: Dict[str, Any] | None = None, sol: Dict[str, Any] | None = None,
                    xy_prime: bool | None = None, channel: str = "e_pi0") -> float:
    """tau(p -> e+ pi0) in years. With a chain and its solution, the operators run with the chain's group above M_I.
    xy_prime (default: whenever a chain is given) adds SO(10)'s (X', Y') vectors at k2 = k1 (Part Q1b); channel "nu_K" or
    "nu_pi" gives the antineutrino channels (SO(10) with symmetric Yukawas, summed over neutrino flavours)."""
    xy_prime = chain is not None if xy_prime is None else xy_prime
    gev = x["e_charge"] * 10 ** 9
    m_p = x["m_p"] * x["c"] ** 2 / gev
    g2 = 4 * math.pi * alpha_gut
    if chain is not None:
        s1, s2 = proton_short_distance_chain(x, chain, sol, "S1"), proton_short_distance_chain(x, chain, sol, "S2")
    else:
        s1, s2 = proton_short_distance(x, m_x, m_s, "S1"), proton_short_distance(x, m_x, m_s, "S2")
    vud2 = x["V_ud"] ** 2
    if channel == "e_pi0":
        m_m = x["m_pi0_MeV"] / 1000
        amp2 = (1 + vud2 * xy_prime) ** 2 * s1 ** 2 * x["W_pi0_RL"] ** 2 + (1 + vud2) ** 2 * s2 ** 2 * x["W_pi0_LL"] ** 2
    elif channel == "nu_K":
        m_m = x["m_K_MeV"] / 1000
        vus2 = abs(ckm_from_wolfenstein(x)[0][1]) ** 2
        amp2 = s1 ** 2 * (vud2 * x["W_K_usR_dL"] ** 2 + vus2 * x["W_K_udR_sL"] ** 2)
    else:
        m_m = x["m_pip_MeV"] / 1000
        k2 = float(Fr(LITERATURE["proton_decay_so10_vectors"]["value"]["k2_over_k1_in_SO10"])) if xy_prime else 0
        amp2 = s1 ** 2 * (k2 ** 4 + 2 * k2 ** 2 * vud2 + vud2) * x["W_pip_duR_dL"] ** 2
    width = m_p / (32 * math.pi) * (1 - m_m ** 2 / m_p ** 2) ** 2 * a_l ** 2 * (g2 / m_x ** 2) ** 2 * amp2
    hbar_gev_s = x["h"] / (2 * math.pi) / gev
    return hbar_gev_s / width / 31557600                      # Julian year


def so10_nu_sums(v_ckm: List[List[complex]], ph: Sequence[Sequence[complex]], v_de: List[List[complex]],
                 v_en: List[List[complex]], k1: float, k2: float) -> Dict[str, complex]:
    """Nath-Fileviez Perez eq. 22 with symmetric-Yukawa mixings (eqs. 540-543): V1 = Ku*, V3 = Kd* V_DE, V4 = Kd*,
    V_UD = K1 V_CKM K2 (ph = Ku, Kd, K1, K2 diagonals); returns sum_l c* c for the nubar K+ and pi+ coefficients."""
    ku, kd, k1d, k2d = ph
    diag = lambda d_: [[d_[i] if i == j else 0 for j in range(3)] for i in range(3)]
    conj = lambda m_: [[m_[i][j].conjugate() for j in range(3)] for i in range(3)]
    dag = lambda m_: [[m_[j][i].conjugate() for j in range(3)] for i in range(3)]
    v1, v4 = conj(diag(ku)), conj(diag(kd))
    v3 = _matmul(v4, v_de)
    v_ud = _matmul(_matmul(diag(k1d), v_ckm), diag(k2d))
    a_ = _matmul(v1, v_ud)
    b_ = _matmul(v3, v_en)
    c_ = _matmul(_matmul(_matmul(a_, dag(v4)), v3), v_en)

    def c_nu(al: int, be: int, l_: int) -> complex:
        return k1 ** 2 * a_[0][al] * b_[be][l_] + k2 ** 2 * v4[be][al] * c_[0][l_]
    return {"K_ds": sum(abs(c_nu(0, 1, l_)) ** 2 for l_ in range(3)),
            "K_sd": sum(abs(c_nu(1, 0, l_)) ** 2 for l_ in range(3)),
            "K_cross": sum(c_nu(0, 1, l_).conjugate() * c_nu(1, 0, l_) for l_ in range(3)),
            "pi": sum(abs(c_nu(0, 0, l_)) ** 2 for l_ in range(3))}


def so10_nu_sum_check(x: Dict[str, float], seed: int, draws: int) -> float:
    """Worst relative deviation of so10_nu_sums from Part Q1b's closed forms over random mixings, phases and k1, k2."""
    rng = _UniformStream(seed)
    v_ckm = ckm_from_wolfenstein(x)
    vud2, vus2 = abs(v_ckm[0][0]) ** 2, abs(v_ckm[0][1]) ** 2
    worst = 0.0
    for _ in range(draws):
        ph = [[cmath.exp(1j * 2 * math.pi * rng.uniform(0, 1)) for _ in range(3)] for _ in range(4)]
        v_de, v_en = [pmns(rng.uniform(0, 1), rng.uniform(0, 1), rng.uniform(0, 1), 2 * math.pi * rng.uniform(0, 1))
                      for _ in range(2)]
        k1, k2 = rng.uniform(0, 1) + 1, rng.uniform(0, 1) + 1
        got = so10_nu_sums(v_ckm, ph, v_de, v_en, k1, k2)
        want = {"K_ds": k1 ** 4 * vud2, "K_sd": k1 ** 4 * vus2,
                "pi": k2 ** 4 + 2 * k1 ** 2 * k2 ** 2 * vud2 + k1 ** 4 * vud2}
        worst = max(worst, abs(got["K_cross"]) / k1 ** 4, *(abs(got[k_] / v_ - 1) for k_, v_ in want.items()))
    return worst


# --- Q2. Dimension five: p -> K+ nubar through the colour-triplet Higgsinos of minimal SUSY SU(5)
# (Hisano, Kobayashi, Kuwahara, Nagata 2013, arXiv:1304.3651, eqs. 15-49). The triplet mass M_HC
# is set to Part I's M_GUT, every superpartner (sfermions, wino, higgsino) to Part I's M_S, and
# tan(beta) is Part J's. The unknown GUT phases phi_2, phi_3 (phi_1 = -phi_2 - phi_3) are scanned,
# and the band of lifetimes is reported. Yukawas: SM running to M_S (Parts B, J), MSSM above;
# operator running between M_HC and M_S with the Yukawas (eqs. 41, 42), gauge-only below (eqs. 37,
# 38, SM b_i), QCD to 2 GeV (eq. 24). Not included: the wino and higgsino thresholds between M_S and
# M_Z (taken at M_S), two-loop running, and the GUT-scale thresholds that fix M_HC.
def ckm_from_wolfenstein(x: Dict[str, float]) -> List[List[complex]]:
    """The CKM matrix from the PDG fit's Wolfenstein parameters, exactly (PDG convention)."""
    lam, a, rho, eta = x["CKM_lambda"], x["CKM_A"], x["CKM_rhobar"], x["CKM_etabar"]
    s12, s23 = lam, a * lam ** 2
    z = complex(rho, eta)
    s13e = a * lam ** 3 * z * math.sqrt(1 - a * a * lam ** 4) / (math.sqrt(1 - lam * lam) * (1 - a * a * lam ** 4 * z))
    s13, delta = abs(s13e), cmath.phase(s13e)
    return pmns(s12 ** 2, s13 ** 2, s23 ** 2, delta)          # same standard parametrization


# =============================================================================
# 6p. PART R: WHAT ANOMALY CANCELLATION FIXES (exact)
# =============================================================================
# A chiral gauge theory is consistent only if its gauge anomalies cancel. These are exact
# polynomial conditions on the charges, and they are the one place where the Standard Model's
# "free" quantum numbers are calculated:
#   R1. hypercharges: with one family of the SM's representations and unknown hypercharges,
#       [SU(3)]^2 U(1), [SU(2)]^2 U(1), [gravity]^2 U(1) and U(1)^3 leave the SM's assignment
#       (up to normalization and naming u^c <-> d^c) or a branch with Y_Q = 0; the Yukawa
#       couplings select the SM. Electric charge is then quantized: q_p + q_e = 0 exactly.
#       A right-handed neutrino reopens one direction (B - L); a Majorana mass closes it.
#   R2. Witten's global SU(2) anomaly: an even number of doublets.
#   R3. SO(10) (Part D): every SO(10) representation is anomaly-free, so the 16 allows any number of
#       families; asymptotic freedom of the SO(10) coupling with the chain's scalars bounds it from above,
#       and CP violation in the quark mixing (Kobayashi-Maskawa) needs at least three.
FIELDS_ONE_FAMILY = (("Q", 3, 2), ("u^c", 3, 1), ("d^c", 3, 1), ("L", 1, 2), ("e^c", 1, 1))


def sm_anomalies(y: Dict[str, Fr], extra: Sequence[Tuple[str, int, int]] = ()) -> Dict[str, Fr]:
    """The four hypercharge anomalies of one family (left-handed Weyl fields)."""
    fields = FIELDS_ONE_FAMILY + tuple(extra)
    return {"SU3^2 U1": sum(y[n] * d2 for n, d3, d2 in fields if d3 == 3),
            "SU2^2 U1": sum(y[n] * d3 for n, d3, d2 in fields if d2 == 2),
            "grav^2 U1": sum(y[n] * d3 * d2 for n, d3, d2 in fields),
            "U1^3": sum(y[n] ** 3 * d3 * d2 for n, d3, d2 in fields)}


def _rational_sqrt(q: Fr) -> Fr | None:
    if q < 0:
        return None
    n, d = math.isqrt(q.numerator), math.isqrt(q.denominator)
    return Fr(n, d) if n * n == q.numerator and d * d == q.denominator else None


def hypercharge_solutions() -> Dict[str, Any]:
    """Every hypercharge assignment of one family with cancelling anomalies (exact)."""
    # the three linear conditions give Y_L, Y_d, Y_e from Y_Q, Y_u; U(1)^3 is then quadratic in Y_u
    def complete(yq: Fr, yu: Fr) -> Dict[str, Fr]:
        return {"Q": yq, "u^c": yu, "d^c": -2 * yq - yu, "L": -3 * yq, "e^c": 6 * yq}
    yq = Fr(1, 6)                                   # the normalization (any nonzero value scales)
    pts = [Fr(k) for k in range(3)]
    vals = [sm_anomalies(complete(yq, p))["U1^3"] for p in pts]
    # quadratic through three points: a t^2 + b t + c
    c = vals[0]
    a = (vals[2] - 2 * vals[1] + vals[0]) / 2
    b = vals[1] - vals[0] - a
    disc = _rational_sqrt(b * b - 4 * a * c)
    roots = sorted({(-b + s_ * disc) / (2 * a) for s_ in (1, -1)}) if disc is not None and a != 0 else []
    sols = [complete(yq, r) for r in roots]
    ok = all(all(v == 0 for v in sm_anomalies(s_).values()) for s_ in sols)
    # the Y_Q = 0 branch: Y_L = Y_e = 0, Y_d = -Y_u, any Y_u (only right-handed quarks charged)
    branch = complete(Fr(0), Fr(1))
    branch_ok = all(v == 0 for v in sm_anomalies(branch).values())
    # Yukawa couplings Q H u^c, Q H* d^c, L H* e^c: Y_H = -Y_Q - Y_u = Y_Q + Y_d = Y_L + Y_e
    def yukawa_ok(s_: Dict[str, Fr]) -> bool:
        yh = -s_["Q"] - s_["u^c"]
        return yh == s_["Q"] + s_["d^c"] == s_["L"] + s_["e^c"] and yh != 0
    sm_like = [s_ for s_ in sols if yukawa_ok(s_)]
    out: Dict[str, Any] = {"solutions": sols, "all_cancel": ok, "Y_Q_zero_branch_cancels": branch_ok,
                           "Y_Q_zero_branch_has_yukawas": yukawa_ok(branch), "with_yukawas": sm_like}
    # charges: Q = T3 + Y / (2 Y_H), so that the Higgs' neutral component is neutral (a photon)
    if sm_like:
        s_ = sm_like[0]
        yh = -s_["Q"] - s_["u^c"]
        norm = 1 / (2 * yh)
        q_u, q_d = Fr(1, 2) + s_["Q"] * norm, -Fr(1, 2) + s_["Q"] * norm
        q_e = -Fr(1, 2) + s_["L"] * norm
        out["charges"] = {"u": q_u, "d": q_d, "e": q_e, "nu": Fr(1, 2) + s_["L"] * norm,
                          "proton_plus_electron": 2 * q_u + q_d + q_e, "neutron": q_u + 2 * q_d,
                          "Y_H": yh}
    # a right-handed neutrino nu^c (singlet): the SM plus eps (B - L) cancels for every eps
    bl = {"Q": Fr(1, 3), "u^c": Fr(-1, 3), "d^c": Fr(-1, 3), "L": Fr(-1), "e^c": Fr(1), "nu^c": Fr(1)}
    if sm_like:
        base = dict(sm_like[0])
        base["nu^c"] = Fr(0)
        fam = [{k: base[k] + e * bl[k] for k in bl} for e in (Fr(1, 7), Fr(-2, 3), Fr(5))]
        out["nu_R_family_cancels"] = all(all(v == 0 for v in sm_anomalies(f_, [("nu^c", 1, 1)]).values())
                                         for f_ in fam)
        f_ = fam[0]
        yh = -f_["Q"] - f_["u^c"]
        qu, qd = Fr(1, 2) + f_["Q"] / (2 * yh), -Fr(1, 2) + f_["Q"] / (2 * yh)
        qe = -Fr(1, 2) + f_["L"] / (2 * yh)
        # hydrogen has B - L = 0, so it stays neutral; the neutron (B - L = 1) does not
        out["nu_R_hydrogen_charge"] = 2 * qu + qd + qe
        out["nu_R_neutron_charge_per_eps"] = (qu + 2 * qd) / Fr(1, 7)
        # Dirac Yukawa L H nu^c holds for every eps; a Majorana mass nu^c nu^c needs Y(nu^c) = 0, so eps = 0
        out["nu_R_dirac_yukawa_ok"] = f_["L"] + yh + f_["nu^c"] == 0
    return out


SO10_CHAIN_SCALARS = ((10, "complex"), (126, "complex"), (210, "real"))   # the minimal left-right theory (Part T13)


def anomaly_constraints() -> Dict[str, Any]:
    out: Dict[str, Any] = {"hypercharge": hypercharge_solutions()}
    # R2. Witten: doublets per family (colour copies count)
    per_family = sum(d3 for _, d3, d2 in FIELDS_ONE_FAMILY if d2 == 2)
    out["witten_doublets_per_family"] = per_family
    # R3. SO(10): the 16 is anomaly-free for any number of families; asymptotic freedom and CP bound N_f
    out["so10_families"] = so10_family_bound(SO10_CHAIN_SCALARS)
    return out


# =============================================================================
# 6q. PART S: THE BARYON ASYMMETRY
# =============================================================================
# The universe has baryons and almost no antibaryons: eta_B = n_B / n_gamma, calculated here from
# the measured baryon density and T_CMB. Making it needs Sakharov's three conditions (B violation,
# C and CP violation, departure from equilibrium).
#   S1. eta_B from Omega_b h^2 and T_CMB.
#   S2. The Standard Model alone: sphalerons violate B + L (Delta B = Delta L = N_f per transition,
#       from the SU(2) anomaly of Part R) and convert lepton number to baryon number by a factor
#       fixed by chemical equilibrium, solved exactly here. But the transition is a crossover for
#       the measured Higgs mass (lattice), and the CKM CP violation at T_c is the flavour invariant
#       of Part O over T_c^12: both fail.
#   S3. Leptogenesis (the seesaw of Part P): heavy right-handed neutrinos decay out of equilibrium.
#       eta_B = c_sph (3/4) (g*s today / g*) epsilon_1 kappa (kappa <= 1, the efficiency), with every
#       factor from the field content, and Davidson-Ibarra's bound |epsilon_1| <= 3 M_1 (m_3 - m_1) /
#       (8 pi <H>^2) (their eq. 17) turns eta_B into a lower bound on M_1, against Part P's window.
def sphaleron_conversion(n_f: int, n_h: int) -> Dict[str, Fr]:
    """B / (B - L) in chemical equilibrium (fast Yukawas, sphalerons, zero hypercharge), exactly.
    Unknowns per family (all families equal): mu_Q, mu_u, mu_d, mu_L, mu_e and mu_H."""
    hyp = {name: y for name, _, _, y, _, _ in SM_FIELDS}
    # right-handed fields carry minus the hypercharge of the conjugates in SM_FIELDS
    y_q, y_u, y_d, y_l, y_e, y_h = hyp["Q"], -hyp["u^c"], -hyp["d^c"], hyp["L"], -hyp["e^c"], hyp["H"]
    # solve with mu_L = 1: Yukawas give mu_u = mu_Q + mu_H, mu_d = mu_Q - mu_H, mu_e = mu_L - mu_H;
    # sphalerons n_f (3 mu_Q + mu_L) = 0 give mu_Q = -mu_L/3; hypercharge neutrality fixes mu_H.
    mu_l = Fr(1)
    mu_q = -mu_l / 3

    def charge(mu_h: Fr) -> Fr:
        mu_u, mu_d, mu_e = mu_q + mu_h, mu_q - mu_h, mu_l - mu_h
        ferm = n_f * (6 * y_q * mu_q + 3 * y_u * mu_u + 3 * y_d * mu_d + 2 * y_l * mu_l + y_e * mu_e)
        return ferm + 2 * 2 * y_h * mu_h * n_h            # bosons: twice the fermions' weight
    c0, c1 = charge(Fr(0)), charge(Fr(1)) - charge(Fr(0))
    mu_h = -c0 / c1
    mu_u, mu_d, mu_e = mu_q + mu_h, mu_q - mu_h, mu_l - mu_h
    b = n_f * (2 * mu_q + mu_u + mu_d)                 # 1/3 per quark times 3 colours
    l = n_f * (2 * mu_l + mu_e)
    return {"B_over_BminusL": b / (b - l), "L_over_BminusL": l / (b - l), "mu_H_over_mu_L": mu_h}


def relativistic_dof(extra_majorana: int = 0) -> Dict[str, Fr]:
    """g* of the SM plasma from the field content (and of today's photons + neutrinos, g*s)."""
    gauge = sum(n * n - 1 for n in (2, 3)) + 1
    bos = 2 * gauge + sum(2 * d3 * d2 * copies for _, d3, d2, _, kind, copies in SM_FIELDS if kind == "complex_scalar")
    ferm = sum(2 * d3 * d2 * copies for _, d3, d2, _, kind, copies in SM_FIELDS if kind == "weyl")
    g_star = bos + Fr(7, 8) * (ferm + 2 * extra_majorana)
    n_nu = sum(copies for name, _, _, _, _, copies in SM_FIELDS if name == "L")
    g_s_today = 2 + Fr(7, 8) * 2 * n_nu * Fr(4, 11)
    return {"g_star": g_star, "g_s_today": g_s_today, "bosons": Fr(bos), "fermions": Fr(ferm)}


def leptogenesis_efficiency(k_dec: float) -> Tuple[float, float]:
    """(z_B, kappa_f) for decay parameter K = m~_1 / m_*: z_B solves Buchmuller, Di Bari, Plumacher's
    eq. 59, (K/4) z^3 e^-z (1 + sqrt(pi z / 2)) = z - 1 (bisection, z > 1); kappa_f from their eq. 22
    (thermal initial abundance; scatterings neglected, which gives the largest efficiency)."""
    def g(z: float) -> float:
        return k_dec / 4 * z ** 3 * math.exp(-z) * (1 + math.sqrt(math.pi * z / 2)) - (z - 1)
    lo, hi = 1.0, 2.0
    while g(hi) > 0:
        hi *= 2
    # g(1) > 0 and g < 0 beyond the root: the largest root is where the asymmetry freezes
    for _ in range(int(num("nu_bisections"))):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if g(mid) > 0 else (lo, mid)
    z_b = (lo + hi) / 2
    return z_b, 2 / (k_dec * z_b) * (1 - math.exp(-k_dec * z_b / 2))


def equilibrium_neutrino_mass(v_h: float, m_planck: float, g_star: float) -> float:
    """m_* = 16 pi^(5/2) sqrt(g*) v^2 / (3 sqrt5 M_P) in eV (their eq. 10, v = <H> = 174 GeV)."""
    return 16 * math.pi ** Fr(5, 2) * math.sqrt(g_star) * v_h ** 2 / (3 * math.sqrt(5) * m_planck) * 10 ** 9


def baryon_asymmetry(cosmo: Dict[str, Any], flav: Dict[str, Any], nus: Dict[str, Any],
                     planck: Dict[str, float]) -> Dict[str, Any]:
    x = _float_inputs()
    out: Dict[str, Any] = {}
    # S1. eta_B
    def eta(xx: Dict[str, float]) -> float:
        hbar = xx["h"] / (2 * math.pi)
        n_gamma = 2 * zeta3() / math.pi ** 2 * (xx["k_B"] * xx["T_CMB"] / (hbar * xx["c"])) ** 3
        mpc = xx["au"] * 648000 / math.pi * 10 ** 6
        rho_c100 = 3 * (100 * 1000 / mpc) ** 2 / (8 * math.pi * xx["G"])
        return xx["Omega_b_h2"] * rho_c100 / xx["m_p"] / n_gamma
    out["eta_B"] = eta(x)
    out["eta_B_sigma"] = _propagate(eta, ("Omega_b_h2", "T_CMB", "G"))
    # S2. the Standard Model
    n_f = sum(copies for name, _, _, _, _, copies in SM_FIELDS if name == "L")
    n_h = sum(copies for _, _, _, _, kind, copies in SM_FIELDS if kind == "complex_scalar")
    sph = sphaleron_conversion(n_f, n_h)
    out["sphaleron"] = {"delta_B_per_transition": n_f, "n_f": n_f, "n_h": n_h, **sph}
    lat = LITERATURE["ew_transition"]["value"]
    m_end, m_end_s = (float(v) for v in lat["endpoint_m_h"])
    t_c, t_c_s = (float(v) for v in lat["T_c"])
    mh = _comparison("m_h")[0]
    out["transition"] = {"endpoint_m_h": m_end, "endpoint_sigma": m_end_s, "m_h": mh,
                         "n_sigma_above": (mh - m_end) / m_end_s, "T_c": t_c, "T_c_sigma": t_c_s}
    r0 = flav["ratios"][flav["runner"].mt_msbar]
    ups = [r0[k] for k in ("m_u", "m_c", "m_t")]
    dns = [r0[k] for k in ("m_d", "m_s", "m_b")]
    prod = 1.0
    for ms_ in (ups, dns):
        for i in range(3):
            for j in range(i + 1, 3):
                prod *= ms_[j] ** 2 - ms_[i] ** 2
    j_cp = _comparison("J")[0]
    out["cp_measure"] = {"J": j_cp, "delta_CP": j_cp * prod / t_c ** 12, "T": t_c}
    # S3. leptogenesis
    dof = relativistic_dof(extra_majorana=1)
    f_eta = float(sph["B_over_BminusL"]) * Fr(3, 4) * float(dof["g_s_today"] / dof["g_star"])
    out["leptogenesis"] = {"eta_per_epsilon_kappa": f_eta, "g_star": dof["g_star"], "g_s_today": dof["g_s_today"]}
    v_h = flav["runner"].v / math.sqrt(2)                       # <H> = v / sqrt2
    eps_min = out["eta_B"] / abs(f_eta)
    # the SM bound on the CP asymmetry, |epsilon_1| <= 3 M_1 (m_3 - m_1) / (16 pi <H>^2) (Buchmuller, Di Bari,
    # Plumacher, eq. 31; Davidson-Ibarra's eq. 17 is written for the MSSM, whose asymmetry is twice as large)
    rows = []
    for o, rec in nus["orderings"].items():
        ms_ = rec["masses_at_m0_0"]
        dm = (max(ms_) - min(ms_)) * 10 ** -9                    # GeV
        m1_min = eps_min * 16 * math.pi * v_h ** 2 / (3 * dm)
        rows.append({"ordering": o, "m3_minus_m1_eV": dm * 10 ** 9, "M1_min": m1_min,
                     "window_top": rec["seesaw"]["M_max_perturbative"],
                     "window_open": m1_min < rec["seesaw"]["M_max_perturbative"]})
    out["leptogenesis"]["epsilon_min"] = eps_min
    out["leptogenesis"]["rows"] = rows
    # the efficiency: kappa_f(K), K = m~_1 / m_*, over the natural range m_sol <= m~_1 <= m_atm (NO, m0 = 0)
    g_sm = relativistic_dof()["g_star"]
    m_star = equilibrium_neutrino_mass(v_h, planck["E_P_GeV"], float(g_sm))
    ms_no = nus["orderings"]["NO"]["masses_at_m0_0"]
    m_sol, m_atm_ = ms_no[1], ms_no[2]
    no_min = rows[0]["M1_min"]
    eff = []
    n_k = int(num("nu_m0_points"))
    for k in range(n_k):
        mt_ = m_sol * (m_atm_ / m_sol) ** (k / (n_k - 1))
        z_b, kap_ = leptogenesis_efficiency(mt_ / m_star)
        eff.append({"m_tilde_eV": mt_, "K": mt_ / m_star, "z_B": z_b, "kappa": kap_, "M1_min": no_min / kap_})
    out["leptogenesis"]["m_star_eV"] = m_star
    out["leptogenesis"]["efficiency"] = eff
    out["leptogenesis"]["M1_min_natural"] = (eff[0]["M1_min"], eff[-1]["M1_min"])
    # Davidson-Ibarra's own example: epsilon > 1e-6 needs M_1 > 4e9 GeV (their text, m_3 ~ the atmospheric mass)
    m_atm = nus["orderings"]["NO"]["seesaw"]["m_heaviest_eV"] * 10 ** -9
    out["leptogenesis"]["di_example_M1"] = 10 ** -6 * 8 * math.pi * v_h ** 2 / (3 * m_atm)   # their normalization
    return out


# =============================================================================
# 6r. PART T: SO(10)
# =============================================================================
# SO(10) puts a whole family, with a right-handed neutrino, into one 16. What that fixes:
#   T1. Group theory (exact): the 16's content is Part R's family plus nu^c; gauging B - L is
#       anomaly-free only with nu^c; the GUT normalization of hypercharge, sin^2 theta_W = 3/8 at
#       the unification scale, from traces over the 16.
#   T2. Minimal Yukawas (one 10_H): M_u ~ M_d ~ M_e ~ M_nu^D, so V = 1 and m_c/m_t = m_s/m_b =
#       m_mu/m_tau at M_GUT; tested with Part B's running ratios.
#   T3. t-b-tau unification (one 10_H in the MSSM): y_t = y_b = y_tau at M_GUT, with Part I's scales;
#       tan(beta) scanned; the SUSY threshold to m_b it would need.
#   T4. Non-supersymmetric SO(10) through Pati-Salam SU(4) x SU(2)_L x SU(2)_R at M_I: one-loop
#       running, b_i from the field content (fermions in (4,2,1) + (4bar,1,2), scalars (1,2,2) and
#       (10,1,3)); the three measured couplings fix M_I, M_GUT and alpha_GUT exactly (a linear
#       system), and then proton decay (Part Q) and the seesaw / leptogenesis scale (Parts P, S).
SO10_16 = (("Q", 3, 2), ("u^c", 3, 1), ("d^c", 3, 1), ("L", 1, 2), ("e^c", 1, 1), ("nu^c", 1, 1))


BL_CHARGE = {"Q": Fr(1, 3), "u^c": Fr(-1, 3), "d^c": Fr(-1, 3), "L": Fr(-1), "e^c": Fr(1), "nu^c": Fr(1)}


def bl_anomalies(with_nu_c: bool) -> Dict[str, Fr]:
    fields = [f for f in SO10_16 if with_nu_c or f[0] != "nu^c"]
    return {"SU3^2 (B-L)": sum(BL_CHARGE[n] * d2 for n, d3, d2 in fields if d3 == 3),
            "SU2^2 (B-L)": sum(BL_CHARGE[n] * d3 for n, d3, d2 in fields if d2 == 2),
            "grav^2 (B-L)": sum(BL_CHARGE[n] * d3 * d2 for n, d3, d2 in fields),
            "(B-L)^3": sum(BL_CHARGE[n] ** 3 * d3 * d2 for n, d3, d2 in fields)}


def weinberg_angle_at_unification() -> Dict[str, Fr]:
    """sin^2 theta_W = Tr T3^2 / Tr Q^2 over one 16 (any complete multiplet), and the GUT normalization."""
    hyp = {n: y for n, _, _, y, _, _ in SM_FIELDS}
    hyp["nu^c"] = Fr(0)
    t3sq = Fr(0)
    qsq = Fr(0)
    ysq = Fr(0)
    for n, d3, d2 in SO10_16:
        t3 = [Fr(1, 2), Fr(-1, 2)] if d2 == 2 else [Fr(0)]
        for t in t3:
            q = t + hyp[n]
            t3sq += d3 * t * t
            qsq += d3 * q * q
            ysq += d3 * hyp[n] ** 2
    return {"sin2_theta_W": t3sq / qsq, "GUT_norm": t3sq / ysq}


# --- T5. Every minimal SO(10) chain at one and two loops. A chain is the gauge group between M_I and
# M_GUT with its fields; its one- and two-loop b come from the field content by the same
# Machacek-Vaughn formulas as the SM's (gauge part). The SM runs at two loops below M_I (gauge part,
# as in Part I). Tree-level matching at M_I and M_GUT: the heavy-field thresholds are unknown.
#   PS     SU(4) x SU(2)_L x SU(2)_R, scalars (1,2,2) + (10,1,3)
#   PS+D   with D-parity: g_L = g_R above M_I; scalars add (10bar,3,1)
#   LR     SU(3) x SU(2)_L x SU(2)_R x U(1)_{B-L}, scalars (1,2,2,0) + (1,1,3,2)
#   LR+D   with D-parity: adds (1,3,1,2); g_L = g_R above M_I
# U(1)_{B-L} is normalized as in SO(10): X = sqrt(3/8) (B - L), so hypercharge matches as
# 1/alpha_1 = (3/5)/alpha_2R + (2/5)/alpha_X. Counting: each chain has exactly as many unknowns
# as conditions (M_I, M_GUT, alpha_GUT, and for LR without D-parity the split of hypercharge
# between SU(2)_R and B - L), so none predicts a coupling; the solution says where the scales are.
BL_NORM = Fr(3, 8)


def _rep_info(group: str, dim: int) -> Tuple[Fr, Fr]:
    """(Dynkin index T, Casimir C2) of an irreducible SU(N) representation, by dimension."""
    n = {"SU4": 4, "SU3": 3, "SU2": 2}[group]
    if dim == 1:
        return Fr(0), Fr(0)
    if dim == n:
        return Fr(1, 2), Fr(n * n - 1, 2 * n)
    if dim == n * n - 1:
        return Fr(n), Fr(n)
    if dim == n * (n + 1) // 2 and n in (3, 4):              # symmetric tensor (the 6 of SU(3), the 10 of SU(4))
        return Fr(n + 2, 2), Fr((n + 2) * (n - 1), n)
    if (n, dim) == (4, 6):                                   # antisymmetric tensor of SU(4)
        return Fr(n - 2, 2), Fr((n - 2) * (n + 1), n)
    raise ValueError(f"representation {dim} of {group} not tabulated")


def chain_b(groups: Sequence[str], fields, u1_norm: Fr = BL_NORM) -> Tuple[List[Fr], List[List[Fr]]]:
    """One- and two-loop gauge b of a product group. fields: (rep, kind, copies); rep lists the
    dimension under each SU(N) and, for the U(1), its charge (squared and normalized by u1_norm)."""
    k = len(groups)
    ca = [Fr(0) if g == "U1" else _rep_info(g, {"SU4": 15, "SU3": 8, "SU2": 3}[g])[1] for g in groups]
    b1 = [-Fr(11, 3) * c for c in ca]
    b2 = [[(-Fr(34, 3) * ca[i] ** 2 if i == j else Fr(0)) for j in range(k)] for i in range(k)]
    for rep, kind, copies in fields:
        dims = [1 if g == "U1" else r for g, r in zip(groups, rep)]
        size = math.prod(dims)
        s_i, c_i = [], []
        for g, r, d in zip(groups, rep, dims):
            t, c = (u1_norm * r * r, u1_norm * r * r) if g == "U1" else _rep_info(g, d)
            s_i.append(t * Fr(size, d))
            c_i.append(c)
        w1 = Fr(2, 3) if kind == "weyl" else Fr(1, 3)
        for i in range(k):
            b1[i] += w1 * copies * s_i[i]
            for j in range(k):
                if kind == "weyl":
                    b2[i][j] += copies * s_i[i] * (2 * c_i[j] + (Fr(10, 3) * ca[i] if i == j else 0))
                else:
                    b2[i][j] += copies * s_i[i] * (4 * c_i[j] + (Fr(2, 3) * ca[i] if i == j else 0))
    return b1, b2


# --- AA3. Dark-matter candidates fixed by their gauge interactions. Each is the lightest R-odd state of one more
# multiplet (Part AA1: a scalar 16 or a fermionic 10 or 45); with gauge interactions only, freeze-out fixes its mass
# (Cirelli, Fornengo, Strumia 2006, eqs. 11-13: tree-level s-wave, co-annihilations summed, couplings at M_Z).
DM_CANDIDATES = {
    # name: (SU(2)_L n, Y, spin "scalar"/"fermion", g_X internal dof, fields added to the SM's running, source)
    "fermion doublet (10's (1,2,+-1/2), Dirac)": (2, Fr(1, 2), "fermion", 8,
                                                  [((Fr(1, 2), 2, 1), "weyl", 1), ((Fr(-1, 2), 2, 1), "weyl", 1)]),
    "fermion triplet (45's (1,3,0), Majorana)": (3, Fr(0), "fermion", 6, [((Fr(0), 3, 1), "weyl", 1)]),
    "scalar doublet (16's (1,2,-1/2), inert)": (2, Fr(1, 2), "scalar", 4, [((Fr(1, 2), 2, 1), "scalar", 1)]),
}


def dm_sigma_v(n: int, y: Fr, spin: str, g_x: int, g2: float, gy: float, m: float) -> float:
    """<sigma_A v> (GeV^-2): Cirelli-Fornengo-Strumia eq. 12 (scalars) or 13 (fermions)."""
    y_ = float(y)
    if spin == "scalar":
        return (g2 ** 4 * (3 - 4 * n ** 2 + n ** 4) + 16 * y_ ** 4 * gy ** 4 + 8 * g2 ** 2 * gy ** 2 * y_ ** 2 * (n ** 2 - 1)) / (
            64 * math.pi * m ** 2 * g_x)
    return (g2 ** 4 * (2 * n ** 4 + 17 * n ** 2 - 19) + 4 * y_ ** 2 * gy ** 4 * (41 + 8 * y_ ** 2)
            + 16 * g2 ** 2 * gy ** 2 * y_ ** 2 * (n ** 2 - 1)) / (128 * math.pi * m ** 2 * g_x)


def sm_relativistic_dof() -> Fr:
    """g_SM with every SM state relativistic: 2 per gauge boson (12), 4 Higgs, 7/8 x 2 per Weyl fermion."""
    bos, fer = 2 * 12, 0
    for _, d3, d2, _, kind, copies in SM_FIELDS:
        if kind == "weyl":
            fer += 2 * d3 * d2 * copies
        else:
            bos += 2 * d3 * d2 * copies
    return bos + Fr(7, 8) * fer


def dm_relic_mass(name: str, omega_h2: float, sv_quartic: float = 0) -> Dict[str, float]:
    """The mass at which the candidate's freeze-out gives omega_h2 (CFS eq. 11: n/s = sqrt(180/(pi g)) /(M_Pl T_f
    <sigma v>), M/T_f = ln[g_X M M_Pl <sigma v>/(240 sqrt g)]; Omega h^2 = M (n/s) s_0/rho_c(h = 1)). sv_quartic: a
    quartic-coupling part of <sigma v>, sv_quartic/M^2 in CFS's normalization (Part T15i)."""
    n, y, spin, g_x, _ = DM_CANDIDATES[name]
    x = _float_inputs()
    a_em, s2 = 1 / x["alpha_em_inv_MZ"], x["s2_hat_Z"]
    g2, gy = math.sqrt(4 * math.pi * a_em / s2), math.sqrt(4 * math.pi * a_em / (1 - s2))
    m_pl = planck_units()["E_P_GeV"]
    g_sm = float(sm_relativistic_dof())
    gev = x["e_charge"] * 10 ** 9
    hbar_c = x["h"] / (2 * math.pi) * x["c"] / gev
    t_0 = x["k_B"] * x["T_CMB"] / gev
    s_0 = 2 * math.pi ** 2 / 45 * float(Fr(43, 11)) * t_0 ** 3                     # GeV^3, g_S today = 43/11 (Part S)
    mpc = x["au"] * 648000 / math.pi * 10 ** 6
    rho_c100 = 3 * (100 * 1000 / mpc) ** 2 / (8 * math.pi * x["G"]) * x["c"] ** 2 / gev * hbar_c ** 3

    def omega(m: float) -> Tuple[float, float]:
        sv = dm_sigma_v(n, y, spin, g_x, g2, gy, m) + sv_quartic / m ** 2
        x_f = math.log(g_x * m * m_pl * sv / (240 * math.sqrt(g_sm)))
        ys = math.sqrt(180 / (math.pi * g_sm)) / (m_pl * (m / x_f) * sv)
        return m * ys * s_0 / rho_c100, x_f
    lo, hi = math.log(10), math.log(10 ** 6)
    for _ in range(int(num("aa3_mass_bisections"))):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if omega(math.exp(mid))[0] < omega_h2 else (lo, mid)
    m = math.exp((lo + hi) / 2)
    return {"M_GeV": m, "x_f": omega(m)[1], "g_SM": g_sm}


def dm_candidate_running(name: str) -> Tuple[List[Fr], List[List[Fr]]]:
    """The SM's one- and two-loop b with the candidate added (chain_b over the field content, as sm_as_chain)."""
    fields = [((y, d2, d3), "weyl" if kind == "weyl" else "scalar", copies) for _, d3, d2, y, kind, copies in SM_FIELDS]
    return chain_b(("U1", "SU2", "SU3"), fields + DM_CANDIDATES[name][4], GUT_NORM)


# the candidate the PS+15 hypothesis carries (AA3 computes why the others cannot be added: they spoil unification)
PS15_DM = "scalar doublet (16's (1,2,-1/2), inert)"


def _ps15_sm_step() -> Tuple[float, List[Fr], List[List[Fr]]]:
    b1_, b2_ = dm_candidate_running(PS15_DM)
    return (dm_relic_mass(PS15_DM, _comparison("Omega_c_h2")[0])["M_GeV"], b1_, b2_)


def so10_chains() -> Dict[str, Dict[str, Any]]:
    n_f = sum(copies for name, _, _, _, _, copies in SM_FIELDS if name == "L")
    ps = [((4, 2, 1), "weyl", n_f), ((4, 1, 2), "weyl", n_f), ((1, 2, 2), "scalar", 1), ((10, 1, 3), "scalar", 1)]
    lr = [((3, 2, 1, Fr(1, 3)), "weyl", n_f), ((3, 1, 2, Fr(-1, 3)), "weyl", n_f),
          ((1, 2, 1, Fr(-1)), "weyl", n_f), ((1, 1, 2, Fr(1)), "weyl", n_f),
          ((1, 2, 2, Fr(0)), "scalar", 1), ((1, 1, 3, Fr(2)), "scalar", 1)]
    out = {"PS": {"groups": ("SU4", "SU2", "SU2"), "fields": ps, "D": False},
           "PS+D": {"groups": ("SU4", "SU2", "SU2"), "fields": ps + [((10, 3, 1), "scalar", 1)], "D": True},
           "LR": {"groups": ("SU3", "SU2", "SU2", "U1"), "fields": lr, "D": False},
           "LR+D": {"groups": ("SU3", "SU2", "SU2", "U1"), "fields": lr + [((1, 3, 1, Fr(2)), "scalar", 1)], "D": True},
           # T15: Pati-Salam with the 126's (15,2,2) near M_I (complex, as in the 126). Part Y's selection rule holds only
           # if the whole (15,2,2) sits at M_GUT; light near M_I, the B - L vev mixes the 10's and the 126's doublets, so
           # the light Higgs is a 10-126 mixture and the 10 + 126 sum rule applies at M_I, where SU(4) breaks
           "PS+15": {"groups": ("SU4", "SU2", "SU2"), "fields": ps + [((15, 2, 2), "scalar", 1)], "D": False,
                     # AA3: with the hypothesis's dark-matter candidate (the inert doublet) in the SM stage
                     "sm_step": _ps15_sm_step()}}
    for c in out.values():
        c["b1"], c["b2"] = chain_b(c["groups"], c["fields"])
    return out


def _run_inv(inv: List[float], b1: List[float], b2: List[List[float]], t0: float, t1: float, loops: int) -> List[float]:
    """1/alpha_i from ln mu = t0 to t1 (RK4, the script's unification step)."""
    n = max(1, math.ceil(abs(t1 - t0) / num("unif_step")))
    h = (t1 - t0) / n
    k = len(inv)

    def rhs(v: List[float]) -> List[float]:
        a = [1 / x_ for x_ in v]
        return [-b1[i] / (2 * math.pi) - (sum(b2[i][j] * a[j] for j in range(k)) / (8 * math.pi ** 2) if loops == 2 else 0)
                for i in range(k)]
    for _ in range(n):
        inv = _rk4(rhs, inv, h)
    return inv


# 5c. The MS-bar matching constant of the heavy vector bosons. With two-loop running, one-loop matching is the
# consistent order, and in MS-bar a heavy vector (with its eaten Goldstone, b = -21/6 T) leaves a constant even at
# mu = M_V: Langacker-Polonsky 1993 (hep-ph/9210235) eq. 12 with footnote 9's C^1 = 1/21 gives
# 1/alpha_i(low) = 1/alpha_i(high combination) - T_i(heavy V)/(12 pi), T_i the heavy vectors' Dynkin index under
# the low group's factor i (= C2(G) - C2(G_i) for simple G; Hall 1981). No free number: the heavy vectors are the
# broken generators. Their mass splittings (the logarithms) are T12/T13's thresholds.
HEAVY_VECTORS = {
    # at M_GUT, SO(10) -> the chain's group: (rep in the chain's notation, real copies: 2 for a complex pair)
    "SU4": [((6, 2, 2), 1)],
    "SU3": [((3, 2, 2, Fr(-2, 3)), 2), ((3, 1, 1, Fr(4, 3)), 2)],
}


HEAVY_VECTORS_MI = {
    # at M_I, the chain's group -> SM: (SU(3) dim, SU(2)_L dim, Y, real copies); PS: leptoquarks and W_R; LR: W_R
    "SU4": [(3, 1, Fr(2, 3), 2), (1, 1, Fr(1), 2)],
    "SU3": [(1, 1, Fr(1), 2)],
}


def vector_threshold_constants(chain: Dict[str, Any]) -> Dict[str, List[Fr]]:
    """T_i(heavy vectors) at M_GUT (per factor of the chain's group) and at M_I (per SM factor U(1)_Y GUT-normalized,
    SU(2)_L, SU(3)), from HEAVY_VECTORS by the same index rules as chain_b."""
    groups = chain["groups"]
    t_g = [Fr(0)] * len(groups)
    for rep, copies in HEAVY_VECTORS[groups[0]]:
        dims = [1 if g == "U1" else r for g, r in zip(groups, rep)]
        size = math.prod(dims)
        for i, (g, r, d) in enumerate(zip(groups, rep, dims)):
            t = BL_NORM * r * r if g == "U1" else _rep_info(g, d)[0]
            t_g[i] += copies * t * Fr(size, d)
    t_i = [Fr(0)] * 3
    for d3, d2, y, copies in HEAVY_VECTORS_MI[groups[0]]:
        t_i[0] += copies * GUT_NORM * y * y * d3 * d2
        t_i[1] += copies * _rep_info("SU2", d2)[0] * d3
        t_i[2] += copies * _rep_info("SU3", d3)[0] * d2
    return {"M_GUT": t_g, "M_I": t_i}


def solve_chain(chain: Dict[str, Any], x: Dict[str, float], loops: int,
                shifts: Sequence[float] | None = None, vector_constants: bool | None = None) -> Dict[str, Any]:
    """Newton's method on the chain's conditions; unknowns u = (t_I, t_G[, inv_2R(M_I)]) in ln mu.
    shifts: a threshold correction added to each matching condition (in 1/alpha). vector_constants: the heavy
    vectors' MS-bar matching constants at M_I and M_GUT (5c); by default on at two loops, off at one.
    chain["step"] = (r, b1, b2), optional (T15b): above M_step = r M_I the running uses b1, b2 instead (a multiplet
    entering at M_step; below it the chain's own b; at or above M_GUT the step is never reached).
    chain["sm_step"] = (M, b1, b2), optional (AA3): between M and M_I the SM stage runs with b1, b2 (a light multiplet,
    e.g. the dark-matter candidate, entering at M)."""
    a, s2 = 1 / x["alpha_em_inv_MZ"], x["s2_hat_Z"]
    inv0 = [float(GUT_NORM) * (1 - s2) / a, s2 / a, 1 / x["alpha_s_MZ"]]
    sm1 = [float(v) for v in sm_gauge_b()]
    sm2 = [[float(v) for v in r] for r in (sm_two_loop_b() if loops == 2 else [[0] * 3] * 3)]
    b1 = [float(v) for v in chain["b1"]]
    b2 = [[float(v) for v in r] for r in chain["b2"]]
    gn = float(GUT_NORM)
    t_z = math.log(x["M_Z"])
    free_split = chain["groups"][0] == "SU3" and not chain["D"]
    if vector_constants is None:
        vector_constants = loops == 2
    vc = vector_threshold_constants(chain)
    k12 = 12 * math.pi
    c_mi = [float(t_) / k12 if vector_constants else 0.0 for t_ in vc["M_I"]]
    c_g = [float(t_ - vc["M_GUT"][1]) / k12 if vector_constants else 0.0 for t_ in vc["M_GUT"]]

    sms = chain.get("sm_step")

    def at_mi(u: List[float]) -> List[float]:
        if sms and math.log(sms[0]) < u[0]:
            t_m = max(math.log(sms[0]), t_z)
            s = _run_inv(inv0, sm1, sm2, t_z, t_m, loops)
            h1 = [float(v) for v in sms[1]]
            h2 = [[float(v) for v in r] for r in (sms[2] if loops == 2 else [[0] * 3] * 3)]
            s = _run_inv(s, h1, h2, t_m, u[0], loops)
        else:
            s = _run_inv(inv0, sm1, sm2, t_z, u[0], loops)
        i1, i2, i3 = (s_ + c_ for s_, c_ in zip(s, c_mi))           # 1/alpha of the high group's combinations
        if chain["groups"][0] == "SU4":                  # alpha_4 = alpha_3; 2R from hypercharge
            return [i3, i2, (i1 - (1 - gn) * i3) / gn]
        r = u[2] if free_split else i2                    # LR: inv_2R free, or = inv_2L with D-parity
        return [i3, i2, r, (i1 - gn * r) / (1 - gn)]

    step = chain.get("step")

    def run_up(start: List[float], u: List[float]) -> List[float]:
        if not step:
            return _run_inv(start, b1, b2, u[0], u[1], loops)
        t_s = min(u[0] + math.log(step[0]), u[1])
        mid = _run_inv(start, b1, b2, u[0], t_s, loops)
        bh1 = [float(v) for v in step[1]]
        bh2 = [[float(v) for v in r] for r in step[2]]
        return _run_inv(mid, bh1, bh2, t_s, u[1], loops) if t_s < u[1] else mid

    def residuals(u: List[float]) -> List[float]:
        start = at_mi(u)
        top = run_up(start, u)
        # unification in MS-bar: 1/alpha_i(M_GUT) = 1/alpha_G - T_i/(12 pi), so top_i - top_2L = -(T_i - T_2L)/(12 pi)
        res = [top[0] - top[1] + c_g[0]] + [top[i] - top[1] + c_g[i] for i in range(2, len(top))]
        if chain["D"] and chain["groups"][0] == "SU4":
            res = [res[0], start[2] - start[1]]           # D-parity: g_R = g_L at M_I (then equal above)
        elif chain["D"]:
            res = [res[0], res[2]]                        # 2R = 2L above M_I automatically
        if shifts:
            res = [r_ + d_ for r_, d_ in zip(res, shifts)]
        return res
    u = [math.log(10 ** 11), math.log(10 ** 16)] + ([inv0[1]] if free_split else [])
    h_ = num("unif_ms_deriv_step")
    for _ in range(int(num("unif_iterations"))):
        f0 = residuals(u)
        if max(abs(v) for v in f0) < num("unif_tol"):
            break
        jac = []
        for k in range(len(u)):
            du = list(u)
            du[k] += h_
            jac.append([(fa - fb) / h_ for fa, fb in zip(residuals(du), f0)])
        # solve J^T rows: jac[k][i] = d res_i / d u_k
        n = len(u)
        m = [[jac[k][i] for k in range(n)] + [-f0[i]] for i in range(n)]
        for i in range(n):
            piv = max(range(i, n), key=lambda r_: abs(m[r_][i]))
            m[i], m[piv] = m[piv], m[i]
            for r_ in range(n):
                if r_ != i:
                    f = m[r_][i] / m[i][i]
                    m[r_] = [p - f * q for p, q in zip(m[r_], m[i])]
        u = [u[i] + m[i][n] / m[i][i] for i in range(n)]
    f0 = residuals(u)
    top = run_up(at_mi(u), u)
    # alpha_G itself: 1/alpha_G = 1/alpha_2L(M_GUT) + T_2L/(12 pi)
    inv_g = top[1] + (float(vc["M_GUT"][1]) / k12 if vector_constants else 0.0)
    return {"M_I": math.exp(u[0]), "M_GUT": math.exp(u[1]), "alpha_GUT": 1 / inv_g, "inv_alpha_MI": at_mi(u),
            "vector_constants": vector_constants,
            "residual": max(abs(v) for v in f0), "consistent": t_z < u[0] < u[1]}


def sm_as_chain() -> Tuple[List[Fr], List[List[Fr]]]:
    """The SM's own content through chain_b: must equal sm_gauge_b and sm_two_loop_b (a check)."""
    fields = [((y, d2, d3), "weyl" if kind == "weyl" else "scalar", copies)
              for _, d3, d2, y, kind, copies in SM_FIELDS]
    return chain_b(("U1", "SU2", "SU3"), fields, GUT_NORM)


# --- T6. What lambda(M_I) is. Integrating out the heavy scalar whose vev breaks the chain at M_I
# shifts the SM quartic at tree level (Elias-Miro, Espinosa, Giudice, Lee, Strumia 2012, eq. 5):
#   lambda_SM(M_I) = lambda_H(M_I) - delta_lambda,  delta_lambda = lambda_HS^2 / lambda_S >= 0,
# with the same normalization as Part L (m_h^2 = 2 lambda v^2). delta_lambda is unknown, so
# lambda(M_I) = 0 is not a condition of the theory. What is fixed: below M_I the SM's own lambda
# must stay positive for a stable vacuum, and above it lambda_H = lambda_SM + delta_lambda can stay
# positive. So the threshold can stabilize the vacuum only if M_I lies below the scale mu_0 where the
# SM's lambda (measured m_h, Part L's running) turns negative; lambda(M_I) = 0 is the boundary M_I = mu_0.
def lambda_at_scale(crit: Dict[str, Any], m_h: float, mu: float, overrides: Dict[str, float] | None = None) -> float:
    big_mt, _, full = anchored_state(overrides, m_h, crit.get("smdr"))
    return run_sm(full[:6] + [full[6]], big_mt, mu, 3, int(num("crit_steps_per_efold")))[6]


def instability_scale(crit: Dict[str, Any], m_h: float, overrides: Dict[str, float] | None = None) -> float:
    """mu_0 where lambda turns negative (bisection in ln mu between M_t and M_P), or NaN if it never does."""
    big_mt = inp("M_t") if not overrides or "M_t" not in overrides else overrides["M_t"]
    lo, hi = math.log(big_mt), math.log(crit["planck"]["M_P"])
    if lambda_at_scale(crit, m_h, math.exp(hi), overrides) > 0:
        return math.nan
    for _ in range(int(num("crit_iterations"))):
        mid = (lo + hi) / 2
        if lambda_at_scale(crit, m_h, math.exp(mid), overrides) > 0:
            lo = mid
        else:
            hi = mid
    return math.exp((lo + hi) / 2)


def chain_vacuum(crit: Dict[str, Any], chains: Dict[str, Dict[str, Any]]) -> Dict[str, Any]:
    mh = _comparison("m_h")[0]
    mu0 = instability_scale(crit, mh)
    s_t = sig("M_t")
    band = [instability_scale(crit, mh, {"M_t": inp("M_t") + k * s_t}) for k in (-1, 1)]
    rows = {}
    for nm, ch in chains.items():
        m_i = ch["loop2"]["M_I"]
        lam = lambda_at_scale(crit, mh, m_i)
        rows[nm] = {"M_I": m_i, "lambda_SM_at_MI": lam, "below_mu0": m_i < mu0,
                    "ln_MI_over_mu0": math.log(m_i / mu0), "stabilizable": lam > 0}
    return {"mu0": mu0, "mu0_band_Mt": sorted(b for b in band if math.isfinite(b)), "rows": rows}


def m_r_ceiling(sol: Dict[str, Any]) -> float:
    """The heaviest right-handed neutrino a chain allows: its M_I is the W_R mass, M_WR = g_R v_R, and the Delta_R
    coupling gives M_N = 2 f v_R, so with f <= sqrt(4 pi) every M_N (M_1 included) is at most 2 sqrt(4 pi) M_I / g_R(M_I).
    One ceiling for every stage that needs the B - L scale (Parts T7, U and Y4 use the same one)."""
    g_r = math.sqrt(4 * math.pi / sol["inv_alpha_MI"][2])
    return 2 * math.sqrt(4 * math.pi) * sol["M_I"] / g_r


# Pati-Salam's RGE for the Majorana coupling f (theory/ps15_majorana.py derives it)
MAJORANA_K = 17.0


MAJORANA_C4 = 45 / 4


MAJORANA_C2 = 9 / 2


def majorana_ceiling(sol: Dict[str, Any], chain: str = "PS+15", n: int = 4000, check: bool = True) -> Dict[str, Any]:
    """The largest f_3(M_I) that stays <= sqrt(4 pi) up to M_GUT: 16 pi^2 df/dt = 17 f^3 - (45/4 g4^2 + 9/2 g_R^2) f
    (theory/ps15_majorana.py derives it), the chain's couplings at M_I run up at one loop with its b's; then
    M_R,3 <= 2 f_max v_R = 2 f_max M_I / g_R. Pati-Salam's coefficients, so for the chains with SU(4) above M_I;
    Part U's PS+15 neutrino row and the inverse sim's I5 use it."""
    inv0 = [float(a_) for a_ in sol["inv_alpha_MI"]]
    b1 = [float(b_) for b_ in so10_chains()[chain]["b1"]]
    t0, t1 = math.log(sol["M_I"]), math.log(sol["M_GUT"])
    k16 = 16 * math.pi ** 2

    def rhs(t: float, f: float) -> float:
        g4s, grs = (4 * math.pi / (inv0[i_] - b1[i_] / (2 * math.pi) * (t - t0)) for i_ in (0, 2))
        return f * (MAJORANA_K * f * f - MAJORANA_C4 * g4s - MAJORANA_C2 * grs) / k16

    def stays(f0: float, steps: int) -> bool:
        h_, t, f = (t1 - t0) / steps, t0, f0
        for _ in range(steps):
            k1 = rhs(t, f)
            k2 = rhs(t + h_ / 2, f + h_ / 2 * k1)
            k3 = rhs(t + h_ / 2, f + h_ / 2 * k2)
            k4 = rhs(t + h_, f + h_ * k3)
            f += h_ / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            t += h_
            if not math.isfinite(f) or f > PERTURBATIVE_LIMIT:
                return False
        return True

    def bisect(steps: int) -> float:
        lo, hi = 0.0, PERTURBATIVE_LIMIT
        for _ in range(50):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if stays(mid, steps) else (lo, mid)
        return lo
    f_max = bisect(n)
    g_r = math.sqrt(4 * math.pi / inv0[2])
    return {"f_max": f_max, "f_max_2n": bisect(2 * n) if check else None, "M_R_max_over_M_I": 2 * f_max / g_r, "g_R": g_r}


def chain_thresholds(chain: Dict[str, Any], x: Dict[str, float], base: Dict[str, Any], a_l: float,
                     tau_limit: float, mu0: float, m1_nat: float) -> Dict[str, Any]:
    """Every corner of the threshold box |delta_k| <= threshold_band (in 1/alpha, one per matching
    condition), two loops: the ranges of M_I, M_GUT and tau_p, and whether any verdict flips."""
    d_max = num("threshold_band")
    n_cond = 3 if (chain["groups"][0] == "SU3" and not chain["D"]) else 2
    rows = []
    for signs in itertools.product((-1, 0, 1), repeat=n_cond):
        r_ = solve_chain(chain, x, 2, [s_ * d_max for s_ in signs])
        if not r_["consistent"] or r_["residual"] > num("unif_tol") * 100:
            continue
        r_["tau_p_years"] = proton_lifetime(x, r_["M_GUT"], r_["alpha_GUT"], None, a_l, chain, r_)
        rows.append(r_)
    mi = [r_["M_I"] for r_ in rows]
    mg = [r_["M_GUT"] for r_ in rows]
    tau = [r_["tau_p_years"] for r_ in rows]
    base_p = base["tau_p_years"] > tau_limit
    base_v = base["M_I"] < mu0
    base_a = m_r_ceiling(base) >= m1_nat
    return {"band": d_max, "corners": len(rows), "M_I": (min(mi), max(mi)), "M_GUT": (min(mg), max(mg)),
            "tau_p": (min(tau), max(tau)),
            "proton_flips": any((t_ > tau_limit) != base_p for t_ in tau),
            "vacuum_flips": any((m_ < mu0) != base_v for m_ in mi),
            "leptogenesis_flips": any((m_r_ceiling(r_) >= m1_nat) != base_a for r_ in rows)}


# --- T8. The heavy spectrum at M_GUT, by group theory. SO(10) -> Pati-Salam without D-parity is broken
# by the D-odd singlet of a 210; the 126 (whose (10bar,1,3) breaks PS at M_I) and the 10 (whose (1,2,2) holds
# the light Higgs) have their other components at M_GUT. Under SU(4) x SU(2)_L x SU(2)_R:
#   210 = (1,1,1) + (15,1,1) + (15,3,1) + (15,1,3) + (6,2,2) + (10,2,2) + (10bar,2,2)
#   126 = (6,1,1) + (10,3,1) + (10bar,1,3) + (15,2,2)            10 = (6,1,1) + (1,2,2)
# The (6,2,2) of the 210 is eaten by the heavy vectors (6,2,2), whose mass defines M_GUT. Each remaining
# heavy multiplet h with mass M_h shifts the couplings at M_GUT by (b_i^h / 2 pi) ln(M_h / M_GUT) (leading
# log; b_i^h its one-loop contribution). The masses come from the unknown scalar potential: each is
# scanned within a factor heavy_mass_spread of M_GUT, the response is linear in the logs, so every
# extreme follows from one solve per multiplet.
SO10_TO_PS = {10: ((6, 1, 1), (1, 2, 2)),
              126: ((6, 1, 1), (10, 3, 1), (10, 1, 3), (15, 2, 2)),
              210: ((1, 1, 1), (15, 1, 1), (15, 3, 1), (15, 1, 3), (6, 2, 2), (10, 2, 2), (10, 2, 2))}


SO10_INDEX = {10: 1, 126: 35, 210: 56}                       # Dynkin indices, the 10 normalized to 1


def so10_decomposition_index(rep: int) -> List[Fr]:
    """Sum of the components' Dynkin indices under SU(4), SU(2)_L, SU(2)_R: each must equal the SO(10)
    index (embedding index 1), a check of the decompositions T8 uses."""
    tot = [Fr(0)] * 3
    for comp in SO10_TO_PS[rep]:
        size = math.prod(comp)
        for i, (g, d) in enumerate(zip(("SU4", "SU2", "SU2"), comp)):
            tot[i] += _rep_info(g, d)[0] * Fr(size, d)        # T(fund) = 1/2 gives T(10 of SO(10)) = 1
    return tot


PS_GUT_HEAVY = (("210: (15,1,1)", (15, 1, 1), "real"), ("210: (15,3,1)", (15, 3, 1), "real"),
                ("210: (15,1,3)", (15, 1, 3), "real"), ("210: (10,2,2) + conj.", (10, 2, 2), "complex"),
                ("126: (6,1,1)", (6, 1, 1), "complex"), ("126: (10,3,1)", (10, 3, 1), "complex"),
                ("126: (15,2,2)", (15, 2, 2), "complex"), ("10: (6,1,1)", (6, 1, 1), "complex"))


def heavy_b(rep: Tuple[int, int, int], kind: str) -> List[Fr]:
    """One-loop b of one scalar multiplet under SU(4), SU(2)_L, SU(2)_R (real: 1/6, complex: 1/3 S)."""
    w_ = Fr(1, 6) if kind == "real" else Fr(1, 3)
    size = math.prod(rep)
    return [w_ * _rep_info(g, d)[0] * Fr(size, d) for g, d in zip(("SU4", "SU2", "SU2"), rep)]


def heavy_spectrum_band(chain: Dict[str, Any], x: Dict[str, float], base: Dict[str, Any], a_l: float) -> Dict[str, Any]:
    """d(ln M_I, ln M_GUT, ln tau_p)/d ln(M_h/M_GUT) per multiplet, and the extremes for |ln| <= ln(spread)."""
    spread = math.log(num("heavy_mass_spread"))
    rows = []
    for name, rep, kind in PS_GUT_HEAVY:
        bh = [float(v) for v in heavy_b(rep, kind)]
        delta = [bh_ / (2 * math.pi) for bh_ in bh]              # per unit ln(M_h/M_GUT)
        shifts = [delta[0] - delta[1], delta[2] - delta[1]]       # PS residuals: inv4 - inv2L, inv2R - inv2L
        r_ = solve_chain(chain, x, 2, shifts)
        tau = proton_lifetime(x, r_["M_GUT"], r_["alpha_GUT"], None, a_l, chain, r_)
        rows.append({"multiplet": name, "b": heavy_b(rep, kind),
                     "dlnMI": math.log(r_["M_I"] / base["M_I"]), "dlnMG": math.log(r_["M_GUT"] / base["M_GUT"]),
                     "dlntau": math.log(tau / base["tau_p_years"])})
    ext = {}
    for key in ("dlnMI", "dlnMG", "dlntau"):
        width = spread * sum(abs(r_[key]) for r_ in rows)
        ext[key] = width
    return {"spread": num("heavy_mass_spread"), "rows": rows,
            "M_I": (base["M_I"] * math.exp(-ext["dlnMI"]), base["M_I"] * math.exp(ext["dlnMI"])),
            "M_GUT": (base["M_GUT"] * math.exp(-ext["dlnMG"]), base["M_GUT"] * math.exp(ext["dlnMG"])),
            "tau_p": (base["tau_p_years"] * math.exp(-ext["dlntau"]), base["tau_p_years"] * math.exp(ext["dlntau"]))}


# --- T9. The 210's own potential: the masses T8 left unknown, calculated. The 210 is the antisymmetric
# tensor phi_ijkl of SO(10); its renormalizable potential is built from every invariant: the mass term
# S2 = phi.phi, the cubic C = phi_ijkl phi_klmn phi_mnij, and four quartics Q1 = S2^2,
# Q2 = A_lm A_ml (A_lm = phi_ijkl phi_ijkm), Q3 = B_(kl)(mn) B_(mn)(kl) (B = phi_ijkl phi_ijmn),
# Q4 = phi_ijkl phi_ijmn phi_kmop phi_lnop. With the vev on the Pati-Salam singlet phi_789,10 = v, each
# multiplet's mass is the curvature along one representative direction (SO(10) indices 0-5 for SO(6),
# 6-9 for SO(4)): (15,1,1) phi_0123; (6,2,2) phi_0789 (eaten: must be massless for every coupling, a
# check of the construction); (15,3,1) and (15,1,3) phi_0167 +- phi_0189; (10,2,2) phi_0126. The heavy
# vectors get M_V^2 = g^2 v^2 / 2 (generators normalized to index 1 on the 10), which defines M_GUT.
# The couplings are unknown: they are scanned (seeded) within a perturbative box, and a point counts
# only if the vacuum is a local minimum and the quartic part is positive along a fixed set of random
# directions (a necessary condition for a potential bounded below). Each viable point's masses then go
# into T8's responses: the fraction of viable potentials that passes each test is the calculated answer.
class _UniformStream:
    """Deterministic floats: the 64-bit linear congruential generator of _IntStream, top 53 bits."""

    def __init__(self, seed: int):
        self.s = seed

    def __call__(self) -> float:
        self.s = (self.s * 6364136223846793005 + 1442695040888963407) % (1 << 64)
        return (self.s >> 11) / (1 << 53)

    def uniform(self, lo: float, hi: float) -> float:
        return lo + (hi - lo) * self()

    def gauss(self) -> float:
        """Box-Muller."""
        u1 = self() or 1 / (1 << 53)
        return math.sqrt(-2 * math.log(u1)) * math.cos(2 * math.pi * self())


def _perm_sign(p: Sequence[int]) -> int:
    s_ = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s_ = -s_
    return s_


def _full_tensor(phi: Dict[Tuple[int, ...], float]) -> Dict[Tuple[int, ...], float]:
    out: Dict[Tuple[int, ...], float] = {}
    for key, v in phi.items():
        if v:
            for p in itertools.permutations(range(4)):
                idx = tuple(key[q] for q in p)
                out[idx] = out.get(idx, 0) + _perm_sign(p) * v
    return out


def so10_210_invariants(phi: Dict[Tuple[int, ...], float]) -> Dict[str, float]:
    f = _full_tensor(phi)
    s2 = sum(v * v for v in f.values())
    by3: Dict[Tuple[int, ...], List[Tuple[int, float]]] = {}
    by2: Dict[Tuple[int, ...], List[Tuple[Tuple[int, int], float]]] = {}
    for (i, j, k, l), v in f.items():
        by3.setdefault((i, j, k), []).append((l, v))
        by2.setdefault((i, j), []).append(((k, l), v))
    a: Dict[Tuple[int, int], float] = {}
    for lst in by3.values():
        for l, v in lst:
            for m, w_ in lst:
                a[(l, m)] = a.get((l, m), 0) + v * w_
    b: Dict[Tuple[Tuple[int, int], Tuple[int, int]], float] = {}
    for lst in by2.values():
        for kl, v in lst:
            for mn, w_ in lst:
                b[(kl, mn)] = b.get((kl, mn), 0) + v * w_
    rows: Dict[Tuple[int, int], List[Tuple[Tuple[int, int], float]]] = {}
    g_ = {((i, j), (k, l)): v for (i, j, k, l), v in f.items()}
    for (r, c), v in g_.items():
        rows.setdefault(r, []).append((c, v))
    cub = sum(v * w_ * g_.get((c2, r), 0) for (r, c), v in g_.items() for c2, w_ in rows.get(c, []))
    return {"S2": s2, "C": cub, "Q1": s2 * s2,
            "Q2": sum(v * a.get((m, l), 0) for (l, m), v in a.items()),
            "Q3": sum(v * b.get((mn, kl), 0) for (kl, mn), v in b.items()),
            "Q4": sum(v * b.get(((k, m), (l, n)), 0) for ((k, l), (m, n)), v in b.items())}


PS_SINGLET_210 = (6, 7, 8, 9)


PS_210_DIRECTIONS = {"(1,1,1)": (((6, 7, 8, 9), 1),), "(15,1,1)": (((0, 1, 2, 3), 1),),
                     "(6,2,2)": (((0, 7, 8, 9), 1),),
                     "(15,3,1)": (((0, 1, 6, 7), 1), ((0, 1, 8, 9), 1)),
                     "(15,1,3)": (((0, 1, 6, 7), 1), ((0, 1, 8, 9), -1)),
                     "(10,2,2)": (((0, 1, 2, 6), 1),)}


QUARTICS_210 = ("Q1", "Q2", "Q3", "Q4")


def potential_210_curvatures() -> Dict[str, Dict[str, float]]:
    """Per multiplet, the coefficient of each normalized coupling in m^2 / v^2 at the vacuum:
    V = -mu^2 S2/48 + eta C/24 + sum_a lambda_a Q_a/576, mu^2 fixed by the minimum (the cubic vanishes
    on the singlet). Exact second derivatives of the quartic polynomials from five points."""
    q0 = so10_210_invariants({PS_SINGLET_210: 1})
    norm = {"S2": 48, "C": 24, "Q1": 576, "Q2": 576, "Q3": 576, "Q4": 576}
    out = {}
    for name, d_ in PS_210_DIRECTIONS.items():
        nrm = math.sqrt(sum(c_ * c_ for _, c_ in d_))
        vals = []
        for t in (-2, -1, 0, 1, 2):
            phi = {PS_SINGLET_210: 1}
            for key, c_ in d_:
                phi[key] = phi.get(key, 0) + t * c_ / nrm
            vals.append(so10_210_invariants(phi))
        dd = {k: (-vals[4][k] + 16 * vals[3][k] - 30 * vals[2][k] + 16 * vals[1][k] - vals[0][k]) / 12 for k in vals[0]}
        # the mass term's curvature is 1 per unit; at the minimum mu^2 = 4 sum_a lambda_a Q_a(e)/576
        out[name] = {"eta": dd["C"] / norm["C"]}
        for q in QUARTICS_210:
            out[name][q] = (dd[q] - 4 * q0[q] * dd["S2"] / norm["S2"]) / norm[q]
    return out


# --- T10. The 126's masses from its couplings to <210>. The 126 is the self-dual part (*S = -i S) of a
# complex 5-form S_ijklm. With the 210's vev phi_789,10 = v, its invariants with the 126 are bilinear in S:
# the norm S*S, one cubic phi_ijkl S*_ijmno S_klmno (odd under D-parity) and the quartics
# (phi phi)_kl,mn S*_klopq S_mnopq, phi_ijkl phi_mnop S*_ijmnq S_klopq and A_lm S*_lnopq S_mnopq. Each is a
# Hermitian matrix on the 252 5-forms; on the self-dual subspace the Pati-Salam multiplets are its
# eigenspaces: (6,1,1) and (15,2,2) single basis forms, (10,3,1) and (10bar,1,3) the two combinations
# that the D-odd cubic splits (SU(2)_L-triplet = the self-dual SO(4) 2-form, as for the 210). The chain
# needs (10bar,1,3) light (its vev breaks PS at M_I): that fixes the 126's mass term, and the rest follow:
# m^2(10,3,1) = 2 eta_2 v exactly (only the cubic tells the two apart).
FIVE_SETS = tuple(itertools.combinations(range(10), 5))


FIVE_INDEX = {a_: n_ for n_, a_ in enumerate(FIVE_SETS)}


def _signed(seq: Sequence[int]) -> int:
    """Sign of the permutation that sorts seq; 0 if an index repeats."""
    if len(set(seq)) < len(seq):
        return 0
    return _perm_sign(seq)


def so10_126_mass_matrices(phi4: Dict[Tuple[int, ...], float] | None = None) -> Dict[str, Dict[Tuple[int, int], float]]:
    """The invariants bilinear in the 126 as matrices on the 252 5-forms, at the 210 vev phi4 (sorted components;
    by default the unit Pati-Salam singlet)."""
    phi = _full_tensor(phi4) if phi4 is not None else {t: _signed(t) for t in itertools.permutations(PS_SINGLET_210)}
    by2: Dict[Tuple[int, ...], List[Tuple[Tuple[int, ...], float]]] = {}
    by3: Dict[Tuple[int, ...], List[Tuple[int, float]]] = {}
    for t, v in phi.items():
        by2.setdefault(t[:2], []).append((t[2:], v))
        by3.setdefault(t[:3], []).append((t[3], v))
    pp: Dict[Tuple[int, ...], List[Tuple[Tuple[int, ...], float]]] = {}
    acc: Dict[Tuple[Tuple[int, ...], Tuple[int, ...]], float] = {}
    for lst in by2.values():
        for kl, v in lst:
            for mn, w_ in lst:
                acc[(kl, mn)] = acc.get((kl, mn), 0) + v * w_
    for (kl, mn), v in acc.items():
        pp.setdefault(kl, []).append((mn, v))
    a3: Dict[int, Dict[int, float]] = {}
    for lst in by3.values():
        for l, v in lst:
            for m, w_ in lst:
                a3.setdefault(l, {})[m] = a3.get(l, {}).get(m, 0) + v * w_
    mats: Dict[str, Dict[Tuple[int, int], float]] = {k: {} for k in ("norm", "cubic", "D", "E", "F")}

    def add(name: str, a_: Tuple[int, ...], u: Tuple[int, ...], val: float) -> None:
        sb = _signed(u)
        if sb and val:
            key = (FIVE_INDEX[a_], FIVE_INDEX[tuple(sorted(u))])
            mats[name][key] = mats[name].get(key, 0) + val * sb
    for a_ in FIVE_SETS:
        for t in itertools.permutations(a_):
            sa = _signed(t)
            add("norm", a_, t, sa)
            for kl, pv in by2.get(t[:2], []):
                add("cubic", a_, kl + t[2:], pv * sa)
                for op, p2 in by2.get(t[2:4], []):
                    add("E", a_, kl + op + t[4:], pv * p2 * sa)
            for mn, pv in pp.get(t[:2], []):
                add("D", a_, mn + t[2:], pv * sa)
            for m, pv in a3.get(t[0], {}).items():
                add("F", a_, (m,) + t[1:], pv * sa)
    return mats


def _selfdual(a_: Tuple[int, ...]) -> Dict[int, complex]:
    """The self-dual 126 vector built on e_A: (e_A + i sigma e_Ac)/sqrt2 with *e_A = sigma e_Ac."""
    comp = tuple(x_ for x_ in range(10) if x_ not in a_)
    return {FIVE_INDEX[a_]: 1 / math.sqrt(2), FIVE_INDEX[comp]: 1j * _signed(a_ + comp) / math.sqrt(2)}


def _hodge_vec(u: Dict[int, complex]) -> Dict[int, complex]:
    out: Dict[int, complex] = {}
    for n_, z in u.items():
        a_ = FIVE_SETS[n_]
        comp = tuple(x_ for x_ in range(10) if x_ not in a_)
        out[FIVE_INDEX[comp]] = out.get(FIVE_INDEX[comp], 0) + _signed(a_ + comp) * z
    return out


def _bilinear(m: Dict[Tuple[int, int], float], x_: Dict[int, complex], y_: Dict[int, complex]) -> complex:
    return sum(x_[a_].conjugate() * v * y_[b_] for (a_, b_), v in m.items() if a_ in x_ and b_ in y_)


def _combine(x_: Dict[int, complex], y_: Dict[int, complex], s_: int) -> Dict[int, complex]:
    out = {k: v / math.sqrt(2) for k, v in x_.items()}
    for k, v in y_.items():
        out[k] = out.get(k, 0) + s_ * v / math.sqrt(2)
    return out


def so10_126_coefficients() -> Dict[str, Any]:
    """Per PS multiplet of the 126, each invariant's eigenvalue (normalized to the norm), and checks."""
    mats = so10_126_mass_matrices()
    a1, a2 = _selfdual((0, 1, 2, 6, 7)), _selfdual((0, 1, 2, 8, 9))
    reps = {"(6,1,1)": _selfdual((0, 1, 2, 3, 4)), "(15,2,2)": _selfdual((0, 1, 2, 3, 6)),
            "(10,3,1)": _combine(a1, a2, 1), "(10bar,1,3)": _combine(a1, a2, -1)}
    n0 = _bilinear(mats["norm"], reps["(6,1,1)"], reps["(6,1,1)"]).real
    coef = {r_: {k: _bilinear(m, x_, x_).real / n0 for k, m in mats.items()} for r_, x_ in reps.items()}
    # checks: self-duality; the two p = 3 combinations do not mix; D-even invariants equal on them
    sd = max(abs(z + 1j * u[k]) for u in reps.values() for k, z in _hodge_vec(u).items())
    mix = max(abs(_bilinear(m, reps["(10,3,1)"], reps["(10bar,1,3)"])) / n0 for m in mats.values())
    deven = max(abs(coef["(10,3,1)"][k] - coef["(10bar,1,3)"][k]) for k in ("norm", "D", "E", "F"))
    return {"coefficients": coef, "selfdual_dev": sd, "p3_mixing": mix, "d_even_dev": deven}


# --- T11. The 10's couplings. 10 x 10 = 1 + 45 + 54 holds no 210, so there is no cubic H H phi; the one
# quartic that splits the 10 is H_i H_j A_ij with A_ij = phi_iklm phi_jklm (the trace part is universal). At
# the vev A_ij is 6 v^2 on the SO(4) indices and 0 on the SO(6) ones: it splits the doublet (1,2,2) from the
# colour triplet (6,1,1). 10 x 126 holds the 210, so the cubic H_i S_ijklm phi_jklm exists; at the vev it
# picks S_i6789, the 126's own (6,1,1): the two colour triplets mix. The light Higgs needs the (1,2,2) light
# (at M_I, in this chain), which fixes the 10's mass term: the doublet-triplet splitting, a tuning of the
# 10's mass against its coupling to <210> to (M_I / M_GUT)^2.
def so10_10_splitting(phi4: Dict[Tuple[int, ...], float] | None = None) -> Dict[Tuple[int, int], float]:
    """A_ij = phi_iklm phi_jklm at the 210 vev phi4 (default: the unit Pati-Salam singlet; full index sums)."""
    phi = _full_tensor(phi4) if phi4 is not None else {t: _signed(t) for t in itertools.permutations(PS_SINGLET_210)}
    by3: Dict[Tuple[int, ...], List[Tuple[int, float]]] = {}
    for t, v in phi.items():
        by3.setdefault(t[1:], []).append((t[0], v))
    a_: Dict[Tuple[int, int], float] = {}
    for lst in by3.values():
        for i, v in lst:
            for j, w_ in lst:
                a_[(i, j)] = a_.get((i, j), 0) + v * w_
    return a_


def potential_context(heavy: Dict[str, Any], alpha_gut: float, rng: "_UniformStream", light15: bool) -> Dict[str, Any]:
    """What one point of T9-T11's potential needs: the curvatures, the bounded-below directions (drawn from rng), the
    heavy multiplets' responses, the 126's coefficients and the 10's splitting (Part T15h: light15 fixes one 126 coupling)."""
    keys = list(itertools.combinations(range(10), 4))
    dirs = []
    for _ in range(int(num("potential_directions"))):
        vec = [rng.gauss() for _ in keys]
        nrm = math.sqrt(sum(v * v for v in vec))
        dirs.append(so10_210_invariants({k_: v / nrm for k_, v in zip(keys, vec)}))
    c126 = so10_126_coefficients()["coefficients"]
    scale = {k: max(abs(c126[r_][k]) for r_ in c126) for k in ("cubic", "D", "E")}
    light = "(10bar,1,3)"
    names126 = {"(6,1,1)": "126: (6,1,1)", "(10,3,1)": "126: (10,3,1)", "(15,2,2)": "126: (15,2,2)"}
    c15 = {k: (c126["(15,2,2)"][k] - c126[light][k]) / scale[k] for k in ("cubic", "D", "E")}
    if light15:
        names126.pop("(15,2,2)")
    a10 = so10_10_splitting()
    a_max = max(abs(v_) for v_ in a10.values())
    return {"curv": potential_210_curvatures(), "dirs": dirs, "resp": {r_["multiplet"]: r_ for r_ in heavy["rows"]},
            "names": {"(15,1,1)": "210: (15,1,1)", "(15,3,1)": "210: (15,3,1)", "(15,1,3)": "210: (15,1,3)",
                      "(10,2,2)": "210: (10,2,2) + conj."},
            "g2": 4 * math.pi * alpha_gut, "c126": c126, "scale": scale, "light": light, "names126": names126,
            "c15": c15, "k_fix": max(c15, key=lambda k: abs(c15[k])), "light15": light15, "a10": a10,
            "split10": (a10.get((0, 0), 0) - a10.get((6, 6), 0)) / a_max}     # m^2(6,1,1) - m^2(1,2,2), per kappa v^2


def _ps_residual_per_log(b: Sequence[Any]) -> List[float]:
    """PS's two matching residuals (inv4 - inv2L, inv2R - inv2L) per unit ln(M_h/M_GUT) of a multiplet with one-loop b."""
    d_ = [float(v_) / (2 * math.pi) for v_ in b]
    return [d_[0] - d_[1], d_[2] - d_[1]]


def potential_point(ctx: Dict[str, Any], lam: Dict[str, float], eta: float, k126: Dict[str, float], k10: float,
                    mix10: float, tau0: float, m_i0: float) -> Tuple[Dict[str, Any] | None, ...]:
    """One point of the potential: (the 210 alone, + the 126, + the 10), each None where a mass^2 is negative or the
    potential unbounded; ln tau and ln M_I from the leading-log responses; m2_min = the smallest heavy mass^2 (v^2 units)."""
    curv, resp, names, names126, g2 = ctx["curv"], ctx["resp"], ctx["names"], ctx["names126"], ctx["g2"]
    c126, scale, light = ctx["c126"], ctx["scale"], ctx["light"]
    m2 = {n_: sum(lam[q] * c_[q] for q in QUARTICS_210) + eta * c_["eta"] for n_, c_ in curv.items()}
    if any(m2[n_] <= 0 for n_ in curv if n_ != "(6,2,2)"):
        return None, None, None
    if any(sum(lam[q] * d_[q] for q in QUARTICS_210) <= 0 for d_ in ctx["dirs"]):
        return None, None, None
    ell = {n_: math.log(math.sqrt(2 * m2[n_] / g2)) for n_ in names}     # ln(M_h / M_V)
    dtau = sum(resp[names[n_]]["dlntau"] * ell[n_] for n_ in names)
    dmi = sum(resp[names[n_]]["dlnMI"] * ell[n_] for n_ in names)
    p1 = {"ell": ell, "tau_p": tau0 * math.exp(dtau), "M_I": m_i0 * math.exp(dmi)}
    # the 126, with its (10bar,1,3) light (the mass term set by that condition), in units of v^2
    m126 = {r_: sum(k126[k] * (c126[r_][k] - c126[light][k]) / scale[k] for k in k126) for r_ in names126}
    if any(v_ <= 0 for v_ in m126.values()):
        return p1, None, None
    ell2 = dict(ell)
    ell2.update({r_: math.log(math.sqrt(2 * m126[r_] / g2)) for r_ in names126})
    dtau2 = dtau + sum(resp[names126[r_]]["dlntau"] * ell2[r_] for r_ in names126)
    dmi2 = dmi + sum(resp[names126[r_]]["dlnMI"] * ell2[r_] for r_ in names126)
    p2 = {"ell": ell2, "tau_p": tau0 * math.exp(dtau2), "M_I": m_i0 * math.exp(dmi2)}
    # the 10 (complex, Part V2): doublet light, so m^2(6,1,1)_10 = kappa_10 * split10 v^2; the cubic H S phi (mix10 v^2)
    # mixes its (6,1,1) with the 126's (6,1,1): two complex colour-triplet 6's at the eigenvalues of the 2 x 2 matrix
    m_h6, m_s6 = k10 * ctx["split10"], m126["(6,1,1)"]
    tr_, det_ = m_h6 + m_s6, m_h6 * m_s6 - mix10 ** 2
    if det_ <= 0 or tr_ <= 0:
        return p1, p2, None
    root = math.sqrt(max(tr_ * tr_ / 4 - det_, 0))
    eig = (tr_ / 2 - root, tr_ / 2 + root)                         # two complex colour-triplet 6's
    r6 = resp["10: (6,1,1)"]                                         # the response of one complex 6
    old6 = resp["126: (6,1,1)"]
    ell6 = [math.log(math.sqrt(2 * e_ / g2)) for e_ in eig]
    # replace the 126's (6,1,1) term (one complex 6 at m126) by the two eigenstates
    dtau3 = dtau2 - old6["dlntau"] * ell2["(6,1,1)"] + r6["dlntau"] * sum(ell6)
    dmi3 = dmi2 - old6["dlnMI"] * ell2["(6,1,1)"] + r6["dlnMI"] * sum(ell6)
    # the same spectrum as a shift of PS's two matching conditions (T15h solves the chain with it at two loops)
    per_log = {nm_: _ps_residual_per_log(resp[nm_]["b"]) for nm_ in resp}
    terms = [(names[r_], ell2[r_]) for r_ in names] + [(names126[r_], ell2[r_]) for r_ in names126 if r_ != "(6,1,1)"]
    terms += [("10: (6,1,1)", e_) for e_ in ell6]
    shift = [sum(per_log[nm_][i_] * l_ for nm_, l_ in terms) for i_ in (0, 1)]
    p3 = {"tau_p": tau0 * math.exp(dtau3), "M_I": m_i0 * math.exp(dmi3), "shift": shift,
          "triplet_light": math.sqrt(2 * eig[0] / g2), "dlnMG": sum(
              resp[nm_]["dlnMG"] * ell2[r_] for r_, nm_ in list(names.items()) + list(names126.items())
              if r_ != "(6,1,1)") + resp["10: (6,1,1)"]["dlnMG"] * sum(ell6),
          "m2_min": min([m2[n_] for n_ in names] + list(m126.values()) + list(eig))}
    return p1, p2, p3


def potential_210_scan(heavy: Dict[str, Any], alpha_gut: float, tau0: float, m_i0: float, tau_limit: float,
                       mu0: float, m1_nat: float, light15: bool = False, points: int | None = None,
                       keep_params: bool = False) -> Dict[str, Any]:
    """light15 (Part T15h): the 126's (15,2,2) is also light (PS+15), so one combination of its three couplings is fixed
    (solved for the one with the largest coefficient, kept only inside the box) and the (15,2,2) leaves the GUT spectrum.
    keep_params: each full point also keeps its couplings (the inverse sim's seeds)."""
    rng = _UniformStream(int(num("potential_seed")))
    lam_max, eta_max = num("potential_lambda_max"), num("potential_eta_max")
    # random directions for the bounded-below test (a fixed set; quartic invariants evaluated once)
    ctx = potential_context(heavy, alpha_gut, rng, light15)
    curv, names, names126, c126, c15, k_fix = (ctx["curv"], ctx["names"], ctx["names126"], ctx["c126"], ctx["c15"],
                                               ctx["k_fix"])
    split10, a10 = ctx["split10"], ctx["a10"]
    resid15, out_box = 0.0, 0
    pts, pts_all, pts_10, tried = [], [], [], points or int(num("potential_points"))
    for _ in range(tried):
        lam = {q: rng.uniform(-lam_max, lam_max) for q in QUARTICS_210}
        eta = rng.uniform(-eta_max, eta_max)
        k126 = {"cubic": rng.uniform(-eta_max, eta_max), "D": rng.uniform(-lam_max, lam_max),
                "E": rng.uniform(-lam_max, lam_max)}
        k10, mix10 = rng.uniform(-lam_max, lam_max), rng.uniform(-eta_max, eta_max)
        if light15:
            k126[k_fix] = -sum(k126[k] * c15[k] for k in k126 if k != k_fix) / c15[k_fix]
            if abs(k126[k_fix]) > (eta_max if k_fix == "cubic" else lam_max):
                out_box += 1
                continue
            resid15 = max(resid15, abs(sum(k126[k] * c15[k] for k in k126)))
        p1, p2, p3 = potential_point(ctx, lam, eta, k126, k10, mix10, tau0, m_i0)
        if p1 is not None:
            pts.append(p1)
        if p2 is not None:
            pts_all.append(p2)
        if p3 is not None:
            if keep_params:
                p3["params"] = {"lam": lam, "eta": eta, "k126": dict(k126), "k10": k10, "mix10": mix10}
            pts_10.append(p3)
    n_ok = len(pts)

    def frac(cond: Callable[[Dict[str, Any]], bool], sample: List[Dict[str, Any]] | None = None) -> float:
        sample = pts if sample is None else sample
        return sum(1 for p_ in sample if cond(p_)) / len(sample) if sample else math.nan

    def quantiles(key: str, sample: List[Dict[str, Any]] | None = None) -> Tuple[float, float, float]:
        v_ = sorted(p_[key] for p_ in (pts if sample is None else sample))
        return (v_[len(v_) // 6], v_[len(v_) // 2], v_[(5 * len(v_)) // 6]) if v_ else (math.nan,) * 3
    with126 = {"viable": len(pts_all),
               "frac_proton_ok": frac(lambda p_: p_["tau_p"] > tau_limit, pts_all),
               "frac_vacuum_ok": frac(lambda p_: p_["M_I"] < mu0, pts_all),
               "frac_leptogenesis_ok": frac(lambda p_: p_["M_I"] >= m1_nat, pts_all),
               "frac_all": frac(lambda p_: p_["tau_p"] > tau_limit and p_["M_I"] >= m1_nat, pts_all),
               "tau_p_quantiles": quantiles("tau_p", pts_all), "M_I_quantiles": quantiles("M_I", pts_all),
               "coefficients_126": c126}
    with10 = {"viable": len(pts_10), "split_per_kappa": split10, "A_SO6": a10.get((0, 0), 0), "A_SO4": a10.get((6, 6), 0),
              "frac_proton_ok": frac(lambda p_: p_["tau_p"] > tau_limit, pts_10),
              "frac_vacuum_ok": frac(lambda p_: p_["M_I"] < mu0, pts_10),
              "frac_leptogenesis_ok": frac(lambda p_: p_["M_I"] >= m1_nat, pts_10),
              "frac_all": frac(lambda p_: p_["tau_p"] > tau_limit and p_["M_I"] >= m1_nat, pts_10),
              "tau_p_quantiles": quantiles("tau_p", pts_10), "M_I_quantiles": quantiles("M_I", pts_10),
              "triplet_light_quantiles": quantiles("triplet_light", pts_10)}
    if light15:
        with10["frac_proton_and_vacuum"] = frac(lambda p_: p_["tau_p"] > tau_limit and p_["M_I"] < mu0, pts_10)
        with10["points"] = [{"tau_p": p_["tau_p"], "M_I": p_["M_I"], "shift": p_["shift"],
                             **({"params": p_["params"], "m2_min": p_["m2_min"]} if keep_params else {})} for p_ in pts_10]
        with10["light15"] = {"fixed": k_fix, "outside_box": out_box, "residual": resid15,
                             "M_GUT_shift_quantiles": quantiles("dlnMG", pts_10)}
    return {"curvatures": curv, "tried": tried, "viable": n_ok, "lambda_max": lam_max, "eta_max": eta_max,
            "with_126": with126, "with_10": with10,
            "frac_proton_ok": frac(lambda p_: p_["tau_p"] > tau_limit),
            "frac_vacuum_ok": frac(lambda p_: p_["M_I"] < mu0),
            "frac_leptogenesis_ok": frac(lambda p_: p_["M_I"] >= m1_nat),
            "frac_all": frac(lambda p_: p_["tau_p"] > tau_limit and p_["M_I"] >= m1_nat),
            "tau_p_quantiles": quantiles("tau_p"), "M_I_quantiles": quantiles("M_I"),
            "ell_ranges": {n_: (min(p_["ell"][n_] for p_ in pts), max(p_["ell"][n_] for p_ in pts)) if pts else None
                           for n_ in names}}


# =============================================================================
# 6t. PART V: DARK MATTER FROM THE AXION
# =============================================================================
# Part A takes the dark-matter density as an input. The axion of Part O, if it exists, is made in the
# early universe by misalignment: the field sits at a random angle theta_i until the Hubble rate drops
# below its temperature-dependent mass, then oscillates and redshifts like matter. Calculated here
# (Di Luzio, Giannotti, Nardi, Visinelli 2020, eqs. 148-169), with every scale from the algorithm:
#   m_a(T) = beta m_a (T_C/T)^gamma above T_C (dilute instanton gas; beta, gamma, T_C quoted);
#   oscillation when 3 H(T_osc) = m_a(T_osc), H = sqrt(8 pi^3 g*/90) T^2 / M_P (M_P from Part H1);
#   n_a(T_osc) = (b/2) m_a(T_osc) f_a^2 <theta_i^2>, then n_a/s is conserved to today
#   (g_S today = 43/11 from Part S, T_0 from T_CMB); m_a f_a from Part O.
# Pre-inflation: theta_i is one unknown angle (scanned). Post-inflation: it averages over the universe,
# <theta_i^2> = 2.15^2 with anharmonic terms (quoted), and the string and domain-wall contribution,
# on which no quantitative agreement exists, is left out. f_a is scanned, and set to each SO(10) chain's
# M_I (where PQ symmetry would break with B - L).
def pq_axion(maf_mev2: float, m_planck: float, g_s0: float, v_r: float, plateau_r: Sequence[float]) -> Dict[str, Any]:
    """Part V2. The PQ charges the Yukawas allow (16 16 10 and 16 16 126bar invariant, 16 16 10* forbidden: a complex 10),
    the physical axion as the part of the PQ current orthogonal to every broken neutral gauge generator (T3L, T3R, B - L)
    in the vev-weighted metric, its colour anomaly N, and the domain-wall number after SO(10)'s centre Z_4 identifies
    vacua. Then the axion as dark matter: after inflation (strings and walls), before it (isocurvature with Part AA's
    plateau H_I = pi M_P,red sqrt(A_s r/2))."""
    q16 = Fr(1)
    q10, q126b = -2 * q16, -2 * q16                       # 16 16 10, 16 16 126bar invariant
    out: Dict[str, Any] = {"charges": {"16": q16, "10": q10, "126bar": q126b, "10*": -q10},
                           "complex_10_needed": -q10 != q10}
    v_ew = 1 / math.sqrt(math.sqrt(2) * inp("G_F")) / math.sqrt(2)  # GeV, |<H>| = v/sqrt2
    # neutral vevs: (PQ, T3L, T3R, B - L, centre class mod 4, vev)
    def vevs(beta: float, sigma: Tuple[Fr, float] | None) -> List[Tuple[Fr, Fr, Fr, Fr, int, float]]:
        rows = [(q126b, Fr(0), Fr(-1), Fr(2), 2, v_r),                                  # 126bar's Delta_R^0
                (q10, Fr(1, 2), Fr(-1, 2), Fr(0), 2, v_ew * math.cos(beta)),             # the bidoublet's two neutral
                (q10, Fr(-1, 2), Fr(1, 2), Fr(0), 2, v_ew * math.sin(beta))]             # components (complex 10)
        if sigma:
            rows.append((sigma[0], Fr(0), Fr(0), Fr(0), 0, sigma[1]))
        return rows
    for r_ in vevs(0.0, None):
        assert r_[1] + r_[2] + r_[3] / 2 == 0                                           # every vev is neutral

    def f_pq(rows) -> float:
        vec = lambda k: [float(r_[k]) * r_[5] for r_ in rows]
        basis: List[List[float]] = []
        for k in (1, 2, 3):                                                             # Gram-Schmidt over the gauge ones
            g_ = vec(k)
            for b_ in basis:
                d_ = sum(a * c for a, c in zip(g_, b_))
                g_ = [a - d_ * c for a, c in zip(g_, b_)]
            nn = math.sqrt(sum(a * a for a in g_))
            if nn > 0:
                basis.append([a / nn for a in g_])
        p_ = vec(0)
        for b_ in basis:
            d_ = sum(a * c for a, c in zip(p_, b_))
            p_ = [a - d_ * c for a, c in zip(p_, b_)]
        return math.sqrt(sum(a * a for a in p_))
    # colour anomaly: every coloured Weyl state of the three 16s, T(3) = 1/2
    n_f = sum(c_ for nm_, _, _, _, _, c_ in SM_FIELDS if nm_ == "L")
    n_col = sum(q16 * Fr(1, 2) * d2 * c_ for _, d3, d2, _, kind, c_ in SM_FIELDS if kind == "weyl" and d3 == 3)
    n_dw_naive = 2 * n_col

    def n_dw_eff(rows) -> Tuple[int, List[int]]:
        """Vacua alpha_k = pi k/N (k < 2N); alpha_k is gauge-equivalent to alpha = 0 if a centre element i^m (acting as
        i^(m c) on class c) undoes the PQ phase e^(i q alpha) on every vev."""
        same = []
        for k in range(int(n_dw_naive)):
            for m in range(4):
                if all(Fr(r_[0] * k, n_col) / 2 % 1 == Fr(m * r_[4], 4) % 1 for r_ in rows):  # phases in units of 2 pi
                    same.append(k)
                    break
        return int(n_dw_naive) // len(same), same
    # minimal content: no further PQ-charged field
    beta_max = math.pi / 4
    f_min = f_pq(vevs(beta_max, None))
    out["minimal"] = {"f_PQ_max": f_min, "f_PQ_formula": 4 * v_ew * math.sin(beta_max) * math.cos(beta_max),
                      "f_a_max": f_min / float(n_dw_naive), "m_a_eV": maf_mev2 * 10 ** 3 / (f_min / float(n_dw_naive)),
                      "excluded": f_min / float(n_dw_naive) < _comparison("f_a_min_astro")[0]}
    out["N"], out["N_DW_naive"], out["N_f"] = n_col, n_dw_naive, n_f
    # with a PQ singlet sigma: its lowest coupling to the rest sets its charge (sigma 10 10: q = 4; sigma^2 10 10: q = 2)
    out["singlet"] = {}
    for lab, q_s in (("sigma 10 10", -2 * q10), ("sigma^2 10 10", -q10)):
        v_s = 10 ** 12
        rows_ = vevs(beta_max, (q_s, v_s))
        n_eff, same = n_dw_eff(rows_)
        out["singlet"][lab] = {"q_sigma": q_s, "f_a_over_v_sigma": f_pq(rows_) / v_s / float(n_dw_naive),
                               "N_DW_eff": n_eff, "identified_k": same}
    n_eff_min = min(v_["N_DW_eff"] for v_ in out["singlet"].values())
    out["post_inflation_walls"] = n_eff_min > 1
    # pre-inflation: isocurvature, Delta_a = F H_I/(pi theta f_a) <= sqrt(beta A_s/(1 - beta)) (Di Luzio eqs. 187-188)
    a_s = math.exp(inp("ln_1e10_A_s")) / 10 ** 10
    beta = _comparison("beta_iso")[0]
    kk = math.sqrt(beta * a_s / (1 - beta))
    m_red = m_planck / math.sqrt(8 * math.pi)
    h_i = [math.pi * m_red * math.sqrt(a_s * r_ / 2) for r_ in plateau_r]
    out["H_I"] = (min(h_i), max(h_i))
    out["H_I_bound_coefficient"] = kk * math.pi ** 2 * 10 ** 11                      # theta = pi, f = 1e11, F = 1
    x = _float_inputs()
    om_c = _comparison("Omega_c_h2")[0]
    n_pts = int(num("v2_fa_points"))
    lo_, hi_ = math.log(_comparison("f_a_min_astro")[0]), math.log(m_planck)
    best = (0.0, None)
    for i in range(n_pts + 1):
        f_ = math.exp(lo_ + (hi_ - lo_) * i / n_pts)
        if f_ <= max(h_i):                                                           # PQ restored during inflation
            continue
        f1 = axion_relic(f_, 1.0, maf_mev2, m_planck, g_s0, x)["Omega_h2"] / om_c     # F at theta_i = 1 (small angle)
        th = min(math.pi, kk * math.pi * f_ / (f1 * min(h_i)))                       # the largest theta_i allowed
        if f1 * th ** 2 > best[0]:
            best = (f1 * th ** 2, f_)
    out["pre_inflation_max_fraction"], out["pre_inflation_best_f_a"] = best
    out["axion_dm_allowed_fraction"] = best[0]
    return out


def axion_relic(f_a: float, theta2: float, maf_mev2: float, m_planck: float, g_s0: float, x: Dict[str, float]) -> Dict[str, float]:
    lit = LITERATURE["axion_misalignment"]["value"]
    beta, gamma, t_c = float(lit["beta"]), float(lit["gamma"]), float(lit["T_C_GeV"])
    g_osc, b_ = float(lit["g_star_osc"]), float(lit["b"])
    m_a = maf_mev2 * 10 ** -6 / f_a                                       # GeV
    h_coef = math.sqrt(8 * math.pi ** 3 * g_osc / 90) / m_planck
    t_osc = (beta * m_a * t_c ** gamma / (3 * h_coef)) ** (1 / (2 + gamma))
    m_osc = beta * m_a * (t_c / t_osc) ** gamma
    if t_osc < t_c:                                                       # oscillates after QCD: m_a(T) = m_a
        t_osc = math.sqrt(m_a / (3 * h_coef))
        m_osc = m_a
    n_osc = b_ / 2 * m_osc * f_a ** 2 * theta2
    gev = x["e_charge"] * 10 ** 9
    hbar_c = x["h"] / (2 * math.pi) * x["c"] / gev                        # GeV m
    t_0 = x["k_B"] * x["T_CMB"] / gev
    n_0 = n_osc * g_s0 * t_0 ** 3 / (g_osc * t_osc ** 3)
    mpc = x["au"] * 648000 / math.pi * 10 ** 6
    rho_c100 = 3 * (100 * 1000 / mpc) ** 2 / (8 * math.pi * x["G"]) * x["c"] ** 2 / gev * hbar_c ** 3   # GeV^4
    return {"m_a_eV": m_a * 10 ** 9, "T_osc_GeV": t_osc, "Omega_h2": m_a * n_0 / rho_c100}


# =============================================================================
# 6u. PART W: THE W MASS, A TEST OF THE STANDARD MODEL ITSELF
# =============================================================================
# Given G_F, alpha, M_Z and the masses of the top and the Higgs, the SM fixes M_W through its quantum
# corrections. The full two-loop result is quoted in its published parametrization (Awramik, Czakon,
# Freitas, Weiglein 2004, eqs. 6-8: better than 0.5 MeV for 10 GeV <= M_H <= 1 TeV), with
# Delta alpha = Delta alpha_lept (quoted) + Delta alpha_had^(5) (an input). The Higgs mass is the one Part L
# calculates (lambda(M_P) = 0); the measured one is only a comparison here, and moving to it shifts
# M_W by about a MeV (the dependence is logarithmic).
def w_mass(x: Dict[str, float], m_h: float) -> float:
    c = {k: float(v) for k, v in LITERATURE["w_mass_fit"]["value"]["coefficients"].items()}
    ref = {k: float(v) for k, v in LITERATURE["w_mass_fit"]["value"]["reference"].items()}
    d_alpha = float(LITERATURE["w_mass_fit"]["value"]["delta_alpha_lept"]) + x["delta_alpha_had5"]
    dh_ = math.log(m_h / ref["M_H"])
    h2 = (m_h / ref["M_H"]) ** 2
    dt = (x["M_t"] / ref["m_t"]) ** 2 - 1
    dz = x["M_Z"] / ref["M_Z"] - 1
    da = d_alpha / ref["delta_alpha"] - 1
    das = x["alpha_s_MZ"] / ref["alpha_s"] - 1
    return (c["MW0"] - c["c1"] * dh_ - c["c2"] * dh_ ** 2 + c["c3"] * dh_ ** 4 + c["c4"] * (h2 - 1) - c["c5"] * da
            + c["c6"] * dt - c["c7"] * dt ** 2 - c["c8"] * dh_ * dt + c["c9"] * h2 * dt - c["c10"] * das + c["c11"] * dz)


def w_mass_test(crit: Dict[str, Any]) -> Dict[str, Any]:
    x0 = _float_inputs()
    m_h = crit["central"]["m_h"]
    mw = w_mass(x0, m_h)
    names = ("M_t", "alpha_s_MZ", "M_Z", "delta_alpha_had5")
    parts = {n: _propagate(lambda x, n_=n: w_mass(x, m_h), (n,)) for n in names}
    sig_in = math.sqrt(sum(v * v for v in parts.values()))
    sig_mh = abs(w_mass(x0, m_h + crit["sigma_total"]) - w_mass(x0, m_h - crit["sigma_total"])) / 2
    mh_meas = _comparison("m_h")[0]
    shift = w_mass(x0, mh_meas) - mw
    fit_err = float(LITERATURE["w_mass_fit"]["value"]["fit_accuracy"])
    sig_tot = math.sqrt(sig_in ** 2 + sig_mh ** 2 + fit_err ** 2)
    out = {"M_W": mw, "sigma": sig_tot, "sigma_parts": parts, "sigma_m_h": sig_mh, "fit_accuracy": fit_err,
           "m_h_used": m_h, "shift_to_measured_m_h": shift}
    meas = {"PDG 2024 average (also Part L's matching input: not independent)": (inp("M_W"), sig("M_W")),
            "PDG 2024 average without CDF": _comparison("M_W_noCDF")[:2],
            "PDG 2024 global-fit prediction": _comparison("M_W_SM_fit")[:2]}
    out["comparisons"] = {k: {"value": v, "sigma": s_, "pull": (v - mw) / math.hypot(s_, sig_tot)}
                          for k, (v, s_) in meas.items()}
    return out


def sin2_eff(x: Dict[str, float], m_h: float) -> float:
    """sin^2 theta_eff^lept, the SM's two-loop fermionic result in its published parametrization
    (Awramik, Czakon, Freitas 2006, eqs. 48-49, table 5, leptons)."""
    lit = LITERATURE["sin2_eff_fit"]["value"]
    d = {k: float(v) for k, v in lit["coefficients"].items()}
    ref = {k: float(v) for k, v in lit["reference"].items()}
    d_alpha = float(LITERATURE["w_mass_fit"]["value"]["delta_alpha_lept"]) + x["delta_alpha_had5"]
    l_h = math.log(m_h / ref["M_H"])
    dh = m_h / ref["M_H"]
    da = d_alpha / ref["delta_alpha"] - 1
    dt = (x["M_t"] / ref["m_t"]) ** 2 - 1
    das = x["alpha_s_MZ"] / ref["alpha_s"] - 1
    dz = x["M_Z"] / ref["M_Z"] - 1
    return (d["s0"] + d["d1"] * l_h + d["d2"] * l_h ** 2 + d["d3"] * l_h ** 4 + d["d4"] * (dh ** 2 - 1)
            + d["d5"] * da + d["d6"] * dt + d["d7"] * dt ** 2 + d["d8"] * dt * (dh - 1) + d["d9"] * das + d["d10"] * dz)


def sin2_eff_test(crit: Dict[str, Any]) -> Dict[str, Any]:
    x0 = _float_inputs()
    m_h = crit["central"]["m_h"]
    s2 = sin2_eff(x0, m_h)
    names = ("M_t", "alpha_s_MZ", "M_Z", "delta_alpha_had5")
    parts = {n: _propagate(lambda x, n_=n: sin2_eff(x, m_h), (n,)) for n in names}
    sig_mh = abs(sin2_eff(x0, m_h + crit["sigma_total"]) - sin2_eff(x0, m_h - crit["sigma_total"])) / 2
    fit_err = float(LITERATURE["sin2_eff_fit"]["value"]["fit_accuracy"])
    sig_tot = math.sqrt(sum(v * v for v in parts.values()) + sig_mh ** 2 + fit_err ** 2)
    out = {"sin2_eff": s2, "sigma": sig_tot, "sigma_parts": parts, "sigma_m_h": sig_mh, "fit_accuracy": fit_err,
           "shift_to_measured_m_h": sin2_eff(x0, _comparison("m_h")[0]) - s2}
    out["comparisons"] = {}
    for k in ("sin2_eff_LEP_SLC", "sin2_eff_colliders"):
        v, s_, _ = _comparison(k)
        out["comparisons"][k] = {"value": v, "sigma": s_, "pull": (v - s2) / math.hypot(s_, sig_tot)}
    return out


# =============================================================================
# 6v. PART X: CLOSING THE LOOP, COSMOLOGY FROM THE PARTICLE PHYSICS
# =============================================================================
# Part A takes Omega_m as an input. With the axion at the surviving chain's M_I (Part V) the matter density
# follows instead: Omega_m h^2 = Omega_b h^2 (measured) + Omega_a h^2 (misalignment) + Omega_nu h^2 (Part P,
# normal-ordering minimum). Flatness then gives Omega_Lambda, and the Friedmann equation the age (Part A's
# float quadrature, the same function as its check). Against Planck's age this tests the closed loop; the
# string and domain-wall yield, the one unknown left, is what must make up any missing dark matter.
# =============================================================================
# PART AA: DARK MATTER BEYOND THE AXION, AND INFLATION (roadmap item 8)
# =============================================================================
# AA1. A stable particle needs a symmetry. The 126's vev breaks B - L by two units and leaves the exact Z2
#      R = (-1)^(3(B - L) + 2s) (matter parity times fermion number). Every field of the minimal left-right theory is
#      classified: if all are R-even, nothing but the axion can be the dark matter, and the smallest additions that
#      would give an R-odd neutral state are named (spinor scalars, tensor fermions).
# AA2. Inflation in slow roll, computed from each potential (no leading-1/N formulas): Higgs inflation (and any
#      scalar with a large nonminimal coupling xi phi^2 R), U ~ (1 - exp(-sqrt(2/3) chi))^2 in the Einstein frame;
#      a minimally coupled GUT scalar (the 210's or 126's vev direction), U ~ phi^4 or phi^2. Against Planck's n_s and
#      BICEP/Keck's r. Higgs inflation also needs lambda > 0 where the plateau sits, chi ~ M_P: Part L's lambda turns
#      negative at mu_0, and the CMB amplitude fixes lambda/xi^2.
def slow_roll(u_: Callable[[float], float], du: Callable[[float], float], d2u: Callable[[float], float], n_e: float,
              lo: float, hi: float) -> Dict[str, float]:
    """n_s, r and U/epsilon at the field value N e-folds before the end (epsilon = 1), reduced Planck units; the
    field rolls toward small values. N(phi) = integral of U/U' from phi_end; both by bisection, the integral by
    Simpson's rule."""
    eps = lambda f_: (du(f_) / u_(f_)) ** 2 / 2
    a_, b_ = lo, hi
    for _ in range(int(num("unif_iterations"))):
        m_ = (a_ + b_) / 2
        a_, b_ = (m_, b_) if eps(m_) > 1 else (a_, m_)
    f_end = (a_ + b_) / 2
    n_simp = int(num("friedmann_check_steps"))

    def efolds(f_: float) -> float:
        h_ = (f_ - f_end) / n_simp
        return h_ / 3 * sum((1 if k_ in (0, n_simp) else 4 if k_ % 2 else 2) * u_(f_end + k_ * h_) / du(f_end + k_ * h_)
                            for k_ in range(n_simp + 1))
    a_, b_ = f_end, hi
    for _ in range(int(num("unif_iterations"))):
        m_ = (a_ + b_) / 2
        a_, b_ = (m_, b_) if efolds(m_) < n_e else (a_, m_)
    f_ = (a_ + b_) / 2
    e_, eta = eps(f_), d2u(f_) / u_(f_)
    return {"phi": f_, "n_s": 1 - 6 * e_ + 2 * eta, "r": 16 * e_, "U_over_eps": u_(f_) / e_}


def closed_cosmology(cosmo: Dict[str, Any], dm: Dict[str, Any], nus: Dict[str, Any], chain: str) -> Dict[str, Any]:
    h_ = inp("H0") / 100
    om_r = float(cosmo["Omega_r"])
    h0 = float(cosmo["H0_per_s"])
    om_b = inp("Omega_b_h2") / h_ ** 2
    om_nu = nus["orderings"]["NO"]["Omega_nu_h2_at_min"] / h_ ** 2
    om_c_meas = dm["Omega_c_h2"]
    gyr = 31557600 * 10 ** 9

    def age(om_c_h2: float) -> Tuple[float, float, float]:
        om_m = om_b + om_c_h2 / h_ ** 2 + om_nu
        om_l = 1 - om_m - om_r
        t = age_by_float_quadrature(om_r, om_m, om_l, int(num("friedmann_check_steps")),
                                    num("friedmann_check_lna_min")) / h0 / gyr
        return om_m, om_l, t
    a_mis = dm["chains"][chain]["Omega_h2_dm"]          # the dark matter the chain has (V2: axion allowed; AA3: candidate)
    om_m, om_l, t_mis = age(a_mis)
    _, _, t_all = age(om_c_meas)
    t_meas, t_sig, _ = _comparison("age_Gyr")
    return {"chain": chain, "Omega_a_h2": a_mis, "Omega_m": om_m, "Omega_Lambda": om_l, "age_Gyr": t_mis,
            "age_with_all_dm_Gyr": t_all, "age_pull": (t_mis - t_meas) / t_sig,
            "string_fraction_needed": 1 - a_mis / om_c_meas, "Omega_m_input": float(cosmo["Omega_m"])}


def _herm3_eigvals(m: List[List[complex]]) -> List[float]:
    """Eigenvalues (ascending) of a 3x3 Hermitian matrix in closed form (trigonometric solution of the cubic)."""
    a, b, c = m[0][0].real, m[1][1].real, m[2][2].real
    d, e, f = m[0][1], m[1][2], m[0][2]
    q = (a + b + c) / 3
    p1 = abs(d) ** 2 + abs(e) ** 2 + abs(f) ** 2
    p2 = (a - q) ** 2 + (b - q) ** 2 + (c - q) ** 2 + 2 * p1
    if p2 <= 0:
        return [q, q, q]
    p = math.sqrt(p2 / 6)
    # B = (A - q I)/p ; r = det(B)/2
    aa, bb, cc = (a - q) / p, (b - q) / p, (c - q) / p
    dd, ee, ff = d / p, e / p, f / p
    det = (aa * bb * cc + 2 * (dd * ee * ff.conjugate()).real - aa * abs(ee) ** 2 - bb * abs(ff) ** 2 - cc * abs(dd) ** 2)
    r = max(-1.0, min(1.0, det / 2))
    phi = math.acos(r) / 3
    l1 = q + 2 * p * math.cos(phi)
    l3 = q + 2 * p * math.cos(phi + 2 * math.pi / 3)
    return sorted([l3, 3 * q - l1 - l3, l1])


def _herm3_eigvec(m: List[List[complex]], lam: float) -> List[complex]:
    """Unit eigenvector for a simple eigenvalue: the largest cross product of two rows of (A - lam I)."""
    rows = [[m[i][j] - (lam if i == j else 0) for j in range(3)] for i in range(3)]
    best, bn = None, -1.0
    for i, j in ((0, 1), (0, 2), (1, 2)):
        u, w = rows[i], rows[j]
        cr = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]   # rows . v = 0
        nrm = math.sqrt(sum(abs(z) ** 2 for z in cr))
        if nrm > bn:
            best, bn = cr, nrm
    return [z / bn for z in best]


# =============================================================================
# 6w0. MATRIX YUKAWA RUNNING: THE SM UP TO M_I, THE LEFT-RIGHT THEORY UP TO M_GUT
# =============================================================================
# Part Y evaluates the SO(10) relations at the left-right chain's M_GUT. Between M_I and M_GUT the theory is
# SU(3) x SU(2)_L x SU(2)_R x U(1)_B-L with one complex bidoublet Phi: -L = Q_L (Y1 Phi + Y2 Phi~) Q_R
# + L_L (Y3 Phi + Y4 Phi~) L_R + h.c. Its one-loop Yukawa RGE is not quoted: the general one-loop formula
# (Machacek-Vaughn; two-component fermions, real scalars) is coded over explicit components, checked on the
# SM's matrix RGE, and the reduced matrix form below is checked against it at a random point (self-checks):
#   16 pi^2 dY1/dt = 2 Y1 Y1+ Y1 - Y1 Y2+ Y2 - Y2 Y2+ Y1 + T Y1 + 2 Tr(3 Y1 Y2+ + Y3 Y4+) Y2 - gauge
#   (Y2: exchange 1 <-> 2; leptons: 3 <-> 1, 4 <-> 2), T = Tr(3 Y1 Y1+ + 3 Y2 Y2+ + Y3 Y3+ + Y4 Y4+).
# Matching at M_I with <Phi> = diag(k1, 0) (the second doublet's vev neglected): M_u = Y1 k1, M_d = Y2 k1*,
# M_e = Y4 k1*. SO(10)'s Yukawas are symmetric and the left-right running keeps them so, so each matrix is
# taken in its symmetric (Takagi) form at M_I. Not included: the Majorana coupling of the triplet Delta_R.
def _cdag3(a: List[List[complex]]) -> List[List[complex]]:
    return [[a[j][i].conjugate() for j in range(3)] for i in range(3)]


def _ctrace(a: List[List[complex]]) -> complex:
    return a[0][0] + a[1][1] + a[2][2]


def _clin(*terms: Tuple[complex, List[List[complex]]]) -> List[List[complex]]:
    """sum of coefficient x matrix."""
    return [[sum(c * m[i][j] for c, m in terms) for j in range(3)] for i in range(3)]


def _pack(mats: Sequence[List[List[complex]]]) -> List[float]:
    return [p for m in mats for row in m for z in row for p in (z.real, z.imag)]


def _unpack(v: Sequence[float], n: int) -> List[List[List[complex]]]:
    return [[[complex(v[18 * k + 6 * i + 2 * j], v[18 * k + 6 * i + 2 * j + 1]) for j in range(3)] for i in range(3)]
            for k in range(n)]


def mv_yukawa_beta(terms: Sequence[Tuple[complex, int, int, int, bool]], n_complex: int) -> List[Dict[Tuple[int, int], complex]]:
    """The general one-loop Yukawa beta function (Yukawa part; Machacek-Vaughn, as in Luo, Wang, Xiao 2003),
    two-component fermions, real scalars: 16 pi^2 beta(Y^a) = 1/2 [Y2(F)* Y^a + Y^a Y2(F)] + 2 Y^b Y^a+ Y^b
    + Y^b Y2(S)^ab, Y2(F) = Y^b+ Y^b, Y2(S)^ab = 1/2 Tr(Y^a+ Y^b + Y^b+ Y^a). terms: (coefficient, fermion I,
    fermion J, complex scalar k, conjugated) for -L = coefficient psi_I psi_J S_k (or S_k*) + h.c.;
    S_k = (phi_2k + i phi_2k+1)/sqrt 2. Sparse matrices; used only by the self-checks."""
    ys: List[Dict[Tuple[int, int], complex]] = [dict() for _ in range(2 * n_complex)]
    for c, i, j, k, conj in terms:
        for a, d in ((2 * k, 1), (2 * k + 1, -1j if conj else 1j)):
            for p, q in ((i, j), (j, i)) if i != j else ((i, j),):
                ys[a][(p, q)] = ys[a].get((p, q), 0) + c * d / math.sqrt(2) * (1 if i != j else 2)

    def mul(a, b):
        rows: Dict[int, List[Tuple[int, complex]]] = {}
        for (k, j), w in b.items():
            rows.setdefault(k, []).append((j, w))
        out: Dict[Tuple[int, int], complex] = {}
        for (i, k), w in a.items():
            for j, x_ in rows.get(k, ()):
                out[(i, j)] = out.get((i, j), 0) + w * x_
        return out

    def dg(a):
        return {(j, i): w.conjugate() for (i, j), w in a.items()}

    def lin(pairs):
        out: Dict[Tuple[int, int], complex] = {}
        for c, m in pairs:
            for key, w in m.items():
                out[key] = out.get(key, 0) + c * w
        return out

    def tr(a):
        return sum(w for (i, j), w in a.items() if i == j)
    n = len(ys)
    y2f = lin([(1, mul(dg(y_), y_)) for y_ in ys])
    y2f_c = {key: w.conjugate() for key, w in y2f.items()}
    y2s = [[(tr(mul(dg(ys[a]), ys[b])) + tr(mul(dg(ys[b]), ys[a]))) / 2 for b in range(n)] for a in range(n)]
    return [lin([(Fr(1, 2), mul(y2f_c, ys[a])), (Fr(1, 2), mul(ys[a], y2f))]
                + [(2, mul(mul(ys[b], dg(ys[a])), ys[b])) for b in range(n)] + [(y2s[a][b], ys[b]) for b in range(n)])
            for a in range(n)]


def sm_matrix_yukawa_beta(yu, yd, ye) -> Tuple[Any, Any, Any]:
    """Yukawa part of the SM's one-loop matrix RGE (16 pi^2 dY/d ln mu)."""
    hu, hd, he = (_cmat_mul(y_, _cdag3(y_)) for y_ in (yu, yd, ye))
    t = 3 * _ctrace(hu) + 3 * _ctrace(hd) + _ctrace(he)
    sp = float(YUKAWA_SPLIT)
    return (_clin((sp, _cmat_mul(hu, yu)), (-sp, _cmat_mul(hd, yu)), (t, yu)),
            _clin((sp, _cmat_mul(hd, yd)), (-sp, _cmat_mul(hu, yd)), (t, yd)),
            _clin((sp, _cmat_mul(he, ye)), (t, ye)))


def lr_matrix_yukawa_beta(y1, y2, y3, y4, f=None) -> Tuple[Any, ...]:
    """Yukawa part of the left-right bidoublet theory's one-loop matrix RGE (16 pi^2 dY/d ln mu). With f (5c), the
    Delta_R Majorana coupling -L = f_ij L^c_i Delta_R L^c_j (M_N = 2 f v_R): the leptons' Y3, Y4 gain 3 Y f^dag f and
    f runs with 6 f f^dag f + 2 Tr(f f^dag) f + A^T f + f A, A = Y3^dag Y3 + Y4^dag Y4 (both derived from the general
    formula, a self-check); the five betas are returned."""
    if f is not None:
        out = lr_matrix_yukawa_beta(y1, y2, y3, y4)
        ff = _cmat_mul(_cdag3(f), f)
        a_ = _clin((1, _cmat_mul(_cdag3(y3), y3)), (1, _cmat_mul(_cdag3(y4), y4)))
        a_t = [[a_[j][i] for j in range(3)] for i in range(3)]
        bf = _clin((6, _cmat_mul(_cmat_mul(f, _cdag3(f)), f)), (2 * _ctrace(_cmat_mul(f, _cdag3(f))), f),
                   (1, _cmat_mul(a_t, f)), (1, _cmat_mul(f, a_)))
        return (out[0], out[1], _clin((1, out[2]), (3, _cmat_mul(y3, ff))), _clin((1, out[3]), (3, _cmat_mul(y4, ff))), bf)
    t = sum(c * _ctrace(_cmat_mul(y_, _cdag3(y_))) for c, y_ in ((3, y1), (3, y2), (1, y3), (1, y4)))
    mix = 2 * (3 * _ctrace(_cmat_mul(y1, _cdag3(y2))) + _ctrace(_cmat_mul(y3, _cdag3(y4))))

    def one(me, other, m_):
        return _clin((2, _cmat_mul(_cmat_mul(me, _cdag3(me)), me)), (-1, _cmat_mul(_cmat_mul(me, _cdag3(other)), other)),
                     (-1, _cmat_mul(_cmat_mul(other, _cdag3(other)), me)), (t, me), (m_, other))
    return one(y1, y2, mix), one(y2, y1, mix.conjugate()), one(y3, y4, mix), one(y4, y3, mix.conjugate())


LR_YUKAWA_FIELDS = {"q": ((3, 2, 1, Fr(1, 3)), (3, 1, 2, Fr(1, 3))), "l": ((1, 2, 1, Fr(-1)), (1, 1, 2, Fr(-1)))}


def lr_yukawa_gauge_coeffs() -> Dict[str, List[float]]:
    """16 pi^2 d ln Y/d ln mu contains -c_i g_i^2, c_i = 3 [C2_i(left) + C2_i(right)], for SU(3), SU(2)_L,
    SU(2)_R and U(1)_B-L (charge normalized as in the chains, BL_NORM (B - L)^2)."""
    out = {}
    for k, (a, b) in LR_YUKAWA_FIELDS.items():
        out[k] = [float(3 * (casimir_fund(3, a[0]) + casimir_fund(3, b[0]))),
                  float(3 * (casimir_fund(2, a[1]) + casimir_fund(2, b[1]))),
                  float(3 * (casimir_fund(2, a[2]) + casimir_fund(2, b[2]))),
                  float(3 * BL_NORM * (a[3] ** 2 + b[3] ** 2))]
    return out


def mssm_matrix_yukawa_beta(yu, yd, ye) -> Tuple[Any, Any, Any]:
    """Yukawa part of the MSSM's one-loop matrix RGE (16 pi^2 dY/d ln mu), W = Q Y_u u^c H_u + Q Y_d d^c H_d
    + L Y_e e^c H_d (rows: the doublet's generation)."""
    hu, hd, he = (_cmat_mul(y_, _cdag3(y_)) for y_ in (yu, yd, ye))
    tu = 3 * _ctrace(hu)
    td = 3 * _ctrace(hd) + _ctrace(he)
    return (_clin((3, _cmat_mul(hu, yu)), (1, _cmat_mul(hd, yu)), (tu, yu)),
            _clin((3, _cmat_mul(hd, yd)), (1, _cmat_mul(hu, yd)), (td, yd)),
            _clin((3, _cmat_mul(he, ye)), (td, ye)))


def superpotential_yukawa_beta(terms: Sequence[Tuple[complex, int, int, int]]) -> Callable[[int, int, int], complex]:
    """The general one-loop beta function of a superpotential coupling (Yukawa part): W = 1/6 Y^ijk phi_i phi_j
    phi_k, gamma_p^k = 1/2 Y_pqr Y^kqr (lower indices: complex conjugate), 16 pi^2 beta(Y^ijk) = Y^ijp gamma_p^k
    + Y^ipk gamma_p^j + Y^pjk gamma_p^i. terms: (coefficient, i, j, k) for W >= coefficient phi_i phi_j phi_k,
    three distinct fields. Used only by the self-checks."""
    y_: Dict[Tuple[int, int, int], complex] = {}
    for c, i, j, k in terms:
        for p in itertools.permutations((i, j, k)):
            y_[p] = y_.get(p, 0) + c
    rows: Dict[int, Dict[Tuple[int, int], complex]] = {}
    for (i, j, k), w in y_.items():
        rows.setdefault(i, {})[(j, k)] = w
    gam: Dict[int, List[Tuple[int, complex]]] = {}
    for p, rp in rows.items():
        for k, rk in rows.items():
            s = sum(w.conjugate() * rk.get(jk, 0) for jk, w in rp.items())
            if s:
                gam.setdefault(k, []).append((p, s / 2))

    def beta(i: int, j: int, k: int) -> complex:
        return (sum(y_.get((i, j, p), 0) * w for p, w in gam.get(k, ()))
                + sum(y_.get((i, p, k), 0) * w for p, w in gam.get(j, ()))
                + sum(y_.get((p, j, k), 0) * w for p, w in gam.get(i, ())))
    return beta


# =============================================================================
# ONE RUNNING FOR EVERY COUPLING: the gauge couplings and the three (four) Yukawa matrices
# =============================================================================
# Every running mass and mixing above m_t(m_t) comes from here: the SM (g1, g2, g3 one loop, as Part J), the
# MSSM above M_S (one loop, tan(beta) matching y_SM = y_MSSM sin(beta) or cos(beta)) and a chain's left-right
# stage above M_I (two-loop gauge, from the chain's coefficients). Part J's (g, y_t, y_b, y_tau) right-hand
# sides are this engine restricted to the third generation (a self-check); the light generations' feedback on
# them is a stated, checked number.
def lr_majorana_gauge_coeffs() -> List[float]:
    """16 pi^2 d ln f/d ln mu contains -c_i g_i^2 for the Delta_R coupling L^c L^c: c_i = 3 [C2(L^c) + C2(L^c)]."""
    lc = LR_YUKAWA_FIELDS["l"][1]
    return [0.0, 0.0, float(6 * casimir_fund(2, lc[2])), float(6 * BL_NORM * lc[3] ** 2)]


def matrix_yukawa_rhs(model: str, chain: Dict[str, Any] | None = None) -> Tuple[Callable[[List[float], int], List[float]], int, int]:
    """(rhs, number of gauge entries, number of matrices) for the state [gauge..., packed matrices]: model "SM"
    or "MSSM" (gauge: g1, g2, g3; matrices Y_u, Y_d, Y_e) or "LR" (gauge: 1/alpha for SU(3), SU(2)_L, SU(2)_R,
    U(1)_B-L with the chain's b1, b2; matrices Y1, Y2 (quark bidoublet couplings), Y3, Y4 (lepton))."""
    kk = 16 * math.pi ** 2
    f_ = _fields()
    if model in ("SM", "MSSM"):
        if model == "SM":
            gb = [float(b_) for b_ in sm_gauge_b()]
            gc = [_pair_gauge_coeffs(f_["Q"], f_["u^c"]), _pair_gauge_coeffs(f_["Q"], f_["d^c"]),
                  _pair_gauge_coeffs(f_["L"], f_["e^c"])]
            beta = sm_matrix_yukawa_beta
        else:
            gb = [float(b_) for b_ in mssm_b()[0]]
            gc = [_susy_gauge_coeffs((f_["H_u"], f_["Q"], f_["u^c"])), _susy_gauge_coeffs((f_["H_d"], f_["Q"], f_["d^c"])),
                  _susy_gauge_coeffs((f_["H_d"], f_["L"], f_["e^c"]))]
            beta = mssm_matrix_yukawa_beta

        def rhs(v: List[float], nf: int) -> List[float]:
            g = v[:3]
            ys_ = _unpack(v[3:], 3)
            out = [gb[i] * g[i] ** 3 / kk for i in range(3)]
            for b_, y_, c_ in zip(beta(*ys_), ys_, gc):
                gt = sum(ci * gi ** 2 for ci, gi in zip(c_, g))
                out += _pack([_clin((1 / kk, b_), (-gt / kk, y_))])
            return out
        return rhs, 3, 3
    if model not in ("LR", "LR+f") or chain is None:
        raise ValueError(f"unknown running model {model!r} (LR needs its chain)")
    b1 = [float(b_) for b_ in chain["b1"]]
    b2 = [[float(b_) for b_ in r_] for r_ in chain["b2"]]
    lc = lr_yukawa_gauge_coeffs()

    def rhs_lr(v: List[float], nf: int) -> List[float]:
        al = [1 / w_ for w_ in v[:4]]
        g2s = [4 * math.pi * a_ for a_ in al]
        out = [-b1[i] / (2 * math.pi) - sum(b2[i][j] * al[j] for j in range(4)) / (8 * math.pi ** 2) for i in range(4)]
        ys_ = _unpack(v[4:], n_m)
        for b_, y_, cs_ in zip(lr_matrix_yukawa_beta(*ys_), ys_, coeffs):
            gt = sum(ci * g_ for ci, g_ in zip(cs_, g2s))
            out += _pack([_clin((1 / kk, b_), (-gt / kk, y_))])
        return out
    n_m = 5 if model == "LR+f" else 4
    coeffs = [lc["q"], lc["q"], lc["l"], lc["l"]] + ([lr_majorana_gauge_coeffs()] if n_m == 5 else [])
    return rhs_lr, 4, n_m


def run_yukawa_matrices(gauge: Sequence[float], mats: Sequence[List[List[complex]]], mu0: float, mu1: float,
                        model: str, chain: Dict[str, Any] | None = None,
                        steps: int | None = None) -> Tuple[List[float], List[List[List[complex]]]]:
    """Run (gauge, matrices) from mu0 to mu1 in one model (see matrix_yukawa_rhs)."""
    rhs, ng, nm = matrix_yukawa_rhs(model, chain)
    if len(gauge) != ng or len(mats) != nm:
        raise ValueError(f"{model} running takes {ng} gauge entries and {nm} matrices")
    v = integrate_ln_mu(list(gauge) + _pack(mats), mu0, mu1, rhs, [], steps or int(num("rg_steps_per_efold")))
    return v[:ng], _unpack(v[ng:], nm)


def _sing_vals(y: List[List[complex]]) -> List[float]:
    """Singular values, ascending. The largest from the eigenvalues of H = Y Y^dag; the other two from the invariants
    |det Y|^2 = s1 s2 s3 and c2 = s1 s2 + s3 (s1 + s2) (sum of H's principal 2x2 minors, s = sigma^2), which keep
    full relative precision when the smaller ones are 1e-3 to 1e-5 of the largest (the eigenvalues do not)."""
    h = _mm_dag(y)
    s3 = max(_herm3_eigvals(h)[2], 0)
    if s3 == 0:
        return [0.0, 0.0, 0.0]
    det = (y[0][0] * (y[1][1] * y[2][2] - y[1][2] * y[2][1]) - y[0][1] * (y[1][0] * y[2][2] - y[1][2] * y[2][0])
           + y[0][2] * (y[1][0] * y[2][1] - y[1][1] * y[2][0]))
    c2 = sum((h[i][i] * h[j][j] - abs(h[i][j]) ** 2).real for i, j in ((0, 1), (0, 2), (1, 2)))
    p = abs(det) ** 2 / s3
    sm = max((c2 - p) / s3, 0)
    s2 = (sm + math.sqrt(max(sm * sm - 4 * p, 0))) / 2
    s1 = p / s2 if s2 > 0 else 0.0
    return [math.sqrt(s1), math.sqrt(s2), math.sqrt(s3)]


def sm_yukawas_at_mt(st: Sequence[float], base: Dict[str, float], lepton_ratios: Sequence[float],
                     v_ckm: List[List[complex]]) -> List[List[List[complex]]]:
    """Y_u, Y_d, Y_e at m_t(m_t): third generation from st = [g1, g2, g3, y_t, y_b, y_tau], the light quarks from
    the QCD-run same-type ratios (base: ratios_at's entry at m_t(m_t)), the leptons from their running-mass
    ratios; Y_u and Y_e diagonal, Y_d = V diag (the measured CKM matrix: the mixing feeds the running at
    order V_ts^2 y_t^2, and the texture stage that predicts V reads only the eigenvalues)."""
    du = [st[3] * base["r_ct"] * base["r_uc"], st[3] * base["r_ct"], st[3]]
    dd = [st[4] * base["r_sb"] * base["r_ds"], st[4] * base["r_sb"], st[4]]
    de = [st[5] * lepton_ratios[0], st[5] * lepton_ratios[1], st[5]]
    return [[[complex(du[i] if i == j else 0) for j in range(3)] for i in range(3)],
            [[v_ckm[i][j] * dd[j] for j in range(3)] for i in range(3)],
            [[complex(de[i] if i == j else 0) for j in range(3)] for i in range(3)]]


def yukawas_at_scale(flav: Dict[str, Any], mu: float, m_susy: float | None = None,
                     tan_beta: float | None = None) -> Dict[str, Any]:
    """Gauge couplings, Yukawa matrices, masses (GeV, ascending, times v/sqrt 2: in the MSSM the SM-normalized
    y sin(beta) or y cos(beta)) and the quark mixing at mu: SM matrix running from m_t(m_t), and above m_susy
    (if given) MSSM running after the tan(beta) matching."""
    mt, g, ms_ = flav["runner"].matrix_start()
    v_h = flav["runner"].v
    if m_susy is None or mu <= m_susy:
        g, ys_ = run_yukawa_matrices(g, ms_, mt, mu, "SM")
        sc = (1.0, 1.0, 1.0)
    else:
        g, ys_ = run_yukawa_matrices(g, ms_, mt, m_susy, "SM")
        sb, cb = tan_beta / math.sqrt(1 + tan_beta ** 2), 1 / math.sqrt(1 + tan_beta ** 2)
        sc = (sb, cb, cb)
        ys_ = [[[z / s_ for z in row] for row in y_] for y_, s_ in zip(ys_, sc)]
        g, ys_ = run_yukawa_matrices(g, ys_, m_susy, mu, "MSSM")
    kap = v_h / math.sqrt(2)
    masses = {k: [s_ * kap * f_ for s_ in _sing_vals(y_)] for k, y_, f_ in zip("ude", ys_, sc)}
    (_, uu), (_, ud) = _takagi_like(ys_[0]), _takagi_like(ys_[1])
    return {"mu": mu, "gauge": g, "Y": ys_, "masses": masses, "V": _cmat_mul(_cdag3(uu), ud)}


def matrix_rge_checks(seed: int) -> Dict[str, float]:
    """The reduced matrix RGEs against the general formula (mv_yukawa_beta) at a random point, three
    generations, every component written out: the SM (Q, u^c, d^c, L, e^c and one complex doublet H) and the
    left-right theory (Q_L, Q_R^c, L_L, L_R^c and the bidoublet Phi, Phi~ = sigma2 Phi* sigma2). Returns the
    largest relative deviation of each."""
    rng = _UniformStream(seed)

    def rmat() -> List[List[complex]]:
        return [[complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(3)] for _ in range(3)]
    idx: Dict[Tuple[Any, ...], int] = {}

    def ix(*k: Any) -> int:
        return idx.setdefault(k, len(idx))

    def dev(got, want) -> float:
        return max(abs(got[i][j] - want[i][j]) for i in range(3) for j in range(3)) / max(
            abs(want[i][j]) for i in range(3) for j in range(3))
    out = {}
    # SM: Y_u q_a eps_ab H_b u^c + Y_d q_a H*_a d^c + Y_e l_a H*_a e^c (complex scalars H_1, H_2 = 0, 1)
    yu, yd, ye = rmat(), rmat(), rmat()
    terms = []
    for i in range(3):
        for j in range(3):
            for c in range(3):
                terms += [(yu[i][j], ix("q", i, 0, c), ix("uc", j, c), 1, False),
                          (-yu[i][j], ix("q", i, 1, c), ix("uc", j, c), 0, False),
                          (yd[i][j], ix("q", i, 0, c), ix("dc", j, c), 0, True),
                          (yd[i][j], ix("q", i, 1, c), ix("dc", j, c), 1, True)]
            terms += [(ye[i][j], ix("l", i, 0), ix("ec", j), 0, True), (ye[i][j], ix("l", i, 1), ix("ec", j), 1, True)]
    bt = mv_yukawa_beta(terms, 2)
    r2 = math.sqrt(2)
    got = [[[bt[a_].get((ix(f1, i, *w1), ix(f2, j, *w2)), 0) * r2 for j in range(3)] for i in range(3)]
           for a_, f1, w1, f2, w2 in ((2, "q", (0, 0), "uc", (0,)), (0, "q", (0, 0), "dc", (0,)), (0, "l", (0,), "ec", ()))]
    out["SM"] = max(dev(g_, w_) for g_, w_ in zip(got, sm_matrix_yukawa_beta(yu, yd, ye)))
    # left-right: Y Phi_ab q_a qc_b, Phi complex scalar k = 2a + b; Phi~ = [[P22*, -P21*], [-P12*, P11*]]
    ys = [rmat() for _ in range(4)]
    tilde = {(0, 0): (3, 1), (0, 1): (2, -1), (1, 0): (1, -1), (1, 1): (0, 1)}
    idx.clear()
    terms = []
    for f1, f2, nc, ya, yb in (("q", "qc", 3, ys[0], ys[1]), ("l", "lc", 1, ys[2], ys[3])):
        for i in range(3):
            for j in range(3):
                for c in range(nc):
                    for a_ in range(2):
                        for b_ in range(2):
                            k_, sg = tilde[(a_, b_)]
                            terms += [(ya[i][j], ix(f1, i, a_, c), ix(f2, j, b_, c), 2 * a_ + b_, False),
                                      (sg * yb[i][j], ix(f1, i, a_, c), ix(f2, j, b_, c), k_, True)]
    bt = mv_yukawa_beta(terms, 4)
    got = [[[bt[a_].get((ix(f1, i, 0, 0), ix(f2, j, 0, 0)), 0) * r2 for j in range(3)] for i in range(3)]
           for a_, f1, f2 in ((0, "q", "qc"), (6, "q", "qc"), (0, "l", "lc"), (6, "l", "lc"))]
    out["LR"] = max(dev(g_, w_) for g_, w_ in zip(got, lr_matrix_yukawa_beta(*ys)))
    # with Delta_R (5c): -L = f_ij lc_i,a D_ab lc_j,b, D symmetric: D_00, D_11 and D_01 = D_10 = D_+/sqrt2 (complex 4, 6, 5)
    f_ = rmat()
    f_ = [[(f_[i][j] + f_[j][i]) / 2 for j in range(3)] for i in range(3)]
    dk = {(0, 0): (4, 1.0), (1, 1): (6, 1.0), (0, 1): (5, 1 / r2), (1, 0): (5, 1 / r2)}
    terms_d = list(terms)
    for i in range(3):
        for j in range(3):
            for a_ in range(2):
                for b_ in range(2):
                    k_, w_ = dk[(a_, b_)]
                    terms_d.append((f_[i][j] * w_, ix("lc", i, a_, 0), ix("lc", j, b_, 0), k_, False))
    bt = mv_yukawa_beta(terms_d, 7)
    got = [[[bt[a_].get((ix(f1, i, 0, 0), ix(f2, j, 0, 0)), 0) * r2 for j in range(3)] for i in range(3)]
           for a_, f1, f2 in ((0, "q", "qc"), (6, "q", "qc"), (0, "l", "lc"), (6, "l", "lc"))]
    got.append([[bt[8].get((ix("lc", i, 0, 0), ix("lc", j, 0, 0)), 0) / r2 for j in range(3)] for i in range(3)])
    out["LR_Delta"] = max(dev(g_, w_) for g_, w_ in zip(got, lr_matrix_yukawa_beta(*ys, f=f_)))
    # MSSM: W = Q_a eps_ab H_u,b Y_u u^c + Q_a eps_ab H_d,b Y_d d^c + L_a eps_ab H_d,b Y_e e^c (eps_12 = 1)
    yu, yd, ye = rmat(), rmat(), rmat()
    idx.clear()
    terms_w = []
    for i in range(3):
        for j in range(3):
            for c in range(3):
                for hh, y_, fc in (("Hu", yu, "uc"), ("Hd", yd, "dc")):
                    terms_w += [(y_[i][j], ix("q", i, 0, c), ix(fc, j, c), ix(hh, 1)),
                                (-y_[i][j], ix("q", i, 1, c), ix(fc, j, c), ix(hh, 0))]
            terms_w += [(ye[i][j], ix("l", i, 0), ix("ec", j), ix("Hd", 1)), (-ye[i][j], ix("l", i, 1), ix("ec", j), ix("Hd", 0))]
    bw = superpotential_yukawa_beta(terms_w)
    got = [[[bw(ix("q", i, 0, 0), ix("uc", j, 0), ix("Hu", 1)) for j in range(3)] for i in range(3)],
           [[bw(ix("q", i, 0, 0), ix("dc", j, 0), ix("Hd", 1)) for j in range(3)] for i in range(3)],
           [[bw(ix("l", i, 0), ix("ec", j), ix("Hd", 1)) for j in range(3)] for i in range(3)]]
    out["MSSM"] = max(dev(g_, w_) for g_, w_ in zip(got, mssm_matrix_yukawa_beta(yu, yd, ye)))
    return out


def _takagi_like(y: List[List[complex]]) -> Tuple[List[float], List[List[complex]]]:
    """Singular values (ascending) and the left singular vectors (columns), each column's largest entry made
    real positive."""
    h = _cmat_mul(y, _cdag3(y))
    ev = _herm3_eigvals(h)
    cols = []
    for e_ in ev:
        v_ = _herm3_eigvec(h, e_)
        big = max(v_, key=abs)
        ph = big.conjugate() / abs(big)
        cols.append([z * ph for z in v_])
    return _sing_vals(y), [[cols[j][i] for j in range(3)] for i in range(3)]


# =============================================================================
# 6w. PART Y: THE SO(10) YUKAWA SECTOR, CAN IT GIVE THE CHARGED-FERMION MASSES?
# =============================================================================
# With a 10 and a 126 coupling to the fermions, the Yukawa matrices are symmetric and shared by all four
# sectors: M_u = a Y10 + b Y126, M_d = c Y10 + d Y126, M_e = c Y10 - 3 d Y126 (a-d: the light Higgs'
# components). Two tests, at the scale where the relations hold (each chain's M_I):
#   Y1. Pati-Salam selection rule (exact): between M_I and M_GUT SU(4) is unbroken and <210> is a PS singlet,
#       so nothing mixes the 10's bidoublet (1,2,2) (an SU(4) singlet) with the 126's (15,2,2) (an SU(4) 15);
#       T11's contraction H_i S_ijklm phi_jklm indeed reaches only the (6,1,1). The light Higgs then lies in
#       one SU(4) irrep: the 10 alone (M_e = M_d) or the 126 alone (M_e = -3 M_d), for every generation at
#       once. Tested on m_e/m_d, m_mu/m_s, m_tau/m_b at M_I.
#   Y2. Where the doublets can mix (SU(4) broken above M_I), eliminating Y10, Y126 gives the sum rule
#       M_e = c1 M_d + c2 M_u with any complex c1, c2. In the basis where M_u is diagonal,
#       M_d = Psi V diag(m_d e^{2ia}, m_s e^{2ib}, m_b) V^T Psi (with M_u real diagonal the up-quark phases
#       Psi = diag(e^{i psi1}, e^{i psi2}, 1) are physical). Eight unknowns for the three charged-lepton masses:
#       if no point reaches them, the sum rule is excluded whatever the neutrinos do.
def masses_at_scale(flav: Dict[str, Any], mu: float) -> Dict[str, List[float]]:
    """Running masses at mu (GeV, ascending): the one matrix running from m_t(m_t) (yukawas_at_scale)."""
    return yukawas_at_scale(flav, mu)["masses"]


def _mm_dag(m: List[List[complex]]) -> List[List[complex]]:
    return [[sum(m[i][k] * m[j][k].conjugate() for k in range(3)) for j in range(3)] for i in range(3)]


def _cmat_mul(a: List[List[complex]], b: List[List[complex]]) -> List[List[complex]]:
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def _cmat_inv3(m: List[List[complex]]) -> List[List[complex]]:
    """Inverse of a complex 3x3 matrix by its adjugate."""
    cof = [[m[(i + 1) % 3][(j + 1) % 3] * m[(i + 2) % 3][(j + 2) % 3] - m[(i + 1) % 3][(j + 2) % 3] * m[(i + 2) % 3][(j + 1) % 3]
            for j in range(3)] for i in range(3)]
    det = sum(m[0][j] * cof[0][j] for j in range(3))
    return [[cof[j][i] / det for j in range(3)] for i in range(3)]


def _sing_max(m: List[List[complex]]) -> float:
    """Largest singular value."""
    return math.sqrt(max(_herm3_eigvals(_mm_dag(m))[2], 0))


def ps_doublet_mixing(seed: int) -> Dict[str, Any]:
    """T15c. The quartics that mix the 10's (1,2,2) with the 126bar's (15,2,2) through <(10bar,1,3)>: PQ allows
    10* 126bar 126 126bar (+2 - 2 + 2 - 2 = 0). Under Pati-Salam they are two independent contractions,
    I_A = H*^{al ad} S^a_b,al ad D_ac,ef D*^bc,ef and I_B = H*^{al ad} S^a_b,al bd D_ac,ad f D*^bc,bd f (SU(4) indices a-c,
    SU(2)_L al, SU(2)_R ad, bd, e, f; D symmetric in both pairs). Built as explicit tensors: invariance under a random
    U(4) x U(2) x U(2) element (Cayley transforms), then the mixing coefficient at the vev D_44,22 = v_R between the
    normalized doublets H = e_al x e_ad and S = T_15 x e_al x e_ad (T_15 = diag(1, 1, 1, -3)/sqrt 12, the 126's doublet
    that carries the -3 of the sum rule)."""
    rng = _UniformStream(seed)
    r4, r2 = range(4), range(2)

    def cx() -> complex:
        return complex(rng.uniform(-1, 1), rng.uniform(-1, 1))

    def unitary(n: int) -> List[List[complex]]:
        a = [[complex(0)] * n for _ in range(n)]
        for i in range(n):
            a[i][i] = complex(rng.uniform(-1, 1), 0)
            for j in range(i + 1, n):
                a[i][j] = cx()
                a[j][i] = a[i][j].conjugate()
        m1 = [[(1 if i == j else 0) - 1j * a[i][j] for j in range(n)] for i in range(n)]
        m2 = [[(1 if i == j else 0) + 1j * a[i][j] for j in range(n)] for i in range(n)]
        aug = [row[:] + [complex(1 if i == j else 0) for j in range(n)] for i, row in enumerate(m2)]
        for i in range(n):
            piv = max(range(i, n), key=lambda r_: abs(aug[r_][i]))
            aug[i], aug[piv] = aug[piv], aug[i]
            aug[i] = [z / aug[i][i] for z in aug[i]]
            for r_ in range(n):
                if r_ != i:
                    f_ = aug[r_][i]
                    aug[r_] = [z - f_ * w_ for z, w_ in zip(aug[r_], aug[i])]
        inv_ = [row[n:] for row in aug]
        return [[sum(m1[i][k] * inv_[k][j] for k in range(n)) for j in range(n)] for i in range(n)]

    def z4() -> List[List[List[complex]]]:
        return [[[complex(0)] * 2 for _ in r2] for _ in r4]

    def i_a(h, s_, d) -> complex:
        return sum(h[al][ad].conjugate() * s_[a][b][al][ad] * d[a][c][e][f] * d[b][c][e][f].conjugate()
                   for al in r2 for ad in r2 for a in r4 for b in r4 for c in r4 for e in r2 for f in r2)

    def i_b(h, s_, d) -> complex:
        return sum(h[al][ad].conjugate() * s_[a][b][al][bd] * d[a][c][ad][f] * d[b][c][bd][f].conjugate()
                   for al in r2 for ad in r2 for bd in r2 for a in r4 for b in r4 for c in r4 for f in r2)
    h = [[cx() for _ in r2] for _ in r2]
    s_ = [z4() for _ in r4]
    d = [z4() for _ in r4]
    for a in r4:
        for b in r4:
            for al in r2:
                for ad in r2:
                    s_[a][b][al][ad] = cx()
    for al in r2:
        for ad in r2:
            tr = sum(s_[a][a][al][ad] for a in r4) / 4
            for a in r4:
                s_[a][a][al][ad] -= tr
    for a in r4:
        for b in range(a, 4):
            for c in r2:
                for e in range(c, 2):
                    z = cx()
                    for i, j in ((a, b), (b, a)):
                        for k, l in ((c, e), (e, c)):
                            d[i][j][k][l] = z
    u, v, w = unitary(4), unitary(2), unitary(2)
    uc = [[z.conjugate() for z in row] for row in u]
    h2 = [[sum(v[al][x_] * w[ad][y_] * h[x_][y_] for x_ in r2 for y_ in r2) for ad in r2] for al in r2]
    s2, d2 = [z4() for _ in r4], [z4() for _ in r4]
    for a in r4:
        for b in r4:
            for al in r2:
                for ad in r2:
                    s2[a][b][al][ad] = sum(u[a][p_] * uc[b][q_] * v[al][x_] * w[ad][y_] * s_[p_][q_][x_][y_]
                                           for p_ in r4 for q_ in r4 for x_ in r2 for y_ in r2)
                    d2[a][b][al][ad] = sum(uc[a][p_] * uc[b][q_] * w[al][x_] * w[ad][y_] * d[p_][q_][x_][y_]
                                           for p_ in r4 for q_ in r4 for x_ in r2 for y_ in r2)
    inv_dev = max(abs(i_a(h2, s2, d2) / i_a(h, s_, d) - 1), abs(i_b(h2, s2, d2) / i_b(h, s_, d) - 1))
    dv = [z4() for _ in r4]
    dv[3][3][1][1] = complex(1)
    t15 = [1 / math.sqrt(12)] * 3 + [-3 / math.sqrt(12)]
    coef = []
    for ad in r2:
        hd = [[complex(0)] * 2 for _ in r2]
        hd[0][ad] = complex(1)
        sd = [z4() for _ in r4]
        for a in r4:
            sd[a][a][0][ad] = complex(t15[a])
        coef.append((abs(i_a(hd, sd, dv)), abs(i_b(hd, sd, dv))))
    pq = Fr(2) - 2 + 2 - 2
    return {"invariance_dev": inv_dev, "coefficients": coef, "clebsch": max(a_ for a_, _ in coef),
            "pq_charge": pq, "exact": math.sqrt(3) / 2}


def ps15_component_clebsches() -> Dict[str, Any]:
    """T15d. The Hermitian PQ-allowed quartics Sigma^dag Sigma D D^dag (Sigma the 126bar's (15,2,2), D its (10bar,1,3)):
    beyond the universal one, five Pati-Salam contractions (SU(4) on Sigma's upper or lower index, SU(2)_R, mixed).
    Each SM component's mass^2 = M_15^2 + v_R^2 sum_k lambda_k c_k, c_k evaluated on a representative state at the vev
    D_44,22 = v_R (the holomorphic Sigma Sigma D* D* terms, also PQ-allowed, would split each complex component in two:
    not included). Components (SU(3), Y) for each SU(2)_R side T3R = -+1/2: octet (8, T3R), leptoquark Sigma^c_4
    (3, 2/3 + T3R), Sigma^4_c (3bar, -2/3 + T3R), and the T_15 doublet (1, T3R), which joins the light Higgs."""
    r4, r2 = range(4), range(2)

    def z():
        return [[[[complex(0)] * 2 for _ in r2] for _ in r4] for _ in r4]
    dv = z()
    dv[3][3][1][1] = complex(1)

    def q(k: int, st) -> float:
        t = complex(0)
        for a in r4:
            for b in r4:
                for al in r2:
                    for ad in r2:
                        sc = st[a][b][al][ad].conjugate()
                        if sc == 0:
                            continue
                        for c in r4:
                            for e in r4:
                                for g in r2:
                                    if k == 2:
                                        t += sc * sum(st[c][b][al][ad] * dv[a][e][f][g].conjugate() * dv[c][e][f][g] for f in r2)
                                    elif k == 3:
                                        t += sc * sum(st[a][c][al][ad] * dv[b][e][f][g] * dv[c][e][f][g].conjugate() for f in r2)
                                    else:
                                        for bd in r2:
                                            if k == 4:
                                                t += sc * st[a][b][al][bd] * dv[c][e][bd][g] * dv[c][e][ad][g].conjugate()
                                            elif k == 5:
                                                t += sc * st[c][b][al][bd] * dv[a][e][ad][g].conjugate() * dv[c][e][bd][g]
                                            elif k == 6:
                                                t += sc * st[a][c][al][bd] * dv[b][e][bd][g] * dv[c][e][ad][g].conjugate()
        return t.real
    t15 = [1 / math.sqrt(12)] * 3 + [-3 / math.sqrt(12)]
    comps = []
    for ad, t3r in ((0, Fr(-1, 2)), (1, Fr(1, 2))):
        for lab, d3, y, idx in (("octet", 8, t3r, (0, 1)), ("Sigma^c_4", 3, Fr(2, 3) + t3r, (0, 3)),
                                ("Sigma^4_c", 3, Fr(-2, 3) + t3r, (3, 0)), ("T15 doublet", 1, t3r, None)):
            st = z()
            if idx:
                st[idx[0]][idx[1]][0][ad] = complex(1)
            else:
                for a in r4:
                    st[a][a][0][ad] = complex(t15[a])
            b1_, _ = chain_b(("U1", "SU2", "SU3"), [((y, 2, d3), "scalar", 1)], GUT_NORM)
            b0_, _ = chain_b(("U1", "SU2", "SU3"), [], GUT_NORM)                 # the gauge bosons' own part
            b1_ = [a_ - c_ for a_, c_ in zip(b1_, b0_)]
            comps.append({"name": f"{lab} (T3R {t3r})", "SU3": d3, "Y": y, "c": [q(k, st) for k in (2, 3, 4, 5, 6)],
                          "b": b1_, "heavy": idx is not None})
    return {"components": comps}


def inert_doublet_symmetries() -> Dict[str, Any]:
    """T15c. The scalar 16 (chi) that carries the inert doublet: its PQ charge from its allowed couplings, its stability,
    and whether anything splits its neutral components at tree level. Centre Z_4 classes: 16: 1, 10 and 126: 2.
    R = (-1)^(3(B-L) + 2s) (Part AA1): fermion 16 even, scalar 16 odd, 10 and 126 even."""
    q16, q10, q126b = Fr(1), Fr(-2), Fr(-2)
    q_chi = -q10 / 2                                       # chi chi 10 invariant
    out = {"q_chi": q_chi, "chi_chi_126bar_allowed": 2 * q_chi + q126b == 0}
    r_ = {"psi16": 1, "chi16": -1, "10": 1}
    out["psi_chi_10_R"] = r_["psi16"] * r_["chi16"] * r_["10"]      # -1: forbidden, so chi's lightest state is stable
    out["psi_chi_10_PQ"] = q16 + q_chi + q10
    cls = {"chi": 1, "10": 2}
    out["splitting_class"] = (2 * (cls["10"] - cls["chi"])) % 4      # (H^dag chi)^2: needs class 0 to exist
    out["splitting_renormalizable"] = out["splitting_class"] == 0
    return out


def ps15_t15d(wk: Dict[str, Any], flav: Dict[str, Any], s10: Dict[str, Any], scp: Dict[str, Any], pdk: Dict[str, Any],
              defs: Dict[str, Any], x: Dict[str, float], a_l: float, lam_max: float) -> Dict[str, Any]:
    """T15d at the working point. (1) The (15,2,2) components' masses from five quartics drawn in T9's box, and their
    one-loop thresholds at M_I, Delta_i = sum b_i ln(m/M_I)/2 pi, put into the chain (two loops) against T7's +-1 band.
    (2) The inert doublet's neutral splitting, second order in chi chi 10 (A = k10 M_s <H>) and chi chi 126bar
    (B = k126 M_s v_R): Delta m = 2 |B| |A|^2 /(M_s^4 M_eta), M_s ~ M_I; it must beat the inelastic threshold in xenon,
    mu v_max^2/2, and stay below T_f = M_eta/x_f (the freeze-out assumed a degenerate doublet). (3) PQ quality: a
    Planck-suppressed sigma^n/M_P^(n-4) shifts theta-bar by ~ n v_s^n/(2^(n/2) M_P^(n-4) chi_top); the smallest n that keeps
    it below Part O's bound, for f_a from 1e8 GeV up. (4) Higgs: what lambda_SM(M_I) the measured Higgs needs there."""
    out: Dict[str, Any] = {}
    # (1)
    cl = ps15_component_clebsches()
    heavy = [c_ for c_ in cl["components"] if c_["heavy"]]
    rng = _UniformStream(int(num("potential_seed")) + 7)
    m15, v_r, m_i = wk["M_15"], wk["v_R"], wk["M_I"]
    rho = (v_r / m15) ** 2
    gn = float(GUT_NORM)
    ch15 = defs["PS+15"]
    lim = pdk["limit_e_pi0"]
    res_ = []
    n_neg = 0
    for _ in range(int(num("t15d_points"))):
        lam = [rng.uniform(-lam_max, lam_max) for _ in range(5)]
        m2 = [1 + rho * sum(l_ * c_ for l_, c_ in zip(lam, co["c"])) for co in heavy]
        if min(m2) <= 0:
            n_neg += 1
            continue
        d_ = [sum(float(co["b"][i]) * math.log(m15 * math.sqrt(mm) / m_i) for co, mm in zip(heavy, m2)) / (2 * math.pi)
              for i in range(3)]                                                     # U(1)_Y (GUT), SU(2)_L, SU(3)
        shifts = [d_[2] - d_[1], (d_[0] - (1 - gn) * d_[2]) / gn - d_[1]]            # into Pati-Salam's two residuals
        q_ = solve_chain(ch15, x, 2, shifts)
        if not q_["consistent"]:
            continue
        tau = proton_lifetime(x, q_["M_GUT"], q_["alpha_GUT"], None, a_l, ch15, q_)
        res_.append({"spread": max(m2) / min(m2), "shift": max(abs(v_) for v_ in shifts), "M_I": q_["M_I"],
                     "tau": tau, "v_R": q_["M_I"] / math.sqrt(4 * math.pi / q_["inv_alpha_MI"][2])})
    floor = wk["neutrino"]["floor"]
    if res_:
        srt = lambda k_: sorted(r_[k_] for r_ in res_)
        q5 = lambda v_: (v_[0], v_[len(v_) // 2], v_[-1])
        out["components"] = {"clebsches": cl["components"], "rho": rho, "drawn": int(num("t15d_points")),
                             "negative": n_neg, "kept": len(res_), "mass_ratio": q5([math.sqrt(v_) for v_ in srt("spread")]),
                             "max_shift": q5(srt("shift")), "M_I": q5(srt("M_I")),
                             "within_T7_band": sum(r_["shift"] <= num("threshold_band") for r_ in res_) / len(res_),
                             "proton_ok": sum(r_["tau"] > lim for r_ in res_) / len(res_),
                             "neutrino_floor_ok": sum(r_["v_R"] >= floor for r_ in res_) / len(res_),
                             "both_ok": sum(r_["tau"] > lim and r_["v_R"] >= floor for r_ in res_) / len(res_)}
    # (2)
    m_eta = defs["PS+15"]["sm_step"][0]
    x_f = dm_relic_mass(PS15_DM, _comparison("Omega_c_h2")[0])["x_f"]
    gev = x["e_charge"] * 10 ** 9
    m_xe = x["A_r_Xe"] * x["u_kg"] * x["c"] ** 2 / gev
    mu = m_eta * m_xe / (m_eta + m_xe)
    v_max = (x["v_esc_km_s"] + x["v_earth_km_s"]) * 1000 / x["c"]
    dm_min = mu * v_max ** 2 / 2
    dm_max = m_eta / x_f
    h_ = flav["runner"].v / math.sqrt(2)
    m_s = m_i
    unit = 2 * h_ ** 2 * v_r / (m_s * m_eta)                     # Delta m at k10 = k126 = 1
    out["splitting"] = {"M_eta": m_eta, "delta_min_GeV": dm_min, "delta_max_GeV": dm_max, "delta_at_unit_GeV": unit,
                        "k_product_min": dm_min / unit, "k_product_max": dm_max / unit,
                        "possible": dm_min / unit < 1}
    # (3)
    chi = (scp["axion"]["ma_fa_MeV2"] * 10 ** -6) ** 2         # GeV^4
    th_max = scp["bound"]["theta_max"]
    m_red = s10.get("M_P_reduced") or (planck_units()["E_P_GeV"] / math.sqrt(8 * math.pi))
    rows = []
    for f_a in (10 ** 8, 10 ** 10, 10 ** 12):
        v_s = 3 * f_a                                            # sigma 10 10: f_a = v_sigma/3 (V2)
        n_min = None
        for n in range(5, int(num("t15d_n_max")) + 1):
            if math.log(n) + n * math.log(v_s) - n / 2 * math.log(2) - (n - 4) * math.log(m_red) - math.log(chi) < math.log(th_max):
                n_min = n
                break
        rows.append({"f_a": f_a, "n_min": n_min})
    out["pq_quality"] = {"rows": rows, "theta_max": th_max}
    # (4)
    out["higgs"] = {"lambda_SM_at_MI": s10["vacuum"]["rows"]["PS+15"]["lambda_SM_at_MI"], "M_I": m_i,
                    "mu0": s10["vacuum"]["mu0"]}
    return out


# T15i. The inert doublet's quartics. AA3's 573 GeV is the freeze-out of a doublet with gauge interactions only; its
# potential also has lambda_3 |H|^2 |eta|^2 + lambda_4 |H^dag eta|^2 (both allowed by PS+15's symmetries) and no
# renormalizable lambda_5 (T15c: the centre forbids (H^dag eta)^2; T15d's chi chi 10 x chi chi 126bar splitting is
# keV-GeV). The quartics add annihilation (Hambye et al. eq. 34) and split the charged state from the neutral ones, which
# sets the mass, the charged state's track length, Higgs-portal scattering and the oblique S, T. They are scanned over
# T9's box |lambda| <= 1 (an assumption), with the doublet's own lambda_2 at most the box's edge for stability.
def inert_gauge_table(g: float, c2: float, m: float) -> Dict[Tuple[int, int], float]:
    """Hambye et al. eq. 32: the gauge sigma^ij v over the states 1-4 = H0, A0, H+, H- (zero where not listed)."""
    s2 = 1 - c2
    diag = (1 + 2 * c2 ** 2) * g ** 4 / (128 * math.pi * c2 ** 2 * m ** 2)
    off = s2 * g ** 4 / (64 * math.pi * c2 * m ** 2)
    out = {(1, 1): diag, (2, 2): diag, (3, 4): diag}
    out.update({p_: off for p_ in ((1, 3), (1, 4), (2, 3), (2, 4))})
    return out


def inert_quartic_table(l3: float, l4: float, l5: float) -> Dict[Tuple[int, int], float]:
    """Hambye et al. eq. 34: Lambda^ij over the states 0-3 = H0, A0, H+, H- (sigma_lambda^ij = Lambda^ij/(32 pi m^2))."""
    h0, a0, hc = (l3 + l4 + l5) / 2, (l3 + l4 - l5) / 2, l3 / 2
    out = {(0, 0): 2 * (h0 ** 2 + a0 ** 2 + 2 * hc ** 2), (1, 1): 2 * (h0 ** 2 + a0 ** 2 + 2 * hc ** 2),
           (2, 2): 2 * (h0 - a0) ** 2, (3, 3): 2 * (h0 - a0) ** 2, (0, 1): (h0 - a0) ** 2,
           (2, 3): (h0 + a0) ** 2 + 4 * hc ** 2}
    out.update({p_: (h0 - hc) ** 2 + (a0 - hc) ** 2 for p_ in ((0, 2), (0, 3), (1, 2), (1, 3))})
    return out


def _state_average(tab: Dict[Tuple[int, int], float], states: Sequence[int]) -> float:
    """Hambye et al. eq. 19 for degenerate states: sum over ordered pairs, equal weights 1/n^2."""
    return sum(tab.get((i, j), tab.get((j, i), 0)) for i in states for j in states) / len(states) ** 2


def su2_quartic_contraction(l3: float, l4: float) -> float:
    """sum |T|^2 over doublet indices for eta_a eta*_b -> H_c H*_d, T = lambda_3 d_ab d_cd + lambda_4 d_ac d_bd (the
    symmetric-phase amplitude of lambda_3 |H|^2 |eta|^2 + lambda_4 |H^dag eta|^2)."""
    d_ = lambda i, j: 1 if i == j else 0
    return sum((l3 * d_(a, b) * d_(c, e) + l4 * d_(a, c) * d_(b, e)) ** 2
               for a in range(2) for b in range(2) for c in range(2) for e in range(2))


def su2_lowering_sq(two_j: int, two_m: int) -> Fr:
    """|<j, m - 1|T-|j, m>|^2 = (j + m)(j - m + 1) for spin j (arguments doubled)."""
    return Fr(two_j + two_m, 2) * Fr(two_j - two_m + 2, 2)


def charged_decay_factor(two_j: int, real_neutral: bool) -> Fr:
    """The factor CFS write n^2 - 1 in Gamma(chi+ -> chi0 pi+): 4 |<chi0|T-|chi+>|^2 summed over the neutral real states.
    A real neutral state (Y = 0) takes the whole matrix element; a complex one (Y = 1/2) splits into two real states,
    each with half of it."""
    two_m_plus = 2 if two_j % 2 == 0 else 1                        # the charged state: m = 1 (Y = 0) or m = 1/2 (Y = 1/2)
    me2 = su2_lowering_sq(two_j, two_m_plus)
    per_state = me2 if real_neutral else me2 / 2
    return 4 * per_state * (1 if real_neutral else 2)


def oblique_f(m1: float, m2: float) -> float:
    """Barbieri-Hall-Rychkov eq. 28 (zero at m1 = m2)."""
    if abs(m1 / m2 - 1) < num("check_rel_tol"):
        return 0.0
    a_, b_ = m1 ** 2, m2 ** 2
    return (a_ + b_) / 2 - a_ * b_ / (a_ - b_) * math.log(a_ / b_)


def inert_oblique(m_c: float, m_s: float, m_a: float, x: Dict[str, float], v0: float) -> Dict[str, float]:
    """Delta T (eq. 27, v = v0/sqrt2), Delta S (eq. 65, Simpson in x) and the M_W shift at U = 0."""
    a_em, s2 = 1 / x["alpha_em_inv_MZ"], x["s2_hat_Z"]
    c2 = 1 - s2
    t_ = (oblique_f(m_c, m_a) + oblique_f(m_c, m_s) - oblique_f(m_a, m_s)) / (32 * math.pi ** 2 * a_em * (v0 ** 2 / 2))
    n_ = 2 * int(num("t15i_grid"))
    f_ = lambda u: u * (1 - u) * math.log((u * m_s ** 2 + (1 - u) * m_a ** 2) / m_c ** 2)
    s_ = sum((1 if k_ in (0, n_) else (4 if k_ % 2 else 2)) * f_(k_ / n_) for k_ in range(n_ + 1)) / (3 * n_) / (2 * math.pi)
    dmw = x["M_W"] * a_em / (2 * (c2 - s2)) * (-s_ / 2 + c2 * t_)
    return {"T": t_, "S": s_, "dM_W": dmw}


def charged_track(delta: float, x: Dict[str, float], factor: float) -> Dict[str, float]:
    """H+ -> H0 pi+ and H0 e+ nu (CFS eq. 25 with the doublet's factor): width (GeV) and c tau (m)."""
    gev = x["e_charge"] * 10 ** 9
    m_pi, f_pi = x["m_pi_MeV"] / 1000, x["f_pi_MeV"] / 1000
    g_pi = (factor * x["G_F"] ** 2 * x["V_ud"] ** 2 * delta ** 3 * f_pi ** 2 / (4 * math.pi)
            * math.sqrt(1 - m_pi ** 2 / delta ** 2)) if delta > m_pi else 0.0
    g_e = factor * x["G_F"] ** 2 * delta ** 5 / (60 * math.pi ** 3)
    hbar_c = x["h"] / (2 * math.pi) * x["c"] / gev
    return {"Gamma": g_pi + g_e, "c_tau_m": hbar_c / (g_pi + g_e), "pion_fraction": g_pi / (g_pi + g_e)}


def inert_quartic_check(m_t: float) -> Tuple[float, float, bool]:
    """T15i's self-check: (eq. 32's average against eq. 25 and the CFS sigma v against twice it, eq. 34's average against
    the SU(2) contraction / 8 at random quartics, the decay factor against CFS's n^2 - 1 and the doublet's 4)."""
    xs_ = _float_inputs()
    c2_ = 1 - xs_["s2_hat_Z"]
    g_ = math.sqrt(4 * math.pi / xs_["alpha_em_inv_MZ"] / xs_["s2_hat_Z"])
    a0_ = (3 - 2 * (1 - c2_) ** 2) * math.pi * (g_ ** 2 / (4 * math.pi)) ** 2 / (32 * c2_ ** 2 * m_t ** 2)
    avg_g = _state_average(inert_gauge_table(g_, c2_, m_t), range(1, 5))
    n_, y_, sp_, gx_, _ = DM_CANDIDATES[PS15_DM]
    cfs_ = dm_sigma_v(n_, y_, sp_, gx_, g_, math.sqrt(4 * math.pi / xs_["alpha_em_inv_MZ"] / c2_), m_t)
    rng_i = _UniformStream(int(num("potential_seed")) + 17)
    su2_dev = 0.0
    for _ in range(int(num("nu_sum_check_draws"))):
        l3_, l4_ = rng_i.uniform(-1, 1), rng_i.uniform(-1, 1)
        su2_dev = max(su2_dev, abs(8 * _state_average(inert_quartic_table(l3_, l4_, 0), range(4))
                                   / su2_quartic_contraction(l3_, l4_) - 1))
    fac_ok = (all(charged_decay_factor(k_ - 1, True) == k_ * k_ - 1 for k_ in (3, 5, 7))
              and charged_decay_factor(1, False) == 4)
    return max(abs(avg_g / a0_ - 1), abs(cfs_ / (2 * a0_) - 1)), su2_dev, fac_ok


def lz_limit(m: float) -> float:
    """LZ 2024's 90 % CL spin-independent limit (cm^2), log-log through its published points at 508, 1008, 2000 GeV
    (extended along the end segments)."""
    pts = [(float(k_), _comparison(f"sigma_SI_LZ_{k_}")[0]) for k_ in (508, 1008, 2000)]
    (m1, s1), (m2, s2) = pts[:2] if m < pts[1][0] else pts[1:]
    return math.exp(math.log(s1) + (math.log(m) - math.log(m1)) * (math.log(s2) - math.log(s1)) / (math.log(m2) - math.log(m1)))


def ps15_inert_quartics(wk: Dict[str, Any], defs: Dict[str, Any], x: Dict[str, float], flav: Dict[str, Any],
                        lam_max: float, m_h: float) -> Dict[str, Any]:
    """T15i over a grid in (lambda_3, lambda_4), lambda_5 = 0: per point the relic mass with the quartics, the charged
    splitting (tree, lambda_4, plus CFS's radiative part), the charged state's c tau, Higgs-portal scattering and S, T."""
    v0 = flav["runner"].v
    a_em, s2 = 1 / x["alpha_em_inv_MZ"], x["s2_hat_Z"]
    c2 = 1 - s2
    a2 = a_em / s2
    cw = math.sqrt(c2)
    d_rad = a2 * x["M_W"] * (1 - cw) / 2 * (1 + 1 / cw)            # CFS eqs. 8-9: Q = 1, Y = 1/2, sin^2(theta/2) = (1 - c)/2
    omega = _comparison("Omega_c_h2")[0]
    m0 = defs["PS+15"]["sm_step"][0]
    lam1 = m_h ** 2 / (2 * v0 ** 2)                                  # Hambye's lambda_1 (m_h^2 = 2 lambda_1 v0^2)
    floor = -math.sqrt(lam1 * lam_max)
    fac = float(charged_decay_factor(1, False))
    gev = x["e_charge"] * 10 ** 9
    m_nuc = (x["m_p"] + x["m_n"]) / 2 * x["c"] ** 2 / gev
    hbar_c_cm = x["h"] / (2 * math.pi) * x["c"] / gev * 100
    n_ = int(num("t15i_grid"))
    grid = [lam_max * (2 * k_ / (n_ - 1) - 1) for k_ in range(n_)]
    pts, n_unstable, n_charged, n_split = [], 0, 0, 0
    for l3 in grid:
        for l4 in grid:
            l_h0, l_hc = (l3 + l4) / 2, l3 / 2
            if min(l_h0, l_hc) <= floor:
                n_unstable += 1
                continue
            q_ = 2 * _state_average(inert_quartic_table(l3, l4, 0), range(4)) / (32 * math.pi)   # x 2: CFS's normalization
            rl = dm_relic_mass(PS15_DM, omega, q_)
            m_ = rl["M_GeV"]
            m_c = math.sqrt(m_ ** 2 - l4 * v0 ** 2 / 2)                  # m_H+^2 - m_H0^2 = (lambda_Hc - lambda_H0) v0^2
            delta = m_c - m_ + d_rad
            if delta <= 0:
                n_charged += 1
                continue
            if delta >= m_ / rl["x_f"]:
                n_split += 1
                continue
            mu = m_ * m_nuc / (m_ + m_nuc)
            s_si = l_h0 ** 2 * x["f_N_higgs"] ** 2 * mu ** 2 * m_nuc ** 2 / (math.pi * m_h ** 4 * m_ ** 2) * hbar_c_cm ** 2
            ob = inert_oblique(m_ + delta, m_, m_, x, v0)
            pts.append({"l3": l3, "l4": l4, "M": m_, "x_f": rl["x_f"], "delta": delta, "sigma_SI_cm2": s_si,
                        "lambda_L": l_h0, "dd_ok": s_si < lz_limit(m_),
                        "track": charged_track(delta, x, fac), **ob})
    out = {"grid": n_, "drawn": n_ * n_, "unstable": n_unstable, "charged_lighter": n_charged, "split": n_split,
           "kept": len(pts), "M_gauge": m0, "delta_rad": d_rad, "decay_factor": fac, "stability_floor": floor}
    if not pts:
        return out
    rng_ = lambda k_: (min(p_[k_] for p_ in pts), max(p_[k_] for p_ in pts))
    out.update({"M": rng_("M"), "delta": rng_("delta"), "sigma_SI": rng_("sigma_SI_cm2"),
                "c_tau_m": (min(p_["track"]["c_tau_m"] for p_ in pts), max(p_["track"]["c_tau_m"] for p_ in pts)),
                "track_rad": charged_track(d_rad, x, fac), "T_max": max(abs(p_["T"]) for p_ in pts),
                "S_max": max(abs(p_["S"]) for p_ in pts), "dM_W_max": max(abs(p_["dM_W"]) for p_ in pts),
                "M_W_sigma": sig("M_W")})
    ok_ = [p_ for p_ in pts if p_["dd_ok"]]
    out["dd_kept"] = len(ok_)
    if ok_:
        out["M_dd"] = (min(p_["M"] for p_ in ok_), max(p_["M"] for p_ in ok_))
        unit_si = lambda m_: (x["f_N_higgs"] ** 2 * (m_ * m_nuc / (m_ + m_nuc)) ** 2 * m_nuc ** 2
                              / (math.pi * m_h ** 4 * m_ ** 2) * hbar_c_cm ** 2)           # sigma_SI at lambda_L = 1
        out["lambda_L_cap"] = [(m_, math.sqrt(lz_limit(m_) / unit_si(m_))) for m_ in (m0, out["M_dd"][1])]
    # the electroweak loops left at lambda_L = 0 (Klasen et al.), against LZ at the band's ends
    lit_ = LITERATURE["inert_doublet_loop_dd"]["value"]
    loop_max = float(lit_["sigma_SI_loop_max_pb"]) * float(lit_["pb_in_cm2"])
    out["loop_sigma_SI_max"] = loop_max
    out["loop_margin"] = [(m_, lz_limit(m_) / loop_max) for m_ in (m0, out["M"][1])]
    # the LHC: ATLAS's disappearing-track higgsino limit at the same c tau (a higgsino pair is produced more often than
    # a scalar doublet's at equal mass: spin-0 Drell-Yan is p-wave)
    out["dt_limit_GeV"] = _comparison("disappearing_track_higgsino_GeV")[0]
    if ok_:
        out["delta_dd"] = (min(p_["delta"] for p_ in ok_), max(p_["delta"] for p_ in ok_))
    # the mass band's effect on the chain: the SM stage's light multiplet at the band's top
    if wk:
        b1_, b2_ = defs["PS+15"]["sm_step"][1], defs["PS+15"]["sm_step"][2]
        mi_ = []
        for m_ in (m0, out["M"][1]):
            ch = dict(defs["PS"], step=(wk["r"], defs["PS+15"]["b1"], defs["PS+15"]["b2"]), sm_step=(m_, b1_, b2_))
            mi_.append(solve_chain(ch, x, 2)["M_I"])
        out["M_I_shift"] = mi_[1] / mi_[0] - 1
    return out


# T15h. The GUT-scale thresholds of PS+15 from its potential, in place of Part T7's box |delta| <= 1. The heavy spectrum is
# T9-T11's (the 210's quartics and cubic, the 126's three couplings to <210>, the 10's splitting and its mixing with the
# 126's colour triplet, all in the same box) with one change: in PS+15 the 126's (15,2,2) sits at M_I, so its mass, like the
# (10bar,1,3)'s, is tuned light. That fixes one combination of the 126's couplings (solved for, kept only inside the box)
# and takes the (15,2,2) out of the GUT spectrum. Each heavy multiplet's response (T8's, leading log) is recomputed on the
# PS+15 chain, and checked against a full two-loop solve at the opposite sign (the linear model the scan uses). The answer
# is a distribution over viable potentials: tau_p and M_I quantiles, the fraction passing Super-K, and the Higgs bound read
# at those M_I (Part T15g). Assumed, as before: the scalar 16's partners and the PQ singlet at or below M_I, the heavy
# vectors at M_GUT (they define it).
def ps15_gut_thresholds(s10: Dict[str, Any], defs: Dict[str, Any], x: Dict[str, float], a_l: float,
                        pdk: Dict[str, Any], m1_nat: float, crit: Dict[str, Any] | None = None,
                        nu: Dict[str, Any] | None = None) -> Dict[str, Any] | None:
    base = s10["chains"].get("PS+15", {}).get("loop2")
    if not base or "tau_p_years" not in base:
        return None
    ch = defs["PS+15"]
    heavy = heavy_spectrum_band(ch, x, base, a_l)
    # linearity: the response at ln(M_h/M_GUT) = -1 against minus the response at +1 (heavy_spectrum_band's solve)
    nonlin = 0.0
    for r_, (_, rep, kind) in zip(heavy["rows"], PS_GUT_HEAVY):
        delta = [float(v_) / (2 * math.pi) for v_ in heavy_b(rep, kind)]
        q_ = solve_chain(ch, x, 2, [-(delta[0] - delta[1]), -(delta[2] - delta[1])])
        tau = proton_lifetime(x, q_["M_GUT"], q_["alpha_GUT"], None, a_l, ch, q_)
        dn = math.log(tau / base["tau_p_years"])
        nonlin = max(nonlin, abs(dn + r_["dlntau"]) / max(abs(r_["dlntau"]), num("check_rel_tol")))
    scan = potential_210_scan(heavy, base["alpha_GUT"], base["tau_p_years"], base["M_I"], pdk["limit_e_pi0"],
                              s10["vacuum"]["mu0"], m1_nat, light15=True, points=int(num("t15h_points")))
    w10 = scan["with_10"]
    lim = pdk["limit_e_pi0"]
    mu0 = s10["vacuum"]["mu0"]
    # each viable potential solved at two loops with its own shift (the scan's leading-log model only selects them;
    # its M_I is off by a median 7 % in ln, up to x2.4: theory/ps15_threshold_neutrinos.py), with what Part U's rows
    # need per potential: tau_p, the Majorana ceiling, lambda_SM(M_I) and T15b's neutrino test at r = 1
    pts10 = w10["points"]
    mh = _comparison("m_h")[0]
    band = 1 / (16 * math.pi ** 2)

    def full(i_: int) -> Dict[str, Any] | None:
        q_ = solve_chain(ch, x, 2, pts10[i_]["shift"])
        if not q_["consistent"]:
            return None
        g_r = math.sqrt(4 * math.pi / q_["inv_alpha_MI"][2])
        v_r = q_["M_I"] / g_r
        out_ = {"M_I": q_["M_I"], "tau_p": proton_lifetime(x, q_["M_GUT"], q_["alpha_GUT"], None, a_l, ch, q_),
                "lambda_SM": lambda_at_scale(crit, mh, q_["M_I"]) if crit else math.nan, "nu": None}
        if nu:
            cap = 2 * majorana_ceiling(q_, "PS+15", check=False)["f_max"] * v_r
            for f_ in nu["pts"]:
                f_need = (v_r / (4 * nu["k"] * f_["M_R_per_dm"])) ** 2 * (1 + f_["r126"] ** 2)
                if f_["M_R_over_M_I"] * nu["M_I_fit"] > cap or f_need >= 1:
                    continue
                lam_ = math.sqrt(f_need / (1 - f_need)) * g_r ** 2 / nu["c_mix"]     # (M_15/v_R)^2 = g_R^2 at r = 1
                if out_["nu"] is None or lam_ < out_["nu"]:
                    out_["nu"] = lam_
        return out_
    sol = [r_ for r_ in _parallel_map(full, len(pts10)) if r_]

    def q3(v_: List[float]) -> Tuple[float, float, float]:
        v_ = sorted(v_)
        return (v_[len(v_) // 6], v_[len(v_) // 2], v_[(5 * len(v_)) // 6]) if v_ else (math.nan,) * 3

    def frac(cond: Callable[[Dict[str, Any]], bool]) -> float:
        return sum(1 for r_ in sol if cond(r_)) / len(sol) if sol else math.nan
    tq = q3([r_["tau_p"] for r_ in sol])
    s_ln = math.log(tq[2] / tq[0]) / 2 if sol else math.nan
    nus = None
    if nu and sol:
        lam_max = nu["lam_max"]
        ok = [r_ for r_ in sol if r_["nu"] is not None and r_["nu"] <= lam_max]
        both = [r_ for r_ in ok if r_["tau_p"] > lim]
        nus = {"n": len(sol), "neutrinos": len(ok), "with_proton": len(both),
               "with_band": sum(1 for r_ in both if r_["lambda_SM"] > -band),
               "with_strict": sum(1 for r_ in both if r_["M_I"] < mu0), "band": band,
               "M_I": (min(r_["M_I"] for r_ in both), max(r_["M_I"] for r_ in both)) if both else None,
               "tau_p": (min(r_["tau_p"] for r_ in both), max(r_["tau_p"] for r_ in both)) if both else None,
               "lambda_SM": (min(r_["lambda_SM"] for r_ in both), max(r_["lambda_SM"] for r_ in both)) if both else None,
               "mixing": (min(r_["nu"] for r_ in both), max(r_["nu"] for r_ in both)) if both else None}
    return {"responses": heavy["rows"], "nonlinearity": nonlin, "tried": scan["tried"], "viable_210": scan["viable"],
            "viable": len(sol), "drawn": w10["viable"], "light15": w10["light15"], "tau_p_quantiles": tq,
            "M_I_quantiles": q3([r_["M_I"] for r_ in sol]),
            "linear": {"tau_p_quantiles": w10["tau_p_quantiles"], "M_I_quantiles": w10["M_I_quantiles"]},
            "triplet_light_quantiles": w10["triplet_light_quantiles"], "frac_proton_ok": frac(lambda r_: r_["tau_p"] > lim),
            "frac_vacuum_ok": frac(lambda r_: r_["M_I"] < mu0), "frac_leptogenesis_ok": frac(lambda r_: r_["M_I"] >= m1_nat),
            "frac_proton_and_vacuum": frac(lambda r_: r_["tau_p"] > lim and r_["M_I"] < mu0), "neutrinos": nus,
            "s_ln": s_ln, "margin": math.log(tq[1] / lim) / s_ln if sol else math.nan,
            "T7_tau_p": s10["thresholds"].get("PS+15", {}).get("tau_p"), "base_tau_p": base["tau_p_years"],
            "base_M_I": base["M_I"], "limit": lim, "channels": proton_channels(x, base, a_l, ch, pdk)}


def proton_channels(x: Dict[str, float], sol: Dict[str, Any], a_l: float, ch: Dict[str, Any],
                    pdk: Dict[str, Any]) -> Dict[str, Any]:
    """Part Q1b at a chain's solution: tau for e+ pi0, nubar K+, nubar pi+, the ratios (the scale, alpha_GUT and every
    threshold cancel in them, the operators' running nearly), and Super-K's limits."""
    tau = {c_: proton_lifetime(x, sol["M_GUT"], sol["alpha_GUT"], None, a_l, ch, sol, channel=c_)
           for c_ in ("e_pi0", "nu_K", "nu_pi")}
    return {"tau": tau, "ratio": {c_: tau[c_] / tau["e_pi0"] for c_ in tau},
            "limit": {"e_pi0": pdk["limit_e_pi0"], "nu_K": pdk["limit_K_nu"], "nu_pi": pdk["limit_pi_nu"]}}


# T15g. What the potential imposes on the Higgs: at tree level the B - L breaking field S (mass ~ v_R) is integrated out
# along the valley of the potential, V = -m_H^2 h^2 - m_S^2 s^2 + l_H h^4 + l_S s^4 + l_HS h^2 s^2, leaving the light
# quartic lambda_SM(M_I) = l_H - l_HS^2/(4 l_S) (Elias-Miro et al. 2012). The vacuum with both vevs is a minimum exactly when
# 4 l_H l_S > l_HS^2, i.e. lambda_SM(M_I) > 0; every other heavy field coupling to H at tree level (cubic or quartic) only
# subtracts a further square, and the light theory with lambda_SM(M_I) < 0 has no minimum near the origin. So the potential
# requires lambda_SM(M_I) > 0, whatever its quartics: M_I below mu_0, equivalently m_h above the mass that gives
# lambda_SM(M_I) = 0. One condition, a lower bound on m_h (the Higgs row) and an upper bound on M_I, hence on the (15,2,2)
# mass M_15 = r M_I (the vacuum row: the same condition, counted once). Theory error: an unknown one-loop threshold at M_I,
# of size 1/(16 pi^2) for couplings of one, lets lambda_SM(M_I) reach -1/(16 pi^2).
def ps15_vacuum_condition(rows: List[Dict[str, Any]], work: Dict[str, Any] | None, crit: Dict[str, Any],
                          s10: Dict[str, Any], defs: Dict[str, Any], x: Dict[str, float],
                          t15h: Dict[str, Any] | None = None) -> Dict[str, Any]:
    mh, mh_err, _ = _comparison("m_h")
    delta = 1 / (16 * math.pi ** 2)
    iters, tol = int(num("crit_iterations")), num("crit_tol")
    # the condition itself, checked on random two-field potentials: the Hessian at the two-vev stationary point is positive
    # definite exactly when l_H - l_HS^2/(4 l_S) > 0, and that is the h^4 coefficient of the valley V(h, s_min(h))
    rng = _UniformStream(int(num("potential_seed")) + 11)
    agree, worst = 0, 0.0
    n_draw = int(num("t15g_draws"))
    for _ in range(n_draw):
        lh, ls, lhs = rng.uniform(0, 1), rng.uniform(0, 1), rng.uniform(-2, 2)
        mh2, ms2 = rng.uniform(0, 1), 1 + rng.uniform(0, 1)
        det = 4 * lh * ls - lhs ** 2
        leff = lh - lhs ** 2 / (4 * ls)
        h2 = (2 * ls * mh2 - lhs * ms2) / det if det else math.nan
        s2 = (2 * lh * ms2 - lhs * mh2) / det if det else math.nan

        def v_(h: float, s_: float) -> float:
            return -mh2 * h * h - ms2 * s_ * s_ + lh * h ** 4 + ls * s_ ** 4 + lhs * h * h * s_ * s_
        if h2 > 0 and s2 > 0:
            h0, s0, e_ = math.sqrt(h2), math.sqrt(s2), num("check_fd_rel_step")
            hh = (v_(h0 + e_, s0) - 2 * v_(h0, s0) + v_(h0 - e_, s0)) / e_ ** 2
            ss = (v_(h0, s0 + e_) - 2 * v_(h0, s0) + v_(h0, s0 - e_)) / e_ ** 2
            hs = (v_(h0 + e_, s0 + e_) - v_(h0 + e_, s0 - e_) - v_(h0 - e_, s0 + e_) + v_(h0 - e_, s0 - e_)) / (4 * e_ ** 2)
            agree += (hh > 0 and hh * ss - hs * hs > 0) == (leff > 0)
        else:
            agree += 1                        # no two-vev stationary point: nothing to compare
        # the valley: s^2 = (m_S^2 - l_HS h^2)/(2 l_S); V(h) = c2 h^2 + c4 h^4 + const, c4 read from two small h
        vh = [(-mh2 * h * h + lh * h ** 4 - (ms2 - lhs * h * h) ** 2 / (4 * ls)) + ms2 ** 2 / (4 * ls) for h in (1, 2)]
        c4 = (vh[1] - 4 * vh[0]) / 12
        worst = max(worst, abs(c4 - leff) / max(abs(leff), delta))
    # the Higgs-mass bound at the working point's M_I: m_h where lambda_SM(M_I) = 0 (and = -delta), and its M_t spread
    m_i = (work or rows[0])["M_I"]

    def bound(target: float, ov: Dict[str, float] | None = None, at: float | None = None) -> float:
        return _bracketed_root(lambda m_: lambda_at_scale(crit, m_, at or m_i, ov) - target, mh * 9 / 10, mh * 11 / 10,
                               tol, iters)
    b0, b_th = bound(0.0), bound(-delta)
    b_mt = sorted(bound(0.0, {"M_t": inp("M_t") + k_ * sig("M_t")}) for k_ in (-1, 1))
    sig_b = math.hypot(crit["sigma_total"], mh_err)
    # the (15,2,2) mass: the largest r with M_I(r) < mu_0, by bisection in ln r (and at the mu_0 of M_t +- 1 sigma)
    def m_i_of(lr: float) -> float:
        ch = dict(defs["PS"], step=(math.exp(lr), defs["PS+15"]["b1"], defs["PS+15"]["b2"]), sm_step=defs["PS+15"]["sm_step"])
        return solve_chain(ch, x, 2)["M_I"]

    def edge(mu0: float) -> float | None:
        if not rows or rows[0]["M_I"] >= mu0:
            return None                       # not even the (15,2,2) at M_I keeps the vacuum
        nxt = next((k_ for k_, r_ in enumerate(rows) if r_["M_I"] >= mu0), None)
        if nxt is None:
            return math.inf                   # every scanned r keeps it
        lo, hi = math.log(rows[nxt - 1]["r"]), math.log(rows[nxt]["r"])
        return math.exp(_bracketed_root(lambda lr: math.log(m_i_of(lr) / mu0), lo, hi, tol, iters))
    vac = s10["vacuum"]
    r_e = edge(vac["mu0"])
    r_band = [edge(m_) for m_ in vac["mu0_band_Mt"]]
    lam_wp = lambda_at_scale(crit, mh, m_i)
    # the same condition at the measured m_h, read as a bound on the top mass (lambda_SM(M_I) falls as M_t rises)
    mt0 = inp("M_t")

    def mt_bound(target: float, at: float | None = None) -> float:
        return _bracketed_root(lambda t_: lambda_at_scale(crit, mh, at or m_i, {"M_t": t_}) - target, mt0 * 99 / 100,
                               mt0 * 101 / 100, tol, iters)
    mt_max, mt_max_th = mt_bound(0.0), mt_bound(-delta)
    # the GUT-scale thresholds (Part T7) move M_I, and with it both bounds: their values at the band's two ends
    thr_mi = s10.get("thresholds", {}).get("PS+15", {}).get("M_I")
    thr = ({"M_I": list(thr_mi), "m_h_bound": [bound(0.0, None, m_) for m_ in thr_mi],
            "M_t_max": [mt_bound(0.0, m_) for m_ in thr_mi]} if thr_mi else None)
    # the same at the potential's M_I quantiles (Part T15h): 1/6, 1/2, 5/6 of the viable potentials
    pot_mi = t15h["M_I_quantiles"] if t15h and t15h.get("viable") else None
    pot = ({"M_I": list(pot_mi), "m_h_bound": [bound(0.0, None, m_) for m_ in pot_mi],
            "M_t_max": [mt_bound(0.0, m_) for m_ in pot_mi]} if pot_mi else None)
    if pot:
        # the bound over the potential's spectrum: its median, with half the 1/6-5/6 width added to the Higgs-side error
        half = (pot["m_h_bound"][2] - pot["m_h_bound"][0]) / 2
        pot["sigma"] = math.hypot(sig_b, half)
        pot["pull"] = (mh - pot["m_h_bound"][1]) / pot["sigma"]
        pot["pull_theory"] = (mh - bound(-delta, None, pot_mi[1])) / pot["sigma"]
    return {"potential": pot,"M_t_max": mt_max, "M_t_max_theory": mt_max_th, "M_t": mt0, "M_t_sigma": sig("M_t"), "thresholds": thr,
            "M_t_pull": (mt_max - mt0) / sig("M_t"),
            "delta": delta, "draws": n_draw, "hessian_agree": agree, "valley_dev": worst, "M_I": m_i,
            "lambda_SM_at_MI": lam_wp, "m_h_bound": b0, "m_h_bound_theory": b_th, "m_h_bound_Mt": b_mt,
            "sigma": sig_b, "pull": (mh - b0) / sig_b, "pull_theory": (mh - b_th) / sig_b,
            "r_edge": r_e, "r_edge_Mt": r_band, "mu0": vac["mu0"], "mu0_band": vac["mu0_band_Mt"],
            "window": [r_["r"] for r_ in rows if r_["neutrino_ok"] and r_["proton_ok"] and r_["stabilizable"]]}


def so10_ps15_scan(s10: Dict[str, Any], s10y: Dict[str, Any], flav: Dict[str, Any], scp: Dict[str, Any],
                   planck: Dict[str, float], bau: Dict[str, Any], pdk: Dict[str, Any],
                   crit: Dict[str, Any] | None = None) -> Dict[str, Any] | None:
    """T15b. The (15,2,2) mass M_15 = r M_I, scanned from M_I to M_GUT (two-loop running with a step at M_15). Rising r
    moves the chain back toward minimal Pati-Salam (higher M_I, so a higher v_R = M_I/g_R), but weakens the mixing:
    with the light doublet tuned, the 126 share is f = delta^2/(delta^2 + M_15^4), delta = lambda v_R^2 from one quartic
    (Clebsches of order one). Each neutrino fit of T15 needs v_R >= its floor (a perturbative Y126,3) and, at the chain's
    v_R, one share f; that f needs lambda = sqrt(f/(1 - f)) (M_15/v_R)^2. A point works if some fit has both, with
    |lambda| <= potential_lambda_max. The fits are T15's, at its M_I (the masses run slowly: not redone per point)."""
    sr = s10y.get("PS+15")
    if not sr or "PS+15" not in s10["chains"]:
        return None
    pts = [p_ for t_ in (sr["type1"], sr["type12"]) if t_.get("fits_found") for p_ in t_["fit_points"]]
    x = _float_inputs()
    defs = so10_chains()
    a_l = proton_long_distance(flav["runner"], x)
    k_ = flav["runner"].v / math.sqrt(2)
    lam_max = num("potential_lambda_max")
    maf, m_p = scp["axion"]["ma_fa_MeV2"], planck["E_P_GeV"]
    g_s0 = float(bau["leptogenesis"]["g_s_today"])
    th_post = float(LITERATURE["axion_misalignment"]["value"]["theta_post"])
    m1_nat = bau["leptogenesis"]["M1_min_natural"][0]
    mu0 = s10["vacuum"]["mu0"]
    mix = ps_doublet_mixing(int(num("potential_seed")) + 5)
    c_mix = mix["clebsch"]
    rows = []
    k = 0
    while True:
        r = 10 ** (k / num("t15_steps_per_decade"))
        ch = dict(defs["PS"], step=(r, defs["PS+15"]["b1"], defs["PS+15"]["b2"]), sm_step=defs["PS+15"]["sm_step"])
        q = solve_chain(ch, x, 2)
        if not q["consistent"] or r * q["M_I"] >= q["M_GUT"]:
            break
        g_r = math.sqrt(4 * math.pi / q["inv_alpha_MI"][2])
        v_r = q["M_I"] / g_r
        m15 = r * q["M_I"]
        best = None
        for p_ in pts:
            floor = p_["M_R_over_M_I"] * sr["M_I"] / (2 * math.sqrt(4 * math.pi))
            f_need = (v_r / (4 * k_ * p_["M_R_per_dm"])) ** 2 * (1 + p_["r126"] ** 2)
            if v_r < floor or f_need >= 1:
                continue
            lam = math.sqrt(f_need / (1 - f_need)) * (m15 / v_r) ** 2 / c_mix   # delta = c lambda v_R^2 (T15c)
            if best is None or lam < best["lambda"]:
                best = {"lambda": lam, "f": f_need, "floor": floor}
        tau = proton_lifetime(x, q["M_GUT"], q["alpha_GUT"], None, a_l, ch, q)
        ax = axion_relic(q["M_I"], th_post ** 2, maf, m_p, g_s0, x)
        rows.append({"r": r, "M_15": m15, "M_I": q["M_I"], "M_GUT": q["M_GUT"], "alpha_GUT": q["alpha_GUT"], "v_R": v_r,
                     "inv_alpha_MI": q["inv_alpha_MI"],
                     "tau_p_years": tau, "proton_ok": tau > pdk["limit_e_pi0"], "Omega_a_h2": ax["Omega_h2"],
                     "stabilizable": q["M_I"] < mu0, "leptogenesis_ok": m_r_ceiling(q) >= m1_nat,
                     "neutrino": best, "neutrino_ok": bool(best) and best["lambda"] <= lam_max})
        k += 1
    window = [r_ for r_ in rows if r_["neutrino_ok"] and r_["proton_ok"]]
    # the looser criterion: perturbativity of the quartic alone, |lambda| <= 4 pi (reported, not the verdict)
    window_4pi = [r_ for r_ in rows if r_["neutrino"] and r_["neutrino"]["lambda"] <= 4 * math.pi and r_["proton_ok"]]
    # the working point every later stage reads for this chain: the window's most natural mixing (smallest lambda)
    work = min(window, key=lambda r_: r_["neutrino"]["lambda"]) if window else None
    tau_edge = abs(rows[0]["tau_p_years"] / s10["chains"]["PS+15"]["loop2"]["tau_p_years"] - 1) if rows else None
    # T15c: what the working point costs in tunings (each a cancellation to this size, assumed as for the doublet)
    wk_ = min(window, key=lambda r_: r_["neutrino"]["lambda"]) if window else None
    m_eta = so10_chains()["PS+15"]["sm_step"][0]
    v_h = flav["runner"].v
    tuning = ({"doublet": (v_h / wk_["M_GUT"]) ** 2, "(15,2,2)": (wk_["M_15"] / wk_["M_GUT"]) ** 2,
               "inert doublet": (m_eta / wk_["M_I"]) ** 2} if wk_ else None)
    t15d = ps15_t15d(wk_, flav, s10, scp, pdk, defs, x, a_l, lam_max) if wk_ else None
    t15i = ps15_inert_quartics(wk_, defs, x, flav, lam_max, _comparison("m_h")[0])
    t15h = ps15_gut_thresholds(s10, defs, x, a_l, pdk, m1_nat, crit,
                               {"pts": pts, "M_I_fit": sr["M_I"], "k": k_, "c_mix": c_mix, "lam_max": lam_max})
    t15g = ps15_vacuum_condition(rows, wk_, crit, s10, defs, x, t15h) if crit and rows else None
    return {"rows": rows, "window": window, "window_4pi": window_4pi, "lambda_max": lam_max, "fits": len(pts),
            "t15d": t15d, "t15g": t15g, "t15h": t15h, "t15i": t15i,
            "tau_edge_check": tau_edge, "mixing": mix, "eta": inert_doublet_symmetries(), "tuning": tuning,
            "working_point": work,
            "M_I_fit": sr["M_I"],
            "edge_check": abs(rows[0]["M_I"] / s10["chains"]["PS+15"]["loop2"]["M_I"] - 1) if rows else None}


def own_chain_v_r(sr: Dict[str, Any], flav: Dict[str, Any]) -> Dict[str, Any] | None:
    """Part Y4's v_R test for a chain with its own fits (T15) and no computed potential. With M_R = Y126 v_R and the
    fit's Y126 = (M_d - M_e)/(4 d), each fit needs v_R(f) = 4 k sqrt(f/(1 + |b/d|^2)) M_R,3/s_3(M_d - M_e), f the light
    Higgs's 126 share. Two numbers per fit: the floor any f allows (a perturbative Y126,3: v_R >= M_R,3/(2 sqrt(4 pi)))
    and the largest f for which v_R(f) is the chain's own v_R = M_I/g_R (above it the fit needs a higher v_R)."""
    fits = [t_ for t_ in (sr["type1"], sr["type12"]) if t_.get("fits_found")]
    if not fits:
        return None
    k_ = flav["runner"].v / math.sqrt(2)
    v_chain = sr["M_I"] / sr["g_R"]
    pts = [p_ for t_ in fits for p_ in t_["fit_points"]]
    floor = [p_["M_R_over_M_I"] * sr["M_I"] / (2 * math.sqrt(4 * math.pi)) for p_ in pts]
    f_max = [(v_chain / (4 * k_ * p_["M_R_per_dm"])) ** 2 * (1 + p_["r126"] ** 2) for p_ in pts]
    return {"v_R_chain": v_chain, "floor": min(floor), "floor_ratio": min(floor) / v_chain,
            "f_max_range": (min(f_max), max(f_max)), "fits": len(pts)}


def higgs_component_ratios(u: Sequence[Any]) -> Dict[str, float]:
    """|a/c| = |1 - c1|/|c2| and |b/d| = |3 + c1|/|c2| at a sum-rule point u = (ln|c1|, arg c1, ln|c2|, arg c2, ...):
    the up- over down-type 10 and 126 components of the light Higgs, which the fit fixes."""
    c1, c2 = cmath.rect(math.exp(u[0]), u[1]), cmath.rect(math.exp(u[2]), u[3])
    return {"r10": abs(1 - c1) / abs(c2), "r126": abs(3 + c1) / abs(c2)}


def so10_sum_rule(flav: Dict[str, Any], mu: float, m_i: float, ms: Dict[str, List[float]] | None = None,
                  v_ckm: List[List[complex]] | None = None, g_r: float = 1) -> Dict[str, Any]:
    """The sum rule and the neutrino fits at mu, with the masses and quark mixing there (ms, v_ckm; by default
    the SM-run masses and the measured CKM matrix)."""
    ms = ms or masses_at_scale(flav, mu)
    # Y2: the general sum rule on the three charged-lepton masses (seeded multi-start compass search)
    x = _float_inputs()
    v_ckm = v_ckm or ckm_from_wolfenstein(x)
    tol_m = num("yukawa_fit_mass_rel")

    def matrices(u: List[float]) -> Tuple[List[List[complex]], List[List[complex]]]:
        # u = (ln|c1|, arg c1, ln|c2|, arg c2, a, b, psi_1, psi_2): relative steps for couplings of any size.
        # With M_u real diagonal the up-quark phases Psi are physical: M_d = Psi V X D_d X V^T Psi.
        # A mass dictionary as the last entry of u replaces the central quark masses (Y3, Y4).
        # The neutrino fits (Y3, Y4) add u[8], the third up-quark phase: an overall phase of M_d against the real
        # M_u, absorbed by c1 in M_e but not in M_d - M_e (Y2 has no use for it).
        m_ = u[-1] if isinstance(u[-1], dict) else ms
        c1, c2 = cmath.rect(math.exp(u[0]), u[1]), cmath.rect(math.exp(u[2]), u[3])
        ph = (cmath.exp(1j * 2 * u[4]), cmath.exp(1j * 2 * u[5]), 1)
        psi = (cmath.exp(1j * u[6]), cmath.exp(1j * u[7]), cmath.exp(1j * u[8]) if isinstance(u[-1], dict) else 1)
        dd = [m_["d"][k] * ph[k] for k in range(3)]
        md = [[psi[i] * psi[j] * sum(v_ckm[i][k] * dd[k] * v_ckm[j][k] for k in range(3)) for j in range(3)]
              for i in range(3)]
        me = [[c1 * md[i][j] + (c2 * m_["u"][i] if i == j else 0) for j in range(3)] for i in range(3)]
        return md, me

    def lepton_masses(u: List[float]) -> List[float]:
        return [math.sqrt(max(e_, 0)) for e_ in _herm3_eigvals(_mm_dag(matrices(u)[1]))]

    def chi2_masses(u: List[float]) -> float:
        return sum(((a_ / b_ - 1) / tol_m) ** 2 for a_, b_ in zip(lepton_masses(u), ms["e"]))

    # the type-II neutrinos: M_nu proportional to M_d - M_e; PMNS from the left eigenvectors
    p_no = nu_params(x, "NO")
    nu_data = {"s12sq": (p_no["s12sq"], sig("nu_s12sq")), "s13sq": (p_no["s13sq"], sig("nu_s13sq_NO")),
               "s23sq": (p_no["s23sq"], sig("nu_s23sq_NO"))}
    r_meas = p_no["dm21"] / p_no["dm3l"]
    r_sig = r_meas * math.hypot(sig("nu_dm21") / p_no["dm21"], sig("nu_dm3l_NO") / p_no["dm3l"])

    def neutrino_matrix(u: List[float], kind: str) -> Tuple[List[List[complex]], List[List[complex]], float | None]:
        """(M_nu up to its scale, M_e, the coefficient of the type-I matrix K in it, or None). Type II: M_nu ~
        M_d - M_e. Type I: M_D = M_u + r (M_d - M_e) with r = (3 + c1)/c2 fixed by the sum rule (no new unknown),
        M_R ~ M_d - M_e, so M_nu ~ K = M_D (M_d - M_e)^-1 M_D. Types I + II: only the direction of M_nu matters, so
        M_nu ~ cos(theta) K/s(K) + sin(theta) e^(i phi) (M_d - M_e)/s(M_d - M_e) with theta = u[9], phi = u[10]
        (s: largest singular value). Both pure limits are ordinary points (theta = 0, pi/2); in a ratio w they
        would be endless flat valleys (w -> 0, w -> infinity) that a local search runs into and never leaves."""
        md, me = matrices(u)
        dm = [[md[i][j] - me[i][j] for j in range(3)] for i in range(3)]
        if kind == "II":
            return dm, me, None
        c1, c2 = cmath.rect(math.exp(u[0]), u[1]), cmath.rect(math.exp(u[2]), u[3])
        r_ = (3 + c1) / c2
        mu_ = u[-1]["u"] if isinstance(u[-1], dict) else ms["u"]
        m_d = [[(mu_[i] if i == j else 0) + r_ * dm[i][j] for j in range(3)] for i in range(3)]
        kk = _cmat_mul(_cmat_mul(m_d, _cmat_inv3(dm)), m_d)
        if kind == "I":
            return kk, me, 1.0
        a_ = math.cos(u[9]) / _sing_max(kk)
        b_ = cmath.rect(math.sin(u[9]), u[10]) / _sing_max(dm)
        return [[a_ * kk[i][j] + b_ * dm[i][j] for j in range(3)] for i in range(3)], me, a_

    def neutrinos(u: List[float], kind: str = "II") -> Dict[str, Any]:
        mn, me, _ = neutrino_matrix(u, kind)
        he, hn = _mm_dag(me), _mm_dag(mn)
        ee, en = _herm3_eigvals(he), _herm3_eigvals(hn)
        ue = [_herm3_eigvec(he, e_) for e_ in ee]
        un = [_herm3_eigvec(hn, e_) for e_ in en]
        pm = [[sum(ue[i][k].conjugate() * un[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
        ang = pmns_angles(pm)
        ratio = (en[1] - en[0]) / (en[2] - en[0]) if en[2] > en[0] else math.inf
        return {"angles": ang, "ratio": ratio, "m_nu_rel": [math.sqrt(max(e_, 0) / en[2]) for e_ in en]}

    def compass(u: List[float], step: float, chi2: Callable[[List[float]], float] = chi2_masses) -> Tuple[List[float], float]:
        """Compass search with a hard evaluation budget."""
        best_c, steps, n_ev = chi2(u), [step] * len(u), 0
        while max(steps) > num("yukawa_fit_min_step") and n_ev < int(num("yukawa_fit_evals")):
            moved = False
            for d_ in range(len(u)):
                for sgn in (1, -1):
                    y_ = list(u)
                    y_[d_] += sgn * steps[d_]
                    c_ = chi2(y_)
                    n_ev += 1
                    if c_ < best_c:
                        best_c, u, moved = c_, y_, True
                        break
                if moved:
                    break
            if not moved:
                steps = [s_ / 2 for s_ in steps]
        return u, best_c
    rng = _UniformStream(int(num("potential_seed")) + 1)
    starts0: List[List[float]] = []
    for k_ in range(int(num("yukawa_fit_starts"))):
        if k_ % 2:
            # generic start
            u0 = [math.log(10) * rng.uniform(-1, 3 / 2), rng.uniform(0, 2 * math.pi), math.log(10) * rng.uniform(-6, 0),
                  rng.uniform(0, 2 * math.pi), rng.uniform(0, math.pi), rng.uniform(0, math.pi),
                  rng.uniform(0, 2 * math.pi), rng.uniform(0, 2 * math.pi)]
        else:
            # structured start: |c1| of a Georgi-Jarlskog size for the muon, and c2 m_t cancelling the excess of
            # c1 m_b in the 33 entry (arg c2 opposite to arg c1)
            c1m = rng.uniform(1, 8) * ms["e"][1] / ms["d"][1] / 3
            a1 = rng.uniform(0, 2 * math.pi)
            c2m = abs(c1m * ms["d"][2] - ms["e"][2]) / ms["u"][2] * rng.uniform(1 / 2, 2)
            u0 = [math.log(c1m), a1, math.log(c2m), a1 + math.pi + rng.uniform(-1 / 2, 1 / 2),
                  rng.uniform(0, math.pi), rng.uniform(0, math.pi), rng.uniform(0, 2 * math.pi), rng.uniform(0, 2 * math.pi)]
        starts0.append(u0)
    found = [(c, u) for u, c in _parallel_map(lambda k_: compass(starts0[k_], 1 / 2), len(starts0))]
    # iterated local search: kick the best points (every coordinate by up to one unit) and re-minimize
    found.sort(key=lambda t: t[0])
    best = found[0]
    for c0, u0 in found[:int(num("yukawa_fit_polish"))]:
        cur = (c0, u0)
        for _ in range(int(num("yukawa_fit_kicks"))):
            u, c = compass([v_ + rng.uniform(-1, 1) for v_ in cur[1]], 1 / 4)
            if c < cur[0]:
                cur = (c, u)
        if cur[0] < best[0]:
            best = cur
    fit_m = lepton_masses(best[1])

    # 5b: with a real 10 its bidoublet is self-conjugate, the up and down vevs of its doublet are complex conjugates,
    # so |a| = |c|: |c2| = |1 - c1| (higgs_component_ratios). The same search with that imposed (one unknown fewer).
    def full_r10(w: List[float]) -> List[float]:
        c1 = cmath.rect(math.exp(w[0]), w[1])
        return [w[0], w[1], math.log(max(abs(1 - c1), math.ulp(1.0)))] + list(w[2:])

    def chi2_r10(w: List[float]) -> float:
        return chi2_masses(full_r10(w))
    found10 = [(c, u) for u, c in _parallel_map(lambda k_: compass(starts0[k_][:2] + starts0[k_][3:], 1 / 2, chi2_r10),
                                                 len(starts0))]
    found10.sort(key=lambda t: t[0])
    best10 = found10[0]
    for c0, u0 in found10[:int(num("yukawa_fit_polish"))]:
        cur = (c0, u0)
        for _ in range(int(num("yukawa_fit_kicks"))):
            u, c = compass([v_ + rng.uniform(-1, 1) for v_ in cur[1]], 1 / 4, chi2_r10)
            if c < cur[0]:
                cur = (c, u)
        if cur[0] < best10[0]:
            best10 = cur
    real10 = {"chi2_min": best10[0], "masses": lepton_masses(full_r10(best10[1])), "unknowns": 7}
    out = {"scale": mu, "masses": ms, "chi2_min": best[0], "starts": int(num("yukawa_fit_starts")), "real_10": real10,
           "mass_tolerance": tol_m, "best_masses": fit_m,
           "worst_rel_miss": max(abs(a_ / b_ - 1) for a_, b_ in zip(fit_m, ms["e"])),
           "reaches": best[0] < 1}
    # Y3, Y4. add the neutrinos. 7 data (3 lepton masses, 3 angles, the ratio of the mass splittings) and the six
    # quark masses, each floated within its error (input error and the running floor): 13 data. Unknowns: the 8
    # above plus the six quark masses; types I + II add w (2 more). Levenberg-Marquardt from the best charged-lepton
    # points and from fresh seeded starts (half structured, half generic, as in Y2).
    seeds = [best[1]] + [f_[1] for f_ in found[:int(num("yukawa_nu_seeds"))]]
    m3l = math.sqrt(p_no["dm3l"])                      # sqrt(Delta m^2_31), eV
    floor = num("yukawa_ratio_theory_rel")
    q_rel = {"u": [math.hypot(sig(n_) / inp(n_), floor) for n_ in ("m_u", "m_c", "M_t")],
             "d": [math.hypot(sig(n_) / inp(n_), floor) for n_ in ("m_d", "m_s", "m_b")]}

    def split(u: List[float], kind: str) -> Tuple[List[float], Dict[str, List[float]]]:
        n_ = 11 if kind == "I+II" else 9
        pull = u[n_:]
        m_ = {"u": [ms["u"][i] * math.exp(q_rel["u"][i] * pull[i]) for i in range(3)],
              "d": [ms["d"][i] * math.exp(q_rel["d"][i] * pull[3 + i]) for i in range(3)], "e": ms["e"]}
        return u[:n_] + [m_], m_

    def residuals(u: List[float], kind: str) -> List[float]:
        core, m_ = split(u, kind)
        n_ = neutrinos(core, kind)
        res = [(a_ / b_ - 1) / tol_m for a_, b_ in zip(lepton_masses(core), ms["e"])]
        res += [(n_["angles"][k] - v_) / s_ for k, (v_, s_) in nu_data.items()]
        return res + [(n_["ratio"] - r_meas) / r_sig] + list(u[len(core) - 1:])

    def seesaw_scales(core: List[float], kind: str) -> Dict[str, Any] | None:
        """Type-I scales at a point: M_nu = lambda (a K + ...), |lambda| = m_3/s_max(M_nu matrix), and M_R =
        (M_d - M_e)/(lambda a), so M_R,i = s_i(M_d - M_e) s_max/(m_3 |a|), whatever the 126's vevs are."""
        if kind == "II":
            return None
        mn, _, a_ = neutrino_matrix(core, kind)
        md, me = matrices(core)
        dm = [[md[i][j] - me[i][j] for j in range(3)] for i in range(3)]
        rho2 = neutrinos(core, kind)["m_nu_rel"][0] ** 2
        lam = m3l / math.sqrt(1 - rho2) * 10 ** -9 / _sing_max(mn) * abs(a_)
        m_r = [math.sqrt(max(e_, 0)) / lam for e_ in _herm3_eigvals(_mm_dag(dm))]
        return {"M_R_GeV": m_r, "M_R_over_M_I": m_r[2] / m_i, "M_1_GeV": m_r[0], "M_R_per_dm": 1 / lam}

    def start(kind: str, k_: int) -> List[float]:
        if k_ < len(seeds):
            u0 = list(seeds[k_])
        elif k_ % int(num("yukawa_nu_generic_every")) == 0:
            u0 = [math.log(10) * rng.uniform(-1, 3 / 2), rng.uniform(0, 2 * math.pi), math.log(10) * rng.uniform(-6, 0),
                  rng.uniform(0, 2 * math.pi), rng.uniform(0, math.pi), rng.uniform(0, math.pi),
                  rng.uniform(0, 2 * math.pi), rng.uniform(0, 2 * math.pi)]
        else:
            c1m = rng.uniform(1, 8) * ms["e"][1] / ms["d"][1] / 3
            a1 = rng.uniform(0, 2 * math.pi)
            c2m = abs(c1m * ms["d"][2] - ms["e"][2]) / ms["u"][2] * rng.uniform(1 / 2, 2)
            u0 = [math.log(c1m), a1, math.log(c2m), a1 + math.pi + rng.uniform(-1 / 2, 1 / 2),
                  rng.uniform(0, math.pi), rng.uniform(0, math.pi), rng.uniform(0, 2 * math.pi), rng.uniform(0, 2 * math.pi)]
        u0 = u0 + [rng.uniform(0, 2 * math.pi)]                   # the third up-quark phase
        if kind == "I+II":
            u0 += [rng.uniform(0, math.pi), rng.uniform(0, 2 * math.pi)]   # theta, phi: uniform on the projective circle
        return u0 + [0] * 6

    tops: Dict[str, List[Tuple[float, List[float]]]] = {}

    def fit_neutrinos(kind: str, extra: Sequence[List[float]] = ()) -> Dict[str, Any]:
        n_starts = len(seeds) + int(num("yukawa_nu_starts"))
        lm_iters, cut = int(num("yukawa_lm_iters")), num("survival_sigma") ** 2
        starts = [start(kind, k_) for k_ in range(n_starts)] + [list(e_) for e_ in extra]

        def one(k_: int) -> Tuple[float, List[float]]:
            u, c = _levenberg_marquardt(lambda y_: residuals(y_, kind), starts[k_], lm_iters)
            return c, u
        ranked = _parallel_map(one, len(starts))
        fit_us = [u for c, u in ranked if c < cut]
        # iterated local search: kick the best points (every unknown by up to yukawa_nu_kick, in log-magnitudes,
        # phases and quark pulls) and re-minimize; a kick is kept if it lowers chi^2. Each refined point has its
        # own deterministic stream, so the result does not depend on how the work is shared out.
        ranked.sort(key=lambda t_: t_[0])
        n_pol = min(int(num("yukawa_nu_polish")), len(ranked))
        base_seed = rng.s

        def polish(j_: int) -> Tuple[Tuple[float, List[float]], List[List[float]]]:
            r_ = _UniformStream(base_seed + j_ + 1)
            cur, hits = ranked[j_], []
            kick = num("yukawa_nu_kick")
            for _ in range(int(num("yukawa_nu_kicks"))):
                u, c = _levenberg_marquardt(lambda y_: residuals(y_, kind),
                                            [v_ + r_.uniform(-kick, kick) for v_ in cur[1]], lm_iters)
                if c < cut:
                    hits.append(u)
                if c < cur[0]:
                    cur = (c, u)
            return cur, hits
        for j_, (cur, hits) in enumerate(_parallel_map(polish, n_pol)):
            ranked[j_] = cur
            fit_us += hits
        best_ = min(ranked, key=lambda t_: t_[0])
        fits = [(neutrinos(split(u, kind)[0], kind), seesaw_scales(split(u, kind)[0], kind)) for u in fit_us]
        # the light Higgs's components the sum rule fixes: M_u = (a/c) A + (b/d) B with A = c Y10, B = d Y126, so
        # a/c = (1 - c1)/c2 and b/d = (-3 - c1)/c2 (5b: a real 10 has |a/c| = 1; a complex 10 frees it)
        ratios_ = [higgs_component_ratios(split(u, kind)[0]) for u in fit_us]
        tops[kind] = sorted(ranked, key=lambda t_: t_[0])[:int(num("yukawa_cross_seeds"))]
        core = split(best_[1], kind)[0]
        nb, res = neutrinos(core, kind), residuals(best_[1], kind)
        rec = {"chi2_min": best_[0], "starts": len(starts), "seeds": len(seeds), "data_points": 7 + 6, "unknowns": len(best_[1]),
               "angles": {k: nb["angles"][k] for k in nu_data}, "ratio": nb["ratio"], "ratio_meas": r_meas,
               "lepton_masses": lepton_masses(core), "quark_pulls": res[7:],
               "n_sigma_worst": max(abs(v_) for v_ in res[3:7]), "fits_found": len(fits),
               "delta_deg_range": ((min(math.degrees(f_["angles"]["delta"]) % 360 for f_, _ in fits),
                                    max(math.degrees(f_["angles"]["delta"]) % 360 for f_, _ in fits)) if fits else None),
               "scales": seesaw_scales(core, kind),
               # first-generation entries at the best point (the basis where M_u is real diagonal): proton decay through
               # the colour triplets needs them
               "higgs_ratios": higgs_component_ratios(core),
               "first_gen": {"u": core[-1]["u"][0], "d": abs(matrices(core)[0][0][0]), "e": abs(matrices(core)[1][0][0]),
                             "d_minus_e": abs(matrices(core)[0][0][0] - matrices(core)[1][0][0]),
                             "3d_plus_e": abs(3 * matrices(core)[0][0][0] + matrices(core)[1][0][0])}}
        if fits:
            # delta is never fitted: each fit predicts it. Pull on the circle against the measured value (NuFIT's
            # distribution is far from Gaussian, so this is only indicative)
            d0, ds = inp("nu_delta_NO"), sig("nu_delta_NO")
            pulls = [abs((math.degrees(f_["angles"]["delta"]) - d0 + 180) % 360 - 180) / ds for f_, _ in fits]
            rec["delta_pull_range"] = (min(pulls), max(pulls))
        if fits and kind != "II":
            rec["M_R_over_M_I_range"] = (min(s_["M_R_over_M_I"] for _, s_ in fits), max(s_["M_R_over_M_I"] for _, s_ in fits))
            rec["M_1_range_GeV"] = (min(s_["M_1_GeV"] for _, s_ in fits), max(s_["M_1_GeV"] for _, s_ in fits))
            rec["M_R_per_dm_range"] = (min(s_["M_R_per_dm"] for _, s_ in fits), max(s_["M_R_per_dm"] for _, s_ in fits))
            rec["fit_points"] = [{"r10": r_["r10"], "r126": r_["r126"], "M_R_per_dm": s_["M_R_per_dm"],
                                  "M_R_over_M_I": s_["M_R_over_M_I"]} for (_, s_), r_ in zip(fits, ratios_)]
            rec["r10_range"] = (min(r_["r10"] for r_ in ratios_), max(r_["r10"] for r_ in ratios_))
            rec["r126_range"] = (min(r_["r126"] for r_ in ratios_), max(r_["r126"] for r_ in ratios_))
        rec["reaches"] = bool(fits)
        return rec
    out["type2"] = fit_neutrinos("II")
    # the reason, in one number: large theta_23 from M_d - M_e needs b and tau to converge (m_b ~ m_tau)
    out["type2"]["b_tau_mismatch"] = (ms["d"][2] - ms["e"][2]) / ms["d"][2]
    # Y4. type I (M_D fixed by the same c1, c2: no new unknown) and types I + II (one complex ratio more)
    out["type1"] = fit_neutrinos("I")
    # types I + II also start from the best type-I points (type II small) and type-II points (type I small)
    w_dec = num("yukawa_w_decades")
    cross = []
    for kind_, sg in (("I", -1), ("II", 1)):
        for _, u_ in tops[kind_]:
            cross.append(u_[:9] + [math.atan(10 ** (sg * w_dec)), rng.uniform(0, 2 * math.pi)] + u_[9:])
    out["type12"] = fit_neutrinos("I+II", cross)
    # perturbativity of the Delta_R coupling f: the chain's M_I is the W_R mass, M_WR = g_R v_R for the triplet's neutral
    # vev v_R (M_W^2 = g^2 |<phi>|^2 (T(T+1) - T3^2) with T = 1, T3 = -1), and f nu nu delta0 gives M_N = 2 f v_R; with
    # f <= sqrt(4 pi) the heaviest right-handed neutrino is at most 2 sqrt(4 pi) M_I / g_R(M_I)
    out["M_I"] = m_i
    out["g_R"] = g_r
    out["M_R_max_over_M_I"] = 2 * math.sqrt(4 * math.pi) / g_r
    for k_ in ("type1", "type12"):
        sc_ = out[k_]["scales"]
        out[k_]["scale_consistent"] = sc_["M_R_over_M_I"] <= out["M_R_max_over_M_I"]
    return out


def so10_dirac_identity(seed: int) -> float:
    """The algebra behind Y2 and Y4, checked at a random point: with M_u = a Y10 + b Y126, M_d = c Y10 + d Y126,
    M_e = c Y10 - 3 d Y126, M_D = a Y10 - 3 b Y126 (Y10, Y126 complex symmetric), the coefficients
    c1 = -(3a/c + b/d)/(a/c - b/d), c2 = 4/(a/c - b/d) give M_e = c1 M_d + c2 M_u and
    M_D = M_u + (3 + c1)/c2 (M_d - M_e) exactly. Returns the largest relative deviation."""
    rng = _UniformStream(seed)

    def cx() -> complex:
        return complex(rng.uniform(-1, 1), rng.uniform(-1, 1))
    y10, y126 = ([[complex(0)] * 3 for _ in range(3)] for _ in range(2))
    for y_ in (y10, y126):
        for i in range(3):
            for j in range(i, 3):
                y_[i][j] = y_[j][i] = cx()
    a, b, c, d = cx(), cx(), cx(), cx()
    mu = [[a * y10[i][j] + b * y126[i][j] for j in range(3)] for i in range(3)]
    md = [[c * y10[i][j] + d * y126[i][j] for j in range(3)] for i in range(3)]
    me = [[c * y10[i][j] - 3 * d * y126[i][j] for j in range(3)] for i in range(3)]
    mdir = [[a * y10[i][j] - 3 * b * y126[i][j] for j in range(3)] for i in range(3)]
    den = a / c - b / d
    c1, c2 = -(3 * a / c + b / d) / den, 4 / den
    dev = 0.0
    for i in range(3):
        for j in range(3):
            dev = max(dev, abs(me[i][j] - c1 * md[i][j] - c2 * mu[i][j]) / abs(me[i][j]),
                      abs(mdir[i][j] - mu[i][j] - (3 + c1) / c2 * (md[i][j] - me[i][j])) / abs(mdir[i][j]))
    return dev


def _parallel_map(fn: Callable[[int], Any], n: int) -> List[Any]:
    """[fn(0), ..., fn(n - 1)], on every core where the platform can fork (each forked worker inherits fn and
    sends back its share of the results; nothing but the results is pickled), else in turn. The order of the
    results never depends on the platform or the number of cores."""
    try:
        import multiprocessing
        ctx = multiprocessing.get_context("fork")
        n_proc = min(multiprocessing.cpu_count(), n)
        if n_proc < 2:
            raise ValueError("one core")
        jobs = []
        for w_ in range(n_proc):
            rd, wr = ctx.Pipe(duplex=False)

            def work(w_: int = w_, wr: Any = wr) -> None:
                wr.send([(i, fn(i)) for i in range(w_, n, n_proc)])
                wr.close()
            p_ = ctx.Process(target=work)
            p_.start()
            wr.close()
            jobs.append((p_, rd))
        out: List[Any] = [None] * n
        for p_, rd in jobs:
            for i, r_ in rd.recv():
                out[i] = r_
            p_.join()
        return out
    except (ValueError, OSError, ImportError, EOFError):
        return [fn(i) for i in range(n)]


def _levenberg_marquardt(resid: Callable[[List[float]], List[float]], u: List[float], iters: int) -> Tuple[List[float], float]:
    """Least squares: minimizes sum(resid^2) from u. Forward-difference Jacobian, Marquardt's diagonal damping;
    a point where the residuals cannot be evaluated (or |log coupling| beyond yukawa_lm_log_max) is a rejected step."""
    def cost(y_: List[float]) -> Tuple[float, List[float]]:
        try:
            if max(abs(y_[0]), abs(y_[2])) > num("yukawa_lm_log_max"):
                return math.inf, []
            r_ = resid(y_)
            c_ = sum(v_ * v_ for v_ in r_)
            return (c_, r_) if math.isfinite(c_) else (math.inf, [])
        except (ZeroDivisionError, ValueError, OverflowError, TypeError):   # TypeError: a NaN eigenvector
            return math.inf, []
    c, r = cost(u)
    if not math.isfinite(c):
        return u, c
    mu, h, n = num("yukawa_lm_mu0"), num("yukawa_lm_step"), len(u)
    for _ in range(iters):
        jac = []
        for d_ in range(n):
            y_ = list(u)
            y_[d_] += h
            cy, ry = cost(y_)
            if not math.isfinite(cy):
                return u, c
            jac.append([(a_ - b_) / h for a_, b_ in zip(ry, r)])
        jtj = [[sum(p_ * q_ for p_, q_ in zip(jac[i], jac[j])) for j in range(n)] for i in range(n)]
        g = [sum(p_ * q_ for p_, q_ in zip(jac[i], r)) for i in range(n)]
        while True:
            a_ = [[jtj[i][j] + (mu * max(jtj[i][i], num("yukawa_lm_diag_floor")) if i == j else 0) for j in range(n)]
                  for i in range(n)]
            step = _solve_linear(a_, [-v_ for v_ in g])
            y_ = [p_ + q_ for p_, q_ in zip(u, step)] if step else u
            cy, ry = cost(y_) if step else (math.inf, [])
            if cy < c:
                u, r, c, mu = y_, ry, cy, mu / 3
                break
            mu *= 4
            if mu > num("yukawa_lm_mu_max"):
                return u, c
        if c < num("yukawa_lm_chi2_stop"):
            break
    return u, c


def _solve_linear(a: List[List[float]], b: List[float]) -> List[float] | None:
    """Gaussian elimination with partial pivoting; None if singular."""
    n = len(b)
    m = [row[:] + [b[i]] for i, row in enumerate(a)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r_: abs(m[r_][c]))
        if m[piv][c] == 0:
            return None
        m[c], m[piv] = m[piv], m[c]
        for r_ in range(c + 1, n):
            f_ = m[r_][c] / m[c][c]
            for k in range(c, n + 1):
                m[r_][k] -= f_ * m[c][k]
    x_ = [0.0] * n
    for r_ in reversed(range(n)):
        x_[r_] = (m[r_][n] - sum(m[r_][k] * x_[k] for k in range(r_ + 1, n))) / m[r_][r_]
    return x_


# =============================================================================
# 6s. PART U: THE SCORECARD, EVERY COMPLETE HYPOTHESIS AGAINST EVERY CONDITION
# =============================================================================
# Part M weighs the high-energy hypotheses against unification, b-tau and the Higgs mass. Parts
# P-T add neutrino masses, proton decay, the baryon asymmetry, the strong CP angle and a third
# hypothesis. Here each complete hypothesis meets every condition, with the verdict each earlier
# stage computed:
#   SM to M_P              nothing new below the Planck mass (neutrinos Dirac)
#   minimal SUSY SU(5)     the MSSM above Part I's M_S, unified at M_GUT (Parts I, J, K, Q)
#   SO(10) via Pati-Salam  the SM up to M_I, SU(4) x SU(2)_L x SU(2)_R up to M_GUT (Part T)
# Each entry is one of: pass, fail (with its sigma or reason), trade (an unknown absorbs the
# condition, so nothing is tested), or open (no mechanism in that hypothesis).
# For the Pati-Salam chain the Higgs condition is lambda(M_I) = 0, Part L's criticality moved to
# the scale where the SM ends: computed with Part L's own running and matching.
def vacuum_condition_entries(g15: Dict[str, Any], entry: Callable[..., Dict[str, Any]]) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """PS+15's Higgs and vacuum rows from T15g: one condition (lambda_SM(M_I) > 0, required by the potential), a one-sided
    test on m_h; the vacuum row is the same condition, counted once (in the Higgs row)."""
    mh = _comparison("m_h")[0]
    fails = g15["pull"] < -num("survival_sigma")
    h_ = entry("fail" if fails else "pass",
               f"the vacuum at M_I needs lambda_SM(M_I) > 0 (tree level: lambda_H - lambda_HS^2/4 lambda_S, Part T15g), so"
               f" m_h >= {g15['m_h_bound']:.2f} +/- {g15['sigma']:.2f} GeV ({g15['m_h_bound_theory']:.1f} with a one-loop"
               f" threshold); measured {mh}: {g15['pull']:+.2f} sigma; equivalently M_t <= {g15['M_t_max']:.2f} GeV"
               f" at the measured m_h", g15["pull"])
    h_["joint"] = {"kind": "limit", "pull": max(0.0, -g15["pull"]), "pull_th": max(0.0, -g15["pull_theory"]),
                   "detail": f"m_h >= {g15['m_h_bound']:.2f} GeV (lambda_SM(M_I) > 0, Part T15g)", "margin": g15["pull"]}
    v_ = entry("fail" if fails else "pass",
               f"required, not a trade: M_I = {g15['M_I']:.1e} GeV below mu_0 = {g15['mu0']:.1e} GeV is the Higgs row's"
               " condition (Part T15g), counted once there")
    v_["joint"] = {"kind": "same", "detail": "the Higgs row's condition (counted there)"}
    pot = g15.get("potential")
    if pot:
        # Part T15h: the GUT spectrum from the potential moves M_I; the bound is read over it (median, widened error)
        fails = pot["pull"] < -num("survival_sigma")
        h_ = entry("fail" if fails else "pass", h_["detail"] + f"; over the potential's GUT spectrum (Part T15h) the bound is"
                   f" {pot['m_h_bound'][1]:.2f} +/- {pot['sigma']:.2f} GeV: {pot['pull']:+.2f} sigma", pot["pull"])
        h_["joint"] = {"kind": "limit", "pull": max(0.0, -pot["pull"]), "pull_th": max(0.0, -pot["pull_theory"]),
                       "detail": f"m_h >= {pot['m_h_bound'][1]:.2f} +/- {pot['sigma']:.2f} GeV (lambda_SM(M_I) > 0 over the"
                                 " potential's GUT spectrum, Parts T15g-h)", "margin": pot["pull"]}
        if fails:
            v_["status"] = "fail"
    return h_, v_


def threshold_neutrino_entry(lead: str, n_fits: int, f_need: float, f_max: float, nt: Dict[str, Any] | None,
                             entry: Callable[..., Dict[str, Any]]) -> Dict[str, Any] | None:
    """PS+15's neutrino row when the chain's own v_R is too low for a perturbative f: the potential's GUT thresholds
    (Part T15h) lift M_I, potential by potential. A trade when some potential keeps the neutrinos and the proton with the
    vacuum (strict), or within the vacuum's one-loop band (then at that theory error, and the Higgs and proton rows say
    what it costs, threshold_neutrino_notes); None when none does (the row stays open)."""
    if not nt or not nt["with_band"]:
        return None
    txt = (lead + f"; {n_fits} type I (+ II) fits need f_3(M_I) >= {f_need:.2f} at the chain's v_R, above f's ceiling"
           f" {f_max:.2f} (perturbative to M_GUT, theory/ps15_majorana.py); the potential's GUT thresholds lift M_I (Part"
           f" T15h): {nt['with_proton']} of {nt['n']} viable potentials admit a fit under their own ceiling with the doublet"
           f" mixing at |lambda| = {nt['mixing'][0]:.3f}-{nt['mixing'][1]:.3f} and keep the proton, at M_I ="
           f" {nt['M_I'][0]:.1e}-{nt['M_I'][1]:.1e} GeV")
    if nt["with_strict"]:
        txt += f", {nt['with_strict']} of them with the strict vacuum"
    else:
        txt += (f", all with lambda_SM(M_I) = {nt['lambda_SM'][0]:+.4f} to {nt['lambda_SM'][1]:+.4f}: inside the vacuum's"
                f" one-loop band (-{nt['band']:.4f}), not the strict condition, so traded at the vacuum's theory error"
                " (theory/ps15_threshold_neutrinos.py redoes the fits at the lifted M_I)")
    e_ = entry("trade", txt)
    e_["via_thresholds"] = nt
    return e_


def threshold_neutrino_notes(row: Dict[str, Dict[str, Any]]) -> None:
    """When the neutrino row is traded through the GUT thresholds, the Higgs and proton rows (read over every potential)
    say what that trade costs on the potentials that make it."""
    nt = row.get("N", {}).get("via_thresholds")
    if not nt or nt["with_strict"] or "H" not in row or "P" not in row:
        return
    row["H"]["detail"] += (f"; the potentials that give the neutrinos (row N) have lambda_SM(M_I) = {nt['lambda_SM'][0]:+.4f}"
                           f" to {nt['lambda_SM'][1]:+.4f}: there the bound holds only at its one-loop error")
    hk = float(_comparison("tau_p_e_pi0_HK")[0])
    row["P"]["detail"] += (f"; on the potentials that give the neutrinos (row N) tau = {nt['tau_p'][0]:.1e}-"
                           f"{nt['tau_p'][1]:.1e} years, " + ("within" if nt["tau_p"][1] <= hk else "partly beyond")
                           + f" Hyper-K's reach ({hk:.1e}, 90 % CL)")


def proton_potential_entry(h15: Dict[str, Any], entry: Callable[..., Dict[str, Any]]) -> Dict[str, Any]:
    """PS+15's proton row from Part T15h: the lifetime over the potential's GUT spectrum, one-sided against Super-K, with
    the 1/6-5/6 spread of ln tau as one sigma (in place of Part T7's box)."""
    tq, lim = h15["tau_p_quantiles"], h15["limit"]
    pull = max(math.log(lim / tq[1]), 0.0) / h15["s_ln"]
    e_ = entry("fail" if pull > num("survival_sigma") else "pass",
               f"p -> e+ pi0 over the potential's GUT spectrum (Part T15h): median {tq[1]:.1e} years ({tq[0]:.0e}-{tq[2]:.0e})"
               f" against {lim:.1e}; {100 * h15['frac_proton_ok']:.0f} % of viable potentials pass", h15["margin"])
    e_["joint"] = {"kind": "limit", "pull": pull, "pull_th": pull, "margin": h15["margin"],
                   "detail": f"tau = {tq[1]:.1e} yr (median over the potential, Part T15h) against {lim:.1e} (90 % CL); ln tau"
                             f" within +-{h15['s_ln']:.1f}"}
    return e_


# =============================================================================
# 6s2. PART M2: ONE CHI^2 PER HYPOTHESIS, OVER EVERY CONDITION (roadmap round 6, item 8)
# =============================================================================
# Part M weighs U, B and H with propagated theory errors; Part U labels every condition pass, fail, trade or open.
# Here the two are joined: every row of the scorecard becomes a term of one chi^2 per hypothesis, by its label.
#   test     a pull the stages computed (Part M's, with inputs-only and inputs + theory errors where Part M has
#            both); one datum, no unknown
#   limit    proton decay where the chain passes: Super-K's lower limit against the lifetime, with the threshold
#            band of Part T7 (|delta| <= threshold_band in 1/alpha, every corner) read as +-1 sigma in ln tau
#            (an assumed reading of an assumed band); zero below the limit's reach, (ln(limit/tau)/sigma)^2 under it
#   absorbed a trade: an unknown takes the datum, nothing is tested (chi^2 0, no degree of freedom); Part M's
#            MSSM block U + B + H enters with its best chi^2 over its three unknowns
#   hard     a fail with no error model (a scale beyond any threshold, an operator 1e5 short): listed, not
#            converted into a chi^2, and it excludes the hypothesis on its own
#   open     no mechanism: not counted
# Two electroweak tests every hypothesis shares (Part W: M_W against the PDG average without CDF, the average being
# Part L's input; sin^2 theta_eff against LEP + SLC), at Part L's m_h for the SM to M_P (its prediction) and at the
# measured m_h for the others: every new state is heavy, the inert doublet of PS+15 (573 GeV)
# degenerate at tree level, so no oblique correction is added (an assumption, stated in the report).
def global_chi2(score: Dict[str, Any], joint: Dict[str, Any] | None, s10: Dict[str, Any], s10y: Dict[str, Any],
                pdk: Dict[str, Any], mw: Dict[str, Any]) -> Dict[str, Any]:
    """joint: Part M's result (None where the scorecard has no SM or MSSM row)."""
    surv = num("survival_sigma")
    sm_in, sm_th = (joint["SM_pulls"], joint["SM_pulls_theory"]) if joint else ({}, {})
    mssm = next((r_ for r_ in joint["rows"] if r_["hypothesis"].startswith("MSSM")
                 and tuple(r_["conditions"]) == JOINT_CONDITIONS), None) if joint else None
    # the shared electroweak tests (input errors: Part W's total without its fit accuracy). Part W runs at Part L's m_h,
    # which only the SM to M_P predicts; every other hypothesis is judged at the measured m_h (Part W's shift)
    ew: Dict[bool, List[Dict[str, Any]]] = {}
    for low in (False, True):
        ew[low] = []
        for name, src, key in (("M_W", mw, "PDG 2024 average without CDF"),
                               ("sin^2 theta_eff", mw["z_pole"], "sin2_eff_LEP_SLC")):
            c_ = src["comparisons"][key]
            s_rest = max(src["sigma"] ** 2 - src["sigma_m_h"] ** 2 - src["fit_accuracy"] ** 2, 0.0)
            s_in = math.sqrt(s_rest + (0 if low else src["sigma_m_h"] ** 2))
            pred = (src["M_W"] if name == "M_W" else src["sin2_eff"]) + (src["shift_to_measured_m_h"] if low else 0)
            gap = c_["value"] - pred
            ew[low].append({"condition": name, "kind": "test", "pull": gap / math.hypot(c_["sigma"], s_in),
                            "pull_th": gap / math.hypot(c_["sigma"], s_in, src["fit_accuracy"]),
                            "detail": f"Part W, against {key}, at " + ("the measured m_h" if low else "Part L's m_h")})
    lim = pdk["limit_e_pi0"]
    out_rows: Dict[str, Any] = {}
    for h, r_ in score["rows"].items():
        terms: List[Dict[str, Any]] = []
        nm = h.replace("SO(10) via ", "") if h.startswith("SO(10) via ") else None
        own = nm is not None and nm in s10y and nm not in ("PS", "LR")
        for c, e in r_.items():
            cond = score["conditions"][c]
            st_ = e["status"]
            j_ = e.get("joint")
            if j_ and j_["kind"] == "limit":
                terms.append({"condition": cond, "kind": "limit", "pull": j_["pull"], "pull_th": j_["pull_th"],
                              "detail": j_["detail"], "margin_sigma": j_["margin"]})
            elif j_:
                terms.append({"condition": cond, "kind": "pass", "detail": j_["detail"]})
            elif h == "SM to M_P" and c in JOINT_CONDITIONS:
                terms.append({"condition": cond, "kind": "test", "pull": abs(sm_in[c]), "pull_th": abs(sm_th[c]),
                              "detail": "Part M"})
            elif h == "minimal SUSY SU(5)" and c in JOINT_CONDITIONS:
                if c == "U" and mssm:            # one block: U + B + H over M_S, tan(beta), X_t (Part M)
                    terms.append({"condition": "unification + b-tau + Higgs mass", "kind": "absorbed", "data": 3,
                                  "unknowns": mssm["unknowns"], "chi2": mssm["chi2"], "chi2_th": mssm["with_theory"]["chi2"],
                                  "detail": "Part M's best point over its three unknowns"})
            elif own and c in ("F", "N"):
                if c == "N":                     # one block: the sum rule's charged leptons and the neutrino fits
                    t12 = s10y[nm]["type12"]
                    terms.append({"condition": "charged-lepton and neutrino masses", "kind": "absorbed", "data": 13,
                                  "unknowns": 17, "chi2": t12["chi2_min"], "chi2_th": t12["chi2_min"],
                                  "detail": f"the type I + II fits at M_I (Part T15): {t12['fits_found']} fits"})
            elif c == "P" and nm is not None and st_ == "pass":
                wp_ = score["working_points"].get(nm)
                tau = wp_["tau_p_years"] if wp_ else s10["chains"][nm]["loop2"]["tau_p_years"]
                band = s10["thresholds"].get(nm, {}).get("tau_p")
                s_ln = math.log(band[1] / band[0]) / 2 if band and band[1] > band[0] else math.inf
                under = max(math.log(lim / tau), 0.0)
                pl = under / s_ln if math.isfinite(s_ln) else (math.inf if under else 0.0)
                terms.append({"condition": cond, "kind": "limit", "pull": pl, "pull_th": pl,
                              "detail": f"tau = {tau:.1e} yr against {lim:.1e} (90 % CL); thresholds put ln tau within"
                                        f" +-{s_ln:.1f} (Part T7)", "margin_sigma": math.log(tau / lim) / s_ln})
            elif st_ in ("pass", "fail") and e["sigma"] is not None:
                terms.append({"condition": cond, "kind": "test", "pull": e["sigma"], "pull_th": e["sigma"],
                              "detail": "Part U's pull"})
            elif st_ == "fail":
                terms.append({"condition": cond, "kind": "hard", "detail": e["detail"]})
            elif st_ == "trade":
                terms.append({"condition": cond, "kind": "absorbed", "data": 1, "unknowns": 1, "chi2": 0.0,
                              "chi2_th": 0.0, "detail": "an unknown takes it"})
            elif st_ == "pass":
                terms.append({"condition": cond, "kind": "pass", "detail": "a pass with no number (not counted)"})
            else:
                terms.append({"condition": cond, "kind": "open", "detail": "no mechanism (not counted)"})
        terms += [dict(t_) for t_ in ew[h != "SM to M_P"]]
        res_: Dict[str, Any] = {"terms": terms}
        for tag, pk, ck in (("inputs", "pull", "chi2"), ("theory", "pull_th", "chi2_th")):
            chi2 = sum(t_[pk] ** 2 for t_ in terms if t_["kind"] in ("test", "limit"))
            chi2 += sum(t_[ck] for t_ in terms if t_["kind"] == "absorbed")
            n_dat = sum(1 for t_ in terms if t_["kind"] in ("test", "limit"))
            n_dat += sum(t_["data"] for t_ in terms if t_["kind"] == "absorbed")
            n_par = sum(min(t_["unknowns"], t_["data"]) for t_ in terms if t_["kind"] == "absorbed")
            res_[tag] = _joint_verdict(chi2, n_dat, n_par)
        res_["hard_fails"] = [t_["condition"] for t_ in terms if t_["kind"] == "hard"]
        res_["tests"] = [t_["condition"] for t_ in terms if t_["kind"] in ("test", "limit")]
        res_["survives"] = not res_["hard_fails"] and res_["theory"]["n_sigma"] <= surv
        res_["scorecard_survives"] = h in score["survivors"]
        res_["agrees"] = res_["survives"] == res_["scorecard_survives"]
        out_rows[h] = res_
    return {"rows": out_rows, "survivors": [h for h, v_ in out_rows.items() if v_["survives"]],
            "disagreements": [h for h, v_ in out_rows.items() if not v_["agrees"]],
            "electroweak": {"at Part L's m_h": ew[False], "at the measured m_h": ew[True]}}


# =============================================================================
# 7. COSMOLOGY (Decimal arithmetic)
# =============================================================================
def dec_pi() -> Decimal:
    """pi to the current Decimal precision (series from the Python decimal documentation)."""
    with localcontext() as ctx:
        ctx.prec += 2
        three = Decimal(3)
        lasts, t, s, n, na, d, da = 0, three, three, 1, 0, 0, 24
        while s != lasts:
            lasts = s
            n, na = n + na, na + 8
            d, da = d + da, da + 32
            t = (t * n) / d
            s += t
    return +s


def romberg(f: Callable[[Decimal], Decimal], a: Decimal, b: Decimal, max_levels: int,
            rel_tol: Decimal) -> Tuple[Decimal, Decimal, int]:
    prev = [(b - a) * (f(a) + f(b)) / 2]
    err = Decimal(0)
    for k in range(1, max_levels):
        h = (b - a) / (2 ** k)
        s = sum(f(a + (2 * i - 1) * h) for i in range(1, 2 ** (k - 1) + 1))
        row = [prev[0] / 2 + h * s]
        for j in range(1, k + 1):
            row.append(row[j - 1] + (row[j - 1] - prev[j - 1]) / (4 ** j - 1))
        err = abs(row[-1] - prev[-1])
        prev = row
        if err <= rel_tol * abs(row[-1]):
            return row[-1], err, k
    return prev[-1], err, max_levels


def cosmology(x: Dict[str, Decimal], prec: int) -> Dict[str, Any]:
    with localcontext() as ctx:
        ctx.prec = prec
        one, two, three = Decimal(1), Decimal(2), Decimal(3)
        pi = dec_pi()
        c, kb, grav = x["c"], x["k_B"], x["G"]
        hbar = x["h"] / (2 * pi)
        mpc = x["au"] * 648000 / pi * 10 ** 6               # 1 pc = 648000/pi au
        h0 = x["H0"] * 1000 / mpc                            # s^-1
        rho_crit = three * h0 ** 2 / (8 * pi * grav)         # kg/m^3
        u_gamma = pi ** 2 / 15 * (kb * x["T_CMB"]) ** 4 / (hbar * c) ** 3  # J/m^3, Stefan-Boltzmann
        om_g = u_gamma / (rho_crit * c ** 2)
        nu_per_species = Decimal(7) / 8 * (Decimal(4) / 11) ** (Decimal(4) / 3)
        om_r = om_g * (one + x["N_eff"] * nu_per_species)
        om_m = x["Omega_m"]
        om_l = one - om_m - om_r                              # flatness

        # t0 = (1/H0) int_0^1 da / (a E(a)); with a = u^2 the integrand is smooth on [0, 1]
        def integrand(u: Decimal) -> Decimal:
            return u ** 3 / (om_r + om_m * u ** 2 + om_l * u ** 8).sqrt()

        integral, err, levels = romberg(integrand, Decimal(0), one, int(NUMERICS["romberg_max_levels"]),
                                        Decimal(NUMERICS["romberg_rel_tol"]))
        t0_s = two * integral / h0
        gyr_s = Decimal(31557600) * 10 ** 9                   # Julian year = 365.25 x 86400 s
        t0_gyr = t0_s / gyr_s

        q0 = om_r + om_m / 2 - om_l
        # q(z) = 0  <=>  2 om_r y^4 + om_m y^3 - 2 om_l = 0 with y = 1 + z (monotonic for y > 0)
        lo, hi = one, two
        while 2 * om_r * hi ** 4 + om_m * hi ** 3 - 2 * om_l < 0:
            hi *= 2
        for _ in range(4 * prec):  # each halving gains log10(2) of a digit
            mid = (lo + hi) / 2
            if 2 * om_r * mid ** 4 + om_m * mid ** 3 - 2 * om_l < 0:
                lo = mid
            else:
                hi = mid
        z_acc = (lo + hi) / 2 - one
        z_eq = om_m / om_r - one
        a_ml = (om_m / om_l) ** (one / three)
        s_h0 = pi * c ** 5 / (grav * hbar * h0 ** 2)          # Hubble-horizon entropy today, units of k_B
        s_ds = s_h0 / om_l                                    # de Sitter limit, H -> H0 sqrt(Omega_Lambda)
        return {
            "Omega_gamma": om_g, "Omega_r": om_r, "Omega_m": om_m, "Omega_Lambda": om_l,
            "age_Gyr": t0_gyr, "age_integral": integral, "romberg_error": err, "romberg_levels": levels,
            "q0": q0, "z_acc": z_acc, "z_eq": z_eq, "a_matter_Lambda": a_ml,
            "S_Hubble_today_kB": s_h0, "S_deSitter_kB": s_ds, "H0_per_s": h0,
        }


def age_by_float_quadrature(om_r: float, om_m: float, om_l: float, steps: int, lna_min: float) -> float:
    """Independent check: H0 t0 = int d(ln a) / E(a), composite Simpson in ln a (floats)."""
    def f(lna: float) -> float:
        a = math.exp(lna)
        return 1 / math.sqrt(om_r / a ** 4 + om_m / a ** 3 + om_l)
    n = steps + steps % 2
    h = -lna_min / n
    total = f(lna_min) + f(0.0)
    for i in range(1, n):
        total += (4 if i % 2 else 2) * f(lna_min + i * h)
    return total * h / 3


# =============================================================================
# 8. THE SIMULATION
# =============================================================================
def _float_inputs(overrides: Dict[str, float] | None = None) -> Dict[str, float]:
    x = _InputView({k: float(_TRACE["set"].get(k, INPUTS[k]["value"])) for k in INPUTS})
    if overrides:
        x.update(overrides)
    return x


def _comparison(name: str) -> Tuple[float, float, float]:
    v, up, dn = COMPARISONS[name]["value"]
    return float(v), float(up), float(dn)


def run_cosmology(prec: int) -> Dict[str, Any]:
    base = _InputView({k: Decimal(_TRACE["set"].get(k, INPUTS[k]["value"])) for k in INPUTS})
    out = cosmology(base, prec)
    var2 = 0.0
    var2_ol = 0.0
    for name in COSMO_UNCERTAIN:
        vals = []
        for s in (1, -1):
            x = _InputView(base)
            x[name] = base[name] + s * sig_decimal(name)
            vals.append(cosmology(x, prec))
        var2 += (float(vals[0]["age_Gyr"] - vals[1]["age_Gyr"]) / 2) ** 2
        var2_ol += (float(vals[0]["Omega_Lambda"] - vals[1]["Omega_Lambda"]) / 2) ** 2
    out["age_sigma_uncorrelated_Gyr"] = math.sqrt(var2)
    out["Omega_Lambda_sigma"] = math.sqrt(var2_ol)
    out["age_float_check_Gyr"] = (age_by_float_quadrature(float(out["Omega_r"]), float(out["Omega_m"]),
                                                          float(out["Omega_Lambda"]),
                                                          int(NUMERICS["friedmann_check_steps"]),
                                                          float(NUMERICS["friedmann_check_lna_min"]))
                                  / float(out["H0_per_s"]) / (31557600 * 10 ** 9))
    return out


def model_lineage() -> Dict[str, Any]:
    """The dependency graph the last run followed, read from the trace, and what it implies:
    which stages each measured input reaches, and which stage assumptions conflict."""
    order = list(_TRACE["inputs"])                      # stages in the order they ran
    uses = {st: sorted(_TRACE["uses"].get(st, ()), key=order.index) for st in order}
    reads = {st: sorted(_TRACE["inputs"][st]) for st in order}
    # every stage downstream of each stage (transitive)
    down: Dict[str, set] = {st: set() for st in order}
    for st in reversed(order):
        for consumer in order:
            if st in uses[consumer]:
                down[st] |= {consumer} | down[consumer]
    reaches = {}
    for name in INPUTS:
        direct = {st for st in order if name in reads[st]}
        allst = set(direct)
        for st in direct:
            allst |= down[st]
        reaches[name] = sorted(allst, key=order.index)
    uv: Dict[str, List[str]] = {}
    for st in order:
        if "uv" in STAGES.get(st, {}):
            uv.setdefault(STAGES[st]["uv"], []).append(st)
    takers = {f"{p}[{k}]": sorted(v - {"self_checks"}, key=order.index) for (p, k), v in _TRACE["keys"].items()}
    # edges between stages that assume different field contents, with the reason each is allowed (or none)
    cross = [{"stage": st, "takes": u, "uv": STAGES[st]["uv"], "uv_taken": STAGES[u]["uv"],
              "reason": CROSS_EDGES.get((st, u))}
             for st in order for u in uses[st]
             if "uv" in STAGES.get(st, {}) and "uv" in STAGES.get(u, {}) and STAGES[st]["uv"] != STAGES[u]["uv"]]
    return {"order": order, "uses": uses, "reads": reads, "reaches": reaches, "takers": takers,
            "registered": all(st in STAGES for st in order)
            and all(st in order for st in STAGES if st != "survey_certificates"),
            "acyclic": all(st not in down[st] for st in order),
            "in_order": all(order.index(u) < order.index(st) for st in order for u in uses[st]),
            "uv_hypotheses": uv, "uv_consistent": len(uv) <= 1, "cross_edges": cross,
            "cross_unexplained": [e_ for e_ in cross if not e_["reason"]]}


def _wrap(text: str, indent: int, width: int = 78) -> str:
    lines, cur = [], " " * indent
    for word in text.split():
        if len(cur) + len(word) + 1 > width and cur.strip():
            lines.append(cur.rstrip())
            cur = " " * (indent + 2)
        cur += word + " "
    lines.append(cur.rstrip())
    return "\n".join(lines)


def report_t15i(t: Dict[str, Any]) -> List[str]:
    """Part T15i's lines (shared by the sim's report and the unified sim's)."""
    out = [_wrap("T15i. The inert doublet's quartics. AA3's mass assumes gauge interactions only; the potential also has "
                 "lambda_3 |H|^2 |eta|^2 + lambda_4 |H^dag eta|^2 (lambda_5 is forbidden at tree level, T15c), which add "
                 "annihilation (Hambye et al. eq. 34) and split the charged state from the neutral ones. Grid "
                 f"{t['grid']} x {t['grid']} over |lambda| <= 1; stability with the doublet's own lambda_2 <= 1 needs "
                 f"lambda_3/2, (lambda_3 + lambda_4)/2 > {t['stability_floor']:.2f}.", 4)]
    out.append(_wrap(f"{t['drawn']} points: {t['unstable']} unstable, {t['charged_lighter']} with the charged state lightest"
                     f" (lambda_4 above the radiative {1000 * t['delta_rad']:.0f} MeV), {t['split']} split beyond T_f;"
                     f" {t['kept']} kept, {t['dd_kept']} also below LZ 2024 (tree-level Higgs exchange; the gauge loops"
                     " that remain at lambda_L = 0 are not computed).", 6))
    if not t.get("kept"):
        return out
    md, cap = t.get("M_dd"), t.get("lambda_L_cap")
    out.append(_wrap(f"Mass for all of Omega_c: {t['M'][0]:.0f}-{t['M'][1]:.0f} GeV (gauge only: {t['M_gauge']:.0f}; the "
                     "quartics only add annihilation, so AA3's mass is the floor)"
                     + (f"; with LZ 2024 {md[0]:.0f}-{md[1]:.0f} GeV: Higgs-portal scattering needs |lambda_L| = "
                        f"|lambda_3 + lambda_4|/2 < {cap[0][1]:.3f} at {cap[0][0]:.0f} GeV ({cap[1][1]:.3f} at "
                        f"{cap[1][0]:.0f} GeV), so the heavy end is lambda_4 ~ -lambda_3, which annihilates without "
                        "scattering" if md else "; none passes LZ 2024")
                     + (f". The band's top moves M_I by {100 * t['M_I_shift']:+.1f} %." if "M_I_shift" in t else "."), 6))
    tr = t["track_rad"]
    if "loop_margin" in t:
        lm = t["loop_margin"]
        out.append(_wrap(f"At lambda_L = 0 the electroweak loops still scatter, at most {t['loop_sigma_SI_max']:.0e} cm^2 "
                         f"(Klasen et al. 2013, flat in mass): LZ 2024 is {lm[0][1]:.1f} times above it at {lm[0][0]:.0f} GeV "
                         f"and {lm[1][1]:.1f} times at {lm[1][0]:.0f} GeV, so the whole band survives at tree-level "
                         "lambda_L = 0; a detector reaching 1e-48 cm^2 at these masses would test all of it.", 6))
    out.append(_wrap(f"Charged-neutral splitting {1000 * t['delta'][0]:.0f} MeV-{t['delta'][1]:.1f} GeV. At the radiative "
                     f"floor (lambda_4 ~ 0) H+ -> H0 pi+ ({100 * tr['pion_fraction']:.0f} %) and H0 e+ nu with CFS's factor"
                     f" {t['decay_factor']:.0f} (n^2 - 1 for a Y = 1/2 doublet) give c tau = {1000 * tr['c_tau_m']:.1f} mm: a "
                     "disappearing track; a GeV splitting decays promptly to soft leptons and pions "
                     f"(c tau down to {t['c_tau_m'][0]:.0e} m)."
                     + (f" ATLAS excludes higgsinos with the same c tau only up to {t['dt_limit_GeV']:.0f} GeV, and a scalar"
                        f" doublet is produced less often: the band's floor, {t['M'][0]:.0f} GeV, is beyond the LHC's present "
                        "reach." if "dt_limit_GeV" in t else ""), 6))
    out.append(_wrap(f"Oblique: |Delta T| <= {t['T_max']:.1e}, |Delta S| <= {t['S_max']:.1e} (Barbieri-Hall-Rychkov eqs. 27, "
                     f"65): M_W moves by at most {1000 * t['dM_W_max']:.1f} MeV against its {1000 * t['M_W_sigma']:.0f} MeV "
                     "error, so Part M2's M_W and sin^2 theta_eff rows do not change.", 6))
    return out


def ps15_threshold_neutrino_line(nt: Dict[str, Any]) -> str:
    """T15h's neutrino reading, for its report and Part U's row: per potential, a T15 fit under that potential's own
    Majorana ceiling (f perturbative to M_GUT) with T15b's mixing test at r = 1, the proton and the vacuum."""
    out = (f"The neutrinos per potential (Part U): {nt['neutrinos']} of {nt['n']} admit a T15 fit under their own Majorana"
           f" ceiling with |lambda| <= {num('potential_lambda_max'):g}; with the proton {nt['with_proton']}")
    if nt["with_proton"]:
        out += (f", at M_I = {nt['M_I'][0]:.1e}-{nt['M_I'][1]:.1e} GeV, tau_p = {nt['tau_p'][0]:.1e}-{nt['tau_p'][1]:.1e}"
                f" years, lambda_SM(M_I) = {nt['lambda_SM'][0]:+.4f} to {nt['lambda_SM'][1]:+.4f}: {nt['with_strict']} with"
                f" the strict vacuum (M_I < mu_0), {nt['with_band']} within its one-loop band (> -{nt['band']:.4f})")
    return out + "."


def report_t15h(h15: Dict[str, Any]) -> List[str]:
    """Part T15h's lines (shared by the sim's report and the unified sim's)."""
    tq, mq, t7 = h15["tau_p_quantiles"], h15["M_I_quantiles"], h15["T7_tau_p"]
    out = [_wrap("T15h. The GUT-scale thresholds from the potential. T9-T11's couplings (the 210's, the 126's to <210>, the "
                 "10's), drawn in the same box, with the 126's (15,2,2) tuned light as PS+15 needs (that fixes its "
                 f"{h15['light15']['fixed']} coupling; residual {h15['light15']['residual']:.0e}, none outside the box), each "
                 "heavy multiplet's leading-log response recomputed on the PS+15 chain (linear to "
                 f"{100 * h15['nonlinearity']:.0f} % against a full two-loop solve at the opposite sign).", 4),
           f"      {h15['tried']} points: {h15['viable_210']} with a viable 210, {h15['drawn']} with the 126 and 10 too"
           + (f" ({h15['drawn'] - h15['viable']} without a consistent chain at two loops)" if h15['drawn'] > h15['viable'] else "")
           + ";"
           " per multiplet, d ln tau / d ln(M_h/M_GUT): " + ", ".join(
               f"{r_['multiplet'].replace(' + conj.', '')} {r_['dlntau']:+.2f}" for r_ in h15["responses"]
               if "(15,2,2)" not in r_["multiplet"]),
           _wrap("Each potential's chain solved at two loops with its spectrum's shift (the leading-log model only selects"
                 f" the potentials; its medians would read tau_p {h15['linear']['tau_p_quantiles'][1]:.1e} years, M_I"
                 f" {h15['linear']['M_I_quantiles'][1]:.1e} GeV).", 6),
           f"      tau_p (1/6, 1/2, 5/6 of the potentials): {tq[0]:.1e}, {tq[1]:.1e}, {tq[2]:.1e} years (threshold-free"
           f" {h15['base_tau_p']:.1e}); ln tau within +-{h15['s_ln']:.1f}, against T7's box {t7[0]:.0e}-{t7[1]:.0e}"
           f" (+-{math.log(t7[1] / t7[0]) / 2:.1f}); Super-K's {h15['limit']:.1e} is passed by {100 * h15['frac_proton_ok']:.0f} %"
           f" ({h15['margin']:+.2f} sigma at the median)",
           f"      M_I: {mq[0]:.1e}, {mq[1]:.1e}, {mq[2]:.1e} GeV (threshold-free {h15['base_M_I']:.1e}); the vacuum (M_I < mu_0)"
           f" holds in {100 * h15['frac_vacuum_ok']:.0f} %, the vacuum and the proton together in"
           f" {100 * h15['frac_proton_and_vacuum']:.0f} %",
           *([_wrap(ps15_threshold_neutrino_line(h15["neutrinos"]), 6)] if h15.get("neutrinos") else []),
           _wrap("The antineutrino channels (Part Q1b): tau(nubar K+)/tau(e+ pi0) = "
                 f"{h15['channels']['ratio']['nu_K']:.0f}, tau(nubar pi+)/tau(e+ pi0) = {h15['channels']['ratio']['nu_pi']:.2f}"
                 " (the scale, alpha_GUT, the thresholds and, with symmetric Yukawas, every unknown mixing cancel), so at the"
                 f" median {h15['channels']['ratio']['nu_K'] * tq[1]:.0e} and {h15['channels']['ratio']['nu_pi'] * tq[1]:.0e}"
                 f" years against Super-K's {h15['channels']['limit']['nu_K']:.1e} and {h15['channels']['limit']['nu_pi']:.1e}:"
                 " e+ pi0 is the channel that decides.", 6),
           _wrap("RESULT (T15h): the proton row is read from the spectrum, not from a box: the band in ln tau is "
                 f"{h15['s_ln'] / (math.log(t7[1] / t7[0]) / 2):.2f} of T7's, and the median sits "
                 + ("just above Super-K, a test Hyper-K can settle" if tq[1] > h15["limit"] else "below Super-K")
                 + ". The same spectrum raises M_I for most potentials, which tightens the Higgs bound (Part T15g): the "
                 "potentials that keep the vacuum are the ones with a long-lived proton.", 2)]
    return out


def report_t15g(g15: Dict[str, Any]) -> List[str]:
    """Part T15g's lines (shared by the sim's report and the unified sim's)."""
    mh, mh_err, _ = _comparison("m_h")
    out = [_wrap("T15g. What the potential imposes on the Higgs. Integrating out the B - L breaking field at M_I along the "
                 "valley leaves lambda_SM(M_I) = lambda_H - lambda_HS^2/(4 lambda_S), and the vacuum with both vevs is a "
                 f"minimum exactly when it is positive (checked on {g15['draws']} random two-field potentials: the Hessian "
                 f"agrees in {g15['hessian_agree']}, the valley's h^4 coefficient to {g15['valley_dev']:.0e}); every other "
                 "heavy field only subtracts a further square. So lambda_SM(M_I) > 0 is required, whatever the quartics: "
                 "one condition, which bounds m_h from below and M_I (hence the (15,2,2) mass) from above.", 4),
           f"      m_h >= {g15['m_h_bound']:.2f} +/- {g15['sigma']:.2f} GeV at M_I = {g15['M_I']:.2e} GeV (M_t +- 1 sigma:"
           f" {g15['m_h_bound_Mt'][0]:.2f}-{g15['m_h_bound_Mt'][1]:.2f}); measured {mh} +/- {mh_err}: {g15['pull']:+.2f} sigma"
           f" above (lambda_SM(M_I) = {g15['lambda_SM_at_MI']:+.5f})",
           f"      with an unknown one-loop threshold (|delta lambda| <= 1/16 pi^2 = {g15['delta']:.4f}): m_h >="
           f" {g15['m_h_bound_theory']:.2f} GeV ({g15['pull_theory']:+.1f} sigma)",
           f"      at the measured m_h the same condition reads M_t <= {g15['M_t_max']:.3f} GeV ({g15['M_t_max_theory']:.2f}"
           f" with the threshold); measured {g15['M_t']} +/- {g15['M_t_sigma']}: {g15['M_t_pull']:+.2f} sigma inside"]
    if g15.get("thresholds"):
        t_ = g15["thresholds"]
        out.append(f"      Part T7's thresholds move M_I over {t_['M_I'][0]:.1e}-{t_['M_I'][1]:.1e} GeV and the bounds with it:"
                   f" m_h >= {t_['m_h_bound'][0]:.2f}-{t_['m_h_bound'][1]:.2f} GeV, M_t <= {t_['M_t_max'][0]:.2f}-"
                   f"{t_['M_t_max'][1]:.2f} GeV")
    if g15.get("potential"):
        p_ = g15["potential"]
        out.append(f"      over the potential's GUT spectrum (Part T15h; M_I at 1/6, 1/2, 5/6): m_h >= {p_['m_h_bound'][0]:.2f},"
                   f" {p_['m_h_bound'][1]:.2f}, {p_['m_h_bound'][2]:.2f} GeV; M_t <= {p_['M_t_max'][0]:.2f}, {p_['M_t_max'][1]:.2f},"
                   f" {p_['M_t_max'][2]:.2f} GeV; the bound {p_['m_h_bound'][1]:.2f} +/- {p_['sigma']:.2f} GeV, measured"
                   f" {p_['pull']:+.2f} sigma")
    r_e, r_b = g15["r_edge"], g15["r_edge_Mt"]

    def r_txt(v_: float | None) -> str:
        return "none" if v_ is None else ("every scanned r" if math.isinf(v_) else f"{v_:.2f}")
    out.append(_wrap(f"The (15,2,2) mass: M_I < mu_0 = {g15['mu0']:.1e} GeV needs M_15 <= {r_txt(r_e)} M_I (mu_0 over M_t +-"
                     f" 1 sigma, {g15['mu0_band'][0]:.1e}-{g15['mu0_band'][1]:.1e} GeV: {r_txt(r_b[0])} to {r_txt(r_b[1])});"
                     " the neutrino window with the vacuum: r = " + (", ".join(f"{r_:.1f}" for r_ in g15["window"]) or "none")
                     + " on the scan's grid.", 4))
    out.append(_wrap("RESULT (T15g): the Higgs row is no longer open but a one-sided test the data could have failed, and it "
                     "passes at the edge: the measured mass sits where lambda_SM(M_I) is nearly zero, so the theory's own "
                     "consistency puts m_h at its lower bound, and the top mass at its upper one. The bound is as sharp as M_I: "
                     "the GUT-scale thresholds and an unknown one-loop threshold at M_I are its error."
                     + (f" Over the potential's GUT spectrum (Part T15h) the bound rises to {g15['potential']['m_h_bound'][1]:.2f}"
                        f" +/- {g15['potential']['sigma']:.2f} GeV and the measured mass sits {g15['potential']['pull']:+.2f}"
                        " sigma from it: still inside, but no longer above it." if g15.get("potential")
                        and g15["potential"]["pull"] < 0 else ""), 2))
    return out



# =============================================================================
# U. THE ONE HYPOTHESIS: STAGES REWRITTEN FOR PS+15 ALONE
# =============================================================================
CHAIN = "PS+15"
HYPOTHESIS = "SO(10) via PS+15"

STAGES: Dict[str, Dict[str, Any]] = {
    "cosmology": {"part": "A", "level": "conditional",
                  "assumes": "flat LambdaCDM: Omega_Lambda = 1 - Omega_m - Omega_r"},
    "flavour": {"part": "B", "level": "numerical",
                "assumes": "QCD running of the quark masses (four loops) and the SM's matrix running above m_t"},
    "planck_units": {"part": "H1", "level": "exact", "assumes": "none; nothing derives G"},
    "criticality": {"part": "L", "level": "conditional",
                    "assumes": "the SM's three-loop running and matching below M_I (used for lambda(M_I), the "
                               "instability scale and the Higgs-mass anchor; the Planck-scale condition itself is "
                               "the SM-to-M_P hypothesis's and is not used)"},
    "strong_cp": {"part": "O", "level": "conditional",
                  "assumes": "leading-order chiral perturbation theory for d_n and m_a; theta-bar the only source of d_n"},
    "neutrinos": {"part": "P", "level": "numerical",
                  "assumes": "three light neutrinos; lightest mass and Majorana phases scanned"},
    "proton_decay": {"part": "Q", "level": "conditional",
                     "assumes": "Super-K's limits; the long-distance factor from the script's QCD running"},
    "anomalies": {"part": "R", "level": "exact", "assumes": "one family of SO(10)'s 16"},
    "baryon_asymmetry": {"part": "S", "level": "conditional",
                         "assumes": "leptogenesis: hierarchical right-handed neutrinos, thermal, efficiency kappa <= 1"},
    "so10": {"part": "T", "level": "conditional",
             "assumes": "SO(10) -> Pati-Salam -> SM with the (15,2,2) at M_I and the inert doublet at its freeze-out "
                        "mass; two-loop running with MS-bar vector constants; thresholds |delta| <= threshold_band"},
    "so10_yukawa": {"part": "Y", "level": "numerical",
                    "assumes": "the 10 + 126 sum rule at M_I (SM matrix running below); type I + II neutrino fits from "
                               "seeded starts (an exclusion means no point was found)"},
    "so10_ps15_scan": {"part": "T15b", "level": "conditional",
                       "assumes": "the (15,2,2) entering at M_15 >= M_I (two-loop running with a step); the doublet mixing "
                                  "from the PQ-allowed quartics with T15c's Clebsch, |lambda| <= potential_lambda_max"},
    "dark_matter": {"part": "V2, AA3", "level": "conditional",
                    "assumes": "the PQ charges the Yukawas allow; misalignment; the plateau inflation's H_I for "
                               "isocurvature; freeze-out of the inert doublet (tree-level s-wave)"},
    "w_mass": {"part": "W", "level": "conditional",
               "assumes": "the SM's two-loop M_W and sin^2 theta_eff (published parametrizations); heavy states decouple"},
    "scorecard": {"part": "U", "level": "conditional",
                  "assumes": "each condition judged by the stage that computes it; a condition an unknown absorbs is a "
                             "trade, one the theory does not impose is open; the neutrino row asks Y126 to stay "
                             "perturbative up to M_GUT (theory/ps15_majorana.py), with M_I lifted potential by "
                             "potential by the GUT thresholds (Part T15h), as sims/so10_flavour.py's Part U does"},
    "global_chi2": {"part": "M2", "level": "conditional",
                    "assumes": "the scorecard's labels as terms of one chi^2; proton limit with T7's band as +-1 sigma in "
                               "ln tau; M_W and sin^2 theta_eff at the measured m_h, no oblique corrections"},
    "closed_cosmology": {"part": "X", "level": "conditional",
                         "assumes": "Omega_m from Omega_b, the chain's dark matter and the minimal neutrino masses"},
    "ledger": {"part": "Z", "level": "conditional", "assumes": "every free number given the status its stage computed"},
    "gauge_unification": {"part": "I", "level": "conditional", "assumes": "the MSSM above M_S (for its threshold only)"},
    "resistance_thresholds": {"part": "R1", "level": "conditional",
                              "assumes": "each hypothesis's own field content: SM to M_P, the MSSM above M_S, the SO(10) "
                                         "chains of Part T5 (PS+15 with the inert doublet in its SM stage)"},
    "resistance_higgs": {"part": "R1", "level": "conditional",
                         "assumes": "R: lambda_low(threshold) = 0; Part L's central order, its last orders as theory errors"},
    "resistance_doublet": {"part": "R2", "level": "conditional",
                           "assumes": "the inert doublet at its freeze-out mass; one-loop running of its quartics to M_I; "
                                      "its couplings in Part T9's box; lambda_5 = 0"},
    "resistance_scan": {"part": "R3", "level": "conditional",
                        "assumes": "a threshold uniform in ln mu over [M_t, M_P] (the look-elsewhere prior)"},
    "final_budget": {"part": "F1", "level": "conditional",
                     "assumes": "R at PS+15's M_I; the threshold's position spread by the potential's GUT spectrum (T15h); "
                                "an unknown one-loop matching |delta lambda| <= 1/16 pi^2 at M_I (T15g); each error one sigma"},
    "final_direct_detection": {"part": "F2", "level": "conditional",
                               "assumes": "R2's doublet; T15i's charged-partner conditions and LZ 2024; lambda_5 = 0"},
    "final_gravity": {"part": "F3", "level": "conditional",
                      "assumes": "induced gravity's one-loop stiffness, generous logs (results/theory/induced_gravity.txt)"},
    "self_checks": {"part": "-", "level": "validation", "assumes": "tests the calculation, not the physics"},
}
CROSS_EDGES: Dict[Tuple[str, str], str] = {}


def flavour_core(steps: int) -> Dict[str, Any]:
    """Part B's running alone: the quark masses run to m_t(m_t) (the textures of Parts B-C are not this hypothesis's)."""
    central = FlavourRunner(_float_inputs(), steps)
    return {"runner": central, "ratios": central.ratios_at([central.mt_msbar])}


def strong_cp_core() -> Dict[str, Any]:
    """Part O's bound on theta-bar and the axion's m_a f_a (the same code as so10_flavour's strong_cp, O1 and O2b)."""
    x0 = _float_inputs()
    had = ("m_u", "m_d", "m_s", "delta_mN_QCD_MeV", "f_pi_MeV", "g_A", "m_n", "m_pi_MeV")
    co = theta_coefficient(x0)
    co["d_n_per_theta_sigma"] = _propagate(lambda x: theta_coefficient(x)["d_n_per_theta"], had)
    lim = inp("d_n_limit")
    co["d_n_limit"] = lim
    co["theta_max"] = lim / co["d_n_per_theta"]
    maf = axion_mass_times_fa(x0)
    maf_sig = _propagate(axion_mass_times_fa, ("m_u", "m_d", "f_pi_MeV", "m_pi0_MeV"))
    return {"bound": co, "axion": {"ma_fa_MeV2": maf, "ma_fa_sigma": maf_sig}}


def proton_core(flav: Dict[str, Any]) -> Dict[str, Any]:
    """Part Q's ingredients this hypothesis uses: the long-distance factor and Super-K's limits."""
    return {"A_L": proton_long_distance(flav["runner"], _float_inputs()),
            "A_L_one_loop": proton_long_distance(flav["runner"], _float_inputs(), 1),
            "limit_e_pi0": _comparison("tau_p_e_pi0")[0], "limit_K_nu": _comparison("tau_p_K_nu")[0],
            "limit_pi_nu": _comparison("tau_p_pi_nu")[0]}


def so10_ps15(flav: Dict[str, Any], scp: Dict[str, Any], bau: Dict[str, Any], pdk: Dict[str, Any],
              crit: Dict[str, Any]) -> Dict[str, Any]:
    """Part T for the one chain: T1 (B - L, sin^2 theta_W), T5 (one and two loops), T6 (vacuum), T7 (thresholds)."""
    x0 = _float_inputs()
    out: Dict[str, Any] = {"bl_anomalies_with_nu_c": bl_anomalies(True), "bl_anomalies_without_nu_c": bl_anomalies(False),
                           "weinberg": weinberg_angle_at_unification()}
    a_l = pdk["A_L"]
    lg = bau["leptogenesis"]["rows"]
    m1_min, top = min(r_["M1_min"] for r_ in lg), min(r_["window_top"] for r_ in lg)
    ch = so10_chains()[CHAIN]
    rec = {"b1": ch["b1"], "b2": ch["b2"], "D_parity": ch["D"], "groups": ch["groups"]}
    for loops in (1, 2):
        rec[f"loop{loops}"] = solve_chain(ch, x0, loops)
    rec["loop2_tree_matching"] = solve_chain(ch, x0, 2, vector_constants=False)
    rec["vector_constants"] = vector_threshold_constants(ch)
    two = rec["loop2"]
    two["tau_p_years"] = proton_lifetime(x0, two["M_GUT"], two["alpha_GUT"], None, a_l, ch, two)
    two["tau_p_allowed"] = two["tau_p_years"] > pdk["limit_e_pi0"]
    two["m_h_lambda_MI_zero"] = predict_higgs_mass_nnlo(None, two["M_I"], 3, crit["central"]["m_h"],
                                                         anchor=crit["smdr"])["m_h"]
    two["in_leptogenesis_window"] = m1_min < two["M_I"] < top
    out["chains"] = {CHAIN: rec}
    out["vacuum"] = chain_vacuum(crit, out["chains"])
    out["thresholds"] = {CHAIN: chain_thresholds(ch, x0, two, a_l, pdk["limit_e_pi0"], out["vacuum"]["mu0"],
                                                 bau["leptogenesis"]["M1_min_natural"][0])}
    return out


def so10_yukawa_ps15(flav: Dict[str, Any], s10: Dict[str, Any]) -> Dict[str, Any]:
    """Part Y at the chain's M_I: the sum rule (Y2) and the neutrino fits (Y3, Y4), then SO(10)'s v_R."""
    t15 = s10["chains"][CHAIN]["loop2"]
    y15 = yukawas_at_scale(flav, t15["M_I"])
    out = so10_sum_rule(flav, t15["M_I"], t15["M_I"], y15["masses"], y15["V"], math.sqrt(4 * math.pi / t15["inv_alpha_MI"][2]))
    out["v_R"] = own_chain_v_r(out, flav)
    out["masses_M_I"] = y15["masses"]
    return {CHAIN: out}


def dark_matter_ps15(scp: Dict[str, Any], s10: Dict[str, Any], planck: Dict[str, float], bau: Dict[str, Any],
                     t15b: Dict[str, Any]) -> Dict[str, Any]:
    """Part V2 (the axion from its PQ charges) and Part AA3's candidate, the inert doublet, at the working point."""
    maf = scp["axion"]["ma_fa_MeV2"]
    m_p = planck["E_P_GeV"]
    g_s0 = float(bau["leptogenesis"]["g_s_today"])
    om_c, om_c_s, _ = _comparison("Omega_c_h2")
    wp = t15b.get("working_point") or {}
    m_i = wp.get("M_I", s10["chains"][CHAIN]["loop2"]["M_I"])
    k_ = math.sqrt(2 / 3)
    pl = [slow_roll(lambda c: (1 - math.exp(-k_ * c)) ** 2, lambda c: 2 * k_ * math.exp(-k_ * c) * (1 - math.exp(-k_ * c)),
                    lambda c: 2 * k_ ** 2 * math.exp(-k_ * c) * (2 * math.exp(-k_ * c) - 1), n_, num("check_rel_tol"), 100.0)["r"]
          for n_ in (num("inflation_efolds_lo"), num("inflation_efolds_hi"))]
    pq = pq_axion(maf, m_p, g_s0, m_i, pl)
    rm = dm_relic_mass(PS15_DM, om_c)
    m_eta = so10_chains()[CHAIN]["sm_step"][0]
    ax_f = pq["axion_dm_allowed_fraction"]
    return {"Omega_c_h2": om_c, "Omega_c_h2_sigma": om_c_s, "pq": pq, "relic": rm,
            "PS15_candidate": {"name": PS15_DM, "M_GeV": m_eta},
            "chains": {CHAIN: {"f_a": None, "axion_allowed_fraction": ax_f, "candidate": PS15_DM,
                               "Omega_h2_dm": ax_f * om_c + om_c}}}


def scorecard_ps15(crit: Dict[str, Any], pdk: Dict[str, Any], bau: Dict[str, Any], s10: Dict[str, Any],
                   dm: Dict[str, Any], s10y: Dict[str, Any], t15b: Dict[str, Any]) -> Dict[str, Any]:
    """Part U's row for this hypothesis, each entry built as so10_flavour's scorecard builds it for PS+15."""
    mh, mh_s, _ = _comparison("m_h")

    def entry(status: str, detail: str, sigma: float | None = None) -> Dict[str, Any]:
        return {"status": status, "detail": detail, "sigma": sigma}
    wp = t15b.get("working_point")
    two = dict(s10["chains"][CHAIN]["loop2"])
    working = {}
    if wp:
        two.update({"M_I": wp["M_I"], "M_GUT": wp["M_GUT"], "alpha_GUT": wp["alpha_GUT"], "inv_alpha_MI": wp["inv_alpha_MI"],
                    "tau_p_years": wp["tau_p_years"], "tau_p_allowed": wp["proton_ok"],
                    "m_h_lambda_MI_zero": predict_higgs_mass_nnlo(None, wp["M_I"], 3, crit["central"]["m_h"],
                                                                  anchor=crit["smdr"])["m_h"]})
        working[CHAIN] = {k_: two[k_] for k_ in ("M_I", "M_GUT", "alpha_GUT", "inv_alpha_MI", "tau_p_years")}
        working[CHAIN]["r"] = wp["r"]
    m_i = two["M_I"]
    sig_h = math.hypot(crit["sigma_total"], mh_s)
    pull_h = (two["m_h_lambda_MI_zero"] - mh) / sig_h
    sr = s10y[CHAIN]
    # neutrinos (so10_flavour's own_fit_neutrino_entry, PS+15 branch)
    t2, t1, t12 = sr["type2"], sr["type1"], sr["type12"]
    lead = f"type II from the sum rule at M_I misses by {t2['n_sigma_worst']:.0f} sigma (Part T15)"
    fit_ = [t_ for t_ in (t1, t12) if t_["fits_found"]]
    vr_ = sr["v_R"]
    lift_max = s10["thresholds"][CHAIN]["M_I"][1] / s10["chains"][CHAIN]["loop2"]["M_I"]
    win = t15b.get("window")
    # the Majorana coupling's running above M_I: perturbative to M_GUT, not at M_I only (theory/ps15_majorana.py)
    mj = majorana_ceiling(two, CHAIN)
    run_floor = vr_["floor"] * PERTURBATIVE_LIMIT / mj["f_max"]
    run_ratio = run_floor / vr_["v_R_chain"]
    f_need = PERTURBATIVE_LIMIT * vr_["floor_ratio"]
    run_rows = [r_ for r_ in t15b.get("rows", []) if r_["v_R"] >= run_floor and r_["neutrino_ok"]]
    # the potential's GUT thresholds lift M_I, potential by potential (Part T15h; so10_flavour's threshold_neutrino_entry)
    via = threshold_neutrino_entry(lead, sum(t_["fits_found"] for t_ in fit_), f_need, mj["f_max"],
                                   (t15b.get("t15h") or {}).get("neutrinos"), entry)
    if t2["reaches"]:
        n_row = entry("trade", "type II from the 10 + 126 sum rule at M_I reaches the PMNS data (Part T15)")
    elif not fit_:
        n_row = entry("open", lead + f"; types I and I + II not reached (best chi^2 {t1['chi2_min']:.0f}, {t12['chi2_min']:.0f})")
    elif run_ratio > lift_max:
        n_row = entry("fail", lead + f"; the fits need f_3(M_I) >= {f_need:.2f} (M_R = 2 f v_R), and f stays perturbative"
                                     f" to M_GUT only below {mj['f_max']:.2f} (theory/ps15_majorana.py): v_R >="
                                     f" {run_floor:.0e} GeV, {run_ratio:.0f} times the chain's, beyond its thresholds"
                                     f" (x{lift_max:.0f})")
    elif run_ratio > 1 and not run_rows and via:
        n_row = via
    elif run_ratio > 1 and not run_rows:
        n_row = entry("open", lead + f"; {sum(t_['fits_found'] for t_ in fit_)} type I (+ II) fits reach the data, but they"
                                     f" need f_3(M_I) >= {f_need:.2f} (M_R = 2 f v_R) and f stays perturbative to M_GUT only"
                                     f" below {mj['f_max']:.2f} (16 pi^2 df/dt = 17 f^3 - gauge, theory/ps15_majorana.py):"
                                     f" Y126 non-perturbative between M_I and M_GUT, or v_R >= {run_floor:.0e} GeV,"
                                     f" {run_ratio:.1f} times the chain's, which only thresholds (up to x{lift_max:.0f})"
                                     " could supply; no (15,2,2) mass of Part T15b's scan reaches it with |lambda| <= 1")
    elif vr_["floor_ratio"] > lift_max:
        n_row = entry("fail", lead + f"; a perturbative Y126,3 needs v_R >= {vr_['floor']:.0e} GeV, {vr_['floor_ratio']:.0f}"
                                     f" times the chain's, beyond its thresholds (x{lift_max:.0f})")
    elif vr_["floor_ratio"] > 1 and win:
        w0, w1 = win[0], win[-1]
        span = f"{w0['r']:.0f}" if w0 is w1 else f"{w0['r']:.0f}-{w1['r']:.0f}"
        n_row = entry("trade", lead + f"; with the (15,2,2) at M_15 = {span} M_I (an unknown, Part T15b) the chain's v_R"
                                      f" clears the fits' floor; at the working point (M_15 = {wp['r']:.0f} M_I, v_R ="
                                      f" {wp['v_R']:.1e} GeV) the doublet mixing needs lambda = {wp['neutrino']['lambda']:.2f}"
                                      f" (box {t15b['lambda_max']:.0f})")
    elif vr_["floor_ratio"] > 1:
        n_row = entry("open", lead + f"; the fits need v_R >= {vr_['floor']:.0e} GeV, {vr_['floor_ratio']:.1f} times the"
                                     f" chain's: only thresholds (up to x{lift_max:.0f}) could supply it")
    else:
        f_txt = ("any 126 share" if vr_["f_max_range"][1] >= 1 else
                 f"a light-Higgs 126 share f <= {vr_['f_max_range'][1]:.1e} (the best fit)")
        n_ = sum(t_["fits_found"] for t_ in fit_)
        n_row = entry("trade", lead + f"; {n_} type I (+ II) fits ({t12['unknowns']} unknowns, {t12['data_points']} data)"
                                      f" reach the data, and with M_R = Y126 v_R they fit the chain's own v_R ="
                                      f" {vr_['v_R_chain']:.0e} GeV for {f_txt}; the potential that would fix f is not computed")
    # leptogenesis (the B - L ceiling M_1 <= 2 sqrt(4 pi) M_I/g_R)
    lg_ = bau["leptogenesis"]
    m1_full, m1_nat = min(r_["M1_min"] for r_ in lg_["rows"]), lg_["M1_min_natural"][0]
    m_c = m_r_ceiling(two)
    cap = f"M_1 <= 2 sqrt(4 pi) M_I/g_R = {m_c:.0e} GeV"
    a_row = (entry("fail", cap + f" is below even the full-efficiency bound {m1_full:.0e} GeV") if m_c < m1_full else
             entry("open", cap + f" needs weak washout: the natural range needs M_1 >= {m1_nat:.0e} GeV") if m_c < m1_nat else
             entry("trade", cap + f" covers the natural range (M_1 >= {m1_nat:.0e} GeV); M_1 itself is unknown"))
    pq_ = dm["pq"]
    sg_ = pq_["singlet"]["sigma 10 10"]
    td = t15b.get("t15d") or {}
    pqq_ = td.get("pq_quality")
    t_row = entry("trade", f"an axion from a PQ singlet (sigma 10 10: f_a = {sg_['f_a_over_v_sigma']:.2f} v_sigma >= 1e8 GeV,"
                           " a new unknown)" + (f"; PQ quality needs PQ breaking absent below dimension {pqq_['rows'][0]['n_min']}"
                                               " (Part T15d)" if pqq_ else "")
                  + f"; the minimal PQ content's axion has f_a <= {pq_['minimal']['f_a_max']:.0f} GeV (visible, excluded: Part V2)")
    ax_txt = (f"the axion cannot be it: after inflation N_DW = {min(v_['N_DW_eff'] for v_ in pq_['singlet'].values())} leaves"
              f" stable domain walls, before it isocurvature with the plateau (H_I = {pq_['H_I'][0]:.0e} GeV) allows at"
              f" most {pq_['axion_dm_allowed_fraction']:.0e} of Omega_c (Part V2)")
    sp_ = td.get("splitting")
    qi_ = t15b.get("t15i") or {}
    d_row = entry("trade", f"the inert doublet of a scalar 16 (R-odd), gauge interactions only, freezes out to all of Omega_c"
                           f" at M = {dm['PS15_candidate']['M_GeV']:.0f} GeV (Part AA3): a predicted mass for an assumed field"
                           + (f"; with its quartics (Part T15i) {qi_['M_dd'][0]:.0f}-{qi_['M_dd'][1]:.0f} GeV, LZ needing"
                              f" |lambda_L| < {qi_['lambda_L_cap'][0][1]:.3f}" if qi_.get("M_dd") else "")
                           + (f"; its neutral splitting needs k126 k10^2 >= {sp_['k_product_min']:.0e} for direct detection"
                              " (Part T15d)" if sp_ else "") + "; " + ax_txt)
    stab = wp["stabilizable"] if wp else s10["vacuum"]["rows"][CHAIN]["stabilizable"]
    v_row = (entry("trade", f"M_I = {m_i:.1e} GeV below mu_0 = {s10['vacuum']['mu0']:.1e} GeV: a scalar threshold of unknown"
                            " size can stabilize the vacuum (Part T6)") if stab else
             entry("open", f"metastable between mu_0 and M_I = {m_i:.1e} GeV"))
    row = {
        "U": entry("trade" if two["consistent"] else "fail",
                   f"M_I = {m_i:.1e}, M_GUT = {two['M_GUT']:.1e} GeV solve the three couplings (three unknowns, no prediction)"),
        "B": entry("trade", "the 10 + 126 sum rule imposes no b-tau equality: c1, c2 absorb it ((m_b - m_tau)/m_b"
                            f" = {t2['b_tau_mismatch']:+.2f} at M_I, Part T15)"),
        "H": entry("open", f"lambda(M_I) = 0 would give m_h = {two['m_h_lambda_MI_zero']:.2f} GeV ({pull_h:+.1f} sigma), but the"
                           " theory does not impose it: the heavy scalar shifts lambda at M_I by an unknown amount (Part T6)",
                   abs(pull_h)),
        "N": n_row,
        "P": entry("pass" if two["tau_p_allowed"] else "fail",
                   f"p -> e+ pi0 in {two['tau_p_years']:.0e} years against {pdk['limit_e_pi0']:.1e}"),
        "A": a_row, "T": t_row, "V": v_row, "D": d_row,
        "F": entry("trade" if sr["reaches"] else "fail",
                   "M_e = c1 M_d + c2 M_u at M_I (the (15,2,2) lets the doublets mix, Part T15) reaches the lepton masses"
                   + ("" if sr["reaches"] else f" only within {100 * sr['worst_rel_miss']:.0f} %") + " (8 unknowns, 3 masses)")}
    if t15b.get("t15g"):
        row["H"], row["V"] = vacuum_condition_entries(t15b["t15g"], entry)
    if t15b.get("t15h") and t15b["t15h"].get("viable"):
        row["P"] = proton_potential_entry(t15b["t15h"], entry)
    threshold_neutrino_notes(row)
    conditions = {"U": "gauge unification", "B": "b-tau unification", "H": "Higgs mass", "N": "neutrino masses",
                  "P": "proton decay", "A": "baryon asymmetry", "T": "strong CP", "V": "vacuum stability",
                  "D": "dark matter", "F": "fermion masses"}
    verdict = {s_: [c for c, e in row.items() if e["status"] == s_] for s_ in ("fail", "trade", "pass", "open")}
    return {"majorana": dict(mj, run_floor=run_floor, run_ratio=run_ratio, f_need=f_need),
            "rows": {HYPOTHESIS: row}, "conditions": conditions, "verdict": verdict,
            "survivors": [HYPOTHESIS] if not verdict["fail"] else [], "closest_chains": [CHAIN],
            "working_points": working, "chain_higgs": {CHAIN: {"m_h": two["m_h_lambda_MI_zero"], "sigma": sig_h,
                                                               "pull": pull_h, "M_I": m_i}}}


def ledger_ps15(score: Dict[str, Any], s10y: Dict[str, Any], scp: Dict[str, Any], bau: Dict[str, Any],
                anom: Dict[str, Any], t15b: Dict[str, Any]) -> Dict[str, Any]:
    """Part Z for this hypothesis: every free number of the SM plus cosmology with the status its stage computed."""
    row = score["rows"][HYPOTHESIS]
    two = score["working_points"].get(CHAIN) or {}
    st_ = {"trade": "traded", "pass": "related"}
    fam = anom["so10_families"]["allowed"]
    hg = ((t15b.get("t15d") or {}).get("higgs") or {})
    rows = [
        ("hypercharges and electric charge", "5 per family", "calculated",
         "anomaly cancellation plus Yukawas fix them uniquely; charge is quantized (Part R, exact)"),
        ("number of families", "1 integer", "calculated" if len(fam) == 1 else ("bounded" if fam else "open"),
         "SO(10): anomaly-free for any number; " + (f"{fam[0]} to {fam[-1]} families keep the SO(10) coupling asymptotically"
                                                    " free with the chain's scalars and allow CKM CP violation (Part R)"
                                                    if fam else "no number allowed (Part R)")),
        ("gauge couplings", "3", "traded",
         f"the three fix M_I = {two.get('M_I', math.nan):.1e}, M_GUT = {two.get('M_GUT', math.nan):.1e} GeV and alpha_GUT (Part T)"),
        ("weak mixing angle at unification", "1", "calculated", "sin^2 theta_W = 3/8 from the 16 (Part T1, exact)"),
        ("Higgs mass", "1", "bounded", row["H"]["detail"]) if row["H"].get("joint") else
        ("Higgs mass", "1", "open",
         (f"the measured mass needs lambda_SM(M_I) = {hg['lambda_SM_at_MI']:+.4f}; the tree threshold lambda_H -"
          " lambda_HS^2/lambda_S has three unfixed quartics (Part T15d)") if hg else "no condition fixes lambda at M_I (Part T6)"),
        ("Higgs vacuum value", "1", "input", "from G_F"),
        ("quark masses", "6", "input", "run to every scale (Part B)"),
        ("quark mixing (CKM)", "4", "input",
         "no texture of SO(10)'s symmetric couplings predicts it; abelian flavour symmetries with up to three Higgs fields"
         " are excluded (sims/so10_flavour.py, Parts D-F)"),
        ("charged-lepton masses", "3", "traded" if s10y[CHAIN]["reaches"] else "open",
         "the 10 + 126 sum rule at M_I reaches them with 8 unknowns (Part T15)"),
        ("neutrino masses and mixing", "7-9", st_.get(row["N"]["status"], "open"), row["N"]["detail"]),
        ("strong CP angle", "1", st_.get(row["T"]["status"], "bounded"),
         f"|theta-bar| < {scp['bound']['theta_max']:.1e} (Part O); " + row["T"]["detail"]),
        ("dark-matter density", "1", st_.get(row["D"]["status"], "open"), row["D"]["detail"]),
        ("baryon asymmetry", "1", st_.get(row["A"]["status"], "open"),
         f"leptogenesis needs M_1 >= {bau['leptogenesis']['rows'][0]['M1_min']:.0e} GeV (Part S); " + row["A"]["detail"]),
        ("cosmological constant", "1", "open", "Omega_Lambda follows from flatness; rho_Lambda is not calculated"),
        ("Newton's constant", "1", "input", "M_P is calculated from it (Part H1)"),
    ]
    counts: Dict[str, int] = {}
    for r_ in rows:
        counts[r_[2]] = counts.get(r_[2], 0) + 1
    return {"chain": CHAIN, "rows": [{"quantity": a_, "count": b_, "status": c_, "how": d_} for a_, b_, c_, d_ in rows],
            "counts": counts}


def self_checks_ps15(res: Dict[str, Any], steps: int) -> List[Tuple[str, bool, str]]:
    """The checks of so10_flavour that validate a routine this hypothesis uses (the same code, the same tolerances)."""
    tol = num("check_rel_tol")
    checks: List[Tuple[str, bool, str]] = []

    def add(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))
    flav, cosmo, crit, s10 = res["flavour"], res["cosmology"], res["criticality"], res["so10"]
    mj = res["scorecard"]["majorana"]
    add("The Majorana coupling's ceiling is converged (RK4 steps doubled, relative to check_rel_tol)",
        abs(mj["f_max"] - mj["f_max_2n"]) <= tol * mj["f_max"],
        f"f_max {mj['f_max']:.6f}, {abs(mj['f_max'] - mj['f_max_2n']):.1e}")
    b0, b1 = qcd_beta(5)
    add("QCD beta coefficients from Casimirs: b0(nf=5) = 23/3, b1(nf=5) = 116/3", b0 == Fr(23, 3) and b1 == Fr(116, 3),
        f"b0 = {b0}, b1 = {b1}")
    g0, g1 = qcd_gamma_m(5)
    add("Quark-mass anomalous dimension: g0 = 4, g1(nf=5) = 202/3 - 100/9", g0 == 4 and g1 == Fr(202, 3) - Fr(100, 9),
        f"g0 = {g0}, g1 = {g1}")
    bsm = sm_gauge_b()
    add("SM gauge b_i from field content = (41/10, -19/6, -7)", bsm == (Fr(41, 10), Fr(-19, 6), Fr(-7)),
        f"b = {tuple(str(b) for b in bsm)}")
    cy = top_yukawa_gauge_coeffs()
    add("Top-Yukawa gauge coefficients from Casimirs = (17/20, 9/4, 8)", cy == (Fr(17, 20), Fr(9, 4), Fr(8)),
        f"c = {tuple(str(c) for c in cy)}")
    mt = flav["runner"].mt_msbar
    fine = FlavourRunner(_float_inputs(), 2 * steps).ratios_at([mt])
    worst_rg = max(abs(fine[mt][k] / flav["ratios"][mt][k] - 1) for k in ("r_uc", "r_ct", "r_ds", "r_sb"))
    add("RG running converged (step count doubled)", worst_rg < num("check_rg_tol"), f"max rel change {worst_rg:.1e}")
    add("Romberg quadrature of the age converged",
        cosmo["romberg_error"] <= Decimal(NUMERICS["romberg_rel_tol"]) * cosmo["age_integral"],
        f"{cosmo['romberg_levels']} levels, error {float(cosmo['romberg_error']):.1e}")
    rel = abs(cosmo["age_float_check_Gyr"] / float(cosmo["age_Gyr"]) - 1)
    add("Age agrees with an independent float quadrature in ln a", rel < num("check_age_tol"), f"rel diff {rel:.1e}")
    add("Flatness holds exactly", cosmo["Omega_r"] + cosmo["Omega_m"] + cosmo["Omega_Lambda"] == 1)
    bl = so10_yukawa_bilinears()
    fm = bl["forms"]
    add("SO(10) spinors: Clifford algebra, 32 = 16 + 16bar, and the 16 x 16 bilinears: 10 symmetric (k = 1), 120"
        " antisymmetric (k = 3), 126 symmetric (k = 5): the Yukawa matrices of the 10 and 126 are symmetric (exact, mod p)",
        bl["clifford"] and bl["chirality_diagonal"] and bl["dim_16"] == 16 and fm["10"]["symmetric"]
        and fm["10"]["independent"] == 10 and fm["120"]["antisymmetric"] and fm["126 + 126bar"]["symmetric"]
        and fm["126 + 126bar"]["independent"] == 126 and bl["symmetric_total"] == bl["symmetric_space"],
        f"10: {fm['10']['independent']}, 126: {fm['126 + 126bar']['independent']}, symmetric span {bl['symmetric_total']}")
    fb = so10_family_bound(SO10_CHAIN_SCALARS)
    add("SO(10) group theory from weights: T(16) = 2, T(45) = 8 = C2(adjoint), T(10) = 1, the 16's cubic anomaly vanishes",
        fb["T16"] == 2 and fb["T45"] == 8 and so10_decomposition_index(10)[0] == 1 and fb["cubic_anomaly_16"] == 0,
        f"T16 = {fb['T16']}, T45 = {fb['T45']}")
    k16 = 16 * math.pi ** 2
    hr = sm_higgs_rhs()
    gn = float(GUT_NORM)
    got_l = [hr([0, 0, 0, 1, 0, 0, 0], 6)[6] * k16, hr([0, 0, 0, 0, 0, 0, 1], 6)[6] * k16,
             hr([0, 1, 0, 0, 0, 0, 0], 6)[6] * k16, hr([1 / math.sqrt(gn), 0, 0, 0, 0, 0, 0], 6)[6] * k16]
    add("SM beta_lambda coefficients: -12 y_t^4, 12 lambda^2, (9/4) g^4, (3/4) g'^4",
        all(abs(a - b) < tol for a, b in zip(got_l, [-12, 12, 9 / 4, 3 / 4])), ", ".join(f"{a:.4f}" for a in got_l))
    lam_terms = {tuple(p): a for a, *p in LAMBDA_2L}
    conv = [2 * lam_terms[(3, 0, 0, 0, 0)], 2 * lam_terms[(1, 0, 0, 0, 2)] / GUT_NORM ** 2,
            2 * lam_terms[(0, 0, 0, 0, 3)] / GUT_NORM ** 3, 2 * lam_terms[(2, 0, 0, 0, 1)] / GUT_NORM,
            2 * lam_terms[(0, 1, 0, 1, 1)] / GUT_NORM]
    add("Two-loop beta_lambda coefficients agree with the hypercharge-normalized literature form",
        conv == [Fr(-312), Fr(629, 24), Fr(-379, 48), Fr(36), Fr(21, 2)], " ".join(str(v_) for v_ in conv))
    bz = crit["buttazzo"]
    tol_l = num("check_lit_tol")
    add("Three-loop RGEs: Buttazzo et al.'s couplings at M_t reproduce their Planck-scale values (two loops must miss)",
        bz["dev_3L"] < tol_l < bz["dev_2L"], f"max dev {bz['dev_3L']:.1e} at 3 loops, {bz['dev_2L']:.1e} at 2")
    qc = crit["qcd_checks"]
    add("Four-loop QCD beta function: RunDec's alpha_s(M_b) (7 digits) and alpha_s(1 GeV) at 3, 4 loops",
        qc["dev_alpha_Mb"] < tol_l / 10 and qc["dev_alpha_1GeV"] < tol_l / 2,
        f"alpha_s(M_b) = {qc['alpha_Mb_4L']:.7f}, alpha_s(1 GeV) = {qc['alpha_1GeV_4L']:.4f}")
    add("Four-loop mass anomalous dimension = Chetyrkin's numerical form; B4; decoupling inverted exactly",
        qc["dev_gamma"] < tol_l / 10 and qc["dev_B4"] < num("check_lit_b4_tol") and qc["dev_roundtrip"] < tol,
        f"max rel dev {qc['dev_gamma']:.1e}, B4 dev {qc['dev_B4']:.1e}")
    sm_ = crit["smdr"]
    add("This script's own matching = SMDR's at its reference point, within Buttazzo et al.'s theory errors",
        abs(sm_["lambda"]) < bz["lambda_th"] and abs(sm_["y_t"]) < bz["yt_th"], f"lambda {sm_['lambda']:+.1e}, y_t {sm_['y_t']:+.1e}")
    xn = _float_inputs()
    worst_p = 0.0
    for o in NU_ORDERINGS:
        q_ = nu_params(xn, o)
        back_ = pmns_angles(pmns(q_["s12sq"], q_["s13sq"], q_["s23sq"], q_["delta"]))
        worst_p = max(worst_p, *(abs(back_[k] / q_[k] - 1) for k in ("s12sq", "s13sq", "s23sq", "delta")))
    add("PMNS matrix: angles and delta recovered exactly from the matrix built from them", worst_p < tol,
        f"max rel diff {worst_p:.1e}")
    pr_ = LITERATURE["proton_decay_d6"]["value"]["printed_exponents"]
    worst_q = max(abs(a_ - float(Fr(b_))) for o_ in ("S1", "S2") for a_, b_ in zip(proton_exponents("SM", o_), pr_["SM"][o_]))
    ell_ok = all([-g_ / 4 for g_ in operator_gamma("SM", o_)] == [Fr(v_) for v_ in LITERATURE["proton_decay_d6"]["value"]["SM"][o_]]
                 for o_ in ("S1", "S2"))
    add("Proton decay: exponents -2 c_i/b_i from the script's b_i = Ellis et al.'s eq. 17; the derived anomalous dimensions"
        " (6 T_i.T_j inside each Lorentz bilinear) = their SM coefficients", worst_q < tol and ell_ok, f"max abs diff {worst_q:.1e}")
    sph_ = sphaleron_conversion(3, 1)
    add("Sphaleron conversion: B/(B - L) = 28/79 and L/(B - L) = -51/79 (exact, three families, one Higgs)",
        (sph_["B_over_BminusL"], sph_["L_over_BminusL"]) == (Fr(28, 79), Fr(-51, 79)))
    worst_z = 0.0
    for e_ in res["baryon_asymmetry"]["leptogenesis"]["efficiency"]:
        z_, k_ = e_["z_B"], e_["K"]
        worst_z = max(worst_z, abs(k_ / 4 * z_ ** 3 * math.exp(-z_) * (1 + math.sqrt(math.pi * z_ / 2)) - (z_ - 1)) / z_)
    add("Leptogenesis efficiency: z_B solves its freeze-out equation", worst_z < num("check_survey_tol"),
        f"max rel residual {worst_z:.1e}")
    lw = LITERATURE["w_mass_fit"]["value"]
    xr = dict(xn)
    xr.update({"M_t": float(lw["reference"]["m_t"]), "M_Z": float(lw["reference"]["M_Z"]),
               "alpha_s_MZ": float(lw["reference"]["alpha_s"]),
               "delta_alpha_had5": float(lw["reference"]["delta_alpha"]) - float(lw["delta_alpha_lept"])})
    w_ref = w_mass(xr, float(lw["reference"]["M_H"]))
    add("M_W parametrization returns M_W^0 at its reference point (transcription check)",
        abs(w_ref - float(lw["coefficients"]["MW0"])) < tol * 100, f"{w_ref:.5f} GeV")
    ls_ = LITERATURE["sin2_eff_fit"]["value"]
    xs_ = dict(xn)
    xs_.update({"M_t": float(ls_["reference"]["m_t"]), "M_Z": float(ls_["reference"]["M_Z"]),
                "alpha_s_MZ": float(ls_["reference"]["alpha_s"]),
                "delta_alpha_had5": float(ls_["reference"]["delta_alpha"]) - float(lw["delta_alpha_lept"])})
    s_ref = sin2_eff(xs_, float(ls_["reference"]["M_H"]))
    add("sin^2 theta_eff parametrization returns s0 at its reference point (transcription check)",
        abs(s_ref - float(ls_["coefficients"]["s0"])) < tol * 100, f"{s_ref:.7f}")
    cl_ = res["closed_cosmology"]["age_with_all_dm_Gyr"]
    add("Part X with all of Omega_c reproduces Part A's age (the same Friedmann equation)",
        abs(cl_ / float(cosmo["age_Gyr"]) - 1) < num("check_axion_tol") / 10, f"{cl_:.3f} against {float(cosmo['age_Gyr']):.3f} Gyr")
    idx_ok = all(so10_decomposition_index(r_) == [Fr(SO10_INDEX[r_])] * 3 for r_ in SO10_TO_PS)
    add("SO(10) -> Pati-Salam decompositions of 10, 126, 210: component indices add up to the SO(10) index under every factor",
        idx_ok, ", ".join(f"{r_}: {SO10_INDEX[r_]}" for r_ in SO10_TO_PS))
    c126_ = so10_126_coefficients()
    add("126: the self-dual basis is self-dual, (10,3,1) and (10bar,1,3) do not mix, every D-even invariant is equal on them",
        max(c126_["selfdual_dev"], c126_["p3_mixing"], c126_["d_even_dev"]) < tol)
    mt_ = [[complex(2, 0), complex(1, 1), complex(0, 2)], [complex(1, -1), complex(3, 0), complex(1, 0)],
           [complex(0, -2), complex(1, 0), complex(1, 0)]]
    ev_ = _herm3_eigvals(mt_)
    add("Closed-form 3x3 Hermitian eigenvalues: trace preserved and every eigenvector satisfies A v = lambda v",
        abs(sum(ev_) - 6) < tol and all(max(abs(sum(mt_[i][k] * v_[k] for k in range(3)) - e_ * v_[i]) for i in range(3)) < tol
                                        for e_ in ev_ for v_ in [_herm3_eigvec(mt_, e_)]))
    mrc = matrix_rge_checks(int(num("potential_seed")))
    add("Matrix Yukawa RGE of the SM = the general one-loop formula written over every component", mrc["SM"] < tol,
        f"max rel dev {mrc['SM']:.1e}")
    vc_ok = all(vector_threshold_constants(so10_chains()[CHAIN])["M_GUT"][i_] == (10 - 2) - _rep_info(g_, {"SU4": 15, "SU2": 3}[g_])[1]
                for i_, g_ in enumerate(so10_chains()[CHAIN]["groups"]))
    add("MS-bar vector thresholds: the broken generators' Dynkin indices equal C2(SO(10)) - C2(H_i) for every factor", vc_ok)
    dev_d = so10_dirac_identity(int(num("potential_seed")))
    add("SO(10) 10 + 126: the sum rule M_e = c1 M_d + c2 M_u and M_D = M_u + (3 + c1)/c2 (M_d - M_e) hold exactly at a random point",
        dev_d < tol, f"max rel dev {dev_d:.1e}")
    sm_c1, sm_c2 = sm_as_chain()
    add("SO(10) chains: the general two-loop formula on the SM content = sm_gauge_b, sm_two_loop_b",
        sm_c1 == list(sm_gauge_b()) and sm_c2 == sm_two_loop_b())
    worst_tab = max(abs(dm_relic_mass(n_, float(LITERATURE["minimal_dm"]["value"]["Omega_h2"]))["M_GeV"]
                        / (float(LITERATURE["minimal_dm"]["value"][k_]) * 1000) - 1)
                    for n_, k_ in zip(DM_CANDIDATES, ("fermion_doublet_TeV", "fermion_triplet_TeV", "scalar_doublet_TeV")))
    add("AA3: freeze-out from CFS eqs. 11-13 reproduces their table-1 masses at their Omega h^2",
        worst_tab < num("check_axion_tol"), f"max rel dev {worst_tab:.3f}")
    pq_c = res["dark_matter"]["pq"]
    iso_dev = abs(pq_c["H_I_bound_coefficient"] / float(LITERATURE["isocurvature_bound"]["value"]["H_I_coefficient_GeV"]) - 1)
    fpq_dev = abs(pq_c["minimal"]["f_PQ_max"] / pq_c["minimal"]["f_PQ_formula"] - 1)
    add("V2: the orthogonalized PQ current of the minimal content is 4 v sin(b) cos(b); the isocurvature bound reproduces"
        " Di Luzio et al.'s eq. 189 coefficient", fpq_dev < tol * 100 and iso_dev < num("check_axion_tol"),
        f"f_PQ {fpq_dev:.1e}, eq. 189 {iso_dev:.3f}")
    t15b = res["so10_ps15_scan"]
    if t15b.get("mixing"):
        mx_, et_ = t15b["mixing"], t15b["eta"]
        add("T15c: the two 10* 126bar 126 126bar contractions are Pati-Salam invariant, PQ-neutral, and mix the doublets with"
            " Clebsch sqrt3/2; chi chi 10 fixes q_chi = 1, R-parity forbids psi chi 10, the centre forbids (H^dag chi)^2",
            mx_["invariance_dev"] < tol and mx_["pq_charge"] == 0 and abs(mx_["clebsch"] - mx_["exact"]) < tol
            and et_["q_chi"] == 1 and et_["psi_chi_10_R"] == -1 and not et_["splitting_renormalizable"],
            f"invariance {mx_['invariance_dev']:.1e}, c = {mx_['clebsch']:.6f}")
    if t15b.get("rows"):
        dev15 = max(t15b["edge_check"], t15b["tau_edge_check"])
        add("T15b: the stepped running (and the proton operators' running) at M_15 = M_I equals the chain",
            dev15 < num("check_survey_tol"), f"max rel dev {dev15:.1e}")
    g15c = t15b.get("t15g")
    if g15c:
        dev_b = abs(g15c["m_h_bound"] / res["scorecard"]["chain_higgs"][CHAIN]["m_h"] - 1)
        add("T15g: on random two-field potentials the two-vev stationary point is a minimum exactly when"
            " lambda_H - lambda_HS^2/(4 lambda_S) > 0, which is the valley's h^4 coefficient; the m_h bound"
            " (lambda_SM(M_I) = 0 by bisection) equals Part U's m_h(lambda(M_I) = 0)",
            g15c["hessian_agree"] == g15c["draws"] and g15c["valley_dev"] < tol * 100 and dev_b < num("check_survey_tol") * 10,
            f"{g15c['hessian_agree']}/{g15c['draws']} agree, valley {g15c['valley_dev']:.0e}, bound {dev_b:.0e}")
    h15c = t15b.get("t15h")
    if h15c and h15c.get("viable"):
        add("T15h: the (15,2,2) light condition holds at every kept point, and the leading-log responses the scan"
            " uses are linear (a full two-loop solve at the opposite sign)",
            h15c["light15"]["residual"] < tol and h15c["nonlinearity"] < num("t15h_linear_tol"),
            f"residual {h15c['light15']['residual']:.0e}, nonlinearity {h15c['nonlinearity']:.2f}")
    i15c = t15b.get("t15i")
    if i15c:
        dev_g, su2_dev, fac_ok = inert_quartic_check(i15c["M_gauge"])
        add("T15i: Hambye et al.'s eq. 32 averaged over H0, A0, H+, H- is their eq. 25, and the sim's CFS sigma v is twice"
            " it (the normalization the quartic term takes); eq. 34 averaged equals the SU(2) contraction of lambda_3"
            " |H|^2 |eta|^2 + lambda_4 |H^dag eta|^2 / 8; 4 |<T->|^2 gives CFS's n^2 - 1 for n = 3, 5, 7 and 4 for the doublet",
            dev_g < tol and su2_dev < tol and fac_ok, f"gauge {dev_g:.0e}, quartic {su2_dev:.0e}")
    pa_ = LITERATURE["proton_decay_AL_two_loop"]["value"]["printed_exponents"]
    add("A_L at two loops: one gamma_1 (Nihei-Arafune) with the script's QCD beta gives their printed exponents"
        " for n_f = 4 and 5 exactly, and the leading one is Part Q's 2 c_3/b0",
        all(proton_al_exponents(int(nf_)) == (Fr(2, 1) / qcd_beta(int(nf_))[0], Fr(v_)) for nf_, v_ in pa_.items()),
        f"A_L = {res['proton_decay']['A_L']:.4f} (one loop {res['proton_decay']['A_L_one_loop']:.4f})")
    nu_dev = so10_nu_sum_check(_float_inputs(), int(num("potential_seed")) + 13, int(num("nu_sum_check_draws")))
    add("Part Q1b: Nath-Fileviez Perez's eq. 22 with random symmetric-Yukawa mixings (V_DE, V_EN, five phase matrices,"
        " k1, k2) gives the closed forms: nubar K+ needs only k1, |V_ud| and |V_us|, no cross term; nubar pi+ is eq. 549",
        nu_dev < tol, f"max rel dev {nu_dev:.1e}")
    two = s10["chains"][CHAIN]["loop2"]
    add("PS+15 at two loops: the solved M_I, M_GUT and alpha_GUT satisfy the matching conditions", two["consistent"]
        and two["residual"] < num("unif_tol") * 100, f"residual {two['residual']:.1e}")
    _TRACE["stage"] = None
    lin = model_lineage()
    add("Model graph: every stage registered, acyclic, and run in dependency order",
        lin["registered"] and lin["acyclic"] and lin["in_order"],
        f"{len(lin['order'])} stages, {sum(len(u) for u in lin['uses'].values())} edges")
    res["lineage"] = lin
    return checks


def run_unified(prec: int | None = None) -> Dict[str, Any]:
    prec = int(prec or NUMERICS["precision_digits"])
    steps = int(NUMERICS["rg_steps_per_efold"])
    _TRACE.update(stage=None, inputs={}, uses={}, keys={})
    cosmo = _stage("cosmology", lambda: run_cosmology(prec))
    flav = _stage("flavour", lambda: flavour_core(steps))
    planck = _stage("planck_units", planck_units)
    crit = _stage("criticality", lambda: sm_criticality(planck["E_P_GeV"]))
    scp = _stage("strong_cp", strong_cp_core)
    nus = _stage("neutrinos", lambda: neutrinos(cosmo, flav, {}, planck))
    pdk = _stage("proton_decay", lambda: proton_core(flav))
    anom = _stage("anomalies", anomaly_constraints)
    bau = _stage("baryon_asymmetry", lambda: baryon_asymmetry(cosmo, flav, nus, planck))
    s10 = _stage("so10", lambda: so10_ps15(flav, scp, bau, pdk, crit))
    s10y = _stage("so10_yukawa", lambda: so10_yukawa_ps15(flav, s10))
    t15b = _stage("so10_ps15_scan", lambda: so10_ps15_scan(s10, s10y, flav, scp, planck, bau, pdk, crit))
    dm = _stage("dark_matter", lambda: dark_matter_ps15(scp, s10, planck, bau, t15b))
    mw = _stage("w_mass", lambda: {**w_mass_test(crit), "z_pole": sin2_eff_test(crit)})
    score = _stage("scorecard", lambda: scorecard_ps15(crit, pdk, bau, s10, dm, s10y, t15b))
    gchi = _stage("global_chi2", lambda: global_chi2(score, None, s10, s10y, pdk, mw))
    closed = _stage("closed_cosmology", lambda: closed_cosmology(cosmo, dm, nus, CHAIN))
    ledger = _stage("ledger", lambda: ledger_ps15(score, s10y, scp, bau, anom, t15b))
    res = {"cosmology": cosmo, "flavour": flav, "planck": planck, "criticality": crit, "strong_cp": scp, "neutrinos": nus,
           "proton_decay": pdk, "anomalies": anom, "baryon_asymmetry": bau, "so10": s10, "so10_yukawa": s10y,
           "so10_ps15_scan": t15b, "dark_matter": dm, "w_mass": mw, "scorecard": score, "global_chi2": gchi,
           "closed_cosmology": closed, "ledger": ledger, "changed_inputs": dict(_TRACE.get("set", {})), "precision": prec}
    _TRACE["stage"] = "self_checks"
    _TRACE["inputs"].setdefault("self_checks", set())
    res["checks"] = self_checks_ps15(res, steps)
    return res


def report_unified(res: Dict[str, Any]) -> str:
    out: List[str] = []
    w = out.append
    bar = "=" * 78
    cos, s10, t15b = res["cosmology"], res["so10"], res["so10_ps15_scan"]
    c15 = s10["chains"][CHAIN]
    t15, o15 = c15["loop2"], res["so10_yukawa"][CHAIN]
    sc_, gc_, lg_ = res["scorecard"], res["global_chi2"], res["ledger"]
    wp = t15b.get("working_point") or {}
    dm, pdk = res["dark_matter"], res["proton_decay"]
    w(bar)
    w(f"STUR Physics Lab, {VERSION}: nothing tuned, nothing fitted")
    w(bar)
    w(f"Inputs: {len(INPUTS)} measured or defined constants (INPUTS). Comparisons: {len(COMPARISONS)} measured results,"
      " never used in a calculation.")
    for name, val in res["changed_inputs"].items():
        w(f"  CHANGED INPUT (--set): {name} = {val} instead of {INPUTS[name]['value']}; every stage it reaches is recalculated")
    w(_wrap("The one hypothesis that fails no condition (sims/so10_flavour.py, Part U): SO(10) -> SU(4) x SU(2)_L x "
            "SU(2)_R at M_GUT -> SM at M_I, with the 126's (15,2,2) near M_I, an inert scalar doublet of a 16 as the dark "
            "matter and a PQ singlet for strong CP. Why every other route is excluded is computed in production_v2_2.py "
            "and sims/so10_flavour.py.", 0))
    w("")
    w("1. COSMOLOGY (Part A: flat Lambda-CDM, Friedmann equation)")
    w("-" * 78)
    age = float(cos["age_Gyr"])
    a_meas, a_up, _ = _comparison("age_Gyr")
    w(f"  Omega_r = {float(cos['Omega_r']):.4e}, Omega_Lambda = 1 - Omega_m - Omega_r = {float(cos['Omega_Lambda']):.6f}")
    w(f"  Age t0 = {age:.4f} Gyr +/- {cos['age_sigma_uncorrelated_Gyr']:.3f} (Planck: {a_meas} +/- {a_up} Gyr)")
    w("")
    w("2. THE CHAIN (Part T): SO(10) -> PATI-SALAM -> SM, THE (15,2,2) AT M_I")
    w("-" * 78)
    w(f"  sin^2 theta_W at unification = {s10['weinberg'].get('sin2_theta_W', Fr(3, 8))} (exact, from the 16); B - L anomaly-free"
      f" with nu^c: {all(v_ == 0 for v_ in s10['bl_anomalies_with_nu_c'].values())}")
    w("  One-loop b: " + ", ".join(str(b_) for b_ in c15["b1"]) + " (SU(4), SU(2)_L, SU(2)_R), with the inert doublet at"
      f" {dm['PS15_candidate']['M_GeV']:.0f} GeV in the SM stage.")
    w(f"  Two loops: M_I = {t15['M_I']:.2e} GeV, M_GUT = {t15['M_GUT']:.2e} GeV, 1/alpha_GUT = {1 / t15['alpha_GUT']:.2f}"
      f" (one loop: {c15['loop1']['M_I']:.1e}, {c15['loop1']['M_GUT']:.1e}; tree matching:"
      f" {c15['loop2_tree_matching']['M_I']:.2e}, {c15['loop2_tree_matching']['M_GUT']:.2e}).")
    th_ = s10["thresholds"][CHAIN]
    w(f"  Thresholds (Part T7, |delta| <= {th_['band']:.0f} in 1/alpha, {th_['corners']} corners): M_I {th_['M_I'][0]:.1e}-"
      f"{th_['M_I'][1]:.1e} GeV, M_GUT {th_['M_GUT'][0]:.1e}-{th_['M_GUT'][1]:.1e} GeV, tau_p {th_['tau_p'][0]:.0e}-"
      f"{th_['tau_p'][1]:.0e} yr; the proton verdict {'can' if th_['proton_flips'] else 'cannot'} flip.")
    vac = s10["vacuum"]
    w(f"  Vacuum (Part T6): lambda_SM turns negative at mu_0 = {vac['mu0']:.1e} GeV; at M_I lambda_SM ="
      f" {vac['rows'][CHAIN]['lambda_SM_at_MI']:+.4f}: " + ("a positive threshold can stabilize it." if vac["rows"][CHAIN]["stabilizable"]
                                                          else "metastable."))
    w("")
    w("3. PROTON DECAY (Part Q at the chain's scales)")
    w("-" * 78)
    w(f"  p -> e+ pi0: tau = {t15['tau_p_years']:.1e} years at M_I (working point: {wp.get('tau_p_years', math.nan):.1e}),"
      f" against Super-K's {pdk['limit_e_pi0']:.1e} (A_L = {pdk['A_L']:.3f}, two loops).")
    ch_ = ((res.get("so10_ps15_scan") or {}).get("t15h") or {}).get("channels")
    if ch_:
        w(f"  With SO(10)'s (X', Y') vectors (Part Q1b); p -> nubar K+ and nubar pi+ at {ch_['ratio']['nu_K']:.0f} and"
          f" {ch_['ratio']['nu_pi']:.2f} times tau(e+ pi0), against Super-K's {ch_['limit']['nu_K']:.1e} and {ch_['limit']['nu_pi']:.1e}.")
    h15r = (res.get("so10_ps15_scan") or {}).get("t15h")
    if h15r and h15r.get("viable"):
        tq_ = h15r["tau_p_quantiles"]
        w(f"  Over the potential's GUT spectrum (Part T15h, section 5): median {tq_[1]:.1e} years ({tq_[0]:.0e}-{tq_[2]:.0e}),"
          f" {100 * h15r['frac_proton_ok']:.0f} % of viable potentials above Super-K.")
    w("")
    w("4. THE FERMION MASSES (Part Y at M_I)")
    w("-" * 78)
    ms_ = o15["masses_M_I"]
    w("  SM matrix running to M_I = " + f"{t15['M_I']:.2e} GeV: m_u,c,t = " + ", ".join(f"{m_:.3g}" for m_ in ms_["u"])
      + "; m_d,s,b = " + ", ".join(f"{m_:.3g}" for m_ in ms_["d"]) + "; m_e,mu,tau = " + ", ".join(f"{m_:.3g}" for m_ in ms_["e"]) + " GeV")
    w("  Sum rule M_e = c1 M_d + c2 M_u (8 unknowns): " + ("reaches the charged-lepton masses" if o15["reaches"] else "misses")
      + f" (worst miss {100 * o15['worst_rel_miss']:.2f} %).")
    for k_, lab in (("type2", "type II"), ("type1", "type I"), ("type12", "types I + II")):
        t_ = o15[k_]
        w(f"    {lab:<13s} best chi^2 {t_['chi2_min']:8.1f} for {t_['data_points']} data, {t_['unknowns']} unknowns; fits within"
          f" 3 sigma: {t_['fits_found']}" + (f"; M_R,3/M_I {t_['M_R_over_M_I_range'][0]:.0f}-{t_['M_R_over_M_I_range'][1]:.0f},"
                                              f" M_1 {t_['M_1_range_GeV'][0]:.1e}-{t_['M_1_range_GeV'][1]:.1e} GeV"
                                              if t_.get("M_R_over_M_I_range") else ""))
    t12 = o15["type12"]
    if t12.get("delta_deg_range"):
        w(f"    the fits leave the Dirac CP phase delta between {t12['delta_deg_range'][0]:.0f} and {t12['delta_deg_range'][1]:.0f} deg")
    v_ = o15["v_R"]
    w(f"  SO(10)'s v_R (M_R = Y126 v_R): the chain's own v_R = M_I/g_R = {v_['v_R_chain']:.1e} GeV; a perturbative Y126,3 needs"
      f" v_R >= {v_['floor']:.1e} GeV ({v_['floor_ratio']:.2f} times the chain's).")
    mj_ = res["scorecard"]["majorana"]
    w(f"  Perturbative to M_GUT, not at M_I only: Y126 = 2 f, 16 pi^2 df/dt = 17 f^3 - gauge (theory/ps15_majorana.py) keeps"
      f" f_3(M_I) <= {mj_['f_max']:.3f}, M_R,3 <= {mj_['M_R_max_over_M_I']:.2f} M_I; the fits need f_3 >= {mj_['f_need']:.2f},"
      f" so v_R >= {mj_['run_floor']:.1e} GeV ({mj_['run_ratio']:.1f} times the chain's).")
    w("")
    w("5. THE (15,2,2) AND THE POTENTIAL (Parts T15b-d)")
    w("-" * 78)
    if t15b.get("rows"):
        w("    r = M_15/M_I    M_I (GeV)   v_R (GeV)   tau_p (yr)  vacuum   lambda needed")
        for r_ in t15b["rows"]:
            nb = r_["neutrino"]
            w(f"    {r_['r']:10.1f}   {r_['M_I']:9.2e}   {r_['v_R']:9.2e}   {r_['tau_p_years']:8.1e}   "
              f"{'stab.' if r_['stabilizable'] else 'meta.':<6s}  " + (f"{nb['lambda']:.2g}" if nb else "below the fits' floor"))
        win = t15b.get("window") or []
        if win:
            w(f"  Window with |lambda| <= {t15b['lambda_max']:.0f}: r = {win[0]['r']:.0f}" + ("" if len(win) == 1 else f"-{win[-1]['r']:.0f}")
              + f"; working point r = {wp['r']:.0f}, M_I = {wp['M_I']:.2e} GeV (every row below is read there).")
        mx_ = t15b.get("mixing")
        if mx_:
            w(f"  T15c: 10* 126bar 126 126bar (PQ charge {mx_['pq_charge']}) mixes the doublets with Clebsch {mx_['clebsch']:.3f}"
              f" (sqrt3/2); invariance dev {mx_['invariance_dev']:.0e}.")
        td = t15b.get("t15d") or {}
        cp = td.get("components")
        if cp:
            for k_, v2 in cp.items():
                if isinstance(v2, str):
                    w(_wrap(v2, 4))
        if td.get("splitting"):
            sp_ = td["splitting"]
            w(f"  Inert-doublet splitting: direct detection needs k126 k10^2 >= {sp_['k_product_min']:.0e} (Part T15d).")
        if td.get("higgs"):
            hg = td["higgs"]
            w(f"  The Higgs: the measured mass needs lambda_SM(M_I) = {hg['lambda_SM_at_MI']:+.4f} at M_I = {hg['M_I']:.1e} GeV.")
        if t15b.get("t15h") and t15b["t15h"].get("viable"):
            for ln_ in report_t15h(t15b["t15h"]):
                w(ln_)
        if t15b.get("t15g"):
            for ln_ in report_t15g(t15b["t15g"]):
                w(ln_)
        if t15b.get("tuning"):
            w("  Cancellations at the working point (assumed): " + ", ".join(f"{k_} {v3:.0e}" for k_, v3 in t15b["tuning"].items()) + ".")
    w("")
    w("6. STRONG CP, THE AXION, AND THE DARK MATTER (Parts O, V2, AA3, X)")
    w("-" * 78)
    pq = dm["pq"]
    w(f"  |theta-bar| < {res['strong_cp']['bound']['theta_max']:.1e} (Part O). The minimal PQ content's axion: f_a <="
      f" {pq['minimal']['f_a_max']:.0f} GeV, " + ("excluded (visible)." if pq["minimal"]["excluded"] else "allowed."))
    for lab, v4 in pq["singlet"].items():
        w(f"    {lab:<14s} f_a = {v4['f_a_over_v_sigma']:.3f} v_sigma, N_DW = {v4['N_DW_eff']} after SO(10)'s centre")
    w(f"  Before inflation (plateau H_I = {pq['H_I'][0]:.1e}-{pq['H_I'][1]:.1e} GeV) isocurvature lets the axion be at most"
      f" {pq['axion_dm_allowed_fraction']:.0e} of the dark matter.")
    rl = dm["relic"]
    w(f"  The inert doublet of a 16 by freeze-out: all of Omega_c h^2 = {dm['Omega_c_h2']} at M = {rl['M_GeV']:.0f} GeV"
      f" (x_f = {rl['x_f']:.1f}); the chain runs with it at {dm['PS15_candidate']['M_GeV']:.0f} GeV.")
    if t15b.get("t15i"):
        for ln_ in report_t15i(t15b["t15i"]):
            w("  " + ln_[2:] if ln_.startswith("    ") else ln_)
    cc_ = res["closed_cosmology"]
    w(f"  Part X: Omega_m = {cc_['Omega_m']:.4f} (Part A's input {cc_['Omega_m_input']:.4f}), age = {cc_['age_Gyr']:.3f} Gyr,"
      f" {cc_['age_pull']:+.1f} sigma against Planck.")
    w("")
    w("7. ELECTROWEAK PRECISION (Part W)")
    w("-" * 78)
    for t_ in gc_["electroweak"]["at the measured m_h"]:
        w(f"  {t_['condition']:<16s} pull {t_['pull']:+.2f} (inputs), {t_['pull_th']:+.2f} (with the fit accuracy): {t_['detail']}")
    w("")
    w("8. THE SCORECARD (Part U) AND THE JOINT CHI^2 (Part M2)")
    w("-" * 78)
    for c, e in sc_["rows"][HYPOTHESIS].items():
        sg = f" ({e['sigma']:.1f} sigma)" if e["sigma"] is not None else ""
        w(_wrap(f"{sc_['conditions'][c]:<18s} {e['status']:<6s}{sg}: {e['detail']}", 2, 100))
    v5 = gc_["rows"][HYPOTHESIS]
    w(f"  Joint chi^2: tests {', '.join(v5['tests'])}; chi^2 = {v5['inputs']['chi2']:.3g} (inputs), {v5['theory']['chi2']:.3g}"
      f" (with theory) for {v5['theory']['dof']} degrees of freedom: {v5['theory']['n_sigma']:.1f} sigma;"
      f" hard fails: {', '.join(v5['hard_fails']) or 'none'}.")
    own_ = [t_ for t_ in v5["terms"] if t_["kind"] == "limit"]
    if own_:
        w(_wrap("Its own tests beyond the shared electroweak pair: " + "; ".join(
            f"{t_['condition']}, {t_['detail']}, a margin of {t_['margin_sigma']:.1f} sigma" for t_ in own_) + ".", 2))
    w(_wrap("RESULT: " + ("the hypothesis fails no condition; " if not sc_["verdict"]["fail"] else "it fails: "
                          + ", ".join(sc_["conditions"][c] for c in sc_["verdict"]["fail"]) + "; ")
            + f"{len(sc_['verdict']['trade'])} conditions are traded for unknowns, {len(sc_['verdict']['open'])} open, "
            f"{len(sc_['verdict']['pass'])} passed (" + ", ".join(sc_["conditions"][c] for c in sc_["verdict"]["pass"])
            + "). The Higgs and top masses now meet a bound the theory imposes; the rest is consistency, not yet"
              " prediction.", 2))
    w("")
    w("9. THE LEDGER (Part Z): EVERY FREE NUMBER")
    w("-" * 78)
    for r_ in lg_["rows"]:
        w(f"  {r_['quantity']:<34s} {r_['count']:<13s} {r_['status']}")
        w(_wrap(r_["how"], 6, 100))
    w("  Totals: " + ", ".join(f"{k} {v}" for k, v in sorted(lg_["counts"].items())))
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    for n, ok, d in res["checks"]:
        w(_wrap(f"[{'PASS' if ok else 'FAIL'}] {n}" + (f" ({d})" if d else ""), 2, 100))
    n_ok = sum(1 for _, ok, _ in res["checks"] if ok)
    w(bar)
    w(f"  {n_ok}/{len(res['checks'])} checks pass")
    w(bar)
    return "\n".join(out)



# =============================================================================
# R AND F. THE RESISTANCE PRINCIPLE AND THE FINAL STAGES
# =============================================================================
RES_GAUGE_INPUTS = ("alpha_em_inv_MZ", "s2_hat_Z", "alpha_s_MZ")     # what fixes the SO(10) chains' M_I (Part T5)
RES_HIGGS_INPUTS = ("M_t", "alpha_s_MZ", "M_W")                        # Part L's input errors
RES_CHAIN_LABELS = {"PS": "SO(10) via Pati-Salam", "PS+D": "SO(10) via Pati-Salam + D", "LR": "SO(10) via left-right",
                    "LR+D": "SO(10) via left-right + D", "PS+15": "SO(10) via PS+15"}
# Each hypothesis's failed conditions other than the Higgs mass, as Part U of sims/so10_flavour.py computes them (the
# Higgs row is the one R replaces). Not recomputed here: tests/test_resistance.py fails if this differs from that output.
RES_OTHER_FAILS = {
    "SM to M_P": ("gauge unification", "b-tau unification", "baryon asymmetry"),
    "minimal SUSY SU(5)": ("proton decay", "fermion masses"),
    "SO(10) via PS": ("fermion masses",),
    "SO(10) via PS+D": ("proton decay", "fermion masses"),
    "SO(10) via LR": ("neutrino masses",),
    "SO(10) via LR+D": ("proton decay",),
    "SO(10) via PS+15": (),
}


def res_flavour(steps: int) -> Dict[str, Any]:
    """Part B's running alone (the self-checks use it)."""
    central = FlavourRunner(_float_inputs(), steps)
    return {"runner": central, "ratios": central.ratios_at([central.mt_msbar])}


def resistance_thresholds(planck: Dict[str, Any], unif: Dict[str, Any]) -> Dict[str, Any]:
    """R1. Each hypothesis's first threshold, from its own stage; for the chains also the threshold with each gauge input
    moved by one sigma (alpha_s then moves the Higgs and the threshold together)."""
    ms = unif["M_S_for_measured_alpha"]
    rows = [{"label": "SM to M_P", "kind": "M_P", "mu": planck["E_P_GeV"], "shifted": {}, "ln_sigma": 0.0},
            {"label": "minimal SUSY SU(5)", "kind": "M_S", "mu": ms["M_S_GeV"], "shifted": {}, "ln_sigma": ms["ln_sigma"]}]
    x0 = _float_inputs()
    consistent = True
    for nm, ch in so10_chains().items():
        sol = solve_chain(ch, x0, 2)
        consistent = consistent and sol["consistent"]
        shifted = {n_: solve_chain(ch, _float_inputs({n_: inp(n_) + sig(n_)}), 2)["M_I"] for n_ in RES_GAUGE_INPUTS}
        rows.append({"label": f"SO(10) via {nm}", "chain": nm, "kind": "M_I", "mu": sol["M_I"], "shifted": shifted,
                     "ln_sigma": 0.0})
    return {"rows": rows, "consistent": consistent}


def _res_solve(crit: Dict[str, Any], task: Tuple[float, Dict[str, float] | None, int, int, int, bool]) -> float:
    mu, ov, loops, matching, qcd, anchored = task
    return predict_higgs_mass_nnlo(ov, mu, loops, crit["central"]["m_h"], matching, qcd,
                                   anchor=crit["smdr"] if anchored else None)["m_h"]


def resistance_higgs(crit: Dict[str, Any], thr: Dict[str, Any], planck: Dict[str, Any]) -> Dict[str, Any]:
    """R1 and R3. m_h from lambda(threshold) = 0 for every hypothesis, each input moved by its sigma, each ingredient
    one order lower (Part M's theory errors); then the same condition at scales spread evenly in ln mu."""
    tasks: List[Tuple[Any, ...]] = []
    plan = []
    for r_ in thr["rows"]:
        names = sorted(set(RES_HIGGS_INPUTS) | set(r_["shifted"]))
        k0 = len(tasks)
        tasks.append((r_["mu"], None, 3, 3, 4, True))
        for n_ in names:
            ov = {n_: inp(n_) + sig(n_)} if n_ in RES_HIGGS_INPUTS else None
            tasks.append((r_["shifted"].get(n_, r_["mu"]), ov, 3, 3, 4, True))
        tasks += [(r_["mu"], None, 2, 3, 4, True), (r_["mu"], None, 3, 3, 4, False), (r_["mu"], None, 3, 3, 3, True)]
        plan.append((k0, names))
    t_lo, t_hi = math.log(inp("M_t")), math.log(planck["E_P_GeV"])
    n_scan = int(num("resistance_scan_points"))
    grid = [t_lo + (t_hi - t_lo) * k_ / (n_scan - 1) for k_ in range(1, n_scan)]   # at M_t itself there is no Higgs
    k_scan = len(tasks)
    tasks += [(math.exp(t_), None, 3, 3, 4, True) for t_ in grid]
    res = _parallel_map(lambda i: _res_solve(crit, tasks[i]), len(tasks))
    rows = []
    for r_, (k0, names) in zip(thr["rows"], plan):
        c_ = res[k0]
        d_in = {n_: res[k0 + 1 + j_] - c_ for j_, n_ in enumerate(names)}
        run2, own, qcd3 = res[k0 + 1 + len(names): k0 + 4 + len(names)]
        rows.append({"label": r_["label"], "kind": r_["kind"], "mu": r_["mu"], "m_h": c_, "d_in": d_in,
                     "th": {"running": c_ - run2, "matching": c_ - own, "QCD": c_ - qcd3}, "ln_sigma": r_["ln_sigma"]})
    scan = list(zip(grid, res[k_scan:]))
    mh, mh_err, _ = _comparison("m_h")
    for r_ in rows:
        if r_["ln_sigma"]:                                   # M_S's own error (Part I) through the local slope
            (ta, ma), (tb, mb) = min(zip(scan, scan[1:]), key=lambda p_: abs((p_[0][0] + p_[1][0]) / 2 - math.log(r_["mu"])))
            r_["slope"] = (mb - ma) / (tb - ta)
            r_["d_in"]["M_S (Part I)"] = r_["slope"] * r_["ln_sigma"]
        r_["s_in"] = math.sqrt(sum(v_ ** 2 for v_ in r_["d_in"].values()))
        r_["s_th"] = math.sqrt(sum(v_ ** 2 for v_ in r_["th"].values()))
        r_["sig_in"] = math.hypot(r_["s_in"], mh_err)
        r_["sig_th"] = math.sqrt(r_["s_in"] ** 2 + r_["s_th"] ** 2 + mh_err ** 2)
        r_["pull_in"] = (r_["m_h"] - mh) / r_["sig_in"]
        r_["pull_th"] = (r_["m_h"] - mh) / r_["sig_th"]
    return {"rows": rows, "scan": scan, "m_h": mh, "m_h_err": mh_err}


# --- R2. The inert doublet's quartics run with the Higgs's: V = l1 |H|^4 + l2 |Phi|^4 + l3 |H|^2 |Phi|^2 + l4 |H^dag Phi|^2
# + (l5/2)[(H^dag Phi)^2 + h.c.] (Part L's normalization for l1). One-loop closed forms, derived from the general
# Machacek-Vaughn formula and checked tensor by tensor to 1e-12 in tools/review_idm_betas.py.
def inert_beta(l: Sequence[float], g2: float, g1: float, yt: float) -> List[float]:
    """16 pi^2 d(l1..l5)/d ln mu at one loop (g1: hypercharge, SM normalization)."""
    l1, l2, l3, l4, l5 = l
    gg = 3 * g2 ** 2 + g1 ** 2
    quart = 2 * l3 ** 2 + 2 * l3 * l4 + l4 ** 2 + l5 ** 2
    box = Fr(3, 8) * (2 * g2 ** 4 + (g2 ** 2 + g1 ** 2) ** 2)
    return [24 * l1 ** 2 + quart + 12 * l1 * yt ** 2 - 6 * yt ** 4 - 3 * l1 * gg + float(box),
            24 * l2 ** 2 + quart - 3 * l2 * gg + float(box),
            (l1 + l2) * (12 * l3 + 4 * l4) + 4 * l3 ** 2 + 2 * l4 ** 2 + 2 * l5 ** 2 + 6 * yt ** 2 * l3 - 3 * l3 * gg
            + float(Fr(3, 4)) * (3 * g2 ** 4 + g1 ** 4 - 2 * g2 ** 2 * g1 ** 2),
            4 * (l1 + l2) * l4 + 8 * l3 * l4 + 4 * l4 ** 2 + 8 * l5 ** 2 + 6 * yt ** 2 * l4 - 3 * l4 * gg + 3 * g2 ** 2 * g1 ** 2,
            l5 * (4 * (l1 + l2) + 8 * l3 + 12 * l4 + 6 * yt ** 2 - 3 * gg)]


def inert_rge(state: Sequence[float], with_doublet: bool) -> List[float]:
    """d/d ln mu of (g1 [GUT-normalized], g2, g3, y_t, l1..l5) at one loop; the gauge b_i from the field content, with the
    doublet's contribution if with_doublet, and the doublet's quartics frozen without it."""
    g1, g2, g3, yt = state[:4]
    l = list(state[4:9])
    gp = g1 * math.sqrt(float(GUT_NORM))                 # g1^2 = (5/3) g'^2
    b = [float(v_) for v_ in (dm_candidate_running(PS15_DM)[0] if with_doublet else sm_gauge_b())]
    k16 = 16 * math.pi ** 2
    d = [b[0] * g1 ** 3, b[1] * g2 ** 3, b[2] * g3 ** 3,
         yt * (Fr(9, 2) * yt ** 2 - float(Fr(17, 20)) * g1 ** 2 - float(Fr(9, 4)) * g2 ** 2 - 8 * g3 ** 2)]
    bl = inert_beta(l, g2, gp, yt)
    if not with_doublet:
        bl = [inert_beta([l[0], 0, 0, 0, 0], g2, gp, yt)[0], 0, 0, 0, 0]
    return [float(x_) / k16 for x_ in d + bl]


def inert_stable(l: Sequence[float]) -> bool:
    l1, l2, l3, l4, l5 = l
    if l1 <= 0 or l2 <= 0:
        return False
    r_ = 2 * math.sqrt(l1 * l2)
    return l3 > -r_ and l3 + l4 - abs(l5) > -r_ and max(abs(x_) for x_ in l) < 4 * math.pi


def inert_integrate(state: Sequence[float], t0: float, t1: float, with_doublet: bool) -> Tuple[List[float], bool]:
    """RK4 in ln mu (the doublet's one-loop running, or the SM's alone)."""
    n = max(int(abs(t1 - t0) * num("resistance_inert_steps")), 4)
    h = (t1 - t0) / n
    s = list(state)
    for _ in range(n):
        s = _inert_step(s, h, with_doublet)
    return s, True


def _inert_step(s: Sequence[float], h: float, with_doublet: bool) -> List[float]:
    k1 = inert_rge(s, with_doublet)
    k2 = inert_rge([a + h / 2 * b for a, b in zip(s, k1)], with_doublet)
    k3 = inert_rge([a + h / 2 * b for a, b in zip(s, k2)], with_doublet)
    k4 = inert_rge([a + h * b for a, b in zip(s, k3)], with_doublet)
    return [a + h / 6 * (b + 2 * c + 2 * d_ + e) for a, b, c, d_, e in zip(s, k1, k2, k3, k4)]


def inert_pair(state: Sequence[float], t0: float, t1: float, lam_sm: Callable[[float], float]
               ) -> Tuple[List[float], List[float], bool]:
    """The two flows, SM + doublet and SM alone, side by side from the doublet's mass; and whether the potential stays
    bounded below and perturbative all the way, tested on lambda_1 = lambda_SM (three loops, measured m_h) + the
    doublet's shift (the difference of the two flows), not on the one-loop flow's own lambda_1, which runs low by
    about 0.009 at M_I and would drop every doublet with a smaller shift."""
    n = max(int(abs(t1 - t0) * num("resistance_inert_steps")), 4)
    h = (t1 - t0) / n
    sw, so = list(state), list(state)
    for k_ in range(n + 1):
        if not inert_stable([lam_sm(t0 + k_ * h) + sw[4] - so[4]] + sw[5:9]):
            return sw, so, False
        if k_ < n:
            sw, so = _inert_step(sw, h, True), _inert_step(so, h, False)
    return sw, so, True


def _sm_lambda_path(full: Sequence[float], big_mt: float, mu1: float, steps: int) -> Callable[[float], float]:
    """lambda_SM(mu) at three loops from M_t to mu1, tabulated at the doublet's own step spacing in ln mu and linear
    in between."""
    t0, dt = math.log(big_mt), 1 / num("resistance_inert_steps")
    n = int((math.log(mu1) - t0) / dt) + 2
    st, lam = list(full), []
    for k_ in range(n):
        if k_:
            st = run_sm(st, math.exp(t0 + (k_ - 1) * dt), math.exp(t0 + k_ * dt), 3, steps)
        lam.append(st[6])

    def at(t: float) -> float:
        x = min(max((t - t0) / dt, 0.0), n - 1.0)
        j = min(int(x), n - 2)
        return lam[j] + (x - j) * (lam[j + 1] - lam[j])
    return at


def _invert_table(table: Sequence[Tuple[float, float]], target: float) -> float:
    """m_h at which lambda_SM(M_I) = target, linear between tabulated masses (lambda falls as m_h falls); -inf below."""
    pts = sorted(table)
    for (m0, y0), (m1, y1) in zip(pts, pts[1:]):
        if y0 <= target <= y1:
            return m0 + (target - y0) * (m1 - m0) / (y1 - y0)
    return -math.inf if target < pts[0][1] else math.inf


def resistance_doublet(crit: Dict[str, Any], higgs: Dict[str, Any], thr: Dict[str, Any]) -> Dict[str, Any]:
    """R2. PS+15 with its dark-matter doublet: the doublet's quartics feed lambda_1 between its mass and M_I, so R at M_I
    gives m_h as a function of (lambda_2, lambda_3, lambda_4). Over every point that keeps the potential bounded below
    and perturbative to M_I, the largest such m_h is R's ceiling for the complete hypothesis."""
    m_i = [r_ for r_ in thr["rows"] if r_["label"] == "SO(10) via PS+15"][0]["mu"]
    mh = higgs["m_h"]
    big_mt, _, full = anchored_state(None, mh, crit["smdr"])
    steps = int(num("crit_steps_per_efold"))
    n_tab, step = int(num("resistance_mh_table")), num("resistance_mh_step")
    masses = [mh * (1 - k_ * step) for k_ in range(n_tab)]
    table = list(zip(masses, _parallel_map(lambda i: lambda_at_scale(crit, masses[i], m_i), n_tab)))
    v_ew = 1 / math.sqrt(math.sqrt(2) * inp("G_F"))
    lam1 = mh ** 2 / (2 * v_ew ** 2)
    lam_max = num("potential_lambda_max")
    n_g = int(num("resistance_quartic_grid"))
    q_grid = [lam_max * (2 * k_ / (n_g - 1) - 1) for k_ in range(n_g)]
    l2_grid = [lam_max / 2 ** k_ for k_ in range(int(num("resistance_l2_halvings")))]
    omega = _comparison("Omega_c_h2")[0]
    pts = [(l2, l3, l4) for l2 in l2_grid for l3 in q_grid for l4 in q_grid]
    lam_path = _sm_lambda_path(full, big_mt, m_i, steps)

    def one(i: int) -> Dict[str, Any] | None:
        l2, l3, l4 = pts[i]
        floor = -math.sqrt(lam1 * l2)                          # bounded below at the doublet's mass (tree level)
        if l3 / 2 <= floor or (l3 + l4) / 2 <= floor:
            return None
        q_ = 2 * _state_average(inert_quartic_table(l3, l4, 0), range(4)) / (32 * math.pi)
        m_phi = dm_relic_mass(PS15_DM, omega, q_)["M_GeV"]
        st_m = run_sm(full, big_mt, m_phi, 3, steps)
        st = list(st_m[:4]) + [st_m[6], l2, l3, l4, 0.0]
        t0, t1 = math.log(m_phi), math.log(m_i)
        with_d, without, ok = inert_pair(st, t0, t1, lam_path)
        d_ = with_d[4] - without[4]
        return {"l2": l2, "l3": l3, "l4": l4, "M": m_phi, "ok": ok, "dlam": d_,
                "bound": _invert_table(table, -d_) if ok else math.nan}
    rows = [r_ for r_ in _parallel_map(one, len(pts)) if r_ is not None]
    good = [r_ for r_ in rows if r_["ok"]]
    # the engine without the doublet against the repository's one-loop SM running to M_I
    s7 = run_sm(full, big_mt, m_i, 1, steps)
    e_, _ = inert_integrate([full[0], full[1], full[2], full[3], full[6], 0, 0, 0, 0], math.log(big_mt), math.log(m_i), False)
    engine = max(abs(e_[k_] / s7[k_] - 1) for k_ in range(4))
    engine_lam = abs(e_[4] - s7[6]) / full[6]                  # lambda too, against its size at M_t (it nearly vanishes at M_I)
    path_dev = abs(lam_path(math.log(m_i)) - table[0][1]) / full[6]    # the tabulated path against R's own table at M_I
    ceiling = max(r_["bound"] for r_ in good) if good else math.nan
    best = max(good, key=lambda r_: r_["bound"]) if good else None
    return {"M_I": m_i, "table": table, "lambda_SM_MI": table[0][1], "rows": rows, "n": len(pts), "n_tried": len(rows),
            "n_ok": len(good), "ceiling": ceiling, "best": best, "engine_dev": engine, "engine_lam": engine_lam,
            "path_dev": path_dev, "lambda_1loop_MI": e_[4],
            "bound_no_doublet": _invert_table(table, 0.0),
            "dlam_range": (min(r_["dlam"] for r_ in good), max(r_["dlam"] for r_ in good)) if good else None}


def _fraction_within(scan: Sequence[Tuple[float, float]], m_h: float, band: float) -> float:
    """Fraction of the ln mu range where |m_h(lambda(mu) = 0) - m_h| <= band (linear between scan points)."""
    inside = 0.0
    for (t0, a), (t1, b) in zip(scan, scan[1:]):
        lo, hi = m_h - band, m_h + band
        if a == b:
            inside += (t1 - t0) if lo <= a <= hi else 0.0
            continue
        s0, s1 = sorted(((lo - a) / (b - a), (hi - a) / (b - a)))
        u0, u1 = max(0.0, s0), min(1.0, s1)
        if u1 > u0:
            inside += (u1 - u0) * (t1 - t0)
    return inside / (scan[-1][0] - scan[0][0])


def resistance_scan(higgs: Dict[str, Any], doublet: Dict[str, Any]) -> Dict[str, Any]:
    """R3 and R4. The look-elsewhere probabilities and R as a scorecard row."""
    rows, scan, mh = higgs["rows"], [(math.log(inp("M_t")), math.nan)] + higgs["scan"], higgs["m_h"]
    scan = [p_ for p_ in scan if math.isfinite(p_[1])]
    best = min(rows, key=lambda r_: abs(r_["pull_in"]))
    band = abs(best["m_h"] - mh)
    f1 = _fraction_within(scan, mh, band)
    n_h = len(rows)
    s3 = num("survival_sigma")
    f3 = _fraction_within(scan, mh, s3 * best["sig_in"])
    within = [math.exp(t_) for t_, m_ in scan if abs(m_ - mh) <= s3 * best["sig_in"]]
    ps15 = [r_ for r_ in rows if r_["label"] == "SO(10) via PS+15"][0]
    card = []
    for r_ in rows:
        complete_pull_in, complete_pull_th = r_["pull_in"], r_["pull_th"]
        if r_["label"] == "SO(10) via PS+15":              # the complete hypothesis carries its doublet: R is a ceiling
            complete_pull_in = (mh - doublet["ceiling"]) / ps15["sig_in"]
            complete_pull_th = (mh - doublet["ceiling"]) / ps15["sig_th"]
        verdict = ("pass" if abs(complete_pull_in) <= s3 else "pass with theory errors" if abs(complete_pull_th) <= s3
                   else "fail")
        others = RES_OTHER_FAILS[r_["label"]]
        card.append({"label": r_["label"], "R": verdict, "pull": complete_pull_in, "others": list(others),
                     "survives": verdict != "fail" and not others})
    return {"best": best["label"], "band": band, "f1": f1, "fn": 1 - (1 - f1) ** n_h, "n_h": n_h, "f3": f3,
            "within": (min(within), max(within)) if within else None, "card": card,
            "survivors": [c_["label"] for c_ in card if c_["survives"]],
            "peak": max(scan, key=lambda p_: p_[1]), "curve": scan}


# =============================================================================
# F. THE FINAL STAGES: PS+15 SCORED, ITS DARK MATTER UNDER DIRECT DETECTION, GRAVITY
# =============================================================================
def final_budget(crit: Dict[str, Any], thr: Dict[str, Any], higgs: Dict[str, Any], t15b: Dict[str, Any]) -> Dict[str, Any]:
    """F1. PS+15's R1 Higgs mass with every error the sim computes for it, each taken as one sigma:
    (a) the GUT-scale thresholds' spread of M_I, read from the potential's spectrum (Part T15h's 1/6 and 5/6 quantiles,
        R solved there by Part T15g): the larger distance from the threshold-free m_h, since the spectrum also shifts the
        median (Part T7's +-1 box is the fallback when T15h has no viable potential, and is reported alongside);
    (b) the order of the chain's solve: the one-loop M_I against the two-loop one;
    (c) the unknown one-loop matching of lambda at M_I, |delta lambda| <= 1/(16 pi^2) (Part T15g's size, either sign):
        R solved with lambda_SM(M_I) = +-delta, half the difference;
    plus R1's input and theory errors and the measured error. (Before this version F1 moved M_I by a factor 2 only and
    left (c) out, which made its sigma about half of what the sim's own stages compute.)"""
    ps_t = [r_ for r_ in thr["rows"] if r_["label"] == "SO(10) via PS+15"][0]
    ps_h = [r_ for r_ in higgs["rows"] if r_["label"] == "SO(10) via PS+15"][0]
    g15 = t15b["t15g"]
    m_i = ps_t["mu"]
    sol2 = solve_chain(so10_chains()["PS+15"], _float_inputs(), 2)
    sol1 = solve_chain(so10_chains()["PS+15"], _float_inputs(), 1)
    c_ = ps_h["m_h"]
    mh = higgs["m_h"]
    delta = g15["delta"]
    iters, tol = int(num("crit_iterations")), num("crit_tol")

    def r_at(target: float, at: float) -> float:
        return _bracketed_root(lambda m_: lambda_at_scale(crit, m_, at) - target, mh * 9 / 10, mh * 11 / 10, tol, iters)
    tasks = [(sol1["M_I"], None, 3, 3, 4, True)]
    one = _parallel_map(lambda i: _res_solve(crit, tasks[i]), len(tasks))[0]
    m_up, m_dn = _parallel_map(lambda i: r_at((delta, -delta)[i], m_i), 2)
    t7 = g15.get("thresholds")
    pot = g15.get("potential")
    src = pot or t7
    ends = (src["m_h_bound"][0], src["m_h_bound"][-1])
    pos = max(abs(e_ - c_) for e_ in ends)
    order = c_ - one
    match = (m_up - m_dn) / 2
    sig_full = math.sqrt(ps_h["s_in"] ** 2 + ps_h["s_th"] ** 2 + pos ** 2 + order ** 2 + match ** 2
                         + higgs["m_h_err"] ** 2)
    pull = (mh - c_) / sig_full
    return {"M_I": m_i, "M_I_1loop": sol1["M_I"], "M_GUT": sol2["M_GUT"], "m_h": c_, "s_in": ps_h["s_in"],
            "s_th": ps_h["s_th"], "position": pos, "position_src": "T15h" if pot else "T7",
            "position_M_I": (src["M_I"][0], src["M_I"][-1]), "position_m_h": ends,
            "t7_M_I": tuple(t7["M_I"]) if t7 else None, "t7_m_h": tuple(t7["m_h_bound"]) if t7 else None,
            "order": order, "match": match, "delta": delta, "m_h_match": (m_dn, m_up), "g15_M_I": g15["M_I"],
            "g15_m_h": g15["m_h_bound"], "sig": sig_full, "pull": pull, "survives": abs(pull) < num("survival_sigma")}


def _final_setup(crit: Dict[str, Any], m_h: float, m_i: float) -> Dict[str, Any]:
    """R2's set-up (resistance_doublet), for one more set of coupling points."""
    big_mt, _, full = anchored_state(None, m_h, crit["smdr"])
    steps = int(num("crit_steps_per_efold"))
    n_tab, step = int(num("resistance_mh_table")), num("resistance_mh_step")
    masses = [m_h * (1 - k_ * step) for k_ in range(n_tab)]
    table = list(zip(masses, _parallel_map(lambda i: lambda_at_scale(crit, masses[i], m_i), n_tab)))
    v_ew = 1 / math.sqrt(math.sqrt(2) * inp("G_F"))
    return {"big_mt": big_mt, "full": full, "steps": steps, "table": table, "v": v_ew, "m_i": m_i,
            "lam1": m_h ** 2 / (2 * v_ew ** 2), "omega": _comparison("Omega_c_h2")[0],
            "path": _sm_lambda_path(full, big_mt, m_i, steps)}


def _final_point(su: Dict[str, Any], l2: float, l3: float, l4: float) -> Dict[str, Any] | None:
    """R2's per-point routine, line for line (a self-check compares the two), plus the freeze-out's x_f."""
    floor = -math.sqrt(su["lam1"] * l2)
    if l3 / 2 <= floor or (l3 + l4) / 2 <= floor:
        return None
    q_ = 2 * _state_average(inert_quartic_table(l3, l4, 0), range(4)) / (32 * math.pi)
    rl = dm_relic_mass(PS15_DM, su["omega"], q_)
    m_phi = rl["M_GeV"]
    st_m = run_sm(su["full"], su["big_mt"], m_phi, 3, su["steps"])
    st = list(st_m[:4]) + [st_m[6], l2, l3, l4, 0.0]
    with_d, without, ok = inert_pair(st, math.log(m_phi), math.log(su["m_i"]), su["path"])
    d_ = with_d[4] - without[4]
    return {"l2": l2, "l3": l3, "l4": l4, "M": m_phi, "x_f": rl["x_f"], "ok": ok, "dlam": d_,
            "bound": _invert_table(su["table"], -d_) if ok else math.nan}


def final_direct_detection(crit: Dict[str, Any], higgs: Dict[str, Any], dbl: Dict[str, Any],
                           budget: Dict[str, Any], t15b: Dict[str, Any]) -> Dict[str, Any]:
    """F2. R along the strip LZ allows, |lambda_L| <= final_strip_lambda_L, with T15i's conditions: the charged
    partner heavier (tree splitting from lambda_4 plus the radiative one) and not within M/x_f (no co-annihilation the
    relic calculation leaves out); Higgs-portal scattering against LZ 2024; and the neutral splitting (Part T15d).
    The strip has lambda_5 = 0, so H0 and A0 are degenerate at tree level and Z exchange would scatter them on xenon far
    above LZ. PS+15 splits them at second order, Delta m = k126 k10^2 x 2 <H>^2 v_R/(M_I M) (T15d, M_s = M_I); a point
    passes only if some k126 k10^2 inside the couplings' box (|k| <= potential_lambda_max) puts Delta m above xenon's
    inelastic threshold mu v_max^2/2 and below T_f = M/x_f (the freeze-out assumed a degenerate doublet)."""
    mh = higgs["m_h"]
    su = _final_setup(crit, mh, budget["M_I"])
    x = _float_inputs()
    gev = x["e_charge"] * 10 ** 9
    m_nuc = (x["m_p"] + x["m_n"]) / 2 * x["c"] ** 2 / gev
    hbar_c_cm = x["h"] / (2 * math.pi) * x["c"] / gev * 100
    s2 = x["s2_hat_Z"]
    cw = math.sqrt(1 - s2)
    d_rad = 1 / x["alpha_em_inv_MZ"] / s2 * x["M_W"] * (1 - cw) / 2 * (1 + 1 / cw)     # CFS eqs. 8-9 (T15i)

    def s_si(lam_l: float, m_: float) -> float:
        mu = m_ * m_nuc / (m_ + m_nuc)
        return lam_l ** 2 * x["f_N_higgs"] ** 2 * mu ** 2 * m_nuc ** 2 / (math.pi * mh ** 4 * m_ ** 2) * hbar_c_cm ** 2
    lam_max = num("potential_lambda_max")
    n3, edge = int(num("final_strip_l3")), num("final_strip_lambda_L")
    l2_grid = [lam_max / 2 ** k_ for k_ in range(int(num("resistance_l2_halvings")))]
    l3_grid = [lam_max * (2 * k_ / (n3 - 1) - 1) for k_ in range(n3)]
    pts = [(l2, l3, 2 * ll - l3, ll) for l2 in l2_grid for l3 in l3_grid for ll in (-edge, 0, edge)]
    res = _parallel_map(lambda i: _final_point(su, *pts[i][:3]), len(pts))
    count = {"unbounded at its mass": 0, "unbounded or non-perturbative before M_I": 0, "charged state not heavier": 0,
             "splitting >= M/x_f": 0, "neutral splitting out of reach": 0, "above LZ": 0}
    sp_ = t15b["t15d"]["splitting"]
    unit_m = sp_["delta_at_unit_GeV"] * sp_["M_eta"]       # Delta m x M at k126 k10^2 = 1 (T15d's working point M_I)
    m_xe = x["A_r_Xe"] * x["u_kg"] * x["c"] ** 2 / gev
    v_max = (x["v_esc_km_s"] + x["v_earth_km_s"]) * 1000 / x["c"]
    k_box = lam_max ** 3

    def neutral(m_: float, x_f: float) -> Tuple[float, float]:
        """The k126 k10^2 range that splits H0 from A0 past xenon's threshold and below T_f, at mass m_."""
        unit = unit_m / m_
        return m_ * m_xe / (m_ + m_xe) * v_max ** 2 / 2 / unit, m_ / x_f / unit
    passing = []
    for (l2, l3, l4, ll), r_ in zip(pts, res):
        if r_ is None:
            count["unbounded at its mass"] += 1
            continue
        if not r_["ok"]:
            count["unbounded or non-perturbative before M_I"] += 1
            continue
        m2c = r_["M"] ** 2 - l4 * su["v"] ** 2 / 2
        delta = (math.sqrt(m2c) - r_["M"] + d_rad) if m2c > 0 else -1
        if delta <= 0:
            count["charged state not heavier"] += 1
            continue
        if delta >= r_["M"] / r_["x_f"]:
            count["splitting >= M/x_f"] += 1
            continue
        k_lo, k_hi = neutral(r_["M"], r_["x_f"])
        if not k_lo < min(k_hi, k_box):
            count["neutral splitting out of reach"] += 1
            continue
        sv = s_si(ll, r_["M"])
        if sv >= lz_limit(r_["M"]):
            count["above LZ"] += 1
            continue
        passing.append(dict(r_, lam_l=ll, delta=delta, sigma_SI=sv, k_lo=k_lo, k_hi=k_hi))
    fin = [p_ for p_ in passing if math.isfinite(p_["bound"])]
    sig = budget["sig"]
    out = {"n": len(pts), "count": count, "n_pass": len(passing), "n_low": len(passing) - len(fin), "sig": sig,
           "l2_grid": l2_grid, "n3": n3, "edge": edge, "k_box": k_box,
           "k_needed": ((min(p_["k_lo"] for p_ in passing), max(p_["k_lo"] for p_ in passing)) if passing else None),
           "k_ceiling": (min(p_["k_hi"] for p_ in passing) if passing else None)}
    # check: at T15d's own mass and x_f the per-point routine gives T15d's k126 k10^2 floor (same formula, rescaled)
    k_ref = neutral(sp_["M_eta"], sp_["M_eta"] / sp_["delta_max_GeV"])
    out["k_dev"] = max(abs(k_ref[0] / sp_["k_product_min"] - 1), abs(k_ref[1] / sp_["k_product_max"] - 1))
    if fin:
        lo, hi = min(p_["bound"] for p_ in fin), max(p_["bound"] for p_ in fin)
        pull = 0.0 if lo <= mh <= hi else (mh - (hi if mh > hi else lo)) / sig
        out.update(band=(lo, hi), pull=pull, survives=abs(pull) < num("survival_sigma"))
    else:
        out.update(band=None, pull=math.inf, survives=False)
    groups = {}
    for k_, w_ in (("3 sigma", num("survival_sigma")), ("1 sigma", 1)):
        g_ = [p_ for p_ in fin if abs(p_["bound"] - mh) < w_ * sig]
        rng = lambda key: (min(p_[key] for p_ in g_), max(p_[key] for p_ in g_))
        groups[k_] = ({"n": len(g_), "M": rng("M"), "l2": rng("l2"), "l3": rng("l3"), "delta": rng("delta"),
                       "m_h": rng("bound")} if g_ else {"n": 0})
    out["groups"] = groups
    lit_ = LITERATURE["inert_doublet_loop_dd"]["value"]
    loop_max = float(lit_["sigma_SI_loop_max_pb"]) * float(lit_["pb_in_cm2"])
    if groups["1 sigma"]["n"]:
        out["loop_margin"] = [lz_limit(m_) / loop_max for m_ in groups["1 sigma"]["M"]]
    out["loop_max"] = loop_max
    # checks: the rebuilt routine against R2's own rows; the LZ points; the strip's premise
    by = {(round(r_["l2"], 6), round(r_["l3"], 6), round(r_["l4"], 6)): r_ for r_ in dbl["rows"]}
    dev, found = 0.0, 0
    for r_ in [r_ for r_ in dbl["rows"] if r_["ok"]][:: max(1, dbl["n_ok"] // 5)][:5]:
        mine = _final_point(su, r_["l2"], r_["l3"], r_["l4"])
        ref = by[(round(r_["l2"], 6), round(r_["l3"], 6), round(r_["l4"], 6))]
        found += 1
        dev = max(dev, abs(mine["dlam"] - ref["dlam"]) / abs(ref["dlam"]))
    out["routine_dev"], out["routine_n"] = dev, found
    out["lz_dev"] = max(abs(lz_limit(k_) / _comparison(f"sigma_SI_LZ_{k_}")[0] - 1) for k_ in (508, 1008, 2000))
    caps = [math.sqrt(lz_limit(m_) / s_si(1, m_)) for m_ in sorted({p_["M"] for p_ in passing})]
    out["caps"] = (caps[0], caps[-1]) if caps else None
    out["caps_rise"] = all(b_ >= a_ for a_, b_ in zip(caps, caps[1:]))
    return out


def final_gravity(planck: Dict[str, Any], budget: Dict[str, Any]) -> Dict[str, Any]:
    """F3. Induced gravity's stiffness from PS+15's heavy vectors (weight -4 each): the 24 of SO(10)/PS at M_GUT and
    the 9 of PS/SM at M_I, with the generous log ln(M_P^2/m^2), against 12 pi M_P^2 / 2 (theory/induced_gravity.py)."""
    m_p = planck["E_P_GeV"]
    n_so10, n_ps, n_sm = 45, 15 + 3 + 3, 8 + 3 + 1                    # adjoint dimensions
    n_g, n_i = n_so10 - n_ps, n_ps - n_sm
    need = 12 * math.pi * m_p ** 2 / 2
    supply = 4 * (n_g * budget["M_GUT"] ** 2 * math.log(m_p ** 2 / budget["M_GUT"] ** 2)
                  + n_i * budget["M_I"] ** 2 * math.log(m_p ** 2 / budget["M_I"] ** 2)) / 2
    return {"n_gut": n_g, "n_i": n_i, "need": need, "supply": supply, "ratio": supply / need}


def predictions(res: Dict[str, Any]) -> List[Dict[str, str]]:
    """What R fixes, hypothesis by hypothesis: one number each (m_h), and what it would need to say more."""
    h, d = res["resistance_higgs"], res["resistance_doublet"]
    out = []
    for r_ in h["rows"]:
        out.append({"quantity": f"m_h, {r_['label']}",
                    "value": f"{r_['m_h']:.2f} +/- {r_['s_in']:.2f} (inputs) +/- {r_['s_th']:.2f} (theory) GeV",
                    "fixed_by": f"lambda = 0 at {r_['kind']} = {r_['mu']:.3e} GeV"})
    out.append({"quantity": "m_h, SO(10) via PS+15 with its dark-matter doublet",
                "value": f"<= {d['ceiling']:.2f} GeV (a ceiling: the doublet's couplings are free)",
                "fixed_by": f"lambda_1 = 0 at M_I over {d['n_ok']} allowed coupling points"})
    b_, dd = res["final_budget"], res["final_direct_detection"]
    out.append({"quantity": "m_h, SO(10) via PS+15, full error budget (F1)",
                "value": f"{b_['m_h']:.2f} +/- {b_['sig']:.2f} GeV",
                "fixed_by": "R1's errors plus the threshold's position (the potential's GUT spectrum), the order of its "
                            "solve and the one-loop matching at M_I"})
    g1 = dd["groups"]["1 sigma"]
    if g1["n"]:
        out.append({"quantity": "the dark-matter doublet the measured m_h selects (F2, within 1 sigma)",
                    "value": f"M = {g1['M'][0]:.0f}-{g1['M'][1]:.0f} GeV, charged partner {g1['delta'][0]:.2f}-"
                             f"{g1['delta'][1]:.2f} GeV heavier, lambda_2 {g1['l2'][0]:g}-{g1['l2'][1]:g}, lambda_3 "
                             f"{g1['l3'][0]:+.3f} to {g1['l3'][1]:+.3f}",
                    "fixed_by": "R at M_I with every limit on the doublet, LZ 2024 and the neutral splitting included"})
    return out


def self_checks_resistance(res: Dict[str, Any], steps: int) -> List[Tuple[str, bool, str]]:
    """The checks of so10_flavour that validate a routine these stages use, and the resistance stages' own."""
    tol, tol_l = num("check_rel_tol"), num("check_lit_tol")
    checks: List[Tuple[str, bool, str]] = []

    def add(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))
    crit, h, d, sc = res["criticality"], res["resistance_higgs"], res["resistance_doublet"], res["resistance_scan"]
    b0, b1 = qcd_beta(5)
    add("QCD beta coefficients from Casimirs: b0(nf=5) = 23/3, b1(nf=5) = 116/3", b0 == Fr(23, 3) and b1 == Fr(116, 3),
        f"b0 = {b0}, b1 = {b1}")
    bsm = sm_gauge_b()
    add("SM gauge b_i from field content = (41/10, -19/6, -7)", bsm == (Fr(41, 10), Fr(-19, 6), Fr(-7)),
        f"b = {tuple(str(b) for b in bsm)}")
    bd = dm_candidate_running(PS15_DM)[0]
    add("The inert doublet adds (1/10, 1/6, 0) to the SM's b_i (a complex scalar doublet, hypercharge 1/2)",
        tuple(a_ - b_ for a_, b_ in zip(bd, bsm)) == (Fr(1, 10), Fr(1, 6), Fr(0)), f"b = {tuple(str(b) for b in bd)}")
    bz = crit["buttazzo"]
    add("Three-loop RGEs: Buttazzo et al.'s couplings at M_t reproduce their Planck-scale values (two loops must miss)",
        bz["dev_3L"] < tol_l < bz["dev_2L"], f"max dev {bz['dev_3L']:.1e} at 3 loops, {bz['dev_2L']:.1e} at 2")
    sm_ = crit["smdr"]
    add("This script's own matching = SMDR's at its reference point, within Buttazzo et al.'s theory errors",
        abs(sm_["lambda"]) < bz["lambda_th"] and abs(sm_["y_t"]) < bz["yt_th"], f"lambda {sm_['lambda']:+.1e}, y_t {sm_['y_t']:+.1e}")
    mp_row = [r_ for r_ in h["rows"] if r_["kind"] == "M_P"][0]
    add("R at M_P is Part L's criticality: the same Higgs mass", abs(mp_row["m_h"] / crit["central"]["m_h"] - 1) < tol_l,
        f"{mp_row['m_h']:.4f} against {crit['central']['m_h']:.4f} GeV")
    add("R1: every SO(10) chain's two-loop solve is consistent (M_Z < M_I < M_GUT < M_P)", res["resistance_thresholds"]["consistent"])
    ps = [r_ for r_ in h["rows"] if r_["label"] == "SO(10) via PS+15"][0]
    add("R2: the tabulated lambda_SM(M_I), inverted at zero, gives R1's PS+15 Higgs mass (two independent routes)",
        abs(d["bound_no_doublet"] / ps["m_h"] - 1) < tol_l, f"{d['bound_no_doublet']:.3f} against {ps['m_h']:.3f} GeV")
    add("R2: the doublet's one-loop engine without the doublet follows the repository's one-loop SM running to M_I"
        " (gauge, top and the Higgs quartic)", max(d["engine_dev"], d["engine_lam"]) < num("resistance_engine_tol"),
        f"couplings {d['engine_dev']:.1e}, lambda {d['engine_lam']:.1e} of lambda(M_t)")
    add("R2: the tabulated three-loop lambda_SM path the boundedness test uses meets R's own table at M_I",
        d["path_dev"] < num("resistance_engine_tol"), f"{d['path_dev']:.1e} of lambda(M_t)")
    add("R2: the doublet only raises lambda_1(M_I), so R gives a ceiling", d["n_ok"] > 0 and d["dlam_range"][0] > 0,
        f"shift {d['dlam_range'][0]:+.4f} to {d['dlam_range'][1]:+.4f}" if d["dlam_range"] else "no allowed point")
    curve = [m_ for _, m_ in sc["curve"]]
    top = curve.index(max(curve))
    add("R3: m_h(lambda(mu) = 0) rises monotonically from M_t to the SM's turnover",
        all(b_ > a_ for a_, b_ in zip(curve[:top + 1], curve[1:top + 1])), f"peak {max(curve):.2f} GeV")
    add("R3: the look-elsewhere fractions lie in [0, 1] and grow with the band", 0 <= sc["f1"] <= sc["f3"] <= 1,
        f"{sc['f1']:.4f} <= {sc['f3']:.3f}")
    xn = _float_inputs()
    worst_p = 0.0
    for o in NU_ORDERINGS:
        q_ = nu_params(xn, o)
        back_ = pmns_angles(pmns(q_["s12sq"], q_["s13sq"], q_["s23sq"], q_["delta"]))
        worst_p = max(worst_p, *(abs(back_[k] / q_[k] - 1) for k in ("s12sq", "s13sq", "s23sq", "delta")))
    add("PMNS matrix: angles and delta recovered exactly from the matrix built from them", worst_p < tol, f"max rel dev {worst_p:.1e}")
    b_, dd = res["final_budget"], res["final_direct_detection"]
    add("F1: the spectrum's low and high M_I bracket R's Higgs mass (the curve rises below its peak), and lambda(M_I) = "
        "-delta, +delta bracket it too",
        b_["position_m_h"][0] < b_["m_h"] < b_["position_m_h"][1] and b_["m_h_match"][0] < b_["m_h"] < b_["m_h_match"][1],
        f"{b_['position_m_h'][0]:.2f} < {b_['m_h']:.2f} < {b_['position_m_h'][1]:.2f}; {b_['m_h_match'][0]:.2f} < "
        f"{b_['m_h']:.2f} < {b_['m_h_match'][1]:.2f} GeV")
    add("F1: T15g's working point is R1's PS+15 threshold, and its lambda_SM(M_I) = 0 mass is R1's (two routes)",
        abs(b_["g15_M_I"] / b_["M_I"] - 1) < tol and abs(b_["g15_m_h"] / b_["m_h"] - 1) < tol_l,
        f"M_I {b_['g15_M_I']:.4e} against {b_['M_I']:.4e} GeV; m_h {b_['g15_m_h']:.3f} against {b_['m_h']:.3f} GeV")
    add("F2: the per-point neutral-splitting window at T15d's mass and x_f is T15d's k126 k10^2 window", dd["k_dev"] < tol,
        f"max rel dev {dd['k_dev']:.1e}")
    add("F2: the rebuilt per-point routine reproduces R2's lambda_1 shift", dd["routine_n"] >= 3 and dd["routine_dev"] < tol,
        f"{dd['routine_n']} points, max rel dev {dd['routine_dev']:.1e}")
    add("F2: the LZ interpolation returns the three published limits", dd["lz_dev"] < tol, f"max rel dev {dd['lz_dev']:.1e}")
    add("F2: every strip point passing the other conditions passes LZ (the strip's premise)",
        dd["count"]["above LZ"] == 0, f"{dd['count']['above LZ']} above LZ")
    add("F2: LZ's cap on |lambda_L| rises with the doublet's mass", dd["caps_rise"] and dd["caps"] is not None,
        f"{dd['caps'][0]:.4f} to {dd['caps'][1]:.4f}" if dd["caps"] else "no point")
    return checks



def report_resistance(res: Dict[str, Any]) -> str:
    out: List[str] = []
    w = out.append
    bar = "=" * 78
    h, d, sc, crit = res["resistance_higgs"], res["resistance_doublet"], res["resistance_scan"], res["criticality"]
    mh, mh_err = h["m_h"], h["m_h_err"]
    s3 = num("survival_sigma")
    w(bar)
    w(f"STUR Physics Lab, {VERSION}: nothing tuned, nothing fitted")
    w(bar)
    w(f"Inputs: {len(INPUTS)} measured or defined constants (INPUTS). Comparisons: {len(COMPARISONS)} measured results,"
      " never used in a calculation.")
    for name, val in res["changed_inputs"].items():
        w(f"  CHANGED INPUT (--set): {name} = {val} instead of {INPUTS[name]['value']}; every stage it reaches is recalculated")
    w(_wrap("The principle R: at the scale where a hypothesis's particle content changes, the Higgs vacuum sits exactly on "
            "the edge of stability, lambda_low(threshold) = 0. It is the boundary of the vacuum condition (Part T15g) taken "
            "as an equality, and at the Planck mass it is Part L's criticality. It adds no free number and predicts one "
            f"per hypothesis, the Higgs mass, measured at {mh:.2f} +/- {mh_err:.2f} GeV.", 0))
    w("")
    b_, dd, gr = res["final_budget"], res["final_direct_detection"], res["final_gravity"]
    mp_row = [r_ for r_ in h["rows"] if r_["kind"] == "M_P"][0]
    w("THE RESULT")
    w("-" * 78)
    w(_wrap(f"Survives. At PS+15's threshold, M_I = {b_['M_I']:.2e} GeV, R gives m_h = {b_['m_h']:.2f} +/- {b_['sig']:.2f} GeV "
            f"against the measured {mh:.2f}: {b_['pull']:+.2f} sigma (F1). The same condition at the Planck mass gives "
            f"{mp_row['m_h']:.2f} GeV, {mp_row['pull_th']:+.1f} sigma, like every published Planck-scale condition.", 2))
    if dd["band"]:
        g1, g3 = dd["groups"]["1 sigma"], dd["groups"]["3 sigma"]
        w(_wrap(f"With its dark matter, under direct detection: {dd['n_pass']} of {dd['n']} points on LZ 2024's strip pass "
                f"every limit and none fails LZ, the neutral splitting included (it needs k126 k10^2 >= "
                f"{dd['k_needed'][1]:.0e}, a coupling product the theory allows but does not fix); R's Higgs band there is "
                f"{dd['band'][0]:.2f}-{dd['band'][1]:.2f} GeV, {dd['pull']:+.2f} sigma from the measured mass (F2).", 2))
        if g1["n"]:
            w(_wrap(f"What it predicts: {g3['n']} of {dd['n_pass']} allowed points land within 3 sigma. Within 1 sigma the "
                    f"dark-matter particle weighs {g1['M'][0]:.0f}-{g1['M'][1]:.0f} GeV, near the light end of what its "
                    f"abundance allows, with a charged partner {g1['delta'][0]:.1f}-{g1['delta'][1]:.1f} GeV heavier and small "
                    "couplings to the Higgs: the simplest version of this dark matter, interacting almost only through the "
                    "weak force.", 2))
            w(_wrap(f"Testable: its scattering is then loop-level, at most {dd['loop_max']:.0e} cm^2, "
                    f"{min(dd['loop_margin']):.1f}-{max(dd['loop_margin']):.1f}x below LZ 2024 at those masses; the "
                    "few-GeV charged partner leaves a disappearing track at colliders.", 2))
    w(_wrap(f"Not yet significant: a random threshold does as well with probability {sc['f1']:.3f}, the best of "
            f"{sc['n_h']} with {sc['fn']:.3f} (R3). Gravity is not explained: PS+15's heavy vectors supply {gr['ratio']:.1e} of "
            "what induced gravity needs (F3).", 2))
    w("")
    w("R1. EACH HYPOTHESIS'S THRESHOLD -> ITS HIGGS MASS")
    w("-" * 78)
    w("  Hypothesis                   threshold  scale (GeV)   m_h (GeV)  inputs  theory   pull (inputs / + theory)")
    for r_ in h["rows"]:
        w(f"  {r_['label']:<28} {r_['kind']:<5} {r_['mu']:>13.3e}  {r_['m_h']:>10.2f}  {r_['s_in']:>6.2f}  {r_['s_th']:>6.2f}"
          f"   {r_['pull_in']:+6.1f} / {r_['pull_th']:+5.1f}")
    w("  Input errors, per input (GeV; alpha_s moves the Higgs and the threshold together):")
    for r_ in h["rows"]:
        w(_wrap(f"{r_['label']}: " + ", ".join(f"{k_} {v_:+.2f}" for k_, v_ in r_["d_in"].items()), 4, 100))
    w("  Theory errors, the last order of each ingredient (GeV):")
    for r_ in h["rows"]:
        w(_wrap(f"{r_['label']}: " + ", ".join(f"{k_} {v_:+.2f}" for k_, v_ in r_["th"].items()), 4, 100))
    ms = [r_ for r_ in h["rows"] if r_["kind"] == "M_S"][0]
    w(_wrap("In the MSSM the quartic at M_S is fixed by the gauge couplings: lambda_SM(M_S) = (g^2 + g'^2)/4 cos^2 2beta "
            "plus the stop threshold, which vanishes only at tan beta = 1 with X_t = 0 or X_t^2 = 12 M_S^2, so R is an "
            f"extra condition there; M_S's own error enters through dm_h/dln mu = {ms['slope']:.2f} GeV per e-fold.", 2))
    w("")
    w("R2. THE SURVIVOR'S DARK MATTER: PS+15 WITH THE INERT DOUBLET")
    w("-" * 78)
    w(f"  At M_I = {d['M_I']:.3e} GeV the measured m_h needs lambda_SM(M_I) = {d['lambda_SM_MI']:+.5f}; without the doublet R"
      f" gives m_h = {d['bound_no_doublet']:.2f} GeV.")
    w(_wrap(f"The doublet (mass from its freeze-out at each coupling point) runs with the Higgs from its mass to M_I. Of "
            f"{d['n']} grid points (lambda_2 = {', '.join(f'{v_:g}' for v_ in sorted({r_['l2'] for r_ in d['rows']}))}; "
            f"lambda_3, lambda_4 over the box; lambda_5 = 0), {d['n_tried']} are bounded below at the doublet's mass and "
            f"{d['n_ok']} stay bounded below and perturbative to M_I (lambda_1 taken as lambda_SM at three loops plus the "
            f"doublet's shift; the one-loop flow's own lambda_1 reaches M_I at {d['lambda_1loop_MI']:+.5f} without the doublet "
            "and would drop every doublet with a smaller shift).", 2))
    if d["dlam_range"]:
        b_ = d["best"]
        w(_wrap(f"Over those the doublet shifts lambda_1(M_I) by {d['dlam_range'][0]:+.4f} to {d['dlam_range'][1]:+.4f}, "
                "always upward (its quartics enter beta_lambda_1 squared, and its gauge loops drive lambda_3 up even from "
                f"zero). R then gives m_h <= {d['ceiling']:.2f} GeV (the smallest shift, at lambda_2 = {b_['l2']:g}, "
                f"lambda_3 = {b_['l3']:g}, lambda_4 = {b_['l4']:g}, M = {b_['M']:.0f} GeV), against the measured {mh:.2f}: "
                f"{(mh - d['ceiling']) / ([r_ for r_ in h['rows'] if r_['label'] == 'SO(10) via PS+15'][0]['sig_in']):+.1f} "
                "sigma above the ceiling.", 2))
    w("")
    w("R3. LOOK-ELSEWHERE: HOW OFTEN DOES A RANDOM THRESHOLD DO AS WELL?")
    w("-" * 78)
    w("  The curve R draws, m_h from lambda(mu) = 0 (log10 mu: m_h in GeV):")
    line = []
    for t_, m_ in sc["curve"]:
        line.append(f"{t_ / math.log(10):5.2f}: {m_:6.2f}")
        if len(line) == 4:
            w("    " + "   ".join(line))
            line = []
    if line:
        w("    " + "   ".join(line))
    w(_wrap(f"Best hypothesis: {sc['best']}, |m_h - measured| = {sc['band']:.2f} GeV. A threshold drawn uniformly in ln mu "
            f"over [M_t, M_P] does as well with probability {sc['f1']:.3f}; the best of {sc['n_h']} such draws (as many as "
            f"hypotheses tested) with probability {sc['fn']:.2f}.", 2))
    if sc["within"]:
        w(_wrap(f"Within {s3:.0f} sigma of the measured mass the curve spans mu = {sc['within'][0]:.1e} to "
                f"{sc['within'][1]:.1e} GeV, {100 * sc['f3']:.0f}% of the ln mu range: the SM's lambda is so flat above about "
                f"1e10 GeV (the curve peaks at {sc['peak'][1]:.2f} GeV) that R at any high threshold lands within a few GeV.", 2))
    w("")
    w("R4. R AS A ROW OF THE SCORECARD")
    w("-" * 78)
    w(f"  Each hypothesis against R ({s3:.0f} sigma; PS+15 with its doublet) and its other failures (Part U of the SO(10) sim):")
    for c_ in sc["card"]:
        w(f"    {c_['label']:<28} R: {c_['R']:<24} ({c_['pull']:+5.1f} sigma)   other fails: "
          f"{', '.join(c_['others']) if c_['others'] else 'none'}")
    surv = sc["survivors"]
    w(_wrap("RESULT: " + (f"{', '.join(surv)} passes R and every other condition: R turns its Higgs row into a prediction."
                          if surv else
                          "no hypothesis passes R and every other condition. The chains R accepts fail elsewhere; PS+15, the "
                          "one that fails nothing else, fails R once its dark-matter doublet runs. Without the doublet "
                          f"PS+15 would meet R to {abs([r_ for r_ in h['rows'] if r_['label'] == 'SO(10) via PS+15'][0]['m_h'] - mh):.2f}"
                          " GeV, but it would then have no dark matter (the sim's Parts V2 and AA3)."), 2))
    w(_wrap("R fixes one continuous number per hypothesis and nothing else; the exact walls (anomaly cancellation: the "
            "hypercharges, charge quantization, sin^2 theta_W = 3/8) are the ones the main script already calculates.", 2))
    w("")
    b_ = res["final_budget"]                           # (b_ above is R2's best point)
    w("F1. PS+15'S FULL ERROR BUDGET")
    w("-" * 78)
    src_txt = ("the potential's GUT spectrum (Part T15h, 1/6 and 5/6 of the viable potentials)" if b_["position_src"] == "T15h"
               else "Part T7's threshold box")
    w(_wrap(f"R1's PS+15 row: m_h = {b_['m_h']:.2f} GeV, inputs {b_['s_in']:.2f}, theory {b_['s_th']:.2f}. The threshold's "
            f"position: {src_txt} puts M_I at {b_['position_M_I'][0]:.1e}-{b_['position_M_I'][1]:.1e} GeV and R at "
            f"{b_['position_m_h'][0]:.2f}-{b_['position_m_h'][1]:.2f} GeV, {b_['position']:.2f} at the farther end"
            + (f" (T7's box, {b_['t7_M_I'][0]:.1e}-{b_['t7_M_I'][1]:.1e} GeV, would give {b_['t7_m_h'][0]:.2f}-"
               f"{b_['t7_m_h'][1]:.2f})" if b_["t7_M_I"] and b_["position_src"] == "T15h" else "")
            + f". The order of its solve: the one-loop M_I = {b_['M_I_1loop']:.2e} GeV moves it by {b_['order']:+.2f}. "
            f"The matching at M_I: an unknown one-loop threshold |delta lambda| <= 1/16 pi^2 = {b_['delta']:.4f} (T15g) "
            f"gives {b_['m_h_match'][0]:.2f}-{b_['m_h_match'][1]:.2f} GeV ({b_['match']:.2f}). Each taken as one sigma: total "
            f"{b_['sig']:.2f} GeV with the measured error, pull {b_['pull']:+.2f} -> "
            f"{'SURVIVES' if b_['survives'] else 'EXCLUDED'} ({s3:.0f} sigma).", 2))
    w("")
    w("F2. THE DARK MATTER UNDER DIRECT DETECTION")
    w("-" * 78)
    w(_wrap(f"The strip: lambda_2 in {{{', '.join(f'{v_:g}' for v_ in dd['l2_grid'])}}}, lambda_3 over {dd['n3']} points in "
            f"the box, lambda_L in {{-{dd['edge']:g}, 0, +{dd['edge']:g}}}, lambda_4 = 2 lambda_L - lambda_3; {dd['n']} points. "
            + "; ".join(f"{k_} {v_}" for k_, v_ in dd["count"].items()) + f"; passing every condition {dd['n_pass']}.", 2))
    if dd["k_needed"]:
        w(_wrap("The neutral splitting (lambda_5 = 0 leaves H0 and A0 degenerate at tree level; Z exchange would then scatter "
                "far above LZ): PS+15 splits them at second order (T15d), and every passing point needs k126 k10^2 >= "
                f"{dd['k_needed'][0]:.1e}-{dd['k_needed'][1]:.1e} (at most {dd['k_ceiling']:.1e} to stay below T_f), inside "
                f"the couplings' box ({dd['k_box']:g}). The couplings are not computed: this is an assumption the theory can "
                "meet, not a prediction.", 2))
    if dd["band"]:
        w(_wrap(f"R's m_h over them: {dd['band'][0]:.2f}-{dd['band'][1]:.2f} GeV"
                + (f" ({dd['n_low']} more far lower)" if dd["n_low"] else "")
                + f"; pull {dd['pull']:+.2f} with F1's sigma -> {'SURVIVES' if dd['survives'] else 'EXCLUDED'}.", 2))
    for k_ in ("3 sigma", "1 sigma"):
        g_ = dd["groups"][k_]
        if g_["n"]:
            w(_wrap(f"Within {k_}: {g_['n']} points; M = {g_['M'][0]:.0f}-{g_['M'][1]:.0f} GeV, lambda_2 {g_['l2'][0]:g}-"
                    f"{g_['l2'][1]:g}, lambda_3 {g_['l3'][0]:+.3f} to {g_['l3'][1]:+.3f}, charged splitting "
                    f"{g_['delta'][0]:.2f}-{g_['delta'][1]:.2f} GeV, R's m_h {g_['m_h'][0]:.2f}-{g_['m_h'][1]:.2f} GeV.", 2))
    w("")
    w("F3. GRAVITY")
    w("-" * 78)
    w(_wrap(f"PS+15's heavy vectors ({gr['n_gut']} at M_GUT = {b_['M_GUT']:.2e} GeV, {gr['n_i']} at M_I) give induced gravity "
            f"a stiffness of {gr['supply']:.2e} GeV^2 against the {gr['need']:.2e} needed: {gr['ratio']:.1e}. Gravity needs "
            "something else.", 2))
    w("")
    w("PREDICTIONS")
    w("-" * 78)
    for p_ in res["predictions"]:
        w(f"  {p_['quantity']}: {p_['value']}")
        w(_wrap(f"fixed by: {p_['fixed_by']}", 6, 100))
    w("")
    w("SELF-CHECKS")
    w("-" * 78)
    for n, ok, dt in res["checks"]:
        w(_wrap(f"[{'PASS' if ok else 'FAIL'}] {n}" + (f" ({dt})" if dt else ""), 2, 100))
    n_ok = sum(1 for _, ok, _ in res["checks"] if ok)
    w(bar)
    w(f"  {n_ok}/{len(res['checks'])} checks pass")
    w(bar)
    return "\n".join(out)



def run(prec: int | None = None) -> Dict[str, Any]:
    """The unified sim's stages (PS+15, every condition), then the resistance and final stages on the same run."""
    res = run_unified(prec)
    steps = int(NUMERICS["rg_steps_per_efold"])
    checks_u = res.pop("checks")
    planck, crit = res["planck"], res["criticality"]
    unif = _stage("gauge_unification", alpha_from_unification)
    thr = _stage("resistance_thresholds", lambda: resistance_thresholds(planck, unif))
    higgs = _stage("resistance_higgs", lambda: resistance_higgs(crit, thr, planck))
    dbl = _stage("resistance_doublet", lambda: resistance_doublet(crit, higgs, thr))
    scan = _stage("resistance_scan", lambda: resistance_scan(higgs, dbl))
    budget = _stage("final_budget", lambda: final_budget(crit, thr, higgs, res["so10_ps15_scan"]))
    dd = _stage("final_direct_detection", lambda: final_direct_detection(crit, higgs, dbl, budget, res["so10_ps15_scan"]))
    grav = _stage("final_gravity", lambda: final_gravity(planck, budget))
    res.update({"gauge_unification": unif, "resistance_thresholds": thr, "resistance_higgs": higgs,
                "resistance_doublet": dbl, "resistance_scan": scan, "final_budget": budget,
                "final_direct_detection": dd, "final_gravity": grav})
    res["predictions"] = predictions(res)
    _TRACE["stage"] = "self_checks"
    # run_unified opened the self-checks stage before the stages above ran: move it to the end of the run order
    _TRACE["inputs"]["self_checks"] = _TRACE["inputs"].pop("self_checks", set())
    seen = {n for n, _, _ in checks_u}
    checks = checks_u + [c_ for c_ in self_checks_resistance(res, steps) if c_[0] not in seen]
    # the unified sim's graph check ran before the resistance and final stages existed: redo it on the whole run
    _TRACE["stage"] = None
    lin = model_lineage()
    graph = "Model graph: every stage registered, acyclic, and run in dependency order"
    checks = [(graph, lin["registered"] and lin["acyclic"] and lin["in_order"],
               f"{len(lin['order'])} stages, {sum(len(u) for u in lin['uses'].values())} edges")
              if c_[0] == graph else c_ for c_ in checks]
    res["lineage"] = lin
    res["checks"] = checks
    return res


def report(res: Dict[str, Any]) -> str:
    """The result first (the principle, PS+15 scored, its dark matter, gravity), then the complete hypothesis's every
    condition and every self-check (the unified sim's report)."""
    first = report_resistance(res).split("\n")
    first = first[:first.index("SELF-CHECKS")]
    while first and not first[-1].strip():
        first.pop()
    second = report_unified(res).split("\n")[4:]
    bar = "=" * 78
    return "\n".join(first + ["", bar, "PART II. THE COMPLETE HYPOTHESIS: EVERY CONDITION (the unified sim's stages)", bar]
                     + second)


def to_jsonable(res: Dict[str, Any]) -> Dict[str, Any]:
    def conv(o: Any) -> Any:
        if isinstance(o, (Decimal, Fr)):
            return str(o)
        if isinstance(o, dict):
            return {str(k): conv(v) for k, v in o.items() if k not in ("runner", "chain")}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        if isinstance(o, float) and not math.isfinite(o):
            return str(o)
        return o
    keep = {k: v for k, v in res.items() if k not in ("flavour", "lineage", "criticality", "gauge_unification")}
    keep["checks"] = [{"name": n, "pass": ok, "detail": d} for n, ok, d in res["checks"]]
    return conv({"version": VERSION, "inputs": INPUTS, "comparisons": COMPARISONS, "numerics": NUMERICS,
                 "model": {"stages": STAGES}, **keep})


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=f"STUR Physics Lab {VERSION}")
    ap.add_argument("--precision", type=int, default=None, help="Decimal digits for the cosmology")
    ap.add_argument("--json-out", type=str, default=None, help="write every number to this JSON file")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="change one measured input (repeatable); the whole model is recalculated")
    args = ap.parse_args(argv)
    _TRACE["set"] = {}
    for item in args.set:
        name, _, value = item.partition("=")
        if name not in INPUTS:
            ap.error(f"--set: unknown input {name!r}")
        Decimal(value)
        _TRACE["set"][name] = value
    t0 = time.perf_counter()
    res = run(args.precision)
    print(report(res))
    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as fh:
            json.dump(to_jsonable(res), fh, indent=2)
    print(f"Elapsed: {time.perf_counter() - t0:.1f} s")
    return 0 if all(ok for _, ok, _ in res["checks"]) else 1


if __name__ == "__main__":
    sys.exit(main())
