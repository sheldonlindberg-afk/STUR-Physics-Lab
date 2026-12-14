#!/usr/bin/env python3
"""
STUR Physics Lab: the split sim. The resistance principle where it does predict: split supersymmetry inside SU(5).

  R.  At the scale where a hypothesis's particle content changes, the Higgs quartic of the theory below vanishes
      (resistance/resistance_principle.py). In split supersymmetry the Higgs's first threshold is M_S, where the
      sfermions and the second Higgs doublet sit, and the matching there is lambda(M_S) = (g^2 + g'^2) cos^2(2 beta)/8.
      R sets it to zero: tan(beta) = 1, and M_S where the running lambda crosses zero.

The light states are fixed by physics, not chosen: the Higgsinos (and the bino) at the dark-matter mass, from freeze-out
at the measured Omega_c h^2 (Part AA3); the wino with them (S1), or free above them (S3); the gluino from gauge
unification (two conditions, SU(5) vectors with their MS-bar constants, the colour-triplet Higgs at M_HC = k M_GUT).
Below M_S the light states run with lambda: their gauge terms, and the gaugino Yukawas the MSSM's gauge interactions
leave behind, matched at M_S (Part T17's 6t17b; every coefficient derived by tools/review_split_susy_betas.py from the
general Machacek-Vaughn formulas).

  S1. The gluino mass with the wino at the Higgsino mass and M_HC = M_GUT, with its input errors (M_t, alpha_s, the
      dark-matter mass) and its theory error (R's matching scale from M_S/2 to 2 M_S).
  S2. The colour-triplet Higgs mass is not fixed: the gluino as a function of k = M_HC/M_GUT, each point against
      p -> K+ nubar (dimension five) and the LHC.
  S3. The wino's mass, untied from the Higgsinos: the gluino as a function of it, each point against p -> e+ pi0
      (dimension six).
  S4. The band, and what stays fixed whatever the two free masses are.

THE SAME ROUTINES. Every routine and table below the marker is copied unchanged from sims/so10_flavour.py by
tools/build_split.py, and tests/test_split.py fails if any copy differs. Only the split stages, the self-checks and the
report are written here.

One self-contained script. Python 3.8+, standard library only.

THE RULE: NOTHING IN THIS FILE IS TUNED OR FITTED.
  * Every measured number is in INPUTS, with its uncertainty and its source.
  * Every measured number used only to judge the results is in COMPARISONS. Those never enter a calculation.
  * Every numerical-method setting is in NUMERICS; published coefficients are in LITERATURE, each with a self-check.
  * Assumed, and stated: the grids of the two free masses (SPLIT_K, SPLIT_WINO) and the theory-error proxy (SPLIT_KAPPA).
  tests/test_split.py enforces the rule as tests/test_sims.py does for the sims.
"""
from __future__ import annotations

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

VERSION = "split v1 (the resistance principle in split supersymmetry; routines from sims/so10_flavour.py)"

# Everything from here to the layer's own stages is copied unchanged from sims/so10_flavour.py by tools/build_split.py.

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


# The measured inputs whose uncertainties are propagated into the flavour bands.
FLAVOUR_UNCERTAIN = ("m_u", "m_d", "m_s", "m_c", "m_b", "M_t", "alpha_s_MZ")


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


# =============================================================================
# 6. THE FRITZSCH SIX-ZERO TEXTURE: exact entries, exact diagonalization
# =============================================================================
def fritzsch_entries(x1: float, x2: float) -> Tuple[Tuple[int, int, int], float, float, float]:
    """Real Fritzsch matrix [[0,A,0],[A,0,B],[0,B,C]] with eigenvalues (s1 x1, s2 x2, s3 * 1).

    The invariants fix every entry: C = trace, A^2 = -det / C, A^2 + B^2 = -(sum of 2x2 minors).
    All sign assignments (overall sign fixed by s3 = +1) are tried; exactly one gives real A, B.
    """
    sols = []
    for s1, s2 in itertools.product((1, -1), repeat=2):
        e = (s1 * x1, s2 * x2, 1.0)
        c = sum(e)
        det = e[0] * e[1] * e[2]
        minors = e[0] * e[1] + e[0] * e[2] + e[1] * e[2]
        a2 = -det / c
        b2 = -minors - a2
        if a2 > 0 and b2 > 0:
            sols.append(((s1, s2, 1), math.sqrt(a2), math.sqrt(b2), c))
    if len(sols) != 1:
        raise RuntimeError(f"expected one real Fritzsch solution, found {len(sols)}")
    return sols[0]


def jacobi_eigh(mat: List[List[float]], tol: float) -> Tuple[List[float], List[List[float]]]:
    """Cyclic Jacobi diagonalization of a real symmetric matrix. Columns of O are eigenvectors."""
    n = len(mat)
    a = [row[:] for row in mat]
    o = [[float(i == j) for j in range(n)] for i in range(n)]
    for _ in range(100):
        off = sum(a[i][j] ** 2 for i in range(n) for j in range(i + 1, n))
        if off <= tol:
            break
        for p in range(n):
            for q in range(p + 1, n):
                if a[p][q] == 0:
                    continue
                theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
                t = math.copysign(1, theta) / (abs(theta) + math.sqrt(theta * theta + 1))
                cs = 1 / math.sqrt(t * t + 1)
                sn = t * cs
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p], a[k][q] = cs * akp - sn * akq, sn * akp + cs * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k], a[q][k] = cs * apk - sn * aqk, sn * apk + cs * aqk
                for k in range(n):
                    okp, okq = o[k][p], o[k][q]
                    o[k][p], o[k][q] = cs * okp - sn * okq, sn * okp + cs * okq
    evals = [a[i][i] for i in range(n)]
    order = sorted(range(n), key=lambda i: abs(evals[i]))
    return [evals[i] for i in order], [[o[r][i] for i in order] for r in range(n)]


def texture_rotation(x1: float, x2: float) -> Dict[str, Any]:
    signs, a, b, c = fritzsch_entries(x1, x2)
    mat = [[0.0, a, 0.0], [a, 0.0, b], [0.0, b, c]]
    evals, o = jacobi_eigh(mat, float(NUMERICS["jacobi_tol"]))
    return {"signs": signs, "A": a, "B": b, "C": c, "eigenvalues": evals, "O": o}


def ckm_coefficients(ou: List[List[float]], od: List[List[float]]) -> List[List[List[float]]]:
    """V = O_u^T diag(1, e^{i sigma}, e^{i tau}) O_d, so V_ij = sum_k coef[i][j][k] p_k."""
    return [[[ou[k][i] * od[k][j] for k in range(3)] for j in range(3)] for i in range(3)]


def ckm_matrix(coef: List[List[List[float]]], sigma: float, tau: float) -> List[List[complex]]:
    p = (1.0, cmath.exp(1j * sigma), cmath.exp(1j * tau))
    return [[sum(coef[i][j][k] * p[k] for k in range(3)) for j in range(3)] for i in range(3)]


OBSERVABLES = ("V_us", "V_cb", "V_ub", "V_ub/V_cb", "V_td/V_ts", "J")


def ckm_observables(v: List[List[complex]]) -> Dict[str, float]:
    vus, vcb, vub = abs(v[0][1]), abs(v[1][2]), abs(v[0][2])
    vtd, vts = abs(v[2][0]), abs(v[2][1])
    jarl = (v[0][1] * v[1][2] * v[0][2].conjugate() * v[1][1].conjugate()).imag
    return {"V_us": vus, "V_cb": vcb, "V_ub": vub, "V_ub/V_cb": vub / vcb,
            "V_td/V_ts": vtd / vts, "J": jarl}


def texture_at(r: Dict[str, float]) -> Dict[str, Any]:
    up = texture_rotation(r["r_uc"] * r["r_ct"], r["r_ct"])
    dn = texture_rotation(r["r_ds"] * r["r_sb"], r["r_sb"])
    return {"up": up, "down": dn, "coef": ckm_coefficients(up["O"], dn["O"])}


def _pattern_search(f: Callable[[float, float], float], s: float, t: float, step: float,
                    min_step: float) -> Tuple[float, float, float]:
    best = f(s, t)
    while step > min_step:
        moved = False
        for ds, dt in ((step, 0), (-step, 0), (0, step), (0, -step),
                       (step, step), (-step, -step), (step, -step), (-step, step)):
            val = f(s + ds, t + dt)
            if val > best:
                best, s, t, moved = val, s + ds, t + dt, True
                break
        if not moved:
            step /= 2
    return s, t, best


def phase_bands(coef: List[List[List[float]]], grid: int, min_step: float) -> Dict[str, Dict[str, Any]]:
    """Min and max of every observable over the full phase torus [0, 2 pi)^2."""
    two_pi = 2 * math.pi
    best: Dict[str, Dict[str, Any]] = {k: {"lo": (math.inf, 0.0, 0.0), "hi": (-math.inf, 0.0, 0.0)}
                                       for k in OBSERVABLES}
    for i in range(grid):
        s = two_pi * i / grid
        for j in range(grid):
            t = two_pi * j / grid
            obs = ckm_observables(ckm_matrix(coef, s, t))
            for k, val in obs.items():
                if val < best[k]["lo"][0]:
                    best[k]["lo"] = (val, s, t)
                if val > best[k]["hi"][0]:
                    best[k]["hi"] = (val, s, t)
    bands = {}
    for k in OBSERVABLES:
        _, s_lo, t_lo = best[k]["lo"]
        _, s_hi, t_hi = best[k]["hi"]
        s1, t1, neg_lo = _pattern_search(lambda a, b: -ckm_observables(ckm_matrix(coef, a, b))[k],
                                         s_lo, t_lo, two_pi / grid, min_step)
        s2, t2, hi = _pattern_search(lambda a, b: ckm_observables(ckm_matrix(coef, a, b))[k],
                                     s_hi, t_hi, two_pi / grid, min_step)
        bands[k] = {"lo": -neg_lo, "hi": hi,
                    "lo_phases": (s1 % two_pi, t1 % two_pi), "hi_phases": (s2 % two_pi, t2 % two_pi)}
    return bands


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


def couplings_at_mt(flav: Dict[str, Any]) -> Tuple[float, List[float]]:
    """(m_t(m_t), [g1, g2, g3, y_t, y_b, y_tau]) at mu = m_t(m_t), from the flavour stage's running."""
    mt, _, _, st = sm_state_at_mt(runner=flav["runner"])
    return mt, st


def run_to(state: List[float], mu0: float, mu1: float, model: str) -> List[float]:
    return integrate_ln_mu(state, mu0, mu1, yukawa_rhs(model), [], int(num("rg_steps_per_efold")))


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


def pmns(s12sq: float, s13sq: float, s23sq: float, delta: float) -> List[List[complex]]:
    """Standard parametrization (PDG)."""
    s12, s13, s23 = math.sqrt(s12sq), math.sqrt(s13sq), math.sqrt(s23sq)
    c12, c13, c23 = math.sqrt(1 - s12sq), math.sqrt(1 - s13sq), math.sqrt(1 - s23sq)
    e = cmath.exp(1j * delta)
    return [[c12 * c13, s12 * c13, s13 / e],
            [-s12 * c23 - c12 * s23 * s13 * e, c12 * c23 - s12 * s23 * s13 * e, s23 * c13],
            [s12 * s23 - c12 * c23 * s13 * e, -c12 * s23 - s12 * c23 * s13 * e, c23 * c13]]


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


def _f_susy(m: float, ms: float) -> float:
    """F(M, M_S^2) of eq. 16; its limit 1/(2 M_S) at M = M_S (eq. 18)."""
    if abs(m / ms - 1) < num("check_rel_tol"):
        return 1 / (2 * ms)
    d = ms ** 2 - m ** 2
    return m * (1 / d - m ** 2 / d ** 2 * math.log(ms ** 2 / m ** 2))


def proton_decay_d5(flav: Dict[str, Any], m_s: float, m_hc: float, tan_beta: float) -> Dict[str, Any]:
    x = _float_inputs()
    runner = flav["runner"]
    mt = runner.mt_msbar
    mz, mw = x["M_Z"], x["M_W"]
    q2 = x["mu_light"]
    up, dn = Fr(2, 3), Fr(-1, 3)
    sb, cb = tan_beta / math.sqrt(1 + tan_beta ** 2), 1 / math.sqrt(1 + tan_beta ** 2)
    s2b = 2 * sb * cb
    k = 16 * math.pi ** 2

    def drbar(m: float, mu: float) -> float:                  # eq. 21
        return m * (1 - runner.alpha_s(mu) / (3 * math.pi))
    # quark masses (MS-bar -> DR-bar) at m_Z and at 2 GeV
    src = {"d": (x["m_d"], q2, dn), "s": (x["m_s"], q2, dn), "c": (x["m_c"], x["m_c"], up),
           "b": (x["m_b"], x["m_b"], dn), "t": (mt, mt, up)}
    m_z = {q: drbar(runner.run_mass(m0, mu0, mz, ch), mz) for q, (m0, mu0, ch) in src.items()}
    m_2 = {q: drbar(runner.run_mass(m0, mu0, q2, ch) if mu0 != q2 else m0, q2) for q, (m0, mu0, ch) in src.items()}
    lep = lepton_masses_gev()
    a0 = inp("alpha_em")
    mtau_z = lepton_running_mass(lep["tau"], mz, a0)
    # third-generation couplings at M_S (SM), second generation from the flavour stage's ratios
    _, st = couplings_at_mt(flav)
    s_ms = run_to(st, mt, m_s, "SM")
    r_ms = flav["ratios"][min(flav["ratios"], key=lambda mu: abs(math.log(mu / m_s)))]
    # MSSM couplings at M_S: y_u / sin(beta), y_d, y_e / cos(beta) (eq. 30); then run to M_HC with
    # the ratios y_c/y_t and y_s/y_b (MSSM anomalous dimensions) and the operators' exponents
    y0 = [s_ms[0], s_ms[1], s_ms[2], s_ms[3] / sb, s_ms[4] / cb, s_ms[5] / cb,
          math.log(r_ms["r_ct"]), math.log(r_ms["r_sb"]), 0.0, 0.0, 0.0, 0.0, 0.0]
    gauge6 = yukawa_rhs("MSSM")
    r_mu_tau = lep["mu"] / lep["tau"]

    def rhs(v: List[float], nf: int) -> List[float]:
        g1, g2, g3, yt, yb, yl = v[:6]
        out = gauge6(v[:6], nf)
        yc, ys = yt * math.exp(v[6]), yb * math.exp(v[7])
        gg = 8 * g3 ** 2 + 6 * g2 ** 2 + Fr(2, 5) * g1 ** 2
        ups, dns, els = (yc, yt), (ys, yb), (yl * r_mu_tau, yl)
        ints = [(2 * (ups[i] ** 2 + dns[j] ** 2) + els[j] ** 2 - float(gg)) / k for i in range(2) for j in range(2)]
        cbar = (2 * (yt ** 2 + yl ** 2) - 8 * g3 ** 2 - float(Fr(12, 5)) * g1 ** 2) / k
        return out + [-(3 * yt ** 2 + yb ** 2) / k, -(3 * yb ** 2 + yt ** 2) / k] + ints + [cbar]
    top = integrate_ln_mu(y0, m_s, m_hc, rhs, [], int(num("rg_steps_per_efold")))
    f = {"t": top[3], "b": top[4], "tau": top[5], "c": top[3] * math.exp(top[6]), "s": top[4] * math.exp(top[7])}
    # C_ij(M_S)/C_ij(M_HC) = exp(-integral of the exponent from M_S to M_HC)
    c_ratio = {(i, j): math.exp(-top[8 + 2 * a + b]) for a, i in enumerate(("c", "t")) for b, j in enumerate(("s", "b"))}
    cbar_ratio = math.exp(-top[12])
    # gauge-only running from M_S to m_Z (eqs. 37, 38; SM b_i)
    b_sm = [float(b) for b in sm_gauge_b()]
    al_s, al_z = _alpha_one_loop(m_s, x, None), _alpha_one_loop(mz, x, None)
    ratio = [z_ / s_ for z_, s_ in zip(al_z, al_s)]
    c_wino = ratio[2] ** (-2 / b_sm[2]) * ratio[1] ** (-15 / (2 * b_sm[1])) * ratio[0] ** (-1 / (10 * b_sm[0]))
    c_higgsino = ratio[2] ** (-2 / b_sm[2]) * ratio[1] ** (-9 / (4 * b_sm[1])) * ratio[0] ** (-11 / (20 * b_sm[0]))
    a2_z, a2_s = al_z[1], al_s[1]
    # QCD below m_Z (eq. 24)
    as2, asb, asz = runner.alpha_s(q2), runner.alpha_s(x["m_b"]), runner.alpha_s(mz)
    a_l = (as2 / asb) ** Fr(-18, 25) * (asb / asz) ** Fr(-18, 23)
    abar_l = (as2 / asb) ** Fr(-6, 5) * (asb / asz) ** Fr(-30, 23)
    a_s = {(i, j): mw ** 2 * s2b * f[i] * f[j] / (4 * math.pi * m_z[i] * m_z[j]) * a2_s / a2_z ** 2
           * c_wino * c_ratio[(i, j)] for i in ("c", "t") for j in ("s", "b")}
    ybar_t_ms, ybar_tau_ms = s_ms[3] / sb, s_ms[5] / cb
    abar_s = (mw ** 4 * s2b ** 2 * f["t"] * ybar_t_ms * ybar_tau_ms * f["s"]
              / ((4 * math.pi) ** 2 * a2_z ** 2 * m_z["t"] ** 2 * mtau_z * m_z["s"]) * c_higgsino * cbar_ratio)
    a_r = {key: a_l * v for key, v in a_s.items()}
    abar_r = abar_l * abar_s
    # hadronic matrix elements and the width (eqs. 44-49)
    v = ckm_from_wolfenstein(x)
    gev = x["e_charge"] * 10 ** 9
    m_p = x["m_p"] * x["c"] ** 2 / gev
    m_k, m_bar = x["m_K_MeV"] / 1000, (x["m_Sigma0_MeV"] + x["m_Lambda_MeV"]) / 2000
    f_pi = x["f_pi_MeV"] / math.sqrt(2) / 1000
    d_, f_ = x["baryon_D"], x["baryon_F"]
    al_p, be_p = x["alpha_p_lattice"], x["beta_p_lattice"]
    f_w, f_h = _f_susy(m_s, m_s), _f_susy(m_s, m_s)            # wino and higgsino at M_S
    chi = 1 + (d_ + f_) * m_p / m_bar
    idx = {"u": 0, "c": 1, "t": 2, "d": 0, "s": 1, "b": 2}

    def amplitudes(ph2: float, ph3: float) -> Tuple[complex, complex]:
        ph = {"c": ph2, "t": ph3}
        ph1 = -ph2 - ph3
        wino = {j: sum(m_2[i] * v[idx[i]][0] * v[idx[i]][1] * cmath.exp(1j * ph[i]) * a_r[(i, j)] for i in ("c", "t"))
                for j in ("s", "b")}
        c_mu = 2 * be_p * f_w * chi * m_2["s"] * v[0][1].conjugate() * wino["s"]
        higg = (al_p * m_2["t"] ** 2 * mtau_z * v[2][2].conjugate() * cmath.exp(1j * ph1) / (mw ** 2 * s2b)
                * f_h * abar_r * (m_2["d"] * v[0][0] * v[2][1] * (1 + (d_ + 3 * f_) / 3 * m_p / m_bar)
                                  + m_2["s"] * v[0][1] * v[2][0] * 2 * d_ / 3 * m_p / m_bar))
        c_tau = 2 * be_p * f_w * chi * m_2["b"] * v[0][2].conjugate() * wino["b"] - higg
        return c_mu, c_tau

    pre = m_p * a2_z ** 4 / (64 * math.pi * f_pi ** 2 * m_hc ** 2 * mw ** 4 * s2b ** 2) * (1 - m_k ** 2 / m_p ** 2) ** 2
    hbar_gev_s = x["h"] / (2 * math.pi) / gev
    n_ph = int(num("proton_phase_grid"))
    taus = []
    for a in range(n_ph):
        for b in range(n_ph):
            cm, ct = amplitudes(2 * math.pi * a / n_ph, 2 * math.pi * b / n_ph)
            taus.append(hbar_gev_s / (pre * (abs(cm) ** 2 + abs(ct) ** 2)) / 31557600)
    cm0, ct0 = amplitudes(0, 0)
    higg_only = hbar_gev_s / (pre * abs(ct0 - 2 * be_p * f_w * chi * m_2["b"] * v[0][2].conjugate()
                                         * sum(m_2[i] * v[idx[i]][0] * v[idx[i]][1] * a_r[(i, "b")]
                                               for i in ("c", "t"))) ** 2) / 31557600
    # eq. 19's constant implied by the full higgsino term: tau / [sin^4 2beta (0.1/Abar_R)^2 (M_S/100 TeV)^2
    # (M_HC/1e16 GeV)^2]; with Hisano et al.'s alpha_p in place of the newer lattice value
    eq19_c = higg_only / (s2b ** 4 * (1 / (10 * abar_r)) ** 2 * (m_s / 10 ** 5) ** 2 * (m_hc / 10 ** 16) ** 2)
    eq19_c_hisano = eq19_c * (al_p / float(LITERATURE["proton_decay_d5_scaling"]["alpha_p"])) ** 2
    return {"tan_beta": tan_beta, "M_S": m_s, "M_HC": m_hc, "A_L": a_l, "Abar_L": abar_l,
            "eq19_constant": eq19_c, "eq19_constant_hisano_alpha_p": eq19_c_hisano,
            "A_R": {f"{i}{j}": val for (i, j), val in a_r.items()}, "Abar_R": abar_r,
            "f_GUT": f, "tau_min": min(taus), "tau_max": max(taus), "tau_higgsino_only": higg_only}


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


def _mm_dag(m: List[List[complex]]) -> List[List[complex]]:
    return [[sum(m[i][k] * m[j][k].conjugate() for k in range(3)) for j in range(3)] for i in range(3)]


def _cmat_mul(a: List[List[complex]], b: List[List[complex]]) -> List[List[complex]]:
    return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


_VEC_T = (Fr(5), Fr(3), Fr(2))            # SU(5) heavy vectors: T_i = C2(SU(5)) - C2(G_i) for (U(1)_Y, SU(2), SU(3)), Part T5c


_B_TRIPLET = (Fr(2, 5), Fr(0), Fr(1))     # the colour-triplet Higgs superfields (3,1,-1/3) + (3b,1,1/3): their one-loop b


def _split_fields() -> Dict[str, List[Any]]:
    sm = [((y, d2, d3), "weyl" if kind == "weyl" else "scalar", copies) for _, d3, d2, y, kind, copies in SM_FIELDS]
    return {"sm": sm, "wino": [((Fr(0), 3, 1), "weyl", 1)], "gluino": [((Fr(0), 1, 8), "weyl", 1)],
            "higgsino": [((Fr(1, 2), 2, 1), "weyl", 1), ((Fr(-1, 2), 2, 1), "weyl", 1)],
            "sfermion": [((y, d2, d3), "scalar", c) for _, d3, d2, y, kind, c in SM_FIELDS if kind == "weyl"]
                        + [((Fr(1, 2), 2, 1), "scalar", 1)]}      # the sfermions and the second Higgs doublet


def _split_b(extra: List[Any]) -> Tuple[List[float], List[List[float]]]:
    b1, b2 = chain_b(("U1", "SU2", "SU3"), _split_fields()["sm"] + extra, GUT_NORM)
    return [float(v) for v in b1], [[float(v) for v in r] for r in b2]


def _split_run(x: Dict[str, float], m_h: float, m_g: float, m_s: float,
               m_w: float | None = None) -> Callable[[float], List[float]]:
    """1/alpha_i(ln mu = t): SM to the lightest threshold, then each multiplet added at its mass (two loops): the
    Higgsinos at m_h, the wino at m_w (default m_h), the gluino at m_g, the sfermions and second Higgs doublet at m_s."""
    f = _split_fields()
    b_sm = [float(v) for v in sm_gauge_b()]
    s2 = [[float(v) for v in r] for r in sm_two_loop_b()]
    m_w = m_h if m_w is None else m_w
    pts = sorted([(m_h, f["higgsino"]), (m_w, f["wino"]), (m_g, f["gluino"]), (m_s, f["sfermion"])], key=lambda p: p[0])
    a, s2w = 1 / x["alpha_em_inv_MZ"], x["s2_hat_Z"]
    inv0 = [float(GUT_NORM) * (1 - s2w) / a, s2w / a, 1 / x["alpha_s_MZ"]]

    def at(tg: float) -> List[float]:
        v, t0, extra, b1, b2 = list(inv0), math.log(x["M_Z"]), [], b_sm, s2
        for m, fl in pts + [(math.exp(tg), None)]:
            tm = min(math.log(m), tg)
            if tm > t0:
                v, t0 = _run_inv(v, b1, b2, t0, tm, 2), tm
            if fl:
                extra += fl
                b1, b2 = _split_b(extra)
        return v
    return at


def _split_vec_shift(k: float) -> List[float]:
    """The two unification residual shifts (U(1) - SU(2), SU(3) - SU(2)) from the heavy vectors' MS-bar constants and the
    colour-triplet Higgs at M_HC = k M_GUT (its b between M_GUT and M_HC)."""
    t, bt = _VEC_T, _B_TRIPLET
    lk = math.log(k)
    return [float(t[0] - t[1]) / (12 * math.pi) + float(bt[0] - bt[1]) * lk / (2 * math.pi),
            float(t[2] - t[1]) / (12 * math.pi) + float(bt[2] - bt[1]) * lk / (2 * math.pi)]


def _split_solve(x: Dict[str, float], m_h: float, m_g: float, k: float,
                 m_w: float | None = None) -> Dict[str, float] | None:
    sh = _split_vec_shift(k)
    m_w = m_h if m_w is None else m_w
    h = num("t17_fd")
    for l_s in (6, 8, 10, 12):
        u = [math.log(10.0 ** l_s), math.log(2 * 10 ** 16)]

        def res(u_: List[float]) -> List[float]:
            v = _split_run(x, m_h, m_g, math.exp(u_[0]), m_w)(u_[1])
            return [v[0] - v[1] + sh[0], v[2] - v[1] + sh[1]]
        ok = False
        for _ in range(int(num("unif_iterations")) + 20):
            f0 = res(u)
            if max(abs(v_) for v_ in f0) < num("unif_tol"):
                ok = True
                break
            jac = []
            for j in range(2):
                d = list(u)
                d[j] += h
                fk = res(d)
                jac.append([(fk[i] - f0[i]) / h for i in range(2)])
            a_, b_, c_, d_ = jac[0][0], jac[1][0], jac[0][1], jac[1][1]
            det = a_ * d_ - b_ * c_
            if abs(det) < num("unif_tol") ** 2:
                break
            u = [u[0] - (d_ * f0[0] - b_ * f0[1]) / det, u[1] - (-c_ * f0[0] + a_ * f0[1]) / det]
            if not all(math.isfinite(v_) for v_ in u) or abs(u[1]) > 60 or abs(u[0]) > 60:
                break
        if ok and math.log(max(m_h, m_g, m_w)) <= u[0] < u[1]:
            v = _split_run(x, m_h, m_g, math.exp(u[0]), m_w)(u[1])
            return {"M_S": math.exp(u[0]), "M_GUT": math.exp(u[1]), "inv_alpha_GUT": v[1] + float(_VEC_T[1]) / (12 * math.pi)}
    return None


# 6t17b. The light states' effect on lambda. Below M_S the Higgsinos, wino and bino keep the gaugino Yukawas the MSSM's gauge
# interactions leave behind: -L = (1/sqrt2) H^dag (gu sigma^a W^a + gpu B) H~u + (1/sqrt2) H^T eps (-gd sigma^a W^a + gpd B) H~d
# + h.c., matched at M_S to gu = g sin b, gpu = g' sin b, gd = g cos b, gpd = g' cos b. Their one-loop terms in beta_lambda,
# beta_yt and their own running are not quoted: tools/review_split_susy_betas.py derives every coefficient from the general
# Machacek-Vaughn formulas (two-component fermions, real scalars) and checks these closed forms at random points; the
# self-checks reduce them to the SM's lambda and y_t when the gaugino Yukawas vanish. V = lambda |H|^4, g' for Y = 1/2.
def split_delta_lambda(lam: float, gu: float, gpu: float, gd: float, gpd: float) -> float:
    return (2 * lam * (3 * gu ** 2 + gpu ** 2 + 3 * gd ** 2 + gpd ** 2)
            - (5 * (gu ** 4 + gd ** 4) / 2 + (gpu ** 4 + gpd ** 4) / 2 + gu ** 2 * gpu ** 2 + gd ** 2 * gpd ** 2
               + gu ** 2 * gd ** 2 + gpu ** 2 * gpd ** 2 + 2 * gu * gpu * gd * gpd))


def split_delta_yt(yt: float, gu: float, gpu: float, gd: float, gpd: float) -> float:
    return yt * (3 * (gu ** 2 + gd ** 2) + gpu ** 2 + gpd ** 2) / 2


def split_one_loop(lam: float, g3: float, g2: float, gp: float, yt: float, gu: float, gpu: float, gd: float,
                   gpd: float) -> List[float]:
    """16 pi^2 x one-loop betas of (lambda, y_t, gu, gpu, gd, gpd) below M_S (the SM's terms included)."""
    bl = (24 * lam ** 2 - 3 * lam * (3 * g2 ** 2 + gp ** 2) + 12 * lam * yt ** 2 - 6 * yt ** 4
          + 3 * (2 * g2 ** 4 + (g2 ** 2 + gp ** 2) ** 2) / 8 + split_delta_lambda(lam, gu, gpu, gd, gpd))
    byt = yt * (9 * yt ** 2 / 2 - 8 * g3 ** 2 - 9 * g2 ** 2 / 4 - 17 * gp ** 2 / 12) + split_delta_yt(yt, gu, gpu, gd, gpd)
    gw, gb = (33 * g2 ** 2 + 3 * gp ** 2) / 4, (9 * g2 ** 2 + 3 * gp ** 2) / 4
    bgu = gu * (3 * yt ** 2 - gw + 11 * gu ** 2 / 4 + 3 * gpu ** 2 / 4 + gd ** 2 + gpd ** 2 / 2) + gpu * gd * gpd
    bgd = gd * (3 * yt ** 2 - gw + 11 * gd ** 2 / 4 + 3 * gpd ** 2 / 4 + gu ** 2 + gpu ** 2 / 2) + gpd * gu * gpu
    bgpu = gpu * (3 * yt ** 2 - gb + 9 * gu ** 2 / 4 + 5 * gpu ** 2 / 4 + 3 * gd ** 2 / 2 + 2 * gpd ** 2) + 3 * gu * gd * gpd
    bgpd = gpd * (3 * yt ** 2 - gb + 9 * gd ** 2 / 4 + 5 * gpd ** 2 / 4 + 3 * gu ** 2 / 2 + 2 * gpu ** 2) + 3 * gd * gu * gpu
    return [bl, byt, bgu, bgpu, bgd, bgpd]


def split_matching(state: List[float], tan_beta: float) -> List[float]:
    """(gu, gpu, gd, gpd) at M_S from the gauge couplings and tan(beta)."""
    sb, cb = tan_beta / math.sqrt(1 + tan_beta ** 2), 1 / math.sqrt(1 + tan_beta ** 2)
    g2, gp = state[1], state[0] * math.sqrt(float(GUT_NORM))
    return [g2 * sb, gp * sb, g2 * cb, gp * cb]


def _split_rge(fields: List[Any], wino_on: bool, bino_on: bool) -> Callable[[List[float], int], List[float]]:
    """(g1, g2, g3, y_t, y_b, y_tau, lambda, gu, gpu, gd, gpd): the SM's three-loop rhs plus the light states' gauge b (one
    and two loops) and, where their states are light, the gaugino Yukawas' one-loop terms."""
    sm = sm_rge(3)
    b1s = [float(v) for v in sm_gauge_b()]
    b2s = [[float(v) for v in r] for r in sm_two_loop_b()]
    b1, b2 = _split_b(fields) if fields else (b1s, b2s)
    db1 = [a - b for a, b in zip(b1, b1s)]
    db2 = [[a - b for a, b in zip(r, q)] for r, q in zip(b2, b2s)]
    rt = math.sqrt(float(GUT_NORM))
    k = 16 * math.pi ** 2
    mask = [1 if wino_on else 0, 1 if bino_on else 0] * 2

    def rhs(v: List[float], nf: int) -> List[float]:
        out = sm(v[:7], nf)
        a = [g * g for g in v[:3]]
        for i, g in enumerate(v[:3]):
            out[i] += db1[i] * g ** 3 / k + g ** 3 * sum(db2[i][j] * a[j] for j in range(3)) / k ** 2
        if not bino_on:
            return out + [0.0] * 4
        g1, g2, g3, yt, _, _, lam, gu, gpu, gd, gpd = v
        full = split_one_loop(lam, g3, g2, g1 * rt, yt, gu, gpu, gd, gpd)
        out[3] += split_delta_yt(yt, gu, gpu, gd, gpd) / k
        out[6] += split_delta_lambda(lam, gu, gpu, gd, gpd) / k
        return out + [m * b / k for m, b in zip(mask, full[2:])]
    return rhs


def split_state_ms(low: Tuple[float, List[float]], light: Dict[str, float], m_s: float, tan_beta: float) -> List[float]:
    """The state at M_S from the SM state (M_t, couplings) for the light states {"higgsino", "wino", "gluino": mass}: the
    bino sits with the Higgsinos; the bino's Yukawas act where the Higgsinos are light, the wino's where both are; the
    gaugino Yukawas are shot to their matching values at M_S."""
    big_mt, state = low
    steps = int(num("crit_steps_per_efold"))
    f = _split_fields()
    pts = sorted((m, n) for n, m in light.items() if m < m_s)
    first = pts[0][0] if pts else m_s
    st = integrate_ln_mu(state, big_mt, first, sm_rge(3), [], steps) + [0.0] * 4
    guess = split_matching(st, tan_beta)
    tol = num("resistance_engine_tol") / 10
    y = st
    for _ in range(int(num("crit_iterations"))):
        y, mu, on, fields = list(st), first, set(), []
        for m, n in pts + [(m_s, None)]:
            if m > mu:
                y = integrate_ln_mu(y, mu, m, _split_rge(fields, "higgsino" in on and "wino" in on, "higgsino" in on),
                                    [], steps)
                mu = m
            if n:
                before = ("higgsino" in on and "wino" in on, "higgsino" in on)
                on.add(n)
                fields = fields + f[n]
                after = ("higgsino" in on and "wino" in on, "higgsino" in on)
                if after[0] and not before[0]:
                    y[7], y[9] = guess[0], guess[2]
                if after[1] and not before[1]:
                    y[8], y[10] = guess[1], guess[3]
        if "higgsino" not in on:
            return y
        want = split_matching(y, tan_beta)
        idx = [0, 1, 2, 3] if "wino" in on else [1, 3]
        if max(abs(y[7 + i] / want[i] - 1) for i in idx) < tol:
            return y
        for i in idx:
            guess[i] *= want[i] / y[7 + i]
    return y


def split_low_state(overrides: Dict[str, float] | None = None) -> Tuple[float, List[float]]:
    """(M_t, the SM couplings at M_t) at Part L's order, SMDR-anchored, for the measured Higgs mass."""
    big_mt, _, full = anchored_state(overrides, _comparison("m_h")[0], smdr_offsets())
    return big_mt, full


def split_r_scale(low: Tuple[float, List[float]], light: Dict[str, float]) -> float:
    """R: M_S where lambda(M_S) = 0 at tan(beta) = 1 (bisection in ln mu above every light mass, up to M_P), or NaN."""
    lo, hi = math.log(max(list(light.values()) + [low[0]])), math.log(planck_units()["E_P_GeV"])
    lam = lambda t: split_state_ms(low, light, math.exp(t), 1)[6]
    if lam(lo) < 0 or lam(hi) > 0:
        return math.nan
    while hi - lo > num("resistance_engine_tol"):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if lam(mid) > 0 else (lo, mid)
    return math.exp((lo + hi) / 2)


def split_r_gluino(x: Dict[str, float], low: Tuple[float, List[float]], m_dm: float, m_w: float, k: float,
                   lo_g: float, hi_g: float, kappa: float = 1) -> Dict[str, float] | None:
    """The gluino mass where unification's M_S equals R's (R's matching at mu = kappa M_S): a scan of
    num("split_scan_points") points in ln M_g, then bisection inside the first bracket where both sides have a solution."""
    def gap(lg: float) -> float:
        m_g = math.exp(lg)
        u = _split_solve(x, m_dm, m_g, k, m_w)
        r = split_r_scale(low, {"higgsino": m_dm, "wino": m_w, "gluino": m_g})
        return math.log(u["M_S"]) - math.log(r / kappa) if (u and math.isfinite(r)) else math.nan
    n = int(num("split_scan_points"))
    grid = [math.log(lo_g) + i * (math.log(hi_g) - math.log(lo_g)) / (n - 1) for i in range(n)]
    vals = [gap(g) for g in grid]
    for a, b, fa, fb in zip(grid, grid[1:], vals, vals[1:]):
        if math.isfinite(fa) and math.isfinite(fb) and fa * fb <= 0:
            while b - a > num("resistance_engine_tol"):
                m = (a + b) / 2
                fm = gap(m)
                if not math.isfinite(fm):
                    break
                if (fm > 0) == (fa > 0):
                    a, fa = m, fm
                else:
                    b, fb = m, fm
            m_g = math.exp((a + b) / 2)
            u = _split_solve(x, m_dm, m_g, k, m_w)
            return dict(u, M_g=m_g, M_S_R=split_r_scale(low, {"higgsino": m_dm, "wino": m_w, "gluino": m_g}) / kappa)
    return None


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


def _tension(lo: float, hi: float, s_lo: float, s_hi: float, name: str) -> Dict[str, Any]:
    meas, up, dn = _comparison(name)
    if lo <= meas <= hi:
        return {"inside": True, "n_sigma": 0.0}
    if meas < lo:
        n = (lo - meas) / math.hypot(s_lo, up)
    else:
        n = (meas - hi) / math.hypot(s_hi, dn)
    return {"inside": False, "n_sigma": n}


def run_flavour(scales: Sequence[float], steps: int, grid: int) -> Dict[str, Any]:
    min_step = num("pattern_search_min_step")
    central = FlavourRunner(_float_inputs(), steps)
    ratios = central.ratios_at(scales)

    # input variations for uncertainty propagation (+/- 1 sigma, central differences)
    varied = {}
    for name in FLAVOUR_UNCERTAIN:
        varied[name] = tuple(FlavourRunner(_float_inputs({name: inp(name) + s * sig(name)}), steps)
                             .ratios_at(scales) for s in (1, -1))

    results = {}
    for mu in sorted(scales):
        r = ratios[mu]
        tex = texture_at(r)
        bands = phase_bands(tex["coef"], grid, min_step)
        tex_var = {name: tuple(texture_at(v[mu]) for v in pair) for name, pair in varied.items()}
        for k, band in bands.items():
            for edge in ("lo", "hi"):
                s, t = band[edge + "_phases"]
                var2 = 0.0
                for name in FLAVOUR_UNCERTAIN:
                    fp = ckm_observables(ckm_matrix(tex_var[name][0]["coef"], s, t))[k]
                    fm = ckm_observables(ckm_matrix(tex_var[name][1]["coef"], s, t))[k]
                    var2 += ((fp - fm) / 2) ** 2
                band["sigma_" + edge] = math.sqrt(var2)
            band["vs_measurement"] = _tension(band["lo"], band["hi"], band["sigma_lo"], band["sigma_hi"], k)
        results[mu] = {"ratios": r, "texture": tex, "bands": bands}
    return {"runner": central, "ratios": ratios, "scales": results, "varied": varied}


def _derived_vub_over_vcb() -> None:
    """The measured |V_ub/V_cb|, formed from the two PDG fit values (correlation neglected)."""
    vub, ub_up, ub_dn = _comparison("V_ub")
    vcb, cb_up, cb_dn = _comparison("V_cb")
    ratio = vub / vcb
    up = ratio * math.hypot(ub_up / vub, cb_dn / vcb)
    dn = ratio * math.hypot(ub_dn / vub, cb_up / vcb)
    COMPARISONS["V_ub/V_cb"] = {"value": (repr(ratio), repr(up), repr(dn)),
                                "source": "ratio of the PDG 2024 fit values of |V_ub| and |V_cb|"}


def _wrap(text: str, indent: int, width: int = 78) -> str:
    lines, cur = [], " " * indent
    for word in text.split():
        if len(cur) + len(word) + 1 > width and cur.strip():
            lines.append(cur.rstrip())
            cur = " " * (indent + 2)
        cur += word + " "
    lines.append(cur.rstrip())
    return "\n".join(lines)



# =============================================================================
# S. THE SPLIT STAGES
# =============================================================================
STAGES: Dict[str, Dict[str, Any]] = {
    "planck_units": {"part": "H1", "level": "exact", "assumes": "none"},
    "split_dm": {"part": "S1", "level": "conditional",
                 "assumes": "the Higgsinos are the dark matter: tree-level freeze-out of a Dirac doublet (Part AA3)"},
    "split_central": {"part": "S1", "level": "conditional",
                      "assumes": "R at M_S (tan beta = 1); the wino at the Higgsino mass; M_HC = M_GUT; the light states' "
                                 "one-loop terms in the running of lambda, the SM's three-loop running otherwise"},
    "split_k": {"part": "S2", "level": "conditional", "assumes": "the colour-triplet Higgs on the grid SPLIT_K"},
    "split_wino": {"part": "S3", "level": "conditional", "assumes": "the wino on the grid SPLIT_WINO, heavier than the Higgsinos"},
    "self_checks": {"part": "-", "level": "validation", "assumes": "tests the calculation, not the physics"},
}
CROSS_EDGES: Dict[Tuple[str, str], str] = {}

SPLIT_K = (Fr(1, 100), Fr(3, 100), Fr(1, 10), Fr(3, 10), Fr(1), Fr(3), Fr(10))       # M_HC / M_GUT tried (S2)
SPLIT_WINO = (Fr(1), Fr(2), Fr(5), Fr(10), Fr(20), Fr(50), Fr(100))                  # M_wino / M_Higgsino tried (S3)
SPLIT_KAPPA = (Fr(1, 2), Fr(2))                                                       # R's matching scale / M_S (S1)
SPLIT_DM_SHIFT = (Fr(9, 10), Fr(11, 10))      # the dark-matter mass +- 10%: Sommerfeld and mixing are not in freeze-out
SPLIT_INPUTS = ("M_t", "alpha_s_MZ")          # the inputs whose errors move the gluino most (S1)
SPLIT_DM_NAME = "fermion doublet (10's (1,2,+-1/2), Dirac)"


def split_dm() -> Dict[str, float]:
    return dm_relic_mass(SPLIT_DM_NAME, _comparison("Omega_c_h2")[0])


def _split_case(case: Tuple[str, Any], m_dm: float) -> Dict[str, Any] | None:
    """One S1 solve: ("central", None), (input name, sign), ("M_DM", factor) or ("kappa", factor)."""
    name, f_ = case
    x = _float_inputs()
    over = {name: x[name] + f_ * sig(name)} if name in SPLIT_INPUTS else None
    xs = _float_inputs(over)
    m = m_dm * float(f_) if name == "M_DM" else m_dm
    lim_g = _comparison("m_gluino_lhc_GeV")[0]
    return split_r_gluino(xs, split_low_state(over), m, m, 1.0, lim_g / 2, 10 ** 4,
                          kappa=float(f_) if name == "kappa" else 1)


def mssm_top_max(state: List[float], m_s: float, m_gut: float) -> float:
    """Largest MSSM top Yukawa between M_S and M_GUT at tan beta = 1 (y_t/sin b, y_b/cos b, y_tau/cos b at M_S)."""
    r2 = math.sqrt(2)
    y = list(state[:3]) + [state[3] * r2, state[4] * r2, state[5] * r2]
    rhs = yukawa_rhs("MSSM")
    best, mu = y[3], m_s
    n = int(num("split_scan_points"))
    for i in range(1, n + 1):
        nxt = m_s * (m_gut / m_s) ** (i / n)
        y = integrate_ln_mu(y, mu, nxt, rhs, [], int(num("rg_steps_per_efold")))
        mu = nxt
        best = max(best, y[3])
    return best


def split_central(dm: Dict[str, float]) -> Dict[str, Any]:
    m_dm = dm["M_GeV"]
    cases: List[Tuple[str, Any]] = [("central", 0)] + [(n, s_) for n in SPLIT_INPUTS for s_ in (1, -1)]
    cases += [("M_DM", f_) for f_ in SPLIT_DM_SHIFT] + [("kappa", f_) for f_ in SPLIT_KAPPA]
    sols = _parallel_map(lambda i: _split_case(cases[i], m_dm), len(cases))
    c = sols[0]
    out: Dict[str, Any] = {"M_DM": m_dm, "cases": list(zip(cases, sols)), "c": c}
    if not c:
        return out
    low = split_low_state()
    y = split_state_ms(low, {"higgsino": m_dm, "wino": m_dm, "gluino": c["M_g"]}, c["M_S"], 1)
    d = [s_["M_g"] - c["M_g"] if s_ else math.nan for s_ in sols[1:]]
    n_in = len(SPLIT_INPUTS)
    err_in = math.sqrt(sum(((d[2 * i] - d[2 * i + 1]) / 2) ** 2 for i in range(n_in + 1)))
    err_th = abs(d[2 * n_in + 2] - d[2 * n_in + 3]) / 2
    sm_mu = split_r_scale(low, {})
    x = _float_inputs()
    steps, grid = int(num("rg_steps_per_efold")), int(num("phase_grid"))
    flav = run_flavour(sorted([FlavourRunner(x, steps).mt_msbar, c["M_S"]]), steps, grid)
    try:
        tau5 = proton_decay_d5(flav, c["M_S"], c["M_GUT"], 1.0)["tau_max"]
    except OverflowError:
        tau5 = math.nan
    out.update(state_ms=y, err_in=err_in, err_th=err_th, sm_mu=sm_mu, tau5=tau5, top=mssm_top_max(y, c["M_S"], c["M_GUT"]))
    return out


def split_k(dm: Dict[str, float]) -> Dict[str, Any]:
    m_dm = dm["M_GeV"]
    x = _float_inputs()
    lim_g = _comparison("m_gluino_lhc_GeV")[0]
    steps, grid = int(num("rg_steps_per_efold")), int(num("phase_grid"))

    def one(i: int) -> Dict[str, Any] | None:
        k = float(SPLIT_K[i])
        r = split_r_gluino(x, split_low_state(), m_dm, m_dm, k, lim_g / 2, 10 ** 6)
        if not r:
            return None
        flav = run_flavour(sorted([FlavourRunner(x, steps).mt_msbar, r["M_S"]]), steps, grid)
        try:
            tau = proton_decay_d5(flav, r["M_S"], r["M_GUT"] * k, 1.0)["tau_max"]
        except OverflowError:
            tau = math.nan
        return dict(r, k=k, tau5=tau)
    return {"rows": _parallel_map(one, len(SPLIT_K))}


def split_wino(dm: Dict[str, float]) -> Dict[str, Any]:
    m_dm = dm["M_GeV"]
    x = _float_inputs()
    lim_g = _comparison("m_gluino_lhc_GeV")[0]
    a_l = proton_long_distance(FlavourRunner(x, int(num("rg_steps_per_efold"))), x)

    def one(i: int) -> Dict[str, Any] | None:
        m_w = m_dm * float(SPLIT_WINO[i])
        r = split_r_gluino(x, split_low_state(), m_dm, m_w, 1.0, lim_g / 2, 10 ** 6)
        if not r:
            return None
        return dict(r, M_W=m_w, tau6=proton_lifetime(x, r["M_GUT"], 1 / r["inv_alpha_GUT"], r["M_S"], a_l))
    return {"rows": _parallel_map(one, len(SPLIT_WINO))}


def split_band(cen: Dict[str, Any], kk: Dict[str, Any], ww: Dict[str, Any]) -> Dict[str, Any]:
    lim_g, lim5, lim6 = (_comparison(n)[0] for n in ("m_gluino_lhc_GeV", "tau_p_K_nu", "tau_p_e_pi0"))
    ok = [r for r in kk["rows"] if r and r["M_g"] >= lim_g and math.isfinite(r["tau5"]) and r["tau5"] >= lim5]
    ok += [r for r in ww["rows"] if r and r["M_g"] >= lim_g and r["tau6"] >= lim6]
    if not ok:
        return {"ok": []}
    return {"ok": ok, "g_lo": min(r["M_g"] for r in ok), "g_hi": max(r["M_g"] for r in ok),
            "s_lo": min(r["M_S"] for r in ok), "s_hi": max(r["M_S"] for r in ok),
            "gut_lo": min(r["M_GUT"] for r in ok), "gut_hi": max(r["M_GUT"] for r in ok)}


def predictions(res: Dict[str, Any]) -> List[Dict[str, str]]:
    c, b = res["split_central"], res["split_band"]
    out = [{"quantity": "tan(beta)", "value": "1", "fixed_by": "R at M_S: lambda(M_S) = (g^2 + g'^2) cos^2(2 beta)/8 = 0"},
           {"quantity": "Higgsino dark matter", "value": f"{c['M_DM']:.0f} GeV", "fixed_by": "freeze-out (Part AA3)"}]
    if c["c"]:
        out.append({"quantity": "gluino mass (wino at the Higgsino mass, M_HC = M_GUT)",
                    "value": f"{c['c']['M_g'] / 1e3:.2f} +- {math.hypot(c['err_in'], c['err_th']) / 1e3:.2f} TeV",
                    "fixed_by": "R's M_S and the two unification conditions"})
    if b["ok"]:
        out.append({"quantity": "gluino mass, the two free masses anywhere allowed", "value":
                    f"{b['g_lo'] / 1e3:.2f} to {b['g_hi'] / 1e3:.1f} TeV",
                    "fixed_by": "the same, with the LHC and the proton bounding the colour-triplet and wino masses"})
        out.append({"quantity": "M_S", "value": f"{b['s_lo']:.1e} to {b['s_hi']:.1e} GeV", "fixed_by": "R"})
    return out


def self_checks_split(res: Dict[str, Any]) -> List[Tuple[str, bool, str]]:
    out: List[Tuple[str, bool, str]] = []
    add = lambda n, ok, d="": out.append((n, bool(ok), d))
    c = res["split_central"]
    tol = num("resistance_engine_tol")
    if c["c"]:
        cc = c["c"]
        add("S1: at the solution unification's M_S and R's agree (to the bisection's tolerance in ln M_g, times the slope)",
            abs(math.log(cc["M_S"] / cc["M_S_R"])) < 10 * tol,
            f"{cc['M_S']:.4e} vs {cc['M_S_R']:.4e} GeV")
        g2s = c["state_ms"][1] ** 2 + float(GUT_NORM) * c["state_ms"][0] ** 2
        add("S1: at M_S the quartic is on R's wall (|lambda| small against the tree-level scale (g^2 + g'^2)/8)",
            abs(c["state_ms"][6]) < tol * g2s / 8 * 10, f"lambda = {c['state_ms'][6]:.1e}")
        add("S1: the light states move R's scale below the SM's (the SM alone: lambda = 0 at its instability scale)",
            c["sm_mu"] > cc["M_S_R"], f"SM {c['sm_mu']:.3e} GeV, split {cc['M_S_R']:.3e} GeV")
        add("S1: the MSSM top Yukawa stays perturbative from M_S to M_GUT at tan beta = 1", c["top"] < PERTURBATIVE_LIMIT,
            f"largest {c['top']:.3f}")
        k1 = [r for r in res["split_k"]["rows"] if r and r["k"] == 1]
        add("S2 against S1: the k = 1 row is the central solution", k1 and abs(k1[0]["M_g"] / cc["M_g"] - 1) < 10 * tol,
            f"{k1[0]['M_g']:.1f} vs {cc['M_g']:.1f} GeV" if k1 else "no row")
        w1 = [r for r in res["split_wino"]["rows"] if r and r["M_W"] == c["M_DM"]]
        add("S3 against S1: the wino-at-the-Higgsino-mass row is the central solution",
            w1 and abs(w1[0]["M_g"] / cc["M_g"] - 1) < 10 * tol, f"{w1[0]['M_g']:.1f} vs {cc['M_g']:.1f} GeV" if w1 else "no row")
    # the shared split running
    rt, kk = math.sqrt(float(GUT_NORM)), 16 * math.pi ** 2
    v = [g * (1 + (i + 1) / 10) for i, g in enumerate([1 / 2, 2 / 3, 1, 9 / 10, 0, 0, 1 / 8])]
    one = sm_rge(1)(v, 6)
    sp = split_one_loop(v[6], v[2], v[1], v[0] * rt, v[3], 0, 0, 0, 0)
    add("the split one-loop betas with the gaugino Yukawas off are the SM's lambda and y_t",
        max(abs(sp[0] - kk * one[6]), abs(sp[1] - kk * one[3])) < num("check_lit_tol"))
    sym = split_one_loop(v[6], v[2], v[1], v[0] * rt, v[3], 1 / 3, 1 / 5, 2 / 3, 1 / 7)
    mir = split_one_loop(v[6], v[2], v[1], v[0] * rt, v[3], 2 / 3, 1 / 7, 1 / 3, 1 / 5)
    add("the split betas are symmetric under H~u <-> H~d (gu <-> gd, gpu <-> gpd)",
        max(abs(sym[0] - mir[0]), abs(sym[1] - mir[1]), abs(sym[2] - mir[4]), abs(sym[3] - mir[5])) < num("check_lit_tol"))
    add("the dark-matter mass is Part AA3's freeze-out", abs(res["split_dm"]["M_GeV"] - c["M_DM"]) == 0)
    return out


def run(prec: int | None = None) -> Dict[str, Any]:
    prec = int(prec or NUMERICS["precision_digits"])
    _TRACE.update(stage=None, inputs={}, uses={}, keys={})
    _derived_vub_over_vcb()
    planck = _stage("planck_units", planck_units)
    dm = _stage("split_dm", split_dm)
    cen = _stage("split_central", lambda: split_central(dm))
    kk = _stage("split_k", lambda: split_k(dm))
    ww = _stage("split_wino", lambda: split_wino(dm))
    res = {"planck": planck, "split_dm": dm, "split_central": cen, "split_k": kk, "split_wino": ww,
           "split_band": split_band(cen, kk, ww), "changed_inputs": dict(_TRACE.get("set", {})), "precision": prec}
    res["predictions"] = predictions(res)
    _TRACE["stage"] = "self_checks"
    _TRACE["inputs"].setdefault("self_checks", set())
    res["checks"] = self_checks_split(res)
    return res


# =============================================================================
# REPORT
# =============================================================================
def report(res: Dict[str, Any]) -> str:
    out: List[str] = []
    w = out.append
    bar = "=" * 78
    c, kk, ww, b = res["split_central"], res["split_k"], res["split_wino"], res["split_band"]
    lim_g, lim5, lim6 = (_comparison(n)[0] for n in ("m_gluino_lhc_GeV", "tau_p_K_nu", "tau_p_e_pi0"))
    w(bar)
    w(f"STUR Physics Lab, {VERSION}: nothing tuned, nothing fitted")
    w(bar)
    w(f"Inputs: {len(INPUTS)} measured or defined constants (INPUTS). Comparisons: {len(COMPARISONS)} measured results,"
      " never used in a calculation.")
    for name, val in res["changed_inputs"].items():
        w(f"  CHANGED INPUT (--set): {name} = {val} instead of {INPUTS[name]['value']}; every stage it reaches is recalculated")
    w(_wrap("The principle R: at a hypothesis's first threshold the Higgs quartic of the theory below vanishes. In split "
            "supersymmetry that threshold is M_S and the matching is lambda(M_S) = (g^2 + g'^2) cos^2(2 beta)/8, so R gives "
            "tan(beta) = 1 and puts M_S where lambda crosses zero; gauge unification then gives the gluino. The Higgsinos are "
            f"the dark matter at M_DM = {c['M_DM']:.0f} GeV (freeze-out).", 0))
    w("")
    w("S1. THE GLUINO, WINO AT THE HIGGSINO MASS, COLOUR-TRIPLET HIGGS AT M_GUT")
    w("-" * 78)
    cc = c["c"]
    if not cc:
        w("  no gluino mass between the LHC bound / 2 and 10 TeV satisfies R and unification together")
    else:
        w(f"  M_g = {cc['M_g'] / 1e3:.2f} TeV, M_S = {cc['M_S']:.3e} GeV (R: {cc['M_S_R']:.3e}), M_GUT = {cc['M_GUT']:.3e} GeV,"
          f" 1/alpha_GUT = {cc['inv_alpha_GUT']:.1f}")
        y = c["state_ms"]
        w(f"  at M_S: lambda = {y[6]:.1e}, y_t = {y[3]:.4f}, gu = gd = {y[7]:.4f}, gpu = gpd = {y[8]:.4f}")
        w(f"  the SM alone: lambda = 0 at {c['sm_mu']:.3e} GeV; the light states move R's scale down by a factor "
          f"{c['sm_mu'] / cc['M_S_R']:.0f}")
        w("  sensitivity (M_g in TeV):")
        for (name, f_), s_ in c["cases"][1:]:
            lab = f"{f_:+d} sigma" if name in SPLIT_INPUTS else f"x {float(f_):.2f}"
            w(f"    {name:<10} {lab:<8} {'no solution' if not s_ else format(s_['M_g'] / 1e3, '.3f')}")
        w(_wrap("Theory error: R's matching scale from M_S/2 to 2 M_S (the missing one-loop matching and two-loop gaugino "
                "terms); the stop threshold adds nothing, since R at tan(beta) = 1 needs it to vanish too (X_t/M_S = 0 or "
                "sqrt 12).", 2))
        w(f"  M_g = {cc['M_g'] / 1e3:.2f} +- {c['err_in'] / 1e3:.2f} (inputs, dark-matter mass) +- {c['err_th'] / 1e3:.2f} "
          f"(theory) TeV = {cc['M_g'] / 1e3:.2f} +- {math.hypot(c['err_in'], c['err_th']) / 1e3:.2f} TeV")
        w(f"  checks: MSSM top Yukawa at tan beta = 1 up to M_GUT at most {c['top']:.3f} (limit {PERTURBATIVE_LIMIT:.3f}); "
          f"LHC M_g > {lim_g / 1e3:.1f} TeV: {'ok' if cc['M_g'] > lim_g else 'FAIL'}; p -> K+ nubar {c['tau5']:.1e} yr "
          f"(limit {lim5:.1e}): {'ok' if c['tau5'] >= lim5 else 'FAIL'}")
    w("")
    w("S2. THE COLOUR-TRIPLET HIGGS MASS M_HC = k M_GUT, NOT FIXED BY ANYTHING HERE")
    w("-" * 78)
    w(f"  {'k':>7} {'M_g (TeV)':>10} {'M_S (GeV)':>11} {'M_GUT (GeV)':>12} {'d5 tau (yr)':>12}")
    for k_, r in zip(SPLIT_K, kk["rows"]):
        if not r:
            w(f"  {float(k_):7.2f}   no solution with M_g between {lim_g / 2e3:.1f} and 1000 TeV")
            continue
        tag = ", ".join(t for t, bad in (("LHC-excluded", r["M_g"] < lim_g),
                                         ("p decay FAIL", not (math.isfinite(r["tau5"]) and r["tau5"] >= lim5))) if bad)
        w(f"  {r['k']:7.2f} {r['M_g'] / 1e3:10.2f} {r['M_S']:11.2e} {r['M_GUT']:12.2e} {r['tau5']:12.1e} {tag or 'ok'}")
    w("")
    w("S3. THE WINO UNTIED FROM THE HIGGSINOS (HEAVIER), M_HC = M_GUT")
    w("-" * 78)
    w(f"  {'M_W (GeV)':>9} {'M_g (TeV)':>10} {'M_S (GeV)':>11} {'M_GUT (GeV)':>12} {'d6 tau (yr)':>12}")
    for f_, r in zip(SPLIT_WINO, ww["rows"]):
        if not r:
            w(f"  {float(f_) * c['M_DM']:9.0f}   no solution with M_g between {lim_g / 2e3:.1f} and 1000 TeV")
            continue
        tag = ", ".join(t for t, bad in (("LHC-excluded", r["M_g"] < lim_g), ("p decay FAIL", r["tau6"] < lim6)) if bad)
        w(f"  {r['M_W']:9.0f} {r['M_g'] / 1e3:10.2f} {r['M_S']:11.2e} {r['M_GUT']:12.2e} {r['tau6']:12.1e} {tag or 'ok'}")
    w("")
    w("S4. THE BAND")
    w("-" * 78)
    if b["ok"]:
        w(_wrap(f"RESULT: the gluino lies between {b['g_lo'] / 1e3:.2f} and {b['g_hi'] / 1e3:.1f} TeV where the LHC and the "
                "proton allow, its lightest value with the wino at the Higgsino mass and the colour-triplet Higgs at "
                f"M_GUT. Fixed throughout: tan(beta) = 1, Higgsino dark matter at {c['M_DM']:.0f} GeV, M_S between "
                f"{b['s_lo']:.1e} and {b['s_hi']:.1e} GeV, M_GUT between {b['gut_lo']:.1e} and {b['gut_hi']:.1e} GeV. "
                "Nothing here gives neutrino masses, an axion or the baryon asymmetry: split SUSY with R is a prediction "
                "for the gluino, not a complete hypothesis.", 2))
    else:
        w("  RESULT: no point passes the LHC and the proton")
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
    keep = dict(res)
    keep["checks"] = [{"name": n, "pass": ok, "detail": d} for n, ok, d in res["checks"]]
    return conv({"version": VERSION, "inputs": INPUTS, "comparisons": COMPARISONS, "numerics": NUMERICS,
                 "model": {"stages": STAGES}, **keep})


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=f"STUR Physics Lab {VERSION}")
    ap.add_argument("--precision", type=int, default=None, help="Decimal digits for the cosmology")
    ap.add_argument("--json-out", type=str, default=None, help="write every number to this JSON file")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="change one measured input (repeatable); every stage it reaches is redone")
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
