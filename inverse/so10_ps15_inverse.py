#!/usr/bin/env python3
"""
STUR Physics Lab: the inverse sim. The one hypothesis that fails no condition, SO(10) via Pati-Salam with the 126's
(15,2,2) near the intermediate scale (PS+15), run backwards: every measured number is a constraint, solved for the
theory's unknowns, and whatever the data leave free is mapped onto what is still to be measured.

  I1. alpha_1, alpha_2, alpha_3 at M_Z  -> M_I, M_GUT, alpha_GUT            (three data, three unknowns: solved exactly)
  I2. m_h, M_t (with alpha_s)          -> lambda_SM(M_I), and the vacuum's ceiling M_I < mu_0
      eta_B (leptogenesis)             -> the floor M_I >= M_1,min g_R / (2 sqrt(4 pi))
  I3. that window in M_I, pulled back through the potential's heavy spectrum
                                        -> the range of tau(p -> e+ pi0) the data allow
  I4. the three dimension-six channels -> ratios fixed by the CKM matrix and the lattice alone
  I5. the lepton masses and the PMNS data -> the 10 + 126 Yukawas (type I + II fits) -> the Dirac CP phase

A forward scan draws the unknowns from a box and reports how often a prediction comes out; this file instead asks
which values of the unknowns the data allow and reports the extremes of every prediction over that set. Where the
extremes depend on an assumption (the size of the couplings, how far a heavy mass may be tuned below its natural
value), the assumption is a stated parameter and the result is given as a function of it.

THE SAME ROUTINES. Every routine and table below the marker is copied unchanged from sims/so10_flavour.py by
tools/build_inverse.py, and tests/test_inverse.py fails if any copy differs. Only the inverse stages, the self-checks
and the report are written here. Why every other route is excluded is computed in production_v2_2.py and
sims/so10_flavour.py; why PS+15 fails no condition is computed in unified/so10_ps15.py.

One self-contained script. Python 3.8+, standard library only.

THE RULE: NOTHING IN THIS FILE IS TUNED OR FITTED.
  * Every measured number is in INPUTS, with its uncertainty and its source.
  * Every measured number used only to judge the results is in COMPARISONS. Those never enter a calculation.
  * Every numerical-method setting is in NUMERICS; published coefficients are in LITERATURE, each with a self-check.
  tests/test_inverse.py enforces the rule as tests/test_sims.py does for the sims.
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

VERSION = "inverse v1 (SO(10) via Pati-Salam with a light (15,2,2), solved from the data; routines from sims/so10_flavour.py)"

# Everything from here to the layer's own stages is copied unchanged from sims/so10_flavour.py by tools/build_inverse.py.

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


def _minimize(f: Callable[[List[float]], float], x: List[float], steps: List[float],
              min_step: float) -> Tuple[List[float], float]:
    """Compass search: deterministic, derivative-free."""
    best = f(x)
    steps = list(steps)
    while max(steps) > min_step:
        moved = False
        for d in range(len(x)):
            if steps[d] == 0:
                continue
            for sgn in (1, -1):
                y = list(x)
                y[d] += sgn * steps[d]
                v = f(y)
                if v < best:
                    best, x, moved = v, y, True
                    break
            if moved:
                break
        if not moved:
            steps = [s / 2 for s in steps]
    return x, best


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


def proton_channels(x: Dict[str, float], sol: Dict[str, Any], a_l: float, ch: Dict[str, Any],
                    pdk: Dict[str, Any]) -> Dict[str, Any]:
    """Part Q1b at a chain's solution: tau for e+ pi0, nubar K+, nubar pi+, the ratios (the scale, alpha_GUT and every
    threshold cancel in them, the operators' running nearly), and Super-K's limits."""
    tau = {c_: proton_lifetime(x, sol["M_GUT"], sol["alpha_GUT"], None, a_l, ch, sol, channel=c_)
           for c_ in ("e_pi0", "nu_K", "nu_pi")}
    return {"tau": tau, "ratio": {c_: tau[c_] / tau["e_pi0"] for c_ in tau},
            "limit": {"e_pi0": pdk["limit_e_pi0"], "nu_K": pdk["limit_K_nu"], "nu_pi": pdk["limit_pi_nu"]}}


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
# I. THE INVERSE STAGES
# =============================================================================
CHAIN = "PS+15"
HYPOTHESIS = "SO(10) via PS+15"
GAUGE_INPUTS = ("alpha_em_inv_MZ", "s2_hat_Z", "alpha_s_MZ")

STAGES: Dict[str, Dict[str, Any]] = {
    "cosmology": {"part": "A", "level": "conditional", "assumes": "flat LambdaCDM (for the leptogenesis floor's g_s)"},
    "flavour": {"part": "B", "level": "numerical", "assumes": "QCD running of the quark masses; the SM's matrix running"},
    "planck_units": {"part": "H1", "level": "exact", "assumes": "none"},
    "criticality": {"part": "L", "level": "conditional", "assumes": "the SM's three-loop running and matching below M_I"},
    "neutrinos": {"part": "P", "level": "numerical", "assumes": "three light neutrinos"},
    "proton_decay": {"part": "Q", "level": "conditional", "assumes": "Super-K's limits; A_L at two loops"},
    "baryon_asymmetry": {"part": "S", "level": "conditional",
                         "assumes": "leptogenesis: hierarchical right-handed neutrinos, thermal, efficiency kappa <= 1"},
    "inverse_gauge": {"part": "I1", "level": "conditional",
                      "assumes": "SO(10) -> Pati-Salam -> SM, the (15,2,2) at M_I, the inert doublet at its freeze-out "
                                 "mass; two-loop running with MS-bar vector constants"},
    "inverse_window": {"part": "I2", "level": "conditional",
                       "assumes": "the vacuum condition lambda_SM(M_I) > 0 (Part T15g), the SM alone below M_I (no inert "
                                  "doublet in the cap) and no threshold at M_I; M_1 <= 2 sqrt(4 pi) M_I/g_R"},
    "inverse_potential": {"part": "I3", "level": "conditional",
                          "assumes": "T9-T11's potential with the (15,2,2) light; leading-log thresholds; the coupling "
                                     "box and the cancellation floor stated with each result"},
    "inverse_channels": {"part": "I4", "level": "conditional",
                         "assumes": "dimension six only; symmetric Yukawas (10 + 126); mixings at one for e+ pi0"},
    "inverse_topmass": {"part": "I6", "level": "conditional",
                        "assumes": "I3's potential, box and cancellation floor; the vacuum ceiling at each M_t; the other "
                                   "inputs' effects at leading order (linear in ln tau and ln mu0)"},
    "inverse_ceiling": {"part": "I7", "level": "conditional",
                        "assumes": "I6's floors; the theory errors shift the ceiling by one factor over the grid; "
                                   "Gaussian errors for the chances (the definitions of the scale are shown apart)"},
    "inverse_neutrinos": {"part": "I5", "level": "numerical",
                          "assumes": "the 10 + 126 sum rule at M_I; type I + II fits from seeded starts; M_R = 2 f v_R "
                                     "with f perturbative at M_I only (its running to M_GUT is shown apart: the fits "
                                     "need f above its ceiling, theory/ps15_majorana.py; the GUT thresholds' lift is "
                                     "the main sim's Part T15h)"},
    "self_checks": {"part": "-", "level": "validation", "assumes": "tests the calculation, not the physics"},
}
CROSS_EDGES: Dict[Tuple[str, str], str] = {}


def flavour_core(steps: int) -> Dict[str, Any]:
    """Part B's running alone: the quark masses run to m_t(m_t)."""
    central = FlavourRunner(_float_inputs(), steps)
    return {"runner": central, "ratios": central.ratios_at([central.mt_msbar])}


def proton_core(flav: Dict[str, Any]) -> Dict[str, Any]:
    """Part Q's long-distance factor and Super-K's limits."""
    return {"A_L": proton_long_distance(flav["runner"], _float_inputs()),
            "A_L_one_loop": proton_long_distance(flav["runner"], _float_inputs(), 1),
            "limit_e_pi0": _comparison("tau_p_e_pi0")[0], "limit_K_nu": _comparison("tau_p_K_nu")[0],
            "limit_pi_nu": _comparison("tau_p_pi_nu")[0]}


def inverse_gauge(pdk: Dict[str, Any]) -> Dict[str, Any]:
    """I1. The three couplings at M_Z solved for M_I, M_GUT and alpha_GUT (two loops), each input moved by its sigma."""
    x0 = _float_inputs()
    ch = so10_chains()[CHAIN]
    a_l = pdk["A_L"]

    def solve(x: Dict[str, float]) -> Dict[str, Any]:
        s_ = solve_chain(ch, x, 2)
        s_["tau_p_years"] = proton_lifetime(x, s_["M_GUT"], s_["alpha_GUT"], None, a_l, ch, s_)
        return s_
    sol = solve(x0)
    keys = {"ln M_I": lambda s_: math.log(s_["M_I"]), "ln M_GUT": lambda s_: math.log(s_["M_GUT"]),
            "1/alpha_GUT": lambda s_: 1 / s_["alpha_GUT"], "ln tau_p": lambda s_: math.log(s_["tau_p_years"])}
    jac: Dict[str, Dict[str, float]] = {k_: {} for k_ in keys}
    for name in GAUGE_INPUTS:
        hi, lo = (solve(_float_inputs({name: inp(name) + k_ * sig(name)})) for k_ in (1, -1))
        for k_, f_ in keys.items():
            jac[k_][name] = (f_(hi) - f_(lo)) / 2
    sigma = {k_: math.sqrt(sum(v_ ** 2 for v_ in jac[k_].values())) for k_ in keys}
    return {"chain": ch, "sol": sol, "per_input": jac, "sigma": sigma, "consistent": sol["consistent"]}


def inverse_window(crit: Dict[str, Any], bau: Dict[str, Any], gauge: Dict[str, Any]) -> Dict[str, Any]:
    """I2. What m_h, M_t and eta_B allow for M_I: the vacuum's ceiling mu_0 (Part T15g) and leptogenesis's floor."""
    sol = gauge["sol"]
    vac = chain_vacuum(crit, {CHAIN: {"loop2": sol}})
    mh = _comparison("m_h")[0]
    lg = bau["leptogenesis"]
    m1_full, m1_nat = min(r_["M1_min"] for r_ in lg["rows"]), lg["M1_min_natural"][0]
    per_mi = m_r_ceiling(sol) / sol["M_I"]                         # M_1 <= per_mi * M_I
    s_t, step = sig("M_t"), num("inverse_mt_step")
    grid = []                                                        # I6: the ceiling over the top mass's range
    for j_ in range(-int(num("inverse_mt_below")), int(num("inverse_mt_above")) + 1):
        k_ = j_ * step
        mt_ = inp("M_t") + k_ * s_t
        grid.append({"k": k_, "M_t": mt_, "mu0": vac["mu0"] if j_ == 0 else instability_scale(crit, mh, {"M_t": mt_})})
    s_mh, s_as = _comparison("m_h")[1], sig("alpha_s_MZ")
    mu0_mh = [instability_scale(crit, mh + k_ * s_mh) for k_ in (-1, 1)]
    mu0_as = [instability_scale(crit, mh, {"alpha_s_MZ": inp("alpha_s_MZ") + k_ * s_as}) for k_ in (-1, 1)]
    return {"mt_grid": grid, "mu0_m_h": mu0_mh, "mu0_alpha_s": mu0_as, "M_I": sol["M_I"], "lambda_SM_at_MI": vac["rows"][CHAIN]["lambda_SM_at_MI"], "mu0": vac["mu0"],
            "mu0_band": vac["mu0_band_Mt"], "lambda_at_mu0": lambda_at_scale(crit, mh, vac["mu0"]),
            "M1_min": m1_full, "M1_min_natural": m1_nat, "M1_per_M_I": per_mi,
            "floor": m1_full / per_mi, "floor_natural": m1_nat / per_mi,
            "ceiling": vac["mu0"], "ceiling_band": vac["mu0_band_Mt"]}


def _free_couplings(ctx: Dict[str, Any]) -> List[Tuple[str, str]]:
    """The free couplings of one potential point, in a fixed order (the 126's fixed coupling left out)."""
    free126 = [k_ for k_ in ("cubic", "D", "E") if k_ != ctx["k_fix"]]
    return ([("lam", q) for q in QUARTICS_210] + [("eta", "")] + [("k126", k_) for k_ in free126]
            + [("k10", ""), ("mix10", "")])


def inverse_potential(gauge: Dict[str, Any], window: Dict[str, Any], pdk: Dict[str, Any]) -> Dict[str, Any]:
    """I3. The window in M_I pulled back through T9-T11's potential with the (15,2,2) light: the extremes of tau(e+ pi0)
    over every coupling point inside the box whose heavy masses^2 are at least 10^-n of the box (n = 1, 2, ...) and whose
    M_I is inside the window; compass searches from the scan's extreme points, the scan's own extremes kept."""
    x0 = _float_inputs()
    ch, base = gauge["chain"], gauge["sol"]
    a_l = pdk["A_L"]
    heavy = heavy_spectrum_band(ch, x0, base, a_l)
    nonlin = 0.0
    for r_, (_, rep, kind) in zip(heavy["rows"], PS_GUT_HEAVY):
        delta = [float(v_) / (2 * math.pi) for v_ in heavy_b(rep, kind)]
        q_ = solve_chain(ch, x0, 2, [-(delta[0] - delta[1]), -(delta[2] - delta[1])])
        dn = math.log(proton_lifetime(x0, q_["M_GUT"], q_["alpha_GUT"], None, a_l, ch, q_) / base["tau_p_years"])
        nonlin = max(nonlin, abs(dn + r_["dlntau"]) / max(abs(r_["dlntau"]), num("check_rel_tol")))
    kappa = [{"multiplet": r_["multiplet"], "kappa": -r_["dlntau"] / r_["dlnMI"]} for r_ in heavy["rows"]
             if "(15,2,2)" not in r_["multiplet"]]
    scan = potential_210_scan(heavy, base["alpha_GUT"], base["tau_p_years"], base["M_I"], pdk["limit_e_pi0"],
                              window["ceiling"], window["floor"], light15=True, points=int(num("t15h_points")),
                              keep_params=True)
    pts = scan["with_10"]["points"]
    ctx = potential_context(heavy, base["alpha_GUT"], _UniformStream(int(num("potential_seed"))), True)
    lam_max, eta_max = num("potential_lambda_max"), num("potential_eta_max")
    order = _free_couplings(ctx)
    bound = [eta_max if g_ in ("eta", "mix10") or (g_ == "k126" and k_ == "cubic") else lam_max for g_, k_ in order]
    fix_bound = eta_max if ctx["k_fix"] == "cubic" else lam_max

    def unpack(vec: Sequence[float]) -> Dict[str, Any]:
        p_: Dict[str, Any] = {"lam": {}, "k126": {}}
        for (g_, k_), v_ in zip(order, vec):
            if g_ in ("lam", "k126"):
                p_[g_][k_] = v_
            else:
                p_[g_] = v_
        c15, kf = ctx["c15"], ctx["k_fix"]
        p_["k126"][kf] = -sum(p_["k126"][k_] * c15[k_] for k_ in p_["k126"] if k_ != kf) / c15[kf]
        return p_

    def pack(p_: Dict[str, Any]) -> List[float]:
        return [p_[g_][k_] if g_ in ("lam", "k126") else p_[g_] for g_, k_ in order]

    def point(vec: Sequence[float], eps: float, lo: float, hi: float) -> Dict[str, Any] | None:
        if any(abs(v_) > b_ for v_, b_ in zip(vec, bound)):
            return None
        p_ = unpack(vec)
        if abs(p_["k126"][ctx["k_fix"]]) > fix_bound:
            return None
        p3 = potential_point(ctx, p_["lam"], p_["eta"], p_["k126"], p_["k10"], p_["mix10"], base["tau_p_years"],
                             base["M_I"])[2]
        if p3 is None or p3["m2_min"] < eps or not lo <= p3["M_I"] <= hi:
            return None
        return p3
    n_seeds, steps0 = int(num("inverse_seeds")), [b_ / num("inverse_step_div") for b_ in bound]
    min_step = min(bound) / num("inverse_min_step_div")
    rows = []
    windows = (("data", window["floor"], window["ceiling"]), ("M_t-1s", window["floor"], max(window["ceiling_band"])),
               ("none", 0.0, math.inf))

    def extreme(sense: str, seeds: List[Dict[str, Any]], eps: float, lo: float, hi: float) -> Dict[str, Any]:
        sgn = 1 if sense == "min" else -1
        best = None

        def f_(vec: List[float]) -> float:
            p3 = point(vec, eps, lo, hi)
            return math.inf if p3 is None else sgn * math.log(p3["tau_p"])
        for sd in seeds:
            v_, fv = _minimize(f_, pack(sd["params"]), steps0, min_step)
            if best is None or fv < best[1]:
                best = (v_, fv)
        p3 = point(best[0], eps, lo, hi)
        return {"tau_p": p3["tau_p"], "M_I": p3["M_I"], "m2_min": p3["m2_min"], "triplet_light": p3["triplet_light"],
                "params": unpack(best[0]), "feasible_again": point(best[0], eps, lo, hi) is not None}

    def feasible(eps: float, lo: float, hi: float) -> List[Dict[str, Any]]:
        return sorted((p_ for p_ in pts if p_["m2_min"] >= eps and lo <= p_["M_I"] <= hi), key=lambda p_: p_["tau_p"])
    for n_ in range(1, int(num("inverse_cancellations")) + 1):
        eps = 10.0 ** -n_ * lam_max
        for wname, lo, hi in windows:
            feas = feasible(eps, lo, hi)
            row: Dict[str, Any] = {"n": n_, "eps": eps, "window": wname, "feasible": len(feas)}
            if feas:
                row["scan_min"], row["scan_max"] = feas[0]["tau_p"], feas[-1]["tau_p"]
                for sense, seeds in (("min", feas[:n_seeds]), ("max", feas[-n_seeds:])):
                    row[sense] = extreme(sense, seeds, eps, lo, hi)
            rows.append(row)
    mt_rows = []                                                     # I6: the floor at each top mass's ceiling
    for g_ in window["mt_grid"]:
        for n_ in range(1, int(num("inverse_cancellations")) + 1):
            eps = 10.0 ** -n_ * lam_max
            feas = feasible(eps, window["floor"], g_["mu0"])
            row = {"n": n_, "eps": eps, "k": g_["k"], "M_t": g_["M_t"], "mu0": g_["mu0"], "feasible": len(feas)}
            if feas:
                row["scan_min"] = feas[0]["tau_p"]
                row["min"] = extreme("min", feas[:n_seeds], eps, window["floor"], g_["mu0"])
            mt_rows.append(row)
    in_window = [p_ for p_ in pts if window["floor"] <= p_["M_I"] <= window["ceiling"]]

    def quant(sample: List[Dict[str, Any]]) -> Tuple[float, float, float]:
        v_ = sorted(p_["tau_p"] for p_ in sample)
        return (v_[len(v_) // 6], v_[len(v_) // 2], v_[(5 * len(v_)) // 6]) if v_ else (math.nan,) * 3
    return {"responses": heavy["rows"], "kappa": kappa, "nonlinearity": nonlin, "tried": scan["tried"],
            "viable": len(pts), "light15": scan["with_10"]["light15"], "rows": rows, "mt_rows": mt_rows,
            "in_window": len(in_window),
            "quantiles_all": quant(pts), "quantiles_window": quant(in_window),
            "frac_window_proton_ok": (sum(1 for p_ in in_window if p_["tau_p"] > pdk["limit_e_pi0"]) / len(in_window)
                                      if in_window else math.nan),
            "frac_window_hk": (sum(1 for p_ in in_window if p_["tau_p"] > _comparison("tau_p_e_pi0_HK")[0]) / len(in_window)
                               if in_window else math.nan),
            "base_tau_p": base["tau_p_years"], "base_M_I": base["M_I"], "lambda_max": lam_max, "eta_max": eta_max}


def inverse_channels(gauge: Dict[str, Any], pdk: Dict[str, Any], pot: Dict[str, Any]) -> Dict[str, Any]:
    """I4. e+ pi0, nubar K+, nubar pi+ at the solution, and their ratios over every heavy multiplet's solve."""
    x0 = _float_inputs()
    ch, base, a_l = gauge["chain"], gauge["sol"], pdk["A_L"]
    at = proton_channels(x0, base, a_l, ch, pdk)
    spread = {c_: [at["ratio"][c_], at["ratio"][c_]] for c_ in ("nu_K", "nu_pi")}
    for _, rep, kind in PS_GUT_HEAVY:
        delta = [float(v_) / (2 * math.pi) for v_ in heavy_b(rep, kind)]
        q_ = solve_chain(ch, x0, 2, [delta[0] - delta[1], delta[2] - delta[1]])
        r_ = proton_channels(x0, q_, a_l, ch, pdk)["ratio"]
        for c_ in spread:
            spread[c_] = [min(spread[c_][0], r_[c_]), max(spread[c_][1], r_[c_])]
    sig_r = {c_: _propagate(lambda x, c_=c_: proton_channels(x, base, a_l, ch, pdk)["ratio"][c_],
                            ("W_pi0_RL", "W_pi0_LL", "W_K_usR_dL", "W_K_udR_sL", "W_pip_duR_dL", "V_ud", "CKM_lambda"))
             for c_ in ("nu_K", "nu_pi")}
    qw = pot["quantiles_window"]
    lo_ = min((r_["min"]["tau_p"] for r_ in pot["rows"] if r_["window"] == "data" and "min" in r_), default=math.nan)
    return {"at_solution": at, "ratio_spread": spread, "ratio_sigma": sig_r,
            "median_window": {c_: at["ratio"][c_] * qw[1] for c_ in at["ratio"]},
            "lowest": {c_: at["ratio"][c_] * lo_ for c_ in at["ratio"]}}


def _crossing(grid: List[Tuple[float, float]], target: float) -> float:
    """The k where ln tau_min(k) crosses ln target (linear in k between grid points); -inf/+inf if outside the grid."""
    lt = math.log(target)
    for (k0, t0), (k1, t1) in zip(grid, grid[1:]):
        if (math.log(t0) - lt) * (math.log(t1) - lt) <= 0 and t0 != t1:
            return k0 + (k1 - k0) * (lt - math.log(t0)) / (math.log(t1) - math.log(t0))
    return -math.inf if math.log(grid[0][1]) > lt else math.inf


def inverse_topmass(gauge: Dict[str, Any], window: Dict[str, Any], pot: Dict[str, Any], chn: Dict[str, Any],
                    pdk: Dict[str, Any]) -> Dict[str, Any]:
    """I6. The floor on tau(e+ pi0) as a function of the top mass: I3's search at the vacuum ceiling of each M_t on a
    grid, made monotone (a lower M_t raises the ceiling, so its feasible set holds every higher M_t's); the M_t where the
    floor meets Super-K's limit and Hyper-K's reach; alpha_s, the other gauge inputs, m_h and the lattice matrix
    elements propagated at leading order (each moves ln tau of every point and the ceiling against M_I)."""
    x0 = _float_inputs()
    ch, base, a_l = gauge["chain"], gauge["sol"], pdk["A_L"]
    targets = {"Super-K": pdk["limit_e_pi0"], "Hyper-K 3 sigma": _comparison("tau_p_e_pi0_HK_3sigma")[0],
               "Hyper-K 90 % CL": _comparison("tau_p_e_pi0_HK")[0]}
    s_t = sig("M_t")
    # one input's leading-order shift of ln tau_min: d ln tau - kappa (d ln mu0 - d ln M_I)
    jac = gauge["per_input"]
    lat = {n_: (math.log(proton_lifetime(_float_inputs({n_: inp(n_) + sig(n_)}), base["M_GUT"], base["alpha_GUT"], None,
                                         a_l, ch, base))
                - math.log(proton_lifetime(_float_inputs({n_: inp(n_) - sig(n_)}), base["M_GUT"], base["alpha_GUT"], None,
                                           a_l, ch, base))) / 2 for n_ in ("W_pi0_RL", "W_pi0_LL")}
    d_mu0 = {"alpha_s_MZ": (math.log(window["mu0_alpha_s"][1]) - math.log(window["mu0_alpha_s"][0])) / 2,
             "m_h": (math.log(window["mu0_m_h"][1]) - math.log(window["mu0_m_h"][0])) / 2}
    out_rows = []
    for n_ in range(1, int(num("inverse_cancellations")) + 1):
        raw = sorted(((r_["k"], r_["min"]["tau_p"], r_["mu0"]) for r_ in pot["mt_rows"] if r_["n"] == n_ and "min" in r_))
        if len(raw) < 2:
            continue
        env, run_min, repaired = [], math.inf, 0
        for k_, t_, mu_ in reversed(raw):                            # from the highest M_t down: the running minimum
            if t_ > run_min:
                repaired += 1
            run_min = min(run_min, t_)
            env.append((k_, run_min, mu_))
        env.reverse()
        kap = -((math.log(env[-1][1]) - math.log(env[0][1])) / (math.log(env[-1][2]) - math.log(env[0][2])))
        shifts = {nm: jac["ln tau_p"][nm] + kap * jac["ln M_I"][nm] - kap * d_mu0.get(nm, 0.0) for nm in GAUGE_INPUTS}
        shifts["m_h"] = -kap * d_mu0["m_h"]
        shifts.update(lat)
        sigma_ln = math.sqrt(sum(v_ ** 2 for v_ in shifts.values()))
        slope = (math.log(env[-1][1]) - math.log(env[0][1])) / (env[-1][0] - env[0][0])   # d ln tau_min / d k
        grid = [(k_, t_) for k_, t_, _ in env]
        cross = {}
        for lab, tv in targets.items():
            k_c = _crossing(grid, tv)
            band = [_crossing(grid, tv * math.exp(sgn * sigma_ln)) for sgn in (1, -1)]
            cross[lab] = {"tau": tv, "k": k_c, "M_t": inp("M_t") + k_c * s_t if math.isfinite(k_c) else k_c,
                          "k_band": band}
        out_rows.append({"n": n_, "eps": 10.0 ** -n_ * pot["lambda_max"], "grid": env, "repaired": repaired,
                         "kappa": kap, "slope_per_sigma": slope, "shifts": shifts, "sigma_ln": sigma_ln, "cross": cross})
    deep = out_rows[-1] if out_rows else None
    k_lowest = chn["at_solution"]["ratio"]["nu_K"] * min(t_ for _, t_, _ in deep["grid"]) if deep else math.nan
    k_k = (_crossing([(k_, t_) for k_, t_, _ in deep["grid"]],
                     _comparison("tau_p_K_nu_HK")[0] / chn["at_solution"]["ratio"]["nu_K"]) if deep else math.nan)
    return {"nu_K_cross_k": k_k, "nu_K_cross_M_t": inp("M_t") + k_k * s_t if math.isfinite(k_k) else k_k, "rows": out_rows, "targets": targets, "M_t": inp("M_t"), "sigma_M_t": s_t,
            "nu_K_ratio": chn["at_solution"]["ratio"]["nu_K"], "nu_K_lowest": k_lowest,
            "nu_K_reach": _comparison("tau_p_K_nu_HK")[0], "grid_k": [g_["k"] for g_ in window["mt_grid"]]}


def _k_at_ln_mu(grid: List[Tuple[float, float]], ln_mu: float) -> float:
    """The k where ln mu0(k) = ln_mu (mu0 falls with k; linear in k between grid points); -inf/+inf outside the grid."""
    for (k0, m0), (k1, m1) in zip(grid, grid[1:]):
        if (m0 - ln_mu) * (m1 - ln_mu) <= 0 and m0 != m1:
            return k0 + (k1 - k0) * (ln_mu - m0) / (m1 - m0)
    return -math.inf if ln_mu > grid[0][1] else math.inf


def _phi(x: float) -> float:
    return (1 + math.erf(x / math.sqrt(2))) / 2


def inverse_ceiling(crit: Dict[str, Any], window: Dict[str, Any], top: Dict[str, Any]) -> Dict[str, Any]:
    """I7. How well the vacuum's ceiling is known, and so how sharp I6's test is: the RGEs' theory errors on lambda and
    y_t at M_t (Buttazzo et al.), which instability scale the condition means, and what the measured top mass is
    (Hoang). Each moves I6's crossings; together with the inputs' errors they give the chance that Super-K's limit
    already conflicts with PS+15 and that Hyper-K sees e+ pi0."""
    mh = _comparison("m_h")[0]
    bz = crit["buttazzo"]
    mu_c = window["mu0"]
    th = {}
    for key, d_ in (("lambda", bz["lambda_th"]), ("y_t", bz["yt_th"])):
        mus = []
        for sgn in (1, -1):
            c2 = dict(crit)
            c2["smdr"] = dict(crit["smdr"])
            c2["smdr"][key] += sgn * d_
            mus.append(instability_scale(c2, mh))
        th[key] = {"shift": d_, "mu0": mus, "d_ln_mu0": (math.log(mus[0]) - math.log(mus[1])) / 2}
    s_th = math.sqrt(sum(v_["d_ln_mu0"] ** 2 for v_ in th.values()))
    dfn = LITERATURE["instability_scale_definitions"]["value"]
    l_v, i_v = lit_num(dfn["lambda_over_V"]), lit_num(dfn["I_over_V"])
    defs = {"lambda = 0 (MS-bar; I2-I6)": 1.0, "the barrier, Lambda_V": 1 / l_v, "lambda_eff = 0, Lambda_I": i_v / l_v}
    tmi = LITERATURE["top_mass_interpretation"]["value"]
    s_int, s_ren, msr = (lit_num(tmi[k_]) for k_ in ("interpretation_GeV", "renormalon_GeV", "msr_shift_GeV"))
    s_t = top["sigma_M_t"]
    s_meas = math.sqrt(s_t ** 2 + s_int ** 2 + s_ren ** 2)
    lgrid = [(g_["k"], math.log(g_["mu0"])) for g_ in window["mt_grid"]]

    def ln_mu_at(k_: float) -> float:
        for (k0, m0), (k1, m1) in zip(lgrid, lgrid[1:]):
            if k0 <= k_ <= k1:
                return m0 + (m1 - m0) * (k_ - k0) / (k1 - k0)
        return math.nan
    rows = []
    for r_ in top["rows"]:
        cr = {}
        for lab, c_ in r_["cross"].items():
            if not math.isfinite(c_["k"]):
                continue
            star = ln_mu_at(c_["k"])                         # the ceiling at which the floor meets the target
            by_def = {}
            for dname, ratio in defs.items():                # the true ceiling is ratio x the MS-bar one
                k_d = _k_at_ln_mu(lgrid, star - math.log(ratio))
                edge = lgrid[-1][0] if k_d > 0 else lgrid[0][0]      # off the grid: a bound at its edge
                by_def[dname] = {"k": k_d, "bound": not math.isfinite(k_d),
                                 "M_t": top["M_t"] + (k_d if math.isfinite(k_d) else edge) * s_t}
            k_th = [_k_at_ln_mu(lgrid, star - sgn * s_th) for sgn in (1, -1)]
            s_k_th = abs(k_th[0] - k_th[1]) / 2 if all(math.isfinite(x_) for x_ in k_th) else math.inf
            b0, b1 = c_["k_band"]
            s_k_in = abs(b1 - b0) / 2 if math.isfinite(b0) and math.isfinite(b1) else math.inf
            s_cross = math.sqrt(s_k_th ** 2 + s_k_in ** 2) * s_t
            tot = math.sqrt(s_meas ** 2 + s_cross ** 2)
            chance = {}
            for dname, v_ in by_def.items():
                chance[dname] = {sch: _phi((v_["M_t"] - (top["M_t"] + sh_)) / tot)
                                 for sch, sh_ in (("pole = MC", 0.0), ("MSR(1.3 GeV) = MC", msr))}
            cr[lab] = {"M_t": c_["M_t"], "by_def": by_def, "sigma_theory_GeV": s_k_th * s_t,
                       "sigma_inputs_GeV": s_k_in * s_t, "sigma_total_GeV": tot, "chance": chance,
                       "gap_sigma": (c_["M_t"] - top["M_t"]) / tot}
        rows.append({"n": r_["n"], "eps": r_["eps"], "cross": cr})
    at_ = dfn["at"]
    mu_ref = instability_scale(crit, lit_num(at_["M_h"]), {"M_t": lit_num(at_["M_t"]), "alpha_s_MZ": lit_num(at_["alpha_s_MZ"])})
    ref_dev = math.log10(mu_ref) - (lit_num(dfn["log10_Lambda_V_GeV"]) + math.log10(l_v))
    fn_ = tmi["footnote_12_GeV"]
    return {"ref_mu0": mu_ref, "ref_dev_log10": ref_dev, "msr_in_footnote": abs(msr - lit_num(fn_[0])) <= lit_num(fn_[1]),
            "theory": th, "sigma_ln_mu0_theory": s_th, "definitions": defs, "interpretation_GeV": s_int,
            "renormalon_GeV": s_ren, "msr_shift_GeV": msr, "sigma_M_t_exp": s_t, "sigma_M_t_pole": s_meas,
            "rows": rows, "M_t": top["M_t"], "mu0": mu_c}


def inverse_neutrinos(flav: Dict[str, Any], gauge: Dict[str, Any]) -> Dict[str, Any]:
    """I5. Part Y at the solution's M_I: the sum rule (charged leptons) and the type I + II fits (neutrinos)."""
    sol = gauge["sol"]
    y_ = yukawas_at_scale(flav, sol["M_I"])
    out = so10_sum_rule(flav, sol["M_I"], sol["M_I"], y_["masses"], y_["V"], math.sqrt(4 * math.pi / sol["inv_alpha_MI"][2]))
    out["v_R"] = own_chain_v_r(out, flav)
    out["majorana"] = majorana_ceiling(sol, CHAIN)
    return out


def predictions(res: Dict[str, Any]) -> List[Dict[str, str]]:
    """Every number the inverse solve leaves to be measured, with what fixes it and what it still depends on."""
    g, w_, pot, chn, nu = (res["inverse_gauge"], res["inverse_window"], res["inverse_potential"], res["inverse_channels"],
                          res["inverse_neutrinos"])
    out = []
    for wname, lab in (("data", "M_t central"), ("M_t-1s", "M_t - 1 sigma")):
        data = [r_ for r_ in pot["rows"] if r_["window"] == wname and "min" in r_]
        if data:
            out.append({"quantity": f"tau(p -> e+ pi0), {lab}",
                        "value": ", ".join(f">= {r_['min']['tau_p']:.1e}" for r_ in data) + " yr for heavy masses^2 >= "
                                 + ", ".join(f"{r_['eps']:.0e}" for r_ in data) + " of the box",
                        "fixed_by": "alpha_i(M_Z), m_h, M_t, eta_B through the window in M_I (I1-I3)",
                        "depends_on": "how far a heavy mass may be tuned below its natural value; |couplings| <= "
                                      f"{pot['lambda_max']:.0f}; alpha_s moves ln tau by +/- {g['sigma']['ln tau_p']:.2f}; I2's SM-only"
                                      " cap (a small doublet portal)"})
    top = res["inverse_topmass"]
    if top["rows"]:
        deep = top["rows"][-1]
        parts = []
        for lab, c_ in deep["cross"].items():
            if math.isfinite(c_["k"]):
                b0, b1 = sorted(c_["k_band"])
                err = (f" (other inputs: {top['M_t'] + b0 * top['sigma_M_t']:.2f}-{top['M_t'] + b1 * top['sigma_M_t']:.2f})"
                       if math.isfinite(b0) and math.isfinite(b1) else "")
                parts.append(f"{lab} at M_t = {c_['M_t']:.2f} GeV{err}")
        out.append({"quantity": "the top mass where the e+ pi0 floor meets each experiment",
                    "value": "; ".join(parts) + f" (M_t now {top['M_t']:.2f} +/- {top['sigma_M_t']:.2f})",
                    "fixed_by": "the vacuum ceiling at each M_t through I3's potential (I6)",
                    "depends_on": f"heavy masses^2 >= {deep['eps']:.0e} of the box; |couplings| <= {pot['lambda_max']:.0f};"
                                  " the other inputs at leading order; I2's SM-only cap"})
    ce = res["inverse_ceiling"]
    if ce["rows"]:
        dc = ce["rows"][-1]["cross"]
        base_ = "lambda = 0 (MS-bar; I2-I6)"
        parts = [f"{lab} {100 * c_['chance'][base_]['pole = MC']:.0f} % ({100 * c_['chance'][base_]['MSR(1.3 GeV) = MC']:.0f} %"
                 " with the MSR reading)" for lab, c_ in dc.items() if base_ in c_["chance"]]
        out.append({"quantity": "chance that the top's pole mass lies below each crossing (Super-K: PS+15 already in"
                                " conflict; Hyper-K: e+ pi0 seen in ten years)",
                    "value": "; ".join(parts),
                    "fixed_by": "I6's crossings with the RGEs', the inputs' and the top mass's interpretation errors (I7)",
                    "depends_on": f"Gaussian errors; heavy masses^2 >= {ce['rows'][-1]['eps']:.0e} of the box; the MS-bar"
                                  " lambda = 0 reading of the vacuum condition (the other readings move each crossing)"})
    for c_, lab in (("nu_K", "tau(p -> nubar K+)/tau(e+ pi0)"), ("nu_pi", "tau(p -> nubar pi+)/tau(e+ pi0)")):
        sp_ = chn["ratio_spread"][c_]
        out.append({"quantity": lab, "value": f"{chn['at_solution']['ratio'][c_]:.3g} +/- {chn['ratio_sigma'][c_]:.2g}"
                                              f" (over the heavy spectrum {sp_[0]:.3g}-{sp_[1]:.3g})",
                    "fixed_by": "the CKM matrix and the lattice matrix elements (I4)",
                    "depends_on": "nothing of the potential or the fits (symmetric Yukawas); e+ pi0 takes the mixings at one"})
    t12 = nu["type12"]
    if t12.get("delta_deg_range"):
        out.append({"quantity": "Dirac CP phase delta (PMNS)",
                    "value": f"{t12['delta_deg_range'][0]:.0f}-{t12['delta_deg_range'][1]:.0f} deg over {t12['fits_found']} fits",
                    "fixed_by": "the lepton masses and the PMNS angles through the 10 + 126 Yukawas (I5)",
                    "depends_on": f"{t12['unknowns']} unknowns for {t12['data_points']} data: a range, not a value; "
                                  "M_R,3 above the Majorana coupling's perturbative ceiling (I5): Y126 non-perturbative "
                                  "below M_GUT"})
    out.append({"quantity": "M_I", "value": f"{w_['floor']:.1e}-{w_['ceiling']:.1e} GeV (solution {g['sol']['M_I']:.2e})",
                "fixed_by": "eta_B (floor) and m_h, M_t (ceiling)",
                "depends_on": "leptogenesis at efficiency <= 1; the tree-level vacuum condition with the SM alone below"
                              " M_I (the inert doublet and the threshold at M_I condition the ceiling: see I2)"})
    return out


# =============================================================================
# SELF-CHECKS
# =============================================================================
def self_checks_inverse(res: Dict[str, Any], steps: int) -> List[Tuple[str, bool, str]]:
    """The checks of so10_flavour that validate a routine the inverse stages use, and the inverse stages' own."""
    tol = num("check_rel_tol")
    checks: List[Tuple[str, bool, str]] = []

    def add(name: str, ok: bool, detail: str = "") -> None:
        checks.append((name, bool(ok), detail))
    flav, crit = res["flavour"], res["criticality"]
    mj = res["inverse_neutrinos"]["majorana"]
    add("I5: the Majorana coupling's ceiling is converged (RK4 steps doubled, relative to check_rel_tol)",
        abs(mj["f_max"] - mj["f_max_2n"]) <= tol * mj["f_max"],
        f"f_max {mj['f_max']:.6f}, {abs(mj['f_max'] - mj['f_max_2n']):.1e}")
    b0, b1 = qcd_beta(5)
    add("QCD beta coefficients from Casimirs: b0(nf=5) = 23/3, b1(nf=5) = 116/3", b0 == Fr(23, 3) and b1 == Fr(116, 3),
        f"b0 = {b0}, b1 = {b1}")
    bsm = sm_gauge_b()
    add("SM gauge b_i from field content = (41/10, -19/6, -7)", bsm == (Fr(41, 10), Fr(-19, 6), Fr(-7)),
        f"b = {tuple(str(b) for b in bsm)}")
    mt = flav["runner"].mt_msbar
    fine = FlavourRunner(_float_inputs(), 2 * steps).ratios_at([mt])
    worst_rg = max(abs(fine[mt][k] / flav["ratios"][mt][k] - 1) for k in ("r_uc", "r_ct", "r_ds", "r_sb"))
    add("RG running converged (step count doubled)", worst_rg < num("check_rg_tol"), f"max rel change {worst_rg:.1e}")
    bz = crit["buttazzo"]
    tol_l = num("check_lit_tol")
    add("Three-loop RGEs: Buttazzo et al.'s couplings at M_t reproduce their Planck-scale values (two loops must miss)",
        bz["dev_3L"] < tol_l < bz["dev_2L"], f"max dev {bz['dev_3L']:.1e} at 3 loops, {bz['dev_2L']:.1e} at 2")
    sm_ = crit["smdr"]
    add("This script's own matching = SMDR's at its reference point, within Buttazzo et al.'s theory errors",
        abs(sm_["lambda"]) < bz["lambda_th"] and abs(sm_["y_t"]) < bz["yt_th"], f"lambda {sm_['lambda']:+.1e}, y_t {sm_['y_t']:+.1e}")
    pr_ = LITERATURE["proton_decay_d6"]["value"]["printed_exponents"]
    worst_q = max(abs(a_ - float(Fr(b_))) for m_ in ("SM", "MSSM") for o_ in ("S1", "S2")
                  for a_, b_ in zip(proton_exponents(m_, o_), pr_[m_][o_]))
    add("Proton decay: operator-running exponents -2 c_i/b_i from the script's b_i = Ellis et al.'s eq. 17", worst_q < tol,
        f"max abs diff {worst_q:.1e}")
    pa_ = LITERATURE["proton_decay_AL_two_loop"]["value"]["printed_exponents"]
    add("A_L at two loops: one gamma_1 (Nihei-Arafune) with the script's QCD beta gives their printed exponents"
        " for n_f = 4 and 5 exactly",
        all(proton_al_exponents(int(nf_)) == (Fr(2, 1) / qcd_beta(int(nf_))[0], Fr(v_)) for nf_, v_ in pa_.items()),
        f"A_L = {res['proton_decay']['A_L']:.4f}")
    nu_dev = so10_nu_sum_check(_float_inputs(), int(num("potential_seed")) + 13, int(num("nu_sum_check_draws")))
    add("Part Q1b: Nath-Fileviez Perez's eq. 22 with random symmetric-Yukawa mixings gives the closed forms (nubar K+:"
        " k1, |V_ud|, |V_us| only, no cross term; nubar pi+: eq. 549)", nu_dev < tol, f"max rel dev {nu_dev:.1e}")
    g = res["inverse_gauge"]
    add("I1: the two-loop solve is consistent (M_Z < M_I < M_GUT < M_P) and every input's sigma moves it smoothly",
        g["consistent"] and all(math.isfinite(v_) for v_ in g["sigma"].values()),
        ", ".join(f"sigma({k_}) = {v_:.2g}" for k_, v_ in g["sigma"].items()))
    w_ = res["inverse_window"]
    lam_tol = 1 / (16 * math.pi ** 2) * num("check_rel_tol") * 10 ** 3
    add("I2: lambda_SM vanishes at the ceiling mu_0 (the bisection's root)", abs(w_["lambda_at_mu0"]) < lam_tol,
        f"lambda_SM(mu_0) = {w_['lambda_at_mu0']:+.1e}")
    pot = res["inverse_potential"]
    add("I3: the leading-log responses are linear (a two-loop solve at the opposite sign) and the (15,2,2) light condition"
        " holds at every scan point", pot["nonlinearity"] < num("t15h_linear_tol") and pot["light15"]["residual"] < tol,
        f"nonlinearity {100 * pot['nonlinearity']:.0f} %, residual {pot['light15']['residual']:.0e}")
    ext_ok = all(r_[s_]["feasible_again"] for r_ in pot["rows"] for s_ in ("min", "max") if s_ in r_)
    brk_ok = all(r_["min"]["tau_p"] <= r_["scan_min"] and r_["max"]["tau_p"] >= r_["scan_max"]
                 for r_ in pot["rows"] if "min" in r_)
    nest_ok = all(a_["feasible"] <= b_["feasible"] for a_, b_ in zip(pot["rows"], pot["rows"][1:])
                  if a_["n"] == b_["n"] and a_["window"] != "none")
    add("I3: every reported extreme satisfies its constraints when re-evaluated, no feasible scan point lies beyond it, and"
        " the data's window only removes points", ext_ok and brk_ok and nest_ok,
        f"{sum(1 for r_ in pot['rows'] if 'min' in r_)} constrained searches")
    top = res["inverse_topmass"]
    same = []
    for wname, k_ in (("data", 0.0), ("M_t-1s", -1.0)):
        for r_ in pot["rows"]:
            if r_["window"] == wname and "min" in r_:
                g_ = [m_ for m_ in pot["mt_rows"] if m_["k"] == k_ and m_["n"] == r_["n"] and "min" in m_]
                same.append(abs(g_[0]["min"]["tau_p"] / r_["min"]["tau_p"] - 1) if g_ else math.inf)
    feas_ok = all(m_["min"]["feasible_again"] and m_["min"]["tau_p"] <= m_["scan_min"] for m_ in pot["mt_rows"] if "min" in m_)
    add("I6: the top-mass grid's rows at the central M_t and at M_t - 1 sigma are I3's own minima, and every grid minimum"
        " satisfies its constraints when re-evaluated", bool(same) and max(same) < tol and feas_ok,
        f"{len(same)} rows, max rel dev {max(same) if same else math.nan:.1e}")
    mu_ = [g_["mu0"] for g_ in w_["mt_grid"]]
    mono_mu = all(a_ > b_ for a_, b_ in zip(mu_, mu_[1:]))
    signs_ok = w_["mu0_m_h"][1] > w_["mu0_m_h"][0] and w_["mu0_alpha_s"][1] > w_["mu0_alpha_s"][0]
    add("I6: the vacuum's ceiling falls as M_t rises and rises with m_h and alpha_s (each override reaches the running)",
        mono_mu and signs_ok, f"mu0 {mu_[0]:.1e} -> {mu_[-1]:.1e} over the grid")
    ce = res["inverse_ceiling"]
    same_c = [abs(c_["by_def"]["lambda = 0 (MS-bar; I2-I6)"]["k"] - top_r["cross"][lab]["k"])
              for r_, top_r in zip(ce["rows"], top["rows"]) for lab, c_ in r_["cross"].items()]
    th_ = ce["theory"]
    signs_c = th_["lambda"]["d_ln_mu0"] > 0 > th_["y_t"]["d_ln_mu0"]
    order_c = all(c_["chance"][d_]["MSR(1.3 GeV) = MC"] <= c_["chance"][d_]["pole = MC"] + tol
                  for r_ in ce["rows"] for c_ in r_["cross"].values() for d_ in c_["chance"])
    add("I7: with the MS-bar reading the crossings are I6's own; a larger lambda at M_t raises the ceiling and a larger"
        " y_t lowers it; a higher pole mass (the MSR reading) never makes a crossing more likely",
        bool(same_c) and max(same_c) < tol and signs_c and order_c,
        f"{len(same_c)} crossings, max |dk| {max(same_c) if same_c else math.nan:.1e}")
    add("I7: Buttazzo et al.'s scale ratio: at their inputs this script's lambda = 0 scale is 2 x their eq. 67's Lambda_V,"
        " and Hoang's MSR shift is his footnote 12's", abs(ce["ref_dev_log10"]) < num("inverse_lambda_v_tol")
        and ce["msr_in_footnote"], f"{ce['ref_dev_log10']:+.2f} in log10")
    chn = res["inverse_channels"]
    var = max((sp_[1] - sp_[0]) / chn["at_solution"]["ratio"][c_] for c_, sp_ in chn["ratio_spread"].items())
    add("I4: the channel ratios do not depend on the GUT-scale thresholds (every heavy multiplet's two-loop solve)",
        var < num("ratio_stability_tol"), f"max relative spread {var:.1e}")
    xn = _float_inputs()
    worst_p = 0.0
    for o in NU_ORDERINGS:
        q_ = nu_params(xn, o)
        back_ = pmns_angles(pmns(q_["s12sq"], q_["s13sq"], q_["s23sq"], q_["delta"]))
        worst_p = max(worst_p, *(abs(back_[k] / q_[k] - 1) for k in ("s12sq", "s13sq", "s23sq", "delta")))
    add("PMNS matrix: angles and delta recovered exactly from the matrix built from them", worst_p < tol, f"max rel dev {worst_p:.1e}")
    return checks


def run(prec: int | None = None) -> Dict[str, Any]:
    prec = int(prec or NUMERICS["precision_digits"])
    steps = int(NUMERICS["rg_steps_per_efold"])
    _TRACE.update(stage=None, inputs={}, uses={}, keys={})
    cosmo = _stage("cosmology", lambda: run_cosmology(prec))
    flav = _stage("flavour", lambda: flavour_core(steps))
    planck = _stage("planck_units", planck_units)
    crit = _stage("criticality", lambda: sm_criticality(planck["E_P_GeV"]))
    nus = _stage("neutrinos", lambda: neutrinos(cosmo, flav, {}, planck))
    pdk = _stage("proton_decay", lambda: proton_core(flav))
    bau = _stage("baryon_asymmetry", lambda: baryon_asymmetry(cosmo, flav, nus, planck))
    gauge = _stage("inverse_gauge", lambda: inverse_gauge(pdk))
    window = _stage("inverse_window", lambda: inverse_window(crit, bau, gauge))
    pot = _stage("inverse_potential", lambda: inverse_potential(gauge, window, pdk))
    chn = _stage("inverse_channels", lambda: inverse_channels(gauge, pdk, pot))
    top = _stage("inverse_topmass", lambda: inverse_topmass(gauge, window, pot, chn, pdk))
    ceil = _stage("inverse_ceiling", lambda: inverse_ceiling(crit, window, top))
    nu = _stage("inverse_neutrinos", lambda: inverse_neutrinos(flav, gauge))
    res = {"cosmology": cosmo, "flavour": flav, "planck": planck, "criticality": crit, "neutrinos": nus,
           "proton_decay": pdk, "baryon_asymmetry": bau, "inverse_gauge": gauge, "inverse_window": window,
           "inverse_potential": pot, "inverse_channels": chn, "inverse_neutrinos": nu, "inverse_topmass": top,
           "inverse_ceiling": ceil, "changed_inputs": dict(_TRACE.get("set", {})), "precision": prec}
    res["predictions"] = predictions(res)
    _TRACE["stage"] = "self_checks"
    _TRACE["inputs"].setdefault("self_checks", set())
    res["checks"] = self_checks_inverse(res, steps)
    return res


# =============================================================================
# REPORT
# =============================================================================
def report(res: Dict[str, Any]) -> str:
    out: List[str] = []
    w = out.append
    bar = "=" * 78
    g, win, pot, chn, nu = (res["inverse_gauge"], res["inverse_window"], res["inverse_potential"], res["inverse_channels"],
                            res["inverse_neutrinos"])
    sol, pdk = g["sol"], res["proton_decay"]
    w(bar)
    w(f"STUR Physics Lab, {VERSION}: nothing tuned, nothing fitted")
    w(bar)
    w(f"Inputs: {len(INPUTS)} measured or defined constants (INPUTS). Comparisons: {len(COMPARISONS)} measured results,"
      " never used in a calculation.")
    for name, val in res["changed_inputs"].items():
        w(f"  CHANGED INPUT (--set): {name} = {val} instead of {INPUTS[name]['value']}; every stage it reaches is recalculated")
    w(_wrap("SO(10) -> SU(4) x SU(2)_L x SU(2)_R at M_GUT -> SM at M_I, with the 126's (15,2,2) near M_I, the inert "
            "doublet of a 16 as the dark matter and a PQ singlet for strong CP (PS+15: the hypothesis that fails no "
            "condition, unified/so10_ps15.py), run backwards: the data are constraints, the unknowns are solved for, and "
            "what the data leave free is mapped onto what is still to be measured.", 0))
    w("")
    w("I1. THE GAUGE COUPLINGS -> THE SCALES (three data, three unknowns)")
    w("-" * 78)
    w(f"  M_I = {sol['M_I']:.3e} GeV, M_GUT = {sol['M_GUT']:.3e} GeV, 1/alpha_GUT = {1 / sol['alpha_GUT']:.2f} (two loops; the"
      " (15,2,2) at M_I, the inert doublet in the SM stage).")
    for k_, v_ in g["per_input"].items():
        w(f"    {k_:<12s} +/- {g['sigma'][k_]:.3f}: " + ", ".join(f"{n_} {d_:+.3f}" for n_, d_ in v_.items()))
    w(_wrap("Exactly determined: no prediction here, but the inputs' errors fix how sharply every later number is known "
            "(alpha_s dominates).", 2))
    w("")
    w("I2. THE HIGGS, THE TOP AND THE BARYON ASYMMETRY -> A WINDOW FOR M_I")
    w("-" * 78)
    w(f"  At the solution's M_I the measured m_h and M_t need lambda_SM(M_I) = {win['lambda_SM_at_MI']:+.5f}: positive, so"
      " the vacuum holds (Part T15g).")
    w(f"  Ceiling: lambda_SM turns negative at mu_0 = {win['ceiling']:.2e} GeV (M_t +- 1 sigma: {win['ceiling_band'][0]:.1e}-"
      f"{win['ceiling_band'][-1]:.1e}); the vacuum needs M_I < mu_0.")
    w(f"  Floor: leptogenesis needs M_1 >= {win['M1_min']:.1e} GeV (efficiency 1; {win['M1_min_natural']:.1e} for strong"
      f" washout) and the chain allows M_1 <= {win['M1_per_M_I']:.1f} M_I, so M_I >= {win['floor']:.1e} GeV"
      f" ({win['floor_natural']:.1e}).")
    w(f"  Window: {win['floor']:.1e} <= M_I <= {win['ceiling']:.2e} GeV; the threshold-free solution sits"
      f" {math.log(win['ceiling'] / sol['M_I']):.2f} in ln M_I below the ceiling.")
    w(_wrap("The SM-only cap. Two things condition it: the light theory's inert doublet lifts lambda_1 unless its portal "
            "couplings are small (theory/ps15_doublet_ceiling.py), and the one-loop threshold at M_I, positive wherever "
            "computed, would lower the cap in the tree-level reading (theory/ps15_mi_matching.py), but the one-loop "
            "potential itself needs only lambda_SM(M_I) > L_crit, about 0 and inside T15g's +/- 1/(16 pi^2) at most "
            "quartic points (theory/ps15_vacuum_potential.py).", 2))
    w("")
    w("I3. THE WINDOW PULLED BACK THROUGH THE POTENTIAL -> THE PROTON LIFETIME")
    w("-" * 78)
    w(_wrap("Every heavy multiplet of the potential moves the proton lifetime and M_I in opposite directions: d ln tau ="
            " -kappa d ln M_I with " + ", ".join(f"{k_['multiplet'].replace(' + conj.', '')} {k_['kappa']:.2f}"
                                                for k_ in pot["kappa"]) +
            " (leading log, linear to " + f"{100 * pot['nonlinearity']:.0f} %). So the vacuum's ceiling on M_I is a floor on"
            " tau, and the leptogenesis floor a ceiling. Along one multiplet alone that is tight; two multiplets tuned light"
            " together can trade M_I against tau, so the bound depends on how far a heavy mass may fall below its natural"
            " value: the cancellation floor, stated with each row.", 2))
    w(f"  T9-T11's potential with the (15,2,2) light (the {pot['light15']['fixed']} coupling fixed), couplings |lambda| <="
      f" {pot['lambda_max']:.0f}, |eta| <= {pot['eta_max']:.0f}: {pot['tried']} points, {pot['viable']} viable, {pot['in_window']}"
      " inside the data's window.")
    w("    m2_min >=   window   points   tau_p min (yr)   M_I there   tau_p max (yr)   [scan: min, max]")
    for r_ in pot["rows"]:
        if "min" not in r_:
            w(f"    {r_['eps']:8.0e}   {r_['window']:<6s}   {r_['feasible']:6d}   none")
            continue
        w(f"    {r_['eps']:8.0e}   {r_['window']:<6s}   {r_['feasible']:6d}   {r_['min']['tau_p']:12.2e}   {r_['min']['M_I']:9.2e}"
          f"   {r_['max']['tau_p']:12.2e}   [{r_['scan_min']:.1e}, {r_['scan_max']:.1e}]")
    qw = pot["quantiles_window"]
    w(f"  Inside the window the scan's tau_p is {qw[0]:.1e}, {qw[1]:.1e}, {qw[2]:.1e} years at 1/6, 1/2, 5/6 of the points"
      f" (all viable points: {pot['quantiles_all'][1]:.1e} at the median); {100 * pot['frac_window_proton_ok']:.0f} % pass"
      f" Super-K's {pdk['limit_e_pi0']:.1e}.")
    data_rows = [r_ for r_ in pot["rows"] if r_["window"] == "data" and "min" in r_]
    hk, hk_k = _comparison("tau_p_e_pi0_HK")[0], _comparison("tau_p_K_nu_HK")[0]
    w(f"  Hyper-K (one tank, 10 years) reaches {hk:.1e} years in e+ pi0 and {hk_k:.1e} in nubar K+ (90 % CL): inside the"
      f" window {100 * pot['frac_window_hk']:.0f} % of the scan's potentials lie beyond its e+ pi0 reach.")
    mt_rows = [r_ for r_ in pot["rows"] if r_["window"] == "M_t-1s" and "min" in r_]
    if data_rows and mt_rows:
        lo_c, lo_m = min(r_["min"]["tau_p"] for r_ in data_rows), min(r_["min"]["tau_p"] for r_ in mt_rows)
        free_ = min(r_["min"]["tau_p"] for r_ in pot["rows"] if r_["window"] == "none" and "min" in r_)

        def vs(t_: float) -> str:
            return ("above Hyper-K's reach" if t_ > hk else "above Super-K's limit, within Hyper-K's reach"
                    if t_ > pdk["limit_e_pi0"] else "below Super-K's limit")
        w(_wrap(f"RESULT (I3): the measured gauge couplings, Higgs and top masses and baryon asymmetry need tau(p -> e+ pi0)"
                f" >= {lo_c:.1e} years at the central M_t ({vs(lo_c)}) and >= {lo_m:.1e} at M_t - 1 sigma ({vs(lo_m)}), down"
                f" to a heavy mass^2 of {data_rows[-1]['eps']:.0e} of the box; without the data's window the same"
                f" potentials reach {free_:.0e}. The prediction is a floor, not a value, and the top mass sets it: the"
                " couplings the data leave free span the rest.", 2))
    w("")
    w("I4. THE THREE CHANNELS (dimension six, SO(10)'s (X, Y) and (X', Y'))")
    w("-" * 78)
    at = chn["at_solution"]
    for c_, lab in (("e_pi0", "p -> e+ pi0"), ("nu_K", "p -> nubar K+"), ("nu_pi", "p -> nubar pi+")):
        extra = "" if c_ == "e_pi0" else (f"; ratio {at['ratio'][c_]:.3g} +/- {chn['ratio_sigma'][c_]:.2g} (lattice, CKM),"
                                          f" {chn['ratio_spread'][c_][0]:.4g}-{chn['ratio_spread'][c_][1]:.4g} over the heavy spectrum")
        w(f"  {lab:<15s} tau = {at['tau'][c_]:.2e} yr at the solution, {chn['median_window'][c_]:.1e} at the window's median"
          f" (limit {at['limit'][c_]:.1e})" + extra)
    w(_wrap("With symmetric Yukawas the nubar K+ rate depends on k1 = g_GUT/sqrt2 M_GUT, |V_ud| and |V_us| alone, the nubar"
            " pi+ rate on k1 = k2 and |V_ud| (Nath and Fileviez Perez 2007, eqs. 545, 549): no unknown mixing enters. The"
            " ratios to e+ pi0 are therefore fixed by measured numbers and lattice QCD: a discovery in e+ pi0 predicts"
            " the other two, and nubar K+ far below e+ pi0 is a signature that tells SO(10)'s gauge bosons from SUSY's"
            " dimension-five operators (which favour nubar K+).", 2))
    w("")
    w("I5. THE FERMION MASSES -> THE YUKAWAS (Part Y at the solution's M_I)")
    w("-" * 78)
    w("  Sum rule M_e = c1 M_d + c2 M_u (8 unknowns, 3 masses): " + ("reaches the charged-lepton masses" if nu["reaches"]
                                                                       else "misses") + f" (worst miss {100 * nu['worst_rel_miss']:.2f} %).")
    for k_, lab in (("type2", "type II"), ("type1", "type I"), ("type12", "types I + II")):
        t_ = nu[k_]
        w(f"    {lab:<13s} best chi^2 {t_['chi2_min']:8.1f} for {t_['data_points']} data, {t_['unknowns']} unknowns; fits within"
          f" 3 sigma: {t_['fits_found']}")
    t12 = nu["type12"]
    if t12.get("delta_deg_range"):
        w(f"  The fits leave the Dirac CP phase between {t12['delta_deg_range'][0]:.0f} and {t12['delta_deg_range'][1]:.0f} deg:"
          " more unknowns than data, so a range.")
    mj = nu["majorana"]
    if t12.get("M_R_over_M_I_range"):
        lo_ = t12["M_R_over_M_I_range"][0]
        w(_wrap(f"The fits need M_R,3 = {lo_:.0f}-{t12['M_R_over_M_I_range'][1]:.0f} M_I, so f_3(M_I) >= "
                f"{lo_ * mj['g_R'] / 2:.2f} (M_R = 2 f v_R). Above M_I f runs as 16 pi^2 df/dt = 17 f^3 - gauge "
                f"(theory/ps15_majorana.py): it stays perturbative to M_GUT only for f_3(M_I) <= {mj['f_max']:.3f}, "
                f"M_R,3 <= {mj['M_R_max_over_M_I']:.2f} M_I, {lo_ / mj['M_R_max_over_M_I']:.1f} times below the fits. "
                "So at this M_I the fits hold only with SO(10)'s Y126 non-perturbative between M_I and M_GUT. The GUT "
                "thresholds can lift M_I: over the potential's spectrum some potentials then admit a fit under their own "
                "ceiling and keep the proton, but only with lambda_SM(M_I) slightly negative, inside the vacuum's one-loop "
                "band (sims/so10_flavour.py, Parts T15h and U; theory/ps15_threshold_neutrinos.py).", 2))
    w("")
    top = res["inverse_topmass"]
    w("I6. THE TOP MASS -> THE PROTON FLOOR (I3 at the vacuum ceiling of each M_t)")
    w("-" * 78)
    w(_wrap("A lower top mass keeps lambda_SM positive higher up, so it raises the vacuum's ceiling on M_I and lowers the "
            "floor on tau(e+ pi0). I3's search, repeated at the ceiling of each M_t on a grid (a lower M_t's feasible set "
            "holds every higher one's, so the floors are made monotone), gives the floor as a function of M_t; where it "
            "meets an experiment's reach is the top mass below which that experiment can see PS+15's proton decay. The "
            "floor is conditional, as the ceiling is (I2): a small doublet portal (the threshold at M_I within T15g's band).", 2))
    for r_ in top["rows"]:
        w(f"  heavy masses^2 >= {r_['eps']:.0e} of the box: d ln tau_min / d ln mu0 = -{r_['kappa']:.2f}; "
          f"{r_['slope_per_sigma']:.2f} in ln tau per sigma(M_t); monotone repairs {r_['repaired']}")
        w("      M_t (GeV)   " + "  ".join(f"{top['M_t'] + k_ * top['sigma_M_t']:7.2f}" for k_, _, _ in r_["grid"]))
        w("      mu0 (GeV)   " + "  ".join(f"{mu_:7.1e}" for _, _, mu_ in r_["grid"]))
        w("      tau_min (yr)" + "  ".join(f"{t_:7.1e}" for _, t_, _ in r_["grid"]))
        sh = r_["shifts"]
        w(f"      other inputs, 1 sigma each, in ln tau_min: alpha_s {sh['alpha_s_MZ']:+.2f}, alpha_em {sh['alpha_em_inv_MZ']:+.2f},"
          f" sin2 {sh['s2_hat_Z']:+.2f}, m_h {sh['m_h']:+.2f}, lattice {sh['W_pi0_RL']:+.2f} / {sh['W_pi0_LL']:+.2f};"
          f" together {r_['sigma_ln']:.2f}")
        for lab, c_ in r_["cross"].items():
            if math.isfinite(c_["k"]):
                b0, b1 = sorted(c_["k_band"])
                band = (f"{top['M_t'] + b0 * top['sigma_M_t']:.2f}-{top['M_t'] + b1 * top['sigma_M_t']:.2f}"
                        if math.isfinite(b0) and math.isfinite(b1) else "beyond the grid")
                w(f"      floor = {lab} ({c_['tau']:.1e} yr) at M_t = {c_['M_t']:.2f} GeV ({c_['k']:+.2f} sigma; "
                  f"the other inputs: {band})")
            else:
                w(f"      floor = {lab} ({c_['tau']:.1e} yr): not on the grid ("
                  + ("the floor is above it everywhere" if c_["k"] < 0 else "the floor is below it everywhere") + ")")
    kc = top["nu_K_cross_k"]
    where = (f"its floor reaches Hyper-K's nubar K+ reach ({top['nu_K_reach']:.1e} yr) only at M_t = {top['nu_K_cross_M_t']:.2f}"
             f" GeV ({kc:+.2f} sigma)" if math.isfinite(kc) else
             f"its floor stays above Hyper-K's nubar K+ reach ({top['nu_K_reach']:.1e} yr) over the whole grid" if kc < 0 else
             f"its floor is below Hyper-K's nubar K+ reach ({top['nu_K_reach']:.1e} yr) over the whole grid")
    w(_wrap(f"nubar K+: tau = {top['nu_K_ratio']:.1f} x tau(e+ pi0) whatever the potential (I4), so {where} (grid's lowest"
            f" M_t: >= {top['nu_K_lowest']:.1e} yr). Hyper-K reaches e+ pi0 {top['targets']['Hyper-K 90 % CL'] / top['nu_K_reach']:.1f}"
            f" times further than nubar K+ while PS+15 puts nubar K+ {top['nu_K_ratio']:.0f} times further out: e+ pi0 must come"
            " first, and a nubar K+ signal without it is not PS+15's dimension-six decay.", 2))
    w("")
    ce = res["inverse_ceiling"]
    w("I7. HOW WELL THE CEILING IS KNOWN -> HOW SHARP I6'S TEST IS")
    w("-" * 78)
    w(_wrap("I6's crossings sit a fraction of a GeV below the measured top mass; three things not yet known move them: the "
            "RGEs' own errors, which scale the vacuum condition means, and what the measured M_t is.", 2))
    w("  The RGEs (Buttazzo et al.'s theory errors at M_t): " + ", ".join(
        f"{k_} +/- {v_['shift']:.4f} moves ln mu0 by {v_['d_ln_mu0']:+.2f}" for k_, v_ in ce["theory"].items())
      + f"; together +/- {ce['sigma_ln_mu0_theory']:.2f}.")
    w(_wrap("Which scale: the vacuum condition (I2) asks lambda_SM > 0 in MS-bar up to M_I; Buttazzo et al. put the "
            f"gauge-independent barrier Lambda_V {1 / ce['definitions']['the barrier, Lambda_V']:.0f} times lower and the "
            f"Landau-gauge zero of lambda_eff {ce['definitions']['lambda_eff = 0, Lambda_I']:.1f} times higher. At their inputs"
            f" this script's lambda = 0 scale is {ce['ref_mu0']:.2e} GeV, {ce['ref_dev_log10']:+.2f} in log10 from"
            " 2 x their eq. 67.", 2))
    w(_wrap(f"What M_t is: the measured {ce['M_t']:.2f} +/- {ce['sigma_M_t_exp']:.2f} GeV is the event generators' mass;"
            f" taken as the pole mass (as I2-I6 do), Hoang adds {ce['interpretation_GeV']:.2f} GeV for the interpretation and"
            f" {ce['renormalon_GeV']:.2f} for the pole mass's ambiguity: +/- {ce['sigma_M_t_pole']:.2f} GeV together. Taken as"
            f" MSR(1.3 GeV) instead, the pole mass is {ce['msr_shift_GeV']:.2f} GeV higher.", 2))
    for r_ in ce["rows"]:
        w(f"  heavy masses^2 >= {r_['eps']:.0e} of the box:")
        for lab, c_ in r_["cross"].items():
            d_ = c_["by_def"]
            alt = ", ".join(f"{dn.split(',')[-1].strip()} " + ("" if not v_["bound"] else "> " if v_["k"] > 0 else "< ")
                            + f"{v_['M_t']:.2f}" for dn, v_ in list(d_.items())[1:])
            w(f"    {lab:<16s} M_t = {c_['M_t']:.2f} GeV (+/- {c_['sigma_theory_GeV']:.2f} RGEs, +/- {c_['sigma_inputs_GeV']:.2f}"
              f" other inputs; {alt}); {c_['gap_sigma']:+.2f} sigma from today's M_t with every error")
            ch_ = c_["chance"]
            for dn, v_ in ch_.items():
                rel = "" if not d_[dn]["bound"] else ">= " if d_[dn]["k"] > 0 else "<= "
                w(f"      chance the pole mass lies below it, {dn.split(',')[-1].strip()}: "
                  + ", ".join(f"{rel}{100 * p_:.0f} % ({sch})" for sch, p_ in v_.items()))
    w(_wrap("Below Super-K's crossing PS+15 already conflicts with Super-K (at this cancellation floor); below Hyper-K's,"
            " Hyper-K sees e+ pi0 in ten years. The chances take Gaussian errors and today's M_t; the scale's definition"
            " is not an error with a known distribution and is shown apart.", 2))
    w("")
    w("PREDICTIONS: WHAT THE DATA LEAVE TO BE MEASURED")
    w("-" * 78)
    for p_ in res["predictions"]:
        w(f"  {p_['quantity']}: {p_['value']}")
        w(_wrap(f"fixed by: {p_['fixed_by']}; still depends on: {p_['depends_on']}", 6, 100))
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
    keep = {k: v for k, v in res.items() if k not in ("flavour", "lineage")}
    keep["checks"] = [{"name": n, "pass": ok, "detail": d} for n, ok, d in res["checks"]]
    return conv({"version": VERSION, "inputs": INPUTS, "comparisons": COMPARISONS, "numerics": NUMERICS,
                 "model": {"stages": STAGES}, **keep})


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=f"STUR Physics Lab {VERSION}")
    ap.add_argument("--precision", type=int, default=None, help="Decimal digits for the cosmology")
    ap.add_argument("--json-out", type=str, default=None, help="write every number to this JSON file")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="change one measured input (repeatable); the whole inverse solve is redone")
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
