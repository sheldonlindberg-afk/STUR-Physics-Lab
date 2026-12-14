#!/usr/bin/env python3
"""
STUR Physics Lab: the resistance sim. One principle, stated once and put to every hypothesis the repository builds:

  R.  Nature is pushed until something resists, and the measured values sit on that wall. For the one continuous
      wall the algorithm knows, the stability of the Higgs vacuum, that reads: at the scale where a hypothesis's
      particle content changes (its first threshold above the electroweak scale), the Higgs quartic of the theory
      below is marginal, lambda_low(threshold) = 0. The vacuum sits exactly on the edge of stability.

R is the boundary of the vacuum condition the repository already imposes (Part T15g: lambda_SM(M_I) > 0 whatever the
quartics), turned from an inequality into an equality; at the Planck mass it is Part L's criticality (Froggatt and
Nielsen 1996). It adds no free number: every threshold is computed by an earlier stage, and R then predicts one number
per hypothesis, the Higgs mass.

  R1. The thresholds: the Planck mass (SM to M_P), Part I's superpartner scale (minimal SUSY SU(5)), each SO(10)
      chain's two-loop M_I (Part T5), and the m_h that lambda(threshold) = 0 gives, with input and theory errors.
  R2. The survivor's dark matter: PS+15 carries the inert doublet of a 16 (Part AA3), whose quartics run with the
      Higgs's above the doublet's freeze-out mass. Over every allowed point of its couplings, R gives a ceiling on m_h.
  R3. The look-elsewhere test: lambda = 0 at a scale drawn uniformly in ln mu between M_t and M_P. How often does a
      random threshold do as well as the best hypothesis?
  R4. R as one more row of the scorecard, against each hypothesis's other failures (Part U of sims/so10_flavour.py).

THE SAME ROUTINES. Every routine and table below the marker is copied unchanged from sims/so10_flavour.py by
tools/build_resistance.py, and tests/test_resistance.py fails if any copy differs. Only the resistance stages, the
doublet's one-loop running (derived in tools/review_idm_betas.py from the general Machacek-Vaughn formula), the
self-checks and the report are written here.

One self-contained script. Python 3.8+, standard library only.

THE RULE: NOTHING IN THIS FILE IS TUNED OR FITTED.
  * Every measured number is in INPUTS, with its uncertainty and its source.
  * Every measured number used only to judge the results is in COMPARISONS. Those never enter a calculation.
  * Every numerical-method setting is in NUMERICS; published coefficients are in LITERATURE, each with a self-check.
  * Assumed, and stated: the prior for the look-elsewhere test (uniform in ln mu over [M_t, M_P]) and the box for the
    doublet's couplings (Part T9's |lambda| <= potential_lambda_max).
  tests/test_resistance.py enforces the rule as tests/test_sims.py does for the sims.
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

VERSION = "resistance v1 (the Higgs vacuum on the edge at every threshold; routines from sims/so10_flavour.py)"

# Everything from here to the layer's own stages is copied unchanged from sims/so10_flavour.py by tools/build_resistance.py.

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
# R. THE RESISTANCE STAGES
# =============================================================================
STAGES: Dict[str, Dict[str, Any]] = {
    "flavour": {"part": "B", "level": "numerical", "assumes": "QCD running of the quark masses; the SM's matrix running"},
    "planck_units": {"part": "H1", "level": "exact", "assumes": "none"},
    "gauge_unification": {"part": "I", "level": "conditional", "assumes": "the MSSM above M_S (for its threshold only)"},
    "criticality": {"part": "L", "level": "conditional", "assumes": "the SM's three-loop running and matching below each threshold"},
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
    "self_checks": {"part": "-", "level": "validation", "assumes": "tests the calculation, not the physics"},
}
CROSS_EDGES: Dict[Tuple[str, str], str] = {}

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
    return checks


def run(prec: int | None = None) -> Dict[str, Any]:
    prec = int(prec or NUMERICS["precision_digits"])
    steps = int(NUMERICS["rg_steps_per_efold"])
    _TRACE.update(stage=None, inputs={}, uses={}, keys={})
    flav = _stage("flavour", lambda: res_flavour(steps))
    planck = _stage("planck_units", planck_units)
    unif = _stage("gauge_unification", alpha_from_unification)
    crit = _stage("criticality", lambda: sm_criticality(planck["E_P_GeV"]))
    thr = _stage("resistance_thresholds", lambda: resistance_thresholds(planck, unif))
    higgs = _stage("resistance_higgs", lambda: resistance_higgs(crit, thr, planck))
    dbl = _stage("resistance_doublet", lambda: resistance_doublet(crit, higgs, thr))
    scan = _stage("resistance_scan", lambda: resistance_scan(higgs, dbl))
    res = {"flavour": flav, "planck": planck, "gauge_unification": unif, "criticality": crit,
           "resistance_thresholds": thr, "resistance_higgs": higgs, "resistance_doublet": dbl, "resistance_scan": scan,
           "changed_inputs": dict(_TRACE.get("set", {})), "precision": prec}
    res["predictions"] = predictions(res)
    _TRACE["stage"] = "self_checks"
    _TRACE["inputs"].setdefault("self_checks", set())
    res["checks"] = self_checks_resistance(res, steps)
    return res


# =============================================================================
# REPORT
# =============================================================================
def report(res: Dict[str, Any]) -> str:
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
    keep = {k: v for k, v in res.items() if k not in ("flavour", "criticality", "gauge_unification")}
    keep["checks"] = [{"name": n, "pass": ok, "detail": d} for n, ok, d in res["checks"]]
    return conv({"version": VERSION, "inputs": INPUTS, "comparisons": COMPARISONS, "numerics": NUMERICS,
                 "model": {"stages": STAGES}, **keep})


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=f"STUR Physics Lab {VERSION}")
    ap.add_argument("--precision", type=int, default=None, help="Decimal digits for the cosmology")
    ap.add_argument("--json-out", type=str, default=None, help="write every number to this JSON file")
    ap.add_argument("--set", action="append", default=[], metavar="NAME=VALUE",
                    help="change one measured input (repeatable); every threshold and Higgs mass is redone")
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
