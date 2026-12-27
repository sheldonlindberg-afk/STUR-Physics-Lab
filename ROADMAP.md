# Roadmap: toward a complete unification attempt

The phases below are worked through in order. Each phase becomes one or more Parts of
`production_v2_2.py`, under the same rule as the rest: measured inputs in `INPUTS`, judging data
in `COMPARISONS`, published coefficients in `LITERATURE` with a self-check, unknowns scanned.
Numbers may be off while pieces are added; each entry says what is done and what is still open.

Status: [x] done, [~] in progress, [ ] not started, [-] moved to another kind (see "Open items, triaged").

**Where it stands (December 2026): the roadmap is closed. Every item computable here is done**, including the three
hypothetical closures (the colour-triplet Higgs mass by hypothesis H_T, the lambda^3 terms of the GUT-scalar
potential, the one-loop gaugino matching). What is left is listed under "Open items, triaged": kind B (large
extensions, each a new hypothesis), C (moot for the surviving hypotheses) and D (it needs a principle the hypothesis
does not contain, such as what fixes the scalar quartics; the colour-triplet mass is assumed, by H_T, and bounded).

## Done so far
- [x] Parts A-M: cosmology, quark flavour and textures, 3-3-1, flavour symmetries, closure,
      quantum gravity, alpha from unification, Yukawas, MSSM Higgs, SM criticality, joint test.
- [x] Part N: closed mass formulas (Koide), pole vs running masses.
- [x] Part O: strong CP angle (nEDM bound via chiral log; m_u = 0, axion, parity).
- [x] Part P: neutrino masses and mixing (cosmology, KATRIN, KamLAND-Zen; TBM, BM, GR, TM1, TM2).

## Phase 1: proton decay (Part Q) -- done
- [x] 1a. Dimension-six gauge-boson exchange, p -> e+ pi0, at Part I's M_GUT and alpha_GUT (MSSM)
      and at the SM's g1 = g2 point; short-distance factors from the RGE (exponents from the
      script's own b_i), long-distance factor from the script's QCD running; lattice matrix
      elements; against Super-K. Closed since: two-loop A_L (1.250, Phase 6) and the GUT thresholds from
      the potential (T15h, for the survivor). Result: MSSM 2.4e35 yr (10x the
      Super-K limit), SM g1 = g2 point 5e23 yr (excluded).
- [x] 1b. Dimension-five p -> nubar K+ in minimal SUSY SU(5), with M_S (Part I), tan(beta)
      (Part J), M_HC = M_GUT, GUT phases scanned (Hisano et al. 2013, eqs. 15-49). Result:
      3e28-7e29 yr vs 5.9e33: excluded. The factor 2.2 against eq. 19 is closed (not a bug: "After the
      'Next' round", item 7). Left open, and moot (kind C below): wino/higgsino thresholds below M_S;
      two-loop running; the CKM phases checked against their conventions; at tan(beta) = 1.313
      y_t(M_HC) = 3.55 is just past sqrt(4 pi), at the edge of perturbation theory.
- [x] 1c. Feed proton decay into Part M as a condition: done by Part M2 (Round 6, item 8), a one-sided limit with the
      threshold band as its error.

## Phase 2: anomalies, charge quantization, family number (Part R) -- done
- [x] Hypercharges from anomaly cancellation (exact): SM unique with Yukawas; charge quantized;
      nu_R opens B - L, closed by a Majorana mass. Witten's anomaly. 3-3-1: N_f a multiple of 3,
      exactly 3 with asymptotic freedom.
- [x] Later: the full 3-3-1 anomaly set with leptons and U(1)_X (done in "After the Next round", item 7).

## Phase 3: baryon asymmetry and leptogenesis (Part S) -- done
- [x] eta_B from Omega_b h^2 and T_CMB. SM: sphaleron conversion 28/79 (exact), crossover for the
      measured m_h (31 sigma above the lattice endpoint), CP measure 4e-24: fails.
- [x] Leptogenesis: prefactor 0.96e-2 from the field content; Davidson-Ibarra needs M_1 > 3e8 GeV,
      inside Part P's window. Open: the washout efficiency kappa (bounded by 1 here) from the
      Boltzmann equations; flavour effects; the reheating temperature and, in the MSSM, gravitinos.

## Phase 4: SO(10) (Part T) -- done (first pass)
- [x] Group theory: B - L needs nu^c; sin^2 theta_W = 3/8, normalization 3/5 (exact).
- [x] Minimal 10_H Yukawa relations: excluded. t-b-tau (MSSM): needs a ~+28% m_b threshold.
- [x] Non-SUSY SO(10) via Pati-Salam (one loop): M_I = 5.5e11, M_GUT = 1.1e16 GeV, tau_p ~ 4e35 yr (with Q1b's (X', Y') vectors);
      M_I inside the leptogenesis window. Closed since: two-loop running (Next 1), the other chains (Next 1),
      thresholds (T7, T15h), operator running above M_I ('Next', item 4), the vacuum test at M_I (T6, T15g).

## Phase 5: one scorecard (Part U) -- done (first pass)
- [x] Three complete hypotheses (SM to M_P, minimal SUSY SU(5), SO(10) via Pati-Salam) against
      unification, b-tau, Higgs mass, neutrino masses, proton decay, baryon asymmetry, strong CP.
      Result: only SO(10) via Pati-Salam fails nothing at one loop; lambda(M_I) = 0 gives
      m_h = 126.1 GeV (~1 sigma). Closed since: lambda(M_I) = 0 is not imposed (T6; the Higgs row is the vacuum
      bound of T15g instead); the conditions are in Part M's chi^2 (Part M2).

## Next round (proposed order)
1. [x] Two-loop running for every minimal chain (PS, PS+D, LR, LR+D; Part T5): b from the field
   content (checked on the SM); none predicts a coupling (unknowns = conditions). Two loops:
   PS M_I = 1.5e11, M_GUT = 8.4e15 GeV; both D-parity chains excluded by proton decay;
   lambda(M_I) = 0 gives 125.6 (PS), 123.4 (LR) GeV. Open: threshold corrections (tree matching).
2. [x] What lambda(M_I) is (Part T6): lambda_SM(M_I) = lambda_H - lambda_HS^2/lambda_S (tree threshold,
   Elias-Miro et al. 2012), unknown shift; lambda(M_I) = 0 is not required. Stability needs M_I < mu_0
   = 6.2e10 GeV (2.3e10-2.0e11 for M_t +- 1 sigma): LR, LR+D stabilizable; PS undecided (inside the
   band); PS+D metastable. Open: the Pati-Salam quartics' own running and positivity above M_I.
3. [x] (Done in item 4 of 'Next', below.) Deferred: proton-decay operator running above M_I in each chain. A general pair-exchange rule
   reproduces the SM's SU(3) exponent but not SU(2) (same- vs opposite-chirality pairs differ), so the
   one-loop anomalous-dimension formula for B-violating operators must be transcribed from a source
   (e.g. Abbott-Wise 1980; Alonso, Chang, Jenkins, Manohar, Shotwell 2014) and checked against Part Q's
   printed SM exponents first. The dimension-5 factor 2.2 against Hisano et al.'s eq. 19 is also open:
   eq. 19 is itself an approximation (hadronic and CKM factors dropped), so it may not be a bug.
4. [x] Leptogenesis efficiency (Part S): kappa_f from BDP eqs. 22, 59 (z_B solved exactly), m_* from g*
   and M_P; SM CP bound with 16 pi (BDP eq. 31). M_1 >= 6.5e8 GeV at kappa = 1; 1.5e10-1.3e11 GeV over
   m_sol <= m~_1 <= m_atm. PS covers it; LR (M_I = 2.9e9) needs weak washout. Open: scatterings,
   flavour effects, dynamical initial abundance.

## Round 3 (in order)
1. [x] Dark matter from the axion (Part V): misalignment from its ingredients (Di Luzio et al. eqs.
   148-169; eq. 170 reproduced to 1.3 %). All the DM post-inflation at f_a = 2.0e11 GeV; at PS's M_I
   65 % (strings add more), at LR's M_I under 1 % and no angle suffices. Open: string yield; lattice
   chi(T) instead of the instanton gas; feeding Omega_c back into Part A.
2. [x] Threshold corrections (Part T7): each matching condition shifted by up to +-1 in 1/alpha (assumed
   band), every corner at two loops. Only PS+D's exclusion is robust; LR+D's exclusion and the PS and
   LR verdicts can flip. Next: the actual heavy spectrum (scalar potential of 126 + 45/54/210).
3. [x] Electroweak precision (Part W): M_W = 80.350 +/- 0.004 GeV (two-loop SM, Awramik et al.
   parametrization) against 80.360 (no CDF) and 80.369 (PDG average): within 1.4 sigma; reproduces the
   PDG fit (80.353). sin^2 theta_eff done in Round 4, item 3; the other Z-pole observables are in the open list below.
4. [x] (Done in item 4 of 'Next'.) Still deferred: proton-decay operator running above M_I (round 2, item 3), until its
   anomalous-dimension formula is transcribed from a source and checked on the SM exponents.

## Round 4
1. [x] The heavy spectrum (Part T8, Pati-Salam): each heavy GUT multiplet of the 210, 126, 10 by group
   theory (decompositions checked against SO(10) indices). The SU(2)_L triplets (10,3,1), (15,3,1)
   dominate; proton decay flips if (10,3,1) is ~half of M_GUT; within a factor 10 tau_p spans 1e27-1e43
   yr. The verdicts are set by the scalar potential's couplings, which nothing measured fixes. Open: the
   same for LR (needs the 210 under 3221) and for the M_I thresholds; the potential itself.
2. [x] Part X: Omega_m from Omega_b + axion at PS's M_I + neutrinos; misalignment alone makes the
   universe 15.2 Gyr old (70 sigma): strings/defects must give ~35 % of the DM. Open: the string yield.
3. [x] Z pole (Part W): sin^2 theta_eff = 0.23164 (two-loop parametrization, Awramik et al. 2006) vs
   0.23151 +- 0.00016 (LEP+SLC). Open: Gamma_Z, R_l, the other pseudo-observables.
4. [x] Proton running above M_I and the dimension-five factor 2.2 (done in "Next", item 4, and "After", item 7).

## Round 5: the scalar potential
1. [x] The 210's potential (Part T9): all invariants (S2, cubic, Q1-Q4), vev on the PS singlet, masses
   of (15,1,1), (15,3,1), (15,1,3), (10,2,2) from curvatures; Goldstones massless (check). Couplings
   scanned in a perturbative box; ~80 % of viable potentials pass proton decay. Open: boundedness is
   tested on random directions only; the vacuum is local, not shown global; tree level only.
2. [x] The 126's couplings to <210> (Part T10): self-dual 5-form mass matrices; only the D-odd cubic
   splits (10,3,1) from (10bar,1,3); with (10bar,1,3) light, m^2(10,3,1) = 2 eta_2 v exactly. Joint scan
   with the 210: most viable potentials pass proton decay and natural leptogenesis.
2b. [x] The 10's couplings (Part T11): no H H phi cubic; one splitting quartic H_i H_j A_ij (A = 6 v^2 on
   SO(4), 0 on SO(6)); the cubic H S phi mixes the 10's and 126's (6,1,1). Light doublet assumed (the
   doublet-triplet tuning); the lighter colour triplet sits near M_GUT. Open: triplet-mediated proton
   decay (needs Yukawas at M_GUT); a complex 10 (two doublets); the one-loop potential.
3. [x] The same for the LR chain (210 under SU(3) x SU(2)^2 x U(1)): done as Parts T12 and T13.
4. [x] The Yukawa sector (Part Y): PS excluded by an exact selection rule (light Higgs in one SU(4) irrep:
   M_e = M_d or -3 M_d); the LR chain's 10+126 sum rule reaches the charged leptons (8 unknowns).
5. [x] Type-II neutrinos from the sum rule (Part Y3): excluded at ~21 sigma; b and tau do not converge
   without SUSY ((m_b - m_tau)/m_b = -0.60 at M_GUT). Type I and I + II: done in 'Next', item 1 and T15.
7. [x] Closing the algorithm: Part X takes the scorecard's survivor; Part Z, the ledger of every free
   number with its computed status. The algorithm runs in one pass and closes; it calculates only
   discrete numbers.

## Next (if the attempt continues)
Every step also updates the website: tools/site_data.py regenerates assets/site-data.js, index.html shows
the new result, and the tests fail if a page value, the scorecard, the ledger or README's check count is stale.
1. [x] Type-I seesaw in the LR chain (Part Y4). Type I adds no unknown: M_D = M_u + (3 + c1)/c2 (M_d - M_e)
   is fixed by the sum rule; M_R ~ M_d - M_e, and its masses follow without a vev. Types I + II add one
   complex ratio. Levenberg-Marquardt (quark masses floated within errors, 13 data): type I best chi^2 ~ 160,
   types I + II ~ 18-32, no 3 sigma fit; every near-fit has M_R,3 ~ 1e2-1e3 M_I, above sqrt(4 pi) M_I.
   Neutrino entry stays open. Open: published fits (Joshipura-Patel 2011, Ohlsson-Pernow 2019) find type-I
   solutions with full running, so item 2 decides; leptogenesis from the fitted M_1 once a fit exists.
2. [x] Left-right Yukawa running between M_I and M_GUT (Part Y). The bidoublet theory's one-loop matrix RGE is
   derived, not quoted: the general Machacek-Vaughn formula over every component (checked on the SM's matrix RGE)
   fixes the reduced form exactly. Matrix SM running to M_I, symmetric matching (<Phi> = diag(k1, 0)), left-right
   running to M_GUT (the four couplings meet there: a check). (m_b - m_tau)/m_b at M_GUT: -0.60 -> -0.42.
   Fix: the fits had dropped one physical phase (the overall phase of M_d against M_u): 9 unknowns, 19 model
   parameters. Fits run in parallel (fork), with cross-seeding and kicks.
2b. [x] A reliable neutrino search. The type I + II mixture is now projective, M_nu ~ cos(theta) K^ + sin(theta)
   e^(i phi) D^: as a ratio w, both pure limits were endless flat valleys that trapped the local search. With
   uniform theta starts, mostly structured starts and small kicks, the shipped run finds 15 type I + II fits
   (best chi^2 1.4 for 13 data): delta 136-289 deg (not pinned; an earlier single point at 17 deg was not
   representative), M_R,3 = 177-360 M_I in every fit (perturbative bound 3.5 M_I), M_1 = 4e9-1e10 GeV. Type I
   alone: best chi^2 151; type II: ~19 sigma. Neutrino entry open, with the M_R tension stated. Open: the second
   bidoublet's vev and the Delta_R coupling in the running; whether thresholds (Part T7) can lift M_I enough.
3. [x] The LR chain's own scalar potential and its thresholds.
   [x] 3a. The heavy spectrum by group theory (Part T12): every heavy 3221 multiplet of the 210, 126 and 10 with its
       B - L charge (decompositions checked against the SO(10) indices); threshold responses; and the "lift" (Part Y):
       the smallest spread that brings M_I to where the type I + II fits put B - L breaking while keeping the proton,
       a linear program in the log-masses solved exactly. Answer: within a factor ~1.5 of M_GUT, M_I -> 1.4e11 GeV,
       tau_p at the Super-K limit (binding), vacuum no longer stabilizable.
   [x] 3b. The potential (Part T13): the 210 with both 3221 vevs and the 126 at that vev, multiplets found as
       highest-weight vectors (the 210's two (3,2,2) and two singlets as 2 x 2 blocks), stationarity solved for mu^2
       and eta, the (3,1,1) vector as its own threshold. Checks: decompositions, T9's and T10's PS limits, Goldstones.
       Result: ~1150 viable 210 + 126 potentials; proton passes ~97 %; M_I median ~1e9 GeV (down, not up); none
       lifts M_I to where the neutrino fits need it with the proton kept. Delta_R light drags its SU(2)_R partners
       light, lowering M_I. The 10 (T11's analogue): H_i H_j A_ij splits it; the cubic mixes its triplet with the
       126's (3,1,1) and, through the B - L vev, its doublet with the 126's (1,2,2): the light Higgs is a computed
       10-126 mixture (median ~1/4 126, as Part Y assumes); with it, still none lifts M_I. Open: two-loop
       thresholds; a complex 10 (the Yukawa fits use one).
4. [x] Proton running above M_I; triplet-mediated proton decay with the fitted Yukawas.
   The anomalous dimensions are derived, not transcribed: in Landau gauge only exchanges inside a Lorentz-scalar
   bilinear count, each 6 T_i.T_j (the mass operator's value; T_i.T_j = -(N+1)/2N for epsilon-contracted SU(N)
   fundamentals), and left-right exchanges cancel. This reproduces Ellis et al.'s SM c_i exactly (self-check); the
   earlier failure treated every pair alike. Each chain now runs the operators with its own group above M_I:
   A_S rises 5-16 %, tau_p falls 8-23 %; no verdict flips. Colour triplets (an estimate with the fitted first-
   generation Yukawas, T13's Higgs mixture and triplet mass, Clebsches <= 3): amplitude ~1e-10 of the gauge one,
   so triplets need only M_T >~ 1e11 GeV. Open: the exact triplet Clebsches; the dimension-five factor 2.2 (SUSY).

## After the "Next" round (in order)
5. [x] The left-right chain's neutrino tension (Part Y4 against T12-T13): settled, the chain fails.
   [x] 5a. The scales, sharpened (Part Y4). Perturbativity: M_R,3 <= 2 sqrt(4 pi) M_I/g_R ~ 12.6 M_I (M_WR = g_R v_R,
       M_N = 2 f v_R); the lift then needs x14, a spread of 1.33, and the potential gives it in 2 of 715. But SO(10)'s
       own Y126 (fixed by the charged fermions, ~1e-3) with M_R = Y126 v_R predicts v_R = 1e14-5e14 GeV, 2e4-1e5 times
       the chain's, beyond any threshold (x31): the left-right chain FAILS the neutrinos. No complete hypothesis
       survives; Parts X and Z follow the closest (LR). Open: whether a non-minimal Yukawa sector (a 120, a 16_H
       breaking B - L, non-renormalizable M_R) changes this; 5b and 5c below no longer decide it.
   [x] 5b. A complex 10. A real 10's bidoublet is self-conjugate, so |a| = |c|, i.e. |c2| = |1 - c1|: with that imposed
       the charged-lepton search reaches only chi^2 = 6e3 (m_mu = 0.022 GeV): the 10 must be complex. The fits fix the
       light Higgs's up/down ratios, |a/c| = (1 - c1)/c2 ~ 60 and |b/d| = (-3 - c1)/c2 ~ 30, so the 126 share f splits
       |b|^2 + |d|^2 = k^2 f and |d| = k sqrt(f/(1 + |b/d|^2)): giving all of f to d had overestimated d 30-fold. v_R
       now 4e12-2e13 GeV (800-4000 x the chain's); a perturbative Y126,3 alone keeps it >= 14 x (inside the x31 threshold band), so
       the verdict now rests on T13's 126 share (>= 4 %): 800 x, 25 x beyond thresholds. The chain still fails, with a
       margin 30 x smaller.
       [x] The complex 10's own potential (T13): a light complex bidoublet fixes the 10's doublet masses completely,
       D10 = X X^T/m_126 (three conditions, not two; a real 10 cannot leave two vectors light); two triplets mix with the
       126's (3,1,1), thresholds from the eigenstates; 4073 of 8648 draws viable. The fits' |a/c|, |b/d| pin the light
       Higgs's direction inside the bidoublet (two Apollonius circles), so each point predicts d: 52 points match, and
       every one puts v_R >= 3600 x its own chain's. The exclusion no longer rests on the f band.
   [x] 5c. Thresholds and the rest of the running. At two loops the matching now carries the heavy vectors' MS-bar
       constant, T_i/12 pi (Langacker-Polonsky eq. 12, C^1 = 1/21; T_i = C2(SO(10)) - C2(H_i), a check): no unknown,
       M_I +5 %, M_GUT +4 % in every chain. A second bidoublet vev up to |k2/k1| = m_b/m_t moves (m_b - m_tau)/m_b at
       M_GUT to -0.48..-0.35; the Delta_R coupling (RGE derived from the general formula: +3 Y f^dag f in Y3, Y4;
       6 f f^dag f + 2 Tr(f f^dag) f + A^T f + f A) only makes tau heavier, -1.58 at the largest perturbative f.
6. [x] One running for every coupling: matrix Yukawas to M_GUT with every threshold (SM, chains, MSSM). One engine
       (gauge + the full 3x3 Yukawa matrices, all generations and the CKM mixing) runs the SM from m_t(m_t), the MSSM
       above M_S (tan(beta) matching) and a chain's left-right stage above M_I; Part B's ratios, every mass at M_I and
       M_GUT and the left-right run all use it (the light-quark ratios, held fixed above m_t before, now run). MSSM
       matrix RGE = the general superpotential formula over every component (1e-16); Part J's third-generation
       running = the engine on that subspace (1e-16), and the light generations move it by 0.03 % (SM, at M_P) and
       0.04 % (MSSM y_b/y_tau at M_GUT), so Part J keeps its fast form. Effects downstream are small; with 5b and 5c
       the shipped run finds 11 type I + II fits (best chi^2 0.0, 17 unknowns for 13 data), delta 36-353 deg,
       M_R,3 = 180-380 M_I, v_R = 4e12-2e13 GeV over T13's 126 share (>= 3600 x the chain's with the complex 10's
       potential): the left-right chain still fails the neutrinos. The fit count and the delta range move with 1e-8
       changes in the inputs (the search lands on different points of a degenerate set), so only the right-handed
       scale is a robust output. (An earlier pass printed 19 fits, 7-342 deg, 167-720 M_I, 1e14-7e14 GeV.)
7. [x] Leftovers. The full 3-3-1 set (Part R): with the lepton triplets and every conjugate singlet, SU(3)_C^3,
       SU(3)_L^3, SU(3)_C^2 X, SU(3)_L^2 X, X^3 and gravity^2 X vanish exactly for beta = +-1/sqrt3 (three fail without
       the leptons). The dimension-five factor: the full higgsino term has eq. 19's scaling exactly (one constant,
       1.77e35 years, at every tan(beta)); the factor 2.3 is 1.65 from the newer lattice alpha_p (-0.0144 vs -0.0112
       GeV^3) times 1.37 from eq. 19's one-digit constant and 2013 inputs: not a bug (a check).
8. [x] Dark matter and inflation (Part AA). Every one of the minimal theory's 28 multiplets is even under
       R = (-1)^(3(B-L)+2s), the Z2 the 126 leaves: no candidate besides the axion (0.7 %); one needs a scalar 16 or a
       fermionic 10/45/54 (mass a new unknown). Slow roll from each potential (N = 50-60): minimal phi^4 and phi^2
       excluded by r; the xi phi^2 R plateau (n_s 0.962-0.968, r 0.003-0.004) allowed; SM Higgs inflation excluded
       (lambda < 0 above mu_0 = 6e10 GeV: the CMB would need lambda ~ 1e21). A 210/126 direction with its own xi can
       inflate: allowed, not predicted.

## Adjacent sims (sims/, one piece changed at a time)
1. [x] so10_flavour: SO(10) in place of 3-3-1 (Parts D, E, R). Symmetric Yukawas (exact spinor algebra) remove the
       Part C survivor's prediction; minimal SO(10) x Z_N (N <= 6) gives 15 predictive classes, all excluded by fits
       (> 100 sigma); family number bounded 3-5. Part E5: the 81 classes with one more Higgs field, fitted at PS+15's M_I, all excluded (closest 34 sigma).
       Non-abelian family symmetries (theory/ps15_family_symmetry.py, results/theory/ps15_family_symmetry.txt): A4, S4
       and Delta(27) on the three 16s, every residual subgroup with and without residual CP, 1064 classes (615 viable,
       222 relating the charged-fermion observables), each fitted at PS+15's M_I: none of the 222 reaches the charged data
       (closest 19.4 sigma); 30 classes survive with the neutrinos (NO, type I+II), all with dof 0 (no prediction).
       Modular A4 and S4 (theory/ps15_modular_symmetry.py, results/theory/ps15_modular_symmetry.txt; Yukawas are
       non-holomorphic modular forms of tau, weights -4 to 10, with and without gCP): 896 classes (862 viable, 360
       relating the charged-fermion observables). In the registered search none of the 360 reaches the charged data
       (closest 38.6 sigma) and the 80 survivors with the neutrinos all have dof 0, but self-check (h) fails: the
       search does not recover synthetic data made at the best points of the three closest relating classes (refits
       chi^2 3.8e3, 1.0e3, 3.5e2 instead of < 1). The exclusion is therefore not established: inconclusive.
       Open: several light doublets; a modular search that passes (h).
2. [x] Part T14 (in so10_flavour): the two-step left-right chain SO(10) -> 3221 -> 3211 -> SM. M_R stays near 1e9 GeV
       for any M_BL, v_R <= M_R/g_R ~ 2e9 GeV: fails the neutrinos (37x short at the perturbative floor). Open: chains
       with SU(2)_R broken far higher, a 16_H for B - L, a 120 in the Yukawas.
3. [x] Part T15 (in so10_flavour): Pati-Salam with the 126's (15,2,2) near M_I. Part Y's selection rule holds only if the
       whole (15,2,2) sits at M_GUT; light near M_I, the B - L vev mixes the 10's and 126's doublets, so the sum rule applies
       at M_I. Two loops: M_I = 2.0e10, M_GUT = 3.6e16 GeV, tau_p = 2e37 yr; the sum rule reaches the charged leptons; 54
       type I + II fits (M_R,3 = 35-162 M_I). It FAILS NOTHING: the first complete hypothesis that does. Open: the neutrino
       fits need v_R >= 2.3 x the chain's M_I/g_R (no 126 share works at the chain's own v_R without a non-perturbative
       Y126; inside T7's threshold band, x21); dark matter (the axion at M_I gives 6.6 %; the universe 20.2 Gyr old).
       Next, in order:
       [x] (a) T15b: the (15,2,2) mass scanned, M_15 = r M_I (two-loop stepped running; both ends a self-check). At r = 32
           (M_I = 4.7e10, v_R = 1.0e11 GeV) the fits' floor is cleared and the doublet mixing (delta = lambda v_R^2, one
           quartic) needs lambda = 0.88, inside T9's box |lambda| <= 1: the neutrino row becomes a trade. The window is one
           grid step wide (32-100 with |lambda| <= 4 pi). One scale per chain: the working point (smallest lambda) is
           read by every row (proton 4e36 yr, vacuum stabilizable, axion 18 %, Part X 18.6 Gyr, the ledger).
       [x] (b) the PS potential with a light (15,2,2): the mixing's Clebsches (T15c), the component masses and thresholds
           (T15d), the GUT spectrum with it held light (T15h); the working point is M_15 = M_I, where the fits are made.
       [x] (c) Part V2: f_a from the PQ charges. The minimal content's axion is visible (f_a <= 29 GeV): excluded. With a
           PQ singlet: N_DW = 3 or 6 after SO(10)'s centre (walls after inflation), isocurvature before it with Part AA's
           H_I ~ 1.5e13 GeV caps the axion at 9e-7 of the dark matter: it solves strong CP, it is not the dark matter.
       [x] (d) Part AA3: gauge-fixed candidates by freeze-out (CFS eqs. 11-13; table 1 within 3 %). Fermion triplet and
           doublet spoil unification or the proton; the inert scalar doublet of a 16 (573 GeV) fits and is in PS+15's
           running: M_I = 5.7e10, M_GUT = 1.5e16 GeV, tau_p = 7.8e35 yr (two-loop A_L), neutrino window M_15 = 1-18 M_I. The chain fails
           nothing; open: the Higgs mass. Also fixed: the proton operators' running in T15b (two segments at M_15).
       [x] (e) Part T15c: the mixing from the PQ-allowed quartics 10* 126bar 126 126bar (two Pati-Salam contractions as
           tensors, invariant to 1e-15, Clebsch sqrt3/2): window unchanged (M_15 = 1-18 M_I). The inert doublet's 16: q = 1,
           stable by R-parity, degenerate at tree level (centre class 2), so its direct-detection splitting needs chi chi 10
           and chi chi 126bar at second order. Tunings at the working point: 1e-28 (doublet), 1e-11 (15,2,2), 1e-16 (eta).
           The working point is M_15 = M_I, where T15's fits are made: no refit needed.
       [x] (f) Part T15d: the (15,2,2) component masses (five quartics, tensors): thresholds within 0.8 in 1/alpha, inside
           T7's band in every viable draw; proton passes in all, neutrino floor in 83 %. The inert doublet's splitting
           window: k126 k10^2 in 2e-6-0.1. PQ quality: no PQ-breaking operator below dimension 9-15. Higgs: lambda_SM(M_I)
           = +0.0001 needed, from three unfixed quartics.
       [x] (g) Toward a prediction (tested: no principle fixes the quartics, see Phase 6). Done: the vacuum condition lambda_SM(M_I) > 0 bounds m_h, M_t and M_15 (T15g).
           Open: a principle that fixes the quartics (e.g. lambda(M_I) = 0
           at the scale where it is already ~0, which would predict m_h; T6 says the theory does not impose it), the
           discrete gauge symmetry for PQ quality and whether it also fixes the PQ singlet's coupling, the holomorphic
           Sigma Sigma D* D* terms in T15d, two-loop thresholds, and the neutrino fits redone with the (15,2,2) split.

4. [x] The unified sim (unified/so10_ps15.py): the same algorithm for PS+15 alone, every routine copied unchanged by
       tools/build_unified.py (a test checks it); its own CI job and expected output.
5. [x] The inverse sim (inverse/so10_ps15_inverse.py): PS+15 run from the data to the unknowns and on to what is left
       to measure (I1-I5), built the same way by tools/build_inverse.py; its own CI job and expected output.

## Phase 6: from survival to prediction (PS+15)
- [x] Abelian flavour symmetries with one more Higgs field (Part E5): excluded. Next: a non-abelian family symmetry.
- [x] A non-abelian family symmetry (A4, S4, Delta(27); 10 + 126): every class that relates the 13 charged-fermion
      observables is excluded (closest 19.4 sigma); the 30 survivors relate nothing (dof 0). The flavour sector of
      PS+15 with 10 + 126 is not made predictive by a family symmetry from these groups.
- [ ] A modular family symmetry (A4 = Gamma_3, S4 = Gamma_4; 10 + 126): run, inconclusive. No relating class reached
      the data (closest 38.6 sigma), but the search fails its own recovery check (h) on exactly those classes, so the
      exclusion is not established. Next: a search that recovers synthetic data at the closest classes' best points.
- [x] Decision (December 2026): PS+15's flavour sector is taken as fitted (traded), not derived. Three family-symmetry
      routes found no predictive class: abelian Z_N (closest 34 sigma), non-abelian A4, S4, Delta(27) (19.4 sigma),
      modular A4, S4 (38.6 sigma, inconclusive). With 10 + 126 the unconstrained sum rule already fits the data only on
      a thin set (9 exact charged solutions of 512 starts; neutrinos only in normal order, type I + II), and every
      relation tried cuts that set away. Larger groups (Delta(54), Delta(96), T', ...) would change which relations are
      imposed, not that one is: deprioritized, not excluded. Predictive effort moves to what PS+15 already fixes without
      the flavour fit: proton decay (the e+ pi0 floor and the fixed channel ratios) and the Higgs and top bounds.
- [x] The proton floor as a function of M_t (inverse sim, stage I6, December 2026): I3's constrained minimum of
      tau(e+ pi0) at the vacuum ceiling of each M_t, -3 to +1 sigma. The floor moves by 2.25 in ln tau per sigma(M_t)
      (heavy masses^2 >= 1e-3 of the box); it meets Hyper-K's 90 % CL reach (7.8e34) at M_t = 172.42 GeV (-0.52 sigma)
      and its 3 sigma reach (6.3e34) at 172.39, and Super-K's limit (2.4e34) at 172.27 GeV (-1.04 sigma). So within
      PS+15 Super-K already needs M_t >~ 172.3 GeV, and Hyper-K (10 years) sees e+ pi0 only if M_t < ~172.4 GeV.
      alpha_s, m_h, alpha_em, sin2 and the lattice at leading order: +/- 1.85 in ln tau, +/- 0.25 GeV on each
      crossing (Super-K 172.04-172.54; Hyper-K 90 % 172.19-172.70), alpha_s dominant. nubar K+ = 79.7 x e+ pi0, so
      e+ pi0 must come first: the nubar K+ floor reaches Hyper-K only at M_t = 171.81 (-2.6 sigma). Dated test: a
      top mass settled near 172.6 GeV with no e+ pi0 at Hyper-K is consistent; M_t below ~172.3 GeV is excluded by
      Super-K within PS+15 unless a heavy mass is tuned further than 1e-3; any nubar K+ signal before e+ pi0
      falsifies the dimension-six picture. The M_t grid is coarse (0.5 sigma, linear in between). (I7: with the
      top mass's interpretation and the RGEs' errors these crossings are 0.2-0.4 sigma statements, see below.)
- [x] How sharp I6's test is (inverse sim, stage I7, December 2026). (a) Buttazzo et al.'s theory errors on lambda
      and y_t move ln mu0 by +/- 0.44: +/- 0.1 GeV on each crossing. (b) The scale: the barrier Lambda_V moves the
      crossings ~0.15 GeV down, lambda_eff = 0 (Landau gauge) ~0.5 GeV up (Super-K's to 172.76; Hyper-K's beyond the
      grid's 172.86). (c) The top mass: Hoang's 0.5 + 0.25 GeV make the pole mass 172.57 +/- 0.63, and the MSR reading
      puts it 0.35 GeV higher. With every error the crossings sit only 0.2-0.4 sigma below today's M_t: the chance the
      pole mass is below Super-K's crossing is 33 % (17 % MSR), below Hyper-K's 90 % reach 41 % (23 %). So I6's "Super-K
      already needs M_t >~ 172.3" is a 0.4 sigma statement, not a bound, and whether Hyper-K sees e+ pi0 is close to
      even. What sharpens it: the top mass's interpretation (a threshold scan at a future e+e- collider measures a
      short-distance mass to well under 0.1 GeV) and alpha_s, more than Hyper-K's exposure.
- [x] The proton floor's coupling box (theory/ps15_coupling_box.py, December 2026): I3, I6 and I7 rerun with
      |lambda|, |eta/v| <= 1, 2, sqrt(4 pi) and 4 pi (a larger box rescales every coupling of each scan point, so it
      moves the heavy scalars against the heavy vectors). The floor at the central M_t: 1.8e35, 2.3e35, 1.7e35, 1.3e35
      years; the crossings move by +0.02 to +0.08 GeV (Super-K 172.27-172.33, Hyper-K 90 % 172.42-172.50), less than
      I7's RGE error and far below the top mass's interpretation; the chances 33-36 % (Super-K) and 41-50 % (Hyper-K).
      The box is not the prediction's weak point; the cancellation floor and the top mass are. 4/4 self-checks
      (box 1 is the committed inverse output).
- [x] The dark-matter doublet under the proton floor (theory/ps15_doublet_ceiling.py, December 2026). I2-I7 capped
      M_I with the SM's lambda alone; PS+15's light theory also holds the inert doublet, which lifts lambda_1. Over
      the doublet's 693 points at the central M_t: a floor at or beyond Super-K's limit at 91, below it at 93, no
      cap below M_P (no floor) at 372, no window at all at 137. On LZ's slice (lambda_4 = -lambda_3) the floor exists
      only for small portal couplings, -0.05 <= lambda_3 <= 0.10: at lambda_3 = 0 the cap is 8.4-9.5e10 GeV (not the
      SM's 6.2e10), the floor 1.0-1.2e35 yr and Hyper-K's crossing 172.51-172.53 GeV (median chance 47 % that Hyper-K
      sees e+ pi0 over the slice's points with a floor); from lambda_3 = 0.15 there is none. T15g's one-loop threshold
      (+/- 1/16 pi^2 in lambda_1 at M_I) changes these counts as much as the doublet does. So the proton floor is a
      conditional prediction: it needs the doublet's portal coupling small (and the threshold small), which the dark
      matter's own data do not yet decide. I2-I7's numbers are the SM-only cap and stand as that case. 4/4 checks.
- [x] The one-loop matching at M_I (theory/ps15_mi_matching.py). T15g's vacuum condition is tree-level, with an
      unknown threshold of +/- 1/16 pi^2 in lambda_1(M_I), and theory/ps15_doublet_ceiling.py shows that band moves
      the proton floor's counts as much as the dark-matter doublet does. Compute it: the light sector above M_I
      (the bidoublet, the 126's Delta_R, SU(4) x SU(2)_L x SU(2)_R; theory/ps15_quartics_theory.py's fields), its
      one-loop effective potential (Landau gauge, MS-bar, mu = M_I = M_WR) along the tree valley, matched to the
      SM's: the threshold is the heavy states' h^4 coefficient. Over the quartics that hold the Pati-Salam vacuum as a
      local minimum, bounded at M_I (and to M_GUT), at the vacuum's edge; then the doublet's counts with it.
      Left out and stated: the (15,2,2) (no quartic model yet) and nu_R's Majorana coupling (f = 0, as there).
      Result: Delta > 0 at every one of 2394 kept points (w = 0.1, 0.3, 1), so the condition only tightens. Its
      size: where its scale dependence is small ('scale' < 1/16 pi^2, 217 points) Delta = 1e-4 to 2e-3, inside
      T15g's band, and the doublet's counts and Hyper-K's chance on LZ's slice move little (median 47 % -> 32-41 %).
      Most points sit at |C/B| ~ 2, and there one loop gives Delta ~ 0.05 (w = 0.1's
      median), which would close the window at nearly every doublet point (652 of 693) and put the SM-only cap at
      1e5 GeV; there the tree elimination itself is unreliable (|Delta| < (C^2/B)/2 at only 8 of 796 points at
      w = 0.1). The heavy masses are not spread apart (a check of 14 points: every heavy scalar at 0.1-1.1 M_WR);
      Delta is the heavy vectors' (C/B)^2-enhanced shift of the 126's own quartic B, about as large as B there, so
      a two-step matching would not help: the next step is the one-loop potential across M_I as the vacuum condition.
      So the floor holds where the portal is weak next to the 126's own quartic (small C/B), in the tree-level
      reading (withdrawn by the one-loop potential, next entry). 6/6 checks, including
      an RG test of every log.
- [x] The vacuum at one loop across M_I (theory/ps15_vacuum_potential.py). The tree-level condition 4A - C^2/B > 0
      is not a statement about the one-loop potential where the gauge loops shift B by about B. Ask the potential:
      on the plane of the light Higgs and the 126's neutral field, the one-loop potential (mass terms retuned at one
      loop: M_WR = M_I, the light Higgs massless; the light SM's W, Z, top off, the MS-bar lambda = 0 reading) from
      h = 0.2 to 2 s0, and above that the running large-field quartic to M_GUT. For each quartic point, the
      lambda_SM(M_I) below which the Pati-Salam vacuum stops being the deepest point (L_crit), against the linear
      Delta and the resummed one; then the doublet's counts with lambda_1 held above max(L_crit, 0).
      Result: the potential needs lambda_SM(M_I) > L_crit with L_crit's median about 0 at every width (-1e-5,
      +9e-5, -1.2e-3 at w = 0.1, 0.3, 1) and |L_crit| < 1/16 pi^2 at 93 %, 73 %, 60 % of 1192 points, where the
      linear Delta's median was 0.04-0.22 (the resummed one, the gauge loops' shift of B kept, a third to a half of
      it). The threshold that the tree-level condition put on lambda_SM is not the potential's: the Pati-Salam
      vacuum stays the deepest point down to lambda_SM(M_I) ~ 0, the SM side's own condition. The doublet's counts at
      L_crit's median are the tree ones (Hyper-K's median chance on LZ's slice 47 %); at its 5/6 quantile (+0.0022)
      28 %. So the small-C/B condition above is withdrawn: the floor is conditional on the doublet's portal alone,
      with the threshold inside T15g's band. 5/5 checks. Not included: the (15,2,2), directions off the (h, s)
      plane, two loops, the gauge dependence of comparing V at different h.
- [x] The right-handed neutrinos' Majorana coupling in PS+15 (theory/ps15_majorana.py). Every vacuum calculation at
      M_I set f = 0 (-L = f psi^c Delta psi^c, M_N = 2 f v_R), while T15's neutrino fits need M_R,3 = 12-72 M_I, so
      f_3(M_I) ~ 3, and the repo asked only that f be perturbative at M_I. (A) f's one-loop RGE above M_I, derived
      from the general formula over psi^c = (4bar,1,2) (check: its lepton part is the repo's left-right 6 + 2), run
      on the PS+15 chain: the largest f_3(M_I) that stays <= sqrt(4 pi) to M_GUT, the M_R,3 = 2 f v_R it allows,
      against the fits'. Other Yukawas left out (each lowers the ceiling: an upper bound). (B) with f_3 = 0, f_max/2,
      f_max: theory/ps15_vacuum_potential.py's L_crit with N_3's loop in the potential and f's wave-function and box
      terms in region II's running quartics; the shift from f = 0 and the points where the box turns the 126's own
      quartic negative; then the doublet's counts.
      Result: Pati-Salam's RGE is 16 pi^2 df/dt = 17 f^3 - (45/4 g4^2 + 9/2 g_R^2) f (left-right's 8 f^3 recovered). The
      ceiling is f_3(M_I) <= 0.75 (0.74 with the two-loop chain's couplings), so M_R,3 <= 3.1 M_I, while every one of
      the 62 type I + II fits needs M_R,3 >= 12 M_I: 3.8 times the ceiling; at the fits' f_3 = 2.9 f is
      non-perturbative from 1.2 M_I and has a Landau pole near 1.8 M_I. The fits would need M_I >= 2.2e11 GeV. So
      PS+15's neutrino row stands only with a non-perturbative Y126 between M_I and M_GUT: a new condition, not yet in
      the verdicts. The vacuum: at f_max/2 L_crit moves by ~1e-7 (median); at f_max the box (-16 f^4 on one Delta
      quartic) turns the 126's potential negative before M_GUT at 170/175 points at w = 0.1, 33/158 at w = 0.3, 0/172 at
      w = 1; on the rest L_crit's median stays ~1e-3 and the doublet's counts at its median are the tree ones. 6/6
      checks. The output's feed header still says 'lambda_1 held above Delta' (theory/ps15_mi_matching.py's label);
      the shifts are -max(L_crit(f_max), 0) over the points with a finite L_crit.
- [x] The light (15,2,2) at M_I (theory/ps15_sigma.py). PS+15 keeps the 126's Sigma = (15,2,2) at M_15 = r M_I
      (r <= 1.38), and no vacuum calculation had a quartic model of it. Build one: its Hermitian couplings to Delta
      (every pairing of the index slots, ranked: group theory says 8, T15d took 6) and to the bidoublet (2 portals),
      normalised at the vev; its 120 states in theory/ps15_vacuum_potential.py's one-loop potential, and from M_15 up
      its sum-of-squares term in the running quartics. Over the same quartic sampling with one draw of Sigma's ten
      couplings per point: L_crit at r = 1 and 1.38 against L_crit without Sigma, the Cauchy threshold Delta_Sigma,
      the points where Sigma condenses on the plane; then the doublet's counts. Left out: Sigma's self-quartics and
      its couplings' running, the holomorphic quartics, the 10-126 mixing, f.
      Result: Sigma has 8 Hermitian couplings to Delta (T15d took 6). At the vacuum its mass^2 is negative for most
      draws (59/86, 51/60, 74/80 at w = 0.1, 0.3, 1; T15d: 81 %). Of the rest, Sigma condenses on the plane at r = 1
      at 15/27, 7/9, 3/6 points, every one with a negative Higgs portal: none of the 10 draws with K_h >= 0 does. So
      the vacuum needs Sigma's Higgs portal >= 0 (a sign condition). Where Sigma stays massive (12, 2, 3 points at
      r = 1) it moves L_crit down, i.e. relaxes the condition: median shift -5e-4, -2.4e-4, -1.9e-2 (r = 1.38
      alike); L_crit inside T15g's band at 83 % and 100 % at w = 0.1, 0.3. The linear threshold Delta_Sigma is
      positive and large (median 0.016, 1.3, 17), the tree reading misleading again as for Delta. The doublet's
      counts at L_crit's median are the tree ones; at its 5/6 quantile (+0.0016) Hyper-K's median chance on LZ's
      slice is 33 %. Few points; Sigma's self-quartics are not modelled. 5/6 checks: (c) agrees to 0.02-0.1 % at
      three points and misses its 1 % at the fourth (2.5 %), where Delta_Sigma = 0.002 and the extrapolated signal,
      2e-6 in L, is at the retuning's noise: an absolute 5e-5. Left as run, not re-toleranced.
- [x] PS+15's neutrino fits with M_R,3 under the Majorana ceiling (theory/ps15_capped_neutrinos.py). Part U's
      neutrino row is open because T15's 62 fits put M_R,3 at 12-72 M_I while f perturbative to M_GUT allows
      2 f_max v_R; but that search never knew the ceiling. Run the sim's own so10_sum_rule again (same starts, seeds,
      polish; source patched at run time with two marked insertions only) with a one-sided residual
      ln(M_R,3/C)/0.05 and a hard filter M_R,3 <= C, for five caps: none (must reproduce T15's line), the baseline
      fits' median (recovery), the middle, C_phys = the loosest 2 f_max(r) v_R(r) over T15b's rows with the proton
      allowed (10.8 M_I at r = 316) and C_vac = the same over stable rows (3.08 M_I, r = 1). Then T15b's mixing test
      with each row's ceiling, row by row, with its vacuum. Left out: fits at the r = 1 chain's M_I (as T15b), f_1,
      f_2 and other Yukawas in f's running (the cap is an upper bound), Part T7's thresholds, two-loop f, inverted
      ordering. Result (6/6 checks, about 1.9 hours of search): the baseline gives T15's line (62 fits, 11.6-71.9 M_I,
      type I chi^2 142.0) and the capped searches find fits down to the same floor: 33 under 21.1 M_I, 12 under
      15.1 M_I (lowest 11.5), but only 1 under C_phys (10.72 M_I, chi^2 0.12) and none under C_vac (best I+II chi^2
      397, type I 1507). The ceiling does not move the fits down; they sit on a floor near 11 M_I. The one fit is
      admitted only at r >= 316 (metastable), where T15b's mixing needs lambda = 522, rising with r. So the neutrino
      row stays open, now on firmer ground: within T15's chain no fit has a perturbative f with the doublet mixing
      at |lambda| <= 1, stable vacuum or not.
- [x] PS+15's GUT-scale thresholds and the neutrino row (theory/ps15_threshold_neutrinos.py). The capped search left
      the thresholds out, and Part U says only they (Part T7, up to x23) could supply the factor 3.8 in v_R; but the
      same thresholds move the proton and the vacuum. Take them one potential at a time: T7's 9 corners and T15h's
      viable potentials (its draws replayed; each potential's heavy logs give the shift of PS's two matching
      conditions, solved at two loops), each with its own M_I, g_R, tau_p, Majorana ceiling C = 2 f_max v_R and
      lambda_SM(M_I). Fits on a grid 2^k M_I,0 up to the largest proton-allowed M_I (the capped search, cap kappa_max
      M_I,k); each point takes the next grid run up, admits fits under its own C, and puts them to T15b's mixing test
      at r = 1. Reading: a T15h potential with neutrinos, proton and strict vacuum (lambda_SM(M_I) > 0) puts the row
      back to traded; with the one-loop band (> -1/16 pi^2) only, traded at the vacuum's theory error; none: open,
      with the thresholds counted. Left out: r > 1 with thresholds, fits between grid points, f_1, f_2 and other
      Yukawas in f's running, thresholds at M_I beyond the band, two-loop f, inverted ordering. Result (5/6 checks;
      points 16 min, four grid runs about 1.5 h each, run together): fits exist once M_I is lifted: none at M_I,0
      and 2 M_I,0, 3 at 4 M_I,0 and 60 at 8 M_I,0 (M_R,3 from 5.1e11 GeV). Of T15h's 381 solved potentials (3 of
      384 draws give no consistent chain) 175 admit a fit with the mixing test, 242 keep the proton, 125 the strict
      vacuum, 371 the vacuum with the band; neutrinos and proton together 42, all at M_I = 1.6-2.9e11 GeV with
      tau_p = 2.5-5.5e34 yr (just above Super-K) and lambda_SM(M_I) = -0.0023 to -0.0015: inside the one-loop band
      (-0.0063) but none with the strict vacuum. T7's corners: neutrinos and proton never together. So the
      thresholds that lift M_I far enough for perturbative neutrino fits put M_I above mu_0: the neutrino row
      stays open, traded only at the vacuum's one-loop theory error, and on those potentials the proton sits
      within Hyper-K's reach. Check (b) fails: the full two-loop M_I differs from T15h's linear model by a median
      0.066 in ln (worst 0.89) against the registered 0.06; the run uses the full solve, so this measures the
      sim's linear model, not this result. Left as run, not re-toleranced. Two fixes after registration,
      disclosed: (a)'s quantiles over every viable draw (as the sim) and the report's verdict key for T7.
- [x] The thresholds and the neutrinos, refined (theory/ps15_threshold_neutrinos_fine.py). Two omissions of the run above
      could move its 42: the fit grid steps by 2 in M_I across the edge (2 M_I,0: none; 4 M_I,0: 3 fits), and the
      ceiling took f_1 = f_2 = 0 while PS's RGE has 2 Tr(f f^dag) f. Same points; capped grid at M_I,0 2^k, k = 1,
      1.5, 2, 2.5, 3 (one more marked insertion keeps each fit's three M_R); per point and fit the ceiling with f_i(M_I)
      = (M_i/M_3) f_3, all three run together (vectorised RK4, bisection). Reading as above; checks include the
      k = 1, 2, 3 runs reproducing the first script's and rho = 0 giving the sim's ceiling.
      Result (6/6 checks; five grid runs about 3 h each, run together, report 8 min): the half steps find no fit at
      k = 1.5 and 40 at k = 2.5 (M_R,3 from 6.7e11 GeV), and add no potential: without f_1, f_2 the count stays at
      the first script's 42 of 381 keeping the neutrinos and the proton, and with them it is 41 (f_1, f_2 only lower the ceiling, by check (e)), at M_I = 1.65-2.92e11 GeV, tau_p = 2.5-5.5e34 yr,
      lambda_SM(M_I) = -0.0023 to -0.0015, mixing |lambda| 0.0045-0.007; none with the strict vacuum. So neither
      omission moves the reading: the neutrino row stays traded at the vacuum's theory error. No fixes after
      registration.
- [x] PS+15's neutrino fits with their Yukawa matrices (theory/ps15_neutrino_yukawas.py): the data stage of the
      two-loop vacuum at M_I, deciding nothing on its own. The fine script's grid runs at k = 2, 2.5, 3 rerun with one
      more marked insertion keeping each fit's unknowns and quark masses, from which M_D = M_u + r (M_d - M_e) and
      M_R = (M_d - M_e) M_R_per_dm are rebuilt (the sim's formulas). Checks: the routine is the sim's with only the
      marked insertions; each run reproduces the fine run's fit count and best chi^2; the rebuilt M_R and M_e give
      the stored M_R and the lepton masses. One smoke run with a reduced search before registration (k = 3: 3 fits,
      M_R rebuilt to 6e-13, M_D's largest singular value about 1.3 m_t).
      Result (3/3): 3, 40 and 60 fits at k = 2, 2.5, 3, as the fine run; M_R rebuilt to 6e-12, M_e within 7e-3 of the
      lepton masses (tolerance 3e-2). M_D's largest singular value is 1.06-1.21 m_t(M_I): the third family's Dirac
      Yukawa is about the top's on every fit, so the right-handed neutrinos' loops at M_I are not small.
- [x] PS+15's vacuum at M_I at two loops, with the right-handed neutrinos (theory/ps15_vacuum_two_loop.py, with the
      general two-loop potential theory/martin_v2.py): the calculation CLAUDE.md names as the most decisive one undone.
      The theory at M_I (bidoublet, Delta, 21 vectors, three families with the top's and each fit's Yukawas and Delta's
      Majorana coupling), Martin's two-loop potential in Landau gauge with the light states' infrared terms resummed,
      L = lambda_SM(M_I) matched against the SM's two-loop potential at mu = M_I, and the vacuum read as 'no deeper
      point': region S (the SM's lambda_eff >= 0 from 1e6 GeV to 0.2 M_I), region I (h = 0.2 to 2 s0), region II
      (the earlier flow). Per heavy-quartic draw (5000 per width, the earlier seeds) L_crit in readings A2 (every state,
      two loops), A1 and B1 (the earlier reading); the neutrino sector added per fit (median of three draws). Reading:
      over the 41 neutrino potentials, none keeps the vacuum for any draw (or region S fails for all): the neutrino row
      FAILED; some for every draw: PASSED; otherwise TRADED on the heavy quartics. Nine checks (a)-(i) in the docstring.
      Before registration: smoke runs of the parts (the stage: 41 potentials, 34 fits, region S; one draw; three
      neutrino tasks), which found and fixed in theory/martin_v2.py a cancellation in Ihat with two small arguments
      (u, v rationalised), extended precision for vector functions with a very light vector, a mass-class rule that
      merged light states with zeros, and the |m^2| convention for tachyonic light states (now m^2 + i0, real part,
      which removed a kink in V2 at the tree valley); and in the script, a Newton start, the two-loop s-step and the L
      fit (2a/h^2 + L + c h^2). Check (f)'s tolerance (5e-5) was set from the smoke run's 2.6e-5, before registration.
      Result (full run, about 4 h on 4 cores, the report 9 min): 5/9 checks pass, and the calculation FAILED its own
      checks, so its verdict line ("PASSED at two loops") is void and the neutrino row stays traded (no ledger change).
      Passed: (a) Martin's potential reproduces Degrassi et al. (2.0e-15), (b), (c), (d), (i). Failed: (e) B1 against
      theory/ps15_vacuum_potential.py's L_crit, max 1.5e-06 against 1e-6 (one loop, close); (f) the two-loop L moves 0.057
      and 93 (against 5e-5) when the small h halves at the w = 0.3 and w = 1.0 test draws (2.2e-05 at w = 0.1); (g) the
      additive neutrino model against six full calculations, max 9.7; (h) L_crit (A2) moves 4.2 and 256 with the finer h
      grid. After the run, a diagnostic (not part of the registered output) printed Q(h) = 4 [V(h) - V(0)]/h^4 at the
      failing draws: it is of order 0.1-7 and swings with h from 0.1 down to 0.006, where L should be about 1e-3, so the
      three-point fit has nothing sensible to fit; the residual is not of the form 2a/h^2 + L + c h^2 (a light-scalar
      term the infrared resummation does not cancel away from the reference draw, and double precision in V(h) - V(0)
      below h ~ 0.01, are the suspects; not yet shown). The neutrino tasks fail more broadly: 85 of 102 give |L_crit|
      >= 0.1 in every reading, one loop included (two fits reach 1e6-1e19 at the grid's edge, h = 0.2), and the holdout's
      w = 1.0 rows give -14 to -20; the "delta_nu" ranges in the output are these failures, and the verdict's minimum over
      fits picks them up. What stands: region S, the SM's two-loop lambda_eff from 1e6 GeV to 0.2 M_I, is positive for all
      41 potentials (smallest +0.0034 to +0.0050), and A2 - A1 is positive at every width's quantiles, but neither
      decides the row while regions I and II at two loops are unreliable. Left as run, not re-toleranced. The next step is
      a repaired method (registered anew): a Q(h) test per point, extended precision for V(h) - V(0), and the neutrino
      sector's light-state treatment.
- [x] PS+15's two-loop vacuum re-read with each draw's matching ambiguity (theory/ps15_vacuum_two_loop_ambiguity.py),
      the first part of the repair. Diagnosis after the failed run (smoke scripts in the session's scratch space, not
      kept): a full s-minimisation reproduces the one-step smin (so smin is not at fault); Q(h) carries a term e ln h^2
      that the fitted form leaves out, because the SM side is matched at tree level (its g, g', g3, y_t, and its light
      quartic) while the full theory's light states are not. The term grows with the critical tree quartic lambda_tree
      (the one-loop threshold, large where Delta's quartic B is small next to the portal C), so at |lambda_tree| ~ 0.2 the
      one-loop "L" itself (reading B1, theory/ps15_vacuum_potential.py's) depends at 1e-2 on where it is read, and at two
      loops ten times more; the run's test draws at w = 0.3 and 1 were such draws. Separately, for some fits the Majorana
      coupling (M_R up to 4 M_I) makes Delta's radial curvature at (0, s0) negative at one loop: no vacuum at s0 there.
      A scheme that also retunes B and C (tried) removes the log at w = 0.1 but leaves one-loop thresholds of order the
      tree couplings in the wider boxes, so it is not used. Method: the run's critical points lt_c (which do not depend on
      how L is read) are kept; at each, L on eight field values with and without the log, delta = their difference + the
      residual; the s-curvature per draw and fit; a draw counts as pass or fail only beyond its ambiguity, else undecided.
      Reading: PASSED if some potential passes every draw, FAILED if every draw fails for every potential (or region S
      fails), otherwise TRADED; six checks (a)-(f) in the docstring, tolerances set before the run. Smoke run: three
      draws, two neutrino tasks, one fit's stability (draw at lt_c ~ 0: delta 6e-7 at one loop, 2e-4 at two). The second
      part of the repair, if this leaves most draws undecided, is the one-loop matching of g, g', g3 and y_t at M_I.
      Result (results/theory/ps15_vacuum_two_loop_ambiguity.txt): 4 of 6 checks pass; (a) failed narrowly (the cached L
      reproduced to 5.6e-9, against 1e-9) and (e) failed outright (kappa1 moves by 1.9e-2 when its step is halved, so the
      stability counts are not converged). Left as run, not re-toleranced. The top-alone ambiguity delta has medians
      2.4e-4, 7.0e-4 and 6.7e-3 at one loop (B1; w = 0.1, 0.3, 1) and 9.3e-4, 1.5e-3 and 1.1e-2 at two loops (A2), with
      upper sixths of 3e-3 to 4e-1, as large as or larger than the margins (about 2e-3) the neutrino row turns on, so the
      one-loop band (B1) is itself unresolved on most draws. The neutrino sector's additive model is worse: its per-fit
      ambiguity has median 1.0 (B1), 0.7 (A1) and 1.5e3 (A2), so every draw of every potential is undecided in all three
      readings, and checks (c) and (d) pass only because those ambiguities are large. kappa1 > 0 for all 207 draws on the
      top alone, but only 17 of 34 fits keep it at every draw. The registered reading gives TRADED: the neutrino row
      stays traded, now with a measured reason (the matching ambiguity, not the margin, decides nothing), and the ledger is
      unchanged. Next: the one-loop matching of g, g', g3 and y_t at M_I (the source of the log), and a treatment of the
      neutrino sector that does not add its shift to the top-alone L.
- [x] PS+15's two-loop vacuum with the light theory matched at one loop (theory/ps15_vacuum_matched.py, with
      theory/martin_se.py: Martin's one-loop scalar and fermion self-energies of a general theory at zero momentum), the
      second part of the repair. Diagnosis after the ambiguity run (smoke scripts in the session's scratch space, not
      kept), three causes of its large deltas: (1) round-off: martin_v2's V2 is noisy at 1e-12 of its size at small h,
      because its vector functions lose digits where a light W or Z sits beside a heavy state and switch to 50 digits
      only below a mass ratio of 1e-6; with that switch at 1e-2 (a numerics setting, V2 0.4 s instead of 0.2 s) the noise
      is at machine precision; (2) the fit form: Q's small-h corrections are powers with logs (h^2, h^2 ln h^2, h^4), not
      a pure e ln h^2; at one loop, where no log can remain, F4 still found one and moved L by up to 6e-3; (3) the SM
      side mixed orders (its loops iterated with L) and used tree couplings. Method: the matching per draw at mu = M_I
      (Z_h from the light Higgs's hard Pi'(0); 1/g^2 thresholds of every heavy eigenstate with its own index and mass,
      plus the heavy vectors' MS-bar constant; y_t from the top's hard self-energy); A1 with a tree SM side, A2 (the
      answer) with the SM side's one-loop part at the matched couplings, L1/Z_h^2 and h_e = sqrt(Z_h) h, its two-loop part
      at tree couplings; L read on three windows of a 17-point grid with a five-term power fit, the ambiguity being
      the windows' spread plus the residual; the run's critical points and the ambiguity run's stability kept; the
      neutrino tasks re-read with each fit's own matching; the reading as registered before. Seven checks (a)-(g) in the
      docstring, tolerances set before the run. Smoke run (five draws, six neutrino tasks, the six full calculations):
      checks (a) Pi(0) = V1'' to 4e-7 and the anomalous dimensions to 1e-15, (b) 6e-7, (e) 1e-16, (f) and (g) pass;
      on the w = 0.1 test draw A1's and A2's ambiguities are ~1e-6 (the earlier delta there 2e-4) and the matching moves
      A2 by -1.9e-4; the w = 0.3 and 1 test draws have L and u of order 1 (as in the earlier runs); in the prototype,
      draws with |lambda_tree| ~ 0.06-0.08 kept a window spread of 6e-4 to 2e-3 (power corrections). The thresholds:
      g' and g3 move by -1e-2 to +5e-3, g not at all (no heavy state carries SU(2)_L), y_t by -2e-3 to +3e-3, Z_h - 1
      from -2e-3 to +9e-3. Smoke fixes, disclosed: the light-state index total subtracted the heavy vectors' Goldstones
      twice (check (c) failed on rows computed before the fix); check (d)'s top-degeneracy tolerance was set at 1e-5,
      not 1e-8, after the smoke showed a fit's charm-top mixing splits the six states at ~5e-7.
      Result (results/theory/ps15_vacuum_matched.txt): 6 of 7 checks pass; (d) failed narrowly (y_e at the two
      background values agree to 1.1e-5 against 1e-6; the top's states to 2e-6 against 1e-5). Left as run, not
      re-toleranced. The thresholds: g unmoved, g' -1.7e-2 to +6e-3, g3 -1.3e-2 to +5e-3, y_t -2.3e-2 to +3e-3,
      Z_h - 1 from -1.5e-3 to +5.3e-2. The top-alone ambiguity u (A2) has medians 6.8e-5, 1.6e-4 and 1.9e-3 at
      w = 0.1, 0.3, 1 (the earlier delta 9.3e-4, 1.5e-3, 1.1e-2), upper sixths 5e-3 to 2e-1; the matching moves A2 by
      -1.9e-4 (median) at every width. The neutrino tasks remain pathological: at the clean w = 0.1 test draw the fits'
      A2 L has median -4e11, so delta_nu runs to -2e13 with ambiguity median 10, and every draw of every potential is
      undecided in A2 (A1: 93-99 % undecided). RESULT: TRADED, unchanged; check (g) passes only because those
      ambiguities are huge. Post-hoc diagnostic (not part of the registered reading): with the top alone, against
      the potential with the largest lambda_SM(M_I) (-0.0015), the draws pass/fail/undecided 7/66/5 at w = 0.1,
      15/46/1 at w = 0.3, 1/64/2 at w = 1, so without a neutrino shift the vacuum condition fails on most draws; the
      row now turns on the neutrino sector alone. Next: the fits' critical points re-solved with the matched reading,
      their s-stability (kappa) checked there, and the neutrino sector read only where the vacuum at s0 exists.
- [x] PS+15's two-loop vacuum with the neutrino sector solved per draw (theory/ps15_vacuum_nu_direct.py), the step the
      matched run named. Diagnosis from the matched run's cached tasks (no new computation): every pathological neutrino
      value (|L| ~ 1e6-1e15) is a fit-draw pair with no Pati-Salam minimum at s0 (kappa1 <= 0 or ~ 0), where V(h) - V(0)
      jumps and Q diverges as 1/h^4: a failure, not a number to average; the other two test draws (w = 0.3, 1) have
      L ~ 1-10 even with the top alone, so the additive shift's median over the three test draws was not a model; on the
      clean w = 0.1 draw the stable fits give L_A2 from -6e-4 to +1.7e-2 with u ~ 1e-4, a spread of 2e-2 across fits.
      Method: per fit and draw, the full theory with the fit's Yukawas and Majorana coupling (reference couplings),
      solved directly: A1 and A2 critical points as the run's neutrino tasks were; kappa at both orders and two steps
      (unstable: the pair fails; signs differing: undecided); the matched reading (each fit's own Z_h, gauge thresholds,
      y_t). Tasks: the two k = 2.0 fits (30 potentials, the five largest lambda_SM(M_I) among them) on all 207 draws; the
      32 k = 2.5 fits (11 potentials, lambda_SM(M_I) <= -0.00196) on the first four kept draws of each width (a cost
      choice). Reading: per potential and draw, pass if some admitted fit has lambda_SM(M_I) - L_A2 > u, fail if every
      fit fails (or is unstable), else undecided; PASSED if some potential passes every draw of a full draw set, FAILED
      if every draw fails for every potential, otherwise TRADED; the per-potential fractions reported. Five checks
      (a)-(e) in the docstring, tolerances set before the run. Smoke run (three pairs): an unstable pair (k = 2.5, fit 8,
      w = 0.1) screened in 45 s; [2.0, 2] at w = 0.1 stable, L_A2 = -5.95e-4 (u 2.1e-4), the top alone's 5.1e-4; [2.0, 1]
      at the w = 0.3 test draw L_A2 = 1.88 (u 0.47); the cached critical points reproduced (A1 exactly, A2 to 3e-11).
      Smoke fix, disclosed: check (a)'s A2 tolerance was set at 1e-8 (drafted as 1e-5) after the smoke's 3e-11.
      Result (results/theory/ps15_vacuum_nu_direct.txt): 3/5 checks pass. Stability: the 414 k = 2.0 pairs all stable
      at both orders (409 A2 critical points solved); of the 384 k = 2.5 pairs 300 stable, 83 unstable, 1 undecided (296
      solved). The [2.0, 1] and [2.0, 2] fits: L_A2 median +1.1e-3 and +1.3e-3, 0.5-0.6e-3 below the top alone's at the
      same draws, ambiguity median 2e-4. Reading A2 per potential: passing 4-33 % of its draws (median 6 %), failing
      50-92 % (median 86 %), undecided median 8 %; no potential passes every draw (0 of 29 on the full set, 0 of 12 on
      the subsample) and none fails every draw. RESULT: TRADED (A1 and A2t too), unchanged in word; the heavy quartics
      must lie in a minority of their box. Failed checks, left as run, not re-toleranced: (a) one task of 70 ([2.5, 23]
      at the w = 0.3 test draw, a pair with u = 42) reproduces A2's lt_c to 7.9e-7 against 1e-8 (the drafted 1e-5 would
      have passed; the tightening was disclosed at registration; the next worst is 1.7e-9); immaterial to any verdict.
      (d) own couplings: the six pairs move L_A2 by 9.7e-3, 3.0e-3, 1.2e-2, 1.3e-3, 1.2e-2 and 4.0e-4 against allowed
      7.2e-4, 4.2e-4, 6.3e-4, 6.5e-4, 3.7e-4, 3.6e-4, in both directions (the largest among stable pairs: potentials 133
      and 97 at draw 10, +1.2e-2; potential 281's [2.0, 1] at draw 10 is unstable at two loops at its own couplings, a
      fail, so its -9.9e-3 is not a usable value), so the per-draw verdicts at the reference couplings are not reliable and the
      fractions above are indicative; this matters more than any other caveat. Disclosed: after registration the
      thread limits were moved before the NumPy import (ab682b6, speed only); a container restart stopped the run, which
      resumed from its saved rows. Next: each potential at its own couplings, at least on the 12-draw subsample.
      Correction (made when registering the next step): the registration above counts 30 potentials at k = 2.0 and 11 at
      k = 2.5; they are 29 and 12 (the script's report counts 41 in all). The tasks were defined by fit, so nothing run
      changes.
- [x] PS+15's two-loop vacuum with the neutrino sector at each potential's own couplings (theory/ps15_vacuum_nu_own.py),
      the step ps15_vacuum_nu_direct.py's failed check (d) named. Method: that script's per-pair solve (critical points,
      kappa at both orders and two steps, the one-loop matched reading), with the theory built from the potential's own
      Pati-Salam couplings, M_I and y_t (the path its check (d) used). Tasks: the 29 potentials whose fits are all at
      k = 2.0 (lambda_SM(M_I) -0.00151 to -0.00193), every fit they admit, on the 12-draw subsample (first four kept
      draws of each width): at most 648 pairs. Per potential and draw the fits run in the order of their reference L_A2,
      stopping at the first pass (a draw passes if some fit passes: no verdict changes, only cost). Reading as before
      (A2): per draw pass / fail / undecided; FAILED if every draw fails for all 29 (the 12 at k = 2.5 would stay open),
      else TRADED; every potential passing all 12 draws named as a candidate whose full draw set is next. Reported
      beside: own against reference per potential, and L_A2(own) - L_A2(ref). Three checks (a)-(c) in the docstring.
      Cost choices, from the smoke run (one group: 145 s and 420 s per pair): the 12 potentials at k = 2.5 (up to 2484
      more pairs) and the other 195 draws left for later. Smoke run: potential 281 at the first w = 0.1 draw reproduced
      the earlier holdout's L_A2 exactly (-9.86e-3); its [2.0, 1] pair is unstable at two loops there, so it fails (the
      correction to ps15_vacuum_nu_direct.py's Result above). Smoke fix, disclosed: the scope was drafted as all 41
      potentials and cut to the 29 at k = 2.0 after the smoke's timing; check (a)'s minimum solved set at three (drafted
      four) to match.
      Result (results/theory/ps15_vacuum_nu_own.txt): 3/3 checks pass; RESULT TRADED. 640 of at most 648 pairs solved
      (8 skipped after a first pass); 633 stable at both orders, 7 unstable; A2's critical point solved for 627 (99.1 %).
      Per potential at its own couplings: passing 0-1 of 12 draws (median 0), failing 10-12 (median 11). No potential
      passes all 12 draws, so no candidate is named; 11 of 29 fail every draw; 13 pass exactly one draw. The passes sit
      almost all on one draw (w = 1.0, draw 226; post-hoc tally). Own against reference: L_A2(own) - L_A2(ref) has
      quantiles -1.2e-3, +1.1e-5, +1.8e-2 (1/6, 1/2, 5/6), beyond the two ambiguities for 123 of 638 pairs, so check (d) of
      ps15_vacuum_nu_direct.py was right that the shared couplings mattered; the per-potential counts moved by about one
      draw each and the verdict word did not. The trade is now thinner than before: on this subsample the vacuum holds for
      at most one draw in twelve at any k = 2.0 potential. The run was stopped once by a container restart and resumed
      from its saved rows (the in-flight pairs recomputed); wall time about 14.5 h on four workers (the report's
      "Elapsed" is the report alone). Next, if the row is to be decided: the 12 potentials at k = 2.5 (lower lambda_SM,
      expected to fare worse) and the full draw set for the k = 2.0 potentials, or a sharper prior on the heavy quartics.
- [x] PS+15's two-loop vacuum with the neutrino sector at own couplings for the 12 potentials at k = 2.5
      (theory/ps15_vacuum_nu_own25.py), the set ps15_vacuum_nu_own.py left out, so that the 12-draw subsample is covered
      for all 41 potentials. Method and reading exactly ps15_vacuum_nu_own.py's (imported; only the set differs): 207 fits
      on 12 draws, at most 2484 pairs, each (potential, draw) stopping at its first pass. FAILED for this set if every draw
      fails for all 12, else TRADED; every potential passing all 12 draws named as a candidate. The row as a whole cannot
      become FAILED from this run (the k = 2.0 set had passing draws). Three checks (a)-(c) in the docstring; (a) now has
      the two k = 2.5 holdout pairs of potential 97 and asks at least one solved. Smoke run (timing only, potential 190 at
      the w = 0.3 draw 418): two pairs, 389 s and 437 s, both stable and failing at own couplings, one of them unstable at
      the reference couplings. About three days on four workers. Correction, disclosed: when proposing this step I quoted
      about 200 pairs and 4-5 hours, confusing the 207 fits with pairs; the user chose the full set after the corrected
      estimate.
      Result (results/theory/ps15_vacuum_nu_own25.txt): 3/3 checks pass; 2303 of at most 2484 pairs solved (2223 stable at
      one and two loops, 80 unstable). TRADED for this set: no potential passes all 12 draws and none fails all 12. Own
      fractions per potential: passing 0.08-0.25 (median 0.17), failing 0.58-0.83 (median 0.75), undecided up to 0.33
      (potential 190: 1 / 7 / 4). Own couplings move L_A2 more than at k = 2.0 (quantiles -8.6e-3, -2.4e-6, +7.8e-2;
      beyond the ambiguities for 767 of 2113 pairs), but the per-potential fractions barely change from the reference
      couplings' (median passing 0.17 both). Against the registration's expectation, these lower-lambda_SM potentials
      fare better than the k = 2.0 set (median 2 passing draws of 12, against at most 1). Post-hoc, not a check: the
      passes sit on three draws only, w = 1.0 draw 226 (11 of 12 potentials), w = 0.1 draw 219 (7) and w = 0.1 draw 10
      (4); the other nine draws fail or are undecided for every potential. The run was stopped twice by container
      restarts (at 919 and 1712 pairs) and resumed from its saved rows each time (the in-flight pairs recomputed); wall
      time about 3 days on four workers (the report's "Elapsed" is the report alone). With all 41 potentials now on the
      12-draw subsample, the row stays traded, and what decides it is which heavy-quartic draws are allowed: a principled
      prior on the heavy quartics, or the full draw set.
- [ ] PS+15's two-loop vacuum at own couplings on the full draw set screened by a physics prior
      (theory/ps15_vacuum_nu_prior.py). The subsample runs left the row traded on which heavy-quartic draws are allowed;
      more draws from the same boxes cannot decide that, a prior can. The prior is the repository's own, set in T15g (Q0)
      and published by theory/ps15_mi_matching.py: the heavy sector bounded below and perturbative from M_I to M_GUT (one-loop
      flow, threshold-free scales, sample columns, |lambda| <= 4 pi), applied unchanged to all 207 draws. Every admitted draw
      outside the subsample is solved for all 41 potentials exactly as ps15_vacuum_nu_own.py; admitted subsample draws reuse
      its and ps15_vacuum_nu_own25.py's rows. Reading over the admitted set: PASSED if some potential passes every admitted
      draw, FAILED if every potential fails every one, VOID if none is admitted, else TRADED. Four checks (a)-(d) in the
      docstring; (a) asks the screen to reproduce ps15_mi_matching.py's published counts (725 of 796, 141 of 776, 0 of 822)
      on that script's own sampling. Known before registering, disclosed: those counts (so w = 1 was expected to be
      excluded) and the subsample's passing draws (w = 0.1 draws 10 and 219, w = 1.0 draw 226, which carried most passes);
      the prior was not chosen for that and is applied unchanged, and no draw of the 207 was screened before this entry.
      Smoke run (timing and code only): the flow takes about 10 ms a draw (a synthetic point, another seed); the report run
      on a fake screen admitting just the subsample reproduces the two subsample runs' counts. Expected about 80 admitted
      draws, about 265 pairs each at about 400 s: about three weeks on four workers. The stronger prior, SO(10)'s relations
      among the quartics at M_GUT, is the next step, to be registered on its own.
- [x] The weak mixing angle from R (theory/ps15_edge_weak_angle.py). PS+15 trades its three gauge couplings for M_I,
      M_GUT and alpha_GUT, so alone it predicts none of them at low energy; R is one condition more, so far spent on m_h.
      Read the other way, with m_h measured and alpha_em(M_Z), alpha_s(M_Z) kept, it fixes sin^2 theta_W(M_Z): solve
      lambda_SM(M_I(s2)) = 0 at m_h = 125.20 for s2 (PS+15's two-loop chain; R1's three-loop SMDR-anchored routine, imported
      unchanged). The same constraint as the Higgs prediction, not a second one: the question is how sharply R plus
      unification fixes the angle. Errors: every term of F1's budget recomputed at the solved s2 (inputs other than s2,
      R1's theory errors, the threshold's position over the potential's spectrum, the order of the solve, the matching at
      M_I, the measured m_h), carried through dm_R/ds2, and the band also solved directly. Reading: CONSISTENT if the
      measured 0.23129 +/- 0.00004 lies within 3 sigma, else INCONSISTENT; SHARPER or NOT SHARPER than the measurement.
      Five checks (a)-(e) in the script. Known before registering, disclosed: the resistance sim prints R1's m_h shift for
      s2 + 1 sigma (-0.01 GeV, rounded), which puts the answer near 0.2311 +/- 0.01, so NOT SHARPER is expected; and a
      crash check at the measured s2 only (m_R = 125.155 GeV, R1's 125.15), which caught one error before this entry: the
      threshold's position scaled M_I by the quantiles' median instead of by the threshold-free M_I as F1 does (fixed).
      Run alongside the neutrino run above on one core: about half an hour. First run stopped after 2 h with no output:
      the registered root window (0.215-0.245) reached s2 where the chain has no consistent solution (at 0.245, M_I =
      7e-8 GeV), and the Higgs solve stalled there. Fixed without seeing any result: the root is now found by scanning
      outward from the measured s2 in steps of 0.0025 over consistent chains only, a band end beyond that range is
      reported as open, and check (c) then fails (it now also asks the band to close).
      Second fix, after intermediate values were seen (disclosed): the container restarted twice during the rerun (about
      3 h and 1.7 h of CPU lost), so it was resumed through a scratch driver that memoises the script's m_r and m_i calls
      on disk (pure functions; the output equals a straight run's, but its Elapsed counts only the last stretch). That
      memo showed the run hung again: the solved s2 (0.23108), its budget (2.62 GeV) and the lower band end (0.23844)
      were found, but m_R peaks near 126.37 GeV at s2 = 0.217-0.219, below m_h + sigma = 127.8, so the upper end has no
      root. The scan skipped inconsistent chains (0.2138 and below; 0.2463-0.2538) and went on past them, then met an
      isolated consistent chain at 0.25629 (M_I = 1.4e5 GeV) and solved m_h at its inconsistent neighbour (M_I = 10 GeV),
      which stalled. Fixed: each direction now stops at its first inconsistent chain, as the docstring already said;
      the open end's label now says why it is open. No check, tolerance or reading changed; check (c) will fail.
      Result (4/5 checks): sin^2 theta_W(M_Z) = 0.23108 +/- 0.01243 (linear carry; dm_R/ds2 = -210.6 GeV, budget 2.617
      GeV at the solved s2, F1's terms recomputed: 2.639 at the measured s2 against F1's 2.64), measured 0.23129: +0.02
      sigma, CONSISTENT, NOT SHARPER (311 times the measured error). Direct band: m_h - sigma at 0.23844; m_h + sigma
      open, since m_R peaks near 126.37 GeV where the chain is consistent; check (c) FAILS on that open end, as the
      second fix said it would. The angle is bounded above only (s2 < 0.2384 at 1 sigma). The same constraint as the Higgs
      prediction, so no new evidence; what it shows is how far R plus unification is from predicting the angle: its
      error is the Higgs budget over dm_R/ds2, and the GUT position and the matching at M_I dominate it. Wall time over half a day
      across three container restarts (two full runs lost, one resumed from the memo); the printed Elapsed (143 s) is
      the last resumed stretch only.
- [x] Which dark matter PS+15 can carry, every minimal candidate counted (theory/dm_scan.py). Dark matter is known
      through gravity (Omega_c h^2 = 0.1200); Part AA3 turns that into a particle's mass by freeze-out and tried three
      candidates, keeping the inert doublet. Whether that match is evidence depends on how many options were tried, so
      the whole menu the literature defines is tried and counted: Cirelli-Fornengo-Strumia's 13 minimal multiplets
      (hep-ph/0512090, table 1), each making a share f = 1, 1/2, 1/4, 1/10 of Omega_c (the rest the axion): 52
      configurations. Per configuration, the sim's own routines: the freeze-out mass, the PS+15 chain at two loops with the
      multiplet in its SM stage (U: unifies), tau(p -> e+ pi0) above Super-K (P), and the edge rule's m_h within 2 sigma of
      125.20 with PS+15's 2.64 GeV budget (H); robustness with the mass x 1/2 and x 2 (Sommerfeld). Reading: the inert
      doublet FORCED if it alone survives at f = 1, NOT UNIQUE if others survive (each a separate prediction), IN DOUBT if
      it fails. Three checks (a)-(c) in the docstring. Smoke run (the inert doublet and check (b) only): M_I, M_GUT and
      tau_p = 5.1e35 yr reproduce the sim's PS+15; the 13 masses agree with CFS's table to 3.4 %. Smoke fixes, disclosed:
      the edge m_h now uses the sim's anchoring of the SM couplings (smdr_offsets; 125.18 -> 125.155 GeV, the sim's
      125.15), with that added to check (a); check (b)'s tolerance set at 5 % (drafted as 10 %) after the smoke's 3.4 %.
      Result (results/theory/dm_scan.txt, 25 min): 4/4 checks pass. 4 of 52 configurations survive U, P and H, all four
      robustly, and all four are the inert scalar doublet (f = 1, 1/2, 1/4, 1/10 at 573, 402, 282, 177 GeV; M_I =
      5.7-6.1e10 GeV, tau_p = 4.1-5.1e35 yr, m_h = 125.15-125.19 GeV). 19 configurations unify, 7 with the proton: the
      fermion doublet (M_GUT 6-7e14 GeV, tau_p ~ 1e30-1e31 yr), the real scalar triplet (tau_p 6-11e33 yr) and the
      complex scalar triplet (Y = 1, tau_p ~ 1e30 yr) fail the proton; the Majorana 5-plet (f = 1/2, 1/4) and the real
      7-plet (f = 1/4) unify only with M_I ~ 5-6 TeV and M_GUT ~ 1e19 GeV, where the edge rule gives no m_h in 90-170
      GeV or 90.1 GeV, and fail H. RESULT: the inert scalar doublet is FORCED, the only minimal candidate that survives at
      f = 1. What it does not fix: the doublet's share of the dark matter (every f tried survives), so its mass is
      177-573 GeV at tree level for f = 1/10-1. Two fixes after registration, before any output, disclosed in their
      commits: the first full run hung (a two-loop Newton iterate at ln M_GUT ~ 1.8e7, where the RK4 needs ~1e9 steps),
      so an iterate beyond 1e40 GeV now counts as no unification and is reported (59 of 156 solves); the second stopped
      at the first 4-plet (the sim tabulates SU(2) only to n = 3), so SU(2) n-plets come from the general T, C2, with a
      check (d) added. A container restart also cost one run. Post-hoc diagnostic (not registered): every configuration
      whose two-loop solve blew up also has no one-loop solution (M_I > M_GUT, or a Newton residual of 13-19 against
      the sim's 1e-7), so the blow-ups hide no survivor.
- [x] T15h solved at two loops per potential, and Part U's neutrino row read from it (sims/so10_flavour.py; the unified,
      final and inverse builds). The leading-log model now only selects the potentials; each chain is solved at two
      loops with its spectrum's shift (3 of 384 have no consistent chain): tau_p = 1.9e33, 7.1e34, 1.6e36 yr (was 1.4e33,
      6.8e34, 1.6e36), 64 % above Super-K, M_I median 1.5e11 GeV, the Higgs bound 125.60 +/- 1.28 GeV. Per potential, T15's
      fits under its own Majorana ceiling with T15b's mixing test: 156 of 381 admit one, 22 with the proton, all at M_I =
      2.1-2.9e11 GeV, tau_p = 2.5-4.9e34 yr, lambda_SM(M_I) = -0.0023 to -0.0018 (inside the one-loop band, none strict).
      Part U: the neutrino row is traded at the vacuum's theory error (7 traded, 0 open, 3 passed), and the Higgs and
      proton rows note those potentials (tau within Hyper-K's 7.8e34). The theory script, which redoes the fits at the
      lifted M_I, gives 42; the sim keeps T15's fits, so it is the stricter count. The final sim's F1 budget follows: the
      T15h band of R is 124.69-126.38 GeV (1.23 at the farther end, was 1.30), so m_h = 125.15 +/- 2.64 GeV (was 2.67),
      +0.02 sigma. Smoke fix, disclosed: a report line spliced a string as characters.
- [x] PS+15's RGEs against PyR@TE 3 (theory/ps15_pyrate_check.py). An independent program (its own group theory)
      computes, from model files written from the sim's field lists, the one- and two-loop gauge coefficients of every
      chain (PS, PS+D, LR, LR+D, PS+15, PS+15's SM stage with the inert doublet) and the one-loop beta of the Majorana
      coupling in PS+15 and LR. Checks: b1 and b2 exactly chain_b's; f's gauge terms -45/4 g4^2 - 9/2 g_R^2; the ratio of
      its f f^dag f and Tr(f f^dag) f terms 15/2 (PS+15) and 3 (LR, the anchor fixing the normalization). One smoke run at
      one loop on PS+15 before registration, disclosed in the script. Result (6/6 checks, 25 s, PyR@TE commit 04b219c):
      every b1 and b2 of the six field lists equals chain_b's exactly (PS+15: b1 = (-7/3, 2, 26/3), b2 = ((2435/6, 105/2,
      249/2), (525/2, 73, 48), (1245/2, 48, 779/3))); f's beta in PS+15 is 30 f f* f + 4 Tr(f* f) f - (45/4 g4^2 + 9/2
      g_R^2) f and in LR 12 f f* f + 4 Tr - (9/2 g_R^2 + 9/4 g_BL^2) f: PyR@TE's f is the sim's over sqrt 2, and in the
      sim's normalization these are 15 + 2 = 17 (MAJORANA_K) and 6 + 2. Not registered but seen: the LR gauge terms equal
      the sim's lr_majorana_gauge_coeffs (4.5, 2.25). One fix after registration, disclosed: SU(2) representations are
      no longer conjugated in the generated model files (PyR@TE rejected the -2 and -3), and the index letters skip f.
- [x] PS+15 against the published analyses (theory/ps15_literature.py). Mambrini, Nagata, Olive, Quevillon and Zheng
      (arXiv:1502.06929; two-loop unification for SO(10)'s intermediate groups, their PS, PS x D, 3221, 3221 x D = the
      sim's PS, PS+D, LR, LR+D) and Altarelli and Meloni (arXiv:1305.1001; PS with the 126's (10,1,3) and (15,2,2) and a
      45's (1,1,3) at M_I, one loop: M_I = 1.3e11, M_GUT = 1.9e16 GeV). Checks: their b's are chain_b's; the sim's solver
      with their inputs and tree-level matching reproduces MNOQZ's Table 4 (0.02 in log10 at one loop, 0.06 at two) and
      AM's scales within their errors; the path from AM's M_I to PS+15's, one change at a time, ends at the sim's working
      point. One-loop reproductions of PS, PS x D and AM were seen before registration (disclosed in the script).
      Result (5/5 checks, 2 s): the published b's are chain_b's exactly; with MNOQZ's inputs the sim's solver gives their
      Table 4 to 0.008 in log10 at one loop and 0.038 at two (PS 11.136/15.922 against 11.17/15.929; their top-Yukawa
      term is the difference), and with its own inputs and constants PS at 11.167/15.923; AM's model gives M_I = 1.31e11,
      M_GUT = 1.93e16 GeV, 1/alpha_U = 36.41. PS+15 is AM's model less the (1,1,3), with the inert doublet, at two loops:
      dropping the (1,1,3) multiplies M_I by 2.5, the sim's inputs by 0.95, the doublet by 1.8, two loops by 0.09 (the
      (15,2,2)'s large b2) and the vector constants by 1.06, to 5.66e10 GeV. So a one-loop treatment of this chain
      overstates M_I tenfold. One fix after registration, disclosed: 1/alpha_Y = (5/3)/alpha_1 in converting AM's inputs
      (written (3/5)/alpha_1, which sent Newton's method astray).
- [x] One chi^2 per hypothesis (Part M2): agrees with Part U; PS+15's own tests: the Higgs bound and proton decay
      (over the potential's GUT spectrum since T15h: -0.3 and +0.3 sigma).
- [x] The PS+15 potential (T15g): the quartics are not fixed, but the vacuum needs lambda_SM(M_I) = lambda_H -
      lambda_HS^2/4 lambda_S > 0. Higgs row now a one-sided test: m_h >= 125.15 +/- 0.96 GeV (+0.05 sigma), M_t <=
      172.60 GeV (+0.09 sigma), M_15 <= 1.38 M_I. Error: a one-loop threshold (123.2 GeV) and T7's band (123.0-126.4).
- [x] The 126 share f and the inert doublet's neutral splitting: windows, not values (item A4 of the triage below, tightened by
      the quartic running).
- [x] The GUT-scale thresholds from the potential (T15h): T9-T11's couplings with the (15,2,2) tuned light (fixes the
      126's cubic); 384 viable of 300000. tau_p 1.4e33 / 6.8e34 / 1.6e36 yr (complex-10 triplets) (1/6, 1/2, 5/6), +-3.5 in ln tau (T7: +-7.3),
      62 % pass Super-K (+0.30 sigma). M_I rises (median 1.5e11 GeV): vacuum in 33 %, all of them also pass the proton;
      the Higgs bound becomes 125.60 +/- 1.29 GeV (measured -0.31 sigma). Two-loop A_L (Nihei-Arafune): 1.250.
- [x] p -> nubar K+ and nubar pi+ against p -> e+ pi0 (Part Q1b, Nath and Fileviez Perez 2007). Found on the way: Part
      Q's e+ pi0 formula lacked SO(10)'s (X', Y'); with them every SO(10) tau_p falls by a third (PS+15 5.1e35 yr).
      With symmetric Yukawas the ratios are fit-independent: 80 and 1.04, steady to 1 % over T15h's band.
- [x] The inverse framing (inverse/): the vacuum's ceiling on M_I is a floor on tau(e+ pi0): >= 2.0e35 yr at the
      central M_t (beyond Hyper-K), >= 2.9e34 at M_t - 1 sigma. Open: the floor rests on the M_t error and on how far a
      heavy mass may be tuned; a principle for either would turn it into a sharp prediction.
- [x] The inert doublet's quartics (T15i, Hambye et al. 2009): mass 573-1776 GeV over |lambda| <= 1; LZ 2024 caps
      |lambda_L| < 0.013 (573 GeV) to 0.068 (1776 GeV); charged splitting 358 MeV-10 GeV, c tau 6.3 mm at the radiative
      floor (disappearing track); Delta T <= 0.002, M_W moves <= 0.9 MeV: Part M2 unchanged.
- [x] The inert doublet's gauge one-loop scattering at lambda_L = 0 and the disappearing-track reach: done (item A1 below).
- [x] A principle that fixes the inert doublet's lambda_3, lambda_4: tested, and none of the candidates does (theory sim,
      `theory/ps15_inert_theory.py`, expected output in `results/theory/`; one-loop betas for the five quartics derived from
      the general Machacek-Vaughn formula and checked to 1e-12 against the closed forms and, for the SM, its known beta).
      P0 (bounded below and perturbative from the doublet's mass to M_I, with lambda_1 = the three-loop lambda_SM plus the
      doublet's shift): 138 of 359 grid points survive, lambda_2 in 0.05-0.2. P1 (criticality lambda_1(M_I) = 0, Part L's
      principle at PS+15's own scale): the doublet always raises lambda_1(M_I), by at least +0.00045 (the measured mass
      needs -0.00015), so criticality predicts m_h <= 125.02 GeV, 0.2 sigma below the measured 125.20 at best (9 of 138
      points within 1 sigma): allowed, a ceiling rather than a prediction. (First reported as 122.33 GeV, 3.0 sigma, and
      "excluded": the boundedness test then used the one-loop flow's own lambda_1, see Round 7.) P2 (infrared attraction from M_I to 1 TeV): the
      spreads of lambda_2, 3, 4 do not shrink (0.90, 1.00, 2.00 -> 0.86, 1.45, 1.67): nothing is forgotten. So lambda_3 and
      lambda_4 stay a computed region, not a prediction. Found on the way: the doublet lowers T15g's Higgs bound by
      at least 0.1 GeV (it raises lambda_1 along the flow), which is not yet folded into the PS+15 Higgs row (new item below).
- [x] The doublet's running folded into T15g's Higgs-mass bound (theory sim, one loop above the doublet's mass): the
      vacuum condition lambda_1(M_I) > 0 now reads m_h >= 125.02 GeV or lower over the 138 allowed points, against 125.16
      without the doublet, so the measured 125.20 passes by at least 0.2 sigma instead of +0.05 (first reported as 122.33
      GeV and 3.0 sigma, from the one-loop boundedness test; see Round 7). Not yet carried into
      Part M2's PS+15 row or the unified sim (those still print the doublet-free bound; one-loop doublet effect only).
- [x] A principle that fixes PS+15's quartics (lambda_H, lambda_S, lambda_HS; T15g): the full quartic running above M_I is
      built and tested; no principle fixes them, but the region is far smaller than assumed. Theory sim part 2
      (`theory/ps15_quartics_theory.py`, `results/theory/ps15_quartics_theory.txt`; jax): the bidoublet (1,2,2) and the
      126's triplet (10bar,1,3), 64 real fields, 21 gauge generators, seven quartics (the bidoublet's, one portal, and the
      five of Delta: Sym^2(10 x 3) holds exactly five SU(4) x SU(2)_R irreps, and the pairing pool's rank is five). The
      engine is the general Machacek-Vaughn formula applied to the potential itself, checked against the Standard Model's
      beta_lambda (9e-16), the inert doublet's tensor derivation, the SU(2)_L group factor 9/8 and the representation (hypercharge
      annihilates the neutral component); the seven-invariant set is closed under the flow to 1e-14.
      Results (one loop, gauge couplings from the unified sim's alpha_GUT, f = 0, the 15 and inert doublet left out):
      (Q0) perturbativity and boundedness from M_I to M_GUT allow |lambda_i| <~ 0.1: of starts bounded below at M_I, all
      survive at w = 0.05, 239 of 241 at 0.1, 153 of 268 at 0.2, 19 of 259 at w = 0.5 and 0 of 258 at w = 1.0. The box
      |lambda| <= 1 that T9-T15 assume for the 210's couplings is five to ten times too large for the sector above M_I
      (the 126's triplet has 60 real components). (Q1) all quartics zero at M_GUT: the flow runs away at 3.50e+12 GeV, above
      M_I: excluded. (Q2) all quartics zero at M_I (criticality for the whole sector): bounded below at M_GUT, but the
      inert doublet already excludes criticality (part 1). (Q3) attraction: the M_GUT values of the Delta quartics D2-D5 are
      pinned to 0.05-0.15 whatever the M_I values (the flow up contracts); a downward flow from a small UV box never lands
      in the allowed region (0 of 591), so the UV boundary values are fixed, not the IR ones. lambda_SM(M_I) over the
      allowed region (w = 0.1): 1/6, 1/2, 5/6 quantiles +0.0084, +0.042, +0.079; 87 % of it clears the bound 0.00045 that the
      inert doublet puts on it. Conclusion: the vacuum's one condition is met by most of the allowed region, nothing fixes a
      point in it, and the principle that would is a statement about the UV boundary at M_GUT (D2-D5 narrow), to be tested
      against SO(10)'s relations among the 126's quartics, which the repository does not have.

## Round 6: does every stage lock into the next? (a consistency audit)
The algorithm runs in one pass, but a pass is only meaningful if every stage reads the same physics as the stages it
takes from. This round checks the handoffs, not the physics inside each Part.
1. [x] Field content on every stage. The SO(10) stages (T, V, X, Y, AA), 3-3-1's (D, E) and Part W now carry their `uv`
   tag, and the lineage lists every result handed between stages that assume different field contents, each with
   its reason (`CROSS_EDGES`); an edge without one is reported as an open finding and fails a test.
2. [x] Scorecard labels follow their own definitions. Unification with three unknowns for three couplings is a trade;
   lambda(M_I) = 0, which Part T6 shows the theory does not impose, makes the Higgs row open; a seesaw with a free
   Dirac Yukawa and a vacuum a threshold of unknown size can stabilize are trades. Each chain now passes exactly one
   real test, proton decay (or fails it).
3. [x] Ties are carried, not broken. The closest chains are those with the fewest fails; PS and LR tie (one fail each),
   and counting trades or opens ordered them differently under each relabelling, so Parts X and Z now run for every
   tied chain (the ledger shows LR, with the rows that differ for PS).
4. [x] One B - L ceiling. Leptogenesis (Part U), the threshold flips (T7) and Y4's perturbative bound now all use
   M_N <= 2 sqrt(4 pi) M_I/g_R; the scorecard had used M_1 <= M_I while Y4's fits put M_1 above M_I.
5. [x] Nothing credited from outside the closest hypothesis. The ledger's family number (3-3-1 only) is open and the
   CKM (a Hermitian texture that neither 3-3-1 nor SO(10) produces) is input; the SO(10) sim's ledger agrees with its
   own Part D. Part W states that it uses Part L's Higgs mass (the SM-to-M_P hypothesis's M_W) and that the PDG
   average is also Part L's matching input; stale audit findings are resolved.
Still open, in order:
6. [x] 3-3-1 as a complete hypothesis (closed negative in item A7 below: no parameter-free completion): its own running from the 3-3-1 scale (matching 1/alpha_Y = 1/alpha_X + beta^2/alpha_L
   for the hypercharge, the Landau-pole limit for each beta), its proton, neutrino and dark sectors, and a scorecard
   column; or a stage that embeds it in a unified group. Until then its family number is not credited.
7. [x] (Superseded: the SO(10) sim's Part V2, see item A6 below.) f_a from a PQ-charged potential instead of f_a = M_I, so the axion (Part V) and the neutrinos (Part Y4) read
   one B - L / PQ scale; at Y4's v_R (~1e13 GeV) the same identification overcloses post-inflation.
8. [x] Fold the scorecard's conditions into Part M's chi^2 machinery (with theory errors), so the two judges agree:
   Part M with theory errors lets SM criticality survive (2.95 sigma), Part U fails it (3.3 sigma, input errors).
   Part M2 (in so10_flavour): one chi^2 per hypothesis from Part U's labels. Tests carry
   Part M's pulls (inputs, inputs + theory); trades are absorbed (a datum and an unknown); Part M's MSSM block enters
   with its best chi^2 over three unknowns; proton decay where it passes is a one-sided limit with T7's threshold band
   as +-1 sigma in ln tau; fails with no error model are hard fails, kept apart; M_W and sin^2 theta_eff are shared
   tests, at the measured m_h except for the SM to M_P. Result: the two judges agree on every hypothesis; only PS+15
   survives (chi^2 1.0, 4 dof, 0.1 sigma; the SM to M_P also fails the baryon asymmetry, so its Higgs row no longer
   decides it). Its own tests (since T15h, over the potential's GUT spectrum): the Higgs bound -0.3 sigma, proton decay +0.3 sigma.
   The inert doublet's oblique correction: computed in T15i, below M_W's error. The neutrino fits with the (15,2,2)
   split: in the open list below.
9. [x] Part Y's neutrino fits at the LR+D chain's own scales, and the SO(10) sim's family bound with "no Landau pole
   below M_P" in place of asymptotic freedom (done: items A2 and A3 below).

## Round 7: resistance put to work (December 2026)

- [x] R as its own sim (resistance/resistance_principle.py): PS+15 with its doublet passes R and every other condition
      (first reported as "no hypothesis passes": R2's boundedness test used the one-loop lambda_1; see below).
- [x] R applied to split SUSY (theory/split_susy_resistance.py): tan beta = 1, M_S where lambda = 0, the light
      Higgsinos' and wino's one-loop terms derived from the general formulas (tools/review_split_susy_betas.py).
      Gluino 2.46 +- 0.64 TeV with the colour-triplet Higgs at M_GUT (first quoted as +- 0.42: alpha_s
      had been shifted in lambda's running but not in unification; the split sim caught it); with the triplet and the wino free, a band
      from 2.46 to 189.5 TeV (proton and LHC); fixed: Higgsino dark matter at 1183 GeV, M_S 2.8e7-1.5e8 GeV.
- [x] The counting engine (theory/counting_engine.py): every set of up to three light multiplets from 13, conditions
      against unknowns; without SUSY none of 61 solved sets survives, with SUSY and R one of 12 (the split spectrum).
- [x] The split sim (split/split_susy_resistance.py): the same calculation as a standalone sim built from the SO(10)
      sim's routines (Part T17 now runs the light states with lambda and checks R's gluino); the theory script stays
      as an independent implementation, and both betas are checked against the general formulas.
- [x] One singlet, one scale (theory/ps15_singlet.py): the PQ singlet's vev set to v_R (rho = v_sigma/v_R = 1,
      scanned 1/10 to 10), the SMASH-like reading of the 1e10-1e11 GeV cluster. At rho = 1 the axion is 147 (sigma 10 10)
      or 293 (sigma^2 10 10) micro-eV, 15 or 7 % of the dark matter, the inert doublet the rest; but Part AA's
      H_I/2 pi = 2.6e12 GeV restores PQ during inflation for every rho, so N_DW = 3 or 6 walls form. Heavy PQ quarks
      (Pati-Salam 4, 6, 10, 15, up to three) give N_DW = 1 in 26 sets; at M_I or 4 M_I none unifies at two loops
      (0 of 52, misses 2.55-3.41 in 1/alpha). Moving them up does not help: 17 of 20 contents lose unification as
      soon as they are below M_GUT, and the other 3 need M_Q >= 2.3e15 GeV, a singlet 4e4 times v_R that overcloses
      (rho_max <= 8.8). Verdict: H1 fails inside PS+15 unless the walls are removed some other way (a bias term,
      which is a new unknown) or by r < 9e-6, which Part AA's plateau (r = 0.003-0.0042) excludes.
- [x] A boundary principle for M_I (theory/ps15_mi_boundary.py): unification spends its three conditions on M_I,
      M_GUT, alpha_GUT (thresholds move M_I over 1.7e9-1.3e12 GeV), so a principle fixing M_I would be a fourth. The
      doublet's points are tested for boundedness on lambda_1 = lambda_SM (three loops) + the doublet's shift. B1, the
      vacuum edge M_I = mu_c: it exists for doublets with small portal couplings (94 of 693 points, the earliest at
      8.4e10 GeV, 59 inside the thresholds' band), so B1 trades M_I for the doublet's quartics and only bounds it from
      below (M_I >= 8.4e10 GeV against unification's 5.66e10). B2, lambda_H(M_I) = 0: with a bounded potential below
      M_I it is B1's edge at tree level. B3, g_L = g_R at M_I: misses by 15.7 in 1/alpha (that is PS+D, excluded by
      proton decay). None fixes M_I. (A first version tested boundedness on the one-loop lambda_1 and found no edge;
      see the next items.)
- [x] B1/B2 with the doublet at two loops (theory/ps15_idm_two_loop.py): the doublet's two-loop betas are derived
      from the general two-loop formulas (theory/general_rge.py: Poole-Thomsen 2019 in PyR@TE 3's term layout, applied
      to the field content in theory/sm_models.py) and fitted to exact rationals; checks: O(N) at two loops, the SM's
      two-loop beta_lambda and beta_yt equal the repository's quoted coefficients term by term, the doublet's one-loop
      betas equal theory/inert_running.py's, closure and H <-> Phi symmetry. The two-loop terms move the smallest
      lambda_1(M_I) by -0.00003 and leave the earliest edge at 8.4e10 GeV: criticality at M_I predicts
      m_h <= 125.04 GeV (0.17 sigma below the measured 125.20).
- [x] Found by the two items above, and fixed: theory/ps15_inert_theory.py (P0, P1) and the resistance sim (R2) tested
      the doublet's boundedness on their flow's own lambda_1, whose SM part runs at one loop from the doublet's mass and
      reaches M_I at -0.00928 (the three-loop lambda_SM is +0.00015). The test therefore kept only doublets that lift
      lambda_1 by more than 0.00928, and that cut was their "smallest shift" (+0.0094); on its finer grid
      theory/ps15_mi_boundary.py finds the accurate smallest shift +0.0004 and m_h <= 125.03 GeV (0.18 sigma). Both now test lambda_1 = the
      three-loop lambda_SM (tabulated along the path) plus the doublet's shift. The inert theory sim: 138 points (was 114),
      smallest shift +0.00045, criticality m_h <= 125.02 GeV (0.2 sigma; was 122.33, 3.0 sigma), and T15g's doublet bound
      with it; the old test's numbers are kept in its report. R2: 473 points (was 447), smallest shift +0.0005, ceiling
      125.01 GeV, the measured mass +0.2 sigma above (was 122.21, 3.6 sigma), so PS+15 passes R. The quartics sim reads the
      doublet's smallest shift from the inert theory sim's output instead of quoting 0.0094.
- [x] R with a top-mass interpretation error (theory/resistance_mt_interpretation.py): the resistance sim rerun with
      M_t's error widened by 0, 0.5 and 1 GeV (the generator mass against the pole mass). PS+15 stays the only survivor
      each time; the one verdict that moves is SM-to-M_P (from passing only with theory errors to passing outright).
- [x] The top pole mass from R (theory/ps15_top_mass.py): with AA3's gauge-only doublet R at M_I has no free number
      left, and at the measured m_h it gives M_t = 172.67 +/- 0.36 (inputs) +/- 0.22 (theory) GeV; the direct
      measurement 172.57 +/- 0.29 is 0.2 sigma away. The GUT thresholds move it over 172.0-172.9 GeV: the largest error.
- [x] The thresholds selected by R and M_t (theory/ps15_threshold_selection.py): R puts M_I at 9.1e10 GeV, but its
      M_t flattens above ~1e11 GeV, so today's error keeps 366 of 384 potentials (proton band 5 % narrower). Projection:
      a 0.1 GeV total error on M_t - M_t,R would keep M_I in 4e10-2e11 GeV and the proton at 6e34-4e35 yr (73 % narrower,
      all above Super-K): the top mass, alpha_s and the theory errors are the levers on PS+15's proton prediction.
- [x] The predictions ledger (theory/ps15_ledger.py): every not-yet-measured number of PS+15, read from the expected
      outputs, with its spread and the experiment that tests it.
- [x] The multiple-point principle at M_I (theory/ps15_mpp.py): lambda_1(M_I) = 0 and beta_lambda_1(M_I) = 0 together.
      The doublet's quartics must cancel the SM's top-loop fall, which needs lambda_3, lambda_4 ~ 0.3-0.4 (dark matter at
      790-900 GeV); quartics that large lift lambda_1(M_I) by ~0.03, so R then needs M_t >= 177.43 GeV: 16.8 sigma above
      the measured top mass, 4.3 sigma with every error and a generous 1 GeV interpretation error. Excluded for PS+15.
- [x] The GUT spectrum with the Pati-Salam vacuum as the global minimum (theory/ps15_vacuum_spectrum.py): T15h kept
      local minima; the 210's three Standard-Model singlets (the Pati-Salam one, the (15,1,1) and the (15,1,3)) span
      every vacuum that leaves the SM unbroken, and in 108 of T15h's 384 potentials one of them lies deeper. Over the
      276 that remain the proton band (1/6-5/6) is 3.2e33-7.4e35 yr (median 7.5e34; ln tau 23 % narrower), M_I
      3.9e10-8.2e11 GeV, and R's top mass 172.10-172.77 GeV (was 172.01-172.95).
- [x] The 210 up to the Planck mass (theory/ps15_planck_running.py, with theory/so10_210_betas.py): the 210's one-loop
      quartic betas from the general formula (checked on the SM Higgs; index 56, Casimir 12, the O(210) limit
      1744 l1^2), the SO(10) coupling above M_GUT at b = -10/3. None of T15h's 384 potentials stays perturbative to
      M_P: each leaves the box within a fraction of an e-fold above M_GUT. With the box at M_P instead, 6320 of the
      300000 draws stay perturbative down to M_GUT, and none gives the Pati-Salam vacuum (lambda_3 runs positive and the
      (15,1,1) and (10,2,2) go tachyonic). Planck-consistent Pati-Salam potentials exist only at small quartics
      (|lambda| <~ 0.1 at M_GUT, a thin tail beyond); over T15h's prior restricted to them the proton band has an
      effective sample size of 5-8, set by the prior's edge: not a prediction.
- [x] The 210's masses at one loop (theory/ps15_one_loop_masses.py, with theory/so10_210_one_loop.py): Coleman-Weinberg
      in Landau gauge at mu = M_V, the Goldstone bubble at the multiplet's own momentum. The gauge loops lift every
      multiplet by 0.002-0.006 v^2 whatever the quartics. T15h's band barely moves: 356 of 384 points stay viable,
      the proton median 6.8e34 yr at tree and at one loop, the 1/6-5/6 range 1.5e33-1.0e36 yr. Of the 6320 box-at-M_P draws, the
      ones with no tachyonic (15,1,1), (10,2,2) or (1,1,1) go from 87 to 97 at one loop; the typical shortfall
      (0.56 v^2 median) is far beyond the gauge lift. Over the
      Planck-consistent prior, 9 of 70000 tested pairs are viable at one loop (3 at tree), n_eff 1.1: a Planck-safe
      210 with T15h's spectrum is a fine-tuned corner, and its proton band is not a prediction.
- [x] The 126's and the 10's couplings to the 210 (theory/ps15_portal_loops.py, with theory/so10_portal_one_loop.py):
      the 126 and the complex 10 as one 136 x 136 field-dependent mass matrix (T15h's couplings plus the two universal
      ones; T15h's F is the 126's universal coupling, F = n/10 on self-dual forms, and moves only the radial (1,1,1)), its loops in the 210's one-loop masses and its exact part of the 210's betas. The portal loops
      lower the 210's masses (median -0.03 to -0.06 v^2, up to 4x the 210 + gauge part): 284 of T15h's 384 points stay
      viable, proton median 7.8e34 yr (1/6-5/6 1.5e33-8.9e35; with the complex-10 triplets). The portals' beta terms are Tr M^2 >= 0 and do not
      let any T15h point reach M_P. With T15h's order-one portals, none of the Planck-consistent 210 quartics gives
      the Pati-Salam vacuum (9 without the portal loops); the portals there are not themselves Planck-checked.
- [x] The whole 210 + 126 + 10 potential up to the Planck mass (theory/ps15_full_planck.py, with
      theory/so10_full_potential.py and theory/so10_full_beta.py): 29 real quartics under SO(10) and PQ (the one
      parity-odd invariant included), their exact one-loop betas (6/6 checks, closure 2e-14). No potential stays
      perturbative at every scale (the 29 fixed-ratio equations c = x g^2 have no real root); the gauge loops drive
      the quartics negative below M_P, so drawing at M_P finds nothing, and drawing at M_GUT and running up, only
      |c| <~ 0.005 at M_GUT reaches M_P (all at 5e-4, 51 % at 2e-3, none at 7e-3). There the Pati-Salam vacuum needs
      cubics far below T15h's box (|eta/v| median 5e-5): 15 of 1230 tested pairs are viable at one loop (3 at tree),
      M_I 1.7e12-3.9e13 GeV (median 9.8e12) and tau_p 2.1e31-8.2e33 yr (median 2.5e32), none above Super-K.
      The Yukawas are in the running (theory/so10_yukawa.py, third generation; the SM's Yukawa betas reproduced
      exactly): the 10's top Yukawa (0.35 at M_GUT) and the 126's Majorana Yukawa (0.5, assumed) stay perturbative to
      M_P only for y10 <= 1.01, f <= 0.75, and their fermion box lowers only the 10's and the 126's own quartics, so
      they do not widen the window; past y10 ~ 0.5 they leave the 10's direction unbounded and shrink it.
      Assumed: one-loop running, no threshold below M_P, boundedness on a finite set of directions. This sample (cubics
      log-uniform over five decades) finds no point above Super-K; the dense sample of the window's edge below does.
- [x] The Planck-consistent corner (theory/ps15_planck_corner.py): ln tau = ln tau_0 + sum r_h ln(M_h/M_V) with the
      (15,3,1) and the 126's (10,3,1) lengthening the proton when heavy (r = +3.6, +4.5) and the (15,1,3) when light
      (r = -2.4); Planck consistency puts every heavy state near 0.1-0.2 M_V, so tau_p drops about e^-6 below tau_0
      unless the 210's cubic eta splits the left and right adjoints. Sampling the window's edge densely (shells
      1e-3 to 4e-3, about 100 Planck-consistent quartic sets each, 40 cubic draws per set and prior): with the cubics
      in the quartics' shell (T9's box treats |lambda| and |eta/v| alike), 62 of 1124 viable points (12 quartic sets)
      outlive Super-K: none at |c| <= 1e-3, 12 % at 2e-3, 77 % at 4e-3; all with eta > 0 (about 0.7 of the shell), a
      heavy (15,3,1) and a light (15,1,3). There tau_p 2.95e34 / 5.65e34 / 1.39e35 yr (1/6, 1/2, 5/6), M_I 2.50e11-6.08e11
      GeV, R's M_t 172.15-172.33 GeV (measured 172.57 +- 0.29; R and the measured M_t put M_I at 9.1e10, 2 sigma
      3.8e9-4.9e13). The log prior finds the same corner (6 of 148). Robust: all 13 corner sets reach M_P at half the
      step, 12 stay bounded on 3000 fresh directions. So at one loop a Planck-consistent PS+15 is not excluded; it
      predicts a proton Hyper-Kamiokande reaches (7.8e34 in 10 years) and an M_I that FCC-ee's top mass tests (0.1 GeV
      puts it at 4.1e10-2.1e11). Assumed as above, and the cubic prior. Two loops undo the selection (next item).
- [x] The whole potential at two loops (theory/two_loop_contracted.py, theory/so10_full_beta2.py,
      theory/ps15_planck_two_loop.py): theory/general_rge.py's two-loop gauge and gauge-scalar terms contracted with
      a field point (no 482^4 tensor; term by term against the full tensors on an SU(2) model to 8e-16; the SM's
      two-loop gauge coefficients), projected onto the 29 invariants (6/6 checks, closure 3e-14). SO(10)'s b2 =
      +3011 against b1 = -10/3, so g grows to 0.660 at M_P (0.583 at one loop). At one loop the quartics' pole,
      driven by the gauge terms whatever the quartics at M_GUT, sits just above M_P (|c| passes 0.3 at 8.4e18 GeV);
      at two loops |c| passes 1 at 2.1e18 GeV, about M_P / 6, for every draw, mostly through the g^2 c^2 terms
      (4.0e18 without them). None of the corner script's 4122 bounded draws reaches M_P at two loops (457 at one
      loop), so none is tested for the vacuum. No PS+15 GUT-scalar potential stays perturbative to M_P beyond one
      loop: reaching M_P cannot select the quartics, and the corner's proton band rests on a pole placed within a
      few per cent of ln M_P that the two-loop terms move by O(1). Left out: the two-loop Yukawa terms and two-loop
      matching at M_GUT (the lambda^3 terms are the item after next).
- [x] What sets the strong-coupling scale, and the reduced Planck mass as cutoff (theory/ps15_strong_scale.py,
      theory/ps15_reduced_planck.py): from c = 0 at M_GUT the quartics pass |c| = 1 at 1.3e19 GeV at one loop and
      2.3e18 GeV at two, the pole itself at 1.6e19 and 2.6e18; the Yukawas at the top's value, the scalar 16 and the
      step move it by under 10 % (only Yukawas at their own Planck bounds drag it to 2e17), so the loop order is what
      moves it, through the quartics' g^4 c and g^2 c^2 terms and the coupling's b2 together. With the cutoff at the
      reduced Planck mass M_P / sqrt(8 pi) = 2.44e18 GeV instead of M_P, one loop finds the corner again: 23 of 278
      viable points above Super-K, tau_p 3.42e34 / 8.75e34 / 3.29e35 yr, M_I 1.37e11-5.24e11 GeV, R's M_t
      172.17-172.47 GeV, close to the M_P cutoff's band. At two loops 4 of the 214 bounded draws at |c| <= 2e-3 reach
      the cutoff and none at larger |c|, and none of the 4 gives the vacuum: the pole of every bounded potential sits
      at the reduced Planck mass. So the corner does not depend on which Planck mass is the cutoff, but it does depend
      on the loop order. The GUT scalars turn strong at the gravity scale itself (between M_P,red and M_P, by loop
      order), and perturbation theory cannot say whether they stay weak up to it. Planck consistency does not
      select the quartics, and the proton prediction stays T15h's band (median 6.8e34 yr, 1/6-5/6 1.4e33-1.6e36).
- [x] The lambda^3 terms of the whole potential (theory/ps15_lambda3.py): the pure-scalar two-loop terms (general_rge's
      terms 16-18; 1/3, -6, 0), whose exact contraction costs about 1400 Hessians of the 482-field potential per field
      point. Each index sum is an average over random sign vectors (Hutchinson's trace estimator, exact in the mean),
      with lambda(a, b, c, .) exact from four gradients; on the SU(2) check model it reproduces the full tensors
      within 1.4 sigma. Along the two-loop trajectory from c = 0, on 40 field points per reference, lambda^3 against
      the whole one-loop beta is 0.00177 at max |c| = 0.1, 0.0485 at 0.3 and 0.129 at 1 (the projection on the 29
      invariants closes, chi^2 9.9-13.3 for 11 dof), and it equals the one-loop beta only at max |c| = 2.44, reached
      at 2.53e18 GeV. With it the quartics pass |c| = 1 at 2.19e18 GeV (1 sigma of the estimate 1.46e18-2.29e18;
      2.35e18 without) and the pole stays at 2.64e18 GeV: lambda^3 refines where the GUT scalars turn strong, by under
      a factor 2, not whether, and they still turn strong at the reduced Planck mass.
- [x] T15h's colour triplets with the complex 10 (sims/so10_flavour.py, built into the unified and inverse sims):
      the 10's (6,1,1) and the 126's mix through H S phi into two complex 6's at the mixed eigenvalues (was three
      real 6's). T15h's band: tau_p 1.4e33, 6.8e34, 1.6e36 yr (1/6, 1/2, 5/6), 62 % above Super-K. production_v2_2.py
      (certified) keeps the old count.
- [x] A principle for the wino mass (theory/split_gaugino_unification.py): one gaugino mass at M_GUT, as one gauge
      coupling (a supersymmetry-breaking spurion that is an SU(5) singlet; split SUSY's R-symmetry keeps the A-terms of
      the gauginos' size). No new number: the MSSM's two-loop gaugino-mass running down to M_S, the split running of a
      fermion's mass below it (18 g3^2, 12 g2^2), the one-loop matching at M_S (the scalars' loops and the DR-bar to
      MS-bar shift, C2 - S/2: 0 for the gluino, -1.25 alpha_2/4pi for the wino; the Higgsino-Higgs loop with exact B0
      at the pole momentum, -0.7 % of the wino, which is Gherghetta-Giudice-Wells' form at zero momentum) and the
      one-loop pole masses give M_g / M_W at the two masses, which falls from 3.34 to 1.83 along T17's curve while the curve's own ratio rises from 2.08 to 3.91. They cross once:
      wino 8.37e3 GeV (7.42e3-9.46e3), gluino 2.09e4 GeV (1.83e4-2.4e4), bino 4.18e3 GeV, M_S 7.48e7 GeV, M_GUT
      1.07e16 GeV, tau_p(e+ pi0) 2.48e35 yr (2.18e35-2.81e35); the error is the principle's own (the gaugino Yukawas,
      the top term with |A_t| <= m_1/2, and the one-loop matching at M_GUT bounded: the heavy fields' B-terms break
      the gauginos' R-symmetry, so |B| <= m_1/2, 0.016 in ln of the ratio), M_t and alpha_s not propagated (they move T17's central gluino by 26 %). The
      Higgsino stays the lightest state, now mixed with gauginos a few TeV away: at tan beta = 1 its Higgs exchange
      is maximal for mu of the gauginos' sign (sigma_SI 9.12e-47 cm^2, 2.6 times LZ 2024's limit: excluded) and
      vanishes for the opposite sign (tree-level blind spot; neutral splittings 1.0-1.5 GeV, so no inelastic Z
      exchange). So the principle also fixes sign(mu M_1/2) < 0. Anomaly mediation (no singlet) gives M_g / M_W of
      5.42-9.81 on the curve and never meets it where the proton is allowed. Tests: a gluino near 20 TeV, beyond the
      LHC; a proton beyond Hyper-K's ten-year reach; dark matter in the blind spot. Left open: the colour-triplet
      Higgs mass (M_HC = M_GUT assumed, as in T17; see the hypothesis H_T below).
- [x] The colour-triplet Higgs mass, a hypothesis for closure (theory/split_triplet_hypothesis.py). H_T: the
      doublet-triplet splitting comes from boundary conditions (an orbifold GUT), so the triplets sit with the heavy
      vectors, M_HC = M_GUT (k = 1), and no dimension-five operator arises. H_T is assumed, not derived; what rides on
      it is computed. Under one gaugino mass at M_GUT, k is the largest lever on the prediction: M_W as k^2.79. At
      k = 1/3 the gap stays positive along T17's whole curve (the crossing would need a wino below the Higgsino); at
      k = 3 the curves cross at wino 1.79e5 GeV and tau_p 1.36e34 yr, below Super-K. So the bounds the hypothesis
      already carries confine the triplet to 0.47 <= M_HC / M_GUT <= 2.42 (the ends interpolated in ln k, estimates),
      and H_T's k = 1 lies inside it.

## Round 8: the vacuum's resistance, measured (December 2026)

- [x] Part H8 (production_v2_2.py): each coupling as the vacuum's impedance over the quantum of resistance, the
      Energy Resistance Principle of STUR v7 rebuilt from INPUTS: alpha = Z_0/(2 R_K) (an identity since the 2019 SI),
      alpha_G(m) = Z_G m^2/(2h) = (m/M_P)^2, equal to 1 at the Planck mass; the horizon's surface resistance is Z_0.
- [x] Part H9: Sakharov's induced gravity. The SM's one-loop count is N_eff = 4 + 45 - 48 = 1, so the measured G needs
      a cutoff of 6.1 M_P: G is traded for the cutoff, not derived, and the same loops give a vacuum energy 1e125 too
      large.
- [x] Part L2: the tunnelling rate of the electroweak vacuum (Fubini bounce at lambda(1/R), gravity's correction).
      Action 2738, lifetime 1e250 years (1e200 to 1e324 over M_t +- 1 sigma), probability of a bubble in our past light
      cone 1e-958. The Higgs resists tunnelling overwhelmingly, but the vacuum is metastable, not absolutely stable as
      STUR v7 stated.
- [x] The edge principle (theory/edge_principle.py, registered at 79fd684 before computing;
      results/theory/edge_principle.txt). Stability edge M_t = 171.02 GeV, instability edge 178.31 GeV; the measured
      top sits 21% into the metastable band. E (on the stability edge) is excluded at 3.03 sigma, D (the dominant,
      longest-lived vacuum, M_t below the edge) at the same 3.03 sigma, I (on the instability edge) at 10.9 sigma.
      Landing this close to the stability edge with no principle: 0.017 (uniform M_t) or 0.003 (log-uniform). So
      nature sits near the edge but measurably past it: neither "exactly on the edge" nor "deep inside" holds, and the
      closeness is a coincidence at the 1-in-60 to 1-in-300 level. Open: a soft-edge principle that predicts the
      offset would be a new hypothesis, to be registered before it is computed.
- [x] The soft edge (theory/soft_edge.py, registered at 4f3515d; results/theory/soft_edge.txt): lambda_SM = 0 at
      PS+15's first threshold M_I = 5.66e10 GeV (from unification alone) predicts M_t = 172.59 +- 0.49 GeV against the
      measured 172.57 (-0.05 sigma), i.e. an offset of +1.57 GeV past the Planck-scale edge against the measured
      +1.55. Over M_I's threshold band the prediction spans 171.90-173.86 GeV (a top with no principle lands there with
      probability 0.011). Survives. The point agreement is far inside its error, so the fair measure is the band;
      with PS+15's dark-matter doublet the prediction becomes a floor. Same content as the resistance sim's R1 for
      PS+15, now in the top-mass direction and with the thresholds.
- [x] A second edge test: the split-SUSY gluino (theory/edge_gluino.py, registered at ff7b989;
      results/theory/edge_gluino.txt). G1: with tan beta free, unification alone gives M_g = 2.46, 2.01, 1.58, 1.22 TeV
      at tan beta = 1, 1.5, 2, 3 (no solution above 1.1 TeV from tan beta = 5): a spread of 1.24 TeV, twice the edge
      row's error, so the 2.46 TeV gluino is the edge's prediction and not unification's. G2: the edge's own
      observable is the lifetime: M_S = 4.5e7 GeV gives c tau = 19-168 m (N = 1/3-3 in Gambino-Giudice-Slavich eq. 63),
      a detector-stable R-hadron, as registered; without the edge the gluino decays displaced (tan beta = 1.5) or
      promptly (2, 3). G3: 2.46 +- 0.64 TeV sits +0.41 sigma above the 2.2 TeV R-hadron limit (probability 0.34 of
      lying below it): allowed. G4: M_t moves it by +-0.07 TeV, 11% of its error: independent of the top mass. 5/5
      checks. Not registered, noted: the no-edge rows are prompt or displaced gluinos at 1.2-2.0 TeV, a range the LHC's
      prompt searches already press on, so the data lean toward tan beta near 1. Conditional throughout on the
      spectrum (wino at the Higgsino mass, colour-triplet Higgs at M_GUT), which can lift the gluino to 190 TeV.
- [x] The double edge (theory/double_edge.py, registered at 69a8d13; results/theory/double_edge.txt): lambda = 0 AND
      beta_lambda = 0 at PS+15's M_I, so neither the Higgs nor the top mass is an input. Excluded by its registered
      rule: on the lambda(M_I) = 0 curve beta_lambda keeps one sign for M_t = 150-200 GeV, which contains the measured
      top. Located after the run (not registered, and after fixing a solver bug the widened search exposed): the double
      edge sits at m_h = 84.8 GeV, M_t = 150.0 GeV (73-94 and 143-155 over M_I's thresholds); at M_P the same code gives
      131.7 and 174.2 (Part L: 174.3). So the edge fixes one number, not two: a principle that calculates the Higgs
      sector needs something besides the edge.
- [x] Gravity's resistance fixes the top (theory/gravity_top.py, registered at 88672e2; results/theory/gravity_top.txt).
      Asymptotically safe gravity above M_P (one loop, f_g from the hypercharge fixed point, f_y from m_b, top and
      bottom Yukawas at interacting fixed points as in Eichhorn-Held 1803.04027) plus the edge at M_P
      (Shaposhnikov-Wetterich). Inputs: gauge couplings and m_b only. Predicts M_t = 182.3 GeV and m_h = 148.2 GeV:
      excluded at 7.6 and 9.6 sigma. The fixed-point relation y_t^2 - y_b^2 = g'^2/3 is not reached at M_P (0.189
      against 0.076): the strong coupling is still large there, and the tiny measured bottom Yukawa forces f_y to the
      edge of the bottom's fixed point. Eichhorn-Held's 171 GeV used a different branch (bottom asymptotically free,
      f_y a free parameter), which predicts nothing without computing f_y. A first-principles f_y from the gravity
      side is what this route needs.
- [x] What gravity needs (theory/gravity_needs.py, registered at 673ac2d; results/theory/gravity_needs.txt). The
      published branch (bottom asymptotically free, f_y free) run backwards. Q1: the measured top needs f_y =
      -0.000466 +- 0.000014, negative (gravity screening the Yukawas). Q2: at that f_y the bottom Yukawa's zero is
      IR-attractive (c_b = +3.9e-4): the bottom would be massless. Q3: with lambda irrelevant (f_lambda > 0, the
      Shaposhnikov-Wetterich case) lambda(M_P) stays near 0 (Part L's 128.3 GeV); the measured -0.0098 needs lambda
      relevant, so gravity predicts no Higgs mass. Q3's registered formula had the wrong sign for its own rule and was
      fixed after the first run (disclosed; Q1 and Q2 unaffected). One loop above M_P. With gravity_top.py: at one
      loop, Standard Model + asymptotically safe gravity cannot give the measured top, bottom and Higgs together on
      either branch; Q3's tension is Part L's (2.95 sigma with theory errors), Q1-Q2's is sharp.
      Correction (found building asg_gravity.py): Q1-Q2 hold for hypercharge at its own gravity fixed point. In
      Eichhorn-Held's setting every gauge coupling is asymptotically free, and there a negative push on the Yukawas
      allows both top and bottom; the "neither branch" statement is limited to the hypercharge-fixed-point setup. The
      computed fixed points below settle the question without that assumption.
- [x] Asymptotically safe gravity, built (theory/asg_gravity.py; results/theory/asg_gravity.txt): Dona-Eichhorn-Percacci's
      Einstein-Hilbert system with graviton, ghost and matter anomalous dimensions (type II cutoff, one loop and full),
      reproducing their Tables I and III and critical exponents (9/9 checks), plus Eichhorn-Held's gravitational pushes
      on gauge, Yukawa and quartic couplings. f_y changes sign at Lambda* = -3.279 (Eichhorn-Held: about -3.3).
- [x] The top and Higgs from gravity's computed fixed point (theory/asg_prediction.py, registered at ec2d733;
      results/theory/asg_prediction.txt). No gravitational strength is free. Type II (computed, Lambda* = -2.40, -2.35):
      G f_y > 0, the top is driven massless. Type Ia (quoted, Lambda* = -3.59, -3.50): M_t = 132.1 and 119.5 GeV
      (pulls 19 and 26 sigma), and the Higgs would sit below 40 GeV. 0 of 4 fixed points survive: in the
      Einstein-Hilbert truncation with Standard Model matter, asymptotically safe gravity does not give the top. A first
      run misread the Higgs bracket failure as a missing fixed point; fixed and disclosed (verdicts unchanged).
- [x] The repo's particle contents in the gravity solver (theory/asg_content.py, registered at 0517419;
      results/theory/asg_content.txt). Fixed point tracked from the SM's (type II, 1L and full) plus a multi-start
      search. SM, SM + 3 nu_R, SM + inert doublet: fixed points exist but G f_y > 0 (quarks massless); the right-handed
      neutrinos come closest (Lambda* = -3.20 vs the -3.28 needed). MSSM/split SUSY and SUSY SU(5): no fixed point in
      1L, and in full only one near Lambda = 1/2 with G f_y >> 0. Minimal SU(5): quarks impossible. SO(10) PS+15 (514
      real scalars): no fixed point in either scheme, the track is lost 4% of the way from the SM. No content in the
      repo gives the top. A post-run diagnostic (disclosed) found that a few more Dirac fermions push Lambda* past the
      sign change, which led to the registered test below.
- [x] Gravity fixes the top with a few more fermions: then the Higgs? (theory/asg_fermions.py, registered at dc92517 with
      the diagnostic disclosed; results/theory/asg_fermions.txt). H-F1: setting the fermion count by the measured top
      (N_D* = 25.55, i.e. 51 Weyl, 3 beyond SM + 3 nu_R) predicts m_h = 130.35 +/- 1.06 GeV in both schemes: pull -4.8,
      EXCLUDED. H-F3 (the repo's own content, SM + 3 nu_R + PS+15's inert doublet, not seen before): 1L gives
      M_t = 170.26 and m_h = 125.30, full gives 164.78 and 113.41; both EXCLUDED by the registered rule (top pulls +8
      and +27 on the measured error). The 1L point is the closest any content has come; the 5.5 GeV scheme spread on
      the top shows the truncation error is far larger than the measured error, and a test with a registered top
      theory error is the next step.
- [x] The closest case with a theory error on the top (theory/asg_closest.py, registered at ea78c84;
      results/theory/asg_closest.txt). SM + 3 nu_R + PS+15's doublet: M_t = 167.52 +/- 3.24, m_h = 119.36 +/- 6.71 GeV,
      correlation +0.99 (every error, the scheme most of all, moves the top and the Higgs together, about 2 GeV of Higgs
      per GeV of top). Separate pulls +1.6 and +0.9, but the registered correlated test gives chi^2 = 21.1 for 2 dof
      (p = 3e-5): EXCLUDED. The measured point lies off the line the theory moves along. Across every content tried,
      this gravity sets m_h near 130 GeV whenever it gives the measured top.
- [x] Beyond Einstein-Hilbert: f(R) gravity with matter, built (theory/fR_gravity.py; results/theory/fR_gravity.txt):
      Alkofer-Saueressig 1802.00498's flow to order R^N with N_S, N_D, N_V, Type I, II and the interpolating Type i,
      reproducing their Table 3, the SM Type I fixed point to N = 9 and pure gravity to N = 8 (20/20 checks).
- [x] Do the fixed points behind the top predictions survive R^2 ... R^8? (theory/asg_fR.py, registered at bc8bc71;
      results/theory/asg_fR.txt). No. For the SM, SM + nu_R, SM + doublet, the closest case and the extra fermions
      the Type II fixed point (the cutoff class every top prediction used) is not the gravity-type one (that is lost
      on the way from Type I, at c = 0.38-0.42 for N = 2) and its matter-dominated replacement drifts with N (g_1 from
      -2.4 at N = 1 to -6.9 at N = 8, changes 4.4% then 0.8%: fails the registered 1% rule). The Type I fixed point
      converges for all of them (and minimal SU(5)), but there the cosmological constant leaves the propagators and no
      gravitational push on the Yukawa coupling is published, so no top prediction can be made yet. MSSM, SUSY SU(5)
      and SO(10) PS+15: no fixed point at all (our MSSM counts real scalars, 98; the paper's 49 passes Type I).
      Caveat stated in the script: this Type II is the paper's scheme, not Dona-Eichhorn-Percacci's. What it needs
      next: the gravity-Yukawa coupling computed in the Type I f(R) setting, which nobody has published.
- [x] Gravity's push on the Yukawa coupling, as a diagram engine (theory/yukawa_gravity.py;
      results/theory/yukawa_gravity.txt): the one-loop graviton diagrams (fermion and scalar self-energies, the Yukawa
      triangle) evaluated numerically for any graviton propagator, reproducing Eichhorn-Held 1705.02342's f_y and its
      threshold integrals at 28/28 points, including nonzero R^2 couplings and anomalous dimension (RG-adjusted cutoff).
- [x] New calculation: gravity's push on the top Yukawa at the f(R) Type I fixed point, exponential split, physical
      gauge (theory/asg_yukawa_fR.py, registered at 6265c46; results/theory/asg_yukawa_fR.txt). Not published before.
      Here sqrt(g) = 1 and no vertex carries a graviton, so G f_y = eta_psi + eta_phi/2 + D_y. SM: G f_y = +0.928 at
      N = 8 (+0.948, +0.943, +0.935 at N = 2, 4, 6; change 0.81%; same sign without the RG adjustment, +0.869, and with
      the TT mode only, +0.237): ROBUST, and positive, so gravity drives the top massless. Same for SM + nu_R (+0.886),
      SM + doublet (+1.199), the closest case (+1.140), the extra fermions (+0.849), minimal SU(5) (+8.47). The Higgs
      quartic is pulled to 0 at the Planck scale (G f_lambda = +0.962). The traceless scalar mode dominates (eta_psi
      +1.25 of the total). Caveat: leading order; NLO work in another setting (2510.09572) finds gravity anti-screens
      Yukawa couplings, so the sign of f_y is truncation-dependent. Verdict: in the one beyond-EH setting that converges,
      gravity at this order cannot give a massive top for any content in the repo.
- [x] Gravity without a graviton: Sakharov's induced gravity made cutoff-free (theory/induced_gravity.py, registered
      at b1b76cc; results/theory/induced_gravity.txt). Spacetime's stiffness 1/G is every field's resistance to
      curvature, 1/G = (1/12 pi) sum w [kappa^2 - m^2 ln(kappa^2/m^2)]. IG1: the kappa^2 term cancels for any
      regulator, at the only one-loop-stable Higgs coupling (conformal, xi = 1/6), iff N_Weyl = 4 N_vector. Of the
      repo's nine contents exactly two pass: SM + 3 nu_R and the closest case (48 = 4 x 12; noted before by Boyle-Turok
      2110.06258 for the Weyl anomaly). IG2: for them the leftover stiffness is -S ln kappa^2 with S = sum w m^2, and
      with the measured masses S > 0 (top +178,700 GeV^2 against W and Z -85,000 or -64,000 by gauge): gravity comes
      out REPULSIVE. It would attract only for m_t < 119 GeV (Feynman gauge) or 103 GeV (unitary); heavy Majorana nu_R
      make it worse. [IG2 WITHDRAWN by induced_gravity_beyond: S is the Higgs field's renormalization.] IG3 (the
      cutoff version, H9): at minimal coupling every content but minimal SU(5) (antigravity) needs kappa between
      0.31 M_P (PS+15) and 6.1 M_P (SM). What it would need: about 2.8e39 GeV^2 of vector mass-squared, e.g. 33 heavy
      vectors at 0.38 M_P with the N_W = 4 N_V balance kept. Not included: two-loop xi running, the vacuum-energy sum
      rules.
- [x] Induced gravity's caveats (theory/induced_gravity_beyond.py, registered at 3f41e15;
      results/theory/induced_gravity_beyond.txt). CORRECTION to induced_gravity.py: IG2's S (top against W, Z) equals
      the Higgs field's anomalous dimension term by term (B1, both scales), so at xi = 1/6 it is absorbed into the
      measured v: IG2's "repulsive" verdict and its m_t < 119 / 103 GeV bound are WITHDRAWN. What survives: with only
      SM-like fields the cutoff-free stiffness is -v^2/6, 1.7e-33 of the measured one (B2: a heavy sector is needed
      whatever the top weighs). xi beyond one loop (B3): a drift of -0.016 (kappa = 10 M_P) would supply G through
      the returning kappa^2 term, i.e. the cutoff version, by the registered rule "a modest drift could supply it".
      Vacuum energy (B4): the kappa^4 term cancels only for the MSSM and SUSY SU(5) (boson = fermion dof), which fail
      IG1; SM + 3 nu_R needs 68 extra conformal scalars. A bug in B4's summary line (a fixed string) was fixed after
      the first run and is marked in the output.
- [x] Every theory, one scoring (theory/theory_sweep.py, registered at 43a6c5d; results/theory/theory_sweep.txt).
      Fourteen scored theories with a definite top or Higgs condition, one 3-loop engine, errors from alpha_s, the
      Planck scale and loop order, verdict at 3 sigma. SURVIVORS: none. Closest: lambda(M_P) = 0 (m_h 128.34, pull
      -3.18), stability (-3.25), SUSY at M_P (-3.27); then HKO (166.8, 116.3; p 9.3e-4), MPP (174.2, 131.7;
      p 4.2e-4), AS-EH, Veltman (-4.4 sigma); KSZ, BHL (231.2, 241.2), CCM, CCMnu, Veltman at the EW scale and CW miss
      by tens of sigma or more. Solver fixes (1)-(5) after successive runs and one self-check change (6: BHL's
      residual relative to its size, a double-precision floor next to lambda's pole) are disclosed in the docstring
      and commit messages; no condition, error or verdict rule changed.
- [x] PS+15 and the resistance principle, same scoring (theory/ps15_scored.py, registered at b1fb829;
      results/theory/ps15_scored.txt). The sweep's engine and 3-sigma rules applied to the repository's candidate.
      R at M_I = 5.66e10 GeV: m_h = 125.15 +/- 1.35 GeV (alpha_s, the other gauge inputs, M_t, M_I x2, loop order of
      the running and of the threshold's own solve), pull +0.03, SURVIVES; stability to M_I the same number; PS+15
      with its doublet gives a band [112.9, 125.0] GeV over 75 of the 473 allowed coupling points (398 fall far lower),
      SURVIVES, but only 32 of 473 (6.8%) land within 3 sigma. MPP at M_I fails (M_t 150.0, m_h 84.8; p 2e-77): the
      threshold alone does not do it. Look-elsewhere: f = 0.0053, best of 7 = 0.036, NOT SIGNIFICANT. Gravity:
      PS+15's 33 heavy vectors supply 5.2e-5 of induced gravity's need (CANNOT). Direct detection on the doublet is
      not applied (not in the repo's scan). 5/5 checks pass; nothing changed after the run.
- [x] PS+15's doublet under direct detection, with R (theory/ps15_direct_detection.py, registered at 9cf7444;
      results/theory/ps15_direct_detection.txt). R along LZ 2024's strip (|lambda_L| <= 0.01; lambda_2 x 5, lambda_3 x
      81) with stability, perturbativity to M_I, the freeze-out mass and T15i's charged-partner conditions: 369 of
      1215 points pass every condition, none fails LZ (D1). R's band [112.78, 125.04] GeV, pull +0.12, SURVIVES (D2).
      96 of 369 (26%; ps15_scored's 6.8% counted the coarse R2 grid, a different measure) lie within 3 sigma; within 1 sigma M = 573-618 GeV,
      lambda_2 <= 0.25, lambda_3 -0.025 to +0.125, charged splitting 0.23-3.90 GeV (D3, the prediction). Scattering
      is loop-level (<= 1e-47 cm^2, 1.7-5.1x below LZ). Self-check (b) was loosened from exact equality to 1e-12 after
      the first run (rounding only; numbers unchanged).
- [x] The final sim and the result-first site (final/stur_final.py, built by tools/build_final.py from
      tools/final_layer.py; results/final/stur_final.txt; tests/test_final.py). One file runs the unified sim's every
      stage, then R's thresholds, Higgs masses, doublet and scan, the error budget (F1), the LZ strip (F2) and the
      gravity ratio (F3), and opens its report with THE RESULT: m_h = 125.15 +/- 1.39 GeV at PS+15's M_I (+0.03
      sigma); 369 of 1215 strip points pass, none fails LZ; within 1 sigma the dark matter weighs 573-635 GeV with a
      0.2-4.4 GeV charged partner, its loop-level scattering 1.7-1.9x below LZ 2024 there. The F2 numbers differ
      slightly from ps15_direct_detection's because F1's sigma (1.39) includes the threshold's own uncertainty. The
      unified sim's model-graph check is redone after the added stages run. index.html now carries only this result;
      every other sim and result moved to map.html.
- [x] Handedness from the helix (theory/helix_chirality.py, registered at c430b5f; results/theory/helix_chirality.txt).
      C1: on a circle (v7's geometry) a three-fold mass profile gives as many left- as right-handed light modes (one
      massless pair, two light Dirac pairs): never chiral. C2: folding by a reflection gives one massless chiral mode.
      C3: on T^2/Z_3 (the geometry with three fixed points) the 120-degree rotation of the extra plane fixes the 4D
      handedness, one mode per field. C4: with M flux quanta the Z_3 sectors hold (1,1), (1,2,1), (3,2,1), (3,2,3),
      (3,4,3), (5,4,3) zero modes for M = 2-12 (even); exactly three generations first at M = 6. Two registered C1
      checks assumed no exactly massless mode and were corrected after the first run (the profile's zero average gives
      one massless pair); one C2 check failed on a basis truncation and was fixed. Possible, not forced: the flux and
      the sector are choices.
- [x] The final sim's F1 and F2, corrected (registered at b6793b3; results/final/stur_final.txt). F1 moved M_I by a
      factor 2 only and left out the matching at M_I, so its sigma was about half of what the sim's own stages compute.
      It now takes each computed error as one sigma: the GUT thresholds' spread of M_I from the potential's spectrum
      (T15h's 1/6 and 5/6 quantiles, R at 124.71-126.45 GeV: 1.30 at the farther end; T7's box would give
      122.96-126.43), the one- against two-loop solve (-0.99), and the unknown one-loop matching |delta lambda| <=
      1/16 pi^2 (R at 123.20-127.02 GeV: 1.91). Sigma 1.39 -> 2.67 GeV, pull +0.03 -> +0.02: survives. F2's strip
      has lambda_5 = 0, so H0 and A0 were degenerate and Z exchange would have scattered far above LZ; a point now
      passes only if T15d's second-order splitting, with k126 k10^2 in the box, clears xenon's inelastic threshold
      and stays below T_f. It removes no point (needed: 1.5e-06-5.4e-06, ceiling 0.11): still 369, the condition now
      stated as an assumption on couplings the theory does not compute. With the wider sigma: F2's pull +0.06, 126
      points within 3 sigma (was 96), within 1 sigma M = 573-676 GeV (was 573-635) with a 0.2-5.3 GeV charged
      partner, loop scattering 1.7-2.1x below LZ 2024. NUMERICS' final_threshold_factor (shared by every built sim)
      is no longer read.

- GUT and superpartner thresholds beyond tree level: the heavy vectors' MS-bar constants are in (T5c, T17); the
  two-loop GUT thresholds are kind B below; the one-loop gaugino matching is in the wino item above.

## Open items, triaged (December 2026)
Every "Open" note above was sorted into one of four kinds. Items closed by an existing Part now say so where they stand.

**A. Computable here, in order of how much they change the survivor's verdicts.**
1. [x] The inert doublet at lambda_L = 0: its electroweak one-loop scattering against LZ (decides whether the heavy
   end of T15i's band survives), and the LHC's disappearing-track reach for its 6 mm charged partner. *Done (T15i):
   the loop cross-section (Klasen et al. 2013, <= 1e-47 cm^2) is below LZ 2024 by 1.7 at 573 GeV and 5.1 at 1776 GeV,
   so the whole band survives; the 6.3 mm charged partner is above ATLAS's 210 GeV disappearing-track reach.*
2. [x] The SO(10) sim's family bound with "no Landau pole below M_P" in place of asymptotic freedom (Round 6, item 9).
   *Done: 3 to 29 families (asymptotic freedom: 3 to 5).*
3. [x] Part Y's neutrino fits at the LR+D chain's own scales (Round 6, item 9). *Done: at M_I = 3.2e10 GeV the
   type-I + II fits exist (28, M_R/M_I = 18 to 63), but they need v_R >= 8.3e10 GeV for a perturbative Y126 against the
   chain's 5.6e10 GeV: LR+D misses by a factor 1.5 (LR: >= 3600), so it fails the neutrinos narrowly.*
4. [x] The light Higgs's 126 share f, as a computed function of the potential (T15b's table: f = delta^2/(delta^2 + M_15^4),
   delta = 0.866 lambda v_R^2, from the one quartic PQ allows): the neutrino fits' f <= 3.4e-5 needs lambda = 0.0011 at M_15 =
   M_I, 0.0039 at 1.8 M_I, 0.046 at 5.6 M_I, 0.17 at 10 M_I. The new quartic running (theory sim part 2) shrinks the allowed
   |lambda| from T15b's box of 1 to about 0.1 for the couplings of that sector, so the window closes at M_15 ~ 6-10 M_I instead
   of ~ 25 M_I, and only r = 1 keeps the vacuum stable (T15b's own column). Assumption stated: the mixing quartic is not one of
   the seven that the engine runs (it involves the 10 and the 126's (15,2,2)); the bound is carried over as a class, not
   computed for it. What stays a trade: lambda = 0.0011 is inside the allowed region but nothing predicts it. The inert
   doublet's neutral splitting (k126 k10^2 window) likewise stays a window, not a value. The neutrino fits are now redone at each (15,2,2) mass
   (theory sim part 3, `theory/ps15_neutrino_refit.py`, `results/theory/ps15_neutrino_refit.txt`; the full search at M_I(r) for
   r = 10^(k/4), about twelve minutes each): 62, 52, 53, 49 and 62 type-I+II fits (type I: none, as at r = 1) at r = 1, 1.8, 3.2, 5.6,
   10, and T15b's test on them needs lambda = 0.0011, 0.0038, 0.0123, 0.0523, 0.1673 against the old table's 0.0011, 0.0039, 0.014,
   0.046, 0.17: the table's shortcut (fits at r = 1 only) was good to 12 %, and the window is unchanged (|lambda| <= 0.1 closes it
   near r = 6-7, |lambda| <= 1 near 25).
5. [x] The Z-pole pseudo-observables Gamma_Z, R_l, R_b, sigma_had (Part W), from a published parametrization.
   *Done (Part W, Freitas 2014's full fermionic two-loop fit): all five within 1 sigma of LEP/SLD.*
6. [x] f_a from the PQ charges in the main script (the sim's Part V2), retiring f_a = M_I there (Round 6, item 7).
   *Superseded: the SO(10) sim's Part V2 is the reference for PS+15's axion (at most 9e-7 of the dark matter); the
   main script keeps f_a = M_I as its stated baseline rather than duplicating V2.*
7. [x] 3-3-1 as a complete hypothesis (Round 6, item 6): its own running, Landau pole, proton, neutrinos, dark matter.
   *Closed, negative: the running is done, and none of the three embeddings tried (minimal multiplets, trinification,
   SU(6)) completes 3-3-1 without new content; a completion would be a new hypothesis (kind B).*
   *Running done (Part R): for beta = -1/sqrt3 and +1/sqrt3 no U(1)_X Landau pole below M_P at any 3-3-1 scale
   (+1/sqrt3 by a factor 1.3 at worst); beta = sqrt3 needs M < 3.6 TeV. The proton, neutrino and dark sectors need
   fields or discrete symmetries 3-3-1 does not contain: kind B (new content) and D (which symmetry), so it stays off
   the scorecard.*
   *Extension attempt (theory/ps331_extension.py, results/theory/ps331_extension.txt; nothing fitted): with M_GUT at the
   PS+15 value, SU(3)_C and SU(3)_L meet only if colour-neutral content adds db_L = 5.6 (any M_331 from 1 to 30 TeV).
   The minimal menu (sextet, octet, lepton triplets, adjoint fermion, triplet scalar, each once) gives 5.0: no closure;
   it takes ~17 Weyl-triplet equivalents. Negative result: 3-3-1 plus minimal multiplets does not unify, so a
   parameter-free completion needs a different embedding (e.g. trinification with SU(3)_R), not yet built.*
   *Trinification tried (theory/ps331_trinification.py): complete 27s have b_C = b_L, so the gap never closes; the
   best split (2 extra L-triplets per family, coloured piece heavy) gives +2.0 of the needed +5.6, and the rest would
   take ~7 light scalar 27s. Negative again: neither route gives a parameter-free 3-3-1 completion. Both attempts
   are one-loop, C=L only; U(1)_X matching (1/alpha_X = (4/3)/alpha_G for X = T3R + beta T8R) was not reached.*
   *In the sim: the 3-3-1 completion bookkeeping (minimal menu, trinification, SU(6)) is now Part T16 of
   sims/so10_flavour.py, computed with its own chains, at one and two loops (gauge two-loop terms from chain_b, Yukawa terms not included): two loops move the needed extra triplets from 16.9 to 16.1 and the SU(6) solution from n = 22 to 21 (M_GUT 6.9e12 GeV), so the verdict does not change. The quartic engine (jax, ~3 min), the
   inert-doublet theory and the neutrino refit (~1 h) stay in theory/ and CI (STUR_THEORY=1): they need jax and
   hours, which the dependency-free sim does not.*
   *SU(6) embedding tried (theory/ps331_su6.py): Q traceless fixes X = (1/3)diag(1,1,1,-1,-1,-1) on the 6, so
   1/alpha_X = (4/3)/alpha_G is a prediction, and M_331 and M_GUT are both solved (one loop, nothing fitted).
   A solution exists only for n >= 22 extra light colourless L-triplet Weyl fermions, and then M_GUT = 6e12-1e13 GeV,
   three orders below the proton-decay bound for gauge-mediated decay. Negative: no SU(6) completion with sane content.*
9. [x] SU(5) with an adjoint fermion 24_F (Bajc-Senjanovic), tried as a replacement for the failed 3-3-1 completions
   (theory/su5_24f.py, results/theory/su5_24f.txt; two loops, gauge terms only, nothing fitted). With the colour octet
   and weak triplet at a common mass the unification conditions have no solution (best residual 5.4 in 1/alpha). With
   M_8 free there is a one-parameter family: M_3 = 50 GeV to 1e7 GeV fixes M_8 = 1.7e8 to 2e13 GeV and
   M_GUT = 4.4e15 down to 2.8e14 GeV. The proton rules every point out: tau_p(e+ pi0) is 9.8e33 years at best (M_3 = 50 GeV)
   against 2.4e34, falling as M_3 rises. With the heavy X, Y vectors' MS-bar matching constants (T = 5, 3, 2; no free
   number) the best point is 1.2e34 years at M_3 = 50 GeV: the constants move the lifetime by only 25%, so a factor 2
   remains. Negative but close; a weak triplet fermion at 50 GeV is also probably excluded by colliders (not checked).
   Heavy scalars and fermions at M_GUT add no constant at their own mass. Not yet in the sim.
10. [x] Split supersymmetry (theory/split_susy.py, results/theory/split_susy.txt; two loops, gauge terms only, nothing
   fitted): gauginos and Higgsinos at M_f, sfermions and the second Higgs doublet at M_S >= M_f, SU(5) vectors with their
   MS-bar constants. Unification holds on a one-parameter family (M_f = 100 GeV: M_S = 5.6e8, M_GUT = 3.7e16; 1 TeV:
   1.3e5, 2.4e16) and no solution exists for M_f above about 1.5 TeV. The proton passes everywhere (dimension six, tau_p
   2.5e37 to 3.8e36 years; dimension five is suppressed by the heavy sfermions). The one parameter is pinned if the
   Higgsino is the dark matter: freeze-out of a Dirac doublet at the measured Omega_c h^2 gives M = 1183 GeV, so
   M_S = 6.8e4 GeV, M_GUT = 2.3e16 GeV, 1/alpha_GUT = 26.0, tau_p = 3.3e36 years: the first candidate here that passes
   unification and the proton with nothing fitted. Open: the freeze-out is tree-level (no Sommerfeld or gaugino mixing,
   which move the Higgsino mass), the gauginos are taken degenerate with the Higgsinos, the Higgs mass (needs tan beta, a new
   unknown), neutrino masses, axion/PQ and the d = 5 operators are not tested, and the gluino at 1.2 TeV against the LHC
   limit is not checked. Not yet in the sim, so not on the scorecard.
   *Tested next (theory/split_susy_checks.py, results/theory/split_susy_checks.txt; STUR_THEORY=1, about four minutes):
   (1) The degenerate gluino fails: at 1.2 TeV it is excluded by ATLAS's long-lived R-hadron search (m > 2.2 TeV,
   arXiv:2502.06694). With wino and Higgsinos at the dark-matter mass 1183 GeV and the gluino free, unification still
   closes: M_g = 2.2 TeV gives M_S = 1.7e7 GeV, M_GUT = 1.9e16 GeV; 3 TeV: 2.5e8, 1.7e16; 5 TeV: 2.1e10, 1.5e16.
   (2) The Higgs mass: lambda_SM(M_S) from the measured m_h and the SM running fixes cos^2(2 beta) and so tan beta
   (2.0 at 2.2 TeV, 1.6 at 3 TeV, 1.2 at 5 TeV); at M_g = 10 TeV lambda(M_S) is negative and no tan beta reaches it, so
   the gluino window is 2.2 TeV to about 6 TeV, a prediction. The light gauginos' effect on lambda between M_h and M_S
   is neglected (their couplings depend on tan beta; Giudice-Romanino's split-SUSY RGEs not implemented). (3) Dimension
   five: p -> K+ nubar at M_S >= 1.7e7 GeV is 2e38 years or more (limit 5.9e33), no triplet shift needed (k = 1); only
   the degenerate case needs k = 1.5. (4) Sensitivity: a 10% shift in the Higgsino mass moves M_S by a factor 3-4 and M_GUT
   by 1%. Still open: neutrino masses (SU(5) has none: a seesaw adds unknown right-handed masses), the axion and PQ sector,
   Sommerfeld/mixing in the freeze-out, and wino/Higgsino disappearing-track limits at 1.2 TeV (not checked).*
   *Superseded (December 2026, Part T17 and 6t17b): with the light states running with lambda (their gaugino Yukawas
   derived, tools/review_split_susy_betas.py) the window closes almost at once: tan beta = 1.3 at 2.2 TeV and 3 TeV
   already needs cos^2(2 beta) < 0. The edge, lambda(M_S) = 0, is the resistance principle's point: a gluino at 2.46 TeV
   (Round 7, split/split_susy_resistance.py).*
   *Closed (December 2026): the disappearing-track limits are checked in T17 (the pure-Higgsino limit, 210 GeV); the
   Higgsino-mass shift from Sommerfeld and mixing is T17's +-10 % row; the wino is fixed by one gaugino mass at M_GUT
   (Round 7, theory/split_gaugino_unification.py), which also settles the gaugino mixing and direct detection. Neutrino
   masses and the axion need content SU(5) split SUSY does not have: kind B.*
8. [-] The potential's boundedness on all directions (not random ones) and the vacuum's globality (Round 5, item 1).
   *Moved to B: for the full 10 + 45 + 54 + 126 potential this is a copositivity problem over orbit space, a project
   of its own; the random-direction scan stands as the evidence.*

**B. Large extensions, each a new hypothesis rather than a missing piece.** A 120 or a 16_H in the Yukawa or B - L
sector; several light doublets; non-abelian family symmetries beyond A4, S4, Delta(27) with 10 + 126 (those are done:
no predictive class survives; modular A4 and S4 were run but are inconclusive, their search failing its recovery check); two-step chains with SU(2)_R
broken higher; two-loop GUT thresholds and the one-loop potential; leptogenesis with flavour effects and scatterings;
the full potential's boundedness on every direction (A8); the two-loop Yukawa terms of PS+15's whole GUT-scalar
potential (its quartics turn strong at the gravity scale at one and two loops and with the lambda^3 terms, so they
refine where, not whether).

**C. Moot for the survivor (they concern an excluded hypothesis or a piece PS+15 does not use).** The dimension-five
debug items of minimal SUSY SU(5) (1b); the axion's string yield and lattice chi(T) (the axion is at most 9e-7 of the
dark matter in PS+15, Part V2); the exact colour-triplet Clebsches (the triplets need only M_T > 5e13 GeV, far below
M_GUT); the LR chain's leftovers (5a-5c: it fails the neutrinos by a factor >= 3600).

**D. Not closable by computation: they need a principle the hypothesis does not contain.** What fixes the scalar
quartics (the Higgs mass, lambda_3 and lambda_4 of the inert doublet, the heavy spectrum); the colour-triplet Higgs
mass (split SUSY's M_HC = M_GUT, now hypothesis H_T, which the gaugino principle and the proton confine to
0.47-2.42 M_GUT; the wino is fixed by one gaugino mass at M_GUT); how far a heavy mass may be
tuned (the inverse sim's proton floor); the discrete gauge symmetry for PQ quality. Each is stated as an assumption or
scanned as an unknown, and the predictions are given as bands or floors over it. The top-mass error behind the
proton floor closes only with a better measurement of M_t.
*One principle for the Higgs quartic, tested (resistance/resistance_principle.py, built by tools/build_resistance.py like
the unified and inverse sims; expected output results/resistance/resistance_principle.txt; STUR_RESISTANCE=1, about six
minutes). The "resistance" idea of the earlier codebase, restated with no new number: at a hypothesis's first threshold
the Higgs vacuum sits exactly on the edge of stability, lambda_low(threshold) = 0 (T15g's condition as an equality; Part
L's at M_P). It predicts m_h for every hypothesis from its own threshold: SM to M_P 128.34 GeV (+3.3 sigma), minimal SUSY
SU(5) at M_S 81.99 GeV (-13.1 sigma; it would also need tan beta = 1), PS 125.60, PS+D 127.38, LR 123.36, LR+D 124.86
and PS+15 without its doublet 125.15 GeV (-0.05 sigma). The chains that pass fail elsewhere in Part U; PS+15, the one
that fails nothing else, passes it with its dark-matter doublet running too (over 473 allowed coupling points the
doublet raises lambda_1(M_I) by at least 0.0005, so m_h <= 125.01 GeV, the measured mass +0.2 sigma above; first
reported as 122.21 GeV, +3.6 sigma, from a boundedness test on the one-loop lambda_1). So PS+15 passes it and every
other condition. Look-elsewhere: a threshold drawn uniformly in ln mu between M_t and M_P lands as close as doublet-free PS+15
with probability 0.005, the best of seven such draws with 0.04; a third of the ln mu range lies within 3 sigma, because
the SM's lambda is flat above ~1e10 GeV. In the complete survivor the principle gives a ceiling, not a number (the
doublet's couplings are free), and the look-elsewhere odds make the match a coincidence to watch: it stays in D.*

## Audit fixes (December 2026)
Found by re-running every sim in full and reading the documents against the expected outputs. The numbers they quote had
drifted from the outputs (proton lifetimes after Q1b, the bottom-tau mismatch, a stale `--certify` report), and one
website number was wrong in the generator. The prose is now corrected; these items stop it drifting again.
1. [x] Pin the documents to the outputs: `tests/test_docs.py` (a second, no simulation) ties the README's Part T5 table and
   scorecard proton row, the bottom-tau mismatch (README, ROADMAP, llms.txt), llms.txt's Part L line, this file's joint chi^2 line and the certified report's header counts to the lines that print them. Each
   case was a real mismatch; it fails when the old mistake is put back.
2. [x] The SO(10) sim's report prints the LR+D chain's own-scale neutrino fits (type I: 0 fits, best chi^2 140; types
   I + II: 28 fits, M_R/M_I 18.4 to 62.6, v_R >= 8.3e10 GeV against the chain's 5.6e10: a factor 1.47). The expected output,
   `sims/so10_flavour.diff` and the unified and inverse builds are regenerated (the latter two unchanged), and
   `tests/test_docs.py` ties the README and ROADMAP claims to the new lines.
3. [x] Tie every number on the sim cards to the output that prints it: `tools/sim_values.py` holds one regular expression per
   number (82: 50 on the so10_flavour card, 16 each on the unified and inverse cards, which had no mark at all before the
   `data-unified` and `data-inverse` spans), each span is `<span data-sim=NAME data-key=KEY>`, and
   `tests/test_docs.py` fails if a span differs from what its rule captures (the old test only asked that the text appear
   somewhere, which let a wrong "0.4" pass). `python3 tools/sim_values.py` rewrites the spans after an expected output
   changes. Checked: it fails on a reintroduced 0.4 margin and on a wrong fit count; the rendered page is unchanged.
4. [x] `llms.txt` is generated: `tools/build_llms.py` holds a short template whose every number is a placeholder read by
   a regex from an expected output (Part L, T5 chains, PS+15, the inverse floor, eta_B, M_W and so on); the ~150 typed
   numbers (94 lines) are gone, the detail lives in README.md. `python3 tools/build_llms.py` rewrites it, and
   `tests/test_docs.py` fails if the file differs from the build.
5. [x] The certified report's body is compared, not only its header counts: `tests/test_docs.py` requires that it differ
   from the plain report only in the certificate section, the stage lists (+ `survey_certificates`), the model-graph
   line and the timing. Checked: a changed age digit fails it. (Running `--certify` in CI itself takes about 50
   minutes; regenerate the committed report when the model changes, and the test says when it is stale.)
6. [x] The unification sigmas are quoted to one decimal where Part U prints them (78.8 and 78.5): README, the scorecard
   table and the page (`jt.smU`, `jt.smB`); a test ties them to Part U.
7. [x] Independent review of Parts T9 to T13, as far as it can be done inside the repository. `tools/review_t9.py`,
   `review_t10.py` and `review_t13.py` (numpy; run by `tests/test_review.py`, skipped without numpy) rebuild the
   potentials from the invariants' definitions by einsum, with no code shared with the sim:
   - T9: the full 210 x 210 Hessian at the Pati-Salam vev has 24 massless modes (45 - 21 generators), and its spectrum is
     exactly the sim's six multiplet masses with multiplicities 1, 15, 45, 45, 80 and the 24 Goldstones (= 210);
     agreement 1e-15 at random couplings. The vacuum is stationary in all 210 directions.
   - T10 and T11: the five 126 bilinears (norm, cubic, D, E, F) on the 252 five-forms agree element by element with the
     sim's index-bookkeeping matrices, at the Pati-Salam vev (exactly) and at the left-right vev (1e-13); the 10's A_ij
     is diag(0 x 6, 6 x 4) v^2.
   - T13: at a two-component vacuum the full Hessian has 30 massless modes (45 - 15) and its sorted spectrum equals the
     sim's block-diagonalized 3221 masses (complex multiplets counted twice) to 6e-15; the sim's mu^2 and eta from its
     two plane conditions equal the least-squares solution of all 210 stationarity equations.
   Not done: a comparison with a published spectrum (for example Bertolini, Di Luzio and Malinsky's formulas), which
   needs their parametrization of the potential and the paper at hand; what is now checked is that the sim computes
   the potential its comments define.
