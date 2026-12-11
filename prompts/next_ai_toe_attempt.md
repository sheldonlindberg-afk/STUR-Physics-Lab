# Prompt: a theory-of-everything attempt on top of STUR Physics Lab

Copy everything below the line into the next session.

---

You are continuing **STUR Physics Lab** (this repository). It is a set of pure-Python simulations that climb from
the measured constants of nature toward the Planck scale and ask, at every rung, which of the free numbers of the
Standard Model and cosmology can be *calculated* rather than measured. Its standing rule is **nothing tuned and nothing
fitted**. The previous work has closed every item it could compute and has triaged the rest. Your job is to attempt
the next step: **a unified framework that includes gravity and removes free numbers the current hypotheses cannot
remove**. You may introduce new and even exotic mathematics or physics to do it. But every new ingredient must be
stated as a hypothesis, built into running code, counted against the numbers it removes, and judged by the
repository's own tests. A clean, documented failure is a valid and valuable outcome; a closure that only looks
closed is not.

## 1. Read first (in this order)

1. `README.md`: the method, the scorecard and the reasoning behind every Part (A-Z).
2. `ROADMAP.md`: everything done, and above all **"Open items, triaged"** (kinds A-D). Kind D lists what needs a
   principle the current hypotheses do not contain. That list is your target.
3. `results/theory/ps15_ledger.txt`: every prediction, bound, exclusion and band of the surviving hypothesis, with what
   fixes it and which experiment tests it.
4. `production_v2_2.py` (certified; **never edit it**) and its expected output `results/production_v2_2.txt`.
5. `unified/so10_ps15.py`, `inverse/so10_ps15_inverse.py`, `resistance/resistance_principle.py`,
   `split/split_susy_resistance.py`, and the scripts in `theory/` with their outputs in `results/theory/`.
6. `tests/`: the no-tuning test, the pinned numbers and `tests/test_docs.py` (the documents must agree with the outputs).

Run the tests before you change anything, and read numbers from the expected outputs, not from this prompt. The
figures below are a map; the outputs are authoritative.

## 2. What is established

- **The Standard Model alone.** It does not unify. λ(M_P) = 0 predicts M_h = 128.34 ± 0.95 GeV against the measured
  125.20; the measured Higgs gives λ(M_P) ≈ −0.0098, so the electroweak vacuum is metastable. Of 83 predictive quark
  texture-zero pairs, 1 survives; texture zeros calculate no CKM number.
- **The scorecard (Part U).** Of the GUT hypotheses tested, exactly one fails no condition: **PS+15**, SO(10) broken
  through Pati-Salam with the 126's (15,2,2) light near the intermediate scale, plus an inert scalar doublet from a 16
  (the dark matter) and a PQ singlet (the axion for strong CP). At two loops M_I ≈ 5.7e10 GeV and M_GUT ≈ 1.5e16 GeV,
  with τ(p → e⁺π⁰) ≈ 5.1e35 yr (no GUT thresholds) and a joint χ² ≈ 1.0 for 4 degrees of freedom.
- **The resistance principle R.** At each threshold where a theory's particle content changes, the Higgs
  self-coupling is exactly zero there. No hypothesis passes R together with every other condition. Where R does
  predict, the result is the following.
- **Split supersymmetry with R.** R fixes tan β = 1 and M_S. Higgsino dark matter sits at 1183 GeV. Adding one gaugino
  mass at M_GUT (an SU(5)-singlet spurion) fixes the wino at about 8.4 TeV and the gluino at about 21 TeV. The
  colour-triplet Higgs is placed at M_GUT by a *stated hypothesis* (H_T, orbifold doublet-triplet splitting), and
  the proton and a Higgsino LSP confine it to about 0.47-2.42 M_GUT. This branch predicts a gluino and the dark matter,
  but has no neutrino masses, axion or baryogenesis, so it is not complete.
- **Identities noticed (Patterns).** Gravity's strength for a proton is exactly (m_p/M_P)². The de Sitter entropy
  times the dark-energy-to-Planck density ratio is exactly 3/8.

## 3. Where it breaks: the targets a unified framework must close

1. **The GUT scalars turn strong at the gravity scale.** The 29 quartics of PS+15's whole 210 + 126 + 10 potential,
   run from M_GUT, pass |c| = 1 near 2.2e18 GeV at two loops (with the λ³ terms), essentially the reduced Planck mass
   2.44e18 GeV. This does not depend on their starting values: the running is gauge-driven. So the gauge-scalar sector
   *needs* a completion exactly where gravity becomes strong. This is the most concrete opening for new physics in the
   repository. See `theory/ps15_strong_scale.py`, `ps15_planck_two_loop.py`, `ps15_lambda3.py` and `ps15_reduced_planck.py`.
2. **What fixes the scalar quartics (kind D).** The Higgs mass, the inert doublet's λ₃ and λ₄ (they set the dark-matter
   mass, 573-1776 GeV), and the GUT spectrum (it sets the proton band: median about 7e34 yr, spread over orders of
   magnitude). Every infrared mechanism tried has failed to fix them: fixed-point attraction, the multiple-point
   principle, Planck consistency at one and at two loops, and threshold selection.
3. **The colour-triplet mass** (split branch). It is held by hypothesis H_T, and the wino scales as about
   (M_HC/M_GUT)^2.8. Deriving H_T would turn the split branch's window into one number.
4. **Flavour.** The 10 + 126 Yukawas are *fitted* (62 type I + II neutrino fits). No fermion mass or mixing is
   calculated. Any closure here must predict, not reproduce.
5. **The PQ quality problem.** The discrete gauge symmetry that removes Planck-suppressed PQ-breaking operators below
   dimension 9 to 15 is not identified.
6. **The cosmological constant and inflation.** The size of Λ is open (the 3/8 identity relates two of its faces but
   does not fix it). Standard Model Higgs inflation is excluded; a GUT-scalar direction with its own ξ can inflate, but
   ξ is a new unknown.
7. **Two branches.** PS+15 is non-supersymmetric, complete and fails nothing. Split SUSY with R predicts more but is
   incomplete. A unified framework must choose between them, explain why one is realized, or contain both as limits.

Kind B in the ROADMAP lists large extensions that are honest new hypotheses: a 120 or a 16_H, family symmetries,
two-step chains, two-loop GUT thresholds, the two-loop Yukawa terms of the whole potential, and boundedness on every
direction. Use them if your framework calls for them.

## 4. The rules (non-negotiable; they are what makes the result mean something)

1. **No tuning, no fitting.** Physics numbers enter only through the INPUTS (measured), COMPARISONS (measured, used
   only for judging) and NUMERICS (step sizes, seeds) tables, each with a comment and source. A test fails if any
   other non-integer appears in a sim. Constants of a theory script go at its top, each with a comment saying what it is.
2. **Every new ingredient is a named hypothesis** (H_NAME). Write its axioms in the script's docstring and the ROADMAP:
   what is assumed, what is derived, what is bounded, what is scanned. Never let an assumption read as a derivation.
3. **Keep the free-number ledger.** Before and after each step, count the free numbers: measured inputs a hypothesis
   needs, plus unknowns it introduces. A step is a closure only if it removes more than it adds *and* survives every
   condition the scorecard already applies (unification, proton decay, the Higgs and top masses, neutrinos, dark
   matter, the vacuum, and the rest). Report the count.
4. **Validate new machinery on a case with a known answer** (a small model, a limit, a published formula) before using
   it on the real one. Previous examples: the contracted two-loop betas against full tensors on an SU(2) model to 8e-16;
   the stochastic λ³ estimator against the exact tensor; the Higgsino loop against Gherghetta-Giudice-Wells to 3e-12.
5. **No numerology.** Searching formula space for expressions that match measured numbers is fitting. If you search at
   all, state the size of the search and the probability of a chance match, as Part T's "look-elsewhere" tests do.
6. **Every claim is a script plus an expected output plus self-checks plus a test.** Outputs go in `results/theory/`
   (or a new sim's `results/` folder), written from stdout. Each script prints `[PASS]/[FAIL]` checks and an
   `N/N checks pass` line. Add the output to the test that checks every expected output's self-checks, and add a test
   tying every number the ROADMAP or `index.html` quotes to the line of the output that prints it (`tools/sim_values.py`,
   `tools/build_llms.py`).
7. **Report failures plainly.** If a framework fails a condition, say which one and by how much, and record it in the
   ROADMAP as a negative result. Do not soften a failure or move the goalposts. Correct your own earlier claims in
   writing when a later run contradicts them.
8. **Leave `production_v2_2.py` unchanged.** Build on it through `sims/`, `unified/`, `theory/` or a new directory.
   Sims that reuse its routines copy them unchanged (tests enforce that for the existing ones).

## 5. New mathematics and physics you may bring in

Choose by what each could *close* in section 3, and say in advance what would falsify it. Options worth weighing (not
an exhaustive or endorsed list):

- **Asymptotic safety of gravity plus matter.** A UV fixed point at M_P could fix boundary values of the gauge
  couplings and quartics, which is how the Shaposhnikov-Wetterich Higgs-mass prediction arises. Target: the 29 PS+15
  quartics (item 1) and the Higgs and inert quartics (item 2). Test: run the fixed-point boundary conditions down with
  the existing engines (`theory/general_rge.py`, `two_loop_contracted.py`, `so10_full_beta2.py`, `ps15_lambda3.py`).
- **Noncommutative geometry and the spectral action** (Chamseddine-Connes; the Pati-Salam extension by
  Chamseddine-Connes-van Suijlekom). It relates the gauge couplings, the Yukawas and the Higgs quartic at the cutoff,
  and Pati-Salam appears naturally, which is directly relevant to PS+15. Target: items 2, 4 and 7.
- **Extra dimensions:** orbifold GUTs, gauge-Higgs unification. These could derive H_T (item 3) and tie quartics to the
  gauge coupling (item 2).
- **String or F-theory compactifications.** Discrete gauge symmetries for PQ quality (item 5), family number, and
  threshold spectra.
- **Exceptional and division-algebra structures** (E6, E8, octonions). Family number and field content. They must
  output numbers the scorecard can test, not only a representation-theoretic match.
- **Classical scale invariance or Coleman-Weinberg breaking.** Masses generated dynamically, so fewer dimensionful
  inputs.
- **Unimodular gravity, vacuum-energy sequestering or holographic arguments** for Λ (item 6); the 3/8 identity is a
  place to start, not a result.

Whatever you choose, it must end in **code that outputs numbers** comparable to the ledger. Prose that cannot be run
does not count as a step.

## 6. Suggested plan

1. **Reproduce.** Run the test suite and two or three theory scripts. Confirm their outputs match `results/`.
2. **Choose and state.** Pick one UV framework. Write its axioms, the free-number count before and after, and the
   predictions you expect it to make, before you compute them.
3. **Match.** Derive the boundary conditions it imposes at M_P (or the compactification scale, or M_GUT) on the
   existing couplings: gauge couplings, quartics, Yukawas, triplet mass.
4. **Run down.** Use the existing one- and two-loop engines. Extend them where needed: the two-loop Yukawa terms of the
   whole potential are not yet included. Compare with the measured world through the scorecard's conditions.
5. **Score.** Update the ledger: what is now predicted, with errors (inputs and theory separately), and which
   experiment tests each (Hyper-Kamiokande, DUNE, FCC-ee, LZ/XLZD, HL-LHC disappearing tracks, CMB-S4 r, and so on).
6. **Document.** Write a ROADMAP item for each step, done or failed, with its numbers and the scripts that print them.
   Update `index.html` and `llms.txt` only through the pinned-number tools, and add tests.

## 7. What counts as success, and what counts as failure

- **Success by this repository's standards:** a stated framework that (a) gives the PS+15 quartics, or another kind D
  number, as a calculation with an error, (b) keeps every scorecard condition passing, (c) removes more free numbers
  than it introduces, and (d) makes at least one new prediction an experiment planned within about 20 years can
  falsify.
- **Failure, which must be reported as such:** the framework needs new free numbers to pass; it fails a condition
  (proton decay, the Higgs or top mass, neutrinos, dark matter, vacuum stability); its predictions depend on choices
  it does not fix; or it cannot be turned into running code.

A "theory of everything" is not reached by declaring it. If the attempt ends by narrowing the space (for example,
"asymptotic safety with PS+15 content fixes 20 of the 29 quartics and fails the proton by a factor of 3"), that is
exactly the kind of result this repository exists to produce.

## 8. Practical notes

- Sims are Python 3.8+, standard library only. Theory scripts may use numpy, scipy and jax. Several take 20 minutes to
  2 hours on four cores; run long jobs in the background and wait on them rather than polling.
- Memory is limited (about 15 GB). Third derivatives of the 482-field GUT potential do not fit; contract with field
  points or use unbiased stochastic estimators, as `theory/two_loop_contracted.py` and `theory/ps15_lambda3.py` do.
- Commit each finished step with its expected output and tests on the working branch you are given. Do not open pull
  requests unless asked.
