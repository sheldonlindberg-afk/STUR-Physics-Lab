<p align="center">
  <img src="assets/logo.svg" alt="" width="120"/>
</p>

<h1 align="center">STUR Physics Lab</h1>

<p align="center">
  <strong><a href="final/stur_final.py">final/stur_final.py</a>: one file that runs the whole chain, from measured constants to the Higgs mass and the dark matter.</strong><br>
  Python standard library only. Every number it prints is calculated from measured inputs; the measured results it is judged against are kept apart and used only to judge.<br>
  Independent research, published openly for anyone to run, check and review.
</p>

<p align="center">
  <a href="https://github.com/sheldonlindberg-afk/STUR-Physics-Lab/actions/workflows/tests.yml"><img src="https://github.com/sheldonlindberg-afk/STUR-Physics-Lab/actions/workflows/tests.yml/badge.svg" alt="Tests"></a>
  <a href="https://creativecommons.org/publicdomain/zero/1.0/"><img src="https://img.shields.io/badge/License-CC0_1.0-lightgrey.svg" alt="License: CC0-1.0"></a>
</p>

---

## What this is

STUR, Sheldon's Theory of Unified Resistance, is one idea about how nature behaves: it pushes until
something resists. This lab turns that idea into a precise rule and tests it.

- **The rule.** The Higgs field gives particles their mass. At the energy where new heavy particles
  appear, the rule says that field sits exactly on the edge of tipping into instability. That edge fixes
  the Higgs boson's mass, and every number in the calculation comes from measurement.
- **The theory it tests.** A grand unified theory, in which the forces of particle physics merge into one
  at very high energy: SO(10) broken through Pati–Salam with a light (15,2,2), "PS+15", the version that
  passes every other test here. It also contains a dark-matter candidate.
- **How.** One Python program starts from measured constants and calculates everything else. Anyone can
  copy it, run it, and trace every number back to its inputs.

## The result

| | |
|---|---|
| Higgs mass the rule gives at PS+15's threshold | 125.15 ± 2.64 GeV against the measured 125.20 ± 0.11: +0.02σ (every error the sim computes, the GUT thresholds and the matching at the threshold included) |
| The same rule at the Planck mass | 128.34 GeV, +3.0σ, like every published Planck-scale condition |
| With every limit on the dark matter applied, LZ 2024 included | 369 of 1215 points pass, none fails LZ, given a small neutral splitting the theory allows (k126·k10² ≥ 5e-06); Higgs band 112.78–125.04 GeV, +0.06σ |
| What it predicts, within 1σ of the Higgs mass | dark matter at 573–676 GeV with a charged partner 0.2–5.3 GeV heavier: a weak doublet with small Higgs couplings |
| Where to look | scattering 1.7–2.1× below LZ 2024's reach at those masses; a disappearing track at colliders |
| Still open | a random threshold lands this close with probability 0.005 (best of 7: 0.036); PS+15's heavy particles supply 5.2e-05 of what induced gravity needs |

```
python3 final/stur_final.py                    # the final sim: the result first, then every condition
```

Built by `tools/build_final.py` from the main SO(10) sim's routines; expected output
[results/final/stur_final.txt](results/final/stur_final.txt), 58 self-checks, about 50 minutes on four cores.
The website's home page shows this result; every other sim and result is on its
[site map](https://sheldonlindberg-afk.github.io/STUR-Physics-Lab/map.html).

## What's in the repository

| Where | What |
|---|---|
| `final/stur_final.py` | the final sim: everything in one file |
| `production_v2_2.py` | the main simulation the work grew from (sections below) |
| `sims/so10_flavour.py` | the SO(10) sim every built sim copies its routines from |
| `unified/`, `inverse/`, `resistance/`, `split/` | narrower sims built from it, one question each |
| `theory/` | focused tests, each registered (hypotheses and pass rules committed) before it was run |
| `results/` | the expected output of every sim and test |
| `tests/` | the checks: the rules on numbers, every output, every number quoted in the docs and on the site |
| `index.html`, `map.html` | the website: the result, and the site map |

## The main simulation: production_v2_2.py

```
python3 production_v2_2.py                     # full report, about 20 minutes (four cores)
python3 production_v2_2.py --json-out out.json # every number, as JSON
python3 production_v2_2.py --scales 2000 5000  # other evaluation scales (GeV, above m_t)
python3 production_v2_2.py --set M_t=173.5      # change a measured input; the whole model is recalculated
python3 production_v2_2.py --certify            # also prove every texture exclusion of Part C (~10 min more)
```

Or copy the file (the [website](https://sheldonlindberg-afk.github.io/STUR-Physics-Lab/) has a
**Copy Python script** button; on GitHub use *Copy raw file*) and paste it into any Python 3.8+
runner, notebook or AI assistant's code tool. The expected output is
[results/production_v2_2.txt](results/production_v2_2.txt). It ends with 83 self-checks, which test
the calculation itself, not its agreement with data.

## The rule

**Nothing is tuned or fitted. Everything is calculated.**

| Kind of number | Where it lives | Example |
|---|---|---|
| Measured or defined input | `INPUTS`, each with uncertainty and source | quark masses (PDG 2024), H0 (Planck 2018), T_CMB |
| Measured result, used only to judge | `COMPARISONS` | CKM fit (PDG 2024), the age of the universe (Planck 2018) |
| Numerical-method setting | `NUMERICS`; the self-checks vary the key ones | RK4 steps, phase-grid size, Decimal digits |
| Published coefficient, too long to re-derive | `LITERATURE`, each with its source; self-checks reproduce the published results | three-loop SM and four-loop QCD β-functions, Higgs thresholds |
| Everything else | calculated | β-functions from Casimirs, the CKM matrix from an exact diagonalization |

[`tests/test_production.py`](tests/test_production.py) enforces the rule. It fails if any
non-integer number appears anywhere in the script outside those four tables, or if any
calculating function reads `COMPARISONS`.

Where the inputs cannot determine a quantity, the script does not pick a value. The two
phases of the quark mass matrices are the only such quantities, and each is scanned over its
whole range, [0, 2π). The prediction is the band that the scan sweeps out, and it is
compared with the measurement as a band.

## One model, one algorithm

The script runs as a chain of named stages, in order. A number is calculated once, in the
stage that produces it, and handed to every later stage that needs it: the superpartner scale
M_S and M_GUT from Part I, the Planck mass from Part H1, the quark-mass running from Part B.
Every read of a measured input and of another stage's result is recorded while the script
runs, so the dependency graph the report prints is the one the code followed, not a diagram
kept in step by hand. A test fails if any function reads `INPUTS` without going through the
recorder.

From that trace the report lists, for each stage, its evidence level (proved, exact,
numerical, conditional, parameter trade), the inputs it reads, the stages it takes results
from, and what it assumes. It also lists which stages each input reaches (change `M_t` and
seven stages are recalculated) and checks whether the stages' assumptions are compatible.
They are not: Parts I, J and K assume the MSSM above M_S, Part L the Standard Model up to
M_P, the SO(10) stages the Standard Model only up to each chain's M_I, and Parts D and E 3-3-1.
The script does not choose between them. Where one stage takes a result from a stage that
assumes a different field content (the place where the numbers could stop locking together),
the report lists the edge with its reason, for example the SO(10) chains take only Part L's
Standard-Model running below M_I, which every hypothesis shares; a test fails if any such edge
has no stated reason. Part M tests each against every combination of
the conditions the other parts impose (gauge unification, b-τ unification, the Higgs mass):

* **SM up to M_P** has no unknowns, so every condition is a prediction, and it misses each one:
  unification by 78.8σ, b-τ by 78.5σ, the Higgs mass from λ(M_P) = 0 by 3.3σ.
* **MSSM above M_S** has three unknowns (M_S, tan β, the stop mixing X_t). It meets any one or
  two of the conditions, but only because the unknowns absorb them: it never predicts anything.
  All three together exclude it at 24σ: unification fixes M_S, b-τ fixes tan β ≈ 1.33, and
  there the Higgs mass cannot exceed about 103 GeV.

Every verdict is given twice. The script calculates theory errors itself, never typing one in:
for every ingredient, the change from the last order it computes to the one below. The next
order is usually smaller than that step, so these give the weakest exclusions, and the truth
lies between the two columns. Two verdicts depend on them:

* **SM criticality**: 3.3σ with input errors, 2.95σ with theory errors, just inside the 3σ line.
  The theory error is 0.23 GeV (three-loop running against two), 0.001 GeV (SMDR's matching
  against the script's own) and 0.40 GeV (four-loop QCD against three). The last is the size
  of the four-loop term of the top pole/MS-bar conversion; the QCD series of the top pole mass
  falls by about a factor of three per order, so that step overstates the next one.
* **The MSSM with all three conditions**: 24σ, or 2.65σ once unification's one- to two-loop shift
  (12 in 1/α) is counted, because that frees M_S. Settling it needs three-loop gauge running
  with superpartner and GUT thresholds and the two-loop stop threshold.

With input errors only, no hypothesis and set of conditions both survives and predicts
anything; with theory errors, SM criticality would be the one that does. The audit findings,
open and resolved, are part of the output.

## What it calculates

**Part A: cosmology** (flat ΛCDM, the Friedmann equation, 50-digit Decimal arithmetic)

| Quantity | How | Result | Measured |
|---|---|---|---|
| Ω_γ | Stefan–Boltzmann law from T_CMB | 5.450 × 10⁻⁵ | |
| Ω_r | photons + N_eff = 3.044 neutrinos | 9.218 × 10⁻⁵ | |
| Ω_Λ | flatness: 1 − Ω_m − Ω_r | 0.6846 ± 0.0073 | 0.6847 ± 0.0073 |
| Age t₀ | Romberg quadrature of ∫ da / (a H) | 13.795 Gyr | 13.787 ± 0.020 Gyr |
| q₀, z_acc, z_eq | closed forms and root finding | −0.527, 0.631, 3420 | |
| Horizon entropies | π c⁵ / (G ħ H²) | 2.27 × 10¹²² k_B today, 3.31 × 10¹²² k_B de Sitter | |

**Part B: quark flavour** (the Fritzsch six-zero texture)

1. The six measured quark masses are run with the renormalization group. Below the top mass
   this is two-loop QCD and one-loop QED, with flavour thresholds at m_c, m_b and m_t. Above
   it there is one running for every coupling: the three Yukawa matrices (all generations and the
   CKM mixing) with the gauge couplings at one loop, evaluated at m_t(m_t) and at the superpartner
   scale M_S = 2.54 TeV that Part I derives. No scale is typed in. The top pole mass
   is converted to MS-bar at two loops. Every β-function and anomalous-dimension coefficient
   is computed from SU(N) Casimirs and the Standard Model field content, and checked against
   the textbook value.
2. The Fritzsch matrix [[0, A, 0], [A, 0, B], [0, B, C]] has its entries fixed exactly by its
   three eigenvalues. The script tries every sign assignment, finds that exactly one gives
   real entries, builds both quark sectors, and diagonalizes them exactly (Jacobi).
3. V = O_uᵀ · diag(1, e^{iσ}, e^{iτ}) · O_d for every (σ, τ). Each observable's band over the
   full phase torus is found and given the propagated input uncertainty.

Result at M_S = 2.54 TeV (m_t(m_t) agrees to within 3%):

| Observable | Band over all phases | Measured (PDG 2024) | Verdict |
|---|---|---|---|
| \|V_us\| | 0.1758 – 0.2614 | 0.22501 ± 0.00068 | inside |
| \|V_cb\| | 0.0741 – 0.1948 | 0.04183 ± 0.0007 | **outside by 32σ** |
| \|V_ub\| | 0.00266 – 0.00918 | 0.00373 ± 0.00009 | inside |
| \|V_ub/V_cb\| | 0.0359 – 0.0519 | 0.0892 ± 0.0026 | **outside by 14σ** |
| \|V_td/V_ts\| | 0.2274 – 0.2328 | 0.207 ± 0.003 | **outside by 5σ** |
| J | −3.55 – 3.55 × 10⁻⁴ | 3.12 × 10⁻⁵ | inside |

**Conclusion.** With nothing tuned, the quark masses in the six-zero texture reproduce the
Cabibbo angle, |V_ub| and the size of CP violation, but for no value of the phases do they
reproduce |V_cb|. The texture is excluded. This agrees with the literature, where the
six-zero Fritzsch texture is excluded by the heavy top quark.

**Part C: every texture-zero pattern that makes a prediction**

Part B tests one guess about the shape of the mass matrices. Part C tests all of them.
Each sector is a Hermitian matrix (always possible by right-handed rotations, which leave
the CKM matrix unchanged), and a symmetric off-diagonal pair counts as one zero.

* **Counting.** A sector with 3 zeros has its 3 entries fixed exactly by its 3 masses. A
  sector with 2 zeros keeps one free entry. Add the 2 phases between the sectors, plus a
  phase inside any sector whose three off-diagonals are all nonzero. The data are 4 numbers
  (|V_us|, |V_cb|, |V_ub|, J), so *predictions = 4 − unknowns*. Only pairs with five or six
  zeros predict anything.
* **Solving.** With no loop phase, the squared off-diagonal entries enter the trace, the
  sum of the 2×2 minors and the determinant linearly. Each sector is therefore solved
  exactly (linear algebra plus at most a cubic), with every sign assignment of the
  eigenvalues and every branch. One-parameter families are found on their exact intervals.
* **Testing, without fitting.** (1) The band test: for fixed rotations, each
  |V_ij| = |c₀ + c₁e^{iσ} + c₂e^{iτ}| sweeps exactly [max(0, 2 max|c| − Σ|c|), Σ|c|] over the
  phases. If a measurement lies outside that band at every value of the free entry, the
  pattern is excluded. (2) Otherwise, the joint test asks whether *any* point of the unknowns
  reproduces all four data at once. It converts the smallest χ² into a p-value with
  (predictions) degrees of freedom. The point found is never reported or used. It only
  decides survival, at the 3σ level.

Result: the 1,000 ordered pairs fall into 188 classes. 64 cannot give three real nonzero
masses, 41 keep a phase inside a sector and predict nothing, and **83 are tested. 82 are
excluded at every scale, and one survives:**

```
M_u = | 0 0 X |      M_d = | 0 X 0 |      chi^2 = 0.27 to 0.40 for 1 dof (0.5 to 0.6 sigma)
      | 0 X X |            | X 0 X |      at m_t(m_t) and at M_S
      | X X X |            | 0 X X |
```

The down sector is Fritzsch's. The up sector has five-zero structure, the kind of pattern
classified by Ramond, Roberts and Ross (1993). Every six-zero pattern is excluded,
Fritzsch's at 31σ or more.

**The exclusions are proved, not just searched** (`python3 production_v2_2.py --certify`, about
ten minutes on four cores; the report of that run is
[results/production_v2_2_certified.txt](results/production_v2_2_certified.txt)). The searches
above sample the parameter space; a certificate covers all of it (every point along every
family, both phases) with cells and proves for each that no point in it can fit. Along a
family the matrix entries are rational functions of the free entry with exact ranges, and the
eigenvalues never change, so eigenvector perturbation bounds turn the entry ranges into rigorous
bounds on every CKM element. **80 of the 82 exclusions are proved at m_t(m_t).** The two that are
not, 00X/0XX/XXX with 00X/0XX/XX0 and its mirror (excluded at 14σ and 17σ by the joint fit),
remain numerical: their certificates need finer cells than the budget allows. The survival
needs no certificate, since the search exhibits a point that fits.

**What the survivor predicts.** |V_us|, |V_cb| and |V_ub| fix its three unknowns at isolated
points; each then predicts |J| and |V_td/V_ts|, which the survey never used:

| at m_t(m_t) | \|J\| | \|V_td/V_ts\| |
|---|---|---|
| solution 1 | 2.90 ± 0.12 × 10⁻⁵ (−1.2σ) | 0.1966 ± 0.0030 (−2.4σ) |
| solution 2 | 3.23 ± 0.13 × 10⁻⁵ (+0.6σ) | 0.2751 ± 0.0034 (+14.5σ) |
| measured | 3.12 ± 0.13 × 10⁻⁵ | 0.207 ± 0.0032 |

Solution 2 is excluded by |V_td/V_ts|. Solution 1 is 2.2σ from both measurements together at
m_t(m_t) (1.4σ at M_S): the pattern survives, with a sharp prediction that a better measurement
of |V_td/V_ts| or J can test. (The PDG fit behind the measured moduli and J includes B-mixing
data, so the |V_td/V_ts| test is not fully independent of them.)

**Part D: what 3-3-1 says about the mass matrices**

The script derives the 3-3-1 charges from Q = T₃ + βT₈ + X, for β = −1/√3 and +1/√3, and
checks that the anomalies cancel. It then finds every gauge-invariant Yukawa operator.

* Every entry of both quark mass matrices is allowed. Rows 1 and 2 (the antitriplet
  families) get one vev and row 3 (the triplet family) gets another:
  M = diag(v_A, v_A, v_B) × (free Yukawas). **The gauge symmetry forces no texture zero, so
  3-3-1 by itself cannot rescue or select a pattern.** Zeros need an extra symmetry.
* The left-handed families split into gauge blocks {1, 2} and {3}. Only 2 of the 6 index
  permutations remain basis changes. The surviving class therefore becomes **3 distinct
  3-3-1 hypotheses**, which differ in which index is the triplet family. They give the same
  CKM matrix but different flavour-changing Z′ couplings, and that is what would tell them
  apart.

**Part E: can a flavour symmetry produce the survivor inside 3-3-1?**

The search covers abelian symmetries Z_N: each field gets a charge mod N, and a Yukawa
entry survives only if its charges sum to 0. Every abelian group is a product of such
factors, so scanning Z_N covers the abelian case. Everything is done for both β = ±1/√3.

* **E1, minimal scalars: no.** Each row of each mass matrix gets its mass from one scalar.
  The script computes that the down-minus-up scalar charge is the same for all three rows.
  So any abelian symmetry groups the rows in the same way in both sectors, and the CKM
  matrix then falls apart into blocks. An exhaustive scan of Z_2 to Z_6 confirms it: of
  50,364 realizable pattern pairs, **none** has a texture zero and three-family mixing.
* **E2, Hermiticity: impossible.** The survivor's one prediction relies on Hermitian
  matrices (M₁₂ = M₂₁* and so on). A symmetry would have to map the left-handed quarks
  (SU(3)_L triplets and antitriplets) onto the right-handed ones (singlets). No symmetry that
  commutes with SU(3)_L can do that.
* **E3, extra scalars: the zeros, but no prediction.** With extra copies of the two
  mass-giving scalars, **Z_6 with 6 scalar triplets** (4 more than minimal 3-3-1) gives
  exactly the survivor's zeros, in each of its three 3-3-1 placements. The charges are in
  the output, and the script re-derives the pattern from them. No Z_N with N ≤ 6 does it with
  fewer triplets. But the matrices are then general complex matrices: 11 magnitudes and 3
  phases, so 14 parameters for 10 observables and **−4 predictions**.

**Conclusion: no flavour symmetry inside 3-3-1 produces the survivor as a predictive
model.** Its prediction needs Hermitian mass matrices. That takes a symmetry exchanging left-
and right-handed quarks, so the gauge group must treat them alike: a left-right extension,
outside 3-3-1.

**Part F: does ANY texture of general mass matrices predict the CKM matrix?**

Inside 3-3-1 a symmetry can only put zeros into general (non-Hermitian) matrices. Part F
therefore checks every zero pattern of two general 3×3 matrices: 247² = 61,009 ordered pairs,
or 497 classes. The number of physical parameters of a pattern is the rank of the Jacobian of
10 weak-basis invariants of H = MM† (tr H, tr H², det H in each sector, and tr(H_u^a H_d^b)
for a, b = 1, 2), with respect to the entries. Every count is **proved**, not sampled:

* *Lower bound.* At integer points everything is an integer, and the elimination runs modulo
  a 61-bit prime. The rank found there can only be at or below the generic rank, and since 10
  is the largest possible rank, rank 10 at any point proves it.
* *Upper bound.* Unitary weak-basis transformations that keep every zero a zero (rephasings,
  and rotations of rows or columns with equal supports) leave all 10 invariants unchanged, so
  their tangent vectors are in the Jacobian's kernel. The rank is at most the number of real
  entries minus theirs. For all 472 candidates the two bounds meet.
* *CP.* J ∝ Im det[H_u, H_d]. A nonzero value at an integer point proves CP violation is
  possible; otherwise the polynomial is expanded symbolically, and an empty expansion proves
  J ≡ 0.

| Classes | Outcome |
|---|---|
| 19 | cannot mix all three families (structural: the CKM matrix splits into blocks) |
| 6 | no phase left after rephasing, so J = 0 |
| 470 | exactly 10 physical parameters for 10 observables: **no prediction** |
| 2 | rank 8 (bounds meet), but J ≡ 0 (symbolic expansion): excluded |
| **0** | **predict anything and allow CP violation** |

Scope: "no prediction" means no equality among the observables. A rank-10 pattern can still
be unable to reach the measured values (an inequality); Part F does not test that.

**Part G: other gauge frameworks.** 3-3-1 is not essential to the algorithm, so the script
asks the same question of the Standard Model and of left-right symmetric models.

* *Standard Model, any number of Higgs doublets:* an abelian symmetry makes zeros in general
  matrices, and Part F shows none of those predicts anything.
* *Left-right symmetric with parity:* the Yukawa matrices are Hermitian. But every bidoublet
  feeds both sectors through its two vevs, so the zeros sit in the same places in up and
  down ("parallel" textures). Part C tested all 3 parallel Hermitian classes that predict
  anything: all are excluded, at 31σ or more.

**Closure.** With abelian flavour symmetries and any number of scalars, in the Standard Model,
in left-right models and in 3-3-1, the quark sector closes with **10 measured inputs: 6 masses
and 4 CKM parameters**. Texture zeros calculate no CKM number. Calculating them needs
relations between nonzero entries (non-abelian flavour symmetries or grand unification),
which the script does not search.

**Part H: where quantum theory and gravity meet**

This part is a workshop in the spirit of a search for a theory of everything. It is built only
from established physics, and every apparent pattern carries its status. Everything follows
from G, ħ, c and k_B plus measured masses. The one exception is labelled: the one-loop
coefficient 41/(10π), quoted from Bjerrum-Bohr, Donoghue and Holstein 2003.

| | Result |
|---|---|
| H1 Planck units | l_P = 1.616×10⁻³⁵ m, E_P = 1.221×10¹⁹ GeV |
| H2 Quantum correction to Newton's law | Sun–Earth: 1.5×10⁻⁹² (the relativistic term is 3.0×10⁻⁸); for protons it overtakes the relativistic term below 0.22 Compton lengths; the effective theory ends at 1.14 l_P |
| H3 Black holes | the Sun: T_H = 6.2×10⁻⁸ K; the hole that evaporates in exactly the Part A age has 1.73×10¹¹ kg; de Sitter horizon: 2.2×10⁻³⁰ K, 3.3×10¹²² k_B |
| H4 Unruh effect | 4.0×10⁻²⁰ K at Earth's g |
| H5 Smallest mass gravity can ever entangle | (πħ²/(G c t₀))^(1/3) = 89 MeV/c² (0.095 m_p): maximal entanglement within the age of the universe at the closest allowed separation, the Compton wavelength. Zero if gravity is classical: the open test |
| H6 Why gravity is weak | the proton mass comes from Λ_QCD = 0.226 GeV, set by logarithmic running: ln(M_P/Λ) = 45.4 |
| H7 Large numbers | each one labelled as identity, known mechanism, measured input, or open |
| H8 Resistance | α = Z₀/(2R_K): the vacuum's impedance (376.73 Ω) over twice the quantum Hall step (25,813 Ω). Gravity built the same way, Z_G = 4πG/c, gives α_G(m) = Z_G m²/(2h) = (m/M_P)²: 1 at the Planck mass, α at the Stoney mass 1.86×10⁻⁹ kg. Spacetime's stiffness c⁴/(8πG) = 4.8×10⁴² N; a black hole's horizon has surface resistance Z₀ (membrane paradigm) |
| H9 Induced gravity (bottom up) | Sakharov 1967: one loop of every field makes spacetime stiff, 1/G = N_eff Λ²/(12π) with N_eff = N_scalar + N_Weyl − 4 N_vector. The Standard Model gives N_eff = 4 + 45 − 48 = 1, so the measured G needs Λ = 6.1 M_P (3.1 M_P with right-handed neutrinos; a conformally coupled Higgs gives the wrong sign). The same loops give a vacuum energy 10¹²⁵ times the measured one |

The pattern that emerges is that two famous "coincidences" are exact identities:
α_G = (m_p/M_P)², and S_dS · ρ_Λ/ρ_Planck = 3/8. So the 10¹²² entropy and the 10⁻¹²³
vacuum energy are one fact. The weakness of gravity for a proton has a known cause,
logarithmic running. What remains open: α, the Yukawa couplings, ρ_Λ, and whether gravity
carries entanglement (H5), which is the measurement that would decide whether gravity is quantum.

H8 restates each interaction's strength as a resistance ratio, as the Energy Resistance Principle of the
earlier STUR v7 framework first proposed. For electromagnetism, the vacuum's impedance
over twice the quantum of resistance is α exactly (an identity since the 2019 SI). Gravity's version is not one
number, because its charge is the mass: spacetime's resistance matches the quantum's at the Planck mass, which is
where a quantum theory of gravity becomes unavoidable. These are identities among measured constants; they locate
the Planck scale but do not derive G, α or any mass.

H9 tries the other direction: build spacetime's stiffness from the quantum fields, as Sakharov proposed. Scalars and
fermions stiffen spacetime and gauge fields soften it; in the Standard Model they nearly cancel, leaving one unit.
Reproducing the measured G then needs the fields to hold up to about six Planck masses. So G is traded for a cutoff,
not derived, and the coefficient depends on how the loops are cut off. The same loops give a vacuum energy 10¹²⁵
times too large: making spacetime stiff from the bottom up and the cosmological-constant problem are one calculation.

A coincidence to watch: the smallest mass gravity can entangle within the age of the universe
(H5) is 0.64 m_π. It is the same combination of ħ, G, c and the Hubble time as Weinberg's 1972
large-number relation for the pion mass (0.43 m_π with H₀). The two agree in order of
magnitude, and no mechanism is known.

**Part I: can α be calculated from the other numbers?**

No accepted theory derives α. Grand unification is the one established framework that
relates it to other measured numbers. If the three gauge couplings meet at one scale,
1/α(M_Z) follows from α_s(M_Z) and sin²θ̂_W(M_Z) (PDG 2024: 0.23129 ± 0.00004) alone. The
script solves for that α. It runs the couplings at one and two loops, with coefficients computed
from the field content and checked against the textbook matrices.

| Content | 1/α(M_Z), 2-loop |
|---|---|
| Standard Model only | 81.8 (−36%: the SM couplings do not meet) |
| MSSM, superpartners at M_Z | 139.6 |
| MSSM, superpartners at 3 TeV | 127.4 |
| MSSM, superpartners at 10⁷ GeV | 98.7 |
| **measured** | **127.951 ± 0.009** |

So α is not calculated. Unification turns it into a function of one unknown, the superpartner
scale M_S. Read the other way, the measured α points to **M_S ≈ 2.5 TeV** (1.9–3.3 TeV from the
α_s and sin²θ_W errors), before the unknown threshold corrections. The closed formulas proposed
for 1/α (Eddington, Wyler, 4π³+π²+π) are all excluded by thousands of standard deviations or more.

**Part J: can the Yukawa couplings be calculated from the other numbers?**

No accepted theory gives them. Two established ideas relate them, and both are tested with
all scales taken from Part I:

* **Quark/lepton ratios from grand unification** (group theory). Minimal SU(5)'s
  m_s/m_d = m_μ/m_e (= 210.6) is off by 558σ. Georgi–Jarlskog's m_s/m_d = m_μ/(9m_e)
  (= 23.4) is off by 10σ from the measured 19.9 ± 0.3.
* **b–τ unification** (y_b = y_τ at unification). In the SM the ratio is 0.69 where g₁ = g₂
  and 0.58 at M_Planck. In the MSSM (M_S = 2.54 TeV, M_GUT = 1.15×10¹⁶ GeV from Part I, tan β
  scanned over its perturbative range) it is 0.77–0.86. It reaches 1 only at tan β = 1.33,
  where y_t(M_GUT) = 2.8, at the edge of perturbation theory.
* **The top quasi-fixed point.** In the SM, a large top coupling at M_Planck runs to
  m_t(m_t) = 217–220 GeV, against a measured 162.8. In the MSSM the measured top mass needs
  tan β = 1.31–1.38.

So no Yukawa coupling is calculated. In the MSSM, b–τ unification and the top fixed point
point to the same narrow region, tan β ≈ 1.3–1.4. That is one number, not a calculation of the
Yukawas. Part K tests it against the Higgs mass.

**Part K: the Higgs mass in the MSSM, from the scales of Parts I and J**

In the MSSM the Higgs self-coupling is not a free parameter: at M_S it is fixed by the gauge
couplings, tan β and the stop mixing X_t. The script matches λ(M_S) = (g² + g′²)/4 · cos²2β plus the
one-loop stop threshold (3y_t⁴/8π²)·X²(1 − X²/12), runs λ down to m_t in the SM, and takes
m_h = √λ · v. M_S (1.9–3.3 TeV) comes from Part I and tan β (1.31–1.38) from Part J. X_t is unknown,
so it is scanned. The threshold is largest at X_t² = 6 M_S², which gives an upper bound that holds
for every mixing.

| | Result |
|---|---|
| m_h, no stop mixing | 82–89 GeV |
| m_h, maximal mixing (upper bound) | **≤ 102.9 GeV** |
| measured | 125.20 ± 0.11 GeV |
| M_S that 125.2 GeV would need (tan β = 1.38, maximal mixing) | 1.3 × 10⁷ GeV, 8.6 e-folds above Part I |

The missing two-loop and pole-mass corrections are a few GeV in the literature, which leaves a
21 GeV gap. So the minimal MSSM with one superpartner scale cannot satisfy all four at once:
gauge unification at the measured α, b–τ unification, the top fixed point and the Higgs mass.
The route is excluded, with no free parameter adjusted.

**Part L: Standard Model criticality, the Higgs mass from one condition at the Planck scale**

If nothing new enters below the Planck scale, the Higgs self-coupling can be fixed there:
λ(M_P) = 0 (Froggatt–Nielsen 1996, Shaposhnikov–Wetterich 2010). Running it down with the
measured top mass and α_s predicts M_h, with no free parameter and no new particle.

* **Running:** one, two and three loops. The two-loop gauge b_ij come from the field content; the
  two-loop y_t and λ terms and all three-loop terms (plus the four-loop pure-QCD term of g₃) are
  quoted from Buttazzo et al. 2013, appendix B, read from the paper's LaTeX source. A self-check
  runs their own couplings at M_t to the Planck scale: three-loop running reproduces their printed
  Planck-scale values to 6 × 10⁻⁵, two-loop running misses by 8 × 10⁻⁴.
* **QCD** (shared with every part): α_s and the quark masses run at four loops (β₂, β₃, γ₂, γ₃ from
  RunDec), with three-loop decoupling at the c, b and t thresholds (Chetyrkin–Kniehl–Steinhauser),
  inverted exactly going up, and the top pole/MS-bar conversion at four loops (Melnikov–van
  Ritbergen; Marquard et al. 2015). Self-checks reproduce RunDec's α_s(M_b) = 0.2169467 and its
  α_s(1 GeV) at three and four loops, and Chetyrkin's numerical γ_m coefficient by coefficient.
* **Matching** to the pole masses M_h, M_t, M_W, M_Z and to G_F: one loop at μ = m_t(m_t) (their
  appendix A, Passarino–Veltman functions in closed form, checked against quadrature and against
  the one-loop RGE); two loops at μ = M_t (their interpolations of λ⁽²⁾ and of the electroweak
  parts of y_t⁽²⁾); three loops, its leading QCD part: λ⁽³⁾ at O(α_s² y_t⁴) (their footnote, from
  Martin 2013) and the pure-QCD y_t to four loops. With QCD at three loops, their inputs give
  their λ(M_t) and y_t(M_t) (0.12605 against 0.12604, 0.93689 against 0.93690).
* **Anchored to SMDR** (Martin–Robertson 2019), the most complete public matching: full two loops
  plus the leading three-loop terms, including the electroweak and mixed ones this script cannot
  transcribe. At SMDR's reference point the script's own couplings differ from SMDR's by
  −2.3 × 10⁻⁴ (λ) and −1.9 × 10⁻⁴ (y_t), inside Buttazzo et al.'s theory errors (a self-check);
  those differences are added at M_t, and the script's matching carries them to the measured
  inputs. The anchored M_h differs from the script's own by about a MeV.

| λ(M_P) = 0 (QCD at four loops unless noted) | M_h (GeV) |
|---|---|
| one-loop running, tree matching | 133.40 |
| two-loop running, one-loop matching | 127.58 |
| three-loop running, two-loop matching | 128.27 |
| three-loop running, two-loop matching, QCD at three loops (Buttazzo et al.'s order) | 128.67 |
| Buttazzo et al.'s own λ(M_Pl), solved at this script's M_t and α_s | 128.68 |
| three-loop running, three-loop matching (this script's own) | 128.34 |
| **three-loop running, matching anchored to SMDR** | **128.34 ± 0.95** (M_t, α_s, M_W errors) |
| measured | 125.20 ± 0.11 |

The last order of each ingredient moves the prediction by −0.23 GeV (three-loop running), +0.07
GeV (three-loop matching) and −0.40 GeV (four-loop QCD: running, decoupling and the top mass).
The gap is 3.1 GeV: 3.3σ on the input errors, 2.95σ once those last-order shifts are counted as
theory errors (Part M). The measured Higgs mass puts λ(M_P) at −0.0098, turning negative at
6 × 10¹⁰ GeV: the Standard Model sits just on the unstable side. Both Planck-scale conditions
together (λ = β_λ = 0, at two loops) give M_h = 130.7 GeV and M_t = 174.3 GeV. Not included: the
electroweak and mixed three-loop thresholds, and four-loop running beyond pure QCD.

**Part L2: how hard the Higgs resists tunnelling.** Where λ < 0 our vacuum can decay by nucleating a
bubble of the lower state. The bounce of V = λh⁴/4 (Fubini 1976) has action S = 8π²/(3|λ|) at every
size R; the running λ(1/R), from Part L, picks the size, and gravity adds its own resistance,
ΔS = 256π³/(45 (R M̄_P)² λ²) for a minimally coupled Higgs (Isidori, Rychkov, Strumia, Tetradis 2008).
A self-check integrates the bounce's action and tests its field equation.

| | most likely bubble, 1/R | action S | chance it has happened in our past light cone | lifetime |
|---|---|---|---|---|
| without gravity | 5.5 × 10¹⁷ GeV | 2603 | 10⁻⁸⁹² | 10²³³ years |
| **with gravity** | 1.0 × 10¹⁶ GeV | **2738** | **10⁻⁹⁵⁸** | **10²⁵⁰ years** |

The top mass moves the lifetime from 10³²⁴ (−1σ) to 10²⁰⁰ years (+1σ), α_s from 10¹⁹¹ to 10³⁴⁴. So the
vacuum is metastable: not the lowest state, but its resistance to tunnelling is overwhelming. Gravity
suppresses Planck-size bubbles and adds about 135 to the action. The full next-to-leading-order result
(Andreassen, Frost, Schwartz 2018) is 10¹⁶¹ years for a top mass of 173.1 GeV, half a GeV heavier than
today's average, which the +1σ row here approaches; this script leaves out the one-loop prefactor.

All scales come from the algorithm. Parts B and C run at m_t(m_t) and at Part I's M_S. Part J
uses Part I's M_GUT and Part H's M_Planck. Part K uses Part I's M_S and Part J's tan β. The tan β range and the "large" top coupling come
from the perturbativity limit √(4π). The only numbers not produced by the algorithm are the
measured inputs, the numerical settings, the quoted coefficient 41/(10π), the quoted two-loop
y_t and λ coefficients and one-loop matching formulas of Part L, and the `LITERATURE` table
(three-loop running and matching, four-loop QCD), each checked by a self-check.

**Part N: can the quark and lepton masses be calculated? Closed mass formulas**

Part J tests what grand unification relates. What is left are closed formulas for the masses
themselves, tested the way Part I tests closed formulas for 1/α. The best known is Koide's (1982),
Q = (m₁ + m₂ + m₃)/(√m₁ + √m₂ + √m₃)² = 2/3, which no accepted theory derives. A relation among
masses needs a scale, so it is tested at the pole masses, at the running masses, and for the quarks:

| Masses | Q | Off 2/3 by |
|---|---|---|
| charged leptons, pole | 0.6666645 ± 0.0000051 | 0.4σ |
| charged leptons, MS-bar at M_Z (one-loop QED) | 0.66781 | 225σ |
| up quarks at m_t(m_t) | 0.888 | 289σ |
| down quarks at m_t(m_t) | 0.747 | 99σ |

Q = 2/3 at pole masses gives m_τ = 1776.97 MeV (measured 1776.93 ± 0.09). But running the
masses to M_Z, where they are couplings, moves Q by 225 times its error. A relation that holds only
for pole masses has no known mechanism: a coincidence to watch. No mass is calculated.

**Part O: the strong CP angle θ̄**

QCD allows a term θ G G̃ that violates P and CP; only θ̄ = θ − arg det(M_u M_d) is physical, and
the Standard Model gives it no value.

* **O1, the bound.** θ̄ makes a CP-odd pion–nucleon coupling, fixed at leading order by the strong
  part of m_n − m_p: ḡ₀ = δm_N m* θ̄/(m̄ ε) (de Vries, Mereghetti, Walker-Loud 2015). The pion loop
  (Crewther, Di Vecchia, Veneziano, Witten 1979) gives d_n = e g_πNN [ḡ₀/(2F_π)] ln(m_N/m_π)/(4π² m_N),
  with g_πNN = g_A m_N/F_π (Goldberger–Treiman). From the inputs: ḡ₀/(2F_π) = (15.5 ± 1.4)×10⁻³ θ̄
  (their published value: 15.5 ± 2.5) and d_n = (2.05 ± 0.18)×10⁻¹⁶ θ̄ e cm, between the QCD sum rules
  (2.4 ± 1.0) and lattice QCD (1.52 ± 0.71). With |d_n| < 1.8×10⁻²⁶ e cm: **|θ̄| < 8.8×10⁻¹¹**
  (2.2×10⁻¹⁰ with the weakest coefficient).
* **O2, the explanations.** A massless up quark is excluded: m_u is 31σ from zero. The axion makes
  θ̄ relax to zero but adds a scale f_a: m_a f_a = √z/(1+z) m_π F_π gives m_a = 5.77 ± 0.05 μeV ×
  (10¹² GeV/f_a) at leading order (NLO: 5.69 ± 0.05), so m_a = 0.5 neV at Part I's M_GUT. Parity:
  Hermitian mass matrices have real determinants, so arg det is 0 or π, and flipping a sector's sign
  (which V cannot see) always reaches θ̄ = 0 at tree level. The Part C survivor is checked. But
  Hermiticity needs left-right parity (Part E), whose textures Part G excludes.
* **O3, the SM's own CP violation.** It reaches θ̄ only through Im det[H_u, H_d] = 2J Π(y²
  differences), about 3×10⁻²⁴ at m_t(m_t), and first diverges at seven loops (Ellis–Gaillard).

θ̄ is bounded, not calculated: every explanation adds an unmeasured number or a symmetry whose
predictive textures are excluded.

**Part P: neutrino masses and mixing**

NuFIT 6.0 gives the mass-squared differences and the PMNS matrix. Not measured: the lightest mass
m₀, the ordering, two Majorana phases, and the origin of the masses. Each unknown is scanned.

| | Normal ordering | Inverted ordering |
|---|---|---|
| smallest Σm_ν (m₀ = 0) | 58.8 ± 0.2 meV | 98.9 ± 0.4 meV |
| vs Planck 2018 (< 120 meV) | allowed, m₀ < 30 meV | allowed, m₀ < 16 meV |
| vs DESI DR2 + CMB (< 64 meV) | allowed, m₀ < 4.1 meV | **excluded at 95%** |
| m_β at m₀ = 0 (KATRIN: < 450 meV) | 8.8 meV | 48.8 meV |
| m_ββ band at m₀ = 0 (Majorana phases scanned) | 1.5 – 3.7 meV, can vanish for m₀ = 2.3–6.5 meV | 18.2 – 48.2 meV, a floor |

The m_ββ band over the phases is exact, [max(0, 2 max c − Σc), Σc] with c_i = |U_ei|² m_i, the same
band as Part C's. KamLAND-Zen's 28–122 meV does not yet reach the inverted floor. Ω_ν h² follows
from T_CMB (Σm_ν = 94.1 eV for Ω_ν h² = 1): 0.4% of Ω_m at the normal minimum.

**Mixing patterns from discrete flavour symmetries**, tested like Part C's textures. The fixed
patterns (tribimaximal, bimaximal, two golden-ratio forms, hexagonal) predict θ₁₃ = 0 and are
excluded at 39σ. The corrected patterns TM1 and TM2 keep one column of the tribimaximal matrix and
add an angle and a phase; θ₁₃ and θ₂₃ fix those two unknowns exactly, so each predicts θ₁₂ and δ:

| | sin²θ₁₂ | δ (two solutions) | Verdict |
|---|---|---|---|
| TM1 (normal) | 0.3182 ± 0.0004 (+0.9σ) | 262° or 98° | survives |
| TM2 (normal) | 0.3409 ± 0.0002 (+2.9σ) | 286° or 74° | survives, just |
| measured | 0.308 ± 0.012 | 212 (+26 −41)° | |

TM1 reproduces the published sum rule for cos δ to 10⁻⁶ (a test). Quark–lepton complementarity,
θ₁₂ + θ_C = 45°, is off by 2.4σ.

**Where the masses come from.** In a seesaw, m = y²v²/(2M): with the heaviest mass of 50 meV,
M = 6×10¹⁴ GeV for y = 1 and at most 7.6×10¹⁵ GeV for a perturbative y, below Part I's M_GUT. Dirac
neutrinos need y_ν ≤ 3×10⁻¹³. This tests Part L: the SM up to M_P holds only if neutrinos are Dirac.

**Part Q: proton decay, the direct test of unification**

If the couplings unify (Part I), the SU(5) gauge bosons turn quarks into leptons, and the proton
decays through p → e⁺π⁰. The width (Ellis et al. 2020, minimal SU(5)) takes lattice matrix elements
(Aoki et al. 2017). The operators' running from M_X to M_Z uses exponents −2c_i/b_i built from the
script's own b_i, which a self-check compares with the printed ones. Their QCD running to 2 GeV uses
the script's α_s: A_L = 1.27 at one loop, against 1.247 at two loops (quoted).

| Hypothesis | M_X (GeV) | α_GUT | τ(p → e⁺π⁰) | vs Super-K (> 2.4×10³⁴ yr) |
|---|---|---|---|---|
| MSSM above M_S (Part I) | 1.15×10¹⁶ | 0.0389 | 2.4×10³⁵ yr | allowed, 10× the limit |
| SM, X bosons where g₁ = g₂ | 1.0×10¹³ | 0.0236 | 5×10²³ yr | excluded |

The supersymmetric lifetime agrees with Ellis et al.'s scaling formula to 10% and lies within reach
of Hyper-Kamiokande.

**Dimension five.** In minimal supersymmetric SU(5), the colour-triplet Higgsinos give p → ν̄K⁺
(Hisano, Kobayashi, Kuwahara, Nagata 2013, eqs. 15–49). Every input is taken from earlier stages:

* M_HC = M_GUT, and every superpartner at M_S (Part I); tan β from Part J.
* The Yukawas run in the SM up to M_S and in the MSSM up to M_HC.
* The operators run with the Yukawas above M_S, with the gauge couplings below M_S, and with QCD
  down to 2 GeV.
* The two unknown GUT phases are scanned.

The result is τ = 3×10²⁸ to 7×10²⁹ years over all phases, against Super-K's 5.9×10³³. **Minimal SUSY
SU(5) with one superpartner scale is excluded by proton decay**, as it is by the Higgs mass (Part K).
The limit would need M_HC ≈ 10¹⁸ GeV or superpartners near 200 TeV. The higgsino part reproduces Hisano et
al.'s scaling formula (eq. 19) exactly in form: τ/[sin⁴2β (0.1/Ā_R)² (M_S/100 TeV)² (M_HC/10¹⁶ GeV)²] comes out the
same constant, 1.77×10³⁵ years, at every tan β (to 10⁻¹⁵). The old factor 2.3 against their 4×10³⁵ is 1.65 from the
lattice matrix element (α_p = −0.0144 GeV³ here, Aoki et al. 2017; −0.0112 in their paper) times 1.37 from eq. 19's
one-digit constant and its 2013 quark masses. It was not a bug.

**Part R: what anomaly cancellation fixes (exact)**

A chiral gauge theory is consistent only if its gauge anomalies cancel. These are exact conditions
on the charges, and the one place where the Standard Model's quantum numbers are calculated:

* **Hypercharges.** One family with unknown hypercharges, under [SU(3)]²U(1), [SU(2)]²U(1),
  [gravity]²U(1) and U(1)³, solved exactly in rational arithmetic. Two solutions remain, which are
  the SM's assignment under the two namings of u^c and d^c. A third branch, with Y_Q = 0, also
  cancels, but it allows no Yukawa coupling. Requiring Yukawas gives the SM uniquely.
* **Charge quantization.** It follows: q_u = 2/3, q_d = −1/3, q_e = −1, so the proton plus the
  electron has charge 0, and so does the neutron.
* **Right-handed neutrino.** It reopens one direction: SM + ε(B − L) cancels for every ε. Hydrogen
  stays neutral, but the neutron gets charge ε. A Majorana mass, as in Part P's seesaw, forces ε = 0.
* **Witten's SU(2) anomaly.** There are 4 doublets per family, an even number, so it cancels.
* **3-3-1 (Part D).** [SU(3)_L]³ cancels only if N_f(N_c − 1) = 2N_c·k, so for N_c = 3 the number of
  families is a multiple of 3: 3, 6, 9, and so on. Asymptotic freedom of QCD then leaves **exactly
  three families**, the one free integer of the SM that a gauge theory calculates.
* **The full 3-3-1 set.** With the lepton triplets (ν, e, ℓ₃) (X fixed by Q(ν) = 0; ℓ₃ neutral for β = −1/√3, a
  heavy charged lepton for +1/√3) and the conjugate singlet of every charged component, all six anomalies vanish
  exactly for both embeddings: SU(3)_C³, SU(3)_L³, SU(3)_C²U(1)_X, SU(3)_L²U(1)_X, U(1)_X³ and gravity²U(1)_X.
  Without the leptons SU(3)_L³, SU(3)_L²X and X³ fail.
* **3-3-1 as a gauge theory up to M_P.** Matching 1/α_X = 1/α_Y − β²/α_L at the 3-3-1 scale and running at one
  loop with three scalar triplets, U(1)_X has no Landau pole below M_P for β = −1/√3 (b_X = 26/3) or +1/√3
  (b_X = 14, the pole 1.3 M_P at worst) at any scale. The minimal β = √3 model needs its scale below 3.6 TeV.
  The proton, neutrino and dark sectors need fields or symmetries 3-3-1 does not contain, so it stays off the
  scorecard.

**Part S: the baryon asymmetry**

η_B = n_B/n_γ = (6.116 ± 0.041)×10⁻¹⁰, calculated from Planck's Ω_b h² and T_CMB. Making it needs
Sakharov's three conditions:

* **The Standard Model alone fails two of them.** Sphalerons violate B + L, changing each by
  N_f = 3, and chemical equilibrium gives B = 28/79 (B − L), solved exactly. But for the measured
  Higgs mass the transition is a crossover: the lattice endpoint is 72.4 ± 1.7 GeV, 31σ below
  125.2. And the CKM CP violation at T_c, J Π(m²_i − m²_j)/T_c¹², is 4×10⁻²⁴, 14 orders too small.
* **Leptogenesis works, at a price.** The seesaw of Part P gives η_B = c_sph (3/4)(g*_s,0/g*) ε₁κ.
  Every factor follows from the field content: c_sph = 28/79, g* = 108.5, g*_s,0 = 43/11, so the
  prefactor is 0.96×10⁻², Buchmüller–Di Bari–Plümacher's value, reproduced. The SM bound on the CP
  asymmetry, |ε₁| ≤ 3M₁(m₃ − m₁)/(16π⟨H⟩²) (their eq. 31; Davidson–Ibarra write the MSSM form, which
  is twice as large), needs M₁ ≥ 6.5×10⁸ GeV at full efficiency (they find 6.6×10⁸).
* **The efficiency is calculated.** κ_f = 2/(K z_B)(1 − e^{−K z_B/2}) with K = m̃₁/m_*, where
  m_* = 1.07 meV follows from g* and M_P, and z_B solves their freeze-out equation exactly (eqs. 22,
  59). Over the natural range m_sol ≤ m̃₁ ≤ m_atm, κ_f runs from 0.043 to 0.005, so **M₁ ≥ 1.5×10¹⁰
  to 1.3×10¹¹ GeV**. All of that is inside Part P's seesaw window. Each SO(10) chain allows M₁ up to
  2√(4π) M_I/g_R (its M_I is the W_R mass g_R v_R, and M_N = 2f v_R with a perturbative f), the same
  ceiling Parts T7 and Y4 use: for the left-right chain 12.6 M_I = 3.7×10¹⁰ GeV, which covers the
  natural range (Part Y4's fits put M₁ at 5×10⁹–1.7×10¹⁰ GeV). Part L's SM up to M_P, which needs
  Dirac neutrinos, has no such mechanism.

**Part T: SO(10)**

SO(10) puts a whole family, with a right-handed neutrino, into one 16.

* **Group theory (exact).** Gauging B − L is anomaly-free only with ν^c: without it, [gravity]²(B−L)
  and (B−L)³ are −1. Over a complete 16, sin²θ_W = Tr T₃²/Tr Q² = 3/8 at unification, and
  Tr T₃²/Tr Y² = 3/5, the hypercharge normalization the script uses throughout, now derived.
* **Minimal Yukawas** (one 10_H) make the three sectors' mass ratios equal and V = 1. At M_S,
  (m_s/m_b)/(m_c/m_t) is far from 1: excluded. With a 126_H each sector gets its own matrix,
  which has enough parameters to fit the data but predicts nothing (Part F).
* **t–b–τ unification** in the MSSM (Part I's scales) needs y_t = y_b at large tan β, where
  y_b/y_τ ≈ 0.78. That requires a supersymmetric threshold correction of about +28% to m_b,
  which depends on the unknown spectrum: a trade, not a test.
* **Non-supersymmetric SO(10) through Pati–Salam** SU(4)×SU(2)_L×SU(2)_R. The b_i come from the
  field content: (−23/3, −3, 11/3). The three measured couplings then fix the three unknowns
  exactly, through a linear system at one loop: **M_I = 5.5×10¹¹ GeV, M_GUT = 1.1×10¹⁶ GeV,
  1/α_GUT = 45.7.** With Part Q's formula the proton lives about 4×10³⁵ years, which passes
  Super-K. M_I, where B − L breaks and the right-handed neutrinos get their mass, falls inside the
  window leptogenesis needs (Part S). This one chain joins Parts I, P, Q and S without
  supersymmetry. It still predicts nothing, since three couplings fix three unknowns, and two-loop
  running and the thresholds decide whether it holds. In this picture Part L's SM runs only up to
  M_I.

**Part T5: every minimal SO(10) chain at two loops.** Each chain's one- and two-loop gauge
coefficients come from its field content, using the Machacek–Vaughn formula. The same code
reproduces the SM's textbook matrices exactly (a self-check). The SM runs at two loops below M_I.
At two loops the matching carries the heavy vector bosons' MS-bar constant, which has no unknown:
1/α_i(low) = 1/α_i(high) − T_i/12π with T_i the broken generators' Dynkin index (= C₂(SO(10)) − C₂(H_i) at M_GUT,
the W_R and leptoquarks at M_I; Langacker–Polonsky eq. 12, C¹ = 1/21; a self-check). It raises every chain's M_I by
about 5% and M_GUT by about 4%. The heavy masses' splittings are Parts T7, T12 and T13. Every chain has exactly as many
unknowns as conditions, so none predicts a coupling; the solution only locates the scales:

| Chain | b (one loop) | M_I, M_GUT (two loops, GeV) | τ(p → e⁺π⁰) | λ(M_I) = 0 gives m_h |
|---|---|---|---|---|
| Pati–Salam | (−23/3, −3, 11/3) | 1.5×10¹¹, 8.4×10¹⁵ | 9.1×10³⁴ yr | 125.6 GeV |
| Pati–Salam + D-parity | (−14/3, 11/3, 11/3) | 4.6×10¹³, 8.8×10¹⁴ | 1.2×10³¹ yr: **excluded** | 127.4 GeV |
| SU(3)×SU(2)²×U(1)_{B−L} | (−7, −3, −7/3, 11/2) | 2.9×10⁹, 1.6×10¹⁶ | 1.2×10³⁶ yr | 123.4 GeV |
| same + D-parity | (−7, −7/3, −7/3, 7) | 3.2×10¹⁰, 2.4×10¹⁵ | 6.5×10³² yr: **excluded** | 124.9 GeV |

Above M_I the proton-decay operators run with the chain's own gauge group. Their anomalous dimensions are
derived, not transcribed: in Landau gauge the fermion wave functions are not renormalized, and for an operator
(ψψ)(χχ)† only gauge exchanges inside a Lorentz-scalar bilinear count, each 6 T_i·T_j (the value that gives a mass
its −6C₂; T_i·T_j = −(N+1)/2N for ε-contracted SU(N) fundamentals), while left–right exchanges cancel. This
reproduces Ellis et al.'s SM coefficients exactly for both operators (a self-check) and gives −15/2, −9/2, −9/2 g²
for Pati–Salam and −4, −9/2, −9/2, −1/2 g² for the left-right group. Running with the chain's own group shortens
each lifetime by 8–23 % against SM running throughout; no verdict changes.

Proton decay excludes both D-parity chains. Two loops move Pati–Salam's M_I down from 5.5×10¹¹
to 1.5×10¹¹ GeV, and its λ(M_I) = 0 Higgs mass from 126.1 to 125.6 GeV, against 125.20 measured.

**Part T6: what λ(M_I) really is.** The heavy scalar that breaks a chain at M_I shifts the SM
quartic at tree level (Elias-Miró, Espinosa, Giudice, Lee, Strumia 2012, eq. 5):
λ_SM(M_I) = λ_H − λ_HS²/λ_S. The shift is positive and unknown, so λ(M_I) = 0 is not a condition
of the theory. What is fixed is this: the vacuum can be stable only if the SM's λ stays positive up
to M_I, that is, if M_I lies below the scale μ₀ where λ turns negative. For the measured Higgs
mass μ₀ = 6.2×10¹⁰ GeV (2.3×10¹⁰ to 2.0×10¹¹ for M_t ± 1σ). Both left-right chains break below
μ₀, so the threshold can stabilize them. Pati–Salam's M_I = 1.5×10¹¹ lies inside the top-mass
band, so whether it is stable is decided by M_t. The "λ(M_I) = 0" Higgs masses only measure how
close each chain's M_I lies to μ₀: the 125.6 GeV of Pati–Salam is a coincidence of scales, not a
prediction. The scorecard has a vacuum-stability row.

**Part T7: are the chain verdicts robust against thresholds?** The masses of the heavy fields at M_I
and M_GUT are unknown, so each matching condition is shifted by up to ±1 in 1/α. That band is an
assumption: one heavy multiplet with b ≈ 2, a factor e from the matching scale, gives about 0.3.
Every corner is solved at two loops:

| Chain | M_I range (GeV) | τ_p range (yr) | Verdicts that can flip |
|---|---|---|---|
| Pati–Salam | 1.6×10¹⁰ – 1.3×10¹² | 4×10³² – 2×10³⁷ | proton decay, vacuum |
| Pati–Salam + D | 3.0×10¹³ – 7.0×10¹³ | 3×10²⁹ – 6×10³² | none: **robustly excluded** |
| Left-right | 9×10⁷ – 9×10¹⁰ | 3×10³³ – 6×10³⁸ | proton decay, vacuum, leptogenesis |
| Left-right + D | 5×10⁹ – 2×10¹¹ | 6×10³⁰ – 8×10³⁴ | proton decay, vacuum, including its exclusion |

So only Pati–Salam with D-parity is excluded whatever the thresholds. The surviving chains'
verdicts depend on the heavy spectrum, which is what has to be calculated next.

**Part T8: the heavy spectrum, by group theory.** In the Pati–Salam chain a 210 breaks SO(10). The
heavy components of the 210, the 126 and the 10 sit at M_GUT, with masses set by the unknown scalar
potential. Each component shifts the couplings at M_GUT by (b^h/2π) ln(M_h/M_GUT), where b^h follows
from group theory; a self-check confirms that every decomposition adds up to its SO(10) index (1, 35,
56). Two components dominate, both SU(2)_L triplets: the 126's (10,3,1) and the 210's (15,3,1).
Proton decay flips if the (10,3,1) alone is about half as heavy as M_GUT. With all eight masses
anywhere within a factor 10 of M_GUT, M_I spans 10⁷–10¹⁶ GeV and τ_p spans 10²⁷–10⁴³ years.
**In non-supersymmetric SO(10), the heavy spectrum, not the running, decides every verdict.**
Calculating it needs the scalar potential's couplings, which nothing measured fixes.

**Part T9: the 210's own potential.** Four of those masses can be calculated. The 210 is the
antisymmetric tensor φ_ijkl; its potential is built from every invariant (a mass term, one cubic,
four quartics), with the vev on the Pati–Salam singlet. Each multiplet's mass is the curvature
along one representative direction. The construction is checked by the Goldstone theorem: the
eaten (6,2,2) comes out exactly massless for every coupling. The cubic coupling is what splits
(15,3,1) from (15,1,3). The couplings are scanned within a perturbative box (|λ| ≤ 1, |η/v| ≤ 1;
an assumption), and a point counts only if the vacuum is a local minimum and the potential is
bounded below along a fixed set of random directions. Over the viable potentials, with the 126's
and 10's components still at M_GUT:

* proton decay passes for about 74% (median τ_p ≈ 6×10³⁴ years, with SO(10)'s (X′, Y′) vectors);
* M_I has a median near 1.5×10¹¹ GeV, and natural leptogenesis works for nearly all of them;
* the vacuum can be stabilized for about 20%.

The verdicts are now fractions of a calculated parameter space instead of an assumed band.

**Part T10: the 126's masses from its couplings to the 210.** The 126 is the self-dual part of a
complex 5-form. Every invariant bilinear in it (the norm, one cubic, the quartics) becomes a mass
matrix, and the Pati–Salam multiplets are its eigenspaces. A self-check confirms self-duality and
that (10,3,1) and (10̄,1,3) do not mix. Only the cubic coupling, the one odd under D-parity, tells
(10,3,1) from (10̄,1,3). The chain needs (10̄,1,3) light, because its vev breaks Pati–Salam at M_I, and
that gives an exact result: **m²(10,3,1) = 2η₂v**. The dominant multiplet of T8 is set by one
coupling. With the 126's couplings scanned as well, most jointly viable potentials pass proton
decay, put M_I a little lower (median a few ×10¹⁰ GeV, often below the SM instability scale, so
the vacuum can be stabilized), and keep natural leptogenesis. The fractions depend on the scan's
priors, as the report states.

**Part T11: the 10's couplings.** No cubic H H φ exists, because 10×10 = 1 + 45 + 54 holds no 210.
The one quartic that splits the 10 is H_i H_j A_ij with A_ij = φ_iklm φ_jklm, and at the vacuum
A_ij is 6v² on the SO(4) indices and 0 on the SO(6) ones (a self-check). That coupling alone
splits the doublet (1,2,2) from the colour triplet (6,1,1). The cubic H_i Σ_ijklm φ_jklm mixes that
triplet with the 126's own (6,1,1). The light doublet fixes the 10's mass term; that is the
doublet–triplet splitting, a cancellation to (M_I/M_GUT)², assumed as in every SO(10) model. With
the 210's, the 126's and the 10's couplings all scanned, the lighter colour triplet sits near
M_GUT (median about 1.4 M_GUT). Most jointly viable potentials pass proton decay through the gauge
bosons, and most keep natural leptogenesis and a stabilizable vacuum. Not included: proton decay
through the colour triplets' own Yukawa couplings, which needs the Yukawa matrices at M_GUT.

**Part T12: the left-right chain's heavy spectrum.** SO(10) → SU(3) × SU(2)_L × SU(2)_R × U(1)_{B−L} without
D-parity needs the 210 on both of its 3221 singlets: the Pati–Salam singlet (odd under D) and the B − L direction
of its (15,1,1); the (3,2,2) and (3,1,1) are eaten. Every heavy multiplet of the 210, 126 and 10 is listed with
its B − L charge, and a self-check confirms that each decomposition adds up to the SO(10) index under all four
factors. Their threshold responses split cleanly: SU(2)_L-triplet coloured states (the 126's (6,3,1), the 210's
(8,3,1)) lower M_I when heavy, SU(2)_R ones raise it, by up to 1.5 in ln M_I per unit of ln(M_h/M_GUT).

**Part T13: the left-right chain's own potential.** The 210's vev now has both components,
φ = v (cos α e_PS + sin α e_BL). The multiplets are not typed in: in a complex basis every wedge monomial is a weight
vector of the rank-5 Cartan subalgebra, and each 3221 multiplet is found as the vectors its raising operators
annihilate. That separates the 210's two (3,2,2) and two singlets, which come out as 2 × 2 blocks of the Hessian.
Stationarity on the singlet plane fixes μ² and the cubic for scanned quartics and α. The heavy vectors split:
(3,2,2) defines M_GUT, and (3,1,1) is a threshold of its own. The 126's masses come from T10's invariants at the
new vev, with Δ_R light. Self-checks: the decompositions; at α = 0 every mass equals T9's and every 126
coefficient T10's (to 10⁻¹⁵); the eaten (3,2,2) and (3,1,1) are massless at any two-vev vacuum. The 10 follows
T11: H_iH_jA_ij splits it (A = 4 sin²α v² on SO(6), 6 cos²α v² on SO(4)), and the cubic H_iΣ_ijklmφ_jklm mixes its
colour triplet with the 126's (3,1,1) and, through the B − L vev, its doublet with the 126's bidoublet (strength
sin α). One doublet combination is kept light (the doublet–triplet tuning). So the light Higgs is a computed
10–126 mixture (median about a quarter 126), which is what Part Y's sum rule assumes, and the lighter colour triplet
sits near M_GUT. Over the viable 210 + 126 + 10 potentials, proton decay passes about 98% of the time and M_I tends
to fall (median ≈ 9 × 10⁸ GeV).

**Part V: dark matter from the axion**

Until now the dark-matter density was an input. The axion of Part O is produced by misalignment:
it sits frozen at an angle θ_i until 3H = m_a(T), then oscillates and redshifts like matter. The
script calculates this from its ingredients (Di Luzio, Giannotti, Nardi, Visinelli 2020, eqs.
148–169). It takes m_a f_a from Part O, M_P from Part H, g_S today = 43/11 from Part S and T₀ from
T_CMB; the dilute-instanton m_a(T) is quoted. The result reproduces the paper's own eq. 170 to 1.3%
(a self-check). After inflation, misalignment alone gives all of Ω_c h² = 0.1200 at
**f_a = 2.0×10¹¹ GeV, m_a = 28.5 μeV**. If the axion scale is each SO(10) chain's M_I (an
order-of-magnitude identification: f_a = v_PQ/N_DW, with PQ broken alongside B − L):

| Chain | f_a = M_I | m_a | Post-inflation misalignment | Pre-inflation |
|---|---|---|---|---|
| Pati–Salam | 1.5×10¹¹ GeV | 39 μeV | 69% of the dark matter | θ_i = 2.59 gives all |
| Left-right | 2.9×10⁹ GeV | 2.0 meV | 0.7% | impossible (θ_i > π) |

The same identification at the B − L scale SO(10)'s Y₁₂₆ needs for the neutrinos (Part Y4, ~10¹³ GeV)
would overclose post-inflation: until f_a comes from a PQ-charged potential, the dark-matter and
neutrino rows rest on different B − L scales (an open audit finding).

So at the Pati–Salam scale the axion makes about two thirds of the dark matter from misalignment
alone; strings and domain walls, whose yield is not agreed on, only add to it. Unification,
neutrino masses, the strong CP problem and dark matter would then share one scale. At the
left-right scale the axion cannot be the dark matter.

**Part W: the W mass, a test of the Standard Model itself**

Given G_F, α, M_Z, m_t and m_h, the SM fixes M_W through its quantum corrections. The script uses the
full two-loop result in its published parametrization (Awramik, Czakon, Freitas, Weiglein 2004,
accurate to 0.5 MeV) with the PDG's Δα_had⁽⁵⁾ = 0.02783. The Higgs mass is the one Part L
calculates; using the measured one instead moves M_W by +1.4 MeV.

| | M_W (GeV) | pull |
|---|---|---|
| this script (SM) | 80.350 ± 0.004 | |
| PDG 2024 global fit (SM) | 80.353 ± 0.006 | +0.5σ |
| measured, without CDF II | 80.360 ± 0.012 | +0.8σ |
| measured, PDG 2024 average | 80.369 ± 0.013 | +1.4σ |

The effective weak mixing angle of the Z couplings, from the same authors' two-loop parametrization
(2006), comes out at sin²θ_eff = 0.23164 ± 0.00003, against 0.23151 ± 0.00016 (LEP + SLC) and
0.23149 ± 0.00013 (hadron colliders).

The Z line shape, from Freitas's full fermionic two-loop parametrization (2014), with the same inputs and the
fit's maximal deviation in the error:

| | this script (SM) | LEP/SLD (PDG 2024) | pull |
|---|---|---|---|
| Γ_Z (GeV) | 2.49355 ± 0.00050 | 2.4955 ± 0.0023 | +0.8σ |
| σ⁰_had (nb) | 41.4905 ± 0.0048 | 41.4802 ± 0.0325 | −0.3σ |
| R_ℓ | 20.7466 ± 0.0056 | 20.767 ± 0.025 | +0.8σ |
| R_b | 0.21583 ± 0.00002 | 0.21629 ± 0.00066 | +0.7σ |
| R_c | 0.17221 ± 0.00002 | 0.1721 ± 0.0030 | −0.0σ |

The summed partial widths reproduce the separately fitted Γ_Z and R_b within the fit's stated deviations.

The SM prediction agrees with the measurements and reproduces the PDG fit. Because it uses Part L's
Higgs mass, it is the M_W of the SM-to-M_P hypothesis (and the stage is tagged with it); with the measured
m_h it is the low-energy SM's, common to every hypothesis, since the SO(10) chains' heavy states decouple.
The PDG average is also an input of Part L's matching, so only the other two comparisons are independent.

**Part X: closing the loop, cosmology from the particle physics**

Part A takes Ω_m as an input. Here it is built from the rest: Ω_b (measured), the axion at the
M_I of each surviving chain (or, when none survives, of each closest one) by misalignment (Part V) and the
minimal neutrino masses (Part P). Flatness then gives Ω_Λ, and the Friedmann equation gives the age:

| Closest chain | axion share of Ω_c | Ω_m | age | vs Planck's 13.787 Gyr |
|---|---|---|---|---|
| left-right | 0.7% | 0.052 | 21.3 Gyr | **378σ** |
| Pati–Salam | 69% | 0.233 | 15.0 Gyr | **60σ** |
| left-right + D | 12% | 0.081 | 19.4 Gyr | **282σ** |

With all of Ω_c the same code returns Part A's 13.797 Gyr (a self-check). Closing the loop therefore needs
the rest of the dark matter (31% to 99%) from the axion's strings and domain walls, or from a second component.

**Part AA: dark matter beyond the axion, and inflation**

* **No other candidate.** A stable particle needs a symmetry. The 126's vev breaks B − L by two units and leaves
  exactly R = (−1)^{3(B−L)+2s}. All 28 multiplets of the minimal left-right theory (the 16's fermions; the 10's,
  126's and 210's scalars) are R-even, so every new particle can decay to SM ones, and only the axion (0.7% of
  Ω_c by misalignment at the chain's M_I) is a candidate. An R-odd neutral state needs one more multiplet: a scalar
  16 (an inert doublet or singlet) or a fermionic 10, 45, 54, … Its mass would be a new unknown: open.
* **Inflation**, slow roll computed from each potential (the e-fold integral and the ε = 1 endpoint, checked
  against the exact φ² and φ⁴ results), N = 50–60, against Planck's n_s = 0.9649 ± 0.0042 and BICEP/Keck's r < 0.036:

  | Potential | n_s | r | |
  |---|---|---|---|
  | plateau: Higgs, or any scalar with a large ξφ²R | 0.962 – 0.968 | 0.004 – 0.003 | allowed |
  | φ⁴, minimal (a GUT scalar) | 0.941 – 0.951 | 0.31 – 0.26 | excluded |
  | φ², minimal | 0.960 – 0.967 | 0.16 – 0.13 | excluded |

  Higgs inflation needs λ > 0 where its plateau sits, h ~ M_P/√ξ. Part L's λ turns negative at μ₀ = 6 × 10¹⁰ GeV,
  so ξ ≥ (M_P/μ₀)² = 1.5 × 10¹⁵, and the CMB amplitude (λ/ξ² = 4–5 × 10⁻¹⁰) would then need λ ≈ 10²¹. **SM Higgs
  inflation is excluded by the measured masses.** A 210 or 126 direction with its own ξ can inflate on the
  plateau, but ξ is a new unknown, so that is allowed, not predicted.

**Part Y: the SO(10) Yukawa sector, can it give the charged-fermion masses?**

With a 10 and a 126 the Yukawa matrices are symmetric and shared: M_u = a Y₁₀ + b Y₁₂₆,
M_d = c Y₁₀ + d Y₁₂₆ and M_e = c Y₁₀ − 3d Y₁₂₆.

* **Pati–Salam: excluded (exact selection rule).** Between M_I and M_GUT, SU(4) is unbroken and the
  210's vev is a Pati–Salam singlet, so nothing can mix the 10's (1,2,2), an SU(4) singlet, with the
  126's (15,2,2), an SU(4) 15. Part T11's contraction confirms that ⟨210⟩ reaches only the (6,1,1).
  The light Higgs therefore lies in one SU(4) irrep, which gives M_e = M_d (the 10) or M_e = −3M_d
  (the 126) for every generation at once. At M_I the measured ratios are m_e/m_d = 0.36,
  m_μ/m_s = 3.83 and m_τ/m_b = 1.34, which misses 1 by 88σ and 3 by 11σ or more. **The minimal
  Pati–Salam chain cannot give the charged-fermion masses**; it needs more Yukawa structure (a 120,
  or a vev that breaks SU(4) at M_GUT).
* **Left-right chain: reaches them.** There SU(4) breaks at M_GUT, so the doublets can mix, and
  eliminating Y₁₀ and Y₁₂₆ gives the sum rule M_e = c₁M_d + c₂M_u with complex c₁ and c₂. With M_u
  real and diagonal, M_d = ΨVXD_dXVᵀΨ; the up-quark phases Ψ are physical for symmetric Yukawas,
  and leaving them out had made the search fail. A seeded search with structured starts (a
  Georgi–Jarlskog-sized c₁ whose excess in the 33 entry c₂m_t cancels) finds a point that reaches
  all three lepton masses within 0.2%. With 8 unknowns and 3 masses that predicts nothing yet; the
  test is the neutrino sector (Y3, Y4 below). A found point
  proves reachability; some seeds of the search fail to find one, which says nothing against it.

The scorecard now has a fermion-mass row. It moves the surviving chain from Pati–Salam to the
left-right one.

**Closing the algorithm: the neutrino test (Part Y3), the survivor fed back (Part X), the ledger (Part Z)**

* **One running for every coupling.** Every running mass and mixing above m_t(m_t) comes from one engine:
  the gauge couplings with the full 3×3 Yukawa matrices (all generations, the CKM mixing) in the SM, in the
  MSSM above M_S (after y_SM = y_MSSM sin β or cos β) and in a chain's left-right stage above M_I. The MSSM
  matrix RGE is checked against the general superpotential formula written over every component (to 10⁻¹⁶).
  Part J's third-generation right-hand sides are the engine restricted to the third generation (a check, to
  10⁻¹⁶); the light generations and the mixing move its results by 0.03 % (y_t, y_b, y_τ at M_P) and 0.04 %
  (y_b/y_τ at M_GUT in the MSSM). The light-quark ratios now run too (they were held fixed above m_t).
* **Running to the left-right M_GUT.** Between M_I and M_GUT the chain is SU(3) × SU(2)_L × SU(2)_R ×
  U(1)_{B−L} with one bidoublet, −L = Q_L (Y₁Φ + Y₂Φ̃) Q_R + leptons. Its matrix RGE is derived, not quoted:
  the general one-loop formula (Machacek–Vaughn) is written out over every field component, checked on the
  SM's matrix RGE, and fixes the reduced form exactly (a self-check, to 10⁻¹⁶):
  16π² dY₂/dt = 2Y₂Y₂†Y₂ − Y₂Y₁†Y₁ − Y₁Y₁†Y₂ + T Y₂ + 2Tr(3Y₂Y₁† + Y₄Y₃†) Y₁ − gauge. Because u_R and d_R
  share an SU(2)_R doublet, y_t pushes y_b up (+4y_t² in d ln(y_b/y_τ)) where the SM pushes it down. The
  masses and the CKM matrix run in the SM to M_I, are matched symmetrically there (the second doublet's vev
  neglected), and run in the left-right theory to M_GUT, where the four couplings meet (a check).
  (m_b − m_τ)/m_b at M_GUT goes from −0.60 (SM running) to −0.42.
* **Y3: type-II neutrinos.** With type-II seesaw, M_ν ∝ M_d − M_e, so the same unknowns must also give the
  three PMNS angles and Δm²₂₁/Δm²₃₁ (the six quark masses float within their errors: 13 data). They don't:
  the best point misses by about 19σ (sin²θ₂₃ ≈ 0.18). Large atmospheric mixing from M_d − M_e needs b and τ
  to converge at M_GUT (Bajc–Senjanović–Vissani); even with left-right running they don't.
* **Y4: type I, and types I + II.** Type I adds no unknown. The same c₁, c₂ fix the Dirac matrix,
  M_D = M_u + (3 + c₁)/c₂ (M_d − M_e) (a self-check verifies the algebra), and M_R ∝ M_d − M_e, so
  M_ν ∝ M_D (M_d − M_e)⁻¹ M_D. Types I + II add one complex ratio. The right-handed masses follow without any
  vev: M_R,i = s_i(M_d − M_e) · s_max(M_ν matrix)/m₃. The fits also carry the overall phase of M_d against
  M_u, which the charged leptons cannot see but the neutrinos can (9 unknowns; with the 10 quark observables,
  the model's 19 parameters). For types I + II only the direction of M_ν matters, so it is written as
  M_ν ∝ cos θ K̂ + sin θ e^{iφ} D̂: both pure limits are ordinary points. (As a ratio w of the two terms they
  are endless flat valleys, w → 0 and w → ∞, which a local search runs into and never leaves; that, not the
  physics, is why earlier searches found no fit.) Levenberg–Marquardt runs from 1,000 seeded starts per type in
  parallel (three in four of the Georgi–Jarlskog-structured kind), with cross-seeding and small kicks of the
  32 best points:

  | Seesaw | Unknowns / data | Best χ² | Fits within 3σ | Heaviest M_R / M_I |
  |---|---|---|---|---|
  | type II | 15 / 13 | 440 | 0 (worst observable 19σ) | – |
  | type I | 15 / 13 | 150 | 0 | ≈ 10³ at the best point |
  | types I + II | 17 / 13 | 0.0 | 11 | 180 – 380 over the fits |

  **The mixed type I + II case fits.** With 17 unknowns for 13 data it reaches the data rather than predicting
  it, and the CP phase is not pinned: δ = 36°–353° over the fits (the measured 212° lies inside; the count of fits and this range move with
  tiny changes to the inputs, so they reflect the search more than the physics). What every
  fit shares is the right-handed scale: M_R,3 is 180 to 380 times the chain's M_I = 2.9 × 10⁹ GeV. The lightest
  right-handed neutrino comes out at M₁ = 5 × 10⁹ to 1.7 × 10¹⁰ GeV, above the full-efficiency leptogenesis bound.
* **The neutrino tension, settled.** Two relations decide it.
  - *The perturbative bound, sharpened.* The chain's M_I is the W_R mass, M_WR = g_R v_R for the triplet's vev,
    and a Majorana mass from f νν δ⁰ is M_N = 2 f v_R. With f ≤ √(4π) the heaviest right-handed neutrino is at
    most 2√(4π) M_I/g_R ≈ 12.6 M_I (not √(4π) M_I as earlier). The fits then need M_I ≈ 14 times higher. The heavy
    spectrum (Part T12) can do that with every multiplet within a factor 1.33 of M_GUT, the proton surviving at
    2.8 × 10³⁴ years; the chain's own potential (Part T13) does it in 2 of 715 viable cases.
  - *SO(10) fixes the coupling.* The Δ_R coupling is Y₁₂₆ itself (M_R = Y₁₂₆ v_R and M_d ⊃ d Y₁₂₆ in the same
    normalization), and the charged-fermion fit fixes Y₁₂₆ = (M_d − M_e)/4d, d the light Higgs's down-type 126
    component. The light Higgs's 126 share f (T13: 4–63%) splits into up- and down-type parts, |b|² + |d|² = κ²f,
    and every fit fixes their ratio: M_u = (a/c)A + (b/d)B with A = cY₁₀, B = dY₁₂₆ gives a/c = (1 − c₁)/c₂ and
    b/d = (−3 − c₁)/c₂, with |b/d| = 27–32 and |a/c| = 59–64 over the fits. So |d| = κ√(f/(1 + |b/d|²)) (roadmap 5b;
    giving all of f to d, as before, overestimated it 30-fold), and the fits predict v_R = 4 × 10¹² to 2 × 10¹³ GeV:
    800 to 4000 times the chain's own v_R = M_I/g_R = 5.2 × 10⁹ GeV. Whatever the potential gives for f, a
    perturbative Y₁₂₆,₃ ≤ 2√(4π) keeps v_R ≥ M_R,3/2√(4π) = 7 × 10¹⁰ GeV, 14 times the chain's. The unknown
    thresholds move M_I by at most 31 (Part T7), so that floor alone would not decide; the verdict rests on T13's
    126 share (f ≥ 4%), which puts v_R 800 times above, 25 times beyond any threshold. So within the minimal
    10 + 126 theory **the left-right chain fails the neutrinos**, with a margin 30 times smaller than before 5b.
  - *Left-right with D-parity, at its own scales.* The same fits at that chain's M_I = 3.2 × 10¹⁰ GeV and M_GUT =
    2.4 × 10¹⁵ GeV find 28 type I + II solutions (M_R/M_I = 18 to 63), but a perturbative Y₁₂₆ needs
    v_R ≥ 8.3 × 10¹⁰ GeV against the chain's 5.6 × 10¹⁰: it misses by a factor 1.5, within what thresholds could
    supply. (It is excluded by proton decay in any case.)
  - *A real 10 is excluded.* Its bidoublet is self-conjugate, so its doublet's up- and down-type vevs are complex
    conjugates and |a| = |c|, i.e. |c₂| = |1 − c₁|. The same charged-lepton search with that imposed (7 unknowns)
    reaches only χ² = 6×10³ (m_μ = 0.022 GeV against 0.093): the 10 must be complex, as the fits assume.
  - *The complex 10's own potential decides it.* T13 now also scans the complex 10 (two real 10s, complex cubic
    couplings η_a, a symmetric splitting κ_ab), on its own random stream. The chain needs a light complex bidoublet,
    two real SO(4) vectors out of four (the two 10s' and the 126's two), so the Schur complement must vanish:
    D₁₀ = XXᵀ/m₁₂₆, which fixes the 10's doublet mass matrix completely (three conditions; a real 10 has only three
    vectors and can leave just one light). Its two triplets mix with the 126's (3,1,1); the thresholds come from the
    eigenstates: 4073 of 8648 draws are viable, all pass proton decay. Inside the light bidoublet the light Higgs is
    h = n₁ + z n₂ with z complex (picked at the v_R scale); each fit's |a/c| and |b/d| are two Apollonius circles in z,
    and at their intersections |d|, so v_R, is predicted (a self-check recovers a planted Higgs exactly). 52 points
    (1.3%) give the fits' Higgs, and at every one v_R is at least 3600 times that point's own v_R = M_I/g_R (median
    3 × 10⁴): far beyond any threshold, with no assumption about the 126 share.
  - *What is left of the running (5c).* A second bidoublet vev up to |k₂/k₁| = m_b/m_t (beyond it the bottom mass
    would be the top's, a tuning) moves (m_b − m_τ)/m_b at M_GUT only to −0.48 … −0.35. The Δ_R coupling f, run with
    the rest, only makes the τ heavier: its RGE, derived from the general formula over every component (a check,
    to 10⁻¹⁶), is 16π² df/dt = 6ff†f + 2Tr(ff†)f + Aᵀf + fA − gauge with A = Y₃†Y₃ + Y₄†Y₄, and it adds 3Yf†f to
    the leptons' Y₃, Y₄. At the largest f(M_I) that stays perturbative to M_GUT (f₃ = 0.85) the mismatch is −1.58.
    Nothing within reach makes b and τ meet.
* **Proton decay through the colour triplets.** They couple through the same Y₁₀ and Y₁₂₆ that give the masses.
  An estimate uses the best fit's first-generation entries (Y₁₀,₁₁ ≈ 8×10⁻⁴, Y₁₂₆,₁₁ ≈ 1×10⁻³, with the light Higgs
  a quarter 126 from Part T13, split by the fit's |a/c| and |b/d|), Clebsch factors up to 3, and the lighter triplet
  at T13's 1.3 M_GUT. The amplitude is about 4×10⁻⁵ of the gauge bosons': τ ~ 10⁴⁵ years. The triplets would matter
  only below ~4×10¹³ GeV.
* **No complete hypothesis survives.** The left-right chain fails the neutrinos, Pati–Salam the fermion masses
  and left-right with D-parity proton decay: each fails exactly one condition. Parts X and Z follow every one of
  these closest chains (fewest fails; the tie is carried, not broken by counting trades).
* **Part Z: the ledger.** Every free number of the Standard Model plus cosmology carries the status
  the stages computed for the closest hypotheses (shown for the left-right chain; the rows that differ for the
  others are printed after it). Nothing is credited from a framework that is not the hypothesis:

| Quantity | Count | Status |
|---|---|---|
| hypercharges, charge quantization | 5 per family | calculated (exact) |
| number of families | 1 | open (3-3-1 fixes it, but 3-3-1 is not on the scorecard) |
| weak mixing angle at unification | 1 | calculated (3/8) |
| gauge couplings | 3 | traded (for M_I, M_GUT, α_GUT) |
| Higgs mass | 1 | open (criticality 3.3σ off) |
| Higgs vev, quark masses, G | 1 + 6 + 1 | input |
| CKM | 4 | input (the predictive Hermitian texture comes from no framework tested) |
| charged-lepton masses | 3 | traded (sum rule, 8 unknowns); open for Pati–Salam |
| neutrino masses and mixing | 7–9 | open: no working mechanism (type II excluded; type I + II fits need v_R ~ 10¹³ GeV, ≥ 14× the chain's); traded for Pati–Salam (seesaw at M_I) |
| strong CP angle | 1 | bounded (< 9×10⁻¹¹) |
| dark matter, Λ | 1 + 1 | open (dark matter traded for Pati–Salam: 69% from misalignment, an angle for the rest) |
| baryon asymmetry | 1 | traded (leptogenesis, M₁ unknown, at most 2√(4π) M_I/g_R) |

Totals for the left-right chain: calculated 2, input 4, traded 3, bounded 1, open 5 (Pati–Salam: open 4,
traded 4).

**The algorithm closes.** It runs in one pass, every stage in dependency order, and every free number has a
status. What it calculates is discrete and exact: the charges and their quantization and sin²θ_W at
unification (the family number only in 3-3-1, which is not a complete hypothesis here). No continuous free
number of the Standard Model is calculated. And no complete hypothesis survives every condition: the closest
SO(10) chains each fail one, the left-right chain the neutrinos because SO(10) itself puts B − L breaking near
the unification scale, Pati–Salam the fermion masses by an exact selection rule.

**Part U: the scorecard, every complete hypothesis against every condition**

Part M weighs the high-energy hypotheses against unification, b–τ and the Higgs mass. Parts P–T add
neutrino masses, proton decay, the baryon asymmetry, the strong CP angle and the SO(10) chains.
Each entry below is the verdict the stage that computes it reached, labelled by fixed rules: *pass*
only for a test the hypothesis could have failed; *trade* when an unknown absorbs the condition (three
couplings fixing three unknown scales is a trade, as is a seesaw with a free Dirac Yukawa or a vacuum a
threshold of unknown size can stabilize); *open* when the hypothesis has no mechanism or does not impose
the condition (λ(M_I) = 0, Part T6).

| Condition | SM to M_P | minimal SUSY SU(5) | SO(10) via Pati–Salam | SO(10) via left-right | left-right + D |
|---|---|---|---|---|---|
| gauge unification | fail (78.8σ) | trade (M_S) | trade | trade | trade |
| b–τ unification | fail (78.5σ) | trade (tan β) | open | trade (sum rule) | trade |
| Higgs mass | fail (3.3σ) | fail (m_h ≤ 103 GeV) | open | open | open |
| neutrino masses | trade (Dirac) | trade | trade (seesaw at M_I) | **fail** (v_R ≥ 800× short) | open |
| proton decay | pass (no GUT) | **fail** (p → ν̄K⁺) | pass (9×10³⁴ yr) | pass (1×10³⁶ yr) | **fail** (7×10³² yr) |
| baryon asymmetry | fail | trade | trade | trade (M₁ ≤ 12.6 M_I) | trade |
| strong CP | open | open | trade (axion) | trade | trade |
| vacuum stability | pass (metastable, 10²⁵⁰ yr, Part L2) | pass | open | trade | trade |
| dark matter | open | trade | trade (69% + angle) | open (0.7%) | open (12%) |
| fermion masses | trade | **fail** | **fail** (selection rule) | trade (8 unknowns) | trade |

Pati–Salam, left-right and left-right with D-parity each fail exactly one condition, and each passes at
most one real test (proton decay). Counts of trades and open entries do not rank them (every relabelling
reorders those counts), so all three are carried forward as the closest into Parts X and Z. Left-right with
D-parity's one failure, proton decay, is one the thresholds of Part T7 can flip. **No complete hypothesis
survives every condition.**

The λ(M_I) = 0 values (125.6 GeV for Pati–Salam) are still printed, but Part T6 shows the theory does not
impose that condition: they only say how near each chain's M_I lies to the SM instability scale.

## Adjacent sims: one piece changed at a time

Each file in [`sims/`](sims) is the whole production script with one piece swapped, under the same rules:
nothing tuned or fitted, every self-check passing, standard library only. Each can be copied or downloaded
like the main script (the website has the same **Copy Python script** button for each), and
`sims/<name>.diff` is its exact difference from `production_v2_2.py`. Its expected output is in
`results/sims/`; [`tests/test_sims.py`](tests/test_sims.py) applies the no-tuning tests to every sim, checks
that the diff is current, and (one CI job per sim) runs it in full against its expected output.

**[sims/so10_flavour.py](sims/so10_flavour.py): SO(10) in place of 3-3-1, plus a two-step left-right chain and
Pati–Salam with a light (15,2,2).**

* *Parts D, E, R asked of SO(10).* The 16 × 16 Yukawa bilinears come from the exact spinor algebra (the ten
  32 × 32 gamma matrices, elimination mod p): the 10 and 126 are symmetric, the 120 antisymmetric, and together
  they span every coupling. So SO(10)'s mass matrices are symmetric, never Hermitian, and the one surviving
  Hermitian texture of Part C loses its prediction (9 physical parameters as Hermitian matrices, 10 as symmetric
  ones; both proved). An abelian Z_N (N ≤ 6) on whole 16s with the minimal 10 + 126 makes every sector share one
  support; 15 classes make relations among the 13 charged-fermion observables (the exact Jacobian rank), and a
  fit of each to Part Y's masses and mixing at M_GUT misses by more than 100σ. With one more Higgs field there
  are 81 such classes, and Part E5 fits every one at PS+15's M_I (5.7 × 10¹⁰ GeV, the SM-run masses and mixing):
  none reaches the data, the closest (a single relation) by 34σ in the shipped search (extra seeds bring it to ~15σ, still
  excluded). Abelian Z_N cannot make PS+15's flavour sector predictive. Nor can a non-abelian one (theory/ps15_family_symmetry.py): A4, S4 and Δ(27) on the three 16s, every residual subgroup with and without residual CP, give 1064 classes; of the 222 that relate the charged-fermion observables none reaches the data at M_I (closest 19.4σ), and the 30 that survive with the neutrinos (normal order, type I + II) relate nothing. Modular A4 and S4 (theory/ps15_modular_symmetry.py: Yukawas as modular forms of one modulus tau, 896 classes) are inconclusive: no class that relates the charged-fermion observables reached the data (closest 38.6σ), but the search failed its own recovery check on those classes, so the exclusion is not established. That scan's 60-digit cross-checks also showed that the scalar fit code shared with the earlier scans computes the lightest mass from closed-form eigenvalues of M M†, which lose up to a few per cent of m_u at large m_t (about 0.7σ at one fitted point), far too little to change the 19.4σ result above. The family number is no longer calculated: SO(10) is anomaly-free
  for any number; asymptotic freedom with the chain's scalars plus CP violation leave 3 to 5, and the weaker
  condition that the SO(10) coupling's Landau pole lie beyond M_P leaves 3 to 29 (bounded).
* *Part T14, the two-step left-right chain* SO(10) → 3221 → 3211 → SM, with B − L breaking below SU(2)_R. The
  family in M_BL is solved at two loops; with M_BL = M_R it returns the one-step chain (a self-check). The W_R
  scale stays near 10⁹ GeV whatever M_BL is, and since M_WR ≥ g_R v_R the B − L vev stays below about 2 × 10⁹
  GeV, short of what SO(10)'s Y₁₂₆ needs (Part Y4) by 37 times at the weakest floor and thousands of times over
  the fits. **It fails the neutrinos too**: the scale problem belongs to every SO(10) → 3221 chain with this
  field content.
* *Part T15, Pati–Salam with the 126's (15,2,2) near M_I.* Part Y's selection rule (M_e = M_d or −3M_d) holds only
  if the whole (15,2,2) of the 126 sits at M_GUT. With it near M_I, the B − L vev that breaks SU(4) there mixes the 10's
  and the 126's doublets, and the 10 + 126 sum rule applies at M_I. The extra complex (15,2,2) changes the running
  (b = −7/3, 2, 26/3): at two loops M_I = 2.0 × 10¹⁰ GeV, M_GUT = 3.6 × 10¹⁶ GeV, τ_p = 2 × 10³⁷ years. The sum rule
  reaches the charged-lepton masses, and the type I + II search finds 54 neutrino fits (M_R,3 = 35–162 M_I, M₁ =
  5 × 10⁹–2 × 10¹⁰ GeV). **It fails no condition: the first complete hypothesis here that does.** It predicts nothing
  new, and two rows stay open. The neutrinos: with M_R = Y₁₂₆ v_R, a perturbative Y₁₂₆ needs v_R at least 2.3 times
  the chain's own M_I/g_R (against 3600 times for the left-right chain) when the (15,2,2) sits at M_I. Perturbative at M_I is not enough: the coupling runs
  into a Landau pole below 2 M_I (theory/ps15_majorana.py, "The Majorana coupling above M_I" below). Part U now asks
  for it: keeping f perturbative up to M_GUT needs v_R 3.8 times the chain's, which no (15,2,2) mass of Part T15b
  reaches with |λ| ≤ 1, and a search with M_R,3 capped at the ceiling finds no fit that helps (theory/ps15_capped_neutrinos.py). The GUT-scale thresholds lift M_I: over the potential's spectrum (Part T15h), 22 of 381 potentials admit one of T15's fits under their own ceiling and keep the proton, but only with λ_SM(M_I) slightly negative, inside the vacuum's one-loop band (redoing the fits at the lifted M_I gives 42, theory/ps15_threshold_neutrinos.py). So the neutrino row is traded at the vacuum's theory error (7 traded, 0 open, 3 passed).
* *Part T15b, the (15,2,2) mass scanned.* With M_15 = r M_I from M_I to M_GUT (two-loop running with a step at
  M_15; at r = 1 it returns the T15 chain and above M_GUT minimal Pati–Salam, a self-check), raising r lifts M_I and
  so v_R, but weakens the doublet mixing: the light Higgs's 126 share is δ²/(δ² + M_15⁴) with δ = λv_R² from one
  quartic. Below r ≈ 30 v_R is under the fits' floor; at **r = 32** (M_I = 4.7 × 10¹⁰ GeV, v_R = 1.0 × 10¹¹ GeV) the
  mixing needs **λ = 0.88**, inside T9's assumed box |λ| ≤ 1; at r = 56 it needs 2.9. The window is one grid step
  wide (r = 32–100 with perturbativity alone, |λ| ≤ 4π), and the fits are T15's, not redone at each M_15. The
  neutrino row becomes a trade, and every row of the chain is read at that working point: proton 4 × 10³⁶ years,
  vacuum stabilizable (M_I < μ₀), leptogenesis open up to M₁ = 7 × 10¹¹ GeV, and the axion at 18% of the dark matter
  (the universe 18.6 Gyr old in Part X). **It fails nothing; the dark matter stays open** (superseded below: V2, AA3).
* *Part V2, the axion from its PQ charges.* The Yukawas 16 16 10 and 16 16 126bar fix the charges (16: 1, 10: −2,
  126bar: −2; 16 16 10* is forbidden, so the 10 is complex). The physical axion is the part of the PQ current
  orthogonal to every broken neutral gauge generator in the vev-weighted metric: Δ_R breaks PQ and B − L with one
  phase, the heavy B − L boson eats it, and the axion lives in the electroweak doublets, f_a ≤ 29 GeV (m_a ≈ 200
  keV). **The minimal theory's axion is visible, hence excluded, and f_a = M_I had no basis.** An invisible axion needs
  a PQ singlet with its own scale. Then N = 6 and 2N = 12, and SO(10)'s centre Z₄ identifies vacua, leaving N_DW = 3
  (σ 10 10) or 6 (σ² 10 10): after inflation the walls are stable; before it, isocurvature (β < 0.038; the
  derivation reproduces Di Luzio et al.'s eq. 189) with Part AA's plateau inflation, H_I ≈ 1.5 × 10¹³ GeV, caps the
  axion at 9 × 10⁻⁷ of the dark matter. **It solves strong CP (a trade) but cannot be the dark matter.**
* *Part AA3, a candidate fixed by gauge interactions.* Freeze-out from Cirelli–Fornengo–Strumia's eqs. 11–13
  (tree-level, reproducing their table 1 within 3%) fixes each candidate's mass, and each is put into the PS+15
  chain's SM-stage running: a fermion triplet (45, 2.5 TeV) destroys unification, a fermion doublet (10, 1.2 TeV)
  brings M_GUT to 7 × 10¹⁴ GeV, where the proton decays. **The inert scalar doublet of a 16, at 573 GeV, fits**, and
  it raises M_I: with it the PS+15 chain has M_I = 5.7 × 10¹⁰ GeV, M_GUT = 1.5 × 10¹⁶ GeV and τ_p = 5.1 × 10³⁵ years (7.8 × 10³⁵ before Part Q1b)
  (two-loop A_L); 62 type I + II fits; the neutrino window becomes M_15 = 1–18 M_I with |λ| ≤ 1 (λ = 0.001 at M_15 = M_I, the
  working point, where the vacuum can also be stabilized). Its dark matter is a trade (a predicted mass for an assumed
  field; its quartics neglected, its 16 partners near M_I), and Part X's age is then 13.797 Gyr by construction.
  **The hypothesis SO(10) via Pati–Salam + (15,2,2) + a scalar 16 + a PQ singlet fails nothing; its one real pass is
  proton decay; the Higgs mass, open here, becomes a bound in Part T15g.**
* *The whole menu, counted (theory/dm_scan.py).* AA3 tried three candidates; whether the doublet's fit is evidence
  depends on how many were tried. So every minimal multiplet of Cirelli–Fornengo–Strumia's table 1 (13 of them) is put
  into the PS+15 chain at the mass that gravity's Ω_c h² = 0.120 fixes, each making all, ½, ¼ or 1/10 of the dark matter:
  52 configurations, each asked to unify at two loops, keep the proton above Super-K's bound and give m_h within 2σ
  by the edge rule. **4 of 52 survive, all of them the inert scalar doublet**, and each also at half and twice its mass:
  the doublet is forced, not chosen. The fermion doublet and the scalar triplets unify but decay the proton
  (τ_p ≈ 10³⁰–10³⁴ years); the larger multiplets do not unify, or only with M_I ≈ 5 TeV, where the Higgs mass comes out
  wrong. The scan does not fix the doublet's share, so at tree level its mass is 177–573 GeV (573 GeV if it is all the
  dark matter). Two fixes were made after registration and before any output (a solver blow-up guard and SU(2)
  multiplets beyond the triplet), both disclosed in ROADMAP.
* *Part T15c, the mixing from the potential.* PQ allows one class of quartic that can mix the doublets through the
  B − L vev, 10*·126bar·126·126bar. Its two Pati–Salam contractions, built as explicit tensors, are invariant under a
  random group element (to 10⁻¹⁵) and mix the 10's doublet with the 126's T₁₅ doublet (the one carrying the sum rule's
  −3) with Clebsch √3/2: δ = 0.87 λ v_R². With it the window is unchanged, M_15 = 1–18 M_I for |λ| ≤ 1 (λ = 0.0011 at
  the working point). The inert doublet's 16 has PQ charge 1 (from χχ10, so χχ126bar is allowed too); ψχ10 is allowed
  by PQ but forbidden by R-parity, so its lightest state is stable; and no renormalizable term splits its neutral
  components ((H†χ)² has centre class 2), so the splitting that direct detection requires must come from χχ10 and
  χχ126bar at second order, couplings not fixed here. The working point costs three cancellations, each assumed like the
  doublet–triplet one: the light doublet (v/M_GUT)² ~ 10⁻²⁸, the (15,2,2) at M_I (M_15/M_GUT)² ~ 10⁻¹¹, and the inert
  doublet below its 16 partners (M_η/M_I)² ~ 10⁻¹⁶. **The hypothesis survives the real mixing; what remains are
  tunings and unfixed couplings, not failures.**
* *Part T15d, the rest of the potential at the working point.* (1) The (15,2,2)'s own masses: five PQ-allowed
  Σ†Σ·ΔΔ† contractions (tensors; the components' b add up to the whole multiplet's, a check) split its SM components.
  With the quartics in T9's box, 81% of draws give a negative mass² (dropped); in the rest the components spread by a
  factor ~3 in mass, their thresholds shift the matching by at most 0.8 in 1/α (inside T7's ±1 band in every draw), M_I
  stays at 3 × 10¹⁰–1.1 × 10¹¹ GeV, the proton passes in all and the neutrino fits' v_R floor holds in 83%. (2) The
  inert doublet's neutral splitting, second order in χχ10 and χχ126bar, must exceed xenon's inelastic threshold (338
  keV, from v_esc + v_E) and stay below T_f = 24 GeV (the freeze-out assumed a degenerate doublet): k₁₂₆k₁₀² between 2 ×
  10⁻⁶ and 0.1, possible with couplings below one. (3) PQ quality: σ is a gauge singlet, so keeping θ̄ < 8.8 × 10⁻¹¹
  needs every Planck-suppressed PQ-breaking operator absent below dimension 9 (f_a = 10⁸ GeV) to 15 (10¹² GeV): a
  discrete gauge symmetry the sim does not contain. (4) The Higgs: the measured mass needs λ_SM(M_I) = +0.0001, since
  M_I sits just below μ₀ = 6.2 × 10¹⁰ GeV; the tree threshold λ_H − λ_HS²/λ_S has three unfixed quartics, so no value of λ_SM(M_I)
  is predicted (but its sign is: Part T15g). **Nothing fails; every remaining item is a coupling the sim does not fix, a tuning,
  or a symmetry it does not contain.**
* *Part T15g, what the potential imposes on the Higgs.* No measured number fixes the quartics, so none is predicted.
  The potential imposes a condition all the same. Integrating out the B − L breaking field along the valley leaves
  λ_SM(M_I) = λ_H − λ_HS²/(4λ_S) at tree level, and the vacuum with both vevs is a minimum exactly when that is
  positive (checked on 200 random two-field potentials: the Hessian agrees in all 200, the valley's h⁴ coefficient to
  10⁻¹⁴); any other heavy field coupled to the Higgs only subtracts a further square. So **λ_SM(M_I) > 0 is required,
  whatever the quartics**, and the Higgs row becomes a one-sided test the data could have failed. At the working point
  (M_I = 5.66 × 10¹⁰ GeV) it reads **m_h ≥ 125.15 ± 0.96 GeV, against 125.20 measured (+0.05σ)**, or, at the measured
  m_h, **M_t ≤ 172.60 GeV against 172.57 ± 0.29 (+0.09σ)**: a top mass an e⁺e⁻ threshold scan could put above the
  bound. An unknown one-loop threshold at M_I (|δλ| ≤ 1/16π²) relaxes it to m_h ≥ 123.2 GeV, M_t ≤ 173.6 GeV; T7's
  GUT-scale thresholds move M_I over 1.7 × 10⁹–1.3 × 10¹² GeV and the bound over 123.0–126.4 GeV, so thresholds
  that raise M_I are now disfavoured. The same condition caps the (15,2,2): M_I < μ₀ needs M_15 ≤ 1.38 M_I (over
  M_t ± 1σ, from no window to 388 M_I), which narrows T15b's window from 1–18 M_I. The vacuum row is the same
  condition, counted once. Over the potential's own GUT spectrum (Part T15h) the bound rises to **125.60 ± 1.28 GeV,
  and the measured mass sits 0.31σ below it**: still inside, no longer above. Still open in the potential: the 126 share
  f and the inert doublet's splitting.
* *Part T15h, the GUT-scale thresholds from the potential.* T9–T11's couplings (the 210's quartics and cubic, the 126's
  couplings to ⟨210⟩, the 10's splitting), drawn in the same box, with the 126's (15,2,2) tuned light as PS+15 needs
  (this fixes the 126's cubic coupling); each heavy multiplet's leading-log response is recomputed on the PS+15 chain
  (this leading-log model selects the potentials; each one's chain is then solved at two loops with its spectrum's shift, and 3 have no consistent chain). The colour triplets are the complex 10's (Part V2) and the
  126's (6,1,1), mixed by the cubic H S φ: two complex 6's. Of 300,000 points, 9,801 give a viable 210 and 384 a viable 126 and 10
  too. Over those, **τ_p = 1.9 × 10³³, 7.1 × 10³⁴, 1.6 × 10³⁶ years** (1/6, 1/2, 5/6): ±3.4 in ln τ instead of T7's
  ±7.3, and 64% of potentials pass Super-K (+0.32σ at the median), a test Hyper-K can settle. The same spectrum
  raises M_I (median 1.5 × 10¹¹ GeV, above μ₀) in most potentials, so the vacuum holds in 33%, and **every potential
  that keeps the vacuum also passes the proton limit**. Part U's neutrino test per potential: 156 admit a T15 fit under
  their own Majorana ceiling, 22 of them with the proton, at M_I = 2.1–2.9 × 10¹¹ GeV and τ_p = 2.5–4.9 × 10³⁴ years,
  all with λ_SM(M_I) = −0.0023 to −0.0018 (inside the one-loop band, none with the strict vacuum). The proton's long-distance factor is now two-loop
  (Nihei–Arafune's γ₁, whose printed exponents −173/825 and −430/2001 the sim reproduces from the script's QCD β):
  A_L = 1.250 instead of 1.269.
* *Part Q1b, SO(10)'s second pair of vector bosons and the antineutrino channels.* Part Q's e⁺π⁰ formula was SU(5)'s:
  only the (X, Y) with charges (3, 2)₋₅/₆. SO(10) adds (X′, Y′), (3, 2)₁/₆, which feed the e⁺_L operator with k₂ = k₁
  (Nath and Fileviez Perez 2007, eq. 21: c(e, d^c) = k₁² + k₂²|V_ud|²). Every SO(10) proton lifetime falls by about a
  third (PS+15: 7.8 → 5.1 × 10³⁵ years). With symmetric Yukawas the ν̄K⁺ and ν̄π⁺ rates need no unknown mixing (their
  eqs. 545, 549; a self-check rebuilds them from eq. 22 with random mixings), so τ(ν̄K⁺)/τ(e⁺π⁰) = 80 and
  τ(ν̄π⁺)/τ(e⁺π⁰) = 1.04 over the whole potential: e⁺π⁰ is the channel that decides.
* *Part T15i, the inert doublet's quartics.* Part AA3's 573 GeV assumes gauge interactions only. The doublet's potential
  also has λ₃|H|²|η|² + λ₄|H†η|² (λ₅ is forbidden at tree level, T15c), which add annihilation (Hambye et al. 2009,
  eq. 34, read from the TeX source; its average over the four states equals the SU(2) contraction, a self-check) and
  split the charged state from the neutral ones. Over |λ| ≤ 1 with a stable potential and a neutral dark matter, the
  mass for all of Ω_c is **573–1776 GeV**: the quartics only add annihilation, so 573 GeV is the floor. LZ 2024 keeps
  the whole band but caps the Higgs-portal coupling, |λ₃ + λ₄|/2 < 0.013 at 573 GeV (0.068 at 1776 GeV), so the heavy
  end needs λ₄ ≈ −λ₃ (tree-level Higgs exchange; the gauge loops left at λ_L = 0 are not computed). The band's top
  lowers M_I by 6.6%. The charged partner sits 358 MeV–10 GeV above; at the radiative floor it decays to H⁰π⁺ with
  cτ = 6.3 mm (CFS's eq. 25 with the doublet's factor 4), a disappearing track. ΔT ≤ 0.002 and ΔS ≤ 0.0005
  (Barbieri–Hall–Rychkov) move M_W by at most 0.9 MeV, so Part M2's electroweak rows do not change.
* *Part M2, one χ² per hypothesis.* Part U's labels become terms of one χ²: a test adds its pull² (Part M's errors, inputs
  only and with theory), a trade a datum and an unknown, Part M's MSSM block (unification, b–τ, Higgs) its best χ² over
  three unknowns; proton decay where it passes is a one-sided limit with T7's threshold band as ±1σ in ln τ; a fail with no
  error model (a scale far beyond any threshold) is a hard fail, kept apart; M_W and sin²θ_eff are shared tests, at the
  measured m_h for every hypothesis but the SM to M_P (whose m_h is its own prediction). **The joint χ² and Part U agree on
  every hypothesis: only PS+15 survives, χ² = 1.0 for 4 degrees of freedom (0.1σ).** Its own tests are the Higgs
  bound over the potential's GUT spectrum (Parts T15g–h, 125.60 ± 1.28 GeV, a margin of −0.3σ) and proton decay over
  the same spectrum (median 7.1 × 10³⁴ years, ±3.4 in ln τ, a margin of 0.3σ). Minimal SUSY SU(5) would pass statistically with theory errors (2.4σ); its hard fails (dimension-five proton
  decay, the fermion masses) exclude it. The LR chain's χ² equals PS+15's; its hard fail is the v_R gap.

**[unified/so10_ps15.py](unified/so10_ps15.py): the unified sim, the one hypothesis that fails nothing.** The same
algorithm streamlined to SO(10) via Pati–Salam with the (15,2,2) near M_I, the inert doublet of a 16 and a PQ singlet
(PS+15). [`tools/build_unified.py`](tools/build_unified.py) copies every routine and table it uses unchanged from
`sims/so10_flavour.py`, and [`tests/test_unified.py`](tests/test_unified.py) fails if the file is not that build's
output; only the stages that weighed several hypotheses (the SO(10) chain, the Yukawa tests, the dark matter, the
scorecard, the ledger, the self-checks, the report) are rewritten for this one, in
[`tools/unified_layer.py`](tools/unified_layer.py). About 6,900 lines instead of 13,500, nine report sections, 42
self-checks, and the same numbers as the sim (M_I = 5.66 × 10¹⁰ GeV, M_GUT = 1.51 × 10¹⁶ GeV, τ_p = 5.1 × 10³⁵ years,
62 neutrino fits leaving δ_CP between 114° and 347°, the Higgs bound m_h ≥ 125.15 GeV (125.60 over the potential's GUT spectrum), joint χ² 1.0 for 4 degrees of freedom). Why every other route is
excluded is not repeated: it is computed here and in the main script. Expected output:
[results/unified/so10_ps15.txt](results/unified/so10_ps15.txt). Its scorecard (and the final sim's) asks Y₁₂₆ to stay
perturbative up to M_GUT (theory/ps15_majorana.py): the fits need f₃(M_I) ≥ 2.79 against a ceiling of 0.74, so v_R
3.8 times the chain's, and no (15,2,2) mass of Part T15b reaches that with |λ| ≤ 1. The potential's GUT thresholds
lift M_I (Part T15h): 22 of 381 potentials then admit a fit under their own ceiling and keep the proton, all with
λ_SM(M_I) inside the vacuum's one-loop band but below zero. The neutrino row is therefore traded at the vacuum's
theory error (7 traded, 0 open, 3 passed), and on those potentials τ(p → e⁺π⁰) = 2.5–4.9 × 10³⁴ years, within
Hyper-K's reach; the Higgs and proton rows carry that note. It still fails nothing. The main sim's Part U gives the same row.

**[inverse/so10_ps15_inverse.py](inverse/so10_ps15_inverse.py): the inverse sim, from the data to the predictions.**
PS+15 run backwards. The data are constraints and the unknowns are solved for; what the data leave free is mapped onto
what is still to be measured. Built like the unified sim, by
[`tools/build_inverse.py`](tools/build_inverse.py) from [`tools/inverse_layer.py`](tools/inverse_layer.py) and the
sim's routines, copied unchanged ([`tests/test_inverse.py`](tests/test_inverse.py)). Seven stages:
* *I1.* α_i(M_Z) → M_I = 5.66 × 10¹⁰ GeV, M_GUT = 1.51 × 10¹⁶ GeV, 1/α_GUT = 33.47 (exactly determined); the inputs'
  errors give ±0.42 in ln τ_p, almost all from α_s.
* *I2.* m_h and M_t → λ_SM(M_I) and the vacuum's ceiling M_I < μ₀ = 6.2 × 10¹⁰ GeV (2.3 × 10¹⁰–2.0 × 10¹¹ over
  M_t ± 1σ); η_B through leptogenesis → M_I ≥ 4.4 × 10⁷ GeV.
* *I3.* The window pulled back through T9–T11's potential. Every heavy multiplet moves τ_p and M_I oppositely
  (d ln τ = −κ d ln M_I, κ = 1.6–3.2), so the vacuum's ceiling is a floor on the proton: **τ(p → e⁺π⁰) ≥ 1.8 × 10³⁵
  years at the central top mass**, beyond Hyper-K's 7.8 × 10³⁴, and ≥ 2.7 × 10³⁴ at M_t − 1σ, within it (heavy
  masses² down to 10⁻³ of their natural values; the scan's points are the starts of a compass search for the extremes).
  Without the window the same potentials reach 7 × 10²⁴.
* *I4.* τ(ν̄K⁺)/τ(e⁺π⁰) = 79.7 ± 19 and τ(ν̄π⁺)/τ(e⁺π⁰) = 1.04 ± 0.28 (lattice, CKM), steady to 1% over the heavy
  spectrum.
* *I5.* The 10 + 126 fits at the solution's M_I: 62, δ_CP between 114° and 347°.
* *I6.* I3's floor at the vacuum ceiling of each top mass (M_t − 3σ to + 1σ): 2.25 in ln τ per σ(M_t). **The floor
  meets Hyper-K's 90% reach at M_t = 172.42 GeV (−0.52σ) and Super-K's limit at 172.27 GeV (−1.04σ)**: within PS+15,
  Super-K already needs M_t ≳ 172.3 GeV, and Hyper-K sees e⁺π⁰ only if M_t ≲ 172.4 GeV (α_s, m_h and the lattice at
  leading order: ±0.25 GeV on each crossing). ν̄K⁺ at 80 × e⁺π⁰ reaches Hyper-K only at M_t = 171.8 GeV, so e⁺π⁰ must
  come first; a ν̄K⁺ signal without it is not PS+15's dimension-six decay.
* *I7.* How sharp that is. The RGEs' theory errors (±0.1 GeV on each crossing), which instability scale the vacuum
  condition means (the barrier Λ_V: ~0.15 GeV lower; λ_eff = 0: ~0.5 GeV higher) and what the measured M_t is (Hoang:
  +0.5 and +0.25 GeV of interpretation and pole-mass ambiguity, or 0.35 GeV higher read as an MSR mass). With every
  error the crossings sit 0.2–0.4σ below today's M_t: **a 33% chance that the top's pole mass is below Super-K's
  crossing and 41% that Hyper-K sees e⁺π⁰** (17% and 23% with the MSR reading). I6's crossings are a test, not yet a
  bound: what sharpens it is the top mass's interpretation and α_s. The potential's coupling box is not a weak point:
  widening it from |λ| ≤ 1 to 4π ([theory/ps15_coupling_box.py](theory/ps15_coupling_box.py)) moves the crossings
  by 0.02–0.08 GeV and the Hyper-K chance from 41% to at most 50%.

**The floor is conditional on the dark-matter doublet.** I2–I7 cap M_I where the SM's λ turns negative; PS+15's
light theory also holds the inert doublet, which lifts λ₁
([theory/ps15_doublet_ceiling.py](theory/ps15_doublet_ceiling.py)). On the slice LZ allows (λ₄ = −λ₃) a floor exists
only for small portal couplings, −0.05 ≤ λ₃ ≤ 0.10: at λ₃ = 0 the cap is 8.4–9.5 × 10¹⁰ GeV, the floor 1.0–1.2 × 10³⁵
years and Hyper-K's crossing 172.5 GeV; from λ₃ ≈ 0.15 there is no cap and no floor. Over all 693 doublet points
only 91 give a floor at or beyond Super-K's limit, and the unknown one-loop threshold at M_I (±1/16π² in λ₁) moves
these counts as much as the doublet does. The numbers above are the SM-only case.

**The threshold at M_I, computed.** The one-loop matching
([theory/ps15_mi_matching.py](theory/ps15_mi_matching.py)) puts the heavy states' threshold Δ above zero at every
sampled quartic point, so the vacuum condition only tightens: λ₁(M_I) > Δ. Where the logs across the heavy spectrum
are small, Δ = 10⁻⁴–2 × 10⁻³, inside the ±1/16π² band, and Hyper-K's median chance on LZ's slice falls from 47 % to
32–41 %. At typical points (|C/B| ≈ 2) one loop gives Δ ≈ 0.05, which would close the window for almost every doublet
point. That Δ is the heavy vectors' (C/B)²-enhanced shift of the 126's own quartic B, which there is as large as B
itself (the heavy masses are not spread apart: a check of 14 points puts every heavy scalar at 0.1–1.1 M_WR), so the
tree-level condition λ_tree(M_I) > 0 is not a reliable reading of the vacuum there.

**The vacuum at one loop.** Asked directly, the one-loop potential across M_I
([theory/ps15_vacuum_potential.py](theory/ps15_vacuum_potential.py): the plane of the light Higgs and the 126's neutral
field, mass terms retuned at one loop, then the running quartics to M_GUT) keeps the Pati-Salam vacuum the deepest
point down to λ_SM(M_I) = L_crit, with L_crit's median about 0 at every coupling width and |L_crit| < 1/16π² at 60–93 %
of the quartic points. The large Δ was the tree-level condition's, not the potential's. At L_crit's median the
doublet's counts are the tree ones (Hyper-K's median chance on LZ's slice 47 %; 28 % at its 5/6 quantile). So the
floor is conditional on the doublet's portal alone, with the threshold inside T15g's band.

**The Majorana coupling above M_I.** The neutrino fits' M_R = 2f v_R was asked to be perturbative only at M_I
([theory/ps15_majorana.py](theory/ps15_majorana.py)). Above M_I, in Pati–Salam, colour joins the leptons in ψᶜ =
(4̄,1,2), and f's one-loop RGE, derived from the general formula, is 16π² df/dt = 17f³ − (45/4 g₄² + 9/2 g_R²)f (its
lepton part is the left-right chain's 8f³, a check; PyR@TE 3, an independent program, gives the same RGE and every
gauge coefficient of the sim's chains exactly: [theory/ps15_pyrate_check.py](theory/ps15_pyrate_check.py)). On the PS+15 chain f₃(M_I) ≤ 0.75 keeps f ≤ √(4π) up to M_GUT
(0.74 with the two-loop chain's couplings, 0.76 with the bound 4π), so M_R,3 ≤ 3.1 M_I. **Every one of the 62
type I + II fits needs M_R,3 ≥ 12 M_I (f₃ ≥ 2.9), 3.8 times that ceiling**: f then leaves perturbation theory at
1.2 M_I and has a Landau pole near 1.8 M_I, far below M_GUT. The Dirac and (15,2,2) Yukawas, left out, only lower the
ceiling. With M_R,3 fixed in GeV the fits would need M_I ≥ 2.2 × 10¹¹ GeV, above what the chain gives. So PS+15's
neutrino row holds only if SO(10)'s Y₁₂₆ is allowed to be non-perturbative between M_I and M_GUT. Even f at its
ceiling costs the vacuum: its box, −16f⁴ on one of the 126's five quartics, turns the 126's potential negative before
M_GUT at 170 of 175 small-coupling points (w = 0.1; 33 of 158 at w = 0.3, none at w = 1). At half the ceiling f moves
L_crit by ~10⁻⁷ (median).

**The neutrino fits under the ceiling.** ([theory/ps15_capped_neutrinos.py](theory/ps15_capped_neutrinos.py).) T15's
search never knew the Majorana ceiling, so it was run again with M_R,3 capped: the sim's own fit routine, patched at run
time with a one-sided penalty and a filter, nothing else. Without a cap it gives T15's 62 fits; capped, it keeps finding
fits down to a floor near 11.5 M_I (33 under 21 M_I, 12 under 15 M_I) but **only one under the loosest ceiling any
(15,2,2) mass allows with the proton safe (10.8 M_I, at r = 316), and none under the stable vacuum's 3.1 M_I**. That one
fit is admitted only at metastable rows, where the doublet mixing needs λ ≥ 522. So the neutrino row stays open: in this
chain the fits and a perturbative Majorana coupling do not meet.

**The thresholds and the neutrinos.** ([theory/ps15_threshold_neutrinos.py](theory/ps15_threshold_neutrinos.py).)
Part U says only the GUT-scale thresholds could supply the missing factor in v_R, so they were taken one potential at a
time (T15h's spectrum, each solved at two loops; and T7's box corners), each with its own Majorana ceiling, proton
lifetime and λ_SM(M_I), and the capped fit search rerun on a grid in M_I. Fits under the ceiling appear once M_I is about
four times the chain's. **42 of 381 potentials keep the neutrinos (with the doublet mixing at |λ| ≈ 0.005) and the
proton together, all at M_I = 1.6–2.9 × 10¹¹ GeV, but there λ_SM(M_I) = −0.0023 to −0.0015: above μ₀, so none keeps
the strict vacuum**, though all sit inside its one-loop band (−1/16π²). So the neutrino row is traded at the vacuum's
theory error (Part U now computes this per potential with T15's fits: 22 of 381); on those potentials τ(p → e⁺π⁰) = 2.5–5.5 × 10³⁴ years, just above Super-K and within
Hyper-K's reach. A refined run (half steps in M_I near the edge, and the two lighter Majorana couplings in f's
running, which only lower the ceiling) changes the count from 42 to 41 and none keeps the strict vacuum
([theory/ps15_threshold_neutrinos_fine.py](theory/ps15_threshold_neutrinos_fine.py)). Its fits' Yukawa matrices, rebuilt for the two-loop vacuum at M_I, give the third family a Dirac
Yukawa of 1.06–1.21 times the top's on every fit ([theory/ps15_neutrino_yukawas.py](theory/ps15_neutrino_yukawas.py)). The two-loop effective potential at M_I built on them
([theory/ps15_vacuum_two_loop.py](theory/ps15_vacuum_two_loop.py), with Martin's general two-loop potential in
[theory/martin_v2.py](theory/martin_v2.py), which reproduces Degrassi et al.'s SM potential to 2e-15) failed four of
its nine registered checks: the matched coupling is unstable at small field values away from the narrowest quartic
box, and most neutrino-sector points fail even at one loop. Its verdict line is therefore void, and the neutrino row
stays traded. The SM side holds: the two-loop λ_eff stays positive (≥ +0.0034) from 1e6 GeV to 0.2 M_I on all 41
potentials. A first repair re-read the same run with each draw's own matching ambiguity
([theory/ps15_vacuum_two_loop_ambiguity.py](theory/ps15_vacuum_two_loop_ambiguity.py); 4 of 6 checks pass). The
ambiguity, which comes from matching the SM's gauge and top couplings at tree level, is as large as the margins the row
turns on, even for the one-loop band, and the neutrino sector's is far larger, so every draw is undecided: the
neutrino row stays traded. A second repair matched the light theory at one loop at M_I
([theory/ps15_vacuum_matched.py](theory/ps15_vacuum_matched.py), with Martin's one-loop self-energies in
[theory/martin_se.py](theory/martin_se.py); 6 of 7 checks pass). It found most of the earlier ambiguity to be
round-off and an ill-chosen fit form. With those fixed, the top-alone ambiguity's median falls to 7e-5, 2e-4 and 2e-3
(from 9e-4, 2e-3 and 1e-2), and the matching itself moves the coupling by −2e-4. The neutrino sector's full
calculations are still pathological at the cached critical points, so every draw stays undecided and the row stays
traded. Without the neutrino sector most draws fail: a post-hoc diagnostic, not a verdict. The next step is a
neutrino-sector calculation that is stable at the critical points.
That calculation is done ([theory/ps15_vacuum_nu_direct.py](theory/ps15_vacuum_nu_direct.py); 3 of 5 checks pass).
Each neutrino fit is solved directly on each draw of the heavy quartics, with the Pati–Salam minimum's stability
checked first: 798 fit-draw pairs. The k = 2.0 fits are stable everywhere; 83 of the 384 k = 2.5 pairs have no
Pati–Salam minimum and fail. The pathologies are gone (the matched coupling's ambiguity is now about 2e-4), and the
picture is sharper and worse: **for every potential most draws fail** (median 86 %), a few pass (median 6 %), and no
potential passes every draw. The verdict word is unchanged, traded, but now it means that the heavy quartics must be
among a minority of their box for the vacuum to hold. One check failed in a way that matters: solving six pairs at
their potential's own couplings, instead of the shared reference couplings the run used, moves the coupling by up to
1.2e-2 in either direction, far beyond the 7e-4 allowed. So the per-draw counts are indicative, not decided, and the
next step is to solve each potential at its own couplings.
That step is done too ([theory/ps15_vacuum_nu_own.py](theory/ps15_vacuum_nu_own.py); 3 of 3 checks pass), for the 29
potentials whose fits are all at k = 2.0, on a 12-draw subsample of the heavy quartics: 640 pairs. Own couplings do
move the coupling (beyond the ambiguities for 123 of 638 pairs), but the picture holds and tightens: **no potential
keeps the vacuum on more than one draw in twelve**, 11 of the 29 fail every draw, and the passing draws are almost all
the same one. The row stays traded, on a thin slice of the quartic box; a full draw set or a sharper prior on the heavy
quartics would turn it into passed or failed.
The 12 remaining potentials, whose fits are at k = 2.5, were then run the same way
([theory/ps15_vacuum_nu_own25.py](theory/ps15_vacuum_nu_own25.py); 3 of 3 checks pass; 2303 pairs over about three
days). Against expectation they fare slightly better: **every k = 2.5 potential keeps the vacuum on 1 to 3 draws in
twelve** (median 2) and fails 7 to 10, none passes all twelve and none fails all twelve. The passes fall on the same few
draws for nearly every potential (one draw carries 11 of the 12). So with all 41 potentials on the subsample the row is
still traded, and the question is now a question about the heavy quartics: which of their values are allowed.

**PS+15 in the literature.** ([theory/ps15_literature.py](theory/ps15_literature.py).) PS+15's content above M_I is
Altarelli and Meloni's (JHEP 08 (2013) 021, arXiv:1305.1001), less a 45's (1,1,3): they put the 126's (15,2,2) at M_I
for the same reason, the 10-126 doublet mixing the fermion masses need, and find at one loop M_I = 1.3 × 10¹¹ GeV,
M_GUT = 1.9 × 10¹⁶ GeV. The sim's solver reproduces that (1.31 × 10¹¹, 1.93 × 10¹⁶ GeV, 1/α_U = 36.41) and, with
Mambrini et al.'s inputs (arXiv:1502.06929), their two-loop Table 4 for PS, PS × D and the two left-right chains to
0.04 in log10; every published b is chain_b's (and PyR@TE 3's: theory/ps15_pyrate_check.py). From their M_I to PS+15's:
without the (1,1,3) ×2.5, the inert doublet ×1.8, **two loops ×0.09**, the vector constants ×1.06: 5.66 × 10¹⁰ GeV. A
one-loop treatment of this chain overstates M_I tenfold, because the (15,2,2)'s two-loop terms are large.

**The light (15,2,2).** ([theory/ps15_sigma.py](theory/ps15_sigma.py).) Its quartic model: 8 Hermitian couplings to
Δ (the rank of every index pairing; T15d took 6) and 2 portals to the Higgs bidoublet, its 120 states in the one-loop
potential and, from M_15 up, its sum-of-squares term in the running quartics. With its couplings drawn like the
others', its mass² at the vacuum is negative for most draws (as T15d found), and on the plane it condenses wherever
its Higgs portal is negative, never where the portal is non-negative (0 of 10): the vacuum needs that sign. Where it
stays massive it relaxes the condition (L_crit's median shift −5 × 10⁻⁴ at w = 0.1, −2 × 10⁻² at w = 1), while its
linear threshold reads +0.02 to +17: once more the tree-level reading points the wrong way. Few points; its
self-quartics are not modelled. One check (the linear limit) misses its 1 % at a point where the signal is at the
retuning's noise (an absolute 5 × 10⁻⁵).

19 self-checks. Expected output: [results/inverse/so10_ps15_inverse.txt](results/inverse/so10_ps15_inverse.txt).

**[resistance/resistance_principle.py](resistance/resistance_principle.py): the resistance sim, one principle put to
every hypothesis.** The earlier codebase's intuition, that nature is pushed until something resists and the measured
values sit on that wall, restated as a condition the algorithm already has, with no new number: **at the scale where a
hypothesis's particle content changes, the Higgs vacuum sits exactly on the edge of stability**, λ_low(threshold) = 0.
At M_P it is Part L's criticality; at an SO(10) chain's M_I it is Part T15g's vacuum condition taken as an equality.
Built like the unified sim, by [`tools/build_resistance.py`](tools/build_resistance.py) from
[`tools/resistance_layer.py`](tools/resistance_layer.py) and the sim's routines, copied unchanged
([`tests/test_resistance.py`](tests/test_resistance.py)).
* *R1.* Each hypothesis's own threshold gives its Higgs mass: SM to M_P 128.34 GeV (+3.3σ), minimal SUSY SU(5) at M_S
  82.0 GeV (−13σ), Pati–Salam 125.60, left-right 123.36, left-right + D 124.86, PS+15 125.15 GeV (measured 125.20 ± 0.11).
* *R2.* PS+15's dark matter, the inert doublet, runs with the Higgs and always raises λ(M_I) (by at least 0.0005 over
  473 allowed coupling points, with boundedness tested on the three-loop λ_SM plus the doublet's shift), so R caps m_h at
  125.01 GeV: the measured mass is 0.2σ above, inside the errors.
* *R3.* Look-elsewhere: the SM's λ is so flat above ~10¹⁰ GeV that a third of the ln μ range gives m_h within 3σ. A
  random threshold matches as well as doublet-free PS+15 with probability 0.005, the best of seven with 0.04.
* *R4.* The other chains R accepts fail elsewhere in Part U; PS+15, which fails nothing else, passes R with its doublet.
  **PS+15 passes R and every other condition**, and R turns its Higgs row into a prediction (a ceiling, since the
  doublet's couplings are free); given R3's look-elsewhere numbers, a coincidence to watch rather than evidence.
* *R read backwards: the weak mixing angle* ([theory/ps15_edge_weak_angle.py](theory/ps15_edge_weak_angle.py); 4 of 5
  checks pass). With the measured m_h, α_em(M_Z) and α_s(M_Z) kept, R plus PS+15's two-loop chain fixes sin²θ_W(M_Z):
  **0.23108 ± 0.0124, against 0.23129 ± 0.00004 measured (+0.02σ)**. Consistent, but 311 times less sharp than the
  measurement, and it is the Higgs prediction read the other way, not a second test. The band is also one-sided: R
  cannot give more than about 126.4 GeV for any angle at which the chain is consistent, so m_h + 1σ is never reached and
  only the upper limit closes (sin²θ_W < 0.2384 at 1σ); the failed check is this open end. A prediction of the angle
  sharper than its measurement would need the GUT threshold and the matching at M_I known to a few hundredths of a GeV.

13 self-checks. Expected output: [results/resistance/resistance_principle.txt](results/resistance/resistance_principle.txt).

**Where R does predict: split supersymmetry** (the split sim, [split/split_susy_resistance.py](split/split_susy_resistance.py),
built from the SO(10) sim's routines like the other sims; [theory/split_susy_resistance.py](theory/split_susy_resistance.py)
is an independent implementation that agrees with it). At M_S
the matching lambda = (g^2 + g'^2) cos^2(2 beta)/8 makes R fix tan beta = 1 and M_S (where lambda crosses zero, with the
Higgsinos and wino at the dark-matter mass running with it: their one-loop terms are derived from the general formulas
by [tools/review_split_susy_betas.py](tools/review_split_susy_betas.py)); unification then fixes the gluino. With the
colour-triplet Higgs at M_GUT: M_g = 2.46 +- 0.64 TeV (+- 0.61 from the inputs, mostly alpha_s, and the dark-matter
mass; +- 0.19 from the matching scale), M_S = 4.5e7 GeV. Two masses stay unknown, the triplet's and
the wino's once untied from the Higgsino; both only raise the gluino, so the result is a band: M_g from 2.46 to 189.5 TeV
where the proton and the LHC allow, with tan beta = 1, Higgsino dark matter at 1183 GeV and M_S between 2.8e7 and 1.5e8
GeV throughout. The counting engine
([theory/counting_engine.py](theory/counting_engine.py)) lists every set of up to three light multiplets from 13, counts
conditions against unknowns and solves the determined ones: without supersymmetry none of 61 survives (all that unify
decay the proton too fast); with supersymmetry and R, one of 12 does, the same spectrum and gluino mass. Expected
outputs in [results/split/](results/split/) and [results/theory/](results/theory/); full runs with `STUR_SPLIT=1`
(about an hour on four cores) and `STUR_THEORY=1`.

## What changed from production v1

The first version of `production_v2_2.py` (commit `2fa12f0`) gave χ² ≈ 3,600 for its Fritzsch
module and χ² ≈ 359,000 for its "resistance" module. Its outputs depended on hand-set numbers.
v2.2 replaces each one:

| v1 | Problem | v2.2 |
|---|---|---|
| `cp_phase_rad = 1.144` | the measured CKM phase, put in as input | removed; phases scanned over [0, 2π) |
| `theta_23_rad = 0` | a free phase set by hand | scanned |
| overlap model: `c1..c3, w1..w3, phi_12..phi_13`, `(abs(m) - 0.5)` and `2, 3 × eps` factors | arbitrary parameters, no derivation | removed |
| resistance model: `r1..r3`, `0.45 + 1.55 s^p`, widths `0.85/(1 + 0.45 r)`, phase coefficients `0.25, 0.18, 0.15, 0.22, 0.37, 0.05` | arbitrary parameters, no derivation | removed |
| cosmology–flavour feedback: `delta Omega_L = -(J/J0) ... × 1e-4`, entropy couplings `1e-6`, `1e-5`, `j_ref_scale = 3e-5` | invented couplings; `J0` was the measured J | removed: no calculated coupling exists, so there is no loop to close |
| `"status": "verified_within_1.3_sigma"` | hard-coded verdict string | removed; verdicts are computed |
| `Omega_r = 9.2e-5`, `Omega_Lambda = 0.685` | entered by hand | calculated from T_CMB, N_eff and flatness |
| `v_ew = 246.22` | entered by hand | (√2 G_F)^(−1/2) |
| FLRW ODE over `t_span = (0, 10)` from `a0 = 0.01` | arbitrary span; `a_final` meaningless | the age, by quadrature from a = 0 |
| two-loop mass anomalous dimension | off by a factor of 2 | corrected, and computed from Casimirs |
| up-type-only `3 y_t² / (32 π²)` term | not the Standard Model RGE | SM one-loop Yukawa RGE for the ratios |

## Repository layout

```
production_v2_2.py            the simulation
results/production_v2_2.txt   its expected output
tests/test_production.py      the no-tuning rule, the self-checks, the pinned numbers
sims/                         adjacent sims (one piece changed each) and their diffs
results/sims/                 their expected outputs
tests/test_sims.py            the same rules for every sim; full runs with STUR_SIM=<name>
tools/sim_diff.py             writes sims/<name>.diff
unified/so10_ps15.py          the unified sim: the one hypothesis that fails nothing (PS+15), same routines
results/unified/              its expected output
tests/test_unified.py         the same rules; the file must equal the build; full run with STUR_UNIFIED=1
tools/build_unified.py        writes unified/so10_ps15.py from tools/unified_layer.py and the sim's routines
inverse/so10_ps15_inverse.py  the inverse sim: the data -> PS+15's unknowns -> what is left to measure
results/inverse/              its expected output
tests/test_inverse.py         the same rules; the file must equal the build; full run with STUR_INVERSE=1
tools/build_inverse.py        writes inverse/so10_ps15_inverse.py from tools/inverse_layer.py and the sim's routines
resistance/resistance_principle.py  the resistance sim: the Higgs vacuum on the edge at every threshold, put to every hypothesis
results/resistance/           its expected output
tests/test_resistance.py      the same rules; the file must equal the build; full run with STUR_RESISTANCE=1
tools/build_resistance.py     writes resistance/resistance_principle.py from tools/resistance_layer.py and the sim's routines
split/split_susy_resistance.py  the split sim: R in split supersymmetry, tan(beta) = 1, M_S and the gluino mass
results/split/                its expected output
tests/test_split.py           the same rules; the file must equal the build; full run with STUR_SPLIT=1
tools/build_split.py          writes split/split_susy_resistance.py from tools/split_layer.py and the sim's routines
theory/                       theory scripts: they import the repository's code (Pati-Salam quartics, the inert
                              doublet, 3-3-1 extensions, SU(5) with a 24_F, split SUSY, the counting engine)
results/theory/               their expected outputs, checked by tests/test_theory.py (full runs with STUR_THEORY=1)
tools/review_*.py             independent re-derivations of the sims' beta functions and coefficients (numpy)
tools/sim_values.py           checks every data-sim number on the website against the expected outputs
tools/libm_fingerprint.py     hashes the platform's floating-point maths: the expected outputs match bit for bit only on Ubuntu 24.04 (glibc 2.39)
tools/build_llms.py           writes llms.txt, the plain-text summary for language models
index.html                    website: the ladder, the results and their curves
assets/site-data.js           every number and curve the website shows (generated)
tools/site_data.py            writes assets/site-data.js from one run of the simulation
ROADMAP.md                    the phases still to build, and their status
archive/                      notes and the 3-3-1 paper from the earlier codebase (prose only)
```

The earlier modules, notebooks and tools are in the git history (last at commit `2fa12f0`).
The files in `archive/` refer to them by their old paths.

## Licence

CC0 1.0: public domain. Copy it freely.
