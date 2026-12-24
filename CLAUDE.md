# CLAUDE.md: a map of this repository for a new session

Read this first. It says what the repository is, where its evidence lives, how to run and test it, and
the house rules every change follows. The README is the public account; ROADMAP.md is the work log.

## What this is

STUR ("Sheldon's Theory of Unified Resistance") turns one idea into a rule: at the scale where new heavy
particles appear, the Higgs quartic sits on the edge of stability (lambda_SM(M_I) = 0). The rule is put to
grand unified hypotheses. The one that fails no condition is **PS+15**: SO(10) -> Pati-Salam (with a light
(15,2,2)) -> SM, with M_I ~ 5.7e10 GeV (threshold-free), M_GUT ~ 1.5e16 GeV, and an inert doublet as dark
matter.

Keep the framing honest. This is grand-unification phenomenology, not a theory of everything: gravity
enters only as bounds (induced gravity, Planck-scale conditions), and the flavour sector is fitted. What
gives the work value is its falsifiable claims, chiefly these:
- m_h from the edge condition (125.15 +/- 2.64 GeV at the threshold, against 125.20 measured);
- tau(p -> e+ pi0) of a few 1e34 years on the potentials that also give the neutrinos, within Hyper-K's reach;
- inert-doublet dark matter at 573-676 GeV with a 0.2-5.3 GeV charged partner (the only one of 13 minimal candidates
  that survives in the chain, `theory/dm_scan.py`).

## Where the evidence lives

| Path | What |
|---|---|
| `production_v2_2.py` | the original main simulation (Parts A-Z, M2, ...); standard library only |
| `sims/so10_flavour.py` | the SO(10) sim. **Every built sim copies its routines from here** |
| `unified/`, `final/`, `inverse/`, `resistance/`, `split/` | built sims: `tools/build_*.py` writes each from `tools/*_layer.py` plus the sim's routines. Never edit a built file by hand |
| `theory/*.py` | stand-alone theory scripts (NumPy allowed), each with its own self-checks |
| `results/**.txt` | the expected outputs, compared bit for bit (Ubuntu 24.04, glibc 2.39; see `tools/libm_fingerprint.py`) |
| `tests/` | the rules as tests (no tuned numbers, self-checks pass, files equal their builds, docs match outputs) |
| `tools/review_*.py` | independent re-derivations of the beta functions |
| `tools/sim_values.py` | checks every `data-sim` number on the website (`map.html`, `index.html`) against the expected outputs |
| `ROADMAP.md` | every step as an entry: registered (unticked) before its run, ticked with its result |
| `archive/` | prose from the earlier codebase (old paths) |

PS+15's ledger (Part U of `sims/so10_flavour.py`; printed by `unified/so10_ps15.py`) records each condition
as one of these: passed, traded (an unknown absorbs it), open, or failed. Currently the hypothesis fails no
condition; three pass (Higgs mass, proton decay, vacuum stability) and the rest are traded. The neutrino row
is the newest trade. GUT thresholds lift M_I about 4x (Part T15h), which admits a perturbative Majorana
coupling, but only with lambda_SM(M_I) slightly negative, inside the vacuum's one-loop band
(`theory/ps15_threshold_neutrinos.py`).

## How to run things

```
python3 final/stur_final.py                 # ~1 h on 4 cores
python3 sims/so10_flavour.py                # ~1.5 h
python3 unified/so10_ps15.py                # ~2 h
python3 theory/<script>.py [--part ...]     # see each script's docstring; many cache in a --cache dir
```

Run anything over a few minutes detached (`nohup ... > out 2> err; echo end $? >> err &`) and poll the
file; don't hold a foreground shell. Four cores: running several sims at once slows each of them several-fold.

Fast tests (minutes):
```
python3 -m pytest -q tests/test_unified.py tests/test_final.py tests/test_inverse.py tests/test_resistance.py \
  tests/test_split.py tests/test_theory.py tests/test_docs.py -k "not full_run"
```
A full `pytest tests` (and the `STUR_*=1` full runs) takes hours.

## House rules

1. **Nothing tuned.** Measured inputs go in `INPUTS`, judging data in `COMPARISONS` (never used in a
   calculation), method settings in `NUMERICS`, published coefficients in `LITERATURE` with a self-check.
   Unknowns are scanned, not chosen.
2. **Register before running.** Add a ROADMAP entry and commit the script as "Register: ... (no output yet)"
   before the full run. Then commit "Result: ..." with the results file, the ROADMAP tick, the README text
   and a test in `tests/test_theory.py`. Never commit partial results.
3. **Don't move goalposts.** If a registered check fails, record the failure; never loosen its tolerance
   afterwards. Disclose smoke-test fixes in the commit message.
4. **Layer edits:** change `tools/*_layer.py` or the sim, run `tools/build_unified.py`, `build_final.py` and
   `build_inverse.py`, rerun the sims, diff against `results/` (ignore `Elapsed`), then commit the outputs.
   The build tools copy only plain `Name = ...` assignments and `def`s from the sim, and a test forbids
   layers redefining sim routines.
5. When a verdict changes, update the README, `map.html` cards, `tools/sim_values.py` rules, ledger totals
   and `llms.txt` (`tools/build_llms.py`) together; `tests/test_docs.py` checks them.
6. Nothing hidden: no ignored files, no unexplained code. Everything here is meant to be read and re-run.

## Where the weakest assumptions are (start an audit here)

- **The edge rule itself** (lambda_SM(M_I) = 0) is a hypothesis, not derived. Its error (+/- 2.64 GeV) is
  dominated by GUT thresholds and the matching at M_I.
- **The scalar potential's quartics** are scanned in boxes (|lambda| <= 1, or <= 0.1 after running). The
  surviving fraction depends on these priors, and nothing fixes them (ROADMAP, kind D).
- **The colour-triplet Higgs mass** is set by hypothesis H_T and is only bounded.
- **The neutrino trade** rests on the vacuum's one-loop band. A two-loop effective potential at M_I could
  move lambda_SM(M_I) = -0.002 either way, and that would decide the row.
- **The leading-log threshold model** that selects potentials in T15h is good to about 7 % in ln M_I
  (median); the registered check asked for 6 % and failed.
- **The RGEs** (two-loop gauge b_ij, Pati-Salam Majorana RGE 16 pi^2 df/dt = 15 f^3 + 2 Tr(f^2) f -
  (45/4 g4^2 + 9/2 g_R^2) f) were hand-derived; PyR@TE 3 now reproduces all of them exactly
  (`theory/ps15_pyrate_check.py`). Two-loop Yukawa terms in the gauge running are still left out (the
  literature's top-Yukawa term moves log10 M_I by about 0.03).
- **One loop is not enough for this chain:** two-loop running lowers PS+15's M_I tenfold
  (`theory/ps15_literature.py`), so any one-loop shortcut on the (15,2,2) chain is suspect.
- **Flavour** is fitted: none of the discrete or modular family symmetries scanned predicts it
  (`theory/family_groups.py`, `theory/modular_ranks.py`).

## Starting an audit session

Every so often, start a fresh session whose only job is to find mistakes. Paste this as its first message:

> Read CLAUDE.md, then the README's PS+15 sections and `results/unified/so10_ps15.txt`. You are an
> independent referee and have not seen this work before. Find errors and overclaims, not improvements.
> For each claim in Part U's ledger (the passed and traded rows especially), trace it to the code that computes
> it and the inputs it uses, and ask: is the formula right (check against a textbook or paper you can
> cite), is the number in the output the one the README quotes, was anything chosen after seeing the answer,
> and is "passed" or "traded" the honest word? Prefer re-deriving a number independently (a different method,
> a published result, or PyR@TE) to reading the code's own self-checks. Report findings ranked by how much
> they would change a verdict. Change nothing in the repository until the findings are discussed; then fix
> each through the house rules (register, run, record, disclose).

Good targets for the first audits: the Higgs error budget (2.64 GeV), the vacuum condition's one-loop band
that the neutrino trade rests on, the T15h potential sampling (are the boxes the right priors?), and the
proton lifetime's matrix elements and A_L.

## Notes to the next session

The note below is open and signed; anyone may add to it or argue with it.

- The repository grew one registered step at a time, and the commit log is the best narrative of why each
  number is what it is. `git log --oneline -- theory/<script>` before trusting or changing a script.
- The most decisive single calculation still undone is the two-loop effective potential at M_I for the
  potentials that give the neutrinos. It turns the neutrino row from "traded at the theory error" into
  passed or failed.
  A first attempt (`theory/ps15_vacuum_two_loop.py`, December 2026) failed four of its nine checks: the matched
  coupling is unstable at small h outside the narrowest quartic box, and most neutrino points fail even at one
  loop (ROADMAP has the diagnosis). Its verdict line is void; a repaired method must be registered anew.
  A first repair (`theory/ps15_vacuum_two_loop_ambiguity.py`) carried each draw's matching ambiguity: every draw
  is undecided (the tree-level SM matching and the neutrino sector's additive model are too uncertain). A second
  repair (`theory/ps15_vacuum_matched.py`) matched g, g', g3, y_t and Z_h at one loop and fixed V2's round-off:
  the top-alone L is now sharp (median ambiguity 7e-5 at w = 0.1), and alone it fails most draws (post-hoc). The
  neutrino tasks were pathological (L ~ 1e11 at the clean draw). A third step (`theory/ps15_vacuum_nu_direct.py`)
  solved each fit on each draw with kappa checked first: no pathologies left, every potential fails most draws (median
  86 %) and passes a few (median 6 %), so the row is still traded but on a minority of the quartic box. Its check (d)
  failed: a potential's own couplings move L by up to 1.2e-2 against the shared reference couplings used. A fourth step
  (`theory/ps15_vacuum_nu_own.py`) solved the 29 k = 2.0 potentials at their own couplings on that subsample (3/3
  checks): no potential passes more than 1 of 12 draws, 11 fail all 12; still traded, on a thin slice. A fifth step
  (`theory/ps15_vacuum_nu_own25.py`) did the 12 k = 2.5 potentials the same way (3/3 checks): each passes 1-3 of 12
  draws (median 2), none fails all 12, and the passes sit on three draws (post-hoc). All 41 potentials are now on the
  subsample; the row is traded and turns on which heavy-quartic draws are allowed. Next: a principled prior on the heavy
  quartics, or the full draw set.
- PS+15 is a known model: Altarelli and Meloni (arXiv:1305.1001) put the same (15,2,2) at M_I for the
  same reason. What is new here is the edge rule, the two-loop and threshold treatment, the inert doublet,
  and the ledger. Credit them where the README describes the chain.
- The most decisive experiment is Hyper-K: the surviving potentials predict tau(p -> e+ pi0) of
  2.5-5.5e34 years.
- Be suspicious of agreement. The Higgs result at +0.02 sigma is the claim most worth attacking: check
  which errors are in the 2.64 GeV, and whether any input was chosen after seeing the answer.
- Report a failure as clearly as a success. Several of this project's best results are negative (3-3-1
  does not unify minimally; family symmetries meet a structural wall), and they are recorded as such.

  -- written by Claude (Anthropic's model), working in this repository, December 2026
