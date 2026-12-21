"""PS+15's two-loop vacuum at M_I with the neutrino sector at each potential's own couplings: the 12 potentials at k = 2.5
(registered before any run).

WHY. theory/ps15_vacuum_nu_own.py solved the 29 potentials whose fits are all at k = 2.0 at their own couplings on the
12-draw subsample (results/theory/ps15_vacuum_nu_own.txt; 3/3 checks): no potential passed more than 1 of 12 draws, 11
failed all 12; the row stayed traded on a thin slice. It left out the 12 potentials whose fits are at k = 2.5 (97, 267,
346, 176, 326, 373, 23, 137, 240, 244, 38, 190; lambda_SM(M_I) -0.00196 to -0.00231; 6-32 fits each, 207 in all). This
script runs them, so that the subsample is covered for all 41 potentials.

METHOD. Exactly ps15_vacuum_nu_own.py's (imported, not copied): the per-pair solve of ps15_vacuum_nu_direct.py at the
potential's own Pati-Salam couplings, M_I and y_t; region II's lt2 and region S cached; per (potential, draw) the fits in
the order of their reference L_A2, stopping at the first pass (no verdict changes, only cost). Only the set of potentials
differs: here those whose fits are all at k = 2.5. At most 207 x 12 = 2484 pairs; at about 400 s a pair (smoke run) on
four workers, about three days. The report is ps15_vacuum_nu_own.py's with this set's labels and check (a)'s pairs.

READING (fixed now, as ps15_vacuum_nu_own.py's, A2 the answer). Per potential, draw and fit: pass, fail or undecided as
there; a draw passes if some fit passes, fails if every fit fails, else undecided. For this set: FAILED if every subsample
draw fails for all 12 potentials, else TRADED; every potential passing all 12 draws is named as a candidate whose full
draw set is next. The row as a whole cannot become FAILED from this run: the k = 2.0 potentials had passing draws.
Reported beside: own against reference per potential, and L_A2(own) - L_A2(ref).

LEFT OUT, STATED. As ps15_vacuum_nu_own.py (two-loop matching, region II at one loop with the chain's couplings,
directions off the (h, s) plane, three loops) and the 195 draws outside the subsample.

SELF-CHECKS (tolerances set here, before the run).
  (a) the two k = 2.5 pairs of ps15_vacuum_nu_direct.py's check (d) (potential 97 at w = 0.1, draws 10 and 131; its
      holdout cache) are reproduced where this run solves them: A2's L to 1e-12; at least one of the two solved (a pair
      is skipped only if a fit ordered before it passed at that draw).
  (b) kappa's step: of the pairs with |kappa1| > 1e-2, none changes sign when the step halves.
  (c) the critical points are solved (region II or |P_min| < 1e-6) for at least 95 % of the stable pairs.

    python theory/ps15_vacuum_nu_own25.py --cache RUN_CACHE --ref ND_CACHE --out OUT --yuk YUK [--part own:J:N]
As ps15_vacuum_nu_own.py; OUT must be a directory of its own.
"""
import argparse
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")                  # before NumPy: one thread per process (the parts run in parallel)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import ps15_vacuum_nu_direct as N  # noqa: E402
import ps15_vacuum_nu_own as O  # noqa: E402
import ps15_vacuum_two_loop as V  # noqa: E402
import ps15_vacuum_two_loop_ambiguity as AM  # noqa: E402

NUMERICS = {"a_tol": 1e-12, "a_min_solved": 1, "c_min": 0.95}


def potentials(sel):
    """The tasks' potentials: those whose admitted fits are all at k = 2.5."""
    return [p_ for p_ in sel["potentials"] if all(f_[0] == 2.5 for f_ in p_["fits"])]


O.potentials = potentials       # ps15_vacuum_nu_own.py's groups() and part_own() read the set through this name


def report(rc, ref, out):
    """ps15_vacuum_nu_own.py's report for the k = 2.5 set (labels, check (a)'s pairs, the verdict's wording)."""
    t0 = time.perf_counter()
    sel, scans = rc["sel"], rc["scans"]
    pots = sorted(O.potentials(sel), key=lambda p_: -p_["lambda_SM"])
    ref_rows = N.gather_rows(ref)
    own = {(r_["index"], tuple(r_["fit"]), r_["w"], r_["draw"]): r_ for r_ in AM.gather(out, "own")}
    sub = N.subsample(scans)
    hold = [h_ for h_ in V.load(ref, "holdout")["rows"] if h_["fit"][0] == 2.5]
    lines = []
    w_ = lines.append
    bar = "=" * 110
    w_(bar)
    w_("PS+15's VACUUM AT M_I AT TWO LOOPS, THE NEUTRINO SECTOR AT OWN COUPLINGS, k = 2.5 (theory/ps15_vacuum_nu_own25.py)")
    w_(bar)
    n_max = sum(len(p_["fits"]) for p_ in pots) * len(sub)
    w_(f"  {len(pots)} potentials (those at k = 2.5) on {len(sub)} draws (the subsample); pairs solved: {len(own)} of at most {n_max}"
       " (each potential-draw group stops at its first passing fit).")
    w_("")
    w_("STABILITY, SOLVED CRITICAL POINTS, AND OWN AGAINST REFERENCE COUPLINGS")
    w_("-" * 110)
    rr = list(own.values())
    st = [r_["stab2"] if r_["stab1"] == "stable" else r_["stab1"] for r_ in rr]
    stable = [r_ for r_ in rr if r_["stab1"] == "stable" and r_.get("stab2") == "stable"]
    nsol = sum(1 for r_ in stable if N.solved(r_["A2crit"]))
    w_(f"  {len(rr)} pairs: stable at one and two loops {len(stable)}, unstable {st.count('unstable')}, undecided"
       f" {st.count('undecided')}; of the stable, A2's critical point solved for {nsol}")
    flip_stab = sum(1 for (i_, f_, w, d), r_ in own.items() if (f_, w, d) in ref_rows
                    and (r_["stab1"] == "unstable") != (ref_rows[(f_, w, d)]["stab1"] == "unstable"))
    w_(f"  one-loop stability differing from the reference couplings': {flip_stab} pairs")
    diffs, us = [], []
    for (i_, f_, w, d), r_ in own.items():
        q_ = ref_rows.get((f_, w, d))
        if r_.get("A2") and q_ is not None and q_.get("A2"):
            diffs.append(r_["A2"]["L"] - q_["A2"]["L"])
            us.append(r_["A2"]["u"] + q_["A2"]["u"])
    if diffs:
        x, u = np.array(diffs), np.array(us)
        w_(f"  L_A2(own) - L_A2(ref) over {len(x)} pairs: 1/6, 1/2, 5/6 quantiles {V.q_(x, 1/6):+.1e} {V.q_(x, .5):+.1e}"
           f" {V.q_(x, 5/6):+.1e}; |difference| beyond u(own) + u(ref) for {int(np.sum(np.abs(x) > u))}")
    w_("")
    w_("THE VERDICT PER POTENTIAL AND DRAW (A2; region S holds for every potential: cached)")
    w_("-" * 110)
    rs = rc["rs"]
    s_ok = {}
    for p_ in pots:
        sb = [r_ for r_ in rs if r_["h"] <= 0.2 * p_["M_I"] * (1 + 1e-9)]
        s_ok[p_["index"]] = min(r_["leff2"] for r_ in sb) >= 0
    per, all_pass, n_none = {}, [], 0
    for p_ in pots:
        st_own, st_ref = [], []
        for d_ in sub:
            if not s_ok[p_["index"]]:
                st_own.append("fail")
                st_ref.append("fail")
                continue
            fo = [N.pair_word(own.get((p_["index"], tuple(f_), d_["w"], d_["draw"])), "A2", p_["lambda_SM"])
                  for f_ in p_["fits"] if (p_["index"], tuple(f_), d_["w"], d_["draw"]) in own]
            missing = len(fo) < len(p_["fits"])
            st_own.append("pass" if "pass" in fo else "undecided" if missing or "undecided" in fo else "fail")
            fr = [N.pair_word(ref_rows.get((tuple(f_), d_["w"], d_["draw"])), "A2", p_["lambda_SM"]) for f_ in p_["fits"]]
            st_ref.append("pass" if "pass" in fr else "fail" if all(x_ == "fail" for x_ in fr) else "undecided")
        per[p_["index"]] = (st_own, st_ref)
        if st_own.count("pass") == len(sub):
            all_pass.append(p_["index"])
        n_none += st_own.count("fail") == len(sub)
    c = np.array([[s_.count("pass"), s_.count("fail"), s_.count("undecided")] for s_, _ in per.values()]) / len(sub)
    cr = np.array([[s_.count("pass"), s_.count("fail"), s_.count("undecided")] for _, s_ in per.values()]) / len(sub)
    for name, a in (("own", c), ("reference", cr)):
        w_(f"  {name:9s}: per potential, the fraction of draws passing {a[:, 0].min():.2f}-{a[:, 0].max():.2f} (median"
           f" {np.median(a[:, 0]):.2f}), failing {a[:, 1].min():.2f}-{a[:, 1].max():.2f} (median {np.median(a[:, 1]):.2f}),"
           f" undecided {a[:, 2].min():.2f}-{a[:, 2].max():.2f} (median {np.median(a[:, 2]):.2f})")
    w_("  per potential (lambda_SM(M_I), fits; draws passing / failing / undecided of 12, own then reference):")
    for p_ in pots:
        so, sr = per[p_["index"]]
        w_(f"    {p_['index']:4d}  {p_['lambda_SM']:+.5f}  {len(p_['fits']):2d} fit(s)   own {so.count('pass'):2d} /"
           f" {so.count('fail'):2d} / {so.count('undecided'):2d}   ref {sr.count('pass'):2d} / {sr.count('fail'):2d} /"
           f" {sr.count('undecided'):2d}")
    word = "FAILED" if n_none == len(pots) else "TRADED"
    w_(f"  potentials passing all {len(sub)} draws: {len(all_pass)}" + (f" ({', '.join(map(str, all_pass))})" if all_pass else "")
       + f"; failing all {len(sub)}: {n_none} of {len(pots)}")
    w_(f"  RESULT: the neutrino row is {word} at two loops with the neutrino sector at each potential's own couplings"
       " (A2; the 12 potentials at k = 2.5, the 12-draw subsample): " + ("none of them keeps the vacuum at any draw (the row as a whole stays traded: the k = 2.0 run had passing draws)." if word == "FAILED" else
       ("some potentials keep the vacuum at every subsample draw; their full draw sets are the next step."
        if all_pass else "no potential keeps the vacuum at every draw, and not every draw fails; the heavy quartics"
                         " absorb it.")))
    w_("")
    w_("SELF-CHECKS")
    w_("-" * 110)
    res = []
    dev = []
    for h_ in hold:
        r_ = own.get((h_["index"], tuple(h_["fit"]), h_["w"], h_["draw"]))
        if r_ is not None and r_.get("A2") and h_.get("A2"):
            dev.append(abs(r_["A2"]["L"] - h_["A2"]["L"]))
    res.append((f"(a) ps15_vacuum_nu_direct.py's two k = 2.5 own-coupling pairs reproduced where solved: A2's L to"
                f" {NUMERICS['a_tol']:g}, at least {NUMERICS['a_min_solved']} solved",
                len(dev) >= NUMERICS["a_min_solved"] and max(dev + [0.0]) < NUMERICS["a_tol"],
                f"{len(dev)} solved; max {max(dev + [0.0]):.1e}"))
    flips = sum(1 for r_ in rr if max(abs(x_) for x_ in r_["kappa1"]) > N.NUMERICS["kappa_big"]
                and (r_["kappa1"][0] > 0) != (r_["kappa1"][1] > 0))
    res.append(("(b) kappa1's sign unchanged when its step halves (pairs with |kappa1| > 1e-2)", flips == 0, f"{flips} flips"))
    frac = nsol / len(stable) if stable else 0.0
    res.append((f"(c) A2's critical point solved for >= {NUMERICS['c_min']:.0%} of the stable pairs", frac >= NUMERICS["c_min"],
                f"{frac:.3f}"))
    for name, ok, detail in res:
        w_(f"  [{'PASS' if ok else 'FAIL'}] {name}  ({detail})")
    w_(bar)
    w_(f"  {sum(ok for _, ok, _ in res)}/{len(res)} checks pass")
    w_(bar)
    w_(f"Elapsed: {time.perf_counter() - t0:.0f} s")
    print("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True, help="theory/ps15_vacuum_two_loop.py's run cache (read only)")
    ap.add_argument("--ref", required=True, help="theory/ps15_vacuum_nu_direct.py's cache (read only)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--yuk", required=True)
    ap.add_argument("--part")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rc = AM.run_cache(a.cache)
    if a.part is None:
        report(rc, a.ref, a.out)
        return 0
    kind, *rest = a.part.split(":")
    if kind != "own":
        raise SystemExit(f"unknown part {a.part}")
    O.part_own(rc, a.ref, a.out, a.yuk, int(rest[0]), int(rest[1]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
