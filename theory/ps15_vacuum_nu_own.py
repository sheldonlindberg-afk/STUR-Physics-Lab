"""PS+15's two-loop vacuum at M_I with the neutrino sector solved at each potential's own couplings (registered before
any run).

WHY. theory/ps15_vacuum_nu_direct.py solved every neutrino fit on every draw of the heavy quartics, but at shared
reference couplings (potential 212's Pati-Salam couplings, its M_I and y_t), and its check (d) failed: at six pairs, a
potential's own couplings moved the matched coupling L_A2 by up to 1.2e-2, in both directions, against an allowed
u + u + 3e-4 of about 6e-4 (results/theory/ps15_vacuum_nu_direct.txt; potential 281's [2.0, 1] at draw 10 passes at its
own couplings). Its per-draw verdicts are therefore indicative, and it named this step: each potential at its own
couplings.

METHOD. ps15_vacuum_nu_direct.py's per-pair solve (solve_pair: the A1 and A2 critical points, kappa at both orders and
two steps, the one-loop matched reading A1, A2, A2t with ambiguity u), with the theory built from the potential's own
Pati-Salam couplings, M_I and y_t (its _theory(..., own=potential), the path its check (d) used). Region II's lt2 is the
draw's cached value (one loop, the chain's couplings), as in every earlier run; region S is the cached per-potential
reading.

THE TASKS. The 29 potentials whose fits are all at k = 2.0 ([2.0, 1] and/or [2.0, 2]; they hold the largest
lambda_SM(M_I), -0.00151 to -0.00193), each with every fit it admits, on the 12-draw subsample of
ps15_vacuum_nu_direct.py (the first four kept draws of each width w = 0.1, 0.3, 1; the earlier run's three test draws
among them): at most 648 pairs. Cost choices, made from the smoke run's 145 s and 420 s per pair: the 12 potentials at
k = 2.5 (lambda_SM(M_I) <= -0.00196, 6-32 fits each, up to 2484 more pairs) and the 195 other draws are left for later.
Per (potential, draw) the fits are solved in the order of their reference L_A2 at that draw (lowest first; fits without
a stable, solved reference pair last, in fit order), and the group stops at the first fit that passes (below): a draw
passes if some fit passes, so the stop changes no verdict, only the cost. Per-fit statistics are reported over the
pairs solved and are therefore not a complete census.

READING (fixed now, as ps15_vacuum_nu_direct.py's, A2 the answer). Per potential p, draw k and fit f: unstable at
either order: fail; undecided stability or an unsolved critical point: undecided; else the margin
m = lambda_SM(M_I)_p - L_A2(f, k): pass if m > u_A2(f, k), fail if m < -u, else undecided. The draw passes if some fit
passes, fails if every fit fails, else undecided. Region S failing for the potential fails every draw (it holds for all
41). Verdict, over the 29 potentials: FAILED if every subsample draw fails for every one of them (the 12 at k = 2.5
would then still be open); otherwise TRADED; and every potential that passes
all 12 draws is named: such a potential is a candidate to pass the row, and its full draw set is the next step (this run
cannot give PASSED, which needs a full draw set). Reported beside: per potential, own against reference (the earlier
run's words on the same 12 draws), and L_A2(own) - L_A2(ref) over the pairs solved in both.

LEFT OUT, STATED. As theory/ps15_vacuum_nu_direct.py (two-loop matching, region II at one loop with the chain's
couplings, directions off the (h, s) plane, three loops), the 195 draws outside the subsample, and the 12 potentials
at k = 2.5.

SELF-CHECKS (tolerances set here, before the run).
  (a) the six pairs of ps15_vacuum_nu_direct.py's check (d) (own couplings, its holdout cache) are reproduced by this
      run where it solves them: A2's L to 1e-12 (the same code path); at least three of the six must be solved here
      (four are at k = 2.0, and the stop can skip at most one of those).
  (b) kappa's step: of the pairs with |kappa1| > 1e-2, none changes sign when the step halves.
  (c) the critical points are solved (region II or |P_min| < 1e-6) for at least 95 % of the stable pairs.

    python theory/ps15_vacuum_nu_own.py --cache RUN_CACHE --ref ND_CACHE --out OUT --yuk YUK [--part own:J:N]
RUN_CACHE: theory/ps15_vacuum_two_loop.py's cache; ND_CACHE: theory/ps15_vacuum_nu_direct.py's (read only: the reference
rows that order the fits, and its holdout). No --part: the report.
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
import ps15_vacuum_two_loop as V  # noqa: E402
import ps15_vacuum_two_loop_ambiguity as AM  # noqa: E402

NUMERICS = {"a_tol": 1e-12, "a_min_solved": 3, "c_min": 0.95}


def potentials(sel):
    """The tasks' potentials: those whose admitted fits are all at k = 2.0."""
    return [p_ for p_ in sel["potentials"] if all(f_[0] == 2.0 for f_ in p_["fits"])]


def groups(sel, scans, ref_rows):
    """(potential, draw, fits in solve order) for every potential and subsample draw."""
    out = []
    for p_ in sorted(potentials(sel), key=lambda p_: p_["index"]):
        for d_ in N.subsample(scans):
            def key(f_):
                r_ = ref_rows.get((tuple(f_), d_["w"], d_["draw"]))
                ok = (r_ is not None and r_["stab1"] == "stable" and r_.get("stab2") == "stable"
                      and N.solved(r_["A2crit"]) and r_.get("A2") is not None)
                return (0, r_["A2"]["L"], tuple(f_)) if ok else (1, 0.0, tuple(f_))
            out.append((p_, d_, [tuple(f_) for f_ in sorted(p_["fits"], key=key)]))
    return out


def part_own(rc, ref, out, yuk, j, n):
    sc = V.Scalars()
    ref_rows = N.gather_rows(ref)
    fname = f"own_{j}of{n}"
    rows = V.load(out, fname)["rows"] if os.path.exists(os.path.join(out, fname + ".json")) else []
    have = {(r_["index"], tuple(r_["fit"]), r_["w"], r_["draw"]): r_ for r_ in rows}
    for i_, (p_, d_, fits) in enumerate(groups(rc["sel"], rc["scans"], ref_rows)):
        if i_ % n != j:
            continue
        for f_ in fits:
            k_ = (p_["index"], f_, d_["w"], d_["draw"])
            if k_ in have:
                r_ = have[k_]
            else:
                t = N._theory(sc, rc["sel"], yuk, f_, own=p_)
                r_ = {"index": p_["index"], "fit": list(f_), "w": d_["w"], "draw": d_["draw"]}
                r_.update(N.solve_pair(t, d_["lam"], d_["lt2"]))
                rows.append(r_)
                V.dump(out, fname, {"rows": rows})
            if N.pair_word(r_, "A2", p_["lambda_SM"]) == "pass":
                break
    V.dump(out, fname, {"rows": rows, "complete": True})


def report(rc, ref, out):
    t0 = time.perf_counter()
    sel, scans = rc["sel"], rc["scans"]
    pots = sorted(potentials(sel), key=lambda p_: -p_["lambda_SM"])
    ref_rows = N.gather_rows(ref)
    own = {(r_["index"], tuple(r_["fit"]), r_["w"], r_["draw"]): r_ for r_ in AM.gather(out, "own")}
    sub = N.subsample(scans)
    hold = V.load(ref, "holdout")["rows"]
    lines = []
    w_ = lines.append
    bar = "=" * 110
    w_(bar)
    w_("PS+15's VACUUM AT M_I AT TWO LOOPS, THE NEUTRINO SECTOR AT EACH POTENTIAL'S OWN COUPLINGS (theory/ps15_vacuum_nu_own.py)")
    w_(bar)
    n_max = sum(len(p_["fits"]) for p_ in pots) * len(sub)
    w_(f"  {len(pots)} potentials (those at k = 2.0) on {len(sub)} draws (the subsample); pairs solved: {len(own)} of at most {n_max}"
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
       " (A2; the 29 potentials at k = 2.0, the 12-draw subsample): " + ("none of them keeps the vacuum at any draw (the 12 at k = 2.5 stay open)." if word == "FAILED" else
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
    res.append((f"(a) ps15_vacuum_nu_direct.py's six own-coupling pairs reproduced where solved: A2's L to"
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
    part_own(rc, a.ref, a.out, a.yuk, int(rest[0]), int(rest[1]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
