"""PS+15's two-loop vacuum at M_I with the neutrino sector solved per draw (registered before any run).

WHY. theory/ps15_vacuum_matched.py made the top-alone reading sharp (A2's ambiguity u, median 7e-5 at w = 0.1) but left
every draw undecided because of the neutrino sector (results/theory/ps15_vacuum_matched.txt). Its sector was additive:
delta_nu(fit) = the median over three test draws (the first kept of each width) of L(fit, d) - L(top, d), added to every
draw's top-alone L. Diagnosis after that run (the cached tasks, read again; no new computation):
  1. The pathological values (|L| ~ 1e6-1e15) are all fit-draw pairs whose Pati-Salam vacuum has no minimum at s0
     (kappa1 = d^2V/ds^2 at (0, s0) <= 0 or ~ 0): there the s-minimisation leaves the valley, V(h) - V(0) carries an
     h-independent jump, and Q = 4 [V(h) - V(0)]/h^4 diverges as 1/h^4. Such pairs are failures (no vacuum at M_I), not
     numbers to be averaged.
  2. The other two test draws (w = 0.3 draw 238, w = 1 draw 114) have L of order 1-10 even with the top alone: the shift
     L(fit) - L(top) there is O(1) and says nothing about the clean draws. A median over three such draws is not a model.
  3. On the clean test draw (w = 0.1, draw 10) the stable fits give L(A2) from -6e-4 to +1.7e-2 with u ~ 1e-4: the
     sector is well defined where the vacuum is, and its shift ranges over 2e-2 across fits, so it must be computed per
     fit and draw, not added.

METHOD. Per fit and draw, the full theory with the fit's Yukawas and Majorana coupling (reference couplings, as before),
solved directly:
  the critical points: theory/ps15_vacuum_two_loop.py's critical() at one loop (A1) and at two loops (A2), started as
      that script's neutrino tasks were, against the draw's cached region-II lt2;
  stability: kappa1 at A1's critical point (one loop) with steps e and e/2 (e = the retune step); both <= 0: the pair
      fails without the two-loop solve; signs differing: undecided. Then kappa2 at A2's critical point (two loops), the
      same rule;
  the matched reading: theory/ps15_vacuum_matched.py's matching (the fit's own Z_h, gauge thresholds and y_t) and
      read_draw (A1, A2, A2t; L and its ambiguity u on three windows).
A critical point counts as solved if its region is II or |P_min| < 1e-6 (as in the ambiguity script); else undecided.
THE TASKS. The fits of the 30 potentials at k = 2.0 ([2.0, 1], [2.0, 2]; they include the five largest lambda_SM(M_I))
on every draw (207: 78, 62, 67 at w = 0.1, 0.3, 1). The 32 fits at k = 2.5 (the 11 potentials with lambda_SM(M_I) <=
-0.00196) on a subsample: the first SUB = 4 kept draws of each width (12 draws, the run's three test draws among them),
a cost choice (2-3 min per pair).

READING (fixed now). Region S cached (holds for all 41). Per potential p and draw k in its draw set (all 207 if every fit
it admits is at k = 2.0, else the 12 of the subsample), per admitted fit f: unstable: fail; undecided stability or
unsolved critical point: undecided; else margin m = lambda_SM(M_I)_p - L_A2(f, k), pass if m > u_A2(f, k), fail if
m < -u, else undecided. The draw passes if some fit passes, fails if every fit fails, else undecided.
Verdict (A2): FAILED if every draw fails for every potential; PASSED if some potential passes every draw of its set and
that set is the full one (a k = 2.5 potential passing all 12 subsample draws is reported as such, and its full draw set is
the next step); otherwise TRADED. A1 and A2t are reported beside; per potential, the fractions of draws passing, failing
and undecided (these fractions depend on the heavy quartics' boxes, the priors CLAUDE.md flags).

LEFT OUT, STATED. As theory/ps15_vacuum_matched.py (two-loop matching, region II at one loop and without f, directions
off the (h, s) plane, three loops), and: each fit is solved at the reference couplings (potential 212's), not at each
potential's own; check (d) measures that.

SELF-CHECKS (tolerances set here, before the run).
  (a) the run's neutrino tasks (every fit at the three test draws, solved by theory/ps15_vacuum_two_loop.py with V2's
      precision switch at 1e-6) are reproduced: A1's lt_c to 1e-12 (V2 does not enter) and A2's to 1e-8 where stable (the
      switch's round-off moves the two-loop secant; 3e-11 in the smoke run).
  (b) the top alone at the three test draws: this script's path (critical points from the cache, matched read) gives
      theory/ps15_vacuum_matched.py's A2 L to 1e-12.
  (c) kappa's step: of the pairs with |kappa1| > 1e-2, none changes sign when the step halves.
  (d) own couplings: six pairs (the potentials with the largest lambda_SM(M_I) at k = 2.0 for each of the two fits, and
      the largest at k = 2.5 with its fit of lowest reference L_A2; at the first two kept w = 0.1 draws) solved at the
      potential's own couplings, M_I and y_t: |L_A2(own) - L_A2(ref)| <= u(own) + u(ref) + 3e-4.
  (e) the critical points are solved (region II or |P_min| < 1e-6) for at least 95 % of the stable pairs.

    python theory/ps15_vacuum_nu_direct.py --cache RUN_CACHE --mt MATCHED_CACHE --out OUT --yuk YUK [--part P]
P: k2:J:N, k25:J:N, holdout, checks; none: the report. RUN_CACHE: theory/ps15_vacuum_two_loop.py's cache; MATCHED_CACHE:
theory/ps15_vacuum_matched.py's (the top-alone rows; read only).
"""
import argparse
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")                  # before NumPy: one thread per process (the parts run in parallel)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import ps15_vacuum_matched as M  # noqa: E402  (sets theory/martin_v2.py's precision switch to 1e-2)
import ps15_vacuum_two_loop as V  # noqa: E402
import ps15_vacuum_two_loop_ambiguity as AM  # noqa: E402

NUMERICS = {"sub": 4, "pmin_ok": 1e-6, "kappa_big": 1e-2}
K2 = ((2.0, 1), (2.0, 2))
READS = ("A1", "A2", "A2t")


def subsample(scans):
    out = []
    for w in V.WIDTHS:
        out += sorted((d_ for d_ in scans if d_["w"] == w), key=lambda d_: d_["draw"])[:NUMERICS["sub"]]
    return out


def solved(c):
    return c["region"] == "II" or abs(c.get("pmin", math.inf)) < NUMERICS["pmin_ok"]


def stability(t, lam, lt, order):
    e = AM.NUMERICS["kappa_step"]
    k = (AM.kappa(t, lam, lt, order, e), AM.kappa(t, lam, lt, order, e / 2))
    word = "stable" if min(k) > 0 else "unstable" if max(k) <= 0 else "undecided"
    return list(k), word


def solve_pair(t, lam, lt2):
    """One fit at one draw: critical points, stability, the matched reading."""
    a1 = V.critical(t, lam, lt2, 1)
    k1, w1 = stability(t, lam, a1["lt_c"], 1)
    row = {"A1crit": a1, "kappa1": k1, "stab1": w1}
    if w1 == "unstable":
        return row
    s_ = a1["lt1"]
    a2 = V.critical(t, lam, lt2, 2, start=(s_, s_ + 2e-3))
    k2, w2 = stability(t, lam, a2["lt_c"], 2)
    mt = M.matching(t, lam)
    row.update({"A2crit": a2, "kappa2": k2, "stab2": w2, "match": M.match_row(mt)})
    row.update(M.read_draw(t, lam, a1["lt_c"], a2["lt_c"], mt))
    return row


def _theory(sc, sel, yuk, fit, own=None):
    if own is None:
        ref = sel["reference"]
        return V.Theory(sc, ref["ps"], ref["yt"], V.fit_mats(yuk, *fit), V.m_i_of_run(sel, fit[0]))
    return V.Theory(sc, own["ps"], V.sm_yt(own["M_I"]), V.fit_mats(yuk, *fit), own["M_I"])


def part_pairs(rc, out, yuk, name, fits, draws, j, n):
    sc = V.Scalars()
    tasks = [(f_, d_) for f_ in fits for d_ in draws]
    fname = f"{name}_{j}of{n}"
    rows = V.load(out, fname)["rows"] if os.path.exists(os.path.join(out, fname + ".json")) else []
    have = {(tuple(r_["fit"]), r_["w"], r_["draw"]) for r_ in rows}
    for i_, (f_, d_) in enumerate(tasks):
        if i_ % n != j or (tuple(f_), d_["w"], d_["draw"]) in have:
            continue
        t = _theory(sc, rc["sel"], yuk, f_)
        r_ = {"fit": list(f_), "w": d_["w"], "draw": d_["draw"]}
        r_.update(solve_pair(t, d_["lam"], d_["lt2"]))
        rows.append(r_)
        V.dump(out, fname, {"rows": rows})
    V.dump(out, fname, {"rows": rows, "complete": True})


def all_fits(sel):
    return sorted({tuple(f_) for p_ in sel["potentials"] for f_ in p_["fits"]})


def holdout_pairs(sel, scans, ref_rows):
    """(d)'s six pairs: (potential, fit, draw)."""
    pots = sorted(sel["potentials"], key=lambda p_: -p_["lambda_SM"])
    w01 = subsample(scans)[:2]
    out = []
    for f_ in K2:
        p_ = next(p_ for p_ in pots if list(f_) in p_["fits"])
        out += [(p_, f_, d_) for d_ in w01]
    p_ = next(p_ for p_ in pots if any(f_[0] != 2.0 for f_ in p_["fits"]))
    for d_ in w01:
        cand = [(ref_rows[(tuple(f_), d_["w"], d_["draw"])]["A2"]["L"], tuple(f_)) for f_ in p_["fits"]
                if ref_rows.get((tuple(f_), d_["w"], d_["draw"]), {}).get("A2")]
        out.append((p_, min(cand)[1], d_))
    return out


def part_holdout(rc, out, yuk):
    sc = V.Scalars()
    ref_rows = gather_rows(out)
    rows = []
    for p_, f_, d_ in holdout_pairs(rc["sel"], rc["scans"], ref_rows):
        t = _theory(sc, rc["sel"], yuk, f_, own=p_)
        r_ = {"index": p_["index"], "fit": list(f_), "w": d_["w"], "draw": d_["draw"]}
        r_.update(solve_pair(t, d_["lam"], d_["lt2"]))
        rows.append(r_)
        V.dump(out, "holdout", {"rows": rows})
    V.dump(out, "holdout", {"rows": rows, "complete": True})


def part_checks(rc, out, mt_dir):
    """(b): the top alone at the three test draws, this script's path against the matched script's rows."""
    sc = V.Scalars()
    t = V.base_theory(sc, rc["sel"])
    mt_rows = {(r_["w"], r_["draw"]): r_ for r_ in AM.gather(mt_dir, "draws")}
    dev = []
    for d_ in AM.firsts(rc["scans"]).values():
        mt = M.matching(t, d_["lam"])
        r_ = M.read_draw(t, d_["lam"], d_["A1"]["lt_c"], d_["A2"]["lt_c"], mt)
        dev.append(abs(r_["A2"]["L"] - mt_rows[(d_["w"], d_["draw"])]["A2"]["L"]))
    V.dump(out, "checks", {"b": dev})


def gather_rows(out):
    rows = AM.gather(out, "k2") + AM.gather(out, "k25")
    return {(tuple(r_["fit"]), r_["w"], r_["draw"]): r_ for r_ in rows}


# ====================================================================== the report
def pair_word(r_, k, lam_sm):
    if r_ is None:
        return "undecided"
    if r_["stab1"] == "unstable" or r_.get("stab2") == "unstable":
        return "fail"
    if r_["stab1"] == "undecided" or r_.get("stab2") == "undecided":
        return "undecided"
    crit = r_["A1crit"] if k == "A1" else r_["A2crit"]
    if not solved(crit) or r_.get(k) is None:
        return "undecided"
    m = lam_sm - r_[k]["L"]
    u = r_[k]["u"]
    return "pass" if m > u else "fail" if m < -u else "undecided"


def report(rc, out, mt_dir):
    t0 = time.perf_counter()
    sel, scans = rc["sel"], rc["scans"]
    pots = sel["potentials"]
    rows = gather_rows(out)
    sub = subsample(scans)
    sub_keys = {(d_["w"], d_["draw"]) for d_ in sub}
    all_keys = [(d_["w"], d_["draw"]) for d_ in scans]
    mt_rows = {(r_["w"], r_["draw"]): r_ for r_ in AM.gather(mt_dir, "draws")}
    hold = V.load(out, "holdout")["rows"]
    ck = V.load(out, "checks")
    lines = []
    w_ = lines.append
    bar = "=" * 110
    w_(bar)
    w_("PS+15's VACUUM AT M_I AT TWO LOOPS WITH THE NEUTRINO SECTOR SOLVED PER DRAW (theory/ps15_vacuum_nu_direct.py)")
    w_(bar)
    w_(f"  {len(pots)} potentials, {len(all_fits(sel))} fits; {len(scans)} heavy-quartic draws. Pairs solved: {len(rows)}"
       f" (the k = 2.0 fits on every draw, the k = 2.5 fits on the first {NUMERICS['sub']} draws of each width).")
    w_("")
    w_("STABILITY AND SOLVED CRITICAL POINTS")
    w_("-" * 110)
    for name, fs in (("k = 2.0", [f_ for f_ in all_fits(sel) if f_[0] == 2.0]), ("k = 2.5", [f_ for f_ in all_fits(sel) if f_[0] != 2.0])):
        rr = [r_ for key, r_ in rows.items() if key[0] in fs]
        st = [r_["stab2"] if r_["stab1"] == "stable" else r_["stab1"] for r_ in rr]
        ns = sum(1 for r_ in rr if r_["stab1"] == "stable" and r_.get("stab2") == "stable")
        nsol = sum(1 for r_ in rr if r_["stab1"] == "stable" and r_.get("stab2") == "stable" and solved(r_["A2crit"]))
        w_(f"  {name}: {len(rr)} pairs; stable at one and two loops {ns}, unstable {st.count('unstable')},"
           f" undecided {st.count('undecided')}; of the stable, A2's critical point solved for {nsol}")
    w_("")
    w_("THE MATCHED COUPLING L_A2 PER FIT (stable, solved pairs) AND THE TOP ALONE'S AT THE SAME DRAWS")
    w_("-" * 110)
    for f_ in all_fits(sel):
        rr = [(key, r_) for key, r_ in rows.items() if key[0] == f_ and pair_word(r_, "A2", 0.0) != "undecided"
              and r_["stab1"] == "stable" and r_.get("stab2") == "stable"]
        if not rr:
            w_(f"  {str(list(f_)):10s}: no stable, solved pair")
            continue
        x = np.array([r_["A2"]["L"] for _, r_ in rr])
        d = np.array([r_["A2"]["L"] - mt_rows[(key[1], key[2])]["A2"]["L"] for key, r_ in rr])
        u = np.array([r_["A2"]["u"] for _, r_ in rr])
        w_(f"  {str(list(f_)):10s}: {len(rr):3d} pairs; L_A2 1/6, 1/2, 5/6 quantiles {V.q_(x, 1/6):+.1e} {V.q_(x, .5):+.1e}"
           f" {V.q_(x, 5/6):+.1e}; L - L(top) median {V.q_(d, .5):+.1e} ({V.q_(d, 1/6):+.1e} to {V.q_(d, 5/6):+.1e}); u median {V.q_(u, .5):.1e}")
    w_("")
    w_("THE VERDICT PER POTENTIAL AND DRAW (region S holds for every potential: cached, results/theory/ps15_vacuum_matched.txt)")
    w_("-" * 110)
    rs = rc["rs"]
    s_ok = {}
    for p_ in pots:
        sb = [r_ for r_ in rs if r_["h"] <= 0.2 * p_["M_I"] * (1 + 1e-9)]
        s_ok[p_["index"]] = (min(r_["leff2"] for r_ in sb) >= 0, min(r_["leff1"] for r_ in sb) >= 0)
    word, per_pot = {}, {}
    for k in READS:
        n_all_full, n_all_sub, n_none, counts = 0, 0, 0, []
        for p_ in pots:
            full = all(f_[0] == 2.0 for f_ in p_["fits"])
            keys = all_keys if full else [key for key in all_keys if key in sub_keys]
            good = s_ok[p_["index"]][1 if k == "A1" else 0]
            st = []
            for key in keys:
                if not good:
                    st.append("fail")
                    continue
                fs = [pair_word(rows.get((tuple(f_), key[0], key[1])), k, p_["lambda_SM"]) for f_ in p_["fits"]]
                st.append("pass" if "pass" in fs else "fail" if all(x == "fail" for x in fs) else "undecided")
            c = (st.count("pass"), st.count("fail"), st.count("undecided"), len(st))
            counts.append(c)
            per_pot.setdefault(p_["index"], {})[k] = c
            if c[0] == len(st):
                n_all_full += full
                n_all_sub += not full
            n_none += c[1] == len(st)
        cp = np.array([[a / n_, b / n_, c_ / n_] for a, b, c_, n_ in counts])
        w_(f"  {k:3s}: per potential, the fraction of draws passing {cp[:, 0].min():.2f}-{cp[:, 0].max():.2f}"
           f" (median {np.median(cp[:, 0]):.2f}), failing {cp[:, 1].min():.2f}-{cp[:, 1].max():.2f}"
           f" (median {np.median(cp[:, 1]):.2f}), undecided {cp[:, 2].min():.2f}-{cp[:, 2].max():.2f}"
           f" (median {np.median(cp[:, 2]):.2f})")
        w_(f"      every draw passes for {n_all_full} potentials on the full draw set and {n_all_sub} on the subsample;"
           f" every draw fails for {n_none} of {len(pots)}")
        word[k] = ("FAILED" if n_none == len(pots) else "PASSED" if n_all_full > 0 else "TRADED")
        if k == "A2":
            n_sub_pass = n_all_sub
    w_("  per potential (A2; lambda_SM(M_I), fits, draws passing / failing / undecided of the set):")
    for p_ in sorted(pots, key=lambda p_: -p_["lambda_SM"]):
        a, b, c_, n_ = per_pot[p_["index"]]["A2"]
        w_(f"    {p_['index']:4d}  {p_['lambda_SM']:+.5f}  {len(p_['fits']):2d} fit(s)  {a:3d} / {b:3d} / {c_:3d} of {n_:3d}")
    w_(f"  RESULT: the neutrino row is {word['A2']} at two loops with the neutrino sector solved per draw (reading A2): "
       + {"FAILED": "no potential keeps the vacuum at any draw.",
          "PASSED": "some potential keeps the vacuum at every draw, beyond the ambiguity.",
          "TRADED": "no potential keeps the vacuum at every draw beyond the ambiguity, and not every draw fails;"
                    " the heavy quartics absorb it."}[word["A2"]])
    w_(f"  (A1: {word['A1']}; A2t, the matching off: {word['A2t']}; k = 2.5 potentials passing every subsample draw: {n_sub_pass})")
    w_("")
    w_("SELF-CHECKS")
    w_("-" * 110)
    res = []

    def add(name, ok, detail):
        res.append((name, bool(ok), detail))
    d1, d2 = [], []
    for c_ in rc["nu"]:
        d_ = AM.firsts(scans)[c_["d"]]
        r_ = rows.get((tuple(c_["fit"]), d_["w"], d_["draw"]))
        if r_ is None:
            continue
        d1.append(abs(r_["A1crit"]["lt_c"] - c_["A1"]["lt_c"]))
        if r_["stab1"] == "stable" and "A2crit" in r_:
            d2.append(abs(r_["A2crit"]["lt_c"] - c_["A2"]["lt_c"]))
    add("(a) the run's neutrino tasks reproduced: A1's lt_c (1e-12), A2's where stable (1e-8)",
        len(d1) == len(rc["nu"]) and max(d1 + [0.0]) < 1e-12 and max(d2 + [0.0]) < 1e-8,
        f"{len(d1)} tasks, {len(d2)} stable; {max(d1 + [0.0]):.1e}, {max(d2 + [0.0]):.1e}")
    add("(b) the top alone at the three test draws: A2's L as theory/ps15_vacuum_matched.py's (1e-12)",
        max(ck["b"]) < 1e-12, f"max {max(ck['b']):.1e}")
    flips = sum(1 for r_ in rows.values() if max(abs(x) for x in r_["kappa1"]) > NUMERICS["kappa_big"]
                and (r_["kappa1"][0] > 0) != (r_["kappa1"][1] > 0))
    add("(c) kappa1's sign unchanged when its step halves (pairs with |kappa1| > 1e-2)", flips == 0, f"{flips} flips")
    dev = []
    for h_ in hold:
        r_ = rows.get((tuple(h_["fit"]), h_["w"], h_["draw"]))
        if r_ is None or r_.get("A2") is None or h_.get("A2") is None:
            dev.append((math.inf, 0.0))
            continue
        dev.append((abs(h_["A2"]["L"] - r_["A2"]["L"]), h_["A2"]["u"] + r_["A2"]["u"] + 3e-4))
    add("(d) own couplings against the reference (six pairs), within u(own) + u(ref) + 3e-4",
        all(a <= b for a, b in dev), "; ".join(f"{a:.1e} vs {b:.1e}" for a, b in dev))
    stable = [r_ for r_ in rows.values() if r_["stab1"] == "stable" and r_.get("stab2") == "stable"]
    frac = sum(solved(r_["A2crit"]) for r_ in stable) / max(len(stable), 1)
    add("(e) A2's critical point solved for >= 95 % of the stable pairs", frac >= 0.95, f"{frac:.3f}")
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
    ap.add_argument("--mt", required=True, help="theory/ps15_vacuum_matched.py's cache (read only)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--yuk", required=True)
    ap.add_argument("--part")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rc = AM.run_cache(a.cache)
    if a.part is None:
        report(rc, a.out, a.mt)
        return 0
    kind, *rest = a.part.split(":")
    if kind == "k2":
        part_pairs(rc, a.out, a.yuk, "k2", K2, rc["scans"], int(rest[0]), int(rest[1]))
    elif kind == "k25":
        fits = [f_ for f_ in all_fits(rc["sel"]) if f_[0] != 2.0]
        part_pairs(rc, a.out, a.yuk, "k25", fits, subsample(rc["scans"]), int(rest[0]), int(rest[1]))
    elif kind == "holdout":
        part_holdout(rc, a.out, a.yuk)
    elif kind == "checks":
        part_checks(rc, a.out, a.mt)
    else:
        raise SystemExit(f"unknown part {a.part}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
