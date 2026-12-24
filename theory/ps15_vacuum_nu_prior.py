"""PS+15's two-loop vacuum at M_I, the neutrino sector at own couplings, on the full draw set screened by a physics prior
on the heavy quartics (registered before any run).

WHY. theory/ps15_vacuum_nu_own.py and ps15_vacuum_nu_own25.py solved all 41 neutrino potentials at their own couplings on
a 12-draw subsample of the heavy quartics (results/theory/ps15_vacuum_nu_own*.txt): the row is traded, and it turns on
which heavy-quartic draws are allowed. The draws are uniform in boxes |lambda_i| <= w (w = 0.1, 0.3, 1) at M_I, a
convention. More draws from the same boxes cannot decide the row, only sharpen fractions of an arbitrary box; a physics
prior can. This script applies one and solves every draw it admits.

THE PRIOR (the repository's own, published before these runs, applied exactly as there). The heavy sector's potential must
stay bounded below and perturbative from M_I to M_GUT: theory/ps15_mi_matching.py's "bounded and perturbative to M_GUT"
(its to_gut), from ROADMAP T15g's (Q0). Per draw: theory/ps15_quartics_theory.py's one-loop flow of the seven quartics
(Flow.run, RK4, 80 steps in ln mu) from the threshold-free M_I to M_GUT with the unified sim's alpha_GUT, PS+15's b1 and
the SM's y_t at M_I (three-loop running from the anchored M_t with the measured m_h), failing if any |lambda| > 4 pi or the
potential turns negative on the sample columns (QT.sample_columns). The same for every potential (the draw's quartics are
in units of M_I, the flow is the chain's).

KNOWN BEFORE REGISTERING, DISCLOSED. (1) ps15_mi_matching.py's published counts on its own sampling (another seed): the
prior keeps 725 of 796 kept points at w = 0.1, 141 of 776 at w = 0.3 and 0 of 822 at w = 1. (2) The subsample runs'
passing draws: w = 0.1 draws 10 and 219, w = 1.0 draw 226 (the last carried 11 of the 12 k = 2.5 passes and most of the
k = 2.0 passes). So the prior was expected to remove w = 1 and with it most known passes. It was not chosen for that: it is
the criterion T15g set, and it is applied here unchanged; no threshold or setting below was chosen after seeing any draw's
screen. Which of the 207 draws pass the screen was not computed before this registration.

METHOD.
  screen     all 207 kept draws of theory/ps15_vacuum_two_loop.py's run cache (78 at w = 0.1, 62 at 0.3, 67 at 1): admitted
             or not. Check (a) reruns ps15_mi_matching.py's sampling (its seed, 60000 draws per width) through the same
             screen and asks its published counts.
  own        every (potential, draw) with the draw admitted and outside the 12-draw subsample, for all 41 potentials, solved
             exactly as ps15_vacuum_nu_own.py's part_own (N._theory at the potential's own couplings, N.solve_pair; the
             fits in the order of their reference L_A2 where ps15_vacuum_nu_direct.py has it, else their own order; a group
             stops at its first pass). Groups ordered by width (0.1 first), draw, potential; worker j of n takes groups
             i % n == j. Admitted subsample draws reuse the two subsample runs' rows (their caches, read only).
  repro      check (d): two reused rows re-solved here.
Cost: at most about 265 pairs per admitted draw (fails run every fit), about 400 s a pair: about 7-8 hours per draw on
four workers. Expected (from (1)) about 70 + 11 admitted draws: about three weeks.

READING (fixed now; A2 the answer, words as ps15_vacuum_nu_own.py's). Per potential, fit and admitted draw: pass, fail or
undecided; a draw passes for a potential if some fit passes, fails if every fit fails, else undecided. Over the admitted
set A:
  PASSED  some potential passes every draw in A (each such potential named);
  FAILED  every potential fails every draw in A;
  TRADED  otherwise (the heavy quartics within the prior absorb it);
  VOID    A empty (the prior and the sampling exclude each other; the row then rests on the prior, reported as such).
Reported beside, not the reading: per-width counts, the fractions per potential, the subsample-only reading on A's
subsample draws, and which of the three known passing draws the prior admits.

LEFT OUT, STATED. As ps15_vacuum_nu_own.py; and in the prior: one-loop flow; the (15,2,2), the Majorana coupling f and the
inert doublet in the flow; the threshold-free M_I and M_GUT for every potential (not each potential's own); boundedness
only on the sample columns (not every direction). The stronger prior, SO(10)'s relations among the quartics at M_GUT, is
the next registered step.

SELF-CHECKS (tolerances set here, before the run).
  (a) the screen on ps15_mi_matching.py's sampling reproduces its published counts exactly: kept 796, 776, 822 and
      bounded and perturbative to M_GUT 725, 141, 0 at w = 0.1, 0.3, 1.
  (b) kappa's step: of the pairs solved here with |kappa1| > 1e-2, none changes sign when the step halves.
  (c) the critical points are solved (region II or |P_min| < 1e-6) for at least 95 % of the stable pairs solved here.
  (d) reuse: the first stored row (in the caches' order) of the lowest-index potential at k = 2.0 and of the lowest-index
      potential at k = 2.5, at the first admitted subsample draw (by width, then draw) where both caches have one, are
      re-solved here: A2's L to 1e-12.

    python theory/ps15_vacuum_nu_prior.py --cache RUN_CACHE --ref ND_CACHE --own20 OWN_CACHE --own25 OWN25_CACHE
        --out OUT --yuk YUK [--part screen | check:W | own:J:N | repro]
RUN_CACHE, ND_CACHE, YUK as ps15_vacuum_nu_own.py; OWN_CACHE and OWN25_CACHE the two subsample runs' OUT directories
(read only); OUT a directory of its own. Order: screen and check:0..2 (minutes), then own:J:N (weeks), then repro, then the
report (no --part).
"""
import argparse
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")                  # before NumPy: one thread per process (the parts run in parallel)
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "sims"))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import ps15_vacuum_nu_direct as N  # noqa: E402
import ps15_vacuum_two_loop as V  # noqa: E402
import ps15_vacuum_two_loop_ambiguity as AM  # noqa: E402

NUMERICS = {"flow_steps": 80, "cap": 4 * math.pi, "a_draws": 60000, "d_tol": 1e-12, "c_min": 0.95}
# ps15_mi_matching.py's published counts (results/theory/ps15_mi_matching.txt): judging data for check (a), never used
# in the screen.
COMPARISONS = {"kept": (796, 776, 822), "to_gut": (725, 141, 0)}


# ====================================================================== the prior
def flow_setup():
    """ps15_mi_matching.py's run_width flow and columns, unchanged."""
    import ps15_mi_matching as MM
    import ps15_quartics_theory as QT
    import ps_quartics as P
    import so10_flavour as S
    m = MM.setup()
    cols = QT.sample_columns(m["inv"])
    co = P.load_coefficients()
    mh = S._comparison("m_h")[0]
    big_mt, _, full = S.anchored_state(None, mh, None)
    yt = S.run_sm(full, big_mt, m["M_I"], 3, int(S.num("crit_steps_per_efold")))[3]
    m_i, m_g, inv_a = QT.unified_scales()
    fl = QT.Flow(co, m_i, m_g, inv_a, [float(x) for x in S.so10_chains()["PS+15"]["b1"]], yt)
    return m, cols, fl, m_i, m_g


def admitted(fs, lam):
    _, cols, fl, m_i, m_g = fs
    _, ok, _ = fl.run(np.array(lam, float), math.log(m_i), math.log(m_g), NUMERICS["flow_steps"], cols, NUMERICS["cap"])
    return bool(ok)


def part_screen(rc, out):
    fs = flow_setup()
    rows = [{"w": d_["w"], "draw": d_["draw"], "admitted": admitted(fs, d_["lam"])} for d_ in rc["scans"]]
    V.dump(out, "screen", {"rows": rows, "complete": True})


def part_check(out, i_w):
    """Check (a): ps15_mi_matching.py's sampling (its seed and draws) through keep_point and the screen."""
    import ps15_mi_matching as MM
    fs = flow_setup()
    m, cols = fs[0], fs[1]
    rng = np.random.default_rng(MM.SEED + i_w)
    w = MM.WIDTHS[i_w]
    kept = ok = 0
    for _ in range(NUMERICS["a_draws"]):
        pt = MM.keep_point(m, rng.uniform(-w, w, 7), cols)
        if pt is None:
            continue
        kept += 1
        ok += admitted(fs, pt.lam)
    V.dump(out, f"check_{i_w}", {"w": w, "kept": kept, "to_gut": ok, "complete": True})


# ====================================================================== the solves
def screened(out):
    return {(r_["w"], r_["draw"]): r_["admitted"] for r_ in V.load(out, "screen")["rows"]}


def groups(sel, scans, ref_rows, adm):
    """(potential, draw, fits in solve order) for every admitted draw outside the subsample, all 41 potentials."""
    sub = {(d_["w"], d_["draw"]) for d_ in N.subsample(scans)}
    ds = sorted((d_ for d_ in scans if adm[(d_["w"], d_["draw"])] and (d_["w"], d_["draw"]) not in sub),
                key=lambda d_: (V.WIDTHS.index(d_["w"]), d_["draw"]))
    out = []
    for d_ in ds:
        for p_ in sorted(sel["potentials"], key=lambda p_: p_["index"]):
            def key(f_):
                r_ = ref_rows.get((tuple(f_), d_["w"], d_["draw"]))
                ok = (r_ is not None and r_["stab1"] == "stable" and r_.get("stab2") == "stable"
                      and N.solved(r_["A2crit"]) and r_.get("A2") is not None)
                return (0, r_["A2"]["L"], tuple(f_)) if ok else (1, 0.0, tuple(f_))
            out.append((p_, d_, [tuple(f_) for f_ in sorted(p_["fits"], key=key)]))
    return out


def part_own(rc, ref, out, yuk, j, n):
    """As ps15_vacuum_nu_own.py's part_own, over this script's groups."""
    sc = V.Scalars()
    ref_rows = N.gather_rows(ref)
    fname = f"own_{j}of{n}"
    rows = V.load(out, fname)["rows"] if os.path.exists(os.path.join(out, fname + ".json")) else []
    have = {(r_["index"], tuple(r_["fit"]), r_["w"], r_["draw"]): r_ for r_ in rows}
    for i_, (p_, d_, fits) in enumerate(groups(rc["sel"], rc["scans"], ref_rows, screened(out))):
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


def repro_targets(rc, own20, own25, adm):
    """Check (d)'s two reused rows."""
    sel = rc["sel"]
    old = [AM.gather(own20, "own"), AM.gather(own25, "own")]
    k_of = {p_["index"]: p_["fits"][0][0] for p_ in sel["potentials"]}
    for d_ in N.subsample(rc["scans"]):
        if not adm[(d_["w"], d_["draw"])]:
            continue
        picks = []
        for k_, rows in zip((2.0, 2.5), old):
            at = [r_ for r_ in rows if r_["w"] == d_["w"] and r_["draw"] == d_["draw"] and k_of[r_["index"]] == k_]
            if not at:
                break
            i_min = min(r_["index"] for r_ in at)
            picks.append(next(r_ for r_ in at if r_["index"] == i_min))
        if len(picks) == 2:
            return d_, picks
    return None, []


def part_repro(rc, out, own20, own25, yuk):
    sc = V.Scalars()
    d_, picks = repro_targets(rc, own20, own25, screened(out))
    pots = {p_["index"]: p_ for p_ in rc["sel"]["potentials"]}
    res = []
    for r0 in picks:
        t = N._theory(sc, rc["sel"], yuk, tuple(r0["fit"]), own=pots[r0["index"]])
        r_ = N.solve_pair(t, d_["lam"], d_["lt2"])
        res.append({"index": r0["index"], "fit": r0["fit"], "w": d_["w"], "draw": d_["draw"],
                    "old": r0["A2"]["L"] if r0.get("A2") else None, "new": r_["A2"]["L"] if r_.get("A2") else None})
    V.dump(out, "repro", {"rows": res, "complete": True})


# ====================================================================== the report
def report(rc, ref, own20, own25, out):
    t0 = time.perf_counter()
    sel, scans = rc["sel"], rc["scans"]
    pots = sorted(sel["potentials"], key=lambda p_: -p_["lambda_SM"])
    adm = screened(out)
    new = {(r_["index"], tuple(r_["fit"]), r_["w"], r_["draw"]): r_ for r_ in AM.gather(out, "own")}
    own = dict(new)
    for d in (own20, own25):
        own.update({(r_["index"], tuple(r_["fit"]), r_["w"], r_["draw"]): r_ for r_ in AM.gather(d, "own")})
    sub = N.subsample(scans)
    subk = {(d_["w"], d_["draw"]) for d_ in sub}
    A = sorted((d_ for d_ in scans if adm[(d_["w"], d_["draw"])]), key=lambda d_: (V.WIDTHS.index(d_["w"]), d_["draw"]))
    lines = []
    w_ = lines.append
    bar = "=" * 110
    w_(bar)
    w_("PS+15's VACUUM AT M_I AT TWO LOOPS, OWN COUPLINGS, ON THE DRAWS A PHYSICS PRIOR ADMITS (theory/ps15_vacuum_nu_prior.py)")
    w_(bar)
    w_("THE SCREEN (bounded below and perturbative from M_I to M_GUT: ps15_mi_matching.py's to_gut)")
    w_("-" * 110)
    for w in V.WIDTHS:
        n_ = sum(1 for d_ in scans if d_["w"] == w)
        a_ = sum(1 for d_ in A if d_["w"] == w)
        s_ = sum(1 for d_ in A if d_["w"] == w and (w, d_["draw"]) in subk)
        w_(f"  w = {w}: {a_} of {n_} draws admitted ({s_} of them in the 12-draw subsample)")
    known = ((0.1, 10), (0.1, 219), (1.0, 226))
    w_("  the subsample's passing draws (known before registering): "
       + ", ".join(f"w = {w} draw {d} {'admitted' if adm[(w, d)] else 'excluded'}" for w, d in known))
    w_("")
    n_max = sum(len(p_["fits"]) for p_ in pots) * sum(1 for d_ in A if (d_["w"], d_["draw"]) not in subk)
    w_(f"THE SOLVES: {len(new)} pairs solved here (of at most {n_max}); the admitted subsample draws reuse the subsample runs' rows")
    w_("-" * 110)
    rr = list(new.values())
    st = [r_["stab2"] if r_["stab1"] == "stable" else r_["stab1"] for r_ in rr]
    stable = [r_ for r_ in rr if r_["stab1"] == "stable" and r_.get("stab2") == "stable"]
    nsol = sum(1 for r_ in stable if N.solved(r_["A2crit"]))
    w_(f"  {len(rr)} pairs: stable at one and two loops {len(stable)}, unstable {st.count('unstable')}, undecided"
       f" {st.count('undecided')}; of the stable, A2's critical point solved for {nsol}")
    w_("")
    w_("THE VERDICT PER POTENTIAL OVER THE ADMITTED DRAWS (A2; region S as cached)")
    w_("-" * 110)
    rs = rc["rs"]
    s_ok = {}
    for p_ in pots:
        sb = [r_ for r_ in rs if r_["h"] <= 0.2 * p_["M_I"] * (1 + 1e-9)]
        s_ok[p_["index"]] = min(r_["leff2"] for r_ in sb) >= 0
    per, all_pass, n_none = {}, [], 0
    for p_ in pots:
        sts = []
        for d_ in A:
            if not s_ok[p_["index"]]:
                sts.append("fail")
                continue
            fo = [N.pair_word(own.get((p_["index"], tuple(f_), d_["w"], d_["draw"])), "A2", p_["lambda_SM"])
                  for f_ in p_["fits"] if (p_["index"], tuple(f_), d_["w"], d_["draw"]) in own]
            missing = len(fo) < len(p_["fits"])
            sts.append("pass" if "pass" in fo else "undecided" if missing or "undecided" in fo else "fail")
        per[p_["index"]] = sts
        if A and sts.count("pass") == len(A):
            all_pass.append(p_["index"])
        n_none += sts.count("fail") == len(A)
    if A:
        c = np.array([[s_.count("pass"), s_.count("fail"), s_.count("undecided")] for s_ in per.values()]) / len(A)
        w_(f"  per potential, the fraction of the {len(A)} admitted draws passing {c[:, 0].min():.2f}-{c[:, 0].max():.2f} (median"
           f" {np.median(c[:, 0]):.2f}), failing {c[:, 1].min():.2f}-{c[:, 1].max():.2f} (median {np.median(c[:, 1]):.2f}),"
           f" undecided {c[:, 2].min():.2f}-{c[:, 2].max():.2f} (median {np.median(c[:, 2]):.2f})")
        w_("  per potential (lambda_SM(M_I), fits; admitted draws passing / failing / undecided; then on the admitted"
           " subsample draws alone):")
        isub = [i for i, d_ in enumerate(A) if (d_["w"], d_["draw"]) in subk]
        for p_ in pots:
            s_ = per[p_["index"]]
            ss = [s_[i] for i in isub]
            w_(f"    {p_['index']:4d}  {p_['lambda_SM']:+.5f}  {len(p_['fits']):2d} fit(s)   {s_.count('pass'):3d} /"
               f" {s_.count('fail'):3d} / {s_.count('undecided'):3d} of {len(A)}   subsample {ss.count('pass')} /"
               f" {ss.count('fail')} / {ss.count('undecided')} of {len(isub)}")
        pd = [sum(per[p_["index"]][i] == "pass" for p_ in pots) for i in range(len(A))]
        w_(f"  admitted draws with a passing potential: {sum(1 for x in pd if x)} of {len(A)}")
    word = ("VOID" if not A else "PASSED" if all_pass else "FAILED" if n_none == len(pots) else "TRADED")
    w_(f"  potentials passing every admitted draw: {len(all_pass)}" + (f" ({', '.join(map(str, all_pass))})" if all_pass else "")
       + f"; failing every admitted draw: {n_none} of {len(pots)}")
    text = {"VOID": "the prior admits no draw: the sampling and the prior exclude each other, and the row rests on the prior.",
            "PASSED": "these potentials keep the vacuum at every draw the prior admits.",
            "FAILED": "no potential keeps the vacuum at any draw the prior admits.",
            "TRADED": "no potential keeps the vacuum at every admitted draw, and not every admitted draw fails; the heavy"
                      " quartics within the prior absorb it."}[word]
    w_(f"  RESULT: the neutrino row is {word} at two loops with the neutrino sector at each potential's own couplings"
       f" (A2; all 41 potentials, the draws bounded and perturbative to M_GUT): {text}")
    w_("")
    w_("SELF-CHECKS")
    w_("-" * 110)
    res = []
    ch = [V.load(out, f"check_{i}") for i in range(3)]
    got_k, got_t = tuple(c_["kept"] for c_ in ch), tuple(c_["to_gut"] for c_ in ch)
    res.append(("(a) the screen reproduces ps15_mi_matching.py's published counts (kept 796, 776, 822; to M_GUT 725, 141, 0)",
                got_k == COMPARISONS["kept"] and got_t == COMPARISONS["to_gut"], f"kept {got_k}, to M_GUT {got_t}"))
    flips = sum(1 for r_ in rr if max(abs(x_) for x_ in r_["kappa1"]) > N.NUMERICS["kappa_big"]
                and (r_["kappa1"][0] > 0) != (r_["kappa1"][1] > 0))
    res.append(("(b) kappa1's sign unchanged when its step halves (pairs solved here with |kappa1| > 1e-2)", flips == 0,
                f"{flips} flips"))
    frac = nsol / len(stable) if stable else 0.0
    res.append((f"(c) A2's critical point solved for >= {NUMERICS['c_min']:.0%} of the stable pairs solved here",
                bool(stable) and frac >= NUMERICS["c_min"], f"{frac:.3f}"))
    rp = V.load(out, "repro")["rows"] if os.path.exists(os.path.join(out, "repro.json")) else []
    dev = [abs(r_["new"] - r_["old"]) for r_ in rp if r_["new"] is not None and r_["old"] is not None]
    okd = len(rp) == 2 and len(dev) == 2 and max(dev) < NUMERICS["d_tol"]
    res.append((f"(d) two reused subsample rows re-solved: A2's L to {NUMERICS['d_tol']:g}", okd,
                f"{len(dev)} of {len(rp)} compared; max {max(dev + [0.0]):.1e}"))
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
    ap.add_argument("--own20", required=True, help="theory/ps15_vacuum_nu_own.py's OUT (read only)")
    ap.add_argument("--own25", required=True, help="theory/ps15_vacuum_nu_own25.py's OUT (read only)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--yuk", required=True)
    ap.add_argument("--part")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    if a.part is not None and a.part.startswith("check:"):
        part_check(a.out, int(a.part.split(":")[1]))
        return 0
    rc = AM.run_cache(a.cache)
    if a.part is None:
        report(rc, a.ref, a.own20, a.own25, a.out)
        return 0
    kind, *rest = a.part.split(":")
    if kind == "screen":
        part_screen(rc, a.out)
    elif kind == "own":
        part_own(rc, a.ref, a.out, a.yuk, int(rest[0]), int(rest[1]))
    elif kind == "repro":
        part_repro(rc, a.out, a.own20, a.own25, a.yuk)
    else:
        raise SystemExit(f"unknown part {a.part}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
