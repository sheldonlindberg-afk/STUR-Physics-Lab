"""PS+15's GUT spectrum with the 210's couplings required to stay perturbative and bounded up to the Planck mass.

Part T15h samples the 210's four quartics uniformly in a box |lambda_a| <= potential_lambda_max at M_GUT. Above M_GUT
they run, and the 210 is large: its pure-lambda_1 beta function is 8(N + 8) lambda_1^2/16 pi^2 with N = 210, so a
coupling of order one meets a Landau pole within a fraction of an e-fold, while M_GUT to M_P is about seven. A
potential whose couplings blow up, or whose quartic part turns negative, before M_P is not a theory up to the Planck
scale. This script:

  1. computes the 210's one-loop quartic beta functions from the general formula (theory/so10_210_betas.py: exact
     Hessians, projected on T9's four invariants, checked on the Standard-Model Higgs), and the SO(10) gauge coupling's
     one-loop b from the content above M_GUT (the chain's 10, 126 and 210, the scalar 16 that carries the dark-matter
     doublet, three families: the unified sim's own index tables);
  2. replays Part T15h's scan with every point's couplings (theory/ps15_vacuum_spectrum.py) and runs each point's
     (lambda_1..4, g) by RK4 from M_GUT to M_P;
  3. keeps a point while every |lambda_a| stays inside the box and the quartic part stays positive along T9's random
     directions and on the sphere of Standard-Model singlet directions; then asks, of the kept points, that the
     Pati-Salam vacuum be the global minimum at M_GUT (the vacuum-spectrum script's test);
  4. reports M_I, tau(p -> e+ pi0) and R's top mass over the kept points.

None of T15h's points survives: every one leaves the box within a fraction of an e-fold above M_GUT. So the box is
put where it belongs for a theory valid to M_P, at M_P itself, and the couplings are run down:

  5. T15h's own 300000 draws (its random stream, replayed in its order) are read with the 210's four quartics at M_P
     instead of M_GUT (every other coupling of the point unchanged, at M_GUT as before); each is run down to M_GUT and
     kept if it stays in the box and bounded all the way; at M_GUT the point is then put through T15h's own tests
     (unified/so10_ps15.py's potential_point: positive heavy masses, bounded along T9's directions, the 126 and the 10)
     and the global-vacuum test, and M_I, tau_p and R's M_t are read over what passes. Positive lambda_1 runs down to a
     quasi-fixed value near 16 pi^2/(1744 x 6.7): small, so the heavy 210 states sit below M_GUT.

Assumed, and stated: one loop; the 210's couplings to the 126 and the 10 (the portals) are left out of its running
(they add positive squares to beta_lambda: the cut on perturbativity is conservative, the one on boundedness is not);
the 126's and the 10's own couplings and the cubic eta are not run (they
stay T15h's draws at M_GUT); M_GUT and alpha_GUT are T15's central ones for every point (its thresholds shift M_GUT by a fraction of an e-fold); M_P
is the Planck energy (the reduced one, M_P/sqrt(8 pi), is reported too); the box (potential_lambda_max) is the
perturbativity bound, with 4 pi reported as a looser one.
"""
import math
import os
import sys
import time
from fractions import Fraction as Fr

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "unified"))
sys.path.insert(0, HERE)
import so10_ps15 as U  # noqa: E402
import so10_210_betas as B  # noqa: E402
import ps15_vacuum_spectrum as VS  # noqa: E402

GRID18 = 18                   # the beta coefficients are exact multiples of 1/18 (checked); rounded to them
N_FAMILIES = 3
LOOSE = 4 * math.pi           # the looser perturbativity bound reported alongside the box
SHELLS = (0.02, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0)   # Part C: nested cubes |lambda| <= s (the last is T15h's box), sampled apart
N_SHELL = (200000, 200000, 200000, 200000, 1000000, 1000000, 1000000)   # Part C: quartic draws per cube (more where
                              #         few survive)
PAIR = 50                     # Part C: T15h's other couplings (eta, the 126's, the 10's) paired with each surviving quartic set
CAP = (2000, 100)             # Part C: per shell, at most this many surviving quartic sets, and global-vacuum tests (weights
                              #         rescaled for what is left out: a sampling setting)


def exact_betas():
    c = B.coefficients()
    pairs = sorted(c["M"])
    m = np.array([[round(float(c["M"][p][a]) * GRID18) / GRID18 for p in pairs] for a in range(4)])
    k = np.array([round(float(x) * GRID18) / GRID18 for x in c["K"]])
    lin = np.array([round(float(x) * GRID18) / GRID18 for x in c["lin"]])
    dev = max([abs(float(c["M"][p][a]) - m[a][i]) for i, p in enumerate(pairs) for a in range(4)]
              + [abs(float(x) - y) for x, y in zip(c["K"], k)] + [abs(float(x) - y) for x, y in zip(c["lin"], lin)])
    return {"pairs": pairs, "M": m, "K": k, "lin": lin, "dev": dev, "index": c["index_210"], "casimir": c["casimir"],
            "residual": c["residual"]}


def gauge_b():
    """One-loop b of the SO(10) coupling above M_GUT: gauge, three families of fermion 16s, the chain's scalars and the
    scalar 16 (complex)."""
    t = {r: U.so10_index_from_weights(r) for r in ("10", "16", "45")}
    scal = [(rep, kind) for rep, kind in U.SO10_CHAIN_SCALARS]
    t_s = sum(((Fr(1, 3) if kind == "complex" else Fr(1, 6)) * U.so10_decomposition_index(rep)[0] for rep, kind in scal), Fr(0))
    t_s += Fr(1, 3) * t["16"]
    return -Fr(11, 3) * t["45"] + Fr(2, 3) * t["16"] * N_FAMILIES + t_s


class Runner:
    def __init__(self, bet, b, dirs, grid):
        self.bet, self.b = bet, float(b)
        self.dirs = np.array(dirs)          # each row: Q_a / S2^2 of one direction
        self.grid = np.array(grid)
        self.steps = int(U.NUMERICS["rg_steps_per_efold"])
        self.lam_max = U.num("potential_lambda_max")

    def rhs(self, y):
        lam, g = y[:4], y[4]
        quad = np.array([lam[b_] * lam[c_] for b_, c_ in self.bet["pairs"]])
        g2 = g * g
        # the gauge-quartic term is -3 (C phi).grad V = -3 C2 * 4 g^2 V: the same -144 g^2 on every lambda_a (C2 is
        # one number on the irreducible 210; computed for lambda_1, checked)
        dl = (self.bet["M"] @ quad + self.bet["lin"][0] * g2 * lam + self.bet["K"] * g2 * g2) / (16 * math.pi ** 2)
        return np.append(dl, self.b * g ** 3 / (16 * math.pi ** 2))

    def run(self, lam0, g0, t0, t1):
        """First ln mu at which (the box, 4 pi, boundedness) fails, None where it holds up to t1."""
        y = np.array(list(lam0) + [g0])
        h = 1 / self.steps
        n = int(math.ceil((t1 - t0) * self.steps))
        h = (t1 - t0) / n
        fail = {"box": None, "loose": None, "bounded": None}
        t = t0
        for i in range(n + 1):
            lam = y[:4]
            big = float(np.max(np.abs(lam)))
            if fail["box"] is None and big > self.lam_max:
                fail["box"] = t
            if fail["loose"] is None and big > LOOSE:
                fail["loose"] = t
            if fail["bounded"] is None and (np.min(self.dirs @ lam) <= 0 or np.min(self.grid @ lam) <= 0):
                fail["bounded"] = t
            if fail["loose"] is not None or i == n:
                break
            k1 = self.rhs(y)
            k2 = self.rhs(y + h / 2 * k1)
            k3 = self.rhs(y + h / 2 * k2)
            k4 = self.rhs(y + h * k3)
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
            t = t0 + (i + 1) * h
        return fail, y


def gut_base():
    """T15's M_GUT and alpha_GUT (PS+15, two loops), captured while the vacuum-spectrum script replays the stages."""
    store = {}
    orig, orig_scan = U.ps15_gut_thresholds, U.potential_210_scan

    def cap(s10, *a, **k):
        store["base"] = s10["chains"]["PS+15"]["loop2"]
        return orig(s10, *a, **k)

    def cap_scan(*a, **k):
        if k.get("light15"):
            store["scan_args"], store["scan_kw"] = a, dict(k)
        return orig_scan(*a, **k)
    U.ps15_gut_thresholds, U.potential_210_scan = cap, cap_scan
    try:
        out = VS.scan_with_params()
    finally:
        U.ps15_gut_thresholds, U.potential_210_scan = orig, orig_scan
    return out, store["base"], store["scan_args"], store["scan_kw"]


def replay_draws(heavy, alpha_gut, n):
    """T15h's draws in its own order (unified/so10_ps15.py's potential_210_scan, light15): the context first (its random
    directions), then per try the four quartics, eta, the 126's three couplings, the 10's two; the fixed 126 coupling
    solved, and the tries outside the box dropped, as there."""
    rng = U._UniformStream(int(U.num("potential_seed")))
    lam_max, eta_max = U.num("potential_lambda_max"), U.num("potential_eta_max")
    ctx = U.potential_context(heavy, alpha_gut, rng, True)
    c15, k_fix = ctx["c15"], ctx["k_fix"]
    out = []
    for _ in range(n):
        lam = [rng.uniform(-lam_max, lam_max) for _ in U.QUARTICS_210]
        eta = rng.uniform(-eta_max, eta_max)
        k126 = {"cubic": rng.uniform(-eta_max, eta_max), "D": rng.uniform(-lam_max, lam_max),
                "E": rng.uniform(-lam_max, lam_max)}
        k10, mix10 = rng.uniform(-lam_max, lam_max), rng.uniform(-eta_max, eta_max)
        k126[k_fix] = -sum(k126[k] * c15[k] for k in k126 if k != k_fix) / c15[k_fix]
        if abs(k126[k_fix]) > (eta_max if k_fix == "cubic" else lam_max):
            continue
        out.append((lam, eta, k126, k10, mix10))
    return ctx, out


def run_up(bet, b, lam0, g_gut, t_gut, t_p, dirs, grid, steps, bound, every=20):
    """All points at once, from M_GUT up to M_P (as run_down, upward). Returns alive."""
    pairs, m, c16 = bet["pairs"], bet["M"], 16 * math.pi ** 2

    def g2(t):
        return 1 / (1 / g_gut ** 2 - 2 * float(b) * (t - t_gut) / c16)

    def rhs(lam, t):
        quad = np.stack([lam[:, i] * lam[:, j] for i, j in pairs], axis=1)
        gg = g2(t)
        return (quad @ m.T + bet["lin"][0] * gg * lam + bet["K"] * gg * gg) / c16
    lam = np.array(lam0, dtype=float)
    alive = np.ones(len(lam), dtype=bool)
    n = int(math.ceil((t_p - t_gut) * steps))
    h = (t_p - t_gut) / n
    dirs, grid = np.array(dirs), np.array(grid)
    t = t_gut
    for i in range(n + 1):
        bad = (np.max(np.abs(lam), axis=1) > bound) | (np.min(lam @ dirs.T, axis=1) <= 0)
        if i % every == 0 or i == n:
            idx = np.nonzero(alive & ~bad)[0]
            for c0 in range(0, len(idx), 20000):
                sl = idx[c0:c0 + 20000]
                bad[sl] |= np.min(lam[sl] @ grid.T, axis=1) <= 0
        alive &= ~bad
        lam[~alive] = 0.0
        if i == n:
            break
        k1 = rhs(lam, t)
        k2 = rhs(lam + h / 2 * k1, t + h / 2)
        k3 = rhs(lam + h / 2 * k2, t + h / 2)
        k4 = rhs(lam + h * k3, t + h)
        lam = lam + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        t = t_gut + (i + 1) * h
    return alive


def conditioned(bet, b, ctx, draws, args, dirs_n, grid_n, dirs, vac, g0, t_gut, t_p, bound):
    """Part C: T15h's prior (uniform in the box at M_GUT) conditioned on the 210 staying perturbative (|lambda| <= bound)
    and bounded up to M_P. The box is split in nested shells (SHELLS), each sampled uniformly and weighted by its volume;
    each surviving quartic set meets PAIR of T15h's draws of the other couplings (in order, cycling), and goes through
    T15h's tests (potential_point) and the global-vacuum test. Returns weighted points."""
    rng = U._UniformStream(int(U.num("potential_seed")) + 29)
    curv = U.potential_210_curvatures()
    pure = [n_ for n_, c_ in curv.items() if c_["eta"] == 0 and n_ != "(6,2,2)"]
    cvec = {n_: np.array([curv[n_][q] for q in U.QUARTICS_210]) for n_ in pure}
    steps = int(U.NUMERICS["rg_steps_per_efold"])
    pts, stats, cyc = [], [], 0
    prev = 0.0
    for s_, n_draw in zip(SHELLS, N_SHELL):
        lam = np.array([[rng.uniform(-s_, s_) for _ in range(4)] for _ in range(n_draw)])
        shell = np.max(np.abs(lam), axis=1) > prev
        n_shell = int(shell.sum())
        vol = (2 * s_) ** 4 - (2 * prev) ** 4
        # necessary at M_GUT, and cheap: the eta-free heavy masses positive and the quartic positive along T9's directions
        pre = shell.copy()
        for n_ in pure:
            pre &= lam @ cvec[n_] > 0
        pre &= np.min(lam @ np.array(dirs_n).T, axis=1) > 0
        idx = np.nonzero(pre)[0]
        alive = run_up(bet, b, lam[idx], g0, t_gut, t_p, dirs_n, grid_n, steps, bound) if len(idx) else np.zeros(0, bool)
        surv = idx[alive]
        used = surv[:CAP[0]]
        w_set = vol / n_shell * (len(surv) / len(used)) / PAIR if len(used) else 0.0
        found = []
        for i in used:
            for _ in range(PAIR):
                _, eta, k126, k10, mix10 = draws[cyc % len(draws)]
                cyc += 1
                ld = dict(zip(U.QUARTICS_210, (float(x) for x in lam[i])))
                p3 = U.potential_point(ctx, ld, eta, dict(k126), k10, mix10, args[2], args[3])[2]
                if p3 is not None:
                    found.append({"M_I": p3["M_I"], "tau_p": p3["tau_p"], "lam": ld, "eta": eta, "w": w_set})
        tested = found[:CAP[1]]
        for p_ in tested:
            p_["global"] = vac.test(p_["lam"], p_["eta"], dirs)[0] <= 1 + 1e-9
            p_["w_g"] = p_["w"] * len(found) / len(tested)
        pts.extend(found)
        stats.append({"s": s_, "shell": n_shell, "pre": len(idx), "planck": len(surv), "used": len(used), "viable": len(found),
                      "tested": len(tested), "global": sum(p_["global"] for p_ in tested), "w_viable": w_set * len(found),
                      "w_global": sum(p_["w_g"] for p_ in tested if p_["global"])})
        prev = s_
    return pts, stats


def wquantiles(vals, ws):
    """Weighted 1/6, 1/2, 5/6 quantiles (the smallest value whose cumulative weight reaches each)."""
    if not vals:
        return (math.nan,) * 3
    pairs = sorted(zip(vals, ws))
    tot = sum(w for _, w in pairs)
    out = []
    for q in (1 / 6, 1 / 2, 5 / 6):
        acc = 0.0
        for v, w in pairs:
            acc += w
            if acc >= q * tot:
                out.append(v)
                break
    return tuple(out)


def run_down(bet, b, lam_p, g_gut, t_gut, t_p, dirs, grid, steps, every=20, bound=None):
    """All points at once: the four quartics from M_P down to M_GUT by RK4 (g by its closed one-loop form). Alive while
    |lambda| <= the box at every step, positive along T9's directions at every step and on the singlet sphere every
    `every` steps and at M_GUT (bound: the perturbativity bound, the box by default). Returns (lambda at M_GUT, alive)."""
    lam_max = U.num("potential_lambda_max") if bound is None else bound
    pairs = bet["pairs"]
    m = bet["M"]
    c16 = 16 * math.pi ** 2

    def g2(t):
        return 1 / (1 / g_gut ** 2 - 2 * float(b) * (t - t_gut) / c16)

    def rhs(lam, t):
        quad = np.stack([lam[:, i] * lam[:, j] for i, j in pairs], axis=1)
        gg = g2(t)
        return (quad @ m.T + bet["lin"][0] * gg * lam + bet["K"] * gg * gg) / c16
    lam = np.array(lam_p, dtype=float)
    alive = np.ones(len(lam), dtype=bool)
    n = int(math.ceil((t_p - t_gut) * steps))
    h = -(t_p - t_gut) / n
    t = t_p
    dirs, grid = np.array(dirs), np.array(grid)
    for i in range(n + 1):
        bad = (np.max(np.abs(lam), axis=1) > lam_max) | (np.min(lam @ dirs.T, axis=1) <= 0)
        if i % every == 0 or i == n:
            idx = np.nonzero(alive & ~bad)[0]
            for c0 in range(0, len(idx), 20000):
                sl = idx[c0:c0 + 20000]
                bad[sl] |= np.min(lam[sl] @ grid.T, axis=1) <= 0
        alive &= ~bad
        lam[~alive] = 0.0
        if i == n:
            break
        k1 = rhs(lam, t)
        k2 = rhs(lam + h / 2 * k1, t + h / 2)
        k3 = rhs(lam + h / 2 * k2, t + h / 2)
        k4 = rhs(lam + h * k3, t + h)
        lam = lam + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        t = t_p + (i + 1) * h
    return lam, alive


def gut_points(ctx, draws, lams, args):
    """T15h's tests at M_GUT (potential_point) with the given quartics; the full points (with the 126 and the 10)."""
    heavy, alpha_gut, tau0, m_i0 = args[:4]
    out = []
    for (lam0, eta, k126, k10, mix10), lam in zip(draws, lams):
        if lam is None:
            continue
        ld = dict(zip(U.QUARTICS_210, (float(x) for x in lam)))
        p3 = U.potential_point(ctx, ld, eta, dict(k126), k10, mix10, tau0, m_i0)[2]
        if p3 is not None:
            out.append({"M_I": p3["M_I"], "tau_p": p3["tau_p"], "params": {"lam": ld, "eta": eta}, "m2_min": p3["m2_min"]})
    return out


def quantiles(v):
    return VS.quantiles(v)


def summ_p(sel, lim, mt_of):
    """Quantiles over full points (M_I, tau_p, R's M_t), and the 210 quartics at M_GUT."""
    return {"n": len(sel), "M_I": quantiles([p_["M_I"] for p_ in sel]), "tau": quantiles([p_["tau_p"] for p_ in sel]),
            "superk": sum(p_["tau_p"] > lim for p_ in sel) / len(sel) if sel else math.nan,
            "M_t": quantiles([mt_of(p_["M_I"]) for p_ in sel]),
            "M_I_range": (min(p_["M_I"] for p_ in sel), max(p_["M_I"] for p_ in sel)) if sel else None}


def VS_curve_range():
    """The M_I range over which R's M_t curve was computed (theory/ps15_threshold_selection.py's grid)."""
    import re
    with open(os.path.join(ROOT, "results", "theory", "ps15_threshold_selection.txt"), encoding="utf-8") as fh:
        v = [float(a) for a in re.findall(r"M_I = ([0-9.e+]+) GeV: M_t =", fh.read())]
    return min(v), max(v)


def main():
    t0 = time.perf_counter()
    sm = B.sm_check()
    bet = exact_betas()
    b = gauge_b()
    (pts, dirs, t15h, lim), base, args, kw = gut_base()
    m_gut, a_gut = base["M_GUT"], base["alpha_GUT"]
    m_p = U.planck_units()["E_P_GeV"]
    vac = VS.Vacua()
    dirs_n = [[d_[q] / d_["S2"] ** 2 for q in U.QUARTICS_210] for d_ in dirs]
    grid_n = [[inv[q] / inv["S2"] ** 2 for q in U.QUARTICS_210] for _, inv in vac.grid]
    run = Runner(bet, b, dirs_n, grid_n)
    t_gut, t_p, t_red = math.log(m_gut), math.log(m_p), math.log(m_p / math.sqrt(8 * math.pi))
    g0 = math.sqrt(4 * math.pi * a_gut)
    rows = []
    for p_ in pts:
        lam = [p_["params"]["lam"][q] for q in U.QUARTICS_210]
        fail, y = run.run(lam, g0, t_gut, t_p)
        ok_t = [f for f in (fail["box"], fail["bounded"]) if f is not None]
        reach = min(ok_t) if ok_t else math.inf
        rows.append({"p": p_, "lam": lam, "fail": fail, "reach": reach, "g_P": y[4]})
    keep_p = [r_ for r_ in rows if r_["reach"] == math.inf]
    keep_red = [r_ for r_ in rows if r_["reach"] > t_red]
    keep_loose = [r_ for r_ in rows if (fail_ := [f for f in (r_["fail"]["loose"], r_["fail"]["bounded"]) if f is not None])
                  == [] or min(fail_) > t_p]
    for r_ in keep_red:
        r_["global"] = vac.test(r_["p"]["params"]["lam"], r_["p"]["params"]["eta"], dirs)[0] <= 1 + 1e-9
    mt_of = VS.r_curve()

    def summ(sel):
        return {"n": len(sel), "M_I": quantiles([r_["p"]["M_I"] for r_ in sel]),
                "tau": quantiles([r_["p"]["tau_p"] for r_ in sel]),
                "superk": sum(r_["p"]["tau_p"] > lim for r_ in sel) / len(sel) if sel else math.nan,
                "M_t": quantiles([mt_of(r_["p"]["M_I"]) for r_ in sel]),
                "lam_range": [(min(r_["lam"][a] for r_ in sel), max(r_["lam"][a] for r_ in sel)) for a in range(4)] if sel else None}
    reach_all = sorted(r_["reach"] for r_ in rows)
    # Part B: the box at M_P, the couplings run down
    ctx, draws = replay_draws(args[0], args[1], int(kw["points"]))
    ident = gut_points(ctx, draws, [d_[0] for d_ in draws], args)
    lam_p = np.array([d_[0] for d_ in draws])
    steps = int(U.NUMERICS["rg_steps_per_efold"])
    down = {}
    for nm, bound in (("box", None), ("loose", LOOSE)):
        lam_g, alive = run_down(bet, b, lam_p, g0, t_gut, t_p, dirs_n, grid_n, steps, bound=bound)
        gp = gut_points(ctx, draws, [lam_g[i] if alive[i] else None for i in range(len(draws))], args)
        for p_ in gp:
            p_["global"] = vac.test(p_["params"]["lam"], p_["params"]["eta"], dirs)[0] <= 1 + 1e-9
        lam_alive = lam_g[alive]
        down[nm] = {"alive": int(alive.sum()), "viable": summ_p(gp, lim, mt_of),
                    "global": summ_p([p_ for p_ in gp if p_["global"]], lim, mt_of),
                    "lam_q": [quantiles(list(lam_alive[:, a])) for a in range(4)] if len(lam_alive) else None,
                    "lam1_range": (float(lam_alive[:, 0].min()), float(lam_alive[:, 0].max())) if len(lam_alive) else None}
    cond = {}
    for nm, bound in (("loose", LOOSE), ("box", U.num("potential_lambda_max"))):
        cp, st = conditioned(bet, b, ctx, draws, args, dirs_n, grid_n, dirs, vac, g0, t_gut, t_p, bound)
        glob = [p_ for p_ in cp if p_.get("global")]

        def wsum(sel, key):
            return {"n": len(sel), "n_eff": (sum(p_[key] for p_ in sel) ** 2 / sum(p_[key] ** 2 for p_ in sel)) if sel else 0,
                    "M_I": wquantiles([p_["M_I"] for p_ in sel], [p_[key] for p_ in sel]),
                    "tau": wquantiles([p_["tau_p"] for p_ in sel], [p_[key] for p_ in sel]),
                    "superk": (sum(p_[key] for p_ in sel if p_["tau_p"] > lim) / sum(p_[key] for p_ in sel)) if sel else math.nan,
                    "M_t": wquantiles([mt_of(p_["M_I"]) for p_ in sel], [p_[key] for p_ in sel]),
                    "M_I_range": (min(p_["M_I"] for p_ in sel), max(p_["M_I"] for p_ in sel)) if sel else None}
        cond[nm] = {"stats": st, "viable": wsum(cp, "w"), "global": wsum(glob, "w_g")}
    curve_rng = VS_curve_range()
    return {"cond": cond, "tried": len(draws), "ident": summ_p(ident, lim, mt_of), "down": down, "curve_range": curve_rng,
            "sm": sm, "bet": bet, "b": b, "M_GUT": m_gut, "alpha_GUT": a_gut, "M_P": m_p, "lim": lim,
            "t15h": {"M_I": t15h["M_I_quantiles"], "tau": t15h["tau_p_quantiles"]},
            "all": summ(rows), "planck": summ(keep_p), "reduced": summ(keep_red), "loose": summ(keep_loose),
            "planck_global": summ([r_ for r_ in keep_p if r_["global"]]),
            "reduced_global": summ([r_ for r_ in keep_red if r_["global"]]),
            "fail_kind": {k: sum(1 for r_ in rows if r_["reach"] < math.inf and r_["fail"][k] == r_["reach"])
                          for k in ("box", "bounded")},
            "reach_q": [math.exp(x) if x < math.inf else math.inf for x in quantiles(reach_all)],
            "g_P": rows[0]["g_P"] if rows else math.nan, "elapsed": time.perf_counter() - t0}


def _q(v, fmt):
    return ", ".join(format(x, fmt) for x in v)


def report(o):
    bet = o["bet"]
    w = ["=" * 78, "PS+15's GUT SPECTRUM WITH THE 210 PERTURBATIVE AND BOUNDED UP TO THE PLANCK MASS", "=" * 78]
    names = ("l1", "l2", "l3", "l4")
    w.append("  The 210's one-loop quartic betas (16 pi^2 beta_a; V = sum lambda_a Q_a/576, T9's invariants):")
    def fr(x):
        return Fr(round(x * GRID18), GRID18)
    for a in range(4):
        terms = [(fr(bet["M"][a][i]), f" {names[b_]} {names[c_]}") for i, (b_, c_) in enumerate(bet["pairs"]) if bet["M"][a][i] != 0]
        terms += [(fr(bet["lin"][0]), f" g^2 {names[a]}"), (fr(bet["K"][a]), " g^4")]
        txt = "".join((" - " if c < 0 else " + ") + f"{abs(c)}{v}" for c, v in terms)
        w.append(f"    beta_{names[a]}: " + txt[3:] if not txt.startswith(" - ") else f"    beta_{names[a]}: -" + txt[3:])
    w.append(f"  SO(10) gauge coupling above M_GUT: b = {o['b']} (16 pi^2 beta_g = b g^3); from M_GUT = {o['M_GUT']:.3e} GeV"
             f" (1/alpha_GUT = {1 / o['alpha_GUT']:.2f}) to M_P = {o['M_P']:.3e} GeV, {math.log(o['M_P'] / o['M_GUT']):.2f} e-folds;"
             f" g(M_P) = {o['g_P']:.4f}.")
    a = o["all"]
    w.append(f"  Part T15h's viable potentials: {a['n']}. Where they first fail (the box |lambda| <= 1 or boundedness),"
             f" 1/6, 1/2, 5/6: " + ", ".join("never" if x == math.inf else f"{x:.1e}" for x in o["reach_q"]) + " GeV;")
    w.append(f"  failing first by the box: {o['fail_kind']['box']}, by boundedness: {o['fail_kind']['bounded']}.")
    w.append("  Kept:")
    rows = [("all viable", a), ("to M_P/sqrt(8 pi)", o["reduced"]), ("to M_P", o["planck"]),
            ("to M_P, |lambda| <= 4 pi", o["loose"]), ("to M_P/sqrt(8 pi), vacuum global", o["reduced_global"]),
            ("to M_P, vacuum global", o["planck_global"])]
    w.append("    condition                          n    M_I (GeV) 1/6, 1/2, 5/6       tau_p (yr) 1/6, 1/2, 5/6      >SK    R's M_t")
    for nm, s in rows:
        if s["n"]:
            w.append(f"    {nm:33s} {s['n']:4d}   {_q(s['M_I'], '.1e')}   {_q(s['tau'], '.1e')}   {100 * s['superk']:3.0f} %  "
                     + _q(s["M_t"], ".2f"))
        else:
            w.append(f"    {nm:33s} {s['n']:4d}")
    w.append("  So no potential T15h keeps at M_GUT is a theory up to M_P: the 210's own couplings (1744 l1^2) and its gauge loops"
             " (108 g^4 on l3, l4) carry them out of any perturbative range within an e-fold.")
    w.append("")
    w.append(f"  With the box at M_P instead (T15h's {o['tried']} draws, the 210's quartics read at M_P, run down; every other"
             " coupling as drawn):")
    for nm, lab in (("box", "|lambda| <= 1 at every scale"), ("loose", "|lambda| <= 4 pi at every scale (no Landau pole)")):
        d = o["down"][nm]
        w.append(f"    {lab}: {d['alive']} draws stay perturbative and bounded down to M_GUT"
                 f" ({100 * d['alive'] / o['tried']:.1f} %).")
        if d["lam_q"]:
            w.append("      their quartics at M_GUT, 1/6, 1/2, 5/6: " + "; ".join(f"{names[a]} " + _q(d["lam_q"][a], "+.3f")
                                                                          for a in range(4))
                     + f" (l1 within {d['lam1_range'][0]:+.3f}..{d['lam1_range'][1]:+.3f})")
    w.append("    condition                          n    M_I (GeV) 1/6, 1/2, 5/6       tau_p (yr) 1/6, 1/2, 5/6      >SK    R's M_t")

    def line(nm, s_):
        if s_["n"]:
            return (f"    {nm:33s} {s_['n']:4d}   {_q(s_['M_I'], '.1e')}   {_q(s_['tau'], '.1e')}   {100 * s_['superk']:3.0f} %  "
                    + _q(s_["M_t"], ".2f"))
        return f"    {nm:33s} {s_['n']:4d}"
    w.append(line("T15h (box at M_GUT)", o["ident"]))
    for nm, lab in (("box", "|lambda| <= 1"), ("loose", "|lambda| <= 4 pi")):
        w.append(line(f"box at M_P, {lab}", o["down"][nm]["viable"]))
        w.append(line(f"  and the vacuum global", o["down"][nm]["global"]))
    w.append("  So couplings of order one at M_P never give the Pati-Salam vacuum: running down, lambda_3 turns positive and the"
             " (15,1,1) and (10,2,2), whose masses come from the quartics alone, go tachyonic.")
    w.append("")
    w.append("  T15h's own prior (uniform in the box at M_GUT) conditioned on the 210 staying perturbative and bounded up to M_P:"
             f" nested cubes |lambda| <= {', '.join(f'{x:g}' for x in SHELLS)} ({', '.join(f'{x:d}' for x in N_SHELL)} draws), each surviving set")
    w.append(f"  paired with {PAIR} of T15h's draws of eta, the 126's and the 10's couplings; weights by shell volume.")
    for nm, lab in (("loose", "|lambda| <= 4 pi"), ("box", "|lambda| <= 1")):
        c = o["cond"][nm]
        w.append(f"    {lab}:  shell  sets in shell  pass tree tests  reach M_P  viable points  vacuum global (tested)")
        for st in c["stats"]:
            w.append(f"      {st['s']:5g}   {st['shell']:8d}   {st['pre']:8d}   {st['planck']:8d}   {st['viable']:8d}"
                     f"   {st['global']:5d} ({st['tested']})")
        tot = sum(st["w_viable"] for st in c["stats"])
        if tot > 0:
            w.append("      weight by shell (viable): " + ", ".join(f"{st['s']:g}: {100 * st['w_viable'] / tot:.0f} %" for st in c["stats"]))
    w.append("    condition                          n    M_I (GeV) 1/6, 1/2, 5/6       tau_p (yr) 1/6, 1/2, 5/6      >SK    R's M_t")
    w.append(line("T15h (box at M_GUT)", o["ident"]))
    for nm, lab in (("loose", "4 pi to M_P"), ("box", "box to M_P")):
        w.append(line(f"T15h's prior, {lab}", o["cond"][nm]["viable"]))
        w.append(line(f"  and the vacuum global", o["cond"][nm]["global"]))
    w.append("    (effective sample sizes, (sum w)^2/sum w^2: " + "; ".join(
        f"{lab} {o['cond'][nm]['viable']['n_eff']:.1f}, global {o['cond'][nm]['global']['n_eff']:.1f}"
        for nm, lab in (("loose", "4 pi"), ("box", "box"))) + ")")
    best = o["cond"]["loose"]["global"]
    if best["n"]:
        wa = math.log(a["tau"][2] / a["tau"][0])
        wk = math.log(best["tau"][2] / best["tau"][0])
        w.append(f"  Against T15h (4 pi to M_P, vacuum global): the 1/6-5/6 band in ln tau {wa:.2f} -> {wk:.2f}, in ln M_I"
                 f" {math.log(a['M_I'][2] / a['M_I'][0]):.2f} -> {math.log(best['M_I'][2] / best['M_I'][0]):.2f}; all M_I within"
                 f" {best['M_I_range'][0]:.1e}-{best['M_I_range'][1]:.1e} GeV.")
        lo_c, hi_c = o["curve_range"]
        if best["M_I_range"][0] < lo_c * (1 - 1e-9) or best["M_I_range"][1] > hi_c * (1 + 1e-9):
            w.append(f"  (R's M_t curve spans {lo_c:.2e}-{hi_c:.2e} GeV; beyond it the end value is used.)")
    w.append("  Caveat: the kept quartics are small (the heavy 210 states sit below M_GUT), where one-loop corrections to those"
             " masses are of the tree size; their sign is not computed here.")
    sm = o["sm"]
    checks = [("the general formula reproduces the Standard-Model beta_lambda (relative < 1e-12)", abs(sm[0] / sm[1] - 1) < 1e-12),
              (f"the 210's Dynkin index is 56 and its Casimir 12 on every component ({bet['index']:.6f}, "
               f"{bet['casimir'][0]:.6f}-{bet['casimir'][1]:.6f})",
               abs(bet["index"] - 56) < 1e-9 and abs(bet["casimir"][0] - 12) < 1e-9 and abs(bet["casimir"][1] - 12) < 1e-9
               and bet["casimir"][2] < 1e-12),
              ("the O(210) limit: beta_l1 at l1 alone is 8 (N + 8) = 1744, and the gauge term -3 C2 4 g^2 = -144 g^2",
               bet["M"][0][0] == 1744 and all(bet["M"][a][0] == 0 for a in range(1, 4)) and bet["lin"][0] == -144),
              (f"the projection on the four invariants closes (residual {bet['residual']:.1e}) and the coefficients sit on"
               f" the 1/{GRID18} grid (largest deviation {bet['dev']:.1e})", bet["residual"] < 1e-10 and bet["dev"] < 1e-9),
              ("the replayed scan reproduces Part T15h's quantiles", all(abs(x / y - 1) < 1e-9 for x, y in
               list(zip(a["M_I"], o["t15h"]["M_I"])) + list(zip(a["tau"], o["t15h"]["tau"])))),
              (f"T15h's draws replayed in order, with the quartics at M_GUT, give its {o['ident']['n']} viable points and quantiles",
               o["ident"]["n"] == a["n"] and all(abs(x / y - 1) < 1e-9 for x, y in
                                                 list(zip(o["ident"]["M_I"], o["t15h"]["M_I"])) + list(zip(o["ident"]["tau"], o["t15h"]["tau"]))))]
    w.append("")
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    return "\n".join(w)


if __name__ == "__main__":
    o = main()
    print(report(o))
    print(f"Elapsed: {o['elapsed']:.1f} s")
