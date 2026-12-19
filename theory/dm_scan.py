"""Which dark matter can PS+15 carry? Every minimal candidate, counted (registered before any run).

WHY. Dark matter is known only through gravity: the CMB, galaxies and lensing measure its density, Omega_c h^2 = 0.1200.
Part AA3 of sims/so10_flavour.py turns that measurement into a particle: a multiplet with gauge interactions only
freezes out with Omega_c h^2 at one mass, and that mass enters the PS+15 chain's running. AA3 tried three candidates
(the inert scalar doublet, a fermion doublet, a fermion triplet) and kept the doublet. Three is a short menu: whether a
match is evidence depends on how many options were tried and how many work. This script tries the whole menu the
literature defines and counts.

THE MENU (fixed by the literature, not chosen here): Cirelli, Fornengo and Strumia's minimal dark matter
(hep-ph/0512090, table 1), the 13 SU(2)_L x U(1)_Y multiplets with a neutral member and no Landau pole below the Planck
scale: n = 2 to 5 with every allowed hypercharge, scalar and fermion, and the real scalar septuplet. A scalar with Y = 0
is real (g_X = n), with Y != 0 complex (2n); a fermion with Y = 0 Majorana (2n), with Y != 0 Dirac (4n).
THE SHARE. Each candidate makes a fraction f of Omega_c, f = 1, 1/2, 1/4, 1/10, the rest being the QCD axion (Part V2
allows it; an axion does not change the running). 13 x 4 = 52 configurations.

PER CONFIGURATION (the sim's own routines, nothing refitted):
  mass: freeze-out at f Omega_c h^2 (sims/so10_flavour.py's dm_relic_mass: CFS eqs. 11-13, tree-level s-wave, couplings
      at M_Z), the candidate's multiplet added to the SM stage of PS+15 from that mass to M_I (chain_b, two loops);
  U, unification: the PS+15 chain solved at two loops (solve_chain) is consistent, solved (residual <= 100 unif_tol, the
      sim's filter in chain_thresholds), with 0 < alpha_GUT < 1 and M_I < M_GUT;
  P, the proton: tau(p -> e+ pi0) (proton_lifetime, the chain's running and A_L) above Super-K's 2.4e34 yr;
  H, the Higgs mass: the edge rule lambda_SM(M_I) = 0 (lambda_at_scale, three-loop SM running from the measured inputs)
      gives m_h; H holds if it is within 2 sigma of 125.20 GeV, sigma = PS+15's error budget (2.64 GeV, mostly GUT
      thresholds; README) and the measurement's 0.11 in quadrature;
  robustness: U, P and H again with the mass x 2 and / 2 (the tree-level s-wave mass is uncertain: the Sommerfeld effect
      moves the heavier multiplets' masses by up to a factor 2).
A configuration survives if U, P and H hold. The candidate's predictions are then its mass, M_I, M_GUT, tau_p and m_h,
with CFS's charged-neutral splitting and spin-independent cross section quoted beside (not computed here).

READING (fixed now). The count of surviving configurations out of 52, per f and per candidate. If the inert scalar doublet
is the only candidate that survives at f = 1, AA3's choice was forced by the conditions (the match counts as evidence);
if several survive, the dark-matter row is not unique and each survivor is a separate prediction; if the doublet does not
survive, AA3's choice is in doubt.

LEFT OUT, STATED. The Sommerfeld effect and bound states (only the factor-2 robustness); the candidates' quartic couplings
(for the inert doublet they raise the mass to 573-676 GeV, Part T15i); their effect on lambda_SM's running above their
mass; direct detection (a Y != 0 candidate needs a splitting of its neutral state, from quartics or dimension-5 operators,
to escape Z exchange; CFS's table marks the candidates that decay through dimension-5 operators, quoted beside); which
SO(10) representation carries each candidate and with which parity (Part AA1 has it for the three it tried); GUT-scale
thresholds (in the 2.64 GeV and not per candidate).

SELF-CHECKS (tolerances set here, before the run).
  (a) AA3 reproduced: the inert doublet at f = 1 gives sims/so10_flavour.py's PS+15 M_I and M_GUT (1e-9 relative)
      and its edge Higgs mass, 125.15 GeV as printed (results/sims/so10_flavour.txt; within 0.005).
  (b) CFS's table 1: at their Omega h^2 = 0.110 each of the 13 masses within 5 % of the printed value (the sim's check:
      3 %, three candidates; the table's own error is 2-3 %, its g_SM and couplings differ slightly).
  (c) the running of a real scalar is half a complex one's (one and two loops, exact) and a Majorana triplet adds
      b_2 = 4/3 (exact).

    python theory/dm_scan.py
"""
import math
import os
import sys
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "sims"))
import so10_flavour as S  # noqa: E402

LITERATURE = {
    "cfs_table1": {
        "source": "Cirelli, Fornengo, Strumia 2006 (hep-ph/0512090), table 1: the minimal dark-matter candidates (SU(2)_L n,"
                  " Y, spin), the mass giving Omega h^2 = 0.110 (TeV), the charged-neutral splitting (MeV), and sigma_SI"
                  " (1e-45 cm^2); parentheses: decays through dimension-5 operators",
        "Omega_h2": "0.110",
        "rows": [  # n, Y, spin, mass TeV, splitting MeV, sigma_SI, dimension-5 decay
            (2, "1/2", "scalar", "0.54", 350, "0.2", False), (2, "1/2", "fermion", "1.1", 341, "0.2", False),
            (3, "0", "scalar", "2.0", 166, "1.3", False), (3, "0", "fermion", "2.4", 166, "1.3", False),
            (3, "1", "scalar", "1.6", 540, "1.7", False), (3, "1", "fermion", "1.8", 525, "1.7", False),
            (4, "1/2", "scalar", "2.4", 353, "1.6", False), (4, "1/2", "fermion", "2.4", 347, "1.6", True),
            (4, "3/2", "scalar", "2.9", 729, "7.5", False), (4, "3/2", "fermion", "2.6", 712, "7.5", True),
            (5, "0", "scalar", "5.0", 166, "12", True), (5, "0", "fermion", "4.4", 166, "12", False),
            (7, "0", "scalar", "8.5", 166, "46", False)]},
}
COMPARISONS = {
    "m_h_sigma_PS15": {"value": "2.64", "source": "README: PS+15's Higgs error budget at its threshold (every error the sim"
                                                   " computes, GUT thresholds and the matching at M_I included)"},
}
NUMERICS = {"fractions": (1.0, 0.5, 0.25, 0.1), "n_sigma": 2.0, "mass_factors": (0.5, 2.0), "mh_bracket": (90.0, 170.0),
            "root_iter": 60,
            # added after registration, before any output (the first full run hung): a two-loop Newton iterate with
            # ln(mu/GeV) beyond this (mu > 1e40 GeV, 21 decades above the Planck mass) is a solver blow-up, counted as
            # "does not unify" and reported separately; the sim's RK4 would need ~1e9 steps to run up there
            "ln_mu_max": math.log(1e40)}


class Diverged(Exception):
    pass


def candidates():
    out = []
    for n, y, spin, m_tev, split, ssi, d5 in LITERATURE["cfs_table1"]["rows"]:
        y = Fr(y)
        if spin == "scalar":
            g_x = n if y == 0 else 2 * n
            fields = [((y, n, 1), "scalar", Fr(1, 2) if y == 0 else 1)]
            kind = "real scalar" if y == 0 else "complex scalar"
        else:
            g_x = 2 * n if y == 0 else 4 * n
            fields = [((y, n, 1), "weyl", 1)] if y == 0 else [((y, n, 1), "weyl", 1), ((-y, n, 1), "weyl", 1)]
            kind = "Majorana fermion" if y == 0 else "Dirac fermion"
        out.append({"name": f"{kind} ({n}, {y})", "n": n, "Y": y, "spin": spin, "g_x": g_x, "fields": fields,
                    "cfs_TeV": float(m_tev), "split_MeV": split, "sigma_SI": float(ssi), "d5": d5})
    return out


def relic_mass(c, omega_h2):
    key = "__scan__"
    S.DM_CANDIDATES[key] = (c["n"], c["Y"], c["spin"], c["g_x"], c["fields"])
    try:
        return S.dm_relic_mass(key, omega_h2)["M_GeV"]
    finally:
        del S.DM_CANDIDATES[key]


def su2_rep(n):
    """(Dynkin index T, Casimir C2) of SU(2)'s n-plet, spin j = (n-1)/2: C2 = j(j+1) = (n^2-1)/4 and
    T = n C2 / 3 = n(n^2-1)/12 (e.g. Slansky 1981, table; the sim tabulates n <= 3, check (d))."""
    return Fr(n * (n * n - 1), 12), Fr(n * n - 1, 4)


def running(c):
    # added after registration, before any output (the first full run stopped at the first 4-plet): the sim's
    # _rep_info tabulates SU(2) only up to the triplet, so SU(2) reps come from su2_rep during this call
    rep = S._rep_info
    S._rep_info = lambda g, d: su2_rep(d) if g == "SU2" and d > 1 else rep(g, d)
    try:
        return _running(c)
    finally:
        S._rep_info = rep


def _running(c):
    return S.chain_b(("U1", "SU2", "SU3"), [((y, d2, d3), "weyl" if k == "weyl" else "scalar", cp)
                                             for _, d3, d2, y, k, cp in S.SM_FIELDS] + c["fields"], S.GUT_NORM)


class Judge:
    def __init__(self):
        self.x = S._float_inputs()
        runner = S.FlavourRunner(self.x, int(S.num("rg_steps_per_efold")))
        self.a_l = S.proton_long_distance(runner, self.x)
        self.crit = {"smdr": S.smdr_offsets()}      # the sim's anchoring of the SM couplings at M_t
        self.tau_lim = S._comparison("tau_p_e_pi0")[0]
        self.tau_hk = S._comparison("tau_p_e_pi0_HK")[0]
        self.mh = S._comparison("m_h")
        self.sig_h = math.hypot(float(COMPARISONS["m_h_sigma_PS15"]["value"]), self.mh[1])

    def chain(self, m, b):
        ch = dict(S.so10_chains()["PS+15"])
        ch["sm_step"] = (m, b[0], b[1])
        return ch

    def m_h(self, m_i):
        lo, hi = NUMERICS["mh_bracket"]
        f = lambda m_: S.lambda_at_scale(self.crit, m_, m_i)
        if f(lo) * f(hi) > 0:
            return math.nan
        for _ in range(NUMERICS["root_iter"]):
            mid = (lo + hi) / 2
            if f(lo) * f(mid) <= 0:
                hi = mid
            else:
                lo = mid
        return (lo + hi) / 2

    def judge(self, m, b):
        ch = self.chain(m, b)
        run = S._run_inv

        def guarded(inv, b1, b2, t0, t1, loops):
            if max(abs(t0), abs(t1)) > NUMERICS["ln_mu_max"]:
                raise Diverged
            return run(inv, b1, b2, t0, t1, loops)
        S._run_inv = guarded
        try:
            sol = S.solve_chain(ch, self.x, 2)
        except Diverged:
            return {"U": False, "P": False, "H": False, "M_I": None, "M_GUT": None, "diverged": True}
        finally:
            S._run_inv = run
        # the sim's filter for a solved chain (chain_thresholds: residual <= 100 unif_tol), and a positive alpha_GUT
        u = bool(sol["consistent"] and sol["residual"] <= S.num("unif_tol") * 100 and 0 < sol["alpha_GUT"] < 1
                 and sol["M_I"] < sol["M_GUT"])
        if not u:
            return {"U": False, "P": False, "H": False, "M_I": sol.get("M_I"), "M_GUT": sol.get("M_GUT")}
        tau = S.proton_lifetime(self.x, sol["M_GUT"], sol["alpha_GUT"], None, self.a_l, ch, sol)
        mh = self.m_h(sol["M_I"])
        return {"U": u, "P": tau > self.tau_lim, "H": abs(mh - self.mh[0]) <= NUMERICS["n_sigma"] * self.sig_h,
                "M_I": sol["M_I"], "M_GUT": sol["M_GUT"], "tau": tau, "m_h": mh}


def main():
    t0 = time.perf_counter()
    J = Judge()
    om_c = S._comparison("Omega_c_h2")[0]
    cands = candidates()
    lines = []
    w = lines.append
    bar = "=" * 110
    w(bar)
    w("WHICH DARK MATTER CAN PS+15 CARRY? EVERY MINIMAL CANDIDATE, COUNTED (theory/dm_scan.py)")
    w(bar)
    w(f"  Omega_c h^2 = {om_c} (measured through gravity); the menu: CFS's 13 minimal candidates; shares f = "
      + ", ".join(f"{f_:g}" for f_ in NUMERICS["fractions"]) + " (the rest: the axion).")
    w(f"  Conditions: U (unifies, two loops), P (tau_p > {J.tau_lim:.1e} yr), H (|m_h - {J.mh[0]}| <= "
      f"{NUMERICS['n_sigma']:g} x {J.sig_h:.2f} GeV); robust: also at the mass x 1/2 and x 2.")
    w("")
    rows = []
    for c in cands:
        b = running(c)
        for f_ in NUMERICS["fractions"]:
            m = relic_mass(c, f_ * om_c)
            r = J.judge(m, b)
            rob = [J.judge(m * k_, b) for k_ in NUMERICS["mass_factors"]]
            r.update({"cand": c, "f": f_, "M": m, "robust": all(x_["U"] and x_["P"] and x_["H"] for x_ in rob),
                      "ok": r["U"] and r["P"] and r["H"],
                      "n_div": sum(bool(x_.get("diverged")) for x_ in [r] + rob)})
            rows.append(r)
    w(f"  {'candidate (n, Y)':30s} {'f':>5s} {'M GeV':>8s}  U P H  {'M_I':>9s} {'M_GUT':>9s} {'tau_p yr':>9s} {'m_h':>7s}  robust")
    w("  " + "-" * 105)
    for r in rows:
        mark = lambda k: "+" if r[k] else "-"
        tail = (f"{r['M_I']:9.2e} {r['M_GUT']:9.2e} {r['tau']:9.2e} {r['m_h']:7.2f}" if r["U"]
                else f"{'no unification (solver diverged)' if r.get('diverged') else 'no unification':>39s}")
        w(f"  {r['cand']['name']:30s} {r['f']:5.2f} {r['M']:8.0f}  {mark('U')} {mark('P')} {mark('H')}  {tail}"
          f"  {'yes' if r['robust'] else ('no' if r['ok'] else '')}")
    w("")
    w("THE COUNT")
    w("-" * 110)
    n_ok = sum(r["ok"] for r in rows)
    w(f"  {n_ok} of {len(rows)} configurations survive U, P and H ({sum(r['ok'] and r['robust'] for r in rows)} robustly);"
      f" unify: {sum(r['U'] for r in rows)}; unify with the proton: {sum(r['U'] and r['P'] for r in rows)}")
    w(f"  solver blow-ups (Newton iterate beyond 1e40 GeV, counted as no unification): "
      f"{sum(r['n_div'] for r in rows)} of {3 * len(rows)} chain solves")
    for f_ in NUMERICS["fractions"]:
        s_ = [r["cand"]["name"] for r in rows if r["f"] == f_ and r["ok"]]
        w(f"  f = {f_:4g}: {len(s_)} of {len(cands)}: " + ("; ".join(s_) if s_ else "none"))
    full = [r for r in rows if r["f"] == 1.0 and r["ok"]]
    doublet = next(r for r in rows if r["f"] == 1.0 and r["cand"]["n"] == 2 and r["cand"]["spin"] == "scalar")
    w("")
    w("PREDICTIONS OF THE SURVIVORS AT f = 1 (the mass is tree-level s-wave, gauge interactions only)")
    w("-" * 110)
    for r in full:
        c = r["cand"]
        w(f"  {c['name']:30s} M = {r['M'] / 1000:.2f} TeV; M_I = {r['M_I']:.2e}, M_GUT = {r['M_GUT']:.2e} GeV;"
          f" tau_p = {r['tau']:.1e} yr ({'within' if r['tau'] < J.tau_hk else 'beyond'} Hyper-K's {J.tau_hk:.1e});"
          f" m_h = {r['m_h']:.2f} GeV; CFS: splitting {c['split_MeV']} MeV, sigma_SI {c['sigma_SI']}e-45 cm^2"
          + ("; decays through dimension 5 unless forbidden" if c["d5"] else ""))
    if not full:
        w("  none")
    word = ("FORCED" if [r["cand"]["name"] for r in full] == [doublet["cand"]["name"]]
            else "NOT UNIQUE" if doublet["ok"] else "IN DOUBT")
    w("")
    w(f"  RESULT: the inert scalar doublet as PS+15's dark matter is {word}: "
      + {"FORCED": "it is the only minimal candidate that survives at f = 1.",
         "NOT UNIQUE": f"{len(full)} minimal candidates survive at f = 1; each is a separate prediction.",
         "IN DOUBT": "it does not survive the conditions at f = 1."}[word])
    w("")
    w("SELF-CHECKS")
    w("-" * 110)
    res = []
    base = S.solve_chain(S.so10_chains()["PS+15"], J.x, 2)
    dev_a = max(abs(doublet["M_I"] / base["M_I"] - 1), abs(doublet["M_GUT"] / base["M_GUT"] - 1))
    res.append(("(a) the inert doublet at f = 1 reproduces the sim's PS+15 M_I and M_GUT (1e-9) and m_h = 125.15 (0.005)",
                dev_a < 1e-9 and abs(doublet["m_h"] - 125.15) < 0.005, f"{dev_a:.1e}, m_h {doublet['m_h']:.3f}"))
    om_lit = float(LITERATURE["cfs_table1"]["Omega_h2"])
    dev_b = [(c["name"], relic_mass(c, om_lit) / (1000 * c["cfs_TeV"]) - 1) for c in cands]
    worst = max(dev_b, key=lambda t: abs(t[1]))
    res.append(("(b) CFS's table 1 at Omega h^2 = 0.110: all 13 masses within 5 %", abs(worst[1]) < 0.05,
                f"worst {worst[0]}: {worst[1]:+.3f}; " + ", ".join(f"{d_:+.3f}" for _, d_ in dev_b)))
    sm = [((y, d2, d3), "weyl" if k == "weyl" else "scalar", cp) for _, d3, d2, y, k, cp in S.SM_FIELDS]
    g = ("U1", "SU2", "SU3")
    b0 = S.chain_b(g, sm, S.GUT_NORM)
    br = S.chain_b(g, sm + [((Fr(0), 3, 1), "scalar", Fr(1, 2))], S.GUT_NORM)
    bc = S.chain_b(g, sm + [((Fr(0), 3, 1), "scalar", 1)], S.GUT_NORM)
    bm = S.chain_b(g, sm + [((Fr(0), 3, 1), "weyl", 1)], S.GUT_NORM)
    half = all(2 * (br[0][i] - b0[0][i]) == bc[0][i] - b0[0][i] for i in range(3)) and all(
        2 * (br[1][i][j] - b0[1][i][j]) == bc[1][i][j] - b0[1][i][j] for i in range(3) for j in range(3))
    res.append(("(c) a real scalar runs half a complex one (one and two loops); a Majorana triplet adds b_2 = 4/3",
                half and bm[0][1] - b0[0][1] == Fr(4, 3), f"{half}, {bm[0][1] - b0[0][1]}"))
    # (d) added with su2_rep, after registration and before any output
    tab = all(su2_rep(n) == S._rep_info("SU2", n) for n in (2, 3))
    q5 = next(c for c in cands if c["n"] == 5 and c["spin"] == "fermion")
    db5 = running(q5)[0][1] - b0[0][1]
    res.append(("(d) SU(2) n-plets: the general T, C2 equal the sim's table at n = 2, 3; a Majorana 5-plet adds "
                "b_2 = 20/3", tab and db5 == Fr(20, 3), f"{tab}, {db5}"))
    for name, ok, detail in res:
        w(f"  [{'PASS' if ok else 'FAIL'}] {name}  ({detail})")
    w(bar)
    w(f"  {sum(ok for _, ok, _ in res)}/{len(res)} checks pass")
    w(bar)
    w(f"Elapsed: {time.perf_counter() - t0:.0f} s")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
