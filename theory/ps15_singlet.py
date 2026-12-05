"""A theory sim: one scalar, one scale. Can PS+15's Peccei-Quinn singlet live at its B - L scale?

The repository's outputs put several scales near 1e10-1e11 GeV without any link between them: the SM vacuum's
instability scale mu_0 (Part L), PS+15's intermediate scale M_I (gauge couplings only), the axion decay constant that
misalignment needs for all the dark matter (Part V) and the leptogenesis floor (Part S). SMASH (Ballesteros, Redondo,
Ringwald, Tamarit 2017) ties the axion, the seesaw and vacuum stability to one singlet at one scale. This script asks
the same of the repository's one surviving hypothesis, PS+15 (SO(10) via Pati-Salam with the (15,2,2) near M_I, the
inert doublet of a 16, a PQ singlet), computed with its own routines (sims/so10_flavour.py), nothing fitted.

    H1  The PQ singlet sigma takes its vev at the B - L scale: v_sigma = rho v_R, v_R = M_I/g_R. rho = 1 is the
        principle; rho is scanned over [1/10, 10] (a portal quartic ratio, which nothing fixes) to show what hangs
        on it. In SO(10) the right-handed neutrinos get M_R = Y126 v_R from the 126, so sigma does not give their mass
        as in SMASH (B - L is gauged here): H1 ties the axion to v_R, and that is all it ties.

    S1  PS+15 at two loops (the unified sim's working point, reproduced) and its v_R.
    S2  sigma's PQ charge from its lowest coupling (Part V2: sigma 10 10 or sigma^2 10 10), f_a and m_a under H1.
    S3  Inflation: Part AA's plateau gives H_I; if H_I/2 pi > v_sigma, PQ is restored during inflation and the axion
        is post-inflationary (strings and walls). The largest r that keeps it pre-inflationary is printed.
    S4  After inflation, walls with N_DW > 1 are stable (V2: N_DW = 3 or 6 after SO(10)'s centre). Heavy vector-like
        quarks Q with sigma Q Qbar masses change the colour anomaly N. Every set of up to three Pati-Salam multiplets
        (4, 6, 10, 15 of SU(4), SU(2) singlets, either sign of coupling) is scanned for N_DW = 1 after the centre.
    S5  Each N_DW = 1 set runs between M_Q = r_Q M_I and M_GUT; the chain is re-solved at two loops: M_I, M_GUT,
        alpha_GUT, the proton (the unified sim's lifetime scaled by M_GUT^4/alpha_GUT^2, its leading dependence), the
        vacuum condition M_I < mu_0 (T15g).
    S6  Dark matter shared: misalignment after inflation (Part V's routine, <theta^2> = 2.15^2) gives the axion a
        floor (strings only add), the inert doublet takes the rest (Part AA3's freeze-out), and its mass feeds the
        running; solved to a fixed point. rho_max: where the axion alone overcloses.
    S7  Conditions against unknowns.

Not included: the heavy quarks' decays (a stable coloured relic would be excluded; their mixing with the 16s is not
built), string and wall contributions to the axion density (they only add), the heavy quarks below M_I (they would
split), a PQ-breaking bias that could remove N_DW > 1 walls (it fights the PQ quality bound of T15d), two-loop
thresholds. M_I, M_GUT, tau_p and mu_0 of the reference point are read from the unified and SO(10) sims' expected
outputs, as theory/ps15_inert_theory.py reads M_I.
"""
import itertools
import math
import os
import re
import sys
import time
from fractions import Fraction as Fr

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
import so10_flavour as S  # noqa: E402

RHO_BAND = (Fr(1, 10), Fr(10))          # v_sigma / v_R scanned (H1's principle: rho = 1)
R_Q = (1, 4)                            # heavy quarks at M_Q = r_Q M_I (r_Q = 1: in the chain from M_I)
MAX_Q = 3                               # up to three heavy multiplets
# heavy vector-like quarks: SU(4) dimension, "pair" (complex: Q + Qbar, two Weyl) or "real" (one Weyl)
Q_MENU = ((4, "pair"), (6, "real"), (10, "pair"), (15, "real"))
SU4_TO_SU3 = {4: (3, 1), 6: (3, 3), 10: (6, 3, 1), 15: (8, 3, 3, 1)}   # branching under SU(3)_c (3bar listed as 3)
CENTRE = {"16": 1, "10": 2, "126": 2, "sigma": 0}                     # SO(10)'s Z_4 centre class


def _flat(path):
    with open(os.path.join(ROOT, path), encoding="utf-8") as fh:
        return re.sub(r"\s+", " ", fh.read())


def references():
    """The numbers this script reproduces or builds on, from the expected outputs that print them."""
    uni = _flat("results/unified/so10_ps15.txt")
    sim = _flat("results/sims/so10_flavour.txt")
    m = re.search(r"Two loops: M_I = ([0-9.e+]+) GeV, M_GUT = ([0-9.e+]+) GeV, 1/alpha_GUT = ([0-9.]+)", uni)
    tau = re.search(r"p -> e\+ pi0: tau = ([0-9.e+]+) years at M_I", uni)
    v_r = re.search(r"the chain's own v_R = M_I/g_R = ([0-9.e+]+) GeV", uni)
    m_eta = re.search(r"all of Omega_c h\^2 = [0-9.]+ at M = ([0-9]+) GeV", uni)
    mu0 = re.search(r"mu_0 = ([0-9.e+]+) GeV for the measured m_h \(([0-9.e+]+) to ([0-9.e+]+) for M_t", sim)
    v2 = re.findall(r"(sigma\^?2? 10 10) +f_a = ([0-9.]+) v_sigma, N_DW = (\d+)", uni)
    return {"M_I": float(m.group(1)), "M_GUT": float(m.group(2)), "inv_alpha_GUT": float(m.group(3)),
            "tau_p": float(tau.group(1)), "v_R": float(v_r.group(1)), "M_eta": float(m_eta.group(1)),
            "mu0": float(mu0.group(1)), "mu0_band": (float(mu0.group(2)), float(mu0.group(3))),
            "V2": {k: (float(f), int(n)) for k, f, n in v2}}


# --- S2/S4. PQ charges, the colour anomaly and the domain-wall number (Part V2's rules, with heavy quarks added)
def vev_rows(q_sigma, v_sigma, v_r, v_ew, beta):
    """(PQ charge, T3L, T3R, B - L, centre class, vev) of every neutral vev, in units of q(16) = 1 (Part V2)."""
    q10, q126b = Fr(-2), Fr(-2)
    return [(q126b, Fr(0), Fr(-1), Fr(2), CENTRE["126"], v_r),
            (q10, Fr(1, 2), Fr(-1, 2), Fr(0), CENTRE["10"], v_ew * math.cos(beta)),
            (q10, Fr(-1, 2), Fr(1, 2), Fr(0), CENTRE["10"], v_ew * math.sin(beta)),
            (q_sigma, Fr(0), Fr(0), Fr(0), CENTRE["sigma"], v_sigma)]


def f_pq(rows):
    """|PQ current| orthogonal to every broken neutral gauge generator, in the vev-weighted metric (Part V2)."""
    vec = lambda k: [float(r[k]) * r[5] for r in rows]
    basis = []
    for k in (1, 2, 3):
        g = vec(k)
        for b in basis:
            d = sum(a * c for a, c in zip(g, b))
            g = [a - d * c for a, c in zip(g, b)]
        n = math.sqrt(sum(a * a for a in g))
        if n > 0:
            basis.append([a / n for a in g])
    p = vec(0)
    for b in basis:
        d = sum(a * c for a, c in zip(p, b))
        p = [a - d * c for a, c in zip(p, b)]
    return math.sqrt(sum(a * a for a in p))


def su3_index(d4):
    """T(SU(3)_c) of an SU(4) multiplet from its branching (the 3bar counted as 3)."""
    return sum(S._rep_info("SU3", d)[0] for d in SU4_TO_SU3[d4])


def n_colour_16():
    """N of the three 16s (q = 1): every coloured Weyl state, T(3) = 1/2 (Part V2)."""
    return sum(Fr(1, 2) * d2 * c for _, d3, d2, _, kind, c in S.SM_FIELDS if kind == "weyl" and d3 == 3)


def delta_n(q_sigma, heavy):
    """Colour anomaly of heavy quarks with sigma-induced masses. heavy: ((d4, kind, eps), ...); eps = +1 for
    sigma Q Qbar (q_Q + q_Qbar = -q_sigma), -1 for sigma^dagger Q Qbar; a real multiplet's single Weyl has 2 q_Q =
    -eps q_sigma."""
    out = Fr(0)
    for d4, kind, eps in heavy:
        w = Fr(1) if kind == "pair" else Fr(1, 2)
        out += -eps * q_sigma * su3_index(d4) * w
    return out


def n_dw(n_tot, rows):
    """Distinct vacua of the axion potential, alpha_k = pi k/N (k < 2|N|), after SO(10)'s centre identifies those a
    centre element i^m (acting as i^(m c) on class c) maps back onto alpha = 0 (Part V2's rule). Returns (N_DW, the
    identified k)."""
    two_n = 2 * n_tot
    assert two_n.denominator == 1
    nn = abs(int(two_n))
    same = [k for k in range(nn)
            if any(all((Fr(r[0] * k) / two_n) % 1 == Fr(m * r[4], 4) % 1 for r in rows) for m in range(4))]
    return nn // len(same), same


# --- S5. the chain with heavy quarks
_BASE = {}


def _ps15():
    if not _BASE:
        _BASE["PS+15"] = S.so10_chains()["PS+15"]
    return _BASE["PS+15"]


def chain_with(heavy, r_q, m_eta):
    """PS+15 with the heavy multiplets above r_q M_I and the inert doublet at m_eta in the SM stage."""
    base = _ps15()
    ch = dict(base)
    extra = [((d4, 1, 1), "weyl", 2 if kind == "pair" else 1) for d4, kind, _ in heavy]
    b1e, b2e = S.dm_candidate_running(S.PS15_DM)
    ch["sm_step"] = (m_eta, b1e, b2e)
    if not extra:
        return ch
    if r_q == 1:
        ch["fields"] = list(base["fields"]) + extra
        ch["b1"], ch["b2"] = S.chain_b(ch["groups"], ch["fields"])
    else:
        ch["step"] = (r_q,) + tuple(S.chain_b(ch["groups"], list(base["fields"]) + extra))
    return ch


def g_r_of(sol):
    return math.sqrt(4 * math.pi / sol["inv_alpha_MI"][2])


class Context:
    def __init__(self):
        self.x = S._float_inputs()
        self.maf = S.axion_mass_times_fa(self.x)                       # MeV^2
        self.m_pl = S.planck_units()["E_P_GeV"]
        self.g_s0 = 43 / 11                                            # g_S today (Part S)
        self.theta2 = float(S.LITERATURE["axion_misalignment"]["value"]["theta_post"]) ** 2
        self.om_c = S._comparison("Omega_c_h2")[0]
        self.v_ew = 1 / math.sqrt(math.sqrt(2) * S.inp("G_F")) / math.sqrt(2)
        k_ = math.sqrt(2 / 3)
        u = lambda c: (1 - math.exp(-k_ * c)) ** 2
        du = lambda c: 2 * k_ * math.exp(-k_ * c) * (1 - math.exp(-k_ * c))
        d2u = lambda c: 2 * k_ ** 2 * math.exp(-k_ * c) * (2 * math.exp(-k_ * c) - 1)
        self.r_plateau = [S.slow_roll(u, du, d2u, n_, S.num("check_rel_tol"), 100.0)["r"]
                          for n_ in (S.num("inflation_efolds_lo"), S.num("inflation_efolds_hi"))]
        self.a_s = math.exp(S.inp("ln_1e10_A_s")) / 10 ** 10
        self.m_red = self.m_pl / math.sqrt(8 * math.pi)
        self.h_i = [math.pi * self.m_red * math.sqrt(self.a_s * r / 2) for r in self.r_plateau]

    def omega_axion(self, f_a):
        return S.axion_relic(f_a, self.theta2, self.maf, self.m_pl, self.g_s0, self.x)["Omega_h2"]

    def f_all_dm(self):
        lo, hi = math.log(10 ** 8), math.log(10 ** 16)
        for _ in range(int(S.num("nu_bisections"))):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if self.omega_axion(math.exp(mid)) < self.om_c else (lo, mid)
        return math.exp((lo + hi) / 2)


def point(ctx, q_sigma, heavy, r_q, rho, iters=8):
    """H1 at one (coupling, heavy set, r_Q, rho), solved to a fixed point in the inert doublet's mass."""
    n_tot = n_colour_16() + delta_n(q_sigma, heavy)
    m_eta = S.dm_relic_mass(S.PS15_DM, ctx.om_c)["M_GeV"]
    hist = []
    for _ in range(iters):
        sol = S.solve_chain(chain_with(heavy, r_q, m_eta), ctx.x, 2)
        v_r = sol["M_I"] / g_r_of(sol)
        v_s = float(rho) * v_r
        rows = vev_rows(q_sigma, v_s, v_r, ctx.v_ew, math.pi / 4)
        f_a = f_pq(rows) / abs(float(2 * n_tot))
        frac = ctx.omega_axion(f_a) / ctx.om_c
        new = S.dm_relic_mass(S.PS15_DM, (1 - frac) * ctx.om_c)["M_GeV"] if frac < 1 else None
        hist.append(sol["M_I"])
        if new is None:
            m_eta = None
            break
        if abs(new - m_eta) < 1e-9 * m_eta:
            m_eta = new
            break
        m_eta = new
    return {"sol": sol, "v_R": v_r, "v_sigma": v_s, "f_a": f_a, "m_a_eV": ctx.maf * 10 ** 3 / f_a, "frac": frac,
            "M_eta": m_eta, "N": n_tot, "rows": rows,
            "converged": m_eta is None or len(hist) < 2 or abs(hist[-1] / hist[-2] - 1) < 1e-6}


def rho_max(ctx, p):
    """The largest rho for which misalignment alone does not overclose: at fixed content f_a is linear in rho (the
    singlet's vev dominates f_PQ), so this is a bisection in ln f_a on the relic alone."""
    lo, hi = math.log(p["f_a"] / 10 ** 4), math.log(p["f_a"] * 10 ** 4)
    for _ in range(int(S.num("nu_bisections"))):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ctx.omega_axion(math.exp(mid)) < ctx.om_c else (lo, mid)
    return math.exp((lo + hi) / 2) / p["f_a"]


def tau_scaled(ref, sol):
    """Dimension six: tau ~ M_GUT^4/alpha_GUT^2 (the unified sim's lifetime, its leading dependence)."""
    return ref["tau_p"] * (sol["M_GUT"] / ref["M_GUT"]) ** 4 * (sol["alpha_GUT"] * ref["inv_alpha_GUT"]) ** -2


def run():
    t0 = time.time()
    ref = references()
    ctx = Context()
    checks = []
    out = {"ref": ref, "checks": checks}
    limit = S._comparison("tau_p_e_pi0")[0]

    # S1
    m_eta0 = S.dm_relic_mass(S.PS15_DM, ctx.om_c)["M_GeV"]
    sol0 = S.solve_chain(chain_with((), 1, m_eta0), ctx.x, 2)
    out["S1"] = {"sol": sol0, "v_R": sol0["M_I"] / g_r_of(sol0), "M_eta": m_eta0}
    checks.append(("S1: PS+15 at two loops reproduces the unified sim's M_I, M_GUT, 1/alpha_GUT (to 1 %)",
                   abs(sol0["M_I"] / ref["M_I"] - 1) < 0.01 and abs(sol0["M_GUT"] / ref["M_GUT"] - 1) < 0.01
                   and abs(1 / sol0["alpha_GUT"] - ref["inv_alpha_GUT"]) < 0.01, ""))
    checks.append(("S1: v_R = M_I/g_R reproduces the unified sim's (to 5 %)",
                   abs(out["S1"]["v_R"] / ref["v_R"] - 1) < 0.05, f"{out['S1']['v_R']:.3e}"))
    checks.append(("S1: the inert doublet's freeze-out mass reproduces Part AA3's (to 0.5 %)",
                   abs(m_eta0 / ref["M_eta"] - 1) < 0.005, f"{m_eta0:.1f} GeV"))
    stepped = S.solve_chain(dict(chain_with((), 1, m_eta0), step=(4,) + tuple(S.chain_b(
        ("SU4", "SU2", "SU2"), _ps15()["fields"]))), ctx.x, 2)
    checks.append(("S1: an empty heavy set entered as a step returns the same chain (to 1e-9)",
                   abs(stepped["M_I"] / sol0["M_I"] - 1) < 1e-9, ""))

    # S2
    n16 = n_colour_16()
    s2 = {}
    for lab, q_s in (("sigma 10 10", Fr(4)), ("sigma^2 10 10", Fr(2))):
        v_r = out["S1"]["v_R"]
        rows = vev_rows(q_s, v_r, v_r, ctx.v_ew, math.pi / 4)
        nd, same = n_dw(n16, rows)
        f_over = f_pq(rows) / v_r / float(2 * n16)
        s2[lab] = {"q": q_s, "N_DW": nd, "f_over_v": f_over, "f_a": f_over * v_r, "m_a_eV": ctx.maf * 10 ** 3 / (f_over * v_r),
                   "frac": ctx.omega_axion(f_over * v_r) / ctx.om_c}
        want = ref["V2"][lab]
        checks.append((f"S2: {lab}: f_a/v_sigma and N_DW reproduce Part V2 ({want[0]}, {want[1]})",
                       abs(f_over - want[0]) < 1e-3 and nd == want[1], f"{f_over:.4f}, {nd}"))
        checks.append((f"S2: {lab}: the identified vacua form a subgroup of Z_2N",
                       all((a + b) % int(2 * n16) in same for a in same for b in same), str(same)))
    out["S2"] = s2
    out["f_all_dm"] = ctx.f_all_dm()
    checks.append(("S2: misalignment alone gives all of Omega_c at Part V's f_a = 2.0e11 GeV (to 3 %)",
                   abs(out["f_all_dm"] / 2.02e11 - 1) < 0.03, f"{out['f_all_dm']:.3e}"))
    for d4 in (4, 6, 10, 15):
        checks.append((f"S4: SU(3) index of SU(4)'s {d4} from its branching equals its SU(4) index",
                       su3_index(d4) == S._rep_info("SU4", d4)[0], str(su3_index(d4))))

    # S3
    v_r0 = out["S1"]["v_R"]
    r_max = {lab: 8 * (float(rho) * v_r0) ** 2 / (ctx.a_s * ctx.m_red ** 2) for lab, rho in
             (("rho = 1/10", RHO_BAND[0]), ("rho = 1", Fr(1)), ("rho = 10", RHO_BAND[1]))}
    out["S3"] = {"H_I": ctx.h_i, "r_plateau": ctx.r_plateau, "restored": min(ctx.h_i) / (2 * math.pi) > float(RHO_BAND[1]) * v_r0,
                 "r_max": r_max}

    # S4: every set of up to MAX_Q heavy multiplets, either sign
    menu = [(d4, kind, eps) for d4, kind in Q_MENU for eps in (1, -1)]
    scan = []
    for lab, q_s in (("sigma 10 10", Fr(4)), ("sigma^2 10 10", Fr(2))):
        rows = vev_rows(q_s, v_r0, v_r0, ctx.v_ew, math.pi / 4)
        for n in range(1, MAX_Q + 1):
            for heavy in itertools.combinations_with_replacement(menu, n):
                n_tot = n16 + delta_n(q_s, heavy)
                if n_tot == 0:
                    scan.append((lab, q_s, heavy, n_tot, 0))
                    continue
                scan.append((lab, q_s, heavy, n_tot, n_dw(n_tot, rows)[0]))
    ones = [s for s in scan if s[4] == 1]
    out["S4"] = {"sets": len(scan), "anomaly_free": sum(1 for s in scan if s[4] == 0), "ones": ones,
                 "by_ndw": {k: sum(1 for s in scan if s[4] == k) for k in sorted({s[4] for s in scan})}}

    # S5 + S6: every N_DW = 1 set at each r_Q, at rho = 1 and its rho_max
    rows5 = []
    for lab, q_s, heavy, n_tot, _ in ones:
        for r_q in R_Q:
            p = point(ctx, q_s, heavy, r_q, Fr(1))
            sol = p["sol"]
            rows5.append({"coupling": lab, "heavy": heavy, "N": n_tot, "r_Q": r_q, "p": p,
                          "weyl": sum(d4 * (2 if kind == "pair" else 1) for d4, kind, _ in heavy),
                          "tau": tau_scaled(ref, sol), "consistent": sol["consistent"] and sol["residual"] < 1e-6,
                          "vacuum": sol["M_I"] < ref["mu0"],
                          "vacuum_band": sol["M_I"] < ref["mu0_band"][1],
                          "rho_max": rho_max(ctx, p)})
    rows5.sort(key=lambda r: (r["weyl"], r["r_Q"], r["coupling"]))
    out["S5"] = rows5
    checks.append(("S6: every fixed point converged", all(r["p"]["converged"] for r in rows5), ""))
    checks.append(("S5: every N_DW = 1 chain solved (residual < 1e-6)",
                   all(r["p"]["sol"]["residual"] < 1e-6 for r in rows5), ""))
    for r in rows5:
        r["passes"] = r["consistent"] and r["tau"] > limit and r["vacuum"] and r["p"]["frac"] < 1
    out["limit"] = limit
    out["elapsed"] = time.time() - t0
    return out


def heavy_label(heavy):
    parts = []
    for d4, kind, eps in heavy:
        parts.append(f"{'' if eps > 0 else '~'}{d4}{'+bar' if kind == 'pair' else ''}")
    return " ".join(parts)


def report(res):
    ref, L = res["ref"], []
    L.append("ONE SCALAR, ONE SCALE: PS+15's PQ SINGLET AT ITS B - L SCALE (H1: v_sigma = rho v_R)")
    L.append("=" * 100)
    s1 = res["S1"]
    L.append("S1. PS+15 at two loops (the unified sim's working point, reproduced)")
    L.append(f"  M_I = {s1['sol']['M_I']:.3e} GeV, M_GUT = {s1['sol']['M_GUT']:.3e} GeV, 1/alpha_GUT = {1 / s1['sol']['alpha_GUT']:.2f};"
             f" v_R = M_I/g_R = {s1['v_R']:.2e} GeV; inert doublet {s1['M_eta']:.0f} GeV.")
    L.append(f"  The SM vacuum's instability scale (Part L): mu_0 = {ref['mu0']:.2e} GeV ({ref['mu0_band'][0]:.1e} to"
             f" {ref['mu0_band'][1]:.1e} for M_t +/- 1 sigma); M_I/mu_0 = {s1['sol']['M_I'] / ref['mu0']:.2f}.")
    L.append("")
    L.append("S2. The singlet's PQ charge, f_a and m_a under H1 (rho = 1, no heavy quarks)")
    for lab, s in res["S2"].items():
        L.append(f"  {lab:14s} q_sigma = {s['q']}: f_a = {s['f_over_v']:.3f} v_sigma = {s['f_a']:.2e} GeV, m_a = {s['m_a_eV'] * 1e6:.0f} micro-eV,"
                 f" N_DW = {s['N_DW']}; misalignment: {s['frac']:.2f} of Omega_c")
    L.append(f"  (misalignment alone gives all of Omega_c at f_a = {res['f_all_dm']:.2e} GeV)")
    L.append("")
    s3 = res["S3"]
    L.append("S3. Inflation and PQ restoration")
    L.append(f"  Part AA's plateau: r = {s3['r_plateau'][1]:.4f}-{s3['r_plateau'][0]:.4f}, H_I = {s3['H_I'][0]:.2e}-{s3['H_I'][1]:.2e} GeV;"
             f" H_I/2 pi = {s3['H_I'][0] / (2 * math.pi):.1e} GeV.")
    L.append(f"  PQ restored during inflation for every rho in [1/10, 10]: {'YES' if s3['restored'] else 'no'}. The axion is then post-inflationary"
             " (strings, walls).")
    L.append("  Keeping it pre-inflationary (walls inflated away) needs H_I/2 pi < v_sigma, i.e. r < 8 v_sigma^2/(A_s M_red^2):")
    L.append("    " + ", ".join(f"{k}: r < {v:.1e}" for k, v in s3["r_max"].items()))
    L.append("    then theta_i is a free unknown: the dark-matter share is a trade, and a measured r above these")
    L.append("    (LiteBIRD, CMB-S4 reach ~1e-3) closes that route for H1.")
    L.append("")
    s4 = res["S4"]
    L.append("S4. Domain walls after inflation: heavy PQ-charged quarks (Pati-Salam 4, 6, 10, 15; up to three; either sign)")
    L.append(f"  {s4['sets']} sets over both couplings; N = 0 (no axion) in {s4['anomaly_free']}; N_DW counts:"
             f" {', '.join(f'{k}: {v}' for k, v in s4['by_ndw'].items() if k)}.")
    L.append(f"  N_DW = 1 after SO(10)'s centre: {len(s4['ones'])} sets.")
    L.append("")
    L.append("S5-S6. Every N_DW = 1 set in the running (r_Q = M_Q/M_I), rho = 1, dark matter shared to a fixed point")
    L.append("  (heavy: '~' = sigma^dagger coupling; '+bar' = vector-like pair; tau_p scaled from the unified sim)")
    L.append("    coupling        heavy          N    r_Q  M_I (GeV)  M_GUT (GeV) 1/aG   tau_p (yr) vacuum  f_a (GeV)  m_a (ueV) axion  M_eta  rho_max")
    for r in res["S5"]:
        p, sol = r["p"], r["p"]["sol"]
        L.append(f"    {r['coupling']:14s} {heavy_label(r['heavy']):14s} {str(r['N']):>4s} {r['r_Q']:4d}  {sol['M_I']:.2e}   {sol['M_GUT']:.2e}"
                 f"   {1 / sol['alpha_GUT']:5.1f}  {r['tau']:.1e}    {'ok' if r['vacuum'] else ('band' if r['vacuum_band'] else 'NO'):5s}"
                 f"  {p['f_a']:.2e}   {p['m_a_eV'] * 1e6:7.1f}  {p['frac']:5.2f}  {('%5.0f' % p['M_eta']) if p['M_eta'] else ' over'}"
                 f"  {r['rho_max']:.2f}")
    good = [r for r in res["S5"] if r["passes"]]
    L.append("")
    L.append("S7. Verdict")
    L.append(f"  Conditions each N_DW = 1 point must meet: M_Z < M_I < M_GUT, tau_p > {res['limit']:.1e} yr (Super-K), M_I < mu_0"
             " (vacuum, T15g), axion floor below Omega_c.")
    L.append(f"  Points that meet all four at rho = 1: {len(good)} of {len(res['S5'])}.")
    if good:
        ms = sorted(r["p"]["m_a_eV"] * 1e6 for r in good)
        L.append(f"  Their axion masses: {ms[0]:.0f}-{ms[-1]:.0f} micro-eV; inert doublet {min(r['p']['M_eta'] for r in good):.0f}-"
                 f"{max(r['p']['M_eta'] for r in good):.0f} GeV.")
    L.append("  Counting: H1 removes one unknown (v_sigma) only if rho is fixed; with rho = 1 it predicts m_a (one number per")
    L.append("  heavy set), the heavy set itself being a new discrete choice. With rho free it predicts nothing: the band is")
    L.append("  rho < rho_max. Strings and walls add to the axion density, so 'axion' above is a floor and rho_max a ceiling.")
    L.append("")
    passed = sum(1 for _, ok, _ in res["checks"] if ok)
    L.append(f"SELF-CHECKS: {passed}/{len(res['checks'])} checks pass")
    for name, ok, detail in res["checks"]:
        L.append(f"  [{'PASS' if ok else 'FAIL'}] {name}" + (f" ({detail})" if detail else ""))
    L.append(f"Elapsed: {res['elapsed']:.1f} s")
    return "\n".join(L)


def main():
    res = run()
    print(report(res))
    return 0 if all(ok for _, ok, _ in res["checks"]) else 1


if __name__ == "__main__":
    sys.exit(main())
