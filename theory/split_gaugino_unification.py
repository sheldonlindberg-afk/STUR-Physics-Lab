"""A principle for the wino mass in split supersymmetry: one gaugino mass at M_GUT, as one gauge coupling.

split/split_susy_resistance.py (Part T17) fixes, with nothing fitted, tan(beta) = 1, the Higgsino dark matter at
1183 GeV and, for each wino mass M_W, the gluino mass M_g where unification's M_S equals R's (lambda(M_S) = 0). The
wino is free: it spreads the gluino over 2.46-189.5 TeV (S3, the proton bounding it from above). Here the wino is tied
to the gluino by the GUT's own symmetry. If supersymmetry is broken by a spurion that is an SU(5) singlet, the three
gaugino masses are one mass m_1/2 at M_GUT, as the three gauge couplings are one coupling; split supersymmetry keeps
the gauginos light by an R-symmetry that also keeps the A-terms of their size. No new number enters: the ratio
M_g / M_W at the two masses is then a calculation, and it must equal the ratio on T17's curve. Where they cross, the
wino, the gluino, M_S, M_GUT and the proton lifetime are each one number.

The ratio, from M_GUT down:
  * M_GUT to M_S (the MSSM): the two-loop gaugino-mass equations with their gauge terms (Martin and Vaughn),
    dM_i/dt = 2 g_i^2 / 16pi^2 [b_i M_i + (1/16pi^2) sum_j b_ij g_j^2 (M_i + M_j)], with the MSSM's b_i, b_ij from the
    sim's mssm_b() and its two-loop alpha_i; their top-Yukawa term 2 g_i^2 / (16pi^2)^2 c_i y_t^2 (A_t - M_i),
    c = (26/5, 6, 4), is bounded with y_t at its largest MSSM value between M_S and M_GUT and |A_t| <= m_1/2;
  * M_S down to each gaugino's own mass (split SUSY, the scalars gone): the gauge term of a fermion's mass,
    dM/dt = -6 C2(G) g^2 M / 16 pi^2 (18 g_3^2 for the gluino, 12 g_2^2 for the wino), on the sim's two-loop alpha_i;
    the gaugino Yukawas (tan beta = 1: gu^2 + gd^2 = g^2) add g^2 M_2 / 16pi^2 to the wino's, 1/12 of its gauge term,
    carried as an error;
  * the one-loop pole masses M = M(M) [1 + 4 C2(G) alpha / 4 pi] (the gauge boson's self-energy in MS-bar).
  * the one-loop matching at M_S (computed): integrating out the scalars at Q = M_S, the DR-bar MSSM mass becomes the
    MS-bar split mass M_i [1 + alpha_i / 4 pi (C2(G_i) - S_i / 2)] (Pierce, Bagger, Matchev and Zhang's gaugino
    self-energies: +C2 the DR-bar to MS-bar shift of the gauge loop, -1/2 per unit Dynkin index S_i of the heavy scalars
    from B1(0; 0, M_S) = -1/4 at Q = M_S; the quarks are massless there, so no chirality flip): 0 for the gluino
    (C2 = 3, S = 6), -1.25 alpha_2 / 4 pi for the wino (2, 6 + 1/2 for the heavy Higgs doublet), -3.15 alpha_1 / 4 pi
    for the bino (0, 6 + 3/10);
  * the Higgsino-Higgs loop (computed): with the light Higgsino (mu) and Higgs h below M_S and the heavy H at M_S, the
    chirality-flipping self-energy shifts the pole mass by Delta M_2 = alpha_2 / 4 pi mu sin 2beta Re[B0(M_2^2; mu, m_h)
    - B0(M_2^2; mu, M_S)] (3/5 alpha_1 for the bino), which at zero momentum is Gherghetta, Giudice and Wells'
    (hep-ph/9904378) alpha_2 / 4 pi mu sin 2beta m_A^2 / (m_A^2 - mu^2) ln(m_A^2 / mu^2); mu has the sign opposite
    to the gauginos' (MU_SIGN, the sign direct detection leaves open, below);
  * the one-loop matching at M_GUT (bounded): the heavy fields' B-terms break the same R-symmetry as the gaugino masses
    and are taken |B| <= m_1/2; a heavy multiplet with B shifts M_i by -2 T_i B alpha_GUT / 4 pi (gauge messengers),
    so ln(M_3 / M_2) moves by at most 2 alpha_GUT / 4 pi sum |T_3 - T_2| over the heavy multiplets with their own B
    (the colour triplets 1, the 24's octet and triplet with one B 3 - 2 = 1, the X, Y vectors 3 - 2 = 1): GUT_DT = 3.
Left out, and stated: A_t's own running; two-loop thresholds.

The other principle, for comparison: anomaly mediation with no singlet in the hidden sector, M_i = b_i g_i^2 m_3/2 /
16 pi^2 at M_S (the MSSM's b_i), then the same split running and pole masses.
"""
import importlib.util
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
_spec = importlib.util.spec_from_file_location("split_sim", os.path.join(ROOT, "split", "split_susy_resistance.py"))
S = importlib.util.module_from_spec(_spec)
sys.modules["split_sim"] = S
_spec.loader.exec_module(S)

WINO_GRID = (1, 2, 5, 10, 20, 50, 100, 200)    # M_W / M_Higgsino scanned for the crossing (S3's first six)
C_TOP = (26 / 5, 6.0, 4.0)                     # the top Yukawa's coefficient in the MSSM's two-loop gaugino-mass terms
STEP = 0.1                                     # e-folds per RK4 / Simpson step of the gaugino masses (smooth)
YUK_FRACTION = 1 / 12                          # the gaugino Yukawas' share of the wino's gauge term at tan beta = 1
MS_THRESHOLD = (0 - (6 + 3 / 10) / 2, 2 - (6 + 1 / 2) / 2, 3 - 6 / 2)   # C2 - S / 2 per gaugino at M_S (bino, wino, gluino)
MU_SIGN = -1                                   # mu against the gauginos' sign: the sign LZ leaves open (computed below)
GUT_DT = 3                                     # sum |T_3 - T_2| over the GUT's heavy multiplets with their own B-term


def alphas(run, t):
    v = run(t)
    return [1 / v[0], 1 / v[1], 1 / v[2]]


def mssm_masses(run, t_s, t_gut, b1, b2, a_top=0.0, y_top=0.0):
    """M_i(M_S) for M_i = 1 at M_GUT (the MSSM's two-loop gauge terms; the top term with A_t = a_top m_1/2)."""
    k = 16 * math.pi ** 2
    n = max(1, math.ceil((t_gut - t_s) / STEP))
    h = (t_s - t_gut) / n
    m = [1.0, 1.0, 1.0]
    t = t_gut

    def rhs(t_, m_):
        g2 = [4 * math.pi * a for a in alphas(run, t_)]
        return [2 * g2[i] / k * (b1[i] * m_[i] + sum(b2[i][j] * g2[j] * (m_[i] + m_[j]) for j in range(3)) / k
                                 + C_TOP[i] * y_top ** 2 * (a_top - m_[i]) / k) for i in range(3)]
    for _ in range(n):
        k1 = rhs(t, m)
        k2 = rhs(t + h / 2, [a + h / 2 * b for a, b in zip(m, k1)])
        k3 = rhs(t + h / 2, [a + h / 2 * b for a, b in zip(m, k2)])
        k4 = rhs(t + h, [a + h * b for a, b in zip(m, k3)])
        m = [a + h / 6 * (p + 2 * q + 2 * r + s) for a, p, q, r, s in zip(m, k1, k2, k3, k4)]
        t += h
    return m


def pole_w(run, m_w):
    """The wino's pole over running mass, 1 + 8 alpha_2 / 4 pi."""
    return 1 + 8 * alphas(run, math.log(m_w))[1] / (4 * math.pi)


def re_b0(p2, m1, m2):
    """Re B0(p^2; m1, m2) - (its Q-dependence), the finite part with Q = 1: -int_0^1 ln|x m1^2 + (1-x) m2^2 - x(1-x) p^2| dx."""
    from scipy.integrate import quad
    f = lambda u: math.log(abs(u * m1 ** 2 + (1 - u) * m2 ** 2 - u * (1 - u) * p2) or 1e-300)
    a, b, c = p2, m1 ** 2 - m2 ** 2 - p2, m2 ** 2                   # p2 u^2 + (m1^2 - m2^2 - p2) u + m2^2 = 0
    pts = []
    if a > 0 and b * b - 4 * a * c > 0:
        rt = math.sqrt(b * b - 4 * a * c)
        pts = sorted(u for u in ((-b - rt) / (2 * a), (-b + rt) / (2 * a)) if 0 < u < 1)
    return -quad(f, 0, 1, points=pts or None, limit=400, epsabs=1e-12, epsrel=1e-10)[0]


def higgsino_shift(alpha, m, mu, m_h, m_s, sin2b=1.0):
    """The Higgsino-Higgs loop's pole-mass shift of a gaugino of mass m (coupling alpha, wino normalization)."""
    return alpha / (4 * math.pi) * mu * sin2b * (re_b0(m * m, abs(mu), m_h) - re_b0(m * m, abs(mu), m_s))


def gauge_exponent(run, i, c2, t_lo, t_hi):
    """int_{t_lo}^{t_hi} 6 C2 alpha_i / 4 pi dt (Simpson): M(t_lo) = M(t_hi) exp(this)."""
    if t_hi <= t_lo:
        return 0.0
    n = 2 * max(4, math.ceil((t_hi - t_lo) / (4 * STEP)))
    h = (t_hi - t_lo) / n
    f = [6 * c2 * alphas(run, t_lo + j * h)[i] / (4 * math.pi) for j in range(n + 1)]
    return h / 3 * (f[0] + f[-1] + 4 * sum(f[1:-1:2]) + 2 * sum(f[2:-1:2]))


def predicted_ratio(x, m_dm, r, m_w, mode, y_top):
    """M_g / M_W (pole masses) that the principle gives at T17's solution r for this wino, and its error pieces."""
    run = S._split_run(x, m_dm, r["M_g"], r["M_S"], m_w)
    t_s, t_gut = math.log(r["M_S"]), math.log(r["M_GUT"])
    b1, b2 = ([float(v) for v in S.mssm_b()[0]], [[float(v) for v in row] for row in S.mssm_b()[1]])
    a_s = alphas(run, t_s)
    if mode == "universal":
        ms = mssm_masses(run, t_s, t_gut, b1, b2)
        top = [mssm_masses(run, t_s, t_gut, b1, b2, a_top=a, y_top=y_top) for a in (-1.0, 0.0, 1.0)]
        at_s = ms[2] / ms[1]
        top_rng = [tp[2] / tp[1] / at_s for tp in top]
        one_loop = a_s[2] / a_s[1]
    else:
        at_s = abs(b1[2] * a_s[2] / (b1[1] * a_s[1]))
        top_rng, one_loop = [1.0], at_s
    e3 = gauge_exponent(run, 2, 3, math.log(r["M_g"]), t_s)
    e2 = gauge_exponent(run, 1, 2, math.log(m_w), t_s)
    thr = [1 + a_s[i] / (4 * math.pi) * MS_THRESHOLD[i] for i in range(3)]          # DR-bar MSSM -> MS-bar split at M_S
    at_s *= thr[2] / thr[1]
    # the Higgsino-Higgs loop on the wino (relative to its running mass at M_W), at the wino's pole momentum
    a_w = alphas(run, math.log(m_w))
    m_h = S._comparison("m_h")[0]
    mu = MU_SIGN * m_dm
    m2_run = m_w / (1 + 8 * a_w[1] / (4 * math.pi))
    hino_w = higgsino_shift(a_w[1], m2_run, mu, m_h, r["M_S"]) / m2_run
    pole = (1 + 12 * alphas(run, math.log(r["M_g"]))[2] / (4 * math.pi)) / (1 + 8 * a_w[1] / (4 * math.pi) + hino_w)
    m2_run = m_w / (1 + 8 * a_w[1] / (4 * math.pi) + hino_w)
    ratio = at_s * math.exp(e3 - e2) * pole
    b_over_w = (ms[0] / ms[1] if mode == "universal" else abs(b1[0] * a_s[0] / (b1[1] * a_s[1]))) * thr[0] / thr[1]
    m1_run = b_over_w * m2_run * math.exp(-e2)
    hino_b = 3 / 5 * higgsino_shift(a_w[0], m1_run, mu, m_h, r["M_S"])
    m1 = m1_run + hino_b
    gut_ln = 2 * GUT_DT / (r["inv_alpha_GUT"] * 4 * math.pi)
    err = math.sqrt((YUK_FRACTION * e2) ** 2 + max(abs(math.log(v)) for v in top_rng) ** 2 + gut_ln ** 2)   # in ln(ratio)
    return {"ratio": ratio, "at_MS": at_s, "one_loop_at_MS": one_loop, "e3": e3, "e2": e2, "pole": pole,
            "err_ln": err, "top_ln": max(abs(math.log(v)) for v in top_rng), "yuk_ln": YUK_FRACTION * e2, "gut_ln": gut_ln,
            "thr_ln": math.log(thr[2] / thr[1]), "hino_w": hino_w,
            "bino_over_wino_MS": b_over_w,
            # the bino does not run below M_S at one loop (no gauge charge); the wino's running mass at its own scale
            "M1": m1, "hino_b": hino_b, "M2_run": m2_run}


def lz_limit(m):
    """LZ 2024's 90 % CL limit (cm^2), log-log through its points at 508, 1008, 2000 GeV (sims/so10_flavour.lz_limit)."""
    pts = [(float(k), S._comparison(f"sigma_SI_LZ_{k}")[0]) for k in (508, 1008, 2000)]
    (m1, s1), (m2, s2) = pts[:2] if m < pts[1][0] else pts[1:]
    return math.exp(math.log(s1) + (math.log(m) - math.log(m1)) * (math.log(s2) - math.log(s1)) / (math.log(m2) - math.log(m1)))


def neutralinos(m1, m2, mu, tan_beta, m_z, s2w):
    """|eigenvalues| of the tree-level neutralino mass matrix (B~, W~0, H~d, H~u), ascending."""
    import numpy as np
    sb, cb = tan_beta / math.sqrt(1 + tan_beta ** 2), 1 / math.sqrt(1 + tan_beta ** 2)
    sw, cw = math.sqrt(s2w), math.sqrt(1 - s2w)
    mat = np.array([[m1, 0, -cb * sw * m_z, sb * sw * m_z], [0, m2, cb * cw * m_z, -sb * cw * m_z],
                    [-cb * sw * m_z, cb * cw * m_z, 0, -mu], [sb * sw * m_z, -sb * cw * m_z, -mu, 0]])
    return sorted(abs(float(e)) for e in np.linalg.eigvalsh(mat))


def direct_detection(x, m_dm, m1, m2, sign):
    """The Higgsino-like LSP's tree-level Higgs exchange with nuclei at tan beta = 1 and mu = sign m_dm (M_1, M_2 > 0, one
    sign under universality): its h coupling from the low-energy theorem c = d m_chi / d v (decoupling limit, m_Z = g_Z v/2),
    sigma_SI = c^2 f_N^2 mu_N^2 m_N^2 / (pi v^2 m_h^4) for a Majorana fermion; and the neutral splitting (Z exchange is
    inelastic, and so absent, only if it exceeds the recoil's ~ 200 keV)."""
    v = S.FlavourRunner(x, int(S.num("rg_steps_per_efold"))).v
    m_z, s2w, m_h = x["M_Z"], x["s2_hat_Z"], S._comparison("m_h")[0]
    eps = 1e-4
    lo = neutralinos(m1, m2, sign * m_dm, 1.0, m_z * (1 - eps), s2w)[0]
    hi = neutralinos(m1, m2, sign * m_dm, 1.0, m_z * (1 + eps), s2w)[0]
    c = (hi - lo) / (2 * eps * v)                    # d m / d v = (d m / d ln m_Z) / v
    ev = neutralinos(m1, m2, sign * m_dm, 1.0, m_z, s2w)
    gev = x["e_charge"] * 10 ** 9
    m_n = (x["m_p"] + x["m_n"]) / 2 * x["c"] ** 2 / gev
    hbar_c_cm = x["h"] / (2 * math.pi) * x["c"] / gev * 100
    mu_n = ev[0] * m_n / (ev[0] + m_n)
    sig = c ** 2 * x["f_N_higgs"] ** 2 * mu_n ** 2 * m_n ** 2 / (math.pi * v ** 2 * m_h ** 4) * hbar_c_cm ** 2
    return {"sign": sign, "m_lsp": ev[0], "split_MeV": (ev[1] - ev[0]) * 1e3, "c_h": c, "sigma": sig, "lz": lz_limit(ev[0])}


def main():
    t0 = time.perf_counter()
    x = S._float_inputs()
    low = S.split_low_state()
    m_dm = S.split_dm()["M_GeV"]
    lim_g = S._comparison("m_gluino_lhc_GeV")[0]
    lim6 = S._comparison("tau_p_e_pi0")[0]
    a_l = S.proton_long_distance(S.FlavourRunner(x, int(S.num("rg_steps_per_efold"))), x)

    def curve(m_w):
        r = S.split_r_gluino(x, low, m_dm, m_w, 1.0, lim_g / 2, 10 ** 7)
        if not r:
            return None
        y = S.split_state_ms(low, {"higgsino": m_dm, "wino": m_w, "gluino": r["M_g"]}, r["M_S"], 1)
        y_top = S.mssm_top_max(y, r["M_S"], r["M_GUT"])
        return dict(r, M_W=m_w, y_top=y_top, tau6=S.proton_lifetime(x, r["M_GUT"], 1 / r["inv_alpha_GUT"], r["M_S"], a_l))

    grid = [m_dm * f for f in WINO_GRID]
    rows = S._parallel_map(lambda i: curve(grid[i]), len(grid))
    out = {"M_DM": m_dm, "lim_g": lim_g, "lim6": lim6, "rows": [], "solutions": {}}
    for r in rows:
        if r:
            pr = {m: predicted_ratio(x, m_dm, r, r["M_W"], m, r["y_top"]) for m in ("universal", "anomaly")}
            out["rows"].append(dict(r, pred=pr))
    for mode in ("universal", "anomaly"):
        pts = [(math.log(r["M_W"]), math.log(r["M_g"] / r["M_W"]) - math.log(r["pred"][mode]["ratio"]), r)
               for r in out["rows"]]
        sol = None
        for (la, fa, ra), (lb, fb, rb) in zip(pts, pts[1:]):
            if fa * fb <= 0:
                sol = solve(curve, x, m_dm, mode, la, lb, fa, fb)
                break
        out["solutions"][mode] = sol
    su = out["solutions"]["universal"]
    if su:
        c = su["central"]
        out["dd"] = [direct_detection(x, m_dm, c["pred"]["M1"], c["pred"]["M2_run"], sg) for sg in (1, -1)]
    out["elapsed"] = time.perf_counter() - t0
    return out


def solve(curve, x, m_dm, mode, la, lb, fa, fb, tol=2e-3):
    """The crossing in ln M_W: Illinois (regula falsi) on gap = ln(M_g / M_W) - ln(predicted ratio), from the grid's
    bracket. The error band is linearized: the ratio's error err_ln over the gap's slope at the crossing, M_g and tau_p
    moved along the curve by their own slopes there."""
    def gap(lw):
        r = curve(math.exp(lw))
        if not r:
            return math.nan, None
        p = predicted_ratio(x, m_dm, r, r["M_W"], mode, r["y_top"])
        return math.log(r["M_g"] / r["M_W"]) - math.log(p["ratio"]), dict(r, pred=p)
    a, b, f_a, f_b, side, best = la, lb, fa, fb, 0, None
    for _ in range(12):
        c = (a * f_b - b * f_a) / (f_b - f_a)
        f_c, r_c = gap(c)
        if not math.isfinite(f_c):
            return None
        best = (c, f_c, r_c)
        if abs(f_c) < tol:
            break
        if (f_c > 0) == (f_b > 0):
            b, f_b = c, f_c
            if side == -1:
                f_a /= 2
            side = -1
        else:
            a, f_a = c, f_c
            if side == 1:
                f_b /= 2
            side = 1
    c, f_c, cen = best
    # slopes along the curve from the crossing and the nearer bracket end
    near = a if abs(a - c) > 1e-9 and (abs(a - c) < abs(b - c) or abs(b - c) < 1e-9) else b
    f_n, r_n = gap(near)
    d = near - c
    slope = (f_n - f_c) / d
    dg = (math.log(r_n["M_g"]) - math.log(cen["M_g"])) / d
    dt = (math.log(r_n["tau6"]) - math.log(cen["tau6"])) / d
    e = cen["pred"]["err_ln"]
    band = []
    for sgn in (1, -1):
        dl = sgn * e / slope
        band.append({"M_W": cen["M_W"] * math.exp(dl), "M_g": cen["M_g"] * math.exp(dg * dl), "tau6": cen["tau6"] * math.exp(dt * dl)})
    band.sort(key=lambda r_: r_["M_W"])
    return {"central": cen, "band": band, "slope": slope, "residual": f_c}


def _fmt(r, key, f):
    return format(r[key], f) if r and key in r else "-"


def report(o):
    w = ["=" * 78, "A PRINCIPLE FOR THE WINO: ONE GAUGINO MASS AT M_GUT (split SUSY, T17's R curve)", "=" * 78]
    w.append(f"  Higgsino dark matter {o['M_DM']:.0f} GeV, tan(beta) = 1, M_HC = M_GUT (T17). Along R's curve, and the ratio"
             " M_g / M_W (pole masses) each principle gives there:")
    w.append("     M_W (GeV)  M_g (GeV)   M_S (GeV)   M_GUT (GeV)  d6 tau (yr)  M_g/M_W  universal [at M_S]  anomaly")
    for r in o["rows"]:
        u, a = r["pred"]["universal"], r["pred"]["anomaly"]
        w.append(f"     {r['M_W']:9.3g} {r['M_g']:10.3g} {r['M_S']:11.3g} {r['M_GUT']:12.3g} {r['tau6']:11.2e}"
                 f"  {r['M_g'] / r['M_W']:7.3f}  {u['ratio']:7.3f} [{u['at_MS']:.3f}]  {a['ratio']:7.3f}")
    for mode, nm in (("universal", "One gaugino mass at M_GUT"), ("anomaly", "Anomaly mediation")):
        s = o["solutions"][mode]
        if not s:
            w.append(f"  {nm}: no crossing on the scanned wino range ({o['rows'][0]['M_W']:.3g}-{o['rows'][-1]['M_W']:.3g} GeV).")
            continue
        c, (lo, hi) = s["central"], s["band"]
        p = c["pred"]
        w.append(f"  {nm}: the curves cross at M_W = {c['M_W']:.3g} GeV, M_g = {c['M_g']:.3g} GeV (ratio {c['M_g'] / c['M_W']:.3f}),"
                 f" M_S = {c['M_S']:.3g} GeV, M_GUT = {c['M_GUT']:.3g} GeV, 1/alpha_GUT = {c['inv_alpha_GUT']:.2f},"
                 f" tau_p(e+ pi0) = {c['tau6']:.2e} yr (Super-K {o['lim6']:.1e}); the bino at {p['M1']:.3g} GeV"
                 f" ({p['bino_over_wino_MS']:.2f} M_2 at M_S), the Higgsino stays the lightest.")
        w.append(f"     error on the ratio (ln): gaugino Yukawas {p['yuk_ln']:.3f}, the top term with |A_t| <= m_1/2"
                 f" {p['top_ln']:.3f}, the GUT B-terms {p['gut_ln']:.3f}; computed and included: the M_S matching"
                 f" {p['thr_ln']:+.4f} in ln(ratio), the Higgsino-Higgs loop {p['hino_w']:+.4f} of the wino, {p['hino_b'] / p['M1']:+.4f} of"
                 f" the bino; with it (linearized, gap slope {s['slope']:.3f} per e-fold of M_W; crossing residual"
                 f" {s['residual']:.0e}) M_W {_fmt(lo, 'M_W', '.3g')}-{_fmt(hi, 'M_W', '.3g')} GeV,"
                 f" M_g {_fmt(lo, 'M_g', '.3g')}-{_fmt(hi, 'M_g', '.3g')} GeV, tau_p {_fmt(hi, 'tau6', '.2e')}-{_fmt(lo, 'tau6', '.2e')} yr.")
    for d in o.get("dd", []):
        w.append(f"  The Higgsino LSP with mu {'>' if d['sign'] > 0 else '<'} 0 against M_1, M_2 (tan beta = 1): m = {d['m_lsp']:.1f} GeV,"
                 f" neutral splitting {d['split_MeV']:.0f} MeV, h coupling {d['c_h']:.2e}; sigma_SI = {d['sigma']:.2e} cm^2 against"
                 f" LZ 2024's {d['lz']:.2e}: {'excluded' if d['sigma'] > d['lz'] else 'allowed'}"
                 f" ({d['sigma'] / d['lz']:.2g} of the limit).")
    w.append("")
    rows = o["rows"]
    first = rows[0]
    checks = [
        (f"T17's central point is reproduced (wino at the Higgsino mass: M_g {first['M_g']:.1f} GeV, the sim's S1 2459.7-2460.0)",
         abs(first["M_g"] - 2460.0) < 5),
        ("the two-loop MSSM gaugino masses reduce to M_i / alpha_i fixed at one loop within the two-loop size"
         f" ({max(abs(r['pred']['universal']['at_MS'] / r['pred']['universal']['one_loop_at_MS'] - 1) for r in rows):.3f})",
         all(abs(r["pred"]["universal"]["at_MS"] / r["pred"]["universal"]["one_loop_at_MS"] - 1) < 0.1 for r in rows)),
        ("the curve's ratio M_g / M_W rises monotonically with the wino (one crossing at most per principle)",
         all(b["M_g"] / b["M_W"] > a["M_g"] / a["M_W"] for a, b in zip(rows, rows[1:]))),
    ]
    # the Higgsino-Higgs loop at zero momentum is GGW's closed form
    m_a, mu = 7.35e7, 1183.0
    ggw = mu * m_a ** 2 / (m_a ** 2 - mu ** 2) * math.log(m_a ** 2 / mu ** 2)
    ours = mu * (re_b0(1e-6, mu, 0.0) - re_b0(1e-6, mu, m_a))
    checks.append((f"the Higgsino-Higgs loop at zero momentum reproduces Gherghetta-Giudice-Wells' form ({ours / ggw - 1:.1e})",
                   abs(ours / ggw - 1) < 1e-6))
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
