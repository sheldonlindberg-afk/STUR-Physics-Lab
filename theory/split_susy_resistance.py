"""The resistance principle applied to split supersymmetry: a gluino mass, or a clean failure.

R (resistance/resistance_principle.py): the low-energy quartic vanishes at the hypothesis's first threshold. In split
SUSY the first threshold the Higgs sees is M_S, where the sfermions and the second doublet sit, and the tree-level
matching is lambda(M_S) = (g^2 + g'^2) cos^2(2 beta) / 8. R therefore sets cos 2beta = 0 (tan beta = 1) and puts M_S
where the running lambda crosses zero. Nothing fitted:
  - wino and Higgsinos at the dark-matter mass M_DM (freeze-out of the Dirac doublet at the measured Omega_c h^2);
  - between M_DM and M_S, the SM's three-loop running (Part L's matching, SMDR-anchored) plus the light states' one-loop
    terms: gauge b (one and two loops, from the field content), the gaugino Yukawas gu, gpu, gd, gpd in beta_lambda and
    beta_yt, and their own running (closed forms below, derived from the general Machacek-Vaughn formulas by
    tools/review_split_susy_betas.py); the gauginos' Yukawas are fixed at M_S by the matching gu = g sin b, ...;
  - the gluino at M_g, solved with M_GUT from the two unification conditions given M_S (theory/split_susy_checks.py,
    SU(5) vectors and the colour-triplet Higgs at M_GUT);
  - checked: the MSSM top Yukawa stays perturbative from M_S to M_GUT at tan beta = 1; p -> K+ nubar (dimension five);
    the LHC bound on M_g.
Not included: the gaugino Yukawas' two-loop terms, one-loop threshold corrections at M_S and M_DM (the stop mixing
term is absent at the matching scale: X_t is not set by anything here).
    python3 theory/split_susy_resistance.py
"""
import math
import sys

sys.path.insert(0, '.'); sys.path.insert(0, 'theory'); sys.path.insert(0, 'sims')
import split_susy as SS
import split_susy_checks as SC
import su5_24f as U

S = SS.SIM                     # sims/so10_flavour.py
P = SC.P
K16 = 16 * math.pi ** 2
TOL = float(S.num("resistance_engine_tol"))


def split_one_loop(lam, g3, g2, gp, yt, gu, gpu, gd, gpd):
    """16 pi^2 x one-loop betas of (lambda, y_t, gu, gpu, gd, gpd) below M_S, V = lambda |H|^4, g' for Y = 1/2 (SM part
    included; tools/review_split_susy_betas.py derives every term from the general formulas)."""
    bl = (24 * lam ** 2 - 3 * lam * (3 * g2 ** 2 + gp ** 2) + 12 * lam * yt ** 2 - 6 * yt ** 4
          + 3 / 8 * (2 * g2 ** 4 + (g2 ** 2 + gp ** 2) ** 2) + delta_lambda(lam, gu, gpu, gd, gpd))
    byt = yt * (9 / 2 * yt ** 2 - 8 * g3 ** 2 - 9 / 4 * g2 ** 2 - 17 / 12 * gp ** 2) + delta_yt(yt, gu, gpu, gd, gpd)
    gauge_w, gauge_b = 33 / 4 * g2 ** 2 + 3 / 4 * gp ** 2, 9 / 4 * g2 ** 2 + 3 / 4 * gp ** 2
    bgu = gu * (3 * yt ** 2 - gauge_w + 11 / 4 * gu ** 2 + 3 / 4 * gpu ** 2 + gd ** 2 + gpd ** 2 / 2) + gpu * gd * gpd
    bgd = gd * (3 * yt ** 2 - gauge_w + 11 / 4 * gd ** 2 + 3 / 4 * gpd ** 2 + gu ** 2 + gpu ** 2 / 2) + gpd * gu * gpu
    bgpu = gpu * (3 * yt ** 2 - gauge_b + 9 / 4 * gu ** 2 + 5 / 4 * gpu ** 2 + 3 / 2 * gd ** 2 + 2 * gpd ** 2) + 3 * gu * gd * gpd
    bgpd = gpd * (3 * yt ** 2 - gauge_b + 9 / 4 * gd ** 2 + 5 / 4 * gpd ** 2 + 3 / 2 * gu ** 2 + 2 * gpu ** 2) + 3 * gd * gu * gpu
    return [bl, byt, bgu, bgpu, bgd, bgpd]


def delta_lambda(lam, gu, gpu, gd, gpd):
    return (2 * lam * (3 * gu ** 2 + gpu ** 2 + 3 * gd ** 2 + gpd ** 2)
            - (5 / 2 * (gu ** 4 + gd ** 4) + (gpu ** 4 + gpd ** 4) / 2 + gu ** 2 * gpu ** 2 + gd ** 2 * gpd ** 2
               + gu ** 2 * gd ** 2 + gpu ** 2 * gpd ** 2 + 2 * gu * gpu * gd * gpd))


def delta_yt(yt, gu, gpu, gd, gpd):
    return yt * (3 / 2 * (gu ** 2 + gd ** 2) + (gpu ** 2 + gpd ** 2) / 2)


def split_rge(fields):
    """(g1, g2, g3, y_t, y_b, y_tau, lambda, gu, gpu, gd, gpd): the SM's three-loop rhs plus the light states' terms."""
    sm = S.sm_rge(3)
    b1s = [float(v) for v in P.sm_gauge_b()]
    b2s = [[float(v) for v in r] for r in P.sm_two_loop_b()]
    b1, b2 = U.b_with(fields)
    db1 = [a - b for a, b in zip(b1, b1s)]
    db2 = [[a - b for a, b in zip(r, s)] for r, s in zip(b2, b2s)]
    gauginos = any(f is SC.WINO[0] for f in fields)
    rt = math.sqrt(float(S.GUT_NORM))

    def rhs(v, nf):
        out = sm(v[:7], nf)
        gs = v[:3]
        a = [g * g for g in gs]
        for i, g in enumerate(gs):
            out[i] += db1[i] * g ** 3 / K16 + g ** 3 * sum(db2[i][j] * a[j] for j in range(3)) / K16 ** 2
        if not gauginos:
            return out + [0.0] * 4
        g1, g2, g3, yt, _, _, lam, gu, gpu, gd, gpd = v
        full = split_one_loop(lam, g3, g2, g1 * rt, yt, gu, gpu, gd, gpd)
        out[3] += delta_yt(yt, gu, gpu, gd, gpd) / K16
        out[6] += delta_lambda(lam, gu, gpu, gd, gpd) / K16
        return out + [b / K16 for b in full[2:]]
    return rhs


def boundary(state, tan_beta):
    sb, cb = tan_beta / math.sqrt(1 + tan_beta ** 2), 1 / math.sqrt(1 + tan_beta ** 2)
    g2, gp = state[1], state[0] * math.sqrt(float(S.GUT_NORM))
    return [g2 * sb, gp * sb, g2 * cb, gp * cb]


def run_split(low, m_dm, m_g, m_s, tan_beta, steps):
    """The state at M_S from the SM state at M_t, with the gauginos' Yukawas shot to their matching values at M_S."""
    big_mt, state = low
    st = S.integrate_ln_mu(state, big_mt, m_dm, S.sm_rge(3), [], steps) + [0.0] * 4
    segs = sorted([(m_dm, SC.WINO + SS.HIGGSINOS), (m_g, SC.GLUINO)], key=lambda p: p[0])
    st[7:] = boundary(st, tan_beta)
    for _ in range(int(S.num("crit_iterations"))):
        y, mu, fields = list(st), m_dm, []
        for m, f in segs + [(m_s, None)]:
            if m > mu:
                y = S.integrate_ln_mu(y, mu, min(m, m_s), split_rge(fields), [], steps)
                mu = min(m, m_s)
            if f:
                fields = fields + f
        want = boundary(y, tan_beta)
        if max(abs(a / b - 1) for a, b in zip(y[7:], want)) < TOL / 10:
            return y
        st[7:] = [s * w / g for s, w, g in zip(st[7:], want, y[7:])]
    return y


def r_scale(low, m_dm, m_g, steps):
    """M_S where lambda(M_S) = 0 at tan beta = 1 (bisection in ln mu between M_g and M_P), or NaN."""
    lo, hi = math.log(max(m_g, m_dm)), math.log(1e19)
    if run_split(low, m_dm, m_g, math.exp(lo), 1.0, steps)[6] < 0:
        return math.nan
    if run_split(low, m_dm, m_g, math.exp(hi), 1.0, steps)[6] > 0:
        return math.nan
    while hi - lo > TOL:
        mid = (lo + hi) / 2
        if run_split(low, m_dm, m_g, math.exp(mid), 1.0, steps)[6] > 0:
            lo = mid
        else:
            hi = mid
    return math.exp((lo + hi) / 2)


def unif_ms(m_dm, m_g, k=1.0):
    s = SC.solve(m_dm, m_g, k)
    return s["M_S"] if s else math.nan


def predict(low, m_dm, steps, lo_g, hi_g, kappa=1.0, k=1.0):
    """The gluino mass where unification's M_S equals R's: bisection in ln M_g; None if not bracketed. Theory-error
    proxies: kappa puts R's matching at mu = kappa M_S (lambda = 0 there); k puts the colour-triplet Higgs at k M_GUT."""
    def f(lg):
        m_g = math.exp(lg)
        return math.log(unif_ms(m_dm, m_g, k)) - math.log(r_scale(low, m_dm, m_g, steps) / kappa)
    a, b = math.log(lo_g), math.log(hi_g)
    fa, fb = f(a), f(b)
    if not (math.isfinite(fa) and math.isfinite(fb)) or fa * fb > 0:
        return None
    while b - a > TOL:
        m = (a + b) / 2
        fm = f(m)
        if fm * fa > 0:
            a, fa = m, fm
        else:
            b, fb = m, fm
    m_g = math.exp((a + b) / 2)
    s = SC.solve(m_dm, m_g, k)
    return dict(s, M_g=m_g, M_S_R=r_scale(low, m_dm, m_g, steps) / kappa)


def predict_scan(low, m_dm, steps, k, lo_g, hi_g, n):
    """As predict, over [lo_g, hi_g] with n grid points in ln M_g, bisecting inside the first bracket where both ends
    have a solution (unification and R can each fail at the ends of a wide range)."""
    grid = [math.log(lo_g) + i * (math.log(hi_g) - math.log(lo_g)) / (n - 1) for i in range(n)]

    def f(lg):
        m_g = math.exp(lg)
        return math.log(unif_ms(m_dm, m_g, k)) - math.log(r_scale(low, m_dm, m_g, steps))
    vals = [f(g) for g in grid]
    for a, b, fa, fb in zip(grid, grid[1:], vals, vals[1:]):
        if math.isfinite(fa) and math.isfinite(fb) and fa * fb <= 0:
            return predict(low, m_dm, steps, math.exp(a), math.exp(b), k=k)
    return None


def unif_general(m_dm, m_w, m_g, k=1.0):
    """M_S, M_GUT from the two unification conditions with the Higgsinos at m_dm, the wino at m_w, the gluino at m_g
    (theory/split_susy_checks.py's solve with the wino's mass free), the colour-triplet Higgs at k M_GUT."""
    b_sm = [float(v) for v in P.sm_gauge_b()]; s2 = [[float(v) for v in r] for r in P.sm_two_loop_b()]
    sh = U.vec_shift(True); lk = math.log(k)
    shift = [sh[0] + (SC.B_T[0] - SC.B_T[1]) * lk / (2 * math.pi), sh[1] + (SC.B_T[2] - SC.B_T[1]) * lk / (2 * math.pi)]

    def at(m_s, tg):
        pts = sorted([(m_dm, SS.HIGGSINOS), (m_w, SC.WINO), (m_g, SC.GLUINO), (m_s, SS.SFERM + SS.H2)], key=lambda q: q[0])
        v = U.inv_at(0, 2); t0 = math.log(U.x["M_Z"]); extra = []; b1, b2 = b_sm, s2
        for m, f in pts + [(math.exp(tg), None)]:
            tm = min(math.log(m), tg)
            if tm > t0:
                v = P._run_inv(v, b1, b2, t0, tm, 2); t0 = tm
            if f:
                extra += f; b1, b2 = U.b_with(extra)
        return v
    for l_s in (6, 8, 10, 12):
        u = [math.log(10.0 ** l_s), math.log(2e16)]

        def res(u):
            v = at(math.exp(u[0]), u[1]); return [v[0] - v[1] + shift[0], v[2] - v[1] + shift[1]]
        for _ in range(60):
            f0 = res(u)
            if max(map(abs, f0)) < 1e-7:
                if math.log(max(m_dm, m_w, m_g)) <= u[0] < u[1]:
                    v = at(math.exp(u[0]), u[1])
                    return {"M_S": math.exp(u[0]), "M_GUT": math.exp(u[1]), "inv_alpha_GUT": v[1] + U.VEC_T[1] / (12 * math.pi)}
                break
            h = 1e-4; J = []
            for j in range(2):
                d = list(u); d[j] += h; fk = res(d); J.append([(fk[i] - f0[i]) / h for i in range(2)])
            a, b, c, d_ = J[0][0], J[1][0], J[0][1], J[1][1]; det = a * d_ - b * c
            if abs(det) < 1e-14:
                break
            u = [u[0] - (d_ * f0[0] - b * f0[1]) / det, u[1] - (-c * f0[0] + a * f0[1]) / det]
            if not all(map(math.isfinite, u)) or abs(u[1]) > 60 or abs(u[0]) > 60:
                break
    return None


def wino_point(low, m_dm, m_w, lo_g, hi_g, n):
    """The gluino mass with the wino's mass free (Higgsinos the dark matter at m_dm, the wino heavier): R's M_S (the
    counting engine's general running, the gaugino Yukawas where their states are light) equal to unification's."""
    import counting_engine as CE

    def f(lg):
        m_g = math.exp(lg)
        u = unif_general(m_dm, m_w, m_g)
        r = CE.r_scale_general(low, {CE.HIG: m_dm, CE.WIN: m_w, CE.GLU: m_g})
        return (math.log(u["M_S"]) - math.log(r)) if (u and math.isfinite(r)) else math.nan
    grid = [math.log(lo_g) + i * (math.log(hi_g) - math.log(lo_g)) / (n - 1) for i in range(n)]
    vals = [f(g) for g in grid]
    for a, b, fa, fb in zip(grid, grid[1:], vals, vals[1:]):
        if math.isfinite(fa) and math.isfinite(fb) and fa * fb <= 0:
            while b - a > TOL:
                m = (a + b) / 2
                fm = f(m)
                if not math.isfinite(fm):
                    break
                if (fm > 0) == (fa > 0):
                    a, fa = m, fm
                else:
                    b, fb = m, fm
            m_g = math.exp((a + b) / 2)
            return dict(unif_general(m_dm, m_w, m_g), M_g=m_g)
    return None


def mssm_top_max(y_ms, m_s, m_gut, steps):
    """Largest MSSM top Yukawa between M_S and M_GUT at tan beta = 1 (y_t/sin b, y_b/cos b, y_tau/cos b at M_S)."""
    r2 = math.sqrt(2)
    y = list(y_ms[:3]) + [y_ms[3] * r2, y_ms[4] * r2, y_ms[5] * r2]
    rhs = S.yukawa_rhs("MSSM")
    best, mu, n = y[3], m_s, 20
    for i in range(1, n + 1):
        nxt = m_s * (m_gut / m_s) ** (i / n)
        y = S.integrate_ln_mu(y, mu, nxt, rhs, [], steps)
        mu = nxt
        best = max(best, y[3])
    return best


def report():
    P._derived_vub_over_vcb()
    steps = int(S.num("crit_steps_per_efold"))
    anchor = S.smdr_offsets()
    m_h = S._comparison("m_h")[0]
    m_dm = S.dm_relic_mass("fermion doublet (10's (1,2,+-1/2), Dirac)", S._comparison("Omega_c_h2")[0])["M_GeV"]

    def low(over=None, mh=m_h):
        big_mt, _, full = S.anchored_state(over, mh, anchor)
        return big_mt, full

    base = low()
    out = ["R applied to split SUSY: tan beta = 1, M_S where lambda = 0; wino + Higgsinos at M_DM = %.0f GeV (freeze-out)" % m_dm]
    lo_g, hi_g = SC.M_G_LHC / 2, 1e4
    x = S._float_inputs()
    cases = [("central", None, 1.0)] + [(n, {n: x[n] + s_ * S.sig(n)}, s_) for n in ("M_t", "alpha_s_MZ") for s_ in (1, -1)]
    cases += [("M_DM", None, f_) for f_ in (0.9, 1.1)]
    cases += [("kappa", None, f_) for f_ in (0.5, 2.0)]
    ks = (0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0)

    def one(i):
        name, over, f_ = cases[i]
        keep = U.x
        U.x = dict(keep, **(over or {}))      # the shifted input enters unification too (alpha_s), not only lambda
        try:
            r = predict(low(over), m_dm * (f_ if name == "M_DM" else 1), steps, lo_g, hi_g,
                        kappa=f_ if name == "kappa" else 1.0, k=f_ if name == "k_HC" else 1.0)
        finally:
            U.x = keep
        return r["M_g"] if r else math.nan
    mgs = S._parallel_map(one, len(cases))

    def per_k(i):
        r = predict_scan(base, m_dm, steps, ks[i], SC.M_G_LHC / 2, 1e6, 14)
        if not r:
            return None
        flav = P.run_flavour(sorted([P.FlavourRunner(U.x, int(P.num("rg_steps_per_efold"))).mt_msbar, r["M_S"]]),
                             int(P.num("rg_steps_per_efold")), int(P.num("phase_grid")))
        try:
            tau = P.proton_decay_d5(flav, r["M_S"], r["M_GUT"] * ks[i], 1.0)["tau_max"]
        except OverflowError:
            tau = math.nan
        return dict(r, tau=tau)
    krows = S._parallel_map(per_k, len(ks))
    fws = (1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0)
    wrows = S._parallel_map(lambda i: wino_point(base, m_dm, fws[i] * m_dm, SC.M_G_LHC / 2, 1e6, 14), len(fws))
    c = predict(base, m_dm, steps, lo_g, hi_g)
    if not c:
        out.append("  no gluino mass between %.1f and %.0f TeV satisfies R and unification together" % (lo_g / 1e3, hi_g / 1e3))
        return "\n".join(out)
    y_ms = run_split(base, m_dm, c["M_g"], c["M_S"], 1.0, steps)
    out.append("  central: M_g = %.2f TeV, M_S = %.3e GeV (R: %.3e), M_GUT = %.3e GeV, 1/alpha_GUT = %.1f"
               % (c["M_g"] / 1e3, c["M_S"], c["M_S_R"], c["M_GUT"], c["inv_alpha_GUT"]))
    out.append("  at M_S: lambda = %.1e, y_t = %.4f, gu = gd = %.4f, gpu = gpd = %.4f" % (y_ms[6], y_ms[3], y_ms[7], y_ms[8]))
    lo, hi = math.log(base[0]), math.log(1e19)
    while hi - lo > TOL:
        mid = (lo + hi) / 2
        if S.integrate_ln_mu(base[1], base[0], math.exp(mid), S.sm_rge(3), [], steps)[6] > 0:
            lo = mid
        else:
            hi = mid
    sm_ms = math.exp((lo + hi) / 2)
    out.append("  the SM alone: lambda = 0 at %.3e GeV; the light states move R's scale down by a factor %.0f" % (sm_ms, sm_ms / c["M_S_R"]))
    out.append("  sensitivity (M_g in TeV):")
    for (name, over, f_), mg in list(zip(cases, mgs))[1:]:
        lab = ("%+d sigma" % f_) if name in ("M_t", "alpha_s_MZ") else ("x %.2f" % f_)
        out.append("    %-10s %-8s %s" % (name, lab, "no solution" if not math.isfinite(mg) else "%.3f" % (mg / 1e3)))
    d = [mg - c["M_g"] for mg in mgs[1:]]
    if all(map(math.isfinite, d)):
        err = math.sqrt(sum(((d[2 * k] - d[2 * k + 1]) / 2) ** 2 for k in range(3)))
        th = abs(d[6] - d[7]) / 2
        out.append("  theory error: R's matching scale M_S/2 .. 2 M_S (the missing one-loop matching and two-loop gaugino terms);")
        out.append("    the stop threshold adds nothing: R with tan beta = 1 needs it to vanish too (X_t/M_S = 0 or sqrt 12)")
        out.append("  AT M_HC = M_GUT: M_g = %.2f +- %.2f (inputs, dark-matter mass) +- %.2f (theory) TeV = %.2f +- %.2f TeV"
                   % (c["M_g"] / 1e3, err / 1e3, th / 1e3, c["M_g"] / 1e3, math.hypot(err, th) / 1e3))
    out.append("  the colour-triplet Higgs mass M_HC = k M_GUT is not fixed by anything here (the GUT spectrum is unknown):")
    out.append("  M_g as a function of k, with p -> K+ nubar at each (dimension five, tan beta = 1; limit %.1e yr)"
               % P._comparison("tau_p_K_nu")[0])
    out.append("  %7s %10s %11s %11s %10s" % ("k", "M_g (TeV)", "M_S (GeV)", "M_GUT (GeV)", "tau (yr)"))
    allowed = []
    for k_, r in zip(ks, krows):
        if not r:
            out.append("  %7.2f   no solution with M_g between 1.1 and 1000 TeV" % k_)
            continue
        okp = math.isfinite(r["tau"]) and r["tau"] >= P._comparison("tau_p_K_nu")[0]
        okg = r["M_g"] >= SC.M_G_LHC
        out.append("  %7.2f %10.2f %11.2e %11.2e %10.1e %s" % (k_, r["M_g"] / 1e3, r["M_S"], r["M_GUT"], r["tau"],
                   ("ok" if okp else "p decay FAIL") + ("" if okg else ", LHC-excluded")))
        if okp and okg:
            allowed.append(r["M_g"])
    if allowed:
        out.append("  RESULT: over the k allowed by the proton and the LHC on this grid, M_g runs from %.1f to %.1f TeV;"
                   " the single number needs M_HC = M_GUT" % (min(allowed) / 1e3, max(allowed) / 1e3))
    # checks
    top = mssm_top_max(y_ms, c["M_S"], c["M_GUT"], steps)
    out.append("  MSSM top Yukawa at tan beta = 1, M_S -> M_GUT: largest %.3f (perturbative limit %.3f): %s"
               % (top, S.PERTURBATIVE_LIMIT, "ok" if top < S.PERTURBATIVE_LIMIT else "FAIL"))
    out.append("  LHC: M_g > %.1f TeV: %s" % (SC.M_G_LHC / 1e3, "ok" if c["M_g"] > SC.M_G_LHC else "FAIL"))
    flav = P.run_flavour(sorted([P.FlavourRunner(U.x, int(P.num("rg_steps_per_efold"))).mt_msbar, c["M_S"]]),
                         int(P.num("rg_steps_per_efold")), int(P.num("phase_grid")))
    lim = P._comparison("tau_p_K_nu")[0]
    try:
        tau = P.proton_decay_d5(flav, c["M_S"], c["M_GUT"], 1.0)["tau_max"]
        out.append("  p -> K+ nubar (dimension five, M_HC = M_GUT, tan beta = 1): tau = %.1e yr (limit %.1e): %s"
                   % (tau, lim, "ok" if tau >= lim else "FAIL"))
    except OverflowError:
        out.append("  p -> K+ nubar: the MSSM Yukawas hit a Landau pole below M_GUT: FAIL")
    a_l = P.proton_long_distance(P.FlavourRunner(U.x, int(P.num("rg_steps_per_efold"))), U.x)
    lim6 = P._comparison("tau_p_e_pi0")[0]
    out.append("  the Higgsino-wino tie dropped: the Higgsinos are the dark matter, the wino heavier (M_HC = M_GUT);")
    out.append("  p -> e+ pi0 (dimension six) against %.1e yr" % lim6)
    out.append("  %9s %10s %11s %11s %10s" % ("M_W (GeV)", "M_g (TeV)", "M_S (GeV)", "M_GUT (GeV)", "tau (yr)"))
    band = list(allowed)
    ms = [r["M_S"] for r in krows if r and r["M_g"] in allowed]
    for f_, r in zip(fws, wrows):
        if not r:
            out.append("  %9.0f   no solution with M_g between 1.1 and 1000 TeV" % (f_ * m_dm))
            continue
        tau6 = P.proton_lifetime(U.x, r["M_GUT"], 1 / r["inv_alpha_GUT"], r["M_S"], a_l)
        fails = ([] if r["M_g"] >= SC.M_G_LHC else ["LHC-excluded"]) + ([] if tau6 >= lim6 else ["p decay FAIL"])
        out.append("  %9.0f %10.2f %11.2e %11.2e %10.1e %s" % (f_ * m_dm, r["M_g"] / 1e3, r["M_S"], r["M_GUT"], tau6,
                                                           ", ".join(fails) or "ok"))
        if not fails:
            band.append(r["M_g"]); ms.append(r["M_S"])
    out.append("  FINAL: the lightest gluino, %.2f TeV, comes with the wino at the Higgsino mass and M_HC = M_GUT; a heavier"
               " wino or a lighter colour-triplet raises it, up to %.1f TeV on these grids where the proton and the LHC still"
               " allow. Fixed throughout: tan beta = 1, Higgsino dark matter at %.0f GeV, M_S between %.1e and %.1e GeV"
               % (min(band) / 1e3, max(band) / 1e3, m_dm, min(ms), max(ms)))
    return "\n".join(out)


if __name__ == "__main__":
    print(report())
