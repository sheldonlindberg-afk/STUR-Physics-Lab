"""Split supersymmetry, the conditions the unification family did not test (theory/split_susy.py).
Fixed by physics, nothing fitted: wino and Higgsinos at the dark-matter mass M_h (freeze-out of a Dirac doublet at the
measured Omega_c h^2); the sfermions and second Higgs doublet at M_S; the gluino at M_g, which the LHC bounds from below;
the X,Y vectors at M_GUT with their MS-bar constants; the colour-triplet Higgs at M_HC = k M_GUT, with k set by the
dimension-five proton limit (lifetime grows as M_HC^2) and its threshold on unification included.
Solved: M_S and M_GUT from the two unification conditions, k from p -> K+ nubar, tan(beta) from the measured Higgs mass
(lambda_SM(M_S) = (g^2 + g'^2) cos^2(2 beta)/8 at the matching scale, SM running to M_S: the light gauginos' effect on
lambda between M_h and M_S is neglected)."""
import sys, math
sys.path.insert(0, '.'); sys.path.insert(0, 'theory'); sys.path.insert(0, 'sims')
import production_v2_2 as P
import split_susy as SS
import su5_24f as U
Fr = P.Fr
M_G_LHC = 2.2e3      # GeV: ATLAS 13 TeV, 140 fb^-1, long-lived gluino R-hadrons: m < 2.2 TeV excluded (arXiv:2502.06694)
B_T = (2/5, 0.0, 1.0)  # colour-triplet Higgs (scalar + fermion, both triplets): (U(1)_Y GUT-norm, SU(2), SU(3))
WINO = [((Fr(0), 3, 1), "weyl", 1)]; GLUINO = [((Fr(0), 1, 8), "weyl", 1)]
def run3(m_h, m_g, m_s):
    b_sm = [float(v) for v in P.sm_gauge_b()]; s2 = [[float(v) for v in r] for r in P.sm_two_loop_b()]
    pts = sorted([(m_h, WINO + SS.HIGGSINOS), (m_g, GLUINO), (m_s, SS.SFERM + SS.H2)], key=lambda p: p[0])
    def at(tg):
        v = U.inv_at(0, 2); t0 = math.log(U.x["M_Z"]); extra = []; b1, b2 = b_sm, s2
        for m, f in pts + [(math.exp(tg), None)]:
            tm = min(math.log(m), tg)
            if tm > t0:
                v = P._run_inv(v, b1, b2, t0, tm, 2); t0 = tm
            if f:
                extra += f; b1, b2 = U.b_with(extra)
        return v
    return at
def solve(m_h, m_g, k):
    sh = U.vec_shift(True); lk = math.log(k)
    shift = [sh[0] + (B_T[0]-B_T[1])*lk/(2*math.pi), sh[1] + (B_T[2]-B_T[1])*lk/(2*math.pi)]
    for l_s in (6, 8, 10, 12):
        u = [math.log(10.0**l_s), math.log(2e16)]
        def res(u):
            v = run3(m_h, m_g, math.exp(u[0]))(u[1]); return [v[0]-v[1]+shift[0], v[2]-v[1]+shift[1]]
        ok = False
        for _ in range(60):
            f0 = res(u)
            if max(map(abs, f0)) < 1e-7: ok = True; break
            h = 1e-4; J = []
            for j in range(2):
                d = list(u); d[j] += h; fk = res(d); J.append([(fk[i]-f0[i])/h for i in range(2)])
            a, b, c, d_ = J[0][0], J[1][0], J[0][1], J[1][1]; det = a*d_ - b*c
            if abs(det) < 1e-14: break
            u = [u[0]-(d_*f0[0]-b*f0[1])/det, u[1]-(-c*f0[0]+a*f0[1])/det]
            if not all(map(math.isfinite, u)) or abs(u[1]) > 60 or abs(u[0]) > 60: break
        if ok and math.log(max(m_h, m_g)) <= u[0] < u[1]:
            v = run3(m_h, m_g, math.exp(u[0]))(u[1])
            return {"M_S": math.exp(u[0]), "M_GUT": math.exp(u[1]), "inv_alpha_GUT": v[1] + U.VEC_T[1]/(12*math.pi) + B_T[1]*0}
    return None
def higgs(m_s):
    """tan(beta) from the measured Higgs mass; None if the tree-level boundary cannot reach it (cos^2 2beta > 1)."""
    lam = P.lambda_at_scale({}, P._comparison("m_h")[0], m_s)
    a1, a2, a3 = P._alpha_one_loop(m_s, U.x, None)
    g2, gp2 = 4*math.pi*a2, 4*math.pi*a1*float(P.GUT_NORM)         # g'^2 for Y/2 normalization: alpha_Y = (3/5) alpha_1
    gp2 = 4*math.pi*(float(P.GUT_NORM)*a1)
    c2 = 8*lam/(g2+gp2)
    if c2 > 1 or c2 < 0: return {"lambda": lam, "cos2_2beta": c2, "tan_beta": None}
    c = math.sqrt(c2); return {"lambda": lam, "cos2_2beta": c2, "tan_beta": math.sqrt((1+c)/(1-c))}
def d5(flav, m_s, m_gut, tb, k):
    r = P.proton_decay_d5(flav, m_s, m_gut*k, tb); return r
K_GRID = (1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0)
def final(m_h, m_g, flav_cache):
    """Smallest k = M_HC/M_GUT on a fixed grid whose consistent solution (unification re-solved with the triplet's
    threshold) passes p -> K+ nubar: tau(k) = k^2 tau(k = 1 at the same M_S, M_GUT, tan beta)."""
    lim = P._comparison("tau_p_K_nu")[0]; last = None
    for k in K_GRID:
        s = solve(m_h, m_g, k)
        if not s: continue
        hg = higgs(s["M_S"]); last = dict(s, k=k, higgs=hg, tau_max=None)
        if hg["tan_beta"] is None: continue
        tb = max(hg["tan_beta"], 1.5)
        try:
            r = P.proton_decay_d5(flav_cache(s["M_S"]), s["M_S"], s["M_GUT"], tb)
        except OverflowError:
            last["note"] = "MSSM Yukawa Landau pole"; continue
        last = dict(s, k=k, higgs=hg, tb=tb, tau_max=r["tau_max"] * k**2, tau_k1=r["tau_max"])
        if last["tau_max"] >= lim: last["passes"] = True; return last
    return last
def report():
    P._derived_vub_over_vcb()
    steps = int(P.num("rg_steps_per_efold")); grid = int(P.num("phase_grid"))
    mt = P.FlavourRunner(U.x, steps).mt_msbar
    cache = {}
    def flav_cache(m_s):
        key = round(math.log(m_s), 1)
        if key not in cache: cache[key] = P.run_flavour(sorted([mt, m_s]), steps, grid)
        return cache[key]
    m_h = SS.SIM.dm_relic_mass("fermion doublet (10's (1,2,+-1/2), Dirac)", P._comparison("Omega_c_h2")[0])["M_GeV"]
    out = ["Split SUSY, the untested conditions: wino and Higgsinos at the dark-matter mass M_h = %.0f GeV;" % m_h,
           "gluino M_g (LHC: M_g > %.1f TeV, ATLAS 13 TeV 140 fb^-1 long-lived R-hadrons, arXiv:2502.06694); colour-triplet Higgs at k M_GUT, k from p -> K+ nubar" % (M_G_LHC/1e3),
           "%9s %11s %11s %7s %9s %6s %6s %11s" % ("M_g (GeV)", "M_S (GeV)", "M_GUT (GeV)", "1/aG", "cos^2 2b", "tan b", "k", "d5 tau (yr)")]
    for m_g in (m_h, 2.2e3, 3e3, 5e3, 1e4):
        r = final(m_h, m_g, flav_cache)
        if not r:
            out.append("%9.0e  no unification solution with M_S >= M_g" % m_g); continue
        h = r["higgs"]
        out.append("%9.2e %11.3e %11.3e %7.1f %9.2f %6s %6.1f %11s %s" % (
            m_g, r["M_S"], r["M_GUT"], r["inv_alpha_GUT"], h["cos2_2beta"],
            "%.1f" % h["tan_beta"] if h["tan_beta"] else "none", r["k"], "%.1e" % r["tau_max"] if r.get("tau_max") else "n/a",
            ("LHC-excluded " if m_g < M_G_LHC else "") + ("" if r.get("passes") else "d5/Higgs FAIL")))
    out.append("sensitivity to the Higgsino mass (Sommerfeld enhancement and gaugino mixing shift it), M_g = 3 TeV:")
    for f in (0.9, 1.0, 1.1):
        s = solve(f*m_h, 3e3, 1.0)
        out.append("  M_h = %.0f GeV: %s" % (f*m_h, "no solution" if not s else "M_S = %.2e GeV, M_GUT = %.2e GeV" % (s["M_S"], s["M_GUT"])))
    return "\n".join(out)
if __name__ == "__main__":
    print(report())
