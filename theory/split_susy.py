"""Split supersymmetry: gauginos (wino, gluino, bino) and the two Higgsinos at M_f, the sfermions and a second Higgs
doublet at M_S >= M_f, above M_S the full MSSM, X,Y vectors at M_GUT (SU(5)).  Two unification conditions, three
unknowns: for each M_f the conditions fix M_S and M_GUT, a one-parameter family, nothing fitted.  Gauge two-loop terms
from chain_b (no Yukawa two-loop); heavy-vector MS-bar constants T = (5, 3, 2) as in su5_24f.py."""
import sys, math
sys.path.insert(0, '.'); sys.path.insert(0, 'theory')
import production_v2_2 as P
sys.path.insert(0, 'sims')
import so10_flavour as SIM            # the freeze-out calculation (Part AA3)
import su5_24f as U                       # the running machinery and the vector constants
Fr = P.Fr
sm = U.sm
GAUGINOS = [((Fr(0), 3, 1), "weyl", 1), ((Fr(0), 1, 8), "weyl", 1)]      # wino, gluino (the bino is a singlet)
HIGGSINOS = [((Fr(1, 2), 2, 1), "weyl", 1), ((Fr(-1, 2), 2, 1), "weyl", 1)]
SFERM = [((y, d2, d3), "scalar", c) for _, d3, d2, y, k, c in P.SM_FIELDS if k == "weyl"]
H2 = [((Fr(1, 2), 2, 1), "scalar", 1)]
def run(m_f, m_s):
    b_sm = [float(v) for v in P.sm_gauge_b()]
    s2 = [[float(v) for v in r] for r in P.sm_two_loop_b()]
    pts = sorted([(m_f, GAUGINOS + HIGGSINOS), (m_s, SFERM + H2)], key=lambda p: p[0])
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
def solve(m_f, vec=True):
    for l_s in (8, 10, 12, 14):
        u = [math.log(10.0**l_s), math.log(2e16)]
        sh = U.vec_shift(vec)
        def res(u):
            v = run(m_f, math.exp(u[0]))(u[1]); return [v[0]-v[1]+sh[0], v[2]-v[1]+sh[1]]
        ok = False
        for _ in range(60):
            f0 = res(u)
            if max(map(abs, f0)) < 1e-7: ok = True; break
            h = 1e-4; J = []
            for k in range(2):
                d = list(u); d[k] += h; fk = res(d); J.append([(fk[i]-f0[i])/h for i in range(2)])
            a, b, c, d_ = J[0][0], J[1][0], J[0][1], J[1][1]
            det = a*d_ - b*c
            if abs(det) < 1e-14: break
            u = [u[0]-(d_*f0[0]-b*f0[1])/det, u[1]-(-c*f0[0]+a*f0[1])/det]
            if not all(map(math.isfinite, u)) or abs(u[1]) > 60 or abs(u[0]) > 60: break
        if ok and math.log(m_f) <= u[0] < u[1]:
            v = run(m_f, math.exp(u[0]))(u[1])
            return {"M_f": m_f, "M_S": math.exp(u[0]), "M_GUT": math.exp(u[1]), "inv_alpha_GUT": v[1] + (U.VEC_T[1]/(12*math.pi) if vec else 0)}
    return None
def report():
    runner = P.FlavourRunner(U.x, int(P.num("rg_steps_per_efold"))); a_l = P.proton_long_distance(runner, U.x)
    lim = P._comparison("tau_p_e_pi0")[0]
    out = ["Split supersymmetry (SU(5)): gauginos and Higgsinos at M_f, sfermions and the second Higgs doublet at M_S >= M_f",
           "(two loops, gauge terms only; heavy-vector MS-bar constants T = (5, 3, 2); dimension-five proton decay suppressed",
           "by the heavy sfermions, so only the dimension-six lifetime against %.1e years is shown)" % lim,
           "%10s %12s %12s %9s %12s" % ("M_f (GeV)", "M_S (GeV)", "M_GUT (GeV)", "1/aG", "tau_p (yr)")]
    for m_f in (1e2, 3e2, 1e3, 3e3, 1e4, 1e5, 1e6, 1e8, 1e10):
        s = solve(m_f)
        if not s:
            out.append("%10.0e   no solution with M_S >= M_f" % m_f); continue
        tau = P.proton_lifetime(U.x, s["M_GUT"], 1/s["inv_alpha_GUT"], None, a_l)
        out.append("%10.0e %12.3e %12.3e %9.1f %12.2e %s" % (m_f, s["M_S"], s["M_GUT"], s["inv_alpha_GUT"], tau,
                   "ok" if tau > lim else "EXCLUDED"))
    name = "fermion doublet (10's (1,2,+-1/2), Dirac)"
    m_dm = SIM.dm_relic_mass(name, P._comparison("Omega_c_h2")[0])["M_GeV"]
    s = solve(m_dm)
    out.append("Higgsino dark matter as the light fermion: freeze-out of a Dirac doublet at the measured Omega_c h^2 gives M = %.0f GeV"
               " (tree-level s-wave, no Sommerfeld or mixing)," % m_dm)
    if s:
        tau = P.proton_lifetime(U.x, s["M_GUT"], 1/s["inv_alpha_GUT"], None, a_l)
        out.append("so M_f = %.0f GeV is fixed, and the two conditions predict M_S = %.2e GeV, M_GUT = %.2e GeV, 1/aG = %.1f,"
                   " tau_p = %.1e years (%s)." % (m_dm, s["M_S"], s["M_GUT"], s["inv_alpha_GUT"], tau, "ok" if tau > lim else "EXCLUDED"))
    else:
        out.append("and the unification conditions have no solution at that M_f.")
    return "\n".join(out)
if __name__ == "__main__":
    print(report())
