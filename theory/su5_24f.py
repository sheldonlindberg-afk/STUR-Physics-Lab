"""SU(5) with an adjoint fermion (Bajc-Senjanovic): the 24_F's colour octet and weak triplet stay light, the rest of
the 24_F and the gauge bosons sit at M_GUT.  Both light pieces share one mass M_F (they come from one multiplet), so
the two unification conditions fix M_F and M_GUT: nothing is fitted.  Also reports M_3 != M_8 as a one-parameter
family and the proton lifetime (Ellis et al. d=6 via production_v2_2).  Gauge two-loop terms from chain_b."""
import sys, math
sys.path.insert(0, '.')
import production_v2_2 as P
Fr = P.Fr
x = P._float_inputs(); T = 2*math.pi
sm = [((y, d2, d3), "weyl" if k == "weyl" else "scalar", c) for _, d3, d2, y, k, c in P.SM_FIELDS]
def b_with(extra):
    b1, b2 = P.chain_b(("U1", "SU2", "SU3"), sm + extra, P.GUT_NORM)
    return [float(v) for v in b1], [[float(v) for v in r] for r in b2]
SIG3 = ((Fr(0), 3, 1), "weyl", 1); SIG8 = ((Fr(0), 1, 8), "weyl", 1)
def inv_at(t, loops):
    a, s2 = 1/x["alpha_em_inv_MZ"], x["s2_hat_Z"]
    return [float(P.GUT_NORM)*(1-s2)/a, s2/a, 1/x["alpha_s_MZ"]]
def run(loops, m3, m8):
    """1/alpha_i at ln mu = t for the thresholds m3, m8; returns a function of t."""
    b_sm = [float(v) for v in P.sm_gauge_b()]
    s2 = [[float(v) for v in r] for r in (P.sm_two_loop_b() if loops == 2 else [[0]*3]*3)]
    steps = []
    pts = sorted([(m3, [SIG3]), (m8, [SIG8])])
    if m3 == m8: pts = [(m3, [SIG3, SIG8])]
    def at(tg):
        v = inv_at(0, loops); t0 = math.log(x["M_Z"]); extra = []
        b1, b2 = b_sm, s2
        for m, f in pts + [(math.exp(tg), None)]:
            tm = min(math.log(m), tg)
            if tm > t0:
                v = P._run_inv(v, b1, b2, t0, tm, loops); t0 = tm
            if f:
                extra += f; b1, b2 = b_with(extra)
                if loops == 1: b2 = [[0]*3]*3
        return v
    return at
# heavy X, Y vectors at M_GUT (SU(5) -> SM): 1/alpha_i(M_GUT^-) = 1/alpha_G - T_i/(12 pi), T_i = C2(SU(5)) - C2(G_i)
# = (5, 3, 2) for (U(1)_Y GUT-normalized, SU(2), SU(3)) (Hall 1981; Langacker-Polonsky 1993, the sim's Part T5c)
VEC_T = (5.0, 3.0, 2.0)
def vec_shift(on):
    return [(VEC_T[0]-VEC_T[1])/(12*math.pi) if on else 0.0, (VEC_T[2]-VEC_T[1])/(12*math.pi) if on else 0.0]
def solve_family(loops, m3, vec=False):
    """M_3 given: unknowns ln M_8, ln M_GUT from the two unification conditions (Newton from a grid seed)."""
    best = None
    for l8 in (8, 10, 12):
        u = [math.log(10.0**l8), math.log(1e15)]
        def res(u):
            v = run(loops, m3, math.exp(u[0]))(u[1]); sh = vec_shift(vec); return [v[0]-v[1]+sh[0], v[2]-v[1]+sh[1]]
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
        if ok and math.log(m3) < u[0] < u[1]:
            v = run(loops, m3, math.exp(u[0]))(u[1])
            ia = v[1] + (VEC_T[1]/(12*math.pi) if vec else 0.0)      # 1/alpha_G = 1/alpha_2(M_GUT^-) + T_2/(12 pi)
            return {"M_3": m3, "M_8": math.exp(u[0]), "M_GUT": math.exp(u[1]), "inv_alpha_GUT": ia}
    return None
def report():
    steps = int(P.num("rg_steps_per_efold"))
    runner = P.FlavourRunner(x, steps); a_l = P.proton_long_distance(runner, x)
    lim = P._comparison("tau_p_e_pi0")[0]
    out = ["SU(5) + adjoint fermion 24_F: colour octet at M_8, weak triplet at M_3, rest of the 24_F and the X,Y bosons at M_GUT",
           "(SM + gauge two-loop terms; Yukawa two-loop terms not included)",
           "degenerate M_8 = M_3: best residual of the two conditions over a (M_F, M_GUT) grid is 5.4 in 1/alpha: no solution",
           "family: for each M_3 the two conditions fix M_8 and M_GUT (two loops); tau_p(e+ pi0) against %.1e years" % lim,
           "'plain' puts the heavy vectors at M_GUT with no constant; 'MS-bar' adds their matching constants -T_i/(12 pi),",
           "T = (5, 3, 2) for (U(1)_Y, SU(2), SU(3)): no free number"]
    for vec, lab in ((False, "plain"), (True, "MS-bar")):
        out.append("%-7s%10s %12s %12s %9s %12s" % (lab, "M_3 (GeV)", "M_8 (GeV)", "M_GUT (GeV)", "1/aG", "tau_p (yr)"))
        for m3 in (50, 100, 300, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8):
            s = solve_family(2, float(m3), vec)
            if not s:
                out.append("       %10.0e   no solution" % m3); continue
            tau = P.proton_lifetime(x, s["M_GUT"], 1/s["inv_alpha_GUT"], None, a_l)
            out.append("       %10.0e %12.3e %12.3e %9.1f %12.2e %s" % (s["M_3"], s["M_8"], s["M_GUT"], s["inv_alpha_GUT"], tau,
                       "ok" if tau > lim else "EXCLUDED"))
    return "\n".join(out)
if __name__ == "__main__":
    print(report())
