"""The multiple-point principle at PS+15's M_I: lambda_1(M_I) = 0 and beta_lambda_1(M_I) = 0 together.

Froggatt and Nielsen's principle (two degenerate vacua) asks for both at one scale. Part L applied it at M_P in the SM.
At PS+15's own scale it is R (lambda_1 = 0, the resistance sim) plus one more condition, and the dark-matter doublet's
quartics are what can meet it: they enter beta_lambda_1 as 2 lambda_3^2 + 2 lambda_3 lambda_4 + lambda_4^2 (+ lambda_5^2,
zero here), against the SM's negative top-loop part. Two conditions fix two numbers: along each direction of
(lambda_3, lambda_4) at the doublet's mass, beta_lambda_1(M_I) = 0 fixes the size, and R then fixes the top pole mass at
the measured m_h. The dark-matter mass follows from freeze-out at those quartics, and lambda_L = (lambda_3 + lambda_4)/2
from them too. If the M_t it needs is far from the measured one, the principle is excluded for PS+15.

The engines: the resistance sim's (resistance/resistance_principle.py, imported unchanged): the three-loop SM lambda,
the doublet's one-loop running and closed-form one-loop betas, the relic mass. beta_lambda_1 at M_I is the slope of the
accurate lambda_1 = lambda_SM (three loops) + the doublet's one-loop shift, so that it is that lambda_1 which touches zero
at M_I and nowhere below.
Assumed, and stated: the directions scanned (THETAS), lambda_2 = 1/16 (R2's smallest; it does not enter
beta_lambda_1), lambda_5 = 0 (T15c).
"""
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ps15_top_mass as TM  # noqa: E402

R = TM.R
THETAS = (-60, -45, -30, -15, 0, 15, 30, 45, 60, 75, 90)    # deg: lambda_3 = r cos, lambda_4 = r sin at the doublet's mass
L2 = 1 / 16
INTERP_GENEROUS = 1.0          # GeV: the top mass's interpretation error, the largest theory/resistance_mt_interpretation.py uses


def TM_ERRORS():
    """R's input and theory errors on M_t, from theory/ps15_top_mass.py's expected output."""
    import re
    with open(os.path.join(HERE, "..", "results", "theory", "ps15_top_mass.txt"), encoding="utf-8") as fh:
        m = re.search(r"LEDGER: M_t = [0-9.]+ \+/- ([0-9.]+) \(inputs\) \+/- ([0-9.]+) \(theory\)", fh.read())
    return float(m.group(1)), float(m.group(2))


class MPP:
    def __init__(self):
        self.s = TM.Solver()
        self.mh = R._comparison("m_h")[0]
        self.m_i = self.s.m_i()
        self.omega = R._comparison("Omega_c_h2")[0]
        self._sm = {}

    def m_phi(self, l3, l4):
        q_ = 2 * R._state_average(R.inert_quartic_table(l3, l4, 0.0), range(4)) / (32 * math.pi)
        return R.dm_relic_mass(R.PS15_DM, self.omega, q_)["M_GeV"]

    def sm(self, mt):
        """The matched SM couplings at M_t and lambda_SM's three-loop path to M_I, cached per M_t."""
        if mt not in self._sm:
            big_mt, _, full = R.anchored_state({"M_t": mt}, self.mh, self.s.crit["smdr"])
            self._sm[mt] = (big_mt, full, R._sm_lambda_path(full, big_mt, self.m_i, self.s.steps))
        return self._sm[mt]

    def flows(self, mt, l3, l4):
        big_mt, full, path = self.sm(mt)
        m_phi = self.m_phi(l3, l4)
        st_m = R.run_sm(full, big_mt, m_phi, 3, self.s.steps)
        st = list(st_m[:4]) + [st_m[6], L2, l3, l4, 0.0]
        t0, t1 = math.log(m_phi), math.log(self.m_i)
        wd, _ = R.inert_integrate(st, t0, t1, True)
        wo, _ = R.inert_integrate(st, t0, t1, False)
        ok = R.inert_pair(st, t0, t1 - 1 / R.num("resistance_inert_steps"), path)[2]
        return wd, wo, path(t1), m_phi, ok

    def beta1(self, wd, wo, path):
        """d lambda_1/d ln mu at M_I for the accurate lambda_1 = lambda_SM (three loops) + the doublet's shift: the
        tabulated path's slope over its last step, plus the difference of the two flows' one-loop betas."""
        t1, h = math.log(self.m_i), 1 / R.num("resistance_inert_steps")
        return (path(t1) - path(t1 - h)) / h + R.inert_rge(wd, True)[4] - R.inert_rge(wo, False)[4]

    def size_for_beta0(self, mt, th):
        """r at which beta_lambda_1(M_I) = 0 (lambda_1 = 0) along direction th, by bisection; None if never."""
        c, s_ = math.cos(math.radians(th)), math.sin(math.radians(th))

        path = self.sm(mt)[2]

        def b(r):
            wd, wo = self.flows(mt, r * c, r * s_)[:2]
            return self.beta1(wd, wo, path) if all(math.isfinite(x) for x in wd) else math.inf
        lo, hi = 0.0, 0.05
        while b(hi) < 0:
            hi *= 1.5
            if hi > R.num("potential_lambda_max"):
                return None
        for _ in range(30):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if b(mid) < 0 else (lo, mid)
        return (lo + hi) / 2

    def solve(self, th, mt0=172.67):
        """Alternate: the size from beta_lambda_1(M_I) = 0 at the current M_t, then M_t from R at that size, until M_t
        moves by less than 1e-5 GeV; the last step is R's, so lambda_1(M_I) = 0 holds exactly and beta's residual is
        what the alternation leaves."""
        mt, l3, l4 = mt0, None, None
        for _ in range(16):
            r = self.size_for_beta0(mt, th)
            if r is None:
                return None
            l3, l4 = r * math.cos(math.radians(th)), r * math.sin(math.radians(th))

            def f(m):
                wd, wo, lsm, _, _ = self.flows(m, l3, l4)
                return lsm + wd[4] - wo[4]
            a, b = mt, mt + 0.5
            fa, fb = f(a), f(b)
            for _ in range(40):
                cnew = b - fb * (b - a) / (fb - fa)
                a, fa, b, fb = b, fb, cnew, f(cnew)
                if abs(b - a) < 1e-7:
                    break
            moved = abs(b - mt)
            mt = b
            if moved < 1e-5:
                break
        wd, wo, lsm, m_phi, ok = self.flows(mt, l3, l4)
        return {"lam1": lsm + wd[4] - wo[4], "beta1": self.beta1(wd, wo, self.sm(mt)[2]),
                "theta": th, "l3": l3, "l4": l4, "lL": (l3 + l4) / 2, "M_t": mt, "d": wd[4] - wo[4], "M": m_phi, "ok": ok,
                "l_MI": wd[5:8]}


def main():
    t0 = time.perf_counter()
    m = MPP()
    rows = [m.solve(th) for th in THETAS]
    return {"rows": rows, "M_I": m.m_i, "m_h": m.mh, "M_t_meas": R.inp("M_t"), "M_t_sig": R.sig("M_t"),
            "elapsed": time.perf_counter() - t0}


def report(o):
    w = ["=" * 78, "THE MULTIPLE-POINT PRINCIPLE AT PS+15's M_I (lambda_1 = 0 and beta_lambda_1 = 0)", "=" * 78]
    w.append(f"  M_I = {o['M_I']:.3e} GeV; measured m_h = {o['m_h']:.2f} GeV; lambda_2 = {L2:g}, lambda_5 = 0.")
    w.append("  Along each direction (lambda_3, lambda_4) at the doublet's mass, beta_lambda_1(M_I) = 0 fixes the size, R the top mass:")
    w.append("    theta   lambda_3  lambda_4  lambda_L   M_DM (GeV)  shift d    M_t (GeV)  bounded")
    ok_rows = []
    for r_ in o["rows"]:
        if r_ is None:
            continue
        ok_rows.append(r_)
        w.append(f"    {r_['theta']:+4d}   {r_['l3']:+.4f}   {r_['l4']:+.4f}   {r_['lL']:+.4f}   {r_['M']:8.0f}    {r_['d']:+.5f}   "
                 f"{r_['M_t']:8.3f}   {'yes' if r_['ok'] else 'no'}")
    n_none = sum(r_ is None for r_ in o["rows"])
    if n_none:
        w.append(f"    ({n_none} directions never reach beta_lambda_1 = 0 inside the box.)")
    allowed = [r_ for r_ in ok_rows if r_["ok"]]
    if allowed:
        lo = min(r_["M_t"] for r_ in allowed)
        pull = (lo - o["M_t_meas"]) / o["M_t_sig"]
        w.append(f"  The principle needs M_t >= {lo:.2f} GeV over the directions that keep the potential bounded; measured"
                 f" {o['M_t_meas']:.2f} +/- {o['M_t_sig']:.2f}: {pull:+.1f} sigma (measurement error only).")
        tm = TM_ERRORS()
        full = math.sqrt(tm[0] ** 2 + tm[1] ** 2 + o["M_t_sig"] ** 2 + INTERP_GENEROUS ** 2)
        w.append(f"  With R's input and theory errors on M_t ({tm[0]:.2f}, {tm[1]:.2f}; theory/ps15_top_mass.py) and a generous"
                 f" {INTERP_GENEROUS:.1f} GeV interpretation error: {(lo - o['M_t_meas']) / full:+.1f} sigma.")
        w.append("  RESULT: " + ("the multiple-point principle at M_I is excluded for PS+15: the doublet's quartics large enough"
                                 " to stop lambda_1's fall also lift it by far more than the measured top mass allows."
                                 if (lo - o["M_t_meas"]) / full > 3 else "the principle is allowed; it predicts the doublet's quartics."))
    checks = [("lambda_1(M_I) = 0 at every solved direction (|lambda_1| < 1e-8)", all(abs(r_["lam1"]) < 1e-8 for r_ in ok_rows)),
              ("and beta_lambda_1(M_I) = 0 (|beta| < 1e-5, under 1 % of its terms; largest "
               + f"{max(abs(r_['beta1']) for r_ in ok_rows):.1e})", all(abs(r_["beta1"]) < 1e-5 for r_ in ok_rows)),
              ("the doublet's shift is positive at every solved direction", all(r_["d"] > 0 for r_ in ok_rows))]
    w.append("")
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    return "\n".join(w)


if __name__ == "__main__":
    o = main()
    print(report(o))
    print(f"Elapsed: {o['elapsed']:.1f} s")
