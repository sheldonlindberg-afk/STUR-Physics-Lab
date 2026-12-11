"""The top pole mass from R at PS+15's M_I: lambda_1(M_I) = 0 with the dark-matter doublet running, solved for M_t at the
measured Higgs mass.

The resistance sim (resistance/resistance_principle.py, R2) reads R as a ceiling on m_h because the doublet's quartics
are free. Here the doublet is the one AA3 assumes when it fixes the dark-matter mass at 573 GeV: gauge interactions
only (lambda_3 = lambda_4 = lambda_5 = 0; its mass then follows from freeze-out alone). Its own lambda_2 does not enter
beta_lambda_1 at one loop and is shown as a spread. With that doublet R has no free number left, and with m_h measured
it fixes the top pole mass:

    lambda_SM(M_I; m_h, M_t) + d(M_t) = 0,   d = the doublet's one-loop shift of lambda_1 between its mass and M_I,

lambda_SM at three loops with Part L's matching (the resistance sim's routines, imported unchanged). Errors: each
other measured input moved by its sigma (the gauge inputs move M_I too, through PS+15's two-loop unification), the
measured m_h by its error, and the resistance sim's theory errors on PS+15's Higgs mass carried to M_t through
dm_h/dM_t. Shown apart, because it is the largest and has its own script (task: shrink it): M_I's GUT-threshold spread
(the potential's spectrum, Part T15h, at 1/6, 1/2, 5/6).

Assumed, and stated: the gauge-only doublet (AA3's), and R itself. The measured M_t (172.57 +- 0.29, direct
measurements) is the comparison, never an input to the solve; its interpretation as a pole mass is the open question
theory/resistance_mt_interpretation.py addresses.
"""
import math
import os
import re
import sys
import time

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "resistance"))
import resistance_principle as R  # noqa: E402

L2_SPREAD = (1 / 16, 1 / 8, 1 / 4)    # the doublet's own quartic: R2's smallest grid values (1 runs into a pole before M_I)


def unified_refs():
    with open(os.path.join(ROOT, "results", "unified", "so10_ps15.txt"), encoding="utf-8") as fh:
        flat = re.sub(r"\s+", " ", fh.read())
    q = re.search(r"M_I: ([0-9.e+]+), ([0-9.e+]+), ([0-9.e+]+) GeV \(threshold-free", flat)
    return tuple(float(q.group(k)) for k in (1, 2, 3))


def resistance_refs():
    with open(os.path.join(ROOT, "results", "resistance", "resistance_principle.txt"), encoding="utf-8") as fh:
        text = fh.read()
    th = re.search(r"SO\(10\) via PS\+15: running ([-+0-9.]+), matching ([-+0-9.]+), QCD ([-+0-9.]+)", text)
    mt = re.search(r"SO\(10\) via PS\+15: M_W [-+0-9.]+, M_t ([-+0-9.]+),", text)
    return {"th": {k: float(th.group(i + 1)) for i, k in enumerate(("running", "matching", "QCD"))},
            "dmh_Mt_sigma": float(mt.group(1))}


class Solver:
    def __init__(self):
        self.crit = R.sm_criticality(R.planck_units()["E_P_GeV"])
        self.steps = int(R.num("crit_steps_per_efold"))
        omega = R._comparison("Omega_c_h2")[0]
        q_ = 2 * R._state_average(R.inert_quartic_table(0.0, 0.0, 0.0), range(4)) / (32 * math.pi)
        self.m_phi = R.dm_relic_mass(R.PS15_DM, omega, q_)["M_GeV"]
        self.chain = R.so10_chains()["PS+15"]

    def m_i(self, shifted=None):
        return R.solve_chain(self.chain, R._float_inputs(shifted), 2)["M_I"]

    def f(self, mt, mh, m_i, l2, shifted=None):
        """lambda_1(M_I) = lambda_SM(M_I) (three loops) + the doublet's shift; and whether the potential stays bounded."""
        ov = dict(shifted or {})
        ov["M_t"] = mt
        big_mt, _, full = R.anchored_state(ov, mh, self.crit["smdr"])
        path = R._sm_lambda_path(full, big_mt, m_i, self.steps)
        st_m = R.run_sm(full, big_mt, self.m_phi, 3, self.steps)
        st = list(st_m[:4]) + [st_m[6], l2, 0.0, 0.0, 0.0]
        t0, t1 = math.log(self.m_phi), math.log(m_i)
        with_d, _ = R.inert_integrate(st, t0, t1, True)
        without, _ = R.inert_integrate(st, t0, t1, False)
        d = with_d[4] - without[4]
        lam1 = path(t1) + d
        # bounded below on the way, up to one RK step below M_I (at M_I itself R puts lambda_1 at zero)
        ok = R.inert_pair(st, t0, t1 - 1 / R.num("resistance_inert_steps"), path)[2]
        return lam1, d, ok

    def solve(self, mh, m_i, l2, shifted=None, guess=(172.5, 172.9)):
        """Secant in M_t for lambda_1(M_I) = 0."""
        a, b = guess
        fa, fb = self.f(a, mh, m_i, l2, shifted)[0], self.f(b, mh, m_i, l2, shifted)[0]
        for _ in range(int(R.num("crit_iterations")) + 20):
            c = b - fb * (b - a) / (fb - fa)
            if abs(c - b) < 1e-5:
                b = c
                break
            a, fa, b, fb = b, fb, c, self.f(c, mh, m_i, l2, shifted)[0]
        _, d, ok = self.f(b, mh, m_i, l2, shifted)
        return b, d, ok


def main():
    t0 = time.perf_counter()
    s = Solver()
    mh, mh_err, _ = R._comparison("m_h")
    mt_meas, mt_sig = R.inp("M_t"), R.sig("M_t")
    m_i0 = s.m_i()
    l2c = L2_SPREAD[0]
    mt0, d0, ok0 = s.solve(mh, m_i0, l2c)
    out = {"m_h": mh, "m_h_err": mh_err, "M_t_meas": mt_meas, "M_t_sig": mt_sig, "M_I": m_i0, "m_phi": s.m_phi,
           "M_t": mt0, "d": d0, "ok": ok0}
    d_in = {}
    for nm in ("alpha_s_MZ", "M_W", "alpha_em_inv_MZ", "s2_hat_Z"):
        sh = {nm: R.inp(nm) + R.sig(nm)}
        m_i = s.m_i(sh) if nm in R.RES_GAUGE_INPUTS else m_i0
        d_in[nm] = s.solve(mh, m_i, l2c, sh)[0] - mt0
    d_in["m_h (measured)"] = s.solve(mh + mh_err, m_i0, l2c)[0] - mt0
    out["d_in"] = d_in
    rr = resistance_refs()
    slope = rr["dmh_Mt_sigma"] / mt_sig                         # dm_h/dM_t at R (GeV per GeV)
    out["slope"] = slope
    out["th"] = {k: -v / slope for k, v in rr["th"].items()}    # a higher m_h from R needs a lower M_t
    out["s_in"] = math.sqrt(sum(v ** 2 for v in d_in.values()))
    out["s_th"] = math.sqrt(sum(v ** 2 for v in out["th"].values()))
    out["l2"] = [(l2, *s.solve(mh, m_i0, l2)) for l2 in L2_SPREAD]
    out["M_I_q"] = [(m_i, *s.solve(mh, m_i, l2c)) for m_i in unified_refs()]
    out["elapsed"] = time.perf_counter() - t0
    return out


def report(o):
    w = ["=" * 78, "THE TOP POLE MASS FROM R AT PS+15's M_I (gauge-only dark-matter doublet)", "=" * 78]
    w.append(f"  M_I = {o['M_I']:.3e} GeV (PS+15, two loops); the doublet at {o['m_phi']:.0f} GeV (freeze-out, gauge only),")
    w.append(f"  lambda_2 = {L2_SPREAD[0]:g}; measured m_h = {o['m_h']:.2f} +/- {o['m_h_err']:.2f} GeV.")
    w.append(f"  R: lambda_SM(M_I) + d = 0 at M_t = {o['M_t']:.3f} GeV (the doublet's shift d = {o['d']:+.5f}; potential bounded"
             f" to M_I: {'yes' if o['ok'] else 'NO'}).")
    w.append("  Input errors on M_t (GeV): " + ", ".join(f"{k} {v:+.3f}" for k, v in o["d_in"].items())
             + f"; together {o['s_in']:.3f}")
    w.append(f"  Theory errors (the resistance sim's on PS+15's m_h, over dm_h/dM_t = {o['slope']:.2f}): "
             + ", ".join(f"{k} {v:+.3f}" for k, v in o["th"].items()) + f"; together {o['s_th']:.3f}")
    w.append(f"  LEDGER: M_t = {o['M_t']:.2f} +/- {o['s_in']:.2f} (inputs) +/- {o['s_th']:.2f} (theory) GeV")
    tot = math.hypot(o["s_in"], o["s_th"])
    pull = (o["M_t_meas"] - o["M_t"]) / math.hypot(tot, o["M_t_sig"])
    w.append(f"  Measured (direct, generator mass): {o['M_t_meas']:.2f} +/- {o['M_t_sig']:.2f} GeV: {pull:+.2f} sigma from R's"
             f" value (all errors in quadrature).")
    w.append("  The doublet's own lambda_2 (not in beta_lambda_1 at one loop; it acts through lambda_3's running):")
    for l2, mt, d, ok in o["l2"]:
        w.append(f"      lambda_2 = {l2:<6g} M_t = {mt:.3f} GeV (d = {d:+.5f}, bounded: {'yes' if ok else 'no'})")
    w.append("  M_I's GUT-threshold spread (the potential's spectrum, Part T15h, at 1/6, 1/2, 5/6):")
    for m_i, mt, d, ok in o["M_I_q"]:
        w.append(f"      M_I = {m_i:.2e} GeV: M_t = {mt:.3f} GeV (d = {d:+.5f})")
    spread = [mt for _, mt, _, _ in o["M_I_q"]]
    w.append(f"  So the thresholds move R's M_t over {min(spread):.2f}-{max(spread):.2f} GeV, against {tot:.2f} from the inputs"
             " and theory: the heavy spectrum, not the low-energy inputs, limits this prediction.")
    l2s = [mt for _, mt, _, _ in o["l2"]]
    checks = [("the solve lands where lambda_1(M_I) = 0 with the potential bounded to M_I", o["ok"]),
              ("the doublet raises lambda_1(M_I) (so R's M_t lies above the doublet-free edge)", o["d"] > 0),
              ("lambda_2 moves M_t by less than the input error", max(l2s) - min(l2s) < o["s_in"]),
              ("M_t falls as M_I rises (lambda_SM(M_I) falls with M_I below its minimum)",
               all(a[1] >= b[1] for a, b in zip(o["M_I_q"], o["M_I_q"][1:])))]
    w.append("")
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    return "\n".join(w)


if __name__ == "__main__":
    o = main()
    print(report(o))
    print(f"Elapsed: {o['elapsed']:.1f} s")
