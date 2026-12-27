"""The weak mixing angle from R at PS+15's M_I: lambda_SM(M_I) = 0 solved for sin^2 theta_W(M_Z) at the measured Higgs
mass.

PS+15 trades its three gauge couplings for M_I, M_GUT and alpha_GUT (the README's ledger), so on its own it predicts no
low-energy gauge coupling. R (the edge rule, lambda_SM(M_I) = 0) is one condition more. The sims spend it on m_h
(125.15 +/- 2.64 GeV, the final sim's F1). Read the other way, with m_h measured, it fixes one gauge input. This script
takes that input to be s2 = sin^2 theta_W(M_Z) (MS-bar), keeps alpha_em(M_Z) and alpha_s(M_Z) at their measured values,
and solves

    m_R(s2) = m_h (measured),   m_R(s2) = the Higgs mass with lambda_SM(M_I(s2)) = 0,

where s2 moves M_I (PS+15's two-loop unification, solve_chain) and the electroweak couplings in lambda's running (Part
L's matching, three-loop running, SMDR-anchored: the resistance sim's R1 routine, imported unchanged). It is the same
constraint as the Higgs prediction, not a second one: the answer is how sharply R plus unification fixes sin^2 theta_W.

Errors: every term of F1's budget recomputed at the solved s2, in GeV on m_R, and carried to s2 through dm_R/ds2:
  the other inputs (M_t, alpha_s, M_W, alpha_em; the gauge ones move M_I too), each by its sigma;
  the theory errors (R1's: running one loop lower, matching unanchored, QCD one loop lower);
  the threshold's position (M_I moved by the ratio of the potential's 1/6 and 5/6 quantiles, Part T15h, to the
    threshold-free M_I: the larger distance; F1 reads it through T15g's bound, this script through R itself);
  the order of the chain's solve (one-loop M_I against two-loop);
  the matching at M_I (lambda_SM(M_I) = +-1/(16 pi^2), half the difference);
  the measured m_h's error.
s2's own measured error is left out (it is the unknown). The band is also solved directly (m_R(s2) = m_h -+ sigma) to
show the linear carry is good. The measured s2 (0.23129 +/- 0.00004, PDG 2024 global fit) is the comparison only.

Prior knowledge, stated: the resistance sim's expected output already prints the shift of R1's m_h for s2 + 1 sigma
(-0.01 GeV, rounded), which puts the answer near 0.2311 with an error near 0.01 before this script runs.
"""
import argparse
import math
import os
import re
import sys
import time

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "resistance"))
import resistance_principle as R  # noqa: E402

NUMERICS = {"s2_scan_step": 0.0025,         # the root search: outward from the measured s2 until m_R - target changes
            "s2_scan_max": 20,               # sign, stopping where the chain is no longer consistent (M_Z < M_I < M_GUT)
            "s2_tol": 1e-7,                  # root tolerance in s2 (relative)
            "slope_step": 2e-4,              # central difference for dm_R/ds2
            "linear_tol": 0.15}              # check (c): the direct band against the linear carry (relative)
COMPARISONS = {"s2_hat_Z": "the INPUTS value (PDG 2024 global fit), judged against, never solved with"}
TARGET_SIGMA = 3                             # the reading: consistent within 3 sigma (the sims' survival_sigma)


def unified_refs():
    """M_I's quantiles over the potential's GUT spectrum (1/6, 1/2, 5/6; Part T15h), from the unified sim's output."""
    with open(os.path.join(ROOT, "results", "unified", "so10_ps15.txt"), encoding="utf-8") as fh:
        flat = re.sub(r"\s+", " ", fh.read())
    q = re.search(r"M_I: ([0-9.e+]+), ([0-9.e+]+), ([0-9.e+]+) GeV \(threshold-free", flat)
    return tuple(float(q.group(k)) for k in (1, 2, 3))


def r1_refs():
    """R1's PS+15 row in the resistance sim's expected output: m_h, its s2 shift, and the input / theory sigmas."""
    with open(os.path.join(ROOT, "results", "resistance", "resistance_principle.txt"), encoding="utf-8") as fh:
        text = fh.read()
    row = re.search(r"SO\(10\) via PS\+15 +M_I +([0-9.e+]+) +([0-9.]+) +([0-9.]+) +([0-9.]+)", text)
    s2 = re.search(r"SO\(10\) via PS\+15: M_W [-+0-9.]+, M_t [-+0-9.]+, alpha_em_inv_MZ [-+0-9.]+, alpha_s_MZ [-+0-9.]+,"
                   r" s2_hat_Z ([-+0-9.]+)", text)
    return {"M_I": float(row.group(1)), "m_h": float(row.group(2)), "s_in": float(row.group(3)),
            "s_th": float(row.group(4)), "d_s2": float(s2.group(1))}


def f1_ref():
    with open(os.path.join(ROOT, "results", "final", "stur_final.txt"), encoding="utf-8") as fh:
        flat = re.sub(r"\s+", " ", fh.read())
    return float(re.search(r"full error budget \(F1\): [0-9.]+ \+/- ([0-9.]+) GeV", flat).group(1))


class Edge:
    def __init__(self):
        self.crit = R.sm_criticality(R.planck_units()["E_P_GeV"])
        self.chain = R.so10_chains()["PS+15"]
        self.start = self.crit["central"]["m_h"]
        self.delta = 1 / (16 * math.pi ** 2)

    def m_i(self, s2, ov=None, loops=2):
        o_ = dict(ov or {})
        o_["s2_hat_Z"] = s2
        sol = R.solve_chain(self.chain, R._float_inputs(o_), loops)
        return sol["M_I"], sol["consistent"]

    def m_r(self, s2, ov=None, m_i=None, loops=3, matching=3, qcd=4, anchored=True, target=0.0):
        """The Higgs mass with lambda_SM(M_I) = target (R: target 0), at s2 and the other overrides."""
        o_ = dict(ov or {})
        o_["s2_hat_Z"] = s2
        if m_i is None:
            m_i = self.m_i(s2, ov)[0]
        if target == 0.0:
            return R.predict_higgs_mass_nnlo(o_, m_i, loops, self.start, matching, qcd,
                                             anchor=self.crit["smdr"] if anchored else None)["m_h"]
        mh = R._comparison("m_h")[0]
        return R._bracketed_root(lambda m_: R.lambda_at_scale(self.crit, m_, m_i, o_) - target, mh * 0.9, mh * 1.1,
                                 R.num("crit_tol"), int(R.num("crit_iterations")))

    def solve(self, mh, **kw):
        """s2 with m_R(s2) = mh: scan outward from the measured s2 in both directions for a sign change, only over
        s2 where the chain is consistent; None if the root lies beyond the consistent range (an open band end)."""
        s0, h = R.inp("s2_hat_Z"), NUMERICS["s2_scan_step"]
        f0 = self.m_r(s0, **kw) - mh
        alive = {-1: True, 1: True}                  # a direction stops at its first inconsistent chain
        for k in range(1, int(NUMERICS["s2_scan_max"]) + 1):
            for sg in (-1, 1):
                a, b = s0 + sg * (k - 1) * h, s0 + sg * k * h
                if not alive[sg] or not self.m_i(b)[1]:
                    alive[sg] = False
                    continue
                fa = f0 if k == 1 else self.m_r(a, **kw) - mh
                fb = self.m_r(b, **kw) - mh
                if (fa > 0) != (fb > 0):
                    return R._bracketed_root(lambda s_: self.m_r(s_, **kw) - mh, min(a, b), max(a, b),
                                             NUMERICS["s2_tol"], 200)
        return None


def budget(e, s2):
    """F1's terms at s2, in GeV on m_R (signed where a direction exists)."""
    c_ = e.m_r(s2)
    m_i0, _ = e.m_i(s2)
    d_in = {}
    for nm in ("M_t", "alpha_s_MZ", "M_W", "alpha_em_inv_MZ"):
        ov = {nm: R.inp(nm) + R.sig(nm)}
        m_i = e.m_i(s2, ov)[0] if nm in R.RES_GAUGE_INPUTS else m_i0
        d_in[nm] = e.m_r(s2, ov, m_i) - c_
    th = {"running": c_ - e.m_r(s2, m_i=m_i0, loops=2), "matching": c_ - e.m_r(s2, m_i=m_i0, anchored=False),
          "QCD": c_ - e.m_r(s2, m_i=m_i0, qcd=3)}
    q = unified_refs()
    free = e.m_i(R.inp("s2_hat_Z"))[0]               # the threshold-free M_I the quantiles are read against (F1's way)
    ends = [e.m_r(s2, m_i=m_i0 * q_ / free) for q_ in (q[0], q[2])]
    m_i1, _ = e.m_i(s2, loops=1)
    gut = {"position": max(abs(x_ - c_) for x_ in ends), "order": c_ - e.m_r(s2, m_i=m_i1),
           "match": (e.m_r(s2, m_i=m_i0, target=e.delta) - e.m_r(s2, m_i=m_i0, target=-e.delta)) / 2}
    mh_err = R._comparison("m_h")[1]
    tot = math.sqrt(sum(v ** 2 for v in list(d_in.values()) + list(th.values()) + list(gut.values())) + mh_err ** 2)
    return {"m_R": c_, "M_I": m_i0, "d_in": d_in, "th": th, "gut": gut, "ends": ends, "mh_err": mh_err, "total": tot}


def main(smoke=False):
    t0 = time.perf_counter()
    e = Edge()
    mh = R._comparison("m_h")[0]
    s2_meas, s2_sig = R.inp("s2_hat_Z"), R.sig("s2_hat_Z")
    out = {"m_h": mh, "s2_meas": s2_meas, "s2_sig": s2_sig}
    # check (a)/(b) at the measured s2: R1's m_h and its s2 shift
    out["m_R_meas"] = e.m_r(s2_meas)
    out["d_s2_1sig"] = e.m_r(s2_meas + s2_sig) - out["m_R_meas"]
    out["M_I_meas"] = e.m_i(s2_meas)[0]
    s2c = e.solve(mh)
    out["s2"] = s2c
    h = NUMERICS["slope_step"]
    out["slope"] = (e.m_r(s2c + h) - e.m_r(s2c - h)) / (2 * h)
    b = budget(e, s2c)
    out["budget"] = b
    out["budget_meas"] = budget(e, s2_meas)["total"] if not smoke else math.nan
    out["sigma_lin"] = b["total"] / abs(out["slope"])
    out["band"] = [e.solve(mh + k * b["total"]) for k in (-1, 1)]
    out["consistent_band"] = all(e.m_i(s_)[1] for s_ in [s2c] + out["band"] if s_ is not None)
    out["elapsed"] = time.perf_counter() - t0
    return out


def report(o):
    rr = r1_refs()
    b = o["budget"]
    w = ["=" * 78, "THE WEAK MIXING ANGLE FROM R AT PS+15's M_I (lambda_SM(M_I) = 0 at the measured m_h)", "=" * 78]
    w.append(f"  At the measured s2 = {o['s2_meas']:.5f}: M_I = {o['M_I_meas']:.3e} GeV, R gives m_h = {o['m_R_meas']:.3f} GeV"
             f" (the resistance sim's R1: {rr['m_h']:.2f}); s2 + 1 sigma moves it by {o['d_s2_1sig']:+.4f} GeV (R1: "
             f"{rr['d_s2']:+.2f}).")
    w.append(f"  Solved: m_R(s2) = {o['m_h']:.2f} GeV at s2 = {o['s2']:.5f} (M_I = {b['M_I']:.3e} GeV); "
             f"dm_R/ds2 = {o['slope']:.1f} GeV.")
    w.append("  F1's terms at the solved s2 (GeV on m_R):")
    w.append("    inputs: " + ", ".join(f"{k} {v:+.3f}" for k, v in b["d_in"].items()))
    w.append("    theory: " + ", ".join(f"{k} {v:+.3f}" for k, v in b["th"].items()))
    w.append(f"    GUT: position {b['gut']['position']:.3f} (M_I at the 1/6, 5/6 quantiles: m_R = {b['ends'][0]:.2f},"
             f" {b['ends'][1]:.2f}), order {b['gut']['order']:+.3f}, matching at M_I {b['gut']['match']:.3f}")
    w.append(f"    measured m_h {b['mh_err']:.3f}; together {b['total']:.3f} GeV (F1 at the measured s2: "
             f"{o['budget_meas']:.3f}; the final sim's F1: {f1_ref():.2f})")
    sig = o["sigma_lin"]
    bd = ["open (m_R does not reach it before the chain turns inconsistent)" if s_ is None else f"{s_:.5f}" for s_ in o["band"]]
    w.append(f"  RESULT: sin^2 theta_W(M_Z) = {o['s2']:.5f} +/- {sig:.5f} (linear carry); direct band, m_R = m_h - sigma"
             f" at {bd[0]}, m_h + sigma at {bd[1]}.")
    pull = (o["s2_meas"] - o["s2"]) / math.hypot(sig, o["s2_sig"])
    ratio = sig / o["s2_sig"]
    w.append(f"  Measured {o['s2_meas']:.5f} +/- {o['s2_sig']:.5f}: {pull:+.2f} sigma; R's error is {ratio:.0f} times the"
             " measured one.")
    word = "CONSISTENT" if abs(pull) < TARGET_SIGMA else "INCONSISTENT"
    sharp = "SHARPER than the measurement" if ratio < 1 else "NOT SHARPER than the measurement"
    w.append(f"  READING: {word} (|pull| < {TARGET_SIGMA}), {sharp}.")
    closed = None not in o["band"]
    half = abs(o["band"][1] - o["band"][0]) / 2 if closed else math.nan
    checks = [("(a) at the measured s2, R reproduces R1's PS+15 m_h (to its printed 0.01 GeV)",
               abs(o["m_R_meas"] - rr["m_h"]) <= 0.005 + 1e-9),
              ("(b) s2 + 1 sigma moves m_R as R1 prints (to 0.005 GeV)", abs(o["d_s2_1sig"] - rr["d_s2"]) <= 0.005 + 1e-9),
              ("(c) the direct band closes and its half-width matches the linear carry (within linear_tol)",
               closed and abs(half / sig - 1) < NUMERICS["linear_tol"]),
              ("(d) the chain solves consistently at the solved s2 and at both band ends", o["consistent_band"]),
              ("(e) the recomputed budget at the measured s2 matches F1's total (to 0.1 GeV)",
               abs(o["budget_meas"] - f1_ref()) < 0.1)]
    w.append("")
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    return "\n".join(w)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="skip the second budget (a quick look; not a result)")
    a = ap.parse_args()
    o = main(a.smoke)
    print(report(o))
    print(f"Elapsed: {o['elapsed']:.1f} s")
