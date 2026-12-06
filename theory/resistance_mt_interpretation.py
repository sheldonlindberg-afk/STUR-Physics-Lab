"""R with the top mass's interpretation error: does any verdict of the resistance sim depend on what M_t means?

The measured M_t (INPUTS: 172.57 +- 0.29 GeV, direct measurements) is the mass parameter of the event generators the
experiments calibrate with, not by construction the pole mass the Higgs-mass calculation needs. How far the two may
differ is debated; estimates in the literature run from a few hundred MeV to about 1 GeV. This script does not pick
one: it reruns the whole resistance sim (resistance/resistance_principle.py, every threshold, Higgs mass and the
doublet's ceiling redone) with M_t's error widened in quadrature by each assumed interpretation error in DELTAS, and
prints every hypothesis's verdict side by side. Assumed, and stated: the DELTAS, and that the error is symmetric.
Nothing else changes; the central M_t stays the measured one.
"""
import math
import os
import sys
import time

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "resistance"))
import resistance_principle as R  # noqa: E402

DELTAS = (0.0, 0.5, 1.0)     # GeV: none (the sim as committed), a middling and a generous interpretation error


def one(delta, base_sigma):
    R.INPUTS["M_t"]["sigma"] = repr(math.hypot(base_sigma, delta))
    R._TRACE["set"] = {}
    res = R.run()
    h, d, sc = res["resistance_higgs"], res["resistance_doublet"], res["resistance_scan"]
    rows = {r["label"]: r for r in h["rows"]}
    return {"delta": delta, "sigma_Mt": math.hypot(base_sigma, delta), "rows": rows, "card": sc["card"],
            "survivors": sc["survivors"], "ceiling": d["ceiling"], "checks": all(ok for _, ok, _ in res["checks"]),
            "m_h": h["m_h"]}


def report(runs):
    w = ["=" * 78, "R WITH THE TOP MASS'S INTERPRETATION ERROR (resistance sim rerun per assumed error)", "=" * 78]
    mh = runs[0]["m_h"]
    w.append(f"  Measured m_h {mh:.2f} GeV. M_t error = 0.29 (measured) (+) the interpretation error, in quadrature.")
    w.append(f"  Pull in sigma (inputs only / with theory errors) and R's verdict at {R.num('survival_sigma'):.0f} sigma:")
    head = "  " + f"{'hypothesis':<26}" + "".join(f"  d = {r_['delta']:.1f} (sigma_Mt {r_['sigma_Mt']:.2f})".ljust(30)
                                                for r_ in runs)
    w.append(head)
    for lab in runs[0]["rows"]:
        line = f"  {lab:<26}"
        for r_ in runs:
            c = [c_ for c_ in r_["card"] if c_["label"] == lab][0]
            row = r_["rows"][lab]
            pull_th = (mh - r_["ceiling"]) / row["sig_th"] if lab == "SO(10) via PS+15" else row["pull_th"]
            verdict = {"pass with theory errors": "pass (theory)"}.get(c["R"], c["R"])
            line += f"  {c['pull']:+5.1f} / {pull_th:+5.1f} {verdict:<14}".ljust(30)
        w.append(line)
    w.append("  (PS+15's pull is the measured mass above its doublet ceiling, as in the sim's R4; 'pass (theory)': only"
             " with theory errors.)")
    w.append("  Error on each hypothesis's m_h from M_t alone (GeV):")
    for lab in runs[0]["rows"]:
        w.append(f"    {lab:<26}" + "".join(f"  {r_['rows'][lab]['d_in']['M_t']:+.2f}".ljust(12) for r_ in runs))
    w.append("  PS+15's doublet ceiling (GeV): " + ", ".join(f"{r_['ceiling']:.2f}" for r_ in runs))
    for r_ in runs:
        w.append(f"  d = {r_['delta']:.1f} GeV: survivors (R and every other condition): "
                 + (", ".join(r_["survivors"]) or "none") + f"; the sim's self-checks {'pass' if r_['checks'] else 'FAIL'}")
    changed = [lab for lab in runs[0]["rows"]
               if len({[c_ for c_ in r_["card"] if c_["label"] == lab][0]["R"] for r_ in runs}) > 1]
    w.append("  Verdicts that change with the interpretation error: " + (", ".join(changed) or "none") + ".")
    return "\n".join(w)


if __name__ == "__main__":
    t0 = time.perf_counter()
    base = float(R.INPUTS["M_t"]["sigma"])
    runs = [one(d_, base) for d_ in DELTAS]
    print(report(runs))
    print(f"Elapsed: {time.perf_counter() - t0:.1f} s")
