"""The pure-scalar (lambda^3) two-loop terms of PS+15's whole GUT-scalar potential, and where they move its strong scale.

theory/so10_full_beta2.py runs the 29 quartics of the 210 + 126 + 10 potential at two loops with the gauge and
gauge-scalar terms (general_rge.Q2's terms 1-15); its pure-scalar terms 16-18, lambda^3, were left out because they
need lambda_abcd with three free indices, 482^3 numbers per contraction. Here they are computed, not estimated by size.

The terms. For V = lambda z^4 / 24 at a field point z, with v = grad V and H the Hessian (Q2[15:18] = 1/3, -6, 0):
    t16 = lambda_aefg lambda_efgh lambda_hbcd z^a z^b z^c z^d = 6 sum_efg lambda(z, e, f, g) lambda(v, e, f, g),
    t17 = lambda_abef lambda_eghc lambda_fghd z^a z^b z^c z^d = 2 sum_gh u_gh^T H u_gh,  u_gh = lambda(z, e_g, e_h, .),
    (16 pi^2)^2 beta_V^(lambda^3)(z) = (t16 / 3 - 6 t17) / 24.
Exact sums cost about 1400 Hessians of the 482-field potential per point (about 40 hours here). Each index sum is
instead an average over independent random sign vectors xi, eta (E[xi_g xi_g'] = delta_gg'), which is exact in the
mean (Hutchinson's trace estimator): t16 = 6 E[u . w], t17 = 2 E[u^T H u], u = lambda(z, xi, eta, .),
w = lambda(v, xi, eta, .). lambda(a, b, c, .) is exact from four gradients (grad V is cubic: polarization),
lambda(a, b, c, .) = [G(a+b+c) - G(a+b-c) - G(a-b+c) + G(a-b-c)] / 4, and u^T H u is V's second derivative along u.
The statistical error is computed from the samples and carried through.

Steps, nothing tuned or fitted:
  1. the estimator against two_loop_contracted.lam3's full tensors on its SU(2) check model;
  2. the two-loop trajectory from c = 0 at M_GUT (ps15_strong_scale's Run: one-loop with Yukawas, two-loop gauge and
     gauge-scalar terms), which is the sector's own (the pole is gauge-driven), and its c at max |c| = REF_LEVELS;
  3. at each such c, the lambda^3 beta on N_POINTS random field points, projected on the 29 invariants (weighted least
     squares with the samples' errors; the fit's chi^2 tests that it lies in their span, as it must);
  4. the trajectory again with the lambda^3 term, cubic in c, taken along the reference direction:
     beta^(3)(c) = s^3 T(c_ref), s = c . c_ref / c_ref . c_ref (exact on the ray; the direction's drift between the two
     reference levels is reported), and with T moved by its statistical error.
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, HERE)
import ps15_strong_scale as SS  # noqa: E402
import two_loop_contracted as TL  # noqa: E402

F, T, B2, P, U, FP = SS.F, SS.T, SS.B2, SS.P, SS.U, SS.FP

SEED = 20261212
REF_LEVELS = (0.1, 0.3, 1.0)  # max |c| at which the lambda^3 beta is computed along the two-loop trajectory
MAP_LEVELS = (0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 4 * math.pi)   # levels whose scales map max |c| to mu
OUT = os.path.join(ROOT, "results", "theory", "ps15_lambda3.json")
N_POINTS = 40                 # field points per projection (29 invariants + 11 for the chi^2)
N_SAMPLES = 16                # sign-vector pairs per field point
BATCH = 2                     # samples per compiled batch (memory: about 1.5 GB per sample)
CHECK_SAMPLES = 200000        # samples per point on the SU(2) check model
N_ERR = 40                    # draws of T from its covariance for the error on the strong scale


def estimator(vfun):
    """(grad, batched sampler): the sampler gives (t16, t17) per sign-vector pair at z, v = grad V(z)."""
    import jax
    import jax.numpy as jnp
    g = jax.grad(vfun)

    def lamvec(a, b, c):
        return (g(a + b + c) - g(a + b - c) - g(a - b + c) + g(a - b - c)) / 4

    def sample(z, v, xi, eta):
        u = lamvec(z, xi, eta)
        w = lamvec(v, xi, eta)
        q = jax.jvp(lambda s: jax.jvp(vfun, (s,), (u,))[1], (z,), (u,))[1]
        return jnp.array([6 * u @ w, 2 * q])
    return jax.jit(g), jax.jit(jax.vmap(sample, in_axes=(None, None, 0, 0)))


def lam3_value(grad, smp, z, n_samples, rng, batch=BATCH):
    """(16 pi^2)^2 beta^(lambda^3)_V(z): mean and its standard error over sign-vector pairs."""
    import jax.numpy as jnp
    q = TL.Q2
    zj = jnp.asarray(z)
    v = grad(zj)
    vals = []
    for i in range(0, n_samples, batch):
        k = min(batch, n_samples - i)
        xi = jnp.asarray(rng.choice([-1.0, 1.0], size=(k, len(z))))
        eta = jnp.asarray(rng.choice([-1.0, 1.0], size=(k, len(z))))
        s = np.asarray(smp(zj, v, xi, eta))
        vals.append((q[15] * s[:, 0] + q[16] * s[:, 1]) / 24)
    vals = np.concatenate(vals)
    return float(vals.mean()), float(vals.std(ddof=1) / math.sqrt(len(vals)))


def check_model(seed=5, n_pts=3):
    """The estimator against the full-tensor lambda^3 on two_loop_contracted's SU(2) model: deviations in sigmas."""
    import jax
    import jax.numpy as jnp
    jax.config.update("jax_enable_x64", True)
    rng = np.random.default_rng(seed)
    n = 7
    c = rng.uniform(-1, 1, 3)

    def vfun(x):
        phi2 = jnp.sum(x[:3] ** 2)
        hh = jnp.sum(x[3:] ** 2) / 2
        return c[0] * phi2 ** 2 + c[1] * hh ** 2 + c[2] * phi2 * hh
    lam = np.asarray(jax.hessian(jax.hessian(vfun))(jnp.ones(n)))
    grad, smp = estimator(vfun)
    out = []
    for _ in range(n_pts):
        z = rng.normal(size=n)
        exact = TL.lam3(lam, z)
        m, e = lam3_value(grad, smp, z, CHECK_SAMPLES, rng, batch=CHECK_SAMPLES)
        out.append({"exact": exact, "mc": m, "err": e, "pull": (m - exact) / e})
    return out


def project(invs, c_ref, rng, log=None):
    """T(c_ref): the lambda^3 beta of V = sum c_k V_k in the invariants' coefficients, its covariance and chi^2."""
    import jax
    import jax.numpy as jnp
    jax.config.update("jax_enable_x64", True)
    cj = jnp.asarray(c_ref)

    def vfun(z):
        return sum(cj[k] * invs[k].fun(z) for k in range(len(invs)))
    grad, smp = estimator(vfun)
    pts = FP.random_points(N_POINTS, SEED)
    a = np.array([[float(inv.fun(jnp.asarray(z))) for inv in invs] for z in pts])
    y, e = np.zeros(N_POINTS), np.zeros(N_POINTS)
    t0 = time.perf_counter()
    for i, z in enumerate(pts):
        y[i], e[i] = lam3_value(grad, smp, z, N_SAMPLES, rng)
        if log:
            print(f"  point {i + 1}/{N_POINTS}: {y[i]:.4e} +- {e[i]:.1e}  ({time.perf_counter() - t0:.0f} s)", file=log, flush=True)
    aw = a / e[:, None]
    coef, *_ = np.linalg.lstsq(aw, y / e, rcond=None)
    fisher = aw.T @ aw
    cov = np.linalg.inv(fisher)
    cov = (cov + cov.T) / 2
    chi2 = float(np.sum((aw @ coef - y / e) ** 2))
    return {"T": coef, "cov": cov, "chi2": chi2, "dof": N_POINTS - len(invs), "rel_err_pts": float(np.median(np.abs(e / y))),
            "signif": float(coef @ fisher @ coef), "y": y, "e": e, "a": a}


def main():
    t_start = time.perf_counter()
    chk = check_model()
    with open(F.COEF, encoding="utf-8") as fh:
        one = json.load(fh)
    with open(SS.BETA2, encoding="utf-8") as fh:
        two = json.load(fh)
    fields = FP.Fields()
    invs = [FP.from_record(fields, r) for r in one["invariants"]]
    assert [inv.label() for inv in invs] == two["labels"], "the two-loop betas belong to another invariant set"
    n = len(invs)
    run = SS.Run(one, two, invs, fields)
    _, base, _, _ = P.gut_base()
    g0 = math.sqrt(4 * math.pi * base["alpha_GUT"])
    m_gut = base["M_GUT"]
    m_p = U.planck_units()["E_P_GeV"]
    t0, t_p = math.log(m_gut), math.log(m_p)
    t1 = t_p + SS.OVER
    steps = int(U.NUMERICS["rg_steps_per_efold"])
    b1 = float(P.gauge_b())
    fermions = [(B2.INDEX["16"], B2.casimir("16"))] * B2.N_FAMILIES
    b2 = TL.gauge_b2(B2.C2G, fermions, B2.scalar_list())
    g2 = T.coupling(g0, t0, t1, b1, b2)
    yk = (F.Y10_GUT, F.F_GUT)
    zero = np.zeros((1, n))
    base_cross, snaps = run(zero, g2, t0, t1, steps, yk, record=MAP_LEVELS)
    rng = np.random.default_rng(SEED)
    refs = []
    for lev in REF_LEVELS:
        c_ref, dt = snaps[lev]
        pr = project(invs, c_ref, rng, log=sys.stderr)
        # the two-loop gauge-scalar terms at the same c, for scale
        gg = g2(t0 + dt)
        quad = c_ref[run.ii] * c_ref[run.jj]
        k2, l2, p2 = run.two
        two_here = gg ** 3 * k2 + gg ** 2 * l2 @ c_ref + gg * p2 @ quad
        one_here = run.p @ quad + run.lin * gg * c_ref + run.k4 * gg * gg
        c16 = 16 * math.pi ** 2
        # the ratio of lambda^3 to the whole one-loop beta as functions on the field points (no projection: the
        # coefficient norm |T| is inflated by the projection's noise along nearly degenerate invariant directions)
        one_pts = pr["a"] @ (one_here * c16)
        rho = float(np.sqrt(np.mean(pr["y"] ** 2) / np.mean(one_pts ** 2)))
        rho_err = float(rho * np.sqrt(np.sum((pr["y"] * pr["e"]) ** 2)) / np.sum(pr["y"] ** 2))
        refs.append(dict(pr, level=lev, c=c_ref, dt=dt, two_norm=float(np.linalg.norm(two_here)),
                         one_norm=float(np.linalg.norm(one_here)) * c16, rho=rho, rho_err=rho_err,
                         T_norm=float(np.linalg.norm(pr["T"]))))
    cosang = [float(a["c"] @ b["c"] / (np.linalg.norm(a["c"]) * np.linalg.norm(b["c"]))) for a, b in zip(refs, refs[1:])]
    # where lambda^3 first equals the whole one-loop beta: rho(max |c|) log-log through the references, max |c| -> mu
    # through the trajectory's own levels (both interpolations, stated)
    lr = np.log([r["rho"] for r in refs])
    ll = np.log([r["level"] for r in refs])
    sl, ic = np.polyfit(ll, lr, 1)
    lev_eq = math.exp(-ic / sl)
    mp = sorted((lv, snaps[lv][1]) for lv in MAP_LEVELS if lv in snaps)
    dt_eq = float(np.interp(math.log(lev_eq), [math.log(a) for a, _ in mp], [b for _, b in mp], left=math.nan, right=math.nan))
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump({"levels": list(REF_LEVELS), "labels": two["labels"],
                   "refs": [{"level": r["level"], "c": r["c"].tolist(), "T": r["T"].tolist(), "cov": r["cov"].tolist(),
                             "y": r["y"].tolist(), "e": r["e"].tolist(), "rho": r["rho"]} for r in refs]}, fh, indent=1)

    def extra_of(tvec, c_ref):
        cc = float(c_ref @ c_ref)

        def extra(c):
            s = (c @ c_ref) / cc
            return (s ** 3)[:, None] * tvec[None, :]
        return extra
    def piecewise(tvecs):
        """Each reference's T along its own direction, used where max |c| is nearest its level (in ln)."""
        parts = [extra_of(tv, r["c"]) for tv, r in zip(tvecs, refs)]
        edges = np.log([r["level"] for r in refs])
        mids = (edges[1:] + edges[:-1]) / 2

        def extra(c):
            big = np.log(np.maximum(np.max(np.abs(c), axis=1), 1e-300))
            idx = np.searchsorted(mids, big)
            out = np.zeros_like(c)
            for j, f in enumerate(parts):
                m = idx == j
                if np.any(m):
                    out[m] = f(c[m])
            return out
        return extra
    erng = np.random.default_rng(SEED + 1)
    cr = run(zero, g2, t0, t1, steps, yk, extra=piecewise([r["T"] for r in refs]))[:, 0]
    draws = [erng.multivariate_normal(r["T"], r["cov"], size=N_ERR) for r in refs]
    spread = np.array([run(zero, g2, t0, t1, steps, yk, extra=piecewise([d[i] for d in draws]))[:, 0] for i in range(N_ERR)])
    with_l3 = [{"level": "nearest", "cross": cr, "lo": np.nanpercentile(spread, 16, axis=0), "hi": np.nanpercentile(spread, 84, axis=0)}]
    for r in refs:
        with_l3.append({"level": r["level"], "cross": run(zero, g2, t0, t1, steps, yk, extra=extra_of(r["T"], r["c"]))[:, 0]})
    return {"check": chk, "refs": refs, "cos": cosang, "lev_eq": lev_eq, "dt_eq": dt_eq, "rho_slope": sl, "base": base_cross[:, 0], "with": with_l3, "t0": t0, "t_p": t_p,
            "m_gut": m_gut, "elapsed": time.perf_counter() - t_start}


def _gev(t0, dt):
    return f"{math.exp(t0 + dt):.2e}" if math.isfinite(dt) else "beyond"


def report(o):
    w = ["=" * 78, "THE LAMBDA^3 TERMS OF PS+15's GUT-SCALAR POTENTIAL AND ITS STRONG SCALE (two loops)", "=" * 78]
    w.append("  The estimator on the SU(2) check model (exact full-tensor lambda^3 against the sign-vector average):")
    for c in o["check"]:
        w.append(f"     exact {c['exact']:.6g}, estimated {c['mc']:.6g} +- {c['err']:.2g} ({c['pull']:+.2f} sigma)")
    w.append(f"  Along the two-loop trajectory from c = 0 at M_GUT = {o['m_gut']:.3g} GeV ({N_POINTS} field points x"
             f" {N_SAMPLES} sign-vector pairs per reference):")
    for r in o["refs"]:
        w.append(f"     max |c| = {r['level']}: at {_gev(o['t0'], r['dt'])} GeV; lambda^3 against the whole one-loop beta on the field"
                 f" points: {r['rho']:.3g} +- {r['rho_err']:.2g}; |T| = {r['T_norm']:.3g} ((16 pi^2)^2 beta), the two-loop gauge-scalar"
                 f" terms' {r['two_norm']:.3g}, 16 pi^2 x the one-loop terms' {r['one_norm']:.3g}; T against zero chi^2 {r['signif']:.0f}"
                 f" (29 dof); projection chi^2 {r['chi2']:.1f} for {r['dof']} dof; median point error {r['rel_err_pts']:.1%}")
    w.append("     the trajectory's direction between neighbouring references: cos = " + ", ".join(f"{x:.4f}" for x in o["cos"]))
    w.append(f"  lambda^3 equals the whole one-loop beta at max |c| = {o['lev_eq']:.3g} (log-log through the references, slope"
             f" {o['rho_slope']:.2f}), reached at {_gev(o['t0'], o['dt_eq'])} GeV: there the loop expansion stops converging.")
    w.append("  Where max |c| first passes 0.3, 1 and 4 pi (GeV):")
    w.append("     two loops without lambda^3:       " + ", ".join(_gev(o["t0"], x) for x in o["base"]))
    r0 = o["with"][0]
    w.append("     with lambda^3 (nearest reference): " + ", ".join(_gev(o["t0"], x) for x in r0["cross"])
             + "   [1 sigma of T: " + ", ".join(f"{_gev(o['t0'], a)}-{_gev(o['t0'], b)}" for a, b in zip(r0["lo"], r0["hi"])) + "]")
    for r in o["with"][1:]:
        w.append(f"     with lambda^3 (T at {r['level']} only):     " + ", ".join(_gev(o["t0"], x) for x in r["cross"]))
    w.append("")
    ref1 = o["with"][0]
    m1_base, m1_l3 = o["base"][1], ref1["cross"][1]
    checks = [
        ("the estimator reproduces the full-tensor lambda^3 on the SU(2) model (all within 4 sigma)",
         all(abs(c["pull"]) < 4 for c in o["check"])),
        ("the projected lambda^3 lies in the invariants' span (chi^2 / dof < 2 at each reference)",
         all(r["chi2"] / r["dof"] < 2 for r in o["refs"])),
        ("T differs from zero at each reference beyond its noise (chi^2 against zero > 3 x 29)",
         all(r["signif"] > 3 * 29 for r in o["refs"])),
        (f"|c| = 1 still falls below M_P with lambda^3 ({_gev(o['t0'], m1_l3)} GeV; without, {_gev(o['t0'], m1_base)})",
         math.isfinite(m1_l3) and o["t0"] + m1_l3 < o["t_p"]),
    ]
    for nm, ok in checks:
        w.append(f"  [{'PASS' if ok else 'FAIL'}] {nm}")
    w.append(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    w.append(f"Elapsed: {o['elapsed']:.1f} s")
    return "\n".join(w)


if __name__ == "__main__":
    print(report(main()))
