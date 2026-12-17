"""The sim's gauge running and PS+15's Majorana RGE, checked against PyR@TE 3 (registered before the full run).

QUESTION. Every chain's one- and two-loop gauge coefficients come from one routine of sims/so10_flavour.py, chain_b (the
Machacek-Vaughn formulas over the field content, with the script's own Dynkin indices and Casimirs). PS+15's Majorana
running, 16 pi^2 df/dt = 15 f f^dag f + 2 Tr(f f^dag) f - (45/4 g4^2 + 9/2 g_R^2) f, was derived in
theory/ps15_majorana.py from the general Yukawa formula. tools/review_*.py re-derive some of the sim's coefficients, but
with the repository's own group theory. Here an independent program, PyR@TE 3 (Sartore and Schienbein, arXiv:2007.12700;
its own group theory, PyLie), computes the same quantities from model files that this script writes from the sim's
field lists.

WHAT IS COMPARED.
  A. Gauge: for every chain of so10_chains() (PS, PS+D, LR, LR+D, PS+15) and for PS+15's SM stage with the inert doublet
     (sm_step), PyR@TE's two-loop gauge betas with no Yukawas; b1_i is the coefficient of g_i^3 at one loop and b2_ij that
     of g_i^3 g_j^2 at two loops (PyR@TE's kappa = 1/(16 pi^2)^n, the sim's convention). Exact rationals. Fields: Weyl
     fermions with Gen = copies, every scalar complex (chain_b's weight 1/3); a U(1) charge r with the sim's
     normalization N is given as r sqrt(N).
  B. Majorana: PyR@TE's one-loop beta of the symmetric Yukawa f psi^c psi^c Delta in PS+15 (psi^c = (4bar,1,2), three
     generations; Delta = the 126's (10bar,1,3) in PyR@TE's labelling, whichever gives the invariant) and, as the anchor,
     in the LR chain (psi^c = (1,1,2), B - L = 1, Delta_R = (1,1,3)). Read off: the gauge terms, and the coefficients
     a f f^* f and b Tr(f^* f) f. Only a/b and the gauge terms are free of the Yukawa's normalization; the sim's f is
     fixed by M_N = 2 f v_R, so its trace coefficient is the LR one (2), and the sim's 15 f^3 + 2 Tr reads a/b = 15/2.

SELF-CHECKS (registered).
  (a) b1 equals chain_b's exactly for all six field lists;
  (b) b2 equals chain_b's exactly for all six;
  (c) PS+15's Majorana gauge terms are exactly -45/4 g4^2 and -9/2 g_R^2;
  (d) PS+15's a/b = 15/2 exactly;
  (e) the LR anchor's a/b = 3 exactly (the sim's 6 f f^dag f + 2 Tr(f f^dag) f, its part 5c);
  (f) the one-loop PS+15 b1 of the smoke run before registration, (-7/3, 2, 26/3), is reproduced by the two-loop run.
Reported, not checked: PyR@TE's normalization of each f relative to the sim's (its trace coefficient over 2).

DISCLOSED. Before registration one smoke run of PyR@TE on the PS+15 Majorana model at one loop was made to learn its
model syntax and output (the SU(4) label of Delta had to be -10 for the invariant to exist). It printed b1 = (-7/3, 2,
26/3) and beta_f = -9/2 g_R^2 f - 45/4 g4^2 f + 4 Tr(f^* f) f + 30 f f^* f, which is where (c), (d) and (f) come from;
(a), (b) beyond PS+15 at one loop, and (e) were not seen.

LEFT OUT. The Dirac and (15,2,2) Yukawas in f's running (they would only lower its ceiling, as stated in
theory/ps15_majorana.py), scalar quartics, kinetic mixing (one U(1) per chain), and the two-loop Yukawa terms in the gauge
running (the sim leaves them out too).

    python theory/ps15_pyrate_check.py --pyrate PATH/TO/pyrate [--work DIR]
PyR@TE 3 (github.com/LSartore/pyrate; needs sympy, pyyaml, h5py, numpy, scipy, matplotlib) is not part of this
repository; the expected output records the commit it was run with. About a minute.
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
import time
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..")
sys.path.insert(0, os.path.join(ROOT, "sims"))
import so10_flavour as S  # noqa: E402

GROUP_NAMES = {"SU4": "SU4", "SU3": "SU3", "SU2": "SU2", "U1": "U1"}
SMOKE_B1 = (Fr(-7, 3), Fr(2), Fr(26, 3))


def field_lists():
    """(name, groups, fields, u1_norm, sim b1, sim b2) for every chain and PS+15's SM stage."""
    out = []
    for name, ch in S.so10_chains().items():
        out.append((name, ch["groups"], ch["fields"], S.BL_NORM, ch["b1"], ch["b2"]))
    sm = [((y, d2, d3), "weyl" if kind == "weyl" else "scalar", copies) for _, d3, d2, y, kind, copies in S.SM_FIELDS]
    fields = sm + S.DM_CANDIDATES[S.PS15_DM][4]
    b1, b2 = S.chain_b(("U1", "SU2", "SU3"), fields, S.GUT_NORM)
    _, b1s, b2s = S.so10_chains()["PS+15"]["sm_step"]
    assert [Fr(v) for v in b1] == [Fr(v) for v in b1s]
    out.append(("PS+15 SM stage (inert doublet)", ("U1", "SU2", "SU3"), fields, S.GUT_NORM, b1, b2))
    return out


def gauge_labels(groups):
    """PyR@TE group names, unique (G0_SU2, G1_SU2, ...)."""
    return [f"G{i}{g}" for i, g in enumerate(groups)]


def qnb(groups, labels, rep, u1_norm, conj=False):
    parts = []
    for g, lab, r in zip(groups, labels, rep):
        if g == "U1":
            if r != 0:
                q = Fr(r) * (-1 if conj else 1)
                parts.append(f"{lab}: {q.numerator}/{q.denominator}*sqrt({u1_norm.numerator}/{u1_norm.denominator})")
        elif r != 1:                    # SU(2)'s reps are self-conjugate: conjugate only SU(N >= 3)
            parts.append(f"{lab}: {-r if conj and g != 'SU2' else r}")
    return "{" + ", ".join(parts) + "}"


def model_text(name, groups, fields, u1_norm, yukawa=None):
    """A PyR@TE model file. yukawa: (index of the psi^c field, index of Delta, conj psi^c, conj Delta, the SU(N) groups
    to contract with CGCs)."""
    labels = gauge_labels(groups)
    ferm, scal = [], []
    conj = {}
    if yukawa:
        conj[yukawa[0]], conj[yukawa[1]] = yukawa[2], yukawa[3]
    for i, (rep, kind, copies) in enumerate(fields):
        q = qnb(groups, labels, rep, u1_norm, conj.get(i, False))
        if kind == "weyl":
            ferm.append(f"    F{i} : {{Gen: {copies}, Qnb: {q}}}")
        else:
            for c in range(copies):
                scal.append(f"    S{i}c{c} : {{RealFields: [S{i}c{c}R, S{i}c{c}I], Norm: 1/sqrt(2), Qnb: {q}}}")
    pot = ""
    if yukawa:
        fi, di = yukawa[0], yukawa[1]
        defs, idx, fa, fb, dd = [], [], [], [], []
        letters = iter("abcdeghijkmnopqrsuvwxyz")             # not f (the coupling) or l, t
        for g, lab, r_f, r_d in zip(groups, labels, fields[fi][0], fields[di][0]):
            if g == "U1" or (r_f == 1 and r_d == 1):
                continue
            x, y, z = next(letters), next(letters), next(letters)
            defs.append(f"        C{lab} : cgc({lab}, F{fi}, S{di}c0, F{fi})")
            idx.append(f"C{lab}[{x},{y},{z}]")
            fa.append(x)
            dd.append(y)
            fb.append(z)
        f1 = f"F{fi}[{','.join(fa)}]"
        f2 = f"F{fi}[{','.join(fb)}]"
        dl = f"S{di}c0[{','.join(dd)}]"
        pot = ("Potential: {\n    Definitions: {\n" + ",\n".join(defs) + "\n    },\n    Yukawas: {\n"
               f"        f : {{{' '.join(idx)} {f1} {dl} {f2}, symmetric}}\n    }}\n}}\n")
    return (f"# YAML 1.1\n---\nAuthor: STUR cross-check\nDate: 17.12.2026\nName: {name}\n"
            f"Groups: {{{', '.join(f'{lab}: {g}' for lab, g in zip(labels, groups))}}}\n\n"
            "Fermions: {\n" + ",\n".join(ferm) + "\n}\n\nRealScalars: {\n}\n\n"
            "ComplexScalars: {\n" + ",\n".join(scal) + "\n}\n\n" + pot)


def run_pyrate(pyrate, work, name, text, loops):
    path = os.path.join(work, name + ".model")
    with open(path, "w") as fh:
        fh.write(text)
    res = os.path.join(work, "res")
    cmd = [sys.executable, "pyR@TE.py", "-m", path, "-l", str(loops), "-res", res, "-no-tex", "-no-math", "-no-cpp", "-q"]
    p = subprocess.run(cmd, cwd=pyrate, capture_output=True, text=True)
    rges = os.path.join(res, name, "PythonOutput", "RGEs.py")
    if not os.path.exists(rges):
        raise RuntimeError(f"PyR@TE failed on {name}:\n{p.stdout[-3000:]}\n{p.stderr[-3000:]}")
    with open(rges) as fh:
        return fh.read()


def betas(src):
    """{function name: {loop: expression text}} from PyR@TE's RGEs.py."""
    out = {}
    for m in re.finditer(r"def (beta_\w+)\(nLoop, ([^)]*)\):\n((?:    .*\n?)*)", src):
        body = m.group(3)
        loops = {int(k): e.strip() for k, e in re.findall(r"if nLoop == (\d+):\n\s+return (.*)", body)}
        out[m.group(1)] = (m.group(2).split(","), loops)
    return out


def sym(expr, names):
    import sympy as sp
    loc = {n.strip(): sp.Symbol(n.strip()) for n in names}
    for fn in ("tr", "conjugate", "adjoint", "transpose"):
        loc[fn] = sp.Function("TR" if fn == "tr" else fn.upper())
    return sp.expand(sp.sympify(expr, locals=loc)), loc


def gauge_b(src, groups):
    import sympy as sp
    labels = gauge_labels(groups)
    bs = betas(src)
    k = len(groups)
    b1, b2 = [None] * k, [[None] * k for _ in range(k)]
    for i, lab in enumerate(labels):
        args, loops = bs[f"beta_g_{lab}"]
        e1, loc = sym(loops[1], args)
        e2, _ = sym(loops[2], args)
        g = [loc[f"g_{lb}"] for lb in labels]
        b1[i] = Fr(str(sp.nsimplify(e1.coeff(g[i], 3))))
        for j in range(k):
            term = e2.coeff(g[i], 5) if i == j else e2.coeff(g[i], 3).coeff(g[j], 2)
            b2[i][j] = Fr(str(sp.nsimplify(term.subs({x: 0 for x in g}))))
    return b1, b2


def majorana(src, groups):
    """(a, b, {group: gauge coefficient}) from beta_f at one loop."""
    import sympy as sp
    args, loops = betas(src)["beta_f"]
    e, loc = sym(loops[1], args)
    f = loc["f"]
    tr_terms = [t for t in e.as_ordered_terms() if t.has(sp.Function("TR"))]
    b = sum(tr_terms) / (f * [a for a in sp.preorder_traversal(sum(tr_terms)) if isinstance(a, sp.Function)
                              and a.func.__name__ == "TR"][0])
    rest = sp.expand(e - sum(tr_terms))
    conj = sp.Function("CONJUGATE")(f)
    a = rest.coeff(conj).coeff(f, 2)
    gauge = {lab: rest.coeff(f, 1).coeff(loc[f"g_{lab}"], 2) for lab in gauge_labels(groups)
             if f"g_{lab}" in loc}
    return Fr(str(sp.nsimplify(a))), Fr(str(sp.nsimplify(sp.simplify(b)))), {
        k_: Fr(str(sp.nsimplify(v))) for k_, v in gauge.items() if v != 0}


def fmt(v):
    return "(" + ", ".join(str(x) for x in v) + ")"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pyrate", required=True)
    ap.add_argument("--work", default=None)
    o = ap.parse_args()
    t0 = time.time()
    work = o.work or tempfile.mkdtemp(prefix="pyrate_")
    os.makedirs(work, exist_ok=True)
    try:
        rev = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=o.pyrate, capture_output=True,
                             text=True).stdout.strip() or "unknown"
    except OSError:
        rev = "unknown"
    lines = []
    w = lines.append
    w("PS+15's RGEs against PyR@TE 3 (theory/ps15_pyrate_check.py)")
    w(f"  PyR@TE 3 commit {rev}; model files written from sims/so10_flavour.py's field lists")
    w("")
    w("A. Gauge coefficients (b1_i; b2_ij), PyR@TE against chain_b")
    ok_b1, ok_b2, ps15_b1 = True, True, None
    for i, (name, groups, fields, norm, sb1, sb2) in enumerate(field_lists()):
        src = run_pyrate(o.pyrate, work, f"gauge{i}", model_text(f"gauge{i}", groups, fields, norm), 2)
        pb1, pb2 = gauge_b(src, groups)
        s1 = [Fr(x) for x in sb1]
        s2 = [[Fr(x) for x in r] for r in sb2]
        m1, m2 = pb1 == s1, pb2 == s2
        ok_b1 &= m1
        ok_b2 &= m2
        if name == "PS+15":
            ps15_b1 = pb1
        w(f"  {name} {groups}: b1 {fmt(pb1)} {'=' if m1 else '!='} sim {fmt(s1)}")
        w(f"    b2 {[fmt(r) for r in pb2]} {'=' if m2 else '!= sim ' + str([fmt(r) for r in s2])}")
    w("")
    w("B. The Majorana coupling's one-loop beta: a f f* f + b Tr(f* f) f - gauge")
    ch = S.so10_chains()
    ps_f = ch["PS+15"]["fields"]
    i_fc = ps_f.index(((4, 1, 2), "weyl", ps_f[1][2]))
    i_d = ps_f.index(((10, 1, 3), "scalar", 1))
    src = run_pyrate(o.pyrate, work, "majPS", model_text("majPS", ch["PS+15"]["groups"], ps_f, S.BL_NORM,
                                                         (i_fc, i_d, True, True)), 1)
    a_ps, b_ps, g_ps = majorana(src, ch["PS+15"]["groups"])
    lab = gauge_labels(ch["PS+15"]["groups"])
    w(f"  PS+15: a = {a_ps}, b = {b_ps}, a/b = {a_ps / b_ps}; gauge: SU(4) {g_ps.get(lab[0])}, SU(2)_R "
      f"{g_ps.get(lab[2])}, SU(2)_L {g_ps.get(lab[1], 0)}")
    lr_f = ch["LR"]["fields"]
    i_l = lr_f.index(((1, 1, 2, Fr(1)), "weyl", lr_f[0][2]))
    i_dr = lr_f.index(((1, 1, 3, Fr(2)), "scalar", 1))
    src = run_pyrate(o.pyrate, work, "majLR", model_text("majLR", ch["LR"]["groups"], lr_f, S.BL_NORM,
                                                         (i_l, i_dr, False, True)), 1)
    a_lr, b_lr, g_lr = majorana(src, ch["LR"]["groups"])
    w(f"  LR: a = {a_lr}, b = {b_lr}, a/b = {a_lr / b_lr}; gauge {dict(g_lr)}")
    w(f"  In the sim's normalization (trace coefficient 2): PS+15 {2 * a_ps / b_ps} f f^dag f + 2 Tr, one generation "
      f"{2 * a_ps / b_ps + 2} f^3 (sim: MAJORANA_K = {S.MAJORANA_K}); LR {2 * a_lr / b_lr} + 2")
    w(f"  PyR@TE's f against the sim's: trace coefficient {b_ps} (PS+15) and {b_lr} (LR), so f_PyR@TE = f_sim "
      f"sqrt(2/b) where b differs from 2")
    checks = [
        ("(a) b1 equals chain_b's for all six field lists", ok_b1),
        ("(b) b2 equals chain_b's for all six", ok_b2),
        ("(c) PS+15's f gauge terms -45/4 g4^2, -9/2 g_R^2",
         g_ps.get(lab[0]) == Fr(-45, 4) and g_ps.get(lab[2]) == Fr(-9, 2) and lab[1] not in g_ps),
        ("(d) PS+15's a/b = 15/2", a_ps / b_ps == Fr(15, 2)),
        ("(e) LR's a/b = 3 (the sim's 6 + 2)", a_lr / b_lr == 3),
        ("(f) PS+15's b1 = the smoke run's (-7/3, 2, 26/3)", ps15_b1 is not None and tuple(ps15_b1) == SMOKE_B1),
    ]
    w("")
    w("SELF-CHECKS")
    for nm, ok in checks:
        w(f"  {'PASS' if ok else 'FAIL'} {nm}")
    w(f"  {sum(ok for _, ok in checks)}/{len(checks)} checks pass")
    n_ok = sum(ok for _, ok in checks)
    w("")
    w("RESULT: " + ("an independent program reproduces every gauge coefficient the sim's chains use and PS+15's "
                    "Majorana RGE (its gauge terms and the 15 : 2 of its Yukawa terms)." if n_ok == len(checks) else
                    f"{len(checks) - n_ok} of the registered checks fail; see above."))
    w(f"Elapsed: {time.time() - t0:.1f} s")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
