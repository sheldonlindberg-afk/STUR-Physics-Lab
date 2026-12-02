"""The inverse sim (inverse/so10_ps15_inverse.py): PS+15 solved from the data, with the same routines.

  1. The rule, as for the production script and the sims: no non-integer number outside INPUTS, COMPARISONS, NUMERICS
     and LITERATURE; COMPARISONS never feed a calculation; INPUTS are read only through the tracer; standard library only.
  2. The same routines: the file is tools/build_inverse.py's output, i.e. tools/inverse_layer.py plus every routine and
     table it uses copied unchanged from sims/so10_flavour.py.
  3. With STUR_INVERSE=1 (its own CI job), it runs, every self-check passes, and the report equals
     results/inverse/so10_ps15_inverse.txt.
"""
import ast
import importlib.util
import json
import os
import re
import sys

import pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
PATH = os.path.join(ROOT, "inverse", "so10_ps15_inverse.py")
TABLES = ("INPUTS", "COMPARISONS", "NUMERICS", "LITERATURE")


def _tree():
    return ast.parse(open(PATH, encoding="utf-8").read())


def _readers(tree, name):
    out = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef):
            for sub in ast.walk(node):
                if isinstance(sub, ast.Name) and sub.id == name:
                    out.add(node.name)
    return out


def test_file_is_the_build_output():
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    try:
        import build_inverse
    finally:
        sys.path.pop(0)
    assert open(PATH, encoding="utf-8").read() == build_inverse.build_inverse(), "run: python tools/build_inverse.py"


def test_no_tunable_number_outside_the_input_tables():
    tree = _tree()
    ranges = []
    for node in tree.body:
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            target = node.targets[0] if isinstance(node, ast.Assign) else node.target
            if getattr(target, "id", None) in TABLES:
                ranges.append((node.lineno, node.end_lineno))
    assert len(ranges) == len(TABLES)
    numeric_string = re.compile(r"^[+-]?(\d+\.\d*|\.\d+|\d+)([eE][+-]?\d+)?$")
    bad = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Constant) or any(a <= node.lineno <= b for a, b in ranges):
            continue
        v = node.value
        if isinstance(v, float) and not v.is_integer():
            bad.append((node.lineno, v))
        if isinstance(v, complex) and v != 1j:
            bad.append((node.lineno, v))
        if isinstance(v, str) and numeric_string.match(v.strip()) and not v.strip().isdigit():
            bad.append((node.lineno, v))
    assert not bad, bad


def test_comparisons_and_inputs_are_read_only_where_allowed():
    tree = _tree()
    assert _readers(tree, "COMPARISONS") <= {"_comparison", "_derived_vub_over_vcb", "report", "to_jsonable"}
    assert _readers(tree, "INPUTS") <= {"_input_value", "sig", "sig_decimal", "_float_inputs", "run_cosmology",
                                        "model_lineage", "report", "to_jsonable", "main"}


def test_standard_library_only():
    mods = set()
    for node in ast.walk(_tree()):
        if isinstance(node, ast.Import):
            mods |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom):
            mods.add(node.module.split(".")[0])
    assert mods <= {"__future__", "argparse", "cmath", "decimal", "fractions", "itertools",
                    "json", "math", "multiprocessing", "sys", "time", "typing"}, mods


def test_every_name_is_defined():
    """Nothing the layer calls was left behind by the build (a static check, no run needed)."""
    import builtins
    tree = _tree()
    defined = set(dir(builtins))
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            defined.add(node.name)
        elif isinstance(node, ast.Assign):
            defined |= {t.id for t in node.targets if isinstance(t, ast.Name)}
        elif isinstance(node, ast.AnnAssign):
            defined.add(node.target.id)
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            defined |= {(a.asname or a.name).split(".")[0] for a in node.names}
    local = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and isinstance(node.ctx, (ast.Store, ast.Del)):
            local.add(node.id)
        elif isinstance(node, ast.arg):
            local.add(node.arg)
        elif isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            local.add(node.name)
        elif isinstance(node, ast.ExceptHandler) and node.name:
            local.add(node.name)
        elif isinstance(node, (ast.Import, ast.ImportFrom)):           # imports inside functions
            local |= {(a.asname or a.name).split(".")[0] for a in node.names}
    missing = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load)} - defined - local
    assert not missing, sorted(missing)


FULL = os.environ.get("STUR_INVERSE")


@pytest.mark.skipif(not FULL, reason="set STUR_INVERSE=1 to run the inverse sim in full")
def test_full_run():
    spec = importlib.util.spec_from_file_location("so10_ps15_inverse", PATH)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    res = mod.run()
    failed = [n for n, ok, _ in res["checks"] if not ok]
    assert not failed, failed
    want = [ln for ln in open(os.path.join(ROOT, "results", "inverse", "so10_ps15_inverse.txt"), encoding="utf-8").read().splitlines()
            if not ln.startswith("Elapsed")]
    assert mod.report(res).splitlines() == want
    json.dumps(mod.to_jsonable(res))


def test_website_numbers_are_in_the_expected_output():
    """Every number index.html shows for the inverse sim (marked data-inverse) appears in its expected output."""
    expected = open(os.path.join(ROOT, "results", "inverse", "so10_ps15_inverse.txt"), encoding="utf-8").read()
    html = open(os.path.join(ROOT, "index.html"), encoding="utf-8").read()
    assert 'data-src="inverse/so10_ps15_inverse.py"' in html, "the inverse sim has no Copy button on the website"
    shown = re.findall(r"<span data-inverse>([^<]+)</span>", html)
    assert shown
    missing = [v for v in shown if v not in expected]
    assert not missing, missing


def test_layers_shadow_no_shared_routine():
    """A layer's own top-level name hides the sim's routine of that name from every copied routine that calls it, so
    only the entry points (and the stage tables) may share a name with sims/so10_flavour.py."""
    def names(path):
        out = set()
        for node in ast.parse(open(path, encoding="utf-8").read()).body:
            if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                out.add(node.name)
            elif isinstance(node, ast.Assign):
                out |= {t.id for t in node.targets if isinstance(t, ast.Name)}
        return out
    sim = names(os.path.join(ROOT, "sims", "so10_flavour.py"))
    allowed = {"VERSION", "main", "report", "run", "to_jsonable", "STAGES", "CROSS_EDGES"}
    for layer in ("inverse_layer.py", "unified_layer.py"):
        clash = (names(os.path.join(ROOT, "tools", layer)) & sim) - allowed
        assert not clash, (layer, sorted(clash))
