"""Builds unified/so10_ps15.py: tools/unified_layer.py with every routine and table it reaches copied unchanged from
sims/so10_flavour.py (in the sim's order, each with the comment block above it) at the @@SHARED@@ marker.

    python tools/build_unified.py

tests/test_unified.py checks that the committed file is this script's output, so every shared routine is the sim's.
"""
import ast
import os

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
SIM = os.path.join(ROOT, "sims", "so10_flavour.py")
LAYER = os.path.join(ROOT, "tools", "unified_layer.py")
OUT = os.path.join(ROOT, "unified", "so10_ps15.py")
MARKER = "# @@SHARED@@\n"


def _top_names(node):
    if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
        return [node.name]
    if isinstance(node, ast.Assign):
        return [t.id for t in node.targets if isinstance(t, ast.Name)]
    if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
        return [node.target.id]
    return []


def _refs(node):
    return ({n.id for n in ast.walk(node) if isinstance(n, ast.Name)}
            | {n.attr for n in ast.walk(node) if isinstance(n, ast.Attribute)})


def build(layer: str = LAYER, tool: str = "tools/build_unified.py") -> str:
    sim_src = open(SIM, encoding="utf-8").read()
    sim_lines = sim_src.splitlines(keepends=True)
    layer_src = open(layer, encoding="utf-8").read()
    head, tail = layer_src.split(MARKER)
    layer_tree = ast.parse(layer_src)
    own = {n for node in layer_tree.body for n in _top_names(node)}
    defs = {}
    order = []
    for node in ast.parse(sim_src).body:
        for n in _top_names(node):
            if n not in own:
                defs[n] = node
        order.append(node)
    seen_nodes, seen, stack = set(), set(), list(_refs(layer_tree))
    while stack:
        n = stack.pop()
        if n in seen or n not in defs:
            continue
        seen.add(n)
        seen_nodes.add(id(defs[n]))
        stack += [r for r in _refs(defs[n]) if r in defs]
    chunks = []
    for node in order:
        if id(node) not in seen_nodes:
            continue
        start = node.lineno - 1
        if getattr(node, "decorator_list", None):
            start = min(d.lineno for d in node.decorator_list) - 1
        while start > 0 and sim_lines[start - 1].lstrip().startswith("#"):
            start -= 1
        chunks.append("".join(sim_lines[start:node.end_lineno]).rstrip("\n") + "\n")
    shared = (f"# Everything from here to the layer's own stages is copied unchanged from sims/so10_flavour.py by {tool}.\n\n"
              + "\n\n".join(chunks))
    return head + shared + "\n\n" + tail


if __name__ == "__main__":
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    text = build()
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(f"unified/so10_ps15.py: {len(text.splitlines())} lines")
