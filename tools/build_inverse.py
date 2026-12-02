"""Builds inverse/so10_ps15_inverse.py: tools/inverse_layer.py with every routine and table it reaches copied unchanged
from sims/so10_flavour.py, by the same procedure as tools/build_unified.py.

    python tools/build_inverse.py

tests/test_inverse.py checks that the committed file is this script's output, so every shared routine is the sim's.
"""
import os

from build_unified import ROOT, build

LAYER = os.path.join(ROOT, "tools", "inverse_layer.py")
OUT = os.path.join(ROOT, "inverse", "so10_ps15_inverse.py")


def build_inverse() -> str:
    return build(LAYER, "tools/build_inverse.py")


if __name__ == "__main__":
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    text = build_inverse()
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(f"inverse/so10_ps15_inverse.py: {len(text.splitlines())} lines")
