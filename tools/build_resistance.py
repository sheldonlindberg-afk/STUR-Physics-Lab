"""Builds resistance/resistance_principle.py: tools/resistance_layer.py with every routine and table it reaches copied
unchanged from sims/so10_flavour.py, by the same procedure as tools/build_unified.py.

    python tools/build_resistance.py

tests/test_resistance.py checks that the committed file is this script's output, so every shared routine is the sim's.
"""
import os

from build_unified import ROOT, build

LAYER = os.path.join(ROOT, "tools", "resistance_layer.py")
OUT = os.path.join(ROOT, "resistance", "resistance_principle.py")


def build_resistance() -> str:
    return build(LAYER, "tools/build_resistance.py")


if __name__ == "__main__":
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    text = build_resistance()
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(f"resistance/resistance_principle.py: {len(text.splitlines())} lines")
