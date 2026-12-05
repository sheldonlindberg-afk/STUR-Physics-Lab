"""Builds split/split_susy_resistance.py: tools/split_layer.py with every routine and table it reaches copied
unchanged from sims/so10_flavour.py, by the same procedure as tools/build_unified.py.

    python tools/build_split.py

tests/test_split.py checks that the committed file is this script's output, so every shared routine is the sim's.
"""
import os

from build_unified import ROOT, build

LAYER = os.path.join(ROOT, "tools", "split_layer.py")
OUT = os.path.join(ROOT, "split", "split_susy_resistance.py")


def build_split() -> str:
    return build(LAYER, "tools/build_split.py")


if __name__ == "__main__":
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    text = build_split()
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(f"split/split_susy_resistance.py: {len(text.splitlines())} lines")
