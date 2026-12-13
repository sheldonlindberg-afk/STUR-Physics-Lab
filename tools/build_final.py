"""Builds final/stur_final.py: tools/final_layer.py with every routine and table it reaches copied unchanged from
sims/so10_flavour.py, by the same procedure as tools/build_unified.py.

    python tools/build_final.py

tests/test_final.py checks that the committed file is this script's output, so every shared routine is the sim's.
"""
import os

from build_unified import ROOT, build

LAYER = os.path.join(ROOT, "tools", "final_layer.py")
OUT = os.path.join(ROOT, "final", "stur_final.py")


def build_final() -> str:
    return build(LAYER, "tools/build_final.py")


if __name__ == "__main__":
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    text = build_final()
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(f"final/stur_final.py: {len(text.splitlines())} lines")
