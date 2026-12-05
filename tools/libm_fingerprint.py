"""Fingerprint of the platform's floating-point maths (python tools/libm_fingerprint.py [--check]).

The expected outputs (results/) are compared line for line, and the seeded multi-start fits amplify a difference in
the last bit of exp, sin or pow into a different best fit. Those last bits are the C library's: glibc 2.43 (Ubuntu
26.04, GitHub's ubuntu-latest since late 2026) rounds about one call in a thousand differently from glibc 2.39
(Ubuntu 24.04), on which every expected output was written. This script hashes 300 000 evaluations of the maths the
sims use; --check fails, in a second, where the hash is not the one the expected outputs were written with, so CI
stops before a two-hour run that cannot match. A different hash does not make a result wrong: it makes it not
bit-for-bit comparable.
"""
import cmath
import hashlib
import math
import random
import struct
import sys

EXPECTED = "122ba7a274ad47ee30840b2712741f488b57450742cb2d4a4e407ef6789315e6"  # Ubuntu 24.04, glibc 2.39, x86-64 with FMA


def fingerprint() -> str:
    r = random.Random(1)
    h = hashlib.sha256()

    def p(x):
        h.update(struct.pack("dd", x.real, x.imag) if isinstance(x, complex) else struct.pack("d", x))
    for _ in range(300000):
        a, b = r.uniform(-30, 30), r.uniform(-30, 30)
        c, d = complex(a, b), complex(r.gauss(0, 3), r.gauss(0, 3))
        for f in (math.exp, math.sin, math.cos, math.tan, math.atan, math.sinh, math.tanh, math.expm1):
            p(f(a))
        for f in (math.log, math.sqrt, math.log10, math.log1p, math.log2):
            p(f(abs(a) + 1e-3))
        p(math.atan2(a, b)); p(math.hypot(a, b)); p(abs(a) ** b); p(math.pow(abs(a), b / 7))
        p(c * d); p(c / d); p(abs(c)); p(cmath.rect(abs(a), b)); p(cmath.sqrt(c)); p(cmath.exp(c / 10)); p(cmath.log(c))
        p(cmath.phase(c))
        p(sum([a, b, a * b, 1e-9])); p(math.fsum([a, b, 1e20, -1e20]))
    return h.hexdigest()


if __name__ == "__main__":
    got = fingerprint()
    print(got)
    if "--check" in sys.argv and got != EXPECTED:
        sys.exit("this platform's maths library rounds differently from the one the expected outputs were written on "
                 "(Ubuntu 24.04, glibc 2.39): the line-for-line comparisons cannot match here")
