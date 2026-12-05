import math, cmath, random, hashlib, struct
r = random.Random(1); h = hashlib.sha256()
def p(x):
    if isinstance(x, complex): h.update(struct.pack("dd", x.real, x.imag))
    else: h.update(struct.pack("d", x))
for _ in range(300000):
    a, b = r.uniform(-30, 30), r.uniform(-30, 30); c = complex(a, b); d = complex(r.gauss(0,3), r.gauss(0,3))
    for f in (math.exp, math.sin, math.cos, math.tan, math.atan, math.sinh, math.tanh, math.expm1):
        p(f(a))
    for f in (math.log, math.sqrt, math.log10, math.log1p, math.log2):
        p(f(abs(a)+1e-3))
    p(math.atan2(a, b)); p(math.hypot(a, b)); p(abs(a) ** b); p(math.pow(abs(a), b/7))
    p(c*d); p(c/d); p(abs(c)); p(cmath.rect(abs(a), b)); p(cmath.sqrt(c)); p(cmath.exp(c/10)); p(cmath.log(c)); p(cmath.phase(c))
    p(sum([a, b, a*b, 1e-9])); p(math.fsum([a, b, 1e20, -1e20]))
print(h.hexdigest())
