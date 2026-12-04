"""SU(6) embedding of the 3-3-1 (beta=-1/sqrt3): SU(6) > SU(3)_C x SU(3)_L x U(1)_X, 6 = (3,1)_{1/3} + (1,3)_{-1/3}.
Tracelessness of Q forces X = (1/3) diag(1,1,1,-1,-1,-1) on the 6, so the X-matching is FIXED: 1/alpha_X = (4/3)/alpha_G.
Unknowns M_331 and M_GUT are SOLVED (C=L, then X-matching); the only discrete input is n, the number of extra light
colourless L-triplet Weyl fermions (X = -+1/3, from split 6s). One loop, nothing fitted."""
import sys, math
sys.path.insert(0, '.'); sys.path.insert(0, 'theory')
import production_v2_2 as P
x = P._float_inputs(); T = 2*math.pi
bb = P.gauge_b_331(-1); bC0, bL0, bX0 = (float(bb[k]) for k in ('SU3C', 'SU3L', 'X'))
def at(M, n):
    a1, a2, a3 = P._alpha_one_loop(M, x, None)
    iC, iL = 1/a3, 1/a2
    iX = 1/(float(P.GUT_NORM)*a1) - (1/3)/a2
    bL, bX = bL0 + n/3, bX0 + 2*n/9
    if bC0 - bL == 0: return None
    L = T*(iC-iL)/(bC0-bL)
    if L <= 0 or L > 60: return None
    iG = iC - bC0*L/T
    return M*math.exp(L), iG, iX - bX*L/T - 4/3*iG       # last: X-matching residual
def solve(n):
    lo, hi = 3e2, 1e9
    f = lambda M: (at(M, n) or (0, 0, float('nan')))[2]
    grid = [lo*(hi/lo)**(k/400) for k in range(401)]
    for a, b in zip(grid, grid[1:]):
        fa, fb = f(a), f(b)
        if fa == fa and fb == fb and fa*fb < 0:
            for _ in range(60):
                m = math.sqrt(a*b)
                if f(a)*f(m) <= 0: b = m
                else: a = m
            r = at(math.sqrt(a*b), n)
            if r[0] > math.sqrt(a*b): return math.sqrt(a*b), r
    return None
def report():
    out = ['SU(6) embedding: X-matching 1/aX = (4/3)/aG; solve M_331, M_GUT for n extra light L-triplet Weyl fermions']
    for n in range(0, 25):
        s = solve(n)
        out.append('n=%2d: %s' % (n, 'no solution' if not s else 'M_331=%.3g GeV  M_GUT=%.3g GeV  1/aG=%.1f' % (s[0], s[1][0], s[1][1])))
    return '\n'.join(out)
if __name__ == '__main__':
    print(report())
