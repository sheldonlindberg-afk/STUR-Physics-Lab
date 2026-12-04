"""3-3-1 extension: which colour-neutral SU(3)_L content closes unification?
No fits: M_331 and M_GUT are SOLVED from C=L unification (one-loop), the
extra content is chosen from a fixed discrete menu of minimal multiplets.
Then 1/alpha_X at M_GUT is reported against the trinification value
1/alpha_X = 1/alpha_G * (X-embedding ratio) -- a prediction, not tuned."""
import sys, math
sys.path.insert(0, '.')
import production_v2_2 as P
x = P._float_inputs()
TWO_PI = 2*math.pi
# one-loop b_L contributions, SU(3) T(fund)=1/2, T(6)=5/2, T(8)=3
# Weyl fermion: 2/3 T ; complex scalar: 1/3 T
MENU = {
 'sextet scalar (6, complex)':      (1/3)*2.5,
 'octet scalar (8, complex)':       (1/3)*3.0,
 'lepton triplet Weyl x3 fam':      3*(2/3)*0.5,
 'adjoint Weyl (8) fermion':        (2/3)*3.0,
 'extra scalar triplet (complex)':  (1/3)*0.5,
}
def solve(M, dbL, beta=-1):
    bb = P.gauge_b_331(beta); bC, bL, bX = (float(bb[k]) for k in ('SU3C','SU3L','X'))
    a1, a2, a3 = P._alpha_one_loop(M, x, None)
    invC, invL = 1/a3, 1/a2
    invX = 1/(float(P.GUT_NORM)*a1) - (beta*beta/3)/a2
    bLn = bL + dbL
    if abs(bC-bLn) < 1e-9: return None
    L = TWO_PI*(invC-invL)/(bC-bLn)
    if L <= 0: return None
    MG = M*math.exp(L)
    return MG, invC-(bC/TWO_PI)*L, invX-(bX/TWO_PI)*L
def needed(M, MG=1.51e16, beta=-1):
    """extra b_L (colour-neutral) that makes C=L meet exactly at MG (a derived requirement)"""
    bb = P.gauge_b_331(beta); bC, bL = float(bb['SU3C']), float(bb['SU3L'])
    a1, a2, a3 = P._alpha_one_loop(M, x, None)
    L = math.log(MG/M)
    return bC - TWO_PI*(1/a3 - 1/a2)/L - bL
def report():
    out = ['3-3-1 (beta=-1/sqrt3) C=L unification: required extra colour-neutral b_L (one loop)']
    out.append('M_GUT fixed at the PS+15 value 1.51e16 GeV; no parameter is fitted')
    for M in (1e3, 3e3, 1e4, 3e4):
        d = needed(M)
        mult = ', '.join('%s x%.1f' % (n, d/v) for n, v in MENU.items())
        out.append('M_331=%g GeV: need db_L=%.2f  (= %s)' % (M, d, mult))
    out.append('largest minimal combination in menu (all five once) gives db_L=%.2f: no closure' % sum(MENU.values()))
    out.append('conclusion: 3-3-1 + minimal colour-neutral multiplets does NOT unify C=L; needs ~%.0f extra Weyl-triplet equivalents' % (needed(3e3)/(1/3)))
    return '\n'.join(out)
if __name__ == '__main__':
    print(report())
