"""Trinification SU(3)_C x SU(3)_L x SU(3)_R (27 of E6) as the UV completion of the 3-3-1.
Group-theory bookkeeping only; nothing fitted. Unification of C and L at M_GUT = 1.51e16 GeV
needs relative db_L = b_L - b_C extra of `needed` (from ps331_extension).  Which 27 pieces can give it?
Dynkin: Weyl triplet 1/3 per colour-or-L-triplet, complex scalar triplet 1/6."""
import sys, math
sys.path.insert(0, '.')
sys.path.insert(0, 'theory')
from ps331_extension import needed
W, S = 1/3, 1/6
# 27 = (3,3b,1)+(3b,1,3)+(1,3,3b); entries: (n_C_triplets, n_L_triplets) per piece
PIECES = {'(3,3b,1)': (3, 3), '(3b,1,3)': (3, 0), '(1,3,3b)': (0, 3)}
def rel(piece, unit):                      # relative b_L - b_C from one multiplet
    c, l = PIECES[piece]
    return unit*(l - c)
def report():
    d = needed(3e3)
    out = ['Trinification (27 of E6) as the 3-3-1 completion: relative b_L - b_C bookkeeping']
    out.append('required relative db_L (C=L at M_GUT, M_331=3 TeV): %.2f' % d)
    for p in PIECES:
        out.append('  one 27 piece %-9s: fermion x3 fam %+.2f, scalar (one 27) %+.2f' % (p, 3*rel(p, W), rel(p, S)))
    full_f = sum(3*rel(p, W) for p in PIECES); full_s = sum(rel(p, S) for p in PIECES)
    out.append('complete 27 fermions: %+.2f; complete 27 scalar: %+.2f (complete multiplets: b_C = b_L, gap never closes)' % (full_f, full_s))
    # best case: only the L-only piece light, coloured piece (3b,1,3) heavy; base 3-3-1 already holds 1 lepton triplet/fam
    best_f = 3*PIECES['(1,3,3b)'][1]*W - 3*W      # 2 extra lepton triplets per family
    out.append('best case fermions: 2 extra L-triplets/family -> %+.2f' % best_f)
    nH = (d - best_f)/ (3*S)
    out.append('remaining %.2f from light (1,3,3b) scalars (0.50 each 27): need %.1f scalar 27s' % (d-best_f, nH))
    out.append('result: minimal trinification (1-3 scalar 27s) reaches %.2f-%.2f of the needed %.2f: C=L does not close' % (best_f+0.5, best_f+1.5, d))
    return '\n'.join(out)
if __name__ == '__main__':
    print(report())
