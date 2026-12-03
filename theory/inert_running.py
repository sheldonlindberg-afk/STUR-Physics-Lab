"""One-loop running of the inert doublet's quartics together with the Standard Model's.

V = l1 |H|^4 + l2 |Phi|^4 + l3 |H|^2 |Phi|^2 + l4 |H^dag Phi|^2 + (l5/2) [(H^dag Phi)^2 + h.c.], hypercharge 1/2 doublets
(Hambye et al.'s convention: m_h^2 = 2 l1 v^2 with v = 174 GeV). The closed forms below are derived and checked in
tools/review_idm_betas.py from the general Machacek-Vaughn formula, tensor by tensor, to 1e-12.
"""
import math


def beta(l, g2, g1, yt):
    """16 pi^2 d(l1..l5)/d ln mu at one loop."""
    l1, l2, l3, l4, l5 = l
    gg = 3 * g2 ** 2 + g1 ** 2
    quart = 2 * l3 ** 2 + 2 * l3 * l4 + l4 ** 2 + l5 ** 2
    box = 3 / 8 * (2 * g2 ** 4 + (g2 ** 2 + g1 ** 2) ** 2)
    return [24 * l1 ** 2 + quart + 12 * l1 * yt ** 2 - 6 * yt ** 4 - 3 * l1 * gg + box,
            24 * l2 ** 2 + quart - 3 * l2 * gg + box,
            (l1 + l2) * (12 * l3 + 4 * l4) + 4 * l3 ** 2 + 2 * l4 ** 2 + 2 * l5 ** 2 + 6 * yt ** 2 * l3 - 3 * l3 * gg
            + 3 / 4 * (3 * g2 ** 4 + g1 ** 4 - 2 * g2 ** 2 * g1 ** 2),
            4 * (l1 + l2) * l4 + 8 * l3 * l4 + 4 * l4 ** 2 + 8 * l5 ** 2 + 6 * yt ** 2 * l4 - 3 * l4 * gg + 3 * g2 ** 2 * g1 ** 2,
            l5 * (4 * (l1 + l2) + 8 * l3 + 12 * l4 + 6 * yt ** 2 - 3 * gg)]
