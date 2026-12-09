# Untwisted twining genera of all powers of g for g = 6A and g = 8A (enough for the exact R-chamber coefficients).
# phi_g = (chi/12) phi_{0,1} + T_g phi_{-2,1};  T_6A = -(1/6)e2 - (1/2)e3 + (5/2)e6,  T_8A = -(1/2)e4 + (7/3)e8,
# with e_M = phi_2^{(M)} = (M E2(M tau) - E2(tau))/(M-1); both checked against the Lefschetz fixed point formula.
import os, pickle
from fractions import Fraction as Fr
from genera import Series, phi2, sig1_table, form_table, weak
HERE = os.path.dirname(os.path.abspath(__file__))
FORMS = {'1A': (Fr(2), []), '2A': (Fr(2, 3), [(2, Fr(4, 3))]), '3A': (Fr(1, 2), [(3, Fr(3, 2))]),
         '4B': (Fr(1, 3), [(2, Fr(-1, 3)), (4, Fr(2))]),
         '6A': (Fr(1, 6), [(2, Fr(-1, 6)), (3, Fr(-1, 2)), (6, Fr(5, 2))]),
         '8A': (Fr(1, 6), [(4, Fr(-1, 2)), (8, Fr(7, 3))])}
POW = {6: {0: '1A', 1: '6A', 2: '3A', 3: '2A', 4: '3A', 5: '6A'},
       8: {0: '1A', 1: '8A', 2: '4B', 3: '8A', 4: '2A', 5: '8A', 6: '4B', 7: '8A'}}
def build68(N, Dmax):
    c0, cm2 = weak(Dmax)
    P = Dmax//4 + 3
    S1 = sig1_table(P + 2)
    tabs = {}
    for cls in set(POW[N].values()):
        A, terms = FORMS[cls]
        h = Series(1, P)
        for M, c in terms: h = h + phi2(1, P, M, 1, 1, S1).scale(c)
        t = form_table(A, h, N, 1, Dmax, c0, cm2)
        tabs[cls] = {E: t.get((E, 0), Fr(0)) for E in range(-1, Dmax + 1)}
    cg = {s: tabs[POW[N][s]] for s in range(N)}
    return dict(N=N, QD=1, Dmax=Dmax, cg=cg)
if __name__ == '__main__':
    import sys
    for N in (6, 8):
        G = build68(N, 1300)
        for s in range(N): print(N, s, POW[N][s], [(E, int(G['cg'][s][E])) for E in range(-1, 9) if G['cg'][s][E]])
