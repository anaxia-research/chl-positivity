# Twisted-twining genera phi_{(r,s)} of K3 for g = 6A and g = 8A and their eigen-projections C_{r,k}(D).
#   phi_{(r,s)} = phi_{(0,d)} | gamma,  (r,s) = (0,d) gamma,  d = gcd(r,s,N),
#   phi_{(0,d)} = (chi/12) phi01 + T_{g^d} phi_{-2,1},  T = sum c_M e_M,
#   e_M | gamma = ((g^2/M) E2(g(g tau + beta)/M) - E2(tau))/(M-1),  [[Ma,Mb],[c,d]] = U^{-1} [[g,beta],[0,M/g]].
#   C_{r,k} = (1/u) sum_{s0 mod u} e(-s0 k/N) [phi_{(r,s0)}]_{n = rk/N mod 1},  u = gcd(r,N).
# Coefficients of phi_{(r,s)} lie in Q(zeta_N); they are kept in the group ring Q[Z/N] (index j = power of zeta_N)
# with a common integer denominator and reduced modulo Phi_N at the end, where every C_{r,k} must be rational.
import sys, os, pickle
import numpy as np
from fractions import Fraction as Fr
from math import gcd
from genera import sig1_table, weak, Series, form_table
from genera68 import FORMS, POW
HERE = os.path.dirname(os.path.abspath(__file__))
CHI = {'1A': 24, '2A': 8, '3A': 6, '4B': 4, '6A': 2, '8A': 2}
TERMS = {'1A': [], '2A': [(2, Fr(4, 3))], '3A': [(3, Fr(3, 2))], '4B': [(2, Fr(-1, 3)), (4, Fr(2))],
         '6A': [(2, Fr(-1, 6)), (3, Fr(-1, 2)), (6, Fr(5, 2))], '8A': [(4, Fr(-1, 2)), (8, Fr(7, 3))]}

def egcd(a, b):
    if b == 0: return (a, 1, 0) if a >= 0 else (-a, -1, 0)
    g, x, y = egcd(b, a % b)
    return g, y, x - (a//b)*y

def gamma_for(N, r, s):
    """d and gamma in SL2(Z) with (0,d) gamma = (r,s) mod N."""
    d = gcd(gcd(r, s), N)
    if d == N: return N, (1, 0, 0, 1)
    rp, sp, Np = r//d, s//d, N//d
    for i in range(0, 50):
        for j in range(0, 50):
            for c in (rp + Np*i, rp - Np*i):
                for dd in (sp + Np*j, sp - Np*j):
                    if gcd(c, dd) == 1:
                        g, x, y = egcd(dd, c)      # x dd + y c = 1  ->  a = x, b = -y
                        a, b = x, -y
                        assert a*dd - b*c == 1
                        assert (d*c - r) % N == 0 and (d*dd - s) % N == 0
                        return d, (a, b, c, dd)
    raise ValueError

def hnf(p, q, r, s):
    """U in SL2(Z) with U [[p,q],[r,s]] = [[g, beta],[0, det/g]], 0 <= beta < det/g."""
    g, x, y = egcd(p, r)
    det = p*s - q*r
    beta0 = x*q + y*s
    m = det//g
    assert det % g == 0 and m > 0
    return g, beta0 % m, m

def h_sector(N, r, s, P, S1):
    """(A, num, den): A rational; num int array (N, P) with h = (1/den) sum_j num[j,u] zeta^j q^{u/N}."""
    d, (a, b, c, dd) = gamma_for(N, r, s)
    cls = POW[N][d % N]
    A = Fr(CHI[cls], 12)
    pieces = []          # (coef Fraction, g2/M exponent factor in q^{1/N} units, phase step j per n, kind)
    for M, cM in TERMS[cls]:
        g, beta, m = hnf(M*a, M*b, c, dd)
        alpha = cM/(M - 1)
        # (g^2/M) E2((g^2 tau + g beta)/M):  q^{n g^2/M} e(n g beta/M)
        st = g*g*N//M; assert (g*g*N) % M == 0
        ph = (g*beta*N//M) % N; assert (g*beta*N) % M == 0
        pieces.append((alpha*Fr(g*g, M), st, ph))
        pieces.append((-alpha, N, 0))
    den = 1
    for co, _, _ in pieces: den = den*co.denominator//gcd(den, co.denominator)
    num = np.zeros((N, P), dtype=object)
    num[:, :] = 0
    for co, st, ph in pieces:
        k = int(co*den)
        num[0, 0] += k
        n = 1
        while n*st < P:
            num[(n*ph) % N, n*st] += -24*S1[n]*k
            n += 1
    return A, num, den, (d, (a, b, c, dd), cls)

def cyclo_reduce(N):
    """matrix R (N x phi) with zeta^j = sum_i R[j,i] zeta^i, i < phi(N), for N in {6, 8}."""
    if N == 6:   # Phi_6 = x^2 - x + 1:  x^2 = x - 1
        Phi = [-1, 1]          # x^2 = -1 + x  (coefficients of 1, x)
        ph = 2
    elif N == 8: # Phi_8 = x^4 + 1
        Phi = [-1, 0, 0, 0]
        ph = 4
    R = []
    cur = [0]*ph; cur[0] = 1
    for j in range(N):
        R.append(list(cur))
        # multiply by x
        top = cur[-1]
        cur = [0] + cur[:-1]
        cur = [cur[i] + top*Phi[i] for i in range(ph)]
    return R, ph

def build68tw(N, Dmax):
    QD = N//gcd(N, 4)
    c0, cm2 = weak(Dmax)
    P = N*(Dmax//4 + 3)
    S1 = sig1_table(P + 2)
    R, ph = cyclo_reduce(N)
    info = {}
    hs = {}
    for r in range(N):
        u = gcd(r, N)
        for s0 in range(u):
            hs[(r, s0)] = h_sector(N, r, s0, P, S1)
            info[(r, s0)] = hs[(r, s0)][3]
            A, num, den, _ = hs[(r, s0)]
            # exponents must lie in (u/N) Z
            nz = [uu for uu in range(P) if any(num[j, uu] for j in range(N))]
            assert all(uu % u == 0 for uu in nz), (r, s0)
    C = {}; Hser = {}
    for r in range(N):
        u = gcd(r, N)
        for k in range(N):
            v = (r*k) % N
            # A part (class v = 0 only)
            Az = [Fr(0)]*N
            for s0 in range(u):
                Az[(-s0*k) % N] += hs[(r, s0)][0]
            Ared = [sum(Az[j]*R[j][i] for j in range(N)) for i in range(ph)]
            if v == 0: assert all(x == 0 for x in Ared[1:]), ('A not rational', r, k, Ared)
            Ark = Ared[0]/u if v == 0 else Fr(0)
            # h part, restricted to the class u' = v mod N
            L = 1
            for s0 in range(u): L = L*hs[(r, s0)][2]//gcd(L, hs[(r, s0)][2])
            idx = np.arange(v, P, N)
            acc = np.zeros((N, len(idx)), dtype=object); acc[:, :] = 0
            for s0 in range(u):
                A_, num, den, _ = hs[(r, s0)]
                f = L//den
                for j in range(N):
                    jj = (j - s0*k) % N
                    acc[jj] += num[j, idx]*f
            red = [sum(acc[j]*R[j][i] for j in range(N)) for i in range(ph)]
            for i in range(1, ph): assert not any(red[i]), ('h not rational', r, k, i)
            hv = [Fr(0)]*P
            for t, uu in enumerate(idx): hv[uu] = Fr(int(red[0][t]), L*u)
            h = Series(N, P, hv)
            tab = form_table(Ark, h, N, QD, Dmax, c0, cm2)
            C[(r, k)] = {E: tab.get((E, v), Fr(0)) for E in range(-QD, QD*Dmax + 1)}
            Hser[(r, k)] = (Ark, [(uu, hv[uu]) for uu in idx[:12]])
    # untwisted twining genera of the powers of g (class 0, integer n)
    cg = {}
    for s in range(N):
        d = gcd(s, N)
        cls = POW[N][d % N]
        A = Fr(CHI[cls], 12)
        h = Series(1, Dmax//4 + 3)
        from genera import phi2
        S1b = sig1_table(Dmax//4 + 6)
        for M, cM in TERMS[cls]: h = h + phi2(1, Dmax//4 + 3, M, 1, 1, S1b).scale(cM)
        t = form_table(A, h, N, 1, Dmax, c0, cm2)
        cg[s] = {QD*E: t.get((E, 0), Fr(0)) for E in range(-1, Dmax + 1)}
        for E in range(-QD, QD*Dmax + 1):
            cg[s].setdefault(E, Fr(0))
    return dict(N=N, QD=QD, Dmax=Dmax, cg=cg, C=C, info=info, H=Hser)

if __name__ == '__main__':
    N, Dmax = int(sys.argv[1]), int(sys.argv[2])
    res = build68tw(N, Dmax)
    QD = res['QD']
    for key, val in sorted(res['info'].items()): print('sector', key, 'd, gamma, class =', val)
    for key, t in sorted(res['C'].items()):
        bad = [E for E, v in t.items() if v.denominator != 1]
        neg = [(Fr(E, QD), int(v)) for E, v in sorted(t.items()) if E < 0 and v]
        print('C', key, 'non-integral:', len(bad), bad[:3], ' polar:', neg, ' first:', [(Fr(E, QD), int(v)) for E, v in sorted(t.items()) if v and E >= 0][:5])
    # consistency, in exact arithmetic: sum_k C_{0,k} e(ks/N) = c_{g^s}
    R, ph = cyclo_reduce(N)
    for s in range(N):
        bad = 0
        for E in range(-QD, QD*Dmax + 1, QD):
            vec = [sum(res['C'][(0, k)][E]*R[(k*s) % N][i] for k in range(N)) for i in range(ph)]
            if vec[0] != res['cg'][s][E] or any(vec[1:]): bad += 1
        print('untwisted consistency s =', s, 'mismatches:', bad)
    pickle.dump({k: res[k] for k in ('N', 'QD', 'Dmax', 'cg', 'C')}, open(os.path.join(HERE, 'gen_N%d_%d.pkl' % (N, Dmax)), 'wb'))
