# Exact checks behind the integrality lemma for the 6A data (all in rational / cyclotomic arithmetic).
#  (1) The Lefschetz formula for g of class 6A (two fixed points of type 1/6) equals (1/6) phi_{0,1} + T phi_{-2,1},
#      T = -(1/6) e_2 - (1/2) e_3 + (5/2) e_6, through q^4 (Sturm bound for M_2(Gamma_0(6)): q^2).
#  (2) C_{0,1} = C_{3,2} and C_{0,3} = C_{3,0} for -1 <= D <= 20000 (Sturm bound for M_2(Gamma(6)): q^2, i.e. D <= 8).
#  (3) Psi_{3,1} = H_1 phi_{-2,1}, Psi_{3,3} = H_3 phi_{-2,1} with
#      H_1 = -6 sum_{n odd} sigma(n) q^{n/2} + 6 sum_{n odd} sigma(n) q^{3n/2},
#      H_3 = -4 sum_{n odd} sigma(n) q^{n/2} - 12 sum_{n odd} sigma(n) q^{3n/2},  for D <= DH.
import sys, pickle, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
from genera import weak, sig1_table
# ---- (1) arithmetic in Q(zeta_12): polynomials in x modulo x^4 - x^2 + 1
def cm(a, b):
    r = [Fr(0)]*7
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: r[i+j] += x*y
    for k in range(6, 3, -1):  # x^k = x^{k-2} - x^{k-4}
        c = r[k]
        if c: r[k] = 0; r[k-2] += c; r[k-4] -= c
    return r[:4]
def cadd(a, b): return [x + y for x, y in zip(a, b)]
def zpow(k):  # zeta_12^k
    k %= 12; r = [Fr(1), Fr(0), Fr(0), Fr(0)]
    for _ in range(k): r = cm(r, [Fr(0), Fr(1), Fr(0), Fr(0)])
    return r
ZERO = [Fr(0)]*4
# series in Q = q^{1/8}-free form: theta_1(tau, z + a) with a = k/12 and z: sum_n (-1)^n q^{(n+1/2)^2/2} zeta^{n+1/2} e((n+1/2) a)
# we use theta_1(z+a) theta_1(z-a) / (theta_1(a) theta_1(-a)); the q^{1/4} prefactors cancel. Work with u = q^{1/2}... exponents (n+1/2)^2/2 = (n^2+n)/2 + 1/8.
NQ = 5  # through q^4
def th1(shift12, with_z):
    # returns dict (qexp_int, zpow2) -> cyclotomic, for theta_1 / (-i q^{1/8}); zpow2 = 2*(power of zeta) (half-integers)
    out = {}
    for n in range(-6, 7):
        e = (n*n + n)//2
        if e >= NQ: continue
        c = zpow(((2*n + 1)*shift12) % 24 // 2) if ((2*n + 1)*shift12) % 2 == 0 else None
        # e((n+1/2) k/12) = zeta_24^{(2n+1)k}; we only use k even so that it is a 12th root
        c = zpow(((2*n + 1)*shift12//2) % 12)
        c = [(-1)**(n % 2)*x for x in c]
        key = (e, (2*n + 1) if with_z else 0)
        out[key] = cadd(out.get(key, ZERO), c)
    return out
def smul(A, B):
    out = {}
    for (e1, z1), a in A.items():
        for (e2, z2), b in B.items():
            if e1 + e2 < NQ:
                k = (e1 + e2, z1 + z2); out[k] = cadd(out.get(k, ZERO), cm(a, b))
    return out
a = 2  # a = 1/6 = 2/12
num = smul(th1(a, True), th1(-a, True))   # theta(z+a) theta(z-a): zeta exponents (2n+1)+(2n'+1) over 2
den = smul(th1(a, False), th1(-a, False))  # theta(a) theta(-a), pure q-series
# invert den as a q-series with cyclotomic coefficients
d = [den.get((e, 0), ZERO) for e in range(NQ)]
# inverse of d0 in Q(zeta12): solve via norm: brute-force linear algebra
def cinv(x):
    import itertools
    # multiplication matrix
    M = []
    for i in range(4):
        e = [Fr(0)]*4; e[i] = Fr(1); M.append(cm(x, e))
    # solve sum_i y_i M[i] = 1
    import copy
    A = [[M[i][j] for i in range(4)] + [Fr(1 if j == 0 else 0)] for j in range(4)]
    for c in range(4):
        p = next(r for r in range(c, 4) if A[r][c] != 0); A[c], A[p] = A[p], A[c]
        piv = A[c][c]; A[c] = [v/piv for v in A[c]]
        for r in range(4):
            if r != c and A[r][c] != 0:
                f = A[r][c]; A[r] = [v - f*w for v, w in zip(A[r], A[c])]
    return [A[i][4] for i in range(4)]
inv = [ZERO]*NQ; i0 = cinv(d[0]); inv[0] = i0
for e in range(1, NQ):
    s = ZERO
    for k in range(1, e + 1): s = cadd(s, cm(d[k], inv[e - k]))
    inv[e] = [-x for x in cm(i0, s)]
lef = {}
for (e, z), v in num.items():
    for k in range(NQ - e):
        key = (e + k, z//2); lef[key] = cadd(lef.get(key, ZERO), cm(v, inv[k]))
lef = {k: [2*x for x in v] for k, v in lef.items()}  # two fixed points
for k, v in lef.items(): assert all(x == 0 for x in v[1:]), ('not rational', k, v)
lef = {k: v[0] for k, v in lef.items() if v[0] != 0}
# right side
from math import gcd
sig = sig1_table(40)
def E2(M):  # E_2(M tau) coefficients through q^{NQ-1}
    c = [Fr(0)]*NQ; c[0] = Fr(1)
    for n in range(1, NQ):
        if n % M == 0: c[n] = Fr(-24*sig[n//M])
    return c
def eM(M): return [(M*x - y)/(M - 1) for x, y in zip(E2(M), E2(1))]
T = [Fr(-1, 6)*x + Fr(-1, 2)*y + Fr(5, 2)*z for x, y, z in zip(eM(2), eM(3), eM(6))]
c0, cm2 = weak(2400)
rhs = {}
for e in range(NQ):
    for j in range(-12, 13):
        D = 4*e - j*j
        v = Fr(1, 6)*c0.get(D, 0) + sum(T[t]*cm2.get(4*(e - t) - j*j, 0) for t in range(e + 1))
        if v: rhs[(e, j)] = v
ok1 = (lef == rhs)
print('(1) Lefschetz formula for 6A = (1/6)phi01 + T_6A phi_-2,1 through q^%d:' % (NQ - 1), ok1)
# ---- (2)
X = pickle.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'C6_20000.pkl'), 'rb')); C = X['C']; Dm = X['Dmax']
def c(r, k, D3): return C[(r, k)][D3 + 3]
bad2 = [(D3, n) for D3 in range(-3, 3*Dm + 1) for n, a, b in [('C01=C32', c(0, 1, D3), c(3, 2, D3)), ('C03=C30', c(0, 3, D3), c(3, 0, D3))] if a != b]
print('(2) identities for -1 <= D <= %d:' % Dm, not bad2)
# ---- (3)
DH = int(sys.argv[1]) if len(sys.argv) > 1 else 1600
def hser(a1, a3, P):  # dict t2 -> coeff, t = t2/2
    h = {}
    S = sig1_table(P + 2)
    for n in range(1, P + 1, 2):
        h[n] = h.get(n, 0) + a1*S[n]
        if 3*n <= P: h[3*n] = h.get(3*n, 0) + a3*S[n]
    return h
P = DH//2 + 4
bad3 = 0; n3 = 0
for k, (a1, a3) in [(1, (-6, 6)), (3, (-4, -12))]:
    h = hser(a1, a3, P)
    for D in range(-1, DH + 1):
        # D = 4n - j^2 with n in 1/2 + Z: 4(n - t) - j^2 = D - 2 t2
        v = sum(hv*cm2.get(D - 2*t2, 0) for t2, hv in h.items() if t2 <= D + 1)
        if v != c(3, k, 3*D): bad3 += 1
        n3 += 1
print('(3) Psi_{3,1} = H_1 phi_-2,1 and Psi_{3,3} = H_3 phi_-2,1 for -1 <= D <= %d (%d values):' % (DH, n3), bad3 == 0)
print('all integral:', all(Fr(x).denominator == 1 for key in C for x in C[key]))
