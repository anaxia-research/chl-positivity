import sys, math
from fractions import Fraction as Fr
sys.path[:0] = ['.', '../../code']
from chl import CHL
from cD import build
N = int(sys.argv[1]); B = int(sys.argv[2])
X = B; M = B
C = CHL(N, X+2, M+2)
cN = build(N, (4*B*B)//(4*N) + 4)   # c_N(Delta), Delta = 4 N n m - l^2 in twined units
def cnD(D):  # D is CHL discriminant 4 kappa l / N - j^2 ; twined Delta = same
    return cN.get(D, 0) if D >= -1 else 0
def Dof(k, l, j): return Fr(4*k*l, N) - j*j
def inM(k, l, j): return k % N == 0 and l % N == 0
Ecache = {}
def E(k, l, j):
    key = (k, l, j)
    if key not in Ecache: Ecache[key] = Fr(C.E(k, l, j))
    return Ecache[key]
F = {}
def Fof(k, l, j):
    key = (k, l, j)
    if key in F: return F[key]
    g = math.gcd(math.gcd(k, l), abs(j)) if (k or l or j) else 0
    tot = Fr(0)
    for d in range(1, g+1):
        if g % d: continue
        V = (k//d, l//d, j//d)
        D = Dof(*V)
        if inM(*V) and D.denominator == 1:
            tot += Fr(cnD(int(D)), d)
        if d > 1:
            if d % N == 0: tot -= E(*V)/d
            else: tot -= Fof(*V)/d
    F[key] = tot
    return tot
bad = []; cnt = 0
for k in range(0, B+1):
    for l in range(0, B+1):
        if k == 0 and l == 0: continue
        jm = int(math.isqrt(4*k*l//N + 1)) + 1
        for j in range(-jm, jm+1):
            D = Dof(k, l, j)
            if D < -1: continue
            f = Fof(k, l, j); e = E(k, l, j); cnt += 1
            if f.denominator != 1 or (e - f) % N != 0:
                bad.append((k, l, j, D, e, f))
print('N', N, 'B', B, 'checked', cnt, 'bad', len(bad)); print(bad[:20])
# show a few values
for key in [(1,1,0),(1,1,1),(2,1,0),(2,2,0),(2,2,1),(3,1,1),(N,N,0),(N,N,1),(N,1,0),(1,N,0)]:
    if key in F: print(key, 'D', Dof(*key), 'E', E(*key), 'F', F[key])
