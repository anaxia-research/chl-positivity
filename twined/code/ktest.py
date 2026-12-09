import sys, math
from fractions import Fraction as Fr
sys.path[:0] = ['.', '../../code']
from chl import CHL
from cD import build
N = int(sys.argv[1]); B = int(sys.argv[2])
C = CHL(N, B+2, B+2)
cN = build(N, (B*B)//N + 4)
chi = 24//(N+1)
def cg(D):
    if D < -1 or D % 4 in (1, 2): return Fr(0)
    b = D % 2; n = (D + b)//4
    return Fr(chi, 12)*C.Phi01.get((N*n, b), 0) + Fr(2*N, N+1)*C.H.get((N*n, b), 0)
def Dof(k, l, j): return Fr(4*k*l, N) - j*j
bad = 0; cnt = 0
for kp in range(0, B//N + 1):
    for lp in range(0, B//N + 1):
        k, l = N*kp, N*lp
        if k == 0 and l == 0: continue
        jm = int(math.isqrt(4*k*l//N + 1)) + 1
        for j in range(-jm, jm+1):
            D = Dof(k, l, j)
            if D < -1: continue
            D = int(D)
            lhs = Fr(cN.get(D, 0)) if D >= -1 else Fr(0)
            rhs = cg(D)
            if j % N == 0:
                V = (k//N, l//N, j//N)
                inM = V[0] % N == 0 and V[1] % N == 0
                rhs += (Fr(C.E(*V)) - (cg(int(Dof(*V))) if inM else 0))/N
            cnt += 1
            if lhs != rhs:
                bad += 1
                if bad < 10: print('BAD', (k, l, j), D, lhs, rhs)
print('N', N, 'checked', cnt, 'bad', bad)
print('c_N(D) vs c_g(D):', [(D, cN.get(D, 0), cg(D)) for D in range(-1, 25) if cN.get(D, 0) or cg(D)])
