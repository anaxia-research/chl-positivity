import pickle, sys
from fractions import Fraction as Fr
sys.path.insert(0, '../code')
from z6gen import E as Efun
X = pickle.load(open('C6_20000.pkl', 'rb')); C = X['C']; Dm = X['Dmax']
def c(r, k, D): return C[(r, k)][3*D + 3]
bad = {}
for D in range(-1, Dm + 1):
    for name, a, b in [('C01=C32', c(0,1,D), c(3,2,D)), ('C03=C30', c(0,3,D), c(3,0,D)), ('C02=C04', c(0,2,D), c(0,4,D)),
                       ('C32=C34', c(3,2,D), c(3,4,D)), ('C01=C05', c(0,1,D), c(0,5,D)), ('C31=C35', c(3,1,D), c(3,5,D))]:
        if a != b: bad.setdefault(name, []).append(D)
print({k: (len(v), v[:5]) for k, v in bad.items()} or 'all identities hold for -1 <= D <=', Dm)
# compare with the genus tables used by the exact engine
T = pickle.load(open('../code/z6gen_900.pkl', 'rb'))
mm = 0; n = 0
for kap in range(0, 30):
    for l in range(0, 30):
        for j in range(-40, 41):
            D = 2*kap*l - j*j
            if D < -1 or D > 800: continue
            if kap == 0 and l == 0: continue
            r = 3*(kap % 2)
            if l % 2 == 0: eh, b = c(r,0,D) - c(r,2,D), c(r,2,D)
            else: eh, b = c(r,3,D) - c(r,1,D), c(r,1,D)
            e1 = Efun(T, 0, kap, l, j); ehh = Efun(T, 1, kap, l, j)
            n += 1
            if ehh != eh or (e1 - ehh)/3 != b: mm += 1
print('factor checks', n, 'mismatches', mm)
