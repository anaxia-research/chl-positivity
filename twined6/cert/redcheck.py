# Enumerate all 2-reduced charges (m,n,l) with 0 < D = 2mn - l^2 <= Dmax and compare with the charge list of the exact sweep.
import json, sys, math
from math import gcd
Dmax = int(sys.argv[2]); sw = json.load(open(sys.argv[1]))
S = set((r[0], r[1], r[2]) for r in sw if int(r[3]) <= Dmax)
def reduced(m, n, l):
    # m a^2 + 2 l a b + 2 n b^2 >= m for coprime (a,b), b != 0, a odd; the form is positive definite, so a finite search suffices
    D = 2*m*n - l*l
    # f(a,b) >= (D/(2n)) b^2 ... bound |b| by f >= D b^2/(2n)*... use f(a,b) >= (D/n) b^2 / 2? f = 2n(b + l a/(2n))^2 + (m - l^2/(2n)) a^2 = 2n(...)^2 + D a^2/(2n)
    # so f < m forces a^2 < 2nm/D and then b in a bounded window
    amax = int(math.isqrt(2*n*m//D + 1)) + 1
    for a in range(-amax, amax + 1):
        if a % 2 == 0: continue
        if D*a*a >= 2*n*m: continue
        c = -l*a/(2*n); w = math.sqrt(max(0.0, (m - D*a*a/(2*n))/(2*n))) + 1
        for b in range(int(math.floor(c - w)), int(math.ceil(c + w)) + 1):
            if b == 0 or gcd(a, b) != 1: continue
            if m*a*a + 2*l*a*b + 2*n*b*b < m: return False
    return True
T = set()
for m in range(1, int(math.isqrt(4*Dmax//3)) + 2):
    for n in range(m, (Dmax + m*m)//(2*m) + 1):
        for l in range(0, m + 1):
            D = 2*m*n - l*l
            if 0 < D <= Dmax and reduced(m, n, l): T.add((m, n, l))
print('enumerated', len(T), 'sweep', len(S), 'missing from sweep', len(T - S), 'extra in sweep', len(S - T))
