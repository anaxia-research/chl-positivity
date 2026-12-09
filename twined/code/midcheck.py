# 400 < D <= D0: exact d_* (Part I sweep) against the Cauchy bound for the twined index: need d_* > (N-1)|d_g|.
# Usage: python3 midcheck.py N sweep.json D0   (N = 2: D0 = 800, Rmax = 1.23;  N = 3: D0 = 2500, Rmax = 2.08)
import json, math, sys
from fractions import Fraction
from boxcheck import Sopt
from tailG import U
N = int(sys.argv[1]); D0 = int(sys.argv[3])
kappa, eps = 1.3, 0.15; Rmax = {2: 1.23, 3: 2.08}[N]
S = json.load(open(sys.argv[2]))
worst = (1e9, None); cnt = 0; bad = 0
for m, n, l, D, d in S:
    D = Fraction(D)
    if not (400 < D <= D0): continue
    if d <= 0: bad += 1; continue
    r = Sopt(N, m, n, l, kappa, eps, Rmax)
    g = math.log(d) - math.log(N - 1) - U(N, m, n, l, kappa, eps, Rmax, r)
    cnt += 1
    if g < worst[0]: worst = (g, (m, n, l, float(D)))
    if g <= 0: bad += 1; print('FAIL', m, n, l, g)
print('N', N, 'charges', cnt, 'bad', bad, 'worst log-margin', worst)
