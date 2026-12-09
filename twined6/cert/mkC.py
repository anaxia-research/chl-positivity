# Extract the eigen-projected coefficients C_{r,k}(D) of the 6A twisted-twining genera (exact, D <= 20000)
# into float/int arrays indexed by E = 3D + 3, and check integrality.
import pickle, sys, numpy as np
from fractions import Fraction as Fr
src = sys.argv[1]
G = pickle.load(open(src, 'rb'))
C = G['C']; Dmax = G['Dmax']
Emax = 3*Dmax
out = {}
nonint = 0
for (r, k), tab in C.items():
    arr = np.zeros(Emax + 4, dtype=object)
    for E, v in tab.items():
        if E < -3 or E > Emax: continue
        if Fr(v).denominator != 1: nonint += 1
        arr[E + 3] = int(v) if Fr(v).denominator == 1 else Fr(v)
    out[(r, k)] = arr
print('labels', len(out), 'Dmax', Dmax, 'non-integral entries', nonint)
pickle.dump({'Dmax': Dmax, 'C': out}, open('C6_%d.pkl' % Dmax, 'wb'))
# polar entries
for (r, k), arr in sorted(out.items()):
    pol = [((E - 3)/3, arr[E]) for E in range(0, 3) if arr[E] != 0]
    if pol: print('polar', (r, k), pol)
