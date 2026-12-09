# Constant A* of the growth lemma for the 6A twisted-twining genera phi_{(r,s)}.
#   F(tau,z) = |phi_{(r,s)}| e^{-2 pi w^2/y} at a reduced point (y >= y0 = sqrt3/2, |w| <= y/2) is at most
#   A*_r + (leading polar terms),  A*_r = sum_{(n,j) not leading polar} M_r(D) exp(-2 pi y0 [D/4 + g_j^2]),
#   M_r(D) = sum_k |C_{r,k}(D)| >= |c_{(r,s)}(n,j)| for every s,  g_j = max(|j|/2 - 1/2, 0).
# Leading polar terms: (n,j) = (0,+-1), D = -1 (untwisted, |c| = 2) and (1/6,+-1), D = -1/3 (r = 1,5, |c| = 2).
import pickle, math
import numpy as np
X = pickle.load(open('C6_20000.pkl', 'rb')); C = X['C']; Dm = X['Dmax']
y0 = math.sqrt(3)/2
def wsum(par, D):
    """sum over j = par mod 2, n = (D+j^2)/4 >= 0, excluding leading polar (D<0, |j|=1), of exp(-2 pi y0 [D/4 + g_j^2])"""
    s = 0.0
    for j in range(-60, 61):
        if (j - par) % 2: continue
        if D + j*j < 0: continue
        if D < 0 and abs(j) == 1: continue
        g = max(abs(j)/2 - 0.5, 0.0)
        e = 2*math.pi*y0*(D/4 + g*g)
        assert e >= -1e-12
        s += math.exp(-e)
    return s
def parity(D3):  # D = D3/3 = 4n - j^2 with n in Z/6: 3D = 12n - 3j^2 = j (mod 2)
    return D3 % 2
Astar = {}
for r in range(6):
    M = np.zeros(3*Dm + 4)
    for k in range(6):
        arr = C[(r, k)]
        M += np.array([abs(int(x)) for x in arr], dtype=float)
    tot = 0.0; used = 0
    for E in range(-3, 3*Dm + 1):
        m = M[E + 3]
        if m == 0: continue
        p = parity(E)
        assert p is not None, (r, E)
        D = E/3
        if 2*math.pi*y0*D/4 > 800: break
        tot += m*wsum(p, D); used += 1
    Astar[r] = tot
    print('r', r, 'A*_r (D<=20000, terms with weight > e^-800) = %.6f' % tot)
# tail: D > Dcut where the terms were dropped: |c| <= (A + 4e^pi + 4e^{pi/3}) e^{pi D/4} (Cauchy at y = 1/2),
# weight <= wsum <= 3 e^{-2 pi y0 D/4}: sum_{E} ... <= (A + 4e^pi + 4 e^{pi/3}) * 3 * sum_{D>=Dcut} 6 e^{-(2y0-1) pi D/4}  (6 labels k)
Dcut = 800*4/(2*math.pi*y0)
eps = 3*6*3*sum(math.exp(-(2*y0 - 1)*math.pi*(Dcut + i/3)/4) for i in range(0, 200000))
Amax = max(Astar.values())
A = (Amax + (4*math.exp(math.pi) + 4*math.exp(math.pi/3))*eps)/(1 - eps)
print('Dcut %.1f  eps %.3e  max_r A*_r <= %.6f' % (Dcut, eps, A))
pickle.dump(Astar, open('Astar.pkl', 'wb'))
