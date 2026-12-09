# Exponents of the h-twined Z2 CHL product, h of order 3 commuting with g0 (2A), <g0,h> = <g>, g = 6A, g0 = g^3, h = g^2.
#   F^{(r,s)}_{h^u} = (1/2) phi_{(3r, 3s + 2u)}   (u = 0: untwined CHL genera)
#   E_u(kappa,l,j) = sum_{s=0,1} (-1)^{s l} coeff of q^{kappa l/2} y^j in F^{(r,s)}_{h^u},  r = kappa mod 2
# Each phi_{(a,b)} = A phi01 + h(tau) phi_{-2,1}; coefficients depend on Delta = 4n - j^2 only (class fixed by Delta mod 4).
import sys, os, pickle
import numpy as np
from fractions import Fraction as Fr
from genera import sig1_table, weak, Series, form_table
from genera68tw import h_sector, cyclo_reduce
HERE = os.path.dirname(os.path.abspath(__file__))

def genus_table(a, b, Dmax, c0, cm2):
    """dict Delta(Fraction) -> Fraction for phi_{(a,b)}, g = 6A, restricted to n in (1/2)Z."""
    N = 6
    P = N*(Dmax//4 + 3)
    S1 = sig1_table(P + 2)
    A, num, den, info = h_sector(N, a, b, P, S1)
    R, ph = cyclo_reduce(N)
    red = [sum(num[j]*R[j][i] for j in range(N)) for i in range(ph)]
    assert not any(red[1]), ('not rational', a, b)
    hv = [Fr(int(red[0][u]), den) for u in range(P)]
    h = Series(N, P, hv)
    tab = form_table(A, h, N, 3, Dmax, c0, cm2)
    out = {}
    for (E, v), val in tab.items():
        D = Fr(E, 3)
        if v % 3: 
            if val: out.setdefault(('frac', D), val)
            continue
        out[D] = val
    return out, info

def build(Dmax):
    c0, cm2 = weak(2400 if Dmax <= 2400 else Dmax)
    T = {}
    for u in (0, 1):
        for r in (0, 1):
            for s in (0, 1):
                T[(u, r, s)], info = genus_table((3*r) % 6, (3*s + 2*u) % 6, Dmax, c0, cm2)
                print('u,r,s', u, r, s, 'phi_(%d,%d)' % ((3*r) % 6, (3*s + 2*u) % 6), info, file=sys.stderr)
    return T

def E(T, u, kappa, l, j):
    r = kappa % 2
    D = 2*kappa*l - j*j
    tot = Fr(0)
    for s in (0, 1):
        tot += (-1)**(s*l) * T[(u, r, s)].get(Fr(D), Fr(0)) / 2
    return tot

if __name__ == '__main__':
    Dmax = int(sys.argv[1])
    T = build(Dmax)
    pickle.dump(T, open(os.path.join(HERE, 'z6gen_%d.pkl' % Dmax), 'wb'))
    for key in sorted(T):
        fr = [k for k in T[key] if isinstance(k, tuple)]
        pol = sorted((k, v) for k, v in T[key].items() if not isinstance(k, tuple) and k < 0 and v)
        nonint = [k for k, v in T[key].items() if not isinstance(k, tuple) and Fr(v).denominator != 1]
        print(key, 'polar', pol, 'first', sorted((k, v) for k, v in T[key].items() if not isinstance(k, tuple) and 0 <= k <= 6 and v), 'nonint', len(nonint), 'other classes', len(fr))
