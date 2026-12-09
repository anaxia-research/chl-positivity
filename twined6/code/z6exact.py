# Exact twined single-centred indices of the Z2 CHL model twined by h of order 3 (<g0,h> = Z6, g = 6A).
#   Phi^h = q r s^{1/2} prod_{T in I_C0} (1 - X_T)^{E_h(T)} (1 - X_T^3)^{(E_1(T)-E_h(T))/3},  X_T = q^l s^{kappa/2} r^j
#   log Phi^h = log(prefactor) - sum_T sum_u E_{h^u}(T) X_T^u / u,  E_{h^u} = E_1 (3|u), E_h (3 not | u)
# 1/Phi^h = q^-1 r^-1 s^-1/2 (1-r^-1)^-2 * P(s,r) * exp(sum_L q^L H_L(s,r));  d_h(m,n,l) = (-1)^{l+1} sum_{j>=l+1} (j-l) G_{m+1}(n+1, j)
# mode 'h' : twined by h;  mode '1' : untwined (check against d_*).
import sys, os, pickle, json
from math import isqrt
from fractions import Fraction as Fr
from flint import fmpz_poly
from z6gen import build, E as Efun
HERE = os.path.dirname(os.path.abspath(__file__))

class Exact:
    def __init__(s, charges, mode, Dgen):
        s.mode = mode
        fn = os.path.join(HERE, 'z6gen_%d.pkl' % Dgen)
        s.T = pickle.load(open(fn, 'rb')) if os.path.exists(fn) else build(Dgen)
        if not os.path.exists(fn): pickle.dump(s.T, open(fn, 'wb'))
        s.Dgen = Dgen
        s.charges = charges
        Lmax = max(m for m, n, l in charges) + 1
        Kmax = {}
        for m, n, l in charges: Kmax[m+1] = max(Kmax.get(m+1, 0), n+1)
        s.Kcap = {}
        cur = 0
        for L in range(Lmax, -1, -1):
            cur = max(cur, Kmax.get(L, 0)); s.Kcap[L] = cur
        s.Lmax = Lmax
        K0 = s.Kcap[0]
        s.off = isqrt(2*Lmax*K0) + Lmax + K0 + 8
        s.W = 4*s.off + 1
        s.cache = {}
    def Eu(s, u, kappa, l, j):
        key = (u % 3 == 0 and s.mode == 'h' or s.mode == '1', kappa % 2, l % 2, 2*kappa*l - j*j)
        if key in s.cache: return s.cache[key]
        D = 2*kappa*l - j*j
        assert D <= s.Dgen, D
        v = Efun(s.T, 0 if key[0] else 1, kappa, l, j)
        assert v.denominator == 1, (u, kappa, l, j, v)
        s.cache[key] = int(v); return int(v)
    def poly(s, d, Kc):
        arr = [0]*((Kc+1)*s.W)
        for (K, j), v in d.items():
            if K <= Kc and -s.off <= j <= s.off: arr[K*s.W + j + s.off] += v
        return fmpz_poly(arr)
    def unpoly(s, p, Kc, shift):
        out = {}
        for i, v in enumerate(p.coeffs()):
            if v == 0: continue
            K, rem = divmod(i - (shift-1)*s.off, s.W)
            if K > Kc: break
            j = rem - s.off
            if -s.off <= j <= s.off: out[(K, j)] = int(v)
        return out
    def run(s):
        Lmax = s.Lmax
        LH = {}
        for L in range(1, Lmax+1):
            Kc = s.Kcap[L]
            d = {}
            for u in range(1, L+1):
                if L % u: continue
                l = L//u
                for kappa in range(0, Kc//u + 1):
                    jm = isqrt(2*l*kappa + 1)
                    for j in range(-jm, jm+1):
                        e = s.Eu(u, kappa, l, j)
                        if e: d[(u*kappa, u*j)] = d.get((u*kappa, u*j), 0) + (L//u)*e
            LH[L] = d
        Ex = {0: {(0, 0): 1}}
        for L in range(1, Lmax+1):
            Kc = s.Kcap[L]
            acc = fmpz_poly([])
            for k in range(1, L+1):
                acc += s.poly(LH[k], Kc)*s.poly(Ex[L-k], Kc)
            d = s.unpoly(acc, Kc, 2)
            for key in d:
                assert d[key] % L == 0
                d[key] //= L
            Ex[L] = {k: v for k, v in d.items() if v}
            print('L', L, 'terms', len(Ex[L]), file=sys.stderr, flush=True)
        # P(s,r): factors with l = 0, kappa >= 1 (|j| <= 1), exp of sum_u E_{h^u}(0,kappa,j) x^{u kappa} r^{u j}/u
        Kc = s.Kcap[0]
        logP = {}
        for kappa in range(1, Kc+1):
            for j in (-1, 0, 1):
                for u in range(1, Kc//kappa + 1):
                    e = s.Eu(u, kappa, 0, j)
                    if e: logP[(u*kappa, u*j)] = logP.get((u*kappa, u*j), 0) + Fr(e, u)
        # exp in the s-variable: P = sum_K P_K(r), K P_K = sum_k k logP_k P_{K-k}
        rows = {0: {0: 1}}
        byK = {}
        for (K, j), v in logP.items(): byK.setdefault(K, {})[j] = v
        for K in range(1, Kc+1):
            acc = {}
            for k in range(1, K+1):
                a = byK.get(k)
                if not a: continue
                for j1, v1 in a.items():
                    for j2, v2 in rows[K-k].items():
                        acc[j1+j2] = acc.get(j1+j2, 0) + k*v1*v2
            rows[K] = {j: v/K for j, v in acc.items() if v}
            for j, v in rows[K].items(): assert Fr(v).denominator == 1
        P = {(K, j): int(v) for K, r in rows.items() for j, v in r.items()}
        s.G = {}
        for L in range(1, Lmax+1):
            Kc = s.Kcap[L]
            s.G[L] = s.unpoly(s.poly(Ex[L], Kc)*s.poly(P, Kc), Kc, 2)
    def d(s, m, n, l):
        if not hasattr(s, 'idx'): s.idx = {}
        L = m+1
        if L not in s.idx:
            byK = {}
            for (K, j), v in s.G[L].items(): byK.setdefault(K, []).append((j, v))
            s.idx[L] = byK
        tot = 0
        for j, v in s.idx[L].get(n+1, ()):
            if j >= l+1: tot += (j-l)*v
        return (-1)**(l+1)*tot

if __name__ == '__main__':
    mode, Dmax = sys.argv[1], int(sys.argv[2])
    src = sys.argv[3]
    data = json.load(open(src))
    rows = [r for r in data if int(r[3]) <= Dmax]
    charges = [(r[0], r[1], r[2]) for r in rows]
    Dgen = max(2*(m+1)*(n+1) + 2 for m, n, l in charges)
    Dgen = ((Dgen + 99)//100)*100
    X = Exact(charges, mode, Dgen); X.run()
    out = []
    bad = 0
    for r in rows:
        m, n, l, D, ds = r[0], r[1], r[2], int(r[3]), r[4]
        v = X.d(m, n, l)
        out.append([m, n, l, D, ds, v])
        if mode == '1' and v != ds: bad += 1
    json.dump(out, open(os.path.join(HERE, 'z6_%s_%d.json' % (mode, Dmax)), 'w'))
    print('charges', len(out), 'mismatch(untwined check)' if mode == '1' else '', bad if mode == '1' else '')
    if mode == 'h':
        nz = [o for o in out if o[5]]
        worst = max(out, key=lambda o: abs(o[5])/o[4])
        print('nonzero', len(nz), 'max |d_h|/d* =', abs(worst[5])/worst[4], 'at', worst)
        print('S_j>0 for all:', all(o[4] > 2*abs(o[5]) for o in out), ' congruence d* = d_h mod 3:', all((o[4]-o[5]) % 3 == 0 for o in out))
        for o in out[:12]: print(o)
