# Rigorous uniform bound for the remainder R(Y(r)) of the h-twined Z2 CHL product over r-cells [r1,r2].
#   Y(r): A = s sqrt r, B = s/sqrt r (coefficients of l and kappa), v = eps s min(sqrt r, 1/sqrt r), s = sqrt(P/2),
#   P = kappa0/(12 (1 - eps^2/2)),  so det Y = 2AB - v^2 >= kappa0/12.
#   R(Y) = sum_{kappa,l>=1} sum_j |E_h| mu(e^{-2 pi L}) + |B| mu(e^{-6 pi L}),  L = l A + kappa B - j v,  D = 2 kappa l - j^2 >= -1,
#   mu = lambda (-log(1-x)) for positive exponents, log(1+x) for negative ones (lambda for D > 20000, sign unknown).
# Pairs (kappa,l) with crude bound g > -G are summed exactly over j; the rest are bounded by e^{-G/2} e^{g/2};
# pairs with kappa l > K by the envelope. Float64, all terms positive; result enlarged by 1e-9 relative + 1e-12.
import math, sys, numpy as np
from expo import tables, logEhbound, logBbound, ACONST
def lam(x): return -np.log1p(-x)
def vrange(s, eps, r1, r2):
    f = lambda r: eps*s*min(math.sqrt(r), 1/math.sqrt(r)) if r < math.inf else 0.0
    vmax = f(1.0) if r1 <= 1.0 <= r2 else max(f(r1), f(r2))
    vmin = min(f(r1), f(r2) if r2 < math.inf else 0.0) if r1 > 0 else 0.0
    return vmin, vmax
def params(kappa0, eps):
    P = kappa0/(12*(1 - eps*eps/2)); s = math.sqrt(P/2)
    return P, s
def Rsup(kappa0, eps, r1, r2, G=60.0, K=None):
    Eh, B, Dt = tables()
    P, s = params(kappa0, eps)
    vmin, vmax = vrange(s, eps, r1, r2)
    b1 = math.sqrt(1/3 + 4*vmax*vmax); d1 = 2*math.sqrt(P) - b1
    b3 = math.sqrt(1 + 36*vmax*vmax); d3 = 6*math.sqrt(P) - b3
    assert d1 > 0 and d3 > 0
    cE = 8 + ACONST; cB = (12 + 2*ACONST)/3
    def env(k):
        return np.log(2*(2*np.sqrt(2*k + 1) + 1)) + np.logaddexp(math.log(cE) - math.pi*d1*np.sqrt(2*k), math.log(cB) - math.pi*d3*np.sqrt(2*k))
    if K is None:
        K = 1
        while env(float(K)) + 0.5*math.log(K) > -G - 10: K *= 2
        K *= 4
    R = 0.0; low = 0.0; nsum = 0
    for l in range(1, K + 1):
        M = K//l
        ka = np.arange(1, M + 1, dtype=float)
        rc = np.clip(ka/l, r1, r2)
        if r2 == math.inf: rc = np.maximum(ka/l, r1)
        h = s*(l*np.sqrt(rc) + ka/np.sqrt(rc))
        k = ka*l
        g = np.log(2*(2*np.sqrt(2*k + 1) + 1)) + np.logaddexp(math.log(cE) + math.pi*b1*np.sqrt(2*k) - 2*math.pi*h,
                                                             math.log(cB) + math.pi*b3*np.sqrt(2*k) - 6*math.pi*h)
        lo = g <= -G
        low += float(np.exp(g[lo]/2).sum())
        sel = np.nonzero(~lo)[0]
        if not sel.size: continue
        nsum += sel.size
        kas = (sel + 1).astype(np.int64); hs = h[sel]
        Jm = np.array([math.isqrt(int(2*kv*l + 1)) for kv in kas], dtype=np.int64)
        cnt = 2*Jm + 1
        kk = np.repeat(kas, cnt); H = np.repeat(hs, cnt)
        starts = np.cumsum(cnt) - cnt
        j = np.arange(cnt.sum()) - np.repeat(starts, cnt) - np.repeat(Jm, cnt)
        D = 2*kk*l - j*j
        ok = D >= -1
        kk = kk[ok]; j = j[ok]; D = D[ok]; H = H[ok]
        L = H - np.where(j > 0, j*vmax, j*vmin)
        assert np.all(L > 0)
        cls = 2*(kk % 2) + (l % 2)
        inT = D <= Dt
        Dc = np.minimum(D, Dt) + 1
        eh = np.zeros(len(D)); bb = np.zeros(len(D))
        for c in range(4):
            m = cls == c
            if m.any():
                eh[m] = Eh[c][Dc[m]]; bb[m] = B[c][Dc[m]]
        with np.errstate(divide='ignore'):
            lc1 = np.log(np.abs(eh)); lc3 = np.log(np.abs(bb))
        big = ~inT
        if big.any():
            lc1[big] = logEhbound(D[big]); lc3[big] = logBbound(D[big]); eh[big] = 1.0; bb[big] = 1.0
        e1 = 2*math.pi*L; e3 = 6*math.pi*L
        def lmu(e, pos):
            x = np.exp(-np.minimum(e, 25.0))
            v = np.where(pos, lam(x), np.log1p(x))
            return np.where(e < 25.0, np.log(v), -e + 1e-10)
        t1 = np.exp(lc1 + lmu(e1, eh >= 0))
        t3 = np.exp(lc3 + lmu(e3, bb >= 0))
        R += float(t1.sum() + t3.sum())
    lowb = math.exp(-G/2)*low
    kf = np.arange(K + 1, K + 4000001, dtype=float)
    far = float((2*np.sqrt(kf)*np.exp(env(kf))).sum())
    assert env(K + 4e6) + math.log(K + 4e6) < -300
    tot = (R + lowb + far)*(1 + 1e-9) + 1e-12
    return tot, dict(K=K, d1=round(d1, 5), d3=round(d3, 5), vmax=round(vmax, 5), summed=nsum, R=R, low=lowb, far=far)
if __name__ == '__main__':
    kappa0 = float(sys.argv[1]); eps = float(sys.argv[2])
    P, s = params(kappa0, eps)
    edges = [0.0] + [math.exp(x/8) for x in range(-40, 41)] + [math.inf]
    worst = 0; wcell = None
    for r1, r2 in zip(edges, edges[1:]):
        Rv, info = Rsup(kappa0, eps, max(r1, 1e-12), r2)
        if Rv > worst: worst, wcell = Rv, (r1, r2)
        print('cell [%.4g,%.4g] R<=%.4f' % (r1, r2, Rv), info, flush=True)
    print('kappa0', kappa0, 'eps', eps, 'P', P, 's', s, 'Rmax over all r %.6f' % worst, 'at', wcell)
