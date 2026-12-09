# Certify 2|d_h| < d_* for every charge with Dlo < D <= Dbig, 1 <= m, m <= n, 0 <= l <= m, D >= 3m^2/4 (a superset of the 2-reduced charges),
# by boxes {n1 <= n <= n2} x {l1 <= l <= l2}: U <= U(m,n1,l1;r,fam) + (n2-n1) 2 pi B(r) (U is affine, increasing in n, decreasing in l),
# and log d_* >= L(m, D_min) with D_min = max(2 m n1 - l2^2, Dlo, 3m^2/4) (L increasing in D).
import math, sys, time
from tailZ6 import U, Ubest, Y, logLower
def run(fams, Dlo, Dbig, safety=1.0, log=True):
    boxes = 0; cert = 1e9; split = 0; t0 = time.time(); fails = 0
    mmax = int(math.sqrt(4*Dbig/3)) + 1
    famuse = {f: 0 for f in fams}
    for m in range(1, mmax + 1):
        nhi = math.floor((Dbig + m*m)/(2*m))
        n1 = max(m, math.floor(Dlo/(2*m)) + 1)
        while n1 <= nhi:
            def chunk(l1, l2):
                Dmin = max(2*m*n1 - l2*l2, Dlo + 1e-9, 0.75*m*m)
                if 2*m*n1 - l1*l1 <= Dlo: Dmin = max(Dmin, Dlo + 1e-9)
                Lw = logLower(m, Dmin) - math.log(2)
                best = None
                for f, R in fams.items():
                    u, r = Ubest(m, n1, l1, f, R, it=50)
                    if best is None or u < best[0]: best = (u, r, f)
                u, r, f = best
                return Lw - u, 2*math.pi*Y(f, r)[1], f
            # skip charges with D <= Dlo entirely (all l): need 2 m n1 > Dlo, ensured by n1 start
            g, slope, f = chunk(0, m)
            if g >= safety:
                step = int((g - safety)/slope) + 1
                n2 = min(n1 + step - 1, nhi)
                cert = min(cert, g - (n2 - n1)*slope); boxes += 1; famuse[f] += 1
                n1 = n2 + 1; continue
            # split the l-range at this single n1
            stack = [(0, m)]
            while stack:
                l1, l2 = stack.pop()
                if 2*m*n1 - l2*l2 <= Dlo and 2*m*n1 - l1*l1 <= Dlo: continue
                if 2*m*n1 - l2*l2 < 0.75*m*m and 2*m*n1 - l1*l1 < 0.75*m*m: continue
                g, slope, f = chunk(l1, l2)
                if g >= safety or (l1 == l2 and g > 0):
                    cert = min(cert, g); boxes += 1; split += 1; famuse[f] += 1
                elif l1 == l2:
                    fails += 1; print('FAIL', m, n1, l1, g, flush=True)
                else:
                    mid = (l1 + l2)//2
                    stack.append((l1, mid)); stack.append((mid + 1, l2))
            n1 += 1
        if log and (m % 500 == 0 or m <= 3): print('m', m, 'boxes', boxes, 'split', split, 'certified %.3f' % cert, 'fails', fails, famuse, '%.0fs' % (time.time() - t0), flush=True)
    return boxes, split, cert, fails, famuse
if __name__ == '__main__':
    fams = {}
    args = sys.argv[1:]
    Dlo, Dbig, safety = float(args[0]), float(args[1]), float(args[2])
    for a in args[3:]:
        k, e, R = a.split(':'); fams[(float(k), float(e))] = float(R)
    b, sp, c, fl, fu = run(fams, Dlo, Dbig, safety)
    print('Dlo', Dlo, 'Dbig', Dbig, 'safety', safety, 'families', fams, 'boxes', b, 'split boxes', sp, 'certified margin', c, 'fails', fl, 'use', fu)
