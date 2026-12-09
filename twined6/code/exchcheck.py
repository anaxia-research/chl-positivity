# exchange identity: E_h(kappa even, l odd) == E_h(kappa odd, l even) at every Delta; same for E_1
import pickle, sys
from fractions import Fraction as Fr
from z6gen import E
T = pickle.load(open('z6gen_%s.pkl' % sys.argv[1], 'rb'))
Dmax = int(sys.argv[1])
bad = 0; n = 0
for u in (0, 1):
    for D in range(-1, Dmax - 10):
        # realise D = 2 kappa l - j^2 with (kappa even, l odd) and (kappa odd, l even)
        for j in range(0, 4):
            if (D + j*j) % 4: continue
            kl = (D + j*j)//2      # kappa*l, even
            if kl < 0: continue
            a = E(T, u, 2, kl//2, j) if kl//2 % 2 == 1 else None   # kappa=2, l = kl/2 must be odd
            b = E(T, u, 1, kl, j)                                    # kappa=1, l = kl (even)
            c = E(T, u, kl, 1, j) if kl % 2 == 0 and kl > 0 else None  # kappa = kl even, l = 1 odd
            if c is not None:
                n += 1
                if c != b: bad += 1; print('mismatch', u, D, j, c, b)
print('checked', n, 'bad', bad)
