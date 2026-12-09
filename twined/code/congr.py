# Congruence d_* = d_{*,g} (mod N) on every reduced charge of data/tw_N_400.json,
# equivalently: every sector index S_j = (1/N) sum_k w^{-jk} d_{*,g^k} is an integer.
# For N = 2 also the stronger congruence d_* = d_{*,g} (mod 8) of Theorem H(iv) / Theorem 35.7, and its sharpness:
# the charges with d_* - d_{*,g} = 8 (mod 16).  Rows: (Q^2, P^2/2, Q.P, D, d_*, d_{*,g}).
import json, sys
for N in (2, 3):
    rows = json.load(open(f'../data/tw_{N}_400.json'))
    bad = [r for r in rows if (int(r[4]) - int(r[5])) % N]
    print('N', N, 'charges', len(rows), 'congruence failures', len(bad))
rows = json.load(open('../data/tw_2_400.json'))
bad8 = [r for r in rows if (int(r[4]) - int(r[5])) % 8]
odd16 = [r for r in rows if (int(r[4]) - int(r[5])) % 16 == 8]
print('N 2 charges', len(rows), 'failures of d_* = d_{*,g} (mod 8):', len(bad8))
print('N 2 charges with d_* - d_{*,g} = 8 (mod 16):', len(odd16))
ex = min(odd16, key=lambda r: int(r[3]))
print('first such charge: (Q^2, P^2, Q.P) =', (ex[0], 2*ex[1], ex[2]), 'D =', ex[3], 'd_* =', ex[4], 'd_*g =', ex[5])
