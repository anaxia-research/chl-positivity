# Symmetries of order three in the Z2 CHL model

Code and logs for the section on symmetries of order three in the Z2 CHL model. Here g0 is the involution of class 2A that defines the orbifold, h is a symplectic automorphism of order 3 commuting with g0, and g = g0 h has class 6A. The h-twined index d_h is computed from Sen's product formula. Its exponents come from the 6A twisted-twining elliptic genera of K3.

The scripts check three things for every 2-reduced charge:

- the sector indices S_j = (d_* + 2 Re(w^{-j}) d_h)/3 are positive;
- they are integers, that is, d_* = d_h (mod 3);
- together with the sign of g0, they give positive integer indices on every joint eigenspace of <g0, h> = Z6.

The untwined indices d_* come from `../allcharges/` (`allcharges/code/sweep_2_1600_0.json`).

## Code

`code/` holds the exact engine:

| file | what it does |
|---|---|
| `weak.py`, `genera.py`, `genera68.py`, `genera68tw.py` | the weak Jacobi forms and the twisted-twining genera phi_{(r,s)} of class 6A with their eigen-projections C_{r,k}(D); `python3 genera68tw.py 6 20000` writes `gen_N6_20000.pkl` |
| `z6gen.py` | the exponents E_h, E_1 of the h-twined product; `python3 z6gen.py 900` writes `z6gen_900.pkl` |
| `z6exact.py` | exact expansion of 1/Phi^h in the chamber C_0 and the twined index d_h, in integer arithmetic; mode `h` (twined) or `1` (untwined, checked against d_*) |
| `exchcheck.py` | the exchange symmetry of the exponents between the classes (kappa, l) = (even, odd) and (odd, even) |

`cert/` holds the certificates:

| file | what it does |
|---|---|
| `mkC.py` | extracts C_{r,k}(D), D <= 20000, from `gen_N6_20000.pkl` into `C6_20000.pkl` and checks integrality |
| `sturm.py` | the exact identities behind the integrality lemma: the Lefschetz formula for 6A, the coincidences C_{0,1} = C_{3,2} and C_{0,3} = C_{3,0}, and the closed forms of the two sectors twisted by g^3 (Sturm bounds on Gamma_0(6) and Gamma(6)) |
| `ident.py` | the same identities for -1 <= D <= 20000, and every exponent used by the exact engine against the table |
| `growthA.py` | the constant A* of the growth lemma |
| `expo.py` | the exponents E_h, B of every factor and the bounds of the growth lemma (A = 36.3) |
| `rsupZ6.py` | the uniform bound R_h for the remainder over every cell of the family Y(r) |
| `tailZ6.py` | the upper bound U_h(m, n, l; r) for log abs(d_h) and the lower bound for log d_* |
| `boxZ6.py` | box certification for 1600 < D <= 1e8 |
| `tailcheckZ6.py` | constants of the closed-form estimate for D > 1e8 |
| `redcheck.py` | enumerates every 2-reduced charge with D <= 1600 and compares with the exact sweep |

## Running

Requirements: Python 3.10 or newer, numpy and python-flint.

```
cd code
python3 genera68tw.py 6 20000
python3 z6gen.py 900
python3 z6exact.py 1 60 ../../allcharges/code/sweep_2_1600_0.json
python3 z6exact.py h 1600 ../../allcharges/code/sweep_2_1600_0.json
python3 exchcheck.py 900
cd ../cert
python3 mkC.py ../code/gen_N6_20000.pkl
python3 sturm.py 1600
python3 ident.py
python3 growthA.py
python3 expo.py
python3 rsupZ6.py 1.3 0.15
python3 rsupZ6.py 1.3 0.5
python3 boxZ6.py 1600 1e8 2.5 1.3:0.15:1.78 1.3:0.5:1.93
python3 tailcheckZ6.py 1.78
python3 redcheck.py ../data/z6_h_1600.json 1600
```

The pickles are recreated by the first steps and are not included.

## Logs

| log | result |
|---|---|
| `exact_1_60.log` | untwined check: 182 charges with D <= 60, no mismatch with d_* |
| `exact_h_1600.log` | every 2-reduced charge with D <= 1600 (19,530 charges): 2 abs(d_h) < d_* and d_* = d_h (mod 3) for all; max abs(d_h)/d_* = 1/24 at (Q^2, P^2, Q.P) = (1, 2, 1) |
| `redcheck.log` | the 19,530 charges are exactly the 2-reduced charges with D <= 1600 |
| `sturm.log` | the three exact identities, all integral |
| `ident.log` | identities for -1 <= D <= 20000, 27,470 exponent checks, no mismatch |
| `exchcheck.log` | 1,780 checks, no failure |
| `growthA.log` | A* <= 36.290781 (used: 36.3) |
| `expo.log` | the growth bounds hold for every exponent with D <= 20000 |
| `rsup_1.3_0.15.log`, `rsup_1.3_0.5.log` | R_h <= 1.778759 and 1.929712 on every cell (used: 1.78, 1.93) |
| `boxZ6_1600_1e8.log` | 1600 < D <= 1e8: 46,966 boxes (94 of them pieces of an l-range), certified margin >= 2.5, no failure |
| `tailcheckZ6.log` | D > 1e8: theta 0.956, positivity margin above 1239 at D = 1e8, increasing with D |

`data/z6_h_1600.json`: entries `[m, n, l, D, d_*, d_h]` for every 2-reduced charge with D <= 1600. `data/z6_1_60.json`: the untwined check.
