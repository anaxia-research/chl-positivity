# Upper bound U for log|d_h| (h-twined Z2 CHL, h of order 3) along the families Y(r) of rsupZ6, and the lower bound for log d*.
#   log|d_h(m,n,l)| <= 2 pi ((m+1) A + (n+1) B - (l+1) v) + 2 lam(e^{-2 pi v}) + Cusp(2 pi A, 2 pi v) + Cusp(2 pi B, 2 pi v) + Rmax
#   Cusp(a,w) <= 2 S(a) + 2 S(2a) + 2 S(3a) + 2 S(6a) + 2 lam(e^{-(2a - w)}),   S(x) = sum_k lam(e^{-kx})
import math
import numpy as np
from rsupZ6 import params
def _Ssum(x):  # sum_{k>=1} -log(1-e^{-kx}) for x >= 2 pi, terms until e^{-kx} < 1e-18 (tail < 2e-18)
    t = 0.0; k = 1
    while True:
        y = math.exp(-k*x)
        if y < 1e-18: return t + 2*y/(1 - math.exp(-x))
        t += -math.log1p(-y); k += 1
def S(x):
    if x < 2*math.pi:
        return math.pi**2/(6*x) - x/24 + 0.5*math.log(x/(2*math.pi)) + _Ssum(4*math.pi**2/x)
    return _Ssum(x)
def lam(y): return -math.log1p(-y)
def cusp(a, w):
    return 2*(S(a) + S(2*a) + S(3*a) + S(6*a)) + 2*lam(math.exp(-(2*a - w)))
def Y(fam, r):
    kappa0, eps = fam
    P, s = params(kappa0, eps)
    A = s*math.sqrt(r); B = s/math.sqrt(r); v = eps*s*min(math.sqrt(r), 1/math.sqrt(r))
    return A, B, v
def U(m, n, l, fam, Rmax, r):
    A, B, v = Y(fam, r)
    lin = 2*math.pi*((m + 1)*A + (n + 1)*B - (l + 1)*v)
    return lin + 2*lam(math.exp(-2*math.pi*v)) + cusp(2*math.pi*A, 2*math.pi*v) + cusp(2*math.pi*B, 2*math.pi*v) + Rmax
def Ubest(m, n, l, fam, Rmax, it=70):
    a, b = -30.0, 30.0
    f = lambda u: U(m, n, l, fam, Rmax, math.exp(u))
    for _ in range(it):
        c = a + (b - a)*0.382; d = a + (b - a)*0.618
        if f(c) < f(d): b = d
        else: a = c
    u = (a + b)/2
    return f(u), math.exp(u)
CM = 0.19; K = 6; NU = K + 1.5
def logLower(m, D):
    t0 = m*m + 4*m; X = math.pi*math.sqrt(D*t0)/m
    return math.log(CM*0.44) + X - 0.5*math.log(2*math.pi*X) + math.log(2*math.pi*(m + 2)/(2**((K + 4)/2)*math.sqrt(2*m))) + (NU/2)*math.log(t0/D)
