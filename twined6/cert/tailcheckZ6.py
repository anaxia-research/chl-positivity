# Constants of the closed-form estimate for D > 1e8 (h-twined Z2 CHL, h of order 3), family kappa0 = 1.3, eps = 0.15.
#   log|d_h| <= 4 pi s sqrt((m+1+alpha)(n+1+alpha)) + 3 log(D+1) + b,  alpha = 1/(3P),  b = 6 log(1+K) + Rmax
#   L(m,D) >= X - (nu/2 + 1/4) log D + gamma,  X = pi sqrt(D (1+4/m)) >= pi sqrt D
import math, sys
Rmax = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0
kappa0, eps = 1.3, 0.15
P = kappa0/(12*(1 - eps*eps/2)); s = math.sqrt(P/2); al = 1/(3*P)
assert 1 + al > 4
K = math.sqrt((2 + al)/2)/(2*math.pi*eps*s); b = 6*math.log(1 + K) + Rmax
th2a = 8*P*(101 + al)/104*(101 + al)/100
th2b = 4*P/(1 - 1e-4)*(2 + al)/5*1.00001
th = math.sqrt(max(th2a, th2b))
k = 6; nu = k + 1.5; cm = 0.19
g = math.log(0.44*cm) + math.log(4*math.pi/2**((k + 4)/2)) - 0.5*math.log(2*math.pi**2*math.sqrt(5)) + nu/2*math.log(5)
thZ = 0.956; assert th <= thZ
D = 1e8
first = (1 - thZ)*math.pi*math.sqrt(D) - (nu/2 + 13/4)*math.log(D + 1) - b + g - math.log(2)
pw = 0.97
second = (pw - thZ)*math.pi*math.sqrt(D) - (3 + pw*(nu/2 + 0.25))*math.log(D + 1) - b + pw*g
print('P %.7f s %.7f alpha %.4f K %.4f b %.4f (Rmax %.4f)' % (P, s, al, K, b, Rmax))
print('Theta^2: m>=100 %.5f, m<=99 %.5f -> Theta %.5f <= theta %.3f' % (th2a, th2b, th, thZ))
print('gamma %.4f; at D=1e8: positivity margin %.1f, %.2f-power margin %.1f (both increase with D)' % (g, first, pw, second))
