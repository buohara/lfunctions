"""Constants from W. (1) kagome Delta = 1 mean frequency over the three waves, (2/3)<sqrt((9-P)/2)>, against the
prediction of board 86, sqrt2 (7W/18 + 3/(pi^2 W)), W = Watson's simple cubic constant. (2) the lost moment of the
triangular magnet from the residues of W: m = (1/4)<sqrt(Q_n/Q_u) + sqrt(Q_u/Q_n)> - 1/2, Q_n = P, Q_u = (9-P)/2,
against 0.261303266613165108. Averages over the letters x, y through the density p3 of r = |1+x+y| (the three-step
walk, as in w-spinwaves/xxz_tri.py), and a plain midpoint sum over the torus as a second route. ~20 s."""
import numpy as np
from mpmath import mp, mpf, sqrt, cbrt, pi, asin, sin, cos, quad, nstr, gamma
mp.dps = 40; eps = mpf(10)**(-36)
def ag3(x):
    a, b = mpf(1), x
    while abs(a - b) > eps: a, b = (a + 2*b)/3, cbrt(b*(a*a + a*b + b*b)/3)
    return a
def p3(r):
    s = r*r; x = 3*cbrt((1 - s)**2)/(3 + s)
    return mpf(0) if x < eps else 2*sqrt(3)/pi*r/(3 + s)/ag3(x)
t0 = asin(mpf(1)/3)
def av(g):   # <g(r, sqrt(9-r^2))>, r = 3 sin t
    return quad(lambda t: p3(3*sin(t))*3*cos(t)*g(3*sin(t), 3*cos(t)), [0, t0, pi/2])
W = sqrt(6)*gamma(mpf(1)/24)*gamma(mpf(5)/24)*gamma(mpf(7)/24)*gamma(mpf(11)/24)/(32*pi**3)
kag = mpf(2)/3*av(lambda r, c: c/sqrt(2)); pred = sqrt(2)*(7*W/18 + 3/(pi**2*W))
print('kagome <w>/JS =', nstr(kag, 30), ' predicted', nstr(pred, 30), ' diff', nstr(kag - pred, 3))
m = av(lambda r, c: (sqrt(2)*r/c + c/(sqrt(2)*r))/4 if r > 0 else mpf(0)) - mpf(1)/2
print('triangular m from W =', nstr(m, 30), ' w-spinwaves 0.261303266613165108215, diff', nstr(m - mpf('0.261303266613165108215'), 3))
n = 1500; t = (np.arange(n) + .5)*2*np.pi/n; X, Y = np.meshgrid(np.exp(1j*t), np.exp(1j*t)); P = np.abs(1 + X + Y)**2
print('midpoint sum, n =', n, ': kagome', (2/3*np.sqrt(np.clip(9 - P, 0, None)/2)).mean(), ' m', ((np.sqrt(2*P/(9 - P)) + np.sqrt((9 - P)/(2*P)))/4).mean() - .5)
