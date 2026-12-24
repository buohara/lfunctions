"""Bound Schwarzschild orbits (M = 1) with whole-number turning radii r1 > r2 > 6.
u = 1/r; (du/dphi)^2 = 2(u - u1)(u - u2)(u - u3), u3 = 1/2 - u1 - u2. Scaled by u = X/N with N = 2 r1 r2 (r1 r2 ... ),
the curve is Y^2 = (X - a)(X - b)(X - c) with whole a, b, c, and dphi = k dX / Y.
Tested: precession per orbit = 2 k omega - 2 pi (omega = the real period of PARI), and for curves of rank 0,
omega = L(E,1) / q with q rational (the conjecture of Birch and Swinnerton-Dyer predicts q from the curve's data)."""
import cypari; pari = cypari.pari
from fractions import Fraction as F
from mpmath import mp, mpf, quad, sqrt, pi, cos
mp.dps = 25
rows = []
for r1 in range(8, 40):
    for r2 in range(7, r1):
        u1, u2 = F(1, r1), F(1, r2); u3 = F(1, 2) - u1 - u2
        if u3 <= u2: continue
        N = 2*r1*r2                       # X = N u makes a, b whole
        a, b, c = u1*N, u2*N, u3*N
        if c.denominator != 1: continue
        a, b, c = int(a), int(b), int(c)
        # dphi = du / sqrt(2 prod(u - ui)) = (dX/N) / sqrt(2 prod(X - xi)/N^3) = sqrt(N/2) dX / Y
        k2 = F(N, 2)
        e = pari.ellinit([0, -(a+b+c), 0, a*b+b*c+c*a, -a*b*c])
        rank = int(pari.ellanalyticrank(e)[0])
        if rank: continue
        w = mpf(str(pari.real(e.omega()[0]))); L1 = mpf(str(pari.lfun(e, 1)))
        A, B, C = map(mpf, (float(u1), float(u2), float(u3)))
        A, B, C = mpf(u1.numerator)/u1.denominator, mpf(u2.numerator)/u2.denominator, mpf(u3.numerator)/u3.denominator
        half = quad(lambda t: 1/sqrt(2*(C - (A + (B-A)*(1-cos(t))/2))), [0, pi])
        direct = 2*half - 2*pi
        viaE = 2*sqrt(mpf(k2.numerator)/k2.denominator)*w - 2*pi
        q = pari.bestappr(pari(str(L1/w)), 10**6)
        rows.append((r1, r2, int(pari.ellglobalred(e)[0]), str(q), float(direct), float(abs(direct - viaE))))
        if len(rows) >= 8: break
    if len(rows) >= 8: break
print("r1 r2 conductor L(E,1)/omega precession(rad) |direct - via curve|")
for r in rows: print(*r)
