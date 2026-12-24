"""Which whole-number orbits (M = 1, r2 < r1 <= 300, bound) have an orbit curve with complex multiplication?
The 13 rational CM j-invariants are tested against j of Y^2 = (X - 2 r2)(X - 2 r1)(X - (r1 r2 - 2 r1 - 2 r2)).
Prediction (written before the scan): j = 1728 (CM by Z[i]) exactly when r2 = 6, since then u2 = 1/6 is the midpoint
of u1 and u3 = 1/3 - u1.  Then omega = pi G / sqrt(2 r1 - 12), G = 1/agm(1, sqrt 2) (Gauss's constant), and the
precession is 2 pi G sqrt(3 r1 / (r1 - 6)) - 2 pi.  Run time about 5 s."""
from fractions import Fraction as F
from mpmath import mp, mpf, agm, sqrt, pi, quad, cos
CM = {0: -3, 1728: -4, -3375: -7, 8000: -8, -32768: -11, 54000: -12, 287496: -16, -884736: -19, -12288000: -27,
      16581375: -28, -884736000: -43, -147197952000: -67, -262537412640768000: -163}
mp.dps = 30
hits = []
n = 0
for r1 in range(7, 301):
    for r2 in range(5, r1):
        if F(1, 2) - F(1, r1) - F(2, r2) <= 0:
            continue
        n += 1
        a, b, c = 2*r2, 2*r1, r1*r2 - 2*r1 - 2*r2
        # j of y^2 = (x-a)(x-b)(x-c) via Legendre lambda
        lam = F(b - a, c - a)
        j = 256*(lam*lam - lam + 1)**3/(lam*lam*(1 - lam)**2)
        if j.denominator == 1 and int(j) in CM:
            hits.append((r1, r2, int(j)))
print(f"{len(hits)} CM orbit curves among {n} orbits; all with r2 = 6 and j = 1728:",
      all(h[1] == 6 and h[2] == 1728 for h in hits), "; orbits with r2 = 6:",
      sum(1 for r1 in range(7, 301) if F(1, 2) - F(1, r1) - F(1, 3) > 0))
G = 1/agm(1, sqrt(2))
for r1 in [7, 10, 14, 30, 100]:
    A, B = mpf(1)/r1, mpf(1)/6; C = mpf(1)/2 - A - B
    direct = 2*quad(lambda t: 1/sqrt(2*(C - (A + (B - A)*(1 - cos(t))/2))), [0, pi]) - 2*pi
    closed = 2*pi*G*sqrt(3*mpf(r1)/(r1 - 6)) - 2*pi
    print(f"r1 = {r1:3}, r2 = 6: precession {mp.nstr(direct, 25)}  closed form {mp.nstr(closed, 25)}")
print("parabolic limit r1 -> infinity:", mp.nstr(2*pi*G*sqrt(3) - 2*pi, 20), "rad per passage")
