"""Precession from L(E,1) at whole turning radii of rank 0, against Darwin's closed formula, 4 sqrt(p/(p-6+2e)) K - 2 pi."""
from mpmath import mp, mpf, ellipk, pi, sqrt, nstr
from fractions import Fraction
import cypari
pari = cypari.pari; pari.allocatemem(10**9); pari.set_real_precision(45); mp.dps = 38
n = ok = 0
for r1 in range(7, 41):
    for r2 in range(5, r1):
        r3 = r1*r2 - 2*r1 - 2*r2
        if r3 <= 2*r1: continue                      # bound orbits only
        C = pari(f"ellinit(ellminimalmodel(ellinit([0,{-(2*r1+2*r2+r3)},0,{4*r1*r2+2*r1*r3+2*r2*r3},{-4*r1*r2*r3}])))")
        if pari("(C)->ellglobalred(C)[1]")(C) > 20000: continue
        l = mpf(str(pari("(C)->localbitprec(200);lfun(C,1)")(C)).replace(" E", "e"))
        if abs(l) < mpf(10)**-20: continue
        e = mpf(r1-r2)/(r1+r2); p = r2*(1+e); d = p-6+2*e
        darwin = 4*sqrt(p/d)*ellipk(4*e/d)
        q = 2*sqrt(mpf(r1*r2))*l/darwin              # must be rational
        f = Fraction(nstr(q, 32)).limit_denominator(400)
        good = abs(q - mpf(f.numerator)/f.denominator) < mpf(10)**-28
        n += 1; ok += good
        if (r1, r2) == (13, 5): print("13M, 5M: q =", f, " precession", nstr(darwin-2*pi, 25), " from L:", nstr(2*sqrt(mpf(65))*l/f.numerator*f.denominator-2*pi, 25))
print("rational q, rank 0, conductor <= 20000:", ok, "of", n)
