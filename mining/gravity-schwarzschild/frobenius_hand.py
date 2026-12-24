"""Frobenius on one orbit curve by direct count: r1 = 13, r2 = 5 (M = 1), Y^2 = (X - 10)(X - 26)(X - 29).
a_p = p + 1 - #E(F_p) for the primes 5 <= p < 100 by enumeration, against PARI's ellap on the LMFDB model of 57.c2;
then precession = 2 sqrt(65) L(E, 1) - 2 pi (q = 1 from orbit_curves.py).  Run time under 1 s."""
import cypari
from mpmath import mp, mpf, sqrt, pi
pari = cypari.pari; mp.dps = 30; pari.set_real_precision(40)
def count(p):
    sq = [0]*p
    for y in range(p): sq[y*y % p] += 1
    return 1 + sum(sq[(x - 10)*(x - 26)*(x - 29) % p] for x in range(p))
E = pari.ellinit([1, 0, 1, -7, 5])            # 57.c2, the minimal model
ps = [int(p) for p in pari.primes(25)]
rows = [(p, p + 1 - count(p), int(pari.ellap(E, p))) for p in ps if p not in (2, 3, 19)]
print("p, a_p by count, a_p of 57.c2:", rows)
print("agree:", sum(r[1] == r[2] for r in rows), "of", len(rows))
L1 = mpf(str(pari.lfun(E, 1, precision=150)))
print("L(57.c, 1) =", mp.nstr(L1, 25), "; 2 sqrt(65) L(E,1) - 2 pi =", mp.nstr(2*sqrt(65)*L1 - 2*pi, 25))
