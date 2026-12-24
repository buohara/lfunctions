"""The three-dimensional constants assembled from the L-functions of the shells m. Run time: about 2.5 minutes.

Every N >= 1 is m n^2 with m squarefree. hecke_quaternion.py gives, along squares,
    sum_n r3(m n^2) n^-2s = r3(m) / (1 - 4^-s) * A(s) / L2(2s, chi_m),
    A(s) = prod_{p odd} 1/((1 - p^-2s)(1 - p^(1-2s))) = zeta(2s) zeta(2s-1) (1 - 4^-s)(1 - 2^(1-2s)),
    L2(w, chi_m) = prod_{p odd} (1 - (-m/p) p^-w)^-1.
Hence, with D_a(s) = sum over squarefree m in the class a of r3(m) m^-s / L2(2s, chi_m)
(a = e: m even; a = 1, 3, 5: m odd with m = a mod 8; m = 7 mod 8 has r3 = 0):
    Z(s)   = sum r3(N) N^-s          = A(s)/(1 - 4^-s) (D_e + D_1 + D_3 + D_5)
    S3(s)  = sum (-1)^N r3(N) N^-s   = A(s)/(1 - 4^-s) (D_e - (1 - 2 4^-s)(D_1 + D_3 + D_5))
    Z_3(s) = sum_{N = 3 mod 8} r3(N) N^-s = A(s) D_3,     Z_odd(s) = A(s)(D_1 + D_3 + D_5).
Checked at s = 3 and 4 against the sums themselves (m <= 40000). At s = 1/2: A = -ln2/4, 1 - 4^-s = 1/2, and
1 - 2 4^-s = 0, so
    rock salt  M = -S3(1/2)                    = (ln2/2) D_e
    Hasimoto   xi = -Z(1/2)                    = (ln2/2) (D_e + D_1 + D_3 + D_5)
    CsCl       M = -(sqrt3/2)(Z - 2 Z_3)(1/2)  = (sqrt3/2)(ln2/2)(D_e + D_1 + D_5)
    zinc blende M = -sqrt3 (Z_even/2 - Z_3/2)(1/2) = sqrt3 (ln2/8)(2 D_e + D_1 + D_5)
The values D(1/2) are those of the continued series. Three of the four constants fix D_e, D_1 + D_5 and D_3; the
fourth is then a prediction, tested here on zinc blende.
"""
import json, os
import numpy as np
from mpmath import mp, mpf, zeta, log, sqrt, nstr
from sympy import factorint
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'systems-em-fluids'))
from common import continued_sum

mp.dps = 30
HERE = os.path.dirname(os.path.abspath(__file__))
NM = 40000
R = int(NM ** .5) + 1
r1 = np.zeros(NM + 1, dtype=np.int64)
for a in range(-R, R + 1):
    if a * a <= NM:
        r1[a * a] += 1
r3 = np.convolve(np.convolve(r1, r1)[:NM + 1], r1)[:NM + 1]

# Legendre symbols (-m/p) for odd p up to P, used in L2 by its Euler product (truncated at P)
P = 3000
primes = [p for p in range(3, P) if all(p % q for q in range(2, int(p ** .5) + 1))]


def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def L2(m, w):
    v = mpf(1)
    for p in primes:
        v /= (1 - leg(-m, p) * mpf(p) ** (-w))
    return v


sqfree = np.ones(NM + 1, dtype=bool)
for q in range(2, R + 1):
    sqfree[q * q::q * q] = False


def D_parts(s):
    parts = dict(e=mpf(0), d1=mpf(0), d3=mpf(0), d5=mpf(0))
    for m in range(1, NM + 1):
        if not sqfree[m] or r3[m] == 0:
            continue
        t = int(r3[m]) * mpf(m) ** (-s) / L2(m, 2 * s)
        parts["e" if m % 2 == 0 else f"d{m % 8}"] += t
    return parts


out = {}
for s in [3, 4]:
    s = mpf(s)
    A = zeta(2 * s) * zeta(2 * s - 1) * (1 - 4 ** -s) * (1 - 2 ** (1 - 2 * s))
    Dp = D_parts(s)
    Dodd = Dp["d1"] + Dp["d3"] + Dp["d5"]
    N = np.arange(1, NM + 1)
    # exact Z and S3 from the group sum continued in s (round 1, common.continued_sum); Z_3 directly to N = 40000,
    # whose tail, about (pi/2) X^(1.5 - s)/(s - 1.5) for the class 3 mod 8, is 1e-7 at s = 3 and 3e-12 at s = 4.
    # The assembled side is truncated at m <= 40000 with a tail of the same size.
    Z = continued_sum(3, s, False)
    S3 = continued_sum(3, s, True)
    Z3 = mpf(sum(int(r3[n]) * mpf(n) ** (-s) for n in range(3, NM + 1, 8)))
    out[f"s = {int(s)}"] = {
        "Z: direct, assembled": [nstr(Z, 12), nstr(A / (1 - 4 ** -s) * (Dp["e"] + Dodd), 12)],
        "S3: direct, assembled": [nstr(S3, 12), nstr(A / (1 - 4 ** -s) * (Dp["e"] - (1 - 2 * 4 ** -s) * Dodd), 12)],
        "Z_3 mod 8: direct, assembled": [nstr(Z3, 12), nstr(A * Dp["d3"], 12)],
    }

M_nacl = mpf("1.747564594633182190636212")
xi = mpf("2.83729747948061947666591710461")
M_cscl = mpf("1.762674773070988397935673")
M_zb = mpf("1.638055053388789423750035")
l = log(2) / 2
De = M_nacl / l
D15 = M_cscl / (sqrt(3) / 2) / l - De
D3 = xi / l - De - D15
pred_zb = sqrt(3) * log(2) / 8 * (2 * De + D15)
out["s = 1/2: D_e, D_1 + D_5, D_3 from rock salt, CsCl, Hasimoto"] = [nstr(De, 20), nstr(D15, 20), nstr(D3, 20)]
out["zinc blende predicted, computed, difference"] = [nstr(pred_zb, 22), nstr(M_zb, 22), nstr(pred_zb - M_zb, 3)]
for k, v in out.items():
    print(k, ":", v)
json.dump(out, open(os.path.join(HERE, "assemble.json"), "w"), indent=1, default=str)
