"""The pair of D over 4D with SU(3): the function of D^2, the four characters of the 12th roots of 1, and the unit.

A label of the pair is (alpha, beta): alpha = m + n i in Q(i) for the rotors of 4D, beta = a + b (1 + omega) in
Q(omega) for SU(3) (`vacuum_ramified_prime.py`). D^2 adds over the two groups:

    D^2 = (N(alpha) - 2)/4 + (N(beta) - 3)/3,        12 D^2 + 18 = 3 N(alpha) + 4 N(beta) = n.

Checks:
 1. The count R(n) of all pairs of whole numbers (alpha, beta) with 3 N(alpha) + 4 N(beta) = n against

        R(n) = sum over d | n of d [ chi_12(n/d) - chi_12(d) + chi_-4(n/d) chi_-3(d) - chi_-3(n/d) chi_-4(d) ],

    whose series is  zeta(s-1) L(s, chi_12) - zeta(s) L(s-1, chi_12)
                     + L(s, chi_-4) L(s-1, chi_-3) - L(s, chi_-3) L(s-1, chi_-4).
    The four characters 1, chi_-4, chi_-3, chi_12 are those of the field of the 12th roots of 1.
 2. The value of the series at s = 3 against the direct sum.
 3. The states: pairs off the walls, counted once. 24 S(n) = R(n) less the gauge terms, and the lowest states.
 4. The units: Q(i) and Q(omega) have units of finite order alone; the field of the 12th roots of 1 has the unit
    (1 + sqrt 3)/(1 + i), of size^2 = 2 + sqrt 3. L(1, chi_12) = log(2 + sqrt 3)/sqrt 3, and the pole of the
    zeta function of the field at s = 1 has the residue pi^2 log(2 + sqrt 3)/36.

Sign and limit: R(3) = 4 is the four units of Q(i) with beta = 0, and R(4) = 6 is the six units of Q(omega) with
alpha = 0. The vacuum of the pair is (1 + i, 2 + omega), n = 3 * 2 + 4 * 3 = 18, D^2 = 0.
"""
import json
import math
import os
from fractions import Fraction

import mpmath as mp
import numpy as np

import cypari

pari = cypari.pari
mp.mp.dps = 30
OUT = {}
chi3 = lambda n: (0, 1, -1)[n % 3]
chi4 = lambda n: (0, 1, 0, -1)[n % 4]
chi12 = lambda n: chi3(n) * chi4(n)

OUT["weight_2_level_12_character_chi12"] = dict(
    all=int(pari("mfdim([12,2,Mod(11,12)],4)")), cusp=int(pari("mfdim([12,2,Mod(11,12)],1)")),
    eisenstein=int(pari("mfdim([12,2,Mod(11,12)],3)")))

# counts of whole numbers by norm
N = 60000
r4 = np.zeros(N + 1, dtype=np.int64)
r3 = np.zeros(N + 1, dtype=np.int64)
B = int(N**0.5) + 2
for x in range(-B, B + 1):
    for y in range(-B, B + 1):
        u, v = x * x + y * y, x * x + x * y + y * y
        if u <= N:
            r4[u] += 1
        if v <= N:
            r3[v] += 1
sq = np.zeros(N + 1, dtype=np.int64)
sq[[k * k for k in range(1, int(N**0.5) + 1)]] = 1
d0 = np.zeros(N + 1, dtype=np.int64)
d0[0] = 1
c4 = (r4 - 4 * sq - d0) // 4          # rotor labels m, n >= 1
c3 = (r3 - 6 * sq - d0) // 6          # labels a, b >= 1 of SU(3)


def pair_count(f, g):
    out = np.zeros(N + 1, dtype=np.int64)
    for u in np.nonzero(f[: N // 3 + 1])[0]:
        top = (N - 3 * u) // 4
        out[3 * u: 3 * u + 4 * top + 1: 4] += f[u] * g[: top + 1]
    return out


R = pair_count(r4, r3)
S = pair_count(c4, c3)

# 1. the four characters
M = 20000
formula = np.zeros(M + 1, dtype=np.int64)
for d in range(1, M + 1):
    for q in range(1, M // d + 1):
        formula[d * q] += d * (chi12(q) - chi12(d) + chi4(q) * chi3(d) - chi3(q) * chi4(d))
OUT["count_from_the_four_characters"] = [int(np.sum(formula[1:] == R[1: M + 1])), M]
OUT["R_first"] = [int(x) for x in R[1:21]]

# 2. the value at s = 3
chars = {"chi12": (12, [0, 1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1]), "chi-4": (4, [0, 1, 0, -1]), "chi-3": (3, [0, 1, -1])}


def Lf(name, s):
    q, vals = chars[name]
    if s == 1:
        return -sum(vals[a] * mp.digamma(mp.mpf(a) / q) for a in range(1, q)) / q
    return sum(vals[a] * mp.zeta(s, mp.mpf(a) / q) for a in range(1, q)) / mp.mpf(q) ** s


def F(s):
    return (mp.zeta(s - 1) * Lf("chi12", s) - mp.zeta(s) * Lf("chi12", s - 1)
            + Lf("chi-4", s) * Lf("chi-3", s - 1) - Lf("chi-3", s) * Lf("chi-4", s - 1))


n = np.arange(1, N + 1, dtype=np.float64)
direct = float(np.sum(R[1:] / n**3)) + float(Lf("chi12", 2)) / N       # the tail from the mean count L(2, chi12) n
OUT["value_at_3"] = dict(formula=mp.nstr(F(3), 12), direct_sum=round(direct, 9),
                         digits=round(-math.log10(abs(direct - float(F(3))) / float(F(3))), 1))
OUT["values"] = {str(s): mp.nstr(F(s), 15) for s in (3, 4, 5, 6)}
OUT["pole_at_2_residue_L(2,chi12)"] = dict(value=mp.nstr(Lf("chi12", 2), 15), pi2_over_6_sqrt3=mp.nstr(mp.pi**2 / (6 * mp.sqrt(3)), 15))

# 3. the states
# 24 S = R - 6 (alpha any, beta on a wall) - (alpha any, beta 0) - 4 (alpha on a wall, beta any) - (alpha 0, beta any)
#        + 24 (both on walls) + 4 (alpha wall, beta 0) + 6 (alpha 0, beta wall)
gauge = (-6 * pair_count(r4, sq) - pair_count(r4, d0) - 4 * pair_count(sq, r3) - pair_count(d0, r3)
         + 24 * pair_count(sq, sq) + 4 * pair_count(sq, d0) + 6 * pair_count(d0, sq))
OUT["states_are_all_numbers_less_gauge"] = [int(np.sum(24 * S[1:] == (R + gauge)[1:])), N]
low = []
for m in range(1, 8):
    for k in range(1, 8):
        for a in range(1, 8):
            for b in range(1, 8):
                d2 = Fraction(m * m + k * k - 2, 4) + Fraction(a * a + a * b + b * b - 3, 3)
                low.append((d2, (m, k), (a, b)))
low.sort()
OUT["lowest_states"] = [dict(D2=str(d), rotors=r, su3=c, neutral=bool((r[0] - r[1]) % 2 == 0 and (c[0] - c[1]) % 3 == 0))
                        for d, r, c in low[:14]]
OUT["lowest_neutral_states"] = [dict(D2=str(d), rotors=r, su3=c) for d, r, c in low
                                if (r[0] - r[1]) % 2 == 0 and (c[0] - c[1]) % 3 == 0][:10]

# 4. the units
pari("default(realprecision,38)")
units = {}
for name, pol in (("Q(i)", "y^2+1"), ("Q(omega)", "y^2+y+1"), ("12th roots of 1", "polcyclo(12,y)"), ("Q(sqrt 3)", "y^2-3")):
    pari(f"K=bnfinit({pol})")
    units[name] = dict(class_number=int(pari("K.no")), units_of_infinite_order=int(pari("#K.fu")),
                       roots_of_1=int(pari("K.tu[1]")), regulator=str(pari("K.reg"))[:14])
OUT["units"] = units
pari("K=bnfinit(polcyclo(12,y)); z=Mod(y,K.pol)")           # z = 12th root of 1; i = z^3, sqrt 3 = z + z^-1
OUT["unit_(1+sqrt3)/(1+i)"] = dict(
    norm=str(pari("norm((1+z+z^-1)/(1+z^3))")), whole=bool(pari("denominator(content(lift((1+z+z^-1)/(1+z^3))))==1")),
    size_squared=mp.nstr((1 + mp.sqrt(3)) ** 2 / 2, 15), two_plus_sqrt3=mp.nstr(2 + mp.sqrt(3), 15))
logu = mp.log(2 + mp.sqrt(3))
OUT["scale"] = dict(
    log_unit=mp.nstr(logu, 15), L1_chi12=mp.nstr(Lf("chi12", 1), 15), log_unit_over_sqrt3=mp.nstr(logu / mp.sqrt(3), 15),
    product_of_the_three_values_at_1=mp.nstr(Lf("chi-4", 1) * Lf("chi-3", 1) * Lf("chi12", 1), 15),
    pi2_log_unit_over_36=mp.nstr(mp.pi**2 * logu / 36, 15),
    term_of_the_function_of_D2_at_2=mp.nstr(mp.zeta(2) * Lf("chi12", 1), 15))
res = pari("polcoeff(lfun(lfuncreate(polcyclo(12,y)),1+x+O(x^2)),-1)")
OUT["scale"]["residue_from_pari"] = str(res)[:17]

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "pair_partition.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    if isinstance(v, list) and v and isinstance(v[0], dict):
        print(k)
        for row in v:
            print("   ", row)
    else:
        print(k, v)
