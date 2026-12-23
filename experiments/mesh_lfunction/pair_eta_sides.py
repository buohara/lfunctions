"""The Galois side of the waves of the pair: D's own sums at the special class, and how they join.

The labels and D^2 are those of `vacuum_ramified_prime.py` and `pair_partition.py`.

 Rotors of 4D. A label is a pair (m, n) of whole numbers >= 1, the dimensions of the two halves, with the number
   m + n i = (1 + i) gamma, norm(gamma) = (m^2 + n^2)/2 and D^2 = (norm(gamma) - 1)/2. The special class is the
   quarter turn, the class of I: the element with the numbers (i, -i) in each half.
 SU(3). A label is a pair (a, b) >= 1 with dimension a b (a + b)/2, norm(beta) = (a^2 + a b + b^2)/3 and
   D^2 = norm(beta) - 1. The special class is the turn of three, the class with the numbers (1, w, w^2).

D's own sum for a group is

    F(q) = sum over the labels of (dimension) x (character at the special class) x q^norm.

Checks:
 1. F of the rotors is eta(4z)^6 and F of SU(3) is eta(3z)^8, term by term.
 2. Gauss sums. At p = 1 mod 4 the entry of eta(4z)^6 is g4^4/p + its mirror, with g4 the sum over the nonzero
    numbers modulo p of a character of order 4 times e(x/p). At p = 1 mod 3 the entry of eta(3z)^8 is
    -(g3^9/p^3 + its mirror), with g3 the same for a character of order 3.
 3. Each alone is not a wave of the pair with no source: gamma^2 and beta^3 change sign under the unit
    u = (1 + sqrt 3)/(1 + i), whose norms are i in Q(i) and -1 in Q(w).
 4. Together: the wave (N, j4, j3) = (0, 1, 1) of `pair_wave_labels.py`, with the sum S(p) of gamma^2 beta^3 over
    the primes of the field of the 12th roots of 1 over p, satisfies

        S(p) = (1/2) x (entry of eta(12z)^2) x (entry of eta(4z)^6) x (entry of eta(3z)^8)

    at every prime p >= 5.

Sign and limit. The label (1, 1) of each group is the vacuum, with dimension 1, character 1 and norm 1: both
sums begin with q. By hand: the bivector, labels (3, 1) and (1, 3), has dimension 3 and character -1 at the
quarter turn (i^2 + 1 + i^-2 = -1), norm 5, so the entry at 5 is -6; the eight, label (2, 2), has character -1
at the turn of three (|1 + w + w^2|^2 - 1 = -1) and norm 4, so the entry at 4 is -8. At p = 13 the entries of
the three eta products are -2, 10 and -70 and S(13) = (1/2)(-2)(10)(-70) = 700.
"""
import json
import math
import os

import numpy as np

import cypari

pari = cypari.pari
pari.allocatemem(2 * 10**9)
M = 2500
OUT = {}
pari("default(realprecision,38)")


def eta_coeffs(expr):
    v = pari(f"Vec({expr} + O(q^{M + 1}))")
    return [0] + [int(x) for x in v] + [0] * (M - len(v))


E2 = eta_coeffs("q*eta(q^12 + O(q^2600))^2")
E6 = eta_coeffs("q*eta(q^4 + O(q^2600))^6")
E8 = eta_coeffs("q*eta(q^3 + O(q^2600))^8")

# 1. D's own sums
# rotors: the character of the half of dimension m at the quarter turn (i, -i)
def half_char(m):
    return int(round(sum((1j) ** (m - 1 - 2 * k) for k in range(m)).real))


F4 = [0] * (M + 1)
lim = int(math.isqrt(2 * M)) + 1
for m in range(1, lim + 1):
    for n in range(1, lim + 1):
        if (m * m + n * n) % 2 == 0 and (m * m + n * n) // 2 <= M:
            F4[(m * m + n * n) // 2] += m * n * half_char(m) * half_char(n)
# SU(3): Weyl's formula at (1, w, w^2)
w = np.exp(2j * np.pi / 3)
xs = np.array([1, w, w * w])
den = np.linalg.det(np.array([[x ** e for e in (2, 1, 0)] for x in xs]))


def su3_char(a, b):
    num = np.linalg.det(np.array([[x ** e for e in (a + b, b, 0)] for x in xs]))
    return num / den


F3 = [0] * (M + 1)
off_zero = off_tot = 0
lim = int(math.isqrt(3 * M)) + 1
for a in range(1, lim + 1):
    for b in range(1, lim + 1):
        nn = a * a + a * b + b * b
        if nn > 3 * M:
            continue
        c = su3_char(a, b)
        assert abs(c.imag) < 1e-6 and abs(c.real - round(c.real)) < 1e-6
        c = int(round(c.real))
        if nn % 3:
            off_tot += 1
            off_zero += c == 0
        else:
            F3[nn // 3] += (a * b * (a + b) // 2) * c
OUT["own_sums"] = {
    "rotors: terms equal to eta(4z)^6": [sum(F4[k] == E6[k] for k in range(1, M + 1)), M],
    "SU(3): terms equal to eta(3z)^8": [sum(F3[k] == E8[k] for k in range(1, M + 1)), M],
    "SU(3): character 0 at the turn of three where the centre acts": [off_zero, off_tot],
    "first terms, rotors": {k: F4[k] for k in range(1, 30) if F4[k]},
    "first terms, SU(3)": {k: F3[k] for k in range(1, 30) if F3[k]}}
print(OUT["own_sums"], flush=True)

# 2. Gauss sums
pari("""gsum(p,d)=my(g=znprimroot(p),z=exp(2*Pi*I/d),s=0,t=Mod(1,p));for(k=0,p-2,s+=z^k*exp(2*Pi*I*lift(t)/p);t*=g);s""")
ok4 = tot4 = ok3 = tot3 = 0
for p in [int(x) for x in pari(f"primes([5,{M}])")]:
    if p % 4 == 1:
        v = complex(pari(f"gsum({p},4)^4/{p}"))
        tot4 += 1
        ok4 += abs(2 * v.real - E6[p]) < 1e-6
    if p % 3 == 1:
        v = complex(pari(f"gsum({p},3)^9/{p}^3"))
        tot3 += 1
        ok3 += abs(-2 * v.real - E8[p]) < 1e-6
OUT["gauss_sums"] = {"entry of eta(4z)^6 = g4^4/p + mirror": [ok4, tot4],
                     "entry of eta(3z)^8 = -(g3^9/p^3 + mirror)": [ok3, tot3]}
print(OUT["gauss_sums"], flush=True)

# 3 and 4. the field of the 12th roots of 1
pari("K=bnfinit(polcyclo(12,y)); z1=exp(2*Pi*I/12); z2=exp(2*Pi*I*5/12)")
pari("gen(P)=lift(nfbasistoalg(K,bnfisprincipal(K,P)[2]))")
pari("gb(x)=my(x1=subst(x,y,z1),x2=subst(x,y,z2));[x1*x2,x1*conj(x2)]")
pari("uu=lift(Mod((1+y+y^-1)/(1+y^3),K.pol))")
u = [complex(v) for v in pari("gb(uu)")]
OUT["unit"] = {"norm to Q(i)": [round(u[0].real, 9), round(u[0].imag, 9)],
               "norm to Q(w)": [round(u[1].real, 9), round(u[1].imag, 9)],
               "gamma^2 is multiplied by": round((u[0] ** 2).real, 9),
               "beta^3 is multiplied by": round((u[1] ** 3).real, 9),
               "gamma^2 beta^3 is multiplied by": round((u[0] ** 2 * u[1] ** 3).real, 9)}
pari("S(p)=my(P=idealprimedec(K,p),s=0,v);for(i=1,#P,if(P[i].f==1,v=gb(gen(P[i]));s+=v[1]^2*v[2]^3));s")
ok = tot = nz = 0
by_class = {1: [0, 0], 5: [0, 0], 7: [0, 0], 11: [0, 0]}
hand = {}
for p in [int(x) for x in pari(f"primes([5,{M}])")]:
    s = complex(pari(f"S({p})"))
    rhs = E2[p] * E6[p] * E8[p] / 2
    good = abs(s.imag) < 1e-6 * p**2.5 and abs(s.real - rhs) < 1e-6 * p**2.5
    tot += 1
    ok += good
    nz += rhs != 0
    by_class[p % 12][1] += 1
    by_class[p % 12][0] += good
    if p in (13, 37, 61):
        hand[p] = dict(S=round(s.real), eta12_2=E2[p], eta4_6=E6[p], eta3_8=E8[p])
OUT["join"] = {"S(p) = (1/2) x eta(12z)^2 x eta(4z)^6 x eta(3z)^8 at p": [ok, tot],
               "primes where both sides are not 0": nz,
               "by p modulo 12": {str(k): v for k, v in by_class.items()}, "by hand": hand}
OUT["levels"] = {"eta(4z)^6": 16, "eta(3z)^8": 9, "eta(12z)^2": 144, "the wave (0, 1, 1)": 144}

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "pair_eta_sides.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k in ("unit", "join"):
    print(k, OUT[k])
