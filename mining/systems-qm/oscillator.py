"""Row 19: the oscillator in three dimensions and Elliott's bands. Run time: a few seconds. Writes oscillator.json.

H = (p^2 + x^2)/2 with p = -i nabla. On P(x) exp(-x^2/2) it acts as -1/2 nabla^2 P + (x . nabla) P + 3/2 P.
With a_i = (x_i + d_i)/sqrt2 and its partner a+_i, H = sum a+_i a_i + 3/2; the nine products A_ij = a+_i a_j commute
with H. On polynomials in three variables z, a+_i = z_i and a_i = d/dz_i. D^2 of SU(3) = (1/2) sum A_ij A_ji - n^2/6,
and it splits into the rotations, L^2/4, and the stretches q^2: D^2 = q^2 + L^2/4.
"""
import json
import os
from collections import Counter
from itertools import product

import mpmath as mp
import sympy as sp

OUT = {}
z = sp.symbols("z1:4")
Aop = lambda i, j, f: sp.expand(z[i] * sp.diff(f, z[j]))
mon = [(e, z[0]**e[0] * z[1]**e[1] * z[2]**e[2]) for e in product(range(7), repeat=3) if sum(e) <= 6]

lv = Counter()                           # H = (degree + 3/2) plus a part that lowers the degree by 2
for e, f in mon:
    g = sp.expand(-sum(sp.diff(f, x, 2) for x in z) / 2 + sum(x * sp.diff(f, x) for x in z) + sp.Rational(3, 2) * f)
    lv[sp.Poly(g, *z).coeff_monomial(f)] += 1
OUT["levels and states"] = {str(k): v for k, v in sorted(lv.items())}

ok = ok2 = 0
Mr = lambda i, j, g: Aop(i, j, g) - Aop(j, i, g)
St = lambda i, j, g: (Aop(i, j, g) + Aop(j, i, g)) / 2
for e, f in mon:
    N = sum(e)
    D2 = sp.expand(sum(Aop(i, j, Aop(j, i, f)) for i in range(3) for j in range(3)) / 2 - sp.Rational(N * N, 6) * f)
    ok += sp.expand(3 * D2 + sp.Rational(9, 4) * f - (N + sp.Rational(3, 2))**2 * f) == 0
    L2 = -sum(Mr(i, j, Mr(i, j, f)) for i, j in ((0, 1), (1, 2), (2, 0)))
    q2 = sum(St(i, j, St(j, i, f)) for i in range(3) for j in range(3)) / 2 - sp.Rational(N * N, 6) * f
    ok2 += sp.expand(D2 - q2 - L2 / 4) == 0
OUT["3 D^2 + 9/4 = H^2, monomials of degree <= 6"] = [ok, len(mon)]
OUT["D^2 = q^2 + L^2/4"] = [ok2, len(mon)]

a = {N * N + 3 * N + 3: (N + 1) * (N + 2) // 2 for N in range(0, 400)}
pairs = [(m, n) for m in a for n in a if 1 < m <= n and m * n in a and sp.gcd(m, n) == 1]
OUT["states by norm: a(m) a(n) = a(mn), coprime pairs"] = [sum(a[m] * a[n] == a[m * n] for m, n in pairs), len(pairs), pairs[:3]]
primes = list(sp.primerange(2, 100))
OUT["norm N^2+3N+3 has 1 + chi_-3(p) roots mod p"] = [sum(
    sum((N * N + 3 * N + 3) % p == 0 for N in range(p)) == 1 + {0: 0, 1: 1, 2: -1}[p % 3] for p in primes), len(primes)]

# sum over states of E^-s = 2^(s-3) [(1 - 2^(2-s)) zeta(s-2) - (1 - 2^-s) zeta(s)]
mp.mp.dps = 30
Z = lambda s: mp.mpf(2)**(s - 3) * ((1 - mp.mpf(2)**(2 - s)) * mp.zeta(s - 2) - (1 - mp.mpf(2)**(-s)) * mp.zeta(s))
for s in (4, 6):
    closed = mp.quad(lambda t: t**(s - 1) / (8 * mp.sinh(t / 2)**3), [0, 1, 4, 10, 30, 100])
    OUT[f"Mellin s={s}: integral of t^(s-1)/(8 sinh^3(t/2)), Gamma(s) Z(s)"] = [mp.nstr(closed, 22), mp.nstr(mp.gamma(s) * Z(s), 22)]
t = sp.symbols("t")
c = sp.series(1 / (8 * sp.sinh(t / 2)**3), t, 0, 4).removeO()
OUT["1/(8 sinh^3(t/2)) at small t"] = str(sp.expand(c))
c = sp.expand(c)
OUT["coefficients of t, t^3 and -Z(-1), -Z(-3)/6"] = [[mp.nstr(mp.mpf(sp.N(c.coeff(t, 1), 30)), 20), mp.nstr(-Z(-1), 20)],
                                                      [mp.nstr(mp.mpf(sp.N(c.coeff(t, 3), 30)), 20), mp.nstr(-Z(-3) / 6, 20)]]


def terms(lam, mu):
    """angular momentum along the axis of every term of the character (lam, mu); the states of (1, 0) have 1, 0, -1"""
    l1, l2 = lam + mu, mu
    out = Counter()
    for m1 in range(l2, l1 + 1):
        for m2 in range(0, l2 + 1):
            for n1 in range(m2, m1 + 1):
                out[n1 - (l1 + l2 - m1 - m2)] += 1
    return out


def momenta(lam, mu):
    c = terms(lam, mu)
    return {L: c[L] - c[L + 1] for L in range(0, lam + mu + 1) if c[L] - c[L + 1]}


OUT["L in (N,0), N = 0..4"] = {N: momenta(N, 0) for N in range(5)}
bands = {  # measured MeV of L = 0, 2, 4, ... in the ground band
    "8Be": ((4, 0), [0, 3.03, 11.35]),
    "20Ne": ((8, 0), [0, 1.634, 4.248, 8.778, 11.951]),
}
OUT["bands"] = {}
for nuc, (lab, E) in bands.items():
    w = [(2 * i) * (2 * i + 1) for i in range(len(E))]
    k = sum(e * x for e, x in zip(E, w)) / sum(x * x for x in w)
    OUT["bands"][nuc] = dict(label=lab, momenta=momenta(*lab), measured=E,
                             ratio_to_first=[round(e / E[1], 3) for e in E[1:]], chain_ratio=[round(x / 6, 3) for x in w[1:]],
                             per_LL1=[round(e / x, 4) for e, x in zip(E[1:], w[1:])], one_constant_fit=[round(k * x, 3) for x in w])

json.dump(OUT, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "oscillator.json"), "w"), indent=1, default=str)
for k, v in OUT.items():
    print(k, ":", v)
