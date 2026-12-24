"""Row 20: the photon. D = nabla on a wave a exp(-k.x), signature + - - -. Run time: about 10 s.

 1. nabla.(nabla^(a e)) = 0 reads k^2 a = k (k.a). For k^2 not 0 every solution is a = c k, with F = k^a = 0. For
    k^2 = 0 the solutions have k.a = 0, three numbers, and a = c k has F = 0: two states. Ranks over the rationals.
 2. k with whole-number parts and k^2 = 0 is k0 + k3 = z1 z1*, k0 - k3 = z2 z2*, k1 + i k2 = z1 z2* up to a scale, with
    z1, z2 in Q(i). The null directions fixed by Frobenius at p: those of k^2 = 0 modulo p, counted.
 3. The number of null k with whole space parts at energy n, against a product of zeta and L(chi_-4).
"""
import json, os, random
from fractions import Fraction
from math import isqrt
import sympy as sp
import mpmath as mp
random.seed(1)
O = {}
G = sp.diag(1, -1, -1, -1)
def states(k):
    k = sp.Matrix(k); kk = (k.T * G * k)[0]
    M = kk * sp.eye(4) - k * (G * k).T
    ker = M.nullspace()
    F = sp.Matrix.hstack(*[(k * v.T - v * k.T).reshape(16, 1) for v in ker])
    return kk, len(ker), F.rank()
null = [(3, 1, 2, 2), (1, 0, 0, 1), (7, 2, 3, 6), (9, 1, 4, 8), (11, 2, 6, 9)]
off = [[random.randint(-5, 5) for _ in range(4)] for _ in range(20)]
off = [k for k in off if k[0] ** 2 - k[1] ** 2 - k[2] ** 2 - k[3] ** 2]
O["k^2 = 0: (dimension of a, independent F)"] = [states(k)[1:] for k in null]
O["k^2 not 0: cases with one a and F = 0"] = [sum(states(k)[1:] == (1, 0) for k in off), len(off)]
chi4 = lambda n: [0, 1, 0, -1][n % 4]
primes = [p for p in range(2, 100) if all(p % q for q in range(2, p))]
cnt = {}
for p in primes:
    sq = [0] * p
    for x in range(p): sq[x * x % p] += 1
    two = [sum(sq[a] * sq[(c - a) % p] for a in range(p)) for c in range(p)]
    tot = sum(sq[(a + b) % p] * two[a] * sq[b] for a in range(p) for b in range(p))
    cnt[p] = (tot - 1) // (p - 1)
O["null directions modulo p"] = {p: cnt[p] for p in primes[:8]}
O["= p^2 + p(1 + chi_-4(p)) + 1, odd p < 100"] = [sum(cnt[p] == p * p + p * (1 + chi4(p)) + 1 for p in primes if p > 2), 24]
M = 200
r2 = [0] * (M * M + 1)
for a in range(-M, M + 1):
    for b in range(-M, M + 1):
        if a * a + b * b <= M * M: r2[a * a + b * b] += 1
R = [0] + [sum(r2[n * n - c * c] for c in range(-n, n + 1)) for n in range(1, M + 1)]
# coefficients of 6 (1 - 2^(1-s)) zeta(s) zeta(s-1)/L(s, chi_-4)
mu = lambda n: int(sp.mobius(n))
conv = lambda f, g: [0] + [sum(f[d] * g[n // d] for d in range(1, n + 1) if n % d == 0) for n in range(1, M + 1)]
c = conv([0] + [1] * M, list(range(M + 1)))
c = conv(c, [0] + [mu(n) * chi4(n) for n in range(1, M + 1)])
c = conv(c, [0, 1, -2] + [0] * (M - 2))
O["null k at energy n = coefficient of 6(1-2^(1-s)) zeta(s) zeta(s-1)/L(s,chi_-4), n <= 200"] = [sum(R[n] == 6 * c[n] for n in range(1, M + 1)), M]
O["null k at energies 1, 2, 3, 5"] = [R[n] for n in (1, 2, 3, 5)]
print(json.dumps(O, indent=1))
json.dump(O, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "light_cone.json"), "w"), indent=1)
