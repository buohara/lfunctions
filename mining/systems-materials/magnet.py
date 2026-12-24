"""Row 13: the Ising magnet. (run time: 15 s)

Action: K times the sum of s_a s_b over atoms at the shortest difference, s = +-1.  The group at each atom is Z/2, with
characters 1 and s.  Fourier analysis of the weight: exp(K s s') = cosh K (1 + x s s'), x = tanh K.  Summing over s
leaves labels n_b in {0, 1} on the pairs with divergence 0 at each atom; in the plane n is the turned gradient of a second
+-1 field m, whose weight is exp(-2 K*) = x.  With y = exp(-2K) the transform is y -> (1 - y)/(1 + y).
Fixed point: y^2 + 2 y - 1 = 0, y = sqrt2 - 1.  Outside ingredient: there is one transition (Kramers and Wannier 1941).
Checks: the exact Z of 4 x 4 atoms, by enumeration, against the character product (Kaufman 1949, used only as reference)."""
import json, itertools
import numpy as np
from mpmath import mp, mpf, sqrt, log, zeta, tanh, exp, catalan, pi, quad, cos, diff, acosh
from chain import PRIMES
mp.dps = 30
out = {}
Ld = lambda m, chi, s: sum(c * zeta(s, mpf(a) / m) for a, c in chi.items()) / mpf(m) ** s
from mpmath import digamma
L1 = lambda m, chi: -sum(c * digamma(mpf(a) / m) for a, c in chi.items()) / m
chi8, chi12 = {1: 1, 3: -1, 5: -1, 7: 1}, {1: 1, 5: -1, 7: -1, 11: 1}
Kc = log(1 + sqrt(2)) / 2
out["K_c"] = mp.nstr(Kc, 25); out["T_c = 1/K_c"] = mp.nstr(1 / Kc, 25)
out["L(1,chi_8)/sqrt2"] = mp.nstr(L1(8, chi8) / sqrt(2), 25); out["sqrt2/L(1,chi_8)"] = mp.nstr(sqrt(2) / L1(8, chi8), 25)
Kh = log(2 + sqrt(3)) / 2
out["honeycomb K_c, (sqrt3/2) L(1,chi_12)"] = [mp.nstr(Kh, 20), mp.nstr(sqrt(3) / 2 * L1(12, chi12), 20)]
n = {p: sum((y * y + 2 * y - 1) % p == 0 for y in range(p)) for p in PRIMES if p != 2}
out["roots of y^2+2y-1 mod p = 1 + chi_8(p)"] = f"{sum(v == 1 + chi8[p % 8] for p, v in n.items())} of {len(n)}"
out["by hand"] = {7: [y for y in range(7) if (y * y + 2 * y - 1) % 7 == 0], 3: [y for y in range(3) if (y * y + 2 * y - 1) % 3 == 0]}


# exact enumeration on 4 x 4 atoms closed on themselves
def Z_exact(K, N=4):
    s = 1 - 2 * ((np.arange(1 << N * N)[:, None] >> np.arange(N * N)) & 1).astype(np.int8).reshape(-1, N, N)
    e = (s * np.roll(s, 1, 1)).sum((1, 2)).astype(int) + (s * np.roll(s, 1, 2)).sum((1, 2))
    return np.exp(K * e).sum(), (e * np.exp(K * e)).sum()


def Z_char(K, N=4):
    v = np.tanh(K); tot = 0
    for a, b in ((0, 0), (0, 1), (1, 0), (1, 1)):          # characters with chi(N u) = +1 or -1
        x = 2 * np.pi * (np.arange(N) + a / 2) / N; y = 2 * np.pi * (np.arange(N) + b / 2) / N
        P = np.prod((1 + v * v) ** 2 - v * (1 - v * v) * (2 * np.cos(x)[:, None] + 2 * np.cos(y)[None])) ** .5
        tot += P * ((-1 if v < np.sqrt(2) - 1 else 1) if (a, b) == (0, 0) else 1)
    return 2 ** (N * N) * np.cosh(K) ** (2 * N * N) * tot / 2


for K in (.2, .4, .6):
    out[f"4x4 atoms, K={K}: Z by enumeration / by characters"] = [float(Z_exact(K)[0]), float(Z_char(K) / Z_exact(K)[0])]


# reference: Onsager's free energy per atom
def f(K):
    v = tanh(K); t = (1 + v * v) ** 2 / (v * (1 - v * v))
    c = lambda a: acosh((t - 2 * cos(a)) / 2)
    return log(2 * mp.cosh(K) ** 2) + (log(v * (1 - v * v)) + quad(c, mp.linspace(0, pi, 6)) / pi) / 2


out["free energy at K_c: integral, log(2)/2 + 2 L(2,chi_-4)/pi"] = [mp.nstr(f(Kc), 22), mp.nstr(log(2) / 2 + 2 * catalan / pi, 22)]
duality = []
for K in (mpf('.2'), mpf('.3'), mpf('.4')):
    Ks = -log(tanh(K)) / 2
    duality.append(mp.nstr(f(K) - f(Ks) - log(mp.sinh(2 * K)), 3))
out["f(K) - f(K*) - log sinh 2K at K = .2,.3,.4"] = duality
h = mpf(10) ** -8
out["pair average <s s'> at K_c (thermal weight exp(K sum s s')): (f(K_c+h)-f(K_c-h))/4h, 1/sqrt2"] = [mp.nstr((f(Kc + h) - f(Kc - h)) / (4 * h), 12), mp.nstr(1 / sqrt(2), 12)]
json.dump(out, open("magnet.json", "w"), indent=1)
for a in out.items(): print(*a)
