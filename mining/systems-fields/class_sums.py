"""Row 21: sums over the characters of SU(2) and SU(3), with the source a class of the group. Run time: about 15 s.

What comes from the characters alone: averages over the group. With the average <..> over the group elements a, b,
   <chi(a y a^-1 z)> = chi(y) chi(z)/d,  so  <chi(y a b a^-1 b^-1)> = chi(y)/d^2.
The number of ways to write a class element x as a product of g commutators, relative to an even spread over the
group, is therefore the sum over the characters of d^(2-2g) chi(x)/d. Checked by counting on two finite groups.
That this sum is the partition function of a surface with g handles is outside this script.

Frobenius. chi_m(x) = (z^m - z^-m)/(z - z^-1), so for a prime p that does not divide the order of x,
   chi_p(x) = sigma_p(v)/v,  v = z - 1/z,  sigma_p the map z -> z^p.
For SU(3) the same with the alternating sum A(a, b) in the place of v: chi_(pa,pb)(x) = chi_(a,b)(x^p) sigma_p(A)/A.
"""
import json, os
from fractions import Fraction
from itertools import product
from math import gcd, isqrt
import mpmath as mp
import cypari
pari = cypari.pari
mp.mp.dps = 40
class Log(dict):
    def __setitem__(self, k, v):
        dict.__setitem__(self, k, v); print(k, ":", v, flush=True)
O = Log()
here = os.path.dirname(os.path.abspath(__file__))
primes = [p for p in range(2, 100) if all(p % q for q in range(2, p))]
chi4 = lambda n: [0, 1, 0, -1][n % 4]
chi3 = lambda n: [0, 1, -1][n % 3]
L4 = lambda s: (mp.zeta(s, mp.mpf(1) / 4) - mp.zeta(s, mp.mpf(3) / 4)) / mp.mpf(4) ** s
L3 = lambda s: (mp.zeta(s, mp.mpf(1) / 3) - mp.zeta(s, mp.mpf(2) / 3)) / mp.mpf(3) ** s
# 1. commutators on finite groups: SL(2,3), a subgroup of SU(2), and SL(3,2), a subgroup of SU(3)
def matgroup(n, p):
    def mul(a, b): return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(n)) % p for j in range(n)) for i in range(n))
    e = tuple(tuple(int(i == j) for j in range(n)) for i in range(n))
    gens = [tuple(tuple(int(i == j) + int((i, j) == t) for j in range(n)) for i in range(n)) for t in [(i, j) for i in range(n) for j in range(n) if i != j]]
    S, todo = {e}, [e]
    while todo:
        x = todo.pop()
        for g in gens:
            y = mul(x, g)
            if y not in S: S.add(y); todo.append(y)
    return sorted(S), mul, e
fin = {}
for name, n, p, dims in (("SL(2,3)", 2, 3, [1, 1, 1, 2, 2, 2, 3]), ("SL(3,2)", 3, 2, [1, 3, 3, 6, 7, 8])):
    S, mul, e = matgroup(n, p); N = len(S); ix = {x: i for i, x in enumerate(S)}
    M = [[ix[mul(a, b)] for b in S] for a in S]; E = ix[e]; inv = [r.index(E) for r in M]
    c = [0] * N
    for a in range(N):
        for b in range(N): c[M[M[a][b]][M[inv[a]][inv[b]]]] += 1
    cur, res = c[:], {}
    for g in (1, 2, 3):
        res[g] = [cur[E], int(Fraction(N) ** (2 * g - 1) * sum(Fraction(d) ** (2 - 2 * g) for d in dims))]
        nx = [0] * N
        for x in range(N):
            if cur[x]:
                for y in range(N): nx[M[x][y]] += cur[x] * c[y]
        cur = nx
    fin[name] = res
O["products of g commutators equal to 1: counted, from the characters"] = fin
# 2. SU(2) at a class of order N
def frob_su2(N):
    z = mp.expjpi(mp.mpf(2) / N); v = z - 1 / z
    ch = lambda m: ((z ** m - z ** -m) / v).real if N > 2 else mp.mpf(m * (1 if N == 1 else (-1) ** (m - 1)))
    f = [ch(m) for m in range(1, 401)]
    mult = all(abs(f[a * b - 1] - f[a - 1] * f[b - 1]) < 1e-20 for a in range(1, 21) for b in range(1, 21) if gcd(a, b) == 1)
    return f, mult
O["SU(2): class orders N <= 60 at which chi_m(x) is multiplicative in m"] = [N for N in range(3, 61) if frob_su2(N)[1]]
f4, f3 = frob_su2(4)[0], frob_su2(3)[0]
O["SU(2): chi_m = chi_-4(m) at order 4, chi_-3(m) at order 3 (of 400)"] = [sum(abs(f4[m - 1] - chi4(m)) < 1e-20 for m in range(1, 401)), sum(abs(f3[m - 1] - chi3(m)) < 1e-20 for m in range(1, 401))]
O["Frobenius at primes below 100: i^p = chi_-4(p) i ; sqrt(-3) = w - w^2 -> chi_-3(p) sqrt(-3)"] = [sum((1j ** p == chi4(p) * 1j) for p in primes if p > 2), 24, sum(((p % 3) == 1) == (chi3(p) == 1) for p in primes if p != 3), 24]
# 3. SU(2) pure power of the dimension
def direct(f, s, per, M=4200):
    """sum over m of f(m) m^-s: direct to M, then the tail by the Euler-Maclaurin form of mpmath on each residue"""
    return sum(f(m) * mp.mpf(m) ** -s for m in range(1, M + 1)) + sum(f(r) * mp.zeta(s, mp.mpf(M + r) / per) / mp.mpf(per) ** s for r in range(1, per + 1) if f(r))
t = {}
for g in (2, 3, 4):
    s = 2 * g - 2
    t[f"g={g}"] = {"no source": mp.nstr(direct(lambda m: 1, s, 4), 20), "zeta": mp.nstr(mp.zeta(s), 20),
        "source -1": mp.nstr(direct(lambda m: (-1) ** (m + 1), s, 4), 20), "(1-2^(3-2g)) zeta": mp.nstr((1 - mp.mpf(2) ** (3 - 2 * g)) * mp.zeta(s), 20),
        "quarter turn": mp.nstr(direct(chi4, s + 1, 4), 20), "L(2g-1,chi_-4)": mp.nstr(L4(s + 1), 20),
        "third of a turn": mp.nstr(direct(chi3, s + 1, 6), 20), "L(2g-1,chi_-3)": mp.nstr(L3(s + 1), 20)}
O["SU(2), weight d^(2-2g) (chi(x)/d)"] = t
# 4. SU(3) values, by an integral with polylogarithms, and by a direct double sum
def su3(s, cls=None):
    pl = mp.polylog
    if cls is None:
        F = lambda t: pl(s, t) ** 2
    else:
        w = mp.expjpi(mp.mpf(2) / 3)
        R = lambda r, t: sum(w ** (-r * j) * pl(s, w ** j * t) for j in range(3)) / 3
        F = lambda t: (R(1, t) ** 2 - R(2, t) ** 2).real if isinstance(t, mp.mpf) else R(1, t) ** 2 - R(2, t) ** 2
    mp.mp.dps = 25
    v = mp.quad(lambda t: mp.re(F(t)) * (-mp.log(t)) ** (s - 1) / t, [0, mp.mpf(1) / 4, mp.mpf(3) / 4, 1]) / mp.gamma(s) * mp.mpf(2) ** s
    mp.mp.dps = 40
    return v
def dbl(s, f, M=1500):
    return float(sum(f(a, b) * (2.0 / (a * b * (a + b))) ** s for a in range(1, M) for b in range(1, M) if f(a, b)))
c3 = lambda a, b: chi3(a) if (a - b) % 3 == 0 else 0
O["SU(3), weight d^(2-2g) (chi(x)/d)"] = {
    "g=2 no source, s=2": [mp.nstr(su3(2), 18), "4 pi^6/2835 = " + mp.nstr(4 * mp.pi ** 6 / 2835, 18), "direct " + repr(dbl(2, lambda a, b: 1))],
    "g=3 no source, s=4": [mp.nstr(su3(4), 18), "16*19 pi^12/273648375 = " + mp.nstr(16 * 19 * mp.pi ** 12 / 273648375, 18), "direct " + repr(dbl(4, lambda a, b: 1, 300))],
    "g=1 third of a turn, s=1": [mp.nstr(su3(1, 1), 18), "(4/3) L(3,chi_-3) = " + mp.nstr(4 * L3(3) / 3, 18), "direct " + repr(dbl(1, c3))]}
# 5. SU(3): no product over the primes, but each ray of labels k beta has one
D = {}
for a in range(1, 400):
    for b in range(1, 400):
        d = a * b * (a + b) // 2
        D[d] = D.get(d, 0) + 1
def pairs(X): return [(m, n) for m in range(2, X) for n in range(m + 1, X) if gcd(m, n) == 1 and m * n <= 150]
pr = [q for q in pairs(76) if D.get(q[0], 0) * D.get(q[1], 0) or D.get(q[0] * q[1], 0)]
O["SU(3): number r(d) of characters of dimension d"] = {d: D[d] for d in sorted(D) if d <= 64}
O["SU(3): r(mn) = r(m) r(n) at coprime m, n, mn <= 150 where a side is not 0"] = [sum(D.get(m * n, 0) == D.get(m, 0) * D.get(n, 0) for m, n in pr), len(pr)]
O["SU(3): smallest failures (m, n, r(m), r(n), r(mn))"] = [(m, n, D.get(m, 0), D.get(n, 0), D.get(m * n, 0)) for m, n in sorted(pr, key=lambda q: q[0] * q[1])][:5]
prim = lambda s, f, M=1500: sum(f(a, b) * (2.0 / (a * b * (a + b))) ** s for a in range(1, M) for b in range(1, M) if gcd(a, b) == 1 and f(a, b))
O["SU(3), s=2: sum over all labels, zeta(6) x sum over primitive labels"] = [dbl(2, lambda a, b: 1), float(mp.zeta(6)) * prim(2, lambda a, b: 1)]
O["SU(3), s=3 at the third of a turn: all labels, L(9,chi_-3) x primitive labels"] = [dbl(3, c3, 400), float(L3(9)) * prim(3, c3, 400)]
# 6. Frobenius on SU(3) labels: chi_(pa,pb)(x) A(x) = sigma_p A(a,b)(x)
def A(a, b, e, N):   # alternating sum at the class with exponents e/N, as exact counts over Z[z]/(z^N - 1)
    v = [0] * N; l = (a + b, b, 0)
    for q, sg in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((1, 0, 2), -1), ((0, 2, 1), -1), ((2, 1, 0), -1)):
        v[sum(l[i] * e[q[i]] for i in range(3)) % N] += sg
    return v
good = tot = 0
for e, N in (((0, 1, 2), 3), ((0, 1, 3), 4), ((1, 2, 4), 7)):
    for p in primes:
        if N % p == 0: continue
        for a, b in product(range(1, 7), repeat=2):
            u = A(a, b, e, N); w = [0] * N
            for k in range(N): w[k * p % N] += u[k]
            tot += 1; good += w == A(p * a, p * b, e, N)
O["SU(3): label times p = Frobenius at p on the alternating sum (three classes, primes < 100, 36 labels)"] = [good, tot]
# 7. weight exp(-t D^2), g = 0: labels as whole numbers beta of Q(w), D^2 = N(beta)/3
M = 1000
S = [0] * (M + 1)
for a in range(1, isqrt(M) + 1):
    for b in range(1, isqrt(M) + 1):
        n = a * a + a * b + b * b
        if n <= M: S[n] += (a * b * (a + b) // 2) ** 2
# from beta^3 - conj(beta)^3 = 6 sqrt(-3) d: d^2 = (2 N^3 - 2 Re beta^6)/108; the plane is 6 sectors
Z3 = [0] * (M + 1); H = [0] * (M + 1); R = isqrt(2 * M) + 2
def b6(a, b):       # beta = a + b u, u = 1 + w, u^2 = u - 1 ; 2 Re beta^6
    x, y = 1, 0
    for _ in range(6): x, y = x * a - y * b, x * b + y * a + y * b
    return 2 * x + y
for a in range(-R, R + 1):
    for b in range(-R, R + 1):
        n = a * a + a * b + b * b
        if 0 < n <= M: Z3[n] += 1; H[n] += b6(a, b)
h = [x // 12 for x in H]; r = [x // 6 for x in Z3]
O["g=0: 54 x sum of d^2 at norm n = n^3 r(n) - h(n), n <= 1000"] = [sum(54 * S[n] == n ** 3 * r[n] - h[n] for n in range(1, M + 1)), M]
O["r(n) = sum of chi_-3 over divisors"] = [sum(r[n] == sum(chi3(d) for d in range(1, n + 1) if n % d == 0) for n in range(1, M + 1)), M]
O["h multiplicative"] = [sum(h[m * n] == h[m] * h[n] for m in range(1, 32) for n in range(1, 32) if gcd(m, n) == 1), sum(1 for m in range(1, 32) for n in range(1, 32) if gcd(m, n) == 1)]
O["h at primes"] = {p: h[p] for p in primes}
mf = pari("mf=mfinit([3,7,-3],0); L=mfeigenbasis(mf); vector(#L,i,mfcoefs(L[i],1000))")
O["newforms of level 3, weight 7, character chi_-3"] = len(mf)
O["h(n) = coefficients of that form"] = [sum(int(mf[0][n]) == h[n] for n in range(1, M + 1)), M]
# 8. Gamma(s) sum d^2 (3/N)^s = integral t^(s-1) Z(t) dt, Z(t) = sum d^2 exp(-t N/3), at s = 6
pari("default(realprecision,38); Lf=lfunmf(mf,L[1])")
s = 6
rhs = 3 ** s * (mp.zeta(3) * L3(3) - mp.mpf(str(pari("lfun(Lf,6)")).replace(" E", "e"))) / 54
B = 700
dt = [(a * a + a * b + b * b, (a * b * (a + b) // 2) ** 2) for a in range(1, B) for b in range(1, B)]
Zt = {}
for n, d in dt: 
    if n < B * B: Zt[n] = Zt.get(n, 0) + d
dsum = 3 ** s * sum(d / mp.mpf(n) ** s for n, d in Zt.items())
# tail: number density of d^2 over the sector is C n^3 dn
C = mp.quad(lambda u: (u * (1 - u) / 2) ** 2 / (1 - u * (1 - u)) ** 4, [0, 1]) / 2
O["g=0, s=6: from the two L-functions; direct sum; direct with tail"] = [mp.nstr(rhs, 20), mp.nstr(dsum, 12), mp.nstr(dsum + 3 ** s * C * mp.mpf(B * B) ** (4 - s) / (s - 4), 12)]
import numpy as np
nn = np.array(sorted(Zt), float); dd = np.array([Zt[int(n)] for n in nn], float)
u = np.arange(-7, 5.5, 0.01)          # the sum over an even grid in log t is exact to rounding for this integrand
O["g=0, s=6: integral of t^5 Z(t) over t>0 divided by Gamma(6)"] = float(sum(0.01 * np.exp(6 * v) * np.dot(dd, np.exp(-np.exp(v) * nn / 3)) for v in u) / 120)
# 9. expectation of a normalised character source under the two weights, SU(2), g = 2
ev = {}
for t in (0, 0.01, 0.1, 1, 10):
    num = den = mp.mpf(0)
    if t == 0: num, den = L4(3), mp.zeta(2)
    else:
        for m in range(1, 400):
            w = mp.mpf(m) ** -2 * mp.exp(-t * m * m / 4); den += w; num += w * chi4(m) / mp.mpf(m)
    ev[t] = mp.nstr(num / den, 12)
O["SU(2), g=2, quarter turn: ratio with weight d^-2 exp(-t m^2/4), t=0 is the pure power L(3,chi_-4)/zeta(2) = 3 pi/16"] = ev
json.dump(O, open(os.path.join(here, "class_sums.json"), "w"), indent=1, default=str)
