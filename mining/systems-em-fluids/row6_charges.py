"""Row 6: alternating charges on the group Z[i] (plane) and Z^3 (rock salt). Run time: about 60 s.

Action of the charges: the electrostatic energy, 1/2 sum over pairs q_a q_b / |a - b|, with q(n) = (-1)^(sum of coords).
The sign q is itself a character of the group: chi(n) = (-1)^(n1 + ... + nd), the character at x_k = -1.
The Madelung sum at the ion at 0 is S_d(s) = sum over n != 0 of q(n) |n|^(-2s) at s = 1/2, continued in s
(common.continued_sum exchanges the sum over the group with the sum over its characters).

Plane: q(n) = (-1)^{N(z)} for z = n1 + n2 i, a character of Z[i]/(1+i), the ramified prime.
  S_2(s) = sum_m (-1)^m r_2(m) m^-s, and r_2 = 4 (1 * chi_-4): Frobenius on i gives the Euler product,
  and the sign changes only the factor at 2:  S_2(s) = -4 (1 - 2^(1-s)) zeta(s) L(s, chi_-4).
Space: r_3(m) has no Euler product. Gauss: r_3(m) = 12 h(-4m) (m = 1, 2 mod 4), 24 h(-m) (m = 3 mod 8),
  0 (m = 7 mod 8), for squarefree m > 3. Each m carries its own field Q(sqrt(-m)).
Candidate search: is 1.7475645946 a simple combination of L-values at s = 1/2 and 1 from small conductors?
"""
import json, itertools
from mpmath import mp, mpf, pi, sqrt, zeta, log, pslq, catalan
from cypari import pari
from common import continued_sum, L, shells, frobenius_on_root, PRIMES

mp.dps = 40
out = {}

# ---- plane
for s in ["0.5", "1", "1.5", "2", "3"]:
    lhs = continued_sum(2, s, True)
    # at s = 1 the factor (1 - 2^(1-s)) zeta(s) has the limit log 2
    eta = log(2) if s == "1" else (1 - mpf(2) ** (1 - mpf(s))) * zeta(mpf(s))
    rhs = -4 * eta * mp.dirichlet(mpf(s), [0, 1, 0, -1])
    out[f"plane S_2({s}): sum, closed form, difference"] = [mp.nstr(lhs, 25), mp.nstr(rhs, 25), mp.nstr(lhs - rhs, 3)]
out["plane Madelung constant -S_2(1/2)"] = mp.nstr(-continued_sum(2, "0.5", True), 25)

# coefficient check: (-1)^m r_2(m) = 4 * (c * chi_-4)(m), c(m) = -1 at odd m... c is the Dirichlet series of -(1-2^(1-s))zeta(s)
NMAX = 3000
r2 = shells(2, NMAX)
def c(m):          # coefficients of -(1 - 2^(1-s)) zeta(s) = -zeta(s) + 2 * 2^-s zeta(s)
    return -1 + (2 if m % 2 == 0 else 0)
ok = 0
for m in range(1, NMAX + 1):
    conv = sum(c(int(d)) * int(pari.kronecker(-4, m // int(d))) for d in pari.divisors(m))
    ok += ((-1) ** m * r2.get(m, 0) == 4 * conv)
out["(-1)^m r_2(m) = 4 (c * chi_-4)(m)"] = f"{ok} of {NMAX}"
out["Frobenius on i, odd primes < 100: [p, i^p/i, factor]"] = [
    [p, frobenius_on_root(-4, p), "(1-p^-s)^-2" if frobenius_on_root(-4, p) == 1 else "(1-p^-2s)^-1"] for p in PRIMES[1:]]
# the factor at the ramified prime 2 = -i (1+i)^2: sum_k (-1)^(2^k) 2^-ks = -(1 - 2^(1-s))/(1 - 2^-s)
s0 = mpf(3)
lhs = -1 + sum(mpf(2) ** (-k * s0) for k in range(1, 200))
out["factor at 2, s = 3: series - closed form"] = mp.nstr(lhs + (1 - 2 ** (1 - s0)) / (1 - 2 ** (-s0)), 3)

# ---- space
S3 = continued_sum(3, "0.5", True)
M3 = -S3
out["rock salt -S_3(1/2)"] = mp.nstr(M3, 30)
r3 = shells(3, 4000)
ok = tried = 0
for m in range(5, 4001):
    if not pari.issquarefree(m):
        continue
    if m % 4 in (1, 2):
        pred = 12 * int(pari.qfbclassno(-4 * m))
    elif m % 8 == 3:
        pred = 24 * int(pari.qfbclassno(-m))
    else:
        pred = 0
    tried += 1
    ok += (r3.get(m, 0) == pred)
out["Gauss r_3(m) from class numbers, squarefree 5 <= m <= 4000"] = f"{ok} of {tried}"
# Euler product test: is r_3/6 multiplicative?
bad = sum(1 for a in range(2, 60) for b in range(2, 60)
          if pari.gcd(a, b) == 1 and a * b <= 4000 and r3.get(a * b, 0) * 6 != r3.get(a, 0) * r3.get(b, 0))
pairs = sum(1 for a in range(2, 60) for b in range(2, 60) if pari.gcd(a, b) == 1 and a * b <= 4000)
out["r_3/6 multiplicative on coprime pairs a, b < 60"] = f"{pairs - bad} of {pairs}"

# ---- candidate search for M3
half = mpf(1) / 2
Lh = {d: L(d, half) for d in [-3, -4, -7, -8, 5, 8, 12, -24, 24, -20]}
z = zeta(half)
cands = {"1": mpf(1), "pi": pi, "sqrt2": sqrt(2), "sqrt3": sqrt(3), "log2": log(2), "G": catalan,
         "zeta(1/2)": z}
for d, v in Lh.items():
    cands[f"L(1/2,{d})"] = v
    cands[f"zeta(1/2)L(1/2,{d})"] = z * v
for d1, d2 in itertools.combinations(sorted(Lh), 2):
    cands[f"L(1/2,{d1})L(1/2,{d2})"] = Lh[d1] * Lh[d2]
for d in [-3, -4, -7, -8, -20, -24]:
    cands[f"L(1,{d})"] = mp.dirichlet(1, [int(pari.kronecker(d, a)) for a in range(abs(d))])
names = list(cands)
hits = []
for k in names:                     # M3 = a + b * cand, |a|, |b| of height <= 10^4
    if k == "1":
        continue
    rel = pslq([M3, mpf(1), cands[k]], maxcoeff=10 ** 4, maxsteps=10 ** 5)
    if rel and rel[0]:
        hits.append([k, rel])
for k1, k2 in itertools.combinations([n for n in names if n != "1"], 2):     # M3 = a c1 + b c2
    rel = pslq([M3, cands[k1], cands[k2]], maxcoeff=10 ** 3, maxsteps=10 ** 5)
    if rel and rel[0]:
        hits.append([k1, k2, rel])
out["candidates for M3"] = {"single, M = a + b c, height 1e4": len(names) - 1,
                            "pairs, M = a c1 + b c2, height 1e3": (len(names) - 1) * (len(names) - 2) // 2,
                            "digits": 40, "hits": hits}
# plane check of the same search: it must find the closed form
M2 = -continued_sum(2, "0.5", True)
rel = pslq([M2, z * Lh[-4], sqrt(2) * z * Lh[-4]], maxcoeff=10 ** 3, maxsteps=10 ** 5)
out["same search on the plane finds"] = str(rel) + " on [M2, zeta L_-4, sqrt2 zeta L_-4]"

json.dump(out, open("row6.json", "w"), indent=1)
for k, v in out.items():
    print(k, ":", v if not isinstance(v, list) or len(v) < 6 else v[:6])

# ---- what Frobenius sees on Z^3: on the character k of the group, D^2 = -|k|^2 (times 4 pi^2), the norm form
# a^2 + b^2 + c^2. Its zero set in the projective plane is a conic; count its points modulo p.
rows = []
for p in PRIMES[1:]:
    cone = sum(1 for a in range(p) for b in range(p) for c_ in range(p) if (a * a + b * b + c_ * c_) % p == 0)
    rows.append([p, (cone - 1) // (p - 1)])
out["Z^3: [p, points of the conic a^2 + b^2 + c^2 = 0]"] = rows
out["conic has p + 1 points"] = f"{sum(1 for p, n in rows if n == p + 1)} of {len(rows)} odd primes below 100"
print(out["conic has p + 1 points"])
json.dump(out, open("row6.json", "w"), indent=1)
