"""Madelung constants of cubic ionic crystals and of the four-dimensional sums, from the group sum continued in s.
Run time: about 2 minutes.

For a crystal whose ions sit on cosets Z^d + v_j of the translation group with charges q_j (sum q_j = 0 per cell),
the potential at the ion at 0 is phi(s) = sum_j q_j sum_{x in Z^d + v_j, x != 0} |x|^(-2s), continued in s by
exchanging the sum over the group with the sum over its characters k (Poisson):
  pi^-s Gamma(s) sum'_{x in Z^d+v} |x|^-2s = sum'_x (pi x^2)^-s Gamma(s, pi x^2)
        + sum_{k != 0} e^(2 pi i k.v) (pi k^2)^(s - d/2) Gamma(d/2 - s, pi k^2) + 1/(s - d/2) - [v = 0]/s.
The terms 1/(s - d/2) cancel for a neutral cell. Madelung constant M = -q_0 d_nn phi(1/2), cube side 1.
Then the four-dimensional predictions of FINDINGS.md are compared with these sums.
"""
import json, os, itertools
import numpy as np
from mpmath import mp, mpf, pi, gamma, gammainc, zeta, sqrt, log, nstr

mp.dps = 32
HERE = os.path.dirname(os.path.abspath(__file__))
SCALE = 4          # all coset shifts are multiples of 1/4


def shell_table(d, v, R):
    """{16 |x|^2 as an integer: count} for x in Z^d + v, |x| <= R, x != 0."""
    rng = np.arange(-R - 1, R + 2)
    grid = np.stack(np.meshgrid(*([rng] * d), indexing="ij"), -1).reshape(-1, d)
    y = SCALE * grid + np.rint(SCALE * np.array(v)).astype(int)
    n = (y * y).sum(1)
    keep = (n > 0) & (n <= (SCALE * R) ** 2)
    vals, cnt = np.unique(n[keep], return_counts=True)
    return dict(zip(vals.tolist(), cnt.tolist()))


def char_table(d, v, R):
    """{|k|^2: sum of e^(2 pi i k.v)} over k in Z^d, 0 < |k| <= R."""
    rng = np.arange(-R, R + 1)
    grid = np.stack(np.meshgrid(*([rng] * d), indexing="ij"), -1).reshape(-1, d)
    n = (grid * grid).sum(1)
    ph = np.cos(2 * np.pi * (grid @ np.array(v, dtype=float)))
    keep = (n > 0) & (n <= R * R)
    out = {}
    for a, b in zip(n[keep], ph[keep]):
        out[int(a)] = out.get(int(a), 0.0) + b
    return {a: int(round(b)) for a, b in out.items()}   # the sums are whole numbers for shifts in (1/4) Z


def coset_part(d, v, s, R=6):
    s = mpf(s)
    tot = mpf(0)
    for n16, c in shell_table(d, v, R).items():
        x = pi * mpf(n16) / SCALE ** 2
        tot += c * x ** (-s) * gammainc(s, x)
    for n, c in char_table(d, v, R).items():
        if c:
            x = pi * n
            tot += c * x ** (s - mpf(d) / 2) * gammainc(mpf(d) / 2 - s, x)
    if not any(v):
        tot -= 1 / s
    return tot          # without the 1/(s - d/2), which cancels in a neutral cell


def phi(d, ions, s, R=6):
    assert sum(q for q, _ in ions) == 0
    return sum(q * coset_part(d, v, s, R) for q, v in ions) * pi ** mpf(s) / gamma(mpf(s))


fcc = [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)]
crystals = {
    "rock salt NaCl": ([(1, v) for v in fcc] + [(-1, tuple((a + b) % 1 for a, b in zip(v, (.5, 0, 0)))) for v in fcc], .5),
    "caesium chloride CsCl": ([(1, (0, 0, 0)), (-1, (.5, .5, .5))], sqrt(3) / 2),
    "zinc blende ZnS": ([(1, v) for v in fcc] + [(-1, tuple(a + .25 for a in v)) for v in fcc], sqrt(3) / 4),
}
published = {"rock salt NaCl": "1.747565", "caesium chloride CsCl": "1.762675", "zinc blende ZnS": "1.638055"}
out = {}
for name, (ions, dnn) in crystals.items():
    m6 = -dnn * phi(3, ions, "0.5", 6)
    m7 = -dnn * phi(3, ions, "0.5", 7)
    out[name] = dict(madelung=nstr(m7, 25), change_R6_to_R7=nstr(m7 - m6, 3), published=published[name])
# fluorite: Ca (+2) on fcc, F (-1) on fcc + (1/4,1/4,1/4) and fcc + (3/4,3/4,3/4); energy per formula unit
ca = [(2, v) for v in fcc]
f1 = [(-1, tuple(a + .25 for a in v)) for v in fcc]
f2 = [(-1, tuple((a + .75) % 1 for a in v)) for v in fcc]
ions = ca + f1 + f2


def shifted(ions, v0):
    return [(q, tuple((a - b) % 1 for a, b in zip(v, v0))) for q, v in ions]


dnn = sqrt(3) / 4
phiCa = phi(3, shifted(ions, (0, 0, 0)), "0.5", 7)
phiF = phi(3, shifted(ions, (.25, .25, .25)), "0.5", 7)
U = (2 * phiCa + 2 * (-1) * phiF) / 2           # energy per CaF2 = 1/2 sum_i q_i phi_i
out["fluorite CaF2"] = dict(minus_U_dnn=nstr(-U * dnn, 25), minus_U_dnn_over_2=nstr(-U * dnn / 2, 25),
                            published="2.51939 (per formula unit, divided by z+ z- = 2)")

# four dimensions
x = lambda s: mpf(2) ** (-mpf(s))
pred4 = lambda s: -8 * (1 - 2 * x(s)) * (1 - 4 * x(s)) * zeta(mpf(s)) * zeta(mpf(s) - 1)
# rock salt in 4D: Z^4 with charge (-1)^(sum of coordinates). Scaled by 1/2, the cell is the unit cube with 16 ions
# at v in {0, 1/2}^4 with charge (-1)^(2 sum v).
cube = [tuple(t) for t in itertools.product([0, .5], repeat=4)]
rs4 = [((-1) ** int(round(2 * sum(v))), v) for v in cube]
hur = [(1, (0, 0, 0, 0)), (-1, (.5, .5, .5, .5))]
res4 = {}
for s in ["0.5", "1.5", "2.5", "3"]:
    a = phi(4, rs4, s, 5) * mpf(2) ** (-2 * mpf(s))        # undo the scale 1/2: |x| -> 2|x|
    b = phi(4, hur, s, 5)
    res4[s] = dict(rock_salt_4d=nstr(a, 25), hurwitz_cscl_4d=nstr(b, 25), prediction=nstr(pred4(s), 25),
                   diffs=[nstr(a - pred4(s), 3), nstr(b - pred4(s), 3)])
# s = 1 (Coulomb law in four dimensions): the prediction is the limit -4 ln 2
a = phi(4, rs4, "1", 5) / 4
b = phi(4, hur, "1", 5)
res4["1"] = dict(rock_salt_4d=nstr(a, 25), hurwitz_cscl_4d=nstr(b, 25), prediction=nstr(-4 * log(2), 25),
                 diffs=[nstr(a + 4 * log(2), 3), nstr(b + 4 * log(2), 3)])
res4["closed form at s = 1/2: 8 (3 sqrt2 - 5) zeta(1/2) zeta(-1/2)"] = nstr(8 * (3 * sqrt(2) - 5) * zeta(.5) * zeta(-.5), 25)
out["four dimensions, S_4(s)"] = res4

# the shell counts of the four-dimensional sums: r4(N)/8 multiplicative on odd N, and the signed CsCl counts in 3D
NM = 3000
r = {1: np.zeros(NM + 1, dtype=np.int64)}
for a_ in range(-60, 61):
    if a_ * a_ <= NM:
        r[1][a_ * a_] += 1
r3 = np.convolve(np.convolve(r[1], r[1]), r[1])[:NM + 1]
r4 = np.convolve(np.convolve(r[1], r[1])[:NM + 1], np.convolve(r[1], r[1])[:NM + 1])[:NM + 1]
from sympy import divisor_sigma, gcd
ok = sum(int(r4[n]) == 8 * int(divisor_sigma(n)) for n in range(1, NM + 1, 2))
out["r4(N) = 8 sigma(N), N odd <= 3000"] = f"{ok} of {(NM + 1) // 2}"
# signed counts of CsCl with |x|^2 scaled by 4: c(N) = r3(N/4) [4|N] - r3(N) [N = 3 mod 8]
c = [0] * (NM + 1)
for N in range(1, NM + 1):
    c[N] = (int(r3[N // 4]) if N % 4 == 0 else 0) - (int(r3[N]) if N % 8 == 3 else 0)
# test multiplicativity of c on odd coprime pairs with both values nonzero, relative to c(3)
pairs3 = [(a_, b_) for a_ in range(3, 200, 8) for b_ in range(1, 200, 8) if gcd(a_, b_) == 1 and a_ * b_ <= NM
          and c[a_] and r3[b_]]
good3 = sum(c[a_ * b_] * int(r3[1]) == c[a_] * int(r3[b_]) for a_, b_ in pairs3)
out["CsCl: c(ab) = c(a) r3(b)/6 for a = 3, b = 1 mod 8 coprime"] = f"{good3} of {len(pairs3)}"
for k, v in out.items():
    print(k, ":", v)
json.dump(out, open(os.path.join(HERE, "cubic_crystals.json"), "w"), indent=1, default=str)

# the quadric a^2 + b^2 + c^2 + d^2 = 0 in projective 3-space modulo p: (p + 1)^2 points, the two rulings
from sympy import primerange
okq = []
for p in primerange(3, 40):
    a = np.arange(p)
    sq = (a * a) % p
    s2 = (sq[:, None] + sq[None, :]) % p
    cnt2 = np.bincount(s2.ravel(), minlength=p)
    cone = int(sum(cnt2[t] * cnt2[(-t) % p] for t in range(p)))
    okq.append((cone - 1) // (p - 1) == (p + 1) ** 2)
print("quadric has (p+1)^2 points:", f"{sum(okq)} of {len(okq)} odd primes below 40")
out["quadric a^2+b^2+c^2+d^2 = 0 mod p has (p+1)^2 points"] = f"{sum(okq)} of {len(okq)} odd primes below 40"
json.dump(out, open(os.path.join(HERE, "cubic_crystals.json"), "w"), indent=1, default=str)
