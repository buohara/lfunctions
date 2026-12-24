"""Rows 10 and 11: honeycomb and kagome crystals on the translations Z[w]. (run time: 20 s)

Honeycomb: two atoms per translation; the shortest differences join an atom of one kind to three of the other, so
E^2 = (1 + X + Y)(1 + 1/X + 1/Y) = 3 + F, F = sum of chi over the six units (X, Y two characters of Z[w]).
Kagome: three atoms per translation; each atom lies in two triangles of nearest atoms.  With S the sum over a triangle,
Delta = S*S - 2 and S S* = 3 + (honeycomb operator), so E + 2 = 0 or E + 2 = 3 +- |1 + X + Y|.
1. Touching characters: 1 + X + Y = 0 with |X| = |Y| = 1.  2. Frobenius on them.  3. mean of log|E| against L(2, chi_-3).
4. A crystal closed after N translations: number of states of the flat band and at the touching point, by diagonalisation (a check)."""
import json
import numpy as np, sympy as sp
from mpmath import mp, mpf, quad, pi, cos, sin, sqrt, zeta, log, exp
from chain import PRIMES
mp.dps = 30
out = {}
# 1. Y = -1 - X has size 1 only when X + 1/X = -1
X = sp.symbols("X")
out["1 + X + Y = 0 with sizes 1"] = [str(sp.factor(sp.numer(sp.together((1 + X) * (1 + 1 / X) - 1)))), "X = w or w^2, Y = X^2"]
# 2. characters with values in F_p at which 1 + X + Y = 0 and 1 + 1/X + 1/Y = 0 (both factors of E^2)
n = {}
for p in PRIMES:
    if p == 3: continue
    n[p] = sum(1 for x in range(1, p) if (y := (-1 - x) % p) and (1 + pow(x, -1, p) + pow(y, -1, p)) % p == 0)
chi3 = {p: {1: 1, 2: -1}[p % 3] for p in n}
out["characters left in place = 1 + chi_-3(p)"] = f"{sum(n[p] == 1 + chi3[p] for p in n)} of {len(n)}"
out["by hand p=7, p=5"] = [n[7], n[5]]
# 3. mean of log|1 + X + Y| = mean over X of log max(1, |1 + X|)
L2 = (zeta(2, mpf(1) / 3) - zeta(2, mpf(2) / 3)) / 9
m = quad(lambda t: log(2 * cos(t / 2)), [0, pi / 3, 2 * pi / 3]) / pi
out["mean log|E|, honeycomb"] = [mp.nstr(m, 25), "3 sqrt3 L(2,chi_-3)/(4 pi)", mp.nstr(3 * sqrt(3) / (4 * pi) * L2, 25)]
# 4. finite crystals
w = np.exp(2j * np.pi / 3)


def kagome(N):
    H = np.zeros((3 * N * N,) * 2); ix = lambda a, b, s: 3 * ((a % N) * N + b % N) + s
    # atoms at 1/2, w/2, (1+w)/2 plus a + b w; pairs at the shortest distance 1/2
    pos = {(a, b, s): a + b * w + (.5, w / 2, (1 + w) / 2)[s] for a in range(N) for b in range(N) for s in range(3)}
    for (a, b, s), z in pos.items():
        for da in (-1, 0, 1):
            for db in (-1, 0, 1):
                for t in range(3):
                    y = a + da + (b + db) * w + (.5, w / 2, (1 + w) / 2)[t]
                    if abs(abs(y - z) - .5) < 1e-9: H[ix(a, b, s), ix(a + da, b + db, t)] += 1
    return H


for N in (3, 4, 6, 9):
    e = np.linalg.eigvalsh(kagome(N))
    k = np.arange(N) * 2 * np.pi / N
    f = np.abs(1 + np.exp(1j * k)[:, None] + np.exp(1j * k)[None]).ravel()
    pred = np.sort(np.concatenate([np.full(N * N, -2.), 1 + f, 1 - f]))
    out[f"kagome N={N}"] = {"largest error of 3N^2 energies": float(f"{np.abs(e - pred).max():.1e}"), "states at E=-2 (N^2+1)": int((abs(e + 2) < 1e-9).sum()),
                            "states at E=1 (4 if 3 | N)": int((abs(e - 1) < 1e-9).sum()), "top": round(float(e[-1]), 9)}
k = np.arange(300) * 2 * np.pi / 300
f = np.abs(1 + np.exp(1j * k)[:, None] + np.exp(1j * k)[None])
out["honeycomb: energy at K, at the three characters of order 2, at 1"] = [float(f"{f[100, 200]:.1e}"), float(f[150, 0]), float(f[0, 150]), float(f[150, 150]), float(f[0, 0])]
json.dump(out, open("touching.json", "w"), indent=1)
for a in out.items(): print(*a)
