"""Row 5: the grid of equal resistors. Run time: about 30 s.

The nodes are the whole numbers of Q(i); two nodes are joined by a resistor when they differ by a unit 1, i, -1, -i.
A character of the group of nodes is a pair (x, y) = (chi(1), chi(i)) of numbers of size 1.
Power on a character:   E(chi) = 4 - chi(1) - chi(-1) - chi(i) - chi(-i) = 4 - x - 1/x - y - 1/y.
Resistance to node z:   R(z) = mean over the characters of (2 - chi(z) - chi(-z)) / E(chi).
"""
import json, math, random
from mpmath import mp, mpf, pi, quad, cos, sin, sqrt, pslq, nsum, inf, atan2, asinh, sinh, exp, expm1
import sympy as sp
from common import PRIMES, frobenius_on_root

mp.dps = 50
out = {}

# ---- sign and limits of E
random.seed(1)
vals = [4 - 2 * math.cos(random.uniform(0, 2 * math.pi)) - 2 * math.cos(random.uniform(0, 2 * math.pi)) for _ in range(10000)]
out["E on 10000 random characters: min, max"] = [round(min(vals), 6), round(max(vals), 6)]
out["E on the constant potential (x = y = 1)"] = 0
out["E on the alternating potential (x = y = -1)"] = 8


# ---- R(m + n i): the mean over y is Cauchy's residue at the root lam of lam + 1/lam = 4 - x - 1/x inside
# the unit circle: mean over y of y^n / (c - y - 1/y) = lam^|n| / (1/lam - lam).
def R(m, n):
    def f(t):
        if t == 0:
            return mpf(abs(n))
        mu = 2 * asinh(sin(t / 2))                 # lam = e^-mu, and 1/lam - lam = 2 sinh(mu)
        num = -expm1(-abs(n) * mu) + exp(-abs(n) * mu) * 2 * sin(m * t / 2) ** 2      # 1 - lam^n cos(m t)
        return 2 * num / (2 * sinh(mu))
    return quad(f, [0, pi / 8, pi / 4, pi / 2, pi]) / pi


def R_plain(m, n, N=3000):
    """The same mean taken directly over both angles, at N x N angles placed off the point E = 0 (5 digits):
    an independent check of the residue."""
    import numpy as np
    a = (np.arange(N) + 0.5) * 2 * np.pi / N
    A, B = np.meshgrid(a, a, indexing="ij")
    return float(np.mean((1 - np.cos(m * A + n * B)) / (2 - np.cos(A) - np.cos(B))))


r10, r11 = R(1, 0), R(1, 1)
out["R(1) by the residue"] = mp.nstr(r10, 25)
out["R(1+i) by the residue"] = mp.nstr(r11, 25)
out["R(1) directly over both angles"] = round(R_plain(1, 0), 6)
out["R(1+i) directly over both angles"] = round(R_plain(1, 1), 6)
out["R(1) - 1/2"] = mp.nstr(r10 - mpf(1) / 2, 3)
out["R(1+i) - 2/pi"] = mp.nstr(r11 - 2 / pi, 3)
out["mean of |sin| over the circle"] = mp.nstr(quad(lambda a: abs(sin(a)), [0, pi, 2 * pi]) / (2 * pi), 25)

# ---- the algebraic numbers at E = 0.  x + 1/x + y + 1/y = 4 is solved by
# x = -w(w-1)/(w+1), y = (w-1)/(w(w+1)); the solution x = y = 1 is reached at w = i and at w = -i.
w = sp.symbols('w')
xs, ys = -w * (w - 1) / (w + 1), (w - 1) / (w * (w + 1))
out["x + 1/x + y + 1/y - 4 on the parametrisation"] = str(sp.simplify(xs + 1 / xs + ys + 1 / ys - 4))
out["(x, y) at w = i"] = [str(sp.simplify(xs.subs(w, sp.I))), str(sp.simplify(ys.subs(w, sp.I)))]

rows, ok = [], 0
for p in PRIMES[1:]:
    u = {}
    for a in range(1, p):
        t = (a + pow(a, p - 2, p)) % p
        u[t] = u.get(t, 0) + 1
    N = sum(c * u.get((4 - t) % p, 0) for t, c in u.items())
    f = frobenius_on_root(-4, p)
    rows.append([p, N, f])
    ok += (N == p - 3 - f)
out["solutions fixed by Frobenius: [p, N_p, i^p / i]"] = rows
out["N_p = p - 3 - chi_-4(p)"] = f"{ok} of {len(rows)} odd primes below 100"

# ---- the value: L(chi_-4, 1) from its own series, and the angle of 1 + i
L1 = nsum(lambda k: (-1) ** k / (2 * k + 1), [0, inf])
out["L(chi_-4, 1) from its series"] = mp.nstr(L1, 25)
out["L(chi_-4, 1) - angle of (1 + i)"] = mp.nstr(L1 - atan2(1, 1), 3)
out["R(1+i) * 2 L(chi_-4, 1) - 1"] = mp.nstr(r11 * 2 * L1 - 1, 3)

# ---- every R(m + n i) = a + b / (4 L(chi_-4, 1)) with rational a, b
cases, found, table = 0, 0, []
for m in range(1, 7):
    for n in range(0, m + 1):
        v = R(m, n)
        rel = pslq([v, mpf(1), 1 / (4 * L1)], maxcoeff=10 ** 9, maxsteps=10 ** 6)
        cases += 1
        if rel and rel[0] != 0:
            found += 1
            table.append([m, n, str(sp.Rational(-rel[1], rel[0])), str(sp.Rational(-rel[2], rel[0])), mp.nstr(v, 15)])
        else:
            table.append([m, n, None, None, mp.nstr(v, 15)])
out["R(m + n i) = a + b/(4L): [m, n, a, b, value]"] = table
out["R = a + b / (4 L(chi_-4, 1)) with rational a, b"] = f"{found} of {cases} nodes with 0 <= n <= m <= 6"
diag = [t for t in table if t[0] == t[1]]
out["nodes n(1+i) with a = 0"] = f"{sum(1 for t in diag if t[2] == '0')} of {len(diag)}"

json.dump(out, open("row5.json", "w"), indent=1)
for k, v in out.items():
    print(k, ":", v)
