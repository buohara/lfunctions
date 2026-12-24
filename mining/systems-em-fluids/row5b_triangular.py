"""Row 5, test of the reading: the same chain on the group Z[w] (six equal resistors at each node). Run time: about 40 s.

The nodes are the whole numbers of Q(w), w^2 + w + 1 = 0; resistors join nodes that differ by a unit (+-1, +-w, +-w^2).
Action: the power, 1/2 sum over resistors of (V_a - V_b)^2.  On a character chi (x = chi(1), y = chi(w)):
    E(chi) = 6 - x - 1/x - y - 1/y - xy - 1/(xy)       (chi(w^2) = chi(-1 - w) = 1/(xy))
    R(m + n w) = mean over characters of (2 - chi(z) - chi(-z)) / E(chi).
Question: the square group gave R in Q + Q/(L(1, chi_-4)).  Does this group give R in Q + Q/(L(1, chi_-3)),
with L(1, chi_-3) = pi/(3 sqrt 3), and does the count of E = 0 modulo p carry chi_-3?
If the values needed only 1/pi, the L-function reading would be idle; the factor sqrt 3 decides it.
"""
import json
from mpmath import mp, mpf, pi, quad, cos, sin, sqrt, pslq, nsum, inf
import sympy as sp
from common import PRIMES, frobenius_on_root, L

mp.dps = 40
out = {}


def R(m, n):
    """Mean over the character angle b by Cauchy's residue, then over a by quadrature.
    With x = e^{ia}, y = e^{ib}: E/2 = c - r cos(b + a/2), c = 3 - cos a, r = 2 cos(a/2)."""
    def f(a):
        c, r = 3 - cos(a), 2 * cos(a / 2)
        if a == 0:
            return mpf(0) if (m, n) == (0, 0) else None
        root = sqrt(2 * (7 - cos(a))) * sin(a / 2)  # sqrt(c^2 - r^2) = sqrt((1 - cos a)(7 - cos a))
        lam = r / (c + root)                       # the root of lam + 1/lam = 2c/r inside the unit circle
        return (1 - cos(m * a - n * a / 2) * lam ** abs(n)) / root
    return quad(f, [0, pi / 16, pi / 4, pi / 2, pi]) / pi


L3 = nsum(lambda k: 1 / (3 * k + 1) ** 1 - 1 / (3 * k + 2), [0, inf])
out["L(chi_-3, 1) from its series"] = mp.nstr(L3, 25)
out["L(chi_-3, 1) * 3 sqrt3 / pi - 1"] = mp.nstr(L3 * 3 * sqrt(3) / pi - 1, 3)

table, ok_L, ok_pi = [], 0, 0
cases = [(m, n) for m in range(1, 6) for n in range(0, m + 1)]
for m, n in cases:
    v = R(m, n)
    rel = pslq([v, mpf(1), 1 / L3], maxcoeff=10 ** 8, maxsteps=10 ** 6)
    relpi = pslq([v, mpf(1), 1 / pi], maxcoeff=10 ** 8, maxsteps=10 ** 6)
    a = b = None
    if rel and rel[0]:
        ok_L += 1
        a, b = str(sp.Rational(-rel[1], rel[0])), str(sp.Rational(-rel[2], rel[0]))
    ok_pi += bool(relpi and relpi[0])
    table.append([m, n, a, b, mp.nstr(v, 20)])
out["R(m + n w) = a + b / L(chi_-3, 1): [m, n, a, b, value]"] = table
out["R in Q + Q/L(1, chi_-3)"] = f"{ok_L} of {len(cases)} nodes 0 <= n <= m <= 5"
out["R in Q + Q/pi (no sqrt 3), coefficients up to 1e8"] = f"{ok_pi} of {len(cases)}"

# ---- E = 0 modulo p: x + 1/x + y + 1/y + xy + 1/(xy) = 6 with x, y nonzero
rows = []
for p in PRIMES[1:]:
    inv = [0] + [pow(a, p - 2, p) for a in range(1, p)]
    N = 0
    for x in range(1, p):
        for y in range(1, p):
            if (x + inv[x] + y + inv[y] + x * y + inv[x * y % p] - 6) % p == 0:
                N += 1
    rows.append([p, N, frobenius_on_root(-3, p)])
out["E = 0 modulo p: [p, N_p, chi_-3(p)]"] = rows
# fit N_p = p + c + e chi_-3(p) on the first two primes p > 3 with chi = +1 and -1, test on the rest
fit = [r for r in rows if r[0] > 3]
c_plus = next(r[1] - r[0] for r in fit if r[2] == 1)
c_minus = next(r[1] - r[0] for r in fit if r[2] == -1)
c, e = (c_plus + c_minus) / 2, (c_plus - c_minus) / 2
passed = sum(1 for r in fit if r[1] == r[0] + c + e * r[2])
out["fitted N_p = p + c + e chi_-3(p)"] = {"c": c, "e": e, "passes": f"{passed} of {len(fit)} primes 5..97 (2 used to fit)"}

json.dump(out, open("row5b.json", "w"), indent=1)
for k, v in out.items():
    print(k, ":", v)
