"""The characters of SU(3) as the whole numbers of Q(omega), with the norm as the value of D^2.

A solution of D f = 0 on SU(3) is a character. On the elements with eigenvalues (x, y, z), x y z = 1, it is a sum
of terms x^m1 y^m2 z^m3, and the number m1 + m2 omega + m3 omega^2 does not change when (1, 1, 1) is added to the
exponents, since 1 + omega + omega^2 = 0. The label (a, b) of a solution, a, b >= 1, is the number
a + b (1 + omega), of norm a^2 + ab + b^2.

Checks:
 1. D^2 on a term: the sum of the squares of the exponents with their mean removed is 2/3 of the norm.
 2. The Casimir number of the solution (a, b) is norm/3 - 1.
 3. The series of the norms is zeta(s) L(s, chi_-3) - zeta(2s); the solutions without charge give
    3^-s zeta(s) L(s, chi_-3) - 9^-s zeta(2s).
 4. The number of solutions of norm n is sum over d | n of chi_-3(d), less 1 where n is a square.
 5. The number of solutions of norm up to X is L(1, chi_-3) X = pi/(3 sqrt 3) X to leading order.
 6. Frobenius: omega^p = omega where p = 1 modulo 3 and omega^2 where p = 2 modulo 3, and a solution of norm p
    exists exactly where p = 1 modulo 3.
 7. The count of points of y^2 = x^3 - 1 modulo p against the number of the solution of norm p plus its mirror:
    p = A^2 + 3 B^2 with A = 1 modulo 3, entry chi_-4(p) 2A.
 8. The coefficient of q^p in eta(3z)^8 against the cube of the number plus the cube of its mirror, and
    coefficient^2 + 108 d^2 = 4 p^3 with d the dimension of the solution of norm p.

Sign and limit: the vacuum (1, 1) has norm 3 and Casimir number 0; the three (2, 1) has norm 7 and 4/3; the eight
(2, 2) has norm 12 and 3. By hand at p = 7: 7 = (-2)^2 + 3, the curve has 4 points and the entry is 4.
"""
import json
from fractions import Fraction

import mpmath as mp

mp.mp.dps = 30
OUT = {}


def chi3(n):
    return (0, 1, -1)[n % 3]


def chi4(n):
    return (0, 1, 0, -1)[n % 4]


def norm3(m1, m2, m3):
    return m1 * m1 + m2 * m2 + m3 * m3 - m1 * m2 - m2 * m3 - m1 * m3


# 1. D^2 on a term
ok = tot = 0
R = range(-6, 7)
for m1 in R:
    for m2 in R:
        for m3 in R:
            mean = Fraction(m1 + m2 + m3, 3)
            sq = sum((m - mean) ** 2 for m in (m1, m2, m3))
            tot += 1
            ok += sq == Fraction(2, 3) * norm3(m1, m2, m3)
OUT["D2_on_a_term"] = [ok, tot]

# 2. Casimir number of (a, b): top exponents (a + b - 2, b - 1, 0), shifted by the vacuum's (2, 1, 0)
ok = tot = 0
for a in range(1, 41):
    for b in range(1, 41):
        top = (a + b - 2, b - 1, 0)
        rho = (2, 1, 0)
        shifted = tuple(t + r for t, r in zip(top, rho))
        cas = Fraction(norm3(*shifted) - norm3(*rho), 3)
        p, q = a - 1, b - 1
        known = Fraction(p * p + q * q + p * q + 3 * p + 3 * q, 3)
        tot += 1
        ok += cas == known == Fraction(a * a + a * b + b * b, 3) - 1 and norm3(*shifted) == a * a + a * b + b * b
OUT["casimir_is_norm_over_3_less_1"] = [ok, tot]

# 3. the series of the norms
rows = []
for s in (2, 3, 4):
    L = mp.nsum(lambda n: 1 / (3 * n + 1) ** s - 1 / (3 * n + 2) ** s, [0, mp.inf])
    direct = mp.nsum(lambda a, b: (a * a + a * b + b * b) ** (-s), [1, mp.inf], [1, mp.inf])
    closed = mp.zeta(s) * L - mp.zeta(2 * s)
    # without charge: a = b modulo 3
    direct0 = mp.nsum(lambda a, k: sum(((a * a + a * b + b * b) ** (-s) if b >= 1 else 0)
                                       for b in ((a % 3 or 3) + 3 * (int(k) - 1),)), [1, mp.inf], [1, mp.inf])
    closed0 = mp.mpf(3) ** (-s) * mp.zeta(s) * L - mp.mpf(9) ** (-s) * mp.zeta(2 * s)
    rows.append({"s": s, "direct": float(direct), "closed": float(closed), "diff": float(abs(direct - closed)),
                 "no_charge_direct": float(direct0), "no_charge_closed": float(closed0),
                 "no_charge_diff": float(abs(direct0 - closed0))})
OUT["series_of_norms"] = rows

# 4. the number of solutions of norm n
NMAX = 3000
count = [0] * (NMAX + 1)
a = 1
while a * a + a + 1 <= NMAX:
    b = 1
    while a * a + a * b + b * b <= NMAX:
        count[a * a + a * b + b * b] += 1
        b += 1
    a += 1
ok = 0
for n in range(1, NMAX + 1):
    r = sum(chi3(d) for d in range(1, n + 1) if n % d == 0)
    sq = int(round(n ** 0.5)) ** 2 == n
    ok += count[n] == r - sq
OUT["solutions_of_norm_n"] = [ok, NMAX]

# 5. density
X = 10 ** 6
tot = 0
a = 1
while a * a + a + 1 <= X:
    disc = 4 * X - 3 * a * a
    b = int((-a + disc ** 0.5) / 2)
    while a * a + a * b + b * b > X:
        b -= 1
    while a * a + a * (b + 1) + (b + 1) ** 2 <= X:
        b += 1
    tot += b
    a += 1
OUT["density"] = {"X": X, "solutions": tot, "ratio": tot / X, "L(1, chi_-3)": float(mp.pi / (3 * mp.sqrt(3)))}

# 6-8. Frobenius, the curve, and eta(3z)^8
PMAX = 1000
primes = [p for p in range(5, PMAX) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
# eta(3z)^8 = q prod (1 - q^(3n))^8
ser = [0] * (PMAX + 1)
ser[0] = 1
for n in range(1, PMAX // 3 + 2):
    for _ in range(8):
        for k in range(PMAX, 3 * n - 1, -1):
            ser[k] -= ser[k - 3 * n]
eta8 = [0] + ser[:PMAX]  # coefficient of q^n is ser[n - 1]

frob = [0, 0]
curve = [0, 0]
form = [0, 0]
dims = [0, 0]
zero = [0, 0]
table = []
for p in primes:
    has_root = any((x * x + x + 1) % p == 0 for x in range(p))
    sols = [(a, b) for a in range(1, int(p ** 0.5) + 1) for b in range(1, a + 1) if a * a + a * b + b * b == p]
    frob[1] += 1
    frob[0] += has_root == (p % 3 == 1) == bool(sols)
    sq = {(y * y) % p: 0 for y in range(p)}
    for y in range(p):
        sq[(y * y) % p] += 1
    pts = 1 + sum(sq.get((x * x * x - 1) % p, 0) for x in range(p))
    entry = p + 1 - pts
    if p % 3 == 2:
        zero[1] += 1
        zero[0] += entry == 0 and eta8[p] == 0
        continue
    A = next(A for A in range(-int(p ** 0.5) - 1, int(p ** 0.5) + 2)
             if A % 3 == 1 and (p - A * A) % 3 == 0 and (p - A * A) >= 0
             and int(round(((p - A * A) // 3) ** 0.5)) ** 2 == (p - A * A) // 3)
    B2 = (p - A * A) // 3
    curve[1] += 1
    curve[0] += entry == chi4(p) * 2 * A
    cube = 2 * (A ** 3 - 9 * A * B2)
    form[1] += 1
    form[0] += eta8[p] == cube
    a, b = sols[0]
    d = a * b * (a + b) // 2
    dims[1] += 1
    dims[0] += eta8[p] ** 2 + 108 * d * d == 4 * p ** 3
    if p < 40:
        table.append({"p": p, "solution": [a, b], "dimension": d, "A": A, "curve_entry": entry,
                      "eta8_coefficient": eta8[p]})
OUT["frobenius_on_omega_and_norm_p"] = frob
OUT["curve_entry_is_number_plus_mirror"] = curve
OUT["eta8_is_cube_plus_mirror_cube"] = form
OUT["eta8_squared_plus_108_d_squared"] = dims
OUT["entries_zero_at_p_2_mod_3"] = zero
OUT["table"] = table

with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    print(k, v)
