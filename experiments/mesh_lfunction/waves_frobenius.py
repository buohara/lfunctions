"""Checks of docs/WAVES.md: the waves on N sites, their count by the value of D^2, and the cycles of Frobenius.

Run with: python3 waves_frobenius.py     (about a second)
"""
from collections import Counter
from math import cos, isqrt, pi, sqrt


def counts(N, n):
    """number of waves (x, y), x^N = y^N = 1, at each value of -D^2 = (2 - x - 1/x) + n(2 - y - 1/y)"""
    one = [2 - 2 * cos(2 * pi * j / N) for j in range(N)]
    return Counter(round(a + n * b, 9) for a in one for b in one)


def cycles(N, p):
    """cycles of j -> pj on the waves x^j of a ring of N sites"""
    left, out = set(range(N)), []
    while left:
        j = min(left); c = []
        while j in left:
            left.remove(j); c.append(j); j = p * j % N
        out.append(c)
    return out


# 1. the waves on 2 x 2 and 4 x 4 sites
assert counts(2, 1) == {0: 1, 4: 2, 8: 1}
assert counts(2, 2) == {0: 1, 4: 1, 8: 1, 12: 1}
assert counts(4, 1) == {0: 1, 2: 4, 4: 6, 6: 4, 8: 1}
assert counts(4, 2) == {0: 1, 2: 2, 4: 3, 6: 4, 8: 3, 10: 2, 12: 1}

# 2. the long waves: the count at s^2 + n t^2
long_ = lambda n: Counter(s * s + n * t * t for s in range(-9, 10) for t in range(-9, 10))
assert [long_(1)[m] for m in range(7)] == [1, 4, 4, 0, 4, 8, 0]
assert [long_(2)[m] for m in range(7)] == [1, 2, 2, 4, 2, 0, 4]

# 3. five sites: Frobenius at 2 exchanges the two values of -D^2, at 11 it keeps every wave
v = [2 - 2 * cos(2 * pi * j / 5) for j in range(5)]
assert abs(v[1] - (5 - sqrt(5)) / 2) < 1e-12 and abs(v[2] - (5 + sqrt(5)) / 2) < 1e-12
assert cycles(5, 2) == [[0], [1, 2, 4, 3]] and all(len(c) == 1 for c in cycles(5, 11))

# 4. p^k - 1 sites: Frobenius rotates the k digits of the wave number in base p
assert cycles(7, 2) == [[0], [1, 2, 4], [3, 6, 5]]
for p in (2, 3, 5, 7):
    for k in range(1, 5):
        N = p ** k - 1
        for j in range(N):
            top, rest = divmod(j, p ** (k - 1))
            assert p * j % N == rest * p + top
for N, want in ((1, [1, 0, 0, 0]), (3, [1, 1, 0, 0]), (7, [1, 0, 2, 0]), (15, [1, 1, 0, 3])):
    assert [sum(len(c) == l for c in cycles(N, 2)) for l in (1, 2, 3, 4)] == want

# 5. the numbers modulo 5 give the same list as the waves on 4 sites
assert sorted((2 - x - pow(x, -1, 5)) % 5 for x in range(1, 5)) == [round(a, 9) for a in sorted(2 - 2 * cos(2 * pi * j / 4) for j in range(4))]


# 6. one value of D^2: x + 1/x + n(y + 1/y) = 1 on p - 1 and p^2 - 1 sites.  The cycles of length 1 and 2 give the
#    same a as the factor 1/(1 - aT + pT^2); 4 points at infinity are added.
def solutions(p, n):
    r = next(a for a in range(2, p) if pow(a, (p - 1) // 2, p) == p - 1)            # numbers a + b w, w^2 = r
    mul = lambda u, w: ((u[0] * w[0] + r * u[1] * w[1]) % p, (u[0] * w[1] + u[1] * w[0]) % p)
    def inv(u):
        q = pow(u[0] * u[0] - r * u[1] * u[1], -1, p)
        return u[0] * q % p, -u[1] * q % p
    X = [(a, b) for a in range(p) for b in range(p) if a or b]
    s = {u: tuple((c + d) % p for c, d in zip(u, inv(u))) for u in X}
    where = {}
    for u in X: where.setdefault(s[u], []).append(u)
    ninv = pow(n, -1, p)
    sol = [(x, y) for x in X for y in where.get(((1 - s[x][0]) * ninv % p, -s[x][1] * ninv % p), [])]
    power = lambda u: (u[0], -u[1] % p)                                               # u -> u^p
    assert all((power(x), power(y)) in set(sol) for x, y in sol[:20])                 # Frobenius keeps the set
    return sum(power(x) == x and power(y) == y for x, y in sol), len(sol)


for n, table in ((1, {7: 0, 11: -4, 13: -2, 17: 2}), (2, {11: -4, 13: -2, 17: -6})):
    for p, a in table.items():
        one, two = solutions(p, n)
        assert one + 4 == p + 1 - a and two + 4 == p * p + 1 - (a * a - 2 * p), (n, p, one, two)

# 7. the height at m from its prime factors, and the smooth height from all the primes
def sign(p, n):
    """1 when Frobenius at the odd prime p keeps I, I^2 = -n, and -1 when it changes the sign of I; 0 at p | 2n"""
    return 0 if 2 * n % p == 0 else 1 if pow(-n % p, (p - 1) // 2, p) == 1 else -1


def height(m, n):
    """number of (a, b) with a^2 + n b^2 = m, from the factors of m; n = 1 or 2"""
    out, p = 4 if n == 1 else 2, 2
    while m > 1:
        k = 0
        while m % p == 0: m //= p; k += 1
        c = sign(p, n) if p > 2 else 0
        out *= k + 1 if c == 1 else (k + 1) % 2 if c == -1 else 1
        p += 1
    return out


def upto(M, n):
    """number of (a, b) with a^2 + n b^2 <= M"""
    return sum(1 + 2 * isqrt((M - n * b * b)) for b in range(-isqrt(M // n), isqrt(M // n) + 1))


for n in (1, 2):
    direct = Counter(a * a + n * b * b for a in range(-20, 21) for b in range(-20, 21))
    assert all(direct[m] == height(m, n) for m in range(1, 400))
assert height(325, 1) == 24 and height(3, 1) == 0 and height(9, 1) == 4
assert upto(100, 1) == 317 and upto(10000, 1) == 31417

sieve = bytearray([1]) * 1000000
for i in range(2, 1000):
    if sieve[i]: sieve[i * i::i] = bytes(len(range(i * i, 1000000, i)))
for n, start in ((1, 4), (2, 2)):
    prod = start
    for p in range(3, 1000000):
        if sieve[p]:
            prod *= p / (p - sign(p, n))
            if n == 1 and p == 23: assert round(prod, 2) == 3.15
    print(f'n = {n}: product over the primes {prod:.5f}, pi/sqrt(n) {pi / sqrt(n):.5f}, '
          f'height averaged to 10^6 {(upto(10 ** 6, n) - 1) / 10 ** 6:.5f}')
    assert abs(prod - pi / sqrt(n)) < 2e-3 and abs((upto(10 ** 6, n) - 1) / 10 ** 6 - pi / sqrt(n)) < 2e-3
    for q in (0.99, 0.999, 0.9999):
        z = lambda q: 1 + 2 * sum(q ** (a * a) for a in range(1, 700))
        print(f'       q = {q}: (1 - q) Z = {(1 - q) * z(q) * z(q ** n):.5f}')
    assert abs((1 - q) * z(q) * z(q ** n) - pi / sqrt(n)) < 2e-3

# 8. the mean of (-D^2)^2 is 20 for n = 1 and more than two sites; its remainders at 5 and 7 fix it below 35
for N in (3, 4, 6, 10): assert abs(sum(v * v * c for v, c in counts(N, 1).items()) / N ** 2 - 20) < 1e-6
for p in (5, 7):
    one = [(2 - x - pow(x, -1, p)) % p for x in range(1, p)]
    assert sum((a + b) ** 2 for a in one for b in one) * pow((p - 1) ** 2, -1, p) % p == 20 % p
assert [v for v in range(35) if v % 5 == 0 and v % 7 == 6] == [20]

# 9. the objects for x^6 = 1, the rule of Frobenius on v = -D^2 = 2 - x - 1/x, and the values built prime by prime
import sympy as sp

x, t, q = sp.symbols('x t q')
value = lambda u: 2 - u - 1 / u
tally = lambda N: Counter(round(2 - 2 * cos(2 * pi * j / N), 9) for j in range(N))
numeric = lambda roots: Counter({round(float(r), 9): k for r, k in roots.items()})

r = (1 + sp.sqrt(3) * sp.I) / 2                                                      # a root of r^2 - r + 1
assert sp.expand(r * r - r + 1) == 0 and sp.expand(r ** 6) == 1 and sp.simplify(r + 1 / r) == 1
assert [sp.simplify(value(sp.sympify(c))) for c in (1, r, r ** 2, -1, r ** 4, r ** 5)] == [0, 1, 3, 4, 3, 1]
assert tally(6) == {0: 1, 1: 2, 3: 2, 4: 1}

rule = {2: t * (4 - t), 3: t * (3 - t) ** 2, 5: t * (t * t - 5 * t + 5) ** 2}
for p, F in rule.items():
    S, mirror = sum(x ** j for j in range(p)), sum(x ** -j for j in range(p))
    assert sp.expand(x ** p - 1 - (x - 1) * S) == 0 and S.subs(x, 1) == p
    assert sp.simplify(value(x) * S * mirror - value(x ** p)) == 0                    # D^2 is multiplied by S and its mirror
    assert sp.simplify(F.subs(t, value(x)) - value(x ** p)) == 0                      # the rule as a polynomial in v
    assert numeric(sp.roots(F, t)) == tally(p)                                        # its roots are the values for x^p = 1

a, b, u = (5 - sp.sqrt(5)) / 2, (5 + sp.sqrt(5)) / 2, (3 + sp.sqrt(5)) / 2          # x^5 = 1 and p = 2
assert sp.expand(u * (3 - sp.sqrt(5)) / 2) == 1 and sp.expand(a * u - b) == 0 and sp.expand(a * b) == 5
assert sp.expand(rule[2].subs(t, a) - b) == 0 and sp.expand(rule[2].subs(t, b) - a) == 0

assert sp.roots(rule[3], t) == {0: 1, 3: 2} and sp.roots(rule[3] - 4, t) == {4: 1, 1: 2}    # x^6 = 1 from x^2 = 1
for N in (4, 6, 9, 10, 15, 30):                                                      # the same for other N = p M
    p = next(p for p in (2, 3, 5) if N % p == 0)
    F, sent = sp.lambdify(t, rule[p]), Counter()
    for w, m in tally(N).items(): sent[round(F(w), 6)] += m                           # where the rule sends each value
    assert sent == Counter({round(v0, 6): p * m for v0, m in tally(N // p).items()}), N

# every character of x^6 = 1 other than 1 taken any number of times
product = sp.series(1 / ((1 - q) ** 2 * (1 - q ** 3) ** 2 * (1 - q ** 4)), q, 0, 5).removeO()
assert sp.Poly(product, q).all_coeffs()[::-1] == [1, 2, 3, 6, 10]

print('every line of docs/WAVES.md checked')
