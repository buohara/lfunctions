"""Checks of docs/WAVES.md: the waves on N sites, their count by the value of D^2, and the cycles of Frobenius.

Run with: python3 waves_frobenius.py     (about a second)
"""
from collections import Counter
from math import cos, pi, sqrt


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

print('every line of docs/WAVES.md checked')
