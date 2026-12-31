"""One product with two marks: the partition function and the factor of the L-function at a prime.

For the ring x^N = 1 the coins are the characters r^k with the values v = 2 - c - 1/c.  Frobenius at p sends r^k to
r^(pk).  For a cycle O of it, |O| is the number of its characters and v(O) the sum of their values.  The product

    C_p(t, q) = product over the cycles O of 1 / (1 - t^|O| q^v(O))

is checked here against a direct count: all ways of placing copies on the characters that Frobenius at p leaves
unchanged, marked by t for each copy and by q for the total value.  Its two settings are checked as well:
q = 1 gives the factor of the L-function at p, and a prime with p = 1 modulo N gives the sum of t^k Z_k(q).

Run with: python3 two_marks.py     (a few seconds)
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import cos, gcd, pi, prod

import sympy as sp

q = sp.symbols('q')
K = 4                                                                     # copies counted directly


def cycles(N, p):
    seen, out = set(), []
    for k in range(N):
        if k not in seen:
            cyc, j = [], k
            while j not in seen:
                seen.add(j)
                cyc.append(j)
                j = j * p % N
            out.append(cyc)
    return out


def mul(a, b, order):
    out = [0] * (order + 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if i + j <= order:
                out[i + j] += x * y
    return out


def xi(cyc, weight, order, sign=1):
    """series in t of the product over the cycles: 1/(1 - t^n w) for sign = 1, and 1 - (-t)^n w for sign = -1"""
    out = [1] + [0] * order
    for c in cyc:
        n, w = len(c), prod(weight[k] for k in c)
        if sign == 1:
            factor = [w ** (j // n) if j % n == 0 else 0 for j in range(order + 1)]
        else:
            factor = [1] + [0] * order
            if n <= order:
                factor[n] = -(-1) ** n * w
        out = mul(out, factor, order)
    return out


def kept(N, p, k):
    """the ways of placing k copies on the N characters that Frobenius at p leaves unchanged"""
    return [m for m in combinations_with_replacement(range(N), k) if sorted(j * p % N for j in m) == list(m)]


def shuffle_sign(s, p, N):
    image = [s.index(j * p % N) for j in s]
    return (-1) ** sum(1 for a in range(len(image)) for b in range(a) if image[b] > image[a])


# ------------------------------------------------------------------ exact case: x^6 = 1, whole values
val6 = [0, 1, 3, 4, 3, 1]
w6 = [q ** v_ for v_ in val6]
for p in (5, 7, 11, 13):
    got = [sp.expand(c) for c in xi(cycles(6, p), w6, K)]
    assert all(sp.expand(got[k] - sum(prod(w6[j] for j in m) for m in kept(6, p, k))) == 0 for k in range(K + 1))
at5 = [sp.expand(c) for c in xi(cycles(6, 5), w6, 2)]
at7 = [sp.expand(c) for c in xi(cycles(6, 7), w6, 2)]
assert sorted((len(c), sum(val6[k] for k in c)) for c in cycles(6, 5)) == [(1, 0), (1, 4), (2, 2), (2, 6)]
assert xi(cycles(6, 5), [1] * 6, 4) == mul(mul([1, 1, 1, 1, 1], [1, 1, 1, 1, 1], 4), mul([1, 0, 1, 0, 1], [1, 0, 1, 0, 1], 4), 4)
assert at5[1] == 1 + q ** 4 and at5[2] == sp.expand(1 + q ** 2 + q ** 4 + q ** 6 + q ** 8)
assert at7[1] == sp.expand(1 + 2 * q + 2 * q ** 3 + q ** 4)                                    # Z_1
assert sp.Poly(at7[2], q).all_coeffs()[::-1] == [1, 2, 3, 2, 5, 2, 3, 2, 1]                    # Z_2 with the plus sign

# ------------------------------------------------------------------ rings with values that are not whole numbers
for N in (5, 7, 9, 12, 15):
    val = [2 - 2 * cos(2 * pi * k / N) for k in range(N)]
    for p in (2, 3, 5, 7, 11, 13, 31):
        if gcd(p, N) > 1:
            continue
        cyc = cycles(N, p)
        for x in (0.37, 0.8):
            w = [x ** v_ for v_ in val]
            got = xi(cyc, w, K)
            for k in range(K + 1):
                assert abs(got[k] - sum(prod(w[j] for j in m) for m in kept(N, p, k))) < 1e-9
            # the coefficient of t is the tally of the ring on gcd(N, p - 1) sites
            g = gcd(N, p - 1)
            assert abs(got[1] - sum(x ** (2 - 2 * cos(2 * pi * k / g)) for k in range(g))) < 1e-9
            # the logarithm: characters kept by k steps of Frobenius, with the values along the way
            b = [0] + [sum(prod(w[c * p ** i % N] for i in range(k)) for c in range(N) if c * p ** k % N == c) for k in range(1, K + 1)]
            a = [1.0]
            for n in range(1, K + 1):
                a.append(sum(b[k] * a[n - k] for k in range(1, n + 1)) / n)
            assert all(abs(u - v_) < 1e-9 for u, v_ in zip(a, got))
            # the other coin: sets of characters, each with the sign of the shuffle that Frobenius makes on it
            if N <= 12:
                fermi = xi(cyc, w, N, sign=-1)
                for k in range(N + 1):
                    want = sum(shuffle_sign(s, p, N) * prod(w[j] for j in s) for s in combinations(range(N), k)
                               if sorted(j * p % N for j in s) == list(s))
                    assert abs(fermi[k] - want) < 1e-9
            if N % 2:                                                    # all characters taken: the sign is (p/N)
                top = xi(cyc, w, N, sign=-1)[N]
                assert shuffle_sign(tuple(range(N)), p, N) == sp.jacobi_symbol(p, N)
                assert abs(top - sp.jacobi_symbol(p, N) * x ** (2 * N)) < 1e-9

# ------------------------------------------------------------------ x^5 = 1: the cycles and their value sums
s5 = sp.sqrt(5)
exact5 = [0, (5 - s5) / 2, (5 + s5) / 2, (5 + s5) / 2, (5 - s5) / 2]
assert all(abs(float(e) - (2 - 2 * cos(2 * pi * k / 5))) < 1e-12 for k, e in enumerate(exact5))
sums5 = lambda p: sorted(((len(c), sp.simplify(sum(exact5[k] for k in c))) for c in cycles(5, p)), key=lambda u: (u[0], float(u[1])))
assert cycles(5, 2) == [[0], [1, 2, 4, 3]] and sums5(2) == [(1, 0), (4, 10)]
assert sums5(19) == [(1, 0), (2, 5 - s5), (2, 5 + s5)]
assert sums5(11) == [(1, 0), (1, (5 - s5) / 2), (1, (5 - s5) / 2), (1, (5 + s5) / 2), (1, (5 + s5) / 2)]
assert [sp.expand(c) for c in xi(cycles(5, 2), [q ** e for e in (0, 1, 4, 4, 1)], 5, sign=-1)][5] == -q ** 10   # weights with the sum 10
assert sp.jacobi_symbol(2, 5) == -1
chi3 = lambda p: (0, 1, -1)[p % 3]
for p in sp.primerange(5, 200):                                           # q = 1: the factor of zeta^4 L(chi_-3)^2
    one = xi(cycles(6, p), [1] * 6, 8)
    want = [1] + [0] * 8
    for f in [[1] * 9] * 4 + [[chi3(p) ** j for j in range(9)]] * 2:
        want = mul(want, f, 8)
    assert one == want

# ------------------------------------------------------------------ no relation on x: p^k - 1 characters kept by k steps
for p in (3, 5, 7, 11):
    a = [Fraction(1)]
    for n in range(1, 9):
        a.append(sum((p ** k - 1) * a[n - k] for k in range(1, n + 1)) / n)
    assert a == [1] + [p ** n - p ** (n - 1) for n in range(1, 9)]                                  # (1 - t)/(1 - p t)

print('x^6 = 1 at p = 5:  C_p = 1/((1 - t)(1 - t q^4)(1 - t^2 q^2)(1 - t^2 q^6));  q = 1 gives 1/((1 - t)^2 (1 - t^2)^2)')
print('   coefficient of t:', at5[1], '   of t^2:', at5[2])
print('x^6 = 1 at p = 7:  C_p = sum of t^k Z_k;  Z_1 =', at7[1], '  Z_2 =', at7[2])
print('the product equals the direct count of what Frobenius leaves unchanged, up to', K, 'copies: N = 5, 6, 7, 9, 12, 15')
print('the coefficient of t is the tally of the ring on gcd(N, p - 1) sites; the other coin carries the sign (p/N)')
print('no relation on x: q = 1 gives (1 - t)/(1 - p t), the factor of zeta(s - 1)/zeta(s)')
