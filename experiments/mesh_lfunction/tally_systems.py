"""Checks of docs/lfunction/tally.tex: six systems, each from (G, d, n) to D, its characters, Frobenius and the tally.

Every number of the document is recomputed here with whole numbers and fractions, without the tool of round Z
(mining/z-d/gd.py).  The tallies of signs are counted state by state and compared with roots taken at 90 digits.

The last block checks the lines on the L-function in the README section Characters as Coin Flips.

Run with: python3 tally_systems.py     (a few seconds)
"""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from math import comb, gcd

import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 90
v, t, q, n1, n2 = sp.symbols('v t q n1 n2')
kron = sp.kronecker_product


# ------------------------------------------------------------------ the letters for d = 2, on the products 1, e1, e2, e1^e2
def halves(g):
    """the maps M -> e_i ^ M and M -> e_i . M for the table g of the products e_i . e_j"""
    w1 = sp.Matrix([[0, 0, 0, 0], [1, 0, 0, 0], [0, 0, 0, 0], [0, 0, 1, 0]])
    w2 = sp.Matrix([[0, 0, 0, 0], [0, 0, 0, 0], [1, 0, 0, 0], [0, -1, 0, 0]])
    dot = lambda i: sp.Matrix([[0, g[i][0], g[i][1], 0], [0, 0, 0, -g[i][1]], [0, 0, 0, g[i][0]], [0, 0, 0, 0]])
    W, I = [w1, w2], [dot(0), dot(1)]
    for i in range(2):
        for j in range(2):
            assert (W[i] * W[j] + W[j] * W[i]).is_zero_matrix and (I[i] * I[j] + I[j] * I[i]).is_zero_matrix
            assert sp.simplify(I[i] * W[j] + W[j] * I[i] - g[i][j] * sp.eye(4)).is_zero_matrix
    return W, I


def D_of(g, xs):
    """D = sum of e_i^ (x_i - 1) + e_i. (1 - 1/x_i) on (the four products) x (the columns of the character)"""
    W, I = halves(g)
    one = sp.eye(xs[0].shape[0])
    return sum((kron(W[i], xs[i] - one) + kron(I[i], one - xs[i].inv()) for i in range(2)), sp.zeros(4 * one.shape[0]))


def number_part(g, xs):
    """N = (1/2) sum g_ij (a_i b_j + b_j a_i), a = x - 1, b = 1 - 1/x"""
    one = sp.eye(xs[0].shape[0])
    a, b = [x - one for x in xs], [one - x.inv() for x in xs]
    return sum((g[i][j] * (a[i] * b[j] + b[j] * a[i]) for i in range(2) for j in range(2)), sp.zeros(one.shape[0])) / 2


poly = lambda M: sp.factor(M.charpoly(v).as_expr())
legendre = lambda a, p: 0 if a % p == 0 else 1 if pow(a, (p - 1) // 2, p) == 1 else -1

# ------------------------------------------------------------------ 1. the ring x^N = 1
value = lambda u: 2 - u - 1 / u
x = sp.symbols('x')
rule = {2: v * (4 - v), 3: v * (3 - v) ** 2, 5: v * (v * v - 5 * v + 5) ** 2}
for p, F in rule.items():
    S, mirror = sum(x ** j for j in range(p)), sum(x ** -j for j in range(p))
    assert sp.simplify(F.subs(v, value(x)) - value(x ** p)) == 0 and sp.simplify(value(x) * S * mirror - value(x ** p)) == 0
    assert sp.Poly(F, v, modulus=p) == sp.Poly(v ** p, v, modulus=p)                            # F_p = v^p modulo p
ring = lambda N: Counter(sp.nsimplify(sp.simplify(2 - 2 * sp.cos(2 * sp.pi * j / N))) for j in range(N))
assert ring(6) == {0: 1, 1: 2, 3: 2, 4: 1}
assert ring(5) == {0: 1, (5 - sp.sqrt(5)) / 2: 2, (5 + sp.sqrt(5)) / 2: 2}
a5, b5 = (5 - sp.sqrt(5)) / 2, (5 + sp.sqrt(5)) / 2
assert sp.expand(rule[2].subs(v, a5) - b5) == 0 and sp.expand(rule[3].subs(v, a5) - b5) == 0     # 2 and 3 exchange the two values
for N in (5, 6, 10, 12):
    C = sp.zeros(N)
    for j in range(N): C[(j + 1) % N, j] = 1
    FN = sp.expand(sp.chebyshevt(N, (2 - v) / 2) * -2 + 2)                                      # 2 - x^N - x^-N in v
    assert sp.expand((2 * sp.eye(N) - C - C.T).charpoly(v).as_expr() - (-1) ** (N + 1) * FN) == 0
    for k in range(1, 6):
        direct = (2 * sp.eye(N) - C - C.T) ** k                                                  # the sum of the k-th powers: the diagonal sum
        assert sum(direct[j, j] for j in range(N)) == N * sum((-1 if j * N % 2 else 1) * comb(2 * k, k + j * N) for j in range(-k, k + 1) if 0 <= k + j * N <= 2 * k)
    for m in sp.divisors(N):
        if m >= 2:
            prod = sp.nsimplify(sp.N(sp.prod([2 - 2 * sp.cos(2 * sp.pi * j / m) for j in range(1, m) if gcd(j, m) == 1]), 40), rational=True)
            f = sp.factorint(m)
            assert prod == (list(f)[0] ** 2 if len(f) == 1 else 1)
assert sp.expand(rule[2].subs(v, rule[3]) - rule[3].subs(v, rule[2])) == 0                       # F_6 = F_2 o F_3 = F_3 o F_2
six = [0, 1, 1, 3, 3, 4]
assert sorted(rule[2].subs(v, w) for w in six) == [0, 0, 3, 3, 3, 3]                               # the values of x^3 = 1, each twice
assert sorted(rule[3].subs(v, w) for w in six) == [0, 0, 0, 4, 4, 4]                               # the values of x^2 = 1, each three times
assert sp.expand(sp.prod([v - w for w in six]) + rule[2].subs(v, rule[3])) == 0                    # the polynomial of the six values is -F_2(F_3)
back = lambda F, w: sorted(r_ for r_, mult in sp.roots(sp.Poly(F - w, v)).items() for _ in range(mult))
three = back(rule[3], 0)                                                                           # from the one value 0 of x = 1
assert three == [0, 3, 3] and sorted(r_ for w in three for r_ in back(rule[2], w)) == six           # then the six values of x^6 = 1
print('1. ring: rules at 2, 3, 5; values for N = 5, 6; polynomial, power sums and class products for N = 5, 6, 10, 12')

# ------------------------------------------------------------------ 2. the six-element group
X6, Y6 = sp.Matrix([[0, -1], [1, -1]]), sp.Matrix([[0, 1], [1, 0]])                               # the character of dimension 2, in whole numbers
assert X6 ** 3 == sp.eye(2) and Y6 ** 2 == sp.eye(2) and Y6 * X6 * Y6 == X6.inv() and Y6 * X6 * Y6.inv() == X6 ** 2
c = sp.symbols('c')
el = [(a, b) for a in range(3) for b in range(2)]                                                  # x^a y^b
mul6 = lambda g, h: ((g[0] + (h[0] if g[1] == 0 else -h[0])) % 3, (g[1] + h[1]) % 2)
def left(g, elements, mul):
    M = sp.zeros(len(elements))
    for j, e in enumerate(elements): M[elements.index(mul(g, e)), j] = 1
    return M
xr, yr = left((1, 0), el, mul6), left((0, 1), el, mul6)
assert xr ** 3 == sp.eye(6) and yr * xr * yr == xr.inv()
Ng = number_part([[n1, c], [c, n2]], [xr, yr])
eqs = [e for h in (xr, yr) for e in (h * Ng - Ng * h) if sp.expand(e) != 0]                          # N commutes with G: N is in the centre
assert sp.solve(eqs, c) == {c: -2 * n2 / 3}
g6 = [[n1, -2 * n2 / 3], [-2 * n2 / 3, n2]]
assert poly(-number_part(g6, [xr, yr])) == sp.factor(v * (v - 4 * n2) * (v - 3 * n1) ** 4)
assert sp.simplify(-(n1 * n2 - (2 * n2 / 3) ** 2) + n2 * (9 * n1 - 4 * n2) / 9) == 0                # I^2
for xs, want in (([sp.eye(1), sp.eye(1)], v ** 4), ([sp.eye(1), -sp.eye(1)], (v - 4 * n2) ** 4),
                 ([X6, Y6], ((v - 3 * n1) ** 2 - 3 * n1 * n2) ** 4)):
    D = D_of(g6, xs)
    assert sp.expand((-D * D).charpoly(v).as_expr() - sp.expand(want)) == 0
W_, I_ = halves(g6)
u = (W_[0] + I_[0]) * (W_[1] - I_[1])                                                              # u = (e1^ + e1.)(e2^ - e2.)
D = D_of(g6, [xr, yr])
Bpart = D * D - kron(sp.eye(4), number_part(g6, [xr, yr]))
assert sp.simplify(Bpart - kron(u, (xr - xr.inv()) * yr)).is_zero_matrix                           # B = u (x - 1/x) y
assert sp.simplify(u ** 2 - n1 * n2 * sp.eye(4)).is_zero_matrix
for g, h, sign in ((xr, yr, 1), (xr.inv(), yr.inv(), -1), (yr.inv(), xr, -1), (xr.inv(), yr, -1)):          # the four commutators in B
    assert g * h - h * g == sign * (xr - xr.inv()) * yr
assert ((xr - xr.inv()) * yr) ** 2 == 2 * sp.eye(6) - xr - xr.inv()                                # so B^2 = n1 n2 (2 - x - 1/x)
print('2. six elements: e1.e2 = -(2/3) n2; -N: 0, 4 n2, 3 n1; -D^2 on the matrix character: 3 n1 +- sqrt(3 n1 n2), four times each')
print('   3 is a square modulo p (values kept):', {p: legendre(3, p) for p in (5, 7, 11, 13, 17, 19, 23)})

# ------------------------------------------------------------------ 3. xy = z yx, z^3 = 1
el27 = list(product(range(3), repeat=3))
mul27 = lambda a, b: ((a[0] + b[0]) % 3, (a[1] + b[1]) % 3, (a[2] + b[2] - a[1] * b[0]) % 3)       # x^a y^b z^c with y x = z^-1 x y
idx = {e: i for i, e in enumerate(el27)}
A27 = sp.zeros(27)
for e in el27:
    A27[idx[e], idx[e]] += 4
    for s in ((1, 0, 0), (2, 0, 0), (0, 1, 0), (0, 2, 0)): A27[idx[mul27(s, e)], idx[e]] -= 1
T3 = v * (v - 3) ** 4 * (v - 6) ** 10 * (v * v - 6 * v + 6) ** 6
assert sp.expand(A27.charpoly(v).as_expr() - T3) == 0
assert sp.Poly(T3, v, modulus=3) == sp.Poly(v ** 27, v, modulus=3)
W = sp.Matrix([[0, -1], [1, -1]])                                                                  # a whole-number array with W^2 + W + 1 = 0
shift = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
Xm, Ym, Zm = kron(shift, sp.eye(2)), sp.diag(sp.eye(2), W, W * W), kron(sp.eye(3), W)             # both characters of dimension 3 at once
assert Xm ** 3 == sp.eye(6) and Ym ** 3 == sp.eye(6) and (Xm * Ym == Zm * Ym * Xm or Xm * Ym == Zm.inv() * Ym * Xm)
g1 = [[1, 0], [0, 1]]
assert poly(-number_part(g1, [Xm, Ym])) == sp.factor(((v - 6) * (v * v - 6 * v + 6)) ** 2)
D = D_of(g1, [Xm, Ym])
whole = (v - 6) ** 4 * (v ** 4 - 12 * v ** 3 + 39 * v ** 2 - 36 * v + 9) ** 2
assert sp.expand((-D * D).charpoly(v).as_expr() - sp.expand(whole ** 2)) == 0
r3 = sp.sqrt(3)
assert sp.expand((v * v - (6 + r3) * v + 3) * (v * v - (6 - r3) * v + 3) - (v ** 4 - 12 * v ** 3 + 39 * v ** 2 - 36 * v + 9)) == 0   # v + 3/v = 6 +- sqrt 3
E = sp.symbols('E')
assert sp.expand((E ** 3 - 6 * E - 4).subs(E, 4 - v) + (v - 6) * (v * v - 6 * v + 6)) == 0          # C_3(E) = c with E = 4 - v, c = 4
assert 3 - 2 * sp.cos(sp.pi / 6) == 3 - sp.sqrt(3)                                                # 3 - sqrt 3 = 3 - c - 1/c for c of order 12
print('3. xy = zyx, z^3 = 1: polynomial on the 27 elements; (t - 6)(t^2 - 6t + 6) and t^4 - 12t^3 + 39t^2 - 36t + 9 on a matrix character')
print('   z -> z^p exchanges the two matrix characters:', {p: p % 3 == 2 for p in (5, 7, 11, 13)})

# ------------------------------------------------------------------ 4. x -> ax + b over the field of 5 elements
p = 5
Tm, Mm = sp.zeros(p), sp.zeros(p)                                                                  # t: x -> x + 1, m: x -> 2x, on the five numbers
for a in range(p): Tm[(a + 1) % p, a] = 1; Mm[2 * a % p, a] = 1
assert Tm ** 5 == sp.eye(5) and Mm ** 4 == sp.eye(5) and Mm * Tm * Mm.inv() == Tm ** 2
P5 = (v * v - 9 * v + 15) * (v * v - 9 * v + 19)
assert poly(-number_part(g1, [Tm, Mm])) == sp.factor(v * P5)                                        # the five numbers hold the character 1 and the one of dimension 4
Q5 = v * v - 9 * v + 17
assert sp.expand(Q5 ** 2 - 4 - P5) == 0
assert sp.Poly(P5, v, modulus=5) == sp.Poly(sp.prod([v - (2 - a - pow(a, -1, 5)) for a in range(1, 5)]), v, modulus=5)
assert sp.Poly(P5, v, modulus=5) == sp.Poly(v * (v - 2) ** 2 * (v - 4), v, modulus=5)
D = D_of(g1, [Tm, Mm])
u = v * v - 9 * v
assert sp.expand((-D * D).charpoly(v).as_expr() - sp.expand(v ** 4 * (u * u + 29 * u + 200) ** 4)) == 0
el20 = [(a, b) for a in (1, 2, 4, 3) for b in range(5)]                                            # x -> a x + b
mul20 = lambda g, h: (g[0] * h[0] % 5, (g[0] * h[1] + g[1]) % 5)
t20, m20 = left((1, 1), el20, mul20), left((2, 0), el20, mul20)
assert m20 * t20 * m20.inv() == t20 ** 2 and m20 ** 4 == sp.eye(20)
T20 = (-number_part(g1, [t20, m20])).charpoly(v).as_expr()
assert sp.expand(T20 - v * (v - 2) ** 2 * (v - 4) * P5 ** 4) == 0
assert sp.Poly(T20, v, modulus=5) == sp.Poly((v * (v - 2) ** 2 * (v - 4)) ** 5, v, modulus=5)
for theta in (mp.mpf(2), mp.mpf(-3) / 7):                                                          # without the relation m^4 = 1: m^4 -> theta
    zeta = mp.exp(2j * mp.pi / 5); r = mp.root(theta, 4)
    Tc = mp.diag([zeta, zeta ** 2, zeta ** 4, zeta ** 3])
    Mc = mp.matrix(4, 4)
    for j in range(4): Mc[(j - 1) % 4, j] = r                                                      # m carries the column of zeta^(2k) to that of zeta^k
    assert mp.norm(Mc * Tc * Mc ** -1 - Tc ** 2) < mp.mpf(10) ** -60
    for val in mp.eig(4 * mp.eye(4) - Tc - Tc ** -1 - Mc - Mc ** -1)[0]:
        assert abs((val * val - 9 * val + 17) ** 2 - 2 - theta - 1 / theta) < mp.mpf(10) ** -50
from cypari import pari
quartic = str(sp.expand(Q5 ** 2 - 4)).replace('v', 'x').replace('**', '^')
model = [int(a) for a in list(pari(f'ellminimalmodel(ellinit(ellfromeqn(y^2 - ({quartic}))))'))[:5]]
assert model == [1, 0, 1, -3, 1] and int(pari(f'ellglobalred(ellinit(ellfromeqn(y^2 - ({quartic}))))[1]')) == 105
print('4. x -> ax + b, p = 5: P_5 = (v^2 - 9v + 15)(v^2 - 9v + 19) = Q^2 - 4; whole -D^2: u^2 + 29u + 200, u = v^2 - 9v; curve [1,0,1,-3,1], conductor 105')
print('   squares modulo p:  5:', {p: legendre(5, p) for p in (3, 7, 11, 13, 17, 19)}, ' 21:', {p: legendre(21, p) for p in (11, 13, 17, 19)},
      ' 21 at 41, 61:', (legendre(21, 41), legendre(21, 61)), ' 41:', {p: legendre(41, p) for p in (3, 7, 11, 13)})

# ------------------------------------------------------------------ 5. identical copies of x^6 = 1
vals = [0, 1, 1, 3, 3, 4]
Z1 = lambda j: sum(q ** (j * w) for w in vals)
plus, minus = {0: sp.Integer(1)}, {0: sp.Integer(1)}
for k in range(1, 7):
    plus[k] = sp.expand(sum(Z1(j) * plus[k - j] for j in range(1, k + 1)) / k)
    minus[k] = sp.expand(sum((-1) ** (j - 1) * Z1(j) * minus[k - j] for j in range(1, k + 1)) / k)
    assert plus[k] == sum(c * q ** e for e, c in Counter(sum(vals[i] for i in s) for s in combinations_with_replacement(range(6), k)).items())
    assert minus[k] == sum(c * q ** e for e, c in Counter(sum(vals[i] for i in s) for s in combinations(range(6), k)).items())
assert plus[2] == sp.expand(1 + 2 * q + 3 * q ** 2 + 2 * q ** 3 + 5 * q ** 4 + 2 * q ** 5 + 3 * q ** 6 + 2 * q ** 7 + q ** 8)
assert minus[2] == sp.expand(2 * q + q ** 2 + 2 * q ** 3 + 5 * q ** 4 + 2 * q ** 5 + q ** 6 + 2 * q ** 7)
for pr in (2, 3, 5):
    assert sp.Poly(Z1(pr) - Z1(1) ** pr, q, modulus=pr).is_zero                                    # Z(q^p) = Z(q)^p modulo p
coins = sp.prod([1 + q ** w for w in vals])
assert sp.expand(coins - sum(minus[k] for k in range(7))) == 0                                      # the product of the coins is the tally of any number of copies, sign -
bias = [sp.Rational(1, 2) ** w / (1 + sp.Rational(1, 2) ** w) for w in vals]
assert bias == [sp.Rational(1, 2)] + [sp.Rational(1, 3)] * 2 + [sp.Rational(1, 9)] * 2 + [sp.Rational(1, 17)]
assert sum(b * w for b, w in zip(bias, vals)) == sp.Rational(80, 51) == (q * sp.diff(sp.log(coins), q)).subs(q, sp.Rational(1, 2))
settled = sp.series(1 / ((1 - q) ** 2 * (1 - q ** 3) ** 2 * (1 - q ** 4)), q, 0, 5).removeO()
assert [plus[5].coeff(q, e) for e in range(5)] == [settled.coeff(q, e) for e in range(5)] == [1, 2, 3, 6, 10]
print('5. copies of x^6 = 1: both signs from one copy by q -> q^j alone, k = 1 to 6, equal the direct counts; coins: mean total 80/51 at q = 1/2')

# ------------------------------------------------------------------ 6. signs on N x M places
def states(N, M):
    n = N * M; s = np.arange(2 ** n, dtype=np.int64)
    sign = lambda i, j: (s >> ((i % N) * M + j % M)) & 1
    Hval = sum((sign(i, j) ^ sign(i + 1, j)) + (sign(i, j) ^ sign(i, j + 1)) for i in range(N) for j in range(M))
    return [int(c) for c in np.bincount(Hval, minlength=2 * n + 1)]


def pmul(a, b):
    out = [mp.mpf(0)] * (len(a) + len(b) - 1)
    for i, s in enumerate(a):
        for j, w in enumerate(b): out[i + j] += s * w
    return out


def piece(N, M, a, b):
    """the root with first coefficient 1 of the product of f over x^N = a, y^M = b"""
    P = [mp.mpf(1)]
    for j in range(N):
        for k in range(M):
            s = 2 * mp.cos((2 * j + (a < 0)) * mp.pi / N) + 2 * mp.cos((2 * k + (b < 0)) * mp.pi / M)
            P = pmul(P, [1, -s, 2, s, 1])                                                          # (1 + q^2)^2 - q(1 - q^2)(x + 1/x + y + 1/y)
    r = [mp.mpf(0)] * (2 * N * M + 1); r[0] = mp.mpf(1)
    for k in range(1, len(r)): r[k] = (P[k] - sum(r[i] * r[k - i] for i in range(1, k))) / 2
    assert max(abs(s - mp.nint(s)) for s in r) < mp.mpf(10) ** -40
    return [int(mp.nint(s)) for s in r]


assert sp.expand((1 + q * q) ** 2 - 4 * q * (1 - q * q) - (1 - 2 * q - q * q) ** 2) == 0            # f at x = y = 1 is m^2
tallies = {}
pieces = {}
for N, M in ((2, 2), (2, 3), (3, 3), (3, 4), (4, 4), (3, 5), (2, 6), (2, 9), (3, 7)):
    tallies[N, M] = direct = states(N, M)
    four = [piece(N, M, a, b) for a in (1, -1) for b in (1, -1)]
    pieces[N, M] = dict(zip(((1, 1), (1, -1), (-1, 1), (-1, -1)), four))
    assert [sum(P[k] for P in four) for k in range(2 * N * M + 1)] == [2 * s for s in direct], (N, M)
    if N % 2 and M % 2:
        perm = [(2 * i % N) * M + 2 * j % M for i in range(N) for j in range(M)]
        frob2 = sp.combinatorics.Permutation(perm).signature()
        assert frob2 == (1 if N * M % 8 in (1, 7) else -1)
        at_i = sum(s * (1, 0, -1, 0)[e % 4] for e, s in enumerate(direct))
        assert at_i == (1 if N * M % 8 in (1, 7) else -1) * 2 ** ((N * M + 2 * gcd(N, M) - 1) // 2)
for (N, M), pr in (((2, 2), 3), ((2, 3), 3)):                                                       # a size p times longer, modulo p
    short, long_ = tallies[N, M], tallies[N, M * pr]
    assert [s % pr for s in long_] == [short[e // pr] % pr if e % pr == 0 else 0 for e in range(len(long_))]
imul = lambda a, b: [sum(a[i] * b[k - i] for i in range(len(a)) if 0 <= k - i < len(b)) for k in range(len(a) + len(b) - 1)]
for N, M in ((2, 2), (2, 3)):                                                                     # the prime 2 on the first length
    for b in (1, -1):
        assert piece(2 * N, M, 1, b) == imul(pieces[N, M][1, b], pieces[N, M][-1, b])
show = lambda z: ' + '.join(f'{s}q^{e}' if e else str(s) for e, s in enumerate(z) if s)
print('6. signs: half the sum of the four roots equals the count of all states for 2x2, 2x3, 3x3, 3x4, 4x4, 3x5, 2x6, 2x9, 3x7')
print('   Z(i) for 3x3, 3x5, 3x7:', [sum(s_ * (1, 0, -1, 0)[e % 4] for e, s_ in enumerate(tallies[k])) for k in ((3, 3), (3, 5), (3, 7))])
print('   2 x 2:', show(tallies[2, 2]))
print('   3 x 3:', show(tallies[3, 3]))
print('every line of docs/lfunction/tally.tex checked')


# ------------------------------------------------------------------ the coins of the L-function (README, Characters as Coin Flips)
def cycles(N, p):
    """the cycles of c -> c^p on the N characters r^k of x^N = 1, each as the list of its k"""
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


chi3 = lambda p: (0, 1, -1)[p % 3]
assert sorted(map(len, cycles(6, 5))) == [1, 1, 2, 2] and sorted(map(len, cycles(6, 7))) == [1] * 6
assert sorted(cycles(6, 5)) == [[0], [1, 5], [2, 4], [3]]
for p in sp.primerange(5, 200):                                                                     # one coin for each cycle
    coins_p = sp.prod([1 - t ** len(c) for c in cycles(6, p)])
    assert sp.expand(coins_p - (1 - t) ** 4 * (1 - chi3(p) * t) ** 2) == 0
assert cycles(5, 2) == [[0], [1, 2, 4, 3]]
lo, hi = (5 - sp.sqrt(5)) / 2, (5 + sp.sqrt(5)) / 2
val5 = lambda k: sp.nsimplify(sp.simplify(2 - 2 * sp.cos(2 * sp.pi * k / 5)), [sp.sqrt(5)])
assert [sp.simplify(val5(k) - w) for k, w in zip((1, 2, 4, 3), (lo, hi, lo, hi))] == [0] * 4
assert sp.simplify(lo * (4 - lo) - hi) == 0 and sp.simplify(hi * (4 - hi) - lo) == 0
F = {2: lambda w: w * (4 - w), 3: lambda w: w * (3 - w) ** 2, 5: lambda w: w * (w * w - 5 * w + 5) ** 2}
for N in (5, 6, 7, 12):                                                                             # D^2 commutes with Frobenius
    for p, rule in F.items():
        for k in range(N):
            c = mp.e ** (2j * mp.pi * k / N)
            assert abs((2 - c ** p - c ** -p) - rule(2 - c - 1 / c)) < mp.mpf(10) ** -60


def sign_of_doubling(N, M):
    """sign of the permutation (a, b) -> (2a, 2b) of the N M characters of the translations"""
    places = [(a, b) for a in range(N) for b in range(M)]
    image = [places.index((2 * a % N, 2 * b % M)) for a, b in places]
    return sp.combinatorics.Permutation(image).signature()


at_i = lambda k: sum(s_ * (1, 0, -1, 0)[e % 4] for e, s_ in enumerate(tallies[k]))
for (N, M), expected in (((3, 3), 128), ((3, 5), 256), ((3, 7), -2048)):
    assert at_i((N, M)) == expected == sign_of_doubling(N, M) * 2 ** ((N * M + 2 * gcd(N, M) - 1) // 2)
print('7. coins of the L-function: x^6 = 1 has the factor 1/((1 - t)^4 (1 - chi(p) t)^2) from the cycles at every prime from 5 to 199;')
print('   x^5 = 1 at 2: one cycle t, t^2, t^4, t^3 with the values (5 -+ sqrt 5)/2 exchanged by F_2; v(c^p) = F_p(v(c)) for N = 5, 6, 7, 12;')
print('   Z(i) = sign of Frobenius at 2 times a power of 2:', [at_i(k) for k in ((3, 3), (3, 5), (3, 7))])
print('the lines on the L-function in the README section Characters as Coin Flips checked')

# ------------------------------------------------------------------ 8. class sums and counts, expectation values, factors at a prime
half = sp.Rational(1, 2)
mean_of = lambda Z: sp.nsimplify((q * sp.diff(Z, q) / Z).subs(q, half))
coin_mean = lambda values: sum(w * half ** w / (1 + half ** w) for w in values)
one_mean = lambda values: sum(w * half ** w for w in values) / sum(half ** w for w in values)


def class_sizes(elements, mul, identity):
    inverse = {g: next(h for h in elements if mul(g, h) == identity) for g in elements}
    found = {frozenset(mul(mul(h, g), inverse[h]) for h in elements) for g in elements}
    return found


# the ring of six
assert sp.Poly(sp.expand(sp.prod([1 + q ** w for w in vals])), q).all_coeffs()[::-1] == [2, 4, 2, 4, 10, 8, 4, 8, 10, 4, 2, 4, 2]
assert sum(vals) == 12 == 6 * comb(2, 1) and sum(w * w for w in vals) == 36 == 6 * comb(4, 2)
assert one_mean(vals) == sp.Rational(32, 37) == mean_of(plus[1])
assert [F[5](w) for w in (0, 1, 3, 4)] == [0, 1, 3, 4]                                                # F_5 leaves the whole values in place
# the six elements: numbers on the class sums A = x + 1/x and K = y + xy + y/x
A6, K6 = xr + xr.inv(), yr + xr * yr + xr.inv() * yr
assert A6 * A6 == 2 * sp.eye(6) + A6 and A6 * K6 == 2 * K6 == K6 * A6 and K6 * K6 == 3 * sp.eye(6) + 3 * A6
assert all(A6 * h == h * A6 and K6 * h == h * K6 for h in (xr, yr))
assert sorted(map(len, class_sizes(el, mul6, (0, 0)))) == [1, 2, 3]
a_, k_ = sp.symbols('a_ k_')
found6 = {(s[a_], s[k_]) for s in sp.solve([a_ ** 2 - a_ - 2, a_ * k_ - 2 * k_, k_ ** 2 - 3 - 3 * a_], [a_, k_], dict=True)}
assert found6 == {(2, 3), (2, -3), (-1, 0)}
for (aa, kk), count, mS, B2 in (((2, 3), 1, 0, 0), ((2, -3), 1, 4 * n2, 0), ((-1, 0), 4, 3 * n1, 3 * n1 * n2)):
    assert sp.Rational(6) / (1 + sp.Rational(aa * aa, 2) + sp.Rational(kk * kk, 3)) == count
    assert sp.expand((n1 - 2 * n2 / 3) * (2 - aa) + 2 * n2 / 3 * (3 - kk) - mS) == 0 and sp.expand(n1 * n2 * (2 - aa) - B2) == 0
assert sp.Rational(-2, 3) / sp.sqrt(1 * 1) == sp.Rational(-2, 3)                                     # the cosine for n1 = n2
six_el = [0, 4, 3, 3, 3, 3]
assert coin_mean(six_el) == sp.Rational(80, 51) and one_mean(six_el) == sp.Rational(28, 25)
assert [legendre(3, pr) for pr in (5, 7, 17, 19)] == [-1] * 4 and [legendre(3, pr) for pr in (11, 13, 23)] == [1] * 3
tt = sp.symbols('tt')
for pr in sp.primerange(5, 100):                                                                     # the 24 values with the letters
    chi = legendre(3, pr)
    cyc_factor = (1 - tt) ** 8 * ((1 - tt) ** 16 if chi == 1 else (1 - tt ** 2) ** 8)
    assert sp.expand(cyc_factor - (1 - tt) ** 16 * (1 - chi * tt) ** 8) == 0
# the 27 elements
cl27 = class_sizes(el27, mul27, (0, 0, 0))
assert sorted(map(len, cl27)) == [1] * 3 + [3] * 8 and frozenset({(1, 0, 0), (1, 0, 1), (1, 0, 2)}) in cl27
assert sp.Rational(27) / (1 + 1 + 1) == 9 and sp.Rational(27) / (3 * 1 + 8 * sp.Rational(9, 3)) == 1 and 9 * 1 + 2 * 9 == 27
r3 = sp.sqrt(3)
v27 = [0] + [3] * 4 + [6] * 10 + [3 - r3] * 6 + [3 + r3] * 6
assert sp.expand(sp.prod([v - w for w in set(v27)]) - v * (v - 3) * (v - 6) * (v * v - 6 * v + 6)) == 0
assert abs(sp.N(coin_mean(v27)) - 5.5181936) < 1e-6 and abs(sp.N(one_mean(v27)) - 1.5239313) < 1e-6
assert legendre(3, 7) == -1 and 7 % 3 == 1 and (3 - r3) + (3 + r3) == 6 and 1 + 4 + 10 == 15         # C_7: characters in place, values exchanged
# the 20 maps
cl20 = class_sizes(el20, mul20, (1, 0))
assert sorted(map(len, cl20)) == [1, 4, 5, 5, 5] and frozenset({(1, b) for b in range(1, 5)}) in cl20
assert sp.Rational(20) / (1 + sp.Rational(1, 4)) == 16 and sp.Rational(20) / (1 + sp.Rational(16, 4) + 3 * sp.Rational(25, 5)) == 1
v20 = [0, 2, 2, 4] + [r_ for r_ in sp.roots(sp.Poly(P5, v)) for _ in range(4)]
assert abs(sp.N(coin_mean(v20)) - 4.4821594) < 1e-6 and abs(sp.N(one_mean(v20)) - 1.7622307) < 1e-6
assert legendre(21, 61) == -1 and legendre(5, 61) == 1 and 61 % 4 == 1 and legendre(21, 41) == 1 and legendre(5, 41) == 1
assert 1 + 2 + 1 + 8 == 12                                                                         # C_61 at q = 1: twelve values in place, four pairs
# identical copies, and the signs
assert mean_of(plus[2]) == sp.Rational(1340, 881) and mean_of(minus[2]) == sp.Rational(257, 122)
assert mean_of(sp.expand(plus[1] ** 2)) == 2 * sp.Rational(32, 37)
Zs = {k: sum(s_ * q ** e for e, s_ in enumerate(tallies[k])) for k in ((2, 2), (3, 3))}
assert mean_of(Zs[2, 2]) == sp.Rational(392, 353) and mean_of(Zs[3, 3]) == sp.Rational(34596, 9859)
assert sp.degree(Zs[2, 2], q) == 8 and sp.degree(Zs[3, 3], q) == 12 and abs(34596 / 9859 - 3.509) < 5e-4
print('8. counts by class sums: 1, 1, 4 of 6; 1 (nine times), 9, 9 of 27; 1 (four times), 16 of 20')
print('   mean totals at q = 1/2: ring 80/51, six elements 80/51, 27 elements 5.518, 20 maps 4.482; copies 1340/881 and 257/122; signs 392/353 and 34596/9859')
# ------------------------------------------------------------------ 9. the paragraphs In the Laboratory
from math import cos, exp, log, pi, sin, sqrt  # noqa: E402

ring_values = lambda N: sorted(round(2 - 2 * cos(2 * pi * k / N), 9) for k in range(N))
for N in range(3, 21):                                                    # closed fillings of a ring, two electrons on a wave
    vals_N, closed, filled = ring_values(N), [], 0
    for w in sorted(set(vals_N)):
        filled += 2 * vals_N.count(w)
        if filled < 2 * N: closed.append(filled)
    assert closed == [4 * n + 2 for n in range(len(closed))], N
assert [round(w, 2) for w in sorted(set(ring_values(5)))] == [0, 1.38, 3.62]
assert [round(w, 2) for w in sorted(set(ring_values(7)))] == [0, 0.75, 2.45, 3.80]
fill = lambda N, k: sorted(sum(([w] * 2 for w in ring_values(N)), []))[:k]      # the k lowest places, two on a wave
assert fill(6, 6) == [0, 0, 1, 1, 1, 1] and ring_values(6)[3] - ring_values(6)[2] == 2          # benzene: closed, gap 2b
assert len(set(fill(5, 6))) == 2 and fill(5, 6).count(fill(5, 6)[-1]) == 4                      # five with six: closed
assert fill(7, 8).count(fill(7, 8)[-1]) == 2 and ring_values(7).count(fill(7, 8)[-1]) == 2      # seven with eight: half of a pair
assert round(12.38 - 9.24, 1) == 3.1                                      # E1 in eV from the two measured energies of removal
# ammonia: levels of 1 or 2 states (counts 1, 1, 4); six states in four levels are 1 + 1 + 2 + 2
assert [(a_, b_) for a_ in range(5) for b_ in range(5) if a_ + b_ == 4 and a_ + 2 * b_ == 6] == [(2, 2)]
# the two coins: mean number of copies on one wave
u = sp.Symbol('u', positive=True)
assert sp.simplify(sp.diff(sp.log(1 / (1 - t * u)), t).subs(t, 1) - u / (1 - u)) == 0
assert sp.simplify(sp.diff(sp.log(1 + t * u), t).subs(t, 1) - u / (1 + u)) == 0
x_ = sp.Symbol('x', positive=True)
assert sp.simplify((u / (1 - u)).subs(u, sp.exp(-x_)) - 1 / (sp.exp(x_) - 1)) == 0
assert sp.simplify((u / (1 + u)).subs(u, sp.exp(-x_)) - 1 / (sp.exp(x_) + 1)) == 0
# the magnet: mu = 0 at q = sqrt 2 - 1, kT = 2.269 J; heat capacity for each place from Z
assert sp.simplify((1 - 2 * q - q * q).subs(q, sp.sqrt(2) - 1)) == 0 and abs(2 / log(1 + sqrt(2)) - 2.269) < 5e-4


def ln_Z(N, M, lq):
    """the logarithm of half the sum of the four roots, at q = exp(lq)"""
    qq = exp(lq)
    j, k = np.meshgrid(np.arange(N), np.arange(M), indexing='ij')
    logs = []
    for a in (0, 1):
        for b in (0, 1):
            w = 2 * np.cos((2 * j + a) * np.pi / N) + 2 * np.cos((2 * k + b) * np.pi / M)
            logs.append(0.5 * np.log((1 + qq * qq) ** 2 - qq * (1 - qq * qq) * w).sum())
    top = max(logs)
    signs = [-1 if 1 - 2 * qq - qq * qq < 0 else 1, 1, 1, 1]                 # the root of mu^2 is mu
    return top + log(sum(s_ * exp(l - top) for s_, l in zip(signs, logs)) / 2)


def heat(N, M, T, h=1e-3):
    lq = -2 / T
    return lq * lq * (ln_Z(N, M, lq + h) - 2 * ln_Z(N, M, lq) + ln_Z(N, M, lq - h)) / (h * h) / (N * M)


def heat_exact(tally, T, places):
    qq = exp(-2 / T); z = sum(s_ * qq ** e for e, s_ in enumerate(tally))
    m1 = sum(e * s_ * qq ** e for e, s_ in enumerate(tally)) / z; m2 = sum(e * e * s_ * qq ** e for e, s_ in enumerate(tally)) / z
    return (2 / T) ** 2 * (m2 - m1 * m1) / places


assert all(abs(heat(4, 4, T) - heat_exact(tallies[4, 4], T, 16)) < 1e-5 for T in (1.5, 2.0, 2.44, 3.0))   # the roots against the count
peaks = {}
for n_ in (4, 8, 32):
    grid = [2.2 + 0.002 * i for i in range(151)]
    c_ = [heat(n_, n_, T) for T in grid]
    peaks[n_] = (round(grid[c_.index(max(c_))], 2), round(max(c_), 2))
assert peaks == {4: (2.44, 0.82), 8: (2.36, 1.19), 32: (2.29, 1.90)}, peaks
# benzene, line by line, with its units: eV, K, nm, kcal/mol (the flip of ammonia left the note on 2026-12-29)
h_planck, k_boltz, e_charge, R_gas = 6.62607015e-34, 1.380649e-23, 1.602176634e-19, 8.314462618
c_light, avogadro = 299792458.0, 6.02214076e23
assert ring_values(2) == [0, 4] and round(e_charge * 1e19, 3) == 1.602
assert [round(2 * cos(pi * k / 3)) for k in range(6)] == [2, 1, -1, -2, -1, 1]                # c + 1/c on the six waves
assert [round(2 - 2 * cos(pi * k / 3)) for k in range(6)] == [0, 1, 3, 4, 3, 1]               # the values, in the order of k
# the field of x^6 = 1: the numbers a + b r with r^2 = r - 1; D on the wave c = r (note, 2026-12-30)
r6, a_, b_ = sp.Rational(1, 2) + sp.sqrt(3) / 2 * sp.I, sp.Symbol('a'), sp.Symbol('b')
zero = lambda expr: sp.simplify(sp.expand(expr)) == 0
assert zero(r6**2 - (r6 - 1)) and zero(1 / r6 - (1 - r6)) and zero(r6**6 - 1)                    # r^2 = r - 1, 1/r = 1 - r
assert zero((a_ + b_ * r6) * (a_ + b_ - b_ * r6) - (a_**2 + a_ * b_ + b_**2))                    # the inverse of a + b r stays in the field
assert zero((r6 - 1) - r6**2) and zero((1 - 1 / r6) - r6)                                        # D = r^2 e^ + r e. on c = r
assert zero((r6 - 1) * (1 - 1 / r6) + 1) and zero(r6**3 + 1) and zero((2 - r6 - 1 / r6) - 1)     # D^2 = r^3 = -1 = -v(r), so 1/D = -D
assert all(zero((c_ - 1) * (1 - 1 / c_) + (2 - c_ - 1 / c_)) for c_ in [r6**k for k in range(1, 6)])
E0_bz, E1_bz = -12.38, round(12.38 - 9.24, 2)                                                 # eV, from the two removal energies
assert E1_bz == 3.14 and [round(E0_bz + E1_bz * w, 2) for w in (0, 1, 3, 4)] == [-12.38, -9.24, -2.96, 0.18]
kB_eV = k_boltz / e_charge                                                                    # Boltzmann's constant in eV/K
assert round(kB_eV * 1e5, 3) == 8.617 and round(kB_eV * 300, 5) == 0.02585
assert round(E1_bz / (kB_eV * 300), 1) == 121.5 == round(E1_bz / 0.02585, 1)
q_bz = exp(-E1_bz / (kB_eV * 300))
assert '%.1e' % q_bz == '1.8e-53'
hc_eV_nm = h_planck * c_light / e_charge * 1e9
assert round(hc_eV_nm, 1) == 1239.8 and round(hc_eV_nm / (2 * E1_bz)) == 197 == round(1239.8 / 6.28)
assert [round(hc_eV_nm / lam, 2) for lam in (253, 200, 178)] == [4.90, 6.20, 6.97]
eV_kcal_mol = e_charge * avogadro / 4184                                                      # one eV for each molecule in kcal/mol
assert round(eV_kcal_mol, 2) == 23.06 and round(2 * E1_bz * eV_kcal_mol, 1) == 144.8 == round(6.28 * 23.06, 1)
# the six electrons of benzene: the coins of the ring of six squared for the two settings of the spin
t6, q6 = sp.symbols('t6 q6')
Z6 = sp.Poly(sp.expand(((1 + t6) * (1 + t6 * q6) ** 2 * (1 + t6 * q6 ** 3) ** 2 * (1 + t6 * q6 ** 4)) ** 2), t6).coeff_monomial(t6 ** 6)
Z6 = sp.Poly(Z6, q6)
assert Z6.eval(1) == 924 and Z6.degree() == 20
assert [Z6.coeff_monomial(q6 ** k) for k in (3, 4, 5, 6, 7, 8, 19, 20)] == [0, 1, 0, 16, 16, 40, 0, 1]
assert '%.0e' % (16 * q_bz ** 2) == '5e-105'
# the calibration in the unit E1: one measurement for the unit, one for the zero, the others as pure ratios
assert round(12.38 / E1_bz, 2) == 3.94                                                        # the zero, E0 = -3.94 units
assert [round(hc_eV_nm / lam / E1_bz, 2) for lam in (253, 200, 178)] == [1.56, 1.97, 2.22]    # the light absorbed; the chain says 2
assert round((3 * 28.6 - 49.8) / eV_kcal_mol / E1_bz, 2) == 0.50                              # the heat; the chain says 2
assert round(hc_eV_nm / E1_bz) == 395 and round(E1_bz * eV_kcal_mol, 1) == 72.4
h_eV_s = h_planck / e_charge                                                                  # Planck's constant in eV s: an energy is an inverse time
assert '%.3e' % h_eV_s == '4.136e-15' and '%.2e' % (E1_bz / h_eV_s) == '7.59e+14' == '%.2e' % (c_light / 395e-9)
# momentum and energy as the differences of a character along space and along time (note, 2026-12-31)
c_s, w_s, n0_s, mu_s, v_s = sp.symbols('c_s w_s n0_s mu_s v_s', positive=True)
val = lambda z: (1 - z) * (1 - 1 / z)                                                         # the squared size of the difference z - 1
# D^2 for a letter of space of square 1 and a letter of time of square -n0, with nothing between them
assert zero((c_s - 1) * (1 - 1 / c_s) - n0_s * (w_s - 1) * (1 - 1 / w_s) - (n0_s * val(w_s) - val(c_s)))
assert zero(val(w_s) - val(c_s) + (w_s - c_s) * (w_s - 1 / c_s) / w_s)                          # v(w) = v(c) exactly for w = c or w = 1/c
sizes6 = [sqrt(max(2 - 2 * cos(pi * k / 3), 0.0)) for k in range(6)]                           # the sizes of c - 1 on the six waves
assert all(abs(a - b) < 1e-12 for a, b in zip(sizes6, [0, 1, sqrt(3), 2, sqrt(3), 1]))           # 0, 1, sqrt 3, 2, sqrt 3, 1
assert all(abs(a - 2 * sin(pi * k / 6)) < 1e-12 for k, a in enumerate(sizes6))                   # the frequencies of six masses on springs, 2 sin(pi k/6)
shell = sp.series(sp.sqrt((mu_s + v_s) / n0_s), v_s, 0, 2).removeO()                           # a mass: n0 v(w) = mu + v(c)
assert zero(shell - (sp.sqrt(mu_s / n0_s) + v_s / (2 * sp.sqrt(mu_s * n0_s))))
# entropy and temperature from a count: a hundred things with the count 1 + q each
from math import comb
W100 = [comb(100, n) for n in range(101)]
assert sp.Rational(W100[21], W100[20]) == sp.Rational(80, 21)                                  # one more unit multiplies the number of ways by 1/q
q100 = sp.Rational(21, 80)
weights = [W100[n] * q100 ** n for n in range(101)]
assert weights[20] == weights[21] == max(weights)                                             # the two most likely totals
assert round(1 / log(80 / 21), 2) == 0.75 and q100 / (1 + q100) == sp.Rational(21, 101)
assert sum(n * x for n, x in enumerate(weights)) / sum(weights) == sp.Rational(2100, 101) and round(2100 / 101, 1) == 20.8
split = [comb(100, a) * comb(50, 30 - a) for a in range(31)]
assert split.index(max(split)) == 20                                                          # two systems sharing the total 30: 20 and 10
ring6 = sorted(ring_values(6))
assert ring6[1] - ring6[0] == 1 and ring6[3] - ring6[2] == 2 and 6 - sum(fill(6, 6)) == 2     # the ratio 1 : 2 : 2
assert round(k_boltz * 300 / e_charge, 4) == 0.0259 and 118 < (12.38 - 9.24) / 0.0259 < 122   # kT in eV; benzene, E1/kT about 120
# one wave taken any number of times: mean and spread of n with the odds u^n; diamond with one frequency
for u_ in (0.3, 0.8):
    odds = [u_ ** n for n in range(2000)]
    mean_n = sum(n * o for n, o in enumerate(odds)) / sum(odds)
    spread = sum(n * n * o for n, o in enumerate(odds)) / sum(odds) - mean_n ** 2
    assert abs(mean_n - u_ / (1 - u_)) < 1e-9 and abs(spread - u_ / (1 - u_) ** 2) < 1e-9
ratio = 1320 / 298; u_ = exp(-ratio); part = ratio ** 2 * u_ / (1 - u_) ** 2
assert round(ratio, 2) == 4.43 and round(u_, 4) == 0.0119 and round(part, 3) == 0.240
assert round(3 * R_gas, 1) == 24.9 and round(part * 3 * R_gas, 2) == 5.98
assert abs(0.01 ** 2 * exp(-0.01) / (1 - exp(-0.01)) ** 2 - 1) < 1e-4                         # a hot crystal: C is near 3R
# pairs of identical nuclei with n states each: n(n + 1)/2 and n(n - 1)/2
for n_states, plus_, minus_ in ((2, 3, 1), (3, 6, 3)):
    assert sp.series(1 / (1 - t) ** n_states, t, 0, 3).removeO().coeff(t, 2) == plus_ == n_states * (n_states + 1) // 2
    assert sp.expand((1 + t) ** n_states).coeff(t, 2) == minus_ == n_states * (n_states - 1) // 2
# benzene outside the fit: the first absorption 2 E1, and the unit from the heat of hydrogenation
v6 = sorted(ring_values(6))
assert v6[3] - v6[2] == 2 and round(2 * (12.38 - 9.24), 2) == 6.28           # six electrons fill 0, 1, 1; the next value is 3
kcal_mol = 4184 / 6.02214076e23 / e_charge                                   # one kcal/mol in eV
assert round(3 * 28.6 - 49.8, 1) == 36.0 and round(1 / kcal_mol, 2) == 23.06
assert round((3 * 28.6 - 49.8) * kcal_mol, 2) == 1.56 and round((3 * 28.6 - 49.8) * kcal_mol / 2, 2) == 0.78
# diamond outside the fit: the same constant at 278 K, against the measured 5.31; the measured 6.12 is a quarter of 3R
def einstein(theta, T):
    r_ = theta / T
    return 3 * R_gas * r_ ** 2 * exp(-r_) / (1 - exp(-r_)) ** 2
assert round(einstein(1320, 298), 2) == 5.98 and round(einstein(1320, 277.68), 2) == 4.94
assert round(6.117 / (3 * R_gas), 2) == 0.25
# the magnet: 103 K fixes J
assert round(103 / 2.269, 1) == 45.4 and round(103 / 2.269 * k_boltz / e_charge * 1e3, 1) == 3.9


def character_counts(n):
    """counts of the characters of the permutations of n things, from the products of the class sums alone"""
    from itertools import permutations
    els = list(permutations(range(n)))
    mul = lambda a, b: tuple(a[i] for i in b)
    inv = lambda a: tuple(sorted(range(n), key=lambda i: a[i]))
    cls, where = [], {}
    for g in els:
        if g not in where:
            c = {mul(mul(h, g), inv(h)) for h in els}
            for e in c:
                where[e] = len(cls)
            cls.append(sorted(c))
    m = len(cls)
    M = np.zeros((m, m, m))                                                  # class sum i times class sum j, in class sums
    for i in range(m):
        for j in range(m):
            for a in cls[i]:
                for b in cls[j]:
                    k = where[mul(a, b)]
                    M[i, k, j] += 1 / len(cls[k])
    rng = np.random.default_rng(1)
    _, vecs = np.linalg.eig(sum(rng.normal() * M[i] for i in range(m)).T)
    one, counts = where[tuple(range(n))], []
    for w in vecs.T:
        w = w / w[one]
        assert all(np.allclose(w @ M[i], w[i] * w) for i in range(m))        # one number for each class sum, products kept
        counts.append(round((len(els) / sum(abs(w[k]) ** 2 / len(cls[k]) for k in range(m))).real))
    return sorted(counts)


# the triangle (permutations of three corners) and the tetrahedron (of four): single, double and triple levels
assert character_counts(3) == [1, 1, 4] and character_counts(4) == [1, 1, 4, 9, 9]
assert 1 + 1 + 2 + 2 == 3 * 4 - 6 and 1 + 2 + 3 + 3 == 3 * 5 - 6             # the vibrations of ammonia and of methane


def vibration_levels(hydrogens, other):
    """sizes of the levels of vibration of a molecule: the symmetries carry the small movements of the atoms into one
    another; an energy that the symmetries leave unchanged, generic otherwise, has one level for each character that
    appears among the vibrations, of as many states as the character allows"""
    from itertools import permutations
    H, atoms = np.array(hydrogens, float), np.array(list(hydrogens) + [other], float)
    n, ops = len(atoms), []
    for perm in permutations(range(len(H))):                                 # the symmetry that carries H_i to H_perm(i)
        R = np.linalg.lstsq(H, H[list(perm)], rcond=None)[0].T
        if np.allclose(R @ R.T, np.eye(3)) and np.allclose(H @ R.T, H[list(perm)]) and np.allclose(atoms[-1] @ R.T, atoms[-1]):
            big = np.zeros((3 * n, 3 * n))
            for i, j in enumerate(list(perm) + [n - 1]):
                big[3 * j:3 * j + 3, 3 * i:3 * i + 3] = R
            ops.append(big)
    rigid = [np.tile(e, n) for e in np.eye(3)] + [np.cross(e, atoms).ravel() for e in np.eye(3)]
    Q = np.linalg.qr(np.array(rigid).T, mode='complete')[0][:, 6:]           # the movements that are vibrations
    rng = np.random.default_rng(2)
    K = rng.normal(size=(3 * n, 3 * n))
    K = sum(g @ (K + K.T) @ g.T for g in ops) / len(ops)                     # an energy unchanged by every symmetry
    assert all(np.allclose(g @ K, K @ g) for g in ops)
    values = np.linalg.eigvalsh(Q.T @ K @ Q)
    sizes, run = [], 1
    for a, b in zip(values, values[1:]):
        if abs(a - b) < 1e-9:
            run += 1
        else:
            sizes.append(run)
            run = 1
    return len(ops), sorted(sizes + [run])


r3 = sqrt(3) / 2
# ammonia: the triangle of hydrogen below the origin and the nitrogen above it, so that the three positions fix a turn
assert vibration_levels([(1, 0, -0.3), (-0.5, r3, -0.3), (-0.5, -r3, -0.3)], (0, 0, 0.5)) == (6, [1, 1, 2, 2])
assert vibration_levels([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)], (0, 0, 0)) == (24, [1, 2, 3, 3])  # methane
# a separate double bond: two places joined once, levels E0 + E1 and E0 + 3 E1; benzene's six electrons against three of them
assert sorted(np.linalg.eigvalsh(np.array([[2.0, -1], [-1, 2]])).round(9)) == [1, 3] and 3 * 2 * 1 - (2 * 0 + 4 * 1) == 2
def number_part(mul, inv, one, x, y):
    """S, the part of D^2 without letters, for two generators: element -> coefficient in n1, n2, g12"""
    n1, n2, g12 = sp.symbols('n1 n2 g12')

    def times(f, g):
        out = Counter()
        for a, ca in f.items():
            for b, cb in g.items():
                out[mul(a, b)] += ca * cb
        return out

    def plus(*fs):
        out = Counter()
        for f in fs:
            for a, c in f.items():
                out[a] += c
        return {a: sp.expand(c) for a, c in out.items() if sp.expand(c) != 0}

    a = [{g: 1, one: -1} for g in (x, y)]                                    # x_i - 1
    b = [{one: 1, inv(g): -1} for g in (x, y)]                               # 1 - 1/x_i
    S = plus(*[{k: sp.Rational(1, 2) * c * w for k, w in times(u, v).items()}
               for i, j, c in ((0, 0, n1), (1, 1, n2), (0, 1, g12), (1, 0, g12))
               for u, v in ((a[i], b[j]), (b[j], a[i]))])
    moved = [plus(times({g: 1}, S), {k: -w for k, w in times(S, {g: 1}).items()}) for g in (x, y)]
    eqs = [w for m in moved for w in m.values()]
    free = sp.linear_eq_to_matrix(eqs, [n1, n2, g12])[0].nullspace() if eqs else list(sp.eye(3).columnspace())
    return S, free, (n1, n2, g12)                                            # free: the (n1, n2, g12) for which S commutes with G


# the triangle: y has the coefficient 2 n2 + 2 g12 in S, xy and (1/x)y have -g12; S commutes with G when g12 = -(2/3) n2
pm = lambda a, b: tuple(a[i] for i in b)
pinv = lambda a: tuple(sorted(range(len(a)), key=lambda i: a[i]))
tx, ty = (1, 2, 0), (0, 2, 1)
S3, sol3, (n1_, n2_, g12_) = number_part(pm, pinv, (0, 1, 2), tx, ty)
assert sp.expand(S3[ty] - (2 * n2_ + 2 * g12_)) == 0 and all(sp.expand(S3[pm(g, ty)] + g12_) == 0 for g in (tx, pinv(tx)))
assert len(sol3) == 2 and all(w[2] == -sp.Rational(2, 3) * w[1] for w in sol3)                  # n1 free, g12 = -(2/3) n2
# xy = zyx with z^3 = 1: no lengths and angle make S commute with every element
hm = lambda a, b: ((a[0] + b[0]) % 3, (a[1] + b[1]) % 3, (a[2] + b[2] + a[0] * b[1]) % 3)
hinv = lambda a: next(g for g in product(range(3), repeat=3) if hm(a, g) == (0, 0, 0))
assert hm((1, 0, 0), (0, 1, 0)) == hm((0, 0, 1), hm((0, 1, 0), (1, 0, 0)))                    # xy = z yx
assert number_part(hm, hinv, (0, 0, 0), (1, 0, 0), (0, 1, 0))[1] == []
vv = sp.symbols('v')
assert set(sp.solve((vv - 6) * (vv ** 2 - 6 * vv + 6), vv)) == {6, 3 - sp.sqrt(3), 3 + sp.sqrt(3)}
# two commuting directions at 120 degrees: six neighbours, and I^2 = g12^2 - n1 n2 = -3/4
cm = lambda a, b: ((a[0] + b[0]) % 7, (a[1] + b[1]) % 7)
cinv = lambda a: ((-a[0]) % 7, (-a[1]) % 7)
S7, sol7, _ = number_part(cm, cinv, (0, 0), (1, 0), (0, 1))
assert len(sol7) == 3                                                                           # a group that commutes leaves all three free
net = {k: sp.expand(-2 * w.subs({n1_: 1, n2_: 1, g12_: -sp.Rational(1, 2)})) for k, w in S7.items()}
assert net == {(0, 0): 6, (1, 0): -1, (6, 0): -1, (0, 1): -1, (0, 6): -1, (1, 6): -1, (6, 1): -1}
assert sp.Rational(-1, 2) ** 2 - 1 == -sp.Rational(3, 4)
# the shares of the values of the ring of six at three numbers put in for q, in parts of a hundred, and the mean at 1/2
def shares(qq):
    terms = [1, 2 * qq, 2 * qq ** 3, qq ** 4]                                # the values 0, 1, 3, 4 with their counts
    return [round(100 * w / sum(terms)) for w in terms]


assert shares(0.1) == [83, 17, 0, 0] and shares(0.5) == [43, 43, 11, 3] and shares(0.9) == [20, 37, 30, 13]
half_ = sp.Rational(1, 2)
assert (2 * half_ + 6 * half_ ** 3 + 4 * half_ ** 4) / (1 + 2 * half_ + 2 * half_ ** 3 + half_ ** 4) == sp.Rational(32, 37)
# the corners (top, right, left) of a triangle after the turn and the reflection in the two orders
turn = lambda c: (c[2], c[0], c[1])                                         # a third of a turn to the right
flip = lambda c: (c[0], c[2], c[1])                                         # left and right exchanged
assert flip(turn((1, 2, 3))) == (3, 2, 1) and turn(flip((1, 2, 3))) == (2, 1, 3)
print('9. field of x^6 = 1: r^2 = r - 1, 1/r = 1 - r; on c = r: D = r^2 e^ + r e., D^2 = r^3 = -1, 1/D = -D')
print('   laboratory: benzene E0 = -12.38 eV, E1 = 3.14 eV; at 300 K, T = E1/121.5, q = 1.8e-53;')
print('   in the unit E1 the chain says 1 : 2 : 2; light absorbed 1.56, 1.97, 2.22 against 2; heat 0.50 against 2; zero -3.94;')
print('   E1 = 3.14 eV <-> 7.59e14 turns a second <-> 395 nm <-> 72.4 kcal/mol;')
print('   momentum c - 1 and energy w - 1: D^2 = n0 v(w) - v(c); v(w) = v(c) for w = c or 1/c; sizes 0, 1, sqrt 3, 2 on the ring of six;')
print('   temperature from a count: W(21)/W(20) = 80/21 for a hundred, q = 21/80, T = 0.75, share 21/101, mean 20.8; 100 and 50 share 30 as 20 and 10;')
print('   six electrons: 924 states, q^4 + 16 q^6 + ...; diamond 5.98 J/(mol K) at 298 K and 4.94 at 277.68 K; pairs of nuclei 3 and 1, 6 and 3;')
print('   counts of the characters: triangle 1, 1, 4; tetrahedron 1, 1, 4, 9, 9; magnet J = 45.4 K from 103 K;')
print('   rings closed at 2, 6, 10, ... for N = 3 to 20; mean copies u/(1 - u) and u/(1 + u);')
print('   levels of vibration from the group on the movements of the atoms: ammonia 1, 1, 2, 2; methane 1, 2, 3, 3;')
print('   S commutes with G: triangle at g12 = -(2/3) n2, xy = zyx for no lengths and angle; 120 degrees gives six neighbours;')
assert round(103 / 2.269, 1) == 45.4 and round(103 / 2.269 * kB_eV, 4) == 0.0039               # J in kelvin and in eV: the kelvin is a unit of energy
print('   magnet: mu = 0 at T = 2.269 J; J = 45.4 K = 0.0039 eV; heat capacity peaks (T/J, height):', peaks)
# ------------------------------------------------------------------ 10. an expectation value from the primes
from fractions import Fraction as Fr  # noqa: E402
from math import gcd  # noqa: E402


def inverse_values(m):
    """the sum of 1/v(c) over the characters of order m of a ring, v(c) = 2 - c - 1/c"""
    return sum(1 / (2 - 2 * cos(2 * pi * k / m)) for k in range(1, m) if gcd(k, m) == 1)


def from_primes(m):
    out = Fr(m * m, 12)
    for p_ in sp.factorint(m):
        out *= 1 - Fr(1, p_ * p_)
    return out


assert [from_primes(m) for m in (2, 3, 6)] == [Fr(1, 4), Fr(2, 3), Fr(2)]
assert Fr(1, 4) == Fr(1, 4) and Fr(1, 3) + Fr(1, 3) == Fr(2, 3) and Fr(1, 1) + Fr(1, 1) == 2     # the values 4; 3, 3; 1, 1
assert all(abs(inverse_values(m) - float(from_primes(m))) < 1e-9 for m in range(2, 61))
assert Fr(2, 1) + Fr(2, 3) + Fr(1, 4) == Fr(35, 12) == Fr(6 * 6 - 1, 12)                        # Z - 1 = 2q + 2q^3 + q^4, coefficient over exponent
assert all(sum(from_primes(m) for m in range(2, N + 1) if N % m == 0) == Fr(N * N - 1, 12) for N in range(2, 61))
euler = 1.0
for p_ in sp.primerange(5, 200000):                                          # the primes that do not divide 6
    euler /= 1 - p_ ** -2.0
assert abs(36 / (2 * pi * pi) * euler - 2) < 1e-5
# the inverse of D with the sign chi_{-3} on the two characters of order 3
om = sp.exp(2 * sp.pi * sp.I / 3)
r6 = sp.exp(sp.pi * sp.I / 3)
for lead, trail in ((1 / (1 - 1 / om), 1 / (1 - om)), (1 / (om - 1), 1 / (1 / om - 1))):         # the coefficients of e^ and of e.
    assert sp.simplify(sp.expand_complex(lead - trail + sp.I / sp.sqrt(3))) == 0
assert sp.simplify(sp.expand_complex((2 * r6 - 1) / 3 - sp.I / sp.sqrt(3))) == 0
L1 = sum(1 / (3 * n + 1) - 1 / (3 * n + 2) for n in range(200000))
assert abs(L1 - pi / (3 * sqrt(3))) < 1e-5 and abs(3 / pi * (pi / (3 * sqrt(3))) - 1 / sqrt(3)) < 1e-12
print('10. sum of 1/v over the characters of order m = (m^2/12) prod over p | m of (1 - 1/p^2): 1/4, 2/3, 2 for benzene, orders 2 to 60 numerically;')
print('    the same as (m^2/2 pi^2) times the factors of zeta(2) at the primes not dividing m (m = 6, primes below 200000); total (N^2 - 1)/12 = 35/12;')
print('    1/D on r^2 less 1/D on r^-2 = -(i/sqrt 3)(e^ + e.) = -(3i/pi) L(1, chi_-3)(e^ + e.)')
import two_marks  # noqa: E402  the paragraph Z and L of section 2: one product with two marks
