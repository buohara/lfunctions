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
