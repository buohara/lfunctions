"""Adding a face multiplies: the count on a closed surface of F faces from the F-th powers of one-face sums.

    python3 face_power_rule.py          every check (about 20 seconds)

The rule for a free field. The equation u_1 + ... + u_n = M, u = x + 1/x, ties the directions by a sum. With
psi(a) = exp(2 pi i a / p), the count is

    count(n, M) = (1/p) sum over t of  K(t)^n psi(-t M),        K(t) = sum over x of psi(t (x + 1/x)).

Check by hand at p = 3: K(0) = 2, K(1) = K(2) = -1, so count(1, 2) = (2 - w - w^2)/3 = 1, the solution x = 1.

The rule for a gauge field. A closed surface of F faces ties the faces by a product, g_1 ... g_F = 1, and the
action is the sum of a(g) over the faces. The count is the F-fold product of h_t(g) = psi(t a(g)) under the product
of the group, taken at 1, and in the characters of the group this product is a power:

    count(F, M) = (|G|^(F-1) / p) sum over t, chi of  chi(1)^(2-F) c_chi(t)^F psi(-t M),
    c_chi(t)    = (1/|G|) sum over g of  psi(t a(g)) chi(g)*.

One limit: for F = 1 the sum over chi of chi(1) c_chi is h_t(1), and the count is 1 at M = a(1).

The characters. The faces lie in SL(3, Z/p), and the sum runs over the characters of GL(3, Z/p), with h_t set to 0
off det = 1. Every character is a combination of three kinds R_a, R_b, R_c, one for each form of the eigenvalues
(three in Z/p; one and a pair; a triple), each with a label theta, and c is a sum over the eigenvalues alone:

    <h_t, R_w(theta)> = s_w(theta) = (1/|T_w|) sum over x in T_w with product 1 of  psi(t a(x)) theta(x)*.

    labels                 characters                          chi(1)                    c
    three equal            (R_a + 3 R_b + 2 R_c)/6             1                         (s_a + 3 s_b + 2 s_c)/6
                           (R_a - R_c)/3                       p^2 + p                   (s_a - s_c)/3
                           (R_a - 3 R_b + 2 R_c)/6             p^3                       (s_a - 3 s_b + 2 s_c)/6
    two equal              (R_a + R_b)/2, (R_a - R_b)/2        p^2+p+1, p (p^2+p+1)      (s_a + s_b)/2, (s_a - s_b)/2
    all different, form a  R_a                                 (p+1)(p^2+p+1)            s_a
    form b                 -R_b                                p^3 - 1                   -s_b
    form c                 R_c                                 (p-1)(p^2-1)              s_c

The arithmetic is exact: the roots of 1 are taken in Z/l for a prime l = 1 modulo p (p^3 - 1)(p^2 - 1), l > 10^45.

The shortcut. Treating every label as "all different" gives the mesh of eigenvalues of the earlier scripts,
folded by the permutations. It differs from the rule in the labels with equal entries.
"""
import itertools
from math import gcd

import numpy as np
from sympy import isprime

from gluon_surface import Field, sl3_kernels
from gluon_junction_su3 import build, kernels
from su3_three_faces import prime_factors


def modulus(p):
    L = p * (p ** 3 - 1) * (p * p - 1) * 6
    k = 10 ** 45 // L + 1
    while not isprime(k * L + 1):
        k += 1
    return k * L + 1


def root(l, n):
    """an element of exact order n in Z/l"""
    for r in range(2, 10 ** 4):
        z = pow(r, (l - 1) // n, l)
        if all(pow(z, n // q, l) != 1 for q in prime_factors(n)) or n == 1:
            return z


def generator(F, order, seed):
    rng = np.random.default_rng(seed)
    while True:
        g = tuple(int(x) for x in rng.integers(0, F.p, F.k))
        if any(g) and all(F.power(g, order // q) != F.one for q in prime_factors(order)):
            return g


def face_sums(p, two, l):
    """s_a[t][u][v], s_b[t][k], s_c[t][j]: the one-face sums over the eigenvalues with product 1, in Z/l"""
    inv = lambda x: pow(x, l - 2, l)
    zp = root(l, p)
    psi = [pow(zp, a, l) for a in range(p)]
    F2, F3 = Field(p, 2), Field(p, 3)
    g2, g3 = generator(F2, p * p - 1, p), generator(F3, p ** 3 - 1, p + 1)
    g1 = F2.trace_norm(g2)[1]                                   # the norm of g2 generates the units of Z/p
    w2 = root(l, p * p - 1)
    w1 = pow(w2, p + 1, l)
    w3 = root(l, p * p + p + 1)
    pinv = [0] + [pow(x, p - 2, p) for x in range(1, p)]
    m1 = p - 1
    # form a: x = (g1^i, g1^j, g1^(-i-j))
    pw = [pow(g1, i, p) for i in range(m1)]
    act_a = [[0] * m1 for _ in range(m1)]
    for i in range(m1):
        for j in range(m1):
            xs = (pw[i], pw[j], pw[(-i - j) % m1])
            act_a[i][j] = sum(x + (pinv[x] if two else 0) for x in xs) % p
    # form b: y = g2^i, x = 1 / norm(y) = g1^(-i)
    act_b, y = [], F2.one
    for i in range(p * p - 1):
        tr, nm = F2.trace_norm(y)
        x = pinv[nm]
        act_b.append((x + tr + ((nm + tr * pinv[nm]) if two else 0)) % p)
        y = F2.mul(y, g2)
    # form c: z = g3^((p-1) m), norm 1
    act_c, h = [], F3.power(g3, p - 1)
    z = F3.one
    for m in range(p * p + p + 1):
        tr = F3.trace_norm(z)[0]
        tri = F3.trace_norm(F3.power(z, p ** 3 - 2))[0]
        act_c.append((tr + (tri if two else 0)) % p)
        z = F3.mul(z, h)
    na, nb, nc = inv(m1 ** 3), inv(m1 * (p * p - 1)), inv(p ** 3 - 1)
    W1 = [pow(w1, e, l) for e in range(m1)]
    W2 = [pow(w2, e, l) for e in range(p * p - 1)]
    W3 = [pow(w3, e, l) for e in range(p * p + p + 1)]
    sa, sb, sc = [], [], []
    for t in range(p):
        A = [[psi[t * a % p] for a in row] for row in act_a]
        sa.append([[sum(A[i][j] * W1[(-u * i - v * j) % m1] for i in range(m1) for j in range(m1)) * na % l
                    for v in range(m1)] for u in range(m1)])
        B = [psi[t * a % p] for a in act_b]
        sb.append([sum(B[i] * W2[(-k * i) % (p * p - 1)] for i in range(p * p - 1)) * nb % l for k in range(p * p - 1)])
        C = [psi[t * a % p] for a in act_c]
        sc.append([sum(C[m] * W3[(-j * m) % (p * p + p + 1)] for m in range(p * p + p + 1)) * nc % l
                   for j in range(p * p + p + 1)])
    return psi, sa, sb, sc


def counts(p, two, fmax, l):
    """the count on F faces from the rule, and from the shortcut, for F = 1 .. fmax and every M"""
    inv = lambda x: pow(x, l - 2, l)
    psi, sa, sb, sc = face_sums(p, two, l)
    m1 = p - 1
    G = (p ** 3 - 1) * (p ** 3 - p) * (p ** 3 - p * p)
    Da, Db, Dc = (p + 1) * (p * p + p + 1), p ** 3 - 1, (p - 1) * (p * p - 1)
    i2, i3, i6 = inv(2), inv(3), inv(6)
    rule, short = {}, {}
    for F in range(1, fmax + 1):
        dp = lambda d: pow(d, 2 - F, l) if F <= 2 else inv(pow(d, F - 2, l))
        ZR, ZS = [], []
        for t in range(p):
            a0, b0, c0 = sa[t][0][0], sb[t][0], sc[t][0]
            tot = m1 * (pow((a0 + 3 * b0 + 2 * c0) * i6, F, l) + dp(p * p + p) * pow((a0 - c0) * i3, F, l)
                        + dp(p ** 3) * pow((a0 - 3 * b0 + 2 * c0) * i6, F, l))
            for d in range(1, m1):                               # two labels equal, their difference d
                x, y = sa[t][d][d], sb[t][d * (p + 1) % (p * p - 1)]
                tot += m1 * (dp(p * p + p + 1) * pow((x + y) * i2, F, l) + dp(p * (p * p + p + 1)) * pow((x - y) * i2, F, l))
            gen = sum(pow(sa[t][u][v], F, l) for u in range(1, m1) for v in range(1, m1) if u != v)
            tot += m1 * i6 * dp(Da) * gen
            gen = sum(pow(-sb[t][k], F, l) for k in range(p * p - 1) if k % (p + 1))
            tot += m1 * i2 * dp(Db) * gen
            gen = sum(pow(sc[t][j], F, l) for j in range(1, p * p + p + 1))
            tot += m1 * i3 * dp(Dc) * gen
            ZR.append(tot * pow(G, F - 1, l) % l)
            sh = (i6 * dp(Da) * sum(pow(x, F, l) for row in sa[t] for x in row)
                  + i2 * dp(Db) * sum(pow(-x, F, l) for x in sb[t])
                  + i3 * dp(Dc) * sum(pow(x, F, l) for x in sc[t]))
            ZS.append(m1 * sh * pow(G, F - 1, l) % l)
        ip = inv(p)
        rule[F] = [sum(ZR[t] * psi[(-t * M) % p] for t in range(p)) * ip % l for M in range(p)]
        short[F] = [sum(ZS[t] * psi[(-t * M) % p] for t in range(p)) * ip % l for M in range(p)]
    return rule, short


def part0():
    print("0. The free field: count(n, M) = (1/p) sum over t of K(t)^n psi(-t M)")
    ok = tried = 0
    for p in (3, 5, 7, 11):
        l = modulus(p)
        zp = root(l, p)
        psi = [pow(zp, a, l) for a in range(p)]
        u = [(x + pow(x, p - 2, p)) % p for x in range(1, p)]
        K = [sum(psi[t * a % p] for a in u) % l for t in range(p)]
        if p == 3:
            print(f"   p = 3: K(0), K(1), K(2) = {[k if k < l // 2 else k - l for k in K]}")
        direct = [1] + [0] * (p - 1)                             # the count for n = 0
        for n in range(1, 5):
            direct = [sum(direct[(M - a) % p] for a in u) for M in range(p)]
            pred = [sum(pow(K[t], n, l) * psi[(-t * M) % p] for t in range(p)) * pow(p, l - 2, l) % l for M in range(p)]
            ok += sum(a == b for a, b in zip(direct, pred))
            tried += p
    print(f"   against the count by enumeration, n = 1 to 4 directions, p = 3, 5, 7, 11: {ok} of {tried} values of M")


def part1(fmax=6):
    print("1. SL(3, Z/p): the count on F faces from the powers of the one-face sums, against the direct count")
    elements, invariants, _ = sl3_kernels()
    products, _ = kernels()
    tally = {(two, F, kind): [0, 0] for two in (True, False) for F in range(1, fmax + 1) for kind in "rs"}
    for p in (5, 7):
        l = modulus(p)
        for two in (True, False):
            g = build(p, fmax, elements, invariants, products, two)
            rule, short = counts(p, two, fmax, l)
            for F in range(1, fmax + 1):
                direct = g["D"][F][g["one"]]
                assert sum(direct) == g["order"] ** (F - 1)
                tally[two, F, "r"][0] += sum(a == b for a, b in zip(direct, rule[F]))
                tally[two, F, "r"][1] += p
                diff = [(b - a) % l for a, b in zip(direct, short[F])]
                tally[two, F, "s"][0] += max(diff.count(d) for d in set(diff))
                tally[two, F, "s"][1] += p
    for two in (True, False):
        name = "tr U + tr U^-1" if two else "tr U alone    "
        print(f"   {name}  the rule, exact:               "
              + ", ".join(f"F = {F}: {tally[two, F, 'r'][0]} of {tally[two, F, 'r'][1]}" for F in range(1, fmax + 1)))
        print(f"   {name}  the shortcut, up to a constant: "
              + ", ".join(f"F = {F}: {tally[two, F, 's'][0]} of {tally[two, F, 's'][1]}" for F in range(1, fmax + 1)))


def part2():
    print("2. The one-face sum is made of Kloosterman sums with a twist, K(t; e) = sum over x of psi(t (x + 1/x)) x^e")
    ok = tried = 0
    for p in (5, 7):
        l = modulus(p)
        psi, sa, sb, sc = face_sums(p, True, l)
        m1 = p - 1
        w1 = pow(root(l, p * p - 1), p + 1, l)
        F2 = Field(p, 2)
        g1 = F2.trace_norm(generator(F2, p * p - 1, p))[1]
        K = [[sum(psi[t * (pow(g1, i, p) + pow(g1, -i % m1, p)) % p] * pow(w1, e * i % m1, l) for i in range(m1)) % l
              for e in range(m1)] for t in range(p)]
        inv = lambda x: pow(x, l - 2, l)
        for t in range(p):
            for u in range(m1):
                for v in range(m1):
                    rhs = sum(K[t][(a - u) % m1] * K[t][(a - v) % m1] * K[t][a] for a in range(m1)) * inv(m1) % l
                    ok += sa[t][u][v] * m1 ** 3 % l == rhs
                    tried += 1
    print(f"   the sum over three eigenvalues with product 1 = the average over a common twist a of"
          f" K(t; a - u) K(t; a - v) K(t; a): {ok} of {tried}")


if __name__ == "__main__":
    part0()
    part1()
    part2()
