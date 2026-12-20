"""Summing out one edge of a gauge mesh: the edge rule, and the tetrahedron reduced edge by edge.

    python3 edge_rule.py          every check (about 25 seconds; part 4 uses the forms stored by cell_generator.py)

Rotors. A step factor x is a rotor R of one plane and 1/x is its reverse, so x + 1/x is twice the scalar part of
R, written 2<R>. The Kloosterman sum is the sum over the rotors of one plane of psi(t 2<R>), psi(a) = exp(2 pi i a/p).
The rotors of 3D are R = a + b e23 + c e31 + d e12 with R R~ = a^2 + b^2 + c^2 + d^2 = 1. They are the group SU(2),
and over Z/p there are p^3 - p of them. Write k_n(m) for the number of x != 0 in Z/p with x + n/x = m.

The rule for one edge. Let X be any even multivector of 3D, not 0, with norm n = X X~. Then

    number of rotors R with 2<X R> = m   =   p k_n(m) + p^2 - p,

so the sum over R of psi(t 2<X R>) is p times the sum over x of psi(t (x + n/x)) for t != 0. For X = 0 every rotor
gives m = 0. Limit: X = 1 gives the rotors of 3D sorted by scalar part, p k_1(m) + p^2 - p; at p = 5 these are
30, 20, 25, 25, 20 and k_1 is 2, 0, 1, 1, 0.

Where the equation of the tetrahedron comes from. A rotor sits on each of the 6 edges, a face carries the product
of its 3 edges in order, and the equation is: the sum over the 4 faces of 2<U_f> equals M. Fixing the gauge sets
the three edges at one vertex to 1 and leaves three rotors A, B, C on the opposite face:

    T(M) = number of (A, B, C) with 2<A> + 2<B> + 2<C> + 2<A B C> = M,       fields with total M = |G|^3 T(M).

This is the closed surface of four faces of SU(2), which gluon_surface.py counted from its faces. Here it is
reduced one rotor at a time with the rule for one edge. Each step collects what the rotor touches into one X:

    C:  2<C> + 2<A B C> = 2<(1 + A B) C>,                 norm of 1 + A B   = 2 + 2<A B>
    B:  2<B> + 2<A B>/x = 2<(1 + A/x) B>,                 norm of 1 + A/x   = 1 + 2<A>/x + 1/x^2
    A:  the number of rotors with 2<A> = a is p k_1(a) + p^2 - p.

The result is one equation in three step factors w, x, y, and terms that are whole-number polynomials in p:

    T(M) = p^3 W(M) + p^3 (p - 1) Y(M) + lower terms,
    W(M) = number of (w, x, y), none 0, with (w + 1/w)(1 + 1/(x y)) + x + 2/x + y + 1/y + 1/(x^2 y) = M.

With v = x y the equation of W is  (1 + 1/v) (w + 1/w + x + (v + 1)/x) = M:  a square net with unequal steps,
1 and v + 1, summed over v.
"""
import itertools
import json
import os
import sys

import numpy as np
from numba import njit, prange
from sympy import primitive_root

HERE = os.path.dirname(os.path.abspath(__file__))


def rotors(p):
    return np.array([q for q in itertools.product(range(p), repeat=4) if sum(v * v for v in q) % p == 1],
                    dtype=np.int64)


def k_table(p):
    """k[n][m] = number of x != 0 with x + n/x = m"""
    k = np.zeros((p, p), dtype=np.int64)
    for x in range(1, p):
        xi = pow(x, p - 2, p)
        for n in range(p):
            k[n, (x + n * xi) % p] += 1
    return k


@njit(cache=True)
def edge_histograms(R, p, k):
    """for every X in (Z/p)^4: is the number of rotors with 2<X R> = m equal to the rule? returns (passed, tried)"""
    ok = 0
    tried = 0
    G = R.shape[0]
    for a in range(p):
        for b in range(p):
            for c in range(p):
                for d in range(p):
                    hist = np.zeros(p, np.int64)
                    for i in range(G):
                        hist[2 * (a * R[i, 0] - b * R[i, 1] - c * R[i, 2] - d * R[i, 3]) % p] += 1
                    n = (a * a + b * b + c * c + d * d) % p
                    zero = a == 0 and b == 0 and c == 0 and d == 0
                    for m in range(p):
                        want = (G if m == 0 else 0) if zero else p * k[n, m] + p * p - p
                        ok += hist[m] == want
                        tried += 1
    return ok, tried


def tables(R, p):
    """the product of rotors as a table of indices, the reverse, and twice the scalar part"""
    index = {tuple(int(v) for v in q): i for i, q in enumerate(R)}
    G = len(R)
    mul = np.empty((G, G), dtype=np.int32)
    for i, (a1, b1, c1, d1) in enumerate(R):
        a2, b2, c2, d2 = R[:, 0], R[:, 1], R[:, 2], R[:, 3]
        prod = np.stack([(a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2) % p, (a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2) % p,
                         (a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2) % p, (a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2) % p], 1)
        mul[i] = [index[tuple(int(v) for v in q)] for q in prod]
    rev = np.array([index[(int(a), int(-b % p), int(-c % p), int(-d % p))] for a, b, c, d in R], dtype=np.int32)
    return mul, rev, (2 * R[:, 0]) % p


@njit(parallel=True, cache=True)
def all_fields(mul, rev, s, p):
    """the tetrahedron with a rotor on each of its 6 edges, every field: faces 012, 013, 023, 123"""
    G = mul.shape[0]
    part = np.zeros((G, p), np.int64)
    for g01 in prange(G):
        for g02 in range(G):
            f012 = mul[g01, rev[g02]]                         # g01 g12 g20: the product g20 g01 comes first
            for g03 in range(G):
                f013 = mul[g01, rev[g03]]
                f023 = mul[g02, rev[g03]]
                for g12 in range(G):
                    t1 = s[mul[g12, rev[f012]]]               # 2<g01 g12 g20> = 2<g12 (g20 g01)>
                    for g13 in range(G):
                        t2 = s[mul[g13, rev[f013]]]
                        r13 = rev[g13]
                        for g23 in range(G):
                            t3 = s[mul[g23, rev[f023]]]
                            t4 = s[mul[mul[g12, g23], r13]]
                            part[g01, (t1 + t2 + t3 + t4) % p] += 1
    return part.sum(0)


@njit(parallel=True, cache=True)
def gauge_fixed(mul, s, p):
    """T(M): the number of (A, B, C) with 2<A> + 2<B> + 2<C> + 2<A B C> = M"""
    G = mul.shape[0]
    part = np.zeros((G, p), np.int64)
    for A in prange(G):
        for B in range(G):
            AB = mul[A, B]
            base = s[A] + s[B]
            for C in range(G):
                part[A, (base + s[C] + s[mul[AB, C]]) % p] += 1
    return part.sum(0)


@njit(cache=True)
def reduced_equation(p, factored):
    """W(M): the equation in three step factors, in the variables (w, x, y) or in (w, x, v = x y)"""
    inv = np.ones(p, np.int64)
    for x in range(1, p):
        y = 1
        for _ in range(p - 2):
            y = y * x % p
        inv[x] = y
    W = np.zeros(p, np.int64)
    for w in range(1, p):
        a = w + inv[w]
        for x in range(1, p):
            for y in range(1, p):
                if factored:                                  # y stands for v
                    val = (1 + inv[y]) * (a + x + (y + 1) * inv[x])
                else:
                    val = a * (1 + inv[x] * inv[y]) + x + 2 * inv[x] + y + inv[y] + inv[x] * inv[x] % p * inv[y]
                W[val % p] += 1
    return W


def reduce_tetrahedron(p, W):
    """T(M) from W(M) and the three steps of the reduction"""
    G = p ** 3 - p
    is_ = lambda M, v: int((M - v) % p == 0)
    T = []
    for M in range(p):
        Y = (p - 1) * (p - 2) + p * (p - 1) * is_(M, 0)
        V = p * int(W[M]) + (p * p - p) * Y
        U = (p * V - p * ((1 - is_(M, -1)) + (1 - is_(M, 1))) + (p * p - p) * (G * (p - 1) - 2)
             + G * (is_(M, -1) + is_(M, 1)))
        T.append(p * U - p * G * (1 - is_(M, 0)) + (p * p - p) * (G * G - G) + G * G * is_(M, 0))
    return T


@njit(cache=True)
def four_tied(u, n, p):
    """the number of (i, j, k) with u_i + u_j + u_k + u_(-i-j-k) = M: four step factors with product 1"""
    out = np.zeros(p, np.int64)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                out[(u[i] + u[j] + u[k] + u[(3 * n - i - j - k) % n]) % p] += 1
    return out


def eigenvalue_meshes(p):
    """T_4 on the step factors in Z/p and T'_4 on the p + 1 elements of norm 1 of the field of p^2 elements"""
    from gluon_surface import Field
    from face_power_rule import generator
    g = int(primitive_root(p))
    u = np.array([(pow(g, e, p) + pow(g, (p - 1 - e) % (p - 1), p)) % p for e in range(p - 1)], dtype=np.int64)
    F2 = Field(p, 2)
    h = F2.power(generator(F2, p * p - 1, p), p - 1)
    z, tr = F2.one, []
    for _ in range(p + 1):
        tr.append(F2.trace_norm(z)[0] % p)
        z = F2.mul(z, h)
    return four_tied(u, p - 1, p), four_tied(np.array(tr, dtype=np.int64), p + 1, p)


def part1():
    print("1. The rotors of 3D by twice the scalar part: p k_1(m) + p^2 - p")
    ok = tried = 0
    for p in (3, 5, 7, 11, 13):
        R, k = rotors(p), k_table(p)
        hist = np.bincount((2 * R[:, 0]) % p, minlength=p)
        if p == 5:
            print(f"   p = 5: {len(R)} rotors, {[int(x) for x in hist]}; one plane, x + 1/x: {[int(x) for x in k[1]]}")
        ok += int((hist == p * k[1] + p * p - p).sum())
        tried += p
    print(f"   {ok} of {tried} values of m, p = 3 to 13")


def part2():
    print("2. The rule for one edge: the rotors R with 2<X R> = m number p k_n(m) + p^2 - p, n the norm of X")
    ok = tried = 0
    for p in (3, 5, 7, 11):
        a, b = edge_histograms(rotors(p), p, k_table(p))
        ok, tried = ok + a, tried + b
    print(f"   {ok} of {tried} values of m, over every X in (Z/p)^4 for p = 3, 5, 7, 11; X of norm 0 included")


def part3():
    print("3. The tetrahedron")
    p = 3
    R = rotors(p)
    mul, rev, s = tables(R, p)
    full, T = all_fields(mul, rev, s, p), gauge_fixed(mul, s, p)
    print(f"   p = 3, a rotor on each of the 6 edges, {len(R) ** 6} fields: equal to |G|^3 T(M) at "
          f"{int((full == len(R) ** 3 * T).sum())} of 3 values of M")
    ok = tried = same = mesh = meshes = 0
    for p in (3, 5, 7, 11, 13):
        R = rotors(p)
        mul, rev, s = tables(R, p)
        T = gauge_fixed(mul, s, p)
        W = reduced_equation(p, False)
        same += int((W == reduced_equation(p, True)).sum())
        red = reduce_tetrahedron(p, W)
        ok += sum(int(a) == b for a, b in zip(T, red))
        tried += p
        T4, T4n = eigenvalue_meshes(p)
        diff = [int(2 * W[M] - (p + 1) * T4[M] - (p - 1) * T4n[M]) for M in range(p) if M not in (0, 1, p - 1)]
        mesh += len(diff) if len(set(diff)) <= 1 else max(diff.count(d) for d in set(diff))
        meshes += len(diff)
        if p == 5:
            print(f"   p = 5: T(M) = {[int(x) for x in T]}, W(M) = {[int(x) for x in W]}")
    print(f"   T(M) counted over (A, B, C) against the reduction from W(M): {ok} of {tried} values of M, p = 3 to 13")
    print(f"   the equation of W in (w, x, y) and in (w, x, v): {same} of {tried}")
    print(f"   2 W(M) - (p + 1) T_4(M) - (p - 1) T'_4(M) is one constant for M other than 0, 1, -1: {mesh} of {meshes}")


def part4():
    print("4. The cards of the equation of W against the cards of the block F4 (four step factors with product 1)")
    import cell_generator as cg
    T = cg.tables()
    find, find_square = cg.matcher(T[3]), cg.matcher(T[2], square=True)
    counts = {p: reduced_equation(p, True) for p in cg.PRIMES}
    scan = json.load(open(os.path.join(HERE, "cell_generator.json")))
    f4 = next(r for r in scan["cells"] if r["cell"] == "F4")["found"]
    ok = tried = extra = 0
    shown = []
    for M in cg.WINDOW:
        r = np.array([int(counts[p][M % p]) % p for p in cg.PRIMES])
        hits = find(r) or find_square(r)
        best = min(hits, key=lambda h: (h[4] != 1, h[1], h[0])) if hits else None
        if str(M) in f4:
            tried += 1
            ok += best is not None and best[0] == f4[str(M)]["label"]
            if best is not None and best[0] == f4[str(M)]["label"] and 0 <= M <= 17:
                shown.append(f"{best[0]} at M = {M}")
        elif best is not None:
            extra += 1
    print(f"   the same card at {ok} of {tried} values of M where F4 has one; cards at other values: {extra}")
    print(f"   {'; '.join(shown)}")


if __name__ == "__main__":
    part1()
    part2()
    part3()
    part4()
