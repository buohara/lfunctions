"""A closed surface of three faces for SU(3), with the trace alone: the count, its family and its special values.

    python3 su3_three_faces.py              every check, from the stored counts (about 2 minutes)
    python3 su3_three_faces.py count 199    recount the three forms for the primes up to 199 and store them (1 minute)

Where the equation comes from. Three faces close a surface, so their group elements multiply to 1, and the
equation is tr U1 + tr U2 + tr U3 = M. By the formula tested in gluon_junction_su3.py (the row W = 1, 50 of 50
values of M), the count over SL(3, Z/p) is the count of a free mesh on the eigenvalues, in three forms:

    x_ij, i = face 1..3, j = eigenvalue 1..3, every row product 1 and every column product 1,
    the sum of the nine x_ij equal to M.

The array has 9 entries and 5 independent relations, so the mesh has 4 dimensions and 9 neighbours. The top value
is M = 9, where every x_ij is 1 (sign and limit: one face alone gives X + Y + 1/(XY) = M with top value 3). The
three forms a, b, c differ in where the eigenvalues of one face lie: three in Z/p; one in Z/p and two in the field
of p^2 elements; three in the field of p^3 elements. They are the twists of one variety by the three classes of
permutations of the columns: the identity, a swap, a cycle of three.

The pieces. With T^a, T^b, T^c the three counts, the parts that transform by the three characters of the
permutations are

    trivial   t1 = (T^a + 3 T^b + 2 T^c) / 6      the points of the mesh folded by the permutations
    sign      ts = (T^a - 3 T^b + 2 T^c) / 6
    standard  t2 = (T^a - T^c) / 3

and the count over the group is  p^6 [ t1 + (p^2 + p) t2 + p^3 ts ] + a constant  (three faces).

The identity. With u1 u2 u3 = 1, v1 v2 v3 = 1 and x_ij = u_(i+j) v_(i-j), indices modulo 3,

    the sum of the nine x_ij  =  (u1 + u2 + u3) (v1 + v2 + v3).

So the mesh of three faces is the product of two copies of the mesh of one face, X + Y + 1/(XY).
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
STORE = os.path.join(HERE, "su3_three_faces.json")


def kernels():
    from numba import njit, prange

    @njit(parallel=True, cache=True)
    def cyclic(tau, p):
        """triples in a cyclic group with product 1, by the total of tau"""
        n = tau.shape[0]
        hist = np.zeros((n, p), dtype=np.int64)
        for k1 in prange(n):
            t1 = tau[k1]
            row = hist[k1]
            for k2 in range(n):
                k3 = -k1 - k2
                if k3 < 0:
                    k3 += n
                if k3 < 0:
                    k3 += n
                s = t1 + tau[k2] + tau[k3]
                if s >= p:
                    s -= p
                if s >= p:
                    s -= p
                row[s] += 1
        return hist.sum(axis=0)

    @njit(parallel=True, cache=True)
    def square(tau, p):
        """the same on the product of two cyclic groups of order p - 1"""
        n = p - 1
        hist = np.zeros((n, p), dtype=np.int64)
        for i1 in prange(n):
            row = hist[i1]
            for j1 in range(n):
                t1 = tau[i1, j1]
                for i2 in range(n):
                    i3 = -i1 - i2
                    if i3 < 0:
                        i3 += n
                    if i3 < 0:
                        i3 += n
                    for j2 in range(n):
                        j3 = -j1 - j2
                        if j3 < 0:
                            j3 += n
                        if j3 < 0:
                            j3 += n
                        s = t1 + tau[i2, j2] + tau[i3, j3]
                        if s >= p:
                            s -= p
                        if s >= p:
                            s -= p
                        row[s] += 1
        return hist.sum(axis=0)

    return cyclic, square


def prime_factors(n):
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out.append(n)
    return out


def cyclic_table(p, k):
    """the values of one face on the form b (k = 2) or c (k = 3), listed along a generator of the group"""
    from gluon_surface import Field
    F = Field(p, k)
    inv = lambda x: pow(x, p - 2, p)
    basis = [tuple(1 if i == j else 0 for i in range(k)) for j in range(k)]
    trace = [F.trace_norm(b)[0] for b in basis]                       # the trace is linear in the coefficients
    tr = lambda z: sum(c * t for c, t in zip(z, trace)) % p
    order = p * p - 1 if k == 2 else p * p + p + 1
    rng = np.random.default_rng(p)
    while True:
        r = tuple(int(x) for x in rng.integers(0, p, k))
        if not any(r):
            continue
        u = r if k == 2 else F.power(r, p - 1)                        # k = 3: an element of norm 1
        if all(F.power(u, order // q) != F.one for q in prime_factors(order)):
            break
    tau = np.zeros(order, dtype=np.int64)
    z = F.one
    if k == 2:
        g = F.trace_norm(u)[1]                                        # the norm of the generator
        nm = 1
        for i in range(order):
            tau[i] = (tr(z) + inv(nm)) % p                            # eigenvalues z, z^p and 1/norm
            z, nm = F.mul(z, u), nm * g % p
    else:
        for i in range(order):
            tau[i] = tr(z)                                            # eigenvalues z, z^p, z^(p^2)
            z = F.mul(z, u)
    assert z == F.one
    return tau


def count_prime(p, cyclic, square):
    g = next(g for g in range(2, p) if all(pow(g, (p - 1) // q, p) != 1 for q in prime_factors(p - 1)))
    pw = [pow(g, i, p) for i in range(p - 1)]
    tau_a = np.array([[(pw[i] + pw[j] + pw[(-i - j) % (p - 1)]) % p for j in range(p - 1)] for i in range(p - 1)],
                     dtype=np.int64)
    Ta = square(tau_a, p)
    Tb = cyclic(cyclic_table(p, 2), p)
    Tc = cyclic(cyclic_table(p, 3), p)
    assert Ta.sum() == (p - 1) ** 4 and Tb.sum() == (p * p - 1) ** 2 and Tc.sum() == (p * p + p + 1) ** 2
    return [int(x) for x in Ta], [int(x) for x in Tb], [int(x) for x in Tc]


def primes_up_to(n):
    return [p for p in range(5, n + 1) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def recount(pmax):
    cyclic, square = kernels()
    store = json.load(open(STORE)) if os.path.exists(STORE) else {}
    for p in primes_up_to(pmax):
        if str(p) in store:
            continue
        Ta, Tb, Tc = count_prime(p, cyclic, square)
        store[str(p)] = {"a": Ta, "b": Tb, "c": Tc}
        json.dump(store, open(STORE, "w"))
        print(f"   p = {p}: counted", flush=True)
    return store


def pieces(entry, M, p):
    a, b, c = entry["a"][M % p], entry["b"][M % p], entry["c"][M % p]
    assert (a + 3 * b + 2 * c) % 6 == 0 and (a - 3 * b + 2 * c) % 6 == 0 and (a - c) % 3 == 0
    return (a + 3 * b + 2 * c) // 6, (a - 3 * b + 2 * c) // 6, (a - c) // 3


def part0(store):
    print("0. Checks of the counter")
    from gluon_junction_su3 import build, kernels as su3_kernels, tori
    from gluon_surface import sl3_kernels
    ok = tried = 0
    for p in (5, 7, 11, 13):
        tor = tori(p, 3, two=False)
        for name, unit in (("a", (1, 1)), ("b", (1, 0)), ("c", (1, 0, 0))):
            T, idx, _ = tor[name]
            tried += 1
            ok += (T[3][idx[unit]] == store[str(p)][name])
    print(f"   the three forms equal the tables of gluon_junction_su3.py in {ok} of {tried} cases (p = 5 to 13)")
    elements, invariants, _ = sl3_kernels()
    products, _ = su3_kernels()
    ok = tried = 0
    for p in (5, 7):
        g = build(p, 3, elements, invariants, products, two=False)
        N = g["D"][3][g["one"]]
        dev = []
        for M in range(p):
            t1, ts, t2 = pieces(store[str(p)], M, p)
            dev.append(N[M] - p ** 6 * (t1 + (p * p + p) * t2 + p ** 3 * ts))
        tried += p - 1
        ok += sum(dev[M] == dev[0] for M in range(1, p))
    print(f"   count over SL(3, Z/p) = p^6 [ t1 + (p^2 + p) t2 + p^3 ts ] + a constant at {ok} of {tried} values of M")


def part1(store):
    print("1. The sign piece and the standard piece are polynomials in p")
    ok = tried = 0
    for p in sorted(int(k) for k in store):
        for M in range(p):
            t1, ts, t2 = pieces(store[str(p)], M, p)
            d = 1 if M == 0 else 0
            tried += 1
            ok += (ts == p ** 3 * d - p * (p - 3)) and (t2 == -p * (2 * p - 1) * d - 2 * p * p + 3 * p - 3)
    print(f"   ts = p^3 [M = 0] - p (p - 3)  and  t2 = -p (2p - 1) [M = 0] - 2p^2 + 3p - 3"
          f"  at {ok} of {tried} pairs (p, M), p = 5 to 199")


def part2(store, pmax=101):
    print("2. The identity: the mesh of three faces is a product of two meshes of one face")
    rng = np.random.default_rng(1)
    ok = tried = 0
    for _ in range(200):
        u = np.exp(1j * rng.uniform(0, 6.28, 3)) * rng.uniform(0.5, 2, 3)
        v = np.exp(1j * rng.uniform(0, 6.28, 3)) * rng.uniform(0.5, 2, 3)
        u[2], v[2] = 1 / (u[0] * u[1]), 1 / (v[0] * v[1])
        x = np.array([[u[(i + j) % 3] * v[(i - j) % 3] for j in range(3)] for i in range(3)])
        tried += 1
        ok += (abs(x.prod(axis=0) - 1).max() < 1e-9 and abs(x.prod(axis=1) - 1).max() < 1e-9
               and abs(x.sum() - u.sum() * v.sum()) < 1e-9)
    print(f"   sum of x_ij = (u1 + u2 + u3)(v1 + v2 + v3) with rows and columns of product 1 at {ok} of {tried} random points")
    # the count: T^a(M) = 1/(p-1) sum over k and m1 m2 = M of E_k(m1) E_(1/k)(m2), E_k(m) = #{u: product k, sum m}
    ok = tried = 0
    for p in [q for q in sorted(int(k) for k in store) if q <= pmax]:
        inv = np.array([0] + [pow(x, p - 2, p) for x in range(1, p)])
        a = np.arange(1, p)
        E = np.zeros((p, p), dtype=np.int64)                # E[k, m]
        for k in range(1, p):
            third = k * inv[(a[:, None] * a[None, :]) % p] % p
            m = (a[:, None] + a[None, :] + third) % p
            E[k] = np.bincount(m.ravel(), minlength=p)
        conv = np.zeros(p, dtype=np.int64)
        for k in range(1, p):
            Ek, El = E[k], E[inv[k]]
            conv[0] += Ek[0] * El.sum() + El[0] * Ek.sum() - Ek[0] * El[0]
            for m1 in range(1, p):
                conv[(m1 * np.arange(1, p)) % p] += Ek[m1] * El[1:]
        tried += p
        ok += int((conv == (p - 1) * np.array(store[str(p)]["a"])).sum())
    print(f"   T^a(M) = the product-convolution of the count of one face with itself at {ok} of {tried} pairs (p, M), p = 5 to {pmax}")
    # the constant terms of f^(3m)
    from math import factorial
    ok = tried = 0
    for m in range(0, 16):
        tot = 0
        for r1 in range(m + 1):
            for r2 in range(m + 1 - r1):
                for r3 in range(m + 1 - r1 - r2):
                    rest = m - r1 - r2 - r3
                    for c1 in range(rest + 1):
                        for c2 in range(rest + 1 - c1):
                            c3 = rest - c1 - c2
                            if min(c1, c2, c3):
                                continue
                            den = 1
                            for r in (r1, r2, r3):
                                for c in (c1, c2, c3):
                                    den *= factorial(r + c)
                            tot += factorial(3 * m) // den
        tried += 1
        ok += (tot == (factorial(3 * m) // factorial(m) ** 3) ** 2)
    print(f"   closed walks of 3m steps on the mesh number ((3m)!/m!^3)^2 at {ok} of {tried} values of m (0 to 15)")


def part3(store):
    print("3. The family: the folded mesh against the hypergeometric family 1/3, 1/3, 2/3, 2/3")
    import cypari
    pari = cypari.pari
    pari("H = hgminit([3,3],[1,1,1,1])")
    ok = tried = 0
    for p in sorted(int(k) for k in store):
        for M in range(1, p):
            if (M ** 3 - 729) % p == 0:
                continue
            t = M ** 3 * pow(729, p - 2, p) % p
            ap = -int(pari(f"polcoef(hgmeulerfactor(H, {t}, {p}), 1)"))
            tried += 1
            ok += (pieces(store[str(p)], M, p)[0] == p ** 3 + p - 2 - ap)
    print(f"   t1(M) = p^3 + p - 2 - a_p(M^3/729) at {ok} of {tried} pairs (p, M) with M and M^3 - 729 not 0 modulo p")
    print("   (a_p(t) is the sum of the four numbers of the family at the prime p, from PARI's hgmeulerfactor)")


def part4(store):
    print("4. The special values M = 0 and M = 9")
    import cypari
    pari = cypari.pari
    primes = sorted(int(k) for k in store)
    pari("m3 = mfinit([27,3,-3],0); m4 = mfinit([27,4],0);")
    f3 = [int(x) for x in pari("mfcoefs(mfeigenbasis(m3)[1], 200)")]
    assert f3[1:8] == [1, 0, 0, 4, 0, 0, -13]                                   # 27.3.b.a
    f4 = None
    for k in (1, 2):
        co = [int(x) for x in pari(f"mfcoefs(mfeigenbasis(m4)[{k}], 200)")]
        if co[2] == -3:
            f4, k4 = co, k
    assert f4[1:9] == [1, -3, 0, 1, -15, 0, -25, 21]                            # 27.4.a.a
    ok0 = sum(pieces(store[str(p)], 0, p)[0] == p ** 3 + 3 * p - 2 - f3[p] for p in primes)
    ok9 = sum(pieces(store[str(p)], 9, p)[0] == p ** 3 - 2 - f4[p] for p in primes)
    print(f"   M = 0: t1 = p^3 + 3p - 2 - a_p(27.3.b.a) at {ok0} of {len(primes)} primes (weight 3, multiplication by Q(sqrt -3))")
    print(f"   M = 9: t1 = p^3 - 2 - a_p(27.4.a.a) at {ok9} of {len(primes)} primes (weight 4)")
    E = pari.ellinit([0, 0, 1, 0, -7])
    assert int(pari.ellglobalred(E)[0]) == 27
    ok = 0
    for p in primes:
        inv = lambda x: pow(x, p - 2, p)
        T = sum(1 for X in range(1, p) for Y in range(1, p) if (X + Y + inv(X * Y)) % p == 0)
        ok += (T == p - 2 - int(pari.ellap(E, p)))
    print(f"   one face at M = 0: X + Y + 1/(XY) = 0 has p - 2 - a_p(27.a) solutions at {ok} of {len(primes)} primes")
    return k4


def part5(k4):
    print("5. Values")
    import mpmath as mp
    import cypari
    pari = cypari.pari
    mp.mp.dps = 80
    third = mp.mpf(1) / 3
    W = mp.hyper([third, third, 2 * third, 2 * third], [1, 1, 1], 1)
    print("   return sum of the mesh at the top value, sum of ((3m)!/m!^3)^2 / 729^m =")
    print("      W =", mp.nstr(W, 50))
    pari.default("realprecision", 100)
    pari(f"L = lfunmf(m4, mfeigenbasis(m4)[{k4}]); Lb = lfunmf(m4, mfeigenbasis(m4)[{3 - k4}]);")
    print("   27.4.a.a: sign of the mirror symmetry", pari("lfunrootres(L)[3]"), ", L(2) = 0, L'(2) =", str(pari("lfun(L, 2, 1)"))[:22])
    A = mp.mpf(str(pari("lfun(Lb, 1)"))) / mp.pi
    B = mp.mpf(str(pari("lfun(Lb, 2)"))) / mp.pi ** 2
    C = mp.mpf(str(pari("lfun(L, 1)"))) / mp.pi
    print("   L(27.4.a.a, 1)/pi over L(27.4.a.b, 2)/pi^2 + 3 sqrt(3)/4 =", mp.nstr(C / B + 3 * mp.sqrt(3) / 4, 3))
    r3 = mp.sqrt(3)
    rel = mp.pslq([W, A, B, r3 * A, r3 * B], maxcoeff=10 ** 6, maxsteps=10 ** 5)
    print("   whole-number relation between W and L(27.4.a.b, 1)/pi, L(27.4.a.b, 2)/pi^2, with and without sqrt(3),")
    print("   coefficients up to 10^6:", rel if rel else "none found")


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "count":
        recount(int(sys.argv[2]))
        sys.exit()
    store = json.load(open(STORE))
    part0(store)
    part1(store)
    part2(store)
    part3(store)
    k4 = part4(store)
    part5(k4)
