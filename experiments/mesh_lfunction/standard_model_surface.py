"""A closed surface of three faces for the group of the Standard Model: the count, its mesh and its special values.

    python3 standard_model_surface.py               every check, from the stored direct counts (about 1 minute)
    python3 standard_model_surface.py direct 7      the direct count at p = 7 again (about 4 minutes on 8 cores)
    python3 standard_model_surface.py family 4 600  600 walk numbers of the mesh with 4 eigenvalues, modulo a prime,
                                                    and the first recurrence of each degree (degrees may follow)

The group. Ten directions carry a fixed bivector J, the sum of the unit bivectors of five planes, and the planes
are split as 3 + 2 (the directions as 6 + 4). The rotors that commute with J and keep the split are the pairs
(A, B), with A a unitary matrix of 3 dimensions, B one of 2, and det A det B = 1. This group is
SU(3) x SU(2) x U(1) with a centre of six elements divided out. Over Z/p it is the group G of pairs of invertible
matrices with det A det B = 1.

The equation. Three faces close a surface, so g1 g2 g3 = 1. The action of a face is tr g + tr g^-1 in the five
dimensions, tr g = tr A + tr B, and the equation is: the sum over the three faces equals M. Top value: every face
at 1 gives M = 30. One limit: with B = 1 and det A = 1 a face is a face of SU(3), plus the constant 4.

The mesh. The eigenvalues form a 3 x 5 array x_ij (face i, eigenvalue j) with every row product 1 (det g = 1) and
every column product 1 (the product of the faces is 1). It has 15 entries and 7 independent relations: 8
dimensions, 30 neighbours. It is the mesh of five eigenvalues with product 1, the same for every split of the ten
directions. The split decides the folding: here the permutations of the first three columns and of the last two.

The six forms. The eigenvalues of a face lie in Z/p, or in the fields of p^2 and p^3 elements: three forms a, b, c
for the block of 3 (three in Z/p; one and a pair; a triple) and two forms s, n for the block of 2 (two in Z/p; a
pair). T^w(M) counts the triples with product 1 in the form w. The formula tested here is

    count over G  =  p^8 * sum over the six forms of  e_w |G|' / (|T_w| |C_w|) * T^w(M)  +  a constant,

with |G|' the part of the order of G prime to p, T_w the group of the form, C_w the permutations that commute with
the permutation of the form, and e_w = +1 for a, c, s and -1 for b, n (the product for a pair of forms).

The count over G is the sum over determinants of the counts over the two blocks:
    N_G(M) = sum over d1, d2, m of  N3(d1, d2; m) * N2(1/d1, 1/d2; M - m),
where N3 counts triples of invertible 3 x 3 matrices with product 1, determinants d1, d2 and action m.
"""
import json
import os
import sys
from fractions import Fraction
from math import comb

import numpy as np

from gluon_surface import Field
from su3_three_faces import prime_factors

HERE = os.path.dirname(os.path.abspath(__file__))
DIRECT = os.path.join(HERE, "standard_model_direct.json")
Q = 2 ** 31 - 1                                   # the prime for the walk numbers and their recurrence


def class_representatives(p, n):
    """one matrix from every class of invertible n x n matrices over Z/p (n = 2, 3), with the size of its class"""
    reps, wts = [], []
    if n == 2:
        G = (p * p - 1) * (p * p - p)
        for e1 in range(p):
            for e2 in range(1, p):
                roots = sum((r * r - e1 * r + e2) % p == 0 for r in range(p))
                cent = (p - 1) ** 2 if roots == 2 else (p * (p - 1) if roots == 1 else p * p - 1)
                reps.append([0, (-e2) % p, 1, e1])
                wts.append(G // cent)
        for a in range(1, p):
            reps.append([a, 0, 0, a])
            wts.append(1)
    else:
        G = (p ** 3 - 1) * (p ** 3 - p) * (p ** 3 - p ** 2)
        for e1 in range(p):
            for e2 in range(p):
                for e3 in range(1, p):
                    roots = [r for r in range(p) if (r ** 3 - e1 * r * r + e2 * r - e3) % p == 0]
                    if len(roots) == 3:
                        cent = (p - 1) ** 3
                    elif len(roots) == 2:
                        cent = p * (p - 1) ** 2
                    elif len(roots) == 0:
                        cent = p ** 3 - 1
                    else:
                        r = roots[0]
                        triple = (3 * r * r - 2 * e1 * r + e2) % p == 0 and (6 * r - 2 * e1) % p == 0
                        cent = p * p * (p - 1) if triple else (p - 1) * (p * p - 1)
                    reps.append([0, 0, e3, 1, 0, (-e2) % p, 0, 1, e1])
                    wts.append(G // cent)
        for a in range(1, p):
            for b in range(1, p):                 # a beside the block of (x - a)(x - b)
                reps.append([a, 0, 0, 0, 0, (-a * b) % p, 0, 1, (a + b) % p])
                wts.append(G // ((p * p - 1) * (p * p - p) * (p - 1)) if a != b else G // (p ** 3 * (p - 1) ** 2))
        for a in range(1, p):
            reps.append([a, 0, 0, 0, a, 0, 0, 0, a])
            wts.append(1)
    assert sum(wts) == G
    return np.array(reps, dtype=np.int64), np.array(wts, dtype=np.int64)


def direct_kernels():
    from numba import njit, prange

    @njit(cache=True)
    def stats3(m, p):
        det = (m[0] * (m[4] * m[8] - m[5] * m[7]) - m[1] * (m[3] * m[8] - m[5] * m[6])
               + m[2] * (m[3] * m[7] - m[4] * m[6])) % p
        e2 = (m[0] * m[4] - m[1] * m[3] + m[0] * m[8] - m[2] * m[6] + m[4] * m[8] - m[5] * m[7]) % p
        return det, (m[0] + m[4] + m[8]) % p, e2

    @njit(parallel=True, cache=True)
    def hist3(p, reps, wts, inv):
        """triples (R U, U^-1, R^-1): R over the classes, U over the group; by det, det and the two actions"""
        nR = reps.shape[0]
        hist = np.zeros((p, 2, p, p, p), dtype=np.int64)
        detR = np.zeros(nR, dtype=np.int64)
        trR = np.zeros(nR, dtype=np.int64)
        trRi = np.zeros(nR, dtype=np.int64)
        for r in range(nR):
            d, t, e = stats3(reps[r], p)
            detR[r], trR[r], trRi[r] = d, t, e * inv[d] % p        # tr of the inverse is e2 / det
        for u0 in prange(p):
            h = hist[u0]
            U = np.zeros(9, dtype=np.int64)
            U[0] = u0
            for rest in range(p ** 8):
                x = rest
                for i in range(1, 9):
                    U[i] = x % p
                    x //= p
                dU, tU, eU = stats3(U, p)
                if dU == 0:
                    continue
                tUi = eU * inv[dU] % p
                for r in range(nR):
                    R = reps[r]
                    x0 = (R[0] * U[0] + R[1] * U[3] + R[2] * U[6]) % p
                    x1 = (R[0] * U[1] + R[1] * U[4] + R[2] * U[7]) % p
                    x2 = (R[0] * U[2] + R[1] * U[5] + R[2] * U[8]) % p
                    x3 = (R[3] * U[0] + R[4] * U[3] + R[5] * U[6]) % p
                    x4 = (R[3] * U[1] + R[4] * U[4] + R[5] * U[7]) % p
                    x5 = (R[3] * U[2] + R[4] * U[5] + R[5] * U[8]) % p
                    x6 = (R[6] * U[0] + R[7] * U[3] + R[8] * U[6]) % p
                    x7 = (R[6] * U[1] + R[7] * U[4] + R[8] * U[7]) % p
                    x8 = (R[6] * U[2] + R[7] * U[5] + R[8] * U[8]) % p
                    tX = (x0 + x4 + x8) % p
                    eX = (x0 * x4 - x1 * x3 + x0 * x8 - x2 * x6 + x4 * x8 - x5 * x7) % p
                    dX = detR[r] * dU % p
                    h[0, dX, inv[dU], (tX + tUi + trRi[r]) % p] += wts[r]
                    h[1, dX, inv[dU], (tX + eX * inv[dX] + tU + tUi + trR[r] + trRi[r]) % p] += wts[r]
        return hist.sum(axis=0)

    @njit(cache=True)
    def hist2(p, reps, wts, inv):
        h = np.zeros((2, p, p, p), dtype=np.int64)
        for u in range(p ** 4):
            a, b, c, d = u % p, (u // p) % p, (u // (p * p)) % p, u // (p ** 3)
            dU = (a * d - b * c) % p
            if dU == 0:
                continue
            tU = (a + d) % p
            tUi = tU * inv[dU] % p
            for r in range(reps.shape[0]):
                R = reps[r]
                dR = (R[0] * R[3] - R[1] * R[2]) % p
                tR = (R[0] + R[3]) % p
                tRi = tR * inv[dR] % p
                tX = (R[0] * a + R[1] * c + R[2] * b + R[3] * d) % p
                dX = dR * dU % p
                h[0, dX, inv[dU], (tX + tUi + tRi) % p] += wts[r]
                h[1, dX, inv[dU], (tX + tX * inv[dX] + tU + tUi + tR + tRi) % p] += wts[r]
        return h

    return hist3, hist2


def run_direct(p):
    hist3, hist2 = direct_kernels()
    inv = np.array([0] + [pow(x, p - 2, p) for x in range(1, p)], dtype=np.int64)
    h2 = hist2(p, *class_representatives(p, 2), inv)
    h3 = hist3(p, *class_representatives(p, 3), inv)
    G2, G3 = (p * p - 1) * (p * p - p), (p ** 3 - 1) * (p ** 3 - p) * (p ** 3 - p ** 2)
    assert h2[0].sum() == h2[1].sum() == G2 ** 2 and h3[0].sum() == h3[1].sum() == G3 ** 2
    store = json.load(open(DIRECT)) if os.path.exists(DIRECT) else {}
    store[str(p)] = {"gl3": h3.tolist(), "gl2": h2.tolist()}
    json.dump(store, open(DIRECT, "w"))
    print(f"p = {p}: direct counts stored; the totals are the squares of the group orders")


def mesh_kernels():
    from numba import njit, prange

    @njit(parallel=True, cache=True)
    def column(t, c, p, two):
        """J[n1, n2, v]: triples z1 z2 z3 = 1 in a cyclic group, by the logs of the norms of z1, z2 and the value"""
        n = t.shape[0]
        J = np.zeros((p - 1, p - 1, p - 1, p), dtype=np.int64)       # the first axis keeps the threads apart
        u = np.zeros(n, dtype=np.int64)
        for i in range(n):
            u[i] = (t[i] + t[(n - i) % n]) % p if two else t[i]
        for a in prange(p - 1):
            for i1 in range(a, n, p - 1):
                for i2 in range(n):
                    i3 = (2 * n - i1 - i2) % n
                    J[a, c * i1 % (p - 1), c * i2 % (p - 1), (u[i1] + u[i2] + u[i3]) % p] += 1
        return J.sum(axis=0)

    @njit(parallel=True, cache=True)
    def conv(A, B, p):
        """the convolution on (Z/(p-1))^2 x Z/p: products of determinants, sums of values"""
        m = p - 1
        out = np.zeros((m, m, p), dtype=np.int64)
        for a1 in prange(m):
            for a2 in range(m):
                o = out[a1, a2]
                for b1 in range(m):
                    for b2 in range(m):
                        x, y = A[b1, b2], B[(a1 - b1) % m, (a2 - b2) % m]
                        for v in range(p):
                            if x[v]:
                                for w in range(p):
                                    o[(v + w) % p] += x[v] * y[w]
        return out

    return column, conv


def forms(p, two):
    """X[a, b, c] for the block of 3 and Y[s, n] for the block of 2: triples with product 1 in each form, by the
    logs of the determinants of the first two faces and by the value of the action"""
    column, conv = mesh_kernels()
    g1 = next(g for g in range(2, p) if all(pow(g, (p - 1) // q, p) != 1 for q in prime_factors(p - 1)))
    dlog = {pow(g1, i, p): i for i in range(p - 1)}
    J = {1: column(np.array([pow(g1, i, p) for i in range(p - 1)], dtype=np.int64), 1, p, two)}
    for k in (2, 3):
        F = Field(p, k)
        order = p ** k - 1
        rng = np.random.default_rng(p + k)
        while True:
            g = tuple(int(x) for x in rng.integers(0, p, k))
            if any(g) and all(F.power(g, order // q) != F.one for q in prime_factors(order)):
                break
        trb = [F.trace_norm(tuple(1 if i == j else 0 for i in range(k)))[0] for j in range(k)]
        t, z = np.zeros(order, dtype=np.int64), F.one
        for i in range(order):
            t[i] = sum(x * y for x, y in zip(z, trb)) % p
            z = F.mul(z, g)
        J[k] = column(t, dlog[F.trace_norm(g)[1]], p, two)
    J11 = conv(J[1], J[1], p)
    return {"a": conv(J11, J[1], p), "b": conv(J[1], J[2], p), "c": J[3]}, {"s": J11, "n": J[2]}, g1


def tied(X, Y, p):
    """D[d1, d2, M]: triples of the whole form, by the determinants of the blocks of 3 and the value M"""
    m = p - 1
    D = np.zeros((m, m, p), dtype=np.int64)
    for i in range(m):
        for j in range(m):
            x, y = X[i, j], Y[(-i) % m, (-j) % m]
            for v in range(p):
                if x[v]:
                    D[i, j] += x[v] * np.roll(y, v)
    return D


def part1():
    print("1. the direct count over the group against the six forms of the mesh")
    store = json.load(open(DIRECT))
    blocks = tried_blocks = ok = tried = 0
    for p in sorted(int(q) for q in store):
        for two in (0, 1):
            X, Y, g1 = forms(p, bool(two))
            pw = [pow(g1, i, p) for i in range(p - 1)]
            N3 = np.array(store[str(p)]["gl3"][two], dtype=object)[np.ix_(pw, pw)]
            N2 = np.array(store[str(p)]["gl2"][two], dtype=object)[np.ix_(pw, pw)]
            T = {a + b: tied(X[a], Y[b], p).sum(axis=(0, 1)) for a in "abc" for b in "sn"}
            X = {k: v.astype(object) for k, v in X.items()}
            Y = {k: v.astype(object) for k, v in Y.items()}
            F3 = p ** 6 * ((p + 1) * (p * p + p + 1) * X["a"] - 3 * (p ** 3 - 1) * X["b"]
                           + 2 * (p - 1) * (p * p - 1) * X["c"]) // 6
            F2 = p ** 2 * ((p + 1) * Y["s"] - (p - 1) * Y["n"]) // 2
            c3 = p ** 7 * (p - 1) ** 2 * (p + 1) * (p * p + p + 1) * (p ** 3 - p - 1)
            c2 = p ** 3 * (p * p - 1)
            blocks += int((N3 - F3 == c3).sum()) + int((N2 - F2 == c2).sum())
            tried_blocks += N3.size + N2.size
            m = p - 1
            NG = [sum(N3[i, j, v] * N2[(-i) % m, (-j) % m, (M - v) % p] for i in range(m) for j in range(m)
                      for v in range(p)) for M in range(p)]
            order = (p ** 3 - 1) * (p ** 3 - p) * (p ** 3 - p ** 2) * (p * p - 1) * (p * p - p) // (p - 1)
            assert sum(NG) == order ** 2
            w3 = {"a": Fraction((p + 1) * (p * p + p + 1), 6), "b": -Fraction(p ** 3 - 1, 2),
                  "c": Fraction((p - 1) * (p * p - 1), 3)}
            w2 = {"s": Fraction(p + 1, 2), "n": -Fraction(p - 1, 2)}
            FG = [p ** 8 * sum(w3[a] * w2[b] * int(T[a + b][M]) for a in "abc" for b in "sn") for M in range(p)]
            diff = [NG[M] - FG[M] for M in range(p)]
            ok += sum(d == diff[0] for d in diff)
            tried += p
    print(f"   each block with its determinants fixed: count = forms + a constant at {blocks} of {tried_blocks} entries"
          f"   (constants p^7 (p-1)^2 (p+1)(p^2+p+1)(p^3-p-1) and p^3 (p^2-1))")
    print(f"   the group: count = p^8 * (six forms) + a constant at {ok} of {tried} values of M (p = 5, 7, both actions)")


def walk_kernel():
    from numba import njit, prange

    @njit(parallel=True, cache=True)
    def walks_mod(N, F, q, inv, fact):
        """c_n = n! * sum over r in the triangular lattice of [t^n] B_r(t)^F, modulo q; r runs over one twelfth of
        the lattice, x >= 2y >= 0, with weights 1, 6, 12"""
        R, L = N // F, N // 2 + 2
        S = 2 * L + 3
        cur = np.zeros((S, S), dtype=np.int64)
        cur[L + 1, L + 1] = 1
        npts = 0
        for x in range(R + 1):
            npts += x // 2 + 1
        B = np.zeros((npts, N + 1), dtype=np.int64)
        wt = np.zeros(npts, dtype=np.int64)
        px = np.zeros((npts, 2), dtype=np.int64)
        idx = 0
        for x in range(R + 1):
            for y in range(x // 2 + 1):
                wt[idx] = 1 if x == 0 else (6 if (y == 0 or 2 * y == x) else 12)
                px[idx, 0], px[idx, 1] = x, y
                idx += 1
        for m in range(N + 1):
            for i in range(npts):
                B[i, m] = cur[L + 1 + px[i, 0], L + 1 + px[i, 1]] * inv[m] % q
            if m == N:
                break
            new = np.zeros((S, S), dtype=np.int64)
            for a in prange(1, S - 1):
                for b in range(1, S - 1):
                    new[a, b] = (cur[a - 1, b] + cur[a + 1, b] + cur[a, b - 1] + cur[a, b + 1]
                                 + cur[a - 1, b - 1] + cur[a + 1, b + 1]) % q
            cur = new
        acc = np.zeros((npts, N + 1), dtype=np.int64)
        for i in prange(npts):
            x, P = px[i, 0], B[i]
            Qp = np.zeros(N + 1, dtype=np.int64)
            T = np.zeros(N + 1, dtype=np.int64)
            Qp[0] = 1
            lo = 0
            for f in range(F):
                for n in range(N + 1):
                    T[n] = 0
                for a in range(lo, N + 1):
                    if Qp[a]:
                        for b in range(x, N + 1 - a):
                            T[a + b] = (T[a + b] + Qp[a] * P[b]) % q
                for n in range(N + 1):
                    Qp[n] = T[n]
                lo += x
            for n in range(N + 1):
                acc[i, n] = Qp[n] * wt[i] % q
        out = np.zeros(N + 1, dtype=np.int64)
        for n in range(N + 1):
            s = 0
            for i in range(npts):
                s += acc[i, n]
            out[n] = s % q * fact[n] % q
        return out

    return walks_mod


def walks(N, F):
    """the closed walks of the mesh of three faces and F eigenvalues, modulo Q"""
    fact = [1]
    for k in range(1, N + 1):
        fact.append(fact[-1] * k % Q)
    inv = [pow(f, Q - 2, Q) for f in fact]
    return [int(x) for x in walk_kernel()(N, F, Q, np.array(inv, dtype=np.int64), np.array(fact, dtype=np.int64))]


def exact_walks(N, F):
    """the same in whole numbers, for small N: walks b_r(m) on the triangular lattice, F-fold binomial product"""
    cur, hist = {(0, 0): 1}, []
    for m in range(N + 1):
        hist.append(cur)
        new = {}
        for (a, b), v in cur.items():
            for da, db in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)):
                key = (a + da, b + db)
                if max(abs(key[0]), abs(key[1]), abs(key[0] - key[1])) <= N - m - 1:
                    new[key] = new.get(key, 0) + v
        cur = new
    R = N // F
    c = [0] * (N + 1)
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            if max(abs(a), abs(b), abs(a - b)) <= R:
                bm = [hist[m].get((a, b), 0) for m in range(N + 1)]
                P = [1] + [0] * N
                for _ in range(F):
                    P = [sum(comb(n, k) * P[k] * bm[n - k] for k in range(n + 1)) for n in range(N + 1)]
                c = [x + y for x, y in zip(c, P)]
    return c


def leading(c, r, d):
    """the recurrence of r shifts and degree d modulo Q, when it is unique: its leading polynomial in M, as the
    list of the coefficients of n^d from the highest power of M down"""
    from group_integral import kernels
    _, kernel_mod = kernels()
    A = np.zeros((len(c) - r, (r + 1) * (d + 1)), dtype=np.int64)
    for i, n in enumerate(range(r, len(c))):
        pw = [pow(n, e, Q) for e in range(d + 1)]
        for k in range(r + 1):
            for e in range(d + 1):
                A[i, k * (d + 1) + e] = pw[e] * c[n - k] % Q
    v, nfree = kernel_mod(A, Q)
    if nfree != 1:
        return None
    lead = [int(v[k * (d + 1) + d]) for k in range(r + 1)]
    while lead[0] == 0:
        lead = lead[1:]
    return lead


def divides(poly, lead):
    a = list(lead)
    inv = pow(poly[0] % Q, Q - 2, Q)
    for i in range(len(a) - len(poly) + 1):
        f = a[i] * inv % Q
        for j, b in enumerate(poly):
            a[i + j] = (a[i + j] - f * b) % Q
    return not any(a[len(a) - len(poly) + 1:])


def whole_roots(lead):
    return [M for M in range(-200, 201) if divides([1, -M], lead)]


def part2():
    print("2. the walks of the mesh: three faces and 5 eigenvalues")
    exact = exact_walks(19, 5)
    fast = walks(300, 5)
    print(f"   two computations agree: {sum(a % Q == b for a, b in zip(exact, fast))} of {len(exact)};"
          f" c_0 .. c_7 = {exact[:8]}   (30 neighbours; 5 columns, 2 senses, 3! orders give 60)")
    ok = tried = 0
    for p in (7, 11, 13, 19):
        X, Y, _ = forms(p, True)
        T = tied(X["a"], Y["s"], p).sum(axis=(0, 1))
        for M in range(1, p):
            mi = pow(M, p - 2, p)
            ok += (int(T[M]) + 29 + sum(exact[j] * pow(mi, j, p) for j in range(p))) % p == 0
            tried += 1
    print(f"   the form with all eigenvalues in Z/p = -29 - (walk series up to p - 1) modulo p: {ok} of {tried}"
          f" values of M (p = 7, 11, 13, 19)")


def part3():
    print("3. the classes of the determinants modulo sixth powers (p = 1 modulo 6)")
    for p in (7, 13, 19):
        X, Y, _ = forms(p, True)
        D = tied(X["a"], Y["s"], p)
        cls = np.zeros((6, 6, p), dtype=np.int64)
        for i in range(p - 1):
            for j in range(p - 1):
                cls[i % 6, j % 6] += D[i, j]
        total = cls.sum(axis=(0, 1))
        dev = np.abs(cls - total / 36.0).max() / p ** 3.5
        rel = np.abs(36 * cls[0, 0] - total).max() / total.max()
        print(f"   p = {p}: the 36 classes differ from their mean by up to {dev:.2f} p^3.5; 36 times the class of"
              f" sixth powers against the whole count: relative difference up to {rel:.4f}")


def critical_values(p, F):
    """the values of the action at its critical points on the mesh of 3 faces and F eigenvalues, over Z/p.
    A point is critical when x_ij - 1/x_ij = r_i + c_j. The columns (x1, x2, x3) with product 1 are sorted by
    (s2 - s1, s3 - s1), s_i = x_i - 1/x_i, and a critical point is F columns of one class with row products 1."""
    import collections
    import itertools
    inv = [0] + [pow(x, p - 2, p) for x in range(1, p)]
    classes = collections.defaultdict(list)
    for x1 in range(1, p):
        s1 = x1 - inv[x1]
        for x2 in range(1, p):
            x3 = inv[x1 * x2 % p]
            classes[((x2 - inv[x2] - s1) % p, (x3 - inv[x3] - s1) % p)].append(
                (x1, x2, (x1 + inv[x1] + x2 + inv[x2] + x3 + inv[x3]) % p))
    vals = set()
    half = F // 2
    for cols in classes.values():
        left = collections.defaultdict(set)
        for side, size in ((0, half), (1, F - half)):
            for combo in itertools.product(cols, repeat=size):
                a1 = a2 = 1
                v = 0
                for x1, x2, w in combo:
                    a1, a2, v = a1 * x1 % p, a2 * x2 % p, v + w
                if side == 0:
                    left[(a1, a2)].add(v % p)
                else:
                    vals.update((u + v) % p for u in left.get((inv[a1], inv[a2]), ()))
    return vals


PRIMES = (61, 181, 241, 421)                      # 1 modulo 60: the roots of unity of orders 3, 4, 5 lie in Z/p


def whole_critical(F):
    sets = {p: critical_values(p, F) for p in PRIMES}
    return [M for M in range(-80, 81) if all(M % p in sets[p] for p in PRIMES)], sets


def part4():
    print("4. special values: the leading polynomial of the recurrence against the critical values of the action")
    centre = {2: [12, -4], 3: [18, -9], 4: [24, 8, -8]}
    for F, N, r, d in ((2, 300, 3, 2), (3, 300, 10, 4), (4, 600, 18, 15)):
        roots = whole_roots(leading(walks(N, F), r, d))
        crit, _ = whole_critical(F)
        print(f"   {F} eigenvalues: recurrence of {r} shifts and degree {d}, whole-number roots {roots};"
              f" critical values at all of p = {PRIMES}: {crit}; roots that are critical values:"
              f" {sum(M in crit for M in roots)} of {len(roots)}; faces at the centre, predicted {centre[F]}:"
              f" {sum(M in roots for M in centre[F])} of {len(centre[F])}")


def part5():
    print("5. the mesh of the Standard Model group, 5 eigenvalues: critical values over Z/p, p =", PRIMES)
    crit, sets = whole_critical(5)
    print(f"   whole numbers that are critical values at every prime: {crit}")
    # a face (a 1, b 1) with a^3 = 1 and b^2 = 1 has action 3 (a + 1/a) + 2 (b + 1/b). The point is critical when
    # a - 1/a is the same on the three faces: a = 1, 1, 1 or w, w, w (sums 18, -9), b = +++ or --+ (sums 12, -4).
    six = sorted({x + y for x in (18, -9) for y in (12, -4)}, reverse=True)
    print(f"   every face at one of the six elements (a 1, b 1), a^3 = b^2 = 1, predicted {six}:"
          f" {sum(M in crit for M in six)} of {len(six)}")
    thirds = [12, -15]                           # every face diag(w, 1/w, 1, 1, 1), or diag(w, w, w, w, 1/w)
    print(f"   every face at the same element of order 3, predicted {thirds}:"
          f" {sum(M in crit for M in thirds)} of {len(thirds)}")
    signs = [30, 14, 6, -2, -10]                 # every eigenvalue +1 or -1: 0, 2, 3, 4, 5 columns with two -1
    print(f"   every eigenvalue 1 or -1, predicted {signs}: {sum(M in crit for M in signs)} of {len(signs)}")
    ok = tried = 0
    for a, b, c in ((1, -10, -100), (1, 15, 25)):
        for p in PRIMES:
            for M in range(p):
                if (a * M * M + b * M + c) % p == 0:
                    tried += 1
                    ok += M in sets[p]
    print(f"   every face at a fifth root of 1 times 1, predicted the roots of M^2 - 10M - 100 and M^2 + 15M + 25:"
          f" {ok} of {tried} roots modulo p")
    print(f"   critical values over Z/p in all: {[len(sets[p]) for p in PRIMES]}")


def rank_kernels():
    from numba import njit, prange

    @njit(parallel=True, cache=True)
    def system(c, r, d, q):
        """one row for each n: sum over k <= r and e <= d of  a_ke n^e c_(n-k) = 0"""
        N = c.shape[0]
        A = np.zeros((N - r, (r + 1) * (d + 1)), dtype=np.int64)
        for i in prange(N - r):
            n, pw = i + r, 1
            for e in range(d + 1):
                for k in range(r + 1):
                    A[i, k * (d + 1) + e] = pw * c[n - k] % q
                pw = pw * n % q
        return A

    @njit(parallel=True, cache=True)
    def rank_mod(A, q):
        rows, cols = A.shape
        r = 0
        for cc in range(cols):
            piv = -1
            for i in range(r, rows):
                if A[i, cc] != 0:
                    piv = i
                    break
            if piv < 0:
                continue
            if piv != r:
                for j in range(cols):
                    A[r, j], A[piv, j] = A[piv, j], A[r, j]
            inv, e, base = 1, q - 2, A[r, cc]
            while e:
                if e & 1:
                    inv = inv * base % q
                base = base * base % q
                e >>= 1
            for j in range(cc, cols):
                A[r, j] = A[r, j] * inv % q
            for i in prange(r + 1, rows):
                f = A[i, cc]
                if f != 0:
                    for j in range(cc, cols):
                        A[i, j] = (A[i, j] - f * A[r, j]) % q
            r += 1
            if r == rows:
                break
        return r

    return system, rank_mod


def family(F, N, degrees=None):
    """the recurrences of the walk numbers: for each degree d in n, the fewest shifts that carry one"""
    system, rank_mod = rank_kernels()
    c = np.array(walks(N, F), dtype=np.int64)
    print(f"{F} eigenvalues, {N} walk numbers modulo {Q}; the first: {[int(x) for x in c[:8]]}")

    def kernel(r, d):
        return (r + 1) * (d + 1) - rank_mod(system(c, r, d, Q), Q)

    for d in degrees or range(1, 49):
        hi = (len(c) - 12) // (d + 2) - 1                # twelve more equations than unknowns
        if kernel(hi, d) == 0:
            print(f"   degree {d}: none up to {hi} shifts ({(hi + 1) * (d + 1)} unknowns)", flush=True)
            continue
        lo = 1
        while lo < hi:
            mid = (lo + hi) // 2
            lo, hi = (lo, mid) if kernel(mid, d) else (mid + 1, hi)
        print(f"   degree {d}: the first recurrence has {lo} shifts ({(lo + 1) * (d + 1)} unknowns)", flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "direct":
        run_direct(int(sys.argv[2]))
    elif len(sys.argv) > 3 and sys.argv[1] == "family":
        family(int(sys.argv[2]), int(sys.argv[3]), [int(x) for x in sys.argv[4:]])
    else:
        part1()
        part2()
        part3()
        part4()
        part5()
