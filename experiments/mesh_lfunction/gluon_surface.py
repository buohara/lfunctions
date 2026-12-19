"""The gluon field on a closed surface of the mesh, counted where faces share edges.

    python3 gluon_surface.py          every check (about two minutes)

Where the equation comes from. A group element g_e sits on every edge, and the face f carries the product U_f of
its edges in order. The equation is: the sum over the faces of tau(U_f) equals M, with tau = tr U for SU(2) and
tau = tr U + tr U^-1 for SU(3). This is a level of the action of the gauge field. On a closed surface in the shape
of a sphere, with F faces, E edges and V vertices, every edge lies in two faces. Fixing the gauge leaves the F
faces with one relation, their product in order is 1, so

    fields with total M  =  |G|^(E - F + 1)  x  N_F(M),    N_F(M) = number of (U_1, ..., U_F) with U_1 ... U_F = 1
                                                                    and tau(U_1) + ... + tau(U_F) = M.

Checks: the sum of N_F(M) over M is |G|^(F - 1); for F = 2 the relation is U_2 = U_1^-1 and N_2 is the count of one
element by its trace.

Prediction. The count is the count of a free field on the mesh whose F step factors multiply to 1:

    SL(2):  N_F(M) = (p^(F-1)/2) [ (p + 1) T_F(M) + (-1)^F (p - 1) T'_F(M) ] + a constant,
            T_F(M)  = solutions of x_1 + 1/x_1 + ... + x_F + 1/x_F = M with x_1 ... x_F = 1, x_f in Z/p,
            T'_F(M) = the same with the x_f among the p + 1 elements of norm 1 of the field of p^2 elements.

    SL(3):  N_F(M) = (p^(3F-3)/6) [ (p+1)(p^2+p+1) T^a + 3 (-1)^F (p^3-1) T^b + 2 (p-1)^2 (p+1) T^c ] + a constant,
            with T^a, T^b, T^c the counts on the three forms of the diagonal elements: all three eigenvalues in
            Z/p, one in Z/p and two in the field of p^2 elements, three in the field of p^3 elements.

The two brackets are sums over the permutations of the eigenvalues, 2 for SL(2) and 6 for SL(3), each with its
sign to the power F. The formulas follow from the characters of the two groups and were derived by hand for SL(2).
Part 0 checks the reduction to N_F on a tetrahedron with every field enumerated. Parts 1 and 2 test the formulas
against exact counts of N_F.
"""
import itertools
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------- a tetrahedron, every field enumerated

def part0(p=3):
    """the 6 edges of a tetrahedron carry elements of SL(2, Z/p); its 4 faces are U = g_ij g_jk g_ki"""
    from numba import njit, prange
    els = [(a, b, c, d) for a in range(p) for b in range(p) for c in range(p) for d in range(p)
           if (a * d - b * c) % p == 1]
    idx = {g: i for i, g in enumerate(els)}
    n = len(els)
    mul = np.array([[idx[((a * e + b * g) % p, (a * f + b * h) % p, (c * e + d * g) % p, (c * f + d * h) % p)]
                     for (e, f, g, h) in els] for (a, b, c, d) in els], dtype=np.int64)
    inv = np.array([idx[(d, (-b) % p, (-c) % p, a)] for (a, b, c, d) in els], dtype=np.int64)
    tr = np.array([(a + d) % p for (a, b, c, d) in els], dtype=np.int64)

    @njit(parallel=True)
    def count(mul, inv, tr, n, p):
        hist = np.zeros((n, p), dtype=np.int64)
        for g01 in prange(n):
            for g02 in range(n):
                for g03 in range(n):
                    for g12 in range(n):
                        f012 = tr[mul[mul[g01, g12], inv[g02]]]
                        for g13 in range(n):
                            f013 = tr[mul[mul[g01, g13], inv[g03]]]
                            for g23 in range(n):
                                f023 = tr[mul[mul[g02, g23], inv[g03]]]
                                f123 = tr[mul[mul[g12, g23], inv[g13]]]
                                hist[g01, (f012 + f013 + f023 + f123) % p] += 1
        return hist.sum(axis=0)

    fields = [int(x) for x in count(mul, inv, tr, n, p)]
    N, order = sl2_counts(p, 4)
    want = [order ** 3 * N[4][M] for M in range(p)]
    print(f"0. A tetrahedron with every field enumerated, SL(2, Z/{p}): {n}^6 = {n ** 6} fields")
    print(f"   fields by M: {fields}")
    print(f"   |G|^(E - F + 1) N_4(M): {want};  equal: {fields == want}")


# ---------------------------------------------------------------- SL(2)

def sl2_counts(p, fmax):
    """N_F(M) for F = 1..fmax, exactly, by carrying the product through the classes of the group"""
    els = [(a, b, c, d) for a in range(p) for b in range(p) for c in range(p) for d in range(p)
           if (a * d - b * c) % p == 1]

    def key(g):
        a, b, c, d = g
        return ((a + d) % p, int(b == 0 and c == 0 and a == d))        # the trace, and whether g is 1 or -1

    keys = sorted({key(g) for g in els})
    index = {k: i for i, k in enumerate(keys)}
    rep = {}
    for g in els:
        rep.setdefault(index[key(g)], g)
    nc = len(keys)
    table = [[[0] * p for _ in range(nc)] for _ in range(nc)]            # table[C][D][u]: h in D with tr(h^-1 c_C) = u
    for C in range(nc):
        A, B, Cc, D = rep[C]
        for h in els:
            a, b, c, d = h
            table[C][index[key(h)]][(d * A - b * Cc - c * B + a * D) % p] += 1
    W = [[1 if keys[C][0] == m else 0 for m in range(p)] for C in range(nc)]
    one = index[(2 % p, 1)]
    out = {1: W[one][:]}
    for F in range(2, fmax + 1):
        new = [[0] * p for _ in range(nc)]
        for C in range(nc):
            row = new[C]
            for D in range(nc):
                t, w = table[C][D], W[D]
                for u in range(p):
                    if t[u]:
                        tu = t[u]
                        for m in range(p):
                            row[(m + u) % p] += tu * w[m]
        W = new
        out[F] = W[one][:]
    return out, len(els)


def torus_counts(elements, mult, unit, trace, p, fmax):
    """T_F(M) on an abelian group: tuples with product 1 and total trace M, for F = 1..fmax"""
    idx = {e: i for i, e in enumerate(elements)}
    n = len(elements)
    prod = [[idx[mult(a, b)] for b in elements] for a in elements]
    tr = [trace(e) % p for e in elements]
    A = [[0] * p for _ in range(n)]
    for i in range(n):
        A[i][tr[i]] += 1
    out = {1: A[idx[unit]][:]}
    for F in range(2, fmax + 1):
        new = [[0] * p for _ in range(n)]
        for i in range(n):
            for j in range(n):
                k, u, row, src = prod[i][j], tr[j], None, A[i]
                row = new[k]
                for m in range(p):
                    if src[m]:
                        row[(m + u) % p] += src[m]
        A = new
        out[F] = A[idx[unit]][:]
    return out


def nonresidue(p):
    return next(d for d in range(2, p) if pow(d, (p - 1) // 2, p) == p - 1)


def part1(primes=(3, 5, 7, 11, 13, 17, 19, 23), fmax=6):
    print("1. SL(2, Z/p): F faces of a sphere against the mesh whose F step factors multiply to 1")
    ok = tried = 0
    const_ok = const_tried = 0
    for p in primes:
        N, order = sl2_counts(p, fmax)
        inv = lambda x: pow(x, p - 2, p)
        T = torus_counts(list(range(1, p)), lambda a, b: a * b % p, 1, lambda x: x + inv(x), p, fmax)
        d = nonresidue(p)
        norm1 = [(e, f) for e in range(p) for f in range(p) if (e * e - d * f * f) % p == 1]
        Tn = torus_counts(norm1, lambda a, b: ((a[0] * b[0] + d * a[1] * b[1]) % p, (a[0] * b[1] + a[1] * b[0]) % p),
                          (1, 0), lambda z: 2 * z[0], p, fmax)
        assert len(norm1) == p + 1
        for F in range(1, fmax + 1):
            assert sum(N[F]) == order ** (F - 1)
            sign = -1 if F % 2 else 1
            dev = [2 * N[F][M] - p ** (F - 1) * ((p + 1) * T[F][M] + sign * (p - 1) * Tn[F][M]) for M in range(p)]
            tried += p - 1
            ok += sum(dev[M] == dev[0] for M in range(1, p))
            want = (2 * order ** (F - 1) - p ** (F - 1) * ((p + 1) * (p - 1) ** (F - 1)
                                                         + sign * (p - 1) * (p + 1) ** (F - 1)))
            const_tried += 1
            const_ok += (dev[0] * p == want)
        if p == 7:
            print(f"   example p = 7, F = 3: N = {N[3]}")
            print(f"                         T = {T[3]}, T' = {Tn[3]}")
    print(f"   the formula holds up to one constant per case in {ok} of {tried} values of M (p = 3 to 23, F = 1 to 6)")
    print(f"   the constant is the one fixed by the total number of tuples in {const_ok} of {const_tried} cases")


# ---------------------------------------------------------------- SL(3)

def sl3_kernels():
    from numba import njit, prange

    @njit(cache=True)
    def elements(p):
        n = 0
        out = np.zeros((p ** 3 * (p * p - 1) * (p ** 3 - 1), 9), dtype=np.int16)
        for a in range(p):
            for b in range(p):
                for c in range(p):
                    for d in range(p):
                        for e in range(p):
                            for f in range(p):
                                m1, m2, m3 = b * f - e * c, a * f - d * c, a * e - b * d
                                for g in range(p):
                                    for h in range(p):
                                        for i in range(p):
                                            if (g * m1 - h * m2 + i * m3) % p == 1:
                                                out[n, 0], out[n, 1], out[n, 2] = a, b, c
                                                out[n, 3], out[n, 4], out[n, 5] = d, e, f
                                                out[n, 6], out[n, 7], out[n, 8] = g, h, i
                                                n += 1
        return out[:n]

    @njit(cache=True)
    def tau(U, p):
        tr = U[0] + U[4] + U[8]
        e2 = U[0] * U[4] - U[1] * U[3] + U[0] * U[8] - U[2] * U[6] + U[4] * U[8] - U[5] * U[7]
        return (tr + e2) % p

    @njit(cache=True)
    def invariants(els, p):
        """trace, second coefficient and the degree of the smallest equation of each element"""
        n = els.shape[0]
        out = np.zeros((n, 3), dtype=np.int64)
        S = np.zeros(9, dtype=np.int64)
        for k in range(n):
            U = els[k].astype(np.int64)
            out[k, 0] = (U[0] + U[4] + U[8]) % p
            out[k, 1] = (U[0] * U[4] - U[1] * U[3] + U[0] * U[8] - U[2] * U[6] + U[4] * U[8] - U[5] * U[7]) % p
            for r in range(3):
                for c in range(3):
                    S[3 * r + c] = (U[3 * r] * U[c] + U[3 * r + 1] * U[3 + c] + U[3 * r + 2] * U[6 + c]) % p
            offdiag = U[1] or U[2] or U[3] or U[5] or U[6] or U[7]
            if not offdiag and U[0] == U[4] and U[4] == U[8]:
                out[k, 2] = 1
                continue
            deg = 3
            for al in range(p):                         # is U^2 = al U + be for some al, be
                be = (S[0] - al * U[0]) % p
                good = True
                for j in range(9):
                    if (S[j] - al * U[j] - (be if j % 4 == 0 else 0)) % p != 0:
                        good = False
                        break
                if good:
                    deg = 2
                    break
            out[k, 2] = deg
        return out

    @njit(parallel=True, cache=True)
    def triples(els, reps, weights, p):
        """number of (U1, U2) with tau(U1) + tau(U2) + tau(U1 U2) = M, U1 over the classes with their sizes"""
        nr, n = reps.shape[0], els.shape[0]
        hist = np.zeros((nr, p), dtype=np.int64)
        for r in prange(nr):
            R = reps[r].astype(np.int64)
            tr_R = (R[0] + R[4] + R[8] + R[0] * R[4] - R[1] * R[3] + R[0] * R[8] - R[2] * R[6] + R[4] * R[8] - R[5] * R[7]) % p
            P = np.zeros(9, dtype=np.int64)
            for k in range(n):
                U = els[k]
                for a in range(3):
                    for b in range(3):
                        P[3 * a + b] = (R[3 * a] * U[b] + R[3 * a + 1] * U[3 + b] + R[3 * a + 2] * U[6 + b]) % p
                tU = (U[0] + U[4] + U[8] + U[0] * U[4] - U[1] * U[3] + U[0] * U[8] - U[2] * U[6] + U[4] * U[8] - U[5] * U[7]) % p
                tP = (P[0] + P[4] + P[8] + P[0] * P[4] - P[1] * P[3] + P[0] * P[8] - P[2] * P[6] + P[4] * P[8] - P[5] * P[7]) % p
                hist[r, (tr_R + tU + tP) % p] += 1
        return hist

    return elements, invariants, triples


class Field:
    """the field of p^k elements, k = 2 or 3, as tuples of coefficients"""

    def __init__(self, p, k):
        self.p, self.k = p, k
        for coeffs in itertools.product(range(p), repeat=k):
            # t^k = coeffs[0] + coeffs[1] t + ...; irreducible when it has no root (k = 2, 3)
            if all((pow(t, k, p) - sum(c * pow(t, j, p) for j, c in enumerate(coeffs))) % p for t in range(p)):
                self.red = coeffs
                break
        self.one = tuple([1] + [0] * (k - 1))

    def mul(self, a, b):
        p, k = self.p, self.k
        full = [0] * (2 * k - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                full[i + j] += x * y
        for d in range(2 * k - 2, k - 1, -1):
            c = full[d] % p
            full[d] = 0
            for j, r in enumerate(self.red):
                full[d - k + j] += c * r
        return tuple(x % p for x in full[:k])

    def power(self, a, n):
        out = self.one
        while n:
            if n & 1:
                out = self.mul(out, a)
            a = self.mul(a, a)
            n >>= 1
        return out

    def trace_norm(self, a):
        p, k = self.p, self.k
        conj, tr, nm = a, [0] * k, self.one
        for _ in range(k):
            tr = [(x + y) % p for x, y in zip(tr, conj)]
            nm = self.mul(nm, conj)
            conj = self.power(conj, p)
        assert all(x == 0 for x in tr[1:]) and all(x == 0 for x in nm[1:])
        return tr[0], nm[0]


def sl3_tori(p):
    """the three forms of the diagonal elements, each as (elements, product, unit, tau)"""
    inv = lambda x: pow(x, p - 2, p)
    Ta = [(x, y) for x in range(1, p) for y in range(1, p)]
    tau_a = lambda t: (t[0] + t[1] + inv(t[0] * t[1]) + inv(t[0]) + inv(t[1]) + t[0] * t[1]) % p
    mul_a = lambda s, t: (s[0] * t[0] % p, s[1] * t[1] % p)
    F2, F3 = Field(p, 2), Field(p, 3)
    Tb = [z for z in itertools.product(range(p), repeat=2) if any(z)]

    def tau_b(z):                          # eigenvalues z, z^p and 1/norm(z)
        tr, nm = F2.trace_norm(z)
        tri, _ = F2.trace_norm(F2.power(z, p * p - 2))
        return (tr + inv(nm) + tri + nm) % p

    Tc = [z for z in itertools.product(range(p), repeat=3) if any(z) and F3.trace_norm(z)[1] == 1]

    def tau_c(z):                          # eigenvalues z, z^p, z^(p^2), with norm 1
        return (F3.trace_norm(z)[0] + F3.trace_norm(F3.power(z, p ** 3 - 2))[0]) % p

    assert len(Tb) == p * p - 1 and len(Tc) == p * p + p + 1
    return ((Ta, mul_a, (1, 1), tau_a), (Tb, F2.mul, F2.one, tau_b), (Tc, F3.mul, F3.one, tau_c))


def part2(primes=(5, 7)):
    print("2. SL(3, Z/p): one element by its trace (F = 2), and three faces of a sphere (F = 3)")
    elements, invariants, triples = sl3_kernels()
    ok = {2: 0, 3: 0}
    tried = {2: 0, 3: 0}
    for p in primes:
        els = elements(p)
        order = p ** 3 * (p * p - 1) * (p ** 3 - 1)
        assert els.shape[0] == order
        inv = invariants(els, p)
        code = inv[:, 0] * 4 * p + inv[:, 1] * 4 + inv[:, 2]
        _, first, counts = np.unique(code, return_index=True, return_counts=True)
        reps, weights = els[first], counts
        N2 = np.bincount((inv[:, 0] + inv[:, 1]) % p, minlength=p)                   # one element by tau
        hist = triples(els, reps, weights, p)
        N3 = [int(sum(int(weights[r]) * int(hist[r, M]) for r in range(len(weights)))) for M in range(p)]
        assert sum(N3) == order ** 2
        tori = sl3_tori(p)
        T = [torus_counts(el, mul, unit, tau, p, 3) for el, mul, unit, tau in tori]
        w = ((p + 1) * (p * p + p + 1), 3 * (p ** 3 - 1), 2 * (p - 1) ** 2 * (p + 1))
        half = (p + 1) // 2                                                          # F = 2: tau(U) = M/2
        dev2 = [6 * int(N2[M]) - p ** 3 * (w[0] * T[0][2][2 * M % p] + w[1] * T[1][2][2 * M % p] + w[2] * T[2][2][2 * M % p])
                for M in range(p)]
        dev3 = [6 * N3[M] - p ** 6 * (w[0] * T[0][3][M] - w[1] * T[1][3][M] + w[2] * T[2][3][M]) for M in range(p)]
        for F, dev in ((2, dev2), (3, dev3)):
            tried[F] += p - 1
            ok[F] += sum(dev[M] == dev[0] for M in range(1, p))
        print(f"   p = {p}: {len(weights)} classes; F = 3 counts {N3}")
        print(f"          deviations from the formula, F = 2: {sorted(set(dev2))}, F = 3: {sorted(set(dev3))}")
    print(f"   the formula holds up to one constant per case: F = 2 in {ok[2]} of {tried[2]} values of M, "
          f"F = 3 in {ok[3]} of {tried[3]}")


def part3():
    print("3. The meshes behind the closed surfaces of SU(2)")
    print("   F = 3: x1 x2 x3 = 1 is the triangular net, the net of one face of SU(3)")
    print("   F = 4: x1 x2 x3 x4 = 1 is the body-centred cubic mesh: with x1 = s1 s2 s3, x2 = s1/(s2 s3), x3 = s2/(s1 s3),")
    print("          x4 = s3/(s1 s2) the sum is (s1 + 1/s1)(s2 + 1/s2)(s3 + 1/s3)")
    ok = tried = 0
    for p in (5, 7, 11, 13):
        inv = lambda x: pow(x, p - 2, p)
        for s in itertools.product(range(1, p), repeat=3):
            x = (s[0] * s[1] * s[2], s[0] * inv(s[1] * s[2]), s[1] * inv(s[0] * s[2]), s[2] * inv(s[0] * s[1]))
            lhs = sum(v + inv(v % p) for v in x) % p
            rhs = (s[0] + inv(s[0])) * (s[1] + inv(s[1])) * (s[2] + inv(s[2])) % p
            prod = x[0] * x[1] * x[2] * x[3] % p
            tried += 1
            ok += (lhs == rhs and prod == 1)
    print(f"          checked at {ok} of {tried} points")
    print("   F = 6, the cube of the 4D mesh: six step factors with product 1; the special values of M, where the")
    print("          equation has a singular point, are 12, 6, -6, -12, 4, -4 and the two values 4 sqrt(2), -4 sqrt(2)")


if __name__ == "__main__":
    part0()
    part1()
    part2()
    part3()
