"""The gluon field where three surfaces meet along a curve: two cubes of the mesh that share a face.

    python3 gluon_junction.py          every check (about one minute)

Where the equation comes from. A group element g_e sits on every edge, the face f carries the product U_f of its
edges in order, and the equation is: the sum over the faces of tr U_f equals M. Two cubes that share a face have
12 vertices, 20 edges and 11 faces, and each edge of the shared face lies in three faces. The complex is three
discs with one boundary curve: the shared face (1 face) and the rest of each cube (5 faces each). Fixing the gauge
on a tree of edges leaves the product W around the common curve, and the faces of each disc multiply to W:

    fields with total M  =  |G|^(V - 1)  x  K(M)
    K(M) = number of (a_1..a_F1, b_1..b_F2, c_1..c_F0) with a_1 ... a_F1 = b_1 ... b_F2 = c_1 ... c_F0
           and tr a_1 + ... + tr c_F0 = M                          (F1, F2, F0 = faces of the three discs)

Checks: the sum of K(M) over M is |G|^(F - 2), with F = F1 + F2 + F0. Two discs in place of three give the sphere
of F1 + F2 faces. Small complexes of the same kind are enumerated field by field (part 0).

Formula, derived by hand from the characters of SL(2, Z/p) and tested here:

    K(M) = p^(F-3) [ p(p+1)/2 A(M)  -  (-1)^F p(p-1)/2 A'(M)  +  p(p^2-1)/8 C(M) ]  +  a constant

    A(M)  = the mesh of the circle group on the same complex: step factors x (F1 of them), y (F2), v (F0) in Z/p
            with prod x = prod y = prod v, and the sum of all x + 1/x equal to M
    A'(M) = the same with the step factors among the p + 1 elements of norm 1 of the field of p^2 elements
    C(M)  = the centre term: for e = 1 and e = -1, each disc is closed on its own with its step factors
            multiplying to e, and the three counts are combined; a disc of F faces enters as
            T_F(e) + (-1)^F T'_F(e), the counts on the two forms of the diagonal elements

A disc of one face has T_1(e) = T'_1(e), so the centre term is absent when the shared wall is a single face.
"""
import random

import numpy as np

from gluon_surface import nonresidue

PRIMES = (3, 5, 7, 11, 13, 17, 19, 23)


def conv(a, b, p):
    out = [0] * p
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[(i + j) % p] += x * y
    return out


def conv3(a, b, c, p):
    return conv(conv(a, b, p), c, p)


# ---------------------------------------------------------------- exact counts from the classes of the group

def sl2_discs(p, fmax):
    """D[F][C][m]: tuples (U_1..U_F) with product a fixed element of the class C and total trace m"""
    els = [(a, b, c, d) for a in range(p) for b in range(p) for c in range(p) for d in range(p)
           if (a * d - b * c) % p == 1]

    def key(g):
        a, b, c, d = g
        return ((a + d) % p, int(b == 0 and c == 0 and a == d))        # the trace, and whether g is 1 or -1

    keys = sorted({key(g) for g in els})
    index = {k: i for i, k in enumerate(keys)}
    nc = len(keys)
    rep, size = {}, [0] * nc
    for g in els:
        i = index[key(g)]
        rep.setdefault(i, g)
        size[i] += 1
    table = [[[0] * p for _ in range(nc)] for _ in range(nc)]            # table[C][D][u]: h in D with tr(h^-1 c_C) = u
    for C in range(nc):
        A, B, Cc, Dd = rep[C]
        for h in els:
            a, b, c, d = h
            table[C][index[key(h)]][(d * A - b * Cc - c * B + a * Dd) % p] += 1
    D = {1: [[1 if keys[C][0] == m else 0 for m in range(p)] for C in range(nc)]}
    for F in range(2, fmax + 1):
        prev, new = D[F - 1], [[0] * p for _ in range(nc)]
        for C in range(nc):
            row = new[C]
            for Dc in range(nc):
                t, w = table[C][Dc], prev[Dc]
                for u in range(p):
                    tu = t[u]
                    if tu:
                        for m in range(p):
                            row[(m + u) % p] += tu * w[m]
        D[F] = new
    return D, size, index[(2 % p, 1)], len(els), keys


def junction(D, size, Fs, p):
    """K(M) for three discs of Fs faces with one boundary curve"""
    out = [0] * p
    for C, s in enumerate(size):
        term = conv3(D[Fs[0]][C], D[Fs[1]][C], D[Fs[2]][C], p)
        for M in range(p):
            out[M] += s * term[M]
    return out


# ---------------------------------------------------------------- the meshes of the formula

def torus_tables(elements, mult, trace, p, fmax):
    """T[F][i][m]: tuples of F elements with product elements[i] and total trace m"""
    idx = {e: i for i, e in enumerate(elements)}
    n = len(elements)
    prod = [[idx[mult(a, b)] for b in elements] for a in elements]
    tr = [trace(e) % p for e in elements]
    A = [[0] * p for _ in range(n)]
    for i in range(n):
        A[i][tr[i]] += 1
    out = {1: A}
    for F in range(2, fmax + 1):
        new = [[0] * p for _ in range(n)]
        for i in range(n):
            src = A[i]
            for j in range(n):
                row, u = new[prod[i][j]], tr[j]
                for m in range(p):
                    if src[m]:
                        row[(m + u) % p] += src[m]
        A = new
        out[F] = A
    return out, idx


def meshes(p, fmax):
    inv = lambda x: pow(x, p - 2, p)
    T, idx = torus_tables(list(range(1, p)), lambda a, b: a * b % p, lambda x: x + inv(x), p, fmax)
    d = nonresidue(p)
    norm1 = [(e, f) for e in range(p) for f in range(p) if (e * e - d * f * f) % p == 1]
    assert len(norm1) == p + 1
    Tn, idxn = torus_tables(norm1, lambda a, b: ((a[0] * b[0] + d * a[1] * b[1]) % p, (a[0] * b[1] + a[1] * b[0]) % p),
                            lambda z: 2 * z[0], p, fmax)
    return T, idx, Tn, idxn


def formula_parts(p, Fs, T, idx, Tn, idxn):
    """A(M), A'(M), C(M)"""
    A, An, C = [0] * p, [0] * p, [0] * p
    for i in range(len(T[1])):
        A = [x + y for x, y in zip(A, conv3(T[Fs[0]][i], T[Fs[1]][i], T[Fs[2]][i], p))]
    for i in range(len(Tn[1])):
        An = [x + y for x, y in zip(An, conv3(Tn[Fs[0]][i], Tn[Fs[1]][i], Tn[Fs[2]][i], p))]
    for e, en in ((1, (1, 0)), (p - 1, (p - 1, 0))):
        fac = []
        for F in Fs:
            s = 1 if F % 2 == 0 else -1
            fac.append([T[F][idx[e]][m] + s * Tn[F][idxn[en]][m] for m in range(p)])
        C = [x + y for x, y in zip(C, conv3(fac[0], fac[1], fac[2], p))]
    return A, An, C


def formula(p, Fs, A, An, C, centre=True):
    F = sum(Fs)
    sign = -1 if F % 2 == 0 else 1
    return [p ** (F - 3) * (p * (p + 1) // 2 * A[M] + sign * (p * (p - 1) // 2) * An[M]
                            + (p * (p * p - 1) // 8 * C[M] if centre else 0)) for M in range(p)]


# ---------------------------------------------------------------- complexes enumerated field by field

def group_tables(p):
    els = [(a, b, c, d) for a in range(p) for b in range(p) for c in range(p) for d in range(p)
           if (a * d - b * c) % p == 1]
    idx = {g: i for i, g in enumerate(els)}
    mul = np.array([[idx[((a * e + b * g) % p, (a * f + b * h) % p, (c * e + d * g) % p, (c * f + d * h) % p)]
                     for (e, f, g, h) in els] for (a, b, c, d) in els], dtype=np.int64)
    inv = np.array([idx[(d, (-b) % p, (-c) % p, a)] for (a, b, c, d) in els], dtype=np.int64)
    tr = np.array([(a + d) % p for (a, b, c, d) in els], dtype=np.int64)
    return mul, inv, tr, idx[(1, 0, 0, 1)]


def kernel():
    from numba import njit, prange

    @njit(parallel=True, cache=True)
    def enumerate_fields(mul, inv, tr, p, face_edge, face_sign, face_len, start, free, ident):
        """every field on the free edges, the other edges held at the values in start"""
        n, nf, nfaces = mul.shape[0], free.shape[0], face_len.shape[0]
        hist = np.zeros((n, p), dtype=np.int64)
        for first in prange(n):
            g = start.copy()
            g[free[0]] = first
            for k in range(1, nf):
                g[free[k]] = 0
            done = False
            while not done:
                total = 0
                for f in range(nfaces):
                    u = ident
                    for j in range(face_len[f]):
                        x = g[face_edge[f, j]]
                        if face_sign[f, j] < 0:
                            x = inv[x]
                        u = mul[u, x]
                    total += tr[u]
                hist[first, total % p] += 1
                k = nf - 1
                while k >= 1:
                    g[free[k]] += 1
                    if g[free[k]] < n:
                        break
                    g[free[k]] = 0
                    k -= 1
                if k < 1:
                    done = True
        return hist.sum(axis=0)

    return enumerate_fields


def pack(faces):
    width = max(len(f) for f in faces)
    edge = np.zeros((len(faces), width), dtype=np.int64)
    sign = np.ones((len(faces), width), dtype=np.int64)
    for i, f in enumerate(faces):
        for j, (e, s) in enumerate(f):
            edge[i, j], sign[i, j] = e, s
    return edge, sign, np.array([len(f) for f in faces], dtype=np.int64)


def pillow(Fs):
    """two vertices; edges 0 and 1 make the common curve; a disc of F faces is a chain of F faces with two sides"""
    faces, nxt = [], 2
    for F in Fs:
        chain = [0] + list(range(nxt, nxt + F - 1)) + [1]
        nxt += F - 1
        faces += [[(chain[i], 1), (chain[i + 1], -1)] for i in range(F)]
    return faces, nxt                                                   # faces, number of edges


def triangles(tris):
    """faces with three sides on numbered vertices; the edge (i, j), i < j, runs from i to j"""
    edges = {}
    faces = []
    for (i, j, k) in tris:
        for pair in ((i, j), (j, k), (i, k)):
            edges.setdefault(pair, len(edges))
        faces.append([(edges[(i, j)], 1), (edges[(j, k)], 1), (edges[(i, k)], -1)])
    return faces, edges


def part0():
    print("0. Complexes of three discs with one boundary curve, enumerated field by field")
    enumerate_fields = kernel()
    rng = random.Random(1)
    ok = tried = 0
    cache = {}

    def exact(p, Fs):
        if p not in cache:
            cache[p] = sl2_discs(p, 4)
        D, size, one, order, keys = cache[p]
        return junction(D, size, Fs, p), order

    def run(name, p, faces, nedges, fixed, Fs, power):
        nonlocal ok, tried
        mul, inv, tr, ident = group_tables(p)
        K, order = exact(p, Fs)
        edge, sign, length = pack(faces)
        start = np.zeros(nedges, dtype=np.int64)
        for e, v in fixed.items():
            start[e] = v
        free = np.array([e for e in range(nedges) if e not in fixed], dtype=np.int64)
        got = [int(x) for x in enumerate_fields(mul, inv, tr, p, edge, sign, length, start, free, ident)]
        want = [order ** power * k for k in K]
        tried += 1
        ok += (got == want)
        held = f", {len(fixed)} edges held at {'1' if all(v == ident for v in fixed.values()) else 'random elements'}" if fixed else ""
        print(f"   {name}, p = {p}{held}: {order}^{len(free)} fields counted, equal to the reduction: {got == want}")
        return got

    # chains of faces with two sides: every edge free at p = 3, one edge held at p = 5
    for Fs in ((2, 2, 1), (2, 2, 2), (3, 2, 2)):
        faces, ne = pillow(Fs)
        example = run(f"faces with two sides, discs of {Fs} faces", 3, faces, ne, {}, Fs, 1)
        if Fs == (2, 2, 2):
            print(f"      fields by M: {example}")
    faces, ne = pillow((2, 2, 2))
    run("faces with two sides, discs of (2, 2, 2) faces", 5, faces, ne, {0: rng.randrange(120)}, (2, 2, 2), 0)

    # two tetrahedra that share a face: vertices 0, 1, 2 on the shared face, apexes 3 and 4
    faces, edges = triangles([(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3), (0, 1, 4), (0, 2, 4), (1, 2, 4)])
    tree = [edges[(0, 1)], edges[(0, 2)], edges[(0, 3)], edges[(0, 4)]]
    ident = group_tables(3)[3]
    run("two tetrahedra that share a face", 3, faces, len(edges), {e: ident for e in tree}, (3, 3, 1), 0)
    run("two tetrahedra that share a face", 3, faces, len(edges), {e: rng.randrange(24) for e in tree}, (3, 3, 1), 0)

    # a square 0-1-2-3 with three discs on it: two triangles on one diagonal, two on the other, a cone from 4
    faces, edges = triangles([(0, 1, 2), (0, 2, 3), (0, 1, 3), (1, 2, 3), (0, 1, 4), (1, 2, 4), (2, 3, 4), (0, 3, 4)])
    tree = [edges[(0, 4)], edges[(1, 4)], edges[(2, 4)], edges[(3, 4)]]
    run("a square with two pairs of triangles and a cone", 3, faces, len(edges), {e: ident for e in tree}, (4, 2, 2), 0)
    run("a square with two pairs of triangles and a cone", 3, faces, len(edges), {e: rng.randrange(24) for e in tree}, (4, 2, 2), 0)
    print(f"   the reduction to K(M) holds in {ok} of {tried} enumerations")

    # the circle group on the chains of faces with two sides
    ok = tried = 0
    for p in (3, 5, 7, 11, 13):
        inv = lambda x: pow(x, p - 2, p)
        T, idx, Tn, idxn = meshes(p, 2)
        for Fs in ((2, 2, 1), (2, 2, 2)):
            faces, ne = pillow(Fs)
            A, _, _ = formula_parts(p, Fs, T, idx, Tn, idxn)
            hist = [0] * p
            x = [1] * ne
            while True:
                total = sum(x[a] * inv(x[b]) + x[b] * inv(x[a]) for ((a, _), (b, _)) in faces) % p
                hist[total] += 1
                k = ne - 1
                while k >= 0:
                    x[k] += 1
                    if x[k] < p:
                        break
                    x[k] = 1
                    k -= 1
                if k < 0:
                    break
            tried += 1
            ok += (hist == [(p - 1) * a for a in A])
    print(f"   the circle group on the same chains: fields by M equal (p - 1) A(M) in {ok} of {tried} cases (p = 3 to 13)")


def part1(tables):
    print("1. Limit: two discs with one boundary curve are a sphere")
    ok = tried = 0
    for p in PRIMES:
        D, size, one, order, keys = tables[p][0]
        for F1, F2 in ((1, 1), (2, 3), (4, 4), (3, 5), (1, 7)):
            got = [sum(s * conv(D[F1][C], D[F2][C], p)[M] for C, s in enumerate(size)) for M in range(p)]
            tried += p
            ok += sum(got[M] == D[F1 + F2][one][M] for M in range(p))
    print(f"   the count equals the sphere of F1 + F2 faces at {ok} of {tried} values of M")


def part_disc(tables, fmax=8):
    print("1b. One disc of F faces by the element W on its boundary, each line up to a constant in M")
    names = ("eigenvalues w, 1/w in Z/p", "eigenvalues in the field of p^2 elements", "W = 1 or -1",
             "W = 1 or -1 plus a nilpotent part")
    ok, tried = [0] * 4, [0] * 4
    for p in PRIMES:
        (D, size, one, order, keys), (T, idx, Tn, idxn) = tables[p]
        d = nonresidue(p)
        for C, (t, central) in enumerate(keys):
            for F in range(1, fmax + 1):
                s = 1 if F % 2 == 0 else -1
                if t in (2 % p, (-2) % p):
                    e = 1 if t == 2 % p else p - 1
                    a, b = T[F][idx[e]], Tn[F][idxn[(e, 0)]]
                    kind = 2 if central else 3
                    want = [p ** (F - 1) * ((p + 1) * a[M] + s * (p - 1) * b[M]) for M in range(p)] if central else \
                           [p ** (F - 1) * (a[M] - s * b[M]) for M in range(p)]
                    got = [2 * x for x in D[F][C]]
                else:
                    w = next((x for x in range(1, p) if (x * x - t * x + 1) % p == 0), None)
                    if w is not None:
                        kind, want = 0, [p ** (F - 1) * x for x in T[F][idx[w]]]
                    else:
                        z = next(z for z in idxn if 2 * z[0] % p == t)
                        kind, want = 1, [-s * p ** (F - 1) * x for x in Tn[F][idxn[z]]]
                    got = D[F][C]
                dev = [g - w_ for g, w_ in zip(got, want)]
                tried[kind] += p - 1
                ok[kind] += sum(dev[M] == dev[0] for M in range(1, p))
    forms = ("p^(F-1) T_F(w)", "(-1)^(F+1) p^(F-1) T'_F(z)", "p^(F-1)/2 [ (p+1) T_F(e) + (-1)^F (p-1) T'_F(e) ]",
             "p^(F-1)/2 [ T_F(e) - (-1)^F T'_F(e) ]")
    for k in range(4):
        print(f"   {names[k]}: {forms[k]}, {ok[k]} of {tried[k]} values of M")


def test(tables, cases, centre):
    ok = tried = whole = 0
    for p in PRIMES:
        (D, size, one, order, keys), (T, idx, Tn, idxn) = tables[p]
        for Fs in cases:
            K = junction(D, size, Fs, p)
            assert sum(K) == order ** (sum(Fs) - 2)
            A, An, C = formula_parts(p, Fs, T, idx, Tn, idxn)
            dev = [k - r for k, r in zip(K, formula(p, Fs, A, An, C, centre))]
            good = sum(dev[M] == dev[0] for M in range(1, p))
            tried += p - 1
            ok += good
            whole += (good == p - 1)
    return ok, tried, whole, len(PRIMES) * len(cases)


def part2(tables):
    print("2. Two cubes that share a face: discs of (5, 5, 1) faces, 11 step factors with two relations")
    p = 7
    (D, size, one, order, keys), (T, idx, Tn, idxn) = tables[p]
    K = junction(D, size, (5, 5, 1), p)
    A, An, C = formula_parts(p, (5, 5, 1), T, idx, Tn, idxn)
    print(f"   example p = 7: K  = {K}")
    print(f"                  A  = {A}")
    print(f"                  A' = {An}")
    print(f"                  C  = {C}")
    ok, tried, _, _ = test(tables, [(5, 5, 1)], centre=False)
    print(f"   K = p^8 [ p(p+1)/2 A + p(p-1)/2 A' ] + a constant at {ok} of {tried} values of M (p = 3 to 23)")
    wall1 = [(1, 1, 1), (2, 2, 1), (3, 3, 1), (5, 5, 1), (8, 6, 1), (7, 2, 1)]
    ok, tried, _, _ = test(tables, wall1, centre=False)
    print(f"   every wall of one face, discs {wall1}:")
    print(f"   the mesh of the circle group and its second form give the count at {ok} of {tried} values of M")


def part3(tables):
    print("3. A wall of two or more faces: the centre term")
    wall2 = [(2, 2, 2), (3, 2, 2), (4, 2, 2), (8, 8, 2), (3, 3, 3), (5, 4, 3), (4, 4, 4), (7, 6, 5)]
    ok, tried, _, _ = test(tables, wall2, centre=True)
    print(f"   discs {wall2}")
    print(f"   with the centre term the formula holds at {ok} of {tried} values of M (p = 3 to 23)")
    ok, tried, whole, cases = test(tables, wall2, centre=False)
    print(f"   control, without the centre term: {ok} of {tried} values of M, and {whole} of {cases} cases whole")
    p = 7
    (D, size, one, order, keys), (T, idx, Tn, idxn) = tables[p]
    for Fs in ((2, 2, 2), (8, 8, 2)):
        K = junction(D, size, Fs, p)
        A, An, C = formula_parts(p, Fs, T, idx, Tn, idxn)
        F = sum(Fs)
        sign = -1 if F % 2 == 0 else 1
        mesh = [p ** (F - 3) * (p * (p + 1) // 2 * A[M] + sign * (p * (p - 1) // 2) * An[M]) for M in range(p)]
        cen = [p ** (F - 3) * (p * (p * p - 1) // 8) * C[M] for M in range(p)]
        spread = lambda v: max(v) - min(v)
        print(f"   p = 7, discs {Fs}: C = {C}")
        print(f"      spread over M: count {spread(K):.3e}, mesh terms {spread(mesh):.3e}, centre term {spread(cen):.3e}")


if __name__ == "__main__":
    part0()
    tables = {p: (sl2_discs(p, 8), meshes(p, 8)) for p in PRIMES}
    part1(tables)
    part_disc(tables)
    part2(tables)
    part3(tables)
