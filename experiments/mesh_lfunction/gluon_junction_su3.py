"""SL(3, Z/p) where three surfaces meet along a curve: the count at p = 5 and p = 7.

    python3 gluon_junction_su3.py          every check (about one minute)

Where the equation comes from. As in gluon_junction.py: a group element on every edge, the product U_f on every
face, and the sum over the faces of a value of U_f equal to M. SL(3) has two traces, tr U and tr U^-1, which are
complex conjugates on SU(3). Two equations are counted: the sum of tr U_f, and the sum of tr U_f + tr U_f^-1.
Three discs of F1, F2, F0 faces share one boundary curve, their faces are turned the same way around it, and

    K(M) = number of (a_1..a_F1, b_1..b_F2, c_1..c_F0) with a_1 ... a_F1 = b_1 ... b_F2 = c_1 ... c_F0
           and the sum of the values of all F = F1 + F2 + F0 elements equal to M.

Prediction, written before the count (NOTES.md, 19 December 2026): a term from the centre of the group, which is
the cube roots of 1 in Z/p, three of them for p = 1 mod 3 and one for p = 2 mod 3, and a further term where two of
the three eigenvalues are equal.

Formula, from the characters of the group (Deligne and Lusztig, with the Green polynomials of GL(3)). The diagonal
elements have three forms: a, three eigenvalues in Z/p; b, one in Z/p and two in the field of p^2 elements; c,
three in the field of p^3 elements. T^a_F(t), T^b_F(t), T^c_F(t) count F elements of one form with product t.

    K(M) = p^(3F-9) [ mesh + wall + centre ] + a constant

    mesh   = p^3 (p+1)(p^2+p+1)/6 A^a  -  (-1)^F p^3 (p^3-1)/2 A^b  +  p^3 (p^2-1)(p-1)/3 A^c,
             A^x(M) = the sum over all t of the form x of the three disc counts T^x(t) combined
    wall   = |G|/(p-1) times the sum over a in Z/p, a not 0, of V1 V2 V3,
             V = [ T^a_F(a, a, 1/a^2) + (-1)^F T^b_F(a) ] / 2
    centre = |G| times the sum over the cube roots e of 1 in Z/p of U1 U2 V3 + U1 V2 U3 + V1 U2 U3 + (p-3) U1 U2 U3,
             U = [ T^a_F(e) + 3 (-1)^F T^b_F(e) + 2 T^c_F(e) ] / 6

Products of disc counts are taken in M, as sums over M1 + M2 + M3 = M. A disc of one face has U = V = 0.

Result. The formula holds for the equation with tr U alone. It fails for tr U + tr U^-1, because
tr U + tr U^-1 + 2 = (1 + X)(1 + Y)(1 + Z) on eigenvalues X, Y, Z: every element with an eigenvalue -1 has the
value -2, and the two forms a and b no longer cover each value evenly (part 4).
"""
import random

import numpy as np

from gluon_junction import conv3, kernel, pack, pillow, torus_tables
from gluon_surface import Field, sl3_kernels


def kernels():
    from numba import njit, prange

    @njit(parallel=True, cache=True)
    def products(els, taus, reps, class_of, rep_a, rep_b, nc, p):
        """table[r, D, u]: elements U with R_r U in the class D and tr U + tr U^-1 = u"""
        nr, n = reps.shape[0], els.shape[0]
        table = np.zeros((nr, nc, p), dtype=np.int64)
        bad = np.zeros(nr, dtype=np.int64)
        for r in prange(nr):
            R = reps[r].astype(np.int64)
            P = np.zeros(9, dtype=np.int64)
            for k in range(n):
                U = els[k]
                for a in range(3):
                    for b in range(3):
                        P[3 * a + b] = (R[3 * a] * U[b] + R[3 * a + 1] * U[3 + b] + R[3 * a + 2] * U[6 + b]) % p
                e1 = (P[0] + P[4] + P[8]) % p
                e2 = (P[0] * P[4] - P[1] * P[3] + P[0] * P[8] - P[2] * P[6] + P[4] * P[8] - P[5] * P[7]) % p
                deg = 3
                ra = rep_a[e1, e2]
                if ra >= 0:                                   # a repeated eigenvalue: find the smallest equation
                    rb = rep_b[e1, e2]
                    if P[1] == 0 and P[2] == 0 and P[3] == 0 and P[5] == 0 and P[6] == 0 and P[7] == 0 \
                            and P[0] == P[4] and P[4] == P[8]:
                        deg = 1
                    else:
                        zero = True
                        for i in range(3):
                            for j in range(3):
                                s = 0
                                for l in range(3):
                                    x = P[3 * i + l] - (ra if i == l else 0)
                                    y = P[3 * l + j] - (rb if l == j else 0)
                                    s += x * y
                                if s % p != 0:
                                    zero = False
                        if zero:
                            deg = 2
                cls = class_of[e1, e2, deg]
                if cls < 0:
                    bad[r] += 1
                else:
                    table[r, cls, taus[k]] += 1
        return table, bad.sum()

    @njit(parallel=True, cache=True)
    def direct2(els, taus, Ws, p, two):
        """for each W: pairs (U1, U2) with U1 U2 = W by total, counted directly; taus holds the value at U^-1"""
        nw, n = Ws.shape[0], els.shape[0]
        hist = np.zeros((nw, p), dtype=np.int64)
        for w in prange(nw):
            R = Ws[w].astype(np.int64)
            P = np.zeros(9, dtype=np.int64)
            for k in range(n):
                U = els[k]
                for a in range(3):
                    for b in range(3):
                        P[3 * a + b] = (R[3 * a] * U[b] + R[3 * a + 1] * U[3 + b] + R[3 * a + 2] * U[6 + b]) % p
                e1 = P[0] + P[4] + P[8]
                e2 = P[0] * P[4] - P[1] * P[3] + P[0] * P[8] - P[2] * P[6] + P[4] * P[8] - P[5] * P[7]
                hist[w, (e1 + two * e2 + taus[k]) % p] += 1
        return hist

    return products, direct2


def build(p, fmax, elements, invariants, products, two=True):
    """the classes of SL(3, Z/p) and D[F][C][m]: tuples of F elements with product in C and total m;
    the value of one element is tr U + tr U^-1 (two) or tr U alone"""
    els = elements(p)
    order = els.shape[0]
    inv = invariants(els, p)
    code = inv[:, 0] * 4 * p + inv[:, 1] * 4 + inv[:, 2]
    ucode, first, counts = np.unique(code, return_index=True, return_counts=True)
    keys = [(int(inv[i, 0]), int(inv[i, 1]), int(inv[i, 2])) for i in first]
    nc = len(keys)
    class_of = -np.ones((p, p, 4), dtype=np.int64)
    for i, (e1, e2, dg) in enumerate(keys):
        class_of[e1, e2, dg] = i
    rep_a = -np.ones((p, p), dtype=np.int64)
    rep_b = -np.ones((p, p), dtype=np.int64)
    for e1 in range(p):
        for e2 in range(p):
            for a in range(p):
                if (a ** 3 - e1 * a * a + e2 * a - 1) % p == 0 and (3 * a * a - 2 * e1 * a + e2) % p == 0:
                    rep_a[e1, e2], rep_b[e1, e2] = a, (e1 - 2 * a) % p
    taus = ((inv[:, 0] + (inv[:, 1] if two else 0)) % p).astype(np.int64)             # the value at U
    taus_inv = ((inv[:, 1] + (inv[:, 0] if two else 0)) % p).astype(np.int64)         # the value at U^-1
    table, bad = products(els, taus_inv, els[first], class_of, rep_a, rep_b, nc, p)
    assert bad == 0
    tab = table.tolist()
    D = {1: [[1 if (k[0] + (k[1] if two else 0)) % p == m else 0 for m in range(p)] for k in keys]}
    for F in range(2, fmax + 1):
        prev, new = D[F - 1], [[0] * p for _ in range(nc)]
        for C in range(nc):
            row = new[C]
            for Dc in range(nc):
                t, w = tab[C][Dc], prev[Dc]
                for u in range(p):
                    tu = t[u]
                    if tu:
                        for m in range(p):
                            row[(m + u) % p] += tu * w[m]
        assert all(sum(r) == order ** (F - 1) for r in new)
        D[F] = new
    return dict(p=p, els=els, order=order, keys=keys, size=[int(c) for c in counts], D=D, code=code, ucode=ucode,
                taus=taus, taus_inv=taus_inv, two=two, one=keys.index((3 % p, 3 % p, 1)))


def junction(g, Fs):
    p, D = g["p"], g["D"]
    out = [0] * p
    for C, s in enumerate(g["size"]):
        term = conv3(D[Fs[0]][C], D[Fs[1]][C], D[Fs[2]][C], p)
        for M in range(p):
            out[M] += s * term[M]
    assert sum(out) == g["order"] ** (sum(Fs) - 2)
    return out


def tori(p, fmax, two=True):
    """the three forms of the diagonal elements with their counts, and the pair (e1, e2) of each element"""
    inv = lambda x: pow(x, p - 2, p)
    F2, F3 = Field(p, 2), Field(p, 3)
    Ta = [(x, y) for x in range(1, p) for y in range(1, p)]
    ea = {t: ((t[0] + t[1] + inv(t[0] * t[1])) % p, (inv(t[0]) + inv(t[1]) + t[0] * t[1]) % p) for t in Ta}
    Tb = [(x, y) for x in range(p) for y in range(p) if x or y]
    eb = {}
    for z in Tb:
        tr, nm = F2.trace_norm(z)
        tri = F2.trace_norm(F2.power(z, p * p - 2))[0]
        eb[z] = ((tr + inv(nm)) % p, (tri + nm) % p)
    Tc = [(x, y, z) for x in range(p) for y in range(p) for z in range(p)
          if (x or y or z) and F3.trace_norm((x, y, z))[1] == 1]
    ec = {z: (F3.trace_norm(z)[0], F3.trace_norm(F3.power(z, p ** 3 - 2))[0]) for z in Tc}
    assert len(Tc) == p * p + p + 1
    mul_a = lambda s, t: (s[0] * t[0] % p, s[1] * t[1] % p)
    out = {}
    for name, el, mul, e in (("a", Ta, mul_a, ea), ("b", Tb, F2.mul, eb), ("c", Tc, F3.mul, ec)):
        T, idx = torus_tables(el, mul, lambda t, e=e: e[t][0] + (e[t][1] if two else 0), p, fmax)
        out[name] = (T, idx, e)
    return out


TYPES = ("three eigenvalues in Z/p, all different", "one eigenvalue in Z/p, two in the field of p^2 elements",
         "three eigenvalues in the field of p^3 elements", "two equal eigenvalues a, a, 1/a^2",
         "two equal eigenvalues plus a nilpotent part", "W = e, a cube root of 1",
         "W = e plus a nilpotent part of square 0", "W = e plus a nilpotent part of cube 0")
FORMS = ("p^(3F-3) T^a", "(-1)^(F+1) p^(3F-3) T^b", "p^(3F-3) T^c",
         "p^(3F-3)/2 [ (p+1) T^a + (-1)^F (p-1) T^b ]", "p^(3F-3)/2 [ T^a - (-1)^F T^b ]",
         "p^(3F-3)/6 [ (p+1)(p^2+p+1) T^a + 3 (-1)^F (p^3-1) T^b + 2 (p-1)^2 (p+1) T^c ]",
         "p^(3F-3)/6 [ (2p+1) T^a - 3 (-1)^F T^b - 2 (p-1) T^c ]", "p^(3F-3)/6 [ T^a - 3 (-1)^F T^b + 2 T^c ]")


def disc_prediction(p, key, F, tor):
    """the type of the class and 6 times the predicted count on a disc of F faces"""
    (Ta, ia, ea), (Tb, ib, eb), (Tc, ic, ec) = tor["a"], tor["b"], tor["c"]
    e1, e2, deg = key
    s = 1 if F % 2 == 0 else -1
    q = p ** (3 * F - 3)
    roots = [t for t in range(p) if (t ** 3 - e1 * t * t + e2 * t - 1) % p == 0]
    rep = [a for a in roots if (3 * a * a - 2 * e1 * a + e2) % p == 0]
    if rep:
        a = rep[0]
        A, B = Ta[F][ia[(a, a)]], Tb[F][ib[(a, 0)]]
        if (e1 - 2 * a) % p != a:
            if deg == 2:
                return 3, [3 * q * ((p + 1) * A[m] + s * (p - 1) * B[m]) for m in range(p)]
            return 4, [3 * q * (A[m] - s * B[m]) for m in range(p)]
        C = Tc[F][ic[(a, 0, 0)]]
        if deg == 1:
            return 5, [q * ((p + 1) * (p * p + p + 1) * A[m] + 3 * s * (p ** 3 - 1) * B[m]
                            + 2 * (p - 1) ** 2 * (p + 1) * C[m]) for m in range(p)]
        if deg == 2:
            return 6, [q * ((2 * p + 1) * A[m] - 3 * s * B[m] - 2 * (p - 1) * C[m]) for m in range(p)]
        return 7, [q * (A[m] - 3 * s * B[m] + 2 * C[m]) for m in range(p)]
    if len(roots) == 3:
        return 0, [6 * q * x for x in Ta[F][ia[(roots[0], roots[1])]]]
    if len(roots) == 1:
        z = next(z for z in eb if z[1] and eb[z] == (e1, e2))
        return 1, [-6 * s * q * x for x in Tb[F][ib[z]]]
    z = next(z for z in ec if (z[1] or z[2]) and ec[z] == (e1, e2))
    return 2, [6 * q * x for x in Tc[F][ic[z]]]


def formula216(p, Fs, tor, walls=True, centre="all"):
    """216 times the formula for K(M), without its constant; the parts are returned as well"""
    (Ta, ia, _), (Tb, ib, _), (Tc, ic, _) = tor["a"], tor["b"], tor["c"]
    F = sum(Fs)
    order = p ** 3 * (p * p - 1) * (p ** 3 - 1)
    sgn = lambda f: 1 if f % 2 == 0 else -1
    add = lambda u, v: [x + y for x, y in zip(u, v)]

    def total(T):
        out = [0] * p
        for i in range(len(T[1])):
            out = add(out, conv3(T[Fs[0]][i], T[Fs[1]][i], T[Fs[2]][i], p))
        return out

    Aa, Ab, Ac = total(Ta), total(Tb), total(Tc)
    mesh = [36 * p ** 3 * (p + 1) * (p * p + p + 1) * Aa[M] - sgn(F) * 108 * p ** 3 * (p ** 3 - 1) * Ab[M]
            + 72 * p ** 3 * (p * p - 1) * (p - 1) * Ac[M] for M in range(p)]
    V2 = lambda f, a: [Ta[f][ia[(a, a)]][m] + sgn(f) * Tb[f][ib[(a, 0)]][m] for m in range(p)]
    U6 = lambda f, e: [Ta[f][ia[(e, e)]][m] + 3 * sgn(f) * Tb[f][ib[(e, 0)]][m] + 2 * Tc[f][ic[(e, 0, 0)]][m]
                       for m in range(p)]
    wall = [0] * p
    for a in range(1, p):
        wall = add(wall, conv3(V2(Fs[0], a), V2(Fs[1], a), V2(Fs[2], a), p))
    wall = [27 * (order // (p - 1)) * x for x in wall]
    cen = {}
    for e in range(1, p):
        if pow(e, 3, p) != 1:
            continue
        u, v = [U6(f, e) for f in Fs], [V2(f, e) for f in Fs]
        part = [(p - 3) * x for x in conv3(u[0], u[1], u[2], p)]
        for k in range(3):
            w = [v[i] if i == k else u[i] for i in range(3)]
            part = add(part, [3 * x for x in conv3(w[0], w[1], w[2], p)])
        cen[e] = [order * x for x in part]
    q = p ** (3 * F - 9)
    out = mesh[:]
    if walls:
        out = add(out, wall)
    for e, part in cen.items():
        if centre == "all" or (centre == "one" and e == 1):
            out = add(out, part)
    return [q * x for x in out], dict(mesh=[q * x for x in mesh], wall=[q * x for x in wall],
                                      centre={e: [q * x for x in part] for e, part in cen.items()})


def part0(elements, invariants, triples, products, direct2, groups, two):
    print("0. The counter for SL(3, Z/p)")
    # every field on a chain of faces with two sides, SL(3, Z/2), 168 elements
    g = build(2, 2, elements, invariants, products, two)
    els = [tuple(int(x) for x in row) for row in g["els"]]
    idx = {e: i for i, e in enumerate(els)}

    def mult(a, b):
        return tuple(sum(a[3 * i + l] * b[3 * l + j] for l in range(3)) % 2 for i in range(3) for j in range(3))

    mul = np.array([[idx[mult(a, b)] for b in els] for a in els], dtype=np.int64)
    ident = idx[(1, 0, 0, 0, 1, 0, 0, 0, 1)]
    inv = np.array([int(np.nonzero(mul[i] == ident)[0][0]) for i in range(len(els))], dtype=np.int64)
    enumerate_fields = kernel()
    rng = random.Random(2)
    ok = tried = 0
    for Fs, fixed in (((2, 2, 1), {}), ((2, 2, 2), {0: rng.randrange(168)})):
        faces, ne = pillow(Fs)
        edge, sign, length = pack(faces)
        start = np.zeros(ne, dtype=np.int64)
        for e, v in fixed.items():
            start[e] = v
        free = np.array([e for e in range(ne) if e not in fixed], dtype=np.int64)
        got = [int(x) for x in enumerate_fields(mul, inv, g["taus"], 2, edge, sign, length, start, free, ident)]
        want = [168 ** (0 if fixed else 1) * k for k in junction(g, Fs)]
        tried += 1
        ok += (got == want)
    print(f"   SL(3, Z/2), chains of faces with two sides, 168^4 fields counted: equal to the reduction in {ok} of {tried}")
    rng = np.random.default_rng(3)
    ok = tried = same = 0
    for p, g in groups.items():
        first = [int(np.nonzero(g["code"] == c)[0][0]) for c in g["ucode"]]
        if two:                # the sphere of three faces against the independent count of gluon_surface.py
            hist = triples(g["els"], g["els"][first], np.array(g["size"]), p)
            N3 = [sum(g["size"][r] * int(hist[r, M]) for r in range(len(first))) for M in range(p)]
            same += (N3 == g["D"][3][g["one"]])
        # a random element of every class: pairs with product W counted directly
        picks = [int(rng.choice(np.nonzero(g["code"] == c)[0])) for c in g["ucode"]]
        hist = direct2(g["els"], g["taus_inv"], g["els"][picks], p, two)
        for C in range(len(picks)):
            tried += 1
            ok += ([int(x) for x in hist[C]] == g["D"][2][C])
    print("   " + ", ".join(f"p = {p}: {g['order']} elements in {len(g['keys'])} classes" for p, g in groups.items()))
    if two:
        print(f"   the sphere of three faces equals the count of gluon_surface.py at {same} of {len(groups)} primes")
    print(f"   pairs with product W, counted directly for a random W of every class: {ok} of {tried} classes")


def part1(groups, tors, fmax, by_type):
    print("1. One disc of F faces by the element W on its boundary, each line up to a constant in M")
    ok, tried = [0] * 8, [0] * 8
    okF, triedF = [0] * (fmax + 1), [0] * (fmax + 1)
    ok1, tried1 = [0] * (fmax + 1), [0] * (fmax + 1)
    for p, g in groups.items():
        for C, key in enumerate(g["keys"]):
            for F in range(1, fmax + 1):
                kind, want = disc_prediction(p, key, F, tors[p])
                dev = [6 * x - w for x, w in zip(g["D"][F][C], want)]
                good = sum(dev[M] == dev[0] for M in range(1, p))
                tried[kind] += p - 1
                ok[kind] += good
                triedF[F] += p - 1
                okF[F] += good
                if C == g["one"]:
                    tried1[F] += p - 1
                    ok1[F] += good
    if by_type:
        for k in range(8):
            print(f"   {TYPES[k]}: {FORMS[k]}, {ok[k]} of {tried[k]} values of M")
    print("   by the number of faces, every class: " + ", ".join(f"F = {F}: {okF[F]} of {triedF[F]}" for F in range(1, fmax + 1)))
    print("   W = 1, the closed surface:           " + ", ".join(f"F = {F}: {ok1[F]} of {tried1[F]}" for F in range(1, fmax + 1)))


def test(groups, tors, cases, **options):
    ok = tried = whole = 0
    for p, g in groups.items():
        for Fs in cases:
            K = junction(g, Fs)
            rhs, _ = formula216(p, Fs, tors[p], **options)
            dev = [216 * k - r for k, r in zip(K, rhs)]
            good = sum(dev[M] == dev[0] for M in range(1, p))
            tried += p - 1
            ok += good
            whole += (good == p - 1)
    return f"{ok} of {tried} values of M, {whole} of {len(groups) * len(cases)} cases whole"


WALL1 = [(1, 1, 1), (2, 2, 1), (3, 3, 1), (4, 2, 1), (5, 5, 1)]
WALL2 = [(2, 2, 2), (3, 2, 2), (3, 3, 2), (3, 3, 3), (4, 3, 2), (5, 5, 2), (4, 4, 4), (5, 4, 3)]


def part2(groups, tors, controls):
    print("2. A wall of one face, two cubes that share a face among them")
    print(f"   discs {WALL1}")
    print(f"   the mesh terms alone: {test(groups, tors, WALL1, walls=False, centre='none')}")
    print("3. A wall of two or more faces")
    print(f"   discs {WALL2}")
    print(f"   mesh, wall and centre terms:                   {test(groups, tors, WALL2)}")
    if not controls:
        return
    print(f"   control, without the centre terms:             {test(groups, tors, WALL2, centre='none')}")
    print(f"   control, without the wall term:                {test(groups, tors, WALL2, walls=False)}")
    print(f"   control, mesh terms alone:                     {test(groups, tors, WALL2, walls=False, centre='none')}")
    for p in groups:
        one = {p: groups[p]}
        roots = [e for e in range(1, p) if pow(e, 3, p) == 1]
        print(f"   p = {p} alone, cube roots of 1 in Z/p: {roots}")
        print(f"      the centre term at every root:             {test(one, tors, WALL2)}")
        print(f"      the centre term at e = 1 only:             {test(one, tors, WALL2, centre='one')}")
        if len(roots) == 3:
            need = [Fs for Fs in WALL2 if not test(one, tors, [Fs], centre='one').endswith("1 of 1 cases whole")]
            print(f"      cases that need all three roots:           {need}")
    spread = lambda v: max(v) - min(v)
    for p in groups:
        Fs = (3, 3, 2)
        K = junction(groups[p], Fs)
        _, parts = formula216(p, Fs, tors[p])
        print(f"   p = {p}, discs {Fs}, spread over M: count {spread(K):.3e}, mesh {spread(parts['mesh']) / 216:.3e}, "
              f"wall {spread(parts['wall']) / 216:.3e}, centre "
              + ", ".join(f"e = {e}: {spread(parts['centre'][e]) / 216:.3e}" for e in sorted(parts["centre"])))


def part4():
    print("4. Why the two equations differ: the forms a and b with the third eigenvalue 1/n held fixed")
    print("   elements with eigenvalues x, y, 1/n and x y = n: the two forms together, counted by value")
    for two in (False, True):
        even = odd = 0
        note = ""
        for p in (5, 7, 11, 13):
            inv = lambda x: pow(x, p - 2, p)
            F2 = Field(p, 2)
            for n in range(1, p):
                hist = [0] * p
                for x in range(1, p):                                   # form a: x and y = n/x in Z/p
                    y = n * inv(x) % p
                    e1, e2 = x + y + inv(n), inv(x) + inv(y) + n
                    hist[(e1 + (e2 if two else 0)) % p] += 1
                for z in ((u, v) for u in range(p) for v in range(p) if u or v):   # form b: norm n
                    tr, nm = F2.trace_norm(z)
                    if nm != n:
                        continue
                    tri = F2.trace_norm(F2.power(z, p * p - 2))[0]
                    hist[(tr + inv(n) + ((tri + n) if two else 0)) % p] += 1
                if all(h == 2 for h in hist):
                    even += 1
                else:
                    odd += 1
                    assert n == p - 1 and hist[(-2) % p] == 2 * p and sum(hist) == 2 * p
                    note = "; the exception is the third eigenvalue -1, where all 2p elements have the value -2"
        name = "tr U + tr U^-1" if two else "tr U alone    "
        print(f"   {name}: every value is taken twice at {even} of {even + odd} values of n (p = 5 to 13){note}")
    ok = tried = 0
    for p in (5, 7, 11, 13):
        inv = lambda x: pow(x, p - 2, p)
        for x in range(1, p):
            for y in range(1, p):
                z = inv(x * y)
                tried += 1
                ok += ((x + y + z + inv(x) + inv(y) + inv(z) + 2 - (1 + x) * (1 + y) * (1 + z)) % p == 0)
    print(f"   tr U + tr U^-1 + 2 = (1 + X)(1 + Y)(1 + Z) at {ok} of {tried} points")


if __name__ == "__main__":
    FMAX = 5
    elements, invariants, triples = sl3_kernels()
    products, direct2 = kernels()
    for two in (False, True):
        print("=" * 20, "the equation with", "tr U + tr U^-1" if two else "tr U alone", "=" * 20)
        groups = {p: build(p, FMAX, elements, invariants, products, two) for p in (5, 7)}
        tors = {p: tori(p, FMAX, two) for p in groups}
        part0(elements, invariants, triples, products, direct2, groups, two)
        part1(groups, tors, FMAX, by_type=not two)
        part2(groups, tors, controls=not two)
    part4()
