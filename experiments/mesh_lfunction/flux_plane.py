"""A photon value q on one plane of the 4D mesh: the first test of an interaction.

Where the equation comes from. The four steps of the mesh are X1 .. X4. A constant photon field on the plane of
steps 1 and 2 makes those two steps fail to commute: X1 X2 = q X2 X1. With q a primitive N-th root of 1 the two
steps act on N values, as the N by N arrays

    X1 -> x S,   X2 -> y C,      S the cyclic shift,  C = diag(1, q, .., q^(N-1)),

and the equation of the mesh, u1 + u2 + u3 + u4 = M with u = X + 1/X, becomes

    det(M - u3 - u4 - x S - 1/(x S) - y C - 1/(y C)) = 0.

The determinant depends on x and y through x^N and y^N alone:

    det(E - ..) = P_N(E) - s (w1 + w2),     w = Y + 1/Y,  Y1 = x^N,  Y2 = y^N,  s = +1 or -1,

so the equation counted is  P_N(M - u3 - u4) = s (w1 + w2)  in the four variables Y1, Y2, X3, X4.

Checks. N = 1 gives P_1 = E and the plain mesh. N = 2 gives P_2 = E^2 - 4: the uniform wave x = y = 1 has the two
values +-sqrt(u1^2 + u2^2) = +-2 sqrt 2, and P_2(2 sqrt 2) = 4 = w1 + w2.

Special values. The equation is singular where Y1, Y2, X3, X4 are +-1: M = E* + t* with P_N(E*) in {4, 0, -4}
and t* in {4, 0, -4}.

What is measured: the number field of the special values, and the L-function at each special value from the count
modulo primes, for N = 1 (the check), 2 and 3.

Run:  python3 flux_plane.py           (about 2 minutes; needs the LMFDB mirror)
"""
import json
import os
import sys
from math import isqrt

import cypari
import numpy as np
from sympy import primerange

import cell_generator as cg

HERE = os.path.dirname(os.path.abspath(__file__))
pari = cypari.pari
pari.allocatemem(2 ** 27, 2 ** 30, silent=True)
TOP = 400                                                   # primes up to here for the special values with a root


def chambers_raw(N):
    """P_N as a PARI polynomial in E whose coefficients are polynomials in t, a primitive 2N-th root of 1; and s"""
    code = f"""
    (N) -> my(z = Mod(t, polcyclo(2*N, t)), q = z^2, H(x, y) = matrix(N, N, i, j,
              (i == j) * (y * q^(i-1) + 1 / (y * q^(i-1))) + (j == i % N + 1) * x + (i == j % N + 1) / x));
           my(A = lift(charpoly(H(1, 1), E)), B = lift(charpoly(H(z, 1), E)));
           [B, (B - A) / 4]
    """
    return pari(code)(N)


def chambers(N):
    """P_N as a list of whole numbers (highest power first) and the sign s; for N = 1, 2, 3, 4, 6"""
    B, s = chambers_raw(N)
    return [int(pari.simplify(c)) for c in pari.Vec(B)], int(pari.simplify(s))


def value(P, E, p=None):
    v = 0
    for c in P:
        v = v * E + c
        if p:
            v %= p
    return v


def special_fields(N):
    """the special values E* of the plane with q: each irreducible factor over the rationals of the norm of
    P_N(E) - c, c in {4, 0, -4}; and the degree of the field of the coefficients of P_N"""
    code = """
    (N) -> my(F = polcyclo(2*N, 't), z = Mod('t, F), q = z^2, H(a, b) = matrix(N, N, i, j,
              (i == j) * (b * q^(i-1) + 1 / (b * q^(i-1))) + (j == i % N + 1) * a + (i == j % N + 1) / a));
           my(B = charpoly(H(z, 1), 'x), deg = 1, out = List());
           for(i = 0, N, deg = max(deg, poldegree(minpoly(polcoef(B, i)))));
           foreach([4, 0, -4], c, my(g = 1);
               for(k = 1, 2*N, if(gcd(k, 2*N) == 1, g *= subst(lift(B - c), 't, z^k)));
               listput(out, factor(simplify(lift(g)))[,1]~));
           [deg, Vec(out)]
    """
    deg, facs = pari(code)(N)
    out = []
    for c, fac in zip((4, 0, -4), facs):
        for f in fac:
            d = int(pari.poldegree(f))
            row = dict(c=c, factor=str(f), degree=d)
            if d > 1:
                galois = int(pari("(f) -> #nfgaloisconj(f)")(f)) == d
                row["abelian"] = bool(galois and pari("(f) -> galoisisabelian(galoisinit(f)) != 0")(f))
                row["cyclotomic"] = None
                if row["abelian"]:
                    for m in range(3, 241):
                        if int(pari.eulerphi(m)) % d == 0 and \
                                pari("(f, m) -> #nfisincl(f, polcyclo(m)) > 0")(f, m):
                            row["cyclotomic"] = m
                            break
            out.append(row)
    return int(deg), out


def pair_counts(p):
    """c2[t] = the number of (a, b), neither 0, with a + 1/a + b + 1/b = t modulo p"""
    a = np.arange(1, p)
    inv = np.array([pow(int(x), -1, p) for x in a])
    h = np.bincount((a + inv) % p, minlength=p).astype(np.int64)
    idx = (np.arange(p)[:, None] - np.arange(p)[None, :]) % p
    return (h[None, :] * h[idx]).sum(1)


def count(P, M, p, c2):
    """the number of solutions of P_N(M - u3 - u4) = +-(w1 + w2) modulo p (c2 is even, so the sign drops out)"""
    t = np.arange(p)
    E = (M - t) % p
    v = np.zeros(p, dtype=np.int64)
    for c in P:
        v = (v * E + c) % p
    return int((c2 * c2[v]).sum())


def whole_special(N):
    P, s = chambers(N)
    vals = set()
    for c in (4, 0, -4):
        for E in range(-40, 41):
            if value(P, E) == c:
                vals |= {E + 4, E, E - 4}
    return P, sorted(vals)


def root_special(N):
    """special values E* + t* with E* a root of a quadratic factor: (a, b, d) for a + b sqrt(d), with t* added"""
    P, s = chambers(N)
    out = set()
    for c in (4, 0, -4):
        fac = pari.factor(pari("Pol")(P) - c)
        for i in range(int(pari.matsize(fac)[0])):
            f = fac[i, 0]
            if int(pari.poldegree(f)) == 2:
                b1, c0 = int(pari.polcoef(f, 1)), int(pari.polcoef(f, 0))        # E^2 + b1 E + c0
                disc = b1 * b1 - 4 * c0
                d = int(pari.core(disc))
                k = isqrt(disc // d)
                for t in (4, 0, -4):
                    out.add((-b1 + 2 * t, k, 2, d))                 # (num + k sqrt d) / 2
                    out.add((-b1 + 2 * t, -k, 2, d))
    return P, sorted(out)


def wide_tables():
    """forms of weight 4 and trivial character, of dimension 1 to 4, with their traces at the primes up to TOP"""
    sys.path.insert(0, cg.ROOT)
    import psycopg2
    from route.identify import MIRROR
    primes = [int(p) for p in primerange(11, TOP)]
    path = os.path.join(cg.ROOT, "data", "lmfdb", "weight4_traces_dim4.npz")
    if os.path.exists(path):
        z = np.load(path, allow_pickle=False)
        if list(z["primes"]) == primes:
            return primes, {d: (list(z[f"label{d}"]), z[f"level{d}"], z[f"a{d}"]) for d in (1, 2, 3, 4)}
    cur = psycopg2.connect(**MIRROR).cursor()
    cols = ", ".join(f"traces[{p}]" for p in primes)
    out, save = {}, {"primes": np.array(primes)}
    for dim, top in ((1, 10 ** 6), (2, 6000), (3, 3000), (4, 3000)):
        cur.execute(f"select label, level, {cols} from mf_newforms where weight = 4 and dim = %s and char_order = 1"
                    " and level <= %s order by level, label", (dim, top))
        rows = cur.fetchall()
        out[dim] = ([r[0] for r in rows], np.array([int(r[1]) for r in rows]),
                    np.array([[int(x) for x in r[2:]] for r in rows], dtype=np.int64))
        save[f"label{dim}"], save[f"level{dim}"], save[f"a{dim}"] = np.array(out[dim][0]), out[dim][1], out[dim][2]
    np.savez_compressed(path, **save)
    return primes, out


def find(table, primes, use, r, scale=1, discs=(1, -4, -3, 8, -8, 12, 5, -24, 24, -15, 60, -20, 40, -40)):
    """forms with r_p = c + e (d/p) a_p modulo p at every prime of `use` (indices into primes) prime to the level"""
    labels, level, a = table
    P = np.array(primes)[use]
    A, R = a[:, use], np.array(r)
    good = level[:, None] % P[None, :] != 0
    hits = []
    for d in discs:
        sg0 = np.array([cg.kronecker(d, int(p)) for p in P])
        for e0 in (1, -1):
            sg = e0 * sg0
            D = (R[None, :] - sg[None, :] * A) % P[None, :]
            D = np.where(D > P[None, :] // 2, D - P[None, :], D)
            # the constant c is the same at every prime: read it at the largest good prime
            last = D.shape[1] - 1 - np.argmax(good[:, ::-1], axis=1)
            c = D[np.arange(len(labels)), last]
            ok = (np.abs(c) <= 80 * scale) & (good.sum(1) >= 12) & (((D - c[:, None]) % P[None, :] == 0) | ~good).all(1)
            for i in np.nonzero(ok)[0]:
                hits.append((labels[i], int(level[i]), int(c[i]), e0, d, int(good[i].sum())))
    return hits


def main():
    result = dict(fields={}, whole={}, roots={})
    print("the special values E* of the plane with q a primitive N-th root of 1")
    for N in range(1, 13):
        cdeg, rows = special_fields(N)
        result["fields"][N] = dict(coefficient_field_degree=cdeg, factors=rows)
        print(f"N = {N}: the coefficients of P_N lie in a field of degree {cdeg}")
        for r in rows:
            if r["degree"] > 1:
                kind = (f"inside the {r['cyclotomic']}-th roots of 1" if r.get("cyclotomic") else
                        "commuting group" if r["abelian"] else "group does not commute")
                print(f"     P = {r['c']:2d}: degree {r['degree']:2d}, {kind}   {r['factor'][:60]}")
    T = cg.tables()
    find4 = cg.matcher(T[4])
    primes, W = wide_tables()
    c2 = {p: pair_counts(p) for p in primes}
    print("\nwhole-number special values: the card from the count at the primes 11 .. 151")
    for N in (1, 2, 3, 4):
        P, vals = whole_special(N)
        for M in vals:
            if M < 0:
                continue                                    # the equation at -M has the same count up to sign
            r = np.array([count(P, M, p, c2[p]) % p for p in cg.PRIMES])
            hits = find4(r)
            best = min(hits, key=lambda h: (h[1], h[0])) if hits else None
            flat = len(set(int(x) for x in r[8:])) <= 2
            wide = [count(P, M, p, c2[p]) % p for p in primes]
            more = {dim: find(W[dim], primes, list(range(len(primes))), wide, scale=dim) for dim in (2, 3, 4)}
            orbit = next((f"{h[0][0]} (dimension {dim})" for dim, h in more.items() if h), None)
            result["whole"][f"{N},{M}"] = dict(card=best and best[0], character=best and best[4],
                                               constant=best and best[2], flat=flat, orbit=orbit)
            print(f"   N = {N}  M = {M:3d}   " + (f"{best[0]}  character {best[4]}  c = {best[2]}" if best else
                                                  "flat" if flat else f"no form with whole-number coefficients; "
                                                  f"form with coefficients in a field of degree 2 to 4: {orbit or 'none'}"))
    print(f"\nspecial values with a square root: the count at the primes up to {TOP} where the root exists")
    for N in (2, 3, 4):
        P, vals = root_special(N)
        seen = set()
        for num, k, den, d in vals:
            if (abs(num), abs(k), d) in seen or num < 0:
                continue
            seen.add((abs(num), abs(k), d))
            use, r1, r2 = [], [], []
            for j, p in enumerate(primes):
                if cg.kronecker(d, p) != 1:
                    continue
                root = int(pari(f"lift(sqrt(Mod({d}, {p})))"))
                inv = pow(den, -1, p)
                m1, m2 = (num + k * root) * inv % p, (num - k * root) * inv % p
                use.append(j)
                r1.append(count(P, m1, p, c2[p]) % p)
                r2.append(count(P, m2, p, c2[p]) % p)
            name = f"({num} + {k} sqrt {d})/{den}"
            one = find(W[1], primes, use, r1) + find(W[1], primes, use, r2)
            two = find(W[2], primes, use, [(x + y) for x, y in zip(r1, r2)], scale=2)
            same = sum(1 for x, y in zip(r1, r2) if x == y)
            result["roots"][f"{N},{name}"] = dict(primes=len(use), equal=same, rational=one[:4], pair=two[:4])
            print(f"   N = {N}  M = {name:22s} {len(use)} primes; the two roots give the same count at {same}; "
                  f"rational form: {one[0][0] if one else 'none'}; form with coefficients in a quadratic field: "
                  f"{two[0][0] if two else 'none'}")
    json.dump(result, open(os.path.join(HERE, "flux_plane.json"), "w"), indent=1)


if __name__ == "__main__" and "orders" not in sys.argv:
    main()


# ---------------------------------------------------------------- the order of the equation of the return sum

def plane_walks(N, K, p):
    """h_0 .. h_K modulo p: closed walks of k steps in the plane, each weighted by q^(area), as the N numbers
    c_e with weight sum_e c_e q^e.  A step up at column x multiplies by q^x, a step down by q^(-x)."""
    R = K // 2
    A = np.zeros((N, 2 * R + 1, 2 * R + 1), dtype=np.int64)
    A[0, R, R] = 1
    cols = [np.nonzero((np.arange(2 * R + 1) - R) % N == r)[0] for r in range(N)]
    out = np.zeros((K + 1, N), dtype=np.int64)
    out[0, 0] = 1
    for k in range(1, K + 1):
        B = np.zeros_like(A)
        B[:, 1:, :] += A[:, :-1, :]
        B[:, :-1, :] += A[:, 1:, :]
        for r in range(N):
            c = cols[r]
            B[:, c, 1:] += np.roll(A[:, c, :-1], r, axis=0)
            B[:, c, :-1] += np.roll(A[:, c, 1:], -r, axis=0)
        A = B % p
        out[k] = A[:, R, R]
    return out


def mesh_walks(N, K):
    """b_m: closed walks of 2m steps on the 4D mesh with q on one plane (N = 1, 2, 3, 4 or 6: whole numbers)"""
    from math import comb
    import rcsr_scan as sc
    need = int(K * 3 / 30.99) + 2
    moduli = sc.MODULI[:need]
    res = [plane_walks(N, K, p) for p in moduli]
    real = {1: [1], 2: [1, -1], 3: [1, -1, 0], 4: [1, 0, -1, 0], 6: [1, 1, 0, -1, -1, 0]}[N]
    # sum_e c_e q^e with c_e = c_(-e): for N = 3 it is c_0 - c_1, for N = 4 c_0 - c_2, for N = 6 c_0 + c_1 - c_3 - c_4 ..
    weights = {1: [1], 2: [1, -1], 3: [1, -1, 0], 4: [1, 0, -1, 0], 6: [1, 1, 0, -1, -1, 0]}[N]
    if N == 3:
        weights = [1, -1, 0]                                 # q + q^2 = -1 and c_1 = c_2: c_0 - c_1
    if N == 6:
        weights = [1, 1, -1, -1, 0, 0]                       # q + q^5 = 1, q^2 + q^4 = -1, q^3 = -1
        weights = [1, 1, 0, -1, 0, 0]
    h = []
    for k in range(K + 1):
        x, m = 0, 1
        for p, r in zip(moduli, res):
            if N == 3:
                v = int(r[k][0]) - int(r[k][1])
            elif N == 4:
                v = int(r[k][0]) - int(r[k][2])
            elif N == 6:
                v = int(r[k][0]) + int(r[k][1]) - int(r[k][2]) - int(r[k][3])
            else:
                v = sum(w * int(c) for w, c in zip(weights, r[k]))
            x += m * ((v - x) * pow(m, -1, p) % p)
            m *= p
        if x > m // 2:
            x -= m
        h.append(x)
    assert not any(h[1::2])
    square = [comb(2 * j, j) ** 2 for j in range(K // 2 + 1)]
    return h, [sum(comb(2 * m, 2 * j) * h[2 * j] * square[m - j] for j in range(m + 1)) for m in range(K // 2 + 1)]


def plane_series(N, K):
    """h_0 .. h_K from the equation itself: sum_k h_k / E^(k+1) = (P_N'(E) / N) G_1(P_N(E)), where
    G_1(t) = sum_m binomial(2m, m)^2 / t^(2m+1) is the return sum of the plane without q"""
    P, s = chambers(N)
    code = """
    (P, N, K) -> my(z = 'z + O('z^(K + 3)), E = 1/z, p = subst(Pol(P), 'x, E), d = subst(deriv(Pol(P)), 'x, E),
                    u = 1/p, u2 = u^2, t = u, g = 0);
                 for(m = 0, K \\ (2*N) + 1, g += binomial(2*m, m)^2 * t; t *= u2);
                 g = g * d / N; vector(K + 1, k, polcoef(g, k, 'z))
    """
    return [int(c) for c in pari(code)(P, N, K)]


def modular_shape(b, top_cols=330, extra=40):
    """the smallest recurrence of b modulo a prime: (shifts, order), with `extra` rows beyond the unknowns"""
    import rcsr_scan as sc
    T = len(b)
    shapes = sorted(((r + 1) * (d + 1), d, r) for r in range(1, 60) for d in range(2, 40))
    for cols, d, r in shapes:
        if cols > top_cols or cols + extra > T - r:
            break
        if sc.rank_mod(b, r, d, list(range(r, r + cols + extra))) >= 1:
            return r, d
    return None


def orders(K=800):
    from math import comb
    print("\nthe recurrence of the walk numbers of the 4D mesh with q on one plane (modulo a prime)")
    out = {}
    square = [comb(2 * j, j) ** 2 for j in range(K // 2 + 1)]
    for N in (1, 2, 3, 4, 6):
        h = plane_series(N, K)
        assert h[:9:2] == mesh_walks(N, 8)[0][:9:2]          # the series against the walks counted step by step
        b = [sum(comb(2 * m, 2 * j) * h[2 * j] * square[m - j] for j in range(m + 1)) for m in range(K // 2 + 1)]
        plane = modular_shape(h[::2])
        mesh = modular_shape(b)
        out[N] = dict(plane_walks=[str(x) for x in h[:9:2]], mesh_walks=[str(x) for x in b[:5]],
                      plane=plane, mesh=mesh)
        print(f"   N = {N}: plane walks {h[:9:2]}, mesh walks {b[:4]}; plane (shifts, order) = {plane}; "
              f"mesh (shifts, order) = {mesh}", flush=True)
    path = os.path.join(HERE, "flux_plane.json")
    result = json.load(open(path))
    result["orders"] = out
    json.dump(result, open(path, "w"), indent=1)
    return out


if __name__ == "__main__" and "orders" in sys.argv:
    orders()
