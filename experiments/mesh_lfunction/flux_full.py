"""The half-turn photon value on one plane of the 4D mesh, with the full mesh derivative.

Where the equation comes from. The field is a multivector on the 16 basis k-vectors at each site of the 4D mesh.
The mesh derivative of ga.py with a field on the edges is

    D = sum over the directions i of   wedge_i (T_i - 1) + contract_i (1 - 1/T_i),     T_i = X_i U_i,

and the field equation is D^2 psi = mu psi. The photon value q on the plane of steps 1 and 2 is T_1 T_2 = q T_2 T_1.
For q = -1 the steps are T_1 = X_1 S and T_2 = X_2 C with the shift S and the clock C on the two sites of the
magnetic cell, as in flux_plane.py, and U_3 = U_4 = 1.

The square of the derivative. With w_i w_j = -w_j w_i, c_i c_j = -c_j c_i and w_i c_j + c_j w_i = 1 or 0,

    D^2 = sum_i (T_i + 1/T_i - 2)                                     the hopping of every part
        + w_1 w_2 [T_1, T_2] + c_1 c_2 [1/T_1, 1/T_2]                 the plane term:
        - w_1 c_2 [T_1, 1/T_2] - w_2 c_1 [T_2, 1/T_1]                 it joins a k-vector to its product with e_1 e_2

The plane term is the amount by which the two steps fail to commute. flux_plane.py, flux_pieces.py and
flux_constants.py kept the first line alone.

The result for q = -1, checked here as an identity of 32-by-32 arrays: the plane term K has K^2 = 4 and
anticommutes with the hopping u_1 S + u_2 C of the plane, so with M = mu + 8 and u_i = X_i + 1/X_i

    (M - u_3 - u_4)^2 = u_1^2 + u_2^2 + 4          on all 32 parts           (hopping alone: u_1^2 + u_2^2)

In the variables of flux_plane.py, w_i = X_i^2 + 1/X_i^2:   P(M - u_3 - u_4) = w_1 + w_2,  P(E) = E^2 - 8
(hopping alone: E^2 - 4).

Limit. With no photon value D^2 = u_1 + u_2 + u_3 + u_4 - 8 on each of the 16 parts, the free mesh at M = mu + 8.

What is measured, with the code of the three earlier scripts and P(E) = E^2 - 8: the special values and their
field, the form at the whole-number special values, the numbers per prime, and the constants of the return sum.

Run:  python3 flux_full.py            (about 40 minutes)
      python3 flux_full.py algebra    (the two identities alone, 2 minutes)
"""
import json
import os
import sys
import time
from math import comb

import cypari
import mpmath as mp
import numpy as np
import sympy as sp

import cell_generator as cg
import flux_pieces as fq
import flux_plane as fp
import ga
import rcsr_scan as sc

HERE = os.path.dirname(os.path.abspath(__file__))
pari = cypari.pari
P_FULL = [1, 0, -8]
fq.POLY["full"] = P_FULL


def algebra():
    x = sp.symbols("x1:5")
    u = [t + 1 / t for t in x]
    S = sp.Matrix([[0, 1], [1, 0]])
    C = sp.Matrix([[1, 0], [0, -1]])
    D0 = ga.nabla(4, list(x))
    free = sp.simplify(D0 * D0 - (sum(u) - 8) * sp.eye(16)) == sp.zeros(16)
    D = ga.nabla(4, list(x), turns=[S, C, sp.eye(2), sp.eye(2)])
    Om = D * D + (8 - u[2] - u[3]) * sp.eye(32)
    full = ((Om * Om).applyfunc(sp.simplify) - (u[0] ** 2 + u[1] ** 2 + 4) * sp.eye(32)).applyfunc(sp.simplify) == sp.zeros(32)
    H = sp.kronecker_product(sp.eye(16), u[0] * S + u[1] * C)
    K = (Om - H).applyfunc(sp.simplify)
    kk = (K * K).applyfunc(sp.simplify) == 4 * sp.eye(32)
    anti = (K * H + H * K).applyfunc(sp.simplify) == sp.zeros(32)
    print(f"no field: D^2 = u1 + u2 + u3 + u4 - 8 on the 16 parts: {free}")
    print(f"q = -1: (D^2 + 8 - u3 - u4)^2 = u1^2 + u2^2 + 4 on the 32 parts: {full}")
    print(f"the plane term: K^2 = 4: {kk}; K anticommutes with the hopping of the plane: {anti}")
    return dict(free=bool(free), full=bool(full), K2=bool(kk), anticommute=bool(anti))


def plane_series(K):
    """h_0 .. h_K: sum_k h_k / E^(k+1) = (P'(E) / 2) G_1(P(E)) with P = E^2 - 8 (see flux_plane.plane_series)"""
    code = """
    (P, N, K) -> my(z = 'z + O('z^(K + 3)), E = 1/z, p = subst(Pol(P), 'x, E), d = subst(deriv(Pol(P)), 'x, E),
                    u = 1/p, u2 = u^2, t = u, g = 0);
                 for(m = 0, K \\ (2*N) + 1, g += binomial(2*m, m)^2 * t; t *= u2);
                 g = g * d / N; vector(K + 1, k, polcoef(g, k, 'z))
    """
    return [int(c) for c in pari(code)(P_FULL, 2, K)]


def mesh_series(K=800):
    h = plane_series(K)
    square = [comb(2 * j, j) ** 2 for j in range(K // 2 + 1)]
    return [sum(comb(2 * m, 2 * j) * h[2 * j] * square[m - j] for j in range(m + 1)) for m in range(K // 2 + 1)]


def lookup():
    """the form at the whole-number special values, from the count at the primes 11 to 151 and wider tables"""
    T = cg.tables()
    find4 = cg.matcher(T[4])
    primes, W = fp.wide_tables()
    c2 = {p: fp.pair_counts(p) for p in set(primes) | set(cg.PRIMES)}
    out = {}
    for M in (6, 2, 0, 4, 8):
        r = np.array([fp.count(P_FULL, M, p, c2[p]) % p for p in cg.PRIMES])
        hits = find4(r)
        wide = [fp.count(P_FULL, M, p, c2[p]) % p for p in primes]
        more = {dim: fp.find(W[dim], primes, list(range(len(primes))), wide, scale=dim) for dim in (1, 2, 3, 4)}
        orbit = next((f"{h[0][0]} (dimension {dim})" for dim, h in more.items() if h), None)
        best = min(hits, key=lambda h: (h[1], h[0])) if hits else None
        out[M] = dict(card=best and best[0], orbit=orbit)
        kind = "special" if M in (6, 2) else "not special"
        print(f"   M = {M} ({kind}): " + (f"{best[0]}, character {best[4]}, c = {best[2]}" if best else
                                           f"no form with whole-number coefficients; wider tables: {orbit or 'none'}"), flush=True)
    return out


def pieces():
    cache = {}
    result = {}
    cases = [(2, 8, "M = 2"), (6, 10, "M = 6"), ((0, 1, 8, 0), 10, "M = 2 sqrt 2"), ((4, 1, 8, 0), 10, "M = 4 + 2 sqrt 2"),
             ((0, 1, 12, 0), 10, "M = 2 sqrt 3"), ((4, 1, 12, 0), 10, "the top: M = 4 + 2 sqrt 3"),
             ((4, 1, 12, 1), 10, "M = 4 - 2 sqrt 3"), (1, 12, "M = 1, not special")]
    for M, rank, name in cases:
        top = 31 if rank <= 8 else 23 if rank == 10 else 13
        print(f"{name}: {rank} numbers per prime expected", flush=True)
        rows = {}
        for p in [q for q in (11, 13, 17, 19, 23, 29, 31) if q <= top]:
            if isinstance(M, tuple) and cg.kronecker(M[2], p) != 1:
                continue
            T = fq.traces("full", M, p, rank // 2, cache)
            try:
                full, sign = fq.polynomial(T, p, rank)
            except AssertionError:                          # the power sums do not give whole numbers: a bad prime
                full, sign = None, 0
            if full is None:
                print(f"   p = {p}: T = {T[:3]}: no polynomial of {rank} numbers with roots of the right size")
                rows[p] = dict(T=T, polynomial=None)
                continue
            fs = fq.pieces(full)
            rows[p] = dict(T=T, polynomial=full, sign=sign, factors=fs)
            print(f"   p = {p}: T_p = {T[0]}; factors of degree {[len(f) - 1 for f in fs]}: "
                  + "  ".join("(" + ", ".join(str(x) for x in f) + ")" for f in fs if len(f) <= 3), flush=True)
            for k in [k for k in cache if k[1] >= 5]:
                del cache[k]
        result[name] = rows
    return result


def constants():
    mp.mp.dps = sc.DPS
    b = mesh_series(1600)
    t = time.time()
    rec = sc.find_recurrence(b, top=26)
    if not rec:
        print("   no recurrence within the shapes tried")
        return {}
    print(f"   recurrence with {len(rec) - 1} shifts and order {len(rec[0]) - 1}, checked on {len(b)} walk numbers "
          f"({time.time() - t:.0f} s)", flush=True)
    q = sc.operator(rec)
    sing, true = sc.special_points(q)
    print("   special values of the equation in M^2:", ", ".join(mp.nstr(s.real, 12) for s, f in true), flush=True)
    r2, r3 = mp.sqrt(2), mp.sqrt(3)
    targets = [("4 + 2 sqrt 3", (4 + 2 * r3) ** 2), ("4 + 2 sqrt 2", (4 + 2 * r2) ** 2), ("6", mp.mpf(36)),
               ("2 sqrt 3", mp.mpf(12)), ("2 sqrt 2", mp.mpf(8)), ("2", mp.mpf(4)), ("4 - 2 sqrt 2", (4 - 2 * r2) ** 2),
               ("4 - 2 sqrt 3", (4 - 2 * r3) ** 2), ("0", mp.mpf(0))]
    info = dict(rec=rec, b=b, vertices=1, even=True, whole=[w for _, w in targets])
    cs = sc.constants(info)
    out = {"walks": [str(x) for x in b[:8]], "recurrence": dict(shifts=len(rec) - 1, order=len(rec[0]) - 1)}
    for name, w in targets:
        if w not in cs:
            print(f"   M = {name}: not reached")
            continue
        c = cs[w]
        out[name] = dict(digits=int(c["digits"]), **{k: [mp.nstr(c[k].real, 40), mp.nstr(c[k].imag, 40)] for k in ("c2", "c1", "c0")})
        parts = [(k + " " + part, getattr(c[k], part)) for k in ("c2", "c1", "c0") for part in ("real", "imag")
                 if abs(getattr(c[k], part)) > mp.mpf(10) ** -20]
        print(f"   M = {name:14s} {c['digits']} digits   " + "   ".join(f"{k} = {mp.nstr(x, 20)}" for k, x in parts), flush=True)
    return out


def main():
    result = {}
    print("1. the two identities"); result["algebra"] = algebra()
    print("2. the walk numbers of the mesh:", mesh_series(16))
    print("3. the form at whole-number values of M"); result["lookup"] = lookup()
    json.dump(result, open(os.path.join(HERE, "flux_full.json"), "w"), indent=1)
    print("4. the numbers per prime"); result["pieces"] = pieces()
    json.dump(result, open(os.path.join(HERE, "flux_full.json"), "w"), indent=1)
    print("5. the constants of the return sum"); result["constants"] = constants()
    json.dump(result, open(os.path.join(HERE, "flux_full.json"), "w"), indent=1)


if __name__ == "__main__":
    algebra() if sys.argv[1:] == ["algebra"] else main()
