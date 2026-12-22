"""The count by action on a cell where every edge lies in three faces: two sites joined by k edges, a rotor of SU(2) on each.

The cell. Two sites, k edges from the first to the second with rotors g_1 .. g_k of SU(2), and a face for every pair of
edges, with flux F_ij = g_i g_j^-1. Each edge lies in k - 1 faces: one face for k = 2, a closed surface for k = 3, and
for k = 4 three faces round every edge. The action is the sum of 2<F> over the faces,

    s = sum over i < j of 2<g_i g_j^-1> = |g_1 + ... + g_k|^2 - k,        m = s + k = the norm of the sum of the rotors.

Source: 2<g h^-1> is twice the inner product of g and h as vectors of four parts, and |sum|^2 = k + 2 sum of the inner
products. Limit: k = 2 is one face, s = 2<F>, m = s + 2.

What is measured.
 1. N_k(m), the number of fields with norm m, modulo p and exactly: the sum over one edge depends only on the norm of
    what the edge touches, so the fields are followed through the p + 1 classes of the sum (zero, norm zero, norm 1 .. p - 1).
    Checks: every field at p = 3, and the formula with Kloosterman sums K(u) = sum of e((t + u/t)/p),
        N_k(m) = p^-4 [ |G|^(k+1) + p^(k+1) ( (-1)^(k+1) (p^2 - 1)(p + 1) + (p^3 - p) sum over u of K(u)^k K(mu) ) ].
 2. The crystal inside. With A_k(m) the number of step factors x_1 .. x_(k-1) modulo p with
        (1 + x_1 + ... + x_(k-1)) (1 + 1/x_1 + ... + 1/x_(k-1)) = m
    (k = 3: the honeycomb net at E^2 = m, the triangular net at energy m - 3; k = 4: the diamond net at E^2 = m, the
    face-centred cubic net at energy m - 4),
        N_k(m) = p^k (p^2 - 1) A_k(m) + a polynomial in p.
 3. The same over the real numbers. rho_k(m), the density of the norm for rotors spread evenly over SU(2), against
    D_k(m), the density of states of the crystal: rho_k = sum over i of P_i(m) (d/dm)^i D_k(m), with P_i found from the
    moments (whole numbers on both sides) and tested on moments that were not used.
 4. The mean of the action at a real coupling beta, weight exp(beta s): from the closed paths of the crystal through the
    P_i, against one integral over a radius with Bessel functions, and against a direct sample of the rotors.

Run:  python3 two_site_edges.py        (about 15 seconds; needs the LMFDB mirror for the labels of part 2)
"""
import itertools
import json
import os
import sys
from fractions import Fraction
from math import comb, factorial

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from route import identify  # noqa: E402

legendre = lambda a, p: 0 if a % p == 0 else (1 if pow(a % p, (p - 1) // 2, p) == 1 else -1)


# ------------------------------------------------------------------------------------- part 1: the count
def classes(p):
    """the rotors modulo p, and T[a][b] = the number of rotors g that carry a sum of class a to class b"""
    r = np.arange(p)
    a, b, c, d = np.meshgrid(r, r, r, r, indexing="ij")
    flat = np.stack([a.ravel(), b.ravel(), c.ravel(), d.ravel()], axis=1)
    nf = (flat * flat).sum(axis=1) % p
    units = flat[nf == 1]
    assert len(units) == p ** 3 - p
    reps = [np.zeros(4, dtype=np.int64), flat[np.where((nf == 0) & (flat.sum(axis=1) > 0))[0][0]]]
    reps += [flat[np.where(nf == m)[0][0]] for m in range(1, p)]
    T = np.zeros((p + 1, p + 1), dtype=object)
    for o, v in enumerate(reps):
        w = (units + v) % p
        zero = int((w.sum(axis=1) == 0).sum())
        h = np.bincount((w * w).sum(axis=1) % p, minlength=p)
        T[o, 0], T[o, 1] = zero, int(h[0]) - zero
        for m in range(1, p):
            T[o, 1 + m] = int(h[m])
    return units, T


def count(p, kmax):
    """N_k(m) for k = 1 .. kmax, m = 0 .. p - 1"""
    _, T = classes(p)
    c = np.zeros(p + 1, dtype=object)
    c[0] = 1
    out = {}
    for k in range(1, kmax + 1):
        c = np.array([sum(c[a] * T[a, b] for a in range(p + 1)) for b in range(p + 1)], dtype=object)
        out[k] = [int(c[0] + c[1])] + [int(c[1 + m]) for m in range(1, p)]
        assert sum(out[k]) == (p ** 3 - p) ** k
    return out


def kloosterman(p):
    t = np.arange(1, p)
    inv = np.array([pow(int(x), -1, p) for x in t])
    return np.array([np.cos(2 * np.pi * ((t + u * inv) % p) / p).sum() for u in range(p)])


def crystal(p, k):
    """A_k(m): the points of (1 + sum x)(1 + sum 1/x) = m with k - 1 step factors modulo p"""
    x = np.arange(1, p)
    inv = np.array([pow(int(v), -1, p) for v in x])
    f, g = np.ones(1, dtype=np.int64), np.ones(1, dtype=np.int64)
    for _ in range(k - 1):
        f = (f[:, None] + x[None, :]).ravel() % p
        g = (g[:, None] + inv[None, :]).ravel() % p
    return np.bincount(f * g % p, minlength=p)


# ------------------------------------------------------------------------------------- part 3: the moments
def moments(k, J, group):
    """the moments of m: sum_j mu_j y^j / (j! (j + e)!) = (sum_n y^n / (n! (n + e)!))^k, e = 1 for SU(2), 0 for the crystal"""
    e = 1 if group else 0
    base = [Fraction(1, factorial(n) * factorial(n + e)) for n in range(J)]
    ser = [Fraction(1)] + [Fraction(0)] * (J - 1)
    for _ in range(k):
        ser = [sum(ser[i] * base[j - i] for i in range(j + 1)) for j in range(J)]
    mu = [ser[j] * factorial(j) * factorial(j + e) for j in range(J)]
    assert all(v.denominator == 1 for v in mu)
    return [int(v) for v in mu]


def relation(k, order, deg, nfit, m2, m4):
    """rho = sum_{i < order} P_i(m) D^(i)(m): the P_i from nfit moments, as lists of fractions"""
    cols = [(i, t) for i in range(order) for t in range(deg + 1)]
    rows = []
    for j in range(nfit):
        row = [(-1) ** i * sp.ff(j + t, i) * m2[j + t - i] if j + t - i >= 0 else 0 for i, t in cols]
        rows.append(row + [m4[j]])
    M = sp.Matrix(rows)
    sol = sp.linsolve((M[:, :-1], M[:, -1]))
    (vec,) = sol
    assert not any(sp.sympify(v).free_symbols for v in vec)
    return {(i, t): sp.Rational(v) for (i, t), v in zip(cols, vec)}


def moments_from_crystal(P, m2, J):
    return [sum(c * (-1) ** i * sp.ff(j + t, i) * m2[j + t - i] for (i, t), c in P.items() if j + t - i >= 0) for j in range(J)]


def main():
    out = {}
    # ---------------- part 1
    print("Part 1. The count N_k(m), k = 1 .. 7")
    N, ok, tot = {}, 0, 0
    for p in sp.primerange(3, 32):
        p = int(p)
        N[p] = count(p, 7)
        K, G = kloosterman(p), p ** 3 - p
        for k in range(1, 8):
            for m in range(1, p):
                Tk = sum(K[u] ** k * K[m * u % p] for u in range(1, p))
                pred = (G ** (k + 1) + p ** (k + 1) * ((-1) ** (k + 1) * (p * p - 1) * (p + 1) + G * Tk)) / p ** 4
                ok += abs(pred - N[p][k][m]) < 1e-7 * max(1, N[p][k][m])
                tot += 1
    print(f"   the formula with Kloosterman sums: {ok} of {tot} values (p = 3 to 31)")
    units, _ = classes(3)
    h = [0, 0, 0]
    for t in itertools.product(range(len(units)), repeat=3):
        v = units[list(t)].sum(axis=0)
        h[int((v * v).sum() % 3)] += 1
    print(f"   every field at p = 3, k = 3: {h} against {N[3][3]}")
    print(f"   one face, k = 2: N = |G| (p^2 + p chi(m (m - 4))) at "
          f"{sum(N[p][2][m] == (p**3 - p) * (p * p + p * legendre(m * (m - 4), p)) for p in N for m in range(1, p))} of {sum(p - 1 for p in N)}")
    out["N"] = {str(p): {str(k): v for k, v in N[p].items()} for p in N}

    # ---------------- part 2
    print("\nPart 2. The crystal inside: N_k(m) = p^k (p^2 - 1) A_k(m) + R_k(p)")
    for k, top in [(2, 31), (3, 31), (4, 31), (5, 17), (6, 7)]:
        good, cases, rest, bad = 0, 0, {}, []
        for p in [q for q in N if 5 <= q <= top]:
            A, G = crystal(p, k), p ** 3 - p
            R = (G ** (k + 1) + p ** (k + 1) * ((-1) ** (k + 1) * (p * p - 1) * (p + 1) + G * (2 * (-1) ** k - (p - 1) ** k))) // p ** 4
            rest[p] = R
            for m in range(1, p):
                cases += 1
                if N[p][k][m] == p ** k * (p * p - 1) * int(A[m]) + R:
                    good += 1
                else:
                    bad.append((p, m))
        print(f"   k = {k}: {good} of {cases} values of m != 0 (p = 5 to {top}); exceptions {bad[:6]}")
    print("   R_k(p) = p^-4 [ |G|^(k+1) + p^(k+1) ( (-1)^(k+1) (p^2 - 1)(p + 1) + (p^3 - p) (2 (-1)^k - (p - 1)^k) ) ]")
    rows = identify._query("SELECT label, level, traces[1:60] FROM mf_newforms WHERE dim = 1 AND char_order = 1 AND weight = 2 AND level <= 100", ())
    labels = {}
    if rows is not None:
        ps = [int(p) for p in sp.primerange(5, 60)]
        H = {p: crystal(p, 3) for p in ps}
        for m in [2, 3, 5, 6, 7, 8, 10]:
            a = {p: p - 5 - int(H[p][m % p]) for p in ps if m % p not in (0, 1, 9 % p)}
            hits = [lab for lab, lev, tr in rows if all(a[p] == int(tr[p - 1]) for p in a if int(lev) % p)]
            labels[m] = hits
        print("   k = 3, the curve at whole m (a_p = p - 5 - A_3(m), primes 5 to 59):", labels)
    out["labels_k3"] = {str(m): v for m, v in labels.items()}

    # ---------------- part 3
    print("\nPart 3. Over the real numbers: rho_k(m) = sum of P_i(m) D_k^(i)(m)")
    J, msym = 150, sp.Symbol("m")
    ops = {}
    for k, order, deg in [(2, 1, 3), (3, 2, 5), (4, 3, 7)]:
        m2, m4 = moments(k, J + 10, False), moments(k, J + 10, True)
        nfit = order * (deg + 1) + 6
        P = relation(k, order, deg, nfit, m2, m4)
        pred = moments_from_crystal(P, m2, J)
        held = sum(1 for j in range(nfit, J) if pred[j] == m4[j])
        ops[k] = (P, m2, m4)
        print(f"   k = {k}: crystal {m2[:6]}, cell {m4[:6]}; fitted on {nfit} moments, then {held} of {J - nfit} further moments exact")
        for i in range(order):
            print(f"        P_{i} =", sp.factor(sum(P[(i, t)] * msym ** t for t in range(deg + 1))))
    out["operators"] = {str(k): {f"{i},{t}": str(c) for (i, t), c in ops[k][0].items()} for k in ops}

    # ---------------- part 4
    print("\nPart 4. The mean of the action of the cell of 4 edges at a real coupling (weight exp(beta s), s = m - 4, 6 faces)")
    mp.mp.dps = 30
    k = 4
    P, m2, m4 = ops[k]
    J2 = 420
    m2 = moments(k, J2 + 10, False)
    walk = moments_from_crystal(P, m2, J2)                                         # the cell's moments from the crystal's paths
    rng = np.random.default_rng(1)
    g = rng.normal(size=(2_000_000, k, 4))
    g /= np.linalg.norm(g, axis=2, keepdims=True)
    msamp = (g.sum(axis=1) ** 2).sum(axis=1)
    table = []
    print("   beta    from the crystal's paths     one integral with Bessel functions     sample of 2,000,000 fields")
    for beta in [0.1, 0.25, 0.5, 1.0, 2.0]:
        b = mp.mpf(beta)
        z0 = mp.fsum(mp.mpf(int(walk[j])) * b ** j / mp.factorial(j) for j in range(J2))
        z1 = mp.fsum(mp.mpf(int(walk[j + 1])) * b ** j / mp.factorial(j) for j in range(J2 - 1))
        from_walks = z1 / z0 - k
        f = lambda r, bb: 2 * r ** 3 * mp.exp(-r * r) * (mp.besseli(1, 2 * mp.sqrt(bb) * r) / (mp.sqrt(bb) * r)) ** k
        Z = lambda bb: mp.quad(lambda r: f(r, bb), [0, 2, 5, 10, 20, 40])
        from_bessel = mp.diff(lambda bb: mp.log(Z(bb)), b) - k
        w = np.exp(beta * (msamp - msamp.max()))
        est = float((w * msamp).sum() / w.sum()) - k
        neff = float(w.sum() ** 2 / (w * w).sum())
        table.append((beta, float(from_walks), float(from_bessel), est, neff))
        print(f"   {beta:<5}  {mp.nstr(from_walks, 16):<26}  {mp.nstr(from_bessel, 16):<36}  {est:.4f}  (effective sample {neff:,.0f})")
    print("   the mean of one face is the sixth part")
    out["means"] = table
    json.dump(out, open(os.path.join(HERE, "two_site_edges.json"), "w"), indent=0)


if __name__ == "__main__":
    main()
