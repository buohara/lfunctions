"""The return sums of the crystal nets of the RCSR at their special values, each tested for a formula.

    python3 rcsr_scan.py                 the checks, then the nets of BATCH (about 15 minutes)
    python3 rcsr_scan.py qtz srs         the named nets alone

The prediction, stated before the run (20 December 2026): every constant of a net of three dimensions has a
formula, a fraction times a square root times L(1)/pi of a form of weight 3, because the zeros that create new
constants occur only in four variables. A net is a pass when each of its whole-number special values has a card
and each part of the constant there has that form.

Where each equation comes from.

  The net. `rcsr_nets.py`: n vertices in the primitive cell, the n by n array H(X) of the hops with amplitude +1,
  checked against the numbers of neighbours of the RCSR.

  The return sum. G(M) is the average over the waves and over the n vertices of the diagonal of 1/(M - H(X)):

      G(M) = (1/n) sum over k of a_k / M^(k+1),     a_k = the closed walks of k steps from the n vertices.

  The a_k are counted exactly: the walks of j steps from a vertex are spread over the net (modulo 31-bit primes,
  with the Chinese remainder theorem), and the closed walks of 2j steps are the sum of their squares. Where every
  closed walk is even, the variable is w = M^2 and F(w) = sum of a_(2m) / w^(m+1), so that G = M F(M^2) / n.

  The differential equation. A recurrence sum_k P_k(m) b_(m-k) = 0 is fitted to the first walk numbers and tested
  on the rest. With theta = w d/dw it gives sum_k w^(r-k) P_k(k - 1 - theta) F = 0. The special values are the
  singular points of this equation where the solutions are not all power series (the exponents are computed).

  The constant. F is continued from the series at large w along a path above the real axis to each special
  value, where F = c1 log(t) + c0 + powers of sqrt(t). The constant reported is y0 = M G for M not 0 (the number
  of `low_dimension_scan.py`, the average of 1/(1 - H/M)) and G itself at M = 0.

  The card. The solutions of the characteristic equation of H(X) at the special value are counted modulo each
  prime from 11 to 151, and the counts are matched against the forms of weight 3 of the LMFDB with every
  character up to 120, as in `low_dimension_scan.py`.

Checks: the simple cubic net at M = 6 gives 3 sqrt(6) L(24.3.h.a, 1)/pi, the constant of Watson, and the diamond
net at M = 4 gives 8 sqrt(3) L(12.3.c.a, 1)/pi, both as in `low_dimension_scan.py`, through every stage above.
"""
import json
import os
import sys
import time
from fractions import Fraction
from math import comb, gcd
from multiprocessing import Pool

import cypari
import mpmath as mp
import numpy as np
from numba import njit

import low_dimension_scan as ld
import rcsr_nets as rn
import return_sum_scan as rs

HERE = os.path.dirname(os.path.abspath(__file__))
cypari.pari.allocatemem(2 ** 26, 2 ** 31, silent=True)     # the kernel of a large exact array needs the room
DPS = rs.DPS
HALVINGS = 44
KNOWN = ["pcu", "bcu", "fcu", "dia", "hex"]                # counted before this scan: the check of the pipeline
BATCH = ["ilc", "bct", "ile", "ild", "bcu-x",              # one vertex in the cell
         "cds", "bnn", "acs", "hcp", "sqp",                # two: CdSO4, boron nitride, hexagonal close packing
         "qtz", "nbo", "flu", "kag", "reo",                # three: quartz, NbO, fluorite, stacked kagome, ReO3
         "srs", "lon", "crs", "ths", "nia"]                # four: SrSi2, hexagonal diamond, pyrochlore, ThSi2, NiAs
MODULI = [2147483647, 2147483629, 2147483587, 2147483579, 2147483563, 2147483549, 2147483543, 2147483497,
          2147483489, 2147483477, 2147483423, 2147483399, 2147483353, 2147483323, 2147483269, 2147483249,
          2147483237, 2147483179, 2147483171, 2147483137, 2147483123, 2147483077, 2147483069, 2147483059,
          2147483053, 2147483033, 2147483029, 2147482951, 2147482949, 2147482943, 2147482937, 2147482921]


# ---------------------------------------------------------------- the closed walks

@njit(cache=True)
def walks_mod(n, ei, ej, es, start, J, S, p):
    """the closed walks of 0 .. 2J steps from vertex `start`, modulo p"""
    L0, L1, L2 = J * S[0], J * S[1], J * S[2]
    cur = np.zeros((n, 2 * L0 + 1, 2 * L1 + 1, 2 * L2 + 1), np.int64)
    new = np.zeros_like(cur)
    cur[start, L0, L1, L2] = 1
    out = np.zeros(2 * J + 1, np.int64)
    out[0] = 1
    E = len(ei)
    for step in range(1, J + 1):
        R0, R1, R2 = (step - 1) * S[0], (step - 1) * S[1], (step - 1) * S[2]
        new[:, L0 - R0 - S[0]:L0 + R0 + S[0] + 1, L1 - R1 - S[1]:L1 + R1 + S[1] + 1,
            L2 - R2 - S[2]:L2 + R2 + S[2] + 1] = 0
        for e in range(E):
            i, j = ei[e], ej[e]
            s0, s1, s2 = es[e, 0], es[e, 1], es[e, 2]
            for x in range(L0 - R0, L0 + R0 + 1):
                for y in range(L1 - R1, L1 + R1 + 1):
                    for z in range(L2 - R2, L2 + R2 + 1):
                        v = cur[i, x, y, z]
                        if v:
                            new[j, x + s0, y + s1, z + s2] += v
        odd = 0
        even = 0
        for i in range(n):
            for x in range(L0 - R0 - S[0], L0 + R0 + S[0] + 1):
                for y in range(L1 - R1 - S[1], L1 + R1 + S[1] + 1):
                    for z in range(L2 - R2 - S[2], L2 + R2 + S[2] + 1):
                        v = new[i, x, y, z] % p
                        new[i, x, y, z] = v
                        if v:
                            even = (even + v * v) % p
                            u = cur[i, x, y, z]
                            if u:
                                odd = (odd + u * v) % p
        out[2 * step - 1] = odd
        out[2 * step] = even
        cur, new = new, cur
    return out


def closed_walks(n, edges, kinds, J):
    """a_0 .. a_2J: the closed walks from the n vertices of the cell, exactly"""
    ei = np.array([e[0] for e in edges], np.int64)
    ej = np.array([e[1] for e in edges], np.int64)
    es = np.array([e[2] for e in edges], np.int64)
    S = np.abs(es).max(axis=0)
    degree = max(sum(1 for e in edges if e[0] == i) for i in range(n))
    bits = (2 * J) * np.log2(degree) + np.log2(n) + 2
    moduli = MODULI[:int(bits / 30.99) + 1]
    assert bits < 30.99 * len(MODULI), "more moduli are needed"
    total = [0] * (2 * J + 1)
    for kind in sorted(set(kinds)):
        start, mult = kinds.index(kind), kinds.count(kind)
        res = [walks_mod(n, ei, ej, es, start, J, S, p) for p in moduli]
        for k in range(2 * J + 1):
            x, m = 0, 1
            for p, r in zip(moduli, res):                   # the Chinese remainder theorem
                x += m * ((int(r[k]) - x) * pow(m, -1, p) % p)
                m *= p
            total[k] += mult * x
    return total


# ---------------------------------------------------------------- the recurrence

def rank_mod(b, r, d, rows, p=2147483647):
    pari = cypari.pari
    flat = [pow(m, e, p) * b[m - k] % p for m in rows for k in range(r + 1) for e in range(d + 1)]
    cols = (r + 1) * (d + 1)
    return cols - int(pari.matrank(pari(f"(v) -> Mod(matrix({len(rows)}, {cols}, i, j, v[(i-1)*{cols}+j]), {p})")(flat)))


def find_recurrence(b, top=14):
    """the recurrence with the fewest unknowns: P_0 .. P_r of degree d (highest power first) with
    sum_k P_k(m) b_(m-k) = 0 for every m from 0 on, the b of negative index being 0. None if there is none."""
    pari = cypari.pari
    T = len(b)
    shapes = sorted(((r + 1) * (d + 1), d, r) for r in range(1, top + 1) for d in range(2, top + 1))
    for cols, d, r in shapes:
        if cols + 12 > T - r:
            break
        rows = list(range(r, r + cols + 6))
        if rank_mod(b, r, d, rows) < 1:
            continue
        flat = [m ** e * b[m - k] for m in rows for k in range(r + 1) for e in range(d + 1)]
        ker = pari.matker(pari.matrix(len(rows), cols, flat))
        if int(pari.matsize(ker)[1]) != 1:
            continue
        v = [int(x) for x in pari("(K) -> my(v = K[,1]); v / content(v)")(ker)]
        rec = [[v[k * (d + 1) + e] for e in range(d, -1, -1)] for k in range(r + 1)]
        val = lambda P, m: sum(a * m ** (len(P) - 1 - i) for i, a in enumerate(P))
        if any(sum(val(P, m) * b[m - k] for k, P in enumerate(rec)) for m in range(r, T)):
            continue                                        # it fails on the walk numbers kept out of the fit
        for m0 in range(r):                                 # make it hold from m = 0 on
            if sum(val(P, m0) * b[m0 - k] for k, P in enumerate(rec) if m0 - k >= 0):
                rec = [[x - m0 * y for x, y in zip(P + [0], [0] + P)] for P in rec]
        if rec[0][0] < 0:
            rec = [[-x for x in P] for P in rec]
        return rec
    return None


def extend(rec, b, terms):
    val = lambda P, m: sum(a * m ** (len(P) - 1 - i) for i, a in enumerate(P))
    b = list(b)
    for m in range(len(b), terms):
        den = val(rec[0], m)
        num = -sum(val(rec[k], m) * b[m - k] for k in range(1, len(rec)))
        assert den and num % den == 0
        b.append(num // den)
    return b


# ---------------------------------------------------------------- the differential equation in w

def stirling(D):
    S = [[0] * (D + 1) for _ in range(D + 1)]
    S[0][0] = 1
    for m in range(1, D + 1):
        for i in range(1, m + 1):
            S[m][i] = i * S[m - 1][i] + S[m - 1][i - 1]
    return S


def operator(rec):
    """q_0 .. q_D, polynomials in w (lowest power first), with sum_i q_i(w) F^(i)(w) = 0 for
    F = sum of b_m / w^(m+1). From sum_j w^j R_j(theta) F = 0 with R_j(x) = P_(r-j)(r - j - 1 - x)."""
    r, D = len(rec) - 1, len(rec[0]) - 1
    S = stirling(D)
    q = [[0] * (r + D + 1) for _ in range(D + 1)]
    for j in range(r + 1):
        P, c0 = rec[r - j], r - j - 1
        R = [0] * (D + 1)                                   # R_j as coefficients of x^m
        for i, a in enumerate(P):
            deg = D - i
            for m in range(deg + 1):
                R[m] += a * comb(deg, m) * c0 ** (deg - m) * (-1) ** m
        for m in range(D + 1):
            for i in range(m + 1):
                q[i][i + j] += R[m] * S[m][i]
    return q


def step(q, w1, jet, h, terms):
    """the jet (F, F', F''/2, ...) at w1 + h from the jet at w1, by the Taylor series of the equation"""
    D = len(q) - 1
    Q = [rs.shift(p, w1) for p in q]
    a = list(jet)
    lead = Q[D][0]
    for N in range(terms):
        tot = mp.mpc(0)
        for i in range(D + 1):
            Qi = Q[i]
            for j in range(min(N, len(Qi) - 1) + 1):
                if i == D and j == 0:
                    continue
                m = N - j + i
                if m >= len(a) or not Qi[j]:
                    continue
                ff = 1
                for t in range(i):
                    ff *= m - t
                if ff:
                    tot += Qi[j] * (ff * a[m])
        ff = 1
        for t in range(D):
            ff *= N + D - t
        a.append(-tot / (lead * ff))
    out = []
    for m in range(D):
        s, hp = mp.mpc(0), mp.mpc(1)
        for k in range(m, len(a)):
            s += comb(k, m) * a[k] * hp
            hp *= h
        out.append(s)
    return out


def exponents(q, s):
    """the exponents of the equation at the point s"""
    D = len(q) - 1
    Q = [rs.shift(p, s) for p in q]
    scale = max(abs(c) for p in Q for c in p)
    low = []
    for p in Q:
        m = next((k for k, c in enumerate(p) if abs(c) > scale * mp.mpf(10) ** -25), None)
        low.append((m, p[m]) if m is not None else None)
    mu = min(v[0] - i for i, v in enumerate(low) if v)
    poly = [mp.mpc(0)] * (D + 1)                            # coefficients of e^m
    for i, v in enumerate(low):
        if v and v[0] - i == mu:
            ff = [mp.mpc(1)]                                # e (e-1) .. (e-i+1)
            for t in range(i):
                ff = [(ff[m - 1] if m else 0) - t * (ff[m] if m < len(ff) else 0) for m in range(len(ff) + 1)]
            for m, c in enumerate(ff):
                poly[m] += v[1] * c
    while abs(poly[-1]) < mp.mpf(10) ** -25 * max(abs(c) for c in poly):
        poly.pop()
    return [mp.chop(x, tol=mp.mpf(10) ** -18) for x in mp.polyroots(poly[::-1], maxsteps=400, extraprec=600)]


def ordinary(exps):
    """True when the exponents are different whole numbers from 0 on: every solution is a power series"""
    r = [x.real if isinstance(x, mp.mpc) else x for x in exps]
    if any(abs(mp.im(x)) > mp.mpf(10) ** -12 for x in exps):
        return False
    if any(abs(x - mp.nint(x)) > mp.mpf(10) ** -10 or x < -mp.mpf(10) ** -10 for x in r):
        return False
    return len({int(mp.nint(x)) for x in r}) == len(r)


def special_points(q):
    """(the singular points of the equation, those where the solutions are not all power series), each a pair
    (value, the fraction it is or None)"""
    import sympy as sp
    x = sp.symbols("x")
    lead = sp.Poly(list(q[-1])[::-1], x)
    sing = [(mp.mpc(0), Fraction(0))]
    for fac, _ in sp.factor_list(lead)[1]:
        co = [int(c) for c in fac.all_coeffs()]
        if len(co) == 2:
            f = Fraction(-co[1], co[0])
            if f:
                sing.append((mp.mpc(f.numerator) / f.denominator, f))
        else:
            with mp.workdps(60):
                for root in mp.polyroots(co, maxsteps=2000, extraprec=1500):
                    sing.append((mp.mpc(root), None))
    true = [(s, f) for s, f in sing if not ordinary(exponents(q, s))]
    return sing, true


def approach(q, b, target, sing, root):
    """F at target + i d 2^-k (times sqrt(w) when `root`): (the numbers t, the values)"""
    D = len(q) - 1
    radius = max(abs(s) for s in sing)
    terms = int((DPS + 8) * 3.33)
    w = 3 * radius * mp.expj(mp.pi / 3) + mp.mpf("0.1")
    jet = [sum(x * mp.binomial(-m - 1, i) * w ** (-m - 1 - i) for m, x in enumerate(b)) for i in range(D)]
    others = [s for s in sing if abs(s - target) > mp.mpf(10) ** -12]
    d = mp.mpf("0.3") * min(abs(target - s) for s in others)
    goal = mp.mpc(target, d)
    while abs(goal - w) > mp.mpf(10) ** -(DPS - 5):
        rho = min(abs(w - s) for s in sing)
        h = goal - w
        if abs(h) > rho / 2:
            h = h / abs(h) * rho / 2
        jet = step(q, w, jet, h, terms)
        w += h
    ts, seq = [], []
    for k in range(1, HALVINGS + 1):
        h = -mp.mpc(0, d * mp.mpf(2) ** -k)
        jet = step(q, w, jet, h, terms)
        w += h
        ts.append((w - target) / (target if target else 1))
        seq.append(jet[0] * (mp.sqrt(w) if root else 1))
    return ts, seq


# ---------------------------------------------------------------- the counts modulo p

@njit(cache=True)
def count_mod(n, ei, ej, es, p, values, even):
    """for each special value: the number of X with the characteristic equation of H(X) solved, X in (F_p - 0)^3.
    With `even` the value is w = M^2 and the equation is taken in w."""
    pw = np.zeros((p, p - 1), np.int64)                     # pw[x, e] = x^e
    for x in range(1, p):
        v = 1
        for e in range(p - 1):
            pw[x, e] = v
            v = v * x % p
    inv = np.zeros(n + 2, np.int64)
    for k in range(1, n + 1):
        inv[k] = 1
        for _ in range(p - 2):
            inv[k] = inv[k] * k % p
    E = len(ei)
    ex = np.empty((E, 3), np.int64)
    for e in range(E):
        for a in range(3):
            ex[e, a] = es[e, a] % (p - 1)
    out = np.zeros(len(values), np.int64)
    H = np.zeros((n, n), np.int64)
    A = np.zeros((n, n), np.int64)
    B = np.zeros((n, n), np.int64)
    c = np.zeros(n + 1, np.int64)
    for x in range(1, p):
        for y in range(1, p):
            for z in range(1, p):
                H[:, :] = 0
                for e in range(E):
                    H[ei[e], ej[e]] = (H[ei[e], ej[e]] + pw[x, ex[e, 0]] * pw[y, ex[e, 1]] % p * pw[z, ex[e, 2]]) % p
                # Faddeev and LeVerrier: det(M - H) = sum of c[k] M^(n-k)
                c[0] = 1
                A[:, :] = 0
                for i in range(n):
                    A[i, i] = 1
                for k in range(1, n + 1):
                    for i in range(n):                      # B = H A
                        for j in range(n):
                            t = 0
                            for l in range(n):
                                t += H[i, l] * A[l, j] % p
                            B[i, j] = t % p
                    tr = 0
                    for i in range(n):
                        tr += B[i, i]
                    c[k] = (-(tr % p) * inv[k]) % p
                    for i in range(n):
                        for j in range(n):
                            A[i, j] = B[i, j]
                        A[i, i] = (A[i, i] + c[k]) % p
                for t in range(len(values)):
                    v = values[t] % p
                    if even:                                # the powers M^(n-k) with n - k even: w^((n-k)/2)
                        deg = n // 2
                        acc = 0
                        for l in range(deg, -1, -1):        # coefficient of w^l is c[n - 2l - (n % 2)]
                            acc = (acc * v + c[n - 2 * l - (n % 2)]) % p
                    else:
                        acc = 0
                        for k in range(n + 1):
                            acc = (acc * v + c[k]) % p
                    if acc == 0:
                        out[t] += 1
    return out


# ---------------------------------------------------------------- one net

def prepare(name):
    """the net, its walk numbers, its recurrence, its special values and the counts there"""
    import cell_generator as cg
    mp.mp.dps = DPS
    n, edges, kinds = rn.net(name)
    edges = sorted(edges)
    even = rn.bipartite(n, edges)
    g = 2 if even else 1
    rec = None
    for J in (40, 70, 100):
        box = n * np.prod([2 * J * int(m) + 1 for m in np.abs(np.array([e[2] for e in edges])).max(axis=0)])
        if box > 4e7:                                       # two arrays of this size, 8 bytes each
            break
        a = closed_walks(n, edges, kinds, J)
        assert not even or not any(a[1::2])
        b = a[::g]
        rec = find_recurrence(b)
        if rec:
            break
    info = dict(net=name, vertices=n, kinds=len(set(kinds)), even=even, walks=[str(x) for x in a[:13]],
                neighbours=sorted({sum(1 for e in edges if e[0] == i) for i in range(n)}))
    if not rec:
        info["recurrence"] = None
        return info
    q = operator(rec)
    sing, true = special_points(q)
    info["exponents"] = {str(f): [mp.nstr(e, 8) for e in exponents(q, s)] for s, f in true if f is not None}
    info.update(recurrence=dict(shifts=len(rec) - 1, degree=len(rec[0]) - 1, walks_used=len(b)),
                rec=rec, b=b, singular=len(sing), special=[])
    whole = []
    for s, frac in true:
        info["special"].append(dict(w=[mp.nstr(s.real, 20), mp.nstr(s.imag, 20)],
                                    fraction=[frac.numerator, frac.denominator] if frac is not None else None))
        if frac is not None and frac.denominator == 1:
            whole.append(frac.numerator)
    ei = np.array([e[0] for e in edges], np.int64)
    ej = np.array([e[1] for e in edges], np.int64)
    es = np.array([e[2] for e in edges], np.int64)
    # the characteristic equation is one in M^2 when the vertices of the cell themselves fall into two classes;
    # otherwise (the simple cubic net) a value w = M^2 is counted at M = sqrt(w) when that is a whole number
    import networkx as nx
    from math import isqrt
    cellgraph = nx.Graph([(e[0], e[1]) for e in edges])
    in_w = even and nx.is_bipartite(cellgraph) and not any(e[0] == e[1] for e in edges)
    whole = sorted(whole)
    if even and not in_w:
        at = [isqrt(v) for v in whole if v >= 0 and isqrt(v) ** 2 == v]
        counted = [v for v in whole if v >= 0 and isqrt(v) ** 2 == v]
    else:
        at, counted = whole, whole
    vals = np.array(at, np.int64)
    counts = {p: count_mod(n, ei, ej, es, p, vals, in_w) for p in cg.PRIMES} if len(vals) else {}
    info["whole"] = whole
    info["counts"] = {v: [int(counts[p][t]) % p for p in cg.PRIMES] for t, v in enumerate(counted)}
    return info


def constants(info):
    """the constant at each whole-number special value: y0 = M G (G at M = 0), from the continuation of F"""
    mp.mp.dps = DPS
    rec, n, even = info["rec"], info["vertices"], info["even"]
    g = 2 if even else 1
    b = extend(rec, info["b"], 340)
    q = operator(rec)
    sing = [s for s, _ in special_points(q)[0]]
    out = {}
    for v in info["whole"]:
        ts, seq = approach(q, b, mp.mpf(v), sing, root=(even and v == 0))
        c2, c1, c0, digits = ld.expansion(ts, seq)
        # F -> y0 = M G = M^g F / n = w F / n  (w = M^g); at w = 0: G = M^(g-1) F / n, the root is already in
        scale = mp.mpf(v) / n if v else mp.mpf(1) / n
        out[v] = dict(c2=c2 * scale, c1=c1 * scale, c0=c0 * scale, digits=digits)
    return out


def match(infos):
    """the card of each whole-number special value, from the counts"""
    import cell_generator as cg
    cg.DISCS = tuple(ld.fundamental(ld.WIDE))
    T = cg.tables()
    find3, find_square = cg.matcher(T[3]), cg.matcher(T[2], square=True)
    for info in infos:
        info["cards"] = {}
        for v in info.get("whole", []):
            if v not in info["counts"]:
                info["cards"][v] = dict(label=None, kind="M not whole")
        for v, r in info.get("counts", {}).items():
            r = np.array(r)
            hits, kind = find3(r), "form"
            if not hits:
                hits, kind = find_square(r), "square"
            if hits:
                best = min(hits, key=lambda h: (h[1], h[0]))
                info["cards"][v] = dict(label=best[0], kind=kind, character=best[4], constant=best[2])
            else:
                flat = len(set(int(x) for x in r[8:])) <= 2
                info["cards"][v] = dict(label=None, kind="flat" if flat else "not found")


def finish(args):
    info, values = args
    mp.mp.dps = DPS
    rows = []
    if not info.get("rec"):
        return rows
    cs = constants(info)
    for v in info["whole"]:
        c, card = cs[v], info["cards"][v]
        if abs(c["c0"]) < mp.mpf(10) ** -24 and c["digits"] < 10:      # the constant is 0
            c["digits"] = 40
        use = min(40, c["digits"] - 5)
        parts = [(k + " " + part, getattr(c[k], part)) for k in ("c2", "c1", "c0") for part in ("real", "imag")]
        parts = [(k.replace("real", "re").replace("imag", "im"), x) for k, x in parts if abs(x) > mp.mpf(10) ** -24]
        names = {}
        for k, x in parts:
            if card["kind"] == "form":
                names[k] = rs.name(x, values[card["label"]], use)
            elif card["kind"] == "square":
                nm = rs.name(x, ld.curve_products(card["label"]), use)
                names[k] = nm and nm.replace("L(1)", "w1²").replace("L(2)", "w1 w2").replace("R", "w2²")
            elif card["kind"] == "flat":
                names[k] = ld.log_name(x, use - 2, power=2, wide=True)
            else:
                names[k] = None
        rows.append(dict(net=info["net"], variable="M^2" if info["even"] else "M", value=v, card=card["label"],
                         kind=card["kind"], digits=c["digits"],
                         parts={k: mp.nstr(x, 40) for k, x in parts}, names=names))
    return rows


def guarded(job):
    """one stage on one net; a failure comes back as text, so that one net cannot stop the others"""
    stage, arg = job
    name = arg if stage == "prepare" else arg[0]["net"]
    start = time.time()
    try:
        out = prepare(arg) if stage == "prepare" else finish(arg)
    except Exception as err:
        out = dict(net=name, error=f"{stage}: {type(err).__name__}: {str(err)[:200]}")
    print(f"   [{stage} {name}: {time.time() - start:.0f} s]", file=sys.stderr, flush=True)
    return name, out


def scan(nets):
    with Pool(6) as pool:
        got = dict(pool.imap_unordered(guarded, [("prepare", x) for x in nets], chunksize=1))
    infos = [got[x] for x in nets]
    match(infos)
    labels = sorted({c["label"] for i in infos for c in i.get("cards", {}).values() if c["kind"] == "form"})
    values = ld.form_values(labels) if labels else {}
    with Pool(6) as pool:
        got = dict(pool.imap_unordered(guarded, [("finish", (i, values)) for i in infos], chunksize=1))
    result = []
    for info in infos:
        rws = got[info["net"]]
        info.pop("counts", None)
        if isinstance(rws, dict):                           # the second stage failed for this net
            info["error"], rws = rws["error"], []
        info["rows"] = rws
        result.append(info)
        report(info)
    return result


def report(info):
    rec = info.get("recurrence")
    if "vertices" not in info:
        print(f"{info['net']}: failed: {info['error']}", flush=True)
        return
    print(f"{info['net']}: {info['vertices']} vertices, neighbours {info['neighbours']}, "
          f"{'even walks, variable M^2' if info['even'] else 'variable M'}", flush=True)
    if info.get("error"):
        print("   failed: " + info["error"])
    if not rec:
        print("   no recurrence with the walk numbers counted")
        return
    other = [s for s in info["special"] if not s["fraction"] or s["fraction"][1] != 1]
    print(f"   recurrence: {rec['shifts']} shifts, degree {rec['degree']}; special values: "
          f"{len(info['whole'])} whole numbers {info['whole']}, {len(other)} others")
    for r in info["rows"]:
        print(f"   {r['variable']} = {r['value']:4d}  {r['card'] or r['kind']:14s} {r['digits']} digits")
        for k, x in r["parts"].items():
            print(f"        {k} = {x[:24]:>26s}   {r['names'][k] or 'no formula'}")


def tally(result):
    rows = [r for i in result for r in i.get("rows", [])]
    carded = [r for r in rows if r["card"]]
    named = [r for r in carded if all(r["names"].values())]
    print(f"\nnets: {len(result)}; with a recurrence: {sum(1 for i in result if i.get('recurrence'))}")
    print(f"whole-number special values: {len(rows)}; with a card: {len(carded)}; flat: "
          f"{sum(1 for r in rows if r['kind'] == 'flat')}; without a card: "
          f"{sum(1 for r in rows if r['kind'] == 'not found')}")
    print(f"every part a formula, of those with a card: {len(named)} of {len(carded)}")


if __name__ == "__main__":
    nets = sys.argv[1:] or KNOWN + BATCH
    result = scan(nets)
    tally(result)
    if not sys.argv[1:]:
        for i in result:
            i.pop("rec", None)
            i.pop("b", None)
        json.dump(result, open(os.path.join(HERE, "rcsr_scan.json"), "w"), indent=1)
