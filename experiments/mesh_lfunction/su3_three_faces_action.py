"""A closed surface of three faces for SU(3) with the usual action, tr U + tr U^-1 on every face.

    python3 su3_three_faces_action.py              every check, from the stored counts
    python3 su3_three_faces_action.py count 199    recount the three forms for the primes up to 199 and store them
    python3 su3_three_faces_action.py direct 13    count over the whole group SL(3, Z/p) for the primes 5 to 13 (2 minutes)
    python3 su3_three_faces_action.py scan         compare every weight 4 form of the LMFDB with the special values

Where the equation comes from. The action of a gauge field is real, and for SU(3) the real number on a face is
tr U + tr U^-1. Three faces close a surface, their elements multiply to 1, and the equation is

    (tr U1 + tr U1^-1) + (tr U2 + tr U2^-1) + (tr U3 + tr U3^-1) = M.

On the eigenvalues this is the mesh of su3_three_faces.py with every step and its reverse:

    x_ij + 1/x_ij summed over the 3 x 3 array = M,  every row product 1 and every column product 1,

a mesh of 4 dimensions with 18 neighbours and top value M = 18 (every x_ij = 1; one face alone has top value 6).
With x_ij = u_(i+j) v_(i-j) the equation reads

    (u1 + u2 + u3)(v1 + v2 + v3) + (1/u1 + 1/u2 + 1/u3)(1/v1 + 1/v2 + 1/v3) = M.

The three forms a, b, c and the pieces t1, ts, t2 are those of su3_three_faces.py.
"""
import json
import os
import sys

import numpy as np

from su3_three_faces import kernels, prime_factors, primes_up_to, pieces

HERE = os.path.dirname(os.path.abspath(__file__))
STORE = os.path.join(HERE, "su3_three_faces_action.json")
DIRECT = os.path.join(HERE, "su3_three_faces_direct.json")


def tables(p):
    """the value of one face on each form, listed along generators"""
    from gluon_surface import Field
    inv = lambda x: pow(x, p - 2, p)
    g = next(g for g in range(2, p) if all(pow(g, (p - 1) // q, p) != 1 for q in prime_factors(p - 1)))
    pw = [pow(g, i, p) for i in range(p - 1)]
    n = p - 1
    tau_a = np.array([[(pw[i] + pw[j] + pw[(-i - j) % n] + pw[-i % n] + pw[-j % n] + pw[(i + j) % n]) % p
                       for j in range(n)] for i in range(n)], dtype=np.int64)
    out = [tau_a]
    for k in (2, 3):
        F = Field(p, k)
        basis = [tuple(1 if i == j else 0 for i in range(k)) for j in range(k)]
        trace = [F.trace_norm(b)[0] for b in basis]
        tr = lambda z: sum(c * t for c, t in zip(z, trace)) % p
        order = p * p - 1 if k == 2 else p * p + p + 1
        rng = np.random.default_rng(p)
        while True:
            r = tuple(int(x) for x in rng.integers(0, p, k))
            if not any(r):
                continue
            u = r if k == 2 else F.power(r, p - 1)
            if all(F.power(u, order // q) != F.one for q in prime_factors(order)):
                break
        t = np.zeros(order, dtype=np.int64)
        z = F.one
        if k == 2:
            gn = F.trace_norm(u)[1]
            nm = 1
            for i in range(order):
                ni = inv(nm)
                t[i] = (tr(z) * (1 + ni) + nm + ni) % p            # eigenvalues z, z^p, 1/norm and their inverses
                z, nm = F.mul(z, u), nm * gn % p
        else:
            for i in range(order):
                t[i] = tr(z)
                z = F.mul(z, u)
            t = (t + t[(-np.arange(order)) % order]) % p            # add the trace of the inverse
        assert z == F.one
        out.append(t)
    return out


def recount(pmax):
    cyclic, square = kernels()
    store = json.load(open(STORE)) if os.path.exists(STORE) else {}
    for p in primes_up_to(pmax):
        if str(p) in store:
            continue
        ta, tb, tc = tables(p)
        Ta, Tb, Tc = square(ta, p), cyclic(tb, p), cyclic(tc, p)
        assert Ta.sum() == (p - 1) ** 4 and Tb.sum() == (p * p - 1) ** 2 and Tc.sum() == (p * p + p + 1) ** 2
        store[str(p)] = {"a": [int(x) for x in Ta], "b": [int(x) for x in Tb], "c": [int(x) for x in Tc]}
        json.dump(store, open(STORE, "w"))
        print(f"   p = {p}: counted", flush=True)
    return store


# ---------------------------------------------------------------- the count over the whole group

def direct_kernel():
    from numba import njit, prange

    @njit(parallel=True, cache=True)
    def scan(p, two):
        """K[c0, c1, c2]: elements U with value(U) + value(R U) = c0 + e1 c1 + e2 c2 for the companion R of (e1, e2);
        S[kind, a, m]: the same sum for R = a (kind 0), a (1 + E01) (kind 1), diag(a, a, a^-2) (kind 2)"""
        p3 = p * p * p
        K = np.zeros((p3, p3), dtype=np.int64)
        S = np.zeros((p3, 3 * p * p), dtype=np.int64)
        inv = np.zeros(p, dtype=np.int64)
        for x in range(1, p):
            y = 1
            for _ in range(p - 2):
                y = y * x % p
            inv[x] = y
        for a in prange(p3):
            Ka, Sa = K[a], S[a]
            r1 = np.array([a // (p * p), (a // p) % p, a % p])
            if a == 0:
                continue
            U = np.zeros((3, 3), dtype=np.int64)
            V = np.zeros((3, 3), dtype=np.int64)
            U[0] = r1
            for b in range(p3):
                U[1, 0], U[1, 1], U[1, 2] = b // (p * p), (b // p) % p, b % p
                n0 = (U[0, 1] * U[1, 2] - U[0, 2] * U[1, 1]) % p
                n1 = (U[0, 2] * U[1, 0] - U[0, 0] * U[1, 2]) % p
                n2 = (U[0, 0] * U[1, 1] - U[0, 1] * U[1, 0]) % p
                if n0 == 0 and n1 == 0 and n2 == 0:
                    continue
                k = 0 if n0 else (1 if n1 else 2)
                nk = n0 if k == 0 else (n1 if k == 1 else n2)
                ni = inv[nk]
                for c1 in range(p):
                    for c2 in range(p):
                        if k == 0:
                            U[2, 1], U[2, 2] = c1, c2
                            U[2, 0] = (1 - n1 * c1 - n2 * c2) % p * ni % p
                        elif k == 1:
                            U[2, 0], U[2, 2] = c1, c2
                            U[2, 1] = (1 - n0 * c1 - n2 * c2) % p * ni % p
                        else:
                            U[2, 0], U[2, 1] = c1, c2
                            U[2, 2] = (1 - n0 * c1 - n1 * c2) % p * ni % p
                        # the inverse is the adjugate, since the determinant is 1
                        V[0, 0] = (U[1, 1] * U[2, 2] - U[1, 2] * U[2, 1]) % p
                        V[0, 1] = (U[0, 2] * U[2, 1] - U[0, 1] * U[2, 2]) % p
                        V[0, 2] = n0
                        V[1, 0] = (U[1, 2] * U[2, 0] - U[1, 0] * U[2, 2]) % p
                        V[1, 1] = (U[0, 0] * U[2, 2] - U[0, 2] * U[2, 0]) % p
                        V[1, 2] = n1
                        V[2, 0] = (U[1, 0] * U[2, 1] - U[1, 1] * U[2, 0]) % p
                        V[2, 1] = (U[0, 1] * U[2, 0] - U[0, 0] * U[2, 1]) % p
                        V[2, 2] = n2
                        tu = U[0, 0] + U[1, 1] + U[2, 2]
                        tv = V[0, 0] + V[1, 1] + V[2, 2]
                        val = (tu + tv) % p if two else tu % p          # the value of the face at U
                        vinv = (tu + tv) % p if two else tv % p         # and at its inverse
                        # companion R = [[0,0,1],[1,0,-e2],[0,1,e1]], inverse [[e2,1,0],[-e1,0,1],[1,0,0]]:
                        # tr(R U) = U20 + U01 + U12 + e1 U22 - e2 U21,  tr((R U)^-1) = V10 + V21 + V02 + e2 V00 - e1 V01.
                        # The face at R U and the faces at U^-1 and R^-1 close the surface: (R U) U^-1 R^-1 = 1.
                        if two:
                            c0 = (U[2, 0] + U[0, 1] + U[1, 2] + V[1, 0] + V[2, 1] + V[0, 2] + vinv) % p
                            d1 = (U[2, 2] - V[0, 1]) % p
                            d2 = (V[0, 0] - U[2, 1]) % p
                        else:
                            c0 = (U[2, 0] + U[0, 1] + U[1, 2] + vinv) % p
                            d1 = U[2, 2]
                            d2 = (-U[2, 1]) % p
                        Ka[(c0 * p + d1) * p + d2] += 1
                        for x in range(1, p):
                            xi = inv[x]
                            # R = x (a scalar when x^3 = 1)
                            t = x * tu + (xi * tv if two else 0)
                            Sa[(0 * p + x) * p + (t + vinv) % p] += 1
                            # R = x (1 + E01):  tr(R U) = x (tr U + U10),  tr((R U)^-1) = (tr V - V10) / x
                            t = x * (tu + U[1, 0]) + (xi * (tv - V[1, 0] + p) if two else 0)
                            Sa[(1 * p + x) * p + (t + vinv) % p] += 1
                            # R = diag(x, x, x^-2)
                            y = xi * xi % p
                            t = x * (U[0, 0] + U[1, 1]) + y * U[2, 2]
                            if two:
                                t += xi * (V[0, 0] + V[1, 1]) + x * x % p * V[2, 2]
                            Sa[(2 * p + x) * p + (t + vinv) % p] += 1
        return K.sum(axis=0), S.sum(axis=0)

    return scan


def direct_count(p, two, scan):
    """the number of triples in SL(3, Z/p) with product 1, by the total value of the three faces"""
    inv = lambda x: pow(x, p - 2, p)
    order = p ** 3 * (p * p - 1) * (p ** 3 - 1)
    K, S = scan(p, two)
    K = K.reshape(p, p, p)
    S = S.reshape(3, p, p)
    assert K.sum() == order
    N = np.zeros(p, dtype=object)
    total = 0
    m = np.arange(p)
    for e1 in range(p):
        for e2 in range(p):
            # the value of the third face, R^-1, where R has trace e1 and second coefficient e2
            vr = (e1 + e2) % p if two else e2
            roots = [x for x in range(1, p) if (x ** 3 - e1 * x * x + e2 * x - 1) % p == 0]
            double = [x for x in roots if (3 * x * x - 2 * e1 * x + e2) % p == 0]
            hist = np.zeros(p, dtype=np.int64)                       # regular class: the companion matrix
            for c1 in range(p):
                for c2 in range(p):
                    hist[(m + e1 * c1 + e2 * c2) % p] += K[:, c1, c2]
            if double:
                a = double[0]
                if (a ** 3 - 1) % p == 0:                            # a, a, a
                    size = order // (p * p)
                    extra = [(0, 1), (1, order // (p ** 3 * (p - 1)))]
                else:                                                # a, a, b
                    size = order // (p * (p - 1))
                    extra = [(2, order // ((p * p - 1) * (p * p - p)))]
                for kind, sz in extra:
                    N += sz * np.roll(S[kind, a].astype(object), vr)
                    total += sz
            elif len(roots) == 3:
                size = order // (p - 1) ** 2
            elif len(roots) == 1:
                size = order // (p * p - 1)
            else:
                size = order // (p * p + p + 1)
            N += size * np.roll(hist.astype(object), vr)
            total += size
    assert total == order and N.sum() == order ** 2
    return [int(x) for x in N]


def run_direct(pmax):
    scan = direct_kernel()
    out = json.load(open(DIRECT)) if os.path.exists(DIRECT) else {}
    for p in primes_up_to(pmax):
        for two in (False, True):
            key = f"{p}:{'both' if two else 'one'}"
            if key in out:
                continue
            out[key] = [str(x) for x in direct_count(p, two, scan)]
            json.dump(out, open(DIRECT, "w"))
            print(f"   p = {p}, {'both traces' if two else 'tr U alone'}: counted", flush=True)


# ---------------------------------------------------------------- the walk series and its recurrence

# sum over k = 0..10 of P_k(n) c_(n-k) = 0, with P_k(n) listed from n^4 down to the constant
RECURRENCE = [
    [-49, 0, 0, 0, 0],
    [-1288, 5852, -9380, 6454, -1638],
    [-5328, 107208, -434940, 675588, -369720],
    [258741, -1401678, 1002591, 5615082, -8461152],
    [5531598, -64586700, 277572474, -512132652, 331927632],
    [54970488, -893874528, 5454518616, -14791197456, 15022034496],
    [313819920, -6447625920, 49761644976, -171056012544, 221060047104],
    [964624464, -24072466464, 224684226864, -930460864608, 1443664384128],
    [769054176, -25943768640, 312846325920, -1624125266496, 3091620462336],
    [-4081466880, 111832192512, -1141994433024, 5148362322432, -8639649091584],
    [-9795520512, 313456656384, -3751684356096, 19904497680384, -39495538704384],
]
SPECIAL = {18: ("114.4.a.d", 114, [1, 2, -3, 4, -11, -6, -15, 8]), 2: ("22.4.a.c", 22, [1, 2, 1, 4, -3, 2, -10, 8]),
           -6: ("54.4.a.d", 54, [1, 2, 0, 4, 12, 0, -7, 8]), -9: ("33.4.a.b", 33, [1, -1, -3, -7, -4, 3, -26, 15])}


def P(k, n):
    v = 0
    for a in RECURRENCE[k]:
        v = v * n + a
    return v


def walks(N):
    """c_n, the closed walks of n steps on the mesh: sum over k of C(n, k) A(k, n-k)^2, where A(k, l) counts the
    closed walks of one face with k steps forward and l steps back"""
    from math import comb
    fact = [1]
    for i in range(1, N + 2):
        fact.append(fact[-1] * i)

    def A(k, l):
        d = (k - l) // 3
        tot = 0
        for b1 in range(l + 1):
            for b2 in range(l + 1 - b1):
                b3 = l - b1 - b2
                tot += (fact[k] // (fact[b1 + d] * fact[b2 + d] * fact[b3 + d])) * (fact[l] // (fact[b1] * fact[b2] * fact[b3]))
        return tot

    c = []
    for n in range(N + 1):
        tot = 0
        for l in range(n // 2 + 1):
            k = n - l
            if (k - l) % 3 == 0:
                a = A(k, l)
                tot += comb(n, k) * a * a * (1 if k == l else 2)
        c.append(tot)
    return c


def extend(c, N):
    """the walk numbers up to N by the recurrence"""
    c = list(c)
    for n in range(len(c), N + 1):
        num = sum(P(k, n) * c[n - k] for k in range(1, 11))
        q, r = divmod(-num, P(0, n))
        assert r == 0
        c.append(q)
    return c


def truncated(c, p, M):
    mi = pow(M, p - 2, p)
    return sum(c[j] * pow(mi, j, p) for j in range(p)) % p


def part0(store):
    print("0. Checks of the counter")
    from gluon_junction_su3 import tori
    ok = tried = 0
    for p in (5, 7, 11, 13):
        tor = tori(p, 3, two=True)
        for name, unit in (("a", (1, 1)), ("b", (1, 0)), ("c", (1, 0, 0))):
            T, idx, _ = tor[name]
            tried += 1
            ok += (T[3][idx[unit]] == store[str(p)][name])
    print(f"   the three forms equal the tables of gluon_junction_su3.py in {ok} of {tried} cases (p = 5 to 13)")
    if not os.path.exists(DIRECT):
        print("   (the count over the whole group is not stored; run: direct 13)")
        return
    one = json.load(open(os.path.join(HERE, "su3_three_faces.json")))
    direct = json.load(open(DIRECT))
    for kind, st, name in (("one", one, "tr U alone"), ("both", store, "tr U + tr U^-1")):
        ok = tried = 0
        for key, N in direct.items():
            p, k = key.split(":")
            p = int(p)
            if k != kind:
                continue
            dev = []
            for M in range(p):
                t1, ts, t2 = pieces(st[str(p)], M, p)
                dev.append(int(N[M]) - p ** 6 * (t1 + (p * p + p) * t2 + p ** 3 * ts))
            tried += p - 1
            ok += sum(dev[M] == dev[0] for M in range(1, p))
        print(f"   {name}: the count over SL(3, Z/p), every triple with product 1, equals"
              f" p^6 [ t1 + (p^2 + p) t2 + p^3 ts ] + a constant at {ok} of {tried} values of M (p = 5, 7, 11, 13)")


def part1(store):
    print("1. The mesh and its walk series")
    rng = np.random.default_rng(1)
    ok = tried = 0
    for _ in range(200):
        u = np.exp(1j * rng.uniform(0, 6.28, 3)) * rng.uniform(0.5, 2, 3)
        v = np.exp(1j * rng.uniform(0, 6.28, 3)) * rng.uniform(0.5, 2, 3)
        u[2], v[2] = 1 / (u[0] * u[1]), 1 / (v[0] * v[1])
        x = np.array([[u[(i + j) % 3] * v[(i - j) % 3] for j in range(3)] for i in range(3)])
        tried += 1
        ok += abs((x + 1 / x).sum() - u.sum() * v.sum() - (1 / u).sum() * (1 / v).sum()) < 1e-9
    print(f"   sum of x_ij + 1/x_ij = (u1+u2+u3)(v1+v2+v3) + (1/u1+1/u2+1/u3)(1/v1+1/v2+1/v3) at {ok} of {tried} random points")
    c = walks(160)
    print("   closed walks of n steps, n = 0 to 8:", c[:9])
    bad = sum(1 for n in range(10, len(c)) if sum(P(k, n) * c[n - k] for k in range(11)) != 0)
    print(f"   the recurrence of 10 shifts with polynomials of degree 4 holds at {len(c) - 10 - bad} of {len(c) - 10} values of n")
    import sympy as sp
    M = sp.symbols("M")
    print("   its leading polynomial:", sp.factor(sum(RECURRENCE[k][0] * M ** (10 - k) for k in range(11))))
    return extend(c, 200)


def part2(store, c):
    print("2. The pieces")
    primes = sorted(int(k) for k in store)
    oks = ok2 = oka = ok1 = tried = tried1 = 0
    for p in primes:
        chi = 1 if p % 3 == 1 else -1
        for M in range(p):
            t1, ts, t2 = pieces(store[str(p)], M, p)
            d = (1 if M == 0 else 0) + (1 if (M + 6) % p == 0 else 0)
            tried += 1
            oks += (ts == p * (3 - 2 * chi) + chi * p * p * d)
            ok2 += (t2 + 6) % p == 0
            if M:
                s = truncated(c, p, M)
                tried1 += 1
                oka += (store[str(p)]["a"][M] + 17 + s) % p == 0
                ok1 += (t1 + 5 + s) % p == 0
    print(f"   ts = p (3 - 2 chi) + chi p^2 ([M = 0] + [M = -6]), chi = 1 or -1 as p is 1 or 2 modulo 3: {oks} of {tried} pairs (p, M)")
    print(f"   t2 = -6 modulo p: {ok2} of {tried} pairs")
    print(f"   T^a(M) = -17 - (c_0 + c_1/M + ... + c_(p-1)/M^(p-1)) modulo p: {oka} of {tried1} pairs with M not 0")
    print(f"   t1(M)  =  -5 - (the same sum) modulo p: {ok1} of {tried1} pairs")


def part3(store, c):
    print("3. The special values M = 18, 2, -6, -9")
    import cypari
    pari = cypari.pari
    pari.allocatemem(10 ** 9)
    pari.default("realprecision", 80)
    primes = sorted(int(k) for k in store)
    signs = {}
    for M, (label, N, first) in SPECIAL.items():
        pari(f"mf = mfinit([{N},4],0); B = mfeigenbasis(mf);")
        for k in range(1, int(pari("#B")) + 1):
            co = pari(f"mfcoefs(B[{k}], 200)")
            try:
                a = [int(x) for x in co]
            except Exception:
                continue
            if a[1:9] == first:
                break
        else:
            raise SystemExit("form not found: " + label)
        ok = tried = 0
        worst = 0.0
        for p in primes:
            if N % p == 0:
                continue
            tried += 1
            t1 = pieces(store[str(p)], M, p)[0]
            ok += (a[p] - truncated(c, p, M % p)) % p == 0
            r = t1 - p ** 3 + 5 + a[p]
            if r % p == 0:
                worst = max(worst, abs(r // p) / p ** 0.5)
        pari(f"L = lfunmf(mf, B[{k}])")
        signs[M] = int(pari("lfunrootres(L)[3]"))
        print(f"   M = {M:3d}: a_p({label}) = the truncated series modulo p at {ok} of {tried} primes;"
              f" sign {signs[M]:+d}; (t1 - p^3 + 5 + a_p)/p is a whole number, at most {worst:.1f} sqrt(p)")
        if M == 18:
            vals = [str(pari(f"lfun(L, {s})")) for s in (1, 2)] + [str(pari("lfun(L, 2, 1)"))]
    return vals


def part4(c, vals):
    print("4. Values")
    import mpmath as mp
    mp.mp.dps = 160
    K, step = 34, 300
    a = [mp.mpf(c[n]) / mp.mpf(18) ** n for n in range(11)]
    S = mp.fsum(a)
    pw = [mp.mpf(18) ** (-k) for k in range(11)]
    part = []
    for n in range(11, K * step + 1):
        an = -mp.fsum(P(k, n) * a[-k] * pw[k] for k in range(1, 11)) / P(0, n)
        a.append(an)
        a.pop(0)
        S += an
        if n % step == 0:
            part.append((n, S))

    def limit(rows):
        A = mp.matrix(len(rows), len(rows))
        rhs = mp.matrix(len(rows), 1)
        for i, (n, s) in enumerate(rows):
            rhs[i] = s
            A[i, 0] = 1
            for j in range(1, len(rows)):
                A[i, j] = -mp.mpf(1) / mp.mpf(n) ** j
        return mp.lu_solve(A, rhs)

    sol = limit(part)
    W = sol[0]
    digits = int(-mp.log10(abs(W - limit(part[8:])[0])))
    print("   return sum of the mesh at the top value, sum of c_n / 18^n =")
    print("      W =", mp.nstr(W, 50), f"(two extrapolations agree to {digits} digits)")
    print("   the terms fall as b/n^2 with b pi^2 =", mp.nstr(sol[1] * mp.pi ** 2, 20))
    L1, L2, d2 = (mp.mpf(v.replace(" E", "e")) for v in vals)
    print("   114.4.a.d: L(1) =", mp.nstr(L1, 20), " L(2) =", mp.nstr(L2, 5), " L'(2) =", mp.nstr(d2, 20))
    mp.mp.dps = 60
    found = None
    for r in (1, 2, 3, 6, 19, 38, 57, 114):
        rel = mp.pslq([W, mp.sqrt(r) * L1 / mp.pi], maxcoeff=10 ** 8, maxsteps=10 ** 5)
        found = found or rel
    print("   whole-number relation between W and L(1)/pi, with square roots of the divisors of 114,")
    print("   coefficients up to 10^8:", found if found else "none found")


def scan(store):
    """every weight 4 form with rational coefficients in the LMFDB, level up to 2500, against the truncated series"""
    sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
    import psycopg2
    from route.identify import MIRROR
    cur = psycopg2.connect(**MIRROR).cursor()
    cur.execute("select label, level, traces from mf_newforms where weight = 4 and dim = 1 and char_order = 1 and level <= 2500")
    forms = cur.fetchall()
    c = extend(walks(60), 200)
    primes = sorted(int(k) for k in store)
    print(f"forms scanned: {len(forms)}")
    for M in SPECIAL:
        hits = []
        for label, N, tr in forms:
            use = [p for p in primes if N % p and M % p]
            if all((int(tr[p - 1]) - truncated(c, p, M % p)) % p == 0 for p in use):
                hits.append(label)
        print(f"M = {M}: forms that match at every prime: {hits}")


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[1] == "count":
        recount(int(sys.argv[2]))
        sys.exit()
    if len(sys.argv) > 2 and sys.argv[1] == "direct":
        run_direct(int(sys.argv[2]))
        sys.exit()
    store = json.load(open(STORE))
    if len(sys.argv) > 1 and sys.argv[1] == "scan":
        scan(store)
        sys.exit()
    part0(store)
    c = part1(store)
    part2(store, c)
    vals = part3(store, c)
    part4(c, vals)
