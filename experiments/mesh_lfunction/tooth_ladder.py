"""The two-site QED cell of the 4D mesh on the ladder of 2, 4, 8, 16 teeth.

Every one of the seven turns of the cell (a_j, b_j, h of tooth_count.py) is an N-th root of 1, N = 2, 4, 8, 16.
For a setting U of the turns the electron's equation is a quadratic in c = m^2 - 4,

    P(U; c) = c^2 - e_1 c + e_2,       Delta(U) = e_1^2 - 4 e_2,

and the rotor has a solution at the two levels c = (e_1 +- sqrt Delta)/2. e_1, e_2 and Delta lie in the real part
K_N of the field of N-th roots of 1 (the rationals for N = 2, 4; with sqrt 2 for N = 8; degree 4 for N = 16).

What is measured at each rung.
 a. The level field: K_N with the square roots of every Delta. Its degree over K_N is 2^r, r the rank of the
    Deltas modulo squares, found exactly from the factorisation of each Delta into primes of K_N and its signs.
    The pieces of its L-function: a class of Delta modulo squares that the symmetries of K_N move through s classes
    gives a piece with s numbers per prime.
 b. The walks that go all the way round: the sum of P^8 over all settings against the table of the circle
    (tooth_count.py). A term of P^8 has at most 8 steps along one turn, so the first difference is at c^(16 - N),
    the walks of N steps, for N <= 8, and there is none from 9 teeth on.
 c. The growth: the power of 2 in the product of P over all settings, at whole m^2.
 d. A check of the count modulo p: the number of (setting, m^2) modulo p at which the rotor has a solution equals
    the sum over settings of 1 + (Delta / p).

Run:  python3 tooth_ladder.py           (about 3 minutes)
"""
import json
import os
import time
from math import comb, factorial

import cypari
import numba
import numpy as np
import sympy as sp

import tooth_count as tc

HERE = os.path.dirname(os.path.abspath(__file__))
pari = cypari.pari
SJ, S, K0, R = tc.SJ, tc.S, tc.K0, tc.R
MINPOLY = {2: "w", 4: "w", 8: "w^2 - 2", 16: "w^4 - 4*w^2 + 2"}


# ---- the real part of the field of N-th roots of 1 --------------------------------------------------------------
class Field:
    def __init__(self, N):
        self.N = N
        self.d = d = {2: 1, 4: 1, 8: 2, 16: 4}[N]
        red = {8: [2, 0], 16: [-2, 0, 4, 0]}.get(N)                  # w^d in the basis 1, w, ..
        def mulw(v):
            out = [0] * d
            for i, x in enumerate(v):
                if i + 1 < d:
                    out[i + 1] += x
                else:
                    for k in range(d):
                        out[k] += x * red[k]
            return out
        if d == 1:
            u = [[int(round(2 * np.cos(2 * np.pi * t / N)))] for t in range(N)]
            pw = [[1]]
        else:
            u = [[2] + [0] * (d - 1), [0, 1] + [0] * (d - 2)]
            for t in range(2, N):
                m = mulw(u[-1])
                u.append([m[k] - u[-2][k] for k in range(d)])
            pw = [[1] + [0] * (d - 1)]
            for i in range(1, 2 * d):
                pw.append(mulw(pw[-1]))
        self.u = np.array(u, dtype=np.int64)                         # u[t] = 2 cos(2 pi t / N)
        self.c = np.zeros((d, d, d), dtype=np.int64)
        for i in range(d):
            for j in range(d):
                self.c[i, j] = pw[i + j]
        w = 2 * np.cos(2 * np.pi / N)
        assert np.allclose(self.u @ (w ** np.arange(d)), 2 * np.cos(2 * np.pi * np.arange(N) / N))
        # the symmetry zeta -> zeta^3 of the field, as an array on the basis
        self.sigma = np.zeros((d, d), dtype=np.int64)
        if d > 1:
            img = np.zeros((1, d), dtype=np.int64); img[0, 0] = 1
            for i in range(d):
                self.sigma[i] = img[0]
                img = self.mul(img, self.u[3][None, :])
        else:
            self.sigma[0, 0] = 1
        self.real = [2 * np.cos(2 * np.pi * t / N) for t in range(1, N // 2, 2)] if d > 1 else [0.0]

    def mul(self, A, B):
        return np.einsum("ni,nj,ijk->nk", A, B, self.c)

    def conj(self, A):
        return A @ self.sigma

    def norm(self, A):
        out, x = A.copy(), A
        for _ in range(self.d - 1):
            x = self.conj(x)
            out = self.mul(out, x)
        assert not out[:, 1:].any()
        return out[:, 0]

    def const(self, x, n=1):
        out = np.zeros((n, self.d), dtype=np.int64)
        out[:, 0] = x
        return out


def settings(F):
    """the distinct triples (x_A, x_B, G) over the turns a_j, b_j, with the number of settings at each;
    x_A = sum sig_j (a_j + 1/a_j), x_B the same with b, G = sum s_j (g_j + 1/g_j)"""
    N, d = F.N, F.d
    rows, cnt = None, None
    a, b = [x.ravel() for x in np.meshgrid(np.arange(N), np.arange(N), indexing="ij")]
    for j in range(3):
        pj = np.concatenate([SJ[j] * F.u[a], SJ[j] * F.u[b], S[j] * F.u[(a - b) % N]], axis=1)
        pj, cj = np.unique(pj, axis=0, return_counts=True)
        if rows is None:
            rows, cnt = pj, cj.astype(np.int64)
        else:
            rows = (rows[:, None, :] + pj[None, :, :]).reshape(-1, 3 * d)
            cnt = (cnt[:, None] * cj[None, :]).ravel()
            rows, inv = np.unique(rows, axis=0, return_inverse=True)
            cnt = np.bincount(inv.ravel(), weights=cnt).astype(np.int64)
    uh, ch = np.unique(F.u, axis=0, return_counts=True)
    assert cnt.sum() * ch.sum() == N ** 7
    return rows[:, :d], rows[:, d:2 * d], rows[:, 2 * d:], cnt, uh, ch


def with_h(F, XA, XB, G, cnt, uh, ch):
    """e_1, e_2 and the number of settings, with the turn h included"""
    n = len(cnt)
    e1 = XA + XB
    base = F.mul(XA, XB) + G - F.const(K0, n)
    e1 = np.repeat(e1, len(uh), axis=0)
    e2 = (base[:, None, :] - uh[None, :, :]).reshape(-1, F.d)
    return e1, e2, (cnt[:, None] * ch[None, :]).ravel()


# ---- a. the level field -------------------------------------------------------------------------------------
def level_field(F, e1, e2):
    d = F.d
    Delta = np.unique(F.mul(e1, e1) - 4 * e2, axis=0)
    nf = pari.nfinit(MINPOLY[F.N])
    cache, primes = {}, {}

    def vector(row):
        key = tuple(int(x) for x in row)
        if key in cache:
            return cache[key]
        x = pari("+".join(f"({v})*w^{i}" for i, v in enumerate(key)))
        fa = pari.idealfactor(nf, x)
        odd = []
        for k in range(len(fa[0])):
            if int(fa[1][k]) % 2:
                pr = fa[0][k]
                odd.append((int(pr[0]), str(pr[1])))
        val = [sum(v * r ** i for i, v in enumerate(key)) for r in F.real]
        cache[key] = (frozenset(odd), tuple(v < 0 for v in val))
        return cache[key]

    nonzero = [row for row in Delta if row.any()]
    vecs = [vector(row) for row in nonzero]
    for odd, _ in vecs:
        for pr in odd:
            primes.setdefault(pr, None)
    order = {pr: k + d for k, pr in enumerate(sorted(primes, key=lambda pr: pr[0]))}   # rare large primes at the high bits

    def bits(v):
        odd, sg = v
        m = 0
        for k, neg in enumerate(sg):
            m |= int(neg) << k
        for pr in odd:
            m |= 1 << order[pr]
        return m

    masks = [bits(v) for v in vecs]
    basis = {}
    for m in masks:
        while m:
            top = m.bit_length() - 1
            if top in basis:
                m ^= basis[top]
            else:
                basis[top] = m
                break
    classes = {m for m in masks if m}
    # how the symmetries of the field move each class
    orbit = {}
    for row, m in zip(nonzero, masks):
        if m == 0 or m in orbit:
            continue
        seen, x = {m}, row[None, :]
        for _ in range(d - 1):
            x = F.conj(x)
            seen.add(bits(vector(x[0])))
        for mm in seen:
            orbit[mm] = len(seen)
    sizes = {}
    for m, s in orbit.items():
        sizes[s] = sizes.get(s, 0) + 1
    pieces = {s: n // s for s, n in sorted(sizes.items())}
    out = dict(distinct=len(Delta), squares=sum(1 for m in masks if m == 0), classes=len(classes), rank=len(basis),
               primes=len(primes), pieces=pieces, commuting=all(s == 1 for s in sizes))
    if d == 1:
        free = sorted({(1 if int(r[0]) > 0 else -1) * int(pari.core(abs(int(r[0])))) for r in nonzero} - {1})
        out["square_roots"] = free
        out["generators"] = sorted({pr[0] for pr in primes} | ({-1} if any(v[1][0] for v in vecs) else set()))
    return out


# ---- b. the walks that go all the way round ---------------------------------------------------------------------
def sum_of_powers(F, e1, e2, cnt):
    """the sum of P^8 over all settings as a polynomial in c, exactly, by four primes"""
    N, d = F.N, F.d
    qs = [x for x in range(2 ** 30, 2 ** 30 + 40000) if x % 16 == 1 and sp.isprime(x)][:4]
    res = []
    for q in qs:
        z = next(pow(x, (q - 1) // N, q) for x in range(2, 200) if pow(x, (q - 1) // 2, q) != 1)
        w = (z + pow(z, -1, q)) % q
        wp = np.array([pow(w, i, q) for i in range(d)], dtype=np.int64)
        a = (e1 % q) @ wp % q
        b = (e2 % q) @ wp % q
        cm = cnt % q
        ap, bp = [np.ones(len(a), dtype=np.int64)], [np.ones(len(a), dtype=np.int64)]
        for _ in range(R):
            ap.append(ap[-1] * a % q)
            bp.append(bp[-1] * b % q)
        coef = [0] * (2 * R + 1)
        for i in range(R + 1):
            for j in range(R + 1 - i):
                k = R - i - j
                m = int(np.sum(ap[j] * bp[k] % q * cm % q) % q)
                coef[2 * i + j] = (coef[2 * i + j] + (-1) ** j * factorial(R) // (factorial(i) * factorial(j) * factorial(k)) * m) % q
        res.append(coef)
    out = []
    Q = 1
    for q in qs:
        Q *= q
    for n in range(2 * R + 1):
        v = int(sp.ntheory.modular.crt(qs, [r[n] for r in res])[0])
        v = v - Q if v > Q // 2 else v
        assert v % N ** 7 == 0
        out.append(v // N ** 7)
    return out


# ---- c. the growth --------------------------------------------------------------------------------------------
def power_of_two(F, e1, e2, cnt, mu):
    c = mu + tc.C0
    n = len(cnt)
    P = F.const(c * c, n) - c * e1 + e2
    nm = F.norm(P)
    zero = nm == 0
    v = np.zeros(n, dtype=np.int64)
    x = np.abs(nm).copy()
    x[zero] = 1
    while True:
        even = (x % 2 == 0)
        if not even.any():
            break
        v[even] += 1
        x[even] //= 2
    tot = int((v * cnt)[~zero].sum())
    assert tot % F.d == 0
    return tot // F.d, int(cnt[zero].sum())


def one_gear(mu, plane, nmax=6):
    """the power of 2 in the product of P over one gear with N = 2^n teeth, the other turns at 1"""
    g, c = sp.symbols("g c")
    a = [g if k == plane else sp.Integer(1) for k in range(3)]
    P = sp.expand(tc.P_of(sp.Integer(1), a, [sp.Integer(1)] * 3, sp.Integer(mu + tc.C0)) * g)
    pol = sp.Poly(P, g)
    out = []
    for n in range(1, nmax + 1):
        r = pari.polresultant(pari(f"g^{2 ** n} - 1"), pari(str(pol.as_expr()).replace("**", "^")))
        out.append(None if r == 0 else int(pari.valuation(r, 2)))
    return out


# ---- d. the count modulo p ------------------------------------------------------------------------------------
@numba.njit(cache=True)
def brute_count(N, p, z, sj, s, k0):
    u = np.zeros(N, dtype=np.int64)
    zt, zi = 1, 1
    inv = 1
    for _ in range(p - 2):
        inv = inv * z % p
    for t in range(N):
        u[t] = (zt + zi) % p
        zt, zi = zt * z % p, zi * inv % p
    total = 0
    for a0 in range(N):
        for a2 in range(N):
            for a3 in range(N):
                xa = sj[0] * u[a0] + sj[1] * u[a2] + sj[2] * u[a3]
                for b0 in range(N):
                    for b2 in range(N):
                        for b3 in range(N):
                            xb = sj[0] * u[b0] + sj[1] * u[b2] + sj[2] * u[b3]
                            K = k0 - s[0] * u[(a0 - b0) % N] - s[1] * u[(a2 - b2) % N] - s[2] * u[(a3 - b3) % N]
                            for h in range(N):
                                for c in range(p):
                                    if ((c - xa) * (c - xb) - u[h] - K) % p == 0:
                                        total += 1
    return total


def check_count(F, e1, e2, cnt, p):
    N, d = F.N, F.d
    z = next(pow(x, (p - 1) // N, p) for x in range(2, p) if sp.n_order(pow(x, (p - 1) // N, p), p) == N)
    w = (z + pow(z, -1, p)) % p
    wp = np.array([pow(w, i, p) for i in range(d)], dtype=np.int64)
    Dl = (F.mul(e1, e1) - 4 * e2) % p @ wp % p
    leg = np.array([0] + [1 if pow(x, (p - 1) // 2, p) == 1 else -1 for x in range(1, p)])
    formula = int(np.sum(cnt * (1 + leg[Dl])))
    brute = int(brute_count(N, p, z, np.array(SJ), np.array(S), K0))
    return brute, formula


def main():
    T = np.load(os.path.join(HERE, "tooth_count_table.npy"))
    circle = [int(T[cp, R, R, R]) for cp in range(2 * R + 1)]
    result = {}
    masses = [2, 6, 8, 10, 12, 1, 3, 5]
    for N in (2, 4, 8, 16):
        t = time.time()
        F = Field(N)
        e1, e2, cnt = with_h(F, *settings(F))
        row = dict(settings=N ** 7, equations=len(cnt))
        row["field"] = level_field(F, e1, e2)
        f = row["field"]
        print(f"{N} teeth: {N ** 7} settings, {f['distinct']} distinct Delta ({f['squares']} of them squares, the levels "
              f"then lie in K_N); {f['classes']} classes modulo squares, rank {f['rank']}, from {f['primes']} primes")
        print(f"   the level field has degree 2^{f['rank']} over K_N (degree {F.d}); group order 2^{f['rank']} x {F.d}; "
              f"commuting: {f['commuting']}; pieces of the L-function by numbers per prime: {f['pieces']}")
        print(f"   the rank against the largest possible, the primes that occur and the signs: {f['rank']} of {f['primes']} + {F.d}")
        if "square_roots" in f:
            print(f"   the square roots: {f['square_roots']}")
        zs = sum_of_powers(F, e1, e2, cnt)
        diff = [n for n in range(2 * R + 1) if zs[n] != circle[n]]
        row["wrap"] = dict(sum=zs, first=max(diff) if diff else None, predicted=2 * R - N if N <= R else None,
                           extra=zs[max(diff)] - circle[max(diff)] if diff else 0)
        w = row["wrap"]
        print("   walks all the way round: the sum of P^8 over the settings "
              + (f"first differs from the circle at c^{w['first']} by {w['extra']}" if diff else "equals the circle")
              + (f"; predicted c^{w['predicted']} by {comb(R, N) * 12}" if N <= R else "; predicted equal"))
        row["power_of_two"] = {}
        for mu in masses:
            row["power_of_two"][str(mu)] = power_of_two(F, e1, e2, cnt, mu)
        print("   the power of 2 in the product of P over all settings (and the settings with P = 0, left out): "
              + ", ".join(f"m^2 = {mu}: {v[0]} ({v[1]})" for mu, v in row["power_of_two"].items()))
        print("   the same divided by N^6: " + ", ".join(f"m^2 = {mu}: {v[0] / N ** 6:.3f}" for mu, v in row["power_of_two"].items() if v[0]))
        if N in (4, 8):
            p = {4: 13, 8: 17}[N]
            row["count"] = check_count(F, e1, e2, cnt, p)
            print(f"   count modulo {p}: (setting, m^2) with a rotor solution, direct {row['count'][0]}, from the Deltas {row['count'][1]}")
        print(f"   ({time.time() - t:.0f} s)", flush=True)
        result[str(N)] = row
    print("one gear with 2, 4, .., 64 teeth, the other turns at 1: the power of 2 in the product of P over the teeth")
    result["one_gear"] = {}
    for mu in (6, 8, 10, 12, 1):
        for plane, name in ((0, "time and d"), (1, "space and d")):
            v = one_gear(mu, plane)
            steps = [v[k + 1] - v[k] for k in range(len(v) - 1)] if None not in v else None
            result["one_gear"][f"{mu},{name}"] = v
            print(f"   m^2 = {mu}, plane of {name}: {v}   steps {steps}")
    json.dump(result, open(os.path.join(HERE, "tooth_ladder.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
