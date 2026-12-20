"""A generator of cells of the table: products of one-block sums, counted and matched against the LMFDB.

    python3 cell_generator.py            the checks and the scan of every cell of weight 2 to 4 (about 2 minutes;
                                         the first run downloads the numbers of the forms from the LMFDB mirror)
    python3 cell_generator.py checks     the checks alone

The rule. A system is a list of blocks. Each block has its own variables and an action, and the blocks are tied by
one sum:  action(block 1) + ... + action(block k) = M.  With psi(a) = exp(2 pi i a / p), the count is

    count(M) = (1/p) sum over t of  E_1(t) ... E_k(t) psi(-t M),     E(t) = sum over the block of psi(t action).

The product of the sums E(t) is the cyclic convolution of the histograms of the blocks, so the count is exact and
takes whole numbers alone. A cell of the table is a list of blocks, written like a formula: K^4 is the 4D mesh.

The blocks (the elements).

    K    x + 1/x                                  one mesh direction; E(t) is the Kloosterman sum
    Q    z^2                                      one square direction (a frequency); E(t) is the Gauss sum
    Fn   x_1 + 1/x_1 + ... + x_n + 1/x_n,         the n eigenvalues of one face of SU(n), tr U + tr U^-1;
         x_1 ... x_n = 1                          F3 is the triangular net, F4 the body-centred cubic net
    fn   x_1 + ... + x_n, x_1 ... x_n = 1         the same with tr U alone
    Rn   (x_1 + ... + x_n)(1/x_1 + ... + 1/x_n)   one face of SU(n) with |tr U|^2; R4 is the face-centred cubic net
    S33  3 x 3 eigenvalues, every row and         the closed surface of three faces of SU(3), tr U + tr U^-1
         column of product 1

The weight of a block is its number of free variables, and the weight of a cell is the sum. A cell of weight w is
a family of varieties of dimension w - 1, and its cards are forms of weight w.

Sign and limit. For K alone the count at M is the number of x with x + 1/x = M: at p = 5 the values of x + 1/x for
x = 1, 2, 3, 4 are 2, 0, 0, 3, so the histogram is 2 at M = 0 and 1 at M = 2 and M = 3.

The scan. The cells are the lists of blocks of weight 2 to 4, with Q at most once: 32 cells. Each is counted
at the 32 primes from 11 to 151 and matched at the whole numbers M from -30 to 30. The result is written to
cell_generator.json.

The match. For each whole number M the count modulo p is compared with  c + e a_p(f)  for every form f of the
LMFDB of the weight of the cell, with one constant c and one sign e for all primes p from 11 to 151 that do not
divide the level. The sign may also follow a quadratic character, e = e_0 (d/p). For cells of weight 3 the count
is also compared with  c + e a_p(E)^2  for the curves E, which is the symmetric square of a curve.

The special values. A critical point of a cell is a list of critical points of its blocks, so a special value of
a cell is a sum of critical values of its blocks. The critical values of a block are the roots of one polynomial,
listed with the block, and a sum is kept when it is a whole number.

The degree. The closed walks of a cell are the constant terms of the powers of its action. The series of a cell
is the product of the series of its blocks, sum over j of c_j t^j / j!, which is the same product rule with exp
in place of psi. The degree of a cell is the lowest degree in j of a recurrence of its walk numbers. For a cell
with Q the numbers are C(2j, j) c_j, the expansion of the period of z^2 = M - action.
"""
import itertools
import json
import os
import sys

import numpy as np
from numba import njit
from sympy import primitive_root, primerange

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
PRIMES = [int(p) for p in primerange(11, 152)]
WINDOW = range(-30, 31)
DISCS = (1, -4, -3, 8, -8, 12, 5)

# name: weight, equation, the polynomial whose roots are the critical values (highest power first), meaning
def _poly(*roots, extra=(1,)):
    out = np.array([1])
    for r in roots:
        out = np.convolve(out, [1, -r])
    return tuple(int(x) for x in np.convolve(out, extra))


ELEMENTS = {
    "K": (1, "x + 1/x", _poly(2, -2), "one mesh direction"),
    "Q": (1, "z²", _poly(0), "one square direction"),
    "F3": (2, "three eigenvalues with product 1, Σ(x + 1/x)", _poly(6, -2, -3), "triangular net; one face of SU(3)"),
    "f3": (2, "three eigenvalues with product 1, Σx", (1, 0, 0, -27), "one face of SU(3), tr U alone"),
    "F4": (3, "four eigenvalues with product 1, Σ(x + 1/x)", _poly(8, 0, -8),
           "body-centred cubic net; one face of SU(4)"),
    "R4": (3, "(Σx)(Σ1/x), four eigenvalues", _poly(16, 4, 0), "face-centred cubic net; one face of SU(4), |tr U|²"),
    "f4": (3, "four eigenvalues with product 1, Σx", (1, 0, 0, 0, -256), "one face of SU(4), tr U alone"),
    "F5": (4, "five eigenvalues with product 1, Σ(x + 1/x)", _poly(10, 3, 2, -6, extra=(1, 5, -25)),
           "one face of SU(5)"),
    "R5": (4, "(Σx)(Σ1/x), five eigenvalues", _poly(25, 9, 1, 0), "one face of SU(5), |tr U|²"),
    "f5": (4, "five eigenvalues with product 1, Σx", (1, 0, 0, 0, 0, -3125), "one face of SU(5), tr U alone"),
    "S33": (4, "3 × 3 eigenvalues, rows and columns of product 1", _poly(18, 2, 0, -6, -9, extra=(1, 9, 27)),
            "closed surface of three faces of SU(3)"),
}
ORDER = list(ELEMENTS)


def cells(top=4):
    """every list of blocks of total weight 2 to top, with Q at most once"""
    out = []
    for k in range(1, top + 1):
        for combo in itertools.combinations_with_replacement(ORDER, k):
            w = sum(ELEMENTS[b][0] for b in combo)
            if 2 <= w <= top and combo.count("Q") <= 1:
                out.append(combo)
    return sorted(out, key=lambda c: (sum(ELEMENTS[b][0] for b in c), [ORDER.index(b) for b in c]))


def formula(cell):
    return " ".join(b if n == 1 else f"{b}^{n}" for b, n in ((b, cell.count(b)) for b in dict.fromkeys(cell)))


def special_values(cell):
    """{M: ways}: the whole numbers that are sums of critical values of the blocks, one value from each block,
    with the number of ways; lists that differ by the order of equal blocks are one way"""
    ways = {}
    for b in dict.fromkeys(cell):
        roots = [complex(r) for r in np.roots(ELEMENTS[b][2])]
        part = {}
        for combo in itertools.combinations_with_replacement(range(len(roots)), cell.count(b)):
            v = sum(roots[i] for i in combo)
            part.setdefault((round(v.real, 6), round(v.imag, 6)), 0)
            part[(round(v.real, 6), round(v.imag, 6))] += 1
        if not ways:
            ways = part
        else:
            new = {}
            for (a1, b1), n1 in ways.items():
                for (a2, b2), n2 in part.items():
                    key = (round(a1 + a2, 6), round(b1 + b2, 6))
                    new[key] = new.get(key, 0) + n1 * n2
            ways = new
    out = {}
    for (re, im), n in ways.items():
        if abs(im) < 1e-5 and abs(re - round(re)) < 1e-5:
            out[int(round(re))] = out.get(int(round(re)), 0) + n
    return dict(sorted(out.items()))


# ---------------------------------------------------------------- the histograms of the blocks, over Z/p

@njit(cache=True)
def hist_K(p):
    d = np.zeros(p, np.int64)
    inv = np.ones(p, np.int64)
    for x in range(1, p):
        y = 1
        for _ in range(p - 2):
            y = y * x % p
        inv[x] = y
        d[(x + y) % p] += 1
    return d


@njit(cache=True)
def hist_Q(p):
    d = np.zeros(p, np.int64)
    for z in range(p):
        d[z * z % p] += 1
    return d


@njit(cache=True)
def powers(p, g):
    m = p - 1
    pw = np.empty(m, np.int64)
    x = 1
    for e in range(m):
        pw[e] = x
        x = x * g % p
    return pw


@njit(cache=True)
def hist_tied(p, g, n, two):
    """n values with product 1; the action is the sum of x, or of x + 1/x. The pair (product, sum) is carried."""
    m = p - 1
    pw = powers(p, g)
    u = np.empty(m, np.int64)
    for e in range(m):
        u[e] = (pw[e] + (pw[(m - e) % m] if two else 0)) % p
    S = np.zeros((m, p), np.int64)
    S[0, 0] = 1
    for _ in range(n - 1):
        T = np.zeros((m, p), np.int64)
        for i in range(m):
            for s in range(p):
                v = S[i, s]
                if v:
                    for e in range(m):
                        T[(i + e) % m, (s + u[e]) % p] += v
        S = T
    d = np.zeros(p, np.int64)
    for i in range(m):
        e = (m - i) % m
        for s in range(p):
            d[(s + u[e]) % p] += S[i, s]
    return d


@njit(cache=True)
def hist_roots(p, n):
    """(x_1 + ... + x_n)(1/x_1 + ... + 1/x_n) with x_n = 1. The pair of sums is carried."""
    inv = np.ones(p, np.int64)
    for x in range(1, p):
        y = 1
        for _ in range(p - 2):
            y = y * x % p
        inv[x] = y
    S = np.zeros((p, p), np.int64)
    S[1, 1] = 1
    for _ in range(n - 1):
        T = np.zeros((p, p), np.int64)
        for a in range(p):
            for b in range(p):
                v = S[a, b]
                if v:
                    for x in range(1, p):
                        T[(a + x) % p, (b + inv[x]) % p] += v
        S = T
    d = np.zeros(p, np.int64)
    for a in range(p):
        for b in range(p):
            d[a * b % p] += S[a, b]
    return d


@njit(cache=True)
def hist_surface33(p, g):
    """columns (a_j, b_j, 1/(a_j b_j)), j = 1, 2, 3, with a_1 a_2 a_3 = b_1 b_2 b_3 = 1; four free variables"""
    m = p - 1
    pw = powers(p, g)
    u = np.empty(m, np.int64)
    for e in range(m):
        u[e] = (pw[e] + pw[(m - e) % m]) % p
    d = np.zeros(p, np.int64)
    for a1 in range(m):
        for b1 in range(m):
            s1 = u[a1] + u[b1] + u[(a1 + b1) % m]
            for a2 in range(m):
                a3 = (2 * m - a1 - a2) % m
                sa = s1 + u[a2] + u[a3]
                for b2 in range(m):
                    b3 = (2 * m - b1 - b2) % m
                    d[(sa + u[b2] + u[b3] + u[(a2 + b2) % m] + u[(a3 + b3) % m]) % p] += 1
    return d


def histogram(name, p):
    g = int(primitive_root(p))
    if name == "K":
        return hist_K(p)
    if name == "Q":
        return hist_Q(p)
    if name == "S33":
        return hist_surface33(p, g)
    if name[0] == "R":
        return hist_roots(p, int(name[1:]))
    return hist_tied(p, g, int(name[1:]), name[0] == "F")


def combine(hists, p):
    """the count for every M: the cyclic convolution of the histograms"""
    d = hists[0]
    for e in hists[1:]:
        full = np.convolve(d, e)
        d = full[:p].copy()
        d[:p - 1] += full[p:]
    return d


# ---------------------------------------------------------------- walk numbers and the degree of a cell

Q31 = 2 ** 31 - 1


@njit(cache=True)
def mul_trunc(a, b, q):
    N = len(a)
    c = np.zeros(N, np.int64)
    for i in range(N):
        if a[i]:
            for j in range(N - i):
                c[i + j] = (c[i + j] + a[i] * b[j]) % q
    return c


def factorials(N):
    fact = [1]
    for k in range(1, N + 1):
        fact.append(fact[-1] * k % Q31)
    return np.array(fact, np.int64), np.array([pow(f, Q31 - 2, Q31) for f in fact], np.int64)


def series(name, N, fact, inv):
    """c_j / j! modulo Q31 for j = 0 .. N, with c_j the closed walks of the block"""
    e = np.zeros(N + 1, np.int64)
    if name == "K":
        for k in range(N // 2 + 1):
            e[2 * k] = inv[k] * inv[k] % Q31
    elif name == "S33":
        from standard_model_surface import walks
        c = walks(N + 1, 3)
        for j in range(N + 1):
            e[j] = c[j] * inv[j] % Q31
    elif name[0] == "f":                                         # every eigenvalue is stepped equally often
        n = int(name[1:])
        for k in range(N // n + 1):
            e[n * k] = pow(int(inv[k]), n, Q31)
    elif name[0] == "R":                                         # c_j = sum of squares of the multinomials
        n = int(name[1:])
        B = inv[:N + 1] * inv[:N + 1] % Q31
        P = B.copy()
        for _ in range(n - 1):
            P = mul_trunc(P, B, Q31)
        e = P * fact[:N + 1] % Q31
    else:                                                        # walks of n directions that end at (r, ..., r)
        n = int(name[1:])
        for r in range(N // n + 1):
            a = np.zeros(N + 1, np.int64)
            for k in range((N - r) // 2 + 1):
                a[2 * k + r] = inv[k] * inv[k + r] % Q31
            P = a.copy()
            for _ in range(n - 1):
                P = mul_trunc(P, a, Q31)
            e = (e + (1 if r == 0 else 2) * P) % Q31
    return e


def walk_numbers(cell, N, fact, inv, cache):
    e = None
    for b in cell:
        if b == "Q":
            continue
        if b not in cache:
            cache[b] = series(b, N, fact, inv)
        e = cache[b] if e is None else mul_trunc(e, cache[b], Q31)
    c = e * fact[:N + 1] % Q31
    if "Q" in cell:
        for j in range(N + 1):
            c[j] = c[j] * (fact[2 * j] * inv[j] % Q31 * inv[j] % Q31) % Q31
    return c


def degree(c, top=9):
    """the lowest degree in j of a recurrence of the numbers c, and the fewest shifts at that degree"""
    from standard_model_surface import rank_kernels
    system, rank_mod = rank_kernels()
    kernel = lambda r, d: (r + 1) * (d + 1) - rank_mod(system(c, r, d, Q31), Q31)
    for d in range(1, top + 1):
        hi = (len(c) - 12) // (d + 2) - 1
        if kernel(hi, d) == 0:
            continue
        lo = 1
        while lo < hi:
            mid = (lo + hi) // 2
            lo, hi = (lo, mid) if kernel(mid, d) else (mid + 1, hi)
        return d, lo
    return None, None


def constant_terms(name, J):
    """the constant terms of the powers of the action of a block, by multiplying out"""
    if name == "K":
        terms = [(1,), (-1,)]
    elif name == "S33":                                          # the variables a1, b1, a2, b2
        half = [(1, 0, 0, 0), (0, 1, 0, 0), (-1, -1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (0, 0, -1, -1),
                (-1, 0, -1, 0), (0, -1, 0, -1), (1, 1, 1, 1)]
        terms = half + [tuple(-x for x in t) for t in half]
    elif name[0] == "R":
        n = int(name[1:])
        unit = [tuple(int(i == k) for i in range(n - 1)) for k in range(n - 1)] + [(0,) * (n - 1)]
        terms = [tuple(a - b for a, b in zip(u, v)) for u in unit for v in unit]
    else:
        n = int(name[1:])
        terms = [tuple(int(i == k) for i in range(n - 1)) for k in range(n - 1)] + [(-1,) * (n - 1)]
        if name[0] == "F":
            terms = terms + [tuple(-x for x in t) for t in terms]
    zero = (0,) * len(terms[0])
    poly, out = {zero: 1}, [1]
    for _ in range(J):
        new = {}
        for mono, coef in poly.items():
            for t in terms:
                key = tuple(a + b for a, b in zip(mono, t))
                new[key] = new.get(key, 0) + coef
        poly = new
        out.append(poly.get(zero, 0))
    return out


# ---------------------------------------------------------------- the critical values of a block over Z/p

@njit(cache=True)
def critical_tied(p, g, n, two):
    """the critical points have x_i - 1/x_i equal for all i (two-sided), or all x_i equal (one-sided)"""
    m = p - 1
    pw = powers(p, g)
    w = np.empty(m, np.int64)
    u = np.empty(m, np.int64)
    for e in range(m):
        xi = pw[(m - e) % m]
        w[e] = (pw[e] - xi) % p if two else pw[e]
        u[e] = (pw[e] + xi) % p if two else pw[e]
    out = np.zeros(p, np.bool_)
    idx = np.zeros(n - 1, np.int64)
    for _ in range(m ** (n - 1)):
        s = 0
        for i in range(n - 1):
            s += idx[i]
        last = (m - s % m) % m
        ok = True
        for i in range(n - 1):
            if w[idx[i]] != w[last]:
                ok = False
                break
        if ok:
            v = u[last]
            for i in range(n - 1):
                v += u[idx[i]]
            out[v % p] = True
        k = 0
        while k < n - 1:
            idx[k] += 1
            if idx[k] < m:
                break
            idx[k] = 0
            k += 1
    return out


@njit(cache=True)
def critical_roots(p, n):
    """with S the sum of the x and T the sum of the 1/x, the critical points have x_i^2 T = S for all i"""
    inv = np.ones(p, np.int64)
    for x in range(1, p):
        y = 1
        for _ in range(p - 2):
            y = y * x % p
        inv[x] = y
    out = np.zeros(p, np.bool_)
    idx = np.ones(n - 1, np.int64)
    for _ in range((p - 1) ** (n - 1)):
        S, T = 1, 1
        for i in range(n - 1):
            S += idx[i]
            T += inv[idx[i]]
        S %= p
        T %= p
        ok = True
        for i in range(n - 1):
            if idx[i] * idx[i] % p * T % p != S:
                ok = False
                break
        if ok:
            out[S * T % p] = True
        k = 0
        while k < n - 1:
            idx[k] += 1
            if idx[k] < p:
                break
            idx[k] = 1
            k += 1
    return out


@njit(cache=True)
def critical_surface33(p, g):
    """with w = x - 1/x, the critical points have w_ij = r_i + c_j: four conditions on the 3 x 3 array"""
    m = p - 1
    pw = powers(p, g)
    w = np.empty(m, np.int64)
    u = np.empty(m, np.int64)
    for e in range(m):
        xi = pw[(m - e) % m]
        w[e] = (pw[e] - xi) % p
        u[e] = (pw[e] + xi) % p
    out = np.zeros(p, np.bool_)
    for a1 in range(m):
        for b1 in range(m):
            c1 = (2 * m - a1 - b1) % m
            for a2 in range(m):
                a3 = (2 * m - a1 - a2) % m
                for b2 in range(m):
                    if (w[b2] - w[b1] - w[a2] + w[a1]) % p:
                        continue
                    b3 = (2 * m - b1 - b2) % m
                    if (w[b3] - w[b1] - w[a3] + w[a1]) % p:
                        continue
                    c2 = (2 * m - a2 - b2) % m
                    c3 = (2 * m - a3 - b3) % m
                    if (w[c2] - w[c1] - w[a2] + w[a1]) % p or (w[c3] - w[c1] - w[a3] + w[a1]) % p:
                        continue
                    out[(u[a1] + u[b1] + u[c1] + u[a2] + u[b2] + u[c2] + u[a3] + u[b3] + u[c3]) % p] = True
    return out


def critical_values(name, p):
    g = int(primitive_root(p))
    if name == "K":
        return {2, p - 2}
    if name == "Q":
        return {0}
    if name == "S33":
        out = critical_surface33(p, g)
    elif name[0] == "R":
        out = critical_roots(p, int(name[1:]))
    else:
        out = critical_tied(p, g, int(name[1:]), name[0] == "F")
    return {int(v) for v in np.nonzero(out)[0]}


# ---------------------------------------------------------------- the checks

def brute(name, p):
    """the histogram of a block by plain enumeration"""
    inv = [0] + [pow(x, p - 2, p) for x in range(1, p)]
    d = [0] * p
    if name == "K":
        for x in range(1, p):
            d[(x + inv[x]) % p] += 1
    elif name == "Q":
        for z in range(p):
            d[z * z % p] += 1
    elif name == "S33":
        for a1, b1, a2, b2 in itertools.product(range(1, p), repeat=4):
            a3, b3 = inv[a1 * a2 % p], inv[b1 * b2 % p]
            rows = [(a1, a2, a3), (b1, b2, b3), tuple(inv[a * b % p] for a, b in ((a1, b1), (a2, b2), (a3, b3)))]
            d[sum(x + inv[x] for row in rows for x in row) % p] += 1
    elif name[0] == "R":
        n = int(name[1:])
        for xs in itertools.product(range(1, p), repeat=n - 1):
            xs = xs + (1,)
            d[sum(xs) * sum(inv[x] for x in xs) % p] += 1
    else:
        n = int(name[1:])
        for xs in itertools.product(range(1, p), repeat=n - 1):
            last = 1
            for x in xs:
                last = last * x % p
            xs = xs + (inv[last],)
            d[(sum(xs) + (sum(inv[x] for x in xs) if name[0] == "F" else 0)) % p] += 1
    return d


def checks():
    print("1. The histograms of the blocks against plain enumeration, p = 5, 7, 11")
    ok = tried = 0
    for name in ORDER:
        for p in (5, 7, 11):
            a, b = [int(x) for x in histogram(name, p)], brute(name, p)
            ok += sum(x == y for x, y in zip(a, b))
            tried += p
    print(f"   {ok} of {tried} values of M, over {len(ORDER)} blocks")
    print(f"   K at p = 5: {[int(x) for x in hist_K(5)]}  (2 at M = 0, 1 at M = 2 and M = 3)")
    print("2. The product rule for a cell against plain enumeration of all its variables, p = 5, 7")
    ok = tried = 0
    for cell in (("K", "K", "F3"), ("K", "Q", "f3"), ("K", "R4"), ("F3", "f3"), ("K", "K", "K", "Q")):
        for p in (5, 7):
            lists = [[m for m, n in enumerate(brute(b, p)) for _ in range(n)] for b in cell]
            direct = [0] * p
            for vals in itertools.product(*lists):
                direct[sum(vals) % p] += 1
            rule = combine([histogram(b, p) for b in cell], p)
            ok += sum(int(x) == y for x, y in zip(rule, direct))
            tried += p
    print(f"   {ok} of {tried} values of M, over 5 cells")
    print("3. The same rule with the sums E(t): count(M) = (1/p) sum over t of the product of E(t) psi(-t M)")
    ok = tried = 0
    for cell in (("K", "K", "K", "K"), ("K", "F3"), ("Q", "f4"), ("S33",)):
        for p in (7, 13):
            hs = [histogram(b, p) for b in cell]
            w = np.exp(2j * np.pi * np.outer(np.arange(p), np.arange(p)) / p)
            E = np.prod([w @ h for h in hs], axis=0)
            fourier = np.rint((np.conj(w) @ E).real / p).astype(np.int64)
            ok += int((fourier == combine(hs, p)).sum())
            tried += p
    print(f"   {ok} of {tried} values of M, over 4 cells")
    print("4. The walk numbers of the blocks against the constant terms of the powers of the action, j = 0 to 6")
    fact, inv = factorials(40)
    ok = tried = 0
    for name in ORDER:
        if name == "Q":
            continue
        c = series(name, 12, fact, inv) * fact[:13] % Q31
        direct = constant_terms(name, 6)
        ok += sum(int(c[j]) == direct[j] % Q31 for j in range(7))
        tried += 7
        if name in ("K", "F3", "R4", "S33"):
            print(f"   {name}: {direct}")
    print(f"   {ok} of {tried} numbers, over {len(ORDER) - 1} blocks")
    print("5. The critical values of the blocks over Z/p by enumeration against the roots of the listed polynomial")
    inside = whole = tried = seen = others = 0
    for name in ORDER:
        poly = ELEMENTS[name][2]
        exact = {int(round(r.real)) for r in np.roots(poly) if abs(r.imag) < 1e-6 and abs(r.real - round(r.real)) < 1e-6}
        rest = set()
        for p in (61, 181):
            roots = {M for M in range(p) if sum(c * pow(M, len(poly) - 1 - i, p) for i, c in enumerate(poly)) % p == 0}
            found = critical_values(name, p)
            inside += found <= roots
            whole += {M % p for M in exact} <= found
            tried += 1
            rest.add(len(found - {M % p for M in exact}) == len(roots - {M % p for M in exact}))
        others += len(poly) - 1 > len(exact)
        seen += len(poly) - 1 > len(exact) and True in rest
    print(f"   every value found is a root: {inside} of {tried} sets; every whole-number root is found: {whole} of"
          f" {tried} sets (p = 61 and 181)")
    print(f"   blocks with roots that are not whole numbers: {others}; all of those roots found at one of the two"
          f" primes: {seen} of {others}")


# ---------------------------------------------------------------- the forms of the LMFDB

def tables():
    """for weights 2, 3, 4: labels, levels and a_p at PRIMES of the forms with whole-number coefficients"""
    path = os.path.join(ROOT, "data", "lmfdb", "newform_traces.npz")
    if os.path.exists(path):
        z = np.load(path, allow_pickle=False)
        if list(z["primes"]) == PRIMES:
            return {w: (list(z[f"label{w}"]), z[f"level{w}"], z[f"a{w}"]) for w in (2, 3, 4)}
    sys.path.insert(0, ROOT)
    import psycopg2
    from route.identify import MIRROR
    cur = psycopg2.connect(**MIRROR).cursor()
    cols = ", ".join(f"traces[{p}]" for p in PRIMES)
    out, save = {}, {"primes": np.array(PRIMES)}
    for w, order, top in ((2, 1, 10000), (3, 2, 10 ** 6), (4, 1, 10 ** 6)):
        cur.execute(f"select label, level, {cols} from mf_newforms"
                    " where weight = %s and dim = 1 and char_order = %s and level <= %s order by level, label",
                    (w, order, top))
        rows = cur.fetchall()
        out[w] = ([r[0] for r in rows], np.array([int(r[1]) for r in rows]),
                  np.array([[int(x) for x in r[2:]] for r in rows], dtype=np.int64))
        save[f"label{w}"], save[f"level{w}"], save[f"a{w}"] = np.array(out[w][0]), out[w][1], out[w][2]
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez_compressed(path, **save)
    return out


def kronecker(d, p):
    r = pow(d % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def matcher(table, square=False):
    labels, level, a = table
    P = np.array(PRIMES)
    good = level[:, None] % P[None, :] != 0
    last = len(PRIMES) - 1 - np.argmax(good[:, ::-1], axis=1)
    V = a * a if square else a
    rows = np.arange(len(labels))
    enough = good.sum(1) >= 20
    signs = {d: np.array([kronecker(d, p) for p in PRIMES]) for d in DISCS}
    Vlast, Plast = V[rows, last], P[last]

    def find(r, discs=DISCS):
        """every (label, level, c, e_0, d, primes) with r_p = c + e_0 (d/p) V_p modulo p at every good prime"""
        hits = []
        for d in discs:
            for e0 in (1, -1):
                sg = e0 * signs[d]
                c = (r[last] - sg[last] * Vlast) % Plast
                c = np.where(c > Plast // 2, c - Plast, c)
                ok = enough & (np.abs(c) <= 40)
                for j in (2, 7, 12, 17, 22):                     # five primes first, then all of them
                    ok &= ~good[:, j] | ((r[j] - sg[j] * V[:, j] - c) % P[j] == 0)
                idx = np.nonzero(ok)[0]
                if len(idx):
                    D = (r[None, :] - sg[None, :] * V[idx] - c[idx, None]) % P[None, :]
                    for i in idx[((D == 0) | ~good[idx]).all(1)]:
                        hits.append((labels[i], int(level[i]), int(c[i]), e0, d, int(good[i].sum())))
        return hits
    return find


# ---------------------------------------------------------------- the scan

# forms named in NOTES.md before this scan, outside the deck
NOTED = {"114.4.a.d", "22.4.a.c", "54.4.a.d", "33.4.a.b", "27.4.a.a", "27.3.b.a", "25.4.a.b", "200.4.a.f", "36.4.a.a",
         "16.4.a.a", "128.4.a.b", "72.4.a.b", "864.4.a.a", "32.4.a.a", "9.4.a.a", "144.4.a.f", "216.4.a.c", "108.4.a.a"}

# cards known before the scan: the 4D mesh (mining/cga-5d), the square net (README), the gluon surface and the
# quintic family (NOTES.md), and the value M = -7 of R5 (Candelas, de la Ossa, Elmi and van Straten, 2019)
KNOWN = {("K^2", 5): "15.2.a.a", ("K^4", 8): "6.4.a.a", ("K^4", 4): "12.4.a.a", ("K^4", -4): "12.4.a.a",
         ("K^4", 0): "8.4.a.a", ("S33", 18): "114.4.a.d", ("S33", 2): "22.4.a.c", ("S33", -6): "54.4.a.d",
         ("S33", -9): "33.4.a.b", ("f5", 5): "25.4.a.b", ("R5", -7): "14.4.a.a"}


def deck_labels():
    cards = json.load(open(os.path.join(ROOT, "mining", "cards.json")))
    out = set()
    for c in cards:
        lab = c.get("lmfdb")
        if lab:
            out.add(lab)
            if len(lab.split(".")) == 2:                       # a curve N.x is the form N.2.a.x
                n, x = lab.split(".")
                out.add(f"{n}.2.a.{x}")
    return out


def scan(top=4, terms=600):
    T = tables()
    find = {2: matcher(T[2]), 3: matcher(T[3]), 4: matcher(T[4])}
    find_square = matcher(T[2], square=True)
    deck = deck_labels()
    blocks = {b: {p: histogram(b, p) for p in PRIMES} for b in ORDER}
    fact, inv = factorials(2 * terms)
    cache, result = {}, []
    for cell in cells(top):
        w = sum(ELEMENTS[b][0] for b in cell)
        counts = {p: combine([blocks[b][p] for b in cell], p) for p in PRIMES}
        special = special_values(cell)
        deg, shifts = degree(walk_numbers(cell, terms, fact, inv, cache))
        found = {}
        for M in WINDOW:
            r = np.array([int(counts[p][M % p]) % p for p in PRIMES])
            hits = find[w](r, DISCS if w > 2 else (1,))
            kind = "form"
            if not hits and w == 3:
                hits, kind = find_square(r), "square"
            if hits:
                best = min(hits, key=lambda h: (h[4] != 1, h[1], h[0]))
                where = "deck" if best[0] in deck else "notes" if best[0] in NOTED else "new"
                found[M] = dict(label=best[0], level=best[1], constant=best[2], sign=best[3], character=best[4],
                                primes=best[5], kind=kind, where=where)
        result.append(dict(cell=formula(cell), blocks=list(cell), weight=w, degree=deg, shifts=shifts,
                           special={str(M): n for M, n in special.items()},
                           found={str(M): v for M, v in found.items()}))
        print(f"{formula(cell):9s} weight {w}, degree {deg} ({shifts} shifts), special values"
              f" {', '.join(str(M) + ('' if n == 1 else f' ({n} ways)') for M, n in special.items())}")
        if w == 2:
            low = sorted(found.items(), key=lambda kv: kv[1]["level"])[:4]
            print(f"      a curve at {len(found)} of {len(WINDOW)} values of M; the lowest levels: "
                  + ", ".join(f"{v['label']} at M = {M}" for M, v in low))
            continue
        for M, v in found.items():
            tag = "" if v["kind"] == "form" else "  symmetric square of the curve"
            tw = "" if v["character"] == 1 else f"  twisted by ({v['character']}/p)"
            print(f"      M = {M:4d}{'*' if M in special else ' '} {v['label']:11s} {v['where']:5s} "
                  f"{v['primes']} primes{tw}{tag}")
    json.dump(dict(primes=PRIMES, window=[WINDOW[0], WINDOW[-1]], terms=terms, cells=result),
              open(os.path.join(HERE, "cell_generator.json"), "w"), indent=1)
    return result


def summary(result):
    print("\nSummary")
    by = {r["cell"]: r for r in result}
    ok = sum(by[c]["found"].get(str(M), {}).get("label") == lab for (c, M), lab in KNOWN.items())
    print(f"   cards known before the scan and named again by it: {ok} of {len(KNOWN)}")
    mixed = lambda r: len(set(r["blocks"]) - {"Q"}) > 1          # two or more kinds of block besides Q
    plain = [r for r in result if not mixed(r)]
    mix = [r for r in result if mixed(r)]
    print(f"   cells of one kind of block, with or without Q: degree equal to weight at "
          f"{sum(r['degree'] == r['weight'] for r in plain)} of {len(plain)}")
    print(f"   cells of two kinds of block: degree above weight at {sum(r['degree'] > r['weight'] for r in mix)} of"
          f" {len(mix)}; the degrees: {sorted((r['weight'], r['degree']) for r in mix)}")
    pairs = [(M, (M // 2) ** 2) for M in (0, 4, 8)]
    same = sum(by["K^4"]["found"][str(a)]["label"] == by["Q R4"]["found"].get(str(b), {}).get("label") for a, b in pairs)
    print(f"   the card of K^4 at M equals the card of Q R4 at (M/2)^2: {same} of {len(pairs)} (M = 0, 4, 8)")
    seen = {}
    for r in result:
        if r["weight"] == 4:
            for M, v in r["found"].items():
                seen.setdefault(v["label"], []).append(f"{r['cell']} at {M}")
    for lab, where in sorted(seen.items(), key=lambda kv: -len({w.split(' at ')[0] for w in kv[1]})):
        if len({w.split(" at ")[0] for w in where}) > 1:
            print(f"   {lab} in more than one cell: {'; '.join(where)}")
    for w in (2, 3, 4):
        rows = [r for r in result if r["weight"] == w]
        forms = {}
        for r in rows:
            for v in r["found"].values():
                if v["kind"] == "form":
                    forms.setdefault(v["label"], v["where"])
        where = [list(forms.values()).count(k) for k in ("deck", "notes", "new")]
        print(f"   weight {w}: {len(rows)} cells, {sum(bool(r['found']) for r in rows)} with a card; forms named "
              f"{len(forms)}: {where[0]} in the deck, {where[1]} in the notes, {where[2]} new to the repository")
    w4 = [r for r in result if r["weight"] == 4]
    low = [r for r in w4 if r["degree"] == 4]
    high = [r for r in w4 if r["degree"] != 4]
    inside = lambda r: [int(M) for M in r["special"] if int(M) in WINDOW]
    a = sum(str(M) in r["found"] for r in low for M in inside(r))
    b = sum(len(inside(r)) for r in low)
    print(f"   weight 4, degree 4 ({len(low)} cells): a card at {a} of {b} special values;"
          f" cards away from special values: {sum(M not in r['special'] for r in low for M in r['found'])}")
    single = sum(str(M) in r["found"] for r in high for M in inside(r) if r["special"][str(M)] == 1)
    singles = sum(r["special"][str(M)] == 1 for r in high for M in inside(r))
    double = sum(str(M) in r["found"] for r in high for M in inside(r) if r["special"][str(M)] > 1)
    doubles = sum(r["special"][str(M)] > 1 for r in high for M in inside(r))
    print(f"   weight 4, degree above 4 ({len(high)} cells): a card at {single} of {singles} special values reached"
          f" in one way and at {double} of {doubles} reached in two ways;"
          f" cards away from special values: {sum(M not in r['special'] for r in high for M in r['found'])}")


if __name__ == "__main__":
    checks()
    if len(sys.argv) < 2 or sys.argv[1] != "checks":
        summary(scan())
