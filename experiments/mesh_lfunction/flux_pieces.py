"""The pieces of the L-function of the 4D mesh with q = -1 on one plane: the Frobenius polynomial itself.

Where the numbers come from. The equation is  P_N(E) = w1 + w2  with  E = M - u3 - u4  (flux_plane.py). Along the
line of E it is a product of two curves of the square net: u3 + u4 = M - E and w1 + w2 = P_N(E). Write a_q(t) for
the number of the curve u + u' = t over the field of q elements: a_q(t) = q - 3 - c2(t), where c2(t) counts the
pairs with u + u' = t (the curve has four more points at infinity). At t = 4 and -4 the curve has a double point
and the same formula gives +1 or -1; at t = 0 it is two lines and a_q(0) = 1.

The sum over the line,

    T_q(M) = sum over E of a_q(M - E) a_q(P_N(E))  +  (1 + q) at infinity,

with the factor (1 + q) also at each E where both curves are singular, is minus the sum of the k-th powers of the
numbers of the system at the prime p (q = p^k). The count of those numbers is 2n - 8, with n the number of
singular points on the line including infinity: 10 at a general M for N = 2, and 8 or 6 at a special value.
(Lefschetz's formula for the two curves multiplied together along the line; each number has absolute value
p^(3/2), and the numbers come in pairs with product p^3.)

From T_q for q = p, p^2, .. the polynomial with those numbers as roots follows, and its factors over the rational
numbers are the pieces. A quadratic factor 1 - a T + p^3 T^2 is a card with a_p = a.

Check. N = 1 is the plain mesh: at M = 4 the count gives 2 numbers, and they must be those of 12.4.a.a.

Run:  python3 flux_pieces.py          (about 10 minutes)
"""
import json
import os
import sys

import cypari
import numpy as np
from numba import njit

import cell_generator as cg

HERE = os.path.dirname(os.path.abspath(__file__))
pari = cypari.pari
pari.allocatemem(2 ** 27, 2 ** 30, silent=True)
POLY = {1: [1, 0], 2: [1, 0, -4], 3: [1, 0, -6, 0], 4: [1, 0, -8, 0, 4]}        # P_N, highest power first


def field(p, k):
    """an irreducible polynomial of degree k modulo p (low power first, monic) and a generator of the field"""
    if k == 1:
        return np.array([0, 1], np.int64), np.array([int(pari.lift(pari.znprimroot(p)))], np.int64)
    f, g = pari("(p, k) -> my(f = ffinit(p, k, 'x), a = ffgen(f, 'x), g = ffprimroot(a));"
                " [Vecrev(lift(f)), Vecrev(g.pol)]")(p, k)
    g = [int(c) for c in g] + [0] * k
    return np.array([int(c) for c in f], np.int64), np.array(g[:k], np.int64)


@njit(cache=True)
def powers(p, k, f, g, q):
    """exp[i] = the code of g^i, the code of an element being its digits in base p"""
    exp = np.zeros(q - 1, np.int64)
    cur = np.zeros(k, np.int64)
    cur[0] = 1
    tmp = np.zeros(2 * k + 1, np.int64)
    for i in range(q - 1):
        code = 0
        for j in range(k - 1, -1, -1):
            code = code * p + cur[j]
        exp[i] = code
        tmp[:] = 0
        for a in range(k):
            if cur[a]:
                for b in range(k):
                    tmp[a + b] = (tmp[a + b] + cur[a] * g[b]) % p
        for d in range(2 * k - 2, k - 1, -1):
            c = tmp[d]
            if c:
                for j in range(k + 1):
                    tmp[d - k + j] = (tmp[d - k + j] - c * f[j]) % p
        for j in range(k):
            cur[j] = tmp[j]
    return exp


@njit(cache=True)
def addc(a, b, p, k):
    r, m = 0, 1
    for j in range(k):
        r += ((a % p + b % p) % p) * m
        a //= p
        b //= p
        m *= p
    return r


@njit(cache=True)
def subc(a, b, p, k):
    r, m = 0, 1
    for j in range(k):
        r += ((a % p - b % p) % p) * m
        a //= p
        b //= p
        m *= p
    return r


@njit(cache=True)
def histogram(exp, p, k, q):
    h = np.zeros(q, np.float64)
    for i in range(q - 1):
        h[addc(exp[i], exp[(q - 1 - i) % (q - 1)], p, k)] += 1
    return h


@njit(cache=True)
def line_sum(a, exp, log, p, k, q, M, coef):
    """T_q(M) without the term at infinity; M is a code, coef the whole-number coefficients of P_N"""
    four, minus = 4 % p, (p - 4) % p
    T = 0
    for E in range(q):
        t = subc(M, E, p, k)
        s = 0
        for c in coef:
            if s and E:
                s = exp[(log[s] + log[E]) % (q - 1)]
            else:
                s = 0
            s = addc(s, c % p, p, k)
        term = a[t] * a[s]
        if (t == 0 or t == four or t == minus) and (s == 0 or s == four or s == minus):
            term *= 1 + q
        T += term
    return T


def tables(p, k):
    q = p ** k
    f, g = field(p, k)
    exp = powers(p, k, f, g, q)
    assert len(set(exp[:min(q - 1, 5000)].tolist())) == min(q - 1, 5000)
    log = np.full(q, -1, np.int64)
    log[exp] = np.arange(q - 1)
    h = histogram(exp, p, k, q).reshape((p,) * k)
    c2 = np.rint(np.fft.ifftn(np.fft.fftn(h) ** 2).real).astype(np.int64).reshape(q)
    assert c2.sum() == (q - 1) ** 2
    a = q - 3 - c2
    a[0] = 1
    return q, exp, log, a, f


def root_code(d, p, k, exp, log, q, which):
    """the code of a square root of the whole number d in the field of q elements (which = 0 or 1)"""
    i = int(log[d % p])
    assert i % 2 == 0, "no square root in this field"
    r = int(exp[i // 2])
    return r if which == 0 else int(subc(0, r, p, k))


def traces(N, M, p, K, cache):
    """T_q(M) for q = p, .., p^K.  M is a whole number or (a, b, d, which) for a + b sqrt(d)"""
    out = []
    coef = np.array(POLY[N], np.int64)
    for k in range(1, K + 1):
        if (p, k) not in cache:
            cache[(p, k)] = tables(p, k)
        q, exp, log, a, f = cache[(p, k)]
        if isinstance(M, tuple):
            a0, b0, d, which = M
            r = root_code(d, p, k, exp, log, q, which)
            m = a0 % p
            for _ in range(abs(b0)):
                m = int(addc(m, r, p, k)) if b0 > 0 else int(subc(m, r, p, k))
        else:
            m = M % p
        out.append(int(line_sum(a, exp, log, p, k, q, m, coef)) + 1 + q)
    return out


def polynomial(T, p, rank):
    """the polynomial prod (1 - alpha x) of degree `rank` from the power sums -T_q, completed by alpha -> p^3/alpha;
    the sign of the completion is the one that puts every root at absolute value p^(-3/2)"""
    half = rank // 2
    s = [-t for t in T[:half]]
    c = [1]
    for j in range(1, half + 1):                            # Newton: j c_j = -sum_{i=1..j} s_i c_(j-i)
        c.append(-sum(s[i - 1] * c[j - i] for i in range(1, j + 1)) // j)
        assert -sum(s[i - 1] * c[j - i] for i in range(1, j + 1)) % j == 0
    for sign in (1, -1):
        full = c + [sign * p ** (3 * (j - half)) * c[rank - j] for j in range(half + 1, rank + 1)]
        pol = pari("Polrev")(full)
        roots = pari.polroots(pol)
        if all(abs(abs(complex(r)) - p ** -1.5) < 1e-6 * p ** -1.5 for r in roots):
            return full, sign
    return None, 0


def pieces(full):
    """the factors over the rational numbers, as lists of coefficients (constant term first)"""
    fac = pari.factor(pari("Polrev")(full))
    out = []
    for i in range(int(pari.matsize(fac)[0])):
        f = [int(x) for x in pari.Vecrev(fac[i, 0])]
        if f[0] < 0:
            f = [-x for x in f]
        out.extend([f] * int(fac[i, 1]))
    return sorted(out, key=lambda f: (len(f), f))


def main():
    primes = [11, 13, 17, 19, 23, 29, 31]
    cache = {}
    T4 = cg.tables()[4]
    known = {lab: dict(zip(cg.PRIMES, row)) for lab, row in zip(T4[0], T4[2])}
    result = {}
    cases = [(1, 4, 2, "the check: 12.4.a.a"), (1, 8, 4, "the top of the plain mesh"),
             (2, 2, 6, ""), (2, 0, 8, ""), (2, 4, 8, ""), (2, 6, 8, ""),
             (2, (0, 1, 8, 0), 8, "M = 2 sqrt 2"), (2, (4, 1, 8, 0), 8, "the top: M = 4 + 2 sqrt 2"),
             (2, (4, 1, 8, 1), 8, "M = 4 - 2 sqrt 2")]
    for N, M, rank, note in cases:
        name = f"N = {N}, M = {M}" + (f"  ({note})" if note else "")
        print(name + f": {rank} numbers per prime", flush=True)
        rows = {}
        for p in primes:
            if isinstance(M, tuple) and cg.kronecker(M[2], p) != 1:
                continue
            T = traces(N, M, p, rank // 2, cache)
            full, sign = polynomial(T, p, rank)
            if full is None:
                print(f"   p = {p}: T = {T}: no polynomial with roots of the right size")
                rows[p] = dict(T=T, polynomial=None)
                continue
            fs = pieces(full)
            rows[p] = dict(T=T, polynomial=full, sign=sign, factors=fs)
            print(f"   p = {p}: T_p = {T[0]}; factors of degree {[len(f) - 1 for f in fs]}: "
                  + "  ".join("(" + ", ".join(str(x) for x in f) + ")" for f in fs if len(f) <= 5), flush=True)
        result[name] = rows
        if N == 1 and M == 4:
            ok = sum(1 for p in primes if rows[p]["polynomial"] and -rows[p]["T"][0] == known["12.4.a.a"][p])
            print(f"   the numbers are those of 12.4.a.a at {ok} of {len(primes)} primes")
    json.dump(result, open(os.path.join(HERE, "flux_pieces.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
