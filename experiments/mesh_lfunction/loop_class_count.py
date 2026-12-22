"""One loop of SU(3) counted by its residue: the count is a sum over the characters of the permutations of the three
eigenvalues, read at Frobenius. What SU(3) has that SU(2) does not.

Frame (user, 22 December 2026): a gauge loop is a residue, an element of the group; the reasoning is done on the
variety with Frobenius and characters. No mesh and no continuum.

The object. One loop returns an element U of the group. What survives a change of frame is its class, which for
SU(3) is the pair (a, b) = (tr U, tr U^-1), the coefficients of the equation of its eigenvalues

    x^3 - a x^2 + b x - 1 = 0          (SU(2):  x^2 - s x + 1 = 0,  s = tr U).

Modulo p the group is SL(n, F_p), and N(class) is the number of elements with that class.

Frobenius acts on the eigenvalues of a class: it permutes the roots of the equation. For two roots it swaps them or
not, a sign. For three roots it is a permutation of three things, and those permutations do not commute.

What is checked.
 1. SU(2), by enumeration:  N(s) = p^2 + p * sgn,  sgn = +1 if the roots are in F_p, -1 if Frobenius swaps them, 0 if
    they coincide.  (For odd p, sgn is the Legendre symbol of s^2 - 4: the formula of the README.)
 2. SU(3), by enumeration at p = 2, 3, 5, 7:
        N(a, b) = p^6 + (p^5 + p^4) (r - 1) + p^3 * sgn,
    r = number of distinct roots in F_p (r - 1 is the trace of Frobenius on the three roots, minus 1), and sgn = the
    sign of the permutation (+1 for three roots in F_p or none, -1 for one root, 0 if two roots coincide).
    The three terms are the three characters of the permutations of three things: trivial, the plane, the sign.
    By hand at p = 2: the group has 168 elements. x^3 + 1 = (x + 1)(x^2 + x + 1): 64 - 8 = 56. x^3 + x + 1 and
    x^3 + x^2 + 1, no roots: 64 - 32 - 16 + 8 = 24 each. (x + 1)^3: 64. Total 168.
 3. The sign of SU(2) follows a rule in p modulo a fixed number; the term r - 1 of SU(3) does not. For the class
    (a, b) = (0, -1), the equation x^3 - x - 1: r - 1 over the primes equals the coefficients of the form
    q prod (1 - q^n)(1 - q^(23 n)) (the form 23.1.b.a), and p = 13 and p = 59, which are equal modulo 23, have 0 and
    3 roots.

Run:  python3 loop_class_count.py        (about half a minute)
"""
import itertools
import json
import os

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))


def enumerate_sl(n, p, chunk=2_000_000):
    """tally of classes over SL(n, F_p): {(tr U,) or (tr U, tr U^-1): count}"""
    total = p ** (n * n)
    tally = {}
    for start in range(0, total, chunk):
        idx = np.arange(start, min(total, start + chunk), dtype=np.int64)
        e = [(idx // p ** k) % p for k in range(n * n)]
        if n == 2:
            a, b, c, d = e
            det = (a * d - b * c) % p
            key = (a + d) % p
        else:
            a, b, c, d, f, g, h, i, j = e
            det = (a * (f * j - g * i) - b * (d * j - g * h) + c * (d * i - f * h)) % p
            tr = (a + f + j) % p
            e2 = (a * f - b * d + a * j - c * h + f * j - g * i) % p          # tr U^-1 when det = 1
            key = tr * p + e2
        key = key[det == 1]
        u, cnt = np.unique(key, return_counts=True)
        for k, v in zip(u, cnt):
            tally[int(k)] = tally.get(int(k), 0) + int(v)
    return tally


def roots_and_sign(coeffs, p):
    """monic polynomial x^n + c[n-1] x^(n-1) + ... + c[0] over F_p: (number of distinct roots, sign of Frobenius on the
    roots, or 0 if two roots coincide)"""
    n = len(coeffs)
    f = lambda x: (pow(x, n, p) + sum(c * pow(x, k, p) for k, c in enumerate(coeffs))) % p
    df = lambda x: (n * pow(x, n - 1, p) + sum(k * c * pow(x, k - 1, p) for k, c in enumerate(coeffs) if k)) % p
    rts = [x for x in range(p) if f(x) == 0]
    r = len(rts)
    if any(df(x) == 0 for x in rts):
        return r, 0
    if n == 2:
        return r, (1 if r == 2 else -1)
    return r, (-1 if r == 1 else 1)          # three roots or one cycle of three: even; one root and a swap: odd


def eta_form(level, bound):
    """coefficients of q * prod (1 - q^n)(1 - q^(level n)) up to q^bound"""
    c = np.zeros(bound + 1, dtype=np.int64)
    c[0] = 1
    for step in (1, level):
        for n in range(step, bound + 1, step):
            c[n:] = c[n:] - c[:-n]
    return np.concatenate([[0], c[:-1]])     # times q


def main():
    out = {}
    print("1. SU(2): N(s) = p^2 + p * sgn")
    ok = tried = 0
    for p in (2, 3, 5, 7, 11, 13):
        T = enumerate_sl(2, p)
        for s in range(p):
            r, sg = roots_and_sign([1, -s % p], p)
            tried += 1
            ok += T.get(s, 0) == p * p + p * sg
    print(f"   {ok} of {tried} classes at p = 2, 3, 5, 7, 11, 13")
    out["su2"] = {"passed": ok, "tried": tried}

    print("\n2. SU(3): N(a, b) = p^6 + (p^5 + p^4)(r - 1) + p^3 * sgn")
    ok = tried = 0
    kinds = {}
    for p in (2, 3, 5, 7):
        T = enumerate_sl(3, p)
        assert sum(T.values()) == p ** 3 * (p * p - 1) * (p ** 3 - 1)
        for a in range(p):
            for b in range(p):
                r, sg = roots_and_sign([-1 % p, b, -a % p], p)
                want = p ** 6 + (p ** 5 + p ** 4) * (r - 1) + p ** 3 * sg
                tried += 1
                ok += T.get(a * p + b, 0) == want
                kinds.setdefault(p, {}).setdefault((r, sg), [0, want])[0] += 1
        print(f"   p = {p}: group of {p ** 3 * (p * p - 1) * (p ** 3 - 1)} elements; (roots, sign): [classes, N] = "
              + ", ".join(f"({r},{sg:+d}): [{v[0]}, {v[1]}]" for (r, sg), v in sorted(kinds[p].items())))
    print(f"   {ok} of {tried} classes at p = 2, 3, 5, 7")
    out["su3"] = {"passed": ok, "tried": tried}

    print("\n3. The sign of SU(2) follows p modulo a fixed number; the roots of SU(3) do not")
    primes = [int(p) for p in sp.primerange(2, 2000)]
    # SU(2), class s = 3: x^2 - 3x + 1, discriminant 5
    by_res = {}
    for p in primes:
        if p == 5:
            continue
        by_res.setdefault(p % 5, set()).add(roots_and_sign([1, -3 % p], p)[1])
    print(f"   SU(2), s = 3: sign by p modulo 5: { {k: sorted(v) for k, v in sorted(by_res.items())} }  (one value for each residue)")
    # SU(3), class (0, -1): x^3 - x - 1
    form = eta_form(23, 2000)
    hit = sum(1 for p in primes if p != 23 and roots_and_sign([-1 % p, -1 % p, 0], p)[0] - 1 == form[p])
    print(f"   SU(3), (a, b) = (0, -1): r - 1 = coefficient of q^p in q prod (1 - q^n)(1 - q^(23n)) at {hit} of {len(primes) - 1} primes below 2000")
    by_res = {}
    for p in primes:
        if p != 23:
            by_res.setdefault(p % 23, set()).add(roots_and_sign([-1 % p, -1 % p, 0], p)[0])
    mixed = {k: sorted(v) for k, v in sorted(by_res.items()) if len(v) > 1}
    print(f"   residues modulo 23 with two different numbers of roots: {mixed}")
    print(f"   p = 13: {roots_and_sign([12, 12, 0], 13)[0]} roots;  p = 59 = 13 modulo 23: {roots_and_sign([58, 58, 0], 59)[0]} roots: "
          f"{[x for x in range(59) if (x ** 3 - x - 1) % 59 == 0]}")
    out["form 23.1.b.a"] = {"passed": hit, "tried": len(primes) - 1}
    json.dump(out, open(os.path.join(HERE, "loop_class_count.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
