"""Fourier coefficients of the Eisenstein series of the integer conformal rotors (P2 in FINDINGS.md).

A primitive null vector n = (u, x, v) of Q = x^2 - u v with u >= 1 is the rational point x/u of R^3.  Grouped by u,
the Fourier coefficient of E(Y, s) at the character k of Z^3 is the Dirichlet series D_k(w) = sum_u S_u(k) u^-w with

    S_u(k) = sum over r mod u, u | r.r, gcd(u, r, r.r/u) = 1, of exp(2 pi i k.r / u).

This script computes S_u(k) exactly (it is an integer: the sum is a sum over orbits of units), tests
multiplicativity in u, and the local factors at odd primes against chi_{-m}(p), m = k.k.
Run time: about 1 second.
"""
import itertools, json, math
import numpy as np
from sympy import factorint, jacobi_symbol

def S(u, ks):
    r = np.indices((u, u, u)).reshape(3, -1).T.astype(np.int64)
    n2 = (r * r).sum(1)
    ok = n2 % u == 0
    r, n2 = r[ok], n2[ok]
    g = np.gcd(np.gcd(np.gcd(r[:, 0], r[:, 1]), np.gcd(r[:, 2], u)), n2 // u)
    r = r[g == 1]
    out = []
    for k in ks:
        ph = (r @ np.array(k)) % u
        val = np.exp(2j * np.pi * ph / u).sum()
        out.append(int(round(val.real)))
        assert abs(val.imag) < 1e-6 and abs(val.real - round(val.real)) < 1e-6
    return out

KS = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1), (2, 0, 0), (2, 1, 0), (2, 1, 1), (2, 2, 1), (3, 0, 0), (3, 1, 0),
      (3, 1, 1), (2, 2, 2), (3, 2, 0), (3, 2, 1), (4, 1, 0), (3, 3, 1)]

if __name__ == "__main__":
    us = list(range(1, 50)) + [64, 81, 121, 125, 169]
    tab = {u: S(u, KS) for u in us}
    # multiplicativity
    mult_ok = mult_n = 0
    for u in range(2, 50):
        f = factorint(u)
        if len(f) < 2:
            continue
        parts = [p ** e for p, e in f.items()]
        for i, k in enumerate(KS):
            prod = 1
            for q in parts:
                prod *= tab[q][i]
            mult_n += 1
            mult_ok += (prod == tab[u][i])
    print("multiplicative:", mult_ok, "of", mult_n)
    # local values at p and p^2 for odd p
    rows = []
    for p in [3, 5, 7, 11, 13]:
        for i, k in enumerate(KS):
            m = sum(a * a for a in k)
            chi = jacobi_symbol((-m) % p, p)
            rows.append((p, k, m, chi, tab[p][i], tab[p * p][i] if p * p in tab else None,
                         tab[p ** 3][i] if p ** 3 in tab else None))
    for r in rows:
        print(r)
    json.dump({"S": {str(u): tab[u] for u in us}, "ks": KS, "mult": [mult_ok, mult_n]},
              open(__file__.replace(".py", ".json"), "w"))
