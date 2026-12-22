"""Cauchy's theorem on the plane of the classes of SU(3): the sum over all classes of the numbers of Frobenius of their
curves, split by the three characters of the permutations of the eigenvalues.

Frame (user, 22 December 2026): a gauge loop is a residue; the reasoning is done on the variety with Frobenius and
characters. `sharp_point.py` found the pole and its residue: the sharp point of the classes at the centre, and the
class (a, b) = (0, 0), x^3 = 1, that its loop returns.

The objects. A class of SU(3) is (a, b), with the equation x^3 - a x^2 + b x - 1 of its eigenvalues. The class has
 - a curve, y^2 = x^3 - a x^2 + b x - 1, with its own number of Frobenius  t(a, b) = - sum over x of chi(x^3 - a x^2 + b x - 1)
   (chi the Legendre symbol), so that the curve has p + 1 - t points;
 - r(a, b), the number of roots of the equation modulo p;
 - sgn(a, b), the sign of the permutation that Frobenius makes of the roots (0 if two coincide), which is chi of the
   discriminant a^2 b^2 - 4 a^3 - 4 b^3 + 18 a b - 27.
The three sums over all p^2 classes, one for each character of the permutations of three roots:

    A_k = sum of t^k,         B_k = sum of (r - 1) t^k,         C_k = sum of sgn t^k.

The class of the residue. t0 = t(0, 0) belongs to the curve y^2 = x^3 - 1. Its Frobenius has two numbers of product p
and sum t0, and m times round is  T_m = their m-th powers added:  T_1 = t0, T_2 = t0^2 - 2p, T_3 = t0^3 - 3 p t0, ...

What is checked, at every prime from 5 to 617 (s = 1 if p = 1 modulo 3, else 0; X = chi(-1); f6 and f8 the
coefficients of q^p in eta(2z)^12 and in (eta(z) eta(2z))^8, the forms 4.6.a.a and 2.8.a.a):

    C_0 = 1
    C_1 = s T_3
    C_2 = p + 1 + s T_4
    C_3 = X f6 + s (T_5 + 2 p T_3)
    C_4 = 2 p^2 + 3 p + 1 + (1 - p) f6 + s (3 p T_4 + 2 f6)
    A_0 = p^2,   A_1 = - X p^2,   A_2 = p^3 - p^2 + p
    A_3 = - X (2 p^3 - 3 p) + s 2 p T_1
    A_4 = 2 p^4 - 2 p^3 - p^2 + 6 p + s (6 p + p T_4)
    A_5 = X (-5 p^4 + 9 p^2 + 5 p) + s (p T_5 + 5 p^2 T_1 + 4 p T_1)
    A_6 = 5 p^5 - 5 p^4 - 4 p^3 + 13 p^2 + 10 p + f8 + s (18 p^2 + 10 p + 5 p^2 T_4 + p T_6)
    B_0 = - p,   B_1 = X p,   B_2 = - 2 p^2 + 2 p + 1 + s (2 p + p T_2)
    B_3 = X (2 p^2 + 3 p)                        for p = 2 modulo 3 only
    B_4 = - 4 p^3 + p^2 + 9 p + 1 + f6           for p = 2 modulo 3 only

The formulas were found by exact fits to the counts and are then checked at every prime. By hand: A_1 (for x not 0 the
sum over b vanishes; x = 0 gives chi(-1) p^2) and A_2.

Run:  python3 class_plane_sums.py [bound on p, default 620]      (under a minute)
"""
import json
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))


def tables(p):
    chi = -np.ones(p, dtype=np.int64)
    chi[(np.arange(1, p, dtype=np.int64) ** 2) % p] = 1
    chi[0] = 0
    a = np.arange(p, dtype=np.int64)[:, None]
    b = np.arange(p, dtype=np.int64)[None, :]
    t = np.zeros((p, p), dtype=np.int64)
    r = np.zeros((p, p), dtype=np.int64)
    for x in range(p):
        f = (x ** 3 - a * x * x + b * x - 1) % p
        t -= chi[f]
        r += f == 0
    D = ((a * a % p) * (b * b % p) - 4 * a ** 3 - 4 * b ** 3 + 18 * a * b - 27) % p
    return t, r, chi[D]


def sums(p, top=6):
    """A_k, B_k, C_k for k = 0 .. top, exactly, and t0"""
    t, r, s = tables(p)
    out = {"A": [0] * (top + 1), "B": [0] * (top + 1), "C": [0] * (top + 1)}
    for v in np.unique(t):
        m = t == v
        w = (int(m.sum()), int((r[m] - 1).sum()), int(s[m].sum()))
        for k in range(top + 1):
            vk = int(v) ** k
            out["A"][k] += w[0] * vk
            out["B"][k] += w[1] * vk
            out["C"][k] += w[2] * vk
    return out, int(t[0, 0])


def eta_form(spec, bound):
    """coefficients of q * prod over the steps of (1 - q^(step n))^power"""
    c = np.zeros(bound + 1, dtype=object)
    c[0] = 1
    for step, power in spec.items():
        for _ in range(power):
            for n in range(step, bound + 1, step):
                c[n:] = c[n:] - c[:-n]
    return [0] + list(c[:-1])


def main():
    bound = int(sys.argv[1]) if len(sys.argv) > 1 else 620
    primes = [int(p) for p in sp.primerange(5, bound)]
    f6 = eta_form({2: 12}, bound)
    f8 = eta_form({1: 8, 2: 8}, bound)

    def formulas(p, t0):
        s = 1 if p % 3 == 1 else 0
        X = 1 if p % 4 == 1 else -1
        T = [2, t0]
        for _ in range(6):
            T.append(t0 * T[-1] - p * T[-2])
        F = {("C", 0): 1, ("C", 1): s * T[3], ("C", 2): p + 1 + s * T[4],
             ("C", 3): X * f6[p] + s * (T[5] + 2 * p * T[3]),
             ("C", 4): 2 * p * p + 3 * p + 1 + (1 - p) * f6[p] + s * (3 * p * T[4] + 2 * f6[p]),
             ("A", 0): p * p, ("A", 1): -X * p * p, ("A", 2): p ** 3 - p * p + p,
             ("A", 3): -X * (2 * p ** 3 - 3 * p) + s * 2 * p * T[1],
             ("A", 4): 2 * p ** 4 - 2 * p ** 3 - p * p + 6 * p + s * (6 * p + p * T[4]),
             ("A", 5): X * (-5 * p ** 4 + 9 * p * p + 5 * p) + s * (p * T[5] + 5 * p * p * T[1] + 4 * p * T[1]),
             ("A", 6): 5 * p ** 5 - 5 * p ** 4 - 4 * p ** 3 + 13 * p * p + 10 * p + f8[p]
                       + s * (18 * p * p + 10 * p + 5 * p * p * T[4] + p * T[6]),
             ("B", 0): -p, ("B", 1): X * p, ("B", 2): -2 * p * p + 2 * p + 1 + s * (2 * p + p * T[2])}
        if not s:
            F[("B", 3)] = X * (2 * p * p + 3 * p)
            F[("B", 4)] = -4 * p ** 3 + p * p + 9 * p + 1 + f6[p]
        return F

    score, data = {}, {}
    for p in primes:
        S, t0 = sums(p)
        data[p] = {"t0": t0, **S}
        for key, want in formulas(p, t0).items():
            ok, n = score.get(key, (0, 0))
            score[key] = (ok + (S[key[0]][key[1]] == want), n + 1)

    print(f"Sums over the p^2 classes of SU(3) at {len(primes)} primes from 5 to {primes[-1]} "
          f"({sum(1 for p in primes if p % 3 == 1)} with p = 1 modulo 3)")
    for piece, name in (("C", "sign"), ("A", "trivial"), ("B", "plane")):
        print(f"  {name:8s}: " + ",  ".join(f"{piece}_{k}: {score[(piece, k)][0]} of {score[(piece, k)][1]}"
                                          for k in range(7) if (piece, k) in score))
    print("\nBy hand, the sign piece at k = 1:  C_1 = t0^3 - 3 p t0  for p = 1 modulo 3, and 0 for p = 2 modulo 3")
    for p in primes[:8]:
        t0 = data[p]["t0"]
        print(f"   p = {p:2d}: t0 = {t0:3d},  t0^3 - 3 p t0 = {t0 ** 3 - 3 * p * t0:6d},  C_1 counted = {data[p]['C'][1]}")
    json.dump({"primes": primes, "score": {f"{a}{k}": list(v) for (a, k), v in score.items()},
               "sums": {str(p): v for p, v in data.items()}},
              open(os.path.join(HERE, "class_plane_sums.json"), "w"))


if __name__ == "__main__":
    main()
