"""The centre's power inside the sum of the derivative of SU(n), for n = 2 .. 6: where a new exact number starts.

Frame (user, 22 December 2026): the equation of the derivative, sums over the nonzero numbers modulo p, the terms
those sums pick out, and characters. `centre_character.py` did SU(2) and SU(3). The question here: does "the centre
leaves a new exact number at each prime" belong to SU(3) alone, or does it start at SU(3) and go on?

The sums, as in `centre_character.py`: K(t) is the sum of e((x_1 + ... + x_n)/p) over x_1 ... x_n = t, and
S_k = sum over nonzero t of [t^k] K(t). The centre of SU(n) is the n-th roots of 1; it is all there modulo p when
p = 1 modulo n, and its powers are k = j (p - 1)/n, j = 0 .. n - 1.

What is checked, at the primes p = 1 modulo n below the bound:
 A. S_k is free of the choice of the p-th root of 1 exactly for the powers of the centre.
 B. With the first power of the centre inside (j = 1), S = p * (a number made of whole numbers and the n-th root
    of 1, z), whose size squared is p^(n - 2). Its coordinates on 1, z, z^2, ... are printed.
    n = 4: the number is +-(a + b i)^2 with a^2 + b^2 = p.
 C. The totals of K(t) over the n classes of the centre are whole numbers, and they add to (-1)^n.
 D. How many of the n totals are fixed by p alone (the same expression at every prime), by hand from A to C:
    n = 2: both.   n >= 3: none.

Run:  python3 centre_ladder.py [bound on p, default 400]      (a few seconds)
"""
import json
import math
import os
import sys

import numpy as np
import sympy as sp

from centre_character import K_table, S_all, gear

HERE = os.path.dirname(os.path.abspath(__file__))


def coordinates(S, p, n):
    """S_(j (p-1)/n) for j prime to n are one number seen with each choice of the n-th root of 1. Solve for its
    coordinates on 1, z, .., z^(phi - 1), z = e(1/n) (the sum uses the conjugate root, which only renames j)."""
    units = [j for j in range(1, n) if math.gcd(j, n) == 1]
    z = np.exp(2j * np.pi / n)
    M = np.array([[z ** (j * i) for i in range(len(units))] for j in units])
    v = np.array([S[j * (p - 1) // n] / p for j in units])
    c = np.linalg.solve(M, v)
    return c


def main():
    bound = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    out = {}
    for n in (2, 3, 4, 5, 6):
        primes = [int(p) for p in sp.primerange(5, bound) if p % n == 1]
        okA = okB = okC = okG = 0
        rows = []
        for p in primes:
            pw = gear(p)
            K = K_table(p, pw, n)
            S = S_all(K)
            S2 = S_all(K_table(p, pw, n, int(pw[1])))
            scale = p ** (n / 2)
            free = [k for k in range(p - 1) if abs(S[k] - S2[k]) < 1e-7 * scale]
            okA += free == [j * (p - 1) // n for j in range(n)]
            c = coordinates(S, p, n)
            ci = [int(round(x.real)) for x in c]
            whole = all(abs(x - y) < 1e-5 for x, y in zip(c, ci))
            size = abs(S[(p - 1) // n] / p) ** 2
            okB += whole and abs(size - p ** (n - 2)) < 1e-7 * p ** (n - 2)
            tot = [K[np.arange(p - 1) % n == j].sum() for j in range(n)]
            ti = [int(round(x.real)) for x in tot]
            okC += all(abs(x - y) < 1e-5 for x, y in zip(tot, ti)) and sum(ti) == (-1) ** n
            if n == 4:
                a, b = next((a, b) for a in range(1, p) for b in range(1, p) if a * a + b * b == p)
                sq = (a * a - b * b, 2 * a * b)
                okG += (abs(ci[0]), abs(ci[1])) == (abs(sq[0]), abs(sq[1]))
            rows.append((p, ci, ti))
        print(f"SU({n}), {len(primes)} primes p = 1 modulo {n} below {bound}")
        print(f"   A. free of the choice of root exactly at the centre's powers: {int(okA)} of {len(primes)}")
        print(f"   B. S = p * (whole coordinates), size squared p^{n - 2}: {int(okB)} of {len(primes)}")
        if n == 4:
            print(f"      the number is +-(a + b i)^2 or its mirror, a^2 + b^2 = p: {int(okG)} of {len(primes)}")
        print(f"   C. the {n} totals are whole numbers adding to {(-1) ** n}: {int(okC)} of {len(primes)}")
        for p, ci, ti in rows[:4]:
            print(f"      p = {p:3d}: coordinates {ci},  totals {ti}")
        out[f"su{n}"] = {"primes": len(primes), "A": int(okA), "B": int(okB), "C": int(okC),
                         "rows": [[p, ci, ti] for p, ci, ti in rows]}
        if n == 4:
            out["su4"]["square"] = int(okG)
    json.dump(out, open(os.path.join(HERE, "centre_ladder.json"), "w"))


if __name__ == "__main__":
    main()
