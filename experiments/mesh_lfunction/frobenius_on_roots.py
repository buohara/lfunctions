"""Frobenius on the roots that a group brings: I (x^2 + 1), omega (x^2 + x + 1), and the root of the turn of seven
(x^2 + x + 2). For each prime: whether the equation has a root modulo p, against the character chi_-4, chi_-3,
chi_-7 at p; and the square of the Gauss sum of the square character against chi_-4(p) p.

Sign and limit: the root r satisfies r^p = r when it is a number modulo p and r^p = the other root when it is
not. By hand: 2^2 = -1 modulo 5 and I^5 = I; x^2 + 1 has no root modulo 3 and I^3 = -I.
"""
import cmath
import json

PRIMES = [p for p in range(5, 100) if all(p % d for d in range(2, p))]


def kron(D, p):
    """The character of the field of sqrt D at an odd prime p not dividing D."""
    return 1 if pow(D % p, (p - 1) // 2, p) == 1 else -1


OUT = {"primes": PRIMES}
for name, poly, D in (("I", lambda x: x * x + 1, -4), ("omega", lambda x: x * x + x + 1, -3),
                      ("turn of seven", lambda x: x * x + x + 2, -7)):
    ok = tot = 0
    for p in PRIMES:
        if (-D) % p == 0:
            continue
        has_root = any(poly(x) % p == 0 for x in range(p))
        tot += 1
        ok += has_root == (kron(D, p) == 1)
    OUT[name] = [ok, tot]
ok = 0
for p in PRIMES:
    g = sum((1 if pow(x, (p - 1) // 2, p) == 1 else -1) * cmath.exp(2j * cmath.pi * x / p) for x in range(1, p))
    ok += abs(g * g - kron(-4, p) * p) < 1e-9
OUT["gauss_sum_squared"] = [ok, len(PRIMES)]
with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
print(OUT)
