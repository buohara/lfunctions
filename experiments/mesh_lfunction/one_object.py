"""A solution as one object seen from every prime: the size of a number (the vacuum) and a field (a solution on
which Frobenius permutes roots), and the real prime's class as fixed by the classes at the ordinary primes.

The statement under study: a solution is a turn at every prime or a stretch at every prime, the real prime
included. Two kinds of solution satisfy it by algebra alone, because each is one object read at every prime.

 A. The vacuum is the size of a number. The product formula: the sizes of a rational number at all the primes,
    the real prime included, multiply to 1. Its class at p is (p, 1, 1/p) and at the real prime (1, 0, -1): a
    stretch by the same exponent at every prime.
 B. A field. For a polynomial f with whole coefficients, Frobenius at p permutes the roots of f modulo p. A
    permutation has finite order, so its class is a turn. At the real prime Frobenius is complex conjugation,
    of order 1 or 2, which carries a sign and no size: the label is (0, 0) and D^2 = 1 for SU(3), 1/4 for SU(2).

Checks:
 1. The product formula on the whole numbers up to 1000, and the vacuum's character p + 1 + 1/p above 3.
 2. SU(3): f = x^4 - x^3 - 7x^2 + 2x + 9, with four real roots and the group of the twelve even permutations.
    The entry a_p is the number of roots modulo p less 1; the class at p has order 1, 2 or 3 and the equation
    x^3 - a_p x^2 + a_p x - 1, with its roots on the unit circle.
 3. The mirror symmetry of the L-function of these entries with the conductor 163^2, tried with the real
    prime's class set to a stretch (sigma, 0, -sigma) and to a turn (i t, 0, -i t): it holds at 0 alone.
 4. SU(2) with its mirror images: f = x^3 - 4x - 1, three real roots, conductor 229: the same, D^2 = 1/4.

Sign and limit: f modulo 2 is x^4 + x^3 + x^2 + 1 = (x + 1)(x^3 + x + 1), one root and a cycle of three, so
a_2 = 0 and the class is the turn (1, omega, omega^2). The number 12 = 2^2 * 3 has the sizes 1/4 at 2, 1/3 at 3
and 12 at the real prime, with product 1.

Reference, used as a check: the L-function of B is Artin's, and its mirror symmetry is known for these two
fields. The solutions of B are those with a Frobenius in the sense of a field extension.
"""
import json
import math
import os
from collections import Counter
from fractions import Fraction

import cypari
from sympy import factorint, primerange

pari = cypari.pari
OUT = {}

# 1. the product formula, and the vacuum as a stretch by one exponent at every prime
ok = 0
for n in range(2, 1001):
    prod = Fraction(n)
    for p, k in factorint(n).items():
        prod *= Fraction(1, p**k)
    ok += prod == 1
OUT["product_formula_whole_numbers_to_1000"] = [ok, 999]
OUT["vacuum_character_at_p"] = {p: round(p + 1 + 1 / p, 4) for p in (2, 3, 5, 7)}
OUT["vacuum_at_real_prime"] = dict(label=[1, 0, -1], D2=1 - 1)


def field(f, bad, deg, pmax=20000):
    """Frobenius on the roots of f modulo p: cycle type, entry, and the roots of the class's equation."""
    kinds, on_circle, tot = Counter(), 0, 0
    rows = []
    for p in primerange(2, pmax):
        if p in bad:
            continue
        degs = sorted(int(d) for d in pari(f"apply(poldegree,factormod({f},{p})[,1]~)"))
        a = degs.count(1) - 1
        order = 1
        for d in set(degs):
            order = order * d // math.gcd(order, d)
        kinds[(order, a)] += 1
        if deg == 3:
            roots = pari(f"abs(polroots(x^3-({a})*x^2+({a})*x-1))")
        else:
            roots = pari(f"abs(polroots(x^2-({a})*x+({1 if order != 2 else -1})))")
        on_circle += all(abs(float(r) - 1) < 1e-9 for r in roots)
        tot += 1
        if p < 30:
            rows.append(dict(p=p, cycles=degs, order=order, entry=a))
    return rows, {f"order {o}, entry {a}": n for (o, a), n in sorted(kinds.items())}, [on_circle, tot]


def mirror(f, deg, cond):
    """Bits of failure of the mirror symmetry with the real prime's class on trial (negative is exact)."""
    pari(f"L0=lfundiv(lfuncreate({f}),lfuncreate(1)); an=lfunan(L0,40000);")
    res = {"true_factor": str(pari("L0[3]")), "conductor": int(pari("L0[5]")), "label 0": int(pari("lfuncheckfeq(L0)"))}
    for kind, vals in (("stretch", (0.1, 0.25, 0.5)), ("turn", (0.1, 0.25, 0.5, 1.0))):
        for v in vals:
            s = f"{v}" if kind == "stretch" else f"{v}*I"
            vga = f"[{s},0,-({s})]" if deg == 3 else f"[{s},-({s})]"
            bits = pari(f"lfuncheckfeq(lfuncreate([an,0,{vga},1,{cond},1]))")
            res[f"{kind} {v}"] = int(bits)
    return res


# 2 and 3. SU(3): the quartic with the twelve even permutations and four real roots
f3 = "x^4-x^3-7*x^2+2*x+9"
rows, kinds, circ = field(f3, {163}, 3)
OUT["su3_field"] = dict(f=f3, group=str(pari(f"polgalois({f3})")), real_roots=int(pari(f"polsturm({f3})")),
                        discriminant=int(pari(f"nfdisc({f3})")), first_primes=rows, classes=kinds,
                        roots_on_unit_circle=circ, mirror_symmetry_bits=mirror(f3, 3, 163**2),
                        real_prime=dict(label=[0, 0], D2=1))

# 4. SU(2) with its mirror images: the cubic of discriminant 229
f2 = "x^3-4*x-1"
rows, kinds, circ = field(f2, {229}, 2)
OUT["su2_field"] = dict(f=f2, group=str(pari(f"polgalois({f2})")), real_roots=int(pari(f"polsturm({f2})")),
                        discriminant=int(pari(f"nfdisc({f2})")), first_primes=rows, classes=kinds,
                        roots_on_unit_circle=circ, mirror_symmetry_bits=mirror(f2, 2, 229),
                        real_prime=dict(label=0, D2=0.25))

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "one_object.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    print(k, json.dumps(v, indent=1) if isinstance(v, dict) else v)
