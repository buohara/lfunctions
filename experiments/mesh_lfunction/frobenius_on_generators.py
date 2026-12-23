"""Frobenius on the generators of the waves: the character of SU(3) read at the p-th power of the eigenvalues.

A character with the label (a, b), a and b at least 1, is a whole number of Q(omega) of norm a^2 + ab + b^2, and
D^2 on it is norm/3 - 1. Frobenius is x -> x^p on the eigenvalues, so it sends the character chi(x, y, z) to
chi(x^p, y^p, z^p), which is again a whole combination of characters, with counts of either sign.

Checks, each exact:
 1. Frobenius of a character and its p-th power as a product of characters agree modulo p, count by count.
 2. The charge of the centre: every term of Frobenius of (a, b) has a' - b' = p (a - b) modulo 3, which is the
    action of Frobenius on omega. At p = 3 every term has residue 0.
 3. The quotient: Frobenius of the character of the number z, times the character of p times the vacuum's
    number, is the character of p z. The vacuum is the one character that Frobenius leaves in place.
 4. The terms of Frobenius of each character with their D^2, and the lightest term above the vacuum.
 5. SU(2), for the contrast: Frobenius at 2 of the two is the three less the vacuum.

Sign and limit: Frobenius of the vacuum is the vacuum. By hand at p = 3, the three x + y + z goes to
x^3 + y^3 + z^3 = the ten - the eight + the vacuum, of dimension 10 - 8 + 1 = 3, and the cube of the three is
the ten + 2 eights + the vacuum: the counts differ by 0, 3 and 0.
"""
import json
import os
from collections import defaultdict


def char(a, b):
    """The character (a, b) as a dict of weights: x^i y^j z^k with x y z = 1, stored as (i - k, j - k)."""
    l1, l2 = a + b - 2, b - 1
    w = defaultdict(int)
    for m1 in range(l2, l1 + 1):
        for m2 in range(0, l2 + 1):
            for n in range(m2, m1 + 1):
                i, j, k = n, m1 + m2 - n, l1 + l2 - m1 - m2
                w[(i - k, j - k)] += 1
    return dict(w)


def frob(w, p):
    return {(p * e1, p * e2): c for (e1, e2), c in w.items()}


def mul(u, v):
    w = defaultdict(int)
    for (a1, a2), c in u.items():
        for (b1, b2), d in v.items():
            w[(a1 + b1, a2 + b2)] += c * d
    return {k: c for k, c in w.items() if c}


def power(u, n):
    w = {(0, 0): 1}
    for _ in range(n):
        w = mul(w, u)
    return w


CACHE = {}


def split(w):
    """A combination of weights as whole counts of characters: {(a, b): count}."""
    w = {k: c for k, c in w.items() if c}
    out = {}
    while w:
        l1, l2 = max(w)
        c = w[(l1, l2)]
        a, b = l1 - l2 + 1, l2 + 1
        out[(a, b)] = c
        if (a, b) not in CACHE:
            CACHE[(a, b)] = char(a, b)
        for k, m in CACHE[(a, b)].items():
            w[k] = w.get(k, 0) - c * m
            if w[k] == 0:
                del w[k]
    return out


def norm(a, b):
    return a * a + a * b + b * b


def name(ab):
    return {(1, 1): "vacuum", (2, 1): "three", (1, 2): "mirror three", (2, 2): "eight", (3, 1): "six",
            (4, 1): "ten", (1, 4): "mirror ten", (3, 3): "twenty-seven"}.get(ab, str(ab))


OUT = {}
labels = [(a, b) for a in range(1, 5) for b in range(1, 5)]
primes = (2, 3, 5)

# 1. Frobenius against the p-th power, modulo p
ok = tot = 0
for p in primes:
    for a, b in labels:
        if p == 5 and a + b > 5:
            continue
        f, q = split(frob(char(a, b), p)), split(power(char(a, b), p))
        ok += all((f.get(k, 0) - q.get(k, 0)) % p == 0 for k in set(f) | set(q))
        tot += 1
OUT["frobenius_is_pth_power_modulo_p"] = [ok, tot]

# 2. the charge of the centre
ok = tot = 0
for p in (2, 3, 5, 7, 11):
    for a, b in labels:
        f = split(frob(char(a, b), p))
        ok += all((x - y - p * (a - b)) % 3 == 0 for x, y in f)
        tot += 1
OUT["centre_charge_times_p"] = [ok, tot]
OUT["at_3_every_term_has_norm_divisible_by_3"] = [
    sum(all(norm(*k) % 3 == 0 for k in split(frob(char(a, b), 3))) for a, b in labels), len(labels)]

# 3. the quotient: Frobenius(z) x character(p vacuum) = character(p z)
ok = tot = 0
for p in (2, 3, 5):
    for a, b in labels:
        if p * (a + b) > 30:
            continue
        lhs = split(mul(frob(char(a, b), p), char(p, p)))
        ok += lhs == {(p * a, p * b): 1}
        tot += 1
OUT["frobenius_times_p_vacuum_is_p_times_number"] = [ok, tot]
OUT["fixed_by_frobenius"] = {p: [name(l) for l in labels if split(frob(char(*l), p)) == {l: 1}] for p in (2, 3, 5)}

# 4. the terms and their D^2
rows = []
for p in (2, 3, 5):
    for a, b in ((2, 1), (1, 2), (2, 2), (3, 1), (4, 1), (3, 2)):
        f = split(frob(char(a, b), p))
        terms = sorted(f.items(), key=lambda t: norm(*t[0]))
        above = [k for k, _ in terms if k != (1, 1)]
        rows.append(dict(p=p, of=name((a, b)), D2_of=f"{norm(a, b) - 3}/3",
                         terms=[f"{c:+d} {name(k)} (norm {norm(*k)}, D2 {norm(*k) - 3}/3)" for k, c in terms],
                         lightest_above_vacuum=name(above[0]), its_D2=(norm(*above[0]) - 3) / 3))
OUT["terms"] = rows
light = defaultdict(lambda: defaultdict(int))
for p in (2, 3, 5, 7):
    for a, b in labels:
        if (a, b) == (1, 1):
            continue
        f = split(frob(char(a, b), p))
        k = min((k for k in f if k != (1, 1)), key=lambda k: norm(*k))
        light[p][name(k)] += 1
OUT["lightest_term_above_vacuum_by_prime"] = {p: dict(v) for p, v in light.items()}

# 5. SU(2): chi_n = sum of x^(n-1-2k); Frobenius at 2 of the two
two = {1: 1, -1: 1}
f = {2 * e: c for e, c in two.items()}
three, vac = {2: 1, 0: 1, -2: 1}, {0: 1}
OUT["su2_frobenius_at_2_of_the_two_is_three_less_vacuum"] = f == {e: three.get(e, 0) - vac.get(e, 0)
                                                                 for e in (2, 0, -2) if three.get(e, 0) - vac.get(e, 0)}

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "frobenius_on_generators.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    if k == "terms":
        for r in v:
            print(r["p"], r["of"], "->", "  ".join(r["terms"]), "| lightest:", r["lightest_above_vacuum"], r["its_D2"])
    else:
        print(k, v)
