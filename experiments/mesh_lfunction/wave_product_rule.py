"""The rule for multiplying two waves of D, in the whole numbers of the extension.

D defines a Fourier analysis: its waves are the characters and its frequencies are the whole numbers of an
extension. For the derivative of a circle the product of two waves adds their frequencies. For D on a group a
character is a sum of several terms, and the product of two characters is a sum of characters.

The rule checked here. A label (a, b) of SU(3) is the whole number a + b(1 + w) of Q(w), with w^2 + w + 1 = 0.
Each term of a character is a whole number of Q(w): the quark state has the terms 1, w, w^2, its mirror has
-1, -w, -w^2, and the gluon state has 0 twice and the six numbers of norm 3, which are the vacuum's number
2 + w times the six units. The product of the wave with the number L by the wave with the terms t is the sum
of the waves with the numbers L + t, with two provisos:

    a number that is gauge (on a wall: a = 0, b = 0 or a + b = 0) drops out;
    a number beyond a wall is reflected back, and its wave enters with a minus sign.

The check is independent of the rule: the characters are built from their terms one by one (the patterns of
Gelfand and Tsetlin), multiplied as polynomials, and the product is taken apart from its top term downward.

The same rule for the rotors of four dimensions, with the label (m, n) as m + ni in Q(i): the two spinors
shift by the units 1, -1 and i, -i, and the vector by the four numbers of norm 2, which are the vacuum's
number 1 + i times the four units.

Also counted: the number of times the vacuum occurs in a product of two, three and four gluon waves. These are
the states with no colour.

Run: python3 experiments/mesh_lfunction/wave_product_rule.py
"""
import json
import os
from collections import Counter
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------- SU(3): characters from their terms ----------

def character(a, b):
    """Terms of the character with label (a, b), as (d1, d2) -> multiplicity, in the coordinates in which the
    label of a term adds to a label: the term x^e1 y^e2 z^e3 is (e1 - e2, e2 - e3)."""
    p, q = a - 1, b - 1
    l1, l2 = p + q, q
    out = Counter()
    for m1 in range(l2, l1 + 1):
        for m2 in range(0, l2 + 1):
            for n1 in range(m2, m1 + 1):
                e1, e2, e3 = n1, m1 + m2 - n1, l1 + l2 - m1 - m2
                out[(e1 - e2, e2 - e3)] += 1
    return out


def multiply(f, g):
    out = Counter()
    for (u, cu), (v, cv) in product(f.items(), g.items()):
        out[(u[0] + v[0], u[1] + v[1])] += cu * cv
    return out


def take_apart(f):
    """The labels of the characters whose sum is f, found from the top term downward."""
    f = Counter(f)
    labels = Counter()
    while True:
        f = +f
        live = [k for k, c in f.items() if c != 0]
        if not live:
            return labels
        # the top term: largest in the order of the roots, which is largest 2 d1 + d2 then largest d1 + 2 d2
        top = max(live, key=lambda k: (2 * k[0] + k[1], k[0] + 2 * k[1]))
        c = f[top]
        assert c > 0 and top[0] >= 0 and top[1] >= 0, (top, c)
        lab = (top[0] + 1, top[1] + 1)
        labels[lab] += c
        ch = character(*lab)
        for k, m in ch.items():
            f[k] -= c * m
        f = Counter({k: v for k, v in f.items() if v != 0})


def reflect(a, b):
    """The label inside the walls that (a, b) reflects to, with its sign; sign 0 on a wall."""
    sign = 1
    while True:
        if a == 0 or b == 0 or a + b == 0:
            return (a, b), 0
        if a < 0:
            a, b, sign = -a, a + b, -sign
        elif b < 0:
            a, b, sign = a + b, -b, -sign
        else:
            return (a, b), sign


def by_rule(lab, terms):
    out = Counter()
    for (d1, d2), m in terms.items():
        (a, b), s = reflect(lab[0] + d1, lab[1] + d2)
        if s:
            out[(a, b)] += s * m
    return Counter({k: v for k, v in out.items() if v != 0})


def number(d1, d2):
    """The whole number d1 + d2 (1 + w) as the pair (coefficient of 1, coefficient of w)."""
    return (d1 + d2, d2)


def norm(d1, d2):
    return d1 * d1 + d1 * d2 + d2 * d2


# ---------- the rotors of four dimensions: two halves, each with characters of dimension m ----------

def half(m):
    return Counter({k: 1 for k in range(-(m - 1), m, 2)})


def rotor_character(m, n):
    return Counter({(u, v): 1 for u in half(m) for v in half(n)})


def rotor_take_apart(f):
    f = Counter(f)
    labels = Counter()
    while True:
        live = [k for k, c in f.items() if c != 0]
        if not live:
            return labels
        top = max(live, key=lambda k: (k[0] + k[1], k[0]))
        c = f[top]
        assert c > 0
        lab = (top[0] + 1, top[1] + 1)
        labels[lab] += c
        for k in rotor_character(*lab):
            f[k] -= c
        f = Counter({k: v for k, v in f.items() if v != 0})


def rotor_by_rule(lab, terms):
    out = Counter()
    for (u, v), m in terms.items():
        a, b, s = lab[0] + u, lab[1] + v, 1
        if a == 0 or b == 0:
            continue
        if a < 0:
            a, s = -a, -s
        if b < 0:
            b, s = -b, -s
        out[(a, b)] += s * m
    return Counter({k: v for k, v in out.items() if v != 0})


def main():
    res = {}

    # the terms of the three first waves of SU(3) as whole numbers of Q(w)
    quark, mirror, gluon = character(2, 1), character(1, 2), character(2, 2)
    res["terms as numbers c0 + c1 w, with multiplicity"] = {
        "quark state (2, 1)": sorted((number(*k), m) for k, m in quark.items()),
        "mirror quark state (1, 2)": sorted((number(*k), m) for k, m in mirror.items()),
        "gluon state (2, 2)": sorted((number(*k), m) for k, m in gluon.items()),
    }
    res["norms of the terms"] = {
        "quark state": sorted(norm(*k) for k in quark.elements()),
        "mirror quark state": sorted(norm(*k) for k in mirror.elements()),
        "gluon state": sorted(norm(*k) for k in gluon.elements()),
    }
    assert sorted(norm(*k) for k in quark.elements()) == [1, 1, 1]
    assert sorted(norm(*k) for k in gluon.elements()) == [0, 0, 3, 3, 3, 3, 3, 3]

    # the rule against the product taken apart, for every pair of labels up to 5
    N = 5
    labels = [(a, b) for a in range(1, N + 1) for b in range(1, N + 1)]
    chars = {lab: character(*lab) for lab in labels}
    ok = tried = dropped = reflected = 0
    for l1 in labels:
        for l2 in labels:
            direct = take_apart(multiply(chars[l1], chars[l2]))
            rule = by_rule(l1, chars[l2])
            tried += 1
            ok += (direct == rule)
            for (d1, d2), m in chars[l2].items():
                s = reflect(l1[0] + d1, l1[1] + d2)[1]
                inside = l1[0] + d1 > 0 and l1[1] + d2 > 0
                dropped += m * (s == 0)
                reflected += m * (s != 0 and not inside)
    res["SU(3): the rule equals the product taken apart, pairs of labels up to 5"] = [ok, tried]
    res["SU(3): terms that dropped on a wall, and terms that were reflected"] = [dropped, reflected]

    # by hand
    res["by hand"] = {
        "quark x mirror quark": dict((str(k), v) for k, v in take_apart(multiply(quark, mirror)).items()),
        "quark x quark": dict((str(k), v) for k, v in take_apart(multiply(quark, quark)).items()),
        "gluon x gluon": dict((str(k), v) for k, v in take_apart(multiply(gluon, gluon)).items()),
    }

    # the vacuum in a product of n gluon waves, by the rule
    cur = Counter({(1, 1): 1})
    vac = {}
    for n in range(1, 5):
        nxt = Counter()
        for lab, m in cur.items():
            for k, v in by_rule(lab, gluon).items():
                nxt[k] += m * v
        cur = nxt
        vac[n] = cur[(1, 1)]
    res["times the vacuum occurs in a product of n gluon waves"] = vac

    # the top term adds the numbers, measured from the vacuum
    top_ok = top_tried = 0
    for l1 in labels:
        for l2 in labels:
            parts = by_rule(l1, chars[l2])
            top = max(parts, key=lambda k: (2 * k[0] + k[1], k[0] + 2 * k[1]))
            top_tried += 1
            top_ok += (top == (l1[0] + l2[0] - 1, l1[1] + l2[1] - 1) and parts[top] == 1)
    res["SU(3): the top term of a product has the sum of the two numbers less the vacuum's"] = [top_ok, top_tried]

    # the rotors of four dimensions
    M = 6
    rl = [(m, n) for m in range(1, M + 1) for n in range(1, M + 1)]
    ok = tried = 0
    for l1 in rl:
        for l2 in rl:
            direct = rotor_take_apart(multiply(rotor_character(*l1), rotor_character(*l2)))
            tried += 1
            ok += (direct == rotor_by_rule(l1, rotor_character(*l2)))
    res["rotors of 4D: the rule equals the product taken apart, pairs of labels up to 6"] = [ok, tried]
    res["rotors of 4D: terms as m + n i"] = {
        "spinor (2, 1)": sorted(rotor_character(2, 1)),
        "spinor (1, 2)": sorted(rotor_character(1, 2)),
        "vector (2, 2)": sorted(rotor_character(2, 2)),
        "norms of the vector's terms": sorted(u * u + v * v for u, v in rotor_character(2, 2)),
    }

    for k, v in res.items():
        print(k, ":", v)
    with open(os.path.join(HERE, "wave_product_rule.json"), "w") as f:
        json.dump(res, f, indent=1, default=str)


if __name__ == "__main__":
    main()
