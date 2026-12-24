"""Frobenius, x -> x^p, on i and on w (a root of x^2 + x + 1), at the primes below 100. Run time: under 1 s.

For each prime the script computes x^p in the whole numbers Z[i] and Z[w] by repeated multiplication, reads off
whether the root is left in place or sent to its mirror, finds the whole numbers of norm p by search, and writes
the factor of the prime in zeta(s) L(s, chi). Output: frobenius_tables.json and the two tables on the screen.
"""
import json
from common import primes_below


def power(mul, x, one, p):
    r = one
    for _ in range(p):
        r = mul(r, x)
    return r


mul_i = lambda a, b: (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])                  # (a0 + a1 i)
mul_w = lambda a, b: (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0] - a[1] * b[1])    # (a0 + a1 w), w^2 = -1 - w


def table(name, mul, root, mirror, norm, special):
    rows = []
    for p in primes_below(100):
        xp = power(mul, root, (1, 0), p)
        sols = [(a, b) for a in range(0, 11) for b in range(0, 11) if norm(a, b) == p and a >= b]
        if p == special:
            kind, factor = "the two roots coincide modulo p", "1/(1 - p^-s)"
            image = "%s and its mirror agree modulo %d" % (name, p)
        elif xp == root:
            kind, factor, image = "left in place", "1/(1 - p^-s)^2", name
        elif xp == mirror:
            kind, factor, image = "sent to its mirror", "1/(1 - p^-2s)", "mirror of " + name
        else:
            raise SystemExit("unexpected power")
        rows.append(dict(p=p, image=image, frobenius=kind, factor=factor,
                         norm_p=[list(s) for s in sols], numbers_of_norm_p_up_to_units=(1 if p == special else 2 * len(sols))))
    return rows


qi = table("i", mul_i, (0, 1), (0, -1), lambda a, b: a * a + b * b, 2)
qw = table("w", mul_w, (0, 1), (-1, -1), lambda a, b: a * a + a * b + b * b, 3)
ok_i = sum((r["frobenius"] == "left in place") == (r["p"] % 4 == 1) and (len(r["norm_p"]) > 0) == (r["p"] % 4 != 3) for r in qi)
ok_w = sum((r["frobenius"] == "left in place") == (r["p"] % 3 == 1) and (len(r["norm_p"]) > 0) == (r["p"] % 3 != 2) for r in qw)
print("Q(i): rule p mod 4 and existence of a number of norm p agree with i^p at %d of %d primes" % (ok_i, len(qi)))
print("Q(w): rule p mod 3 and existence of a number of norm p agree with w^p at %d of %d primes" % (ok_w, len(qw)))
for nm, rows, f in (("Q(i), p = a^2 + b^2", qi, "%d^2+%d^2"), ("Q(w), p = a^2 + ab + b^2", qw, "(%d,%d)")):
    print("\n" + nm)
    for r in rows:
        print("%3d  %-34s %-16s %s" % (r["p"], r["frobenius"], r["factor"], ", ".join(f % tuple(s) for s in r["norm_p"]) or "none"))
json.dump({"Q(i)": qi, "Q(w)": qw, "checks": {"Q(i)": [ok_i, len(qi)], "Q(w)": [ok_w, len(qw)]},
           "L-functions": {"Q(i)": "zeta(s) L(s, chi_-4): the zeta function of the field 2.0.4.1",
                           "Q(w)": "zeta(s) L(s, chi_-3): the zeta function of the field 2.0.3.1"}},
          open("frobenius_tables.json", "w"), indent=1)
