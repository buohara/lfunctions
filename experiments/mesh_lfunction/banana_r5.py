"""The cell R5 and the four-loop banana diagram.

    python3 banana_r5.py      the checks and the values (about 4 minutes; needs return_sum_scan.py and node_rule.py
                              run first)

The diagram. Two points are joined by five lines of equal mass 1, in two dimensions, and the momentum p flows from
one point to the other, with t = p^2. A diagram with n lines has n - 1 loops, so this is the four-loop banana.

Where the equation comes from. With one parameter x_i for each line, the integral of the diagram in two dimensions is

    I(t) = integral over x_i > 0, up to a common scale, of  (the invariant measure of the torus) / ((x1 + ... + x5)(1/x1 + ... + 1/x5) - t).

The denominator is the action of the cell R5 minus M, with M = t. The return sum of R5 is the same integrand over
the closed torus |x_i| = 1; the diagram is the integral over the positive part. The positive part has a boundary,
so the diagram obeys the equation of the cell with a term on the right-hand side.

Sign and limits. On x_i > 0 the action is at least 25 (Cauchy and Schwarz), so the integrand is positive for t < 25,
and t = 25 is the top value of the cell. The limit by hand is the diagram with two lines at t = 0: the action is
(1 + x)(1 + 1/x), the integral is that of 1/(1 + x)^2 over x > 0, which is 1.

The second form. In position space a line is the Bessel function K0, and

    I(t) = 16 B(t),      B(t) = integral over x > 0 of  x I0(sqrt(t) x) K0(x)^5.

For two lines the same form is 2 times the integral of x K0(x)^2, which is 1. The check below is that the moments
of B obey the recurrence of the walk numbers of R5.
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
CUTS = [0, 0.25, 0.5, 1, 2, 4, 8, 16, 32]


def K0(x):
    return mp.besselk(0, x)


def moments(top):
    """b_k with B(t) = sum of b_k t^k:  b_k = (integral of x^(2k+1) K0^5) / (4^k k!^2)"""
    return [mp.quad(lambda x: x ** (2 * k + 1) * K0(x) ** 5, CUTS + [64, mp.inf]) / (mp.mpf(4) ** k * mp.factorial(k) ** 2)
            for k in range(top)]


def at_threshold(X=64, terms=90):
    """B(25): to X by quadrature, beyond X by the asymptotic series x I0(5x) K0(x)^5 = C x^-2 (1 + c1/x + ...)"""
    head = mp.quad(lambda x: x * mp.besseli(0, 5 * x) * K0(x) ** 5, CUTS + [48, X])
    a = [mp.mpf(1)]
    for k in range(1, terms):
        a.append(a[-1] * (2 * k - 1) ** 2 / (8 * k))
    s = [a[k] / mp.mpf(5) ** k for k in range(terms)]
    sK = [(-1) ** k * a[k] for k in range(terms)]
    for _ in range(5):
        s = [sum(s[i] * sK[n - i] for i in range(n + 1)) for n in range(terms)]
    C = (mp.pi / 2) ** mp.mpf("2.5") / mp.sqrt(10 * mp.pi)
    tail = [C * s[n] / ((n + 1) * mp.mpf(X) ** (n + 1)) for n in range(terms)]
    k = min(range(5, terms), key=lambda n: abs(tail[n]))
    return head + sum(tail[:k]), abs(tail[k])


def banana(t):
    if t == 25:
        return at_threshold()[0]
    r = mp.sqrt(abs(t))
    wave = (lambda x: mp.besseli(0, r * x)) if t >= 0 else (lambda x: mp.besselj(0, r * x))
    return mp.quad(lambda x: x * wave(x) * K0(x) ** 5, CUTS + [64, 128, mp.inf])


def relation(items, top=3000):
    r = mp.pslq([v for _, v in items], maxcoeff=top, maxsteps=10 ** 6)
    if not r or not r[0]:
        return None
    return " + ".join(f"({c}) {n}" for c, (n, _) in zip(r, items) if c) + " = 0"


def main():
    import return_sum_scan as rs
    out = {}
    print("1. The limit by hand: two lines at t = 0")
    mp.mp.dps = 30
    two = 2 * mp.quad(lambda x: x * K0(x) ** 2, [0, 1, 4, 16, mp.inf])
    print(f"   2 times the integral of x K0(x)^2 = {mp.nstr(two, 25)}; the integral of 1/(1 + x)^2 is 1")

    print("2. The moments of the diagram against the recurrence of R5")
    rec = rs.find_recurrence(rs.cell_walks(["R5"], 78), 3)
    b = moments(10)
    val = lambda P, n: sum(a * mp.mpf(n) ** (4 - i) for i, a in enumerate(P))
    print("   the recurrence of the walk numbers, sum over k of P_k(n) c_(n-k) = 0:")
    for k, P in enumerate(rec):
        print(f"      P_{k}(n) = {P}")
    print("   for B(t) = sum of b_j t^j the same equation reads: sum over k of P_k(-1 - m) b_(m+k) = 0 for every m")
    good = 0
    for m in range(-3, 7):
        terms = [val(rec[k], -1 - m) * b[m + k] for k in range(4) if 0 <= m + k < len(b)]
        s, scale = sum(terms), max(abs(x) for x in terms)
        zero = abs(s) < mp.mpf(10) ** -24 * max(scale, 1)
        good += bool(zero and m >= 0)
        print(f"      m = {m:2d}: {mp.nstr(s, 12) if not zero else '0'}")
    print(f"   zero at {good} of 7 values m = 0 to 6; the one term left is -15/2 at m = -1, which is -5!/16")
    out["moments"] = [mp.nstr(x, 28) for x in b]
    out["recurrence_holds"] = good

    print("3. The diagram at the special values of R5")
    mp.mp.dps = 50
    cards = rs.card_numbers(["6.4.a.a", "14.4.a.a", "30.4.a.a"])
    scan = {r["M"]: r for r in json.load(open(os.path.join(HERE, "return_sum_scan.json"))) if r["cell"] == "R5"}
    nodes = {r["M"]: r for r in json.load(open(os.path.join(HERE, "node_rule.json")))["points"] if r["cell"] == "R5"}
    z3 = mp.zeta(3)
    out["values"] = {}
    for t, label, n in ((1, "6.4.a.a", 3), (9, "6.4.a.a", 3), (-7, "14.4.a.a", 7), (25, "30.4.a.a", 5)):
        B = banana(t)
        c = cards[label]
        L1, L2, W = mp.mpf(c["L1"]), mp.mpf(c["L2"]), mp.mpf(scan[t]["re"])
        mp.mp.dps = 46
        named = rs.name(B, c, 40)
        s = mp.sqrt(n)
        found = named
        if not named:
            base = [("B", B), ("pi^2 L(2)", mp.pi ** 2 * L2), ("pi^3 L(1)", mp.pi ** 3 * L1)]
            for extra in ([(f"sqrt({n}) pi^2 L(2)", s * mp.pi ** 2 * L2), (f"sqrt({n}) pi^3 L(1)", s * mp.pi ** 3 * L1)],
                          [("zeta(3) pi L(1)", z3 * mp.pi * L1), ("zeta(3) L(2)", z3 * L2), ("pi^4", mp.pi ** 4),
                           ("pi zeta(3)", mp.pi * z3)],
                          [("pi^4 W", mp.pi ** 4 * W), (f"sqrt({n}) pi^4 W", s * mp.pi ** 4 * W)]):
                found = found or relation(base + extra)
        node = nodes[t]
        tw = ", ".join(f"{x} of rank {k}" for x, k in zip(node["twisted"], node["ranks"])) or "no node"
        print(f"   t = {t:3d}: B = {mp.nstr(B, 30)},  16 B = {mp.nstr(16 * B, 20)}")
        print(f"            card {label}; twisted card: {tw}; the torus period: "
              f"{'every part named' if node['whole'] else 'a part without a name'}")
        print(f"            B in the values of the card: {found or 'none found'}")
        out["values"][str(t)] = dict(B=mp.nstr(B, 44), card=label, twisted=node["twisted"], ranks=node["ranks"],
                                     torus_named=node["whole"], name=found)
        mp.mp.dps = 50
    mp.mp.dps = 46
    B1 = mp.mpf(out["values"]["1"]["B"])
    Z0 = 3 * mp.mpf(cards["6.4.a.a"]["L2"]) / mp.pi ** 2
    print(f"   B(1) - (pi^4/6) Z0 = {mp.nstr(B1 - mp.pi ** 4 * Z0 / 6, 3)}, with Z0 the return sum of the 4D mesh at M = 8")
    json.dump(out, open(os.path.join(HERE, "banana_r5.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
