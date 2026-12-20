"""The slope of the twisted card at its centre, from four constants of the system: the 14 hypergeometric families.

    python3 slope_formula.py        about 30 seconds; prints the tables and writes slope_formula.json

The question. A top value W of a family has no formula in card values when the twisted card g has rank 1, which
means L(g, 2) = 0 (the node rule, `hypergeometric_test.py`). When a function vanishes at a point, the next number
is its slope there. Bönisch, Golyshev and Klemm (arXiv:2510.03939, section 5) state for the quintic, from
numerical work, that the slope L'(g, 2) is a fixed combination of four constants of the family. This script
reproduces that case and tests the same combination on the 13 other families.

The constants. The equation of a family has four solutions near z = 0, built from the walk numbers A_n: the
return sum itself, and three more with log z, log^2 z and log^3 z (from one series in z^(n + eps), expanded in
eps). Near the top value z = 1/M, with delta = 1 - M z, it has another four:

    1 + O(delta^3),    nu = delta + O(delta^2),    delta^2 + O(delta^3),    nu log(delta) + O(delta^3).

The first four are fixed combinations of the second four, and the 16 coefficients form the matrix T of
arXiv:2203.09426, equation (3.6). The conventions are theirs: the rows are

    F0 = kappa L3 + (c2/12) L1,    F1 = -kappa L2 + sigma L1,    X0 = L0,    X1 = L1,

with (2 pi i)^3 sum_k Gamma-ratio(k + eps) z^(k + eps) = sum_m L_m (2 pi i eps)^m, kappa the product of the
degrees over the product of the weights, and sigma = 1/2 for odd kappa. Nine entries are not fixed by the shape:

    row X1 = (w+, a+, e+, 0),   row F1 = (sigma w+ + w-, sigma a+ + a-, sigma e+ + e-, 0),   row X0 = (b, c, d, .).

The top value is W = b/(2 pi i)^3. With real numbers B = b/i, C = c/i, A = a-/i and V = w-/i the two quantities
of the formula are

    X = (B A - C V) / (2 pi sqrt(kappa) V),        Y = 2 pi sqrt(kappa) L'(g, 2) / V,

and the formula is  1 + X + r Y + (logarithms of 2, 3, 5 with fractions) = 0  with a fraction r.

Checks: the matrix has the shape of (3.6); two quadratic relations among its entries, (3.7) and (3.8); the nine
constants of the quintic against the 39 digits printed in arXiv:2510.03939; all 14 x 9 constants against the 10
digits of Table 2 of arXiv:2203.09426; W against the value of `hypergeometric_test.py`; and L'(g, 2) against
PARI for one card.
"""
import json
import math
import os
import sys
from fractions import Fraction as Fr

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import hypergeometric_test as ht

DPS = 50
C2 = {"X5": 50, "X10": 34, "X2,2,2,2": 64, "X3,3": 54, "X3,2,2": 60, "X4,2": 56, "X8": 44, "X6": 42, "X12,2": 46,
      "X4,4": 40, "X4,3": 48, "X6,4": 32, "X6,6": 22, "X6,2,2": 52}       # c2.D, used only in the row F0
QUINTIC = dict(wp="320.871302959778116770497485624017226038", wm="-1536.675109826085372724756354590337175648",
               ep="-6.893856185212988044137977532235735104", em="34.947789474177653892854041280741645293",
               ap="37.397710905400938350547117646682006554", am="-252.169016964624605484461069839609176011",
               b="-265.593780202397705806104094596997598070", d="-1.434849336934471921847071711478709892",
               c="6.128728877854787485401183630654047566")                 # arXiv:2510.03939, after equation (1)
TABLE2 = {  # arXiv:2203.09426, Table 2: w+, w-, a+, a-, e+, e-, b, c, d (the factor i left out)
    "X2,2,2,2": "223.9220165 -2219.823957 36.24129533 -554.9559892 -8.167934872 89.83386058 -277.4779946 8.025308746 -1.337138042",
    "X4,3": "297.7398851 -1547.101826 37.23153237 -280.2254923 -6.996235045 38.85283506 -267.1438008 6.529815239 -1.498527304",
    "X4,2": "277.4779946 -1791.376132 36.98123771 -347.2828377 -7.392164711 51.29901671 -269.7075585 6.955740334 -1.496470803",
    "X5": "320.8713030 -1536.675110 37.39771091 -252.1690170 -6.893856185 34.94778947 -265.5937802 6.128728878 -1.434849337",
    "X3,3": "264.2581920 -1792.615238 36.85667438 -371.4391414 -7.459278462 54.82457171 -270.9159568 7.220828893 -1.521267495",
    "X4,4": "331.3076700 -1284.846229 37.55313067 -208.5502647 -6.496695001 26.69227218 -263.9961931 5.860894359 -1.425906613",
    "X3,2,2": "244.0637177 -2017.155303 36.56502757 -455.7307460 -7.825592526 70.77552085 -273.9891366 7.637961074 -1.460867809",
    "X6,2,2": "351.9173326 -1521.650120 37.58661259 -221.7200905 -6.774643286 30.70248663 -263.8589705 5.654643418 -1.351202495",
    "X6": "372.2764430 -1261.892271 37.77656510 -176.1713832 -6.337937329 22.48294139 -261.9897714 5.266252962 -1.306509091",
    "X8": "439.9947243 -1228.327316 38.05274079 -139.1677051 -6.134259511 17.68868648 -259.5665046 4.496718823 -1.138914049",
    "X6,4": "405.9683199 -988.7259810 38.02051419 -128.3125516 -5.788326330 14.70833696 -259.6941350 4.686199444 -1.202518075",
    "X10": "538.2249038 -932.1141418 38.40650813 -85.32277915 -5.453031198 9.674157709 -256.4336628 3.531095905 -0.9247888950",
    "X6,6": "480.8077208 -690.4500218 38.37482290 -76.17241925 -5.011615709 7.454737366 -256.5551153 3.709287484 -0.9799750828",
    "X12,2": "590.1833073 -1174.061806 38.43332195 -93.60241425 -5.839377416 11.82652070 -256.3296014 3.377681763 -0.8754559806"}
ORD = 4                                                     # series in eps are kept to eps^3


def smul(a, b):
    return [sum(a[i] * b[n - i] for i in range(n + 1)) for n in range(ORD)]


def sdiv(a, b):
    out = []
    for n in range(ORD):
        out.append((a[n] - sum(out[i] * b[n - i] for i in range(n))) / b[0])
    return out


def near_zero(ds, ws, z, terms):
    """L_0 .. L_3 at z with their first three derivatives in z (as Taylor coefficients), from the series in eps"""
    power = lambda p: sum(d ** p for d in ds) - sum(w ** p for w in ws)
    assert power(1) == 0
    g2, g3 = mp.zeta(2) / 2 * power(2), -mp.zeta(3) / 3 * power(3)      # log of the Gamma ratio = g2 eps^2 + g3 eps^3
    A = [mp.mpf(1), mp.mpf(0), g2, g3]
    lz = mp.log(z)
    zeps = [lz ** n / mp.factorial(n) for n in range(ORD)]
    jets = [[mp.mpf(0)] * ORD for _ in range(4)]            # jets[derivative][power of eps]
    zk = mp.mpf(1)
    for k in range(terms):
        base = smul(A, zeps)
        binom = [mp.mpf(1), 0, 0, 0]                        # the binomial coefficient of k + eps over m
        for m in range(4):
            if m:
                binom = smul(binom, [mp.mpf(k - m + 1) / m, mp.mpf(1) / m, 0, 0])
            term = smul(base, binom)
            for e in range(ORD):
                jets[m][e] += term[e] * zk / z ** m
        num, den = [mp.mpf(1), 0, 0, 0], [mp.mpf(1), 0, 0, 0]
        for d in ds:
            for j in range(1, d + 1):
                num = smul(num, [mp.mpf(d * k + j), mp.mpf(d), 0, 0])
        for w in ws:
            for j in range(1, w + 1):
                den = smul(den, [mp.mpf(w * k + j), mp.mpf(w), 0, 0])
        A = sdiv(smul(A, num), den)
        zk *= z
    tpi = 2j * mp.pi
    return [[tpi ** 3 * jets[m][e] / tpi ** e for m in range(4)] for e in range(ORD)]


def near_top(al, M, delta, terms):
    """the four solutions near the top value at delta, with three derivatives (Taylor coefficients in delta)"""
    P = [Fr(1)]                                             # the product of (x + a) over the exponents, lowest first
    for a in al:
        P = [(P[i - 1] if i else 0) + a * (P[i] if i < len(P) else 0) for i in range(len(P) + 1)]
    S2 = [[1], [0, 1], [0, 1, 1], [0, 1, 3, 1], [0, 1, 7, 6, 1]]       # theta^m = sum of S2[m][i] z^i D^i
    q = [[Fr(0)] * 6 for _ in range(5)]                     # theta^4 - M z P(theta) = sum of q[i](z) D^i
    for i in range(5):
        q[i][i] += S2[4][i]
        for m in range(i, 5):
            q[i][i + 1] -= M * P[m] * S2[m][i]
    mu = 1 / M
    p = []                                                  # the same operator in delta: z = mu (1 - delta)
    for i in range(5):
        co = [Fr(0)] * 7
        for e, c in enumerate(q[i]):
            for j in range(e + 1):
                co[j] += c * mu ** e * math.comb(e, j) * (-1) ** j
        p.append([c * (-1 / mu) ** i for c in co])

    def falling(x, i, skip=None):
        return math.prod(x - t for t in range(i) if t != skip)

    def part(k, x, slope=False):                            # the operator sends delta^x to the sum of part(k, x) delta^(x + k)
        total = Fr(0)
        for i in range(5):
            j = k + kmin - 4 + i
            if 0 <= j < 7 and p[i][j]:
                total += p[i][j] * (sum(falling(Fr(x), i, t) for t in range(i)) if slope else falling(Fr(x), i))
        return total
    live = [k for k in range(12) if any(0 <= k - 4 + i < 7 and p[i][k - 4 + i] for i in range(5))]
    kmin, K = min(live), max(live) - min(live)
    assert [part(0, x) == 0 for x in range(4)] == [True, True, True, False] and part(0, 1, True) == 0

    def solve(a0, a1, a2, b1):                              # sum a_n delta^n + log(delta) sum b_n delta^n
        a, b = [Fr(a0), Fr(a1), Fr(a2)], [Fr(0), Fr(b1)]
        b.append(-sum(part(k, 2 - k) * a[2 - k] + part(k, 2 - k, True) * b[2 - k] for k in range(1, min(K, 2) + 1))
                 / part(0, 2, True))
        for n in range(3, terms):
            b.append(-sum(part(k, n - k) * b[n - k] for k in range(1, min(K, n) + 1)) / part(0, n))
            a.append(-(sum(part(k, n - k) * a[n - k] + part(k, n - k, True) * b[n - k] for k in range(1, min(K, n) + 1))
                       + part(0, n, True) * b[n]) / part(0, n))
        return a, b
    one, lin, sq, lg = solve(1, 0, 0, 0), solve(0, 1, 0, 0), solve(0, 0, 1, 0), solve(0, 0, 0, 1)
    assert all(x == 0 for s in (one, lin, sq) for x in s[1][:40])
    nu = lg[1]                                              # the series beside the logarithm is itself a solution
    shift = nu[2] - lin[0][2]
    assert nu[1] == 1 and all(x + shift * y == z for x, y, z in zip(lin[0][:40], sq[0][:40], nu[:40]))
    d, ld = mp.mpf(delta), mp.log(delta)
    series = lambda s, j: sum(mp.mpf(x.numerator) / x.denominator * math.comb(n, j) * d ** (n - j)
                              for n, x in enumerate(s) if x and n >= j)
    logs = [ld] + [(-1) ** (r - 1) / (r * d ** r) for r in range(1, 4)]
    rows = []
    for a, b in ((one[0], None), (nu, None), (sq[0], None), lg):
        rows.append([series(a, m) + (sum(series(b, j) * logs[m - j] for j in range(m + 1)) if b else 0)
                     for m in range(4)])
    return rows


def matrix(al, ds, ws, c2, delta=mp.mpf("0.5"), terms=230):
    """the matrix T and the nine constants of a family"""
    M = ht.top(ds, ws)
    kappa = Fr(math.prod(ds), math.prod(ws))
    assert kappa.denominator == 1
    kappa = int(kappa)
    sigma = mp.mpf(kappa % 2) / 2
    mu = mp.mpf(M.denominator) / M.numerator
    L = near_zero(ds, ws, mu * (1 - delta), terms)
    L = [[L[e][m] * (-mu) ** m for m in range(4)] for e in range(4)]           # derivatives in delta
    first = [[kappa * L[3][m] + mp.mpf(c2) / 12 * L[1][m] for m in range(4)],
             [-kappa * L[2][m] + sigma * L[1][m] for m in range(4)], L[0], L[1]]
    T = mp.matrix(first) * mp.matrix(near_top(al, M, delta, terms)) ** -1
    tpi = 2j * mp.pi
    shape = [T[0, 0], T[0, 1] - mp.sqrt(kappa) * tpi ** 2, T[0, 2], T[0, 3], T[1, 3], T[3, 3],
             T[2, 3] + mp.sqrt(kappa) * tpi]
    c = dict(wp=T[3, 0], ap=T[3, 1], ep=T[3, 2], b=T[2, 0], c=T[2, 1], d=T[2, 2])
    c.update(wm=T[1, 0] - sigma * c["wp"], am=T[1, 1] - sigma * c["ap"], em=T[1, 2] - sigma * c["ep"])
    legendre = [c["wp"] * c["em"] - c["wm"] * c["ep"] + tpi ** 3 * kappa / 2,
                c["wp"] * c["am"] - c["wm"] * c["ap"] + tpi ** 2 * mp.sqrt(kappa) * c["b"]]
    real = {k: (v.real if k in ("wp", "ap", "ep") else v.imag) for k, v in c.items()}
    stray = max(abs(v.imag if k in ("wp", "ap", "ep") else v.real) for k, v in c.items())
    return real, kappa, max(abs(x) for x in shape + legendre + [stray])


def slopes(form, digits=46):
    """L'(g, 2) and L''(g, 2) of a form of weight 4, from its coefficients and the sign of its mirror symmetry"""
    N, eps, a = form["level"], form["sign"], form["a"]
    root = mp.sqrt(N)
    scale = (root / (2 * mp.pi)) ** 2
    if eps == 1 and form["rank"] == 0:                      # the completed function is even about s = 2
        return -ht.series_values(form, digits)[1] * (mp.log(root / (2 * mp.pi)) + mp.digamma(2)), None
    first = second = mp.mpf(0)
    for n, an in enumerate(a, start=1):
        c = 2 * mp.pi * n / root
        if c > (digits + 12) * mp.log(10):
            break
        if an and eps == -1:                                # the integral of t log(t) exp(-c t) from 1
            first += an * (mp.exp(-c) + mp.e1(c)) / c ** 2
        elif an:                                            # the integral of t log(t)^2 exp(-c t) from 1
            second += an * mp.quad(lambda t: t * mp.log(t) ** 2 * mp.exp(-c * t), mp.linspace(1, 1 + 140 / c, 8))
    else:
        raise SystemExit("not enough coefficients")
    return 2 * first / scale, (2 * second / scale if eps == 1 else None)


def pari_slope(label):
    """L'(g, 2) by PARI, for the check"""
    import cypari
    pari = cypari.pari
    pari.allocatemem(2 * 10 ** 9)
    form = ht.forms([label])[label]
    space = pari.mfinit([form["level"], 4], 0)
    for g in pari.mfeigenbasis(space):
        co = pari.mfcoefs(g, 40)
        if all(co[n] == form["a"][n - 1] for n in range(1, 41)):
            return mp.mpf(str(pari.lfun(pari.lfunmf(space, g), 2, 1)))
    raise SystemExit("form not found")


def main():
    mp.mp.dps = DPS
    stored = {f["family"]: f for f in json.load(open(os.path.join(HERE, "hypergeometric_test.json")))["families"]}
    forms = ht.forms([f["twisted"] for f in stored.values()])
    rows, worst, table_hits, table_all = [], 0, 0, 0
    for name, al, ds, ws in ht.FAMILIES:
        f = stored[name]
        mp.mp.dps = DPS + 15
        c, kappa, off = matrix(al, ds, ws, C2[name])
        mp.mp.dps = DPS
        worst = max(worst, off)
        W = -c["b"] / (2 * mp.pi) ** 3
        assert abs(W - mp.mpf(f["W"])) < mp.mpf(10) ** -40
        for key, text in zip(("wp", "wm", "ap", "am", "ep", "em", "b", "c", "d"), TABLE2[name].split()):
            table_all += 1
            table_hits += abs(c[key] / mp.mpf(text) - 1) < mp.mpf(10) ** -9
        root = 2 * mp.pi * mp.sqrt(kappa)
        X = (c["b"] * c["am"] - c["c"] * c["wm"]) / (root * c["wm"])
        first, second = slopes(forms[f["twisted"]])
        Y = root * (second if f["rank"] == 2 else first) / c["wm"]
        basis = [1 + X, Y, mp.log(2), mp.log(3), mp.log(5)]
        rel = mp.pslq(basis, maxcoeff=10 ** 5, maxsteps=10 ** 5, tol=mp.mpf(10) ** -40)
        row = dict(family=name, kappa=kappa, card=f["card"], twisted=f["twisted"], rank=f["rank"], W=mp.nstr(W, 40),
                   X=mp.nstr(X, 40), slope=mp.nstr(first, 40), second=None if second is None else mp.nstr(second, 40),
                   constants={k: mp.nstr(v, 42) for k, v in c.items()}, relation=None)
        if rel and rel[0]:
            r, l2, l3, l5 = (Fr(x, rel[0]) for x in rel[1:])
            row.update(relation=[str(x) for x in (r, l2, l3, l5)],
                       residue=mp.nstr(abs(sum(x * y for x, y in zip(rel, basis)) / rel[0]), 3))
        rows.append(row)
    q = matrix(*[(al, ds, ws, C2[n]) for n, al, ds, ws in ht.FAMILIES if n == "X5"][0])[0]
    quintic = sum(abs(q[k] - mp.mpf(v)) < mp.mpf(10) ** -35 for k, v in QUINTIC.items())
    check = abs(pari_slope("25.4.a.a") - mp.mpf(rows[0]["slope"]))

    print("   checks")
    print(f"      the shape of the matrix, two quadratic relations and real or imaginary entries: largest miss {mp.nstr(worst, 3)}")
    print(f"      the nine constants of the quintic against 39 printed digits: {quintic} of {len(QUINTIC)}")
    print(f"      the constants against Table 2 of arXiv:2203.09426 to 9 digits: {table_hits} of {table_all}")
    print(f"      L'(25.4.a.a, 2) = {rows[0]['slope'][:18]} against PARI: difference {mp.nstr(check, 3)}")
    print("\n   1 + X + r Y + l2 log 2 + l3 log 3 + l5 log 5 = 0")
    for r in rows:
        tail = (f"r = {r['relation'][0]:>6s}   logs {r['relation'][1]:>2s}, {r['relation'][2]:>2s}, {r['relation'][3]:>3s}   "
                f"residue {r['residue']}") if r["relation"] else "no relation (with L'' in place of L')"
        print(f"      {r['family']:9s} {r['twisted']:10s} rank {r['rank']}   X = {r['X'][:16]}   L' = {r['slope'][:14]:>14s}   {tail}")
    one = [r for r in rows if r["rank"] == 1]
    print(f"\n   rank 1: the slope formula holds at {sum(bool(r['relation']) and r['relation'][0] != '0' for r in one)} of {len(one)} families")
    print(f"   rank 0: a relation without the slope at {sum(bool(r['relation']) and r['relation'][0] == '0' for r in rows if r['rank'] == 0)} of 1")
    print(f"   rank 2: a relation with the second derivative at {sum(bool(r['relation']) for r in rows if r['rank'] == 2)} of 1")
    json.dump(rows, open(os.path.join(HERE, "slope_formula.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
