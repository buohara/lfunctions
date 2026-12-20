"""The slope formula at the top value of the cells of the scan, the gluon surface among them.

    python3 slope_cells.py          about 3 minutes on 4 processors; writes slope_cells.json

`slope_formula.py` tests the formula on the 14 hypergeometric families with the constants in the conventions of
the literature, which need three whole numbers of each family (kappa, c2, chi). A cell of the generator comes with
its recurrence alone. This script builds the same four constants from the recurrence and reads the three numbers
off the solutions.

The construction, for a recurrence sum_k P_k(n) c_(n-k) = 0 with P_0 = n^4 and top value M (z = 1/M):

    near zero     P0, P1, P2, P3: the coefficients of eps^0 .. eps^3 of sum c_n(eps) z^(n + eps), with c_0 = 1 and
                  the recurrence at n + eps. P0 is the return sum y0, and Pm has log^m z.
    near the top  with delta = 1 - M z:  1 + O(delta^3),  nu = delta + ..,  delta^2 + ..,  nu log(delta) + O(delta^3).
    S             the 4 by 4 matrix with Pj = sum_k S[j][k] (solution k near the top). It is real.

Three numbers are read from S. rho = 4 pi^2 S[0][3] is the strength of the logarithm of y0 at the top value. The
solution that vanishes at the top value is P3 - (2 pi)^2 (u/24) P1 + v zeta(3) P0, and this fixes u and v by two
equations and leaves four as a check. For a hypergeometric family rho^2 = kappa, u = c2/kappa and v = chi/kappa.
The four constants and the two quantities of the formula are

    B = -(2 pi)^3 S[0][0]                               C = -(2 pi)^3 S[0][1]
    V = -2 pi S[2][0] - (2 pi)^3 (u/24) S[0][0]         A = -2 pi S[2][1] - (2 pi)^3 (u/24) S[0][1]
    X = (B A - C V) / (2 pi rho V)                      Y = 2 pi rho L'(g, 2) / V

with g the twisted card. V here is the V of `slope_formula.py` divided by kappa, so the fraction r of that script
is kappa times the fraction here. The formula is 1 + X + r Y + logarithms = 0.

A cell whose walks have lengths in multiples of g is taken in the variable z^g.

Checks: the quintic from its recurrence alone gives rho^2 = 5, u = 10, v = -40 (kappa = 5, c2 = 50, chi = -200)
and the X of `slope_formula.py`; the top value W = S[0][0] agrees with the scan; the four spare equations for u
and v hold.
"""
import json
import math
import os
import sys
from fractions import Fraction as Fr
from multiprocessing import Pool

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import hypergeometric_test as ht
import return_sum_scan as rs
import slope_formula as sf

DPS, ORD, TERMS = 50, 4, 230
CASES = [  # cell, top value, twisted card, its rank, primes of the logarithms
    ("S33", 18, "114.4.a.d", 1, [2, 3, 7, 19]), ("F3^2", 12, "102.4.a.c", 1, [2, 3, 5, 7, 17]),
    ("f3^2", 6, "54.4.a.a", 1, [2, 3, 5, 7]), ("F5", 10, "350.4.a.r", 1, [2, 3, 5, 7]),
    ("R5", 25, "150.4.a.e", 1, [2, 3, 5, 7]), ("K^3 Q", 6, "96.4.a.b", 1, [2, 3, 5, 7]),
    ("K^4", 8, "6.4.a.a", 0, [2, 3, 5, 7]), ("Q R4", 16, "6.4.a.a", 0, [2, 3, 5, 7])]


def smul(a, b):
    return [sum(a[i] * b[n - i] for i in range(n + 1)) for n in range(ORD)]


def frobenius(rec, terms):
    """c_n(eps) to eps^3 as exact fractions, with c_0 = 1"""
    assert rec[0][1:] == [0, 0, 0, 0], "the recurrence does not start with n^4"

    def P(k, n):                                            # P_k(n + eps) as a series in eps
        out = [Fr(0)] * ORD
        for i, a in enumerate(rec[k]):
            for m in range(min(4 - i, ORD - 1) + 1):
                out[m] += a * math.comb(4 - i, m) * Fr(n) ** (4 - i - m)
        return out
    c = [[Fr(1), Fr(0), Fr(0), Fr(0)]]
    for n in range(1, terms):
        total = [Fr(0)] * ORD
        for k in range(1, min(len(rec) - 1, n) + 1):
            total = [x + y for x, y in zip(total, smul(P(k, n), c[n - k]))]
        lead = P(0, n)
        inv = [1 / lead[0]]
        for m in range(1, ORD):
            inv.append(-sum(inv[i] * lead[m - i] for i in range(m)) / lead[0])
        c.append([-x for x in smul(total, inv)])
    return c


def near_zero(c, z):
    """P0 .. P3 at z, each with three derivatives as Taylor coefficients"""
    lz = mp.log(z)
    zeps = [lz ** n / mp.factorial(n) for n in range(ORD)]
    jets = [[mp.mpf(0)] * ORD for _ in range(4)]
    zk = mp.mpf(1)
    for k, ck in enumerate(c):
        base = smul([mp.mpf(x.numerator) / x.denominator for x in ck], zeps)
        binom = [mp.mpf(1), 0, 0, 0]
        for m in range(4):
            if m:
                binom = smul(binom, [mp.mpf(k - m + 1) / m, mp.mpf(1) / m, 0, 0])
            term = smul(base, binom)
            for e in range(ORD):
                jets[m][e] += term[e] * zk / z ** m
        zk *= z
    return [[jets[m][e] for m in range(4)] for e in range(ORD)]


def near_top(rec, M, delta, terms):
    """the four solutions near the top value at delta, each with three derivatives"""
    q = [[Fr(x) for x in row] for row in rs.operator(rec)]
    mu = 1 / Fr(M)
    size = len(q[0]) + 1
    p = []                                                  # the operator in delta: z = mu (1 - delta)
    for i in range(5):
        co = [Fr(0)] * size
        for e, cf in enumerate(q[i]):
            for j in range(e + 1):
                co[j] += cf * mu ** e * math.comb(e, j) * (-1) ** j
        p.append([x * (-1 / mu) ** i for x in co])

    def falling(x, i, skip=None):
        return math.prod(x - t for t in range(i) if t != skip)
    live = [k for k in range(size + 5) if any(0 <= k - 4 + i < size and p[i][k - 4 + i] for i in range(5))]
    kmin, K = min(live), max(live) - min(live)

    def part(k, x, slope=False):                            # delta^x goes to the sum over k of part(k, x) delta^(x + k)
        total = Fr(0)
        for i in range(5):
            j = k + kmin - 4 + i
            if 0 <= j < size and p[i][j]:
                total += p[i][j] * (sum(falling(Fr(x), i, t) for t in range(i)) if slope else falling(Fr(x), i))
        return total
    assert [part(0, x) == 0 for x in range(4)] == [True, True, True, False] and part(0, 1, True) == 0

    def solve(a0, a1, a2, b1):                              # sum a_n delta^n + log(delta) sum b_n delta^n
        a, b = [Fr(a0), Fr(a1), Fr(a2)], [Fr(0), Fr(b1)]
        b.append(-sum(part(k, 2 - k) * a[2 - k] + part(k, 2 - k, True) * b[2 - k] for k in range(1, min(K, 2) + 1))
                 / part(0, 2, True))
        for n in range(3, terms):
            b.append(-sum(part(k, n - k) * b[n - k] for k in range(1, min(K, n) + 1)) / part(0, n))
            a.append(-(sum(part(k, n - k) * a[n - k] + part(k, n - k, True) * b[n - k] for k in range(1, min(K, n) + 1))
                       + part(0, n, True) * b[n]) / part(0, n))
        for n in (1, 2):                                    # the two lowest orders hold as well
            assert sum(part(k, n - k) * b[n - k] for k in range(min(K, n) + 1)) == 0
            assert sum(part(k, n - k) * a[n - k] + part(k, n - k, True) * b[n - k] for k in range(min(K, n) + 1)) == 0
        return a, b
    one, lin, sq, lg = solve(1, 0, 0, 0), solve(0, 1, 0, 0), solve(0, 0, 1, 0), solve(0, 0, 0, 1)
    assert all(x == 0 for s in (one, lin, sq) for x in s[1][:40])
    nu = lg[1]
    shift = nu[2] - lin[0][2]
    assert nu[1] == 1 and all(x + shift * y == z for x, y, z in zip(lin[0][:40], sq[0][:40], nu[:40]))
    d, ld = mp.mpf(delta), mp.log(delta)
    series = lambda s, j: sum(mp.mpf(x.numerator) / x.denominator * math.comb(n, j) * d ** (n - j)
                              for n, x in enumerate(s) if x and n >= j)
    logs = [ld] + [(-1) ** (r - 1) / (r * d ** r) for r in range(1, 4)]
    return [[series(a, m) + (sum(series(b, j) * logs[m - j] for j in range(m + 1)) if b else 0) for m in range(4)]
            for a, b in ((one[0], None), (nu, None), (sq[0], None), lg)]


def matrix(rec, M, delta=mp.mpf("0.5")):
    mp.mp.dps = DPS + 15
    mu = mp.mpf(1) / M
    zero = near_zero(frobenius(rec, TERMS), mu * (1 - delta))
    zero = [[zero[e][m] * (-mu) ** m for m in range(4)] for e in range(4)]
    S = mp.matrix(zero) * mp.matrix(near_top(rec, M, delta, TERMS)) ** -1
    assert max(abs(S[i, j].imag) for i in range(4) for j in range(4)) < mp.mpf(10) ** -50
    return [[S[i, j].real for j in range(4)] for i in range(4)]


def constants(S):
    """rho, u, v, the miss of the four spare equations, and W, B, C, V, A, X"""
    tp = 2 * mp.pi
    rho = 4 * mp.pi ** 2 * S[0][3]
    eq = mp.matrix([[mp.zeta(3) * S[0][k], -tp ** 2 / 24 * S[1][k]] for k in (0, 3)])
    v, u = mp.lu_solve(eq, mp.matrix([-S[3][k] for k in (0, 3)]))
    miss = max(abs(v * mp.zeta(3) * S[0][2] - tp ** 2 * u / 24 * S[1][2] + S[3][2]), abs(S[1][3]))
    B, C = -tp ** 3 * S[0][0], -tp ** 3 * S[0][1]
    V, A = -tp * S[2][0] - tp ** 3 * u / 24 * S[0][0], -tp * S[2][1] - tp ** 3 * u / 24 * S[0][1]
    return dict(rho=rho, u=u, v=v, miss=miss, W=S[0][0], B=B, C=C, V=V, A=A, X=(B * A - C * V) / (tp * rho * V),
                wp=-tp ** 2 * S[1][0])                      # the real period, w+ of the literature


def recurrence(name):
    """the recurrence of a cell in the variable z^g, and g"""
    cells = {x["cell"]: x for x in json.load(open(os.path.join(HERE, "cell_generator.json")))["cells"]}
    cell = cells[name]
    c = rs.cell_walks(cell["blocks"], 6 * cell["shifts"] + 60)
    g = 0
    for j, x in enumerate(c):
        if x:
            g = math.gcd(g, j)
    r = cell["shifts"] // g
    c = rs.cell_walks(cell["blocks"], g * (6 * r + 60))[::g]
    return rs.find_recurrence(tuple(c), r), g, 4 if "Q" in cell["blocks"] else 1


def fraction(x, top=2000):
    f = Fr(float(x)).limit_denominator(top)
    return str(f) if abs(x - mp.mpf(f.numerator) / f.denominator) < mp.mpf(10) ** -40 else None


def case(args):
    name, M, label, rank, primes, form = args
    if name == "X5":
        rec, g, scale = rs.find_recurrence(tuple(int(ht.walk([5], [1] * 5, n)) for n in range(80)), 1), 1, 1
    else:
        rec, g, scale = recurrence(name)
    S = matrix(rec, (scale * M) ** g)
    mp.mp.dps = DPS
    c = constants(S)
    first, _ = sf.slopes(form)
    Y = 2 * mp.pi * c["rho"] * first / c["V"]
    basis = [1 + c["X"], Y] + [mp.log(p) for p in primes]
    rel = mp.pslq(basis, maxcoeff=10 ** 5, maxsteps=10 ** 5, tol=mp.mpf(10) ** -38)
    row = dict(cell=name, M=M, variable=f"z^{g}" if g > 1 else "z", shifts=len(rec) - 1, twisted=label, rank=rank,
               rho2=fraction(c["rho"] ** 2), u=fraction(c["u"]), v=fraction(c["v"]), miss=mp.nstr(c["miss"], 3),
               slope=mp.nstr(first, 40), Y=mp.nstr(Y, 40), relation=None,
               **{k: mp.nstr(c[k], 42) for k in ("W", "B", "C", "V", "A", "X", "wp")})
    if rel and rel[0]:
        row.update(relation={"r": str(Fr(rel[1], rel[0])), **{str(p): str(Fr(x, rel[0])) for p, x in zip(primes, rel[2:]) if x}},
                   residue=mp.nstr(abs(sum(x * y for x, y in zip(rel, basis)) / rel[0]), 3))
    return row


def main():
    forms = ht.forms([c[2] for c in CASES] + ["25.4.a.a"])
    jobs = [("X5", 3125, "25.4.a.a", 1, [2, 3, 5])] + CASES
    with Pool(4) as pool:
        rows = pool.map(case, [j + (forms[j[2]],) for j in jobs], chunksize=1)
    mp.mp.dps = DPS
    q, rows = rows[0], rows[1:]
    stored = {r["family"]: r for r in json.load(open(os.path.join(HERE, "slope_formula.json")))}["X5"]
    scan = {(r["cell"], r["M"]): r for r in json.load(open(os.path.join(HERE, "return_sum_scan.json")))}
    print("   checks")
    print(f"      the quintic from its recurrence alone: rho^2 = {q['rho2']}, u = {q['u']}, v = {q['v']}; "
          f"X differs from slope_formula.py by {mp.nstr(abs(mp.mpf(q['X']) - mp.mpf(stored['X'])), 3)}; "
          f"r = {q['relation']['r']} = (125/6)/5")
    print(f"      W against the scan to 40 digits: "
          f"{sum(abs(mp.mpf(r['W']) - mp.mpf(scan[(r['cell'], r['M'])]['re'])) < mp.mpf(10) ** -40 for r in rows)} of {len(rows)}")
    print(f"      the spare equations for u and v: largest miss {max(float(r['miss']) for r in rows + [q]):.1e}")
    print("\n   1 + X + r Y + logarithms = 0")
    for r in rows:
        rel = r["relation"]
        tail = "no relation" if not rel else "r = " + rel["r"] + "".join(f",  {v} log {p}" for p, v in rel.items() if p != "r") \
            + f"   residue {r['residue']}"
        print(f"      {r['cell']:6s} at {r['M']:2d}  {r['twisted']:10s} rank {r['rank']}  rho^2 = {r['rho2']:>7s}  u = {r['u']:>5s}  "
              f"v = {r['v']:>6s}  W = {r['W'][:14]}  L' = {r['slope'][:12]}  {tail}")
    one = [r for r in rows if r["rank"] == 1]
    zero = [r for r in rows if r["rank"] == 0]
    print(f"\n   rank 1: the slope formula holds at {sum(bool(r['relation']) and r['relation']['r'] != '0' for r in one)} of {len(one)} top values")
    print(f"   rank 0: a relation without the slope at {sum(bool(r['relation']) and r['relation']['r'] == '0' for r in zero)} of {len(zero)}")
    json.dump(rows, open(os.path.join(HERE, "slope_cells.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
