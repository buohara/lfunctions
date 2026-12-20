"""The node rule tested on the 14 hypergeometric families.

    python3 hypergeometric_test.py      the checks, the table, the tally and the ties (about 2 minutes; needs the
                                        results of return_sum_scan.py and node_rule.py)

The families. Each family is a cell whose blocks are tied by a product in place of a sum. A block with whole-number
weights w_1 .. w_k of sum d is the set  y_1 + ... + y_k = 1, and the cell is the product of its blocks with

    (product over all blocks and all i of  y_i ^ w_i)  =  z.

Its walk numbers are A_n = product of (d n)! over the blocks / product of (w_i n)! over all weights, and its series is

    y0(z) = sum of A_n z^n = 4F3(a_1, a_2, a_3, a_4; 1, 1, 1; M z),      M = product of d^d / product of w^w.

There are 14 such cells with four exponents a_i and a level set of three dimensions. The one special value besides
z = 0 is z = 1/M, the top value, and the number there is W = 4F3(a; 1, 1, 1; 1). Three of the 14 are cells of the
generator: f5 = X5, Q f4 = X8 and Q F4 = X4,2. The gluon surface of three faces with tr U alone is X3,3.

Where the equations come from, and the checks before counting.
  - The walk numbers: the constant term of (y_1 + ... + y_k)^(dn) on the block is the multinomial number
    (dn)! / product of (w_i n)!. Check: A_n = M^n (a_1)_n (a_2)_n (a_3)_n (a_4)_n / n!^4 for n = 1 to 5.
  - One limit by hand: the block (1, 1) alone has A_n = (2n)!/n!^2 and series 1/sqrt(1 - 4z), which is singular
    exactly at z = 1/4 = 1/M.
  - The count modulo p: the number of solutions of the cell over the whole numbers modulo p, written with Gauss sums
    (Beukers, Cohen and Mellit). Check: it equals the trace of PARI's Euler factor at ordinary values of z.
  - The node: at z = 1/M the level set has one node, at y_i = w_i/d. The second-order part of
    sum of w_i log y_i there is -(d^2/2) sum of (dy_i)^2 / w_i on dy_1 + ... + dy_k = 0, and its determinant is
    (product of d over the blocks)(product of all w) up to squares. The character of the node is the quadratic
    character of that number. Check: at z = 1/M the count is a_p + chi(p) p with the same chi.

The rule under test (node_rule.py): the top value is a value of the card exactly when the card twisted by the
character of the node has rank 0.
"""
import json
import math
import os
import sys
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)

FAMILIES = [  # name, exponents, the sums d of the blocks, all the weights w
    ("X5", (Fr(1, 5), Fr(2, 5), Fr(3, 5), Fr(4, 5)), [5], [1] * 5),
    ("X10", (Fr(1, 10), Fr(3, 10), Fr(7, 10), Fr(9, 10)), [10], [5, 2, 1, 1, 1]),
    ("X2,2,2,2", (Fr(1, 2),) * 4, [2] * 4, [1] * 8),
    ("X3,3", (Fr(1, 3), Fr(1, 3), Fr(2, 3), Fr(2, 3)), [3, 3], [1] * 6),
    ("X3,2,2", (Fr(1, 3), Fr(1, 2), Fr(1, 2), Fr(2, 3)), [3, 2, 2], [1] * 7),
    ("X4,2", (Fr(1, 4), Fr(1, 2), Fr(1, 2), Fr(3, 4)), [4, 2], [1] * 6),
    ("X8", (Fr(1, 8), Fr(3, 8), Fr(5, 8), Fr(7, 8)), [8], [4, 1, 1, 1, 1]),
    ("X6", (Fr(1, 6), Fr(1, 3), Fr(2, 3), Fr(5, 6)), [6], [2, 1, 1, 1, 1]),
    ("X12,2", (Fr(1, 12), Fr(5, 12), Fr(7, 12), Fr(11, 12)), [12, 2], [6, 4, 1, 1, 1, 1]),
    ("X4,4", (Fr(1, 4), Fr(1, 4), Fr(3, 4), Fr(3, 4)), [4, 4], [2, 2, 1, 1, 1, 1]),
    ("X4,3", (Fr(1, 4), Fr(1, 3), Fr(2, 3), Fr(3, 4)), [4, 3], [2, 1, 1, 1, 1, 1]),
    ("X6,4", (Fr(1, 6), Fr(1, 4), Fr(3, 4), Fr(5, 6)), [6, 4], [3, 2, 2, 1, 1, 1]),
    ("X6,6", (Fr(1, 6), Fr(1, 6), Fr(5, 6), Fr(5, 6)), [6, 6], [3, 3, 2, 2, 1, 1]),
    ("X6,2,2", (Fr(1, 6), Fr(1, 2), Fr(1, 2), Fr(5, 6)), [6, 2, 2], [3, 2, 1, 1, 1, 1, 1]),
]
COUNT_PRIMES = 20          # the primes 11 .. 97 for the character of the node
PERIODS_TOP = 216          # PARI's periods between cusps fit in 2 GB up to this level; above it the series is used


def top(ds, ws):
    return Fr(math.prod(d ** d for d in ds), math.prod(w ** w for w in ws))


def walk(ds, ws, n):
    return Fr(math.prod(math.factorial(d * n) for d in ds), math.prod(math.factorial(w * n) for w in ws))


def squarefree(n):
    s = 1
    for q in range(2, n + 1):
        e = 0
        while n % q == 0:
            n //= q
            e += 1
        if e % 2:
            s *= q
    return s


def generator(p):
    fac = [q for q in range(2, p) if (p - 1) % q == 0 and all(q % r for r in range(2, q))]
    return next(g for g in range(2, p) if all(pow(g, (p - 1) // q, p) != 1 for q in fac))


def trace(ds, ws, t, p):
    """the count of solutions modulo p at z = t/M, as the finite hypergeometric sum of Beukers, Cohen and Mellit"""
    n = p - 1
    g = generator(p)
    log = {pow(g, k, p): k for k in range(n)}
    psi = np.exp(2j * np.pi * np.array([pow(g, k, p) for k in range(n)]) / p)
    gauss = n * np.fft.ifft(psi)                       # gauss[m] = sum over x of omega(x)^m psi(x)
    M = top(ds, ws)
    eps = (-1) ** sum(ws)
    arg = (eps * t.numerator * M.denominator * pow(t.denominator * M.numerator, -1, p)) % p
    m = np.arange(n)
    term = np.exp(2j * np.pi * log[arg] * m / n)
    s = np.minimum(sum(((x * m) % n == 0).astype(int) for x in ds), sum(((x * m) % n == 0).astype(int) for x in ws))
    term = term * float(p) ** (s - s[0])
    for x in ds:
        term = term * gauss[(x * m) % n]
    for x in ws:
        term = term * gauss[(-x * m) % n]
    return (-1) ** (len(ds) + len(ws)) * term.sum() / (1 - p)


def forms(labels):
    """level, sign, rank and the first 1000 coefficients of each form, from the LMFDB mirror"""
    path = os.path.join(ROOT, "data", "lmfdb", "form_series.json")
    store = json.load(open(path)) if os.path.exists(path) else {}
    need = [x for x in labels if x not in store]
    if need:
        import psycopg2
        from route.identify import MIRROR
        cur = psycopg2.connect(**MIRROR).cursor()
        cur.execute("select label, level, fricke_eigenval, analytic_rank, traces from mf_newforms where label = any(%s)",
                    (need,))
        for label, level, fricke, rank, traces in cur.fetchall():
            store[label] = dict(level=int(level), sign=int(fricke), rank=int(rank), a=[int(x) for x in traces])
        os.makedirs(os.path.dirname(path), exist_ok=True)
        json.dump(store, open(path, "w"))
    return store


def series_values(form, digits=46):
    """L(1) and L(2) of a form of weight 4 from its coefficients and the sign of its mirror symmetry"""
    N, eps, a = form["level"], form["sign"], form["a"]
    with mp.workdps(digits + 10):
        root = mp.sqrt(N)
        out = []
        for s in (1, 2):
            total = mp.mpf(0)
            for n, an in enumerate(a, start=1):
                c = 2 * mp.pi * n / root
                if c > (digits + 12) * mp.log(10):
                    break
                if an:
                    total += an * (c ** -s * mp.gammainc(s, c) + eps * c ** -(4 - s) * mp.gammainc(4 - s, c))
            else:
                raise SystemExit("not enough coefficients")
            out.append(total / ((root / (2 * mp.pi)) ** s * mp.gamma(s)))
        return out


def top_value(al, M):
    """W = 4F3(a; 1, 1, 1; 1), by the equation of the family continued from z = 0 to z = 1/M"""
    import return_sum_scan as rs
    poly = [Fr(1)]                                     # (n - 1 + a1)(n - 1 + a2)(n - 1 + a3)(n - 1 + a4)
    for a in al:
        poly = [x + y for x, y in zip(poly + [Fr(0)], [Fr(0)] + [c * (a - 1) for c in poly])]
    L = math.lcm(*[c.denominator for c in poly])
    rec = [[L, 0, 0, 0, 0], [int(-M * L * c) for c in poly]]        # n^4 A_n = M (n - 1 + a1) ... A_(n-1)
    W, digits = rs.return_sum(rec, mp.mpf(1) / M, [mp.mpc(0), mp.mpc(mp.mpf(1) / M)])
    with mp.workdps(25):
        direct = mp.hyper([mp.mpf(a.numerator) / a.denominator for a in al], [1, 1, 1], 1)
    assert abs(W.imag) < mp.mpf(10) ** -45 and abs(W.real - direct) < mp.mpf(10) ** -20
    return W.real, digits


def main():
    import cypari
    import cell_generator as cg
    import node_rule as nr
    import return_sum_scan as rs
    pari = cypari.pari
    labels, levels, ap = cg.tables()[4]
    table = (labels, levels, ap, {x: i for i, x in enumerate(labels)}, cg.PRIMES)
    mp.mp.dps = rs.DPS

    print("Checks")
    ok = sum(all(walk(ds, ws, n) == top(ds, ws) ** n * math.prod(math.prod(a + k for k in range(n)) for a in al)
                 / math.factorial(n) ** 4 for n in range(1, 6)) for _, al, ds, ws in FAMILIES)
    print(f"   the walk numbers are those of the hypergeometric series, n = 1 to 5: {ok} of {len(FAMILIES)} families")
    with mp.workdps(20):
        z = mp.mpf(1) / 5
        one = mp.nsum(lambda n: mp.binomial(2 * n, n) * z ** n, [0, mp.inf]) - 1 / mp.sqrt(1 - 4 * z)
    print(f"   one block (1, 1): sum of (2n)!/n!^2 z^n - 1/sqrt(1 - 4z) at z = 1/5: {mp.nstr(abs(one), 2)}; "
          f"singular at z = 1/4 = 1/M")
    fam = {name: (ds, ws) for name, _, ds, ws in FAMILIES}
    same = 0
    for blocks, name, g in ((["f5"], "X5", 5), (["Q", "f4"], "X8", 4), (["Q", "F4"], "X4,2", 2)):
        c = rs.cell_walks(blocks, 6 * g + 1)
        same += all(c[j] == (walk(*fam[name], j // g) if j % g == 0 else 0) for j in range(6 * g + 1))
    print(f"   three cells of the generator are hypergeometric families, f5 = X5, Q f4 = X8 and Q F4 = X4,2: "
          f"the same walk numbers at {same} of 3")
    good = tried = 0
    for name, al, ds, ws in FAMILIES:
        H = "hgminit([" + ",".join(str(a) for a in al) + "])"
        for p in (11, 13, 17, 19, 23, 29):
            for t in (Fr(2), Fr(3), Fr(1, 2), Fr(5, 7)):
                if (t.numerator * t.denominator * (t.numerator - t.denominator)) % p == 0:
                    continue
                ours = trace(ds, ws, t, p)
                theirs = -int(pari(f"polcoef(hgmeulerfactor({H}, {1 / t}, {p}), 1)"))
                tried += 1
                good += abs(ours - theirs) < 1e-6
    print(f"   the count modulo p against PARI's Euler factor at ordinary values: {good} of {tried}")

    rows, chi_good, chi_tried = [], 0, 0
    for name, al, ds, ws in FAMILIES:
        H = "hgminit([" + ",".join(str(a) for a in al) + "])"
        a = np.array([-int(pari(f"polcoef(hgmeulerfactor({H}, 1, {p}), 1)")) for p in cg.PRIMES])
        match = [labels[i] for i in range(len(labels)) if np.array_equal(ap[i], a)]
        chi = []
        for p, x in zip(cg.PRIMES[:COUNT_PRIMES], a):
            c = (trace(ds, ws, Fr(1), p) - int(x)) / p
            chi.append(round(c.real) if abs(c - round(c.real)) < 1e-6 and abs(round(c.real)) == 1 else None)
        chi_tried += len(chi)
        chi_good += sum(c is not None for c in chi)
        hand = squarefree(math.prod(ds) * math.prod(ws))
        hand = hand if hand % 4 == 1 else 4 * hand
        fit = [d for d in nr.discriminants(210) if all(nr.kron(d, p) == c for p, c in zip(cg.PRIMES, chi))]
        card = match[0] if len(match) == 1 else None
        twisted = nr.twisted_label(card, hand, table) if card else []
        rows.append(dict(family=name, exponents=[str(x) for x in al], blocks=ds, weights=ws, top=int(top(ds, ws)),
                         card=card, character=hand, counted=fit, twisted=twisted[0] if len(twisted) == 1 else None))
    print(f"   the card at the top value is one form of the LMFDB (32 primes): "
          f"{sum(r['card'] is not None for r in rows)} of {len(rows)}")
    print(f"   the count at the top value is a_p + chi(p) p with chi(p) = 1 or -1: {chi_good} of {chi_tried}")
    print(f"   the character from the count equals the determinant by hand: "
          f"{sum(r['counted'] == [r['character']] for r in rows)} of {len(rows)}")
    print(f"   the twisted card is one form of the LMFDB: {sum(r['twisted'] is not None for r in rows)} of {len(rows)}")

    # the values of the cards: by the series for every form, and PARI's periods between cusps for the small levels
    def relatives(label):
        out = [label]
        for d in (-4, -3):
            t = nr.twisted_label(label, d, table)
            if len(t) == 1 and t[0] not in out:
                out.append(t[0])
        return out
    every = sorted({x for r in rows for lab in (r["card"], r["twisted"]) for x in relatives(lab)})
    info = forms(every)
    small = sorted({lab for r in rows for lab in (r["card"], r["twisted"]) if info[lab]["level"] <= PERIODS_TOP})
    stored = rs.card_numbers(small)
    mp.mp.dps = 46
    values = {lab: series_values(info[lab]) for lab in every}
    agree = sum(abs(values[lab][0] - mp.mpf(stored[lab]["L1"])) < mp.mpf(10) ** -40
                and abs(values[lab][1] - mp.mpf(stored[lab]["L2"])) < mp.mpf(10) ** -40 for lab in small)
    print(f"   L(1) and L(2) by the series against PARI's values, to 40 digits: {agree} of {len(small)} cards")
    zero = lambda lab: abs(values[lab][1]) < mp.mpf(10) ** -40
    print(f"   rank 0 in the LMFDB exactly when L(twisted card, 2) is not zero: "
          f"{sum((info[r['twisted']]['rank'] == 0) == (not zero(r['twisted'])) for r in rows)} of {len(rows)}")

    def numbers(label):
        out = []
        for lab in relatives(label):
            out += [(f"L({lab}, 1)", values[lab][0]), (f"L({lab}, 2)", values[lab][1])]
        if label in stored:
            out += [(f"R({label})", mp.mpf(stored[label]["R"])), (f"I({label})", mp.mpf(stored[label]["I"]))]
        return [(k, v) for k, v in out if abs(v) > mp.mpf(10) ** -30]

    def name(W, label):
        for tag, X in numbers(label):
            got = rs.name(W, dict(L1=mp.nstr(X, 50), L2="0", R="0", I="0"), 40)
            if got:
                return got.replace("L(1)", tag)
        return None

    print("\nThe table: family, top M, card, rank of L(card, 2), character, twisted card, its rank, W, name")
    for r, (_, al, ds, ws) in zip(rows, FAMILIES):
        mp.mp.dps = rs.DPS
        W, digits = top_value(al, r["top"])
        mp.mp.dps = 46
        cands = numbers(r["card"]) + (numbers(r["twisted"]) if r["twisted"] != r["card"] else [])
        r.update(W=mp.nstr(W, 48), digits=digits, rank_card=info[r["card"]]["rank"], rank=info[r["twisted"]]["rank"],
                 tried=len(cands),
                 name=name(W, r["card"]) or (name(W, r["twisted"]) if r["twisted"] != r["card"] else None))
        print(f"   {r['family']:9s} {r['top']:8d}  {r['card']:10s} {r['rank_card']}  χ({r['character']:2d})  "
              f"{r['twisted']:10s} {r['rank']}   {mp.nstr(W, 22)}   {r['name'] or 'no name'} ({r['tried']} numbers tried)",
              flush=True)

    print("\nThe tally")
    named = [r for r in rows if r["name"]]
    print(f"   the rule (a name exactly when the twisted card has rank 0): "
          f"{sum(bool(r['name']) == (r['rank'] == 0) for r in rows)} of {len(rows)}")
    print(f"      it predicts {sum(r['rank'] == 0 for r in rows)} named top value of {len(rows)}; "
          f"measured: {len(named)}, {', '.join(r['family'] for r in named)}")
    print(f"   the card without the twist (a name exactly when L(card, 2) is not zero): "
          f"{sum(bool(r['name']) == (r['rank_card'] == 0) for r in rows)} of {len(rows)}; "
          f"it predicts {sum(r['rank_card'] == 0 for r in rows)} named")
    print(f"   ranks of the twisted cards: " + ", ".join(
        f"{sum(r['rank'] == k for r in rows)} of rank {k}" for k in sorted({r['rank'] for r in rows})))

    ties = shared(rows, stored)
    json.dump(dict(families=rows, ties=ties), open(os.path.join(HERE, "hypergeometric_test.json"), "w"), indent=1,
              ensure_ascii=False)


def shared(rows, stored):
    """the top values against the numbers without a name of the scan that have the same twisted card of rank 1"""
    import return_sum_scan as rs
    node = json.load(open(os.path.join(HERE, "node_rule.json")))["points"]
    scan = {(r["cell"], r["M"]): r for r in json.load(open(os.path.join(HERE, "return_sum_scan.json")))}
    mp.mp.dps = 46
    print("\nThe same twisted card of rank 1 in a family and at a point of the scan")
    out, pairs = [], {}
    for r in rows:
        if r["rank"] != 1:
            continue
        for pt in node:
            if r["twisted"] in pt["twisted"]:
                for w in pt["unnamed"]:
                    key = (r["family"], mp.nstr(abs(mp.mpf(w)), 30))
                    pairs.setdefault(key, (r, abs(mp.mpf(w)), []))[2].append(pt)
    same = tied = tried = 0
    for (fam, _), (r, w, pts) in pairs.items():
        W = mp.mpf(r["W"])
        where = ", ".join(f"{p['cell']} at {p['M']}" for p in pts)
        if abs(W - w) < mp.mpf(10) ** -40:
            same += 1
            print(f"   {r['twisted']}: {fam} and {where}: the same number, to {mp.nstr(abs(W - w), 2)}")
            out.append(dict(card=r["twisted"], family=fam, points=where, relation="the same number"))
            continue
        tried += 1
        labs = [r["twisted"], r["card"]] + [scan[(p["cell"], p["M"])]["card"] for p in pts]
        labs = [x for i, x in enumerate(labs) if x not in labs[:i] and x in rs.card_numbers([x])]
        base = [(f"R({r['twisted']})", mp.mpf(stored[r["twisted"]]["R"])),
                (f"I({r['twisted']})", mp.mpf(stored[r["twisted"]]["I"]))]
        for lab in labs:
            c = rs.card_numbers([lab])[lab]
            base += [(f"L({lab}, {s})/π^{s}", mp.mpf(c[f"L{s}"]) / mp.pi ** s) for s in (1, 2)]
        base = [(k, v) for k, v in base if abs(v) > mp.mpf(10) ** -30]
        found = None
        for rho in (1, 2, 3, 6):                        # a W + b sqrt(rho) w + c P = 0 with one period P
            s = mp.sqrt(rho)
            per = list(base) + ([(f"√{rho} {k}", s * v) for k, v in base] if rho != 1 else [])
            for k, P in per:
                vec = [W, s * w, P]
                rel = mp.pslq(vec, tol=mp.mpf(10) ** -40, maxcoeff=20000, maxsteps=10 ** 6)
                if rel and rel[0] and rel[1]:
                    res = abs(sum(c * v for c, v in zip(rel, vec)))
                    names = ["W", f"√{rho} w" if rho != 1 else "w", k]
                    found = " + ".join(f"({c}) {n}" for c, n in zip(rel, names) if c) + " = 0"
                    break
            if found:
                print(f"   {r['twisted']}: {fam} (W) and {where} (w = {mp.nstr(w, 15)}): {found}, to {mp.nstr(res, 2)}")
                out.append(dict(card=r["twisted"], family=fam, points=where, w=mp.nstr(w, 46), relation=found,
                                residue=mp.nstr(res, 3)))
                tied += 1
                break
        if not found:
            print(f"   {r['twisted']}: {fam} and {where} (w = {mp.nstr(w, 15)}): none found")
            out.append(dict(card=r["twisted"], family=fam, points=where, w=mp.nstr(w, 46), relation=None))
    print(f"   the same number: {same}; tied by whole numbers and a period: {tied} of {tried} other pairs")
    return out


if __name__ == "__main__":
    main()
