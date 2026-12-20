"""The singular points of each special value, their characters, and the rule for a name.

    python3 node_rule.py          the checks, the table, the tally and the shared constants (about 3 minutes; the
                                  first run reads ranks from the LMFDB mirror and needs return_sum_scan.py run first)
    python3 node_rule.py count    the counting test: the product of the group sizes over the primes up to 200,000
                                  (about 20 minutes on the first run)

The node. At a special value M the level set of a cell, action = M, has singular points: the critical points of the
action with that value. In the coordinates u = log x the action near one of them is M + Q(u) + ..., with Q a
quadratic form in the 4 variables of the cell, so the level set is the cone Q = 0 there.

The character. Modulo p the cone Q = 0 has p^3 + chi(p) (p^2 - p) points, with chi(p) = +1 or -1 as the determinant
of Q is a square modulo p or not. chi is the character of the node. One case by hand: x + 1/x = 2 + u^2 + ... at
x = 1, so the 4D mesh at M = 8 has Q = u1^2 + u2^2 + u3^2 + u4^2, determinant 1, and chi is trivial. A second: the
sum of five x with product 1 is 5 + (u1^2 + ... + u5^2)/2 + ... on u1 + ... + u5 = 0, the determinant is 5/16, and
chi(p) says whether 5 is a square modulo p.

The rule. The idea is the user's (20 December 2026): the end of the stretch of a system is a point of a group
attached to the card, and the constant has a name exactly when that point has finite order. The node ties the card
to a piece of weight 2 that carries chi, and the tie is a point of the group of the card twisted by chi. By the
conjectures of Beilinson, Bloch and Kato the rank of that group is the order to which L(card x chi, s) vanishes at
s = 2. With rank 0 every point has finite order. The rule tested here: every part of the return sum is a value of
the card exactly when the twisted card has rank 0.

Shared constants. A part without a name is then the logarithm of a point of infinite order. Two special values
with the same twisted card of rank 1 have their points in one group of rank 1, so their two numbers and one period
of that card are tied by whole numbers.

The counting test. At a prime p the group of the twisted card has a finite piece of n_p = p^2 + p - chi(p) a_p
elements, the analogue of the number of points of an elliptic curve modulo p. The product of n_p / p^2 over the
primes up to X stays bounded for rank 0 and grows as log X for rank 1. This is the first form of the conjecture of
Birch and Swinnerton-Dyer, at weight 4.
"""
import itertools
import json
import math
import os
import sys

import mpmath as mp
import numpy as np
from numba import njit

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
NODE_PRIMES = [37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83]

# the determinant of Q by hand at the 15 edges with one node, as a discriminant. A block of n step factors with
# product 1 has the lattice A(n-1), of determinant n; K and Q have determinant 1, and -1 at x = -1.
HAND = {("K^4", 8): 1, ("K^4", -8): 1, ("K^3 Q", 6): 1, ("K^3 Q", -6): -4, ("Q F4", 8): 1, ("Q F4", -8): -4,
        ("Q R4", 16): 1, ("Q f4", 4): 8, ("Q f4", -4): -8, ("F3^2", 12): 1, ("f3^2", 6): 1, ("F5", 10): 5,
        ("R5", 25): 5, ("f5", 5): 5, ("S33", 18): 1}


# ---------------------------------------------------------------- the nodes of a block modulo p

def monomials(name):
    """the block as a Laurent polynomial on its torus: the constant, the exponents and the coefficients"""
    if name == "K":
        return 0, [(1,), (-1,)], [1, 1]
    if name == "S33":
        rows = [(1, 0, 0, 0), (0, 1, 0, 0), (-1, -1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (0, 0, -1, -1),
                (-1, 0, -1, 0), (0, -1, 0, -1), (1, 1, 1, 1)]
        return 0, rows + [tuple(-a for a in r) for r in rows], [1] * 18
    n = int(name[1:])
    k = n - 1
    unit = [tuple(int(i == j) for j in range(k)) for i in range(k)]
    last = tuple([-1] * k)
    if name[0] == "f":
        return 0, unit + [last], [1] * n
    if name[0] == "F":
        e = unit + [last]
        return 0, e + [tuple(-a for a in r) for r in e], [1] * (2 * n)
    e = unit + [tuple(-a for a in r) for r in unit]           # R: n + sum of (y_i + 1/y_i) + sum of y_i / y_j
    e += [tuple(int(t == i) - int(t == j) for t in range(k)) for i in range(k) for j in range(k) if i != j]
    return n, e, [1] * len(e)


@njit(cache=True)
def power(b, e, p):
    r = 1
    b %= p
    while e:
        if e & 1:
            r = r * b % p
        b = b * b % p
        e >>= 1
    return r


@njit(cache=True)
def det_mod(H, k, p):
    d = 1
    A = H.copy()
    for c in range(k):
        piv = -1
        for r in range(c, k):
            if A[r, c] % p:
                piv = r
                break
        if piv < 0:
            return 0
        if piv != c:
            for j in range(k):
                t = A[c, j]
                A[c, j] = A[piv, j]
                A[piv, j] = t
            d = -d
        d = d * A[c, c] % p
        inv = power(A[c, c], p - 2, p)
        for r in range(c + 1, k):
            f = A[r, c] * inv % p
            if f:
                for j in range(c, k):
                    A[r, j] = (A[r, j] - f * A[c, j]) % p
    return d % p


@njit(cache=True)
def enumerate_nodes(p, const, exps, coef):
    """every critical point of the block over Z/p: its value, and +1, -1 or 0 as the determinant of its quadratic
    form is a square, not a square or zero"""
    m, k = exps.shape
    inv = np.ones(p, np.int64)
    for x in range(1, p):
        inv[x] = power(x, p - 2, p)
    half = inv[2]
    vals, syms = [], []
    y = np.ones(k, np.int64)
    val = np.empty(m, np.int64)
    H = np.empty((k, k), np.int64)
    for _ in range((p - 1) ** k):
        for t in range(m):
            v = coef[t]
            for i in range(k):
                if exps[t, i] == 1:
                    v = v * y[i] % p
                elif exps[t, i] == -1:
                    v = v * inv[y[i]] % p
            val[t] = v
        ok = True
        for i in range(k):
            s = 0
            for t in range(m):
                s += exps[t, i] * val[t]
            if s % p:
                ok = False
                break
        if ok:
            g = const
            for t in range(m):
                g += val[t]
            for i in range(k):
                for j in range(k):
                    s = 0
                    for t in range(m):
                        s += exps[t, i] * exps[t, j] * val[t]
                    H[i, j] = s % p * half % p
            d = det_mod(H, k, p)
            vals.append(g % p)
            syms.append(0 if d == 0 else (1 if power(d, (p - 1) // 2, p) == 1 else -1))
        j = 0
        while j < k:
            y[j] += 1
            if y[j] < p:
                break
            y[j] = 1
            j += 1
    return vals, syms


def block_nodes(name, p, cache={}):
    if name == "Q":
        return [(0, 1)]
    if (name, p) not in cache:
        const, exps, coef = monomials(name)
        v, s = enumerate_nodes(p, const, np.array(exps, np.int64), np.array(coef, np.int64))
        cache[(name, p)] = list(zip([int(x) for x in v], [int(x) for x in s]))
    return cache[(name, p)]


def node_pattern(blocks, M):
    """for each prime: the number of nodes of the cell at M and the set of their symbols"""
    out = []
    for p in NODE_PRIMES:
        lists = [block_nodes(b, p) for b in blocks]
        syms = [int(np.prod([s for _, s in combo])) for combo in itertools.product(*lists)
                if sum(v for v, _ in combo) % p == M % p]
        out.append((p, len(syms), sorted(set(syms))))
    return out


# ---------------------------------------------------------------- the character, the twist and the rank

def kron(d, p):
    r = pow(d % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def discriminants(level):
    """the quadratic characters that ramify only at 2, 3, 5, 7 and the primes of the level"""
    primes = sorted({2, 3, 5, 7} | {q for q in range(2, level + 1) if level % q == 0 and all(q % r for r in range(2, q))})
    out = []
    for sign in (1, -1):
        for k in range(len(primes) + 1):
            for sub in itertools.combinations(primes, k):
                D = sign * int(np.prod(sub)) if sub else sign
                out.append(D if D % 4 == 1 else 4 * D)
    return out


def classify(pattern, level):
    """(the kind of singular set, the characters that can carry the tie)"""
    counts = [n for _, n, _ in pattern]
    syms = [s for _, _, s in pattern]
    if not any(counts):
        return "none", []
    if any(0 in s for s in syms):
        return "not nodes", []
    if len(set(counts)) == 1:
        return f"{counts[0]} over Q", [d for d in discriminants(level)
                                       if all(s == [kron(d, p)] for (p, _, _), s in zip(pattern, syms))]
    if all((n > 0) == (p % 3 == 1) for p, n, _ in pattern) and all(s == [1] for s in syms if s):
        return f"{max(counts)} over Q(√−3)", [1, -3]
    return "other", []


def twisted_label(label, d, table):
    labels, levels, ap, index, primes = table
    a, N = ap[index[label]], int(levels[index[label]])
    want = np.array([kron(d, p) * int(x) for p, x in zip(primes, a)])
    good = np.array([(N * d) % p != 0 for p in primes])
    return [labels[i] for i in range(len(labels)) if np.array_equal(ap[i][good], want[good])]


def lmfdb(labels):
    """rank (the order to which L vanishes at s = 2), level and first coefficients, from the LMFDB mirror"""
    path = os.path.join(ROOT, "data", "lmfdb", "form_ranks.json")
    store = json.load(open(path)) if os.path.exists(path) else {}
    need = [x for x in labels if x not in store]
    if need:
        sys.path.insert(0, ROOT)
        import psycopg2
        from route.identify import MIRROR
        cur = psycopg2.connect(**MIRROR).cursor()
        cur.execute("select label, analytic_rank, level, traces[1:10] from mf_newforms where label = any(%s)", (need,))
        for label, rank, level, traces in cur.fetchall():
            store[label] = dict(rank=int(rank), level=int(level), first=[int(x) for x in traces][:8])
        os.makedirs(os.path.dirname(path), exist_ok=True)
        json.dump(store, open(path, "w"), indent=1)
    return store


def points():
    """every point of the stored return-sum scan with its nodes, characters, twisted cards and ranks"""
    import cell_generator as cg
    cells = {c["cell"]: c for c in json.load(open(os.path.join(HERE, "cell_generator.json")))["cells"]}
    scan = json.load(open(os.path.join(HERE, "return_sum_scan.json")))
    labels, levels, ap = cg.tables()[4]
    table = (labels, levels, ap, {x: i for i, x in enumerate(labels)}, cg.PRIMES)
    rows = []
    for r in scan:
        level = int(levels[table[3][r["card"]]])
        kind, chars = classify(node_pattern(cells[r["cell"]]["blocks"], r["M"]), level)
        twists = {d: twisted_label(r["card"], d, table) for d in chars}
        rows.append(dict(cell=r["cell"], M=r["M"], card=r["card"], place=r["place"], nodes=kind, characters=chars,
                         twisted=[twists[d][0] if len(twists[d]) == 1 else None for d in chars],
                         whole=all(r[k] is not None for k in ("name_re", "name_im")),
                         unnamed=[r[k] for k, n in (("re", "name_re"), ("im", "name_im")) if r[n] is None]))
    info = lmfdb(sorted({t for row in rows for t in row["twisted"] if t} | {row["card"] for row in rows}))
    for row in rows:
        row["ranks"] = [info[t]["rank"] if t else None for t in row["twisted"]]
    return rows, info


# ---------------------------------------------------------------- the report

def char_name(d):
    return "1" if d == 1 else f"χ({d})".replace("-", "−")


def report():
    rows, info = points()
    scan = json.load(open(os.path.join(HERE, "return_sum_scan.json")))
    print("Checks")
    one = [r for r in rows if r["nodes"].endswith("over Q") and len(r["characters"]) == 1]
    hand = [r for r in one if (r["cell"], r["M"]) in HAND]
    print(f"   the character from the count against the determinant by hand, edges with one node: "
          f"{sum(r['characters'][0] == HAND[(r['cell'], r['M'])] for r in hand)} of {len(hand)}")
    print(f"   one character fits the 12 primes at {len(one)} of "
          f"{sum(r['nodes'].endswith('over Q') for r in rows)} points with nodes over Q")
    print(f"   the twisted card is one form of the LMFDB at "
          f"{sum(t is not None for r in rows for t in r['twisted'])} of {sum(len(r['twisted']) for r in rows)} twists")
    l2 = {r["card"]: r["l2_zero"] for r in scan}
    print(f"   rank 0 in the LMFDB exactly when L(card, 2) of the scan is not zero: "
          f"{sum((info[c]['rank'] == 0) == (not z) for c, z in l2.items())} of {len(l2)} cards")
    print("\nThe table")
    for r in rows:
        tw = "; ".join(f"{char_name(d)}: {t} rank {k}" for d, t, k in zip(r["characters"], r["twisted"], r["ranks"]))
        print(f"   {r['cell']:6s} {r['M']:4d}  {r['card']:10s} {r['place']:9s} {r['nodes']:15s} "
              f"{'every part named' if r['whole'] else 'a part without a name':22s} {tw}")
    print("\nThe tally")
    ok = sum(r["whole"] == (r["ranks"][0] == 0) for r in one)
    print(f"   one character: every part named exactly when the twisted card has rank 0: {ok} of {len(one)}")
    print(f"      rank 0: {sum(r['ranks'][0] == 0 for r in one)} points, every part named at "
          f"{sum(r['whole'] for r in one if r['ranks'][0] == 0)}")
    print(f"      rank 1: {sum(r['ranks'][0] == 1 for r in one)} points, every part named at "
          f"{sum(r['whole'] for r in one if r['ranks'][0] == 1)}")
    conj = [r for r in rows if "√" in r["nodes"]]
    ok = sum((not r["whole"]) == any(k >= 1 for k in r["ranks"]) for r in conj)
    print(f"   nodes over Q(√−3), two characters: a part without a name and a twist of rank 1: {ok} of {len(conj)}")
    rest = [r for r in rows if r["nodes"] in ("none", "not nodes")]
    print(f"   no nodes: every part named at {sum(r['whole'] for r in rest)} of {len(rest)}")
    shared = shared_constants(rows)
    json.dump(dict(primes=NODE_PRIMES, points=rows, shared=shared), open(os.path.join(HERE, "node_rule.json"), "w"),
              indent=1, ensure_ascii=False)


def shared_constants(rows):
    """two numbers without a name whose points lie in the group of one twisted card of rank 1"""
    from return_sum_scan import card_numbers
    mp.mp.dps = 44
    entries = [(f"{r['cell']} at {r['M']}", t, d, mp.mpf(w)) for r in rows
               for d, t, k in zip(r["characters"], r["twisted"], r["ranks"]) if k == 1 for w in r["unnamed"]]
    # the closed surface of three faces with tr U alone: its return sum at the top value M = 9 is the hypergeometric
    # sum below; the node there has determinant a square, the card is 27.4.a.a and the name was not found before
    third = mp.mpf(1) / 3
    entries.append(("three faces of SU(3) with tr U alone at 9", "27.4.a.a", 1,
                    mp.hyper([third, third, 2 * third, 2 * third], [1, 1, 1], 1)))
    print("\nShared constants: a W(first) + b √n W(second) = c R, with R the real period of the shared card")
    out, tried = [], 0
    for (na, ta, da, wa), (nb, tb, db, wb) in itertools.combinations(entries, 2):
        if ta != tb or abs(abs(wa) - abs(wb)) < mp.mpf(10) ** -30:
            continue
        tried += 1
        R = mp.mpf(card_numbers([ta])[ta]["R"])
        n = abs(da * db)
        n = next(s for s in range(1, n + 1) if n % s == 0 and math.isqrt(n // s) ** 2 == n // s)
        found = None
        for root in ([mp.mpf(1)] if n == 1 else [mp.sqrt(n), 1 / mp.sqrt(n), mp.mpf(1)]):
            rel = mp.pslq([wa, wb * root, R], maxcoeff=20000, maxsteps=200000)
            if rel and rel[0] and rel[1]:
                found = (rel, root)
                break
        if found:
            rel, root = found
            res = abs(rel[0] * wa + rel[1] * wb * root + rel[2] * R)
            print(f"   {ta}: {na} and {nb}: ({rel[0]}) W + ({rel[1]}) ({mp.nstr(root, 8)}) W' + ({rel[2]}) R = 0, "
                  f"to {mp.nstr(res, 2)}")
            out.append(dict(card=ta, first=na, second=nb, relation=[int(x) for x in rel], root=mp.nstr(root, 20)))
        else:
            print(f"   {ta}: {na} and {nb}: none found")
    print(f"   tied by whole numbers: {len(out)} of {tried} pairs")
    return out


# ---------------------------------------------------------------- the counting test

def coefficients(label, info, top):
    """a_p of the card at the primes up to top"""
    path = os.path.join(ROOT, "data", "lmfdb", f"ap_{label}_{top}.npy")
    if os.path.exists(path):
        return np.load(path)
    import cypari
    pari = cypari.pari
    pari.allocatemem(4 * 10 ** 9)
    first = info[label]["first"]
    pari(f"mf = mfinit([{info[label]['level']},4],0); B = mfeigenbasis(mf);")
    for k in range(1, int(pari("#B")) + 1):
        try:
            a = [int(x) for x in pari(f"mfcoefs(B[{k}], 12)")]
        except Exception:
            continue
        if a[1:len(first) + 1] == first:
            a = np.array([int(x) for x in pari(f"mfcoefs(B[{k}], {top})")], dtype=np.int64)
            np.save(path, a)
            return a
    raise SystemExit("form not found")


def count(top=200000):
    rows, info = points()
    sieve = bytearray([1]) * (top + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, math.isqrt(top) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    primes = [i for i in range(2, top + 1) if sieve[i]]
    marks = [10 ** 2, 10 ** 3, 10 ** 4, 10 ** 5, top]
    print(f"The counting test: P(X) = product of (p² + p − χ(p) a_p)/p² over the primes up to X")
    print(f"   slope = growth of log P against log log X from 10³ to {top}: 0 for rank 0, 1 for rank 1")
    done, ok, out = {}, 0, []
    for r in rows:
        if not (r["nodes"].endswith("over Q") and len(r["characters"]) == 1):
            continue
        key = (r["card"], r["characters"][0])
        if key not in done:
            a, level, d = coefficients(r["card"], info, top), info[r["card"]]["level"], r["characters"][0]
            logP, k, at = 0.0, 0, []
            for p in primes:
                while p > marks[k]:
                    at.append(math.exp(logP))
                    k += 1
                if (level * d) % p:
                    logP += math.log((p * p + p - kron(d, p) * int(a[p])) / (p * p))
            at.append(math.exp(logP))
            slope = (math.log(at[-1]) - math.log(at[1])) / (math.log(math.log(top)) - math.log(math.log(1000)))
            done[key] = (at, slope)
            good = (slope > 0.5) == (r["ranks"][0] >= 1)
            ok += good
            out.append(dict(card=r["card"], character=d, twisted=r["twisted"][0], rank=r["ranks"][0], product=at,
                            slope=slope))
            print(f"   {r['card']:10s} {char_name(d):6s} {r['twisted'][0]:11s} rank {r['ranks'][0]}  "
                  + "  ".join(f"{x:7.3f}" for x in at) + f"   slope {slope:5.2f}" + ("" if good else "   differs"),
                  flush=True)
    print(f"   the slope is on the side of the rank at {ok} of {len(done)} twisted cards")
    json.dump(dict(top=top, marks=marks, cards=out), open(os.path.join(HERE, "node_rule_count.json"), "w"), indent=1)


if __name__ == "__main__":
    sys.path.insert(0, HERE)
    if sys.argv[1:] == ["count"]:
        count()
    else:
        report()
