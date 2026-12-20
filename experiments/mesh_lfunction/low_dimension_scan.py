"""The return sums at the special values of the cells of two and three variables, each tested for a name.

    python3 low_dimension_scan.py            the checks, the cards, the scan and the tally (about 3 minutes)
    python3 low_dimension_scan.py K^3 F4     the named cells alone

The cells. The generator (`cell_generator.py`) lists 13 cells of two and three variables with 36 special values.
They are the nets of the plane and of space with equal steps:

    K^2  the square net          F3  the triangular net; the honeycomb net has energy^2 = 3 + F3
    K^3  the simple cubic net    F4  the body-centred cubic net
    R4   the face-centred cubic net (R4 - 4) and the diamond net (energy^2 = R4)
    K F3 the triangular nets stacked along a line

The return sum. As in `return_sum_scan.py`: y0(z) = sum of c_j z^j with c_j the closed walks and z = 1/M, and the
return sum at M is y0/M, the average of 1/(M - action) over the cell. With a square direction Q the numbers are
C(2j, j) c_j and z = 1/(4M). The recurrence of a cell of weight w has polynomials of degree w or more in n. It is
multiplied by n^(4 - degree), which leaves the walk numbers unchanged, and the code of the scan of weight 4 is used.

At a special value M_s the series is continued along a path just above the real axis of z. With
t = (M - M_s)/M the function there is

    y0 = c2 log(t)^2 + c1 log(t) + c0 + terms that vanish with t.

Two variables: a node gives c1 not zero. Three variables: a node gives c2 = c1 = 0 and a term in sqrt(t). At
M = 0 the variable is u = 1/z and the function is z y0 (sqrt(z) y0 with Q), the return sum itself.

The names. In two variables the level set at a special value is a curve of genus 0, and the test is
    pi x = sqrt(n) (rational combination of log 2, log 3, log 5, log 7 and pi),  n in 1, 2, 3, 6.
In three variables the test is that of the scan of weight 4: (fraction) sqrt(n) pi^a X, with X one of L(1), L(2)
of the card, a form of weight 3 with a quadratic character. Where the card is the symmetric square of a curve, X
is one of the three products of two periods of the curve.

Where each equation comes from, with its check:
    the square net       y0 = (2/pi) K(4z), the complete elliptic integral; checked at M = 5
    the three cubic nets the values of Watson (1939) at the top: products of gamma values; checked at 3 of 3
"""
import json
import os
import sys
from fractions import Fraction
from math import comb

import mpmath as mp
import numpy as np

import return_sum_scan as rs

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
DPS = rs.DPS
HALF = [mp.mpf(m) / 2 for m in range(1, 13)]
HALVINGS = 44
WIDE = 120                                              # the characters tried for a card: discriminants up to this


# ---------------------------------------------------------------- the recurrence and the series

def cell_series(cell, terms=260):
    """(the recurrence with polynomials of degree 4, the walk numbers c_0 .. c_(terms-1), the singular points)"""
    r, d = cell["shifts"], cell["degree"]
    exact = rs.cell_walks(cell["blocks"], 6 * r + 60)
    rec = [P + [0] * (4 - d) for P in rs.find_recurrence(exact, r, d)]
    val = lambda P, n: sum(a * n ** (4 - i) for i, a in enumerate(P))
    c = list(exact)
    for n in range(len(c), terms):
        den = val(rec[0], n)
        assert den != 0
        num = -sum(val(rec[k], n) * c[n - k] for k in range(1, r + 1))
        assert num % den == 0
        c.append(num // den)
    return rec, c, rs.singular_points(rec)


def walk(q, z, jet, goal, keep, terms):
    while abs(goal - z) > mp.mpf(10) ** -(DPS - 5):
        rho = min(abs(z - s) for s in keep)
        h = goal - z
        if abs(h) > rho / 2:
            h = h / abs(h) * rho / 2
        jet = rs.step(q, z, jet, h, terms)
        z += h
    return z, jet


def approach(rec, c, target, sing):
    """y0 at the points target + i d 2^-k: (the numbers t = 1 - z/target, the values)"""
    q = rs.operator(rec)
    others = [s for s in sing if abs(s - target) > mp.mpf(10) ** -12]
    radius = min(abs(s) for s in sing if abs(s) > mp.mpf(10) ** -12)
    terms = int((DPS + 8) * 3.33)
    z = mp.mpf("0.4") * radius * mp.expj(mp.pi / 6 if target > 0 else 5 * mp.pi / 6)
    jet = [sum(comb(n, m) * c[n] * z ** (n - m) for n in range(m, len(c))) for m in range(4)]
    d = mp.mpf("0.3") * min(abs(target - s) for s in others)
    z, jet = walk(q, z, jet, mp.mpc(target, d), sing, terms)
    ts, seq = [], []
    for k in range(1, HALVINGS + 1):
        h = -mp.mpc(0, d * mp.mpf(2) ** -k)
        jet = rs.step(q, z, jet, h, terms)
        z += h
        ts.append(1 - z / target)
        seq.append(jet[0])
    return ts, seq


def approach_zero(rec, c, sing, sigma):
    """g(u) = u^-sigma y0(1/u) at the points u = -i d 2^-k: (the numbers u, the values). The equation of g is
    sum over j of u^j R_j(theta_u + j) g = 0 with R_j(x) = P_(r-j)(r - sigma - x), as in `return_sum_scan.py`."""
    from math import lcm
    r = len(rec) - 1
    c0 = r - Fraction(sigma)
    rec_u = []
    for j in range(r + 1):
        co = [Fraction(0)] * 5
        for i, a in enumerate(rec[r - j]):
            deg = 4 - i
            for m in range(deg + 1):
                co[m] += a * comb(deg, m) * c0 ** (deg - m) * (-1) ** m
        rec_u.append(co)
    den = lcm(*[x.denominator for co in rec_u for x in co])
    q = rs.operator([[int(x * den) for x in reversed(co)] for co in rec_u])
    nonzero = [x for x in sing if abs(x) > mp.mpf(10) ** -12]
    sing_u = [mp.mpc(0)] + [1 / x for x in nonzero]
    u = 1 / (mp.mpf("0.4") * min(abs(x) for x in nonzero)) * mp.expj(-mp.pi / 6)
    sg = mp.mpf(Fraction(sigma).numerator) / Fraction(sigma).denominator
    jet = [sum(x * mp.binomial(-n - sg, m) * u ** (-n - sg - m) for n, x in enumerate(c)) for m in range(4)]
    d = mp.mpf("0.3") * min(abs(x) for x in sing_u[1:])
    terms = int((DPS + 8) * 3.33)
    u, jet = walk(q, u, jet, mp.mpc(0, -d), sing_u, terms)
    us, seq = [], []
    for k in range(1, HALVINGS + 1):
        h = mp.mpc(0, d * mp.mpf(2) ** -k)
        jet = rs.step(q, u, jet, h, terms)
        u += h
        us.append(u)
        seq.append(jet[0])
    return us, seq


def expansion(ts, seq):
    """(c2, c1, c0, digits) with the values equal to c2 log(t)^2 + c1 log(t) + c0 + powers of sqrt(t) times logs"""
    tiny = mp.mpf(10) ** -24
    tail = lambda s, cut: rs.richardson(s[len(s) - 37 - cut:len(s) - cut], HALF, 3)
    ln2 = mp.log(2)
    d1 = [seq[i + 1] - seq[i] for i in range(len(seq) - 1)]
    d2 = [d1[i + 1] - d1[i] for i in range(len(d1) - 1)]
    c2, c2b = tail(d2, 0) / (2 * ln2 ** 2), tail(d2, 1) / (2 * ln2 ** 2)
    if abs(c2) < tiny:
        c2 = mp.mpc(0)
    rest = [y - c2 * mp.log(t) ** 2 for t, y in zip(ts, seq)]
    d1 = [rest[i + 1] - rest[i] for i in range(len(rest) - 1)]
    c1, c1b = -tail(d1, 0) / ln2, -tail(d1, 1) / ln2
    if abs(c1) < tiny:
        c1 = mp.mpc(0)
    rest = [y - c1 * mp.log(t) for t, y in zip(ts, rest)]
    c0, c0b = tail(rest, 0), tail(rest, 1)
    err = abs(c0 - c0b) / abs(c0) + (abs(c1 - c1b) if c1 else 0) + (abs(c2 - c2b) if c2 else 0)
    return c2, c1, c0, int(-mp.log10(err + mp.mpf(10) ** -(DPS - 2)))


# ---------------------------------------------------------------- the cards

def fundamental(top):
    from sympy import factorint
    squarefree = lambda m: all(e == 1 for e in factorint(abs(m)).values())
    out = [1]
    for d in range(-top, top + 1):
        if d in (0, 1):
            continue
        if (d % 4 == 1 and squarefree(d)) or (d % 4 == 0 and (d // 4) % 4 in (2, 3) and squarefree(d // 4)):
            out.append(d)
    return out


def wider_lookup(cells):
    """the special values without a card in the generator, looked up again with every character up to WIDE"""
    import cell_generator as cg
    cg.DISCS = tuple(fundamental(WIDE))
    T = cg.tables()
    find3, find_square = cg.matcher(T[3]), cg.matcher(T[2], square=True)
    out = {}
    for cell in cells:
        todo = [int(M) for M in cell["special"] if M not in cell["found"]]
        if cell["weight"] != 3 or not todo:
            continue
        counts = {p: cg.combine([cg.histogram(b, p) for b in cell["blocks"]], p) for p in cg.PRIMES}
        for M in todo:
            r = np.array([int(counts[p][M % p]) % p for p in cg.PRIMES])
            hits, kind = find3(r), "form"
            if not hits:
                hits, kind = find_square(r), "square"
            flat = len(set(int(x) for x in r[8:])) <= 2          # a constant and a character: no form at all
            if hits:
                best = min(hits, key=lambda h: (h[1], h[0]))
                out[(cell["cell"], M)] = dict(label=best[0], level=best[1], character=best[4], kind=kind,
                                              primes=best[5])
            else:
                out[(cell["cell"], M)] = dict(label=None, kind="flat" if flat else "not found")
                if not flat:
                    out[(cell["cell"], M)]["square_pattern"] = square_pattern(r, cg.PRIMES, cg.DISCS)
    return out


def square_pattern(r, primes, discs):
    """the number of (constant c, character, sign) for which sign (d/p) (r_p - c) is a^2 modulo p with |a| at most
    2 sqrt(p) at every prime: the pattern of the symmetric square of a curve over Q of any conductor"""
    from math import isqrt
    squares = {p: {a * a % p for a in range(isqrt(4 * p) + 1)} for p in primes}
    kron = {(d, p): (lambda t: -1 if t == p - 1 else t)(pow(d % p, (p - 1) // 2, p)) for d in discs for p in primes}
    hits = 0
    for c in range(-40, 41):
        for d in discs:
            for e0 in (1, -1):
                hits += all(kron[d, p] == 0 or (e0 * kron[d, p] * (int(x) - c)) % p in squares[p]
                            for p, x in zip(primes, r))
    return hits


def form_values(labels):
    """L(1) and L(2) of forms of weight 3 with a quadratic character, by PARI; the form is matched on its a_p"""
    path = os.path.join(ROOT, "data", "lmfdb", "weight3_values.json")
    store = json.load(open(path)) if os.path.exists(path) else {}
    need = [lab for lab in labels if lab not in store]
    if need:
        import cypari
        import cell_generator as cg
        pari = cypari.pari
        pari("default(realprecision, 70)")
        names, levels, a = cg.tables()[3]
        row = {lab: i for i, lab in enumerate(names)}
        for lab in need:
            N = int(lab.split(".")[0])
            want = {p: int(x) for p, x in zip(cg.PRIMES[:10], a[row[lab]][:10])}
            for D in fundamental(N):
                if D >= 0 or N % abs(D):
                    continue
                size = int(pari(f"#mfeigenbasis(mfinit([{N}, 3, {D}], 0))"))
                for i in range(1, size + 1):
                    co = pari(f"mfcoefs(mfeigenbasis(mfinit([{N}, 3, {D}], 0))[{i}], 60)")
                    if all(str(co[p]) == str(v) for p, v in want.items() if N % p):
                        L = f"lfunmf(mfinit([{N}, 3, {D}], 0), mfeigenbasis(mfinit([{N}, 3, {D}], 0))[{i}])"
                        store[lab] = dict(level=N, character=D, L1=str(pari(f"real(lfun({L}, 1))")),
                                          L2=str(pari(f"real(lfun({L}, 2))")), R="0", I="0")
            assert lab in store, lab
            print(f"   card {lab}: character {store[lab]['character']}, L(1) = {store[lab]['L1'][:14]}, "
                  f"L(2) = {store[lab]['L2'][:14]}", flush=True)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        json.dump(store, open(path, "w"), indent=1)
    return {lab: store[lab] for lab in labels}


def curve_products(label):
    """the three products of two periods of the curves in the class of a form N.2.a.x: w1^2, w1 Im(w2), Im(w2)^2"""
    path = os.path.join(ROOT, "data", "lmfdb", "curve_periods.json")
    store = json.load(open(path)) if os.path.exists(path) else {}
    if label not in store:
        import cypari
        import psycopg2
        sys.path.insert(0, ROOT)
        from route.identify import MIRROR
        pari = cypari.pari
        pari("default(realprecision, 70)")
        N, _, _, x = label.split(".")
        cur = psycopg2.connect(**MIRROR).cursor()
        cur.execute("select ainvs from ec_curvedata where lmfdb_iso = %s order by lmfdb_number limit 1", (f"{N}.{x}",))
        ainvs = [int(v) for v in cur.fetchone()[0]]
        w1 = str(pari(f"real(ellinit({ainvs}).omega[1])"))
        w2 = str(pari(f"abs(imag(ellinit({ainvs}).omega[2]))"))
        store[label] = dict(ainvs=ainvs, w1=w1, w2=w2)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        json.dump(store, open(path, "w"), indent=1)
    w1, w2 = mp.mpf(store[label]["w1"]), mp.mpf(store[label]["w2"])
    return dict(L1=mp.nstr(w1 * w1, 55), L2=mp.nstr(w1 * w2, 55), R=mp.nstr(w2 * w2, 55), I="0",
                ainvs=store[label]["ainvs"])


# ---------------------------------------------------------------- the names

def log_name(x, digits, power=1, wide=False):
    """pi^power x as sqrt(n) times a rational combination of 1, log 2, log 3, log 5, log 7 and pi; with wide, of
    1, pi, pi^2, log 2, log 3, their products with pi and their three products of two. None when there is none."""
    if abs(x) < mp.mpf(10) ** -(digits - 2):
        return "0"
    l2, l3 = mp.log(2), mp.log(3)
    if wide:
        words = ["1", "π", "π²", "log 2", "log 3", "π log 2", "π log 3", "log² 2", "log 2 log 3", "log² 3"]
        vals = [1, mp.pi, mp.pi ** 2, l2, l3, mp.pi * l2, mp.pi * l3, l2 * l2, l2 * l3, l3 * l3]
    else:
        words = ["1", "log 2", "log 3", "log 5", "log 7", "π"]
        vals = [1, l2, l3, mp.log(5), mp.log(7), mp.pi]
    for n in (1, 2, 3, 6):
        basis = [mp.pi ** power * x] + [mp.sqrt(n) * v for v in vals]
        rel = mp.pslq(basis, tol=mp.mpf(10) ** -digits, maxcoeff=2000, maxsteps=40000)
        if rel and rel[0]:
            if abs(sum(k * v for k, v in zip(rel, basis))) > mp.mpf(10) ** -(digits + 2):
                continue                                     # the relation fails on the digits kept in reserve
            parts = []
            for k, w in zip(rel[1:], words):
                if k:
                    f = Fraction(-k, rel[0])
                    parts.append(f"{f}" if w == "1" else w if f == 1 else f"({f}) {w}")
            root = f"√{n} " if n != 1 else ""
            body = parts[0] if len(parts) == 1 and not root else f"[{' + '.join(parts)}]"
            return f"{root}{body} / π" + ("" if power == 1 else "²")
    return None


def scan(only=None):
    mp.mp.dps = DPS
    cells = json.load(open(os.path.join(HERE, "cell_generator.json")))["cells"]
    cells = [c for c in cells if c["weight"] in (2, 3) and (not only or c["cell"] in only)]
    extra = wider_lookup(cells)
    for key, v in extra.items():
        print(f"   lookup with characters up to {WIDE}: {key[0]} at {key[1]}: {v['label'] or v['kind']}"
              + (f", symmetric square, twisted by ({v['character']}/p)" if v.get("kind") == "square" else ""))
        if "square_pattern" in v:
            print(f"        (constant, character, sign) with the pattern of a squared trace: {v['square_pattern']}")
    labels = sorted({v["label"] for c in cells if c["weight"] == 3 for M, v in c["found"].items()
                     if M in c["special"]} | {v["label"] for v in extra.values() if v.get("kind") == "form"})
    values = form_values(labels)
    result = []
    for cell in cells:
        rec, c, sing = cell_series(cell)
        scale = 4 if "Q" in cell["blocks"] else 1
        w = cell["weight"]
        print(f"{cell['cell']}: weight {w}, recurrence of degree {cell['degree']} with {cell['shifts']} shifts",
              flush=True)
        for M in sorted(int(x) for x in cell["special"]):
            if M == 0:
                ts, seq = approach_zero(rec, c, sing, Fraction(1, 2) if scale == 4 else 1)
            else:
                ts, seq = approach(rec, c, mp.mpf(1) / (scale * M), sing)
            c2, c1, c0, digits = expansion(ts, seq)
            use = min(40, digits - 5)
            card = cell["found"].get(str(M)) or extra.get((cell["cell"], M)) or {}
            row = dict(cell=cell["cell"], weight=w, M=M, digits=digits, card=card.get("label"),
                       square_pattern=card.get("square_pattern"),
                       kind=card.get("kind", "form") if w == 3 else "curve of genus 0",
                       c2=[mp.nstr(c2.real, 40), mp.nstr(c2.imag, 40)], c1=[mp.nstr(c1.real, 40), mp.nstr(c1.imag, 40)],
                       c0=[mp.nstr(c0.real, 40), mp.nstr(c0.imag, 40)])
            parts = [("c2 re", c2.real), ("c2 im", c2.imag), ("c1 re", c1.real), ("c1 im", c1.imag),
                     ("c0 re", c0.real), ("c0 im", c0.imag)]
            parts = [(k, x) for k, x in parts if abs(x) > mp.mpf(10) ** -24]
            names = {}
            for k, x in parts:
                if w == 2:
                    names[k] = log_name(x, use)
                elif row["kind"] == "flat":
                    names[k] = log_name(x, use - 2, power=2, wide=True)
                elif row["kind"] == "form" and row["card"]:
                    names[k] = rs.name(x, values[row["card"]], use)
                elif row["kind"] == "square":
                    nm = rs.name(x, curve_products(row["card"]), use)
                    names[k] = nm and nm.replace("L(1)", "w1²").replace("L(2)", "w1 w2").replace("R", "w2²")
                else:
                    names[k] = None
            row["names"] = names
            row["node"] = bool(w == 2 and c2 == 0 and c1 != 0) or bool(w == 3 and c2 == 0 and c1 == 0)
            result.append(row)
            print(f"   M = {M:3d}  {row['card'] or row['kind']:14s} {digits} digits", flush=True)
            for k, x in parts:
                print(f"        {k} = {mp.nstr(x, 22):>26s}   {names[k] or 'no name'}", flush=True)
    if not only:
        json.dump(result, open(os.path.join(HERE, "low_dimension_scan.json"), "w"), indent=1)
    return result


def tally(result):
    print(f"\nThe tally over {len(result)} special values")
    whole = lambda r: all(v is not None for v in r["names"].values())
    for w in (2, 3):
        rows = [r for r in result if r["weight"] == w]
        nodes = [r for r in rows if r["node"]]
        print(f"   {w} variables: {len(rows)} special values, {len(nodes)} with the expansion of a node")
        if w == 2:
            print(f"      every number a logarithm of whole numbers over pi: {sum(whole(r) for r in rows)} of {len(rows)}")
            continue
        for kind in ("form", "square", "flat", "not found"):
            sub = [r for r in rows if r["kind"] == kind]
            if sub:
                print(f"      card is {kind}: {len(sub)}; every part named at {sum(whole(r) for r in sub)} of {len(sub)}"
                      + ("" if kind in ("form", "square") else ": " + ", ".join(f"{r['cell']} at {r['M']}" for r in sub)))


def checks():
    mp.mp.dps = DPS
    print("Checks")
    cells = {c["cell"]: c for c in json.load(open(os.path.join(HERE, "cell_generator.json")))["cells"]}
    rec, c, sing = cell_series(cells["K^2"])
    y, _ = rs.return_sum(rec, mp.mpf(1) / 5, sing, regular=True)
    k = (2 / mp.pi) * mp.ellipk(mp.mpf(16) / 25)
    print(f"   the square net at M = 5: y0 = {mp.nstr(y.real, 25)}, (2/pi) K(4/5) = {mp.nstr(k, 25)}; "
          f"equal to {int(-mp.log10(abs(y.real - k) + mp.mpf(10) ** -50))} digits")
    g = mp.gamma
    watson = {"K^3": (6, 1, mp.sqrt(6) / (32 * mp.pi ** 3) * g(mp.mpf(1) / 24) * g(mp.mpf(5) / 24)
                      * g(mp.mpf(7) / 24) * g(mp.mpf(11) / 24)),
              "F4": (8, 1, g(mp.mpf(1) / 4) ** 4 / (4 * mp.pi ** 3)),
              "R4": (16, mp.mpf(3) / 4, 9 * g(mp.mpf(1) / 3) ** 6 / (2 ** (mp.mpf(14) / 3) * mp.pi ** 4))}
    ok = 0
    for name, (M, factor, known) in watson.items():
        rec, c, sing = cell_series(cells[name])
        ts, seq = approach(rec, c, mp.mpf(1) / M, sing)
        c0 = expansion(ts, seq)[2]
        d = int(-mp.log10(abs(factor * c0.real - known) + mp.mpf(10) ** -50))
        ok += d >= 35
        print(f"   the value of Watson for {name} at the top M = {M}: {mp.nstr(factor * c0.real, 25)}, by gamma values"
              f" {mp.nstr(known, 25)}; equal to {d} digits")
    print(f"   the three values of Watson: {ok} of 3")


if __name__ == "__main__":
    if not sys.argv[1:]:
        checks()
    tally(scan(sys.argv[1:] or None))
