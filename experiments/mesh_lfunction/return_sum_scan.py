"""The return sums at the special values of the cells of weight 4, each tested against the values of its card.

    python3 return_sum_scan.py            the checks and the scan (the first run reads the cards from the LMFDB
                                          mirror and computes their periods; later runs use the stored numbers)
    python3 return_sum_scan.py K^4 F3^2   the named cells alone
    python3 return_sum_scan.py tally      the tally of the stored scan

The return sum. The closed walks c_j of a cell give the series y0(z) = sum of c_j z^j, with z = 1/M. The return
sum at M is y0(1/M)/M, the average of 1/(M - action) over the cell. For a cell with a square direction Q the
numbers are C(2j, j) c_j and z = 1/(4M), and y0/sqrt(M) is the average of 1/sqrt(M - action).

At a special value. The series converges up to the top value. To a special value inside, the series is continued
along a path just above the real axis of z, so the return sum there has a real and an imaginary part. The
continuation uses the differential equation of the cell, which is its recurrence written with theta = z d/dz:

    sum over k of P_k(n) c_(n-k) = 0        is        sum over k of z^k P_k(theta + k) y0 = 0.

At M = 0, which is z = infinity, the variable is u = 1/z and the function is z y0 (or sqrt(z) y0 with Q), the
return sum itself.

Three known values: for K^4 the return sum at the top value M = 8 is Z0 = 3 L(6.4.a.a, 2)/pi^2 = 0.1549333902...,
its real part at the saddle M = 4 is 3 L(12.4.a.a, 2)/pi^2, and its imaginary part at M = 0 is 4 L(8.4.a.a, 1)/pi.

The test. Each part of the return sum is tried as (fraction) sqrt(n) pi^a X, with n squarefree below 1000, a from
-4 to 4, fractions of denominator up to 5000, and X one of L(1), L(2) of the card and its two periods between
cusps, R (real) and I (imaginary). The periods of the card twisted by a quadratic character are among these.

The place of a point. An edge is the outermost special value on its side; the return sum is real there. An interior
point lies past an edge, and the return sum has two parts. A regular point is not a special value.
"""
import json
import os
import sys
from functools import lru_cache
from math import comb, gcd

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
DPS = 60
CELLS = ["K^4", "K^3 Q", "Q F4", "Q R4", "Q f4", "F3^2", "f3^2", "F5", "R5", "f5", "S33"]


# ---------------------------------------------------------------- exact walk numbers

@lru_cache(maxsize=None)
def block_walks(name, N):
    """the closed walks c_0 .. c_N of a block, as whole numbers"""
    if name == "K":
        return [comb(j, j // 2) if j % 2 == 0 else 0 for j in range(N + 1)]
    if name == "S33":
        from standard_model_surface import exact_walks
        return [int(x) for x in exact_walks(N + 1, 3)][:N + 1]
    n = int(name[1:])
    if name[0] == "f":                                       # each of the n eigenvalues is stepped k times
        out = [0] * (N + 1)
        for k in range(N // n + 1):
            v, left = 1, n * k
            for _ in range(n):
                v *= comb(left, k)
                left -= k
            out[n * k] = v
        return out
    if name[0] == "R":                                       # the sum of the squares of the multinomials
        s = [1] * (N + 1)
        for _ in range(n - 1):
            s = [sum(comb(j, a) ** 2 * s[a] for a in range(j + 1)) for j in range(N + 1)]
        return s
    out = [0] * (N + 1)                                      # F: walks in n directions that end at (r, ..., r)
    for r in range(-(N // n), N // n + 1):
        w = [comb(j, (j + r) // 2) if (j + r) % 2 == 0 and abs(r) <= j else 0 for j in range(N + 1)]
        v = w
        for _ in range(n - 1):
            v = [sum(comb(j, a) * v[a] * w[j - a] for a in range(j + 1)) for j in range(N + 1)]
        out = [x + y for x, y in zip(out, v)]
    return out


def cell_walks(blocks, N):
    c = None
    for b in blocks:
        if b == "Q":
            continue
        w = block_walks(b, N)
        c = w if c is None else [sum(comb(j, a) * c[a] * w[j - a] for a in range(j + 1)) for j in range(N + 1)]
    if "Q" in blocks:
        c = [comb(2 * j, j) * x for j, x in enumerate(c)]
    return c


def find_recurrence(c, r, d=4):
    """P_0 .. P_r, each a list of d + 1 whole numbers, highest power first, with sum_k P_k(n) c_(n-k) = 0"""
    import cypari
    pari = cypari.pari
    cols = (r + 1) * (d + 1)
    g = 0                                                   # walks of length j exist only for j a multiple of g
    for j, x in enumerate(c):
        if x:
            g = gcd(g, j)
    rows = list(range(r, r + g * ((r // g + 1) * (d + 1) + 4)))
    assert rows[-1] + 8 < len(c), "more walk numbers are needed"
    flat = [n ** e * c[n - k] for n in rows for k in range(r + 1) for e in range(d + 1)]
    ker = pari.matker(pari.matrix(len(rows), cols, flat))
    assert int(pari.matsize(ker)[1]) == 1, "the recurrence is not unique"
    v = pari("(K) -> my(v = K[,1]); v / content(v)")(ker)
    v = [int(x) for x in v]
    rec = [[v[k * (d + 1) + e] for e in range(d, -1, -1)] for k in range(r + 1)]
    if rec[0][0] < 0:
        rec = [[-x for x in P] for P in rec]
    for n in range(r, len(c)):                              # the walk numbers kept out of the fit obey it too
        assert sum(sum(a * n ** (d - i) for i, a in enumerate(P)) * c[n - k] for k, P in enumerate(rec)) == 0
    return rec


# ---------------------------------------------------------------- the differential equation and its continuation

def operator(rec):
    """q_0 .. q_4: whole-number polynomials in z (lowest power first) with sum_i q_i(z) y^(i)(z) = 0"""
    S2 = [[1, 0, 0, 0, 0], [0, 1, 0, 0, 0], [0, 1, 1, 0, 0], [0, 1, 3, 1, 0], [0, 1, 7, 6, 1]]   # theta^m = sum S2 z^i D^i
    r = len(rec) - 1
    q = [[0] * (r + 5) for _ in range(5)]
    for k, P in enumerate(rec):
        shifted = [0] * 5                                   # P(x + k) as coefficients of x^m
        for i, a in enumerate(P):
            deg = 4 - i
            for m in range(deg + 1):
                shifted[m] += a * comb(deg, m) * k ** (deg - m)
        for m in range(5):
            for i in range(m + 1):
                q[i][k + i] += shifted[m] * S2[m][i]
    return q


def singular_points(rec):
    """0 and the roots of the leading polynomial, sum_k (leading coefficient of P_k) z^k"""
    lead = [P[0] for P in rec]
    while lead and lead[-1] == 0:
        lead.pop()
    with mp.workdps(40):
        roots = mp.polyroots(lead[::-1], maxsteps=500, extraprec=400) if len(lead) > 1 else []
    return [mp.mpc(0)] + [mp.mpc(x) for x in roots]


def shift(poly, z1):
    """the coefficients of poly(z1 + h) in powers of h"""
    c = [mp.mpc(a) for a in poly]
    n = len(c)
    for i in range(n - 1):
        for j in range(n - 2, i - 1, -1):
            c[j] += z1 * c[j + 1]
    return c


def step(q, z1, jet, h, terms):
    """the jet (y, y', y''/2, y'''/6) at z1 + h from the jet at z1, by the Taylor series of the equation"""
    Q = [shift(p, z1) for p in q]
    a = list(jet)
    lead = Q[4][0]
    for N in range(terms):
        tot = mp.mpc(0)
        for i in range(5):
            Qi = Q[i]
            for j in range(min(N, len(Qi) - 1) + 1):
                if i == 4 and j == 0:
                    continue
                m = N - j + i
                if m >= len(a):
                    continue
                ff = 1
                for t in range(i):
                    ff *= m - t
                if ff:
                    tot += Qi[j] * (ff * a[m])
        a.append(-tot / (lead * ((N + 4) * (N + 3) * (N + 2) * (N + 1))))
    out = []
    for m in range(4):
        s, hp = mp.mpc(0), mp.mpc(1)
        for n in range(m, len(a)):
            s += comb(n, m) * a[n] * hp
            hp *= h
        out.append(s)
    return out


def start_jet(rec, zs, terms=260):
    """the jet of y0 at zs from the series at 0; the walk numbers come from the recurrence, exactly"""
    r = len(rec) - 1
    val = lambda P, n: sum(a * n ** (4 - i) for i, a in enumerate(P))
    c = [1]
    for n in range(1, terms):
        num = -sum(val(rec[k], n) * c[n - k] for k in range(1, min(r, n) + 1))
        den = val(rec[0], n)
        assert num % den == 0
        c.append(num // den)
    out = []
    for m in range(4):
        s, zp = mp.mpc(0), mp.mpc(1)
        for n in range(m, terms):
            s += comb(n, m) * c[n] * zp
            zp *= zs
        out.append(s)
    return out


def return_sum(rec, target, sing, regular=False, halvings=40):
    """y0 continued from 0 to the real point target along a path above the real axis; (value, digits)"""
    q = operator(rec)
    others = [s for s in sing if abs(s - target) > mp.mpf(10) ** -12]
    radius = min(abs(s) for s in sing if abs(s) > mp.mpf(10) ** -12)
    terms = int((DPS + 8) * 3.33)
    dist = lambda z: min(abs(z - s) for s in sing)
    side = 1 if target > 0 else -1
    z = mp.mpf("0.4") * radius * mp.expj(mp.pi / 6 if side > 0 else 5 * mp.pi / 6)
    jet = start_jet(rec, z)
    d = mp.mpf("0.3") * min(abs(target - s) for s in others)
    goal = mp.mpc(target, 0) if regular else mp.mpc(target, d)
    while abs(goal - z) > mp.mpf(10) ** -(DPS - 5):
        rho = min(abs(z - s) for s in (others if regular else sing))
        h = goal - z
        if abs(h) > rho / 2:
            h = h / abs(h) * rho / 2
        jet = step(q, z, jet, h, terms)
        z += h
    if regular:
        return jet[0], DPS - 12
    seq = []
    for k in range(1, halvings + 1):
        h = -mp.mpc(0, d * mp.mpf(2) ** -k)
        jet = step(q, z, jet, h, terms)
        z += h
        seq.append(jet[0])

    a, b = richardson(seq[-9:]), richardson(seq[-10:-1])
    digits = int(-mp.log10(abs(a - b) / abs(a) + mp.mpf(10) ** -(DPS - 2)))
    return a, digits


def return_sum_at_zero(rec, sing, sigma, halvings=40):
    """z^sigma y0 continued to M = 0, the point z = infinity; (value, digits). The variable is u = 1/z, the
    function is g(u) = u^-sigma y0(1/u), and the path runs below the real axis of u, which is above that of z.
    With theta_u = -theta_z the equation of g is  sum over j of u^j R_j(theta_u + j) g = 0,
    R_j(x) = P_(r-j)(r - sigma - x)."""
    from fractions import Fraction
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
    q = operator([[int(x * den) for x in reversed(co)] for co in rec_u])
    nonzero = [x for x in sing if abs(x) > mp.mpf(10) ** -12]
    sing_u = [mp.mpc(0)] + [1 / x for x in nonzero]
    u = 1 / (mp.mpf("0.4") * min(abs(x) for x in nonzero)) * mp.expj(-mp.pi / 6)
    val = lambda P, n: sum(a * n ** (4 - i) for i, a in enumerate(P))
    c = [1]
    for n in range(1, 260):
        c.append(-sum(val(rec[k], n) * c[n - k] for k in range(1, min(r, n) + 1)) // val(rec[0], n))
    sg = mp.mpf(Fraction(sigma).numerator) / Fraction(sigma).denominator
    jet = [sum(x * mp.binomial(-n - sg, m) * u ** (-n - sg - m) for n, x in enumerate(c)) for m in range(4)]
    d = mp.mpf("0.3") * min(abs(x) for x in sing_u[1:])
    goal = mp.mpc(0, -d)
    terms = int((DPS + 8) * 3.33)
    while abs(goal - u) > mp.mpf(10) ** -(DPS - 5):
        rho = min(abs(u - x) for x in sing_u)
        h = goal - u
        if abs(h) > rho / 2:
            h = h / abs(h) * rho / 2
        jet = step(q, u, jet, h, terms)
        u += h
    seq = []
    for k in range(1, halvings + 1):
        h = mp.mpc(0, d * mp.mpf(2) ** -k)
        jet = step(q, u, jet, h, terms)
        u += h
        seq.append(jet[0])
    if Fraction(sigma).denominator == 1:
        a, b = richardson(seq[-9:]), richardson(seq[-10:-1])
    else:                                                   # with Q the expansion at M = 0 runs in powers of sqrt(u)
        powers = [mp.mpf(m) / 2 for m in range(1, 13)]
        a, b = richardson(seq[-37:], powers, 3), richardson(seq[-38:-1], powers, 3)
    return a, int(-mp.log10(abs(a - b) / abs(a) + mp.mpf(10) ** -(DPS - 2)))


def richardson(vals, powers=(1, 2, 3, 4), mult=2):
    """remove h^m, h^m log h, ... (mult terms for each power m) from values at h, h/2, h/4, ..."""
    s = list(vals)
    for m in powers:
        lam = mp.mpf(2) ** -m
        for _ in range(mult):
            s = [(s[i + 1] - lam * s[i]) / (1 - lam) for i in range(len(s) - 1)]
    return s[0]


# ---------------------------------------------------------------- the cards

def card_numbers(labels):
    """for each label: its level and the values L(1), L(2) and two periods between cusps, as strings"""
    path = os.path.join(ROOT, "data", "lmfdb", "card_numbers.json")
    store = json.load(open(path)) if os.path.exists(path) else {}
    need = [lab for lab in labels if lab not in store]
    if need:
        sys.path.insert(0, ROOT)
        import psycopg2
        from route.identify import MIRROR
        from top_value_numbers import card_periods
        cur = psycopg2.connect(**MIRROR).cursor()
        cur.execute("select label, level, traces[1:10] from mf_newforms where label = any(%s)", (need,))
        for label, level, traces in cur.fetchall():
            first = [int(x) for x in traces][:8]
            paths = [("0", "oo"), ("0", "1/2"), ("0", "1/3"), ("1/2", "1/3"), ("0", "1/5"), ("0", "1/7")]
            L1, L2, re, im = card_periods(int(level), first, paths)
            store[label] = dict(level=int(level), L1=mp.nstr(L1, 55), L2=mp.nstr(L2, 55),
                                R=mp.nstr(re[0], 55) if re else "0", I=mp.nstr(im[0], 55) if im else "0")
            print(f"   card {label}: L(1) = {mp.nstr(L1, 12)}, L(2) = {mp.nstr(L2, 12)}", flush=True)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            json.dump(store, open(path, "w"), indent=1)
    return {lab: store[lab] for lab in labels}


def rational(x, bound, digits):
    h0, h1, k0, k1, y = 0, 1, 1, 0, x
    for _ in range(60):
        a = int(mp.floor(y))
        h0, h1, k0, k1 = h1, a * h1 + h0, k1, a * k1 + k0
        if k1 > bound or abs(h1) > 100 * bound:
            return None
        if abs(x - mp.mpf(h1) / k1) < mp.mpf(10) ** -digits * max(1, abs(x)):
            return h1, k1
        if y == a:
            return None
        y = 1 / (y - a)
    return None


SQUAREFREE = [n for n in range(1, 1000) if all(n % (d * d) for d in range(2, 32))]


def name(W, card, digits):
    """W = (fraction) sqrt(n) pi^a X, or None"""
    if abs(W) < mp.mpf(10) ** -(digits - 2):
        return "0"
    for key in ("L1", "L2", "R", "I"):
        X = mp.mpf(card[key])
        if abs(X) < mp.mpf(10) ** -30:
            continue
        for n in SQUAREFREE:
            for a in range(-4, 5):
                r = rational(W / (mp.sqrt(n) * mp.pi ** a * X), 5000, digits)
                if r:
                    frac = f"{r[0]}/{r[1]}" if r[1] != 1 else f"{r[0]}"
                    root = f" √{n}" if n != 1 else ""
                    power = f" π^{a}" if a else ""
                    what = {"L1": "L(1)", "L2": "L(2)", "R": "R", "I": "I"}[key]
                    return f"({frac}){root}{power} {what}"
    return None


# ---------------------------------------------------------------- the scan

def scan(only=None):
    mp.mp.dps = DPS
    cells = json.load(open(os.path.join(HERE, "cell_generator.json")))["cells"]
    cells = [c for c in cells if c["cell"] in (only or CELLS)]
    cards = card_numbers(sorted({v["label"] for c in cells for v in c["found"].values()}))
    result = []
    for cell in cells:
        r = cell["shifts"]
        c = cell_walks(cell["blocks"], 6 * r + 60)
        rec = find_recurrence(c, r)
        sing = singular_points(rec)
        scale = 4 if "Q" in cell["blocks"] else 1
        print(f"{cell['cell']}: recurrence with {r} shifts, leading term {rec[0]}", flush=True)
        for M, v in sorted(cell["found"].items(), key=lambda kv: int(kv[0])):
            M = int(M)
            regular = str(M) not in cell["special"]
            if M == 0:
                from fractions import Fraction
                y, digits = return_sum_at_zero(rec, sing, Fraction(1, 2) if scale == 4 else 1)
            else:
                y, digits = return_sum(rec, mp.mpf(1) / (scale * M), sing, regular)
            use = min(40, digits - 3)
            names = [name(part, cards[v["label"]], use) if use >= 25 else None for part in (y.real, y.imag)]
            tiny = mp.mpf(10) ** -30
            place = "regular" if regular else "edge" if abs(y.imag) < tiny else "interior"
            result.append(dict(cell=cell["cell"], M=M, card=v["label"], digits=digits, place=place,
                               l2_zero=bool(abs(mp.mpf(cards[v["label"]]["L2"])) < tiny),
                               re=mp.nstr(y.real, 45), im=mp.nstr(y.imag, 45), name_re=names[0], name_im=names[1]))
            print(f"   M = {M:3d}  {v['label']:10s} {digits} digits  re {mp.nstr(y.real, 18):>22s}  "
                  f"{names[0] or 'no name'};  im {mp.nstr(y.imag, 18):>22s}  {names[1] or 'no name'}", flush=True)
    if not only:
        json.dump(result, open(os.path.join(HERE, "return_sum_scan.json"), "w"), indent=1)
    return result


def tally(result=None):
    """named or not, against the place of the point and against L(card, 2) zero or not"""
    result = result or json.load(open(os.path.join(HERE, "return_sum_scan.json")))
    named = lambda r: any(r[k] not in (None, "0") for k in ("name_re", "name_im"))
    tag = lambda r: f"{r['cell']} at {r['M']} ({r['card']})"
    count = lambda rows: f"{sum(named(r) for r in rows)} of {len(rows)}"
    print(f"\nThe tally over {len(result)} points. A point is named when a part that is not zero is a card value.")
    whole = lambda r: all(r[k] is not None for k in ("name_re", "name_im"))
    for place in ("interior", "regular", "edge"):
        rows = [r for r in result if r["place"] == place]
        print(f"   {place:9s} named {count(rows)}; every part a card value at {sum(whole(r) for r in rows)}")
    yes = [r for r in result if not r["l2_zero"]]
    no = [r for r in result if r["l2_zero"]]
    passed = sum(named(r) for r in yes) + sum(not named(r) for r in no)
    print(f"   the rule 'named exactly when L(card, 2) is not zero': {passed} of {len(result)}")
    print(f"      L(2) not zero: named {count(yes)}; not named: " + ", ".join(tag(r) for r in yes if not named(r)))
    print(f"      L(2) zero: named {count(no)}; named: " + ", ".join(tag(r) for r in no if named(r)))
    for place in ("edge", "interior"):
        a = [r for r in yes if r["place"] == place]
        b = [r for r in no if r["place"] == place]
        print(f"   {place}: L(2) not zero, named {count(a)}; L(2) zero, named {count(b)}")
    rows = [r for r in yes if r["place"] != "edge" and r["name_re"] != "0"]
    hit = sum("L(2)" in (r["name_re"] or "") for r in rows)
    print(f"   real part off the edges, L(2) not zero: a fraction times L(card, 2)/pi^2 at {hit} of {len(rows)}")


def checks():
    mp.mp.dps = DPS
    print("Checks")
    from cell_generator import constant_terms
    ok = tried = 0
    for b in ("K", "F3", "f3", "F4", "R4", "f4", "F5", "R5", "f5", "S33"):
        ok += block_walks(b, 6) == constant_terms(b, 6)
        tried += 1
    print(f"   exact walk numbers of the blocks against the constant terms, j = 0 to 6: {ok} of {tried} blocks")
    from su3_three_faces_action import RECURRENCE
    mine = find_recurrence(cell_walks(["S33"], 120), 10)
    same = all(a * RECURRENCE[0][0] == b * mine[0][0] for P, Pm in zip(RECURRENCE, mine) for a, b in zip(Pm, P))
    print(f"   the recurrence found for S33 equals the stored one: {same}")
    rec = find_recurrence(cell_walks(["K"] * 4, 60), 4)
    y, digits = return_sum(rec, mp.mpf(1) / 8, singular_points(rec))
    z0 = mp.mpf("0.1549333902310602140848372081073750887692")
    print(f"   K^4 at M = 8: return sum {mp.nstr(y.real / 8, 30)}, {digits} digits; "
          f"equal to Z0 to {int(-mp.log10(abs(y.real / 8 - z0) + mp.mpf(10) ** -40))} digits")


if __name__ == "__main__":
    if sys.argv[1:] == ["tally"]:
        tally()
    else:
        checks()
        out = scan(sys.argv[1:] or None)
        if not sys.argv[1:]:
            tally(out)
