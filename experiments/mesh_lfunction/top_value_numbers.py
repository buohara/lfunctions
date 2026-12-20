"""The four numbers at the top value of a gluon surface of three faces, tested against the card there.

    python3 top_value_numbers.py             the four numbers for the two gluon surfaces (about 30 seconds)
    python3 top_value_numbers.py families    the return sum against the card for the fourteen hypergeometric
                                             families of four numbers per prime (needs the LMFDB mirror)
    python3 top_value_numbers.py scan        the return sum against the periods of the card and of its quadratic
                                             twists, for the two gluon surfaces and the fourteen families

Where the numbers come from. The closed walks c_n of a mesh obey a recurrence  sum_k P_k(n) c_(n-k) = 0  with
P_0(n) a multiple of n^4. Replacing n by n + e and keeping powers of e up to e^3 gives four series in place of
one: c_n(e) = c_n + e c_n' + e^2 c_n'' + e^3 c_n'''. With z = 1/M (z = 1/M^3 for tr U alone) the four solutions of
the equation of the family are

    y0 = sum c_n z^n,                                   the return sum
    y1 = y0 log z + sum c_n' z^n,
    y2 = y0 log^2 z / 2 + (sum c_n' z^n) log z + sum c_n'' z^n,
    y3 = y0 log^3 z / 6 + ... + sum c_n''' z^n.

Their values Y0, Y1, Y2, Y3 at the top value are the four numbers. Y0 is the constant W of the earlier scripts.
One limit: for e = 0 the first series is the walk series itself.

The two families: tr U alone, with one shift (su3_three_faces.py), top value M = 9, card 27.4.a.a; and the usual
action, with ten shifts (su3_three_faces_action.py), top value M = 18, card 114.4.a.d.
"""
import mpmath as mp

from su3_three_faces_action import RECURRENCE

ONE_SIDED = [[1, 0, 0, 0, 0], [-729, 1458, -1053, 324, -36]]          # n^4 c_n = 9 (3n-1)^2 (3n-2)^2 c_(n-1)
ORDER = 4                                                              # powers of e kept: 0..3


def taylor(coeffs, n):
    """P(n + e) as a list of the coefficients of 1, e, e^2, e^3 (whole numbers)"""
    out = []
    c = list(coeffs)
    fact = 1
    for i in range(ORDER):
        v = 0
        for a in c:
            v = v * n + a
        out.append(v // fact if v % fact == 0 else mp.mpf(v) / fact)
        deg = len(c) - 1
        c = [a * (deg - j) for j, a in enumerate(c[:-1])]
        fact *= i + 1
    return out


def mul(a, b):
    out = [mp.mpf(0)] * ORDER
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j in range(ORDER - i):
            out[i + j] += x * b[j]
    return out


def inverse(a):
    out = [mp.mpf(1) / a[0]]
    for i in range(1, ORDER):
        out.append(-sum(a[j] * out[i - j] for j in range(1, i + 1)) / a[0])
    return out


def four_numbers(rec, top, K=50, step=400, dps=360):
    """Y0..Y3 at z = 1/top, and the number of digits to which two extrapolations agree"""
    mp.mp.dps = dps
    z0 = mp.mpf(1) / top            # z at the top value, formed at the working precision
    r = len(rec) - 1
    a = [[mp.mpf(0)] * ORDER for _ in range(r)]          # a_(n-r) .. a_(n-1), with a_n = c_n(e) z0^n
    a[-1] = [mp.mpf(1)] + [mp.mpf(0)] * (ORDER - 1)
    S = list(a[-1])
    zp = [z0 ** k for k in range(r + 1)]
    part = []
    for n in range(1, K * step + 1):
        num = [mp.mpf(0)] * ORDER
        for k in range(1, r + 1):
            t = mul([mp.mpf(x) for x in taylor(rec[k], n)], a[-k])
            num = [x + y * zp[k] for x, y in zip(num, t)]
        an = mul([-x for x in num], inverse([mp.mpf(x) for x in taylor(rec[0], n)]))
        a.append(an)
        a.pop(0)
        S = [x + y for x, y in zip(S, an)]
        if n % step == 0:
            part.append((n, list(S)))

    def limit(rows, m):
        A = mp.matrix(len(rows), len(rows))
        rhs = mp.matrix(len(rows), 1)
        for i, (n, s) in enumerate(rows):
            rhs[i] = s[m]
            A[i, 0] = 1
            for j in range(1, len(rows)):
                A[i, j] = -mp.mpf(1) / mp.mpf(n) ** j
        return mp.lu_solve(A, rhs)[0]

    G, digits = [], []
    for m in range(ORDER):
        g = limit(part, m)
        G.append(g)
        digits.append(int(-mp.log10(abs(g - limit(part[6:], m)) / abs(g))))
    lg = mp.log(z0)
    Y = [sum(lg ** j / mp.factorial(j) * G[k - j] for j in range(k + 1)) for k in range(ORDER)]
    return Y, min(digits)


def card_periods(level, first, paths):
    """L(1), L(2) of the card and two periods read from paths between cusps: one real part and one imaginary part"""
    import cypari
    pari = cypari.pari
    pari.allocatemem(2 * 10 ** 9)
    pari.default("realprecision", 60)
    pari(f"mf = mfinit([{level},4],0); B = mfeigenbasis(mf);")
    for k in range(1, int(pari("#B")) + 1):
        try:
            a = [int(x) for x in pari(f"mfcoefs(B[{k}], 10)")]
        except Exception:
            continue
        if a[1:len(first) + 1] == first:
            break
    else:
        raise SystemExit("form not found")
    pari(f"F = B[{k}]; L = lfunmf(mf, F); fs = mfsymbol(mf, F);")
    num = lambda g: mp.mpf(str(g).replace(" E", "e"))
    L1, L2 = num(pari("lfun(L, 1)")), num(pari("lfun(L, 2)"))
    re, im = [], []
    for s1, s2 in paths:
        pol = pari(f"mfsymboleval(fs, [{s1}, {s2}])")
        for j in range(3):
            c = pari.polcoef(pol, j)
            x, y = num(pari.real(c)), num(pari.imag(c))
            if abs(x) > mp.mpf(10) ** -30:
                re.append(x)
            if abs(y) > mp.mpf(10) ** -30:
                im.append(y)
    return L1, L2, re, im


def relation(vec, names, maxcoeff=10 ** 6):
    rel = mp.pslq(vec, maxcoeff=maxcoeff, maxsteps=10 ** 5)
    if not rel:
        return "none found"
    return " + ".join(f"({c}) {n}" for c, n in zip(rel, names)) + " = 0"


def report(title, rec, top, level, first, paths):
    print(title)
    Y, digits = four_numbers(rec, top)
    mp.mp.dps = 45
    for k in range(4):
        print(f"   Y{k} = {mp.nstr(Y[k], 40)}")
    print(f"   (two extrapolations agree to {digits} digits)")
    pi2, z3 = mp.pi ** 2, mp.zeta(3)
    print("   Y3 against pi^2 Y1 and zeta(3) Y0:  ", relation([Y[3], pi2 * Y[1], z3 * Y[0]], ["Y3", "pi^2 Y1", "zeta(3) Y0"]))
    L1, L2, re, im = card_periods(level, first, paths)
    print(f"   card: L(1) = {mp.nstr(L1, 20)}, L(2) = {mp.nstr(L2, 20)}")
    print("   Y1 against L(1):                    ", relation([Y[1], L1], ["Y1", "L(1)"]))
    if abs(L2) > mp.mpf(10) ** -30:
        print("   Y2, pi^2 Y0 against L(2):           ", relation([Y[2], pi2 * Y[0], L2], ["Y2", "pi^2 Y0", "L(2)"]))
    if re:
        print("   Y2, pi^2 Y0 against pi^2 R:         ", relation([Y[2], pi2 * Y[0], pi2 * re[0]], ["Y2", "pi^2 Y0", "pi^2 R"]),
              f"  with R = {mp.nstr(re[0], 25)}, the real part of a period of the card between two cusps")
    if im:
        print("   L(1) against pi I:                  ", relation([L1, mp.pi * im[0]], ["L(1)", "pi I"]),
              f"  with I = {mp.nstr(im[0], 25)}, an imaginary part")
    print("   Y0 against all of the above:        ",
          relation([Y[0], Y[1], Y[2], pi2 * Y[1], Y[3]] + ([pi2 * re[0]] if re else []) + [L1 / mp.pi],
                   ["Y0", "Y1", "Y2", "pi^2 Y1", "Y3"] + (["pi^2 R"] if re else []) + ["L(1)/pi"], maxcoeff=10 ** 4))
    return Y


FAMILIES = ["1/5 2/5 3/5 4/5", "1/10 3/10 7/10 9/10", "1/2 1/2 1/2 1/2", "1/3 1/3 2/3 2/3", "1/3 2/3 1/2 1/2",
            "1/4 3/4 1/2 1/2", "1/8 3/8 5/8 7/8", "1/6 5/6 1/2 1/2", "1/12 5/12 7/12 11/12", "1/4 1/4 3/4 3/4",
            "1/4 3/4 1/3 2/3", "1/6 5/6 1/4 3/4", "1/6 1/6 5/6 5/6", "1/6 5/6 1/3 2/3"]


def families():
    """for each family: the form at its special point, found from the walk series modulo p among the weight 4 forms
    of the LMFDB, and a test of the return sum W against L(2)/pi^2 of that form"""
    import os
    import sys
    from fractions import Fraction
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    import psycopg2
    import cypari
    from route.identify import MIRROR
    pari = cypari.pari
    pari.allocatemem(2 * 10 ** 9)
    pari.default("realprecision", 40)
    cur = psycopg2.connect(**MIRROR).cursor()
    cur.execute("select label, level, traces, fricke_eigenval, analytic_rank from mf_newforms"
                " where weight = 4 and dim = 1 and char_order = 1 and level <= 2500")
    forms = cur.fetchall()
    primes = [p for p in range(13, 200) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
    named = zero = 0
    for fam in FAMILIES:
        alpha = [Fraction(x) for x in fam.split()]
        tr = {}
        for p in primes:
            tot, term = 0, 1
            for n in range(p):
                tot = (tot + term) % p
                for a in alpha:
                    term = term * ((a.numerator + n * a.denominator) % p) * pow(a.denominator, p - 2, p) % p
                term = term * pow(pow(n + 1, 4, p), p - 2, p) % p if n + 1 < p else 0
            tr[p] = tot
        hits = [f for f in forms if all((int(f[2][p - 1]) - tr[p]) % p == 0 for p in primes if f[1] % p)]
        assert len(hits) == 1
        label, N, traces, fricke, rank = hits[0]
        pari(f"L = lfuncreate([[{','.join(str(int(x)) for x in traces)}], 0, [0,1], 4, {int(N)}, {int(fricke)}])")
        assert int(pari("lfuncheckfeq(L)")) < -100
        mp.mp.dps = 40
        L2 = mp.mpf(str(pari("lfun(L, 2)")).replace(" E", "e"))
        W = mp.hyper([mp.mpf(a.numerator) / a.denominator for a in alpha], [1, 1, 1], 1)
        rel = None
        if rank == 0:
            mp.mp.dps = 25
            rel = mp.pslq([W, L2 / mp.pi ** 2], maxcoeff=10 ** 5, maxsteps=10 ** 4)
        named += bool(rel)
        zero += rank > 0
        print(f"   {fam:22s} {label:11s} rank {rank}   W = {mp.nstr(W, 18)}   "
              + (f"{rel[0]} W = {-rel[1]} L(2)/pi^2" if rel else ("zero at the centre" if rank else "no relation with L(2)/pi^2")))
    print(f"   families with a zero at the centre: {zero} of {len(FAMILIES)};"
          f" return sum a rational multiple of L(2)/pi^2: {named} of {len(FAMILIES) - zero} without a zero")


def rational(x, bound=5000, digits=40):
    """x as a fraction with denominator up to bound, or None; by continued fractions"""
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


def scan_one(W, values, top=1000):
    """every W = (fraction) sqrt(n) pi^a X, with n squarefree below top, a from -4 to 4 and X a period of the card;
    the periods of the card twisted by a quadratic character are among these"""
    squarefree = [n for n in range(1, top) if all(n % (d * d) for d in range(2, 32))]
    hits = []
    for name, X in values.items():
        if abs(X) < mp.mpf(10) ** -30:
            continue
        for n in squarefree:
            for a in range(-4, 5):
                r = rational(W / (mp.sqrt(n) * mp.pi ** a * X))
                if r:
                    hits.append(f"({r[0]}/{r[1]}) sqrt({n}) pi^{a} {name}")
    return hits, 9 * len(squarefree) * sum(abs(X) > mp.mpf(10) ** -30 for X in values.values())


def scan():
    """the partner test, first part: is the return sum a period of the card or of a quadratic twist of it?"""
    import os
    import sys
    from fractions import Fraction
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    import psycopg2
    import cypari
    from route.identify import MIRROR
    print("1. The two gluon surfaces: Y0 against sqrt(n) pi^a times L(1), R, I of the card")
    for title, rec, top, level, first, paths in (
            ("tr U alone, 27.4.a.a", ONE_SIDED, 729, 27, [1, -3, 0, 1, -15],
             [("0", "1/3"), ("1/3", "2/3"), ("0", "1/9"), ("0", "oo")]),
            ("the usual action, 114.4.a.d", RECURRENCE, 18, 114, [1, 2, -3, 4, -11, -6, -15, 8],
             [("0", "1/2"), ("0", "1/3"), ("0", "1/6"), ("0", "1/19"), ("0", "oo")])):
        Y, _ = four_numbers(rec, top)
        L1, L2, re, im = card_periods(level, first, paths)
        mp.mp.dps = 55
        hits, trials = scan_one(Y[0], {"L(1)": L1, "R": re[0], "I": im[0]})
        print(f"   {title}: {trials} trials, {'none found' if not hits else hits}")
    print("2. The fourteen hypergeometric families: W against sqrt(n) pi^a times L(1), L(2) of the card")
    pari = cypari.pari
    pari.default("realprecision", 60)
    cur = psycopg2.connect(**MIRROR).cursor()
    cur.execute("select label, level, traces, fricke_eigenval, analytic_rank from mf_newforms"
                " where weight = 4 and dim = 1 and char_order = 1 and level <= 2500")
    forms = cur.fetchall()
    primes = [p for p in range(13, 200) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
    named = 0
    for fam in FAMILIES:
        alpha = [Fraction(x) for x in fam.split()]
        tr = {}
        for p in primes:
            tot, term = 0, 1
            for n in range(p):
                tot = (tot + term) % p
                for a in alpha:
                    term = term * ((a.numerator + n * a.denominator) % p) * pow(a.denominator, p - 2, p) % p
                term = term * pow(pow(n + 1, 4, p), p - 2, p) % p if n + 1 < p else 0
            tr[p] = tot
        label, N, traces, fricke, rank = next(f for f in forms if all((int(f[2][p - 1]) - tr[p]) % p == 0
                                                                      for p in primes if f[1] % p))
        pari(f"L = lfuncreate([[{','.join(str(int(x)) for x in traces)}], 0, [0,1], 4, {int(N)}, {int(fricke)}])")
        mp.mp.dps = 55
        num = lambda g: mp.mpf(str(g).replace(" E", "e"))
        W = mp.hyper([mp.mpf(a.numerator) / a.denominator for a in alpha], [1, 1, 1], 1)
        hits, _ = scan_one(W, {"L(1)": num(pari("lfun(L, 1)")), "L(2)": num(pari("lfun(L, 2)"))}, top=400)
        named += bool(hits)
        print(f"   {fam:22s} {label:11s} rank {rank}   {'W = ' + hits[0] if hits else 'none found'}")
    print(f"   return sum a period of the card or of a quadratic twist: {named} of {len(FAMILIES)}")


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "families":
        families()
        sys.exit()
    if len(sys.argv) > 1 and sys.argv[1] == "scan":
        scan()
        sys.exit()
    report("1. tr U alone, top value M = 9, card 27.4.a.a", ONE_SIDED, 729, 27, [1, -3, 0, 1, -15],
           [("0", "1/3"), ("1/3", "2/3"), ("0", "1/9"), ("0", "oo")])
    report("2. the usual action, top value M = 18, card 114.4.a.d", RECURRENCE, 18, 114,
           [1, 2, -3, 4, -11, -6, -15, 8], [("0", "1/2"), ("0", "1/3"), ("0", "1/6"), ("0", "1/19"), ("0", "oo")])
