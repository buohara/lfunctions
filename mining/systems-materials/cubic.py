"""Row 14: the three cubic crystals at the energy of the constant character. (run time: about 2 min)

Delta = sum of T_u over the shortest translations; at chi = 1 it is z = 6, 8, 12, so the energy is fixed by the group.
Constant: W = z times the scalar part of 1/(z - Delta).
1. W by the average over the characters.
2. Frobenius: number of characters with values in F_p at Delta = z; a_p from it; numbers alpha of an imaginary field.
3. W as a value at s = 1 of the L-function."""
import json
from fractions import Fraction
import numpy as np, sympy as sp
from mpmath import mp, mpf, quad, pi, sqrt, agm, cos, sin
import chain
from chain import PRIMES, UNITS
import cypari
pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
pari.set_real_precision(38)
mp.dps = 38
Z = {"sc": 6, "bcc": 8, "fcc": 12}
FORM = {"sc": (24, -24), "bcc": (16, -4), "fcc": (12, -3)}       # level and character of the candidate forms
out = {}


def const(net):
    """the average over two characters is an arithmetic-geometric mean, the last one is done numerically"""
    if net == "sc":                                         # mean over two: 1/agm(t, sqrt(t^2 - 16)), t = 6 - 2 cos a
        s2 = lambda a: 4 * sin(a / 2) ** 2                  # t - 4
        return 6 * quad(lambda a: 1 / agm(4 + s2(a), sqrt(s2(a) * (8 + s2(a)))), [0, .01, .1, .5, 1, 2, pi]) / pi
    if net == "bcc":                                        # Delta = 8 cos a cos b cos c; mean over two: 1/agm(1, sin a)
        return quad(lambda a: 1 / agm(1, sin(a)), [0, .01, .1, .5, 1, pi / 2]) * 2 / pi
    return fcc()


def fcc():
    """x = tan(b/2): db/sqrt(..) = 2 dx / sqrt((P + Q x^2)(R + S x^2)), P = D-, ..., whose mean is 1/agm"""
    def inner(a):
        P, Q = 4 * sin(a / 2) ** 2, 4      # (3-ca) - (1+ca) cos b times 1+x^2
        R, S = 4, 4 * cos(a / 2) ** 2
        return 1 / (4 * agm(sqrt(P * S), sqrt(Q * R)))       # mean over b of 1/(4 sqrt(..)) = (1/4) / agm(sqrt(PS), sqrt(QR))
    return 12 * quad(inner, [mpf(10) ** -40, .01, .1, .5, 1, 2, pi]) / pi


from route import identify


def label(N, co):
    rows = identify._query("SELECT label, traces[1:100] FROM mf_newforms WHERE weight = 3 AND level = %s AND dim = 1", (N,))
    return None if rows is None else [r[0] for r in rows if all(int(r[1][p - 1]) == co[p] for p in PRIMES)]


for name, z in list(Z.items()) + [("sc, twisted form", 6)]:
    net = name.split(",")[0]; J = 2 if "," in name else 1
    W = const(net)
    N, D = FORM[net]
    gp = pari(f"mf=mfinit([{N},3,{D}],0); F=mfeigenbasis(mf); [#F, mfcoefs(F[{J}],100), lfun(lfunmf(mf,F[{J}]),1), lfun(lfunmf(mf,F[{J}]),2)]")
    co = [int(x) for x in gp[1]]; L = [mpf(str(gp[i]).replace(" ", "").replace("E", "e")) for i in (2, 3)]
    row = {"W": mp.nstr(W, 28), "form": label(N, co), "forms of this kind": int(gp[0])}
    ok = tot = okc = 0; diffs = {}
    for p in PRIMES:
        if p <= 3: continue
        T = chain.delta_table(UNITS[net], p)
        n = int((T == z % p).sum())
        diffs[p] = n - co[p]
        tot += 1
    # target form of the count, with chi the characters of small conductor found on the primes below 30 and tested on the rest
    fits = []
    from itertools import product
    chis = {"1": lambda p: 1, "chi_-4": lambda p: chain.legendre(-1, p), "chi_-3": lambda p: chain.legendre(-3, p), "chi_12": lambda p: chain.legendre(3, p),
            "chi_8": lambda p: chain.legendre(2, p), "chi_-8": lambda p: chain.legendre(-2, p), "chi_-24": lambda p: chain.legendre(-6, p), "chi_24": lambda p: chain.legendre(6, p)}
    for A, B, C, ch in product(range(-9, 10), range(-15, 16), range(0, 7), chis):
        if (C == 0) == (ch == "1") and all(d == p * p + A * p + B + C * p * chis[ch](p) for p, d in diffs.items() if p < 30):
            fits.append([f"p^2 + a_p {A:+d} p {C:+d} p {ch} {B:+d}", f"{sum(d == p * p + A * p + B + C * p * chis[ch](p) for p, d in diffs.items() if p > 30)} of {sum(p > 30 for p in diffs)}"])
    row["count, fitted below 30, tested above"] = fits
    # numbers alpha: a_p = alpha^2 + conjugate
    d0 = {"sc": 6, "bcc": 1, "fcc": 3}[net]; hits = split = 0; ex = {}
    for p in PRIMES:
        if p <= 3: continue
        reps = [2 * (a * a - d0 * b * b) for a in range(0, 11) for b in range(0, 11) if a * a + d0 * b * b == p]
        if net == "sc": reps += [2 * s * (2 * a * a - 3 * b * b) for s in (1, -1) for a in range(8) for b in range(8) if 2 * a * a + 3 * b * b == p]
        if reps: split += 1
        hits += (co[p] in reps) if reps else co[p] == 0
        ex[p] = co[p]
    row["a_p = alpha^2 + conjugate (or 0)"] = f"{hits} of {tot}"; row["a_p"] = ex
    for i, k in ((0, 1), (1, 2)):
        r = (W * pi ** k / L[i]) ** 2
        x = Fraction(int(mp.nint(r * mpf(10) ** 30)), 10 ** 30).limit_denominator(2000)
        row[f"(W pi^{k}/L({k}))^2"] = [str(x), "error", mp.nstr(abs(r - mpf(x.numerator) / x.denominator), 3)]
    out[name] = row
    print(name, json.dumps(row, default=str), flush=True)
json.dump(out, open("cubic.json", "w"), indent=1)
