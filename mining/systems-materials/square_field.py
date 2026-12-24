"""Rows 9 and 12: Delta = T1 + 1/T1 + T2 + 1/T2 with T1 T2 = z T2 T1, z a root of 1 of order q. (run time: 1 min)
q = 1 is the crystal without a field; z is the number by which the constant commutator of D = nabla + A enters.

1. The least polynomial P_q with P_q(Delta) = +-(U + 1/U + V + 1/V), U = T1^q, V = T2^q in the centre.
2. Band edges P_q(E) = +-4, checked against the energies on 400 random characters of the centre.
3. Response at energy E = scalar part of 1/(E - Delta).
4. Frobenius: characters with values in F_p at energy t, and a_p from the scalar part of (E - Delta)^(p-1) mod p.
5. The L-function by label, and the response as one of its values."""
import json
from math import comb
import numpy as np, sympy as sp
from mpmath import mp, mpf, pi, quad, cos, catalan
import chain
from chain import FieldAlgebra, PRIMES
import cypari
pari = cypari.pari
out = {}
mp.dps = 40
E, z = sp.symbols("E z")


def ident(q):
    F = FieldAlgebra(q); D = F.delta(); pw = [{(0, 0): [1] + [0] * (q - 1)}]
    for _ in range(q):
        pw.append(F.mul(pw[-1], D))
    cyc = sp.Poly(sp.cyclotomic_poly(q, z), z)
    low = lambda c: sp.rem(sp.Poly(sp.expand(c), z), cyc).as_expr()
    red = [{k: F.reduce(c) for k, c in x.items()} for x in pw]
    rest, poly = dict(red[q]), E ** q
    for d in range(q - 1, -1, -1):                       # remove the term T1^d with the power d of Delta
        c = low(rest.get((d, 0), 0))
        poly -= c * E ** d
        for k, v in red[d].items():
            rest[k] = low(rest.get(k, 0) - c * v)
    left = {k: v for k, v in rest.items() if v != 0}
    return poly, left == {k: 1 for k in ((q, 0), (-q, 0), (0, q), (0, -q))}


def energies(q, x, y):
    """check only: the q energies on one character of the centre, by numerical diagonalisation"""
    zz = np.exp(2j * np.pi / q)
    T1 = np.diag(zz ** np.arange(q)) * np.exp(1j * x)
    T2 = np.roll(np.eye(q), 1, axis=0) * np.exp(1j * y)
    return np.linalg.eigvalsh(T1 + T1.conj().T + T2 + T2.conj().T)


rng = np.random.default_rng(1)
polys = {}
for q in range(1, 7):
    P, ok = ident(q)
    c = [float(sp.re(sp.N(k.subs(z, sp.exp(2 * sp.pi * sp.I / q))))) for k in sp.Poly(P, E).all_coeffs()]
    polys[q] = c
    edges = np.sort(np.concatenate([np.roots(c[:-1] + [c[-1] - t]).real for t in (4, -4)]))
    worst = 0; mn = np.full(q, 9.); mx = np.full(q, -9.)
    for _ in range(400):
        x, y = rng.uniform(0, 2 * np.pi, 2)
        worst = max(worst, np.abs(np.polyval(c, energies(q, x, y)) - 2 * np.cos(q * x) - 2 * np.cos(q * y)).max())
    for x in (0, np.pi / q):
        for y in (0, np.pi / q):
            e = energies(q, x, y); mn = np.minimum(mn, e); mx = np.maximum(mx, e)
    be = np.sort(np.concatenate([mn, mx]))
    out[f"q={q}"] = dict(P=[round(v, 9) for v in c], identity_exact=bool(ok), worst_on_400=float(f"{worst:.1e}"),
                         edges=[round(float(v), 9) for v in edges], edge_error=float(f"{np.abs(edges - be).max():.1e}"))
    print(q, out[f"q={q}"], flush=True)


def g(t):                                                 # scalar part of 1/(t - Delta) at q = 1
    return quad(lambda a: 1 / mp.sqrt((t - 2 * cos(a)) ** 2 - 4), mp.linspace(0, pi, 5)) / pi


def finite(N, t):                                         # characters of order dividing N
    a = 2 * np.cos(2 * np.pi * np.arange(N) / N)
    return float((1 / (t - a[:, None] - a[None])).mean())


G5 = g(mpf(5))
out["response E=5"] = mp.nstr(G5, 30)
out["characters of order dividing N, E=5"] = {N: finite(N, 5) for N in (2, 4, 8, 16, 32)}
a = 2 * np.pi * np.arange(120) / 120
for q, e0, f in ((2, 3, 3), (3, -1, -1)):                 # response = P'(E)/q g(P(E))
    m = np.mean([np.mean(1 / (e0 - energies(q, x, y))) for x in a for y in a])
    out[f"response q={q}, E={e0}"] = [mp.nstr(f * G5, 20), "120^2 characters", float(m)]
val = quad(lambda a: mp.acosh((4 - 2 * cos(a)) / 2), mp.linspace(0, pi, 5)) / pi
out["mean log|4-Delta|"] = [mp.nstr(val, 25), "4 L(2,chi_-4)/pi", mp.nstr(4 * catalan / pi, 25)]
lg = {}
b = 2 * np.pi * (np.arange(240) + .5) / 240
for q in (2, 4, 6):
    d = np.mean([np.mean(np.log(np.abs(energies(q, x / q, y / q)))) for x in b[::2] for y in b[::2]])
    lg[q] = ["P_q(0)", round(polys[q][-1], 9), "4G/(pi q)", mp.nstr(4 * catalan / (pi * q), 12), "direct", round(float(d), 6)]
out["even q: mean log|E|"] = lg

curve = pari("ellinit([1,1,1,-10,-10])")                   # target 15.a, used only to compare
rows = {}; ok = okp = tot = 0
for p in [p for p in PRIMES if p > 5]:
    n = chain.count(chain.UNITS["Z[i]"], 5, 1, p)          # the curve has four further points: a_p = p + 1 - (n + 4)
    ap = p - 3 - n
    sc = sum(comb(p - 1, 2 * k) * pow(5, p - 1 - 2 * k, p) * comb(2 * k, k) ** 2 for k in range((p - 1) // 2 + 1)) % p
    tot += 1; ok += ap == int(pari.ellap(curve, p)); okp += (sc - ap) % p == 0
    rows[p] = [n, ap, sc]
out["a_p by count = 15.a"] = f"{ok} of {tot}"
out["scalar part of (5-Delta)^(p-1) = a_p mod p"] = f"{okp} of {tot}"
out["p: [characters, a_p, scalar part mod p]"] = rows
f3 = {}
for p in (7, 13, 19):                                      # z of order 3 lies in F_p when p = 1 mod 3; here E = -1
    F = FieldAlgebra(3); X = {(0, 0): [1, 0, 0]}
    base = {k: [-v % p for v in c] for k, c in F.delta().items()}; base[(0, 0)] = [p - 1, 0, 0]
    for _ in range(p - 1):
        X = {k: [v % p for v in c] for k, c in F.mul(X, base).items()}
    c = X[(0, 0)]; w = next(r for r in range(2, p) if (r * r + r + 1) % p == 0)
    f3[p] = [(c[0] + c[1] * w + c[2] * w * w) % p, "a_p of 15.a mod p", rows[p][1] % p]
out["q=3, E=-1: scalar part of (E-Delta)^(p-1) mod p"] = f3

pari.set_real_precision(38)
from fractions import Fraction
vals = {}
for d in (1, -4, 5, -3, -15, -20):
    c = "ellinit([1,1,1,-10,-10])" if d == 1 else f"ellinit(elltwist(ellinit([1,1,1,-10,-10]),{d}))"
    L = mpf(str(pari(f"lfun({c},1)")).replace(" ", "").replace("E", "e"))
    r = (G5 * pi / L) ** 2                                  # a rational number when G(5) = sqrt(rational) L/pi
    x = Fraction(int(mp.nint(r * mpf(10) ** 30)), 10 ** 30).limit_denominator(2000)
    hit = abs(r - mpf(x.numerator) / x.denominator) < mpf(10) ** -22
    vals[d] = ["conductor", int(pari(f"ellglobalred({c})")[0]), "(G pi/L)^2 =", str(x) if hit else "no fraction with denominator below 2000"]
out["G(5) against L(15.a twisted by d, 1)"] = vals
ap4 = {p: rows[p][1] * (1 if p % 4 == 1 else -1) for p in rows}
from route import identify
out["label of 15.a and of its twist by chi_-4"] = [[r["label"] for r in identify.newforms(2, N) or [] if all(r["traces"][p - 1] == v for p, v in w.items())]
                                                 for N, w in ((15, {p: rows[p][1] for p in rows}), (240, ap4))]
json.dump(out, open(__file__.replace(".py", ".json"), "w"), indent=1, default=str)
for k, v in out.items():
    if not k.startswith("q="):
        print(k, v)
