"""Rows 16 and 17, the chain's side: the ring and the rotating molecule. Run time: about 10 s. Writes rotor_ring.json.
The direct sums that these numbers are compared with are in reference.py, and compare.py sets the two together.

Ring. D = u d/dtheta, u the unit direction along the ring (u^2 = 1), radius 1. On exp(i k theta), -D^2 = k^2.
With a constant A = i a u the wave k has -D^2 = (k + a)^2.
Molecule. The orientation is a rotor R of three dimensions; a function of R is a polynomial in its four components.
d_a f(R) = d/dt f(R exp(t B_a / 2)), and D = sum of B_a d_a over the three unit bivectors.
"""
import json
import os
from itertools import product

import mpmath as mp
import sympy as sp

import cl

mp.mp.dps = 40
OUT, LSIDE = {}, {}
S = lambda x: mp.nstr(x, 30)
PRIMES = [p for p in range(2, 100) if all(p % q for q in range(2, p))]


def L(s, chi, N):
    """Dirichlet L-function from the Hurwitz zeta function; chi is a list of N values"""
    return mp.mpf(N)**(-s) * sum(chi[a % N] * mp.zeta(s, mp.mpf(a) / N) for a in range(1, N + 1) if chi[a % N])


CHI5 = [0, 1, -1, -1, 1]
CHI4 = [0, 1, 0, -1]
CHI3 = [0, 1, -1]
CHI8 = [0, 1, 0, 1, 0, -1, 0, -1]                       # chi_-8: 1, 3 -> 1; 5, 7 -> -1

# ------------------------------------------------------------------ row 16
for s in (1, 2, 3):
    LSIDE[f"ring Mellin s={s}"] = S(mp.gamma(s) * 2 * mp.zeta(2 * s))
for name, sg in (("1/5", 1), ("2/5", -1)):
    LSIDE[f"ring A={name}, sum 1/(k+a)^2"] = S(mp.mpf(25) / 2 * ((1 - mp.mpf(1) / 25) * mp.zeta(2) + sg * L(2, CHI5, 5)))
LSIDE["ring zeta(2)"] = S(mp.zeta(2))
ok = 0
for p in PRIMES:
    if p != 5:
        z = mp.expjpi(mp.mpf(2) * p / 5)
        ok += abs((z + z**4 - z**2 - z**3) - CHI5[p % 5] * mp.sqrt(5)) < 1e-30
OUT["ring, A = 1/5: Frobenius sends sqrt5 to chi5(p) sqrt5"] = [ok, len(PRIMES) - 1]

# ------------------------------------------------------------------ row 17: the operator
r = sp.symbols("r0:4")
BIV = [cl.biv(1, 2), cl.biv(2, 0), cl.biv(0, 1)]
KEYS = [(), *[next(iter(b)) for b in BIV]]
SG = [1, *[next(iter(b.values())) for b in BIV]]
R = {k: s * x for k, s, x in zip(KEYS, SG, r)}


def d(a, f):
    """derivative of f along R -> R B_a / 2"""
    V = cl.scale(cl.gp(R, BIV[a]), sp.Rational(1, 2))
    return sp.expand(sum(sp.diff(f, x) * s * V.get(k, 0) for x, k, s in zip(r, KEYS, SG)))


def ex(F):
    return {k: sp.expand(v) for k, v in F.items() if sp.expand(v) != 0}


def D(F):
    out = {}
    for a in range(3):
        out = cl.add(out, cl.gp(BIV[a], {k: d(a, v) for k, v in F.items()}))
    return ex(out)


lap = lambda f: sum(sp.diff(f, x, 2) for x in r)
tried = ok_s = 0
ok_b = {1: 0, -1: 0}
for e in product(range(5), repeat=4):
    if sum(e) > 4:
        continue
    f = sp.prod([x**k for x, k in zip(r, e)])
    D1 = D({(): f})
    D2 = D(D1)
    n, r2 = sum(e), sum(x * x for x in r)
    tried += 1
    ok_s += sp.expand(D2.get((), 0) - (n * (n + 2) * f - r2 * lap(f)) / 4) == 0
    for s in (1, -1):
        ok_b[s] += ex(cl.add(cl.grade(D2, 2), D1, -s)) == {}
OUT["scalar part of D^2 = [n(n+2) - |R|^2 lap]/4, j = n/2, monomials of degree <= 4"] = [ok_s, tried]
OUT["bivector part of D^2 = +D, = -D (cases)"] = [ok_b[1], ok_b[-1], tried]

cnt = []
for n in range(0, 7):
    mons = [e for e in product(range(n + 1), repeat=4) if sum(e) == n]
    cs = sp.symbols(f"c0:{len(mons)}")
    f = sum(ci * sp.prod([x**k for x, k in zip(r, e)]) for ci, e in zip(cs, mons))

    def free(eqs):
        if not eqs:
            return len(cs)
        return len(cs) - sp.Matrix([[sp.diff(q, ci) for ci in cs] for q in eqs]).rank()
    e1 = sp.Poly(sp.expand(lap(f)), *r).coeffs() if n > 1 else []
    cnt.append([str(sp.Rational(n, 2)), free(e1), free(e1 + (sp.Poly(d(2, f), *r).coeffs() if n else []))])
OUT["j, all waves on the rotors, waves that turns about the axis leave alone"] = cnt

# ------------------------------------------------------------------ row 17: characters at a turn, and Frobenius
for name, turn, chi, N in (("half", 2, CHI4, 4), ("third", 3, CHI3, 3), ("quarter", 4, CHI8, 8)):
    vals = [mp.sin(m * mp.pi / turn) / mp.sin(mp.pi / turn) for m in range(1, 401, 2)]
    OUT[f"character of odd label m at a {name} turn = chi_-{N}(m)"] = [
        sum(abs(v - chi[m % N]) < 1e-20 for v, m in zip(vals, range(1, 401, 2))), 200]
fr = 0
R4 = {(): 1, **{k: v for k, v in BIV[2].items()}}       # sqrt2 times the rotor of a quarter turn: 1 + B
for p in PRIMES[1:]:
    P, Q = {(): 1}, {(): 1}
    for _ in range(p):
        P = cl.gp(P, R4)
    for _ in range(3 * p):
        Q = cl.gp(Q, R4)
    # R^p + R^3p = chi(p) (R + R^3) = chi(p) sqrt2 B ; times sqrt2^(3p) : 2^p P + Q = chi(p) sqrt2^(3p+1) B
    fr += cl.equal(cl.add(cl.scale(P, 2**p), Q), cl.scale(BIV[2], CHI8[p % 8] * 2**((3 * p + 1) // 2)))
OUT["quarter turn: R^p + R^3p = chi_-8(p) (R + R^3), odd primes"] = [fr, len(PRIMES) - 1]

# ------------------------------------------------------------------ row 17: partition function from the L-side
for s in (2, 3, 4):
    LSIDE[f"molecule Mellin s={s}"] = S(mp.gamma(s) * mp.mpf(4)**s * (1 - mp.mpf(2)**(1 - 2 * s)) * mp.zeta(2 * s - 1))
    LSIDE[f"quarter turn Mellin s={s}"] = S(mp.gamma(s) * mp.mpf(4)**s * L(2 * s, CHI8, 8))
T = sp.symbols("t")
val = lambda k: (1 - sp.Integer(2)**(1 + 2 * k)) * sp.zeta(-2 * k - 1)
ser = 1 / T + sum((-T / 4)**k / sp.factorial(k) * val(k) for k in range(8))
Zs = sp.series(sp.expand(ser * sp.series(sp.exp(T / 4), T, 0, 9).removeO()), T, 0, 7).removeO()
OUT["Z of the molecule at small t, from zeta(-1), zeta(-3), ..."] = str(sp.expand(Zs))
Lneg = [sp.nsimplify(mp.nstr(L(-2 * k, CHI8, 8), 30), rational=True) for k in range(8)]
OUT["L(-2k, chi_-8), k = 0..4"] = [str(x) for x in Lneg[:5]]
OUT["odd-m sums at s = 0: half, third, quarter"] = [mp.nstr(x, 10) for x in (
    L(0, CHI4, 4), (1 - CHI3[2]) * L(0, CHI3, 3), L(0, CHI8, 8))]
Ns = sp.series(sp.expand(sum((-T / 4)**k / sp.factorial(k) * Lneg[k] for k in range(8)) * sp.series(sp.exp(T / 4), T, 0, 9).removeO()), T, 0, 7).removeO()
OUT["sum of characters at a quarter turn, small t"] = str(sp.expand(Ns))
for tt in ("1/50", "1/20"):
    q = sp.Rational(tt)
    LSIDE[f"Z molecule t={tt}"] = S(mp.mpf(sp.N(Zs.subs(T, q), 40)))
    LSIDE[f"expectation of a quarter turn t={tt}"] = S(mp.mpf(sp.N((Ns / Zs).subs(T, q), 40)))
OUT["L(1-2k, chi_-4), k = 1..4"] = [mp.nstr(mp.chop(L(1 - 2 * k, CHI4, 4), 1e-30), 5) for k in range(1, 5)]
for Tk in (20, 77, 300):                                # even minus odd j, from the mirror form of L(2s-1, chi_-4)
    t = mp.mpf("85.3") / Tk
    LSIDE[f"H2 even minus odd, {Tk} K"] = S(mp.exp(t / 4) * (mp.pi / t)**mp.mpf(1.5) * sum(
        (-1)**n * (2 * n + 1) * mp.exp(-mp.pi**2 * (2 * n + 1)**2 / (4 * t)) for n in range(60)))

json.dump(dict(out=OUT, l_side=LSIDE), open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "rotor_ring.json"), "w"), indent=1)
for k, v in {**OUT, **LSIDE}.items():
    print(k, ":", v)
