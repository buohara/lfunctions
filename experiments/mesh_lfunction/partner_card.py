"""A name for Z1: the partner of the card 6.4.a.a.

    python3 partner_card.py [digits]        80 digits by default, about one minute

The card. f = q prod (1 - q^n)^2 (1 - q^2n)^2 (1 - q^3n)^2 (1 - q^6n)^2 = q - 2q^2 - 3q^3 + 4q^4 + 6q^5 + ... is the
modular form 6.4.a.a. Its values are L(f, 1), L(f, 2), L(f, 3), and Z0 = 3 L(f, 2)/pi^2.

The partner. E = (E4(q) + 4 E4(q^2) + 9 E4(q^3) + 36 E4(q^6))/50 has the same symmetry as f and starts with 1. The
quotient E^2/f has the same symmetry, the same weight and one pole, 1/q. Every form of this kind with the pole 1/q
and no constant term is E^2/f - (58/5) E plus a multiple of f. The partner is the one whose term in q is 55 q:

    F = E^2/f - (58/5) E - (1584/25) f = 1/q + 55 q + 736 q^2 + 7911 q^3 + ...

The values. For a series g = sum a_n q^n without a constant term, G(tau) = sum a_n n^-3 q^n, and the symmetry
tau -> -1/(6 tau) turns G into G plus a polynomial of degree 2. The two numbers of the polynomial are the values
of g at s = 3 and s = 2:

    G(tau) - 6 tau^2 G(-1/(6 tau)) = L(g, 3) (1 - 6 tau^2) + 2 pi i L(g, 2) tau.

For f these are the values of the L-function, and L(f, 3) = (pi^2/3) L(f, 1). For the partner the same identity
defines L(F, 3) and L(F, 2). Checks: the polynomial form is tested at three further points for f and for F; the
values of f are compared with the mesh (Z0 and the twin P1); the same values are computed a second way, from one
series at the fixed point tau = i/sqrt(6) of the symmetry,

    L(g, 2) = 2 sum a_n n^-2 (1 + x_n) e^(-x_n),    L(g, 3) = sum a_n n^-3 (1 + x_n + x_n^2) e^(-x_n),    x_n = 2 pi n/sqrt(6);

and the product relation of the card and its partner is searched.

The test. Z1 against 1, 1/pi^2 and L(F, 2)/pi^2, and the unnamed number P1'' against 1, 1/pi^2, L(f, 1) and
L(F, 3)/pi^2.

The literature. S. Laporta, Int. J. Mod. Phys. A 23 (2008) 5007 (arXiv:0803.1007), equations 80 and 81, found by
fitting that Z0 pi^3 = (3 sqrt(3)/8) C and Z1 pi^3 = -(sqrt(3)/20)(3C + 7E) + pi^3/4 - pi/3, with
C = int_0^1 Kc(x)^2/sqrt(1 - x) dx, E = int_0^1 Ec(x)^2/sqrt(1 - x) dx, Kc = (2 pi/sqrt(27)) 2F1(1/3, 2/3; 1; x) and
Ec = (2 pi/sqrt(27)) 2F1(1/3, -1/3; 1; x). Part 7 computes C and E and compares: the formula for Z1 found here is
Laporta's, with his two integrals read as the values at s = 2 of the card and of its partner.
"""
import sys
from fractions import Fraction

import mpmath as mp

mp.mp.dps = int(sys.argv[1]) if len(sys.argv) > 1 else 80
pi = mp.pi
TERMS = 700


def series():
    """f, E and F as lists of fractions; index n holds the coefficient of q^(n - 1) for F and of q^n for f, E"""
    N = TERMS + 3
    prod = [0] * N
    prod[0] = 1
    for d in (1, 2, 3, 6):
        for _ in range(2):
            for n in range(d, N, d):
                for k in range(N - 1, n - 1, -1):
                    prod[k] -= prod[k - n]
    f = [0] + prod[:N - 1]                                   # f = q * product
    sigma3 = [0] * N
    for d in range(1, N):
        for n in range(d, N, d):
            sigma3[n] += d ** 3
    E = [Fraction(0)] * N
    E[0] = Fraction(1)
    for d in (1, 2, 3, 6):
        for n in range(1, (N - 1) // d + 1):
            E[d * n] += Fraction(240 * d * d * sigma3[n], 50)
    E2 = [sum(E[i] * E[n - i] for i in range(n + 1)) for n in range(N)]
    quo = [Fraction(0)] * (N - 1)                            # E^2 / (f/q), so E^2/f = quo / q
    for n in range(N - 1):
        quo[n] = E2[n] - sum(quo[i] * prod[n - i] for i in range(n))
    c0 = quo[1]
    F = [quo[n] - c0 * (E[n - 1] if n >= 1 else 0) for n in range(N - 1)]      # index n: coefficient of q^(n-1)
    c1 = F[2] - 55
    F = [F[n] - c1 * (f[n - 1] if n >= 1 else 0) for n in range(N - 1)]
    assert F[0] == 1 and F[1] == 0 and F[2] == 55
    return f, E, F, c0, c1


def eichler(coeffs, shift, y):
    """sum a_n n^-3 q^n at tau = i y; coeffs[j] is the coefficient of q^(j - shift)"""
    q = mp.exp(-2 * pi * y)
    total = mp.mpf(0)
    for j, a in enumerate(coeffs):
        n = j - shift
        if n == 0 or a == 0:
            continue
        total += mp.mpf(a.numerator if isinstance(a, Fraction) else a) / (a.denominator if isinstance(a, Fraction) else 1) \
            / mp.mpf(n) ** 3 * q ** n
    return total


def two_numbers(coeffs, shift):
    """L(g, 3) and L(g, 2) from G(tau) - 6 tau^2 G(-1/(6 tau)) at tau = i y: L3 (1 + 6 y^2) - 2 pi L2 y"""
    def P(y):
        return eichler(coeffs, shift, y) + 6 * y * y * eichler(coeffs, shift, 1 / (6 * y))
    y1, y2 = mp.mpf("0.36"), mp.mpf("0.46")
    M = mp.matrix([[1 + 6 * y1 ** 2, -2 * pi * y1], [1 + 6 * y2 ** 2, -2 * pi * y2]])
    L3, L2 = mp.lu_solve(M, mp.matrix([P(y1), P(y2)]))
    worst = max(abs(P(y) - (L3 * (1 + 6 * y * y) - 2 * pi * L2 * y)) for y in (mp.mpf("0.33"), mp.mpf("0.41"), mp.mpf("0.5")))
    return L3, L2, worst


def by_series(coeffs, shift):
    """the same two values from one series at the fixed point of the symmetry"""
    L2 = L3 = mp.mpf(0)
    for j, a in enumerate(coeffs):
        n = j - shift
        if n == 0 or a == 0:
            continue
        a = mp.mpf(a.numerator) / a.denominator if isinstance(a, Fraction) else mp.mpf(a)
        x = 2 * pi * n / mp.sqrt(6)
        L2 += 2 * a / mp.mpf(n) ** 2 * (1 + x) * mp.exp(-x)
        L3 += a / mp.mpf(n) ** 3 * (1 + x + x * x) * mp.exp(-x)
    return L3, L2


def sI(nu, x):
    if x < 40 + 3 * mp.mp.dps:
        return mp.besseli(nu, x) * mp.exp(-x)
    s = term = mp.mpf(1)
    k = 0
    while abs(term) > mp.mpf(10) ** (-mp.mp.dps - 5):
        k += 1
        term *= -(4 * nu * nu - (2 * k - 1) ** 2) / (k * 8 * x)
        s += term
    return s / mp.sqrt(2 * pi * x)


sK = lambda nu, x: mp.besselk(nu, x) * mp.exp(x)
tail = lambda g: mp.quad(g, [0, 0.25, 1]) + mp.quad(lambda x: g(1 / x) / x ** 2, [0, 0.01, 0.1, 1])
fast = lambda g: mp.quad(g, [0, 0.05, 0.5, 2, 8, 30, mp.inf])


def laporta():
    """the two constants C and E of Laporta (2008), equations 71 and 73"""
    third = mp.mpf(1) / 3

    def Kc_near_one(y):                  # Kc(1 - y), from the series in y that carries the logarithm
        tot, coef, n, ly = mp.mpf(0), mp.mpf(1), 0, mp.log(y)
        while True:
            tot += coef * (ly + mp.digamma(third + n) + mp.digamma(2 * third + n) - 2 * mp.digamma(n + 1)) * y ** n
            if n > 5 and abs(coef * y ** n) * 200 < mp.mpf(10) ** (-mp.mp.dps - 5):
                return -tot / 3
            coef *= (third + n) * (2 * third + n) / mp.mpf(n + 1) ** 2
            n += 1

    Kc = lambda m: 2 * pi / mp.sqrt(27) * mp.hyp2f1(third, 2 * third, 1, m)
    Ec = lambda m: 2 * pi / mp.sqrt(27) * mp.hyp2f1(third, -third, 1, m)
    C = 2 * (mp.quad(lambda x: Kc_near_one(x * x) ** 2, [0, 0.001, 0.05, 0.3, 0.55])
             + mp.quad(lambda x: Kc(1 - x * x) ** 2, [0.55, 1]))           # x^2 = 1 - (argument)
    E = 2 * mp.quad(lambda x: Ec(1 - x * x) ** 2, [0, 0.001, 0.05, 0.3, 1])
    return C, E


def relation(name, nums, bound=10 ** 8):
    names, vals = zip(*nums)
    r = mp.pslq(list(vals), maxcoeff=bound, maxsteps=10 ** 6, tol=mp.mpf(10) ** (-mp.mp.dps + 14))
    if r is None:
        print(f"   {name}: no relation with whole numbers up to {bound}", flush=True)
        return None
    res = sum(a * v for a, v in zip(r, vals))
    print(f"   {name}: " + " ".join(f"{a:+d}·[{n}]" for a, n in zip(r, names) if a)
          + f" = 0   (residue {mp.nstr(res, 3)})", flush=True)
    return dict(zip(names, r))


if __name__ == "__main__":
    f, E, F, c0, c1 = series()
    print("1. The card and its partner")
    print(f"   f = q {' '.join(f'{a:+d}q^{n}' for n, a in enumerate(f[:9]) if n > 1)} ...")
    print(f"   F = E^2/f - ({c0}) E - ({c1}) f = 1/q {' '.join(('+' if a > 0 else '') + f'{a}q^{n - 1}' for n, a in enumerate(F[:8]) if n > 1)} ...")
    print(f"   the first 200 coefficients of F are whole numbers: {all(a.denominator == 1 for a in F[:200])}")

    print("2. The values of each series at s = 3 and s = 2")
    f3, f2, wf = two_numbers(f, 0)
    F3, F2, wF = two_numbers(F, 1)
    f1 = 3 * f3 / pi ** 2
    print(f"   L(f, 2) = {mp.nstr(f2, 40)}")
    print(f"   L(f, 3) = {mp.nstr(f3, 40)},  L(f, 1) = 3 L(f, 3)/pi^2 = {mp.nstr(f1, 30)}")
    print(f"   L(F, 2) = {mp.nstr(F2, 40)}")
    print(f"   L(F, 3) = {mp.nstr(F3, 40)}")
    print(f"   polynomial form at 3 further points: to {mp.nstr(wf, 3)} for f and {mp.nstr(wF, 3)} for F")
    sf3, sf2 = by_series(f, 0)
    sF3, sF2 = by_series(F, 1)
    print(f"   from the series at the fixed point: differences {mp.nstr(sf2 - f2, 3)}, {mp.nstr(sf3 - f3, 3)} for f "
          f"and {mp.nstr(sF2 - F2, 3)}, {mp.nstr(sF3 - F3, 3)} for F")

    print("3. The mesh")
    Z0 = tail(lambda t: sI(0, 2 * t) ** 4)
    Z1 = tail(lambda t: (sI(0, 2 * t) - sI(1, 2 * t)) ** 2 * sI(0, 2 * t) ** 2)
    P1 = fast(lambda t: mp.exp(-4 * t) * sI(0, 2 * t) ** 3 * sK(0, 2 * t))
    P1pp = fast(lambda t: t * t * mp.exp(-4 * t) * sI(0, 2 * t) ** 3 * sK(0, 2 * t))
    print(f"   Z0 - 3 L(f, 2)/pi^2 = {mp.nstr(Z0 - 3 * f2 / pi ** 2, 3)},   P1 - (5/4) L(f, 1) = {mp.nstr(P1 - 5 * f1 / 4, 3)}")
    old = P1 * (12 * Z1 - 3 + 4 / pi ** 2) - Z0 * (1536 * P1pp - 16 * P1 - 4) + 1 / pi ** 2
    print(f"   the product relation of the mesh: residue {mp.nstr(old, 3)}")

    print("4. The names")
    relation("Z1", [("Z1", Z1), ("1", mp.mpf(1)), ("1/pi^2", 1 / pi ** 2), ("L(f,2)/pi^2", f2 / pi ** 2),
                    ("L(F,2)/pi^2", F2 / pi ** 2)])
    relation("P1''", [("P1''", P1pp), ("1", mp.mpf(1)), ("1/pi^2", 1 / pi ** 2), ("L(f,1)", f1),
                      ("L(F,3)/pi^2", F3 / pi ** 2)])
    print(f"   Z1 - (1/4 - 1/(3 pi^2) - L(F, 2)/(12 pi^2)) = {mp.nstr(Z1 - (mp.mpf(1) / 4 - 1 / (3 * pi ** 2) - F2 / (12 * pi ** 2)), 3)}")

    print("5. The product relation of the card and its partner")
    relation("card and partner", [("L(f,1) L(F,2) - 3 L(f,2) L(F,3)/pi^2", f1 * F2 - 3 * f2 * F3 / pi ** 2),
                                  ("1", mp.mpf(1)), ("L(f,2)/pi^2", f2 / pi ** 2), ("L(f,1)", f1)])

    print("6. Controls: Z1 against the card alone, and against the partner of another normalisation")
    relation("Z1 without the partner", [("Z1", Z1), ("1", mp.mpf(1)), ("1/pi^2", 1 / pi ** 2), ("L(f,2)/pi^2", f2 / pi ** 2),
                                        ("L(f,1)", f1), ("L(f,1)/pi^2", f1 / pi ** 2)], bound=10 ** 6)
    relation("Z1 with L(F,3) in place of L(F,2)", [("Z1", Z1), ("1", mp.mpf(1)), ("1/pi^2", 1 / pi ** 2),
                                                   ("L(f,2)/pi^2", f2 / pi ** 2), ("L(F,3)/pi^2", F3 / pi ** 2)], bound=10 ** 6)

    print("7. The constants C and E of Laporta (2008)")
    C, E = laporta()
    r3 = mp.sqrt(3)
    print(f"   C = {mp.nstr(C, 40)}")
    print(f"   E = {mp.nstr(E, 40)}")
    print(f"   printed in the paper: C = 7.396099534768919553449114417961526519642, E = 2.376887326184666003152855958761330926023")
    print(f"   equation 80, Z0 pi^3 - (3 sqrt(3)/8) C = {mp.nstr(Z0 * pi ** 3 - 3 * r3 / 8 * C, 3)}")
    print(f"   equation 81, Z1 pi^3 + (sqrt(3)/20)(3C + 7E) - pi^3/4 + pi/3 = {mp.nstr(Z1 * pi ** 3 + r3 / 20 * (3 * C + 7 * E) - pi ** 3 / 4 + pi / 3, 3)}")
    print(f"   L(f, 2) - (sqrt(3)/(8 pi)) C = {mp.nstr(f2 - r3 / (8 * pi) * C, 3)}")
    print(f"   L(F, 2) - (3 sqrt(3)/(5 pi)) (3C + 7E) = {mp.nstr(F2 - 3 * r3 / (5 * pi) * (3 * C + 7 * E), 3)}")

