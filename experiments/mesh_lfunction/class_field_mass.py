"""The side of the classes: Frobenius on the eigenvalues of a whole class of three rows, the L-function it builds,
and the mass of the class.

A class of arrays of three rows with whole entries and product of eigenvalues 1 has the characteristic equation
P = x^3 - a x^2 + b x - 1, with a the trace and b the trace of the inverse, both whole. The eigenvalues generate a
field extension. A stretch is an eigenvalue of size other than 1, and the mass of the class is the sum of
log |x| over the eigenvalues larger than 1, as in the vocabulary of this thread (x = e^m).

Frobenius at a prime p permutes the three eigenvalues: it leaves all three (3 roots modulo p), swaps two (1 root)
or turns all three (0 roots), with the characteristic equations (1 - T)^3, (1 - T)(1 - T^2), 1 - T^3. With the
factor 1 - T of zeta removed and T = p^-s, the product over the primes is the L-function of the class.

Questions:
 1. Which whole classes have mass 0, and what is the smallest mass above 0?
 2. Is the value at s = 1 of the L-function built from Frobenius the mass, and in what unit?
 3. Are the bad primes (the conductor) the primes at which eigenvalues coincide?

Sign and limit: the class of the identity, (3, 3), has P = (x - 1)^3 and mass 0. The class (4, 4) has
P = (x - 1)(x^2 - 3x + 1), the eigenvalue (3 + sqrt 5)/2 and mass 0.9624 = 2 log 1.618; by hand
L(1, chi_5) = 1 - 1/2 - 1/3 + 1/4 + 1/6 - ... = 0.4304 and sqrt 5 x 0.4304 = 0.9624.

Reference, used as a check: the value at s = 1 is Dirichlet's class number formula; that mass 0 means finite
order is Kronecker's theorem (1857); the smallest mass of an equation that is not its own mirror is Smyth's (1971).
"""
import json
import math

import numpy as np
from cypari import pari

pari.allocatemem(10 ** 9)
pari("default(realprecision, 38)")
BOX = 30
OUT = {"box": BOX}


def mass_of(a, b):
    """The sum of log |x| over the eigenvalues larger than 1, factor by factor so that equal roots stay exact."""
    fac = pari(f"factor(x^3 - ({a})*x^2 + ({b})*x - 1)")
    m = 0.0
    for i in range(len(fac[0])):
        g, e = fac[0][i], int(fac[1][i])
        co = [float(c) for c in pari.Vec(g)]
        m += e * sum(math.log(abs(x)) for x in np.roots(co) if abs(x) > 1 + 1e-10)
    return m, None


def poly(a, b):
    return pari(f"x^3 - ({a})*x^2 + ({b})*x - 1")


# 1. mass 0 and the smallest mass above 0
zero = []
kron = [0, 0]
massive = []
for a in range(-BOX, BOX + 1):
    for b in range(-BOX, BOX + 1):
        m, r = mass_of(a, b)
        cyc = bool(pari.poliscycloprod(poly(a, b)))
        kron[1] += 1
        kron[0] += (m < 1e-9) == cyc
        if cyc:
            zero.append((a, b))
        else:
            massive.append((m, a, b))
massive.sort()
OUT["classes"] = (2 * BOX + 1) ** 2
OUT["mass_zero_classes"] = zero
OUT["mass_zero_is_finite_order"] = kron
OUT["smallest_mass"] = massive[0]
OUT["lowest_masses"] = massive[:24]


# 2. the L-function from Frobenius and its value at s = 1
pari("""
fdata(P) = {
  my(fa = factor(P)[, 1], f = fa[1]);
  for(i = 2, #fa, if(poldegree(fa[i]) > poldegree(f), f = fa[i]));
  my(bnf = bnfinit(f, 1));
  my(L = lfun(lfundiv(lfuncreate(bnf), lfuncreate(1)), 1));
  [poldegree(f), bnf.disc, bnf.no, bnf.reg, bnf.sign[1], bnf.sign[2], bnf.tu[1], L]
}
""")


def field_data(a, b):
    """For the class (a, b): the factor of P that carries the stretch, its field, and the value at 1."""
    P = poly(a, b)
    v = pari(f"fdata({P})")
    deg, D, h, r1, r2, w = int(v[0]), int(v[1]), int(v[2]), int(v[4]), int(v[5]), int(v[6])
    R, L1 = float(v[3]), float(v[7])
    formula = 2 ** r1 * (2 * math.pi) ** r2 * h * R / (w * math.sqrt(abs(D)))
    return P, deg, D, h, R, r1, r2, formula, L1


SMALL = 6
rows = []
agree = [0, 0]
kwhole = [0, 0]
badsub = [0, 0]
badeq = [0, 0]
for a in range(-SMALL, SMALL + 1):
    for b in range(-SMALL, SMALL + 1):
        m, r = mass_of(a, b)
        if m < 1e-9:
            continue
        P, deg, D, h, R, r1, r2, formula, L1 = field_data(a, b)
        agree[1] += 1
        agree[0] += abs(L1 - formula) < 1e-9 * max(1, abs(formula))
        disc = int(pari.poldisc(P))
        if disc != 0:
            pd = {int(q) for q in pari.factor(abs(disc))[0]}
            pD = {int(q) for q in pari.factor(abs(D))[0]} if abs(D) > 1 else set()
            badsub[1] += 1
            badsub[0] += pD <= pd
            badeq[1] += 1
            badeq[0] += pD == pd
        k = None
        if r1 + r2 == 2:  # one independent mass
            k = m / R
            kwhole[1] += 1
            kwhole[0] += abs(k - round(k)) < 1e-7
            k = int(round(k))
        rows.append({"class": [a, b], "mass": m, "degree": deg, "D": D, "h": h, "regulator": R, "signature": [r1, r2],
                     "k": k, "L(1)": L1, "formula": formula})
OUT["value_at_1_against_formula"] = agree
OUT["mass_is_whole_multiple_of_regulator"] = kwhole
OUT["bad_primes_inside_coinciding_primes"] = badsub
OUT["bad_primes_equal_coinciding_primes"] = badeq
rows.sort(key=lambda t: t["mass"])
OUT["table"] = rows[:16]

# mass = k sqrt|D| L(1) / (2 pi h) with a turn, k sqrt D L(1) / (2 h) for two rows with two stretches
check = [0, 0]
for t in rows:
    if t["k"] is None:
        continue
    r1, r2 = t["signature"]
    unit = math.sqrt(abs(t["D"])) * t["L(1)"] / ((2 * math.pi) ** r2 * 2 ** (r1 - 1) * t["h"])
    check[1] += 1
    check[0] += abs(t["mass"] - t["k"] * unit) < 1e-7
OUT["mass_from_value_and_conductor"] = check

# 2b. from Frobenius alone: count the roots modulo p and multiply the factors, primes below 10^6
gp = """
frob(P, X) = {
  my(s = 1., d = poldisc(P), nf = nfinit(P));
  forprime(p = 2, X,
    my(T = 1./p, f);
    if(d % p,
      my(r = #polrootsmod(P, p));
      f = if(r == 3, (1 - T)^2, if(r == 1, 1 - T^2, 1 + T + T^2)),
      my(dec = idealprimedec(nf, p));
      f = prod(i = 1, #dec, 1 - T^dec[i].f) / (1 - T));
    s /= f);
  s
}
"""
pari(gp)
euler = []
for a, b in ((0, -1), (1, 0), (1, -1), (0, -2), (2, -1), (3, -1)):
    m, r = mass_of(a, b)
    P, deg, D, h, R, r1, r2, formula, L1 = field_data(a, b)
    if deg != 3:
        continue
    val = float(pari(f"frob({P}, 10^6)"))
    euler.append({"class": [a, b], "D": D, "product_over_primes_below_1e6": val, "formula": formula,
                  "relative_difference": abs(val - formula) / formula})
OUT["value_at_1_from_counted_frobenius"] = euler

# 2c. the class (0, -1): the entries (roots modulo p, less 1) against eta(z) eta(23 z)
N = 3000
ser = [0] * (N + 1)
ser[0] = 1
for step in (1, 23):
    for n in range(1, N // step + 1):
        for kk in range(N, step * n - 1, -1):
            ser[kk] -= ser[kk - step * n]
eta = [0] + ser[:N]
ok = tot = 0
for p in range(2, N):
    if all(p % d for d in range(2, int(p ** 0.5) + 1)) and p != 23:
        rts = sum((x * x * x - x - 1) % p == 0 for x in range(p))
        tot += 1
        ok += eta[p] == rts - 1
OUT["class_0_-1_against_eta_eta23"] = [ok, tot]

with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    if k in ("table", "lowest_masses"):
        print(k)
        for t in v:
            print("  ", t)
    else:
        print(k, v)
