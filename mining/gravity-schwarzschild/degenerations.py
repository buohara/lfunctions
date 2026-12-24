"""The special orbits as degenerations of the orbit curve, and their characters (M = 1).

Orbit curve (from ga_derivation.py, D on the characters E, L of time translation and rotation):
    Y^2 = f(u) = 2u^3 - u^2 + 2u/L^2 + (E^2 - 1)/L^2          (massive),     2u^3 - u^2 + 1/b^2    (light).
1. The locus in the plane of characters (E^2, L^2) where f has a repeated root, and its cusp (the triple root).
2. A circular orbit at radius r is a double root u_c = 1/r; the third root is u3 = 1/2 - 2/r. The node has tangent
   slopes dY/du = +-sqrt(2(u_c - u3)) = +-sqrt(6/r - 1). Prediction P5: the node carries Q(sqrt(r(6 - r))), and the
   nonsingular points over F_p number p - chi(p), chi the Kronecker character of that field; the cusp r = 6 gives p.
   Tested by direct count at the primes 5 <= p < 200 not dividing r, for r = 3 (light), 4, 5, 6, 7, 8, 9, 10, 12, 24, 50.
3. Kerr, equatorial, a = spin/M rational: prograde photon orbit x = sqrt(r) solves x^3 - 3x + 2a = 0, ISCO solves
   x^4 - 6x^2 + 8ax - 3a^2 = 0 (both checked at a = 0 and a = 1 here). Galois groups by PARI's polgalois, and the share
   of primes below 20000 at which the polynomial splits completely, against 1/|G| (Chebotarev).
Writes degenerations.json.  Run time about 10 s.
"""
import json, os
import sympy as sp
import cypari
from fractions import Fraction as F
pari = cypari.pari
out = {}

# ---- 1. the degeneration locus in the characters
u, E2, L2 = sp.symbols('u E2 L2', positive=True)
f = 2*u**3 - u**2 + 2*u/L2 + (E2 - 1)/L2
disc = sp.factor(sp.discriminant(sp.numer(sp.together(f*L2)), u))
print("discriminant of f in u (times powers of L2):", disc)
trip = sp.solve([f, sp.diff(f, u), sp.diff(f, u, 2)], [u, E2, L2], dict=True)
print("triple root (ISCO):", trip)
marg = sp.solve([f.subs(E2, 1), sp.diff(f, u).subs(E2, 1)], [u, L2], dict=True)
print("double root at E = 1 (marginally bound):", marg)
b2 = sp.symbols('b2', positive=True)
fl = 2*u**3 - u**2 + 1/b2
print("light: double root at", sp.solve([fl, sp.diff(fl, u)], [u, b2], dict=True))
out['isco'] = str(trip); out['marginal'] = str(marg)

# ---- 2. Frobenius on the nodes
def count_ns(r, p, light=False):
    """nonsingular affine points + 1 of Y^2 = 2 (u - uc)^2 (u - u3) over F_p"""
    uc = F(1, r); u3 = F(1, 2) - 2*uc
    inv = lambda q: q.numerator*pow(q.denominator, -1, p) % p
    a, c = inv(uc), inv(u3)
    sq = {}
    for y in range(p):
        sq[y*y % p] = sq.get(y*y % p, 0) + 1
    n = 1
    for x in range(p):
        if x == a:
            continue           # the node (Y = 0 there) is the one singular point; a = c only at the cusp
        n += sq.get(2*(x - a)**2*(x - c) % p, 0)
    return n

primes = [int(q) for q in pari.primes(46)][2:]
nodes = {}
for r in [3, 4, 5, 6, 7, 8, 9, 10, 12, 24, 50]:
    D = r*(6 - r)
    core = sp.sqrt(sp.Integer(D)) if D != 0 else 0
    disc_field = int(pari.coredisc(D)) if D != 0 else 0
    ok = tot = 0
    for p in primes:
        if r % p == 0 or (D and D % p == 0):
            continue
        chi = int(pari.kronecker(disc_field, p)) if D else 0
        n = count_ns(r, p)
        if r == 6:
            n += 0
        tot += 1; ok += (n == p - chi)
    kind = "cusp" if D == 0 else ("split node (unstable)" if D > 0 else "acnode (stable)")
    name = {1: "Q", -4: "Q(i)", -3: "Q(w) = Q(sqrt-3)"}.get(disc_field, f"Q(sqrt {disc_field})") if D else "none (additive)"
    print(f"r = {r:2}: slope^2 = 6/r - 1 = {F(6, r) - 1}, r(6-r) = {D}, {kind}, field {name}: count = p - chi(p) at {ok} of {tot} primes")
    nodes[r] = dict(slope2=str(F(6, r) - 1), field_disc=disc_field, kind=kind, passed=ok, tried=tot)
out['nodes'] = nodes

# ---- 3. Kerr
x, a = sp.symbols('x a')
ph = x**3 - 3*x + 2*a; isco = x**4 - 6*x**2 + 8*a*x - 3*a**2
print("checks: photon a=0", sp.factor(ph.subs(a, 0)), "| a=1", sp.factor(ph.subs(a, 1)),
      "| ISCO a=0", sp.factor(isco.subs(a, 0)), "| a=1", sp.factor(isco.subs(a, 1)))
plist = [int(q) for q in pari.primes(2262)][5:]      # primes up to 20000
kerr = []
for av in [F(1, 2), F(1, 3), F(1, 7), F(11, 14), F(2, 3), F(3, 4), F(1, 5), F(4, 5), F(13, 14), F(9, 10)]:
    for name, P in [("photon", ph), ("ISCO", isco)]:
        pol = sp.Poly(sp.expand(P.subs(a, sp.Rational(av.numerator, av.denominator))*av.denominator**2), x)
        coeffs = [int(c) for c in pol.all_coeffs()]
        polp = pari('Pol(%s)' % coeffs)
        fac = pari.factor(polp)
        irreducible = len(fac[0]) == 1 and int(fac[1][0]) == 1
        G = str(pari.polgalois(polp)) if irreducible else "reducible: " + str(fac[0])
        split = sum(1 for p in plist if (coeffs[0] % p) and len(pari.polrootsmod(polp, p)) == pol.degree())
        kerr.append(dict(a=str(av), orbit=name, poly=coeffs, galois=G, split_share=split/len(plist),
                         one_minus_a2_over_3=str((1 - av*av)/3)))
        print(f"a = {str(av):5} {name:6} {coeffs}: {G}; splits at {split/len(plist):.4f} of primes")
out['kerr'] = kerr
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'degenerations.json'), 'w'), indent=1)

# ---- 4. the sign of Frobenius on the four ISCO roots (found after section 3: disc = -6912 a^2 (1 - a^2)^2 = -3 x square)
# prediction: the permutation of the roots by Frobenius at p is even exactly when chi_-3(p) = +1, for every a;
# for the photon cubic (disc = 108 (1 - a^2)) the sign is the character of Q(sqrt(3(1 - a^2))).
print("discriminants:", sp.factor(sp.discriminant(isco, x)), "|", sp.factor(sp.discriminant(ph, x)))
sign_tests = {}
for av in [F(1, 2), F(1, 3), F(1, 7), F(2, 3), F(3, 4), F(1, 5), F(4, 5), F(13, 14), F(9, 10), F(5, 13), F(7, 9), F(1, 11)]:
    for name, P, field in [("ISCO", isco, -3), ("photon", ph, None)]:
        pol = sp.Poly(sp.expand(P.subs(a, sp.Rational(av.numerator, av.denominator))*av.denominator**2), x)
        coeffs = [int(c) for c in pol.all_coeffs()]
        polp = pari('Pol(%s)' % coeffs)
        dsc = int(pari.poldisc(polp))
        fd = field if field else int(pari.coredisc(3*(1 - av*av).numerator*(1 - av*av).denominator))
        ok = tot = 0
        for p in plist[:300]:
            if dsc % p == 0 or coeffs[0] % p == 0:
                continue
            nf = len(pari.factormod(polp, p)[0])
            parity = (-1)**(pol.degree() - nf)
            tot += 1; ok += (parity == int(pari.kronecker(fd, p)))
        sign_tests[f"{av} {name}"] = (fd, ok, tot)
        print(f"a = {str(av):5} {name:6}: sign of Frobenius = character of disc {fd}: {ok} of {tot} primes")
out['frobenius_sign'] = sign_tests
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'degenerations.json'), 'w'), indent=1)
