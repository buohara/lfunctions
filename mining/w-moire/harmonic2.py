"""Second harmonic family U_lam: exact q_l(lam) in Q[lam] by interpolation from integer lam, and a check by diagonalisation. Run time 1 min."""
import sys, numpy as np, sympy as sp
from fractions import Fraction as F
from tbg_gen import basic, exact, numeric
L = 7; lams = list(range(-8, 9)); Q = {}
for lam in lams:
    q, bad = exact(basic(lam), L, 40); assert bad == 0; Q[lam] = q
x = sp.symbols('lam'); polys = {}
for l in range(1, L + 1):
    P = sp.expand(sp.interpolate([(lam, sp.Rational(Q[lam][l].numerator, Q[lam][l].denominator)) for lam in lams], x))
    polys[l] = P; print('q_%d(lam) =' % l, P, '| degree', sp.degree(P, x), '| primes in denominators', sorted({p for c in sp.Poly(P, x).coeffs() for p in sp.factorint(sp.denom(c))}))
# check interpolation at a non-integer lam and against diagonalisation
for lam in (0.5, -0.5, 1.0):
    a2 = numeric([(a, b, c0 * (lam if abs(a) == 2 or abs(b) == 2 else 1), c1 * (lam if abs(a) == 2 or abs(b) == 2 else 1)) for (a, b, c0, c1) in basic(1)], R=16)
    print('lam', lam, 'numeric first alpha^2', np.round(a2[:3], 7))
    # series for the first magic value: ratio of exact q_l(lam)
    v = [float(polys[l].subs(x, sp.nsimplify(lam))) for l in range(1, L + 1)]
    print('   q_l(lam), l=1..7:', np.round(v, 5), ' ratio q7/q6 -> 1/alpha1^2 estimate alpha1^2 =', v[5] / v[6])
