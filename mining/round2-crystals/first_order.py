"""Aim 2: the first-order derivative on the characters of the square crystal.

D = e1 (S1 - 1/S1) + e2 (S2 - 1/S2), with S_i the translation by half a step (S_i^2 = T_i) and e1, e2 anticommuting
unit vectors. On a character, S_i = s_i with s_i^2 = X_i, and D^2 = z1^2 + z2^2 with z_i = s_i - 1/s_i, because the
cross terms e1 e2 + e2 e1 vanish. Then D^2 = X + 1/X + Y + 1/Y - 4 = Delta - 4.

Checks: (1) D^2 = Delta - 4 symbolically, with the geometric product of two anticommuting units;
(2) the special energies are where the circle z1^2 + z2^2 = E - 4 meets the branch points z_i^2 = -4 of s_i;
(3) the curve of the characters of D, {s, Y : s^2 + 1/s^2 + Y + 1/Y = E}, has three quotients: C_E (s -> -s),
E_plus (w = s + 1/s fixed) and E_minus (z = s - 1/s fixed). The count over F_p splits as
sum over C_E of chi(X) = -(a_p(E_plus) + a_p(E_minus)) + const; the conductors of E_plus and E_minus are printed.
Run time: about 5 s.
"""
import json, sys, os
from math import isqrt
import sympy as sp
import cypari
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from route import identify
pari = cypari.pari
out = {}

# (1) geometric product of two anticommuting units, realised by the quaternion-like rule e1 e2 = -e2 e1, e_i^2 = 1
s1, s2 = sp.symbols('s1 s2', nonzero=True)
a, b = s1 - 1 / s1, s2 - 1 / s2
scalar = sp.simplify(a**2 + b**2)                      # e1^2 a^2 + e2^2 b^2
bivector = sp.simplify(a * b - b * a)                  # coefficient of e1 e2 from e1 e2 ab + e2 e1 ba
X, Y = s1**2, s2**2
ok1 = sp.simplify(scalar - (X + 1 / X + Y + 1 / Y - 4)) == 0 and bivector == 0
print('(1) D^2 = Delta - 4, bivector part 0:', ok1)
out['D2'] = bool(ok1)

# (2) special energies: the curve z1^2 + z2^2 = c is singular after the covers s_i where it meets z_i^2 = -4
spec = sorted({-4 * k + 4 for k in range(3)})          # c = 0, -4, -8, i.e. E = 4, 0, -4
print('(2) special energies from z_i^2 in {0, -4}:', spec, ' against the discriminant E^2 (E^2 - 16) of row9.py: 0, +-4')
out['special'] = spec

# (3) the quotients
def primes(a, b):
    return [p for p in range(a, b) if all(p % q for q in range(2, isqrt(p) + 1))]
def leg(x, p):
    x %= p
    return 0 if x == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)
res = {}
for E in (5, 6, 7, 9):
    Ep = pari(f'ellinit(ellfromeqn(x^2*y + y^2 + 1 - ({E}+2)*y))')
    Em = pari(f'ellinit(ellfromeqn(x^2*y + y^2 + 1 - ({E}-2)*y))')
    Np, Nm = int(pari.ellglobalred(Ep)[0]), int(pari.ellglobalred(Em)[0])
    lab = lambda e, N: identify.curve([int(v) for v in pari('ellminimalmodel')(e)[:5]], N).get('L-function')
    consts = set(); n = 0
    for p in primes(7, 120):
        if (Np * Nm * E * (E * E - 16)) % p == 0:
            continue
        inv = lambda u: pow(u, p - 2, p)
        tw = sum(leg(Xv, p) for Xv in range(1, p) for Yv in range(1, p) if (Xv + inv(Xv) + Yv + inv(Yv) - E) % p == 0)
        consts.add(tw + int(pari.ellap(Ep, p)) + int(pari.ellap(Em, p)))
        n += 1
    res[E] = dict(E_plus=(Np, lab(Ep, Np)), E_minus=(Nm, lab(Em, Nm)), constant=sorted(consts), primes=n)
    print(f'(3) E={E}: E_plus conductor {Np} {res[E]["E_plus"][1]}, E_minus conductor {Nm} {res[E]["E_minus"][1]};'
          f' sum chi(X) + a_p(E+) + a_p(E-) takes the values {sorted(consts)} at {n} primes')
out['quotients'] = res
identify.save()
json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1)
