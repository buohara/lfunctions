"""The states of D as whole numbers that are not rational, with the vacuum at the prime that ramifies.

SU(3). The label (a, b) of a character, a, b >= 1, is the whole number a + b (1 + omega) of Q(omega), of norm
a^2 + ab + b^2 (`character_field.py`). The vacuum (1, 1) is v = 2 + omega, of norm 3, the prime over 3.

The rotors of 4D. The group is SU(2) x SU(2), a label is (m, n) with m, n >= 1 the two dimensions, and the number
is m + n i of Q(i), of norm m^2 + n^2. The vacuum (1, 1) is 1 + i, of norm 2, the prime over 2.

Checks, the same for both:
 1. Gauge. The whole numbers on the walls, where the character vanishes, are exactly the units times the
    rational whole numbers.
 2. Neutral states. The centre does not act on a label exactly when its number is the vacuum's number times a
    whole number beta, and then D^2 = norm(beta) - 1 for SU(3) and (norm(beta) - 1)/2 for the rotors. D^2 is
    computed on its own from the highest weight.
 3. The gap. The norms of beta in order, which are gauge, and the first state above the vacuum.
 4. The gas. The number of states of norm N is the number of ways to build N from the primes of the field
    (split: k + 1 ways for p^k; stays prime: 1 for k even, 0 for k odd; ramified: 1), less 1 where N is a square.

Sign and limit: the three (2, 1) is 3 + omega, norm 7, D^2 = 4/3; the eight (2, 2) is 2 v, D^2 = 4 - 1 = 3. The
vector of 4D (2, 2) is 2 (1 + i), D^2 = (4 - 1)/2 = 3/2; the bivector (3, 1) is (1 + i)(2 - i), D^2 = (5 - 1)/2 = 2.
"""
import json
import os
from fractions import Fraction

from sympy import factorint

OUT = {}
B = 90


# ---- Q(omega): a number is (x, y) = x + y omega, omega^2 = -1 - omega
def w_mul(p, q):
    (x, y), (u, v) = p, q
    return (x * u - y * v, x * v + y * u - y * v)


def w_norm(p):
    x, y = p
    return x * x - x * y + y * y


def w_conj(p):
    x, y = p
    return (x - y, -y)


W_UNITS = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)]
V3 = (2, 1)


def w_div(p, q):
    """p / q where it is a whole number, else None."""
    t, n = w_mul(p, w_conj(q)), w_norm(q)
    return (t[0] // n, t[1] // n) if t[0] % n == 0 and t[1] % n == 0 else None


def w_rational_times_unit(p):
    return any((lambda t: t is not None and t[1] == 0)(w_div(p, u)) for u in W_UNITS)


# ---- Q(i): a number is (x, y) = x + y i
def g_mul(p, q):
    (x, y), (u, v) = p, q
    return (x * u - y * v, x * v + y * u)


def g_norm(p):
    return p[0] ** 2 + p[1] ** 2


def g_div(p, q):
    t, n = g_mul(p, (q[0], -q[1])), g_norm(q)
    return (t[0] // n, t[1] // n) if t[0] % n == 0 and t[1] % n == 0 else None


V2 = (1, 1)
G_UNITS = [(1, 0), (-1, 0), (0, 1), (0, -1)]


def g_rational_times_unit(p):
    return any((lambda t: t is not None and t[1] == 0)(g_div(p, u)) for u in G_UNITS)


# 1. gauge: the walls are the units times the rational whole numbers
ok = tot = 0
for a in range(-30, 31):
    for b in range(-30, 31):
        if (a, b) == (0, 0):
            continue
        wall = a == 0 or b == 0 or a + b == 0
        ok += int(wall == w_rational_times_unit((a + b, b)))
        tot += 1
OUT["su3_walls_are_units_times_rationals"] = [ok, tot]
ok = tot = 0
for m in range(-30, 31):
    for n in range(-30, 31):
        if (m, n) == (0, 0):
            continue
        ok += int((m == 0 or n == 0) == g_rational_times_unit((m, n)))
        tot += 1
OUT["rotor_walls_are_units_times_rationals"] = [ok, tot]

# 2. neutral states and D^2
ok = tot = okc = totc = 0
su3_states = {}
for a in range(1, B + 1):
    for b in range(1, B + 1):
        num = (a + b, b)
        p, q = a - 1, b - 1
        casimir = Fraction(p * p + p * q + q * q, 3) + p + q
        beta = w_div(num, V3)
        okc += int((beta is not None) == ((a - b) % 3 == 0))
        totc += 1
        if beta is not None:
            ok += int(casimir == w_norm(beta) - 1)
            tot += 1
            su3_states.setdefault(w_norm(beta), []).append((a, b))
OUT["su3_neutral_exactly_where_divisible_by_vacuum"] = [okc, totc]
OUT["su3_D2_is_norm_beta_less_1"] = [ok, tot]

ok = tot = okc = totc = 0
rot_states = {}
for m in range(1, B + 1):
    for n in range(1, B + 1):
        casimir = Fraction(m * m - 1, 4) + Fraction(n * n - 1, 4)
        beta = g_div((m, n), V2)
        okc += int((beta is not None) == ((m - n) % 2 == 0))
        totc += 1
        if beta is not None:
            ok += int(casimir == Fraction(g_norm(beta) - 1, 2))
            tot += 1
            rot_states.setdefault(g_norm(beta), []).append((m, n))
OUT["rotor_neutral_exactly_where_divisible_by_vacuum"] = [okc, totc]
OUT["rotor_D2_is_half_of_norm_beta_less_1"] = [ok, tot]

# 3. the gap: norms of beta in order
w_norms = sorted({w_norm((x, y)) for x in range(-8, 9) for y in range(-8, 9)} - {0})[:8]
g_norms = sorted({g_norm((x, y)) for x in range(-8, 9) for y in range(-8, 9)} - {0})[:8]
OUT["su3_gap"] = dict(norms_of_beta=w_norms,
                      rows=[dict(norm=N, labels=su3_states.get(N, "gauge"), D2=N - 1) for N in w_norms])
OUT["rotor_gap"] = dict(norms_of_beta=g_norms,
                        rows=[dict(norm=N, labels=rot_states.get(N, "gauge"), D2=str(Fraction(N - 1, 2)))
                              for N in g_norms])


# 4. the gas of the primes
def ways(N, chi):
    w = 1
    for p, k in factorint(N).items():
        c = chi(p)
        w *= (k + 1) if c == 1 else 1 if c == 0 else (1 if k % 2 == 0 else 0)
    return w


chi3 = lambda p: (0, 1, -1)[p % 3]
chi4 = lambda p: (0, 1, 0, -1)[p % 4]
is_sq = lambda N: int(round(N**0.5)) ** 2 == N
NMAX = 3000
cnt3, cnt4 = {}, {}
R = int(NMAX**0.5) + 2
for a in range(1, R):
    for b in range(1, R):
        cnt3[a * a + a * b + b * b] = cnt3.get(a * a + a * b + b * b, 0) + 1
        cnt4[a * a + b * b] = cnt4.get(a * a + b * b, 0) + 1
OUT["su3_states_of_norm_N_from_the_primes"] = [
    sum(int(cnt3.get(N, 0) == ways(N, chi3) - is_sq(N)) for N in range(1, NMAX + 1)), NMAX]
OUT["rotor_states_of_norm_N_from_the_primes"] = [
    sum(int(cnt4.get(N, 0) == ways(N, chi4) - is_sq(N)) for N in range(1, NMAX + 1)), NMAX]

# the gluon as a pair
OUT["gluon"] = dict(bivector=dict(label=(3, 1), number="(1 + i)(2 - i)", beta=g_div((3, 1), V2), D2=2),
                    eight=dict(label=(2, 2), number="2 (2 + omega)", beta=w_div((4, 2), V3), D2=3))

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "vacuum_ramified_prime.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    print(k, v)
