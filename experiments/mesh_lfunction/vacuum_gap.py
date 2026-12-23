"""The gap of D^2 above the vacuum as the norm of the vacuum's number, for the photon, SU(2) and SU(3).

Compact form (turns): a solution with the label (a, b) has the Casimir number norm/3 - 1, norm = a^2 + ab + b^2
(`character_field.py`). The formula is a polynomial in the label and holds for every label. A solution on the
stretches is a wave in the mass, x^(i r), and its label is i times a real pair (alpha, beta). Then
D^2 = 1 + (alpha^2 + alpha beta + beta^2)/3: the vacuum's term changes sign with the rest and stays as + 1.

Checks:
 1. The vacuum's number is half the sum of the numbers of the field's own states of positive charge.
 2. D^2 on a wave on the stretches of SU(2): the wave e^((-1/2 + i r) m) has D^2 = 1/4 + r^2 for f'' + f'.
 3. The Casimir formula at labels i (alpha, beta), against the direct formula in the top exponents.
 4. SU(2) over Q, from the classes by mass (`classes_by_mass.py`): the remainder of the count of the classes
    after the vacuum's term, and the smallest of the ten values of D^2.
 5. The number of traces a bell of width 0.3 needs: SU(2) against SU(3).

Sign and limit: the photon has no states of its own with charge, its vacuum's number is 0 and D^2 = r^2 starts
at 0. For SU(2) the vacuum is d = 1 and (d^2 - 1)/4 at d = 2 i r is -(1/4 + r^2).
"""
import json
import math
import random
from fractions import Fraction

import numpy as np
from cypari import pari

pari.allocatemem(10 ** 9)
OUT = {}


def norm3(m1, m2, m3):
    return m1 * m1 + m2 * m2 + m3 * m3 - m1 * m2 - m2 * m3 - m1 * m3


# 1. the states of the eight with positive charge, as exponents of (x, y, z): x/y, y/z, x/z
pos = [(1, -1, 0), (0, 1, -1), (1, 0, -1)]
half = tuple(Fraction(sum(v[i] for v in pos), 2) for i in range(3))
OUT["half_sum_of_positive_states"] = [str(h) for h in half]
OUT["its_norm"] = str(norm3(*half))
OUT["norms_of_the_states"] = [norm3(*v) for v in pos]
OUT["vacuum_label_(1,1)_norm"] = 1 + 1 + 1
# SU(2): the one state x/y, exponents (1, -1); half is (1/2, -1/2); the label d = 1 is the difference
OUT["su2_half_sum"] = "1/2"

# 2. SU(2) wave on the stretches
ok = 0
for _ in range(200):
    r = random.uniform(0, 30)
    s = complex(-0.5, r)
    ok += abs(s * s + s + (0.25 + r * r)) < 1e-9
OUT["su2_wave_on_stretches"] = [ok, 200]

# 3. the Casimir number at imaginary labels
ok = 0
for _ in range(500):
    al, be = random.uniform(-20, 20), random.uniform(-20, 20)
    a, b = 1j * al, 1j * be
    p, q = a - 1, b - 1
    direct = (p * p + q * q + p * q + 3 * p + 3 * q) / 3
    ok += abs(-direct - (1 + (al * al + al * be + be * be) / 3)) < 1e-9
OUT["D2_is_1_plus_norm_over_3_on_stretches"] = [ok, 500]

# 4. SU(2) over Q: the remainder after the vacuum's term
T = 30000
pari(r"""wt(T) = vector(T, t, if(t < 3, 0.,
  my(v = coredisc(t^2 - 4, 1), D = v[1], f0 = v[2], c = quadclassunit(D), s = 0.);
  fordiv(f0, f, my(pr = factor(f)[,1]); s += f * prod(i = 1, #pr, 1 - kronecker(D, pr[i]) / pr[i]));
  4 * c[1] * c[4] * s))""")
A = np.array([float(w) for w in pari(f"wt({T})")])  # sum over the classes of trace t of 2 log(stretch not a power)
cum = np.cumsum(A)
rows = []
for Tc in (300, 1000, 3000, 10000, 30000):
    rem = cum[Tc - 1] - Tc ** 2
    rows.append([Tc, float(cum[Tc - 1]), float(rem), float(math.log(abs(rem)) / math.log(Tc))])
OUT["count_of_classes_and_remainder"] = rows
vals = json.load(open(__file__.replace("vacuum_gap.py", "classes_by_mass.json")))["values_of_D2"]
OUT["smallest_separate_value_su2"] = min(vals)
OUT["separate_values_above_one_quarter"] = [sum(v > 0.25 for v in vals), len(vals)]


# 5. traces needed by a bell of width sigma: the terms fall below e^-10
def reach(rate, sigma):
    # rate * l - sigma^2 l^2 / 2 = -10
    return (rate + math.sqrt(rate * rate + 20 * sigma * sigma)) / (sigma * sigma)


l2 = reach(0.5, 0.3)   # SU(2): l = 2 mass, classes e^l, weight e^(-l/2)
l3 = reach(2.0, 0.3)   # SU(3): l = mass, classes e^(4 l), weight e^(-2 l)
OUT["bell_0.3"] = {"su2_trace_up_to": math.exp(l2 / 2), "su3_log10_of_number_of_traces": (2 * l3 + math.log(2 * math.pi / math.sqrt(3))) / math.log(10)}

with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    print(k, v)
