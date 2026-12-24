"""Row 22: D^2 on the gluon in a constant field, with no unit of length anywhere. Run time: about 5 s.

A constant field in one plane, along one commuting direction H of the group: [D_1, D_2] = alpha(H) B i on the part of
the gluon with the charge alpha. That commutator alone gives -(D_1^2 + D_2^2) = b (2k + 1), b = |alpha(H) B|, k = 0, 1, ...
(two operators with a constant commutator form a ladder). The change of D.F under a small change a of the field is
D.D a - D(D.a) + 2 [F, a] (field_square.py, 4 of 4), so the plane of the field turns a by 2 s b with s = 1, -1 on its
two parts; two parts remain, and they are the two that the photon row removes (k.a = 0 and a = c k).

The sum over the levels, sum over s, k of exp(-t (b (2k+1) - 2 s b)), is cosh(2x)/sinh(x), x = t b. Relative to the
same sum with no field, 1/x for the two states, its second-order term is 2 (4 - 1/3)/2 x^2.
"""
import json, os
from fractions import Fraction as Fr
import sympy as sp
import mpmath as mp
x, g = sp.symbols("x g")
O = {}
def second(spins, side):
    """coefficient of x^2/2 in x sum_s exp(2 side s x) / sinh(x) ; side = 1 for D^2 on a wave, 2 for the gluon"""
    w = sum(sp.exp(side * 2 * s * x / 2 * 1) if side == 1 else sp.exp(2 * s * x) for s in spins)
    return sp.nsimplify(2 * sp.series(x * w / sp.sinh(x), x, 0, 4).removeO().coeff(x, 2))
O["scalar, one state"] = str(second([0], 1))
O["electron, parts s = +-1/2 under F f (each part turns by b)"] = str(second([sp.Integer(1), -1], 1))
O["gluon, parts s = +-1 under 2[F, a]"] = str(second([1, -1], 2))
# levels from the commutator alone: a finite section of the ladder
import numpy as np
n = 60; a = np.diag(np.sqrt(np.arange(1, n)), 1); D1 = (a - a.T) / np.sqrt(2); D2 = 1j * (a + a.T) / np.sqrt(2)
ev = np.sort(np.linalg.eigvalsh(-(D1 @ D1 + D2 @ D2)))
O["[D1, D2] = i b, b = 1: first levels"] = [round(float(v), 9) for v in ev[:6]]
# sum over the characters: charges are differences of the weights of the three
import random
random.seed(3)
res = []
for N in range(2, 9):
    h = [Fr(random.randint(-9, 9)) for _ in range(N)]; m = sum(h) / N; h = [v - m for v in h]
    norm = 2 * sum(v * v for v in h)            # invariant square of H, 1/2 for a generator
    pos = sum((h[i] - h[j]) ** 2 for i in range(N) for j in range(i + 1, N))
    c = pos / norm                              # n/2
    res.append((N, str(c * Fr(22, 3)), c * Fr(22, 3) == Fr(11 * N, 3)))
O["SU(n): (22/3) x sum over positive charges alpha(H)^2 = 11 n/3"] = res
# the -1/3 as a value of the L-function of the levels: sum (2k+1)^-s = (1 - 2^-s) zeta(s)
O["sum of the levels 2k+1 at s = -1: (1-2) zeta(-1), and the x-term of 1/(2 sinh x) with sign changed"] = [str(-sp.zeta(-1)), str(-sp.series(1 / (2 * sp.sinh(x)), x, 0, 3).removeO().coeff(x, 1))]
O["lowest value of D^2 on the gluon, in units of b"] = 1 - 2
print(json.dumps(O, indent=1))
json.dump(O, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "gluon_square.json"), "w"), indent=1)
