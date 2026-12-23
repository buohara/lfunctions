"""Whether Frobenius at 3, repeated, gives a logarithm: the ladder 3, 9, 27 on one generator and on all of them.

The lead under test: Frobenius multiplies the number of a generator by p, so its norm by p^2, and the running of
the coupling is a logarithm whose coefficient for SU(3) is the whole number 11. Candidates named before the count:

 1. On one generator, along Frobenius at 3^k: the count of the vacuum, the number of terms, the norm of the
    lightest term above the vacuum, the norm of the top term, and the sum of count x dimension x D^2.
    A logarithm would be a quantity that grows by a fixed amount at each step.
 2. On all generators: the sum of 1/norm over the generators of norm up to 9^k, whole and by kind (residue of
    a - b modulo 3), and its growth at each step, against 2 log 3 x L(1, chi_-3).
 3. The coefficient L(1, chi_-3) = pi/(3 sqrt 3) as a product over the primes of the factor of Frobenius on
    omega: 1/(1 - 1/p) where Frobenius leaves omega, 1/(1 + 1/p) where it swaps omega and omega^2, 1 at 3.

Sign and limit: the generators of norm up to 9 are (1, 1), (1, 2) and (2, 1), and 1/3 + 1/7 + 1/7 = 0.6190.
"""
import json
import math
import os

import numpy as np
from sympy import primerange

from frobenius_on_generators import char, frob, norm, split, name

OUT = {}

# 1. one generator along 3, 9, 27
rows = []
for a, b in ((2, 1), (2, 2), (3, 1)):
    w = char(a, b)
    d = sum(w.values())
    for k in (1, 2, 3):
        n = 3**k
        f = split(frob(w, n))
        above = [t for t in f if t != (1, 1)]
        idx = sum(c * (x * y * (x + y) // 2) * (norm(x, y) - 3) for (x, y), c in f.items())
        rows.append(dict(generator=name((a, b)), frobenius=n, terms=len(f), count_of_vacuum=f.get((1, 1), 0),
                         lightest_norm=min(norm(*t) for t in above), top_norm=max(norm(*t) for t in above),
                         index_over_9k=idx / (9**k * d * (norm(a, b) - 3))))
OUT["one_generator"] = rows

# 2. all generators: the sum of 1/norm up to 9^k
K = 7
A = int(math.isqrt(9**K)) + 1
a = np.arange(1, A, dtype=np.int64)
N = a[:, None] ** 2 + a[:, None] * a[None, :] + a[None, :] ** 2
R = (a[:, None] - a[None, :]) % 3
inv = 1.0 / N
sums = []
for k in range(1, K + 1):
    m = N <= 9**k
    sums.append(dict(k=k, X=9**k, all=float(inv[m].sum()),
                     by_kind=[float(inv[m & (R == r)].sum()) for r in (0, 1, 2)]))
L1 = math.pi / (3 * math.sqrt(3))
steps = [dict(k=s["k"], step=round(s["all"] - t["all"], 5),
              step_by_kind=[round(x - y, 5) for x, y in zip(s["by_kind"], t["by_kind"])])
         for s, t in zip(sums[1:], sums[:-1])]
OUT["sum_of_inverse_norms"] = [dict(k=s["k"], X=s["X"], all=round(s["all"], 5)) for s in sums]
OUT["growth_per_step"] = steps
OUT["predicted_step"] = round(2 * math.log(3) * L1, 5)
OUT["hand_check_norm_up_to_9"] = [round(sums[0]["all"], 4), round(1 / 3 + 2 / 7, 4)]

# 3. the coefficient as a product over the primes of Frobenius's factor
prod = 1.0
for p in primerange(2, 10**6):
    if p % 3 == 1:
        prod *= 1 / (1 - 1 / p)
    elif p % 3 == 2:
        prod *= 1 / (1 + 1 / p)
OUT["coefficient"] = dict(product_over_primes_below_1e6=round(prod, 5), L1=round(L1, 5))

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "frobenius_ladder.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    if isinstance(v, list) and v and isinstance(v[0], dict):
        for r in v:
            print(k, r)
    else:
        print(k, v)
