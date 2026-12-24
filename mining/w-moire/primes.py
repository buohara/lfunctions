"""Primes of the exact q_l: the two predictions of predict.py against q100.json (made by exact.py 100 420). Run time 5 s."""
import json, sys
sys.set_int_max_str_digits(0)
from fractions import Fraction as F
from predict import ball
L = int(sys.argv[1]) if len(sys.argv) > 1 else 100
q = [F(x) for x in json.load(open(f'q{L}.json'))['q']]
def v(x, p):
    if x == 0: return 99
    n = 0; a, b = x.numerator, x.denominator
    while a % p == 0: a //= p; n += 1
    while b % p == 0: b //= p; n -= 1
    return n
isp = lambda n: n > 1 and all(n % r for r in range(2, int(n**.5) + 1))
d = ball(L); first = {}
for (a, b), n in d.items():
    N = a*a - a*b + b*b
    if N > 1 and (N not in first or n < first[N]): first[N] = n
sp = [p for p in range(5, 3 * L * L // 4 + 2) if p % 3 == 1 and isp(p) and p in first and first[p] <= L]
got = {p: next((l for l in range(2, L + 1) if v(q[l], p) < 0), None) for p in sp}
ok = sum(got[p] == first[p] and v(q[got[p]], p) == -1 for p in sp); print('split primes that enter at the predicted level, to the first power:', ok, 'of', len(sp), [(p, first[p], got[p]) for p in sp if got[p] != first[p]][:10])
P = [p for p in range(2, 3 * L) if isp(p) and p % 3 == 2]; good = tot = 0
for p in P:
    w = [l for l in range((p + 1) // 2 + 1, min((4 * p + 1) // 3 - 1, L) + 1) if l > 1]
    good += sum(v(q[l], p) > 0 for l in w); tot += len(w)
print('inert p divides q_l in the window:', good, 'of', tot)
for p in (2, 3, 5, 11, 17, 23, 29): print(p, 'valuations from l = 2:', [v(q[l], p) for l in range(2, min(L, 60) + 1)])
for p in (2, 5, 11, 17, 23, 29, 41, 47): print('inert', p, 'first in a denominator at', next((l for l in range(2, L + 1) if v(q[l], p) < 0), None), 'window end', (4*p+1)//3, 'dist 2p', first.get(4*p*p), 'dist p^2', first.get(p**4))
import math
from math import log
for l in (20, 40, 60, 80, 100):
    if l <= L: print(l, 'log(denominator)/l^2 =', round(log(q[l].denominator) / l**2, 4), ' digits', len(str(q[l].denominator)))
