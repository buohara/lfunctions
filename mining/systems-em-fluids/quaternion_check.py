"""Rock salt and flow past spheres: Frobenius on the vectors k of three dimensions. Run time: a few seconds.

A character of Z^3 is a vector k = a e1 + b e2 + c e3, and k^2 = a^2 + b^2 + c^2. Times I it is a bivector, a pure
quaternion. FINDINGS.md tested whether r3(m)/6, the number of k with k^2 = m, multiplies over coprime m, which is the
test for a commuting extension. For quaternions the natural step multiplies k by a prime, so m goes to m p^2.
Tested here, for m squarefree and p an odd prime not dividing m:
    r3(m p^2) = (p + 1 - chi(p)) r3(m),    chi(p) = (-m / p), Frobenius at p on sqrt(-m).
This is a classical theorem (Hecke operators on theta^3), not a new result.
"""
import json, os
import numpy as np
from sympy import primerange, factorint, jacobi_symbol
M = 40000
R = int(M**.5)
r1 = np.zeros(M+1, dtype=np.int64)
for a in range(-R, R+1): r1[a*a] += 1
def times_r1(f):
    g = np.zeros_like(f)
    for a in range(-R, R+1): g[a*a:] += f[:M+1-a*a]
    return g
r3 = times_r1(times_r1(r1))
P = list(primerange(3, 200))
ok1 = sum(r3[p*p] == 6*(p+1-jacobi_symbol(-1, p)) for p in P)
ok = tried = zero = 0
for m in range(1, 400):
    if any(e > 1 for e in factorint(m).values()): continue
    for p in P:
        if m % p == 0 or m*p*p > M: continue
        if r3[m] == 0: zero += 1
        tried += 1
        ok += r3[m*p*p] == (p+1-jacobi_symbol(-m, p))*r3[m]
res = dict(m_equal_1=[int(ok1), len(P)], squarefree_m=[int(ok), tried], cases_with_both_zero=zero,
           by_hand=dict(r3_1=int(r3[1]), r3_9=int(r3[9]), r3_25=int(r3[25])))
print(res)
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "quaternion_check.json"), "w"), indent=1)
