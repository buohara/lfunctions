"""Rows 11 and 12 at a general energy, reduced to the curves of characters of rows 10 and 9.

Row 12 (flux 1/q): the central characters U, V satisfy P_q(E0) = U + 1/U + V + 1/V (round 1, 6 of 6 q), so the curve
at energy E0 is the row-9 curve C at energy P_q(E0). The response (1/q) sum over bands of 1/(E0 - E) is the derivative
of log(P_q(E) - Delta_c), i.e. (P_q'(E0)/q) R9(P_q(E0)); it is checked against direct diagonalisation of the q x q
Harper array, and R9 is read as r L(C x chi_-4, 1)/(2 pi) (row9.py).
Row 11 (kagome): the dispersive bands obey (E0 - 1)^2 = (1 + X + Y)(1 + 1/X + 1/Y), the hexagonal curve H_c at
c = (E0 - 1)^2. Its j-invariant and its energies with complex multiplication are printed, and a_p from the count of
solutions is checked against the curve. Run time: about 30 s.
"""
import json
from math import isqrt
import numpy as np
import cypari, mpmath as mp
pari = cypari.pari
pari.set_real_precision(30)
mp.mp.dps = 30
out = {}
Pq = {2: lambda E: E**2 - 4, 3: lambda E: E**3 - 6*E, 4: lambda E: E**4 - 8*E**2 + 4}
dPq = {2: lambda E: 2*E, 3: lambda E: 3*E**2 - 6, 4: lambda E: 4*E**3 - 16*E}

def harper_response(q, E0, M=400):
    tot = 0.0
    for kx in (np.arange(M) + 0.5) * 2 * np.pi / M / q:
        for ky in (np.arange(M // 4) + 0.5) * 2 * np.pi / (M // 4):
            H = np.zeros((q, q), complex)
            for j in range(q):
                H[j, j] = 2 * np.cos(ky + 2 * np.pi * j / q)
                H[j, (j + 1) % q] += np.exp(1j * kx); H[(j + 1) % q, j] += np.exp(-1j * kx)
            tot += np.sum(1 / (E0 - np.linalg.eigvalsh(H)))
    return tot / (M * (M // 4) * q)

def R9(x):
    return 2 / (mp.pi * x) * mp.ellipk(mp.mpf(16) / x**2)

r12 = {}
for q, E0 in ((2, 3), (2, 5), (3, 4), (4, 3)):
    x = Pq[q](E0)
    formula = dPq[q](E0) / q * R9(mp.mpf(x))
    direct = harper_response(q, E0, 240)
    e = pari(f'ellinit(ellfromeqn(x^2*y+x*y^2+x+y-({x})*x*y))')
    N = int(pari.ellglobalred(e)[0])
    L1 = mp.mpf(str(pari.lfun(pari(f'ellinit(elltwist(ellinit(ellfromeqn(x^2*y+x*y^2+x+y-({x})*x*y)),-4))'), 1)))
    ratio = mp.identify((formula * 2 * mp.pi / L1 * q / dPq[q](E0))**2) if abs(L1) > 1e-20 else "L(C x chi_-4, 1) = 0"
    r12[f'q={q} E={E0}'] = dict(P=x, conductor=N, formula=mp.nstr(formula, 20), direct=float(direct), r_squared=ratio)
    print(f'row 12 q={q} E0={E0}: curve C at {x}, conductor {N}; response {mp.nstr(formula, 15)} vs Harper {direct:.10f}; (R9 2pi/L(C x chi_-4,1))^2 = {ratio}')
out['row12'] = r12

# row 11
pari('Hc(c)=ellfromeqn((1+x+y)*(x*y+y+x)-c*x*y)')
jc = pari('ellinit(Hc(c)).j')
print('row 11: j of the hexagonal curve at c:', pari.factor(jc))
cm = {-3: 0, -4: 1728, -7: -3375, -8: 8000, -11: -32768, -12: 54000, -16: 287496, -19: -884736, -27: -12288000, -28: 16581375}
found = {}
num, den = pari.numerator(jc), pari.denominator(jc)
for D, j in cm.items():
    f = pari.factor(num - j * den)
    found[D] = [str(f[0][i]) for i in range(len(f[0])) if pari.poldegree(f[0][i]) == 1]
print('row 11: rational c with complex multiplication:', {D: v for D, v in found.items() if v})
out['row11_j'] = str(jc); out['row11_cm'] = found

def primes(a, b):
    return [p for p in range(a, b) if all(p % q for q in range(2, isqrt(p) + 1))]
chk = {}
for E0, c in ((3, 4), (5, 16), ('1 + sqrt 3', 3)):
    e = pari(f'ellinit(Hc({c}))'); N = int(pari.ellglobalred(e)[0])
    consts = set()
    for p in primes(5, 100):
        if N % p == 0:
            continue
        inv = lambda u: pow(u, p - 2, p)
        cnt = sum(1 for X in range(1, p) for Y in range(1, p) if ((1 + X + Y) * (1 + inv(X) + inv(Y)) - c) % p == 0)
        consts.add(p - cnt - int(pari.ellap(e, p)))
    cmtest = sum(1 for p in primes(5, 200) if p % 3 == 2 and int(pari.ellap(e, p)) == 0) if c == 3 else None
    chk[E0] = dict(c=c, conductor=N, p_minus_count_minus_ap=sorted(consts), ap0_at_p2mod3=cmtest)
    if c == 3: print('   c = 3: a_p = 0 at', cmtest, 'of', sum(1 for p in primes(5, 200) if p % 3 == 2), 'primes p = 2 mod 3')
    print(f'row 11 E0={E0}: c={c}, conductor {N}; p - count - a_p takes {sorted(consts)}')
out['row11_frobenius'] = chk
json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1, default=str)
