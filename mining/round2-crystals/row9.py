"""Row 9, the square crystal at a general energy E: Frobenius on the solutions of X + 1/X + Y + 1/Y = E.

Prints: the j-invariant of the curve of characters; at E = 5, 3, 7 the numbers a_p from three routes (the count of
solutions in F_p, the scalar part of (E - Delta)^(p-1) mod p, PARI's ellap) and the LMFDB-style conductor; the
energies where the curve has complex multiplication; at E = 4 sqrt 2 and 2 sqrt 2 the a_p at the primes where
sqrt 2 lies in F_p, against the prediction from Q(i); the response at E = 4 sqrt 2 against Gamma(1/4).
Run time: about 5 s.
"""
import json
from math import comb, isqrt
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
from route import identify
import cypari
import mpmath as mp
pari = cypari.pari
out = {}

def primes(a, b):
    return [p for p in range(a, b) if all(p % q for q in range(2, isqrt(p) + 1))]

def count(E, p):
    """solutions (X, Y) in (F_p^*)^2 of X + 1/X + Y + 1/Y = E: Frobenius-fixed solutions."""
    n = [0] * p                       # n[u] = #{X : X + 1/X = u}
    for X in range(1, p):
        n[(X + pow(X, p - 2, p)) % p] += 1
    return sum(n[u] * n[(E - u) % p] for u in range(p))

def scalar_trace(E, p):
    """scalar part of (E - Delta)^(p-1) mod p, Delta = X+1/X+Y+1/Y; scalar part of Delta^(2m) = C(2m,m)^2."""
    s = sum(comb(p - 1, 2 * m) * pow(E, p - 1 - 2 * m, p) * comb(2 * m, m) ** 2 for m in range((p - 1) // 2 + 1))
    s %= p
    return s - p if s > p // 2 else s

pari('Et(t)=ellinit(ellfromeqn(x^2*y+x*y^2+x+y-t*x*y))')
out['j'] = str(pari('ellinit(ellfromeqn(x^2*y+x*y^2+x+y-t*x*y)).j'))
print('j(E) =', out['j'])

res = {}
for E in (5, 3, 7, 6):
    e = pari(f'Et({E})')
    N = int(pari.ellglobalred(e)[0])
    rows, ok = [], 0
    for p in primes(5, 100):
        if p in (2,) or N % p == 0:
            continue
        ap = int(pari.ellap(e, p))
        c = count(E, p)
        st = scalar_trace(E, p)
        # the projective model adds points at infinity: a_p = p - 3 - count  (checked below)
        rows.append((p, ap, p - 3 - c, st))
        ok += (ap == p - 3 - c) and (st % p == ap % p)
    res[E] = dict(conductor=N, label=identify.curve([int(v) for v in pari('ellminimalmodel')(e)[:5]], N).get('L-function'),
                  checked=f'{ok} of {len(rows)}', first=rows[:4])
    print(f'E={E}: conductor {N}, curve {res[E]["label"]}; a_p = p - 3 - count = scalar part mod p: {ok} of {len(rows)}', rows[:3])
out['general'] = res

# complex multiplication: E^2 = 8 (j = 1728) and E^2 = 32 (j = 287496), both Q(i)
cm = {}
for E2 in (8, 32):
    tests, ok = [], 0
    for p in primes(5, 400):
        if p % 8 not in (1, 7):
            continue
        r = next(x for x in range(p) if x * x % p == 2)
        E = (isqrt(E2 // 2) * r) % p        # E = sqrt(E2) = sqrt(E2/2) * sqrt 2
        a = p - 3 - count(E, p)
        if p % 4 == 3:
            pred = (a == 0)
        else:
            pred = any(a * a == 4 * x * x for x in range(isqrt(p) + 1) if isqrt(p - x * x) ** 2 == p - x * x)
        ok += pred
        tests.append((p, a))
    cm[E2] = dict(checked=f'{ok} of {len(tests)}', first=tests[:6])
    print(f'E^2={E2}: a_p = 0 at p = 7 mod 8 and a_p = +-2a with p = a^2+b^2 at p = 1 mod 8: {ok} of {len(tests)}', tests[:6])
out['cm'] = cm

# response at E = 4 sqrt 2: <1/(E - Delta)> = (2/(pi E)) K(k), k = 4/E = 1/sqrt 2 (mpmath K uses m = k^2)
mp.mp.dps = 40
E = 4 * mp.sqrt(2)
R = 2 / (mp.pi * E) * mp.ellipk(mp.mpf(16) / E**2)
G = mp.gamma(0.25)**2 / (8 * mp.sqrt(2) * mp.pi**1.5)
direct = mp.quad(lambda a: mp.quad(lambda b: 1 / (E - 2*mp.cos(a) - 2*mp.cos(b)), [0, mp.pi]), [0, mp.pi]) / mp.pi**2
print('response at 4 sqrt 2:', mp.nstr(R, 25), ' Gamma(1/4)^2/(8 sqrt2 pi^1.5):', mp.nstr(G, 25), ' direct:', mp.nstr(direct, 25))
out['response_4sqrt2'] = dict(value=mp.nstr(R, 30), gamma_form=mp.nstr(G, 30), direct=mp.nstr(direct, 30))
identify.save()
json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1)
