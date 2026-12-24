"""Aim 4: two-band crystals whose bands touch at characters of order 8, and the mean of log|E| over the states.

Candidates: f = p(X) + q(X) Y with p, q of degree <= 3 and coefficients in {-1, 0, 1}, not polynomials in X^k, whose
touching characters (f = 0, |X| = |Y| = 1) all have X and Y of order 8. The mean of log|E| over the states is the
Mahler measure m(f) = (1/2pi) int log max(|p|, |q|) dtheta (Jensen in Y). Each value is fitted by PSLQ against
d_8, d_4, d_3 and log 2 at 30 digits. Run time: about 2 minutes.
"""
import itertools, json
from math import gcd
import numpy as np
import mpmath as mp
mp.mp.dps = 34

def order(z):
    a = np.angle(z) / (2 * np.pi)
    for n in range(1, 49):
        if abs(a * n - round(a * n)) < 1e-7:
            return n

cands = []
for pc in itertools.product((-1, 0, 1), repeat=4):
    for qc in itertools.product((-1, 0, 1), repeat=4):
        if not any(pc) or not any(qc):
            continue
        sup = [i for i, c in enumerate(pc) if c] + [i for i, c in enumerate(qc) if c]
        g0 = 0
        for i in sup:
            g0 = gcd(g0, i - min(sup))
        if g0 > 1:
            continue
        p, q = np.array(pc, float), np.array(qc, float)
        g = np.convolve(p, p[::-1]) - np.convolve(q, q[::-1])
        nz = np.nonzero(np.abs(g) > 0)[0]
        if len(nz) == 0:
            continue
        g = g[nz[0]:nz[-1] + 1]
        rts = [z for z in (np.roots(g[::-1]) if len(g) > 1 else []) if abs(abs(z) - 1) < 1e-7]
        if not rts:
            continue
        ox = [order(z) for z in rts]
        oy = [order(-np.polyval(p[::-1], z) / np.polyval(q[::-1], z)) if abs(np.polyval(q[::-1], z)) > 1e-9 else None for z in rts]
        if set(ox) == {8} and set(oy) == {8}:
            cands.append((pc, qc, [mp.mpf(np.angle(z)) for z in rts]))

d = lambda N, chi: mp.mpf(N) ** 1.5 * sum(chi(a) * mp.zeta(2, mp.mpf(a) / N) for a in range(1, N)) / N**2 / (4 * mp.pi)
c8 = lambda n: {1: 1, 3: 1, 5: -1, 7: -1}.get(n % 8, 0)
c4 = lambda n: {1: 1, 3: -1}.get(n % 4, 0)
c3 = lambda n: {1: 1, 2: -1}.get(n % 3, 0)
D8, D4, D3 = d(8, c8), d(4, c4), d(3, c3)
out = []
seen = set()
for pc, qc, angs in cands:
    P = lambda t: abs(sum(c * mp.expj(k * t) for k, c in enumerate(pc)))
    Q = lambda t: abs(sum(c * mp.expj(k * t) for k, c in enumerate(qc)))
    br = [mp.pi * k / 8 for k in range(-8, 9)]   # the touching angles are multiples of pi/4
    m = mp.quad(lambda t: mp.log(max(P(t), Q(t))), br) / (2 * mp.pi)
    key = mp.nstr(m, 20)
    if key in seen:
        continue
    seen.add(key)
    rel = mp.pslq([m, D8, D4, D3, mp.log(2)], maxcoeff=10**4, maxsteps=10**6)
    rec = dict(p=pc, q=qc, m=mp.nstr(m, 30), relation=rel)
    out.append(rec)
    print(pc, qc, mp.nstr(m, 20), 'relation [m, d8, d4, d3, log2]:', rel)
print('distinct values:', len(out), ' with d8:', sum(1 for r in out if r['relation'] and r['relation'][1]),
      ' fitted:', sum(1 for r in out if r['relation'] and r['relation'][0]))
json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1, default=str)
