"""Aim 4, second test: f = p(X) + s q(X) Y with p, q products of cyclotomic polynomials (Phi_1, Phi_2, Phi_4, Phi_8,
Phi_3, Phi_6, total degree <= 4 each) and s = +-1, whose touching characters include order 8. The mean of log|E|
is m(f), fitted by PSLQ against d_8, d_4, d_3, log 2 at 30 digits. Run time: about 3 minutes.
"""
import itertools, json
import numpy as np
import mpmath as mp
import sympy as sp
mp.mp.dps = 34
x = sp.symbols('x')
PH = {n: sp.Poly(sp.cyclotomic_poly(n, x), x) for n in (1, 2, 3, 4, 6, 8)}
def products(maxdeg):
    out = []
    for ex in itertools.product(range(3), repeat=6):
        deg = sum(e * PH[n].degree() for e, n in zip(ex, PH))
        if 0 < deg <= maxdeg:
            P = sp.Poly(1, x)
            for e, n in zip(ex, PH):
                P = P * PH[n] ** e
            out.append((ex, [int(c) for c in P.all_coeffs()[::-1]]))
    return out
prods = products(4)
def order(z):
    a = np.angle(z) / (2 * np.pi)
    for n in range(1, 97):
        if abs(a * n - round(a * n)) < 1e-7:
            return n
d = lambda N, chi: mp.mpf(N) ** 1.5 * sum(chi(a) * mp.zeta(2, mp.mpf(a) / N) for a in range(1, N)) / N**2 / (4 * mp.pi)
D8 = d(8, lambda n: {1: 1, 3: 1, 5: -1, 7: -1}.get(n % 8, 0)); D4 = d(4, lambda n: {1: 1, 3: -1}.get(n % 4, 0))
D3 = d(3, lambda n: {1: 1, 2: -1}.get(n % 3, 0))
res, seen = [], set()
for (ep, pc), (eq, qc) in itertools.product(prods, prods):
    if ep == eq:
        continue
    for s in (1, -1):
        p = np.array(pc, float); q = s * np.array(qc, float)
        L = max(len(p), len(q)); p = np.pad(p, (0, L - len(p))); q = np.pad(q, (0, L - len(q)))
        g = np.convolve(p, p[::-1]) - np.convolve(q, q[::-1])
        nz = np.nonzero(np.abs(g) > 1e-12)[0]
        if len(nz) == 0:
            continue
        g = g[nz[0]:nz[-1] + 1]
        rts = [z for z in (np.roots(g[::-1]) if len(g) > 1 else []) if abs(abs(z) - 1) < 1e-6]
        ox = [order(z) for z in rts]
        oy = []
        for z in rts:
            qv = np.polyval(q[::-1], z)
            oy.append(order(-np.polyval(p[::-1], z) / qv) if abs(qv) > 1e-9 else 0)
        if None in ox or None in oy or 8 not in ox + oy:
            continue
        P = lambda t: abs(sum(c * mp.expj(k * t) for k, c in enumerate(pc)))
        Q = lambda t: abs(sum(c * mp.expj(k * t) for k, c in enumerate(qc)))
        br = [mp.pi * k / 24 for k in range(-24, 25)]
        m = mp.quad(lambda t: mp.log(max(P(t), Q(t))), br) / (2 * mp.pi)
        key = mp.nstr(m, 18)
        if key in seen:
            continue
        seen.add(key)
        rel = mp.pslq([m, D8, D4, D3, mp.log(2)], maxcoeff=10**4, maxsteps=10**6)
        res.append(dict(p=pc, q=[s * c for c in qc], orders=sorted(set(ox + oy)), m=mp.nstr(m, 30), relation=rel))
        print(pc, [s * c for c in qc], sorted(set(ox + oy)), mp.nstr(m, 20), rel)
n8 = sum(1 for r in res if r['relation'] and r['relation'][0] and r['relation'][1])
print(f'distinct values {len(res)}; fitted {sum(1 for r in res if r["relation"] and r["relation"][0])}; with d8 {n8}')
json.dump(res, open(__file__.replace('.py', '.json'), 'w'), indent=1, default=str)
