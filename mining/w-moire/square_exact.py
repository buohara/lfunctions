"""Exact zero-mode series for the square moire of square.py (c = 1, c2 = v^2) over Q(i), in plain fractions; the sums
q_l = -c0 (-1)^l [x^l] N/V and the constant c0 fixed by l = 2 against diagonalisation. Run time 1 min for L = 9."""
import sys
from fractions import Fraction as F
L = int(sys.argv[1]) if len(sys.argv) > 1 else 9
def mul(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def add(a, b): return (a[0] + b[0], a[1] + b[1])
def inv(a): n = a[0] ** 2 + a[1] ** 2; return (a[0] / n, -a[1] / n)
Z, ONE = (F(0), F(0)), (F(1), F(0))
V4 = [(1, 0), (0, 1), (-1, 0), (0, -1)]
c = {v: ONE for v in V4}; c2 = {v: mul((F(v[0]), F(v[1])), (F(v[0]), F(v[1]))) for v in V4}
dist = {(0, 0): 0}; fr = [(0, 0)]
for n in range(1, 2 * L + 1):
    g = []
    for (a, b) in fr:
        for v in V4:
            st = v if n % 2 else (-v[0], -v[1]); s = (a + st[0], b + st[1])
            if s not in dist: dist[s] = n; g.append(s)
    fr = g
psi = {(0, 0): [ONE] + [Z] * (2 * L)}
order = sorted(dist, key=dist.get)
for s in order[1:]: psi[s] = [Z] * (2 * L + 1)
for m in range(1, 2 * L + 1):
    for s in order[1:]:
        d = dist[s]
        if d > m or (d + m) % 2 or d + m > 2 * L: continue
        odd = d % 2; r = Z
        for v in V4:
            st = v if odd else (-v[0], -v[1]); f = (s[0] - st[0], s[1] - st[1])
            if f in psi: r = add(r, mul(c[v] if odd else c2[v], psi[f][m - 1]))
        psi[s][m] = mul(r, inv((F(s[0]), F(s[1]))))
Vs = [Z] * (L + 1); Ns = [Z] * (L + 1)
for s, p in psi.items():
    nn = s[0] ** 2 + s[1] ** 2
    for m in range(0, 2 * L + 1, 2):
        r = Z
        for x in range(m + 1): r = add(r, mul(p[x], p[m - x]))
        Vs[m // 2] = add(Vs[m // 2], r); Ns[m // 2] = add(Ns[m // 2], (r[0] * nn, r[1] * nn))
G = []
for n in range(L + 1):
    t = Ns[n]
    for i in range(n): t = add(t, mul((-G[i][0], -G[i][1]), Vs[n - i]))
    G.append(t)
print('V:', [str(v[0]) + ('' if v[1] == 0 else '+i' + str(v[1])) for v in Vs[:6]])
print('[x^l] N/V:', [(str(g[0]), str(g[1])) for g in G])
c0 = F(16) / G[2][0]; print('c0 from l = 2 (16):', c0)
q = [c0 * (-1) ** l * g[0] for l, g in enumerate(G)]; print('q_l = (1/pi) sum alpha^-2l:', [str(x) for x in q])
print('imaginary parts all zero:', all(g[1] == 0 for g in G))
import sympy; print('denominator primes:', [sorted(sympy.factorint(x.denominator)) for x in q])
