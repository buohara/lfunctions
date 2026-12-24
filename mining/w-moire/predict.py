"""Prediction written before any q_l past l = 8 was computed: the level l at which each prime can first enter q_l. Run time 1 s.

Sites of the honeycomb of momenta: a + b w (w = exp(2 pi i/3)) with a + b = 0 (layer 1) or 1 (layer 2) mod 3. From layer 1
the steps are -w^j, from layer 2 they are +w^j (the singular site 0 is on layer 1).
  split p  : first level = graph distance of an element of norm p
  inert p  : p | q_l for (p + 1)/2 < l < d(p), with d(p) the graph distance of an element p * (unit)"""
from collections import defaultdict
S = [(1, 0), (0, 1), (-1, -1)]
def ball(L):
    d = {(0, 0): 0}; f = [(0, 0)]
    for n in range(1, L + 1):
        sg = -1 if n % 2 else 1; g = []
        for a, b in f:
            for x, y in S:
                c = (a + sg * x, b + sg * y)
                if c not in d: d[c] = n; g.append(c)
        f = g
    return d
if __name__ == '__main__':
    d = ball(40); first = {}
    for (a, b), n in d.items():
        N = a * a - a * b + b * b
        if N > 1 and (N not in first or n < first[N]): first[N] = n
    isp = lambda n: n > 1 and all(n % q for q in range(2, int(n**.5) + 1))
    lev = defaultdict(list)
    for N, n in first.items():
        if isp(N) and N != 3 and N < 1200: lev[n].append(N)
    for n in sorted(lev):
        if n <= 21: print('level', n, 'split primes that can enter first:', sorted(lev[n]))
    for p in (2, 5, 11, 17, 23, 29): print('inert', p, 'window', (p + 1) // 2 + 1, '..', first[p * p] - 1, ' (4p+1)/3 =', (4 * p + 1) / 3)
