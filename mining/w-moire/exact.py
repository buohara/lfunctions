"""Exact rational q_l, V_n, N_n and the factors of V from the residues modulo many primes (sums.cpp). Run time under 1 minute for L = 60.
Usage: exact.py L nprimes; writes q.json. The last prime is left out of the reconstruction and used as the test."""
import subprocess, sys, json, os
sys.set_int_max_str_digits(0) if hasattr(sys, "set_int_max_str_digits") else None
from fractions import Fraction as F
from math import isqrt, gcd
S = os.environ.get('SUMS', '/tmp/claude-1000/s/432583169967/scratchpad/sums')
def run(L, k):
    out = []; cur = None
    for line in subprocess.run([S, str(L), str(k)], capture_output=True, text=True, check=True).stdout.splitlines():
        w = line.split()
        if w[0] == 'P': cur = {'P': int(w[1])}; out.append(cur)
        else: cur[w[0]] = [int(x) for x in w[1:]]
    return out
def rat(r, m):                                             # rational reconstruction
    b = isqrt(m // 2); a0, a1, s0, s1 = m, r % m, 0, 1
    while a1 > b: q = a0 // a1; a0, a1, s0, s1 = a1, a0 - q * a1, s1, s0 - q * s1
    return F(a1, s1) if s1 and gcd(a1, abs(s1)) == 1 and abs(s1) <= b else None
def series(d, L):                                          # q_l = -(2/3)(-1)^l [t^2l] N/V modulo P
    P, V, N = d['P'], d['V'], d['N']; q = []
    for n in range(L + 1): q.append((N[n] - sum(q[i] * V[n - i] for i in range(n))) % P)
    c = -2 * pow(3, -1, P)
    return [(c * (-1)**l * x) % P for l, x in enumerate(q)]
class CRT:
    def __init__(s, Ps):
        s.M = 1
        for p in Ps: s.M *= p
        s.e = [(s.M // p) * pow(s.M // p, -1, p) for p in Ps]
    def __call__(s, rs): return sum(a * b for a, b in zip(rs, s.e)) % s.M
def all_exact(L, k):
    D = run(L, k + 1)
    for d in D: d['q'] = series(d, L)
    C = CRT([d['P'] for d in D[:-1]]); t = D[-1]; res = {}; bad = 0
    for name in ('q', 'V', 'h', 'sp', 'sm'):
        res[name] = []
        for i in range(L + 1):
            x = rat(C([d[name][i] for d in D[:-1]]), C.M)
            ok = x is not None and x.denominator % t['P'] and (x.numerator * pow(x.denominator, -1, t['P']) - t[name][i]) % t['P'] == 0
            bad += not ok; res[name].append(x if ok else None)
    return res, bad
if __name__ == '__main__':
    L, k = int(sys.argv[1]), int(sys.argv[2]); r, bad = all_exact(L, k); print('entries that fail the test prime:', bad)
    json.dump({n: [str(x) for x in v] for n, v in r.items()}, open(f'q{L}.json', 'w'))
    import sympy
    known = [F(4), F(96, 7), F(40), F(28680, 247), F(2206080, 6517), F(1957475168, 1983163), F(39948260880, 13882141)]
    print('equal to Table 1 of arXiv:2208.01620, l = 2..8:', sum(a == b for a, b in zip(r['q'][2:9], known)), 'of 7')
    for l in range(1, min(L, 24) + 1):
        x = r['q'][l]; print(l, x if l < 13 else '...', '| den', dict(sympy.factorint(x.denominator)))
    print('V', [str(x) for x in r['V'][:7]]); print('h', [str(x) for x in r['h'][:9]]); print('s+', [str(x) for x in r['sp'][:13:2]]); print('s-', [str(x) for x in r['sm'][:13:2]])
