"""Row 14, second part: which weight-3 newform carries the Frobenius traces S_p of row14.py, and its value.

For each crystal and energy, the eigenforms of weight 3 with the predicted quadratic character are listed by PARI,
and the one with a_p = eps(p) S_p mod p at every prime below 200 is named, with eps a character of conductor 1, 4 or 8.
Then the value W(t) = sum_n c_n t^(-n) = t <1/(t - Delta)> is compared with L(f, 1)/pi: (W pi / L(f,1))^2 is tested
for a small fraction. Run time: about 40 s.
"""
import json, sys, os
from math import comb, isqrt
import cypari, mpmath as mp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
pari = cypari.pari
pari.allocatemem(2 * 10**9)
pari.set_real_precision(38)
mp.mp.dps = 38

# scalar parts (the same definitions as row14.py, recomputed here to keep the script independent)
NM = 200
def e(m): return comb(m, m // 2) if m % 2 == 0 else 0
E = [e(m) for m in range(4 * NM + 1)]
sq = [sum(comb(m, j) * E[j] * E[m - j] for j in range(m + 1)) for m in range(NM + 1)]
SEQ = {'sc': [sum(comb(n, i) * E[i] * sq[n - i] for i in range(n + 1)) for n in range(NM + 1)],
       'bcc': [comb(n, n // 2) ** 3 if n % 2 == 0 else 0 for n in range(NM + 1)],
       'fcc': [sum(comb(n, k) * E[k] * sum(comb(k, j) * E[n - k + j] * E[n - j] for j in range(k + 1)) for k in range(n + 1)) for n in range(NM + 1)]}
P = [p for p in range(5, NM) if all(p % q for q in range(2, isqrt(p) + 1))]
def S(kind, t, p): return sum(SEQ[kind][n] % p * pow(t, p - 1 - n, p) for n in range(p)) % p
def kr(d, p): return int(pari.kronecker(d, p))
EPS = {'1': lambda p: 1, 'chi_-4': lambda p: kr(-4, p), 'chi_8': lambda p: kr(8, p), 'chi_-8': lambda p: kr(-8, p),
       'chi_-3': lambda p: kr(-3, p), 'chi_12': lambda p: kr(12, p)}
cases = [('sc', 6, [(24, -24)]), ('bcc', 8, [(16, -4)]), ('fcc', 12, [(12, -3)]),
         ('sc', 2, [(8, -8), (32, -8)]), ('bcc', 64, [(7, -7), (28, -7)]), ('bcc', 16, [(12, -3), (36, -3)]),
         ('fcc', 0, [(12, -3), (36, -3), (27, -3)]), ('sc', 0, [(12, -3), (36, -3)])]
out = {}
for kind, t, levels in cases:
    found = None
    for N, D in levels:
        forms = pari(f'mfeigenbasis(mfinit([{N},3,{D}],0))')
        for i, F in enumerate(forms):
            co = pari.mfcoefs(F, NM)
            try:
                a = [int(co[p]) for p in P]
            except Exception:
                continue
            for name, eps in EPS.items():
                good = [p for k, p in enumerate(P) if (t and t % p == 0) or N % p == 0 or (a[k] - eps(p) * S(kind, t, p)) % p == 0]
                if len(good) == len(P):
                    found = (N, D, i, name, F)
                    break
            if found: break
        if found: break
    rec = {'form': None}
    if found:
        N, D, i, name, F = found
        Lf = pari(f'my(m=mfinit([{N},3,{D}],0)); lfunmf(m, mfeigenbasis(m)[{i+1}])')
        L1 = mp.mpf(str(pari.lfun(Lf, 1)))
        rec = {'form': f'level {N}, character {D}, eigenform {i}', 'sign': name, 'primes': f'{len(P)} of {len(P)}',
               'L(1)': mp.nstr(L1, 25)}
        if abs(t) > {'sc': 6, 'bcc': 8, 'fcc': 12}[kind] or t == {'sc': 6, 'bcc': 8, 'fcc': 12}[kind]:
            # W(t) = sum c_n t^-n; at the edge use the integral form, which converges
            if kind == 'bcc':
                W = mp.hyp3f2(0.5, 0.5, 0.5, 1, 1, mp.mpf(64) / t**2)
            else:
                if kind == 'sc':
                    W = t * mp.quad(lambda x: mp.exp(-t * x) * mp.besseli(0, 2 * x)**3, [0, 1, 10, 100, mp.inf])
                else:
                    W = None
            if W is not None:
                r = (W * mp.pi / L1)**2
                rec['W'] = mp.nstr(W, 25); rec['(W pi/L(1))^2'] = mp.nstr(r, 20); rec['fraction'] = str(mp.identify(r))
    out[f'{kind} t={t}'] = rec
    print(kind, t, rec)
json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1)
