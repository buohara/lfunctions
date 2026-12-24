"""Row 14, the three cubic crystals, and the fields of their L-functions read from the characters.

Delta(chi) for nearest-atom hopping, with a = X + 1/X, b = Y + 1/Y, c = Z + 1/Z the characters of the three axes:
    simple cubic  a + b + c            edge t = 6
    body-centred  a b c                edge t = 8
    face-centred  a b + b c + c a      edge t = 12
The scalar part of a^i is e_i = C(i, i/2). The scalar parts c_n of Delta^n follow from the characters alone.
The Frobenius trace at p is S_p(t) = scalar part of (t - Delta)^(p-1) mod p = sum_n c_n t^(p-1-n) mod p, and it is
checked against the number N of solutions of Delta = t in (F_p^*)^3: N - S_p is the same small constant mod p.

Prints, for each crystal and energy: the primes where S_p = 0, against the primes inert in the predicted field.
Run time: about 60 s.
"""
import json
from math import comb, isqrt
import sympy as sp

PMAX = 400
def primes(a, b):
    return [p for p in range(a, b) if all(p % q for q in range(2, isqrt(p) + 1))]
P = primes(5, PMAX)
NMAX = PMAX
def e(m):
    return comb(m, m // 2) if m % 2 == 0 else 0

# scalar parts from the characters ------------------------------------------------------------------------------
E = [e(m) for m in range(NMAX + 1)]
sq = [sum(comb(m, j) * E[j] * E[m - j] for j in range(m + 1)) for m in range(NMAX + 1)]        # a + b
SC = [sum(comb(n, i) * E[i] * sq[n - i] for i in range(n + 1)) for n in range(NMAX + 1)]       # a + b + c
BCC = [E[n // 2] ** 3 * 0 + (comb(n, n // 2) ** 3 if n % 2 == 0 else 0) for n in range(NMAX + 1)]  # (abc)^n -> e_n^3

def fcc_exact(n):   # Delta^n = sum_k C(n,k) (ab)^(n-k) c^k (a+b)^k
    return sum(comb(n, k) * E[k] * sum(comb(k, j) * E[n - k + j] * E[n - j] for j in range(k + 1)) for k in range(n + 1))
small = [fcc_exact(n) for n in range(70)]
unk = [(i, d) for i in range(4) for d in range(4)]
M = sp.Matrix([[sp.Integer(n) ** d * small[n - i] for (i, d) in unk] for n in range(3, 70)])
ns = M.nullspace()
assert len(ns) == 1
co = ns[0]
Pi = lambda i, n: sum(co[unk.index((i, d))] * n ** d for d in range(4))
FCC = small[:]
for n in range(70, NMAX + 1):
    FCC.append(int(-sum(Pi(i, n) * FCC[n - i] for i in (1, 2, 3)) / Pi(0, n)))
assert all(FCC[n] == fcc_exact(n) for n in (75, 90, 101))
SEQ = dict(sc=SC, bcc=BCC, fcc=FCC)

def S(seq, t, p):
    s = sum(seq[n] % p * pow(t, p - 1 - n, p) for n in range(p)) % p
    return s

def nmap(p):
    n = [0] * p
    for X in range(1, p):
        n[(X + pow(X, p - 2, p)) % p] += 1
    return n

def count(kind, t, p):
    """solutions in (F_p^*)^3 of Delta = t, through the numbers n(u) of X with X + 1/X = u"""
    n = nmap(p); N = 0
    inv = [0] + [pow(x, p - 2, p) for x in range(1, p)]
    for a in range(p):
        for b in range(p):
            if kind == 'sc':
                c = (t - a - b) % p
            elif kind == 'bcc':
                if a * b % p == 0:
                    if t % p == 0: N += n[a] * n[b] * p if False else 0
                    continue
                c = t * inv[a * b % p] % p
            else:
                s = (a + b) % p
                if s == 0:
                    continue
                c = (t - a * b) * inv[s] % p
            N += n[a] * n[b] * n[c]
    return N

out = {'check_count': {}, 'fields': {}}
# 1. S_p is the count mod p -------------------------------------------------------------------------------------
for kind, t in (('sc', 7), ('sc', 6), ('bcc', 10), ('fcc', 16), ('fcc', 12)):
    diffs = sorted({(count(kind, t, p) - S(SEQ[kind], t, p)) % p if True else 0 for p in P[:12]} , key=int)
    consts = [((count(kind, t, p) - S(SEQ[kind], t, p)) % p, p) for p in P[:12]]
    out['check_count'][f'{kind} t={t}'] = consts
    print(kind, t, 'N - S_p mod p at p = 5..:', [c for c, p in consts])

# 2. the curve 40.a at bcc t = 10: S_p = +-a_p^2 mod p ----------------------------------------------------------
def ap_curve(a4, a6, p):
    return -sum((1 if pow((x**3 + a4*x + a6) % p, (p-1)//2, p) == 1 else (-1 if (x**3 + a4*x + a6) % p else 0)) for x in range(p))
ok = sum(S(BCC, 10, p) in ((ap_curve(-7, -6, p) ** 2) % p, (-ap_curve(-7, -6, p) ** 2) % p) for p in P)
print('bcc t = 10: S_p = +-a_p(40.a)^2 mod p:', ok, 'of', len(P))
out['bcc10_40a'] = f'{ok} of {len(P)}'

# 3. fields: the primes with S_p = 0 against the primes inert in the predicted field ---------------------------
def kron(d, p):
    return sp.jacobi_symbol(d % p, p)
cases = [  # (crystal, energy, predicted discriminant, status)
    ('sc', 6, -24, 'edge: found in round 1'), ('bcc', 8, -4, 'edge: found in round 1'), ('fcc', 12, -3, 'edge: found in round 1'),
    ('sc', 2, -8, 'PREDICTION: saddle, j(h) = 8000'), ('fcc', 0, -3, 'PREDICTION: saddle, j(h) = 0'),
    ('sc', 0, -3, 'record: 36.a'), ('bcc', 16, -3, 'record: 36.a'), ('bcc', 4, -3, 'record: 36.a'), ('bcc', 1, -7, 'record: 49.a'),
    ('bcc', 64, -7, 'PREDICTION: Weber, kk\' = 1/16'),
    ('sc', 7, None, 'control'), ('bcc', 10, None, 'control'), ('fcc', 16, None, 'control')]
for kind, t, D, status in cases:
    zero_inert = zero_split = n_inert = n_split = 0
    zp = []
    for p in P:
        if (t and t % p == 0) or (D and D % p == 0):
            continue
        z = S(SEQ[kind], t, p) == 0
        if z: zp.append(p)
        if D:
            if kron(D, p) == -1:
                n_inert += 1; zero_inert += z
            else:
                n_split += 1; zero_split += z
    rec = dict(status=status, D=D, zeros=zp[:12],
               inert=f'{zero_inert} of {n_inert}' if D else None, split=f'{zero_split} of {n_split}' if D else None)
    out['fields'][f'{kind} t={t}'] = rec
    print(f'{kind:3s} t={t:3d} D={D}: S_p = 0 at inert primes {rec["inert"]}, at split primes {rec["split"]}; zeros {zp[:10]}  [{status}]')
json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1, default=str)
