"""General chiral moire on Z[w] from a list of hops (step INTO layer 2, weight in Z[w]); into layer 1 the step is minus that, same weight.
numeric(hops, R): magic alpha by diagonalising X_k^{-1} B at a generic Bloch momentum k on the sites |s| <= R (floating point, independent of sums2).
exact(hops, L, k): exact q_l from sums2 (Chinese remainders, last prime as test). Run time: seconds."""
import numpy as np, subprocess, os, sys
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
from exact import rat, CRT, series
w = np.exp(2j * np.pi / 3)
def basic(lam=0, mu=0):
    h = [(-1, 0, 1, 0), (0, -1, 0, 1), (1, 1, -1, -1)]                            # -w^j with weight w^j: U(z)
    if lam: h += [(2, 0, lam, 0), (0, 2, 0, lam), (-2, -2, -lam, -lam)]          # 2 w^j with weight lam w^j: lam e^{-2E_j}
    return h
def numeric(hops, R=14, k=0.123 + 0.0771j, n=8):
    S = [(a, b) for a in range(-3 * R, 3 * R + 1) for b in range(-3 * R, 3 * R + 1) if (a + b) % 3 in (0, 2) and abs(a + b * w) <= R]
    idx = {s: i for i, s in enumerate(S)}; M = np.zeros((len(S), len(S)), complex)
    for (a, b), i in idx.items():
        lay2 = (a + b) % 3 == 2; z = a + b * w + k
        for (x, y, c0, c1) in hops:
            st = (x, y) if lay2 else (-x, -y); j = idx.get((a - st[0], b - st[1]))
            if j is not None: M[i, j] += (c0 + c1 * w) / z
    mu = np.linalg.eigvals(M); al2 = -1 / mu[np.argsort(-abs(mu))][:2 * n:2] ** 2
    return al2
def exact(hops, L, k=60):
    S = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sums2'); args = [S, str(L), str(k + 1), str(2**61), str(len(hops))] + [str(x) for h in hops for x in h]
    out = []; cur = None
    for line in subprocess.run(args, capture_output=True, text=True, check=True).stdout.splitlines():
        ww = line.split()
        if ww[0] == 'P': cur = {'P': int(ww[1])}; out.append(cur)
        else: cur[ww[0]] = [int(x) for x in ww[1:]]
    for d in out: d['q'] = series(d, L)
    C = CRT([d['P'] for d in out[:-1]]); t = out[-1]; q = []; bad = 0
    for i in range(L + 1):
        x = rat(C([d['q'][i] for d in out[:-1]]), C.M)
        ok = x is not None and x.denominator % t['P'] and (x.numerator * pow(x.denominator, -1, t['P']) - t['q'][i]) % t['P'] == 0
        bad += not ok; q.append(x if ok else None)
    return q, bad
if __name__ == '__main__':
    q, bad = exact(basic(), 12); print('lam = 0 exact:', [str(x) for x in q[:7]], 'fail', bad)
    a2 = numeric(basic()); print('lam = 0 numeric alpha^2 (complex):', np.round(a2[:4], 8), ' sqrt of first:', np.sqrt(a2[0]))
    s = np.sqrt(3) / np.pi * np.sum(a2 ** -2); print('numeric sqrt3/pi sum alpha^-4 over found values (partial):', s)
