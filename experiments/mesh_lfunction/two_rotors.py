"""Two rotors X, Y of SU(2) at one point of space: the step T on gauge classes, and how its first level falls with g.

T = M^(1/2) K M^(1/2).  K moves X and Y independently with the weight exp(b (s - 1)), b = 4/g^2, s the scalar part.
M is the same weight of the closed word X Y X^-1 Y^-1, whose scalar part is 1 - 2 V^2, V = sin t1 sin t2 sin f.
Basis of the gauge classes: the waves f_{nL}(t1) f_{mL}(t2) P_L(cos f) of the unit sphere in 4D.  K has the numbers
I_n(b) I_m(b) on them (exact); M is a function on the grid.

Prediction, fixed before the run: the neutral states (even under X -> -X and Y -> -Y) have -log(l1/l0) ~ g^(2/3);
with M off the same states have g^2; the states odd under X -> -X fall faster than g^2.

Run:  python3 two_rotors.py      (under a minute)
"""
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy.special import eval_legendre, ive

HERE = os.path.dirname(os.path.abspath(__file__))


def basis(N):
    """grid of N angles; F[L][k, n-1] orthonormal in n > L; P[f, L] orthonormal in L"""
    t = np.arange(1, N + 1) * np.pi / (N + 1)
    c, s = np.cos(t), np.sin(t)
    F = np.zeros((N, N, N))
    for L in range(N):
        # sqrt(weight) sin^L, normalised on the grid (the quadrature is exact for these degrees)
        p = np.exp((L + 1) * np.log(s))
        p /= np.linalg.norm(p)
        prev = np.zeros(N)
        F[L, :, L] = p
        bk = 0.0
        for k in range(1, N - L):
            b1 = 0.5 * np.sqrt(k * (k + 2 * L + 1) / ((k + L) * (k + L + 1)))
            nxt = (c * p - bk * prev) / b1
            prev, p, bk = p, nxt, b1
            F[L, :, L + k] = p
    x, w = np.polynomial.legendre.leggauss(N)
    P = np.array([eval_legendre(L, x) * np.sqrt((2 * L + 1) / 2) for L in range(N)]).T * np.sqrt(w)[:, None]
    return s, x, F, P


def levels(g, B, par, mag=True, k=4):
    """-log(l_i / l_0) with l_0 passed through as the raw top number; par = parity of (n - 1, m - 1)"""
    s, x, F, P = B
    N = len(s)
    b = 4 / g ** 2
    lam = ive(np.arange(1, N + 1), b) / ive(1, b)
    l1, l2 = lam * (np.arange(N) % 2 == par[0]), lam * (np.arange(N) % 2 == par[1])
    V2 = (s[:, None, None] * s[None, :, None]) ** 2 * (1 - x ** 2)
    r = np.exp(-b * V2) if mag else np.ones((N, N, N))       # square root of exp(-2 b V^2)
    K1, K2 = ((F * l) @ F.transpose(0, 2, 1) for l in (l1, l2))

    def ap(v):
        u = (v.reshape(N, N, N) * r) @ P                     # t1, t2, L
        u = np.matmul(np.matmul(K1, u.transpose(2, 0, 1)), K2)
        return ((u.transpose(1, 2, 0) @ P.T) * r).ravel()
    A = LinearOperator((N ** 3, N ** 3), matvec=ap, dtype=float)
    e = np.sort(eigsh(A, k=k, which='LA', tol=1e-11, v0=np.random.default_rng(1).random(N ** 3), return_eigenvectors=False))[::-1]
    return e


def limit(R, om=1.6, k=4):
    """gaps of H = p^2/2 + |x cross y|^2 / 2, the limit of -log T / g^(2/3), in R radial oscillator states and L < R"""
    n = np.arange(R)
    L1 = np.arange(R)
    up, h, r2 = [], [], []
    for L in L1:
        a = np.zeros((R, R))                                 # <n', L+1 | r | n, L>
        a[n, n] = np.sqrt((n + L + 1.5) / om)
        a[n[:-1], n[1:]] = -np.sqrt(n[1:] / om)
        up.append(a)
        q = np.diag((2 * n + L + 1.5) / om)
        o = -np.sqrt(n[1:] * (n[1:] + L + 0.5)) / om
        q[n[1:], n[:-1]] = q[n[:-1], n[1:]] = o
        r2.append(q)
        h.append(np.diag(om * (2 * n + L + 1.5)) - om ** 2 * q / 2)
    I = sp.identity(R)
    B = [[None] * R for _ in L1]
    D = [[None] * R for _ in L1]
    for L in L1:
        B[L][L] = sp.kron(h[L], I) + sp.kron(I, h[L]) + sp.kron(r2[L], r2[L]) / 2
        if L + 1 < R:
            c = (L + 1) / np.sqrt((2 * L + 1) * (2 * L + 3))
            D[L + 1][L] = c * sp.kron(up[L], up[L])
            D[L][L + 1] = D[L + 1][L].T
    X = sp.bmat(D, format='csr')                             # the scalar product x . y
    H = sp.bmat(B, format='csr') - X @ X / 2
    e = np.sort(eigsh(H.tocsc(), k=k, sigma=0, which='LM', return_eigenvectors=False))
    return e[0], e[1:] - e[0]


def main():
    Ns = (24, 36) if len(sys.argv) < 2 else tuple(int(a) for a in sys.argv[1:])
    out = {}
    for N in Ns:
        t0 = time.time()
        B = basis(N)
        orth = max(abs(B[2][L][:, L:].T @ B[2][L][:, L:] - np.eye(N - L)).max() for L in range(N))
        print(f"N = {N}: orthonormal to {orth:.1e}")
        rows = []
        for g in (1.4, 1.0, 0.7, 0.5, 0.35, 0.25, 0.18):
            b = 4 / g ** 2
            v = levels(g, B, (0, 0))
            o = levels(g, B, (1, 0), k=1)
            f = levels(g, B, (0, 0), mag=False, k=2)
            ex = -np.log(ive(3, b) / ive(1, b))
            row = dict(g=g, neutral=list(-np.log(v[1:] / v[0])), odd=-np.log(o[0] / v[0]), off=-np.log(f[1] / f[0]), off_exact=ex,
                       photon=-np.log(ive(1, 1 / g ** 2) / ive(0, 1 / g ** 2)))
            rows.append(row)
            print(f"  g {g:5.2f}  neutral {row['neutral'][0]:.6f} {row['neutral'][1]:.6f} {row['neutral'][2]:.6f}  odd {row['odd']:.3e}"
                  f"  penalty off {row['off']:.6f} (exact {ex:.6f})  photon {row['photon']:.6f}", flush=True)
        print("  local power of g: neutral / odd / off / photon")
        for a, c in zip(rows, rows[1:]):
            d = np.log(a['g'] / c['g'])
            print(f"   {a['g']:.2f}->{c['g']:.2f}", *(f"{np.log(p / q) / d:8.3f}" for p, q in (
                (a['neutral'][0], c['neutral'][0]), (a['odd'], c['odd']), (a['off'], c['off']), (a['photon'], c['photon']))))
        out[N] = rows
        print(f"  {time.time() - t0:.0f} s", flush=True)
    B = basis(64)
    print("small g, N = 64: neutral level, over g^(2/3)")
    out['small'] = []
    for g in (0.125, 0.09, 0.0625):
        v = levels(g, B, (0, 0), k=3)
        t = -np.log(v[1:] / v[0])
        out['small'].append(dict(g=g, neutral=list(t)))
        print(f"  g {g:.4f}  {t[0]:.6f} {t[1]:.6f}   {t[0] / g ** (2 / 3):.5f}")
    print("the limit H = p^2/2 + |x cross y|^2/2: ground level and gaps")
    out['limit'] = {}
    for R in (10, 14, 18):
        e0, d = limit(R)
        out['limit'][R] = [e0, *d]
        print(f"  {R} states a side: {e0:.6f}  {d}", flush=True)
    json.dump(out, open(os.path.join(HERE, 'two_rotors.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
