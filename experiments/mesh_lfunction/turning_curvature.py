"""The lowest energy of a gluon wave of SU(2) in a static field whose curvature turns from place to place.

The operator on a wave w (3 directions x 3 colours) is  -D.D w_i - 2 F_ij x w_j  (x is the product of the colours).
In a constant commuting curvature B its lowest number is B - 2 B = -B.  Here the field is a random sum of the slowest
waves of a periodic box, |q| = 1, all directions and colours, so the curvature turns over a length 1/q.

By hand, for a weak field: the nine waves with k = 0 have the mean (2/3 - 16/9) <a^2> = -(10/9) <a^2>.

Run:  python3 turning_curvature.py      (under a minute)
"""
import json
import os
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh

HERE = os.path.dirname(os.path.abspath(__file__))
E = np.zeros((3, 3, 3))
for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    E[i, j, k], E[i, k, j] = 1, -1


def cross(a):                                                # the matrix of w -> a x w
    return -np.einsum('abc,...c->...ab', E, a)


def expm(c):                                                 # exp of w -> c x w
    t = np.linalg.norm(c, axis=-1)[..., None, None]
    K = cross(c)
    return np.eye(3) + np.sinc(t / np.pi) * K + 0.5 * np.sinc(t / 2 / np.pi) ** 2 * K @ K


def field(X, modes):
    """a[i, colour] and its slopes d_j a_i at the points X, from the slowest waves"""
    a, da = np.zeros(X.shape[:-1] + (3, 3)), np.zeros(X.shape[:-1] + (3, 3, 3))
    for ax, i, c1, c2 in modes:
        s, c = np.sin(X[..., ax]), np.cos(X[..., ax])
        a[..., i, :] += c[..., None] * c1 + s[..., None] * c2
        da[..., ax, i, :] += -s[..., None] * c1 + c[..., None] * c2
    return a, da


def job(arg):
    seed, amp, n = arg
    rng = np.random.default_rng(seed)
    modes = [(ax, i, rng.normal(size=3), rng.normal(size=3)) for ax in range(3) for i in range(3) if i != ax]
    h = 2 * np.pi / n
    X = np.stack(np.meshgrid(*[np.arange(n) * h] * 3, indexing='ij'), -1)
    a0, _ = field(X, modes)
    sc = amp / np.sqrt((a0 ** 2).sum((-1, -2)).mean())
    modes = [(p, i, sc * u, sc * v) for p, i, u, v in modes]
    a, da = field(X, modes)
    F = da - da.swapaxes(-3, -2) + np.cross(a[..., :, None, :], a[..., None, :, :])
    B2 = (F ** 2).sum((-1, -2, -3)).mean() / 2
    N = n ** 3
    ix = np.arange(N).reshape(n, n, n)
    L = sp.identity(3 * N, format='csr') * (6 / h ** 2)
    for d in range(3):
        Y = X.copy()
        Y[..., d] += h / 2
        U = expm(h * field(Y, modes)[0][..., d, :]).reshape(N, 3, 3)
        to = np.roll(ix, -1, d).ravel()
        H = sp.bsr_matrix((U, to, np.arange(N + 1)), shape=(3 * N, 3 * N)).tocsr() / h ** 2
        L = L - H - H.T
    # order: site, direction, colour
    M = sp.kron(L.reshape((3 * N, 3 * N)), sp.identity(3)).tocsr()
    p = (np.arange(N)[:, None, None] * 9 + np.arange(3)[None, :, None] * 3 + np.arange(3)[None, None, :])
    q = p.transpose(0, 2, 1).ravel()                          # (site, colour, direction) -> (site, direction, colour)
    P = sp.csr_matrix((np.ones(9 * N), (q, np.arange(9 * N))), shape=(9 * N, 9 * N))
    M = P @ M @ P.T
    S = -2 * cross(F.reshape(N, 3, 3, 3)).transpose(0, 1, 3, 2, 4).reshape(N, 9, 9)
    M = M + sp.bsr_matrix((S, np.arange(N), np.arange(N + 1)), shape=(9 * N, 9 * N)).tocsr()
    assert abs(M - M.T).max() < 1e-9
    e = np.sort(eigsh(M, k=9, which='SA', tol=1e-7, ncv=60, return_eigenvectors=False))
    return dict(seed=seed, amp=amp, n=n, B=float(np.sqrt(B2)), low=float(e[0]), mean9=float(e.mean()))


def main():
    jobs = [(s, amp, 10) for amp in (0.05, 0.1, 0.3, 1.0, 2.0, 4.0) for s in range(6)]
    jobs += [(s, amp, 14) for amp in (0.1, 1.0, 2.0, 4.0) for s in range(2)]
    with ProcessPoolExecutor(min(8, os.cpu_count() or 1)) as ex:
        R = list(ex.map(job, jobs))
    print("  a    grid  sqrt(B)/q   lowest/B (each field)                                mean of nine/<a^2>")
    for n in (10, 14):
        for amp in sorted({r['amp'] for r in R if r['n'] == n}):
            r = [x for x in R if x['n'] == n and x['amp'] == amp]
            print(f"{amp:5.2f}  {n:3d}   {np.mean([np.sqrt(x['B']) for x in r]):6.3f}   ",
                  *(f"{x['low'] / x['B']:8.4f}" for x in r), f"   {np.mean([x['mean9'] for x in r]) / amp ** 2:8.4f}")
    print("fields with a negative lowest energy:", sum(r['low'] < 0 for r in R), "of", len(R))
    json.dump(R, open(os.path.join(HERE, 'turning_curvature.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
