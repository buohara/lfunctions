"""Two solutions at long distance: which effects are left at 1/d^2 and 1/d^4.  SU(2), four equal directions, g = 1.

1. Same kind.  The size and turn that the first solution shows near its own centre are, by hand,
       y = v (1 + |w|^2/(2 d^2)) - w (w.v)/d^2,
   which for equal frames is the size s^2/(1 + s'^2/d^2) of 't Hooft's solutions.  Rule under test: in y the volume has no
   term in 1/d^2.
2. Mirror pair.  The action of the sum of a solution and a mirror solution, less the two actions, against
       32 pi^2 (s s'/d^2)^2 (1 - 4 (u.e)^2),   u the relative rotor as a unit vector in 4D, e the direction of d.

Run:  python3 mirror_pair.py      (under a minute)
"""
import os
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np

from two_solutions import J

EPS = np.zeros((3, 3, 3))
for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPS[i, j, k], EPS[i, k, j] = 1, -1


def eta(sign):                                               # directions 0,1,2 are space, 3 is time
    e = np.zeros((3, 4, 4))
    e[:, :3, :3] = EPS
    for a in range(3):
        e[a, a, 3], e[a, 3, a] = sign, -sign
    return e


def rot(u):
    q, v = u[0], u[1:]
    return (q * q - v @ v) * np.eye(3) + 2 * np.outer(v, v) + 2 * q * np.einsum('abc,c->ba', EPS, v)


def solution(X, sign, R, s=1.0):
    """A and its curvature in the gauge that falls as 1/x^3; X[..., 4]"""
    e = np.einsum('ab,bmn->amn', R, eta(sign))
    r2 = (X ** 2).sum(-1)
    p, dp = 2 * s * s / (r2 * (r2 + s * s)), -2 * s * s * (2 * r2 + s * s) / (r2 * (r2 + s * s)) ** 2   # p and dp/d(r2)
    ex = np.einsum('amn,...n->...am', e, X)
    A = p[..., None, None] * ex
    dA = p[..., None, None, None] * e.transpose(0, 2, 1)[None] + 2 * dp[..., None, None, None] * X[..., None, :, None] * ex[..., :, None, :]
    return A, dA - dA.swapaxes(-1, -2) + np.einsum('abc,...bm,...cn->...amn', EPS, A, A)


def interaction(d, sign2, R, n=14, nr=44):
    x, w = np.polynomial.legendre.leggauss(n)
    a, wa = (x + 1) * np.pi / 2, w * np.pi / 2
    f = np.arange(2 * n) * np.pi / n
    T, Q, P = np.meshgrid(a, a, f, indexing='ij')
    n4 = np.stack([np.sin(T) * np.sin(Q) * np.cos(P), np.sin(T) * np.sin(Q) * np.sin(P), np.sin(T) * np.cos(Q), np.cos(T)], -1).reshape(-1, 4)
    W = (np.sin(T) ** 2 * np.sin(Q) * wa[:, None, None] * wa[None, :, None] * np.pi / n).ravel()
    xr, wr = np.polynomial.legendre.leggauss(nr)
    xr, wr = (xr + 1) / 2, wr / 2
    D, tot = np.array([0, 0, 0, d]), 0.0
    for side in (0, 1):                                      # the half of space nearest to each centre
        c = n4[:, 3] * (1 if side == 0 else -1)
        top = np.where(c > 1e-12, d / (2 * np.maximum(c, 1e-12)), np.inf)
        tm = np.where(np.isinf(top), 1.0, 1 - 1 / (1 + top))   # r = t/(1-t)
        for t, wt in zip(xr, wr):
            tt = t * tm
            r = tt / (1 - tt)
            Y = r[:, None] * n4
            X1, X2 = (Y, Y - D) if side == 0 else (Y + D, Y)
            A1, F1 = solution(X1, 1, np.eye(3))
            A2, F2 = solution(X2, sign2, R)
            C = np.einsum('abc,...bm,...cn->...amn', EPS, A1, A2)
            C = C - C.swapaxes(-1, -2)
            G = C + 0.0
            s = (2 * (F1 * F2).sum((-1, -2, -3)) + 2 * ((F1 + F2) * G).sum((-1, -2, -3)) + (G ** 2).sum((-1, -2, -3))) / 4
            tot += (s * r ** 3 * W * wt * tm / (1 - tt) ** 2).sum()
    return tot


def main():
    print("1. same kind: [volume - 1] x d^2 with the labels v, w and with the sizes seen, five random pairs")
    rng = np.random.default_rng(3)
    for _ in range(5):
        v, w, e = rng.normal(size=(3, 4))
        e /= np.linalg.norm(e)
        row = []
        for d in (10, 20, 40):
            def y(z):
                a, b = z[:4], z[4:]
                return np.r_[a * (1 + b @ b / (2 * d * d)) - b * (a @ b) / d ** 2, b * (1 + a @ a / (2 * d * d)) - a * (a @ b) / d ** 2]
            z, h = np.r_[v, w], 1e-4
            K = np.array([(y(z + h * i) - y(z - h * i)) / (2 * h) for i in np.eye(8)])
            j = J(v, w, e * d / 2)[0]
            row += [(j - 1) * d * d, (j / np.linalg.det(K) - 1) * d * d]
        print("   labels", *(f"{q:8.4f}" for q in row[::2]), "   seen", *(f"{q:8.4f}" for q in row[1::2]), "   (d = 10, 20, 40)")
    print("2. action of the pair x d^4/(32 pi^2);  rule 1 - 4 (u.e)^2 for the mirror pair")
    us = [(1., 0, 0, 0), (0, 1., 0, 0), (0, 0, 0, 1.), (.5, .5, .5, .5), (.8, 0, .6, 0)]      # u[0] is the time part
    jobs = [(d, sg, rot(np.array(u))) for u in us for sg in (-1, 1) for d in (8, 16)]
    with ProcessPoolExecutor(min(8, os.cpu_count() or 1)) as ex:
        S = list(ex.map(interaction, *zip(*jobs)))
    for m, u in enumerate(us):
        a = [S[4 * m + q] * jobs[4 * m + q][0] ** 4 / (32 * np.pi ** 2) for q in range(4)]
        print(f"   rotor {u}  rule {1 - 4 * u[0] ** 2:6.2f}   mirror d=8,16: {a[0]:8.4f} {a[1]:8.4f}   same kind: {a[2]:8.4f} {a[3]:8.4f}")


if __name__ == '__main__':
    main()
