"""Two solutions of F = I F for SU(2): how the volume of the space of solutions changes as they approach.

Quaternions v, w are the scaled rotors (sizes |v|, |w|), the positions are c + t and c - t, and d = 2|t|.  The construction
of Atiyah, Drinfeld, Hitchin and Manin adds a tie  q = t (w~ v - v~ w) / (4 |t|^2), of size |v| |w| sin(f) / d, with f the
relative turn.  The squared length of a move (Osborn) is, up to 16 pi^2/g^2,
    dv^2 + dw^2 + dc^2 + dt^2 + dq^2 - k^2 / N,   N = |v|^2 + |w|^2 + 4 |t|^2 + 4 |q|^2,
    k = w.dv - v.dw + 2 (q.dt - t.dq).
Rule under test for the volume over the volume of two separate solutions:
    J = N (|t|^2 - |q|^2) / (4 |t|^4)  =  1 + (|v|^2 + |w|^2)/d^2 + ...

Run:  python3 two_solutions.py      (a few seconds)
"""
import numpy as np


def mul(a, b):
    s, u = a[0], a[1:]
    t, v = b[0], b[1:]
    return np.r_[s * t - u @ v, s * v + t * u + np.cross(u, v)]


bar = lambda a: a * np.array([1, -1, -1, -1])
tie = lambda v, w, t: mul(t, mul(bar(w), v) - mul(bar(v), w)) / (4 * t @ t)


def J(v, w, t):
    z, h, D = np.r_[v, w, t], 1e-5, np.zeros((4, 12))
    f = lambda z: tie(z[:4], z[4:8], z[8:])
    for i in range(12):
        e = np.eye(12)[i] * h
        D[:, i] = (8 * (f(z + e) - f(z - e)) - (f(z + 2 * e) - f(z - 2 * e))) / (12 * h)
    q = f(z)
    N = v @ v + w @ w + 4 * t @ t + 4 * q @ q
    k = np.r_[w, -v, 2 * q] - 2 * t @ D
    G = np.eye(12) + D.T @ D - np.outer(k, k) / N
    return np.sqrt(np.linalg.det(G)), N * (t @ t - q @ q) / (4 * (t @ t) ** 2)


def main():
    rng = np.random.default_rng(0)
    worst, n, bad = 0, 0, 0
    while n < 500:
        v, w, t = rng.normal(size=(3, 4)) * np.array([[1], [1], [rng.uniform(0.6, 3)]])
        a, b = J(v, w, t)
        n += 1
        err = abs(a - abs(b)) / max(1, abs(b))
        worst = max(worst, err)
        bad += err > 1e-6
    print(f"rule for J: {n - bad} of {n} random pairs, worst relative difference {worst:.1e}")
    print("equal sizes 1; volume over that of two separate solutions")
    print("   d    turn 0    turn 30   turn 90    1 + 2/d^2")
    for d in (10, 5, 3, 2, 1.5, 1.42):
        r = []
        for f in (0, np.pi / 6, np.pi / 2):
            w = np.array([1., 0, 0, 0])
            v = np.array([np.cos(f), np.sin(f), 0, 0])
            r.append(J(v, w, np.array([0, 0, d / 2, 0]))[0])
        print(f"{d:5.2f}", *(f"{x:9.4f}" for x in r), f"{1 + 2 / d ** 2:9.4f}")


if __name__ == '__main__':
    main()
