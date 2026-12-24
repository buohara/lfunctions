"""The square of the geometric derivative on one copy of the group, character by character (row 23; SU(2) serves
row 17). Run time: about 20 s.

E_a are the derivatives along the group's own directions, [E_a, E_b] = f_abc E_c, and e_a are orthonormal vectors.
D_c = e_a E_a + c T with T the trivector (1/6) f_abc e_a e_b e_c, the structure of the group. Checked:
 1. e_a E_a alone: D^2 has the scalar part E_a E_a = -(4/3), -3, ... and a bivector part (1/2) f_abc e_a e_b E_c.
 2. The bivector part is cancelled at c = -1/2 and at no other c. D^2 is then the scalar -(a^2 + ab + b^2)/3 on
    every character of SU(3), and -(m/2)^2 on SU(2). The vacuum has 1 and 1/4.
Length convention: f_acd f_bcd = n (the generators of the three have invariant square 1/2). A change of convention
multiplies every D^2 by one number; ratios such as (4/3) : 3 = 4 : 9 do not depend on it.
"""
import json, os
from itertools import product
import numpy as np
def gt(a, b):
    """E_12, E_23, H of the character (a, b) of SU(3) in the patterns of Gelfand and Tsetlin"""
    l1, l2 = a + b - 2, b - 1
    P = [(m1, m2, n) for m1 in range(l2, l1 + 1) for m2 in range(0, l2 + 1) for n in range(m2, m1 + 1)]
    ix = {p: i for i, p in enumerate(P)}; N = len(P)
    e12, e23 = np.zeros((N, N)), np.zeros((N, N))
    L = (l1, l2 - 1, -2)
    for (m1, m2, n), i in ix.items():
        if n < m1: e12[ix[(m1, m2, n + 1)], i] = np.sqrt((m1 - n) * (n - m2 + 1))
        k = (m1, m2 - 1)
        for j in (0, 1):
            t = (m1 + 1, m2, n) if j == 0 else (m1, m2 + 1, n)
            if t in ix:
                num = np.prod([x - k[j] for x in L]) * (n - k[j] - 1)
                den = (k[1 - j] - k[j]) * (k[1 - j] - k[j] - 1)
                e23[ix[t], i] = np.sqrt(abs(num / den))
    return e12, e23
def gens3(a, b):
    p, q = gt(a, b); r = p @ q - q @ p
    c = lambda x, y: x @ y - y @ x
    T = []
    for e in (p, q, r): T += [(e + e.T) / 2, (e - e.T) / 2j]
    h1, h2 = c(p, p.T), c(q, q.T)
    return [t.astype(complex) for t in T + [h1 / 2, (h1 + 2 * h2) / (2 * np.sqrt(3))]]
def gens2(m):
    j = (m - 1) / 2; z = np.diag(j - np.arange(m)).astype(complex)
    u = np.diag([np.sqrt(j * (j + 1) - (j - k) * (j - k + 1)) for k in range(1, m)], 1)
    return [(u + u.T) / 2, (u - u.T) / 2j, z]
def vectors(n):
    X, Y, Z, I = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]), np.eye(2)
    k = (n + 1) // 2; out = []
    for i in range(k):
        for M in (X, Y):
            m = np.eye(1)
            for l in range(k): m = np.kron(m, Z if l < i else M if l == i else I)
            out.append(m)
    return out[:n]
def run(gens, base, labels, norm):
    n = len(base); C = [[base[a] @ base[b] - base[b] @ base[a] for b in range(n)] for a in range(n)]
    f = np.array([[[(-2j * np.trace(C[a][b] @ base[c])).real for c in range(n)] for b in range(n)] for a in range(n)])
    e = vectors(n); s = len(e[0])
    T = sum(f[a, b, c] * e[a] @ e[b] @ e[c] for a, b, c in product(range(n), repeat=3) if abs(f[a, b, c]) > 1e-12) / 6
    out = {"T^2": float((T @ T)[0, 0].real), "T^2 is a scalar": bool(np.allclose(T @ T, (T @ T)[0, 0] * np.eye(s)))}
    good = algebra = 0; rows = {}
    for lab in labels:
        t = gens(*lab); d = len(t[0]); E = [-1j * x for x in t]
        algebra += all(np.allclose(E[a] @ E[b] - E[b] @ E[a], sum(f[a, b, c] * E[c] for c in range(n))) for a in range(n) for b in range(n))
        D0 = sum(np.kron(e[a], E[a]) for a in range(n)); I = np.eye(s * d)
        ee = sum(x @ x for x in E)[0, 0].real
        D = D0 - np.kron(T, np.eye(d)) / 2; sq = D @ D
        ok = np.allclose(sq, -norm(*lab) * I); good += ok
        rows[str(lab)] = dict(states=d, minus_EE=round(-ee, 9), minus_D2=round(-sq[0, 0].real, 9))
        if d in (2, 3):
            size = {}
            for c in (-1, -.75, -.5, -.25, 0, .5):
                q = D0 + c * np.kron(T, np.eye(d)); q = q @ q
                size[c] = round(float(np.abs(q - np.trace(q) / len(q) * I).max()), 6)
            rows[str(lab)]["part of D^2 that is not a scalar, by c"] = size
    out["commutators hold"] = [algebra, len(labels)]; out["D^2 = - norm at c = -1/2"] = [good, len(labels)]
    out["rows"] = rows
    return out
O = {"SU(2)": run(gens2, gens2(2), [(m,) for m in range(1, 13)], lambda m: m * m / 4),
     "SU(3)": run(gens3, gens3(2, 1), [(a, b) for a in range(1, 5) for b in range(1, 5) if a * b * (a + b) // 2 <= 35], lambda a, b: (a * a + a * b + b * b) / 3)}
print(json.dumps(O, indent=1))
json.dump(O, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "group_square.json"), "w"), indent=1)
