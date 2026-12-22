"""The first level of SL(3, Z/N), the stand-in for SU(3) modulo N, beside the circle Z/N; then faces.

Three operators, all built from the group alone.

 A. The group as a mesh (the open step after group_gap.py). Vertices are the elements, and an edge joins g to g a,
    g a^-1, g b, g b^-1, with a the step e_12 (add row 2 to row 1) and b the turn of the three axes. The first level
    is 4 minus the second largest level of the adjacency, divided by 4. The circle Z/N gives 1 - cos(2 pi / N).

 B. The states on a loop. A change of frame conjugates the turn F round a loop, so the states are the functions of
    the class of F. The electric cost of an edge is L = 1 - (mean over the class Gamma of a of the shift F -> F s).
    On the state of a representation rho its level is 1 - chi_rho(a) / chi_rho(1). This is the place of the
    Casimir (x^2 + x y + y^2)/3 - 1 of SU(3). By hand, N = 2: the 7 points of the plane over Z/2, of which a fixes 3,
    give a state of 6 parts with chi(a) = 2 and level 1 - 2/6 = 2/3.

 C. Faces. One face has 4 edges and H = 4 L + lambda V(F), with the cost of the face V = 1 - (fix(F) - 1)/(P - 1),
    fix(F) the number of points of the plane over Z/N that F leaves in place and P the number of all its points.
    Two faces that share an edge have turns F_1, F_2 up to a common change of frame, and
    H = 3 L_1 + 3 L_2 + L_shared + lambda (V(F_1) + V(F_2)), the shared edge moving (F_1, F_2) to (s F_1, F_2 s^-1).
    The cost V does not see the centre (the scalars u with u^3 = 1), so the gaps are taken among the states of F up
    to the centre; with the centre's states kept, the flat setting comes once for every element of the centre.

Checks: the order of the group, p^3 (p^2 - 1)(p^3 - 1) at a prime; the hand case; at lambda = 0 the gap of two faces
is 4 times the first level of B.

Run:  python3 sl3_gap.py            (about 5 minutes; N = 8 takes most of it)
"""
import json
import math
import os
import sys
import time

import numpy as np
import scipy.linalg as sla
from numba import njit
from scipy.sparse.linalg import LinearOperator, eigsh

HERE = os.path.dirname(os.path.abspath(__file__))
FINE = [round(0.02 * i, 2) for i in range(401)]


@njit(cache=True)
def decode(idx, N, m):
    for i in range(9):
        m[i] = idx % N
        idx //= N


@njit(cache=True)
def encode(m, N):
    idx = 0
    for i in range(8, -1, -1):
        idx = idx * N + m[i]
    return idx


@njit(cache=True)
def mul(a, b, N, c):
    for i in range(3):
        for j in range(3):
            c[3 * i + j] = (a[3 * i] * b[j] + a[3 * i + 1] * b[3 + j] + a[3 * i + 2] * b[6 + j]) % N


@njit(cache=True)
def elements(N):
    m = np.zeros(9, np.int64)
    out = np.empty(N ** 9 // 2, np.int32)
    n = 0
    for idx in range(N ** 9):
        decode(idx, N, m)
        d = (m[0] * (m[4] * m[8] - m[5] * m[7]) - m[1] * (m[3] * m[8] - m[5] * m[6]) + m[2] * (m[3] * m[7] - m[4] * m[6])) % N
        if d == 1:
            out[n] = idx
            n += 1
    return out[:n].copy()


@njit(cache=True)
def find(el, idx):
    return np.searchsorted(el, idx)


@njit(cache=True)
def right_table(el, N, s):
    """the element number of g s for every g"""
    out = np.empty(len(el), np.int32)
    m, c = np.zeros(9, np.int64), np.zeros(9, np.int64)
    for i in range(len(el)):
        decode(el[i], N, m)
        mul(m, s, N, c)
        out[i] = find(el, encode(c, N))
    return out


@njit(cache=True)
def conj_table(el, N, s, si):
    out = np.empty(len(el), np.int32)
    m, c, d = np.zeros(9, np.int64), np.zeros(9, np.int64), np.zeros(9, np.int64)
    for i in range(len(el)):
        decode(el[i], N, m)
        mul(s, m, N, c)
        mul(c, si, N, d)
        out[i] = find(el, encode(d, N))
    return out


@njit(cache=True)
def root(par, i):
    while par[i] != i:
        par[i] = par[par[i]]
        i = par[i]
    return i


@njit(cache=True)
def orbits(n, maps):
    """the orbits of the maps (rows of an array) on 0..n-1, as a label for every point"""
    par = np.arange(n)
    for k in range(maps.shape[0]):
        for i in range(n):
            a, b = root(par, i), root(par, maps[k, i])
            if a != b:
                par[max(a, b)] = min(a, b)
    lab = np.empty(n, np.int32)
    cnt = 0
    for i in range(n):
        r = root(par, i)
        if r == i:
            lab[i] = cnt
            cnt += 1
        else:
            lab[i] = lab[r]
    return lab, cnt


@njit(cache=True)
def class_algebra(el, N, cls, k, reps, gamma):
    """M[j, c]: the number of s in Gamma with (rep of class j) s in class c"""
    M = np.zeros((k, k))
    m, s, c = np.zeros(9, np.int64), np.zeros(9, np.int64), np.zeros(9, np.int64)
    for j in range(k):
        decode(el[reps[j]], N, m)
        for t in range(len(gamma)):
            decode(el[gamma[t]], N, s)
            mul(m, s, N, c)
            M[j, cls[find(el, encode(c, N))]] += 1
    return M


@njit(cache=True)
def fixed_points(el, N, units, g):
    """the number of points of the plane over Z/N that the element g leaves in place"""
    m = np.zeros(9, np.int64)
    decode(el[g], N, m)
    tot = 0
    for x in range(N):
        for y in range(N):
            for z in range(N):
                # a point is a vector with one entry a unit, up to units
                ok = False
                for t in (x, y, z):
                    for u in units:
                        if t == u:
                            ok = True
                if not ok:
                    continue
                a = (m[0] * x + m[1] * y + m[2] * z) % N
                b = (m[3] * x + m[4] * y + m[5] * z) % N
                c = (m[6] * x + m[7] * y + m[8] * z) % N
                for u in units:
                    if a == (u * x) % N and b == (u * y) % N and c == (u * z) % N:
                        tot += 1
                        break
    return tot // len(units)


@njit(cache=True)
def walk(nbrs, v, out):
    for i in range(len(v)):
        out[i] = v[nbrs[0, i]] + v[nbrs[1, i]] + v[nbrs[2, i]] + v[nbrs[3, i]]


class SL3:
    def __init__(self, N):
        self.N = N
        self.el = elements(N)
        self.E = len(self.el)
        a = np.array([1, 1, 0, 0, 1, 0, 0, 0, 1], np.int64)
        ai = np.array([1, N - 1, 0, 0, 1, 0, 0, 0, 1], np.int64)
        b = np.array([0, 1, 0, 0, 0, 1, 1, 0, 0], np.int64)
        bi = np.array([0, 0, 1, 1, 0, 0, 0, 1, 0], np.int64)
        self.gens = (a, ai, b, bi)
        self.one = find(self.el, encode(np.array([1, 0, 0, 0, 1, 0, 0, 0, 1], np.int64), N))
        self.a = find(self.el, encode(a, N))
        self.conj = np.stack([conj_table(self.el, N, a, ai), conj_table(self.el, N, b, bi)])
        self.cls, self.k = orbits(self.E, self.conj)
        self.size = np.bincount(self.cls, minlength=self.k).astype(float)
        self.reps = np.full(self.k, -1, np.int64)
        for i in range(self.E - 1, -1, -1):
            self.reps[self.cls[i]] = i
        self.gamma = np.nonzero(self.cls == self.cls[self.a])[0]
        self.units = np.array([u for u in range(1, N) if math.gcd(u, N) == 1], np.int64)

    # A. the group as a mesh
    def mesh_level(self):
        nbrs = np.stack([right_table(self.el, self.N, s) for s in self.gens])
        if self.E <= 6000:
            A = np.zeros((self.E, self.E))
            for r in nbrs:
                A[np.arange(self.E), r] += 1
            ev = np.sort(np.linalg.eigvalsh(A))[::-1]
            return (4 - ev[ev < 4 - 1e-9][0]) / 4

        def mv(v):
            v = np.ascontiguousarray(v, dtype=float).ravel()
            out = np.empty_like(v)
            walk(nbrs, v, out)
            return out - v.sum() * 4 / self.E                        # the constant wave is taken out
        ev = eigsh(LinearOperator((self.E, self.E), matvec=mv, dtype=float), k=1, which="LA", ncv=12, tol=1e-7,
                   return_eigenvectors=False)
        return (4 - ev[-1]) / 4

    # B. the states on a loop
    def loop(self):
        M = class_algebra(self.el, self.N, self.cls, self.k, self.reps, self.gamma)
        d = np.sqrt(self.size)
        self.S = d[:, None] * M / d[None, :] / len(self.gamma)       # symmetric; its levels are chi(a)/chi(1)
        assert np.abs(self.S - self.S.T).max() < 1e-9
        return self.S

    def new_part(self, smaller):
        """an orthonormal basis of the states that do not come from the group modulo the smaller N"""
        m = np.zeros(9, np.int64)
        down = np.empty(self.k, np.int64)
        for j in range(self.k):
            decode(self.el[self.reps[j]], self.N, m)
            down[j] = smaller.cls[find(smaller.el, encode(m % smaller.N, smaller.N))]
        Q = np.zeros((self.k, smaller.k))
        Q[np.arange(self.k), down] = np.sqrt(self.size)
        Q /= np.linalg.norm(Q, axis=0)
        return sla.null_space(Q.T)

    # C. faces
    def face_cost(self):
        P = (self.N ** 3 - (self.N - len(self.units)) ** 3) // len(self.units)
        fix = np.array([fixed_points(self.el, self.N, self.units, g) for g in self.reps])
        self.P = P
        return 1 - (fix - 1) / (P - 1)

    def centre(self):
        """the scalar elements u with u^3 = 1, and the states that they leave alone (the states of F up to the centre)"""
        m, z, c = np.zeros(9, np.int64), np.zeros(9, np.int64), np.zeros(9, np.int64)
        us = [u for u in range(1, self.N) if pow(u, 3, self.N) == 1]
        maps = []
        for u in us:
            z[:] = 0
            z[0] = z[4] = z[8] = u
            img = np.empty(self.k, np.int64)
            for j in range(self.k):
                decode(self.el[self.reps[j]], self.N, m)
                mul(z, m, self.N, c)
                img[j] = self.cls[find(self.el, encode(c, self.N))]
            maps.append(img)
        lab, cnt = orbits(self.k, np.stack(maps))
        Q = np.zeros((self.k, cnt))
        Q[np.arange(self.k), lab] = np.sqrt(self.size)
        Q /= np.linalg.norm(Q, axis=0)
        self.Sz = Q.T @ self.S @ Q
        self.Vz = np.array([self.V[np.nonzero(lab == o)[0][0]] for o in range(cnt)])
        assert all(abs(self.V[j] - self.Vz[lab[j]]) < 1e-12 for j in range(self.k))
        return len(us)

    def one_face(self, lam, whole=False):
        S, V = (self.S, self.V) if whole else (self.Sz, self.Vz)
        ev = np.linalg.eigvalsh(4 * (np.eye(len(V)) - S) + lam * np.diag(V))
        return ev[1] - ev[0]


def circle_face(N, lam):
    k = np.arange(N)
    H = 4 * (np.eye(N) - 0.5 * (np.roll(np.eye(N), 1, 0) + np.roll(np.eye(N), -1, 0))) + lam * np.diag(1 - np.cos(2 * np.pi * k / N))
    ev = np.linalg.eigvalsh(H)
    return ev[1] - ev[0]


def two_faces(G, lams):
    """two faces that share an edge: functions of (F_1, F_2) up to a common change of frame"""
    E, N = G.E, G.N
    pair_maps = np.stack([(c[:, None].astype(np.int64) * E + c[None, :]).ravel() for c in G.conj])
    lab, cnt = orbits(E * E, pair_maps)
    size = np.bincount(lab, minlength=cnt).astype(float)
    reps = np.full(cnt, -1, np.int64)
    for i in range(E * E - 1, -1, -1):
        reps[lab[i]] = i
    m = np.zeros(9, np.int64)
    right, left = [], []
    for s in G.gamma:
        decode(G.el[s], N, m)
        right.append(right_table(G.el, N, m.copy()))
        left.append(G.el.copy())                                     # placeholder, replaced below
    inv = {}
    for t, s in enumerate(G.gamma):                                  # s^-1 is the member of Gamma with g s s^-1 = g
        inv[t] = next(u for u in range(len(G.gamma)) if right[u][right[t][G.one]] == G.one)
    T = np.zeros((cnt, cnt))
    i1, i2 = reps // E, reps % E
    w = 1.0 / len(G.gamma)
    for t in range(len(G.gamma)):
        R, Ri = right[t], right[inv[t]]
        np.add.at(T, (np.arange(cnt), lab[R[i1] * E + i2]), 3 * w)
        np.add.at(T, (np.arange(cnt), lab[i1.astype(np.int64) * E + R[i2]]), 3 * w)
        # s F_1 is in the orbit of F_1 s' with s' = F_1^-1 s F_1; as s runs over the class so does s', and the pair
        # (s F_1, F_2 s^-1) is carried by the change of frame s^-1 to (F_1 s, s F_2 s^-1 ... ) only for one face, so
        # the left product is taken directly
        left_i1 = G.left_mul(t, i1)
        np.add.at(T, (np.arange(cnt), lab[left_i1.astype(np.int64) * E + Ri[i2]]), w)
    d = np.sqrt(size)
    S = d[:, None] * T / d[None, :]
    assert np.abs(S - S.T).max() < 1e-9
    Vp = G.V[G.cls[i1]] + G.V[G.cls[i2]]
    out = []
    for lam in lams:
        ev = np.linalg.eigvalsh(7 * np.eye(cnt) - S + lam * np.diag(Vp)) if cnt < 2500 else \
            eigsh(7 * np.eye(cnt) - S + lam * np.diag(Vp), k=2, which="SA", return_eigenvectors=False)
        ev = np.sort(ev)
        out.append(ev[1] - ev[0])
    return cnt, out


def left_mul(G, t, idx):
    m, s, c = np.zeros(9, np.int64), np.zeros(9, np.int64), np.zeros(9, np.int64)
    decode(G.el[G.gamma[t]], G.N, s)
    out = np.empty(len(idx), np.int64)
    for n, i in enumerate(idx):
        decode(G.el[i], G.N, m)
        mul(s, m, G.N, c)
        out[n] = find(G.el, encode(c, G.N))
    return out


SL3.left_mul = lambda self, t, idx: left_mul(self, t, idx)


def main(Ns=(2, 3, 4, 5, 7, 8)):
    out, groups = {}, {}
    lams = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 16.0]
    print("  N     order  classes  |Gamma|  mesh level  circle   loop: first level (parts)   lowest new level   levels in all")
    for N in Ns:
        t0 = time.time()
        G = SL3(N)
        groups[N] = G
        if all(N % p for p in range(2, N)):
            assert G.E == N ** 3 * (N ** 2 - 1) * (N ** 3 - 1)
        mesh = G.mesh_level()
        S = G.loop()
        ev, vec = np.linalg.eigh(S)
        lev = np.sort(1 - ev)
        first = lev[1]
        v = vec[:, np.argsort(1 - ev)[1]] / np.sqrt(G.size)             # the state as a function of the class
        parts = math.sqrt(G.E / np.sum(G.size * (v / v[G.cls[G.one]]) ** 2)) if abs(lev[2] - first) > 1e-9 else float("nan")
        small = next((groups[n] for n in sorted(groups, reverse=True) if n < N and N % n == 0), None)
        new = None
        if small is not None:
            B = G.new_part(small)
            new = float(np.sort(1 - np.linalg.eigvalsh(B.T @ S @ B))[0])
        distinct = len(np.unique(np.round(lev, 9)))
        G.V = G.face_cost()
        zs = G.centre()
        gaps = [G.one_face(l) for l in lams]
        scan = [(G.one_face(l), l) for l in FINE]
        row = dict(order=G.E, classes=G.k, gamma=len(G.gamma), mesh=float(mesh), circle=1 - math.cos(2 * math.pi / N),
                   first=float(first), parts=parts, new=new, levels=[float(x) for x in np.unique(np.round(lev, 9))][:40],
                   distinct=distinct, one_face=gaps, circle_face=[circle_face(N, l) for l in lams], points=G.P,
                   cost_of_a=float(G.V[G.cls[G.a]]), smallest=min(scan), centre=zs, whole_at_16=G.one_face(16.0, whole=True),
                   circle_smallest=min((circle_face(N, l), l) for l in FINE))
        out[N] = row
        print(f"{N:>3} {G.E:>9} {G.k:>8} {len(G.gamma):>8}   {mesh:.6f}  {row['circle']:.6f}   {first:.8f} ({parts:.2f})"
              f"          {'' if new is None else f'{new:.8f}':>10}   {distinct:>6}     ({time.time() - t0:.0f} s)", flush=True)
    print("hand case, N = 2: the levels of the six states:", [round(x, 6) for x in out[2]["levels"]], "; 2/3 expected first")
    print("one face, the gap H = 4 L + lambda V between the two lowest states of F up to the centre; lambda =", lams)
    for N in Ns:
        print(f"   SL(3, Z/{N}): " + " ".join(f"{g:8.5f}" for g in out[N]["one_face"]) + f"    cost of the face at a: {out[N]['cost_of_a']:.4f};"
              f" centre of {out[N]['centre']}; with the centre's states, gap at 16: {out[N]['whole_at_16']:.5f}")
    for N in Ns:
        print(f"   circle Z/{N}:  " + " ".join(f"{g:8.5f}" for g in out[N]["circle_face"]))
    print("one face, the smallest gap over lambda from 0 to 8 in steps of 0.02, and where it lies")
    for N in Ns:
        (g, l), (gc, lc) = out[N]["smallest"], out[N]["circle_smallest"]
        print(f"   N = {N}: SL(3, Z/N) {g:.6f} at lambda = {l:.2f}, times the root of the order {g * math.sqrt(out[N]['order']):.3f};"
              f"   circle {gc:.6f} at lambda = {lc:.2f}")
    print("two faces that share an edge: the gap at the same lambda")
    for N in (2, 3):
        if N in groups:
            t0 = time.time()
            cnt, gaps = two_faces(groups[N], lams + list(np.arange(2.5, 5.01, 0.1)))
            fine = min(zip(gaps[len(lams):], np.arange(2.5, 5.01, 0.1)))
            gaps = gaps[:len(lams)]
            out[N]["two_faces"] = dict(states=cnt, gaps=gaps, smallest=fine)
            print(f"   SL(3, Z/{N}), {cnt} states: " + " ".join(f"{g:8.5f}" for g in gaps)
                  + f"   (4 x first level = {4 * out[N]['first']:.5f}); smallest {fine[0]:.5f} at lambda = {fine[1]:.1f}"
                  + f"   ({time.time() - t0:.0f} s)", flush=True)
    json.dump(out, open(os.path.join(HERE, "sl3_gap.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main(tuple(int(x) for x in sys.argv[1:]) or (2, 3, 4, 5, 7, 8))
