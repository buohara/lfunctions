"""Gluon field solutions among the unit fields of SU(3): constant steps on the 4D mesh, counted.

The field. Each of the four directions carries one unit rotor T_mu of SU(3) over the Eisenstein integers (216 of them),
the same on every site. The flux of the plane (mu, nu) is F = T_mu T_nu T_mu^-1 T_nu^-1.
The equation. The cost is the sum over the six planes of 3 - Re tr F. Turning T_mu by a small a gives the change
Re tr(a E_mu) with E_mu = sum over nu of [F(mu, nu) + F(mu, nu^-1)], so a solution has the traceless antihermitian part
of E_mu equal to zero for all four mu. Check of the sign: a finite difference on a random field. Limit: commuting steps
give E = 0.

Run:  python3 unit_solutions.py        (about 1 minute)
"""
import collections
import itertools
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def units():
    roots = [np.exp(2j * np.pi * k / 6) for k in range(6)]
    out = []
    for perm in itertools.permutations(range(3)):
        for ph in itertools.product(roots, repeat=3):
            M = np.zeros((3, 3), dtype=complex)
            for r in range(3):
                M[r, perm[r]] = ph[r]
            if abs(np.linalg.det(M) - 1) < 1e-9:
                out.append(M)
    return np.array(out)


def part(g):
    """the traceless antihermitian part"""
    a = (g - np.conj(np.swapaxes(g, -1, -2))) / 2
    return a - np.trace(a, axis1=-2, axis2=-1)[..., None, None] * np.eye(3) / 3


def turns(F):
    return tuple(sorted(int(round(np.angle(e) / (2 * np.pi) * 6)) % 6 for e in np.linalg.eigvals(F)))


def check_sign():
    rng = np.random.default_rng(0)

    def rand():
        h = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        h = h + h.conj().T
        w, v = np.linalg.eigh(h - np.trace(h) * np.eye(3) / 3)
        return v @ np.diag(np.exp(1j * w)) @ v.conj().T, v @ np.diag(np.exp(-1j * w)) @ v.conj().T

    T = [rand() for _ in range(4)]
    cost = lambda T: sum(3 - np.trace(T[m][0] @ T[n][0] @ T[m][1] @ T[n][1]).real for m in range(4) for n in range(m + 1, 4))
    a = part(rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3)))
    eps = 1e-6
    E = sum(T[0][0] @ T[n][0] @ T[0][1] @ T[n][1] + T[0][0] @ T[n][1] @ T[0][1] @ T[n][0] for n in range(1, 4))
    w, v = np.linalg.eig(a)
    step = lambda e: (v @ np.diag(np.exp(e * w)) @ np.linalg.inv(v), v @ np.diag(np.exp(-e * w)) @ np.linalg.inv(v))
    up, dn = step(eps), step(-eps)
    num = (cost([(up[0] @ T[0][0], T[0][1] @ up[1])] + T[1:]) - cost([(dn[0] @ T[0][0], T[0][1] @ dn[1])] + T[1:])) / (2 * eps)
    return abs(num + np.trace(a @ E).real)


def main():
    U = units()
    n = len(U)
    key = lambda M: tuple(np.rint(np.concatenate([M.real.ravel(), M.imag.ravel()]) * 2 / np.sqrt(3) * 1000).astype(int) // 10)
    key = lambda M: tuple(np.rint(np.concatenate([M.real.ravel(), M.imag.ravel()]) * 100).astype(int))
    index = {key(M): k for k, M in enumerate(U)}
    inv = np.array([index[key(M.conj().T)] for M in U])
    mul = np.array([[index[key(A @ B)] for B in U] for A in U])
    C = mul[mul[mul, inv[:, None]], inv[None, :]]                       # C[a, b] = a b a^-1 b^-1
    assert all(np.abs(U[a] @ U[b] @ U[inv[a]] @ U[inv[b]] - U[C[a, b]]).max() < 1e-9 for a, b in ((5, 77), (130, 201), (64, 9)))
    X = part(U).reshape(n, 9)
    X = np.concatenate([X.real, X.imag], axis=1)
    Y = X[C] + X[C[:, inv]]                                             # Y[a, b]: the part of F(a, b) + F(a, b^-1)
    cost = 3 - np.trace(U, axis1=1, axis2=2).real[C]
    kind = [turns(M) for M in U]
    sign = check_sign()
    print(f"Units: {n}.  Check of the equation against a finite difference of the cost: {sign:.1e}")

    # two directions (one plane)
    E = np.abs(Y).max(axis=2) + np.abs(Y.transpose(1, 0, 2)).max(axis=2)
    sol2 = E < 1e-9
    t2 = collections.Counter(kind[C[a, b]] for a, b in zip(*np.nonzero(sol2)))
    print(f"One plane: {int(sol2.sum())} solutions of {n * n} pairs;  by the turns of the flux (sixths of a turn): {dict(t2)}")

    # four directions: T1 over one unit from each class, weighted by the size of the class
    seen, reps = set(), []
    for a in range(n):
        if a not in seen:
            cls = {int(mul[mul[g, a], inv[g]]) for g in range(n)}
            seen |= cls
            reps.append((a, len(cls)))
    total = 0
    by_cost = collections.Counter()
    by_planes = collections.Counter()
    facewise = 0
    Yt = Y.transpose(1, 0, 2)
    for a, weight in reps:
        for b in range(n):
            ok = np.abs(Y[a, b] + Y[a][:, None] + Y[a][None, :]).max(axis=2) < 1e-9
            ok &= np.abs(Y[b, a] + Y[b][:, None] + Y[b][None, :]).max(axis=2) < 1e-9
            ok &= np.abs(Y[:, a][:, None] + Y[:, b][:, None] + Y).max(axis=2) < 1e-9
            ok &= np.abs(Y[:, a][None, :] + Y[:, b][None, :] + Yt).max(axis=2) < 1e-9
            c, d = np.nonzero(ok)
            if not len(c):
                continue
            total += weight * len(c)
            cs = cost[a, b] + cost[a, c] + cost[a, d] + cost[b, c] + cost[b, d] + cost[c, d]
            for x, cc, dd in zip(np.rint(cs * 2).astype(int), c, d):
                by_cost[x / 2] += weight
                planes = tuple(sorted(kind[C[p, q]] for p, q in ((a, b), (a, cc), (a, dd), (b, cc), (b, dd), (cc, dd))))
                by_planes[(x / 2, planes)] += weight
                facewise += weight * all(np.abs(X[C[p, q]]).max() < 1e-9 for p, q in ((a, b), (a, cc), (a, dd), (b, cc), (b, dd), (cc, dd)))
    print(f"Four directions: {total} solutions of {n ** 4} fields ({total / n ** 4:.4%});  every plane a solution by itself: {facewise};  balanced across planes: {total - facewise}")
    print("  cost : solutions")
    for k in sorted(by_cost):
        print(f"  {k:>5} : {by_cost[k]}")
    names = {(0, 0, 0): "flat", (0, 3, 3): "half", (2, 2, 2): "third", (4, 4, 4): "third", (0, 2, 4): "0,1/3,2/3", (0, 1, 5): "0,1/6,5/6",
             (2, 5, 5): "1/3,5/6,5/6", (1, 1, 4): "1/6,1/6,2/3"}
    print("  the commonest patterns of the six planes:")
    rows = []
    for (c, planes), v in sorted(by_planes.items(), key=lambda t: -t[1])[:12]:
        pat = collections.Counter(names[p] for p in planes)
        rows.append(dict(cost=c, planes=dict(pat), solutions=v))
        print(f"    cost {c:>5}: {dict(pat)} : {v}")
    json.dump(dict(units=n, sign_check=sign, one_plane=int(sol2.sum()), one_plane_kinds={str(k): v for k, v in t2.items()}, fields=n ** 4, solutions=total,
                   facewise=facewise, by_cost={str(k): v for k, v in sorted(by_cost.items())}, patterns=rows,
                   all_patterns=[dict(cost=c, planes=[list(p) for p in pl], solutions=v) for (c, pl), v in by_planes.items()]),
              open(os.path.join(HERE, "unit_solutions.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
