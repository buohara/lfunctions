"""How the triplet and the eight components of the gluon field split at solutions of unit_solutions.py, and the
triplet's polynomial in the four step factors: det(s - sum over mu of (X_mu T_mu + T_mu^-1 / X_mu)).

Run:  python3 solution_pieces.py        (about 1 minute)
"""
import sys, itertools, collections
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import numpy as np, sympy as sp
import unit_solutions as us
import rotor_count as rc

U = us.units()
lam = rc.gell_mann()
rng = np.random.default_rng(3)
adj = lambda T: np.array([[np.trace(lam[a] @ T @ lam[b] @ T.conj().T).real / 2 for b in range(8)] for a in range(8)])
names = {(0, 0, 0): "flat", (0, 3, 3): "half", (2, 2, 2): "third", (4, 4, 4): "third", (0, 2, 4): "weave"}

def is_solution(T):
    for m in range(4):
        E = sum(T[m] @ T[n] @ T[m].conj().T @ T[n].conj().T + T[m] @ T[n].conj().T @ T[m].conj().T @ T[n] for n in range(4) if n != m)
        if np.abs(us.part(E)).max() > 1e-9:
            return False
    return True

def pattern(T):
    return tuple(sorted(names.get(us.turns(T[m] @ T[n] @ T[m].conj().T @ T[n].conj().T), "other") for m in range(4) for n in range(m + 1, 4)))

def group(gens):
    key = lambda M: tuple(np.rint(np.concatenate([M.real.ravel(), M.imag.ravel()]) * 100).astype(int))
    seen = {key(np.eye(len(gens[0]))): np.eye(len(gens[0]), dtype=complex)}
    front = list(seen.values())
    while front:
        new = []
        for g in front:
            for h in gens:
                x = g @ h
                if key(x) not in seen:
                    seen[key(x)] = x
                    new.append(x)
        front = new
    return list(seen.values())

def pieces(G):
    d = len(G[0])
    A = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    A = A + A.conj().T
    H = sum(g @ A @ g.conj().T for g in G) / len(G)
    w = np.linalg.eigvalsh(H)
    out, k = [], 0
    while k < d:
        j = k
        while j < d and abs(w[j] - w[k]) < 1e-8:
            j += 1
        out.append(j - k)
        k = j
    return sorted(out)

want = [("weave",) * 6, ("third",) * 6, ("flat",) + ("half",) * 5, ("flat",) * 6]
found = {}
tries = 0
while len(found) < len(want) and tries < 400000:
    tries += 1
    T = [U[k] for k in rng.integers(0, len(U), 4)]
    pat = pattern(T)
    if pat in want and pat not in found and is_solution(T):
        found[pat] = T
s = sp.Symbol("s")
X = sp.symbols("X1:5")
w = sp.Symbol("w")
def sym(M):
    out = sp.zeros(*M.shape)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            z = M[i, j]
            if abs(z) > 1e-9:
                k = int(round(np.angle(z) / (2 * np.pi) * 6)) % 6
                out[i, j] = [1, -w ** 2, w, -1, w ** 2, -w][k]          # sixth roots in terms of w = exp(2 pi i / 3)
    return out
for pat, T in found.items():
    G3 = group(T)
    G8 = group([adj(t).astype(complex) for t in T])
    print(collections.Counter(pat), "| group of the triplet:", len(G3), "| of the eight:", len(G8), "| triplet splits as", pieces(G3), "| the eight split as", pieces(G8))
    M = s * sp.eye(3)
    for m in range(4):
        M -= X[m] * sym(T[m]) + sym(T[m].conj().T) / X[m]
    P = sp.expand(M.det())
    P = sp.expand(sp.rem(sp.Poly(sp.expand(P * (X[0] * X[1] * X[2] * X[3]) ** 3), w), sp.Poly(w ** 2 + w + 1, w)).as_expr() / (X[0] * X[1] * X[2] * X[3]) ** 3)
    print("   triplet:", sp.collect(P, s))
    for m in range(4):
        print("      T%d =" % (m + 1), sym(T[m]).tolist())
