"""The face-gear settings of one photon wavelength that admit a rotor solution, counted modulo p.

The gear form. The steps do not commute: T_mu T_nu = F_mu,nu T_nu T_mu, with the photon F a gear on every face.
One photon wavelength: F repeats after two steps along one direction d (here a direction of space). The faces of
the three planes (d, j) carry g_j at one site and 1/g_j at the next; the faces of the other three planes carry 1.
The closing condition on cubes holds for every (g_1, g_2, g_3). A face-gear setting is the triple g.

The electron is the rotor psi: 8 parts at a site, on the vertex, the six faces and the hypervolume. Its equation
is D^2 psi = m^2 psi, D = sum_mu wedge_mu (T_mu - 1) + contract_mu (1 - 1/T_mu)   (nabla of qed4d.py).

The equation in face gears (the two-site equation of qed4d.py, with b_j = a_j / g_j):

    (m^2 - S(a)) (m^2 - S(a/g))  =  (h + 1/h + 2)  +  sum_j sig_d sig_j (2 - g_j - 1/g_j)
    S(a) = sum_j sig_j (a_j + 1/a_j - 2) - 2 sig_d

a_j is the electron's step factor along j at the first site (T_j there), and h is its factor for two steps along
d (T_d^2 = h). The last sum holds the face gears alone.

The count. For a setting g in (F_p^*)^3, n(g) is the number of step factors (a_1, a_2, a_3, h) in (F_p^*)^4 for
which the equation holds. The setting admits a rotor solution when n(g) > 0. For fixed g and a the equation reads
h + 1/h = c, which has 1 + chi(c^2 - 4) solutions (chi the quadratic character, chi(0) = 0).

Checks made here.
 1. The array D built here modulo p equals nabla of qed4d.py at random settings.
 2. At p = 3, 5, 7 and every setting of all seven gears: D^2 - m^2 on the 16 even parts of the cell (8 a site) has
    a kernel exactly when the equation holds, and the kernel then has 8 dimensions.
 3. At p = 3, 5, 7 the count with chi equals the count over all seven gears; at p = 3, 5 also with equation() of
    qed4d.py.

Teeth. The units modulo p are the settings of a gear with p - 1 teeth. A gear with N teeth, N a divisor of p - 1,
is the subgroup of N-th roots of 1. The count is also given with the face gears kept to N teeth.

Run:  python3 gear_count.py           (about 1 minute)
"""
import itertools
import json
import os
import random
import time

import numba
import numpy as np
import sympy as sp

import ga
import qed4d

HERE = os.path.dirname(os.path.abspath(__file__))
SIG = qed4d.SIG
DBL = 1                                             # the direction of the photon wavelength (space)
J = [i for i in range(4) if i != DBL]
MU = 1                                              # m^2
PRIMES = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
EVEN = [2 * a + s for a in range(16) for s in range(2) if ga.grade(a) % 2 == 0]
W = [np.array(ga.wedge(4, i, SIG).tolist(), dtype=np.int64) for i in range(4)]
C = [np.array(ga.contract(4, i, SIG).tolist(), dtype=np.int64) for i in range(4)]


def b_of(a, g, p):
    return {j: a[j] * pow(g[j], -1, p) % p for j in J}


# ---- the derivative modulo p, for many settings at once -------------------------------------------------------
def nabla_mod(p, h, a, b):
    """h: array (n,), a and b: arrays (n, 3). Returns D modulo p, shape (n, 32, 32), index = 2 * part + site."""
    n = len(h)
    inv = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)
    D = np.zeros((n, 32, 32), dtype=np.int64)
    one = np.eye(2, dtype=np.int64)
    for i in range(4):
        T, Ti = np.zeros((n, 2, 2), dtype=np.int64), np.zeros((n, 2, 2), dtype=np.int64)
        if i == DBL:
            T[:, 0, 1], T[:, 1, 0] = 1, h
            Ti[:, 1, 0], Ti[:, 0, 1] = 1, inv[h]
        else:
            k = J.index(i)
            T[:, 0, 0], T[:, 1, 1] = a[:, k], b[:, k]
            Ti[:, 0, 0], Ti[:, 1, 1] = inv[a[:, k]], inv[b[:, k]]
        D += np.einsum("ab,nst->nasbt", W[i], T - one).reshape(n, 32, 32)
        D += np.einsum("ab,nst->nasbt", C[i], one - Ti).reshape(n, 32, 32)
    return D % p


@numba.njit(cache=True)
def ranks(M, p):
    n, d = M.shape[0], M.shape[1]
    out = np.zeros(n, dtype=np.int64)
    for t in range(n):
        A = M[t].copy()
        r = 0
        for c in range(d):
            piv = -1
            for i in range(r, d):
                if A[i, c] % p:
                    piv = i
                    break
            if piv < 0:
                continue
            for k in range(d):
                A[r, k], A[piv, k] = A[piv, k], A[r, k]
            x = A[r, c] % p
            ix = 1
            for _ in range(p - 2):
                ix = ix * x % p
            for k in range(d):
                A[r, k] = A[r, k] * ix % p
            for i in range(d):
                if i != r and A[i, c] % p:
                    f = A[i, c]
                    for k in range(d):
                        A[i, k] = (A[i, k] - f * A[r, k]) % p
            r += 1
        out[t] = r
    return out


def equation_mod(p, h, a, b):
    """the two-site equation of qed4d.py at mu = MU, modulo p, for arrays of settings; 0 where it holds"""
    inv = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)
    u = lambda t: t + inv[t]
    SA = sum(SIG[j] * (u(a[:, k]) - 2) for k, j in enumerate(J)) - 2 * SIG[DBL]
    SB = sum(SIG[j] * (u(b[:, k]) - 2) for k, j in enumerate(J)) - 2 * SIG[DBL]
    Q = sum(SIG[DBL] * SIG[j] * (2 - a[:, k] * inv[b[:, k]] - b[:, k] * inv[a[:, k]]) for k, j in enumerate(J))
    return ((MU - SA) * (MU - SB) - (u(h) + 2) - Q) % p


def check_nabla(trials=6):
    passed = 0
    random.seed(3)
    for p in (5, 7, 11, 13, 17, 19)[:trials]:
        h = random.randrange(1, p)
        a = {j: random.randrange(1, p) for j in J}
        b = {j: random.randrange(1, p) for j in J}
        L, U = qed4d.two_site(DBL, sp.Integer(h), {j: sp.Integer(a[j]) for j in J}, {j: sp.Integer(b[j]) for j in J})
        D = qed4d.nabla(L, U)
        ref = np.array([[int(sp.Rational(v).p) * pow(int(sp.Rational(v).q), -1, p) % p for v in row] for row in D.tolist()])
        mine = nabla_mod(p, np.array([h]), np.array([[a[j] for j in J]]), np.array([[b[j] for j in J]]))[0]
        passed += bool((ref == mine).all())
    print(f"   the derivative built here modulo p equals nabla of qed4d.py at {passed} of {trials} random settings")
    return passed, trials


def check_rotor(p):
    """every setting of the seven gears: a rotor solution of D^2 psi = m^2 psi against the equation"""
    units = np.arange(1, p)
    grid = np.array(list(itertools.product(units, repeat=7)), dtype=np.int64)      # g1 g2 g3 a1 a2 a3 h
    inv = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)
    g, a, h = grid[:, :3], grid[:, 3:6], grid[:, 6]
    b = a * inv[g] % p
    holds = equation_mod(p, h, a, b) == 0
    agree, dims = 0, set()
    for lo in range(0, len(grid), 20000):
        sl = slice(lo, lo + 20000)
        D = nabla_mod(p, h[sl], a[sl], b[sl])
        D2 = np.matmul(D, D) % p
        odd = [k for k in range(32) if k not in EVEN]
        assert not D2[:, EVEN][:, :, odd].any()                 # D^2 keeps the rotor's parts among themselves
        M = (D2[:, EVEN][:, :, EVEN] - MU * np.eye(16, dtype=np.int64)) % p
        r = ranks(np.ascontiguousarray(M), p)
        agree += int(((r < 16) == holds[sl]).sum())
        dims |= set((16 - r[r < 16]).tolist())
    # the same count with qed4d.equation, as rational numbers reduced modulo p
    ref = 0
    if p <= 5:
        for row in grid:
            gg, aa, hh = dict(zip(J, row[:3])), dict(zip(J, row[3:6])), int(row[6])
            bb = b_of({j: int(aa[j]) for j in J}, {j: int(gg[j]) for j in J}, p)
            v = sp.Rational(qed4d.equation(DBL, sp.Integer(hh), {j: sp.Integer(int(aa[j])) for j in J},
                                           {j: sp.Integer(bb[j]) for j in J}, sp.Integer(MU))[0])
            ref += (int(v.p) * pow(int(v.q), -1, p)) % p == 0
    print(f"   p = {p}: {len(grid)} settings of the seven gears; the rotor has a solution exactly where the equation "
          f"holds at {agree} of {len(grid)}; the equation holds at {int(holds.sum())}"
          + (f" (equation() of qed4d.py: {ref})" if p <= 5 else "") + f"; dimensions of the solution space on the cell: {sorted(dims)}")
    return dict(settings=len(grid), agree=agree, holds=int(holds.sum()), qed4d=ref if p <= 5 else None, dims=sorted(dims))


# ---- the count ----------------------------------------------------------------------------------------------
@numba.njit(parallel=True, cache=True)
def count(p, mu, sigJ, sigd):
    """n(g) for every face-gear setting g in (F_p^*)^3: the number of (a, h) on the equation"""
    inv = np.zeros(p, dtype=np.int64)
    for x in range(1, p):
        y = 1
        for _ in range(p - 2):
            y = y * x % p
        inv[x] = y
    chi = -np.ones(p, dtype=np.int64)
    chi[0] = 0
    for x in range(1, p):
        chi[x * x % p] = 1
    q = p - 1
    out = np.zeros((q, q, q), dtype=np.int64)
    for i1 in numba.prange(q):
        g1 = i1 + 1
        for g2 in range(1, p):
            for g3 in range(1, p):
                Q = sigd * (sigJ[0] * (2 - g1 - inv[g1]) + sigJ[1] * (2 - g2 - inv[g2]) + sigJ[2] * (2 - g3 - inv[g3]))
                n = 0
                for a1 in range(1, p):
                    b1 = a1 * inv[g1] % p
                    for a2 in range(1, p):
                        b2 = a2 * inv[g2] % p
                        for a3 in range(1, p):
                            b3 = a3 * inv[g3] % p
                            SA = sigJ[0] * (a1 + inv[a1] - 2) + sigJ[1] * (a2 + inv[a2] - 2) + sigJ[2] * (a3 + inv[a3] - 2) - 2 * sigd
                            SB = sigJ[0] * (b1 + inv[b1] - 2) + sigJ[1] * (b2 + inv[b2] - 2) + sigJ[2] * (b3 + inv[b3] - 2) - 2 * sigd
                            c = ((mu - SA) * (mu - SB) - 2 - Q) % p
                            n += 1 + chi[(c * c - 4) % p]
                out[i1, g2 - 1, g3 - 1] = n
    return out


def main():
    result = dict(mu=MU, doubled=DBL, checks={}, primes={})
    print("1. checks")
    result["checks"]["nabla"] = check_nabla()
    for p in (3, 5, 7):
        result["checks"][str(p)] = check_rotor(p)
    print(f"2. the count at m^2 = {MU}, the photon wavelength along a direction of space")
    sigJ = np.array([SIG[j] for j in J], dtype=np.int64)
    for p in PRIMES:
        t = time.time()
        n = count(p, MU, sigJ, SIG[DBL])
        total, free = int(n.sum()), int(n[0, 0, 0])
        if str(p) in result["checks"]:
            assert total == result["checks"][str(p)]["holds"]
        row = dict(settings=(p - 1) ** 3, admit=int((n > 0).sum()), total=total, no_photon=free,
                   least=int(n.min()), most=int(n.max()), excess=round(total - (p - 1) ** 7 / p))
        # the same count with the face gears kept to N teeth: g_j an N-th root of 1, N a divisor of p - 1
        row["teeth"] = {}
        for N in [d for d in range(1, p) if (p - 1) % d == 0]:
            k = [x - 1 for x in range(1, p) if pow(x, N, p) == 1]
            sub = n[np.ix_(k, k, k)]
            row["teeth"][str(N)] = dict(settings=N ** 3, admit=int((sub > 0).sum()), total=int(sub.sum()),
                                        least=int(sub.min()), most=int(sub.max()))
        result["primes"][str(p)] = row
        print(f"   p = {p}: {row['admit']} of {row['settings']} settings admit a rotor solution; step factors on the "
              f"equation per setting: {row['least']} to {row['most']} (no photon: {free}); total {total} = (p-1)^7/p "
              f"{row['excess']:+d}  ({time.time() - t:.1f} s)", flush=True)
    print("3. the face gears kept to N teeth (N-th roots of 1 modulo p), the electron's step factors free")
    for p, ell in ((17, 2), (19, 3), (29, 2), (31, 5)):
        for N, v in result["primes"][str(p)]["teeth"].items():
            if ell ** round(np.log(int(N)) / np.log(ell)) == int(N):
                print(f"   p = {p}, {N} teeth: {v['admit']} of {v['settings']} settings admit a rotor solution; per setting "
                      f"{v['least']} to {v['most']}, mean {v['total'] / v['settings']:.1f}  (a general hypersurface: {(p - 1) ** 4 / p:.1f})")
    json.dump(result, open(os.path.join(HERE, "gear_count.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
