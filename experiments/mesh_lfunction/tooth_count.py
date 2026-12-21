"""Interacting QED on the two-site cell of the 4D mesh, counted in tooth numbers.

The cell (qed4d.py). Two sites along a direction d of space. Seven turns: a_j and b_j, the turns round the three
other directions j at the two sites, and h, the turn round d. The photon's gears are g_j = a_j / b_j, on the three
planes (d, j); the faces of the other three planes carry 1. The electron's equation, with c = m^2 - 4:

    P = E_A E_B - (h + 1/h) - K,     E_A = c - sum_j sig_j (a_j + 1/a_j),   E_B the same with b,
    K = 4 - sum_j s_j (g_j + 1/g_j),     s_j = sig_d sig_j   (-1 for the plane with time, +1 for the two of space)

The weight of the electron is P^8: the rotor has 8 parts at a site, D^2 - m^2 on the 16 even parts of the cell has
determinant P^8 (checked here). The weight of the photon is prod_j exp(x_j (g_j + 1/g_j)), x_j the stiffness of
plane j.

Tooth numbers. The turns b_j and h do not enter the photon's weight. Averaged over them, P^8 is a sum over whole
numbers k = (k_0, k_2, k_3), one for each gear,

    < P^8 >  =  sum_k  T_k(c) g^k,       |k_j| <= 8,    T_k a polynomial in c with whole-number coefficients.

k_j is the number of teeth by which the electron's closed walks turn gear j. The same table T serves three sums:

    the laboratory      Z = prod_j I_0(2 x_j) * sum_k T_k(c) prod_j I_{k_j}(2 x_j) / I_0(2 x_j)        (Bessel functions)
    N teeth, N >= 9     the same with the mean over the N-th roots of 1 in place of the Bessel function
    modulo p, p >= 11   the same with the Kloosterman sum  sum_g chi(x (g + 1/g)) w(g)^k  over the units modulo p

A term of P^8 has at most 8 steps along any one turn, so from 9 teeth on no walk of the electron goes all the way
round, and the table is the table of the circle. With 2, 4 or 8 teeth there are more terms (tooth_ladder.py).

Checks made here.
 1. P equals equation() of qed4d.py, and the determinant of D^2 - m^2 on the rotor's parts equals P^8.
 2. The table against the direct average over the turns b_j, h at random gears and masses, exactly, modulo a prime.
 3. The table against the direct sum over all 18^7 settings of gears with 18 teeth, at every one of the 5832 gear
    settings.

Run:  python3 tooth_count.py           (about 2 minutes)
"""
import itertools
import json
import os
import random
import time
from math import comb, factorial

import numba
import numpy as np
import sympy as sp
from scipy.signal import convolve
from scipy.special import iv

import ga
import qed4d

HERE = os.path.dirname(os.path.abspath(__file__))
SIG = qed4d.SIG
DBL = 1
J = [i for i in range(4) if i != DBL]
SJ = [SIG[j] for j in J]                          # sig_j:  +1, -1, -1
S = [SIG[DBL] * SIG[j] for j in J]                # s_j:    -1, +1, +1
R = 8                                             # the power of P
W = 2 * R + 1
C0 = 2 * SIG[DBL] + 2 * sum(SJ)                   # c = m^2 + C0
K0 = 2 + 2 * sum(S)                               # K = K0 - sum_j s_j (g_j + 1/g_j)


# ---- the table --------------------------------------------------------------------------------------------
def moment(p, q):
    """the mean over b of (g b + 1/(g b))^p (b + 1/b)^q, as coefficients of g^-8 .. g^8"""
    v = np.zeros(W, dtype=np.int64)
    if (p + q) % 2 == 0:
        for r in range(p + 1):
            t = (p + q) // 2 - r
            if 0 <= t <= q:
                v[2 * r - p + R] += comb(p, r) * comb(q, t)
    return v


def table():
    """T[cp][k0][k2][k3]: the coefficient of c^cp g^k in the mean of P^8 over the turns b_j and h"""
    M = [[moment(p, q) for q in range(R + 1)] for p in range(R + 1)]
    A = np.zeros((R + 1, 2 * R + 1, W, W, W), dtype=np.int64)          # A[i]: the mean of (E_A E_B)^i
    for i in range(R + 1):
        comps = [(i - x - y - z, x, y, z) for x in range(i + 1) for y in range(i + 1 - x) for z in range(i + 1 - x - y)]
        mult = {al: factorial(i) // (factorial(al[0]) * factorial(al[1]) * factorial(al[2]) * factorial(al[3])) for al in comps}
        for al in comps:
            for la in comps:
                if any((al[1 + k] + la[1 + k]) % 2 for k in range(3)):
                    continue
                sign = 1
                for k in range(3):
                    sign *= (-SJ[k]) ** (al[1 + k] + la[1 + k])
                v = np.multiply.outer(np.multiply.outer(M[al[1]][la[1]], M[al[2]][la[2]]), M[al[3]][la[3]])
                A[i, al[0] + la[0]] += sign * mult[al] * mult[la] * v
    negK = np.zeros((W, W, W), dtype=np.int64)
    negK[R, R, R] = -K0
    for k in range(3):
        for e in (-1, 1):
            idx = [R, R, R]
            idx[k] += e
            negK[tuple(idx)] += S[k]
    Kp = [np.zeros((W, W, W), dtype=np.int64)]
    Kp[0][R, R, R] = 1
    for m in range(R):
        Kp.append(convolve(Kp[-1], negK, mode="same", method="direct"))
    T = np.zeros((2 * R + 1, W, W, W), dtype=np.int64)
    for n in range(R // 2 + 1):
        m = R - 2 * n
        w = comb(R, 2 * n) * comb(2 * n, n)                            # the mean of (h + 1/h)^(2n)
        for i in range(m + 1):
            for cp in range(2 * i + 1):
                if A[i, cp].any():
                    T[cp] += w * comb(m, i) * convolve(A[i, cp], Kp[m - i], mode="same", method="direct")
    return T


# ---- checks -----------------------------------------------------------------------------------------------
def P_of(h, a, b, c):
    u = lambda t: t + 1 / t
    EA = c - sum(SJ[k] * u(a[k]) for k in range(3))
    EB = c - sum(SJ[k] * u(b[k]) for k in range(3))
    return EA * EB - u(h) - (K0 - sum(S[k] * u(a[k] / b[k]) for k in range(3)))


def check_equation(trials=4):
    passed = 0
    random.seed(5)
    even = [2 * x + s for x in range(16) for s in range(2) if ga.grade(x) % 2 == 0]
    for _ in range(trials):
        h, mu = qed4d.rnd(), qed4d.rnd()
        a, b = [qed4d.rnd() for _ in J], [qed4d.rnd() for _ in J]
        ref = qed4d.equation(DBL, h, dict(zip(J, a)), dict(zip(J, b)), mu)[0]
        mine = P_of(h, a, b, mu + C0)
        L, U = qed4d.two_site(DBL, h, dict(zip(J, a)), dict(zip(J, b)))
        D = qed4d.nabla(L, U)
        D2 = (D * D).extract(even, even) - mu * sp.eye(16)
        passed += bool(sp.simplify(ref - mine) == 0 and D2.det() == mine ** 8)
    print(f"   P equals equation() of qed4d.py and det(D^2 - m^2) on the rotor's 16 parts of the cell equals P^8 at "
          f"{passed} of {trials} random rational turns")
    return passed, trials


def check_exact(T, trials=5):
    """the table against the mean over b_j, h in the 17-th roots of 1 modulo a prime q = 1 mod 17 (exact: the
    powers of b_j and h in P^8 lie between -16 and 16)"""
    q = next(x for x in range(2 ** 30, 2 ** 31) if x % 17 == 1 and sp.isprime(x))
    z = next(pow(x, (q - 1) // 17, q) for x in range(2, 100) if pow(x, (q - 1) // 17, q) != 1)
    roots = np.array([pow(z, t, q) for t in range(17)], dtype=np.int64)
    inv = lambda x: pow(int(x), -1, q)
    rng = random.Random(11)
    passed = 0
    for _ in range(trials):
        g = [rng.randrange(2, q) for _ in range(3)]
        c = rng.randrange(q)
        B = np.meshgrid(roots, roots, roots, roots, indexing="ij")
        b, h = [x.ravel() for x in B[:3]], B[3].ravel()
        rinv = {int(x): inv(x) for x in roots}
        order = np.argsort(roots)
        inv_sorted = np.array([rinv[int(x)] for x in roots[order]], dtype=np.int64)
        binv = [inv_sorted[np.searchsorted(roots[order], x)] for x in b]
        hinv = inv_sorted[np.searchsorted(roots[order], h)]
        EA = np.full(len(h), c, dtype=np.int64)
        EB = np.full(len(h), c, dtype=np.int64)
        Kv = K0
        for k in range(3):
            a = b[k] * g[k] % q
            ainv = binv[k] * inv(g[k]) % q
            EA = (EA - SJ[k] * (a + ainv)) % q
            EB = (EB - SJ[k] * (b[k] + binv[k])) % q
            Kv = (Kv - S[k] * (g[k] + inv(g[k]))) % q
        Pv = (EA * EB - (h + hinv) - Kv) % q
        P8 = Pv
        for _ in range(3):
            P8 = P8 * P8 % q
        brute = int(P8.sum() % q) * pow(17 ** 4, -1, q) % q
        val = 0
        gp = [[pow(g[k], e, q) if e >= 0 else pow(inv(g[k]), -e, q) for e in range(-R, R + 1)] for k in range(3)]
        for cp, k0, k2, k3 in zip(*np.nonzero(T)):
            val += int(T[cp, k0, k2, k3]) * pow(c, int(cp), q) * gp[0][k0] * gp[1][k2] * gp[2][k3]
        passed += brute == val % q
    print(f"   the table equals the direct mean over the turns b_j and h at {passed} of {trials} random gears and masses, "
          f"exactly, modulo {q}")
    return passed, trials


@numba.njit(parallel=True, cache=True)
def gear_sums(N, c, sj, s, k0):
    """G[t0][t2][t3] = the sum over b_j, h in the N-th roots of 1 of P^8, at the gears g_j = exp(2 pi i t_j / N)"""
    u = np.array([2 * np.cos(2 * np.pi * t / N) for t in range(N)])
    G = np.zeros((N, N, N))
    for t0 in numba.prange(N):
        for t2 in range(N):
            for t3 in range(N):
                Kv = k0 - s[0] * u[t0] - s[1] * u[t2] - s[2] * u[t3]
                tot = 0.0
                for b0 in range(N):
                    for b2 in range(N):
                        for b3 in range(N):
                            EA = c - sj[0] * u[(b0 + t0) % N] - sj[1] * u[(b2 + t2) % N] - sj[2] * u[(b3 + t3) % N]
                            EB = c - sj[0] * u[b0] - sj[1] * u[b2] - sj[2] * u[b3]
                            base = EA * EB - Kv
                            for hh in range(N):
                                p = base - u[hh]
                                p2 = p * p
                                p4 = p2 * p2
                                tot += p4 * p4
                G[t0, t2, t3] = tot
    return G


def from_table(T, c, N):
    """sum_k T_k(c) exp(2 pi i k.t / N) at every gear setting t of N teeth"""
    Tc = sum(T[cp].astype(float) * c ** cp for cp in range(T.shape[0]))
    e = np.exp(2j * np.pi * np.outer(np.arange(-R, R + 1), np.arange(N)) / N)
    return np.einsum("abc,ax,by,cz->xyz", Tc, e, e, e).real


# ---- the three sums ------------------------------------------------------------------------------------------
def lab(T, c, x):
    """Z / prod I_0 and the mean of (g_j + 1/g_j)/2 for each plane, with the electron"""
    Tc = sum(T[cp].astype(float) * c ** cp for cp in range(T.shape[0]))
    ks = np.arange(-R, R + 1)
    r = [iv(ks, 2 * x[k]) / iv(0, 2 * x[k]) for k in range(3)]
    r1 = [(iv(ks + 1, 2 * x[k]) + iv(ks - 1, 2 * x[k])) / (2 * iv(0, 2 * x[k])) for k in range(3)]
    Z = np.einsum("abc,a,b,c->", Tc, r[0], r[1], r[2])
    mean = [np.einsum("abc,a,b,c->", Tc, *[r1[k] if k == j else r[k] for k in range(3)]) / Z for j in range(3)]
    return Z, mean


def kloosterman(T, c, x, p):
    """the same sum with the Kloosterman weight: gears are the units modulo p, w(g) the root of 1 of g"""
    N = p - 1
    r = sp.primitive_root(p)
    v = np.array([(pow(r, t, p) + pow(r, -t, p)) % p for t in range(N)])
    Tc = sum(T[cp].astype(float) * c ** cp for cp in range(T.shape[0]))
    ks = np.arange(-R, R + 1)
    Kl = [np.array([np.sum(np.exp(2j * np.pi * (x[j] * v % p) / p) * np.exp(2j * np.pi * k * np.arange(N) / N)) for k in ks])
          for j in range(3)]
    return np.einsum("abc,a,b,c->", Tc, Kl[0], Kl[1], Kl[2]), v


def main():
    result = {}
    print("1. the electron's weight")
    result["equation"] = check_equation()
    t = time.time()
    T = table()
    cls = {tuple(sorted(map(abs, (k0 - R, k2 - R, k3 - R)))) for _, k0, k2, k3 in zip(*np.nonzero(T))}
    nz = len({(k0, k2, k3) for _, k0, k2, k3 in zip(*np.nonzero(T))})
    print(f"2. the table of tooth numbers ({time.time() - t:.0f} s): {nz} of {W ** 3} tooth numbers k carry a term; "
          f"largest tooth number {max(max(k) for k in cls)}; sum of all coefficients at c = 0: {int(T[0].sum())}")
    c = sp.Symbol("c")
    T0 = sp.Poly(sum(int(T[cp, R, R, R]) * c ** cp for cp in range(2 * R + 1)), c)
    print(f"   the term without gears, T_0(c) = {T0.as_expr()}")
    lead = {J[k]: int(T[2 * R - 2][tuple(R + (1 if i == k else 0) for i in range(3))]) for k in range(3)}
    print(f"   the first terms with a gear, the coefficient of c^14 (g_j + 1/g_j): {lead}  (key: the direction j of the plane (d, j))")
    sym = all(np.array_equal(T, np.flip(T, axis=ax)) for ax in (1, 2, 3)) and np.array_equal(T, T.transpose(0, 1, 3, 2))
    print(f"   unchanged under g_j -> 1/g_j and under the swap of the two planes of space: {sym}")
    result["table"] = dict(carrying=nz, largest=max(max(k) for k in cls), T0=str(T0.as_expr()), lead=lead, symmetric=bool(sym))
    print("3. checks of the table")
    result["exact"] = check_exact(T)
    cval, N = -3.0, 18
    t = time.time()
    G = gear_sums(N, cval, np.array(SJ, dtype=np.float64), np.array(S, dtype=np.float64), float(K0)) / N ** 4
    F = from_table(T, cval, N)
    err = float(np.abs(G - F).max() / np.abs(G).max())
    print(f"   18 teeth, m^2 = 1: the table against the direct sum over all 18^7 settings, at each of the {N ** 3} gear "
          f"settings: largest difference {err:.1e} of the largest value  ({time.time() - t:.0f} s)")
    result["direct18"] = err
    print("4. the three sums at m^2 = 1 (c = -3), every plane with stiffness x = 1")
    x = [1.0, 1.0, 1.0]
    Z, mean = lab(T, cval, x)
    free = iv(1, 2.0) / iv(0, 2.0)
    wts = np.exp(2 * np.cos(2 * np.pi * np.arange(N) / N))
    Wt = np.einsum("a,b,c->abc", wts, wts, wts)
    cosv = np.cos(2 * np.pi * np.arange(N) / N)
    direct = [float(np.einsum("abc,abc->", G * Wt, np.einsum("a,b,c->abc", *[cosv if k == j else np.ones(N) for k in range(3)]))
                    / np.sum(G * Wt)) for j in range(3)]
    print(f"   laboratory: the mean gear (g + 1/g)/2 without the electron is I_1(2)/I_0(2) = {free:.10f}")
    for k in range(3):
        kind = "time and d" if SJ[k] == 1 else "space and d"
        print(f"      with the electron, plane of {kind}: {mean[k]:.10f}   (direct sum over 18 teeth: {direct[k]:.10f})")
    result["lab"] = dict(free=float(free), mean=[float(m) for m in mean], direct=direct, Z_over_I0=float(Z))
    p = 19
    Zk, v = kloosterman(T, cval, [1, 1, 1], p)
    chi = np.exp(2j * np.pi * v / p)
    Zd = np.einsum("abc,a,b,c->", G, chi, chi, chi)
    print(f"   modulo {p} (18 teeth, Kloosterman weight): from the table {Zk:.6f}, direct sum over the units {Zd:.6f}, "
          f"difference {abs(Zk - Zd) / abs(Zd):.1e}")
    result["mod19"] = dict(table=[Zk.real, Zk.imag], direct=[Zd.real, Zd.imag])
    np.save(os.path.join(HERE, "tooth_count_table.npy"), T)
    json.dump(result, open(os.path.join(HERE, "tooth_count.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
