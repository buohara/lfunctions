"""The mean of log P over the electron's step factors, with and without a gear, against values of L-functions.

On the infinite mesh the electron's weight in a fixed gear is exp(sites x 4 x mean of log P), where P is the equation
of the cell and the mean runs over the electron's step factors (a torus). The mean of log P over a torus is the
Mahler measure of P. The question: is it a value of the L-function that the count modulo p gives for P = 0?

The equation, on the cell of two sites of the 4D mesh with all four directions of the same sign (from qed4d.py with
SIG = (1, 1, 1, 1) and mu = m^2 on the positive side):

    P = (m^2 + K_A)(m^2 + K_B) - (h + 1/h + 2) - sum_j (2 - g_j - 1/g_j),     K_A = 2 + sum_j (2 - a_j - 1/a_j)

and det(D + m) on the 32 parts of the cell is P^8, so log det(D + m) per site is 4 log P.

A gear g = exp(i phi) on the plane (d, 1), with the electron's step factors exp(i p):

    P = W^2 - 4 W cos(phi/2) cos p_1 + 2 cos 2p_1 - 2 cos 2p_d - 4 + 4 cos phi,     W = m^2 + 8 - 2 cos p_2 - 2 cos p_3
    phi = 0:    P = (W - 2 cos p_1)^2 - 4 cos^2 p_d                 two copies of the free mesh
    phi = pi:   P = W^2 - 8 - (y + 1/y) - (z + 1/z)                 a square net at energy W^2 - 8, in the gear's plane

Checks made here.
 1. P^8 = det(D + m) on the cell, at random turns.
 2. By hand, on the square net (a material's net, Hofstadter's): with 2 teeth on every face the equation is
    E^2 - 4 - X - 1/X - Y - 1/Y, the flat net at energy k = E^2 - 4. At E = 3 this is k = 5, the curve 15.a.
 3. The flat 4D mesh: the mean of ln k^2 against the slope of 6.4.a.a (lattice_slopes.py), again.
 4. The 4D mesh with a gear of 2 teeth: the mean to 40 digits, and a search for a relation with the flat numbers.
 5. The curvature of the mean in phi against the vacuum polarization at wavelength 2 (vacuum_polarization.py).

Run:  python3 mahler_check.py           (about 1 minute)
"""
import json
import os

import cypari
import mpmath as mp
import numpy as np

import vacuum_polarization as vp

HERE = os.path.dirname(os.path.abspath(__file__))
pari = cypari.pari
pari.allocatemem(10 ** 9)
pari.set_real_precision(60)


def val(cmd):
    return mp.mpf(str(pari(cmd)))


# ---- 1. the equation against the determinant ------------------------------------------------------------------------
def P_of(m2, a, b, h):
    """a, b: the turns on the edges of directions 1, 2, 3 at the two sites; h: the turn round the cell"""
    KA = 2 + sum(2 - x - 1 / x for x in a)
    KB = 2 + sum(2 - x - 1 / x for x in b)
    return (m2 + KA) * (m2 + KB) - (h + 1 / h + 2) - sum(2 - x / y - y / x for x, y in zip(a, b))


def det_cell(m, a, b, h):
    T = [np.array([[0, 1], [h, 0]], dtype=complex)] + [np.diag([x, y]).astype(complex) for x, y in zip(a, b)]
    D = np.zeros((32, 32), dtype=complex)
    for i in range(4):
        D += np.kron(vp.Wg[i], T[i] - np.eye(2)) + np.kron(vp.Cg[i], np.eye(2) - T[i].conj().T)
    return np.linalg.det(D + m * np.eye(32))


def check_equation(trials=4, seed=3):
    rng = np.random.default_rng(seed)
    ok = 0
    for _ in range(trials):
        a, b = np.exp(1j * rng.uniform(0, 6.28, 3)), np.exp(1j * rng.uniform(0, 6.28, 3))
        h, m = np.exp(1j * rng.uniform(0, 6.28)), rng.uniform(0.3, 1.5)
        d, P = det_cell(m, a, b, h), P_of(m * m, a, b, h)
        ok += abs(d - P ** 8) < 1e-9 * abs(d) and abs(P.imag) < 1e-12
    return ok, trials


# ---- the mean of log P over the electron's step factors ------------------------------------------------------------
def mean_log(phi, m2, n=96):
    """mean of log P over p_1, p_2, p_3, p_d for the gear exp(i phi) on the plane (d, 1); the mean over p_d is exact"""
    p = 2 * np.pi * (np.arange(n) + 0.5) / n
    p1, p2, p3 = np.meshgrid(p, p, p, indexing="ij")
    a = [np.exp(1j * (p1 + phi / 2)), np.exp(1j * p2), np.exp(1j * p3)]
    b = [np.exp(1j * (p1 - phi / 2)), np.exp(1j * p2), np.exp(1j * p3)]
    Y = (P_of(m2, a, b, 1j) ).real                                   # h + 1/h = 0 at h = i, so Y is P without the h term
    assert Y.min() > 2
    return float(np.mean(np.arccosh(Y / 2)))


def m2_net(X):
    """mean of log(X - x - 1/x - y - 1/y) for X > 4, by the series  log X - sum_n C(2n, n)^2 X^(-2n) / (2n)"""
    X = mp.mpf(X)
    q, term, tot, n = 1 / (X * X), mp.mpf(1), mp.mpf(0), 0
    while True:
        n += 1
        term *= mp.mpf((2 * n) * (2 * n - 1)) ** 2 / mp.mpf(n) ** 4 * q
        add = term / (2 * n)
        tot += add
        if add < mp.mpf(10) ** (-mp.mp.dps - 3):
            return mp.log(X) - tot


def gear_two_teeth(n):
    """mean of log P for 2 teeth at m = 0: the mean over p_2, p_3 of m2_net(W^2 - 8), trapezoid rule with n points"""
    c = [mp.cos(2 * mp.pi * i / n) for i in range(n // 2 + 1)]
    mult = lambda i: 1 if i in (0, n // 2) else 2
    tot = mp.mpf(0)
    for i in range(n // 2 + 1):
        for j in range(i, n // 2 + 1):
            W = 8 - 2 * c[i] - 2 * c[j]
            tot += mult(i) * mult(j) * (1 if i == j else 2) * m2_net(W * W - 8)
    return tot / (n * n)


def main():
    out = {}
    ok, tr = check_equation()
    print(f"1. det(D + m) on the 32 parts of the cell equals P^8: {ok} of {tr} random settings")
    out["equation"] = [int(ok), tr]

    mp.mp.dps = 45
    print("2. by hand, the square net with 2 teeth on every face")
    rng = np.random.default_rng(5)
    okn = 0
    for _ in range(4):
        E, px, py = rng.uniform(3, 5), rng.uniform(0, 6.28), rng.uniform(0, 6.28)
        Tx = np.array([[0, 1], [np.exp(2j * px), 0]])
        Ty = np.diag([np.exp(1j * py), -np.exp(1j * py)])
        d = np.linalg.det(E * np.eye(2) - Tx - Tx.conj().T - Ty - Ty.conj().T)
        okn += abs(d - (E * E - 4 - 2 * np.cos(2 * px) - 2 * np.cos(2 * py))) < 1e-12
    print(f"   the equation of its cell of two sites is E^2 - 4 - X - 1/X - Y - 1/Y: {okn} of 4 random settings")
    pari("E15 = ellinit([0, 17, 0, 16, 0])")                         # y^2 = x^3 + (k^2 - 8) x^2 + 16 x at k = 5
    cond, lab = int(pari("ellglobalred(E15)[1]")), "15.a"             # conductor 15 has one class of curves
    slope = val("lfun(E15, 0, 1)")
    mk = m2_net(5)
    ratio = mk / slope
    print(f"   at E = 3 it is the flat net at k = 5, the curve {lab} of conductor {cond}")
    print(f"   mean of log P = {mp.nstr(mk, 30)};  L'(15.a, 0) = {mp.nstr(slope, 30)};  ratio {mp.nstr(ratio, 30)}")
    cnt = []
    for p in (7, 11, 13, 17, 19, 23, 29, 31):
        inv = [0] + [pow(x, -1, p) for x in range(1, p)]
        N = sum(1 for x in range(1, p) for y in range(1, p) if (x + inv[x] + y + inv[y] - 5) % p == 0)
        cnt.append((p, N, p - 3 - N, int(pari(f"ellap(E15, {p})"))))
    good = sum(1 for _, _, a, b in cnt if a == b)
    print(f"   count modulo p: p - 3 - (number of solutions) equals the number a_p of 15.a at {good} of {len(cnt)} primes: "
          + ", ".join(f"{p}: {a}" for p, _, a, _ in cnt))
    out["square_net"] = dict(curve=lab, conductor=cond, mean=mp.nstr(mk, 40), slope=mp.nstr(slope, 40), ratio=mp.nstr(ratio, 30),
                             counts=cnt)

    print("3. the flat 4D mesh")
    lnk2 = mp.quad(lambda s: (mp.exp(-s) - vp.F(0, s) ** 4) / s, [0, mp.mpf(1) / 4, 1, 4, 16, 64, 256, 1024, 4096, mp.inf])
    pari("mf = mfinit([6, 4], 0); f = mfeigenbasis(mf)[1]; L = lfunmf(mf, f)")
    d0 = val("lfun(L, 0, 1)")
    rhs = 12 * d0 + mp.mpf(14) / 3 * mp.zeta(3) / mp.pi ** 2
    print(f"   mean of ln k^2 = {mp.nstr(lnk2, 30)};  12 L'(6.4.a.a, 0) + (14/3) zeta(3)/pi^2 = {mp.nstr(rhs, 30)};  "
          f"difference {mp.nstr(abs(lnk2 - rhs), 3)}")
    print(f"   the mean of log P at phi = 0 is twice this, and the electron's log det(D + m) per site is 8 times this")
    out["flat"] = dict(lnk2=mp.nstr(lnk2, 40), rhs=mp.nstr(rhs, 40), difference=mp.nstr(abs(lnk2 - rhs), 3))

    print("4. the 4D mesh with a gear of 2 teeth on the plane (d, 1), m = 0")
    g96, g128 = gear_two_teeth(96), gear_two_teeth(128)
    print(f"   mean of log P = {mp.nstr(g128, 40)}   (96 against 128 points: difference {mp.nstr(abs(g96 - g128), 3)})")
    num = mean_log(np.pi, 0.0, 64)
    print(f"   the same from the equation on a grid of 64^3: {num:.12f}")
    print(f"   flat: {mp.nstr(2 * lnk2, 20)};  gear minus flat: {mp.nstr(g128 - 2 * lnk2, 20)};  "
          f"change of the electron's free energy per site, -4 times this: {mp.nstr(-4 * (g128 - 2 * lnk2), 12)}")
    pari("E24 = ellinit([0, -1, 0, -4, 4])")
    basis = [("gear", g128), ("1", mp.mpf(1)), ("ln 2", mp.log(2)), ("ln 3", mp.log(3)), ("L'(6.4.a.a,0)", d0),
             ("L'(6.4.a.a,-1)", val("lfun(L, -1, 1)")), ("zeta(3)/pi^2", mp.zeta(3) / mp.pi ** 2),
             ("L(6.4.a.a,2)/pi^2", val("lfun(L, 2)") / mp.pi ** 2), ("Catalan/pi", mp.catalan / mp.pi),
             ("L'(24.a,0)", val("lfun(E24, 0, 1)")), ("L'(15.a,0)", slope)]
    rels = {}
    for size, bound in ((5, 10 ** 5), (7, 10 ** 4), (9, 2000), (11, 500)):    # bounds kept under 36 digits in all
        rel = mp.pslq([b for _, b in basis[:size]], maxcoeff=bound, maxsteps=10 ** 6, tol=mp.mpf(10) ** -36)
        rels[size] = rel
        print(f"   a relation among the first {size} of {[n for n, _ in basis]}, coefficients up to {bound}: {rel}")
    out["gear"] = dict(mean=mp.nstr(g128, 40), convergence=mp.nstr(abs(g96 - g128), 3), grid=num,
                       minus_flat=mp.nstr(g128 - 2 * lnk2, 30), relations={str(k): v for k, v in rels.items()})

    print("5. the mean of log P along the gear angle, m^2 = 1, and its curvature at phi = 0")
    m0 = mean_log(0.0, 1.0)
    rows = []
    for N in (2, 3, 4, 6, 8, 16):
        v = mean_log(2 * np.pi / N, 1.0)
        rows.append((N, v, v - m0))
        print(f"   {N:>2d} teeth: mean of log P = {v:.10f}, minus flat {v - m0:+.10f}")
    e = 0.05
    curv = (-mean_log(2 * e, 1.0) + 16 * mean_log(e, 1.0) - 30 * m0 + 16 * mean_log(e, 1.0) - mean_log(2 * e, 1.0)) / (12 * e * e)
    ref = float(vp.dbeta(2, 1.0)[0])
    print(f"   the gear costs 2 - 2 cos(phi) per site, so the electron adds -2 x curvature to beta: {-2 * curv:.8f};  "
          f"the vacuum polarization at wavelength 2, m^2 = 1: {ref:.8f}")
    out["angle"] = dict(flat=m0, rows=rows, curvature=curv, vacuum_polarization=ref)
    json.dump(out, open(os.path.join(HERE, "mahler_check.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
