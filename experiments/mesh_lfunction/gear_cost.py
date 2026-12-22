"""A guess for the number in front of the mass gap, and its test on the mesh: the cost of a uniform gear of N teeth.

The guess. A uniform gear of field B on one plane is unstable for the gluons (su3_stencil.py). To first order in g^2
its cost has a lowest point at a field B*, and the guess is that the gap is the square root of B*.

By hand, in the continuum (imported as a guide; the levels are (2 n + 1 + 2 s) B + k^2 with s = +1, -1, summed with the
zeta function, and the gluon has 4 - 2 epsilon parts in the MS-bar scheme). For SU(2):

    cost(B) = (11 B^2 / (48 pi^2)) [ln(B / Lambda^2) - K],      K = 12/11 + (2/11) ln 2 + (12/11) zeta'(-1)

    B* = Lambda^2 exp(K - 1/2) = Lambda^2 2^(2/11) e^(15/22) / A^(12/11),     A = Glaisher's constant, ln A = 1/12 - zeta'(-1)

with Lambda the scale of the MS-bar scheme. For SU(3) the roots of charge 1, 1/2, 1/2 give one more factor 2^(1/3).

The test on the mesh. With the scale of the mesh, Lambda_MS-bar / Lambda_mesh = 19.8231594623 for SU(2)
(asymptotic_freedom.py), the same cost on the mesh must be, for a gear of angle phi = 4 pi / N on the charged gluon,

    Gamma_1(phi) = (11 phi^2 / (48 pi^2)) [ln(phi) - K_mesh],     K_mesh = K + 2 ln(19.8231594623)        (prediction)

The mesh side. Gamma_1 = (1/2) log |det(H + G G^T)| - log |det(G^T G)| per site, with H the second-order cost of
su3_stencil.py and G the changes of frame. The directions 2 and 3 carry no gear, so every level is e_j + k_2^2 + k_3^2
with e_j a level of the plane of the gear, and the mean of the logarithm over k_2, k_3 is the mean of log |P| of the
square net at energy 4 + e_j:

    Gamma_1 = (1 / N) sum over the levels e_j of the gear of  m(4 + e_j),     m(k) = mean of log |k - x - 1/x - y - 1/y|

The unstable level enters with |.|; its imaginary part is left out, as in the continuum formula.

Run:  python3 gear_cost.py            (about 2 minutes)
"""
import json
import os

import mpmath as mp
import numpy as np

import asymptotic_freedom as af

HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 30
NODES, WEIGHTS = np.polynomial.legendre.leggauss(600)


def square_net(e):
    """m(4 + e) for an array of real e > -4: (1/pi) int_0^pi arccosh(|4 + e - 2 cos p| / 2) dp where the argument is above 1"""
    e = np.atleast_1d(np.asarray(e, dtype=float))
    pk = np.where(e < 0, np.arccos(np.clip((2 + e) / 2, -1, 1)), 0.0)          # below p_k the inner mean is 0
    tmax = np.sqrt(np.pi - pk)
    t = 0.5 * tmax[:, None] * (NODES[None, :] + 1)                              # p = p_k + t^2 takes the square root out
    p = pk[:, None] + t * t
    c = np.maximum(np.abs(4 + e[:, None] - 2 * np.cos(p)) / 2, 1.0)
    return (np.arccosh(c) * 2 * t * WEIGHTS[None, :]).sum(axis=1) * 0.5 * tmax / np.pi


def square_net_exact(k):
    """the same from the two hypergeometric forms (quoted from memory, checked here against the integral)"""
    k = mp.mpf(k)
    if k >= 4:
        return mp.log(k) - 2 / k ** 2 * mp.hyper([1, 1, mp.mpf(3) / 2, mp.mpf(3) / 2], [2, 2, 2], 16 / k ** 2)
    return k / 4 * mp.hyper([mp.mpf(1) / 2] * 3, [1, mp.mpf(3) / 2], k ** 2 / 16)


def flat_mesh():
    """the mean of log(8 - sum of the four u) on the flat 4D mesh"""
    f = lambda t: (mp.exp(-t) - (mp.exp(-2 * t) * mp.besseli(0, 2 * t)) ** 4) / t
    T = mp.mpf(4096)
    return mp.quad(f, [0, 1, 4, 16, 64, 256, 1024, T]) - (1 / (32 * mp.pi ** 2 * T ** 2) + 1 / (192 * mp.pi ** 2 * T ** 3))


def gear(N):
    one = np.eye(2, dtype=complex)
    return [[np.diag(np.exp(2j * np.pi * x * np.array([1.0, -1.0]) / N)) if mu == 1 else one for mu in range(4)] for x in range(N)]


def spectra(G, N, p):
    U = gear(N)
    H, Gm = af.operators(G, U, p, 0.0)
    A, C = H + Gm @ Gm.conj().T, Gm.conj().T @ Gm
    ch = np.array([(x * 4 + mu) * 3 + a for x in range(N) for mu in range(4) for a in (0, 1)])
    ne = np.array([(x * 4 + mu) * 3 + 2 for x in range(N) for mu in range(4)])
    gch = np.array([x * 3 + a for x in range(N) for a in (0, 1)])
    off = max(np.abs(A[np.ix_(ch, ne)]).max(), np.abs(C[np.ix_(gch, np.setdiff1d(np.arange(3 * N), gch))]).max())
    return np.linalg.eigvalsh(A[np.ix_(ch, ch)]), np.linalg.eigvalsh(C[np.ix_(gch, gch)]), np.linalg.eigvalsh(A[np.ix_(ne, ne)]), off


def charged(G, N, grid):
    """(1 / N) mean over p_0, p_1 of [(1/2) sum m(4 + a_j) - sum m(4 + c_j)] on the charged parts"""
    vals, low = [], []
    for p0, p1 in grid:
        a, c, _, off = spectra(G, N, (p0 / N, p1, 0.0, 0.0))
        assert off < 1e-12
        vals.append((0.5 * square_net(a).sum() - square_net(c).sum()) / N)
        low.append(a[0])
    return float(np.mean(vals)), float(np.ptp(vals)), float(min(low))


def neutral(theta, n=40):
    """(1/2) mean over the 4D mesh of log(1 - eps r), r = (k_0^2 + k_1^2) / k^2, eps = 1 - cos(theta)"""
    q = 2 - 2 * np.cos(2 * np.pi * (np.arange(n) + 0.5) / n)
    r = (q[:, None, None, None] + q[None, :, None, None]) / (q[:, None, None, None] + q[None, :, None, None] + q[None, None, :, None] + q[None, None, None, :])
    return 0.5 * float(np.mean(np.log1p(-(1 - np.cos(theta)) * r)))


def main():
    out = {}
    G = af.Group(2)
    rng = np.random.default_rng(7)
    # checks of the tools
    worst = max(abs(square_net([k - 4])[0] - float(square_net_exact(k))) for k in (0.3, 1.0, 2.5, 3.9, 3.9999, 4.0, 4.0001, 4.1, 5.0, 7.0, 11.0))
    m4 = flat_mesh()
    gl = np.polynomial.legendre.leggauss(120)
    pp = np.pi * (gl[0] + 1)
    m4_check = sum(w1 * w2 * square_net([4 - 2 * np.cos(a) - 2 * np.cos(b)])[0] for a, w1 in zip(pp, gl[1]) for b, w2 in zip(pp[:60], gl[1][:60])) / 2
    print(f"m(k) from the integral against the hypergeometric forms, 11 values of k: {worst:.1e}")
    print(f"the flat 4D mesh: mean of log P = {mp.nstr(m4, 20)};  through m(k) on a grid: {m4_check:.8f}")
    N = 12
    p = rng.uniform(0, 6.28, 4)
    a0, c0, n0, _ = spectra(G, N, (p[0], p[1], 0.0, 0.0))
    a1, c1, n1, _ = spectra(G, N, tuple(p))
    kap = 4 - 2 * np.cos(p[2]) - 2 * np.cos(p[3])
    sep = max(np.abs(a1 - a0 - kap).max(), np.abs(c1 - c0 - kap).max())
    th = 2 * np.pi / N
    k2 = np.array([[2 - 2 * np.cos(p[0] + 2 * np.pi * j / N), 2 - 2 * np.cos(p[1]), 2 - 2 * np.cos(p[2]), 2 - 2 * np.cos(p[3])] for j in range(N)])
    want = np.sort(np.concatenate([np.repeat(k2.sum(1), 3), k2.sum(1) - (1 - np.cos(th)) * (k2[:, 0] + k2[:, 1])]))
    print(f"the levels at k_2, k_3 are the levels of the plane plus k_2^2 + k_3^2: {sep:.1e};  the neutral part is"
          f" k^2 three times and k^2 - (1 - cos theta)(k_0^2 + k_1^2): {np.abs(n1 - want).max():.1e}")
    out["checks"] = dict(square_net=worst, m4=str(m4), m4_grid=m4_check, separable=sep)

    # the prediction
    ratio = mp.mpf(json.load(open(os.path.join(HERE, "asymptotic_freedom.json")))["scales"]["2"])
    zp = mp.zeta(-1, derivative=1)
    K = mp.mpf(12) / 11 + mp.mpf(2) / 11 * mp.log(2) + mp.mpf(12) / 11 * zp
    Kmesh = K + 2 * mp.log(ratio)
    Bstar = mp.exp(K - mp.mpf(1) / 2)
    print(f"zeta'(-1) = {mp.nstr(zp, 15)};  K = {mp.nstr(K, 12)};  B* / Lambda^2 = {mp.nstr(Bstar, 12)}"
          f" = 2^(2/11) e^(15/22) / A^(12/11) = {mp.nstr(2 ** (mp.mpf(2) / 11) * mp.exp(mp.mpf(15) / 22) / mp.glaisher ** (mp.mpf(12) / 11), 12)}")
    print(f"predicted for the mesh: K_mesh = K + 2 ln({mp.nstr(ratio, 12)}) = {mp.nstr(Kmesh, 10)}")
    out["prediction"] = dict(K=str(K), K_mesh=str(Kmesh), B_star=str(Bstar))

    b = 11 / (48 * np.pi ** 2)
    rows = []
    print("    N     phi      Gamma_1        K_mesh(N)     lowest level / phi    spread over p_0, p_1")
    for N in (12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384):
        grid = [(0.3, 0.2), (2.1, 3.3)] if N <= 96 else [(0.3, 0.2)]
        phi, th = 4 * np.pi / N, 2 * np.pi / N
        ch, spread, low = charged(G, N, grid)
        g1 = ch - 2 * float(m4) + neutral(th)
        Kn = np.log(phi) - g1 / (b * phi * phi)
        rows.append(dict(N=N, phi=phi, gamma1=g1, K=Kn, low=low, spread=spread))
        print(f"  {N:>4}  {phi:.5f}  {g1:+.10f}   {Kn:.6f}      {low / phi:+.4f}             {spread:.1e}", flush=True)
    out["rows"] = rows
    # the limit of many teeth: K(phi) = K_inf + phi (a + b ln phi) + ...
    for use in (5, 6, 7):
        r = rows[-use:]
        x = np.array([q["phi"] for q in r])
        M = np.stack([np.ones_like(x), x, x * np.log(x)], axis=1)
        co = np.linalg.lstsq(M, np.array([q["K"] for q in r]), rcond=None)[0]
        M2 = np.stack([np.ones_like(x), x], axis=1)
        co2 = np.linalg.lstsq(M2, np.array([q["K"] for q in r]), rcond=None)[0]
        print(f"   limit from the last {use} gears: {co[0]:.5f} (with phi and phi ln phi), {co2[0]:.5f} (with phi alone);"
              f"  predicted {mp.nstr(Kmesh, 8)}")
        out[f"limit_{use}"] = [float(co[0]), float(co2[0])]
    json.dump(out, open(os.path.join(HERE, "gear_cost.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
