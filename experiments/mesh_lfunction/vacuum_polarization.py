"""Vacuum polarization on the 4D mesh: how much the electron stiffens a photon gear of wavelength N.

The fields. The electron with 16 parts at every site and the mesh derivative of ga.py with a turn on every edge,
D = sum_mu wedge_mu (T_mu - 1) + contract_mu (1 - 1/T_mu). All four directions have the same sign (time is not
special), so D^2 = -k^2 with k^2 = sum_mu (2 - 2 cos p_mu) and the weight det(D + m) = det(m^2 - D^2 on the
rotor's parts) is positive: no solution of the electron's equation lies on the path of the sum over momenta.

The gear. A weak photon wave of wavelength N along a direction d, on the edges of a direction j:
U_j(x) = exp(i theta cos(2 pi x_d / N)). Its faces lie in the plane (d, j), and their cost is
sum_faces (2 - F - 1/F) = theta^2 (1 - cos k) per site, k = 2 pi / N.

The quantity. The effective action of the gear is  beta sum_faces (2 - F - 1/F) - log det(D + m). To second order
in theta the electron adds to beta the amount

    dbeta(N, m) = - Pi / (2 (1 - cos k)),      Pi = (1 / sites) d^2/dtheta^2 log det(D + m) at theta = 0.

In the photon's usual units beta = 1/(2 e^2), so the change of 1/e^2 is 2 dbeta.

The formula (from the second-order change of the determinant, with {wedge_mu, contract_nu} = delta_mu,nu):

    Pi = mean over p of  -8 (1 - cos p_j)/E  -  8 [ -m^2 + 2 sin^2 p_j + <D, D'> ] / (E E')
    E = m^2 + k^2(p),  E' = E at p + k e_d,  <D, D'> = sum_{mu != d} (2 cos p_mu - 2) + cos p_d + cos(p_d + k) - cos k - 1

Checks made here.
 1. The formula against the determinant itself on three finite meshes, with theta changed by hand.
 2. A gear of infinite wavelength is no field: A + B = 0 at k = 0.
 3. The sum over momenta as an integral of Bessel functions against the sum on a mesh of 24^4 sites.

Prediction written before the run. The 16 parts are 4 electrons of the usual kind, each of which adds
ln(1/m^2)/(12 pi^2) to 1/e^2. So dbeta should grow as ln(1/m^2)/(6 pi^2) for a long wave and a light electron.

Run:  python3 vacuum_polarization.py           (about 1 minute)
"""
import itertools
import json
import os
import time

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.special import ive

import ga

HERE = os.path.dirname(os.path.abspath(__file__))
SIG = [1, 1, 1, 1]
Wg = [np.array(ga.wedge(4, i, SIG).tolist(), dtype=float) for i in range(4)]
Cg = [np.array(ga.contract(4, i, SIG).tolist(), dtype=float) for i in range(4)]
DD, JJ = 0, 1                                     # the direction of the wave and the direction of its edges


# ---- 1. the determinant itself on a finite mesh ------------------------------------------------------------------
def nabla(L, theta, wave):
    """D on the periodic mesh L with U_j(x) = exp(i theta cos(2 pi wave x_d / L_d))"""
    sites = list(itertools.product(*[range(l) for l in L]))
    idx = {s: k for k, s in enumerate(sites)}
    V = len(sites)
    D = np.zeros((16 * V, 16 * V), dtype=complex)
    for i in range(4):
        T, Ti = np.zeros((V, V), dtype=complex), np.zeros((V, V), dtype=complex)
        for x in sites:
            y = list(x); y[i] = (y[i] + 1) % L[i]; y = tuple(y)
            u = np.exp(1j * theta * np.cos(2 * np.pi * wave * x[DD] / L[DD])) if i == JJ else 1.0
            T[idx[x], idx[y]] += u
            Ti[idx[y], idx[x]] += 1 / u
        D += np.kron(Wg[i], T - np.eye(V)) + np.kron(Cg[i], np.eye(V) - Ti)
    return D, V


def direct(L, m, wave, h=0.02):
    """(1 / sites) d^2/dtheta^2 log det(D + m), from the determinant at five values of theta"""
    f = {}
    for t in (-2 * h, -h, 0.0, h, 2 * h):
        D, V = nabla(L, t, wave)
        f[t] = np.linalg.slogdet(D + m * np.eye(16 * V))[1]
    d1 = (f[h] - 2 * f[0.0] + f[-h]) / h ** 2
    d2 = (f[2 * h] - 2 * f[0.0] + f[-2 * h]) / (2 * h) ** 2
    return (4 * d1 - d2) / 3 / V


def formula_sum(L, m, wave):
    """the formula as a sum over the momenta of the finite mesh"""
    k = 2 * np.pi * wave / L[DD]
    P = np.meshgrid(*[2 * np.pi * np.arange(l) / l for l in L], indexing="ij")
    E = m * m + sum(2 - 2 * np.cos(p) for p in P)
    Ep = E - (2 - 2 * np.cos(P[DD])) + (2 - 2 * np.cos(P[DD] + k))
    DDp = sum(2 * np.cos(P[i]) - 2 for i in range(4) if i != DD) + np.cos(P[DD]) + np.cos(P[DD] + k) - np.cos(k) - 1
    val = -8 * (1 - np.cos(P[JJ])) / E - 8 * (-m * m + 2 * np.sin(P[JJ]) ** 2 + DDp) / (E * Ep)
    return float(val.mean())


# ---- the sum over momenta as an integral of Bessel functions ---------------------------------------------------------
def gl(a, b, n=16):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def dbeta(N, m2):
    """dbeta(N, m) = 4 (A + B) / kappa, kappa = 1 - cos(2 pi / N), in double precision"""
    kap = 1 - np.cos(2 * np.pi / N)
    ts, tw = [], []
    edges = np.arange(-40.0, np.log(45.0 / m2) + 0.25, 0.25)
    for a, b in zip(edges[:-1], edges[1:]):
        x, w = gl(a, b)
        ts.append(x); tw.append(w)
    t, wt = np.concatenate(ts), np.concatenate(tw)
    s = np.exp(t)
    wsig = wt * s                                                  # d sigma
    vs, vw = [], []
    cuts = [0.5 * 2.0 ** -i for i in range(46)] + [0.0]
    for b, a in zip(cuts[:-1], cuts[1:]):
        x, w = gl(a, b)
        vs.append(x); vw.append(2 * w)                             # the integrand is the same at v and 1 - v
    v, wv = np.concatenate(vs), np.concatenate(vw)
    F0, F1, F2 = ive(0, 2 * s), ive(1, 2 * s), ive(2, 2 * s)
    A = np.sum(wsig * np.exp(-s * m2) * F0 ** 3 * (F0 - F1))
    q = 2 * v * (1 - v) * kap                                      # 1 - r^2
    r = np.sqrt(1 - q)
    one_minus_r = q / (1 + r)
    S, Rr, OM = s[:, None], r[None, :], one_minus_r[None, :]
    damp = np.exp(-2 * S * OM)
    g0 = ive(0, 2 * S * Rr) * damp
    g1 = ive(1, 2 * S * Rr) * damp * (2 - kap) / Rr
    c0 = -m2 - 2 + kap
    pre = (c0 * F0 ** 3 + (F0 - F2) * F0 ** 2 + 6 * (F1 - F0) * F0 ** 2)[:, None]
    inner = (pre * g0 + (F0 ** 3)[:, None] * g1) @ wv
    B = np.sum(wsig * s * np.exp(-s * m2) * inner)
    return 4 * (A + B) / kap, A, B


# ---- the long wave, to many digits ----------------------------------------------------------------------------------
def alpha(nu, k):
    out = sp.Integer(1)
    for i in range(1, k + 1):
        out *= (4 * nu * nu - (2 * i - 1) ** 2)
    return out / (sp.factorial(k) * 8 ** k)


def series(nu, order):
    """sqrt(4 pi sigma) e^(-2 sigma) I_nu(2 sigma) as a series in x = 1/sigma, exact coefficients"""
    return [(-1) ** k * alpha(nu, k) / sp.Integer(2) ** k for k in range(order)]


def mul(a, b):
    n = min(len(a), len(b))
    return [sum(a[i] * b[k - i] for i in range(k + 1)) for k in range(n)]


def h_series(order):
    """16 pi^2 h(sigma) as a series in x = 1/sigma: [h_1, h_2, ..], h = sum h_n x^n / (16 pi^2)"""
    P0, P1, P2 = series(0, order + 2), series(1, order + 2), series(2, order + 2)
    add = lambda *xs: [sum(c) for c in zip(*xs)]
    sc = lambda c, a: [c * x for x in a]
    P03, P02 = mul(mul(P0, P0), P0), mul(P0, P0)
    first = add(mul(P03, P0), sc(sp.Rational(-2, 3), mul(P1, P03)))                       # times x
    inner = add(mul(P1, add(sc(-7, P03), sc(-1, mul(P2, P02)), sc(6, mul(P1, P02)))), mul(P03, add(P0, P2)))
    assert inner[0] == 0                                                                    # the leading terms cancel
    return [(first[n - 1] if n >= 1 else 0) - inner[n] / 3 for n in range(order)]            # coefficient of x^n; n = 0 vanishes


def F(nu, s):
    s = mp.mpf(s)
    if s > 40:
        z, tot, term, k = 2 * s, mp.mpf(1), mp.mpf(1), 0
        while True:
            k += 1
            term *= -(4 * nu * nu - (2 * k - 1) ** 2) / (k * 8 * z)
            if abs(term) < mp.mpf(10) ** (-mp.mp.dps - 5):
                break
            tot += term
        return tot / mp.sqrt(2 * mp.pi * z)
    return mp.besseli(nu, 2 * s) * mp.exp(-2 * s)


def h_of(s):
    F0, F1, F2 = F(0, s), F(1, s), F(2, s)
    return s * (F0 ** 4 - (s / 3) * F1 * (-7 * F0 ** 3 - F2 * F0 ** 2 + 6 * F1 * F0 ** 2)
                - (s / 3) * F0 ** 3 * (F0 + F2) - mp.mpf(2) / 3 * F1 * F0 ** 3)


def tail(coeffs, S, first):
    """the integral from S to infinity of sum_{n >= first} c_n / sigma^n / (16 pi^2)"""
    return sum(mp.mpf(sp.Rational(c).p) / sp.Rational(c).q / ((n - 1) * mp.mpf(S) ** (n - 1))
               for n, c in enumerate(coeffs) if n >= first) / (16 * mp.pi ** 2)


def long_wave(dps=50, order=40, S=400):
    """dbeta for N -> infinity and m -> 0:  c1 ln(1/m^2) + c0"""
    mp.mp.dps = dps
    hs = h_series(order)
    assert hs[0] == 0
    h1 = hs[1]
    cuts = [0, mp.mpf(1) / 4, 1, 2, 4, 8, 16, 32, 64, 128, 256, S]
    lo = mp.quad(h_of, [c for c in cuts if c <= 1])
    mid = mp.quad(lambda s: h_of(s) - mp.mpf(h1.p) / h1.q / (16 * mp.pi ** 2 * s), [c for c in cuts if c >= 1])
    hi = tail(hs, S, 2)
    g_limit = mp.mpf(1) / 3 / (16 * mp.pi ** 2)                    # m^2 * integral of sigma^2 F1 F0^3 / 3
    c1 = 4 * mp.mpf(h1.p) / h1.q / (16 * mp.pi ** 2)
    c0 = 4 * (lo + mid + hi + g_limit) - c1 * mp.euler
    # the constants of the mesh by the same means
    f4 = lambda s: F(0, s) ** 4
    P0 = series(0, order + 2)
    P1 = series(1, order + 2)
    P04 = mul(mul(P0, P0), mul(P0, P0))
    Z0 = mp.quad(f4, cuts) + tail([0, 0] + P04[:order - 2], S, 2)                           # F0^4 = P04 / (16 pi^2 sigma^2)
    d = [a - b for a, b in zip(P0, P1)]
    zz = mul(mul(d, d), mul(P0, P0))
    Z1 = mp.quad(lambda s: (F(0, s) - F(1, s)) ** 2 * F(0, s) ** 2, cuts) + tail([0, 0] + zz[:order - 2], S, 2)
    return h1, c1, c0, Z0, Z1


def dbeta_long(m2, dps=20):
    """dbeta for N -> infinity at a finite mass, by the same integral"""
    mp.mp.dps = dps
    m2 = mp.mpf(m2)
    top = 60 / m2
    cuts = [0, mp.mpf(1) / 4, 1]
    while cuts[-1] < top:
        cuts.append(cuts[-1] * 2)
    f = lambda s: mp.exp(-s * m2) * (h_of(s) + m2 * s * s / 3 * F(1, s) * F(0, s) ** 3)
    return 4 * mp.quad(f, cuts)


def main():
    result = {}
    print("1. the formula against the determinant on finite meshes (d^2/dtheta^2 log det(D + m) per site)")
    result["direct"] = []
    for L, m, wave in (((4, 3, 2, 2), 0.9, 1), ((6, 2, 3, 1), 0.5, 1), ((5, 4, 1, 2), 1.3, 2)):
        a, b = direct(L, m, wave), formula_sum(L, m, wave)
        result["direct"].append(dict(mesh=L, m=m, wave=wave, determinant=a, formula=b))
        print(f"   mesh {L}, m = {m}, {wave} wavelength(s) along the first direction: determinant {a:.10f}, formula {b:.10f}, "
              f"difference {abs(a - b):.1e}")
    print("2. the sum over momenta as an integral of Bessel functions")
    val, A, B = dbeta(4, 1.0)
    grid = formula_sum((24, 24, 24, 24), 1.0, 6)
    print(f"   wavelength 4, m^2 = 1: Pi from the integral {-8 * (A + B):.12f}, from the sum on a mesh of 24^4 sites {grid:.12f}")
    _, A0, B0 = dbeta(10 ** 9, 1.0)
    print(f"   a wave of infinite length is no field: A + B = {A0 + B0:.2e} at k = 0, with A = {A0:.6f}")
    result["integral"] = dict(pi_integral=-8 * (A + B), pi_grid=grid, ward=A0 + B0)
    print("3. dbeta(N, m^2): the amount the electron adds to the stiffness beta of a gear of wavelength N")
    masses = [4.0, 1.0, 0.25, 0.0625, 0.01, 0.001, 0.0001]
    waves = [2, 3, 4, 8, 16, 64, 256]
    table = {}
    print("   N \\ m^2 " + "".join(f"{m2:>12g}" for m2 in masses))
    for N in waves:
        table[N] = [float(dbeta(N, m2)[0]) for m2 in masses]
        print(f"   {N:>7d} " + "".join(f"{x:12.8f}" for x in table[N]))
    t = time.time()
    table["long"] = [float(dbeta_long(m2)) for m2 in masses]
    print("   long    " + "".join(f"{x:12.8f}" for x in table["long"]) + f"   ({time.time() - t:.0f} s)")
    result["table"] = dict(masses=masses, rows={str(k): v for k, v in table.items()})
    print("4. the long wave and the light electron: dbeta = c1 ln(1/m^2) + c0")
    t = time.time()
    h1, c1, c0, Z0, Z1 = long_wave()
    mp.mp.dps = 50
    pred = 1 / (6 * mp.pi ** 2)
    print(f"   c1 = 4 h_1 / (16 pi^2) with h_1 = {h1} exactly: c1 = {mp.nstr(c1, 20)};  predicted 1/(6 pi^2) = {mp.nstr(pred, 20)}")
    print(f"   c0 = {mp.nstr(c0, 45)}   ({time.time() - t:.0f} s)")
    print(f"   the constants of the mesh by the same integrals: Z0 = {mp.nstr(Z0, 30)}, Z1 = {mp.nstr(Z1, 30)}")
    for m2, x in zip(masses, table["long"]):
        if m2 <= 0.01:
            print(f"      m^2 = {m2:g}: dbeta {x:.10f}, c1 ln(1/m^2) + c0 = {float(c1 * mp.log(1 / mp.mpf(m2)) + c0):.10f}")
    basis = [c0, mp.mpf(1), Z0, Z1, 1 / mp.pi ** 2, mp.log(2) / mp.pi ** 2]
    names = ["c0", "1", "Z0", "Z1", "1/pi^2", "ln2/pi^2"]
    rel = mp.pslq(basis, maxcoeff=10 ** 6, maxsteps=10 ** 6, tol=mp.mpf(10) ** -40)
    print(f"   a whole-number relation among {names}: {rel}")
    if rel:
        res = abs(sum(r * b for r, b in zip(rel, basis)))
        expr = " + ".join(f"({sp.Rational(-r, rel[0])}) {n}" for r, n in zip(rel[1:], names[1:]) if r)
        print(f"   c0 = {expr},  residue {mp.nstr(res, 3)}")
        result["residue"] = mp.nstr(res, 3)
        print("   with Z0 = 3 L(6.4.a.a, 2)/pi^2 of the repository:  2 dbeta = (1/(3 pi^2)) [ln(16/m^2) + 6 L(6.4.a.a, 2)]")
    result["long"] = dict(h1=str(h1), c1=mp.nstr(c1, 30), predicted=mp.nstr(pred, 30), c0=mp.nstr(c0, 45),
                          Z0=mp.nstr(Z0, 30), Z1=mp.nstr(Z1, 30), relation=rel)
    json.dump(result, open(os.path.join(HERE, "vacuum_polarization.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
