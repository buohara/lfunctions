"""The closed word a b a^-1 b^-1 and the series of the dimensions of the solutions.

D^-1(0), the solutions of D f = 0 with the step taken in the group, is the list of the characters of the group.
The closed word is 1 for every pair of a commuting group. For a group that does not commute, Frobenius's formula
gives the mean of a character chi over h closed words multiplied together as chi(1)^(1 - 2h), and the count of
the h-fold products that are the identity as |G|^(2h - 1) Z(2h - 2), with

    Z(s) = sum over the characters chi of chi(1)^(-s).

Parts:
  A  the closed word of the gear modulo 7, of the permutations of three (exact) and of SU(3) (random pairs)
  B  Z(s) at s = 2 by direct sums
  C  Z(s) of SU(3) continued in s by Cauchy's contour: (a + b)^(-s) is split by a contour integral and the
     contour is moved across the poles; values at s = 0, -1, -2, -3, the poles, and SU(2) = zeta beside them
  D  the closed word of SU(2) by class: the sum over the characters is a polynomial in the angle (Poisson)

Checks of the equations before the count: the formula of part C returns 2 zeta(3) at s = 1 and pi^6/2835 at
s = 2, and the direct sum at s = 3.
"""
import itertools
import json
import math

import mpmath as mp
import numpy as np
from scipy.stats import unitary_group

OUT = {}


# ---------------------------------------------------------------- part A
def part_a():
    res = {}
    res["gear_mod_7"] = sorted({(x * y * pow(x, -1, 7) * pow(y, -1, 7)) % 7
                                for x in range(1, 7) for y in range(1, 7)})

    perms = list(itertools.permutations(range(3)))
    mul = lambda p, q: tuple(p[q[i]] for i in range(3))

    def inv(p):
        r = [0] * 3
        for i, x in enumerate(p):
            r[x] = i
        return tuple(r)

    third = lambda p: sum(p[i] == i for i in range(3)) - 1
    cw = [mul(mul(a, b), mul(inv(a), inv(b))) for a in perms for b in perms]
    ident = (0, 1, 2)
    res["s3_one_word"] = {"identity": cw.count(ident), "pairs": len(cw),
                          "sum_third": sum(third(c) for c in cw)}
    two = [mul(c1, c2) for c1 in cw for c2 in cw]
    res["s3_two_words"] = {"identity": two.count(ident), "cases": len(two),
                           "sum_third": sum(third(c) for c in two),
                           "Z(2)": two.count(ident) / 6 ** 3}

    rng = np.random.default_rng(2)

    def su3(n):
        u = unitary_group.rvs(3, size=n, random_state=rng)
        return u / (np.linalg.det(u) ** (1 / 3))[:, None, None]

    dag = lambda m: np.conj(np.swapaxes(m, 1, 2))

    def word(n):
        a, b = su3(n), su3(n)
        return a @ b @ dag(a) @ dag(b)

    t1, t2 = [], []
    for _ in range(10):
        w1, w2 = word(400000), word(400000)
        t1.append(np.trace(w1, axis1=1, axis2=2))
        t2.append(np.trace(w1 @ w2, axis1=1, axis2=2))
    t1, t2 = np.concatenate(t1), np.concatenate(t2)
    n = len(t1)
    for name, t, h in (("su3_one_word", t1, 1), ("su3_two_words", t2, 2)):
        e = np.abs(t) ** 2 - 1
        res[name] = {"pairs": n,
                     "three": [float(t.real.mean()), float(t.real.std() / math.sqrt(n)), 3.0 ** (1 - 2 * h)],
                     "eight": [float(e.mean()), float(e.std() / math.sqrt(n)), 8.0 ** (1 - 2 * h)]}
    return res


# ---------------------------------------------------------------- part B
def part_b():
    m = 6000
    a = np.arange(1, m + 1, dtype=float)
    A, B = np.meshgrid(a, a)
    d = A * B * (A + B) / 2
    return {"su3_Z(2)_direct": float((d ** -2).sum()), "4pi^6/2835": 4 * math.pi ** 6 / 2835,
            "su3_Z(3)_direct": float((d ** -3).sum()),
            "su2_Z(2)": math.pi ** 2 / 6,
            "s3_Z(2)": 1 + 1 + 0.25}


# ---------------------------------------------------------------- part C
mp.mp.dps = 25
M = 9                      # the contour is moved to the line Re z = M - 1/2


def omega(s):
    """sum over a, b >= 1 of (a b (a + b))^(-s), valid for -3.75 < Re s < 9.5 away from its poles.

    (a + b)^(-s) = (1/2 pi i) int Gamma(s + z) Gamma(-z) / Gamma(s) a^z b^(-s-z) dz, so the double sum is the
    contour integral of Gamma(s + z) Gamma(-z) / Gamma(s) zeta(s - z) zeta(2s + z). Moving the contour to the
    right crosses z = 0, 1, ..., M - 1 (poles of Gamma(-z)) and z = s - 1 (the pole of zeta(s - z)).
    """
    s = mp.mpc(s)
    first = mp.gamma(2 * s - 1) * mp.gamma(1 - s) / mp.gamma(s) * mp.zeta(3 * s - 1)
    fin = mp.mpf(0)
    for k in range(M):
        fin += mp.binomial(-s, k) * mp.zeta(s - k) * mp.zeta(2 * s + k)

    def integrand(y):
        z = mp.mpc(M - mp.mpf(1) / 2, y)
        return mp.gamma(s + z) * mp.gamma(-z) * mp.zeta(s - z) * mp.zeta(2 * s + z)

    rem = mp.quad(integrand, [-40, -20, -10, -5, -2, 0, 2, 5, 10, 20, 40]) / (2 * mp.pi) / mp.gamma(s)
    return first + fin + rem


def circle(f, s0, r=0.1, n=16, power=0):
    """Cauchy's formula on a circle: the value at s0 (power = 0) or the residue there (power = 1)."""
    tot = mp.mpc(0)
    for j in range(n):
        u = r * mp.expjpi(mp.mpf(2 * j) / n)
        tot += f(s0 + u) * u ** power
    return tot / n


def part_c():
    res = {"checks": {}, "omega": {}, "Z_su3": {}, "Z_su2": {}, "poles": {}}
    direct3 = sum(1.0 / (a * b * (a + b)) ** 3 for a in range(1, 400) for b in range(1, 400))
    for s0, exact, name in ((1, 2 * mp.zeta(3), "2 zeta(3)"), (2, mp.pi ** 6 / 2835, "pi^6/2835"),
                            (3, mp.mpf(direct3), "direct sum")):
        v = circle(omega, s0)
        res["checks"][f"omega({s0})"] = [float(v.real), float(exact), name]
    for s0 in (0, -1, -2, -3):
        v = circle(omega, s0)
        res["omega"][str(s0)] = [float(v.real), float(abs(v.imag))]
        res["Z_su3"][str(s0)] = float((2 ** mp.mpf(s0) * v).real)
        res["Z_su2"][str(s0)] = float(mp.zeta(s0))
    g13 = mp.gamma(mp.mpf(1) / 3)
    for s0, exact, name in ((mp.mpf(2) / 3, g13 ** 3 / (2 * mp.pi * mp.sqrt(3)), "Gamma(1/3)^3/(2 pi sqrt 3)"),
                            (mp.mpf(1) / 2, mp.zeta(mp.mpf(1) / 2), "zeta(1/2)"),
                            (-mp.mpf(1) / 2, None, ""), (-mp.mpf(3) / 2, None, "")):
        v = circle(omega, s0, r=0.05, power=1)
        res["poles"][str(float(s0))] = [float(v.real), None if exact is None else float(exact), name]
    return res


# ---------------------------------------------------------------- part D
def part_d():
    rng = np.random.default_rng(3)
    n = 2000000
    q = rng.normal(size=(2, n, 4))
    q /= np.linalg.norm(q, axis=2, keepdims=True)

    def qmul(x, y):
        a1, b1, c1, d1 = x.T
        a2, b2, c2, d2 = y.T
        return np.stack([a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2, a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
                         a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2, a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2], axis=1)

    conj = lambda x: x * np.array([1, -1, -1, -1])
    w = qmul(qmul(q[0], q[1]), qmul(conj(q[0]), conj(q[1])))
    theta = np.arccos(np.clip(w[:, 0], -1, 1))        # the eigenvalues of the closed word are e^(+-i theta)
    res = {"pairs": n,
           "mean_theta": [float(theta.mean()), float(theta.std() / math.sqrt(n)), 4 / math.pi],
           "haar_mean_theta": math.pi / 2}
    edges = np.linspace(0, math.pi, 9)
    hist = np.histogram(theta, edges)[0] / n
    F = lambda t: ((t - math.pi) * math.cos(t) - math.sin(t)) / math.pi   # integral of (pi - t) sin t / pi
    res["bins"] = [[float(hist[i]), F(edges[i + 1]) - F(edges[i])] for i in range(8)]
    res["leibniz"] = [sum(math.sin(d * math.pi / 2) / d for d in range(1, 200001)), math.pi / 4]
    return res


if __name__ == "__main__":
    OUT["A_closed_word"] = part_a()
    OUT["B_direct"] = part_b()
    OUT["C_continued"] = part_c()
    OUT["D_su2_by_class"] = part_d()
    with open(__file__.replace(".py", ".json"), "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(json.dumps(OUT, indent=1))
