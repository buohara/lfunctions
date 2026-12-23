"""Whether the solutions of D f = 0 are fixed by the characters, and the closed word class by class.

With the step taken in the group, D f = 0 reads f(gx) = rho(g) f(x) and its solutions are the entries of rho.
The question is what the character of rho, its trace, fixes.

Parts:
  A  the group of 168 arrays with entries modulo 2, which sits inside SU(3). The characters are found from the
     multiplication alone (the products of the classes). Each character chi cuts out a block of chi(1)^2
     functions by the sum f -> chi(1)/|G| sum_g chi(g) f(g^-1 x); the blocks add to all 168 functions.
     The closed word a b a^-1 b^-1 is counted over all 28224 pairs and compared with |G| sum_chi chi(c)/chi(1).
  B  SU(3): the function g11 g22 is split by the characters of the six and of the mirror three (random
     elements), against (g11 g22 + g12 g21)/2 and (g11 g22 - g12 g21)/2.
  C  SU(3): the closed word by class. sum_chi chi(c)/chi(1)^s for odd s is a polynomial in the angles of the
     class, made of Bernoulli polynomials, and for s = 1 it is the sum of two residues at the origin.
     Checks: the coefficients of the polynomial against 1/(m n (m + n)); the direct sum over the characters;
     4,000,000 random pairs. Values at classes of finite order against Dirichlet L-values.

Checks of the equations before the count: for SU(2) the same construction returns (pi - theta)/(2 sin theta),
which is Leibniz's series at the turn of four; the mean of the density of part C over the group is 1.
"""
import itertools
import json
import math
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp
from scipy.stats import unitary_group

OUT = {}


# ---------------------------------------------------------------- part A
def part_a():
    def mat(n):
        return np.array([(n >> i) & 1 for i in range(9)]).reshape(3, 3)

    def code(m):
        return int(sum(int(v) << i for i, v in enumerate(m.reshape(9))))

    def det2(m):
        return int(round(np.linalg.det(m))) % 2

    els = [n for n in range(512) if det2(mat(n)) == 1]
    idx = {n: i for i, n in enumerate(els)}
    N = len(els)
    mats = [mat(n) for n in els]
    mul = np.empty((N, N), dtype=np.int64)
    for i in range(N):
        for j in range(N):
            mul[i, j] = idx[code(mats[i] @ mats[j] % 2)]
    e = idx[code(np.eye(3, dtype=int))]
    inv = np.array([int(np.where(mul[i] == e)[0][0]) for i in range(N)])

    cls = -np.ones(N, dtype=int)
    reps = []
    for i in range(N):
        if cls[i] < 0:
            for g in range(N):
                cls[mul[mul[g, i], inv[g]]] = len(reps)
            reps.append(i)
    r = len(reps)
    size = np.array([(cls == k).sum() for k in range(r)])

    def order(i):
        k, x = 1, i
        while x != e:
            x, k = mul[x, i], k + 1
        return k

    orders = [order(i) for i in reps]

    # the products of the classes: a[i][j][k] = number of (x, y) in C_i x C_j with x y = the representative of C_k
    a = np.zeros((r, r, r))
    for i in range(r):
        xi = np.where(cls == i)[0]
        for k in range(r):
            y = mul[inv[xi], reps[k]]
            for j in range(r):
                a[i, j, k] = (cls[y] == j).sum()
    rng = np.random.default_rng(1)
    M = sum(rng.normal() * a[i] for i in range(r))
    _, vec = np.linalg.eig(M)
    chars = []
    for c in range(r):
        v = vec[:, c] / vec[cls[e], c]
        d = math.sqrt(N / float((np.abs(v) ** 2 / size).sum()))
        chars.append(d * v / size)
    chars.sort(key=lambda ch: (round(ch[cls[e]].real), -ch.imag.max()))
    chars = np.array(chars)
    dims = [int(round(ch[cls[e]].real)) for ch in chars]

    # the block of each character among the 168 functions on the group
    ranks, proj_err = [], []
    total = np.zeros((N, N), dtype=complex)
    for ch in chars:
        d = ch[cls[e]].real
        P = np.zeros((N, N), dtype=complex)
        # (P f)(x) = d/N sum_g chi(g) f(g^-1 x)
        for g in range(N):
            P[np.arange(N), mul[inv[g], np.arange(N)]] += d / N * ch[cls[g]]
        proj_err.append(float(np.abs(P @ P - P).max()))
        ranks.append(int(round(np.trace(P).real)))
        total += P

    # the closed word over all pairs
    count = np.zeros(N, dtype=np.int64)
    for i in range(N):
        w = mul[mul[i, np.arange(N)], mul[inv[i], inv]]
        np.add.at(count, w, 1)
    closed = []
    for k in range(r):
        pred = N * sum(ch[k] / ch[cls[e]] for ch in chars)
        closed.append({"order": orders[k], "size": int(size[k]), "counted": int(count[reps[k]]),
                       "same_on_class": bool((count[cls == k] == count[reps[k]]).all()),
                       "from_characters": float(pred.real), "imag": float(abs(pred.imag))})
    return {"elements": N, "classes": r, "orders": orders, "sizes": size.tolist(), "dimensions": dims,
            "sum_d2": sum(d * d for d in dims),
            "table": [[[round(float(z.real), 6), round(float(z.imag), 6)] for z in ch] for ch in chars],
            "block_ranks": ranks, "projector_error": max(proj_err),
            "blocks_add_to_identity": float(np.abs(total - np.eye(N)).max()),
            "closed_word": closed}


# ---------------------------------------------------------------- part B
def su3(n, rng):
    u = unitary_group.rvs(3, size=n, random_state=rng)
    return u / (np.linalg.det(u) ** (1 / 3))[:, None, None]


def dag(m):
    return np.conj(np.swapaxes(m, -1, -2))


def part_b():
    rng = np.random.default_rng(5)
    n = 4000000
    xs = su3(3, rng)
    acc = {"six": np.zeros(3, dtype=complex), "mirror three": np.zeros(3, dtype=complex),
           "three": np.zeros(3, dtype=complex), "eight": np.zeros(3, dtype=complex)}
    sq = {k: np.zeros(3) for k in acc}
    for _ in range(10):
        g = su3(n // 10, rng)
        t = np.trace(g, axis1=1, axis2=2)
        t2 = np.trace(g @ g, axis1=1, axis2=2)
        ch = {"six": 6 * (t * t + t2) / 2, "mirror three": 3 * np.conj(t), "three": 3 * t,
              "eight": 8 * (np.abs(t) ** 2 - 1)}
        for i, x in enumerate(xs):
            y = dag(g) @ x                        # g^-1 x
            f = y[:, 0, 0] * y[:, 1, 1]
            for k in acc:
                v = ch[k] * f
                acc[k][i] += v.sum()
                sq[k][i] += (np.abs(v) ** 2).sum()
    res = {"pairs": n, "points": []}
    for i, x in enumerate(xs):
        sym = (x[0, 0] * x[1, 1] + x[0, 1] * x[1, 0]) / 2
        ant = (x[0, 0] * x[1, 1] - x[0, 1] * x[1, 0]) / 2
        row = {}
        for k, exact in (("six", sym), ("mirror three", ant), ("three", 0), ("eight", 0)):
            m = acc[k][i] / n
            err = math.sqrt(sq[k][i] / n) / math.sqrt(n)
            row[k] = {"measured": [float(m.real), float(m.imag)], "exact": [float(np.real(exact)),
                      float(np.imag(exact))], "error": err, "errors_off": float(abs(m - exact) / err)}
        res["points"].append(row)
    return res


# ---------------------------------------------------------------- part C
def frac(x):
    return x - math.floor(x) if not isinstance(x, np.ndarray) else x - np.floor(x)


def bern(i, x):
    """Bernoulli polynomial, exact for a Fraction."""
    return Fraction(str(sp.bernoulli(i, sp.Rational(x.numerator, x.denominator))))


def R_exact(s, u, v):
    """sum over m, n, m + n nonzero of e(m u + n v)/(m n (m + n))^s = (2 pi i)^(3s) R_s(u, v), s odd."""
    fu, fv, fw = u - (u // 1), v - (v // 1), (u - v) - ((u - v) // 1)
    tot = Fraction(0)
    f = math.factorial
    for i in range(1, s + 1):
        c = math.comb(2 * s - i - 1, s - 1)
        j = 3 * s - i
        bi = bern(i, fw)
        tot += c * (bi * bern(j, fv) / (f(i) * f(j)) + (-1) ** i * bi * bern(j, fu) / (f(i) * f(j))
                    + (bern(3 * s, fu) + bern(3 * s, fv)) / f(3 * s))
    return tot


def sines(x):
    x1, x2, x3 = x
    return math.sin(math.pi * (x1 - x2)) * math.sin(math.pi * (x2 - x3)) * math.sin(math.pi * (x1 - x3))


def closed_word(s, x):
    """sum over the characters of SU(3) of chi(c)/chi(1)^s at the class with angles 2 pi x, x1 + x2 + x3 = 0.

    Returns (value, rational) with value = rational * pi^(3s) / prod sin(pi (xi - xj)).
    """
    u, v = x[0], x[0] + x[1]
    sign = {0: 1, 2: -1}[(3 * s + 1) % 4]          # i^(3s + 1)
    q = sign * Fraction(2) ** s * 2 ** (3 * s) * R_exact(s, u, v) / 8
    return float(q) * math.pi ** (3 * s) / sines([float(t) for t in x]), q


def F_np(x1, x2):
    """The same for s = 1, vectorised: the density of the closed word against the even measure of SU(3)."""
    u, v = x1, x1 + x2
    fu, fv, fw = frac(u), frac(v), frac(u - v)
    b1 = lambda t: t - 0.5
    b2 = lambda t: t * t - t + 1 / 6
    b3 = lambda t: t * (t - 0.5) * (t - 1)
    R = b1(fw) * (b2(fv) - b2(fu)) / 2 + (b3(fu) + b3(fv)) / 6
    x3 = -x1 - x2
    P = np.sin(np.pi * (x1 - x2)) * np.sin(np.pi * (x2 - x3)) * np.sin(np.pi * (x1 - x3))
    return 2 * np.pi ** 3 * R / P, R


def weyl_character(a, b, x):
    """chi of the character with labels (a, b) at the class x: the alternating sum over the six orders."""
    def alt(l):
        tot = 0
        for perm in itertools.permutations(range(3)):
            sgn = 1 if perm in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1
            tot += sgn * np.exp(2j * np.pi * sum(l[i] * x[perm[i]] for i in range(3)))
        return tot
    return alt((a + b, b, 0)) / alt((2, 1, 0))


def part_c():
    res = {}

    # SU(2), the check of the construction: the residue at the origin, and Leibniz's series
    z = sp.symbols("z")
    x4 = sp.Rational(1, 4)
    r1 = sp.residue(sp.exp(x4 * z) / (z * (sp.exp(z) - 1)), z, 0)
    res["su2_residue_turn_of_four"] = [str(r1), float(-sp.pi * r1), math.pi / 4]

    # the residue form for SU(3), s = 1, at two classes
    z1, z2 = sp.symbols("z1 z2")
    res["su3_residue"] = []
    for u, v in ((Fraction(0), Fraction(1, 3)), (Fraction(1, 7), Fraction(3, 7)), (Fraction(2, 5), Fraction(1, 11))):
        fu, fv = u - (u // 1), v - (v // 1)
        fw, fw2 = (u - v) - ((u - v) // 1), (v - u) - ((v - u) // 1)
        S = lambda t: sp.Rational(t.numerator, t.denominator)
        den = z1 * z2 * (z2 - z1) * (sp.exp(z1) - 1) * (sp.exp(z2) - 1)
        tot = 0
        for p, q in ((fw, fv), (fw2, fu)):
            inner = sp.residue(sp.exp(S(p) * z1 + S(q) * z2) / den, z1, 0)
            tot += sp.residue(sp.simplify(inner), z2, 0)
        res["su3_residue"].append([str(u), str(v), str(sp.nsimplify(tot)), str(R_exact(1, u, v))])

    # the coefficients of the polynomial against 1/(m n (m + n))
    n = 1500
    g = (np.arange(n) + 0.5) / n
    U, V = np.meshgrid(g, g, indexing="ij")
    fu, fv, fw = U, V, frac(U - V)
    b1 = lambda t: t - 0.5
    b2 = lambda t: t * t - t + 1 / 6
    b3 = lambda t: t * (t - 0.5) * (t - 1)
    R = b1(fw) * (b2(fv) - b2(fu)) / 2 + (b3(fu) + b3(fv)) / 6
    G = (2j * np.pi) ** 3 * R
    coef = []
    for m, k in ((1, 1), (1, 2), (2, 1), (1, -2), (-3, 1), (2, 3), (5, -2), (-4, -1), (3, 3), (1, -1), (2, 0), (0, 3)):
        got = (G * np.exp(-2j * np.pi * (m * U + k * V))).mean()
        want = 0 if (m == 0 or k == 0 or m + k == 0) else 1 / (m * k * (m + k))
        coef.append([m, k, float(got.real), float(got.imag), want])
    res["coefficients"] = coef

    # classes of finite order
    w3, q4, s7 = mp.sqrt(3), 1, mp.sqrt(7)
    chi3 = [0, 1, -1]
    chi4 = [0, 1, 0, -1]
    chi7 = [0, 1, 1, -1, 1, -1, -1]
    mp.mp.dps = 30
    L = lambda chi, s: mp.dirichlet(s, chi)
    cases = [("turn of three (1, w, w^2)", (Fraction(0), Fraction(1, 3), Fraction(-1, 3)), chi3),
             ("(1, i, -i)", (Fraction(0), Fraction(1, 4), Fraction(-1, 4)), chi4),
             ("(1, t, 1/t), t of order 6", (Fraction(0), Fraction(1, 6), Fraction(-1, 6)), chi3),
             ("turn of seven (t, t^2, t^4)", (Fraction(1, 7), Fraction(2, 7), Fraction(-3, 7)), chi7),
             ("mirror of the turn of seven", (Fraction(-1, 7), Fraction(-2, 7), Fraction(3, 7)), chi7)]
    res["finite_order"] = []
    for name, x, chi in cases:
        row = {"class": name}
        for s in (1, 3):
            val, q = closed_word(s, x)
            ratio = mp.mpf(q.numerator) / q.denominator * mp.pi ** (3 * s) / mp.mpf(sines([float(t) for t in x])) / L(chi, 3 * s)
            fr = Fraction(float(ratio)).limit_denominator(10 ** 7)
            row[f"s={s}"] = {"value": val, "rational_times_pi^3s_over_sines": str(q),
                             "over_L(3s)": float(ratio), "as_fraction": str(fr),
                             "fraction_error": float(abs(ratio - mp.mpf(fr.numerator) / fr.denominator))}
        # the direct sum over the characters, s = 1 (slow convergence) and s = 3
        xf = [float(t) for t in x]
        Mx = 400
        A, B = np.meshgrid(np.arange(1, Mx + 1), np.arange(1, Mx + 1), indexing="ij")
        ch = weyl_character(A, B, xf)
        d = A * B * (A + B) / 2
        keep = (A + B) <= Mx
        row["direct_s=1_to_a+b=400"] = float((ch / d)[keep].sum().real)
        row["direct_s=3"] = float((ch / d ** 3).sum().real)
        res["finite_order"].append(row)

    # near the centre: the class (w, w, w) is approached along a line
    res["near_centre"] = []
    for eps in (1e-2, 1e-3, 1e-4):
        x1, x2 = 1 / 3 + eps, 1 / 3 - 2.3 * eps
        res["near_centre"].append([eps, float(F_np(np.array(x1), np.array(x2))[0])])

    # random pairs
    rng = np.random.default_rng(7)
    nb = 400000
    edges = np.linspace(-1.5, 3.0, 10)
    h_word = np.zeros(9)
    h_even = np.zeros(9)
    h_even2 = np.zeros(9)
    wsum = 0.0
    for _ in range(10):
        a, b, g = su3(nb, rng), su3(nb, rng), su3(nb, rng)
        w = a @ b @ dag(a) @ dag(b)
        h_word += np.histogram(np.trace(w, axis1=1, axis2=2).real, edges)[0]
        ev = np.linalg.eigvals(g)
        xx = np.angle(ev) / (2 * np.pi)
        xx[:, 2] -= np.rint(xx.sum(axis=1))
        F = F_np(xx[:, 0], xx[:, 1])[0]
        t = ev.sum(axis=1).real
        h_even += np.histogram(t, edges, weights=F)[0]
        h_even2 += np.histogram(t, edges, weights=F * F)[0]
        wsum += F.sum()
    n = 10 * nb
    res["random_pairs"] = {"pairs": n, "mean_of_density": wsum / n, "bins": []}
    for i in range(9):
        p1, p2 = h_word[i] / n, h_even[i] / n
        err = math.sqrt(p1 * (1 - p1) / n + (h_even2[i] / n - p2 * p2) / n)
        res["random_pairs"]["bins"].append([float(edges[i]), float(edges[i + 1]), p1, p2, (p1 - p2) / err])
    return res


if __name__ == "__main__":
    OUT["A_group_of_168"] = part_a()
    OUT["B_su3_split"] = part_b()
    OUT["C_closed_word_by_class"] = part_c()
    with open(__file__.replace(".py", ".json"), "w") as fh:
        json.dump(OUT, fh, indent=1)
    print(json.dumps(OUT, indent=1))
