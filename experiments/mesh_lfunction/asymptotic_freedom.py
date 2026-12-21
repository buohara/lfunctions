"""Asymptotic freedom on the 4D mesh: how much the gluon field stiffens or softens its own gear.

The gear form. A step along an edge carries a turn U in SU(n), and the steps do not commute:
T_mu T_nu = F_mu,nu T_nu T_mu, with the gear F in SU(n) on the face. The weight of a setting of the gears is
exp(-s / g^2), s = sum over faces of 2 (n - Re tr F). Nothing else is put in.

The background. A weak wave of wavelength N along the direction d = 0, on the edges of the direction 1, in one fixed
direction H of the group: U_1(x) = exp(i theta cos(2 pi x_0 / N) H), tr H^2 = 1/2. Its faces lie in the plane (0, 1)
and cost s = theta^2 (1 - cos k) / 2 per site, k = 2 pi / N.

The fluctuation. Every edge turn is written exp(i q) U, and s is taken to second order in q: s_2 = q H q / 2.
For one face with edges 1..4 (signs e = + + - -), V the gear of the face and Q_i the q of edge i carried to the
corner of the face:

    s_2 = Re tr[(sum_i e_i Q_i)^2 V] + sum_{i<j} e_i e_j Re tr([Q_i, Q_j] V)

The first term is the curl of q, weighed by the gear. The second is the gear turning the pair of fluctuations on two
edges of its own face; it is the term that makes the gluon differ from four scalars. G is the change of q under a
change of frame at the vertices, (G w)_mu(x) = w(x) - U w(x + mu) U^-1. To first order in 1/g^2 the weight of the
background is exp(-Gamma),

    Gamma = s / g^2 + (1/2) log det(H + G G^T + m^2) - log det(G^T G + m^2),

where m^2 holds the fluctuations away from zero and plays the part of the electron's mass in vacuum_polarization.py.
The change of 1/g^2 is  delta = Pi / (1 - cos k),  Pi = (1 / sites) d^2/dtheta^2 of the two log det at theta = 0.

For SU(2) with H = sigma_3 / 2 the fluctuation splits into a neutral part and a part W of charge 1, on which a step
is T_mu W(x) = exp(i a_mu(x)) W(x + mu). On a face of gear angle phi the cost of W is

    cos(phi/2) |W_1 + W_2 - W_3 - W_4|^2 + 2 sin(phi/2) sum_{i<j} e_i e_j Im(conj(W_i) W_j)

For SU(n) every pair of roots +-alpha sees the same background with charge alpha(H), and sum over roots of
alpha(H)^2 = n, so

    delta(SU(n)) = (n/2) [delta(SU(2)) + (3/8) t] - ((n^2 - 1) / (4 n)) t,       t = mean of (k_0^2 + k_1^2) / (m^2 + k^2)

Checks made here.
 1. The second-order cost of one face against the cost itself, with q changed by hand (SU(2) and SU(3)).
 2. The second-order cost of a whole mesh against the cost itself, summed over the mesh's momenta.
 3. With no background, H + G G^T = k^2 on every part, and H G = 0 (a change of frame costs nothing).
 4. The formula for Pi against the two log det themselves, with theta changed by hand (SU(2)).
 5. The SU(3) log det against the sum over roots.
 6. A wave of infinite length is no field: Pi = 0 at k = 0.
 7. In the expansion for a long wave, the powers of sigma that would diverge cancel exactly, as fractions.

Predictions written before the run (textbook values, quoted from memory).
 - A charged scalar alone adds ln(1/m^2) / (48 pi^2) to 1/g^2.
 - The gluons of SU(n) add  -(11 n / 3) ln(1/m^2) / (16 pi^2): the opposite sign to the electron. For SU(2) the
   coefficient of ln(1/m^2) is -22/3 in units of 1/(16 pi^2).
 - Reference for the constant: Luescher and Weisz (hep-lat/9502001, equations 2.1 and 2.3) give 1/g^2 in the MS-bar
   scheme at the scale of the mesh as 1/g^2 + 1/(8 n) - k1 n / (4 pi), k1 = 2.135730074078457(2), as a number. With
   the mass m^2 as used here the two are tied by k1 = 4 pi (1/32 - 1/(48 pi^2) - c0(SU(2)) / 2). The term
   -1/(48 pi^2) is the constant of the continuum calculation with the same mass (the gluon has 4 - 2 epsilon parts
   in dimensional regularization); it is taken from outside and was worked by hand, not by this script.

Run:  python3 asymptotic_freedom.py           (about 2 minutes)
"""
import itertools
import json
import os
import time
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp

import vacuum_polarization as vp

HERE = os.path.dirname(os.path.abspath(__file__))


# ---- the group ---------------------------------------------------------------------------------------------------------
def generators(n):
    """T^a with tr(T^a T^b) = delta / 2"""
    T = []
    for i in range(n):
        for j in range(i + 1, n):
            A = np.zeros((n, n), dtype=complex); A[i, j] = A[j, i] = 0.5; T.append(A)
            B = np.zeros((n, n), dtype=complex); B[i, j] = -0.5j; B[j, i] = 0.5j; T.append(B)
    for r in range(1, n):
        D = np.zeros((n, n), dtype=complex)
        for i in range(r):
            D[i, i] = 1
        D[r, r] = -r
        T.append(D / np.sqrt(2 * r * (r + 1)))
    return T


def expi(q):
    """exp(i q) for a hermitian q"""
    w, v = np.linalg.eigh(q)
    return (v * np.exp(1j * w)) @ v.conj().T


class Group:
    def __init__(self, n):
        self.n, self.T = n, generators(n)
        self.dim = len(self.T)
        T = self.T
        self.anti = [[(T[a] @ T[b] + T[b] @ T[a]) / 2 for b in range(self.dim)] for a in range(self.dim)]
        self.comm = [[T[a] @ T[b] - T[b] @ T[a] for b in range(self.dim)] for a in range(self.dim)]

    def Ad(self, V):
        Vi = V.conj().T
        return np.array([[2 * np.trace(self.T[a] @ V @ self.T[b] @ Vi).real for b in range(self.dim)] for a in range(self.dim)])

    def forms(self, V):
        S = np.array([[np.trace(self.anti[a][b] @ V).real for b in range(self.dim)] for a in range(self.dim)])
        A = np.array([[np.trace(self.comm[a][b] @ V).real for b in range(self.dim)] for a in range(self.dim)])
        return S, A

    def face(self, V):
        """the 4 x 4 blocks M_ij of the second-order cost of one face, s_2 = sum q_i M_ij q_j; V: its four edge turns"""
        V1, V2, V3, V4 = V
        P = [np.eye(self.n), V1, V1 @ V2 @ V3.conj().T, V1 @ V2 @ V3.conj().T @ V4.conj().T]
        R = [self.Ad(x) for x in P]
        S, A = self.forms(P[3])
        e = [1, 1, -1, -1]
        return [[e[i] * e[j] * (R[i].T @ S @ R[j] + (R[i].T @ A @ R[j] if i < j else 0)) for j in range(4)] for i in range(4)]

    def face_cost(self, V, q):
        """2 (n - Re tr F) for the face with edge turns exp(i q_i) V_i"""
        U = [expi(sum(c * t for c, t in zip(q[i], self.T))) @ V[i] for i in range(4)]
        return 2 * (self.n - np.trace(U[0] @ U[1] @ U[2].conj().T @ U[3].conj().T).real)

    def random(self, rng, size=1.0):
        return expi(sum(c * t for c, t in zip(rng.normal(0, size, self.dim), self.T)))


def check_face(G, rng, trials=3, h=1e-3):
    worst = 0.0
    for _ in range(trials):
        V = [G.random(rng) for _ in range(4)]
        M = G.face(V)
        q = rng.normal(0, 1, (4, G.dim))
        quad = sum(q[i] @ M[i][j] @ q[j] for i in range(4) for j in range(4))
        f = lambda e: G.face_cost(V, e * q)
        num = (-f(2 * h) + 16 * f(h) - 30 * f(0) + 16 * f(-h) - f(-2 * h)) / (12 * h * h) / 2
        worst = max(worst, abs(num - quad) / abs(quad))
    return worst


# ---- the fluctuation operator on a cell of N sites, at one momentum ----------------------------------------------------
def background(G, N, theta, Hdir):
    """U[x][mu] on the cell: the wave on the edges of direction 1"""
    one = np.eye(G.n, dtype=complex)
    return [[expi(theta * np.cos(2 * np.pi * x / N) * Hdir) if mu == 1 else one for mu in range(4)] for x in range(N)]


def operators(G, U, p, m2):
    """A = H + G G^T + m^2 and C = G^T G + m^2 at the momentum p; fluctuations q_mu(x) = exp(i p x) u_mu(x_0 mod N)"""
    N, dim = len(U), G.dim
    ph = np.exp(1j * np.asarray(p))
    H = np.zeros((N * 4 * dim, N * 4 * dim), dtype=complex)
    Gm = np.zeros((N * 4 * dim, N * dim), dtype=complex)
    blk = lambda x, mu: slice(((x % N) * 4 + mu) * dim, ((x % N) * 4 + mu + 1) * dim)
    for x in range(N):
        for mu in range(4):
            xm = x + (mu == 0)
            for nu in range(mu + 1, 4):
                xn = x + (nu == 0)
                V = [U[x][mu], U[xm % N][nu], U[xn % N][mu], U[x][nu]]
                M = G.face(V)
                where = [(x, mu, 1.0), (xm, nu, ph[mu]), (xn, mu, ph[nu]), (x, nu, 1.0)]
                for i in range(4):
                    for j in range(4):
                        xi, ci, fi = where[i]
                        xj, cj, fj = where[j]
                        H[blk(xi, ci), blk(xj, cj)] += np.conj(fi) * fj * (M[i][j] + M[j][i].T)
            row = blk(x, mu)
            Gm[row, (x % N) * dim:(x % N + 1) * dim] += np.eye(dim)
            Gm[row, (xm % N) * dim:(xm % N + 1) * dim] += -ph[mu] * G.Ad(U[x][mu])
    return H, Gm


def gamma_one(G, U, p, m2):
    H, Gm = operators(G, U, p, m2)
    A = H + Gm @ Gm.conj().T + m2 * np.eye(H.shape[0])
    C = Gm.conj().T @ Gm + m2 * np.eye(Gm.shape[1])
    return 0.5 * np.linalg.slogdet(A)[1] - np.linalg.slogdet(C)[1]


def grid(shape):
    return list(itertools.product(*[2 * np.pi * np.arange(n) / n for n in shape]))


def pi_direct(G, N, Hdir, m2, shape, h=0.04):
    """(1 / sites) d^2/dtheta^2 of the two log det, with theta changed by hand; the grid must hold p_0 + 2 pi / N"""
    f = {}
    for t in (0.0, h, 2 * h):
        U = background(G, N, t, Hdir)
        f[t] = np.mean([gamma_one(G, U, p, m2) for p in grid(shape)]) / N
    d1 = 2 * (f[h] - f[0.0]) / h ** 2                                # Gamma is even in theta
    d2 = 2 * (f[2 * h] - f[0.0]) / (2 * h) ** 2
    return (4 * d1 - d2) / 3


def check_free(G, rng):
    """with no background: H + G G^T = k^2, and H G = 0"""
    U = background(G, 1, 0.0, G.T[-1])
    p = rng.uniform(0, 6.28, 4)
    H, Gm = operators(G, U, p, 0.0)
    k2 = sum(2 - 2 * np.cos(p))
    return np.abs(H + Gm @ Gm.conj().T - k2 * np.eye(H.shape[0])).max(), np.abs(H @ Gm).max()


def mesh_cost(G, L, U):
    """the cost of a whole periodic mesh; U[site][mu]"""
    sites = list(itertools.product(*[range(l) for l in L]))
    tot = 0.0
    for x in sites:
        for mu in range(4):
            xm = tuple((x[i] + (i == mu)) % L[i] for i in range(4))
            for nu in range(mu + 1, 4):
                xn = tuple((x[i] + (i == nu)) % L[i] for i in range(4))
                F = U[x][mu] @ U[xm][nu] @ U[xn][mu].conj().T @ U[x][nu].conj().T
                tot += 2 * (G.n - np.trace(F).real)
    return tot


def check_mesh(G, rng, L=(3, 2, 2, 1), theta=0.7, h=1e-3):
    """q H q / 2 summed over the momenta of the mesh against the cost of the mesh itself"""
    N = L[0]
    Hdir = G.T[-1]
    bg = background(G, N, theta, Hdir)
    sites = list(itertools.product(*[range(l) for l in L]))
    q = {x: rng.normal(0, 1, (4, G.dim)) for x in sites}

    def cost(e):
        U = {x: [expi(e * sum(c * t for c, t in zip(q[x][mu], G.T))) @ bg[x[0]][mu] for mu in range(4)] for x in sites}
        return mesh_cost(G, L, U)
    num = (-cost(2 * h) + 16 * cost(h) - 30 * cost(0) + 16 * cost(-h) - cost(-2 * h)) / (12 * h * h) / 2
    quad = 0.0
    for p in itertools.product([0.0], *[2 * np.pi * np.arange(l) / l for l in L[1:]]):
        u = np.zeros(N * 4 * G.dim, dtype=complex)
        for x in sites:
            u[(x[0] * 4) * G.dim:(x[0] * 4 + 4) * G.dim] += (np.exp(-1j * np.dot(p[1:], x[1:])) * q[x]).ravel()
        Hm, _ = operators(G, bg, p, 0.0)
        quad += (u.conj() @ Hm @ u).real / 2 / (L[1] * L[2] * L[3])
    return num, quad


# ---- SU(2): the charged part on plane waves, to second order in theta ---------------------------------------------------
xs = sp.symbols("x0:4", positive=True)            # exp(i p_mu); "positive" only so that conjugation leaves them alone
K, X, TH = sp.symbols("K X theta", positive=True)   # exp(i k), exp(i k x_0), theta
SIGN = 1


def conj(e):
    return sp.conjugate(e).xreplace({**{v: 1 / v for v in xs}, K: 1 / K})


def pick(e, order, n):
    """the coefficient of theta^order X^n"""
    return sp.expand(sp.expand(e).coeff(TH, order)).coeff(X, n)


def symbol(n, charge, tad=sp.Rational(1, 8)):
    """the cost of the charged part between a wave of momentum p and one of momentum p + n k, and the same for G^T G"""
    c0, c1 = (X + 1 / X) / 2, (K * X + 1 / (K * X)) / 2
    wave = lambda lam, moved: TH * (c1 if moved else c0) if lam == 1 else sp.Integer(0)
    E = lambda a: 1 + sp.I * a - a ** 2 / 2
    ket = lambda lam: xs[lam]
    bra = lambda lam: 1 / (xs[lam] * (K ** n if lam == 0 else 1))
    A = sp.zeros(4)
    for mu in range(4):
        for nu in range(mu + 1, 4):
            a = [wave(mu, False), wave(nu, mu == 0), wave(mu, nu == 0), wave(nu, False)]
            flux = a[0] + a[1] - a[2] - a[3]
            carry = [0, charge * a[0], charge * (a[0] + a[1] - a[2]), charge * flux]
            comp, pos, e = [mu, nu, mu, nu], [None, mu, nu, None], [1, 1, -1, -1]
            kt = [E(carry[i]) * (ket(pos[i]) if pos[i] is not None else 1) for i in range(4)]
            br = [E(-carry[i]) * (bra(pos[i]) if pos[i] is not None else 1) for i in range(4)]
            cosf, sinf = 1 - tad * flux ** 2, charge * flux / 2
            for i in range(4):
                for j in range(4):
                    term = cosf * e[i] * e[j] * br[i] * kt[j]
                    if i != j:
                        term += (1 if i < j else -1) * SIGN * sinf * e[i] * e[j] * br[i] * kt[j] / sp.I
                    A[comp[i], comp[j]] += term
    gk = [1 - E(-charge * wave(mu, False)) / xs[mu] for mu in range(4)]
    gb = [1 - E(charge * wave(mu, False)) * xs[mu] * (K ** n if mu == 0 else 1) for mu in range(4)]
    for i in range(4):
        for j in range(4):
            A[i, j] += gb[i] * gk[j]
    C = sum((1 - E(-charge * wave(mu, False)) * bra(mu)) * (1 - E(charge * wave(mu, False)) * ket(mu)) for mu in range(4))
    return A, C


def pieces():
    """A1(p + k, p), tr A2(p, p) for the charged part; the same for the charged scalar of G^T G; tr A2 of the neutral part"""
    A, C = symbol(1, 1)
    A1 = A.applyfunc(lambda e: pick(e, 1, 1))
    C1 = pick(C, 1, 1)
    A, C = symbol(0, 1)
    A0 = A.applyfunc(lambda e: pick(e, 0, 0))
    trA2 = 2 * sum(pick(A[i, i], 2, 0) for i in range(4))
    C2 = 2 * pick(C, 2, 0)
    An, _ = symbol(0, 0)
    trN2 = 2 * sum(pick(An[i, i], 2, 0) for i in range(4))
    return dict(A0=A0, A1=A1, trA2=sp.expand(trA2), C1=C1, C2=sp.expand(C2), trN2=sp.expand(trN2))


class Formula:
    def __init__(self):
        self.s = pieces()
        k2 = sum(2 - v - 1 / v for v in xs)
        assert sp.expand(self.s["A0"] - k2 * sp.eye(4)) == sp.zeros(4)
        args = list(xs) + [K]
        self.fA1 = sp.lambdify(args, list(self.s["A1"]), "numpy")
        self.f = {n: sp.lambdify(args, self.s[n], "numpy") for n in ("trA2", "C1", "C2", "trN2")}

    def integrand(self, p, k, m2):
        """parts of Pi at the momenta p (arrays): gluon (charged and neutral) and the charged scalar"""
        x = [np.exp(1j * q) for q in p]
        Kv = np.exp(1j * k)
        E = m2 + sum(2 - 2 * np.cos(q) for q in p)
        Ep = E - (2 - 2 * np.cos(p[0])) + (2 - 2 * np.cos(p[0] + k))
        N1 = sum(np.abs(np.broadcast_to(v, E.shape)) ** 2 for v in self.fA1(*x, Kv))
        g = lambda n: np.broadcast_to(self.f[n](*x, Kv), E.shape).real
        vector = g("trA2") / E - 2 * N1 / (E * Ep) + 0.5 * g("trN2") / E
        scalar = g("C2") / E - 2 * np.abs(self.f["C1"](*x, Kv)) ** 2 / (E * Ep)
        return vector, scalar

    def delta(self, k, m2, n=48):
        """delta(1/g^2) for SU(2) and for one charged scalar, on a grid of n^4 momenta"""
        q = 2 * np.pi * np.arange(n) / n
        P3 = np.meshgrid(q, q, q, indexing="ij")
        v = sc = 0.0
        for p0 in q:
            a, b = self.integrand([np.full_like(P3[0], p0)] + P3, k, m2)
            v, sc = v + (a - 2 * b).mean() / n, sc + b.mean() / n
        return v / (1 - np.cos(k)), sc / (1 - np.cos(k))

    def pi(self, k, m2, shape):
        """Pi for SU(2) and for one charged scalar, as means over a grid of momenta"""
        P = np.meshgrid(*[2 * np.pi * np.arange(n) / n for n in shape], indexing="ij")
        v, sc = self.integrand(P, k, m2)
        two = 2 if abs(np.cos(k) + 1) < 1e-12 else 1                 # at wavelength 2 the wave and its mirror are one wave
        return two * float((v - 2 * sc).mean()), two * float(sc.mean())


# ---- the long wave: the coefficient of k^2, as integrals of Bessel functions -------------------------------------------
KK = 8


def k_series(e):
    """the coefficients of k^0, k^1, k^2 of a Laurent polynomial in K = exp(i k)"""
    P = sp.Poly(sp.expand(e * K ** KK), K)
    out = [sp.Integer(0)] * 3
    for (a,), c in P.terms():
        a -= KK
        out[0] += c
        out[1] += c * sp.I * a
        out[2] += -c * sp.Rational(a * a, 2)
    return out


def fold(e):
    """a Laurent polynomial in x_mu as {sorted |exponents|: coefficient}; the mean over p of x^l / E^n depends on these only"""
    P = sp.Poly(sp.expand(e * (xs[0] * xs[1] * xs[2] * xs[3]) ** KK), *xs)
    out = {}
    for ex, c in P.terms():
        key = tuple(sorted(abs(a - KK) for a in ex))
        out[key] = out.get(key, 0) + c
    res = {}
    for key, c in out.items():
        c = sp.nsimplify(sp.expand(c))
        assert sp.im(c) == 0
        if c != 0:
            res[key] = Fr(int(c.p), int(c.q))
    return res


def by_power(single, pair):
    """single / E - 2 pair / (E E') to the orders k^0 and k^2, as {power of 1/E: folded numerator}"""
    a, b = k_series(single), k_series(pair)
    d1, d2 = -sp.I * xs[0] + sp.I / xs[0], (xs[0] + 1 / xs[0]) / 2
    zero = {1: fold(a[0]), 2: fold(-2 * b[0])}
    two = {1: fold(a[2]), 2: fold(-2 * b[2]), 3: fold(2 * b[1] * d1 + 2 * b[0] * d2), 4: fold(-2 * b[0] * d1 ** 2)}
    return zero, two


def combine(*weighted):
    out = {}
    for w, terms in weighted:
        for n, d in terms.items():
            for key, c in d.items():
                out.setdefault(n, {})
                out[n][key] = out[n].get(key, 0) + w * c
    return out


def bessel_series(nu, order):
    """sqrt(4 pi sigma) exp(-2 sigma) I_nu(2 sigma) as a series in 1/sigma, exact"""
    out, a = [], Fr(1)
    for r in range(order):
        if r:
            a *= Fr(4 * nu * nu - (2 * r - 1) ** 2, 8 * r)
        out.append(a * Fr((-1) ** r, 2 ** r))
    return out


class Long:
    """h(sigma), with  delta(m^2) = integral of exp(-sigma m^2) h(sigma)  for a wave of infinite length"""

    def __init__(self, terms, order=44):
        self.terms, self.order = terms, order
        self.top = max(max(key) for d in terms.values() for key in d)
        ser = [bessel_series(nu, order) for nu in range(self.top + 1)]
        mul = lambda u, v: [sum(u[i] * v[r - i] for i in range(r + 1)) for r in range(order)]
        self.H = {}                                                   # 16 pi^2 h = sum over powers of sigma
        cache = {}
        for n, d in terms.items():
            for key, c in d.items():
                if key not in cache:
                    cache[key] = mul(mul(ser[key[0]], ser[key[1]]), mul(ser[key[2]], ser[key[3]]))
                for r, v in enumerate(cache[key]):
                    pw = n - 3 - r
                    self.H[pw] = self.H.get(pw, 0) + 2 * c * v / sp.factorial(n - 1).p
        self.flat = [(n, key, mp.mpf(c.numerator) / c.denominator) for n, d in terms.items() for key, c in d.items()]

    def diverging(self):
        return [self.H.get(pw, 0) for pw in (1, 0)]

    def h(self, s):
        Fs = [vp.F(nu, s) for nu in range(self.top + 1)]
        tot = {}
        for n, key, c in self.flat:
            tot[n] = tot.get(n, 0) + c * Fs[key[0]] * Fs[key[1]] * Fs[key[2]] * Fs[key[3]]
        return 2 * sum(v * mp.mpf(s) ** (n - 1) / mp.factorial(n - 1) for n, v in tot.items())

    def coefficient(self, r):
        c = self.H.get(-r, Fr(0))
        return mp.mpf(c.numerator) / c.denominator / (16 * mp.pi ** 2)

    def limit(self, S=400):
        """delta = c1 ln(1/m^2) + c0 as m -> 0"""
        c1 = self.coefficient(1)
        cuts = [1, 2, 4, 8, 16, 32, 64, 128, 256, S]
        lo = mp.quad(self.h, [0, mp.mpf(1) / 4, 1])
        mid = mp.quad(lambda s: self.h(s) - c1 / s, cuts)
        hi = sum(self.coefficient(r) / ((r - 1) * mp.mpf(S) ** (r - 1)) for r in range(2, self.order - 8))
        return self.H.get(-1, Fr(0)), c1, lo + mid + hi - mp.euler * c1

    def at(self, m2, S=200):
        """delta at the mass m^2"""
        m2 = mp.mpf(m2)
        cuts = [0, mp.mpf(1) / 4, 1, 2, 4, 8, 16, 32, 64, 128, S]
        body = mp.quad(lambda s: mp.exp(-s * m2) * self.h(s), cuts)
        tail = sum(self.coefficient(r) * m2 ** (r - 1) * mp.gammainc(1 - r, m2 * S) for r in range(1, self.order - 8))
        return body + tail


def main():
    out = {}
    rng = np.random.default_rng(1)
    G2, G3 = Group(2), Group(3)
    print("1. the second-order cost of one face against the cost itself (largest relative difference in 3 random faces)")
    out["face"] = {n: check_face(G, rng) for n, G in ((2, G2), (3, G3))}
    print("   " + ", ".join(f"SU({n}): {v:.1e}" for n, v in out["face"].items()))
    print("2. q H q / 2 summed over the momenta of a mesh of 3 x 2 x 2 x 1 sites against the cost of the mesh, theta = 0.7")
    out["mesh"] = {n: check_mesh(G, rng) for n, G in ((2, G2), (3, G3))}
    print("   " + ", ".join(f"SU({n}): {a:.8f} against {b:.8f}" for n, (a, b) in out["mesh"].items()))
    print("3. with no background: the largest entry of H + G G^T - k^2, and of H G")
    out["free"] = {n: check_free(G, rng) for n, G in ((2, G2), (3, G3))}
    print("   " + ", ".join(f"SU({n}): {a:.1e}, {b:.1e}" for n, (a, b) in out["free"].items()))

    F = Formula()
    print("4. SU(2): Pi from the formula against the two log det with theta changed by hand, m^2 = 0.8")
    out["direct"] = []
    for N, shape in ((3, (3, 2, 2, 1)), (4, (4, 3, 1, 2)), (2, (4, 2, 3, 1))):
        d, f = pi_direct(G2, N, G2.T[-1], 0.8, shape, h=0.01), F.pi(2 * np.pi / N, 0.8, shape)[0]
        out["direct"].append(dict(N=N, grid=shape, logdet=d, formula=f))
        print(f"   wavelength {N}, momenta {shape}: log det {d:.10f}, formula {f:.10f}, difference {abs(d - f):.1e}")

    print("5. SU(3): the two log det against the sum over roots, wavelength 3, momenta (3, 2, 2, 1), m^2 = 0.8")
    shape, k, m2 = (3, 2, 2, 1), 2 * np.pi / 3, 0.8
    P = np.meshgrid(*[2 * np.pi * np.arange(n) / n for n in shape], indexing="ij")
    t = float(((4 - 2 * np.cos(P[0]) - 2 * np.cos(P[1])) / (m2 + sum(2 - 2 * np.cos(q) for q in P))).mean())
    pi2 = F.pi(k, m2, shape)[0]
    roots = 1.5 * (pi2 + 0.375 * (1 - np.cos(k)) * t) - (8 / 12) * (1 - np.cos(k)) * t
    out["su3"] = []
    T3, T8 = G3.T[6], G3.T[7]
    for name, Hd in (("diag(1, -1, 0)/2", T3), ("diag(1, 1, -2)/sqrt(12)", T8), ("a mixture of the two", 0.6 * T3 + 0.8 * T8)):
        d = pi_direct(G3, 3, Hd, m2, shape, h=0.01)
        out["su3"].append(dict(direction=name, logdet=d, roots=roots))
        print(f"   H = {name}: log det {d:.10f}, sum over roots {roots:.10f}, difference {abs(d - roots):.1e}")

    v, sc = F.pi(0.0, 1.0, (24, 24, 24, 24))
    print(f"6. a wave of infinite length is no field: Pi at k = 0, m^2 = 1, on 24^4 momenta: SU(2) {v:.1e}, charged scalar {sc:.1e}")
    out["ward"] = [v, sc]

    S = F.s
    N1 = sp.expand(sum(S["A1"][i, j] * conj(S["A1"][i, j]) for i in range(4) for j in range(4)))
    v0, v2 = by_power(S["trA2"] + S["trN2"] / 2, N1)
    s0, s2 = by_power(S["C2"], sp.expand(S["C1"] * conj(S["C1"])))
    mp.mp.dps = 50
    Ls, Lg = Long(s2), Long(combine((1, v2), (-2, s2)))
    Lz, Lt = Long(combine((1, v0), (-2, s0))), Long({1: {(0, 0, 0, 0): Fr(1, 2)}})
    print("7. the long wave. With F_n = exp(-2 sigma) I_n(2 sigma), delta = integral of exp(-sigma m^2) h(sigma), and for SU(2)")
    for n, d in sorted(Lg.terms.items()):
        print(f"      2 sigma^{n - 1}/{sp.factorial(n - 1)} x [" + " + ".join(f"({c}) F{k[0]} F{k[1]} F{k[2]} F{k[3]}" for k, c in d.items()) + "]")
    print(f"   the terms of order k^0 cancel at every sigma: {[mp.nstr(Lz.h(x), 3) for x in (0.3, 2, 17)]} at sigma = 0.3, 2, 17")
    print(f"   the coefficients of sigma^1 and sigma^0 in h at large sigma: scalar {Ls.diverging()}, SU(2) {Lg.diverging()}")
    t0 = time.time()
    (fs, c1s, c0s), (fg, c1g, c0g) = Ls.limit(), Lg.limit()
    print(f"   charged scalar: delta = c1 ln(1/m^2) + c0, c1 = ({fs})/(16 pi^2) exactly; predicted 1/3;  c0 = {mp.nstr(c0s, 40)}")
    print(f"   SU(2):          delta = c1 ln(1/m^2) + c0, c1 = ({fg})/(16 pi^2) exactly; predicted -22/3;  c0 = {mp.nstr(c0g, 40)}"
          f"   ({time.time() - t0:.0f} s)")
    for n in (2, 3):
        c0n = n * (c0g + mp.mpf(3) / 16) / 2 - mp.mpf(n * n - 1) / (8 * n)
        print(f"   SU({n}): delta = -({sp.Rational(11 * n, 3)}) ln(1/m^2)/(16 pi^2) + {mp.nstr(c0n, 30)}")
    k1 = 4 * mp.pi * (mp.mpf(1) / 32 - 1 / (48 * mp.pi ** 2) - c0g / 2)
    print(f"   reference: 4 pi (1/32 - 1/(48 pi^2) - c0/2) = {mp.nstr(k1, 30)};  Luescher and Weisz: k1 = 2.135730074078457(2)")
    lam = {n: mp.exp((k1 * n - mp.pi / (2 * n)) * 6 * mp.pi / (11 * n)) for n in (2, 3)}
    print(f"   the ratio of the scale of the MS-bar scheme to the scale of the mesh: SU(2) {mp.nstr(lam[2], 12)}, SU(3) {mp.nstr(lam[3], 12)};"
          f"  Luescher and Weisz for SU(3): 28.80934(1)")
    _, _, c0e, Z0, Z1 = vp.long_wave()
    mp.mp.dps = 50
    names = ["c0", "1", "Z0", "Z1", "1/pi^2", "ln2/pi^2"]
    rels = {}
    for nm, c0 in (("scalar", c0s), ("SU(2)", c0g)):
        basis = [c0, mp.mpf(1), Z0, Z1, 1 / mp.pi ** 2, mp.log(2) / mp.pi ** 2]
        rel = mp.pslq(basis, maxcoeff=10 ** 6, maxsteps=10 ** 6, tol=mp.mpf(10) ** -40)
        rels[nm] = rel
        if rel:
            res = abs(sum(r * b for r, b in zip(rel, basis)))
            expr = " + ".join(f"({sp.Rational(-r, rel[0])}) {n}" for r, n in zip(rel[1:], names[1:]) if r)
            print(f"   {nm}: c0 = {expr},  residue {mp.nstr(res, 3)}")
            out.setdefault("residues", {})[nm] = mp.nstr(res, 3)
        else:
            print(f"   {nm}: no whole-number relation among {names} with coefficients up to 10^6")
    closed = 4 * mp.pi * (mp.mpf(1) / 16 - 1 / (48 * mp.pi ** 2) + mp.mpf(7) / 24 * Z0 + mp.mpf(11) / 12 * mp.log(2) / mp.pi ** 2)
    print(f"   so k1 = 4 pi [1/16 - 1/(48 pi^2) + (7/24) Z0 + (11/12) ln 2 / pi^2] = {mp.nstr(closed, 40)}, with Z0 = 3 L(6.4.a.a, 2)/pi^2")
    out["scales"] = {str(n): mp.nstr(v, 20) for n, v in lam.items()}
    out["k1_closed"] = mp.nstr(closed, 45)
    out["long"] = dict(scalar=dict(c1=str(fs), c0=mp.nstr(c0s, 45)), su2=dict(c1=str(fg), c0=mp.nstr(c0g, 45)), k1=mp.nstr(k1, 30),
                       relations=rels, terms={str(n): {str(k): str(c) for k, c in d.items()} for n, d in Lg.terms.items()})

    print("8. delta(1/g^2) for SU(2): the amount the gluons add to 1/g^2 of a gear of wavelength N")
    masses = [4.0, 1.0, 0.25, 0.0625, 0.01, 0.001, 0.0001]
    print("   N \\ m^2 " + "".join(f"{m:>12g}" for m in masses))
    table = {}
    for N in (2, 3, 4, 8, 16, 64):
        table[N] = [F.delta(2 * np.pi / N, m, 48 if m >= 1 else 64)[0] for m in masses[:3]]
        print(f"   {N:>7d} " + "".join(f"{x:12.8f}" for x in table[N]))
    mp.mp.dps = 25
    long2 = [Lg.at(m) for m in masses]
    tt = [Lt.at(m) for m in masses]                                   # the mean of 1 / (m^2 + k^2)
    tt = [(1 - mp.mpf(m) * z) / 2 for m, z in zip(masses, tt)]
    long3 = [1.5 * (d + 0.375 * t) - mp.mpf(2) / 3 * t for d, t in zip(long2, tt)]
    longs = [Ls.at(m) for m in masses]
    print("   long    " + "".join(f"{float(x):12.8f}" for x in long2))
    print("   SU(3), long wave      " + "".join(f"{float(x):12.8f}" for x in long3))
    print("   charged scalar, long  " + "".join(f"{float(x):12.8f}" for x in longs))
    print("   electron, long        " + "".join(f"{2 * float(vp.dbeta_long(m)):12.8f}" for m in masses))
    m = masses[-1]
    print(f"   at m^2 = {m:g}: SU(2) long {float(long2[-1]):.10f}, c1 ln(1/m^2) + c0 = {float(c1g * mp.log(1 / mp.mpf(m)) + c0g):.10f}")
    out["table"] = dict(masses=masses, su2={str(k): v for k, v in table.items()}, su2_long=[float(x) for x in long2],
                        su3_long=[float(x) for x in long3], scalar_long=[float(x) for x in longs])
    json.dump(out, open(os.path.join(HERE, "asymptotic_freedom.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
