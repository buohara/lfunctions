"""The gluon field of SU(3) on the 4D mesh: the stencil of F = dA + A^A, its constraints cell by cell, and what A^A does.

The gear form. A step along an edge carries a turn U in SU(3), a rotor that mixes the three copies of the quark:
T_mu = U_mu(x) (shift along mu). The steps do not commute, T_mu T_nu = F_mu,nu T_nu T_mu, and the gear F on a face is
a 3 x 3 array in SU(3). The turns are coordinates; F, up to a change of frame, is the field.

Part 1. The stencil, exactly. With A = U - 1 on every edge (9 entries, of which 8 are free: A + A^+ + A A^+ = 0 and
det(1 + A) = 1),

    T_mu T_nu - T_nu T_mu = (F - 1) T_nu T_mu = (dA + A^A) (shift along mu and nu)

    (dA)_mu,nu  = A_nu(x + mu) - A_nu(x) - A_mu(x + nu) + A_mu(x)              4 terms, one for each edge of the face
    (A^A)_mu,nu = A_mu(x) A_nu(x + mu) - A_nu(x) A_mu(x + nu)                  2 terms, one for each path round the face

Entry (a, c) of A^A is the sum over the copy b at the middle corner: copy a leaves x and arrives as copy c at the far
corner, having been copy b on the way. Source: the definition of the steps; nothing is expanded. Limit: for the circle
group the same six terms hold and (F - 1) U U is exp(i curl) - 1 times a phase; for small turns U = exp(i eps a) the
8 parts obey Phi^a = eps (da)^a - eps^2 f^abc a^b a^c + ..., the textbook F.

Part 2. The constraints, cell by cell (8 numbers for each cell of the 4D mesh: 8, 32, 48, 32, 8 per site).

    vertex     change of frame g(x): U -> g(x) U g(x + mu)^-1, F -> g F g^-1; and the current is conserved with transport
    edge       the source law: sum over the 6 faces at the edge of [P F_mu,nu(x) - (P F_mu,nu carried from x - nu)] = J
               with P F the hermitian traceless part of F / i (the sine of the gear)
    face       F is the gear of the two steps
    cube       the two ways to reorder three steps agree:
               F_mu,nu (T_nu F_mu,rho T_nu^-1) F_nu,rho = (T_mu F_nu,rho T_mu^-1) F_mu,rho (T_rho F_mu,nu T_rho^-1)
    hypercube  the cube identities of a hypercube are tied by one identity; and the gears of two faces at a vertex do
               not commute, so a gear carried round a face comes back turned by that face's gear: flux turns flux

Part 3. What A^A does, three measured consequences.
 a. The constant wave. On the mesh of 2^4 sites the number of independent F is 45 for each photon (64 - 15 frames - 4
    constant waves). Prediction: SU(3) at A = 0 has 8 x 45 = 360, at a general field 24 x 16 = 384 (the constant waves
    cost), and 378 at a constant field in one torus (126 frames, 8 constant waves left).
 b. A gluon in a uniform gear. The second-order cost of a small change q of the turns around a uniform gear of N teeth.
    Prediction from the continuum (Landau levels, quoted from memory): the lowest level of a part of charge 1 and spin
    s is phi (1 - 2 s) for a gear angle phi = 2 pi / N: + phi for a scalar, 0 for the electron, - phi for the gluon. A
    negative level puts the top of the gluon's band above the massless value M = 8.
 c. The number of negative levels: the number of flux quanta through the plane for each root, |charge| k L_1.

Run:  python3 su3_stencil.py            (about 1 minute)
"""
import itertools
import json
import os

import numpy as np
import scipy.linalg as sla

import asymptotic_freedom as af
import ga

HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(20261221)


# ---- fields on a periodic mesh: U[mu] has shape L + (n, n) ---------------------------------------------------------------
def dag(a):
    return np.conj(np.swapaxes(a, -1, -2))


def sh(a, mu, by=1):
    """the field at x + by * mu"""
    return np.roll(a, -by, axis=mu)


def herm(G, c):
    return np.einsum("...a,aij->...ij", c, np.array(G.T))


def expi(q):
    w, v = np.linalg.eigh(q)
    return (v * np.exp(1j * w)[..., None, :]) @ dag(v)


def logi(F):
    """the hermitian Phi with F = exp(i Phi), for F near 1"""
    w, v = np.linalg.eig(F)
    return (v * np.angle(w)[..., None, :]) @ np.linalg.inv(v)


def random_field(G, L, size):
    a = rng.normal(0, size, (4,) + tuple(L) + (G.dim,))
    return a, expi(herm(G, a))


def loop(U, mu, nu):
    return U[mu] @ sh(U[nu], mu) @ dag(sh(U[mu], nu)) @ dag(U[nu])


def proj(X):
    """the hermitian traceless part of X / i: the sine of a gear"""
    Y = (X - dag(X)) / 2j
    n = X.shape[-1]
    return Y if n == 1 else Y - np.trace(Y, axis1=-2, axis2=-1)[..., None, None] * np.eye(n) / n


def cost(G, U):
    return sum(2 * (G.n - np.trace(loop(U, mu, nu), axis1=-2, axis2=-1).real).sum() for mu in range(4) for nu in range(mu + 1, 4))


# ---- part 1: the stencil ------------------------------------------------------------------------------------------------------
def stencil(G, L=(3, 3, 2, 2)):
    out = {}
    _, U = random_field(G, L, 1.0)
    A = U - np.eye(G.n)
    worst = [0.0, 0.0, 0.0]
    for mu, nu in itertools.permutations(range(4), 2):
        C = U[mu] @ sh(U[nu], mu) - U[nu] @ sh(U[mu], nu)
        dA = sh(A[nu], mu) - A[nu] - sh(A[mu], nu) + A[mu]
        AA = A[mu] @ sh(A[nu], mu) - A[nu] @ sh(A[mu], nu)
        F = loop(U, mu, nu)
        worst[0] = max(worst[0], np.abs(C - dA - AA).max())
        worst[1] = max(worst[1], np.abs(C - (F - np.eye(G.n)) @ U[nu] @ sh(U[mu], nu)).max())
        worst[2] = max(worst[2], np.abs(AA).max() / np.abs(dA).max())
    out["six_terms"] = worst[0]
    out["gear"] = worst[1]
    out["unit"] = max(np.abs(A + dag(A) + A @ dag(A)).max(), np.abs(np.linalg.det(np.eye(G.n) + A) - 1).max() if G.n > 1 else 0.0)
    # the 8 parts for small turns: Phi = eps da + (i eps^2 / 2) sum_{i<j} [X_i, X_j] + order eps^3
    a, _ = random_field(G, L, 1.0)
    first, second = [], []
    for eps in (0.08, 0.04, 0.02):
        U = expi(herm(G, eps * a))
        h = herm(G, a)
        e1 = e2 = 0.0
        for mu, nu in itertools.combinations(range(4), 2):
            X = [h[mu], sh(h[nu], mu), -sh(h[mu], nu), -h[nu]]
            lin = sum(X)
            quad = sum(X[i] @ X[j] - X[j] @ X[i] for i in range(4) for j in range(i + 1, 4))
            Phi = logi(loop(U, mu, nu))
            e1 = max(e1, np.abs(Phi - eps * lin).max())
            e2 = max(e2, np.abs(Phi - eps * lin - 0.5j * eps ** 2 * quad).max())
        first.append(e1 / eps ** 2)
        second.append(e2 / eps ** 3)
    out["after_curl_over_eps2"], out["after_wedge_over_eps3"] = first, second
    # which pairs of the 8 parts feed which: the triples with f^abc not 0
    T = G.T
    f = np.array([[[(-2j * np.trace((T[a] @ T[b] - T[b] @ T[a]) @ T[c])).real for c in range(G.dim)] for b in range(G.dim)]
                  for a in range(G.dim)])
    out["triples"] = [(a + 1, b + 1, c + 1) for a, b, c in itertools.combinations(range(G.dim), 3) if abs(f[a, b, c]) > 1e-12]
    return out


def levels(G, eps, L=(3, 3, 2, 2)):
    """level 1: the gears of the faces at a vertex; level k + 1: the gears between pairs of gears of level k"""
    _, U = random_field(G, L, eps)
    cur = [loop(U, mu, nu) for mu, nu in itertools.combinations(range(4), 2)]
    sizes = []
    for _ in range(4):
        sizes.append(float(np.mean([np.abs(g - np.eye(G.n)).max(axis=(-1, -2)).mean() for g in cur])))
        pairs = list(itertools.combinations(range(len(cur)), 2))[:6]
        cur = [cur[i] @ cur[j] @ dag(cur[i]) @ dag(cur[j]) for i, j in pairs]
    return sizes


# ---- part 2: the constraints ----------------------------------------------------------------------------------------------------
def constraints(G, L=(3, 3, 2, 2)):
    out = {}
    one = np.eye(G.n)
    _, U = random_field(G, L, 1.0)
    # vertex: change of frame
    _, g = random_field(G, L, 1.0)
    g = g[0]
    V = np.array([g @ U[mu] @ dag(sh(g, mu)) for mu in range(4)])
    out["frame"] = max(np.abs(loop(V, mu, nu) - g @ loop(U, mu, nu) @ dag(g)).max() for mu, nu in itertools.combinations(range(4), 2))
    out["frame_cost"] = abs(cost(G, V) - cost(G, U))
    # cube: the two ways to reorder three steps, and the same statement for dA + A^A
    carry = lambda mu, X: U[mu] @ sh(X, mu) @ dag(U[mu])
    C = lambda mu, nu: U[mu] @ sh(U[nu], mu) - U[nu] @ sh(U[mu], nu)
    worst = lin = photon = 0.0
    for mu, nu, rho in itertools.combinations(range(4), 3):
        lhs = loop(U, mu, nu) @ carry(nu, loop(U, mu, rho)) @ loop(U, nu, rho)
        rhs = carry(mu, loop(U, nu, rho)) @ loop(U, mu, rho) @ carry(rho, loop(U, mu, nu))
        worst = max(worst, np.abs(lhs - rhs).max())
        # without the carrying (the photon's form: the product of the six faces) the identity fails for SU(3)
        plain = loop(U, mu, nu) @ sh(loop(U, mu, rho), nu) @ loop(U, nu, rho) \
            - sh(loop(U, nu, rho), mu) @ loop(U, mu, rho) @ sh(loop(U, mu, nu), rho)
        photon = max(photon, np.abs(plain).max())
        jac = 0
        for a, b, c in ((mu, nu, rho), (nu, rho, mu), (rho, mu, nu)):
            jac = jac + U[a] @ sh(C(b, c), a) - C(b, c) @ sh(sh(U[a], b), c)
        lin = max(lin, np.abs(jac).max())
    out["cube"], out["cube_linear"], out["cube_without_carrying"] = worst, lin, photon
    # edge: the source law against the cost with one turn changed by hand
    K = []
    for mu in range(4):
        tot = 0
        for nu in range(4):
            if nu != mu:
                PF = proj(loop(U, mu, nu))
                tot = tot + PF - sh(dag(U[nu]) @ PF @ U[nu], nu, -1)
        K.append(tot)
    K = np.array(K)
    worst, h = 0.0, 1e-4
    for _ in range(6):
        mu, x, a = rng.integers(4), tuple(rng.integers(l) for l in L), rng.integers(G.dim)
        f = []
        for e in (h, -h):
            W = U.copy()
            W[(mu,) + x] = af.expi(e * G.T[a]) @ U[(mu,) + x]
            f.append(cost(G, W))
        num = (f[0] - f[1]) / (2 * h)
        worst = max(worst, abs(num - 2 * np.trace(G.T[a] @ K[(mu,) + x]).real))      # the circle's T is 1, not 1/2: same formula
    out["source"] = worst
    # vertex: the left side of the source law has no divergence, with transport
    div = sum(K[mu] - sh(dag(U[mu]) @ K[mu] @ U[mu], mu, -1) for mu in range(4))
    out["conservation"] = np.abs(div).max()
    out["conservation_without_carrying"] = np.abs(sum(K[mu] - sh(K[mu], mu, -1) for mu in range(4))).max()
    # the gear of two faces at a vertex
    F1, F2 = loop(U, 0, 1), loop(U, 2, 3)
    out["face_face"] = np.abs(F1 @ F2 - F2 @ F1).max()
    return out


def rank_of_F(G, U, h=1e-5):
    """the number of independent first-order changes of the gears for a change of the turns, and how many of them are
    changes of frame (F -> g F g^-1 moves a gear that is not 1)"""
    L = U.shape[1:5]
    sites = list(itertools.product(*[range(l) for l in L]))
    faces = lambda W: np.concatenate([loop(W, mu, nu).ravel() for mu, nu in itertools.combinations(range(4), 2)])

    def column(change):
        d = []
        for e in (h, -h):
            W = U.copy()
            change(W, e)
            d.append(faces(W))
        c = (d[0] - d[1]) / (2 * h)
        return np.concatenate([c.real, c.imag])

    def turn(mu, x, a):
        def f(W, e):
            W[(mu,) + x] = af.expi(e * G.T[a]) @ W[(mu,) + x]
        return f

    def frame(x, a):
        def f(W, e):
            g = af.expi(e * G.T[a])
            for mu in range(4):
                z = tuple((x[i] - (i == mu)) % L[i] for i in range(4))
                W[(mu,) + x] = g @ W[(mu,) + x]
                W[(mu,) + z] = W[(mu,) + z] @ dag(g)
        return f

    def rank(cols):
        sv = np.linalg.svd(np.array(cols), compute_uv=False)
        return int((sv > 1e-6 * max(sv[0], 1e-3)).sum())
    all_ = rank([column(turn(mu, x, a)) for mu in range(4) for x in sites for a in range(G.dim)])
    fr = rank([column(frame(x, a)) for x in sites for a in range(G.dim)])
    return all_, fr


def ranks():
    L = (2, 2, 2, 2)
    out = {}
    for n in (1, 2, 3):
        G = af.Group(n) if n > 1 else Circle()
        zero = np.broadcast_to(np.eye(G.n, dtype=complex), (4,) + L + (G.n, G.n)).copy()
        _, general = random_field(G, L, 0.7)
        row = {"at A = 0": rank_of_F(G, zero), "general field": rank_of_F(G, general)}
        if n > 1:
            th = rng.uniform(0, 6.28, (4, G.n))
            th -= th.mean(axis=1, keepdims=True)
            valley = zero * np.exp(1j * th)[:, None, None, None, None, :, None]
            row["constant field in one torus"] = rank_of_F(G, valley)
        out[n] = row
    return out


class Circle:
    n, dim = 1, 1
    T = [np.array([[1.0 + 0j]])]


# ---- the quark: three copies of the 16 parts, the full mesh derivative ---------------------------------------------------------------
def quark(G, L=(2, 2, 2, 2), sig=(1, -1, -1, -1)):
    out = {}
    _, U = random_field(G, L, 1.0)
    sites = list(itertools.product(*[range(l) for l in L]))
    idx = {x: k for k, x in enumerate(sites)}
    V, n = len(sites), G.n
    w = [np.array(ga.wedge(4, i, list(sig)), dtype=float) for i in range(4)]
    c = [np.array(ga.contract(4, i, list(sig)), dtype=float) for i in range(4)]

    def steps(U):
        T = np.zeros((4, V * n, V * n), dtype=complex)
        for mu in range(4):
            for x in sites:
                y = tuple((x[i] + (i == mu)) % L[i] for i in range(4))
                T[mu, idx[x] * n:idx[x] * n + n, idx[y] * n:idx[y] * n + n] += U[(mu,) + x]
        return T

    def nabla(T):
        I = np.eye(V * n)
        return sum(np.kron(w[i], T[i] - I) + np.kron(c[i], I - dag(T[i])) for i in range(4))
    T = steps(U)
    D = nabla(T)
    I = np.eye(V * n)
    com = lambda a, b: a @ b - b @ a
    hop = sum(np.kron(sig[i] * np.eye(16), T[i] + dag(T[i]) - 2 * I) for i in range(4))
    flux = sum(np.kron(w[i] @ w[j], com(T[i], T[j])) + np.kron(c[i] @ c[j], com(dag(T[i]), dag(T[j])))
               for i in range(4) for j in range(i + 1, 4))
    flux = flux - sum(np.kron(w[i] @ c[j], com(T[i], dag(T[j]))) for i in range(4) for j in range(4) if i != j)
    out["square"] = np.abs(D @ D - hop - flux).max()
    out["flux_part"] = np.abs(flux).max()
    T1 = steps(np.broadcast_to(np.eye(n, dtype=complex), U.shape).copy())
    D1 = nabla(T1)
    out["no_field"] = np.abs(D1 @ D1 - sum(np.kron(sig[i] * np.eye(16), T1[i] + dag(T1[i]) - 2 * I) for i in range(4))).max()

    # the current on an edge, and its conservation with transport on a solution
    def dD(x, mu, X):
        """the first-order change of nabla when the turn on the edge (x, mu) is multiplied by exp(i eps X)"""
        y = tuple((x[i] + (i == mu)) % L[i] for i in range(4))
        E, E2 = np.zeros((V * n, V * n), dtype=complex), np.zeros((V * n, V * n), dtype=complex)
        E[idx[x] * n:idx[x] * n + n, idx[y] * n:idx[y] * n + n] = X @ U[(mu,) + x]
        E2[idx[y] * n:idx[y] * n + n, idx[x] * n:idx[x] * n + n] = dag(U[(mu,) + x]) @ X
        return 1j * (np.kron(w[mu], E) + np.kron(c[mu], E2))
    chi, psi = rng.normal(size=16 * V * n) + 0j, rng.normal(size=16 * V * n) + 0j
    x, mu, a, h = sites[5], 2, 3, 1e-5
    f = []
    for e in (h, -h):
        W = U.copy()
        W[(mu,) + x] = af.expi(e * G.T[a]) @ U[(mu,) + x]
        f.append(chi.conj() @ nabla(steps(W)) @ psi)
    out["current"] = abs((f[0] - f[1]) / (2 * h) - chi.conj() @ dD(x, mu, G.T[a]) @ psi)
    lam, vl, vr = sla.eig(D, left=True, right=True)
    k = int(np.argmin(np.abs(lam - (0.3 + 0.2j))))
    chi, psi = vl[:, k], vr[:, k]
    worst = scale = 0.0
    for x in sites[:4]:
        for a in range(G.dim):
            tot = 0
            for mu in range(4):
                z = tuple((x[i] - (i == mu)) % L[i] for i in range(4))
                Uz = U[(mu,) + z]
                j1 = chi.conj() @ dD(x, mu, G.T[a]) @ psi
                tot += j1 - chi.conj() @ dD(z, mu, Uz @ G.T[a] @ dag(Uz)) @ psi
                scale = max(scale, abs(j1))
            worst = max(worst, abs(tot))
    out["current_conserved"], out["current_size"] = worst, scale
    return out


# ---- part 3 b, c: a uniform gear of N teeth --------------------------------------------------------------------------------------------
def gear(G, N, k, Hint):
    """the cell of N sites along direction 0; the gear exp(2 pi i k Hint / N) on every face of the plane (0, 1)"""
    one = np.eye(G.n, dtype=complex)
    return [[np.diag(np.exp(2j * np.pi * k * x * Hint / N)) if mu == 1 else one for mu in range(4)] for x in range(N)]


def gluon_levels(G, N, k, Hint, p):
    """the levels of the second-order cost at the momentum p, by block of the group: pairs of roots and the neutral part"""
    U = gear(G, N, k, Hint)
    H, Gm = af.operators(G, U, p, 0.0)
    blocks = {"12": (0, 1), "13": (2, 3), "23": (4, 5), "neutral": (6, 7)}
    out, used = {}, np.zeros(H.shape[0], bool)
    for name, comps in blocks.items():
        ix = np.array([(x * 4 + mu) * G.dim + a for x in range(N) for mu in range(4) for a in comps])
        used[ix] = True
        out[name] = np.linalg.eigvalsh(H[np.ix_(ix, ix)])
        rest = np.setdiff1d(np.arange(H.shape[0]), ix)
        out.setdefault("off", 0.0)
        out["off"] = max(out["off"], np.abs(H[np.ix_(ix, rest)]).max())
    out["frame"] = np.abs(H @ Gm).max()
    out["all"] = np.linalg.eigvalsh(H)
    return out


def matter_levels(N, k, p, sig=(1, 1, 1, 1)):
    """the scalar (hopping alone) and the electron (the full mesh derivative) of charge 1 in the same gear"""
    w = [np.array(ga.wedge(4, i, list(sig)), dtype=float) for i in range(4)]
    c = [np.array(ga.contract(4, i, list(sig)), dtype=float) for i in range(4)]
    I = np.eye(N)
    T = [np.exp(1j * p[0]) * np.roll(I, 1, axis=1), np.exp(1j * p[1]) * np.diag(np.exp(2j * np.pi * k * np.arange(N) / N)),
         np.exp(1j * p[2]) * I, np.exp(1j * p[3]) * I]
    assert np.abs(T[0] @ T[1] - np.exp(2j * np.pi * k / N) * T[1] @ T[0]).max() < 1e-12
    hop = sum(2 * I - t - dag(t) for t in T)
    D = sum(np.kron(w[i], T[i] - I) + np.kron(c[i], I - dag(T[i])) for i in range(4))
    return np.linalg.eigvalsh(hop), np.linalg.eigvalsh(-(D @ D + dag(D @ D)) / 2), np.abs(D + dag(D)).max()


def uniform_gear(G):
    Hint = np.array([1.0, -1.0, 0.0])
    rows = []
    for N in (4, 6, 8, 12, 16, 24, 32, 48, 64):
        phi = 2 * np.pi / N
        p1s = [0.0, 0.37, 1.1]
        low = {"scalar": [], "electron": [], "13": [], "12": [], "neutral": []}
        off = frame = 0.0
        for p1 in p1s:
            p = (0.0, p1, 0.0, 0.0)
            g = gluon_levels(G, N, 1, Hint, p)
            s, e, anti = matter_levels(N, 1, p)
            assert anti < 1e-12
            low["scalar"].append(s[0]); low["electron"].append(e[0])
            for name in ("13", "12", "neutral"):
                low[name].append(g[name][0])
            off, frame = max(off, g["off"]), max(frame, g["frame"])
        # away from p_2 = p_3 = 0 the lowest level rises
        g2 = gluon_levels(G, N, 1, Hint, (0.0, 0.37, 0.9, 0.4))
        rows.append(dict(N=N, phi=phi, scalar=min(low["scalar"]), electron=min(low["electron"]), gluon1=min(low["13"]),
                         gluon2=min(low["12"]), neutral=min(low["neutral"]), off=off, frame=frame,
                         spread=max(low["13"]) - min(low["13"]), away=float(g2["13"][0])))
    return rows


def count_negative(G, N, k, L1, Hint):
    """the negative levels on the mesh of N x L1 x 1 x 1 sites"""
    tot, by = 0, {"12": 0, "13": 0, "23": 0, "neutral": 0}
    for j in range(L1):
        g = gluon_levels(G, N, k, Hint, (0.0, 2 * np.pi * j / L1, 0.0, 0.0))
        tot += int((g["all"] < -1e-9).sum())
        for name in by:
            by[name] += int((g[name] < -1e-9).sum())
    return tot, by


def main():
    out = {}
    G3, G2, G1 = af.Group(3), af.Group(2), Circle()
    print("Part 1. The stencil on a mesh of 3 x 3 x 2 x 2 sites, turns of size 1 at random.")
    for name, G in (("U(1)", G1), ("SU(2)", G2), ("SU(3)", G3)):
        s = stencil(G)
        out[f"stencil {name}"] = s
        print(f"  {name}: T T - T T = dA + A^A, six terms: {s['six_terms']:.1e};  = (F - 1) T T: {s['gear']:.1e};"
              f"  the turn is a unit: {s['unit']:.1e}")
        print(f"       small turns, the parts of F: after the curl, / eps^2: " + " ".join(f"{v:.4f}" for v in s["after_curl_over_eps2"])
              + ";  after the curl and the wedge, / eps^3: " + " ".join(f"{v:.4f}" for v in s["after_wedge_over_eps3"]))
        print(f"       pairs of parts that feed a third: {len(s['triples'])} triples {s['triples']}")
    print("  Flux turns flux. Level 1: the gears of the faces at a vertex. Level k + 1: the gears between gears of level k. Mean size:")
    for name, G in (("U(1)", G1), ("SU(2)", G2), ("SU(3)", G3)):
        for eps in (0.3, 0.1):
            lv = levels(G, eps)
            out[f"levels {name} {eps}"] = lv
            print(f"     {name}, turns of size {eps}: " + "  ".join(f"{v:.2e}" for v in lv))

    print("Part 2. The constraints (largest error; SU(3), turns of size 1).")
    for name, G in (("U(1)", G1), ("SU(3)", G3)):
        c = constraints(G)
        out[f"constraints {name}"] = c
        print(f"  {name}: frame: F -> g F g^-1 {c['frame']:.1e}, cost {c['frame_cost']:.1e};  cube, two reorderings: {c['cube']:.1e}"
              f" (as dA + A^A: {c['cube_linear']:.1e}; without carrying: {c['cube_without_carrying']:.2e});")
        print(f"       edge, source law against the cost: {c['source']:.1e};  vertex, conservation with transport: {c['conservation']:.1e}"
              f" (without: {c['conservation_without_carrying']:.2e});  two faces at a vertex, F F - F F: {c['face_face']:.2e}")
    q = quark(G3)
    out["quark"] = q
    print(f"  quark, 3 copies of 16 parts on 2^4 sites: nabla^2 = hopping + (bivector of the plane) x (failure to commute): {q['square']:.1e}"
          f" (the flux part has size {q['flux_part']:.2f}); no field: {q['no_field']:.1e};")
    print(f"       current on an edge against nabla changed by hand: {q['current']:.1e}; conserved with transport on a solution:"
          f" {q['current_conserved']:.1e} (current of size {q['current_size']:.2e})")

    print("Part 3a. The number of independent F on the mesh of 2^4 sites (predicted: 45; 135, 144, 141; 360, 384, 378).")
    r = ranks()
    out["ranks"] = r
    for n, row in r.items():
        print(f"  {'U(1)' if n == 1 else f'SU({n})'}: " + ";  ".join(f"{k}: {v[0]} - {v[1]} of frame = {v[0] - v[1]}" for k, v in row.items()))

    print("Part 3b. The lowest level in a uniform gear of N teeth, in units of the gear angle phi = 2 pi / N (free value: 0).")
    print("    N     phi     scalar   electron   gluon, charge 1   gluon, charge 2 (per 2 phi)   neutral   top of the gluon's band M")
    rows = uniform_gear(G3)
    out["uniform_gear"] = rows
    for r_ in rows:
        print(f"  {r_['N']:>3}  {r_['phi']:.4f}   {r_['scalar'] / r_['phi']:+.4f}   {r_['electron'] / r_['phi']:+.4f}      "
              f"{r_['gluon1'] / r_['phi']:+.4f}           {r_['gluon2'] / (2 * r_['phi']):+.4f}                   {r_['neutral']:+.1e}"
              f"   {8 - min(r_['gluon1'], r_['gluon2']):.4f}     (blocks {r_['off']:.0e}, frame {r_['frame']:.0e},"
              f" spread over p_1 {r_['spread']:.1e}, away from p_2 = p_3 = 0: {r_['away'] / r_['phi']:+.3f})")

    s2, e2, _ = matter_levels(2, 1, (0.0, 0.0, 0.0, 0.0))
    out["half_turn"] = dict(scalar=float(s2[0]), electron=float(e2[0]))
    print(f"   hand case, the half-turn gear (N = 2): scalar {s2[0]:.10f} (4 - 2 sqrt 2 = {4 - 2 * 2 ** 0.5:.10f}),"
          f" electron {e2[0]:.10f} (4 - 2 sqrt 3 = {4 - 2 * 3 ** 0.5:.10f}, flux_full.py)")
    last = rows[-1]
    print(f"   at N = {last['N']}: scalar - phi = {last['scalar'] - last['phi']:+.6f}, electron = {last['electron']:+.6f},"
          f" phi^2 / 8 = {last['phi'] ** 2 / 8:.6f}")
    print("Part 3c. The number of negative levels on the mesh of N x L_1 x 1 x 1 sites, gear of k turns (predicted 8 k L_1).")
    Hint = np.array([1.0, -1.0, 0.0])
    counts = []
    for N, k, L1 in ((8, 1, 1), (8, 1, 2), (8, 1, 3), (12, 1, 2), (12, 2, 1), (16, 1, 1), (16, 2, 2), (16, 3, 1), (24, 1, 2), (24, 2, 1)):
        tot, by = count_negative(G3, N, k, L1, Hint)
        counts.append(dict(N=N, k=k, L1=L1, negative=tot, by=by, predicted=8 * k * L1))
        print(f"   N = {N:>2}, k = {k}, L_1 = {L1}: {tot:>3} negative (root 12: {by['12']}, 13: {by['13']}, 23: {by['23']},"
              f" neutral: {by['neutral']});  predicted {8 * k * L1}")
    out["negative_levels"] = counts
    print(f"   agree at {sum(c['negative'] == c['predicted'] for c in counts)} of {len(counts)}")
    json.dump(out, open(os.path.join(HERE, "su3_stencil.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))


if __name__ == "__main__":
    main()
