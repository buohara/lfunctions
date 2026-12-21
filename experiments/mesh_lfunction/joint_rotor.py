"""The electron and a free rotor field on a cell of the 4D mesh: the electroweak analogue of joint_4d.py.

Where the equation comes from. The cell is that of joint_4d.py: two sites A and B along step 1, one site along
steps 2, 3, 4. Every edge carries a phase times a rotor of SU(2), and the electron has two components at each
site. The rotor at B relative to A is divided out (the edge from A to B carries 1), and what remains is the
rotor P of the second edge of step 1, the rotors V_j of step j at A and W_j at B, and the phases x, a_j, b_j of
joint_4d.py. The 4-by-4 array of the electron's steps is

    H = [ sum_j a_j V_j + (a_j V_j)^-1          1/x + x P            ]
        [        x + (x P)^-1          sum_j b_j W_j + (b_j W_j)^-1  ]

and the field's own term is the sum over the faces of the cell of the trace of the face value and its inverse:

    W = (c/4) sum_j (g_j + 1/g_j) (tr W_j V_j^-1 + tr P^-1 V_j P W_j^-1)        the planes (1, j), g_j = b_j / a_j
      + (c/2) sum_(j<k) (tr V_j V_k V_j^-1 V_k^-1 + tr W_j W_k W_j^-1 W_k^-1)   the planes (j, k).

The equation is det(M - W - H) = 0: 7 phases and 7 rotors, 25 variables after the common rotation is divided
out. With rotors all six planes of the cell carry a value, because two rotors at one site need not commute.

Checks. With every rotor 1 the array is that of joint_4d.py twice and W = c sum d_j + 6c. When the rotors
commute they are diagonal together, the two components of the electron separate, and each sees the phases
a_j e^(+-i alpha_j), b_j e^(+-i beta_j): the level of one component is that of the QED cell at strength c/2 in
its own phases, plus (c/2) sum d_j of the other component, which is critical at d_j = 2 or -2. The commuting
configurations therefore give  M = M_QED(c/2) + 6c + c m,  m = 3, 1, -1, -3: the fields of joint_4d.py. A
commuting configuration is fixed by the rotations about its axis, so it is critical in every direction.

What is measured. The special levels on the real cell (phases of size 1, rotors in SU(2)) are found by a
search from random configurations, confirmed on the equations of a singular point, refined to 1500 digits and
named by their minimal polynomials. The trace of each commutator shows whether the rotors commute (trace 2).

Run:  python3 joint_rotor.py            (about 30 minutes on 6 cores)
      python3 joint_rotor.py check      (the two checks alone)
"""
import itertools
import json
import os
import sys
import time
from multiprocessing import Pool

import cypari
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

import joint_4d

HERE = os.path.dirname(os.path.abspath(__file__))
pari = cypari.pari


# ---------------------------------------------------------------- the equation, in symbols

def build(c):
    x = sp.Symbol("x")
    a = sp.symbols("a2:5"); b = sp.symbols("b2:5")
    def sl2(name):
        p, q, r = sp.symbols(f"{name}p {name}q {name}r")
        return sp.Matrix([[p, q], [r, (1 + q * r) / p]]), [p, q, r]
    P, vP = sl2("P")
    V, W, vs = [], [], [x] + list(a) + list(b) + vP
    for j in (2, 3, 4):
        m, v = sl2(f"V{j}"); V.append(m); vs += v
    for j in (2, 3, 4):
        m, v = sl2(f"W{j}"); W.append(m); vs += v
    inv = lambda m: sp.Matrix([[m[1, 1], -m[0, 1]], [-m[1, 0], m[0, 0]]])       # determinant 1
    I2 = sp.eye(2)
    HAA = sum((a[j] * V[j] + inv(V[j]) / a[j] for j in range(3)), sp.zeros(2))
    HBB = sum((b[j] * W[j] + inv(W[j]) / b[j] for j in range(3)), sp.zeros(2))
    HBA = x * I2 + inv(P) / x
    HAB = I2 / x + x * P
    H = sp.Matrix(sp.BlockMatrix([[HAA, HAB], [HBA, HBB]]))
    Wt = 0
    for j in range(3):
        g = b[j] / a[j]
        Wt += sp.Rational(1, 4) * c * (g + 1 / g) * ((W[j] * inv(V[j])).trace() + (inv(P) * V[j] * P * inv(W[j])).trace())
    for j, k in itertools.combinations(range(3), 2):
        Wt += sp.Rational(1, 2) * c * ((V[j] * V[k] * inv(V[j]) * inv(V[k])).trace() + (W[j] * W[k] * inv(W[j]) * inv(W[k])).trace())
    return H, Wt, vs


def mp_system(c):
    H, Wt, vs = build(c)
    M = sp.Symbol("M")
    psi = sp.Matrix(sp.symbols("y0:4")); phi = sp.Matrix(sp.symbols("z0:4"))
    g0 = np.random.default_rng(0)
    l1 = sp.Matrix([sp.Rational(float(t)).limit_denominator(10 ** 6) for t in g0.normal(size=4)])
    l2 = sp.Matrix([sp.Rational(float(t)).limit_denominator(10 ** 6) for t in g0.normal(size=4)])
    K = H + (Wt - M) * sp.eye(4)
    eqs = list(K * psi) + [(l1.T * psi)[0] - 1] + list(K.T * phi) + [(l2.T * phi)[0] - 1]
    ov = (phi.T * psi)[0]
    for v in vs:
        eqs.append((phi.T * H.diff(v) * psi)[0] + sp.diff(Wt, v) * ov)
    unknowns = list(vs) + [M] + list(psi) + list(phi)
    F = sp.lambdify(unknowns, eqs, "mpmath", cse=True)
    J = sp.lambdify(unknowns, sp.Matrix(eqs).jacobian(unknowns), "mpmath", cse=True)
    return F, J, unknowns, vs, (l1, l2)


def system(c):
    """the equations of a singular point and their Jacobian, in double precision"""
    H, Wt, vs = build(c)
    M = sp.Symbol("M")
    psi = sp.Matrix(sp.symbols("y0:4")); phi = sp.Matrix(sp.symbols("z0:4"))
    g0 = np.random.default_rng(0)
    l1 = sp.Matrix([sp.Float(t) for t in g0.normal(size=4)]); l2 = sp.Matrix([sp.Float(t) for t in g0.normal(size=4)])
    K = H + (Wt - M) * sp.eye(4)
    eqs = list(K * psi) + [(l1.T * psi)[0] - 1] + list(K.T * phi) + [(l2.T * phi)[0] - 1]
    ov = (phi.T * psi)[0]
    for v in vs:
        eqs.append((phi.T * H.diff(v) * psi)[0] + sp.diff(Wt, v) * ov)
    unknowns = list(vs) + [M] + list(psi) + list(phi)
    return (sp.lambdify(unknowns, eqs, "numpy", cse=True),
            sp.lambdify(unknowns, sp.Matrix(eqs).jacobian(unknowns), "numpy", cse=True), unknowns, vs)


# ---------------------------------------------------------------- the real cell

S0 = np.eye(2, dtype=complex)
SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]], complex), np.array([[1, 0], [0, -1]], complex)]

def rotor(w):
    t = np.linalg.norm(w)
    if t < 1e-14:
        return S0.copy()
    n = w / t
    return np.cos(t) * S0 + 1j * np.sin(t) * (n[0] * SIG[0] + n[1] * SIG[1] + n[2] * SIG[2])

def levels(par, c):
    """the four levels of H + W on the real cell; par = 7 angles, then 7 rotors of 3 numbers (P, V2..4, W2..4)"""
    ph = np.exp(1j * par[:7]); x, a, b = ph[0], ph[1:4], ph[4:7]
    R = [rotor(par[7 + 3 * i: 10 + 3 * i]) for i in range(7)]
    P, V, W = R[0], R[1:4], R[4:7]
    dag = lambda m: m.conj().T
    HAA = sum(a[j] * V[j] + np.conj(a[j]) * dag(V[j]) for j in range(3))
    HBB = sum(b[j] * W[j] + np.conj(b[j]) * dag(W[j]) for j in range(3))
    HAB = np.conj(x) * S0 + x * P
    H = np.block([[HAA, HAB], [dag(HAB), HBB]])
    w = 0.0
    for j in range(3):
        g = b[j] / a[j]
        w += 0.25 * c * (g + 1 / g).real * (np.trace(W[j] @ dag(V[j])) + np.trace(dag(P) @ V[j] @ P @ dag(W[j]))).real
    for j, k in itertools.combinations(range(3), 2):
        w += 0.5 * c * (np.trace(V[j] @ V[k] @ dag(V[j]) @ dag(V[k])) + np.trace(W[j] @ W[k] @ dag(W[j]) @ dag(W[k]))).real
    return np.linalg.eigvalsh(H) + w, (P, V, W, ph)

def grad(par, c, k, h=1e-6):
    g = np.zeros(len(par))
    for i in range(len(par)):
        e = np.zeros(len(par)); e[i] = h
        g[i] = (levels(par + e, c)[0][k] - levels(par - e, c)[0][k]) / (2 * h)
    return g

def invariants(par, c):
    ev, (P, V, W, ph) = levels(par, c)
    dag = lambda m: m.conj().T
    comm = [np.trace(V[j] @ V[k] @ dag(V[j]) @ dag(V[k])).real for j, k in itertools.combinations(range(3), 2)]
    comm += [np.trace(W[j] @ W[k] @ dag(W[j]) @ dag(W[k])).real for j, k in itertools.combinations(range(3), 2)]
    link = [np.trace(W[j] @ dag(V[j])).real for j in range(3)] + [np.trace(dag(P) @ V[j] @ P @ dag(W[j])).real for j in range(3)]
    return comm, link, [np.trace(m).real for m in [P] + V + W]

def one(args):
    c, seed = args
    rng = np.random.default_rng(seed)
    out = []
    par = np.concatenate([2 * np.pi * rng.random(7), rng.normal(size=21)])
    for k in range(4):
        r = least_squares(grad, par, args=(c, k), xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=60)
        if np.abs(r.fun).max() < 1e-8:
            ev = levels(r.x, c)[0]
            gap = min(abs(ev[k] - ev[m]) for m in range(4) if m != k)
            out.append((float(ev[k]), k, float(gap), r.x))
    return out


# ---------------------------------------------------------------- refinement and names

def to_unknowns(par, k, c, rng):
    """the real configuration par and its level k as a start of the holomorphic system, in a random gauge"""
    ph = np.exp(1j * par[:7])
    R = [rotor(par[7 + 3 * i: 10 + 3 * i]) for i in range(7)]
    g = rotor(rng.normal(size=3))
    R = [g @ m @ g.conj().T for m in R]
    cfg = list(ph)
    for m in R:
        cfg += [m[0, 0], m[0, 1], m[1, 0]]
    return np.array(cfg, complex)

def refine(c, cfg, level, F, J, Hn, Wn, vs, digits=220):
    m = len(vs)
    Hm = np.array(Hn(*cfg), complex); w0 = complex(Wn(*cfg))
    ev, U = np.linalg.eig(Hm)
    i = int(np.argmin(np.abs(ev + w0 - level)))
    evl, Ul = np.linalg.eig(Hm.T)
    j = int(np.argmin(np.abs(evl + w0 - level)))
    g0 = np.random.default_rng(0); l1 = g0.normal(size=4); l2 = g0.normal(size=4)
    v = np.concatenate([cfg, [ev[i] + w0], U[:, i] / (l1 @ U[:, i]), Ul[:, j] / (l2 @ Ul[:, j])])
    for _ in range(30):
        f = np.array(F(*v), complex)
        d = np.linalg.lstsq(np.array(J(*v), complex), f, rcond=1e-11)[0]
        v = v - d
        if np.abs(d).max() < 1e-13:
            break
    if np.abs(np.array(F(*v), complex)).max() > 1e-9:
        return None
    return v


def polish(v0, F, J, unknowns, vs, norms, digits):
    """Newton's method at high precision, with three coordinates of the configuration held (the gauge)"""
    m, n = len(vs), len(unknowns)
    names = [str(s) for s in unknowns]
    # the gauge: three coordinates of the configuration on which the kernel of the Jacobian is best conditioned
    mp.mp.dps = 30
    Jd = np.array(J(*[mp.mpc(z) for z in v0]).tolist(), dtype=complex)
    _, sv, Vh = np.linalg.svd(Jd)
    ker = Vh[-3:].conj().T                                   # n by 3
    best, held = 0, None
    import itertools
    for trio in itertools.combinations(range(7, m), 3):
        dt = abs(np.linalg.det(ker[list(trio)]))
        if dt > best:
            best, held = dt, list(trio)
    v = [mp.mpc(z) for z in v0]
    # the normalising vectors here are rational approximations: rescale the two vectors first
    l1, l2 = norms
    s1 = sum(mp.mpf(int(l1[i].p)) / int(l1[i].q) * v[m + 1 + i] for i in range(4))
    s2 = sum(mp.mpf(int(l2[i].p)) / int(l2[i].q) * v[m + 5 + i] for i in range(4))
    for i in range(4):
        v[m + 1 + i] /= s1; v[m + 5 + i] /= s2
    fixed = [v[h] for h in held]
    dps = 30
    while True:
        mp.mp.dps = dps + 10
        for _ in range(3):
            f = mp.matrix(list(F(*v)) + [v[h] - fx for h, fx in zip(held, fixed)])
            Jm = mp.matrix(J(*v).tolist() + [[1 if i == h else 0 for i in range(n)] for h in held])
            A = Jm.H * Jm
            d = mp.lu_solve(A, Jm.H * f)
            v = [a - b for a, b in zip(v, d)]
        if dps >= digits:
            break
        dps = min(2 * dps, digits)
    res = max(abs(t) for t in F(*v))
    return v[m], res

def name(M, digits):
    """the minimal polynomial of the real number M, tried at growing degree"""
    x = pari(mp.nstr(mp.re(M), digits - 30))
    for D in (2, 4, 8, 12, 16, 24, 32, 40, 48, 64):
        pari.set_real_precision(digits - 30)
        f = pari.algdep(x, D)
        size = max(len(str(abs(int(t)))) for t in pari.Vec(f))
        if size * (D + 1) < 0.6 * (digits - 30):               # far fewer digits in the answer than in the number
            for g in pari.factor(f)[0]:
                if abs(complex(pari.subst(g, "x", x))) < 1e-20:
                    return g
    return None


def check(c=1.0):
    """the two checks of the docstring, on random configurations"""
    rng = np.random.default_rng(1)
    worst = 0.0
    for _ in range(20):                                     # rotors all 1: the QED cell twice
        par = np.concatenate([2 * np.pi * rng.random(7), np.zeros(21)])
        ph = np.exp(1j * par[:7]); u = lambda t: (t + 1 / t).real
        sa, sb = sum(u(t) for t in ph[1:4]), sum(u(t) for t in ph[4:7])
        d = sum(u(b / a) for a, b in zip(ph[1:4], ph[4:7]))
        root = np.sqrt((sa - sb) ** 2 / 4 + u(ph[0]) ** 2)
        want = sorted([(sa + sb) / 2 + s * root + c * d + 6 * c for s in (1, 1, -1, -1)])
        worst = max(worst, np.abs(np.array(want) - levels(par, c)[0]).max())
    print(f"rotors all 1: the levels are those of the QED cell, twice; largest difference {worst:.1e}")
    worst = 0.0
    for _ in range(20):                                     # commuting rotors: the QED cell at strength c/2
        par = np.concatenate([2 * np.pi * rng.random(7), np.zeros(21)])
        ang = 2 * np.pi * rng.random(7)
        par[9::3] = ang                                     # rotors about one axis, by the angles ang
        ph = np.exp(1j * par[:7]); u = lambda t: (t + 1 / t).real
        want = []
        for s in (1, -1):
            e = np.exp(1j * s * ang)                        # P, V2..4, W2..4
            A, B = ph[1:4] * e[1:4], ph[4:7] * e[4:7]
            A2, B2 = ph[1:4] / e[1:4], ph[4:7] / e[4:7]
            sa, sb = sum(u(t) for t in A), sum(u(t) for t in B)
            hop = abs(1 / ph[0] + ph[0] * e[0]) ** 2
            own = (c / 2) * (sum(u(b / a) for a, b in zip(A, B)) + sum(u(b / a) for a, b in zip(A2, B2))) + 6 * c
            root = np.sqrt((sa - sb) ** 2 / 4 + hop)
            want += [(sa + sb) / 2 + root + own, (sa + sb) / 2 - root + own]
        worst = max(worst, np.abs(np.array(sorted(want)) - levels(par, c)[0]).max())
    print(f"commuting rotors: each component is the QED cell at strength c/2; largest difference {worst:.1e}")


def main(c=1, starts=48, digits=1500):
    pari.allocatemem(2 ** 28, 2 ** 32, silent=True)
    check(float(c))
    t = time.time()
    with Pool(6) as pool:
        found = [s for part in pool.imap_unordered(one, [(float(c), s) for s in range(starts)]) for s in part]
    print(f"{len(found)} special levels on the real cell from {4 * starts} starts in {time.time() - t:.0f} s", flush=True)
    F, J, unknowns, vs = system(sp.Integer(c))
    H, Wt, _ = build(sp.Integer(c))
    Hn = sp.lambdify(vs, H, "numpy", cse=True); Wn = sp.lambdify(vs, Wt, "numpy", cse=True)
    Fm, Jm, unk, _, norms = mp_system(sp.Integer(c))
    rng = np.random.default_rng(7)
    rows, seen = [], []
    for level, k, gap, par in found:
        v = refine(c, to_unknowns(par, k, float(c), rng), level, F, J, Hn, Wn, vs)
        if v is None or any(abs(v[len(vs)] - s) < 1e-8 for s in seen):
            continue
        seen.append(v[len(vs)])
        comm, link, _ = invariants(par, float(c))
        row = dict(level=float(v[len(vs)].real), commutators=[round(t, 4) for t in comm],
                   commuting=bool(min(comm) > 2 - 1e-6))
        try:
            M, res = polish(v, Fm, Jm, unk, vs, norms, digits)
            mp.mp.dps = digits
            g = name(M, digits) if res < mp.mpf(10) ** (-digits + 60) else None
            row["digits"] = int(-mp.log10(res)) if res else digits
        except ZeroDivisionError:
            g, row["digits"] = None, 0
        if g is not None:
            n = int(pari.poldegree(g))
            row.update(polynomial=str(g), degree=n, group="" if n == 1 else joint_4d.group(g)[0])
        rows.append(row)
        print(row, flush=True)
    json.dump(dict(c=c, starts=4 * starts, levels=rows), open(os.path.join(HERE, "joint_rotor.json"), "w"), indent=1)


if __name__ == "__main__":
    check() if sys.argv[1:] == ["check"] else main()
