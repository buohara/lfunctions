"""Row 18: hydrogen. Run time: about 1 min. Writes hydrogen.json. Units: mass and charge squared 1; h is Planck's bar.

A function is a dict {(a, b, c, k, h): coefficient} for x^a y^b z^c r^k hbar^h, with z^2 replaced by r^2 - x^2 - y^2,
so that equality is exact. An operator of order <= 4 is fixed by its action on the 35 monomials of degree <= 4.

 1. Brackets. L = r ^ p (bivector), A = (L.p symmetrised) - r/|r| (vector). With p = -i h nabla:
    A^2 = 1 + 2 H (L^2 + h^2), L ^ A = 0, [H, A] = 0. Without the ordering term h^2 the relation is the classical one.
 2. Spinor form r = U e U~: nabla_U^2 = 4 |r| nabla^2, which turns hydrogen into an oscillator of four dimensions.
 3. Levels: the solutions exp(-r/n) x polynomial of H = -1/(2 n^2), counted by exact linear algebra.
 4. Two unequal labels (m, n), as for a charge with a magnetic pole: the energy is not -1/norm.
"""
import json
import os
from fractions import Fraction as Fr
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

import cl

OUT = {}


def norm(f):
    out, todo = {}, [(k, v) for k, v in f.items() if v]
    while todo:
        (a, b, c, k, h), v = todo.pop()
        if c >= 2:
            todo += [((a, b, c - 2, k + 2, h), v), ((a + 2, b, c - 2, k, h), -v), ((a, b + 2, c - 2, k, h), -v)]
        else:
            out[(a, b, c, k, h)] = out.get((a, b, c, k, h), 0) + v
    return {k: v for k, v in out.items() if v}


def add(*fs):
    out = {}
    for s, f in fs:
        for k, v in f.items():
            out[k] = out.get(k, 0) + s * v
    return norm(out)


def shift(f, i=None, r=0, h=0):
    """multiply by x_i r^r hbar^h"""
    out = {}
    for k, v in f.items():
        k = list(k)
        if i is not None:
            k[i] += 1
        k[3] += r
        k[4] += h
        out[tuple(k)] = out.get(tuple(k), 0) + v
    return norm(out)


def d(i, f, lam=0):
    """derivative along direction i of f, or of f exp(-lam r) with the exponential left out"""
    out = {}

    def put(q, v):
        out[tuple(q)] = out.get(tuple(q), 0) + v
    for k, v in f.items():
        if k[i]:
            q = list(k); q[i] -= 1
            put(q, v * k[i])
        if k[3]:
            q = list(k); q[i] += 1; q[3] -= 2
            put(q, v * k[3])
        if lam:
            q = list(k); q[i] += 1; q[3] -= 1
            put(q, -v * lam)
    return norm(out)


def H(f, lam=0, hb=2):
    return add(*[(Fr(-1, 2), shift(d(i, d(i, f, lam), lam), h=hb)) for i in range(3)], (-1, shift(f, r=-1)))


def M(i, j, f):
    """x_i d_j - x_j d_i; the component of L is -i hbar M"""
    return add((1, shift(d(j, f), i)), (-1, shift(d(i, f), j)))


PL = ((0, 1), (1, 2), (2, 0))
L2 = lambda f: add(*[(-1, shift(M(i, j, M(i, j, f)), h=2)) for i, j in PL])


def A(i, f):
    ts = [(-1, shift(f, i, r=-1))]
    for j in range(3):
        if j != i:
            ts += [(Fr(-1, 2), shift(M(i, j, d(j, f)), h=2)), (Fr(-1, 2), shift(d(j, M(i, j, f)), h=2))]
    return add(*ts)


mons = [(a, b, c, 0, 0) for a, b, c in product(range(5), repeat=3) if a + b + c <= 4]
n_sq = n_cl = n_co = n_we = n_br = 0
for m in mons:
    f = {m: Fr(1)}
    A2 = add(*[(1, A(i, A(i, f))) for i in range(3)])
    base = [(1, A2), (-1, f), (-2, H(L2(f)))]
    n_sq += add(*base, (-2, shift(H(f), h=2))) == {}
    n_cl += add(*base) == {}
    n_co += all(add((1, H(A(i, f))), (-1, A(i, H(f)))) == {} for i in range(3))
    n_we += add(*[(1, M(i, j, A(k, f))) for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1))]) == {}
    n_br += all(add((1, A(i, A(j, f))), (-1, A(j, A(i, f))), (2, shift(H(M(i, j, f)), h=2))) == {} for i, j in PL)
OUT["A^2 = 1 + 2H(L^2 + h^2)"] = [n_sq, 35]
OUT["the same without the ordering term h^2"] = [n_cl, 35]
OUT["[H, A] = 0"] = [n_co, 35]
OUT["L ^ A = 0"] = [n_we, 35]
OUT["[A_i, A_j] = -2 h^2 H M_ij"] = [n_br, 35]

u = sp.symbols("u0:4")
U = {(): u[0]}
for s, b in zip(u[1:], [cl.biv(1, 2), cl.biv(2, 0), cl.biv(0, 1)]):
    U = cl.add(U, cl.scale(b, s))
X = {k: sp.expand(v) for k, v in cl.gp(cl.gp(U, cl.vec(2)), cl.rev(U)).items()}
OUT["U e U~ is a vector"] = all(len(k) == 1 for k, v in X.items() if v != 0)
xs = [X[(i,)] for i in range(3)]
rr = sum(s * s for s in u)
OUT["|r| = |U|^2"] = bool(sp.expand(sum(x * x for x in xs) - rr**2) == 0)
v = sp.symbols("x y z")
good = tot = 0
for a, b, c in product(range(4), repeat=3):
    if a + b + c > 3:
        continue
    f = v[0]**a * v[1]**b * v[2]**c
    sub = lambda g: sp.expand(sp.sympify(g).subs(dict(zip(v, xs)), simultaneous=True))
    good += sp.expand(sum(sp.diff(sub(f), s, 2) for s in u) - 4 * rr * sub(sum(sp.diff(f, t, 2) for t in v))) == 0
    tot += 1
OUT["nabla_U^2 = 4 |r| nabla^2, monomials of degree <= 3"] = [good, tot]


def states(lam, deg):
    basis = [(a, b, c, k, 0) for a, b, k in product(range(deg + 1), repeat=3) for c in (0, 1) if a + b + c + k <= deg]
    cols = [add((1, H({m: Fr(1)}, lam, 0)), (lam * lam / 2, {m: Fr(1)})) for m in basis]
    ix = {k: n for n, k in enumerate(sorted({k for g in cols for k in g}))}
    mat = [[sp.Integer(0)] * len(cols) for _ in ix]
    for j, g in enumerate(cols):
        for k, val in g.items():
            mat[ix[k]][j] = sp.Rational(val.numerator, val.denominator)
    return len(cols) - DomainMatrix.from_Matrix(sp.Matrix(mat)).to_field().rank()


OUT["states exp(-r/n) x polynomial at E = -1/(2n^2), n = 1..5"] = [states(Fr(1, n), n) for n in range(1, 6)]
OUT["states at n = 3/2, 5/2, 7/2"] = [states(Fr(2, n), 4) for n in (3, 5, 7)]

rows = [(m, n, str(Fr(-2, (m + n)**2)), str(Fr(-1, m * m + n * n)), m * n) for m in range(1, 5) for n in range(1, 5)]
OUT["labels (m, n): E = -2/(m+n)^2 from the oscillator, -1/norm, states mn"] = rows
OUT["E = -1/norm exactly when m = n"] = [sum((e == q) == (m == n) for m, n, e, q, _ in rows), len(rows)]

json.dump(OUT, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "hydrogen.json"), "w"), indent=1)
for k, val in OUT.items():
    print(k, ":", val)
