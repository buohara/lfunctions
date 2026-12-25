"""g-crystals, part 1: the groups of rows 5, 7, 9, 12, 14 from their generators, in exact arithmetic.

A  the point groups D4, D6 and O_h: order, the metric each keeps, I^2, and H_2 (closed words) of D4 and D6
B  row 14: O_h written on the steps of the simple, body-centred and face-centred crystals: integral in each basis,
   the orbit of the shortest step (6, 8, 12), the coinvariants Z^3 / <(g - 1) Z^3>, the metric on the steps
C  rows 5 and 14: the node of the denominator at the band edge; counts of x + 1/x + y + 1/y = 4 (and the triangular
   sum = 6) in (F_p^x)^2 against chi(p), and of s^2 + t^2 + u^2 = 0 in F_p^3 against p^2
D  row 12: Heis(zeta_q) on q dimensions: x y = zeta y x, x^q, y^q central, det(E - D) = P_{p/q}(E) - sigma(X + 1/X + Y + 1/Y),
   and the action of the Galois group of Q(zeta_q) on P
Run:  python3 groups.py   (well under a minute)
"""
import sys, json, itertools
sys.path.insert(0, '/home/ben/chipalgebra/experiments/mesh_lfunction')
import numpy as np, sympy as sp
from sympy import Matrix
from metric_of_g import order, kept
from words_w import h2

out = {}
def elems(gens):
    G = [sp.eye(gens[0].shape[0])]; seen = {tuple(G[0])}
    for g in G:
        for h in gens:
            k = g * h
            if tuple(k) not in seen: seen.add(tuple(k)); G.append(k)
    return G

def Isq(M):            # I^2 for a metric with Gram array M: (-1)^(d(d-1)/2) det M
    d = M.shape[0]; return (-1) ** (d * (d - 1) // 2) * M.det()

# ---- A. point groups
q2 = Matrix([[0, -1], [1, 0]]); m2 = Matrix([[1, 0], [0, -1]])          # quarter turn, mirror
r6 = Matrix([[1, -1], [1, 0]]); m6 = Matrix([[0, 1], [1, 0]])           # sixth turn on (s, t), basis at 60 degrees... checked by kept
q3 = Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]]); r3 = Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]]); minus = -sp.eye(3)
for name, gens in (('D4 (square)', [q2, m2]), ('D6 (triangular)', [r6, m6]), ('O_h (cube)', [q3, r3, minus]), ('O (cube turns)', [q3, r3])):
    K = kept(gens); M = K[0] / K[0][0, 0]
    rec = {'order': order(gens), 'number of kept metrics': len(K), 'metric': str(M), 'I^2': str(Isq(M))}
    if len(gens[0]) == 4:
        G = elems(gens); key = lambda g: tuple(g)
        mul = lambda a, b: tuple(Matrix(2, 2, list(a)) * Matrix(2, 2, list(b)))
        rec['H_2 (closed words), invariants'] = h2([key(g) for g in G], mul)
    out['A ' + name] = rec

# ---- B. O_h on the three sets of steps
bases = {'simple': Matrix.eye(3),
         'body-centred': Matrix([[-1, 1, 1], [1, -1, 1], [1, 1, -1]]) / 2,
         'face-centred': Matrix([[0, 1, 1], [1, 0, 1], [1, 1, 0]]) / 2}
Oh = elems([q3, r3, minus])
for name, Bm in bases.items():
    Gb = [Bm.inv() * g * Bm for g in Oh]                       # the same turns written on the steps
    integral = all(all(e.is_integer for e in g) for g in Gb)
    gram = Bm.T * Bm
    # shortest steps: lattice vectors of least squared length, and their orbit
    vs = [Matrix(v) for v in itertools.product(range(-2, 3), repeat=3) if any(v)]
    L2 = {tuple(v): (v.T * gram * v)[0] for v in vs}; m = min(L2.values())
    short = [v for v in L2 if L2[v] == m]
    orbit = {tuple(g * Matrix(short[0])) for g in Gb}
    # coinvariants Z^3 / <(g - 1) Z^3> for O_h and for O: Smith form of the stacked g - 1
    def coinv(Gs):
        A = Matrix.vstack(*[g - sp.eye(3) for g in Gs])
        from sympy.matrices.normalforms import smith_normal_form
        S = smith_normal_form(A, domain=sp.ZZ); return [abs(S[i, i]) for i in range(3)]
    Ob = [Bm.inv() * g * Bm for g in elems([q3, r3])]
    out['B ' + name] = {'O_h integral on the steps': integral, 'Gram of the steps': str(gram), 'det Gram': str(gram.det()),
                        'shortest step squared length': str(m), 'number of shortest steps': len(short),
                        'orbit of one shortest step under O_h': len(orbit),
                        'coinvariants of O_h (Smith diagonal)': [str(x) for x in coinv(Gb)],
                        'coinvariants of O (Smith diagonal)': [str(x) for x in coinv(Ob)],
                        'I^2 with shortest step of length 1': str(Isq(gram / m))}

# ---- C. nodes at the band edge
chi = lambda D, p: sp.jacobi_symbol(D % p, p) if D % p else 0
rows = []
for p in sp.primerange(5, 100):
    inv = [0] + [pow(k, p - 2, p) for k in range(1, p)]
    sq = sum(1 for x in range(1, p) for y in range(1, p) if (x + inv[x] + y + inv[y] - 4) % p == 0)
    tr = sum(1 for x in range(1, p) for y in range(1, p) if (x + inv[x] + y + inv[y] + x * inv[y] + y * inv[x] - 6) % p == 0)
    cone = sum(1 for s in range(p) for t in range(p) for u in range(p) if (s * s + t * t + u * u) % p == 0)
    rows.append((p, sq - p, chi(-4, p), tr - p, chi(-3, p), cone - p * p))
out['C square: N - p against chi_-4(p)'] = sorted({(r[1], r[2]) for r in rows})
out['C triangular: N - p against chi_-3(p)'] = sorted({(r[3], r[4]) for r in rows})
out['C cone s^2+t^2+u^2=0: N - p^2 over primes 5..97'] = sorted({r[5] for r in rows})
out['C primes'] = len(rows)

# ---- D. Heis(zeta_q), exact over Q[w]/Phi_q(w), w = e^(2 pi I/q); zeta = w^p
E, u, v, w = sp.symbols('E u v w')
heis = {}
for qq in range(2, 8):
    Phi = sp.cyclotomic_poly(qq, w)
    red = lambda e: sp.expand(sp.rem(sp.expand(e), Phi, w))
    Ps = {}
    for pp in range(1, qq):
        if sp.gcd(pp, qq) != 1: continue
        z = w ** pp
        C = sp.diag(*[z ** k for k in range(qq)]); S = Matrix(qq, qq, lambda i, j: 1 if i == (j + 1) % qq else 0)
        x = u * C; y = v * S; xi = sp.diag(*[w ** ((-pp * k) % qq) for k in range(qq)]) / u; yi = S.T / v
        ok_rel = (x * y - z * y * x).applyfunc(red) == sp.zeros(qq)
        ok_inv = (x * xi).applyfunc(red) == sp.eye(qq) and y * yi == sp.eye(qq)
        ok_cen = (x ** qq).applyfunc(red) == u ** qq * sp.eye(qq) and y ** qq == v ** qq * sp.eye(qq)
        D = x + xi + y + yi
        det = red(sp.expand((E * sp.eye(qq) - D).det(method='berkowitz') * u ** qq * v ** qq))
        det = sp.expand(sp.cancel(det / (u ** qq * v ** qq)))
        rest = sp.expand(det - det.subs({u: 1, v: 1}) )        # the part that moves with u, v
        sigma = sp.simplify(rest / (u ** qq + u ** -qq + v ** qq + v ** -qq - 4))
        P = sp.expand(det.subs({u: 1, v: 1}) - sigma * 4)
        Ps[pp] = P
        # coefficients of P in the real subfield: invariant under w -> 1/w = w^(q-1)
        real = red(P.subs(w, w ** (qq - 1)) - P) == 0
        heis[f'{pp}/{qq}'] = {'x y = zeta y x': ok_rel, 'inverses': ok_inv, 'x^q = u^q, y^q = v^q central': ok_cen,
                              'sigma (constant?)': str(sigma), 'P(E) over Q(w)': str(sp.collect(P, E)),
                              'P has coefficients in Q(w + 1/w)': real,
                              'P(E) numerically': str(sp.Poly(sp.N(P.subs(w, sp.exp(2 * sp.pi * sp.I / qq)), 12), E).as_expr())}
    for a in Ps:
        heis[f'{a}/{qq}']['P_{a/q} = Galois w -> w^a of P_{1/q}'] = red(Ps[1].subs(w, w ** a) - Ps[a]) == 0
        heis[f'{a}/{qq}']['P_{a/q} = P_{1/q}'] = red(Ps[1] - Ps[a]) == 0
out['D Heis'] = heis
json.dump(out, open('/home/ben/chipalgebra/mining/g-crystals/groups.json', 'w'), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
