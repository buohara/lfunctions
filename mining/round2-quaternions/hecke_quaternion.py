"""The rule r3(m p^2) = (p + 1 - chi(p)) r3(m) derived from the geometric product. Run time: about 2 minutes.

A character of the group Z^3 is a whole vector k = a e1 + b e2 + c e3. Multiplied by the pseudoscalar I it is the
bivector I k, a pure quaternion, and (I k)^2 = -k^2 = -m. The even multivectors with whole coefficients form the
Lipschitz quaternions; q of norm q q~ = p acts on k by k -> q k q~, a rotation of k times the scale p, so the norm
goes from m to p^2 m.

Checked here, for m squarefree and p an odd prime not dividing m:
 (A) the Lipschitz quaternions of norm p fall into p + 1 classes under q -> u q (u in the 8 units); the number of
     classes equals the number of points of the conic a^2 + b^2 + c^2 = 0 modulo p;
 (B) for each class, the images q k q~ of all k, taken modulo p, lie on one line, an isotropic point of the conic;
 (C) for each k of norm m, the number of classes with q k q~ = 0 modulo p equals 1 + (-m/p), the number of roots of
     x^2 = -m modulo p, i.e. the number of eigenvalues of I k fixed by Frobenius x -> x^p;
 (D) every k' of norm p^2 m that is not p times a whole vector is q k q~ for exactly 8 pairs (q, k), q over all
     8(p + 1) quaternions of norm p (the pairs (q u, u~ k u));
 (E) hence 8(p + 1) r3(m) = 8(1 + chi) r3(m) + 8 (r3(p^2 m) - r3(m)), i.e. r3(p^2 m) = (p + 1 - chi) r3(m);
 (F) the Dirichlet series along squares: sum_n r3(m n^2) n^-s = r3(m) * 1/(1 - 2^-s)
       * prod_{p odd} (1 - chi_m(p) p^-s) / ((1 - p^-s)(1 - p^(1-s))),   chi_m(p) = (-m/p),
     tested coefficient by coefficient, including the factors at 2 and at the primes dividing m;
 (G) r3(m) = c2(m) sqrt(m) L2(1, chi_m) / pi, with L2 the L-function without its factor at 2 and
     c2 = 24 (m = 1, 2, 5, 6 mod 8), 16 (m = 3 mod 8), 0 (m = 7 mod 8).
"""
import json, itertools, math, os
import numpy as np
from sympy import primerange, factorint, jacobi_symbol
from mpmath import mp, mpf, pi, nsum, inf

HERE = os.path.dirname(os.path.abspath(__file__))
mp.dps = 30


def qmul(x, y):
    a1, b1, c1, d1 = x
    a2, b2, c2, d2 = y
    return (a1*a2 - b1*b2 - c1*c2 - d1*d2, a1*b2 + b1*a2 + c1*d2 - d1*c2,
            a1*c2 - b1*d2 + c1*a2 + d1*b2, a1*d2 + b1*c2 - c1*b2 + d1*a2)


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


UNITS = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
UNITS = UNITS + [tuple(-t for t in u) for u in UNITS]


def norm_p_classes(p):
    R = int(math.isqrt(p))
    allq = [q for q in itertools.product(range(-R, R+1), repeat=4) if sum(t*t for t in q) == p]
    seen, reps = set(), []
    for q in allq:
        if q in seen:
            continue
        reps.append(q)
        for u in UNITS:
            seen.add(qmul(u, q))
    return len(allq), reps


def vectors(m):
    R = int(math.isqrt(m))
    out = []
    for a in range(-R, R+1):
        for b in range(-R, R+1):
            r = m - a*a - b*b
            if r < 0:
                continue
            c = math.isqrt(r)
            if c * c == r:
                out += [(a, b, c)] if c == 0 else [(a, b, c), (a, b, -c)]
    return out


def act(q, k):
    x = qmul(qmul(q, (0,) + k), conj(q))
    assert x[0] == 0
    return x[1:]


out = {}
# (A) and (B)
A = B = triedA = 0
for p in primerange(3, 60):
    n, reps = norm_p_classes(p)
    conic = sum(1 for a in range(p) for b in range(p) for c in range(p) if (a*a+b*b+c*c) % p == 0)
    conic_points = (conic - 1) // (p - 1)
    triedA += 1
    A += (len(reps) == p + 1 == conic_points and n == 8 * (p + 1))
    # (B): images of the three basis vectors span at most a line modulo p, and that line is isotropic
    okB = True
    for q in reps:
        imgs = [np.array(act(q, e)) % p for e in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]]
        nz = [v for v in imgs if v.any()]
        base = nz[0]
        for v in nz:
            if np.any(np.cross(base, v) % p):
                okB = False
        okB &= int(base @ base) % p == 0
    B += okB
out["(A) classes of norm p = p + 1 = points of the conic, and 8(p+1) quaternions"] = f"{A} of {triedA} primes 3..59"
out["(B) images mod p of each class lie on one isotropic point"] = f"{B} of {triedA} primes"

# (C), (D), (E). (C) uses one representative of each class q ~ u q; (D) uses all 8(p + 1) quaternions of norm p,
# since q u k u~ q~ = (q u) k (q u)~ gives each image from 8 pairs (q u, u~ k u).
C = triedC = D = triedD = E = triedE = 0
for p in primerange(3, 24):
    _, reps = norm_p_classes(p)
    allq = [qmul(u, q) for u in UNITS for q in reps]
    for m in range(1, 100):
        if any(e > 1 for e in factorint(m).values()) or m % p == 0:
            continue
        ks = vectors(m)
        chi = jacobi_symbol(-m, p)
        hits = {}
        for k in ks:
            zero = sum(all(t % p == 0 for t in act(q, k)) for q in reps)
            triedC += 1
            C += (zero == 1 + chi)
            for q in allq:
                kp = act(q, k)
                if not all(t % p == 0 for t in kp):
                    hits[kp] = hits.get(kp, 0) + 1
        prim = [v for v in vectors(m * p * p) if not all(t % p == 0 for t in v)]
        triedD += 1
        D += (set(hits) == set(prim) and all(c == 8 for c in hits.values()))
        triedE += 1
        E += (len(vectors(m * p * p)) == (p + 1 - chi) * len(ks))
out["(C) classes killing k mod p = 1 + (-m/p)"] = f"{C} of {triedC} vectors k (m squarefree < 100, p < 24)"
out["(D) each primitive k' of norm p^2 m is q k q~ for exactly 8 pairs (q, k)"] = f"{D} of {triedD} pairs (m, p)"
out["(E) r3(p^2 m) = (p + 1 - chi) r3(m)"] = f"{E} of {triedE} pairs (m, p)"
# by hand, m = 1, p = 3: classes of norm 3 and the images of k = e1
_, reps3 = norm_p_classes(3)
out["by hand p = 3: class representatives"] = reps3
out["by hand p = 3: images of e1"] = [act(q, (1, 0, 0)) for q in reps3]

# (F) coefficients of the series along squares
NM = 200000
R = int(NM ** .5)
r1 = np.zeros(NM + 1, dtype=np.int64)
for a in range(-R, R + 1):
    r1[a * a] += 1
r2 = np.convolve(r1, r1)[:NM + 1]
r3 = np.convolve(r2, r1)[:NM + 1]


def local(m, p, e):
    """coefficient of X^e in (1 - chi X)/((1 - X)(1 - pX)) at odd p, or 1/(1 - X) at p = 2."""
    if p == 2:
        return 1
    chi = int(jacobi_symbol(-m, p)) if m % p else 0
    # (1 - chi X) * sum_j X^j * sum_i p^i X^i
    full = sum(p ** i for i in range(e + 1))
    prev = sum(p ** i for i in range(e)) if e >= 1 else 0
    return full - chi * prev


F = triedF = 0
for m in range(1, 400):
    if any(e > 1 for e in factorint(m).values()) or r3[m] == 0:
        continue
    for n in range(2, int((NM / m) ** .5) + 1):
        pred = r3[m]
        for p, e in factorint(n).items():
            pred *= local(m, p, e)
        triedF += 1
        F += (r3[m * n * n] == pred)
out["(F) sum_n r3(m n^2) n^-s = r3(m)/(1-2^-s) prod_p (1-chi p^-s)/((1-p^-s)(1-p^(1-s)))"] = \
    f"{F} of {triedF} coefficients (m squarefree < 400, m n^2 <= {NM})"

# (G) the class-number link, written with L2 (no factor at 2)
from cypari import pari
G = triedG = 0
ratios = {}
for m in range(1, 3000):
    if not pari.issquarefree(m):
        continue
    D = int(pari.coredisc(-m))
    # L(1, chi_D) from the class number formula is used only as a fast evaluator here; L2 removes the factor at 2
    h, w = int(pari.qfbclassno(D)), {-3: 6, -4: 4}.get(D, 2)
    L1 = 2 * mpf(pi) * h / (w * mp.sqrt(-D))
    L2 = L1 * (1 - int(pari.kronecker(D, 2)) / mpf(2))
    c2 = {1: 24, 2: 24, 5: 24, 6: 24, 3: 16, 7: 0}[m % 8]
    triedG += 1
    G += abs(c2 * mp.sqrt(m) * L2 / pi - int(r3[m])) < mpf(10) ** -20
out["(G) r3(m) = c2(m mod 8) sqrt(m) L2(1, chi_m)/pi"] = f"{G} of {triedG} squarefree m < 3000"

for k, v in out.items():
    print(k, ":", v)
json.dump(out, open(os.path.join(HERE, "hecke_quaternion.json"), "w"), indent=1, default=str)
