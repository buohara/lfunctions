"""A covariant derivative with the symmetry SU(3) and no mesh: its variety, its sums modulo p, and the L-functions by representation.

The derivative. On the line of one coupling t,

    D = d + (N + t E) dt/t,      N = e_12 + e_23 (one step up the three copies),  E = e_31 (the step that closes the ring),

a field in the algebra of SL(3) (Frenkel and Gross 2009). A flat section (f, t f', (t d/dt)^2 f) obeys
(t d/dt)^3 f = t f, so f = sum of t^n / n!^3. The same f is the mean of exp(x + y + t/(xy)) over the two turns x, y:
the variety is  x + y + z = s  with  x y z = t,  the weight exp(tr U) of one face on the turns of U in SU(3), t = beta^3.
Limit: for two copies the same construction gives (t d/dt)^2 f = t f, f = I_0(2 sqrt t), and x + t/x, the photon's face.

Modulo p. The sum of e((x + y + t/(xy))/p) over the units x, y is Kl_3(t). For each t it is alpha_1 + alpha_2 + alpha_3
with |alpha| = p and product p^3 (Deligne), so alpha/p is a class theta_t of SU(3): p - 1 classes for each prime.

What is measured.
 1. B(a, b; p) = p^(a + b) * sum over t of chi_(a,b)(theta_t), exactly, for every representation with a + b <= 6.
    Method: arithmetic modulo three primes l = 1 mod p, where a p-th root of 1 exists, joined by the Chinese remainder
    theorem. Checks by hand: B(1,0) = -1, B(1,1) = -(p + 1) (from Gauss sums: sum |Kl_3|^2 = p^3 - p^2 - p - 1).
 2. The split  -B = (end t = 0) + (end t = infinity) + (pure part).  The end t = 0 is a sum of powers of p, one for each
    piece of the representation under the rotations SO(3) inside SU(3). The end t = infinity is p^(a + b) times a sign for
    each vector of weight zero fixed by the turn of the three copies. The pure part has
    rank = (dim - zero weights)/3 - pieces under SO(3) - fixed vectors.
 3. The pure parts of rank 2 against the LMFDB.

Literature: items 2 and 3 for (4,0), (2,1), (2,2) are Theorem 1.7 of Y. Qin, "L-functions of Kloosterman sheaves"
(arXiv 2305.04882); this script reproduces them. The pieces of rank 4 and more are not in that theorem.

Run:  python3 kloosterman_su3.py [bound on p, default 400]     (a few seconds; needs the LMFDB mirror for the labels)
"""
import json
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from route import identify  # noqa: E402

REPS = [(a, b) for a in range(7) for b in range(a + 1) if 1 <= a + b <= 6]      # B(a, b) = B(b, a)


def aux_primes(p, n=3, start=2 ** 30):
    out, l = [], start - (start % p) + 1
    while len(out) < n:
        if sp.isprime(l):
            out.append(l)
        l += p
    return out


def kl3_table(p, l):
    """Kl_3(t) for t = 1 .. p - 1, with e(1/p) replaced by an element of order p modulo l"""
    g = 2
    while pow(g, (l - 1) // p, l) == 1:
        g += 1
    z = pow(g, (l - 1) // p, l)
    zp = np.ones(p, dtype=np.int64)
    for r in range(1, p):
        zp[r] = zp[r - 1] * z % l
    x = np.arange(1, p, dtype=np.int64)
    inv = np.array([pow(int(v), -1, p) for v in x], dtype=np.int64)
    u = np.arange(p, dtype=np.int64)
    kl2 = zp[(x[:, None] + inv[:, None] * u[None, :]) % p].sum(axis=0) % l                # sum over x of psi(x + u/x)
    return (zp[x][:, None] * kl2[(inv[:, None] * x[None, :]) % p] % l).sum(axis=0) % l    # sum over z of psi(z) Kl_2(t/z)


def sums(p):
    """B(a, b; p) for every representation of REPS"""
    ls, res = aux_primes(p), {r: [] for r in REPS}
    for l in ls:
        e1 = kl3_table(p, l)
        e2 = p * e1[::-1] % l                      # alpha_1 alpha_2 + ... = p * conjugate of Kl_3(t) = p Kl_3(-t)
        e3 = pow(p, 3, l)
        h = [np.ones(p - 1, dtype=np.int64), e1.copy(), (e1 * e1 - e2) % l]
        for j in range(3, 8):
            h.append((e1 * h[j - 1] % l - e2 * h[j - 2] % l + e3 * h[j - 3]) % l)
        for a, b in REPS:                          # the character: h_(a+b) h_b - h_(a+b+1) h_(b-1)
            s = h[a + b] * h[b] % l
            if b:
                s = (s - h[a + b + 1] * h[b - 1]) % l
            res[(a, b)].append(int(s.sum() % l) * pow(pow(p, b, l), -1, l) % l)
    M = ls[0] * ls[1] * ls[2]
    out = {}
    for r in REPS:
        v = int(sp.ntheory.modular.crt(ls, res[r])[0])
        out[r] = v - M if v > M // 2 else v
    return out


def branching(a, b):
    """dimension, zero weights, trace of the turn of the three copies on them, pieces under SO(3) as {spin: number}"""
    x, y, q = sp.symbols("x y q")

    def schur(e1, e2):
        h = [sp.Integer(1), e1, sp.expand(e1 * e1 - e2)]
        for j in range(3, a + b + 2):
            h.append(sp.expand(e1 * h[j - 1] - e2 * h[j - 2] + h[j - 3]))
        return sp.expand(h[a + b] * h[b] - (h[a + b + 1] * h[b - 1] if b else 0))

    c = sp.Poly(sp.expand(schur(q + 1 + 1 / q, q + 1 + 1 / q) * q ** (a + b)), q).all_coeffs()[::-1]
    co = lambda j: int(c[j + a + b]) if 0 <= j + a + b < len(c) else 0
    spins = {j: co(j) - co(j + 1) for j in range(a + b + 1) if co(j) - co(j + 1)}
    full = schur(x + y + 1 / (x * y), 1 / x + 1 / y + x * y)
    n = 2 * (a + b)
    zero = int(sp.Poly(sp.expand(full * (x * y) ** n), x, y).coeff_monomial((x * y) ** n))
    return int(full.subs({x: 1, y: 1})), zero, int(schur(sp.Integer(0), sp.Integer(0))), spins


def norms(a, b):
    """the norms m1^2 + m2^2 + m3^2 - m1 m2 - m1 m3 - m2 m3 of the weights of the representation"""
    x, y = sp.symbols("x y")
    h = [sp.Integer(1)]
    e1, e2 = x + y + 1, x * y + x + y                                   # the three copies as x, y, 1
    h += [e1, sp.expand(e1 * e1 - e2)]
    for j in range(3, a + b + 2):
        h.append(sp.expand(e1 * h[j - 1] - e2 * h[j - 2] + x * y * h[j - 3]))
    s = sp.Poly(sp.expand(h[a + b] * h[b] - (h[a + b + 1] * h[b - 1] if b else 0)), x, y)
    out = set()
    for (m1, m2), _ in s.terms():
        m3 = a + 2 * b - m1 - m2
        out.add(m1 * m1 + m2 * m2 + m3 * m3 - m1 * m2 - m1 * m3 - m2 * m3)
    return sorted(out)


def main():
    bound = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    primes = [int(p) for p in sp.primerange(5, bound)]
    info = {r: branching(*r) for r in REPS}
    B = {}
    for p in primes:
        B[p] = sums(p)
        assert B[p][(1, 0)] == -1 and B[p][(1, 1)] == -(p + 1) and B[p][(2, 0)] == -1 - p * p
    print(f"B(a, b; p) for {len(REPS)} representations at {len(primes)} primes from 5 to {primes[-1]}; "
          f"B(1,0) = -1, B(1,1) = -(p + 1), B(2,0) = -1 - p^2 at {len(primes)} of {len(primes)}")

    chi3 = lambda p: 1 if p % 3 == 1 else -1
    end0 = lambda r, p: sum(m * p ** (r[0] + r[1] - j) for j, m in info[r][3].items())
    known_inf = {(3, 0): ("chi_-3(p) p^3", lambda p: chi3(p) * p ** 3), (2, 2): ("p^4", lambda p: p ** 4)}
    print("\n rep    dim  zero  Swan  SO(3)  fixed  rank   primes of the norms of the weights")
    table = {}
    for r in REPS:
        dim, zero, trc, spins = info[r]
        swan, pieces, fixed = (dim - zero) // 3, sum(spins.values()), (zero + 2 * trc) // 3
        bad = sorted({int(q) for n in norms(*r) if n > 1 for q in sp.primefactors(n)})
        table[r] = {"dim": dim, "zero": zero, "swan": swan, "so3": spins, "fixed": fixed, "rank": swan - pieces - fixed, "primes": bad}
        print(f" {r}  {dim:3d}  {zero:3d}  {swan:4d}  {pieces:4d}  {fixed:4d}  {swan - pieces - fixed:4d}    {bad}")

    k = sum(1 for p in primes if -B[p][(3, 0)] == end0((3, 0), p) + chi3(p) * p ** 3)
    print(f"\n(3,0), rank 0: -B = 1 + p^2 + chi_-3(p) p^3 at {k} of {len(primes)} primes")

    rows = identify._query("SELECT label, weight, level, traces[1:%s] FROM mf_newforms WHERE dim = 1 AND char_order = 1 "
                           "AND weight IN (2, 4) AND level <= 100", (bound,))
    found, pure = {}, {}
    for r in [(2, 1), (4, 0), (2, 2), (3, 1), (5, 0)]:
        tinf = known_inf.get(r, ("0", lambda p: 0))[1]
        m = {p: -B[p][r] - end0(r, p) - tinf(p) for p in primes}
        assert all(m[p] % p ** 3 == 0 for p in primes)
        c = {p: m[p] // p ** 3 for p in primes}
        pure[r] = c
        w = r[0] + r[1] - 2.5                                              # |c_p| <= rank p^w
        line = f"({r[0]},{r[1]}), rank {table[r]['rank']}: pure part = p^3 c_p, max |c_p| / p^{w} = {max(abs(c[p]) / p ** w for p in primes):.3f}"
        if rows is None:
            print(line, "; LMFDB not reached")
            continue
        hits = []
        for label, wt, N, tr in rows:
            good = [p for p in primes if int(N) % p]
            if all(c[p] == int(tr[p - 1]) for p in good):
                hits.append((label, len(good), {p: c[p] for p in primes if int(N) % p == 0}))
        found[r] = hits
        print(line, "; forms:", [(h[0], f"{h[1]} of {h[1]} primes", f"at the primes of the level: {h[2]}") for h in hits] or "none of level <= 100")
        if not hits:
            print("      c_p =", [c[p] for p in primes[:14]])

    json.dump({"primes": primes,
               "B": {str(p): {f"{a},{b}": B[p][(a, b)] for a, b in REPS} for p in primes},
               "table": {f"{a},{b}": {**table[(a, b)], "so3": {str(j): m for j, m in table[(a, b)]["so3"].items()}} for a, b in REPS},
               "pure": {f"{a},{b}": {str(p): v for p, v in c.items()} for (a, b), c in pure.items()},
               "forms": {f"{a},{b}": [h[0] for h in hs] for (a, b), hs in found.items()}},
              open(os.path.join(HERE, "kloosterman_su3.json"), "w"), indent=0)


if __name__ == "__main__":
    main()
