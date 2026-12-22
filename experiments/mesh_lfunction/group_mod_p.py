"""Group elements with entries modulo p as the counted unknown: two constant steps on one face, sorted by flux.

The system. One plane of the mesh with a constant field: one group element on each of the two directions, A and B. The
flux of the face is F = A B A^-1 B^-1, and a change of frame is A, B -> g A g^-1, g B g^-1. The entries of A and B are
read modulo p, and the pairs are counted. A count "per frame" is the number of pairs divided by the order of the group.

The groups modulo p.
    U(1):   a + b i with a^2 + b^2 = 1 modulo p.
    SU(2):  rotors a + b e12 + c e31 + d e23 with a^2 + b^2 + c^2 + d^2 = 1 modulo p (p^3 - p of them).
    SU(3):  SL(3, F_p), the 3 x 3 arrays modulo p of unit determinant, with g^-1 in the place of g^+. This is M M^+ = 1
            read modulo a prime that splits in the ring of the entries (p = 1 mod 3 for the Eisenstein integers, p = 1
            mod 4 for Z[i]). At the other primes the reduction is the unitary group over the field of p^2 elements,
            which is not counted here.

The field equation. It is that of unit_solutions.py: with E_mu = sum over nu of [F(mu, nu) + F(mu, nu^-1)], a solution
has the traceless antihermitian part of E_mu equal to zero. For a group element the antihermitian part is (g - g^-1)/2,
which is a polynomial in the entries, so the equation is read modulo p as it stands. On one plane
F(A, B^-1) = B^-1 F^-1 B and F(B, A^-1) = A^-1 F A, so with P(F) = F - F^-1 less the mean of its diagonal the equation is

    P(F) commutes with A and with B.

Check: the direct form and this form are counted separately and agree (SU(3) at p = 2 and 5). Limit: commuting steps
have F = 1 and P = 0, and are solutions.

The counting tool. Frobenius (1896): the number of pairs with A B A^-1 B^-1 = F is |G| times the sum over the
characters of chi(F) / chi(1). Part 0 is the case by hand, the eight quaternions.

Run:  python3 group_mod_p.py        (about 1 minute)
"""
import collections
import itertools
import json
import os

import numba as nb
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def primes(lo, hi):
    return [p for p in range(lo, hi) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


# ------------------------------------------------------------------------------------- part 0: the eight quaternions

def qmul(x, y, p=None):
    a0, a1, a2, a3 = np.moveaxis(x, -1, 0)
    b0, b1, b2, b3 = np.moveaxis(y, -1, 0)
    out = np.stack([a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3, a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
                    a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1, a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0], axis=-1)
    return out if p is None else out % p


def rev(x, p=None):
    out = x * np.array([1, -1, -1, -1])
    return out if p is None else out % p


def eight_quaternions():
    Q = np.array([s * np.eye(4, dtype=np.int64)[k] for k in range(4) for s in (1, -1)])
    A, B = Q[:, None], Q[None, :]
    F = qmul(qmul(A, B), qmul(rev(A), rev(B)))
    flat = int((F == np.array([1, 0, 0, 0])).all(-1).sum())
    half = int((F == np.array([-1, 0, 0, 0])).all(-1).sum())
    # the characters at F = 1 and F = -1: four of size 1 with the value 1, one of size 2 with the values 2 and -2
    by_formula = (8 * (4 + 2 // 2), 8 * (4 - 2 // 2))
    return dict(pairs=64, flux_one=flat, flux_minus_one=half, frobenius=by_formula)


# ------------------------------------------------------------------------------------- part 1: U(1) modulo p

def circle(p):
    r = np.arange(p)
    a, b = np.meshgrid(r, r, indexing="ij")
    return int(((a * a + b * b) % p == 1).sum())


# ------------------------------------------------------------------------------------- part 2: SU(2) modulo p

def rotors(p):
    r = np.arange(p)
    a, b, c, d = np.meshgrid(r, r, r, r, indexing="ij")
    ok = (a * a + b * b + c * c + d * d) % p == 1
    return np.stack([a[ok], b[ok], c[ok], d[ok]], axis=1).astype(np.int64)


def surface(p):
    """the number of points modulo p of x^2 + y^2 + z^2 - x y z - 2 = k, for every k"""
    r = np.arange(p)
    x, y, z = np.meshgrid(r, r, r, indexing="ij")
    return np.bincount(((x * x + y * y + z * z - x * y * z - 2) % p).ravel(), minlength=p)


def su2_face(p):
    G = rotors(p)
    n = len(G)
    A, B = G[:, None, :], G[None, :, :]
    At, Bt = rev(A, p), rev(B, p)
    F = qmul(qmul(A, B, p), qmul(At, Bt, p), p)                        # A B A^-1 B^-1
    flat = (F == np.array([1, 0, 0, 0])).all(-1)
    half = (F == np.array([p - 1, 0, 0, 0])).all(-1)
    k = (2 * F[..., 0]) % p                                            # twice the scalar part of the flux
    by_k = np.bincount(k.ravel(), minlength=p)
    S = surface(p)
    # the field equation in its direct form: the bivector part of F(A, B) + F(A, B^-1), and of F(B, A) + F(B, A^-1)
    EA = (F + qmul(qmul(A, Bt, p), qmul(At, B, p), p))[..., 1:] % p
    EB = (rev(F, p) + qmul(qmul(B, At, p), qmul(Bt, A, p), p))[..., 1:] % p
    sol = (EA == 0).all(-1) & (EB == 0).all(-1)
    return dict(p=p, order=n, order_rule=p ** 3 - p, flat_per_frame=int(flat.sum()) / n, flat_rule=p + 4, half_per_frame=int(half.sum()) / n,
                surface_cases=[int(sum(by_k[q] == n * S[q] for q in range(p) if q != 2)), p - 1],
                solutions_per_frame=int(sol.sum()) / n, solutions_not_flat_or_half=int((sol & ~flat & ~half).sum()) / n)


def surface_rule(ps):
    ok = tot = 0
    for p in ps:
        S = surface(p)
        for k in range(p):
            if k != 2:
                tot += 1
                ok += int(S[k] == p * p + (3 * legendre(k - 2, p) + legendre(k * k - 4, p)) * p + 1)
    return [ok, tot]


# ------------------------------------------------------------------------------------- part 3: SU(3) modulo p

def sl3(p):
    rows = np.array(list(itertools.product(range(p), repeat=3)), dtype=np.int64)
    R1, R2 = rows[:, None, :], rows[None, :, :]
    cr = np.stack([R1[..., 1] * R2[..., 2] - R1[..., 2] * R2[..., 1], R1[..., 2] * R2[..., 0] - R1[..., 0] * R2[..., 2],
                   R1[..., 0] * R2[..., 1] - R1[..., 1] * R2[..., 0]], axis=-1)
    out = []
    for r0 in rows[1:]:
        i, j = np.nonzero((cr @ r0) % p == 1)                          # the determinant is r0 . (r1 x r2)
        M = np.empty((len(i), 9), dtype=np.int64)
        M[:, 0:3], M[:, 3:6], M[:, 6:9] = r0, rows[i], rows[j]
        out.append(M)
    return np.concatenate(out)


@nb.njit(cache=True)
def mul3(x, y, p, out):
    for i in range(3):
        for j in range(3):
            out[3 * i + j] = (x[3 * i] * y[j] + x[3 * i + 1] * y[3 + j] + x[3 * i + 2] * y[6 + j]) % p


@nb.njit(parallel=True, cache=True)
def inverses(G, p):
    out = np.empty_like(G)
    for k in nb.prange(len(G)):
        a = G[k]
        out[k, 0] = (a[4] * a[8] - a[5] * a[7]) % p
        out[k, 1] = (a[2] * a[7] - a[1] * a[8]) % p
        out[k, 2] = (a[1] * a[5] - a[2] * a[4]) % p
        out[k, 3] = (a[5] * a[6] - a[3] * a[8]) % p
        out[k, 4] = (a[0] * a[8] - a[2] * a[6]) % p
        out[k, 5] = (a[2] * a[3] - a[0] * a[5]) % p
        out[k, 6] = (a[3] * a[7] - a[4] * a[6]) % p
        out[k, 7] = (a[1] * a[6] - a[0] * a[7]) % p
        out[k, 8] = (a[0] * a[4] - a[1] * a[3]) % p
    return out


@nb.njit(parallel=True, cache=True)
def labels(G, p):
    """the class of an element under a change of basis: its characteristic equation, whether some g - c has rank 1 or
    less (the element then obeys an equation of degree 2), and whether it is a multiple of 1"""
    out = np.empty(len(G), dtype=np.int64)
    for k in nb.prange(len(G)):
        a = G[k]
        t = (a[0] + a[4] + a[8]) % p
        e2 = (a[0] * a[4] - a[1] * a[3] + a[0] * a[8] - a[2] * a[6] + a[4] * a[8] - a[5] * a[7]) % p
        low = 0
        for c in range(p):
            m = a.copy()
            m[0] -= c
            m[4] -= c
            m[8] -= c
            rank1 = True
            for i in range(3):
                for j in range(i + 1, 3):
                    for u in range(3):
                        for v in range(u + 1, 3):
                            if (m[3 * i + u] * m[3 * j + v] - m[3 * i + v] * m[3 * j + u]) % p != 0:
                                rank1 = False
            if rank1:
                low = 1
        scal = 1 if (a[1] == 0 and a[2] == 0 and a[3] == 0 and a[5] == 0 and a[6] == 0 and a[7] == 0 and a[0] == a[4] and a[4] == a[8]) else 0
        out[k] = ((t * p + e2) * 2 + low) * 2 + scal
    return out


@nb.njit(parallel=True, cache=True)
def face_counts(G, Gi, a, ai, p, third, nblk):
    """for one first step a and every second step B: the pairs and the solutions of the field equation, by the kind of
    the flux (0 flat, 1 a multiple of 1 other than 1, 2 with F^2 = 1, 3 the rest)"""
    n = len(G)
    pairs = np.zeros((nblk, 4), dtype=np.int64)
    sols = np.zeros((nblk, 4), dtype=np.int64)
    for c in nb.prange(nblk):
        t1, t2, F, Fi, P = np.empty(9, np.int64), np.empty(9, np.int64), np.empty(9, np.int64), np.empty(9, np.int64), np.empty(9, np.int64)
        for k in range(c * n // nblk, (c + 1) * n // nblk):
            B, Bi = G[k], Gi[k]
            mul3(a, B, p, t1)
            mul3(ai, Bi, p, t2)
            mul3(t1, t2, p, F)                                         # F = a B a^-1 B^-1
            mul3(B, a, p, t1)
            mul3(Bi, ai, p, t2)
            mul3(t1, t2, p, Fi)                                        # F^-1 = B a B^-1 a^-1
            if F[1] == 0 and F[2] == 0 and F[3] == 0 and F[5] == 0 and F[6] == 0 and F[7] == 0 and F[0] == F[4] and F[4] == F[8]:
                kind = 0 if F[0] == 1 else 1
            else:
                mul3(F, F, p, t1)
                sq = t1[0] == 1 and t1[4] == 1 and t1[8] == 1 and t1[1] == 0 and t1[2] == 0 and t1[3] == 0 and t1[5] == 0 and t1[6] == 0 and t1[7] == 0
                kind = 2 if sq else 3
            pairs[c, kind] += 1
            if third < 0:
                continue
            for i in range(9):
                P[i] = (F[i] - Fi[i]) % p
            m = ((P[0] + P[4] + P[8]) * third) % p
            P[0] = (P[0] - m) % p
            P[4] = (P[4] - m) % p
            P[8] = (P[8] - m) % p
            ok = True
            mul3(P, B, p, t1)
            mul3(B, P, p, t2)
            for i in range(9):
                if t1[i] != t2[i]:
                    ok = False
            mul3(P, a, p, t1)
            mul3(a, P, p, t2)
            for i in range(9):
                if t1[i] != t2[i]:
                    ok = False
            if ok:
                sols[c, kind] += 1
    return pairs.sum(axis=0), sols.sum(axis=0)


def direct_solutions(G, Gi, p, first, cnt):
    """the field equation in its direct form: the number of solutions, with the first step over one element of each class"""
    third = pow(3, -1, p)
    I = np.eye(3, dtype=np.int64)
    M, Mi = G.reshape(-1, 3, 3), Gi.reshape(-1, 3, 3)
    mm = lambda x, y: (x @ y) % p

    def P(g, gi):
        d = (g - gi) % p
        tr = np.trace(d, axis1=1, axis2=2) % p
        return (d - (tr * third % p)[:, None, None] * I) % p

    total = 0
    for k, w in zip(first, cnt):
        a, ai = M[k][None], Mi[k][None]
        F, Fi = mm(mm(a, M), mm(ai, Mi)), mm(mm(M, a), mm(Mi, ai))
        F2, F2i = mm(mm(a, Mi), mm(ai, M)), mm(mm(Mi, a), mm(M, ai))    # a B^-1 a^-1 B and its inverse
        F3, F3i = mm(mm(M, ai), mm(Mi, a)), mm(mm(ai, M), mm(a, Mi))    # B a^-1 B^-1 a and its inverse
        EA = (P(F, Fi) + P(F2, F2i)) % p
        EB = (P(Fi, F) + P(F3, F3i)) % p
        total += int(w) * int(((EA == 0).all(axis=(1, 2)) & (EB == 0).all(axis=(1, 2))).sum())
    return total


def orders(G, p):
    M = G.reshape(-1, 3, 3)
    I = np.eye(3, dtype=np.int64)
    order = np.zeros(len(M), dtype=np.int64)
    X = M.copy()
    for k in range(1, 4 * p ** 3):
        order[(X == I).all(axis=(1, 2)) & (order == 0)] = k
        if order.all():
            break
        X = (X @ M) % p
    return collections.Counter(order.tolist())


def su3_face(p, with_orders, direct):
    G = sl3(p)
    Gi = inverses(G, p)
    n = len(G)
    lab = labels(G, p)
    uniq, first, cnt = np.unique(lab, return_index=True, return_counts=True)
    third = pow(3, -1, p) if p != 3 else -1
    pairs, sols = np.zeros(4, dtype=object), np.zeros(4, dtype=object)
    for k, w in zip(first, cnt):
        a, b = face_counts(G, Gi, G[k].copy(), Gi[k].copy(), p, third, 64)
        pairs += int(w) * a.astype(object)
        sols += int(w) * b.astype(object)
    kinds = ["flat", "a multiple of 1", "F^2 = 1", "other"]
    out = dict(p=p, order=n, order_rule=p ** 3 * (p * p - 1) * (p ** 3 - 1), classes_under_change_of_basis=len(uniq),
               flat_per_frame=int(pairs[0]) / n, flat_rule=p * p + p + (8 if p % 3 == 1 else 0),
               centre_per_frame=int(pairs[1]) / n, centre_rule=2 if p % 3 == 1 else 0,
               pairs_per_frame={kinds[i]: int(pairs[i]) / n for i in range(4)})
    if third >= 0:
        out["solutions_per_frame"] = {kinds[i]: int(sols[i]) / n for i in range(4)}
        out["solutions_per_frame"]["all"] = int(sols.sum()) / n
    if direct:
        out["direct_form"] = [direct_solutions(G, Gi, p, first, cnt), int(sols.sum())]
    if with_orders:
        o = orders(G, p)
        free = sorted(k for k in o if k % p)
        out["orders"] = {str(k): v for k, v in sorted(o.items())}
        out["orders_prime_to_p"] = free
        out["gears"] = [(p - 1) ** 2, p * p - 1, p * p + p + 1]
        out["orders_divide_a_gear"] = all((p * p - 1) % k == 0 or (p * p + p + 1) % k == 0 for k in free)
    return out


def main():
    out = {}
    q = eight_quaternions()
    out["eight_quaternions"] = q
    print(f"Part 0. The eight quaternions: pairs with flux 1: {q['flux_one']}, with flux -1: {q['flux_minus_one']};  Frobenius's sum: {q['frobenius']}")

    ps = primes(3, 48)
    c = [(p, circle(p)) for p in ps]
    out["circle"] = [dict(p=p, count=v, rule=p - legendre(-1, p)) for p, v in c]
    print(f"Part 1. U(1): a^2 + b^2 = 1 modulo p has p - 1 solutions for p = 1 mod 4 and p + 1 for p = 3 mod 4: "
          f"{sum(v == p - legendre(-1, p) for p, v in c)} of {len(c)} primes")

    print("Part 2. SU(2) modulo p: two steps on a face, by flux.")
    out["su2"] = []
    for p in (3, 5, 7, 11, 13):
        r = su2_face(p)
        out["su2"].append(r)
        print(f"  p = {p:>2}: rotors {r['order']} (p^3 - p = {r['order_rule']});  per frame: flat {r['flat_per_frame']:g} (p + 4 = {r['flat_rule']}),"
              f" flux -1: {r['half_per_frame']:g};  pairs with 2 <F> = k against the surface: {r['surface_cases'][0]} of {r['surface_cases'][1]};"
              f"  field equation: {r['solutions_per_frame']:g}, of which not flat or a half turn: {r['solutions_not_flat_or_half']:g}", flush=True)
    out["surface_rule"] = surface_rule(ps)
    print(f"  the surface x^2 + y^2 + z^2 - x y z - 2 = k has p^2 + [3 (k - 2 | p) + (k^2 - 4 | p)] p + 1 points: {out['surface_rule'][0]} of {out['surface_rule'][1]} cases (p < 48, k != 2)")

    print("Part 3. SU(3) modulo p as SL(3, F_p): two steps on a face, by flux.")
    out["su3"] = []
    for p in (2, 3, 5, 7):
        r = su3_face(p, with_orders=p < 7, direct=p in (2, 5))
        out["su3"].append(r)
        line = (f"  p = {p}: order {r['order']};  per frame: flat {r['flat_per_frame']:g} (rule {r['flat_rule']}), flux a multiple of 1: {r['centre_per_frame']:g} (rule {r['centre_rule']}),"
                f" F^2 = 1: {r['pairs_per_frame']['F^2 = 1']:g}")
        if "solutions_per_frame" in r:
            line += f"\n         field equation, per frame: {r['solutions_per_frame']}"
        if "direct_form" in r:
            line += f"\n         the direct form of the field equation against the form with P(F): {r['direct_form'][0]} and {r['direct_form'][1]} solutions"
        if "orders" in r:
            line += f"\n         orders prime to p: {r['orders_prime_to_p']};  gears of {r['gears']} teeth;  every such order divides p^2 - 1 or p^2 + p + 1: {r['orders_divide_a_gear']}"
        print(line, flush=True)
    json.dump(out, open(os.path.join(HERE, "group_mod_p.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
