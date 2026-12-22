"""Group elements on the edges, counted: the Gell-Mann elements as rotors, and rotors with whole-number parts.

The model. Take three planes with unit vectors (e_k, f_k), k = 1, 2, 3, a space of 6 dimensions, and the bivector
J = e_1 f_1 + e_2 f_2 + e_3 f_3 that turns every plane by the same angle. The bivectors that commute with J and have no
part along J are 8 in number:

    e_j e_k + f_j f_k,   e_j f_k - f_j e_k   (j < k: 6 of them),     e_1 f_1 - e_2 f_2,   (e_1 f_1 + e_2 f_2 - 2 e_3 f_3) / sqrt 3.

Part 1 checks that they act on the vectors (x -> (B x - x B) / 2, read on z_k = x_k + i y_k with i the turn by J) as the
eight Gell-Mann elements. A group element on an edge is the rotor exp(-B / 2), which acts on shapes by R x R~.

The count. A rotor has whole-number parts over a common size n when it is M / sqrt(n) with
    U(1):   M = a + b i,                  a^2 + b^2 = n
    SU(2):  M = a + b i + c j + d k,      a^2 + b^2 + c^2 + d^2 = n          (the 3-4-5 triangle: M = 1 + 2 i, n = 5)
    SU(3):  M a 3 x 3 array over Z[i],    M M^+ = n                          (three rows of length^2 n, at right angles)
It acts on shapes by M x M^-1, a rotation whose entries are fractions over n. Part 2 counts them for each n.
Part 3 is the face: steps of size p along one direction and q along the other. A face without flux is one rotor of
size p q split in the two orders, and it is counted.

Run:  python3 rotor_count.py        (about 2 minutes, about 3 GB of memory)
"""
import functools
import json
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------------------------- part 1: the model

def gell_mann():
    l = np.zeros((8, 3, 3), dtype=complex)
    l[0][0, 1] = l[0][1, 0] = 1
    l[1][0, 1], l[1][1, 0] = -1j, 1j
    l[2][0, 0], l[2][1, 1] = 1, -1
    l[3][0, 2] = l[3][2, 0] = 1
    l[4][0, 2], l[4][2, 0] = -1j, 1j
    l[5][1, 2] = l[5][2, 1] = 1
    l[6][1, 2], l[6][2, 1] = -1j, 1j
    l[7] = np.diag([1, 1, -2]) / math.sqrt(3)
    return l


def model():
    """the 6 unit vectors as arrays (for the arithmetic only), the bivectors, and their action on the vectors"""
    s = [np.array([[0, 1], [1, 0]], dtype=complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.0 + 0j, -1.0])]
    one = np.eye(2, dtype=complex)
    kron = lambda *a: functools.reduce(np.kron, a)
    g = [kron(s[0], one, one), kron(s[1], one, one), kron(s[2], s[0], one), kron(s[2], s[1], one), kron(s[2], s[2], s[0]), kron(s[2], s[2], s[1])]
    e, f = g[0::2], g[1::2]
    anti = max(np.abs(g[a] @ g[b] + g[b] @ g[a] - 2 * (a == b) * np.eye(8)).max() for a in range(6) for b in range(6))
    J = sum(e[k] @ f[k] for k in range(3))
    biv = [g[a] @ g[b] for a in range(6) for b in range(a + 1, 6)]
    comm = np.array([(B @ J - J @ B).ravel() for B in biv])
    commuting = len(biv) - np.linalg.matrix_rank(comm, tol=1e-9)
    B8 = []
    for j, k in ((0, 1), (0, 2), (1, 2)):
        B8 += [e[j] @ f[k] - f[j] @ e[k], e[j] @ e[k] + f[j] @ f[k]]
    B8 = [B8[0], B8[1], e[0] @ f[0] - e[1] @ f[1], B8[2], B8[3], B8[4], B8[5], (e[0] @ f[0] + e[1] @ f[1] - 2 * e[2] @ f[2]) / math.sqrt(3)]
    with_J = max(np.abs(B @ J - J @ B).max() for B in B8)

    def action(B):
        """x -> (B x - x B) / 2 on the six vectors, read as a 3 x 3 complex array on z_k = x_k + i y_k"""
        A = np.zeros((6, 6))
        for b in range(6):
            y = (B @ g[b] - g[b] @ B) / 2
            for a in range(6):
                A[a, b] = np.trace(g[a] @ y).real / 8
        P, Q = A[0::2, 0::2], A[1::2, 0::2]
        assert np.abs(A[1::2, 1::2] - P).max() < 1e-12 and np.abs(A[0::2, 1::2] + Q).max() < 1e-12       # commutes with the turn by J
        return P + 1j * Q

    lam = gell_mann()
    acts = [action(B) for B in B8]
    match = max(min(np.abs(acts[a] - sgn * 1j * m).max() for sgn in (1, -1) for m in (lam[a], lam[a].conj())) for a in range(8))
    # the products: the commutator of two of the eight is again one of the eight, with the constants of SU(3)
    close = 0.0
    for a in range(8):
        for b in range(8):
            C = (B8[a] @ B8[b] - B8[b] @ B8[a]) / 2
            close = max(close, np.abs(action(C) - (acts[a] @ acts[b] - acts[b] @ acts[a])).max())
    # one rotor: R x R~ is a unitary array of unit determinant on the z
    rng = np.random.default_rng(1)
    c = rng.normal(size=8)
    Bsum = sum(ci * Bi for ci, Bi in zip(c, B8))
    w, V = np.linalg.eig(Bsum)
    R = V @ np.diag(np.exp(-w / 2)) @ np.linalg.inv(V)
    Rr = V @ np.diag(np.exp(w / 2)) @ np.linalg.inv(V)
    A = np.zeros((6, 6))
    for b in range(6):
        y = R @ g[b] @ Rr
        for a in range(6):
            A[a, b] = np.trace(g[a] @ y).real / 8
    U = A[0::2, 0::2] + 1j * A[1::2, 0::2]
    rotor = max(np.abs(U @ U.conj().T - np.eye(3)).max(), abs(np.linalg.det(U) - 1))
    return dict(vectors_anticommute=float(anti), bivectors=len(biv), commuting_with_J=int(commuting), eight_commute_with_J=float(with_J),
                against_gell_mann=float(match), products=float(close), rotor_is_unitary=float(rotor))


# ---------------------------------------------------------------------------------------------- part 2: the count

def vectors(n, dim):
    out = []

    def rec(left, k, cur):
        if k == dim - 1:
            s = math.isqrt(left)
            if s * s == left:
                out.append(cur + [s])
                if s:
                    out.append(cur + [-s])
            return
        m = math.isqrt(left)
        for a in range(-m, m + 1):
            rec(left - a * a, k + 1, cur + [a])

    rec(n, 0, [])
    return np.array(out, dtype=np.int64).reshape(-1, dim)


def su3_vectors(n):
    v = vectors(n, 6)
    return v[:, 0::2] + 1j * v[:, 1::2]


def su3_count(n):
    z = su3_vectors(n)
    if len(z) == 0:
        return 0
    B = (np.abs(z @ z.conj().T) < 1e-9).astype(np.float32)
    return int(round(float(np.einsum("ij,ij->", B, (B @ B).astype(np.float64)))))


def su3_arrays(n):
    """every 3 x 3 array over Z[i] with M M^+ = n"""
    z = su3_vectors(n)
    B = np.abs(z @ z.conj().T) < 1e-9
    out = []
    for a in range(len(z)):
        nb = np.nonzero(B[a])[0]
        i, j = np.nonzero(B[np.ix_(nb, nb)])
        if len(i):
            out.append(np.stack([np.broadcast_to(z[a], (len(i), 3)), z[nb[i]], z[nb[j]]], axis=1))
    return np.concatenate(out)


def sigma(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


def su3_prediction(n):
    """fitted on n = 1..13 and from the lattices between Z[i]^3 and p^k Z[i]^3; None where no rule is stated"""
    out = 1
    m = n
    for p in range(2, n + 1):
        k = 0
        while m % p == 0:
            m //= p
            k += 1
        if not k:
            continue
        if p == 2:
            out *= 2 ** (2 * k + 1) - 1
        elif p % 4 == 1:
            if k == 1:
                out *= 2 * (p * p + p + 2)
            elif k == 2:
                out *= 4 + 4 * (p * p + p + 1) + 2 * p * p * (p * p + p + 1) + p * (p + 1) * (p * p + p + 1) - 1
            else:
                return None
        else:
            if k % 2:
                return 0
            if k == 2:
                out *= p ** 4 + p + 1
            else:
                return None
    return out


def counts():
    rows = []
    print("  n | U(1): a^2 + b^2 = n | SU(2): norm n, / 8 | SU(3): M M^+ = n, / 384 | rule for SU(3)")
    for n in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 13, 16, 17, 18, 20, 25, 26):
        u1 = len(vectors(n, 2))
        su2 = len(vectors(n, 4))
        c3 = su3_count(n)
        assert c3 % 384 == 0
        pred = su3_prediction(n)
        odd = n
        while odd % 2 == 0:
            odd //= 2
        rows.append(dict(n=n, u1=u1, su2=su2, su2_rule=(8 if n % 2 else 24) * sigma(odd), su3=c3, su3_over_units=c3 // 384, su3_rule=pred,
                         fitted=n <= 13))
        print(f"  {n:>2} | {u1:>3} | {su2 // 8:>4} (rule {rows[-1]['su2_rule'] // 8}) | {c3 // 384:>5} | {pred}" + ("" if n <= 13 else "   predicted"), flush=True)
    return rows


# ---------------------------------------------------------------------------------------------- part 3: the face

def qmul(a, b):
    a0, a1, a2, a3 = a.T
    b0, b1, b2, b3 = b.T
    return np.stack([a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3, a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
                     a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1, a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0], axis=1)


def face_su2(p, q):
    A, B = vectors(p, 4), vectors(q, 4)
    ia, ib = np.meshgrid(np.arange(len(A)), np.arange(len(B)), indexing="ij")
    code = lambda M: ((M + 20) * (41 ** np.arange(4))).sum(axis=1)
    ab, n_ab = np.unique(code(qmul(A[ia.ravel()], B[ib.ravel()])), return_counts=True)
    ba, n_ba = np.unique(code(qmul(B[ib.ravel()], A[ia.ravel()])), return_counts=True)
    allpq = np.unique(code(vectors(p * q, 4)))
    return dict(p=p, q=q, corners=len(A) * len(B), rotors_of_size_pq=len(allpq), products=len(ab), same_set=bool(np.array_equal(ab, allpq) and np.array_equal(ba, allpq)),
                ways_each=sorted(set(n_ab.tolist()) | set(n_ba.tolist())), flat_faces=int((n_ab * n_ba).sum()), all_faces=(len(A) * len(B)) ** 2)


def code3(M, bound):
    w = (2 * bound + 1) ** np.arange(18, dtype=np.int64)
    flat = np.concatenate([M.real.reshape(len(M), 9), M.imag.reshape(len(M), 9)], axis=1)
    return (np.rint(flat).astype(np.int64) + bound) @ w


def face_su3(p, q):
    A, B = su3_arrays(p), su3_arrays(q)
    bound = math.isqrt(p * q)
    allpq = np.unique(code3(su3_arrays(p * q), bound))
    res = {}
    for name, left in (("ab", True), ("ba", False)):
        codes = np.empty(len(A) * len(B), dtype=np.int64)
        for k in range(0, len(A), 32):
            blk = A[k:k + 32]
            P = (blk[:, None] @ B[None]) if left else (B[None] @ blk[:, None])
            codes[k * len(B):(k + len(blk)) * len(B)] = code3(P.reshape(-1, 3, 3), bound)
        res[name] = np.unique(codes, return_counts=True)
        del codes
    (ab, n_ab), (ba, n_ba) = res["ab"], res["ba"]
    return dict(p=p, q=q, corners=len(A) * len(B), rotors_of_size_pq=len(allpq), products=len(ab), same_set=bool(np.array_equal(ab, allpq) and np.array_equal(ba, allpq)),
                ways_each=sorted(set(n_ab.tolist()) | set(n_ba.tolist())), flat_faces=int((n_ab.astype(object) * n_ba.astype(object)).sum()),
                all_faces=(len(A) * len(B)) ** 2)


def main():
    out = {}
    m = model()
    out["model"] = m
    print("Part 1. The Gell-Mann elements as bivectors of three planes.")
    print(f"  bivectors {m['bivectors']}, commuting with J {m['commuting_with_J']} (J and 8 more);  the eight against the Gell-Mann elements: {m['against_gell_mann']:.1e};"
          f"  their products: {m['products']:.1e};  a rotor acts as a unitary array of determinant 1: {m['rotor_is_unitary']:.1e}")
    print("Part 2. Rotors with whole-number parts, by their size n.")
    out["counts"] = counts()
    ok = [r for r in out["counts"] if not r["fitted"] and r["su3_rule"] is not None]
    print(f"  SU(2) rule 8 sigma (24 sigma of the odd part): {sum(r['su2'] == r['su2_rule'] for r in out['counts'])} of {len(out['counts'])};"
          f"  SU(3) predictions: {sum(r['su3_over_units'] == r['su3_rule'] for r in ok)} of {len(ok)}")
    print("Part 3. A face with steps of size p and q: the faces without flux.")
    out["faces"] = []
    for grp, fn, pq in (("SU(2)", face_su2, (3, 5)), ("SU(2)", face_su2, (3, 7)), ("SU(2)", face_su2, (5, 7)), ("SU(2)", face_su2, (3, 3)), ("SU(3)", face_su3, (2, 5))):
        r = fn(*pq)
        r["group"] = grp
        out["faces"].append(r)
        print(f"  {grp}, sizes {pq}: corners {r['corners']}, rotors of size pq {r['rotors_of_size_pq']}, every one is a product in both orders: {r['same_set']},"
              f" in {r['ways_each']} ways;  faces without flux {r['flat_faces']} of {r['all_faces']}", flush=True)
    json.dump(out, open(os.path.join(HERE, "rotor_count.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
