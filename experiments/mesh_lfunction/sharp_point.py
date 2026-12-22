"""The loop round a sharp point of the classes of SU(3): the element it returns, and the count there modulo p.

Frame (user, 22 December 2026): a gauge loop is a residue, an element of a group; the reasoning is done on the variety
with Frobenius and characters. `loop_class_count.py` found the candidate for the special pole: the classes of SU(3) are
the equations x^3 - a x^2 + b x - 1 = 0 of the eigenvalues, the classes with two equal eigenvalues form a curve, and
the curve has a sharp point at each element of the centre, (a, b) = (3, 3), (3w, 3w^2), (3w^2, 3w).

What is computed.
 A. The loop, over the complex numbers. A small loop in the plane of classes is followed, and the three eigenvalues
    with it. Returned: the permutation of the eigenvalues, the braid they trace, and the element of SL(2, Z) by which
    the loop acts on the two cycles of the curve of the class, y^2 = x^3 - a x^2 + b x - 1 (braid generators
    s1 -> [[1,1],[0,1]], s2 -> [[1,0],[-1,1]], which obey s1 s2 s1 = s2 s1 s2).
      (1) round a sharp point, along a general line;
      (2) round a sharp point, along the line of symmetry a = b;
      (3) round an ordinary point of the curve of equal eigenvalues;
      (4) SU(2): round s = 2, where the two eigenvalues are equal.
 B. The count at the sharp point modulo p. The elements of SL(3, F_p) with all eigenvalues 1, sorted by the rank of
    U - 1: three layers, 1, (p^3 - 1)(p + 1) and p (p^2 - 1)(p^3 - 1), with sum p^6. For SU(2): 1 and p^2 - 1.
 C. The class of the residue. The permutation returned in A(1) is a turn of the three eigenvalues, an element with
    eigenvalues 1, w, w^2: the class (a, b) = (0, 0), with equation x^3 = 1 and trace zero. Its count over the primes,
    and the prime at which it coincides with the sharp point.

Run:  python3 sharp_point.py        (a few seconds)
"""
import json
import os

import numpy as np
import sympy as sp

from loop_class_count import enumerate_sl, roots_and_sign

HERE = os.path.dirname(os.path.abspath(__file__))
S1 = np.array([[1, 1], [0, 1]], dtype=object)
S2 = np.array([[1, 0], [-1, 1]], dtype=object)


def inv2(M):
    return np.array([[M[1, 1], -M[0, 1]], [-M[1, 0], M[0, 0]]], dtype=object)


def follow(poly_at, steps=20000):
    """follow the roots of poly_at(phi) once round the loop; return the permutation, the braid word and its matrix.
    The strands are ordered by real part; a crossing of neighbours i, i+1 is the generator s_(i+1), with the sign of
    the imaginary part of (left - right) at the crossing."""
    phis = 0.37 + np.linspace(0, 2 * np.pi, steps + 1)          # a start where no two real parts are equal
    r = np.array(sorted(np.roots(poly_at(phis[0])), key=lambda z: z.real))
    start = r.copy()
    n = len(r)
    order = list(range(n))                                   # order[k] = strand at position k (by real part)
    word = []
    for phi in phis[1:]:
        new = np.roots(poly_at(phi))
        nxt = np.empty(n, dtype=complex)
        used = set()
        for k in range(n):                                   # continuity
            j = min((j for j in range(n) if j not in used), key=lambda j: abs(new[j] - r[k]))
            used.add(j)
            nxt[k] = new[j]
        r = nxt
        swapped = True
        while swapped:
            swapped = False
            for pos in range(n - 1):
                i, j = order[pos], order[pos + 1]
                if r[i].real > r[j].real:
                    word.append((pos + 1) * (1 if (r[i] - r[j]).imag > 0 else -1))
                    order[pos], order[pos + 1] = j, i
                    swapped = True
    perm = [int(np.argmin(abs(start - r[k]))) for k in range(n)]      # strand k ends where strand perm[k] began
    M = None
    if n == 3:
        M = np.array([[1, 0], [0, 1]], dtype=object)
        for g in word:
            G = S1 if abs(g) == 1 else S2
            M = M.dot(G if g > 0 else inv2(G))
    return perm, word, M


def order_of(M, top=24):
    P = np.array([[1, 0], [0, 1]], dtype=object)
    for k in range(1, top + 1):
        P = P.dot(M)
        if P[0, 0] == 1 and P[1, 1] == 1 and P[0, 1] == 0 and P[1, 0] == 0:
            return k
    return None


def part_A():
    print("A. The loop and what it returns")
    rho = 0.02
    al = np.exp(0.7j)
    a0, b0 = 2 * al + al ** -2, 2 / al + al ** 2             # eigenvalues al, al, al^-2: an ordinary point of the curve
    cases = [
        ("SU(3), round the sharp point (3, 3), general line", lambda f: [1, -(3 + rho * np.exp(1j * f)), 3 + 2 * rho * np.exp(1j * f), -1]),
        ("SU(3), round the sharp point, line of symmetry a = b", lambda f: [1, -(3 + rho * np.exp(1j * f)), 3 + rho * np.exp(1j * f), -1]),
        ("SU(3), round an ordinary point of equal eigenvalues", lambda f: [1, -(a0 + rho * np.exp(1j * f)), b0, -1]),
        ("SU(2), round s = 2", lambda f: [1, -(2 + rho * np.exp(1j * f)), 1]),
    ]
    out = []
    for name, poly in cases:
        perm, word, M = follow(poly)
        cyc = "turn of three" if sorted(perm) == [0, 1, 2] and all(perm[k] != k for k in range(3)) else \
              "swap of two" if sum(perm[k] != k for k in range(len(perm))) == 2 else "none"
        line = f"   {name}:\n      eigenvalues: {cyc};  braid {word}"
        row = {"case": name, "permutation": perm, "braid": word}
        if M is not None:
            o = order_of(M)
            line += f";  on the cycles of the curve: {[[int(M[0, 0]), int(M[0, 1])], [int(M[1, 0]), int(M[1, 1])]]}, trace {int(M[0, 0] + M[1, 1])}, " \
                    + (f"order {o}" if o else "of no finite order")
            row.update({"matrix": [[int(M[0, 0]), int(M[0, 1])], [int(M[1, 0]), int(M[1, 1])]], "order": o})
        print(line)
        out.append(row)
    return out


def layers(p):
    """elements of SL(3, F_p) with all eigenvalues 1, by the rank of U - 1"""
    total = p ** 9
    idx = np.arange(total, dtype=np.int64)
    e = [(idx // p ** k) % p for k in range(9)]
    a, b, c, d, f, g, h, i, j = e
    det = (a * (f * j - g * i) - b * (d * j - g * h) + c * (d * i - f * h)) % p
    tr = (a + f + j) % p
    e2 = (a * f - b * d + a * j - c * h + f * j - g * i) % p
    keep = (det == 1) & (tr == 3 % p) & (e2 == 3 % p)
    m = np.stack([x[keep] for x in e], axis=1).reshape(-1, 3, 3)
    m = (m - np.eye(3, dtype=np.int64)) % p
    zero = (m.reshape(-1, 9) == 0).all(axis=1)
    minors = []
    for r1, r2 in ((0, 1), (0, 2), (1, 2)):
        for c1, c2 in ((0, 1), (0, 2), (1, 2)):
            minors.append((m[:, r1, c1] * m[:, r2, c2] - m[:, r1, c2] * m[:, r2, c1]) % p)
    rank1 = (~zero) & (np.stack(minors, axis=1) == 0).all(axis=1)
    return int(zero.sum()), int(rank1.sum()), int(len(m) - zero.sum() - rank1.sum())


def part_B():
    print("\nB. The count at the sharp point: elements with all eigenvalues 1, by the rank of U - 1")
    ok = tried = 0
    rows = {}
    for p in (2, 3, 5, 7):
        got = layers(p)
        want = (1, (p ** 3 - 1) * (p + 1), p * (p * p - 1) * (p ** 3 - 1))
        tried += 1
        ok += got == want
        rows[p] = got
        print(f"   p = {p}: layers {got}, sum {sum(got)} = p^6 = {p ** 6};  formula {want}")
    print(f"   three layers 1, (p^3 - 1)(p + 1), p (p^2 - 1)(p^3 - 1): {ok} of {tried} primes")
    return {"layers": rows, "passed": ok, "tried": tried}


def part_C():
    print("\nC. The class of the residue: eigenvalues 1, w, w^2, the class (a, b) = (0, 0), x^3 = 1")
    ok = tried = 0
    for p in (2, 3, 5, 7):
        T = enumerate_sl(3, p)
        r, sg = roots_and_sign([-1 % p, 0, 0], p)
        want = p ** 6 + (p ** 5 + p ** 4) * (r - 1) + p ** 3 * sg
        rule = p ** 6 if p == 3 else p ** 6 + 2 * (p ** 5 + p ** 4) + p ** 3 if p % 3 == 1 else p ** 6 - p ** 3
        tried += 1
        ok += T.get(0, 0) == want == rule
        same = (3 % p, 3 % p) == (0, 0)
        print(f"   p = {p}: N(0, 0) = {T.get(0, 0)};  rule by p modulo 3: {rule}" + (";  the class (0, 0) is the sharp point (3, 3) here" if same else ""))
    print(f"   N(0, 0) = p^6 + 2 (p^5 + p^4) + p^3 for p = 1 modulo 3, p^6 - p^3 for p = 2 modulo 3, p^6 at p = 3: {ok} of {tried}")
    return {"passed": ok, "tried": tried}


def main():
    out = {"A": part_A(), "B": part_B(), "C": part_C()}
    json.dump(out, open(os.path.join(HERE, "sharp_point.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
