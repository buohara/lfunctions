"""Shared tools of the folder systems-materials: characters of a group of translations with values in the field
of p elements, the counts that Frobenius leaves in place, the algebra of translations in a constant field,
and the lookup of an L-function from its factors.  Imported by the other scripts; nothing runs here.  (0 s)

Language.  A crystal is a set of atoms carried into itself by a group of translations.  A translation by the
vector u acts on a field as T_u = exp(u . nabla), with nabla the geometric derivative.  The operator of the action
is Delta = sum of T_u over the shortest translations u.  A character chi of the group gives each translation a
number chi(u), and Delta is the number sum of chi(u) on it.  Frobenius sends chi to chi^p, which is chi composed
with the translation by p times the vector: (chi^p)(u) = chi(p u).
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

PRIMES = [p for p in range(2, 100) if all(p % d for d in range(2, int(p ** 0.5) + 1))]

# The shortest translations of each group, written on a basis of the group (exponent vectors of the characters).
UNITS = {
    # square crystal: the translations are the whole numbers of Q(i); the shortest are its units 1, i, -1, -i
    "Z[i]": [(1, 0), (0, 1), (-1, 0), (0, -1)],
    # hexagonal crystals: the whole numbers of Q(w); the units 1, w, w^2 = -1 - w and their negatives
    "Z[w]": [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)],
    # simple cubic: the six vectors +-e_i
    "sc": [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0), (0, -1, 0), (0, 0, -1)],
    # body-centred cubic: basis b1 = (-1,1,1)/2, b2 = (1,-1,1)/2, b3 = (1,1,-1)/2; the eight half diagonals
    "bcc": [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1), (-1, 0, 0), (0, -1, 0), (0, 0, -1), (-1, -1, -1)],
    # face-centred cubic: basis a1 = (0,1,1), a2 = (1,0,1), a3 = (1,1,0) in half edges; the twelve face diagonals
    "fcc": [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0), (0, 1, -1), (1, 0, -1),
            (-1, 0, 0), (0, -1, 0), (0, 0, -1), (-1, 1, 0), (0, -1, 1), (-1, 0, 1)],
}


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def delta_table(units, p):
    """Delta(chi) modulo p for every character chi with values in the field of p elements (array of shape (p-1,)*n)"""
    n = len(units[0])
    inv = np.array([0] + [pow(x, p - 2, p) for x in range(1, p)], dtype=np.int64)
    xs = np.arange(1, p, dtype=np.int64)
    grids = np.meshgrid(*([xs] * n), indexing="ij")
    total = np.zeros(grids[0].shape, dtype=np.int64)
    for u in units:
        term = np.ones_like(total)
        for g, e in zip(grids, u):
            if e > 0:
                for _ in range(e):
                    term = term * g % p
            elif e < 0:
                gi = inv[g]
                for _ in range(-e):
                    term = term * gi % p
        total = (total + term) % p
    return total


def counts(units, p):
    """N[t] = number of characters with values in the field of p elements on which Delta = t, for every t mod p"""
    return np.bincount(delta_table(units, p).ravel(), minlength=p)


def count(units, t_num, t_den, p):
    """the count at the rational value t = t_num / t_den (p must not divide t_den)"""
    t = t_num * pow(t_den, p - 2, p) % p
    return int(counts(units, p)[t])


def square_sum(t, p):
    """S = sum over u of the sign of (u^2 - 4)((t - u)^2 - 4) modulo p.  The two roots X, 1/X of X^2 - u X + 1 are
    left in place by Frobenius when u^2 - 4 is a square and exchanged when it is not, so the count on the square
    crystal is p - 2 + S."""
    return sum(legendre((u * u - 4) * ((t - u) ** 2 - 4), p) for u in range(p))


def lookup(degree, weight, factors, limit=5):
    """labels of the L-functions of the LMFDB with these factors (arithmetic normalisation)"""
    from route import identify
    return identify.lfunctions(degree, weight, factors, limit=limit)


def label_of(rows):
    """short label (curve class or modular form) from the rows that lookup returns"""
    if rows is None:
        return "not looked up"
    if not rows:
        return "not in the LMFDB"
    out = []
    for r in rows:
        inst = r["instances"]
        ec = [i for i in inst if i.startswith("EllipticCurve/Q/")]
        mf = [i for i in inst if i.startswith("ModularForm/GL2/Q/holomorphic/")]
        if ec:
            out.append(".".join(ec[0].split("/")[2:4]))
        elif mf:
            out.append(".".join(mf[0].split("/")[4:8]))
        else:
            out.append(r["label"])
    return ", ".join(sorted(set(out)))


# ------------------------------------------------------------------ translations in a constant field
class FieldAlgebra:
    """The algebra of the translations T1 = exp(u1 . D), T2 = exp(u2 . D) with D = nabla + A and a constant field
    F = D^2.  The field is the commutator of the components of D: [u1 . D, u2 . D] is a constant, so the two
    translations commute up to a fixed number, T1 T2 = z T2 T1.  Here z is a root of 1 of order q.  An element is a dict {(a, b): [c_0 .. c_(q-1)]} for sum of c_k z^k T1^a T2^b."""

    def __init__(self, q):
        self.q = q

    def mul(self, f, g):
        q, out = self.q, {}
        for (a, b), cf in f.items():
            for (c, d), cg in g.items():
                # T2^b T1^c = z^(-b c) T1^c T2^b
                shift = (-b * c) % q
                key = (a + c, b + d)
                acc = out.setdefault(key, [0] * q)
                for i, x in enumerate(cf):
                    if x:
                        for j, y in enumerate(cg):
                            if y:
                                acc[(i + j + shift) % q] += x * y
        return out

    def delta(self):
        one = [1] + [0] * (self.q - 1)
        return {(1, 0): list(one), (-1, 0): list(one), (0, 1): list(one), (0, -1): list(one)}

    def reduce(self, c):
        """the coefficient sum of c_k z^k as an element of Q(z), z a primitive root of order q (sympy)"""
        import sympy as sp
        zz = sp.Symbol("z")
        poly = sp.Poly(sum(ck * zz ** k for k, ck in enumerate(c)), zz)
        return sp.rem(poly, sp.Poly(sp.cyclotomic_poly(self.q, zz), zz)).as_expr()
