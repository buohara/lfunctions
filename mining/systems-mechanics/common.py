"""Shared helpers for the four rows of systems-mechanics. Imported by the row scripts; no run of its own.

MV is a small geometric algebra over sympy: a multivector is a sum of basis k-vectors, each named by the set of
basis vectors it holds, and the product is the geometric product for a given signature. It is used to check the
statements about D, about the unit bivector of the plane, and about the product of two edge normals.
"""
import sympy as sp


class MV:
    """multivector: {bitmask of basis vectors: coefficient}; sig[j] is the square of basis vector j"""

    def __init__(self, terms, sig):
        self.sig = tuple(sig)
        self.t = {k: sp.nsimplify(v) if isinstance(v, (int, float)) else v for k, v in terms.items() if v != 0}

    @staticmethod
    def vec(coeffs, sig):
        return MV({1 << j: c for j, c in enumerate(coeffs)}, sig)

    @staticmethod
    def scalar(c, sig):
        return MV({0: c}, sig)

    def _sign(self, a, b):
        s, x = 1, a >> 1
        while x:
            if bin(x & b).count("1") % 2:
                s = -s
            x >>= 1
        for j, q in enumerate(self.sig):
            if (a & b) >> j & 1:
                s *= q
        return s

    def __mul__(self, o):
        if not isinstance(o, MV):
            return MV({k: v * o for k, v in self.t.items()}, self.sig)
        out = {}
        for a, x in self.t.items():
            for b, y in o.t.items():
                out[a ^ b] = out.get(a ^ b, 0) + self._sign(a, b) * x * y
        return MV({k: sp.simplify(v) for k, v in out.items()}, self.sig)

    __rmul__ = lambda self, c: self * c

    def __add__(self, o):
        out = dict(self.t)
        for k, v in o.t.items():
            out[k] = out.get(k, 0) + v
        return MV({k: sp.simplify(v) for k, v in out.items()}, self.sig)

    def __sub__(self, o):
        return self + o * (-1)

    def grade(self, g):
        return MV({k: v for k, v in self.t.items() if bin(k).count("1") == g}, self.sig)

    def scalar_part(self):
        return sp.simplify(self.t.get(0, 0))

    def grades(self):
        return sorted({bin(k).count("1") for k, v in self.t.items() if sp.simplify(v) != 0})

    def coeff(self, mask):
        return sp.simplify(self.t.get(mask, 0))

    def is_zero(self):
        return all(sp.simplify(v) == 0 for v in self.t.values())


def nabla(f, coords, sig):
    """the geometric derivative of a scalar function f: the sum of e^j d/dx_j, with e^j = e_j / e_j^2"""
    return MV({1 << j: sp.diff(f, x) / sig[j] for j, x in enumerate(coords)}, sig)


def nabla_mv(F, coords, sig):
    """the geometric derivative of a multivector field"""
    out = MV({}, sig)
    for j, x in enumerate(coords):
        ej = MV({1 << j: sp.Integer(1) / sig[j]}, sig)
        out = out + ej * MV({k: sp.diff(v, x) for k, v in F.t.items()}, sig)
    return out


def chi_m4(n):
    return (0, 1, 0, -1)[n % 4]


def chi_m3(n):
    return (0, 1, -1)[n % 3]


def primes_below(n):
    return list(sp.primerange(2, n))
