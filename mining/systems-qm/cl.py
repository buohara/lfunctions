"""A small geometric algebra of n orthogonal unit vectors, each with square +1, for the checks of this folder.

A multivector is a dict {basis k-vector: coefficient}. A basis k-vector is a tuple of indices in increasing
order: () is the scalar 1, (0, 1) is the bivector e0 e1. Coefficients are Fractions, whole numbers or sympy
expressions. Only the geometric product, the reverse, grades and the commutator product are needed.

Run time: imported only.
"""
from fractions import Fraction


def _mul_basis(a, b):
    """The product of two basis k-vectors: (sign, basis k-vector)."""
    lst = list(a) + list(b)
    sign = 1
    # bubble sort, one sign change per swap of two different vectors; equal neighbours square to +1
    changed = True
    while changed:
        changed = False
        for i in range(len(lst) - 1):
            if lst[i] > lst[i + 1]:
                lst[i], lst[i + 1] = lst[i + 1], lst[i]
                sign = -sign
                changed = True
    out = []
    for x in lst:
        if out and out[-1] == x:
            out.pop()
        else:
            out.append(x)
    return sign, tuple(out)


def clean(a):
    return {k: v for k, v in a.items() if v != 0}


def gp(a, b):
    """The geometric product."""
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            s, k = _mul_basis(ka, kb)
            out[k] = out.get(k, 0) + s * va * vb
    return clean(out)


def add(a, b, cb=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + cb * v
    return clean(out)


def scale(a, c):
    return clean({k: c * v for k, v in a.items()})


def rev(a):
    """The reverse: a basis k-vector changes sign by (-1)^(k(k-1)/2)."""
    return {k: (-v if (len(k) * (len(k) - 1) // 2) % 2 else v) for k, v in a.items()}


def grade(a, g):
    return {k: v for k, v in a.items() if len(k) == g}


def scalar(a):
    return a.get((), 0)


def comm(a, b):
    """The commutator product (ab - ba)/2."""
    return scale(add(gp(a, b), gp(b, a), -1), Fraction(1, 2))


def vec(i):
    return {(i,): 1}


def biv(i, j):
    return gp(vec(i), vec(j))


def equal(a, b):
    return clean(add(a, b, -1)) == {}
