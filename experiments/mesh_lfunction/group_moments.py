"""The group of a family from the spread of its numbers: systems of one size and different force groups.

The question. A family with a parameter M has a group: at a prime p the numbers of the family at M are the
eigenvalues of a matrix of that group, and as M runs over Z/p these matrices spread evenly over the group
(Deligne's theorem on equidistribution). The moments of the trace x over M therefore identify the group:

    group acting on r numbers per prime                mean of x^2   mean of x^4   mean of x^6
    2-by-2 matrices of determinant 1                         1             2             5
    4-by-4 symplectic matrices                               1             3            14
    2g-by-2g symplectic matrices, g = 3 or more              1             3            15
    two independent pieces                                   2            ..            ..
    a product of two 2-by-2 groups acting on 4 numbers       1             4            25
    2-by-2 matrices acting on 4 numbers (the cube rule)      1             4            ..

The mean of x^2 counts the pieces. The test: does the group change with the force group of the system (SU(2),
SU(3), SU(4), SU(5), a photon value q of order N), or is it the same large group every time?

Where the numbers come from. For a cell of the generator the count at every M is exact (cell_generator.py), and
x(M) = (count(M) - mean over M) / p^(3/2); the mean removes the part that does not depend on M, and what is left
besides the trace is of size p^(-1/2). For the mesh with q on one plane x(M) = -T_p(M) / p^(3/2), with T_p the
exact sum of flux_pieces.py. The whole-number special values are left out.

Check. The plain mesh is counted both ways (the cell K^4, and N = 1 of flux_pieces.py) and the two sets of
moments must agree.

Run:  python3 group_moments.py        (about 15 minutes; the gluon surface S33 takes half of it)
"""
import json
import os

import numpy as np

import cell_generator as cg
import flux_pieces as fq

HERE = os.path.dirname(os.path.abspath(__file__))
PRIMES = [307, 401, 499, 601, 797, 997]
SMALL = [151, 199, 251, 307, 349]                           # for S33, whose count grows fastest
LARGE = [2003, 3001, 4001, 5003, 6007, 7001, 8009]          # for the mesh with q, where the count is one sum
FORCE = {"K^4": "SU(2), four faces", "K^2 F3": "SU(2) twice and SU(3)", "K F4": "SU(2) and SU(4)",
         "F3^2": "SU(3), two faces", "F5": "SU(5), one face", "R5": "SU(5), |tr|^2 (four-loop diagram)",
         "S33": "SU(3), closed surface of three faces", "K R4": "SU(2) and SU(4), |tr|^2",
         "K^2 f3": "SU(2) twice and SU(3), tr alone", "f3^2": "SU(3), two faces, tr alone",
         "F3 f3": "SU(3), two faces, mixed", "K f4": "SU(2) and SU(4), tr alone", "f5": "SU(5), tr alone",
         "K^3 Q": "SU(2) three times and a square", "K Q F3": "SU(2), SU(3) and a square",
         "K Q f3": "SU(2), SU(3) tr alone and a square", "Q F4": "SU(4) and a square",
         "Q R4": "SU(4) |tr|^2 and a square", "Q f4": "SU(4) tr alone and a square"}


def moments(xs):
    x = np.concatenate(xs)
    return dict(samples=int(len(x)), m2=float(np.mean(x ** 2)), m3=float(np.mean(x ** 3)),
                m4=float(np.mean(x ** 4)), m6=float(np.mean(x ** 6)),
                error_m4=float(np.std(x ** 4) / np.sqrt(len(x))))


def cell_spread(cell, primes):
    xs = []
    special = cg.special_values(cell)
    for p in primes:
        counts = cg.combine([cg.histogram(b, p) for b in cell], p).astype(np.float64)
        keep = np.ones(p, bool)
        for m in special:
            keep[m % p] = False
        xs.append(((counts - counts.mean()) / p ** 1.5)[keep])
    return xs


def flux_spread(N, primes):
    xs = []
    coef = np.array(fq.POLY[N], np.int64)
    for p in primes:
        q, exp, log, a, f = fq.tables(p, 1)
        T = np.array([fq.line_sum(a, exp, log, p, 1, q, M, coef) + 1 + q for M in range(p)], np.float64)
        keep = np.ones(p, bool)
        for m in range(-12, 13):
            keep[m % p] = False
        xs.append((-T / p ** 1.5)[keep])
    return xs


def main():
    result = {}
    cells = [c for c in cg.cells(4) if sum(cg.ELEMENTS[b][0] for b in c) == 4]
    print(f"{'system':10s} {'force group':40s} samples   x^2     x^3     x^4 (+-)       x^6")
    for cell in cells:
        name = cg.formula(cell)
        m = moments(cell_spread(cell, SMALL if name == "S33" else PRIMES))
        result[name] = dict(force=FORCE.get(name, ""), **m)
        print(f"{name:10s} {FORCE.get(name, ''):40s} {m['samples']:6d}  {m['m2']:6.3f}  {m['m3']:6.3f}  "
              f"{m['m4']:6.2f} ({m['error_m4']:.2f})  {m['m6']:7.1f}", flush=True)
    for N in (1, 2, 3, 4):
        name = f"q of order {N}"
        m = moments(flux_spread(N, LARGE))
        result[name] = dict(force="a photon value on one plane of the 4D mesh" if N > 1 else "the plain mesh", **m)
        print(f"{name:10s} {result[name]['force']:40s} {m['samples']:6d}  {m['m2']:6.3f}  {m['m3']:6.3f}  "
              f"{m['m4']:6.2f} ({m['error_m4']:.2f})  {m['m6']:7.1f}", flush=True)
    # the second piece of the plain mesh: x minus the trace y of the square-net curve at the same M
    for p in (2003, 4001):
        q, exp, log, a, f = fq.tables(p, 1)
        T = np.array([fq.line_sum(a, exp, log, p, 1, q, M, np.array(fq.POLY[1], np.int64)) + 1 + q
                      for M in range(p)], np.float64)
        keep = np.ones(p, bool)
        keep[[0, 4, p - 4, 8, p - 8]] = False
        x, y = (-T / p ** 1.5)[keep], (a / p ** 0.5)[keep]
        result[f"plain mesh minus the curve, p = {p}"] = dict(xy=float(np.mean(x * y)), m2=float(np.mean((x - y) ** 2)),
                                                              m4=float(np.mean((x - y) ** 4)))
        print(f"plain mesh, p = {p}: mean of x y = {np.mean(x * y):.3f}; x - y has moments "
              f"{np.mean((x - y) ** 2):.3f} and {np.mean((x - y) ** 4):.2f}")
    json.dump(result, open(os.path.join(HERE, "group_moments.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
