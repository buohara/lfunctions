"""The generator H of T = exp(-H) on all points of space (3 directions), from strong coupling, with the wave number k = 0.

In units of g^2/2:  SU(2):  H = sum over steps of j(j+1) - x sum over faces of the character of spin 1/2,  x = 4/g^4.
                    photon: H = sum over steps of n^2 - y sum over faces of (U + 1/U),                     y = 1/g^4.
By hand, to second order, the first level at k = 0 above the vacuum:
    SU(2), the even state of one face:   3 - (71/105) x^2       photon, the odd state of one face:   4 - (35/12) y^2
from   SU(2): own 7/15, each of the 12 neighbours -1/21, each of the 12 hops -1/21
       photon: own 2/3, turn-over -1/4, each of the 12 neighbours -1/6, each of the 4 hops in the plane -1/3.
The numbers for one face, a neighbour and a hop are checked here on two faces with a common step, solved exactly.

Run:  python3 many_points.py      (a few seconds)
"""
from functools import lru_cache

import numpy as np
from sympy import Rational
from sympy.physics.wigner import wigner_6j


@lru_cache(None)
def six(*a):
    return float(wigner_6j(*[Rational(q, 2) for q in a]))


def su2(x, top=4):                                           # labels are 2j: (face 1, face 2, common step)
    S = [(a, b, c) for a in range(top + 1) for b in range(top + 1) for c in range(abs(a - b), a + b + 1, 2)]
    ix = {s: i for i, s in enumerate(S)}
    C = lambda a: a * (a + 2) / 4
    H = np.diag([3 * C(a) + 3 * C(b) + C(c) for a, b, c in S])
    for (a, b, c), i in ix.items():
        for a2 in (a - 1, a + 1):
            for c2 in (c - 1, c + 1):
                for s, t in (((a, b, c), (a2, b, c2)), ((b, a, c), (b, a2, c2))):     # face 1 moves, face 2 moves
                    if t in ix:
                        H[ix[t], ix[s]] = -x * np.sqrt((a + 1) * (a2 + 1) * (c + 1) * (c2 + 1)) * six(a, c, b, c2, a2, 1) ** 2
    assert np.allclose(H, H.T)
    return np.linalg.eigvalsh(H)


def u1(y, top=5):
    S = [(a, b) for a in range(-top, top + 1) for b in range(-top, top + 1)]
    ix = {s: i for i, s in enumerate(S)}
    H = np.diag([3. * a * a + 3 * b * b + (a - b) ** 2 for a, b in S])
    for (a, b), i in ix.items():
        for t in ((a + 1, b), (a - 1, b), (a, b + 1), (a, b - 1)):
            if t in ix:
                H[ix[t], i] = -y
    return np.linalg.eigvalsh(H)


def main():
    h = 0.01
    e = su2(h)
    print("two faces, SU(2): second-order numbers", np.round((e[1:3] - e[0] - 3) / h ** 2, 5), "by hand", 7 / 15 - 2 / 21, 7 / 15)
    e = u1(h)
    own, nb = 2 / 3, -1 / 6
    hand = sorted([own + nb - 1 / 4 - 1 / 3, own + nb - 1 / 4 + 1 / 3, own + nb + 1 / 4 - 1 / 6, own + nb + 1 / 4 + 1 / 6])
    print("two faces, photon: second-order numbers", np.round((e[1:5] - e[0] - 4) / h ** 2, 5), "by hand", np.round(hand, 5))
    print("\nthe top (one step of time) = g^2/2 x level, and its slope in 1/g^2; the ladder of SU(2) needs -12 pi^2/11 =", round(-12 * np.pi ** 2 / 11, 3))
    f = lambda b: (3 - 71 / 105 * 16 * b ** 4) / (2 * b)
    p = lambda b: (4 - 35 / 12 * b ** 4) / (2 * b)
    print(" 1/g^2   SU(2) top  slope     photon top")
    for b in (0.2, 0.3, 0.4, 0.5, 0.6, 0.65, 0.7, 0.9, 1.05):
        s = (np.log(f(b + 1e-5)) - np.log(f(b - 1e-5))) / 2e-5 if f(b) > 0 else np.nan
        print(f"  {b:4.2f}  {f(b):8.3f} {s:8.2f}   {p(b):8.3f}")
    print("zero of the two terms: SU(2) 1/g^2 =", round((3 * 105 / 71 / 16) ** .25, 3), " photon 1/g^2 =", round((48 / 35) ** .25, 3))


if __name__ == '__main__':
    main()
