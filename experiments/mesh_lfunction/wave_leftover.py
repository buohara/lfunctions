"""A wave summed over the whole group modulo p: what is left, for SU(2) and SU(3), and the route from the leftovers
at the primes to a real number.

Frame (user, 22 December 2026): mass is a wave that the residue of a loop does not let through, and expectation
values come back to the real world through the residues at the primes. Only the equation of the eigenvalues, sums
over numbers modulo p, and characters are used.

The two kinds of loop. A loop returns a group element, and a wave through it is multiplied by an eigenvalue x, a
root of x^2 - s x + 1 for SU(2). Modulo p the equation has a root or it has none:
    stretch: x is a number modulo p, x = g^m for a generator g; s = g^m + g^-m, and m is a whole number modulo p - 1;
    turn:    no root modulo p; x lives in the field of p^2 numbers, x^(p+1) = 1, with a whole angle modulo p + 1.
Over the real numbers the same two kinds are x = e^m (the wave grows or dies) and x = e^(i theta) (it turns).
For SU(3) the cubic x^3 - a x^2 + b x - 1 has three kinds: three roots, one root, or none. With none, x lives in the
field of p^3 numbers and x^(p^2+p+1) = 1. A cubic with real coefficients always has a real root, so the third kind
has no counterpart over the real numbers.

The wave. W_G(beta) = sum over the group of e(beta tr U / p), and for SU(3) e((beta tr U + gamma tr U^-1)/p).
W_T is the same sum over the eigenvalues alone: x for SU(2), and (x, y, z) with x y z = 1 for SU(3).

What is checked.
 A. SU(2), every element of the group counted, p = 3 .. 31, every beta not 0:
      W_G = p * (sum of the wave over the stretch classes - sum over the turn classes) = p * W_T,
    so the mean of the wave over the group is the mean over the stretches divided by p + 1, the number of angles.
 B. SU(3), every element of the group counted, p = 2, 3, 5, 7 (and 11 with the argument 11), every (beta, gamma):
      one of beta, gamma zero:  W_G = p^3 W_T, and the mean is the mean over the eigenvalues divided by
                                (p + 1)(p^2 + p + 1);
      both nonzero:             W_G = p^3 W_T + p^4 (p - 1)(p + 2) e(- (beta^3 + gamma^3) / (beta gamma) / p).
    The second term is one pure wave. It is carried by the loops that have the eigenvalue x0 = - beta/gamma, on
    which beta tr U + gamma tr U^-1 is constant. By hand at p = 2, beta = gamma = 1:
    64 + 56 - 24 - 24 = 72 = 8 * 1 + 16 * 1 * 4.
 C. The kinds of loop: the number of classes and of group elements of each kind.
 D. The leftovers at the primes put together. K(t) = sum over x of e((x + t/x)/p) is the leftover of SU(2).
      sum over t of K(t)^2 = p^2 - p - 1
      sum over t of K(t)^4 = 2 p^3 - 3 p^2 - 3 p - 1
      sum over t of K(t)^6 = 5 p^4 - 10 p^3 - 9 p^2 - 5 p - 1 - p^2 a_p
    with a_p the coefficient of q^p in (eta(z) eta(2z) eta(3z) eta(6z))^2, the form 6.4.a.a. Its L-function f gives
    the constant of the 4D mesh, Z0 = 3 L(f, 2) / pi^2 = 0.1549333902 (docs/RESULTS.md).

Run:  python3 wave_leftover.py [largest prime for SU(3), default 7]      (a minute; 11 takes about 15 minutes)
"""
import json
import os
import sys

import numpy as np
import sympy as sp

from class_plane_sums import eta_form
from loop_class_count import enumerate_sl

HERE = os.path.dirname(os.path.abspath(__file__))


def e(x, p):
    return np.exp(2j * np.pi * (np.asarray(x) % p) / p)


def close(a, b, scale):
    return abs(a - b) < 1e-8 * scale


def su2(primes):
    ok_split = ok_torus = tried = 0
    kinds = {}
    for p in primes:
        tally = enumerate_sl(2, p)
        s = np.arange(p)
        N = np.array([tally.get(int(v), 0) for v in s])
        disc = (s * s - 4) % p
        squares = set((np.arange(1, p) ** 2 % p).tolist())
        stretch = np.array([int(d) in squares for d in disc])
        turn = np.array([int(d) != 0 and int(d) not in squares for d in disc])
        kinds[p] = {"stretch": [int(stretch.sum()), int(N[stretch].sum())], "turn": [int(turn.sum()), int(N[turn].sum())],
                    "centre": [2 if p > 2 else 1, int(N[~stretch & ~turn].sum())]}
        x = np.arange(1, p)
        inv = np.array([pow(int(v), -1, p) for v in x])
        for beta in range(1, p):
            w = e(beta * s, p)
            WG = (N * w).sum()
            WT = e(beta * (x + inv), p).sum()
            tried += 1
            ok_split += close(WG, p * (w[stretch].sum() - w[turn].sum()), p ** 3)
            ok_torus += close(WG, p * WT, p ** 3)
    return int(ok_split), int(ok_torus), tried, kinds


def su3(primes):
    ok0 = ok2 = n0 = n2 = 0
    kinds, hand = {}, None
    for p in primes:
        tally = enumerate_sl(3, p)
        N = np.zeros((p, p))
        for key, v in tally.items():
            N[key // p, key % p] = v
        WG = np.fft.fft2(N).conj()                       # sum of N(a, b) e((beta a + gamma b)/p), N real
        x = np.arange(1, p)
        inv = np.array([pow(int(v), -1, p) for v in range(1, p)])
        X, Y = np.meshgrid(x, x, indexing="ij")
        Z = np.array([[pow(int(u * v), -1, p) for v in x] for u in x])
        a = (X + Y + Z) % p
        b = (inv[X - 1] + inv[Y - 1] + inv[Z - 1]) % p
        T = np.zeros((p, p))
        np.add.at(T, (a, b), 1)
        WT = np.fft.fft2(T).conj()
        for beta in range(p):
            for gamma in range(p):
                if beta == 0 and gamma == 0:
                    continue
                if beta == 0 or gamma == 0:
                    n0 += 1
                    ok0 += close(WG[beta, gamma], p ** 3 * WT[beta, gamma], p ** 8)
                else:
                    n2 += 1
                    c = -(beta ** 3 + gamma ** 3) * pow(beta * gamma, -1, p)
                    want = p ** 3 * WT[beta, gamma] + p ** 4 * (p - 1) * (p + 2) * e(c, p)
                    ok2 += close(WG[beta, gamma], want, p ** 8)
        if p == 2:
            hand = [int(N[1, 1]), int(N[0, 0]), int(N[1, 0]), int(N[0, 1]), float(WG[1, 1].real), float(WT[1, 1].real)]
        k = {"three roots": [0, 0], "one root": [0, 0], "no root": [0, 0], "two meet": [0, 0]}
        for aa in range(p):
            for bb in range(p):
                roots = [v for v in range(p) if (v ** 3 - aa * v * v + bb * v - 1) % p == 0]
                D = (aa * aa * bb * bb - 4 * aa ** 3 - 4 * bb ** 3 + 18 * aa * bb - 27) % p
                if p == 2:                               # the discriminant is not a test at p = 2; use the derivative
                    D = 0 if any((3 * v * v - 2 * aa * v + bb) % p == 0 for v in roots) else 1
                name = "two meet" if D == 0 else {3: "three roots", 1: "one root", 0: "no root"}[len(roots)]
                k[name][0] += 1
                k[name][1] += int(N[aa, bb])
        kinds[p] = k
    return int(ok0), n0, int(ok2), n2, kinds, hand


def power_sums(bound):
    f = eta_form({1: 2, 2: 2, 3: 2, 6: 2}, bound)
    ok = {2: 0, 4: 0, 6: 0}
    primes = [int(p) for p in sp.primerange(5, bound)]
    for p in primes:
        x = np.arange(1, p)
        inv = np.array([pow(int(v), -1, p) for v in x])
        K = e(x[:, None] + x[None, :] * inv[:, None], p).sum(axis=0).real
        M = {k: int(round((K ** k).sum())) for k in ok}
        ok[2] += M[2] == p * p - p - 1
        ok[4] += M[4] == 2 * p ** 3 - 3 * p * p - 3 * p - 1
        ok[6] += M[6] == 5 * p ** 4 - 10 * p ** 3 - 9 * p * p - 5 * p - 1 - p * p * f[p]
    return {k: int(v) for k, v in ok.items()}, len(primes), [int(f[p]) for p in (2, 3, 5, 7, 11, 13)]


def main():
    top = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    out = {}

    p2 = [int(p) for p in sp.primerange(3, 32)]
    a, b, n, kinds2 = su2(p2)
    print(f"A. SU(2), every element counted, p = 3 .. 31, every wave")
    print(f"   W_G = p (stretch - turn): {a} of {n};   W_G = p W_T: {b} of {n}")
    print(f"   so  mean over the group = mean over the stretches / (p + 1)")
    out["A"] = {"split": [a, n], "torus": [b, n]}

    p3 = [p for p in (2, 3, 5, 7, 11) if p <= top]
    ok0, n0, ok2, n2, kinds3, hand = su3(p3)
    print(f"\nB. SU(3), every element counted, p = {p3}, every wave")
    print(f"   one of beta, gamma zero:  W_G = p^3 W_T: {ok0} of {n0}")
    print(f"   both nonzero:  W_G = p^3 W_T + p^4 (p - 1)(p + 2) e(-(beta^3 + gamma^3)/(beta gamma)/p): {ok2} of {n2}")
    print(f"   by hand at p = 2, beta = gamma = 1: {hand[0]} + {hand[1]} - {hand[2]} - {hand[3]} = {hand[4]:.0f}"
          f" = 8 * {hand[5]:.0f} + 16 * 1 * 4")
    out["B"] = {"one zero": [ok0, n0], "both": [ok2, n2], "hand": hand}

    print("\nC. The kinds of loop: classes, and elements of the group")
    for p in p2[:4]:
        k = kinds2[p]
        print(f"   SU(2), p = {p:2d}: stretch {k['stretch']}, turn {k['turn']}, centre {k['centre']}")
    for p in p3:
        k = kinds3[p]
        tot = sum(v[1] for v in k.values())
        print(f"   SU(3), p = {p:2d}: three roots {k['three roots']}, one root {k['one root']}, no root {k['no root']}, "
              f"two meet {k['two meet']};  share with no root {k['no root'][1] / tot:.4f}")
    out["C"] = {"su2": {str(p): v for p, v in kinds2.items()}, "su3": {str(p): v for p, v in kinds3.items()}}

    ok, n, ap = power_sums(400)
    print(f"\nD. The leftovers of SU(2) at the primes from 5 to 400, summed over the waves")
    print(f"   squares: {ok[2]} of {n};  fourth powers: {ok[4]} of {n};  sixth powers, with the form 6.4.a.a: {ok[6]} of {n}")
    print(f"   a_p at p = 2, 3, 5, 7, 11, 13: {ap}")
    out["D"] = {"passed": ok, "tried": n, "a_p": ap}
    json.dump(json.loads(json.dumps(out, default=int)), open(os.path.join(HERE, "wave_leftover.json"), "w"))


if __name__ == "__main__":
    main()
