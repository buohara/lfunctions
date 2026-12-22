"""The three kinds of loop of SU(3) under one wave, the pure wave, and the L-functions built from the leftovers of
SU(3) at the primes.

Frame (user, 22 December 2026): mass is a wave that the residue of a loop does not let through; expectation values
return to the real world through the residues at the primes. `wave_leftover.py` found that the wave over SU(3) is
p^3 times the sum over the stretches plus one pure wave. Here each kind of loop is summed on its own, and the
leftovers are summed over the waves.

The three sums, with w(x) = e((beta (x + y + z) + gamma (1/x + 1/y + 1/z))/p) on the eigenvalues x, y, z of product 1:
    A: all three eigenvalues numbers modulo p                     (the stretches; (p - 1)^2 terms)
    B: one a number modulo p, two in the field of p^2 numbers      (one stretch and one turn; p^2 - 1 terms)
    C: all three in the field of p^3 numbers, turned by Frobenius  (the turn of three; p^2 + p + 1 terms)
and the pure wave phi = e(-(beta^3 + gamma^3)/(beta gamma)/p).

What is checked.
 1. For beta and gamma not 0, p = 5 .. 43:   C = A - 3 p phi   and   B = - A + 2 p phi.
    With one of them 0:  C = A and B = - A.   For SU(2), with two kinds: turn = - stretch.
    By hand at p = 2, beta = gamma = 1: A = 1, B = 3, C = -5, phi = 1.
 2. The pure wave over all waves: the number of (beta, gamma) with beta^2/gamma + gamma^2/beta = v is p - 1 - n3 for
    v not 0 and (p - 1) n3 for v = 0, with n3 the number of cube roots of 1 modulo p. Primes 5 .. 100.
 3. The levels of the action. n_E = the number of stretches (x, y) with x + y + z + 1/x + 1/y + 1/z = E, which is
    (1 + x)(1 + y)(1 + z) = E + 2. At E = -2 (an eigenvalue -1) n = 3p - 6. The power sums over E, primes 5 .. 317
    (s = 1 for p = 1 modulo 3, else 0):
       sum n_E^2 = p^3 + 2p^2 - (8 + 4s) p - 11 - a
       sum n_E^3 = p^4 + 21p^3 - (126 + 18s) p^2 + (151 + 68s) p + 91 + (15 - 3p) a + s c
       sum n_E^4 = p^5 + 81p^4 - (658 + 56s) p^3 + (1774 + 392s) p^2 - (1457 + 768s) p - 671
                   + (-150 + 57p - 6p^2) a - b - 2 d + s (4p - 20) c
    a, b, d = the coefficients of q^p in the forms 6.4.a.a, 6.6.a.a, 3.6.a.a; c = that of 6.5.b.a plus its conjugate.
    p times these sums are the sums over the waves beta of |A|^2, of A A A over three waves adding to 0, and so on.

Run:  python3 three_kinds.py      (about a minute; needs cypari for the forms 6.5.b.a and 6.6.a.a)
"""
import json
import os

import numpy as np
import sympy as sp

from class_plane_sums import eta_form, tables

HERE = os.path.dirname(os.path.abspath(__file__))


def three_sums(p):
    """A, B, C at every (beta, gamma), from the classes: the number of ways each class is met by each kind"""
    _, r, sg = tables(p)                      # r: distinct roots; sg: sign, 0 where two roots meet
    cA = np.where(sg != 0, np.where(r == 3, 6, 0), np.where(r == 2, 3, 1))
    cB = np.where(sg != 0, np.where(r == 1, 2, 0), 1)
    cC = np.where(sg != 0, np.where(r == 0, 3, 0), np.where(r == 2, 0, 1))
    return [np.fft.fft2(c.astype(float)).conj() for c in (cA, cB, cC)], (int(cA.sum()), int(cB.sum()), int(cC.sum()))


def main():
    out = {}
    ok1 = n1 = ok0 = n0 = sizes = 0
    primes = [int(p) for p in sp.primerange(5, 44)]
    for p in primes:
        (A, B, C), tot = three_sums(p)
        sizes += tot == ((p - 1) ** 2, p * p - 1, p * p + p + 1)
        for be in range(p):
            for ga in range(p):
                if be == 0 and ga == 0:
                    continue
                a, b, c = A[be, ga], B[be, ga], C[be, ga]
                if be and ga:
                    phi = np.exp(-2j * np.pi * (((be ** 3 + ga ** 3) * pow(be * ga, -1, p)) % p) / p)
                    n1 += 1
                    ok1 += abs(c - (a - 3 * p * phi)) < 1e-6 and abs(b - (-a + 2 * p * phi)) < 1e-6
                else:
                    n0 += 1
                    ok0 += abs(c - a) < 1e-6 and abs(b + a) < 1e-6
    print(f"1. The three kinds under one wave, p = 5 .. 43 (numbers of terms right at {sizes} of {len(primes)} primes)")
    print(f"   beta, gamma not 0:  C = A - 3p phi and B = -A + 2p phi: {int(ok1)} of {n1} waves")
    print(f"   one of them 0:      C = A and B = -A: {int(ok0)} of {n0} waves")
    out["three kinds"] = {"both": [int(ok1), n1], "one zero": [int(ok0), n0]}

    ok2 = n2 = 0
    for p in primes:                                                     # SU(2): turn = - stretch
        s = np.arange(p)
        sq = np.zeros(p, dtype=int)
        sq[(np.arange(1, p) ** 2) % p] = 1
        d = (s * s - 4) % p
        cS = np.where(d == 0, 1, np.where(sq[d] == 1, 2, 0)).astype(float)
        cT = np.where(d == 0, 1, np.where(sq[d] == 1, 0, 2)).astype(float)
        S, T = np.fft.fft(cS), np.fft.fft(cT)
        n2 += p - 1
        ok2 += int((abs(S[1:] + T[1:]) < 1e-8).sum())
    print(f"   SU(2): turn = - stretch: {ok2} of {n2} waves")
    out["su2"] = [ok2, n2]

    ok3 = n3t = 0
    for p in sp.primerange(5, 100):
        p = int(p)
        be = np.arange(1, p)
        inv = np.array([0] + [pow(int(v), -1, p) for v in range(1, p)])
        Bm, Gm = np.meshgrid(be, be, indexing="ij")
        v = (Bm * Bm * inv[Gm] + Gm * Gm * inv[Bm]) % p
        cnt = np.bincount(v.ravel(), minlength=p)
        cube = sum(1 for x in range(1, p) if pow(x, 3, p) == 1)
        n3t += 1
        ok3 += cnt[0] == (p - 1) * cube and all(cnt[1:] == p - 1 - cube)
    print(f"\n2. The pure wave over all waves holds only the number of cube roots of 1: {int(ok3)} of {n3t} primes")
    out["pure wave"] = [int(ok3), n3t]

    import cypari
    pari = cypari.pari
    bound = 320
    a4 = eta_form({1: 2, 2: 2, 3: 2, 6: 2}, bound)
    d6 = eta_form({1: 6, 3: 6}, bound)
    b6 = [int(x) for x in pari.mfcoefs(pari.mfeigenbasis(pari("mfinit([6,6],0)"))[0], bound)]
    c5 = [int(pari.trace(x)) for x in pari.mfcoefs(pari.mfeigenbasis(pari("mfinit([6,5,-3],0)"))[0], bound)]
    ok = {2: 0, 3: 0, 4: 0, "edge": 0}
    ps = [int(p) for p in sp.primerange(5, bound)]
    hand = None
    for p in ps:
        x = np.arange(1, p)
        inv = np.array([0] + [pow(int(v), -1, p) for v in x])
        X, Y = np.meshgrid(x, x, indexing="ij")
        Z = inv[(X * Y) % p]
        n = np.bincount(((X + Y + Z + inv[X] + inv[Y] + inv[Z]) % p).ravel(), minlength=p).astype(object)
        s = 1 if p % 3 == 1 else 0
        a, b, d, c = a4[p], b6[p], d6[p], c5[p]
        Q = {k: int((n ** k).sum()) for k in (2, 3, 4)}
        ok["edge"] += int(n[(-2) % p]) == 3 * p - 6
        ok[2] += Q[2] == p ** 3 + 2 * p * p - (8 + 4 * s) * p - 11 - a
        ok[3] += Q[3] == (p ** 4 + 21 * p ** 3 - (126 + 18 * s) * p * p + (151 + 68 * s) * p + 91
                          + (15 - 3 * p) * a + s * c)
        ok[4] += Q[4] == (p ** 5 + 81 * p ** 4 - (658 + 56 * s) * p ** 3 + (1774 + 392 * s) * p * p
                          - (1457 + 768 * s) * p - 671 + (-150 + 57 * p - 6 * p * p) * a - b - 2 * d
                          + s * (4 * p - 20) * c)
        if p == 5:
            hand = ([int(v) for v in n], Q[2], int(a))
    print(f"\n3. The levels of the action of SU(3), primes 5 .. {ps[-1]}")
    print(f"   n at E = -2 is 3p - 6: {ok['edge']} of {len(ps)}")
    print(f"   squares, with 6.4.a.a: {ok[2]} of {len(ps)};  cubes, with 6.4.a.a and 6.5.b.a: {ok[3]} of {len(ps)};"
          f"  fourth powers, with 6.4.a.a, 6.5.b.a, 6.6.a.a, 3.6.a.a: {ok[4]} of {len(ps)}")
    print(f"   by hand at p = 5: levels n_E = {hand[0]} at E = 0 .. 4, squares add to {hand[1]}"
          f" = 125 + 50 - 40 - 11 - {hand[2]}")
    out["levels"] = {str(k): [int(v), len(ps)] for k, v in ok.items()}
    out["hand"] = hand
    json.dump(json.loads(json.dumps(out, default=int)), open(os.path.join(HERE, "three_kinds.json"), "w"))


if __name__ == "__main__":
    main()
