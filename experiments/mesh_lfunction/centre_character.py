"""The sums of the SU(3) derivative with a power of t inside: which powers leave an exact number, and the totals over
the three classes of the centre.

Frame (user, 22 December 2026): only the equation of the derivative, sums over the nonzero numbers modulo p, the
terms those sums pick out, and characters. No picture in space.

The sums. The variety of the derivative of SU(n) is x_1 ... x_n = t, with the weight e((x_1 + ... + x_n)/p):

    K(t) = sum over nonzero x_1 .. x_(n-1) of e((x_1 + ... + x_n)/p),     x_n = t / (x_1 ... x_(n-1)).

Cauchy's formula picks a term by a power of z inside the integral. Here a power of t goes inside the sum over t:

    S_k = sum over nonzero t of [t^k] K(t),

where [t^k] is t^k with a root of 1 of order p - 1 in the place of a generator (at p = 7 and k = 2 the values 1, 2, 4
of t^2 are written 1, w, w^2).

What is checked, for SU(2) and SU(3), at every prime from 5 to 400.
 A. Which powers leave a number that does not depend on the choice of the p-th root of 1 in e(./p)? The choice is
    changed (e(x/p) to e(g x/p), g a generator of the nonzero numbers) and S_k is compared. Expected: the powers with n k divisible by p - 1, whose
    values lie in the centre of SU(n): k = 0 and, for p = 1 modulo n, the multiples of (p - 1)/n.
    Reason, by hand: changing the root is x_i -> c x_i, so t -> c^n t and S_k -> [c^(-nk)] S_k.
 B. What those powers leave. SU(2): S_0 = 1 and S_((p-1)/2) = chi(-1) p. SU(3): S_0 = -1 and
    S_((p-1)/3) = p (a + b w) with whole numbers a, b and a^2 - a b + b^2 = p.
 C. The totals over the classes of the centre. The power t^((p-1)/n) sorts the nonzero t into n classes. K(t) has
    no formula for one t; its total over one class is a whole number,
        SU(3):  ( -1 + p * tr_j ) / 3,   tr_j = the three traces of (a + b w) w^j, which add to 0,
        SU(2):  ( 1 + chi(-1) p ) / 2  and  ( 1 - chi(-1) p ) / 2.
    One of the three traces is - chi(-1) t0, with t0 = - sum over x of chi(x^3 - 1) as in class_plane_sums.py
    (t0 itself is among them at 20 of 37 primes, the first guess; the sign chi(-1) was read from the misses).
    By hand at p = 7: the six sums K(t)/7 are 0.143 + 0.378i, 0.643 - 0.567i, -0.857 + 1.134i and their conjugates;
    the classes are {1, 6}, {3, 4}, {2, 5}, with totals 2, -12, 9 = (-1 + 7 * (1, -5, 4)) / 3.

Run:  python3 centre_character.py [bound on p, default 400]      (a few seconds)
"""
import json
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))


def gear(p):
    g = int(sp.primitive_root(p))
    pw = np.empty(p - 1, dtype=np.int64)
    v = 1
    for j in range(p - 1):
        pw[j] = v
        v = v * g % p
    return pw


def K_table(p, pw, n, c=1):
    """K(t) at t = g^m, m = 0 .. p - 2, with e(c x / p) as the weight: an n-fold convolution on the gear"""
    F = np.fft.fft(np.exp(2j * np.pi * ((c * pw) % p) / p))
    return np.fft.ifft(F ** n)


def S_all(K):
    """S_k for k = 0 .. p - 2: sum over m of zeta^(k m) K(g^m)"""
    return np.fft.ifft(K) * len(K)


def main():
    bound = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    primes = [int(p) for p in sp.primerange(5, bound)]
    out = {}

    print("A. The powers of t that leave a number free of the choice of the p-th root of 1")
    for n in (2, 3):
        ok = 0
        for p in primes:
            pw = gear(p)
            S = [S_all(K_table(p, pw, n, c)) for c in (1, int(pw[1]))]
            scale = p ** (n / 2)
            free = [k for k in range(p - 1) if abs(S[0][k] - S[1][k]) < 1e-7 * scale]
            want = [k for k in range(p - 1) if (n * k) % (p - 1) == 0]
            ok += free == want
        print(f"   SU({n}): exactly the powers with {n}k divisible by p - 1: {ok} of {len(primes)} primes")
        out[f"A su{n}"] = {"passed": ok, "tried": len(primes)}

    print("\nB. What those powers leave")
    ok2 = ok3a = ok3b = n3 = 0
    eis = {}
    w = np.exp(2j * np.pi / 3)
    for p in primes:
        pw = gear(p)
        S2 = S_all(K_table(p, pw, 2))
        X = 1 if p % 4 == 1 else -1
        ok2 += abs(S2[0] - 1) < 1e-8 and abs(S2[(p - 1) // 2] - X * p) < 1e-7 * p
        S3 = S_all(K_table(p, pw, 3))
        ok3a += abs(S3[0] + 1) < 1e-8
        if p % 3 == 1:
            n3 += 1
            z = S3[(p - 1) // 3] / p
            b = z.imag / (np.sqrt(3) / 2)
            a = z.real + b / 2
            ai, bi = int(round(a)), int(round(b))
            good = abs(a - ai) < 1e-7 and abs(b - bi) < 1e-7 and ai * ai - ai * bi + bi * bi == p
            ok3b += good
            eis[p] = (ai, bi)
    print(f"   SU(2): S_0 = 1 and S_((p-1)/2) = chi(-1) p: {ok2} of {len(primes)} primes")
    print(f"   SU(3): S_0 = -1: {ok3a} of {len(primes)} primes")
    print(f"   SU(3): S_((p-1)/3) = p (a + b w), a^2 - a b + b^2 = p: {ok3b} of {n3} primes with p = 1 modulo 3")
    print("          " + ",  ".join(f"p = {p}: {a:+d} {b:+d} w" for p, (a, b) in list(eis.items())[:6]))
    out["B"] = {"su2": [ok2, len(primes)], "su3 S0": [ok3a, len(primes)], "su3 centre": [ok3b, n3],
                "a + b w": {str(p): list(v) for p, v in eis.items()}}

    print("\nC. The totals of K(t) over the classes of the centre")
    okc = okt = oks = ok2c = 0
    first = []
    for p in primes:
        pw = gear(p)
        X = 1 if p % 4 == 1 else -1
        K2 = K_table(p, pw, 2)
        tot2 = [K2[np.arange(p - 1) % 2 == j].sum() for j in (0, 1)]
        ok2c += abs(tot2[0] - (1 + X * p) / 2) < 1e-7 * p and abs(tot2[1] - (1 - X * p) / 2) < 1e-7 * p
        if p % 3 != 1:
            continue
        K3 = K_table(p, pw, 3)
        tot = [K3[np.arange(p - 1) % 3 == j].sum() for j in range(3)]
        a, b = eis[p]
        pi = a + b * w
        tr = [int(round((2 * (pi * w ** (-j)).real))) for j in range(3)]
        want = [(-1 + p * t) / 3 for t in tr]
        good = all(abs(tot[j] - want[j]) < 1e-6 * p and abs(want[j] - round(want[j])) < 1e-9 for j in range(3))
        okc += good
        chi = lambda v: 0 if v % p == 0 else (1 if pow(v % p, (p - 1) // 2, p) == 1 else -1)
        t0 = -sum(chi(x ** 3 - 1) for x in range(p))
        okt += t0 in tr
        oks += -X * t0 in tr
        if len(first) < 5:
            first.append((p, [int(round(v.real)) for v in tot], tr, int(t0)))
    print(f"   SU(2): (1 + chi(-1) p)/2 and (1 - chi(-1) p)/2: {ok2c} of {len(primes)} primes")
    print(f"   SU(3): whole numbers (-1 + p tr_j)/3: {okc} of {n3} primes")
    print(f"          t0 among the three traces: {okt} of {n3};  - chi(-1) t0 among them: {oks} of {n3}")
    for p, tot, tr, t0 in first:
        print(f"          p = {p}: totals {tot}, traces {tr}, t0 = {t0}")
    out["C"] = {"su2": [ok2c, len(primes)], "su3": [okc, n3], "t0": [okt, n3], "- chi(-1) t0": [oks, n3],
                "first": [[p, tot, tr, t0] for p, tot, tr, t0 in first]}
    out = json.loads(json.dumps(out, default=int))
    json.dump(out, open(os.path.join(HERE, "centre_character.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
