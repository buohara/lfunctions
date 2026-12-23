"""The swap of generators and classes as the tie between the primes: three checks of the guess.

The guess: the tie between the primes is Poisson summation on the whole numbers of Q(omega), which exchanges the
lattice of the generators with its dual, and the two differ by the vacuum's number sqrt(-3).

The measure is that of D^2: a generator z has the size norm(z)/3. In this measure the generators are the lattice
P of all whole numbers of Q(omega), and the kind of the vacuum (residue 0 modulo sqrt(-3)) is Q = sqrt(-3) P.

 1. The swap. With T(t; set) = sum over z in the set of exp(-2 pi t norm(z)/3):
        sum over P of w^(j res z) exp(-2 pi t norm(z)/3)  =  (sqrt 3 / t) T(1/t; kind j),     j = 0, 1, 2,
    with w = omega and res z = a - b modulo 3. The three characters of the centre on one side are the three kinds
    on the other, and j = 0 exchanges all the generators with the kind of the vacuum.
 2. The tie. Frobenius's factors on omega multiply to zeta(s) L(s, chi_-3). Its mirror symmetry
        (sqrt q / 2 pi)^s Gamma(s) zeta(s) L(s, chi_-3)   unchanged under s -> 1 - s
    is tried with q = 1, 2, 3, 4, 9. The 3 is the norm of sqrt(-3).
 3. A wave. Each prime pi of Q(omega) is given the turn of its number cubed, psi(pi) = eps(pi) pi^3, with eps the
    sign of the residue modulo sqrt(-3) (+1 at 1, -1 at 2); psi does not depend on the unit. The entry at
    p = pi pibar is (psi + conj psi)/p^(3/2), a turn of no finite order; at p = 2 modulo 3 the class is a quarter
    turn; at 3 the factor is 1. Tests: the entries against those of eta(3z)^8; the mirror symmetry with the
    conductor 9 and with 1, 3 and 27; and the sum S(X) = sum a_n exp(-n/X), with the same turns dealt out to the
    primes in another order as the control.

Sign and limit: norm(1) = 1 and the six units have psi = 1. By hand at p = 7: pi = 2 + 3 omega has norm
4 - 6 + 9 = 7 and residue 2 + 3 = 2 modulo 3, so eps = -1; pi^3 = -19 - 18 omega, whose sum with its mirror is
-38 + 18 = -20, and the entry is 20.
"""
import json
import math
import os

import mpmath as mp
import numpy as np
from sympy import primerange

import cypari

pari = cypari.pari
pari.allocatemem(10**9)
OUT = {}
mp.mp.dps = 40

# 1. the swap, kind by kind
B = 40
pts = [(a, b) for a in range(-B, B + 1) for b in range(-B, B + 1)]
nrm = lambda a, b: a * a + a * b + b * b      # the number a + b(1 + omega)
w = mp.e ** (2j * mp.pi / 3)
rows = []
for t in (mp.mpf("0.5"), mp.mpf(1), mp.mpf("1.7")):
    for j in (0, 1, 2):
        lhs = mp.fsum(w ** (j * ((a - b) % 3)) * mp.e ** (-2 * mp.pi * t * nrm(a, b) / 3) for a, b in pts)
        rhs = mp.sqrt(3) / t * mp.fsum(mp.e ** (-2 * mp.pi * nrm(a, b) / (3 * t)) for a, b in pts if (a - b) % 3 == j)
        rows.append(dict(t=float(t), j=j, left=mp.nstr(lhs.real, 20), right=mp.nstr(rhs, 20),
                         digits=int(-mp.log10(abs(lhs - rhs) / abs(rhs) + mp.mpf(10) ** -39))))
OUT["swap"] = rows
OUT["swap_holds_to_30_digits"] = [sum(r["digits"] >= 30 for r in rows), len(rows)]

# 2. the tie: the mirror symmetry of zeta L(chi_-3), with and without the 3
L = lambda s: 3 ** (-s) * (mp.zeta(s, mp.mpf(1) / 3) - mp.zeta(s, mp.mpf(2) / 3))
Lam = lambda s, q: (mp.sqrt(q) / (2 * mp.pi)) ** s * mp.gamma(s) * mp.zeta(s) * L(s)
tie = {}
for q in (1, 2, 3, 4, 9):
    worst = 40
    for s in (mp.mpc("0.3", "2"), mp.mpc("0.8", "5.5"), mp.mpc("-0.4", "1")):
        x, y = Lam(s, q), Lam(1 - s, q)
        worst = min(worst, int(-mp.log10(abs(x - y) / abs(x) + mp.mpf(10) ** -39)))
    tie[q] = worst
OUT["mirror_symmetry_digits_by_q"] = tie

# 3. a wave: the turn of the cube of each prime of Q(omega)
N = 100000
primes = list(primerange(2, N + 1))


def prime_above(p):
    """pi = a + b omega of norm a^2 - a b + b^2 = p."""
    for b in range(1, int(2 * math.sqrt(p / 3)) + 2):
        d = 4 * p - 3 * b * b
        r = math.isqrt(d) if d >= 0 else -1
        if r >= 0 and r * r == d and (r + b) % 2 == 0:
            return (r + b) // 2, b
    raise ValueError(p)


om = complex(-0.5, math.sqrt(3) / 2)


def psi(a, b):
    z = a + b * om
    return (1 if (a + b) % 3 == 1 else -1) * z**3


units = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)]       # 1, -1, omega, -omega, -omega^2, omega^2
OUT["psi_of_the_six_units_is_1"] = [sum(abs(psi(a, b) - 1) < 1e-12 for a, b in units), 6]
a7, b7 = prime_above(7)
OUT["by_hand_p_7"] = dict(pi=[a7, b7], entry=round(2 * psi(a7, b7).real))

entry = {}
for p in primes:
    if p % 3 == 1:
        entry[p] = 2 * psi(*prime_above(p)).real
M = 20000
eta = pari(f"Vec(q*eta(q^3+O(q^{M}))^8)")
OUT["entries_against_eta_3z_to_the_8"] = [sum(round(entry[p]) == int(eta[p - 1]) for p in entry if p < M),
                                          sum(1 for p in entry if p < M)]
OUT["inert_primes_entry_0"] = [sum(int(eta[p - 1]) == 0 for p in primes if p % 3 == 2 and p < M),
                               sum(1 for p in primes if p % 3 == 2 and p < M)]
ap = {p: v / p**1.5 for p, v in entry.items()}
OUT["largest_size_of_a_p"] = round(max(abs(v) for v in ap.values()), 4)


def coefficients(ap_of, N):
    a = np.ones(N + 1)
    for p in primes:
        if p == 3:
            h = [1.0] + [0.0] * 20
        elif p % 3 == 2:
            h = [1.0, 0.0]
            while len(h) < 20:
                h += [-h[-2], 0.0]
        else:
            t = ap_of[p]
            h = [1.0, t]
            while len(h) < 20:
                h.append(t * h[-1] - h[-2])
        pk, k = p, 1
        while pk <= N:
            idx = np.arange(pk, N + 1, pk)
            idx = idx[(idx // pk) % p != 0]
            a[idx] *= h[k]
            pk *= p
            k += 1
    a[0] = 0
    return a


def settle(a, Xs):
    n = np.arange(len(a))
    return [round(float(np.sum(a * np.exp(-n / X))), 4) for X in Xs]


Xs = [125, 250, 500, 1000, 2000, 4000]
a = coefficients(ap, N)
rng = np.random.default_rng(1)
split = [p for p in primes if p % 3 == 1]
dealt = dict(zip(split, rng.permutation([ap[p] for p in split])))
OUT["X"] = Xs
OUT["S_wave"] = settle(a, Xs)
OUT["S_same_turns_in_another_order"] = settle(coefficients(dealt, N), Xs)

# the mirror symmetry with the conductor 9 and without
An = [int(round(a[n] * n**1.5)) for n in range(1, 6001)]
pari(f"An={An}")
OUT["mirror_symmetry_bits_by_conductor"] = {c: min(int(pari(f"lfuncheckfeq(lfuncreate([An,0,[0,1],4,{c},{e}]))"))
                                               for e in (1, -1)) for c in (1, 3, 9, 27)}

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "poisson_swap.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    if k == "swap":
        for r in v:
            print(r)
    else:
        print(k, v)
