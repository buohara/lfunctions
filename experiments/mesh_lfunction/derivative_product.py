"""The product over the primes built from the derivative's own sums, read by the three: is it an L-function?

Langlands' recipe: a class of the group at each prime, and a generator to read it. The class here comes from
the derivative's weight summed modulo p,

    K(p) = sum over x y z = 1 modulo p of e((x + y + z)/p),        a_p = K(p)/p,

and the class at p is the one with the equation x^3 - a_p x^2 + conj(a_p) x - 1. The product read by the three
is the product over p of 1/(1 - a_p T + conj(a_p) T^2 - T^3), T = p^-s.

Checks:
 1. The class is a turn of SU(3): the three roots of its equation lie on the unit circle.
 2. No pole: the mean over the primes of the reading of each generator (three, eight, six, ten) is 0.
 3. The mirror symmetry. Every prime gives a class, so an L-function would have conductor 1, and for an
    L-function of conductor 1 the sum S(X) = sum of a_n e^(-n/X) settles to a constant as X grows. With classes
    that are unrelated from prime to prime it wanders with the size sqrt(X/2).
    Controls: classes drawn at random from SU(3) (wanders), and the classes of the square of Ramanujan's form,
    a true L-function of three numbers per prime and conductor 1 (settles).

K(p) is computed from the Gauss sums g of the characters modulo p: K(p) is the mean of g^3.
Sign and limit: K(2) = e(3/2) = -1, and K(3) = 1 + 3 omega^2 = -0.5 - 2.598 i by hand.
"""
import json
import math
import os
import sys

import numpy as np
from numba import njit
from sympy import primerange, primitive_root

import cypari

N = int(sys.argv[1]) if len(sys.argv) > 1 else 100000


@njit(cache=True)
def wave(p, g):
    v = np.empty(p - 1, dtype=np.complex128)
    x = 1
    for k in range(p - 1):
        v[k] = np.exp(2j * np.pi * x / p)
        x = x * g % p
    return v


def K3(p):
    if p == 2:
        return -1.0 + 0j
    G = np.fft.fft(wave(p, int(primitive_root(p))))
    return complex(np.mean(G**3))


def coefficients(primes, ap, N):
    """a_n from the classes: a_(p^k) is the sum of the products of k eigenvalues with repeats."""
    a = np.ones(N + 1, dtype=np.complex128)
    for p, t in zip(primes, ap):
        h = [1.0 + 0j, t]
        pk = p * p
        while pk <= N:
            k = len(h)
            h.append(t * h[k - 1] - np.conj(t) * h[k - 2] + (h[k - 3] if k >= 3 else 0))
            pk *= p
        pk = p
        for k in range(1, len(h)):
            idx = np.arange(pk, N + 1, pk)
            idx = idx[(idx // pk) % p != 0]
            a[idx] *= h[k]
            pk *= p
    a[0] = 0
    return a


def settle(a, Xs):
    n = np.arange(len(a))
    return [complex(np.sum(a * np.exp(-n / X))) for X in Xs]


OUT = {}
primes = list(primerange(2, N + 1))
ap = np.array([K3(p) / p for p in primes])
OUT["by_hand"] = dict(K2=str(np.round(K3(2), 4)), K3=str(np.round(K3(3), 4)))

# 1. a turn of SU(3) at each prime
on = 0
for t in ap:
    r = np.roots([1, -t, np.conj(t), -1])
    on += bool(np.all(np.abs(np.abs(r) - 1) < 1e-6))
OUT["turn_of_su3"] = [on, len(primes)]
OUT["largest_size_of_a_p"] = round(float(np.max(np.abs(ap))), 4)

# 2. the mean reading of each generator over the primes
s = np.abs(ap) ** 2
readings = {"three": ap, "eight": s - 1, "six": ap**2 - np.conj(ap), "ten": ap**3 - 2 * s + 1}
OUT["mean_reading"] = {k: [round(float(np.mean(v).real), 4), round(float(np.mean(v).imag), 4)] for k, v in readings.items()}
OUT["mean_square_of_the_three"] = round(float(np.mean(s)), 4)
OUT["one_over_sqrt_number_of_primes"] = round(1 / math.sqrt(len(primes)), 4)

# 3. the sum S(X): settles for an L-function of conductor 1, wanders otherwise
Xs = [125, 250, 500, 1000, 2000, 4000]
rows = {"derivative": settle(coefficients(primes, ap, N), Xs)}
rng = np.random.default_rng(1)
z = (rng.normal(size=(len(primes), 3, 3)) + 1j * rng.normal(size=(len(primes), 3, 3))) / math.sqrt(2)
q, r = np.linalg.qr(z)
d = np.einsum("...ii->...i", r)
q = q * (d / np.abs(d))[:, None, :]
ev = np.linalg.eigvals(q)
ev = ev / (np.prod(ev, axis=1) ** (1 / 3))[:, None]
rows["random classes"] = settle(coefficients(primes, ev.sum(axis=1), N), Xs)
cypari.pari.allocatemem(2 * 10**9)
t = np.array([float(cypari.pari(f"ramanujantau({p})")) / p**5.5 for p in primes])
rows["square of Ramanujan's form"] = settle(coefficients(primes, (t * t - 1).astype(complex), N), Xs)
cuts = [1000, 3000, 10000, 30000, 100000]
pr = np.array(primes)
OUT["sum_of_a_p_up_to"] = {c: [round(float(ap[pr <= c].sum().real), 2), round(float(ap[pr <= c].sum().imag), 2),
                               round(math.sqrt(int((pr <= c).sum()) / 2), 2)] for c in cuts if c <= N}
OUT["sum_of_a_p_by_p_modulo_3"] = {int(r): [round(float(ap[pr % 3 == r].sum().real), 2),
                                             round(float(ap[pr % 3 == r].sum().imag), 2),
                                             round(math.sqrt(int((pr % 3 == r).sum()) / 2), 2)] for r in (1, 2)}
half = len(pr) // 2
OUT["sum_of_a_p_two_halves_of_the_primes"] = [[round(float(ap[:half].sum().imag), 2)], [round(float(ap[half:].sum().imag), 2)],
                                              round(math.sqrt(half / 2), 2)]
OUT["S_derivative"] = [[round(x.real, 3), round(x.imag, 3)] for x in rows["derivative"]]
OUT["X"] = Xs
OUT["size_of_S"] = {k: [round(abs(x), 3) for x in v] for k, v in rows.items()}
OUT["sqrt_X_over_2"] = [round(math.sqrt(X / 2), 1) for X in Xs]

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "derivative_product.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    print(k, v)
