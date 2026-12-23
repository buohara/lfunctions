"""SU(3) over Q(omega): a search for the L-functions of its separate values of D^2 from the mirror symmetry.

The group is that of the form of signature (2, 1) over the whole numbers of Q(omega), the classes
x^3 - a x^2 + conj(a) x - 1 of `class_field_omega.py`. It has one stretch, so a wave has one parameter t and
D^2 = 1 + t^2. Its L-function over Q(omega) has three numbers per prime of Q(omega), parameters (it, 0, -it), and
is its own mirror image under the swap of omega and omega^2. Over Q it has degree 6, real entries b_n that vanish
unless n is a norm of Q(omega), and

    Lambda(s) = 27^(s/2) Gamma_C(s + it) Gamma_C(s) Gamma_C(s - it) L(s) = sign * Lambda(1 - s),

with the conductor 27 = 3^3 of an L-function of degree 3 over Q(omega) with no bad prime of its own. The
equations are those of `lfunction_search.py` (Cauchy on int Lambda(s + z) g(z) dz/z, test functions e^(ibz)).

Sign and limit: Gamma_C(s) = Gamma_R(s) Gamma_R(s + 1); at t = i the parameters (1, 0, -1) are those of the
vacuum, D^2 = 0.

Steps:
 1. Free entries (linear): the residual along t for the conductors 27, 81, 243 and both signs.
 2. The Euler product imposed: b_12 = b_3 b_4, b_16 = b_4^2 - b_4, b_21 = b_3 b_7, ..., with every entry inside
    the bounds of a turn; the residual along t from 5 to 8.4 for both signs.
 3. At the windows found: the entries, and the rule b_9 = b_3^2 - b_3, which is not imposed.
"""
import json
import math
import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
from multiprocessing import Pool

import numpy as np
from scipy.optimize import least_squares
from scipy.special import loggamma

H = 0.1
SS = np.array([0.5 + 1j * x for x in (0, 1, 2, 3.2, 4.5, 6, 8, 10, 12.5, 15, -1.5, -3.7, -7, -11)]
              + [0.75 + 0.5j, 0.75 + 5j, 0.3 + 2.5j, 0.3 + 9j])
BB = np.array([0.0, 0.7, -0.7, 1.4, -1.4])


def lgR(s):
    return -(s / 2) * math.log(math.pi) + loggamma(s / 2)


def is_norm(n):
    p = 2
    while p * p <= n:
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        if p % 3 == 2 and k % 2:
            return False
        p += 1
    return not (n > 1 and n % 3 == 2)


def norms(nmax):
    return [n for n in range(1, nmax + 1) if is_norm(n)]


def system(t, N, eps, ns):
    """The real linear equations in the entries b_n, n in ns, one pair for each s and each b after the first."""
    kap = np.array([1j * t, 1j * t + 1, 0, 1, -1j * t, -1j * t + 1])
    Z = 1.0 + 1j * np.arange(-t - 45, t + 45.0001, H)
    norm = math.pi * np.abs(kap.imag).sum() / 4
    logn = np.log(np.array(ns, dtype=float))
    nz = np.exp(-np.outer(logn, Z))
    lq = math.log(N) / 2
    rows = []
    for s in SS:
        g1 = sum(lgR(s + Z + k) for k in kap) + norm + (s + Z - 0.5) * lq
        g2 = sum(lgR(1 - s + Z + np.conj(k)) for k in kap) + norm + (0.5 - s + Z) * lq
        E = [(nz @ (np.exp(g1 + 1j * b * Z) / Z)) * np.exp(-s * logn)
             + eps * (nz @ (np.exp(g2 - 1j * b * Z) / Z)) * np.exp((s - 1) * logn) for b in BB]
        for j in range(1, len(BB)):
            c = E[j] - E[0]
            sc = np.linalg.norm(c)
            rows.append(c.real / sc)
            rows.append(c.imag / sc)
    return np.array(rows)


def linear(args):
    t, N, eps, nmax = args
    ns = norms(nmax)
    M = system(t, N, eps, ns)
    A, b = M[:, 1:], -M[:, 0]
    x = np.linalg.lstsq(A, b, rcond=1e-13)[0]
    return float(np.linalg.norm(A @ x - b)), dict(zip(ns, np.r_[1, x]))


NS = norms(64)
NAMES = ["b3", "b9", "b27", "b4", "b25", "x7", "y7sq", "b13", "b19", "b31", "b37", "b43", "b61"]
LO = np.array([-3, -3, -5, -1, -1, -1.5, 0, -3, -3, -3, -3, -3, -3.0])
HI = np.array([3, 6, 10, 3, 3, 3, 6.75, 6, 6, 6, 6, 6, 6.0])


def entries(v):
    """The entries on the norms up to 64 from those at the primes; the prime 7 has the number x + iy."""
    b3, b9, b27, b4, b25, x, y2, b13, b19, b31, b37, b43, b61 = v
    b16, b7 = b4 * b4 - b4, 2 * x
    d = {1: 1, 3: b3, 9: b9, 27: b27, 4: b4, 16: b16, 64: b4 ** 3 - 2 * b4 ** 2 + 1, 25: b25, 7: b7,
         49: 3 * x * x - y2 - 2 * x, 13: b13, 19: b19, 31: b31, 37: b37, 43: b43, 61: b61}
    d.update({12: b3 * b4, 21: b3 * b7, 28: b4 * b7, 36: b4 * b9, 39: b3 * b13, 48: b3 * b16, 52: b4 * b13,
              57: b3 * b19, 63: b9 * b7})
    return np.array([d[n] for n in NS])


def euler(args):
    t, eps, seed, tries = args
    M = system(t, 27, eps, NS)
    rng = np.random.default_rng(seed)
    out = None
    for _ in range(tries):
        s = least_squares(lambda v: M @ entries(v), rng.uniform(LO, HI), bounds=(LO, HI), xtol=1e-15, ftol=1e-15,
                          gtol=1e-15, max_nfev=2000)
        r = float(np.linalg.norm(s.fun))
        if out is None or r < out[0]:
            out = (r, s.x)
    on_bound = int(np.sum((np.abs(out[1] - LO) < 1e-3) | (np.abs(out[1] - HI) < 1e-3)))
    return [float(t), out[0], on_bound] + [float(x) for x in out[1]]


if __name__ == "__main__":
    OUT = {}
    with Pool(8) as P:
        # 1. free entries
        ts = np.arange(0.5, 8.0, 0.01)
        lin = {}
        for N in (27, 81, 243):
            for eps in (1, -1):
                both = []
                for nmax in (40, 52):
                    r = np.array([x[0] for x in P.map(linear, [(t, N, eps, nmax) for t in ts], chunksize=20)])
                    lr = np.log10(r)
                    both.append({round(float(ts[i]), 2) for i in range(2, len(ts) - 2)
                                 if r[i] <= r[i - 2:i + 3].min() and np.median(lr[max(0, i - 40):i + 40]) - lr[i] > 1.5})
                lin[f"conductor {N}, sign {eps}"] = sorted(both[0] & both[1])
        OUT["free_entries_dips_at_both_40_and_52"] = lin
        # 2. Euler product and bounds
        ts = np.arange(5.0, 8.4, 0.004)
        scan = {}
        for eps in (1, -1):
            res = np.array(P.map(euler, [(t, eps, i, 10) for i, t in enumerate(ts)], chunksize=4))
            r = res[:, 1]
            idx, wins = np.where(r < 2e-9)[0], []
            for i in idx:
                if wins and i - wins[-1][-1] <= 2:
                    wins[-1].append(i)
                else:
                    wins.append([i])
            scan[eps] = res
            OUT[f"euler_sign_{eps}"] = dict(points=len(ts), median_residual=float(np.median(r)), points_below_2e_9=int(len(idx)),
                                            windows=[[float(res[w[0], 0]), float(res[w[-1], 0]), float(r[w].min())] for w in wins])
        # 3. the two windows, with more tries
        for name, c in (("window_7.07", 7.0725), ("window_6.63", 6.627)):
            fine = P.map(euler, [(c + d, 1, 1000 + i, 40) for i, d in enumerate(np.arange(-0.02, 0.0201, 0.002))])
            b = min(fine, key=lambda x: x[1])
            v = dict(zip(NAMES, b[3:]))
            OUT[name] = dict(t=b[0], D2=1 + b[0] ** 2, residual=b[1], entries_on_a_bound=b[2],
                             entries={k: round(x, 3) for k, x in v.items()},
                             b9_from_rule=round(v["b3"] ** 2 - v["b3"], 3),
                             residual_along_t=[[round(x[0], 4), x[1], x[2]] for x in fine])
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "picard_search.json"), "w") as fh:
        json.dump(OUT, fh, indent=1)
    for k, v in OUT.items():
        print(k, {a: b for a, b in v.items() if a != "residual_along_t"} if isinstance(v, dict) else v)
