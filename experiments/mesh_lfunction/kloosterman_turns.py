"""The statement "a turn at every prime, the real prime included" on the side of the Kloosterman sums of SU(2).

The Kloosterman sum S(c) = sum over x prime to c of e((x + 1/x)/c) is the boundary sum of the derivative's weight
modulo c. The series Z(s) = sum S(c) c^(-2s) has a pole at s = 1/2 + i r for each separate value D^2 = 1/4 + r^2,
and at a real s = 1/2 + sigma for a value inside the gap, D^2 = 1/4 - sigma^2. On the sums this reads:

    a turn at the real prime   :  sum over c <= X of S(c)/c holds a term X^(2 i r), an oscillation in log X
    a stretch at the real prime:  it holds a term X^(2 sigma), a growth

Checks:
 1. A turn at each prime: |S(p)| <= 2 sqrt(p), S(p) = 2 sqrt(p) cos(angle).
 2. By hand: S(5) = 2 + 2 cos(4 pi/5).
 3. No growth: the sum of S(c)/c against the sum of |S(c)|/c, which is what the turns give with no
    cancellation between the moduli.
 4. The oscillations: the spectrum in log c of S(c)/c, sum S(c)/c W(log c) c^(-i tau), against tau = 2 r for the
    values r of `lfunction_search.py`.
 5. The same sum over the moduli divisible by a level N, the case in which the statement is open.
 6. The size of each oscillation with the weight m x + 1/x, against the entry a_m of the L-function of the value.

Sign and limit: S(1) = 1, S(2) = 1, S(3) = 2 cos(4 pi/3) = -1, and S(c) is real.
"""
import json
import math
import os
import sys

import numpy as np
from numba import njit, prange

X = int(sys.argv[1]) if len(sys.argv) > 1 else 100000


@njit(cache=True)
def inv(x, c):
    a, b, u, v = x, c, 1, 0
    while b:
        q = a // b
        a, b = b, a - q * b
        u, v = v, u - q * v
    if a != 1:
        return -1
    return u % c


@njit(parallel=True, cache=True)
def kloosterman(X):
    S = np.zeros(X + 1)
    S[1] = 1.0
    S[2] = 1.0
    for c in prange(3, X + 1):
        w = 2 * math.pi / c
        t = 0.0
        for x in range(1, (c + 1) // 2):
            y = inv(x, c)
            if y >= 0:
                t += math.cos(w * ((x + y) % c))
        S[c] = 2 * t
    return S


@njit(parallel=True, cache=True)
def kloosterman_m(m, X):
    """S(m, 1; c) = sum of e((m x + 1/x)/c) for c up to X."""
    S = np.zeros(X + 1)
    S[1] = 1.0
    for c in prange(2, X + 1):
        w = 2 * math.pi / c
        t = 0.0
        for x in range(1, c):
            y = inv(x, c)
            if y >= 0:
                t += math.cos(w * ((m * x + y) % c))
        S[c] = t
    return S


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    S = kloosterman(X)
    c = np.arange(X + 1, dtype=float)
    OUT = {"X": X, "S_1_2_3_5": [float(S[1]), float(S[2]), float(S[3]), float(S[5])],
           "S5_by_hand": 2 + 2 * math.cos(4 * math.pi / 5)}
    sieve = np.ones(X + 1, dtype=bool)
    sieve[:2] = False
    for i in range(2, int(X ** .5) + 1):
        if sieve[i]:
            sieve[i * i::i] = False
    P = np.nonzero(sieve)[0]
    OUT["turn_at_each_prime"] = [int(np.sum(np.abs(S[P]) <= 2 * np.sqrt(P) + 1e-9)), len(P)]
    OUT["largest_|S(p)|/(2 sqrt p)"] = float(np.max(np.abs(S[P]) / (2 * np.sqrt(P))))
    A = np.cumsum(S[1:] / c[1:])
    B = np.cumsum(np.abs(S[1:]) / c[1:])
    rows = []
    for T in (1000, 3000, 10000, 30000, 100000, 300000, 1000000):
        if T <= X:
            rows.append([T, float(A[T - 1]), float(np.max(np.abs(A[:T]))), float(B[T - 1])])
    OUT["sum_S/c__largest_so_far__sum_|S|/c"] = rows
    lo, hi = len(B) // 30, len(B) - 1
    OUT["exponent_of_sum_|S|/c"] = float(math.log(B[hi] / B[lo]) / math.log((hi + 1) / (lo + 1)))
    # the spectrum in log c
    u = np.log(c[1:])
    u1, u2 = 4.0, math.log(X)
    W = np.where(u >= u1, np.sin(math.pi * (u - u1) / (u2 - u1)) ** 2, 0.0)
    f = S[1:] / c[1:] * W
    taus = np.arange(0, 45.001, 0.01)
    spec = np.array([abs(np.sum(f * np.exp(-1j * t * u))) for t in taus])
    OUT["window_in_log_c"] = [u1, u2]
    OUT["resolution_in_tau"] = 1.44 * 2 * math.pi / (u2 - u1)
    peaks = [(float(taus[i]), float(spec[i])) for i in range(1, len(taus) - 1)
             if spec[i] > spec[i - 1] and spec[i] > spec[i + 1] and spec[i] > 0.25 * spec.max()]
    OUT["peaks_tau_height"] = [[round(t, 2), round(h, 3)] for t, h in peaks]
    OUT["median_of_spectrum"] = float(np.median(spec))
    OUT["spectrum_at_tau_below_15_max"] = float(spec[taus < 15].max())
    lev = [d["r"] for d in json.load(open(os.path.join(here, "lfunction_search.json")))["su2"]]
    OUT["twice_r_of_the_values"] = [round(2 * r, 2) for r in lev]
    OUT["peaks_against_nearest_2r"] = [[round(t, 2), round(min((abs(t - 2 * r), 2 * r) for r in lev)[1], 2)] for t, h in peaks]
    OUT["first_two_peaks_as_r"] = [round(peaks[0][0] / 2, 3), round(peaks[1][0] / 2, 3)]
    # 5. the moduli divisible by a level N, where the statement is open
    rows = []
    for N in (2, 3, 5, 7, 11, 13, 17, 23, 37, 53):
        m = np.arange(N, X + 1, N)
        a = np.cumsum(S[m] / m)
        bb = np.cumsum(np.abs(S[m]) / m)
        k = len(m) // 10
        uu = np.log(m.astype(float))
        WN = np.where(uu >= u1, np.sin(math.pi * (uu - u1) / (u2 - u1)) ** 2, 0.0)
        fN = S[m] / m * WN
        sp = np.array([abs(np.sum(fN * np.exp(-1j * t * uu))) for t in taus[::2]])
        first = next((float(taus[::2][i]) for i in range(1, len(sp) - 1)
                      if sp[i] > sp[i - 1] and sp[i] > sp[i + 1] and sp[i] > 0.4 * sp.max()), None)
        rows.append(dict(N=N, largest_sum_up_to_a_tenth=float(np.max(np.abs(a[:k]))), largest_sum=float(np.max(np.abs(a))),
                         sum_of_sizes=float(bb[-1]), spectrum_at_tau_0=float(sp[0]), spectrum_max=float(sp.max()),
                         first_peak_tau=first))
    OUT["levels"] = rows
    OUT["levels_without_growth"] = [sum(r["largest_sum"] < 1.5 * r["largest_sum_up_to_a_tenth"] + 0.05 for r in rows), len(rows)]
    # 6. the size of an oscillation: the weight m x + 1/x in the place of x + 1/x multiplies it by the entry a_m
    su2 = json.load(open(os.path.join(here, "lfunction_search.json")))["su2"]
    amp = []
    for m in (2, 3):
        Sm = kloosterman_m(m, X)
        for lv in su2[:2]:
            e = np.exp(-2j * lv["r"] * u)
            ratio = abs(np.sum(Sm[1:] / c[1:] * W * e)) / abs(np.sum(f * e))
            amp.append(dict(m=m, r=lv["r"], ratio_of_sizes=round(float(ratio), 4), size_of_entry=abs(lv[f"a{m}"])))
    OUT["size_of_oscillation_against_entry"] = amp
    OUT["sizes_within_0.02"] = [sum(abs(a["ratio_of_sizes"] - a["size_of_entry"]) < 0.02 for a in amp), len(amp)]
    with open(os.path.join(here, "kloosterman_turns.json"), "w") as fh:
        json.dump(OUT, fh, indent=1)
    for k, v in OUT.items():
        print(k, v)
