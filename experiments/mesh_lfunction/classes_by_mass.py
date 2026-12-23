"""The series of the classes by mass and the values of D^2: SU(2) over Q, the arrays of two rows with whole entries.

Class side. A class with trace t >= 3 has the stretch x = (t + sqrt(t^2 - 4))/2 and the mass log x. For each
way of writing t^2 - 4 = d u^2 with d = 0 or 1 modulo 4 there are h+(d) classes of trace t, each a power of a
class that is not a power, of stretch eps_d. The weight of the trace t in the series is

    W(t) = sum over (d, u) of h+(d) 2 log eps_d / sqrt(t^2 - 4) = 2 sum over (d, u) of L(1, chi_d) / u

so the class side is a sum of values at s = 1 of the L-functions of `class_field_mass.py`.

Character side. D^2 on the functions that the group leaves unchanged has the values 1/4 + r^2. The exchange of
the two sides (the trace formula of Selberg) reads, for a test function h(r) and its Fourier transform g(u),

    sum over the values r_j of h(r_j) = sum over t of W(t) g(2 log x_t) + smooth terms

With h a narrow bell at r0 the left side counts the values of D^2 near r0. The class side is computed from the
traces up to T and scanned in r0.

Sign and limit: at t = 3, t^2 - 4 = 5, one class, W = 2 L(1, chi_5) = 0.8608. The mean of W is 2, which is the
term of the vacuum (the count of classes by mass grows as e^(2 mass)).
"""
import json
import math

import mpmath as mp
import numpy as np
from cypari import pari

pari.allocatemem(10 ** 9)
T = 30000
SIGMA = 0.3
OUT = {"T": T, "sigma": SIGMA}

pari(r"""wt(T) = vector(T, t, if(t < 3, 0.,
  my(v = coredisc(t^2 - 4, 1), D = v[1], f0 = v[2], c = quadclassunit(D), s = 0.);
  fordiv(f0, f, my(pr = factor(f)[,1]); s += f * prod(i = 1, #pr, 1 - kronecker(D, pr[i]) / pr[i]));
  4 * c[1] * c[4] * s / sqrt(t^2 - 4)))""")
W = np.array([float(w) for w in pari(f"wt({T})")])
t = np.arange(1, T + 1, dtype=float)
W, t = W[2:], t[2:]
x = (t + np.sqrt(t * t - 4)) / 2
u = 2 * np.log(x)
OUT["W(3)"] = W[0]
OUT["2 L(1, chi_5)"] = float(2 * pari("lfun(5, 1)"))
OUT["mean_of_W"] = float(W.mean())
# the vacuum: sum of W(t) sqrt(t^2 - 4) over t <= T against T^2
OUT["vacuum_term"] = float((W * np.sqrt(t * t - 4)).sum() / T ** 2)

# the smooth terms: identity, cusp and continuous part
rg = np.arange(2.0, 24.0001, 0.01)


def rho(r):
    s = mp.mpc(0.5, r)
    psi = mp.digamma
    zl = lambda z: mp.zeta(z, derivative=1) / mp.zeta(z)
    phi = psi(s - 0.5) - psi(s) + 2 * zl(2 * s - 1) - 2 * zl(2 * s)
    return float(r * mp.tanh(mp.pi * r) / 6 - mp.re(psi(mp.mpc(1, r))) / mp.pi + mp.re(phi) / (2 * mp.pi))


RHO = np.array([rho(r) for r in rg])
g0 = 2 * SIGMA / math.sqrt(2 * math.pi)


def S(r0):
    hyp = float((W * g0 * np.cos(r0 * u) * np.exp(-SIGMA ** 2 * u * u / 2)).sum())
    bell = np.exp(-(rg - r0) ** 2 / (2 * SIGMA ** 2))
    smooth = float((bell * RHO).sum() * 0.01) - g0 * math.log(2)
    return hyp + smooth, hyp, smooth


grid = np.arange(4.0, 21.0001, 0.005)
vals = np.array([S(r0)[0] for r0 in grid])
peaks = []
for i in range(1, len(grid) - 1):
    if vals[i] > vals[i - 1] and vals[i] >= vals[i + 1] and vals[i] > 0.5:
        peaks.append([round(float(grid[i]), 3), round(float(vals[i]), 4)])
OUT["peaks"] = peaks
below = vals[grid < 8.5]
OUT["largest_count_for_r_from_4_to_8.5"] = float(np.abs(below).max())
# the values that lie closer than the width of the bell: each stretch of the scan above 0.02 is fitted by
# bells of height 1 and the width SIGMA, as many as its area gives
from scipy.optimize import least_squares

cum = np.cumsum(vals) * 0.005 / (SIGMA * math.sqrt(2 * math.pi))
start = np.array([grid[np.searchsorted(cum, j - 0.5)] for j in range(1, int(cum[-1] + 0.5) + 1)])
win = grid < 20.3
fit = least_squares(lambda c: np.exp(-(grid[win, None] - c[None, :]) ** 2 / (2 * SIGMA ** 2)).sum(1) - vals[win],
                    start)
fitted = sorted(float(c) for c in fit.x if c < 19.8)
OUT["count_of_values_up_to_21"] = float(cum[-1])
OUT["largest_residual_of_fit"] = float(np.abs(fit.fun).max())
OUT["values_r"] = [round(c, 4) for c in fitted]
OUT["values_of_D2"] = [round(0.25 + c * c, 2) for c in fitted]
# known values of r for this group, as a check (from the tables of Hejhal and of Then, quoted from memory)
KNOWN = [9.53369526, 12.17300832, 13.77975135, 14.35850952, 16.13807317, 16.64425920, 17.73856338, 18.18091783,
         19.42348147, 19.48471385]
OUT["against_known"] = [[round(c, 4), k, round(c - k, 4)] for c, k in zip(fitted, KNOWN)]
OUT["within_0.02_of_known"] = [sum(abs(c - k) < 0.02 for c, k in zip(fitted, KNOWN)), len(KNOWN)]
OUT["scan"] = [[round(float(r), 2), round(float(v), 4)] for r, v in zip(grid[::20], vals[::20])]

with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    if k != "scan":
        print(k, v)
print("scan", " ".join(f"{r}:{v:+.2f}" for r, v in OUT["scan"][::2]))
