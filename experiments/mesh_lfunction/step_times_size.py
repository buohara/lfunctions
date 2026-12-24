"""The step times the size, f = L E_1, followed from f = 0 to f = infinity in a case where both ends are exact.

The case: n rotors on a line, n -> infinity (asymptotic freedom and a gap m; the equation is known).
    condition on the step M in size L:   sum over waves k = 2 pi j / L of 1/(k^2 + M^2)  =  the same with L = infinity and M = m
    windings (Poisson):   log(mL) = log f - 2 sum_{n>=1} K0(n f)
    waves:                log(mL) = -pi/f + log(4 pi) - gamma - sum_{j>=1} [2 pi/sqrt((2 pi j)^2 + f^2) - 1/j]
    d log L / df = 1/f + 2 sum n K1(n f), positive term by term.

Checks: the two sides against each other; both against the condition solved directly with a cut-off in time;
the sign of d log L / df; the pole at f = 0.
Run:  python3 step_times_size.py      (a few seconds)
"""
import mpmath as mp
import numpy as np
from scipy.special import erfc, k0, k1

mp.mp.dps = 25


def windings(f):
    return mp.log(f) - 2 * mp.mpf(float(k0(np.arange(1, int(60 / f) + 2) * float(f)).sum()))


def waves(f, J=40):
    """The first J waves one by one, the rest by the binomial series in f/(2 pi j), summed with Hurwitz's zeta function."""
    a = f / (2 * mp.pi)
    s = sum(1 / mp.sqrt(j * j + a * a) - mp.mpf(1) / j for j in range(1, J + 1))
    s += sum(mp.binomial(-0.5, k) * a ** (2 * k) * mp.zeta(2 * k + 1, J + 1) for k in range(1, 25))
    return -mp.pi / f + mp.log(4 * mp.pi) - mp.euler - s


def slope(f):
    return 1 / f + 2 * mp.mpf(float((np.arange(1, int(60 / f) + 2) * k1(np.arange(1, int(60 / f) + 2) * float(f))).sum()))


def direct(f, eps=mp.mpf(10) ** -8):
    """L = 1, M = f. Sum over the waves alone, cut off at time eps; then m from the infinite size with the same cut-off."""
    def term(j):
        w = mp.sqrt((2 * mp.pi * j) ** 2 + f * f)
        return mp.erfc(w * mp.sqrt(eps)) / (2 * w)
    J = int(7 / (2 * mp.pi * mp.sqrt(eps)))
    w = np.sqrt((2 * np.pi * np.arange(1, J)) ** 2 + float(f) ** 2)
    lhs = float(term(0)) + 2 * float(np.sum(erfc(w * float(eps) ** .5) / (2 * w)))
    return mp.findroot(lambda t: mp.e1(mp.exp(2 * t) * eps) / (4 * mp.pi) - lhs, windings(f))


if __name__ == '__main__':
    print("    f      windings         waves            direct           d log L/df")
    for f in map(mp.mpf, ('0.5', '1', '2', '4', '6.283', '10')):
        print(f"{float(f):6.3f}", *(mp.nstr(q, 12).rjust(16) for q in (windings(f), waves(f), direct(f), slope(f))))
    print("pole at f = 0:  f^2 slope at f = 0.1, 0.03:", [mp.nstr(f * f * slope(f), 12) for f in (mp.mpf('.1'), mp.mpf('.03'))], " pi =", mp.nstr(mp.pi, 12))
    fs = [mp.mpf(10) ** (mp.mpf(i) / 10) for i in range(-10, 16)]
    print("slope > 0 on", sum(slope(f) > 0 for f in fs), "of", len(fs), "values of f from 0.1 to 32")
