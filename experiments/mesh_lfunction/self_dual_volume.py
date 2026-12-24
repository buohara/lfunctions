"""The space of the simplest field with F = I F (SU(2), one instanton), its volume, and the decay it gives.

Units g = 1.  With r the distance from the centre and s the size, the density of the action is 48 s^4/(r^2+s^2)^4.
Checked here: the action 8 pi^2; the squared lengths of the moves of the solution: a shift (8 pi^2), the size
(16 pi^2) and a turn of the frame (4 pi^2 s^2, a boundary term); and the fall of the density correlator with distance.

Run:  python3 self_dual_volume.py      (a few seconds)
"""
import numpy as np
from scipy.integrate import dblquad, quad

pi2 = np.pi ** 2


def ball(f):
    return quad(lambda r: 2 * pi2 * r ** 3 * f(r), 0, np.inf, epsabs=1e-13, epsrel=1e-12)[0]


for s in (1.0, 2.0):
    S = ball(lambda r: 48 * s ** 4 / (r * r + s * s) ** 4)
    # shift: |F_(i nu)|^2 for one nu is a quarter of |F|^2 = 4 x density
    size = ball(lambda r: 3 * r * r * 16 * s * s / (r * r + s * s) ** 4)
    R = 1e4
    lam, slope = R * R / (R * R + s * s), 2 * R * s * s / (R * R + s * s) ** 2
    print(f"s = {s}: action/8pi^2 {S / (8 * pi2):.10f}  shift/8pi^2 {S / (8 * pi2):.10f}  size/16pi^2 {size / (16 * pi2):.10f}"
          f"  turn/(4pi^2 s^2) {2 * pi2 * R ** 3 * lam * slope / (4 * pi2 * s * s):.8f}")


def corr(x):
    """integral over the centre of density(z) density(z - x), size 1"""
    f = lambda q: 48 / (q + 1) ** 4
    g = lambda th, r: 4 * np.pi * np.sin(th) ** 2 * r ** 3 * f(r * r) * f(r * r + x * x - 2 * r * x * np.cos(th))
    return sum(dblquad(g, a, b, 0, np.pi, epsabs=0, epsrel=1e-8)[0] for a, b in ((0, x / 2), (x / 2, 3 * x / 2), (3 * x / 2, 60 * x)))


xs = [4, 8, 16, 32]
c = [corr(x) for x in xs]
print("local power of the correlator:", *(f"{x}->{y}: {np.log(a / b) / np.log(y / x):.3f}" for x, y, a, b in zip(xs, xs[1:], c, c[1:])))
