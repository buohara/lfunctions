"""Characters as coins: the six coins of x^6 = 1, and the bell curve that the 36 coins of x^6 = y^6 = 1 generate.

    python3 coins.py      writes coins.svg; PNG=folder also writes a preview

A character with the value v of -D^2 is a coin with the factor 1 + q^v: not taken, or taken.  The partition function
is the product of the coins, and multiplied out it gives the probability of each total value.  The asserts check the
values, the product for six coins, the centre and the width of the two curves, and how far each is from the bell
curve with the same centre and width."""
import os
from itertools import product
from math import cos, sin, pi, exp, sqrt
import numpy as np
from matplotlib.patches import Circle
import cards
from cards import page, save, text, BLUE, INK, SOFT, FAINT, ORANGE
cards.OUT = os.path.dirname(os.path.abspath(__file__))

VALUES = [0, 1, 3, 4, 3, 1]                                       # v(r^k) = 2 - r^k - r^-k for k = 0, ..., 5, with r^2 - r + 1 = 0


def ways(values):
    """the whole-number coefficients of the product of 1 + q^v"""
    P = [1]
    for v in values: P = [a + b for a, b in zip(P + [0] * v, [0] * v + P)]
    return P


def spread(values, q):
    """the probability of each total, its centre and its width, and the bell curve with the same two numbers"""
    w = [c * q ** e for e, c in enumerate(ways(values))]; p = [x / sum(w) for x in w]
    bias = [q ** v / (1 + q ** v) for v in values]
    mean = sum(b * v for b, v in zip(bias, values)); var = sum(b * (1 - b) * v * v for b, v in zip(bias, values))
    assert abs(mean - sum(e * x for e, x in enumerate(p))) < 1e-9          # the centre is a sum over the coins
    bell = [exp(-(e - mean) ** 2 / (2 * var)) / sqrt(2 * pi * var) for e in range(len(p))]
    return p, mean, sqrt(var), bell, max(abs(a - b) for a, b in zip(p, bell)) / max(p)


def coins():
    r = np.exp(1j * pi / 3)
    assert abs(r * r - r + 1) < 1e-12 and all(abs(2 - r ** k - r ** -k - v) < 1e-12 for k, v in enumerate(VALUES))
    assert ways(VALUES) == [2, 4, 2, 4, 10, 8, 4, 8, 10, 4, 2, 4, 2]       # (1 + 1)(1 + q)^2 (1 + q^3)^2 (1 + q^4)
    two = [a + b for a, b in product(VALUES, VALUES)]                     # the 36 characters of x^6 = y^6 = 1
    assert sum(ways(two)) == 2 ** 36 and len(ways(two)) == 145
    hot, cool = spread(two, 1.0), spread(two, 0.8)
    assert abs(hot[1] - 72) < 1e-9 and abs(hot[2] - 13.416) < 1e-3 and hot[4] < 0.013
    assert abs(cool[1] - 36.511) < 1e-3 and abs(cool[2] - 11.140) < 1e-3 and cool[4] < 0.069
    assert 0.0115 < hot[4] < 0.0125 and 0.0675 < cool[4] < 0.0685 and 0.205 < spread(two, 0.5)[4] < 0.215      # 1.2%, 6.8% and 21% in the README

    f, a = page(10.4, 4.9)
    # left: the six coins of one ring
    cx, cy, R = 2.2, 2.92, 1.0
    text(a, cx, 4.62, "x⁶ = 1: six characters, six coins", 14)
    a.add_patch(Circle((cx, cy), R, fill=False, ec=FAINT, lw=1.4))
    factor = {0: "$1 + 1$", 1: "$1 + q$", 3: "$1 + q^3$", 4: "$1 + q^4$"}
    for k, v in enumerate(VALUES):
        c, s = cos(k * pi / 3), sin(k * pi / 3)
        a.add_patch(Circle((cx + R * c, cy + R * s), .25, fc=SOFT, ec="white", lw=1.6, zorder=5))
        text(a, cx + R * c, cy + R * s - .005, v, 14, "white", weight="bold", zorder=6)
        text(a, cx + (R + .68) * c, cy + (R + .5) * s, factor[v], 12.5)
    text(a, cx, cy + .13, "in each coin:", 10.5, SOFT); text(a, cx, cy - .13, "its value v", 10.5, SOFT)
    text(a, cx, 1.0, "$Z = (1 + 1)\\,(1 + q)^2\\,(1 + q^3)^2\\,(1 + q^4)$", 13.5)
    text(a, cx, .5, "1 is not taken, $q^v$ is taken, with the bias $q^v/(1 + q^v)$", 10.5, SOFT)

    # right: the probability of each total for 36 coins
    x0, x1, y0, y1, top = 5.05, 10.05, .95, 3.95, .04
    X = lambda t: x0 + (x1 - x0) * t / 144; Y = lambda p: y0 + (y1 - y0) * p / top
    text(a, (x0 + x1) / 2, 4.62, "x⁶ = y⁶ = 1: 36 characters, 36 coins", 14)
    for g in (.01, .02, .03): a.plot([x0, x1], [Y(g), Y(g)], color="#e9e9e9", lw=.8, zorder=1); text(a, x0 - .12, Y(g), f"{g:.0%}", 10.5, SOFT, h="right")
    a.plot([x0, x1], [y0, y0], color=FAINT, lw=1, zorder=1)
    for t in (0, 36, 72, 108, 144): text(a, X(t), y0 - .22, t, 10.5, SOFT)
    text(a, (x0 + x1) / 2, .42, "total value of the coins taken", 11.5, SOFT)
    text(a, x0 - .5, y1 + .12, "probability", 10.5, SOFT, h="left")
    t = np.arange(145)
    for (p, mean, sd, bell, gap), colour, name, dx in ((cool, ORANGE, "q = 0.8", -.2), (hot, BLUE, "q = 1: every coin is fair", .95)):
        a.fill_between(X(t), y0, Y(np.array(p)), color=colour, alpha=.10, lw=0, zorder=2)
        a.plot(X(t), Y(np.array(p)), color=colour, lw=2, solid_joinstyle="round", solid_capstyle="round", zorder=3)
        a.plot(X(t), Y(np.array(bell)), color=SOFT, lw=1.5, ls=(0, (4, 2.7)), zorder=4)
        xl, yl = X(mean) + dx, Y(max(p)) + .26
        a.plot([xl - .98 if dx > 0 else xl - .52, xl - .78 if dx > 0 else xl - .32][:2], [yl, yl], color=colour, lw=2.4, solid_capstyle="round", zorder=5)
        text(a, xl - .68 if dx > 0 else xl - .22, yl, name, 11.5, h="left")
    a.plot([7.8, 8.18], [3.97, 3.97], color=SOFT, lw=1.5, ls=(0, (4, 2.7)))
    text(a, 8.3, 4.08, "the bell curve with the", 10.5, SOFT, h="left"); text(a, 8.3, 3.86, "same centre and width", 10.5, SOFT, h="left")
    a.set_xlim(0, 10.4); a.set_ylim(.1, 5.0); save(f, "coins")


if __name__ == "__main__": coins()
