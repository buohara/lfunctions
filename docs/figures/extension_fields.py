"""Diagrams of the quadratic extension fields of the systems: whole numbers coloured by Frobenius.

A whole number x + y sqrt(d) is drawn at (x, y sqrt|d|).  Frobenius at an inert prime swaps sqrt(d) and -sqrt(d),
which is the reflection in the horizontal line of rational numbers.  All six fields have unique factorisation, so
  norm +-p, p split     -> split:     Frobenius at p leaves sqrt(d) in place
  norm +-p, p | disc    -> ramified:  the two roots coincide modulo p
  norm +-q^2, q inert   -> inert:     q stays prime (every number of that norm is q times a unit)
"""
import sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from sympy import isprime, sqrt_mod, kronecker_symbol as kron
SURF, INK, INK2, MUTE = "#ffffff", "#191919", "#666666", "#c9c9c9"
KIND = {"split": (sys.argv[1], "o"), "inert": (sys.argv[2], "s"), "ramified": (sys.argv[3], "D")}
FIELDS = [(-1, "Q(i)", "square drum, square crystal, orbit at 8M"),
          (-3, "Q(ω)", "graphene, SU(3), orbits at 9M and 24M"),
          (-2, "Q(√−2)", "molecule at a quarter turn, orbit at 12M"),
          (-7, "Q(√−7)", "body-centred crystal at energy 64, orbit at 7M"),
          (2, "Q(√2)", "Ising magnet, orbit at 4M"),
          (5, "Q(√5)", "ring with A = 1/5, orbit at 5M")]
R = 9.0
def kind(n, D):
    n = abs(n)
    if isprime(n): return "ramified" if D % n == 0 else "split"
    q = round(n ** .5)
    if q*q == n and isprime(q) and D % q and kron(D, q) == -1: return "inert"
def points(d):
    half = d % 4 == 1; D = d if half else 4*d; s = abs(d) ** .5
    for b in range(-40, 41):
        for a in range(-40, 41):            # number (a + b sqrt d)/2, a and b even unless half
            if (a - b) % 2 or (not half and a % 2): continue
            x, y = a/2, b*s/2
            if abs(x) <= R and abs(y) <= R: yield x, y, kind((a*a - d*b*b)//4, D)
fig, axs = plt.subplots(2, 3, figsize=(12, 9), facecolor=SURF)
for ax, (d, name, what) in zip(axs.flat, FIELDS):
    P = list(points(d))
    ax.axhline(0, color=INK2, lw=.8, zorder=1)
    ax.scatter(*zip(*[(x, y) for x, y, k in P if not k]), s=5, color=MUTE, zorder=2, lw=0)
    for k, (c, m) in KIND.items():
        q = [(x, y) for x, y, j in P if j == k]
        if q: ax.scatter(*zip(*q), s=52, color=c, marker=m, edgecolor=SURF, lw=1, zorder=3)
    ax.set(xlim=(-R-.5, R+.5), ylim=(-R-.5, R+.5), aspect="equal"); ax.axis("off")
    ax.set_title(name, color=INK, fontsize=15, pad=20)
    ax.text(.5, 1.02, what, transform=ax.transAxes, ha="center", color=INK2, fontsize=9.5)
lab = {"split": "p splits: Frobenius leaves the root in place", "inert": "p stays prime: Frobenius swaps the two roots",
       "ramified": "p ramifies: the two roots coincide"}
h = [Line2D([], [], ls="", marker=m, ms=9, color=c, label=lab[k]) for k, (c, m) in KIND.items()]
h.append(Line2D([], [], ls="", marker="o", ms=3.5, color=MUTE, label="not a prime"))
fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=10, labelcolor=INK2)
fig.subplots_adjust(left=.02, right=.98, top=.92, bottom=.07, wspace=.06, hspace=.2)
for e in ("svg", "png"): fig.savefig("extension_fields." + e, dpi=130, facecolor=SURF)
