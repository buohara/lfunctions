"""The primes modulo 12 on a clock: Frobenius on the 12th roots of 1, the field Q(i, ω) of the SU(3) ladder."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from math import sin, cos, pi
from sympy import primerange
INK, INK2, GRID = "#191919", "#666666", "#dddddd"
C = {1: (INK, "o", "1: all three split"), 5: ("#257de0", "o", "5: only Q(i) splits"),
     7: ("#f47230", "s", "7: only Q(ω) splits"), 11: ("#00b894", "D", "11: only Q(√3) splits")}
N = 200
for p in primerange(5, N):     # the colour rule against the roots themselves
    s = [any((x*x - d) % p == 0 for x in range(p)) for d in (-1, -3, 3)]
    assert s == {1: [1, 1, 1], 5: [1, 0, 0], 7: [0, 1, 0], 11: [0, 0, 1]}[p % 12], p
at = lambda h, r: (r*sin(pi*h/6), r*cos(pi*h/6))
fig, ax = plt.subplots(figsize=(7.4, 7), facecolor="white")
rad = lambda p: .22 + .78*p/N
for h in range(12):
    ax.plot(*zip(at(h, .1), at(h, 1.02)), color=GRID, lw=1, zorder=1)
    if h not in C: ax.text(*at(h, 1.09), str(h or 12), ha="center", va="center", color=INK2, fontsize=11)
for p in primerange(2, N):
    h = p % 12; x, y = at(h, rad(p))
    if h in C: ax.scatter(x, y, s=70, color=C[h][0], marker=C[h][1], edgecolor="white", lw=1.2, zorder=3)
    else: ax.scatter(x, y, s=70, facecolor="white", edgecolor=INK2, lw=1.5, zorder=3)
for p, d, t in ((2, (.12, .02), "2 ramifies in Q(i), Q(√3)"), (3, (.12, -.05), "3 ramifies in Q(ω), Q(√3)")):
    x, y = at(p, rad(p)); ax.text(x+.05, y+(.03 if p == 2 else -.01), t, color=INK2, fontsize=8.5, va="center",
        bbox=dict(fc="white", ec="none", pad=1), zorder=2)
for h, (c, m, t) in C.items():
    ax.text(*at(h, 1.09), t, ha="left" if h < 6 else "right" if h == 7 else "center", va="center", color=INK, fontsize=11)
ax.set(xlim=(-1.5, 1.5), ylim=(-1.2, 1.25), aspect="equal"); ax.axis("off")
ax.set_title("The Primes Below 200 on the Clock of 12", color=INK, fontsize=14)
for e in ("svg", "png"): fig.savefig("clock12." + e, dpi=120, facecolor="white", bbox_inches="tight")
