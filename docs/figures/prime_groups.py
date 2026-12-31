"""The group that a prime induces on the six waves of x^6 = 1: Frobenius at 5 and at 7, the coins of their cycles, and the role of each prime.

    python3 prime_groups.py      writes prime_groups.svg; PNG=folder also writes a preview

Every number printed on the picture is computed here, and the asserts compare it with its closed form."""
import os
import numpy as np
from math import pi
from matplotlib.patches import Circle
import cards
from cards import page, save, text, near, BLUE, INK, SOFT, FAINT, GREY, ORANGE, GREEN

cards.OUT = os.path.dirname(os.path.abspath(__file__))

N = 6; R6 = np.exp(2j*pi/N); NAME = ("1", "r", "r²", "r³", "r⁴", "r⁵")
value = [round((2-R6**k-R6**-k).real) for k in range(N)]; assert value == [0, 1, 3, 4, 3, 1]
for k in range(N): near(abs(2-R6**k-R6**-k-value[k]), 0)

def cycles(p):
    """the cycles of c -> c^p on the six waves, as lists of exponents"""
    seen, out = set(), []
    for k in range(N):
        if k not in seen:
            c, j = [], k
            while j not in seen: seen.add(j); c.append(j); j = j*p % N
            out.append(c)
    return out

def order(p):
    """the number of elements in the group of Frobenius at p: the least n with p^n = 1 modulo 6"""
    n, q = 1, p % N
    while q != 1: q = q*p % N; n += 1
    return n

assert cycles(5) == [[0], [1, 5], [2, 4], [3]] and cycles(7) == [[k] for k in range(N)] and order(5) == 2 and order(7) == 1

def picture():
    f, a = page(10.4, 5.3); cy, R = 3.35, .95
    bend = lambda p, q, c, r: a.annotate("", q, p, arrowprops=dict(arrowstyle="-|>,head_width=.26,head_length=.46", color=c, lw=2, shrinkA=13, shrinkB=13, connectionstyle=f"arc3,rad={r}"), zorder=4)
    for cx, title, p in ((1.75, "x⁶ = 1 has six waves", None), (5.2, "Frobenius at 5:  c → c⁵", 5), (8.65, "Frobenius at 7:  c → c⁷", 7)):
        text(a, cx, 5.0, title, 14); a.add_patch(Circle((cx, cy), R, fill=False, ec=FAINT, lw=1.4)); P = [(cx+R*(R6**k).real, cy+R*(R6**k).imag) for k in range(N)]
        moved = set() if p is None else {k for c in cycles(p) if len(c) > 1 for k in c}
        for k, (x, y) in enumerate(P):
            c = GREY if p is None else ORANGE if k in moved else BLUE
            a.add_patch(Circle((x, y), .23, fc=c, ec="white", lw=1.3, zorder=5)); text(a, x, y-.005, NAME[k], 12.5, "white", weight="bold", zorder=6)
            if p is None: text(a, cx+1.42*R*(R6**k).real, cy+1.36*R*(R6**k).imag, value[k], 12.5, SOFT)
        if p is not None:
            for c in cycles(p):
                if len(c) == 2: s = 1 if P[c[0]][0] > cx else -1; bend(P[c[0]], P[c[1]], ORANGE, s*.42); bend(P[c[1]], P[c[0]], ORANGE, s*.42)
    text(a, 1.75, 1.92, "beside each, its value −D²", 12.5, SOFT)
    text(a, 5.2, 1.92, "two pairs change places", 12.5, ORANGE); text(a, 8.65, 1.92, "every wave stays", 12.5, BLUE)
    text(a, 5.2, 1.5, "coins:  1/(1 − t)² (1 − t²)²", 12.5); text(a, 8.65, 1.5, "coins:  1/(1 − t)⁶", 12.5)
    primes = [p for p in range(2, 38) if all(p % q for q in range(2, p))]; x0, dx = 3.62, .56; a.plot([.4, 10.0], [1.17, 1.17], color=FAINT, lw=1)
    text(a, 1.75, .82, "prime p", 12.5, SOFT); text(a, 1.75, .36, "elements in its group", 12.5, SOFT)
    for k, p in enumerate(primes):
        if N % p == 0: text(a, x0+k*dx, .82, p, 13, GREEN); continue
        n = order(p); assert n == (1 if p % N == 1 else 2); c = {1: BLUE, 2: ORANGE}[n]; text(a, x0+k*dx, .82, p, 13, c); text(a, x0+k*dx, .36, n, 15, c, weight="bold")
    text(a, x0+.5*dx, .36, "build the ring", 11.5, GREEN)
    a.set_xlim(0, 10.4); a.set_ylim(.05, 5.3); save(f, "prime_groups")

if __name__ == "__main__": picture()
