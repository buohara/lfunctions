"""The four pictures of the README's opening: directions as labels of neighbours, the triangular grid with Q(omega), the spherical harmonics, and the characters of x^3 = 1 under Frobenius.

    python3 examples.py      writes directions.svg, example_grid.svg, example_sphere.svg and characters.svg; PNG=folder also writes previews

Every number printed on a picture is computed here, and the asserts compare it with its closed form."""
import os
import numpy as np
from math import pi, sqrt, cos, sin, factorial
from scipy.special import lpmv
from matplotlib.patches import Circle, Arc
import cards
from cards import page, save, text, near, RED, BLUE, INK, SOFT, FAINT, GREY, ORANGE, SIGN, Lchi, X3, X4
cards.OUT = os.path.dirname(os.path.abspath(__file__))

def arrow(a, p, q, c, lw=2.4, r=0): a.annotate("", q, p, arrowprops=dict(arrowstyle="-|>,head_width=.32,head_length=.6", color=c, lw=lw, shrinkA=0, shrinkB=r), zorder=4)

def directions():
    f, a = page(10.4, 4.5); u = 1.12
    for cx, w, names, title, foot in ((2.6, pi/2, ("x", "y", "1/x", "1/y"), "a quarter turn carries x to y", "s² + t²"), (7.8, pi/3, ("x", "xy", "y", "1/x", "1/xy", "1/y"), "a third of a turn carries x to y", "s² − st + t²")):
        cy = 2.25; n = len(names); iy = names.index("y"); full = iy*w; e = np.array([[1, 0], [cos(full), sin(full)]])*u; st = lambda v: v[0]**2-(v[0]*v[1] if n == 6 else 0)+v[1]**2
        for v in ((1, 0), (0, 1), (1, 1), (2, 1), (-1, 3)): near(np.hypot(*(np.array(v)@e))/u, sqrt(st(v)))                   # the squared length in the caption is the one drawn
        for i in range(-5, 6):
            for j in range(-5, 6):
                x, y = i*e[0]+j*e[1]
                if abs(x) < 2.35 and abs(y) < 1.5: a.add_patch(Circle((cx+x, cy+y), .065, fc=FAINT, ec="none", zorder=1))
        a.add_patch(Arc((cx, cy), .95, .95, theta1=0, theta2=np.degrees(full), color=INK, lw=1.4, zorder=3)); m = pi/4 if n == 4 else pi/6; text(a, cx+.74*cos(m), cy+.74*sin(m), f"{np.degrees(full):.0f}°", 12)
        for k, s in enumerate(names):
            x, y = cx+u*cos(k*w), cy+u*sin(k*w); arrow(a, (cx, cy), (x, y), RED if s in "xy" and len(s) == 1 else GREY, 2.6 if len(s) == 1 else 1.5, 15); a.add_patch(Circle((x, y), .235, fc=RED if len(s) == 1 else BLUE, ec="white", lw=1.3, zorder=5)); text(a, x, y-.005, s, 12 if len(s) < 4 else 9.5, "white", weight="bold", zorder=6)
        a.add_patch(Circle((cx, cy), .2, fc=INK, ec="white", lw=1.3, zorder=5)); text(a, cx, cy-.005, "1", 12, "white", weight="bold", zorder=6)
        text(a, cx, 4.2, title, 14); text(a, cx, .3, f"{n} neighbours,  squared length  {foot}", 13, SOFT)
    a.set_xlim(0, 10.4); a.set_ylim(0, 4.5); save(f, "directions")

def grid():
    f, a = page(10.4, 4.6); h = sqrt(3)/2; cy = 2.35
    cx = 1.65; R = 1.12; a.add_patch(Circle((cx, cy), R, fill=False, ec=FAINT, lw=1.4)); P = [(cx+R*cos(2*pi*k/3), cy+R*sin(2*pi*k/3)) for k in range(3)]
    for (x, y), s, c in zip(P, ("1", "ω", "ω²"), (INK, RED, RED)): a.plot([cx, x], [cy, y], color=c, lw=2, zorder=2); a.add_patch(Circle((x, y), .25, fc=c, ec="white", lw=1.3, zorder=5)); text(a, x, y-.005, s, 14, "white", weight="bold", zorder=6)
    for k in range(3): a.add_patch(Arc((cx, cy), .8, .8, theta1=120*k+14, theta2=120*k+106, color=GREY, lw=1.3))
    text(a, cx+.36, cy+.52, "120°", 11.5, SOFT); near(abs(1+np.exp(2j*pi/3)+np.exp(4j*pi/3)), 0)
    cx, u = 5.15, .52; on = 0
    for i in range(-6, 7):
        for j in range(-6, 7):
            x, y, n = u*(i-j/2), u*j*h, i*i-i*j+j*j
            if n > 9 or abs(x) > 1.62: continue
            on += n == 7; assert n != 5; hot = n == 7; a.add_patch(Circle((cx+x, cy+y), .115 if hot else .06, fc=BLUE if hot else INK if n == 0 else GREY, ec="white", lw=1, zorder=4))
    assert on == 12
    a.add_patch(Circle((cx, cy), u*sqrt(7), fill=False, ec=BLUE, lw=1.6)); a.add_patch(Circle((cx, cy), u*sqrt(5), fill=False, ec=ORANGE, lw=1.6, ls=(0, (4, 3)))); text(a, cx-.75, .62, "7: twelve points", 12.5, BLUE); text(a, cx+.95, .62, "5: none", 12.5, ORANGE)
    L = Lchi(X3, 1); two = 8/3-4/(3*float(L)); mid = (4/3-two)/2; near(L, pi/(3*sqrt(3))); near(two, 8/3-4*sqrt(3)/pi); near(mid, 2*sqrt(3)/pi-2/3); val = {0: "0", 1: "0.333", 3: "0.436", 4: "0.461"}
    for v, s in ((1/3, "0.333"), (mid, "0.436"), (two, "0.461")): assert f"{v:.3f}" == s
    cx, u = 8.65, .7; pts = [(i, j) for i in range(-2, 3) for j in range(-2, 3) if i*i-i*j+j*j <= 4]; at = lambda i, j: (cx+u*(i-j/2), cy+u*j*h)
    for i, j in pts:
        for p, q in ((1, 0), (0, 1), (1, 1)):
            if (i+p, j+q) in pts: a.plot(*zip(at(i, j), at(i+p, j+q)), color=FAINT, lw=1.6, zorder=1)
    for i, j in pts:
        n = i*i-i*j+j*j; a.add_patch(Circle(at(i, j), .245, fc={0: INK, 1: RED, 3: "#a9c9f2", 4: BLUE}[n], ec="white", lw=1.2, zorder=3)); text(a, *at(i, j), val[n], 7.8 if n else 11, INK if n == 3 else "white", weight="bold", zorder=4)
    for x, s in ((1.65, "the three turns"), (5.15, "squared lengths 7 and 5"), (8.65, "resistance to the centre")): text(a, x, 4.3, s, 14)
    text(a, 1.65, .62, "1 + ω + ω² = 0", 13); text(a, 8.65, .3, "0.333 = 1/3,   0.461 = 8/3 − 4/(3 L(1, χ₋₃))", 11, SOFT); text(a, 5.15, .3, "7 splits in Q(ω), 5 does not", 11.5, SOFT); a.set_xlim(0, 10.4); a.set_ylim(0, 4.6); save(f, "example_grid")

def sphere():
    f, a = page(10.4, 5.6); N = 150; g = (np.arange(N)+.5)/N*2-1; X, Z = np.meshgrid(g, g); r2 = X**2+Z**2; Y = np.sqrt(np.clip(1-r2, 0, 1)); t = np.radians(24); az = np.radians(28)
    zz = Z*cos(t)+Y*sin(t); yy = Y*cos(t)-Z*sin(t); ph = np.arctan2(yy, X)+az; light = np.clip(.72+.33*(Y*.75-X*.35+Z*.55), 0, 1.06)[..., None]
    Yl = lambda l, m, z, p: lpmv(abs(m), l, z)*(np.cos(m*p) if m >= 0 else np.sin(-m*p)); rng = np.random.default_rng(0); d = .92
    for l in range(4):
        cy = 4.52-l*1.08; tot = 0
        for m in range(-l, l+1):
            z0, p0 = rng.uniform(-.9, .9), rng.uniform(.1, 1.4); s = Yl(l, m, z0, p0+pi)/Yl(l, m, z0, p0); near(abs(s), 1); s = round(s); assert s == (-1)**m; tot += s
            v = Yl(l, m, zz, ph); q = np.linspace(-1, 1, 201); top = max(abs(Yl(l, m, *np.meshgrid(q, np.linspace(0, 2*pi, 121)))).max(), 1e-9); c = SIGN(.5+.5*v/top*.95)[..., :3]*light; A = np.clip((1-np.sqrt(r2))*N/2+.5, 0, 1)
            cx = 4.0+m*1.02; a.imshow(np.dstack([np.clip(c, 0, 1), A]), extent=(cx-d/2, cx+d/2, cy-d/2, cy+d/2), origin="lower", interpolation="none", zorder=2, aspect="auto"); text(a, cx+.4, cy-.37, "+" if s > 0 else "−", 14, RED if s > 0 else BLUE, weight="bold", zorder=5)
        assert tot == (-1)**l; text(a, 8.15, cy, 2*l+1, 16); text(a, 9.45, cy, "+1" if tot > 0 else "−1", 16, RED if tot > 0 else BLUE, weight="bold")
    near(Lchi(X4, 1), pi/4); text(a, 4.0, 5.32, "spherical harmonics,  + kept and − reversed by a half turn", 13, SOFT); text(a, 8.15, 5.32, "how many", 13, SOFT); text(a, 9.45, 5.32, "sum", 13, SOFT)
    text(a, 5.2, .3, "1 − 1/3 + 1/5 − 1/7 + …  =  L(1, χ₋₄)  =  π/4", 16); a.plot([7.55, 10.0], [.72, .72], color=FAINT, lw=1); a.set_xlim(0, 10.4); a.set_ylim(0, 5.6); save(f, "example_sphere")

def characters():
    f, a = page(10.4, 4.9); W = np.exp(2j*pi/3); cy, R = 2.95, .92; D2 = lambda c: c+1/c-2; near(abs(D2(1)), 0); near(abs(D2(W)+3), 0); near(abs(D2(W**2)+3), 0); near(abs(W**7-W), 0); near(abs(W**5-W**2), 0)
    roots = lambda p: [x for x in range(1, p) if (x*x+x+1) % p == 0]; assert roots(7) == [2, 4] and roots(5) == []
    def point(x, y, s, c): a.add_patch(Circle((x, y), .25, fc=c, ec="white", lw=1.3, zorder=5)); text(a, x, y-.005, s, 14, "white", weight="bold", zorder=6)
    bend = lambda p, q, c, r: a.annotate("", q, p, arrowprops=dict(arrowstyle="-|>,head_width=.28,head_length=.5", color=c, lw=2, shrinkA=15, shrinkB=15, connectionstyle=f"arc3,rad={r}"), zorder=4)
    for cx, title, hot in ((1.75, "x³ = 1 has three characters", RED), (5.2, "Frobenius at 7:  ω⁷ = ω", BLUE), (8.65, "Frobenius at 5:  ω⁵ = ω²", ORANGE)):
        text(a, cx, 4.62, title, 14); a.add_patch(Circle((cx, cy), R, fill=False, ec=FAINT, lw=1.4)); P = [(cx+R*(W**k).real, cy+R*(W**k).imag) for k in range(3)]
        for (x, y), s, c in zip(P, ("1", "ω", "ω²"), (GREY, hot, hot)): point(x, y, s, c)
        if hot == RED: text(a, P[0][0]+.05, P[0][1]-.42, "D² = 0", 12, SOFT); text(a, P[1][0]+.68, P[1][1]-.12, "D² = −3", 12, RED); text(a, P[2][0]+.68, P[2][1]+.12, "D² = −3", 12, RED)
        if hot == BLUE:
            for (x, y), s, n in zip(P[1:], (1, -1), roots(7)): a.add_patch(Circle((x-.17, y+s*.29), .2, fill=False, ec=BLUE, lw=2, zorder=3)); text(a, x+.5, y-s*.1, f"= {n}", 13, BLUE)
        if hot == ORANGE: bend(P[1], P[2], ORANGE, .45); bend(P[2], P[1], ORANGE, .45)
    for x, s, c in ((1.75, "D² = −3 selects ω and ω²", RED), (5.2, "both stay:  2 solutions", BLUE), (8.65, "they change places:  none", ORANGE)): text(a, x, 1.6, s, 13, c)
    primes = [p for p in range(2, 38) if all(p % q for q in range(2, p))]; x0, dx = 3.62, .56; a.plot([.4, 10.0], [1.27, 1.27], color=FAINT, lw=1); text(a, 1.75, .9, "prime p", 12.5, SOFT); text(a, 1.75, .42, "solutions modulo p", 12.5, SOFT)
    for k, p in enumerate(primes):
        n = len(roots(p)); assert n == 1+X3[p % 3]; c = {2: BLUE, 1: GREY, 0: ORANGE}[n]; text(a, x0+k*dx, .9, p, 13, c); text(a, x0+k*dx, .42, n, 15, c, weight="bold")
    a.set_xlim(0, 10.4); a.set_ylim(.1, 5.0); save(f, "characters")

if __name__ == "__main__": directions(); grid(); sphere(); characters()
