"""The pictures on the cards of the README: each system, labelled by what its L-function or partition function says.

    python3 cards.py [name ...]      writes cards/<name>.svg, all of them without a name; about 30 s

Every number printed on a picture is computed here, and the asserts compare it with its closed form."""
import sys, os
import numpy as np, mpmath as mp, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from math import gcd, pi, sqrt, cos, sin
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, Rectangle, Polygon
from matplotlib.collections import LineCollection
from scipy.special import ellipk
from sympy import isprime, primerange, kronecker_symbol as kron
RED, BLUE, MID, INK, SOFT, FAINT, GREY = "#ec4647", "#257de0", "#efefef", "#191919", "#666666", "#d4d4d4", "#9a9a9a"
SIGN = LinearSegmentedColormap.from_list("sign", [BLUE, MID, RED])
HEAT = LinearSegmentedColormap.from_list("heat", ["#fde9e6", RED, "#8f1d22"]); SEA = LinearSegmentedColormap.from_list("sea", ["#eef5fd", BLUE, "#0d3f7a"])
plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "cm", "svg.fonttype": "path"})
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cards")
Lchi = lambda c, s: -mp.fsum(c[a % len(c)]*mp.digamma(mp.mpf(a)/len(c)) for a in range(1, len(c)))/len(c) if s == 1 else mp.fsum(c[a % len(c)]*mp.zeta(s, mp.mpf(a)/len(c)) for a in range(1, len(c)+1) if c[a % len(c)])/mp.mpf(len(c))**s
X4, X3 = [0, 1, 0, -1], [0, 1, -1]
near = lambda a, b, e=1e-6: abs(float(a)-float(b)) < e or sys.exit(f"check failed: {a} against {b}")

def page(w, h):
    f = plt.figure(figsize=(w, h), facecolor="white"); a = f.add_axes([0, 0, 1, 1]); a.set_xlim(0, w); a.set_ylim(0, h); a.axis("off"); return f, a
def save(f, n):
    f.savefig(f"{OUT}/{n}.svg", facecolor="white", dpi=170)
    if os.environ.get("PNG"): f.savefig(f"{os.environ['PNG']}/{n}.png", facecolor="white", dpi=80)
    plt.close(f)
def text(a, x, y, s, n=13, c=INK, h="center", **k): a.text(x, y, s, fontsize=n, color=c, ha=h, va="center", **k)
def ball(a, x, y, r, c, s="", z=3, n=None): a.add_patch(Circle((x, y), r, fc=c, ec="white", lw=1.3, zorder=z)); s and text(a, x, y-.004, s, n or r*62, "white", weight="bold", zorder=z+.1)
def bare(b):
    for s in b.spines.values(): s.set_visible(False)
    b.tick_params(length=0, labelsize=12, colors=INK)
num = lambda v, d=3, plus=True: f"{float(v):{'+' if plus else ''}.{d}f}".replace("-", "−")

# ---- the extension fields: whole numbers x + y sqrt(d) at (x, y sqrt|d|), coloured by Frobenius as in extension_fields.py
ORANGE, GREEN = "#f47230", "#00b894"
KIND = {"split": (BLUE, "o"), "inert": (ORANGE, "s"), "ramified": (GREEN, "D")}
def kind(n, D):
    n = abs(n); q = round(n**.5)
    if isprime(n): return "ramified" if D % n == 0 else "split"
    if q*q == n and isprime(q) and D % q and kron(D, q) == -1: return "inert"
def whole(a, d, R=6.2, ms=7.5, wedge=0, ring=()):
    half = d % 4 == 1; D = d if half else 4*d; t = sqrt(abs(d)); a.set(xlim=(-R-.5, R+.5), ylim=(-R-.5, R+.5), aspect="equal"); a.axis("off"); a.axhline(0, color=SOFT, lw=.8, zorder=1); norms = set()
    if wedge: a.add_patch(Polygon([(0, 0), (3*R, 0)]+[(3*R*cos(w), 3*R*sin(w)) for w in np.linspace(0, wedge, 9)], fc=RED, alpha=.13, lw=0, zorder=0))
    for y2 in range(-40, 41):
        for x2 in range(-40, 41):
            if (x2-y2) % 2 or (not half and x2 % 2): continue
            x, y = x2/2, y2*t/2; k = kind((x2*x2-d*y2*y2)//4, D); norms.add((x2*x2-d*y2*y2)//4)
            if abs(x) <= R and abs(y) <= R: a.plot(x, y, *(["o"] if not k else [KIND[k][1]]), ms=2.1 if not k else ms*(.86 if k == "ramified" else 1), color=GREY if not k else KIND[k][0], mec="white" if k else "none", mew=.7 if k else 0, zorder=3 if k else 2)
    for p in (2, 3, 5, 7):                                      # p splits or ramifies, and no whole number has norm p: hollow, at p itself
        if p <= R and kron(D, p) != -1 and p not in norms and -p not in norms: [a.plot(z*p, 0, KIND["ramified" if D % p == 0 else "split"][1], ms=ms*.86, mfc="white", mec=GREEN if D % p == 0 else BLUE, mew=1.6, zorder=4) for z in (-1, 1)]
    for x, y, l in ring: a.add_patch(Circle((x, y), .36, fc="white", ec=RED, lw=2.4, zorder=5)); text(a, x, y+.02, l, 17, zorder=6)
NAME = {-1: "Q(i)", -2: "Q(√−2)", -3: "Q(ω)", -5: "Q(√−5)", -6: "Q(√−6)", -11: "Q(√−11)", 5: "Q(√5)"}
def key(a, w, y=.2, part="stays prime", n=11):
    for x, k, l in zip((.06, .40, .76), KIND, ("splits", part, "ramifies")): a.plot(x*w, y, KIND[k][1], color=KIND[k][0], ms=7, mec="white", mew=.6); text(a, x*w+.13, y, l, n, SOFT, "left")
def panel(n, ds, sub=None, **k):                                # one field, two on top of each other, or four in a square
    w, h, box = {1: (4.4, 5.0, [(.02, .10, .96, .80)]), 2: (2.7, 5.6, [(.04, .515, .92, .425), (.04, .02, .92, .425)]), 3: (4.4, 5.0, [(.02, .53, .46, .39), (.52, .53, .46, .39), (.27, .07, .46, .39)]), 4: (4.4, 5.0, [(.02, .53, .46, .39), (.52, .53, .46, .39), (.02, .07, .46, .39), (.52, .07, .46, .39)])}[len(ds)]
    f, a = page(w, h); one = len(ds) == 1
    for d, (x, y, u, v), t in zip(ds, box, sub or [None]*4): whole(f.add_axes([x, y, u, v]), d, **({"R": 6.2, "ms": 7.5} if one else {"R": 5.2, "ms": 4.6}) | k); text(a, (x+u/2)*w, (y+v)*h+(.24 if one else .13), NAME[d]+(f",  {t}" if t else ""), 16 if one else 11.5)
    if len(ds) != 2: key(a, w, .17)
    a.set_xlim(0, w); a.set_ylim(0, h); save(f, n)
def fields():
    q, c = pi/2, pi/3; panel("field_i", [-1]); panel("field_w", [-3]); panel("field_i_drum", [-1], ["shaded: the notes"], wedge=q); panel("field_w_drum", [-3], ["shaded: the notes"], wedge=c); panel("field_w_su3", [-3], ["shaded: the states"], wedge=c); panel("field_5", [5]); panel("field_w_graphene", [-3], R=3.4, ms=10, ring=((-.5, sqrt(3)/2, "ω"), (-.5, -sqrt(3)/2, "ω²")))
    panel("field_i_w", [-1, -3]); panel("field_turns", [-1, -3, -2], ["half", "third", "quarter"]); panel("field_rocksalt", [-1, -2, -3, -5], ["1", "√2", "√3", "√5"]); panel("field_caesium", [-3, -1, -2, -11], ["1", "2/√3", "√(8/3)", "√(11/3)"])
    f, a = page(4.4, 5.0); b = f.add_axes([.02, .10, .96, .80]); b.set(xlim=(-1.25, 1.25), ylim=(-1.25, 1.25), aspect="equal"); b.axis("off"); text(a, 2.2, 4.74, "Q(i, ω),  primes on the clock of 12", 13)
    for h in range(12): b.plot([.1*sin(pi*h/6), sin(pi*h/6)], [.1*cos(pi*h/6), cos(pi*h/6)], color=FAINT, lw=1, zorder=0); b.text(1.12*sin(pi*h/6), 1.12*cos(pi*h/6), h or 12, fontsize=12, ha="center", va="center", color=INK if h in (1, 5, 7, 11) else GREY)
    for p in primerange(2, 150): k = "ramified" if p < 4 else "split" if p % 12 == 1 else "inert"; z = .2+.8*p/150; b.plot(z*sin(pi*p/6), z*cos(pi*p/6), KIND[k][1], color=KIND[k][0], ms=8, mec="white", mew=.8)
    key(a, 4.4, .17, "splits in part"); a.set_xlim(0, 4.4); a.set_ylim(0, 5.0); save(f, "field_12")

# ---- vibrations and heat
def ring():
    f, a = page(10.4, 4.9); cx, cy, R, N = 2.1, 2.45, 1.5, 12; P = [(cx+R*sin(2*pi*k/N), cy+R*cos(2*pi*k/N)) for k in range(N)]
    for k in range(N):
        (x0, y0), (x1, y1) = P[k], P[(k+1) % N]; t = np.linspace(.2, .8, 13); w = np.array([0]+[(-1)**i for i in range(11)]+[0])*.055; nx, ny = -(y1-y0), x1-x0; l = np.hypot(nx, ny)
        a.plot(np.r_[x0, x0+(x1-x0)*t+w*nx/l, x1], np.r_[y0, y0+(y1-y0)*t+w*ny/l, y1], color=GREY, lw=1.3, zorder=1)
    for x, y in P: ball(a, x, y, .16, INK)
    xs = (4.75, 6.0, 7.05, 8.55, 9.8)
    for x, s in zip(xs, ("pattern", "motions", "field", "squared frequencies", "product")): text(a, x, 4.45, s, 11.5, SOFT)
    tot = 1
    for i, (m, fld, fr) in enumerate(((2, "Q", "4"), (3, "Q(ω)", "3, 3"), (4, "Q(i)", "2, 2"), (6, "Q(ω)", "1, 1"), (12, "Q(i, ω)", "2 ± √3, twice"))):
        ks = [k for k in range(1, N) if N//gcd(k, N) == m]; pr = np.prod([2-2*cos(2*pi*k/N) for k in ks]); near(pr, round(pr)); tot *= pr; y = 3.85-i*.62
        for j in range(N): a.add_patch(Circle((xs[0]+.23*sin(2*pi*j/N), y+.23*cos(2*pi*j/N)), .052, fc=SIGN((cos(2*pi*j*(N//m)/N)+1)/2), ec=INK, lw=.5))
        for x, s in zip(xs[1:], (len(ks), fld, fr, round(pr))): text(a, x, y, s, 13.5)
    near(tot, N*N); a.plot([4.4, 10.1], [.98, .98], color=INK, lw=1); text(a, 4.4, .55, "all together", 13.5, h="left"); text(a, 10.1, .55, "144 = 12²", 17, h="right", weight="bold"); save(f, "ring")

def drum(kind):
    tri = kind == "drum_triangle"; f, a = page(10.4, 4.5); S, y0, xs = 1.5, 1.95, [.55, 3.15, 5.75, 8.35]
    for t in (.05, .2):
        z = mp.fsum(mp.e**(-t*(m*m+n*n+(m*n if tri else 0))) for m in range(1, 60) for n in range(1, 60))
        near(z, (mp.pi/(3*mp.sqrt(3)*t) if tri else mp.pi/4/t)-mp.sqrt(mp.pi/t)/2+(mp.mpf(1)/3 if tri else .25), 1e-9)
    F = lambda s: mp.zeta(s)*Lchi(X3 if tri else X4, s)-mp.zeta(2*s); e = mp.mpf(10)**-8
    near(e*F(1+e), pi/(3*sqrt(3)) if tri else pi/4); near(e*F(.5+e), -.5); near(F(mp.mpf(0)), 1/3 if tri else .25)
    H = S*sqrt(3)/2 if tri else S; shape = lambda x, y, s: [(x, y), (x+s, y), (x+s/2, y+s*sqrt(3)/2)] if tri else [(x, y), (x+s, y), (x+s, y+s), (x, y+s)]; g = np.linspace(0, 1, 160); X, Y = np.meshgrid(g, g)
    if tri:                                                     # waves of the plane with the sign of the reflections of the edges
        r2 = sqrt(2); al = np.array([[r2, 0], [-r2/2, r2*sqrt(3)/2]]); om = np.linalg.inv(al).T; V = [np.zeros(2), om[0], om[1]]; px, py = X, Y*sqrt(3)/2; c = np.stack([1-px-py/sqrt(3), px-py/sqrt(3), 2*py/sqrt(3)]); pt = c[1][..., None]*V[1]+c[2][..., None]*V[2]
        refl = lambda v, k: v-(v@al[k])*al[k]; W = lambda l: [(l, 1), (refl(l, 0), -1), (refl(l, 1), -1), (refl(refl(l, 0), 1), 1), (refl(refl(l, 1), 0), 1), (refl(refl(refl(l, 0), 1), 0), -1)]
        wave = lambda m, n: sum(s*np.exp(2j*pi*(pt@v)) for v, s in W(m*om[0]+n*om[1])); modes = [-wave(1, 1).imag, wave(1, 2).real, wave(1, 2).imag, wave(2, 2).imag]
    else: modes = [np.sin(m*pi*X)*np.sin(n*pi*Y) for m, n in ((1, 1), (1, 2), (2, 1), (2, 2))]
    for i, u in enumerate(modes):
        q = .72; x, y = xs[0]+(i % 2)*.8, y0+(1-i//2)*.8-(.05 if tri else 0); im = a.imshow(u/np.abs(np.where((c.min(0) >= 0) if tri else True, u, 0)).max(), extent=(x, x+q, y, y+(q*sqrt(3)/2 if tri else q)), origin="lower", cmap=SIGN, vmin=-1, vmax=1, aspect="auto")
        p = Polygon(shape(x, y, q), fc="none", ec=INK, lw=1); a.add_patch(p); im.set_clip_path(p)
    a.add_patch(Polygon(shape(xs[1], y0, S), fc=RED, alpha=.85)); a.add_patch(Polygon(shape(xs[2], y0, S), fc="none", ec=BLUE, lw=5, joinstyle="miter")); a.add_patch(Polygon(shape(xs[3], y0, S), fc="none", ec=FAINT, lw=1.2))
    for x, y in shape(xs[3], y0, S): a.add_patch(Circle((x, y), .11, fc=RED, ec="white", lw=1.5, zorder=3))
    for x, s in zip((2.6, 5.2, 7.8), "≈−+"): text(a, x, y0+S/2, s, 26)
    for x, h, z, l in zip([x+S/2 for x in xs], ("every note", "area", "edge, held still", "three corners" if tri else "four corners"), (r"$\sum\, e^{-t(m^2+mn+n^2)}$" if tri else r"$\sum\, e^{-t(m^2+n^2)}$", r"$\pi/3\sqrt{3}\,t$" if tri else r"$\pi/4t$", r"$\frac{1}{2}\sqrt{\pi/t}$", r"$1/3$" if tri else r"$1/4$"), ("L-function", "pole at s = 1", "pole at s = ½", "value at s = 0")):
        text(a, x, 3.95, h, 13.5); text(a, x, 1.40, z, 17 if tri else 18); text(a, x, .62, l, 12, SOFT)
    a.plot([.4, 10], [.98, .98], color=FAINT, lw=1); a.set_xlim(0, 10.4); a.set_ylim(0, 4.5); save(f, kind)

def heat():
    th = lambda t: 1+2*np.sum(np.exp(-np.outer(np.atleast_1d(t), np.arange(1, 60)**2)), 1); near(th(pi)[0], mp.pi**.25/mp.gamma(.75)); near(th(.3)[0], sqrt(pi/.3)*th(pi**2/.3)[0])
    f, a = page(10.4, 4.6); ph = np.linspace(0, 2*pi, 240)
    for i, (t, s) in enumerate(((.05, "early"), (.5, "later"), (4, "late"))):
        y = 3.75-i*1.33; T = 1+2*sum(np.exp(-k*k*t)*np.cos(k*ph) for k in range(1, 40)); P = np.c_[1.6+.45*np.sin(ph), y+.45*np.cos(ph)]
        a.add_collection(LineCollection(np.stack([P[:-1], P[1:]], 1), colors=HEAT(np.clip(T[:-1]/3.2, 0, 1)), lw=9, capstyle="round")); text(a, 2.65, y, s, 13, h="left")
    b = f.add_axes([.42, .16, .55, .70]); t = np.geomspace(.12, 80, 400); b.loglog(t, np.sqrt(pi/t), color=GREY, lw=1.4, ls=(0, (5, 4))); b.loglog(t, 1+0*t, color=GREY, lw=1.4, ls=(0, (5, 4))); b.loglog(t, th(t), color=RED, lw=3); b.set_xlim(.12, 80); b.set_ylim(.55, 6); bare(b); b.minorticks_off()
    b.set_xticks([.12, pi, 80]); b.set_xticklabels(["early", "t = π", "late"]); b.set_yticks([1, 2, 5]); b.set_yticklabels(["1", "2", "5"]); b.plot(pi, th(pi), "o", ms=10, mfc="white", mec=INK, mew=1.6, zorder=5)
    b.annotate("1.0864", (pi, th(pi)[0]), (8, 12), textcoords="offset points", fontsize=14, weight="bold", color=INK); b.text(.22, 1.95, r"$\sqrt{\pi/t}$", fontsize=16, color=SOFT); b.text(24, .8, "even all around", fontsize=11.5, color=SOFT, ha="center"); b.set_title("temperature at the heated point", fontsize=12.5, color=SOFT, loc="left", pad=8); save(f, "heat")

# ---- charges, currents and flow
def table3(a, rows, total, foot, x0=5.75, fld=True):
    xs = (x0+.45, x0+1.75, x0+2.95, x0+4.3) if fld else (x0+.45, x0+2.0, None, x0+4.3); top = 4.72
    for x, h, al in zip(xs, ("distance", "charges", "field", "energy"), ("center", "center", "center", "right")): x and text(a, x, top, h, 12, SOFT, al)
    for i, (d, k, s, fl, e) in enumerate(rows):
        y = top-.55-i*.52; text(a, xs[0], y, d, 14); text(a, xs[1]-.14, y, k, 14, h="right"); ball(a, xs[1]+.12, y, .145, RED if s > 0 else BLUE, "+" if s > 0 else "−", n=10.5); fl and xs[2] and text(a, xs[2], y, fl, 13); text(a, xs[3], y, num(e), 14, h="right")
    y = top-.55-len(rows)*.52; text(a, xs[3]-.3, y+.08, "⋮", 14, SOFT); a.plot([x0, xs[3]+.05], [y-.25, y-.25], color=INK, lw=1); text(a, x0, y-.67, "all of them", 13.5, h="left"); text(a, xs[3], y-.67, total, 18, h="right", weight="bold"); text(a, x0, y-1.17, foot, 11.5, SOFT, "left")
def shells(pts, pw, unit=1.):                                   # points with a sign -> rows by squared distance
    d = {}
    for v, s in pts: N = sum(x*x for x in v); d.setdefault(N, [0, s]); d[N][0] += 1
    return [(N, k, s, s*k/(N/unit)**pw) for N, (k, s) in sorted(d.items()) if N]
def charges():
    f, a = page(10.4, 5.2); v = -4*(1-mp.sqrt(2))*mp.zeta(.5)*Lchi(X4, .5); u = .95; cx, cy = 2.75, 2.6
    for m in range(-2, 3):
        for n in range(-2, 3): p = (m+n) % 2 == 0; ball(a, cx+m*u, cy+n*u, .235, RED if p else BLUE, "+" if p else "−")
    for N in (1, 2, 4, 5): a.add_patch(Circle((cx, cy), u*sqrt(N), fill=False, ec=GREY, lw=1, ls=(0, (4, 3)), zorder=1))
    a.add_patch(Circle((cx, cy), .34, fill=False, ec=INK, lw=2, zorder=5)); r = shells([((m, n), (-1)**(m+n)) for m in range(-3, 4) for n in range(-3, 4)], .5)[:5]
    table3(a, [(d, k, s, None, e) for d, (N, k, s, e) in zip(("1", "√2", "2", "√5", "2√2"), r)], num(v, 4), "L-function at s = ½", fld=False); near(v, -1.6155426267); save(f, "charges")
def solid(kind):
    f, a = page(10.4, 5.2); cx, cy = 2.75, 2.55
    if kind == "rocksalt":
        pr = lambda x, y, z: (cx+1.38*x+.62*y, cy+1.38*z+.40*y); pts = [(x, y, z) for x in (-1, 0, 1) for y in (-1, 0, 1) for z in (-1, 0, 1)]; sg = lambda v: (-1)**sum(v); edges = [(p, q) for p in pts for q in pts if p < q and sum(abs(i-j) for i, j in zip(p, q)) == 1]; r0 = .2
        R = range(-3, 4); rows = shells([((x, y, z), (-1)**(x+y+z)) for x in R for y in R for z in R], .5)[:5]; lab = ("1", "√2", "√3", "2", "√5"); fl = ("Q(i)", "Q(√−2)", "Q(ω)", "Q(i)", "Q(√−5)")
        tot = 12*mp.pi*mp.fsum(1/mp.cosh(mp.pi/2*mp.sqrt(m*m+n*n))**2 for m in range(1, 60, 2) for n in range(1, 60, 2)); near(tot, 1.74756459463318)
    else:
        pr = lambda x, y, z: (cx+.80*x+.50*y, cy+.80*z+.20*y); cor = [(x, y, z) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]; pts = cor+[(0, 0, 0), (2, 0, 0), (-2, 0, 0), (0, 2, 0), (0, -2, 0), (0, 0, 2), (0, 0, -2)]; sg = lambda v: -1 if v[0] % 2 else 1; edges = [(p, q) for p in cor for q in cor if p < q and sum(i != j for i, j in zip(p, q)) == 1]+[((0, 0, 0), p) for p in cor]; r0 = .22
        R = range(-4, 5); rows = shells([((x, y, z), -1 if x % 2 else 1) for x in R for y in R for z in R if x % 2 == y % 2 == z % 2], .5, 3.)[:5]; lab = ("1", "2/√3", "√(8/3)", "√(11/3)", "2"); fl = ("Q(ω)", "Q(i)", "Q(√−2)", "Q(√−11)", "Q(ω)"); tot = mp.mpf("1.7626747730709883979")
    for p, q in edges: (x0, y0), (x1, y1) = pr(*p), pr(*q); a.plot([x0, x1], [y0, y1], color=FAINT if (0, 0, 0) not in (p, q) or kind == "rocksalt" else GREY, lw=1.2, zorder=1, ls="-" if kind == "rocksalt" or (0, 0, 0) not in (p, q) else (0, (4, 3)))
    for p in sorted(pts, key=lambda v: -v[1]): s = sg(p); x, y = pr(*p); ball(a, x, y, r0*(1-.09*p[1]), RED if s > 0 else BLUE, "+" if s > 0 else "−", z=4-p[1])
    a.add_patch(Circle(pr(0, 0, 0), .32, fill=False, ec=INK, lw=2, zorder=9)); table3(a, [(d, k, s, q, e) for d, q, (N, k, s, e) in zip(lab, fl, rows)], num(-tot, 4), "L-function at s = ½, one field for each distance"); save(f, kind)
def rocksalt4():
    f, a = page(10.4, 5.2); cx, cy = 2.75, 2.6; V = [(x, y, z, w) for x in (0, 1) for y in (0, 1) for z in (0, 1) for w in (0, 1)]
    def pr(v): x, y, z, w = [2*c-1 for c in v]; k = 1.0 if w > 0 else .38; return cx+k*(1.38*x+.5*y), cy+k*(1.38*z+.34*y)
    for p in V:
        for q in V:
            if p < q and sum(i != j for i, j in zip(p, q)) == 1: a.plot(*zip(pr(p), pr(q)), color=GREY if p[3] == q[3] else FAINT, lw=1.3, zorder=1)
    for p in V: s = (-1)**sum(p); ball(a, *pr(p), .2 if p[3] else .165, RED if s > 0 else BLUE, "+" if s > 0 else "−")
    a.add_patch(Circle(pr((0, 0, 0, 0)), .25, fill=False, ec=INK, lw=2, zorder=9)); R = range(-2, 3); rows = shells([((x, y, z, w), (-1)**(x+y+z+w)) for x in R for y in R for z in R for w in R], 1.)[:5]
    e = mp.mpf(10)**-9; near(-8*(1-2**(-e))*(1-2**(1-e))*mp.zeta(1+e)*mp.zeta(e), -4*mp.log(2)); table3(a, [(d, k, s, None, v) for d, (N, k, s, v) in zip(("1", "√2", "√3", "2", "√5"), rows)], "−4 ln 2 = −2.7726", "L-function at s = 1, for the potential 1/r²", fld=False); save(f, "rocksalt4")
def resistors():
    f, a = page(10.4, 5.6); n = 1500; k = 2*pi*(np.arange(n)+.5)/n; X, Y = np.meshgrid(k, k); ds, dt = 4-2*np.cos(X)-2*np.cos(Y), 6-2*np.cos(X)-2*np.cos(Y)-2*np.cos(X+Y)
    val = lambda d, p, q: float(((2-2*np.cos(p*X+q*Y))/d).mean()); near(val(ds, 1, 1), 1/(2*Lchi(X4, 1)), 1e-4) ; near(val(ds, 1, 1), 2/pi, 1e-4); near(val(dt, 2, 0), 8/3-4*sqrt(3)/pi, 1e-4); [near(val(dt, *v), 1/3, 1e-4) for v in ((1, 0), (0, 1), (1, 1))]; near(4*sqrt(3)/pi, 4/(3*Lchi(X3, 1)))
    def grid(cx, cy, u, e2, d, nb, keep):
        P = {(i, j): (cx+u*(i*1+j*e2[0]), cy+u*j*e2[1]) for i in range(-4, 5) for j in range(-4, 5) if keep(i, j)}
        for (i, j), (x0, y0) in P.items():
            for q in nb:
                w = (i+q[0], j+q[1])
                if w in P: x1, y1 = P[w]; t = np.linspace(.36, .64, 9); z = np.array([0, 1, -1, 1, -1, 1, -1, 1, 0])*.05; nx, ny = -(y1-y0)/u, (x1-x0)/u; a.plot(np.r_[x0, x0+(x1-x0)*t+z*nx, x1], np.r_[y0, y0+(y1-y0)*t+z*ny, y1], color=GREY, lw=1, zorder=1)
        for (i, j), (x, y) in P.items():
            r = val(d, i, j) if (i, j) != (0, 0) else 0; top = .86 if d is ds else .55; a.add_patch(Circle((x, y), .235, fc=INK if r == 0 else SEA(.12+.8*(r/top)**2), ec="white", lw=1.3, zorder=3)); text(a, x, y, "0" if r == 0 else f"{r:.2f}"[1:], 10, "white" if r == 0 or r/top > .66 else INK, zorder=4)
        return P
    P = grid(2.6, 3.1, .92, (0, 1), ds, ((1, 0), (0, 1)), lambda i, j: abs(i) <= 2 and abs(j) <= 2); T = grid(7.8, 3.1, 1.05, (-.5, sqrt(3)/2), dt, ((1, 0), (0, 1), (1, 1)), lambda i, j: max(abs(i), abs(j), abs(i-j)) <= 2)
    for p in (P[1, 1], T[2, 0]): a.add_patch(Circle(p, .29, fill=False, ec=RED, lw=2.4, zorder=5))
    text(a, 2.6, .52, "across a diagonal   " r"$1\,/\,2L(1,\chi_{-4})$" f" = {2/pi:.4f}", 12.5); text(a, 7.8, .52, "twice along one direction   " r"$8/3 - 4\,/\,3L(1,\chi_{-3})$" f" = {8/3-4*sqrt(3)/pi:.4f}", 12.5); save(f, "resistors")
def vortex():
    f, a = page(10.4, 5.4)
    for i, (tau, nm, ser, ref) in enumerate(((1j, "square", r"$1+4e^{-\pi}+4e^{-2\pi}+\cdots$", 1.1803405990), (.5+.75**.5*1j, "triangle", r"$1+6e^{-2\pi/\sqrt{3}}+6e^{-2\pi\sqrt{3}}+\cdots$", 1.1595952670))):
        ti = tau.imag; W, H = 4.4, 3.35; s = 3.2/sqrt(1/ti); x = np.linspace(0, s, 420); y = np.linspace(0, s*H/W, 320); U, V = np.meshgrid(x, y); n = np.arange(-9, 10)+.5
        def dens(U, V): v = V/ti; m = np.floor(v); z = U+1j*V-m*tau; v = v-m; return np.exp(-2*pi*ti*v*v)*np.abs(sum((-1)**int(k-.5)*np.exp(1j*pi*tau*k*k+2j*pi*k*z) for k in n))**2
        g = (np.arange(200)+.5)/200; A, B = np.meshgrid(g, g); d = dens(A+B*tau.real, B*ti); beta = (d**2).mean()/d.mean()**2; q = mp.fsum(mp.e**(-mp.pi*abs(m*1+k*tau)**2/ti) for m in range(-9, 10) for k in range(-9, 10)); near(beta, q); near(q, ref, 1e-9)
        x0 = .5+i*5; im = a.imshow(dens(U, V)/d.max(), extent=(x0, x0+W, 1.6, 1.6+H), origin="lower", cmap=SEA, vmin=0, vmax=1, aspect="auto", rasterized=True); text(a, x0+W/2, 5.18, nm, 13.5); text(a, x0+W/2-.75, .95, ser+"  =", 15); text(a, x0+W-.45, .95, num(q, 4, False), 17, weight="bold")
    text(a, 5.2, .32, "partition function of the pattern of vortices at t = 1; the smaller one wins", 12, SOFT); a.set_xlim(0, 10.4); a.set_ylim(0, 5.4); save(f, "vortex")
def flow():
    f, a = page(10.4, 4.8); cx, cy = 2.15, 2.55; ph = lambda x, y, z: (cx+1.12*x+.5*y, cy+1.12*z+.33*y); lam = mp.mpf("2.8372974794806194767"); c = lam*(3/(4*mp.pi))**(mp.mpf(1)/3); near(c, 1.7601, 1e-4)
    for y in (1, 0, -1):
        for x in (-1, 0, 1):
            for z in (-1, 0, 1): X, Y = ph(x, y, z); a.annotate("", (X, Y-.46), (X, Y-.1), arrowprops=dict(arrowstyle="-|>", color=INK if y < 0 else GREY, lw=1.3), zorder=3-y); a.add_patch(Circle((X, Y), .15-.02*y, fc=BLUE if y < 0 else SEA(.35-.12*y), ec="white", lw=1, zorder=3.2-y))
    b = f.add_axes([.47, .17, .50, .66]); p = np.geomspace(1e-6, 2e-3, 200); b.semilogx(p, 100*(1-float(c)*p**(1/3)), color=BLUE, lw=3); bare(b); b.minorticks_off(); b.set_xlim(1e-6, 2e-3); b.set_ylim(75, 100.5); b.set_yticks([80, 90, 100]); b.set_yticklabels(["80%", "90%", "100%"]); b.set_xticks([1e-6, 1e-3]); b.set_xticklabels(["one part in\na million", "one part in\na thousand"]); b.axhline(100, color=GREY, lw=1.2, ls=(0, (5, 4)))
    for q, o in ((1e-6, (12, -20)), (1e-3, (-12, -16))): v = 100*(1-float(c)*q**(1/3)); b.plot(q, v, "o", ms=10, mfc="white", mec=INK, mew=1.6, clip_on=False, zorder=5); b.annotate(f"{v:.1f}%", (q, v), o, textcoords="offset points", fontsize=14, weight="bold", ha="left" if q < 1e-5 else "right")
    b.set_title("falling speed, against one sphere alone", fontsize=12.5, color=SOFT, loc="left", pad=10); b.text(1.6e-6, 84, "≈ 1 − 1.7601 φ$^{1/3}$\nφ: share of the volume", fontsize=12.5, color=SOFT, va="center"); save(f, "flow")

# ---- crystals
def lattice_green(E, n=512): k = 2*pi*np.arange(n)/n; X, Y = np.meshgrid(k, k); return np.fft.ifft2(1/(E-2*np.cos(X)-2*np.cos(Y))).real
def electron():
    dos = lambda E: ellipk(1-E*E/16)/(2*pi**2); res = lambda E: 2*ellipk(16/E**2)/(pi*E); G = lattice_green(5.); near(G[0, 0], res(5.)); near(res(5.), .2540498400); near(dos(1.), .1419107581); f, a = page(10.4, 4.9); cx, cy, u = 2.35, 2.65, .62
    for i in range(-3, 4):
        a.plot([cx-3.3*u, cx+3.3*u], [cy+i*u]*2, color=FAINT, lw=1, zorder=0); a.plot([cx+i*u]*2, [cy-3.3*u, cy+3.3*u], color=FAINT, lw=1, zorder=0)
        for j in range(-3, 4): a.add_patch(Circle((cx+i*u, cy+j*u), .34*sqrt(G[i, j]/G[0, 0]), fc=RED, ec="white", lw=.8, zorder=2))
    text(a, cx, .35, "outside the band the wave dies out", 12)
    b = f.add_axes([.50, .16, .47, .70]); E = np.linspace(-3.9999, 3.9999, 1201); E = E[np.abs(E) > 1e-4]; b.fill_between(E, 0, dos(np.abs(E)), color=BLUE, alpha=.85, lw=0); E2 = np.linspace(4.0005, 7, 500); b.plot(E2, res(E2), color=RED, lw=3); b.plot(-E2, res(E2), color=RED, lw=3, alpha=.35); bare(b); b.set_xlim(-6.6, 6.9); b.set_ylim(0, .52); b.set_yticks([]); b.set_xticks([-4, 0, 1, 4, 5]); b.set_xlabel("energy", fontsize=12, color=SOFT)
    for x, y, s, o, h, c in ((1, dos(1.), "0.1419", (10, 10), "left", INK), (5, res(5.), "0.2540", (10, 8), "left", INK)): b.plot(x, y, "o", ms=10, mfc="white", mec=INK, mew=1.6, zorder=5); b.annotate(s, (x, y), o, textcoords="offset points", fontsize=13.5, weight="bold", ha=h, color=c)
    b.text(-2, .045, "states", color="white", fontsize=13, ha="center"); b.text(6.75, .40, "response", color=INK, fontsize=13, ha="right"); b.set_title(r"$4L(1)/\pi^2$ at 1,  $L(1)/2\pi$ with the twist at 5", fontsize=13, color=SOFT, loc="left", pad=10); save(f, "electron")
def graphene():
    f, a = page(10.4, 4.9); n = 1200; k = 2*pi*(np.arange(n)+.5)/n; X, Y = np.meshgrid(k, k); v = float(np.log(np.abs(1+np.exp(1j*X)+np.exp(1j*Y))).mean()); ref = 3*mp.sqrt(3)*Lchi(X3, 2)/(4*mp.pi); near(v, ref, 1e-4); near(ref, .3230659472, 1e-9); u = .52; A, B = [], []
    clip = Rectangle((.35, .55), 4.3, 3.95, transform=a.transData)
    for i in range(-8, 9):
        for j in range(-8, 9):
            x, y = 2.5+u*sqrt(3)*(i+j/2), 2.5+u*1.5*j; A.append((x, y)); B.append((x, y+u))
            for q in ((x, y+u), (x+u*sqrt(3)/2, y-u/2), (x-u*sqrt(3)/2, y-u/2)): a.plot([x, q[0]], [y, q[1]], color=GREY, lw=1.6, zorder=1)[0].set_clip_path(clip)
    for S, c in ((A, INK), (B, "white")):
        for x, y in S: p = Circle((x, y), .12, fc=c, ec=INK, lw=1.5, zorder=3); a.add_patch(p); p.set_clip_path(clip)
    b = f.add_axes([.52, .10, .33, .82]); K = 4*pi/3; g = np.linspace(-1.42*K, 1.42*K, 500); U, V = np.meshgrid(g, g); E = np.abs(1+np.exp(1j*(U/2+V*sqrt(3)/2))+np.exp(1j*(-U/2+V*sqrt(3)/2))); b.imshow(E, extent=(g[0], g[-1])*2, origin="lower", cmap=SEA, rasterized=True); b.axis("off"); b.add_patch(Polygon([(K*cos(i*pi/3), K*sin(i*pi/3)) for i in range(6)], fc="none", ec=INK, lw=1.3)); 
    for i in range(6):
        x, y = K*cos(i*pi/3), K*sin(i*pi/3); near(abs(1+np.exp(1j*(x/2+y*sqrt(3)/2))+np.exp(1j*(-x/2+y*sqrt(3)/2))), 0); b.plot(x, y, "o" if i % 2 else "s", ms=11, mfc="white", mec=INK, mew=1.6); b.text(x*1.21, y*1.21, "ω" if i % 2 else "ω²", fontsize=14, ha="center", va="center", color=INK)
    b.text(0, 0, "energy 3", color="white", fontsize=12.5, ha="center", va="center"); text(a, 9.62, 3.0, "energy 0\nat ω and ω²", 12); text(a, 9.62, 1.75, "average\nof log E", 12, SOFT); text(a, 9.62, 1.2, "0.3231", 16, weight="bold"); save(f, "graphene")
def magnetic():
    f, a = page(10.4, 5.6); b = f.add_axes([.09, .13, .60, .80]); seg = []
    for q in range(1, 42):
        for p in range(0, q+1):
            if gcd(p, q) != 1: continue
            ev = []
            for kx in (0, pi/q):
                for ky in (0, pi/q):
                    M = np.diag(2*np.cos(2*pi*p*np.arange(q)/q+kx)).astype(complex)
                    for j in range(q): M[j, (j+1) % q] += np.exp(1j*ky); M[(j+1) % q, j] += np.exp(-1j*ky)
                    ev.append(np.linalg.eigvalsh(M))
            lo, hi = np.min(ev, 0), np.max(ev, 0); seg += [((p/q, l), (p/q, h)) for l, h in zip(lo, hi)]
            if (p, q) == (1, 2): near(hi[1], sqrt(8)); near(lo[1], 0, 1e-6)
    b.add_collection(LineCollection([s for s in seg if abs(s[0][0]-.5) > 1e-9], colors=BLUE, lw=2.1, rasterized=True)); b.add_collection(LineCollection([s for s in seg if abs(s[0][0]-.5) < 1e-9], colors=RED, lw=4)); b.set_xlim(-.02, 1.02); b.set_ylim(-4.2, 5.5); bare(b); b.set_xticks([0, .5, 1]); b.set_xticklabels(["no field", "half a unit", "one unit"]); b.set_yticks([-4, 0, 3, 4, 5]); b.set_ylabel("energy", fontsize=12, color=SOFT)
    r5 = lattice_green(5.)[0, 0]; m = 512; k = 2*pi*np.arange(m)/m; X, Y = np.meshgrid(k, k); r3 = (3/(9-(4*np.cos(X)**2+4*np.cos(Y)**2))).mean(); near(r3, 3*r5); near(r3, .7621495201)
    b.plot([0, .5], [5, 3], color=INK, lw=1.2, ls=(0, (4, 3))); 
    for x, y in ((0, 5), (.5, 3)): b.plot(x, y, "o", ms=10, mfc="white", mec=INK, mew=1.6, zorder=5, clip_on=False)
    b.annotate("0.2540", (0, 5), (14, 3), textcoords="offset points", fontsize=13.5, weight="bold"); b.annotate("0.7621", (.5, 3), (12, 6), textcoords="offset points", fontsize=13.5, weight="bold", bbox=dict(fc="white", ec="none", pad=1.5))
    text(a, 8.75, 4.2, "half a unit of field", 13); text(a, 8.75, 3.72, r"$E \;\to\; E^2 - 4$", 18); text(a, 8.75, 2.75, "energy 3 acts\nas energy 5", 13); text(a, 8.75, 1.9, "0.7621 = 3 × 0.2540", 13.5, weight="bold"); text(a, 8.75, 1.4, "the same L-function", 12, SOFT); save(f, "magnetic")
def cubic():
    f, a = page(10.4, 8.6); near(3*mp.sqrt(6)/mp.pi, 2.339, 1e-3)
    def green(steps, n=160):                                    # visits to the start, from the walk itself: two grids and the 1/n law
        def g(n): k = 2*pi*(np.arange(n)+.5)/n; X, Y, Z = np.meshgrid(k, k, k); return float((1/(1-sum(np.cos(s[0]*X+s[1]*Y+s[2]*Z) for s in steps)/len(steps))).mean())
        return 2*g(n)-g(n//2)
    sets = (("simple", 6, 1.5163860592, [(1, 0, 0), (0, 1, 0), (0, 0, 1)], "24.3.h.a", "Q(√−6)"), ("body-centred", 8, 1.3932039297, [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)], "16.3.c.a", "Q(i)"), ("face-centred", 12, 1.3446611832, [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0), (0, 1, -1), (1, 0, -1)], "12.3.c.a", "Q(ω)"))
    for i, (nm, z, u, st, form, fl) in enumerate(sets):
        if nm != "body-centred": near(green(st), u, 2e-3)
        cx, cy = 1.85+3.35*i, 6.55; pr = lambda x, y, zz: (cx+.86*x+.38*y, cy+.86*zz+.26*y); C = [(x, y, w) for x in (-1, 1) for y in (-1, 1) for w in (-1, 1)]
        if nm == "simple": pts = [(x, y, w) for x in (-1, 0, 1) for y in (-1, 0, 1) for w in (-1, 0, 1)]; nb = [p for p in pts if sum(map(abs, p)) == 1]
        elif nm == "body-centred": pts = C+[(0, 0, 0)]; nb = C
        else: pts = [(x, y, w) for x in (-1, 0, 1) for y in (-1, 0, 1) for w in (-1, 0, 1) if (x+y+w) % 2 == 0]; nb = [p for p in pts if sum(map(abs, p)) == 2]
        assert len(nb) == z
        for p in C:
            for q in C:
                if p < q and sum(s != t for s, t in zip(p, q)) == 1: a.plot(*zip(pr(*p), pr(*q)), color=FAINT, lw=1.1, zorder=0)
        for p in nb: a.plot(*zip(pr(0, 0, 0), pr(*p)), color=RED, lw=1.5, zorder=2)
        for p in sorted(pts, key=lambda v: -v[1]): on = p in nb; a.add_patch(Circle(pr(*p), .15 if p == (0, 0, 0) else .10-.012*p[1], fc=RED if p == (0, 0, 0) else BLUE if on else "#c8d3df", ec="white", lw=1, zorder=5 if p == (0, 0, 0) else 3-p[1]))
        text(a, cx, 8.3, f"{nm}, {z} neighbours", 13.5); text(a, cx, 4.72, f"{u:.4f}", 18, weight="bold"); text(a, cx, 4.22, f"{z}/(−D²) at its own source", 12); text(a, cx, 3.8, f"{fl},  {form}  at s = 1", 11.5, SOFT); whole(f.add_axes([(cx-1.5)/10.4, .5/8.6, 3/10.4, 3/8.6]), {"Q(√−6)": -6, "Q(i)": -1, "Q(ω)": -3}[fl], R=5.6, ms=6)
    key(a, 10.4, .2, n=12); a.set_xlim(0, 10.4); a.set_ylim(0, 8.6); save(f, "cubic")

# ---- quantum states and groups
def ring_a():
    f, a = page(10.4, 5.0); s = mp.zeta(2, mp.mpf(1)/5)+mp.zeta(2, mp.mpf(4)/5); near(s, 12*mp.zeta(2)+mp.mpf(25)/2*Lchi([0, 1, -1, -1, 1], 2)); near(s, 28.5668513429, 1e-9); cx, cy = 1.95, 2.75; ph = np.linspace(0, 2*pi, 200); a.plot(cx+1.15*np.cos(ph), cy+1.15*np.sin(ph), color=GREY, lw=5, zorder=1); w = np.linspace(pi/2, pi/2-2*pi/5, 60); a.plot(cx+1.15*np.cos(w), cy+1.15*np.sin(w), color=RED, lw=6, zorder=2); a.add_patch(Circle((cx, cy+1.15), .17, fc=INK, ec="white", lw=1.5, zorder=4)); text(a, cx, cy, "one lap adds\n1/5 of a turn", 12.5); text(a, cx, .75, r"$\sum\, 1/E$" f" = {float(s):.4f}", 15)
    b = f.add_axes([.44, .12, .54, .76]); b.set_xlim(0, 9.4); b.set_ylim(-.25, 6.4); bare(b); b.set_xticks([]); b.set_yticks([0, 1, 4]); b.set_ylabel("energy", fontsize=12, color=SOFT)
    for x0, A, c, nm, chi in ((.4, 0, GREY, "A = 0", "0"), (3.5, 1, RED, "A = 1/5", "+1"), (6.6, 2, BLUE, "A = 2/5", "−1")):
        for k in range(-3, 4):
            n = abs(5*k+A); y = (n/5)**2
            if y > 6: continue
            assert [0, 1, -1, -1, 1][n % 5] == {"0": 0, "+1": 1, "−1": -1}[chi]; two = A == 0 and k; b.plot([x0+(1.05 if two and k > 0 else 0), x0+(.95 if two and k < 0 else 2)], [y, y], color=c, lw=3.4, solid_capstyle="butt"); 
            if A: b.text(x0+2.12, y+{2: -.11, 3: .09}.get(n, 0), f"({n}/5)²", fontsize=11, va="center", color=INK)
        b.text(x0+1, 6.75, nm, fontsize=13.5, ha="center", color=INK, clip_on=False); b.text(x0+1, 6.32, f"χ₅ = {chi}", fontsize=12, ha="center", color=SOFT, clip_on=False)
    save(f, "ring_a")
def molecule():
    B = 85.3; j = np.arange(0, 40)
    def para(T): w = (2*j+1)*np.exp(-j*(j+1)*B/T); Z, H = w.sum(), (w*(-1.)**j).sum(); return (Z+H)/2/(2*Z-H)
    for T, v in ((20, 99.82), (77, 50.62), (300, 25.07)): near(100*para(T), v, 6e-3)
    f, a = page(10.4, 4.6); cx, cy = 1.75, 2.75; a.plot([cx-.75, cx+.75], [cy, cy], color=GREY, lw=7, zorder=1); T = np.linspace(8, 320, 500); p = np.array([para(x) for x in T])*100
    for x, s in ((-.8, "1"), (.8, "2")): a.add_patch(Circle((cx+x, cy), .38, fc="white", ec=INK, lw=2, zorder=3)); text(a, cx+x, cy, s, 15, zorder=4)
    for y, x0, x1 in ((.5, -.7, .7), (-.5, .7, -.7)): a.annotate("", (cx+x1, cy+y), (cx+x0, cy+y), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.6, connectionstyle="arc3,rad=-.45"))
    text(a, cx, 1.15, "a half turn swaps\nthe two protons", 12.5); b = f.add_axes([.42, .15, .55, .68]); b.fill_between(T, 0, p, color=RED, alpha=.85, lw=0); b.fill_between(T, p, 100, color=BLUE, alpha=.85, lw=0); b.plot(T, p, color="white", lw=2.5); b.set_xlim(8, 320); b.set_ylim(0, 100); bare(b)
    for x, m in ((20, 99.81), (77, 50.47), (300, 25.06)): b.plot(x, m, "o", ms=9, mfc="white", mec=INK, mew=1.6, zorder=5, clip_on=False); b.annotate(f"{m:.1f}%", (x, m), {20: (9, 7), 77: (11, 9), 300: (-8, 9)}[x], textcoords="offset points", ha="right" if x == 300 else "left", fontsize=12.5, color=INK if x == 20 else "white", weight="bold")
    b.text(150, 13, "unchanged by the half turn", ha="center", va="center", color="white", fontsize=13); b.text(205, 66, "changes sign", ha="center", va="center", color="white", fontsize=13); b.set_xticks([20, 77, 300]); b.set_xticklabels(["20 K", "77 K", "300 K"]); b.set_yticks([0, 25, 50, 100]); b.set_yticklabels(["0", "25%", "50%", "100%"]); b.set_title("hydrogen gas: share of molecules (dots: published)", fontsize=12.5, color=SOFT, loc="left", pad=26); save(f, "molecule")
def su3():
    f, a = page(10.4, 5.4); ox, oy, u = .55, .55, .82; pt = lambda x, y: (ox+u*(x+y/2), oy+u*y*sqrt(3)/2); names = {(1, 1): "vacuum", (2, 1): "quark", (2, 2): "gluon"}
    a.plot(*zip(pt(0, 0), pt(6.1, 0)), color=INK, lw=1.4); a.plot(*zip(pt(0, 0), pt(0, 6.1)), color=INK, lw=1.4); w = np.linspace(0, pi/3, 80)
    for N in (3, 7, 12, 13, 19, 21): a.plot(ox+u*sqrt(N)*np.cos(w), oy+u*sqrt(N)*np.sin(w), color=FAINT, lw=1, zorder=0)
    for x in range(1, 6):
        for y in range(1, 6):
            if x*x+x*y+y*y > 28: continue
            hot = (x, y) in names or (y, x) == (2, 1); X, Y = pt(x, y); a.add_patch(Circle((X, Y), .235, fc=RED if hot else BLUE, ec="white", lw=1.2, zorder=3)); text(a, X, Y, x*y*(x+y)//2, 11.5, "white", weight="bold", zorder=4)
    text(a, 2.9, 5.2, "each state, by its dimension", 12, SOFT); xs = (6.65, 7.95, 9.45)
    for x, h in zip(xs, ("state", "a² + ab + b²", "above the vacuum")): text(a, x, 4.72, h, 12, SOFT)
    for i, (nm, (x, y), d) in enumerate((("vacuum", (1, 1), "0"), ("quark, 3", (2, 1), "4/3"), ("gluon, 8", (2, 2), "3"), ("10", (4, 1), "6"))):
        yy = 4.15-i*.55; N = x*x+x*y+y*y; near(N/3-1, eval(d)); text(a, xs[0], yy, nm, 13.5); text(a, xs[1], yy, N, 14); text(a, xs[2], yy, d, 14)
    a.plot([6.1, 10.1], [1.95, 1.95], color=INK, lw=1); text(a, 8.1, 1.5, "3, 7, 12, 13, 19, 21, …", 15.5, weight="bold"); text(a, 8.1, 1.0, "the notes of the triangular drum", 13); a.set_xlim(0, 10.4); a.set_ylim(0, 5.4); save(f, "su3")

# ---- gravity
def orbit():
    u1, u2 = 1/13, 1/5; u3 = .5-u1-u2; s = np.linspace(0, pi/2, 4001); g = lambda s: 2/np.sqrt(2*(u3-(u1+(u2-u1)*np.sin(s)**2))); ps = np.r_[0, np.cumsum((g(s[1:])+g(s[:-1]))/2*np.diff(s))]; near(2*ps[-1]-2*pi, 11.2167880005, 1e-5); half = 1/(u1+(u2-u1)*np.sin(s)**2); lap = 2*ps[-1]
    r = np.r_[half, half[::-1]]; ph = np.r_[ps, lap-ps[::-1]]; f, a = page(10.4, 5.4); cx, cy, k = 3.15, 2.6, .165; at = lambda r, p: (cx+k*r*np.cos(pi/2-p), cy+k*r*np.sin(pi/2-p))
    for R in (5, 13): a.add_patch(Circle((cx, cy), k*R, fill=False, ec=GREY, lw=1, ls=(0, (4, 3))))
    a.plot(*at(r, ph), color=BLUE, lw=2.6, zorder=3); a.plot(*at(r, ph+lap), color=BLUE, lw=1.4, alpha=.3, zorder=2); a.add_patch(Circle((cx, cy), k*2, fc=INK, zorder=4))
    for p, s_, o in ((0, "start", 0), (lap, "first\nreturn", 0)): x, y = at(13, p); a.add_patch(Circle((x, y), .1, fc=RED, ec="white", lw=1.4, zorder=6)); X, Y = at(14.4, p); text(a, X-(.02 if p else 0), Y, s_, 12, h="right" if p else "center")
    text(a, 6.3, 4.35, "by Newton's law", 13, SOFT, "left"); text(a, 6.3, 3.9, "1 turn", 17, h="left"); text(a, 6.3, 3.0, "by Einstein's, near a black hole", 13, SOFT, "left"); text(a, 6.3, 2.55, f"{lap/2/pi:.3f} turns", 20, h="left", weight="bold"); text(a, 6.3, 1.65, r"$2\sqrt{65}\,L(57.c,\,1)\;=\;2\pi+11.2168$", 15, h="left"); text(a, 6.3, 1.05, "from 13M in to 5M and back", 12, SOFT, "left"); a.set_xlim(0, 10.4); a.set_ylim(0, 5.4); save(f, "orbit")
def universe():
    O, H = .3153, 67.36; L = mp.quad(lambda u: 1/mp.sqrt(u**3+1), [0, 1, 10, mp.inf])/4; ever = 4*L*mp.mpf(O)**(-mp.mpf(1)/3)*(1-mp.mpf(O))**(-mp.mpf(1)/6); I = lambda z: mp.quad(lambda u: 1/mp.sqrt(O*u**3+1-O), [z, 2, 10, 1000, mp.inf]); near(ever, I(0), 1e-8); from cypari import pari; near(str(pari("lfun(ellinit([0,0,0,0,1]),1)")).replace(" E", "e"), L)
    hub = 299792.458/H*3.2615638e-3; tH = 977.7922/H; now = float(I(1))*hub; tot = float(ever)*hub; size = lambda t: (O/(1-O))**(1/3)*np.sinh(1.5*sqrt(1-O)*t/tH)**(2/3); age = tH*2/3/sqrt(1-O)*np.arcsinh(sqrt((1-O)/O)); near(age, 13.80, .02)
    f, a = page(10.4, 4.8); b = f.add_axes([.07, .17, .42, .70]); t = np.linspace(0, 30, 400); b.plot(t, size(t), color=BLUE, lw=3); b.set_xlim(0, 30); b.set_ylim(0, 2.9); bare(b); b.plot(age, 1, "o", ms=10, mfc="white", mec=INK, mew=1.6, zorder=5); b.annotate(f"today, {age:.1f}", (age, 1), (10, -14), textcoords="offset points", fontsize=13.5, weight="bold"); b.set_xticks([0, 10, 20, 30]); b.set_yticks([0, 1, 2]); b.set_xlabel("billion years since the big bang", fontsize=12, color=SOFT); b.set_title("size of the universe", fontsize=12.5, color=SOFT, loc="left", pad=8)
    x0, w = 5.75, 4.3; q = w*now/tot; text(a, x0, 3.95, "how far light can travel, in today's distances", 13, h="left"); a.add_patch(Rectangle((x0, 2.75), q-.02, .62, fc=RED)); a.add_patch(Rectangle((x0+q+.02, 2.75), w-q-.02, .62, fc=BLUE)); text(a, x0+q/2, 3.06, "since the big bang", 12, "white"); text(a, x0+q/2, 2.45, f"{now:.0f}", 14); text(a, x0+q+(w-q)/2, 3.06, "still to come", 11, "white"); text(a, x0+q+(w-q)/2, 2.45, f"{tot-now:.0f}", 14); text(a, x0+w, 1.85, f"{tot:.0f} billion light years", 17, h="right", weight="bold"); text(a, x0+w, 1.15, r"$4L(36.a,\,1)\;\Omega_m^{-1/3}\,\Omega_\Lambda^{-1/6}$" f"  = {float(ever):.3f} c/H₀", 13.5, SOFT, "right"); save(f, "universe")

ALL = dict(ring=ring, drum_square=lambda: drum("drum_square"), drum_triangle=lambda: drum("drum_triangle"), heat=heat, charges=charges, rocksalt=lambda: solid("rocksalt"), caesium=lambda: solid("caesium"), rocksalt4=rocksalt4, resistors=resistors, vortex=vortex, flow=flow, electron=electron, graphene=graphene, magnetic=magnetic, cubic=cubic, ring_a=ring_a, molecule=molecule, su3=su3, orbit=orbit, universe=universe, fields=fields)
if __name__ == "__main__":
    for n in sys.argv[1:] or ALL: ALL[n](); print(n, "done", flush=True)
