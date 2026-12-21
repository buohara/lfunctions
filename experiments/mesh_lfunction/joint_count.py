"""The electron and the photon counted together: the smallest cell on which the photon value can vary.

Where the equation comes from. In flux_plane.py the photon value q on the plane of steps 1 and 2 is fixed. Here
it is a variable. On a cell of two sites A and B along step 1, the photon field has one free value g: the faces
between the two sites carry g and 1/g (their product is 1 on a closed cell). In the gauge where step 1 carries
no phase, step 2 picks up the phase y at A and y g at B, and the electron's steps in the plane are the 2-by-2 array

    H = [ y + 1/y         x + 1/x      ]
        [ x + 1/x     y g + 1/(y g)    ]

The photon's own term is the sum of its two face values, g + 1/g, with a strength c. With u3, u4 the two
remaining steps of the 4D mesh, the joint equation is

    det( M - c (g + 1/g) - u3 - u4 - H ) = 0          in the five variables x, y, g, X3, X4.

Checks. g = 1 (no field): the determinant is (E - u_y)^2 - u_x^2, the plain plane E = u_y + u_x or u_y - u_x.
g = -1: it is E^2 - u_y^2 - u_x^2, the plane with q = -1 of flux_plane.py (E^2 - 4 = w1 + w2).

The step that makes the count possible. With y' = y g the equation has the variables x, y, y' and no g:
g + 1/g = y'/y + y/y'. It is then the equation of a net with two vertices in the cell, in which A steps along
direction 1 (y), B steps along direction 2 (y'), A and B are joined along direction 3 (x), and both step along
the diagonal 2 - 1 with strength c. The photon value has become one more direction of a net.

What is measured: the walk numbers of this net (with the code of rcsr_scan.py), its recurrence and special
values for c = 0, 1, 2, the comparison with the net cds of the RCSR at c = 0, and the same for the full system
with the steps 3 and 4. The comparison is the system in which the electron does not feel g: the plain mesh of
steps x, y, X3, X4 with one further step g of strength c.

The special values as functions of c (the command `special`). With s = y + 1/y, r = y' + 1/y' and
d = y'/y + y/y' the three numbers satisfy  s^2 + r^2 + d^2 - s r d = 4  (the Cayley cubic surface), and the
equation is  (E - s)(E - r) = u_x^2  with  E = M - c d  on that surface. A special value of M is a value where
this has a singular point. At such a point u_x^2 = t is 4 or 0, and the conditions of Lagrange on the cubic give

    the four corners of the cubic (y, y' = 1 or -1)    M = 2c + 4, 2c, 2c - 4, -2c + 2 sqrt 2, -2c - 2 sqrt 2  (t = 4)
                                                       M = 2c + 2, 2c - 2, -2c + 2, -2c - 2                    (t = 0)
    a point with s = r = -1/(2c), d = s^2 - 2          M = -2c - 1/(4c) + 2, + 0, - 2
    points with s different from r                     M = c (2 - v) - 8/(c v^2),  c^2 v^3 (v + 4) = 16

The last two lines exist for c different from 0 alone. They lie on the real cell (|s|, |r|, |d| at most 2) from
c = 1/4 on for the second line, and for c between sqrt(2)/8 and (1 + sqrt 5)/8 for the third: at these three
strengths a new level is born from a corner, or two levels merge. Limit: at c = 0 the first two lines give
M^2 = 16, 0, 8, 4, the special values of the net cds measured by its recurrence.

Run:  python3 joint_count.py          (about 10 minutes)
      python3 joint_count.py special  (about 5 minutes: the checks of the formulas, the fields, the cards)
"""
import json
import os
import sys
from math import comb

import mpmath as mp
import numpy as np

import flux_plane as fp
import rcsr_scan as sc

HERE = os.path.dirname(os.path.abspath(__file__))


def net(c):
    """the edges (from, to, shift) of the net of the plane electron with the photon value, coordinates (y, y', x)"""
    e = []
    for s in (1, -1):
        e.append((0, 0, (s, 0, 0)))                         # A steps along y
        e.append((1, 1, (0, s, 0)))                         # B steps along y'
        e.append((0, 1, (0, 0, s)))                         # A to B along x
        e.append((1, 0, (0, 0, s)))
        for _ in range(c):                                  # the photon's own term, on both vertices
            e.append((0, 0, (-s, s, 0)))
            e.append((1, 1, (-s, s, 0)))
    return e


def free_net(c):
    """the comparison: the electron does not feel g; one vertex, steps y, x and the photon step g of strength c"""
    e = []
    for s in (1, -1):
        e.append((0, 0, (s, 0, 0)))
        e.append((0, 0, (0, 0, s)))
        for _ in range(c):
            e.append((0, 0, (0, s, 0)))
    return e


def brute(c, p, M):
    """the number of (x, y, g) modulo p with det(M - c (g + 1/g) - H) = 0, by enumeration"""
    inv = [0] + [pow(a, -1, p) for a in range(1, p)]
    n = 0
    for x in range(1, p):
        ux = x + inv[x]
        for y in range(1, p):
            uy = y + inv[y]
            for g in range(1, p):
                yg = y * g % p
                E = M - c * (g + inv[g])
                n += ((E - uy) * (E - yg - inv[yg]) - ux * ux) % p == 0
    return n


def brute_net(edges, n, p, M):
    """the same count from the net: det(M - H(X)) = 0 over the three step factors"""
    inv = [0] + [pow(a, -1, p) for a in range(1, p)]
    total = 0
    for X in np.ndindex(p - 1, p - 1, p - 1):
        X = [v + 1 for v in X]
        H = [[0] * n for _ in range(n)]
        for i, j, s in edges:
            t = 1
            for v, k in zip(X, s):
                t = t * (v if k == 1 else inv[v] if k == -1 else 1) % p
            H[i][j] = (H[i][j] + t) % p
        if n == 1:
            total += (M - H[0][0]) % p == 0
        else:
            total += ((M - H[0][0]) * (M - H[1][1]) - H[0][1] * H[1][0]) % p == 0
    return total


def walks(edges, n, J):
    return sc.closed_walks(n, edges, list(range(n)), J)


def with_two_steps(a):
    """the walk numbers with the two further steps u3 + u4 of the 4D mesh"""
    K = len(a) - 1
    square = [comb(m, m // 2) ** 2 if m % 2 == 0 else 0 for m in range(K + 1)]
    return [sum(comb(k, j) * a[j] * square[k - j] for j in range(k + 1)) for k in range(K + 1)]


def describe(name, a, even, long=1200):
    """the recurrence of the walk numbers a (all of them, or the even ones), its order and special values"""
    b = a[::2] if even else a
    rec = sc.find_recurrence(b, top=14)
    out = dict(walks=[str(x) for x in a[:9]], even=even)
    if not rec:
        print(f"   {name}: no recurrence within {len(b)} walk numbers")
        out["recurrence"] = None
        return out, None
    q = sc.operator(rec)
    sing, true = sc.special_points(q)
    vals = []
    for s, f in true:
        if f is not None:
            vals.append(str(f))
        else:
            vals.append(mp.nstr(s.real, 10) + ("" if abs(s.imag) < 1e-15 else " + " + mp.nstr(s.imag, 6) + " i"))
    out.update(recurrence=dict(shifts=len(rec) - 1, order=len(rec[0]) - 1), special=vals)
    print(f"   {name}: {len(rec) - 1} shifts, order {len(rec[0]) - 1}; special values of "
          f"{'M^2' if even else 'M'}: {', '.join(vals)}", flush=True)
    return out, rec


def main():
    mp.mp.dps = sc.DPS
    result = {}
    print("checks: the count of the equation against the count of the net, by enumeration")
    ok = tried = 0
    for c in (0, 1, 2):
        for p in (5, 7):
            for M in range(p):
                tried += 1
                ok += brute(c, p, M) == brute_net(net(c), 2, p, M)
    print(f"   equal at {ok} of {tried} cases (c = 0, 1, 2; p = 5, 7; every M)")
    result["checks"] = [ok, tried]

    cds = next((i for i in json.load(open(os.path.join(HERE, "rcsr_scan.json"))) if i["net"] == "cds"), None)
    for c in (0, 1, 2):
        print(f"c = {c}")
        a = walks(net(c), 2, 100)
        f = walks(free_net(c), 1, 100)
        even = not any(a[1::2])
        if c == 0 and cds:
            same = [str(x) for x in a[:13]] == cds["walks"]
            print(f"   the walk numbers are those of the net cds of the RCSR: {same}  ({a[:7]})")
            result["cds"] = same
        r = {}
        r["plane, joint"], rec = describe("the plane with the photon value, joint", [x // 2 for x in a], even)
        r["plane, free"], _ = describe("the plane with a photon step that the electron does not feel", f,
                                       not any(f[1::2]))
        # the full system: the walk numbers continued by the recurrence, then the two further steps
        if rec:
            b = [x // 2 for x in a]
            long = sc.extend(rec, b[::2] if even else b, 700)
            if even:
                full = [0] * (2 * len(long))
                full[::2] = long
                long = full
            four = with_two_steps(long)
            seq = four[::2] if not any(four[1::2]) else four
            shape = fp.modular_shape(seq, top_cols=330, extra=40)
            r["mesh, joint"] = dict(walks=[str(x) for x in four[:7]], shape=shape)
            print(f"   the 4D mesh with the photon value, joint: walks {four[:7]}; smallest recurrence modulo a "
                  f"prime (shifts, order): {shape}", flush=True)
        ff = with_two_steps(f)
        r["mesh, free"], _ = describe("the 4D mesh with a photon step that the electron does not feel", ff,
                                      not any(ff[1::2]))
        result[f"c = {c}"] = r
    json.dump(result, open(os.path.join(HERE, "joint_count.json"), "w"), indent=1)


# ---------------------------------------------------------------- the special values as functions of c

THRESHOLDS = {"sqrt(2)/8": 2 ** 0.5 / 8, "1/4": 0.25, "(1 + sqrt 5)/8": (1 + 5 ** 0.5) / 8}


def special_values(c):
    """the special values of the plane joint system at strength c, by kind (complex numbers)"""
    r2 = 2 * 2 ** 0.5
    out = {"corner": [2 * c + 4, 2 * c, 2 * c - 4, -2 * c + r2, -2 * c - r2, 2 * c + 2, 2 * c - 2, -2 * c + 2, -2 * c - 2]}
    if c:
        out["new, s = r"] = [-2 * c - 1 / (4 * c) + a for a in (2, 0, -2)]
        out["new, s not r"] = [c * (2 - v) - 8 / (c * v * v) for v in np.roots([c * c, 4 * c * c, 0, 0, -16])]
    return out


def newton_values(c, starts=6000, seed=1):
    """the special values found directly: Newton's method on F = F_x = F_y = F_z = 0 from random complex starts"""
    import sympy as sp
    x, y, z, M = sp.symbols("x y z M")
    E = M - c * (z / y + y / z)
    F = (E - y - 1 / y) * (E - z - 1 / z) - (x + 1 / x) ** 2
    eqs = [F, sp.diff(F, x), sp.diff(F, y), sp.diff(F, z)]
    f = sp.lambdify((x, y, z, M), eqs, "numpy")
    J = sp.lambdify((x, y, z, M), sp.Matrix(eqs).jacobian([x, y, z, M]), "numpy")
    rng = np.random.default_rng(seed)
    found = []
    np.seterr(all="ignore")
    for _ in range(starts):
        v = rng.normal(size=4) + 1j * rng.normal(size=4)
        v[3] *= 4
        try:
            for _ in range(80):
                step = np.linalg.solve(np.array(J(*v), complex), np.array(f(*v), complex))
                v = v - step
                if np.abs(step).max() < 1e-13:
                    break
            else:
                continue
        except (np.linalg.LinAlgError, ZeroDivisionError, FloatingPointError):
            continue
        if not np.all(np.isfinite(v)) or np.abs(v[:3]).min() < 1e-5 or np.abs(v[:3]).max() > 1e5:
            continue
        if np.abs(np.array(f(*v), complex)).max() > 1e-9:
            continue
        Ev = v[3] - c * (v[2] / v[1] + v[1] / v[2])
        if abs(v[0] ** 2 + 1) < 1e-7 and abs(Ev - v[1] - 1 / v[1]) < 1e-7 and abs(Ev - v[2] - 1 / v[2]) < 1e-7:
            continue                                        # the points where the two bands touch: there at every M
        if not any(abs(v[3] - m) < 1e-7 for m in found):
            found.append(complex(v[3]))
    return found


def real_levels(c, grid=23):
    """the levels of the real cell with a smooth critical point away from the corners, from the two bands"""
    from scipy.optimize import fsolve
    out = set()
    for t in (4.0, 0.0):
        for sign in (1, -1):
            f = lambda v: (2 * c * np.cos(v[0] - v[1]) + np.cos(v[0]) + np.cos(v[1])
                           + sign * np.sqrt((np.cos(v[0]) - np.cos(v[1])) ** 2 + t))
            g = lambda v, h=1e-6: np.array([(f(v + h * e) - f(v - h * e)) / (2 * h) for e in np.eye(2)])
            for a0 in np.linspace(0.05, 2 * np.pi, grid):
                for b0 in np.linspace(0.11, 2 * np.pi, grid):
                    sol, _, ok, _ = fsolve(g, [a0, b0], full_output=True, xtol=1e-12)
                    if ok != 1 or np.abs(g(sol)).max() > 1e-7:
                        continue
                    s, r = 2 * np.cos(sol[0]), 2 * np.cos(sol[1])
                    if abs(abs(s) - 2) < 1e-4 and abs(abs(r) - 2) < 1e-4:
                        continue                            # a corner
                    if t == 0.0 and abs(s - r) < 1e-4:
                        continue                            # the line where the two bands touch
                    out.add(round(float(f(sol)), 5))
    return sorted(out)


def predicted_levels(c):
    out = []
    if c >= 0.25:
        out += [-2 * c - 1 / (4 * c) + 2, -2 * c - 1 / (4 * c) - 2]
    if THRESHOLDS["sqrt(2)/8"] <= c <= THRESHOLDS["(1 + sqrt 5)/8"]:
        v = [v.real for v in np.roots([c * c, 4 * c * c, 0, 0, -16]) if abs(v.imag) < 1e-9 and 0 < v.real <= 4][0]
        out.append(c * (2 - v) - 8 / (c * v * v))
    return sorted(round(x, 5) for x in out)


def plane_counts(p, c):
    """N(M) for every M modulo p: the number of (x, y, y') with (E - u_y)(E - u_y') = u_x^2"""
    inv = np.zeros(p, np.int64)
    inv[1:] = [pow(a, -1, p) for a in range(1, p)]
    a = np.arange(p)
    u = (a + inv) % p
    n2 = np.bincount((u[1:] * u[1:]) % p, minlength=p)
    y, z = np.meshgrid(a[1:], a[1:], indexing="ij")
    base = c * (z * inv[y] + y * inv[z]) % p
    uy, uz = u[y], u[z]
    out = np.zeros(p, np.int64)
    for M in range(p):
        E = (M - base) % p
        out[M] = n2[(E - uy) * (E - uz) % p].sum()
    return out


def special():
    from fractions import Fraction
    import cypari
    import cell_generator as cg
    pari = cypari.pari
    result = {}

    print("1. the formulas against Newton's method from random complex starts")
    for c in (1.0, 0.3, 2.0):
        found = newton_values(c)
        flat = [complex(v) for vs in special_values(c).values() for v in vs]
        inside = sum(any(abs(m - v) < 1e-6 for v in flat) for m in found)
        seen = sum(any(abs(m - v) < 1e-6 for m in found) for v in flat)
        print(f"   c = {c}: {len(found)} special values found; {inside} of them are formula values; "
              f"{seen} of the {len(flat)} formula values were found", flush=True)
        result[f"newton c = {c}"] = dict(found=len(found), in_formulas=inside, formulas=len(flat), formulas_found=seen)

    print("2. the levels on the real cell against the three threshold strengths", THRESHOLDS)
    ok = 0
    cs = (0.10, 0.17, 0.185, 0.24, 0.26, 0.39, 0.40, 0.41, 0.50, 1.00)
    for c in cs:
        got, want = real_levels(c), predicted_levels(c)
        same = len(got) == len(want) and all(abs(a - b) < 2e-5 for a, b in zip(got, want))
        ok += same
        print(f"   c = {c:5.3f}: levels found {got}; predicted {want}; {'equal' if same else 'DIFFERENT'}", flush=True)
    print(f"   equal at {ok} of {len(cs)} strengths")
    result["real levels"] = [ok, len(cs)]

    print("3. the field of the new special values with s different from r")
    groups = {}
    for c in ("1", "2", "3", "5", "1/2", "1/3", "1/4", "3/4"):
        g = pari(f"my(c = {c}, P = c^2*'v^4 + 4*c^2*'v^3 - 16, m = charpoly(Mod(c*(2 - 'v) - 8/(c*'v^2), P), 'x)); "
                 f"m = m/content(m); [m, if(polisirreducible(m), polgalois(m)[4], \"reducible\")]")
        groups[c] = [str(g[0]), str(g[1]).strip('"')]
        print(f"   c = {c}: {g[0]} = 0, group {g[1]}")
    result["fields"] = groups

    print("4. one card for the count of the plane system at its special values")
    T = cg.tables()
    finders = [cg.matcher(T[3]), cg.matcher(T[2], square=True)]
    res = lambda fr, p: fr.numerator * pow(fr.denominator, -1, p) % p
    tried = hits = 0
    for c in (Fraction(0), Fraction(1), Fraction(2), Fraction(1, 2), Fraction(1, 4), Fraction(-1, 4), Fraction(-1, 2),
              Fraction(-1)):
        tabs = [plane_counts(p, res(c, p)) for p in cg.PRIMES]
        vals = {2 * c + 4, 2 * c, 2 * c - 4, 2 * c + 2, 2 * c - 2, -2 * c + 2, -2 * c - 2}
        if c:
            vals |= {-2 * c - 1 / (4 * c) + a for a in (2, 0, -2)}
        for M in sorted(vals):
            r = np.array([int(t[res(M, p)]) for t, p in zip(tabs, cg.PRIMES)])
            found = [h[0] for f in finders for h in f(r)]
            tried += 1
            hits += bool(found)
            if found:
                print(f"   c = {c}, M = {M}: {found[:3]}")
    print(f"   a card at {hits} of {tried} special values (forms of weight 3, and squares of forms of weight 2)")
    result["cards"] = [hits, tried]
    path = os.path.join(HERE, "joint_count.json")
    old = json.load(open(path)) if os.path.exists(path) else {}
    old["special"] = result
    json.dump(old, open(path, "w"), indent=1)


if __name__ == "__main__":
    special() if sys.argv[1:] == ["special"] else main()
