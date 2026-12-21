"""The electron and three free photon values on a cell of the 4D mesh: the field of the special values.

Where the equation comes from. The cell has two sites A and B along step 1 and one site along steps 2, 3, 4.
A phase sits on each of its 8 edges. The phase at B relative to A is divided out (the gauge symmetry), and what
remains is the step factor x of direction 1, the factors a_j of step j at A and b_j = a_j g_j at B, j = 2, 3, 4.
The number g_j is the photon value of the face between A and B in the plane (1, j); the faces in the planes
(j, k) carry no value on this cell. With u(t) = t + 1/t the electron's steps are the array

    H = [ u(a_2) + u(a_3) + u(a_4)          x + 1/x           ]
        [        x + 1/x           u(b_2) + u(b_3) + u(b_4)   ]

and the photon's own term is c (g_j + 1/g_j) for each of the three planes. The joint equation is

    (E - S_A)(E - S_B) = (x + 1/x)^2,    E = M - c (d_2 + d_3 + d_4),

with s_j = u(a_j), r_j = u(b_j), d_j = b_j/a_j + a_j/b_j, S_A = s_2 + s_3 + s_4, S_B = r_2 + r_3 + r_4. Each
triple (s_j, r_j, d_j) lies on the cubic surface s^2 + r^2 + d^2 - s r d = 4.

Checks. With every g_j = 1 the equation is (M - 6c - S)^2 = u_x^2, the plain 4D mesh u_x + u_2 + u_3 + u_4 = M - 6c
and its mirror. With g_3 = g_4 = 1 it is the cell of joint_count.py with the two further steps of the mesh.

The special values. A special value of M is a value at which the equation has a singular point. With A = E - S_A
and B = E - S_B, the derivatives of the equation along s_j, r_j, d_j are -B, -A, -c (A + B): the same for every
plane. The conditions of Lagrange on the cubic of plane j are therefore the same three equations for every j,
with the one parameter rho = A / B, and they have exactly one solution away from the corners of the cubic:

    d(rho) = rho / (c^2 (1 + rho)^2) - rho - 1/rho,       s = -c (1 + rho)(2 + rho d) / rho,
    r = -c (1 + rho)(2 rho + d) / rho,                    r - s = c (1 - rho^2)(2 - d) / rho.

Each plane sits either at this point or at one of the four corners (s, r, d) = (2, 2, 2), (-2, -2, 2),
(2, -2, -2), (-2, 2, -2). The planes are tied by one equation, A - B = sum of (r_j - s_j):

    singular point with u_x^2 = 4:   A = 2 tau, B = 2 / tau, rho = tau^2,  2 (tau - 1/tau) = sum of (r_j - s_j),
                                     M = 2 tau + sum of (s_j + c d_j);
    the two bands touch (A = B = 0): sum of (r_j - s_j) = 0,  M = sum of (s_j + c d_j).

A configuration is the number k of planes at the point d(rho) and the corners of the other 3 - k. For each one
the special values are the roots of a polynomial in one variable, found here with resultants.

Limit. With one plane (k = 1 and no corner) the first equation is tau = 1 or -1, which gives M = -2c - 1/(4c)
+ 2 or - 2, or c^2 w^4 + 2 c w - 1 = 0 with w = tau + 1/tau, which is the polynomial of degree 4 of joint_count.py.

The prediction (docs/SEARCH.md, the tower conjecture). The cell has two sites, so the roots of 1 are those of
order 8 at most: square roots alone in the lower layers. The top layer of every configuration is a full
symmetric group, except where a symmetry of the configuration explains a smaller one.

Run:  python3 joint_4d.py           (about 5 minutes)
"""
import itertools
import json
import os
import sys

import cypari
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
pari = cypari.pari
pari.allocatemem(2 ** 27, 2 ** 31, silent=True)

# corner: (name, s + c d as (constant, multiple of c), r - s)
CORNERS = {"++": ((2, 2), 0), "--": ((-2, 2), 0), "+-": ((2, -2), -4), "-+": ((-2, -2), 4)}

pari("""curve(c, R) = my(d = R/(c^2*(1 + R)^2) - R - 1/R); [-c*(1 + R)*(2 + R*d)/R + c*d, c*(1 - R^2)*(2 - d)/R]""")
# the special values of one configuration: k planes at the point, corner sums m0 + c m1 for M and kap for r - s
pari("""edge(c, k, m, kap) = my(v = curve(c, 'T^2), cl, e); cl = 2*('T - 1/'T) - k*v[2] - kap; """
     """e = 2*'T + k*v[1] + m; polresultant(numerator(cl), 'x*denominator(e) - numerator(e), 'T)""")
pari("""touch(c, k, m, kap) = my(v = curve(c, 'T), cl, e); cl = k*v[2] + kap; e = k*v[1] + m; """
     """if(k == 0, if(kap == 0, 'x - m, 1), polresultant(numerator(cl), 'x*denominator(e) - numerator(e), 'T))""")
pari("""clean(f) = my(F = factor(f), out = List()); for(i = 1, #F~, if(poldegree(F[i, 1], 'x) > 0, """
     """listput(out, F[i, 1]))); Vec(out)""")


def configurations():
    for k in range(4):
        for corners in itertools.combinations_with_replacement(CORNERS, 3 - k):
            yield k, corners


def cycle_test(f, n, primes=400):
    """the group from the cycle types of f modulo primes: S_n or A_n when a cycle of prime length q with
    n/2 < q < n - 2 occurs (a theorem of Jordan); None otherwise"""
    disc = pari.poldisc(f)
    types = set()
    for p in pari.primes(primes):
        p = int(p)
        if p < 5 or int(disc % p) == 0 or int(pari.pollead(f) % p) == 0:
            continue
        types.add(tuple(sorted(int(pari.poldegree(g)) for g in pari.factormod(f, p)[0])))
    if any(n / 2 < q < n - 2 and pari.isprime(q) for t in types for q in t):
        return ("A_%d" if pari("issquare")(disc) else "S_%d") % n, len(types)
    return None, len(types)


def group(f):
    """the name of the Galois group of an irreducible polynomial f over Q, and its order where known"""
    n = int(pari.poldegree(f))
    if n == 1:
        return "trivial", 1
    if n <= 7:
        g = pari.polgalois(f)
        return str(g[3]).strip('"'), int(g[0])
    name, seen = cycle_test(f, n)
    if name:
        return name, int(pari.factorial(n)) // (2 if name[0] == "A" else 1)
    try:
        g = pari.polgalois(f)                               # degrees 8 to 11, where the tables are installed
        return str(g[3]).strip('"'), int(g[0])
    except Exception:
        return f"smaller than A_{n} by the cycle test ({seen} cycle types)", None


def is_full(name, n):
    return name in (f"S{n}", f"S_{n}")


def special_values(c):
    """every configuration with the irreducible polynomials of its special values"""
    out = []
    for k, corners in configurations():
        m0 = sum(CORNERS[x][0][0] for x in corners)
        m1 = sum(CORNERS[x][0][1] for x in corners)
        kap = sum(CORNERS[x][1] for x in corners)
        for kind in ("edge", "touch"):
            f = pari(f"clean({kind}({c}, {k}, {m0} + ({c})*({m1}), {kap}))")
            out.append(dict(k=k, corners=list(corners), kind=kind, factors=[g for g in f]))
    return out


def newton_check(c, starts=30000, seed=3):
    """special values found directly on the original equation in x, a_j, b_j, M: Newton from random complex starts"""
    import sympy as sp
    x, M = sp.symbols("x M")
    a = sp.symbols("a2:5")
    b = sp.symbols("b2:5")
    u = lambda t: t + 1 / t
    E = M - c * sum(bj / aj + aj / bj for aj, bj in zip(a, b))
    F = (E - sum(u(t) for t in a)) * (E - sum(u(t) for t in b)) - u(x) ** 2
    var = (x,) + a + b
    eqs = [F] + [sp.diff(F, v) for v in var]
    f = sp.lambdify(var + (M,), eqs, "numpy")
    J = sp.lambdify(var + (M,), sp.Matrix(eqs).jacobian(var + (M,)), "numpy")
    rng = np.random.default_rng(seed)
    np.seterr(all="ignore")
    found = []
    for _ in range(starts):
        v = rng.normal(size=8) + 1j * rng.normal(size=8)
        v[7] *= 6
        try:
            for _ in range(60):
                step = np.linalg.solve(np.array(J(*v), complex), np.array(f(*v), complex))
                v = v - step
                if not np.all(np.isfinite(v)):
                    break
                if np.abs(step).max() < 1e-12:
                    break
            else:
                continue
        except np.linalg.LinAlgError:
            continue
        if not np.all(np.isfinite(v)) or np.abs(v[:7]).min() < 1e-4 or np.abs(v[:7]).max() > 1e4:
            continue
        if np.abs(np.array(f(*v), complex)).max() > 1e-8 or abs(v[0] ** 2 + 1) < 1e-6:
            continue                                        # not converged, or on the set where the bands touch
        if not any(abs(v[7] - m) < 1e-6 for m in found):
            found.append(complex(v[7]))
    return found


def main():
    result = {}
    print("1. the configurations and the fields of their special values")
    for c in ("1", "2", "1/2", "3"):
        table = special_values(c)
        polys = {}
        for row in table:
            for g in row["factors"]:
                polys.setdefault(str(g), dict(poly=g, where=[]))["where"].append((row["kind"], row["k"], row["corners"]))
        by_degree = {}
        rows = []
        for key, item in polys.items():
            n = int(pari.poldegree(item["poly"]))
            name, order = group(item["poly"])
            ks = sorted({w[1] for w in item["where"]})
            kinds = sorted({w[0] for w in item["where"]})
            rows.append(dict(degree=n, group=name, order=order, planes_at_the_point=ks, kinds=kinds,
                             configurations=len(item["where"]), poly=key if n <= 8 else key[:80] + " ..."))
            by_degree.setdefault((n, name), 0)
            by_degree[(n, name)] += 1
        result[f"c = {c}"] = rows
        large = sum(1 for r in rows if r["degree"] > 2)
        full = sum(1 for r in rows if r["degree"] > 2 and is_full(r["group"], r["degree"]))
        print(f"   c = {c}: {len(rows)} distinct polynomials; of degree above 2: {large}, with the full symmetric "
              f"group: {full}")
        for (n, name), count in sorted(by_degree.items(), key=lambda t: (t[0][0], str(t[0][1]))):
            print(f"      degree {n:3d}  group {name:44s} {count} polynomials", flush=True)
        if c == "1":
            sq = set()
            for key, item in polys.items():
                if int(pari.poldegree(item["poly"])) == 2:
                    sq.add(int(pari.coredisc(pari.poldisc(item["poly"]))))
            print(f"      fields of the polynomials of degree 2 (discriminants): {sorted(sq)}")
            result["square roots, c = 1"] = sorted(sq)

    print("2. the list against Newton's method on the original equation, c = 1")
    table = special_values("1")
    roots = []
    for row in table:
        if row["kind"] == "edge":
            for g in row["factors"]:
                roots += [complex(z) for z in pari.polroots(g)]
    found = newton_check(1.0)
    inside = sum(any(abs(m - z) < 1e-5 for z in roots) for m in found)
    distinct = []
    for z in roots:
        if not any(abs(z - w) < 1e-7 for w in distinct):
            distinct.append(z)
    seen = sum(any(abs(m - z) < 1e-5 for m in found) for z in distinct)
    print(f"   {len(found)} special values found; {inside} of them are on the list; {seen} of the {len(distinct)} "
          f"listed values with u_x^2 = 4 were found")
    result["newton, c = 1"] = dict(found=len(found), on_list=inside, listed=len(distinct), listed_found=seen)
    json.dump(result, open(os.path.join(HERE, "joint_4d.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
