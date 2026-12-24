"""Rows 2 and 3, the square and the equilateral triangular drum: the chain. Run time: about 15 s. Output: results_rows23.json.

action -> D = e_t d/dt + nabla, D^2 = d_t^2 - nabla^2 -> the plane's characters exp(I k.x); an edge at rest makes a wave
odd under the reflection in that edge -> labels k in Z[i] or Z[w] -> Frobenius on i or w -> zeta(s)L(s,chi) - zeta(2s).
No tabulated frequency is used here. The references are in rows23_reference.py.
"""
import json
from collections import Counter
from math import isqrt
import sympy as sp
from common import MV, nabla, nabla_mv, chi_m4, chi_m3, primes_below
R = {}
t, x, y = sp.symbols("t x y", real=True)
pi, r3, half = sp.pi, sp.sqrt(3), sp.Rational(1, 2)

# 1. D from the action (1/2) <(D q)^2>: sign, one limit
q = sp.Function("q")(t, x, y)
sig = (1, -1, -1)
Dq = nabla(q, (t, x, y), sig)
lag = half * (Dq * Dq).scalar_part()
eq = sum(sp.diff(sp.diff(lag, sp.diff(q, u)), u) for u in (t, x, y))
D2 = nabla_mv(Dq, (t, x, y), sig)
ok = sp.simplify(eq - D2.scalar_part()) == 0 and D2.grades() == [0]
sign = sp.simplify(D2.scalar_part().subs(q, sp.cos(t) * sp.cos(x)).doit())
print("equation of the action = D^2 q, a scalar:", ok, "; limit cos t cos x (one direction, speed 1): D^2 =", sign)
R["D"] = dict(D2_is_equation_of_action=bool(ok), limit=str(sign))

# 2. edges: the reflection in the edge n.x = c is x -> -n x n + 2 c n, a geometric product
E2 = (1, 1)
def refl(n, c, v):
    n_, v_ = MV.vec(n, E2), MV.vec(v, E2)
    out = n_ * v_ * n_ * (-1) + n_ * (2 * c)
    return tuple(sp.simplify(out.coeff(1 << j)) for j in (0, 1))
S = 4 * pi / 3                                                       # side of the triangle; the square has side pi
drums = {
 "square": dict(edges=[((1, 0), 0), ((1, 0), pi), ((0, 1), 0), ((0, 1), pi)], basis=((1, 0), (0, 1)),
                form=lambda a, b: a * a + b * b, chi=chi_m4),
 "triangle": dict(edges=[((0, 1), 0), ((r3 / 2, -half), 0), ((r3 / 2, half), r3 / 2 * S)], basis=((1, 0), (half, r3 / 2)),
                form=lambda a, b: a * a + a * b + b * b, chi=chi_m3)}
B = 20000
for name, d in drums.items():
    r = R[name] = {}
    corner = [e for e in d["edges"] if e[1] == 0]
    far = [e for e in d["edges"] if e[1] != 0]
    e1, e2 = d["basis"]
    vec = lambda a, b: (a * e1[0] + b * e2[0], a * e1[1] + b * e2[1])
    # shifts = reflection in a far edge after the reflection in its parallel through the corner
    shifts = [(2 * c * n[0], 2 * c * n[1]) for n, c in far]
    if name == "triangle":                                           # carried round by the corner reflections
        shifts.append(refl(corner[0][0], 0, shifts[0]))
    P = sp.Matrix(2, 2, lambda i, j: sp.simplify((e_dot := vec(*((1, 0), (0, 1))[i]))[0] * shifts[j][0] + e_dot[1] * shifts[j][1]) / (2 * pi))
    Pinv = P.inv()
    r["characters_unchanged_by_shifts"] = [str(P.tolist()), str(Pinv.tolist())]
    print("\n%s: k.shift/2pi for the two basis labels = %s, inverse %s: whole both ways, so the labels are exactly the whole numbers"
          % (name, P.tolist(), Pinv.tolist()))
    def orbit(a, b):                                                 # the signed images of the label under the corner reflections
        out, todo = {}, [(tuple(map(sp.simplify, vec(a, b))), 1)]
        while todo:
            v, s = todo.pop()
            if (v, s) in out: continue
            out[(v, s)] = 1
            for n, _ in corner: todo.append((refl(n, 0, v), -s))
        return list(out)
    order = len(orbit(2, 1) if name == "triangle" else orbit(2, 1))
    # exact check on 6 modes: D^2, every edge at rest
    good = tried = 0
    u = sp.symbols("u", real=True)
    for a, b in ((1, 1), (1, 2), (2, 1), (2, 2), (1, 3), (2, 3)):
        orb = orbit(a, b)
        f = sum(s * sp.exp(sp.I * (v[0] * x + v[1] * y)) for v, s in orb)
        lap = sp.simplify(sum(s * (v[0]**2 + v[1]**2 - d["form"](a, b)) for v, s in orb if True)) == 0 and \
              all(sp.simplify(v[0]**2 + v[1]**2 - d["form"](a, b)) == 0 for v, s in orb)
        rest = True
        for n, c in d["edges"]:                                      # point of the edge: c n + u (n turned a quarter)
            g = f.subs({x: c * n[0] - u * n[1], y: c * n[1] + u * n[0]}, simultaneous=True)
            rest &= all(abs(complex(g.subs(u, sp.Rational(j, 7)).evalf(25))) < 1e-18 for j in range(1, 6))
        tried += 1; good += bool(lap and rest)
    r["modes_checked"] = [good, tried]
    print("  signed sums over %d images: k^2 = the norm and all edges at rest: %d of %d modes" % (order, good, tried))
    # which labels vanish: k in a mirror through the corner -> k and its image cancel
    van = tot = 0
    unit_rational = (lambda a, b: a == 0 or b == 0) if name == "square" else (lambda a, b: a == 0 or b == 0 or a + b == 0)
    for a in range(-6, 7):
        for b in range(-6, 7):
            orb = Counter()
            for v, s in orbit(a, b): orb[v] += s
            tot += 1; van += ((not any(orb.values())) == unit_rational(a, b))
    r["vanishing_labels_are_rational_times_unit"] = [van, tot]
    print("  the wave vanishes exactly on whole numbers times a unit: %d of %d labels" % (van, tot))
    # 3. number of modes: from Frobenius (divisor sum of chi, minus 1 at squares) against direct enumeration of images
    direct = Counter()                                               # one label per orbit: strictly inside one corner region
    for a in range(1, isqrt(B) + 1):
        for b in range(1, isqrt(B) + 1):
            if d["form"](a, b) <= B: direct[d["form"](a, b)] += 1
    full = Counter()
    rng = 2 * isqrt(B) + 2
    for a in range(-rng, rng + 1):
        for b in range(-rng, rng + 1):
            v = d["form"](a, b)
            if 0 < v <= B: full[v] += 1
    units = full[1]
    g1 = g2 = 0
    for N in range(1, B + 1):
        frob = 1                                                     # product over primes of the coefficients of Frobenius' factors
        M, p = N, 2
        while M > 1:
            if p * p > M: p = M
            e = 0
            while M % p == 0: M //= p; e += 1
            if e:
                c = d["chi"](p)
                frob *= sum(c ** j for j in range(e + 1))
            p += 1
        sq = isqrt(N) ** 2 == N
        g1 += (full[N] == units * frob)
        g2 += (direct[N] == frob - sq)
    r["full_sum_equals_units_times_frobenius"] = [g1, B]; r["modes_equal_frobenius_minus_squares"] = [g2, B]
    print("  labels of norm N = %d x Frobenius product: %d of %d; modes = Frobenius product - [N a square]: %d of %d" % (units, g1, B, g2, B))
    first = [(N, direct[N]) for N in range(1, 60) if direct[N]]
    r["first_levels"] = first
    print("  first levels (norm, modes):", first)
    pr = [(p, direct[p], 1 + d["chi"](p)) for p in primes_below(100)]
    r["prime_levels"] = pr
    print("  prime levels below 100, modes = 1 + chi(p): %d of %d" % (sum(a == b for _, a, b in pr), len(pr)))
    mult = [(m, n) for m in range(2, 40) for n in range(2, 40) if sp.gcd(m, n) == 1]
    fail = sum(direct[m] * direct[n] != direct[m * n] for m, n in mult)
    r["multiplicative_failures"] = [fail, len(mult)]
    print("  the mode numbers alone are not multiplicative: %d of %d coprime pairs fail" % (fail, len(mult)))
    free = Counter()
    for a in range(0, isqrt(B) + 1):
        for b in range(0, isqrt(B) + 1):
            v = d["form"](a, b)
            if 0 < v <= B: free[v] += 1
    # free edges: even sums, one mode for each orbit of labels
    okf = sum(free[N] == full[N] // units + (isqrt(N) ** 2 == N) for N in range(1, B + 1))
    r["free_edges_plus_squares"] = [okf, B]
    print("  free edges: Frobenius product + [N a square]: %d of %d" % (okf, B))
json.dump(R, open("results_rows23.json", "w"), indent=1)
