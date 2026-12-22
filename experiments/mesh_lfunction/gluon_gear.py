"""The gluon's own equation in a gear of N teeth, in exact form, beside the quark's and the scalar's.

The system. The charged gluon of SU(3) (the root 13, charge 1) on the plane of a uniform gear along diag(1, -1, 0), gear
angle theta = 2 pi / N. In the complex W of the root, with w_1..w_4 the W of the four edges of a face carried to its
corner and signs e = + + - -, the second-order cost of a face is (su3_stencil.py, asymptotic_freedom.py)

    ((1 + cos theta) / 2) |w_1 + w_2 - w_3 - w_4|^2  +  sin(theta) sum_{i<j} e_i e_j Im(conj(w_i) w_j)

The first term is the curl, weighed by the gear; the second is the gear turning the pair of changes on its own face,
which is A^A. On the cell of N sites the cost is an array H of 2 N rows with entries in Q(z, X_1, X_2), z = exp(i theta).
Source: the cost 2 (3 - Re tr F) to second order. Limit: with no gear H has the levels 0 and 4 - u_1 - u_2.

What is computed. H has N zero levels, the changes of frame. The other N are the physical gluon, and the condition
det(lambda - H) / lambda^N = 0 with lambda = 4 - s is

    tau = a_N(s),        tau = Y_1 + 1/Y_1 + Y_2 + 1/Y_2,   Y_i = X_i^N,

one line in tau with no square root, with a_N of degree N over Q(cos theta). The scalar has tau = a_N^hop(s) and the
quark (tau - a)^2 = (2 sin theta)^2 (16 - s^2) h^2 (gear_extensions.py).

Run:  python3 gluon_gear.py            (about 3 minutes; needs the LMFDB mirror for the lookups)
"""
import itertools
import json
import os
from fractions import Fraction as Fr

import mpmath as mp
import numpy as np
import sympy as sp

import asymptotic_freedom as af
import gear_extensions as ge

HERE = os.path.dirname(os.path.abspath(__file__))
pari = ge.pari
mp.mp.dps = 100
S, CC = sp.symbols("s c")


def in_field(x, N):
    """x as a rational combination of powers of c = 2 cos(2 pi / N)"""
    deg = int(sp.totient(N)) // 2 if N > 2 else 1
    if abs(x) < mp.mpf(10) ** -60:
        return sp.Integer(0)
    c = 2 * mp.cos(2 * mp.pi / N)
    rel = mp.pslq([x] + [c ** k for k in range(deg)], maxcoeff=10 ** 15, maxsteps=10 ** 6)
    assert rel is not None and rel[0] != 0, (N, x)
    return sum(sp.Rational(-rel[k + 1], rel[0]) * CC ** k for k in range(deg))


def HW(N, X1, X2, turns=1):
    z = mp.exp(2j * mp.pi * turns / N)
    cw, sw = (2 + z + 1 / z) / 4, -(z - 1 / z) / 4            # (1 + cos theta) / 2 and sin(theta) / (2 i)
    H = mp.matrix(2 * N, 2 * N)
    idx = lambda mu, x: 2 * (x % N) + mu
    e = [1, 1, -1, -1]
    for x in range(N):
        ent = [(mp.mpf(1), idx(0, x)), (X1, idx(1, x + 1)), (X2 * z ** (x + 1), idx(0, x)), (z, idx(1, x))]
        for i in range(4):
            for j in range(4):
                (ci, ki), (cj, kj) = ent[i], ent[j]
                H[ki, kj] += cw * e[i] * e[j] * cj / ci
                if i < j:
                    H[ki, kj] += sw * e[i] * e[j] * cj / ci
                    H[kj, ki] -= sw * e[i] * e[j] * ci / cj
    return H


def physical(N, s, X1, X2):
    lam = 4 - s
    return mp.det(lam * mp.eye(2 * N) - HW(N, X1, X2)) / lam ** N


def checks():
    out = {}
    G = af.Group(3)
    worst = 0.0
    for N in (3, 4, 5):
        p0, p1 = 0.37, 1.21
        one = np.eye(3, dtype=complex)
        U = [[np.diag(np.exp(2j * np.pi * x * np.array([1.0, -1.0, 0.0]) / N)) if mu == 1 else one for mu in range(4)] for x in range(N)]
        H, _ = af.operators(G, U, (p0, p1, 0.0, 0.0), 0.0)
        ix = np.array([(x * 4 + mu) * 8 + a for x in range(N) for mu in (0, 1) for a in (2, 3)])
        ref = np.sort(np.linalg.eigvalsh(H[np.ix_(ix, ix)]))
        mine = []
        for t in (1, -1):
            mine += [float(mp.re(v)) for v in mp.eigh(HW(N, mp.exp(1j * p0), mp.exp(1j * p1), turns=t), eigvals_only=True)]
        worst = max(worst, np.abs(np.sort(mine) - ref).max())
    out["against_asymptotic_freedom"] = worst
    # the labels: 9 monomials Y_1^a Y_2^b allowed, 5 found, with one coefficient for the four
    mono = list(itertools.product((-1, 0, 1), repeat=2))
    pts = [(mp.mpf(a) / b, mp.mpf(c) / d) for a, b, c, d in ((2, 1, 3, 1), (3, 2, 2, 1), (3, 1, 5, 2), (2, 1, 1, 3), (5, 4, 4, 1), (7, 3, 3, 5),
                                                         (1, 2, 7, 4), (4, 3, 5, 3), (9, 4, 1, 5), (6, 5, 8, 3), (1, 4, 1, 2))]
    form = cross = 0
    for N in (3, 4, 5, 6):
        s = mp.mpf(7) / 5
        vals = [physical(N, s, X1, X2) for X1, X2 in pts]
        M = mp.matrix([[(X1 ** N) ** a * (X2 ** N) ** b for a, b in mono] for X1, X2 in pts[:9]])
        co = mp.lu_solve(M, mp.matrix(vals[:9]))
        form = max(form, max(abs(sum(co[k] * (X1 ** N) ** a * (X2 ** N) ** b for k, (a, b) in enumerate(mono)) - v)
                             for (X1, X2), v in zip(pts[9:], vals[9:])))
        four = [co[mono.index(m)] for m in ((1, 0), (-1, 0), (0, 1), (0, -1))]
        cross = max(cross, max(abs(co[mono.index(m)]) for m in ((1, 1), (1, -1), (-1, 1), (-1, -1))), max(abs(f - four[0]) for f in four),
                    abs(abs(four[0]) - mp.cos(mp.pi / N) ** N))
    out["labels_form"], out["labels_tau_alone"] = float(form), float(cross)
    return out


def line(N, s):
    """a_N(s): the value of tau at which the physical condition holds"""
    pts = ((mp.mpf(2), mp.mpf(3)), (mp.mpf(3) / 2, mp.mpf(5)))
    v = [(X1 ** N + X1 ** -N + X2 ** N + X2 ** -N, physical(N, s, X1, X2)) for X1, X2 in pts]
    kappa = (v[0][1] - v[1][1]) / (v[0][0] - v[1][0])
    return mp.re(-(v[0][1] - kappa * v[0][0]) / kappa)


def gears(Ns=(3, 4, 5, 6, 7, 8, 9, 10, 12)):
    rows = {}
    for N in Ns:
        theta = 2 * mp.pi / N
        ss = [mp.mpf(k) / 2 + mp.mpf(1) / 3 for k in range(-(N // 2 + 1), N // 2 + 3)][: N + 2]
        vals = [line(N, s) for s in ss]
        co = ge.solve_poly(ss[: N + 1], vals[: N + 1])
        chk = abs(sum(c * ss[-1] ** (N - j) for j, c in enumerate(co)) - vals[-1])
        poly = sp.expand(sum(in_field(c, N) * S ** (N - j) for j, c in enumerate(co)))
        edges = [mp.re(r) for sign in (4, -4) for r in mp.polyroots(co[:-1] + [co[-1] - sign], maxsteps=1000, extraprec=300)
                 if abs(mp.im(r)) < mp.mpf(10) ** -30]
        top = max(edges)
        at4 = sum(c * mp.mpf(4) ** (N - j) for j, c in enumerate(co))
        hop4 = ge.centre_and_root(N, mp.mpf(4), full=False)[0] if N <= 9 else None
        quark4 = ge.centre_and_root(N, mp.mpf(4), full=True)[0] if N <= 9 else None
        rows[N] = dict(a=str(poly), check=float(chk), top=str(top)[:25], top_over_theta=float((top - 4) / theta), at4=str(in_field(at4, N)),
                       at4_value=float(at4), scalar_at4=None if hop4 is None else float(hop4), quark_at4=None if quark4 is None else float(quark4),
                       same_as_scalar=None if hop4 is None else float(abs(at4 - hop4)), coefficients=[str(c) for c in co])
        print(f"  N = {N:>2}: top of the band s = {mp.nstr(top, 12)}, (top - 4)/theta = {mp.nstr((top - 4) / theta, 6)};  tau at s = 4: {rows[N]['at4']}"
              f" = {mp.nstr(at4, 10)}" + ("" if hop4 is None else f";  scalar: {mp.nstr(hop4, 10)} (difference {mp.nstr(abs(at4 - hop4), 2)});  quark: {mp.nstr(quark4, 10)}")
              + f"   (fit {mp.nstr(chk, 2)})", flush=True)
        if N in (3, 4, 6):
            print(f"          a_{N}(s) = {sp.factor(poly)}")
    return rows


def curves(rows):
    lookup = ge.make_lookup()
    out = []
    for N in (3, 4):
        a = sp.sympify(rows[N]["a"])
        for s in range(0, 8):
            t = Fr(str(a.subs(S, s)))
            if t in (0, 4, -4):
                out.append(dict(N=N, s=s, tau=str(t), note="an edge of the square net"))
                print(f"  N = {N}, s = {s}: tau = {t}, an edge of the square net")
                continue
            pari(f"Eq = ellminimalmodel(ellinit([0, ({t})^2/4 - 2, 0, 1, 0]));")
            cond = int(pari("ellglobalred(Eq)[1]"))
            ainvs = [int(pari(f"Eq[{i}]")) for i in range(1, 6)]
            lab = lookup("Q", cond, ainvs)
            b = ge.boyd(abs(int(t))) if t.denominator == 1 and abs(t) > 4 and cond < 10 ** 6 else None
            out.append(dict(N=N, s=s, tau=str(t), conductor=cond, label=lab, boyd=b))
            print(f"  N = {N}, s = {s}: tau = {t};  conductor {cond}, {lab}" + ("" if b is None else f";  L'(E, 0) / m(tau) = {b['ratio_fraction']} to {b['error']:.0e}"),
                  flush=True)
    return out


def main():
    out = {}
    c = checks()
    out["checks"] = c
    print(f"Checks. The array against the second-order cost of asymptotic_freedom.py: {c['against_asymptotic_freedom']:.1e};"
          f"  the condition holds 5 of the 9 monomials in the labels: {c['labels_form']:.0e};  tau alone, coefficient cos(theta/2)^N: {c['labels_tau_alone']:.0e}")
    print("Part 1. The physical gluon: tau = a_N(s).")
    out["gears"] = gears()
    print("Part 2. The curve at whole s (over Q for 3 and 4 teeth).")
    out["curves"] = curves(out["gears"])
    json.dump(out, open(os.path.join(HERE, "gluon_gear.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
