"""Interacting QED on a periodic cell of the 4D mesh, with the full mesh derivative and a turn on every edge.

The fields. At every site an electron field psi with 16 parts, one for each basis k-vector (vertex, 4 edges,
6 faces, 4 volumes, 1 hypervolume). On every edge a photon turn U, a unit. The value of a face is the product of
its four turns, F = U_mu(x) U_nu(x + mu) / (U_mu(x + nu) U_nu(x)). Signature (+, -, -, -), time first.

The action. One function of the fields:

    S = psibar (D_U + m) psi  +  beta * sum over faces of  sig_mu sig_nu (2 - F - 1/F)

    D_U = sum_mu  wedge_mu (T_mu - 1) + contract_mu (1 - 1/T_mu),      (T_mu psi)(x) = U_mu(x) psi(x + mu)

D_U is the mesh derivative of ga.py with the turns in both halves (the placement that passes the gauge test of
6 December). The first term is the electron in the photon field, the second is the photon alone, and beta = 1/e^2.
Nothing else is put in by hand: the electron's current is the derivative of the first term in a turn.

The equations (the critical points of S):
    electron   (D_U + m) psi = 0            and the same for psibar from the other side
    photon     beta * d(face sum)/d(turn on an edge) = - psibar (dD_U / d turn) psi         for every edge

What the equations say. The electron's equation has a solution only on the hypersurface P(U; mu) = 0, mu = m^2,
where P is the characteristic polynomial of D_U^2. There the current is a multiple of the gradient of P. So the
solutions of the coupled equations are the critical points of the face sum on the hypersurface P = 0, and the
charge e and the size of psi enter through one number, the multiplier t. They drop out of the list of solutions.

Limits and checks made here.
 1. A change of phase at every site leaves P alone (4 cells).
 2. The cell of one site has no face value different from 1; its turns are the step factors, and D_U^2 is the
    free equation sum_mu sig_mu (u_mu - 2).
 3. The cell of two sites: one equation on all 32 parts,
        (mu - S_A)(mu - S_B) = (h + 1/h + 2) + sum_j sig_d sig_j (2 - g_j - 1/g_j)
    with S_A, S_B the hopping at the two sites, h the turn round the doubled direction d, and g_j the face value
    of the plane (d, j). The last sum is the term the hopping alone leaves out. It is half the face sum of the
    photon: the spin term of the electron is the photon's own action.
 4. At a solution found from the hypersurface, psi and psibar are computed and the photon's equation is checked
    edge by edge.

Run:  python3 qed4d.py           (about 3 minutes)
"""
import itertools
import json
import os
import random
import sys
import time
from fractions import Fraction as Fr

import cypari
import numpy as np
import sympy as sp

import ga
import joint_4d as j4

HERE = os.path.dirname(os.path.abspath(__file__))
pari = cypari.pari
SIG = [1, -1, -1, -1]


# ---- the mesh derivative on a periodic cell ----------------------------------------------------------------
def cell(L):
    sites = list(itertools.product(*[range(l) for l in L]))
    return sites, {s: k for k, s in enumerate(sites)}


def step(L, x, i):
    y = list(x)
    y[i] = (y[i] + 1) % L[i]
    return tuple(y)


def nabla(L, U, sig=SIG):
    """U[(site, mu)]: the turn on the edge leaving the site in direction mu"""
    sites, idx = cell(L)
    N, n = len(sites), len(L)
    D = sp.zeros(2 ** n * N)
    for i in range(n):
        T, Ti = sp.zeros(N), sp.zeros(N)
        for x in sites:
            y = step(L, x, i)
            T[idx[x], idx[y]] += U[(x, i)]
            Ti[idx[y], idx[x]] += 1 / U[(x, i)]
        D += sp.kronecker_product(ga.wedge(n, i, sig), T - sp.eye(N))
        D += sp.kronecker_product(ga.contract(n, i, sig), sp.eye(N) - Ti)
    return D


def hopping(L, U, sig=SIG):
    sites, idx = cell(L)
    N = len(sites)
    H = sp.zeros(N)
    for i in range(len(L)):
        for x in sites:
            y = step(L, x, i)
            H[idx[x], idx[y]] += sig[i] * U[(x, i)]
            H[idx[y], idx[x]] += sig[i] / U[(x, i)]
        H -= 2 * sig[i] * sp.eye(N)
    return H


def rnd():
    return sp.Rational(random.choice([-1, 1]) * random.randint(2, 9), random.randint(2, 9))


def factors(A):
    f = pari.charpoly(pari.matrix(A.rows, A.cols, [str(v) for v in A]))
    F = pari.factor(f)
    return [(int(pari.poldegree(F[0][k])), int(F[1][k])) for k in range(len(F[0]))], F


def cells():
    out = {}
    for L in [(1, 1, 1, 1), (1, 2, 1, 1), (2, 1, 1, 1), (1, 3, 1, 1), (1, 2, 2, 1), (2, 2, 1, 1), (1, 2, 2, 2)]:
        sites, idx = cell(L)
        U = {(x, i): rnd() for x in sites for i in range(4)}
        D = nabla(L, U)
        pat, F = factors(D * D)
        g = {x: rnd() for x in sites}
        V = {(x, i): g[x] * U[(x, i)] / g[step(L, x, i)] for x in sites for i in range(4)}
        D3 = nabla(L, V)
        same = str(F) == str(factors(D3 * D3)[1])
        hp, _ = factors(hopping(L, U))
        N = len(sites)
        out[str(L)] = dict(sites=N, turns=3 * N + 1, full=pat, hopping=hp, gauge=same)
        print(f"   cell {L}: {N} sites, {3 * N + 1} turns left after the change of phase; factors of P as (degree in mu, "
              f"multiplicity): {pat}; hopping alone {hp}; change of phase leaves P alone: {same}", flush=True)
    return out


# ---- the cell of two sites -----------------------------------------------------------------------------------
def two_site(dbl, h, a, b):
    L = tuple(2 if i == dbl else 1 for i in range(4))
    sites, idx = cell(L)
    A, B = sites
    U = {(x, i): sp.Integer(1) for x in sites for i in range(4)}
    U[(B, dbl)] = h
    for j in a:
        U[(A, j)], U[(B, j)] = a[j], b[j]
    return L, U


def equation(dbl, h, a, b, x):
    """the equation of the two-site cell at mu = x, as a number or an expression"""
    u = lambda t: t + 1 / t
    SA = sum(SIG[j] * (u(a[j]) - 2) for j in a) - 2 * SIG[dbl]
    SB = sum(SIG[j] * (u(b[j]) - 2) for j in a) - 2 * SIG[dbl]
    Q = sum(SIG[dbl] * SIG[j] * (2 - a[j] / b[j] - b[j] / a[j]) for j in a)
    return (x - SA) * (x - SB) - (u(h) + 2) - Q, Q


def identity(trials=20):
    passed = 0
    for dbl in (1, 0):
        J = [i for i in range(4) if i != dbl]
        for _ in range(trials // 2):
            h, a, b = rnd(), {j: rnd() for j in J}, {j: rnd() for j in J}
            L, U = two_site(dbl, h, a, b)
            D = nabla(L, U)
            Om = D * D
            x = sp.Symbol("x")
            P, Q = equation(dbl, h, a, b, x)
            c = sp.Poly(P, x).all_coeffs()
            Z = c[0] * Om * Om + c[1] * Om + c[2] * sp.eye(32)
            passed += Z == sp.zeros(32)
    print(f"   the equation of the two-site cell holds on all 32 parts at {passed} of {trials} random rational turns "
          f"(the doubled direction in space and in time)")
    return passed, trials


# ---- the field equations on the cell of two sites --------------------------------------------------------------
CORNERS = [(2, 2), (2, -2), (-2, 2), (-2, -2)]


def configurations(J):
    for states in itertools.product(["smooth"] + CORNERS, repeat=3):
        if "smooth" in states:
            for H in (4, 0):
                yield dict(zip(J, states)), H


def reduced(mu, dbl, conf, H):
    """the equations of a configuration brought to one unknown T. The smooth directions share one point
    (s, r, d), fixed by p = kappa / E_B and q = kappa / E_A, and (p, q) lies on a conic through the origin.
    Returns a list of branches (polynomial in T, map from a root to p, q, kappa, s, r, d, E_A, E_B)."""
    J = list(conf)
    T = sp.Symbol("T")
    smooth = [j for j in J if conf[j] == "smooth"]
    sS = sum(SIG[j] for j in smooth)
    cA = mu + 2 * SIG[dbl] + sum(2 * SIG[j] for j in J) - sum(SIG[j] * conf[j][0] for j in J if conf[j] != "smooth")
    cB = mu + 2 * SIG[dbl] + sum(2 * SIG[j] for j in J) - sum(SIG[j] * conf[j][1] for j in J if conf[j] != "smooth")
    lines = []
    if sS != 0:
        lines.append(((T * cA - cB) / (2 * sS * (T ** 2 - 1)), T * (T * cA - cB) / (2 * sS * (T ** 2 - 1))))   # q = T p
        if cA == cB:
            lines.append((T, T))                                    # the conic splits: q = p
        if cA == -cB:
            lines.append((T, -T))                                   # q = -p
    elif cA != 0:
        lines.append((T, T * cB / cA))
    out = []
    for p, q in lines:
        if sp.simplify(p) == 0 or sp.simplify(q) == 0:
            continue
        s = (1 + q ** 2 - p ** 2) / q
        r = (1 + p ** 2 - q ** 2) / p
        if sp.simplify(s) == 0 or sp.simplify(r) == 0:
            continue
        d = ((s ** 2 - 4) / p ** 2 + s ** 2 + r ** 2) / (s * r)
        EA, EB = cA - sS * s, cB - sS * r
        Q = sum(SIG[dbl] * SIG[j] * (2 - (d if conf[j] == "smooth" else sp.Rational(conf[j][0] * conf[j][1], 2))) for j in J)
        num = sp.Poly(sp.numer(sp.together(EA * EB - H - Q)), T)
        if num.degree() >= 1:
            out.append((num, sp.lambdify(T, [p, q, q * EA, s, r, d, EA, EB], "mpmath")))
    return out


def turns_of(s, r, d, p):
    import mpmath as mp
    a = (s + mp.sqrt(s * s - 4)) / 2
    g = (d + (a - 1 / a) / p) / 2
    return a, a / g


def residual(mu, dbl, conf, H, vals):
    """put a root back into the seven equations of the cell"""
    import mpmath as mp
    p, q, kap, s, r, d, EA, EB = vals
    J = list(conf)
    mu = mp.mpf(sp.Rational(mu).p) / sp.Rational(mu).q
    a, b = {}, {}
    for j in J:
        if conf[j] == "smooth":
            a[j], b[j] = turns_of(s, r, d, p)
        else:
            a[j], b[j] = mp.mpf(conf[j][0] // 2), mp.mpf(conf[j][1] // 2)
    u = lambda t: t + 1 / t
    SA = sum(SIG[j] * (u(a[j]) - 2) for j in J) - 2 * SIG[dbl]
    SB = sum(SIG[j] * (u(b[j]) - 2) for j in J) - 2 * SIG[dbl]
    Qv = sum(SIG[dbl] * SIG[j] * (2 - a[j] / b[j] - b[j] / a[j]) for j in J)
    res = [abs((mu - SA) * (mu - SB) - H - Qv)]
    for j in J:
        g = a[j] / b[j]
        res.append(abs((mu - SB) * (a[j] - 1 / a[j]) - kap * (g - 1 / g)))
        res.append(abs((mu - SA) * (b[j] - 1 / b[j]) + kap * (g - 1 / g)))
    return mp.mpf(max(res)), a, b


def roots(f):
    """the roots of a polynomial with rational coefficients, to 60 digits, each distinct root once"""
    import mpmath as mp
    coeffs = [sp.Rational(c) for c in f.all_coeffs()]
    den = sp.ilcm(*[c.q for c in coeffs])
    g = pari.Pol([int(c * den) for c in coeffs])
    g = g / pari.gcd(g, pari.deriv(g))
    num = lambda z: mp.mpf(str(z).replace(" E", "e"))
    c = [mp.mpf(int(x)) for x in reversed(list(pari.Vec(g * pari.denominator(pari.content(g)))))][::-1]
    dc = [x * (len(c) - 1 - k) for k, x in enumerate(c[:-1])]
    out = []
    for z in pari.polroots(g, precision=256):
        z = mp.mpc(num(pari.real(z)), num(pari.imag(z)))
        for _ in range(4):                                         # PARI prints 38 digits; Newton's method gives the rest
            z = z - mp.polyval(c, z) / mp.polyval(dc, z)
        out.append(z)
    return out


def field_equations(mu, dbl=1):
    """every solution of the field equations of the two-site cell at mu = m^2, as polynomials in one unknown"""
    import mpmath as mp
    mp.mp.dps = 60
    J = [i for i in range(4) if i != dbl]
    polys, total, turns_total, kappas = {}, 0, 0, []
    for conf, H in configurations(J):
        nS = sum(1 for j in J if conf[j] == "smooth")
        for num, back in reduced(mu, dbl, conf, H):
            for f, mult in sp.factor_list(num.as_expr())[1]:
                f = sp.Poly(f, sp.Symbol("T"))
                if f.degree() < 1:
                    continue
                good = 0
                for root in roots(f):
                    try:
                        vals = back(root)
                        if min(abs(vals[0]), abs(vals[1]), abs(vals[2])) < mp.mpf(10) ** -25:
                            continue                               # the multiplier 0: a degenerate family, left out
                        if abs(vals[3] ** 2 - 4) < mp.mpf(10) ** -25 or abs(vals[4] ** 2 - 4) < mp.mpf(10) ** -25:
                            continue                               # the smooth point has run into a corner
                        res, a, b = residual(mu, dbl, conf, H, vals)
                    except ZeroDivisionError:
                        continue
                    good += bool(res < mp.mpf(10) ** -30)
                if good == 0:
                    continue
                assert good == f.degree(), (conf, H, f, good)
                key = str(f.as_expr())
                total += f.degree()
                turns_total += f.degree() * 2 ** nS
                polys.setdefault(key, dict(poly=f, configurations=0, smooth=set()))
                polys[key]["configurations"] += 1
                polys[key]["smooth"].add(nS)
                kappas.extend(complex(back(root)[2]) for root in roots(f))
    return polys, total, turns_total, kappas


def groups(polys):
    rows = []
    for key, v in polys.items():
        f = v["poly"]
        n = f.degree()
        coeffs = [sp.Rational(c) for c in f.all_coeffs()]
        den = sp.ilcm(*[c.q for c in coeffs])
        g = pari.Pol([int(c * den) for c in coeffs])
        name = j4.group(g)[0] if n > 2 else ("rational" if n == 1 else f"square root of {pari.core(pari.poldisc(g))}")
        rows.append((n, str(name), v["configurations"], sorted(v["smooth"]), key))
    return sorted(rows, key=lambda r: (r[0], r[4]))


def check_with_fields(mu=sp.Integer(1), dbl=1):
    """at solutions of the reduced equations, compute psi and psibar and test the photon's equation on every edge"""
    import mpmath as mp
    mp.mp.dps = 40
    J = [i for i in range(4) if i != dbl]
    L = tuple(2 if i == dbl else 1 for i in range(4))
    sites, idx = cell(L)
    A, B = sites
    names = {(x, i): sp.Symbol(f"U{idx[x]}{i}") for x in sites for i in range(4)}
    D = nabla(L, names)
    syms = list(names.values())
    Dn = sp.lambdify(syms, D, "numpy")
    dDn = [sp.lambdify(syms, (D.diff(s) * s), "numpy") for s in syms]
    face = 0
    for x in sites:
        for i in range(4):
            for j in range(i + 1, 4):
                F = names[(x, i)] * names[(step(L, x, i), j)] / (names[(step(L, x, j), i)] * names[(x, j)])
                face += SIG[i] * SIG[j] * (2 - F - 1 / F)
    dSn = sp.lambdify(syms, [sp.diff(face, s) * s for s in syms], "numpy")
    tested = passed = skipped = 0
    rng = np.random.default_rng(0)
    for conf, H in configurations(J):
        if tested >= 20:
            break
        cands = []
        for num, back in reduced(mu, dbl, conf, H):
            for root in roots(num):
                try:
                    vals = back(root)
                    if min(abs(vals[0]), abs(vals[1]), abs(vals[2])) < 1e-12 or abs(vals[3] ** 2 - 4) < 1e-12:
                        continue
                    cands.append((vals,) + tuple(residual(mu, dbl, conf, H, vals)))
                except ZeroDivisionError:
                    continue
        for vals, res, a, b in cands:
            if res > 1e-25:
                continue
            h = 1 if H == 4 else -1
            val = {names[(A, dbl)]: 1, names[(B, dbl)]: h}
            for j in J:
                val[names[(A, j)]], val[names[(B, j)]] = complex(a[j]), complex(b[j])
            z = [complex(val[s]) for s in syms]
            Dz = np.array(Dn(*z), dtype=complex)
            m = np.sqrt(complex(mu))
            K = Dz + m * np.eye(32)
            u_, sv, vh = np.linalg.svd(K)
            k = int((sv < 1e-8 * sv[0]).sum())
            if k == 0:
                skipped += 1
                continue
            psi = vh.conj().T[:, -k:] @ (rng.normal(size=k) + 1j * rng.normal(size=k))
            psibar = (u_[:, -k:] @ (rng.normal(size=k) + 1j * rng.normal(size=k))).conj()
            cur = np.array([psibar @ np.array(d(*z), dtype=complex) @ psi for d in dDn])
            grad = np.array(dSn(*z), dtype=complex)
            if np.abs(grad).max() < 1e-9:
                continue
            ratio = (grad.conj() @ cur) / (grad.conj() @ grad)
            tested += 1
            passed += np.abs(cur - ratio * grad).max() < 1e-7 * max(1, np.abs(cur).max())
            break
    print(f"   the current psibar (dD/d turn) psi is a multiple of the gradient of the face sum on all 8 edges at "
          f"{passed} of {tested} solutions (the kernel of D + m has 8 dimensions there; {skipped} roots gave no kernel)")
    return int(passed), tested


def newton_check(mu, kappas, dbl=1, starts=1500):
    """an independent search: Newton's method on the seven equations in the seven unknowns (six turns and the
    multiplier) from random complex starts; every multiplier found must be on the exact list"""
    J = [i for i in range(4) if i != dbl]
    a = sp.symbols("a0:3")
    b = sp.symbols("b0:3")
    kap = sp.Symbol("kappa")
    hits = set()
    rng = np.random.default_rng(1)
    for h in (1, -1):
        u = lambda t: t + 1 / t
        SA = sum(SIG[j] * (u(a[k]) - 2) for k, j in enumerate(J)) - 2 * SIG[dbl]
        SB = sum(SIG[j] * (u(b[k]) - 2) for k, j in enumerate(J)) - 2 * SIG[dbl]
        Q = sum(SIG[dbl] * SIG[j] * (2 - a[k] / b[k] - b[k] / a[k]) for k, j in enumerate(J))
        eqs = [(mu - SA) * (mu - SB) - (h + sp.Rational(1, h) + 2) - Q]
        for k in range(3):
            g = a[k] / b[k]
            eqs += [(mu - SB) * (a[k] - 1 / a[k]) - kap * (g - 1 / g), (mu - SA) * (b[k] - 1 / b[k]) + kap * (g - 1 / g)]
        X = [a[0], b[0], a[1], b[1], a[2], b[2], kap]
        F = sp.lambdify(X, eqs, "numpy")
        Jm = sp.lambdify(X, sp.Matrix(eqs).jacobian(X), "numpy")
        for _ in range(starts):
            z = rng.normal(size=7) * 1.5 + 1j * rng.normal(size=7) * 1.5
            for it in range(80):
                try:
                    dz = np.linalg.solve(np.array(Jm(*z), dtype=complex), -np.array(F(*z), dtype=complex))
                except Exception:
                    break
                z = z + dz
                if not np.all(np.isfinite(z)) or np.abs(z).max() > 1e6:
                    break
                if np.abs(dz).max() < 1e-13:
                    if np.abs(z[:6]).min() > 1e-8 and np.abs(np.array(F(*z))).max() < 1e-9 and abs(z[6]) > 1e-7:
                        hits.add((h, complex(round(z[6].real, 7), round(z[6].imag, 7))))
                    break
    on = sum(1 for h, k in hits if any(abs(k - c) < 1e-5 for c in kappas))
    return on, len(hits), len({(round(c.real, 7), round(c.imag, 7)) for c in kappas})


def main():
    random.seed(7)
    result = {}
    print("1. the equation P of the electron on seven cells")
    result["cells"] = cells()
    print("2. the cell of two sites")
    result["identity"] = identity()
    print("3. the field equations, checked with psi and psibar")
    result["fields"] = check_with_fields()
    print("4. the solutions of the field equations on the cell of two sites (doubled direction in space)")
    result["solutions"] = {}
    tally = [0, 0]
    for mu in (sp.Integer(1), sp.Integer(2), sp.Integer(4), sp.Rational(1, 4)):
        t = time.time()
        polys, total, turns_total, kappas = field_equations(mu)
        rows = groups(polys)
        by = {}
        for n, name, k, sm, key in rows:
            by.setdefault((n, name if n > 2 else ("rational" if n == 1 else "square root")), []).append(key)
        full = sum(1 for n, name, *_ in rows if n > 2 and j4.is_full(name, n))
        big = sum(1 for n, *_ in rows if n > 2)
        tally[0] += full; tally[1] += big
        print(f"   mu = {mu}: {total} solutions as values of (s, r, d), {turns_total} as turns; {len(rows)} polynomials; "
              f"full symmetric group at {full} of {big} of degree above 2  ({time.time() - t:.0f} s)")
        for (n, name), keys in sorted(by.items()):
            print(f"      degree {n}: {len(keys)} polynomials, group {name}")
        on, hits, distinct = newton_check(mu, kappas) if mu == 1 else (None, None, None)
        if hits:
            print(f"      Newton's method from random starts: {on} of {hits} multipliers found are on the exact list of {distinct}")
        result["solutions"][str(mu)] = dict(total=total, turns=turns_total, newton=[on, hits, distinct],
                                            polynomials=[dict(degree=n, group=name, configurations=k, smooth=sm, poly=key)
                                                         for n, name, k, sm, key in rows])
    print(f"   full symmetric group at {tally[0]} of {tally[1]} polynomials of degree above 2")
    result["full"] = tally
    json.dump(result, open(os.path.join(HERE, "qed4d.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
