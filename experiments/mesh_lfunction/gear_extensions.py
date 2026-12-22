"""Gear counting with the full mesh derivative: the equation in the labels, its field, and its L-function.

The system. A rotor of 4 parts (1, e_0, e_1, e_0 e_1) on a plane whose two steps obey T_0 T_1 = z T_1 T_0 with z an N-th
root of 1: a gear of N teeth. The steps are arrays of N rows, T_0 = X_1 (shift), T_1 = X_2 diag(z^x). The labels are the
N-th powers Y_i = X_i^N, which commute with everything. With 3 teeth and the clock and shift of SU(3) as the arrays,
this is the quark in the gear of the centre, built by A^A alone (mining/strong-su3, background B).

The equation. nabla = sum of wedge_i (T_i - 1) + contract_i (1 - 1/T_i), the full derivative of ga.py, and
nabla^2 psi = (s - 4) psi with s the energy left for the plane (s = M - u_3 - u_4 on the 4D mesh). Source: ga.nabla.
Limit: with no gear (N = 1) the equation is s = u_1 + u_2.

Part 1. The condition for a solution depends on the labels through tau = Y_1 + 1/Y_1 + Y_2 + 1/Y_2 alone, and it is

    [(tau - a_N(s))^2 - d_N(s)]^2 = 0,      d_N(s) = (2 sin(2 pi / N))^2 (16 - s^2) h_N(s)^2

with a_N and h_N polynomials whose coefficients lie in the real field of the N-th roots of 1, Q(cos(2 pi / N)). With
hopping alone the condition is (tau - a_N^hop(s))^4 = 0: no square root. The full derivative adds one:

    K(N, s) = Q(cos(2 pi / N)) ( sin(2 pi / N) sqrt(16 - s^2) )

Part 2. The top row of the gear count. For each value of tau the labels lie on the square net x + 1/x + y + 1/y = tau,
an elliptic curve E_tau: y^2 = x (x^2 + (tau^2 / 4 - 2) x + 1). The equation of the gear is this curve at
tau = a_N(s) +- sqrt(d_N(s)): one elliptic curve over K(N, s). Its L-function has 4 numbers for each prime when K is a
quadratic field. Checked: the count of label pairs modulo p against 2 (p - 3) - a_P - a_P' at the primes that split.

Part 3. The curves are looked up in the LMFDB.

Part 4. A constant: the mean of log |P| over the labels at s = 4 with 3 teeth is 2 m(22), against L'(E_22, 0).

Run:  python3 gear_extensions.py            (about 3 minutes; needs the LMFDB mirror for part 3)
"""
import json
import math
import os
import sys
from fractions import Fraction as Fr

import cypari
import mpmath as mp
import numpy as np
import sympy as sp

import ga

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
HERE = os.path.dirname(os.path.abspath(__file__))
pari = cypari.pari
pari.allocatemem(2 * 10 ** 9)
mp.mp.dps = 100
S, CC = sp.symbols("s c")
W = [mp.matrix(ga.wedge(2, i).tolist()) for i in range(2)]
C = [mp.matrix(ga.contract(2, i).tolist()) for i in range(2)]


def kron(a, b):
    out = mp.matrix(a.rows * b.rows, a.cols * b.cols)
    for i in range(a.rows):
        for j in range(a.cols):
            if a[i, j] != 0:
                for k in range(b.rows):
                    for l in range(b.cols):
                        out[i * b.rows + k, j * b.cols + l] = a[i, j] * b[k, l]
    return out


def condition(N, s, X1, X2, full=True, turns=1):
    """det((s - 4) - nabla^2) on the cell of N sites; the gear is z^turns"""
    z = mp.exp(2j * mp.pi * turns / N)
    T0, T1 = mp.matrix(N, N), mp.matrix(N, N)
    for x in range(N):
        T0[x, (x + 1) % N] = X1
        T1[x, x] = X2 * z ** x
    I = mp.eye(N)
    T, Ti = [T0, T1], [T0 ** -1, T1 ** -1]
    if full:
        D = mp.matrix(4 * N, 4 * N)
        for i in range(2):
            D += kron(W[i], T[i] - I) + kron(C[i], I - Ti[i])
        D2 = D * D
    else:
        D2 = kron(mp.eye(4), T0 + Ti[0] + T1 + Ti[1] - 4 * I)
    return mp.det((s - 4) * mp.eye(4 * N) - D2)


def solve_poly(xs, ys):
    n = len(xs)
    return list(mp.lu_solve(mp.matrix([[x ** (n - 1 - j) for j in range(n)] for x in xs]), mp.matrix(ys)))


def centre_and_root(N, s, full=True):
    """the condition as a polynomial of degree 4 in tau: [(tau - a)^2 - d]^2; returns a, d and the error of that form"""
    xs, ys = [], []
    for X1 in (mp.mpf(2), mp.mpf(3), mp.mpf(3) / 2, mp.mpf(5) / 2, mp.mpf(4), mp.mpf(5)):
        xs.append(X1 ** N + X1 ** -N + 2)
        ys.append(mp.re(condition(N, s, X1, mp.mpf(1), full)))
    co = solve_poly(xs, ys)                       # degree 5 allowed; the top coefficient must vanish
    lead, co = co[0], co[1:]
    b = co[1] / 2
    c = (co[2] - b * b) / 2
    err = max(abs(lead), abs(co[0] - 1), abs(co[3] - 2 * b * c) / (1 + abs(co[3])), abs(co[4] - c * c) / (1 + abs(co[4])))
    return -b / 2, b * b / 4 - c, err


def in_field(x, N):
    """x as a rational combination of powers of c = 2 cos(2 pi / N)"""
    deg = sp.totient(N) // 2 if N > 2 else 1
    if abs(x) < mp.mpf(10) ** -50:
        return sp.Integer(0)
    c = 2 * mp.cos(2 * mp.pi / N)
    rel = mp.pslq([x] + [c ** k for k in range(deg)], maxcoeff=10 ** 9, maxsteps=10 ** 5)
    assert rel is not None and rel[0] != 0, (N, x)
    return sum(sp.Rational(-rel[k + 1], rel[0]) * CC ** k for k in range(deg))


def structure(Ns=(2, 3, 4, 5, 6, 7, 8, 9)):
    out = {}
    for N in Ns:
        beta = (2 * mp.sin(2 * mp.pi / N)) ** 2
        ss = [mp.mpf(k) / 2 + mp.mpf(1) / 3 for k in range(-(N + 2), N + 3)]
        vals = [centre_and_root(N, s) for s in ss]
        form = float(max(v[2] for v in vals))
        a = solve_poly(ss[: N + 1], [v[0] for v in vals[: N + 1]])
        ea = abs(sum(c * ss[-1] ** (N - j) for j, c in enumerate(a)) - vals[-1][0])
        A = sum(in_field(c, N) * S ** (N - j) for j, c in enumerate(a))
        hop = [centre_and_root(N, s, full=False) for s in ss[: N + 1]]
        ah = solve_poly(ss[: N + 1], [v[0] for v in hop])
        AH = sum(in_field(c, N) * S ** (N - j) for j, c in enumerate(ah))
        dh = max(abs(v[1]) for v in hop)
        row = dict(a=str(sp.expand(A)), a_hopping=str(sp.expand(AH)), d_hopping=float(dh), form=float(form), a_error=float(ea))
        if N == 2:
            row.update(h="0", rule=float(max(abs(v[1]) for v in vals)))
        else:
            # h_N = sqrt(d / (beta (16 - s^2))) must be a polynomial of degree N - 3, up to a sign fixed at the first point
            q = [v[1] / (beta * (16 - s * s)) for v, s in zip(vals, ss)]
            h2 = solve_poly(ss[: 2 * N - 5], q[: 2 * N - 5])
            e2 = abs(sum(c * ss[-1] ** (2 * N - 6 - j) for j, c in enumerate(h2)) - q[-1])
            H2 = sp.expand(sum(in_field(c, N) * S ** (2 * N - 6 - j) for j, c in enumerate(h2)))
            # the formal square root of the polynomial, coefficient by coefficient, and what is left over
            k = N - 3
            h = [mp.sqrt(h2[0])]
            for j in range(1, k + 1):
                h.append((h2[j] - sum(h[i] * h[j - i] for i in range(1, j))) / (2 * h[0]))
            sq = [sum(h[i] * h[j - i] for i in range(max(0, j - k), min(j, k) + 1)) for j in range(2 * k + 1)]
            left = max(abs(x - y) for x, y in zip(sq, h2)) / max(abs(x) for x in h2)
            square = left < mp.mpf(10) ** -60
            row["h"] = str(sp.expand(sum(in_field(c / h[0], N) * S ** (k - j) for j, c in enumerate(h))))
            row["h_lead_squared"] = str(in_field(h2[0], N))
            fac = float(left)
            row.update(h_squared=str(H2), rule=float(e2), square=bool(square), factors=str(fac))
        out[N] = row
        print(f"  N = {N}: form [(tau - a)^2 - d]^2 to {float(form):.0e};  hopping alone: d = {float(dh):.0e}, a = {sp.expand(AH)}")
        print(f"         full derivative: a = {sp.expand(A)}")
        if N > 2:
            print(f"         d / ((2 sin(2 pi / N))^2 (16 - s^2)) = {row['h_squared']}   (a polynomial to {row['rule']:.0e})\n         = {row['h_lead_squared']} ({row['h']})^2: {row['square']}, left over {fac:.0e}",
                  flush=True)
        else:
            print(f"         d = 0 to {row['rule']:.0e}")
    return out


# ---- part 2 and 3: the curve over K(N, s), the count modulo p, the LMFDB ------------------------------------------------------------
FORMS = {            # a_N(s), and sqrt(d_N) = g_N(s) sqrt(r_N (16 - s^2)), for the gears with rational coefficients
    3: (lambda s: Fr(s) ** 3 - Fr(21, 2) * s, lambda s: Fr(3, 2), 3),
    4: (lambda s: Fr(s) ** 4 - 12 * Fr(s) ** 2, lambda s: 4 * Fr(s), 1),
    6: (lambda s: Fr(s) ** 6 - 15 * Fr(s) ** 4 + Fr(39, 2) * Fr(s) ** 2 + 4, lambda s: 3 * Fr(s) * (Fr(s) ** 2 - Fr(3, 2)), 3),
}


def squarefree(n):
    """n = f^2 m with m squarefree; returns (f, m)"""
    if n == 0:
        return 0, 1
    f, m, sign = 1, abs(n), (1 if n > 0 else -1)
    p = 2
    while p * p <= m:
        while m % (p * p) == 0:
            m //= p * p
            f *= p
        p += 1
    return f, sign * m


def label_count(p, a, d):
    """the number of label pairs (Y_1, Y_2) modulo p with (tau - a)^2 = d"""
    inv = [0] + [pow(y, p - 2, p) for y in range(1, p)]
    c = np.zeros(p, dtype=np.int64)
    for y in range(1, p):
        c[(y + inv[y]) % p] += 1
    n = np.zeros(p, dtype=np.int64)
    full = np.convolve(c, c)
    n[: p] += full[: p]
    n[: p - 1] += full[p:]
    i2 = pow(2, p - 2, p)
    am = a.numerator * pow(a.denominator, p - 2, p) % p
    dm = d.numerator * pow(d.denominator, p - 2, p) % p
    return int(sum(n[t] for t in range(p) if ((t - am) ** 2 - dm) % p == 0)), n


def curve_case(N, s, primes, lookup):
    a_of, g_of, r = FORMS[N]
    a, g = a_of(s), g_of(s)
    f, m = squarefree(r * (16 - s * s))
    g = g * f                                             # sqrt(d) = g sqrt(m), m squarefree
    d = g * g * m
    row = dict(N=N, s=s, a=str(a), d=str(d))
    if m == 1 or g == 0:
        taus = sorted({a + g, a - g})
        row["field"] = "Q"
        row["tau"] = [str(t) for t in taus]
        curves = []
        for t in taus:
            if t in (0, 4, -4):
                curves.append("no curve (tau = %s is an edge of the square net)" % t)
                continue
            pari(f"Eq = ellminimalmodel(ellinit([0, ({t})^2/4 - 2, 0, 1, 0]));")
            cond = int(pari("ellglobalred(Eq)[1]"))
            ainvs = [int(pari(f"Eq[{i}]")) for i in range(1, 6)]
            lab = lookup("Q", cond, ainvs)
            curves.append(dict(tau=str(t), conductor=cond, ainvs=ainvs, label=lab))
        row["curves"] = curves
        ok = tried = 0
        for p in primes:
            if any(isinstance(c, dict) and c["conductor"] % p == 0 for c in curves) or p in (2, 3):
                continue
            _, n = label_count(p, a, d)
            for t in taus:
                if t in (0, 4, -4) or t.denominator % p == 0:
                    continue
                tm = t.numerator * pow(t.denominator, p - 2, p) % p
                ap = int(pari(f"ellap(ellinit([0, Mod({tm},{p})^2/4 - 2, 0, 1, 0]), {p})"))
                tried += 1
                ok += int(n[tm]) == p - 3 - ap
        row["count"] = (ok, tried)
        return row
    disc = m if m % 4 == 1 else 4 * m
    row["field"] = f"Q(sqrt({m}))"
    row["field_label"] = f"2.{2 if m > 0 else 0}.{abs(disc)}.1"
    if m % 4 == 1:
        pari(f"K = nfinit(w^2 - w - ({(m - 1) // 4})); rt = 2*w - 1;")
    else:
        pari(f"K = nfinit(w^2 - ({m})); rt = w;")
    pari(f"t = Mod({a} + ({g})*rt, K.pol); E = ellinit([0, t^2/4 - 2, 0, 1, 0], K);")
    pari("gr = ellglobalred(E);")
    norm = int(pari("idealnorm(K, gr[1])"))
    jv = pari("nfalgtobasis(K, E.j)")
    jstr = ",".join(str(jv[i]) for i in range(2))
    row.update(tau=f"{a} +- {g} sqrt({m})", conductor_norm=norm, j=jstr)
    row["label"] = lookup(row["field_label"], norm, jstr)
    ok = tried = 0
    for p in primes:
        # at a prime that divides g the two roots tau coincide modulo p; such primes are left out
        if norm % p == 0 or p in (2, 3) or disc % p == 0 or g.denominator % p == 0 or a.denominator % p == 0 or g.numerator % p == 0:
            continue
        cnt, _ = label_count(p, a, d)
        if int(pari(f"kronecker({disc}, {p})")) == 1:
            want = 2 * (p - 3) - int(pari(f"P = idealprimedec(K, {p}); ellap(E, P[1]) + ellap(E, P[2])"))
        else:
            want = 0
        tried += 1
        ok += cnt == want
    row["count"] = (ok, tried)
    return row


def make_lookup():
    try:
        from route import identify as idn
        idn._query("SELECT 1", ())
    except Exception as e:                                   # the mirror is not reachable
        print("   LMFDB mirror not reachable:", e)
        return lambda field, norm, key: "not looked up"

    def lookup(field, norm, key):
        if field == "Q":
            r = idn._query("SELECT lmfdb_label, ainvs FROM ec_curvedata WHERE conductor = %s", (norm,))
            for lab, ainvs in r or []:
                if [int(x) for x in ainvs] == key:
                    return lab
            return "not in the LMFDB" if norm > 500000 else "not found"
        r = idn._query("SELECT label, jinv FROM ec_nfcurves WHERE field_label = %s AND conductor_norm = %s", (field, norm))
        for lab, jinv in r or []:
            if jinv.replace(" ", "") == key.replace(" ", ""):
                return lab
        have = idn._query("SELECT max(conductor_norm) FROM ec_nfcurves WHERE field_label = %s", (field,))
        top = have[0][0] if have and have[0][0] else None
        return f"not in the LMFDB (its curves over this field stop at norm {top})" if top else "not in the LMFDB (no curves over this field)"
    return lookup


def boyd(k):
    """m(k) against L'(E_k, 0)"""
    kk = mp.mpf(k)
    m = mp.log(kk) - 2 / kk ** 2 * mp.hyper([1, 1, mp.mpf(3) / 2, mp.mpf(3) / 2], [2, 2, 2], 16 / kk ** 2)
    pari(f"default(realprecision, 40); Eb = ellminimalmodel(ellinit([0, {k}^2/4 - 2, 0, 1, 0]));")
    lp = mp.mpf(str(pari("lfun(Eb, 0, 1)")))
    cond = int(pari("ellglobalred(Eb)[1]"))
    ratio = lp / m
    near = Fr(str(mp.nstr(ratio, 30))).limit_denominator(1000)
    return dict(k=k, m=str(m)[:42], Lprime=str(lp)[:42], conductor=cond, ratio=str(ratio)[:42], ratio_fraction=str(near),
                error=float(abs(ratio - mp.mpf(near.numerator) / near.denominator)))


def main():
    out = {}
    print("Part 1. The condition for a solution in a gear of N teeth, with the full derivative; c = 2 cos(2 pi / N).")
    for s_, X1, X2 in ((mp.mpf(1) / 3, mp.mpf(2), mp.mpf(3) / 2), (mp.mpf(5), mp.mpf(1) / 2, mp.mpf(3))):
        tau = X1 ** 3 + X1 ** -3 + X2 ** 3 + X2 ** -3
        G = (2 * tau - 2 * s_ ** 3 + 21 * s_) ** 2 - 27 * (16 - s_ ** 2)
        print(f"  3 teeth against the quark's equation of mining/strong-su3: {mp.nstr(abs(condition(3, s_, X1, X2) / (G ** 2 / 16) - 1), 3)}")
    w1 = mp.mpf(2) ** 5 + mp.mpf(2) ** -5
    Y1, Y2 = [(v + mp.sqrt(v * v - 4)) / 2 for v in (w1 + 2 - mp.mpf(5) / 2, mp.mpf(5) / 2)]
    dep = abs(condition(5, mp.mpf(7) / 5, mp.mpf(2), mp.mpf(1)) / condition(5, mp.mpf(7) / 5, mp.root(Y1, 5), mp.root(Y2, 5)) - 1)
    print(f"  the labels enter through tau alone (5 teeth, two label pairs with one sum): {mp.nstr(dep, 3)}")
    out["structure"] = structure()

    print("Part 2 and 3. The curve over K(N, s), the count of label pairs modulo p, and the LMFDB.")
    lookup = make_lookup()
    primes = [p for p in range(5, 200) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
    rows = []
    for N, srange in ((3, range(0, 9)), (4, range(1, 9)), (6, range(1, 6))):
        for s in srange:
            if N == 3 and s == 4 or N == 4 and s == 4:
                pass
            r = curve_case(N, s, primes, lookup)
            rows.append(r)
            if r["field"] == "Q":
                desc = "; ".join(c if isinstance(c, str) else f"tau = {c['tau']}: conductor {c['conductor']}, {c['label']}" for c in r["curves"])
            else:
                desc = f"tau = {r['tau']}; conductor norm {r['conductor_norm']}; {r['label']}"
            print(f"  N = {N}, s = {s}: K = {r['field']};  {desc};  count modulo p: {r['count'][0]} of {r['count'][1]}", flush=True)
    out["curves"] = rows
    print("Part 4. A constant.")
    out["boyd"] = []
    for N, k in ((3, 22), (4, 64), (6, 572)):
        b = boyd(k)
        out["boyd"].append(b)
        print(f"  {N} teeth, s = 4, tau = {k} twice: mean of log |P| = 2 m({k}), m({k}) = {b['m'][:24]};  L'(E, 0) = {b['Lprime'][:24]}"
              f" (conductor {b['conductor']});  L' / m = {b['ratio'][:24]} = {b['ratio_fraction']} to {b['error']:.0e}")
    json.dump(out, open(os.path.join(HERE, "gear_extensions.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
