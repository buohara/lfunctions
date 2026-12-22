"""One and two loops of SU(3) with a character of the level inside the sum: the swap of the levels, the field of
the square root of -2, and an L-function of degree 4.

Frame (user, 22 December 2026). A character inside a sum picks a term, as z^-k does for Cauchy. `three_kinds.py`
sorted the stretches of SU(3), eigenvalues x, y, z modulo p with x y z = 1, by the level of the action

    t = (1 + x)(1 + y)(1 + z) = E + 2,        n_t = the number of stretches at the level t,

and found that two loops together (the sum of n_t^2) hold the form 6.4.a.a. Here a character chi of the level t goes
inside the sums of one loop and of two loops.

Where the equation comes from, and its checks. The level t is the action x + y + z + 1/x + 1/y + 1/z plus 2. Check
of the limit: without a character the sum of n_t^2 is the formula of `three_kinds.py`. Check of the model: n_t =
p - 5 - a_t with a_t the number of Frobenius of the curve y^2 + (1 - c) x y - b y = x^3 - b x^2, c = -1/(t + 1),
b = c + c^2 (the curve with a point of order 6), at every level but t = 0, 8, -1.

What is computed.
 1. The swap. n_t = n_(-8/t) for every level (it exchanges t = 0 with infinity and 8 with -1).
 2. The rule that follows. For a character chi of the level, with P(chi) = sum over t of chi(t) (a_t^2 - p) (the
    two levels t = 8, -1 enter with a_t^2 - p replaced by 1): P(chi) = chi(-8) times its conjugate. For the square
    character eta this is P = eta(-2) P, so P = 0 at every prime where -2 is not a square. Orders 2, 3, 4, 6.
 3. One loop with the square character: sum of eta(t) a_t = - eta(-1) c_p, with c_p the coefficient of the form
    8.3.d.a, the form of weight 3 with the symmetry of the square root of -2.
 4. Two loops with the square character. The sum over the field of p and of p^2 numbers gives four numbers of
    Frobenius of size p^(3/2) at each prime; the sum over p^3 numbers tests them at p = 11 and 17. Where -2 is a
    square the four numbers are two pairs with whole sums A and B. The factors are looked up in the LMFDB.
 5. The L-function of degree 4 built from the factors: the factor at 3 from counts over 3, 9, .., 729 numbers, the
    conductor from the mirror symmetry, and the values. The candidates for the gap over the pole (6.278(218)) and
    for the ratio 2++/0++ (1.437(11)) are named in `values` before the comparison.
 6. A character of the eigenvalues in place of the level: the sum of |n_t(chi)|^2 for the square characters.
 7. The swap as a duality: the free square net has the swap E -> 16/E, whose fixed levels are its massless points;
    the swap of SU(3) exchanges the identity with the centre and has no real fixed level.

Run:  python3 two_loop_character.py [bound on p, default 400]     (about 2 minutes at 400 and 22 at 1000; needs cypari
      and the LMFDB copy)
      python3 two_loop_character.py values                         (part 5 alone, from the saved factors; 10 seconds)
"""
import json
import math
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from route import count, identify  # noqa: E402

GP = r"""
lev(t) = my(c = -1/(t+1), b = c + c^2); ellinit([1 - c, -b, -b, 0, 0]);
F1(p) = my(s = 0); for(t = 1, p - 1, if(t == 8 % p || t == p - 1, next); s += kronecker(t, p) * ellap(lev(Mod(t, p)))); s + kronecker(-3, p) * (kronecker(8, p) + kronecker(-1, p));
S1(p) = my(s = 0, a); for(t = 1, p - 1, if(t == 8 % p || t == p - 1, next); a = ellap(lev(Mod(t, p))); s += kronecker(t, p) * (a^2 - p)); s + kronecker(8, p) + kronecker(-1, p);
S2(p) = my(q = p^2, g = ffprimroot(ffgen(q)), L = fflog(-8*g^0, g), s = 0, t = g^0, e = 1, j2, j3, j4, a); for(j = 0, q - 2, j2 = (p*j) % (q-1); j3 = (L-j) % (q-1); j4 = (p*j3) % (q-1); if(j <= j2 && j <= j3 && j <= j4 && t != 8 && t != -1, a = ellap(lev(t)); s += e * #Set([j, j2, j3, j4]) * (a^2 - q)); t = t*g; e = -e); s + 2;
"""


def level_counts(p):
    """n_t for t = 0 .. p - 1, by plain enumeration of the stretches, and the tables used with it"""
    x = np.arange(1, p)
    inv = np.zeros(p, dtype=np.int64)
    inv[1:] = [pow(int(u), -1, p) for u in x]
    X, Y = np.meshgrid(x, x, indexing="ij")
    T = ((1 + X) * (1 + Y) % p) * (1 + inv[(X * Y) % p]) % p
    return np.bincount(T.ravel(), minlength=p), inv, (X, Y, T)


def level_counts_field(p, k):
    """n_t over the field of p^k numbers, for t = g^j, and the logarithms of 8 and -1"""
    F = count.Field(p, k)
    q = F.q
    s = F.add(F.exp, np.full(q - 1, 1))
    L1 = np.where(s == 0, -1, F.log[s])                      # log(1 + g^j), -1 where 1 + g^j = 0
    n = np.zeros(q - 1, dtype=np.int64)
    idx = np.arange(q - 1)
    for i in range(q - 1):
        if L1[i] < 0:
            continue
        lk = L1[(-i - idx) % (q - 1)]
        ok = (L1 >= 0) & (lk >= 0)
        n += np.bincount((L1[i] + L1[ok] + lk[ok]) % (q - 1), minlength=q - 1)
    return n, int(F.log[8 % p]), int(F.log[p - 1]), q


def two_loop_field(p, k):
    """sum of eta(t) (a_t^2 - q) over the field of p^k numbers, by enumeration; the two levels 8, -1 enter as eta(t)"""
    n, l8, lm1, q = level_counts_field(p, k)
    eta = np.where(np.arange(q - 1) % 2 == 0, 1, -1)
    good = np.ones(q - 1, dtype=bool)
    good[[l8, lm1]] = False
    a = (q - 5 - n).astype(object)
    return int((eta[good] * (a[good] ** 2 - q)).sum()) + int(eta[l8]) + int(eta[lm1])


def main():
    bound = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    import cypari
    pari = cypari.pari
    pari.allocatemem(2 * 10 ** 9)
    for line in GP.strip().splitlines():
        pari(line.rstrip(";"))
    out = {}

    # 1. the swap and the model
    ok_swap = ok_model = n_lev = 0
    for p in sp.primerange(5, 200):
        p = int(p)
        n, inv, _ = level_counts(p)
        for t in range(1, p):
            if t in (8 % p, p - 1):
                continue
            n_lev += 1
            ok_swap += n[t] == n[(-8 * inv[t]) % p]
            ok_model += int(pari(f"ellap(lev(Mod({t},{p})))")) == p - 5 - n[t]
    print(f"1. The swap n_t = n_(-8/t): {ok_swap} of {n_lev} levels, p = 5 .. 199.  The curve with a point of order 6: {ok_model} of {n_lev}")
    print(f"   by hand at p = 7: n_t at t = 1 .. 6 is {[int(v) for v in level_counts(7)[0][1:]]}; -8/t swaps 2 with 3 and 4 with 5")
    out["swap"] = [int(ok_swap), n_lev]
    out["model"] = [int(ok_model), n_lev]

    # 2. the rule P(chi) = chi(-8) conj P(chi), orders 2, 3, 4, 6
    rule = {d: [0, 0] for d in (2, 3, 4, 6)}
    zero = [0, 0]
    for p in sp.primerange(5, 300):
        p = int(p)
        n, inv, _ = level_counts(p)
        g = int(sp.primitive_root(p))
        log = np.zeros(p, dtype=np.int64)
        v = 1
        for k in range(p - 1):
            log[v] = k
            v = v * g % p
        a = (p - 5 - n).astype(float)
        good = np.ones(p, dtype=bool)
        good[[0, 8 % p, p - 1]] = False
        for d in rule:
            if (p - 1) % d:
                continue
            chi = np.exp(2j * np.pi * (log % d) / d)
            P = (chi[good] * (a[good] ** 2 - p)).sum() + chi[8 % p] + chi[p - 1]
            rule[d][1] += 1
            rule[d][0] += abs(P * P - chi[(-8) % p] * abs(P) ** 2) < 1e-6 * max(1.0, abs(P) ** 2)
            if d == 2 and p % 8 in (5, 7):
                zero[1] += 1
                zero[0] += abs(P) < 1e-6
    print("2. P(chi) = chi(-8) times its conjugate: " + ", ".join(f"order {d}: {int(v[0])} of {v[1]}" for d, v in rule.items()))
    print(f"   square character, primes where -2 is not a square (p = 5, 7 modulo 8): P = 0 at {int(zero[0])} of {zero[1]}")
    out["rule"] = {str(d): [int(v[0]), v[1]] for d, v in rule.items()}
    out["zero"] = [int(zero[0]), zero[1]]

    # 3, 4. the square character: one loop and two loops, over p and p^2
    c8 = [int(x) for x in pari(f"mfcoefs(mfeigenbasis(mfinit([8,3,-8],0))[1], {bound})")]
    primes = [int(p) for p in sp.primerange(5, bound)]
    ok_one = whole = split = mod48 = 0
    table, euler = [], {}
    for p in primes:
        f1, s1, s2 = int(pari(f"F1({p})")), int(pari(f"S1({p})")), int(pari(f"S2({p})"))
        ok_one += f1 == -(1 if p % 4 == 1 else -1) * c8[p]
        r1, r2 = -s1, -s2
        e2 = (r1 * r1 - r2) // 2
        euler[p] = [1, -r1, e2, -p ** 3 * r1, p ** 6]
        row = {"p": p, "one loop": f1, "trace": r1, "e2": e2}
        if p % 8 in (1, 3):
            split += 1
            disc = r1 * r1 - 4 * (e2 - 2 * p ** 3)
            rt = math.isqrt(disc) if disc >= 0 else -1
            if rt * rt == disc:
                whole += 1
                row["A"], row["B"] = (r1 + rt) // 2, (r1 - rt) // 2
                mod48 += (row["A"] - row["B"]) % 48 == 0
        table.append(row)
    print(f"3. One loop with the square character = - eta(-1) c_p(8.3.d.a): {ok_one} of {len(primes)} primes, p = 5 .. {primes[-1]}")
    print("4. Two loops with the square character: four numbers of size p^(3/2) at each prime")
    print("   p     trace    second coefficient     the two whole sums where -2 is a square")
    for row in table[:16]:
        ab = f"{row['A']}, {row['B']}" if "A" in row else ""
        print(f"   {row['p']:3d}  {row['trace']:6d}  {row['e2']:12d}          {ab}")
    print(f"   two whole sums A and B: {whole} of {split} primes with -2 a square;  A = B modulo 48: {mod48} of {split}")
    third = []
    for p in (11, 17):
        e1, e2 = euler[p][1] * -1, euler[p][2]
        pred = e1 ** 3 - 3 * e1 * e2 + 3 * p ** 3 * e1
        third.append((p, pred, -two_loop_field(p, 3)))
    print("   the sum over p^3 numbers, predicted from p and p^2 and then counted: "
          + ";  ".join(f"p = {p}: {a} and {b}" for p, a, b in third) + f"   ({sum(a == b for _, a, b in third)} of {len(third)})")
    hits = identify.lfunctions(4, 3, {p: euler[p] for p in (5, 7, 11, 13)})
    hits5 = identify.lfunctions(4, 3, {5: euler[5], 7: euler[7]})
    print(f"   LMFDB, degree 4, weight 3, with these factors at 5, 7, 11, 13: {hits};  at 5 and 7 alone: {hits5}")
    out["one loop"] = [ok_one, len(primes)]
    out["whole pairs"] = [whole, split]
    out["mod 48"] = [mod48, split]
    out["third power"] = third
    out["lmfdb"] = hits
    out["table"] = table

    # 6. a character of the eigenvalues
    print("6. The square character of one eigenvalue in place of the level: sum over t of n_t(chi)^2")
    eig = []
    for p in sp.primerange(5, 60):
        p = int(p)
        _, _, (X, Y, T) = level_counts(p)
        eta = np.array([0] + [1 if pow(t, (p - 1) // 2, p) == 1 else -1 for t in range(1, p)])
        vals = []
        for w in (eta[X], eta[Y], eta[X] * eta[Y]):
            nt = np.bincount(T.ravel(), weights=w.ravel().astype(float), minlength=p)
            vals.append(int(round(float((nt[1:] ** 2).sum()))))
        eig.append((p, vals))
    print("   " + ",  ".join(f"p = {p}: {v[0]}" for p, v in eig[:8]))
    print(f"   the three square characters give the same sum: {sum(len(set(v)) == 1 for _, v in eig)} of {len(eig)} primes;"
          f"  sum / p^2 at the last primes: " + ", ".join(f"{v[0] / p ** 2:.2f}" for p, v in eig[-4:]))
    out["eigenvalue characters"] = eig
    json.dump(json.loads(json.dumps(out, default=int)), open(os.path.join(HERE, "two_loop_character.json"), "w"), indent=0)
    values()


def values():
    """part 5: the L-function of degree 4 from the saved factors, its conductor, its values, and the comparison"""
    import cypari
    pari = cypari.pari
    pari.allocatemem(2 * 10 ** 9)
    path = os.path.join(HERE, "two_loop_character.json")
    out = json.load(open(path))
    tab = out["table"]
    top = max(r["p"] for r in tab)
    print(f"5. The L-function of degree 4, from the factors at the primes 5 .. {top}")

    # the factor at 3, from counts over the fields of 3, 9, ..., 729 numbers
    X = []
    for k in range(1, 7):
        n, _, lm1, q = level_counts_field(3, k)
        eta = np.where(np.arange(q - 1) % 2 == 0, 1, -1)
        good = np.ones(q - 1, dtype=bool)
        good[lm1] = False                                    # 8 = -1 modulo 3: one level left out
        a = (q - 5 - n).astype(object)
        X.append(-int((eta[good] * (a[good] ** 2 - q)).sum()))
    pw = [-4, (-4) ** 2 - 54]
    for k in range(3, 7):
        pw.append(-4 * pw[-1] - 27 * pw[-2])
    ok3 = sum(X[k] == pw[k] + 3 ** (k + 1) for k in range(6))
    print(f"   at p = 3, over 3, 9, .., 729 numbers: the sums are {X}")
    print(f"   they are x^k + y^k + 3^k with x + y = -4 and x y = 27: {ok3} of 6.  Factor (1 + 4T + 27T^2)(1 - 3T)")

    pari(f"FAC = Map(); M = {top}")
    for r in tab:
        p = r["p"]
        pari(f"mapput(FAC, {p}, {[1, -r['trace'], r['e2'], -p ** 3 * r['trace'], p ** 6]})")
    pari("an = direuler(p = 2, M, if(p == 2, 1, if(p == 3, 1/((1+4*x+27*x^2)*(1-3*x)), 1/Pol(Vecrev(mapget(FAC, p))))))")
    pari("default(realbitprecision, 40)")
    scan = []
    for a2 in range(3, 15):
        for b3 in range(0, 3):
            N = 2 ** a2 * 3 ** b3
            scan.append((int(pari(f"lfuncheckfeq(lfuncreate([an, 0, [0,0,1,1], 4, {N}, 0]))")), N))
    scan.sort()
    print(f"   mirror symmetry s -> 4 - s, conductors 2^a 3^b with a = 3 .. 14, b = 0 .. 2: best {scan[0][1]} ({-scan[0][0]} bits),"
          f" next {scan[1][1]} ({-scan[1][0]} bits)")
    pari("default(realbitprecision, 80)")
    pari(f"L = lfuncreate([an, 0, [0,0,1,1], 4, {scan[0][1]}, 0])")
    bits, root = -int(pari("lfuncheckfeq(L)")), int(pari("round(lfunrootres(L)[3])"))
    LV = [float(pari(f"lfun(L, {s})")) for s in (1, 2, 3)]
    print(f"   conductor {scan[0][1]} = 2^10 * 3, mirror sign {root:+d}, checked to {bits} bits")
    print(f"   L(1) = {LV[0]:.15f},  L(2) = {LV[1]:.15f} (the centre),  L(3) = {LV[2]:.15f}")
    pari("mf = mfinit([6,4],0); Lf = lfunmf(mf, mfeigenbasis(mf)[1]); mg = mfinit([32,3,-8],0); Lg = lfunmf(mg, mfeigenbasis(mg)[1])")
    Lf = [float(pari(f"lfun(Lf, {s})")) for s in (1, 2, 3)]
    Lg = [float(pari(f"lfun(Lg, {s})")) for s in (1, 2)]

    # the candidates, named before the comparison: the two loops with the character at the centre and at s = 3, alone
    # and over the plain two loops (6.4.a.a at the same s), and the one loop (32.3.d.a) at s = 1, 2; each and its inverse
    cands = {"L(V, 2)": LV[1], "L(V, 3)": LV[2], "L(V, 2) / L(f, 2)": LV[1] / Lf[1], "L(V, 3) / L(f, 3)": LV[2] / Lf[2],
             "L(g, 1)": Lg[0], "L(g, 2)": Lg[1]}
    targets = {"gap / pole of SU(3)": (6.278, 0.218), "2++ / 0++ of SU(3)": (1.437, 0.011)}
    hits = 0
    print("   the candidates named before the comparison, each with its inverse:")
    for name, v in cands.items():
        near = []
        for tn, (tv, te) in targets.items():
            d = min(abs(v - tv), abs(1 / v - tv)) / te
            hits += d <= 2
            near.append(f"{d:.1f} errors from {tv}")
        print(f"      {name:20s} = {v:.6f}    " + ";  ".join(near))
    print(f"   matches within two errors: {hits} of {2 * len(cands) * len(targets)}")
    out["L"] = {"conductor": scan[0][1], "bits": bits, "root": root, "values": LV, "factor at 3": [1, 1, 15, -81],
                "scan": scan[:4], "candidates": cands, "matches": [int(hits), 2 * len(cands) * len(targets)]}
    out["one loop values"] = Lg

    # 7. the swap as a duality: its fixed levels, for SU(3) and for the free square net x + 1/x + y + 1/y = E
    ok = tot = 0
    for p in sp.primerange(5, 200):
        p = int(p)
        x = np.arange(1, p)
        inv = np.zeros(p, dtype=np.int64)
        inv[1:] = [pow(int(u), -1, p) for u in x]
        c = np.bincount((x + inv[x]) % p, minlength=p)
        n = np.array([int((c * np.roll(c[::-1], E + 1)).sum()) for E in range(p)])
        for E in range(1, p):
            if E not in (4 % p, p - 4):
                tot += 1
                ok += n[E] == n[(16 * inv[E]) % p]
    print(f"7. The free square net has the swap E -> 16/E: {ok} of {tot} levels, p = 5 .. 199. Its fixed levels are E = 4, -4,"
          " the massless points.")
    print("   SU(3): the swap t -> -8/t exchanges the level of the identity, (1 + 1)^3 = 8, with the level of the centre,"
          " (1 + w)^3 = -1; its fixed levels t^2 = -8 are not real numbers.")
    out["square net swap"] = [int(ok), tot]
    size = sign = n_size = n_sign = 0
    for p in sp.primerange(11, 200):
        p = int(p)
        n, inv, _ = level_counts(p)
        m3 = 1 if p % 3 == 1 else -1
        for t in range(1, p):
            if t in (8 % p, p - 1):
                continue
            for u in (((8 - t) * inv[(1 + t) % p]) % p, (8 * (t + 1) * inv[(t - 8) % p]) % p):
                a, b = p - 5 - n[t], p - 5 - n[u]
                n_size += 1
                size += abs(a) == abs(b)
                if a:
                    n_sign += 1
                    sign += b == m3 * a
    print(f"   two further swaps, t -> (8 - t)/(1 + t) and t -> 8(t + 1)/(t - 8), give a -> (-3/p) a: {size} of {n_size} in size,"
          f" {sign} of {n_sign} in sign. Fixed levels of the first: t = 2 and -4.")
    out["further swaps"] = [int(size), n_size, int(sign), n_sign]
    json.dump(out, open(path, "w"), indent=0)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "values":
        values()
    else:
        main()
