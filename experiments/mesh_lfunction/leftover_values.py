"""The values at whole s of the forms that the leftovers of SU(3) build, set against the gap over the pole and the
ratios of the masses of the lowest states.

Where the forms come from. `three_kinds.py`: the sums of powers of the number of stretches of SU(3) at a level of the
action hold the coefficients of four forms. Two leftovers give 6.4.a.a (the form f of the 4D mesh, whose value at
s = 2 is the pole of the running). Three add 6.5.b.a, and four add 6.6.a.a and 3.6.a.a.

Check of the limit. L(6.4.a.a, 2) = pi^2 Z0 / 3 with Z0 = 0.1549333902..., the constant of the 4D mesh, computed here
from its integral.

What is computed.
 1. L(g, s) for the four forms at s = 1 to 8, the sign of the mirror symmetry, and the value at the centre.
 2. The relations between the values inside the strip: L(g, s + 2) / L(g, s) / pi^2 is a rational number, so a form
    with rational coefficients holds two independent real numbers, L(g, 1) and L(g, 2).
 3. The search. The candidate sets are fixed here, before the comparison:
      tier 0   a value v inside the strip, the completed value, their inverses, and the ratio of two values of one form
      tier 1   q pi^j v and q pi^j / v, with q or 1/q in {1, 2, 3, 4, 6, 8, 9, 12} and j from -3 to 3
      tier 2   q pi^j v / v' for two values of any two of the three forms
    A candidate matches a target when it lies within two errors. Beside each count of matches stands the chance
    count: the mean number of matches of the same tier at 2000 false targets between half and twice the true one,
    with the same relative error.

The targets (from outside, `gap_lattice_targets.py`: Athenodorou and Teper, arXiv:2106.00364v1).
   gap / pole: 6.278 for SU(3), 6.512 for SU(2), 6.077 at large n, with the total error.
   SU(3), the mass of a state over the mass of the lightest: seven ratios, with the statistical error.

Run:  python3 leftover_values.py      (about a minute; needs cypari)
"""
import json
import os
from fractions import Fraction

import mpmath as mp
import numpy as np

from gap_lattice_targets import LAM, LAM_INF, M0, M0_INF, SU3

HERE = os.path.dirname(os.path.abspath(__file__))
FORMS = (("6.4.a.a", 6, 4, 1), ("6.5.b.a", 6, 5, -3), ("6.6.a.a", 6, 6, 1), ("3.6.a.a", 3, 6, 1))
QS = (1, 2, 3, 4, 6, 8, 9, 12)
JS = range(-3, 4)


def values():
    """L(g, s) at s = 1..8, the sign of the mirror symmetry, for the four forms; 6.5.b.a is complex"""
    import cypari
    pari = cypari.pari
    pari.allocatemem(10 ** 9)
    pari("default(realprecision, 40)")
    out = {}
    for name, N, k, chi in FORMS:
        pari(f"mf = mfinit([{N},{k},{chi}],0); B = mfeigenbasis(mf); L = lfunmf(mf, B[1]); if(#B[1] > 0 && type(L[1]) == \"t_VEC\" && #L == 2, L = L[1])")
        ap = [int(pari(f"trace(mfcoef(B[1], {p}))")) for p in (5, 7, 11, 13)]
        root = complex(pari("lfunrootres(L)[3]"))
        vals = [mp.mpc(str(pari(f"real(lfun(L, {s}))")), str(pari(f"imag(lfun(L, {s}))"))) for s in range(1, 9)]
        out[name] = {"N": N, "k": k, "trace of a_p at 5, 7, 11, 13": ap, "root": root, "L": vals,
                     "feq digits": -int(pari("lfuncheckfeq(L)")) * 0.30103}
    return out


def completed(N, s, v):
    return mp.mpf(N) ** (mp.mpf(s) / 2) * (2 * mp.pi) ** (-s) * mp.gamma(s) * v


def targets():
    t = {}
    for n, key in ((3, "gap/pole SU(3)"), (2, "gap/pole SU(2)")):
        m, dm = M0[n]
        l, dl, sl = LAM[n]
        r = m / l
        t[key] = (r, r * np.sqrt((dm / m) ** 2 + (dl / l) ** 2 + (sl / l) ** 2))
    m, dm = M0_INF
    l, dl, sl = LAM_INF
    t["gap/pole large n"] = (m / l, m / l * np.sqrt((dm / m) ** 2 + (dl / l) ** 2 + (sl / l) ** 2))
    m0, d0 = SU3["0++"]
    for k, (m, dm) in list(SU3.items())[1:]:
        t[f"{k} / 0++"] = (m / m0, m / m0 * np.hypot(dm / m, d0 / m0))
    return t


def dedupe(c):
    """keep one of every group of candidates equal to 9 digits, with the shortest name"""
    c = sorted(c, key=lambda x: (x[0], len(x[1])))
    keep = []
    for v, name in c:
        if keep and abs(v - keep[-1][0]) < 1e-9 * abs(v):
            continue
        keep.append((v, name))
    return keep


def tiers(vals):
    base, bare = [], []
    for name in ("6.5.b.a", "6.6.a.a", "3.6.a.a"):
        d = vals[name]
        inside = []
        for s in range(1, d["k"]):
            v = d["L"][s - 1]
            if name == "6.5.b.a":
                inside += [(float(abs(v)), f"|L({name},{s})|", name), (float(2 * v.real), f"2 Re L({name},{s})", name),
                           (float(2 * abs(v.imag)), f"2 |Im L({name},{s})|", name)]
                bare.append((float(abs(completed(d["N"], s, v))), f"|completed L({name},{s})|"))
            else:
                inside.append((float(v.real), f"L({name},{s})", name))
                bare.append((float(completed(d["N"], s, v.real)), f"completed L({name},{s})"))
        base += inside
        for a, na, _ in inside:
            for b, nb, _ in inside:
                if na != nb:
                    bare.append((a / b, f"{na} / {nb}"))
    bare += [(v, n) for v, n, _ in base]
    bare += [(1 / v, f"1 / ({n})") for v, n in list(bare)]
    t0 = dedupe(bare)
    mult = [(float(Fraction(q) if e > 0 else Fraction(1, q)) * float(mp.pi) ** j,
             (f"{q}" if e > 0 else f"1/{q}") + (f" pi^{j}" if j else ""))
            for q in QS for e in ((1, -1) if q > 1 else (1,)) for j in JS]
    t1 = dedupe([(m * v ** e, f"{mn} · ({n})" + ("" if e > 0 else "^-1")) for v, n, _ in base for m, mn in mult for e in (1, -1)])
    t2 = dedupe([(m * a / b, f"{mn} · {na} / {nb}") for a, na, _ in base for b, nb, _ in base if na != nb for m, mn in mult])
    return {"tier 0": t0, "tier 1": t1, "tier 2": t2}


def count(cands, lo, hi):
    return int(np.searchsorted(cands, hi) - np.searchsorted(cands, lo))


def main():
    mp.mp.dps = 30
    vals = values()
    out = {"values": {}}

    F = lambda s: (mp.besseli(0, 2 * s) * mp.exp(-2 * s)) ** 4
    z0 = mp.quad(F, [0, 1, 4, 16, 64, 256, 1024]) + mp.quad(F, [1024, 4096, 16384, mp.inf])
    L2 = vals["6.4.a.a"]["L"][1].real
    print(f"Check of the limit: L(6.4.a.a, 2) = {mp.nstr(L2, 15)}, pi^2 Z0/3 = {mp.nstr(mp.pi ** 2 * z0 / 3, 15)}")
    assert abs(L2 - mp.pi ** 2 * z0 / 3) < mp.mpf(10) ** -15

    print("\n1. The values at whole s")
    for name, d in vals.items():
        root = d["root"]
        sign = f"{root.real:+.0f}" if abs(root.imag) < 1e-20 else f"{root.real:.6f} {root.imag:+.6f} i"
        print(f"   {name}: weight {d['k']}, level {d['N']}, mirror s -> {d['k']} - s with sign {sign} "
              f"(checked to {d['feq digits']:.0f} digits), a_p at 5, 7, 11, 13: {d['trace of a_p at 5, 7, 11, 13']}")
        for s in range(1, 9):
            v = d["L"][s - 1]
            where = "inside the strip" if s < d["k"] else ""
            if 2 * s == d["k"]:
                where = "the centre"
            txt = mp.nstr(v.real, 20) if name != "6.5.b.a" else f"{mp.nstr(v.real, 16)} {'+' if v.imag >= 0 else '-'} {mp.nstr(abs(v.imag), 16)} i"
            print(f"      s = {s}: {txt}   {where}")
        out["values"][name] = {"root": [root.real, root.imag], "L": [[mp.nstr(v.real, 30), mp.nstr(v.imag, 30)] for v in d["L"]]}

    print("\n2. The relations inside the strip: L(g, s + 2) / (pi^2 L(g, s))")
    out["relations"] = {}
    passed = tried = 0
    for name in ("6.4.a.a", "6.6.a.a", "3.6.a.a"):
        d = vals[name]
        row = []
        for s in range(1, d["k"] - 2):
            r = d["L"][s + 1].real / d["L"][s - 1].real / mp.pi ** 2
            fr = Fraction(float(r)).limit_denominator(1000)
            ok = abs(r - mp.mpf(fr.numerator) / fr.denominator) < mp.mpf(10) ** -25
            tried += 1
            passed += ok
            row.append(f"s = {s}: {fr}")
        out["relations"][name] = row
        print(f"   {name}: " + ",  ".join(row))
    d = vals["6.5.b.a"]
    for s in (1, 2):
        r = d["L"][s + 1] / d["L"][s - 1] / mp.pi ** 2
        print(f"   6.5.b.a: s = {s}: {mp.nstr(r.real, 12)} + {mp.nstr(r.imag / mp.sqrt(2), 12)} sqrt 2 i")
    print(f"   rational to 25 digits: {passed} of {tried}")
    out["relations"]["passed"], out["relations"]["tried"] = int(passed), tried

    print("\n3. The search")
    T = tiers(vals)
    arr = {k: np.array([v for v, _ in c]) for k, c in T.items()}
    for k, c in T.items():
        print(f"   {k}: {len(c)} candidates")
    tg = targets()
    fake = np.exp(np.linspace(np.log(0.5), np.log(2.0), 2000))
    out["search"] = {}
    tot = {k: [0, 0.0] for k in T}
    print(f"\n   {'target':18s} {'value':>8s} {'error':>7s}   " + "   ".join(f"{k}: found / chance" for k in T))
    for key, (v, e) in tg.items():
        w = 2 * e / v
        row = {}
        cells = []
        for k in T:
            n = count(arr[k], v * (1 - w), v * (1 + w))
            ch = float(np.mean([count(arr[k], v * u * (1 - w), v * u * (1 + w)) for u in fake]))
            names = [nm for x, nm in T[k] if v * (1 - w) <= x <= v * (1 + w)]
            row[k] = {"found": n, "chance": ch, "which": names[:12]}
            tot[k][0] += n
            tot[k][1] += ch
            cells.append(f"{n:4d} / {ch:7.2f}")
        out["search"][key] = {"value": float(v), "error": float(e), **row}
        print(f"   {key:18s} {v:8.3f} {e:7.3f}   " + "          ".join(cells))
    print(f"   {'all ten targets':34s}   " + "          ".join(f"{tot[k][0]:4d} / {tot[k][1]:7.2f}" for k in T))
    out["totals"] = {}
    print("\n   The total over the ten targets when all ten are moved by one common factor (2000 factors from 1/2 to 2)")
    for k in T:
        totals = np.array([sum(count(arr[k], v * u * (1 - 2 * e / v), v * u * (1 + 2 * e / v)) for v, e in tg.values()) for u in fake])
        share = float(np.mean(totals >= tot[k][0]))
        out["totals"][k] = {"found": tot[k][0], "chance": tot[k][1], "spread": float(totals.std()), "share of false sets with as many": share}
        print(f"   {k}: found {tot[k][0]}, false sets {totals.mean():.1f} with spread {totals.std():.1f}; "
              f"{100 * share:.0f} percent of the false sets have as many matches or more")

    print("\n   The matches of tier 0, by distance in errors")
    for key, (v, e) in tg.items():
        for k in ("tier 0",):
            for x, nm in T[k]:
                if abs(x - v) <= 2 * e:
                    print(f"   {key:18s} {k}: {nm} = {x:.4f}   ({(x - v) / e:+.2f} errors)")
    json.dump(out, open(os.path.join(HERE, "leftover_values.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
