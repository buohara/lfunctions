"""The fraction of the slope formula in units that do not depend on a convention.

    python3 slope_fractions.py      about 1 minute; reads slope_formula.json and slope_cells.json, writes slope_fractions.json

The slope formula 1 + X + r Y + logarithms = 0 has Y = 2 pi rho L'(g, 2) / V, so the fraction r depends on how the
period V of the system is scaled. Three quantities of the card f (the card before the twist) have no such choice:

    <f, f>      the Petersson norm, the integral of |f|^2 y^2 over the fundamental region of its level, divided by
                the index of the level (PARI's convention)
    L(f, 1)     the value of the card at the edge of its strip
    L'(g, 2)    the slope of the twisted card

The script measures two ratios of each system,

    q = w+ / (pi^2 L(f, 1))             Q = V w+ / (pi^6 <f, f>)

with w+ the real period of the system, and writes the height h = -(1 + X + logarithms) as

    h = c 2 rho w+ L'(g, 2) / (pi^5 <f, f>),      c = r / Q.

The fraction c does not change when V is rescaled. The script lists c with its prime factors beside the level of
the card and reports three counts: Q a fraction, the primes of the denominator of c among 2, 3 and the primes of
the levels, and the denominators of the logarithms among the divisors of the denominator of r.
"""
import json
import math
import os
import sys
from fractions import Fraction as Fr

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, ROOT)
import hypergeometric_test as ht

CARD = {"S33": "114.4.a.d", "F3^2": "102.4.a.c", "f3^2": "54.4.a.a", "F5": "70.4.a.c", "R5": "30.4.a.a",
        "K^3 Q": "96.4.a.b", "K^4": "6.4.a.a", "Q R4": "6.4.a.a"}          # the card before the twist


def petersson(labels):
    path = os.path.join(ROOT, "data", "lmfdb", "petersson.json")
    store = json.load(open(path)) if os.path.exists(path) else {}
    need = [x for x in labels if x not in store]
    if need:
        import cypari
        pari = cypari.pari
        pari.allocatemem(6 * 10 ** 9)
        forms = ht.forms(need)
        for label in need:
            space = pari.mfinit([forms[label]["level"], 4], 0)
            for g in pari.mfeigenbasis(space):
                co = pari.mfcoefs(g, 40)
                if all(co[n] == forms[label]["a"][n - 1] for n in range(1, 41)):
                    store[label] = str(pari.mfpetersson(pari.mfsymbol(space, g))).replace(" E", "e")
                    break
            else:
                raise SystemExit("form not found: " + label)
        json.dump(store, open(path, "w"), indent=1)
    return {k: mp.mpf(store[k]) for k in labels}


def fraction(x, top=5000):
    f = Fr(float(x)).limit_denominator(top)
    return f if abs(x - mp.mpf(f.numerator) / f.denominator) < mp.mpf(10) ** -13 * max(1, abs(x)) else None


def primes(n):
    n, out = abs(n), []
    for p in range(2, 10 ** 4):
        while n % p == 0:
            out.append(p)
            n //= p
    return out + ([n] if n > 1 else [])


def factored(f):
    show = lambda n: "·".join(f"{p}^{primes(n).count(p)}" if primes(n).count(p) > 1 else str(p) for p in sorted(set(primes(n)))) or "1"
    return ("-" if f < 0 else "") + show(f.numerator) + " / " + show(f.denominator)


def main():
    mp.mp.dps = 40
    rows = []
    for r in json.load(open(os.path.join(HERE, "slope_formula.json"))):
        if r["rank"] != 2:
            k, c, rel = r["kappa"], r["constants"], r["relation"]
            rows.append(dict(name=r["family"], f=r["card"], g=r["twisted"], rank=r["rank"], V=mp.mpf(c["wm"]) / k,
                             wp=mp.mpf(c["wp"]), r=Fr(rel[0]) / k, logs=[Fr(x) for x in rel[1:]]))
    for r in json.load(open(os.path.join(HERE, "slope_cells.json"))):
        rel = r["relation"]
        rows.append(dict(name=r["cell"], f=CARD[r["cell"]], g=r["twisted"], rank=r["rank"], V=mp.mpf(r["V"]),
                         wp=mp.mpf(r["wp"]), r=Fr(rel["r"]), logs=[Fr(v) for p, v in rel.items() if p != "r"]))
    norm = petersson(sorted({x["f"] for x in rows}))
    forms = ht.forms([x["f"] for x in rows] + [x["g"] for x in rows])
    out, clean, divides, total = [], 0, 0, 0
    print("   system     card f      twisted g   rank    q = w+/(pi^2 L(f,1))    Q = V w+/(pi^6 <f,f>)        c = r/Q")
    for x in rows:
        L1 = ht.series_values(forms[x["f"]])[0]
        q = fraction(x["wp"] / (mp.pi ** 2 * L1))
        Q = fraction(x["V"] * x["wp"] / (mp.pi ** 6 * norm[x["f"]]), 10 ** 4)
        c = x["r"] / Q if Q else None
        allowed = {2, 3} | set(primes(forms[x["f"]]["level"])) | set(primes(forms[x["g"]]["level"]))
        row = dict(system=x["name"], card=x["f"], twisted=x["g"], rank=x["rank"], r=str(x["r"]), q=str(q), Q=str(Q),
                   c=str(c), c_factored=factored(c) if c else None)
        if x["rank"] == 1:
            row["clean"] = bool(c) and set(primes(c.denominator)) <= allowed
            clean += row["clean"]
            for l in x["logs"]:
                if l.denominator > 1:
                    total += 1
                    divides += x["r"].denominator % l.denominator == 0
        out.append(row)
        print(f"   {x['name']:9s}  {x['f']:10s}  {x['g']:10s}  {x['rank']}   {str(q):>12s}   {str(Q):>22s}   "
              f"{(factored(c) if c else ''):>28s}")
    one = [r for r in out if r["rank"] == 1]
    print(f"\n   Q is a fraction at {sum(r['Q'] != 'None' for r in out)} of {len(out)} systems, and q at {sum(r['q'] != 'None' for r in out)} of {len(out)}")
    print(f"   rank 1: the denominator of c has only 2, 3 and the primes of the levels of f and g at {clean} of {len(one)}")
    print(f"   rank 1: the denominator of r has other primes at {sum(not set(primes(Fr(r['r']).denominator)) <= ({2, 3} | set(primes(int(r['card'].split('.')[0]))) | set(primes(int(r['twisted'].split('.')[0])))) for r in one)} of {len(one)}")
    print(f"   the denominator of a logarithm divides the denominator of r at {divides} of {total} logarithms with a fraction")
    json.dump(out, open(os.path.join(HERE, "slope_fractions.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
