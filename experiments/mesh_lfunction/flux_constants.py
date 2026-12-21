"""The constants of the 4D mesh with q = -1 on one plane, at its special values.

The return sum of the mesh is G(M) = sum_k a_k / M^(k+1), with a_k the closed walks of k steps, each weighted by
q^(area) in the plane of steps 1 and 2. The walks have an even number of steps, so with w = M^2

    F(w) = sum_m b_m / w^(m+1),   b_m = a_2m,   G = M F(M^2),   y0 = M G = w F.

The walk numbers come from the equation itself (flux_plane.plane_series, checked there against walks counted step
by step). A recurrence of b is fitted and checked on the walk numbers kept out of the fit, the differential
equation follows, and F is continued from large w to each special value along a path above the real axis
(the functions of rcsr_scan.py). The constant reported at a special value w* is the value of y0 there, approached
from above; where the expansion has logarithms, their coefficients c1 and c2 are reported as well.

Special values (flux_plane.py): M = 0, 2, 4, 6, 2 sqrt 2, 4 + 2 sqrt 2 (the top) and 4 - 2 sqrt 2, that is
w = 0, 4, 16, 36, 8, 24 + 16 sqrt 2, 24 - 16 sqrt 2.

Check. Without q the same code must give y0 = 8 Z0 = 24 L(6.4.a.a, 2)/pi^2 at the top value w = 64.

Run:  python3 flux_constants.py              (about 10 minutes)
      python3 flux_constants.py relations    (the formulas and relations, about 5 minutes)
"""
import json
import os
import sys
import time
from math import comb

import mpmath as mp

import flux_plane as fp
import low_dimension_scan as ld
import rcsr_scan as sc

HERE = os.path.dirname(os.path.abspath(__file__))


def mesh_series(N, K=800):
    h = fp.plane_series(N, K)
    square = [comb(2 * j, j) ** 2 for j in range(K // 2 + 1)]
    return [sum(comb(2 * m, 2 * j) * h[2 * j] * square[m - j] for j in range(m + 1)) for m in range(K // 2 + 1)]


def constants(N, targets, top=16):
    mp.mp.dps = sc.DPS
    b = mesh_series(N)
    start = time.time()
    rec = sc.find_recurrence(b, top=top)
    assert rec, "no recurrence within the shapes tried"
    print(f"N = {N}: recurrence with {len(rec) - 1} shifts and order {len(rec[0]) - 1}, checked on {len(b)} walk "
          f"numbers ({time.time() - start:.0f} s)", flush=True)
    q = sc.operator(rec)
    sing, true = sc.special_points(q)
    print("   special values of the equation:",
          ", ".join(mp.nstr(s.real, 12) + ("" if abs(s.imag) < 1e-20 else " + " + mp.nstr(s.imag, 6) + " i")
                    for s, f in true), flush=True)
    info = dict(rec=rec, b=b, vertices=1, even=True, whole=[t for _, t in targets])
    cs = sc.constants(info)
    out = {}
    for (name, t) in targets:
        c = cs[t]
        out[name] = dict(w=mp.nstr(t, 30), digits=int(c["digits"]),
                         **{k: [mp.nstr(c[k].real, 45), mp.nstr(c[k].imag, 45)] for k in ("c2", "c1", "c0")})
        parts = [(k + " " + part, getattr(c[k], part)) for k in ("c2", "c1", "c0") for part in ("real", "imag")
                 if abs(getattr(c[k], part)) > mp.mpf(10) ** -20]
        print(f"   M = {name:14s} {c['digits']} digits   " + "   ".join(f"{k} = {mp.nstr(x, 22)}" for k, x in parts),
              flush=True)
    return out, rec


def main():
    mp.mp.dps = sc.DPS
    r2 = mp.sqrt(2)
    result = {}
    plain, _ = constants(1, [("8", mp.mpf(64)), ("4", mp.mpf(16)), ("0", mp.mpf(0))])
    result["N = 1"] = plain
    z0 = mp.mpf(plain["8"]["c0"][0]) / 8
    print("   Z0 from the code:", mp.nstr(z0, 30))
    flux, rec = constants(2, [("4 + 2 sqrt 2", 24 + 16 * r2), ("6", mp.mpf(36)), ("4", mp.mpf(16)),
                              ("2 sqrt 2", mp.mpf(8)), ("2", mp.mpf(4)), ("4 - 2 sqrt 2", 24 - 16 * r2),
                              ("0", mp.mpf(0))])
    result["N = 2"] = flux
    result["recurrence N = 2"] = [[str(x) for x in P] for P in rec]
    json.dump(result, open(os.path.join(HERE, "flux_constants.json"), "w"), indent=1)


def relations():
    """formulas for the constants from the values of 66 forms of weight 4, and whole-number relations among them"""
    import itertools
    import cypari
    pari = cypari.pari
    pari.allocatemem(2 ** 28, 2 ** 31, silent=True)
    mp.mp.dps = 50
    pari.default("realprecision", 60)
    res = json.load(open(os.path.join(HERE, "flux_constants.json")))
    parts = {}
    for name, v in res["N = 2"].items():
        re, im = mp.mpf(v["c0"][0]), mp.mpf(v["c0"][1])
        if abs(re) > 1e-20: parts[f"{name} re"] = (re, v["digits"])
        if abs(im) > 1e-20: parts[f"{name} im"] = (im, v["digits"])
    plain = {}
    for name, v in res["N = 1"].items():
        re, im = mp.mpf(v["c0"][0]), mp.mpf(v["c0"][1])
        if abs(re) > 1e-20: plain[f"plain {name} re"] = re
        if abs(im) > 1e-20: plain[f"plain {name} im"] = im
    levels = sorted(2**a * 3**b for a in range(8) for b in range(5) if 5 < 2**a * 3**b <= 200)
    forms = {}
    for N in levels:
        out = pari("(N) -> my(mf = mfinit([N, 4], 0), B = mfeigenbasis(mf), v = List()); for(i = 1, #B, if(type(mfcoef(B[i], 2)) == \"t_INT\", my(L = lfunmf(mf, B[i])); listput(v, [mfcoefs(B[i], 13), lfun(L, 1), lfun(L, 2)]))); Vec(v)")(N)
        for co, l1, l2 in out:
            a = [int(c) for c in co]
            forms[f"level {N}, a_5 a_7 a_11 a_13 = {a[5]} {a[7]} {a[11]} {a[13]}"] = (mp.mpf(str(l1)), mp.mpf(str(l2)))
    print(len(forms), "forms of level 2^a 3^b up to 200")
    def formula(x, digits):
        for lab, (l1, l2) in forms.items():
            vec = [x, mp.mpf(1), 1 / mp.pi ** 2, l1 / mp.pi, l1 / mp.pi ** 2, l2 / mp.pi, l2 / mp.pi ** 2]
            keep = [i for i, v in enumerate(vec) if abs(v) > mp.mpf(10) ** -30]
            rel = mp.pslq([vec[i] for i in keep], maxcoeff=5000, maxsteps=20000, tol=mp.mpf(10) ** -(min(40, digits - 6)))
            if rel:
                full = [0] * 7
                for i, r in zip(keep, rel): full[i] = r
                if full[0] and any(full[3:]):
                    return lab, full
        return None
    for pname, x in plain.items():
        print(f"   check {pname:16s} {mp.nstr(x, 18):>22s}  ", formula(x, 50), flush=True)
    named = 0
    for pname, (x, dg) in parts.items():
        hit = formula(x, dg)
        named += bool(hit)
        print(f"   {pname:18s} {mp.nstr(x, 20):>24s}   {hit or 'no formula'}", flush=True)
    print("parts with a formula:", named, "of", len(parts))
    names = list(parts)
    xs = [parts[n][0] for n in names]
    extra = {"1": mp.mpf(1), "1/pi": 1 / mp.pi, "1/pi^2": 1 / mp.pi ** 2, **plain}
    found = []
    for size in (1, 2, 3):
        for combo in itertools.combinations(range(len(xs)), size):
            vec = [xs[i] for i in combo] + list(extra.values())
            rel = mp.pslq(vec, maxcoeff=2000, maxsteps=20000, tol=mp.mpf(10) ** -38)
            if rel and any(rel[:size]):
                found.append((combo, rel))
                print("   relation:", [names[i] for i in combo], "+", list(extra), rel, flush=True)
    print("relations among up to three parts with 1, 1/pi, 1/pi^2 and the constants of the plain mesh:", len(found))
    print("relation among all 12 parts, coefficients up to 300:", mp.pslq(xs, maxcoeff=300, maxsteps=40000, tol=mp.mpf(10) ** -38))



if __name__ == "__main__":
    relations() if "relations" in sys.argv else main()
