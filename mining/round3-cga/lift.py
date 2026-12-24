"""P6: the Eisenstein series of the integer conformal rotors of R^3 at s = 2 against theta^3.

D_k(2) = prod_p L_p(p^-2), L_p(X) = sum_j S_{p^j}(k) X^j  (S as in cone_sums.py).
  p not dividing 2m: L_p = (1 - X)(1 + chi_{-m}(p) p X)        (P2, cone_dims.py)
  p dividing 2m: L_p summed from the exact S_{p^j}, j up to the point where two successive terms vanish.
The infinite part is written exactly through L(1, chi_D), D the discriminant of Q(sqrt(-m)), and the class number:
  prod_{p not | 2m} (1 - p^-2)(1 + chi p^-1) = L(1, chi_D) prod_{p | 2m} (1 - chi_D(p)/p) / (zeta(2)^2 prod_{p|2m} (1 - p^-2)^2).
Output: D_k(2) |k| / r3(m) for every k with m <= 40 that the enumeration reaches; r3 is counted directly here only as the
independent target of the comparison.
Run time: about 5 seconds.
"""
import json, math
from fractions import Fraction
import numpy as np
from sympy import factorint, jacobi_symbol, primefactors
from sympy.ntheory import factor_
from mpmath import mp, mpf, pi, zeta

mp.dps = 30
CACHE = {}

def rlist(u):
    """Primitive residues r mod u with u | r.r, built slice by slice."""
    if u in CACHE:
        return CACHE[u]
    out = []
    g23 = np.indices((u, u)).reshape(2, -1).T.astype(np.int64)
    s23 = (g23 * g23).sum(1)
    for a in range(u):
        n2 = a * a + s23
        ok = n2 % u == 0
        r = np.column_stack([np.full(ok.sum(), a), g23[ok]])
        n2 = n2[ok]
        g = np.gcd(np.gcd(np.gcd(r[:, 0], r[:, 1]), np.gcd(r[:, 2], u)), n2 // u)
        out.append(r[g == 1])
    CACHE[u] = np.concatenate(out)
    return CACHE[u]

def S(u, k):
    r = rlist(u)
    val = np.exp(2j * np.pi * ((r @ np.array(k)) % u) / u).sum()
    return int(round(val.real))

def local(p, k, jmax):
    vals = [1]
    for j in range(1, jmax + 1):
        vals.append(S(p ** j, k))
        if j >= 3 and vals[-1] == 0 and vals[-2] == 0:
            return vals, True
    return vals, False

def kron(D, a):
    """Kronecker symbol (D/a), multiplicative in a; (D/2) = 0, 1, -1 for D even, D = 1 or 7 mod 8, D = 3 or 5 mod 8."""
    out = 1
    for p, e in factorint(a).items():
        if p == 2:
            c = 0 if D % 2 == 0 else (1 if D % 8 in (1, 7) else -1)
        else:
            c = int(jacobi_symbol(D % p, p))
        out *= c ** e
    return out

def disc(m):
    f = factorint(m)
    sq = 1
    for p, e in f.items():
        sq *= p ** (e // 2)
    m0 = m // sq ** 2
    return -m0 if m0 % 4 == 3 else -4 * m0

def classnum(D):
    """h(D) from the finite character sum h = -(w/2|D|) sum a chi(a), D < -4; w = 4, 6 for -4, -3."""
    w = {-3: 6, -4: 4}.get(D, 2)
    s = sum(a * kron(D, a) if math.gcd(a, -D) == 1 else 0 for a in range(1, -D))
    return Fraction(-w * s, 2 * (-D)), w

def L1(D):
    h, w = classnum(D)
    return 2 * pi * mpf(h.numerator) / mpf(h.denominator) / (w * mp.sqrt(-D))

def r3_direct(m):
    R = int(math.isqrt(m))
    return sum(1 for a in range(-R, R + 1) for b in range(-R, R + 1) for c in range(-R, R + 1) if a*a+b*b+c*c == m)

JMAX = {2: 8, 3: 6, 5: 4, 7: 3}
RULECHECK = []

if __name__ == "__main__":
    ks = [(1,0,0),(1,1,0),(1,1,1),(2,0,0),(2,1,0),(2,1,1),(2,2,0),(2,2,1),(3,0,0),(3,1,0),(3,1,1),(2,2,2),(3,2,0),
          (3,2,1),(4,0,0),(4,1,0),(3,3,0),(4,1,1),(3,3,1),(4,2,0),(4,2,1),(3,3,2),(4,2,2),(5,0,0),(4,3,0),(5,1,0),
          (3,3,3),(5,1,1),(4,4,0),(4,3,2),(5,2,1),(6,0,0),(4,4,1),(6,1,1),(5,3,0),(6,2,0),(5,3,1)]
    rows = []
    for k in ks:
        m = sum(a * a for a in k)
        D = disc(m)
        val = L1(D) / zeta(2) ** 2
        done = True
        locs = {}
        for p in primefactors(2 * m):
            if p > 2 and m % (p * p) != 0 and p not in (3,):
                # rule for p || m read off at p = 3 (9 cases) and tested here at p = 5, 7 where enumeration reaches:
                # L_p = (1 - X)(1 - p^2 X^2)
                rule = [1, -1, -p * p, p * p, 0, 0]
                if p in JMAX:
                    vals, _ = local(p, k, JMAX[p])
                    RULECHECK.append(vals == rule[:len(vals)])
                vals = rule
                Lp = sum(mpf(v) * mpf(p) ** (-2 * j) for j, v in enumerate(vals))
                locs[p] = vals
                val *= Lp * (1 - mpf(kron(D, p)) / p) / (1 - mpf(p) ** -2) ** 2
                continue
            if p not in JMAX:
                done = False; break
            vals, term = local(p, k, JMAX[p])
            done &= term
            Lp = sum(mpf(v) * mpf(p) ** (-2 * j) for j, v in enumerate(vals))
            locs[p] = vals
            val *= Lp * (1 - mpf(kron(D, p)) / p) / (1 - mpf(p) ** -2) ** 2
        r3 = r3_direct(m)
        ratio = val * mp.sqrt(m) / r3 * pi ** 3 if done else None
        rows.append(dict(k=k, m=m, mod8=m % 8, D=D, terminated=done, locals={str(p): v for p, v in locs.items()},
                         ratio_times_pi3=None if ratio is None else mp.nstr(ratio, 20)))
        cont = math.gcd(*k)
        rows[-1]["content"] = cont
        print(k, m, m % 8, D, "content", cont, done, None if ratio is None else mp.nstr(ratio, 15))
    print("rule for p || m, p = 5, 7:", sum(RULECHECK), "of", len(RULECHECK))
    prim = [r for r in rows if r["content"] == 1 and r["ratio_times_pi3"] is not None]
    okp = sum(1 for r in prim if abs(float(r["ratio_times_pi3"]) - (6 if r["mod8"] == 3 else 2)) < 1e-12)
    print("primitive k: D_k(2) |k| pi^3 / r3(m) = 6 for m = 3 mod 8, else 2:", okp, "of", len(prim))
    json.dump(rows, open(__file__.replace(".py", ".json"), "w"), indent=1)
