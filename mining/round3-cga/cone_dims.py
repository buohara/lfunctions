"""P2 and P5: the Fourier coefficients of the Eisenstein series of the integer conformal rotors of R^n, n = 2, 3, 4.

S_u(k) = sum over r in (Z/u)^n with u | r.r and gcd(u, r, r.r/u) = 1 of exp(2 pi i k.r/u)   (see cone_sums.py).
For each odd prime p not dividing 2m (m = k.k) the local factor 1 + S_p X + S_{p^2} X^2 + S_{p^3} X^3 is compared with
    n = 3:  (1 - X)(1 + chi_{-m}(p) p X)                       [chi moves with the shell m]
    n = 2:  (1 - X)(1 - chi_{-4}(p) X)                         [fixed character of the rank-4 form]
    n = 4:  (1 - X)(1 - p X)                                   [trivial character]
The script prints the local values and the fitted factor; FINDINGS.md states the outcome.
Run time: about 1 second.
"""
import itertools, json
import numpy as np
from sympy import jacobi_symbol, isprime

def S(n, u, ks):
    r = np.indices((u,) * n).reshape(n, -1).T.astype(np.int64)
    n2 = (r * r).sum(1)
    ok = n2 % u == 0
    r, n2 = r[ok], n2[ok]
    g = np.full(len(r), u, dtype=np.int64)
    for i in range(n):
        g = np.gcd(g, r[:, i])
    g = np.gcd(g, n2 // u)
    r = r[g == 1]
    out = []
    for k in ks:
        ph = (r @ np.array(k)) % u
        val = np.exp(2j * np.pi * ph / u).sum()
        assert abs(val.imag) < 1e-6 and abs(val.real - round(val.real)) < 1e-6
        out.append(int(round(val.real)))
    return out

def leg(a, p):
    return int(jacobi_symbol(a % p, p))

def ks_for(n):
    base = [(0,) * n] + [k for k in itertools.product(range(4), repeat=n) if any(k)]
    seen, out = set(), []
    for k in base:
        key = tuple(sorted(k))
        if key not in seen:
            seen.add(key); out.append(k)
    return out[:14]

if __name__ == "__main__":
    res = {}
    plan = {2: [(3, 3), (5, 3), (7, 3), (11, 2), (13, 2)], 3: [(3, 3), (5, 3), (7, 2), (11, 2)],
            4: [(3, 2), (5, 2), (7, 2), (11, 1), (13, 1)]}
    for n, pl in plan.items():
        ks = ks_for(n)
        print("n =", n)
        res[n] = []
        for p, J in pl:
            vals = [S(n, p ** j, ks) for j in range(1, J + 1)]
            for i, k in enumerate(ks):
                m = sum(a * a for a in k)
                row = dict(p=p, k=k, m=m, S=[v[i] for v in vals],
                           chi_m=leg(-m, p), chi4=leg(-1, p))
                res[n].append(row)
                print(" ", p, k, m, "chi_-m", row["chi_m"], "chi_-4", row["chi4"], row["S"])
    json.dump({str(n): v for n, v in res.items()}, open(__file__.replace(".py", ".json"), "w"))

def tally():
    """Count the rows with p odd, p not dividing m, k != 0, whose local values match the predicted factor."""
    d = json.load(open(__file__.replace(".py", ".json")))
    out = {}
    for n, rows in d.items():
        ok = tot = 0
        for r in rows:
            p, m, Sv = r["p"], r["m"], r["S"]
            if m == 0 or m % p == 0:
                continue
            if n == "3":
                pred = [r["chi_m"] * p - 1, -r["chi_m"] * p, 0]           # (1 - X)(1 + chi_-m p X)
            elif n == "2":
                c = r["chi4"]; pred = [-(1 + c), c, 0]                     # (1 - X)(1 - chi_-4 X)
            else:
                pred = [-(p + 1), p, 0]                                    # (1 - X)(1 - p X)
            tot += 1; ok += (Sv == pred[:len(Sv)])
        out[n] = (ok, tot)
    return out

if __name__ == "__main__":
    print("tally (n: passed, tried):", tally())
