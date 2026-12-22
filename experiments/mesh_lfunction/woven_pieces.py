"""The woven pieces of the gluon field at a solution, as equations, counted modulo p.

The system. The solution of unit_solutions.py with the flux (0, 1/3, 2/3) on all six planes (WEAVE below): three of its
steps swap two copies and the fourth cycles the three. The covariant step along mu on the eight components of the field
is X_mu R_mu, with R_mu the rotation of the eight that the step T_mu induces and X_mu the step factor. The operator is
M = sum over mu of (X_mu R_mu + R_mu^-1 / X_mu), with levels s; 8 - M is the covariant form of the mesh's second
difference. Limit: with all T = 1 every component obeys s = sum of (X_mu + 1/X_mu), the free mesh.

The pieces. With a_i = X_i + 1/X_i (i = 1, 2, 3), b = X_4 + 1/X_4 and q = a1^2 + a2^2 + a3^2 - a1 a2 - a1 a3 - a2 a3:

    A (twice):  s^2 + b s + b^2 - 3 = q
    B:          s^2 + b s + b^2 - 3 = (a1 + a2 + a3)^2
    C:          (s - b)^2 = q

By hand, all X = 1: a_i = b = 2, q = 0, so A gives s = -1, B gives s = 5 or -7, C gives s = 2.

Run:  python3 woven_pieces.py        (about 2 minutes; needs the LMFDB mirror for the lookups)
"""
import itertools
import json
import os

import numpy as np

import gear_extensions as ge
import rotor_count as rc

HERE = os.path.dirname(os.path.abspath(__file__))
pari = ge.pari
w = np.exp(2j * np.pi / 3)
WEAVE = [[[0, 0, -w], [0, -w, 0], [-w, 0, 0]], [[0, w, 0], [w, 0, 0], [0, 0, -w]], [[-w, 0, 0], [0, 0, w], [0, w, 0]], [[0, -1, 0], [0, 0, -w ** 2], [w, 0, 0]]]
OTHERS = {"third turn on every plane": [[[0, -w, 0], [0, 0, -w ** 2], [1, 0, 0]], [[0, -w, 0], [0, 0, -w], [w, 0, 0]], [[0, 0, 1], [-w, 0, 0], [0, -w ** 2, 0]],
                                        [[w, 0, 0], [0, w ** 2, 0], [0, 0, 1]]],
          "one flat, five half turns": [[[-w ** 2, 0, 0], [0, w ** 2, 0], [0, 0, -w ** 2]], [[0, -1, 0], [0, 0, w ** 2], [-w, 0, 0]], [[0, -w ** 2, 0], [0, 0, w], [-1, 0, 0]],
                                        [[0, 0, w], [-w ** 2, 0, 0], [0, -1, 0]]]}
lam = rc.gell_mann()


def rotations(Ts):
    T = [np.array(t, dtype=complex) for t in Ts]
    return [np.array([[np.trace(lam[a] @ t @ lam[b] @ t.conj().T).real / 2 for b in range(8)] for a in range(8)]) for t in T]


def levels(R, ph):
    M = sum(np.exp(1j * ph[m]) * R[m] + np.exp(-1j * ph[m]) * R[m].T for m in range(4))
    return np.linalg.eigvalsh(M)


def forms(R, trials=200):
    """every level of the eight satisfies A, B or C: the largest miss, and the number of levels on each"""
    rng = np.random.default_rng(0)
    worst, tally = 0.0, [0, 0, 0]
    for _ in range(trials):
        ph = rng.uniform(0, 2 * np.pi, 4)
        a = 2 * np.cos(ph[:3])
        b = 2 * np.cos(ph[3])
        q = (a ** 2).sum() - a[0] * a[1] - a[0] * a[2] - a[1] * a[2]
        for s in levels(R, ph):
            miss = [abs(s * s + b * s + b * b - 3 - q), abs(s * s + b * s + b * b - 3 - a.sum() ** 2), abs((s - b) ** 2 - q)]
            worst = max(worst, min(miss))
            tally[int(np.argmin(miss))] += 1
    return worst, [t / trials for t in tally]


def top(R, starts=300):
    """the largest level over all step factors of unit size"""
    from scipy.optimize import minimize
    rng = np.random.default_rng(1)
    best = -9.0
    for _ in range(starts):
        r = minimize(lambda ph: -levels(R, ph)[-1], rng.uniform(0, 2 * np.pi, 4), method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-12, maxiter=4000))
        best = max(best, -r.fun)
    return best


def tables(p):
    inv = np.array([0] + [pow(y, p - 2, p) for y in range(1, p)])
    n = np.bincount((np.arange(1, p) + inv[1:]) % p, minlength=p).astype(np.int64)          # n[a] = #{X : X + 1/X = a}
    a = np.arange(p)
    A1, A2, A3 = np.meshgrid(a, a, a, indexing="ij")
    q = (A1 * A1 + A2 * A2 + A3 * A3 - A1 * A2 - A1 * A3 - A2 * A3) % p
    wgt = (n[A1] * n[A2] * n[A3]).ravel()
    Wq = np.bincount(q.ravel(), weights=wgt, minlength=p).astype(np.int64)
    Wsum = np.bincount(((A1 + A2 + A3) % p).ravel(), weights=wgt, minlength=p).astype(np.int64)
    roots = [[] for _ in range(p)]
    for t in range(p):
        roots[t * t % p].append(t)
    return n, Wq, Wsum, roots


def counts(p, s, T):
    """the number of (X1, .., X4) modulo p on each piece at the level s"""
    n, Wq, Wsum, roots = T
    b = np.arange(p)
    v = (b * b + s * b + s * s - 3) % p
    NA = int((n * Wq[v]).sum())
    NB = int(sum(n[bb] * sum(Wsum[t] for t in roots[int(v[bb])]) for bb in range(p)))
    NC = int((n * Wq[(s - b) ** 2 % p]).sum())
    curve = int(sum(n[bb] * len(roots[int(v[bb])]) for bb in range(p)))                       # the points (X4, t) with t^2 = b^2 + s b + s^2 - 3
    return NA, NB, NC, curve


def brute(p, s):
    x = np.arange(1, p)
    inv = np.array([pow(int(y), p - 2, p) for y in x])
    a = (x + inv) % p
    a1, a2, a3, b = np.meshgrid(a, a, a, a, indexing="ij")
    q = (a1 * a1 + a2 * a2 + a3 * a3 - a1 * a2 - a1 * a3 - a2 * a3) % p
    g = (s * s + b * s + b * b - 3) % p
    return int((g == q).sum()), int((g == (a1 + a2 + a3) ** 2 % p).sum()), int(((s - b) ** 2 % p == q).sum())


def main():
    out = {}
    R = rotations(WEAVE)
    miss, tally = forms(R)
    out["forms"] = dict(miss=miss, levels_per_point=tally)
    print(f"Part 1. The eight levels at 200 random step factors lie on A, B, C (levels on each: {tally}); largest miss {miss:.1e}")
    out["tops"] = {"the weave on every plane": top(R)}
    for name, Ts in OTHERS.items():
        out["tops"][name] = top(rotations(Ts))
    print("Part 2. The largest level over step factors of unit size (8 on the free mesh):")
    for k, v in out["tops"].items():
        print(f"   {k}: {v:.9f}")
    ok = sum(brute(p, s) == counts(p, s, tables(p))[:3] for p in (5, 7, 11) for s in range(p))
    out["fast_count_against_plain"] = [ok, 23]
    print(f"Part 3. Counts modulo p.  The fast count against the plain one over all (X1..X4): {ok} of 23")
    primes = [p for p in range(5, 200) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
    T = {p: tables(p) for p in primes}
    lookup = ge.make_lookup()
    out["pieceB"] = []
    for s in (0, 1, 2, 3, 4, 5, 6, 7):
        N = {p: counts(p, s, T[p]) for p in primes}
        spread = lambda k: (min((N[p][k] - p ** 3) / p ** 2 for p in primes), max((N[p][k] - p ** 3) / p ** 2 for p in primes))
        row = dict(s=s, spread_A=spread(0), spread_B=spread(1), spread_C=spread(2))
        line = f"   s = {s}: (N - p^3)/p^2 ranges over  A [{spread(0)[0]:+.1f}, {spread(0)[1]:+.1f}]   B [{spread(1)[0]:+.1f}, {spread(1)[1]:+.1f}]   C [{spread(2)[0]:+.1f}, {spread(2)[1]:+.1f}]"
        if s not in (1, 2):
            # the curve of piece B: t^2 = b^2 + s b + s^2 - 3 with b = X + 1/X, that is y^2 = X^4 + s X^3 + (s^2 - 1) X^2 + s X + 1
            pari(f"Eq = ellminimalmodel(ellinit([{s}, 3*({s})^2/4 - 1, 2*({s}), -4, -3*({s})^2 + 4]));")
            cond = int(pari("ellglobalred(Eq)[1]"))
            lab = lookup("Q", cond, [int(pari(f"Eq[{i}]")) for i in range(1, 6)])
            good = [p for p in primes if cond % p]
            ap = {p: int(pari(f"ellap(Eq, {p})")) for p in good}
            passed = sum(N[p][3] == p - 3 - ap[p] for p in good)
            rest = [(N[p][1] - (p - 3 - ap[p]) * (p - 1) ** 3 / p) / p ** 2 for p in good]
            row.update(curve=lab, conductor=cond, curve_count=[passed, len(good)], rest_over_p2=[min(rest), max(rest)])
            line += f"\n          B's curve: {lab} (conductor {cond}); points (X4, t) = p - 3 - a_p at {passed} of {len(good)} primes; what is left of N_B, / p^2: [{min(rest):+.1f}, {max(rest):+.1f}]"
        out["pieceB"].append(row)
        print(line, flush=True)
    json.dump(out, open(os.path.join(HERE, "woven_pieces.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
