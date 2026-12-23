"""Checks for the note on the intelligence net: the unit of a medium, the excess cost of a mismatch,
the moment a rewrite pays, and the rule for rewriting without foreknowledge.

A medium is a list of statements with costs c_i. Its characteristic equation is sum x^(-c_i) = 1, with largest
root x0 (Shannon 1948: the number of messages of total cost n grows as x0^n).

Parts:
  A  roots of three media, and the count of messages by cost for dot (1) and dash (2)
  B  the excess cost of a source p in a medium with costs c equals the divergence D(p || x0^(-c)) / log x0
  C  the net that sees ABAB...: the total with and without the wire, by length
  D  a source that drifts between two distributions, a net that pays R for a rewrite:
     the rule "rewrite when the excess paid reaches R" against the best choice in hindsight, and the same rule
     with the surprise of a change, log2 L, added to the threshold
"""
import json
import math

import numpy as np
from scipy.optimize import brentq

OUT = {}


def root(costs):
    return brentq(lambda x: sum(x ** -c for c in costs) - 1, 1.0000001, 100)


# ---- A
media = {"bit: costs 1, 1": [1, 1], "dot and dash: costs 1, 2": [1, 2], "costs 1, 1, 2": [1, 1, 2],
         "costs 1, 2, 2": [1, 2, 2]}
OUT["A_roots"] = {k: root(v) for k, v in media.items()}
x0 = root([1, 2])
p = [x0 ** -1, x0 ** -2]
H = -sum(q * math.log2(q) for q in p)
counts = [1, 1]
for n in range(2, 13):
    counts.append(counts[-1] + counts[-2])
OUT["A_dot_dash"] = {"x0": x0, "p": p, "bits_per_symbol": H, "mean_cost": p[0] + 2 * p[1],
                     "rate": H / (p[0] + 2 * p[1]), "log2_x0": math.log2(x0), "equal_use_rate": 1 / 1.5,
                     "messages_by_cost_0_to_12": counts,
                     "count_over_x0^n": [counts[n] / x0 ** n for n in range(13)],
                     "second_root_ratio": (1 / x0) / x0}

# ---- B
cases = []
rng = np.random.default_rng(0)
for _ in range(200):
    k = int(rng.integers(2, 6))
    c = rng.integers(1, 5, size=k).astype(float)
    x = root(list(c))
    q = x ** -c
    pr = rng.dirichlet(np.ones(k))
    Hp = -(pr * np.log(pr)).sum()
    excess = (pr * c).sum() - Hp / math.log(x)
    div = (pr * np.log(pr / q)).sum() / math.log(x)
    cases.append(abs(excess - div) < 1e-9)
pr, c = np.array([.25, .25, .5]), np.array([1., 2., 2.])
OUT["B_excess_is_divergence"] = {"passed": int(sum(cases)), "tried": len(cases),
                                 "hand_case_cost": float((pr * c).sum()),
                                 "hand_case_entropy_bits": float(-(pr * np.log2(pr)).sum())}

# ---- C
OUT["C_abab"] = {str(n): {"one node": n, "with the wire": 2 + 1} for n in (2, 3, 4, 8)}

# ---- D
c0, c1 = np.array([1., 2., 2.]), np.array([2., 2., 1.])
P = [np.array([.5, .25, .25]), np.array([.25, .25, .5])]
N = 1_000_000


def run(L, R, seed):
    rng = np.random.default_rng(seed)
    flips = rng.random(N) < 1 / L
    regime = np.cumsum(flips) % 2
    u = rng.random(N)
    x = np.where(regime == 0, np.searchsorted(np.cumsum(P[0]), u), np.searchsorted(np.cumsum(P[1]), u))
    x = np.minimum(x, 2)
    cost = np.stack([c0[x], c1[x]])                    # cost of each symbol under each code
    true = cost[regime, np.arange(N)].sum()            # the code of the true regime, rewrites free
    # the rule: rewrite when the excess paid over the other code, counted from its lowest point, reaches a
    # threshold; the plain threshold is the price R, and the second adds the surprise of a change, log2 L
    d = cost[0] - cost[1]

    def rule(threshold):
        k, s, total, rewrites = 0, 0.0, 0.0, 0
        for t in range(N):
            total += cost[k, t]
            s = max(0.0, s + (d[t] if k == 0 else -d[t]))
            if s >= threshold:
                k, s = 1 - k, 0.0
                total += R
                rewrites += 1
        return total, rewrites

    online, rewrites = rule(R)
    online2, rewrites2 = rule(R + math.log2(L))
    # the best in hindsight: least total of symbol costs plus R for each change of code
    a, b = 0.0, 0.0
    for t in range(N):
        a, b = min(a, b + R) + cost[0, t], min(b, a + R) + cost[1, t]
    best = min(a, b)
    never = min(cost[0].sum(), cost[1].sum())
    return {"L": L, "R": R, "switches": int(flips.sum()), "rewrites": rewrites,
            "excess_rule": online - true, "excess_hindsight": best - true, "excess_never": never - true,
            "ratio": (online - true) / (best - true),
            "rewrites_with_surprise": rewrites2, "excess_rule_with_surprise": online2 - true,
            "ratio_with_surprise": (online2 - true) / (best - true)}


rows = [run(L, R, 10 * i + j) for i, L in enumerate((100, 1000, 10000)) for j, R in enumerate((8, 32, 128))]
OUT["D_rewrite_rule"] = rows

with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
print(json.dumps({k: v for k, v in OUT.items() if k != "D_rewrite_rule"}, indent=1))
for r in rows:
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
