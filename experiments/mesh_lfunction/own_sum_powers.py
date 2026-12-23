"""D's own sum for any group as a power of eta, and the test of the unit on SU(2).

With the gluon of each group at 1 (c = D^2 divided by 2 for SU(2) and the rotors' halves, by 3 for SU(3)), D's
own sum, the sum over the labels of dimension x character at the special class x q^c, is prod (1 - q^n)^dim,
with dim the dimension of the group. For a product of groups D^2 adds, so the sums multiply and the dimensions
add: 6 for the rotors of 4D, 3 for SU(2), 8 for SU(3).

The test. `pair_wave_labels.py` and `pair_eta_sides.py` joined the rotors and SU(3) prime by prime, which gave
the field of the 12th roots of 1 and its unit. The same two joins are applied to SU(2).

 Join prime by prime. The entry of SU(2)'s own sum at the label p is p chi_-4(p), a rational number; times the
   rotors' gamma^2 + mirror it stays in Q(i), which has no unit of infinite order.
 Join by adding D^2 (the own sum of the product group). The sum is eta to the total dimension. It is checked
   whether its terms are not 0 only at the norms of Q(w) or of Q(i).

Sign and limit: every sum begins 1 - dim q, the vacuum and the gluon. By hand for SU(2): labels m = 1, 3, 5, 7
have c = (m^2 - 1)/8 = 0, 1, 3, 6 and dimension x character = 1, -3, 5, -7.
"""
import json
import os

import cypari

pari = cypari.pari
pari.allocatemem(2 * 10**9)
M = 20000
OUT = {}


def co(expr):
    pari(f"ser = {expr} + O(q^{M + 1})")
    val = int(pari("valuation(ser,q)"))
    a = [0] * val + [int(x) for x in pari("Vec(ser)")]
    return (a + [0] * (M + 1))[:M + 1]


E = [int(x) for x in pari("Vec(eta(q + O(q^400))^3)")]
F = [0] * 400
for m in range(1, 60):
    if (m * m - 1) % 8 == 0 and (m * m - 1) // 8 < 400:
        F[(m * m - 1) // 8] += m * [0, 1, 0, -1][m % 4]
OUT["SU(2) own sum = prod (1 - q^n)^3"] = [sum(F[k] == E[k] for k in range(400)), 400]
OUT["SU(2) first terms"] = {k: F[k] for k in range(12) if F[k]}


def is_norm(n, bad):
    f = pari(f"factor({n})")
    return all(not (bad(int(f[0][i])) and int(f[1][i]) % 2) for i in range(len(f[0])))


rows = {}
for name, dim, expr, step, res in (
        ("rotors of 4D", 6, "q*eta(q^4+O(q^20100))^6", 4, 1),
        ("SU(3)", 8, "q*eta(q^3+O(q^20100))^8", 3, 1),
        ("rotors x SU(3)", 14, "q^7*eta(q^12+O(q^20100))^14", 12, 7),
        ("rotors x SU(2)", 9, "q^3*eta(q^8+O(q^20100))^9", 8, 3),
        ("SU(2) x SU(3)", 11, "q^11*eta(q^24+O(q^20100))^11", 24, 11),
        ("rotors x SU(2) x SU(3)", 17, "q^17*eta(q^24+O(q^20100))^17", 24, 17)):
    a = co(expr)
    idx = [n for n in range(1, M + 1) if n % step == res]
    rows[name] = dict(
        dimension=dim, terms=len(idx), not_zero=sum(1 for n in idx if a[n]),
        not_zero_off_the_norms_of_Q_w=sum(1 for n in idx if a[n] and not is_norm(n, lambda p: p % 3 == 2)),
        not_zero_off_the_norms_of_Q_i=sum(1 for n in idx if a[n] and not is_norm(n, lambda p: p % 4 == 3)))
    if dim == 14:
        rows[name]["entries_at_primes"] = {p: a[p] for p in range(2, 130) if a[p] and pari(f"isprime({p})")}
    print(name, rows[name], flush=True)
OUT["sums by adding D^2"] = rows
OUT["join prime by prime"] = {"rotors with SU(3)": "the field of the 12th roots of 1, unit (1 + sqrt 3)/(1 + i)",
                              "rotors with SU(2)": "Q(i), no unit of infinite order"}
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "own_sum_powers.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
print(OUT["SU(2) own sum = prod (1 - q^n)^3"], OUT["SU(2) first terms"])
