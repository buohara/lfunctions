"""Row 8: slow flow past spheres at the whole vectors of Z^3 (Hasimoto). Run time: about 60 s.

Action of Stokes flow: int (mu |nabla u|^2 - 2 p nabla.u - 2 f.u); equations mu nabla^2 u = nabla p - f, nabla.u = 0.
On the character exp(2 pi i k.x) of the translations (k in the dual group Z^3) the response to a force is
    u_k = (1 - k^ k^) f / (4 pi^2 mu |k|^2),
whose isotropic part, by the cubic symmetry of the group, is (2/3) / (4 pi^2 mu |k|^2) times f: two thirds of the
Coulomb response.  The regular part at a sphere of the sum over all characters except k = 0 (the mean flow) is
therefore (1/(6 pi mu)) Z(1/2), with Z(s) = sum over n != 0 in Z^3 of |n|^(-2s), continued in s.
The drag on a sphere of radius a is 6 pi mu a U / (1 + a Z(1/2) + ...) = 6 pi mu a U / (1 - xi a + ...), xi = -Z(1/2).
At volume fraction c = (4 pi/3) a^3: xi a = xi (3/(4 pi))^(1/3) c^(1/3).

The L-function question: the counts r_3(m) have no Euler product (row 6), so Z(s) is not a product of L-functions.
Candidate search for xi as before, with values at s = 1/2, 1 and 3/2 (Z(1/2) and Z(1) are exchanged by the
functional equation, d/2 - s).
"""
import json, itertools
from mpmath import mp, mpf, pi, sqrt, zeta, log, pslq, catalan
from cypari import pari
from common import continued_sum, L

mp.dps = 40
out = {}
Z = continued_sum(3, "0.5", False)
xi = -Z
out["xi = -Z(1/2)"] = mp.nstr(xi, 30)
out["xi (3/(4 pi))^(1/3), Hasimoto's coefficient of c^(1/3)"] = mp.nstr(xi * (3 / (4 * pi)) ** (mpf(1) / 3), 20)
Z1 = continued_sum(3, "1", False)
out["Z(1), the partner under s -> 3/2 - s"] = mp.nstr(Z1, 30)
# functional equation check: pi^-s Gamma(s) Z(s) = pi^-(3/2-s) Gamma(3/2-s) Z(3/2-s)
from mpmath import gamma
s = mpf("0.3")
out["functional equation at s = 0.3"] = mp.nstr(pi ** -s * gamma(s) * continued_sum(3, s, False)
                                              - pi ** -(1.5 - s) * gamma(1.5 - s) * continued_sum(3, 1.5 - s, False), 3)


def dirichlet(d, s):
    return mp.dirichlet(s, [int(pari.kronecker(d, a)) for a in range(abs(d))])


ds = [-3, -4, -7, -8, 5, 8, 12, -24, 24, -20]
cands = {"pi": pi, "sqrt2": sqrt(2), "sqrt3": sqrt(3), "log2": log(2), "G": catalan,
         "zeta(1/2)": zeta(mpf(1) / 2), "zeta(3/2)": zeta(mpf(3) / 2)}
for sv in [mpf(1) / 2, mpf(1), mpf(3) / 2]:
    Ls = {d: dirichlet(d, sv) for d in ds}
    for d, v in Ls.items():
        cands[f"L({sv},{d})"] = v
        if sv != 1:
            cands[f"zeta({sv})L({sv},{d})"] = zeta(sv) * v
    for d1, d2 in itertools.combinations(ds, 2):
        cands[f"L({sv},{d1})L({sv},{d2})"] = Ls[d1] * Ls[d2]
names = list(cands)
hits = []
for k in names:
    rel = pslq([xi, mpf(1), cands[k]], maxcoeff=10 ** 4, maxsteps=10 ** 5)
    if rel and rel[0]:
        hits.append([k, rel])
npairs = 0
for k1, k2 in itertools.combinations(names, 2):
    npairs += 1
    rel = pslq([xi, cands[k1], cands[k2]], maxcoeff=10 ** 3, maxsteps=10 ** 5)
    if rel and rel[0]:
        hits.append([k1, k2, rel])
out["candidate search for xi"] = {"single, xi = a + b c, height 1e4": len(names),
                                  "pairs, xi = a c1 + b c2, height 1e3": npairs, "digits": 40, "hits": hits}
json.dump(out, open("row8.json", "w"), indent=1)
for k, v in out.items():
    print(k, ":", v)
