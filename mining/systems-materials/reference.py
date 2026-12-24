"""Targets computed apart from the chain's scripts. (run time: 10 s)
Response: integral of exp(-5t) Z(t), Z(t) = scalar part of exp(t Delta) = I0(2t)^2, the weight exp(-t E) with E = -Delta.
Cubic constants: the Gamma forms printed in Guttmann, arXiv:1004.1435, section 1.1.
Magnet: 2 / log(1 + sqrt2) (Onsager 1944).  Mean of log|E|: Wu, cond-mat/0303251, eqs. 10 and 14, per dimer."""
import json
from mpmath import mp, mpf, quad, besseli, exp, inf, gamma, pi, sqrt, log
mp.dps = 30
r = json.load(open("cubic.json")); s = json.load(open("square_field.json")); t = json.load(open("touching.json")); m = json.load(open("magnet.json"))
out = {}
z = quad(lambda x: exp(-5 * x) * besseli(0, 2 * x) ** 2, [0, 1, 5, 20, 100])
out["response E=5"] = [mp.nstr(z, 20), "difference", mp.nstr(abs(z - mpf(s["response E=5"])), 3)]
g = {"sc": (sqrt(3) - 1) / (32 * pi ** 3) * (gamma(mpf(1) / 24) * gamma(mpf(11) / 24)) ** 2, "bcc": gamma(mpf(1) / 4) ** 4 / (4 * pi ** 3),
     "fcc": 9 * gamma(mpf(1) / 3) ** 6 / (2 ** (mpf(14) / 3) * pi ** 4)}
for k, v in g.items(): out[k] = [mp.nstr(v, 22), "difference", mp.nstr(abs(v - mpf(r[k]["W"])), 3)]
out["T_c"] = mp.nstr(abs(2 / log(1 + sqrt(2)) - mpf(m["T_c = 1/K_c"])), 3)
out["Wu honeycomb 0.323065947, square 0.583121808"] = [t["mean log|E|, honeycomb"][0], s["even q: mean log|E|"]["2"][3]]
json.dump(out, open("reference.json", "w"), indent=1); print(json.dumps(out, indent=1))
