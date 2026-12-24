"""The targets by direct sums and direct integration, with no L-function used. Run time: under 1 min. Writes
reference.json, and prints each number beside the chain's side from rotor_ring.json (run rotor_ring.py first).
"""
import json
import os

import mpmath as mp

mp.mp.dps = 40
HERE = os.path.dirname(os.path.abspath(__file__))
REF = {}
E = mp.exp


def tot(f, start=0, step=1):
    """plain sum until the terms are below 1e-45"""
    s, k, small = mp.mpf(0), start, 0
    while small < 6:
        x = f(k)
        s += x
        small = small + 1 if abs(x) < mp.mpf(10)**-45 else 0
        k += step
    return s


# ring: partition function without the wave k = 0
mp.mp.dps = 25
ring = lambda t: 2 * tot(lambda k: E(-k * k * t), 1)
mol = lambda t: tot(lambda m: m * E(-m * m * t / 4), 1, 2)                              # exp(-t/4) Z(t)
qt = lambda j: 1 if j % 4 < 2 else -1                      # 1 + 2 cos(pi/2) + ... + 2 cos(j pi/2)
quarter = lambda t: tot(lambda m: qt((m - 1) // 2) * E(-m * m * t / 4), 1, 2)
for j in range(12):
    assert abs(1 + 2 * sum(mp.cos(k * mp.pi / 2) for k in range(1, j + 1)) - qt(j)) < 1e-20


def head(Z, s):
    """the integral over 1e-4 < t < 1, on t = x^4"""
    return mp.quad(lambda x: 4 * x**3 * x**(4 * (s - 1)) * Z(x**4), mp.linspace(mp.mpf(1) / 10, 1, 7))


def full(Z, s, power):
    """integral of t^(s-1) Z(t) over t > 0: quadrature above 1e-4, and below it Z = A t^-power + B fitted at 1e-4"""
    a = mp.mpf(10)**-4
    low = 0
    c = [Z(a), Z(a / 2)]
    # Z = A t^-power + B with corrections of order t
    A = (c[1] - c[0]) / ((a / 2)**-power - a**-power) if power else 0
    B = c[0] - A * a**-power
    low = A * a**(s - power) / (s - power) + B * a**s / s
    return low + head(Z, s) + mp.quad(lambda t: t**(s - 1) * Z(t), [1, 2, 4, 8, 16, 40, 100, 240])


for s in (1, 2, 3):
    REF[f"ring Mellin s={s}"] = full(ring, s, mp.mpf(1) / 2)
for s in (2, 3, 4):
    REF[f"molecule Mellin s={s}"] = full(mol, s, 1)
    REF[f"quarter turn Mellin s={s}"] = full(quarter, s, 0)

mp.mp.dps = 40
# ring: response at the source of -(d + i a)^2 G = delta; G = exp(-i a x)(u + v x), equal values at 0 and 2 pi, and
# the slope falls by 1 at the source. For a = 0: G = x^2/(4 pi) - x/2 + pi/6, which has mean 0
for name, a in (("1/5", mp.mpf(1) / 5), ("2/5", mp.mpf(2) / 5)):
    z = mp.expjpi(-2 * a)
    v = -1 / (1 - z)
    REF[f"ring A={name}, sum 1/(k+a)^2"] = mp.re(2 * mp.pi * z * 2 * mp.pi * v / (1 - z))
REF["ring zeta(2)"] = mp.pi * -mp.quad(lambda x: x * x / (4 * mp.pi) - x / 2, [0, 2 * mp.pi]) / (2 * mp.pi)

for name, t in (("1/50", mp.mpf(1) / 50), ("1/20", mp.mpf(1) / 20)):
    Z = tot(lambda j: (2 * j + 1) * E(-t * j * (j + 1)))
    REF[f"Z molecule t={name}"] = Z
    REF[f"expectation of a quarter turn t={name}"] = tot(lambda j: qt(j) * E(-t * j * (j + 1))) / Z
EXTRA = {}
for name, t in (("1/2", mp.mpf(1) / 2), ("1", mp.mpf(1)), ("2", mp.mpf(2))):
    Z = tot(lambda j: (2 * j + 1) * E(-t * j * (j + 1)))
    EXTRA[f"expectation of a quarter turn t={name}"] = mp.nstr(tot(lambda j: qt(j) * E(-t * j * (j + 1))) / Z, 15)
for Tk in (20, 77, 300):
    t = mp.mpf("85.3") / Tk
    ev = tot(lambda j: (2 * j + 1) * E(-t * j * (j + 1)), 0, 2)
    od = tot(lambda j: (2 * j + 1) * E(-t * j * (j + 1)), 1, 2)
    REF[f"H2 even minus odd, {Tk} K"] = ev - od
    EXTRA[f"H2 share of para at {Tk} K, percent, rigid, 85.3 K"] = mp.nstr(100 * ev / (ev + 3 * od), 6)

# CO lines j -> j + 1 = n in MHz, from the table of recommended rest frequencies of Lovas, J. Phys. Chem. Ref. Data
# (NIST reprint 1.555771): 2 n B for the rigid action; a stretch adds -4 D n^3 (a measured constant, not derived)
CO = {2: 230537.990, 3: 345795.975, 4: 461040.766, 6: 691473.048, 7: 806651.770}
EXTRA["CO: (line n / n) / (line 2 / 2), 1 for the rigid action"] = {n: round(x / n / (CO[2] / 2), 6) for n, x in CO.items()}
D0 = (CO[2] / 2 - CO[3] / 3) / (4 * (9 - 4))
B0 = CO[2] / 4 + 2 * D0 * 4
EXTRA["CO, B and D fitted on lines 2, 3: lines 4, 6, 7 predicted minus measured, MHz"] = [
    round(2 * B0 * n - 4 * D0 * n**3 - CO[n], 3) for n in (4, 6, 7)] + [f"B={B0:.4f}, D={D0:.6f}"]

# Fock's kernel K = 1/(2 pi^2 |x - y|^2) on unit rotors. K twice, at angle t between two rotors, by direct integration;
# the angle around the axis integrates to a logarithm. Then the sum over all states of K^4
mp.mp.dps = 20


def K2(t):
    def inner(s):
        if abs(s - t) < 1e-25 or s <= 0 or s >= mp.pi or t <= 0 or t >= mp.pi:
            return mp.mpf(0)                       # an end point of the quadrature, where the integrand has a logarithm
        P, Q = 2 * mp.sin((t - s) / 2)**2 + 2 * mp.sin((t + s) / 2)**2, 2 * mp.sin(t) * mp.sin(s)
        # the angle around the axis: 2 pi log((P + Q)/(P - Q))/Q, and 4 pi/P where Q is small
        around = 4 * mp.pi / P if Q < 1e-8 * P else 4 * mp.pi * mp.log(mp.sin((t + s) / 2) / abs(mp.sin((t - s) / 2))) / Q
        return mp.cos(s / 2)**2 * around                 # sin(s)^2 / (2 - 2 cos s)
    return mp.quad(inner, [0, t / 2, t, (t + mp.pi) / 2, mp.pi]) / (4 * mp.pi**4)


k4 = 2 * mp.pi**2 * mp.quad(lambda t: 4 * mp.pi * mp.sin(t)**2 * K2(t)**2, [0, mp.pi], maxdegree=4)
EXTRA["sum over states of K^4 by integration, zeta(2)"] = [mp.nstr(k4, 15), mp.nstr(mp.zeta(2), 15)]

mp.mp.dps = 40
LS = json.load(open(os.path.join(HERE, "rotor_ring.json")))["l_side"]
table = {}
for k, v in REF.items():
    table[k] = dict(direct=mp.nstr(v, 25), chain=LS[k][:28], relative=mp.nstr(abs(v / mp.mpf(LS[k]) - 1), 2))
json.dump(dict(table=table, extra=EXTRA), open(os.path.join(HERE, "reference.json"), "w"), indent=1)
for k, v in {**table, **EXTRA}.items():
    print(k, ":", v)
