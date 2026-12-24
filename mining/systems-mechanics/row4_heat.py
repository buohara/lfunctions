"""Row 4, heat in a ring of circumference 2 pi: the chain, then the comparison. Run time: about 5 s. Output: results_row4.json."""
import json
import sympy as sp, mpmath as mp
from common import MV
mp.mp.dps = 40
R = {}
t, x = sp.symbols("t x", real=True)
# 1. D. Basis: e1 (the circle), e+ and e- with squares 1, 1, -1; n and m are null vectors, scaled below so that n m' + m' n = -1
sig = (1, 1, -1)
h = sp.Rational(1, 2)
e1 = MV({1: 1}, sig)
n = MV({2: h, 4: h}, sig)
m = MV({2: -1, 4: 1}, sig)
anti = n * m + m * n
u, v = sp.Function("u")(t, x), sp.Function("v")(t, x)
U = MV({0: u}, sig)
d = lambda F, s: MV({k: sp.diff(c, s) for k, c in F.t.items()}, sig)
s_ = anti.scalar_part()
D = lambda F: e1 * d(F, x) + n * d(F, t) + m * F * (-1 / s_)           # D = e d_x + n d_t + m', n m' + m' n = -1
D2 = D(D(U))
eqD = sp.simplify(D2.scalar_part() - (sp.diff(u, x, 2) - sp.diff(u, t))) == 0 and D2.grades() == [0]
lag = (MV({0: v}, sig) * D2).scalar_part()                            # action <v D^2 u>
by_v = sp.diff(lag, v)
eqv = sp.simplify(sp.diff(v, x, 2) + sp.diff(v, t))
print("null squares:", (n * n).is_zero(), (m * m).is_zero(), "; D^2 u = u_xx - u_t:", eqD, "; action <v D^2 u> varied by v:", by_v, "; by u:", eqv)
R["D"] = dict(null=[(n * n).is_zero(), (m * m).is_zero()], D2=bool(eqD), by_v=str(by_v), by_u=str(eqv))
# 2. characters exp(I k x) unchanged by a whole turn: k whole. D^2 on them: -k^2 - d_t = 0, so exp(-k^2 t)
theta = lambda s: 1 + 2 * mp.nsum(lambda k: mp.exp(-s * k * k), [1, mp.inf])
# 3. transform
g = tr = 0
for s in (mp.mpf(1), mp.mpf("1.5"), mp.mpf(2), mp.mpf(3), mp.mpc(1, 2)):
    I = mp.quad(lambda a: a ** (s - 1) * (theta(a) - 1), [mp.mpf(1) / 200, mp.mpf("0.1"), 1, 5, 20, 60])
    e = mp.mpf(1) / 200                                               # below e the sum is sqrt(pi/a) - 1 up to exp(-pi^2/e)
    I += mp.sqrt(mp.pi) * e ** (s - h) / (s - h) - e ** s / s
    r = 2 * mp.gamma(s) * mp.zeta(2 * s)
    tr += 1; g += abs(I - r) < mp.mpf(10) ** -20 * abs(r)
R["transform"] = [g, tr]
print("int t^(s-1) (theta - 1) dt = 2 Gamma(s) zeta(2s): %d of %d values of s, 20 digits" % (g, tr))
# 4. the mirror t -> pi^2/t, two sums computed separately
g = tr = 0
for j in range(1, 41):
    a = mp.mpf(j) / 8
    left = theta(a); right = mp.sqrt(mp.pi / a) * theta(mp.pi ** 2 / a)
    tr += 1; g += abs(left - right) < mp.mpf(10) ** -35
R["mirror"] = [g, tr]
print("theta(t) = sqrt(pi/t) theta(pi^2/t): %d of %d t, 35 digits" % (g, tr))
# 5. does Frobenius force the mirror? remove the factor of one prime q: every other factor is unchanged
out = {}
for q in (2, 3, 5):
    f = lambda a: theta(a) - theta(q * q * a)                        # the k not divisible by q
    # f(t) = c t^(-1/2) f(b/t) fails for every c, b: f grows as t^(-1/2) at small t, the right side vanishes as exp(-b/t)
    b = (mp.pi / q) ** 2
    rat = [f(a) * mp.sqrt(a) / f(b / a) for a in (mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf(1), mp.mpf(3))]
    out[q] = [mp.nstr(z, 8) for z in rat]
R["one_factor_removed"] = out
print("one factor removed, f(t) sqrt(t) / f((pi/q)^2/t), not constant, no mirror of the first form:", out)
# 6. values
val = {"theta(pi) = pi^(1/4)/Gamma(3/4)": (theta(mp.pi), mp.pi ** mp.mpf("0.25") / mp.gamma(mp.mpf("0.75"))),
       "time-integrated excess at the source = 2 zeta(2) = pi^2/3": (2 * mp.nsum(lambda k: 1 / mp.mpf(k) ** 2, [1, mp.inf]), mp.pi ** 2 / 3)}
# direct: solve the steady problem -g'' = delta - 1/(2 pi), mean zero: g(0) = pi/6; excess = 2 pi g(0)
xx = sp.symbols("xx"); c = sp.symbols("c")
gx = xx ** 2 / (4 * sp.pi) - xx / 2 + c
c0 = sp.solve(sp.integrate(gx, (xx, 0, 2 * sp.pi)), c)[0]
print("steady problem solved directly: 2 pi g(0) =", sp.simplify(2 * sp.pi * c0))
R["steady"] = str(sp.simplify(2 * sp.pi * c0))
for k_, (a, b) in val.items():
    print(k_, mp.nstr(a, 30), mp.nstr(b, 30)); R[k_] = [mp.nstr(a, 30), mp.nstr(b, 30)]
json.dump(R, open("results_row4.json", "w"), indent=1)
