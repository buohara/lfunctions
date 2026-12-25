"""g-crystals, part 2: one value for each row, and the test of where the twist of row 9 comes from.

row 5   resistances from W at E = 4: square across a diagonal, triangular at two steps in a line
row 7   Z(1) = sum over the steps of exp(-pi |k|^2): square and triangular
row 9   response R(E) = coefficient of 1 in 1/(E - x - 1/x - y - 1/y) against L(C_E twisted, 1); the same for the triangular
        crystal against its curve untwisted, twisted by -1 (chi_-4) and by -3 (chi_-3): the prediction of board message 90
row 12  the response in Heis(-1) at E = 3, read by hand as 3 R(5)
row 14  Watson's three constants against L(f, 1) of the weight-3 newforms of levels 24, 16, 12
Run:  python3 values.py   (about a minute)
"""
import json
from mpmath import mp, mpf, quad, pi, sqrt, cos, sin, exp, besseli, hyp3f2, inf, nsum, identify
from cypari import pari
mp.dps = 30; pari.set_real_precision(38)
out = {}
P = lambda s: pari(s)

def resp_sq(E):   # (1/2pi) int dtheta / sqrt((E - a)^2 - 4), a = 2 cos theta; the y-sum taken at its residue
    return quad(lambda t: 1 / sqrt((E - 2 * cos(t)) ** 2 - 4), [0, pi]) / pi
def resp_tri(E):  # the y-residue: |1 + x|^2 = 2 + a
    return quad(lambda t: 1 / sqrt((E - 2 * cos(t)) ** 2 - 4 * (2 + 2 * cos(t))), [0, pi]) / pi

def curve(fstr, c):   # Jacobian of y^2 = c f(a), as a Weierstrass curve over Q
    e = P(f'ellinit(ellfromeqn(y^2 - ({c})*({fstr})))'); e = P(f'ellinit(ellminimalmodel({e}))') if False else e
    return e
def Lval(e):
    return mpf(str(P(f'lfun({e},1)')))
def cond(e): return int(P(f'ellglobalred({e})[1]'))

# ---- row 5
def _diag(t):
    A = 4 - 2 * cos(t); s = 2 * sin(t / 2) * sqrt(6 - 2 * cos(t))   # A^2 - 4 = 4 sin^2(t/2)(6 - 2 cos t)
    return mpf(1) / 2 if s == 0 else (1 - cos(t) * (A - s) / 2) / s
R_diag = quad(_diag, [0, pi]) / pi
R_tri2 = quad(lambda t: sin(t) ** 2 / (sin(t / 2) * sqrt(14 - 2 * cos(t))), [0, pi]) / pi   # (6 - a)^2 - 4(2 + a) = 4 sin^2(t/2)(14 - a)
out['row 5 square diagonal'] = [str(R_diag), str(2 / pi)]
out['row 5 triangular two steps'] = [str(R_tri2), str(mpf(8) / 3 - 4 * sqrt(3) / pi)]

# ---- row 7
Zsq = nsum(lambda m, n: exp(-pi * (m * m + n * n)), [-inf, inf], [-inf, inf])
Ztr = nsum(lambda m, n: exp(-pi * 2 / sqrt(3) * (m * m - m * n + n * n)), [-inf, inf], [-inf, inf])
out['row 7 Z(1) square, triangular'] = [str(Zsq), str(Ztr)]

# ---- row 9 and the twist test
sq, tri = {}, {}
for E in range(5, 13):
    f = f'(x^2-4)*((({E})-x)^2-4)'; R = resp_sq(E)
    rec = {'R': str(R)}
    for name, c in (('untwisted', 1), ('chi_-4', -1), ('chi_-3', -3)):
        e = curve(f, c); L = Lval(e)
        rec[name] = {'conductor': cond(e), 'L(1)': str(L), 'R pi / L': (str(identify(R * pi / L)) if abs(L) > 1e-20 else 'L = 0')}
    sq[E] = rec
for E in range(7, 15):
    f = f'(x^2-4)*((({E})-x)^2-4*(x+2))'; R = resp_tri(E)
    rec = {'R': str(R)}
    for name, c in (('untwisted', 1), ('chi_-4', -1), ('chi_-3', -3)):
        e = curve(f, c); L = Lval(e)
        rec[name] = {'conductor': cond(e), 'L(1)': str(L), 'R pi / L': (str(identify(R * pi / L)) if abs(L) > 1e-20 else 'L = 0')}
    tri[E] = rec
out['row 9 square'] = sq
out['row 9 test: triangular'] = tri

# the triangular quartic against the curve of characters itself: N_p - p + a_p over primes
e_tri = curve('(x^2-4)*((7-x)^2-4*(x+2))', 1)
cnt = {}
for p in [int(q) for q in P('primes([5,90])')]:
    inv = [0] + [pow(k, p - 2, p) for k in range(1, p)]
    N = sum(1 for x in range(1, p) for y in range(1, p) if (x + inv[x] + y + inv[y] + x * inv[y] + y * inv[x] - 7) % p == 0)
    cnt[p] = N - p + int(P(f'ellap({e_tri},{p})'))
out['row 9 test: triangular E = 7, N_p - p + a_p(quartic)'] = cnt

# ---- row 12
out['row 12 Heis(-1), E = 3: 3 R(5), README'] = [str(3 * resp_sq(5)), '0.7621495201']

# ---- row 14
W6 = 6 * quad(lambda x: (exp(-2 * x) * besseli(0, 2 * x)) ** 3, [0, 1, 10, inf])
W8 = hyp3f2(0.5, 0.5, 0.5, 1, 1, 1)
out['row 14 W simple, body-centred'] = [str(W6), str(W8)]
forms = {}
for N, D in ((24, -24), (24, -8), (24, -3), (24, -4), (16, -4), (12, -3)):
    try:
        P(f'mf=mfinit([{N},3,{D}],0)')
        nb = int(P('#mfeigenbasis(mf)'))
        for k in range(1, nb + 1):
            vals = [str(v) for v in P(f'my(F=mfeigenbasis(mf)[{k}]); [lfun(lfunmf(mf,F,b),1) | b<-[1..mfembed(F)[1][1]*0+#mfembed(F,1)]]') ] if False else None
            Ls = P(f'my(F=mfeigenbasis(mf)[{k}], LL=lfunmf(mf,F)); if(type(LL)=="t_VEC", [lfun(l,1)|l<-LL], [lfun(LL,1)])')
            ap = P(f'my(F=mfeigenbasis(mf)[{k}]); mfcoefs(F,8)')
            forms[f'{N}.3 char {D} #{k}'] = {'coefficients 0..8': str(ap), 'L(1)': [str(l) for l in Ls]}
    except Exception as ex:
        forms[f'{N}.3 char {D}'] = 'error ' + str(ex)[:80]
out['row 14 newforms'] = forms
out['row 14 targets'] = {'3 sqrt6 L/pi = W6 -> L': str(W6 * pi / (3 * sqrt(6))), '8 L/pi = W8 -> L': str(W8 * pi / 8),
                         '6 sqrt3 L/pi = 1.3446611832 -> L': str(mpf('1.3446611832') * pi / (6 * sqrt(3)))}
json.dump(out, open('/home/ben/chipalgebra/mining/g-crystals/values.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
