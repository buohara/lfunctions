"""Zeros of V(x) (x = t^2 = -alpha^2) from the exact coefficients in q100.json, by Newton on truncations; and the alpha from ratios of q_l. Run time 10 s."""
import json, sys, mpmath as mp
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
mp.mp.dps = 400
d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else 'q100.json'))
V = [mp.mpf(F(x).numerator) / F(x).denominator for x in d['V']]
q = [mp.mpf(F(x).numerator) / F(x).denominator for x in d['q']]
h = [mp.mpf(F(x).numerator) / F(x).denominator for x in d['h']]
print('log10 |V_n|:', [int(mp.log10(abs(v))) if v else None for v in V[::10]])
def root(c, x0):
    x = mp.mpf(x0)
    for _ in range(200):
        f = sum(cn * x**n for n, cn in enumerate(c)); fp = sum(n * cn * x**(n - 1) for n, cn in enumerate(c) if n)
        x -= f / fp
    return x
for K in (60, 80, 100, 120, len(V) - 1):
    x = root(V[:K + 1], -0.343); print(K, 'zero of V near -0.343: alpha =', mp.nstr(mp.sqrt(-x), 60))
a1 = mp.sqrt(-root(V, -0.343))
print('ratio estimate alpha from q_100/q_99:', mp.nstr(1 / mp.sqrt(q[100] / q[99]), 30))
print('other real zeros of V (x<0):', [mp.nstr(mp.sqrt(-root(V, -s * s)), 20) for s in (2.2, 3.75, 5.3)])
# h(x) zeros, sign of x in h: V(t^2) = h(t) h(-t)?
print('h coefficients count', len(h))
# residue: q_l alpha1^(2l) -> m sqrt3/pi; prediction 2 says a V_a / N = 4 pi/(3 sqrt3) at a simple magic value
x0 = -a1**2
for l in (60, 80, 100): print('q_l alpha1^(2l) / (sqrt3/pi), l =', l, ':', mp.nstr(q[l] * a1**(2 * l) / (mp.sqrt(3) / mp.pi), 40))
G = lambda x: sum(-mp.mpf(3) / 2 * (-1)**l * q[l] * x**l for l in range(len(q)))   # = N/V as a series in x
Vx = lambda x: sum(c * x**n for n, c in enumerate(V)); Vp = lambda x: sum(n * c * x**(n - 1) for n, c in enumerate(V) if n)
xx = x0 * (1 - mp.mpf(10)**-30); Nx0 = G(xx) * Vx(xx)
print('N(x0) =', mp.nstr(Nx0, 30), '  a V_a / N =', mp.nstr(-2 * a1**2 * Vp(x0) / Nx0, 30), '  4 pi/(3 sqrt3) =', mp.nstr(4 * mp.pi / (3 * mp.sqrt(3)), 30))
# h: is V(t^2) = h(t) h(-t)?  h in powers of t
hh = h; prod = [sum(hh[i] * hh[n - i] * (-1)**(n - i) for i in range(n + 1)) for n in range(len(hh))]
print('h(t)h(-t) vs V, first 2n coefficients agree:', sum(abs(prod[2 * n] - V[n]) < mp.mpf(10)**-300 for n in range(50)), 'of 50; odd coefficients zero:', sum(abs(prod[2 * n + 1]) < 1e-300 for n in range(50)), 'of 50')
print('alpha1 =', mp.nstr(a1, 110))
Gc = [-mp.mpf(3) / 2 * (-1)**l * q[l] for l in range(len(q))]
Nc = [sum(Gc[i] * V[n - i] for i in range(n + 1)) for n in range(len(V))]
print('N coefficients from V and q, log10:', [int(mp.log10(abs(c))) if c else None for c in Nc[::10]])
Nx0 = sum(c * x0**n for n, c in enumerate(Nc))
print('prediction 2: a V_a / N at alpha1 =', mp.nstr(-2 * a1**2 * Vp(x0) / Nx0, 50))
print('              4 pi / (3 sqrt3)    =', mp.nstr(4 * mp.pi / (3 * mp.sqrt(3)), 50))
for name, sg in (('h(t)h(t)', lambda i, n: 1), ('h(t)h(-t)', lambda i, n: (-1)**(n - i))):
    pr = [sum(h[i] * h[n - i] * sg(i, n) for i in range(n + 1)) for n in range(101)]
    print(name, 'even coefficients equal to V_n, n<50:', sum(abs(pr[2*n] - V[n]) < mp.mpf(10)**-300 for n in range(50)), '; to +-V_n:', sum(abs(abs(pr[2*n]) - abs(V[n])) < mp.mpf(10)**-300 for n in range(50)))
print('V', [mp.nstr(v, 8) for v in V[:6]], 'h', [mp.nstr(v, 8) for v in h[:8]])
# the magic value as a zero of a power series in a with rational coefficients: hhat_m = (-1)^floor(m/2) h_m, V(-a^2) = hhat(a) hhat(-a)
sp = [mp.mpf(F(x).numerator) / F(x).denominator for x in d['sp']]; sm = [mp.mpf(F(x).numerator) / F(x).denominator for x in d['sm']]
for name, c in (('h', h), ('s+', sp), ('s-', sm)):
    ch = [(-1)**(m // 2) * c[m] for m in range(len(c))]
    f = lambda a: sum(cm * a**m for m, cm in enumerate(ch))
    print(name, 'hat at +alpha1, -alpha1:', mp.nstr(f(a1), 5), mp.nstr(f(-a1), 5), ' log10|coef| every 20:', [int(mp.log10(abs(x))) if x else None for x in ch[::20]])
