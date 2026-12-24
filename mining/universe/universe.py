"""The expanding flat universe of matter and a constant Lambda, through the chain.  Units c = 1/H0 = 1, u = 1 + z = 1/a.

Action: Einstein-Hilbert with Lambda and matter, on the metric N^2 dt^2 - a^2 dx^2.
D = h(d) + Omega commutes with the translations of space, so its characters are exp(I k.x).  A light wave has the phase
k(x - eta), eta = integral dt/a, the conformal time.  Friedmann's equation gives eta = int du/Y, Y^2 = Om u^3 + OL.

PREDICTIONS, written before the run
 1 u -> omega u is a symmetry, so the curve has complex multiplication by Z[omega]: a_p = 0 at every good p = 2 mod 3,
   for every rational Om
 2 the big bang (u = oo) is the zero of the group, the infinite future (u = 0) is a point of order 3
 3 all the conformal time there will ever be: 4 L(36.a, 1) Om^(-1/3) OL^(-1/6)
 4 the point of order 6, Om u^3 = 8 OL, is the moment when exactly half of it has passed
 5 today is the rational point (1, 1), of infinite order unless Om = 8/9 (or another torsion value)
 6 w = -2/3 in place of -1 gives a_p = 0 at every good p = 3 mod 4, complex multiplication by Z[i]
 7 radiation, Y^2 = Or u^4 + Om u^3 + OL, keeps an elliptic curve and destroys the multiplication
"""
import sympy as sp
from fractions import Fraction
from mpmath import mp, mpf, quad, sqrt, inf, asinh, nstr
import cypari
pari = cypari.pari; pari.allocatemem(10**9); pari.set_real_precision(45); mp.dps = 32
gp = lambda s, *a: pari(s)(*a) if a else pari(s)
F = lambda g: mpf(str(g).replace(" E", "e"))

# the equation, from the action and separately from the metric (8 pi G = 1)
t, X, Y_, Z, L = sp.symbols('t x y z Lambda'); a, N, rho = (sp.Function(n) for n in ('a', 'N', 'rho'))
Lag = -3*a(t)*a(t).diff(t)**2/N(t) - N(t)*a(t)**3*(rho(a(t)) + L)
print("vary N: 3 (a'/a)^2 =", sp.simplify((3*(a(t).diff(t)/a(t))**2 - sp.diff(Lag, N(t)).subs(N(t), 1)/a(t)**3)))
q = [t, X, Y_, Z]; g = sp.diag(1, *[-a(t)**2]*3); gi = g.inv()
G = [[[sum(gi[i, l]*(g[l, j].diff(q[k]) + g[l, k].diff(q[j]) - g[j, k].diff(q[l])) for l in range(4))/2
       for k in range(4)] for j in range(4)] for i in range(4)]
Ric = lambda b, d: sum(G[i][b][d].diff(q[i]) - G[i][b][i].diff(q[d]) + sum(G[i][i][k]*G[k][b][d] - G[i][d][k]*G[k][b][i] for k in range(4)) for i in range(4))
R = sum(gi[i, i]*Ric(i, i) for i in range(4))
print("metric: G_tt =", sp.simplify(Ric(0, 0) - g[0, 0]*R/2))

mk = lambda c: gp("(c)->ellinit(ellminimalmodel(ellinit(c)))", gp(c))
oms = [Fraction(n, 40) for n in range(1, 40)]
ps = [int(p) for p in gp("primes([5,300])")]
def cm(curve, m, r):
    n = z = sn = sz = 0
    for o in oms:
        A, B = o, 1 - o; E = mk(curve(A, B)); D = int(gp("(E)->E.disc", E))
        for p in ps:
            if D % p == 0: continue
            v = int(gp("(E,p)->ellap(E,p)", E, p)) == 0
            if p % m == r: n += 1; z += v
            else: sn += 1; sz += v
    return f"{z} of {n} inert, {sz} of {sn} split"
print("1 w=-1:", cm(lambda A, B: f"[0,0,0,0,{A*A*B}]", 3, 2))
print("6 w=-2/3:", cm(lambda A, B: f"[0,0,0,{A*B},0]", 4, 3))
def rad_j(Or, Om):   # quartic Or u^4 + Om u^3 + c  ->  invariants I = 12ae - 3bd + c^2, J
    OL = 1 - Or - Om; I = 12*Or*OL; J = -27*Om**2*OL
    return Fraction(1728*4*I**3) / (4*I**3 - J**2)
jr = rad_j(Fraction(9, 100000), Fraction(3153, 10000)); print("7 j with radiation:", float(jr), "integer:", jr.denominator == 1)
order = lambda o: int(gp("(k,x)->ellorder(ellinit([0,0,0,0,k]),[x,x])", gp(str(o*o*(1-o))), gp(str(o))))
print("2 order of the future:", {int(gp("(k)->ellorder(ellinit([0,0,0,0,k^2]),[0,k])", gp(str(n)))) for n in range(2, 30)})
print("5 torsion today at Om =", [(str(o), order(o)) for o in sorted({Fraction(n, d) for d in range(2, 61) for n in range(1, d)}) if order(o)])
L36 = F(gp("()->localbitprec(180);lfun(ellinit([0,0,0,0,1]),1)")())
print("L(36.a,1) =", nstr(L36, 25), "label", gp("ellidentify(ellinit([0,0,0,0,1]))[1][1]") if False else "conductor", gp("ellglobalred(ellinit([0,0,0,0,1]))[1]"))
ok = okh = 0
for o in oms:
    Om = mpf(o.numerator)/o.denominator; OL = 1 - Om; s = (OL/Om)**(mpf(1)/6)   # u = 1/b^2 removes the end points
    f = lambda b: 2/sqrt(Om + OL*b**6)
    B = 1/s; back = lambda v: 2*v/sqrt(Om*v**6 + OL)              # v = 1/b beyond b = B
    tot = quad(f, [0, B/2, B]) + quad(back, [0, s/2, s]); half = quad(f, [0, B/2, B/sqrt(mpf(2))])
    ok += abs(tot - 4*L36*Om**(-mpf(1)/3)*OL**(-mpf(1)/6)) < mpf(10)**-22; okh += abs(2*half - tot) < mpf(10)**-22
print("3 total:", ok, "of", len(oms), " 4 half:", okh, "of", len(oms))

# measured universe: Planck 2018 (H0, Om, z*, inputs)
H0, Om, zs = mpf('67.36'), mpf('0.3153'), mpf('1089.92'); c = mpf('299792.458'); h = H0/100
dH = c/H0; Or = mpf('4.18e-5')/h**2; Gyr = mpf('977.7922')/H0; Ly = mpf('3.2615638')/1000
def D(z, Or): return dH*quad(lambda u: 1/sqrt(Or*u**4 + Om*u**3 + 1 - Om - Or), [1, 2, 10, 100, 1+z] if z > 100 else [1, 1+z])
print("age, no radiation:", nstr(Gyr*2/(3*sqrt(1-Om))*asinh(sqrt((1-Om)/Om)), 7), "Gyr; with:", nstr(Gyr*quad(lambda u: 1/(u*sqrt(Or*u**4+Om*u**3+1-Om-Or)), [1, 10, 1000, inf]), 7))
print("distance to z*: matter + Lambda", nstr(D(zs, 0), 7), "Mpc; with radiation", nstr(D(zs, Or), 7), "Mpc; Planck r*/theta* =", nstr(144.43/0.0104110, 7))
OL = 1 - Om; tot = dH*4*L36*Om**(-mpf(1)/3)*OL**(-mpf(1)/6); now = dH*quad(lambda u: 1/sqrt(Om*u**3 + OL), [1, 3, 30, inf])
print("total", nstr(tot, 7), "Mpc =", nstr(tot*Ly, 5), "Gly; so far", nstr(now, 7), nstr(now/tot, 6), "; left", nstr((tot-now)*Ly, 5), "Gly; half at z =", nstr(2*(OL/Om)**(mpf(1)/3) - 1, 6))
rd = mpf('147.09')
for z in ('0.51', '0.706', '0.934', '1.321', '1.484', '2.33'): print("D_M/r_d", z, nstr(D(mpf(z), Or)/rd, 6), end="; ")
print()
