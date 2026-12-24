"""Rows 18 and 19 at classes of finite order. Run time: about 10 s. Writes classes.json.

A rotor turning by a acts on the waves of label m (m states) with character chi_m(a) = sin(m a/2)/sin(a/2).
Hydrogen, level n: chi_n(a) chi_n(b), a and b the turns of the two factors; a turn of space has a = b.
Oscillator, level N, turn a of space: the character of (N+1, 1) of SU(3) at the turn, h_N(1, e^{Ia}, e^{-Ia}).
"""
import json, itertools
from fractions import Fraction as Fr
import sympy as sp, mpmath as mp
from cypari import pari
mp.mp.dps = 40
out = {}
def rec(k, v):
    v = json.loads(json.dumps(v, default=str)); out[k] = v; print(k, ':', v)
pi = mp.pi
chi = lambda m, a: mp.sin(m*a/2)/mp.sin(a/2) if abs(mp.sin(a/2)) > 1e-30 else (m if abs(mp.cos(a/2)-1) < 1e-30 else m*(-1)**(m-1))
kr = lambda d, n: int(pari.kronecker(d, n))
eq = lambda x, y: abs(x-y) < 1e-25
def L(d, s):
    q = abs(d)
    if s == 1: return -sum(kr(d, a)*mp.digamma(mp.mpf(a)/q) for a in range(1, q+1))/q
    return sum(kr(d, a)*mp.zeta(s, mp.mpf(a)/q) for a in range(1, q+1))/mp.mpf(q)**s
def per(f, q, s): return sum(f(a)*mp.zeta(s, mp.mpf(a)/q) for a in range(1, q+1))/mp.mpf(q)**s
R = range(1, 201)
# ---- hydrogen
tw = lambda a, b, n: chi(n, a)*chi(n, b)
half, third, third2, quarter, fifth = pi, 2*pi/3, 4*pi/3, pi/2, 2*pi/5
rec('space turn a: sum over l < n of the characters of 2l+1 states = chi_n(a)^2', [sum(eq(sum(chi(2*l+1, a) for l in range(n)), chi(n, a)**2) for a in (half, third, quarter, fifth) for n in range(1, 31)), 120])
rec('space turn, values of chi_n^2 at n = 1..8', {k: [mp.nstr(chi(n, a)**2, 6) for n in range(1, 9)] for k, a in (('half', half), ('third', third), ('quarter', quarter), ('fifth', fifth))})
phi = (1+mp.sqrt(5))/2
rec('fifth of a turn: chi_n^2 = (1+phi^2)/2 [5 does not divide n] + (1-phi^2)/2 chi_5(n)', [sum(eq(chi(n, fifth)**2, ((1+phi**2)*(n % 5 != 0) + (1-phi**2)*kr(5, n))/2) for n in R), 200])
rec('turns (a, b) in the two factors', {
 '(half, 0): n chi_-4(n)': sum(eq(tw(half, 0, n), n*kr(-4, n)) for n in R),
 '(2 thirds, 0): n chi_-3(n)': sum(eq(tw(third2, 0, n), n*kr(-3, n)) for n in R),
 '(half, 2 thirds): chi_12(n)': sum(eq(tw(half, third2, n), kr(12, n)) for n in R),
 '(half, quarter): chi_8(n)': sum(eq(tw(half, quarter, n), kr(8, n)) for n in R),
 '(third2, quarter + 3 quarters)/2: chi_24(n)': sum(eq(tw(third2, quarter, n) + tw(third2, 3*quarter, n), 2*kr(24, n)) for n in R)})
# trace of H over the bound states with a half turn in one factor: -1/2 sum chi_-4(n)/n
rec('trace of H with a half turn in one factor', [mp.nstr(-mp.nsum(lambda k: 1/((4*k+1)*(4*k+3)), [0, mp.inf]), 25), 'and -pi/8 =', mp.nstr(-pi/8, 25)])
rec('trace of H with (half, 2 thirds): -L(2,chi_12)/2 and -pi^2/(12 sqrt3)', [mp.nstr(-L(12, 2)/2, 25), mp.nstr(-pi**2/(12*mp.sqrt(3)), 25)])

# ---- finite groups of rotors: classes (turn, number)
G = {'2T': [(0, 1), (2*pi, 1), (pi, 6), (2*pi/3, 8), (4*pi/3, 8)],
     '2O': [(0, 1), (2*pi, 1), (pi, 18), (2*pi/3, 8), (4*pi/3, 8), (pi/2, 6), (3*pi/2, 6)],
     '2I': [(0, 1), (2*pi, 1), (pi, 30), (2*pi/3, 20), (4*pi/3, 20)] + [(2*pi*k/5, 12) for k in (1, 2, 3, 4)]}
for q in (2, 3, 4, 5, 6, 8): G[f'Z{q}'] = [(4*pi*k/q, 1) for k in range(q)]
# ---- the groups as explicit rotors a+bI, independent of the class list
def closure(gens):
    mul = lambda p, q: (p[0]*q[0]-p[1]*q[1]-p[2]*q[2]-p[3]*q[3], p[0]*q[1]+p[1]*q[0]+p[2]*q[3]-p[3]*q[2], p[0]*q[2]-p[1]*q[3]+p[2]*q[0]+p[3]*q[1], p[0]*q[3]+p[1]*q[2]-p[2]*q[1]+p[3]*q[0])
    key = lambda p: tuple(round(float(x)*1e6)+0 for x in p); S = {key(g): g for g in gens}; new = list(gens)
    while new:
        nx = []
        for p in new:
            for g in gens:
                r = mul(p, g)
                if key(r) not in S: S[key(r)] = r; nx.append(r)
        new = nx
    return list(S.values())
h = .5; f = (1+5**.5)/2
gens = {'2T': [(h, h, h, h), (0, 1, 0, 0)], '2O': [(h, h, h, h), (2**-.5, 2**-.5, 0, 0)], '2I': [(h, h, h, h), (f/2, 1/f/2, h, 0)]}
from collections import Counter
ok = {}
for g, ge in gens.items():
    E = closure(ge); c1 = Counter(round(e[0], 6)+0. for e in E); c2 = Counter()
    for a, k in G[g]: c2[round(float(mp.cos(a/2)), 6)+0.] += k
    ok[g] = [len(E), dict(c1) == dict(c2)]
rec('groups generated from rotors: size, classes as listed', ok)
# vacuum energy of the scalar field on the 3-sphere over the group: 1/2 sum E, E = n, (n chi_n) states at each turn
def vac(g):
    tot = mp.mpf(0); N = sum(k for _, k in G[g])
    for a, k in G[g]: tot += k*per(lambda n: chi(n, a), 120, -2) if a not in (0, 2*pi) else k*(mp.zeta(-3) if a == 0 else -7*mp.zeta(-3)*1 - 8*mp.zeta(-3))
    return tot/2/N
def rat(x):
    fr = Fr(str(mp.nstr(x, 30))).limit_denominator(10**6); return str(fr) if abs(mp.mpf(fr.numerator)/fr.denominator-x) < 1e-25 else mp.nstr(x, 20)
# sum n^3 (-1)^(n-1) = (1 - 2^4) zeta(-3)
rec('vacuum energies', {g: rat(vac(g)) for g in G})
rec('L-values at -2: chi_-4, chi_-3, chi_-8', [rat(L(d, -2)) for d in (-4, -3, -8)])
c5 = lambda n: {0: 0, 1: 1, 2: mp.mpc(0, 1), 4: -1, 3: mp.mpc(0, -1)}[n % 5]
rec('fifth turns, one value each (in Q(sqrt5)) and their sum over 4 classes', [[mp.nstr(per(lambda n: chi(n, 2*pi*k/5), 120, -2), 15) for k in (1, 2, 3, 4)], rat(sum(per(lambda n: chi(n, 2*pi*k/5), 120, -2) for k in (1, 2, 3, 4)))])
rec('turn 4pi/5: chi_n(4pi/5) + chi_n(8pi/5) from the two characters of order 4 modulo 5, n = 1..200',
    [next((str((x, y)) for x in (0, .5, 1, 1.5, 2, -.5, -1) for y in (0, .5, 1, -.5, -1, 1.5, -1.5) if all(eq(chi(n, 4*pi/5)+chi(n, 8*pi/5), 2*mp.re(mp.mpc(x, y)*c5(n))) for n in R)), 'none')])
rec('Frobenius: chi_n at turn a, n -> p n, is the turn p a times chi_p(a): cases', [sum(eq(chi(p*n, a), chi(n, p*a)*chi(p, a)) for p in (2, 3, 7, 11, 13) for n in range(1, 21) for a in (4*pi/5, 8*pi/5)), 200])

# ---- numbers of invariant states at level j
def inv(g, m): N = sum(k for _, k in G[g]); return sum(k*chi(m, a) for a, k in G[g])/N
def molien(num, den, top):
    c = [0]*(top+1)
    for e in num: c[e] += 1
    for d in den:
        for i in range(d, top+1): c[i] += c[i-d]
    return c
rec('cube: (m + 9 chi_-4 + 8 chi_-3 + 6 chi_-8)/24 = invariants, j = 0..99', [sum(eq(inv('2O', m), mp.mpf(m+9*kr(-4, m)+8*kr(-3, m)+6*kr(-8, m))/24) for m in range(1, 200, 2)), 100])
mo, mi, mt = molien([0, 9], [4, 6], 99), molien([0, 15], [6, 10], 99), molien([0, 6], [4, 3], 99)
rec('against (1+x^9)/((1-x^4)(1-x^6)), (1+x^15)/((1-x^6)(1-x^10)), tetrahedron (1+x^6)/((1-x^3)(1-x^4))', [sum(eq(inv(g, 2*j+1), c[j]) for j in range(100)) for g, c in (('2O', mo), ('2I', mi), ('2T', mt))])
# independent: rank of the averaging projection on harmonic polynomials, cube, j <= 6
def direct(j):
    X = sp.symbols('x y z'); mons = [X[0]**a*X[1]**b*X[2]**(j-a-b) for a in range(j+1) for b in range(j+1-a)]
    c = sp.symbols(f'c0:{len(mons)}'); P = sum(p*q for p, q in zip(c, mons)); eqs = []
    for T in ((X[1], X[2], X[0]), (-X[1], X[0], X[2])): eqs += sp.Poly(sp.expand(P.subs(dict(zip(X, T)), simultaneous=True)-P), *X).coeffs() if sp.expand(P.subs(dict(zip(X, T)), simultaneous=True)-P) != 0 else []
    lap = sp.expand(sum(sp.diff(P, x, 2) for x in X)); eqs += sp.Poly(lap, *X).coeffs() if lap != 0 else []
    return len(mons) - (sp.Matrix([[sp.diff(e, k) for k in c] for e in eqs]).rank() if eqs else 0)
rec('cube, explicit polynomials left alone, j = 0..10', [[direct(j) for j in range(11)], mo[:11]])
rec('hydrogen levels n = 1..10, states left alone by the rotations of a cube', [[int(mp.nint(sum(k*chi(n, a)**2 for a, k in G['2O'])/48)) for n in range(1, 11)], [sum(mo[:n]) for n in range(1, 11)]])

# ---- oscillator
def hN(N, a): return sum(mp.cos(a*(b-c)) for b in range(N+1) for c in range(N+1-b))
def hN2(N, a): return sum(chi(2*l+1, a) for l in range(N, -1, -2))
T = range(0, 60)
forms = {'half': (pi, lambda M: mp.mpf(1-kr(-4, M)*M)/4), 'quarter': (pi/2, lambda M: mp.mpf(1-kr(8, M))/2), 'sixth': (pi/3, lambda M: mp.mpf(1-kr(12, M))),
         'third': (2*pi/3, lambda M: mp.mpf(M % 3 == 0))}
rec('oscillator: character at M = 2N+3 = 2E', {k: [sum(eq(hN(N, a), F(2*N+3)) and eq(hN(N, a), hN2(N, a)) for N in T), 60] for k, (a, F) in forms.items()})
c = [hN(N, fifth) for N in range(5)]; rec('oscillator, fifth of a turn, N = 0..9', [mp.nstr(hN(N, fifth), 8) for N in range(10)])
F5 = lambda M, u, v, w: u + v*kr(5, M) + w*(M % 5 == 0)
sol = mp.lu_solve(mp.matrix([[1, kr(5, 2*N+3), (2*N+3) % 5 == 0] for N in (0, 1, 3)]), mp.matrix([hN(N, fifth) for N in (0, 1, 3)]))
rec('oscillator, fifth: u + v chi_5(M) + w [5 | M]', [[mp.nstr(s, 12) for s in sol], sum(eq(hN(N, fifth), F5(2*N+3, *sol)) for N in T), 60, '1/sqrt5 =', mp.nstr(1/mp.sqrt(5), 12)])
odd0 = lambda s: (1-mp.mpf(2)**-s)*mp.zeta(s)
D = {'half': lambda s: 2**s*(odd0(s)-L(-4, s-1))/4, 'quarter': lambda s: 2**s*(odd0(s)-L(8, s))/2, 'sixth': lambda s: 2**s*(odd0(s)-L(12, s))}
for k, a in (('half', pi), ('quarter', pi/2), ('sixth', pi/3)):
    Zt = lambda t: 1/(2*mp.sinh(t/2)*(2*mp.cosh(t)-2*mp.cos(a)))
    rec(f'oscillator {k}: integral of t^(s-1) Z(turn, t) over Gamma(s) L-form, minus 1, s = 2, 3, 4', [mp.nstr(mp.quad(lambda t: t**(s-1)*Zt(t), [0, .5, 1, 2, 4, 8, 16, 32, 64, 128])/mp.gamma(s)/D[k](s)-1, 3) for s in (2, 3, 4)])
rec('oscillator under the cube group: numbers of invariant states N = 0..12 and (1+x^9)/((1-x^2)(1-x^4)(1-x^6))', [[int(mp.nint(sum(k*hN(N, a) for a, k in G['2O'])/48)) for N in range(13)], molien([0, 9], [2, 4, 6], 12)])
json.dump(out, open('classes.json', 'w'), indent=1)
