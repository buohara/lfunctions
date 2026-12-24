"""Row 18 with the spinor equation in the form of Hestenes. Run time: 15 s. Writes dirac_hydrogen.json.

nabla psi S + (alpha/r) t psi = m psi t, with psi an even multivector of spacetime, t the named time direction, S the
unit bivector of the spin plane, S^2 = -1. Multiplied by t on the left, with psi = psi(x) exp(-S E t'):
    grad psi = ((E + alpha/r) psi - m psi^) S,       psi^ = t psi t,
psi in the algebra of three directions. grad = rhat (d/dr + (K+1)/r), K = x^grad - 1 (the turning part).
"""
import json, itertools
import numpy as np, sympy as sp, mpmath as mp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from cypari import pari
out = {}
def rec(k, v):
    v = json.loads(json.dumps(v, default=str)); out[k] = v; print(k, ':', v)

# --- algebra of three directions, 8 components, basis k-vector = bitmask
def sgn(a, b):
    s, a = 0, a >> 1
    while a: s += bin(a & b).count('1'); a >>= 1
    return -1 if s & 1 else 1
def gp(A, B): 
    C = [0]*8
    for a in range(8):
        for b in range(8):
            if A[a] != 0 and B[b] != 0: C[a ^ b] = C[a ^ b] + sgn(a, b)*A[a]*B[b]
    return C
X = sp.symbols('x1:4', real=True)
def vec(v): return [0, v[0], v[1], 0, v[2], 0, 0, 0]
def grad(P):
    C = [0]*8
    for i in range(3):
        for b in range(8): C[(1 << i) ^ b] += sgn(1 << i, b)*sp.diff(P[b], X[i])
    return [sp.expand(c) for c in C]
def turning(P):                       # x ^ grad on a multivector field
    C = [0]*8
    for i in range(3):
        for j in range(i):
            for b in range(8):
                s = sgn(1 << j, 1 << i); m = (1 << i) | (1 << j)
                C[m ^ b] += s*sgn(m, b)*0 + sgn(m, b)*(X[j]*sp.diff(P[b], X[i]) - X[i]*sp.diff(P[b], X[j]))
    return [sp.expand(c) for c in C]
K = lambda P: [sp.expand(a - b) for a, b in zip(turning(P), P)]
S = [0]*8; S[3] = 1                    # S = e1 e2
add = lambda A, B, c=1: [sp.expand(a + c*b) for a, b in zip(A, B)]
zero = lambda A: all(sp.simplify(a) == 0 for a in A)
rng = np.random.default_rng(1)
def rand_poly(d):
    mons = [sp.prod([x**e for x, e in zip(X, ex)]) for ex in itertools.product(range(d+1), repeat=3) if sum(ex) <= d]
    return [sum(int(rng.integers(-3, 4))*m for m in mons) for _ in range(8)]
x_ = vec(X); r2 = sum(x*x for x in X)
T = 6; Fs = [rand_poly(2) for _ in range(T)]
rec('x grad f = (r d/dr + K + 1) f', [sum(zero(add(gp(x_, grad(f)), add([sum(X[i]*sp.diff(c, X[i]) for i in range(3)) for c in f], add(K(f), f)), -1)) for f in Fs), T])
rec('K(x f) = -x K f', [sum(zero(add(K(gp(x_, f)), gp(x_, K(f)))) for f in Fs), T])
rec('K commutes with S on the right', [sum(zero(add(K(gp(f, S)), gp(K(f), S), -1)) for f in Fs), T])
rec('(x f S applied twice) = -r^2 f', [sum(zero(add(gp(gp(x_, gp(gp(x_, f), S)), S), [r2*c for c in f])) for f in Fs), T])
# values of K and numbers of states: even fields of degree l with grad f = 0
def count(l):
    mons = [sp.prod([x**e for x, e in zip(X, ex)]) for ex in itertools.product(range(l+1), repeat=3) if sum(ex) == l]
    c = sp.symbols(f'c0:{4*len(mons)}'); P = [0]*8
    for a, b in enumerate((0, 3, 5, 6)): P[b] = sum(c[a*len(mons)+i]*m for i, m in enumerate(mons))
    eq = [co for g in grad(P) if g != 0 for co in sp.Poly(g, *X).coeffs()]
    sol = sp.solve(eq, c, dict=True)[0] if eq else {}
    Q = [sp.expand(p.subs(sol)) if p != 0 else 0 for p in P]
    free = len(c) - (sp.Matrix([[sp.diff(e, ci) for ci in c] for e in eq]).rank() if eq else 0)
    return free, zero(add(K(Q), Q, l+1))
rec('l: real dimension of grad f = 0 (4(l+1) means 2|kappa| states), K = -(l+1)', [[l, *count(l)] for l in range(4)])

# --- one label k: psi = f + rhat f S g;  K, A = rhat . S, W = rhat (E . - m .^) S on the pair (f, rhat f S)
k, a, E, m, n = sp.symbols('kappa alpha E m n', real=True)
Kk = sp.Matrix([[k, 0], [0, -k]]); A = sp.Matrix([[0, -1], [1, 0]]); W = sp.Matrix([[0, -(E+m)], [E-m, 0]])
M = Kk - a*A
rec('M^2, W^2, MW+WM (M = K - alpha A)', [str((M*M).applyfunc(sp.expand)), str((W*W).applyfunc(sp.expand)), str((M*W+W*M).applyfunc(sp.expand))])
# r d psi/dr = (-1 - M + r W) psi, so gamma^2 = kappa^2 - alpha^2 and, at the top power, E alpha/lambda = n' + gamma
def Eform(np_, kap, al, ctx=mp): g = ctx.sqrt(kap*kap - al*al); return (np_+g)/ctx.sqrt((np_+g)**2 + al*al)
# n' = 0: common solution M v = -gamma v, W v = -lambda v for one sign of kappa
def common(kap, al):
    g = mp.sqrt(kap**2-al**2); En = g/abs(kap); lam = mp.sqrt(1-En**2)
    v = mp.matrix([al, -(kap+g)]) ; v = v if abs(v[0])+abs(v[1]) else None
    w = mp.matrix([-(En+1)*v[1] + lam*v[0], (En-1)*v[0] + lam*v[1]])
    return mp.norm(w) < 1e-12
rec("n' = 0 exists for kappa = -1,1,-2,2,-3,3 (alpha = 1/2)", [common(q, mp.mpf(1)/2) for q in (-1, 1, -2, 2, -3, 3)])
rec('states at n = 1..6', [sum(2*q*(1 if q == N else 2) for q in range(1, N+1)) for N in range(1, 7)])

# --- separate check: radial equations integrated, energy found by matching
def shoot(kap, al, En):
    g = np.sqrt(kap*kap-al*al); lam = np.sqrt(1-En**2); r0, r1, rm = 1e-12, 45/lam, 1.7*(kap*kap+1)/al
    f = lambda r, y: [(-1-kap)/r*y[0] - al/r*y[1] - (En+1)*y[1], al/r*y[0] + (-1+kap)/r*y[1] + (En-1)*y[0]]
    # start: M v = -gamma v at 0; W v = -lambda v far away
    v = [al, -(kap+g)] if abs(kap+g) > 1e-9 and kap > 0 else [g-kap, -al] 
    v = np.array(v)/np.linalg.norm(v)
    s1 = solve_ivp(f, (np.log(r0), np.log(rm)), v, method='DOP853', rtol=1e-12, atol=1e-30) if 0 else solve_ivp(lambda u, y: np.exp(u)*np.array(f(np.exp(u), y)), (np.log(r0), np.log(rm)), v, method='DOP853', rtol=1e-12, atol=1e-30)
    s2 = solve_ivp(f, (r1, rm), np.array([En+1, lam])*1e-20, method='DOP853', rtol=1e-12, atol=1e-40)
    p, q = s1.y[:, -1], s2.y[:, -1]; return (p[0]*q[1]-p[1]*q[0])/np.linalg.norm(p)/np.linalg.norm(q)
res = []
for al in (0.3, 0.6, 0.9):
    for np_, kap in [(0, -1), (1, -1), (1, 1), (2, -1), (2, 1), (0, -2), (1, -2), (1, 2)]:
        e0 = float(Eform(np_, abs(kap), mp.mpf(al))); d = (1-e0)*0.03
        try: e1 = brentq(lambda e: shoot(kap, al, e), e0-d, e0+d*0.9, xtol=1e-14)
        except ValueError: e1 = float('nan')
        res.append([al, np_, kap, e0, abs(e1-e0)])
rec('separate radial solution: cases with |dE| < 1e-8', [sum(q[-1] < 1e-8 for q in res), len(res), [q for q in res if not q[-1] < 1e-8]])

# --- the rotor: z = n' + gamma + I alpha, E = Re z/|z|, |z|^2 = kappa^2 + n'^2 + 2 n' gamma
rec('E = cos arg z', max(float(abs(Eform(q, kk, mp.mpf(al)) - mp.cos(mp.arg(q + kk*mp.expj(mp.asin(mp.mpf(al)/kk)))))) for al in (0.1, 0.5, 0.9) for q in range(4) for kk in (1, 2, 3)) < 1e-13)
# --- extension
xx = sp.Symbol('x')
def poly(np_, kap, al):                # polynomial of E over Q(alpha)
    # u = E^2 = 1 - alpha^2/N2, N2 = kappa^2+n'^2+2n'gamma
    s, nr = 2*(kap**2+np_**2), (np_**2-kap**2)**2+4*np_**2*al**2
    # v = N2: v^2 - s v + nr = 0, x^2 = 1 - al^2/v -> v = al^2/(1-x^2)
    return sp.expand(nr*(1-xx**2)**2 - s*al**2*(1-xx**2) + al**4)
grp = {}
for al in (sp.Rational(1, 137), sp.Rational(1, 3), sp.Rational(2, 7), sp.Rational(3, 5), sp.Rational(82, 137)):
    for np_ in range(1, 7):
        for kap in range(1, 7):
            P = pari(str(sp.numer(sp.together(poly(np_, kap, al)))).replace('**', '^'))
            key = ('n=2kappa' if np_ == kap else 'other')
            g = ('degree 4: ' + str(P.polgalois()[3] if len(P.polgalois()) > 3 else P.polgalois())) if P.polisirreducible() else 'smaller'
            grp.setdefault(f'{al} {key}', {}); grp[f'{al} {key}'][g] = grp[f'{al} {key}'].get(g, 0)+1
rec('group of E over Q', grp)
rec("over Q(alpha): factors for n'=1,kappa=1 | 1,2 | 2,1", [str(sp.factor(poly(q, kk, a))) for q, kk in ((1, 1), (1, 2), (2, 1))])
rec('discriminants in gamma^2 and norm of |z|^2', 'kappa^2-alpha^2 ; (n^2-kappa^2)^2+4 n^2 alpha^2')
# radius of convergence of E in alpha: ratio of far coefficients -> 1/kappa^2
rad = []
for np_, kap in ((0, 1), (1, 1), (1, 2), (3, 2), (2, 3), (5, 1)):
    ser = pari(f'my(g=sqrt({kap*kap}-w+O(w^402)));({np_}+g)/sqrt({kap*kap+np_*np_}+2*{np_}*g)')
    q, q2 = mp.mpf(1)*float(ser.polcoef(400)/ser.polcoef(399)), float(ser.polcoef(399)/ser.polcoef(398))
    rad.append([np_, kap, mp.nstr(1/mp.sqrt(400*q - 399*q2), 6)])
rec("series of E in alpha converges up to alpha =", rad)
# --- published numbers
mp.mp.dps = 30
ai = mp.mpf('137.035999177'); al = 1/ai; mc2 = mp.mpf('510998.95069'); red = 1/(1+1/mp.mpf('1836.152673426')); hc = mp.mpf('1.239841984332e-4')
rec('2p3/2 - 2p1/2, cm^-1, and MHz', [mp.nstr((Eform(0, 2, al)-Eform(1, 1, al))*mc2*red/hc, 10), mp.nstr((Eform(0, 2, al)-Eform(1, 1, al))*mc2*red/hc*mp.mpf('29979.2458'), 10)])
for Zc in (1, 54, 82, 92): rec(f'Z={Zc}: 1s, 2s, 2p3/2 binding, eV', [mp.nstr((Eform(q, kk, Zc*al)-1)*mc2, 12) for q, kk in ((0, 1), (1, 1), (0, 2))])
ry = lambda e, z: mp.nstr(e*2*mp.mpf('137.035999074')**2, 14)
b = 1/mp.mpf('137.035999074')
for Zc in (1, 2, 5, 54, 82, 92, 110):
    e = lambda q, kk: Eform(q, kk, Zc*b)
    rec(f'Z={Zc}, Rydbergs, alpha of 2010: 1s; 2s-1s; 2p3/2-2p1/2', [ry(e(0, 1)-1, Zc), ry(e(1, 1)-e(0, 1), Zc), ry(e(0, 2)-e(1, 1), Zc)])
rec('gamma = 1/2 at Z', mp.nstr(ai*mp.sqrt(3)/2, 6))

# --- spin in one factor of the rotors of four dimensions: Dop = 1 + 4 S.K1, exact on arrays
def spin(j2):
    d = j2+1; ms = [(j2-2*i)/2 for i in range(d)]; j = j2/2
    P = np.zeros((d, d)); 
    for i in range(1, d): P[i-1, i] = np.sqrt(j*(j+1)-ms[i]*(ms[i]+1))
    return [(P+P.T)/2, (P-P.T)/2j, np.diag(ms)]
rows = []
for N in range(1, 7):
    j = spin(N-1); s = spin(1); I1 = np.eye(N); I2 = np.eye(2)
    k3 = lambda p, q, r_: np.kron(np.kron(p, q), r_)
    K1 = [k3(q, I1, I2) for q in j]; K2 = [k3(I1, q, I2) for q in j]; S_ = [k3(I1, I1, q) for q in s]
    D = np.eye(2*N*N) + 4*sum(p@q for p, q in zip(S_, K1)); L = [p+q for p, q in zip(K1, K2)]; Av = [p-q for p, q in zip(K1, K2)]
    turn = np.eye(2*N*N) + 2*sum(p@q for p, q in zip(S_, L)); ax = 2*sum(p@q for p, q in zip(S_, Av))
    ev = np.round(np.linalg.eigvalsh(D), 9)
    rows.append([N, bool(np.allclose(D@D, N*N*np.eye(2*N*N))), int((ev > 0).sum()), int((ev < 0).sum()), bool(np.allclose(D, turn+ax)), bool(np.allclose(turn@ax+ax@turn, 0))])
rec('n: D^2 = n^2, states with D = n, with D = -n, D = turning + axis part, the two parts anticommute', rows)
json.dump(out, open('dirac_hydrogen.json', 'w'), indent=1)
