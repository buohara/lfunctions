"""Checks of the round on G for rows 1, 2, 3, 4, 10, 16, 17, 23 (mining/ROUND_G.md).

part 'groups'  the finite groups from their generators: order, the squared lengths kept, I^2, and H_2 (the closed words G allows)
part 'flux'    a reflection that sends y to 1/y sends the closed word z = x y x^-1 y^-1 to 1/z (clock and shift matrices)
part 'ring'    row 1: cycles of X -> X^p on the N-th roots against the factors of X^N - 1 mod p; frequencies in the real subfield; product N^2
part 'drums'   rows 2, 3: modes from the edge reflections against sum chi(d) - [N square]; the mirror labels; the levels; covering radius
part 'heat'    row 4: theta(pi) and 2 Gamma(s) zeta(2s)
part 'graphene' row 10: D = sigma(1 + x + y) squares to P; touching points mod p; the mean of log|E|
part 'flux_ring' row 16: the response at A = a as 4 pi^2/|1 - z|^2, its L-function, and Frobenius a -> p a
part 'molecule' row 17: odd m and the factor at 2; the shares of para-hydrogen; the weights 1 and 3 from the swap
part 'su3'     row 23: Weyl group, metric on the weights, Casimirs from Gell-Mann matrices, the centre, the count of labels
Run:  python3 checks.py        (about half a minute)
"""
import sys, itertools, math
sys.path.insert(0, '/home/ben/chipalgebra/experiments/mesh_lfunction')
import numpy as np, sympy as sp, mpmath as mp
from sympy import Matrix
from metric_of_g import kept, order
from words_w import h2

mp.mp.dps = 30
TAB = {-4: (4, {1: 1, 3: -1}), -3: (3, {1: 1, 2: -1}), -8: (8, {1: 1, 3: 1, 5: -1, 7: -1}), 5: (5, {1: 1, 4: 1, 2: -1, 3: -1})}
def chi(D, n):
    q, t = TAB[D]; return t.get(n % q, 0)
def Lser(D, s, odd=False):
    """sum of chi_D(m)/m^s over all m >= 1, or over odd m only, through Hurwitz zeta functions"""
    q = TAB[D][0]; Q = q if not odd or q % 2 == 0 else 2*q
    return sum(chi(D, a)*mp.zeta(s, mp.mpf(a)/Q) for a in range(1, Q) if not odd or a % 2) / mp.mpf(Q)**s

def elements(gens):
    G = [sp.eye(gens[0].shape[0])]; seen = {tuple(G[0])}
    for g in G:
        for h in gens:
            k = g*h
            if tuple(k) not in seen: seen.add(tuple(k)); G.append(k)
    return G

def mul_of(G):
    key = {tuple(g): i for i, g in enumerate(G)}
    return list(range(len(G))), (lambda a, b: key[tuple(G[a]*G[b])])

def I2(M):
    d = M.shape[0]; return (-1)**(d*(d-1)//2)*M.det()

def groups():
    R4 = Matrix([[0, -1], [1, 0]]); Sx = Matrix([[-1, 0], [0, 1]]); Sw = Matrix([[0, 1], [1, 0]])
    R3 = Matrix([[0, -1], [1, -1]]); R6 = Matrix([[1, -1], [1, 0]])          # on the basis 1, (1 + omega)... whole matrices
    Wt = Matrix([[-1, 0], [1, 1]]); Wu = Matrix([[1, 1], [0, -1]])          # two reflections of the weights of SU(3), basis of fundamental weights
    cases = {
        'ring N = 5, D_5: turn and reflection (on 5 masses)': None,
        'square drum, edge reflections only (Klein four)': [Sx, -Sx],
        'square drum, D_4 = quarter turn + edge reflection': [R4, Sx],
        'triangular drum, edge reflections (S_3 = D_3)': [Matrix([[-1, 1], [0, 1]]), Matrix([[1, 0], [1, -1]])],
        'honeycomb / triangle tiling, D_6 = sixth turn + reflection': [R6, Matrix([[0, 1], [1, 0]])],
        'SU(3) Weyl group on the weights': [Wt, Wu],
    }
    for name, g in cases.items():
        if g is None:
            P = Matrix(5, 5, lambda i, j: int(i == (j+1) % 5)); F = Matrix(5, 5, lambda i, j: int(i == (-j) % 5)); g = [P, F]
            G = elements(g); print(f'  {name:58s} order {len(G):3d}  H_2 orders {h2(*mul_of(G)) or "nothing"}')
            continue
        G = elements(g); ms = kept(g)
        line = f'  {name:58s} order {len(G):3d}  squared lengths kept {len(ms)}'
        if len(ms) == 1:
            M = ms[0]/ms[0][0, 0]; line += f'  metric {list(M)}  I^2 = {I2(M)/ (M[0,0]**2)}'
        print(line + f'  H_2 orders {h2(*mul_of(G)) or "nothing"}')
    print('  D_4 (order 8, even N = 4 ring) for comparison: H_2 of the ring with N = 4:', h2(*mul_of(elements([Matrix(4, 4, lambda i, j: int(i == (j+1) % 4)), Matrix(4, 4, lambda i, j: int(i == (-j) % 4))]))))

def flux():
    ok = 0
    for q in range(2, 9):
        w = np.exp(2j*np.pi/q); x = np.roll(np.eye(q), 1, 0); y = np.diag(w**np.arange(q)); z = x@y@np.linalg.inv(x)@np.linalg.inv(y)
        yi = np.linalg.inv(y); zr = x@yi@np.linalg.inv(x)@np.linalg.inv(yi)           # the reflection y -> 1/y applied to the word
        ok += np.allclose(z, w**-1*np.eye(q)) and np.allclose(zr, np.linalg.inv(z))
    print(f'  z -> 1/z under y -> 1/y: {ok} of 7 values q = 2..8; so a reflection allows only z = 1/z, z = +-1')

def ring():
    X = sp.Symbol('X'); ok = tot = 0
    for N in range(2, 31):
        for p in sp.primerange(2, 60):
            if N % p == 0: continue
            cyc = sorted(len(c) for c in orbits(N, p))
            fac = sorted(sp.degree(f, X) for f, e in sp.factor_list(X**N - 1, modulus=p)[1] for _ in range(e))
            ok += cyc == fac; tot += 1
    print(f'  cycles of X -> X^p = degrees of the factors of X^N - 1 mod p: {ok} of {tot}, N = 2..30, p < 60')
    ok = 0
    for N in range(3, 31):
        f = sp.minimal_polynomial(2 - 2*sp.cos(2*sp.pi/N), X); ok += sp.degree(f, X) == sp.totient(N)//2
    print(f'  squared frequency 2 - 2cos(2 pi/N) has degree phi(N)/2 (real subfield, fixed by the reflection X -> 1/X): {ok} of 28')
    ok = sum(abs(mp.fprod(2 - 2*mp.cos(2*mp.pi*k/N) for k in range(1, N)) - N**2) < mp.mpf(10)**-20 for N in range(2, 201))
    print(f'  product of the squared frequencies = N^2: {ok} of 199, N = 2..200')

def orbits(N, p):
    seen = set(); out = []
    for k in range(N):
        if k in seen: continue
        c = []; j = k
        while j not in seen: seen.add(j); c.append(j); j = j*p % N
        out.append(c)
    return out

def drums(L=20000):
    for name, Q, D, units in (('square', lambda m, n: m*m + n*n, -4, 4), ('triangle', lambda m, n: m*m + m*n + n*n, -3, 6)):
        R = 2*int(math.isqrt(L)) + 2; modes = np.zeros(L + 1, int); labels = np.zeros(L + 1, int)
        for m in range(-R, R + 1):
            for n in range(-R, R + 1):
                v = Q(m, n)
                if 0 < v <= L:
                    labels[v] += 1
                    if m > 0 and n > 0: modes[v] += 1                     # off every edge mirror, one per orbit of the edge reflections
        sq = np.zeros(L + 1, int); sq[[k*k for k in range(1, math.isqrt(L) + 1)]] = 1
        ok_lab = sum(labels[N] == units*sum(chi(D, d) for d in sp.divisors(N)) for N in range(1, L + 1))
        ok = sum(modes[N] == sum(chi(D, d) for d in sp.divisors(N)) - sq[N] for N in range(1, L + 1))
        mir = sum(labels[N] - units*modes[N] == units*sq[N] for N in range(1, L + 1))
        lev = [N for N in range(1, L + 1) if modes[N]][:16]
        print(f'  {name}: labels = {units} sum chi_{D}(d): {ok_lab} of {L};  modes = sum chi(d) - [N square]: {ok} of {L};  labels off the modes = {units} x [square] (mirror labels): {mir} of {L}')
        print(f'    first 16 levels (number of modes): {[(N, int(modes[N])) for N in lev]}')
    # the square's diagonal mirror is not an edge: k = m(1 + i) lies on it and its mode sin(mx) sin(my) is kept
    print('  square, norm 50: modes', [(m, n) for m in range(1, 8) for n in range(1, 8) if m*m + n*n == 50], '(5,5) sits on the diagonal mirror and is kept')
    print('  covering radius^2: Z[i] 1/2, Z[omega] 1/3 (both < 1, so division with remainder and unique factorisation hold)')
    x1, x2 = sp.symbols('x1 x2')
    f = lambda m, n: sp.sin(m*x1)*sp.sin(n*x2)
    print('  a label on an edge mirror (n = 0) gives the zero wave:', sp.simplify(f(3, 0)) == 0)

def heat():
    th = mp.jtheta(3, 0, mp.e**(-mp.pi)); print(f'  theta(pi) = {mp.nstr(th, 20)}, pi^(1/4)/Gamma(3/4) = {mp.nstr(mp.pi**0.25/mp.gamma(0.75), 20)}')
    th = lambda t: mp.jtheta(3, 0, mp.e**(-t)); ts = [mp.mpf(k)/4 for k in range(1, 41)]
    ok = sum(abs(th(t) - mp.sqrt(mp.pi/t)*th(mp.pi**2/t)) < mp.mpf(10)**-25 for t in ts)
    print(f'  mirror theta(t) = sqrt(pi/t) theta(pi^2/t) (Poisson, outside input): {ok} of {len(ts)} times t = 1/4..10, 25 digits')
    print(f'  labels k != 0 by norm k^2: sum 1/(k^2)^s at s = 2: {mp.nstr(2*mp.nsum(lambda k: 1/k**4, [1, mp.inf]), 18)} = 2 zeta(4) = {mp.nstr(2*mp.zeta(4), 18)}')

def graphene():
    X, Y = sp.symbols('X Y'); D = Matrix([[0, 1 + 1/X + 1/Y], [1 + X + Y, 0]])
    print('  D = sigma(1 + x + y), sigma x sigma = 1/x: D^2 = P on both atoms:', sp.simplify(D*D - sp.expand((1 + X + Y)*(1 + 1/X + 1/Y))*sp.eye(2)) == sp.zeros(2, 2))
    ok = tot = 0
    for p in sp.primerange(3, 200):
        n = sum(1 for a in range(1, p) for b in range(1, p) if (1 + a + b) % p == 0 and (a*b + a + b) % p == 0)
        ok += n == 1 + chi(-3, p); tot += 1
    print(f'  touching points mod p (1 + X + Y = 0 = 1 + 1/X + 1/Y) = 1 + chi_-3(p): {ok} of {tot}, 3 <= p < 200')
    m = mp.quad(lambda t: mp.log(max(1, abs(1 + mp.e**(1j*t)))), [0, 2*mp.pi/3, 4*mp.pi/3, 2*mp.pi])/(2*mp.pi)
    L2 = Lser(-3, 2)
    print(f'  mean of log|E| = {mp.nstr(m, 20)},  3 sqrt3 L(2, chi_-3)/(4 pi) = {mp.nstr(3*mp.sqrt(3)*L2/(4*mp.pi), 20)}')

def flux_ring():
    def resp(a, s=1): return mp.nsum(lambda k: 1/abs(k + a)**(2*s), [-mp.inf, mp.inf])
    def L5(s): return Lser(5, s)
    z = mp.e**(2j*mp.pi/5)
    print(f'  a = 1/5: sum 1/(k+a)^2 = {mp.nstr(resp(mp.mpf(1)/5), 20)};  4 pi^2/|1 - z|^2 = {mp.nstr(4*mp.pi**2/abs(1 - z)**2, 20)};  12 zeta(2) + 25/2 L(2, chi_5) = {mp.nstr(12*mp.zeta(2) + 12.5*L5(2), 20)}')
    for s in (2, 3):
        lhs = resp(mp.mpf(1)/5, s); rhs = 5**(2*s)/2*((1 - mp.mpf(5)**(-2*s))*mp.zeta(2*s) + L5(2*s))
        print(f'  s = {s}: sum 1/(k+1/5)^(2s) = {mp.nstr(lhs, 18)};  5^(2s)/2 [(1 - 5^-2s) zeta(2s) + L(2s, chi_5)] = {mp.nstr(rhs, 18)}')
    ok = tot = 0
    for p in sp.primerange(2, 100):
        if p == 5: continue
        a = mp.mpf(p % 5)/5; ok += abs(resp(a) - mp.pi**2*(2 + 2*chi(5, p)/mp.sqrt(5))) < mp.mpf(10)**-20; tot += 1
    print(f'  Frobenius z -> z^p: response at A = p/5 is pi^2 (2 + 2 chi_5(p)/sqrt5): {ok} of {tot} primes below 100')
    print(f'  a -> a + 1 leaves z, and the response: {mp.nstr(resp(mp.mpf(6)/5) - resp(mp.mpf(1)/5), 5)}')

def molecule():
    for D, name in ((-4, 'half'), (-3, 'third'), (-8, 'quarter')):
        lhs = Lser(D, 2, odd=True); L = Lser(D, 2)
        print(f'  {name} turn: sum over odd m of chi(m)/m^2 = {mp.nstr(lhs, 20)};  L(2, chi) = {mp.nstr(L, 20)};  (1 - chi(2)/4) L(2, chi) = {mp.nstr((1 - chi(D, 2)/mp.mpf(4))*L, 20)}')
    B = 85.3
    for T in (20, 77, 300):
        ev = sum((2*j + 1)*math.exp(-B*j*(j + 1)/T) for j in range(0, 80, 2)); od = sum((2*j + 1)*math.exp(-B*j*(j + 1)/T) for j in range(1, 80, 2))
        print(f'  T = {T} K: share of para = {100*ev/(ev + 3*od):.2f} %')
    S = np.zeros((4, 4))
    for a, b in itertools.product(range(2), range(2)): S[2*b + a, 2*a + b] = 1
    tr = np.trace(S); print(f'  swap of two spins on 2 x 2 = 4 states: trace {tr:.0f}, symmetric (4 + tr)/2 = {(4 + tr)/2:.0f}, antisymmetric (4 - tr)/2 = {(4 - tr)/2:.0f}')

def su3():
    l = [np.zeros((3, 3), complex) for _ in range(8)]
    l[0][0, 1] = l[0][1, 0] = 1; l[1][0, 1] = -1j; l[1][1, 0] = 1j; l[2][0, 0] = 1; l[2][1, 1] = -1
    l[3][0, 2] = l[3][2, 0] = 1; l[4][0, 2] = -1j; l[4][2, 0] = 1j; l[5][1, 2] = l[5][2, 1] = 1; l[6][1, 2] = -1j; l[6][2, 1] = 1j
    l[7] = np.diag([1, 1, -2])/np.sqrt(3); T = [m/2 for m in l]
    C3 = sum(t@t for t in T); f = np.array([[[(-2j*np.trace((T[a]@T[b] - T[b]@T[a])@T[c])).real for c in range(8)] for b in range(8)] for a in range(8)])
    Cad = -np.einsum('acd,bdc->ab', f, f)
    print(f'  Casimir of the 3: {np.round(C3[0,0].real, 12)} x 1 ({np.allclose(C3, C3[0,0]*np.eye(3))});  of the 8: {np.round(Cad[0,0], 12)} x 1 ({np.allclose(Cad, Cad[0,0]*np.eye(8))})')
    N = lambda a, b: a*a + a*b + b*b
    print(f'  (N(a,b) - 3)/3 at the 3 = (2,1): {(N(2,1)-3)/3}, at the 8 = (2,2): {(N(2,2)-3)/3};  dimension ab(a+b)/2: {2*1*3//2}, {2*2*4//2}')
    w = np.exp(2j*np.pi/3); print('  centre: omega x 1 is in SU(3) (det 1):', np.isclose(np.linalg.det(w*np.eye(3)), 1), '; acts on the 3 by omega, on 3-bar by omega^2, on the 8 by omega omega^2 = 1; triality = (a - b) mod 3:', [(2 - 1) % 3, (1 - 2) % 3, 0])
    print('  on the torus, trace of the adjoint = |chi_3|^2 - 1, so 3 x 3-bar = 8 + 1:', sum(check_adjoint(T, k) for k in range(20)), 'of 20 torus points')
    print('  adjoint metric: d = 8, positive, I^2 = (-1)^28 det = +1 -> Q; the Weyl group metric on the weights is read in part groups')

def check_adjoint(T, k):
    rng = np.random.default_rng(k); th = rng.normal(size=2); t = np.diag(np.exp(1j*np.array([th[0], th[1], -th[0] - th[1]])))
    Ad = np.array([[2*np.trace(T[a]@t@T[b]@np.linalg.inv(t)) for b in range(8)] for a in range(8)])
    return bool(np.isclose(np.trace(Ad), abs(np.trace(t))**2 - 1))

PARTS = dict(groups=groups, flux=flux, ring=ring, drums=drums, heat=heat, graphene=graphene, flux_ring=flux_ring, molecule=molecule, su3=su3)
if __name__ == '__main__':
    for k in (sys.argv[1:] or PARTS):
        print(f'== {k}'); PARTS[k]()
