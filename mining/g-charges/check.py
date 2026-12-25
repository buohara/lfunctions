"""Checks for rows 6 (checkerboard, rock salt), 8 (flow past spheres), 24 (rock salt in four dimensions), 25 (caesium chloride).

part 'groups'  the point groups from generators: orders, the squared lengths they keep, the sign eps as a character of G
part 'h2'      the closed words of the small point groups (Schur multiplier), with h2 of experiments/mesh_lfunction/words_w.py
part 'two'     the sign is (-1)^(norm): the factor at 2 in d = 2 and d = 4, coefficient by coefficient
part 'tri'     d = 4: the map H keeps D4 and carries e1 + D4 to h + D4
part 'shell'   d = 3: (Ik)^2 = -m, the rule along squares, and the full name of the shell L-function, coefficient by coefficient
part 'flow'    row 8: the average of 1 - k^k^ over O_h
part 'values'  the five constants from theta functions (sums over the steps, continued by Poisson summation)
Run:  python3 check.py [part ...]
"""
import itertools, sys, json
import numpy as np, sympy as sp
from sympy import Matrix

sys.path.insert(0, '/home/ben/chipalgebra/experiments/mesh_lfunction')
from metric_of_g import order, kept

out = {}

def closure(gens):
    n = gens[0].shape[0]; G = [sp.eye(n)]; seen = {tuple(G[0])}
    for g in G:
        for h in gens:
            k = g * h
            if tuple(k) not in seen: seen.add(tuple(k)); G.append(k)
    return G

def signed_perms(d):
    gens = []
    for i in range(d - 1):
        P = sp.eye(d); P[i, i] = P[i + 1, i + 1] = 0; P[i, i + 1] = P[i + 1, i] = 1; gens.append(P)
    R = sp.eye(d); R[0, 0] = -1; gens.append(R); return gens

def groups():
    q2 = Matrix([[0, -1], [1, 0]]); r2 = Matrix([[1, 0], [0, -1]])
    q3 = Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]]); c3 = Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    # Q8 by left multiplication on a + b i + c j + d k: i -> (-b, a, -d, c), j -> (-c, d, a, -b)
    Li = Matrix([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]])
    Lj = Matrix([[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]])
    cases = {'D4 (square, with reflections)': [q2, r2], 'O (turns of the cube)': [q3, c3], 'O_h (with -1)': [q3, c3, -sp.eye(3)],
             'W(B4) (signed permutations of 4)': signed_perms(4), 'Q8 (left multiplication)': [Li, Lj]}
    res = {}
    for name, g in cases.items():
        G = closure(g); K = kept(g); d = g[0].shape[0]
        # eps(step n) = (-1)^(sum n) is a character of Z^d x| G exactly when every g keeps the parity of sum n on each e_i
        eps_ok = all(sum(M[:, i]) % 2 == 1 for M in G for i in range(d))
        res[name] = {'order': len(G), 'kept': [str(k) for k in K], 'eps (-1)^(sum n) kept': eps_ok}
        print(f'  {name:34s} order {len(G):4d}  kept {K}  eps a character: {eps_ok}')
    # Q8 inside W(B4): every element is a signed permutation
    Q = closure([Li, Lj]); inside = all(all(sum(abs(x) for x in M[i, :]) == 1 for i in range(4)) for M in Q)
    print(f'  Q8 lies in W(B4): {inside}; index {384 // len(Q)}')
    # i j i^-1 j^-1 in Q8
    print(f'  closed word of Q8: Li Lj Li^-1 Lj^-1 = {"-1" if Li*Lj*Li.inv()*Lj.inv() == -sp.eye(4) else "?"}')
    # caesium chloride: the step h = (1,1,1)/2 with eps(h) = -1, eps(Z^3) = 1; O_h keeps the coset h + Z^3
    h = Matrix([sp.Rational(1, 2)] * 3); Oh = closure(cases['O_h (with -1)'])
    cs = all(all((x - sp.Rational(1, 2)).is_integer for x in M * h) for M in Oh)
    print(f'  O_h keeps the coset h + Z^3 of caesium chloride: {cs}')
    res['Q8 in W(B4)'] = inside; res['O_h keeps h + Z^3'] = cs
    out['groups'] = res

def h2part():
    sys.path.insert(0, '/home/ben/chipalgebra/experiments/mesh_lfunction')
    from words_w import h2
    from cypari import pari; pari.allocatemem(200 * 10**6)
    res = {}
    def mat(gens):
        G = closure(gens); key = lambda M: tuple(M); ix = {key(M): M for M in G}
        return [key(M) for M in G], (lambda a, b: key(ix[a] * ix[b]))
    q2 = Matrix([[0, -1], [1, 0]]); r2 = Matrix([[1, 0], [0, -1]])
    Li = Matrix([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]); Lj = Matrix([[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]])
    q3 = Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]]); c3 = Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    for name, g in (('D4', [q2, r2]), ('Q8', [Li, Lj])):
        r = h2(*mat(g)); res[name] = r or 'nothing'; print(f'  H2({name}) orders of what survives: {r or "nothing"}')
    out['h2'] = res

def two():
    N = 3000
    def r(d):
        R = int(N ** 0.5) + 1; c = np.zeros(N + 1, int); s = np.zeros(N + 1, int)
        for v in itertools.product(range(-R, R + 1), repeat=2) if d == 2 else []:
            n = v[0] ** 2 + v[1] ** 2
            if 0 < n <= N: c[n] += 1; s[n] += (-1) ** (v[0] + v[1])
        return c, s
    c2, s2 = r(2)
    ok_par = all(s2[n] == (-1) ** n * c2[n] for n in range(1, N + 1))
    chi4 = lambda n: 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)
    # predicted: -4 (1 - 2^(1-s)) zeta(s) L(s, chi_-4): coefficients by Dirichlet convolution
    a = np.zeros(N + 1); f = np.zeros(N + 1); f[1] = 1; f[2] = -2
    zl = np.array([0] + [sum(chi4(d) for d in sp.divisors(n)) for n in range(1, N + 1)], float)
    for n in range(1, N + 1):
        a[n] = -4 * (zl[n] - (2 * zl[n // 2] if n % 2 == 0 else 0))
    ok2 = int(sum(a[n] == s2[n] for n in range(1, N + 1)))
    print(f'  d = 2: signed count = (-1)^n count, {ok_par}; coefficients of -4(1 - 2^(1-s)) zeta L(chi_-4): {ok2} of {N}')
    # d = 4 from the generating function theta_4(q)^4 against -8 (1 - 2^(1-s))(1 - 2^(2-s)) zeta(s) zeta(s-1)
    M = 2000; th = np.zeros(M + 1, dtype=object); R = int(M ** 0.5) + 1
    for n in range(-R, R + 1):
        if n * n <= M: th[n * n] += (-1) ** n
    t4 = th.copy()
    for _ in range(3): t4 = np.array([sum(t4[i] * th[n - i] for i in range(n + 1)) for n in range(M + 1)], dtype=object)
    sig = lambda n: sum(sp.divisors(n))
    zz = [0] + [sig(n) for n in range(1, M + 1)]
    def pred(n):
        v = zz[n]
        if n % 2 == 0: v -= (2 + 4) * zz[n // 2]
        if n % 4 == 0: v += 8 * zz[n // 4]
        return -8 * v
    ok4 = sum(t4[n] == pred(n) for n in range(1, M + 1))
    print(f'  d = 4: coefficients of theta_4^4 against -8(1 - 2^(1-s))(1 - 2^(2-s)) zeta(s) zeta(s-1): {ok4} of {M}')
    out['two'] = {'d2 parity': ok_par, 'd2 coefficients': f'{ok2} of {N}', 'd4 coefficients': f'{ok4} of {M}'}

def tri():
    H = Matrix(4, 4, lambda i, j: sp.Rational(1, 2) * (-1) ** bin(i & j).count('1'))
    orth = H * H.T == sp.eye(4)
    D4 = [Matrix([1, -1, 0, 0]), Matrix([0, 1, -1, 0]), Matrix([0, 0, 1, -1]), Matrix([0, 0, 1, 1])]
    inD4 = lambda v: all(x.is_integer for x in v) and sum(v) % 2 == 0
    keeps = all(inD4(H * v) for v in D4)
    e1 = Matrix([1, 0, 0, 0]); img = H * e1
    hur = all((x - sp.Rational(1, 2)).is_integer for x in img)
    print(f'  H orthogonal {orth}; H keeps D4 {keeps}; H e1 = {list(img)} in h + D4 {hur}')
    out['tri'] = {'orthogonal': orth, 'keeps D4': keeps, 'H e1': str(list(img))}

def kron(D, n):
    return int(sp.jacobi_symbol(D % n, n)) if n % 2 else (0 if D % 2 == 0 else (1 if D % 8 in (1, 7) else -1))

def shell():
    N = 40 * 169 * 4 + 10; R = int(N ** 0.5) + 1
    ax = np.arange(-R, R + 1); X, Y = np.meshgrid(ax, ax, indexing='ij'); s2 = (X * X + Y * Y).ravel()
    r3 = np.zeros(N + 1, np.int64)
    for z in ax:
        v = s2 + z * z; v = v[v <= N]; r3 += np.bincount(v, minlength=N + 1)
    # (Ik)^2 = I^2 k^2 = -m, from I = e1e2e3 commuting with k: checked as the quaternion (b i + c j + d k)^2
    Hq = lambda p, q: (p[0]*q[0]-p[1]*q[1]-p[2]*q[2]-p[3]*q[3], p[0]*q[1]+p[1]*q[0]+p[2]*q[3]-p[3]*q[2], p[0]*q[2]-p[1]*q[3]+p[2]*q[0]+p[3]*q[1], p[0]*q[3]+p[1]*q[2]-p[2]*q[1]+p[3]*q[0])
    rng = np.random.default_rng(1); ok_ik = 0
    for _ in range(100):
        k = tuple(int(x) for x in rng.integers(-9, 10, 3)); m = sum(x * x for x in k); ok_ik += Hq((0,) + k, (0,) + k) == (-m, 0, 0, 0)
    sqf = [m for m in range(1, 41) if all(e == 1 for e in sp.factorint(m).values())]
    tried = passed = 0
    for m in sqf:
        D = -m if (-m) % 4 == 1 else -4 * m
        for p in (3, 5, 7, 11, 13):
            if m * p * p > N: continue
            tried += 1; passed += r3[m * p * p] == (p + 1 - kron(D, p)) * r3[m]
    # full name: sum_n r3(m n^2) n^-s = r3(m) (1 - 2^(1-s)) zeta(s) zeta(s-1) / L(s, chi_D) with the factor at 2 of L removed
    tr2 = ps2 = 0
    for m in sqf:
        D = -m if (-m) % 4 == 1 else -4 * m
        nmax = int((N / m) ** 0.5)
        # Dirichlet coefficients of zeta(s) zeta(s-1) (1 - 2^(1-s)) / L^(2)(s, chi_D): 1/L has coefficients mu(n) chi(n), n odd
        A = np.zeros(nmax + 1, dtype=object)
        for a in range(1, nmax + 1):
            for b in range(1, nmax // a + 1):
                inv = sp.mobius(b) * kron(D, b) if b % 2 else 0
                if inv: A[a * b] += sum(sp.divisors(a)) * inv
        B = A.copy()
        for n in range(2, nmax + 1, 2): B[n] -= 2 * A[n // 2]
        for n in range(1, nmax + 1):
            tr2 += 1; ps2 += r3[m * n * n] == r3[m] * B[n]
    print(f'  (Ik)^2 = -k^2: {ok_ik} of 100; r3(p^2 m) = (p + 1 - chi_D(p)) r3(m): {passed} of {tried}; series along squares: {ps2} of {tr2} coefficients')
    out['shell'] = {'(Ik)^2 = -m': f'{ok_ik} of 100', 'rule along squares': f'{passed} of {tried}', 'shell series coefficients': f'{ps2} of {tr2}'}

def flow():
    Oh = closure([Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]]), Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]]), -sp.eye(3)])
    k = Matrix([1, 2, 5]); kk = k * k.T / (k.T * k)[0]
    avg = sum((sp.eye(3) - g * kk * g.T for g in Oh), sp.zeros(3)) / len(Oh)
    print(f'  O_h average of 1 - k^k^ for k = (1, 2, 5): {avg.tolist()}')
    out['flow'] = str(avg.tolist())

def values():
    import mpmath as mp
    mp.mp.dps = 30
    th = lambda f, t: f(0, mp.exp(-mp.pi * t))
    t2, t3, t4 = (lambda t: th(mp.jtheta.__call__ if False else (lambda z, q: mp.jtheta(2, z, q)), t)), (lambda t: mp.jtheta(3, 0, mp.exp(-mp.pi * t))), (lambda t: mp.jtheta(4, 0, mp.exp(-mp.pi * t)))
    t2 = lambda t: mp.jtheta(2, 0, mp.exp(-mp.pi * t))
    # below t = 1 the mirror theta_4(t) = t^(-1/2) theta_2(1/t) of Poisson summation is used
    t4 = lambda t: mp.jtheta(4, 0, mp.exp(-mp.pi * t)) if t >= 1 else t ** -0.5 * mp.jtheta(2, 0, mp.exp(-mp.pi / t))
    # plane checkerboard: S2(1/2) = int_0^inf t^(-1/2) (theta_4^2 - 1) dt (the prefactor pi^(1/2)/Gamma(1/2) is 1)
    S2 = mp.quad(lambda t: t ** -0.5 * (t4(t) ** 2 - 1), [0, 1, mp.inf])
    S2c = 4 * (mp.sqrt(2) - 1) * mp.zeta(0.5) * mp.dirichlet(0.5, [0, 1, 0, -1])
    # rock salt: M = -int_0^inf t^(-1/2) (theta_4^3 - 1) dt
    M = -mp.quad(lambda t: t ** -0.5 * (t4(t) ** 3 - 1), [0, 1, mp.inf])
    # Hasimoto: Z(1/2) = int_1^inf (t^(-1/2) + 1)(theta_3^3 - 1) dt - 3, by the Poisson mirror theta_3(t) = t^(-1/2) theta_3(1/t)
    Z = mp.quad(lambda t: (t ** -0.5 + 1) * (t3(t) ** 3 - 1), [1, mp.inf]) - 3
    # caesium chloride: C(1/2) = sum over h + Z^3 = int_1^inf t^(-1/2) theta_2^3 dt + int_1^inf (theta_4^3 - 1) dt - 1
    C = mp.quad(lambda t: t ** -0.5 * t2(t) ** 3, [1, mp.inf]) + mp.quad(lambda t: t4(t) ** 3 - 1, [1, mp.inf]) - 1
    Mcs = -(mp.sqrt(3) / 2) * (Z - C)
    # four dimensions, 1/r^2: S4(1) = pi int_0^inf (theta_4^4 - 1) dt
    S4 = mp.pi * mp.quad(lambda t: t4(t) ** 4 - 1, [0, 1, mp.inf])
    S4h = -mp.quad(lambda t: t ** -0.5 * (t4(t) ** 4 - 1), [0, 1, mp.inf])
    rows = {'checkerboard S2(1/2)': (S2, S2c), 'rock salt M': (M, mp.mpf('1.7475645946331821906362120355444')),
            'Hasimoto xi': (-Z, mp.mpf('2.8372974794806194766659171046077')), 'caesium chloride': (Mcs, mp.mpf('1.7626747730709883979356733206386')),
            'four dimensions, 1/r^2': (-S4, 4 * mp.log(2)), 'four dimensions, 1/r': (S4h, 8 * (5 - 3 * mp.sqrt(2)) * mp.zeta(0.5) * mp.zeta(-0.5))}
    res = {}
    for k, (a, b) in rows.items():
        dig = int(-mp.log10(abs(a - b) / abs(b))) if a != b else 30
        print(f'  {k:26s} {mp.nstr(a, 22):>26s}  against {mp.nstr(b, 22):>26s}  digits {dig}')
        res[k] = {'computed': mp.nstr(a, 25), 'against': mp.nstr(b, 25), 'digits': dig}
    out['values'] = res

parts = {'groups': groups, 'h2': h2part, 'two': two, 'tri': tri, 'shell': shell, 'flow': flow, 'values': values}
for p in (sys.argv[1:] or parts):
    print(p); parts[p]()
json.dump(out, open(f'/home/ben/chipalgebra/mining/g-charges/check_{"_".join(sys.argv[1:]) or "all"}.json', 'w'), indent=1, default=str)
