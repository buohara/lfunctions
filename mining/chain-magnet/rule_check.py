"""The rule w^2 = Q_n Q_u, Q_e = sum over orbits <sum_j x_j R_j e, same>_Delta + (orbits per corner)(1-Delta)|e_n|^2,
built mechanically from the orbits and turns of G, against the standard forms of w-spinwaves (sections 1, 4).
Also: the orbit-level second-order expansion of the metric (step 2, items 1-3), and the kagome polynomial of board 86.
Exact, sympy. ~10 s."""
import sympy as sp

X, Y = sp.symbols('x y')          # step letters, |x| = |y| = 1, so conj(x) = 1/x
D = sp.symbols('Delta')
conj = lambda e: sp.expand(sp.sympify(e).subs({X: 1/X, Y: 1/Y}, simultaneous=True))

def turn(k, n):                    # spin turn about n by 2 pi k / n, frame (s, t, n)
    c, s = sp.cos(2*sp.pi*k/n), sp.sin(2*sp.pi*k/n)
    return sp.Matrix([[c, -s, 0], [s, c, 0], [0, 0, 1]])
G = lambda D_: sp.diag(1, 1, D_)   # metric <.,.>_Delta
s0, u0, n0 = sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0]), sp.Matrix([0, 0, 1])

def Q(orbits, nsub, norb, e, Dl):
    """orbits: list of corners (sublattice, letter, turn matrix). Hermitian form on sublattice amplitudes."""
    M = sp.zeros(nsub, nsub)
    for orb in orbits:
        for (si, xi, Ri) in orb:
            for (sj, xj, Rj) in orb:
                M[si, sj] += conj(xi) * xj * ((Ri*e).T * G(Dl) * (Rj*e))[0]
    for si in range(nsub):
        M[si, si] += norb * (1 - Dl) * (e[2]**2)
    return M.applyfunc(sp.simplify)

P = sp.expand((1 + X + Y) * conj(1 + X + Y))
ok = 0; tried = 0
def report(name, w2, std):
    global ok, tried
    tried += 1; good = sp.simplify(sp.expand(w2 - std)) == 0; ok += good
    print(f'{name:28s} rule = standard: {good}')

R3 = lambda k: turn(k, 3); Rpi = lambda k: turn(k, 2)
tri = [[(0, 1, R3(0)), (0, X, R3(1)), (0, Y, R3(2))]]      # one triangle per corner; corners (1,x,y), turns (1,R,R^2)
gam = (P - 3) / 6
for Dl, std_fac in ((1, None), (0, None), (sp.Rational(1, 2), None), (D, None)):
    Qn = Q(tri, 1, 3, n0, Dl)[0]; Qu = Q(tri, 1, 3, u0, Dl)[0]
    report(f'triangular Delta={Dl}', Qn*Qu, 9*(1 - gam)*(1 + 2*Dl*gam))
sq = [[(0, 1, Rpi(0)), (0, X, Rpi(1))], [(0, 1, Rpi(0)), (0, Y, Rpi(1))]]
Jsq = X + 1/X + Y + 1/Y
Qn = Q(sq, 1, 4, n0, 1)[0]; Qu = Q(sq, 1, 4, u0, 1)[0]
report('square Delta=1', Qn*Qu, 16*(1 - (Jsq/4)**2))
Qn = Q(sq, 1, 4, n0, D)[0]; Qu = Q(sq, 1, 4, u0, D)[0]
report('square XXZ (not in brief)', Qn*Qu, 16*(1 - Jsq/4)*(1 + D*Jsq/4))
hc = [[(0, 1, Rpi(0)), (1, xj, Rpi(1))] for xj in (1, X, Y)]
Qn = Q(hc, 2, 3, n0, 1); Qu = Q(hc, 2, 3, u0, 1)
prod = (Qn*Qu).applyfunc(lambda e: sp.simplify(sp.expand(e)))
print('honeycomb Q_n =', Qn.tolist()); print('honeycomb Q_n Q_u =', prod.tolist())
report('honeycomb Delta=1', prod[0, 0], 9*(1 - P/9)); tried += 1; ok += (sp.simplify(prod[0, 1]) == 0 and sp.simplify(prod[1, 0]) == 0)
print(f'cases passed {ok} of {tried}')

# step 2, items 1-3 on one triangle: second-order expansion of E for real amplitudes
a = sp.symbols('a0:3'); b = sp.symbols('b0:3'); t = sp.symbols('t')
S = [R3(j) * (sp.sqrt(1 - t**2*(a[j]**2 + b[j]**2)) * s0 + t*a[j]*n0 + t*b[j]*u0) for j in range(3)]
Ssum = S[0] + S[1] + S[2]
E = sp.Rational(1, 2)*(Ssum.T*G(D)*Ssum)[0] - sp.Rational(1, 2)*sum((Sj.T*G(D)*Sj)[0] for Sj in S)
E2 = sp.simplify(sp.series(E, t, 0, 3).removeO().coeff(t, 2))
hand = sp.Rational(1, 2)*(D*sum(a)**2 + sp.Rational(3, 2)*sum(bi**2 for bi in b) - sp.Rational(1, 2)*sum(b)**2) + sp.Rational(1, 2)*(1 - D)*sum(ai**2 for ai in a)
print('one triangle: E2 - hand form =', sp.simplify(sp.expand(E2 - hand)), '(each corner is in 3 triangles: (1-D)/2 per triangle -> 3(1-D)/2 per corner)')

# kagome q=0: turn joined to the corner kind; up triangle (1,1,1), down (1,x,y)
kag = [[(0, 1, R3(0)), (1, 1, R3(1)), (2, 1, R3(2))], [(0, 1, R3(0)), (1, X, R3(1)), (2, Y, R3(2))]]
s = sp.symbols('s')
for Dl in (1, 0, D):
    Qn = Q(kag, 3, 2, n0, Dl); Qu = Q(kag, 3, 2, u0, Dl)
    cp = sp.factor(sp.simplify(sp.expand((s*sp.eye(3) - Qn*Qu).det())))
    pred = (s - 6*(1 - Dl))*(s**2 - (6 + 3*Dl - Dl*P)*s + ((2 + Dl)**2 - Dl**2*P)*(9 - P)/4)
    print(f'kagome Delta={Dl}: det(s - Qn Qu) - board 86 =', sp.simplify(sp.expand(cp - pred)), '  commute:', sp.simplify(sp.expand(Qn*Qu - Qu*Qn)) == sp.zeros(3, 3))
