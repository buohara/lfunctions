"""The derivative of gauge theory gravity for Schwarzschild in the Painleve-Gullstrand gauge, checked exactly.

D = h(grad) + Omega.  h maps the flat frame {g0, e_r, e_th, e_ph} (g0^2 = 1, the others square to -1) to the
derivatives along the free-fall frame:
    h(g0) = d_t - v d_r,  h(e_r) = d_r,  h(e_th) = (1/r) d_th,  h(e_ph) = (1/(r sin th)) d_ph,   v = sqrt(2M/r).
Checked here (sympy, exact):
  1. the field equations of the action (vacuum: the Ricci part of the curvature map vanishes);
  2. the sign and the Newtonian limit: radial free fall from rest at infinity has d^2 r/dtau^2 = -M/r^2 exactly;
  3. Omega(a), a bivector for each frame direction, from the torsion-free condition (the Omega-variation of the action);
  4. the curvature map R(B) on bivectors: R(B) = -(M/(2 r^3)) (B + 3 s B s), s = g0 e_r, and its eigen-bivectors;
  5. D on a character: k = grad S, S = -E t + L ph + S_r(r); the mass shell h(k)^2 = m^2 and the group velocity of the
     wave give the orbit equation (du/dph)^2 = 2M u^3 - u^2 + 2M u/L^2 + (E^2 - 1)/L^2 for m = 1.
Run time about 20 s.
"""
import itertools
import sympy as sp

t, r, th, ph, M = sp.symbols('t r theta phi M', positive=True)
X = [t, r, th, ph]
v = sp.sqrt(2*M/r)

# ---------------------------------------------------------------- a small geometric algebra of signature (+,-,-,-)
SIG = [1, -1, -1, -1]


def bprod(a, b):
    """product of two basis k-vectors given as bitmasks: (sign, mask)"""
    s = 1
    x = a >> 1
    while x:
        s *= (-1) ** bin(x & b).count('1')
        x >>= 1
    for i in range(4):
        if a & b & (1 << i):
            s *= SIG[i]
    return s, a ^ b


class MV(dict):
    def __mul__(A, B):
        if not isinstance(B, MV):
            return MV({k: sp.simplify(c*B) for k, c in A.items()})
        out = MV()
        for a, ca in A.items():
            for b, cb in B.items():
                s, m = bprod(a, b)
                out[m] = out.get(m, 0) + s*ca*cb
        return MV({k: sp.simplify(c) for k, c in out.items() if sp.simplify(c) != 0})
    __rmul__ = lambda A, c: A*c

    def __add__(A, B):
        out = MV(A)
        for k, c in B.items():
            out[k] = out.get(k, 0) + c
        return MV({k: sp.simplify(c) for k, c in out.items() if sp.simplify(c) != 0})

    def __sub__(A, B):
        return A + B*(-1)

    def grade(A, g):
        return MV({k: c for k, c in A.items() if bin(k).count('1') == g})


g = [MV({1 << i: 1}) for i in range(4)]          # g0, e_r, e_th, e_ph
I = g[0]*g[1]*g[2]*g[3]

def wedge(a, b):
    return (a*b - b*a)*sp.Rational(1, 2)

# ---------------------------------------------------------------- frame and metric
Einv = sp.Matrix([[1, -v, 0, 0], [0, 1, 0, 0], [0, 0, 1/r, 0], [0, 0, 0, 1/(r*sp.sin(th))]])  # rows: h(g_a) components
eta = sp.diag(*SIG)
ginv = sp.simplify(Einv.T*eta*Einv)
gmet = sp.simplify(ginv.inv())
print("metric:", gmet)

# Christoffels, Riemann, Ricci
def christ(gm):
    gi = gm.inv()
    return [[[sp.simplify(sum(gi[a, d]*(sp.diff(gm[d, b], X[c]) + sp.diff(gm[d, c], X[b]) - sp.diff(gm[b, c], X[d]))
                              for d in range(4))/2) for c in range(4)] for b in range(4)] for a in range(4)]
G = christ(gmet)
def riem(a, b, c, d):   # R^a_{bcd}
    e = sp.diff(G[a][b][d], X[c]) - sp.diff(G[a][b][c], X[d])
    e += sum(G[a][c][k]*G[k][b][d] - G[a][d][k]*G[k][b][c] for k in range(4))
    return sp.simplify(e)
Rm = {(a, b, c, d): riem(a, b, c, d) for a, b, c, d in itertools.product(range(4), repeat=4)}
Ric = sp.Matrix(4, 4, lambda b, d: sp.simplify(sum(Rm[(a, b, a, d)] for a in range(4))))
print("1. Ricci part of the curvature (vacuum equation):", Ric == sp.zeros(4, 4))

# Newtonian limit: radial free fall from rest at infinity follows the frame vector h(g0): dr/dtau = -v
tau = sp.symbols('tau')
rr = sp.Function('R')(tau)
acc = sp.diff(-sp.sqrt(2*M/rr), tau).subs(sp.Derivative(rr, tau), -sp.sqrt(2*M/rr))
print("2. d^2r/dtau^2 on the free-fall frame:", sp.simplify(acc), " (Newton: -M/r^2)")
# geodesic check for that worldline: u^mu = (1, -v, 0, 0) satisfies du/dtau + Gamma u u = 0
u = [1, -v, 0, 0]
geo = [sp.simplify(sum(sp.diff(u[a], X[1])*u[1] for _ in [0]) + sum(G[a][b][c]*u[b]*u[c] for b in range(4) for c in range(4)))
       for a in range(4)]
print("   the free-fall frame is a geodesic:", geo == [0, 0, 0, 0])

# ---------------------------------------------------------------- Omega from the torsion-free condition
E = Einv                       # E[a, mu] = component mu of h(g_a)
Ecov = sp.simplify(E.inv().T)  # Ecov[a, mu] = e^a_mu (coframe), with E[a,mu] Ecov[b,mu] = delta
# spin connection omega_mu^a_b = e^a_nu (d_mu E_b^nu + Gamma^nu_{mu l} E_b^l)
def omega(mu, a, b):
    return sp.simplify(sum(Ecov[a, n]*(sp.diff(E[b, n], X[mu]) + sum(G[n][mu][l]*E[b, l] for l in range(4)))
                           for n in range(4)))
def Omega_along(c):   # Omega(g_c) as a bivector: (1/2) omega_{ab}(E_c) g^a ^ g^b, indices lowered with eta
    out = MV()
    for a in range(4):
        for b in range(a+1, 4):
            w = sp.simplify(sum(E[c, mu]*omega(mu, a, b) for mu in range(4)))*SIG[a]
            if w != 0:
                ga = g[a]*SIG[a]; gb = g[b]*SIG[b]       # reciprocal vectors
                out = out + wedge(ga, gb)*w
    return out
names = ['g0', 'e_r', 'e_th', 'e_ph']
print("3. Omega along each frame direction (bivector components by bitmask: 1=g0, 2=e_r, 4=e_th, 8=e_ph):")
for c in range(4):
    print("   Omega(", names[c], ") =", dict(Omega_along(c)))

# ---------------------------------------------------------------- the curvature map on bivectors
def Rframe(a, b, c, d):   # R^a_{bcd} in the frame
    return sp.simplify(sum(Ecov[a, A]*E[b, B]*E[c, C]*E[d, D]*Rm[(A, B, C, D)]
                           for A, B, C, D in itertools.product(range(4), repeat=4)
                           if Ecov[a, A] != 0 and E[b, B] != 0 and E[c, C] != 0 and E[d, D] != 0))
def Rmap(c, d):   # R(g_c ^ g_d) = (1/2) R_{ab cd} g^a ^ g^b
    out = MV()
    for a in range(4):
        for b in range(a+1, 4):
            w = Rframe(a, b, c, d)*SIG[a]
            if w != 0:
                out = out + wedge(g[a]*SIG[a], g[b]*SIG[b])*w
    return out
s = g[0]*g[1]
ok = True
for c in range(4):
    for d in range(c+1, 4):
        B = wedge(g[c], g[d])
        lhs = Rmap(c, d)
        rhs = (B + s*B*s*3)*(-M/(2*r**3))
        diff = lhs - rhs
        ratio = {k: sp.simplify(lhs.get(k, 0)/B[k]) for k in B}
        print(f"4. R({names[c]}^{names[d]}) = {ratio} times the bivector;  matches -(M/2r^3)(B + 3 s B s):", diff == MV())
        ok &= diff == MV()
print("   all six:", ok)

# ---------------------------------------------------------------- D on a character: the orbit curve
Ee, L, kr, m = sp.symbols('E L k_r m', real=True)
k = [-Ee, kr, 0, L]                              # covector components (d_t S, d_r S, d_th S, d_ph S) at th = pi/2
p = [sp.simplify(sum(E[a, mu]*k[mu] for mu in range(4)).subs(th, sp.pi/2)) for a in range(4)]   # p = h(k), frame
shell = sp.expand(sum(SIG[a]*p[a]**2 for a in range(4)) - m**2)
print("5. mass shell h(k)^2 = m^2:", sp.factor(shell), "= 0")
# group velocity: dx^mu/dlam = d(shell)/dk_mu ; then (du/dph)^2 with u = 1/r
dxdl = [sp.diff(shell, kk) for kk in [None]] if False else None
H = sp.Rational(1, 2)*sum(ginv[a, b]*kk1*kk2 for a, kk1 in enumerate(k) for b, kk2 in enumerate(k)).subs(th, sp.pi/2)
H = sp.simplify(H - sp.Rational(1, 2)*m**2)
kk = [sp.Symbol('k%d' % i) for i in range(4)]
Hk = sp.Rational(1, 2)*sum(ginv[a, b].subs(th, sp.pi/2)*kk[a]*kk[b] for a in range(4) for b in range(4))
vel = [sp.diff(Hk, kk[i]).subs(dict(zip(kk, k))) for i in range(4)]
uu = sp.symbols('u', positive=True)
for root in sp.solve(shell, kr):
    drdph = sp.simplify((vel[1]/vel[3]).subs(kr, root))
    rhs = sp.simplify((drdph**2/r**4).subs(r, 1/uu))   # (du/dph)^2 = (dr/dph)^2 u^4
    target = 2*M*uu**3 - uu**2 + 2*M*m**2*uu/L**2 + (Ee**2 - m**2)/L**2
    print("   (du/dph)^2 =", sp.factor(rhs), "; equals 2Mu^3 - u^2 + 2M m^2 u/L^2 + (E^2-m^2)/L^2:",
          sp.simplify(rhs - target) == 0)
