"""The orbit of a test body from its own action, with D = h(d) + Omega and no short-wavelength limit.

Action: -m * integral of |v| dtau, v = h^-1(dx/dtau).  Its equation is v.D v = 0, that is
dv/dtau + Omega(v).v = 0.  Omega is the connection of gravity-schwarzschild/FINDINGS.md (Painleve-Gullstrand).
PREDICTION: E, L and v^2 are conserved exactly, and they give the orbit cubic (du/dphi)^2 = 2M(u-u1)(u-u2)(u-u3).
"""
import sympy as sp
r, M, v0, v1, v3, E, L, u, m = sp.symbols('r M v0 v1 v3 E L u m', positive=True)
V = sp.sqrt(2*M/r)
eta = sp.diag(1, -1, -1)                       # g0, e_r, e_phi on the equator
def wedge_dot(a, b, x):                        # (a^b).x = a (b.x) - b (a.x)
    ea, eb = sp.eye(3)[:, a], sp.eye(3)[:, b]
    return ea * eta[b, b]*x[b] - eb * eta[a, a]*x[a]
v = sp.Matrix([v0, v1, v3])
# Omega(e_r) = -(V/2r) g0^e_r ; Omega(e_phi) = (V/r) g0^e_phi + (1/r) e_r^e_phi ; Omega(g0) = 0
def acc(s1, s2):                               # s1, s2: overall and spatial-lowering sign conventions
    Om = s2*v1*(-V/(2*r))*wedge_dot(0, 1, v) + v3*(V/r*wedge_dot(0, 2, v)*s2 + 1/r*wedge_dot(1, 2, v))
    return -s1*Om
rdot = v1 - V*v0                               # h: g0 -> d_t - V d_r, e_r -> d_r, e_phi -> d_phi / r
En, Ln = v0 - V*v1, r*v3
def ddt(f, a): return sp.simplify(sp.diff(f, r)*rdot + sum(sp.diff(f, x)*a[i] for i, x in enumerate((v0, v1, v3))))
for s1 in (1, -1):
    for s2 in (1, -1):
        a = acc(s1, s2)
        print("signs", s1, s2, "dE, dL, d(v^2) =", ddt(En, a), "|", ddt(Ln, a), "|", ddt(v0**2 - v1**2 - v3**2, a))
# independent check: Euler-Lagrange equations of the action, in coordinates
t = sp.symbols('t'); R, T, P = (sp.Function(n)(t) for n in 'RTP')
W = sp.sqrt(2*M/R)
Lag = T.diff(t)**2 - (R.diff(t) + W*T.diff(t))**2 - R**2*P.diff(t)**2
print("cyclic: dLag/dT, dLag/dP =", sp.diff(Lag, T), sp.diff(Lag, P),
      "| momentum of T /2 - (v0 - V v1) =", sp.simplify((sp.diff(Lag, T.diff(t))/2 - (T.diff(t) - W*(R.diff(t) + W*T.diff(t))))))
# orbit: eliminate v from E, L, v^2 = 1
s = sp.solve([v0 - V*v1 - E], [v0], dict=True)[0]
eq = sp.expand((v0**2 - v1**2 - (L/r)**2 - 1).subs(s))
res = {sp.simplify(((v1 - V*v0).subs(s).subs(v1, w))**2) for w in sp.solve(eq, v1)}
roots = [sp.expand(sp.simplify((x/L**2).subs(r, 1/u))) for x in res]
print("(du/dphi)^2 =", roots)
target = 2*M*u**3 - u**2 + 2*M*u/L**2 + (E**2 - 1)/L**2
print("equals the cubic:", [sp.simplify(x - target) == 0 for x in roots])
