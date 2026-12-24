"""The three tests of PREDICTIONS.md. Run time 2 s. Sources: colour factors hep-ex/0603011 eq. 66 (LEP, also quoted by the PDG); couplings from the PDG 2025 review of QCD, sections 9.4.1 and 9.4.6;
masses from the PDG 2025 mass file and baryon table (errors of the wide states are the PDG ranges)."""
import numpy as np
pi = np.pi
print('1. Colour factors at LEP'); ca, dca, cf, dcf, rho = 2.89, .21, 1.30, .09, .82
r = ca/cf; dr = r*np.sqrt((dca/ca)**2+(dcf/cf)**2-2*rho*dca*dcf/ca/cf); print(f'   C(8) {ca} +- {dca} (W 3)   C(3) {cf} +- {dcf} (W 1.333)   ratio {r:.2f} +- {dr:.2f} (W 2.25)')
print('2. Running of the coupling: x from two measurements at their own energies')
z3 = 1.2020569
def beta(a, n, x):
    b = [(3*x-2*n/3)/(4*pi), (102-38*n/3)/(4*pi)**2, (2857/2-5033*n/18+325*n*n/54)/(4*pi)**3, (149753/6+3564*z3-(1078361/162+6508*z3/27)*n+(50065/162+6472*z3/81)*n*n+1093*n**3/729)/(4*pi)**4]
    return -2*a*a*(b[0]+a*(b[1]+a*(b[2]+a*b[3])))
def run(a, q0, q1, n, x, k=400):
    h = np.log(q1/q0)/k
    for _ in range(k):
        s = beta(a, n, x); t = beta(a+h*s/2, n, x); u = beta(a+h*t/2, n, x); v = beta(a+h*u, n, x); a += h*(s+2*t+2*u+v)/6
    return a
def at_Z(a_tau, x, mc=1.5): return run(run(run(a_tau, 1.777, mc, 3, x), mc, 4.8, 4, x), 4.8, 91.19, 5, x)      # three light quarks to the charm mass, four to the b mass, five above
def solve(a_tau, a_z, mc=1.5):
    lo, hi = 2.0, 6.0
    for _ in range(40):
        m = (lo+hi)/2; lo, hi = (m, hi) if at_Z(a_tau, m, mc) > a_z else (lo, m)
    return m
T, dT, Z, dZ = 0.314, 0.014, 0.1221, 0.0027      # tau decays at 1.777 GeV (PDG 2024, 9.4.1); electroweak fit at the Z itself, no low-energy input (PDG 2025, 9.4.6)
print(f'   check of the running: 0.314 at the tau gives {at_Z(T, 11/3):.4f} at the Z with x = 11/3 (PDG 0.1173)')
x = solve(T, Z); d = np.hypot((solve(T+dT, Z)-solve(T-dT, Z))/2, (solve(T, Z+dZ)-solve(T, Z-dZ))/2)
print(f'   x = {x:.2f} +- {d:.2f} (W 11/3 = 3.667); charm step at 1.3 or 3 GeV: {solve(T, Z, 1.3):.2f}, {solve(T, Z, 3.0):.2f}; a coupling with no gluon label (x = 0) would grow with energy')
print('3. mass^2 against spin, GeV^2 per unit of J')
F = {'rho, a, meson 3 3bar': [(1, .77526, .001), (2, 1.3182, .001), (3, 1.6888, .0021), (4, 1.967, .016)], 'K* family': [(1, .8936, .002), (2, 1.430, .003), (3, 1.779, .008), (4, 2.048, .009)],
     'Delta family': [(1.5, 1.232, .002), (3.5, 1.930, .018), (5.5, 2.45, .15)], 'Lambda family': [(.5, 1.115683, .001), (2.5, 1.820, .005), (4.5, 2.350, .015)], 'nucleon family': [(.5, .938919, .001), (2.5, 1.685, .005), (4.5, 2.25, .05)]}
S = {}
for k, v in F.items():
    J, M = np.array([a[0] for a in v]), np.array([a[1] for a in v]); st = np.diff(M**2)/np.diff(J); A = np.vstack([J, np.ones_like(J)]).T; c = np.linalg.lstsq(A, M**2, rcond=None)[0]; S[k] = c[0]
    dm = np.array([a[2] for a in v]); es = 2*np.sqrt((M[1:]*dm[1:])**2+(M[:-1]*dm[:-1])**2)/np.diff(J)
    print(f'   {k:22s} steps {np.round(st, 3)} +- {np.round(es, 3)}  slope {c[0]:.3f}  largest miss of the line in mass {100*np.max(np.abs(np.sqrt(np.maximum(A@c, 0))/M-1)):.1f} %')
v = np.array(list(S.values())); m = v[:2].mean(); b = v[2:].mean(); print(f'   mean slope: mesons {m:.3f}, baryons {b:.3f}, ratio {b/m:.3f} (W 1);  spread of the five {100*v.std()/v.mean():.1f} %')
