"""Charm and bottom pairs by the rules of PREDICTIONS_PAIRS.md. Run time under 1 minute. Masses in GeV from the PDG 2025 mass file; B_c(2S) 6.8712 from the PDG listing."""
import numpy as np
from functools import lru_cache
from scipy.optimize import least_squares, brentq
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from compare import run
SIG, C = 1.111/(2*np.pi), 4/3
@lru_cache(None)
def alpha(q):      # from 0.1180 at the Z: five light quarks to 4.8 GeV, four to 1.5, three below
    a = run(.1180, 91.19, 4.8, 5, 11/3)
    if q >= 4.8: return run(.1180, 91.19, q, 5, 11/3)
    if q >= 1.5: return run(a, 4.8, q, 4, 11/3)
    return run(run(a, 4.8, 1.5, 4, 11/3), 1.5, q, 3, 11/3)
@lru_cache(None)
def P2(L, N, R):   # p^2 on r psi in a sine basis, by its eigenvalues and vectors
    i = np.arange(1, N+1); d = i[:, None]-i[None, :]; s = i[:, None]+i[None, :]; n = N+1
    with np.errstate(divide='ignore'): T = (-1.)**d*(1/np.sin(np.pi*d/(2*n))**2-1/np.sin(np.pi*s/(2*n))**2)
    T[np.diag_indices(N)] = (2*n*n+1)/3-1/np.sin(np.pi*i/n)**2; r = i*R/n
    w, v = np.linalg.eigh(T*np.pi**2/(2*R*R)+np.diag(L*(L+1)/r**2)); return r, w, v
def levels(m1, m2, a, L, k=4, s=SIG, c=C, N=300, R=14., slow=False, vec=False):
    r, w, v = P2(L, N, R); w = np.maximum(w, 0)
    t = m1+m2+w*(m1+m2)/(2*m1*m2) if slow else np.sqrt(w+m1*m1)+np.sqrt(w+m2*m2)
    H = (v*t)@v.T+np.diag(-c*a/r+s*r); e, u = np.linalg.eigh(H)
    return (e[:k], u[:, 0], r, (v.T@u[:, 0])**2@w) if vec else e[:k]
def ground(m1, m2, f=1., **o):     # alpha at f times the momentum of the ground state, solved together with it
    q = 1.2
    for _ in range(40):
        a = alpha(round(f*q, 5)); e, u, r, p2 = levels(m1, m2, a, 0, vec=True, **o); n = np.sqrt(p2)
        if abs(n-q) < 1e-5: break
        q = (q+n)/2
    return a, e, q
def split(m1, m2, a, k=2/3):              # spin splitting of 1S, slow-quark wave function at 0
    e, u, r, _ = levels(m1, m2, a, 0, vec=True, slow=True); R = np.abs(u)/r/np.sqrt(r[1]-r[0]); R0 = 2*R[1]-R[3]
    return k*a*C/(m1*m2)*R0**2
avS = lambda v, p: (3*v+p)/4; avP = lambda a, b, c: (a+3*b+5*c)/9
D = {'bottom': {'1S': avS(9.4604, 9.3987), '1P': avP(9.8594, 9.8928, 9.9122), '2S': avS(10.0234, 9.999), '1D': 10.1637, '2P': avP(10.2325, 10.2555, 10.2686), '3S': 10.3551, '3P': 10.5195},
     'charm': {'1S': avS(3.0969, 2.9841), '1P': avP(3.41471, 3.51067, 3.55617), '2S': avS(3.686097, 3.6378), '1D': 3.7737}}
IDX = {'S': 0, 'P': 1, 'D': 2}
def table(m, a, names, **o): return {n: levels(m, m, a, IDX[n[1]], **o)[int(n[0])-1] for n in names}
if __name__ == '__main__':
    e = levels(50., 50., .3, 0, s=0., R=6.)[0]-100; print(f'limits: hydrogen {e:.4f} (exact slow limit {-(C*.3)**2*50/4:.4f});', end=' ')
    e = levels(50., 50., 0., 0, s=.2, slow=True)[0]-100; print(f'string {e:.5f} (Airy {2.338107*(.2**2/50)**(1/3):.5f})')
    m, a = 50., .3; e, u, r, _ = levels(m, m, a, 0, s=0., R=6., N=600, slow=True, vec=True); R = np.abs(u)/r/np.sqrt(r[1]-r[0]); R0 = 2*R[1]-R[3]; b = C*a
    print(f'spin splitting in the slow limit without the string, (C a)^4 m/3 = {b**4*m/3:.4f}: factor 2/3 gives {2/3*b/m**2*R0**2:.4f}, the factor 4/3 posted before the run gives {4/3*b/m**2*R0**2:.4f}')
    M = {}
    for f in (1., 2**-.5, 2**.5):
        print(f'\nalpha taken at {f:.2f} x the momentum of the ground state' + (' (the rule)' if f == 1 else ' (sensitivity)'))
        for q, lo, hi in (('bottom', 4., 5.6), ('charm', 1., 2.2)):
            m = brentq(lambda x: ground(x, x, f)[1][0]-D[q]['1S'], lo, hi, xtol=1e-5); a, _, p = ground(m, m, f); M[q, f] = m
            t = table(m, a, D[q]); print(f'  {q}: m = {m:.3f}, alpha({p*f:.2f} GeV) = {a:.3f}; distance above 1S in MeV, predicted | measured:', ', '.join(f"{n} {1e3*(t[n]-t['1S']):.0f} | {1e3*(D[q][n]-D[q]['1S']):.0f}" for n in t if n != '1S'))
            print(f"     1S spin splitting {1e3*split(m, m, a):.0f} | {'62' if q == 'bottom' else '113'}")
        mb, mc = M['bottom', f], M['charm', f]; a, e, p = ground(mb, mc, f); h = split(mb, mc, a)
        print(f'  B_c, nothing fitted: alpha({p*f:.2f}) = {a:.3f}; 1S {e[0]-.75*h:.3f} | 6.2745 (spin splitting {1e3*h:.0f} predicted); 2S - 1S {1e3*(e[1]-e[0]):.0f} | 597')
    print('\nread back: levels fitted with m, C alpha and sigma free')
    for q in ('bottom', 'charm'):
        ns = [n for n in D[q] if not (q == 'charm' and n == '1D')] + (['1D'] if q == 'charm' else [])
        g = lambda x: [1e3*(v-D[q][n]) for n, v in table(x[0], x[1]/C, ns, s=x[2]).items()]
        z = least_squares(g, [M[q, 1.], .5, SIG]); a = ground(M[q, 1.], M[q, 1.])[0]
        print(f'  {q}: m = {z.x[0]:.3f}, C alpha = {z.x[1]:.3f} (rule {C*a:.3f}, so C = {z.x[1]/a:.2f} against 1.33), sigma = {z.x[2]:.4f} (0.1768), misses in MeV', dict(zip(ns, np.round(z.fun).astype(int).tolist())))
    m = M['bottom', 1.]; a = ground(m, m)[0]; print('\ngrid: bottom 1S, 2S, 3S, 1P at N = 300 and 600:', *[np.round([*levels(m, m, a, 0, N=N)[:3], levels(m, m, a, 1, N=N)[0]], 4) for N in (300, 600)])
