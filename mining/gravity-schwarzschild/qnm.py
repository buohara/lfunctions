"""Quasinormal frequencies of Schwarzschild against the characters of the photon sphere.

Eikonal reading (from degenerations.py): the photon sphere is the split node of the light curve with slopes +-1, at
orbital frequency Omega_c = 1/(3 sqrt3 M).  A wave with rotation character l and overtone n then has
    3 sqrt3 M omega = (l + 1/2) - i (n + 1/2),       a number of Q(i, sqrt3) = Q(zeta_12) over 3 sqrt3 M... (gap: the
    identification of the damping with the node's slope times Omega_c is the eikonal rule of Cardoso et al. 2009).
Exact frequencies by Leaver's continued fraction (Leaver 1985; 2M = 1 in the recurrence; spin s = 0 and 2), outside
the chain, as the target.  Then PARI's algdep looks for a polynomial of degree <= 4 with small coefficients.
Run time about 30 s.
"""
from mpmath import mp, mpf, mpc, findroot, sqrt
import cypari
pari = cypari.pari
mp.dps = 30


def leaver(w, l, s, depth=400):
    """the continued-fraction condition, frequency w in units 2M = 1, rho = -i w"""
    rho = -1j*w
    al = lambda n: n*n + (2*rho + 2)*n + 2*rho + 1
    be = lambda n: -(2*n*n + (8*rho + 2)*n + 8*rho*rho + 4*rho + l*(l + 1) - s*s + 1)
    ga = lambda n: n*n + 4*rho*n + 4*rho*rho - s*s
    f = mpc(0)
    for n in range(depth, 0, -1):
        f = al(n - 1)*ga(n)/(be(n) - f)
    return be(0) - f


eik = lambda l, n: ((l + mpf(1)/2) - 1j*(n + mpf(1)/2))/(3*sqrt(3))
for s, l in [(2, 2), (2, 3), (0, 0), (0, 1), (0, 2), (2, 6), (0, 10)]:
    guess = 2*eik(l, 0)                       # in units 2M = 1
    w = findroot(lambda z: leaver(z, l, s), guess)
    wM = w/2
    alg = pari.algdep(pari(mp.nstr(mp.re(wM), 25)), 4)
    print(f"s = {s}, l = {l:2}: M omega = {mp.nstr(wM, 15)};  eikonal {mp.nstr(eik(l, 0), 8)};"
          f"  ratio {mp.nstr(wM/eik(l, 0), 8)};  degree-4 relation for Re: {alg}")
