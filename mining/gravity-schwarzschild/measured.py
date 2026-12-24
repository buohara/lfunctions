"""The measured orbits, read on the orbit curve of ga_derivation.py.  Units G = c = 1.

Inputs from outside (gaps, all measured): GM_sun/c^2; Mercury's semi-major axis, eccentricity and period;
the Sun's radius; for PSR B1913+16 the period Pb, the eccentricity e and the total mass M (Weisberg, Nice and Taylor
2010, ApJ 722, 1030, arXiv:1011.0718, Table 3 and section 3.2: M is itself obtained from the measured advance).
For each orbit: the exact precession per orbit of a test body, 2 sqrt(r1 r2) omega - 2 pi with r1,2 = a(1 +- e), against
the first-order formula 6 pi M / (a (1 - e^2)).  Light: the deflection 2 int_0^{u0} du / sqrt(f) - pi with
f = 1/b^2 - u^2 + 2 M u^3, against 4M/b, and as an elliptic logarithm of the point u = 0, Y = 1/b of the light curve.
Run time about 2 s.
"""
from mpmath import mp, mpf, sqrt, pi, agm, quad, cos, asin
import cypari
pari = cypari.pari
mp.dps = 40
AS = 180*3600/pi                       # radians to arcseconds


def precession(r1, r2, M):
    """exact Schwarzschild precession per orbit, turning radii r1 > r2, through the real period of the curve"""
    u1, u2 = 1/r1, 1/r2
    u3 = 1/(2*M) - u1 - u2
    # (du/dph)^2 = 2M (u-u1)(u-u2)(u-u3): half-orbit angle = int_{u1}^{u2} = pi / (sqrt(2M) agm(sqrt(u3-u1), sqrt(u3-u2)))
    return 2*pi/(sqrt(2*M)*agm(sqrt(u3 - u1), sqrt(u3 - u2))) - 2*pi


GMsun = mpf('1.32712440018e20'); c = mpf(299792458)
Msun = GMsun/c**2                      # 1476.625 m
# Mercury (J2000 mean elements)
a, e, P = mpf('0.38709893')*mpf('149597870700'), mpf('0.20563069'), mpf('87.96926')
dphi = precession(a*(1 + e), a*(1 - e), Msun)
first = 6*pi*Msun/(a*(1 - e*e))
per_century = 36525/P
print("Mercury: exact", mp.nstr(dphi*per_century*AS, 12), "arcsec/century; first order",
      mp.nstr(first*per_century*AS, 12), "; relative difference", mp.nstr((dphi - first)/first, 6),
      "; M/p =", mp.nstr(Msun/(a*(1 - e*e)), 6))
print("   published GR value 42.98 (Nobili and Will 1986); Clemence 1947: 43.03 +- 0.03")

# PSR B1913+16
Pb, e, Mt = mpf('0.322997448911')*86400, mpf('0.6171334'), mpf('2.828378')
M = Mt*Msun
aK = (M*c**2*(Pb*c/(2*pi))**2/c**2)**(mpf(1)/3)     # Kepler, geometrised: a^3 = M (Pb c / 2pi)^2
aK = (M*(Pb*c/(2*pi))**2)**(mpf(1)/3)
dphi = precession(aK*(1 + e), aK*(1 - e), M)
first = 6*pi*M/(aK*(1 - e*e))
yr = mpf(365.25)*86400
deg = 180/pi
print("B1913+16: exact test-body", mp.nstr(dphi*yr/Pb*deg, 10), "deg/yr; first order", mp.nstr(first*yr/Pb*deg, 10),
      "; published 4.226598(5); relative 2nd-order part", mp.nstr((dphi - first)/first, 6))

# light at the Sun's edge
R = mpf('6.957e8')
for name, MM, u0 in [("Sun's edge", Msun, 1/R)]:
    b = 1/sqrt(u0**2 - 2*MM*u0**3)
    u0 = u0*(1 - mpf(10)**-35)    # keep f >= 0 at the end point
    f = lambda u: 1/b**2 - u**2 + 2*MM*u**3
    # substitute u = u0 sin(t) to remove the square-root end point
    I = quad(lambda t: u0*cos(t)/sqrt(f(u0*mp.sin(t))), [0, pi/2])
    defl = 2*I - pi
    print(f"light, {name}: deflection exact {mp.nstr(defl*AS, 12)} arcsec; 4M/b = {mp.nstr(4*MM/b*AS, 12)};"
          f" 4M/b + (15pi/4 - 4)(M/b)^2 = {mp.nstr((4*MM/b + (15*pi/4 - 4)*(MM/b)**2)*AS, 12)}")
print("   measured: (1 + gamma)/2 times 1.7512 arcsec, gamma = 0.9998 +- 0.0003 (Fomalont et al. 2009, VLBA)")

# light deflection as an elliptic logarithm, M = 1, b whole
print("light, M = 1: the deflection as a sum of elliptic logarithms on eta^2 = X^3 - X^2 + 4/b^2 (X = 2u, eta = 2Y)")
pari.set_real_precision(40)
for bb in [6, 7, 10, 20, 100]:
    b = mpf(bb)
    f = lambda u: 1/b**2 - u**2 + 2*u**3
    roots = sorted([mp.re(z) for z in mp.polyroots([2, -1, 0, 1/b**2], maxsteps=200, extraprec=200)])
    u0 = roots[1]*(1 - mpf(10)**-35)
    I = quad(lambda t: u0*cos(t)/sqrt(f(u0*mp.sin(t))), [0, pi/2])
    defl = 2*I - pi
    E = pari.ellinit(pari('[0, -1, 0, 0, 4/%d]' % (bb*bb)))
    zP = mpf(str(pari.real(pari.ellpointtoz(E, pari('[0, 2/%d]' % bb)))))
    w = mpf(str(pari.real(E.omega()[0])))
    # phi from u = 0 to the turning point: int dX/eta = 2 (z(T) - z(P)) where z is PARI's elliptic log (dX/(2 eta))
    h = pari.ellheight(E, pari('[0, 2/%d]' % bb))
    cand = {k: 2*(k*w/2 - zP) for k in (1, 2)}
    best = min(cand, key=lambda k: abs(2*cand[k] - pi - defl) if True else 0)
    print(f"   b = {bb:3}: deflection {mp.nstr(defl, 20)};  2 omega - 4 z(P) - pi = {mp.nstr(2*w - 4*zP - pi, 20)};"
          f"  height of P = {mp.nstr(mpf(str(h)), 8)}")
