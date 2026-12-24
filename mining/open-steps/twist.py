"""Where the twist by chi_-4 of the square crystal comes from.

C_E: X + 1/X + Y + 1/Y = E, with the form w = dX / (X (Y - 1/Y)).
A wave that turns has |X| = 1, so X is a norm-1 element of Q(i): X = (1 + iu)/(1 - iu), u rational.
A wave that decays has X real.  Conjugation in Q(i) acts on a turning X as X -> 1/X.
  one of X, Y turns:  (X, Y) -> (1/X, Y) sends w to -w, so the curve is C_E twisted by chi_-4
  both turn:          (X, Y) -> (1/X, 1/Y) keeps w, so the L-function is that of C_E

PREDICTIONS, written before the run
 A  N(turn, decay) - c1 = -chi(p) a_p  and  N(turn, turn) - c2 = -a_p, c1 and c2 fixed by chi(p)
 B  outside the band, response R(E) = rational * real period of the twisted curve / pi
 C  inside the band, density of states rho(E) = rational * real period of C_E / pi^2,
    and the principal value of the response = rational * real period of the twist / pi (0 < E < 4)
 D  where the L-value is not 0 the periods may be replaced by L-values; where it is 0 (E = 3) they may not
"""
from collections import Counter, defaultdict
from fractions import Fraction
from mpmath import mp, mpf, ellipk, pi, sqrt, quad, cos, acos, nstr, identify
import cypari
pari = cypari.pari
pari.allocatemem(10**9)
mp.dps = 38
pari.set_real_precision(50)

def curve(E):  # Y^2 = X(X^2 + (E^2/4 - 2) X + 1), cleared of denominators
    return pari(f"ellinit(ellminimalmodel(ellinit([0,{E*E}-8,0,16,0])))")
def twist(C):
    return pari("(C)->ellinit(ellminimalmodel(ellinit(elltwist(C,-4))))")(C)
def chi(p): return 1 if p % 4 == 1 else -1
def split(p):                       # values of X + 1/X, X in F_p^*
    return Counter((x + pow(x, -1, p)) % p for x in range(1, p))
def turn(p):                        # values of X + 1/X = 2a, a^2 + b^2 = 1
    sq = Counter(b * b % p for b in range(p))
    return Counter({2*a % p: sq[(1 - a*a) % p] for a in range(p) if sq[(1 - a*a) % p]})
def count(A, B, E, p): return sum(n * B[(E - s) % p] for s, n in A.items())

primes = [int(p) for p in pari("primes([5,200])")]
S, T = {p: split(p) for p in primes}, {p: turn(p) for p in primes}
Es = [1, 2, 3] + list(range(5, 13))
rem1, rem2, tot = defaultdict(Counter), defaultdict(Counter), 0
for E in Es:
    C = curve(E)
    for p in primes:
        if E * (E*E - 16) % p == 0: continue
        a = int(pari.ellap(C, p)); tot += 1
        rem1[chi(p)][count(T[p], S[p], E, p) - p + chi(p) * a] += 1
        rem2[chi(p)][count(T[p], T[p], E, p) - p + a] += 1
print("A cases", tot, "| N(turn,decay) - p + chi a_p:", dict(rem1), "| N(turn,turn) - p + a_p:", dict(rem2))

def period(C):                      # full real period (both components)
    return mpf(str(pari("(C)->C.omega[1]*if(C.disc>0,2,1)")(C)).replace(" E", "e"))
def L1(C): return mpf(str(pari("(C)->localbitprec(200);lfun(C,1)")(C)).replace(" E", "e"))
def rat(x):
    f = Fraction(str(nstr(x, 30))).limit_denominator(400)
    return f if abs(x - mpf(f.numerator)/f.denominator) < mpf(10)**-24 else None
def direct(E):                      # Y integrated by hand; X over the circle
    f = lambda t: 1 / sqrt((E - 2*cos(t))**2 - 4)
    return quad(f, [0, pi/2, pi]) / pi
print("B outside: E, R, R by integral - R, R pi/period(twist), R 2pi/L(twist), L(twist)")
okB = nB = 0
for E in range(5, 41):
    R = 2 / (pi * E) * ellipk(mpf(16) / E**2)
    Ct = twist(curve(E)); r = rat(R * pi / period(Ct)); nB += 1; okB += r is not None
    if E <= 13:
        l = L1(Ct); print(E, nstr(R, 12), nstr(direct(E) - R, 3), r, rat(2*pi*R/l) if abs(l) > 1e-20 else "L=0", nstr(l, 8))
print("B passes", okB, "of", nB)
print("C inside: E, rho, rho pi^2/period(C), rho pi^2/L(C), PV, PV pi/period(twist), L(twist)")
for a in (1, 2, 3):
    rho = ellipk(1 - mpf(a*a)/16) / (2 * pi**2); pv = ellipk(mpf(a*a)/16) / (2 * pi)
    # direct: rho = (1/2pi^2) int over real characters of dt / |2 sin k_y| ; pv from the X where Y decays
    ta = acos(mpf(a - 2)/2)
    rd = quad(lambda t: 1/sqrt(4 - (a - 2*cos(t))**2), [0, ta/2, ta]) / pi**2
    pd = quad(lambda t: 1/sqrt((a - 2*cos(t))**2 - 4), [ta, (ta+pi)/2, pi]) / pi
    C = curve(a); Ct = twist(C); lt = L1(Ct)
    print(a, nstr(rho, 15), nstr(rd-rho, 3), rat(rho*pi**2/period(C)), rat(rho*pi**2/L1(C)),
          "|", nstr(pv, 15), nstr(pd-pv, 3), rat(pv*pi/period(Ct)), nstr(lt, 8), rat(2*pi*pv/lt) if abs(lt) > 1e-20 else "L=0")
