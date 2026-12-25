"""Rows 26 and 27: the curves, their conductors, one L-value each against the README (PARI through cypari)."""
import cypari
from mpmath import mp, mpf, sqrt, pi, quad, inf
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..'))
pari = cypari.pari
pari.set_real_precision(40)
mp.dps = 30
out = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# ---- Row 26: the orbit between 13M and 5M ----
E = pari('ellinit(ellfromeqn(y^2 - (x-10)*(x-26)*(x-29)))')
Em = pari('ellminimalmodel(ellinit(ellfromeqn(y^2 - (x-10)*(x-26)*(x-29))))')
N = int(pari('ellglobalred')(E)[0])
say("row 26: (X-10)(X-26)(X-29): conductor", N, "minimal model", list(Em[:5]), "j =", E[12], "torsion", pari('elltors')(E)[0])
try:
    from route import identify
    lab = identify.curve([int(v) for v in Em[:5]], N)
    say("row 26: LMFDB:", lab)
except Exception as e:
    say("row 26: LMFDB lookup not made:", type(e).__name__)
L1 = mpf(str(pari('lfun')(E, 1)))
prec = 2 * sqrt(65) * L1 - 2 * pi
f = lambda X: 1 / sqrt((X - 10) * (X - 26) * (X - 29))
om = quad(f, [10, 26])
say("row 26: 2 sqrt65 L(E,1) - 2 pi =", mp.nstr(prec, 22), "; 2 sqrt65 * (period between turning points) - 2 pi =",
    mp.nstr(2 * sqrt(65) * om - 2 * pi, 22), "; L(E,1)/period =", mp.nstr(L1 / om, 15))
ap = [int(pari('ellap')(E, p)) for p in pari('primes')(25) if N % int(p)]
say("row 26: a_p at the good primes below 100:", ap)
say("row 26: j =", E[12], "; a CM j-invariant is a whole number, so no CM:", pari("denominator")(E[12]) != 1)

# ---- Row 27: Y^2 = Om u^3 + OL; over Q it is y^2 = x^3 + Om^2 OL (x = Om u, y = Om Y) ----
c36 = 0
conds = []
for n in range(1, 40):
    Om = pari(f'{n}/40'); OL = 1 - Om
    D = Om ** 2 * OL
    e = pari('ellinit')([0, 0, 0, 0, D])
    Nn = int(pari('ellglobalred')(e)[0])
    conds.append(Nn); c36 += (Nn == 36)
say("row 27: densities n/40, n = 1..39: conductor 36 at", c36, "of 39; conductors:", conds[:8], "...")
for Om in ('8/9', '1/2', '1/3'):
    Omp = pari(Om); D = Omp ** 2 * (1 - Omp)
    e = pari('ellinit')([0, 0, 0, 0, D])
    say(f"row 27: Om = {Om}: D = {D}, conductor", pari('ellglobalred')(e)[0], ", j =", e[12])
# a_p = 0 at p = 2 mod 3 for every twist
bad = 0; tried = 0
for n in range(1, 40):
    Om = pari(f'{n}/40'); e = pari('ellinit')([0, 0, 0, 0, Om ** 2 * (1 - Om)])
    Nn = int(pari('ellglobalred')(e)[0])
    for p in pari('primes')(30):
        p = int(p)
        if p % 3 == 2 and Nn % p:
            tried += 1; bad += int(pari('ellap')(e, p)) != 0
say("row 27: a_p = 0 at good p = 2 mod 3:", tried - bad, "of", tried)
# the constant, at Planck's density
e36 = pari('ellinit')([0, 0, 0, 0, 1])
L36 = mpf(str(pari('lfun')(e36, 1)))
for Om in (mpf('0.3153'), mpf(1) / 3, mpf('0.7')):
    OL = 1 - Om
    eta = quad(lambda u: 1 / sqrt(Om * u ** 3 + OL), [0, 1, inf])
    say(f"row 27: Om = {mp.nstr(Om, 6)}: integral of du/Y over (0, inf) = {mp.nstr(eta, 20)}; 4 L(36.a,1) Om^(-1/3) OL^(-1/6) = "
        f"{mp.nstr(4 * L36 * Om ** (-mpf(1) / 3) * OL ** (-mpf(1) / 6), 20)}")
# d spatial directions: Y^2 = Om u^d + OL
e4 = pari('ellinit')(pari('ellfromeqn(y^2 - (3*x^4 + 5))'))
say("row 27: d = 4, Y^2 = 3u^4 + 5: j =", e4[12], "(1728: CM by Z[i])")
say("row 27: d = 5, Y^2 = Om u^5 + OL: genus", pari('(poldegree(3*x^5+5)-1)\\2'), "(a curve of genus 2, with u -> zeta_5 u)")
open(__file__.replace('arith.py', 'arith.log'), 'w').write("\n".join(out) + "\n")
