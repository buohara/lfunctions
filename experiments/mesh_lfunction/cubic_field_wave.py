"""A wave of SU(3) tied across the primes: one number of the field of a cube root of 2, read at every prime.

The field K = Q(theta), theta^3 = 2, has three numbers per prime, whole numbers with unique factoring, and the
units +-eps^k with eps = 1 + theta + theta^2 = 1/(theta - 1). A whole number x of K has two sizes: |x_r| at the
real cube root and |x_c|^2 at the pair of complex ones, with |x_r| |x_c|^2 = |norm x|.

The turn. A prime P of K with the number x and norm p^f is given the turn

    psi(P) = exp(-i a lam(P)),      lam(P) = (3/2) log|x_r| - (f/2) log p,

which is the size at the real root against the size at the complex pair. The number x of P is fixed up to a
unit, and lam(eps) = (3/2) log eps, so psi depends on P alone exactly when

    a (3/2) log eps = 2 pi n,   n whole:        a = 4 pi n / (3 log eps) = 2 pi n / (3 m),

with m = (1/2) log eps = 0.67369 the smallest mass on the side of the classes (`class_field_omega.py`). The label
at the real prime is fixed by the unit. The class at p has the eigenvalues given by the primes of K over p, with
the sign chi_-3(p), which makes the product of the three eigenvalues 1:

    p splits in three      (psi(P1), psi(P2), psi(P3))
    p stays one prime      (1, omega, omega^2)
    p = P1 P2, f = 1, 2    chi_-3(p) (psi(P1), +-sqrt(psi(P2)))

The label at the real prime is (a, -a/2, -a/2), and D^2 = 1 + 3 a^2/4 = 1 + pi^2 n^2/(3 m^2).

Checks:
 1. The class is a turn of SU(3) at every prime but 2 and 3.
 2. The mirror symmetry of the product read by the three, by conductor, at n = 1 and 2, and with the label
    moved off its fixed value (1.1 a), where psi depends on the choice of the number of each prime.
 3. The sum S(X) = sum a_n exp(-n/X) at n = 1 and at 1.1 a.
 4. The eight: its reading |a_p|^2 - 1 against the entry of L(s, rho), the number of roots of x^3 = 2 modulo p
    less 1, at the primes that do not split in three.

Sign and limit: at a = 0 every psi is 1 and the product is that of the field K twisted by chi_-3. By hand at
p = 5: x = 1 + theta^2 has norm 1 + 4 = 5 and x_r = 2.5874, so lam = (3/2) log 2.5874 - (1/2) log 5 = 0.6213.
"""
import json
import math
import os
import sys

import numpy as np
from sympy import primerange

import cypari

pari = cypari.pari
pari.allocatemem(2 * 10**9)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 30000
OUT = {}
ERR = set()

theta = 2 ** (1 / 3)
log_eps = math.log(1 + theta + theta**2)
m = log_eps / 2
OUT["unit"] = dict(log_eps=round(log_eps, 9), m=round(m, 9))
pari("K=bnfinit(y^3-2)")
pari("dec(p)=my(P=idealprimedec(K,p));vector(#P,i,[P[i].f,P[i].e,"
     "abs(subst(lift(nfbasistoalg(K,bnfisprincipal(K,P[i])[2])),y,2^(1/3)))])")
primes = list(primerange(2, N + 1))
LAM = {}
for p in primes:
    LAM[p] = [(int(f), int(e), 1.5 * math.log(float(xr)) - 0.5 * int(f) * math.log(p)) for f, e, xr in pari(f"dec({p})")]
OUT["by_hand_p_5"] = [(f, round(l, 4)) for f, e, l in LAM[5]]
chi3 = lambda p: (0, 1, -1)[p % 3]


def factor(p, a):
    """The factor at p as the coefficients of prod (1 - (chi_-3(p) T)^f psi(P)), lowest first."""
    F = np.array([1.0 + 0j])
    c = chi3(p)
    if c == 0:
        return F
    for f, e, lam in LAM[p]:
        g = np.zeros(f + 1, dtype=complex)
        g[0], g[f] = 1, -(c**f) * np.exp(-1j * a * lam)
        F = np.convolve(F, g)
    return F


def coefficients(a, N):
    an = np.ones(N + 1, dtype=complex)
    for p in primes:
        F = factor(p, a)
        K = int(math.log(N) / math.log(p)) + 1
        h = [1.0 + 0j]
        for k in range(1, K + 1):
            h.append(-sum(F[j] * h[k - j] for j in range(1, min(k, len(F) - 1) + 1)))
        pk, k = p, 1
        while pk <= N:
            idx = np.arange(pk, N + 1, pk)
            idx = idx[(idx // pk) % p != 0]
            an[idx] *= h[k]
            pk *= p
            k += 1
    an[0] = 0
    return an


def turns(a):
    ok = tot = 0
    for p in primes:
        if p in (2, 3):
            continue
        F = factor(p, a)
        r = np.roots(F[::-1])
        ok += int(len(F) == 4 and bool(np.all(np.abs(np.abs(r) - 1) < 1e-8)) and abs(-F[3] - 1) < 1e-9)
        tot += 1
    return [ok, tot]


pari("default(realprecision,77)")
pari("K2=bnfinit(y^3-2); th=2^(1/3); le=log(1+th+th^2)")
pari("fac(p,a)=my(c=kronecker(-3,p),P,F=1,x,lam);if(c==0,return(1));P=idealprimedec(K2,p);"
     "for(i=1,#P,x=abs(subst(lift(nfbasistoalg(K2,bnfisprincipal(K2,P[i])[2])),y,th));"
     "lam=3/2*log(x)-P[i].f/2*log(p);F*=(1-(c*'X)^P[i].f*exp(-I*a*lam)));F")


def mirror(n, conds=(36, 108, 324, 972, 2916), M=20000):
    """Bits to which the mirror symmetry holds, with the entries built in PARI at 77 digits."""
    pari(f"aa=4*Pi*({n})/(3*le); an=direuler(p=2,{M},1/fac(p,aa))")
    best = {}
    for c in conds:
        b = 0
        for sg in (1, -1):
            for e in (0, 1):
                vga = f"[({sg})*aa*I+{e},({-sg})*aa/2*I,({-sg})*aa/2*I+1]"
                try:
                    b = min(b, int(pari(f"lfuncheckfeq(lfuncreate([an,1,{vga},1,{c},0]))")))
                except Exception as err:
                    ERR.add(str(err)[:120])
        best[c] = b
    return best


def settle(an, Xs):
    n = np.arange(len(an))
    return [round(abs(complex(np.sum(an * np.exp(-n / X)))), 4) for X in Xs]


Xs = [50, 100, 200, 400, 800, 1200]
OUT["X"] = Xs
rows = {}
for label, n in (("n = 1", 1), ("n = 2", 2), ("label moved off, 1.1 a", "11/10")):
    a = 4 * math.pi * float(eval(str(n))) / (3 * log_eps)
    an = coefficients(a, N)
    rows[label] = dict(a=round(a, 6), D2=round(1 + 0.75 * a * a, 4), turn_of_su3=turns(a),
                       mirror_symmetry_bits_by_conductor=mirror(n), S=settle(an, Xs))
    if n == 1:
        a1, an1 = a, an
OUT["waves"] = rows
OUT["D2_formula"] = dict(n1=round(1 + math.pi**2 / (3 * m * m), 4))

# 4. the eight against rho at the primes that do not split in three
ok = tot = 0
split_mean = []
for p in primes:
    if p in (2, 3):
        continue
    F = factor(p, a1)
    eight = abs(F[1]) ** 2 - 1
    roots = sum(1 for f, e, l in LAM[p] if f == 1)
    rho = roots - 1
    if roots < 3:
        ok += int(abs(eight - rho) < 1e-9)
        tot += 1
    else:
        split_mean.append(eight)
OUT["eight_is_rho_where_p_does_not_split_in_three"] = [ok, tot]
OUT["eight_at_split_primes"] = dict(primes=len(split_mean), mean=round(float(np.mean(split_mean)), 4), rho=2)

OUT["errors"] = sorted(ERR)
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "cubic_field_wave.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    if k == "waves":
        for kk, vv in v.items():
            print(kk, vv)
    else:
        print(k, v)
