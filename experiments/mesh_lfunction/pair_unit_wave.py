"""The first wave of the pair tied by its unit, and the gap in units of the scale.

The field K of the 12th roots of 1 has two sides (two complex places): z -> e^(2 pi i/12) and z -> e^(2 pi i 5/12).
A whole number x of K has a size at each, |x_1|^2 and |x_2|^2, with product |norm x|. The unit
u = (1 + sqrt 3)/(1 + i) has the sizes 2 + sqrt 3 and 2 - sqrt 3 (`pair_partition.py`), and the roots of 1 have
the size 1 at both.

The wave. A prime P of K with the number x is given the turn

    psi(P) = exp(-i a lam(P)),      lam(P) = (1/2) log(|x_1|^2 / |x_2|^2),

the size on one side against the size on the other. The number of P is fixed up to a unit, and
lam(u) = log(2 + sqrt 3) = R, so the turn depends on P alone exactly when

    a R = 2 pi k,   k whole:      frequency x scale = 2 pi k.

The class at p holds the turns of the primes of K over p: four numbers per prime. The label at the real prime is
(a/2, -a/2) on the two sides, and D^2 = 1/4 + a^2/4 = 1/4 + pi^2 k^2 / R^2.

Checks:
 1. The class at p is made of turns at every prime.
 2. The mirror symmetry of the product, by conductor, at k = 1, 2, 3 and with the frequency moved off its
    fixed value (1.1 a), where psi depends on the choice of the number of each prime.
 3. The same wave over Q(sqrt 3), with two numbers per prime: psi is read through the norm from K to Q(sqrt 3),
    chi(y) = |y_1 / y_2|^(i a/2), and its product has the mirror symmetry at the conductor 12.
 4. The sum S(X) = sum a_n exp(-n/X) at k = 1 and at 1.1 a.

Sign and limit: at a = 0 every psi is 1 and the product is the zeta function of K. By hand at p = 13, which
splits in four: over Q(sqrt 3), 13 = (4 + sqrt 3)(4 - sqrt 3), and lam = (1/2) log((4 + sqrt 3)/(4 - sqrt 3))
= 0.4636; the four primes of K over 13 have lam = +-0.4636 in two pairs.

The entries over K are built at 115 digits and the mirror symmetry is tested at 38 digits (126 bits); over
Q(sqrt 3) both are at 77 digits.
"""
import json
import math
import os

import numpy as np

import cypari

pari = cypari.pari
pari.allocatemem(4 * 10**9)
M = 30000
OUT = {}
ERR = set()
pari("default(realprecision,77)")
pari("K=bnfinit(polcyclo(12,y)); z1=exp(2*Pi*I/12); z2=exp(2*Pi*I*5/12); R=K.reg")
R = float(pari("R"))
OUT["scale"] = dict(R=round(R, 12), log_2_plus_sqrt3=round(math.log(2 + math.sqrt(3)), 12))
pari("lam(P)=my(x=lift(nfbasistoalg(K,bnfisprincipal(K,P)[2])));"
     "log(norml2([real(subst(x,y,z1)),imag(subst(x,y,z1))])/norml2([real(subst(x,y,z2)),imag(subst(x,y,z2))]))/2")
pari("fac(p,a)=my(P=idealprimedec(K,p),F=1);for(i=1,#P,F*=(1-'X^P[i].f*exp(-I*a*lam(P[i]))));F")
OUT["by_hand_p_13"] = [round(float(x), 6) for x in pari("my(P=idealprimedec(K,13));vector(#P,i,lam(P[i]))")]
OUT["unit"] = dict(lam_of_unit=round(abs(float(pari(
    "my(u=lift(Mod((1+y+y^-1)/(1+y^3),K.pol)));log(norml2([real(subst(u,y,z1)),imag(subst(u,y,z1))])/"
    "norml2([real(subst(u,y,z2)),imag(subst(u,y,z2))]))/2"))), 12))

# the same over F = Q(sqrt 3): chi(y) = |y_1/y_2|^(i a/2)
pari("F=bnfinit(y^2-3); s3=sqrt(3)")
pari("lamF(P)=my(x=lift(nfbasistoalg(F,bnfisprincipal(F,P)[2])));log(abs(subst(x,y,s3)/subst(x,y,-s3)))")
pari("facF(p,a)=my(P=idealprimedec(F,p),G=1);for(i=1,#P,G*=(1-'X^P[i].f*exp(-I*a/2*lamF(P[i]))));G")


def mirror(expr_a, conds, vgas, fac, build=77, test=77, m=M):
    pari(f"default(realprecision,{build}); aa={expr_a}; an=real(direuler(p=2,{m},1/{fac}(p,aa)))")
    pari(f"default(realprecision,{test})")
    best = {}
    for c in conds:
        b = 0
        for vga in vgas:
            try:
                b = min(b, int(pari(f"lfuncheckfeq(lfuncreate([an,0,{vga},1,{c},0]))")))
            except Exception as err:
                ERR.add(str(err)[:100])
        best[c] = -b
    pari("default(realprecision,77)")
    return best


V4 = ["[aa/2*I,aa/2*I+1,-aa/2*I,-aa/2*I+1]"]
V2 = ["[aa/2*I,-aa/2*I]", "[aa/2*I+1,-aa/2*I+1]", "[aa/2*I,-aa/2*I+1]"]
rows = {}
for label, k in (("k = 1", "1"), ("k = 2", "2"), ("k = 3", "3"), ("frequency moved off, 1.1 a", "11/10")):
    a = 2 * math.pi * float(eval(k)) / R
    row = dict(a=round(a, 6), frequency_times_scale=round(a * R, 6), D2=round(0.25 + a * a / 4, 4),
               mirror_symmetry_bits_K=mirror(f"2*Pi*({k})/R", (36, 72, 144, 288, 432), V4, "fac", 115, 38, 60000),
               mirror_symmetry_bits_Q_sqrt3=mirror(f"2*Pi*({k})/R", (3, 4, 12, 36, 48), V2, "facF"))
    # turns
    ok = tot = 0
    pari(f"aa=2*Pi*({k})/R")
    t = pari("my(ok=0,tot=0,r);forprime(p=5,3000,r=polroots(fac(p,aa));tot++;"
             "if(vecmax(abs(apply(w->abs(w)-1,r)))<1e-30,ok++));[ok,tot]")
    row["turn_at_primes_below_3000"] = [int(t[0]), int(t[1])]
    an = np.array([float(x) for x in pari(f"real(direuler(p=2,{M},1/fac(p,aa)))")])
    n = np.arange(1, len(an) + 1)
    row["S"] = [round(float(np.sum(an * np.exp(-n / X))), 4) for X in (200, 400, 800, 1600, 3200)]
    rows[label] = row
    print(label, row, flush=True)
OUT["waves"] = rows
OUT["gap_in_units_of_the_scale"] = dict(first_frequency=round(2 * math.pi / R, 9), times_scale=round(2 * math.pi, 9),
                                        simulations="6.28(4)[21]", D2_first=round(0.25 + math.pi**2 / R**2, 6))

OUT["errors"] = sorted(ERR)
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "pair_unit_wave.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    if k != "waves":
        print(k, v)
