"""The wave of `cubic_field_wave.py` on four fields, and the label n modulo 3.

The field K = Q(theta), theta^3 = d, for d = 2, 3, 5, 6: class number 1, one real root and one complex pair, the
units +-eps^k. A prime P of K with the number x and the norm p^f is given the turn

    psi(P) = exp(-i a lam(P)),      lam(P) = (3/2) log|x_r| - (f/2) log p,

and the turn depends on P alone exactly when a (3/2) log eps = 2 pi n. With m = (1/2) log eps,

    a = 2 pi n / (3 m),      frequency x mass = a m = 2 pi n / 3,      D^2 = 1 + 3 a^2/4 = 1 + pi^2 n^2/(3 m^2).

Two questions.
 1. Is the wave of the cube root of 2 at D^2 = 8.2487 the lightest of its kind? D^2 - 1 falls as the unit grows.
 2. A guess named before the run: n modulo 3 is a charge of order 3 that shows in the conductor at the prime 3,
    with n = 3 the first wave of the vacuum's kind.

For each field and each n: the conductor at which the mirror symmetry of the product read by the three holds
(bits, entries built at 77 digits), the sign of the mirror symmetry, and at n = 1 the count of primes at which
the class is a turn of SU(3).

Sign and limit: at a = 0 every psi is 1. By hand for the sign on the cube root of 2: the prime over 3 has the
number 1 + theta, and (1 + theta)^3 = 3 eps, so lam = (1/2) log eps and psi = exp(-2 pi i n/3). On the cube root
of 3 the prime over 3 has the number theta, theta^3 = 3 with no unit, and psi = 1 for every n.
"""
import cmath
import json
import math
import os

import cypari

pari = cypari.pari
pari.allocatemem(4 * 10**9)
M = 30000
FIELDS = {2: (1, 2, 3, 4, 5, 6), 3: (1, 2, 3), 5: (1, 2, 3), 6: (1, 2, 3)}
OUT = {}
pari("default(realprecision,77)")
pari("fac(p,a)=my(c=kronecker(-3,p),P,F=1,x,lam);if(c==0,return(1));P=idealprimedec(K2,p);"
     "for(i=1,#P,x=abs(subst(lift(nfbasistoalg(K2,bnfisprincipal(K2,P[i])[2])),y,th));"
     "lam=3/2*log(x)-P[i].f/2*log(p);F*=(1-(c*'X)^P[i].f*exp(-I*a*lam)));F")
pari("turns(a,d,N)=my(ok=0,tot=0,F,r);forprime(p=2,N,if((3*d)%p==0,next);F=fac(p,a);tot++;"
     "r=polroots(F);if(poldegree(F)==3&&vecmax(abs(apply(z->abs(z)-1,r)))<1e-30"
     "&&abs(polcoeff(F,3)+1)<1e-30,ok++));[ok,tot]")
omega = cmath.exp(2j * math.pi / 3)

for d, ns in FIELDS.items():
    pari(f"K2=bnfinit(y^3-{d}); th={d}^(1/3); le=abs(log(abs(subst(lift(K2.fu[1]),y,th))))")
    le = float(pari("le"))
    m = le / 2
    disc = abs(int(pari("K2.disc")))
    conds = [disc // 3, disc, 3 * disc, 9 * disc, 27 * disc]
    rows = {}
    for n in ns:
        a = 4 * math.pi * n / (3 * le)
        pari(f"aa=4*Pi*({n})/(3*le); an=direuler(p=2,{M},1/fac(p,aa))")
        bits = {}
        for c in conds:
            b = 0
            for sg in (1, -1):
                for e in (0, 1):
                    vga = f"[({sg})*aa*I+{e},({-sg})*aa/2*I,({-sg})*aa/2*I+1]"
                    try:
                        v = int(pari(f"lfuncheckfeq(lfuncreate([an,1,{vga},1,{c},0]))"))
                    except Exception:
                        continue
                    if v < b:
                        b, shape = v, vga
            bits[c] = -b
        best = max(bits, key=bits.get)
        for sg in (1, -1):
            for e in (0, 1):
                vga = f"[({sg})*aa*I+{e},({-sg})*aa/2*I,({-sg})*aa/2*I+1]"
                try:
                    if -int(pari(f"lfuncheckfeq(lfuncreate([an,1,{vga},1,{best},0]))")) == bits[best]:
                        sign = complex(pari(f"lfunrootres(lfuncreate([an,1,{vga},1,{best},0]))[3]"))
                except Exception:
                    continue
        k = min(range(3), key=lambda j: abs(sign - omega**j))
        row = dict(a=round(a, 6), D2=round(1 + 0.75 * a * a, 4), frequency_times_mass=round(a * m, 5),
                   mirror_symmetry_bits_by_conductor=bits, conductor=best, conductor_over_discriminant=best // disc,
                   sign=[round(sign.real, 6), round(sign.imag, 6)], sign_is_omega_to_the=k)
        if n == 1:
            row["turn_of_su3"] = [int(x) for x in pari(f"turns(aa,{d},{M})")]
        rows[f"n = {n}"] = row
        print(d, n, row, flush=True)
    OUT[f"cube root of {d}"] = dict(class_number=int(pari("K2.no")), discriminant=-disc, log_eps=round(le, 9),
                                    m=round(m, 9), waves=rows)

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "cubic_field_floor.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
