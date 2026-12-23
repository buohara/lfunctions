"""The waves of the pair as exponentials of three whole numbers, and the rule the unit sets on them.

The field K of the 12th roots of 1 has two sides, z -> e^(2 pi i/12) and z -> e^(2 pi i 5/12), and a number x has
log x_j = s_j + i th_j at each. K has three subfields of degree 2, and x has a norm down to each:

    y = x conj(x)   in Q(sqrt 3),     g = x s5(x)   in Q(i),     b = x s7(x)   in Q(w),

with s5: z -> z^5 (it keeps i) and s7: z -> z^7 (it keeps w). The three parts of the logarithm of x are

    stretch          s1 - s2    = (1/2) log(y_1 / y_2),
    turn of 4D       th1 + th2  = the angle of g,
    turn of colour   th1 - th2  = the angle of b,

and x^2 norm(x) = y g b.

The wave. A prime P with the number x is given

    wave(P) = exp(i (a (s1 - s2) + n1 th1 + n2 th2)),     n1 = 2 j4 + 3 j3,   n2 = 2 j4 - 3 j3,

so that j4 pairs with half the turn of 4D times 4 and j3 with half the turn of colour times 6. The number of P is
fixed up to a unit, and a unit is a gauge choice. The 12 roots of 1 are read as 1 exactly when n1 + 5 n2 is
divisible by 12, which is the form above with j4 and j3 whole. The unit u = (1 + sqrt 3)/(1 + i) has
u^2 = (2 + sqrt 3) i (-1): the stretch R = log(2 + sqrt 3), a quarter turn in Q(i) and a half turn in Q(w). The
wave reads exp(i pi (N + j4 + j3)) on u, with a R = pi N, so the rule is

    N + j4 + j3 even.

Checks:
 1. x^2 norm(x) = y g b on the unit, on i, on w and on the numbers of the primes of K over p < 300.
 2. Frobenius: the map z -> z^k keeps one of the three parts and flips the other two: k = 11 keeps the stretch,
    k = 5 the turn of 4D, k = 7 the turn of colour.
 3. The mirror symmetry of the product of the wave at the conductor 144, for 12 pairs (j4, j3) and 3 pairs of
    labels (n1, n2) that the roots of 1 do not allow, each at N = 0, 1, 2. The wave with no labels at N = 0 is
    the zeta function of K and is left out.

Sign and limit: at a = 0 and no labels every wave is 1 and the product is the zeta function of K. By hand on the
unit: u u-bar = (1 + sqrt 3)^2/2 = 2 + sqrt 3; u s5(u) = (1 + sqrt 3)(1 - sqrt 3)/(1 + i)^2 = -2/(2i) = i;
u s7(u) = (1 + sqrt 3)(1 - sqrt 3)/((1 + i)(1 - i)) = -1; and u^2 = (4 + 2 sqrt 3)/(2i) = -i (2 + sqrt 3).

The entries are built at 77 digits and the mirror symmetry is tested at 38 digits (126 bits).
"""
import json
import math
import os

import cypari

pari = cypari.pari
pari.allocatemem(4 * 10**9)
M = 40000
OUT = {}
pari("default(realprecision,77)")
pari("K=bnfinit(polcyclo(12,y)); z1=exp(2*Pi*I/12); z2=exp(2*Pi*I*5/12); R=K.reg")
R = float(pari("R"))
pari("gen(P)=lift(nfbasistoalg(K,bnfisprincipal(K,P)[2]))")
pari("g(x,k)=lift(Mod(subst(lift(x),y,y^k),K.pol))")
pari("uu=lift(Mod((1+y+y^-1)/(1+y^3),K.pol))")

# 1. the three norms and x^2 norm(x) = y g b
pari("prod3(x)=g(x^2*polresultant(x,K.pol)-g(x*g(x,11),1)*g(x*g(x,5),1)*g(x*g(x,7),1),1)")
pari("parts(x)=my(x1=subst(x,y,z1),x2=subst(x,y,z2));[log(abs(x1))-log(abs(x2)),arg(x1)+arg(x2),arg(x1)-arg(x2)]")
pari("XS=List([uu,y^3,y^4]);forprime(p=2,300,my(P=idealprimedec(K,p));for(i=1,#P,listput(XS,gen(P[i]))))")
n_x = int(pari("#XS"))
OUT["factoring"] = dict(numbers=n_x, x2_norm_equals_y_g_b=int(pari("sum(i=1,#XS,prod3(XS[i])==0)")))
OUT["unit"] = dict(
    to_Q_sqrt3=str(pari("g(uu*g(uu,11),1)")), to_Q_i=str(pari("g(uu*g(uu,5),1)")),
    to_Q_w=str(pari("g(uu*g(uu,7),1)")),
    stretch_turn4D_turncolour=[round(float(v), 9) for v in pari("parts(uu)")], R=round(R, 9))
OUT["by_hand_p_13"] = dict(
    number=str(pari("gen(idealprimedec(K,13)[1])")),
    stretch_turn4D_turncolour=[round(float(v), 6) for v in pari("parts(gen(idealprimedec(K,13)[1]))")])

# 2. Frobenius keeps one part and flips two
pari("near(a,b)=my(d=(a-b)/(2*Pi));abs(d-round(d))<1e-40")
pari("keeps(x,k,sg)=my(a=parts(x),b=parts(g(x,k)));abs(b[1]-sg[1]*a[1])<1e-40&&near(b[2],sg[2]*a[2])&&near(b[3],sg[3]*a[3])")
OUT["frobenius"] = {
    "z -> z^11 keeps the stretch": [int(pari("sum(i=1,#XS,keeps(XS[i],11,[1,-1,-1]))")), n_x],
    "z -> z^5 keeps the turn of 4D": [int(pari("sum(i=1,#XS,keeps(XS[i],5,[-1,1,-1]))")), n_x],
    "z -> z^7 keeps the turn of colour": [int(pari("sum(i=1,#XS,keeps(XS[i],7,[-1,-1,1]))")), n_x]}
print(OUT, flush=True)

# 3. the waves
pari("wv(P,a,n1,n2)=my(x=gen(P),x1=subst(x,y,z1),x2=subst(x,y,z2));"
     "exp(I*(a*(log(abs(x1))-log(abs(x2)))+n1*arg(x1)+n2*arg(x2)))")
pari("fac(p,a,n1,n2)=my(P=idealprimedec(K,p),F=1);for(i=1,#P,F*=(1-'X^P[i].f*wv(P[i],a,n1,n2)));F")


def bits(n1, n2, mult):
    pari(f"default(realprecision,77); aa=Pi*({mult})/R; an=direuler(p=2,{M},1/fac(p,aa,{n1},{n2}))")
    pari("default(realprecision,38)")
    best = 0
    for sg in (1, -1):
        vga = (f"[{abs(n1)}/2+({sg})*aa/2*I,{abs(n1)}/2+({sg})*aa/2*I+1,"
               f"{abs(n2)}/2-({sg})*aa/2*I,{abs(n2)}/2-({sg})*aa/2*I+1]")
        best = min(best, int(pari(f"lfuncheckfeq(lfuncreate([an,1,{vga},1,144,0]))")))
    pari("default(realprecision,77)")
    return -best


ALLOWED = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (-1, 1), (1, -1), (2, -1), (2, 1), (3, 0), (3, -2)]
NOT_ALLOWED = [(1, 1), (2, -2), (3, 3)]
rows, ok, tot = [], 0, 0
for kind, pairs in (("allowed", ALLOWED), ("not allowed by the roots of 1", NOT_ALLOWED)):
    for pr in pairs:
        if kind == "allowed":
            j4, j3 = pr
            n1, n2 = 2 * j4 + 3 * j3, 2 * j4 - 3 * j3
        else:
            j4 = j3 = None
            n1, n2 = pr
        row = dict(kind=kind, j4=j4, j3=j3, n1=n1, n2=n2, n1_plus_5_n2=n1 + 5 * n2, bits={})
        for N in (0, 1, 2):
            if (n1, n2, N) == (0, 0, 0):
                continue
            b = bits(n1, n2, N)
            expect = kind == "allowed" and (N + j4 + j3) % 2 == 0
            row["bits"][f"N = {N}"] = b
            tot += 1
            ok += (b >= 100) if expect else (b <= 10)
        rows.append(row)
        print(row, flush=True)
OUT["waves"] = rows
OUT["rule_N_plus_j4_plus_j3_even"] = dict(cases_passed=ok, cases_tried=tot,
                                          floor_of_a_wave_with_one_odd_label=round(math.pi / R, 6))

here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "pair_wave_labels.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
print(OUT["rule_N_plus_j4_plus_j3_even"])
