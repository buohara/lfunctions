"""g-crystals, part 3: the weight-3 newforms with a quadratic character at levels 24, 16, 12, their L(1), against the three
Watson constants of row 14 (targets L = W pi/(3 sqrt6), W pi/8, W pi/(6 sqrt3)). Run: python3 forms.py (seconds)."""
from cypari import pari
pari.set_real_precision(30)
targets = {'simple': 0.64828022754172926874, 'body-centred': 0.54710990380661915970, 'face-centred': 0.40649093319976518948}
for N, D in ((24, -24), (24, -8), (24, -3), (24, -4), (16, -4), (16, -8), (12, -3), (12, -4)):
    mf = pari(f'mfinit([{N},3,{D}],0)')
    B = pari.mfeigenbasis(mf)
    for k, F in enumerate(B):
        Ls = pari(f'my(mf=mfinit([{N},3,{D}],0),F=mfeigenbasis(mf)[{k+1}],LL=lfunmf(mf,F)); if(#mfembed(F)>1 || type(LL)=="t_VEC" && type(LL[1])=="t_VEC" && #LL>0 && type(LL[1][1])=="t_VEC", vector(#LL,j,lfun(LL[j],1)), [lfun(LL,1)])')
        co = pari.mfcoefs(F, 12)
        hit = [name for name, t in targets.items() for L in Ls if abs(complex(L) - t) < 1e-15]
        print(f'level {N}, char kron({D},.), form {k+1}: a_1..a_12 = {list(co)[1:]}, L(1) = {[str(l)[:22] for l in Ls]}, matches {hit}')

# face-centred crystal at its edge: W = 12 <1/(12 - (ab + bc + ca))>, a = 2cos(alpha) and so on; the average over gamma is taken
# at its residue, 1/sqrt((12 - ab)^2 - 4(a + b)^2), and (12 - ab - 2a - 2b) = 16(1 - cos^2(alpha/2) cos^2(beta/2))
from mpmath import mp, quad, cos, sin, sqrt, pi, mpf
mp.dps = 20
def g(al, be):
    a, b = 2 * cos(al), 2 * cos(be)
    if (al == 0 and be == 0) or (al == pi and be == pi): return mpf(0)
    return 1 / sqrt(16 * (sin(al / 2) ** 2 + sin(be / 2) ** 2 - sin(al / 2) ** 2 * sin(be / 2) ** 2) * 16 * (cos(al / 2) ** 2 + cos(be / 2) ** 2 - cos(al / 2) ** 2 * cos(be / 2) ** 2))   # 12 - ab + 2a + 2b = 16(1 - sin^2 sin^2)
Wf = 12 * quad(g, [0, pi / 4, 3 * pi / 4, pi], [0, pi / 4, 3 * pi / 4, pi]) / pi ** 2
L12 = pari('my(mf=mfinit([12,3,-3],0)); lfun(lfunmf(mf,mfeigenbasis(mf)[1]),1)')
print('face-centred W(12) by integration', Wf, ' 6 sqrt3 L(12.3.c.a,1)/pi', 6 * sqrt(3) * mpf(str(L12)) / pi)
