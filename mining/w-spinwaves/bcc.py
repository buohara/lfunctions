"""bcc collinear AFM: <1/sqrt(1-g^2)>, g=cos a cos b cos c, = 4F3(1/2^4;1^3;1) = sum C(2n,n)^4/256^n.
Relations with L(8.4.a.a,s) = eta(2z)^4 eta(4z)^4, s=1..4, and pi powers (P3). ~30 s."""
from mpmath import mp, mpf, hyp3f2, hyper, pi, pslq, nstr, sqrt, gamma, zeta, catalan, log
import cypari
pari=cypari.pari; pari.allocatemem(800*10**6); pari.set_real_precision(130)
mp.dps=120
F=hyper([0.5,0.5,0.5,0.5],[1,1,1],1)
print('4F3 =',nstr(F,50),' bcc lost moment (F-1)/2 =',nstr((F-1)/2,30))
pari('L=lfunetaquo([2,4;4,4])'); print('feq',pari('lfuncheckfeq(L)'))
Lv={s:mpf(str(pari(f'lfun(L,{s})'))) for s in (1,2,3,4)}
for s in Lv: print('L',s,nstr(Lv[s],30))
for s in (1,2,3,4):
    print('s',s, pslq([F]+[Lv[s]/pi**j for j in range(0,5)]+[1],maxcoeff=10**8,maxsteps=10**6,tol=mpf(10)**(-100)))
