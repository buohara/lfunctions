"""sc collinear AFM: 3-fold w^2 = 36 - U^2, U = sum_i (x_i+1/x_i), x in (F_p^*)^3. S(p) = sum chi(36-U^2) by convolving
the distribution c(u) = #{x: x+1/x=u} three times. Compares with weight-4 newforms of level 2^a 3^b (P4). ~1 min."""
import numpy as np, cypari
from sympy import primerange
pari=cypari.pari; pari.allocatemem(800*10**6)
def S(p):
    leg=np.array([0]+[1 if pow(a,(p-1)//2,p)==1 else -1 for a in range(1,p)])
    u=np.arange(p); c=1+leg[(u*u-4)%p]          # x+1/x=u has 1+chi(u^2-4) solutions
    d=c.copy()
    for _ in range(2): d=np.array([np.dot(d,c[(U-u)%p]) for U in range(p)])
    return int(np.dot(d,leg[(36-u*u)%p]))
ps=list(primerange(5,140)); Sv={p:S(p) for p in ps}
print('S(p):',Sv)
forms={}
for N in (6,8,12,16,18,24,32,36,48,54,64,72,96,108,144):
    mf=pari(f'mfinit([{N},4],0)'); 
    if int(pari.mfdim(mf))==0: continue
    for F in pari.mfeigenbasis(mf):
        if int(pari('poldegree')(pari.mffields(mf)[0])) if False else True:
            co=pari.mfcoefs(F,max(ps))
            try: forms[(N,len(forms))]=[int(co[p]) for p in ps]
            except Exception: pass
lp=lambda a,p:0 if a%p==0 else (1 if pow(a%p,(p-1)//2,p)==1 else -1)
best=[]
for k,a in forms.items():
  for eps in (1,-1):
    for D in (1,-1,2,-2,3,-3,6,-6):
      r=[Sv[p]-eps*lp(D,p)*a[i] for i,p in enumerate(ps)]
      # residual should be p*(small character combo) + small: test r mod p small
      bad=sum(1 for i,p in enumerate(ps) if min(abs(r[i]-j*p) for j in range(-12,13))>12)
      best.append((bad,k,eps,D))
best.sort(); print('best matches (primes with residual not = j p + small):',best[:6],'of',len(ps))
