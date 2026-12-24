"""Point counts mod p of the pi-flux surface Z: s^4 - 6 s^2 + N(u,v) = 0, N = (1-u-v)(1-1/u-1/v), u,v in F_p^*,
and of its quotient Y: t^2 = 9 - N(u,v). Run time ~1 min for p < 400."""
import numpy as np, sys
from sympy import primerange
def chi_table(p):
    c=-np.ones(p,int); c[0]=0; c[(np.arange(1,p)**2)%p]=1; return c
def counts(p):
    c=chi_table(p); u=np.arange(1,p)[:,None]; v=np.arange(1,p)[None,:]
    inv=np.array([0]+[pow(int(a),p-2,p) for a in range(1,p)])
    N=((1-u-v)%p)*((1-inv[u]-inv[v])%p)%p
    d=(9-N)%p
    Y=int((1+c[d]).sum())                       # points of t^2 = 9-N
    sq=np.full(p,-1); sq[(np.arange(p)**2)%p]=np.arange(p)  # a square root of each square
    Z=0
    t=sq[d]; ok=t>=0
    w1=(3+t)%p; w2=(3-t)%p
    Zsum=np.where(d==0,1+c[w1], np.where(ok,(1+c[w1])+(1+c[w2]),0))
    return Y-(p-1)**2, int(Zsum.sum())-(p-1)**2
for p in primerange(5,int(sys.argv[1]) if len(sys.argv)>1 else 200):
    y,z=counts(p); print(p,p%3,p%4,' Y-(p-1)^2=',y,' Z-(p-1)^2=',z,'  z mod p',z%p)
