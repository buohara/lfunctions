"""Character sums S(p)=sum_{x,y in F_p^*} chi(P(9-P)), P=(1+x+y)(1+1/x+1/y), vs the CM form 8.3.d.a = eta(z)^2 eta(2z) eta(4z) eta(8z)^2. ~5 s."""
import numpy as np, cypari
from sympy import primerange
pari=cypari.pari
f=pari('mfcoefs(mffromlfun(lfunetaquo([1,2;2,1;4,1;8,2])),200)') if False else None
pari.set_series_precision(300); co=pari('Vec(eta(q)^2*eta(q^2)*eta(q^4)*eta(q^8)^2/q+O(q^300))')
c=[0]+[int(x) for x in co]   # c[n] = coefficient of q^n
for p in primerange(3,110):
    inv=np.array([0]+[pow(a,-1,p) for a in range(1,p)]); chi=np.array([0]+[1 if pow(a,(p-1)//2,p)==1 else -1 for a in range(1,p)])
    x=np.arange(1,p); X,Y=np.meshgrid(x,x); P=(1+X+Y)*(1+inv[X]+inv[Y])%p
    S=int(chi[P*(9-P)%p].sum()); leg=lambda a:(0 if a%p==0 else (1 if pow(a%p,(p-1)//2,p)==1 else -1))
    print(p,S,c[p], 'S-a_p=',S-c[p],'S+a_p=',S+c[p],' (-1/p)',leg(-1),'(2/p)',leg(2),'(-2/p)',leg(-2),'(3/p)',leg(3),'(-3/p)',leg(-3))
