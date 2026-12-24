# K3 surfaces w^2 = P(9-P), w^2 = 9-P, w^2=P on the torus, P=(1+x+y)(1+1/x+1/y): the character sums and the primes where they vanish
import numpy as np
from sympy import primerange
for name,F in (('triangular w^2=P(9-P)',lambda P:P*(9-P)),('honeycomb w^2=9-P',lambda P:9-P),('Kitaev w^2=P',lambda P:P)):
    o=[]
    for p in primerange(5,90):
        inv=np.array([0]+[pow(a,-1,p) for a in range(1,p)]); chi=np.array([0]+[1 if pow(a,(p-1)//2,p)==1 else -1 for a in range(1,p)])
        x=np.arange(1,p); X,Y=np.meshgrid(x,x); P=(1+X+Y)*(1+inv[X]+inv[Y])%p; o.append((p,int(chi[F(P)%p].sum())))
    print(name,o)
