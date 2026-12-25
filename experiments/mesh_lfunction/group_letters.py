# the letters e and the volume element I as differences of group elements, in whole-number arithmetic
# group: words in g1..gd with gi^2 = 1 and gj gi = z gi gj, z^2 = 1, z commuting with everything. An element is (sign exponent of z, set of letters).
from fractions import Fraction as F
from itertools import product
import numpy as np
def mul(a,b):
    s=(a[0]+b[0])%2; A=list(a[1])
    for i in b[1]:
        s=(s+sum(1 for j in A if j>i))%2                 # move gi to the left past the larger letters
        A=[j for j in A if j!=i] if i in A else sorted(A+[i])
    return (s,tuple(A))
def times(u,v):
    r={}
    for (a,p),(b,q) in product(u.items(),v.items()):
        c=mul(a,b); r[c]=r.get(c,0)+p*q
    return {k:x for k,x in r.items() if x}
scale=lambda u,c:{k:c*x for k,x in u.items()}
def letter(i): return {(0,(i,)):F(1,2),(1,(i,)):F(-1,2)}   # e = (g - h)/2 with h = z g
one={(0,()):F(1,2),(1,()):F(-1,2)}                         # what acts as 1 on the letters: (1 - z)/2
if __name__=='__main__':
    for d in range(1,6):
        e=[letter(i) for i in range(d)]; I=one
        for x in e: I=times(I,x)
        sq=all(times(x,x)==one for x in e); an=all(times(e[i],e[j])==scale(times(e[j],e[i]),-1) for i in range(d) for j in range(i))
        I2=times(I,I); s=1 if I2==one else -1 if I2==scale(one,-1) else None
        com=all(times(I,x)==times(x,I) for x in e)
        print(f'd={d}: {2**(d+1)} group elements, e^2=1 {sq}, order reversed gives -1 {an}, I^2={s}, I commutes with every e {com}')
    g=lambda i,s=0:(s,(i,)); four=times({g(0):1,g(0,1):-1},{g(1):1,g(1,1):-1}); print('(g1-h1)(g2-h2) =',four)
    # differences of translations, for a commutator z of order 3
    w=np.exp(2j*np.pi/3); x=np.diag([1,w,w*w]); y=np.roll(np.eye(3),1,0); o=np.eye(3); z=x@y@np.linalg.inv(x)@np.linalg.inv(y)
    print('(x-1)(y-1)-(y-1)(x-1) = (z-1)yx:',np.allclose((x-o)@(y-o)-(y-o)@(x-o),(z-o)@y@x))
    e1=np.array([[0,1],[1,0]]); e2=np.diag([1,-1]); k=np.kron; D=k(e1,x-o)+k(e2,y-o)
    print('D^2 = (x-1)^2+(y-1)^2+I(z-1)yx:',np.allclose(D@D,k(np.eye(2),(x-o)@(x-o)+(y-o)@(y-o))+k(e1@e2,(z-o)@y@x)))
