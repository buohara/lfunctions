# what I^2 = -1 forces on the letters, and the interior and exterior parts of D over group elements
# letters: gi^2 = 1 or z, gj gi = z gi gj, z^2 = 1, z commuting with everything; e = (g - z g)/2; whole-number arithmetic
from fractions import Fraction as F
from itertools import product
import numpy as np
def mul(a,b,neg):
    s=(a[0]+b[0])%2; A=list(a[1])
    for i in b[1]:
        s=(s+sum(1 for j in A if j>i))%2
        if i in A: A.remove(i); s=(s+(i in neg))%2          # gi gi = 1 or z
        else: A=sorted(A+[i])
    return (s,tuple(A))
def times(u,v,neg):
    r={}
    for (a,p),(b,q) in product(u.items(),v.items()):
        c=mul(a,b,neg); r[c]=r.get(c,0)+p*q
    return {k:x for k,x in r.items() if x}
one={(0,()):F(1,2),(1,()):F(-1,2)}; minus={k:-x for k,x in one.items()}
if __name__=='__main__':
    good=tot=0
    for d in range(1,6):
        ok=set()
        for signs in product((0,1),repeat=d):
            neg={i for i in range(d) if signs[i]}; I=one
            for i in range(d): I=times(I,{(0,(i,)):F(1,2),(1,(i,)):F(-1,2)},neg)
            I2=times(I,I,neg); m=len(neg); tot+=1; good+=(I2==minus)==((d*(d-1)//2+m)%2==1) and I2 in (one,minus)
            if I2==minus: ok.add((d-m,m))
        print(f'd={d}: I^2=-1 for (squares +1, squares -1) =',sorted(ok,reverse=True))
    print('rule "d(d-1)/2 + number of minus signs is odd":',good,'of',tot)
    # two letters at 120 degrees: e1^2 = e2^2 = 1, e1e2 + e2e1 = -1
    a=np.array([[0,1],[1,0.]]); b=np.diag([1,-1.]); o=np.eye(2); e1=a; e2=-a/2+np.sqrt(3)/2*b; w=e1@e2; I=(e1@e2-e2@e1)/2
    print('120 degrees: e1e2+e2e1=-1',np.allclose(e1@e2+e2@e1,-o),'; w=e1e2 has w^2+w+1=0',np.allclose(w@w+w+o,0),'; I=w+1/2',np.allclose(I,w+o/2),'; I^2=-3/4',np.allclose(I@I,-.75*o))
    # interior and exterior parts, with a commutator z of order 3 for the translations
    t=np.exp(2j*np.pi/3); x=np.diag([1,t,t*t]); y=np.roll(np.eye(3),1,0); n=np.eye(3); z=x@y@np.linalg.inv(x)@np.linalg.inv(y); k=np.kron; r=np.random.default_rng(0)
    u,v=r.normal(size=(2,3,3)); D=k(a,x-n)+k(b,y-n); J=a@b
    print('D(e1u+e2v) = interior + I exterior:',np.allclose(D@(k(a,u)+k(b,v)),k(o,(x-n)@u+(y-n)@v)+k(J,(x-n)@v-(y-n)@u)))
    print('exterior twice = (z-1)yx:',np.allclose((x-n)@((y-n)@u)-(y-n)@((x-n)@u),(z-n)@y@x@u))
