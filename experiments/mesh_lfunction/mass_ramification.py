"""Mass as ramification: the numbers of the geometric D = sum e_i (d_i + A_i) in space on a wave k, with A_i = a times
the i-th group direction of SU(2), for the doublet and for the gluon, and Frobenius on them.

    doublet:  a +- k   and   -a +- sqrt(k^2 + (2a)^2)          gluon:  a +- k   and   (-a +- sqrt((2k +- a)^2 + 8 a^2))/2
A was chosen, not derived. The doublet is proved in lean/Ramification.lean.
Run:  python3 mass_ramification.py      (a few seconds)
"""
import warnings
from sympy import *
from sympy.physics.quantum import TensorProduct as T
warnings.filterwarnings('ignore')
a,l,k1,k2,k3,k=symbols('a l k1 k2 k3 k')
s=[Matrix([[0,1],[1,0]]),Matrix([[0,-I],[I,0]]),Matrix([[1,0],[0,-1]])]
L=[Matrix(3,3,lambda i,j:-I*LeviCivita(m,i,j)) for m in range(3)]      # the gluon's own colour directions
def K(ks,G):
    n=G[0].shape[0]
    return sum((T(s[i],ks[i]*eye(n)+a*G[i]) for i in range(3)),zeros(2*n))
def cp(M): return factor(expand((l*eye(M.shape[0])-M).det(method='berkowitz')))
for name,G in (('doublet',s),('gluon',L)):
    print(name,cp(K((0,0,k),G)))
    # direction independence at |k| = 3: (1,2,2) against (0,0,3)
    print('  same for k=(1,2,2) and (0,0,3):',expand(cp(K((1,2,2),G))-cp(K((0,0,3),G)))==0)
# light-like: A_i commuting numbers
c=symbols('c1:4'); M=sum((s[i]*(symbols('k1:4')[i]+c[i]) for i in range(3)),zeros(2)); print('commuting',factor(cp(M)))
# the double root
m=Matrix([[k,2*a],[2*a,-k]]); print('pair block squared',(m*m).applyfunc(expand))
# Frobenius: a=1; polynomial degrees modulo p
def deg(pol,p): return [(Poly(f,l).degree(),e) for f,e in factor_list(Poly(pol,l,modulus=p))[1]]
Q=lambda q:(l+1)**2-(q*q+4); G1=lambda q:l**2+l-q*q-q-2
for nm,F in (('doublet',Q),('gluon',G1)):
  for q in (0,1,2,3):
    d=discriminant(F(q),l); r=[]
    for p in primerange(3,60):
        dg=deg(expand(F(q)),p); kind='double' if any(e>1 for _,e in dg) else 'fixed' if len(dg)==2 else 'swapped'
        want='double' if d%p==0 else 'fixed' if pow(int(d),(p-1)//2,p)==1 else 'swapped'
        assert kind==want; r.append(f'{p}{kind[0]}')
    print(nm,'k =',q,'poly',expand(F(q)),'disc',d,factorint(d),' '.join(r))
