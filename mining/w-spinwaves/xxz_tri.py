"""Triangular XXZ 120-degree order in LSWT: lost moment m(Delta) = <(cx+cy)/(4 sqrt(cx cy))> - 1/2,
cx=(9-P)/6 (in plane), cy=1+Delta(P-3)/3 (out of plane). Checks Delta=1 against seed m, Delta=0 against
the predicted W_sc formula (P1); counts chi((9-P)(cy)) for Delta=1/2 (P2). ~20 s."""
import numpy as np
from mpmath import mp, mpf, sqrt, cbrt, pi, asin, sin, cos, quad, nstr, gamma
from sympy import primerange
mp.dps=60; eps=mpf(10)**(-55)
def ag3(x):
    a,b=mpf(1),x
    while abs(a-b)>eps: a,b=(a+2*b)/3,cbrt(b*(a*a+a*b+b*b)/3)
    return a
def p3(r):
    s=r*r; x=3*cbrt((1-s)**2)/(3+s)
    return mpf(0) if x<eps else 2*sqrt(3)/pi*r/(3+s)/ag3(x)
t0=asin(mpf(1)/3)
def avP(g):  # <g(P)> with r=3 sin t; g given as function of (P, cos t) to keep sqrt(9-P)=3cos t exact
    return quad(lambda t: p3(3*sin(t))*3*cos(t)*g(9*sin(t)**2,cos(t)),[0,t0,pi/2])
def m(D):
    def g(P,ct):
        cx=(3*ct)**2/6; cy=1+D*(P-3)/3
        return (cx+cy)/(4*sqrt(cx*cy)) if cx*cy>0 else mpf(0)
    return avP(g)-mpf(1)/2
W=sqrt(6)*gamma(mpf(1)/24)*gamma(mpf(5)/24)*gamma(mpf(7)/24)*gamma(mpf(11)/24)/(32*pi**3)
m1=m(1); print('Delta=1 m =',nstr(m1,40))
m0=m(0); pred=sqrt(6)*mpf(19)/144*W+3*sqrt(6)/(8*pi**2*W)-mpf(1)/2
print('Delta=0 m =',nstr(m0,40),' predicted sqrt6*19/144 W + 3sqrt6/(8pi^2 W) - 1/2 :',nstr(pred,40),' diff',nstr(m0-pred,3))
print('Delta=1/2 m =',nstr(m(mpf(1)/2),30))
for D,name in ((mpf(1)/2,'1/2'),):
  out=[]
  for p in primerange(5,110):
    inv=np.array([0]+[pow(a,-1,p) for a in range(1,p)]); chi=np.array([0]+[1 if pow(a,(p-1)//2,p)==1 else -1 for a in range(1,p)])
    x=np.arange(1,p); X,Y=np.meshgrid(x,x); P=(1+X+Y)*(1+inv[X]+inv[Y])%p
    out.append((p,int(chi[((9-P)*(P+3))%p].sum())))
  print('Delta',name,'S(p) =',out)
