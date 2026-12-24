"""60-digit value of v = <sqrt(6+2r)> = -2 E_pi (per doubled cell) and integer-relation searches. ~2 min."""
from mpmath import *
mp.dps=70
def ag3(x):
    a,b=mpf(1),x
    while abs(a-b)>mpf(10)**(-68): a,b=(a+2*b)/3,cbrt(b*(a*a+a*b+b*b)/3)
    return a
def p3(r):
    s=r*r; x=3*cbrt((1-s)**2)/(3+s)
    return mpf(0) if x<mpf(10)**(-66) else 2*sqrt(3)/pi*r/(3+s)/ag3(x)
t0=asin(mpf(1)/3); R=lambda t:3*sin(t)
av=lambda F: quad(lambda t:p3(R(t))*3*cos(t)*F(R(t)),[0,t0/2,t0,(t0+pi/2)/2,pi/2])
v=av(lambda r:sqrt(6+2*r)); E0=av(lambda r:r)
print('v =',nstr(v,62)); print('E_pi = -v/2 =',nstr(-v/2,62)); print('E_pi - E_0 =',nstr(E0-v/2,62))
g1=cbrt(2)*gamma(mpf(1)/3)**6/pi**4; g2=cbrt(4)*gamma(mpf(2)/3)**6/pi**4
W6=sqrt(6)/(32*pi**3)*gamma(mpf(1)/24)*gamma(mpf(5)/24)*gamma(mpf(7)/24)*gamma(mpf(11)/24)
A2=gamma(mpf(1)/8)**2*gamma(mpf(3)/8)**2/pi**3
rt=[mpf(1),sqrt(2),sqrt(3),sqrt(6)]
tests={'Q(sqrt-3) Gamma':[v]+rt+[g1*s for s in rt]+[g2*s for s in rt],
 'Q(sqrt-6) Watson':[v]+rt+[W6*s for s in rt]+[s/(pi**2*W6) for s in rt],
 'Q(sqrt-2)':[v]+rt+[A2*s for s in rt]+[s/(pi**2*A2) for s in rt],
 'pi':[v]+rt+[s/pi for s in rt]+[s*pi for s in rt]}
for k,b in tests.items():
    print(k, pslq(b,maxcoeff=10**4,maxsteps=10**6,tol=mpf(10)**-58))
