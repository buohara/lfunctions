"""Triangular antiferromagnet constants a=<r/sqrt(9-r^2)>, b=<1/(r sqrt(9-r^2))>, c=<sqrt(P(9-P))> at DPS digits.
r=|1+x+y| on the torus, density p3 of the three-step walk (cubic AGM). Writes tri_values.txt. Run time ~10 s at 250 digits."""
import sys
from mpmath import mp, mpf, sqrt, cbrt, pi, asin, sin, cos, quad, nstr, gamma
DPS=int(sys.argv[1]) if len(sys.argv)>1 else 250
mp.dps=DPS+20
eps=mpf(10)**(-(DPS+15))
def ag3(x):
    a,b=mpf(1),x
    while abs(a-b)>eps: a,b=(a+2*b)/3,cbrt(b*(a*a+a*b+b*b)/3)
    return a
def p3(r):
    s=r*r; x=3*cbrt((1-s)**2)/(3+s)
    return mpf(0) if x<eps else 2*sqrt(3)/pi*r/(3+s)/ag3(x)
t0=asin(mpf(1)/3)
def av(F): return quad(F,[0,t0,pi/2])
R=lambda t:3*sin(t)
a=av(lambda t:p3(R(t))*R(t))
b=av(lambda t:p3(R(t))/R(t) if R(t) else 2/(sqrt(3)*pi))
c=av(lambda t:p3(R(t))*R(t)*9*cos(t)**2)/3   # <r*sqrt(9-r^2)> = <sqrt(P(9-P))>
A=gamma(mpf(1)/8)**2*gamma(mpf(3)/8)**2/pi**3
mp.dps=DPS
print('b - sqrt3 A/48 =',nstr(b-sqrt(3)*A/48,5))
with open('tri_values.txt','w') as f:
    for n,v in (('a',a),('b',b),('c',c)): f.write(f'{n} {nstr(v,DPS)}\n')
print('a',nstr(a,40)); print('c',nstr(c,40))
