from mpmath import *
mp.dps=48
def ag3(x):
    a,b=mpf(1),x
    while abs(a-b)>mpf(10)**(-46): a,b=(a+2*b)/3,cbrt(b*(a*a+a*b+b*b)/3)
    return a
def p3(r):     # density of |1+x+y|
    s=r*r; x=3*cbrt((1-s)**2)/(3+s)
    return mpf(0) if x<mpf(10)**(-44) else 2*sqrt(3)/pi*r/(3+s)/ag3(x)
t0=asin(mpf(1)/3)
def av(F): return quad(F,[0,t0,pi/2])    # r = 3 sin t, dr = 3 cos t dt
R=lambda t:3*sin(t)
print('norm',nstr(av(lambda t:p3(R(t))*3*cos(t)),30))
hc=av(lambda t:3*p3(R(t))); he=av(lambda t:3*p3(R(t))*cos(t)**2)
a=av(lambda t:p3(R(t))*R(t)); b=av(lambda t:p3(R(t))/R(t) if R(t) else 2/(sqrt(3)*pi)); c=av(lambda t:p3(R(t))*R(t)*9*cos(t)**2)
tri=(sqrt(18)/12*(a+9*b)-1)/2; tw=c/sqrt(18)
print('honeycomb lost moment',nstr((hc-1)/2,30)); print('triangular lost moment',nstr(tri,30)); print('triangular mean w',nstr(tw,30),' honeycomb mean w',nstr(he,30))
W=mpf(1)/ (32*pi**3)*sqrt(6)*gamma(mpf(1)/24)*gamma(mpf(5)/24)*gamma(mpf(7)/24)*gamma(mpf(11)/24); print('Watson simple cubic',nstr(W,25),' honeycomb <1/w> - W =',nstr(hc-W,5))
A2=gamma(mpf(1)/8)**2*gamma(mpf(3)/8)**2/pi**3; 
A6=W
def look(name,v,A,tag):
    basis=[v]+[A*sqrt(m) for m in (1,2,3,6)]+[sqrt(m)/(pi**2*A) for m in (1,2,3,6)]
    rel=pslq(basis,maxcoeff=20000,maxsteps=200000,tol=mpf(10)**(-38)); print(f'{name:28s} in {tag}:',rel)
for n,v in (('tri <r/sqrt(9-r^2)>',a),('tri <1/(r sqrt(9-r^2))>',b),('tri mean w',tw*sqrt(18)),('honeycomb mean w',he)):
    look(n,v,A2,'Q(sqrt-2)'); look(n,v,A6,'Q(sqrt-6)')
