"""Integer-relation searches for a=<r/sqrt(9-r^2)> at 300 digits, bases from the Hodge picture of w^2=P(9-P). ~1 min."""
from mpmath import mp, mpf, sqrt, pi, gamma, pslq, log, nstr, catalan, zeta, polylog, exp, mpc, im
mp.dps=300
v=dict(l.split() for l in open('tri_values.txt')); a=mpf(v['a']); c=mpf(v['c'])
A=gamma(mpf(1)/8)**2*gamma(mpf(3)/8)**2/pi**3
Om=2**(mpf(1)/3)*gamma(mpf(1)/3)**6/pi**4; Om2=2**(mpf(2)/3)*gamma(mpf(2)/3)**6/pi**4   # three-step walk periods
L3=im(polylog(2,exp(2j*pi/3)))  # Cl2(2pi/3) ~ L(chi_-3,2)
L8=sum(1 for _ in [])  # placeholder
def L(chi,s,N):  # Dirichlet L via Hurwitz
    from mpmath import zeta as hz
    return sum(chi.get(k,0)*hz(s,mpf(k)/N) for k in range(1,N))/mpf(N)**s
Lm8=L({1:1,3:1,5:-1,7:-1},2,8); Lm4=catalan; Lp8=L({1:1,3:-1,5:-1,7:1},2,8); Lm3=L({1:1,2:-1},2,3)
S=[sqrt(m) for m in (1,2,3,6)]
def run(name,basis,tol=250,maxc=10**12):
    mp.dps=300
    rel=pslq(basis,maxcoeff=maxc,maxsteps=10**6,tol=mpf(10)**(-tol))
    print(f'{name}: {rel}',flush=True)
run('A,1/pi^2A,1/pi,1 over Q(sqrt2,sqrt3)',[a]+[A*s for s in S]+[s/(pi**2*A) for s in S]+[s/pi for s in S]+S)
run('+ logs/pi',[a]+[A*s for s in S]+[s/(pi**2*A) for s in S]+[s/pi for s in S]+[1,log(2)/pi,log(3)/pi,sqrt(2)*log(1+sqrt(2))/pi,sqrt(3)*log(2+sqrt(3))/pi])
run('+ L(2)/pi^2 values',[a]+[A*s for s in S]+[s/(pi**2*A) for s in S]+[1,1/pi,sqrt(3)/pi,Lm3*sqrt(3)/pi**2,Lm4/pi**2,Lm8*sqrt(2)/pi**2,Lp8*sqrt(2)/pi**2])
run('three-step periods mixed',[a]+[A*s for s in S[:2]]+[s/(pi**2*A) for s in S[:2]]+[Om,Om2,Om*sqrt(3),Om2*sqrt(3),1,1/pi,sqrt(3)/pi])
