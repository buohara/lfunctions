"""a against the weight-3 modular decomposition: cusp periods A, 1/(pi^2 A), constant 1, and Eisenstein values L(chi,2), chi odd, at 300 digits. ~2 min."""
from mpmath import mp, mpf, sqrt, pi, gamma, pslq, catalan, zeta, nstr, log
mp.dps=310
v=dict(l.split() for l in open('tri_values.txt')); a=mpf(v['a'])
A=gamma(mpf(1)/8)**2*gamma(mpf(3)/8)**2/pi**3
def L(chi,N,s=2): return sum(c*zeta(s,mpf(k)/N) for k,c in chi.items())/mpf(N)**s
Lm3=L({1:1,2:-1},3); Lm4=catalan; Lm8=L({1:1,3:1,5:-1,7:-1},8)
Lm24=L({k:(1 if k in (1,5,7,11) else -1) for k in (1,5,7,11,13,17,19,23)},24)
# chi_-24: kronecker(-24,k): check
import cypari; pari=cypari.pari
assert all(int(pari(f'kronecker(-24,{k})'))==(1 if k in (1,5,7,11) else -1) for k in (1,5,7,11,13,17,19,23))
S=[1,sqrt(2),sqrt(3),sqrt(6)]
base=[a]+[A*s for s in S]+[s/(pi**2*A) for s in S]+[1]
E=[Lm4,sqrt(2)*Lm8,sqrt(3)*Lm3,sqrt(6)*Lm24]
def run(n,b):
    print(n,pslq(b,maxcoeff=10**15,maxsteps=2*10**6,tol=mpf(10)**(-290)),flush=True)
run('Eis/pi^2',base+[e/pi**2 for e in E])
run('Eis/pi',base+[e/pi for e in E])
run('Eis/pi^2 + sqrt k/pi',base+[e/pi**2 for e in E]+[s/pi for s in S])
run('Eis/pi + logs/pi',base+[e/pi for e in E]+[log(2)/pi,log(3)/pi,sqrt(2)*log(1+sqrt(2))/pi,sqrt(3)*log(2+sqrt(3))/pi])
