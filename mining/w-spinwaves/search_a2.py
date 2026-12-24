"""Relations for a with L(f,3), L(f x chi12,3) (f=8.3.d.a) and boundary candidates, 110 digits. ~1 min."""
from mpmath import mp, mpf, sqrt, pi, gamma, pslq, log, catalan, nstr
mp.dps=310
v=dict(l.split() for l in open('tri_values.txt')); a=mpf(v['a'])
Lv={k:mpf(x) for k,x in (l.split() for l in open('lvals.txt'))}
A=gamma(mpf(1)/8)**2*gamma(mpf(3)/8)**2/pi**3
def run(name,basis,maxc=10**15):
    rel=pslq(basis,maxcoeff=maxc,maxsteps=10**6,tol=mpf(10)**(-290)); print(f'{name}: {rel}',flush=True)
for k in ('L1','L2','T1','T2'):
    run(f'{k} critical vs A',[Lv[k]]+[A*s for s in (1,sqrt(2),sqrt(3),sqrt(6))]+[A*pi*s for s in (1,sqrt(2),sqrt(3),sqrt(6))])
S=[1,sqrt(2),sqrt(3),sqrt(6)]
base=[a]+[A*s for s in S]+[s/(pi**2*A) for s in S]+[1]
for k in ('L3','T3'):
    for e in (1,2,3):
        run(f'a with {k}/pi^{e}',base+[Lv[k]*s/pi**e for s in S])
run('a with G/pi, log2/pi, sqrt-k/pi',base+[catalan/pi,log(2)/pi,1/pi,sqrt(2)/pi,sqrt(3)/pi,sqrt(6)/pi])
