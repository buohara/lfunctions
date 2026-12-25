# D made of group elements x_i, with no A: where D^2 = 0 and so D^-1 = D/D^2 fails, on the characters of SU(2)
# -D.D = sum |1 - x_i|^2 = 2d - sum(x_i + 1/x_i); the whole -D^2 keeps every grade. All signs plus. Runs in under a minute on 7 processes.
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import itertools, numpy as np, mpmath as mp
from multiprocessing import Pool
from scipy.linalg import expm
from scipy.optimize import minimize
from group_derivative import D, parts
iv=np.linalg.inv; com=lambda a,b:a@b-b@a
Q={3:[(1,2,0,0),(1,0,2,0),(1,0,0,2)],4:[(2,1,1,1),(2,1,-1,-1),(2,-1,1,-1),(2,-1,-1,1)]}; prime={3:5,4:7}
PT={d:parts(np.eye(d)) for d in (3,4)}
def J(m):
    j=(m-1)/2; z=j-np.arange(m); up=np.diag(np.sqrt(j*(j+1)-z[1:]*(z[1:]+1)),1); return (up+up.T)/2,(up-up.T)/2j,np.diag(z)
def rep(q,m):
    """the character of dimension m of the quaternion q divided by its length"""
    q=np.array(q,float); q/=np.linalg.norm(q); s=np.linalg.norm(q[1:]); t=2*np.arctan2(s,q[0]); return expm(-1j*t*sum(a*b for a,b in zip(q[1:]/s,J(m))))
def turned(d,deg): h=np.radians(deg)/2; return [(np.cos(h),)+tuple(np.sin(h)*np.array(q[1:])/np.linalg.norm(q[1:])) for q in Q[d]]
def total(X,k=None):
    k=np.zeros(len(X)) if k is None else k; return sum(np.exp(1j*a)*x+np.exp(-1j*a)*x.conj().T for a,x in zip(k,X))
def dd(X,k=None): return 2*len(X)-np.linalg.eigvalsh(total(X,k))[-1]
def whole(X):
    d=len(X); W,C=PT[d]; n=np.eye(len(X[0])); c=-sum(np.kron(W[i]-C[i],n) for i in range(d)); T=[(np.kron(W[i],x),np.kron(C[i],x.conj().T)) for i,x in enumerate(X)]
    return lambda k:np.abs(np.linalg.eigvalsh(1j*(c+sum(np.exp(1j*a)*u-np.exp(-1j*a)*v for a,(u,v) in zip(k,T))))).min()**2
def least(f,d,r,near=np.pi,n=1500,keep=12):
    K=np.concatenate([r.uniform(-np.pi,np.pi,(n,d)),r.normal(size=(n,d))*near]); v=[f(k) for k in K]
    return min(minimize(f,K[i],method='Nelder-Mead',options=dict(maxiter=1200,xatol=1e-9,fatol=1e-13)).fun for i in np.argsort(v)[:keep])
def job(a):
    kind,d,m,s=a
    if kind=='sum': e=np.linalg.eigvalsh(total([rep(q,m) for q in Q[d]])); return a,(2*d-e[-1],abs(e).max())
    if kind=='still': return a,whole([rep(q,m) for q in Q[d]])(np.zeros(d))
    r=np.random.default_rng(100*m+int(s))
    if kind=='wave': X=[rep(q,m) for q in Q[d]]; return a,least(lambda k:dd(X,k),d,r,n=300)
    if kind=='full': return a,least(whole([rep(q,m) for q in Q[d]]),d,r,n=750)
    X=[rep(q,m) for q in turned(d,s)]; near=np.radians(s)*m/2; return a,(least(lambda k:dd(X,k),d,r,near,n=750),least(whole(X),d,r,near,n=750))
def identities():
    r=np.random.default_rng(1); d,n=4,5; o=np.eye(n); w=r.normal(size=(d,n,n))+1j*r.normal(size=(d,n,n)); P=[(a-a.conj().T)/4 for a in w]; x=[expm(p) for p in P]
    B=[s for k in range(d+1) for s in itertools.combinations(range(d),k)]; S=D(x,np.eye(d)); S=S@S; block=lambda i:S[i*n:(i+1)*n,:n]; pairs=list(itertools.combinations(range(d),2))
    print('D^2 on a scalar: grade 2 is [x_i,x_j] in',sum(np.allclose(block(B.index(p)),com(x[p[0]],x[p[1]])) for p in pairs),'of 6; grade 0 is -sum|1-x_i|^2:',np.allclose(block(0),-sum((o-y)@(o-y).conj().T for y in x)))
    print('xy - yx = (x-1)(y-1) - (y-1)(x-1):',np.allclose(com(x[0],x[1]),com(x[0]-o,x[1]-o)))
    left=lambda x,j:sum(2*x[j]-y@x[j]@iv(y)-iv(y)@x[j]@y for y in x)
    print('D on the field leaves sum_i (2x_j - x_i x_j/x_i - 1/x_i x_j x_i):',sum(np.allclose(left(x,j),sum(iv(y)@com(y,x[j])-com(y,x[j])@iv(y) for y in x)) for j in range(d)),'of 4')
    for d in (3,4):
        X=[rep(q,2) for q in Q[d]]; V=[y-np.trace(y)/2*np.eye(2) for y in X]; c=[(left(X,j)[abs(V[j])>.1]/V[j][abs(V[j])>.1]).real for j in range(d)]; print(f'd={d}: it is m^2 times the turning part of x_j, m^2 =',sorted({round(float(v),6) for q in c for v in q}))
    mp.mp.dps=20; T=4*mp.quad(lambda t:1/mp.sqrt(1+mp.sin(t)**2),[0,mp.pi/2]); import cypari; print("small differences, SU(2): f'' = -2f^3 has the period",mp.nstr(T,15),'/a, and 8 L(E,1) =',8*cypari.pari('lfun(ellinit([4,0]),1)'),'for y^2 = x^3 + 4x of conductor',cypari.pari('ellglobalred(ellinit([4,0]))[1]'))
if __name__=='__main__':
    identities(); angles=(126.87,90,60,30,15,5)
    jobs=[('full',d,m,s) for d,M in ((4,(4,3,2)),(3,(6,5,4,3,2))) for m in M for s in range(6)]+[('turn',d,m,a) for d in (4,3) for m in (3,2) for a in angles]+[('still',4,m,0) for m in range(30,1,-1)]+[('still',3,m,0) for m in range(60,1,-1)]+[('wave',d,m,0) for d in (3,4) for m in range(2,13)]+[('sum',d,m,0) for d in (3,4) for m in range(2,122)]
    with Pool(max(1,min(7,os.cpu_count()-1))) as p: R=dict(p.imap_unordered(job,jobs))
    pick=lambda k,d:{a[2]:v for a,v in R.items() if a[0]==k and a[1]==d}
    for d in (3,4):
        p=prime[d]; b=2*p**.5; t=pick('sum',d); low=min((v[0],m) for m,v in t.items()); bad=sorted(m for m,v in t.items() if v[1]>b+1e-9)
        print(f'--- d={d}, p={p}: elements with their inverses {2*d} = p + 1; least -D.D in dimensions 2..121: {low[0]:.5f} at {low[1]}; ramified value p+1-2sqrt p = {p+1-b:.5f}; |sum| <= 2sqrt p in {len(t)-len(bad)} of {len(t)}, not in {bad}')
        w=pick('wave',d); f=[(p**.5-1)**2*(1-1/m)/4 for m in w]; print('least -D.D over all k, dimensions 2..12:',round(min(w.values()),4),'; above (sqrt p - 1)^2 (1 - 1/m)/4 in',sum(v>=g for v,g in zip(w.values(),f)),'of',len(w))
        s=pick('still',d); print('whole -D^2 at k = 0, dimensions 2 to',max(s),': least',round(min(s.values()),4),'at',min(s,key=s.get))
        for m in sorted({a[2] for a in R if a[:2]==('full',d)}): v=[R[('full',d,m,s)] for s in range(6)]; print(f'whole -D^2 over all k, dimension {m}: least {min(v):.5f}, spread over 6 searches {max(v)-min(v):.0e}')
        for m in (2,3): print(f'dimension {m}, by turn t in degrees: (t, -D.D, -D.D/t^2, -D^2, -D^2/t^4)',[(a,)+tuple(float(f'{q:.4g}') for q in (u,u/np.radians(a)**2,v,v/np.radians(a)**4)) for a in angles for u,v in [R[('turn',d,m,a)]]])
    c=lambda N:min(sum(2-2*np.cos(n*t) for t in (2**.5,3**.5,5**.5)) for n in range(1,N+1)); print('--- three commuting turns: least over the characters 1..N:',[(N,round(float(c(N)),4)) for N in (10,100,1000,10000)])
    print('x = i, y = j: least -D.D by dimension:',[(m,round(abs(float(dd([rep((0,1,0,0),m),rep((0,0,1,0),m)]))),4)) for m in range(2,10)])
