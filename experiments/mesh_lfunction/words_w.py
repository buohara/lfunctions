"""W built from G by words alone: one letter (g) for each element of G, the boundary (g)(h)(gh)^-1 of a pair, and the rule that boundaries commute with everything.

part 'left'    the closed words made of commutators, H_2(G) = closed / boundaries, from the integer boundary maps of small groups
part 'area'    two commuting steps x, y with x y = z y x: a closed path is z^(area it encloses, with sign)
part 'roots'   x y = w y x, w a primitive n-th root of 1, x^n = b, y^n = c: D = s x + t y has D^n = b s^n + c t^n, and x y^-1 multiplies D by w
part 'mass'    two space letters x, y and one letter for each direction of G: D^2 = s^2 + t^2 + (number of G), d^2/4 for SU(2) and q^2 for a circle
part 'any_a'   the same with A a random function of three variables that acts on the vector and on the letters of SU(2): the least D^2 against d^2/4, and constant A chosen
               for the lowest D^2, once acting on everything and once on the vector alone
Run:  python3 words_w.py      (a few seconds)
"""
import itertools
import numpy as np
from cypari import pari
from one_d import gam
from scipy.optimize import minimize

def h2(G,mul):
    n=len(G); ix={g:i for i,g in enumerate(G)}; m=[[ix[mul(a,b)] for b in G] for a in G]; R=range(n)
    d2=np.zeros((n,n*n),int); d3=np.zeros((n*n,n**3),int)
    for a,b in itertools.product(R,R): d2[b,a*n+b]+=1; d2[m[a][b],a*n+b]-=1; d2[a,a*n+b]+=1
    for a,b,c in itertools.product(R,R,R):
        k=(a*n+b)*n+c; d3[b*n+c,k]+=1; d3[m[a][b]*n+c,k]-=1; d3[a*n+m[b][c],k]+=1; d3[a*n+b,k]-=1
    assert not (d2@d3).any()
    d3=np.unique(d3,axis=1); el=[int(x) for x in pari.matrix(*d3.shape,d3.flatten().tolist()).matsnf()]; r=sum(x!=0 for x in el)
    return [0]*(n*n-np.linalg.matrix_rank(d2)-r)+sorted(x for x in el if x>1)

def left():
    add=lambda *q: (list(itertools.product(*map(range,q))),lambda a,b: tuple((x+y)%k for x,y,k in zip(a,b,q)))
    perm=(list(itertools.permutations(range(3))),lambda a,b: tuple(a[i] for i in b))
    for name,g in (('powers of one element, order 4',add(4)),('powers of one element, order 6',add(6)),('two commuting swaps',add(2,2)),('two commuting elements of order 3',add(3,3)),
                   ('three commuting swaps',add(2,2,2)),('permutations of 3 things',perm)): print(f'  {name:36s} orders of what survives: {h2(*g) or "nothing"}')

def area(N=1000):
    rng=np.random.default_rng(0); ok=0
    for _ in range(N):
        p=[(1,0)]*rng.integers(1,8)+[(0,1)]*rng.integers(1,8); p+=[(-a,-b) for a,b in p]; p=[p[i] for i in rng.permutation(len(p))]
        X=Y=Z=0; pts=[(0,0)]                      # the word is z^Z y^Y x^X, and x y = z y x
        for a,b in p: Z+=X*b; X+=a; Y+=b; pts.append((X,Y))
        A=sum(u[0]*v[1]-u[1]*v[0] for u,v in zip(pts,pts[1:])); ok+=(X,Y)==(0,0) and 2*Z==A
    print(f'  closed path = z^area: {ok} of {N} random closed paths')

def roots():
    rng=np.random.default_rng(1); ok=tot=0
    for n in range(2,9):
        w=np.exp(2j*np.pi/n)
        for _ in range(10):
            b,c,s,t=rng.normal(size=4)+1j*rng.normal(size=4); x=b**(1/n)*np.roll(np.eye(n),-1,0); y=c**(1/n)*np.diag(w**np.arange(n)); D=s*x+t*y; g=x@np.linalg.inv(y); I=np.eye(n)
            v=b*s**n+c*t**n; ev=np.linalg.eigvals(D)
            ok+=all((np.allclose(x@y,w*y@x),np.allclose(np.linalg.matrix_power(D,n),v*I),np.allclose(ev**n,v),np.allclose(g@D@np.linalg.inv(g),w*D),min(abs(ev[i]-ev[j]) for i in range(n) for j in range(i))>1e-6)); tot+=1
    print(f'  D^n = b s^n + c t^n, n different roots, multiplied by w under x y^-1: {ok} of {tot}, n = 2 to 8')

def su2(d):
    j=(d-1)/2; m=j-np.arange(d); P=np.diag(np.sqrt(j*(j+1)-m[1:]*(m[1:]+1)),1) if d>1 else np.zeros((1,1)); X=[(P+P.T)/2+0j,(P-P.T)/2j,np.diag(m)+0j]
    assert np.allclose(X[0]@X[1]-X[1]@X[0],1j*X[2]); return X

def mass():
    rng=np.random.default_rng(2); g=gam(6)[:5]; ok=tot=0
    for d in range(1,8):
        X=su2(d); I=np.eye(d)
        for _ in range(5):
            s,t=rng.normal(size=2); sp=s*np.kron(g[0],I)+t*np.kron(g[1],I); e=g[2:]
            two=sum(np.kron(a,A) for a,A in zip(e,X)); D=sp+two-.5j*np.kron(e[0]@e[1]@e[2],I)
            ok+=np.allclose(D@D,(s*s+t*t+d*d/4)*np.eye(8*d)); tot+=1
    print(f'  SU(2), space letters and its own: D^2 = s^2 + t^2 + d^2/4: {ok} of {tot}, d = 1 to 7')
    ok=sum(np.allclose((M:=s*g[0]+t*g[1]+q*g[2])@M,(s*s+t*t+q*q)*np.eye(8)) for q in range(5) for s,t in [rng.normal(size=2)]); print(f'  circle: D^2 = s^2 + t^2 + q^2: {ok} of 5, q = 0 to 4')

def any_a():
    rng=np.random.default_rng(0); g=gam(6); e=g[3:]; ok=tot=0; R=range(3)
    modes=list(itertools.product((-1,0,1),repeat=3)); ix={m:i for i,m in enumerate(modes)}; n=len(modes)
    turn=[-.5j*e[(a+1)%3]@e[(a+2)%3] for a in R]              # SU(2) on its own letters
    assert np.allclose(turn[0]@turn[1]-turn[1]@turn[0],1j*turn[2])
    for d in (1,2,3):
        X=su2(d); I=np.eye(d); M=sum(np.kron(a,A) for a,A in zip(e,X))-.5j*np.kron(e[0]@e[1]@e[2],I); N=len(M)
        dx=[np.kron(q,I) for q in g[:3]]; vec=[np.kron(np.eye(8),A) for A in X]; J=[v+np.kron(q,I) for v,q in zip(vec,turn)]
        if d<3:
            for amp in (.3,1,3,10):
                A={}
                for m in modes:                                 # A(x,y,z), real, waves up to 1 in each variable
                    if m not in A:
                        c=amp*(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))); o=tuple(-q for q in m); A[m]=c if m!=o else c.real+0j; A[o]=np.conj(A[m])
                k=rng.normal(size=3); S=np.zeros((n*N,n*N),complex)
                for p in modes:
                    for q in modes:
                        r=tuple(a-b for a,b in zip(p,q)); b=np.s_[ix[p]*N:(ix[p]+1)*N,ix[q]*N:(ix[q]+1)*N]
                        if p==q: S[b]+=sum((p[i]+k[i])*dx[i] for i in R)
                        if r in A: S[b]+=sum(A[r][i,a]*dx[i]@J[a] for i in R for a in R)
                G=np.kron(np.eye(n),M); ok+=np.allclose(S@G+G@S,0,atol=1e-9) and np.linalg.eigvalsh((S+G)@(S+G))[0]>=d*d/4-1e-9; tot+=1
        low=[]
        for Y in (J,vec):
            f=lambda v: np.abs(np.linalg.eigvalsh(M+sum(v[i]*dx[i] for i in R)+sum(v[3+3*i+a]*dx[i]@Y[a] for i in R for a in R))).min()**2
            low.append(min(minimize(f,rng.normal(size=12)*2,method='Nelder-Mead',options=dict(maxiter=1500)).fun for _ in range(4)))
        print(f'  d = {d}: d^2/4 = {d*d/4}, least D^2 found over constant A: {low[0]:.4f} with A on everything, {low[1]:.4f} with A on the vector alone')
    print(f'  A a random function of x, y, z: cross terms 0 and D^2 >= d^2/4 in {ok} of {tot}, d = 1 and 2')

if __name__=='__main__':
    for f in (left,area,roots,mass,any_a): print(f.__name__); f()
