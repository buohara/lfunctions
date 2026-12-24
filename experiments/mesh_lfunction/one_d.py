"""One D for a whole group W, built from W alone: D = sum e_a (X_a + S_a/3), one e for each direction of W, S_a = W acting on its own directions.
The metric is the one W makes from its double commutators (f_acd f_bcd = delta_ab).

part 'closed'     D^2 is one number on each character of SU(2), SU(3), SU(4), G2, equal to sum X^2 + dim W / 24.  Then only the directions of W outside a
                  subgroup G: the solutions of D psi = 0, and how many characters of G they form.
part 'stretch'    W = SO(n+1,1), n = 1 to 4, with explicit generators acting on polynomials in n variables with values in a character of the turns SO(n), and
                  the stretch acting as x.d + n/2 + i nu: D^2 = sum X^2 + (rho, rho) against (number of the turns) - nu^2.
Run:  python3 one_d.py closed; python3 one_d.py stretch      (a few seconds each)
"""
import itertools, sys
import numpy as np
import sympy as sp
from scipy.linalg import null_space

def gam(n):
    s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]).astype(complex)]; m=n//2; g=[]
    for k in range(m):
        for t in (0,1):
            M=np.eye(1)
            for j in range(m): M=np.kron(M,s[2] if j<k else s[t] if j==k else np.eye(2))
            g.append(M)
    if n%2:
        M=np.eye(1)
        for j in range(m): M=np.kron(M,s[2])
        g.append(M)
    return g
def norm(X,sub=0):   # orthonormalise hermitian matrices (first `sub` stay in the subgroup) and set the metric from the commutators
    Y=[]
    for x in X:
        for y in Y: x=x-np.trace(y@x).real*y
        Y.append(x/np.sqrt(np.trace(x@x).real))
    F=np.array([[[(-1j*np.trace((a@b-b@a)@c)).real for c in Y] for b in Y] for a in Y]); k=np.einsum('acd,bcd->ab',F,F)
    assert np.allclose(k,k[0,0]*np.eye(len(Y))); r=1/np.sqrt(k[0,0]); return [r*y for y in Y],F*r
def su(n,sub):  # generators with the U(n-1) block first
    X=[]
    for a,b in sorted(itertools.combinations(range(n),2),key=lambda p:p[1]==n-1):
        E=np.zeros((n,n),complex);E[a,b]=E[b,a]=1;H=np.zeros((n,n),complex);H[a,b]=-1j;H[b,a]=1j;X+=[E,H]
    D=[np.diag([1.]*k+[-k]+[0]*(n-k-1)).astype(complex) for k in range(1,n)]
    c=2*len(list(itertools.combinations(range(n-1),2))); return X[:c]+D+X[c:],c+n-1
def g2():
    ph=np.zeros((7,7,7))
    for t in ((0,1,2),(0,3,4),(0,6,5),(1,3,5),(1,4,6),(2,3,6),(2,5,4)):
        for p in itertools.permutations(range(3)): ph[t[p[0]],t[p[1]],t[p[2]]]=np.linalg.det(np.eye(3)[list(p)])
    so=[]
    for a,b in itertools.combinations(range(7),2): M=np.zeros((7,7));M[a,b]=1;M[b,a]=-1;so.append(M)
    act=lambda M:(np.einsum('ax,xbc->abc',M,ph)+np.einsum('bx,axc->abc',M,ph)+np.einsum('cx,abx->abc',M,ph)).ravel()
    N=null_space(np.array([act(M) for M in so]).T); gens=[sum(c*M for c,M in zip(v,so)) for v in N.T]
    K=null_space(np.array([g[:,0] for g in gens]).T)     # those fixing one direction: SU(3)
    sub=[sum(c*g for c,g in zip(v,gens)) for v in K.T]; return [1j*x for x in sub+gens],len(sub)
def clean(X,sub):
    Y=[]
    for x in X:
        for y in Y: x=x-np.trace(y@x).real/np.trace(y@y).real*y
        if np.linalg.norm(x)>1e-8: Y.append(x)
    return Y,sub
def reps(X,F):
    n=len(X);N=X[0].shape[0]; return {1:[np.zeros((1,1),complex)]*n,N:X,n:[-1j*F[a] for a in range(n)]}
def run(name,X,sub,pair):
    X,sub=clean(X,sub); X,F=norm(X); n=len(X); g=gam(n); I=np.eye(len(g[0]))
    S=[-.25j*sum(F[a,b,c]*g[b]@g[c] for b in range(n) for c in range(n) if abs(F[a,b,c])>1e-12) for a in range(n)]
    for d,R in reps(X,F).items():
        if d*len(I)>2000: continue
        D=sum(np.kron(R[a]+0,g[a]) for a in range(n))+np.kron(np.eye(d),sum(g[a]@S[a] for a in range(n))/3); D2=D@D
        cas=sum(r@r for r in R)[0,0].real
        print(name,'d =',d,' D^2 is one number:',np.allclose(D2,D2[0,0]*np.eye(len(D2))),round(D2[0,0].real,6),' sum X^2 + dim/24 =',round(cas+n/24,6))
    # directions outside G only
    P=range(sub,n); g=gam(n-sub); g={a:g[a-sub] for a in P}; I=np.eye(len(g[sub]))
    cub=sum((-1j/12*F[a,b,c])*g[a]@g[b]@g[c] for a in P for b in P for c in P if abs(F[a,b,c])>1e-12); cub=cub if not np.isscalar(cub) else 0*I
    H=[-.25j*sum((F[a,b,c]*g[b]@g[c] for b in P for c in P if abs(F[a,b,c])>1e-12),0*I) for a in range(sub)]
    for d,R in reps(X,F).items():
        D=sum(np.kron(R[a],g[a]) for a in P)+np.kron(np.eye(d),cub); w,v=np.linalg.eigh(D@D); K=v[:,w<1e-8]
        J=[K.conj().T@(np.kron(R[a],I)+np.kron(np.eye(d),H[a]))@K for a in range(sub)]; k=K.shape[1]
        L=np.vstack([np.kron(j,np.eye(k))-np.kron(np.eye(k),j.T) for j in J]) if k else np.zeros((1,1))
        com=k*k-np.linalg.matrix_rank(L,tol=1e-7) if k and k<40 else None
        print('   ',pair,'d =',d,' solutions',k,' characters of G among them',com,' least nonzero D^2',round(min(w[w>1e-8]),6) if (w>1e-8).any() else None)
def spin(n,kind):
    """Hermitian matrices S_ij of the turns of n directions: 'one', 'vector' or 'spinor'."""
    z={}
    for i,j in itertools.combinations(range(n),2):
        if kind=='one': m=sp.zeros(1,1)
        elif kind=='vector': m=sp.zeros(n,n); m[i,j]=-sp.I; m[j,i]=sp.I
        else:
            g=[sp.Matrix(np.round(a.real).astype(int))+sp.I*sp.Matrix(np.round(a.imag).astype(int)) for a in gam(n)]; m=-sp.I*sp.Rational(1,2)*g[i]*g[j]
        z[i,j]=m; z[j,i]=-m
    return z
def stretch(n,kind):
    x=sp.symbols(f'x0:{n}'); nu=sp.symbols('nu',real=True); w=sp.Rational(n,2)+sp.I*nu; S=spin(n,kind); N=S[0,1].shape[0] if n>1 else 1
    E=lambda f:sum((x[i]*f.diff(x[i]) for i in range(n)),sp.zeros(N,1))
    P=lambda i,f:-sp.I*f.diff(x[i])
    H=lambda f:-sp.I*(E(f)+w*f)
    J=lambda i,j,f:-sp.I*(x[i]*f.diff(x[j])-x[j]*f.diff(x[i]))+S[i,j]*f
    K=lambda i,f:-sp.I*(2*x[i]*(E(f)+w*f)-sum(y*y for y in x)*f.diff(x[i]))+2*sum((x[j]*S[i,j]*f for j in range(n) if j!=i),sp.zeros(N,1))
    rng=np.random.default_rng(1)
    f=sp.Matrix([sum(int(rng.integers(-3,4))*sp.prod(m) for m in itertools.combinations_with_replacement((1,)+x,2)) for _ in range(N)])
    z=lambda M:M.applyfunc(sp.expand)
    rel=z(K(0,P(0,f))-P(0,K(0,f))-2*sp.I*H(f))==sp.zeros(N,1) and z(H(P(0,f))-P(0,H(f))-sp.I*P(0,f))==sp.zeros(N,1)
    rel2=n==1 or z(K(0,P(1,f))-P(1,K(0,f))-2*sp.I*J(0,1,f))==sp.zeros(N,1)
    flat=n==1 or z(K(0,K(1,f))-K(1,K(0,f)))==sp.zeros(N,1)
    cas=sum((J(i,j,J(i,j,f)) for i,j in itertools.combinations(range(n),2)),sp.zeros(N,1))-H(H(f))
    cas=z(cas+sum((sp.Rational(1,2)*(P(i,K(i,f))+K(i,P(i,f))) for i in range(n)),sp.zeros(N,1)))
    l=next(i for i in range(N) if sp.expand(f[i])!=0); c=sp.factor(sp.cancel(cas[l]/sp.expand(f[l]))); ok=z(cas-c*f)==sp.zeros(N,1)
    r=[sp.Rational(n+2,2)-k for k in range(1,(n+2)//2+1)]; r2=sum(a*a for a in r)
    print(f'SO({n+1},1), turns SO({n}) as {kind}: relations {rel and rel2 and flat}, sum X^2 is one number {ok}, D^2 = {sp.expand(c+r2) if ok else None}')
if __name__=='__main__':
    part=sys.argv[1] if len(sys.argv)>1 else 'closed'
    if part=='closed':
        run('SU(2)',*su(2,1),'SU(2) > U(1)'); run('SU(3)',*su(3,1),'SU(3) > U(2)'); run('SU(4)',*su(4,1),'SU(4) > U(3)'); run('G2',*g2(),'G2 > SU(3)')
    if part=='stretch':
        for n in (1,2,3,4):
            for kind in ('one','vector','spinor') if n>1 else ('one',): stretch(n,kind)
