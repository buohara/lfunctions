# every constant on the cards of the README, taken again from D = sum e_i ^ (x_i - 1) + e_i . (1 - 1/x_i), with G and d as the inputs
# a finite translation x enters as x - 1; a continuous one in the limit of small x - 1, where a character k has -D^2 = k.k. About 5 seconds.
import itertools, numpy as np, mpmath as mp
from group_derivative import D
mp.mp.dps=20; r=np.random.default_rng(3); T=lambda a:a.conj().T; row=lambda n,what,got,ref,tol:print(f'{n:>2} {what:<62}{mp.nstr(got,12):>18}{mp.nstr(ref,12):>18}  {abs(got-ref)<=tol*max(1,abs(ref))}')
def least(M): return np.linalg.eigvalsh(M)[0]
def heis(q): return [np.diag(np.exp(2j*np.pi*np.arange(q)/q)),np.roll(np.eye(q),1,0).astype(complex)]
def sums(X): return sum(x+T(x) for x in X)
# letters: the products e_i.e_j of the d letters, and the d elements they belong to, in whole coordinates
SQ=(np.eye(2),[(1,0),(0,1)]); TRI=(np.array([[2,-1],[-1,2.]]),[(1,0),(1,1)])
v=np.array([(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)])
SC=(np.eye(3),[(1,0,0),(0,1,0),(0,0,1)]); BCC=(np.array([[2,-1,0],[-1,2,-1],[0,-1,2.]]),[v[0],v[0]+v[1],v[0]+v[1]+v[2]]); FCC=(np.array([[3,-1,-1],[-1,3,-1],[-1,-1,3.]]),[(1,1,0),(1,0,1),(0,1,1)])
def minus_d2(L,k):
    g,E=L; z=[1-np.exp(1j*np.tensordot(np.array(e,float),k,1)) for e in E]; return sum(g[i,j]*z[i]*z[j].conj() for i in range(len(E)) for j in range(len(E))).real
def around(L,k):
    """the neighbours: G carries one shortest element to all of them"""
    return {2:{4:[(1,0),(0,1)],6:[(1,0),(0,1),(1,1)]},3:{6:SC[1],8:list(v),12:[p for p in itertools.product((1,0,-1),repeat=3) if sum(map(abs,p))==2 and next(c for c in p if c)>0]}}[len(L[1])][k]
def mean(f,d,N,P=2*np.pi): t=(np.arange(N)+.5)/N*P; return float(np.mean(f(np.array(np.meshgrid(*[t]*d,indexing='ij')))))
def rich(f,d,N,p,P=2*np.pi):
    a=[mean(f,d,N*2**i,P) for i in range(4 if d==2 else 3)]
    while len(a)>1: a=[(2**p*y-x)/(2**p-1) for x,y in zip(a,a[1:])]; p+=2
    return a[0]
def epstein(d,s,chi,shift=None,vol=1):
    """sum of chi(g)/|g|^2s over whole g not 0, by splitting the heat sum at t = 1; chi = +1, or (-1)^(sum of g)"""
    R=list(itertools.product(range(-7,8),repeat=d)); c={}; h={}
    for g in R:
        q=sum(a*a for a in g)
        if q and q<=49: c[q]=c.get(q,0)+(1 if chi==1 else (-1)**(sum(g)%2))
        q=sum((2*a+(chi==-1))**2 for a in g)
        if q and q<=196: h[q]=h.get(q,0)+1
    G=lambda a,x:mp.gammainc(a,x); S=sum(n*G(s,mp.pi*q)/(mp.pi*q)**s for q,n in c.items()); S+=sum(n*G(mp.mpf(d)/2-s,mp.pi*q/4)/(mp.pi*mp.mpf(q)/4)**(mp.mpf(d)/2-s) for q,n in h.items())
    return (S-1/mp.mpf(s)-(1/(mp.mpf(d)/2-s) if chi==1 else 0))*mp.pi**s/mp.gamma(s)
if __name__=='__main__':
    print('--- -D^2 from the letters equals (number of neighbours) - (their sum), and the condition that G keeps it')
    for name,L,n in (('square',SQ,4),('three turns',TRI,6),('simple cubic',SC,6),('body-centred',BCC,8),('face-centred',FCC,12)):
        ok=0; d=len(L[1])
        for _ in range(20):
            k=r.uniform(-np.pi,np.pi,d); X=[np.array([[np.exp(1j*np.dot(e,k))]]) for e in L[1]]; M=D(X,L[0]); s=n-2*sum(np.cos(np.dot(a,k)) for a in around(L,n)); ok+=np.allclose(-M@M,s*np.eye(2**d)) and np.isclose(minus_d2(L,k),s)
        print(f'   {name:<14}{ok} of 20; I^2 = {(-1)**(d*(d-1)//2)*np.linalg.det(L[0]):.0f}')
    print('--- card, value from D, recorded value')
    N=12; X=np.roll(np.eye(N),1,0); M=D([X],[[1]]); e=np.linalg.eigvalsh(-M@M)[::2]; row(1,'ring, N = 12: product of -D^2 over all but the trivial character',mp.mpf(np.prod(e[1:])),mp.mpf(N*N),1e-9)
    Q=400; R=range(-20,21); one=lambda m:{q:sum(1 for a in m if a==q) for q in set(m)}
    sq=one([a*a+b*b for a in range(1,21) for b in range(1,21)]); od={}
    for a in R:
        for b in R: od[a*a+b*b]=od.get(a*a+b*b,0)+(a*b!=0)
    row(2,'square drum: levels from the sign character of the mirrors, of 400',mp.mpf(sum(od.get(q,0)==4*sq.get(q,0) for q in range(1,Q+1))),mp.mpf(Q),0)
    t=mp.mpf('0.01'); drum=lambda f,A:sum(mp.exp(-t*f(a,b)) for a in range(1,90) for b in range(1,90)); th=lambda c:mp.jtheta(3,0,mp.exp(-t*c))
    row(2,'square drum: corners, t^0 part of the heat sum',drum(lambda a,b:a*a+b*b,0)-mp.pi/(4*t)+mp.sqrt(mp.pi/t)/2,mp.mpf(1)/4,1e-9)
    row(3,'triangular drum: corners',drum(lambda a,b:a*a+a*b+b*b,0)-mp.pi/(3*mp.sqrt(3)*t)+mp.sqrt(mp.pi/t)/2,mp.mpf(1)/3,1e-9)
    row(4,'heat in a ring: sum of 1/(-D^2) over k not 0',2*mp.nsum(lambda k:1/k**2,[1,mp.inf]),mp.pi**2/3,1e-12)
    row(5,'square crystal: coefficient of 1 in 1/(1 - D^2)',mp.mpf(mean(lambda k:1/(1+minus_d2(SQ,k)),2,200)),mp.mpf('0.254049840024'),1e-11)
    def field(k):
        A=[np.exp(1j*k[0])*heis(2)[0],np.exp(1j*k[1])*heis(2)[1]]; return np.linalg.inv(3*np.eye(2)-sums(A)).trace().real/2
    t2=(np.arange(80)+.5)/80*2*np.pi; row(6,'half a unit of field: coefficient of 1 in 1/(-1 - D.D)',mp.mpf(np.mean([field((a,b)) for a in t2 for b in t2])),mp.mpf('0.762149520073'),1e-11)
    P=lambda k:9-minus_d2(TRI,k); k=r.uniform(-3,3,(2,50)); w=2*np.pi/3
    print('   graphene: |1+x+y|^2 = 9 + D^2 on 50 characters',np.allclose(P(k),abs(1+np.exp(1j*k[0])+np.exp(-1j*k[1]))**2),'; 0 at x = y = omega:',abs(P(np.array([w,w])))<1e-12)
    row(7,'graphene: half the mean of ln(9 + D^2)',mp.quad(lambda a:mp.log(2*mp.cos(a/2)),[0,2*mp.pi/3])/mp.pi,3*mp.sqrt(3)*mp.nsum(lambda n:1/(3*n+1)**2-1/(3*n+2)**2,[0,mp.inf])/(4*mp.pi),1e-10)
    for q in (10,20,40): X=heis(q); M=D(X,np.eye(2)); s=least(4*np.eye(q)-sums(X)); u=least(-M@M); print(f'   x y = z y x, z of order {q}: least -D.D / angle of z = {s*q/2/np.pi:.4f}, least -D^2 / angle = {u*q/2/np.pi:.4f}')
    gauss=lambda f:mp.nsum(lambda a:0,[0,0])+sum(mp.exp(-mp.pi*f(a,b)) for a in range(-9,10) for b in range(-9,10))
    row(8,'vortex lattice, quarter turn: sum of exp(-pi |g|^2)',gauss(lambda a,b:a*a+b*b),mp.mpf('1.180340599016'),1e-11); row(8,'vortex lattice, three turns',gauss(lambda a,b:(a*a-a*b+b*b)*2/mp.sqrt(3)),mp.mpf('1.159595266964'),1e-11)
    half=mp.mpf(1)/2; row(9,'rock salt: -sum of the sign character / |g|',-epstein(3,half,-1),mp.mpf('1.747564594633'),1e-11)
    row(12,'checkerboard',epstein(2,half,-1),4*(mp.sqrt(2)-1)*mp.zeta(half)*(mp.zeta(half,mp.mpf(1)/4)-mp.zeta(half,mp.mpf(3)/4))/2,1e-10)
    row(13,'rock salt in four dimensions',-epstein(4,1,-1),4*mp.log(2),1e-10); row(16,'flow past spheres',-epstein(3,half,1),mp.mpf('2.837297479481'),1e-11)
    a=0; cc=0
    for g in itertools.product(range(-6,7),repeat=3):
        q=sum((mp.mpf(c)+half)**2 for c in g); cc+=mp.erfc(mp.sqrt(mp.pi*q))/mp.sqrt(q); q=sum(c*c for c in g)
        if q: cc-=mp.erfc(mp.sqrt(mp.pi*q))/mp.sqrt(q); cc+=mp.exp(-mp.pi*q)/(mp.pi*q)*((-1)**(sum(g)%2)-1)
    row(10,'caesium chloride: a half translation changes the sign',(cc+2)*mp.sqrt(3)/2,mp.mpf('1.762674773071'),1e-10)
    for name,L,E,ref in (('simple',SC,6,'1.516386059152'),('body-centred',BCC,8,'1.393203929686'),('face-centred',FCC,12,'1.344661183165')): row(11,f'{name} cubic: coefficient of 1 in {E}/(-D^2)',mp.mpf(rich(lambda k:E/minus_d2(L,k),3,40,1)),mp.mpf(ref),2e-6)
    res=lambda L,g,c:mp.mpf(rich(lambda k:c*(2-2*np.cos(g[0]*k[0]+g[1]*k[1]))/minus_d2(L,k),2,100,2))
    row(14,'resistance, square: x',res(SQ,(1,0),1),half,1e-7); row(14,'resistance, square: xy',res(SQ,(1,1),1),2/mp.pi,1e-7); row(14,'resistance, three turns: x',res(TRI,(1,0),1),mp.mpf(1)/3,1e-7); row(14,'resistance, three turns: x^2',res(TRI,(2,0),1),mp.mpf(8)/3-4*mp.sqrt(3)/mp.pi,1e-7)
    row(15,'ring with A = 1/5: sum of 1/(k + 1/5)^2',mp.zeta(2,mp.mpf(1)/5)+mp.zeta(2,mp.mpf(4)/5),mp.pi**2/mp.sin(mp.pi/5)**2,1e-12)
    for K,ref in ((20,99.82),(77,50.62),(300,25.07)): f=lambda o:sum((2*l+1)*mp.exp(-85.3*l*(l+1)/K) for l in range(o,60,2)); row(17,f'hydrogen at {K} K: share of even l, percent',100*f(0)/(f(0)+3*f(1)),mp.mpf(ref),.005/ref)
    G=[]
    for i,j in ((0,1),(0,2),(1,2)):
        A=np.zeros((3,3),complex); A[i,j]=A[j,i]=.5; B=np.zeros((3,3),complex); B[i,j]=-.5j; B[j,i]=.5j; G+=[A,B]
    G+=[np.diag([.5,-.5,0]).astype(complex),np.diag([1,1,-2.])/(2*3**.5)+0j]; ad=[np.array([[2*np.trace(c@(a@b-b@a)) for b in G] for c in G]) for a in G]; h=1e-4
    from scipy.linalg import expm
    J=[np.array([[0,1,0],[1,0,1],[0,1,0]])/2**.5+0j,np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]])/2**.5,np.diag([1.,0,-1])+0j]; S=sum((lambda y:y@T(y))(np.eye(3)-expm(1j*h*a)) for a in J)/h**2; row(17,'rotations, harmonics of degree 1: -D.D / (size)^2',mp.mpf(S.trace().real/3),mp.mpf(2),1e-6)
    for name,g8,ref in (('3',G,4/3),('8',ad,3.)): S=sum((lambda y:y@T(y))(np.eye(len(g8[0]))-expm(1j*h*a)) for a in g8)/h**2; row(18,f'SU(3), character of dimension {name}: -D.D / (size)^2',mp.mpf(S.trace().real/len(S)),mp.mpf(ref),1e-6)
