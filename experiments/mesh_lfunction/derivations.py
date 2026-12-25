"""Checks for docs/DERIVATIONS.md. Standalone: numpy and mpmath only, nothing is read from this repository and no published value is an input.
Each line is one claim with the number it has in the document. "exact" means whole-number arithmetic in the group algebra, with D built from its definition
  D f = sum e_i ^ (x_i - 1) f + e_i . (1 - 1/x_i) f.
"two ways" means that the closed form and a separate sum or integral agree to the digits shown. "control" is a wrong statement that has to fail.
The exit code is the number of claims that failed.   python3 derivations.py [system numbers]
"python3 derivations.py break" runs eight copies with one ingredient changed in each. Every copy has to fail at the claims that use the ingredient."""
import sys, itertools, cmath
from fractions import Fraction as F
from math import comb
import numpy as np, mpmath as mp
mp.mp.dps=25; pi=mp.pi; bad=done=0; r=np.random.default_rng(0)
def say(tag,kind,what,ok):
    global bad,done; bad+=not ok; done+=1; print(f"{'PASS' if ok else 'FAIL'}  {tag:<6}{kind:<9} {what}")
def two(tag,what,a,b,digits=12): say(tag,'two ways',f'{what}: {mp.nstr(mp.mpf(a),digits)}',abs(a-b)<=mp.mpf(10)**-digits*max(1,abs(b)))
# ---------------------------------------------------------------- the group algebra: a dict from elements to numbers; a group is (one, product with a number, inverse)
class A:
    def __init__(s,G,c): s.G=G; s.c={k:v for k,v in c.items() if v!=0}
    def __add__(s,o):
        c=dict(s.c)
        for k,v in o.c.items(): c[k]=c.get(k,0)+v
        return A(s.G,c)
    def __mul__(s,o):
        if not isinstance(o,A): return A(s.G,{k:v*o for k,v in s.c.items()})
        c={}
        for a,u in s.c.items():
            for b,v in o.c.items(): z,k=s.G[1](a,b); c[k]=c.get(k,0)+z*u*v
        return A(s.G,c)
    def __sub__(s,o): return s+o*F(-1)
    def __eq__(s,o): return s.c==o.c
el=lambda G,k:A(G,{k:F(1)}); num=lambda G,z:A(G,{G[0]:F(z)})
def letters(g):
    """e_i ^ and e_i . on the 2^d products of d letters, from v v = number alone: e_i . e_j = g_ij"""
    d=len(g); B=[s for k in range(d+1) for s in itertools.combinations(range(d),k)]; ix={s:i for i,s in enumerate(B)}; W=[{} for _ in g]; C=[{} for _ in g]
    for i in range(d):
        for s in B:
            if i not in s: W[i][ix[tuple(sorted(s+(i,)))],ix[s]]=F((-1)**sum(j<i for j in s))
            for p,j in enumerate(s):
                if g[i][j]: C[i][ix[s[:p]+s[p+1:]],ix[s]]=F((-1)**p)*F(g[i][j])
    return len(B),W,C
def total(G,terms):
    M={}
    for L,a in terms:
        for k,v in L.items(): M[k]=M.get(k,A(G,{}))+a*v
    return {k:v for k,v in M.items() if v.c}
def mm(M,N):
    R={}
    for (i,j),a in M.items():
        for (k,l),b in N.items():
            if j==k: R[i,l]=R.get((i,l),A(a.G,{}))+a*b
    return {k:v for k,v in R.items() if v.c}
def D(G,xs,g): n,W,C=letters(g); o=el(G,G[0]); return n,total(G,[t for i,x in enumerate(xs) for t in ((W[i],el(G,x)-o),(C[i],o-el(G,G[2](x))))])
same=lambda M,N:M.keys()==N.keys() and all(M[k]==N[k] for k in M); times1=lambda n,a:{(i,i):a for i in range(n)} if a.c else {}
def Z(d): return (tuple([0]*d),lambda a,b:(1,tuple(p+q for p,q in zip(a,b))),lambda a:tuple(-p for p in a))
neg=lambda a:tuple(-p for p in a); sub=lambda a,b:tuple(p-q for p,q in zip(a,b)); can=lambda a:max(a,neg(a))
def det(g): return F(1) if not g else sum((-1)**j*g[0][j]*det([w[:j]+w[j+1:] for w in g[1:]]) for j in range(len(g)))
def orbit_square(G,S): return sum((el(G,s)+el(G,neg(s)) for s in S),num(G,-2*len(S)))      # minus the sum of |1-u|^2 over the orbit
def carriers(S):
    """all sets of d elements whose list {u, u/v} holds the orbit S exactly once; returns I^2 for each, with the products forced by the orbit"""
    d=len(S[0]); S={can(s) for s in S}; full=S|{neg(s) for s in S}; add=lambda a,b:tuple(p+q for p,q in zip(a,b)); L={frozenset([tuple([0]*d)])}
    for _ in range(d): L={f|{add(a,b)} for f in L for a in f for b in full if add(a,b) not in f}
    out=[]
    for f in L:
        u=[p for p in f if any(p)]; e=[can(sub(a,b)) for a,b in itertools.combinations(sorted(f),2)]
        if sorted(a for a in e if a in S)==sorted(S): out.append(int((-1)**(d*(d-1)//2)*det([[F(sum(q!=u[i] and can(sub(u[i],q)) in S for q in f)) if i==j else F(-(can(sub(u[i],u[j])) in S)) for j in range(d)] for i in range(d)])))
    return out
agm=mp.agm; inv_agm=lambda a,b:1/agm(a,b) if b else mp.mpf(0); mean=lambda f,a=0,b=2*pi:mp.quad(f,[a,b])/(b-a)
SQ=[(1,0),(0,1)]; TRI=[(1,0),(0,1),(1,1)]; v=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]; SC=[(1,0,0),(0,1,0),(0,0,1)]; FCC=[(1,1,0),(1,0,1),(0,1,1),(1,-1,0),(1,0,-1),(0,1,-1)]
gT=[[2,-1],[-1,2]]; one=lambda d:[[int(i==j) for j in range(d)] for i in range(d)]
def crystal(tag,xs,g,S,name): G=Z(len(g)); n,M=D(G,xs,g); say(tag,'exact',f'{name}: D^2 = -(sum of |1-u|^2 over the orbit) on all {n} grades',same(mm(M,M),times1(n,orbit_square(G,S))))
def split(d,s,chi,origin=1):
    """sum of chi(g)/|g|^2s over the whole g, g not 0, cut at t = 1 into elements and characters. chi = 1 or -1 (the sign of the sum of the coordinates)"""
    R=range(-6,7); a=b=mp.mpf(0); c={}; h={}
    for g in itertools.product(R,repeat=d):
        q=sum(x*x for x in g); c[q]=c.get(q,0)+(chi**(sum(g)%2) if chi<0 else 1); q=sum((2*x+(chi<0))**2 for x in g); h[q]=h.get(q,0)+1
    a=sum(m*mp.gammainc(s,pi*q)/(pi*q)**s for q,m in c.items() if 0<q<=36); u=mp.mpf(d)/2-s; b=sum(m*mp.gammainc(u,pi*q/4)/(pi*mp.mpf(q)/4)**u for q,m in h.items() if 0<q<=130)
    return (a+b-1/s-(1/u if chi>0 else 0))*pi**s/mp.gamma(s)
def quad_law(f,X):
    """normal order in the algebra of the generators: X_a X_b = X_b X_a + sum f[a,b,c] X_c. Elements: dict from sorted pairs, singles and () to numbers"""
    d=len(X); out={}
    def put(k,z): out[k]=out.get(k,0)+z
    for (a,b),z in f.items():
        if a<=b: put((a,b),z)
        else:
            put((b,a),z)
            for c in range(d):
                if X[a][b][c]: put((c,),z*X[a][b][c])
    return {k:z for k,z in out.items() if z}
def gammas(n):
    s1=np.array([[0,1],[1,0]],complex); s2=np.array([[0,-1j],[1j,0]]); s3=np.diag([1,-1]).astype(complex); E=[]
    for k in range(n//2):
        for s in (s1,s2):
            m=np.eye(1)
            for j in range(n//2): m=np.kron(m,s3 if j<k else s if j==k else np.eye(2))
            E.append(m)
    return E
# ---------------------------------------------------------------- the lemmas
def lemmas():
    G=Z(3); g=[[F(3),F(1),F(-2)],[F(1),F(5),F(1,2)],[F(-2),F(1,2),F(7)]]; xs=[(1,0,0),(0,1,0),(0,0,1)]; n,M=D(G,xs,g); o=num(G,1); s=A(G,{})
    for i in range(3):
        for j in range(3): s=s-(o-el(G,xs[i]))*(o-el(G,neg(xs[j])))*g[i][j]
    say('L1','exact','commuting translations, letters with any products: D^2 = -sum e_i.e_j (1-x_i)(1-1/x_j)',same(mm(M,M),times1(n,s)))
    H=((0,0,0),lambda p,q:(1,(p[0]+q[0],p[1]+q[1],p[2]+q[2]-p[1]*q[0])),lambda p:(-p[0],-p[1],-p[2]-p[0]*p[1])); x,y=(1,0,0),(0,1,0); n,M=D(H,[x,y],[[2,1],[1,3]]); _,W,C=letters([[2,1],[1,3]]); e=[el(H,x),el(H,y)]; f=[el(H,H[2](x)),el(H,H[2](y))]; o=num(H,1); g=[[2,1],[1,3]]
    mat=lambda P,Q:{(i,l):sum(P.get((i,k),0)*Q.get((k,l),0) for k in range(n)) for i in range(n) for l in range(n)}; com=lambda a,b:a*b-b*a; I1={(i,i):F(1) for i in range(n)}
    t=[(I1,(o-f[j])*(o-e[i])*F(-g[i][j])) for i in range(2) for j in range(2)]+[(mat(W[0],W[1]),com(e[0],e[1])),(mat(C[0],C[1]),com(f[0],f[1]))]+[(mat(W[i],C[j]),com(f[j],e[i])) for i in range(2) for j in range(2) if i!=j]
    say('L2','exact','x y = z y x with z free: D^2 = grade 0 part + four commutator terms',same(mm(M,M),total(H,t)))
    for nm,S,I2 in (('quarter turn',SQ,-1),('three turns',TRI,-3),('turns of the cube, edges',SC,-1),('turns of the cube, diagonals',v,-4),('turns of the cube, face diagonals',FCC,-16)): c=carriers(S); say('L3','exact',f'{nm}: {len(c)} sets of elements can carry the letters, and all give I^2 = {I2}',set(c)=={I2})
    G=Z(2); _,M=D(G,[(1,0),(1,1)],[[2,0],[0,2]]); say('L3','control','three turns with perpendicular letters is not kept by the turn',not same(mm(M,M),times1(4,orbit_square(G,TRI))))
    u=[(1,0),(0,1)]; say('L3','control','three turns, letters on x and y at 120 degrees: the list {x, y, x/y} does not hold the orbit',not set(TRI)<={can(a) for a in u+[sub(*u)]})
    for d,S in ((1,2),(2,2*pi),(3,4*pi),(4,2*pi**2)): two('L5',f'd = {d}: flux of v/|v|^{d} through the sphere, from the Gaussian integral',2*pi**(mp.mpf(d)/2)/mp.gamma(mp.mpf(d)/2),S)
# ---------------------------------------------------------------- the systems
def s1():
    ok=pr=sq=1
    for N in range(2,25):
        G=((0),lambda a,b,N=N:(1,(a+b)%N),lambda a,N=N:-a%N); K=A(G,{n:F(2*n-N+1,2*N) for n in range(N)}); P=A(G,{n:F(1,N) for n in range(N)}); x=el(G,1%N); o=num(G,1); n,M=D(G,[1%N],[[1]]); _,W,C=letters([[1]]); inv=total(G,[(C[0],K),(W[0],x*K)]); ok&=same(mm(M,inv),times1(2,o-P)) and sum(K.c.values())==0; q=A(G,{n:F(N*N-1,12*N)-F(n*(N-n),2*N) for n in range(N)}); sq&=same(mm(mm(M,M),times1(2,q*F(-1))),times1(2,o-P)) and sum(q.c.values())==0
        if N<9: L=[[F(2*(i==j)+1)-((i-j)%N==1%N)-((j-i)%N==1%N) for j in range(N)] for i in range(N)]; pr&=det(L)==N**3
    say('1.1','exact','ring, N = 2 to 24: D^-1 = e.K + e^xK with K = sum (n/N - (N-1)/2N) x^n, which is 0 on the character 1',ok); say('1.2','exact','ring: coefficient of x^n in 1/(-D^2) is (N^2-1)/12N - n(N-n)/2N',sq); say('1.3','exact','ring, N = 2 to 8: the product of -D^2 over the characters other than 1 is N^2',pr)
def torus(z,z0,images,per,t=.35):
    """sum over mirror images with signs of the inverse of -D^2 on the plane modulo the periods: characters for late times, elements for early times"""
    a,b=per; area=abs((mp.conj(a)*b).imag); A1=2*pi/area*b*mp.mpc(0,-1); A2=2*pi/area*a*mp.mpc(0,1); s=mp.mpf(0); R=range(-9,10); dot=lambda p,q:(mp.conj(p)*q).real
    for sg,im in images:
        w=z-im(z0)
        for m,n in itertools.product(R,R):
            k=m*A1+n*A2; q=abs(k)**2
            if m or n: s+=sg*mp.exp(-q*t)*mp.cos(dot(k,w))/q/area
            s+=sg*mp.e1(abs(w-m*a-n*b)**2/(4*t))/(4*pi)
    return s
def wp(z,a,b,der=0):
    q=mp.exp(2j*pi*b/a); w=mp.exp(2j*pi*z/a); s=mp.mpc(0)
    for n in range(-14,15): u=q**n*w; s+=(u*(1+u)/(1-u)**3 if der else u/(1-u)**2) if abs(u)<1e8 else ((1+1/u)*(1/u)/(1/u-1)**3 if der else (1/u)/(1/u-1)**2)
    return s
def s2():
    G=Z(2); crystal('2.1',SQ,one(2),SQ,'quarter turn'); c=mp.conj; a,b=2*pi,2j*pi
    for z,w in ((mp.mpc(1,.7),mp.mpc(2.2,1.9)),(mp.mpc(.4,2.8),mp.mpc(1.5,1.1))):
        two('2.2','square drum: (-D^2)^-1 = -(1/2pi) ln |(P(z)-P(w))/(P(z)-P(w*))|, against images',-mp.log(abs((wp(z,a,b)-wp(w,a,b))/(wp(z,a,b)-wp(c(w),a,b))))/(2*pi),torus(z,w,((1,lambda u:u),(-1,c),(-1,lambda u:-c(u)),(1,lambda u:-u)),(a,b)))
        two('2.3','   and against the sum over (m, n)',torus(z,w,((1,lambda u:u),(-1,c),(-1,lambda u:-c(u)),(1,lambda u:-u)),(a,b)),(lambda lo,hi:mp.nsum(lambda m:2/pi*mp.sin(m*z.real)*mp.sin(m*w.real)*mp.sinh(m*lo)*mp.sinh(m*(pi-hi))/(m*mp.sinh(m*pi)),[1,60]))(min(z.imag,w.imag),max(z.imag,w.imag)))
    say('2.4','two ways','the potential is 0 on the four walls',all(abs(abs((wp(z,a,b)-wp(w,a,b))/(wp(z,a,b)-wp(c(w),a,b)))-1)<1e-18 for z in (mp.mpc(1.3,0),mp.mpc(0,.8),mp.mpc(pi,.9),mp.mpc(2,pi))))
def s3():
    crystal('3.1',[(1,0),(1,1)],gT,TRI,'three turns'); c=mp.conj; om=mp.exp(2j*pi/3); a=1j*mp.sqrt(3); b=a*om; im=[(1,lambda u,k=k:u*om**k) for k in range(3)]+[(-1,lambda u,k=k:c(u)*om**k) for k in range(3)]; f=lambda z,w:abs((wp(z,a,b,1)-wp(w,a,b,1))/(wp(z,a,b,1)-wp(c(w),a,b,1)))
    for z,w in ((mp.mpc(.5,.3),mp.mpc(.62,.21)),(mp.mpc(.3,.2),mp.mpc(.55,.5))): two('3.2',"triangular drum: (-D^2)^-1 = -(1/2pi) ln |(P'(z)-P'(w))/(P'(z)-P'(w*))|, against images",-mp.log(f(z,w))/(2*pi),torus(z,w,im,(a,b),.03),11)
    say('3.3','two ways','the potential is 0 on the three walls',all(abs(f(z,mp.mpc(.4,.3))-1)<1e-18 for z in (mp.mpc(.37,0),.6*mp.exp(1j*pi/3),1-.3*mp.exp(-1j*pi/3))))
def s4():
    K=lambda t:mp.mpf(1)/2-t/(2*pi); ok=all(abs(mp.quad(lambda t:K(t)*mp.exp(-1j*k*t),[0,pi,2*pi])-1/mp.mpc(0,k))<1e-18 for k in range(1,8)); say('4.1','two ways','circle: D^-1 = e (1/2 - t/2pi) has the value 1/(ik) on the character k, k = 1 to 7',ok)
    two('4.2','heat in a ring: 2pi times (-D^2)^-1 at its own source, pi^2/3, against the sum of 1/k^2',2*pi*(pi/6),2*mp.zeta(2))
def s5():
    S=A(Z(2),{(1,0):F(1),(-1,0):F(1),(0,1):F(1),(0,-1):F(1)}); p=num(Z(2),1); ok=1
    for n in range(1,13): p=p*S; ok&=p.c.get((0,0),0)==(comb(n,n//2)**2 if n%2==0 else 0)
    crystal('5.1',SQ,one(2),SQ,'quarter turn'); say('5.2','exact','the coefficient of 1 in (x+1/x+y+1/y)^2n is C(2n,n)^2, n = 1 to 6',ok)
    for E in (5,6,9): two('5.3',f'E = {E}: coefficient of 1 in 1/(E-4-D^2) = 1/agm(E, sqrt(E^2-16)), against the series',1/agm(E,mp.sqrt(E*E-16)),mp.nsum(lambda n:mp.binomial(2*n,n)**2/mp.mpf(E)**(2*n+1),[0,mp.inf]),14)
def heis(q,k=(0,0)): return [np.exp(1j*k[0])*np.diag(np.exp(2j*np.pi*np.arange(q)/q)),np.exp(1j*k[1])*np.roll(np.eye(q),1,0)]
def s6():
    H=((0,0),lambda p,q:((-1)**(p[1]*q[0]),(p[0]+q[0],p[1]+q[1])),lambda p:(-p[0],-p[1])); n,M=D(H,SQ,one(2)); Q=mm(M,M); T=A(H,{(2,0):F(1),(-2,0):F(1),(0,2):F(1),(0,-2):F(1)}); four=times1(n,num(H,4)); P={k:Q.get(k,A(H,{}))*F(-1)-four.get(k,A(H,{})) for k in set(Q)|set(four)}; P={k:a for k,a in P.items() if a.c}
    say('6.1','exact','xy = -yx: (-D^2-4)^2 = 8 + X+1/X+Y+1/Y on all 4 grades, X = x^2, Y = y^2',same(mm(P,P),times1(n,T+num(H,8)))); S=A(H,{(1,0):F(1),(-1,0):F(1),(0,1):F(1),(0,-1):F(1)}); say('6.2','exact','grade 0: (-D.D-4)^2 = 4 + X+1/X+Y+1/Y',S*S==T+num(H,4))
    N=88; t=(np.arange(N)+.5)/N*2*np.pi; W=[np.kron(m,np.eye(2)) for m in (np.array([[0,0,0,0],[1,0,0,0],[0,0,0,0],[0,0,1,0]]),np.array([[0,0,0,0],[0,0,0,0],[1,0,0,0],[0,-1,0,0]]))]; s=u=0; lo=9
    for a in t:
        for b in t:
            x=heis(2,(a,b)); d=sum(w@np.kron(np.eye(4),y-np.eye(2))+w.T@np.kron(np.eye(4),np.eye(2)-y.conj().T) for w,y in zip(W,x)); i=np.linalg.inv(-d@d); s+=i[:2,:2].trace().real/2/N**2; u+=np.linalg.inv(3*np.eye(2)-sum(y+y.conj().T for y in x)).trace().real/2/N**2; lo=min(lo,np.linalg.eigvalsh(-d@d)[0])
    two('6.3','whole D, no energy put in: coefficient of 1 in (-D^2)^-1 = 4/agm(8, 4 sqrt3)',4/agm(8,4*mp.sqrt(3)),mp.mpf(s)); two('6.4','grade 0 at E = 3: 3/agm(5, 3)',3/agm(5,3),mp.mpf(u)); say('6.5','two ways',f'no character has -D^2 below 4-2sqrt3; least on the grid {lo:.4f}',lo>=4-12**.5-1e-9)
def honey():
    G=((0,0,0),lambda p,q:(1,(p[0]+(-1)**p[2]*q[0],p[1]+(-1)**p[2]*q[1],(p[2]+q[2])%2)),lambda p:p if p[2] else (-p[0],-p[1],0)); return G,[(0,0,1),(1,0,1),(0,1,1)]
def s7():
    G,h=honey(); H=sum((el(G,k) for k in h),num(G,0)); o=num(G,1); n,W,C=letters([[F(1),F(-1,2)],[F(-1,2),F(1)]]); third=lambda L:{k:-(L[0].get(k,0)+L[1].get(k,0)) for k in set(L[0])|set(L[1])}; W.append(third(W)); C.append(third(C)); M=total(G,[t for i in range(3) for t in ((W[i],el(G,h[i])-o),(C[i],o-el(G,h[i])))]); E=[{k:W[i].get(k,0)-C[i].get(k,0) for k in set(W[i])|set(C[i])} for i in range(3)]; Q=mm(M,M)
    say('7.1','exact','h1, h2, h3 half turns: h^2 = 1, (h1h2h3)^2 = 1, and h1h2h1h2 is not 1',all(el(G,k)*el(G,k)==o for k in h) and (lambda p:p*p==o)(el(G,h[0])*el(G,h[1])*el(G,h[2])) and not (lambda p:p*p==o)(el(G,h[0])*el(G,h[1]))); say('7.2','exact','1 - 3c^2 + 2c^3 = (1-c)^2 (1+2c): three letters at equal angles in d = 2 have e_i.e_j = -1/2',all(1-3*c*c+2*c**3==(1-c)**2*(1+2*c) for c in map(F,range(-3,4)))); say('7.3','exact','D = E1 h1 + E2 h2 + E3 h3 with E_i = e_i^ - e_i.',same(M,total(G,list(zip(E,(el(G,k) for k in h))))))
    g0=sum(((o-el(G,h[j]))*(o-el(G,h[i]))*(F(1) if i==j else F(-1,2)) for i in range(3) for j in range(3)),num(G,0)); say('7.4','exact','grade 0: -D.D = (9 - H^2)/2, H = h1+h2+h3',g0==(num(G,9)-H*H)*F(1,2))
    ok=0
    for _ in range(100):
        th=r.uniform(-3.1,3.1,2); m2=np.zeros((2*n,2*n),complex)
        for (i,j),a in Q.items():
            for (p,q,s),c in a.c.items(): e=cmath.exp(1j*(p*th[0]+q*th[1])); m2[2*i:2*i+2,2*j:2*j+2]+=float(c)*np.diag([e,e.conjugate()])@(np.array([[0,1],[1,0]]) if s else np.eye(2))
        f=lambda s:abs(1+np.exp(1j*(th[0]+s*2*np.pi/3))+np.exp(1j*(th[1]-s*2*np.pi/3)))**2; ok+=np.allclose(np.sort(np.linalg.eigvals(-m2).real),np.sort([f(1)]*n+[f(-1)]*n))
    say('7.5','two ways',f'whole D: -D^2 is |1+wx+w^2y|^2 or |1+w^2x+wy|^2, w^3 = 1, on {ok} of 100 characters',ok==100)
    two('7.6','half the mean of ln(-D^2) = (1/pi) sum (-1)^(n+1) sin(2pi n/3)/n^2, against the integral',mp.sqrt(3)/(2*pi)*mp.mpf(3)/2*(mp.zeta(2,mp.mpf(1)/3)-mp.zeta(2,mp.mpf(2)/3))/9,mp.quad(lambda a:mp.log(2*mp.cos(a/2)),[0,pi/3,2*pi/3])/pi)
def s8():
    X=[[[0,0,0],[0,0,1],[0,0,0]],[[0,0,-1],[0,0,0],[0,0,0]],[[0]*3]*3]; say('8.1','exact','[X,Y] = Z: XY - YX = Z in normal order, so D^2 = X^2 + Y^2 + e1e2 Z',quad_law({(0,1):F(1),(1,0):F(-1)},X)=={(2,):F(1)})
    n=40; a=np.diag(np.sqrt(np.arange(1,n)),1); P=(a-a.T)/2**.5; R=1j*(a+a.T)/2**.5; e=gammas(2); d=np.kron(e[0],P)+np.kron(e[1],R); q=-(d@d); k=[i for i in range(2*n) if i%n<n-2]; q=q[np.ix_(k,k)]; w=np.sort(np.diag(q).real); say('8.2','two ways','B = 1, levels below the cut: -D^2 is diagonal with the values 0, 2, 2, 4, 4, ..., each 2nB',np.allclose(q,np.diag(np.diag(q))) and np.allclose(w[:21],[0]+[2*j for j in range(1,11) for _ in (0,1)]))
    for nm,tau in (('quarter turn',mp.mpc(0,1)),('three turns',mp.exp(2j*pi/3))):
        y=float(tau.imag); N=48; s=(np.arange(N)+.5)/N; u,t=np.meshgrid(s,s); z=u+t*complex(tau); th=sum(np.exp(1j*np.pi*complex(tau)*m*m+2j*np.pi*m*z) for m in range(-9,10)); rho=np.exp(-2*np.pi*t*t*y)*abs(th)**2; two('8.3',f'{nm}: mean of |psi|^4 over the square of the mean of |psi|^2 = sum of exp(-pi |g|^2/area)',sum(mp.exp(-pi*abs(m+k*tau)**2/tau.imag) for m in range(-8,9) for k in range(-8,9)),mp.mpf((rho**2).mean()/rho.mean()**2),11)
def field_of(d,p):
    """D of v/|v|^d by central differences: its number part and its plane part"""
    f=lambda q:q/np.dot(q,q)**(d/2); h=1e-4; J=np.array([(8*(f(p+h*e)-f(p-h*e))-(f(p+2*h*e)-f(p-2*h*e)))/(12*h) for e in np.eye(d)]); return abs(J.trace()),abs(J-J.T).max()
def charge(tag,d): say(tag,'two ways',f'd = {d}: D (v/|v|^{d}) = 0 away from v = 0, number part and plane part, at 20 points',all(max(field_of(d,r.normal(size=d)+2))<1e-8 for _ in range(20)))
def cubes(f,N): a=np.arange(-N,N+1); w=np.where(abs(a)==N,.5,1.); return f(a,w)
def s9():
    crystal('9.1',SC,one(3),SC,'turns of the cube'); charge('9.2',3)
    def f(a,w): x,y,z=np.meshgrid(a,a,a,indexing='ij'); q=x*x+y*y+z*z; q[len(a)//2,len(a)//2,len(a)//2]=1; c=(-1.)**(x+y+z)/np.sqrt(q)*w[:,None,None]*w[None,:,None]*w[None,None,:]; return c.sum()-1
    two('9.3','rock salt: elements and characters cut at t = 1, against cubes of charges',-split(3,mp.mpf(1)/2,-1),mp.mpf(-cubes(f,70)),6)
def s10():
    h=mp.mpf(1)/2; s=mp.mpf(0)
    for g in itertools.product(range(-6,7),repeat=3):
        q=sum((c+h)**2 for c in g); s-=mp.erfc(mp.sqrt(pi*q))/mp.sqrt(q); q=sum(c*c for c in g)
        if q: s+=mp.erfc(mp.sqrt(pi*q))/mp.sqrt(q)+mp.exp(-pi*q)/(pi*q)*(1-(-1)**(sum(g)%2))
    M=-(s-2)*mp.sqrt(3)/2; crystal('10.1',[v[0],(2,0,0),(1,1,-1)],[[2,-1,0],[-1,2,-1],[0,-1,2]],v,'the half translations of the cube')
    def pot(N):
        # corners at half places inside [-N, N]^3 and centres at whole places, the outer faces with weight 1/2, less the uniform remainder of the cube
        a=np.arange(-N,N+1.); w=np.where(abs(a)==N,.5,1.); x,y,z=np.meshgrid(a,a,a,indexing='ij'); q=x*x+y*y+z*z; q[N,N,N]=np.inf; p=(w[:,None,None]*w[None,:,None]*w[None,None,:]/np.sqrt(q)).sum(); b=np.arange(-N+.5,N); x,y,z=np.meshgrid(b,b,b,indexing='ij'); return p-(1/np.sqrt(x*x+y*y+z*z)).sum()
    a=[pot(N) for N in (16,32,64)]; lim=a[2]+(a[2]-a[1])/3; two('10.2','caesium chloride: cut at t = 1, against cubes of cells, whose second moment 3/4 shifts the potential by -pi/2',M,-(mp.mpf(lim)+pi/2)*mp.sqrt(3)/2,5)
def s11():
    for tag,nm,xs,g,S in (('11.1','simple',SC,one(3),SC),('11.2','body-centred',[v[0],(2,0,0),(1,1,-1)],[[2,-1,0],[-1,2,-1],[0,-1,2]],v),('11.3','face-centred',FCC[:3],[[3,-1,-1],[-1,3,-1],[-1,-1,3]],FCC)): crystal(tag,xs,g,S,nm)
    def grid(S,N):
        t=(np.arange(N)+.5)/N*2*np.pi; k=np.meshgrid(t,t,t,indexing='ij',sparse=True); return (len(S)*2/(2*len(S)-2*sum(np.cos(sum(c*q for c,q in zip(s,k))) for s in S))).mean()
    def lim(S): a=[grid(S,N) for N in (30,60,120)]; b=[2*a[1]-a[0],2*a[2]-a[1]]; return (8*b[1]-b[0])/7
    two('11.4','simple: 6 x mean of 1/agm(10-2cos t, 2-2cos t), against the mean over characters',mean(lambda t:6*inv_agm(8+4*mp.sin(t/2)**2,4*mp.sin(t/2)**2),0,pi),mp.mpf(lim(SC)),5)
    two('11.5','body-centred: mean of 1/agm(1, sin t)',mean(lambda t:inv_agm(1,mp.sin(t)),0,pi/2),mp.mpf(lim(v)),5); two('11.6','face-centred: mean of 12/agm(16, 8 sin t)',mean(lambda t:12*inv_agm(16,8*mp.sin(t)),0,pi/2),mp.mpf(lim(FCC)),5); two('11.7','body-centred = (1/agm(1, 1/sqrt2))^2, compared and not derived',mean(lambda t:inv_agm(1,mp.sin(t)),0,pi/2),1/agm(1,1/mp.sqrt(2))**2)
def s12():
    charge('12.1',3); a=np.arange(-600,601); w=np.where(abs(a)==600,.5,1.); x,y=np.meshgrid(a,a); q=x*x+y*y; q[600,600]=1; two('12.2','checkerboard: cut at t = 1, against squares of charges',split(2,mp.mpf(1)/2,-1),mp.mpf(((-1.)**(x+y)/np.sqrt(q)*np.outer(w,w)).sum()-1),6)
def s13():
    crystal('13.1',[tuple(int(i==j) for j in range(4)) for i in range(4)],one(4),[tuple(int(i==j) for j in range(4)) for i in range(4)],'quarter turns of four directions'); charge('13.2',4); a=np.arange(-22,23); w=np.where(abs(a)==22,.5,1.); x=np.meshgrid(a,a,a,a,indexing='ij',sparse=True); q=sum(c*c for c in x).astype(float); q[22,22,22,22]=1; s=((-1.)**(sum(x)%2)/q*np.einsum('i,j,k,l->ijkl',w,w,w,w)).sum()-1; two('13.3','rock salt in four dimensions: cut at t = 1, against cubes of charges',-split(4,mp.mpf(1),-1),mp.mpf(-s),5); two('13.4','the value is 4 ln 2, compared and not derived',-split(4,mp.mpf(1),-1),4*mp.log(2))
def s14():
    def R(S,g): 
        def m(N): t=(np.arange(N)+.5)/N*2*np.pi; k=np.meshgrid(t,t,indexing='ij'); f=lambda s:2-2*np.cos(s[0]*k[0]+s[1]*k[1]); return (f(g)/sum(f(s) for s in S)).mean()
        a=[m(N) for N in (100,200,400,800)]; b=[(4*q-p)/3 for p,q in zip(a,a[1:])]; b=[(16*q-p)/15 for p,q in zip(b,b[1:])]; return mp.mpf((64*b[1]-b[0])/63)
    crystal('14.1',SQ,one(2),SQ,'quarter turn'); crystal('14.2',[(1,0),(1,1)],gT,TRI,'three turns'); two('14.3','square: resistance to x is 1/2',mp.mpf(1)/2,R(SQ,(1,0)),10); two('14.4','square: resistance to xy is 2/pi',2/pi,R(SQ,(1,1)),10); two('14.5','triangle: resistance to x is 1/3',mp.mpf(1)/3,R(TRI,(1,0)),10); two('14.6','triangle: resistance to x^2 y is 2sqrt3/pi - 2/3',2*mp.sqrt(3)/pi-mp.mpf(2)/3,R(TRI,(2,1)),10); two('14.7','triangle: resistance to x^2 is 8/3 - 4sqrt3/pi',mp.mpf(8)/3-4*mp.sqrt(3)/pi,R(TRI,(2,0)),10)
def s15():
    for a in (mp.mpf(1)/5,mp.mpf(2)/5,mp.mpf('0.3')): c=mp.exp(2j*pi*a); two('15.1',f'full turn c = exp(2 pi i {mp.nstr(a,3)}): 2pi times (-D^2)^-1 at its own source = 4 pi^2/|1-c|^2, against the sum of 1/(k+a)^2',4*pi**2/abs(1-c)**2,mp.zeta(2,a)+mp.zeta(2,1-a))
    c=mp.exp(2j*pi/5); two('15.2','c^5 = 1: |1-c|^2 = (5 - sqrt5)/2',abs(1-c)**2,(5-mp.sqrt(5))/2); a=mp.mpf(1)/5; k=1/(1-1/c); say('15.3','two ways','D^-1 = e/(1-1/c), the same number at every place: value 1/(i(k+a)) on k = -4 to 4',all(abs(mp.quad(lambda t:k*mp.exp(-1j*(n+a)*t),[0,pi,2*pi])-1/mp.mpc(0,n+a))<1e-18 for n in range(-4,5)))
def s16():
    F0=np.array([.3,-1.1,.7]); u=lambda q:(F0/np.linalg.norm(q)+q*np.dot(q,F0)/np.linalg.norm(q)**3)/(8*np.pi); p=lambda q:np.dot(q,F0)/(4*np.pi*np.linalg.norm(q)**3); h=2e-3; ok=1
    for _ in range(20):
        q=r.normal(size=3)+2; I=np.eye(3); div=sum((u(q+h*I[i])-u(q-h*I[i]))[i] for i in range(3))/(2*h); lap=sum(u(q+h*I[i])+u(q-h*I[i])-2*u(q) for i in range(3))/h**2; gp=np.array([p(q+h*I[i])-p(q-h*I[i]) for i in range(3)])/(2*h); ok&=abs(div)<1e-6 and abs(lap-gp).max()<1e-5
    charge('16.1',3); say('16.2','two ways','u = -D^-3 (D^f) = (f/r + v(v.f)/r^3)/8pi has D.u = 0 and -D^2 u + D p = 0 away from the source, 20 points',bool(ok)); 
    turns=[np.array(t)[:,None]*np.eye(3)[list(p)] for p in itertools.permutations(range(3)) for t in itertools.product((1,-1),repeat=3)]; g=np.array([.2,.5,-.8]); av=sum(t@(np.eye(3)/np.linalg.norm(g)+np.outer(g,g)/np.linalg.norm(g)**3)@t.T for t in turns)/len(turns); say('16.3','two ways','the mean over the turns of the cube is (4/3) f/r, so each sphere acts as f/(6 pi r)',np.allclose(av,4/3/np.linalg.norm(g)*np.eye(3)))
    def cube(N): a=np.arange(-N,N+1.); w=np.where(abs(a)==N,.5,1.); x,y,z=np.meshgrid(a,a,a,indexing='ij'); q=x*x+y*y+z*z; q[N,N,N]=np.inf; return (w[:,None,None]*w[None,:,None]*w[None,None,:]/np.sqrt(q)).sum()
    box=12*mp.log((1+mp.sqrt(3))/mp.sqrt(2))*2-2*pi; e=[mp.mpf(cube(N))-box*N**2 for N in (20,40,80)]; two('16.4','spheres on a cube: the constant of the drag, cut at t = 1, against cubes less their mean, whose cells have the second moment 1/2',-split(3,mp.mpf(1)/2,1),-(e[2]+(e[2]-e[1])/3+pi/3),5)
def so3(l): m=np.arange(l,-l-1,-1); p=np.diag(np.sqrt(l*(l+1)-m[1:]*(m[1:]+1)),1); return [-1j*(p+p.T)/2,-1j*(p-p.T)/2j,-1j*np.diag(m)]
def s17():
    X=[[[0]*3 for _ in range(3)] for _ in range(3)]
    for a,b,c in ((0,1,2),(1,2,0),(2,0,1)): X[a][b][c]=F(1); X[b][a][c]=F(-1)
    def moved(w):
        out=[]
        for c in range(3):
            q={}
            for a in range(3):
                for k in range(3):
                    if X[c][a][k]: q[k,a]=q.get((k,a),0)+w[a]*X[c][a][k]; q[a,k]=q.get((a,k),0)+w[a]*X[c][a][k]
            out.append(quad_law(q,X))
        return out
    say('17.1','exact','[X1,X2] = X3 and cyclic: X1X1+X2X2+X3X3 commutes with X1, X2, X3',moved([1,1,1])==[{},{},{}]); say('17.1','control','X1X1+X2X2+2 X3X3 does not',moved([1,1,2])!=[{},{},{}])
    e=gammas(2); e=[e[0],e[1],-1j*e[0]@e[1]]; I=e[0]@e[1]@e[2]; say('17.2','exact','I = e1e2e3 has I^2 = -1 and commutes with the letters',np.array_equal(I@I,-np.eye(2)) and all(np.array_equal(I@x,x@I) for x in e)); ok=lv=inv=1
    for l in range(0,9):
        x=so3(l); n=2*l+1; d=sum(np.kron(a,b) for a,b in zip(e,x)); J=np.kron(I,np.eye(n)); ok&=np.allclose(x[0]@x[1]-x[1]@x[0],x[2]) and np.allclose(d@d-J@d,-l*(l+1)*np.eye(2*n)); w=np.sort(np.linalg.eigvalsh(-d@d)); lv&=np.allclose(w,[l*l]*(2*l+2)+[(l+1)**2]*(2*l))
        if l: inv&=np.allclose(d@(J-d)/(l*(l+1)),np.eye(2*n))
    say('17.3','two ways','D^2 - I D = -l(l+1), l = 0 to 8',ok); say('17.4','two ways','-D^2 is l^2 on 2l+2 states and (l+1)^2 on 2l states, l = 0 to 8',lv); say('17.5','two ways','D^-1 = (I - D)/l(l+1), l = 1 to 8',inv)
def s18():
    def Eij(i,j): m=np.zeros((3,3)); m[i,j]=1; return m
    c3=sum(Eij(i,j)@Eij(j,i) for i in range(3) for j in range(3))/2-np.eye(3)/6; w=Eij(0,2); c8=sum((lambda a,b:a@(b@w-w@b)-(b@w-w@b)@a)(Eij(i,j),Eij(j,i)) for i in range(3) for j in range(3))/2; say('18.1','exact','C = (sum E_ij E_ji - (sum E_ii)^2/3)/2 is 4/3 on the character 3 and 3 on the character 8',np.allclose(c3,4/3*np.eye(3)) and np.array_equal(c8,3*w))
    T=[]
    for i,j in ((0,1),(0,2),(1,2)): T+=[(Eij(i,j)+Eij(j,i))/2+0j,(Eij(i,j)-Eij(j,i))/2j]
    T+=[np.diag([.5,-.5,0])+0j,np.diag([1,1,-2])/12**.5+0j]; f=np.array([[[(-2j*np.trace((a@b-b@a)@c)).real for c in T] for b in T] for a in T]); ad=[f[a].astype(complex) for a in range(8)]; X3=[-1j*t for t in T]; Xad=[-np.array(m) for m in ad]
    rows=[]
    for c in range(8):
        for a in range(8):
            for b in range(a,8):
                q=np.zeros((8,8)); 
                for k in range(8): q[k,b]+=f[c][k][a]; q[a,k]+=f[c][k][b]
                rows.append([(q[i,j]+q[j,i])/(1 if i!=j else 2) for i in range(8) for j in range(i,8)])
    s=np.linalg.svd(np.array(rows),compute_uv=0); say('18.2','two ways','G keeps exactly one squared length on its 8 directions',int((s<1e-9).sum())+36-len(s)==1)
    e=gammas(8); say('18.3','exact','I^2 = (-1)^28 = 1 for 8 perpendicular letters',np.allclose(np.linalg.matrix_power(np.linalg.multi_dot(e),2),np.eye(16)))
    for nm,CV,X,ev in (('1',F(0),[np.zeros((1,1))]*8,{'0':16}),('3',F(4,3),X3,{'1/3':30,'7/3':12,'13/3':6}),('8',F(3),Xad,{'1':54,'3':40,'6':32,'9':2})):
        rule=all(np.allclose(X[a]@X[b]-X[b]@X[a],sum(f[a][b][c]*X[c] for c in range(8))) for a in range(8) for b in range(8)); d=sum(np.kron(a,b) for a,b in zip(e,X)); got={}
        for z in np.linalg.eigvalsh(-d@d): k=str(F(float(z)).limit_denominator(12)); got[k]=got.get(k,0)+1
        CT={'1':[F(3)],'3':[F(4,3),F(10,3),F(16,3)],'8':[F(0),F(3),F(6),F(8)]}[nm]; say('18.4','two ways',f'character {nm}: -D^2 = 2C + 3 - C_T takes the values {", ".join(sorted(ev,key=F))}',rule and got==ev and {str(2*CV+3-c) for c in CT}==set(ev))
def frobenius():
    for N,chi in ((3,{1:1,2:-1}),(4,{1:1,3:-1}),(7,{1:1,2:1,4:1,3:-1,5:-1,6:-1}),(8,{1:1,3:1,5:-1,7:-1})): two('F.1',f'ring of {N}: -(pi/sqrt N) sum chi(n) [x^n] D^-1 = L(1, chi), against the series',-pi/mp.sqrt(N)*sum(mp.mpf(c*(2*n-N+1))/(2*N) for n,c in chi.items()),sum(-mp.mpf(c)*mp.digamma(mp.mpf(n)/N) for n,c in chi.items())/N)
    ok=1
    for p in (2,3,5,7,11,13):
        G=Z(1); t=el(G,(1,))-num(G,1); q=num(G,1)
        for _ in range(p): q=q*t
        w=q-(el(G,(p,))-num(G,1)); ok&=all(c%p==0 for c in w.c.values())
    say('F.2','exact','(x-1)^p = x^p - 1 modulo p, for p = 2 to 13',ok); K=lambda N:{n:F(2*n-N+1,2*N) for n in range(N)}; ok=1
    for N,chi in ((3,{1:1,2:-1}),(4,{1:1,3:-1}),(7,{1:1,2:1,4:1,3:-1,5:-1,6:-1}),(8,{1:1,3:1,5:-1,7:-1})):
        for p in (3,5,7,11,13):
            if N%p and (N%2 or p%2): c=K(N); moved={p*n%N:z for n,z in c.items()}; ok&=sum(chi.get(n,0)*z for n,z in moved.items())==chi.get(p%N,0)*sum(chi.get(n,0)*z for n,z in c.items())
    say('F.3','exact','x -> x^p on D^-1 multiplies the sum against chi by chi(p)',ok); say('F.4','exact','I^p = +I or -I modulo p by chi_-4(p) for I^2 = -1 and chi_-3(p) for I^2 = -3, primes 5 to 97',all((pow(-1,(p-1)//2,p)==(1 if p%4==1 else p-1)) and (pow(-3,(p-1)//2,p)==(1 if p%3==1 else p-1)) for p in range(5,98) if all(p%k for k in range(2,p))))
    two('F.5','checkerboard: 4 (sqrt2 - 1) zeta(1/2) L(1/2, chi_-4), compared and not derived',split(2,mp.mpf(1)/2,-1),4*(mp.sqrt(2)-1)*mp.zeta(mp.mpf(1)/2)*(mp.zeta(mp.mpf(1)/2,mp.mpf(1)/4)-mp.zeta(mp.mpf(1)/2,mp.mpf(3)/4))/2)
    for N,chi in ((5,{1:1,4:1,2:-1,3:-1}),(8,{1:1,7:1,3:-1,5:-1}),(12,{1:1,11:1,5:-1,7:-1})): two('F.6',f'ring of {N}: (2 pi^2/N^(3/2)) sum chi(n) [x^n] (-D^2)^-1 = L(2, chi) for chi(-1) = 1, against the series',2*pi**2/mp.mpf(N)**1.5*sum(-mp.mpf(c*n*(N-n))/(2*N) for n,c in chi.items()),sum(c*mp.zeta(2,mp.mpf(n)/N) for n,c in chi.items())/N**2)
BREAK=[('x - 1 in both parts of D',"(C[i],o-el(G,G[2](x)))","(C[i],el(G,x)-o)",'1 2 3 6'),('three turns with e1.e2 = +1',"gT=[[2,-1],[-1,2]]","gT=[[2,1],[1,2]]",'3'),('outer product without its sign',"=F((-1)**sum(j<i for j in s))","=F(1)",'2 3 6 7'),
('xy = yx in place of xy = -yx',"((-1)**(p[1]*q[0]),(p[0]+q[0],p[1]+q[1]))","(1,(p[0]+q[0],p[1]+q[1]))",'6'),('graphene with letters at 90 degrees',"letters([[F(1),F(-1,2)],[F(-1,2),F(1)]]); third","letters([[F(1),F(0)],[F(0),F(1)]]); third",'7'),
('7 in place of 4 sqrt3 in the field',"4/agm(8,4*mp.sqrt(3))","4/agm(8,7)",'6'),('letters of the rotations with I^2 = +1',"-1j*e[0]@e[1]]; I=","e[0]@e[1]]; I=",'17'),('D^-1 on the ring without its mean taken off',"F(2*n-N+1,2*N) for n in range(N)}); P","F(2*n-N,2*N) for n in range(N)}); P",'1')]
def broken():
    import subprocess,os; from concurrent.futures import ThreadPoolExecutor
    src=open(__file__).read(); head,tail=src.split('BREAK'+'=[',1); env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    def one_copy(t): q=subprocess.run([sys.executable,'-c',head.replace(t[1],t[2])+'BREAK=['+tail,*t[3].split()],capture_output=True,text=True,env=env); return head.count(t[1]),sorted({l.split()[1] for l in q.stdout.splitlines() if l.startswith('FAIL')})
    with ThreadPoolExecutor(3) as ex: out=list(ex.map(one_copy,BREAK))
    for t,(n,f) in zip(BREAK,out): print(f"{'PASS' if n and f else 'FAIL'}  {t[0]:<46} fails at {', '.join(f)}")
    return sum(not(n and f) for n,f in out)
SYS={i:g for i,g in ((i,globals().get(f's{i}')) for i in range(1,19)) if g}
if __name__=='__main__':
    if sys.argv[1:]==['break']: sys.exit(broken())
    pick=[int(a) for a in sys.argv[1:]]
    if not pick: lemmas()
    for i,g in SYS.items():
        if not pick or i in pick: g()
    if not pick: frobenius()
    print(f'{done} claims, {bad} failed'); sys.exit(bad)
