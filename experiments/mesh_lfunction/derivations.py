"""Checks for docs/DERIVATIONS.md. Standalone: numpy only. Nothing is read from this repository, nothing is shared with derive.py, and no published value is an input.
D and D^2 are derived again here, with the letters as operators on their 2^d products, and every mark in the document names a check. The objects are the ones of the document: elements g of a group, commutators gh - hg, letters e_i, and
  E_i(g) = e_i ^ g - e_i . g^-1,   D = sum E_i(x_i) - E_i(1).
"exact" is arithmetic with fractions in the algebra of the group and the letters. "number" compares a number of the document with a separate sum. "control" is a wrong line that has to fail.
python3 derivations.py [system numbers]; "python3 derivations.py break" runs copies with one ingredient changed, and every copy has to fail. The exit code is the number of failures."""
import sys, itertools, math
from fractions import Fraction as F
from math import comb, pi, sqrt
import numpy as np
bad=done=0; r=np.random.default_rng(0)
def say(tag,kind,what,ok):
    global bad,done; bad+=not ok; done+=1; print(f"{'PASS' if ok else 'FAIL'}  {tag:<6}{kind:<8} {what}")
def num(tag,what,a,b,digits=10): say(tag,'number',f'{what}: {a:.{digits}f}',abs(a-b)<.6*10**-digits)
# ---------------------------------------------------------------- one class for every algebra: a dict from words to numbers, with a rule for the product of two words
class A:
    def __init__(s,G,c): s.G=G; s.c={k:v for k,v in c.items() if v!=0}
    def __add__(s,o):
        o=s.lift(o); c=dict(s.c)
        for k,v in o.c.items(): c[k]=c.get(k,0)+v
        return A(s.G,c)
    def lift(s,o): return o if isinstance(o,A) else A(s.G,{s.G.one:o})
    def __mul__(s,o):
        if not isinstance(o,A): return A(s.G,{k:v*o for k,v in s.c.items()})
        c={}
        for a,u in s.c.items():
            for b,v in o.c.items():
                for k,z in s.G.mul(a,b).items(): c[k]=c.get(k,0)+z*u*v
        return A(s.G,c)
    __rmul__=lambda s,o:s*o; __neg__=lambda s:s*-1; __sub__=lambda s,o:s+s.lift(o)*-1; __radd__=__add__; __rsub__=lambda s,o:s.lift(o)-s
    def __pow__(s,n): p=A(s.G,{s.G.one:1}); return p if n==0 else s*s**(n-1)
    def __eq__(s,o): return s.c==s.lift(o).c
    def inv(s): (k,v),=s.c.items(); w,z=s.G.inv(k); return A(s.G,{w:z*F(1,v) if v not in (1,-1) else z*v})
    def one(s): return s.c.get(s.G.one,0)
class Abelian:                                     # commuting translations, words are exponents
    def __init__(s,d,order=None): s.one=(0,)*d; s.o=order; s.gen=[A(s,{tuple(int(i==j) for j in range(d)):1}) for i in range(d)]
    red=lambda s,w:w if s.o is None else tuple(a%s.o for a in w)
    mul=lambda s,a,b:{s.red(tuple(p+q for p,q in zip(a,b))):1}
    inv=lambda s,a:(s.red(tuple(-p for p in a)),1)
class Signed(Abelian): mul=lambda s,a,b:{(a[0]+b[0],a[1]+b[1]):(-1)**(a[1]*b[0])}; inv=lambda s,a:((-a[0],-a[1]),(-1)**(a[0]*a[1]))      # xy = -yx
class Free:                                        # no relation at all, so an identity here holds in every group
    one=()
    def __init__(s,d): s.gen=[A(s,{(i+1,):1}) for i in range(d)]
    def mul(s,a,b):
        a=list(a); b=list(b)
        while a and b and a[-1]==-b[0]: a.pop(); b.pop(0)
        return {tuple(a+b):1}
    inv=lambda s,a:(tuple(-k for k in reversed(a)),1)
class HalfTurns(Abelian):                          # h_i^2 = 1, (h1h2h3)^2 = 1: a translation (a, b) and a sign
    def __init__(s): s.one=(0,0,0); s.gen=[A(s,{k:1}) for k in ((0,0,1),(1,0,1),(0,1,1))]
    mul=lambda s,p,q:{(p[0]+(-1)**p[2]*q[0],p[1]+(-1)**p[2]*q[1],(p[2]+q[2])%2):1}
    inv=lambda s,p:(p if p[2] else (-p[0],-p[1],0),1)
class Small:                                       # small motions: words in X_i, put in order by X_iX_j - X_jX_i = rel[i,j]
    one=()
    def __init__(s,d,rel): s.rel=rel; s.m={}; s.gen=[A(s,{(i,):1}) for i in range(d)]
    def order(s,w):
        if w in s.m: return s.m[w]
        out={w:1}
        for i in range(len(w)-1):
            a,b=w[i],w[i+1]
            if a>b:
                out={}
                for u,z in [(w[:i]+(b,a)+w[i+2:],1)]+[(w[:i]+k+w[i+2:],-z) for k,z in s.rel.get((b,a),{}).items()]:
                    for k,y in s.order(u).items(): out[k]=out.get(k,0)+z*y
                break
        s.m[w]=out; return out
    mul=lambda s,a,b:s.order(a+b)
class Letters:
    """operators on the 2^d products of d letters, with entries in the algebra of G. g holds the numbers e_i . e_j"""
    def __init__(s,G,g):
        s.G=G; s.g=g; d=s.d=len(g); B=[t for k in range(d+1) for t in itertools.combinations(range(d),k)]; ix={t:i for i,t in enumerate(B)}; s.n=len(B); s.w=[{} for _ in g]; s.b=[{} for _ in g]; one=A(G,{G.one:1})
        for i in range(d):
            for t in B:
                if i not in t: s.w[i][ix[tuple(sorted(t+(i,)))],ix[t]]=one*(-1)**sum(j<i for j in t)
                for p,j in enumerate(t):
                    if g[i][j]: s.b[i][ix[t[:p]+t[p+1:]],ix[t]]=one*((-1)**p*g[i][j])
        s.w=[Op(s,m) for m in s.w]; s.b=[Op(s,m) for m in s.b]; s.e=[p+q for p,q in zip(s.w,s.b)]
    num=lambda s,a:Op(s,{(i,i):a if isinstance(a,A) else A(s.G,{s.G.one:a}) for i in range(s.n)})
    E=lambda s,i,x=None:s.w[i]-s.b[i] if x is None else s.w[i]*x-s.b[i]*x.inv()
    D=lambda s,xs:sum((s.E(i,x)-s.E(i) for i,x in enumerate(xs)),s.num(0))
class Op:
    def __init__(s,L,m): s.L=L; s.m={k:v for k,v in m.items() if v.c}
    def __add__(s,o):
        o=s.lift(o); m=dict(s.m)
        for k,v in o.m.items(): m[k]=m[k]+v if k in m else v
        return Op(s.L,m)
    lift=lambda s,o:o if isinstance(o,Op) else s.L.num(o)
    def __mul__(s,o):
        if not isinstance(o,Op): return Op(s.L,{k:v*o for k,v in s.m.items()})
        rows={}; m={}
        for (k,l),v in o.m.items(): rows.setdefault(k,[]).append((l,v))
        for (i,k),u in s.m.items():
            for l,v in rows.get(k,()): t=u*v; m[i,l]=m[i,l]+t if (i,l) in m else t
        return Op(s.L,m)
    __rmul__=lambda s,a:Op(s.L,{k:a*v for k,v in s.m.items()}); __neg__=lambda s:s*-1; __sub__=lambda s,o:s+s.lift(o)*-1; __radd__=__add__
    __eq__=lambda s,o:(lambda p:p.m.keys()==s.m.keys() and all(p.m[k]==s.m[k] for k in p.m))(s.lift(o))
com=lambda g,h:g*h-h*g; bar=lambda x:x+x.inv(); unit=lambda d:[[int(i==j) for j in range(d)] for i in range(d)]; H=F(1,2); T3=[[1,-H],[-H,1]]
def det(g): return F(1) if not g else sum((-1)**j*g[0][j]*det([w[:j]+w[j+1:] for w in g[1:]]) for j in range(len(g)))
I2=lambda g:(-1)**(len(g)*(len(g)-1)//2)*det(g)
def slanted(us,g): d=len(us); return sum((sum(g[i])*(bar(us[i])-2) for i in range(d)),us[0]*0)-sum((g[i][j]*(bar(us[i]*us[j].inv())-2) for i in range(d) for j in range(i)),us[0]*0)
def crystal(tag,name,us,g,weight,neighbours,kind='exact'): L=Letters(us[0].G,g); D=L.D(us); say(tag,kind,name,(D*D==L.num(weight*(sum((bar(u) for u in neighbours),us[0]*0)-2*len(neighbours))))==(kind=='exact'))
def mean(f,N=400,d=2): t=(np.arange(N)+.5)/N*2*pi; return f(*np.meshgrid(*[t]*d,indexing='ij',sparse=True)).mean()
# ---------------------------------------------------------------- the rules
def rules():
    G=Free(3); L=Letters(G,unit(3)); xs=G.gen; w,b=L.w,L.b; X=[L.E(i,x) for i,x in enumerate(xs)]; say('R1','exact','E_i(g) E_i(g) = -1 for any g',all(X[i]*X[i]==-1 for i in range(3))); say('R2','exact','E_i(x) E_i(1) + E_i(1) E_i(x) = -(x + 1/x)',all(X[i]*L.E(i)+L.E(i)*X[i]==L.num(-bar(xs[i])) for i in range(3)))
    D=L.D(xs); base=L.num(sum((bar(x)-2 for x in xs),xs[0]*0)); pairs=[(i,j) for i in range(3) for j in range(i+1,3)]; say('R3','exact','no relations: D^2 = sum (x_i + 1/x_i - 2) + sum over i < j of E_i(x_i)E_j(x_j) + E_j(x_j)E_i(x_i)',D*D==base+sum((X[i]*X[j]+X[j]*X[i] for i,j in pairs),L.num(0)))
    g=[[F(3),F(1),F(-2)],[F(1),F(5),H],[F(-2),H,F(7)]]; L=Letters(G,g); D=L.D(xs); w,b=L.w,L.b; first=-sum((g[i][j]*(1-xs[j].inv())*(1-xs[i]) for i in range(3) for j in range(3)),xs[0]*0)
    second=sum((w[i]*w[j]*com(xs[i],xs[j])+b[i]*b[j]*com(xs[i].inv(),xs[j].inv()) for i,j in pairs),L.num(0)); third=sum((w[i]*b[j]*com(xs[i],xs[j].inv()) for i in range(3) for j in range(3) if i!=j),L.num(0)); say('R4','exact','no relations, letters with any products: D^2 is the number part and the commutators',D*D==L.num(first)+second-third)
    G=Abelian(3); L=Letters(G,g); D=L.D(G.gen); say('R5','exact','commuting u_i, letters with any products: D^2 = sum (e_i.sum e_j)(u_i + 1/u_i - 2) - sum (e_i.e_j)(u_i/u_j + u_j/u_i - 2)',D*D==L.num(slanted(G.gen,g)))
    G=Small(3,{(0,1):{(2,):1}}); L=Letters(G,g); X=G.gen; D=sum((e*x for e,x in zip(L.e,X)),L.num(0)); say('R6','exact','small motions, letters with any products: D^2 = sum (e_i.e_j) X_iX_j + sum e_i^e_j (X_iX_j - X_jX_i)',D*D==L.num(sum((g[i][j]*X[i]*X[j] for i in range(3) for j in range(3)),X[0]*0))+sum(((L.e[i]*L.e[j]-L.num(g[i][j]))*com(X[i],X[j]) for i,j in pairs),L.num(0)))
    G=Small(4,{(0,2):{():-1},(1,3):{():-1}}); s0,s1,X0,X1=G.gen; L=Letters(G,unit(2)); v=L.e[0]*s0+L.e[1]*s1; D=L.e[0]*X0+L.e[1]*X1; n=s0*s0+s1*s1; say('R7','exact','X_i s_j - s_j X_i = 1 for i = j and 0 otherwise: D|v|^2 - |v|^2 D = 2v',com(X0,s0)==1 and com(X0,s1)==0 and D*n-L.num(n)*D==v*2)
    for d in (1,2,3,4):
        f=lambda q:q/np.dot(q,q)**(d/2); ok=True
        for _ in range(10): p=r.normal(size=d)+2; h=1e-4; J=np.array([(8*(f(p+h*e)-f(p-h*e))-(f(p+2*h*e)-f(p-2*h*e)))/(12*h) for e in np.eye(d)]); ok&=abs(J.trace())<1e-8 and abs(J-J.T).max()<1e-8
        say('R8','number',f'd = {d}: D (v/|v|^{d}) = 0 away from v = 0',bool(ok))
# ---------------------------------------------------------------- the systems
def ring_K(N): G=Abelian(1,N); x=G.gen[0]; P=sum((x**n for n in range(N)),x*0)*F(1,N); K=sum((F(n,N)*x**n for n in range(N)),x*0)-F(N-1,2)*P; return G,x,P,K
def s1():
    a=b=c=e=q=True
    for N in range(2,16):
        G,x,P,K=ring_K(N); xi=x**(N-1); L=Letters(G,[[1]]); E=lambda y,yi:L.w[0]*y-L.b[0]*yi; D=E(x,xi)-L.E(0); a&=(x-1)*P==0; b&=(x-1)*K==1-P and K*P==0; c&=D*D==L.num(x+xi-2); e&=D*(L.b[0]*K+L.w[0]*(x*K))==L.num(1-P)
        Kb=sum((F(n,N)*xi**n for n in range(N)),x*0)-F(N-1,2)*P; q&=(K*Kb).one()==F(N*N-1,12*N) and abs(math.prod(abs(1-np.exp(2j*pi*k/N))**2 for k in range(1,N))-N*N)<1e-8
    say('1.1','exact','(x - 1)P = 0',a); say('1.2','exact','(x - 1)K = 1 - P and KP = 0',b); say('1.3','exact','D^2 = x + 1/x - 2',c); say('1.4','exact','D (e.K + e^xK) = 1 - P',e); say('1.5','exact','coefficient of 1 in K times its mirror is (N^2 - 1)/12N; the product of -D^2 is N^2; N = 2 to 15',q)
def s2():
    G=Small(2,{}); X,Y=G.gen; L=Letters(G,unit(2)); D=L.e[0]*X+L.e[1]*Y; say('2.1','exact','D^2 = X^2 + Y^2, I = e1e2, I^2 = -1',D*D==L.num(X*X+Y*Y) and (L.e[0]*L.e[1])*(L.e[0]*L.e[1])==-1)
    N=9; m=2*np.eye(N-1)-np.eye(N-1,k=1)-np.eye(N-1,k=-1); w=np.linalg.eigvalsh(np.kron(m,np.eye(N-1))+np.kron(np.eye(N-1),m)); f=lambda k:abs(1-np.exp(1j*pi*k/N))**2; say('2.2','number','a drum cut into 9 x 9 cells and solved directly has the values |1-x|^2 + |1-y|^2 with x^18 = y^18 = 1, m and n from 1',np.allclose(w,sorted(f(a)+f(b) for a in range(1,N) for b in range(1,N))))
def s3():
    G=Small(2,{}); X,Y=G.gen; Z=X+Y; L=Letters(G,T3); D=L.e[0]*X+L.e[1]*Z; e1,e2=L.e; I=(e1*e2-e2*e1)*H; say('3.1','exact','e1e2 + e2e1 = -1: D^2 = X^2 + XY + Y^2, I^2 = -3/4',D*D==L.num(X*X+X*Y+Y*Y) and I*I==F(-3,4))
    q=lambda X,Y:X*X+X*Y+Y*Y; say('3.2','exact','kept by X -> Y -> -X-Y and by X -> -X, Y -> X+Y',q(Y,-X-Y)==q(X,Y)==q(-X,X+Y)); L=Letters(G,unit(2)); p=(L.e[0]*X+L.e[1]*Z); say('3.3','control','e1e2 + e2e1 = 0 is not kept by the turn',X*X+Z*Z!=Y*Y+X*X and p*p==L.num(X*X+Z*Z))
    N=9; pts=[(a,b) for a in range(1,N) for b in range(1,N-a)]; ix={p:i for i,p in enumerate(pts)}; m=3*np.eye(len(pts))
    for a,b in pts:
        for u in ((1,0),(-1,1),(0,-1),(-1,0),(1,-1),(0,1)):
            if (a+u[0],b+u[1]) in ix: m[ix[a,b],ix[a+u[0],b+u[1]]]-=.5
    f=lambda k:1-np.cos(2*pi*k/3/N); say('3.4','number','a triangle cut into 9 parts and solved directly has the values of -D^2 at the labels m, n from 1',np.allclose(np.linalg.eigvalsh(m),sorted(f(2*a+b)+f(b-a)+f(a+2*b) for a,b in pts)))
def s4(): num('4.1','(2pi/N)^2 (N^2 - 1)/12 tends to pi^2/3, against the sum of 1/k^2 over k not 0',pi**2/3,2*(sum(1/k**2 for k in range(1,20001))+1/20000.5),9)
def square(): G=Abelian(2); return G,*G.gen
central=lambda S,n:(S**n).one()
def s5():
    G,x,y=square(); L=Letters(G,unit(2)); D=L.D([x,y]); S=bar(x)+bar(y); say('5.1','exact','e1e2 + e2e1 = 0: D^2 = x + 1/x + y + 1/y - 4',D*D==L.num(S-4)); say('5.2','exact','with x = uv, y = u/v: x + 1/x + y + 1/y = (u + 1/u)(v + 1/v)',bar(x*y)+bar(x*y.inv())==bar(x)*bar(y)); say('5.3','exact','coefficient of 1 in the n-th power, n = 2, 4, 6, 8: 4, 36, 400, 4900',[central(S,2*n) for n in range(1,5)]==[comb(2*n,n)**2 for n in range(1,5)]==[4,36,400,4900])
    num('5.4','E = 5: 1/5 + 4/5^3 + 36/5^5 + ..., against the mean over x and y',sum(comb(2*n,n)**2/5**(2*n+1) for n in range(200)),mean(lambda a,b:1/(5-2*np.cos(a)-2*np.cos(b))))
def s6():
    G=Signed(2); x,y=G.gen; L=Letters(G,unit(2)); D=L.D([x,y]); S=bar(x)+bar(y); T=bar(x*x)+bar(y*y); X,Y=L.E(0,x),L.E(1,y); say('6.1','exact','xy - yx = 2xy',com(x,y)==2*(x*y)); say('6.2','exact','E1(x)E2(y) - E2(y)E1(x) = 0, so D^2 = S - 4 + 2 E1(x)E2(y)',X*Y==Y*X and D*D==L.num(S-4)+X*Y*2); say('6.3','exact','(E1(x)E2(y))^2 = 1 and S E1(x)E2(y) = -E1(x)E2(y) S',X*Y*X*Y==1 and L.num(S)*(X*Y)==-(X*Y*L.num(S))); say('6.4','exact','S^2 = 4 + T, T = x^2 + 1/x^2 + y^2 + 1/y^2',S*S==4+T); say('6.5','exact','(D^2 + 4)^2 = 8 + T',(D*D+4)*(D*D+4)==L.num(8+T)); say('6.6','exact','D^2 (8 + D^2) = -(8 - T), so D^-1 = -D(8 + D^2)/(8 - T)',D*D*(D*D+8)==L.num(T-8)); say('6.7','exact','T commutes with x and y, and the coefficient of 1 in 8 + D^2 is 4',com(T,x)==0 and com(T,y)==0 and all((D*D+8).m[i,i].one()==4 for i in range(4)))
    s=0; N=64; t=(np.arange(N)+.5)/N*2*pi; one=np.eye(2); q=[np.array([[0,0,0,0],[1,0,0,0],[0,0,0,0],[0,0,1,0]]),np.array([[0,0,0,0],[0,0,0,0],[1,0,0,0],[0,-1,0,0]])]; lo=9
    for a in t:
        for b in t: xs=[np.exp(1j*a)*np.diag([1,-1]),np.exp(1j*b)*np.array([[0,1],[1,0]])]; d=sum(np.kron(w,z-one)+np.kron(w.T,one-z.conj().T) for w,z in zip(q,xs)); m=-d@d; s+=np.linalg.inv(m)[:2,:2].trace().real/2/N**2; lo=min(lo,np.linalg.eigvalsh(m)[0])
    num('6.8','4 (1/8 + 4/8^3 + 36/8^5 + ...), against D^-2 on 64 x 64 characters',4*sum(comb(2*n,n)**2/8**(2*n+1) for n in range(100)),s); say('6.9','number',f'least -D^2 is 4 - 2 sqrt3 = {4-2*sqrt(3):.6f}; on the grid {lo:.6f}',0<=lo-(4-2*sqrt(3))<.01)
def s7():
    G=HalfTurns(); h=G.gen; one=h[0]*h[0]; L=Letters(G,T3); E=[L.E(0),L.E(1)]; E.append(-(E[0]+E[1])); say('7.1','exact','h_i^2 = 1, (h1h2h3)^2 = 1, h1h2 - h2h1 is not 0',all(k*k==1 for k in h) and (h[0]*h[1]*h[2])**2==1 and com(h[0],h[1])!=0); say('7.2','exact','E_i^2 = -1 and E1E2 + E2E1 = 1 for e1 + e2 + e3 = 0, e_i^2 = 1',all(e*e==-1 for e in E) and E[0]*E[1]+E[1]*E[0]==1)
    q=E[0]*E[1]; qi=E[1]*E[0]; say('7.3','exact','q = E1E2 = E2E3 = E3E1, q^2 - q + 1 = 0',q==E[1]*E[2]==E[2]*E[0] and q*q-q+1==0 and q*qi==1); D=sum((e*k for e,k in zip(E,h)),L.num(0)); w=[L.w[0],L.w[1],-(L.w[0]+L.w[1])]; b=[L.b[0],L.b[1],-(L.b[0]+L.b[1])]; say('7.4','exact','D = sum e_i^(h_i - 1) + e_i.(1 - 1/h_i) = E1h1 + E2h2 + E3h3',D==sum((w[i]*(h[i]-1)+b[i]*(1-h[i]) for i in range(3)),L.num(0)))
    pr=[(0,1),(1,2),(2,0)]; say('7.5','exact','D^2 = -3 + sum over (1,2), (2,3), (3,1) of h_jh_i + q (h_ih_j - h_jh_i)',D*D==L.num(-3)+sum((L.num(h[j]*h[i])+q*com(h[i],h[j]) for i,j in pr),L.num(0))); u=[h[i]*h[j] for i,j in pr]; say('7.6','exact','u1 = h1h2, u2 = h2h3, u3 = h3h1 commute and u1u2u3 = 1',u[0]*u[1]*u[2]==1 and all(com(p,t)==0 for p in u for t in u)); W=q*q; say('7.7','exact','with w = q^2: w^2 + w + 1 = 0 and -D^2 = (1 + w^2 u1 + w/u2)(1 + w/u1 + w^2 u2)',W*W+W+1==0 and -(D*D)==(L.num(1)+W*W*u[0]+W*u[1].inv())*(L.num(1)+W*u[0].inv()+W*W*u[1]))
    a,c=h[1]*h[0],h[2]*h[0]; V=W*W; f=lambda p,q:(L.num(1)+p*a+q*c)*(L.num(1)+q*a.inv()+p*c.inv()); Q=D*D; say('7.9','exact','u = (uh)h, v = (vh)h: D^4 + a D^2 + b = 0 with a = 6 - u - 1/u - v - 1/v - u/v - v/u and b the product of 1 + wu + w^2 v, 1 + w^2 u + wv and their bars',Q*Q+Q*L.num(6-bar(a)-bar(c)-bar(a*c.inv()))+f(W,V)*f(V,W)==0)
    f=lambda n:[0,1,1,0,-1,-1][n%6]/n**2; num('7.8','(sqrt3/2pi)(1 + 1/4 - 1/16 - 1/25 + ...), against the mean of ln|1 + x + y|',sqrt(3)/2/pi*sum(f(n) for n in range(1,60001)),(lambda t:2/len(t)*np.log(2*np.cos(t/2)).sum()/3)((np.arange(200000)+.5)/200000*2*pi/3),9)
def s8():
    G=Small(2,{(0,1):{():1j}}); X,Y=G.gen; J=1j; L=Letters(G,unit(2)); D=L.e[0]*X+L.e[1]*Y; a,b=X-J*Y,X+J*Y; e12=L.e[0]*L.e[1]; Z=com(X,Y); say('8.1','exact','D^2 = X^2 + Y^2 + e1e2 Z',D*D==L.num(X*X+Y*Y)+e12*Z); say('8.2','exact','Z = BJ, a = X - JY, b = X + JY, B = 1: ab = X^2 + Y^2 - B, ba = X^2 + Y^2 + B, ab - ba = -2B',a*b==X*X+Y*Y-1 and b*a==X*X+Y*Y+1 and com(a,b)==-2); say('8.3','exact','(e1e2J)^2 = 1',(e12*J)*(e12*J)==1); say('8.4','exact','(ba) b^n - b^n (ba) = -2nB b^n, n = 1 to 5',all(com(b*a,b**n)==-2*n*b**n for n in range(1,6)))
    for nm,tau,val in (('quarter turn',1j,1.1803405990),('three turns',np.exp(2j*pi/3),1.1595952670)):
        y=tau.imag; N=48; s=(np.arange(N)+.5)/N; u,t=np.meshgrid(s,s); z=u+t*tau; rho=np.exp(-2*pi*t*t*y)*abs(sum(np.exp(1j*pi*tau*m*m+2j*pi*m*z) for m in range(-9,10)))**2; num('8.5',f'{nm}: sum of exp(-B|g|^2/2), against the pattern itself on a grid',sum(math.exp(-pi*abs(m+k*tau)**2/y) for m in range(-8,9) for k in range(-8,9)),(rho**2).mean()/rho.mean()**2)
def gam(a,x):
    """the sum of t^(a-1) exp(-t) from x on, for a = 1/2, 1, 0 and -1/2"""
    if a==.5: return sqrt(pi)*math.erfc(sqrt(x))
    if a==1: return math.exp(-x)
    if a==1.5: return .5*gam(.5,x)+sqrt(x)*math.exp(-x)
    n=np.arange(4000); t=x+(n+.5)*.01; return float((t**(a-1)*np.exp(-t)).sum()*.01)
def crystal_sum(d,p,sign):
    """sum of sign^(a+b+..)/|g|^p over whole g not 0, by the elements for short times and by the characters for long times"""
    R=range(-5,6); s=p/2; c={}; k={}
    for g in itertools.product(R,repeat=d): q=sum(x*x for x in g); c[q]=c.get(q,0)+(sign if sum(g)%2 else 1); q=sum((x+(sign<0)/2)**2 for x in g); k[q]=k.get(q,0)+1
    u=d/2-s; return (sum(m*gam(s,pi*q)/(pi*q)**s for q,m in c.items() if 0<q<=12)+sum(m*gam(u,pi*q)/(pi*q)**u for q,m in k.items() if 0<q<=12)-1/s-(1/u if sign>0 else 0))*pi**s/math.gamma(s)
def cube(d,N,p,sign):
    """the same sum over a growing cube with the outer faces halved"""
    a=np.arange(-N,N+1.); w=np.where(abs(a)==N,.5,1.)*np.where(a%2,sign,1); q=sum(x*x for x in np.meshgrid(*[a]*d,indexing='ij',sparse=True)); q[(N,)*d]=np.inf; t=q**(-p/2)
    for _ in range(d): t=t@w
    return float(t)
def space(tag,d): G=Small(d,{}); L=Letters(G,unit(d)); D=sum((e*x for e,x in zip(L.e,G.gen)),L.num(0)); I=L.e[0]; [I:=I*e for e in L.e[1:]]; say(tag,'exact',f'D^2 = sum X_i^2, I^2 = {(-1)**(d*(d-1)//2)}',D*D==L.num(sum((x*x for x in G.gen),G.gen[0]*0)) and I*I==(-1)**(d*(d-1)//2))
def s9(): space('9.1',3); num('9.2','sum of (-1)^(a+b+c)/|g|, by elements and characters, against a growing cube',crystal_sum(3,1,-1),cube(3,60,1,-1),6)
def s10():
    v=[(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]; say('10.1','exact','v1v2v3v4 = 1, and the sign (-1)^4 = 1 agrees with it',all(sum(c)==0 for c in zip(*v)))
    s=0.
    for g in itertools.product(range(-6,7),repeat=3):
        q=sum((c+.5)**2 for c in g); s-=math.erfc(sqrt(pi*q))/sqrt(q); q=sum(c*c for c in g)
        if q: s+=math.erfc(sqrt(pi*q))/sqrt(q)+math.exp(-pi*q)/(pi*q)*(1-(-1)**(sum(g)%2))
    def cells(N): b=np.arange(-N+.5,N); q=sum(x*x for x in np.meshgrid(b,b,b,indexing='ij',sparse=True)); return cube(3,N,1,1)-float((1/np.sqrt(q)).sum())
    p,q=cells(20),cells(40); num('10.2','sum of the signs over |g|, in units of the nearest distance, against growing cubes of cells',(s-2)*sqrt(3)/2,(q+(q-p)/3+pi/2)*sqrt(3)/2,5)
def s11():
    G=Abelian(3); x,y,w=G.gen; a=-H; crystal('11.1','edges: products 0, D^2 = S - 6',[x,y,w],unit(3),1,[x,y,w]); crystal('11.2','diagonals v1, v2, v3 and v4 = 1/(v1v2v3), letters on v1, v1v2, v1v2v3: e1e2 + e2e1 = e2e3 + e3e2 = -1, e1e3 + e3e1 = 0, D^2 = (S - 8)/2',[x,x*y,x*y*w],[[1,a,0],[a,1,a],[0,a,1]],H,[x,y,w,x*y*w]); t=F(-1,3); crystal('11.3','diagonals of the faces, letters on xy, xw, yw: every e_ie_j + e_je_i = -2/3, D^2 = (S - 12)/3',[x*y,x*w,y*w],[[1,t,t],[t,1,t],[t,t,1]],F(1,3),[x*y,x*w,y*w,x*y.inv(),x*w.inv(),y*w.inv()]); say('11.4','exact','I^2 = -1, -1/2 and -16/27',[I2(unit(3)),I2([[1,a,0],[a,1,a],[0,a,1]]),I2([[1,t,t],[t,1,t],[t,t,1]])]==[-1,-H,F(-16,27)])
    S=[bar(x)+bar(y)+bar(w),bar(x)*bar(y)*bar(w),bar(x)*bar(y)+bar(x)*bar(w)+bar(y)*bar(w)]; c=[[central(s,n) for n in range(5)] for s in S]; say('11.5','exact','coefficients of 1 in S^n, n = 0 to 4: 1, 0, 6, 0, 90; 1, 0, 8, 0, 216; 1, 0, 12, 48, 540',c==[[1,0,6,0,90],[1,0,8,0,216],[1,0,12,48,540]])
    C=lambda t:2*np.cos(t); fs=[(6,lambda a,b,c:C(a)+C(b)+C(c)),(8,lambda a,b,c:C(a)*C(b)*C(c)),(12,lambda a,b,c:C(a)*C(b)+C(b)*C(c)+C(c)*C(a))]; tail=lambda k,N,c0:0
    for (n,f),val in zip(fs,(1.516386,1.393204,1.344661)): m=[mean(lambda a,b,c:n/(n-f(a,b,c)),N,3) for N in (30,60,120)]; p,q=2*m[1]-m[0],2*m[2]-m[1]; num('11.6',f'coefficient of 1 in {n}/({n} - S), mean over the characters, against the value in the document',val,(8*q-p)/7,5)
    say('11.7','number','diagonals: the series of C(2n, n)^3/64^n with its tail reaches the same number',abs(sum(math.exp(3*(math.lgamma(2*n+1)-2*math.lgamma(n+1))-n*math.log(64)) for n in range(40000))+2/pi**1.5/sqrt(40000)-1.393204)<1e-6)
def s12(): space('12.1',3); num('12.2','sum of (-1)^(a+b)/|g| over the plane, by elements and characters, against a growing square',crystal_sum(2,1,-1),cube(2,700,1,-1),6)
def s13(): space('13.1',4); num('13.2','sum of (-1)^(a+b+c+f)/|g|^2, by elements and characters, against a growing cube',crystal_sum(4,2,-1),cube(4,24,2,-1),5)
def s14():
    G,x,y=square(); crystal('14.1','quarter turn: D^2 = S - 4',[x,y],unit(2),1,[x,y]); crystal('14.2','three turns, letters on x and xy, e1e2 + e2e1 = -1: D^2 = (S - 6)/2',[x,x*y],T3,H,[x,y,x*y]); crystal('14.3','the same letters on x and y do not give the neighbours x, y, xy',[x,y],T3,H,[x,y,x*y],'control')
    p,q=bar(x),bar(y); say('14.4','exact','with x = uv, y = u/v: 6 - S = 8 - p^2 - pq and 2 - x/y - y/x = 4 - q^2, p = u + 1/u, q = v + 1/v',6-(p*q+bar(x*x))==8-p*p-p*q and 2-bar(y*y)==4-q*q); say('14.5','exact','(8 - p^2)^2 - 4p^2 = (16 - p^2)(4 - p^2)',(8-p*p)**2-4*p*p==(16-p*p)*(4-p*p))
    def R(S,g): m=[mean(lambda a,b:(2-2*np.cos(g[0]*a+g[1]*b))/sum(2-2*np.cos(s[0]*a+s[1]*b) for s in S),N) for N in (100,200,400,800)]; k=[(4*q-p)/3 for p,q in zip(m,m[1:])]; k=[(16*q-p)/15 for p,q in zip(k,k[1:])]; return (64*k[1]-k[0])/63
    s2,s3=[(1,0),(0,1)],[(1,0),(0,1),(1,1)]
    for t,S,g,val,w in ((6,s2,(1,0),.5,'square, x: 1/2'),(7,s2,(1,1),2/pi,'square, xy: 2/pi'),(8,s3,(1,0),1/3,'three turns, x: 1/3'),(9,s3,(1,-1),2*sqrt(3)/pi-2/3,'three turns, x/y: 2 sqrt3/pi - 2/3'),(10,s3,(2,0),8/3-4*sqrt(3)/pi,'three turns, x^2: 8/3 - 4 sqrt3/pi')): num(f'14.{t}',w,val,R(S,g),9)
class Turned(Abelian):                             # x^N = c, with c = exp(2 pi i a) kept as a number
    def __init__(s,N,c): super().__init__(1); s.N=N; s.cc=c
    def mul(s,a,b): k=a[0]+b[0]; return {(k%s.N,):s.cc**(k//s.N)}
def s15():
    ok=k2=True
    for N in (2,5,9):
        c=np.exp(.4j*pi); G=Turned(N,c); x=G.gen[0]; one=x**0; S=sum((x**n for n in range(N)),x*0); d=(x-1)*S-(c-1); ok&=all(abs(v)<1e-12 for v in d.c.values()); k2&=abs(sum(1/abs(1-np.exp(2j*pi*(k+.2)/N))**2 for k in range(N))-N*N/abs(1-c)**2)<1e-9
    say('15.1','exact','x^N = c: (x - 1)(1 + x + ... + x^(N-1)) = c - 1',ok); say('15.2','number','sum of 1/|1-x|^2 over the characters is N^2/|1-c|^2',k2); G=Abelian(1,5); c=G.gen[0]; u=2-c-c**4; say('15.3','exact','c^5 = 1: u = 2 - c - 1/c has u^2 - 5u + 5 = 1 + c + c^2 + c^3 + c^4, which is 0 for c not 1',u*u-5*u+5==sum((c**n for n in range(5)),c*0))
    num('15.4','4 pi^2/|1-c|^2 = 8 pi^2/(5 - sqrt5), against the sum of 1/(k + 1/5)^2',8*pi*pi/(5-sqrt(5)),sum(1/(k+.2)**2+1/(k+.8)**2 for k in range(200000))+2/200000,8)
def s16():
    space('16.1',3); f=np.array([.3,-1.1,.7]); u=lambda q:(f/np.linalg.norm(q)+q*np.dot(q,f)/np.linalg.norm(q)**3)/2; p=lambda q:np.dot(q,f)/np.linalg.norm(q)**3; h=2e-3; ok=True; I=np.eye(3)
    for _ in range(10): q=r.normal(size=3)+2; div=sum((u(q+h*I[i])-u(q-h*I[i]))[i] for i in range(3))/2/h; lap=sum(u(q+h*I[i])+u(q-h*I[i])-2*u(q) for i in range(3))/h/h; gp=np.array([p(q+h*I[i])-p(q-h*I[i]) for i in range(3)])/2/h; ok&=abs(div)<1e-5 and abs(lap-gp).max()<1e-4
    say('16.2','number','u = (f/|v| + v (v.f)/|v|^3)/2 has D.u = 0 and D^2 u = Dp away from the source',bool(ok)); g=np.array([.2,.5,-.8]); T=[np.array(t)[:,None]*np.eye(3)[list(k)] for k in itertools.permutations(range(3)) for t in itertools.product((1,-1),repeat=3)]; say('16.3','number','the mean of v (v.f) over the turns of the cube is |v|^2 f/3',np.allclose(sum(t@np.outer(g,g)@t.T for t in T)/48,np.dot(g,g)/3*np.eye(3)))
    B=24*math.log((1+sqrt(3))/sqrt(2))-2*pi; m=[cube(3,N,1,1)-B*N*N for N in (20,40,80)]; num('16.4','sum of 1/|g| less its mean, by elements and characters, against growing cubes',crystal_sum(3,1,1),m[2]+(m[2]-m[1])/3+pi/3,5)
def s17():
    G=Small(3,{(0,1):{(2,):1},(1,2):{(0,):1},(0,2):{(1,):-1}}); X=G.gen; L=Letters(G,unit(3)); e=L.e; I=e[0]*e[1]*e[2]; C=-sum((x*x for x in X),X[0]*0); D=sum((a*x for a,x in zip(e,X)),L.num(0)); say('17.1','exact','X1X2 - X2X1 = X3 and in turn; C = -(X1^2 + X2^2 + X3^2) has CX - XC = 0',com(X[0],X[1])==X[2] and com(X[1],X[2])==X[0] and com(X[2],X[0])==X[1] and all(com(C,x)==0 for x in X)); say('17.2','exact','e1e2 = Ie3, e2e3 = Ie1, e3e1 = Ie2, I^2 = -1, I e = e I',e[0]*e[1]==I*e[2] and e[1]*e[2]==I*e[0] and e[2]*e[0]==I*e[1] and I*I==-1 and all(I*a==a*I for a in e)); say('17.3','exact','D^2 = I D - C',D*D==I*D-L.num(C)); say('17.4','exact','D (I - D) = C, so D^-1 = (I - D)/C',D*(I-D)==L.num(C))
    M,N=X[0]+1j*X[1],X[0]-1j*X[1]; say('17.5','exact','M = X1 + JX2: X3 M - M X3 = -J M, and (X1 - JX2) M = X1^2 + X2^2 + J X3',com(X[2],M)==-1j*M and N*M==X[0]*X[0]+X[1]*X[1]+1j*X[2]); say('17.6','control','X1^2 + X2^2 + 2 X3^2 does not commute with X1',com(X[0]*X[0]+X[1]*X[1]+2*X[2]*X[2],X[0])!=0)
def s18():
    U=lambda i,j:np.outer(np.eye(3)[i],np.eye(3)[j]); R=range(3); say('18.1','exact','TijTkl - TklTij is Til for j = k, less Tkj for i = l',all(np.array_equal(U(i,j)@U(k,l)-U(k,l)@U(i,j),(j==k)*U(i,l)-(i==l)*U(k,j)) for i in R for j in R for k in R for l in R)); say('18.2','exact','sum TijTji = 3 on three states, and the sum of the double commutators with T13 is 6 T13',np.array_equal(sum(U(i,j)@U(j,i) for i in R for j in R),3*np.eye(3)) and np.array_equal(sum((lambda a,b,w:a@(b@w-w@b)-(b@w-w@b)@a)(U(i,j),U(j,i),U(0,2)) for i in R for j in R),6*U(0,2)))
    T=[]
    for i,j in ((0,1),(0,2),(1,2)): T+=[(U(i,j)+U(j,i))/2+0j,(U(i,j)-U(j,i))/2j]
    T+=[np.diag([.5,-.5,0])+0j,np.diag([1,1,-2])/12**.5+0j]; X3=[-1j*t for t in T]; f=np.array([[[(-2*np.trace((a@b-b@a)@c)).real for c in X3] for b in X3] for a in X3]); s=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]; kr=lambda *k:(lambda m:[m:=np.kron(m,s[i]) for i in k][-1])(np.eye(1)); e=[kr(*([3]*k+[t]+[0]*(3-k))) for k in range(4) for t in (1,2)]
    S=[-sum(f[c,a,b]*e[a]@e[b] for a in range(8) for b in range(8) if f[c,a,b])/4 for c in range(8)]; say('18.3','number','S_c = -(1/4) sum f_cab e_ae_b: S_aS_b - S_bS_a = sum f_abc S_c, sum S_c^2 = -3, S_c e_a - e_a S_c = sum f_cab e_b',all(np.allclose(S[a]@S[b]-S[b]@S[a],sum(f[a,b,c]*S[c] for c in range(8))) for a in range(8) for b in range(8)) and np.allclose(sum(q@q for q in S),-3*np.eye(16)) and all(np.allclose(S[c]@e[a]-e[a]@S[c],sum(f[c,a,b]*e[b] for b in range(8))) for a in range(8) for c in range(8)))
    c2=lambda p,q:F(p*p+p*q+q*q,3)+p+q; Xad=[-f[a].T.astype(complex) if False else np.array([[f[a,c,b] for c in range(8)] for b in range(8)],complex) for a in range(8)]
    for nm,X,C,tops,I in (('3',X3,F(4,3),[(1,0),(0,2),(2,1)],3),('8',Xad,F(3),[(0,0),(1,1),(3,0),(2,2)],8)):
        ok=all(np.allclose(X[a]@X[b]-X[b]@X[a],sum(f[a,b,c]*X[c] for c in range(8))) for a in range(8) for b in range(8)); D=sum(np.kron(a,b) for a,b in zip(e,X)); cross=sum(np.kron(a,b) for a,b in zip(S,X)); ok&=np.allclose(D@D,-float(C)*np.eye(16*I)-2*cross); got=sorted({str(F(float(z)).limit_denominator(12)) for z in np.linalg.eigvalsh(-D@D)}); want=sorted({str(2*C+3-c2(*t)) for t in tops}); say('18.4','number',f'{nm} states: D^2 = -C - 2 sum S_cX_c, and -D^2 = 2C + 3 - C_T is {", ".join(sorted(want,key=F))}',ok and got==want)
def frobenius():
    ok=True
    for p in (2,3,5,7,11,13): x=Abelian(1).gen[0]; ok&=all(c%p==0 for c in ((x-1)**p-(x**p-1)).c.values())
    say('F.1','exact','(x - 1)^p = x^p - 1 modulo p, p = 2 to 13',ok); chis={3:{1:1,2:-1},4:{1:1,3:-1},7:{1:1,2:1,4:1,3:-1,5:-1,6:-1},8:{1:1,3:1,5:-1,7:-1}}; ok=True
    for N,chi in chis.items():
        G,x,P,K=ring_K(N); at=lambda k:sum(chi.get(w[0],0)*z for w,z in k.c.items())
        for p in (3,5,7,11,13):
            if math.gcd(N,p)==1: ok&=at(A(G,{(p*w[0]%N,):z for w,z in K.c.items()}))==chi.get(p%N,0)*at(K)
        num('F.2',f'N = {N}: -(pi/sqrt N) sum chi(n) K_n, against 1 + chi(2)/2 + chi(3)/3 + ...',float(-at(K))*pi/sqrt(N),sum(sum(c/(N*k+n) for n,c in chi.items()) for k in range(200000)),5)
    say('F.3','exact','x -> x^p multiplies the sum of chi(n) K_n by chi(p)',ok); L=Letters(Abelian(1),unit(2)); I=L.e[0]*L.e[1]; L3=Letters(Abelian(1),T3); W=L3.e[0]*L3.e[1]
    def power(a,p): m=a; [m:=m*a for _ in range(p-1)]; return m
    say('F.4','exact','I = e1e2, I^2 = -1: I^p = I for p = 1 and -I for p = 3 modulo 4; w = e1e2 with w^2 + w + 1 = 0: w^p = w for p = 1 and w^2 for p = 2 modulo 3',all(power(I,p)==I*(1 if p%4==1 else -1) and power(W,p)==(W if p%3==1 else W*W) for p in (5,7,11,13,17,19)))
BREAK=[('x - 1/x in place of 1 - 1/x',"s.w[i]*x-s.b[i]*x.inv()","s.w[i]*x-s.b[i]*x",'5 6'),('three turns with e1e2 + e2e1 = +1',"T3=[[1,-H],[-H,1]]","T3=[[1,H],[H,1]]",'3 7 14'),('outer product without its sign',"=one*(-1)**sum(j<i for j in t)","=one",'2 5 6 17'),('xy = yx in place of xy = -yx',"(-1)**(a[1]*b[0])}; inv","1}; inv",'6'),
('X1X2 - X2X1 = -X3',"(0,1):{(2,):1},(1,2)","(0,1):{(2,):-1},(1,2)",'17'),('half turns that commute',"(p[0]+(-1)**p[2]*q[0],p[1]+(-1)**p[2]*q[1],","(p[0]+q[0],p[1]+q[1],",'7'),('XY - YX of the wrong sign',"{(0,1):{():1j}}","{(0,1):{():-1j}}",'8'),('mean of the ring not taken off',"-F(N-1,2)*P; return","; return",'1')]
def broken():
    import subprocess,os; from concurrent.futures import ThreadPoolExecutor
    src=open(__file__).read(); head,tail=src.split('BREAK'+'=[',1); env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    def one_copy(t): q=subprocess.run([sys.executable,'-c',head.replace(t[1],t[2])+'BREAK=['+tail,*t[3].split()],capture_output=True,text=True,env=env); return head.count(t[1]),sorted({l.split()[1] for l in q.stdout.splitlines() if l.startswith('FAIL')})
    with ThreadPoolExecutor(3) as ex: out=list(ex.map(one_copy,BREAK))
    for t,(n,f) in zip(BREAK,out): print(f"{'PASS' if n and f else 'FAIL'}  {t[0]:<40} fails at {', '.join(f)}")
    return sum(not(n and f) for n,f in out)
SYS={i:globals()[f's{i}'] for i in range(1,19)}
if __name__=='__main__':
    if sys.argv[1:]==['break']: sys.exit(broken())
    pick=[int(a) for a in sys.argv[1:]]
    if not pick: rules()
    for i,g in SYS.items():
        if not pick or i in pick: g()
    if not pick: frobenius()
    print(f'{done} checks, {bad} failed'); sys.exit(bad)
