"""The chain (G, d) -> metric -> W, its Cauchy formula -> field, checked on small cases (docs/CHAIN.md).

part 'metric'  G acts on d directions by whole-number motions. The squared lengths that G keeps, the square of the volume element I, the field Q(sqrt(I^2)), and the
               number of whole vectors of each squared length against the rule at the primes
part 'split'   two cases in which G splits the d directions over the real numbers: more than one squared length is kept
part 'kernel'  the general element of three turns, and of two swaps with the closed word -1, times its inverse
part 'steps'   the equations of the square and the triangular crystal as the metric of the turns, read on the steps 1 - x, 1 - y
part 'pieces'  (1, x, y) under three turns: P = |1+x+y|^2 is the d = 1 piece and 9 - P the d = 2 piece, the two factors of the magnets of mining/w-spinwaves
part 'word'    x y = -y x: D = x + 1/x + y + 1/y has D^2 = 4 + x^2 + x^-2 + y^2 + y^-2, and the coefficient of 1 in D^4 is 20 (36 when x y = y x)
Run:  python3 metric_of_g.py      (about 1 second)
"""
import numpy as np, sympy as sp
from sympy import Matrix

def order(gens):
    G=[sp.eye(gens[0].shape[0])]; seen={tuple(G[0])}
    for g in G:
        for h in gens:
            if tuple(k:=g*h) not in seen: seen.add(tuple(k)); G.append(k)
    return len(G)

def kept(gens):
    """The squared lengths (symmetric arrays of products e_i.e_j) that every element of G keeps."""
    d=gens[0].shape[0]; name=lambda i,j: sp.Symbol(f'm{min(i,j)}{max(i,j)}'); M=Matrix(d,d,name); un=sorted(M.free_symbols,key=str)
    A=Matrix([[sp.diff(e,u) for u in un] for g in gens for e in g.T*M*g-M]); return [M.subs(dict(zip(un,n))) for n in A.nullspace()]

def counts(M,N):
    d=M.shape[0]; m=np.array((2*M).tolist(),dtype=float).astype(int); R=int(max(np.sqrt(N*np.diag(np.linalg.inv(m/2)))))+1
    ax=np.meshgrid(*[np.arange(-R,R+1)]*d,indexing='ij'); q=sum(m[i,j]*ax[i]*ax[j] for i in range(d) for j in range(d))//2
    return np.bincount(q[q<=N].ravel(),minlength=N+1)

def chi(a,p): a%=p; return 0 if a==0 else (1 if pow(a,(p-1)//2,p)==1 else -1)
free=lambda m: all(e==1 for e in sp.factorint(m).values())

perm=lambda s: Matrix(5,5,lambda i,j: int(i==s[j]))
def on_differences(s):                          # a permutation of 5 things on the 4 directions f_i = e_i - e_(i+1)
    B=Matrix(5,4,lambda i,j: int(i==j)-int(i==j+1)); return Matrix(4,4,lambda i,j: sum((perm(s)*B)[k,j] for k in range(i+1)))

J=Matrix([[0,-1],[1,0]]); Z=sp.zeros(2,2)
CASES={'quarter turn':[J],'three turns':[Matrix([[0,-1],[1,-1]])],
 'turns of the cube':[Matrix([[0,-1,0],[1,0,0],[0,0,1]]),Matrix([[0,0,1],[1,0,0],[0,1,0]])],
 'quaternions':[sp.diag(J,J),Matrix([[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]])],
 'even permutations of 5 things':[on_differences([1,2,3,4,0]),on_differences([1,2,0,3,4])]}

def metric():
    for name,g in CASES.items():
        d=g[0].shape[0]; ms=kept(g); M=ms[0]/ms[0][0,0]; I2=(-1)**(d*(d-1)//2)*M.det(); n,q=sp.fraction(I2); a=int(n*q); a=int(sp.sign(a))*int(np.prod([p for p,e in sp.factorint(abs(a)).items() if e%2] or [1]))
        N={2:2000,3:900,4:100}[d]; c=[int(x) for x in counts(M,N)]; P=[p for p in sp.primerange(3,N+1) if (4*M.det())%p]
        if d==2: rule='r(p) = r(1)(1 + chi(p))'; ok=[c[p]==c[1]*(1+chi(a,p)) for p in P]
        if d==3: rule='r(p^2 m) = (p + 1 - chi_-m(p)) r(m)'; ok=[c[m*p*p]==(p+1-chi(-m,p))*c[m] for p in P for m in range(1,N//(p*p)+1) if free(m) and m%p]
        if d==4 and a==1: rule='r(p) = r(1)(1 + p)'; ok=[c[p]==c[1]*(1+p) for p in P]
        if d==4 and a!=1: rule='r(p) = 25(chi(p) + p) - 5(1 + chi(p) p)'; ok=[c[p]==25*(chi(a,p)+p)-5*(1+chi(a,p)*p) for p in P]
        print(f'  {name:30s} d = {d}  order {order(g):3d}  squared lengths kept {len(ms)}  I^2 = {str(I2):5s} field Q(sqrt({a}))  {rule}: {sum(ok)} of {len(ok)}')

def split():
    for name,g in {'three turns, d = 3 (moving 3 axes)':[Matrix([[0,0,1],[1,0,0],[0,1,0]])],'five turns, d = 4':[on_differences([1,2,3,4,0])]}.items(): print(f'  {name:36s} squared lengths kept {len(kept(g))}')

def kernel():
    x,y,w=sp.symbols('x y w'); X=Matrix([[0,0,1],[1,0,0],[0,1,0]]); I=sp.eye(3); A=x*I+y*X+w*X**2; B=(x*x-y*w)*I+(w*w-x*y)*X+(y*y-x*w)*X**2
    print('  three turns:',sp.expand(A*B-(x**3+y**3+w**3-3*x*y*w)*I)==sp.zeros(3,3))
    print('  its denominator = (x + y + w)(s^2 - s t + t^2), s = x - w, t = y - w:',sp.expand(x**3+y**3+w**3-3*x*y*w-(x+y+w)*((x-w)**2-(x-w)*(y-w)+(y-w)**2))==0)
    s,t,u=sp.symbols('s t u'); a=Matrix([[1,0],[0,-1]]); b=Matrix([[0,1],[1,0]]); v=s*a+t*b+u*a*b; I=sp.eye(2)
    print('  two swaps, closed word -1:',a*b==-b*a and sp.expand((x*I+v)*(x*I-v)-(x*x-s*s-t*t+u*u)*I)==sp.zeros(2,2))

def steps():
    x,y=sp.symbols('x y'); n=lambda z: sp.expand(z*z.subs({x:1/x,y:1/y},simultaneous=True)); z=lambda e: sp.simplify(e)==0
    print('  square:     4 - (x + 1/x + y + 1/y) = |1-x|^2 + |1-y|^2:',z(4-(x+1/x+y+1/y)-n(1-x)-n(1-y)))
    print('  triangular: 6 - (x + 1/x + y + 1/y + x/y + y/x) = |1-x|^2 + |1-y|^2 + |x-y|^2:',z(6-(x+1/x+y+1/y+x/y+y/x)-n(1-x)-n(1-y)-n(x-y)))
    s,t=sp.symbols('s t'); print('  |s|^2 + |t|^2 + |s-t|^2 = 2(s^2 - s t + t^2):',z(s*s+t*t+(s-t)**2-2*(s*s-s*t+t*t)))

def pieces():
    x,y=sp.symbols('x y'); i=sp.Symbol('w')          # w a root of w^2 + w + 1, conjugate w^2
    def n(k): e=sp.expand((1+i**k*x+i**(2*k)*y)*(1+i**(2*k)/x+i**(4*k)/y)); return sp.rem(sp.expand(e*x*y),i*i+i+1,i)/(x*y)
    P=n(0); print('  sum of the three pieces = 9:',sp.simplify(P+n(1)+n(2)-9)==0,'  9 - P = |1-x|^2 + |1-y|^2 + |x-y|^2:',sp.simplify(9-P-(6-(x+1/x+y+1/y+x/y+y/x)))==0)

def word():
    def mul(A,B,z):                                   # x^a y^b x^c y^d = z^(-b c) x^(a+c) y^(b+d), from x y = z y x
        C={}
        for (a,b),p in A.items():
            for (c,d),q in B.items(): C[a+c,b+d]=C.get((a+c,b+d),0)+p*q*z**abs(b*c)
        return {k:v for k,v in C.items() if v}
    D={(1,0):1,(-1,0):1,(0,1):1,(0,-1):1}
    for z in (1,-1): D2=mul(D,D,z); print(f'  x y = {z:+d} y x: D^2 has {len(D2)} terms, coefficient of 1 in D^4 = {mul(D2,D2,z)[0,0]}'+(f', D^2 = 4 + x^2 + x^-2 + y^2 + y^-2: {D2=={(0,0):4,(2,0):1,(-2,0):1,(0,2):1,(0,-2):1}}' if z<0 else ''))

if __name__=='__main__':
    for f in (metric,split,kernel,steps,pieces,word): print(f.__name__); f()
