"""The chain (G, d) -> metric -> W, its Cauchy formula -> field, checked on small cases (docs/CHAIN.md).

part 'metric'  G acts on d directions by whole-number motions. The squared lengths that G keeps, the square of the volume element I, the field Q(sqrt(I^2)), and the
               number of whole vectors of each squared length against the rule at the primes
part 'split'   two cases in which G splits the d directions over the real numbers: more than one squared length is kept
part 'kernel'  the general element of three turns, and of two swaps with the closed word -1, times its inverse
part 'steps'   the equations of the square and the triangular crystal as the metric of the turns, read on the steps 1 - x, 1 - y
part 'pieces'  (1, x, y) under three turns: P = |1+x+y|^2 is the d = 1 piece and 9 - P the d = 2 piece, the two factors of the magnets of mining/w-spinwaves
part 'word'    x y = -y x: D = x + 1/x + y + 1/y has D^2 = 4 + x^2 + x^-2 + y^2 + y^-2, and the coefficient of 1 in D^4 is 20 (36 when x y = y x)
part 'sphere'  all rotations, d = 3, derived step by step as in docs/CHAIN.md: the metric from two motions; the letters and I from v v = metric; turns as products of two letters;
               the kernel from D K = 0; polynomials with the metric set to 0; the spinor; characters; Frobenius
part 'constant' W on the unit sphere: the scalar part of W(y - x) y is 1/(2|y - x|), it multiplies the harmonics of degree l by 2 pi/(2l + 1), and its sum between each x and
               the image of x under a turn gives L(1, chi)
Run:  python3 metric_of_g.py      (about 3 seconds)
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

def sphere(L=6):
    s,t,u,A,B,c,k,f0=sp.symbols('s t u A B c k f0'); X=(s,t,u); i=sp.I; R3=range(3); say=lambda *a: print('  ',*a)
    q=Matrix([[0,-1,0],[1,0,0],[0,0,1]]); r=Matrix([[0,0,1],[1,0,0],[0,1,0]]); say('1. words in q and r:',order([q,r]),' squared lengths kept:',[m.tolist() for m in kept([q,r])])
    # 2. the letters, kept here as 2 x 2 arrays only to multiply them; 1 is the unit
    e=[Matrix([[0,1],[1,0]]),Matrix([[0,-i],[i,0]]),Matrix([[1,0],[0,-1]])]; I2=sp.eye(2); vec=lambda a: sum((x*g for x,g in zip(a,e)),sp.zeros(2,2)); z=lambda M: sp.simplify(sp.expand(M))==sp.zeros(2,2)
    v=vec(X); I=e[0]*e[1]*e[2]; say('2. v v = s^2 + t^2 + u^2:',z(v*v-(s*s+t*t+u*u)*I2),' I^2 = -1:',z(I*I+I2),' I commutes with e1, e2, e3:',all(z(I*g-g*I) for g in e))
    say('3. e3 v e3 is the half turn about e3:',z(e[2]*v*e[2]-vec((-s,-t,u))),' e1 e2 = -e2 e1:',z(e[0]*e[1]+e[1]*e[0]))
    n=(e[0]+e[1])/sp.sqrt(2); R=n*e[0]; say('   n e1 with n = (e1 + e2)/sqrt 2 is the quarter turn q:',z(R*v*(e[0]*n)-vec(q*Matrix(X))))
    rr=sp.sqrt(s*s+t*t+u*u); K=[x/rr**3 for x in X]; say('4. K = x/|x|^3: D K = 0 off the centre:',sp.simplify(sum(sp.diff(a,b) for a,b in zip(K,X)))==0 and all(sp.simplify(sp.diff(K[a],X[b])-sp.diff(K[b],X[a]))==0 for a in R3 for b in R3))
    null={s:(A*A-B*B)/2,t:(A*A+B*B)/(2*i),u:A*B}; put=lambda g: sp.expand(g.subs(null,simultaneous=True)); say('5. s + It = A^2, s - It = -B^2, u = AB, metric = 0:',put(s+i*t)==A*A,put(s-i*t)==-B*B,put(s*s+t*t+u*u)==0)
    lap=lambda g: sp.expand(sum(sp.diff(g,w,2) for w in X)); ok=har=0
    for l in range(L+1):
        mon=[s**a*t**b*u**(l-a-b) for a in range(l+1) for b in range(l+1-a)]; im=lambda g: [sp.Poly(put(g),A,B).coeff_monomial(A**m*B**(2*l-m)) for m in range(2*l+1)]
        ok+=Matrix([im(g) for g in mon]).rank()==2*l+1
        co=sp.symbols(f'c0:{len(mon)}'); g=sum(x*m for x,m in zip(co,mon)); eq=sp.Poly(lap(g),*X).coeffs() if l>1 else []
        N=Matrix([[sp.diff(q0,x) for x in co] for q0 in eq]).nullspace() if eq else [Matrix([int(a==b) for b in range(len(mon))]) for a in range(len(mon))]
        H=[sum(x*m for x,m in zip(w,mon)) for w in N]; har+=len(H)==2*l+1==Matrix([im(h) for h in H]).rank()
    say(f'   polynomials of degree l with the metric set to 0 fill the 2l + 1 monomials of degree 2l in A, B: {ok} of {L+1}'); say(f'   each such class holds exactly one polynomial with D^2 = 0: {har} of {L+1}')
    C,S=c*A+k*B,-k*A+c*B; co2,si2=c*c-k*k,2*c*k; zero=lambda g: sp.expand(g)==0
    say('6. A -> cA + kB, B -> -kA + cB turns s, u by twice the angle and keeps t:',zero((C*C-S*S)-(co2*(A*A-B*B)+si2*2*A*B)),zero(2*C*S-(co2*2*A*B-si2*(A*A-B*B))),zero((C*C+S*S)-(c*c+k*k)*(A*A+B*B)))
    chars={2:(-4,lambda m:[0,1,0,-1][m%4]),3:(-3,lambda m:[0,1,-1][m%3]),4:(-2,lambda m:[0,1,0,1,0,-1,0,-1][m%8])}
    for n0,(D,x) in chars.items():
        y=np.exp(1j*np.pi/n0); val=lambda m,y: sum(y**(m-1-2*a) for a in range(m)); odd=range(1,400,2)
        say(f'7. 1/{n0} turn: (y - 1/y)^2 = {((y-1/y)**2).real:.4f}, sum over degree l = (y^m - y^-m)/(y - 1/y) = character of m = 2l + 1: {sum(abs(val(m,y)-x(m))<1e-9 and abs(val(m,y)-(y**m-y**-m)/(y-1/y))<1e-9 for m in odd)} of {len(odd)}')
    y=np.exp(4j*np.pi/3); say('   third of a turn, the letter with cube 1, every m:',sum(abs(sum(y**(m-1-2*a) for a in range(m))-chars[3][1](m))<1e-8 for m in range(1,401)),'of 400')
    P=list(sp.primerange(3,100)); ok=0
    for p in P: b=np.bincount(np.arange(p)**2%p,minlength=p); ok+=(sum(int(b[a]*b[d]*b[(-a-d)%p]) for a in range(p) for d in range(p))-1)==(p+1)*(p-1)
    say(f'8. directions with metric 0 modulo p = p + 1: {ok} of {len(P)}')
    r0,c0=sp.symbols('r0 c0'); ser=sp.expand(sp.series(1/sp.sqrt(1-2*r0*c0+r0*r0),r0,0,L+1).removeO()); ok=0
    for l in range(L+1): g=sp.expand(sum(w*u**m[0]*(s*s+t*t+u*u)**((l-m[0])//2) for m,w in sp.Poly(ser.coeff(r0,l),c0).terms())); ok+=lap(g)==0; l==2 and say('9. degree 2 of 1/|y - x|, y = e3:',sp.factor(g))
    say(f'   degree l of 1/|y - x| has D^2 = 0: {ok} of {L+1}')
    size=[1,8,6,3,6]; ch=lambda l:[2*l+1]+[round(sum(np.exp(2j*np.pi*w*a) for w in range(-l,l+1)).real) for a in (1/3,1/4,1/2,1/2)]
    say('10. under the 24 turns of the cube, sum of squares of the multiplicities, l = 0 to 4:',[sum(a*b*b for a,b in zip(size,ch(l)))//24 for l in range(5)])

def constant(L=10):
    import mpmath as mp
    w,h=sp.symbols('w h',positive=True); ok=sum(sp.integrate(sp.expand(sp.legendre(l,1-w*w/2)),(w,0,2))==sp.Rational(2,2*l+1) for l in range(L+1)); print(f'  W multiplies degree l by 2 pi/(2l + 1): {ok} of {L+1}')
    rng=np.random.default_rng(0); x,y=[(a/np.linalg.norm(a,axis=1)[:,None]) for a in rng.normal(size=(2,1000,3))]; r=np.linalg.norm(y-x,axis=1)
    print('  scalar part of W(y - x) y = 1/(2|y - x|):',int(np.isclose(((y-x)*y).sum(1)/r**3,1/(2*r)).sum()),'of 1000 pairs on the sphere')
    mp.mp.dps=30; ch={2:([0,1,0,-1],1),3:([0,1,-1],mp.mpf(3)/2),4:([0,1,0,1,0,-1,0,-1],1)}
    for n,(c,fac) in ch.items():
        th=2*mp.pi/n; img=lambda t: 1/(2*2*mp.sin(th/2)*mp.sin(t)); total=mp.quad(lambda t: 2*mp.pi*mp.sin(t)*img(t),[0,mp.pi/2,mp.pi]); q=len(c)
        l1=-sum(c[a]*mp.digamma(mp.mpf(a)/q) for a in range(1,q))/q; print(f'  1/{n} turn: sum over the sphere = {mp.nstr(total,20)}, 2 pi x {mp.nstr(fac,3)} x L(1, chi) = {mp.nstr(2*mp.pi*fac*l1,20)}, L(1, chi) = {mp.nstr(l1,20)}')

if __name__=='__main__':
    for f in (metric,split,kernel,steps,pieces,word,sphere,constant): print(f.__name__); f()
