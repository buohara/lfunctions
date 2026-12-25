# the group geometric derivative: D f = sum e_i ^ (x_i - 1) f + e_i . (1 - 1/x_i) f, and the case of three turns, Q(omega)
import itertools
import numpy as np, mpmath as mp
iv=np.linalg.inv
def parts(g):
    """e_i wedge and e_i dot on all multivectors of d letters with inner products g"""
    d=len(g); B=[s for k in range(d+1) for s in itertools.combinations(range(d),k)]; ix={s:i for i,s in enumerate(B)}; W,C=np.zeros((2,d,2**d,2**d))
    for i in range(d):
        for s in B:
            if i not in s: W[i][ix[tuple(sorted(s+(i,)))],ix[s]]=(-1)**sum(j<i for j in s)
            for p,j in enumerate(s): C[i][ix[s[:p]+s[p+1:]],ix[s]]+=(-1)**p*g[i][j]
    return W,C
def D(xs,g):
    W,C=parts(g); n=np.eye(len(xs[0])); return sum(np.kron(W[i],x-n)+np.kron(C[i],n-iv(x)) for i,x in enumerate(xs))
if __name__=='__main__':
    r=np.random.default_rng(0); n=np.eye(6); ph=lambda d:[np.diag(np.exp(2j*np.pi*r.random(6))) for _ in range(d)]; sq=lambda a:a@a.conj()
    for d in (1,2,3,4):
        ok=0
        for _ in range(10): xs=ph(d); M=D(xs,np.eye(d)); ok+=np.allclose(M@M,np.kron(np.eye(2**d),-sum(sq(n-x) for x in xs)))
        print(f'perpendicular letters, d={d}: D^2 = -sum |1-x|^2 in {ok} of 10')
    for a in (1e-2,1e-4):
        k=(.7,-.4,1.1); W,C=parts(np.eye(3)); print('translations of size',a,': distance of D/a from the geometric derivative',round(abs(D([np.array([[np.exp(1j*a*q)]]) for q in k],np.eye(3))/a-sum(1j*q*(w+c) for q,w,c in zip(k,W,C))).max(),6))
    w=np.exp(2j*np.pi/3); X=np.diag([1,w,w*w]); Y=np.roll(np.eye(3),1,0); o=np.eye(3); S=D([X,Y],np.eye(2)); S=S@S
    print('xy = w yx, D^2 on a scalar: number part',np.allclose(S[:3,:3],X+iv(X)+Y+iv(Y)-4*o),'; e1^e2 part is xy - yx',np.allclose(S[9:,:3],X@Y-Y@X))
    print('--- three turns: r x 1/r = y, r y 1/r = 1/(xy); x and y at 120 degrees')
    f=lambda v:(-v[1],v[0]-v[1]); v=(1,0); print('x -> y -> 1/(xy) -> x in exponents:',[v,f(v),f(f(v)),f(f(f(v)))]); N2=lambda v:v[0]**2-v[0]*v[1]+v[1]**2
    print('s^2 - st + t^2 is kept by the turn:',all(N2(f((a,b)))==N2((a,b)) for a in range(-9,10) for b in range(-9,10)))
    g=np.array([[1,-.5],[-.5,1]]); W,C=parts(g); e1,e2=W[0]+C[0],W[1]+C[1]; m=e1@e2; I=(e1@e2-e2@e1)/2; u=np.eye(4)
    print('omega = e1e2: omega^2+omega+1 = 0',np.allclose(m@m+m+u,0),'; I = omega+1/2',np.allclose(I,m+u/2),'; I^2 = -3/4',np.allclose(I@I,-.75*u))
    # D takes the reciprocal letters. The neighbours x and xy are at 60 degrees, with inner products 1 and 1/2
    G=np.linalg.inv([[1,.5],[.5,1]]); ok=0
    for _ in range(10): x,y=ph(2); M=D([x,x@y],G); six=x+iv(x)+y+iv(y)+x@y+iv(x@y); ok+=np.allclose(M@M,np.kron(u,2/3*(six-6*n)))
    print(f'D^2 = 2/3 (sum of the six neighbours - 6) in {ok} of 10')
    a=1e-3; k=np.array([.7,-.4]); P=[k@np.array(q) for q in ((1,0),(.5,3**.5/2))]; M=D([np.array([[np.exp(1j*a*q)]]) for q in P],G); print('small translations: D^2/a^2 =',round(float((M@M)[0,0].real)/a**2,6),'; -|k|^2 =',round(-float(k@k),6))
    N=400; R=range(-24,25); c={}
    for s in R:
        for t in R: q=s*s-s*t+t*t; c[q]=c.get(q,0)+1
    chi=lambda d:(0,1,-1)[d%3]; print('vectors of squared length 5 and 7:',c.get(5,0),c.get(7,0),'; 6 sum chi(d) over d|m:',sum(c.get(m,0)==6*sum(chi(d) for d in range(1,m+1) if m%d==0) for m in range(1,N+1)),'of',N)
    # resistance between 1 and x^k on the triangular grid; (6-2c)^2 - 8(1+c) = 4(1-c)(7-c) with c = cos a
    mp.mp.dps=25; q=lambda a:mp.sqrt((1-mp.cos(a))/(7-mp.cos(a))); R1=mp.quad(q,[0,mp.pi])/mp.pi; R2=mp.quad(lambda a:2*(1+mp.cos(a))*q(a),[0,mp.pi])/mp.pi
    L=mp.nsum(lambda k:1/((3*k+1)*(3*k+2)),[0,mp.inf]); print('L(1,chi_-3) = 1 - 1/2 + 1/4 - 1/5 + ... =',mp.nstr(L,18),'; pi/(3 sqrt3) =',mp.nstr(mp.pi/(3*mp.sqrt(3)),18))
    print('resistance to x:',mp.nstr(R1,18),'; to x^2:',mp.nstr(R2,18),'; 8/3 - 4/(3 L) =',mp.nstr(mp.mpf(8)/3-4/(3*L),18))
