# the proof that D has an inverse when the commutators are not 0: ED + DE = sum (2 - x_i - 1/x_i), with E = sum (e_i^ - e_i.), the part of D without G
# so (least -D.D)^2/4d <= least -D^2 <= least -D.D; proved in lean/CauchyCondition.lean. About 10 seconds.
import os
os.environ['OPENBLAS_NUM_THREADS']='2'
import numpy as np
from collections import deque
from scipy.optimize import minimize
from group_derivative import D, parts
from cauchy_condition import rep, Q
r=np.random.default_rng(0); T=lambda a:a.conj().T
def U(n): q,R=np.linalg.qr(r.normal(size=(n,n))+1j*r.normal(size=(n,n))); return q*(np.diag(R)/abs(np.diag(R)))
def dd(k,X): return 2*len(X)-np.linalg.eigvalsh(sum(np.exp(1j*a)*x+T(np.exp(1j*a)*x) for a,x in zip(k,X)))[-1]
def whole(k,X): M=D([np.exp(1j*a)*x for a,x in zip(k,X)],np.eye(len(X))); return np.linalg.eigvalsh(-M@M)[0]
def least(f,X,n=24): return min(minimize(f,r.uniform(-np.pi,np.pi,len(X)),args=(X,),method='Nelder-Mead',options=dict(maxiter=2000,xatol=1e-9,fatol=1e-13)).fun for _ in range(n))
def heis(n,k): w=np.exp(2j*np.pi*k/n); return [np.diag(w**np.arange(n)),np.roll(np.eye(n),1,0).astype(complex)]
def lengths(m):
    """x y = z y x with z^m = 1: for each power of z, the shortest word whose powers of x and of y both add to 0"""
    far={(0,0,0):0}; q=deque(far); out={0:0}
    while len(out)<m:
        a,b,c=q.popleft()
        for u in ((a+1,b,c),(a-1,b,c),(a,b+1,(c-a)%m),(a,b-1,(c+a)%m)):
            if u not in far:
                far[u]=far[a,b,c]+1; q.append(u)
                if u[:2]==(0,0): out.setdefault(u[2],far[u])
    return out
if __name__=='__main__':
    a=b=n0=0
    for d in (1,2,3,4):
        for n in (1,2,3,5):
            for _ in range(5):
                X=[U(n) for _ in range(d)]; B=r.normal(size=(d,d)); g=B@B.T; W,C=parts(g); w=np.linalg.solve(g,np.ones(d)); M=D(X,g); E=np.kron(sum(c*(p-q) for c,p,q in zip(w,W,C)),np.eye(n)); L=sum(2*np.eye(n)-x-T(x) for x in X)
                a+=np.allclose(E@M+M@E,np.kron(np.eye(2**d),L)); v=dd(np.zeros(d),X); s=whole(np.zeros(d),X); b+=v*v/(4*d)-1e-9<=s<=v+1e-9; n0+=1
    print(f'letters with any inner products, E = v^ - v. with v.e_i = 1: ED + DE = sum (2 - x - 1/x) in {a} of {n0}; perpendicular letters: v^2/4d <= -D^2 <= v with v = least -D.D in {b} of {n0}')
    X=heis(2,1); print('x^2 = y^2 = 1, xy = -yx, least over all c: -D.D',round(least(dd,X),10),'(4 - 2 sqrt2 =',round(4-8**.5,10),'); -D^2',round(least(whole,X),10),'(4 - 2 sqrt3 =',round(4-12**.5,10),')')
    print('least over all c, by (d, n): -D.D, -D^2, v^2/4d')
    for d in (3,4):
        for n in (2,3): X=[rep(q,n) for q in Q[d]]; v,s=least(dd,X),least(whole,X,12); print('  ',(d,n),round(v,5),round(s,5),round(v*v/4/d,5))
    print('xy = z yx, z^m = 1: longest word l, bound 2/l^2, least -D.D over every character with z not 1')
    for m in (2,3,4,6,8,12):
        l=max(lengths(m).values()); v=min(least(dd,heis(m//np.gcd(m,k),k//np.gcd(m,k)),6) for k in range(1,m)); print('  ',m,l,round(2/l**2,5),round(v,5),v>=2/l**2)
    print('z of infinite order, characters of dimension n: ',[(n,round(least(dd,heis(n,1),4),4)) for n in (5,10,20,40)])
    print('no rule on x, y: turns by t about two axes, 8 sin^2(t/4) against -D.D at c = 1:',[(t,round(8*np.sin(np.radians(t)/4)**2,5),round(dd((0,0),[rep((np.cos(np.radians(t)/2),np.sin(np.radians(t)/2),0,0),2),rep((np.cos(np.radians(t)/2),0,np.sin(np.radians(t)/2),0),2)]),5)) for t in (90,30,10)])
