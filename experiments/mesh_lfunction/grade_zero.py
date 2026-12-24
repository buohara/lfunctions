"""Which constant A give D = sum e_i (k_i + A_i) a zero on a real wave of one pure grade r?

On a wave a of grade r, |Da|^2 = |D^a|^2 + |D.a|^2, curvature kept.  Grade 0 gives D.D.  For grade 1 also the operator
of the field's own small waves, |Da|^2 + <a_i, [A_i, A_j] a_j>, which has the commutator twice.
SU(2) in space: rotations of space and of the group bring every constant A to A_i = a_i T_i, so three numbers cover all.
Run:  python3 grade_zero.py      (about 10 seconds)
"""
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
from itertools import combinations
from multiprocessing import Pool
from scipy.optimize import minimize
from zero_wave import spin,herm
def cliff(d):
    e=[]
    for i in range(d):
        m=np.zeros((2**d,2**d))
        for b in range(2**d): m[b^(1<<i),b]=(-1)**bin(b&((1<<i)-1)).count('1')
        e.append(m)
    return np.array(e)
def forms(A,r):
    """quadratic form H(k) = H0 + sum k_i H1_i + k^2, on grade r (None: all grades), and the field's own form"""
    d,n=len(A),A.shape[1]; e=cliff(d); g=[b for b in range(2**d) if r is None or bin(b).count('1')==r]
    E=[np.kron(x[:,g],np.eye(n)) for x in e]; M=sum(np.kron(e[i][:,g],A[i]) for i in range(d))
    H0=M.conj().T@M; H1=np.array([x.T@M+M.conj().T@x for x in E]); return H0,H1
def own(A):
    H0,H1=forms(A,1); d,n=len(A),A.shape[1]; C=np.zeros((d*n,d*n),complex)
    for i in range(d):
        for j in range(d): C[i*n:i*n+n,j*n:j*n+n]=A[i]@A[j]-A[j]@A[i]
    return H0+C,H1
def least(F,A,starts=24,seed=0):
    H0,H1=F; rng=np.random.default_rng(seed); n=A.shape[1]
    def f(k):
        w,v=np.linalg.eigh(H0+np.tensordot(k,H1,1)); v=v[:,0]
        return w[0]+k@k,np.einsum('a,iab,b->i',v.conj(),H1,v).real+2*k
    best=9e9
    for _ in range(starts):
        v=rng.normal(size=n)+1j*rng.normal(size=n); v/=np.linalg.norm(v)
        if _%2: u=rng.normal(size=len(A)); v=np.linalg.eigh(np.tensordot(u,A,1))[1][:,-1]
        k=-np.einsum('a,iab,b->i',v.conj(),A,v).real
        best=min(best,minimize(f,k+.05*rng.normal(size=len(A)),jac=True,method='BFGS',options=dict(gtol=1e-10)).fun)
    return best
def su2(job):
    n,a=job; A=np.array([x*t for x,t in zip(a,spin(n))])
    return n,a,[least(forms(A,r),A) for r in (0,1,None)]+[least(own(A),A)]
def rand(job):
    d,n,t=job; r=np.random.default_rng(1000*d+100*n+t); A=np.array([(lambda m:(m+m.conj().T)/2)(r.normal(size=(n,n))+1j*r.normal(size=(n,n))) for _ in range(d)])
    return d,n,[least(forms(A,g),A,12) for g in range(d//2+1)]+[least(own(A),A,12)]
def su3(t):
    """three random directions of SU(3) in its own eight, A_i = sum c_ia ad T_a"""
    B=[]
    for i in range(3):
        for j in range(i):
            for z in (1,1j): m=np.zeros((3,3),complex); m[i,j]=z; m[j,i]=np.conj(z); B.append(m/2**.5)
    B+=[np.diag([1,-1,0])/2**.5+0j,np.diag([1,1,-2])/6**.5+0j]; T=np.array(B)
    c=np.einsum('iab,kbc->ikac',T,T); c=c-c.transpose(1,0,2,3); ad=np.einsum('jca,ikac->ijk',T,c)
    A=np.tensordot(np.random.default_rng(t).normal(size=(3,8)),ad,1)
    return [least(forms(A,g),A,40) for g in (0,1)]+[least(own(A),A,20)]
if __name__=='__main__':
    tri=[(1,0,0),(1,.25,0),(1,.5,0),(1,.75,0),(1,1,0),(1,.25,.25),(1,.5,.25),(1,.5,.5),(1,.75,.5),(1,1,.25),(1,1,.5),(1,1,.75),(1,.75,.75),(1,1,1)]
    with Pool(8) as pool:
        print('SU(2) in space, A_i = a_i T_i     least of |Da|^2: grade 0, grade 1, all grades | own waves')
        for n,a,v in pool.imap(su2,[(n,a) for n in (2,3) for a in tri]): print(n,a,' '.join(f'{x:+.6f}' for x in v),flush=True)
        res=pool.map(rand,[(d,n,t) for d,n in ((2,2),(2,3),(3,2),(3,3),(3,4),(4,2),(4,3)) for t in range(12)],chunksize=1)
        r3=np.array(pool.map(su3,range(10),chunksize=1))
    print('SU(3), its own eight, 3 directions: least by grade 0, 1 over 10 random A',r3.min(0)[:2],'; own waves below 0:',int((r3[:,2]<-1e-6).sum()),'of 10')
    for d,n in sorted({x[:2] for x in res}):
        v=np.array([x[2] for x in res if x[:2]==(d,n)])
        print(f'random A, {d} directions, n = {n}: least > 1e-6 by grade 0..{d//2}:',[int((v[:,g]>1e-6).sum()) for g in range(d//2+1)],'of 12; smallest',np.round(v[:,:-1].min(0),5),'; own waves below 0:',int((v[:,-1]<-1e-6).sum()))
