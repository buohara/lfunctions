"""The geometric D = sum e_i (k_i + A_i) with the field F kept: does it always have a real wave with the number 0?

D^2 = sum (k_i + A_i)^2 + sum_{i<j} e_i e_j [A_i, A_j].  Three tests, with A_i random n x n hermitian matrices:
  plane   D joins two halves by M = z + B, z = k1 + i k2, B = A1 + i A2: zeros at the eigenvalues of -B
  space   e_i = sigma_i.  At large k there are n negative numbers of 2n.  A real k with another count of negative numbers
          proves a zero between it and infinity, since the numbers move continuously with k
  4D      D joins two halves by M = (k0 + A0) + i sigma.(k + A): least singular value of M, minimised over real k
For comparison, the least value of D.D = sum (k_i + A_i)^2 for the same A.
Then space with A(x) varying from point to point, periodic, on the plane waves |n_i| <= N: two real waves with different
counts of negative numbers prove a zero between them.
Run:  python3 zero_wave.py      (about a minute)
"""
import os
os.environ.setdefault('OMP_NUM_THREADS','1')
from multiprocessing import Pool
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(1)
s=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
def herm(n):
    m=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)); return (m+m.conj().T)/2
def spin(n):                                   # the n-dimensional form of SU(2)
    j=(n-1)/2; m=j-np.arange(n); p=np.diag(np.sqrt(j*(j+1)-m[1:]*(m[1:]+1)),1)
    return np.array([(p+p.T)/2,(p-p.T)/2j,np.diag(m)],complex)
def D3(k,A): n=A.shape[1]; return sum(np.kron(s[i],k[i]*np.eye(n)+A[i]) for i in range(3))
def DD(k,A): n=A.shape[1]; return sum((k[i]*np.eye(n)+A[i])@(k[i]*np.eye(n)+A[i]) for i in range(len(A)))
def M4(k,A): n=A.shape[1]; return np.kron(np.eye(2),k[0]*np.eye(n)+A[0])+1j*D3(k[1:],A[1:])
def least(f,d,size,starts):
    best=(9e9,None)
    for _ in range(starts):
        r=minimize(f,rng.normal(size=d)*size,method='Nelder-Mead',options=dict(xatol=1e-11,fatol=1e-13,maxiter=4000))
        if r.fun<best[0]: best=(r.fun,r.x)
        if best[0]<1e-9: break
    return best
def crossing(A,tries=4000):
    """a real k where the count of negative numbers is not n"""
    n=A.shape[1]
    def g(k): e=np.linalg.eigvalsh(D3(k,A)); return min(e[n],-e[n-1])     # < 0 when the count is not n
    for _ in range(40):
        r=minimize(g,rng.normal(size=3)*1.5,method='Nelder-Mead',options=dict(xatol=1e-9,fatol=1e-12))
        if r.fun<-1e-9: return r.fun
    return r.fun
def gapDD(A): return least(lambda k:np.linalg.eigvalsh(DD(k,A))[0],len(A),1.,6)[0]

# A varying from point to point: SU(2), harmonics |q_i| <= 1, period 2 pi
def field(t):
    rng=np.random.default_rng(100+t); Aq={}
    for d in [(a,b,c) for a in (-1,0,1) for b in (-1,0,1) for c in (-1,0,1)]:
        if d<(0,0,0): continue
        c=(rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)))*.12
        if d==(0,0,0): c=c.real*2
        Aq[d]=np.einsum('ma,aij->mij',c,s/2); Aq[tuple(-x for x in d)]=np.einsum('ma,aij->mij',c.conj(),s/2)
    return Aq
def build(N,Aq):
    g=[(a,b,c) for a in range(-N,N+1) for b in range(-N,N+1) for c in range(-N,N+1)]; ix={q:i for i,q in enumerate(g)}
    H=np.zeros((len(g),4,len(g),4),complex)
    for q,i in ix.items():
        for d,a in Aq.items():
            j=ix.get((q[0]-d[0],q[1]-d[1],q[2]-d[2]))
            if j is not None: H[i,:,j,:]+=sum(np.kron(s[m],a[m]) for m in range(3))
        H[i,:,i,:]+=np.kron(sum(s[m]*q[m] for m in range(3)),np.eye(2))
    return H.reshape(4*len(g),-1),np.array([np.kron(np.eye(len(g)),np.kron(s[m],np.eye(2))) for m in range(3)])
def varying(t):
    """count of negative numbers less half the size, over the same 60 real waves and a search from the wave whose
    numbers come nearest to 0, at two cutoffs"""
    ks=np.random.default_rng(7).uniform(-.5,.5,(60,3)); out=[]
    for N in (1,2):
        H,K=build(N,field(t)); h=len(H)//2
        E=lambda k:np.linalg.eigvalsh(H+np.tensordot(k,K,1))
        g=lambda k:(lambda e:min(e[h],-e[h-1]))(E(k))           # < 0 when the count is not h
        o=[int((E(k)<0).sum())-h for k in ks]
        r=minimize(g,min(ks,key=g),method='Nelder-Mead',options=dict(maxfev=120))
        out.append(f'N = {N}: {sorted(set(o+[int((E(r.x)<0).sum())-h]))} least {r.fun:+.5f}')
    return f'space, varying A, sample {t}: counts less half, '+'; '.join(out)

if __name__=='__main__':
    ok=0
    for t in range(200):
        n=2+t%5; B=herm(n)+1j*herm(n); z=-np.linalg.eigvals(B)[0]
        ok+=np.linalg.svd(z*np.eye(n)+B)[1][-1]<1e-10
    print('plane, random A, n = 2..6: zero wave at',ok,'of 200')
    for n in (2,3,4,5,6):
        r=[(crossing(A),gapDD(A)) for A in (np.array([herm(n) for _ in range(3)]) for _ in range(20))]
        print(f'space, random A, n = {n}: count of negative numbers changes at {sum(x<-1e-9 for x,_ in r)} of 20; '
              f'D.D alone has least value > 0 at {sum(y>1e-6 for _,y in r)} of 20, smallest {min(y for _,y in r):.4f}')
    for n in (2,3,4,5):
        A=spin(n); print(f'space, A = the {n}-dimensional form of SU(2): crossing {crossing(A):.6f}, D.D least {gapDD(A):.6f}')
    for n in (2,3,4):
        v=[least(lambda k:np.linalg.svd(M4(k,A),compute_uv=False)[-1],4,1.,30)[0]
           for A in (np.array([herm(n) for _ in range(4)]) for _ in range(20))]
        print(f'4D, random A, n = {n}: least number below 1e-8 at {sum(x<1e-8 for x in v)} of 20, largest {max(v):.1e}')
    with Pool(6) as pool:
        for line in pool.imap(varying,range(6)): print(line,flush=True)
