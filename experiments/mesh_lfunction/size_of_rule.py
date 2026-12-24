"""The least value of D.D = sum (k_i + A_i)^2 over real k when A satisfies [A1, A2] = i A3 in cyclic order.

First the irreducible A of dimension d = 1 to 8, against (d - 1)/2, with the rank of [A1, A2].  Then t A for the doublet, where the rule holds
only at t = 0 and t = 1.  Then sums of irreducible pieces of dimension 2 to 4 in a random frame, against 1/2 or more.
Run:  python3 size_of_rule.py      (a few seconds)
"""
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(3)
def ang(n):
    j=(n-1)/2; m=j-np.arange(n); p=np.diag(np.sqrt(j*(j+1)-m[1:]*(m[1:]+1)),1); return np.array([(p+p.T)/2,(p-p.T)/2j,np.diag(m)],complex)
def least(A,starts=12):
    n=A.shape[1]
    def f(k):
        H=sum((k[i]*np.eye(n)+A[i])@(k[i]*np.eye(n)+A[i]) for i in range(3)); w,v=np.linalg.eigh(H); v=v[:,0]
        return w[0],np.array([2*(k[i]+(v.conj()@A[i]@v).real) for i in range(3)])
    return min(minimize(f,rng.normal(size=3)*n/2,jac=True,method='BFGS',options=dict(gtol=1e-11)).fun for _ in range(starts))
def rule(A): return max(abs(A[i]@A[j]-A[j]@A[i]-1j*A[k]).max() for i,j,k in ((0,1,2),(1,2,0),(2,0,1)))<1e-10
if __name__=='__main__':
    print('d, least value, (d-1)/2, rank of [A1,A2]')
    for d in range(1,9): A=ang(d); print(d,f'{least(A):.9f}',(d-1)/2,np.linalg.matrix_rank(A[0]@A[1]-A[1]@A[0],tol=1e-9))
    print('t, least value for t A, rank, rule')
    for t in (1,.5,.1,.01,0): A=t*ang(2); print(t,f'{least(A):.9f}',np.linalg.matrix_rank(A[0]@A[1]-A[1]@A[0],tol=1e-12),rule(A))
    ok=0
    for _ in range(100):
        ds=rng.integers(2,5,size=rng.integers(1,4)); N=ds.sum(); A=np.zeros((3,N,N),complex); o=0
        for d in ds: A[:,o:o+d,o:o+d]=ang(d); o+=d
        q=np.linalg.qr(rng.normal(size=(N,N))+1j*rng.normal(size=(N,N)))[0]; A=q@A@q.conj().T
        ok+=rule(A) and abs(least(A,30)-(ds.min()-1)/2)<1e-7
    print('sums of pieces in a random frame, least value (smallest d - 1)/2:',ok,'of 100')
