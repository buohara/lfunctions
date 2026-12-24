"""The conductor of the residue a b a^-1 b^-1 in the characters of SU(2) of dimension 1 to 7: rank of the residue less 1.

For the pair i, j, whose words are the 8 quaternions, and for 200 random pairs.
Run:  python3 su2_conductor.py      (a second)
"""
import numpy as np
from math import factorial as f
rng=np.random.default_rng(0)
def ang(n):
    j=(n-1)/2; m=j-np.arange(n); p=np.diag(np.sqrt(j*(j+1)-m[1:]*(m[1:]+1)),1); return np.array([(p+p.T)/2,(p-p.T)/2j,np.diag(m)],complex)
def rep(n,x):
    w,v=np.linalg.eigh(np.tensordot(x,ang(n),1)); return v@np.diag(np.exp(1j*w))@v.conj().T
def c(n,x,y):
    A,B=rep(n,x),rep(n,y); return np.linalg.matrix_rank(A@B@np.linalg.inv(A)@np.linalg.inv(B)-np.eye(n),tol=1e-8)
print('i, j:',[c(n,np.array([np.pi,0,0]),np.array([0,np.pi,0])) for n in range(1,8)])
from collections import Counter
print('200 random pairs:',Counter(tuple(int(c(n,x,y)) for n in range(1,8)) for x,y in rng.uniform(-5,5,(200,2,3))))
