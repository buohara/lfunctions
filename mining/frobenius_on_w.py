# Frobenius at p on a character of W with xy = z yx: entrywise s(zeta)=zeta^p keeps the step x, sends the wave y to y^p, and z to z^p.
import sympy as sp, numpy as np
ok=tot=0
for n in (3,4,5,6,7,8,9,11):
    for p in (2,3,5,7,11,13):
        if sp.gcd(p,n)!=1: continue
        E=lambda a: np.exp(2j*np.pi*a/n); x=np.roll(np.eye(n),-1,0); y=np.diag([E(j) for j in range(n)]); sy=np.diag([E(p*j) for j in range(n)])   # sy = s applied to the entries of y
        ok+=np.allclose(sy,np.linalg.matrix_power(y,p)) and np.allclose(x@sy,E(p)*sy@x); tot+=1
print('s(x)=x, s(y)=y^p, s(z)=z^p:',ok,'of',tot)
# the energies: characteristic polynomial of x+1/x+y+1/y at flux 1/5 and 2/5 are swapped by sqrt5 -> -sqrt5
E=sp.symbols('E')
def poly(a,n):
    x=np.roll(np.eye(n),-1,0); y=np.diag(np.exp(2j*np.pi*a*np.arange(n)/n)); H=x+x.T+y+y.conj().T; return np.poly(np.linalg.eigvalsh(H))
P1,P2=poly(1,5),poly(2,5); s=5**.5
for c1,c2 in zip(P1,P2): r,q=(c1+c2)/2,(c1-c2)/(2*s); print(f'{c1:12.6f} {c2:12.6f}  = {r:.6f} +- {q:.6f} sqrt5')
