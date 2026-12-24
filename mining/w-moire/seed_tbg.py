# chiral model D = [[dbar, a U],[a U(-), dbar]]: 1/a are the eigenvalues of T; hexagonal (Q(w)) and square (Q(i)) moire
import numpy as np
def T(n,N,k=0.37+0.21j):
    z=np.exp(2j*np.pi/n); q=[1j*z**m for m in range(n)] ; c=[z**m for m in range(n)]
    g1,g2=q[1]-q[0],q[-1]-q[0] ; R=range(-N,N+1); idx={(a,b):i for i,(a,b) in enumerate((a,b) for a in R for b in R)}; M=len(idx)
    G=np.array([a*g1+b*g2 for a,b in idx]); top=k+G; bot=k+q[0]+G; A=np.zeros((M,M),complex); B=np.zeros((M,M),complex)
    co=[]
    for m in range(n):
        d=q[m]-q[0]; ab=np.linalg.solve(np.array([[g1.real,g2.real],[g1.imag,g2.imag]]),[d.real,d.imag]); co.append(tuple(int(round(v)) for v in ab))
    for (a,b),i in idx.items():
        for m in range(n):
            j=idx.get((a+co[m][0],b+co[m][1]))
            if j is not None: B[j,i]+=c[m]/bot[j]; A[i,j]+=np.conj(c[m])**0*c[m]/top[i] if n==4 else c[m]/top[i]
    return A@B
for n in (3,4):
    for N in (8,12):
        P=T(n,N); ev=np.linalg.eigvals(P); ev=ev[np.argsort(-abs(ev))]; al=1/np.sqrt(ev[:8]+0j); t2=np.trace(P@P); t3=np.trace(P@P@P); t4=np.trace(P@P@P@P)
        u=np.pi/np.sqrt(3) if n==3 else np.pi
        print(f'n={n} N={N}: first alpha',np.round(al[:6],6),'\n   tr T^4,6,8 over',('pi/sqrt3' if n==3 else 'pi'),np.round([t2/u,t3/u,t4/u],6),flush=True)
