# the element of SU(3) with four translations: how many coefficients the group allows, and what its square is
import numpy as np, itertools
s=np.zeros((8,3,3),complex)
for n,(i,j) in enumerate(((0,1),(0,2),(1,2))):
    a,b=((0,1),(3,4),(5,6))[n]; s[a][i,j]=s[a][j,i]=1; s[b][i,j]=-1j; s[b][j,i]=1j
s[2]=np.diag([1,-1,0]); s[7]=np.diag([1,1,-2])/np.sqrt(3); T=s/2
f=np.array([[[(-2j*np.trace((T[a]@T[b]-T[b]@T[a])@T[c])).real for c in range(8)] for b in range(8)] for a in range(8)])
print('sum of f^2 =',round((f**2).sum(),10),' /24 =',round((f**2).sum()/24,10))
# squared lengths kept by the turns: symmetric Q with R^t Q + Q R = 0 for every generator R
def kept(gens,n):
    B=[]; 
    for i in range(n):
        for j in range(i,n):
            Q=np.zeros((n,n)); Q[i,j]=Q[j,i]=1; B.append(Q)
    M=np.array([np.concatenate([(R.T@Q+Q@R).ravel() for R in gens]) for Q in B]).T
    return len(B)-np.linalg.matrix_rank(M,tol=1e-9)
su3=[f[a].T for a in range(8)]
eta=np.diag([1,-1,-1,-1.]); lor=[]
for i,j in itertools.combinations(range(4),2):
    R=np.zeros((4,4)); R[i,j]=1; R[j,i]=-eta[i,i]*eta[j,j]; lor.append(R)
Z=lambda A,B:np.block([[A,np.zeros((len(A),len(B)))],[np.zeros((len(B),len(A))),B]])
allg=[Z(L,np.zeros((8,8))) for L in lor]+[Z(np.zeros((4,4)),S) for S in su3]
print('coefficients allowed: 8 letters of SU(3)',kept(su3,8),'; 4 translations',kept(lor,4),'; all 12 letters',kept(allg,12))
# the part of SU(3): D = sum e_a X_a + (three-direction term), on the states of dimension 1, 3, 8
X1=np.array([[0,1],[1,0]],complex);Y1=np.array([[0,-1j],[1j,0]]);Z1=np.diag([1,-1]).astype(complex);I2=np.eye(2)
def kr(*m):
    r=np.eye(1)
    for q in m: r=np.kron(r,q)
    return r
e=[kr(*([Z1]*k),P,*([I2]*(3-k))) for k in range(4) for P in (X1,Y1)]
C3=sum(f[a,b,c]*e[a]@e[b]@e[c] for a in range(8) for b in range(8) for c in range(8) if abs(f[a,b,c])>1e-12)
for name,X in (('1',[np.zeros((1,1))]*8),('3',list(T)),('8',[-1j*f[a] for a in range(8)])):
    d=len(X[0]); D=sum(np.kron(e[a],X[a]) for a in range(8))-(1j/12)*np.kron(C3,np.eye(d))
    w=np.linalg.eigvalsh(D@D); print('state of dimension',name,': square between',round(w.min(),8),'and',round(w.max(),8))
print('(a^2+ab+b^2)/3 for a,b>=1:',sorted({round((a*a+a*b+b*b)/3,4) for a in range(1,6) for b in range(1,6)})[:8])
