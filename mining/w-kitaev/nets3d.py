"""3D Kitaev models on srs (hyperoctagon, (10,3)a) and ths (hyperhoneycomb, (10,3)b) from RCSR coordinates via ase.
Conventional cell (8 sites each). Search all 2^12 bond-sign patterns on a coarse k-grid, then refine the lowest.
E per site = -(1/Nsites) <sum of positive eigenvalues of h(k)>, h_ij = i u_ij e^{ik.R}. Same formula gives
honeycomb -0.787298618775946829 per site. Run time ~3-5 min."""
import numpy as np, itertools, sys
from ase.spacegroup import crystal
def build(name):
    if name=='srs': at=crystal('C',[(1/8,1/8,1/8)],spacegroup=214,cellpar=[2.82843]*3+[90]*3)
    else: at=crystal('C',[(0,0.75,0.03118)],spacegroup=141,setting=2,cellpar=[1.88635,1.88635,5.32920,90,90,90])
    F=at.get_scaled_positions(); C=at.cell.array; n=len(F); bonds=[]
    for i in range(n):
        for j in range(n):
            for R in itertools.product((-1,0,1),repeat=3):
                d=np.linalg.norm((F[j]+R-F[i])@C)
                if abs(d-1.0)<0.02 and (j,R)!=(i,(0,0,0)):
                    if (i,j,R) not in [(b[1],b[0],tuple(-np.array(b[2]))) for b in bonds]: bonds.append((i,j,R))
    return n,bonds
def kgrid(m):
    t=2*np.pi*(np.arange(m)+0.5)/m; return np.array(np.meshgrid(t,t,t,indexing='ij')).reshape(3,-1).T
def energy(n,bonds,u,K):
    H=np.zeros((len(K),n,n),complex)
    for (i,j,R),s in zip(bonds,u):
        ph=np.exp(1j*K@np.array(R)); H[:,i,j]+=1j*s*ph; H[:,j,i]+=-1j*s*np.conj(ph)
    ev=np.linalg.eigvalsh(H); return -np.where(ev>0,ev,0).sum(1).mean()/n
for name in sys.argv[1:] or ['ths','srs']:
    n,bonds=build(name); deg=np.bincount([b[0] for b in bonds]+[b[1] for b in bonds],minlength=n)
    print(name,'sites',n,'bonds',len(bonds),'degrees',set(deg.tolist()))
    K=kgrid(8); res=[]
    for u in itertools.product((1,-1),repeat=len(bonds)-1):
        u=(1,)+u; res.append((energy(n,bonds,u,K),u))
    res.sort(); vals=sorted(set(round(e,6) for e,_ in res)); print(' distinct coarse energies (lowest 6):',vals[:6])
    best=res[0][1]; print(' best pattern',best)
    for m in (24,40): print(f'  grid {m}^3: E/site =',energy(n,bonds,best,kgrid(m)))
    np.save(f'best_{name}.npy',np.array(best)); 
    import pickle; pickle.dump((n,bonds,best),open(f'net_{name}.pkl','wb'))
