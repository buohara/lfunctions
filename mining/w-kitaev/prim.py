"""Primitive cells of ths and srs, bipartition, Bloch matrix M(x1,x2,x3) with uniform A->B signs (sympy); ~30 s"""
import numpy as np, itertools, sympy as sp, pickle, sys
from ase.spacegroup import crystal
from nets3d import build, kgrid, energy
P=np.array([[-.5,.5,.5],[.5,-.5,.5],[.5,.5,-.5]])   # bcc primitive vectors, conventional fractional coords
Pinv=np.linalg.inv(P)
def primitive(name):
    if name=='srs': at=crystal('C',[(1/8,1/8,1/8)],spacegroup=214,cellpar=[2.82843]*3+[90]*3)
    else: at=crystal('C',[(0,0.75,0.03118)],spacegroup=141,setting=2,cellpar=[1.88635,1.88635,5.32920,90,90,90])
    F=at.get_scaled_positions(); C=at.cell.array
    sites=[]
    for f in F:
        g=f@Pinv; g=g-np.floor(g+1e-6)
        if not any(np.allclose(g,s,atol=1e-4) for s in sites): sites.append(g)
    n=len(sites); bonds=[]
    for i in range(n):
        for j in range(n):
            for R in itertools.product(range(-2,3),repeat=3):
                d=np.linalg.norm(((sites[j]+R)@P - sites[i]@P)@C)
                if abs(d-1)<0.02 and i<j or (abs(d-1)<0.02 and i==j and R>(0,0,0)): bonds.append((i,j,R))
    return n,bonds
x=sp.symbols('x1:4')
for name in sys.argv[1:] or ['ths','srs']:
    n,bonds=primitive(name); print(name,'primitive sites',n,'bonds',bonds)
    # bipartition by BFS
    col={0:0}; ok=True; changed=True
    while changed:
        changed=False
        for i,j,R in bonds:
            for a,b in ((i,j),(j,i)):
                if a in col and b not in col: col[b]=1-col[a]; changed=True
                elif a in col and b in col and col[a]==col[b]: ok=False
    print(' bipartite:',ok, col)
    print(' uniform-sign energy E/site grid 24:',energy(n,bonds,[1 if col.get(i,0)==0 else -1 for i,j,R in bonds],kgrid(24)))
    if ok:
        A=[i for i in range(n) if col[i]==0]; B=[i for i in range(n) if col[i]==1]
        M=sp.zeros(len(B),len(A))
        for i,j,R in bonds:
            mono=sp.Mul(*[x[k]**R[k] for k in range(3)])
            if col[i]==0: M[B.index(j),A.index(i)]+=mono
            else: M[B.index(i),A.index(j)]+=1/mono
        print(' M =',M); print(' det M =',sp.factor(sp.expand(M.det())))
    pickle.dump((n,bonds),open(f'prim_{name}.pkl','wb'))
