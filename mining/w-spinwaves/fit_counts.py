"""Fit the character sums of counts_tri.txt by a_p of 8.3.d.a and characters times p and 1. Instant."""
import numpy as np
rows=[l.split() for l in open('counts_tri.txt')]
d=np.array([[float(r[i]) for i in (0,1,2,8,10,12,14,16)] for r in rows]); d=d[d[:,0]>3]
p,S,ap,m1,c2,cm2,c3,cm3=d.T
cols={'ap':ap,'ap*chi-1':ap*m1,'ap*chi3':ap*c3,'ap*chi-3':ap*cm3,'p':p,'p*chi-1':p*m1,'p*chi2':p*c2,'p*chi-2':p*cm2,'p*chi3':p*c3,'p*chi-3':p*cm3,'p*chi6':p*c2*c3,'p*chi-6':p*cm2*c3,'1':1+0*p,'chi-1':m1,'chi2':c2,'chi-2':cm2,'chi3':c3,'chi-3':cm3}
M=np.array(list(cols.values())).T
x,res,rk,_=np.linalg.lstsq(M,S,rcond=None); print('rank',rk,'primes',len(p))
for k,v in zip(cols,x):
    if abs(v)>1e-6: print(k,round(v,4))
print('max residual',np.abs(M@x-S).max())
