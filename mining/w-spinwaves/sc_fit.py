"""Fit the sc counts S(p) (from sc_counts.py output pasted) by characters times p^2, p, 1; print residual / p^(3/2)."""
import numpy as np
S={5: -10, 7: 38, 11: 154, 13: -62, 17: -394, 19: 326, 23: 106, 29: -970, 31: 1574, 37: -1886, 41: -1354, 43: 2246, 47: 2314, 53: -2314, 59: 4378, 61: -3326, 67: 3590, 71: 6826, 73: -5870, 79: 5030, 83: 4474, 89: -6346, 97: -10766, 101: -6538, 103: 12518, 107: 6874, 109: -11966, 113: -17290, 127: 15974, 131: 16378, 137: -18250, 139: 16646}
lp=lambda a,p:0 if a%p==0 else (1 if pow(a%p,(p-1)//2,p)==1 else -1)
ps=[int(p) for p in sorted(S)]; s=np.array([S[p] for p in ps],float)
Ds=(1,-1,2,-2,3,-3,6,-6)
cols=[];names=[]
for e,tag in ((2,'p^2'),(1,'p'),(0,'1')):
    for D in Ds: cols.append([lp(D,p)*p**e for p in ps]); names.append(f'{tag}*chi{D}')
M=np.array(cols,float).T
x,*_=np.linalg.lstsq(M,s,rcond=None)
for n,v in zip(names,x):
    if abs(v)>0.05: print(n,round(v,3))
r=s-M@x; print("residual/p^1.5",np.round(r/np.array(ps,float)**1.5,2))
