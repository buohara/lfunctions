# points as group elements: I = (xy - yx)/2 for two points x, y, and its largest size in SU(n)
import numpy as np
r=np.random.default_rng(3)
def su(n,m):
    q,R=np.linalg.qr(r.normal(size=(m,n,n))+1j*r.normal(size=(m,n,n))); g=np.einsum('kii->ki',R); q=q*(g/abs(g))[:,None,:]
    return q*np.exp(-1j*np.angle(np.linalg.det(q))/n)[:,None,None]
size=lambda x,y:np.linalg.svd(.5*(x@y-y@x),compute_uv=False)[...,-1]        # the least size of I over all states
X,Y=su(2,2000),su(2,2000); I=.5*(X@Y-Y@X); v=size(X,Y); print('SU(2): I^2 = -(size)^2 for 2000 random pairs:',np.allclose(I@I,-(v**2)[:,None,None]*np.eye(2)))
for n in range(2,8):
    X,Y=su(n,20000),su(n,20000); z=np.exp(2j*np.pi*(n//2)/n); C=np.diag(z**np.arange(n)); S=np.roll(np.eye(n),1,0)
    print(f'SU({n}): largest of 20000 random pairs {float(size(X,Y).max()):.4f}; bound {1. if n%2==0 else np.cos(np.pi/2/n):.6f}; pair with xy = z yx {float(size(C,S)):.6f}')
w=np.exp(2j*np.pi/3); C=np.diag([1,w,w*w]); S=np.roll(np.eye(3),1,0); I=.5*(C@S-S@C); J=I@I@I
print('SU(3): I^3 is a number:',np.allclose(J,J[0,0]*np.eye(3)),complex(np.round(J[0,0],6)),'; (sqrt3/2)^3 =',round((3**.5/2)**3,6))
