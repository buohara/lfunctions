"""Kitaev honeycomb: flux-free and all -1 (pi-flux) ground-state energies. Run time ~1 min.
Convention: H = -J sum_<jk> sigma^a_j sigma^a_k, J=1, isotropic. Majorana hopping M (A->B, entries u_jk = +-1);
E per unit cell (2 sites, 1 hexagon) = -(1/Ncell) * sum of singular values of M.
(a) real-space torus check of both patterns, (b) the W formula E_pi = -<sqrt(3+r)>/sqrt2, (c) 1D integrals to 40 digits."""
import numpy as np, sys
from mpmath import mp, mpf, sqrt, pi, gamma, cbrt, quad, asin, sin, cos, nstr, pslq
L=int(sys.argv[1]) if len(sys.argv)>1 else 48
def energy(L, pi_flux):
    N=L*L; M=np.zeros((N,N)); idx=lambda a,b:(a%L)*L+(b%L)
    for a in range(L):
        for b in range(L):
            m=idx(a,b)                      # B(m) row; A columns
            M[m,idx(a,b)]+=1                # z
            M[m,idx(a+1,b)]+=1              # x
            M[m,idx(a,b+1)]+=(-1)**a if pi_flux else 1   # y, sign (-1)^{m1}: hexagon product -1
    return -np.linalg.svd(M,compute_uv=False).sum()/N
# hexagon flux check: product of signs of y-bonds at m=n-a2 and m=n+a1-a2 (x,z bonds +1)
print('hexagon product (pi pattern):', (-1)**0*(-1)**1)
for pf in (False,True): print(f'L={L} torus, pi_flux={pf}: E/cell =', energy(L,pf))
# k-space for the doubled cell, compared with the W formula on the same grid
n=600; t=2*np.pi*(np.arange(n)+0.5)/n; K1,K2=np.meshgrid(t,t,indexing='ij')
x=np.exp(1j*K1); y=np.exp(1j*K2)
# cells (2j, b) and (2j+1, b): B rows (even,odd), A cols (even,odd); X = e^{i k1} shift by 2 cells in a
M=np.zeros(K1.shape+(2,2),complex)
M[...,0,0]=1+y; M[...,0,1]=1; M[...,1,1]=1-y; M[...,1,0]=x
sv=np.linalg.svd(M,compute_uv=False).sum(-1)
print('k-grid pi-flux E/hexagon', -sv.mean()/2)
r=np.abs(1+np.exp(1j*K1)+np.exp(1j*K2))
print('W formula -<sqrt(3+r)>/sqrt2 on grid', -np.sqrt(3+r).mean()/np.sqrt(2), '  flux-free -<r>', -r.mean())
mp.dps=45
def ag3(x):
    a,b=mpf(1),x
    while abs(a-b)>mpf(10)**(-43): a,b=(a+2*b)/3,cbrt(b*(a*a+a*b+b*b)/3)
    return a
def p3(r):
    s=r*r; x=3*cbrt((1-s)**2)/(3+s)
    return mpf(0) if x<mpf(10)**(-40) else 2*sqrt(3)/pi*r/(3+s)/ag3(x)
t0=asin(mpf(1)/3); R=lambda t:3*sin(t)
av=lambda F: quad(lambda t:p3(R(t))*3*cos(t)*F(R(t)),[0,t0,pi/2])
W1=av(lambda r:r); Wm1=av(lambda r:1/r if r else 0)
cf=3*cbrt(2)/16*gamma(mpf(1)/3)**6/pi**4+27*cbrt(4)/4*gamma(mpf(2)/3)**6/pi**4
print('<r>        ',nstr(W1,40)); print('closed form',nstr(cf,40),' diff',nstr(W1-cf,3))
Epi=-av(lambda r:sqrt(3+r))/sqrt(2)
print('E_pi/hex   ',nstr(Epi,40)); print('E_pi-E_0   ',nstr(Epi+W1,40))
g1=gamma(mpf(1)/3)**6/pi**4; g2=gamma(mpf(2)/3)**6/pi**4
print('PSLQ [E_pi*sqrt2, 1, g1, g2, sqrt3 g1, sqrt3 g2, sqrt3]:',pslq([Epi*sqrt(2),1,g1*cbrt(2),g2*cbrt(4),sqrt(3),sqrt(3)*g1*cbrt(2),sqrt(3)*g2*cbrt(4)],maxcoeff=10**5,maxsteps=10**6))
print('<1/r>',nstr(Wm1,30))
