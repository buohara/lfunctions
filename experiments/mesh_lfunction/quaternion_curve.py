"""The quaternions as the gauge group of one D: exact identities on the curve q(u, v) = u^4 + 2 l u^2 v^2 + v^4 = 1.

i: (u, v) -> (iu, -iv) and j: (u, v) -> (v, -u) keep q, s = u^2 v^2 and w = uv(u^4 - v^4), and
w^2 = s (1 - 2(l+1)s)(1 - 2(l-1)s) on q = 1.  With u' = dq/dv, v' = -dq/du the doublet solves psi'' = -(16 l + 48(1 - l^2) s) psi.
The last line checks the older form, the move by a point of order 2 on y^2 = (x-e1)(x-e2)(x-e3).
Run:  python3 quaternion_curve.py      (a few seconds)
"""
from sympy import *
u,v,l,r,x,y=symbols('u v l r x y'); q=u**4+2*l*u**2*v**2+v**4
sub=lambda f,a,b: expand(f.subs({u:a,v:b},simultaneous=True))
print('q invariant under i, j:',expand(sub(q,I*u,-I*v)-q)==0, expand(sub(q,v,-u)-q)==0)
s=u**2*v**2; w=u*v*(u**4-v**4)
print('s, w invariant:',[expand(sub(f,*g)-f)==0 for f in (s,w) for g in ((I*u,-I*v),(v,-u))])
print('lower curve, homogeneous:',expand(w**2-s*(q-2*(l+1)*s)*(q-2*(l-1)*s))==0)
d=lambda f: diff(f,u)*diff(q,v)-diff(f,v)*diff(q,u)
print('Wronskian = -4q:',expand(u*d(v)-v*d(u)+4*q)==0)
P=16*l*q+48*(1-l**2)*s
print("psi'' = -P psi:",expand(d(d(u))+P*u)==0,expand(d(d(v))+P*v)==0)
print("s' = -8w:",expand(d(s)+8*w)==0)
print('d commutes with i, j:',[expand(sub(d(f),*g)-d(sub(f,*g)))==0 for f in (u,v) for g in ((I*u,-I*v),(v,-u))])
e1,e2,e3=symbols('e1:4'); f=(x-e1)*(x-e2)*(x-e3); K=(e1-e2)*(e1-e3)
X=e1+K/(x-e1)
print('older form, y -> -K y/(x-e1)^2 on the curve:',simplify(f.subs(x,X)-K**2*f/(x-e1)**4)==0)
