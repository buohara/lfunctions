"""D^p modulo p for D = d + A(x), A = the shift of n rows with x in the corner, n = 2..6 (B -> B' + A B, p times).

The derivative drops out. The characteristic equation is l^n = x^p, the n-th roots of x raised to the power p, with an
extra term where p = n + 1 and for n = 5, p = 3. At the root of the constant term the matrix is not 0 and its n-th power
is 0 when p >= n.
Run:  python3 nth_root_place.py      (a few seconds)
"""
from sympy import symbols, Poly, zeros, eye, GF
x,l=symbols('x l')
def red(M,p): return M.applyfunc(lambda e: Poly(e,x,modulus=p).as_expr())
def curv(n,p):
    A=zeros(n)
    for i in range(n-1): A[i,i+1]=1
    A[n-1,0]=x
    B=eye(n)
    for _ in range(p): B=red(B.diff(x)+A*B,p)
    return B
for n in range(2,7):
    for p in (3,5,7,11,13):
        B=curv(n,p)
        c=Poly((l*eye(n)-B).det(method='berkowitz'),l,x,modulus=p)
        c0=Poly(c.as_expr().subs(l,0),x,modulus=p)
        rts=[a for a in range(p) if c0.eval(a)%p==0]
        out=[]
        for a in rts:
            M=B.subs(x,a).applyfunc(lambda e:e%p); P=M; k=1
            while any(P) and k<n+1: P=(P*M).applyfunc(lambda e:e%p); k+=1
            out.append((a,'zero' if not any(M) else f'nilpotent, power {k}' if not any(P) else 'not nilpotent'))
        print(n,p,c.as_expr(),out, 'n mod p square roots:',[a for a in range(p) if (a*a-n)%p==0],flush=True)
