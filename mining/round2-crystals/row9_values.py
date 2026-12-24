"""Row 9: the response R(E) = <1/(E - Delta)> against L(C_E x chi_-4, 1)/(2 pi), E = 5, 6, 7, 9, 10, 12 and 3. Run time: 5 s."""
import cypari, mpmath as mp
pari=cypari.pari; pari.set_real_precision(40); mp.mp.dps=40
pari('Et(t)=ellinit(ellfromeqn(x^2*y+x*y^2+x+y-t*x*y))')
for E in (5,6,7,9,10,12,3):
    R = 2/(mp.pi*E)*mp.ellipk(mp.mpf(16)/E**2) if E>4 else None
    if R is None:
        # inside band: real part of <1/(E-Delta+i0)>; use formula with k=4/E>1 : K(m>1) complex; take real part
        R = mp.re(2/(mp.pi*E)*mp.ellipk(mp.mpf(16)/E**2))
    e=pari(f'Et({E})'); tw=pari(f'ellinit(elltwist(Et({E}),-4))')
    L1=mp.mpf(str(pari.lfun(tw,1))); L0=mp.mpf(str(pari.lfun(e,1)))
    r1=(2*mp.pi*R/L1) if L1!=0 else None
    print(E, mp.nstr(R,20), 'ratio to L(twist,1)/2pi:', mp.identify(r1**2) if r1 else None, mp.nstr(r1,15) if r1 else '', ' L(E,1)=',mp.nstr(L0,8))
