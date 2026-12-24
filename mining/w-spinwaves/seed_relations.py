src=open('seed_closed.py').read().split("print('norm'")[0].replace('mp.dps=48','mp.dps=130').replace('(-46)','(-128)').replace('(-44)','(-126)'); exec(src)
a=av(lambda t:p3(R(t))*R(t)); c=av(lambda t:p3(R(t))*R(t)*9*cos(t)**2); b=av(lambda t:p3(R(t))/R(t) if R(t) else 2/(sqrt(3)*pi))
A=gamma(mpf(1)/8)**2*gamma(mpf(3)/8)**2/pi**3; m=(sqrt(18)/12*(a+9*b)-1)/2; w=c/sqrt(18)
print('triangular: <w> - [1 + 2m - 9 sqrt6 A/256 + 6 sqrt6/(pi^2 A)] =',nstr(w-(1+2*m-9*sqrt(6)*A/256+6*sqrt(6)/(pi**2*A)),5),' A',nstr(A,15),' m',nstr(m,30),' 1-<w>',nstr(1-w,20))
W=sqrt(6)*gamma(mpf(1)/24)*gamma(mpf(5)/24)*gamma(mpf(7)/24)*gamma(mpf(11)/24)/(32*pi**3); h=av(lambda t:3*p3(R(t))*cos(t)**2)
print('honeycomb: <w> - [7W/18 + 3/(pi^2 W)] =',nstr(h-(7*W/18+3/(pi**2*W)),5))
# ring of 5: Frobenius multiplies the wave number by p; the step and the wave are conjugate
import numpy as np
N=5; S=np.roll(np.eye(N),1,0); C=np.diag(np.exp(2j*np.pi*np.arange(N)/N)); print('step x wave = z wave x step:',np.allclose(S@C,np.exp(-2j*np.pi/N)*C@S)); print('freq k=1..4',[round(float(2-2*np.cos(2*np.pi*k/5)),6) for k in (1,2,3,4)],'k->2k:',[2*k%5 for k in (1,2,3,4)])
