"""Hyperhoneycomb, 0-flux: M = [[(1+X)/x2, 1],[1,(1+Y)/(x1 x3)]] after the unimodular change X=x1x3, Y=x2x3, Z=x1x2x3,
|det M| = |(1+X)(1+Y)-Z|, tr MM* = 2+|1+X|^2+|1+Y|^2.  E/site = -(1/4)<sqrt(2+a^2+b^2+2|ab - e^{i f}|)>,
a=|1+X|=2|cos(t1/2)|, b=|1+Y|. Posted formula (with 6 in place of 2+a^2+b^2) is evaluated too. ~1 min"""
import numpy as np
from scipy.integrate import quad
m=200; t=np.pi*(np.arange(m)+0.5)/m; c=2*np.cos(t/2)
f=np.pi*(np.arange(2000)+0.5)/2000
A,B,F=np.meshgrid(c,c,f,indexing='ij',sparse=True)
d=np.sqrt((A*B)**2+1-2*A*B*np.cos(F))
print('corrected formula E/site =', -np.sqrt(2+A**2+B**2+2*d).mean()/4)
print('posted formula    E/site =', -np.sqrt(6+2*d).mean()/4)
