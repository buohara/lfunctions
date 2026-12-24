"""Search weight-3 newforms (any character, dim<=4) whose trace a_p is congruent mod p to the new part Z-Y of the
pi-flux count at p = 17,41,73,89,97 (p = 1 mod 8) and is 0 mod p at the other primes 5..113. Also tests 24.3.h.a on Y for p<=113."""
from route import identify
ZY={5:5,7:21,11:-11,13:-13,17:23,19:19,23:115,29:29,31:93,37:-37,41:95,43:43,47:235,53:53,59:-59,61:-61,67:67,71:355,73:465,79:237,83:-83,89:143,97:777}
Y={5:-3,7:11,11:-21,13:-13,17:51,19:-19,23:69,29:21,31:131,37:-37,41:123,43:-43,47:141,53:-147,59:-69,61:-61,67:-67,71:213,73:269,79:179,83:51,89:267,97:101}
chi8=lambda p: 1 if p%8 in (1,7) else -1
tr=identify._query("SELECT traces[1:100] FROM mf_newforms WHERE label='24.3.h.a'",())[0][0]; tr=[int(t) for t in tr]
print('Y = a_p(24.3.h.a) + p(1+2chi_8):', sum(Y[p]==tr[p-1]+p*(1+2*chi8(p)) for p in Y),'of',len(Y))
hits=[]
for N in [2**k*3**j for k in range(0,10) for j in range(0,4) if 2**k*3**j<=6912]:
    rows=identify._query("SELECT label, dim, traces[1:100] FROM mf_newforms WHERE weight=3 AND level=%s AND dim<=16",(N,))
    for lab,dim,t in rows or []:
        t=[int(a) for a in t]
        if all((ZY[p]-t[p-1])%p==0 for p in ZY) or all((ZY[p]+t[p-1])%p==0 for p in ZY): hits.append((lab,dim,[t[p-1] for p in (17,41,73,89,97)]))
print('hits:',hits)
