"""Find the weight-3 newform of the pi-flux quotient Y: a_p = 2(x^2-6y^2) if p=x^2+6y^2, -2(2x^2-3y^2) if p=2x^2+3y^2, 0 if (-24/p)=-1."""
from route import identify
ap={5:2,7:-10,11:-10,13:0,17:0,19:0,23:0,29:50,31:38,37:0}
for N in (24,48,72,96,144,192,288,576):
    rows=identify._query("SELECT label, dim, traces[1:40] FROM mf_newforms WHERE weight=3 AND level=%s AND dim<=2 ORDER BY label",(N,))
    for lab,dim,tr in rows or []:
        tr=[int(t) for t in tr]
        if all(tr[p-1]==a*dim or tr[p-1]==a for p,a in ap.items()) or all(tr[p-1]==-a for p,a in ap.items() if p!=2):
            print('MATCH',lab,dim,tr[:40])
        elif N<=48: print(lab,dim,tr[:12])
