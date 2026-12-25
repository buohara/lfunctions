"""Label of the form in the normalisation of W: S(p) = chi_-3(p) a_p(8.3.d.a) + p(2 - chi_-8(p)) + 6 chi_-8(p).
Checks the rewriting at 5 <= p < 110 and looks the twist 8.3.d.a x chi_-3 up among newforms of level 72, weight 3
in the public LMFDB copy (route/identify). ~10 s."""
import sys; sys.path.insert(0, '.')
import cypari
from sympy import primerange
from route import identify
pari = cypari.pari; pari.set_series_precision(300)
co = pari('Vec(eta(q)^2*eta(q^2)*eta(q^4)*eta(q^8)^2/q+O(q^300))'); c8 = [0] + [int(t) for t in co]
leg = lambda a, p: 0 if a % p == 0 else (1 if pow(a % p, (p - 1)//2, p) == 1 else -1)
ok = sum(leg(6, p)*c8[p] == leg(-3, p)*c8[p] for p in primerange(5, 110)); print('(6/p) a_p = (-3/p) a_p:', ok, 'of', len(list(primerange(5, 110))))
tw = {p: leg(-3, p)*c8[p] for p in primerange(5, 100)}
rows = identify._query("SELECT label, traces[1:100], cm_discs FROM mf_newforms WHERE level=72 AND weight=3", ())
for lab, tr, cm in rows:
    if all(int(tr[p - 1]) == tw[p] for p in tw): print('match:', lab, 'CM', cm)
print('newforms of level 72, weight 3 searched:', len(rows))
