"""Whole-number Schwarzschild orbits (M = 1): turning radii r1 > r2, u = 1/r, the orbit equation from ga_derivation.py
    (du/dph)^2 = 2 (u - u1)(u - u2)(u - u3),   u3 = 1/2 - u1 - u2   (bound, with a third root beyond: u3 > u2).
X = 2 r1 r2 u turns it into E: Y^2 = (X - a)(X - b)(X - c), a = 2 r2, b = 2 r1, c = r1 r2 - 2 r1 - 2 r2, all whole,
and dph = sqrt(r1 r2) dX / Y.  For every pair r2 < r1 <= RMAX this script records, at 40 digits:
  - the precession per orbit by direct quadrature, against 2 sqrt(r1 r2) omega - 2 pi (omega = PARI's real period);
  - the conductor, the analytic rank, the torsion, the LMFDB label (route/identify.py, cached);
  - rank 0: q = L(E,1)/omega, rational; rank 1: q' = L'(E,1)/(omega * Reg), Reg the regulator of PARI's ellheight.
Writes orbit_curves.json.  Run time about 2 minutes for RMAX = 30.
"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
import cypari
from mpmath import mp, mpf, quad, sqrt, pi, cos, agm
from route import identify
pari = cypari.pari
pari.allocatemem(5*10**8)
pari.set_real_precision(50)
PREC = 180   # bits for PARI's analytic functions
mp.dps = 45
RMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 30


def rat(x, bound=10**8):
    """x as a fraction with small denominator, with the residual; None if the residual is not tiny"""
    q = pari.bestappr(pari(mp.nstr(x, 44)), bound)
    res = abs(x - mpf(str(pari.numerator(q)))/mpf(str(pari.denominator(q))))
    return (str(q), float(res)) if res < mpf(10)**-30 else (None, float(res))


rows = []
for r1 in range(8, RMAX + 1):
    for r2 in range(3, r1):
        A, B = mpf(1)/r1, mpf(1)/r2
        C = mpf(1)/2 - A - B
        if C <= B:
            continue
        a, b, c = 2*r2, 2*r1, r1*r2 - 2*r1 - 2*r2
        e = pari.ellinit([0, -(a+b+c), 0, a*b+b*c+c*a, -a*b*c])
        em = e.ellminimalmodel()
        em = em[0] if len(em) == 2 else em
        N = int(pari.ellglobalred(e)[0])
        ainvs = [int(em[i]) for i in range(5)]
        rank, Lder = pari.ellanalyticrank(e, precision=PREC)
        rank = int(rank)
        w = pi/agm(sqrt(mpf(c - a)), sqrt(mpf(c - b)))    # = PARI's real period, the integral of dX/Y from a to b
        half = quad(lambda t: 1/sqrt(2*(C - (A + (B - A)*(1 - cos(t))/2))), [0, pi])
        direct = 2*half - 2*pi
        via = 2*sqrt(mpf(r1*r2))*w - 2*pi
        tors = [int(x) for x in pari.elltors(e)[1]]
        lab = identify.curve(ainvs, N)
        row = dict(r1=r1, r2=r2, abc=[a, b, c], ainvs_min=ainvs, conductor=N, rank=rank, torsion=tors,
                   label=lab.get('label'), iso=lab.get('L-function'), precession=mp.nstr(direct, 30),
                   precession_deg=float(direct*180/pi), resid=float(abs(direct - via)))
        if rank == 0:
            L1 = mpf(str(pari.lfun(e, 1, precision=PREC)))
            row['q'], row['q_resid'] = rat(L1/w)
        elif rank == 1:
            gens = pari.ellrank(e)
            if int(gens[0]) == 1 and len(gens[3]) >= 1:
                P = gens[3][0]
                reg = mpf(str(pari.ellheight(e, P, precision=PREC)))
                Ld = mpf(str(Lder))
                row['q1'], row['q1_resid'] = rat(Ld/(w*reg))
                row['generator'] = str(P)
        rows.append(row)
        print(r1, r2, N, rank, tors, row.get('label'), row.get('q', row.get('q1')), f"{row['resid']:.1e}", flush=True)
identify.save()
json.dump(rows, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'orbit_curves.json'), 'w'), indent=1)
ok = sum(r['resid'] < 1e-35 for r in rows)
r0 = [r for r in rows if r['rank'] == 0]; r1_ = [r for r in rows if r['rank'] == 1]
print(f"precession = 2 sqrt(r1 r2) omega - 2 pi at 35 digits: {ok} of {len(rows)}")
print(f"rank 0: L(E,1)/omega rational (residual < 1e-30): {sum(r.get('q') is not None for r in r0)} of {len(r0)}")
print(f"rank 1: L'(E,1)/(omega Reg) rational: {sum(r.get('q1') is not None for r in r1_)} of {len(r1_)}")
print("ranks:", {k: sum(r['rank'] == k for r in rows) for k in range(4)})
print("torsion structures:", sorted({tuple(r['torsion']) for r in rows}))
print("in the LMFDB:", sum(r['label'] is not None for r in rows), "of", len(rows))
