"""Direct computation of the targets of rows 5, 6 and 8, independent of the chain (no characters, no Poisson).
Run time: about 10 s.  Row 7's independent value is the numerical lowest-level state in row7_vortex.py.

Row 5: Kirchhoff's equations on a finite piece of the network, |m|, |n| <= K, with the outer nodes held at 0;
       current +1 in at 0 and out at z; R(z) = V(0) - V(z).  Extrapolated in 1/K^2 from K = 50, 100, 200.
Row 6: Evjen's neutral cubes (squares in the plane): charges on the faces, edges and corners of the cube |n|_inf <= K
       weighted 1/2, 1/4, 1/8.  Extrapolated from K = 40, 80, 160.
Row 8: sum of 1/|n| over 0 < |n|_inf <= K minus the integral of 1/|x| over the cube [-K-1/2, K+1/2]^3.  Each unit
       cube (one sphere and its share of uniform background) has no monopole, dipole or traceless quadrupole, so the
       sum converges; it differs from Z(1/2), whose background is defined by removing the mean (k = 0), by the mean
       inner potential of the unit cube, 2 pi/3 times its second moment 3/12, i.e. by pi/6: cube sum = Z(1/2) + pi/6.  The integral over the unit
       cube [0,1]^3 of 1/|x| is computed by quadrature here.
"""
import json
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spl
from scipy import integrate

out = {}


def kirchhoff(K, units, targets):
    n = 2 * K + 1
    idx = lambda m, k: (m + K) * n + (k + K)
    rows, cols, vals = [], [], []
    for m in range(-K, K + 1):
        for k in range(-K, K + 1):
            i = idx(m, k)
            rows.append(i); cols.append(i); vals.append(len(units))
            for du, dv in units:
                mm, kk = m + du, k + dv
                if -K <= mm <= K and -K <= kk <= K:
                    rows.append(i); cols.append(idx(mm, kk)); vals.append(-1.0)
    A = sps.csc_matrix((vals, (rows, cols)), shape=(n * n, n * n))
    solve = spl.factorized(A)
    res = []
    for (a, b) in targets:
        I = np.zeros(n * n); I[idx(0, 0)] = 1; I[idx(a, b)] = -1
        V = solve(I)
        res.append(V[idx(0, 0)] - V[idx(a, b)])
    return res


def richardson(Ks, vals):
    # fit v = v_inf + c / K^2 + d / K^4
    M = np.array([[1, 1 / K ** 2, 1 / K ** 4] for K in Ks])
    return float(np.linalg.solve(M, np.array(vals))[0])


sq = [(1, 0), (-1, 0), (0, 1), (0, -1)]
# In the basis (1, w) the six units are +-1, +-w, +-(1 + w); 1 + w = -w^2.
tri = sq + [(1, 1), (-1, -1)]
Ks = [50, 100, 200]
vs = [kirchhoff(K, sq, [(1, 0), (1, 1)]) for K in Ks]
vt = [kirchhoff(K, tri, [(1, 0), (2, 0)]) for K in Ks]
out["square: R(1), R(1+i), extrapolated"] = [richardson(Ks, [v[0] for v in vs]), richardson(Ks, [v[1] for v in vs])]
out["square targets 1/2, 2/pi"] = [0.5, 2 / np.pi]
out["triangular: R(1), R(2), extrapolated"] = [richardson(Ks, [v[0] for v in vt]), richardson(Ks, [v[1] for v in vt])]
out["triangular targets 1/3, 8/3 - 4 sqrt3/pi"] = [1 / 3, 8 / 3 - 4 * np.sqrt(3) / np.pi]


def evjen(d, K):
    r = np.arange(-K, K + 1)
    grids = np.meshgrid(*([r] * d), indexing="ij")
    w = np.ones_like(grids[0], dtype=float)
    for g in grids:
        w = w * np.where(np.abs(g) == K, 0.5, 1.0)
    s = sum(grids).astype(np.int64)
    r2 = sum(g.astype(float) ** 2 for g in grids)
    r2[(r2 == 0)] = np.inf
    return float(np.sum(w * (-1.0) ** (s % 2) / np.sqrt(r2)))


for d, name in [(2, "plane"), (3, "rock salt")]:
    Ke = [40, 80, 160] if d == 3 else [200, 400, 800]
    out[f"{name}: -Evjen sum, extrapolated"] = -richardson(Ke, [evjen(d, K) for K in Ke])

I1 = integrate.tplquad(lambda z, y, x: 1 / np.sqrt(x * x + y * y + z * z), 0, 1, 0, 1, 0, 1, epsabs=1e-13, epsrel=1e-13)[0]
out["integral of 1/|x| over [0,1]^3, and (3/2) ln(2 + sqrt3) - pi/4"] = [I1, 1.5 * np.log(2 + np.sqrt(3)) - np.pi / 4]


def cube_sum(K):
    tot = 0.0
    r = np.arange(-K, K + 1, dtype=float)
    Y, Zc = np.meshgrid(r, r, indexing="ij")
    for x in range(-K, K + 1):
        r2 = x * x + Y ** 2 + Zc ** 2
        r2[r2 == 0] = np.inf
        tot += np.sum(1 / np.sqrt(r2))
    L = K + 0.5
    return tot - 8 * L * L * I1


Kc = [40, 80, 160]
cs = richardson(Kc, [cube_sum(K) for K in Kc])
out["row 8: cube sum, extrapolated"] = cs
out["row 8: xi = -(cube sum - pi/6)"] = -(cs - np.pi / 6)
json.dump(out, open("references.json", "w"), indent=1)
for k, v in out.items():
    print(k, ":", v)
