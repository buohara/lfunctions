"""Row 15: silicon. (run time: 1 min)
Translations: face-centred cubic; two atoms per translation, at 0 and (1,1,1)/4 in cube edges.  Wells on both atoms.
1. What the group fixes: numbers of states of the lowest eight energies at chi = 1, X and L, at five depths of the well.
2. The limit of no well: E = -nabla^2 = |k + K|^2, with the measured cube edge as only input.
3. The other limit: E = e0 - t |1 + X + Y + Z| (lowest band), e0 and t fitted.
Measured energies: Table IV of arXiv:cond-mat/9911313 (column Expt.), read in the source."""
import json
import numpy as np
out = {}
b = np.array([[-1, 1, 1], [1, -1, 1], [1, 1, -1]], float)
M = 4
idx = np.array([(i, j, k) for i in range(-M, M + 1) for j in range(-M, M + 1) for k in range(-M, M + 1)])
K0 = idx @ b
pts = {"Gamma": (0, 0, 0), "X": (1, 0, 0), "L": (.5, .5, .5)}


def mult(e, tol=1e-6):
    g = [1]
    for x, y in zip(e, e[1:]):
        if y - x < tol: g[-1] += 1
        else: g.append(1)
    return g


for v in (0, .5, 1, 2, 5):
    row = {}
    for n, k in pts.items():
        K = K0[((K0 + k) ** 2).sum(1) <= 20]                 # a cut that keeps the symmetry of the character
        D = K[:, None] - K[None]                             # energies in (2 pi / a)^2 hbar^2/2m
        F = np.exp(-(D ** 2).sum(-1) * .12) * (1 + np.exp(-2j * np.pi * D.sum(-1) / 4)) / 2
        e = np.linalg.eigvalsh(np.diag(((K + k) ** 2).sum(1)) - v * F)[:8]
        row[n] = [mult(e), [round(float(x), 3) for x in e]]
    out[f"well {v}"] = row; print(v, row)
u = 3.80998 * (2 * np.pi / 5.431) ** 2                   # hbar^2/2m = 3.80998 eV A^2; cube edge 5.431 A
out["(2 pi/a)^2 hbar^2/2m in eV"] = round(u, 3)
kf = (3 * np.pi ** 2 * 32 / 5.431 ** 3) ** (1 / 3)
exp = {"Gamma1v": (0, -12.5), "L2'v": (.75, -9.3), "L1v": (.75, -6.7), "X4v": (2, -2.9), "L3'v": (2.75, -1.2), "Gamma25'v": (3, 0.)}
out["no well: energy above the bottom, measured, difference"] = {n: [q, round(q * u, 2), round(m + 12.5, 2), round(q * u - m - 12.5, 2)] for n, (q, m) in exp.items()}
out["filled width, no well (8 electrons per translation)"] = [round(3.80998 * kf ** 2, 2), "measured 12.5 +- 0.6"]
e0, t = (-9.3 - 6.7) / 2, (9.3 - 6.7) / 4
out["one strength, fitted to the two L states: e0, t, predicted Gamma1v, measured"] = [e0, t, e0 - 4 * t, -12.5]
json.dump(out, open("silicon.json", "w"), indent=1)
for a in list(out.items())[5:]: print(*a)
