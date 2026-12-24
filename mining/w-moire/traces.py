"""Traces tr M^(2l) at a generic Bloch momentum (M = X_k^{-1} B on both layers) for the hexagonal model and the square model c=1, c2=v^2. Run time 1 min."""
import numpy as np
from tbg_gen import basic
import square
w = np.exp(2j * np.pi / 3)
def Mhex(R, k=0.123 + 0.0771j):
    S = [(a, b) for a in range(-3 * R, 3 * R + 1) for b in range(-3 * R, 3 * R + 1) if (a + b) % 3 in (0, 2) and abs(a + b * w) <= R]
    idx = {s: i for i, s in enumerate(S)}; M = np.zeros((len(S), len(S)), complex)
    for (a, b), i in idx.items():
        lay2 = (a + b) % 3 == 2; z = a + b * w + k
        for (x, y, c0, c1) in basic():
            st = (x, y) if lay2 else (-x, -y); j = idx.get((a - st[0], b - st[1]))
            if j is not None: M[i, j] += (c0 + c1 * w) / z
    return M
def Msq(R, k=0.123 + 0.0771j):
    S = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if a * a + b * b <= R * R]; idx = {s: i for i, s in enumerate(S)}
    M = np.zeros((len(S), len(S)), complex)
    for (a, b), i in idx.items():
        z = a + 1j * b + k; odd = (a + b) % 2
        for v in [1, 1j, -1, -1j]:
            st = v if odd else -v; j = idx.get((a - int(st.real), b - int(st.imag)))
            if j is not None: M[i, j] += (1 if odd else v * v) / z
    return M
for name, f, u in (('hex', Mhex, np.pi / np.sqrt(3)), ('square', Msq, np.pi)):
    for R in (14, 20):
        M = f(R); P = M @ M; out = []; Q = P.copy()
        for l in range(2, 6): Q = Q @ P; out.append(np.trace(Q @ np.linalg.matrix_power(P, 0)) if False else None)
        mu = np.linalg.eigvals(M); t = [np.sum(mu ** (2 * l)).real * (-1) ** l / 2 / u for l in range(2, 6)]
        print(name, R, '(-1)^l tr M^2l / 2 /', 'pi/sqrt3' if name == 'hex' else 'pi', ':', np.round(t, 5))
