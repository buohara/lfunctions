"""Square moire over Z[i]: layer 1 = (1+i)Z[i], layer 2 = the odd coset; into layer 2 by v in {1,i,-1,-i} with weight c(v), into layer 1 by -v with weight c2(v).
c2 = c (the layers U(z), U(-z)) is the case of message 65. Magic alpha^2 = -1/mu^2 from X_k^{-1}B at a generic k; stable under the cutoff R if real. Run time 1 min."""
import numpy as np
def first(c, c2, R, k=0.123 + 0.0771j, n=6):
    S = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if a * a + b * b <= R * R]; idx = {s: i for i, s in enumerate(S)}
    M = np.zeros((len(S), len(S)), complex); V = [1, 1j, -1, -1j]
    for (a, b), i in idx.items():
        z = a + 1j * b + k; odd = (a + b) % 2
        for v in V:
            st = v if odd else -v; j = idx.get((a - int(st.real), b - int(st.imag)))
            if j is not None: M[i, j] += (c(v) if odd else c2(v)) / z
    mu = np.linalg.eigvals(M); mu = mu[np.argsort(-abs(mu))]
    return -1 / mu[:n] ** 2, np.sum(mu ** 4) / np.pi
cases = {'U(z),U(-z): c=c2=v': (lambda v: v, lambda v: v), 'c=v, c2=conj v': (lambda v: v, lambda v: np.conj(v)), 'c=v, c2=1': (lambda v: v, lambda v: 1),
         'c=v, c2=v^2': (lambda v: v, lambda v: v * v), 'c=1, c2=v^2': (lambda v: 1, lambda v: v * v), 'c=v, c2=v^3': (lambda v: v, lambda v: v ** 3)}
for name, (c, c2) in cases.items():
    for R in (12, 18):
        a2, t = first(c, c2, R); print(f'{name:22s} R={R}: first alpha^2', np.round(a2[:4], 6), ' tr T^4/pi', np.round(t, 6))
