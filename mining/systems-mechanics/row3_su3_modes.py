"""Row 3: the drum's mode (a, b) divided by its lowest mode is the character (a, b) of SU(3). Run time: 1 s.

Mode: the signed sum of exp(I k.x) over the six images of the label (rows23_chain.py). Character: the sum of the
weights of the Gelfand-Tsetlin patterns, computed without the signed sum. Compared at 5 random points of the triangle.
"""
import json
import numpy as np
rng = np.random.default_rng(3)
r3 = np.sqrt(3); S = 4 * np.pi / 3
def mode(a, b, p):
    k = np.array([a + b / 2, b * r3 / 2]); tot = 0
    for j in range(3):
        c, s = np.cos(2 * np.pi * j / 3), np.sin(2 * np.pi * j / 3)
        q = np.array([[c, -s], [s, c]]) @ k
        tot += np.exp(1j * q @ p) - np.exp(1j * (q * [1, -1]) @ p)
    return tot
# the terms of the character of dimension 3 are 1, w, w^2 as vectors of the plane
def character(a, b, p):
    e = [np.array([np.cos(t), np.sin(t)]) for t in (0, 2 * np.pi / 3, 4 * np.pi / 3)]     # 1, w, w^2: the terms of dimension 3
    m13, m23 = a + b - 2, b - 1
    tot = 0
    for m12 in range(m23, m13 + 1):
        for m22 in range(0, m23 + 1):
            for m11 in range(m22, m12 + 1):
                w = (m11, m12 + m22 - m11, m13 + m23 - m12 - m22)
                tot += np.exp(1j * sum(n * v for n, v in zip(w, e)) @ p)
    return tot
good = tried = 0
for a in range(1, 9):
    for b in range(1, 9):
        ok = True
        for _ in range(5):
            u, v = rng.random(2)
            if u + v > 1: u, v = 1 - u, 1 - v
            p = np.array([u * S + v * S / 2, v * S * r3 / 2])
            x, y1, y2 = mode(a, b, p) / mode(1, 1, p), character(a, b, p), 0
            ok &= abs(x - y1) < 1e-8 * max(1, abs(y1)) * 10
        tried += 1; good += ok
print("mode(a,b)/mode(1,1) = character (a,b) of SU(3): %d of %d labels, 5 points each" % (good, tried))
json.dump(dict(passed=int(good), tried=tried), open("results_row3_su3_modes.json", "w"))
