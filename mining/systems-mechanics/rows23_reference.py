"""Rows 2 and 3, references computed apart from the chain. Run time: about 1 min. Output: results_rows23_reference.json.

(a) spectrum: vibrations of the two drums from Bessel functions about one corner, J_(jn)(k r) sin(j n phi), which are at rest
    on the two edges through the corner; k is a frequency when a combination is also at rest on the remaining edges. The
    number of states is the number of singular values that reach zero. No label a, b enters.
(b) partition function: Z(t) = sum exp(-t k^2) over the modes against area/(4 pi t) - perimeter/(8 sqrt(pi t)) + corners.
(c) values of F(s) = zeta(s)L(s,chi) - zeta(2s): pole at 1, pole at 1/2, F(0), and the zero-point energy F(-1/2)/2.
(d) SU(3): D^2 on the character with labels (a, b) from explicit matrices of the generators; norm = 3 D^2 + 3.
"""
import json
from collections import Counter
import numpy as np
import mpmath as mp
from scipy.special import jv
from scipy.optimize import minimize_scalar
R = {}
rng = np.random.default_rng(1)

# ---- (a)
def drum(corner_n, far_pts, inside_pts, terms):
    j = np.arange(1, terms + 1) * corner_n
    def fields(k, P):
        r, ph = np.hypot(P[:, 0], P[:, 1]), np.arctan2(P[:, 1], P[:, 0])
        return jv(j[None, :], k * r[:, None]) * np.sin(ph[:, None] * j[None, :])
    def sv(k):
        A = np.vstack([fields(k, far_pts), fields(k, inside_pts)])
        A = A / np.linalg.norm(A, axis=0)
        U, s, _ = np.linalg.svd(A, full_matrices=False)
        U = U[:, s > 1e-13 * s[0]]
        return np.sort(np.linalg.svd(U[:len(far_pts)], compute_uv=False))
    return sv
def spectrum(sv, top, unit):
    ks = np.arange(0.9, np.sqrt(top) + .02, 0.004) * unit
    v = np.array([sv(k)[0] for k in ks])
    out = []
    for i in range(1, len(ks) - 1):
        if v[i] < v[i - 1] and v[i] <= v[i + 1]:
            m = minimize_scalar(lambda k: sv(k)[0], bounds=(ks[i - 1], ks[i + 1]), method="bounded", options=dict(xatol=1e-12))
            if m.fun < 1e-5:
                out.append((float((m.x / unit) ** 2), int((sv(m.x) < 1e-4).sum())))
    return out
u = (np.arange(60) + .5) / 60
L = np.pi
far = np.vstack([np.c_[np.full(60, L), u * L], np.c_[u * L, np.full(60, L)]])
ins = rng.random((60, 2)) * L
sq = spectrum(drum(2, far, ins, 26), 41.5, 1.0)
S = 4 * np.pi / 3
far = np.array([S, 0]) + u[:, None] * (np.array([S / 2, S * np.sqrt(3) / 2]) - np.array([S, 0]))
w = rng.random((200, 2)); w = w[w.sum(1) < 1][:60]
ins = w[:, :1] * np.array([[S, 0]]) + w[:, 1:] * np.array([[S / 2, S * np.sqrt(3) / 2]])
tr = spectrum(drum(3, far, ins, 26), 49.5, 1.0)
pred = {}
for name, f, got, top in (("square", lambda a, b: a*a + b*b, sq, 41), ("triangle", lambda a, b: a*a + a*b + b*b, tr, 49)):
    c = Counter(f(a, b) for a in range(1, 9) for b in range(1, 9))
    want = [(n, c[n]) for n in sorted(c) if n <= top]
    ok = len(got) == len(want) and all(abs(g[0] - w_[0]) < 1e-5 and g[1] == w_[1] for g, w_ in zip(got, want))
    n_ok = sum(any(abs(g[0] - w_[0]) < 1e-5 and g[1] == w_[1] for g in got) for w_ in want)
    err = max(abs(g[0] - round(g[0])) for g in got)
    print("%s: Bessel spectrum, levels found %d, expected %d, level and number of states agree at %d, same list: %s, largest error %.1e" % (name, len(got), len(want), n_ok, ok, err))
    print("   ", [(round(g[0], 7), g[1]) for g in got])
    R["spectrum_" + name] = dict(found=got, expected=want, agree=[n_ok, len(want)], same_list=bool(ok), largest_error=err)

# ---- (b), (c)
mp.mp.dps = 30
chi4 = [0, 1, 0, -1]; chi3 = [0, 1, -1]
data = {"square": (lambda a, b: a*a + b*b, chi4, mp.pi**2, 4 * mp.pi, [mp.pi / 2] * 4),
        "triangle": (lambda a, b: a*a + a*b + b*b, chi3, mp.sqrt(3) / 4 * (4 * mp.pi / 3)**2, 4 * mp.pi, [mp.pi / 3] * 3)}
for name, (f, chi, area, per, ang) in data.items():
    F = lambda s: mp.zeta(s) * mp.dirichlet(s, chi) - mp.zeta(2 * s)
    corners = mp.fsum((mp.pi**2 - th**2) / (24 * mp.pi * th) for th in ang)
    r = R["values_" + name] = {}
    L1 = mp.dirichlet(1, chi)
    r["L(1,chi) = area/4pi"] = [mp.nstr(L1, 25), mp.nstr(area / (4 * mp.pi), 25)]
    r["Gamma(1/2)/2 = perimeter/(8 sqrt pi)"] = [mp.nstr(mp.sqrt(mp.pi) / 2, 25), mp.nstr(per / (8 * mp.sqrt(mp.pi)), 25)]
    r["F(0) = corners"] = [mp.nstr(F(mp.mpf(0)), 25), mp.nstr(corners, 25)]
    zs = []
    for t in (mp.mpf("0.05"), mp.mpf("0.1"), mp.mpf("0.2")):
        A = int(mp.sqrt(75 / t)) + 2
        Z = mp.fsum(mp.exp(-t * f(a, b)) for a in range(1, A) for b in range(1, A))
        zs.append([mp.nstr(t, 3), mp.nstr(Z, 20), mp.nstr(Z - (area / (4 * mp.pi * t) - per / (8 * mp.sqrt(mp.pi * t)) + corners), 3)])
    r["Z(t), Z - three terms"] = zs
    # zero-point energy, sum k/2, by a direct smooth cut-off: sum k exp(-e k) minus the terms of area and perimeter, then e -> 0
    def cut(e):
        A = int(60 / e) + 2
        a = np.arange(1, A, dtype=float)
        tot = 0.0
        for b in range(1, A):
            k = np.sqrt(f(a, float(b))); tot += float(np.sum(k * np.exp(-e * k)))
        return tot - float(area / mp.pi) / e**3 + float(per / (4 * mp.pi) * 1) / e**2     # density of k: area k/2pi - perimeter/4pi
    e1, e2, e3 = (cut(e) for e in (0.2, 0.1, 0.05))
    r1, r2 = (4 * e2 - e1) / 3, (4 * e3 - e2) / 3
    direct = (16 * r2 - r1) / 15 / 2
    val = F(mp.mpf(-1) / 2) / 2
    r["zero-point energy F(-1/2)/2, and direct cut-off sum"] = [mp.nstr(val, 25), direct]
    side = mp.pi if name == "square" else 4 * mp.pi / 3
    r["zero-point energy times side"] = mp.nstr(val * side, 25)
    # a cylinder of this cross-section in three dimensions, energy per length: sum over the modes of (1/2) int dq/2pi sqrt(q^2 + k^2) = F'(-1)/8pi
    len2 = side**2 * (1 if name == "square" else mp.mpf(3) / 4)       # Abalo, Milton, Kaplan (arXiv:1008.4778) quote the triangle by its height
    pub = "0.00483155" if name == "square" else "0.017789138469130117062"
    r["cylinder: F(-1); F'(-1)/(8 pi) x side^2 or height^2; published (5.1c), (3.6)"] = [mp.nstr(F(mp.mpf(-1)), 5), mp.nstr(mp.diff(F, -1) / (8 * mp.pi) * len2, 20), pub]
    print("\n" + name); [print("  ", k, v) for k, v in r.items()]

# ---- (d) SU(3) from matrices: Gelfand-Tsetlin patterns, no formula for D^2
def su3(top):
    m13, m23, m33 = top
    pats = [(m12, m22, m11) for m12 in range(m23, m13 + 1) for m22 in range(m33, m23 + 1) for m11 in range(m22, m12 + 1)]
    ix = {p: i for i, p in enumerate(pats)}
    n = len(pats)
    E12, E23, H1, H2 = (np.zeros((n, n)) for _ in range(4))
    for (a, b, c), i in ix.items():
        w1, w2, w3 = c, a + b - c, m13 + m23 + m33 - a - b
        H1[i, i], H2[i, i] = w1 - w2, w2 - w3
        if (a, b, c + 1) in ix: E12[ix[(a, b, c + 1)], i] = np.sqrt((a - c) * (c - b + 1))
        l1, l2 = a, b - 1
        t1, t2, t3 = m13, m23 - 1, m33 - 2
        if (a + 1, b, c) in ix:
            E23[ix[(a + 1, b, c)], i] = np.sqrt(abs((t1 - l1) * (t2 - l1) * (t3 - l1) * (c - l1 - 1) / ((l2 - l1) * (l2 - l1 - 1))))
        if (a, b + 1, c) in ix:
            E23[ix[(a, b + 1, c)], i] = np.sqrt(abs((t1 - l2) * (t2 - l2) * (t3 - l2) * (c - l2 - 1) / ((l1 - l2) * (l1 - l2 - 1))))
    E13 = E12 @ E23 - E23 @ E12
    com = lambda p, q: p @ q - q @ p
    alg = max(np.abs(com(E12, E12.T) - H1).max(), np.abs(com(E23, E23.T) - H2).max(), np.abs(com(E12, E23.T)).max(), np.abs(com(E12, E13)).max(), np.abs(com(E23, E13)).max())
    H3 = (H1 + 2 * H2) / np.sqrt(3)                                    # the 8 generators, normalised to 1/2 on dimension 3
    D2 = (H1 @ H1 + H3 @ H3) / 4 + sum(e @ e.T + e.T @ e for e in (E12, E23, E13)) / 2
    c = D2[0, 0]
    return n, c, np.abs(D2 - c * np.eye(n)).max(), alg
got = Counter(); good = tried = 0; rows = []
for p in range(0, 9):
    for q in range(0, 9):
        n, c, dev, alg = su3((p + q, q, 0))
        a, b = p + 1, q + 1
        tried += 1
        ok = dev < 1e-9 and alg < 1e-9 and abs(3 * c + 3 - (a*a + a*b + b*b)) < 1e-8 and 2 * n == a * b * (a + b)
        good += ok
        if 3 * c + 3 < 100.5: got[int(round(3 * c + 3))] += 1
        if a + b <= 4: rows.append((a, b, n, round(float(c), 6), round(float(3 * c + 3), 6)))
print("\nSU(3): commutators hold, D^2 is one number, 3 D^2 + 3 = a^2+ab+b^2: %d of %d characters; first:" % (good, tried), rows)
R["su3"] = dict(passed=good, tried=tried, first=rows)
b = {n: s for n, s in R["spectrum_triangle"]["expected"]}
drumlev = [(round(g[0]), g[1]) for g in tr]
same = sum(got[n] == s for n, s in drumlev)
R["su3"]["drum_levels_with_equal_number_of_characters"] = [same, len(drumlev)]
extra = [n for n in got if n <= 49 and n not in dict(drumlev)]
print("Bessel levels of the triangle against numbers of SU(3) characters at norm <= 49: %d of %d, characters without a level: %s" % (same, len(drumlev), extra))
json.dump(R, open("results_rows23_reference.json", "w"), indent=1, default=float)
