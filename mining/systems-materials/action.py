"""Does 'sum of T_u over the units' follow from an action?  Test on the electron's own action. (run time: about 1 min)

Action: S = integral of psi* (E + nabla^2 - V) psi, V = sum over the atoms of a well -v exp(-r^2 / 2 s^2).
Units: the shortest translation has length 1 and nabla^2 = -k^2 on exp(k.x).  The waves with character chi of the
translations are exp((k + K).x), K in the dual group; the action is solved on them (cut at |K index| <= M).
Each band energy is a function on the characters, so it is a Fourier series  E(chi) = sum_u t_u chi(u).
Printed: t_u by the norm of u, and what symmetry alone fixes at every depth v."""
import json
import numpy as np


def setup(kind):
    if kind == "square":
        u = np.array([[1, 0], [0, 1.0]]); atoms = [np.zeros(2)]
    else:
        u = np.array([[1, 0], [-0.5, np.sqrt(3) / 2]])            # 1 and w
        if kind == "honeycomb":
            atoms = [(u[0] * 2 + u[1]) / 3, (u[0] + 2 * u[1]) / 3]
        elif kind == "kagome":
            atoms = [u[0] / 2, u[1] / 2, (u[0] + u[1]) / 2]
        else:
            atoms = [np.zeros(2)]
    return u, atoms, 2 * np.pi * np.linalg.inv(u).T


def bands(kind, v, s, ks, nb, M=11):
    u, atoms, g = setup(kind)
    idx = np.array([(a, b) for a in range(-M, M + 1) for b in range(-M, M + 1)])
    K = idx @ g
    dif = K[:, None] - K[None]
    area = abs(u[0, 0] * u[1, 1] - u[0, 1] * u[1, 0])
    ft = -v * 2 * np.pi * s * s / area * np.exp(-(dif ** 2).sum(-1) * s * s / 2)
    V = ft * sum(np.exp(-1j * dif @ a) for a in atoms)
    out = []
    for k in ks:                                       # chi(u1) = exp(2 pi i k1), chi(u2) = exp(2 pi i k2)
        q = K + np.array(k) @ g
        out.append(np.linalg.eigvalsh(V + np.diag((q ** 2).sum(1)))[:nb])
    return np.array(out)


res = {}
s = 0.13
N = 8
grid = [(a / N, b / N) for a in range(N) for b in range(N)]
for kind, norm in (("square", lambda a, b: a * a + b * b), ("hexagonal", lambda a, b: a * a - a * b + b * b)):
    for v in (0, 50, 100, 200, 300, 400):
        E = bands(kind, v, s, grid, 1, M=9)[:, 0].reshape(N, N)
        t = np.fft.fft2(E).real / N ** 2
        sh = {}
        for a in range(-3, 4):
            for b in range(-3, 4):
                sh.setdefault(norm(a, b), []).append(t[a % N, b % N])
        t1 = np.mean(sh[1])
        row = {"t_1": float(f"{t1:.6g}"), "equal on the units to": float(f"{np.ptp(sh[1]):.1e}")}
        for n in sorted(sh)[2:5]:
            row[f"t_{n}/t_1"] = float(f"{np.mean(sh[n]) / t1:.3g}")
        res[f"{kind} v={v}"] = row
        print(kind, v, row, flush=True)

G, Kp, Kq, Mp = (0, 0), (1 / 3, 1 / 3), (2 / 3, 2 / 3), (.5, 0)
print("honeycomb: the lowest two bands")
for v in (100, 300, 600, 1000, 1500):
    e = bands("honeycomb", v, s, [G, Kp, Mp, Kq], 2)
    lo = (e[1, 0] - e[2, 0]) / (e[1, 0] - e[0, 0]); hi = (e[2, 1] - e[1, 1]) / (e[0, 1] - e[1, 1])
    r = {"gap at K / width": float(f"{(e[1, 1] - e[1, 0]) / (e[0, 1] - e[0, 0]):.1e}"), "saddle/edge below": round(lo, 4),
         "saddle/edge above": round(hi, 4), "edge above/below": round((e[0, 1] - e[1, 0]) / (e[1, 0] - e[0, 0]), 4)}
    res[f"honeycomb v={v}"] = r
    print(v, r, flush=True)
print("kagome: the third band")
path = [G, Kp, Mp, (.25, 0), (.2, .1), (.4, .3), (.1, .1)]
for v in (300, 600, 1000):
    e = bands("kagome", v, 0.08, path, 3, M=15)
    w = e.max() - e.min()
    r = {"third band width / total": float(f"{np.ptp(e[:, 2]) / w:.3g}"), "gap 2-3 at chi=1 / total": float(f"{(e[0, 2] - e[0, 1]) / w:.1e}"),
         "gap 1-2 at K / total": float(f"{(e[1, 1] - e[1, 0]) / w:.1e}")}
    res[f"kagome v={v}"] = r
    print(v, r, flush=True)
json.dump(res, open(__file__.replace(".py", ".json"), "w"), indent=1)
