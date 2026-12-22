"""The mass gap of SU(n) in 4D from lattice simulations, set against the pole of the running and against the candidates
of this repository.

The picture under test (user, 22 December 2026). The derivative is the limit of a boundary sum divided by the volume.
For SU(n) the boundary sum round a source depends on the size of the boundary (the running), and the gap is the size
where it has its pole.

The pole. `asymptotic_freedom.py` measured the running on the 4D mesh to one loop, with its constant. The scale of the
pole, Lambda, in the units of the mesh and in the convention of the continuum (MS-bar), are tied by

    Lambda_MSbar / Lambda_mesh = 4 exp( 3 pi^2/22 - 1/22 + (21/11) L(6.4.a.a, 2) - 3 pi^2/(11 n^2) )

(the term -1/22 is the constant of the continuum calculation, taken from outside). Check: 28.80934(1) for SU(3).

The gap, from outside. Athenodorou and Teper, arXiv:2106.00364v1 (Wilson action, continuum limit, n = 2 to 12), read in
the paper's own tables: the lightest state 0++ in units of the string tension (Tables 44, 45, 47), and Lambda_MSbar in
the same units (Table 17, equation 20). The first error is statistical; the bracket is the paper's estimate of the
systematic error of Lambda, which is shared between the values of n.

What is computed.
 1. gap / pole = m(0++) / Lambda_MSbar for every n, and the same in the units of the mesh.
 2. How flat each ratio is in n: the fit a (1 + c/n^2), statistical errors only.
 3. The candidates written down before this comparison:
    (a) the constants 2 pi and 6 for gap / pole at SU(3) (two candidates);
    (b) the dependence on n of `gap_two_ends.py`, sin(pi/n)/(pi/n), against the dependence measured;
    (c) the masses of `mass_lattice.py` for states without charge, sqrt(norm/3) = 1, sqrt 3, 2, sqrt 7, 3, against
        the ratios of the lowest states of SU(3) to the 0++.

Run:  python3 gap_lattice_targets.py      (a few seconds)
"""
import json
import os

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# m(0++) / sqrt(sigma), continuum: Tables 44 and 45; n = infinity: Table 47
M0 = {2: (3.781, 0.023), 3: (3.405, 0.021), 4: (3.271, 0.027), 5: (3.156, 0.031),
      6: (3.102, 0.032), 8: (3.099, 0.026), 10: (3.102, 0.037), 12: (3.151, 0.033)}
M0_INF = (3.072, 0.014)
# Lambda_MSbar / sqrt(sigma): Table 17 (statistical, systematic); n = infinity: equation 20
LAM = {2: (0.5806, 0.0021, 0.0570), 3: (0.5424, 0.0013, 0.0185), 4: (0.5222, 0.0011, 0.0230), 5: (0.5174, 0.0015, 0.0245),
       6: (0.5158, 0.0011, 0.0250), 8: (0.5115, 0.0017, 0.0250), 10: (0.5044, 0.0020, 0.0270), 12: (0.5071, 0.0013, 0.0270)}
LAM_INF = (0.5055, 0.0007, 0.0250)
# SU(3), M / sqrt(sigma), lowest states: Table 44
SU3 = {"0++": (3.405, 0.021), "2++": (4.894, 0.022), "0-+": (5.276, 0.045), "0++ ex": (5.855, 0.041),
       "1+-": (6.065, 0.040), "2-+": (6.32, 0.09), "2++ ex": (6.788, 0.040), "3+-": (7.27, 0.12)}


def pole_ratio(n):
    mp.mp.dps = 25
    F = lambda s: (mp.besseli(0, 2 * s) * mp.exp(-2 * s)) ** 4
    z0 = mp.quad(F, [0, 1, 4, 16, 64, 256, 1024]) + mp.quad(F, [1024, 4096, 16384, mp.inf])
    L = mp.pi ** 2 * z0 / 3                                  # L(6.4.a.a, 2) = pi^2 Z0 / 3
    inf = 4 * mp.exp(3 * mp.pi ** 2 / 22 - mp.mpf(1) / 22 + mp.mpf(21) / 11 * L)
    return (inf if n is None else inf * mp.exp(-3 * mp.pi ** 2 / (11 * n * n))), z0, L


def fit(ns, vals, errs):
    """a (1 + c/n^2) by least squares; returns a, c and their errors, chi^2 per degree of freedom"""
    X = np.array([[1.0, 1.0 / n ** 2] for n in ns])
    w = 1.0 / np.array(errs) ** 2
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    a, b = cov @ (X.T @ (w * np.array(vals)))
    chi = float(np.sum(w * (np.array(vals) - X @ [a, b]) ** 2)) / (len(ns) - 2)
    c = b / a
    dc = abs(c) * np.sqrt(cov[1, 1] / b ** 2 + cov[0, 0] / a ** 2 - 2 * cov[0, 1] / (a * b))
    return a, np.sqrt(cov[0, 0]), c, dc, chi


def main():
    out = {}
    r3, z0, L = pole_ratio(3)
    rinf = pole_ratio(None)[0]
    print(f"The pole on the mesh: Z0 = {mp.nstr(z0, 15)}, L(6.4.a.a, 2) = {mp.nstr(L, 15)}")
    print(f"  Lambda_MSbar / Lambda_mesh: SU(2) {mp.nstr(pole_ratio(2)[0], 12)}, SU(3) {mp.nstr(r3, 12)} (published 28.80934(1)), "
          f"n = infinity {mp.nstr(rinf, 12)}")

    print("\n1. The gap in units of the pole")
    print("   n     m/sqrt(sigma)   Lambda/sqrt(sigma)    m/Lambda_MSbar (stat)[syst]    m/Lambda_mesh")
    ns = sorted(M0)
    rows = {}
    for n in ns:
        m, dm = M0[n]
        l, dl, sl = LAM[n]
        r = m / l
        dr, sr = r * np.hypot(dm / m, dl / l), r * sl / l
        rows[n] = (r, dr, sr)
        print(f"   {n:2d}    {m:.3f}({int(round(dm * 1000)):2d})       {l:.4f}            {r:.3f} ({dr:.3f}) [{sr:.3f}]"
              f"              {r * float(pole_ratio(n)[0]):.1f}")
    m, dm = M0_INF
    l, dl, sl = LAM_INF
    r = m / l
    rows["inf"] = (r, r * np.hypot(dm / m, dl / l), r * sl / l)
    print(f"   inf   {m:.3f}({int(round(dm * 1000)):2d})       {l:.4f}            {r:.3f} ({rows['inf'][1]:.3f}) [{rows['inf'][2]:.3f}]"
          f"              {r * float(rinf):.1f}")
    out["gap over pole"] = {str(k): list(map(float, v)) for k, v in rows.items()}

    print("\n2. How flat in n: the fit a (1 + c/n^2), statistical errors")
    fa = fit(ns, [M0[n][0] for n in ns], [M0[n][1] for n in ns])
    fb = fit(ns, [rows[n][0] for n in ns], [rows[n][1] for n in ns])
    fc = fit(ns, [rows[n][0] * float(pole_ratio(n)[0]) for n in ns], [rows[n][1] * float(pole_ratio(n)[0]) for n in ns])
    for name, f in (("m / sqrt(sigma)   ", fa), ("m / Lambda_MSbar ", fb), ("m / Lambda_mesh  ", fc)):
        print(f"   {name}: a = {f[0]:.3f} ({f[1]:.3f}),  c = {f[2]:+.3f} ({f[3]:.3f}),  chi^2/dof = {f[4]:.2f}")
    out["fits"] = {"m/sqrt(sigma)": list(map(float, fa)), "m/Lambda_MSbar": list(map(float, fb)), "m/Lambda_mesh": list(map(float, fc))}

    print("\n3a. Constants for gap / pole at SU(3): two candidates")
    r, dr, sr = rows[3]
    tot = np.hypot(dr, sr)
    for name, v in (("2 pi", 2 * np.pi), ("6", 6.0)):
        print(f"   {name:5s} = {v:.4f}:  measured {r:.3f}, difference {r - v:+.3f} = {abs(r - v) / tot:.2f} of the total error {tot:.3f}")
    out["constants"] = {"measured": float(r), "total error": float(tot), "2 pi": float((r - 2 * np.pi) / tot), "6": float((r - 6) / tot)}

    print("\n3b. The dependence on n of gap_two_ends.py, sin(pi/n)/(pi/n), against the measured m(n)/m(inf)")
    hits = 0
    for n in ns:
        cand = np.sin(np.pi / n) / (np.pi / n)
        meas, err = M0[n][0] / M0_INF[0], M0[n][0] / M0_INF[0] * np.hypot(M0[n][1] / M0[n][0], M0_INF[1] / M0_INF[0])
        ok = abs(cand - meas) < 2 * err
        hits += ok
        print(f"   n = {n:2d}: candidate {cand:.3f}, measured {meas:.3f} ({err:.3f})")
    print(f"   within two errors: {hits} of {len(ns)}; the candidate rises with n and the measured ratio falls")
    out["n dependence"] = {"passed": int(hits), "tried": len(ns)}

    print("\n3c. The masses without charge of mass_lattice.py, 1 : sqrt 3 : 2 : sqrt 7 : 3, against the states of SU(3)")
    cands = [np.sqrt(3), 2.0, np.sqrt(7), 3.0]
    m0, d0 = SU3["0++"]
    hits = 0
    for k, (m, dm) in list(SU3.items())[1:]:
        ratio, err = m / m0, m / m0 * np.hypot(dm / m, d0 / m0)
        near = min(cands, key=lambda c: abs(c - ratio))
        ok = abs(near - ratio) < 2 * err
        hits += ok
        print(f"   {k:7s}: {ratio:.3f} ({err:.3f})   nearest candidate {near:.3f}   {'within two errors' if ok else 'no'}")
    print(f"   states matched: {hits} of {len(SU3) - 1}; the two lowest, 2++ and 0-+, have no candidate")
    out["spectrum"] = {"passed": int(hits), "tried": len(SU3) - 1}
    json.dump(out, open(os.path.join(HERE, "gap_lattice_targets.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
