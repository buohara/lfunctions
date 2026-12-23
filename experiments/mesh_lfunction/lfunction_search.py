"""The L-functions of SU(2) and SU(3) over Q, found from their mirror symmetry alone.

A wave on the stretches has the parameters mu_1, ..., mu_d (d = 2 or 3, sum 0), and its L-function
L(s) = sum a_n n^-s, completed by gamma(s) = prod Gamma_R(s + parity + i mu_j), has the mirror symmetry
Lambda(s) = eps * dual Lambda(1 - s), the dual with the conjugate entries. For a test function g with g(0) = 1,

    Lambda(s) = sum a_n n^-s F1(n) + eps sum conj(a_n) n^(s-1) F2(n),
    F1(n) = (1/2 pi i) int gamma(s + z) g(z) n^-z dz/z,   F2 the same with the dual gamma at 1 - s and g(-z).

The left side does not depend on g. With g(z) = e^(i b z) at several b, the differences are linear equations in
the entries a_2, ..., a_N (a_1 = 1). They have a solution only at the parameters of an L-function: the residual
of the least-squares solution is scanned over the parameters and each minimum is refined.

Where the formula comes from: Cauchy on int Lambda(s + z) g(z) dz/z between the lines Re z = 1 and Re z = -1,
with the mirror symmetry on the left line. Sign and limit: at g = 1 this is the usual split of Lambda(s) into
two sums; for SU(2) the search returns the ten values of `classes_by_mass.py`.

Checks:
 1. SU(2): the values of r against `classes_by_mass.json`; a_4 = a_2^2 - 1.
 2. SU(3): the points (p, q), mu = (p, q, -p-q), p >= q >= 0, p + q <= 22; D^2 = 1 + p^2 + pq + q^2.
 3. The product rule a_4 = a_2^2 - conj(a_2), a_6 = a_2 a_3 at each point.
 4. The characteristic equation x^3 - a_p x^2 + conj(a_p) x - 1 at p = 2, 3, 5: three roots on the unit circle.
 5. The point (2r, 0) of the first value r of SU(2): entries a_p^2 - 1.
 6. Control: the sign eps = -1 for SU(3).
 7. Stability: each point refined again with 12 entries in the place of 10.

A point is kept as an L-function when the residual is below 1e-5 and both product rules hold. The equations
have few independent rows, so the residual also dips at points with no L-function; those fail the product
rules and move when the number of entries changes.
"""
import json
import math
import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.special import loggamma

H = 0.2
Z = 1.0 + 1j * np.arange(-90, 90.0001, H)
SS = np.array([0.5, 0.5 + 1.5j, 0.5 + 3j, 0.5 + 5j, 0.7 + 0.7j, 0.5 + 7j])
BB = np.array([0.0, 0.5, -0.5, 1.0, -1.0, 1.4, -1.4])
SS2 = np.array([0.5, 0.5 + 1.5j, 0.5 + 3j, 0.5 + 5j, 0.7 + 0.7j, 0.5 + 7j, 0.5 + 10j, 0.5 - 4j, 0.6 + 13j, 0.5 - 9j])
TOP, STEP = 22.0, 0.05


def lgR(s):
    return -(s / 2) * math.log(math.pi) + loggamma(s / 2)


def system(kap, eps, N, SS=SS, BB=BB):
    """The real linear equations in (Re a_n, Im a_n), n = 1..N, one pair for each s and each b after the first."""
    kap = np.array(kap, dtype=complex)
    norm = math.pi * np.abs(kap.imag).sum() / 4
    logn = np.log(np.arange(1, N + 1))
    nz = np.exp(-np.outer(logn, Z))
    rows = []
    for s in SS:
        g1 = sum(lgR(s + Z + k) for k in kap) + norm
        g2 = sum(lgR(1 - s + Z + np.conj(k)) for k in kap) + norm
        E1 = np.empty((len(BB), N), dtype=complex)
        E2 = np.empty((len(BB), N), dtype=complex)
        for j, b in enumerate(BB):
            E1[j] = (nz @ (np.exp(g1 + 1j * b * Z) / Z)) * H / (2 * math.pi) * np.exp(-s * logn)
            E2[j] = eps * (nz @ (np.exp(g2 - 1j * b * Z) / Z)) * H / (2 * math.pi) * np.exp((s - 1) * logn)
        for j in range(1, len(BB)):
            c1, c2 = E1[j] - E1[0], E2[j] - E2[0]
            cu, cv = c1 + c2, 1j * (c1 - c2)
            sc = math.sqrt((abs(cu) ** 2 + abs(cv) ** 2).sum())
            rows.append(np.r_[cu.real, cv.real] / sc)
            rows.append(np.r_[cu.imag, cv.imag] / sc)
    return np.array(rows)


def solve(kap, eps, N, real=False, SS=SS):
    """The least-squares entries a_1 = 1, a_2, ..., a_N and the residual."""
    M = system(kap, eps, N, SS=SS)
    A = M[:, 1:N] if real else np.c_[M[:, 1:N], M[:, N + 1:]]
    b = -M[:, 0]
    x = np.linalg.lstsq(A, b, rcond=1e-12)[0]
    a = np.r_[1, x[:N - 1]] + (0 if real else 1j * np.r_[0, x[N - 1:]])
    return float(np.linalg.norm(A @ x - b)), a


def kap3(v):
    return [1j * v[0], 1j * v[1], -1j * (v[0] + v[1])]


def scan3(args):
    p, q, eps = args
    return solve(kap3((p, q)), eps, 8)[0]


def refine3(arg):
    pq, eps = arg
    o = minimize(lambda v: solve(kap3(v), eps, 10)[0], pq, method="Nelder-Mead",
                 options=dict(xatol=1e-8, fatol=1e-13, initial_simplex=[pq, (pq[0] + .03, pq[1]), (pq[0], pq[1] + .03)]))
    return [float(o.x[0]), float(o.x[1]), float(o.fun)]


def grid_minima(pts, res, step):
    key = lambda p, q: (int(round(p / step)), int(round(q / step)))
    g = {key(p, q): r for (p, q), r in zip(pts, res)}
    return [(p, q) for (p, q), r in zip(pts, res)
            if all(r <= g.get((key(p, q)[0] + i, key(p, q)[1] + j), 9) for i in (-1, 0, 1) for j in (-1, 0, 1))]


if __name__ == "__main__":
    OUT = {}
    here = os.path.dirname(os.path.abspath(__file__))

    # 1. SU(2)
    known = json.load(open(os.path.join(here, "classes_by_mass.json")))
    found = []
    for par, eps in ((1, -1), (0, 1)):
        f = lambda r: solve([par + 1j * r, par - 1j * r], eps, 10, real=True)
        rs = np.arange(4, 20.3, 0.05)
        res = np.array([f(r)[0] for r in rs])
        for i in range(1, len(rs) - 1):
            if res[i] < res[i - 1] and res[i] < res[i + 1]:
                o = minimize_scalar(lambda r: f(r)[0], bracket=(rs[i - 1], rs[i], rs[i + 1]), tol=1e-10)
                if o.fun < 1e-4:
                    f2 = lambda r: solve([par + 1j * r, par - 1j * r], eps, 8, real=True, SS=SS2)
                    o = minimize_scalar(lambda r: f2(r)[0], bracket=(o.x - .01, o.x, o.x + .01), tol=1e-11)
                    a = f2(o.x)[1].real
                    found.append(dict(r=round(float(o.x), 5), parity=par, sign=eps, residual=float(o.fun),
                                      a2=round(float(a[1]), 4), a3=round(float(a[2]), 4),
                                      a4_rule=float(abs(a[3] - a[1] ** 2 + 1))))
    found.sort(key=lambda d: d["r"])
    OUT["su2"] = found
    OUT["su2_typical_residual"] = float(np.median(res))
    kr = [x for k, v in known.items() if "r" in k.lower() and isinstance(v, list) for x in v if isinstance(x, (int, float))]
    OUT["su2_values_from_the_classes"] = kr

    # 2. SU(3): scan and refine
    pts = [(p, q) for p in np.arange(0.5, TOP, STEP) for q in np.arange(0, p + 1e-9, STEP) if p + q <= TOP]
    with Pool(8) as P:
        res = np.array(P.map(scan3, [(p, q, 1) for p, q in pts], chunksize=100))
        mins = grid_minima(pts, res, STEP)
        ref = P.map(refine3, [(m, 1) for m in mins])
        ctl_pts = [(p, q) for p in np.arange(0.5, TOP, 0.1) for q in np.arange(0, p + 1e-9, 0.1) if p + q <= TOP]
        ctl = np.array(P.map(scan3, [(p, q, -1) for p, q in ctl_pts], chunksize=100))
        ctl_ref = P.map(refine3, [(m, -1) for m in grid_minima(ctl_pts, ctl, 0.1)])
    OUT["su3_scan"] = dict(points=len(pts), typical_residual=float(np.median(res)), grid_minima=len(mins))
    ctl_ok = 0
    for p, q, r in ctl_ref:
        a = solve(kap3((p, q)), -1, 10)[1]
        ctl_ok += r < 1e-5 and abs(a[3] - a[1] ** 2 + np.conj(a[1])) < 1e-3 and abs(a[5] - a[1] * a[2]) < 1e-2
    OUT["su3_control_sign_minus"] = dict(points=len(ctl_pts), minima_refined=len(ctl_ref), kept=int(ctl_ok))
    forms, seen = [], []
    for p, q, r in sorted(ref, key=lambda t: t[2]):
        if r > 1e-5 or any(abs(p - s[0]) + abs(q - s[1]) < 1e-3 for s in seen):
            continue
        seen.append((p, q))
        o = minimize(lambda v: solve(kap3(v), 1, 10, SS=SS2)[0], (p, q), method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-14))
        p, q = float(o.x[0]), float(abs(o.x[1]))
        r, a = solve(kap3((p, q)), 1, 10, SS=SS2)
        circle = []
        for n in (2, 3, 5):
            x = np.roots([1, -a[n - 1], np.conj(a[n - 1]), -1])
            circle.append(bool(np.all(np.abs(np.abs(x) - 1) < 0.02)))
        o12 = minimize(lambda v: solve(kap3(v), 1, 12, SS=SS2)[0], (p, q), method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-14))
        forms.append(dict(p=round(p, 5), q=round(q, 5), D2=round(1 + p * p + p * q + q * q, 2), residual=r,
                          moved_with_12_entries=float(abs(o12.x[0] - p) + abs(abs(o12.x[1]) - q)),
                          a2=[round(float(a[1].real), 4), round(float(a[1].imag), 4)],
                          a3=[round(float(a[2].real), 4), round(float(a[2].imag), 4)],
                          a5=[round(float(a[4].real), 3), round(float(a[4].imag), 3)],
                          a4_rule=float(abs(a[3] - a[1] ** 2 + np.conj(a[1]))), a6_rule=float(abs(a[5] - a[1] * a[2])),
                          roots_on_circle_2_3_5=circle))
    forms.sort(key=lambda d: d["D2"])
    good = lambda f: f["a4_rule"] < 1e-3 and f["a6_rule"] < 1e-2
    OUT["su3_points_with_small_residual"] = len(forms)
    OUT["su3"] = [f for f in forms if good(f)]
    OUT["su3_points_without_the_product_rule"] = [f for f in forms if not good(f)]
    OUT["su3_refined_minima_rejected"] = len(ref) - len([1 for t in ref if t[2] <= 1e-5])
    OUT["su3_stable_with_12_entries"] = [sum(f["moved_with_12_entries"] < 1e-4 for f in OUT["su3"]), len(OUT["su3"])]
    OUT["su3_others_stable_with_12_entries"] = [sum(f["moved_with_12_entries"] < 1e-4 for f in forms if not good(f)), len(forms) - len(OUT["su3"])]
    OUT["su3_roots_on_circle"] = [sum(sum(f["roots_on_circle_2_3_5"]) for f in OUT["su3"]), 3 * len(OUT["su3"])]
    r1 = found[0]
    lift = min(OUT["su3"], key=lambda f: abs(f["p"] - 2 * r1["r"]) + f["q"])
    OUT["lift_of_the_first_value_of_su2"] = dict(twice_r=2 * r1["r"], p=lift["p"], q=lift["q"],
                                                 a2_squared_minus_1=round(r1["a2"] ** 2 - 1, 4), a2=lift["a2"][0],
                                                 a3_squared_minus_1=round(r1["a3"] ** 2 - 1, 4), a3=lift["a3"][0])
    OUT["su3_list_complete_up_to_D2"] = 1 + 3 * (TOP / 2) ** 2

    with open(os.path.join(here, "lfunction_search.json"), "w") as fh:
        json.dump(OUT, fh, indent=1)
    print("SU(2)")
    for d in found:
        print("  ", d)
    print("from the classes:", kr)
    print(OUT["su3_scan"], OUT["su3_control_sign_minus"], "rejected", OUT["su3_refined_minima_rejected"])
    for f in forms:
        print("  ", f["p"], f["q"], "D2", f["D2"], f"{f['residual']:.0e}", f["a2"], f["a3"], f["a5"], f"{f['a4_rule']:.0e} {f['a6_rule']:.0e}", f"moved {f['moved_with_12_entries']:.0e}", f["roots_on_circle_2_3_5"])
    for k in ("su3_points_with_small_residual", "su3_stable_with_12_entries", "su3_others_stable_with_12_entries", "su3_roots_on_circle", "su3_list_complete_up_to_D2", "lift_of_the_first_value_of_su2"):
        print(k, OUT[k])
