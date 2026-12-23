"""The weight e(trace/p) inside the closed word a b a^-1 b^-1: the factor of each character.

The groups are the arrays of n rows with entries modulo p and determinant 1, n = 2 for SU(2) and n = 3 for SU(3)
(as in group_mod_p.py). The sum over all pairs (a, b) of w(c) rho(c), with c = a b a^-1 b^-1 and w a function of the
class of c, is a number times the identity on each solution rho:

    lambda_chi(w) = 1/(chi(1) |G|^2) sum over c of N(c) w(c) chi(c),      N(c) = the number of pairs with closed word c.

Sign and limit: with w = 1 it is 1/chi(1)^2 (closed_word_series.py); for a commuting group N(c) = |G|^2 at c = 1 and
lambda = w(1).

What is computed for each group: the classes (orbits of g -> h g h^-1), N(c) by a direct count, the characters from
the products of the classes, and for each character
    one wave:      tau_chi = 1/chi(1) sum over g of e(beta trace(g)/p) chi(g)          (the wave with the solution inside)
    closed word:   lambda_chi(beta) with w = e(beta trace/p)

The vacuum's factor is the sum over the levels t of e(beta t/p) n(t), with n(t) the number of pairs whose closed word
has trace t, divided by |G|. With m(t) the number of elements of trace t (so that tau of the vacuum is the same sum
with m in place of n), the formulas tested are

  n = 2:  n(t) = p^2 + 1 + p [3 ((t - 2)/p) + ((t^2 - 4)/p)] - p [t = 2]
  n = 3:  n(t) - m(t) = p^2 [(p - 2) + p (p - 1) (((t - 1)^2 - 4)/p) + p [t = 3] + c p (p [t = 3] - 1)],
          c = 8 when p = 1 modulo 3 and 0 otherwise

with ( /p) the square character. For n = 3 the levels are counted in one pass over the group (function levels):
n(t) = the number of x with trace(a x) = t, a being a fixed element of the class of x^-1.

Run:  python3 closed_word_weight.py          (about 10 minutes; the group of n = 3 at p = 7 has 5,630,688 elements)
      python3 closed_word_weight.py 17       (the levels of n = 3 at one more prime; about 25 minutes at p = 17)
"""
import json
import math
import sys

import numba as nb
import numpy as np


@nb.njit(cache=True)
def mm(a, b, n, p, out):
    for i in range(n):
        for j in range(n):
            s = 0
            for k in range(n):
                s += a[i * n + k] * b[k * n + j]
            out[i * n + j] = s % p


@nb.njit(cache=True)
def det(a, n, p):
    if n == 2:
        return (a[0] * a[3] - a[1] * a[2]) % p
    return (a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6])
            + a[2] * (a[3] * a[7] - a[4] * a[6])) % p


@nb.njit(cache=True)
def inverse(a, n, p, out):
    """Inverse of an array of determinant 1: the array of cofactors, transposed."""
    if n == 2:
        out[0], out[1], out[2], out[3] = a[3], (-a[1]) % p, (-a[2]) % p, a[0]
        return
    out[0] = (a[4] * a[8] - a[5] * a[7]) % p
    out[1] = (a[2] * a[7] - a[1] * a[8]) % p
    out[2] = (a[1] * a[5] - a[2] * a[4]) % p
    out[3] = (a[5] * a[6] - a[3] * a[8]) % p
    out[4] = (a[0] * a[8] - a[2] * a[6]) % p
    out[5] = (a[2] * a[3] - a[0] * a[5]) % p
    out[6] = (a[3] * a[7] - a[4] * a[6]) % p
    out[7] = (a[1] * a[6] - a[0] * a[7]) % p
    out[8] = (a[0] * a[4] - a[1] * a[3]) % p


@nb.njit(cache=True)
def code(a, n, p):
    c = 0
    for i in range(n * n):
        c = c * p + a[i]
    return c


@nb.njit(cache=True)
def build(n, p):
    m = n * n
    total = p ** m
    index = -np.ones(total, dtype=np.int32)
    a = np.zeros(m, dtype=np.int64)
    count = 0
    for c in range(total):
        x = c
        for i in range(m - 1, -1, -1):
            a[i] = x % p
            x //= p
        if det(a, n, p) == 1:
            index[c] = count
            count += 1
    els = np.zeros((count, m), dtype=np.int64)
    for c in range(total):
        if index[c] >= 0:
            x = c
            for i in range(m - 1, -1, -1):
                els[index[c], i] = x % p
                x //= p
    return els, index


@nb.njit(cache=True)
def classes(els, index, gens, n, p):
    N, m = els.shape
    cls = -np.ones(N, dtype=np.int32)
    ginv = np.zeros_like(gens)
    for g in range(gens.shape[0]):
        inverse(gens[g], n, p, ginv[g])
    stack = np.zeros(N, dtype=np.int32)
    t1 = np.zeros(m, dtype=np.int64)
    t2 = np.zeros(m, dtype=np.int64)
    r = 0
    for i in range(N):
        if cls[i] >= 0:
            continue
        cls[i] = r
        top = 0
        stack[0] = i
        while top >= 0:
            x = stack[top]
            top -= 1
            for g in range(gens.shape[0]):
                mm(gens[g], els[x], n, p, t1)
                mm(t1, ginv[g], n, p, t2)
                y = index[code(t2, n, p)]
                if cls[y] < 0:
                    cls[y] = r
                    top += 1
                    stack[top] = y
        r += 1
    return cls, r


@nb.njit(cache=True)
def class_products(els, index, cls, reps, r, n, p):
    """a[i, j, k] = the number of (x, y) in C_i x C_j with x y = the representative of C_k."""
    N, m = els.shape
    a = np.zeros((r, r, r), dtype=np.int64)
    xi = np.zeros(m, dtype=np.int64)
    y = np.zeros(m, dtype=np.int64)
    for x in range(N):
        inverse(els[x], n, p, xi)
        for k in range(r):
            mm(xi, els[reps[k]], n, p, y)
            a[cls[x], cls[index[code(y, n, p)]], k] += 1
    return a


@nb.njit(cache=True)
def closed_words(els, index, cls, reps, sizes, r, n, p):
    """The number of pairs (a, b) with a b a^-1 b^-1 in each class, a over the representatives with the class sizes."""
    N, m = els.shape
    cnt = np.zeros(r, dtype=np.int64)
    ai = np.zeros(m, dtype=np.int64)
    bi = np.zeros(m, dtype=np.int64)
    t1 = np.zeros(m, dtype=np.int64)
    t2 = np.zeros(m, dtype=np.int64)
    t3 = np.zeros(m, dtype=np.int64)
    for i in range(r):
        a = els[reps[i]]
        inverse(a, n, p, ai)
        for b in range(N):
            inverse(els[b], n, p, bi)
            mm(a, els[b], n, p, t1)
            mm(t1, ai, n, p, t2)
            mm(t2, bi, n, p, t3)
            cnt[cls[index[code(t3, n, p)]]] += sizes[i]
    return cnt


@nb.njit(cache=True)
def key(g, p, cube):
    t = (g[0] + g[4] + g[8]) % p
    s = (g[0]*g[4] - g[1]*g[3] + g[0]*g[8] - g[2]*g[6] + g[4]*g[8] - g[5]*g[7]) % p
    rk = 2
    for lam in range(1, p):
        if (lam*lam*lam - t*lam*lam + s*lam - 1) % p == 0 and (3*lam*lam - 2*t*lam + s) % p == 0:
            h = g.copy()
            h[0] = (h[0] - lam) % p; h[4] = (h[4] - lam) % p; h[8] = (h[8] - lam) % p
            zero = True
            for i in range(9):
                if h[i] != 0: zero = False
            if zero:
                rk = 0
            else:
                rk = 1
                for r1 in range(3):
                    for r2 in range(r1 + 1, 3):
                        for c1 in range(3):
                            for c2 in range(c1 + 1, 3):
                                if (h[r1*3+c1]*h[r2*3+c2] - h[r1*3+c2]*h[r2*3+c1]) % p != 0:
                                    rk = 2
            if rk == 2 and p % 3 == 1 and (3*lam - t) % p == 0:
                # three equal eigenvalues, one block: the class splits in three by the cube class of
                # the volume of (v, N v, N N v), N = g/lam - 1
                li = 1
                for y in range(1, p):
                    if (lam*y) % p == 1: li = y
                for i in range(9): h[i] = (h[i]*li) % p
                h2 = np.zeros(9, dtype=np.int64)
                mm(h, h, 3, p, h2)
                for c in range(3):
                    if h2[c] != 0 or h2[3+c] != 0 or h2[6+c] != 0:
                        v0, v1, v2 = 0, 0, 0
                        if c == 0: v0 = 1
                        if c == 1: v1 = 1
                        if c == 2: v2 = 1
                        w0, w1, w2 = h[c], h[3+c], h[6+c]
                        u0, u1, u2 = h2[c], h2[3+c], h2[6+c]
                        dd = (v0*(w1*u2 - w2*u1) - v1*(w0*u2 - w2*u0) + v2*(w0*u1 - w1*u0)) % p
                        # cube class: dd^((p-1)/3) is one of the three cube roots of 1
                        e = 1
                        for _ in range((p - 1)//3): e = (e*dd) % p
                        if e == 1: rk = 2
                        elif e == cube[0]: rk = 3
                        else: rk = 4
                        break
            break
    return (t*p + s)*5 + rk

@nb.njit(cache=True)
def levels(p):
    nk = p*p*5
    cube = np.ones(1, dtype=np.int64)
    for x in range(2, p):
        if (x*x*x) % p == 1:
            cube[0] = x
            break
    rep = np.zeros((nk, 9), dtype=np.int64)
    have = np.zeros(nk, dtype=np.bool_)
    g = np.zeros(9, dtype=np.int64); gi = np.zeros(9, dtype=np.int64); t1 = np.zeros(9, dtype=np.int64)
    n = np.zeros(p, dtype=np.int64); m = np.zeros(p, dtype=np.int64)
    inv = np.zeros(p, dtype=np.int64)
    for x in range(1, p):
        for y in range(1, p):
            if (x*y) % p == 1: inv[x] = y
    for pas in range(2):
        for a0 in range(p):
          g[0] = a0
          for a1 in range(p):
            g[1] = a1
            for a2 in range(p):
              g[2] = a2
              for a3 in range(p):
                g[3] = a3
                for a4 in range(p):
                  g[4] = a4
                  for a5 in range(p):
                    g[5] = a5
                    for a6 in range(p):
                      g[6] = a6
                      for a7 in range(p):
                        g[7] = a7
                        # det = c0 + c1 * g[8]
                        c1 = (a0*a4 - a1*a3) % p
                        c0 = (-a0*a5*a7 + a1*a5*a6 + a2*(a3*a7 - a4*a6)) % p
                        if c1 == 0:
                            if c0 != 1: continue
                            lo, hi = 0, p
                        else:
                            lo = ((1 - c0) * inv[c1]) % p
                            hi = lo + 1
                        for a8 in range(lo, hi):
                            g[8] = a8
                            if pas == 0:
                                k = key(g, p, cube)
                                if not have[k]:
                                    have[k] = True
                                    rep[k] = g
                            else:
                                inverse(g, 3, p, gi)
                                k = key(gi, p, cube)
                                mm(rep[k], g, 3, p, t1)
                                n[(t1[0] + t1[4] + t1[8]) % p] += 1
                                m[(a0 + a4 + a8) % p] += 1
    return n, m, have.sum()


def group(n, p):
    els, index = build(n, p)
    N = len(els)
    gens = []
    for i in range(n):
        for j in range(n):
            if i != j:
                g = np.eye(n, dtype=np.int64)
                g[i, j] = 1
                gens.append(g.reshape(n * n))
    cls, r = classes(els, index, np.array(gens), n, p)
    sizes = np.bincount(cls, minlength=r).astype(np.int64)
    reps = np.array([int(np.argmax(cls == k)) for k in range(r)], dtype=np.int64)
    trace = np.array([int(els[reps[k]].reshape(n, n).trace()) % p for k in range(r)])
    ident = int(cls[index[code(np.eye(n, dtype=np.int64).reshape(n * n), n, p)]])
    a = class_products(els, index, cls, reps, r, n, p)
    cnt = closed_words(els, index, cls, reps, sizes, r, n, p)

    # the characters from the products of the classes
    rng = np.random.default_rng(11)
    S = np.sqrt(sizes.astype(float))
    M = sum((rng.normal() + 1j * rng.normal()) * a[i] for i in range(r))
    _, vec = np.linalg.eig(M * S[None, :] / S[:, None])
    chars = []
    for c in range(r):
        v = vec[:, c] * S
        v = v / v[ident]
        d = math.sqrt(N / float((np.abs(v) ** 2 / sizes).sum()))
        chars.append(d * v / sizes)
    chars = np.array(chars)
    dims = np.rint(chars[:, ident].real).astype(int)
    gram = (chars * sizes[None, :]) @ np.conj(chars.T) / N
    quality = {"dimension_error": float(np.abs(chars[:, ident] - dims).max()),
               "orthogonality_error": float(np.abs(gram - np.eye(r)).max()),
               "sum_d2": int((dims.astype(np.int64) ** 2).sum()), "order": N}
    # the closed word from the characters against the direct count
    pred = N * (chars / dims[:, None]).sum(axis=0)
    quality["closed_word_classes_matching"] = int((np.abs(pred - cnt / sizes) < 1e-6 * N).sum())
    return {"n": n, "p": p, "N": N, "r": r, "sizes": sizes, "trace": trace, "ident": ident, "chars": chars,
            "dims": dims, "count": cnt, "quality": quality}


def factors(G, beta):
    """tau_chi and lambda_chi at the wave e(beta trace/p) for every character."""
    p, N = G["p"], G["N"]
    w = np.exp(2j * np.pi * beta * G["trace"] / p)
    ch, d = G["chars"], G["dims"]
    tau = (ch * (G["sizes"] * w)[None, :]).sum(axis=1) / d
    lam = (ch * (G["count"] * w)[None, :]).sum(axis=1) / d / N ** 2
    return tau, lam


def leg(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


def report(n, p):
    G = group(n, p)
    N, dims = G["N"], G["dims"]
    out = {"n": n, "p": p, "order": N, "classes": G["r"], "quality": G["quality"]}
    _, lam0 = factors(G, 0)
    out["no_weight_max_error_against_1/d^2"] = float(np.abs(lam0 - 1.0 / dims ** 2).max())
    vac = int(np.argmin(np.abs(G["chars"] - 1).sum(axis=1)))
    unit = p ** (3 if n == 2 else 8)
    e = lambda x: np.exp(2j * np.pi * x / p)
    fam, formula_ok, same_as_vacuum = {}, 0, 0
    gauss = sum(leg(x, p) * e(x) for x in range(p))
    for beta in range(1, p):
        t, l = factors(G, beta)
        if n == 2:
            kl = sum(e(beta * (x + pow(x, -1, p))) for x in range(1, p))
            pred = p * kl + 3 * p * leg(beta, p) * gauss * e(2 * beta) - p * e(2 * beta)
            formula_ok += int(abs(l[vac] * N - pred) < 1e-6 and abs(t[vac] - p * kl) < 1e-6)
        for c in range(G["r"]):
            fam.setdefault(int(dims[c]), []).append((abs(t[c]) ** 2 / unit, abs(l[c] * N) ** 2 / unit,
                                                     math.log(abs(l[vac] / l[c])), abs(l[c]) > abs(l[vac]) * (1 + 1e-9)))
    if n == 2:
        out["vacuum_formula_waves_matching"] = [formula_ok, p - 1]
    out["families"] = []
    for d, v in sorted(fam.items()):
        v = np.array(v, dtype=float)
        out["families"].append({"d": d, "cases": len(v), "mean_square_one_wave": float(v[:, 0].mean()),
                                "mean_square_closed_word": float(v[:, 1].mean()),
                                "mean_log_vacuum_over_it": float(v[:, 2].mean()), "above_vacuum": int(v[:, 3].sum())})
    nt, mt = np.zeros(p), np.zeros(p)
    for k in range(G["r"]):
        nt[G["trace"][k]] += G["count"][k] / N
        mt[G["trace"][k]] += G["sizes"][k]
    out["levels"] = {"n": nt.tolist(), "m": mt.tolist()}
    return out


def level_formula(p, n, m):
    c = 8 if p % 3 == 1 else 0
    ok = 0
    for t in range(p):
        d3 = 1 if t == 3 % p else 0
        want = p * p * ((p - 2) + p * (p - 1) * leg((t - 1) ** 2 - 4, p) + p * d3 + c * p * (p * d3 - 1))
        ok += int(n[t] - m[t] == want)
    return ok


if __name__ == "__main__":
    if len(sys.argv) > 1:
        p = int(sys.argv[1])
        n, m, r = levels(p)
        print(p, "classes", int(r), "levels matching", level_formula(p, n, m), "of", p)
        print("n", n.tolist())
        print("m", m.tolist())
        sys.exit()
    OUT = {"groups": [report(n, p) for n, p in [(2, p) for p in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37)]
                      + [(3, 2), (3, 3), (3, 5), (3, 7)]], "levels_su3": []}
    for p in (5, 7, 11, 13):
        n, m, r = levels(p)
        OUT["levels_su3"].append({"p": p, "classes": int(r), "n": n.tolist(), "m": m.tolist(),
                                  "matching": [level_formula(p, n, m), p]})
    with open(__file__.replace(".py", ".json"), "w") as fh:
        json.dump(OUT, fh, indent=1)
    for o in OUT["groups"]:
        print(o["n"], o["p"], o["order"], o["classes"], o["quality"], o["no_weight_max_error_against_1/d^2"],
              o.get("vacuum_formula_waves_matching"))
        for f in o["families"]:
            print("   d=%4d cases=%4d  one wave %.3f  closed word %.3f  log(vacuum/it) %.3f  above vacuum %d" % (
                f["d"], f["cases"], f["mean_square_one_wave"], f["mean_square_closed_word"],
                f["mean_log_vacuum_over_it"], f["above_vacuum"]))
    for o in OUT["levels_su3"]:
        print(o["p"], o["classes"], o["matching"])
