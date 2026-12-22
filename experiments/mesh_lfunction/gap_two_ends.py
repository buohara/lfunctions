"""The two ends of the derivative of SU(n) with no mesh: the gap as the sharp pole, the constants between the ends, and
the mild sources that give a closed formula modulo p.

The derivative (no mesh, one coupling line t):

    D = d + (N + t E) dt/t,     N = one step up the n copies,   E = the step that closes the ring.

Source of the equations. A flat section is (f, th f, ..., th^(n-1) f) with th = t d/dt, and th^n f = t f.
 - Mild end t = 0: the residue is N. One turn gives exp(2 pi i N), a single block, and the solutions are polynomials of
   degree n - 1 in log t.
 - Sharp end t = infinity: the characteristic equation of N + t E is  lambda^n = t,  and the solutions go as
   exp(n lambda), lambda = zeta^j t^(1/n).
 Sign and limit: for n = 2 the equation is th^2 f = t f, with solutions I_0(2 sqrt t) and K_0(2 sqrt t); K_0(x) is
 -log(x/2) - gamma near 0 and sqrt(pi/2x) e^(-x) far away (checked below as the case n = 2).

Cauchy's formula for this derivative. The solution that decays at the sharp end is

    K_n(t) = (1/2 pi i) * integral of Gamma(s)^n t^(-s) ds         (it obeys th^n K = (-1)^n t K),

and its twin modulo p is the sum over the gear of p - 1 teeth,

    Kl_n(t) = (1/(p-1)) * sum over tooth numbers a of g(a)^n chi_a(t)^(-1),     g(a) = sum over x of chi_a(x) e(x/p).

What is measured.
 A. Over the real numbers, n = 2, 3, 4: the mild end of K_n is the residue of Gamma(s)^n t^(-s) at s = 0, a polynomial
    in log t with gamma, zeta(2), zeta(3); the sharp end is (2 pi)^((n-1)/2) n^(-1/2) t^(-(n-1)/2n) exp(-n t^(1/n)).
    With x = n t^(1/n) (decay e^(-x)), the top two terms at the mild end are a power of log(x e^gamma / n):
    the gap in units of the scale of the logarithm is n e^(-gamma).
 B. Modulo p, the pole: |g(a)|^2 = p at every tooth number but a = 0, where g = -1.
 C. Modulo p, a mild source with eigenvalues the n-th roots of 1 (tooth numbers 0, (p-1)/n, ..., (n-1)(p-1)/n on the
    n turns) and the same sharp end has a closed formula:
        sum over x_1 ... x_n = t of chi_1(x_1) ... chi_n(x_n) e((x_1 + ... + x_n)/p)
            = C_n * sum over u with u^n = t of e(n u / p),         C_n = g(psi) g(psi^2) ... g(psi^(n-1)).
    The right side is the n exponentials exp(n lambda), lambda^n = t, read modulo p. (Hasse and Davenport's product
    formula, the twin of Gauss's multiplication formula for Gamma; n = 2 is the Salie sum.)
 D. The five mild sources of SU(3) with rational data: the moments of |trace| of the class at each t, against
    SU(3) (1, 2, 6) and against three phases of product 1 on a third of the line (1, 5, 31).

Literature (from memory, not searched again for this script): C is Hasse-Davenport, and in Katz's "Exponential Sums
and Differential Equations" the source {1, w, w^2} is the Kummer-induced case; the constants of A are the Gamma class
of the projective plane (Galkin, Golyshev, Iritani); the same equation is the supersymmetric sigma model on the
projective plane (Cecotti and Vafa), where the masses are exact. Nothing here is the gap of the 4D field.

Run:  python3 gap_two_ends.py [bound on p, default 400]      (a few seconds)
"""
import json
import os
import sys

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------- A. the real numbers
def K(n, t):
    """(1/2 pi i) * integral of Gamma(s)^n t^(-s) ds along Re s = c, with c at the saddle t^(1/n)."""
    t = mp.mpf(t)
    c = max(mp.mpf(1) / 2, t ** (mp.mpf(1) / n))
    f = lambda y: mp.re(mp.gamma(c + 1j * y) ** n * t ** (-(c + 1j * y)))
    w = 2 * mp.sqrt(c) + 2
    pts = [0] + [w * k for k in range(1, 13)]
    return 2 * mp.quad(f, pts) / (2 * mp.pi)


def mild(n, t):
    """Residue of Gamma(s)^n t^(-s) at s = 0."""
    L, g, z2, z3 = mp.log(t), mp.euler, mp.zeta(2), mp.zeta(3)
    A = L + n * g
    if n == 2:
        return -A
    if n == 3:
        return A ** 2 / 2 + 3 * z2 / 2
    if n == 4:
        return -A ** 3 / 6 - 2 * z2 * A - mp.mpf(4) / 3 * z3
    raise ValueError(n)


def sharp(n, t):
    t = mp.mpf(t)
    return (2 * mp.pi) ** (mp.mpf(n - 1) / 2) / mp.sqrt(n) * t ** (-mp.mpf(n - 1) / (2 * n)) * mp.exp(-n * t ** (mp.mpf(1) / n))


def part_A():
    mp.mp.dps = 30
    out = []
    print("A. The real numbers: the two ends of K_n(t) = (1/2 pi i) int Gamma(s)^n t^(-s) ds")
    for n in (2, 3, 4):
        row = {"n": n, "gap over scale of the logarithm": float(n * mp.exp(-mp.euler))}
        small = []
        for t in ("1e-6", "1e-9", "1e-12"):
            d = K(n, t) - mild(n, mp.mpf(t))
            small.append((t, float(d)))
        large = []
        for x in (30, 60, 120, 240):
            t = (mp.mpf(x) / n) ** n
            large.append((x, float(K(n, t) / sharp(n, t))))
        row["mild end: K - residue at t"] = small
        row["sharp end: K / leading term at x"] = large
        out.append(row)
        print(f"  n = {n}   gap / scale of the logarithm = n e^(-gamma) = {row['gap over scale of the logarithm']:.6f}")
        print("     mild end,  K_n - residue:      " + "   ".join(f"t={t}: {d:+.2e}" for t, d in small))
        print("     sharp end, K_n / leading term: " + "   ".join(f"x={x}: {r:.5f}" for x, r in large))
    d = K(2, "0.3") - 2 * mp.besselk(0, 2 * mp.sqrt("0.3"))
    print(f"  limit n = 2: K_2(t) - 2 K_0(2 sqrt t) at t = 0.3: {float(d):+.2e}")
    return out


# ---------------------------------------------------------------- the gear of p - 1 teeth
def gear(p):
    g = int(sp.primitive_root(p))
    pw = np.empty(p - 1, dtype=np.int64)
    x = 1
    for j in range(p - 1):
        pw[j] = x
        x = x * g % p
    return g, pw


def sums(p, pw, teeth):
    """S(t = g^m) = sum over x_1...x_n = t of prod chi_(a_k)(x_k) e(x_k/p), by convolution on the gear.
    Returns the array over m."""
    j = np.arange(p - 1)
    e = np.exp(2j * np.pi * pw / p)
    F = np.ones(p - 1, dtype=complex)
    for a in teeth:
        F = F * np.fft.fft(np.exp(2j * np.pi * a * j / (p - 1)) * e)
    return np.fft.ifft(F)


def direct(p, teeth):
    """The same sum by plain enumeration (n = 3 only), as a check of the convolution."""
    g, pw = gear(p)
    log = {int(v): k for k, v in enumerate(pw)}
    chi = lambda a, x: np.exp(2j * np.pi * a * log[x] / (p - 1))
    out = np.zeros(p - 1, dtype=complex)
    for x in range(1, p):
        for y in range(1, p):
            for z in range(1, p):
                out[log[x * y * z % p]] += chi(teeth[0], x) * chi(teeth[1], y) * chi(teeth[2], z) * np.exp(2j * np.pi * (x + y + z) / p)
    return out


def gauss(p, pw, a):
    j = np.arange(p - 1)
    return np.sum(np.exp(2j * np.pi * a * j / (p - 1)) * np.exp(2j * np.pi * pw / p))


def part_B(primes):
    ok = 0
    for p in primes:
        g, pw = gear(p)
        G = np.array([gauss(p, pw, a) for a in range(p - 1)])
        if abs(G[0] + 1) < 1e-8 and np.max(np.abs(np.abs(G[1:]) ** 2 - p)) < 1e-6:
            ok += 1
    print(f"B. The pole on the gear: g = -1 at tooth number 0 and |g|^2 = p at the others: {ok} of {len(primes)} primes")
    return {"passed": ok, "tried": len(primes)}


def part_C(primes):
    print("C. The mild source with eigenvalues the n-th roots of 1: the closed formula C_n * sum_{u^n = t} e(n u/p)")
    res = {}
    for n in (2, 3, 4, 5, 6):
        ok = tried = 0
        worst = 0.0
        for p in primes:
            if (p - 1) % n:
                continue
            g, pw = gear(p)
            q = (p - 1) // n
            S = sums(p, pw, [k * q for k in range(n)])
            C = np.prod([gauss(p, pw, k * q) for k in range(1, n)])
            R = np.zeros(p - 1, dtype=complex)
            for ju in range(p - 1):                      # u = g^ju,  u^n = g^(n ju)
                R[(n * ju) % (p - 1)] += np.exp(2j * np.pi * (n * int(pw[ju]) % p) / p)
            err = np.max(np.abs(S - C * R)) / np.max(np.abs(S))
            worst = max(worst, err)
            tried += 1
            ok += err < 1e-9
        res[n] = {"passed": int(ok), "tried": tried, "largest relative error": float(worst)}
        print(f"  n = {n}: {ok} of {tried} primes = 1 mod {n}, every t (largest error over largest value {worst:.1e})")
    # the case by hand
    p = 7
    g, pw = gear(p)
    S = sums(p, pw, [0, 2, 4])
    D = direct(p, [0, 2, 4])
    log = {int(v): k for k, v in enumerate(pw)}
    print("  by hand, p = 7, n = 3: the cube roots of 1 are 1, 2, 4, and e(3/7) + e(6/7) + e(5/7) = (-1 - sqrt(-7))/2")
    print("     t :        " + "  ".join(f"{t:>14d}" for t in range(1, 7)))
    print("     sum / 7 :  " + "  ".join(f"{S[log[t]].real / 7:+6.3f}{S[log[t]].imag / 7:+6.3f}i" for t in range(1, 7)))
    print(f"     (-1 - sqrt(-7))/2 = -0.500-1.323i ;  convolution against plain enumeration: {np.max(np.abs(S - D)):.1e}")
    K3 = sums(p, pw, [0, 0, 0])
    print("     Kl_3(t)/7 :" + "  ".join(f"{K3[log[t]].real / 7:+6.3f}{K3[log[t]].imag / 7:+6.3f}i" for t in range(1, 7)))
    res["hand"] = {"p": 7, "sum over 7 at t = 1..6": [[float(S[log[t]].real / 7), float(S[log[t]].imag / 7)] for t in range(1, 7)],
                   "Kl3 over 7 at t = 1..6": [[float(K3[log[t]].real / 7), float(K3[log[t]].imag / 7)] for t in range(1, 7)]}
    return res


def part_D(primes):
    print("D. The five mild sources of SU(3): mean of |trace|^2, |trace|^4, |trace|^6 of the class over t")
    print("   reference: SU(3) gives 1, 2, 6; three phases of product 1 on a third of the line give 1, 5, 31")
    classes = [("{1, 1, 1}", 1, lambda q: [0, 0, 0]),
               ("{1, -1, -1}", 2, lambda q: [0, q, q]),
               ("{1, w, w^2}", 3, lambda q: [0, q, 2 * q]),
               ("{1, i, -i}", 4, lambda q: [0, q, 3 * q]),
               ("{1, z6, 1/z6}", 6, lambda q: [0, q, 5 * q])]
    res = {}
    for name, order, teeth in classes:
        rows = []
        for p in primes:
            if (p - 1) % order:
                continue
            g, pw = gear(p)
            S = np.abs(sums(p, pw, teeth((p - 1) // order))) / p
            rows.append((p, float(np.mean(S ** 2)), float(np.mean(S ** 4)), float(np.mean(S ** 6))))
        big = [r for r in rows if r[0] > 200]
        m = np.mean(np.array([r[1:] for r in big]), axis=0)
        last = rows[-1]
        res[name] = {"order": order, "primes": len(rows), "mean over primes above 200": [float(v) for v in m],
                     "largest prime": list(last)}
        print(f"   {name:<14s} order {order}: {len(rows):2d} primes; mean over the {len(big)} primes above 200: "
              f"{m[0]:.3f}  {m[1]:.3f}  {m[2]:.3f};   at p = {last[0]}: {last[1]:.3f}  {last[2]:.3f}  {last[3]:.3f}")
    return res


def main():
    bound = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    primes = [int(p) for p in sp.primerange(5, bound)]
    out = {"A": part_A()}
    out["B"] = part_B(primes)
    out["C"] = part_C(primes)
    out["D"] = part_D(primes)
    with open(os.path.join(HERE, "gap_two_ends.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
