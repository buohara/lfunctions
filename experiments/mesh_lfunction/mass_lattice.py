"""The masses at the sharp end of the SU(3) derivative, and Frobenius: a prime is bad for the L-function of a
representation when one of its states is massless modulo that prime.

The derivative (no mesh):  D = d + (N + t E) dt/t.  At the sharp end the characteristic equation of N + t E is
lambda^3 = t, with roots lambda, w lambda, w^2 lambda (w a cube root of 1). A state of a representation R is a weight
(m1, m2, m3): it counts how many times each of the three copies is used. Its solution goes as

    exp(3 (m1 + m2 w + m3 w^2) lambda),      mass = 3 |m1 + m2 w + m3 w^2|,      mass^2 / 9 = norm = sum of (mi - mj)^2 / 2.

Check of the source: R = the three copies themselves has weights (1,0,0), (0,1,0), (0,0,1), norm 1, exponents
3 lambda, 3 w lambda, 3 w^2 lambda, the three solutions of (t d/dt)^3 f = t f. The differences 1 - w (the eight-fold
representation) have norm 3.

Modulo p. The exponent of a state is the whole number m1 + m2 w + m3 w^2 of Q(sqrt -3) times 3 lambda. Where p divides
it (p divides the norm, for p = 1 mod 3; p divides m1 - m3 and m2 - m3, for p = 2 mod 3) the state has no exponent
modulo p: it is massless there.

Prediction. For each representation, with the numbers of Frobenius of kloosterman_su3.py: at a prime where no state
is massless the pure part has its full rank; at a prime where one triple of states (a state and its two turns) is
massless, a pair of numbers of the pure part is replaced by one number of smaller size.

What is counted. B(a, b; q) = q^(a+b) * sum over t in F_q of chi_(a,b)(theta_t), exactly, for q = p, p^2, p^3:
minus B(p^n) is the sum of the n-th powers of the numbers of Frobenius. The ends at t = 0 are known powers of p; what
is left, S_n, belongs to the pure part.
 - Rank 4, no massless state:  the numbers are g, P/g in two pairs (P = p^w), so S_1 and S_2 fix the polynomial
   1 - c1 T + c2 T^2 - P c1 T^3 + P^2 T^4, and S_3 is then predicted with nothing left to fit.
 - One massless triple: one pair (trace a, product P) and one number b:  S_1 = a + b, S_2 = a^2 - 2P + b^2,
   S_3 = a^3 - 3 P a + b^3. Two unknowns, three equations.

Method: the field of q elements from a primitive polynomial; the trace of x^j by its linear recurrence; Kl_3 as a
convolution on the gear of q - 1 teeth; arithmetic modulo four primes l = 1 mod p, joined by the Chinese remainder
theorem (as in kloosterman_su3.py).

Run:  python3 mass_lattice.py        (about a minute)
"""
import itertools
import json
import os

import numpy as np
import sympy as sp

from kloosterman_su3 import aux_primes, branching

HERE = os.path.dirname(os.path.abspath(__file__))
REPS = [(2, 1), (4, 0), (3, 1), (5, 0)]


# ---------------------------------------------------------------- the states and their masses
def weights(a, b):
    """the weights (m1, m2, m3) of the representation (a, b), with multiplicity"""
    x, y = sp.symbols("x y")
    e1, e2 = x + y + 1, x * y + x + y
    h = [sp.Integer(1), e1, sp.expand(e1 * e1 - e2)]
    for j in range(3, a + b + 2):
        h.append(sp.expand(e1 * h[j - 1] - e2 * h[j - 2] + x * y * h[j - 3]))
    s = sp.Poly(sp.expand(h[a + b] * h[b] - (h[a + b + 1] * h[b - 1] if b else 0)), x, y)
    return {(m1, m2, a + 2 * b - m1 - m2): int(c) for (m1, m2), c in s.terms()}


def norm(m):
    return (m[0] - m[1]) ** 2 + (m[1] - m[2]) ** 2 + (m[0] - m[2]) ** 2 >> 1


def massless(a, b, p):
    """number of weights (with multiplicity) whose exponent m1 + m2 w + m3 w^2 is zero modulo p, beyond the weight 0"""
    W = weights(a, b)
    if p % 3 == 1:
        w = next(v for v in range(2, p) if pow(v, 3, p) == 1)
        hit = [m for m in W if norm(m) and (m[0] + m[1] * w + m[2] * w * w) % p == 0]
    else:
        hit = [m for m in W if norm(m) and (m[0] - m[2]) % p == 0 and (m[1] - m[2]) % p == 0]
    return sum(W[m] for m in hit), sorted(hit)


# ---------------------------------------------------------------- the field of q = p^n elements
def trace_table(p, n):
    """Tr(x^j) for j = 0 .. q - 2, with x a generator of the units of F_p[x]/(f), f primitive of degree n"""
    q = p ** n
    if n == 1:
        g = int(sp.primitive_root(p))
        out, v = np.empty(q - 1, dtype=np.int64), 1
        for j in range(q - 1):
            out[j] = v
            v = v * g % p
        return out
    X = sp.symbols("X")
    fac = [int(r) for r in sp.primefactors(q - 1)]
    for co in itertools.product(range(p), repeat=n):          # f = X^n + co[n-1] X^(n-1) + ... + co[0]
        if co[0] == 0:
            continue

        def mul(u, v):
            r = [0] * (2 * n - 1)
            for i, ui in enumerate(u):
                if ui:
                    for k, vk in enumerate(v):
                        r[i + k] = (r[i + k] + ui * vk) % p
            for d in range(2 * n - 2, n - 1, -1):
                c = r[d]
                if c:
                    for k in range(n):
                        r[d - n + k] = (r[d - n + k] - c * co[k]) % p
            return r[:n]

        def power(e):
            r, base = [1] + [0] * (n - 1), [0, 1] + [0] * (n - 2)
            while e:
                if e & 1:
                    r = mul(r, base)
                base = mul(base, base)
                e >>= 1
            return r

        one = [1] + [0] * (n - 1)
        if power(q - 1) != one or any(power((q - 1) // r) == one for r in fac):
            continue
        # power sums of the roots of f: s_0 = n, Newton's identities, then the recurrence of f
        e = [1] + [(-1) ** k * co[n - k] % p for k in range(1, n + 1)]      # elementary symmetric functions
        s = [n % p]
        for k in range(1, n):
            s.append((sum((-1) ** (i - 1) * e[i] * s[k - i] for i in range(1, k)) + (-1) ** (k - 1) * k * e[k]) % p)
        out = np.empty(q - 1, dtype=np.int64)
        out[:n] = s
        for j in range(n, q - 1):
            out[j] = -sum(co[k] * int(out[j - n + k]) for k in range(n)) % p
        return out
    raise RuntimeError("no primitive polynomial")


def convolve(A, B, l):
    """cyclic convolution modulo l"""
    N = len(A)
    out = np.zeros(N, dtype=np.int64)
    B2 = np.concatenate([B, B])
    idx = np.arange(N)
    for j in range(N):                                          # out[m] += A[j] * B[m - j]
        out = (out + int(A[j]) * B2[(idx - j) % N]) % l
    return out


def B_sums(p, n, reps):
    """B(a, b; p^n), exactly"""
    q = p ** n
    tr = trace_table(p, n)
    ls = aux_primes(p, 4)
    res = {r: [] for r in reps}
    top = max(a + b for a, b in reps) + 2
    for l in ls:
        g = 2
        while pow(g, (l - 1) // p, l) == 1:
            g += 1
        z = pow(g, (l - 1) // p, l)
        zp = np.ones(p, dtype=np.int64)
        for r in range(1, p):
            zp[r] = zp[r - 1] * z % l
        A = zp[tr]
        e1 = convolve(convolve(A, A, l), A, l)                  # Kl_3 at t = x^m
        e2 = q % l * np.roll(e1, (q - 1) // 2) % l              # q * Kl_3(-t)
        e3 = pow(q, 3, l)
        h = [np.ones(q - 1, dtype=np.int64), e1.copy(), (e1 * e1 - e2) % l]
        for j in range(3, top):
            h.append((e1 * h[j - 1] % l - e2 * h[j - 2] % l + e3 * h[j - 3]) % l)
        for a, b in reps:
            s = h[a + b] * h[b] % l
            if b:
                s = (s - h[a + b + 1] * h[b - 1]) % l
            res[(a, b)].append(int(s.sum() % l) * pow(pow(q, b, l), -1, l) % l)
    M = int(np.prod([int(v) for v in ls], dtype=object))
    out = {}
    for r in reps:
        v = int(sp.ntheory.modular.crt(ls, res[r])[0])
        out[r] = v - M if v > M // 2 else v
    return out


# ---------------------------------------------------------------- the test
def main():
    info = {r: branching(*r) for r in REPS}
    stored = json.load(open(os.path.join(HERE, "kloosterman_su3.json")))
    print("The states and their masses: norm = mass^2 / 9, with the number of states")
    for r in REPS + [(1, 0), (1, 1)]:
        W = weights(*r)
        tally = {}
        for m, c in W.items():
            tally[norm(m)] = tally.get(norm(m), 0) + c
        print(f"  {r}: " + ", ".join(f"norm {k}: {v}" for k, v in sorted(tally.items())))

    cube = [5, 7, 11, 13, 17]                                   # p^3 up to 4913
    square = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
    S = {}
    for p in square:
        for n in (1, 2, 3) if p in cube else (1, 2):
            Bq = B_sums(p, n, REPS + [(1, 0), (1, 1)])
            q = p ** n
            assert Bq[(1, 0)] == -1 and Bq[(1, 1)] == -(q + 1), (p, n, Bq)
            if n == 1:
                assert all(Bq[r] == stored["B"][str(p)][f"{r[0]},{r[1]}"] for r in REPS)
            for r in REPS:
                end0 = sum(m * q ** (r[0] + r[1] - j) for j, m in info[r][3].items())
                v = -Bq[r] - end0
                assert v % q ** 3 == 0
                S[(r, p, n)] = v // q ** 3                       # power sum of the pure part, in units of p^3
    print("\nB(1,0; q) = -1 and B(1,1; q) = -(q + 1) at every q = p, p^2, p^3 counted; q = p agrees with kloosterman_su3.json")

    out = {}
    print("\nThe test.  P = p^w is the product of a pair;  'full' = two pairs fitted from S_1, S_2;  'drop' = one pair and one number")
    passed = tried = 0
    for r in REPS:
        a_, b_ = r
        rank = (info[r][0] - info[r][1]) // 3 - sum(info[r][3].values()) - (info[r][1] + 2 * info[r][2]) // 3
        w = 2 * (a_ + b_) + 1 - 6
        print(f"\n  {r}: rank {rank}, pairs of product p^{w}")
        out[str(r)] = {}
        for p in square:
            P = p ** w
            k, hit = massless(a_, b_, p)
            s1, s2 = S[(r, p, 1)], S[(r, p, 2)]
            s3 = S.get((r, p, 3))
            row = {"massless states": k, "S": [s1, s2, s3]}
            if rank == 2:
                # full: one pair, trace s1: S_2 = s1^2 - 2 P.  drop: one number b alone: S_2 = s1^2
                full, drop = s2 == s1 * s1 - 2 * P, s2 == s1 * s1
                verdict = "full" if full else "drop" if drop else "neither"
                extra = f"number {s1}" if drop else f"trace {s1}"
            else:
                c1 = s1
                c2 = sp.Rational(s1 * s1 - s2, 2)
                X = sp.symbols("X")
                poly = sp.Poly(X ** 4 - c1 * X ** 3 + c2 * X ** 2 - P * c1 * X + P * P, X)
                roots = [complex(v) for v in poly.nroots(n=30)]
                onc = c2.q == 1 and all(abs(abs(v) - P ** 0.5) < 1e-6 * P ** 0.5 for v in roots)
                pred3 = c1 * s2 - c2 * s1 + 3 * P * c1                # Newton: p3 = e1 p2 - e2 p1 + 3 e3
                full = onc and (s3 is None or pred3 == s3)
                # drop: s1 = a + b, s2 = a^2 - 2P + b^2, with b a whole number
                sol = []
                for b in range(-int(4 * P ** 0.5) - 1, int(4 * P ** 0.5) + 2):
                    a = s1 - b
                    if a * a - 2 * P + b * b == s2 and a * a <= 4 * P:
                        if s3 is None or a ** 3 - 3 * P * a + b ** 3 == s3:
                            sol.append((a, b))
                drop = bool(sol)
                verdict = "full" if full else "drop" if drop else "neither"
                fac = sp.factor_list(poly.as_expr())[1]
                extra = (f"c1 = {c1}, c2 = {c2}" + ("" if len(fac) == 1 else f", factors over Q: {[sp.Poly(f, X).degree() for f, _ in fac]}")
                         if full else f"pair of trace {sol[0][0]}, number {sol[0][1]}" if drop else f"c1 = {c1}, c2 = {c2}")
                row.update({"c1": int(c1), "c2": str(c2)})
            want = "full" if k == 0 else "drop"
            tried += 1
            passed += verdict == want
            row.update({"predicted": want, "found": verdict})
            out[str(r)][str(p)] = row
            print(f"    p = {p:2d}  massless states: {k}  predicted {want:4s}  found {verdict:7s}  {extra}"
                  + (f"   [S_3 counted]" if s3 is not None else "") + (f"   states {hit[:3]}" if k else ""))
    print(f"\nPrediction and count agree at {passed} of {tried} cases")
    json.dump({"test": out, "passed": passed, "tried": tried}, open(os.path.join(HERE, "mass_lattice.json"), "w"), indent=0)


if __name__ == "__main__":
    main()
