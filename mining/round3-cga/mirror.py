"""P4: Madelung (rock salt, caesium chloride, the plane checkerboard) and Hasimoto's constant from the shell L-functions.

No vector is counted.  The numbers of states come from Frobenius data only:
  three dimensions: r3(m) for squarefree m from the class number h(D) of Q(sqrt(-m)) (a finite sum of the Kronecker
    character, lift.classnum), r3(m) = c2(m) * 2h/(w sqrt|D|) * sqrt(m) * (1 - chi_D(2)/2), c2 = 24, 16, 0 for
    m = {1,2,5,6}, 3, 7 mod 8; then r3(m n^2) = r3(m) a(n), a multiplicative, a(2^e) = 1,
    a(p^e) = sum_{i<=e} p^i - chi_D(p) sum_{i<e} p^i (the shell L-function of round2-quaternions, 8,767 of 8,767).
  two dimensions: r2(N) = 4 sum_{d | N} chi_-4(d)  (Frobenius on i).
The mirror s -> n/2 - s pairs each theta series with its dual under the characters (Poisson summation):
  Z (all of Z^3) with itself; the alternating sign (-1)^N with the coset Z^3 + h, h = (1/2,1/2,1/2), whose squared
  lengths are N/4 with N = 3 mod 8.  Lambda(s) is split at t = lam; the result must not depend on lam.
A direct count of r3 and r2 is made only as a separate check of the generated numbers.
Run time: about 2 seconds.
"""
import json, math
from fractions import Fraction
from mpmath import mp, mpf, pi, gamma, gammainc, sqrt, zeta, dirichlet, nstr
from sympy import factorint
from lift import classnum, kron, disc

mp.dps = 40
NMAX = 400

def r3_shell(m):
    """r3 of a squarefree m from the class number."""
    D = disc(m)
    c2 = {1: 24, 2: 24, 5: 24, 6: 24, 3: 16, 7: 0}[m % 8]
    if c2 == 0:
        return 0
    h, w = classnum(D)
    val = c2 * 2 * h / w * (1 - Fraction(kron(D, 2), 2))
    val *= 1 if -D == m else Fraction(1, 2)          # sqrt(m / |D|), with |D| = m or 4m
    assert val.denominator == 1
    return int(val)

def r3_gen(N):
    f = factorint(N)
    m, n = 1, 1
    for p, e in f.items():
        m *= p ** (e % 2); n *= p ** (e // 2)
    D = disc(m)
    out = r3_shell(m)
    for p, e in factorint(n).items():
        if p == 2:
            continue
        chi = kron(D, p)
        out *= sum(p ** i for i in range(e + 1)) - chi * sum(p ** i for i in range(e))
    return out

def r2_gen(N):
    return 4 * sum((0 if d % 2 == 0 else (1 if d % 4 == 1 else -1)) for d in range(1, N + 1) if N % d == 0)

def direct(n, N):
    R = math.isqrt(N)
    import itertools
    return sum(1 for v in itertools.product(range(-R, R + 1), repeat=n) if sum(x * x for x in v) == N)

def series_value(s, n, a, alpha, a0, b, beta, b0, lam):
    """sum_N a_N (alpha N)^-s continued, from theta_A(t) = t^(-n/2) theta_B(1/t)."""
    s = mpf(s); h = mpf(n) / 2
    L = -a0 * lam ** s / s - b0 * lam ** (s - h) / (h - s)
    for N, aN in a.items():
        if aN:
            c = pi * alpha * N
            L += aN * c ** (-s) * gammainc(s, c * lam)
    for N, bN in b.items():
        if bN:
            c = pi * beta * N
            L += bN * c ** (s - h) * gammainc(h - s, c / lam)
    return pi ** s * L / gamma(s)

if __name__ == "__main__":
    r3 = {N: r3_gen(N) for N in range(1, NMAX + 1)}
    r2 = {N: r2_gen(N) for N in range(1, NMAX + 1)}
    chk3 = sum(r3[N] == direct(3, N) for N in range(1, 151))
    chk2 = sum(r2[N] == direct(2, N) for N in range(1, 151))
    print("generated r3 = direct count:", chk3, "of 150;  r2:", chk2, "of 150")
    q = mpf(1) / 4
    alt3 = {N: (-1) ** N * r3[N] for N in r3}
    odd3 = {N: (r3[N] if N % 8 == 3 else 0) for N in r3}
    alt2 = {N: (-1) ** N * r2[N] for N in r2}
    odd2 = {N: (r2[N] if N % 8 == 2 else 0) for N in r2}
    out = {}
    for lam in (mpf(1), mpf("0.7")):
        Z = series_value(0.5, 3, r3, 1, 1, r3, 1, 1, lam)
        S = series_value(0.5, 3, alt3, 1, 1, odd3, q, 0, lam)
        H = series_value(0.5, 3, odd3, q, 0, alt3, 1, 1, lam)
        S2 = series_value(0.5, 2, alt2, 1, 1, odd2, q, 0, lam)
        vals = {"Madelung NaCl = -S(1/2)": -S, "Hasimoto xi = -Z(1/2)": -Z,
                "Madelung CsCl = (sqrt3/2)(H - Z)(1/2)": sqrt(3) / 2 * (H - Z),
                "plane checkerboard S2(1/2)": S2}
        out[str(lam)] = {k: nstr(v, 32) for k, v in vals.items()}
        for k, v in vals.items():
            print(nstr(lam, 2), k, nstr(v, 32))
    closed = 4 * (sqrt(2) - 1) * zeta(0.5) * dirichlet(0.5, [0, 1, 0, -1])
    print("plane: 4(sqrt2 - 1) zeta(1/2) L(1/2, chi_-4) =", nstr(closed, 32))
    out["closed_plane"] = nstr(closed, 32)
    out["checks"] = {"r3": [chk3, 150], "r2": [chk2, 150]}
    json.dump(out, open(__file__.replace(".py", ".json"), "w"), indent=1)
