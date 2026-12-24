"""Shared tools for rows 5 to 8 (resistors, charges, vortices, slow flow). Imported by the row scripts; no run time of its own.

Everything here is derived in FINDINGS.md from the characters of the derivative of each system:
  - sums over the whole vectors n of a group Z^d with weight |n|^(-2s), continued in s with the Gaussian wave
    e^(-pi t n^2): the sum over the group and the sum over its characters are exchanged (Poisson's identity);
  - Dirichlet L-functions from Frobenius on a root (chi_d(p) says whether x -> x^p fixes sqrt(d)).
"""
from mpmath import mp, mpf, pi, gamma, gammainc, zeta

mp.dps = 40


def shells(d, nmax, shift=False):
    """{squared length: number of whole vectors of Z^d with that squared length <= nmax}.
    With shift=True the vectors are those of Z^d + (1/2,...,1/2), and the key is 4 * squared length."""
    if shift:
        top = 4 * nmax
        one, k = {}, 1
        while k * k <= top:
            one[k * k] = 2
            k += 2
    else:
        top = nmax
        one, k = {0: 1}, 1
        while k * k <= top:
            one[k * k] = 2
            k += 1
    out = {0: 1}
    for _ in range(d):
        new = {}
        for a, ca in out.items():
            for b, cb in one.items():
                if a + b <= top:
                    new[a + b] = new.get(a + b, 0) + ca * cb
        out = new
    return out


def continued_sum(d, s, signed, nmax=40):
    """The sum over nonzero whole vectors n of Z^d of c(n) |n|^(-2s), continued in s.
    c(n) = 1 (signed=False) or (-1)^(sum of the coordinates) (signed=True).
    pi^-s Gamma(s) S(s) = -1/s [+ 1/(s - d/2) if not signed]
                          + sum_n c(n) (pi n^2)^-s Gamma(s, pi n^2)
                          + sum_k (pi k^2)^(s-d/2) Gamma(d/2 - s, pi k^2),
    with k over the characters: Z^d without 0 (not signed) or Z^d + 1/2 (signed)."""
    s = mpf(s)
    total = -1 / s
    if not signed:
        total += 1 / (s - mpf(d) / 2)
    for n, c in shells(d, nmax).items():
        if n == 0:
            continue
        sign = (-1) ** n if signed else 1          # parity of the sum of coordinates = parity of the squared length
        x = pi * n
        total += sign * c * x ** (-s) * gammainc(s, x)
    for k4, c in shells(d, nmax, shift=signed).items():
        if k4 == 0:
            continue
        x = pi * mpf(k4) / (4 if signed else 1)
        total += c * x ** (s - mpf(d) / 2) * gammainc(mpf(d) / 2 - s, x)
    return total * pi ** s / gamma(s)


def kron(d, n):
    """The quadratic character chi_d(n) (Kronecker symbol), by PARI."""
    from cypari import pari
    return int(pari.kronecker(d, n))


def L(d, s):
    """L(s, chi_d) from Hurwitz zeta values: |d|^-s sum_a chi_d(a) zeta(s, a/|d|)."""
    q = abs(d)
    return sum(kron(d, a) * zeta(s, mpf(a) / q) for a in range(1, q) if kron(d, a)) / mpf(q) ** s


def frobenius_on_root(d, p):
    """+1 if x -> x^p fixes sqrt(d) modulo p, -1 if it sends it to -sqrt(d), 0 if p divides d.
    Computed as d^((p-1)/2) modulo p, which is (sqrt d)^p / sqrt d."""
    if d % p == 0:
        return 0
    if p == 2:
        return 1 if d % 8 == 1 else -1
    return 1 if pow(d % p, (p - 1) // 2, p) == 1 else -1


PRIMES = [p for p in range(2, 100) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
