"""Row 1, the ring of N masses and springs. Run time: about 1 min. Output: results_row1.json and the screen.

Chain: action -> D = e_t d/dt + e_r (R - 1), R the turn of the ring by one mass -> characters of the group of
turns, R -> X with X^N = 1 -> the numbers X in Q(zeta_N) and the squared frequencies (1 - X)(1 - 1/X) in its real
part -> Frobenius X -> X^p -> zeta functions of the fields Q(zeta_m), m dividing N -> compared with the known
frequencies 2 - 2 cos(2 pi k / N), the product N^2, and values L(1, chi).
"""
import json
from math import gcd
import numpy as np
import sympy as sp
import mpmath as mp
import cypari
from common import MV, primes_below

pari = cypari.pari
pari.allocatemem(512 * 10**6)
mp.mp.dps = 40
R = {}

# ---- 1. the equation from the action, its sign and one limit -------------------------------------------------
N = 6
t = sp.symbols("t")
q = [sp.Function("q%d" % j)(t) for j in range(N)]
sig = (1, -1)                                           # e_t^2 = +1, e_r^2 = -1
lag = 0
for j in range(N):
    Dq = MV({1: sp.diff(q[j], t), 2: q[(j + 1) % N] - q[j]}, sig)       # D q at mass j: a vector
    sq = Dq * Dq
    assert sq.grades() in ([0], [])                     # the square of a vector is a scalar
    lag += sp.Rational(1, 2) * sq.scalar_part()
eqs = [sp.diff(sp.diff(lag, sp.diff(q[j], t)), t) - sp.diff(lag, q[j]) for j in range(N)]
ok_eq = all(sp.simplify(eqs[j] - (sp.diff(q[j], t, 2) - (q[(j + 1) % N] - 2 * q[j] + q[j - 1]))) == 0 for j in range(N))
# sign: one displaced mass is pulled back; limit: all masses displaced equally feel no force
force0 = [sp.simplify(-(eqs[j] - sp.diff(q[j], t, 2)).subs({q[k]: (1 if k == 0 else 0) for k in range(N)})) for j in range(N)]
force_rigid = [sp.simplify(-(eqs[j] - sp.diff(q[j], t, 2)).subs({q[k]: 1 for k in range(N)})) for j in range(N)]
R["equation"] = dict(matches_action=bool(ok_eq), force_on_displaced_mass=int(force0[0]), force_rigid_turn=[int(f) for f in force_rigid])
print("equation of motion from the action: q_j'' = q_(j+1) - 2 q_j + q_(j-1):", ok_eq)
print("sign: force on a single displaced mass =", force0[0], "(pulled back); limit: rigid turn, forces =", force_rigid)

# ---- 2. first match: the characters against a direct solution and the known frequencies ----------------------
cases = good = 0
for N in range(2, 61):
    pot = np.zeros((N, N))
    for j in range(N):                                  # potential energy (1/2) sum (q_(j+1) - q_j)^2 as a form
        a, b = j, (j + 1) % N
        pot[a, a] += 1; pot[b, b] += 1; pot[a, b] -= 1; pot[b, a] -= 1
    direct = np.sort(np.linalg.eigvalsh(pot))
    X = np.exp(2j * np.pi * np.arange(N) / N)
    chars = np.sort(((1 - X) * (1 - 1 / X)).real)
    known = np.sort(2 - 2 * np.cos(2 * np.pi * np.arange(N) / N))
    cases += 1
    good += bool(np.allclose(direct, chars, atol=1e-10) and np.allclose(chars, known, atol=1e-12))
R["first_match"] = dict(rings=[2, 60], passed=good, tried=cases)
print("squared frequencies (1 - X)(1 - 1/X), X^N = 1, equal the direct solution and 2 - 2cos(2 pi k/N): %d of %d rings" % (good, cases))

# ---- 3. the product over the moving modes, and where it sits --------------------------------------------------
x = sp.symbols("x")
cases = good = 0
for N in range(2, 201):
    quotient = sp.div(sp.Poly(x**N - 1, x), sp.Poly(x - 1, x))[0]
    exact = quotient.eval(1) ** 2                       # the product of (1 - X) over X != 1, squared
    numeric = mp.fprod(2 - 2 * mp.cos(2 * mp.pi * k / N) for k in range(1, N))
    cases += 1
    good += (exact == N * N) and abs(numeric - N * N) < mp.mpf(10) ** -25 * N * N
R["product"] = dict(rings=[2, 200], passed=good, tried=cases)
print("product of the squared frequencies of the moving modes = N^2: %d of %d rings" % (good, cases))
cases = good = units = 0
for m in range(2, 401):                                 # the modes of exact order m
    val = mp.fprod(2 - 2 * mp.cos(2 * mp.pi * k / m) for k in range(1, m) if gcd(k, m) == 1)
    f = sp.factorint(m)
    expect = list(f)[0] ** 2 if len(f) == 1 else 1
    cases += 1
    good += abs(val - expect) < mp.mpf(10) ** -25
    units += (expect == 1)
R["product_by_order"] = dict(orders=[2, 400], passed=good, tried=cases, orders_with_product_1=units)
print("modes of order m multiply to p^2 where m is a power of the prime p, and to 1 otherwise: %d of %d orders (%d orders give 1)" % (good, cases, units))

# with a mass term M - X - 1/X: the product over all N modes is a^N + a^-N - 2, a + 1/a = M
cases = good = 0
for M in range(3, 8):
    L = [2, M]
    for n in range(2, 41):
        L.append(M * L[-1] - L[-2])
    for N in range(2, 41):
        numeric = mp.fprod(M - 2 * mp.cos(2 * mp.pi * k / N) for k in range(N))
        cases += 1
        good += abs(numeric - (L[N] - 2)) < mp.mpf(10) ** -20 * L[N]
R["product_with_mass"] = dict(passed=good, tried=cases, M=[3, 7], rings=[2, 40])
print("with M: product of (M - X - 1/X) over X^N = 1 equals a^N + a^-N - 2: %d of %d" % (good, cases))

# ---- 4. Frobenius: X -> X^p permutes the modes, k -> p k ------------------------------------------------------
def cycles(perm_domain, f):
    seen, out = set(), []
    for k in perm_domain:
        if k in seen:
            continue
        n, j = 0, k
        while j not in seen:
            seen.add(j); j = f(j); n += 1
        out.append(n)
    return sorted(out)


primes = primes_below(100)
cases = good = 0
for N in range(2, 31):
    for p in primes:
        if N % p == 0:
            continue
        cyc = cycles(range(N), lambda k: k * p % N)
        fac = sp.factor_list(sp.Poly(x**N - 1, x, modulus=p))[1]
        degs = sorted(f.degree() for f, e in fac for _ in range(e))
        cases += 1
        good += (cyc == degs)
R["frobenius_on_characters"] = dict(passed=good, tried=cases, rings=[2, 30], primes="below 100, not dividing N")
print("cycles of k -> pk on the modes = degrees of the factors of X^N - 1 modulo p: %d of %d (N, p)" % (good, cases))

cases = good = 0
for m in range(5, 31):                                  # the squared frequencies of the modes of order m
    ks = [k for k in range(1, m) if gcd(k, m) == 1 and 2 * k < m]
    if len(ks) < 2:
        continue
    poly = sp.Poly(sp.Integer(1), x)
    coeffs = mp.taylor(lambda z: mp.fprod(z - (2 - 2 * mp.cos(2 * mp.pi * k / m)) for k in ks), 0, len(ks))
    ints = [int(mp.nint(c)) for c in coeffs]
    assert max(abs(c - i) for c, i in zip(coeffs, ints)) < mp.mpf(10) ** -20
    poly = sp.Poly(sum(c * x**j for j, c in enumerate(ints)), x)
    for p in primes:
        if m % p == 0:
            continue
        rep = lambda k: min(k % m, (-k) % m)
        cyc = cycles(ks, lambda k: rep(k * p))
        fac = sp.factor_list(sp.Poly(poly.as_expr(), x, modulus=p))[1]
        degs = sorted(f.degree() for f, e in fac for _ in range(e))
        cases += 1
        good += (cyc == degs)
R["frobenius_on_frequencies"] = dict(passed=good, tried=cases, orders=[5, 30])
print("cycles of k -> +-pk on the squared frequencies = degrees of the factors of their equation modulo p: %d of %d (m, p)" % (good, cases))

table = {}
for N in (5, 7, 8, 12):
    rows = []
    for p in primes:
        if N % p == 0:
            rows.append(dict(p=p, cycles="not a permutation: k -> %dk merges modes" % p))
            continue
        cyc = cycles(range(1, N), lambda k: k * p % N)
        freq = cycles(sorted({min(k, N - k) for k in range(1, N)}), lambda k: min(k * p % N, (-k * p) % N))
        rows.append(dict(p=p, cycles=cyc, cycles_on_frequencies=freq))
    table[N] = rows
R["frobenius_table"] = table
print("\nFrobenius on the moving modes of the ring of 5 (cycle lengths), primes below 100:")
print("  " + "; ".join("%d: %s" % (r["p"], r["cycles"]) for r in table[5]))

# ---- 5. the L-function: the factors of Frobenius against the zeta functions of the fields Q(zeta_m) ----------
def euler_coeffs(N, B):
    """Dirichlet coefficients, at n prime to N, of the product over primes of 1 / prod over cycles (1 - p^(-len s))"""
    a = [0] * (B + 1); a[1] = 1
    for p in primes_below(B + 1):
        if N % p == 0:
            continue
        cyc = cycles(range(N), lambda k: k * p % N)
        loc = [1] + [0] * B                             # series in T = p^-s
        for c in cyc:
            new = [0] * (B + 1)
            for i in range(B + 1):
                if loc[i]:
                    for j in range(0, B + 1 - i, c):
                        new[i + j] += loc[i]
            loc = new
        pk, e, nxt = p, 1, list(a)
        b = [0] * (B + 1)
        for n in range(1, B + 1):
            if a[n]:
                pe, e = 1, 0
                while n * pe <= B:
                    b[n * pe] += a[n] * loc[e]
                    pe *= p; e += 1
        a = b
    return a


def field_coeffs(N, B):
    a = [0] * (B + 1); a[1] = 1
    for m in sp.divisors(N):
        z = [0] + [int(c) for c in pari("dirzetak(nfinit(polcyclo(%d)), %d)" % (m, B))]
        b = [0] * (B + 1)
        for i in range(1, B + 1):
            if a[i]:
                for j in range(1, B // i + 1):
                    b[i * j] += a[i] * z[j]
        a = b
    return a


B, cases, good = 400, 0, 0
for N in (5, 7, 8, 9, 12, 15, 20):
    e, f = euler_coeffs(N, B), field_coeffs(N, B)
    idx = [n for n in range(1, B + 1) if gcd(n, N) == 1]
    cases += len(idx)
    good += sum(e[n] == f[n] for n in idx)
R["l_function"] = dict(passed=good, tried=cases, rings=[5, 7, 8, 9, 12, 15, 20], terms_to=B,
                       name="product over m dividing N of the zeta function of Q(zeta_m) = product of the Dirichlet L-functions of the characters modulo m")
print("\nfactors from the cycles multiply to the zeta functions of Q(zeta_m), m | N: %d of %d terms prime to N" % (good, cases))

# ---- 6. second match: sums of the logarithms of the frequencies against characters of Frobenius ---------------
def gauss(chi, N):
    return mp.fsum(chi[a] * mp.expj(2 * mp.pi * a / N) for a in range(N))


def L1(chi, N):                                         # the series sum chi(n)/n, summed over n = a mod N by the digamma function
    return -mp.fsum(chi[a] * mp.digamma(mp.mpf(a) / N) for a in range(1, N)) / N


def log_sum(chi, N):                                    # sum over the moving modes of conj(chi)(a) log(frequency of mode a)
    return mp.fsum(mp.conj(chi[a]) * mp.log(2 * mp.sin(mp.pi * a / N)) for a in range(1, N))


chars = []
for N in [p for p in primes_below(48) if p > 3]:        # every even character of prime modulus, except the trivial one
    g = int(sp.primitive_root(N))
    for j in range(2, N - 1, 2):
        chi = [mp.mpf(0)] * N
        for a in range(N - 1):
            chi[pow(g, a, N)] = mp.expj(2 * mp.pi * j * a / (N - 1))
        chars.append((N, "order %d" % ((N - 1) // gcd(j, N - 1)), chi))
for d in (5, 8, 12, 13, 17, 21, 24, 28, 29, 33, 37, 40, 41, 44, 53, 56, 57, 60):    # the real even characters (d / .)
    chars.append((d, "real", [mp.mpf(int(sp.kronecker_symbol(d, a))) for a in range(d)]))
cases = good = 0
worst = 100
for N, kind, chi in chars:
    lhs = -gauss(chi, N) / N * log_sum(chi, N)
    rhs = L1(chi, len(chi))
    digits = -mp.log10(abs(lhs - rhs) / abs(rhs) + mp.mpf(10) ** -39)
    cases += 1
    good += digits > 30
    worst = min(worst, digits)
R["second_match"] = dict(passed=good, tried=cases, least_digits=float(worst),
                         statement="L(1, chi) = -(tau(chi)/N) sum over the moving modes a of conj(chi)(a) log(frequency of mode a)")
print("L(1, chi) = -(tau/N) sum conj(chi)(a) log(frequency_a): %d of %d even characters, at least %.0f digits" % (good, cases, worst))
named = {}
for d, unit_name in ((5, "(1 + sqrt 5)/2"), (8, "1 + sqrt 2"), (12, "2 + sqrt 3")):
    chi = [mp.mpf(int(sp.kronecker_symbol(d, a))) for a in range(d)]
    w = lambda a: 2 * mp.sin(mp.pi * a / d)
    ratio = mp.fprod(w(a) ** (-chi[a]) for a in range(1, d // 2 + 1) if chi[a] != 0)    # frequencies with chi = -1 over those with chi = +1
    named[d] = dict(ratio_of_frequencies=mp.nstr(ratio, 25), unit=unit_name,
                    L1_from_frequencies=mp.nstr(2 * mp.log(ratio) / mp.sqrt(d), 25), L1=mp.nstr(L1(chi, len(chi)), 25))
    print("N = %2d: ratio of frequencies %s = %s; 2 log(ratio)/sqrt(N) = %s; L(1, chi_%d) = %s" % (
        d, mp.nstr(ratio, 20), unit_name, mp.nstr(2 * mp.log(ratio) / mp.sqrt(d), 22), d, mp.nstr(L1(chi, len(chi)), 22)))
R["second_match"]["named"] = named
json.dump(R, open("results_row1.json", "w"), indent=1, default=str)
