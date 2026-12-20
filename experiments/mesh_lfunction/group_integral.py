"""The integral over the group for the closed surface of three faces of SU(3), at the top value.

    python3 group_integral.py            all checks (about 30 seconds)
    python3 group_integral.py derive     420 moments of the usual action and their recurrence, found again
                                         (about 3 minutes)

Where the numbers come from. The surface has three group elements U1, U2, U3 of SU(3) with product 1, and each
carries the weight of the group. With S the sum of tr U_i (tr U alone) or of tr U_i + tr U_i^-1 (the usual
action), the moments are m_n = integral of S^n. The condition "product 1" is a sum over the irreducible
representations L of dim L times the character of the product, and this gives

    m_n = sum over L of (1 / dim L) * sum over n = k1 + k2 + k3 of  n!/(k1! k2! k3!) b_L(k1) b_L(k2) b_L(k3),

where b_L(k) is the number of times L occurs in the k-th tensor power of V (or of V + V*). b_L(k) is the number
of walks of k steps from 0 to L that stay in the chamber x, y >= 0, with the weights of V (and of V*) as steps.

Checks by hand. tr U alone, n = 3: the split (1, 1, 1) gives L = V, 3!/dim V = 2, and the three splits (3, 0, 0)
give L = 1 once each, so m_3 = 5. The usual action: m_2 = 3 * 2 = 6 (one face, L = 1 twice in (V + V*)^2) and
m_3 = 4 + 6 = 10. One limit: without the factor 1/dim L and with the weights of V in place of the
representations, the same sum is the walk number c_n of the mesh.

The integral over the group at the top value is Wg = sum of m_n / top^n. The flat sum over the eigenvalues is
the return sum W = Y0 of top_value_numbers.py.
"""
import json
import os
import sys
from fractions import Fraction
from math import comb, gcd, isqrt

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = [(1, 0), (-1, 1), (0, -1)]                                   # the weights of V
# the recurrence of the group moments of the usual action: sum_k Pg_k(n) m_(n-k) = 0 for n >= 12,
# rows k = 0..12, coefficients of n^6 down to the constant
GROUP_RECURRENCE = [
    [-23, -667, -7981, -50393, -176916, -327060, -248400],
    [438, 8992, 75154, 329448, 813488, 1114400, 700800],
    [44144, 667478, 3919124, 11163842, 15642212, 9498080, 1590720],
    [-28845, 1010427, 5619669, 1378161, -28239456, -39782676, -14216400],
    [-10756512, 1666008, 89809488, 8352720, -167823288, -29436048, 45099072],
    [-73706436, 382051188, 150183720, -2259360972, 632977308, 2175997176, 375602400],
    [162983664, -2737288728, 18453956544, -60819529752, 92316480192, -42539489280, -10326657600],
    [2554296444, -49067523252, 368150401404, -1370113712748, 2638005556392, -2417259412800, 711137050560],
    [1110296160, -14857218288, -25229336976, 1311409285776, -7811662473936, 18179719955424, -14644290568320],
    [-40891511232, 1352019286368, -18272208850272, 128999827933920, -500692849145568, 1009854903310272,
     -822944987923968],
    [-78012704448, 3039842520000, -48680766543744, 409902364990656, -1913078273374656, 4690092976338816,
     -4716322727316480],
    [132953783616, -6013531264320, 112194932880960, -1104774005995200, 6052899257184384, -17486277531586560,
     20796869599027200],
    [275499014400, -14325948748800, 308558896128000, -3523632394176000, 22502483997177600, -76202476385011200,
     106915657508352000],
]


def slow_moments(N, two):
    """the moments by the formula of the docstring, in exact fractions"""
    steps = STEPS + [(-a, -b) for a, b in STEPS] if two else STEPS
    a = [{(0, 0): 1}]
    for _ in range(N):
        new = {}
        for (x, y), v in a[-1].items():
            for sx, sy in steps:
                if x + sx >= 0 and y + sy >= 0:
                    new[(x + sx, y + sy)] = new.get((x + sx, y + sy), 0) + v
        a.append(new)
    m = [Fraction(0)] * (N + 1)
    for lam in set().union(*a[:N // 3 + 1]):
        b = [a[k].get(lam, 0) for k in range(N + 1)]
        c2 = [sum(comb(n, j) * b[j] * b[n - j] for j in range(n + 1)) for n in range(N + 1)]
        d = (lam[0] + 1) * (lam[1] + 1) * (lam[0] + lam[1] + 2) // 2
        for n in range(N + 1):
            m[n] += Fraction(sum(comb(n, j) * c2[j] * b[n - j] for j in range(n + 1)), d)
    return m


def kernels():
    import numpy as np
    from numba import njit

    @njit(cache=True)
    def power(a, e, p):
        out = 1
        while e:
            if e & 1:
                out = out * a % p
            a = a * a % p
            e >>= 1
        return out

    @njit(cache=True)
    def moments_mod(N, p, two, inv, fact):
        """the same sum modulo a prime p below 2^31, with b_L(k) / k! in place of b_L(k)"""
        L = (2 * N) // 3 + 3
        T = N // 3 + 1
        cur = np.zeros((L + 2, L + 2), dtype=np.int64)
        cur[1, 1] = 1
        b = np.zeros((T, T, N + 1), dtype=np.int64)
        for k in range(N + 1):
            for x in range(T):
                for y in range(T - x):
                    b[x, y, k] = cur[x + 1, y + 1] * inv[k] % p
            if k == N:
                break
            new = np.zeros((L + 2, L + 2), dtype=np.int64)
            for x in range(1, L + 1):
                for y in range(1, L + 1):
                    s = cur[x - 1, y] + cur[x + 1, y - 1] + cur[x, y + 1]
                    if two:
                        s += cur[x + 1, y] + cur[x - 1, y + 1] + cur[x, y - 1]
                    new[x, y] = s % p
            cur = new
        m = np.zeros(N + 1, dtype=np.int64)
        c2 = np.zeros(N + 1, dtype=np.int64)
        for x in range(T):
            for y in range(T - x):
                lo = x + y
                dinv = power(((x + 1) * (y + 1) * (x + y + 2) // 2) % p, p - 2, p)
                bb = b[x, y]
                for n in range(2 * lo, N + 1):
                    s = 0
                    for j in range(lo, n - lo + 1):
                        s = (s + bb[j] * bb[n - j]) % p
                    c2[n] = s
                for n in range(3 * lo, N + 1):
                    s = 0
                    for j in range(lo, n - 2 * lo + 1):
                        s = (s + bb[j] * c2[n - j]) % p
                    m[n] = (m[n] + s * dinv % p * fact[n]) % p
        return m

    @njit(cache=True)
    def kernel_mod(A, p):
        """the kernel of A modulo p when it has dimension one, with its last free entry equal to 1"""
        A = A.copy()
        rows, cols = A.shape
        piv = np.full(cols, -1, dtype=np.int64)
        r = 0
        for c in range(cols):
            pr = -1
            for i in range(r, rows):
                if A[i, c] != 0:
                    pr = i
                    break
            if pr < 0:
                continue
            for j in range(cols):
                t = A[r, j]
                A[r, j] = A[pr, j]
                A[pr, j] = t
            inv = power(A[r, c], p - 2, p)
            for j in range(cols):
                A[r, j] = A[r, j] * inv % p
            for i in range(rows):
                if i != r and A[i, c] != 0:
                    f = A[i, c]
                    for j in range(cols):
                        A[i, j] = (A[i, j] - f * A[r, j]) % p
            piv[c] = r
            r += 1
            if r == rows:
                break
        v = np.zeros(cols, dtype=np.int64)
        free, nfree = -1, 0
        for c in range(cols):
            if piv[c] < 0:
                free = c
                nfree += 1
        if nfree == 1:
            v[free] = 1
            for c in range(cols):
                if piv[c] >= 0:
                    v[c] = (p - A[piv[c], free]) % p
        return v, nfree

    return moments_mod, kernel_mod


def primes_below(start):
    q = start
    while True:
        q -= 2
        if all(q % i for i in range(3, isqrt(q) + 1, 2)):
            yield q


def moments(N, two):
    """the moments as whole numbers, from their residues modulo primes below 2^31"""
    import numpy as np
    moments_mod, _ = kernels()
    bits = int(N * mp.log(18 if two else 9, 2)) + 40
    mod, vals = 1, [0] * (N + 1)
    gen = primes_below(2 ** 31 + 1)
    while mod.bit_length() < bits:
        p = next(gen)
        fact = [1]
        for k in range(1, N + 1):
            fact.append(fact[-1] * k % p)
        inv = [pow(f, p - 2, p) for f in fact]
        res = moments_mod(N, p, two, np.array(inv, dtype=np.int64), np.array(fact, dtype=np.int64))
        step = pow(mod % p, p - 2, p)
        vals = [v + mod * ((int(x) - v) * step % p) for v, x in zip(vals, res)]
        mod *= p
    return vals


def Pg(k, n):
    v = 0
    for a in GROUP_RECURRENCE[k]:
        v = v * n + a
    return v


def limit(rows, first=1):
    """the limit of partial sums S_N = S - sum_j b_j / N^j, j from `first` on"""
    size = len(rows)
    A, rhs = mp.matrix(size, size), mp.matrix(size, 1)
    for i, (n, s) in enumerate(rows):
        rhs[i], A[i, 0] = s, 1
        for j in range(1, size):
            A[i, j] = mp.mpf(n) ** -(first + j - 1)
    return mp.lu_solve(A, rhs)[0]


def digits(a, b):
    return int(-mp.log10(abs(a - b) / abs(a)))


def relation(names, vec, maxcoeff):
    r = mp.pslq(vec, maxcoeff=maxcoeff, maxsteps=10 ** 6)
    if not r:
        return "none found"
    return " + ".join(f"({c}) {n}" for c, n in zip(r, names) if c) + " = 0"


def part1():
    from top_value_numbers import ONE_SIDED, four_numbers
    print("1. tr U alone, top value M = 9")
    slow, fast = slow_moments(30, False), moments(90, False)
    print(f"   two computations of the moments agree: {sum(a == b for a, b in zip(slow, fast))} of {len(slow)};"
          f" m_0, m_3, m_6, m_9 = {fast[0]}, {fast[3]}, {fast[6]}, {fast[9]}")
    m = fast[::3]
    assert not any(x for i, x in enumerate(fast) if i % 3)
    ok = sum((k + 1) * (k + 2) ** 2 * (k + 3) * m[k] == 9 * (3 * k - 2) * (3 * k - 1) * (3 * k + 1) * (3 * k + 2) * m[k - 1]
             for k in range(1, len(m)))
    print(f"   (k+1)(k+2)^2(k+3) m_3k = 9 (3k-2)(3k-1)(3k+1)(3k+2) m_3(k-1): {ok} of {len(m) - 1}")
    walk = [1]
    for k in range(1, len(m)):
        walk.append(walk[-1] * 9 * (3 * k - 1) ** 2 * (3 * k - 2) ** 2 // k ** 4)
    ok = sum(m[k] * (k + 1) ** 4 * (k + 2) ** 3 * (k + 3) == walk[k] * 12 * (3 * k + 1) * (3 * k + 2) for k in range(len(m)))
    print(f"   m_3k = c_3k * 12 (3k+1)(3k+2) / ((k+1)^4 (k+2)^3 (k+3)), c_3k the walk numbers: {ok} of {len(m)}")
    mp.mp.dps = 330
    K, step = 46, 400
    a, sums, part = mp.mpf(1), [mp.mpf(0)] * 4, []
    for k in range(K * step + 1):
        if k:
            a *= mp.mpf((3 * k - 1) ** 2 * (3 * k - 2) ** 2) / (81 * mp.mpf(k) ** 4)
        x = mp.mpf(k)
        w = [12 * (3 * x + 1) * (3 * x + 2) / ((x + 1) ** 4 * (x + 2) ** 3 * (x + 3)), 1, 1 / (x + 1), 1 / (x + 2) ** 3]
        sums = [s + a * y for s, y in zip(sums, w)]
        if k and k % step == 0:
            part.append((k, list(sums)))
    vals = [limit([(n, s[i]) for n, s in part]) for i in range(4)]
    agree = min(digits(v, limit([(n, s[i]) for n, s in part[6:]])) for i, v in enumerate(vals))
    Wg, W, S1, S2 = vals
    print(f"   Wg  = sum of m_3k / 729^k         = {mp.nstr(Wg, 40)}")
    print(f"   W   = sum of a_k, a_k = c_3k/729^k = {mp.nstr(W, 40)}")
    print(f"   S1  = sum of a_k / (k+1)          = {mp.nstr(S1, 40)}")
    print(f"   S2  = sum of a_k / (k+2)^3        = {mp.nstr(S2, 40)}     (two extrapolations agree to {agree} digits)")
    mp.mp.dps = 60
    H = mp.hyper([mp.mpf(-2) / 3, mp.mpf(-1) / 3, mp.mpf(1) / 3, mp.mpf(2) / 3], [2, 2, 3], 1)
    print(f"   Wg - (243 F - 243), F the hypergeometric sum with -2/3, -1/3, 1/3, 2/3 above and 2, 2, 3 below, at 1:"
          f" {mp.nstr(Wg - 243 * H + 243, 3)}")
    mp.mp.dps = 110
    pi2 = mp.pi ** 2
    print("   Wg in the sums of the walk series:", relation(["Wg", "1", "W", "1/pi^2", "S1", "S2"], [Wg, 1, W, 1 / pi2, S1, S2], 10 ** 10))
    print("   Wg without S2:", relation(["Wg", "1", "W", "1/pi^2", "S1"], [Wg, 1, W, 1 / pi2, S1], 10 ** 8))
    Y, _ = four_numbers(ONE_SIDED, 729)
    mp.mp.dps = 110
    names = ["1", "Y0", "Y1", "Y2", "Y3", "pi^2 Y0", "pi^2 Y1", "1/pi^2", "pi^2"]
    vec = [1, Y[0], Y[1], Y[2], Y[3], pi2 * Y[0], pi2 * Y[1], 1 / pi2, pi2]
    print("   Wg against the four numbers:", relation(["Wg"] + names, [Wg] + vec, 10 ** 4))
    print("   S1 against the four numbers:", relation(["S1"] + names, [S1] + vec, 10 ** 4))


def part2():
    import sympy as sp
    from su3_three_faces_action import RECURRENCE
    from top_value_numbers import four_numbers
    print("2. the usual action, top value M = 18")
    slow, m = slow_moments(24, True), moments(150, True)
    print(f"   two computations of the moments agree: {sum(a == b for a, b in zip(slow, m))} of {len(slow)};"
          f" m_0 .. m_6 = {m[:7]}")
    ok = sum(sum(Pg(k, n) * m[n - k] for k in range(13)) == 0 for n in range(12, len(m)))
    print(f"   the recurrence of 12 shifts and degree 6 holds on {ok} of {len(m) - 12} terms (409 of 409 with `derive`)")
    M, n = sp.symbols("M n")
    lead_g = sp.factor_list(sum(GROUP_RECURRENCE[k][0] * M ** (12 - k) for k in range(13)))
    lead_w = sp.factor_list(sum(RECURRENCE[k][0] * M ** (10 - k) for k in range(11)))
    fg = {sp.expand(f) for f, _ in lead_g[1]}
    fw = {sp.expand(f) for f, e in lead_w[1] if e == 1}
    print(f"   special values of the walks that are special values of the group integral: {len(fw & fg)} of {len(fw)}"
          f"  ({', '.join(str(f) for f in sorted(fw, key=str))})")
    print("   the remaining factor of the group integral:", [str(f) for f in fg - fw][0])
    print("   the first coefficient P_0(n):", sp.factor(sum(a * n ** (6 - i) for i, a in enumerate(GROUP_RECURRENCE[0]))))
    mp.mp.dps = 330
    K, step = 40, 300
    win, num, part = m[:12], 0, []
    for q in m[:12]:
        num = num * 18 + q
    for q in range(12, K * step + 1):
        new, rem = divmod(-sum(Pg(k, q) * win[-k] for k in range(1, 13)), Pg(0, q))
        assert rem == 0 and (q >= len(m) or new == m[q])
        win = win[1:] + [new]
        num = num * 18 + new
        if q % step == 0:
            part.append((q, mp.mpf(num) / mp.mpf(18) ** q))
    Wg = limit(part, 7)
    print(f"   Wg  = sum of m_n / 18^n = {mp.nstr(Wg, 40)}"
          f"     (two extrapolations agree to {digits(Wg, limit(part[6:], 7))} digits)")
    Y, _ = four_numbers(RECURRENCE, 18)
    mp.mp.dps = 110
    pi2 = mp.pi ** 2
    print("   W = Y0 =", mp.nstr(Y[0], 40))
    print("   Wg against the four numbers:", relation(
        ["Wg", "1", "Y0", "Y1", "Y2", "Y3", "pi^2 Y0", "pi^2 Y1", "1/pi^2", "pi^2"],
        [Wg, 1, Y[0], Y[1], Y[2], Y[3], pi2 * Y[0], pi2 * Y[1], 1 / pi2, pi2], 10 ** 4))


def part3():
    import cypari
    from su3_three_faces import pieces
    pari = cypari.pari
    print("3. the second piece t2 of the count over the finite group, the usual action, at M = -6")
    store = json.load(open(os.path.join(HERE, "su3_three_faces_action.json")))
    pari("B = mfeigenbasis(mfinit([54, 2], 0))")
    assert int(pari("#B")) == 2
    a = [[int(x) for x in pari(f"mfcoefs(B[{i}], 200)")] for i in (1, 2)]
    ok = tried = 0
    for p in sorted(int(q) for q in store):
        if p < 7:
            continue
        _, _, t2 = pieces(store[str(p)], -6 % p, p)
        chi = 1 if p % 3 == 1 else -1
        tried += 1
        ok += t2 == -2 * p * p - (2 + 6 * chi) * p - 6 - p * (a[0][p] + a[1][p])
    print(f"   t2 = -2p^2 - (2 + 6 chi) p - 6 - p (a_p(54.2.a.a) + a_p(54.2.a.b)), chi = +1, -1 as p = 1, 2 mod 3:"
          f" {ok} of {tried} primes from 7 to 199")


def derive():
    """420 moments of the usual action, and the recurrence of 12 shifts and degree 6 found again from them"""
    import numpy as np
    _, kernel_mod = kernels()
    m = moments(420, True)
    r, d = 12, 6
    nun = (r + 1) * (d + 1)
    rows = range(r, r + nun + 60)
    mod, res, used, prev = 1, None, 0, None
    for p in primes_below(2 ** 31 + 1):
        A = np.zeros((len(rows), nun), dtype=np.int64)
        for i, n in enumerate(rows):
            for k in range(r + 1):
                for e in range(d + 1):
                    A[i, k * (d + 1) + e] = pow(n, e, p) * (m[n - k] % p) % p
        v, nfree = kernel_mod(A, p)
        assert nfree == 1
        v = [int(x) for x in v]
        if res is None:
            res, mod = v, p
        else:
            step = pow(mod % p, p - 2, p)
            res = [x + mod * ((y - x) * step % p) for x, y in zip(res, v)]
            mod *= p
        used += 1
        fr = []
        for x in res:                                    # a fraction from its residue
            r0, r1, s0, s1 = mod, x, 0, 1
            while r1 > isqrt(mod // 2):
                q = r0 // r1
                r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
            fr.append(Fraction(r1, s1) if s1 and abs(s1) <= isqrt(mod // 2) else None)
        if None not in fr and fr == prev:
            break
        prev = fr
    den = 1
    for f in fr:
        den = den * f.denominator // gcd(den, f.denominator)
    vec = [int(f * den) for f in fr]
    g = 0
    for x in vec:
        g = gcd(g, x)
    found = [[vec[k * (d + 1) + e] // g for e in range(d, -1, -1)] for k in range(r + 1)]
    sign = 1 if found[0][0] * GROUP_RECURRENCE[0][0] > 0 else -1
    print("primes used:", used, " the recurrence found is the one stored:", [[sign * x for x in row] for row in found] == GROUP_RECURRENCE)
    ok = sum(sum(Pg(k, n) * m[n - k] for k in range(13)) == 0 for n in range(12, len(m)))
    print(f"the stored recurrence holds on {ok} of {len(m) - 12} terms")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "derive":
        derive()
        sys.exit()
    part1()
    part2()
    part3()
