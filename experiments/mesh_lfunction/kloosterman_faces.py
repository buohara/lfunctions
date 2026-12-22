"""The SU(2) gauge field on a surface of n faces, summed modulo p with Kloosterman weights, and the nets inside the sum.

The system. A torus cut into n faces: the plane mesh of n sites in a row, closed in both directions, with a rotor of
SU(2) modulo p on each of its 2n edges (group_mod_p.py: a^2 + b^2 + c^2 + d^2 = 1 modulo p). The weight of a face with
flux F is e(beta * 2<F> / p), with 2<F> twice the scalar part. This is the photon's weight chi(x (g + 1/g)) of
tooth_count.py with the group element in the place of the turn: 2<F> is the sum of the two turns of F. n = 2 is the
two-site cell on one plane.

    Z_n(beta) = sum over all fields of the product of the n face weights  =  sum over s of fields_n(s) e(beta s / p),

with fields_n(s) the number of fields whose faces have total 2<F> equal to s.

The characters. The face weight is a sum over the characters of the group, w = sum of c_chi chi, and on a torus of n
faces Z_n = |G|^(2n) sum over chi of (c_chi / chi(1))^n (the form of Migdal's sum; derived here from the two rules
sum over A, B of chi(A B A^-1 B^-1) = |G|^2 / chi(1) and sum over C of chi(X C) chi'(C^-1 Y) = [chi = chi'] |G| chi(X Y) / chi(1)).
Limit: at beta = 0 only the trivial character is left and Z_n = |G|^(2n).

What is measured.
 1. The coefficients are the photon's sums in tooth numbers, on two gears: (p^2 - 1) c_chi / chi(1) is K_k(beta), the
    sum over the gear of p - 1 teeth (the units modulo p) of w^k e(beta (x + 1/x) / p), or minus the same sum over the
    gear of p + 1 teeth (the elements of unit norm in the field of p^2 elements).
 2. Z_n from the characters against the direct sum over all fields (no characters).
 3. The count by action: fields_n(s) is made of the free mesh of n directions at energy s, the net with n step
    factors of product 1 at energy s on both gears, and signed counts.
 4. The curves: the square net at energy s for 2 faces and the triangular net at energy s for 3 faces, with their
    labels in the LMFDB.
 5. SU(3): the face weight summed over SL(3, F_p) is the triangular net's sum on the three gears.

Run:  python3 kloosterman_faces.py        (about 15 seconds; needs the LMFDB mirror for the labels)
"""
import itertools
import json
import os

import numba as nb
import numpy as np

import gear_extensions as ge
import group_mod_p as gm

HERE = os.path.dirname(os.path.abspath(__file__))
pari = ge.pari


def e(v, p):
    return np.exp(2j * np.pi * (np.asarray(v) % p) / p)


def primitive_root(p):
    fac = [q for q in range(2, p) if (p - 1) % q == 0 and all(q % d for d in range(2, q))]
    return next(g for g in range(2, p + 1) if all(pow(g, (p - 1) // q, p) != 1 for q in fac)) if p > 2 else 1


def gears(p):
    """the traces x + 1/x along the gear of p - 1 teeth (x = r^l) and along the gear of p + 1 teeth (y = u^m, unit norm)"""
    r = primitive_root(p)
    split = np.array([(pow(r, l, p) + pow(r, -l, p)) % p for l in range(p - 1)])
    nu = next(v for v in range(2, p) if gm.legendre(v, p) == -1)             # the field of p^2 elements: t^2 = nu
    mul = lambda a, b: ((a[0] * b[0] + nu * a[1] * b[1]) % p, (a[0] * b[1] + a[1] * b[0]) % p)
    units = [(a, b) for a in range(p) for b in range(p) if (a * a - nu * b * b) % p == 1]
    assert len(units) == p + 1
    for u in units:                                                          # a generator of the p + 1 elements
        y, k = u, 1
        while y != (1, 0):
            y, k = mul(y, u), k + 1
        if k == p + 1:
            break
    non, y = [], (1, 0)
    for m in range(p + 1):
        non.append(2 * y[0] % p)
        y = mul(y, u)
    return split, np.array(non)


# ------------------------------------------------------------------------------------- part 1: the characters

def character_table(p, split, non):
    """SU(2) modulo p, p odd: the classes (size, twice the scalar part) and the p + 4 characters"""
    q, eps = p, (-1) ** ((p - 1) // 2)
    sq = np.sqrt(complex(eps * q))
    L, M = (q - 3) // 2, (q - 1) // 2
    size = np.array([1, 1] + [(q * q - 1) // 2] * 4 + [q * (q + 1)] * L + [q * (q - 1)] * M)
    trace = np.array([2, -2, 2, 2, -2, -2] + [split[l] for l in range(1, L + 1)] + [non[m] for m in range(1, M + 1)]) % p
    l, m = np.arange(1, L + 1), np.arange(1, M + 1)
    rho, sig = np.exp(2j * np.pi / (q - 1)), np.exp(2j * np.pi / (q + 1))
    rows, names = [], []
    rows.append(np.ones(6 + L + M, dtype=complex)); names.append(("trivial", 0))
    rows.append(np.array([q, q, 0, 0, 0, 0] + [1] * L + [-1] * M, dtype=complex)); names.append(("size p", 0))
    for i in range(1, L + 1):
        s = (-1) ** i
        rows.append(np.concatenate([[q + 1, s * (q + 1), 1, 1, s, s], rho ** (i * l) + rho ** (-i * l), np.zeros(M)])); names.append(("gear p - 1", i))
    for j in range(1, M + 1):
        s = (-1) ** j
        rows.append(np.concatenate([[q - 1, s * (q - 1), -1, -1, -s, -s], np.zeros(L), -(sig ** (j * m) + sig ** (-j * m))])); names.append(("gear p + 1", j))
    for sg in (1, -1):
        a, b = (1 + sg * sq) / 2, (1 - sg * sq) / 2
        rows.append(np.concatenate([[(q + 1) / 2, eps * (q + 1) / 2, a, b, eps * a, eps * b], (-1.0) ** l, np.zeros(M)])); names.append(("half, gear p - 1", (q - 1) // 2))
    for sg in (1, -1):
        a, b = (-1 + sg * sq) / 2, (-1 - sg * sq) / 2
        rows.append(np.concatenate([[(q - 1) / 2, -eps * (q - 1) / 2, a, b, -eps * a, -eps * b], np.zeros(L), (-1.0) ** (m + 1)])); names.append(("half, gear p + 1", (q + 1) // 2))
    X = np.array(rows)
    order = q * (q * q - 1)
    gram = (X * size) @ X.conj().T
    return size, trace, X, names, float(np.abs(gram - order * np.eye(len(X))).max())


def tooth_sums(p, split, non):
    """K[k, beta] on the gear of p - 1 teeth and on the gear of p + 1 teeth"""
    beta = np.arange(p)
    Ks = np.array([[np.sum(np.exp(2j * np.pi * k * np.arange(p - 1) / (p - 1)) * e(b * split, p)) for b in beta] for k in range(p - 1)])
    Kn = np.array([[np.sum(np.exp(2j * np.pi * k * np.arange(p + 1) / (p + 1)) * e(b * non, p)) for b in beta] for k in range(p + 1)])
    return Ks, Kn


def coefficients(p):
    split, non = gears(p)
    size, trace, X, names, orth = character_table(p, split, non)
    order = p * (p * p - 1)
    beta = np.arange(p)
    w = e(np.outer(beta, trace), p)                                           # w[beta, class]
    c = (w * size) @ X.conj().T / order                                       # c[beta, chi]
    lam = (p * p - 1) * c / X[:, 0].real                                      # (p^2 - 1) c_chi / chi(1)
    Ks, Kn = tooth_sums(p, split, non)
    ok = tot = 0
    for j, (kind, k) in enumerate(names):
        want = Ks[k] if "p - 1" in kind or kind in ("trivial", "size p") else -Kn[k]
        for b in range(1, p):
            tot += 1
            ok += abs(lam[b, j] - want[b]) < 1e-8 * p
    twin = float(np.abs(Kn[0, 1:] + Ks[0, 1:]).max())
    return dict(split=split, non=non, X=X, c=c, lam=lam, Ks=Ks, Kn=Kn, orth=orth, passed=(int(ok), tot), twin=twin, order=order)


def Z_characters(co, n):
    """Z_n(beta) for beta = 0 .. p - 1"""
    d = co["X"][:, 0].real
    return float(co["order"]) ** (2 * n) * ((co["c"] / d) ** n).sum(axis=1)


# ------------------------------------------------------------------------------------- part 2: the direct sum

@nb.njit(parallel=True, cache=True)
def last_face(mul, inv, tr, p):
    """Q[V, W, t]: the number of H with 2<H V H^-1 W> = t"""
    n = len(inv)
    Q = np.zeros((n, n, p), dtype=np.int32)
    for v in nb.prange(n):
        for h in range(n):
            c = mul[mul[h, v], inv[h]]
            for w in range(n):
                Q[v, w, tr[mul[c, w]]] += 1
    return Q


def Z_direct(p, nmax):
    """the sum over all fields, with n - 1 of the 2n edges set to 1 by a change of frame: the faces are
    V_2 V_1^-1, .., V_n V_(n-1)^-1 and H V_1 H^-1 V_n^-1"""
    G = gm.rotors(p)
    N = len(G)
    code = lambda g: g[..., 0] + p * (g[..., 1] + p * (g[..., 2] + p * g[..., 3]))
    index = np.full(p ** 4, -1, dtype=np.int32)
    index[code(G)] = np.arange(N)
    mul = index[code(gm.qmul(G[:, None, :], G[None, :, :], p))]
    inv = index[code(gm.rev(G, p))]
    tr = ((2 * G[:, 0]) % p).astype(np.int64)
    Q = last_face(mul, inv, tr, p)
    out = np.zeros((nmax + 1, p), dtype=complex)
    for b in range(p):
        ph = e(b * np.arange(p), p)
        Wb = ph[tr[mul[:, inv]]].T                                            # Wb[V, V'] = e(beta 2<V' V^-1> / p)
        Qb = Q @ ph                                                           # Qb[V_1, W]
        Qb = Qb[:, inv]                                                       # Qb[V_1, V_n] with W = V_n^-1
        chain = np.eye(N, dtype=complex)
        for n in range(1, nmax + 1):
            out[n, b] = float(N) ** (n - 1) * np.sum(chain * Qb)
            chain = chain @ Wb
    return out


# ------------------------------------------------------------------------------------- part 3: the nets inside

def net_counts(p, traces, n, signed=False):
    """the number of (x_1, .., x_n) on a gear with product 1 and sum of (x + 1/x) equal to s; with signed, each x
    carries the sign (-1)^(its tooth), and the product is left free"""
    T = len(traces)
    if signed:
        v = np.zeros(p, dtype=object)
        for t, a in enumerate(traces):
            v[a] += (-1) ** t
        out = np.zeros(p, dtype=object)
        out[0] = 1
        for _ in range(n):
            out = np.array([sum(out[(s - a) % p] * v[a] for a in range(p)) for s in range(p)], dtype=object)
        return out
    cnt = np.zeros((T, p), dtype=object)
    cnt[0, 0] = 1
    for _ in range(n):
        new = np.zeros((T, p), dtype=object)
        for t, a in enumerate(traces):
            new += np.roll(np.roll(cnt, t, axis=0), a, axis=1)
        cnt = new
    return cnt[0]


def free_mesh(p, traces, n):
    """the number of (x_1, .., x_n) on the gear with sum of (x + 1/x) equal to s, the product free"""
    v = np.bincount(traces, minlength=p).astype(object)
    out = np.zeros(p, dtype=object)
    out[0] = 1
    for _ in range(n):
        out = np.array([sum(out[(s - a) % p] * v[a] for a in range(p)) for s in range(p)], dtype=object)
    return out


def fields_by_action(co, p, n):
    Z = Z_characters(co, n)
    f = np.array([np.sum(Z * e(-s * np.arange(p), p)) / p for s in range(p)])
    return f


def reduction(co, p, n):
    """2 fields_n(s) (p^2 - 1)^n / |G|^(2n) against the nets: the largest spread over s of the difference"""
    split, non = co["split"], co["non"]
    f = fields_by_action(co, p, n)
    scale = (p * p - 1) ** n / float(co["order"]) ** (2 * n)
    lhs = 2 * f.real * scale
    M = free_mesh(p, split, n)
    N1, N2 = net_counts(p, split, n), net_counts(p, non, n)
    t1, t2 = net_counts(p, split, n, signed=True), net_counts(p, non, n, signed=True)
    rhs = np.array([(p - 1) * N1[s] + (-1) ** n * (p + 1) * N2[s] + 2 * M[s] + 3 * (t1[s] + (-1) ** n * t2[s]) for s in range(p)], dtype=float)
    d = lhs - rhs
    return float(np.abs(d - d.mean()).max()), float(np.abs(f.imag).max() / max(1.0, np.abs(f.real).max())), M, N1, N2


# ------------------------------------------------------------------------------------- part 4: the curves

def curve(eqn):
    pari(f"Ec = ellminimalmodel(ellinit(ellfromeqn({eqn})));")
    return int(pari("ellglobalred(Ec)[1]")), [int(pari(f"Ec[{i}]")) for i in range(1, 6)]


def curves(primes, cos, lookup):
    out = []
    for name, n, eqn in (("square net", 2, "x^2*y + y + x*y^2 + x - ({s})*x*y"), ("triangular net", 3, "x^2*y + y + x*y^2 + x + x^2*y^2 + 1 - ({s})*x*y")):
        for s in range(-6, 8):
            try:
                cond, ainv = curve(eqn.format(s=s))
            except Exception:
                out.append(dict(net=name, s=s, curve="no curve"))
                continue
            lab = lookup("Q", cond, ainv)
            good = [p for p in primes if cond % p and p > 3]
            ok1 = ok2 = 0
            for p in good:
                split, non = cos[p]["split"], cos[p]["non"]
                ap = int(pari(f"ellap(Ec, {p})"))
                if n == 2:
                    N1, N2 = free_mesh(p, split, 2)[s % p], free_mesh(p, non, 2)[s % p]
                    ok1 += N1 == p - 3 - ap
                    ok2 += N2 == p + 1 - ap
                else:
                    N1, N2 = net_counts(p, split, 3)[s % p], net_counts(p, non, 3)[s % p]
                    ok1 += N1 == p - 5 - ap
                    ok2 += N2 == p + 1 - ap
            out.append(dict(net=name, s=s, curve=lab, conductor=cond, gear_p_minus_1=[int(ok1), len(good)], gear_p_plus_1=[int(ok2), len(good)]))
    return out


# ------------------------------------------------------------------------------------- part 5: SU(3)

def sl3_face_sum(p):
    """the sum over SL(3, F_p) of e(beta (tr g + tr g^-1) / p), beta = 0 .. p - 1"""
    rows = np.array(list(itertools.product(range(p), repeat=3)), dtype=np.int64)
    R1, R2 = rows[:, None, :], rows[None, :, :]
    cr = np.stack([R1[..., 1] * R2[..., 2] - R1[..., 2] * R2[..., 1], R1[..., 2] * R2[..., 0] - R1[..., 0] * R2[..., 2], R1[..., 0] * R2[..., 1] - R1[..., 1] * R2[..., 0]], axis=-1)
    hist = np.zeros(p)
    for r0 in rows[1:]:
        det = (cr @ r0) % p
        tr = r0[0] + R1[..., 1] + R2[..., 2]
        e2 = r0[0] * R1[..., 1] - r0[1] * R1[..., 0] + r0[0] * R2[..., 2] - r0[2] * R2[..., 0] + R1[..., 1] * R2[..., 2] - R1[..., 2] * R2[..., 1]
        hist += np.bincount(((tr + e2) % p)[det == 1], minlength=p)           # tr g^-1 is the second coefficient when det g = 1
    return np.array([np.sum(hist * e(b * np.arange(p), p)) for b in range(p)])


def companion(p, k):
    """the companion array of a polynomial of degree k with no root-free factor of lower degree: its powers and sums
    a + b C (+ c C^2) are the field of p^k elements"""
    for coef in itertools.product(range(p), repeat=k):
        if coef[0] == 0:
            continue
        C = np.zeros((k, k), dtype=np.int64)
        C[1:, :-1] = np.eye(k - 1, dtype=np.int64)
        C[:, -1] = [(-c) % p for c in coef]
        # irreducible of degree 2 or 3: no root modulo p
        if all((pow(x, k, p) + sum(coef[i] * pow(x, i, p) for i in range(k))) % p for x in range(p)):
            return C
    raise ValueError


def su3_gears(p):
    """the triangular net's sum, e(beta (tr t + tr t^-1) / p) summed over each of the three gears of SL(3, F_p)"""
    beta = np.arange(p)
    inv = np.array([0] + [pow(v, p - 2, p) for v in range(1, p)])
    x, y = np.meshgrid(np.arange(1, p), np.arange(1, p), indexing="ij")
    z = inv[(x * y) % p]
    t1 = (x + y + z + inv[x] + inv[y] + inv[z]) % p
    g1 = np.array([e(b * t1, p).sum() for b in beta])
    # the gear of p^2 - 1 teeth: u in the field of p^2 elements, the element (u, u^p, 1 / norm u)
    C = companion(p, 2)
    a, b_ = np.meshgrid(np.arange(p), np.arange(p), indexing="ij")
    U = (a[..., None, None] * np.eye(2, dtype=np.int64) + b_[..., None, None] * C) % p
    U = U.reshape(-1, 2, 2)[1:]
    tr = (U[:, 0, 0] + U[:, 1, 1]) % p
    nm = (U[:, 0, 0] * U[:, 1, 1] - U[:, 0, 1] * U[:, 1, 0]) % p
    t2 = (tr + inv[nm] + tr * inv[nm] + nm) % p
    g2 = np.array([e(b * t2, p).sum() for b in beta])
    # the gear of p^2 + p + 1 teeth: v in the field of p^3 elements with norm 1
    C = companion(p, 3)
    C2 = (C @ C) % p
    a, b_, c = np.meshgrid(np.arange(p), np.arange(p), np.arange(p), indexing="ij")
    V = (a[..., None, None] * np.eye(3, dtype=np.int64) + b_[..., None, None] * C + c[..., None, None] * C2) % p
    V = V.reshape(-1, 9)
    Vi = gm.inverses(np.ascontiguousarray(V), p)                              # the adjugate: the inverse where the norm is 1
    det = (V[:, 0] * Vi[:, 0] + V[:, 1] * Vi[:, 3] + V[:, 2] * Vi[:, 6]) % p
    keep = det == 1
    t3 = (V[keep, 0] + V[keep, 4] + V[keep, 8] + Vi[keep, 0] + Vi[keep, 4] + Vi[keep, 8]) % p
    g3 = np.array([e(b * t3, p).sum() for b in beta])
    return g1, g2, g3, int(keep.sum())


def su3_part(p):
    direct = sl3_face_sum(p)
    g1, g2, g3, n3 = su3_gears(p)
    order = p ** 3 * (p * p - 1) * (p ** 3 - 1)
    pred = order * (g1 / (6 * (p - 1) ** 2) + g2 / (2 * (p * p - 1)) + g3 / (3 * (p * p + p + 1)))
    ok = int(sum(abs(direct[b] - pred[b]) < 1e-6 * order for b in range(1, p)))
    return dict(p=p, third_gear=n3, passed=[ok, p - 1], direct=[float(direct[1].real), float(direct[1].imag)], predicted=[float(pred[1].real), float(pred[1].imag)])


def main():
    out = {}
    primes = gm.primes(3, 32)
    cos = {p: coefficients(p) for p in primes}
    ok = sum(cos[p]["passed"][0] for p in primes)
    tot = sum(cos[p]["passed"][1] for p in primes)
    out["characters"] = dict(primes=primes, orthogonality=max(cos[p]["orth"] for p in primes), coefficients=[ok, tot], twin=max(cos[p]["twin"] for p in primes))
    print(f"Part 1. The characters of SU(2) modulo p, p = 3 to 31: the table is orthogonal to {out['characters']['orthogonality']:.1e};")
    print(f"   (p^2 - 1) c / chi(1) equals the tooth-number sum on the gear of p - 1 teeth, or minus that on the gear of p + 1 teeth: {ok} of {tot} cases;")
    print(f"   the plain sum on the gear of p + 1 teeth is minus the Kloosterman sum: {out['characters']['twin']:.1e}")
    p = 3
    print(f"   by hand, p = 3: K(1) = {cos[3]['Ks'][0, 1].real:+.6f}, the sum of the weight over the 24 rotors = {(cos[3]['c'][1, 0] * 24).real:+.6f} = p K")

    print("Part 2. Z_n from the characters against the direct sum over all fields.")
    out["direct"] = []
    for p in (3, 5, 7, 11):
        Zd = Z_direct(p, 4)
        worst, cases = 0.0, 0
        for n in range(1, 5):
            Zc = Z_characters(cos[p], n)
            worst = max(worst, float(np.abs(Zc - Zd[n]).max() / np.abs(Zc).max()))
            cases += p
        out["direct"].append(dict(p=p, cases=cases, largest_difference=worst))
        print(f"   p = {p:>2}: n = 1 to 4, every beta ({cases} values): largest difference {worst:.1e} of the largest value", flush=True)

    print("Part 3. The count by action against the nets:")
    print("   2 (p^2 - 1)^n fields_n(s) / |G|^(2n) = (p - 1) N_n(s) + (-1)^n (p + 1) N'_n(s) + 2 M_n(s) + 3 (signed counts) + a constant in s")
    out["reduction"] = []
    okr = totr = 0
    for p in primes:
        for n in range(1, 6):
            spread, imag, M, N1, N2 = reduction(cos[p], p, n)
            totr += 1
            good = spread < 1e-6 * max(1.0, float(max(M))) * p
            okr += good
            out["reduction"].append(dict(p=p, n=n, spread=spread, passed=bool(good)))
    print(f"   p = 3 to 31, n = 1 to 5: {okr} of {totr} cases")

    print("Part 4. The curves inside: the square net (2 faces) and the triangular net (3 faces) at energy s.")
    lookup = ge.make_lookup()
    out["curves"] = curves(primes, cos, lookup)
    for r in out["curves"]:
        if r["curve"] == "no curve":
            print(f"   {r['net']:>14}, s = {r['s']:>2}: no curve")
        else:
            print(f"   {r['net']:>14}, s = {r['s']:>2}: {r['curve']:>10}   gear of p - 1 teeth: {r['gear_p_minus_1'][0]} of {r['gear_p_minus_1'][1]} primes;"
                  f"   gear of p + 1 teeth: {r['gear_p_plus_1'][0]} of {r['gear_p_plus_1'][1]}")

    print("Part 5. SU(3): the face weight summed over SL(3, F_p) against the triangular net's sum on the three gears.")
    out["su3"] = []
    for p in (3, 5, 7):
        r = su3_part(p)
        out["su3"].append(r)
        print(f"   p = {p}: {r['passed'][0]} of {r['passed'][1]} values of beta;  at beta = 1: direct {r['direct'][0]:.3f}, from the gears {r['predicted'][0]:.3f}", flush=True)
    json.dump(out, open(os.path.join(HERE, "kloosterman_faces.json"), "w"), indent=1, default=str)


if __name__ == "__main__":
    main()
