"""Where the two sides meet: the classes of the form of SU(3) whose trace is a whole number of Q(omega).

A class of SU(3) has the characteristic equation P = x^3 - a x^2 + abar x - 1, with a the trace and abar its
mirror. The trace a = m + n omega is taken among the whole numbers of Q(omega), the field of the characters
(`character_field.py`). With P and its mirror multiplied, the equation has whole coefficients and degree 6. The
mass of the class is log |x| for the eigenvalue larger than 1 (`class_field_mass.py`).

Questions:
 1. Which of these classes have mass 0, and what is the smallest mass above 0?
 2. The field of the lightest class, Frobenius on it, and the L-function it builds.
 3. The mass as a value at s = 1.

Sign and limit: a = 3 is the identity, P = (x - 1)^3, mass 0. a = -2 gives (x - 1)(x^2 + 3x + 1), the mass
0.9624 of `class_field_mass.py`. By hand for x^3 = 2: 3^3 = 2 modulo 5 (one root), 2 is not a cube modulo 7
(no root), 4^3 = 2 modulo 31 (three roots), so the entries at 5, 7, 31 are 0, -1, 2.
"""
import json
import math

from cypari import pari

pari.allocatemem(10 ** 9)
pari("default(realprecision, 38)")
pari(r"""cls(m,n) = { my(w = Mod(y, y^2+y+1), a = m+n*w, ab = m+n*w^2);
  subst(lift(lift((x^3 - a*x^2 + ab*x - 1)*(x^3 - ab*x^2 + a*x - 1))), y, 0) }""")
pari(r"""lmass(Q) = { my(fa = factor(Q), s = 0.);
  for(i = 1, matsize(fa)[1], my(r = polroots(fa[i,1]));
    for(j = 1, #r, if(abs(r[j]) > 1 + 1e-20, s += fa[i,2]*log(abs(r[j])))));
  s/2 }""")
pari(r"""rel(Q) = { my(bnf = bnfinit(Q, 1), g = factor(minpoly(Mod(x + 1/x, Q)))[1,1], bF = bnfinit(g, 1));
  my(L1 = lfun(lfundiv(lfuncreate(bnf), lfuncreate(bF)), 1));
  [bnf.disc, bnf.no, bnf.reg, bnf.tu[1], bF.disc, bF.no, bF.reg, L1, g] }""")
OUT = {}
BOX = 12

# 1. mass 0 and the smallest mass above 0
zero = []
kron = [0, 0]
massive = []
for m in range(-BOX, BOX + 1):
    for n in range(-BOX, BOX + 1):
        Q = pari(f"cls({m},{n})")
        mass = float(pari(f"lmass({Q})"))
        cyc = bool(pari.poliscycloprod(Q))
        kron[1] += 1
        kron[0] += (mass < 1e-12) == cyc
        if cyc:
            zero.append((m, n))
        else:
            massive.append((mass, m * m - m * n + n * n, m, n))
massive.sort()
OUT["classes"] = (2 * BOX + 1) ** 2
OUT["mass_zero"] = zero
OUT["mass_zero_is_finite_order"] = kron
OUT["lowest"] = massive[:42]
levels = []
for t in massive:
    if not levels or abs(t[0] - levels[-1][0]) > 1e-9:
        levels.append([t[0], sorted({u[1] for u in massive if abs(u[0] - t[0]) < 1e-9}),
                       sum(1 for u in massive if abs(u[0] - t[0]) < 1e-9)])
    if len(levels) == 10:
        break
OUT["levels"] = levels

# 2 and 3. the lightest class: trace sqrt(-3) = 1 + 2 omega
gap = massive[0][0]
c2 = 2 ** (1 / 3)
closed = 0.5 * math.log(1 + c2 + c2 * c2)
Lrho = float(pari("lfun(lfundiv(lfuncreate(nfinit(x^3-2)), lfuncreate(1)), 1)"))
Lsign = float(pari("lfun(-3, 1)"))
OUT["gap"] = {"mass": gap, "half_log_of_unit_of_cube_root_of_2": closed, "L(1, rho)": Lrho, "L(1, chi_-3)": Lsign,
              "L(1, rho) / (2 L(1, chi_-3))": Lrho / (2 * Lsign),
              "field_is_Q(omega, cube root of 2)": bool(pari("nfisisom(cls(1,2), polcompositum(x^3-2, x^2+x+1)[1])"))}

# the entries of the class from Frobenius on the three cube roots of 2, against eta(6z) eta(18z)
N = 3000
ser = [0] * (N + 1)
ser[0] = 1
for step in (6, 18):
    for k in range(1, N // step + 1):
        for j in range(N, step * k - 1, -1):
            ser[j] -= ser[j - step * k]
eta = [0] + ser[:N]
ok = tot = 0
kinds = {"leaves": 0, "swaps": 0, "turns": 0}
for p in range(5, N):
    if all(p % d for d in range(2, int(p ** 0.5) + 1)):
        r = sum((x * x * x - 2) % p == 0 for x in range(p))
        kinds[{3: "leaves", 1: "swaps", 0: "turns"}[r]] += 1
        tot += 1
        ok += eta[p] == r - 1
OUT["entries_against_eta6_eta18"] = [ok, tot]
OUT["frobenius_kinds"] = kinds

# the mass from Frobenius alone: both values at 1 as products over the primes below 10^6
pari(r"""frob2(X) = { my(sr = 1., ss = 1.);
  forprime(p = 5, X, my(T = 1./p, r = #polrootsmod(x^3 - 2, p));
    sr /= if(r == 3, (1 - T)^2, if(r == 1, 1 - T^2, 1 + T + T^2));
    ss /= if(p % 3 == 1, 1 - T, 1 + T));
  [sr, ss / (1 + 1./2)] }""")
v = pari("frob2(10^6)")
OUT["mass_from_counted_frobenius"] = {"L(1, rho)": float(v[0]), "L(1, chi_-3)": float(v[1]),
                                      "mass": float(v[0]) / (2 * float(v[1])), "exact": gap}

# 3. the classes with an equation of degree 6 that does not factor: mass = k (3 / 4 pi^2) (h_F / h_L)
# sqrt(D_L / D_F) L(1), with L(s) = zeta_L(s) / zeta_F(s), F the field of x + 1/x, and 2k a whole number
SMALL = 4
form = [0, 0]
half = [0]
rows = []
for m in range(-SMALL, SMALL + 1):
    for n in range(-SMALL, SMALL + 1):
        Q = pari(f"cls({m},{n})")
        if not bool(pari.polisirreducible(Q)):
            continue
        mass = float(pari(f"lmass({Q})"))
        v = pari(f"rel({Q})")
        DL, hL, RL, wL, DF, hF, RF, L1 = (int(v[0]), int(v[1]), float(v[2]), int(v[3]), int(v[4]), int(v[5]),
                                          float(v[6]), float(v[7]))
        unit = wL * hF * math.sqrt(abs(DL / DF)) * L1 / (2 * (2 * math.pi) ** 2 * hL)
        k = mass / unit
        form[1] += 1
        form[0] += abs(2 * k - round(2 * k)) < 1e-7 and round(2 * k) >= 1
        half[0] += abs(k - 0.5) < 1e-7
        rows.append({"trace": [m, n], "norm": m * m - m * n + n * n, "mass": mass, "D_L": DL, "D_F": DF,
                     "h_L": hL, "h_F": hF, "L(1)": L1, "k": round(k, 6)})
rows.sort(key=lambda t: t["mass"])
OUT["mass_from_value_at_1"] = form
OUT["classes_with_k_one_half"] = half[0]
OUT["table"] = rows[:10]

with open(__file__.replace(".py", ".json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
for k, v in OUT.items():
    if k in ("table", "lowest", "levels"):
        print(k)
        for t in v:
            print("  ", t)
    else:
        print(k, v)
