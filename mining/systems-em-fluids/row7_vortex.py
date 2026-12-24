"""Row 7: the vortex lattice, D = nabla + A with a constant field. Run time: about 10 s.

1. The commutator of the components of D is the constant field: [D1, D2] = B I (I the unit bivector of the plane,
   acting on the even wave psi = a + b I as the imaginary unit).  Checked with sympy.
2. D.D = (D1 + I D2)(D1 - I D2) - B, so -D.D >= B, with equality on the kernel of D1 - I D2: the lowest level.
3. Translations made with the partner derivative commute with D^2 and satisfy T1 T2 = z T2 T1, z = exp(B I |u1^u2|).
   At z = 1 they commute: the group is Z[i] or Z[w] again, with ordinary characters.  A lowest-level state that is a
   character of that group is a vortex lattice.  It is built here directly in the lowest level (numpy, B = 2 pi,
   group of covolume 1), and |psi|^2 is expanded in the characters of the group.
4. The measured Fourier coefficients of |psi|^2 are Gaussian in the norm, so <|psi|^4>/<|psi|^2>^2 is the group sum
   Z(1), Z(t) = sum over the dual group of exp(-pi t |k|^2): over Z[i] with |k|^2 = N(n), over Z[w] with
   |k|^2 = (2/sqrt3) N(n).  Mellin: int_0^inf (Z(t) - 1) t^(s-1) dt = pi^-s Gamma(s) * 4 zeta(s) L(s, chi_-4) (square),
   and 6 zeta(s) L(s, chi_-3) (2/sqrt3)^-s pi^-s Gamma(s) (triangular).
5. Z(1) against the produced L-function: PSLQ of log Z(1) on L'(0, chi_d), log 2, log 3, log pi.
"""
import json
import numpy as np
import sympy as sp
from mpmath import mp, mpf, pi, sqrt, exp, log, gamma, quad, inf, diff, zeta, pslq, nsum
from common import L

mp.dps = 40
out = {}

# ---- 1. the commutator
x, y, B = sp.symbols('x y B', real=True)
f = sp.Function('f')(x, y)
Iu = sp.I
D1 = lambda g: sp.diff(g, x) - Iu * B / 2 * y * g
D2 = lambda g: sp.diff(g, y) + Iu * B / 2 * x * g
out["[D1, D2] f / f"] = str(sp.simplify((D1(D2(f)) - D2(D1(f))) / f))
lhs = D1(D1(f)) + D2(D2(f))
low = lambda g: D1(g) - Iu * D2(g)
high = lambda g: D1(g) + Iu * D2(g)
out["(D1 + I D2)(D1 - I D2) f - D.D f, divided by f"] = str(sp.simplify((high(low(f)) - lhs) / f))
z = x + sp.I * y
psi0 = sp.exp(-B * (x ** 2 + y ** 2) / 4) * sp.conjugate(z) ** 3
out["(D1 - I D2) of exp(-B|z|^2/4) conj(z)^3"] = str(sp.simplify(low(psi0)))

# ---- 3, 4. the lowest-level character states, built numerically (Landau form, B = 2 pi, covolume 1)
def lattice_state(rho, b, nx=256, ny=256, nmax=30):
    """psi = sum_n exp(i pi rho n^2) exp(2 pi i n y / b) exp(-pi (x - n/b)^2), on two rows in x and one period in y."""
    X = np.arange(nx) * (2 / b) / nx
    Y = np.arange(ny) * b / ny
    Xg, Yg = np.meshgrid(X, Y, indexing="ij")
    psi = np.zeros_like(Xg, dtype=complex)
    for n in range(-nmax, nmax + 1):
        psi += np.exp(1j * np.pi * rho * n * n) * np.exp(2j * np.pi * n * Yg / b) * np.exp(-np.pi * (Xg - n / b) ** 2)
    return psi, 2 / b, b


res = {}
for name, rho, b, form in [("square", 0.0, 1.0, "N"), ("triangular", 0.5, float(np.sqrt(2 / np.sqrt(3))), "2N/sqrt3")]:
    psi, Lx, Ly = lattice_state(rho, b)
    rho2 = np.abs(psi) ** 2
    beta = np.mean(rho2 ** 2) / np.mean(rho2) ** 2
    F = np.fft.fft2(rho2) / rho2.size
    F0 = abs(F[0, 0])
    # dual vectors of the box: k = (j / Lx, l / Ly); keep those with |F| above noise and compare with exp(-pi |k|^2 / 2)
    worst, count = 0.0, 0
    for j in range(-8, 9):
        for l in range(-8, 9):
            v = abs(F[j % F.shape[0], l % F.shape[1]]) / F0
            k2 = (j / Lx) ** 2 + (l / Ly) ** 2
            g = np.exp(-np.pi * k2 / 2)
            if v > 1e-9:
                count += 1
                worst = max(worst, abs(v - g) / g)
    res[name] = {"beta from the state": float(beta), "nonzero Fourier coefficients |rho_k/rho_0| with |j|,|l| <= 8": count,
                 "largest relative deviation from exp(-pi |k|^2 / 2)": float(worst)}
out["lowest-level states"] = res


# ---- 4, 5. the group sums and the L-functions
def counts(form, top=400):
    """{norm: number of whole numbers of Z[i] (form 'i') or Z[w] (form 'w') with that norm}, norm <= top."""
    c, r = {}, int(top ** 0.5) + 2
    for m in range(-2 * r, 2 * r + 1):
        for n in range(-2 * r, 2 * r + 1):
            N = m * m + n * n if form == "i" else m * m + m * n + n * n
            if N <= top:
                c[N] = c.get(N, 0) + 1
    return c


CI, CW = counts("i"), counts("w")


def Z(t, form):
    """Z(t) = sum over the dual group of exp(-pi t |k|^2); covolume 1, so Z(1/t) = t Z(t)."""
    c, k = (CI, pi) if form == "i" else (CW, 2 * pi / sqrt(3))
    return sum(v * exp(-k * t * N) for N, v in c.items())


bsq, btri = Z(1, "i"), Z(1, "w")
out["Z(1) over Z[i]"] = mp.nstr(bsq, 30)
out["Z(1) over Z[w]"] = mp.nstr(btri, 30)
out["Z(1) over Z[i] - (pi^(1/4)/Gamma(3/4))^2"] = mp.nstr(bsq - (pi ** 0.25 / gamma(mpf(3) / 4)) ** 2, 3)
out["self-duality Z(1/2) - 2 Z(2), both groups"] = [mp.nstr(Z(mpf(1) / 2, f) - 2 * Z(2, f), 3) for f in "iw"]


def mellin(s, form):
    """int_0^inf (Z(t) - 1) t^(s-1) dt, split at t = 1 with Z(1/t) = t Z(t)."""
    return quad(lambda t: (Z(t, form) - 1) * (t ** (s - 1) + t ** (-s)), [1, 4, inf]) + 1 / (s - 1) - 1 / s


for s in [mpf(2), mpf(3), mpf("2.5")]:
    out[f"square: Mellin at s={s} / (pi^-s Gamma(s) 4 zeta(s) L(s, chi_-4)) - 1"] = mp.nstr(
        mellin(s, "i") / (pi ** -s * gamma(s) * 4 * zeta(s) * L(-4, s)) - 1, 3)
    out[f"triangular: Mellin at s={s} / ((2pi/sqrt3)^-s Gamma(s) 6 zeta(s) L(s, chi_-3)) - 1"] = mp.nstr(
        mellin(s, "w") / ((2 * pi / sqrt(3)) ** -s * gamma(s) * 6 * zeta(s) * L(-3, s)) - 1, 3)

# derivatives at 0 of the produced L-functions
def dL0(d):
    """L'(0, chi_d) from the Hurwitz form L(s) = q^-s sum_a chi(a) zeta(s, a/q), differentiated exactly."""
    from common import kron
    q = abs(d)
    return sum(kron(d, a) * (zeta(0, mpf(a) / q, 1) - log(q) * zeta(0, mpf(a) / q)) for a in range(1, q))


dL4, dL3 = dL0(-4), dL0(-3)
out["L'(0, chi_-4) - log(Gamma(1/4)^2 / (2 pi sqrt2))"] = mp.nstr(dL4 - log(gamma(mpf(1) / 4) ** 2 / (2 * pi * sqrt(2))), 3)
out["L'(0, chi_-4), L'(0, chi_-3)"] = [mp.nstr(dL4, 25), mp.nstr(dL3, 25)]
for name, val, dL in [("square", bsq, dL4), ("triangular", btri, dL3)]:
    rel = pslq([log(val), dL, log(2), log(3), log(pi)], maxcoeff=1000, maxsteps=10 ** 6)
    out[f"{name}: integer relation on [log Z(1), L'(0, chi), log 2, log 3, log pi]"] = rel

json.dump(out, open("row7.json", "w"), indent=1)
for k, v in out.items():
    print(k, ":", v)
out["residual: log Z(1) - (L'(0,chi_-4) + log2/2 - log(pi)/2), square"] = mp.nstr(log(bsq) - (dL4 + log(2) / 2 - log(pi) / 2), 3)
out["residual: log Z(1) - (3/2 L'(0,chi_-3) - 5/6 log2 + 3/4 log3 - 1/2 log pi), triangular"] = mp.nstr(
    log(btri) - (mpf(3) / 2 * dL3 - mpf(5) / 6 * log(2) + mpf(3) / 4 * log(3) - log(pi) / 2), 3)
out["triangular: relation on [log Z(1), log Gamma(1/3), log 2, log 3, log pi]"] = pslq(
    [log(btri), log(gamma(mpf(1) / 3)), log(2), log(3), log(pi)], maxcoeff=1000, maxsteps=10 ** 6)
json.dump(out, open("row7.json", "w"), indent=1)
for k in list(out)[-3:]:
    print(k, ":", out[k])
