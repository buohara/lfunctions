"""The square of D = nabla + A, checked exactly on polynomial fields (rows 20, 22, 23). Run time: about 2 minutes.

D acts on a multivector f from the left; A = e^m A_m with A_m in the group's generators (arrays that commute with
the basis vectors). Signature + - - -. The fields are random polynomials with whole coefficients and the gauge
choice g is a product of two shears with polynomial entries, so every check is exact. The basis vectors and the
generators are held as arrays for the computation only.

 1. D^2 f = (nabla^2 + 2 A.nabla) f + (S + F) f,  S = nabla.A + A.A,  F = nabla^A + A^A,  and D^D f = F f.
 2. Under a gauge choice F -> g F g^-1, and S does not: S' = g (D.D g^-1).
 3. The equation from the invariant scalar part of F^2 is 2 D.F; the part S^2 adds 2 (-nabla S + A S + S A).
    The expression D(S + F) would add nabla S + [A, S] in place of it.
 4. D^F = 0 for every A.
 5. A small change a of the field: D.F changes by D.D a - D(D.a) + 2 [F, a].
"""
import json, os, random
import sympy as sp
random.seed(5)
X = sp.symbols("t x y z"); G = [1, -1, -1, -1]; R4 = range(4)
Ex = lambda M: M.applyfunc(sp.expand)
s = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
T = [-sp.I * m / 2 for m in s]
I2 = sp.eye(2)
K = sp.kronecker_product
low = [K(s[2], I2)] + [K(sp.I * s[1], m) for m in s]      # e_m, squares + - - -
up = [G[m] * low[m] for m in R4]                          # e^m
def poly(deg=2):
    out = random.randint(-3, 3)
    for _ in range(3):
        out += random.randint(-3, 3) * sp.prod(random.choices(X, k=random.randint(1, deg)))
    return out
def alg():
    return sum((poly() * t for t in T), sp.zeros(2))
def d(m, M): return M.diff(X[m])
def br(a, b): return a * b - b * a
def field(A): return [[Ex(d(m, A[n]) - d(n, A[m]) + br(A[m], A[n])) for n in R4] for m in R4]
def scal(A): return Ex(sum((G[m] * (d(m, A[m]) + A[m] * A[m]) for m in R4), sp.zeros(2)))
def zero(M): return Ex(M).is_zero_matrix
def adj_div(A, F):                                        # (D.F)_n = D^m F_mn
    return [Ex(sum((G[m] * (d(m, F[m][n]) + br(A[m], F[m][n])) for m in R4), sp.zeros(2))) for n in R4]
out = {}
A = [alg() for _ in R4]; F = field(A); S = scal(A)
# 1
f = sp.Matrix(8, 1, lambda i, j: poly())
E = [K(u, I2) for u in up]; AA = [K(sp.eye(4), a) for a in A]
def Dg(v): return Ex(sum((E[m] * (d(m, v) + AA[m] * v) for m in R4), sp.zeros(8, 1)))
Fm = sum((K(up[m] * up[n], F[m][n]) for m in R4 for n in R4 if m < n), sp.zeros(8))
rhs = sum((G[m] * (d(m, d(m, f)) + 2 * AA[m] * d(m, f)) for m in R4), sp.zeros(8, 1)) + (K(sp.eye(4), S) + Fm) * f
out["D^2 f = (nabla^2 + 2A.nabla) f + (S + F) f"] = zero(Dg(Dg(f)) - rhs)
DDf = sum((G[m] * (d(m, d(m, f) + AA[m] * f) + AA[m] * (d(m, f) + AA[m] * f)) for m in R4), sp.zeros(8, 1))
out["D^2 f - D.D f = F f"] = zero(Dg(Dg(f)) - DDf - Fm * f)
# 2
p, q = X[0] + 2 * X[1] * X[2], X[3] - X[1]
g = sp.Matrix([[1, p], [0, 1]]) * sp.Matrix([[1, 0], [q, 1]]); gi = Ex(g.adjugate())
A2 = [Ex(g * A[m] * gi - d(m, g) * gi) for m in R4]
F2, S2 = field(A2), scal(A2)
out["F' = g F g^-1 (components of 6)"] = sum(zero(F2[m][n] - g * F[m][n] * gi) for m in R4 for n in R4 if m < n)
out["S' = g S g^-1"] = zero(S2 - g * S * gi)
DDgi = sum((G[m] * (d(m, d(m, gi) + A[m] * gi) + A[m] * (d(m, gi) + A[m] * gi)) for m in R4), sp.zeros(2))
out["S' = g (D.D g^-1)"] = zero(S2 - g * DDgi)
# 3
a0 = [[sp.Symbol(f"a{m}{i}") for i in range(3)] for m in R4]
da = [[[sp.Symbol(f"d{k}{m}{i}") for i in range(3)] for m in R4] for k in R4]
mat = lambda v: sum((v[i] * T[i] for i in range(3)), sp.zeros(2))
Aj = [mat(a0[m]) for m in R4]; dAj = [[mat(da[k][m]) for m in R4] for k in R4]
inv = lambda M: sp.expand(M.trace())                      # the invariant part on the group's generators
Fj = [[Ex(dAj[m][n] - dAj[n][m] + br(Aj[m], Aj[n])) for n in R4] for m in R4]
LF = sp.expand(-sum(sp.Rational(1, 2) * G[m] * G[n] * inv(Fj[m][n] * Fj[m][n]) for m in R4 for n in R4))
Sj = Ex(sum((G[m] * (dAj[m][m] + Aj[m] * Aj[m]) for m in R4), sp.zeros(2)))
LS = inv(Sj * Sj)
co = lambda M: [sp.expand(-2 * (M * t).trace()) for t in T]
Ac = [co(A[m]) for m in R4]
sub = {a0[m][i]: Ac[m][i] for m in R4 for i in range(3)}
sub.update({da[k][m][i]: sp.diff(Ac[m][i], X[k]) for k in R4 for m in R4 for i in range(3)})
def EL(L, m, i):
    e = L.diff(a0[m][i]).xreplace(sub)
    return sp.expand(e - sum(sp.diff(L.diff(da[k][m][i]).xreplace(sub), X[k]) for k in R4))
DF = adj_div(A, F)
ok = okS = okR = 0
for m in R4:
    for i in range(3):
        ok += sp.expand(EL(LF, m, i) - 2 * G[m] * inv(DF[m] * T[i])) == 0
        w = EL(LS, m, i)
        okS += sp.expand(w - 2 * G[m] * inv((-d(m, S) + A[m] * S + S * A[m]) * T[i])) == 0
        okR += sp.expand(w - 2 * G[m] * inv((d(m, S) + br(A[m], S)) * T[i])) == 0
out["variation of <F^2> = 2 D.F (of 12)"] = ok
out["variation of <S^2> = 2(-nabla S + AS + SA) (of 12)"] = okS
out["variation of <S^2> = 2(nabla S + [A,S]) as D(S+F) = J would need (of 12)"] = okR
# 4
bi = 0
for (k, m, n) in [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]:
    bi += zero(sum((d(u, F[v][w]) + br(A[u], F[v][w]) for u, v, w in ((k, m, n), (m, n, k), (n, k, m))), sp.zeros(2)))
out["D^F = 0 (of 4)"] = bi
# 5
h = sp.Symbol("h"); a = [alg() for _ in R4]
Ah = [A[m] + h * a[m] for m in R4]
lin = [M.applyfunc(lambda e: sp.expand(e).coeff(h, 1)) for M in adj_div(Ah, field(Ah))]
cov = lambda m, M: d(m, M) + br(A[m], M)
div = sum((G[m] * cov(m, a[m]) for m in R4), sp.zeros(2))
cnt = 0
for n in R4:
    r = sum((G[m] * cov(m, cov(m, a[n])) for m in R4), sp.zeros(2)) - cov(n, div) + 2 * sum((G[m] * br(F[n][m], a[m]) for m in R4), sp.zeros(2))
    cnt += zero(lin[n] - r)
out["change of D.F = D.D a - D(D.a) + 2[F,a] (of 4)"] = cnt
for k, v in out.items(): print(k, ":", v)
json.dump({k: (bool(v) if not isinstance(v, int) else v) for k, v in out.items()}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "field_square.json"), "w"), indent=1)
