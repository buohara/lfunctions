"""g-crystals, part 4: how the turns of the square act on Heis(zeta). With x y = zeta y x (q x q clock and shift, zeta = w^p),
the quarter turn x -> y, y -> 1/x and the mirror x -> x, y -> 1/y are applied to the closed word x y x^-1 y^-1, exactly over Q[w]/Phi_q.
Run: python3 turns_on_heis.py (seconds)."""
import sympy as sp
from sympy import Matrix
w = sp.symbols('w')
for q, p in ((2, 1), (3, 1), (4, 1), (5, 2), (7, 3)):
    Phi = sp.cyclotomic_poly(q, w); red = lambda M: M.applyfunc(lambda e: sp.rem(sp.expand(e), Phi, w))
    z = w ** p
    x = sp.diag(*[z ** k for k in range(q)]); xi = sp.diag(*[w ** ((-p * k) % q) for k in range(q)])
    y = Matrix(q, q, lambda i, j: 1 if i == (j + 1) % q else 0); yi = y.T
    word = lambda a, b, ai, bi: red(a * b * ai * bi)
    zI = red(z * sp.eye(q)); ziI = red(w ** ((-p) % q) * sp.eye(q))
    base = word(x, y, xi, yi) == zI
    quarter = word(y, xi, yi, x) == zI            # x -> y, y -> 1/x
    mirror = word(x, yi, xi, y)                   # x -> x, y -> 1/y
    print(f'{p}/{q}: closed word = zeta: {base}; after the quarter turn = zeta: {quarter}; after the mirror = zeta^-1: {mirror == ziI}')
