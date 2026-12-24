"""The connection term of the Dirac operator D psi = sum_a g^a (h(g_a).grad + (1/2) Omega(g_a)) psi, Schwarzschild in
the Painleve-Gullstrand gauge: the multivector (1/2) sum_a g^a Omega(g_a), split into the flat part (M = 0) and the
part from gravity.  Uses ga_derivation.py.  Run time about 3 s."""
import contextlib, io, sympy as sp
with contextlib.redirect_stdout(io.StringIO()):
    import ga_derivation as G
tot = G.MV()
for a in range(4):
    tot = tot + G.g[a]*G.SIG[a]*G.Omega_along(a)*sp.Rational(1, 2)
print("(1/2) sum g^a Omega(g_a) =", dict(tot))
flat = G.MV({k: sp.simplify(c.subs(G.M, 0)) for k, c in tot.items()})
grav = tot - flat
print("flat part:", dict(flat), "  gravity part:", dict(grav))
