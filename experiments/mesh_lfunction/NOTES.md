# Constraints beyond the free field

Working notes for `docs/lfunction/lfunction.tex` (first draft) and `docs/lfunction/lfunction2.tex`
(second draft). The electron and turning-field results are in both; the general rotor formula is in
neither. Results found for the second draft are in the last section.

## The rule

On a wave with step factors X, Y the mesh operator becomes one element K(X, Y) of the algebra.
A wave exists when K has no inverse, and an element has no inverse exactly when its norm
(K times its reverse, a plain number) is zero.

    constraint:   norm of K(X, Y) = 0

For a field with no internal direction K is already a number, and this is the free-field
constraint. This is the mesh form of (p - m)(p + m) = p^2 - m^2. No matrices are needed; the
scripts use 2 x 2 arrays only as an independent numerical check.

Write u = X + 1/X, v = Y + 1/Y.

| field | K(X, Y) | constraint | L-function | free energy |
|---|---|---|---|---|
| free scalar | M - u - v | u + v = M | degree 2 | (45/2pi^2) L(2) at M = 5, measured, 15 digits |
| scalar in uniform flux | same, M replaced | u + v = Pi_Q(M) | degree 2 | measured, 9 digits |
| electron (Wilson-Dirac) | m - u - v + e1(X - 1/X) + e2(Y - 1/Y) | (u - m)(v - m) = (m^2 - 8)/2 | degree 2 | log 2 + 3 L'(E, 0) at m = +-2, measured, 25 digits; no such relation at the other masses tried |
| turning field (quarter turns) | m - u - v - i(X - 1/X) - j(Y - 1/Y) | (m - u - v)^2 + (u^2 - 4) + (v^2 - 4) = 0 | pieces: three of degree 2, one of degree 4 | not a rational multiple of the degree-4 L-value (m = 5, measured) |

## Electron: `electron_lvalue.py`, `electron_masses.py` (measured)

- e1, e2 are the two unit vectors of the plane: e1^2 = e2^2 = 1, e1 e2 = -e2 e1.
- log det on a 5 x 5 mesh equals the sum of log(norm) over the 25 waves, 12 digits.
- At m = 2 the constraint is (X - 1)^2 (Y - 1)^2 + 2XY = 0. Solutions mod p with X, Y nonzero:
  N_p = p - 3 - a_p for every prime 5 to 47, the same rule as the free field, with a_p the
  per-prime number of y^2 = x(x + 1)(x - 8), conductor 24.
- Free energy per site = log 2 + 3 L'(E, 0), with L'(E, 0) = 24 L(E, 2) / (4 pi^2).
  Wave integral 1.534272201160511166849823, ratio to L'(E, 0) is 3.0 to 25 digits.
- m = 2 is bare mass -1, the middle of the phase between the massless points m = 0 and m = 4.
- PARI confirms the curve (conductor 24) and L(E, 2) = 0.8412588705023799313.
- Mass scan (`electron_masses.py`): a whole-number relation among [wave integral, L'(E, 0), log 2]
  with coefficients up to 10^5 exists at m = 2 and m = -2 and at none of m = 1, -1, 3, 5, 6, 1/2
  (conductors 210, 210, 42, 510, 840, 1302).
- Reading: the outer terms of the constraint are X^2 - mX + 1 (and the same in Y). Their roots
  are roots of unity only for m = 0, +-1, +-2. At m = +-1 they are, but the corner coefficient
  of the whole-number constraint is 2, and the relation fails there too. m = 0 is a massless
  point. So m = +-2 is the one clean case in this family. The free scalar passes the same test
  at every whole M.
- Derived, not run: P is positive on every wave unless m is 0 or +-4. At m = 2 a change of
  variables turns the constraint into the free-scalar one with M^2 = -2.
- Derived, not run: the Dirac field without the Wilson term has norm equal to the free-scalar
  constraint in X^2, Y^2 with M = m^2 + 4. Every solution appears four times (the doublers).

## Turning field: `rotor_constraint.py`, `turning_lvalue.py` (measured)

- Hop elements 1 + i and 1 + j: every step in x is a quarter turn about one axis, every step in
  y a quarter turn about another. The two turns do not commute.
- log det on 4 x 4 and 5 x 5 meshes equals the sum of log(norm), 12 digits. Band top 2 sqrt 6,
  so P > 0 on all waves for whole m >= 5.
- Count mod p splits exactly into four pieces: N_p = conic + S1 + S2 + S12 (tables for m = 5, 6).
- The part of S12 odd under u <-> v belongs to the genus-2 curve
  y^2 = (-3s^2 + 4ms - 2m^2 + 16)(2s^2 - 2(m+2)s + m^2)(2s^2 - 2(m-2)s + m^2), s = u + v.
  Its factor at each prime has degree 4 and needs two counts (mod p, and in the field with p^2
  elements). It splits into two quadratics at a share of primes that falls as p grows (m = 5:
  14 of 21 below 100, 14 of 53 from 100 to 400, 15 of 90 from 400 to 1000, 20 of 135 from 1000
  to 2000), so it is a new L-function and not two free-field ones.
- Derived, not run: this is the piece the free energy can see (the symbol {X, Y} is unchanged
  by the quarter turn (X, Y) -> (Y, 1/X) and odd under X <-> Y).
- No whole mass from 5 to 60 makes the degree-4 factor split at every prime (PARI, about 70
  good primes below 400 for each m: it splits at between 14 and 30 of them).
- The full L-function at m = 5 (`turning_lvalue.py`): factor at 2 is 1 - T, conductor
  2^5 * 3 * 5 * 41 = 19680, sign +1; the functional equation holds to 141 bits.
  L(2) = 1.43512759066209953399, L''(0) = 36.2431661722046956644 = N L(2) / (8 pi^4).
- Free energy at m = 5: wave integral 2.60632709587294150347. No relation
  a * integral + b * L''(0) + c * log 2 = 0 with whole numbers up to a million. The free energy
  is not a rational multiple of the L-value.

Derived by hand, checked only for the quarter-turn case: for any two rotors R1 (x steps) and
R2 (y steps) the norm depends only on four numbers, twice the scalar parts of R1, R2, R1 R2 and
R1 / R2, written t1, t2, t+, t-:

    P = X^2 + X^-2 + Y^2 + Y^-2 + t-(XY + 1/XY) + t+(X/Y + Y/X) - M(t1 u + t2 v) + M^2 + t1^2 + t2^2 - 4

All four equal to 2 gives the free constraint squared. Whole-number, well-behaved cases that
truly do not commute: quarter turns (after scaling), and the 24 unit quaternions with halves
(t1 = t2 = t+ = 1, t- = 0, whole M).

## Open

1. For the turning field one wave integral is not enough (measured above). The expectation
   from the mathematics of such curves is that L''(0) is a rational multiple of a 2 x 2
   determinant of wave-type integrals, the free energy being one entry. Untested: the second
   row of that determinant needs a second independent function pair on the curve, and none is
   known here. PARI is available through `cypari` (installed 2026-12-05).
2. Electron in a turning field (the electroweak-shaped case): norm in the product algebra.

## Paths and checks, modulo p: `paths_mod_p.py`, `projector_mod_p.py` (measured)

Write a constraint as N = M' - S, S a sum of steps with whole-number weights. On the periodic
mesh with p - 1 sites per side, mod p:

    P = 1 - N^(p-1) = 1 - sum_{j<p} S^j / M'^j      projector onto the fields with N phi = 0

- Waves: rank P = N_p (p = 7, 11, 13 as explicit arrays). Paths: P at one site = N_p mod p, i.e.
  N_p = 1 - (closed paths of fewer than p steps on the periodic mesh), every prime 7 to 31, for
  the free field (M = 3, 5), the electron (M = 2, 3, 5) and the turning field (M = 5, 6).
- Paths that do not wrap round the mesh give a_p for the free field and the electron. For the
  free field the wrapped ones are the 4 straight paths, which is the 3 in a_p = p - 3 - N_p.
- N^(p-2) = sum_j (j+1) S^j / M'^(j+1) is the inverse of N off the solutions (p = 7).
- Refinement: A_s = closed paths shorter than p^s. A_2/A_1 = alpha_p mod p^2 and A_3/A_2 =
  alpha_p mod p^3 for p = 11, 13, 17, 19, 29 (M = 5 lifted so that M^p = M). Free fields mod 7
  on the 48 x 48 mesh: 60 = p^2 - 3 - (a_p^2 - 2p).
- Grouping. One step at a time, with the ordinary-number part of the step factors as weight,
  the sum does NOT give a_p for flux 1/2, the electron or the turning field. In pairs it does:
    flux 1/2:  S^2 = 4 + (double steps); corner turns cancel; mass M^2 - 4.
    electron:  K Kbar = (M^2 + 8) - 2M S + 2 D; straight-on pairs cancel; D = diagonal steps.
    turning:   K Kbar = M^2 - 2M S + 2 (double steps) + 2 D.
- Turning field: the constraint has 5 inner points, so the non-wrapping sum is one entry of a
  5 x 5 array, not a_p or b_p. Which paths give which piece of the count is open.

## Second draft: every kind of cell, steps in any direction, steps of size p (measured, 2026-12-05)

Scripts: `cell_walks.py`, `prime_steps.py`, `turning_all_cells.py` (`make check2` in `docs/lfunction`).
The field has a number on every cell (vertex, two edges, face per site); nabla = coboundary + boundary;
a hop is one application of nabla.

**All cells.**
- nabla^2 = (four neighbours of the same kind) - 4 on vertices, x edges, y edges and faces, with
  nothing between kinds (8 x 8 mesh). An edge reaches the edge round the corner through the vertex
  (-1) and through the face (+1); the two cancel.
- 1/(m + nabla) = sum over walks of hops (m = 3, 400 terms). Walks that survive alternate coboundary
  and boundary hops: vertex-edge-vertex (paths), face-edge-face (dual paths), edges both ways.

**Any direction as the stacking direction** (symbolic).
- (m + nabla) psi = 0 written along x or along y: two half steps 1 + N1, 1 + N2 with N N = 0, so each
  is exactly e^N. Layer map T = (1 + N2)(1 + N1), det T = 1,
  det(lambda - T) = (lambda^2 - (M - v) lambda + 1)^2. The constraint is the eigenvalue equation.
- One unit vector squaring to -1: det(m + nabla) = (m^2 + (u - 2) - (v - 2))^2. Under X -> -X this
  is u + v = m^2, so the counts are those of the Euclidean constraint with M = m^2 (primes 7 to 47).

**Steps of size p.**
- S^p = S(p) modulo p (S(p) = sum over the four sites p away) as arrays, p = 3, 5, 7, 11, 13, on
  meshes of side 2p + 3. Reason: the 4^p paths of p steps fall into sets of p under shifting the
  first step to the end, except the 4 straight ones (counted at p = 5: 1020 and 4).
- Mesh with p - 1 sites per side: K^p = K, K^(p-1) = (1 - S/M)^(p-1), rank(1 - K^(p-1)) = N_p
  (p = 7, 11, 13, M = 5).
- First-order operator D = m + nabla on all cells of that mesh (m = 1): D^p = m + Q nabla,
  Q = (nabla^2)^((p-1)/2) = +1, -1, 0 as u + v - 4 is a square, not a square, zero mod p.
  Fields with D psi = 0: 2 N_p; the same for m - nabla.
- Layer map: T(Y)^p and T(Y^p) have the same characteristic polynomial mod p (p = 3, 5, 7).
- Half flux: S^p is NOT S(p); (S S)^p = S(p) S(p) (p = 3, 5, 7, 11). Pairs first, then the prime.

**Half a unit of flux, all cells.**
- Two coboundary hops (vertex to face) no longer cancel: one entry of size 2 per face, from the
  far corner. General flux W: 1 - W (derived, not run for other fluxes).
- (nabla^2 + 4)^2 = 8 + S2 as arrays (S2 = double steps); vertices only: (neighbour sum)^2 = 4 + S2.
  Constraint in two-step factors: u + v = M^2 - 8 on all cells, M^2 - 4 on vertices only.
  log det (m^2 - nabla^2) = 2 x sum over waves of log(M^2 - 8 - S2), at m^2 = 0 and 1 (9 digits).
- Massless (M = 4): u + v = 8, conductor 24. Average over waves of log(8 - u - v)
  = 2.04569626821401488913 = (24/pi^2) L(2) to 19 digits (PARI, curve [0, 14, 0, 1, 0]).
  This is log det(m + nabla) per site.
- The electron at M = 2 (first draft) has the same N_p as u + v = 8 at every prime 5 to 199, and
  PARI finds the two curves joined by an isogeny. Reason not understood.
- u + v = 1 and u + v = 5 have the same count for primes 7 to 199 (M = 3: all cells and vertices only).

**Turning field, all cells** (symbolic). With M = sqrt 2 (4 + m^2):
- vertices only: det = ((M - u - v)^2 + u^2 + v^2 - 8) / 2, the first draft's constraint;
- all cells: det(m + nabla) = ((M - u - v)^2 + u^2 + v^2 - 10)^2 / 4.
- Two coboundary hops, vertex to face: X Y (R1 R2 - R2 R1), and R1 R2 - R2 R1 = k (size 1).
- Counts mod p of the all-cells constraint, p = 7..31: M = 5: 0 12 0 0 12 26 24 24;
  M = 6: 13 12 12 34 32 8 8 52. Not split into pieces; no L-function identified.
- Pattern in both gauge cases: all cells = vertices only with the constant lowered by the square of
  the vertex-to-face hop (4 for half flux; 1 for the turning field before the scaling by 2).
  Two cases only; no general argument.

**Checks on every kind of cell.** Systems with p levels on the k-cells of a periodic mesh, checked
from the (k-1)- and (k+1)-cells: protected = 1 2 1 (two dimensions), 1 3 3 1 (three), 1 4 6 4 1
(four); p = 2, 3, 5 (p = 2, 3 in four dimensions).

**Open after this.**
1. Diagrams with a fluctuating potential (matter walk plus potential walk sharing an edge): not summed.
2. The all-cells turning-field count: pieces and L-function.
3. General flux 1/Q on all cells (the analogue of M^2 - 8).
4. Why the Wilson electron at M = 2 and the massless all-cells field in half flux share an L-function.
5. Mesh/dual swap (X -> 1/X) against s <-> 2 - s: untested.

### Worked examples for the second draft (measured, 2026-12-05, `worked_examples.py`)

- Massless free field, M = 4: N_p = p - 3 - a_p with a_p = +1 (p = 1 mod 4), -1 (p = 3 mod 4), p up to 31.
  Free energy 4G/pi = 1.166244 = growth rate of spanning trees (n x n periodic: 11664, 42467328, 1562500000000 for n = 3, 4, 5).
- M = 5, constant along rows: Y = (3 - sqrt 5)/2 = 0.381966 per row; rows 0, 1, 3, 8, 21, 55, 144; modulo 11, Y = 5 or 9.
- Three steps: 1 path to (3,0), 3 to (2,1), 9 to (1,0).
- Return sum at M = 5: sum w_k / 5^(k+1) = 0.254050 = average of 1/(5 - u - v).
- L(2) at M = 5 = 0.661475; a_1..a_6 = 1, -1, -1, -1, 1, 1.
- Half flux on vertices: E^2 = 4 + 2 cos 2a + 2 cos 2b (8 x 8 mesh).
- Code on edges, two levels, n = 2, 3, 4: 8 - 3 - 3, 18 - 8 - 8, 32 - 15 - 15 = 2.
- The line, X + 1/X = 3: N_p = 2 for p ending in 1 or 9, 0 for 3 or 7 (p up to 31); sqrt 5 L(1, chi_5) = 2 log((1 + sqrt 5)/2) = 0.962424;
  determinant of the combined equation on rings of 1..6 vertices: 1, 5, 16, 45, 121, 320.
- a_p is the coefficient of q^p in q prod (1-q^n)(1-q^3n)(1-q^5n)(1-q^15n) for u + v = 5, and in
  q prod (1-q^2n)(1-q^4n)(1-q^6n)(1-q^12n) for u + v = 8 (checked p = 7..37).
- On a wave, boundary(X, Y) = I^-1 coboundary(1/X, 1/Y) I with I = left multiplication by e1e2.

### Ising model on the chain (measured, 2026-12-05, `ising.py`)

Spins on vertices, s = sinh 2K, t = tanh K. Loops with a half-angle turn at each corner (Kac-Ward):
det(1 - t Lambda) = (1+t^2)^2 - t(1-t^2)(X + 1/X + Y + 1/Y) (symbolic). So the Ising equation is the
free one, u + v = k, k = 2(s + 1/s), and log Z per site = log 2 + (1/2) log(s/2) + (1/2) f(k).
Mesh <-> dual is s <-> 1/s (Kramers-Wannier); k is unchanged. Critical point s = 1 is k = 4 (Catalan).

Transfer matrix on cylinders, circumference 14: 1.447138 (s = 2), 0.753991 (s = 1/2); formula the same.

| k | s | tanh K | conductor | f(k) / L'(E,0) | log Z per site |
|---|---|---|---|---|---|
| 5 | 2 | 0.618033989 (1/golden ratio) | 15 | 6 | 1.447138482 = log 2 + (45/4 pi^2) L(2) |
| 6 | 2.618033989 | 0.688500258 | 120 | 1/2 | 1.691441292 |
| 7 | 3.186140662 | 0.734237835 | 231 | 1/2 | 1.876300368 |
| 8 | 3.732050808 (2 + sqrt 3) | 0.767326988 | 24 | 4 | 2.027900673 |
| 9 | 4.265564437 | 0.792676911 | 195 | 1/2 | 2.157370691 |
| 10 | 4.791287847 | 0.812836066 | 840 | 1/8 | 2.270779002 |
| 12 | 5.828427125 (3 + 2 sqrt 2) | 0.843038997 | 48 | 2 | 2.463227113 |
| 16 | 7.872983346 | 0.881017686 | 15 | 11 | 2.760609510 |

Curve y^2 = x^3 + (k^2 - 8) x^2 + 16 x; its a_p equal the counts of u + v = k (p up to 41).
L'(E,0) = N L(E,2) / (4 pi^2). Ratios are numerical (8 digits), not proved here.
Open: a model whose sum over configurations is not already a determinant (three-state clock, Z_p flows).

### Three-state clock (Potts) model (measured, 2026-12-05, `clock.py`)

- Step of size p for any model: Z_{pL x N}(y) = Z_{L x N}(y^p) modulo p, coefficient by coefficient
  (orbits of a shift by L). Checked for 2, 3, 4, 5 states, p = 2, 3, 5, 7.
  Example, 3 states, 2 sites round: Z_1 = 6y^2 + 3y^4, Z_2 = 18 + 24y^2 + 36y^4 + 3y^8.
- Critical point y = 1 + sqrt 3: Baxter's integral = 2.0701871625766974315 (cylinders with the
  c = 4/5 correction: 2.07043, 2.07026, 2.07022 at 6, 8, 10 sites round). PSLQ at 50 digits:
  log Z per site = log 2 + (1/2) log 3 + (1/3) log(2 + sqrt 3) + (1/3)(4G/pi). Numerical, not derived;
  not checked against the literature.
- Open: off-critical three-state model (no equation known). Next idea: its series modulo primes.

### Four-dimensional mesh (measured, 2026-12-05, `ga.py`, `mesh4d.py`)

- `ga.py`: basis k-vectors as bitmasks, wedge and contraction arrays, mesh derivative on a wave in any
  dimension, optional gauge turns. For n = 1..4: nabla^2 = sum(X + 1/X - 2) on every kind of cell;
  boundary = +-I^-1 coboundary(1/X) I; I nabla(X) I^-1 = +-nabla(1/X) (the pseudoscalar, which in
  four dimensions is the handedness operator, is the exchange of mesh and dual with steps reversed).
- Massless field in 4D, u1 + u2 + u3 + u4 = 8. For p = 5..97:
  N_p = p^3 - 4p^2 + 3p - 7 - a_p(f) - 3p a_p(E), with
  f = q prod (1-q^n)^2 (1-q^2n)^2 (1-q^3n)^2 (1-q^6n)^2 (weight 4, level 6) and E the conductor-24
  curve of u + v = 8 in two dimensions. Closed 4D walks shorter than p, weighted 1/8^k, give a_p(f) mod p
  (w_k = 1, 8, 168, 5120 for k = 0, 2, 4, 6).
- 4D massless free energy (spanning-tree growth rate of the 4D mesh):
  1.999707644517312559687899304023408156922419 (two cutoffs agree to 50 digits).
- No whole-number relation found (coefficients up to 20000) between it and L(f,4)/pi^4, L(E,3)/pi^4,
  zeta(3)/pi^2, with or without log 2, log 3, L(E,2)/pi^2, G/pi, L(f,3)/pi^3. Open.
- Not done: gauge turns in 4D (the helper supports them); a field of one handedness.

### SU(2) field on the 4D mesh; the rotation at each prime (measured, 2026-12-05, `su2_mesh.py`)

- Turns (1+i)/sqrt 2, (1+j)/sqrt 2, (1+k)/sqrt 2 on directions 1, 2, 3, none on 4. Vertex to face by two
  coboundary steps = commutator of the turns (k, j, i in planes 12, 13, 23; zero in planes with 4).
- Vertex field (weight 1/sqrt 2 on direction 4): (M - u1 - u2 - u3 - u4)^2 + u1^2 + u2^2 + u3^2 = 12; M = 8 massless.
- Counts N_p, 4D, M = 8, p = 5..31: 49, 119, 1143, 1249, 3505, 5403, 9855, 21841, 27599.
  3D (no fourth direction), M = 6: 7, 9, 133, 123, 139, 261, 673, 643, 897. Not yet split into L-functions.
- Each solution with s != 0 carries a direction n = (i d1 + j d2 + k d3)/s, n^2 = 1, on the sphere
  n1^2 + n2^2 + n3^2 = -1 mod p (p^2 + p points). The count per direction is far from uniform
  (4D, p = 31: 896 of 992 directions occur, 13 to 119 solutions each).
- Curve u + v = 5: a_p = 2 sqrt p cos(theta_p); over 5130 primes mean cos^2 = 0.2470, mean cos^4 = 0.1215
  (SU(2) values 1/4, 1/8). L(Sym^2, 2) N / (pi w1 |w2|) = 1 (u + v = 5), 4 (u + v = 8).
- User's idea (2026-12-05): the L-function may be rotation-valued (bivector, su2, so3), not scalar.

### Electroweak fields on the 4D mesh, second order about the Higgs vacuum (measured, 2026-12-05, `electroweak.py`)

- Cells: Higgs phi on vertices (even multivector of an internal 3D algebra); W (bivector, acts on phi
  from the left) and B (one number, acts from the right in the e1e2 plane) on edges; F = dW, dB on faces;
  dF = 0 on volumes (primal); delta F = J on edges (dual), J the Higgs current.
- At phi = v the edge term (g/2) W phi - (g'/2) phi B e1e2 gives mass-squared eigenvalues
  g^2 v^2/4 (twice), (g^2 + g'^2) v^2/4, 0; the photon is (0, 0, g', g). Symbolic.
- Whole second-order action on a wave (20 parts per site): eigenvalues 0 (x4), k^2 (x3), k^2 + M_W^2 (x8),
  k^2 + M_Z^2 (x4), k^2 + m_H^2 (x1), k^2 = 8 - u1 - u2 - u3 - u4. Numerical, at a random wave.
- Whole-number choice g^2 : g'^2 = 10 : 3 (sin^2 theta = 3/13 = 0.2308): equations sum u = 8 (photon),
  18 (W), 21 (Z), 32 (Higgs, m_H^2 = 24). For each, -(T_p + 3) = closed 4D walks shorter than p, mod p (p = 5..61).
  Photon fully split (weight-4 level-6 form plus 3 p times the curve u + v = 8). W, Z, Higgs: the 4D piece
  is known modulo p only; expected to be a degree-4 L-function; not pinned down.
- f4(18) = 2.8775984900127218532, f4(21) = 3.0352255536129814917, f4(32) = 3.4617887814036441751.
  One-loop vacuum energy per site: photon 1.999708 + W 8.632795 + Z 4.552838 + Higgs 1.730894 = 16.916236.
- With one direction as physical time the equations are sum u = 4 + M^2 instead of 8 + M^2 (not counted yet).

### W self-interaction: a W in a W background (measured, 2026-12-05, `w_self.py`)

- The W is turned by a background rotor R as a vector, w -> R w R~ (so(3)); for the quarter-turn field
  these are quarter turns about the axes, arrays of 0 and +-1 (no sqrt 2).
- Blocks of nabla^2 on the 4D mesh (turns on directions 1, 2, 3): vertex block = hopping - 8,
  hopping = diag(u1, u2, u3) + u4 + cross-product array of d = X - 1/X; fourth-direction edges obey
  the vertex equation; space edges (9 x 9) carry an extra term from the background flux.
- Vector equation (s = M - u4): prod (s - u_a) + sum (s - u_a)(u_a^2 - 4) = 0.
  Doublet in the same background: (s - sum u)^2 + sum u^2 = 12.
- Two directions, counts N_p (p = 7..47): s = 4: 12, 12, 20, 16, 12, 20, 16, 20, 68, 8, 52, 20;
  s = 5: 7, 8, 0, 20, 8, 20, 20, 32, 52, 28, 68, 84; s = 6: 16, 8, 0, 20, 0, 28, 24, 60, 20, 36, 56, 28.
  N_p = four sums over the cubic in (u1, u2): the cubic itself is an elliptic curve (conductor 2520,
  23310, 4230 for s = 4, 5, 6, from PARI), plus sums twisted by chi(u1^2-4), chi(u2^2-4) and both. The
  twisted sums are not identified. At s = 3 the cubic has about 2p points (it breaks into pieces).
- One loop at M_W^2 = 10, 14^4 waves: vertex (ghost) 8.632997 (no background 8.632795); space edges
  25.841133 (25.898386); W total 8.604068 against 8.632795. The flux term lowers the energy by 0.0287.
- Largest hopping eigenvalue in three space directions is about 4.09 (grid estimate), not 6.

### L-functions of the W, Z and Higgs (measured, 2026-12-05, `wzh_lfunction.py`)

- Correction. The first version of this section used N_q = q^3 - 4q^2 + 3q - 7 - t_q - 3q a_q(E_M).
  That was tested only with q = p, p^2 and fails at q = p^3. The right split has 4q:
  N_q = q^3 - 4q^2 + 4q - 7 - t_q - 3 q a_q(E_M), E_M the 2D curve u + v = M, good primes = those not
  dividing 2M(M^2 - 16)(M^2 - 64). The factor 1 - t_p T + e_p T^2 - p^3 t_p T^3 + p^6 T^4 is fixed by
  q = p, p^2; counts at p^3, p^4 (p <= 19) then match it, and all roots have absolute value p^(-3/2),
  for M = 18, 21, 32. (The old t_p values listed here were off by p.)
- Higgs (M = 32), t_p for p = 11..43: 24, -92, 4, 32, -96, 12, 96, 204, -76, -456.
  Other primes: 2: 1 - 2T (by search); 3: 1 - 9T^2; 5: (1 - 5T)(1 - 6T + 125T^2);
  7: (1 + 7T)(1 - 8T + 343T^2). Conductor 5040 = 2^4 3^2 5 7, sign +1, gamma shifts (-1, 0, 0, 1):
  the functional equation s <-> 4 - s holds to 139 bits (30000 coefficients).
- Values: L(2) = 2.2084857662325186660, L(3) = 1.4345149627891528453, L(4) = 1.1631519291316477538,
  L(0) = L'(0) = 0, L''(0) = -291.92400797791771837. Curve u + v = 32: conductor 42,
  L(E,3) = 1.0810897578962317082.
- Comparison with f4(32) = 3.4617887814036441751: no whole-number relation (coefficients up to 1000,
  22 digits) among f4(32), L''(0)/2, L'(E,-1), zeta(3)/pi^2, log 2, log 3.
- Open: what number the L-value does equal. The double zero at s = 0 suggests (my reading of
  Beilinson's conjecture, not computed) that L''(0) is a product-type combination of two integrals
  over the mesh waves, f4 being one of them. W and Z: conductor and bad factors not done.

### The massless tadpole in 4D is an L-value (measured, 2026-12-05, `mesh4d.py` D)

- G(8) = average of 1/(8 - u1 - u2 - u3 - u4) over waves (the propagator back to its starting
  vertex; the 4D Watson integral) = 0.15493339023106021408483720810737509 = (3/pi^2) L(f, 2),
  f = eta(t)^2 eta(2t)^2 eta(3t)^2 eta(6t)^2, the form whose a_p count u1+u2+u3+u4 = 8. 32 digits.
- Same test for the Higgs, G(32) = 0.03149930206082870658 against L(2) pi^j of its degree-4
  L-function (also with the first three derivatives of G): no relation.
- Not checked: whether G(8) = (3/pi^2) L(f,2) is in the literature.

### The massless vacuum energy in 4D is an L-value (measured, 2026-12-05, `mesh4d.py` C)

- f4(8) = average of log(8 - u1 - u2 - u3 - u4) = 1.99970764451731255968789930402
  = 162 L(f,4)/pi^4 + (14/3) zeta(3)/pi^2, same f. PSLQ at 40 digits returns [-3, 486, 0, 14]
  on (f4, L(f,4)/pi^4, L(E,3)/pi^4, zeta(3)/pi^2); L(E,3) does not enter.
- The earlier "no relation" entries for f4(8) in these notes were wrong: the L-values had been
  read out of PARI at 19 digits. They are now evaluated inside PARI at 45.
- Still unmatched: the massive cases (W, Z, Higgs), where the L-function has degree 4.

### W and Z L-functions completed (measured, 2026-12-05, `wzh_lfunction.py --all`, about 5 minutes)

- Primes dividing M are bad (the first pass treated them as good; the functional equation failed).
  Their factors come from the exact recurrence of the raw counts over p^k elements (k up to 12 at 3):
  3 | M: (1 - 3T)(1 + 4T + 27T^2); 7 | 21: (1 - 7T)(1 - 24T + 343T^2).
- At 2 with M odd the counts over 2^k elements (k <= 17) give a full degree-4 factor
  1 + T - 2T^2 + 8T^3 + 64T^4: 2 is a good prime for the Z. With M even the counts have no part of
  the right size; the factor is 1 for the W and 1 - 2T for the Higgs (found by search).
- W (M = 18): conductor 480480 = 2^5 3 5 7 11 13, sign -1; functional equation to 135 bits.
  L(2) = 0, L'(2) = 6.5628008531116472538, L(3) = 1.0575820537063389478, L(4) = 1.0065927773443896219.
- Z (M = 21): conductor 672945 = 3 5 7 13 17 29, sign -1; functional equation to 137 bits.
  L(2) = 0, L'(2) = 4.7842039598944947433, L(3) = 0.86040053103403224456, L(4) = 0.92775921308435808595.
- Higgs for comparison: sign +1, L(2) = 2.2084857662325186660.
- Comparison with f4(18), f4(21) and the tadpoles G(18), G(21): same searches as for the Higgs,
  no relation.

### Prime refinement with interactions (measured, 2026-12-06, `refinement_tests.py`)

- Digits: Z(p^k L) = Z(p^(k-1) L) with y -> y^p, modulo p^k, coefficient by coefficient, for the
  three-value model (strips 2 and 3 round) and the 3D Ising model (slabs 2x2, 2x3); p = 2, 3, 5,
  k up to 3. All 32 cases hold.
- Ising, own variable t = tanh K: S(t)/S(t^p) mod p is rational ((1+t^2)^(2p-2) times it is a
  polynomial of degree <= 4(p-1)), p = 3, 5, 7, 11, and its value at t0 is a_p of u + v = k(t0)
  (p = 7: 4 points, p = 11: 8 points). Cutting S at order p in t does not give a_p; nor does
  (cut at p^2)/(cut at p) for p = 11, 13.
- The loop series E(t) = 4t^4 + 12t^6 + 36t^8 + 120t^10 + 448t^12 + ... (no solution needed):
  E(t)/E(t^p) mod p has no recurrence of length < 84 in 167 terms, p = 3, 5, 7, 11.
- Reading: the refinement rule itself holds for unsolved models, but it fixes low digits only. Getting
  a_p needs the right series, and so far the right series comes from the solution. Not an exact
  result out of reach of other methods. Related published work: series of unsolved lattice models
  reduced modulo primes (Guttmann, Maillard and others, Ising susceptibility); not checked in detail.

## The plane cell by cell (`plane_grades.py`)

Multivector per site (vertex number, edge vector, face bivector), field equation (1 + nabla) psi = source,
(1 - nabla)(1 + nabla) = 5 - u - v. E = curve of the plane free field, conductor 15.

- nabla^2 = u + v - 4 on every grade, so the free energy is the same on vertices, edges, faces: (45/2 pi^2) L(E,2).
- Every response (source on one cell, value on another) is a whole-number sum of lattice Green values G(a,b).
- Same cell, same site (vertex->vertex, face->face): G(0,0) = L(E_-4, 1)/(2 pi), E_-4 the twist of E by -4
  (conductor 240), 40 digits. Not a rational multiple of L(E,1)/pi (that is the other, real period).
- Vertex->edge at the same site: (1 - G(0,0))/4.
- Across a face, G(1,1) = (17 G(0,0) - 6 eta/pi)/24, eta the second-kind period of E: a third number, not an L-value.
- So s = 1 and s = 2 do not split by grade. s = 2 (top) goes with the free energy; s = 1 (centre) with responses,
  as in 4D (free energy at L(f,4), tadpole at the centre L(f,2)).

## Tilted grids: refinements that scale and turn (`tilted_grids.py`)

Idea under test (user's question, 2026-12-06): the refinements in the L-function are even multivectors
(scale and turn), a + b e12 on the plane, quaternions in 4D. Z(L) = product over patterns repeating on L.

- Plane, c = 5, tilted grids of p = 5, 13, 17, 29 cells: Z = 6^4, 131^4, 596^4, 55681^4 (a fourth power: the
  quarter turn maps the grid to itself). Mirror image gives the same Z. Z(tilted) Z(mirror) divides Z(p x p).
- One step of p cells leaves Z unchanged mod p: holds for tilted steps, and equally for sheared and stretched
  steps at any prime (36 of 36). So Fermat's trick does not single out the tilted grids.
- Solutions mod p on the grid of p + 1 sites (x^(p+1) = 1) = those on p - 1, plus 4: same a_p, no sign flip.
- The vertex response G(0,0) matches the twist by -3 as well as by -4 (plane_grades run), so the sign pattern
  of the twist is not tied to the quarter turn. That link is withdrawn.
- Massless plane (classical): (1/4) sum over all a + b e12 of (cells)^-s = zeta(s) L(chi_-4, s); spanning-tree
  growth = (4/pi) L(chi_-4, 2). Here the L-function is literally the list of tilted grids.
- 4D massless, quaternion grids of p^2 cells, p = 5, 7, 11, 13: p + 1 right and p + 1 left grids; every pattern on
  them has squared length 0 mod p; Z (trivial pattern left out) = p^24 * 2^16 (p = 5), 7^40 * 13^8 (p = 7).
  No relation to a_p(f) found (cofactor is 1 mod p on every grid).

## Two readings of mass (`mass_tests.py`)

- Hidden direction (2b): conductors of x + 1/x + y + 1/y = 4 + m^2 for m^2 = 1..12: 15, 120, 231, 24, 195, 840,
  1155, 48, 663, 840, 3135, 15. The loop masses 1-4 are not simpler as a group (m^2 = 3 gives 231; 8 and 12 give
  48 and 15). m^2 = 1 and m^2 = 12 share conductor 15. Reading not supported by this test.
- Tie to the dual (3c), triangular mesh / honeycomb: with plain mass, det(D + m) = (m^2 + 6 - T)(m^4 + 6m^2 + 6 - T),
  T = sum of the six neighbour steps (vertex part and triangle part). With equal cell weights the swap J
  anticommutes with D, so the tied mass gives exactly the same equations. With true cell sizes it does not, and
  the tied mass adds factors 6 + 9m^2/4 - T and 6 + 3m^2/8 + m^4/256 - T: the same kind of equation, only the
  constant moves. No new equation from this reading.

## The library (`meshga.py`, checks in `meshga_check.py`)

Mesh(n, time) for n = 1..5 with optional time directions; multivectors with whole-number parts; Constraint
K = interior + boundary + mass (mass as a number, or as the volume element I); count(con, p) and
count(con, p, q) (modulo a multivector q of norm p: fields counted up to (anything) q); grids and Z.

- Recovers: line c = 3, plane c = 5 (two independent fields per pattern), 4D massless count law (p = 5..13).
- In every dimension 1..5, with or without a time direction: I nabla(X) = +- nabla(1/X) I. The volume element
  carries the mesh constraint to the dual's, with every step reversed.
- Correction: (nabla + m I)^2 is NOT nabla^2 - m^2 on the mesh (true only when steps and reversed steps agree).
  Mass as the volume element gives a new equation; plane: (u + v - 4)^2 - m^2 (u(u-2) + v(v-2)) + m^4 = 0.
- With a time direction and plain mass the plane's equation is u_space - u_time = m^2.
- Withdrawn: counts "modulo q = a + b e12" (3, 3, 11 at p = 5, 13, 17). Multiplying the field by q from the right
  does not commute with the constraint, so that quotient was not a legitimate operation.
- What does hold (n = 2, 3, 4, massless constraint N): right multiplication by the volume element satisfies
  R_I N(X) = -N(1/X) R_I. With mass (either kind) this gives R_I K(X, m) = -K(1/X, -m) R_I: multiplying by I maps a
  solution on the mesh to one on the dual, steps reversed and the sign of the mass flipped. A bivector such as e12
  has no such relation in 3D or 4D. So a "prime multivector" has to be built from 1 and I, and dividing by it mixes
  the mesh with its dual.

## Each prime as a turn (`angles.py`)

Each prime acts on the solutions as one operation, the count is its trace; its eigenvalues give angles.
- Plane (c = 5) and 4D massless: one angle per prime (e.g. plane 77.1, 90.0, 127.1 deg at 5, 7, 11).
- W, Z, Higgs: two angles per prime, all real at every good prime tried (true turns in 4D, eigenvalues of size
  p^(3/2)). The 4D turn does not split into two plane turns with whole-number counts (W, Z: 2 of 9 primes;
  Higgs: 0 of 9), nor into left and right turns that are whole-number counts (0 of 9 for each).
  So it is a genuine 4D turn, not two plane turns put together.
- Angles depend only on M mod p (Z and Higgs agree at p = 11, where 21 = 32 mod 11).

## Test set and references (agreed 2026-12-06)

| # | Test | Reference value | Source |
|---|---|---|---|
| T1 | free fields, any dimension | direct sum over patterns on a small mesh (8^d) | our own brute force |
| T2 | 4D one-loop tadpole on the mesh | Z0 = 0.154933390231060214... (known to ~400 digits; "no closed form known" in 2008) | Capitani, Lattice perturbation theory, hep-lat/0211036; Laporta, arXiv:0803.1007 |
| T3 | 2D Ising free energy | Onsager's exact formula | Onsager, Phys. Rev. 65 (1944) 117 |
| T4 | 2D gauge fields, plaquette | U(1): I1(b)/I0(b); SU(2): I2(b)/I1(b) (exact, any lattice size; check the b convention) | e.g. hep-lat/9806017 |
| T5 | 3D Ising transition | K_c = 0.221654626(5) | Ferrenberg, Xu, Landau, Phys. Rev. E 97 (2018) 043301, arXiv:1806.03558 |
| T6 | electroweak one loop | B0, C0 functions; W loop in Higgs -> two photons, as mesh spacing shrinks | LoopTools (Hahn, hep-ph/9807565); Djouadi, hep-ph/0503172 |

Note: our 4D formula G = (3/pi^2) L(f,2) is a closed form for Z0. Searches found no prior closed form; check further
before claiming it (Laporta 2008 reduces Z0 to a triple elliptic integral).

## Comparison against references (`compare.py`, `references.py`; 24 of 24 pass, under a minute)

- Field count (rank of K, meshga) = fast count, in 1D to 4D, with and without a time direction.
- L-function coefficients read from meshga counts, primes < 200: line (5/p); plane c = 5, a_p = p - 3 - N_p
  (curve of conductor 15); massless plane, p - 3 - N_p = (-4/p); 4D massless, the eta product; W, Z, Higgs agree
  with the earlier count law.
- Values: L-value formulas = averages over patterns on the infinite mesh (Bessel integrals, no primes) to 30 digits,
  for line, plane (c = 4, 5) and 4D (free energy and Z0). Z0 agrees with the published digits.
- 2D Ising: mesh/L-value = Onsager's formula at sinh 2K = 2 and at the transition.
- B0: our formula agrees with published LoopTools output. The bubble on the 4D mesh tends to the continuum
  B0(0; W, H) - B0(0; Z, Z) as the spacing shrinks: difference 4e-5 at spacing^2 = 4^-9, falling about 3.5x per step.
- Not built yet: gauge fields (T4), 3D Ising (T5), electroweak diagrams beyond the bubble.

## Gauge fields in meshga (T4 in compare.py; 32 of 32 checks pass, 90 s)

- A rotor on every edge (U(1): rotors in one plane; SU(2): unit rotors of Cl(3)); face flux = product of the
  rotors around the face; Wilson action beta * (scalar part of face rotor); Metropolis by checkerboard.
- 2D plaquette on a 16 x 16 periodic mesh agrees with the exact I1/I0 (U(1)) and I2/I1 (SU(2)) at beta = 1, 2, 4,
  within 3 standard errors (errors about 0.001).
- GaugeConstraint: the constraint in a fixed background of turns, for counting; equals ga.nabla with turns.
  Quarter turns about two axes (flux through every face), mass 1: patterns 6, 4, 8, 4 at p = 5, 7, 11, 13.
- Open: how the prime-counting method applies to the interacting gauge field (the Monte Carlo is only the check).

## Loop with two propagators from prime counts (T7 in compare.py)

- At zero outside momentum the loop is a difference of tadpoles: B(A, B) = (G(A) - G(B))/(B - A).
- Plane: for every mass tried (c = 5..10) the tadpole is G(c) = q L(E_c twisted by -4, 1)/pi, E_c the curve whose a_p
  are the mesh counts, q = 1/2, 1/2, 1/4, 1/2, 1/4, 1/8 (found by matching, not yet predicted). So the loop with two
  masses comes from prime counts; agrees with the direct sum to 15 digits (c = 5,7; 6,9; 8,10).
- 4D with mass (Higgs, M = 32, L-function of degree 4 with functional equation to 193 bits): the tadpole is not a
  rational combination of L(2)/pi^k (k = 1, 2, 3), L(E_M, 1)/pi, L(E_M twisted by -4, 1)/pi, L(E_M, 2)/pi^2, 1/pi^2.
  Expected reading (not verified): for a degree-4 L-function the s = 2 value is a 2 x 2 determinant of periods, so
  it should match a pair of loops (e.g. the tadpole and the equal-mass loop -dG/dm^2, over two cycles), not one.

## Tilted refinement as a map on solutions (`tilted_refinement.py`) -- negative

lambda = a + b e12 acting on patterns modulo p, (x, y) -> (x^a y^-b, x^b y^a) (a permutation of patterns, since
a^2 + b^2 = p is prime to p - 1). Plane c = 5, both kinds of mass, p = 5..41: the map keeps 0, 4 or 12 solutions,
no pattern, same for lambda and its mirror. Reason: straight refinement works because raising to the power p
respects addition modulo p, (x + 1/x)^p = x^p + x^-p; the tilted map mixes directions and does not. So in this
form a prime multivector cannot act as a refinement of the counts. It can enter only through the number system
(Z[e12] modulo lambda, i.e. whether p splits), or through a constraint that uses the volume element as a number.

## A mass where the counts are prime multivectors (`rotation_mass.py`)

- Tilted refinement as a map on solutions fails at generic mass (above). Looking instead for masses where the plane's
  curve has a quarter-turn symmetry: j(c) = (c^4 - 16c^2 + 16)^3 / (c^2 (c^2 - 16)) equals the quarter-turn value
  only at c^2 = 8 (inside the band) and c^2 = 32, i.e. c = 4 sqrt 2, m^2 = 4 sqrt 2 - 4. No rational mass works.
- At c = 4 sqrt 2, p < 200 with sqrt 2 mod p: a_p = 0 for p = 7 mod 8 (primes that stay prime as multivectors);
  for p = 1 mod 8, a_p = +-2a where p = a^2 + b^2, a odd: a_p = lambda + lambda-bar for the prime multivector
  lambda = a + b e12 (one sign choice). E.g. 41 = 5^2 + 4^2, a_p = 10; 97 = 9^2 + 4^2, a_p = 18.
- So at this mass each prime acts on the solutions as its own prime multivector. Open: the sign rule, primes where
  sqrt 2 does not exist, where sqrt 2 comes from geometrically, and the free energy at this mass.
- Free energy at c = 4 sqrt 2: f = 16 L(E64, 2)/pi^2 = 1.6586644983819140890494961931594832 (agrees to 40 digits),
  E64: y^2 = x^3 - 44x - 112 (conductor 64, the quarter-turn curve twisted by 8). Its L-function is a sum over
  prime multivectors a + b e12. Probably known: the quarter-turn (CM) cases of this family were treated by
  Rodriguez-Villegas (1999); this entry not yet found.

## 4D: no mass with simple counts (`scan4d_masses.py`)

- u1 + u2 + u3 + u4 = M for whole M = 9..80 (primes < 48): the degree-4 count t_p never vanishes, and splits into two
  plane turns at 0 to 4 of 7 to 12 primes (no mass where it always splits).
- M^2 = 1..1599, not a square (primes < 140 with sqrt(M^2) mod p): t_p never vanishes on a class of primes.
- So the 2D phenomenon (a mass where the counts are prime multivectors) does not occur for the 4D scalar equation.
  At M^2 = 32 only the 2D piece E_M of the 4D count is built from prime multivectors; the degree-4 piece is not.
  The scalar equation only sees the four axes, not the 4D mesh's turns; a field with turns in its equation
  (GaugeConstraint) is the place to look next.

## Mass written with the volume element (`volume_mass.py`)

- Plane: (u + v - 4)^2 - m^2 (u(u-2) + v(v-2)) + m^4 = 0 (from meshga, symbolic). At long wavelengths the same as
  plain mass; differs at the mesh scale. At m = 1: (u - 3)(v - 3) = 1/2, the same form as the Wilson-electron row
  (which had c = 2).
- Counts (meshga field count), p = 7..157: patterns = p - a_p(E) - 3 - 4 (5/p), E of conductor 42
  ([1,1,1,-104,101]); (5/p) is the line's character.
- Free energy 1/2 avg log det K = 1.25339511058608726436612443851 (direct sum agrees). No relation with L(E,2)/pi^2,
  log 2, log 3, log of the golden ratio, the line's L(2), or twists of E by -3, -4, 5, -7, +-8, 12, -24, 21, -20.

## Mesh and dual as two fields, mass as the coupling (`dual_mass.py`, meshga DualPair)

- Partner coupling (each cell to its dual partner at the same place, strength g): det K = (u + v - 4 - g^2)^4.
  Exactly the plain massive field with m = g; counts equal the plain plane (p = 5..59). Mass = the tie between
  each cell and its dual partner.
- Neighbour coupling (each cell to the four dual cells of its kind half a diagonal away, strength g):
  16(u + v - 4) = 16 g^2 (2 + u)(2 + v). At g = 1/4 (plain average of the four neighbours): (u - 14)(v - 14) = 128,
  long-distance mass^2 = 4/3, and the curve is y^2 = x^3 - 4x (conductor 64, quarter-turn symmetry): a_p = 0 at
  p = 3 mod 4, counts built from prime multivectors. Same L-function as the plain plane at c = 4 sqrt 2.
  Other strengths (1/3, 3/5, 1, 2, 1/8) give curves without the symmetry; g = 1/2 has it but no long-distance mass.
- Free energy at g = 1/4: avg log((u-14)(v-14) - 128) = 4.11880737038855050155407487986; no relation with the
  conductor-32/64 quarter-turn L(2)/pi^2, log 2, log 3, log(1 + sqrt 2), Catalan/pi.

## Partner coupling in 2 to 5 dimensions (`dual_mass_nd.py`, meshga DualPairN)

- Mesh and dual as two fields, each cell tied to its dual partner (cell times the volume element, same centre)
  with strength g. Counts modulo p equal the plain massive field sum_i sig_i (u_i - 2) = g^2 in every case run:
  n = 2, 3, 4 (g = 1, 2, 3) and n = 5 (g = 1), with and without a time direction; primes up to 37 (2D),
  23 (3D), 11 (4D), 7 (5D). So in every dimension, mass is exactly the tie between the mesh and its dual.
- Consequence: the W, Z and Higgs equations are this coupling at g^2 = 10, 13, 24; the counts and L-functions are
  the same as before, so this reframes the masses but gives no new values.

## Neighbour coupling in 4D (`neighbour_nd.py`, meshga NeighbourPairN)

- Each cell linked to the 16 dual cells of its kind half a diagonal away, averaged (g = 1/16). Reduced equation
  sum_i (u_i - 2) = prod_i (2 + u_i)/256 (field count = reduced count at p = 5, 7). Long-distance mass^2 = 4/3.
- Counts p = 5..61: no quarter-turn pattern. Split into pieces (sums of prod chi(u_i^2 - 4) over the equation), the
  genuinely 4D piece (|S| = 4) is -11, -10, -25, 162, -244, -116, 85, ... at p = 5, 7, 11, 13, 17, 19, 23: not zero at
  primes 3 mod 4. The 2D effect does not carry over at the averaged strength. Other strengths not scanned.

## The DSTA electron on the 4D mesh, neutral and charged (`electron4d.py`, `electron4d_equation.py`)

- Hestenes form, nabla psi I sigma3 = m psi gamma0 with psi even: on the mesh it does NOT square to the plain mass
  equation (counts 61, 169, 1362 against 57, 188, 729 at p = 5, 7, 11). Reason: right multiplication does not
  commute with the mesh derivative, whose interior part steps forward and boundary part backward. The DSTA note's
  layered meshes and partner pairing are its way round this; not reproduced here.
- Whole-multivector form, (nabla + m) psi = 0 (16 parts): uncharged counts equal the plain equation.
- Charged, half a unit of flux through every face of the 1-2 plane (edge turns -1 on alternate rows), signature
  (+,-,-,-): the equation is
      (u0 - u3 - m^2 + 4)^2 = U1 + u2^2 + 6,        U1 = X1 + 1/X1 for the two-site step along direction 1,
  checked against the field count at p = 5, 7, 11 (50, 234, 570). In the flux plane, nabla^2 has eigenvalues lam
  with (lam + 4)^2 = U1 + u2^2 + 6 (symbolic). The plain charged-particle guess has 2 in place of 6; the extra 4
  is the flux acting on the multivector's parts.
- So charge does put the turns into the 4D equation: one step term is squared and one direction is doubled.
  Not yet done: the counts' structure (pieces, L-function) and values.

## Placement of gauge turns and mass, the plane with half flux (2026-12-06, `placement2d.py`)

Field on all cells, K = interior + boundary + mass, turns of +1/-1 on edges, flux -1 through every face,
2 x 2 block, counts over the two-step factors.
- Gauge test (three sets of turns, same flux, p = 5..13): turns in the interior sum only FAIL, in the
  boundary sum only FAIL, in both PASS. Same for scalar and volume-element mass.
- Mesh <-> dual swap (X -> 1/X): same counts, both masses, m = 0, 1.
- Scalar mass m (vertices, grade 0): det K = ((4 + m^2)^2 - 8 - u - v)^4. One equation u + v = c.
  a_p = p - 3 - N_p matches the curve y^2 = x^3 + (c^2/4 - 2) x^2 + x for p up to 59.
  Free energy per site f = average of log(c - u - v):
    m = 0: c = 8,  conductor 24,    f = 24 L(2)/pi^2 (known from before)
    m = 1: c = 17, conductor 4641,  f = (4641/96) L(2)/pi^2   (ratio 1/96 to 15 digits)
    m = 2: c = 56, conductor 10920, f = (10920/256) L(2)/pi^2 (ratio 1/256 to 15 digits)
- Volume-element mass m (faces, grade 2): det K = Q^2 with s = u + v and
  Q = (m^2-1)^2 s^2 - 2 (m^6 - 3 m^4 - 4 m^2 + 8) s + (m^4 - 4 m^2 + 8)^2  (fitted from exact determinants).
  Two values of s, joined by sqrt(m^4 - 8 m^2 + 8). m = 1: one value, s = 25/4, counts match, conductor
  1230, law holds, but f pi^2/(N L(2)) = 0.011002717... is not a simple fraction. m = 2: needs sqrt(-2);
  solutions only at p = 11, 17, 19 (of p up to 37), the primes where -2 is a square.
- J: with a fixed background there is no separate J to place; in a linear model the source is the mass
  term (J = m^2 A on the same cells as A). A J built from the matter field makes the problem non-linear.

## The same placement in 4D (2026-12-06, `placement4d.py`)

All 16 kinds of cell, turns on edges used in both sums, mass on vertices, half flux.
- Gauge test (p = 5, 7; flux in plane 0-1): turns in both sums PASS for every re-gauging tried; interior-only
  and boundary-only FAIL (e.g. 77 against 34 patterns at p = 5). Some re-gaugings do not tell them apart.
- Reduced equations, each equal to the field count at p = 5, 7 (m = 0, 1). U = two-step factor in a flux
  plane, u = one-step factor elsewhere:
    one plane (0-1), all space:  (m^2 + 8 - u2 - u3)^2 = 8 + U0 + U1
    one plane, direction 2 time: (m^2 + u2 - u3 + 4)^2 = 8 + U0 + U1
    two planes (0-1, 2-3):       sqrt(8 + U0 + U1) +- sqrt(8 + U2 + U3) = +-(m^2 + 8)
  So the flux plane enters only through w^2 = 8 + U0 + U1, the plane's own half-flux equation (u + v = w^2 - 8).
- Pieces of the one-plane count, p up to 73: S1 (flux plane alone) is of size p, T (all four directions) of
  size p^1.5, as a weight-3 and a weight-4 object would be. S1 + p (1 + (2/p)) stays within 2p but is not zero
  on the inert primes of any field tried (so not a quarter-turn-type form), and no named L-function was matched.
- Status: placement and equation settled in 4D; the law for the counts is not found (same wall as the
  uncharged massive 4D case: four numbers per prime).

## Right multiplication as a half-step slide; Hestenes' equation on the mesh (2026-12-06, `slides.py`)

Slide S_j: right multiplication by e_j, with the cell moved half a step along j (vertex -> edge ahead,
edge -> vertex at its far end). On a pattern the entries that cross a site carry 1/x_j. Symbolic, 4D, + - - -:
- S_j commutes with nabla (all four directions); S_i S_j = -S_j S_i; S_j^2 = sigma_j / x_j (two slides = one step).
- Hestenes, uncharged, psi even (8 parts): K psi = nabla S(I sigma3) psi - m S(gamma0) psi. I sigma3 = -e23 in the
  library's labels (the spin plane, directions 1 and 2), S(I sigma3)^2 = -1/(x1 x2).
  det K = Q^4 exactly (three numeric points), with
      Q:  sum_i sig_i (u_i - 2) = - m^2 x1 x2 / x0
  = the plain mass equation (correct sign, k0^2 = k^2 + m^2 near x = 1) times a step factor x1 x2 / x0.
- The step factor is the mismatch between where the two sides land: S(I sigma3) moves psi by (e1 + e2)/2,
  S(gamma0) by e0/2. It goes to 1 on a fine mesh but breaks the mesh <-> dual symmetry (x -> 1/x).
- Earlier failure explained: the old run moved an edge back to its own vertex instead of on to the next one.

## Mass term as one trivector; cells labelled by their centres (2026-12-06, `trivector_mass.py`)

Hestenes' equation rewritten: nabla psi = m psi T, T = g0 g1 g2 (T^2 = -1), psi even, 4D, + - - -.
- A. Corner labels (factor x_i per whole step), T as the slide S0 S1 S2: S_T^2 = -1/(x0 x1 x2), and
  det K = (sum sig_i (u_i - 2) + m^2/(x0 x1 x2))^4 (two numeric points). Still a leftover factor.
- B. Centre labels: the value on a cell with directions a carries prod_{j in a} y_j, with y_j the factor per
  half step (x_j = y_j^2). Exact, symbolic:
    nabla = sum_i (y_i - 1/y_i) g_i   (plain left multiplication: interior and boundary sums merge)
    slide S_j = (plain right multiplication by g_j) / y_j
  With the mass term as plain right multiplication by T:
    det K = (sum sig_i (y_i - 1/y_i)^2 + m^2)^4   (two numeric points)
  and sum sig_i (y_i - 1/y_i)^2 = sum sig_i (u_i - 2). So the constraint is the plain mass equation, no
  leftover factor. The equation is k psi = m psi T with the vector k = sum (y_i - 1/y_i) g_i.
- Not done: counts in the y variables (x = y^2 covers only the squares modulo p); the gauge field.

## Counts for the centre-label Hestenes equation (2026-12-06, `trivector_count.py`)

k psi = m psi T, patterns in the half-step factors y_i, m = 1, signature + - - -.
- Field count (8 x 8, even -> odd) = count of sum sig_i (y_i - 1/y_i)^2 = -m^2 at p = 5, 7, 11:
  96, 448, 1248 patterns, 4 fields on each.
- Counts in y, p = 5..29: 96, 448, 1248, 656, 3456, 4960, 9216, 24960 (all multiples of 16). The plain equation
  in whole-step factors x gives 70, 176, 1056, 1593, 3760, 5248, 10208, 21232: different, as x = y^2 reaches
  only the squares.
- With w = y - 1/y the constraint is a quadric, w0^2 - w1^2 - w2^2 - w3^2 = -m^2, and each w carries the weight
  1 + chi(w^2 + 4). Pieces by number of directions carrying chi are in the script's output (p up to 59).
  No law looked for yet.

## Rules in the counts of the centre-label Hestenes equation (2026-12-06, `trivector_law.py`)

N^y = sum over subsets S of the four directions of R_S, R_S = sum over solutions x of the plain equation of
prod_{i in S} chi(x_i) (chi = square/non-square sign mod p; x = y^2). t = time direction, s = a space direction.
m = 1, all primes 7..97 except 13 (exceptions expected at primes dividing 3, 5, 13), e = chi(-1):
- R_s = e R_t, R_ss = e R_ts, R_sss = e R_tss.
- R_tsss = -16 e p.
- R_tss = e p [A3(4 - m^2) + 3 A3(-m^2) + 3 A3(-m^2 - 4) + A3(-m^2 - 8)], A3(K) = sum_a chi(a (a + 4)(a + K)).
- R_ts = p [2 A4(m^2) + A4(m^2 + 4) + A4(m^2 - 4)] - 4, A4(K) = sum_a chi(a (a + 4)(K - a)(K + 4 - a)).
  (A3, A4: elliptic curves, one angle per prime each.)
- No rule for R_() (the plain 4D massive count, the old wall) or R_t (a new piece of the same kind; too large
  to be a single weight-4 form: |R_t| reaches 5.5 p^1.5).
- So N^y = R_() + (1 + 3e) R_t + (terms with rules).

## Mirrored-pair test of the two angles per prime (2026-12-07, `mirrored_pair.py`)

Idea (from STA): Spin(4) = SU(2) x SU(2), and the volume element swaps the two halves like complex conjugation,
so the left and right halves of each prime's 4D turn might be a conjugate pair r +- q sqrt(d), one d for all primes.
Test on W, Z, Higgs (M = 18, 21, 32), 9 good primes each, halves 2 cos((th1 +- th2)/2) scaled by p^(i/4), p^(j/4)
(i, j = 0..6, both orders): conjugate pair at 0 of 9 primes for every mass and every scaling.
Reason (algebra): with equal scaling the sum of the halves squared is p^(3/2)(2 + e/p^3) + 2t, irrational unless
e = -2 p^3; mirrored halves of equal weight need even total weight, and these L-functions have odd weight 3
(eigenvalues of size p^(3/2)). Together with the earlier tests (two plane turns; left x right with whole-number
halves), the SU(2) x SU(2) split does not show in the counts of the scalar 4D massive field.

## 4D massive field: L-value = cross-product of periods (2026-12-07, `periods4d.py`)

The tadpole G(M) = average of 1/(M - u1 - .. - u4) = y0(z)/M, z = 1/M^2, y0 = sum w_n z^n (w_n closed walks).
y0 satisfies an order-4 equation (fitted to the w_n, exact):
  [th^4 - 4z(2th+1)^2(5th^2+5th+2) + 256z^2(th+1)^2(2th+1)(2th+3)] y = 0,  th = z d/dz,
singular at z = 1/64, 1/16 (M^2 = 64, 16: the bad primes). Order 4 = degree of the L-function. Frobenius solutions
at z = 0: y0 (the tadpole), y1, y2, y3 (with log z, log^2 z, log^3 z). Cross-products W_ij = y_i th y_j - y_j th y_i.
- Higgs (M = 32, sign +1): L(2) = -(pi^2/32) W02, to 70 digits. W02 = c0 + W01 log z (no log^2 term), with
  W01 = 1.0366302991575988925..., c0 = 0.024849150899132986512..., log z = -10 log 2.
- W (M = 18) and Z (M = 21), sign -1 so L(2) = 0: L'(2) and L(3) match no combination of the W_ij (split by powers
  of log z, plus log 2, 3, 7 times W01; coefficients up to 2000, 19 digits). Expected to need a different kind of
  quantity (as L'(E,0) in 2D needs a log-type quantity rather than a period).

## 4D massive field: free-energy tests for W, Z (and Higgs as control) (2026-12-07)

- `freeenergy4d.py`: L'(2) against cross-products of the free-energy family F_k (integrals of the y_k) with the
  loop family (y_k, th y_k), groups of 1 to 3, powers pi^-4..4, coefficients up to 3000, 17 digits: no relation for
  Higgs (control, L'(2) = -0.9549), W or Z.
- `freeenergy_lvalues.py`: free energy f(M) against L(4)/pi^4, L(3)/pi^2, L(E_M,3)/pi^2, L(E_M,2)/pi^2, zeta(3)/pi^2
  and logs, groups of 1 to 4 (E_M: the curve u + v = M, conductors 42, 1848, 1785). Higgs at 38 digits: none.
  W, Z at 18 digits: three hits with 4-digit coefficients in groups of 4, which is what chance gives at that
  precision (the W, Z L-values are only good to about 20 digits); not counted.
- Free energy as entropy: D = m^2 + Laplacian (m^2 = M - 8), so det = weighted number of rooted spanning forests
  (each tree weight m^2; matrix-forest theorem). Free energy per site = log of that count per site.

## W, Z with 400,000 coefficients (2026-12-07, `wz_precise.py`)

L-functions good to about 60 digits (functional equation 247 and 246 bits); values in `lvalues_W.json`, `lvalues_Z.json`.
L'(2) and L(3) against groups of up to three of {cross-products y_i th y_j - y_j th y_i split by powers of log z,
W01 log q for q = 2, 3, 5, 7, 11, 13, 17, 29}, times pi^-4..4, coefficients up to 10^5, 38 digits: no relation for
W or Z. The Higgs-shaped formula does not carry over to the sign-minus cases; precision is no longer the limit.

## M = 32 identity: literature and precision (2026-12-07)

- Precision: L(2) + (pi^2/32) W02 = -1.8e-114 at 115 digits (80,000 coefficients, functional equation 365 bits).
- Literature (searches, abstracts only): L-values equal to period combinations are Deligne's conjecture. For one-parameter
  Calabi-Yau threefold families it has been checked numerically (Yang, "Deligne's conjecture and mirror symmetry",
  arXiv:2001.03283; Candelas, de la Ossa, Elmi, van Straten, arXiv:1912.06146, at rank-two attractor points;
  Bonisch, Klemm, Scheidegger, Zagier, arXiv:2203.09426, at conifold points). The 4D hypercubic lattice Green
  function's order-4 equation is a known Calabi-Yau operator (Guttmann, arXiv:1004.1435). No source found that
  states this identity for the 4D lattice family. So: likely a new instance of a known phenomenon, not a new phenomenon.

## Mass as a limit of ratios on the 4D mesh (2026-12-12, `mass_limit4d.py`)

Free massive field, constraint u1 + u2 + u3 + u4 = M. Along one axis it reduces to y + 1/y = M - 6, larger root x.

A1. Mesh response along an axis, G(r) = int e^{-Mt} I_r(2t) I_0(2t)^3 dt. At M = 32 (x = 13 + 2 sqrt 42 = 25.9615):

| r | 16 | 32 | 64 | 128 | 256 |
|---|---|---|---|---|---|
| G(r)/G(r+1) | 28.847 | 27.433 | 26.619 | 26.276 | 26.116 |
| r (ratio/x - 1) | 1.78 | 1.81 | 1.62 | 1.55 | 1.52 |

The ratios converge to x; the last row approaches 3/2 (the 4D spreading factor r^{-3/2}). Coarse quadrature
breakpoints gave a wrong value at r = 64; fixed with breakpoints every 0.5 up to t = 60. M = 18 the same (x = 11.916).

A2. Counts of y + 1/y = M - 6 modulo p (primes to 20000) repeat with period q = 168 (M = 32) and 140 (M = 18).
The L-function built from the counts gives L(1) = 1.00501288551789 (M = 32), 0.837679281258859 (M = 18), and
L(1) sqrt(q) / (2 log x) = 2 exactly in both (15 digits): mass log x = sqrt(q) L(1) / 4.
The whole number 2 is the class number of Q(sqrt 42) and Q(sqrt 35) (reference only; it came out of the counts).

## Loop family at M = 16, 32, 64 (2026-12-12, `mass_family.py`)

Fix: the search capped the exponent of 2 in the conductor at 4 minus the degree of the factor at 2. The prime 2 is
not bound by that (M = 32 has 1 - 2T with 2^4). With the cap lifted, the search finds M = 32 from scratch.

| M | conductor | sign | factor at 2 | functional eq. | r = L(2) / (pi^2 W02) |
|---|---|---|---|---|---|
| 16 | 720 = 2^4 3^2 5 | + | 1 - 2T | 195 bits | -1/64 |
| 32 | 5040 = 2^4 3^2 5 7 | + | 1 - 2T | 193 bits | -1/32 |
| 64 | 85680 = 2^4 3^2 5 7 17 | + | 1 - 2T | 189 bits | -3/128 |

r is an exact fraction to 30 digits at all three. The guess r = -M/1024 fails at M = 64 (predicted -1/16).

## Counting levers for STA gauge fields (2026-12-12, plan)

For fixed A the equation is linear in psi, so the cost is in A, about p^(edges).
1. Count psi by row-reduction: p^(free directions). 2. Gauge: only fluxes matter. 3. Torus of N steps with
p ≡ 1 mod N: N-th roots of unity exist mod p; constant flux splits K into N^4 blocks of 8 x 8.
4. Gauge wave of order d mod p links step factors into rings of length d. 5. Hypercube symmetry (384) and shifts.
6. Charge order by order (count with e^2 = 0, e^3 = 0, ...): each order about one loop. Untested idea.
- M = 128: conductor 4173840 = 2^4 3^2 5 11 17 31, factor at 2 is 1 - 2T, sign -1, functional equation 190 bits
  (400000 coefficients). L(2) = 0, so it is outside the L(2) identity, like M = 18, 21.

## Gauge field: 4D charged field, half flux in one plane, m = 1 (2026-12-12, `gauge_lfunction.py`)

- Count T = sum_r A(r) A(f(r)), f(r) = (c - r)^2 - 8, c = m^2 + 8: the massive-field sum (f(r) = M - r) with the
  flux polynomial x^2 - 8 inserted. Matches the field count (placement4d) at p = 5, 7, 11, 13. Fields of size up to
  5^9, 7^7, 11^6, 13^5 in seconds.
- With a(s) = -1 - A(s): T = q + P1 + P2 + P3; P1 = -q - 1 exactly; P2 = -q - 1 + Y, Y = sum chi(s + 8) a(s).
- Y at p = 5: recurrence of order 4, factor (1 - 25T^2)(1 + 2T + 25T^2).
- T, P3, P3 over generic r: no short recurrence and no symmetric (weight 3) factor up to degree 2(K - 2), even with
  corrections n1 + n2 (-1)^k + n3 q + n4 (-q)^k + nY Y (|n| <= 4), at p = 5, 11, 13. One fit at p = 7 (degree 8),
  likely a bad prime (7 | 161 = f(-4)). Trial-and-error fitting dropped.
- Next: redo the derivation of the massive-field correction formula with x^2 - 8 in place of x.

## Two-loop count: an electron loop with one photon across it (2026-12-13, `two_loop_count.py`)

Numbers below are for the right sign of the mass (redone the same day; see the consistency section).

- Set-up: 4D mesh, one time direction (+, -, -, -). X and X' are the step factors of the two electron lines.
  Electron line: u0 - u1 - u2 - u3 + 4 = -m^2 (m^2 = 1), at X and at X'. Photon line: u0 - u1 - u2 - u3 + 4 = 0
  at X/X'. T_p = number of (X, X') modulo p satisfying all three; N_E, N_Ph = the counts for one line alone.
- N_E = 70, 176, 1056, 1593, 3760, 5248 and N_Ph = 36, 188, 892, 1524, 3732, 5660 at p = 5, 7, 11, 13, 17, 19.
- T_p = 1090, 4180, 107872, 203441, 834532, 1520596, 4624932, 15809596, 22009276, 58253292, 90682528, 120040384
  at p = 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43. Two routes agree for p up to 13.
- Modulo p the count is the diagram drawn on the mesh of p - 1 sites per side, each line cut off at p steps:
  T_p = N_E^2 N_Ph - sum over sites c != 0 of g_E(c) g_E(-c) g_Ph(c), g(c) = paths of fewer than p steps from 0
  to c, a path of j steps counting 1/M'^j (M' = 5 for the electron, 4 for the photon). Holds at every prime 7 to 31
  (p = 5 divides M').
- T_p (p - 1)^4 / (N_E^2 N_Ph) = 1.58, 0.93, 1.08, 1.09, 1.037 at p = 5, 7, 11, 13, 17 and 1.004 at p = 43.
- The diagram by Feynman's rules (continuum), with the geometric product: the two meeting points give the scalar
  part of sum_a a (k + m) a (k' + m) = 4 m^2 - 2 k.k' = 2 m^2 - E - E' + Ph, with E = k^2 - m^2, E' = k'^2 - m^2,
  Ph = (k - k')^2 (checked with meshga's product). So
      diagram = 2 m^2 [three lines together] - 2 [electron loop][photon loop] + [electron loop]^2,
  up to an overall constant. On the mesh the photon's k comes from X/X' and is not k - k'; the mesh's own meeting
  point enters there.
- Not done: a direct sum to compare a value with (`qed_e2.py` has one for another form of the electron).
- Literature (three searches): counts modulo p for the polynomials of continuum phi^4 diagrams are known, and
  modular forms appear (Brown and Schnetz). Nothing found for QED diagrams or for diagrams on a mesh.

## The one-line counts of the two-loop diagram, split (2026-12-13, `one_line_counts.py`)

Changing the sign of the step factor along time turns each line's equation into u1 + u2 + u3 + u4 = M: photon
M = 4, electron (m^2 = 1) M = 5.

- Photon line. N_p = p^3 - 4 p^2 + 4 p - 7 - a_p(g) - 4 chi(p) p at every prime 5 to 59. g is the weight-4 form of
  level 12 (q + 3q^3 - 18q^5 + 8q^7 + 9q^9 + 36q^11 - 10q^13 ...); chi(p) = +1 or -1 as x^2 + 1 = 0 has or has not
  a solution modulo p. Counts over p, p^2, p^3, p^4 fit the factor (1 - a_p T + p^3 T^2)(1 - chi(p) p T) at
  p = 5, 7, 11, 13. Two numbers per prime: M = 4 is the second special value of the family (M^2 = 16); the first
  is the Euclidean M = 8, with the form of level 6.
- A value. The photon line's closed loop, the average over all waves of 1/(4 + u0 - u1 - u2 - u3) with the waves
  that satisfy the equation passed on one side: real part 0.28403574251834516734 = (3/pi^2) L(g, 2) (difference
  3e-25 at 30 digits). Imaginary part -0.17867832160721513197 (minus pi times the density of waves on the
  equation): not matched by L(g,1)/pi, L(g,3)/pi^3 or the twists by -3, 8, -8, 12 at s = 1, 2, 3 (quick tries).
- Electron line. Four numbers per prime, by the law of `wzh_lfunction.py`:
  N_q = q^3 - 4 q^2 + 4 q - 7 - t_q - 3 q a_q(E_5), E_5 the plane curve u + v = 5. Good primes: not 2, 3, 5, 13.
  (p, t_p, e_p, a_p(E_5)) = (7, -8, -210, 0), (11, -40, 1078, -4), (17, -44, 7174, 2), (19, 8, 10982, 4),
  (23, -72, -2162, 0), (29, 76, 26158, -2), (31, 144, 4030, 0), (37, 204, 2590, -10), (41, 180, 1558, 10),
  (43, -112, 66134, 4). All four roots have size p^(3/2); law = direct count for p up to 31; the counts over p^3
  fit at p = 7, 11, 17, 19.
  Whole L-function (`mass_family.build(5)`): factors from counts at 3 ([1, 0, -9]) and 13
  ([1, -51, 2691, -28561]); the search at 2 and 5 found nothing (best functional equation 12 bits). Not found.
  (The first run, with the wrong sign, was M = 3: conductor 1155, sign +1, 191 bits. Not the electron.)
- Literature (one search, on the 4D lattice sums at their special values): nothing found on the level-12 value.

## The two-loop count with the one-line pieces taken away (2026-12-13, `two_loop_split.py`)

- Leftover, defined without fitting: regard T_p as a function of the three constants of the three lines and take
  away every part that depends on only one or two of them (counts with fewer lines). What remains depends on all
  three lines at once. T_p by the new route (a convolution over p^3 entries) equals `two_loop_count.py` for p up
  to 43; primes 7 to 199 except 13 used below.
- Whole count: leftover = 10.3 p^3 + a part of size p^2.5 x (rms 8.5 on the first half of the primes, 11.2 on
  the second, largest 26).
- The part the diagram's integrand can see (each point of the cubic u^2 + u'^2 + w^2 - u u' w = 4 counted once,
  i.e. unchanged when X and X' are both inverted in one direction): leftover = 3.85 p^3 + a part of size
  p^2.5 x (rms 2.9 and 4.6, largest 10).
- One-line numbers explain a little of it: p^2 a_p(E_5) enters with coefficient -5.5 (whole) and -2.8 (counted
  once) in a fit over the primes 11 to 109, lowering the rms from 9.2 to 7.4 and from 3.9 to 2.75. This is the
  plane part of the slices below (six families of photon waves along an axis, each about p waves, each with
  -(p - 1) a_p(E_5)). p t_p and p a_p(g) add nothing.
- One L-function with two numbers per prime allows at most 2 p^2.5. So the leftover holds many numbers per prime.
  Its factor at each prime cannot be found by counting over p, p^2, ... alone.
- Not done: the remaining symmetries (swap of the two electron lines, permutations of the space directions).

## The two-loop count cut into slices at fixed photon wave (2026-12-13, `two_loop_slices.py`)

T_p = sum over photon waves Z of n(Z), n(Z) = number of electron waves X with X and X/Z both allowed: the electron
in one fixed wave of A, to second order in e. Checked: the slices add up to T_p at p = 7, 11, 13.

- Photon along one space direction, Z = (z, z, 1, 1) (on the photon's equation for every z). The difference of
  the two electron equations factors, (x0 - x1)(x0 x1 + z) = 0, so the slice is two parts minus an overlap
  (checked for every z at p = 7 to 19):
    plane part  x1 = x0: x0 free and u2 + u3 = 5, the plane with mass m^2 = 1 (curve E_5), the same for every z;
    3D part     x0 x1 = -z: L (s + 1/s) + u2 + u3 = 5, L = y + 1/y, y^2 = z, s = x0/y: a 3D mesh equation whose
                step along the photon is weakened by L (L = 2 cos(half the photon's angle per step)).
  At z = -1 (photon wave of period 2), L = 0 and the slice is the plane curve alone: n = 2 (p - 2) x plane count.
- The 3D part follows a small rule. Over q = p^k elements, count = q^2 + N q + 5 + (k-th powers of four numbers of
  size p, in pairs r, p^2/r), N a small whole number depending on the parity of k. Two counts fix the four
  numbers; the others agree exactly, for every z: p = 7 (counts to p^7; 4 of 4 slices), 11 (to p^6; 8 of 8),
  17 and 19 (to p^5; 14 of 14, 16 of 16). Of the four numbers, 0, 2 or 4 are not +-p, depending on p and z
  (p = 19: two in every slice).
- General photon waves (no step factor equal to 1): n(Z) = p^2 - 4 p + a part that varies from wave to wave by
  about 1.2 to 1.45 p (p = 17, 23, 31); 99% of the waves lie within 4 p of the mean. How many numbers per prime
  that is has not been pinned down (counts over p^k for a general slice cost q^2).
- So the "many numbers per prime" of the three-line count is, along the axes exactly and elsewhere by size, a
  family of small rules, one for each photon wave. Not done: how the rule changes with z (the family), a general
  slice exactly, and the split by the remaining symmetries.

## The family of slices along an axis (2026-12-13, `slice_family.py`)

The 3D part of an axis slice depends on the photon's step factor z only through l = z + 2 + 1/z (= L^2;
l = (2 cos(half the photon's angle per step))^2):  S_l: x0 + l/x0 + u2 + u3 = 5.

- One rule for the family. Over q = p^k elements, count = q^2 + (-3 + c1^k) q + 5 + (k-th powers of four numbers
  of size p), c1 = chi(25 - 4l). The four numbers come from four counts with no assumption and the later counts
  agree (p = 7 to p^7, 11 to p^6, 13, 17, 19, 23 to p^5), for every l except l = 1/4, 25/4, 81/4, where it fails
  at every prime. (z = 4 is l = 25/4. In L these are 2L = 1, 5, 9: where the constant 5 meets the 3D mesh's
  special values 2L + 4, 2L, 2L - 4 ... up to signs.)
- Two signs fix the shape, c1 = chi(25 - 4l) and c2 = chi((4l - 1)(4l - 81)); primes 7 to 59, every l, 375 cases,
  no exception:
    c1 c2 = -1 (205 cases):   p, -p and one pair r, p^2/r;
    c1 = c2 = +1 (76):        products of two pairs with sums a1, a2, both whole numbers;
    c1 = c2 = -1 (94):        the same with a1, a2 whole numbers times sqrt 2.
  The product of the four is c1 c2 p^4. So each slice carries two square roots, sqrt(25 - 4l) and
  sqrt((4l - 1)(4l - 81)), and at each prime the p-th power either keeps or swaps each of them.
  Example, z = 2 (l = 9/2): p = 11: sqrt 2 x (4, 2); 13: sqrt 2 x (4, -2); 19: pair with sum -26; 23: sqrt 2 x (4, 0);
  29: pair 10; 31: whole (8, 0); 37: pair -22; 41: pair 46; 43: pair -10.
- Special waves. l = 0 (z = -1): the plane curve alone. l = 1 (z^3 = 1, the 3D mesh with equal steps) and
  l = 9/4: a1 = +-a2 at every prime tested, so one number where the others have two (search over l = n/d,
  |n| <= 40, d <= 8). l = 9/4 was not expected.
- Exact solutions in fractions (checked in fractions):
    plane part: X = (t, t, 2, 2), X' = (t/z, t/z, 2, 2), Z = (z, z, 1, 1) for any fractions t, z
      (2 + 1/2 = 5/2, twice: 5 = 4 + m^2);
    3D part, through plane curves u2 + u3 = c whose L-function vanishes at s = 1 (`plane_families.py`;
      c = 10, 18): z = 4: X = (2, -2, -3/4, 12) and X = (10, -2/5, -4/5, 20). Each such curve gives infinitely
      many by its combining rule.
- Not done: which curve gives a1, a2 (they behave like one curve over the numbers with the two square roots);
  the whole L-function of one slice; general photon waves; what l = 9/4 is.

## The plane with mass: a zero at s = 1 against exact fraction waves (2026-12-13, `plane_families.py`)

- Plane, X + 1/X + Y + 1/Y = c (c = 4 + m^2), c = 5 to 24. L(1) = 0 at c = 10, 11, 13, 15, 17, 18, 19, 21; waves
  with fraction step factors (search up to 60) at exactly those c except 19 (none found yet), e.g. c = 13:
  X = 5/2, Y = 10. L(1) not 0 at the other c: no fraction waves found, except c = 5, which has exactly four
  (X, Y each 2 or 1/2).
- c = 13: the curve's rule for combining points turns one exact wave into more: (1/10, 2/5), (35/528, -165/112),
  (156818/1347965, 924169/228730), ... each obeys the equation exactly. So a zero at s = 1 goes with an infinite
  family of exact waves, and s = 2 gives the free energy: different s read different facts about one equation.
- The line, for comparison (worked by hand in the session): x + 1/x = 3; the sum over whole-number solutions of
  1/Q^s, Q = a^2 - 3ab + b^2 kept along a solution, is zeta(s) L(s); at s = 1 the number of solutions with Q up
  to N is N x mass / sqrt 5 (431 at N = 1000, against 430.4).

## The line read as a gas: the L-function as a partition function (2026-12-18, `line_gas.py`)

- The wire V(k+1) = 3V(k) - V(k-1) keeps Q = a^2 - 3ab + b^2. A whole-number solution with Q > 0 crosses zero
  once; by the two values either side, -c and b (c >= 0, b >= 1), Q = c^2 + 3cb + b^2, each solution once.
- State = one such solution; energy = log Q; s = inverse temperature. The number of states at each Q, counted
  directly, equals the number of ways to make log Q from particles fixed by the solutions of x + 1/x = 3 modulo
  p (two solutions: two kinds of energy log p; none: one kind of energy 2 log p; one, at p = 5: one kind), for
  every Q up to 4000. Examples: Q = 11: 2 states; 121: 3; 7: 0; 49: 1; 5: 1; 25: 1.
- So the partition function is zeta(s) L(s): sum over states of 1/Q^s = 1.161671 at s = 2 and 1.027548 at s = 3,
  both equal to zeta(s) L(s) to the digits shown (states with Q up to 2,000,000).
- States with Q up to N: 44, 431, 1717 at N = 100, 1000, 4000, against N x mass / sqrt 5 = 43.0, 430.4, 1721.6
  (mass = log 2.618 = 0.9624). The sum is finite for s > 1 and infinite at s = 1: a hottest temperature.
- Not done: the same reading for the plane and 4D models (the numbers at a prime carry signs there; the states
  are not identified).

## Are the two-loop equations the mesh's own? (2026-12-13, `consistency.py`)

- Sign of the mass: `two_loop_count.py` and `one_line_counts.py` at first put the electron on
  sum sig (u - 2) = +m^2 (counts 57, 188, 729 at p = 5, 7, 11); both now use -m^2. Energy^2 = mass^2 + momentum^2 needs -m^2 (counts 70, 176, 1056; M = 5 in
  u1 + u2 + u3 + u4 = M, not M = 3). With +m^2 a wave at rest grows or decays in time. So the first electron-line
  L-function (conductor 1155) and the first three-line leftover were for the wrong sign. The photon line is not affected.
- Photon from the DSTA paper (F on faces, interior sum 0 on volumes, boundary sum 0 on edges): the patterns with a
  nonzero F are exactly the solutions of the plain equation with c = 0 (36, 188, 892), two independent F on each
  and six on the constant pattern. So the photon line is the mesh's own.
- Electron: the DSTA paper puts psi on the mesh and on its dual in the spin plane and ties each cell to its
  partner at the same place. The repo has three other forms (corner labels, slides, centre labels) and none is
  this one. Not reproduced yet.
- Meeting point: the DSTA paper leaves e A psi open. In the repo the gauge test passes for the 16-part field with
  turns on edges; it has not been run for psi even. A current J built from psi is nowhere.

## Free field on meshes of 2 to 5 dimensions: n numbers per prime (2026-12-18, `free_ladder.py`)

- Equation: u_1 + ... + u_n = M, u_i = X_i + 1/X_i, M = 2n + m^2 (the second difference on every kind of cell,
  `ga.py`). Limit checked: the uniform wave solves it at M = 2n. n = 4 is spacetime; n = 5 is the mesh whose 32
  kinds of cell match the basis k-vectors of the conformal algebra.
- Method: c(u) = number of X with X + 1/X = u over a field of q = p^k elements; a Fourier transform over u turns
  the n-fold sum into an n-th power, which splits by size into the pieces of the meshes of n, n - 2, n - 4, ...
  dimensions. The whole count for all M takes one transform, so fields up to 11^6 elements take seconds.
- Checks: the pieces rebuild the direct count N_p(M) in 92 of 92 cases (p = 5, 7, 11; n = 2..5; every M). For
  n = 4, M = 32 the first number is 24 at p = 11 and -92 at p = 13, as recorded for `wzh_lfunction.py`.
- Result: the new piece in n dimensions consists of exactly n numbers per prime, each of size p^((n-1)/2). Cases
  that pass with n numbers (whole coefficients, right sizes, next count predicted): n = 2: 74 of 74; n = 3: 48
  of 48; n = 4: 16 of 16; n = 5: 6 of 6. With n - 1 numbers no case passes. A case is one prime and one M
  modulo p, leaving out the special values M = 2n, 2n - 4, ..., -2n.
- Examples at m^2 = 1: n = 4, p = 7: x^4 + 8x^3 - 210x^2 + 2744x + 117649 = 0; n = 5, p = 11:
  x^5 + 41x^4 - 19602x^3 - 2371842x^2 + 72634001x + 25937424601 = 0.
- Not done: the conductor and the functional equation in 5D; any gauge turn in this method.

## The conjecture, and the conductor as a record of transitions (2026-12-18, `python3 -m route build`)

- The user's picture: a periodic table of physical systems from L-function phase diagrams ("periodic table
  meets standard model"). The parts of the conjecture and their state are in the README.
- Conductor part, measured in the knowledge base: for a curve of a family at parameter t, the primes of the
  conductor are the primes dividing a factor of the family's discriminant at t, which are the primes at which t
  meets a special value. Square family (special values -4, 0, 4) at E = 5: distances 9, 5, 1, primes 3 and 5,
  conductor 15. The counts of curves that pass are in `kb/INDEX.md`, written by the build.
- The earlier 4D counts agree with it: for u1 + u2 + u3 + u4 = M the good primes were those not dividing
  2M(M^2 - 16)(M^2 - 64), and the special values of that family are M = 0, +-4, +-8.
- Group part (Claude's guess, untested): in 4D the gauge group appears in the group of the L-function.

## The geometry of the system against the features of the card (2026-12-19, read from `mining/cards.json`)

The system is u1 + u2 + ... + un = M with u_i = X_i + 1/X_i, on a mesh of n directions. Each geometric feature
fixes one feature of the card. The rows are read from the deck after the round of 18 December (folders
`crystals-3d`, `electroweak-vacuum`, `cga-5d`, `cga-5d-2`, `nuclear`, `gravity`). The mining rows are not reviewed.

| Geometry | What it fixes on the card | Measured |
|---|---|---|
| the dimension n | n numbers per prime, each of size p^((n-1)/2) | n = 2, 3, 4, 5, 6, 8 |
| n odd or even | the group is orthogonal for odd n and symplectic for even n | 3D, 5D against 2D, 4D, 8D |
| the same parity | a zero at the centre occurs only for even n | 2D: 83 of 169 with a zero. 4D: sign − at 20 of 49. 5D: sign + and no zero at 32 of 32. 3D is not determined. |
| the corners, where every X_i = ±1 | the special values M = 2(n − 2k); the number of corners at each is the number of basis k-vectors, C(n, k) | every n |
| the distance from M to those values | the bad primes are the primes dividing M − 2(n − 2k) | 94 of 94 in 3D, 38 of 38 in 4D |
| M at the top corner, M = 2n | the card has n − 1 numbers for odd n and n − 2 for even n, and its bad primes are exactly the primes up to n | n = 3, 4, 5, 6, 8: 5 of 5, with conductors 24, 6, 120, 1440, 10080 |
| a curved mesh with a symmetry group | a level in a number field of degree d gives 2d numbers per prime | d = 1, 2 (178 of 178 counts), 3 (27 of 27) |
| a pair of particles, 2n directions | the piece with 2n − 2k active directions enters C(2n, k) − C(2n, k−1) times | n = 4: 1, 7, 20, 28, 14; 1240 of 1240 counts |

- The top-corner row was read on 19 December from the five cards 24.3.h.a, 6.4.a.a, the 5D card at M = 10, and
  the 6D and 8D edge cards of the nuclear folder. The rule on the bad primes follows from the row above it, since
  the distances from M = 2n to the other special values are 4, 8, ..., 4n.
- The LMFDB sorts L-functions by degree, size, conductor, sign and group. Each of these has a geometric reading in
  the table: dimension, dimension, distance to a corner, parity, parity.

## The special values of a net as the special elements of a group (2026-12-19, by hand)

- An element U of SU(2) has eigenvalues X and 1/X, so its trace is u = X + 1/X, the same u as a step on the mesh.
  The corners X = ±1 are U = ±1, the centre of SU(2): the two elements that commute with every other. The free
  field on the mesh of n directions, u1 + ... + un = M, is a sum of n traces of SU(2).
- An element of SU(3) has eigenvalues X, Y and 1/(XY). Then
  tr U + tr U^-1 = X + 1/X + Y + 1/Y + XY + 1/(XY), which is the equation of the triangular net. Its critical points
  on the diagonal elements are six, and their values are the special values of the triangular family in the
  knowledge base (−3, −2, 6):

  | Element | Value | Points |
  |---|---|---|
  | U = 1 | 6 | 1 |
  | U = ω and ω², with ω³ = 1: the rest of the centre | −3 | 2 |
  | eigenvalues 1, −1, −1 in any order | −2 | 3 |

  The fibre at each of these values has that many nodes. The fibre at infinity has 6, and 1 + 2 + 3 + 6 = 12.
- At the value 6 the two numbers of the card are lost. The node at U = 1 has tangent directions a² + ab + b² = 0,
  which exist modulo p when −3 is a square, so what is left is the character of Q(√−3), the field of ω. For the
  square net the same step gives a² + b² = 0 and the character of Q(i).
- The constant wave multiplies every edge of direction i by one element g_i. A face changes by
  g1 g2 g1^-1 g2^-1, so the constant wave costs nothing when that product is 1. On the circle every element
  commutes with every other, which gives a continuous family of constant waves and m = 0. In SU(3) only 1, ω and
  ω² commute with every element. Of its 8 directions, 2 commute with each other (the diagonal ones, which carry
  the triangular net) and 6 do not.
- Claude's guess for the mass gap in this language: m = 0 means that M sits at the top special value, where the
  card has lost numbers, and that needs a symmetry holding it there. The photon has one and SU(3) has none. Not
  tested.

## The first level of a group as a mesh, as the mesh is refined (2026-12-19, `group_gap.py`)

The mesh {N,3} has three faces of N sides at each vertex and rotation group PSL(2, Z/N); N = 3, 4, 5 are the
tetrahedron, cube and dodecahedron. The circle of N points has the commutative group Z/N. The first nonzero level
of the mesh Laplacian is the smallest cost of a wave that is not constant.

| N | Group order | Vertices | First level, mesh {N,3} | First level, circle of N points |
|---|---|---|---|---|
| 3 | 12 | 4 | 4.0000 | 3.0000 |
| 4 | 24 | 8 | 2.0000 | 2.0000 |
| 5 | 60 | 20 | 0.7639 | 1.3820 |
| 7 | 168 | 56 | 0.5858 | 0.7530 |
| 11 | 660 | 220 | 0.3820 | 0.3175 |
| 13 | 1092 | 364 | 0.3249 | 0.2291 |
| 17 | 2448 | 816 | 0.2907 | 0.1351 |
| 23 | 6072 | 2024 | 0.2067 | 0.0742 |
| 29 | 12180 | 4060 | 0.1822 | 0.0468 |
| 37 | 25308 | 8436 | 0.1708 | 0.0288 |
| 43 | 39732 | 13244 | 0.1662 | 0.0213 |
| 53 | 74412 | 24804 | 0.1744 | 0.0140 |

- The circle's first level is 2 − 2 cos(2π/N), which falls to 0 like 39.5/N². The first level of the mesh with the
  non-commutative group stays above 0.16 at 12 of 12 values of N, and from N = 29 on it lies within 0.011 of
  3 − 2√2 = 0.1716, the largest value possible in the limit for a mesh with three edges at a vertex.
- The values at N = 3, 4, 5 are 4, 2 and 3 − √5, and at N = 7 the value is 2 − √2, as in `mining/gravity`.
- A lower bound that holds for every N is a known theorem for these meshes. Its proof uses the size 2√p of
  Kloosterman sums, which is the size column of a card. This is a gap that survives refinement for one copy of the
  group. The step from one copy to a field on the 4D mesh is open.

## The constants of one-loop perturbation theory on the 4D mesh (2026-12-19, `lattice_constants.py`)

With k_i² = 2 − 2 cos(k_i) = 2 − u_i and averages over the four angles: Z0 = ⟨1/k²⟩, Z1 = ¼⟨k1² k2²/k²⟩, and F0 is
the constant beside the logarithm in ⟨1/(k² + m²)²⟩ = (−ln m² − γ + F0)/16π² as m → 0.

- Computed to 30 digits: Z0 = 0.154933390231060214084837208107, Z1 = 0.107781313539874001343391550284,
  F0 = 4.36922523387475871800217674767. They agree with the published decimals to every published digit.
- Z0 = 3 L(6.4.a.a, 2)/π², with difference 7 × 10^-46. This is the band-edge value of `mining/nuclear`.
- Z1 and F0: no whole-number relation with L(1), L(2), L(3), L(4) of 6.4.a.a, their reciprocals, powers of π,
  log 2, log 3 and ζ(3), in 9 searches (6 for Z1, 3 for F0) with coefficients up to 10^4.
- By hand, and checked to 12 digits with ⟨ln k²⟩ = 1.99970764452 and ⟨k² ln k²⟩ = 17.1711642061:
  12 Z1 = 1 − 2⟨ln k²⟩ + ¼⟨k² ln k²⟩. So Z1 is made of averages of a logarithm. On the square net at
  t = 2 the average of the logarithm is the slope of the card 24.a at s = 0, so the next search is against the
  slope of 6.4.a.a at s = 0 and at s = −1. Not run yet.
- ⟨k1² k2²/(k²)²⟩ = Z0/3, found on the way (40 digits).

## Averages of a logarithm on the mesh against the slopes of the cards (2026-12-19, `lattice_slopes.py`)

⟨ln k²⟩ is the average of the logarithm of the mesh operator at its top special value, M = 2n. It is the growth
rate of the number of spanning trees of the mesh, per vertex. All numbers are computed to 60 digits, and a relation
is searched with whole coefficients up to 2000.

| Quantity | Value | Result |
|---|---|---|
| control: ⟨ln(8 − u1 − u2)⟩ on the square net | 2.0456962682140148891… | = 4 L'(24.a, 0), to 60 digits |
| ⟨ln k²⟩ on the 3D mesh | 1.673389302970196732283… | = 2 L'(24.3.h.a, 0), to 60 digits |
| ⟨ln k²⟩ on the 4D mesh | 1.999707644517312559687… | = 12 L'(6.4.a.a, 0) + (14/3) ζ(3)/π², difference 3 × 10^-61 |
| ⟨k² ln k²⟩ on the 4D mesh | 17.17116420605245254198… | no relation in 4 searches (3, 6, 8 and 11 numbers) |
| ⟨k² ln k²⟩ on the 3D mesh | 11.29938598971896392947… | no relation in 2 searches |
| Z1 | 0.107781313539874001343… | no relation in 4 further searches |
| F0 | 4.369225233874758718002… | no relation in 4 further searches |

- The 4D relation was found in a set of 8 numbers and again in a set of 11, with only these two coefficients
  different from zero. The sets held 1, log 2, log 3, the slopes of 6.4.a.a at s = 0, −1, −2, the slopes of 24.a
  at s = 0, −1, ζ(3)/π², Z0 and 1/π².
- With it, Z1 = 1/12 − 2 L'(6.4.a.a, 0) − (7/9) ζ(3)/π² + ⟨k² ln k²⟩/48. One unknown average is left in Z1.
- Literature, two searches: the 3D value is known (arXiv 1207.2815 gives closed forms for the spanning tree
  constants of the 2D and 3D lattices). For 4D, a formula of the same shape is known for the product polynomial
  (x + 1/x)(y + 1/y)(z + 1/z)(w + 1/w) − 16, as 8 L'(f, 0) − 28 ζ'(−2) (arXiv 1305.2143). The sum polynomial of the
  mesh was not found.

## Partner numbers: the product relation for Z1 and the closed form of F0 (2026-12-19, `partner_test.py`)

A curve has two loops and two kinds of integral over each: the periods K, K′ and their partners E, E′, tied by
K E′ + K′ E − K K′ = π/2. The test asks whether Z1 and F0 are partner numbers of the card 6.4.a.a. The twin of a
quantity on the mesh is the same integral with one direction taken along the decaying solution (K0 in place of I0).
All numbers are computed to 70 digits, and relations are searched with whole coefficients up to 10^4.

| Stage | Result |
|---|---|
| square net, t = 5 | φ(0,0) = a = (2/5π) K and φ(1,1) = b = (17K − 25E)/20π. The twins are a′ = K′/5 and b′ = (8K′ − 25E′ + 25)/40. The search finds 8(a b′ + a′ b) = 5a − 1, which is the relation of K and E in mesh form. |
| 3D mesh, M = 6 | φ(1,1,0) = (5/12) φ(0,0,0) − 1/(8π² φ(0,0,0)), difference 1 × 10^-70. The partner is the reciprocal of the value, so 3D has no new number. |
| 4D mesh, M = 8, the twin | P1 = ∫ e^(−8t) I0(2t)³ K0(2t) dt = 0.277029894488341885308387555316 = (5/4) L(6.4.a.a, 1), difference 0 at 70 digits. Its rate of change in M obeys 96 P1′ + 4 P1 + 1 = 0 (4 × 10^-71). |
| 4D mesh, M = 8, Z1 | P1 (12 Z1 − 3 + 4/π²) − Z0 (1536 P1″ − 16 P1 − 4) = −1/π², residue 7 × 10^-70, found in a list of 10 numbers. P1″ = 0.00440076421789593425949383183791. |
| F0 | F0 = γ + 4 ln 2 + (2π²/3) Z0 = γ + 4 ln 2 + 2 L(6.4.a.a, 2), residue 5 × 10^-69. With the published 27 digits of Z0 the formula gives 4.369225233874758718, against the published 4.369225233874758. |

- Z1 is a partner number of 6.4.a.a. The card carries four numbers: the values Z0 = 3 L(2)/π² and P1 = (5/4) L(1),
  and the partners 12 Z1 − 3 + 4/π² and 1536 P1″ − 16 P1 − 4. One product relation ties them, so Z1 has no closed
  form alone and is fixed by L(1), L(2), π and one new number.
- F0 is not independent of Z0. In words: ⟨1/(k² + m²)²⟩ = −ln(m²/16)/16π² + Z0/24 as m → 0. The twin has the same
  shape, P1′ = −P1/24 − 1/96. The three constants of the 4D mesh reduce to two.
- The relation for F0 was found in 3 of 3 lists that held γ, ln 2 and π² Z0, and in 0 of 3 lists without π² Z0.
  The 7 earlier searches for F0 (sections above) had no γ in their lists. The definition puts γ beside F0 by
  convention, so those searches could not succeed.
- F0 enters the product relation with coefficient 0. The twin is smooth at M = 8 and has no logarithm, so there is
  no twin of F0.
- The leftover of the previous section is settled: ⟨k² ln k²⟩ = 48 Z1 − 4 + 8⟨ln k²⟩ is a partner number plus a
  slope. The guess that it needs a number built from two cards is not needed.
- Not found: P1‴, and three values of the twin at neighbouring vertices, against P1, P1″, 1 and 1/π² (0 of 4).
  The product of the 3D value and its twin against 1/π, √2/π, √3/π, √6/π and 1 (0 of 1). F0 against Z0, Z1, π²,
  ln 2 and ln 3 without γ (0 of 1). The search over 16 numbers had its bound at 10^3, below the coefficient 1536,
  and could not have found the relation.
- These are numerical identities at 70 digits and are not proofs.
- Literature, three searches. The sources found (the review hep-lat/0211036 and papers that quote it) list F0 as a
  number beside Z0 and Z1, with no formula. Glasser and Guttmann (cond-mat/9408097) give the logarithm near M = 8
  with its coefficient and no constant beside it. Periods and partner numbers of forms of weight 4 with a product
  relation are known for other families of equations (Bönisch, Klemm, Scheidegger, Zagier). The 4D mesh was not
  found in either role. The relation for Z1 is known in kind, and the formula for F0 may be new.

## The rule behind the formula for F0 (2026-12-19, `twin_rule.py`)

The five integrals P_j(M) = ∫ e^(−Mt) I0(2t)^(4−j) K0(2t)^j dt, j = 0 to 4, are Z0 as a function of M and its four
twins. At M = 8 the number 96 P_j′ + 4 P_j is elementary for each of them, 5 of 5. The cases j = 0 and 1 are from
`partner_test.py` at 70 digits, and the cases j = 2, 3, 4 are computed here at 45 digits.

| j | P_j at M = 8 | 96 P_j′ + 4 P_j at M = 8 |
|---|---|---|
| 0 | Z0 = 0.154933… | −(6/π²)(ln(16T) + γ) when the integral for P_0′ is cut at t = T. This is the formula for F0. |
| 1 | 0.277029… = (5/4) L(6.4.a.a, 1) | −1 |
| 2 | 0.764565… | 0, to 6 × 10^-49 |
| 3 | 2.734175… | π²/2 |
| 4 | 12.045579… | 28 ζ(3) |

- In words: at M = 8 the rate of change of each integral is −1/24 of the integral, plus an elementary number. The
  formula for F0 is the case j = 0 of this rule.
- The equation that the five integrals satisfy in M does not give the rule. The density of solutions with all
  |X_i| = 1 solves the same equation, is zero at M = 8 and has a slope there. Adding a multiple of it to an
  integral keeps the value at M = 8 and changes the rate. The rule is a property of these five solutions.
- A reading, which is a guess: the piece of the equation at M = 8 that carries 6.4.a.a has two numbers, the value
  and its partner. One rate of change in M cannot reach the partner, and it returns the value and elementary
  numbers. Two rates of change reach the partner, which is where Z1 and P1″ appear. Results of this kind are
  proved for other families of equations. A proof for this mesh is not written.

## The Mesh of 7 Directions: The Predicted Row, Counted Exactly (2026-12-19, `seven_directions.py`)

- Equation: u_1 + ... + u_7 = M, u_i = X_i + 1/X_i, M = 14 + m² (the second difference on a mesh of 7 directions,
  `ga.py`). Limit checked: the uniform wave solves it at M = 14.
- The row was written from the meshes of 2 to 5 directions before any count. The 5D agent wrote it on 18 December
  and counted 17 cases at p = 11, 13 and 17 in extended precision (`mining/cga-5d/seven_prediction.py`); the README
  had not recorded that count. The present count is exact and covers 143 cases at seven primes.
- Method: the transform of `free_ladder.py`, taken modulo four primes l = 1 mod p below 2^30, where a p-th root of
  1 exists. Each count is rebuilt from its four remainders. 70 fields were counted, the largest with
  19^7 = 893,871,739 elements, in 10 minutes on 8 cores. The counts are kept in `seven_directions.json`.
- Checks of the counter: the pieces rebuild the direct count N_p(M) in 24 of 24 cases (p = 11, 13; every M). The
  lists of the 5D agent equal the exact lists in 15 of 15.

| Predicted | Counted |
|---|---|
| seven numbers of size p³ at every M off the special values | 87 of 87 cases, p = 11 to 31. The same sums fit 5, 6, 8 or 9 numbers in 0 of 87, 0 of 87, 0 of 43 and 0 of 43 cases. |
| the same with no symmetry assumed: 7 sums fix the numbers and the 8th sum tests them | 8 of 8 cases (p = 11, 13); 6 numbers fit in 0 of 8 |
| special values ±2, ±6, ±10, ±14, with six numbers there | 56 of 56 cases have six numbers, and 0 of 56 have seven |
| an orthogonal group: one of the seven numbers is s p³, s = ±1 | 87 of 87 |
| s = ((M² − 196)(M² − 100)(M² − 36)(M² − 4) / p), the character of all special values | 87 of 87 |
| the field without mass, M = 14: six numbers at every prime above 7 | 7 of 7 primes from 11 to 31. At 3, 5 and 7 the six numbers do not fit (3 of 3). The prime 2 is outside this counter. |
| eight rotor numbers behind the seven, with a class fixed by the special values (below) | 82 of 82 cases; the other 5 cases have rotor sum 0 |

- A case is one prime and one M modulo p. For each case the first sums fix the equation of the numbers, and the
  equation must then give every later sum: sums over p, ..., p^8 at p = 11 and 13, to p^7 at 17 and 19, to p^6 at
  23, and to p^5 at 29 and 31.
- Example, m² = 1 (M = 15), p = 11: x^7 + 679 x^6 − 1948375 x^5 − 1896178537 x^4 + 2523813632747 x^3
  + 4594166332452125 x^2 − 2836351507033227029 x − 7400249944258160101211 = 0, with s = 1.
- The rotor numbers. The seven numbers divided by s p³ are 1, e^(±iθ₁), e^(±iθ₂), e^(±iθ₃): the numbers of a
  rotation in 7 directions. The rotor of that rotation has the 8 numbers e^(i(±θ₁ ± θ₂ ± θ₃)/2), and the square of
  their sum is 1 + e_1 + e_2 + e_3 of the seven. The count gives p^6 times this square as d t² with t whole. The
  class d is the product, over the pairs ±v of special values with M² − v² not a square modulo p, of 35, 5, 15, 1
  for v = 14, 10, 6, 2. The sum of the rotor numbers is therefore t √d / p³.
- The class at a special value is the order of the symmetry group of its corner, up to squares. A corner with j
  directions at −1 is fixed by j! (7 − j)! permutations of the directions: 7! = 35 · 12², 6! = 5 · 12²,
  2! 5! = 15 · 4², 3! 4! = 12². The 5D agent found the same rule on the meshes of 3 and 5 directions.
- New rule at the massless point: the product of the n − 1 numbers at M = 2n is s p^((n−1)²/2) with
  s = ((−1)^((n−1)/2) n! / p), which is (−6/p), (30/p) and (−35/p) for n = 3, 5, 7. It holds in 21 of 21 cases
  (7 primes for each n), from the same kept counts.
- The equations of the six numbers at M = 14 are printed by the script for p = 11 to 31. At p = 19, 23 and 31,
  where s = −1, the middle coefficient is 0.

**The row of the mesh of 9 directions, written before any count.** Special values ±2, ±6, ±10, ±14, ±18. Nine
numbers of size p⁴ at every other M, and eight on a special value. One of the nine is s p⁴ with
s = ((M² − 324)(M² − 196)(M² − 100)(M² − 36)(M² − 4) / p). Sixteen rotor numbers, the square of whose sum has the
class d = product of 70, 70, 70, 30, 5 over the pairs v = 18, 14, 10, 6, 2 with M² − v² not a square (9! , 8!,
2! 7!, 3! 6!, 4! 5! up to squares). At M = 18, eight numbers with product (70/p) p^32, and bad primes 2, 3, 5, 7.

## The Mesh of 9 Directions: The Row Written in Advance, Then Counted (2026-12-19, `nine_directions.py`)

- Equation: u_1 + ... + u_9 = M, u_i = X_i + 1/X_i, M = 18 + m². Limit checked: the uniform wave solves it at
  M = 18.
- The row is the last paragraph of the section above. It was committed and pushed (commit 5230515) before any
  count on this mesh.
- Method: the exact counter of `seven_directions.py` with pieces up to n = 9 and five primes l for the largest
  fields. 66 fields were counted, the largest with 19^7 = 893,871,739 elements, in 19 minutes on 8 cores. The
  counts are kept in `nine_directions.json`.
- Checks of the counter: the pieces rebuild the direct count N_p(M) in 24 of 24 cases (p = 11, 13; every M). The
  lists B_7 of this run equal those of `seven_directions.json` at 64 of 64 fields.

| Written in Advance | Counted |
|---|---|
| nine numbers of size p⁴ at every M off the special values | 73 of 73 cases, p = 11 to 31. The same sums fit 7, 8, 10 or 11 numbers in 0 of 73, 0 of 73, 0 of 20 and 0 of 20 cases. |
| special values ±2, ±6, ±10, ±14, ±18, with eight numbers there | 70 of 70 cases have eight numbers, and 0 of 70 have nine |
| one of the nine is s p⁴ | 73 of 73 |
| s = ((M² − 324)(M² − 196)(M² − 100)(M² − 36)(M² − 4) / p) | 73 of 73 |
| sixteen rotor numbers, the square of whose sum has the class d = product of 70, 70, 70, 30, 5 | 68 of 68 cases; the other 5 cases have rotor sum 0 |
| M = 18: eight numbers with product (70/p) p^32 | eight numbers at 7 of 7 primes from 11 to 31, and the sign at 7 of 7 |
| M = 18: bad primes 2, 3, 5, 7 | at 3, 5 and 7 the eight numbers do not fit (3 of 3). The prime 2 is outside this counter. |

- For each case four sums fix the nine numbers, the fifth fixes s, and every later sum is a test: sums to p^8 at
  p = 11 and 13, to p^7 at 17 and 19, and to p^6 at 23, 29 and 31.
- Example, m = 2 (M = 22), p = 13: the equation of the nine numbers begins x^9 + 7897 x^8 − 1199916796 x^7 + ...,
  and the script prints it in full.

**The row of a free field on a mesh of n = 2h + 1 directions.** With the counts on 3, 5, 7 and 9 directions the
row has one form (3 and 5 from `mining/cga-5d`, 7 and 9 from the two sections here):

| Feature | Rule |
|---|---|
| special values | M = 2(n − 2j), j = 0 to n: the corners with j directions at −1 |
| count and size | n numbers of size p^h off the special values, and n − 1 on one of them |
| group | a rotation in n directions: one number is s p^h, and the others pair as z and p^(2h)/z |
| sign | s is the character of the product of M² − v² over the special values v > 0 |
| rotor | 2^h numbers behind the n; the square of their sum has the class d |
| class | d is the product of j! (n − j)! over the pairs ±v with M² − v² not a square: the order of the symmetry group of the corner, up to squares |
| massless point M = 2n | n − 1 numbers with product ((−1)^h n! / p) p^(2h²), and bad primes the primes up to n |

## The Gluon Field With Its Group Switched On: One Face and the States on a Loop (2026-12-19, `su3_face.py`)

A step of the free field is a point X of a circle, and it enters the equation through u = X + 1/X. With a group
switched on, a step is an element U of the group and it enters through its trace. For SU(2), u = tr U. For SU(3),
u = tr U + tr U⁻¹, and with the eigenvalues X, Y and 1/(XY) of U this is the equation of the triangular net:

```
X + Y + 1/(XY) + 1/X + 1/Y + XY = M
```

The special values 6, −3 and −2 are the values at U = 1, at the two other elements of the centre, and at the
elements with eigenvalues 1, −1, −1. The symmetry is the group of the 6 permutations of the eigenvalues.

**Attached by equation.** T(M) is the number of solutions of the triangular net at M with X and Y not 0, and c(u)
is the number of solutions of X + 1/X = u.

| Group | Elements with the given u | Counted |
|---|---|---|
| SL(2, Z/p) | p² − p + p c(u) | 39 of 39 cases, p = 3 to 13 |
| SL(3, Z/p) | p⁷ − 2p⁵ − 3p⁴ + 4p³ + p³ T(M), and p⁶ + p⁵ − 2p⁴ more at M = −2 | 26 of 26 cases, p = 3, 5, 7, 11 |

The card of one face of SU(3) is therefore the card of the triangular net at M, two numbers of size √p, multiplied
by p³. The exponent 3 is the number of pairs of eigenvalues. The formula follows from one count: the elements with
the characteristic equation t³ − a t² + b t − 1 = 0 number p⁶ + (p⁵ + p⁴)(r − 1) + p³ χ, with r the number of roots
in Z/p and χ the character of the discriminant, and the line a + b = M is summed. The sum over M is the order of
the group, which was checked. At p = 7 the counts are T(M) = 6, 6, 0, 0, 8, 15, 1 for M = 0 to 6.

The curves are already in the deck, from the triangular and honeycomb nets of the materials rows: 36.a at M = 0,
14.a at M = −1, 30.a at M = 1, 20.a at M = 2 and M = −4, 90.a at M = 3, 84.b at M = 4, 66.a at M = −5. T(M) =
p − 5 − a_p holds at every good prime below 100 for these 8 values (177 of 177).

**Attached by states.** The states of the gluon field of SU(3) on a loop are the pairs (x, y) with x, y ≥ 1. The
state (x, y) has energy (x² + xy + y²)/3 − 1 and d = xy(x + y)/2 components. N = x² + xy + y² is the norm form of
the lattice of the triangular net, which is the ring of whole numbers of the field Q(√−3).

| Sum over the states | Equals | Checked term by term |
|---|---|---|
| N^(−s) | ζ(s) L(χ₋₃, s) − ζ(2s) | 3000 of 3000 values of N |
| d² N^(−s) | ( ζ(s − 3) L(χ₋₃, s − 3) − L(3.7.b.a, s) ) / 54 | 100 of 100 values of N |

The first sum belongs to a closed surface in the shape of a torus, and the second to one in the shape of a sphere,
such as the six faces of a cube. This assignment follows from the orthogonality of the characters of the group and
was done by hand. For SU(2) the states are the whole numbers x ≥ 1 with energy (x² − 1)/4, and both sums are values
of ζ alone.

**The gap on a loop.** The lowest state is (1, 1) with N = 3, and the next are (1, 2) and (2, 1) with N = 7. The gap
is (7 − 3)/3 = 4/3. A positive form on a lattice takes separated values, and that is the whole reason. The prime 3
is the one prime that ramifies in Q(√−3), and 7 is the first prime that splits.

**Three quotients of the group in the counts (user's guess, 2026-12-19: counting on SU(3) produces the arithmetic
of quotient groups).**

| Quotient | Where it shows |
|---|---|
| Elements up to conjugation: the eigenvalues up to their 6 permutations | The number of elements with a given cubic is p⁶ · 1 + (p⁵ + p⁴)(r − 1) + p³ χ. The three coefficients are the three characters of the permutation group of 3 objects, taken at the way the cubic factors modulo p: 1, 2, 1 for three roots; 1, 0, −1 for one root; 1, −1, 1 for none. |
| The group over its diagonal elements | The weights p⁶, p⁵ + p⁴ and p³ are p³ times the terms of (p + 1)(p² + p + 1) = p³ + 2p² + 2p + 1, the number of points of that quotient. |
| The group over its centre of 3 elements | N = (x − y)² + 3xy, so 3 divides N exactly on the states where the centre acts trivially. Those states sum to 3^(−s) ζ(s) L(χ₋₃, s) − 9^(−s) ζ(2s), and the other states to the same two L-functions with their factors at the prime 3 removed (3000 of 3000 values of N). |

**Next target.** The faces of the 4D mesh share edges. The count there is the one-site mesh of 4 directions, with
the equation: the sum over the 6 faces of tr(gᵢ gⱼ gᵢ⁻¹ gⱼ⁻¹) and of its inverse equals M.

## The Bridge Test: Independent Elements of SU(2) Against the Constants of the Mesh (2026-12-19, `group_average.py`)

**Where the equation comes from.** An element U of SU(2) has eigenvalues e^(ik) and e^(−ik), and tr U = 2 cos k. The
average over the group of a function of the trace is the average over k of that function times 2 sin² k. The free
field has the same k with the weight 1. The weight was checked twice: the average of 1 is 1, and the average of
(tr U)² is 1. The average of exp(t tr U) is I₁(2t)/t, where the free field has I₀(2t), so that

```
H_n = average of 1/(2n − tr U₁ − … − tr U_n) = integral over t > 0 of exp(−2n t) (I₁(2t)/t)^n
```

The average is positive. For one element at M = 3 the integral equals (3 − √5)/2 to 100 digits.

**Prediction.** The weight 2 sin² k = (4 − u²)/2 is a polynomial in u = 2 cos k. The average over the group is
therefore a sum of averages over the mesh with polynomials on top, and it lies in the span of the constants of
the mesh of n directions.

**Result.** The prediction holds in 3 of 3 cases, at 100 digits.

| Elements | Relation | Residue |
|---|---|---|
| 2 | H₂ = 2 − 16/(3π) = 0.302347273686… | 0 |
| 3 | 240 H₃ = 720 − 850 W − 1149/(π² W), with W = 0.252731009858… the constant of the 3D mesh; H₃ = 0.185577217996… | 0 |
| 4 | 1575 H₄ = 183552 Z0 + 301632 Z1 + 82624/π² − 69108; H₄ = 0.134722721660… | 7 · 10⁻⁹⁷ |

In the case of 4 elements each of Z0, Z1 and 1/π² is needed: with any one of them left out, no relation exists
with whole numbers up to 10⁹. With Z0 = 3 L(6.4.a.a, 2)/π², the constant of four independent elements of SU(2) is
written on the card 6.4.a.a and with Z1. At 60 digits the search for the case of 4 elements returned nothing, and
100 digits are required.

The four mesh integrals behind H₄ were reduced as well. A_j is the average over the mesh of u₁² … u_j²/(8 − Σu), and
H₄ = 16 Z0 − 16 A₁ + 6 A₂ − A₃ + A₄/16.

```
     A₁ = 1 + 4 Z0 − 12 Z1
  27 A₂ = −552 + 2352 Z0 + 1344 Z1 + 608/π²
 225 A₃ = −26952 + 103488 Z0 + 86208 Z1 + 19456/π²
1575 A₄ = −629952 + 2565888 Z0 + 2116608 Z1 + 96256/π²
```

**Reading.** Group elements that do not share an edge produce no new constants: their averages are the constants
of the free mesh with rational factors. New numbers can enter the gluon field only where faces share edges. The
constant Z1 appears with a nonzero factor, so a name for Z1 serves the group as well as the free field.

## A Name for Z1: The Partner of the Card 6.4.a.a (2026-12-19, `partner_card.py`)

**The card.** f = q ∏ (1 − qⁿ)² (1 − q²ⁿ)² (1 − q³ⁿ)² (1 − q⁶ⁿ)² = q − 2q² − 3q³ + 4q⁴ + 6q⁵ + … is the modular form
6.4.a.a. Its values are L(f, 1), L(f, 2) and L(f, 3) = (π²/3) L(f, 1).

**The partner.** E = (E₄(q) + 4 E₄(q²) + 9 E₄(q³) + 36 E₄(q⁶))/50 has the same symmetry as f and starts with 1. The
quotient E²/f has the same symmetry, the same weight and one pole, 1/q. Every form of this kind with the pole 1/q
and no constant term is E²/f − (58/5) E plus a multiple of f. The partner is the one whose term in q is 55 q:

```
F = E²/f − (58/5) E − (1584/25) f = 1/q + 55 q + 736 q² + 7911 q³ + 44864 q⁴ + 225151 q⁵ + 830304 q⁶ + …
```

Its first 200 coefficients are whole numbers.

**The values of a series at s = 3 and s = 2.** For a series g = Σ aₙ qⁿ without a constant term, G(τ) = Σ aₙ n⁻³ qⁿ.
The symmetry τ → −1/(6τ) turns G into G plus a polynomial of degree 2, and the two numbers of the polynomial are
the values:

```
G(τ) − 6τ² G(−1/(6τ)) = L(g, 3) (1 − 6τ²) + 2πi L(g, 2) τ
```

For f these are the values of the L-function. For F the same identity defines L(F, 3) and L(F, 2). One series at
the fixed point τ = i/√6 gives the same numbers, with xₙ = 2πn/√6:

```
L(g, 2) = 2 Σ aₙ n⁻² (1 + xₙ) e^(−xₙ)          L(g, 3) = Σ aₙ n⁻³ (1 + xₙ + xₙ²) e^(−xₙ)
```

Checks, at 80 digits: the polynomial form holds at three further points for f and for F; the two ways of computing
the values agree; Z0 = 3 L(f, 2)/π² and P1 = (5/4) L(f, 1) are reproduced from the series.

```
L(f, 2) = 0.509710423366722309863368085879542196325
L(f, 1) = 0.221623915590673508246710044253
L(F, 2) = 12.84370608564808559300378273916367394783
L(F, 3) = 8.40872428044774798930124391579233951912
```

**Result.** The four numbers of the massless 4D mesh are the values of the card and of its partner.

| Number of the mesh | Formula | Residue |
|---|---|---|
| Z0 | 3 L(f, 2)/π² | 4 · 10⁻⁸⁰ |
| Z1 | 1/4 − 1/(3π²) − L(F, 2)/(12π²) | 4 · 10⁻⁸⁰ |
| the twin P1 | (5/4) L(f, 1) | 6 · 10⁻⁸⁰ |
| the unnamed number P1″ | 6144 P1″ = 16 − 24/π² + 80 L(f, 1) − 5 L(F, 3)/π² | 6 · 10⁻⁷⁸ |

The product relation of the mesh is the product relation of the card and its partner:
5 (L(f, 1) L(F, 2) − 3 L(f, 2) L(F, 3)/π²) = 4 + 72 L(f, 2)/π², with residue 0 at 80 digits.

Controls: Z1 has no relation with 1, 1/π², L(f, 2)/π², L(f, 1) and L(f, 1)/π² with whole numbers up to 10⁶, and none
with L(F, 3) in place of L(F, 2). The partner is needed, and at s = 2.

**The rule on s.** Z0 and Z1 are the values at s = 2 of the card and of its partner. The twin numbers P1 and P1″ are
their values at s = 1 and s = 3. The rational factors 3, 1/4, 1/3 and 1/12 were fitted, and a rule for them is the
open part of direction 1.

**Consequence.** Every constant of the massless field on the 4D mesh that reduces to Z0 and Z1 is a rational
combination of 1, 1/π², L(f, 2)/π² and L(F, 2)/π². The average H₄ over four elements of SU(2) is one such constant.

**The literature, read directly.** S. Laporta, Int. J. Mod. Phys. A 23 (2008) 5007, arXiv:0803.1007, equations 80
and 81, found by fitting and checked to 2400 digits:

```
Z0 π³ = (3√3/8) C          Z1 π³ = −(√3/20)(3C + 7E) + π³/4 − π/3
C = ∫₀¹ Kc(x)²/√(1 − x) dx = 7.3960995347…          E = ∫₀¹ Ec(x)²/√(1 − x) dx = 2.3768873261…
```

with Kc = (2π/√27) ₂F₁(1/3, 2/3; 1; x) and Ec = (2π/√27) ₂F₁(1/3, −1/3; 1; x). Both constants were recomputed here and
agree with the printed 40 digits, and both equations hold at 80 digits. The formula for Z1 in this section is
therefore Laporta's formula of 2008. The earlier statements in this repository that the literature gives Z0 and Z1
as decimals only, and that Z1 has no closed form, were wrong, and they are corrected in the README. The earlier
searches did not use the digits of the constants, and the search that did found the paper at once.

What this section adds to that paper:

- The two integrals are values at s = 2: C = (8π/√3) L(f, 2) and 3C + 7E = (5π/(3√3)) L(F, 2), both at 80 digits.
  The first is known in kind, since the same constant C is the four-loop sunrise integral, which later work ties
  to L(f, 2) (search results, not read: Broadhurst; Zhou, arXiv:1801.02182). The second, with the partner F written
  out, was not found in three searches.
- The twin numbers P1 and P1″ and their formulas at s = 1 and s = 3.
- The formula F0 = γ + 4 ln 2 + 2 L(f, 2), which in Laporta's constant reads F0 = γ + 4 ln 2 + (√3/(4π)) C. Section 5
  and the conclusions of the paper treat Z0 and Z1 only.

## The Gluon Field on a Closed Surface: Faces That Share Edges (2026-12-19, `gluon_surface.py`)

**Where the equation comes from.** A group element g_e sits on every edge, and the face f carries the product U_f of
its edges in order. The equation is that the sum over the faces of τ(U_f) equals M, with τ = tr U for SU(2) and
τ = tr U + tr U⁻¹ for SU(3). It is a level of the action of the gauge field. On a closed surface in the shape of a
sphere, with F faces, E edges and V vertices, every edge lies in two faces. Fixing the gauge leaves the F faces
with one relation: their product in order is 1.

```
fields with total M = |G|^(E − F + 1) × N_F(M)
N_F(M) = number of (U₁, …, U_F) with U₁ ⋯ U_F = 1 and τ(U₁) + … + τ(U_F) = M
```

Checks: the sum of N_F(M) over M is |G|^(F − 1) in every case. For F = 2 the relation is U₂ = U₁⁻¹, and N₂ is the
count of one element by its trace. On a tetrahedron with SL(2, Z/3), all 24⁶ = 191,102,976 fields were enumerated,
and the counts by M equal |G|³ N₄(M) at 3 of 3 values of M.

**Result.** The count is the count of a free field on the mesh whose F step factors multiply to 1.

```
SL(2):  N_F(M) = (p^(F−1)/2) [ (p + 1) T_F(M) + (−1)^F (p − 1) T′_F(M) ] + a constant
        T_F(M)  = solutions of x₁ + 1/x₁ + … + x_F + 1/x_F = M with x₁ ⋯ x_F = 1 and the x_f in Z/p
        T′_F(M) = the same, with the x_f among the p + 1 elements of norm 1 of the field of p² elements

SL(3):  N_F(M) = (p^(3F−3)/6) [ (p+1)(p²+p+1) T^a + 3 (−1)^F (p³−1) T^b + 2 (p−1)² (p+1) T^c ] + a constant
        T^a, T^b, T^c = the counts on the three forms of the diagonal elements: three eigenvalues in Z/p; one in
        Z/p and two in the field of p² elements; three in the field of p³ elements
```

| Group | Cases | Passed |
|---|---|---|
| SL(2, Z/p), p = 3 to 23, F = 1 to 6 | 540 values of M | 540 |
| the constant of SL(2), fixed by the total number of tuples | 48 | 48 |
| SL(3, Z/p), p = 5 and 7, F = 2 | 10 values of M | 10, with the constant 0 |
| SL(3, Z/p), p = 5 and 7, F = 3 | 10 values of M | 10 |

The brackets are sums over the permutations of the eigenvalues, 2 for SL(2) and 6 for SL(3), each with its sign to
the power F. The formula for SL(2) was derived by hand from the characters of the group: the principal series
gives the sums Σ_x α(x) e(b(x + 1/x)), and the sum over all α of their F-th powers is the count with x₁ ⋯ x_F = 1.
On a sphere the terms of the trivial and of the largest character cancel against the rest, and the free mesh of F
independent directions drops out. The formula for SL(3) is the same statement and was tested only.

Example by hand, p = 7 and F = 3: T = 6, 6, 0, 0, 8, 15, 1 and T′ = 12, 12, 6, 6, 0, 21, 7 for M = 0 to 6. The
formula gives 49 (4T − 3T′) + 16464 = 15876, 15876, 15582, 15582, 18032, 16317, 15631, which are the counts.

**The meshes.** The Bianchi identity of the surface, that the product of its faces is 1, becomes the condition that
the step factors multiply to 1.

| Faces | Mesh for SU(2) | Remark |
|---|---|---|
| 3 | the triangular net | the net of one face of SU(3) |
| 4, a tetrahedron | the body-centred cubic mesh | with x₁ = s₁s₂s₃, x₂ = s₁/(s₂s₃), x₃ = s₂/(s₁s₃), x₄ = s₃/(s₁s₂) the sum is (s₁ + 1/s₁)(s₂ + 1/s₂)(s₃ + 1/s₃); 3008 of 3008 points |
| 6, the cube of the 4D mesh | a mesh of 5 dimensions with 12 neighbours | special values, by hand: ±12, ±6, ±4 and ±4√2 |

For SU(3) each face carries two step factors and the equation of the triangular net, and both products are 1.

**The circle group on the same surface.** With one number x_e on every edge and U_f the product, the fields with
total M number (p − 1)^(E − F + 1) T_F(M). The mesh is the same. SU(2) adds the second form T′ and the weights.

**Reading for the mass gap.** The top value M = 2F is the massless point of the mesh of the surface, and it is
reached by the fields with every face equal to 1, for the circle group and for SU(2) alike. The guess of this
morning, that nothing holds a gauge field of SU(2) or SU(3) at the top value, fails in the reading by equation
(recorded in [TRIED.md](TRIED.md)). A single closed surface does not separate the two groups. What separates them
lies in one of two places: an edge shared by three or more faces, where the rule for combining states differs, or
the reading by states, where the gap on a loop is 4/3.

**Literature, two searches.** No source was found for the count of a gauge field over Z/p by this formula, nor for
the SU(3) sum over states as a modular form of weight 7 and level 3. The ingredients are classical: the formula of
Frobenius for products in a group, and the sum over states of a gauge field on a surface.

**Next targets.** The card of the mesh of the cube: the number of its numbers per prime and their size, which
needs the exact counter with the condition on the product. Two cubes that share a face, which is the first case of
an edge in three faces. The first level by states on the 4D mesh.

## Three Surfaces That Meet Along a Curve: Two Cubes That Share a Face (2026-12-19, `gluon_junction.py`)

**Where the equation comes from.** Two cubes that share a face have 12 vertices, 20 edges and 11 faces, and each
edge of the shared face lies in three faces. The complex is three discs with one boundary curve: the shared face
(1 face) and the rest of each cube (5 faces each). Fixing the gauge on a tree of edges leaves the product W around
the common curve, and the faces of each disc multiply to W.

```
fields with total M = |G|^(V − 1) × K(M)
K(M) = number of (a₁ … a_F1, b₁ … b_F2, c₁ … c_F0) with a₁ ⋯ a_F1 = b₁ ⋯ b_F2 = c₁ ⋯ c_F0
       and tr a₁ + … + tr c_F0 = M                        (F1, F2, F0 = faces of the three discs)
```

Checks: the sum of K(M) over M is |G|^(F − 2) in every case. Two discs in place of three give the sphere of
F1 + F2 faces at 490 of 490 values of M. Eight complexes of this kind were enumerated field by field, with
SL(2, Z/3) and SL(2, Z/5), and the counts equal the reduction in 8 of 8: chains of faces with two sides, two
tetrahedra that share a face, and a square that carries three discs. The two cubes themselves have 24²⁰ fields at
p = 3 and were counted through the reduction.

**One disc by the element on its boundary.** The count on a disc of F faces depends on the element W on its
boundary curve in four ways, each up to a constant in M.

| Element W on the boundary | Count on the disc | Passed |
|---|---|---|
| eigenvalues w, 1/w in Z/p, w not 1 or −1 | p^(F−1) T_F(w) | 4736 of 4736 values of M |
| eigenvalues z, 1/z in the field of p² elements | (−1)^(F+1) p^(F−1) T′_F(z) | 5456 of 5456 |
| W = e, with e = 1 or −1 | (p^(F−1)/2) [ (p+1) T_F(e) + (−1)^F (p−1) T′_F(e) ] | 1440 of 1440 |
| W = e plus a nilpotent part | (p^(F−1)/2) [ T_F(e) − (−1)^F T′_F(e) ] | 1440 of 1440 |

T_F(w) is the count of the mesh whose F step factors multiply to w, and T′_F(z) is the same on the elements of
norm 1 of the field of p² elements. The count at the two elements of the centre is larger than the count at their
neighbours by (p^F/2) [ T_F(e) + (−1)^F T′_F(e) ]. This jump is the source of the centre term below.

**Result.**

```
K(M) = p^(F−3) [ p(p+1)/2 A(M) − (−1)^F p(p−1)/2 A′(M) + p(p²−1)/8 C(M) ] + a constant

A(M)  = the mesh of the circle group on the same complex: step factors x (F1 of them), y (F2), v (F0) in Z/p
        with ∏x = ∏y = ∏v, and the sum of all x + 1/x equal to M
A′(M) = the same on the elements of norm 1 of the field of p² elements
C(M)  = the centre term: for e = 1 and e = −1 each disc is closed on its own with its step factors multiplying
        to e, and the three counts are combined; a disc of F faces enters as T_F(e) + (−1)^F T′_F(e)
```

| Case | Formula | Passed |
|---|---|---|
| two cubes that share a face, discs of 5, 5, 1 faces, p = 3 to 23 | A and A′ only | 90 of 90 values of M |
| six complexes with a wall of one face | A and A′ only | 540 of 540 |
| eight complexes with a wall of two or more faces | A, A′ and C | 720 of 720 |
| control: the same eight without C | A and A′ only | 193 of 720, and 0 of 64 cases whole |
| the circle group on the chains of faces with two sides, enumerated | (p − 1) A(M) | 10 of 10 cases |

A disc of one face has T₁(e) = T′₁(e), so the centre term is absent when the wall is a single face. Two cubes
that share one face are therefore a free mesh again: 11 step factors with two relations, a mesh of 9 dimensions,
in its two forms. They do not separate SU(2) from the circle group.

A wall of two or more faces does. The circle group has the term A alone, in which one flux w runs through Z/p and
is shared by the three surfaces. SU(2) has that term and the centre term, in which the flux is held at 1 or −1 and
the three surfaces are otherwise independent. In the two cases printed at p = 7 the centre term is the largest
part of the count that depends on M: for discs of 2, 2, 2 faces its spread over M is 3.95·10⁷ against 6.8·10⁵ for
the two mesh terms, and for discs of 8, 8, 2 faces it is 4.95·10²⁴ against 1.12·10²⁴.

Example by hand: three discs of two faces each. With the flux at −1, the two faces of a disc are U and −U⁻¹, and
their traces cancel for every U. All |G|³ of these fields have M = 0. The centre term at p = 7 is
C = 392 + 2744 at M = 0 and 392 elsewhere, with 2744 = (2p)³.

**Derivation.** The function e(b tr U) on the group is a sum of characters, and its coefficient at the character
of the principal series with label α is the sum of α(x) e(b(x + 1/x)) over x, divided by p − 1. This sum is a
Kloosterman sum with a character, which takes the place over Z/p of the Bessel function I₁(2t)/t of the bridge
test. The count on a disc follows from the rule for products in a group, the sum over α gives the condition on the
product of the step factors, and the terms of the trivial and of the largest character cancel. At a curve where
three discs meet, the sum over W of the three disc counts leaves the weights p(p+1)/2 and p(p−1)/2 on the two
forms of the diagonal elements, and the eight products at the centre all carry the weight p(p²−1)/8, which is the
order of the group divided by 8.

**Prediction for SU(3), written before any count.** The centre term of SL(3, Z/p) runs over the cube roots of 1 in
Z/p. There are three for p ≡ 1 mod 3 and one for p ≡ 2 mod 3, which is the rule for the splitting of p in the
field Q(√−3) of the states on a loop. A further term is expected where two of the three eigenvalues are equal.
The first test is the count at p = 5 and p = 7.

**Literature, one search.** No source was found for this count. The expansion of a gauge field in characters is
classical, and so is the reading of Kloosterman sums as Bessel functions over a finite field.

**Next targets.** The count for SL(3, Z/p) at a curve where three discs meet, against the prediction above. The
curve where five discs meet, which is a face of the 4D mesh with its four cubes. The card of the mesh of the cube,
which is the lattice A₅* with 12 neighbours.

## SL(3) Where Three Surfaces Meet: The Prediction Tested at p = 5 and p = 7 (2026-12-19, `gluon_junction_su3.py`)

**Where the equation comes from.** SL(3) has two traces, tr U and tr U⁻¹, which are complex conjugates on SU(3).
Two equations were counted on three discs with one boundary curve: the sum over the faces of tr U_f equal to M,
and the sum of tr U_f + tr U_f⁻¹ equal to M. The second is the usual action. The faces of the three discs are
turned the same way around the curve.

**The counter.** SL(3, Z/5) has 372,000 elements in 30 classes and SL(3, Z/7) has 5,630,688 in 58. The count on a
disc is carried through the classes. Checks, for each of the two equations: two chains of faces with two sides
were enumerated field by field for SL(3, Z/2), 168⁴ fields each, and equal the reduction in 2 of 2; the pairs
with product W were counted directly for a random W of every class and agree in 88 of 88 classes. The sphere of
three faces equals the independent count of `gluon_surface.py` at 2 of 2 primes.

**Result for tr U alone: the prediction holds.** The diagonal elements have three forms: a, three eigenvalues in
Z/p; b, one in Z/p and two in the field of p² elements; c, three in the field of p³ elements. T^a_F(t), T^b_F(t),
T^c_F(t) count F elements of one form with product t.

| Element W on the boundary of a disc | Count on the disc, up to a constant in M | Passed |
|---|---|---|
| three different eigenvalues in Z/p | p^(3F−3) T^a | 140 of 140 values of M |
| one eigenvalue in Z/p, two in the field of p² elements | (−1)^(F+1) p^(3F−3) T^b | 830 of 830 |
| three eigenvalues in the field of p³ elements | p^(3F−3) T^c | 740 of 740 |
| two equal eigenvalues a, a, 1/a² | (p^(3F−3)/2) [ (p+1) T^a + (−1)^F (p−1) T^b ] | 150 of 150 |
| the same plus a nilpotent part | (p^(3F−3)/2) [ T^a − (−1)^F T^b ] | 150 of 150 |
| W = e, a cube root of 1 | (p^(3F−3)/6) [ (p+1)(p²+p+1) T^a + 3(−1)^F (p³−1) T^b + 2(p−1)²(p+1) T^c ] | 110 of 110 |
| W = e plus a nilpotent part of square 0 | (p^(3F−3)/6) [ (2p+1) T^a − 3(−1)^F T^b − 2(p−1) T^c ] | 110 of 110 |
| W = e plus a nilpotent part of cube 0 | (p^(3F−3)/6) [ T^a − 3(−1)^F T^b + 2 T^c ] | 110 of 110 |

The closed surface is the row W = 1, and it holds for 1 to 5 faces at 50 of 50 values of M. The coefficients in the
last five rows are the Green polynomials of GL(2) and GL(3).

```
K(M) = p^(3F−9) [ mesh + wall + centre ] + a constant

mesh   = p³(p+1)(p²+p+1)/6 A^a − (−1)^F p³(p³−1)/2 A^b + p³(p²−1)(p−1)/3 A^c
         A^x(M) = the sum over all t of the form x of the three disc counts T^x(t) combined
wall   = |G|/(p−1) times the sum over a in Z/p, a not 0, of V₁V₂V₃
         V = [ T^a_F(a, a, 1/a²) + (−1)^F T^b_F(a) ] / 2
centre = |G| times the sum over the cube roots e of 1 in Z/p of U₁U₂V₃ + U₁V₂U₃ + V₁U₂U₃ + (p−3) U₁U₂U₃
         U = [ T^a_F(e) + 3(−1)^F T^b_F(e) + 2 T^c_F(e) ] / 6
```

| Case | Terms | Passed |
|---|---|---|
| five complexes with a wall of one face, two cubes that share a face among them | mesh | 50 of 50 values of M |
| eight complexes with a wall of two or more faces | mesh, wall, centre | 80 of 80 |
| control | mesh, wall | 36 of 80 |
| control | mesh, centre | 1 of 80 |
| control | mesh | 1 of 80 |
| p = 7, the centre term at the three cube roots 1, 2, 4 | mesh, wall, centre | 48 of 48 |
| p = 7, the centre term at e = 1 only | | 30 of 48; discs of 5, 5, 2, of 4, 4, 4 and of 5, 4, 3 faces fail at 0 of 18 |
| p = 5, one cube root of 1 | mesh, wall, centre | 32 of 32 |

The prediction had two parts and both hold. The centre term runs over the cube roots of 1 in Z/p: three at p = 7
and one at p = 5. A further term sits where two of the three eigenvalues are equal, which is the wall term. U is
the average of the three forms over the 6 permutations of three eigenvalues, and V is the average over the 2
permutations of the two equal ones. In the basis of the three characters of the permutations, the centre term
contains the trivial and the standard character and never the sign.

Small discs are special. A disc of one face has U = V = 0. A disc of two faces has U constant in M. A disc of three
faces has U constant in M at the two roots other than 1. The three parts of the centre term are all needed from
four faces on. For discs of 3, 3, 2 faces at p = 7 the centre term at e = 1 is the largest part of the count that
depends on M: its spread is 2.2·10²⁵ against 2.4·10²⁵ for the whole count.

**Result for tr U + tr U⁻¹: the formula fails.**

| Check | 1 face | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| a disc, every class, values of M passed of 468 | 468 | 454 | 232 | 15 | 1 |
| the closed surface, W = 1, passed of 10 | 10 | 10 | 10 | 8 | 1 |

The formula for three discs passes at 0 of 80 values of M, and the mesh terms alone at 11 of 50 for a wall of one
face.

The cause is one identity on the eigenvalues X, Y, Z of U, checked at 296 of 296 points:

```
tr U + tr U⁻¹ + 2 = (1 + X)(1 + Y)(1 + Z)
```

Every element with an eigenvalue −1 has the value −2. With the third eigenvalue 1/n held fixed, the forms a and b
together take every value of tr U exactly twice, at 32 of 32 values of n for p = 5 to 13. For tr U + tr U⁻¹ this
holds at 28 of 32, and the exceptions are n = −1 at each prime, where all 2p elements have the value −2. The
formula rests on this even cover. The same special value appeared in `su3_face.py` as the extra term
p⁶ + p⁵ − 2p⁴ at M = −2 in the count on one face.

**Correction to the section on closed surfaces.** The statement there for SL(3) was tested at 2 and 3 faces, where
it holds at 20 of 20. With tr U + tr U⁻¹ it fails at 4 and 5 faces, as the table shows. With tr U alone it holds
at 1 to 5 faces.

**Next targets.** The terms of the equation with tr U + tr U⁻¹ that come from faces held at an eigenvalue −1. In
the characters with two equal labels the coefficients are σ + pδ and p(σ − δ), with δ the contribution of the
value −2, so the expected form is a sum over the number of faces held there. A second prime with three cube roots
of 1 is p = 13, where the group has 810 million elements and the count needs a method by classes.

## The Closed Surface of Three Faces for SU(3): A Named Family and Its Special Values (2026-12-19, `su3_three_faces.py`)

Themes: primal/dual (the product of the faces of a closed surface is 1), Fourier (the product identity below is a
change of basis on the mesh), Galois (the three forms are the twists by the permutations of the eigenvalues),
Langlands (the family and the forms at its special values are named).

**The system.** Three faces close a surface. Each carries an element of SL(3, Z/p), the three multiply to 1, and
the equation is tr U₁ + tr U₂ + tr U₃ = M, with the trace alone. For this equation the formula of
`gluon_junction_su3.py` holds, and the count over the group is the count of a mesh on the eigenvalues:

```
x_ij,  i = face 1..3,  j = eigenvalue 1..3,   every row product 1,  every column product 1
x_11 + x_12 + ... + x_33 = M
```

Nine entries with five independent relations give a mesh of 4 dimensions with 9 neighbours. The top value is
M = 9, where every entry is 1. One limit: a single face gives X + Y + 1/(XY) = M, with top value 3.

**The pieces.** The mesh comes in three forms a, b, c, by where the eigenvalues of a face lie, with counts T^a,
T^b, T^c. The permutations of the three eigenvalues split them into three pieces:

```
t1 = (T^a + 3T^b + 2T^c)/6      the points of the mesh folded by the permutations
ts = (T^a − 3T^b + 2T^c)/6  =  p³ [M = 0] − p(p − 3)
t2 = (T^a − T^c)/3          =  −p(2p − 1) [M = 0] − 2p² + 3p − 3
count over the group  =  p⁶ [ t1 + (p² + p) t2 + p³ ts ] + a constant
```

The closed forms of ts and t2 hold at 4222 of 4222 pairs (p, M), for the 44 primes from 5 to 199. The count over
the group equals the last line at 10 of 10 values of M (p = 5 and 7). Every number that varies with the prime
therefore sits in t1, the folded mesh.

**The identity.** With u₁u₂u₃ = 1, v₁v₂v₃ = 1 and indices taken modulo 3,

```
x_ij = u_(i+j) v_(i−j)      gives      x_11 + ... + x_33 = (u₁ + u₂ + u₃)(v₁ + v₂ + v₃)
```

Rows and columns of the array multiply to 1 because each contains every u and every v once (200 of 200 random
points). The mesh of three faces is the product of two meshes of one face. Two consequences were checked. The
count T^a(M) is the count of one face combined with itself over all m₁m₂ = M, at 1156 of 1156 pairs (p, M) for
p = 5 to 101. The closed walks of 3m steps on the mesh number ((3m)!/m!³)², at 16 of 16 values of m.

**The family.** The series of those numbers satisfies m⁴ A_m = 9(3m − 1)²(3m − 2)² A_(m−1), which is the
hypergeometric family with parameters 1/3, 1/3, 2/3, 2/3 at t = M³/729. Each prime gives four numbers of size
p^(3/2), and with a_p(t) their sum,

```
t1(M) = p³ + p − 2 − a_p(M³/729)          4092 of 4092 pairs (p, M), M and M³ − 729 not 0 modulo p
```

The sums a_p were taken from PARI (`hgmeulerfactor`). The family is the one attached to two cubic equations in
six variables.

**The special values.** The family degenerates at M = 0 and at M³ = 729. The second set is 9, 9ω, 9ω² with ω a
cube root of 1: three faces, each at an element of the centre of SU(3).

| M | Count of the folded mesh | Card | Passed |
|---|---|---|---|
| 9 | p³ − 2 − a_p | 27.4.a.a, weight 4, two numbers of size p^(3/2) | 44 of 44 primes |
| 0 | p³ + 3p − 2 − a_p | 27.3.b.a, weight 3, two numbers of size p, multiplication by Q(√−3) | 44 of 44 primes |
| 0, one face | p − 2 − a_p | 27.a, the curve X + Y + 1/(XY) = 0 | 44 of 44 primes |

None of the three cards was in the deck. The guess written before the count was that the value M = 0 splits into
named pieces with multiplication by Q(√−3), and it held in the one case tried.

**Patterns in s.** The card 27.4.a.a has sign −1 under the mirror symmetry and a zero at the centre:
L(2) = 0 and L′(2) = 0.7316106275. The LMFDB lists analytic rank 1.

**The constant of the mesh.** The return sum at the top value is

```
W = Σ ((3m)!/m!³)² / 729^m = 1.0921819135331994984824296262162157702218514960681
```

No whole-number relation with coefficients up to 10⁶ joins W to L(27.4.a.b, 1)/π and L(27.4.a.b, 2)/π², with or
without √3; these two numbers span the values of both forms of level 27 at s = 1 and 2. The constant is not yet
named.

**The row of the table.**

| Item | Value |
|---|---|
| Family | x_11 + … + x_33 = M on a 3 × 3 array with rows and columns of product 1; the same as (u₁+u₂+u₃)(v₁+v₂+v₃) = M |
| Geometry and group | mesh of 4 dimensions, 9 neighbours; folded by the 6 permutations of the eigenvalues of SU(3) |
| Degree and size | 4 numbers per prime, of size p^(3/2) |
| Transitions | M = 0 and M³ = 729 |
| At M = 9 | 27.4.a.a: conductor 27, rank 1 |
| At M = 0 | 27.3.b.a: conductor 27, rank 0 |
| Conductor at other M | not computed |

**The parts of the conjecture.** Degree: supported, a mesh of 4 dimensions gives 4 numbers per prime.
Transitions: supported, the numbers per prime drop from 4 to 2 at both special values. Group: supported, the
special values are the centre of the group and the arithmetic sits in the mesh folded by the permutations.
Values: open, the constant W is not named. Prediction: 1 of 1.

**Literature.** The hypergeometric family 1/3, 1/3, 2/3, 2/3 and the form 27.4.a.a at its special point are known
(Zudilin 2018, arXiv:1805.00544; Bönisch, Klemm, Scheidegger and Zagier 2022, arXiv:2203.09426). The second paper
states that it has only the series for the number W. Two searches found no source that obtains this family from a
count of gauge fields. A preprint of November 2026 on SU(3) gauge fields over a finite field could not be opened.

**Next targets.** The conductor and the group of the four numbers at M = 1, 2, 3. A name for W, with the
quasi-periods of 27.4.a.a added to the search. The surface of four faces for SU(3), which is a 4 × 3 array and a
mesh of 6 dimensions, tested for the same product form. The equation with both traces, where the terms from faces
held at an eigenvalue −1 are missing.

## The Closed Surface of Three Faces for SU(3) With the Usual Action (2026-12-19, `su3_three_faces_action.py`)

Themes: primal/dual (the faces of a closed surface multiply to 1), GC (the action on a face), Galois (the three
forms and the pieces by permutations), Langlands (the forms at the special values are named).

**The equation.** The action of a gauge field is a real number, and for SU(3) the real number on a face is
tr U + tr U⁻¹. Three faces with product 1 give

```
(tr U₁ + tr U₁⁻¹) + (tr U₂ + tr U₂⁻¹) + (tr U₃ + tr U₃⁻¹) = M
```

On the eigenvalues this is the 3 × 3 array of the previous section with every step and its reverse: the sum of
x_ij + 1/x_ij equals M. The mesh has 4 dimensions and 18 neighbours, and its top value is M = 18. One limit: a
single face has top value 6. In the coordinates u, v of the previous section the equation reads

```
(u₁ + u₂ + u₃)(v₁ + v₂ + v₃) + (1/u₁ + 1/u₂ + 1/u₃)(1/v₁ + 1/v₂ + 1/v₃) = M        200 of 200 random points
```

**The count over the group.** The formula for a closed surface had been tested for this equation at 3 faces on
p = 5 and 7 only. Every triple of SL(3, Z/p) with product 1 was now counted for p = 5, 7, 11, 13, up to 810
million elements, for both equations. The count equals p⁶[t1 + (p² + p) t2 + p³ ts] plus a constant at 32 of 32
values of M with tr U alone and at 32 of 32 with tr U + tr U⁻¹. The failure of the formula for both traces begins
at 4 faces.

**The family.** The closed walks of n steps on the mesh number c_n = 1, 0, 18, 72, 1350, 12960, 189180, … They
satisfy a recurrence of 10 shifts whose coefficients are polynomials of degree 4 in n (151 of 151 values of n;
the coefficients are stored in the script). Degree 4 means four numbers per prime, as for tr U alone, where the
recurrence has 1 shift. The leading polynomial is

```
(M − 18)(M − 2)(M + 6)(M + 9)(M² + 9M + 27)(7M² + 78M + 432)²
```

| Special value | Reading on the faces |
|---|---|
| M = 18 | every face at 1 |
| M = −9 | every face at ω, an element of the centre |
| M = −6 | every face with an eigenvalue −1, value −2 each |
| M = 2 | one face at 1 and two with an eigenvalue −1 |
| M² + 9M + 27 = 0 | two values in Q(√−3), not read yet |

The squared factor has no rational root and is taken to be a false singular point of the recurrence; this was
not tested.

**The count against the series.** For the 44 primes from 5 to 199 and every M not 0,

```
T^a(M) ≡ −17 − (c₀ + c₁/M + … + c_(p−1)/M^(p−1))   modulo p        4178 of 4178 pairs
t1(M)  ≡  −5 − (the same sum)                       modulo p        4178 of 4178 pairs
```

The pieces by the permutations of the eigenvalues: ts = p(3 − 2χ) + χ p² ([M = 0] + [M = −6]), with χ = 1 or −1 as
p is 1 or 2 modulo 3, at 4222 of 4222 pairs. The piece t2 is −6 modulo p at 4222 of 4222 pairs and varies with M
by multiples of p.

**The cards at the special values.** At a special value two of the four numbers remain and belong to a form of
weight 4. Each form below is the only one of the 4020 forms of weight 4 with rational coefficients and level up
to 2500 in the LMFDB whose a_p equals the truncated series modulo p at every prime.

| M | Card | Primes matched | Sign under the mirror symmetry | Rank |
|---|---|---|---|---|
| 18 | 114.4.a.d | 43 of 43 | −1 | 1 |
| 2 | 22.4.a.c | 43 of 43 | +1 | 0 |
| −6 | 54.4.a.d | 44 of 44 | +1 | 0 |
| −9 | 33.4.a.b | 43 of 43 | −1 | 1 |

None of the four was in the deck. The match is modulo p. The exact count carries one more term: at each special
value (t1 − p³ + 5 + a_p)/p is a whole number of size up to 8.2 √p, which is the size of the numbers of curves.
One curve from the product form, M xy(1 + xy) = (1 − x³)(1 − y³), accounts for part of it. The rest is not
identified.

**A pattern in s.** The card has a zero at the centre at the values of M where every face sits at an element of
the centre of the group: 27.4.a.a at M = 9 with tr U alone, 114.4.a.d at M = 18 and 33.4.a.b at M = −9 with the
usual action, 3 of 3. At the other special values with a form of weight 4, M = 2 and M = −6, the sign is +1, 2 of
2.

**The constant.** The return sum of the mesh at the top value is

```
W = Σ c_n / 18^n = 1.1255647722530831230904492385171437064537985407429
```

computed from the recurrence, with two extrapolations that agree to 86 digits. The terms fall as (9/4π²)/n². No
whole-number relation with coefficients up to 10⁸ joins W to L(114.4.a.d, 1)/π, with or without the square roots
of the divisors of 114. The card has L(2) = 0 and L′(2) = 2.3345731040.

**The row of the table.**

| Item | Value |
|---|---|
| Family | the sum of x_ij + 1/x_ij = M on a 3 × 3 array with rows and columns of product 1 |
| Geometry and group | mesh of 4 dimensions, 18 neighbours; folded by the 6 permutations of the eigenvalues of SU(3) |
| Degree and size | 4 numbers per prime of size p^(3/2), and further numbers of size p^(3/2) from curves |
| Transitions | M = 18, 2, −6, −9 and the roots of M² + 9M + 27 |
| At M = 18 | 114.4.a.d: conductor 114, rank 1 |
| At M = 2 | 22.4.a.c: conductor 22, rank 0 |
| At M = −6 | 54.4.a.d: conductor 54, rank 0 |
| At M = −9 | 33.4.a.b: conductor 33, rank 1 |

**The parts of the conjecture.** Degree: supported, a mesh of 4 dimensions gives a recurrence of degree 4.
Transitions: supported, each rational special value has a reading on the faces and a form of weight 4. Conductor:
the four conductors are 2 · 3 · 19, 2 · 11, 2 · 27 and 3 · 11, with no rule yet. Rank: the zero at the centre
follows the centre of the group, 3 of 3. Values: open, W is not named.

**Literature.** One search with the first terms of the series found no source for this recurrence.

**Next targets.** The curves behind the term of size p^(3/2), so that the count at the special values is exact.
The four numbers at an ordinary value of M, from counts over the field of p² elements. A name for W and for the
constant of the previous section, with the quasi-periods of the card in the search; the derivative L′(2)/π² was
tried for both and gave no relation.
The cube of the 4D mesh, 6 faces, where the formula for both traces first needs the terms from faces held at an
eigenvalue −1.

## The Four Numbers at the Top Value of a Gluon Surface (2026-12-19, `top_value_numbers.py`)

Themes: GC (the equation of the family), Langlands (the values and periods of the card).

**The four numbers.** The recurrence of the closed walks has four solutions. Replacing n by n + e in the
recurrence and keeping powers of e up to e³ gives four series c_n, c_n′, c_n″, c_n‴, and with z = 1/M (z = 1/M³
for tr U alone)

```
y0 = Σ c_n zⁿ                                          the return sum
y1 = y0 log z + Σ c_n′ zⁿ
y2 = y0 log²z / 2 + (Σ c_n′ zⁿ) log z + Σ c_n″ zⁿ
y3 = y0 log³z / 6 + … + Σ c_n‴ zⁿ
```

Their values at the top value are Y0, Y1, Y2, Y3, and Y0 is the constant W. Each was summed from the recurrence
with two extrapolations that agree to more than 140 digits.

| | tr U alone, M = 9, card 27.4.a.a | The usual action, M = 18, card 114.4.a.d |
|---|---|---|
| Y0 | 1.09218191353319949848 | 1.12556477225308312309 |
| Y1 | −6.69373820038456899229 | −2.86354121861836817685 |
| Y2 | 20.92099393545102084954 | 3.81434127390615171891 |
| Y3 | −45.05871106355730411769 | −3.77971835353188546721 |

**The relations found,** each by a search for whole-number relations at 45 digits:

| | tr U alone | The usual action |
|---|---|---|
| Y1 is a value of the card | Y1 = 9 L(1) | Y1 = L(1)/2 |
| One combination of Y2 and Y0 is a period of the card | Y2 + π² Y0 = 162 π² R | 7 Y2 + π² Y0 = −(228/13) π² R |
| Y3 follows from Y1 and Y0 | Y3 = π² Y1 + 16 ζ(3) Y0 | 21 Y3 = 3π² Y1 + 4 ζ(3) Y0 |
| Y0 against all of the above | none found | none found |

R is the real part of the integral of the form between two cusps: from 0 to 1/3 for 27.4.a.a, R =
0.01982667766695843945, and from 0 to 1/2 for 114.4.a.d, R = −0.21842735593814700038. The value L(1) is π times
an imaginary part of the same kind, up to a rational factor (18 and 76/9).

The four numbers therefore carry one free number. The card fixes Y1 and one combination of Y2 and Y0, a relation
with π² and ζ(3) fixes Y3, and Y0 = W stays free. For tr U alone the whole numbers of the third row are those of
the known family: 9, 54 and −144 give 9 Y3 = 9π² Y1 + 144 ζ(3) Y0. For the usual action the same reading gives
the whole numbers 21, 18 and −4, up to a common factor. The two rows above it agree with them: the ratio of Y2 to
π² Y0 is 6 · 9/54 = 1 and 6 · 21/18 = 7.

**A guess about W, tested.** The guess was that W has no name because the card has a zero at the centre. The
fourteen hypergeometric families with four numbers per prime were used as the test (`families`). For each, the
form at the special point was found from the walk series modulo p among 4020 forms, one match each. Eight of the
fourteen forms have a zero at the centre, and 864.4.a.a has rank 2. Of the six without a zero, the return sum is a
rational multiple of L(2)/π² in one: W = 16 L(2)/π² for the parameters 1/2, 1/2, 1/2, 1/2 and the form 8.4.a.a.
The guess fails at 1 of 6. With the free 4D mesh, where Z0 = 3 L(2)/π² for 6.4.a.a, the return sum is named in the
two cubic meshes of 4D and in none of the thirteen other families.

**Literature.** The relations of the first column agree in form with the published account of the hypergeometric
families (Bönisch, Klemm, Scheidegger and Zagier 2022), which also reports only the series for the return sum.
The identity for 8.4.a.a is a theorem of Zudilin (2018). One search with the first terms of the walk series
found no source for the family of the second column.

**Next targets.** The integral over the group in place of the flat sum over the eigenvalues, to see which of
the four numbers it brings in. The same four numbers at M = 2, −6 and −9. A rule for the rational factors 9, 1/2,
162 and 228/13.

## The Integral Over the Group at the Top Value (2026-12-19, `group_integral.py`)

Themes: GA (the weight of the group on each face), Fourier (the sum over representations), Langlands (the cards).

**The question.** The return sum W = Y0 is a flat sum over the eigenvalues. The gluon field gives each face the
weight of the group. The test asks which of the four numbers at the top value the integral over the group uses.

**The equation.** For three elements of SU(3) with product 1, the moments of the action S are

```
m_n = Σ over representations L of (1/dim L) Σ over n = k1 + k2 + k3 of  n!/(k1! k2! k3!) b_L(k1) b_L(k2) b_L(k3)
```

where b_L(k) counts the walks of k steps from 0 to L that stay in the chamber x, y ≥ 0, with the weights of V (and
of V*) as steps. Checks by hand: m_3 = 2 + 3 = 5 for tr U alone, and m_2 = 6, m_3 = 10 for the usual action.
Without the factor 1/dim L and with weights in place of representations, the same sum is the walk number c_n.
Two computations of the moments agree at 31 of 31 and 25 of 25 terms. The integral over the group at the top
value is Wg = Σ m_n / topⁿ.

**tr U alone, top value M = 9.**

| | |
|---|---|
| Moments | 1, 5, 210, 19404, 2774772, … at n = 0, 3, 6, 9, 12 |
| Recurrence | (k+1)(k+2)²(k+3) m_3k = 9 (3k−2)(3k−1)(3k+1)(3k+2) m_3(k−1), 30 of 30 |
| Against the walks | m_3k = c_3k · 12 (3k+1)(3k+2) / ((k+1)⁴ (k+2)³ (k+3)), 31 of 31 |
| Value | Wg = 1.00731766299118795859, two extrapolations agree to 140 digits |
| Closed form | Wg = 243 F − 243, with F the hypergeometric sum with −2/3, −1/3, 1/3, 2/3 above and 2, 2, 3 below, at 1 (60 digits) |
| In the sums of the walk series | 5600 Wg = −1360800 − 142398 W + 758889/π² + 1165410 S1 + 1888000 S2 |
| Against the four numbers | none found for Wg, and none for S1 (coefficients to 10⁴) |

Here a_k = c_3k/729ᵏ, W = Σ a_k, S1 = Σ a_k/(k+1) = 1.03396372482699077292 and S2 = Σ a_k/(k+2)³ =
0.12716223662726578869. The relation was found at 110 digits, and no relation exists without S2 (coefficients to
10⁸). The equation of the group integral is the equation of the walks with its parameters moved by whole numbers,
and one constant on the right side.

**The usual action, top value M = 18.**

| | |
|---|---|
| Moments | 1, 0, 6, 10, 132, 630, 6030, 45276, 429870, … |
| Recurrence | 12 shifts with polynomials of degree 6, found from 420 moments, 409 of 409 (`derive`) |
| Special values | (M − 18)(M − 2)(M + 6)(M + 9)(M² + 9M + 27): the walks' special values at 5 of 5 factors |
| Value | Wg = 1.02216289579558217490, two extrapolations agree to 125 digits |
| Against the four numbers | none found (coefficients to 10⁴) |

The walks obey a recurrence of degree 4, and the group integral needs degree 6. One search found no recurrence of
degree 4 with up to 60 shifts and none of degree 5 with up to 51 shifts, also with the first 40 terms left out
(run once, not kept in the script). The squared factor (7M² + 78M + 432)² of the walk recurrence is absent, and a
factor of degree 6 with no rational root takes its place. The first coefficient is −23 (n+3)(n+4)(n+5)²(n+6)².

**The second piece of the count at M = −6.** The count over the finite group is p⁶[t1 + (p² + p) t2 + p³ ts]. For
the usual action t2 was known modulo p. At M = −6 it is exact:

```
t2 = −2p² − (2 + 6χ) p − 6 − p (a_p(54.2.a.a) + a_p(54.2.a.b)),   χ = +1, −1 as p ≡ 1, 2 mod 3
```

at 43 of 43 primes from 7 to 199. The two forms are the curves 54.a and 54.b, and neither was in the deck. At M =
18, 2 and −9 no single form and no pair of forms of weight 2, level up to 1500 and dimension up to 2 fits (one
search, not kept in the script).

**Result.** The integral over the group is not one of the four numbers. For tr U alone it is the return sum W,
1/π² and two further sums of the same series, S1 and S2, with rational coefficients. The weight of the group
brings in numbers of the kind of W, and the named numbers Y1 and Y2 stay with the other three solutions. The
special values are those of the mesh in both cases, so the places where the card changes are read correctly from
the flat sum.

**Parts of the conjecture.** Transitions: supported, 5 of 5 special values shared. Values: the group integral at
the top value is a new number in both families, with a closed hypergeometric form in the first. Degree: the
group integral of the usual action has six numbers where the mesh has four. A guess: the two extra numbers
belong to a family of curves, the one that gives 54.a and 54.b at M = −6.

**Literature.** Not searched for this section.

**Next targets.** The two factors of the equation of degree 6, and the curve family in the second piece of the
count at every M. Names for S1 and S2 from the partner of the card 27.4.a.a, by the method that named Z1. The
second piece at M = 18, 2 and −9 with forms of larger dimension.


## A Closed Surface of Three Faces for the Group of the Standard Model (2026-12-19, `standard_model_surface.py`)

Themes: GA (the rotors of ten directions that commute with J and keep a split), Fourier (the eigenvalues as step
factors, and the fold by their permutations), Langlands (the count over the finite group as a sum over forms),
Galois (the six forms, and special values in Q(√5)).

**The group.** Ten directions carry a bivector J, the sum of the unit bivectors of five planes. The five planes
are split as 3 + 2, so the directions are split as 6 + 4. The rotors that commute with J and keep the split are
the pairs (A, B), with A unitary in 3 dimensions, B unitary in 2, and det A · det B = 1. This group is
SU(3) × SU(2) × U(1) with six elements divided out, the group of the Standard Model. Over Z/p it is the group G of
pairs of invertible matrices with det A · det B = 1.

**The equation.** Three faces close a surface, so g1 g2 g3 = 1. The action of a face is tr g + tr g⁻¹ in the
five dimensions, with tr g = tr A + tr B, as in the usual action for SU(3) in the sections above. The equation
is: the sum of the action over the three faces equals M. The top value is M = 30, where every face is 1. One
limit: with B = 1 and det A = 1 a face is a face of SU(3) plus the constant 4, so the equation restricts to the
equation of SU(3) at M − 12.

**The mesh.** The eigenvalues form an array of 3 rows (faces) and 5 columns (eigenvalues). Every row has product
1, because det g = 1, and every column has product 1, because the product of the faces is 1.

```
x11 x12 x13 | x14 x15        15 entries, 7 independent conditions: 8 dimensions
x21 x22 x23 | x24 x25        a step multiplies one entry by a step factor: 30 neighbours
x31 x32 x33 | x34 x35        equation: the sum of x + 1/x over the 15 entries equals M
```

This is the mesh of five eigenvalues with product 1. Every split of the ten directions has this mesh, and the
unsplit ten directions, SU(5), have it too. The split enters through the fold: the 12 permutations of the first
three columns and of the last two, against all 120 for SU(5).

**The count.** The eigenvalues of a face lie in Z/p or in the fields of p² and p³ elements. The block of 3 has
three forms, written a (three eigenvalues in Z/p), b (one, and a pair), c (a triple). The block of 2 has two
forms, s (two in Z/p) and n (a pair). T^w(M) is the number of triples with product 1 and action M in the form w.

```
count over G  =  p⁸ · Σ over the six forms w of  k3(w) k2(w) T^w(M)  +  a constant

k3:   a  (p+1)(p²+p+1)/6       b  −(p³−1)/2       c  (p−1)(p²−1)/3
k2:   s  (p+1)/2               n  −(p−1)/2
```

In pieces, the count is p⁸ times the sum of six pieces with the weights {1, p² + p, p³} × {1, p}. The weights
1, p² + p, p³ are those of the count over SL(3, Z/p), and 1, p are those of SL(2, Z/p). The formula was derived
by hand from the count over a group by its representations, and then tested against a direct count.

| Check | Result |
|---|---|
| Each block alone, with its determinants fixed: direct count = forms + a constant | 1328 of 1328 entries, at p = 5 and 7, for tr g alone and for tr g + tr g⁻¹ |
| The constants of the blocks | p⁷ (p−1)² (p+1)(p²+p+1)(p³−p−1) for 3 × 3 and p³ (p²−1) for 2 × 2 |
| The group G: direct count = p⁸ · (six forms) + a constant | 24 of 24 values of M, at p = 5 and 7, both actions |
| The total of the direct count | equal to the square of the order of the group, in every case |

The direct count takes one matrix from each class and every second matrix, and so covers every triple with product 1:
1.1 · 10¹⁵ triples of 3 × 3 matrices at p = 7.

**The walks.** The number of closed walks of n steps on the mesh, starting at the top, is

```
c_n = 1, 0, 30, 60, 2610, 16920, 417000, 5115600, 106844850, 1822506000, …
```

Checks by hand: c_2 = 30, the number of neighbours. c_3 = 60: a closed walk of three steps moves the three
entries of one column, in 5 columns, 2 senses and 3! orders. Two computations agree at 20 of 20 terms. The form
with every eigenvalue in Z/p satisfies T(M) ≡ −29 − Σ c_j / M^j (j < p) modulo p at 46 of 46 values of M, p = 7,
11, 13, 19. The 29 is the number of neighbours less one, as 17 is for SU(3).

**The family.** The recurrence of the walk numbers was searched modulo the prime 2³¹ − 1, for the mesh of 3 rows
and F columns. The degree is the degree in n of the coefficients, and for F = 3 it is the number of numbers per
prime.

| Eigenvalues F | Dimensions | Neighbours | Smallest degree | Shifts at that degree | Whole-number special values |
|---|---|---|---|---|---|
| 2 | 2 | 12 | 2 | 3 | 12, −4, −6 |
| 3 | 4 | 18 | 4 | 10 | 18, 2, −6, −9 |
| 4 | 6 | 24 | 10 | 48 (18 shifts at degree 15) | 24, 8, 6, −3, −8, −10, −12 |
| 5 | 8 | 30 | not found | none with 2600 walk numbers | predicted below |

For F = 5 the search covered the degrees 4 to 19 with 900 walk numbers, and the degrees 16, 20, 24, 28, 32, 36,
40 and 48 with 2600, up to 2516 unknowns. The smallest recurrence has 12 unknowns for F = 2, 55 for F = 3 and 304
for F = 4. For F = 2 the mesh is the triangular net with every step taken twice, and its special values are twice
6, −2 and −3.

**Special Values From the Critical Points.** A point of the mesh is critical when no step changes the action to
first order: x_ij − 1/x_ij = r_i + c_j for some numbers r_i and c_j. The values of the action at the critical
points were found over Z/p at p = 61, 181, 241, 421, where the roots of 1 of orders 3, 4 and 5 lie in Z/p.

| Mesh | Whole-number roots of the recurrence that are critical values | Critical values that are not roots |
|---|---|---|
| F = 2 | 3 of 3 | none |
| F = 3 | 4 of 4 | 0 |
| F = 4 | 7 of 7 | 0 |

The prediction for the mesh of the Standard Model group follows. The whole numbers that are critical values at
all four primes are

```
30, 16, 14, 12, 6, 3, −2, −4, −6, −10, −12, −13, −15
```

| Where the faces sit | Values of M | Found |
|---|---|---|
| Every face at one of the six elements (a·1, b·1), a³ = 1, b² = 1, with a the same on the three faces | 30, 14, 3, −13 | 4 of 4 |
| Every eigenvalue 1 or −1 | 30, 14, 6, −2, −10 | 5 of 5 |
| Every face at the same element of order 3 | 12, −15 | 2 of 2 |
| Every face at a fifth root of 1 times 1 | 5 ± 5√5 and (−15 ± 5√5)/2 | 16 of 16 roots modulo p |

The values 16, −4, −6 and −12 are not yet traced to their points. The number of critical values in Z/p is 19, 19,
21 and 20 at the four primes. The six elements are the centre of SU(3) × SU(2), which the Standard Model group
identifies with the sixth roots of 1 in U(1). The fifth roots of 1 times 1 lie in the same circle of the group,
the turns that commute with everything, and they are the centre of SU(5).

**The Six.** The integral over the compact group is the same for the product SU(3) × SU(2) × U(1) and for the
Standard Model group, because the action is a function on the quotient and the third face is fixed by the first
two. Over Z/p the two counts differ. An element of G comes from the product group when det A is a sixth power,
and for p ≡ 1 modulo 6 the count over the product group is 36 times the part of the count over G in which det A1
and det A2 are sixth powers. The form with every eigenvalue in Z/p was sorted by the 36 classes of (det A1, det
A2) modulo sixth powers:

| p | Largest difference of a class from the mean | 36 times the class of sixth powers against the whole |
|---|---|---|
| 7 | 1.45 p^(7/2) | 18 percent apart |
| 13 | 4.56 p^(7/2) | 3.9 percent |
| 19 | 4.25 p^(7/2) | 0.8 percent |

The six therefore shows in the arithmetic, as pieces of the count twisted by characters of order dividing 6 on
the determinants, and it does not show in the integral.

**The row of the table.**

| | |
|---|---|
| Family | the sum of tr g + tr g⁻¹ over three faces with product 1 equals M; the mesh of five eigenvalues, 3 × 5 |
| Geometry | 8 dimensions, 30 neighbours, top value 30 |
| Group | pairs (A, B) with det A · det B = 1; the fold is by the permutations of 3 and of 2 columns |
| Size | p^(7/2), from the dimension 7 of the solutions at fixed M; the classes of determinants differ at this size |
| Numbers per prime | not determined; above 10, the value for four eigenvalues, by the growth 2, 4, 10 (an estimate) |
| Transitions | predicted: 13 whole numbers and the four numbers in Q(√5) above |
| Cards, conductor, rank | not determined |

**Parts of the conjecture.** Group: the count over the group is the count of one mesh folded by the permutations
that the group allows, 24 of 24. Two groups with the same mesh differ in the fold alone. Transitions: on the
meshes of 2, 3 and 4 eigenvalues the whole-number special values are critical values of the action, 14 of 14.
Degree: the smallest degree is 2, 4, 10 on meshes of dimension 2, 4, 6, so a tied mesh has more numbers per prime
than its dimension from four eigenvalues on. Prediction: the special values of the Standard Model row are written
above before the family is known.

**Literature.** The Standard Model group as a quotient by six elements is known, and local physics does not see
the quotient (Tong, [arXiv:1705.01853](https://arxiv.org/abs/1705.01853)), which agrees with the integral above.
Counts of triples with product 1 in GL(n) over a finite field with fixed classes are known (Hausel and
Rodriguez-Villegas, [arXiv:0810.2076](https://arxiv.org/abs/0810.2076), and later work). No source was found for
the count with a condition on the sum of the traces, or for its reduction to a mesh of eigenvalues.

**Next targets.** The mesh of four eigenvalues is within reach: its recurrence is found modulo one prime, and it
is the mesh of the group that remains at everyday energies, SU(3) × U(1) with three elements divided out, which
is the pairs (A, b) with det A · b = 1 on a split 6 + 2 of eight directions. Its row and its cards at the seven
special values are the next count. For the mesh of five eigenvalues the recurrence needs more than 2600 walk
numbers, and the six pieces of the count are the other way in: each piece at more primes, sorted by the fold.
The other splits of ten directions (8 + 2, 4 + 4 + 2 and the unsplit 10) share the mesh and are predicted by the
same formula with another fold.

## Adding a Face Multiplies: The Power Rule (2026-12-19, `face_power_rule.py`)

Themes: Fourier (the transform over the group turns a product into a power), Langlands (the characters of the
group label the terms), Galois (the three forms of the eigenvalues), primal/dual (the tie of a closed surface).

**The question.** The counts on gluon surfaces were made one surface at a time, and the reduction to a mesh of
eigenvalues failed at 4 and 5 faces with the usual action. The question is what adding a face does to the count.

**The rule for a free field.** The equation u₁ + … + uₙ = M ties the directions by a sum. With ψ(a) = e^(2πi a/p),

```
count(n, M) = (1/p) Σ_t K(t)ⁿ ψ(−tM),        K(t) = Σ_x ψ(t(x + 1/x))
```

By hand at p = 3: K(0) = 2 and K(1) = K(2) = −1, so count(1, 2) = (2 − ω − ω²)/3 = 1, the solution x = 1. Adding
a direction multiplies by K(t). The rule holds at 104 of 104 values of M, for 1 to 4 directions at p = 3, 5, 7,
11. The sum K(t) is the Kloosterman sum.

**The rule for a gauge field.** A closed surface ties its faces by a product, g₁ ⋯ g_F = 1. The transform over
the group gives one number for each character χ, and F faces raise it to the power F:

```
count(F, M) = (|G|^(F−1)/p) Σ_t Σ_χ χ(1)^(2−F) c_χ(t)^F ψ(−tM),      c_χ(t) = (1/|G|) Σ_g ψ(t·a(g)) χ(g)*
```

Here a(g) is the action of one face. One limit: for F = 1 the sum over χ of χ(1) c_χ is the function at g = 1, and
the count is 1 at M = a(1). Every character of GL(3, Z/p) is a combination of three kinds, one for each form of
the eigenvalues, and c_χ is then a sum over the eigenvalues of one face alone. The table of the combinations is in
the script.

| Check, SL(3, Z/p) at p = 5 and 7 | F = 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| The rule against the direct count, tr U + tr U⁻¹ | 12 of 12 | 12 of 12 | 12 of 12 | 12 of 12 | 12 of 12 | 12 of 12 |
| The rule against the direct count, tr U alone | 12 of 12 | 12 of 12 | 12 of 12 | 12 of 12 | 12 of 12 | 12 of 12 |
| The mesh of eigenvalues alone, up to a constant, tr U + tr U⁻¹ | 12 of 12 | 12 of 12 | 12 of 12 | 10 of 12 | 4 of 12 | 2 of 12 |
| The mesh of eigenvalues alone, up to a constant, tr U alone | 12 of 12 | 12 of 12 | 12 of 12 | 12 of 12 | 12 of 12 | 12 of 12 |

The rule is exact at 144 of 144 values of M, with no constant left over. The arithmetic is exact, in Z/l for a
prime l above 10⁴⁵ that holds the roots of 1. Six faces is the surface of a cube.

**The element.** The sum over the three eigenvalues of one face, with product 1, is an average of products of
three Kloosterman sums with a twist, K(t; e) = Σ_x ψ(t(x + 1/x)) θ_e(x) with θ_e a character of the units of Z/p:

```
Σ over x₁x₂x₃ = 1 of ψ(t·a(x)) θ(x)*  =  (1/(p−1)) Σ_a K(t; a − u) K(t; a − v) K(t; a)        332 of 332
```

The free field uses K(t) with no twist, raised to the number of directions. The gauge field uses the same sum with
twists, raised to the number of faces. The walks on the meshes were already counted this way: the walk number is
n! times the sum over r of the F-th power of one series, the count of the walks of one column that end at r
(`standard_model_surface.py`).

**Why the mesh alone fails.** The mesh of eigenvalues is the rule with every label treated as having three
different entries. The labels with equal entries belong to characters of other sizes: 1, p² + p and p³ for three
equal entries, p² + p + 1 and p(p² + p + 1) for two. With tr U + tr U⁻¹ their terms agree with the mesh up to a
constant at F = 1, 2 and 3 and differ from F = 4 on. With tr U alone they agree at every F tried.

**Faces and eigenvalues change places.** The mesh term for F faces of SU(3) is an array of F rows and 3 columns,
with every row and column of product 1. It is the array of 3 faces of SU(F) turned on its side. The recurrences
of `standard_model_surface.py` therefore give the mesh term for 2, 3 and 4 faces of SU(3): degree 2, 4 and 10.
The mesh of the Standard Model group, 3 rows and 5 columns, is also the mesh of five faces of SU(3).

**Parts of the conjecture.** Degree: on a closed surface the count for F faces is fixed by the one-face sums,
and the numbers per prime at each F are not yet read off from their powers. Group: the group enters as the list
of its characters, each with one face sum. Prediction: the rule was fixed on 1 to 5 faces and then run at 6
faces, where it equals the direct count at 24 of 24.

**Literature.** The count of products in a group by its characters is classical (Frobenius). The one-face sum over
the whole group for this action is the matrix Kloosterman sum (Erdélyi and Tóth,
[arXiv:2109.00762](https://arxiv.org/abs/2109.00762)), and the powers of Kloosterman sums carry L-functions
(Yun, [arXiv:1308.3920](https://arxiv.org/abs/1308.3920)). No source was found that applies them to the action of
a gauge field on a closed surface.

**Next targets.** The mesh of the 4D field is not one closed surface: each face lies on four cubes. For a group
whose elements commute the shared faces again give a product of sums. For SU(3) the rule that joins neighbouring
cubes is the open piece. On a single surface, the L-function of the term with three equal labels is a power of the
sum over the whole group, and its numbers per prime at 4, 5 and 6 faces are the next count.

## The Partner Test for the Return Sum (2026-12-19, `top_value_numbers.py scan`)

Themes: Langlands (the card, its twists and its partner), Galois (quadratic twists).

**The guess.** The return sum at the top value of a gluon surface is the one number that the card leaves free.
The guess was that the partner of the card names it, as the partner F of 6.4.a.a named Z1.

**What was run.** The first part of the test asks whether the return sum is a period of the card or of a quadratic
twist of it: W = (fraction) · √n · π^a · X, with n squarefree below 1000 (below 400 for the families), a from −4 to
4, X a period of the card, and fractions with denominators up to 5000.

| Case | Result |
|---|---|
| tr U alone, card 27.4.a.a, against L(1), R, I | none found, 16416 trials |
| The usual action, card 114.4.a.d, against L(1), R, I | none found, 16416 trials |
| The fourteen hypergeometric families, against L(1), L(2) | 1 of 14: W = 16 L(2)/π² for 8.4.a.a |

**What was not run.** The partners of 27.4.a.a and 114.4.a.d were not built. At level 6 the partner is one
quotient of known series. At level 27 it has to be separated from five other forms and at level 114 from 55. The
literature already answers the question at level 27.

**Literature.** For the fourteen hypergeometric families the numbers at the special point are tabulated
(Bönisch, Klemm, Scheidegger and Zagier, [arXiv:2203.09426](https://arxiv.org/abs/2203.09426)). Two of them are
periods of the card and two are numbers of its partner. The return sum, called b there, is identified for level 8
alone, as a period of the card, which is the case found above. For level 27, the family of tr U alone, the entry b
divided by (2πi)³ equals W to the 10 digits given (the table was read through a fetch and not checked against the
paper). A later paper gives b for the family 1/5, 2/5, 3/5, 4/5 as the integral of the form of the card between
two special points inside the upper half-plane, and names a third companion of the card, a form with residues
(Bönisch, Golyshev and Klemm, [arXiv:2510.03939](https://arxiv.org/abs/2510.03939)). By the relations quoted
from the first paper, the return sum is the determinant of a 2 × 2 array of the periods of the card and of that
third form. Both papers were read through a fetch, in part as a summary.

**Result.** The guess fails. The partner names other numbers at the special point, and the return sum belongs to a
third object. The values of the card name the return sum in the two cases already known, 6.4.a.a for the 4D mesh
and 8.4.a.a.

**Next targets.** The two special points and the third companion for 27.4.a.a, by the method of the later paper,
which would name the return sum of the gluon surface with tr U alone. The same for 114.4.a.d, where nothing is
known. The partner numbers themselves are the slopes at the top value, the next coefficients of the four solutions
there.

## A Generator of Cells: Blocks, Their Products and Their Cards (2026-12-20, `cell_generator.py`)

Themes: Fourier (a tie by a sum is a product of transforms), Langlands (the match against the forms of the LMFDB),
Galois (the critical values of a block are the roots of one polynomial), GC (the critical points of an action).

**The question.** The power rule writes a count as a product of one-block sums. The question is whether this turns
the search into a generator: a cell is written as a list of blocks, counted without enumeration of the whole
system, and named from the LMFDB with no step by hand.

**The rule.** A system is a list of blocks. Each block has its own variables and its own action, and the blocks
are tied by one sum, action(block 1) + … + action(block k) = M. With ψ(a) = e^(2πi a/p),

```
count(M) = (1/p) Σ_t E₁(t) ⋯ E_k(t) ψ(−tM),        E(t) = Σ over the block of ψ(t · action)
```

The product of the sums E(t) is the cyclic convolution of the histograms of the blocks, so the count uses whole
numbers alone. For the block K the sum E(t) is the Kloosterman sum, and its histogram at p = 5 is checked by hand:
x + 1/x takes the values 2, 0, 0, 3 at x = 1, 2, 3, 4. A cell is written like a formula: K⁴ is the 4D mesh.

| Block | Action | Weight | Critical Values | What It Is |
|---|---|---|---|---|
| K | x + 1/x | 1 | 2, −2 | one mesh direction; E(t) is the Kloosterman sum |
| Q | z² | 1 | 0 | one square direction, a frequency squared; E(t) is the Gauss sum |
| F3 | Σ(x + 1/x), three eigenvalues with product 1 | 2 | 6, −2, −3 | one face of SU(3), tr U + tr U⁻¹; the triangular net |
| f3 | Σx, three eigenvalues with product 1 | 2 | roots of M³ − 27 | one face of SU(3), tr U alone |
| F4 | Σ(x + 1/x), four eigenvalues with product 1 | 3 | 8, 0, −8 | one face of SU(4); the body-centred cubic net |
| R4 | (Σx)(Σ1/x), four eigenvalues | 3 | 16, 4, 0 | one face of SU(4) with \|tr U\|²; the face-centred cubic net |
| f4 | Σx, four eigenvalues with product 1 | 3 | roots of M⁴ − 256 | one face of SU(4), tr U alone |
| F5 | Σ(x + 1/x), five eigenvalues with product 1 | 4 | 10, 3, 2, −6, roots of M² + 5M − 25 | one face of SU(5) |
| R5 | (Σx)(Σ1/x), five eigenvalues | 4 | 25, 9, 1, 0 | one face of SU(5) with \|tr U\|² |
| f5 | Σx, five eigenvalues with product 1 | 4 | roots of M⁵ − 3125 | one face of SU(5), tr U alone |
| S33 | Σ(x + 1/x), 3 × 3 eigenvalues, rows and columns of product 1 | 4 | 18, 2, 0, −6, −9, roots of M² + 9M + 27 | the closed surface of three faces of SU(3) |

The weight of a block is its number of free variables. The weight of a cell is the sum, and its cards are forms of
that weight. A critical point of a cell is a list of critical points of its blocks, so a special value of a cell
is a sum of critical values of its blocks.

**The scan.** The cells are the lists of blocks of weight 2 to 4, with Q at most once: 32 cells. Each is counted
at the 32 primes from 11 to 151. For each whole number M from −30 to 30 the count modulo p is compared with
c + e·a_p(f), with one constant c and one sign e for all primes that do not divide the level, for every form f of
the LMFDB with whole-number coefficients: 4020 forms of weight 4, 261 of weight 3, and the curves up to level
10000. The sign may follow a quadratic character, which is a twist of the form. Cells of weight 3 are also
compared with c + e·a_p(E)², the symmetric square of a curve. The degree of a cell is the lowest degree in j of a
recurrence of its walk numbers c_j, from 600 of them. The series Σ c_j tʲ/j! of a cell is the product of the
series of its blocks, which is the product rule with exp in place of ψ.

| Check | Result |
|---|---|
| Histograms of the 11 blocks against plain enumeration, p = 5, 7, 11 | 253 of 253 values of M |
| Product rule against enumeration of all the variables, 5 cells, p = 5, 7 | 60 of 60 |
| The rule written with the sums E(t), 4 cells, p = 7, 13 | 80 of 80 |
| Walk numbers of the blocks against the constant terms of the powers of the action, j ≤ 6 | 70 of 70 |
| Critical values over Z/p by enumeration, p = 61 and 181: each is a root of the listed polynomial | 22 of 22 sets |
| The same: each whole-number root is found | 22 of 22 sets |
| Cards known before the scan and named again by it | 11 of 11 |

The 11 known cards are 15.2.a.a for K² at M = 5, the cards 6.4.a.a, 12.4.a.a, 8.4.a.a of the 4D mesh at
M = 8, ±4, 0, the four cards of the gluon surface, 25.4.a.b for the quintic family f5, and 14.4.a.a for R5 at
M = −7, a value from the literature. The two roots of M² + 9M + 27 for S33 are critical values at some primes
and not at others (both at p = 67, one at p = 61, 73 and 181, none at p = 109).

**Cells of Weight 4.** A dagger marks a card at a value of M that is not a special value.

| Cell | Degree (Shifts) | Special Values | Cards (M: Form) |
|---|---|---|---|
| K⁴ | 4 (4) | -8, -4, 0, 4, 8 | -8: 6.4.a.a; -4: 12.4.a.a; 0: 8.4.a.a; 4: 12.4.a.a; 8: 6.4.a.a |
| K³ Q | 4 (4) | -6, -2, 2, 6 | -6: 96.4.a.e; -2: 32.4.a.a; 2: 32.4.a.c; 6: 96.4.a.b |
| K² F3 | 6 (20) | -7, -6, -3, -2, 1, 2 (2 ways), 6, 10 | 2: 5.4.a.a |
| K² f3 | 6 (20) | -1, 3, 7 | none |
| K Q F3 | 6 (9) | -5, -4, -1, 0, 4, 8 | none |
| K Q f3 | 6 (8) | 1, 5 | none |
| K F4 | 6 (14) | -10, -6, -2, 2, 6, 10 | none |
| K R4 | 6 (15) | -2, 2 (2 ways), 6, 14, 18 | 2: 6.4.a.a |
| K f4 | 6 (14) | -6, -2, 2, 6 | none |
| Q F4 | 4 (2) | -8, 0, 8 | -8: 64.4.a.d; 0: 64.4.a.c; 8: 64.4.a.b |
| Q R4 | 4 (2) | 0, 4, 16 | 0: 8.4.a.a; 4: 12.4.a.a; 16: 6.4.a.a |
| Q f4 | 4 (4) | -4, 4 | -4: 128.4.a.d; 4: 128.4.a.b |
| F3² | 4 (8) | -6, -5, -4, 3, 4, 12 | -6: 60.4.a.a; -5: 17.4.a.a; -4: 14.4.a.b; 3: 21.4.a.a; 4: 10.4.a.a; 12: 102.4.a.c |
| F3 f3 | 6 (21) | 0, 1, 9 | none |
| f3² | 4 (6) | -3, 6 | -3: 27.4.a.a; 6: 54.4.a.a |
| F5 | 4 (8) | -6, 2, 3, 10 | -6: 38.4.a.a; 2: 22.4.a.a; 3: 7.4.a.a; 10: 70.4.a.c |
| R5 | 4 (3) | 0, 1, 9, 25 | -7 †: 14.4.a.a; 1: 6.4.a.a; 9: 6.4.a.a; 25: 30.4.a.a |
| f5 | 4 (5) | 5 | 5: 25.4.a.b |
| S33 | 4 (10) | -9, -6, 0, 2, 18 | -9: 33.4.a.b; -6: 54.4.a.d; 0: 108.4.a.b; 2: 22.4.a.c; 18: 114.4.a.d |

**Cells of Weight 3.**

| Cell | Degree (Shifts) | Special Values | Cards (M: Form) |
|---|---|---|---|
| K³ | 3 (4) | -6, -2, 2, 6 | -30 †: 168.3.e.b; -18 †: 120.3.i.b; -10 †: 8.3.d.a; -6: 24.3.h.a; -3 †: 15.3.d.a; -2: 8.3.d.a; 0 †: 48.3.e.a; 2: 8.3.d.a; 3 †: 15.3.d.a; 6: 24.3.h.a; 10 †: 8.3.d.a; 18 †: 120.3.i.b; 30 †: 168.3.e.b |
| K² Q | 3 (2) | -4, 0, 4 | -12 †: 24.3.h.b; -4: 32.3.d.a; 0: 16.3.c.a; 4: 8.3.d.a; 5 †: Sym² of 200.2.a.b twisted by (5/p); 12 †: 96.3.h.b |
| K F3 | 4 (9) | -5, -4, -1, 0, 4, 8 | -1: 15.3.d.b |
| K f3 | 4 (9) | 1, 5 | 1: 7.3.b.a |
| Q F3 | 3 (3) | -3, -2, 6 | -30 †: 84.3.h.d; -6 †: 36.3.d.b; -3: 48.3.e.a; -2: 8.3.d.a; 2 †: 20.3.d.b; 6: 24.3.h.a; 22 †: 8.3.d.a |
| Q f3 | 3 (3) | 3 | -24 †: 19.3.b.a; -8 †: 11.3.b.a; -6 †: Sym² of 864.2.a.a twisted by (-3/p); 0 †: 27.3.b.a; 3: 16.3.c.a; 5 †: 32.3.d.a |
| F4 | 3 (2) | -8, 0, 8 | -28 †: Sym² of 700.2.a.f twisted by (5/p); -24 †: Sym² of 768.2.a.b twisted by (8/p); -17 †: Sym² of 17.2.a.a; -16 †: 48.3.e.a; -12 †: Sym² of 300.2.a.a twisted by (5/p); -10 †: Sym² of 40.2.a.a; -8: 16.3.c.a; -4 †: 12.3.c.a; -1 †: 7.3.b.a; 1 †: 7.3.b.a; 4 †: 12.3.c.a; 8: 16.3.c.a; 10 †: Sym² of 40.2.a.a; 12 †: Sym² of 300.2.a.a twisted by (5/p); 16 †: 48.3.e.a; 17 †: Sym² of 17.2.a.a; 24 †: Sym² of 768.2.a.b twisted by (8/p); 28 †: Sym² of 700.2.a.f twisted by (5/p) |
| R4 | 3 (2) | 0, 4, 16 | -8 †: 24.3.h.b; -2 †: 12.3.c.a; 1 †: 15.3.d.b; 4: 12.3.c.a; 8 †: 8.3.d.a; 16: 12.3.c.a; 20 †: Sym² of 20.2.a.a |
| f4 | 3 (4) | -4, 4 | -28 †: 8.3.d.a; -12 †: 40.3.e.a; -4: 8.3.d.a; -3 †: 7.3.b.a; 0 †: 16.3.c.a; 3 †: 7.3.b.a; 4: 8.3.d.a; 12 †: 40.3.e.a; 28 †: 8.3.d.a |

**Cells of Weight 2.** Each whole number M away from the special values gives a curve. The values of M with no
match are the special values and the values where no curve of level up to 10000 fits.

| Cell | Degree (Shifts) | Special Values | Curves at Whole M | Lowest Levels |
|---|---|---|---|---|
| K² | 2 (2) | -4, 0, 4 | 54 of 61 | 15.2.a.a at M = -16; 21.2.a.a at M = -3; 24.2.a.a at M = -8 |
| K Q | 2 (2) | -2, 2 | 57 of 61 | 24.2.a.a at M = -1; 32.2.a.a at M = -6; 40.2.a.a at M = -18 |
| F3 | 2 (3) | -3, -2, 6 | 54 of 61 | 14.2.a.a at M = -10; 20.2.a.a at M = -4; 30.2.a.a at M = 1 |
| f3 | 2 (3) | 3 | 50 of 61 | 14.2.a.a at M = -1; 19.2.a.a at M = 2; 26.2.a.a at M = 1 |

**Rules Measured.**

| Rule | Cases |
|---|---|
| A cell of one kind of block, with or without Q, has degree equal to its weight. | 22 of 22 |
| A cell of two kinds of block has a higher degree: 4 at weight 3 and 6 at weight 4. | 10 of 10 |
| Weight 4, degree 4: a card at each special value. | 38 of 39 |
| Weight 4, degree 6: a card at a special value reached in one way. | 0 of 35 |
| Weight 4, degree 6: a card at a special value reached in two ways. | 2 of 2 |
| Weight 4: a card at a whole number that is not a special value. | 1, in 19 cells |
| The card of K⁴ at M is the card of Q R4 at (M/2)². | 3 of 3 |

The one special value of degree 4 with no card is M = 0 for R5, where the action (Σx)(Σ1/x) is a product of two
factors. The one card away from a special value is 14.4.a.a for R5 at M = −7, which is the point found by
Candelas, de la Ossa, Elmi and van Straten. The two cards of mixed cells are 5.4.a.a for K² F3 at M = 2, which is
both 4 − 2 and −4 + 6, and 6.4.a.a for K R4 at M = 2, which is both 2 + 0 and −2 + 4. The card 6.4.a.a appears in
four cells: K⁴ at ±8, R5 at 1 and 9, Q R4 at 16, and K R4 at 2.

**New for the Repository.** The gluon surface S33 has a fifth card, 108.4.a.b at M = 0. Two faces of SU(3) that
are not tied, F3², carry a card at each of their six special values, and one face of SU(5), F5, at each of its
four. The forms of weight 4 named here and not held before are 5.4.a.a, 7.4.a.a, 10.4.a.a, 14.4.a.a, 14.4.a.b, 17.4.a.a, 21.4.a.a, 22.4.a.a, 30.4.a.a, 32.4.a.c, 38.4.a.a, 54.4.a.a, 60.4.a.a, 64.4.a.b, 64.4.a.c, 64.4.a.d, 70.4.a.c, 96.4.a.e, 102.4.a.c, 108.4.a.b, 128.4.a.d. The forms of weight 3 are
7.3.b.a, 11.3.b.a, 15.3.d.a, 19.3.b.a, 20.3.d.b, 24.3.h.b, 32.3.d.a, 36.3.d.b, 40.3.e.a, 48.3.e.a, 84.3.h.d, 96.3.h.b, 120.3.i.b, 168.3.e.b. These are new to the repository and are entries of the LMFDB.

**Parts of the Conjecture.** Degree: supported, with a rule. The numbers per prime equal the weight for cells of
one kind of block (22 of 22) and exceed it for mixed cells (10 of 10). Transitions: supported. The special values
are the sums of critical values of the blocks, and the cards of weight 4 lie on them at 40 of 41. Fingerprint:
the cells K⁴ and Q R4 share their three cards under M → (M/2)², which makes them a candidate pair for a duality.
Their exact quantities were not compared. Group: each block is a group with a representation, and the cards
change with the representation: F3², f3² and S33 are three different rows for SU(3). Conductor, values and rank:
not computed for the new cards. Prediction: none was made before the fact. The whole-number special values were
listed before the match. The sums of complex critical values were added after the first scan showed the card of
f3² at M = −3, and the rule for mixed cells was read from the scan.

**Literature.** Powers of the Kloosterman sum are known to carry L-functions, including 6.4.a.a (Yun,
[arXiv:1308.3920](https://arxiv.org/abs/1308.3920); Fresán, Sabbah and Yu,
[arXiv:2006.02702](https://arxiv.org/abs/2006.02702); Broadhurst,
[arXiv:1604.03057](https://arxiv.org/abs/1604.03057)). The forms at the special values of a single family of
this kind are computed family by family (Candelas, de la Ossa and van Straten,
[arXiv:2104.07816](https://arxiv.org/abs/2104.07816)). The cell R5 is the family of Hulek and Verrill, and its
card at M = −7 is known ([arXiv:1912.06146](https://arxiv.org/abs/1912.06146)). No source was found for a table
generated from blocks, or for the rule that separates mixed cells. The degree of a sum of two independent families
is a matter of the convolution of their local systems, and that literature was not searched.

**Next Targets.** The new cards enter the deck through `mining/cards.py`. The six numbers per prime of a mixed
cell are identified by counts over the fields of p² and p³ elements. The correspondence between K⁴ and Q R4 is
written as a change of variables. The scan extends to weight 5 and 6, to arrays of 3 × 4 eigenvalues, and to
blocks with different coupling, E(λt).

## The Rule for One Edge, and the Tetrahedron Reduced Edge by Edge (2026-12-20, `edge_rule.py`)

Themes: GA (rotor, reverse, scalar part, norm), Fourier (a sum over one rotor), primal/dual (the unknowns on edges
in place of the faces with a tie), Langlands (the cards of the reduced equation).

**The question.** The counts on closed surfaces put one group element on each face and tied the faces by a
product. On the mesh the unknowns sit on edges, and an edge is shared by several faces. The question is what the
sum over one edge leaves behind.

**Rotors.** A step factor x is a rotor R of one plane and 1/x is its reverse, so x + 1/x is twice the scalar
part, 2⟨R⟩. The Kloosterman sum is the sum of ψ(t·2⟨R⟩) over the rotors of one plane. The rotors of 3D are
R = a + b e₂₃ + c e₃₁ + d e₁₂ with R R̃ = a² + b² + c² + d² = 1. They are the group SU(2), and over Z/p there are
p³ − p of them. Write k_n(m) for the number of x ≠ 0 with x + n/x = m.

**The rule for one edge.** Let X be an even multivector of 3D, not 0, with norm n = X X̃. Then

```
number of rotors R with 2⟨X R⟩ = m   =   p · k_n(m) + p² − p
Σ over R of ψ(t · 2⟨X R⟩)            =   p · Σ over x of ψ(t(x + n/x))         for t ≠ 0
```

For X = 0 every rotor gives m = 0. The limit X = 1 is the count of the rotors by scalar part. At p = 5 the 120
rotors number 30, 20, 25, 25, 20 at 2⟨R⟩ = 0, 1, 2, 3, 4, and k₁ is 2, 0, 1, 1, 0. The sum over one rotor is
therefore p times the Kloosterman sum with the norm of X as its second argument.

**The tetrahedron.** A rotor sits on each of the 6 edges, a face carries the product of its 3 edges, and the
equation is: the sum over the 4 faces of 2⟨U_f⟩ equals M. Fixing the gauge leaves three rotors A, B, C, and
T(M) is the number of them with 2⟨A⟩ + 2⟨B⟩ + 2⟨C⟩ + 2⟨ABC⟩ = M. Each step collects what one rotor touches into
one X and applies the rule.

```
C:   2⟨C⟩ + 2⟨ABC⟩   = 2⟨(1 + AB) C⟩        norm of 1 + AB   =  2 + 2⟨AB⟩
B:   2⟨B⟩ + 2⟨AB⟩/x  = 2⟨(1 + A/x) B⟩       norm of 1 + A/x  =  1 + 2⟨A⟩/x + 1/x²
A:   the rotors with 2⟨A⟩ = a number p · k₁(a) + p² − p

T(M) = p³ W(M) + p³(p − 1) Y(M) + lower terms,     Y(M) = (p − 1)(p − 2) + p(p − 1)[M = 0]
W(M) = number of (w, x, y), none 0, with  (w + 1/w)(1 + 1/(xy)) + x + 2/x + y + 1/y + 1/(x²y) = M
     = number of (w, x, v), none 0, with  (1 + 1/v)(w + 1/w + x + (v + 1)/x) = M           (v = xy)
```

The equation of W is a square net with unequal steps, 1 and v + 1, summed over v. The lower terms are whole-number
polynomials in p with separate values at M = 0, 1 and −1, and they are written out in the script.

| Check | Result |
|---|---|
| The rotors of 3D by scalar part, p = 3 to 13 | 39 of 39 values of m |
| The rule for one edge, every X in (Z/p)⁴ for p = 3, 5, 7, 11, norm 0 included | 181,226 of 181,226 values of m |
| The tetrahedron with every field enumerated at p = 3, 191,102,976 fields, against \|G\|³ T(M) | 3 of 3 values of M |
| T(M) counted over (A, B, C) against the reduction from W(M), p = 3 to 13 | 39 of 39 values of M |
| The two forms of the equation of W | 39 of 39 |
| 2W(M) − (p + 1) T₄(M) − (p − 1) T′₄(M) is one constant for M other than 0, 1, −1 | 24 of 24 |
| The cards of W against the cards of the block F4, at the 32 primes from 11 to 151 | the same card at 18 of 18 values of M, none elsewhere |

T₄ and T′₄ are the counts of four step factors with product 1, in Z/p and among the p + 1 elements of norm 1 of
the field of p² elements. They are the two meshes of eigenvalues of the four-face surface in `gluon_surface.py`.

**What It Shows.** The tetrahedron is the closed surface of four faces of SU(2), which was counted from its faces
on 19 December 2026. Its row is that row, the block F4 of the generator, with the cards 16.3.c.a at M = ±8,
12.3.c.a at ±4, 48.3.e.a at ±16 and 7.3.b.a at ±1. The route is new. It uses no tie between faces and no
characters of the group. Each step is the same rule, and each step leaves one more step factor and a norm.

**Parts of the Conjecture.** Fingerprint: the equation of W and the mesh of four step factors with product 1
are two equations with the same cards (18 of 18) and with counts tied exactly (24 of 24). Degree and transitions:
those of the block F4.

**Literature.** The integral over one edge of a gauge mesh is standard in lattice gauge theory, and for SU(2) it
is a Bessel function of the norm of what the edge touches (Li and Meurice,
[hep-lat/0501023](https://arxiv.org/abs/hep-lat/0501023)). The rule over Z/p is its counterpart with the
Kloosterman sum in place of the Bessel function. One search found no source for the rule over Z/p or for the
reduction of a mesh by it.

**Next Targets.** The rule for one rotor of SU(3): the sum depends on more than the norm of X, and the
quantities are found by counting. Two tetrahedra that share a face, which is the smallest mesh that is not one
closed surface. The cubes of the 3D mesh, where each edge lies on four faces.

## The Return Sum at Every Special Value of the Cells of Weight 4 (2026-12-20, `return_sum_scan.py`)

Themes: Fourier (the return sum as a series in 1/M), GC (the differential equation of a cell, from its
recurrence), Langlands (the values of the card), Galois (the card at M and at −M of a cell with a square direction
are twists of each other).

**The question.** The generator gives a card at 38 special values of the 11 cells of weight 4 and degree 4, and at
one value that is not special. The return sum at the top value of a gluon surface is not a value of its card. The
question is at which of the 39 points the return sum is a value of the card found there.

**The return sum.** The closed walks c_j of a cell give the series y0(z) = Σ c_j zʲ with z = 1/M. The return sum
at M is y0(1/M)/M, the average of 1/(M − action) over the cell. For a cell with a square direction Q the numbers
are C(2j, j) c_j with z = 1/(4M), and y0/√M is the average of 1/√(M − action). The series converges down to the
top value. Below it the series is continued along a path just above the real axis of z, and the return sum then
has a real part and an imaginary part. The tables list y0, which is M times the return sum, or √M times it for a
cell with Q. At M = 0 they list the return sum itself.

**The place of a point.** An edge is the outermost special value on its side, where the return sum is real. An
interior point lies past an edge, and the return sum has two parts there. A regular point is not a special value.
The 39 points are 18 edges, 20 interior points and 1 regular point.

**The method.** The walk numbers of a cell are whole numbers, computed by multiplying the series of its blocks.
The recurrence of degree 4 is the kernel of a whole-number matrix built from them, and the walk numbers kept out
of the fit obey it. The recurrence Σ P_k(n) c_(n−k) = 0 is the differential equation Σ zᵏ P_k(θ + k) y0 = 0 with
θ = z d/dz. The equation is followed by Taylor steps at 60 digits. At a special point the value is the limit
along the imaginary direction, taken by Richardson extrapolation with the terms hᵐ and hᵐ log h removed. At M = 0
the variable is u = 1/z, and for a cell with Q the removed terms are powers of √u. The values hold to 46 digits
at the two points M = 0 of the cells with Q and to 48 digits or more elsewhere.

**The test.** Each part is tried as (fraction) √n πᵃ X, with n squarefree below 1000, a from −4 to 4, fractions of
denominator up to 5000, and X one of four numbers of the card: L(1), L(2), and its two periods between cusps, R
(real) and I (imaginary). The periods of the quadratic twists of the card are multiples of these of the same
shape. A match is required to 40 digits, or to the digits of the value less 3.

| Check | Result |
|---|---|
| The exact walk numbers of the blocks against the constant terms of the generator, j = 0 to 6 | 10 of 10 blocks |
| The recurrence found for S33 against the stored recurrence of `su3_three_faces_action.py` | equal |
| K⁴ at M = 8: the return sum against Z0 = 3 L(6.4.a.a, 2)/π² | 39 digits |
| K⁴ at M = 4: the real part against the known principal value, 3 L(12.4.a.a, 2)/π² | found by the test, 40 digits |
| K⁴ at M = 0: the imaginary part against the known 4 L(8.4.a.a, 1)/π | found by the test, 40 digits |
| Q R4 at M = 16, 4, 0 against K⁴ at M = 8, 4, 0 | the same numbers at 3 of 3 |

**The Table.** L(1), L(2), R and I are numbers of the card in the same row.

| Cell | M | Card | L(card, 2) | Place | Real part | Imaginary part |
|---|---|---|---|---|---|---|
| K⁴ | −8 | 6.4.a.a | not 0 | edge | 24 L(2)/π² = 1.239467121848… | 0 |
| K⁴ | −4 | 12.4.a.a | not 0 | interior | 12 L(2)/π² = 1.136142970073… | −0.714713286428…, no name |
| K⁴ | 0 | 8.4.a.a | not 0 | interior | 0 | 4 L(1)/π = 0.451364289161… |
| K⁴ | 4 | 12.4.a.a | not 0 | interior | 12 L(2)/π² = 1.136142970073… | 0.714713286428…, no name |
| K⁴ | 8 | 6.4.a.a | not 0 | edge | 24 L(2)/π² = 1.239467121848… | 0 |
| K³ Q | −6 | 96.4.a.e | not 0 | edge | 1.115360583940…, no name | 0 |
| K³ Q | −2 | 32.4.a.a | 0 | interior | −2 √2 L(1)/π = 0.944445468653… | −0.426360262545…, no name |
| K³ Q | 2 | 32.4.a.c | not 0 | interior | 4 √2 L(2)/π² = 0.944445468653… | 0.426360262545…, no name |
| K³ Q | 6 | 96.4.a.b | 0 | edge | 1.115360583940…, no name | 0 |
| Q F4 | −8 | 64.4.a.d | not 0 | edge | 1.087310326239…, no name | 0 |
| Q F4 | 0 | 64.4.a.c | 0 | interior | (−1/2) L(1)/π = 0.411113790229… | (−1/2) L(1)/π = 0.411113790229… |
| Q F4 | 8 | 64.4.a.b | 0 | edge | 1.087310326239…, no name | 0 |
| Q R4 | 0 | 8.4.a.a | not 0 | interior | 0 | 4 L(1)/π = 0.451364289161… |
| Q R4 | 4 | 12.4.a.a | not 0 | interior | 12 L(2)/π² = 1.136142970073… | 0.714713286428…, no name |
| Q R4 | 16 | 6.4.a.a | not 0 | edge | 24 L(2)/π² = 1.239467121848… | 0 |
| Q f4 | −4 | 128.4.a.d | not 0 | edge | 1.046427257680…, no name | 0 |
| Q f4 | 4 | 128.4.a.b | 0 | edge | 1.046427257680…, no name | 0 |
| F3² | −6 | 60.4.a.a | 0 | edge | 1.677048513257…, no name | 0 |
| F3² | −5 | 17.4.a.a | 0 | interior | (−85/6) R = 2.063599559776… | −0.935538236353…, no name |
| F3² | −4 | 14.4.a.b | not 0 | interior | 8 L(2)/π² = 0.920971775195… | −6 L(1)/π = −1.556081465625… |
| F3² | 3 | 21.4.a.a | 0 | interior | 0.498948898588…, no name | (−9/2) L(1)/π = 0.764229491397… |
| F3² | 4 | 10.4.a.a | not 0 | interior | 10 L(2)/π² = 0.894103772609… | 0.705835900325…, no name |
| F3² | 12 | 102.4.a.c | 0 | edge | 1.175969090168…, no name | 0 |
| f3² | −3 | 27.4.a.a | 0 | edge | 0.877839615334…, no name | 0 |
| f3² | 6 | 54.4.a.a | 0 | edge | 1.110789515434…, no name | 0 |
| F5 | −6 | 38.4.a.a | 0 | interior | (−57/13) R = 1.445488114093… | −0.574009779256…, no name |
| F5 | 2 | 22.4.a.a | 0 | interior | 0.303454676311…, no name | −5 L(1)/π = 0.934833318883… |
| F5 | 3 | 7.4.a.a | not 0 | interior | (147/8) L(2)/π² = 1.116258332649… | 0.816968591687…, no name |
| F5 | 10 | 70.4.a.c | 0 | edge | 1.179165126024…, no name | 0 |
| R5 | −7 | 14.4.a.a | not 0 | regular | 7 L(2)/π² = 0.652016731083… | 0 |
| R5 | 1 | 6.4.a.a | not 0 | interior | −3 L(2)/π² = −0.154933390231… | (15/2) L(1)/π = 0.529088125104… |
| R5 | 9 | 6.4.a.a | not 0 | interior | 27 L(2)/π² = 1.394400512079… | 15 L(1)/π = 1.058176250209… |
| R5 | 25 | 30.4.a.a | not 0 | edge | 1.401845687948…, no name | 0 |
| f5 | 5 | 25.4.a.b | not 0 | edge | 1.070725868430…, no name | 0 |
| S33 | −9 | 33.4.a.b | 0 | edge | 1.333872212683…, no name | 0 |
| S33 | −6 | 54.4.a.d | not 0 | interior | (27/4) L(2)/π² = 1.510952097897… | −0.712653763881…, no name |
| S33 | 0 | 108.4.a.b | 0 | interior | 0.063022065264…, no name | (−1/4) L(1)/π = 0.378077429845… |
| S33 | 2 | 22.4.a.c | not 0 | interior | (11/4) L(2)/π² = 0.420992379343… | 0.435044611309…, no name |
| S33 | 18 | 114.4.a.d | 0 | edge | 1.125564772253…, no name | 0 |

**The Tally.**

| Place | Points | A part is a card value | Every part is a card value |
|---|---|---|---|
| Interior | 20 | 20 | 6 |
| Edge | 18 | 3 | 3 |
| Regular | 1 | 1 | 1 |

The three named edges are one number, 8 Z0, at M = 8 and −8 of K⁴ and at M = 16 of Q R4, with the card 6.4.a.a.
The six interior points with every part named are M = 0 of K⁴, Q R4 and Q F4, M = −4 of F3², and M = 1 and 9 of R5.

| Rule | Cases |
|---|---|
| Off the edges with L(card, 2) ≠ 0, the real part is a fraction times L(card, 2)/π² | 12 of 12 (at M = 0 of K⁴ and of Q R4 the real part is 0) |
| At an interior point with L(card, 2) = 0, a part is named, by L(card, 1)/π or by the real period R | 7 of 7 |
| At an edge with L(card, 2) = 0, no name | 10 of 10 |
| At an edge with L(card, 2) ≠ 0, a name | 3 of 8 |
| The return sum of Q R4 at M is that of K⁴ at 2√M | 3 of 3 |

At M = 1 and M = 9 of R5 the real part of the return sum is −Z0 and Z0. The constant of the 4D mesh is therefore a
constant of the cell R5 at both of its interior special values.

**The Gluon Surface.** The cell S33 is the closed surface of three faces of SU(3) with the usual action. Its return
sum is a value of its card at the three interior special values.

| M | Card | Part | y0 | Return sum |
|---|---|---|---|---|
| 2 | 22.4.a.c | real | (11/4) L(2)/π² = 0.42099237934… | (11/8) L(2)/π² = 0.21049618967… |
| −6 | 54.4.a.d | real | (27/4) L(2)/π² = 1.51095209789… | −(9/8) L(2)/π² = −0.25182534964… |
| 0 | 108.4.a.b | imaginary | −(1/4) L(1)/π = 0.37807742984… | the same |
| 18 | 114.4.a.d | real | 1.12556477225…, no name | 0.06253137623…, no name |
| −9 | 33.4.a.b | real | 1.33387221268…, no name | −0.14820802363…, no name |

The other part at M = 2, −6 and 0 has no name. These are the first constants of the gluon surface named by its
cards. They are values of the average over the mesh of eigenvalues. The integral over the group with its weight
on each face is a different number and was not continued.

**The Rule of L(card, 2).** The idea is the user's (20 December 2026): the end of the stretch of a system is a point
of a group attached to the card, the constant has a name exactly when that point has finite order, and by the
conjecture of Beilinson and Bloch infinite order goes with L(card, 2) = 0. The tally tests the rule 'a name exactly
when L(card, 2) is not zero'. It holds at 27 of 39 points.

| | Named | Not named |
|---|---|---|
| L(card, 2) ≠ 0 | 17 | 5 |
| L(card, 2) = 0 | 7 | 10 |

- The 5 points with L(card, 2) ≠ 0 and no name are edges: K³ Q at −6 (96.4.a.e), Q F4 at −8 (64.4.a.d), Q f4 at −4
  (128.4.a.d), R5 at 25 (30.4.a.a) and f5 at 5 (25.4.a.b). The first three are mirror points. A cell with Q has one
  function at M and −M, and the card on the positive side, 96.4.a.b, 64.4.a.b or 128.4.a.b, has L(2) = 0.
- The 7 points with L(card, 2) = 0 and a name are interior: K³ Q at −2 (32.4.a.a), Q F4 at 0 (64.4.a.c), F3² at 3
  (21.4.a.a) and −5 (17.4.a.a), F5 at 2 (22.4.a.a) and −6 (38.4.a.a), S33 at 0 (108.4.a.b). The name is a multiple
  of L(card, 1)/π or of the real period R, which are not zero.
- By place: at the edges L(card, 2) = 0 goes with no name at 10 of 10, and L(card, 2) ≠ 0 goes with a name at 3
  of 8. At interior points there is a name at 20 of 20, whatever L(card, 2) is.

The place of the point decides more than L(card, 2) does. The idea of finite order was not tested directly.

**What It Shows.** The step from a card to a constant works at every interior special value tried, with no input
beyond the card: one part of the return sum is a fraction times L(card, 2)/π², L(card, 1)/π or a period. The
naming problem is a problem of the edges. Z0 is the one edge value with a name among 13 distinct edge numbers.
For the conjecture, the part 'values' is supported at the interior points (20 of 20) and contradicted at the edges
(3 of 18).

**Literature.** Values of the card at special points are in the literature for the hypergeometric families
(Bönisch, Klemm, Scheidegger and Zagier, arXiv:2203.09426) and for R5 at M = −7 (Candelas, de la Ossa, Elmi and van
Straten, arXiv:1912.06146). A split of the special values by place and a test against L(card, 2) were not found in
two searches.

**Next Targets.**

- A test of finite order at the 18 edges by counting modulo powers of p: the matrix of Frobenius at the edge,
  from the recurrence, for the 3 named edges against the 15 without a name.
- The parts without a name at the interior points, against the numbers of the partner forms.
- The same scan for the mixed cells of degree 6, starting with K R4 at M = 2, where the card is 6.4.a.a.
- The integral over the group for S33, continued to M = 2, −6 and 0.

## The Node Rule: A Name Exactly When the Twisted Card Has Rank 0 (2026-12-20, `node_rule.py`)

Themes: GC (the quadratic form of the action at a critical point), Galois (the quadratic character of a singular
point), Langlands (the twisted card and the order of its L-function at the centre), Fourier (the product over
primes of the counting test).

**The question.** The scan of the return sum left 15 of 18 edges without a name, and one part without a name at 14
of 20 interior points. The rule 'a name exactly when L(card, 2) is not zero' held at 27 of 39 points. The idea
behind that rule is the user's: the end of the stretch of a system is a point of a group attached to the card, and
the constant has a name exactly when the point has finite order. The question is which group this is, and whether
its rank decides the name.

**The node.** At a special value M the level set of a cell, action = M, has singular points, the critical points of
the action with that value. In the coordinates u = log x the action near one of them is M + Q(u) + …, with Q a
quadratic form in the 4 variables of the cell. The level set is the cone Q = 0 there, and the point is called a
node.

**The character.** Modulo p the cone Q = 0 has p³ + χ(p)(p² − p) points, with χ(p) = +1 or −1 as the determinant
of Q is a square modulo p or not. χ is the character of the node. Two cases by hand:

```
4D mesh at M = 8:   x + 1/x = 2 + u² + …  at x = 1,  Q = u₁² + u₂² + u₃² + u₄²,  determinant 1,  χ = 1
f5 at M = 5:        x₁ + … + x₅ with product 1 is 5 + (u₁² + … + u₅²)/2 + … on u₁ + … + u₅ = 0,
                    determinant 5/16,  χ(p) = +1 exactly when 5 is a square modulo p
```

**The rule.** The node ties the card to a piece of weight 2 that carries χ. The tie is a point of the group of the
card twisted by χ, written card ⊗ χ, the form with a_p replaced by χ(p) a_p. By the conjectures of Beilinson, Bloch
and Kato the rank of that group is the order to which L(card ⊗ χ, s) vanishes at s = 2. With rank 0 every point has
finite order, and the constant is a value of the card. The rule tested: every part of the return sum is a value of
the card exactly when the twisted card has rank 0. The rule with the twist was fixed before the ranks were read.

**The method.** The critical points of each block are enumerated over Z/p at the 12 primes from 37 to 83, each with
its value and the symbol of the determinant of its quadratic form. The nodes of a cell at M are the combinations
whose values add to M, and the symbol of a node is the product of the symbols of its blocks. The character is the
one quadratic character, ramified only at 2, 3, 5, 7 and the primes of the level, that fits the 12 symbols. The
twisted card is found in the table of the 4020 forms of weight 4 of the LMFDB by its a_p at the 32 primes from 11
to 151, and its rank is the analytic rank listed there.

| Check | Result |
|---|---|
| The character from the count against the determinant by hand, at the edges with one node | 15 of 15 |
| One character fits the 12 primes, at the points with nodes over Q | 29 of 29 |
| The twisted card is one form of the LMFDB | 43 of 43 twists |
| Rank 0 in the LMFDB exactly when L(card, 2) of the scan is not zero | 32 of 32 cards |

**The Table.**

| Cell | M | Card | Singular points | Character | Twisted card | Rank | Return sum |
|---|---|---|---|---|---|---|---|
| K⁴ | −8 | 6.4.a.a | 1 over Q | 1 | 6.4.a.a | 0 | every part named |
| K⁴ | −4 | 12.4.a.a | 4 over Q | χ(−4) | 48.4.a.a | 1 | a part without a name |
| K⁴ | 0 | 8.4.a.a | 6 over Q | 1 | 8.4.a.a | 0 | every part named |
| K⁴ | 4 | 12.4.a.a | 4 over Q | χ(−4) | 48.4.a.a | 1 | a part without a name |
| K⁴ | 8 | 6.4.a.a | 1 over Q | 1 | 6.4.a.a | 0 | every part named |
| K³ Q | −6 | 96.4.a.e | 1 over Q | χ(−4) | 96.4.a.b | 1 | a part without a name |
| K³ Q | −2 | 32.4.a.a | 3 over Q | 1 | 32.4.a.a | 1 | a part without a name |
| K³ Q | 2 | 32.4.a.c | 3 over Q | χ(−4) | 32.4.a.a | 1 | a part without a name |
| K³ Q | 6 | 96.4.a.b | 1 over Q | 1 | 96.4.a.b | 1 | a part without a name |
| Q F4 | −8 | 64.4.a.d | 1 over Q | χ(−4) | 64.4.a.b | 1 | a part without a name |
| Q F4 | 0 | 64.4.a.c | not nodes | — | — | — | every part named |
| Q F4 | 8 | 64.4.a.b | 1 over Q | 1 | 64.4.a.b | 1 | a part without a name |
| Q R4 | 0 | 8.4.a.a | not nodes | — | — | — | every part named |
| Q R4 | 4 | 12.4.a.a | 4 over Q | χ(−4) | 48.4.a.a | 1 | a part without a name |
| Q R4 | 16 | 6.4.a.a | 1 over Q | 1 | 6.4.a.a | 0 | every part named |
| Q f4 | −4 | 128.4.a.d | 1 over Q | χ(−8) | 128.4.a.c | 1 | a part without a name |
| Q f4 | 4 | 128.4.a.b | 1 over Q | χ(8) | 128.4.a.c | 1 | a part without a name |
| F3² | −6 | 60.4.a.a | 4 over Q(√−3) | 1, χ(−3) | 60.4.a.a, 180.4.a.d | 1, 1 | a part without a name |
| F3² | −5 | 17.4.a.a | 12 over Q(√−3) | 1, χ(−3) | 17.4.a.a, 153.4.a.d | 1, 1 | a part without a name |
| F3² | −4 | 14.4.a.b | 9 over Q | 1 | 14.4.a.b | 0 | every part named |
| F3² | 3 | 21.4.a.a | 4 over Q(√−3) | 1, χ(−3) | 21.4.a.a, 63.4.a.c | 1, 0 | a part without a name |
| F3² | 4 | 10.4.a.a | 6 over Q | χ(−3) | 90.4.a.a | 1 | a part without a name |
| F3² | 12 | 102.4.a.c | 1 over Q | 1 | 102.4.a.c | 1 | a part without a name |
| f3² | −3 | 27.4.a.a | 2 over Q(√−3) | 1, χ(−3) | 27.4.a.a, 27.4.a.b | 1, 0 | a part without a name |
| f3² | 6 | 54.4.a.a | 1 over Q | 1 | 54.4.a.a | 1 | a part without a name |
| F5 | −6 | 38.4.a.a | 5 over Q | χ(−3) | 342.4.a.d | 1 | a part without a name |
| F5 | 2 | 22.4.a.a | 10 over Q | 1 | 22.4.a.a | 1 | a part without a name |
| F5 | 3 | 7.4.a.a | 10 over Q(√−3) | 1, χ(−3) | 7.4.a.a, 63.4.a.b | 0, 1 | a part without a name |
| F5 | 10 | 70.4.a.c | 1 over Q | χ(5) | 350.4.a.r | 1 | a part without a name |
| R5 | −7 | 14.4.a.a | none | — | — | — | every part named |
| R5 | 1 | 6.4.a.a | 10 over Q | 1 | 6.4.a.a | 0 | every part named |
| R5 | 9 | 6.4.a.a | 5 over Q | χ(−3) | 18.4.a.a | 0 | every part named |
| R5 | 25 | 30.4.a.a | 1 over Q | χ(5) | 150.4.a.e | 1 | a part without a name |
| f5 | 5 | 25.4.a.b | 1 over Q | χ(5) | 25.4.a.a | 1 | a part without a name |
| S33 | −9 | 33.4.a.b | 2 over Q(√−3) | 1, χ(−3) | 33.4.a.b, 99.4.a.a | 1, 1 | a part without a name |
| S33 | −6 | 54.4.a.d | 6 over Q | χ(−3) | 54.4.a.a | 1 | a part without a name |
| S33 | 0 | 108.4.a.b | 12 over Q(√−3) | 1, χ(−3) | 108.4.a.b, 108.4.a.b | 1, 1 | a part without a name |
| S33 | 2 | 22.4.a.c | 9 over Q | χ(−7) | 1078.4.a.f | 1 | a part without a name |
| S33 | 18 | 114.4.a.d | 1 over Q | 1 | 114.4.a.d | 1 | a part without a name |

**The Tally.**

| Singular points | Points | Result |
|---|---|---|
| Nodes over Q, one character | 29 | every part named exactly when the twisted card has rank 0: 29 of 29 |
| — of these, rank 0 | 7 | every part named at 7 of 7 |
| — of these, rank 1 | 22 | a part without a name at 22 of 22 |
| Nodes over Q(√−3), two candidate characters | 7 | a part without a name and a twist of rank 1 at 7 of 7 |
| No nodes, or a singular curve | 3 | every part named at 3 of 3 |

The five exceptions of the untwisted rule with L(card, 2) ≠ 0 are edges whose character is not trivial: χ(5) at the
top values of F5, R5 and f5, and χ(−4), χ(−8) at the mirror points of the cells with Q. The twisted card has rank 1
at each. The 4D mesh at M = 8 has the trivial character and the card 6.4.a.a of rank 0, and its constant Z0 has a
name. The gluon surface at its top value M = 18 has the trivial character and the card 114.4.a.d of rank 1.

**Shared Constants.** A part without a name is, by the rule, the logarithm of a point of infinite order. Two special
values with the same twisted card of rank 1 have their points in one group of rank 1, so their two numbers and a
period of that card are tied by whole numbers. Two pairs share a twisted card, and the tie was looked for at 44
digits with whole numbers up to 20000.

```
54.4.a.a:   20 W(f3², 6) + 5√3 · Im W(S33, −6) = 324 R        residue 4.5e-44
            W(f3², 6) = 1.11078951543…,  Im W(S33, −6) = −0.71265376388…,  R = 0.049518603927…

27.4.a.a:   3 W(f3², −3) + 2 W(three faces, tr U alone, 9) = 243 R        residue 1.1e-44
            W(f3², −3) = 0.87783961533…,  W(three faces, tr U alone, 9) = 1.09218191353…,  R = 0.019826677666…
```

W is y0 of the return-sum scan, and R is the real period between cusps of the shared card from `card_periods`.
W(three faces, tr U alone, 9) is the hypergeometric sum with parameters 1/3, 1/3, 2/3, 2/3 at 1, the return sum at
the top value of the closed surface of three faces of SU(3) with tr U alone. Its node has a square determinant, by
hand. The first relation ties the gluon surface with the usual action to the cell f3², and the second ties the
gluon surface with tr U alone to the same cell. Tied: 2 of 2 pairs. The existence of each tie was predicted from
the rule, and the whole numbers were found by the search.

**The Counting Test.** At a prime p the group of the twisted card has a finite piece of
n_p = p² + p − χ(p) a_p elements, the analogue of the number of points of an elliptic curve modulo p. P(X) is the
product of n_p/p² over the primes up to X. It stays bounded for rank 0 and grows as log X for rank 1, which is the
first form of the conjecture of Birch and Swinnerton-Dyer, at weight 4. The slope is the growth of log P against
log log X from X = 10³ to X = 200,000: 0 for rank 0 and 1 for rank 1. The a_p are those of the card, which the count
of the cell gives modulo p at the 32 primes of the generator.

| Twisted card | Rank | P(10²) | P(10³) | P(10⁴) | P(10⁵) | P(2·10⁵) | Slope |
|---|---|---|---|---|---|---|---|
| 6.4.a.a | 0 | 1.183 | 1.500 | 1.455 | 1.428 | 1.383 | −0.14 |
| 8.4.a.a | 0 | 1.954 | 1.915 | 1.862 | 1.798 | 1.947 | 0.03 |
| 14.4.a.b | 0 | 2.743 | 3.317 | 3.159 | 2.710 | 3.026 | −0.16 |
| 18.4.a.a | 0 | 1.968 | 1.992 | 2.181 | 2.163 | 2.100 | 0.09 |
| 22.4.a.a | 1 | 11.040 | 19.588 | 27.538 | 31.233 | 36.079 | 1.07 |
| 25.4.a.a | 1 | 18.206 | 22.093 | 31.612 | 38.463 | 40.767 | 1.08 |
| 32.4.a.a | 1 | 11.454 | 17.486 | 24.930 | 31.729 | 33.699 | 1.15 |
| 48.4.a.a | 1 | 6.458 | 9.287 | 13.896 | 17.450 | 17.365 | 1.10 |
| 54.4.a.a | 1 | 4.832 | 10.412 | 12.313 | 16.482 | 17.537 | 0.92 |
| 64.4.a.b | 1 | 7.981 | 11.381 | 16.936 | 20.770 | 21.371 | 1.11 |
| 90.4.a.a | 1 | 3.677 | 5.171 | 8.848 | 10.564 | 10.896 | 1.31 |
| 96.4.a.b | 1 | 4.555 | 6.821 | 9.419 | 12.101 | 13.178 | 1.16 |
| 102.4.a.c | 1 | 8.041 | 8.948 | 14.701 | 18.121 | 19.782 | 1.39 |
| 114.4.a.d | 1 | 6.866 | 10.023 | 17.648 | 19.220 | 16.379 | 0.86 |
| 128.4.a.c | 1 | 3.688 | 7.298 | 8.648 | 13.680 | 14.856 | 1.25 |
| 150.4.a.e | 1 | 5.054 | 10.368 | 13.601 | 15.339 | 18.505 | 1.02 |
| 342.4.a.d | 1 | 5.180 | 10.580 | 12.544 | 14.735 | 15.582 | 0.68 |
| 350.4.a.r | 1 | 3.810 | 7.683 | 9.794 | 12.960 | 12.878 | 0.91 |
| 1078.4.a.f | 1 | 4.984 | 6.992 | 10.197 | 11.369 | 15.945 | 1.45 |

The slope is below 1/2 at 4 of 4 twisted cards of rank 0 and above 1/2 at 15 of 15 of rank 1. The three edges
chosen for the first run are K⁴ at M = 8 with 6.4.a.a (slope −0.14), R5 at M = 25 with 150.4.a.e (1.02) and f5 at
M = 5 with 25.4.a.a (1.08). The test was run for all 19 twisted cards, which are 24 pairs of a card and a
character. The lowest slope of rank 1 is 0.68, at 342.4.a.d. The run took 63 minutes.

**What It Shows.** The idea of finite order holds, with the group of the card twisted by the character of the
node. Rank 0 gives a name at 7 of 7 points and rank 1 leaves a part without a name at 22 of 22. The three steps
from a card to a constant are then a count of critical points modulo p for the character, a twist, and a rank.
They state in advance whether the constant of a system is a value of its card. A constant without a name is a new
number of a definite kind, the logarithm of a point of infinite order, and there is one such number for each
twisted card of rank 1, shared by every system that reaches that card. For the conjecture: the part 'values' holds
in the form of the rule at 29 of 29; the part 'rank' has a second reading, the rank of the twisted card decides
the name; the part 'fingerprint' holds for constants without a name in 2 of 2 pairs; and the ties are a property
predicted from the rule and then found, which is the part 'prediction'.

**Not Done.** The entry of the matrix of Frobenius at an edge, which would give the order of the one point, was not
computed. The rank of the group answers the question at the 29 points: rank 0 leaves only points of finite order,
and at rank 1 no constant has a name. For the 7 special values with nodes over Q(√−3) the character that carries
the tie was not singled out between 1 and χ(−3).

**Literature.** The thesis of W. Yang (Oxford, 2018, supervised by P. Candelas) was read on 20 December 2026. It
treats one system, the singular fibre of the quintic family, which is the cell f5 at M = 5, and it has the
mechanism of the rule for that system: the quadratic form of the node with determinant 5 and the character of 5;
the count (1 − χ(p) p T)(1 − a_p T + p³ T²), quoted from Candelas, de la Ossa and Rodriguez-Villegas; the vanishing
of L(f ⊗ χ, 2) from the sign, with L(f, 2) ≠ 0 and L′(f ⊗ χ, 2) ≠ 0 by numerics; a cycle that changes sign under
√5 → −√5, the exceptional curve of a small resolution of the node; and a criterion (Proposition 13.4.1): under the
conjecture of Beilinson and Bloch the cycle has infinite order exactly when (2πi/5)³ Σ (5n)!/(n!⁵ 5⁵ⁿ), the top value
of f5, is not a rational combination of the two periods of the form. The thesis does not test the criterion with
numbers, and it states that the construction applies to the node of any family with one parameter. The idea of
finite order reached here is therefore the mechanism of that thesis, for the quintic. Not in the thesis: a second
system, the rule tested in both directions over a table, special values with two parts, nodes over Q(√−3), and ties
between systems.

**Next Targets.**

- The 14 hypergeometric families as an independent test: the scan of 19 December 2026 found a name at 1 of 14
  top values, and the rule predicts which one from the characters and ranks.
- One generating number for each twisted card of rank 1, and every constant without a name written as a fraction
  of it plus a fraction of a period. The cards 54.4.a.a and 27.4.a.a have two constants each.
- The derivative L′(card ⊗ χ, 2) of each twisted card of rank 1, compared with the constants without a name.
- The 7 special values with nodes over Q(√−3).
- The mixed cells of degree 6, and the rule applied to a new system before its constant is computed.

## The Cell R5 Is the Four-Loop Banana Diagram (2026-12-20, `banana_r5.py`)

Themes: GA (one parameter on each line of the diagram), Fourier (a line in position space is the Bessel function
K0), primal/dual (the closed torus against its positive part), Langlands (the cards at the special values).

**The question.** The banana diagram is two points joined by several lines. With five lines of equal mass in two
dimensions it has four loops. The question is whether its integral belongs to the cell R5, what its values at the
special values of R5 are, and whether the value at M = 25 is known.

**Where the equation comes from.** With one parameter x_i on each line, mass 1 and t = p² for the momentum p that
flows through, the integral of the diagram in two dimensions is

```
I(t) = integral over x_i > 0, up to a common scale, of  (invariant measure of the torus) / ((x₁ + … + x₅)(1/x₁ + … + 1/x₅) − t)
I(t) = 16 B(t),      B(t) = integral over x > 0 of  x I0(√t x) K0(x)⁵
```

The denominator is the action of R5 minus M, with M = t. The return sum of R5 is the same integrand over the closed
torus |x_i| = 1, and the diagram is the integral over the positive part. The positive part has a boundary, so the
diagram obeys the equation of the cell with a term on the right-hand side. The closed torus gives what the
literature on these diagrams calls the maximal cut.

**Sign and limits.** On x_i > 0 the action is at least 25, by the inequality of Cauchy and Schwarz, so the integrand
is positive for t < 25 and the threshold t = 25 is the top value of the cell. The special values 1, 9 and 25 are
the squares of the sums of five signs. The limit by hand is two lines at t = 0: the action is (1 + x)(1 + 1/x), the
integral of 1/(1 + x)² over x > 0 is 1, and 2 times the integral of x K0(x)² is 1.

**The check.** Write B(t) = Σ b_j tʲ, with b_j the moment of x^(2j+1) K0(x)⁵ divided by 4ʲ j!². The recurrence of
the walk numbers of R5, Σ_k P_k(n) c_(n−k) = 0, reads Σ_k P_k(−1 − m) b_(m+k) = 0 on these moments.

| Check | Result |
|---|---|
| Two lines at t = 0, both forms | 1 and 1 |
| The moments of the diagram obey the recurrence of R5, m = 0 to 6, to 24 digits | 7 of 7 |
| The term on the right-hand side | −15/2 at m = −1 and 0 elsewhere; for I(t) it is −5! |

**The values.** B was computed to 44 digits at the four points where R5 has a card. Each was tried as a value of
the card, then with whole-number combinations of π² L(2), π³ L(1), the same with the square root of the character,
ζ(3) terms, and the torus period W of the scan.

| t | B(t) | Card | Twisted card | Torus period | The diagram |
|---|---|---|---|---|---|
| 1 | 2.51532011887066… | 6.4.a.a | 6.4.a.a, rank 0 | every part named | B = (π²/2) L(6.4.a.a, 2) = (π⁴/6) Z0 |
| 9 | 2.69232723539525… | 6.4.a.a | 18.4.a.a, rank 0 | every part named | none found |
| −7 | 2.38031234802159… | 14.4.a.a | no node | every part named | none found |
| 25 | 3.56496694412254… | 30.4.a.a | 150.4.a.e, rank 1 | a part without a name | none found |

**What It Shows.** The cell R5 is the four-loop banana diagram: its action is the denominator of the diagram, and
the moments of the diagram obey its recurrence (7 of 7). At t = 1, where the momentum equals the mass, the diagram
is π⁴/6 times Z0, the return sum of the 4D mesh at M = 8. One number is the value of both systems, because both
reach the card 6.4.a.a with a twisted card of rank 0. At the threshold t = 25 the torus period has a twisted card
of rank 1, so by the node rule it is the logarithm of a point of infinite order and has no closed form in values of
the card. The diagram itself is a second number at each special value. It is a value of the card at 1 of 4 points.

**Literature.** The identification of the four-loop banana with the family of R5 is known (Bönisch, Fischbach,
Klemm, Nega and Safari, arXiv:2008.10574; Pögel, Wang and Weinzierl, arXiv:2211.04292). The value at t = 1 is
known: it is 2M(1, 5, 1) = π² L₆(2) of Broadhurst and Mellit, proved by Zhou (arXiv:1706.08308), and it equals the
value found here. The values of the maximal cut at the points with a form of weight 4 and one of weight 2, which
include t = −7, are reported by Bönisch and others. A value at t = 25, a form of level 30 there, and the rank of
its twist were not found in three searches, one of them with the digits of B(25), 16 B(25), W and B(9).

**Next Targets.**

- The diagram at t = 9, −7 and 25 written in the five numbers of the equation at each point: the four numbers of
  the cell and one from the right-hand side.
- Other diagrams as cells: a diagram in two dimensions gives a cell whose action is the ratio of its two graph
  polynomials. The first cases are the bananas of two, three and four lines, which are cells of weight 1, 2 and 3.
- The banana with unequal masses, which is the cell R5 with unequal coupling.

## The Node Rule on the 14 Hypergeometric Families (2026-12-20, `hypergeometric_test.py`)

Themes: GA (blocks and their weights), Fourier (the count by Gauss sums), Galois (the character of the node),
Langlands (cards, twists and ranks).

**The question.** The node rule was found on the 39 special values of the 11 cells of weight 4. The test is whether
it holds on the 14 hypergeometric families, from characters and ranks alone. In the literature one of their 14
top values has a closed form.

**The families as cells.** A block with whole-number weights w₁, …, w_k of sum d is the set y₁ + … + y_k = 1. A
family is a list of blocks tied by one product:

```
product over all blocks and all i of  y_i ^ w_i  =  z
walk numbers   A_n = product of (d n)! over the blocks / product of (w_i n)! over all weights
series         y0(z) = sum of A_n zⁿ = ₄F₃(a₁, a₂, a₃, a₄; 1, 1, 1; M z),     M = product of d^d / product of w^w
top value      W = y0(1/M) = ₄F₃(a₁, a₂, a₃, a₄; 1, 1, 1; 1)
```

The 11 cells of the generator tie their blocks by a sum, and these 14 tie them by a product. The name X with the
sums of the blocks is the usual one: X3,2,2 has blocks of sums 3, 2 and 2 with all weights 1. Three of the 14 are
cells of the generator with the same walk numbers (3 of 3): f5 = X5, Q f4 = X8 and Q F4 = X4,2. The gluon surface
of three faces with tr U alone is X3,3. The family X2,2,2,2 is four blocks x + 1/x tied by a product, which is the
4D body-centred lattice, and W is its return sum at the top value.

**Where the equations come from, and the checks.**

| Equation | Source | Check |
|---|---|---|
| Walk numbers | the constant term of (y₁ + … + y_k)^(dn) on a block is (dn)!/Π(w_i n)! | equal to Mⁿ Π(a_i)_n / n!⁴ for n = 1 to 5: 14 of 14 |
| One limit by hand | the block (1, 1) alone has A_n = (2n)!/n!² and series 1/√(1 − 4z) | singular exactly at z = 1/4 = 1/M |
| The count modulo p | the number of solutions of the cell over the whole numbers modulo p, as a sum of p − 1 products of Gauss sums (Beukers, Cohen and Mellit) | equal to the trace of PARI's Euler factor at ordinary z: 336 of 336 |
| The node | at z = 1/M the level set has one node, at y_i = w_i/d; the second-order part of Σ w_i log y_i is −(d²/2) Σ (dy_i)²/w_i on Σ dy_i = 0 | its determinant is (product of d)(product of w) up to squares |
| The character | the count at z = 1/M is a_p + χ(p) p | χ(p) = ±1 at 280 of 280 (20 primes each); equal to the character of the determinant: 14 of 14 |

Three determinants by hand: X2,2,2,2 gives 2⁴ = 16, a square, and the character is trivial. X5 gives 5. X3,2,2 gives
3 · 2 · 2 = 12, which is 3 up to squares, the character χ(12).

Further checks: the card at the top value is one form of the LMFDB at 14 of 14, and so is the twisted card. L(1)
and L(2) of each form, from 1000 coefficients and the sign of its mirror symmetry, agree with PARI to 40 digits at
17 of 17 cards. Rank 0 in the LMFDB goes with L(twisted card, 2) ≠ 0 at 14 of 14. The top values were computed to
55 digits by the equation of the family and agree with the plain sum to 25 digits.

**The table.** The rank of each card is in brackets. The name was tried as (a fraction) √n πᵃ X, with X among
L(1), L(2) of the card, of the twisted card and of their twists by χ(−4) and χ(−3), and the two periods between
cusps where the level is at most 216: 5 to 15 numbers for each family, to 40 digits.

| Family | Exponents | M | Card | Character | Twisted card | W | Name |
|---|---|---|---|---|---|---|---|
| X5 | 1/5, 2/5, 3/5, 4/5 | 3,125 | 25.4.a.b (0) | χ(5) | 25.4.a.a (1) | 1.070725868430155… | no name |
| X10 | 1/10, 3/10, 7/10, 9/10 | 800,000 | 200.4.a.f (1) | 1 | 200.4.a.f (1) | 1.033797388365786… | no name |
| X2,2,2,2 | 1/2, 1/2, 1/2, 1/2 | 256 | 8.4.a.a (0) | 1 | 8.4.a.a (0) | 1.118636387164187… | 16 L(8.4.a.a, 2)/π² |
| X3,3 | 1/3, 1/3, 2/3, 2/3 | 729 | 27.4.a.a (1) | 1 | 27.4.a.a (1) | 1.092181913533199… | no name |
| X3,2,2 | 1/3, 1/2, 1/2, 2/3 | 432 | 36.4.a.a (0) | χ(12) | 48.4.a.a (1) | 1.104571259310865… | no name |
| X4,2 | 1/4, 1/2, 1/2, 3/4 | 1,024 | 16.4.a.a (0) | χ(8) | 64.4.a.b (1) | 1.087310326239675… | no name |
| X8 | 1/8, 3/8, 5/8, 7/8 | 65,536 | 128.4.a.b (1) | χ(8) | 128.4.a.c (1) | 1.046427257680576… | no name |
| X6 | 1/6, 1/3, 2/3, 5/6 | 11,664 | 108.4.a.a (1) | χ(12) | 432.4.a.l (1) | 1.056196516746322… | no name |
| X12,2 | 1/12, 5/12, 7/12, 11/12 | 2,985,984 | 864.4.a.a (2) | 1 | 864.4.a.a (2) | 1.033377870707763… | no name |
| X4,4 | 1/4, 1/4, 3/4, 3/4 | 4,096 | 32.4.a.a (1) | 1 | 32.4.a.a (1) | 1.064285288815143… | no name |
| X4,3 | 1/4, 1/3, 2/3, 3/4 | 1,728 | 9.4.a.a (0) | χ(24) | 576.4.a.l (1) | 1.076974686281653… | no name |
| X6,4 | 1/6, 1/4, 3/4, 5/6 | 27,648 | 144.4.a.f (0) | χ(8) | 576.4.a.d (1) | 1.046941792014333… | no name |
| X6,6 | 1/6, 1/6, 5/6, 5/6 | 186,624 | 216.4.a.c (1) | 1 | 216.4.a.c (1) | 1.034287016964406… | no name |
| X6,2,2 | 1/6, 1/2, 1/2, 5/6 | 6,912 | 72.4.a.b (1) | 1 | 72.4.a.b (1) | 1.063732084253105… | no name |

**The tally.**

| Rule | Named top values predicted | Named top values measured | Holds |
|---|---|---|---|
| A name exactly when the twisted card has rank 0 | 1 | 1, X2,2,2,2 | 14 of 14 |
| A name exactly when L(card, 2) ≠ 0, without the twist | 6 | 1 | 9 of 14 |

The twisted cards have rank 0 at 1 family, rank 1 at 12 and rank 2 at 1. The card 864.4.a.a of X12,2 is the first
of rank 2 in the table. Three families are cells of the generator, and X3,3 was used before in a tie. On the 10
other families the rule holds at 10 of 10, and the one named top value is among them.

**The ties.** The rule says that a number without a name is the logarithm of a point of infinite order on the
twisted card. A family and a point of the earlier scan with the same twisted card of rank 1 must then share their
numbers. Six twisted cards are shared. At three the family is the cell itself and the number is the same to 44
digits: 25.4.a.a (X5, f5 at 5), 128.4.a.c (X8, Q f4 at ±4) and 64.4.a.b (X4,2, Q F4 at ±8). At the three others the
numbers differ, and a relation a W + b √n w + c P = 0 with one period P was searched to 40 digits with whole numbers
up to 20,000. Tied: 3 of 3.

```
27.4.a.a:   2 W(X3,3)   + 3 w(f3², −3)     − 243 R(27.4.a.a)           = 0     residue 1.5e-45
48.4.a.a:   4 W(X3,2,2) + 3√3 w(K⁴, 4)     − 54 L(36.4.a.a, 2)/π²      = 0     residue 1.6e-45
32.4.a.a:  33 W(X4,4)   − 11√2 w(K³ Q, 2)  + 128 R(32.4.a.a)           = 0     residue 7.7e-45
```

Here w is the part without a name: w(f3², −3) = 0.877839615334…, w(K⁴, 4) = 0.714713286428… (the same at K⁴ at −4
and Q R4 at 4) and w(K³ Q, 2) = 0.426360262545… (the same at −2). R is the real period between cusps,
R(27.4.a.a) = 0.019826677666… and R(32.4.a.a) = −0.222568792247…. The first tie was found before, with X3,3 as the
gluon surface. The second and third are new.

**The 4D Mesh at M = 4.** The second tie gives the part without a name of the 4D mesh at M = 4 in closed form:

```
Im y0(4D mesh, M = 4) = ( 54 L(36.4.a.a, 2)/π² − 4 ₄F₃(1/3, 1/2, 1/2, 2/3; 1, 1, 1; 1) ) / (3√3)
                      = ( 8.13204421206… − 4.41828503724… ) / 5.19615242270… = 0.714713286428…
```

The real part is 12 L(12.4.a.a, 2)/π², and 36.4.a.a is 12.4.a.a twisted by χ(−3). The return sum is y0/4. The
constant is not a value of a card, as the rule states, and it is the same new number as the top value of X3,2,2.

**What It Shows.** The rule holds on systems that were not used to find it, and the twist is necessary: the card
alone predicts six names where there is one. Each twisted card of rank 1 carries one new number, and every system
that reaches that card shares it. With the earlier pair on 54.4.a.a, the pairs of different numbers tried are tied
at 4 of 4. For the conjecture: the part 'values' holds in the form of the rule at 29 of 29 points and 14 of 14
families; the part 'prediction' has two properties read from the rule and then found, the one named top value and
the ties; the part 'fingerprint' holds for constants without a name at 4 of 4 pairs.

**Not Done.** The counting test over the primes was not run for the seven twisted cards that are new here
(72.4.a.b, 200.4.a.f, 216.4.a.c, 432.4.a.l, 576.4.a.d, 576.4.a.l, 864.4.a.a). Their ranks are those of the LMFDB,
checked by the value L(twisted card, 2) to 40 digits. A name was tried as one term, not as a sum of two.

**Literature.** Read on 20 December 2026, with the verdict for each item of this section.

| Item | Verdict | Where |
|---|---|---|
| The 14 families, their forms and levels at the top value | Known | Zudilin, arXiv:1805.00544; Bönisch, Klemm, Scheidegger and Zagier, arXiv:2203.09426, Table 1 |
| The character of the node | Known: χ(p) = (κ/p) with κ the degree, the product of d over the product of w, which equals the determinant used here up to squares at 14 of 14 | arXiv:2203.09426, equation (3.3) |
| One named top value of 14 | Known as a fact: every entry of the matrix of periods at the top value is identified for level 8 alone, and for the others the top value has 'only the obvious expression' as the series | arXiv:2203.09426, sections 2.5 and 3.1; Zudilin for 16 L(f, 2)/π² |
| The reason, the rank of the twisted card | For the quintic alone, in one direction: the thesis of W. Yang (Oxford, 2018). Not found for the 14 as a test | see the section on the node rule |
| The nature of a number without a name | For the quintic: the top value is (2πi)³ times the integral of a form of level 50 between two points with complex multiplication (a theorem), and a conjectured relation ties a determinant of four entries of the matrix of periods to L′(f ⊗ χ, 2) | Bönisch, Golyshev and Klemm, arXiv:2510.03939, Theorem 2 and section 5 |
| Ties between different systems with the same twisted card | Not found; the paper on the 14 families compares no numbers across families | texts read |
| The top values tied to lattice sums and gluon surfaces, and the 4D mesh at M = 4 | Not found, also in a search with the digits | texts and searches |
| W(X2,2,2,2) as a lattice sum | Known; the printed value agrees with the value here on the first 47 digits | Guttmann, arXiv:1004.1435 |
| The count by Gauss sums | Known | Beukers, Cohen and Mellit |

The thesis of K. Bönisch (Bonn, 2023), which the paper of 2025 cites for the relation with L′, was not read: its
site refuses automated requests. Its summary reports identities between entries of these matrices and central
derivatives of L-functions for hypergeometric families, so the vanishing of L(f ⊗ χ, 2) at the 13 families is
likely known there. The relation with L′ is quadratic in the entries, which is the form expected in step 3 of the
proposed steps, and it replaces the linear comparison planned there.

**Next Targets.**

- The card 864.4.a.a of rank 2: two independent logarithms are expected at the top value of X12,2.
- The other solutions of each equation at z = 1, which carry the parts with a name: the conjectures of Zudilin read
  as the node rule for the parts that are pure periods.
- The point of infinite order on 48.4.a.a exhibited, now with two systems that share its logarithm.
- The counting test for the seven new twisted cards.

## The Special Values of the Cells of Two and Three Variables (2026-12-20, `low_dimension_scan.py`)

**The Question.** The node rule was tested on 53 cases, all of four variables. Real materials are nets of two and
three dimensions. This section runs the same scan on the 13 cells of two and three variables that the generator
lists, with their 36 special values. The guess stated before the run was that every constant has a name: in three
variables the centre of the L-function is 3/2, which is not a whole number, so the rank of the node rule has
nothing to act on, and in two variables the level set at a special value is a curve of genus 0.

**The Cells as Nets.** K² is the square net, F3 the triangular net, K³ the simple cubic net, F4 the body-centred
cubic net, and R4 − 4 the face-centred cubic net. The honeycomb net has energy² = 3 + F3 and the diamond net has
energy² = R4. K F3 is the triangular net stacked along a line. The cells with Q, f3 and f4 are not nets of a
material.

**The Equations and Their Checks.** The return sum and its continuation are those of `return_sum_scan.py`. Near a
special value M_s, with t = (M − M_s)/M,

    y0 = c2 log(t)² + c1 log(t) + c0 + terms that vanish with t.

| Check | Result |
|---|---|
| The square net at M = 5 against (2/π) K(4/5), the complete elliptic integral | equal to 49 digits |
| The top values of the three cubic nets against the gamma values of Watson: 1.5163860591519780181, 1.3932039296856768591, 1.3446611831651442963 | 3 of 3, each to 49 digits |
| The coefficient of the logarithm at one node in two variables is −M_s/(2π √det), with det the determinant of the second-order part of the action in the logarithms of the variables | by hand at 2 of 2: K² at 4 (det 4, −1/π) and F3 at 6 (det 12, −√3/(2π)) |

**Two Variables: 9 of 9.** Every special value has the expansion of a node, and every number is a rational
combination of logarithms of whole numbers and π, times √n and divided by π. The root √n is that of the
determinant of the node, as in four variables.

| Cell | M_s | c1 π | c0 π |
|---|---|---|---|
| K², the square net | ±4 | −1 | 3 log 2 |
| K² | 0 (in u = M) | −i/2 | π/4 + 2i log 2 |
| K Q | ±2 | −√2/2 | (5/2)√2 log 2 |
| F3, the triangular net | −3 | −√3 | √3 log 3 |
| F3 | −2 | 3i/2 | π − 3i log 2 |
| F3 | 6 | −√3/2 | √3 (log 2 + (1/2) log 3) |
| f3 | 3 | −√3/2 | √3 log 3 |

**Three Variables: 20 of 20 Where the Card Is Known.** Of the 27 special values, 25 have the expansion of a node
(c2 = c1 = 0), and the return sum is finite there. The card is a form of weight 3 with complex multiplication at
19, and every part of the return sum is (fraction) √n L(card, 1)/π at 19 of 19 (26 parts). At one more the card is
the symmetric square of a curve, and the part is a product of its two periods. The values are y0 = M times the
return sum.

| Cell | M_s | Card | y0 |
|---|---|---|---|
| K³, simple cubic | ±6 | 24.3.h.a | 3√6 L(1)/π = 1.516386059151978… |
| K³ | ±2 | 8.3.d.a | (6√2 ± 12i) L(1)/π = 0.642882248… ± 0.909172794… i |
| F4, body-centred cubic | ±8 | 16.3.c.a | 8 L(1)/π = 1.393203929685676… |
| R4, face-centred cubic and diamond | 16 | 12.3.c.a | 8√3 L(1)/π = 1.792881577553525… |
| R4 | 4 | 12.3.c.a | (4√3 + 12i) L(1)/π |
| K F3, stacked triangular | −1 | 15.3.d.b | ((1/5)√15 − 3i) L(1)/π |
| K² Q | −4, 0, 4 | 32.3.d.a, 16.3.c.a, 8.3.d.a | 4 L(1)/π; (2 + 2i) L(1)/π; 12√2 L(1)/π |
| Q F3 | −3, −2, 6 | 48.3.e.a, 8.3.d.a, 24.3.h.a | 2√3 L(1)/π; (12√2 − 12i) L(1)/π; 6 L(1)/π |
| Q f3 | 3 | 16.3.c.a | 4√3 L(1)/π |
| f4 | ±4 | 8.3.d.a | 12√2 L(1)/π |
| K f3 | 1 | 7.3.b.a | (2√7 + 6i) L(1)/π |
| K f3 | 5 | symmetric square of the curve 6241.b, twisted by −79 | (5/4)√79 w1 w2/π² = 1.401746163902080… |

The card at K f3, M = 5, was found by a lookup with every quadratic character of discriminant up to 120; the
generator had used seven characters. The level 6241 is 79², and 79 is the norm of 7 − 3ω, the distance from
M + 2 = 7 to the other critical value 3ω of f3. The curve has no complex multiplication.

**Two Flat Special Values: 2 of 2.** At F4, M = 0, the centre of the band of the body-centred cubic net, and at
R4, M = 0, the bottom of the face-centred cubic net and the centre of the diamond band, the singular set is not a
node: the count modulo p is a constant and a character, and the expansion has a squared logarithm. Every
coefficient is a rational combination of 1, π, log 2 and their products, divided by π². In u = M:

    F4, M = 0:  π² y0/M = (i/4) log(u)² − (π/4 + 3i log 2) log(u) + (3/2)π log 2 + i (9 log² 2 − π²/16)
    R4, M = 0:  π² y0/M = −(3/16) log(u)² + ((9/4) log 2 − (3/8)πi) log(u) + (3/16)π² − (27/4) log² 2 + (9/4)πi log 2

**Five Special Values Without a Card.** The stacked triangular net K F3 has a recurrence of degree 4, one more
than its weight, and at M = −5, −4, 0, 4 and 8 no card was found. The count is not a form of weight 3 with a
quadratic character (levels to 10⁶, characters of discriminant up to 120), and it does not have the pattern of the
symmetric square of any curve over Q: for every constant from −40 to 40 and every character, the number of the
count is not a square a² with |a| ≤ 2√p at every prime (0 patterns of about 12,000 tried at each point). The
values, to 22 digits:

| M_s | y0 |
|---|---|
| −5 | 1.934871951733640481137 |
| −4 | 1.642565904271183603502 − 1.328208861369572047607 i |
| 0 | 0.2035173129533887235872 + 0.5076933805093553226822 i (the return sum) |
| 4 | 0.8862815268915986479354 + 0.7172880939832566731569 i |
| 8 | 1.449300605366079171856 |

**What It Shows.**

- The guess holds on every case that could be tested: 9 of 9 in two variables, 20 of 20 nodes with a known card in
  three variables, and 2 of 2 flat points. No special value with a known card lacks a name. The numbers without a
  name are specific to four variables, where the centre of the L-function is a whole number.
- The constants of the plain nets of materials are therefore closed forms. In two dimensions they are logarithms
  of small whole numbers. In three dimensions they are one number per card, L(card, 1)/π, with whole-number
  factors and one square root.
- One card serves several nets. 8.3.d.a appears at the inner special values of the simple cubic net and in three
  other cells, 16.3.c.a at the body-centred cubic net and two other cells, 12.3.c.a at the face-centred cubic and
  diamond nets, and 24.3.h.a at the simple cubic net and at Q F3.
- The stacked triangular net carries a piece that is not on any card of the deck. It is a candidate new element.

**Not Done.** The piece at the five special values of K F3 is not identified. A curve over a quadratic field is
the first candidate. The honeycomb and diamond nets were not scanned as cells of their own: their return sums are
those of F3 and R4 at energy², times the energy.

**Literature.** The three top values of the cubic nets are those of Watson (1939), in the gamma form of Glasser
and Zucker (1977), and they are the checks of this section. Their form as L(card, 1)/π was not found in one search.
A search with the digits 1.4493006 of the top value of the stacked triangular net found nothing. The values at the
inner special energies of the cubic nets are known as products of elliptic integrals (Joyce), stated from memory.

**Next Targets.**

- The card of the stacked triangular net at its five special values.
- The return sum along M between the special values (step 4 of the practical direction).

## The Return Sum Along M: The Number of States Per Unit of Energy (2026-12-20, `states_per_energy.py`)

**The Question.** The scans so far read the return sum at special values. This section follows it along M between
them, for the cells that are nets of materials. Its imaginary part is a quantity that a laboratory measures.

**The Quantity.** A net with equal steps has energy E = action of its cell. The number of states per unit of
energy at E, written ρ(E), is the share of the waves of the net whose energy lies in a unit interval at E.
Photoemission and tunnelling measure it. The return sum at M is G(M) = y0(1/M)/M, the average of 1/(M − action),
and on the path of the scan

    ρ(M) = Im G(M) / π.

Eight nets are read from six cells: the square (K²), triangular (F3), simple cubic (K³), body-centred cubic (F4),
face-centred cubic (R4 at E + 4) and stacked triangular (K F3) nets directly, and the honeycomb and diamond nets,
which have two vertices in the cell, through ρ(E) = |E| ρ_F3(E² − 3) and ρ(E) = |E| ρ_R4(E²).

**Checks.**

| Check | Result |
|---|---|
| The square net against the known formula K(√(1 − E²/16))/(2π²) at E = 1, 2.5, 3.9 | largest difference 3 · 10⁻²¹ |
| ρ from the equation against a direct count of the action over 2 · 10⁷ random waves, 3 energies for each of the 6 cells | within 2% at 18 of 18 |
| Mean and mean square of the action over the same waves against the walk numbers c₁, c₂ | 6 of 6 cells to 3 digits |
| Each closed form of the table below against the curve at distance 10⁻⁶ from the special energy | 15 of 15 |

**The Features at the Special Energies.** Each special value of a cell is a feature of the curve, and its kind
and size follow from the expansion of the previous section. The distance from the special energy is d.

| Net | E | Feature | ρ near E |
|---|---|---|---|
| Square | ±4 | step | 1/(4π) |
| Square | 0 | logarithmic peak | log(16/d)/(2π²) |
| Triangular | −3 | step | 1/(√3 π) |
| Triangular | −2 | logarithmic peak | 3 log(8/d)/(4π²) |
| Triangular | 6 | step | 1/(4√3 π) |
| Honeycomb | 0 | zero with a corner | d/(√3 π) |
| Honeycomb | ±1 | logarithmic peak | 3 log(4/d)/(4π²) |
| Honeycomb | ±3 | step | √3/(4π) |
| Simple cubic | ±2 | corner | 6 L(8.3.d.a, 1)/π² = 0.1446993444 |
| Body-centred cubic | 0 | squared-logarithm peak | (log²(64/d) − π²/4)/(4π³) |
| Face-centred cubic | −4 | logarithmic peak | 3 log(64/d)/(8π²) |
| Face-centred cubic | 0 | corner | 3 L(12.3.c.a, 1)/π² = 0.1235584275 |
| Diamond | 0 | zero | 3 d log(64/d²)/(8π²) |
| Diamond | ±2 | corner | 6 L(12.3.c.a, 1)/π² = 0.2471168549 |
| Stacked triangular | −1 | corner | 3 L(15.3.d.b, 1)/π² = 0.1649669005 |

A node in two variables gives a step where the second-order part is definite and a logarithmic peak where it is a
saddle. A node in three variables gives a corner: ρ is continuous and has a term in √d on one side. The two flat
special values give the peaks of the body-centred and face-centred cubic nets.

**At Whole-Number Energies Between the Special Values.** At a regular whole number M the level set is smooth and
has its own card: a curve in two variables, a form of weight 3 or the symmetric square of a curve in three. The
return sum was computed at every such M from −12 to 12 and tested as a value of that card.

| Variables | Cells | Values of M | Every part a value of the card |
|---|---|---|---|
| 2 | K², K Q, F3, f3 | 88 | 88 of 88: (fraction) √n w/π, with w a period of the curve at M |
| 3 | the 9 cells of weight 3 | 28 | 28 of 28: (fraction) √n L(card, 1)/π, or a product of two periods over π² |

A case to check by hand: the square net at E = 1 has the curve 15.a, with real period w1 = 0.350150761…, and
Im y0 = 4 w1/π = 0.445825794…, so ρ(1) = 4 w1/π² = 0.141910758…, equal to K(√15/4)/(2π²). In three variables the
face-centred cubic net at E = 4 (R4 = 8) has the card 8.3.d.a, the card of the simple cubic net at E = ±2.

**What It Shows.**

- The curve that a laboratory measures is the imaginary part of the return sum, and the route computes it to 20
  digits at any energy from the recurrence of the cell.
- The special values of a cell are the features of that curve: steps, peaks and corners. Their sizes are the
  constants of the previous section. In two dimensions they are 1/π and logarithms. In three dimensions the
  height of the curve at a corner is a card value.
- Between the special values, at every whole-number energy with a card, the curve and its partner (the real part)
  are values of the card at that energy (116 of 116). The row of the table therefore gives the measured curve at
  whole-number energies, and the special values give its shape.

**Not Done.** The five special values of the stacked triangular net without a card have corners of unnamed height.
Fractional energies were not tested: the plane curve at a fractional energy has a card of large conductor, and the
earlier result for the plane is that the value reading fails there.

**Literature.** The expansions of ρ in two dimensions and the peaks of the two cubic nets are textbook results on
the singularities of van Hove. The heights of the corners in three dimensions as L(card, 1)/π² were not searched
for beyond the search of the previous section.

**Next Targets.**

- The special energies of real hopping models, against measured spectra (step 1 of the practical direction).

## The Special Energies of Real Hopping Models Against Measured Spectra (2026-12-20, `hopping_models.py`)

**The Question.** The cells so far have equal steps. A real material has a hopping model: n states in the cell and
an n-by-n array of step strengths H(R) for each lattice vector R, in electron volts. This section computes the
special energies of four such models from the JARVIS-WTB dataset and compares them with measured energies. No
L-function is used. The purpose is to check the bridge from a special value to a feature of a measured spectrum.

**The Equation.** A wave with wave numbers k multiplies the field by exp(2πi k·R) for a step R, so its energies are
the n eigenvalues of H(k) = Σ_R H(R) exp(2πi k·R). With X_j = exp(2πi k_j) this is the equation of the route, the
characteristic polynomial of H(X), with strengths that are not whole numbers. An energy is special when the level
set is singular: a band has zero slope (a bottom, a top or a saddle), or two bands touch.

**The Models.** Each model is a fit to a calculation of the bands of the material (density functional theory),
and the dataset stores the energies of that calculation along a path. Three energies are therefore compared: the
model, its source and the measurement.

| Material | JARVIS id | States in the cell | H(k) here against the stored model | Model against its source at the labelled points |
|---|---|---|---|---|
| Graphene | JVASP-667 | 16 | 2 · 10⁻⁷ eV | 0.003 eV at K, 0.08 eV at M, 1.30 eV at Γ |
| Silicon | JVASP-1002 | 16 | 2 · 10⁻⁷ eV | 0.003 eV at 5 of 6 points, 0.72 eV at L (an empty state) |
| Copper | JVASP-867 | 12 | 2 · 10⁻⁷ eV | below 0.1 eV at 6 of 6 points |
| Fe3Sn2, a kagome magnet | JVASP-85013 | 104 | 9 · 10⁻⁸ eV | 0.01 to 0.07 eV at 10 of 10 points |

**The Search.** Zeros of the slope were found by Newton steps from a grid of starting points, with the slope by
central differences, and kept where the slope is below 10⁻⁶ eV. The search finds 40 special energies in graphene,
63 in silicon and 209 in copper, which fall into 15, 21 and 19 groups of energies closer than 0.03 eV. The fits do
not have the exact symmetry of the crystal, so one special energy of the crystal appears as several close ones.

**Measured Energies Against Special Energies.** Energies are in electron volts, from the Fermi energy for copper
and graphene and from the top filled state for silicon.

| Material | Point | Feature | Measured | Model | Source | Model − measured |
|---|---|---|---|---|---|---|
| Copper | Γ | top of the d states | −2.78 | −2.02 | −2.03 | 0.76 |
| Copper | X | top of the d states | −2.01 | −1.24 | −1.24 | 0.77 |
| Copper | L | top of the d states | −2.25 | −1.42 | −1.42 | 0.83 |
| Copper | Γ | bottom of the band | −8.60 | −9.21 | −9.21 | −0.61 |
| Silicon | Γ | bottom of the filled bands | −12.5 ± 0.6 | −11.74 | −11.74 | 0.76 |
| Silicon | L | lowest state | −9.3 ± 0.4 | −9.49 | −9.49 | −0.19 |
| Silicon | L | second state | −6.7 ± 0.2 | −6.82 | −6.82 | −0.12 |
| Silicon | X | top filled state | −2.9 | −2.78 | −2.78 | 0.12 |
| Silicon | L | top filled state | −1.2 ± 0.2 | −1.17 | −1.17 | 0.03 |
| Silicon | L | lowest empty state | 2.4 ± 0.15 | 1.40 | 1.40 | −1.00 |
| Silicon | L | second empty state | 4.15 ± 0.1 | 4.03 | 3.33 | −0.12 |
| Silicon | near X | gap: lowest empty bottom, found by the search | 1.17 | 0.60 | | −0.57 |
| Graphene | M | saddle to saddle, the peak of the optical conductivity | 4.62 | 3.97 | 4.04 | −0.65 |
| Graphene | M | saddle below the touching point, in a doped layer | −2.52 | −2.29 | −2.37 | 0.23 |

The special energy of the model is within 0.3 eV of the measured energy at 6 of 14 and within 1.0 eV at 14 of 14.
The model is within 0.1 eV of its source at 12 of 13. The differences from measurement are therefore those of the
source calculation: the d states of copper lie 0.8 eV too high, and the empty states and the gap of silicon lie
0.6 to 1.0 eV too low. Both are known errors of that kind of calculation. The measured peak of graphene includes
the attraction between the electron and the place it left, which the bands do not contain.

**Fe3Sn2.** The measurement reports a pair of touching points near the Fermi energy at the corner K of the kagome
layers, opened by a gap of 0.030 eV (Ye and others, 2018; the reading is disputed by two later studies). Along the
line through K the model has pairs of states 0.009 to 0.032 eV apart at energies from −0.15 to −0.01 eV: 15 such
pairs over the 31 points of the line. The model follows its source to 0.05 eV, which is the size of the feature, so this is
consistent with the measurement and is not a test of it.

**The Ideal Nets Inside the Models.** Two bands of two materials were compared with a cell of equal steps.

| Material | Band | Net | Result |
|---|---|---|---|
| Graphene | the two bands that touch at K | honeycomb, energy = ±t √(3 + F3) | The touching point is at K (F3 = −3) and the saddles are at M (F3 = −2), as in the net. The saddles lie 2.29 eV below and 1.68 eV above the touching point, and the net with one strength puts them at ±t. |
| Graphene | the same | honeycomb with a second strength t′, energy = 3t′ ± t √(3 + F3) − t′ F3 | The energy is still a function of F3 alone, so the level sets and the special values are those of F3. The saddles give t = 1.983 and t′ = 0.303 eV. The bottom at Γ is then predicted at −8.68 eV, and the source calculation has it at −7.63 eV: a miss of 1.05 eV. |
| Silicon | the lowest band | diamond, energy = e0 − t √R4 | With e0 and t from X and Γ (t = 1.005 eV) the net gives −9.77, −8.35 and −7.76 eV at L, K and W, and the model has −9.54, −8.18 and −7.62. Over 1728 wave numbers the root mean square difference is 0.10 eV and the largest 0.24 eV, for a band 4.02 eV wide. At X the two branches of the net touch, and the model has 4 states at one energy there. |
| Copper | | face-centred cubic | No band of the model stands alone: the lowest band runs into the five d bands. |

**What It Shows.**

- The special values of a hopping model are the energies that spectra quote, at the points where they are
  measured, and of the kind the cell predicts: touching point, saddle, bottom. The route applies to strengths that
  are not whole numbers.
- The size agrees with measurement to 0.03 to 1.0 eV, and that limit is set by the calculation behind the models,
  since the model equals its source at 12 of 13 energies.
- A real material has 12 to 104 states in the cell. A single net with equal steps describes one band of it at
  best: the lowest band of silicon to 2.5% of its width, and the two touching bands of graphene in their special
  points and not in their widths.
- For graphene the label of the net survives a second strength, because the energy remains a function of the
  cell F3. This is the first case of a rounding rule: the label is the cell whose level sets the band shares.

**Not Done.** A comparison over many materials of one net, which is step 2 of the practical direction. The
measured energies of silicon were read from a table through a summary of the page, and three of them (−12.5 ± 0.6,
2.4 ± 0.15, 4.15 ± 0.1) and the gap were confirmed by a separate search. The dataset has no kagome metal without
magnetic order: Fe3Sn2 and YMn6Sn6 are the two present.

**A Fault of the Data.** The model of graphene departs from its source by 1.30 eV at Γ, where the band below the
touching point sits at −6.69 and −6.33 eV in the model and at −7.63 eV in the source. The search finds 17 special
energies within 0.2 eV of −19.5 eV near Γ that the crystal does not have. A special energy of a model is used
here only where the model follows its source.

**Sources.** The dataset: Garrity and Choudhary, Scientific Data 8, 106 (2021). Copper: averages over several
experiments from Courths and Hüfner, Phys. Rep. 112, 53 (1984), as printed in Table I of Marini, Onida and Del
Sole, arXiv:cond-mat/0110525. Silicon: Landolt-Börnstein, as printed in Table IV of Arnaud and Alouani,
arXiv:cond-mat/9911313. Graphene: Mak, Shan and Heinz, Phys. Rev. Lett. 106, 046401 (2011), for the peak at
4.62 eV, and arXiv:1012.0460 for the saddle 4.1 eV below the Fermi energy with the touching point at 1.58 eV.
Fe3Sn2: Ye and others, Nature 555, 638 (2018), arXiv:1709.10007.

**Next Targets.**

- Step 2: the label of a band as the cell whose level sets it shares, measured by the difference from the net
  over the zone, on every model of the dataset with a honeycomb, diamond, cubic or kagome net of atoms.
- Whether materials with one label share a measured property, with the curve of states per unit of energy of the
  net as the prediction.

## The Label of a Band: The Elements With a Cubic or Diamond Net (2026-12-20, `net_labels.py`)

**The Question.** Step 2 of the practical direction asks for a rule that gives a real material the label of a
cell. The rule measured here: a band carries the label of a cell when its energy is a function of the action of
that cell. For a net with one kind of step the function is linear, energy = e0 − t a(k), with a(k) the action
(R4 − 4 for the face-centred cubic net, F4 for the body-centred cubic net) and energy = e0 − t √R4 for the diamond
net. The two numbers e0 and t are fitted over 8³ wave numbers, and the label is judged by the root mean square
difference as a share of the width of the band.

**The Run.** Every element of the JARVIS-WTB dataset with one of the three nets was read: 35 models of 27
elements. The band is the lowest one of each model. Silicon gives t = 1.065 eV and a difference of 0.084 eV, in
line with the two-point fit of the previous section (1.005 eV and 0.101 eV).

| Net | Models | Difference, share of the width | Within 5% |
|---|---|---|---|
| Diamond: Si, Ge, Sn (two models) | 4 | 1.2% to 2.0% | 4 of 4 |
| Face-centred cubic: Ag, Al, Ar, Au, Ca, Cu, Ir, K, Nb, Ne, Ni, Pb, Pd, Pt, Rh, Ta, W | 20 | 3.4% to 12.1% | 3 of 20 (Ne, Ar, Pb) |
| Body-centred cubic: Ba, Bi, Dy, Er, Mo, Nb, Ta, Tb, V, W | 11 | 6.0% to 19.0% | 0 of 11 |

**A Shared Number.** The diamond net fixes a ratio for the lowest band: R4 is 16, 4 and 0 at Γ, L and X, so
(E(L) − E(Γ))/(E(X) − E(Γ)) = 1/2. The models give 0.559 for silicon, 0.532 for germanium and 0.519 and 0.524 for
tin.

**What It Shows.** The rule separates the elements. The three elements of the diamond net form a class: their
lowest band is the cell R4 to 2% of its width, and they share the ratio of the net to within 12%. The cubic metals
do not form a class under this rule: their lowest band runs into the next bands (25 of 31 models), and the
difference from the net is 3% to 19%. The label by a net with one strength therefore applies to bands that stand
alone, and for the diamond class it is ready for a test against a measured curve.

**Not Done.** A test of the class against a measured quantity. The prediction is the curve of states per unit of
energy of the diamond net over the lowest band, with its corner at e0 − 2t of height 6 L(12.3.c.a, 1)/π² in units
of 1/t. Bands above the lowest one, nets with two kinds of step, and compounds were not tried.

## The Slope of the Twisted Card From Four Constants of the System (2026-12-20, `slope_formula.py`)

**The Question.** The node rule says that a top value has no formula in card values when the twisted card g has
rank 1, which means L(g, 2) = 0. When a function is zero at a point, the next number it has there is its slope.
Bönisch, Golyshev and Klemm (arXiv:2510.03939) state for one family, the quintic X5, that the slope L′(g, 2) is a
fixed combination of four constants of the family. They found it by numerical work and give no proof. This section
reproduces that case and tests the same combination on the 13 other hypergeometric families.

**The Constants.** The equation of a family has four solutions near z = 0: the return sum and three more with
log z, log² z and log³ z. Near the top value it has another four. Each of the first four is a combination of the
second four, and the coefficients are constants of the family. Nine of them are not fixed in advance. The
conventions are those of arXiv:2203.09426, equation (3.6), and the docstring of the script states them. Four of
the nine enter the formula, written here as real numbers:

| Constant | What it is | Quintic |
|---|---|---|
| B | −(2π)³ W, with W the top value | −265.593780202 |
| C | the coefficient of the second solution near the top in the return sum | 6.128728878 |
| V | a period of the card, −(625/4) 2π L(25.4.a.b, 2) for the quintic | −1536.675109826 |
| A | the partner of V in the second column | −252.169016965 |

```
X = (B A − C V) / (2π √κ V)          Y = 2π √κ L′(g, 2) / V          κ = the degree of the family

quintic:   B A − C V = 66,974.5 + 9,417.9 = 76,392.4      2π √5 = 14.0496      X = −3.538369284
           L′(25.4.a.a, 2) = 0.756141459                  Y = −0.006913307
           1 + X + (125/6) Y + (5/3) log 5 = −2.538369 − 0.144027 + 2.682397 = 0      to 50 digits
```

**The Checks.** The matrix has the shape of equation (3.6) and satisfies two quadratic relations of that paper,
with largest miss 2 · 10⁻⁶⁰. The nine constants of the quintic agree with the 39 digits printed in
arXiv:2510.03939 at 9 of 9. The constants of all 14 families agree with Table 2 of arXiv:2203.09426 to 9 digits
at 126 of 126. The top value W agrees with `hypergeometric_test.py` to 40 digits at 14 of 14. The slope
L′(25.4.a.a, 2) agrees with PARI to 16 digits.

**The Result.** The formula is 1 + X + r Y + l₂ log 2 + l₃ log 3 + l₅ log 5 = 0, searched with whole numbers up to
10⁵ at 40 digits. The residues are below 10⁻⁴⁹.

| Family | Twisted card g | Rank | L′(g, 2) | r | l₂ | l₃ | l₅ |
|---|---|---|---|---|---|---|---|
| X5 | 25.4.a.a | 1 | 0.756141459262 | 125/6 | 0 | 0 | 5/3 |
| X10 | 200.4.a.f | 1 | 2.606191979081 | 250/3 | 3 | 0 | 5/3 |
| X3,3 | 27.4.a.a | 1 | 0.731610627521 | 243/2 | 0 | 3 | 0 |
| X3,2,2 | 48.4.a.a | 1 | 1.246461863272 | 288 | 4 | 3 | 0 |
| X4,2 | 64.4.a.b | 1 | 1.437456140377 | 128 | 6 | 0 | 0 |
| X8 | 128.4.a.c | 1 | 2.199186342534 | 128 | 7 | 0 | 0 |
| X6 | 432.4.a.l | 1 | 3.460990387550 | 108 | 4 | 3 | 0 |
| X4,4 | 32.4.a.a | 1 | 0.941603832011 | 64 | 5 | 0 | 0 |
| X4,3 | 576.4.a.l | 1 | 3.411118409401 | 144 | 6 | 3 | 0 |
| X6,4 | 576.4.a.d | 1 | 3.194809813761 | 144 | 6 | 3 | 0 |
| X6,6 | 216.4.a.c | 1 | 2.605217883859 | 54 | 3 | 3 | 0 |
| X6,2,2 | 72.4.a.b | 1 | 1.606551248639 | 216 | 3 | 3 | 0 |
| X2,2,2,2 | 8.4.a.a | 0 | | 0 | 3 | 0 | 0 |
| X12,2 | 864.4.a.a | 2 | 0, and L″ = 7.879897391448 | none | | | |

| Rank of the twisted card | Outcome | Count |
|---|---|---|
| 1 | The slope formula holds with a fraction r and logarithms of the primes of the family. | 12 of 12 |
| 0 | The same combination is a logarithm alone: 1 + X = −3 log 2. No slope enters. | 1 of 1 |
| 2 | No relation, with the second derivative L″(g, 2) in place of the slope. | 0 of 1 |

The row of X5 is the published statement, reproduced. The 11 other rows of rank 1 and the rows of rank 0 and 2
were not found in the literature.

**What It Shows.**

- The formula is general for rank 1. In each family the slope of the twisted card at its centre is computed from
  the constants of the system: L′(g, 2) = −V (1 + X + logarithms) / (2π √κ r). The mesh computes a number of
  number theory that has no other closed description.
- The formula is one equation among the constants B, C, A and V of a system. It does not give the top value W
  alone. A system of rank 1 has one new number, as the ties showed, and the formula says that this number is the
  slope.
- The three ranks behave in three ways, in line with the node rule: rank 0 needs no slope, rank 1 needs the
  slope, and rank 2 is not settled by one derivative.
- Through the ties of the earlier section the formula reaches six twisted cards of the mesh scan: 25.4.a.a (f5 at
  5), 128.4.a.c (Q f4 at ±4), 64.4.a.b (Q F4 at ±8), 27.4.a.a (the gluon surface f3² at −3), 48.4.a.a (the 4D mesh
  at ±4 and Q R4 at 4) and 32.4.a.a (K³ Q at ±2). Five of these are among the 15 twisted cards of rank 1 at points
  of the scan with one character, and 27.4.a.a belongs to a point with nodes over Q(√−3).

**Not Done.** The nine twisted cards of the scan that no hypergeometric family reaches, among them 114.4.a.d at
the top value of the gluon surface and 150.4.a.e at the top value of R5. Their cells need the four solutions near
zero in whole-number combinations, which the hypergeometric families have from the literature. A rule for the
fraction r and for the logarithms in terms of the family was looked for by hand (r against the degree, the top
value and the level of g) and not found. The thesis of Bönisch (Bonn), to which the quintic statement is credited,
was not read: the site refuses automated requests.

**Literature.** Read on 20 December 2026.

| Item | Verdict | Where |
|---|---|---|
| The formula for the quintic | Known as a statement from numerical work, without proof | arXiv:2510.03939, section 5 |
| The nine constants of the 14 families | Known | arXiv:2203.09426, Table 2 |
| The formula on the 13 other families, with r and the logarithms | Not found | two searches; the paper above treats the quintic only |
| The slope of an L-function of four numbers per prime against a determinant of constants, at regular points | Known, a different setting: six families at whole-number fractions, no special point | Golyshev, arXiv:2308.10813 |

**Next Targets.**

- The formula at the top value of the gluon surface (114.4.a.d) and of R5 (150.4.a.e): the same matrix for a cell
  that is not hypergeometric.
- The rule for r and the logarithms, which would turn 12 measured rows into one statement.
- Rank 2: the two generating numbers of 864.4.a.a, with L″ against a determinant of two rows.

## The Slope Formula at the Top Value of the Gluon Surface and Five Other Cells (2026-12-20, `slope_cells.py`)

**The Question.** The slope formula of the previous section was measured on hypergeometric families, where the
four constants are taken in conventions of the literature. The prediction for the gluon surface was stated
before the run: its constant at the top value M = 18 has the card 114.4.a.d of rank 1, so the slope
L′(114.4.a.d, 2) should be the same combination of the surface's four constants.

**The Construction.** A cell of the generator comes with its recurrence and nothing else. The script takes the
four solutions near z = 0 (the return sum P0 and the three with log z, log² z, log³ z, from the recurrence at
n + ε) and the four near the top value, and computes the real 4 by 4 matrix S that joins them. Three numbers are
read from S itself.

| Number | How it is read | Quintic |
|---|---|---|
| ρ | 4π² times the coefficient of the logarithm in the return sum at the top value | √5 |
| u, v | the solution that vanishes at the top value is P3 − (2π)² (u/24) P1 + v ζ(3) P0: two equations fix u and v, and four more are a check | 10, −40 |

For a hypergeometric family ρ² is the degree κ, u = c₂/κ and v = χ/κ, with c₂ and χ the whole numbers of its
geometry. The constants and the formula are

```
B = −(2π)³ S[0][0]                          C = −(2π)³ S[0][1]
V = −2π S[2][0] − (2π)³ (u/24) S[0][0]      A = −2π S[2][1] − (2π)³ (u/24) S[0][1]
X = (B A − C V) / (2π ρ V)                  Y = 2π ρ L′(g, 2) / V             1 + X + r Y + logarithms = 0
```

V here is the V of the previous section divided by κ, so the fraction r of that section is κ times this one.

**The Checks.** The quintic from its recurrence alone gives ρ² = 5, u = 10 and v = −40, which are κ = 5, c₂ = 50
and χ = −200, and its X agrees with `slope_formula.py` to 40 digits, with r = 25/6 = (125/6)/5. The top value
W = S[0][0] agrees with the scan to 40 digits at 8 of 8. The four spare equations for u and v hold to 4 · 10⁻⁵¹
at 9 of 9.

**The Gluon Surface.**

```
B = −279.196582   A = −18.656497   C = −24.196145   V = −33.937520   ρ = 9
X = (B A − C V) / (2π · 9 · V) = (5,208.83 − 821.16) / (−1,919.12) = −2.286292494
L′(114.4.a.d, 2) = 2.334573104        Y = 2π · 9 · L′ / V = −3.890001408
1 + X + (25/154) Y + (13/11) log 2 + log 3 = −1.286292 − 0.631494 + 1.917786 = 0        residue 9 · 10⁻⁵¹
```

**The Result.** The relation was searched with whole numbers up to 10⁵ at 38 digits, among 1 + X, Y and the
logarithms of 2, 3, 5, 7 and the primes of the level.

| Cell | Top value | Twisted card g | Rank | ρ² | u | v | L′(g, 2) | r | Logarithms |
|---|---|---|---|---|---|---|---|---|---|
| S33, the gluon surface | 18 | 114.4.a.d | 1 | 81 | 6/7 | −4/21 | 2.334573104040 | 25/154 | (13/11) log 2 + log 3 |
| F3² | 12 | 102.4.a.c | 1 | 144 | 2/3 | −1/3 | 2.214334295883 | 1/21 | (2/7) log 2 + log 3 |
| f3² | 6 | 54.4.a.a | 1 | 16 | 4 | −9 | 1.162226038786 | 9/8 | −(3/2) log 2 + 3 log 3 |
| F5 | 10 | 350.4.a.r | 1 | 125 | 14/23 | −8/23 | 4.236018686919 | 45/644 | (13/7) log 2 + (1/2) log 5 |
| R5, the four-loop banana diagram | 25 | 150.4.a.e | 1 | 3125/16 | 1 | −2/3 | 2.675078251252 | 4/21 | (20/7) log 2 |
| K³ Q | 6 | 96.4.a.b | 1 | 27/2 | 6 | −56/3 | 1.758092105887 | 16/3 | 6 log 2 − log 3 |
| K⁴, the 4D mesh | 8 | 6.4.a.a | 0 | 64 | 2 | −8/3 | | 0 | 2 log 2 |
| Q R4 | 16 | 6.4.a.a | 0 | 64 | 2 | −8/3 | | 0 | 2 log 2 |

| Rank of the twisted card | Outcome | Count |
|---|---|---|
| 1 | The slope formula holds, with residues below 10⁻⁵⁰. | 6 of 6 |
| 0 | 1 + X is a logarithm alone. K⁴ in the variable z² and Q R4 have the same walk numbers, so this is one system. | 2 of 2 cells |

With the previous section the slope formula holds at 18 of 18 systems of rank 1: 12 hypergeometric families and 6
cells. The cells f3², K³ Q and K⁴ have walks of lengths in multiples of 3, 2 and 2 and were taken in the variable
z³ or z².

**What It Shows.**

- The prediction held. The constant of the gluon surface at its top value is tied to the slope of its card:
  L′(114.4.a.d, 2) = 2.3345731040… is computed from four constants of the surface. This is the first exact
  statement about that constant.
- The formula does not depend on the hypergeometric form. It holds for cells with recurrences of 2 to 10 shifts,
  for the trivial character and for χ(5), and for the four-loop banana diagram.
- Every cell has the three numbers ρ², u and v as fractions, and the four spare equations hold. A cell therefore
  carries the same whole-number structure as a hypergeometric family, read here from the recurrence alone. ρ² is
  a square for the trivial character (81, 144, 16, 64) and 5 times a square for χ(5) (125, 3125/16), at 7 of 8
  cells. K³ Q gives 27/2 with the trivial character, in the variable z².
- The mesh scan has 15 twisted cards of rank 1 at points with one character. The formula now covers 11 of them:
  five through the families and their ties, and 114.4.a.d, 102.4.a.c, 54.4.a.a, 350.4.a.r, 150.4.a.e and 96.4.a.b
  here. It also covers 27.4.a.a, which belongs to a point with nodes over Q(√−3). The four left are 22.4.a.a,
  90.4.a.a, 342.4.a.d and 1078.4.a.f, at special values that are not top values.

**Not Done.** The special values that are not top values, where the two sets of solutions are joined along a
path past other special values. The fractions u and v were not compared with a geometry of each cell. A rule for
r and the logarithms is still missing: the fractions carry the primes 7, 11, 13 and 23, which are not primes of
the levels.

**Literature.** Two searches on 20 December 2026: the slope of an L-function against constants at a special
point of an equation that is not hypergeometric, and the same for the four-loop banana diagram at its top value.
Neither found the statement. The periods of the banana diagram at other points are known in values of forms
(Bönisch, Fischbach, Klemm, Nega and Safari, arXiv:2008.10574).

**Next Targets.**

- The rule for r and the logarithms over the 18 systems.
- The special values inside the range, first the 4D mesh at M = 4 directly.
- The whole numbers behind u and v for the gluon surface: ρ² = 81, u = 6/7 and v = −4/21 fix them up to one
  factor.

## The Fraction of the Slope Formula in Units Without a Convention (2026-12-20, `slope_fractions.py`)

**The Question.** The slope formula holds at 18 systems, each with its own fraction r and its own logarithms. The
fractions of four cells carry the primes 7, 11 and 23, which are not primes of any level. This section looks for
the rule behind r.

**Why r Depends on a Convention.** The formula has Y = 2π ρ L′(g, 2)/V, so r changes when the period V is scaled.
Three quantities of the card f before the twist have no such choice: the Petersson norm ⟨f, f⟩ (the integral of
|f|² y² over the fundamental region of the level, divided by the index of the level, as PARI gives it), the value
L(f, 1), and the slope L′(g, 2). With w₊ the real period of the system, two ratios were measured,

```
q = w₊ / (π² L(f, 1))            Q = V w₊ / (π⁶ ⟨f, f⟩)
```

and the formula becomes, with h = −(1 + X + logarithms),

```
h = c · 2 ρ w₊ L′(g, 2) / (π⁵ ⟨f, f⟩),        c = r / Q.
```

The fraction c does not change when V is scaled. A case by hand, the quintic: r = 25/6 in the units of
`slope_cells.py`, Q = −800,000, so c = −1/192,000 = −1/(2⁹ · 3 · 5³).

**The Result.**

| System | Card f | Twisted card g | q | Q | r | c |
|---|---|---|---|---|---|---|
| X5 | 25.4.a.b | 25.4.a.a | 20 | −800,000 | 25/6 | −1/(2⁹ · 3 · 5³) |
| X10 | 200.4.a.f | 200.4.a.f | −40/7 | −7,680,000 | 250/3 | −1/(2¹¹ · 3² · 5) |
| X3,3 | 27.4.a.a | 27.4.a.a | −36 | −373,248 | 27/2 | −1/(2¹⁰ · 3³) |
| X3,2,2 | 36.4.a.a | 48.4.a.a | 12 | −497,664 | 24 | −1/(2⁸ · 3⁴) |
| X4,2 | 16.4.a.a | 64.4.a.b | 32 | −786,432 | 16 | −1/(2¹⁴ · 3) |
| X8 | 128.4.a.b | 128.4.a.c | −8 | −3,145,728 | 64 | −1/(2¹⁴ · 3) |
| X6 | 108.4.a.a | 432.4.a.l | −8 | −1,990,656 | 36 | −1/(2¹¹ · 3³) |
| X4,4 | 32.4.a.a | 32.4.a.a | −32 | −786,432 | 16 | −1/(2¹⁴ · 3) |
| X4,3 | 9.4.a.a | 576.4.a.l | 72 | −995,328 | 24 | −1/(2⁹ · 3⁴) |
| X6,4 | 144.4.a.f | 576.4.a.d | 24/5 | −1,990,656 | 72 | −1/(2¹⁰ · 3³) |
| X6,6 | 216.4.a.c | 216.4.a.c | −24/5 | −5,971,968 | 54 | −1/(2¹² · 3³) |
| X6,2,2 | 72.4.a.b | 72.4.a.b | −12 | −1,492,992 | 54 | −1/(2¹⁰ · 3³) |
| S33, the gluon surface | 114.4.a.d | 114.4.a.d | −2 | −2,626,560/77 | 25/154 | −5/(2¹¹ · 3³ · 19) |
| F3² | 102.4.a.c | 102.4.a.c | −2 | −156,672/7 | 1/21 | −1/(2¹⁰ · 3³ · 17) |
| f3² | 54.4.a.a | 54.4.a.a | −12 | −248,832 | 9/8 | −1/(2¹³ · 3³) |
| F5 | 70.4.a.c | 350.4.a.r | −4 | −460,800/23 | 45/644 | −1/(2¹³ · 5 · 7) |
| R5 | 30.4.a.a | 150.4.a.e | 10 | −360,000/7 | 4/21 | −1/(2⁴ · 3³ · 5⁴) |
| K³ Q | 96.4.a.b | 96.4.a.b | no fraction | −589,824 | 16/3 | −1/(2¹² · 3³) |

Here r of a hypergeometric family is the fraction of `slope_formula.py` divided by κ.

| Regularity | Count |
|---|---|
| Q is a fraction (the product V w₊ is the norm of the card times π⁶) | 21 of 21 systems, the three of rank 0 included |
| q is a fraction (w₊ is π² L(f, 1)) | 20 of 21; not at K³ Q, whose variable z² joins the points ±6 with the cards 96.4.a.b and 96.4.a.e |
| The denominator of c has only 2, 3 and the primes of the levels of f and g | 18 of 18 |
| The same for r | 14 of 18: the primes 7, 11 and 23 of the four cells leave with Q |
| The numerator of c is 1 | 17 of 18; the gluon surface has 5 |
| The denominator of each logarithm with a fraction divides the denominator of r | 8 of 8 |

**What It Shows.**

- In units without a convention the formula is one statement for the 18 systems: the height h equals
  2 ρ w₊ L′(g, 2)/(π⁵ ⟨f, f⟩) divided by a whole number made of 2, 3 and the primes of the levels. The primes 7, 11
  and 23 were a matter of the scale of V.
- The remaining whole number is not given by a simple rule in the degree, the level or the index of the level. A
  number of this kind is expected to be arithmetic data of the card, as the fraction in the formula of Birch and
  Swinnerton-Dyer is for a curve: local terms at the primes of the level, and the square of an index. The 5 of the
  gluon surface sits under a 25 in r, which has the form of such a square.
- The logarithms are the local terms. Their denominators divide the denominator of r at 8 of 8.

**Tried and Not Found.** The whole number 1/|c| times the index of the level is 2⁸ at four families (X10, X8, X6,
X6,6). At the others it is 2⁸ times 25, 3, 9/8, 8, 4, 27/2, 3/8, 3/4, which is not a function of κ alone (κ = 2
gives 1 and 3/8, κ = 4 gives 4 and 3/4). With L(f, 1) in place of w₊ the primes 5 and 7 enter through q.

**A Side Result.** The three numbers ρ², u, v of the banana diagram R5 are 3125/16, 1 and −2/3. The threefold of
that diagram has Euler number −16 (from its Hodge numbers 1 and 9), which with degree 24 gives v = −16/24 = −2/3.
The degree 24 is from memory and was not checked.

**Not Done.** The Petersson norm was taken at about 19 digits, which is what PARI returned, so the fractions Q
were recognised with denominators up to 10⁴ at 13 digits. The norm of the twisted card g and the value of the
symmetric square in place of ⟨f, f⟩ were not tried.

**Next Targets.**

- The exponents of 2, 3 and the primes of the level in 1/c, one prime at a time, against the local data of the
  card at that prime.
- The 5 of the gluon surface: whether the point that the surface gives is 5 times a generator.

## The Scan of Crystal Nets From the RCSR (2026-12-20, `rcsr_nets.py`, `rcsr_scan.py`)

The return sum of a net is `G(M) = (1/n) sum_k a_k / M^(k+1)`, where `a_k` is the number of closed walks of k steps
from the n vertices of the primitive cell. The walks are counted exactly, a recurrence is fitted and checked on the
walk numbers kept out of the fit, and the constant at each whole-number special value is followed to about 50 digits.
The prediction stated before the run was that every constant has a formula `(fraction) sqrt(n) L(1)/pi` with a
weight-3 form whose field is one of the 65.

The five nets counted earlier (pcu, bcu, fcu, dia, hex) reproduce every earlier result. Of the 20 new nets, 16 give
a recurrence. The nets bnn, kag and ths give none within the walks counted, and crs fails in the numerical step.

| Result | Nets | Evidence |
|---|---|---|
| New fields | ild at M = -4: `3 sqrt(11) L(1)/pi` and `9 L(1)/pi` with 11.3.b.a (field -11); bcu-x at M = -6: `9 L(1)/pi` with 20.3.d.a (field -20); bcu-x at M = 14: `(7/2) sqrt(2) L(1)/pi` with 40.3.e.a (field -40); srs at M^2 = 9: card 120.3.i.a (field -120, class number 4) | 50 digits each; the fields reached rise from 6 to 10 of 65 |
| Twins | acs and nia have the walk numbers of pcu; lon those of dia; hcp those of fcu | the same recurrence and the same constants to 50 digits |
| Constants with a card and no formula | nbo at M^2 = 16 (1.7504108599457036, card 12.3.c.a); flu at M^2 = 32 (1.5285877183690172) and the real part at M^2 = 8 (0.9309605258511752), card 12.3.c.a; srs at M^2 = 0, 4 (15.3.d.a) and 9 (2.3465904888839617, 120.3.i.a) | 6 of 21 special values with a card; no fraction, square root or higher root of a fraction times L(1)/pi fits |
| Order of the equation | every net with an equation of order 3 has a formula at every special value with a card (pcu, bcu, fcu, dia, bcu-x); every constant without a formula belongs to a net with an equation of order 4 or more | 0 exceptions among the 21 nets |

The prediction therefore fails as stated: it holds for the nets with an equation of order 3 and fails for the others.

Three defects of the scan are open. The count modulo primes finds no card for the twins acs, nia, lon and hcp, whose
cells hold several vertices, although their constants equal those of a net with a card. At five special values
(ild 0, bcu-x -2, qtz 4, flu 0, reo 0) the continuation diverges, which is the behaviour at a level that holds a
finite share of all states. Two names printed at fewer than 10 digits (bct at -6, cds at 0) are not results.

## The Field Behind a Card of the 4D Mesh (2026-12-20)

A card of weight 4 without complex multiplication has no single field. For each prime l there is one number field
K_l, and the number a_p modulo l is read from the way p factors in K_l. For the two cards of the free 4D mesh:

| Card | l | Rule | Evidence |
|---|---|---|---|
| 6.4.a.a (the top value, Z0) | 2, 3, 5 | `a_p = 2`, `1 + p`, `1 + p^3` modulo l: the field of the l-th roots of 1 | 107, 107 and 106 primes below 600, no exception |
| 6.4.a.a | 7, 11, 13 | no such rule; a_p^2/p^3 takes every value modulo l | the same primes |
| 8.4.a.a (the centre) | 11 | the splitting field of `x^4 - 2x^3 - 4x^2 - 6x - 2` (LMFDB 4.2.21296.1), group the 24 permutations of four roots: the polynomial splits completely, has one root, or is irreducible modulo p as `a_p^2 = 4p^3, p^3, 2p^3` modulo 11, and has a quadratic factor when a_p = 0 modulo 11 | 428 of 428 primes below 3000; the other five quartic fields with bad primes 2 and 11 match at 124 to 293 |

Literature: an image of this type modulo 11 for the form of level 8 and weight 4 is stated in Kiming and Verrill,
arXiv:math/0311082. The polynomial was found here from the LMFDB by the test above.

## A Photon Value on One Plane of the 4D Mesh (2026-12-20, `flux_plane.py`)

The first test of an interaction. A constant photon field on the plane of steps 1 and 2 makes the two steps fail
to commute, `X1 X2 = q X2 X1`. With q a primitive N-th root of 1 the steps act on N values, and the equation of
the mesh becomes

    P_N(M - u3 - u4) = w1 + w2,      w = Y + 1/Y,  Y1 = X1^N,  Y2 = X2^N,

with `P_1 = E`, `P_2 = E^2 - 4`, `P_3 = E^3 - 6E`, `P_4 = E^4 - 8E^2 + 4`. Checks: N = 1 is the plain mesh; for
N = 2 the uniform wave has the value `2 sqrt 2` and `P_2(2 sqrt 2) = 4`; the closed walks of four steps in the
plane number 36, 20, 24, 28 for N = 1, 2, 3, 4, which is 28 plus the eight walks round one face weighted by q or
1/q. The special values are `M = E* + t*` with `P_N(E*)` and `t*` in {4, 0, -4}.

The guess under test (the user's, 2026-12-20, with the detail added in the session): an interacting field is a
stack of several extensions; with q on, the field gains the N-th roots of 1 and the group stops commuting.

| Measured | Result | Cases |
|---|---|---|
| Field of the coefficients of the equation | degree 1 for N = 1, 2, 3, 4, 6; 2 for N = 5, 8, 10, 12; 3 for N = 7, 9; 5 for N = 11: the real part of the N-th roots of 1 | N = 1 .. 12 |
| Field of the special values, N = 2, 3, 4 | square roots only, inside the 8-th, 12-th, 24-th and 16-th roots of 1 | 8 of 8 factors of degree above 1 |
| Field of the special values, N = 5 | inside the 5-th and 20-th roots of 1 at 5 of 8 factors; the other 3 have the group of order 8 that does not commute (the symmetries of a square) | 8 factors |
| Field of the special values, N = 6 .. 12 | 5 of 46 factors inside roots of 1; the rest do not commute: the 6 permutations of three roots (N = 6), the group of order 8 (N = 6, 8, 12), a group of order 24 (N = 7, 9) | 46 factors |
| The card at a whole-number special value | without q: 8.4.a.a, 12.4.a.a, 6.4.a.a at M = 0, 4, 8 (3 of 3, the check). With q: no form of weight 4 with whole-number coefficients, and none with coefficients in a field of degree 2 to 4 (levels to 3000), at 0 of 10 special values (N = 2, 3, 4) | primes 11 .. 397 |
| The card at a special value with a square root | no form with whole-number coefficients and no form with coefficients in a quadratic field, at 0 of 12 special values (N = 2, 3, 4) | 34 to 36 primes each |
| The equation of the return sum | order 4 with 2 shifts without q; with q = -1 the smallest order found is 10 (30 shifts, modulo a prime, 40 rows beyond the unknowns); for N = 3 none within 700 walk numbers. The plane alone stays at order 2 for every N | N = 1, 2, 3 |

Reading. The groups that do not commute have one shape: square roots stacked on the field of the N-th roots of 1,
with the roots of 1 permuting the square roots (order 8 over a field of degree 2, order 24 over a field of degree
3). The first part of the guess holds in the fields of the special values. The L-function with q on is not one
form of the tables, and the order of the equation says that it carries more numbers per prime than the 4 of the
plain mesh. The group of the L-function itself was not measured.

## The Pieces of the Mesh With q = -1: The Frobenius Polynomial (2026-12-20, `flux_pieces.py`)

The count of `flux_plane.py` holds several pieces, so no lookup of one card could fit. This script computes the
numbers of the system at a prime directly. Along the line of `E = M - u3 - u4` the equation is a product of two
curves of the square net, `u3 + u4 = M - E` and `w1 + w2 = P_N(E)`, and with `a_q(t)` the number of the curve at
t over the field of q elements,

    T_q(M) = sum over E of a_q(M - E) a_q(P_N(E))  +  (1 + q) at infinity

(the factor `1 + q` also at each E where both curves are singular) is minus the sum of the k-th powers of the
numbers at p, for q = p^k. The count of the numbers is `2n - 8`, with n the number of singular points on the line:
10 at a general M for q = -1, which is the order 10 measured from the walk numbers, and 8 or 6 at a special value.
The polynomial follows from T_q for q = p .. p^4, and its factors over the rational numbers are the pieces.

Check on the plain mesh: at M = 4 the two numbers are those of 12.4.a.a at 7 of 7 primes (11 to 31), exactly and
not only modulo p. At the top value M = 8 the four numbers split into two cards at 7 of 7 primes: 6.4.a.a and a
second one with a_p = 44, -26, 34, -76, -184, 174, 248 at p = 11 .. 31. It is p times the number of the
square-net curve at M = 8, the curve 24.2.a.a (a_p = 4, -2, 2, -4, -8, 6, 8), identified in the section on the
group of a family below.

| Special value, q = -1 | Numbers per prime | Pieces | Evidence |
|---|---|---|---|
| M = 0 | 8 | two pieces of 4, at every prime | 7 of 7 primes; each piece irreducible at 7 of 7 (at p = 31 the two coincide) |
| M = 2 | 6 | one piece of 6 | irreducible at 6 of 7 primes |
| M = 4 | 8 | one piece of 8 | irreducible at 6 of 7 primes |
| M = 6 | 8 | one piece of 8 | irreducible at 5 of 6 primes; p = 23 is a bad prime (23 divides (M + 4)^2 - 8) |
| M = 2 sqrt 2 | 8 | one piece of 8 | 3 of 3 primes where the root exists |
| M = 4 + 2 sqrt 2 (the top), 4 - 2 sqrt 2 | 8 | one piece of 8 | 3 of 3 and 2 of 2 (p = 23 is bad for the second) |

Two further measurements, from `flux_pieces.json` with PARI. Adjoining roots of 1 splits nothing: over
`Q(sqrt 2)`, `Q(i)`, `Q(sqrt -2)`, the 8-th and 16-th roots of 1, `Q(sqrt 3)`, `Q(sqrt -3)` and `Q(sqrt 5)` every
polynomial has the same factors as over the rational numbers (35 of 35 polynomials, in each of the 8 fields). The numbers of a piece come
in pairs with product p^3, and the sums of the pairs are permuted by the full symmetric group wherever the piece
is irreducible: order 24 for four pairs (19 of 19 polynomials), 6 for three pairs (7 of 7), 2 for two pairs
(17 of 17). A piece is therefore as large as its size allows: none is a card of two numbers in disguise, and none
is a form with numbers in a quadratic field.

Reading. With q = -1 the cards of two numbers per prime are gone at all 7 special values tried, and the system
carries one object of 6 or 8 numbers per prime (two of 4 at M = 0, where the equation has the mirror E -> -E).
The step from the plain mesh is from 2-by-2 matrices to 4-by-4, 6-by-6 and 8-by-8. No table of the LMFDB holds
objects of this size and weight, so the pieces are recorded by their polynomials in `flux_pieces.json`.

## The Constants of the Mesh With q = -1 (2026-12-20, `flux_constants.py`)

The return sum of the 4D mesh with q = -1 on one plane, continued to its seven special values. The walk numbers
are 1, 8, 152, 3872, .. (1, 8, 168, 5120, .. without q). The recurrence fitted has 10 shifts and order 15 and holds
on all 401 walk numbers; the constant reported is `y0 = M G(M)`, approached from above the real axis (at M = 0 it
is G itself). The imaginary part is `-pi M` times the number of states per unit of energy.

Check on the plain mesh, same code: `y0(8) = 8 Z0 = 24 L(6.4.a.a, 2)/pi^2`, with Z0 = 0.15493339023106021408;
`Re y0(4) = 12 L(12.4.a.a, 2)/pi^2`; `Im G(0) = -4 L(8.4.a.a, 1)/pi`; and `Im y0(4) = -0.7147132864`, the known
constant without a formula. 3 of 3 formulas recovered.

| M | Real part | Imaginary part | Digits |
|---|---|---|---|
| 4 + 2 sqrt 2 (the top) | 1.397807906104884981974 | 0 | 54 |
| 6 | 1.560371582170680422238 | -0.3933374801697241498779 | 54 |
| 4 | 0.9544090681472382742066 | -0.68651638333940865266 | 54 |
| 2 sqrt 2 | 0.7763005888194953052473 | -0.7611869069090779360307 | 54 |
| 2 | 0.3867668879873296023008 | -0.7929776416315394656255 | 45 |
| 4 - 2 sqrt 2 | 0.08102803322575556661153 | -0.4679665811070042054701 | 52 |
| 0 | 0 | -0.3602168345428657970082 | 46 |

Tests on the 12 numbers (`python3 flux_constants.py relations`). None is a whole-number combination of 1, 1/pi^2,
L(f, 1)/pi, L(f, 1)/pi^2, L(f, 2)/pi and L(f, 2)/pi^2 for any of the 66 forms f of weight 4 with whole-number
coefficients and level 2^a 3^b up to 200 (coefficients to 5000): 0 of 12. No relation holds among any one, two or
three of them together with 1, 1/pi, 1/pi^2 and the four constants of the plain mesh (coefficients to 2000): 0 of
298 sets. No relation holds among all 12 (coefficients to 300).

Physical numbers read from the table. The number of states per unit of energy at the centre of the band is
`0.3602168345/pi = 0.1146605` with q = -1, against `4 L(8.4.a.a, 1)/pi^2 = 0.1436737` without q. The return sum at
the top of the band is 1.3978079 against 1.2394671.

The guess of four independent constants at one special value was not tested: the return sum gives two numbers at a
special value, its real and imaginary parts. The fitted equation has three further singular points, at
w = -66.0156, -5.0039 and 105.8029, which are not special values of the mesh; they belong to the equation of order
15, which is larger than the smallest one of order 10.

## The Group of a Family Against the Force Group (2026-12-20, `group_moments.py`)

The question: is the group of the extension the force group of the system, or the same large group every time?
At a prime p the numbers of a family at M are the eigenvalues of a matrix of its group, and as M runs over Z/p
the matrices spread evenly over the group. The moments of the trace x over M identify it: an irreducible piece has
mean of x^2 equal to 1; the full symplectic group has mean of x^4 equal to 3, the least possible for more than two
numbers, and mean of x^6 equal to 14 for 4 numbers and 15 for 6 or more; a smaller group has a larger fourth
moment (4 for a product of two 2-by-2 groups acting on 4 numbers, 10 for 2-by-2 matrices acting on 10 numbers).

The mesh with q on one plane, from the exact sum T_p(M) at seven primes from 2003 to 8009 (39,000 values of M):

| System | Numbers per prime | x^2 | x^4 | x^6 | Group |
|---|---|---|---|---|---|
| plain mesh | 6 | 2.02 | 11.4 | 98.6 | two pieces: 4-by-4 symplectic and 2-by-2 (predicted 2, 11, 94) |
| q = -1 | 10 | 1.00 | 2.99 | 15.0 | one piece, full symplectic |
| q of order 3 | 18 | 0.99 | 2.95 | 15.1 | one piece, full symplectic |
| q of order 4 | 26 | 1.03 | 3.21 | 16.8 | one piece, full symplectic |

At single primes below 1100 the second moment wanders between 0.67 and 1.21; the values settle only at the larger
primes.

The cells of four variables, from the exact counts at six primes from 307 to 997 (3,600 values of M). In six
cells the count isolates the main piece:

| Cell | Force groups | x^2 | x^4 | x^6 | Group |
|---|---|---|---|---|---|
| f5 | SU(5) | 0.99 | 2.91 | 13.0 | 4-by-4 symplectic |
| K f4 | SU(2) and SU(4) | 0.95 | 2.80 | 14.0 | 4-by-4 symplectic |
| Q f4 | SU(4) and a square | 0.96 | 2.88 | 13.4 | 4-by-4 symplectic |
| K Q f3 | SU(2), SU(3) and a square | 0.98 | 2.82 | 12.7 | 4-by-4 symplectic |
| K^2 f3 | SU(2) twice and SU(3) | 1.99 | 11.1 | 99 | two pieces: 4-by-4 symplectic and 2-by-2 |
| f3^2 | SU(3), two faces | 2.00 | 10.8 | 89 | two pieces: 4-by-4 symplectic and 2-by-2 |

In the other 13 cells the count holds, besides the main piece, pieces of lower dimension multiplied by p or p^2,
which are of the same size or larger, and the moments of the count do not isolate the group: K^4 gives 9.96,
F3^2 gives 22, F5 gives 18, and K F4, K R4, Q F4, Q R4, R5 and S33 give values that grow with p. For K^4 the
number 10 is explained below. The gluon surface S33 is among the cells not measured.

Result: the group is the full symplectic group of its size in 10 of 10 systems measured, whatever the force
group: SU(2), SU(3), SU(4), SU(5), or a photon value of order 2, 3 or 4. The force group is not the group of the
extension. What changes with the force is the number of numbers per prime (6, 10, 18, 26 along the photon values)
and the roots of 1 in the special values and characters.

The second piece of the plain mesh. With y the trace of the square-net curve u + u' = M divided by sqrt(p), the
mean of x y is 1.04 and 0.99 at p = 2003 and 4001, and x - y has moments 1.03, 3.13 and 0.99, 3.05. The 2-by-2
piece of the plain mesh is therefore the square-net curve at the same M, times p, and the rest is one piece of 4
numbers with the full symplectic group. The count of the cell K^4 holds that curve three times over, which gives
1 + 9 = 10. At M = 8 the curve is 24.2.a.a, and p times its numbers are the second card of the section above
(7 of 7 primes).

## The Electron and the Photon Counted Together (2026-12-20, `joint_count.py`)

The setup. In `flux_plane.py` the photon value q on one plane is fixed. Here it is a variable g, on the smallest
cell that allows one: two sites A and B along step 1, with the faces between them carrying g and 1/g. The
electron's steps in the plane are the array with rows (y + 1/y, x + 1/x) and (x + 1/x, y g + 1/(y g)), and the
photon's own term is c (g + 1/g), with c the strength. The joint equation is

    (E - y - 1/y)(E - y' - 1/y') = (x + 1/x)^2,     E = M - c (y'/y + y/y'),     y' = y g.

Three exact statements.

1. With y' = y g the variable g is gone, and the system is a net with two vertices in the cell and three
   directions: the photon value is one more direction of the net. The count of the equation equals the count of
   the net at 36 of 36 cases (c = 0, 1, 2; p = 5, 7; every M).
2. At c = 0 the net is the net cds of the RCSR (13 of 13 walk numbers: 2, 0, 8, 0, 56, 0, 488, ...).
3. With s = y + 1/y, r = y' + 1/y', d = y'/y + y/y' the equation is (E - s)(E - r) = u_x^2 on the cubic surface
   s^2 + r^2 + d^2 - s r d = 4, the surface of the traces of two commuting 2-by-2 matrices and their product.

The special values as functions of c, from the conditions of Lagrange on the cubic:

| Kind | Special values of M |
|---|---|
| the four corners of the cubic | 2c + 4, 2c, 2c - 4, -2c ± 2√2, 2c ± 2, -2c ± 2 |
| new, with s = r = -1/(2c) | -2c - 1/(4c) + 2, + 0, - 2 |
| new, with s different from r | c (2 - v) - 8/(c v²), with c² v³ (v + 4) = 16 |

The two new kinds exist only for c different from 0: they come from the force. Checks: at c = 0 the first line
gives M² = 16, 0, 8, 4, the four special values of the recurrence of cds (4 of 4). Newton's method from random
complex starts at c = 1, 0.3, 2 found 38 special values, and 38 of 38 are formula values; 39 of the 48 formula
values were reached. The two further singular points of the recurrence of cds, M² = 1.0865 and 10.3704, are not
special values of the equation.

Three threshold strengths. The new levels lie on the real cell only in a range of c:

| Strength c | What happens |
|---|---|
| √2/8 = 0.17678 | a level with s different from r is born from the corners (2, -2) |
| 1/4 | the levels with s = r are born from the corner (-2, -2) |
| (1 + √5)/8 = 0.40451 | the level with s different from r merges into the level with s = r (16c² - 4c - 1 = 0) |

The levels found on the real cell by a direct search equal the predicted ones at 10 of 10 strengths (c = 0.10,
0.17, 0.185, 0.24, 0.26, 0.39, 0.40, 0.41, 0.50, 1.00): none below √2/8, one from 0.185, three from 0.26, two
from 0.41.

The field. The special values with s different from r are the roots of a polynomial of degree 4 over Q(c), for
example x⁴ - 12x³ + 40x² + 96x - 688 at c = 1. Its group is S4 at 8 of 8 strengths (c = 1, 2, 3, 5, 1/2, 1/3, 1/4,
3/4). The electron that does not feel the photon has whole-number special values alone; the plane at c = 0 has
√2; the force brings a field with a group that does not commute.

The size. The recurrence of the walk numbers has 7 shifts and order 7 at c = 0, against order 2 for the plane
with a photon step that the electron does not feel (orders 3 and 4 at c = 1 and 2). At c = 1 and c = 2 the joint
system has no recurrence within 201 walk numbers with at most 14 shifts and order 14. For the full system with
the steps 3 and 4 no recurrence was found at c = 0 within 700 terms; the comparison has orders 4, 5, 9 at
c = 0, 1, 2. The numbers per prime of the joint system at c different from 0 are the next target.

Cards. The count of the plane system modulo the primes 11 to 151 matches one form (weight 3, or the square of
a form of weight 2) at 0 of 63 special values (c = 0, ±1, ±1/2, ±1/4, 2), as for the mesh with q = -1.

Reading. The joint system is not built from the pieces of the electron and the photon: it is one net in which
the photon value is a direction, and the strength of the force is a second parameter beside M. The family has
two parameters, and its table of special values is a curve in the plane of (M, c), with its own special points
at c = √2/8, 1/4 and (1 + √5)/8. The cell has one photon value; a cell with more sites along step 1 has more.

## The Electron and Three Free Photon Values on a Cell of the 4D Mesh (2026-12-20, `joint_4d.py`)

The first test of the tower conjecture of `docs/SEARCH.md` on the 4D mesh. The cell has two sites A and B along
step 1 and one site along steps 2, 3, 4. After the phase at B is divided out, the variables are the step factor
x, the factors a_j of step j at A and b_j = a_j g_j at B. The g_j are three free photon values, one for each
plane through direction 1; the three planes (j, k) carry no value on this cell. The equation is

    (E - S_A)(E - S_B) = (x + 1/x)^2,     E = M - c (d_2 + d_3 + d_4),

with S_A and S_B the sums of s_j = a_j + 1/a_j and r_j = b_j + 1/b_j, and each (s_j, r_j, d_j) on the cubic
s² + r² + d² − s r d = 4. With every g_j = 1 it is the plain 4D mesh at M − 6c.

The cell is solved exactly. The derivatives of the equation along s_j, r_j, d_j are the same for every plane, so
the conditions for a singular point are the same three equations on each cubic, with one parameter ρ shared by the
planes. Away from the four corners of the cubic they have one solution:

    d(ρ) = ρ / (c² (1 + ρ)²) − ρ − 1/ρ,     s = −c (1 + ρ)(2 + ρ d)/ρ,     r − s = c (1 − ρ²)(2 − d)/ρ.

Each plane sits at this point or at a corner, and one equation ties the planes: 2(τ − 1/τ) = Σ (r_j − s_j) with
ρ = τ², and M = 2τ + Σ (s_j + c d_j). A configuration is the number k of planes at the point and the corners of
the others, and its special values are the roots of a polynomial in one variable. The second family, where the
two bands touch, has Σ (r_j − s_j) = 0. Limit: one plane gives the polynomial of degree 4 of `joint_count.py`
and the values −2c − 1/(4c) ± 2.

Result at c = 1 (the same at c = 2 and 3; one polynomial fewer of degrees 2 and 4 at c = 1/2):

| Degree | Polynomials | Group |
|---|---|---|
| 1 | 28 | none |
| 2 | 7 | √2, √5, √10 |
| 3 | 2 | S3 |
| 4 | 7 | S4 |
| 5 | 2 | S5 |
| 10 | 4 | S10 |

Every polynomial of degree above 2 has the full symmetric group: 59 of 59 over c = 1, 2, 1/2, 3. The group S10 is
shown by a cycle of length 7 modulo a prime together with a discriminant that is not a square. Check: Newton's
method on the original equation in the 8 unknowns x, a_j, b_j, M at c = 1 found 60 special values, and 60 of 60
are on the list; 60 of the 98 listed values with u_x² = 4 were reached.

Against the prediction. The top layer is a full symmetric group in every case, as predicted. Its degree is not 4
for each photon value: it is 3, 4, 5 or 10, and the degree 10 occurs when one or two planes sit at a corner with
s = −r. The lower layer is square roots alone, as predicted, but it is not √2 alone: the corners give
2√(1 + m²) for m = 1, 2, 3 planes at a corner with s = −r, which is √2, √5, √10. These square roots count planes;
they are not roots of 1 of the size of the cell. No cube root or other root of 1 occurs.

What this cell does not hold: the photon values of the planes (2, 3), (2, 4), (3, 4), which need two sites along
a second direction, and the numbers per prime.

## The Photon Value With the Full Mesh Derivative (2026-12-20, `flux_full.py`)

The user asked whether the lattice gauge covariant geometric derivative was modelled properly on the stencils.
It was not. `flux_plane.py`, `flux_pieces.py`, `flux_constants.py`, `joint_count.py`, `joint_4d.py` and
`joint_rotor.py` take the sum of the steps, Σ (T_i + 1/T_i), as the equation. That is the whole of D² only when
there is no field. Their results are results on a particle with charge and no spin.

The square of the derivative. With D = Σ wedge_i (T_i − 1) + contract_i (1 − 1/T_i) of `ga.py`, T_i = X_i U_i,

    D² = Σ_i (T_i + 1/T_i − 2)
       + w_1 w_2 [T_1, T_2] + c_1 c_2 [1/T_1, 1/T_2] − w_1 c_2 [T_1, 1/T_2] − w_2 c_1 [T_2, 1/T_1]   (one such term per plane)

The second line is the plane term: the amount by which two steps fail to commute, acting between a basis
k-vector and its product with the bivector of the plane (vertex and face, edge e_1 and edge e_2).

The half-turn photon value on the plane of steps 1 and 2 (q = −1). Checked as identities of arrays of 32 rows:
with no field D² = u_1 + u_2 + u_3 + u_4 − 8 on the 16 parts; with q = −1 the plane term K has K² = 4 and
anticommutes with the hopping of the plane, and with M = μ + 8

    (M − u_3 − u_4)² = u_1² + u_2² + 4      on all 32 parts          (hopping alone: u_1² + u_2²).

All parts obey one equation. In the variables of `flux_plane.py` it is P(M − u_3 − u_4) = w_1 + w_2 with
P(E) = E² − 8 in place of E² − 4.

| | Hopping alone | Full derivative |
|---|---|---|
| Special values of the plane | 0, ±2, ±2√2 | ±2, ±2√2, ±2√3 |
| The centre of the plane | the two bands touch at 0 | no state between −2 and 2 |
| Top value of the 4D mesh | 4 + 2√2 | 4 + 2√3 |
| Numbers per prime at a general M | 10 | 12 (p = 11; 13 is a bad prime of M = 1) |
| Numbers per prime at M = 2 | 6 | 8 (7 of 7 primes, one piece at 6 of 7) |
| Numbers per prime at M = 6 | 8 | 10 (3 of 3 good primes; 11 and 23 are bad) |
| A form with two numbers per prime at a whole M | 0 of 10 | 0 of 5 (M = 6, 2, 0, 4, 8) |
| Equation of the return sum | 10 shifts, order 15 | 11 shifts, order 24, checked on 801 walk numbers |
| Return sum at the top value | 1.3978079061 | 1.5463998199172687352 |
| States per unit of energy at the centre | 0.1146606 | 0.0947237 (Im G(0) = −0.29758256071033645918) |

The walk numbers of the mesh are 1, 12, 296, 9408, 339624, ... in M²; the second is 8 from the plane (2 + 2 + 4)
and 4 from the other two steps. At M = 2√2, 2√3 and 4 − 2√3 the count gives 10 numbers per prime at the good
primes among 11 to 23 (1, 2 and 2 primes). At the top value and at 4 + 2√2 every prime tried is a bad prime,
where two special values meet modulo p.

The constants of the return sum, y0 = M G from above the real axis (real part, imaginary part; 45 digits or more,
37 at M = 0):

| M | Real part | Imaginary part |
|---|---|---|
| 4 + 2√3 | 1.5463998199172687352 | 0 |
| 4 + 2√2 | 1.7829760103389821828 | −0.44202754549650879863 |
| 6 | 1.3550359135316397743 | −0.8396122086000785683 |
| 2√3 | 0.75273350286678230731 | −0.95301390843247719206 |
| 2√2 | 0.30058907867111910928 | −1.0138369654346570503 |
| 2 | 0.036101711374580142948 | −0.50854801640047757343 |
| 4 − 2√2 | 0.088943031722602911436 | −0.29708793465893403786 |
| 4 − 2√3 | 0.019415858470478158456 | −0.16116664739594411005 |
| 0 (G itself) | 0 | −0.29758256071033645918 |

Reading. The plane term acts as a mass of size 2: it opens a gap where the spinless equation had touching bands,
and it brings √3 into the field of the special values beside √2. The shape of the earlier result stays: with a
photon value there is no form with two numbers per prime, and each special value carries one large piece. The
pieces are larger by two numbers per prime. A formula for the constants was not searched.

Next. The same derivative for q of order 3 and 4, where the plane term does not anticommute with the hopping,
and for a free photon value, where the joining of the field's own term to M is still a guess.

## Interacting QED on a Cell of the 4D Mesh (2026-12-20, `qed4d.py`)

The user set the goal: 4D DSTA interacting QED, with no stand-ins. This section replaces the joint cells of
`joint_count.py`, `joint_4d.py` and `joint_rotor.py`, which used the hopping alone and a joining term put in by hand.

The fields. At every site an electron field ψ with 16 parts, one for each basis k-vector. On every edge a photon
turn U, a unit. The value of a face is the product of its four turns. Signature (+, −, −, −).

The action. One function of the fields, with nothing put in by hand:

    S = ψbar (D_U + m) ψ + β Σ_faces σ_μ σ_ν (2 − F − 1/F),      β = 1/e²
    D_U = Σ_μ wedge_μ (T_μ − 1) + contract_μ (1 − 1/T_μ),         (T_μ ψ)(x) = U_μ(x) ψ(x + μ)

The equations are the critical points of S: (D_U + m) ψ = 0 for the electron, and for every edge
β d(face sum)/d(turn) = − ψbar (dD_U/d turn) ψ for the photon. The right side is the electron's current.

The variety. The electron's equation has a solution only on the hypersurface P(U; μ) = 0, μ = m², where P is the
characteristic polynomial of D_U². On it the current is a multiple of the gradient of P. So the solutions of the
coupled equations are the critical points of the face sum on the hypersurface P = 0. The charge e and the size of
ψ enter through one number, the multiplier, and drop out of the list of solutions. Checked with ψ and ψbar
computed from the kernel of D_U + m: the current is a multiple of the gradient of the face sum on all 8 edges at
20 of 20 solutions.

The equation P on seven cells (random rational turns; a change of phase at every site leaves P alone, 7 of 7):

| Cell | Sites | Turns left after the change of phase | P: degree in μ × multiplicity | Hopping alone |
|---|---|---|---|---|
| 1 × 1 × 1 × 1 | 1 | 4 | 1 × 16 | 1 |
| 2 sites, in space or in time | 2 | 7 | 2 × 16 | 2 |
| 3 sites in a row | 3 | 10 | 6 × 8 | 3 |
| 2 × 2, in space or with time | 4 | 13 | 32 × 2 | 4 |
| 2 × 2 × 2 | 8 | 25 | 64 × 2 | 8 |

A cell a × b × c × d is the 4D mesh with the fields required to repeat after a steps in the first direction, b in
the second, and so on. The 2 × 2 cell has four sites, and the 2 × 2 × 2 cell has eight, the corners of a cube.
Every site has four edges, so a cell of n sites has 4n turns, and the change of phase at the sites removes n − 1
of them: 4n − (n − 1) = 3n + 1 unknowns. The variety P = 0 is one equation in those unknowns, so it has 3n
dimensions: 12 on the 2 × 2 cell and 24 on the 2 × 2 × 2 cell. It is not a curve or a surface. The field equations
then pick out finitely many points on it. A larger cell lets the photon field vary over more sites, and the full
theory is the limit of large cells.

The cell of one site has no face value other than 1; its turns are the step factors and P is the free equation.
From four sites on, the degree is 8 for each site: the 16 parts split into the even and the odd basis k-vectors,
which carry the same equation, and the 8 parts of each half are mixed by the photon field.

The cell of two sites, exact (20 of 20 random rational turns, the doubled direction d in space and in time):

    (μ − S_A)(μ − S_B) = (h + 1/h + 2) + Σ_j σ_d σ_j (2 − g_j − 1/g_j)      on all 32 parts

S_A and S_B are the hopping at the two sites, h is the turn round the doubled direction, and g_j is the face value
of the plane (d, j). The last sum is what the hopping alone leaves out. It is half the face sum of the photon: on
this cell the spin term of the electron is the photon's own action. The half-turn value g = −1 gives the 4 of
`flux_full.py`.

The solutions of the field equations on the cell of two sites (doubled direction in space). Each direction j has
the two step sums s_j, r_j and the face sum d_j on the surface s² + r² + d² − s r d = 4. A direction sits at one
of four corners or at a smooth point, and the smooth points of all directions coincide. With p = κ/E_B and
q = κ/E_A (κ the multiplier, E = μ − S), the smooth point is s = (1 + q² − p²)/q, r = (1 + p² − q²)/p, and (p, q)
lies on a conic. Each configuration gives one polynomial in one unknown.

| μ = m² | Solutions as (s, r, d) | As turns | Polynomials | Degrees | Groups of degree above 2 |
|---|---|---|---|---|---|
| 1 | 344 | 776 | 64 | 1, 2, 3, 4 | S3 at 18, S4 at 14, the group of 8 elements at 4 |
| 1/4 | 344 | 776 | 64 | 1, 2, 3, 4 | S3 at 18, S4 at 14, the group of 8 elements at 4 |
| 2 | 166 | 374 | 42 | 1, 2, 3 | S3 at 8 |
| 4 | 234 | 532 | 37 | 1, 2, 4 | S4 at 2, the group of 8 elements at 2 |

The full symmetric group holds at 74 of 84 polynomials of degree above 2. The 10 quartics with the group of 8
elements are not unchanged under the swap of the two sites; the symmetry behind them is not identified. An
independent search by Newton's method on the seven equations found 81 multipliers at μ = 1, and 81 of 81 are on
the exact list of 97. The family of solutions with multiplier 0 (E_A = E_B = 0) has positive dimension and is
left out.

Against the joint cell of `joint_4d.py`: the shape was right (critical points with one multiplier), the spin term
was missing, and the degrees 5 and 10 found there do not occur.

The quantum form of the same object, stated and not yet counted. With ψ summed out, the partition sum modulo p is

    Z_p(β, μ) = Σ over the turns U of  χ(β × face sum) × (number of ψ with (D_U + m) ψ = 0),

a sum of a character over the points of the hypersurface P = 0. The count of solutions of K ψ = 0 over the step
factors, which the repository has used from the start, is this sum on the cell of one site. A guess to test: the
number of numbers per prime of Z_p equals the number of critical points, 344 on this cell at a general mass.

Next. The cell of four sites, the first with a face of four different edges, where P has degree 32; the sum Z_p
on the cell of two sites and its numbers per prime; the symmetry behind the 10 quartics.

## The Face-Gear Settings That Admit a Rotor Solution (2026-12-21, `gear_count.py`)

The gear form. The steps do not commute, T_μ T_ν = F_μν T_ν T_μ, and the photon F is a gear on every face. With
one photon wavelength, F repeats after two steps along one direction d. The faces of the three planes (d, j) carry
g_j at one site and 1/g_j at the next, and the faces of the other three planes carry 1. The closing condition on
cubes holds for every (g_1, g_2, g_3). A face-gear setting is the triple g. The electron is the rotor ψ, with 8
parts at a site (vertex, six faces, hypervolume), and its equation is D² ψ = m² ψ.

The equation in face gears. It is the two-site equation of `qed4d.py` with b_j = a_j / g_j:

    (m² − S(a)) (m² − S(a/g)) = (h + 1/h + 2) + Σ_j σ_d σ_j (2 − g_j − 1/g_j),      S(a) = Σ_j σ_j (a_j + 1/a_j − 2) − 2 σ_d

a_j is the electron's step factor along j at the first site, and h is its factor for two steps along d (T_d² = h).
The last sum holds the face gears alone.

The count. For g in (F_p^*)³, n(g) is the number of step factors (a_1, a_2, a_3, h) in (F_p^*)⁴ on the equation,
and the setting admits a rotor solution when n(g) > 0. Hand case: p = 3, no photon (g = 1), a = (1, 1, 1), d in
space, m² = 1. Then S = 2 and the equation is (1 − 2)² = h + 1/h + 2, which holds for h = 1 and fails for h = 2.

Checks. The rotor has a solution exactly where the equation holds at every setting of the seven gears for
p = 3, 5, 7 (128 of 128, 16,384 of 16,384, 279,936 of 279,936), from the rank of D² − m² on the 16 even parts of
the cell. The solution space has 8 dimensions, or 16 where the two roots of the equation coincide.

Result at m² = 1, d in space. Every face-gear setting admits a rotor solution: 72,544 of 72,544 settings over ten
primes. The equation does not restrict the face gears. It sets the number of electron step factors on each.

| p | Settings admitting, of (p − 1)³ | n(g), least to most | n at no photon | Total | Total − (p − 1)⁷/p |
|---|---|---|---|---|---|
| 3 | 8 of 8 | 4 to 8 | 8 | 50 | +7 |
| 5 | 64 of 64 | 16 to 86 | 42 | 2,952 | −325 |
| 7 | 216 of 216 | 136 to 310 | 214 | 41,494 | +1,503 |
| 11 | 1,000 of 1,000 | 472 to 1,252 | 855 | 906,649 | −2,442 |
| 13 | 1,728 of 1,728 | 1,156 to 2,016 | 1,510 | 2,760,900 | +4,607 |
| 17 | 4,096 of 4,096 | 3,076 to 4,414 | 3,872 | 15,715,242 | −75,079 |
| 19 | 5,832 of 5,832 | 4,224 to 6,388 | 5,576 | 32,253,570 | +31,463 |
| 23 | 10,648 of 10,648 | 8,628 to 12,648 | 10,568 | 108,388,848 | −61,495 |
| 29 | 21,952 of 21,952 | 18,788 to 23,941 | 20,450 | 465,118,276 | −155,121 |
| 31 | 27,000 of 27,000 | 23,898 to 32,602 | 27,432 | 705,792,710 | +308,839 |

Teeth. The units modulo p are the settings of a gear with p − 1 teeth, and a gear with N teeth (N a divisor of
p − 1) is the subgroup of N-th roots of 1. The same count with the face gears kept to N teeth and the electron's
step factors free, on the ladders the ten primes hold:

| p | Teeth | Settings admitting | n(g), least to most | Mean n(g) | (p − 1)⁴/p |
|---|---|---|---|---|---|
| 17 | 1, 2, 4, 8, 16 | 1, 8, 64, 512, 4,096 (all) | 3,872; 3,252 to 4,036; 3,252 to 4,232; 3,252 to 4,414; 3,076 to 4,414 | 3,872.0, 3,749.8, 3,850.9, 3,840.6, 3,836.7 | 3,855.1 |
| 19 | 1, 3, 9 | 1, 27, 729 (all) | 5,576; 5,071 to 6,010; 4,618 to 6,120 | 5,576.0, 5,299.3, 5,563.3 | 5,525.1 |
| 29 | 1, 2, 4 | 1, 8, 64 (all) | 20,450; 19,844 to 22,600; 18,956 to 22,600 | 20,450.0, 21,174.2, 20,681.7 | 21,195.0 |
| 31 | 1, 5 | 1, 125 (all) | 27,432; 24,855 to 28,177 | 27,432.0, 25,840.8 | 26,129.0 |

Reading. This is a point count on the characteristic polynomial of the cell, the commuting part of the problem,
and the existence question is empty there. The gear form and the predicted ladders are in `docs/SEARCH.md`, "The
Gear Form and the Ladder Conjecture".

The ten quartics of `qed4d.py` with the group of 8 elements, measured the same day: each is a square root on a
quadratic field, and the pairs (inner field, second field) are (−1, 17) and (39, −2415) at m² = 1, (6, −15) at
m² = 4, and (−72609, 15873585) and (2279, −608695) at m² = 1/4, each pair at two polynomials.

## Interacting QED on the Two-Site Cell in Tooth Numbers (2026-12-21, `tooth_count.py`)

The cell. Two sites along a direction d of space on the 4D mesh, with seven turns: a_j and b_j round the three
other directions at the two sites, and h round d. The photon's gears are g_j = a_j / b_j on the three planes
(d, j). With c = m² − 4,

    P = E_A E_B − (h + 1/h) − K,     E_A = c − Σ_j σ_j (a_j + 1/a_j),     K = 4 − Σ_j s_j (g_j + 1/g_j),

and s_j = σ_d σ_j is −1 for the plane with time and +1 for the two planes of space. This is `equation()` of
`qed4d.py`. The weight of the electron is P⁸: the determinant of D² − m² on the rotor's 16 parts of the cell
(4 of 4 random rational turns). The weight of the photon is Π_j exp(x_j (g_j + 1/g_j)), with x_j the stiffness of
plane j.

The method. The turns b_j and h do not enter the photon's weight. The mean of P⁸ over them is a sum over whole
numbers k = (k_0, k_2, k_3), one for each gear: ⟨P⁸⟩ = Σ_k T_k(c) g^k. k_j is the number of teeth by which the
electron's closed walks turn gear j. The sum over the gears then puts one weight on each face:

| Where | The weight of a face with tooth number k |
|---|---|
| The laboratory | the Bessel function I_k(2x) |
| N teeth | the mean of exp(x (g + 1/g)) g^k over the N-th roots of 1 |
| Modulo p | the Kloosterman sum Σ_g χ(x (g + 1/g)) w(g)^k over the units modulo p |

A term of P⁸ has at most 8 steps along one turn, so from 9 teeth on the table T is the same for all three.

The table. 745 of the 4,913 tooth numbers with |k_j| ≤ 8 carry a term, and the largest tooth number is 8. The
table is unchanged under g_j → 1/g_j and under the swap of the two planes of space. The term without gears is

    T_0 = c¹⁶ + 304 c¹⁴ + 34,216 c¹² + 1,724,800 c¹⁰ + 41,594,140 c⁸ + 444,846,976 c⁶ + 2,114,605,024 c⁴
          + 1,535,539,456 c² + 6,420,196,960.

The first terms with a gear are 56 c¹⁴ (g + 1/g) for the plane with time and 72 c¹⁴ (g + 1/g) for each plane of
space. By hand: 8 (1 + s_j) from one factor of P, and 56 from two factors that each hop once round direction j,
one at each site.

Checks. The table equals the direct mean over b_j and h at 5 of 5 random gears and masses, exactly, modulo the
prime 1,073,742,169. With 18 teeth and m² = 1 it equals the direct sum over all 18⁷ settings at each of the 5,832
gear settings, to 7 × 10⁻¹⁴ of the largest value.

The first numbers of the interacting cell, at m² = 1 with stiffness x = 1 on every plane. The mean gear
(g + 1/g)/2 of a face:

| | Mean gear |
|---|---|
| Without the electron | I_1(2)/I_0(2) = 0.6977746580 |
| With the electron, plane of time and d | 0.8023291987 |
| With the electron, each plane of space and d | 0.8381557587 |

The electron stiffens every plane, and the planes of space more than the plane with time. Modulo 19 the sum with
the Kloosterman weight from the table equals the direct sum over the units to 3 × 10⁻¹¹.

What this cell does not hold: the three planes without d, and any cube. The stiffness x_j is left free for each
plane; the sign of the plane with time against the planes of space is a choice of the reader.

## The Two-Site Cell on the Ladder of 2, 4, 8, 16 Teeth (2026-12-21, `tooth_ladder.py`)

Every one of the seven turns is an N-th root of 1. For a setting U the electron's equation is a quadratic in c,
P = c² − e_1 c + e_2, and the rotor has a solution at the levels c = (e_1 ± √Δ)/2, Δ = e_1² − 4 e_2. The numbers
e_1, e_2, Δ lie in K_N, the real part of the field of N-th roots of 1: the rationals for N = 2 and 4, the
rationals with √2 for N = 8, a field of degree 4 for N = 16.

The level field. It is K_N with the square roots of every Δ. The rank is exact, from the factorisation of each Δ
into primes of K_N and its signs.

| Teeth | Settings | Distinct Δ | Classes modulo squares | Rank r | Primes that occur + signs | Group order | Commuting |
|---|---|---|---|---|---|---|---|
| 2 | 128 | 10 | 7 | 5 | 5 + 0 | 2⁵ | yes |
| 4 | 16,384 | 36 | 21 | 11 | 10 + 1 | 2¹¹ | yes |
| 8 | 2,097,152 | 714 | 414 | 174 | 172 + 2 | 2¹⁷⁴ × 2 | no |
| 16 | 268,435,456 | 68,279 | 44,423 | 16,822 | 16,818 + 4 | 2¹⁶⁸²² × 4 | no |

At 2 teeth the square roots are those of 2, 3, 5, 7, 11. At 4 teeth they are those of −1, 2, 3, 5, 7, 11, 13, 17,
19, 29, 31: the gear with 4 teeth brings i. The rank equals the number of primes that occur plus the number of
signs at 3 of 4 rungs, and at 2 teeth every Δ is positive. The group is the largest that the primes allow.

The pieces of the L-function. A class of Δ that the symmetries of K_N move through s classes gives a piece with s
numbers per prime.

| Teeth | Pieces with 1 number per prime | With 2 | With 4 |
|---|---|---|---|
| 2 | 7 | | |
| 4 | 21 | | |
| 8 | 22 | 196 | |
| 16 | 21 | 197 | 11,002 |

The pieces with one number per prime are the L-functions of quadratic fields. The pieces with two are of the kind
of the fourth roots of 2 (`docs/SEARCH.md`, "A Ladder by Hand"): a_p is 2, 0 or −2. The first rung that does not
commute is 8 teeth, where K_N first has a symmetry to move the square roots.

The count modulo p. The number of pairs (setting, m²) modulo p at which the rotor has a solution equals the sum
over the settings of 1 + (Δ/p): 13,944 at 4 teeth and p = 13, and 2,155,764 at 8 teeth and p = 17, each equal to
the direct count.

The walks that go all the way round. The sum of P⁸ over all settings differs from the table of the circle first
at c^(16 − N), by 12 × C(8, N): 336 at c¹⁴ for 2 teeth, 840 at c¹² for 4 teeth, 12 at c⁸ for 8 teeth (3 of 3).
These are the walks of N steps round one turn at one site. At 16 teeth the sum equals the circle. The prediction
written before the run named c⁰ for 16 teeth, and it was wrong: a term of P⁸ has at most 8 steps along one turn.

The growth in powers of 2. P at the flat setting, every turn 1, is m² (m² − 4).

| Measured | Result | Cases |
|---|---|---|
| Odd m²: the power of 2 in the product of P over all settings | 0 | 12 of 12 (m² = 1, 3, 5 at four rungs) |
| One gear with 2ⁿ teeth, the other turns at 1, even m² | the power of 2 rises by 2 at every rung, 2n + 5 or 2n + 3 | 40 of 40 steps (m² = 6, 8, 10, 12, two planes, n = 1 to 6) |
| All seven turns, m² = 12: the power of 2 divided by N⁶ | 5.81, 7.64, 8.34, 8.48 at 2, 4, 8, 16 teeth | one setting with P = 0 left out |
| The same at m² = 10, 8, 2 | 8.45, 8.45, 8.41 at 16 teeth | 1,205, 29,206 and 210,899 settings with P = 0 left out |

The rise by 2 at every rung is the growth law of Iwasawa with λ = 2 and μ = 0. The law holds for any polynomial,
and the object that governs every rung is the electron's polynomial written in T = g − 1, around the flat gear.
The 2 is the double zero of the curvature: g + 1/g − 2 = T²/(1 + T). By hand for m² = 6 and the plane with time,
P = 12 − 5 T²/(1 + T): the two settings g = ±1 give 12 and 32, and the 2^(k−1) settings of order 2^k give 2
together, so the power is 2n + 5. The ladder of the prime 2 sees the cell only at even m², and the ladder of a
prime ℓ sees it when ℓ divides m² (m² − 4).

Against the prediction of `docs/SEARCH.md`. The orders 8 and 128 were written for a uniform gear on a cell of N
sites, where the arrays have N rows. On the cell of two sites the step along d turns a gear into its inverse, the
arrays have 2 rows at every N, and the levels are square roots at every rung. The orders measured here do not
test those numbers. The cell of N sites is the next target.

## Vacuum Polarization on the 4D Mesh (2026-12-21, `vacuum_polarization.py`)

The question. How much does the electron stiffen a photon gear of wavelength N? This is the running of the charge,
the first number of QED with a universal value.

The setup. The electron with 16 parts at every site and the mesh derivative with a turn on every edge. All four
directions have the same sign, so D² = −k², k² = Σ_μ (2 − 2 cos p_μ), and the weight det(D + m) is positive. A
weak photon wave of wavelength N along a direction d sits on the edges of a direction j,
U_j(x) = exp(iθ cos(2π x_d / N)). Its faces lie in the plane (d, j) and cost θ² (1 − cos k) per site, k = 2π/N.
The effective action of the gear is β Σ_faces (2 − F − 1/F) − log det(D + m), so to second order the electron
adds to β

    δβ(N, m) = −Π / (2 (1 − cos k)),        Π = (1/sites) d²/dθ² log det(D + m) at θ = 0.

In the usual units β = 1/(2e²), and the change of 1/e² is 2 δβ.

The formula, from the second-order change of the determinant with {wedge_μ, contract_ν} = δ_μν:

    Π = mean over p of  −8 (1 − cos p_j)/E − 8 [−m² + 2 sin² p_j + ⟨D, D′⟩] / (E E′),
    E = m² + k²(p),   E′ = E at p + k e_d,   ⟨D, D′⟩ = Σ_{μ≠d} (2 cos p_μ − 2) + cos p_d + cos(p_d + k) − cos k − 1.

Checks. The formula equals the determinant itself, with θ changed by hand, on 3 of 3 finite meshes (4·3·2·2,
6·2·3·1, 5·4·1·2 sites; differences 7 × 10⁻¹⁰ to 2 × 10⁻⁸). The sum over momenta written with Bessel functions
equals the sum on a mesh of 24⁴ sites to 2 × 10⁻¹². A wave of infinite length is no field: the two terms cancel
to 10⁻¹⁷.

δβ(N, m²):

| N \ m² | 4 | 1 | 0.25 | 0.0625 | 0.01 | 0.001 | 0.0001 |
|---|---|---|---|---|---|---|---|
| 2 | 0.03205 | 0.06634 | 0.08643 | 0.09355 | 0.09582 | 0.09623 | 0.09627 |
| 4 | 0.03270 | 0.07037 | 0.09574 | 0.10614 | 0.10976 | 0.11043 | 0.11050 |
| 16 | 0.03334 | 0.07500 | 0.11083 | 0.13539 | 0.15198 | 0.15707 | 0.15769 |
| 64 | 0.03339 | 0.07541 | 0.11267 | 0.14171 | 0.17260 | 0.19718 | 0.20395 |
| 256 | 0.03339 | 0.07544 | 0.11279 | 0.14220 | 0.17538 | 0.21311 | 0.24085 |
| long | 0.03339 | 0.07544 | 0.11280 | 0.14224 | 0.17559 | 0.21503 | 0.25399 |

A short wave stops growing as the electron gets light, and a long wave grows as a logarithm.

The result, for a long wave and a light electron:

    δβ = ln(1/m²)/(6π²) + Z0/3 + 2 ln 2/(3π²)
    2 δβ = δ(1/e²) = (1/(3π²)) [ln(16/m²) + 6 L(6.4.a.a, 2)]

The coefficient of the logarithm is exact: the integrand has the expansion h_1/σ with h_1 = 2/3 as a fraction, and
4 h_1/(16π²) = 1/(6π²). This was the prediction written before the run. The 16 parts are 4 electrons of the usual
kind, and each adds ln(1/m²)/(12π²) to 1/e², the textbook running of the charge: 1/α changes by 2/(3π) for each
factor e of length. The constant is c0 = 0.0984647919254753223009048023671230360116380662, and
3 c0 − Z0 − 2 ln 2/π² = 9 × 10⁻⁴⁹, found by a search for a relation among c0, 1, Z0, Z1, 1/π², ln 2/π². Z1 does
not enter. With F0 = γ + 4 ln 2 + (2π²/3) Z0 the same result reads δβ = (F0 − γ − ln m²)/(6π²) + (2/9) Z0.

Literature. The coefficient of the logarithm is textbook QED. The constant is the mesh's own, and a search with
its digits found nothing; the nearest work found is lattice QED with one-sided differences (hep-lat/9610001),
which reports the correct limit of the vacuum polarization and no such constant.

What this is not. It is one loop: the electron's answer to a weak gear, with no second gear exchanged. The
constant belongs to this mesh and this derivative, and only the logarithm is measured in the laboratory.

Next. The level of the rotor in a weak uniform gear (g = 2), and then the same level with one gear exchanged,
whose long-wave limit is the correction α/2π.

## The Mean of log P Against Values of L-Functions (2026-12-21, `mahler_check.py`)

The question. On the infinite mesh the electron's weight in a fixed gear is exp(sites × 4 × mean of log P), where P
is the equation of the cell and the mean runs over the electron's step factors. No large mesh is needed: the cell
with its step factors left free is the whole mesh. The mean of log P over a torus is the Mahler measure of P. Is it
a value of the L-function that the count modulo p gives for P = 0?

The equation, on the cell of two sites of the 4D mesh with all four directions of the same sign:

    P = (m² + K_A)(m² + K_B) − (h + 1/h + 2) − Σ_j (2 − g_j − 1/g_j),     K_A = 2 + Σ_j (2 − a_j − 1/a_j)

and det(D + m) on the 32 parts of the cell is P⁸ (4 of 4 random settings). With a gear g = exp(iφ) on one plane
and W = m² + 8 − 2 cos p_2 − 2 cos p_3:

    φ = 0:   P = (W − 2 cos p_1)² − 4 cos² p_d            two copies of the free mesh
    φ = π:   P = W² − 8 − (y + 1/y) − (z + 1/z)           a square net at energy W² − 8, in the gear's plane

A gear of 2 teeth replaces the energy of the square net in its plane by a quadratic in the energy of the rest. For
a scalar the same equation reads W² − 4; the rotor differs from a scalar by the gear's own term 2 − g − 1/g = 4.

| Case | Count modulo p | Mean of log P | Result |
|---|---|---|---|
| By hand: the square net with 2 teeth on every face, at E = 3. Its equation is E² − 4 − X − 1/X − Y − 1/Y (4 of 4 settings), the flat net at k = 5. | the curve 15.a, a_p at 8 of 8 primes | 1.50798260227951338824923540002 | 6 L'(15.a, 0), ratio 6 to 30 digits |
| The flat 4D mesh, m = 0 | 6.4.a.a (earlier) | 2 ⟨ln k²⟩, ⟨ln k²⟩ = 1.999707644517312559687… | ⟨ln k²⟩ = 12 L'(6.4.a.a, 0) + (14/3) ζ(3)/π², difference 2 × 10⁻⁴⁶ (found earlier in `lattice_slopes.py`) |
| The 4D mesh with 2 teeth on one plane, m = 0 | not counted | 3.912444341496657475455619561746806866899 | no relation with the flat numbers in 4 searches |

- The statement holds in the two cases where the L-function is known. In the hand case the gear moves the net
  along its own family, from energy 3 to k = 5, and the count and the mean land on the same curve.
- The gear of 2 teeth on the 4D mesh gives a new number. Its variety is a different one from the flat mesh: two
  square nets tied by t = W² − 8 in place of t = W. The searches held 1, ln 2, ln 3, the slopes of 6.4.a.a at 0
  and −1, ζ(3)/π², L(6.4.a.a, 2)/π², Catalan/π and the slopes of 24.a and 15.a. Its L-function is the next target.
- The gear lowers the mean by 0.08697094753796764392, so the electron's free energy per site rises by 0.347883790152
  at 2 teeth: the electron resists the gear.
- The mean along the gear angle at m² = 1, minus its flat value 4.2776566714: −0.0631413677 (2 teeth),
  −0.0480075237 (3), −0.0324192079 (4), −0.0164041881 (6), −0.0096541059 (8), −0.0025207593 (16).
- The curvature of the mean at φ = 0 gives the electron's addition to β as 0.06633621, equal to the vacuum
  polarization at wavelength 2 from `vacuum_polarization.py` to 8 digits. The mean of log P and the vacuum
  polarization are one function read at two places.
- The table of `tooth_count.py` took the mean of P⁸, which treats the cell as a closed box. The mean of log P is
  the quantity of the infinite mesh.

## Asymptotic Freedom on the 4D Mesh (2026-12-21, `asymptotic_freedom.py`)

The question. Does the method of the vacuum polarization carry over to a group whose gears do not commute? The
test is the most known number of the strong force: the gluons soften their own gear, with coefficient 11n/3.

The gear form. A step along an edge carries a turn U in SU(n), T_μ T_ν = F_μν T_ν T_μ with the gear F in SU(n) on
the face, and the weight of a setting is exp(−s/g²), s = Σ_faces 2 (n − Re tr F). Nothing else is put in. The
background is a weak wave of wavelength N along one direction, on the edges of a second, in one fixed direction H
of the group: U_1(x) = exp(iθ cos(2π x_0/N) H), tr H² = 1/2. It costs s = θ² (1 − cos k)/2 per site.

The fluctuation. Every edge turn is written exp(iq) U and s is taken to second order in q. For one face with
edges 1..4 (signs e = + + − −), V the gear of the face and Q_i the q of edge i carried to the corner of the face:

    s_2 = Re tr[(Σ_i e_i Q_i)² V] + Σ_{i<j} e_i e_j Re tr([Q_i, Q_j] V)

The first term is the curl of q weighed by the gear. The second is the gear turning the pair of fluctuations on two
edges of its own face, and it is the term that makes a gluon differ from four scalars. With H the matrix of s_2 and
G the change of q under a change of frame at the vertices, (G w)_μ(x) = w(x) − U w(x + μ) U⁻¹, the weight of the
background to first order in 1/g² is exp(−Γ),

    Γ = s/g² + ½ log det(H + G Gᵀ + m²) − log det(Gᵀ G + m²),      δ(1/g²) = Π / (1 − cos k),

with Π the second derivative of the two log det in θ per site. The mass m² holds the fluctuations away from zero
and plays the part of the electron's mass.

Roots. For SU(2) the fluctuation splits into a neutral part and a part W of charge 1, on which a step is
T_μ W(x) = exp(i a_μ(x)) W(x + μ), and a face of gear angle φ costs
cos(φ/2) |W_1 + W_2 − W_3 − W_4|² + 2 sin(φ/2) Σ_{i<j} e_i e_j Im(W̄_i W_j). For SU(n) every pair of roots ±α sees
the same background with charge α(H), and Σ_roots α(H)² = n, so

    δ(SU(n)) = (n/2) [δ(SU(2)) + (3/8) t] − ((n² − 1)/(4n)) t,       t = mean of (k_0² + k_1²)/(m² + k²).

Checks.

| Check | Outcome |
|---|---|
| s_2 of one face against the cost itself, q changed by hand | SU(2) and SU(3), 3 random faces each, to 2 × 10⁻⁹ |
| s_2 of a mesh of 3·2·2·1 sites, summed over its momenta, against the cost of the mesh at θ = 0.7 | SU(2) and SU(3), 10 digits |
| No background: H + G Gᵀ = k² on every part, and H G = 0 | to 10⁻¹⁴ |
| SU(2): Π from the formula against the two log det, θ changed by hand | 3 of 3 (wavelengths 3, 4, 2), to 10⁻⁷ |
| SU(3): the two log det against the sum over roots | 3 of 3 directions H, to 2 × 10⁻⁸ |
| A wave of infinite length is no field: Π at k = 0 | 3 × 10⁻¹² |
| Long wave: the terms of order k⁰ cancel at every σ, and the powers σ¹ and σ⁰ cancel | exactly, as fractions |

δ(1/g²) for SU(2), and the long wave for the other fields:

| N \ m² | 4 | 1 | 0.25 | 0.0625 | 0.01 | 0.001 | 0.0001 |
|---|---|---|---|---|---|---|---|
| 2 | −0.14836 | −0.22572 | −0.26714 | | | | |
| 4 | −0.15083 | −0.23718 | −0.29148 | | | | |
| 16 | −0.15323 | −0.25034 | −0.33027 | | | | |
| 64 | −0.15342 | −0.25150 | −0.33491 | | | | |
| long | −0.15343 | −0.25158 | −0.33524 | −0.40698 | −0.49481 | −0.60234 | −0.70934 |
| SU(3), long | −0.26373 | −0.42283 | −0.55305 | −0.66206 | −0.79421 | −0.95558 | −1.11609 |
| charged scalar, long | 0.00016 | 0.00104 | 0.00292 | 0.00545 | 0.00916 | 0.01398 | 0.01884 |
| electron, long | 0.06679 | 0.15088 | 0.22560 | 0.28447 | 0.35117 | 0.43006 | 0.50798 |

The result, for a long wave and a light mass, with L = L(6.4.a.a, 2) and Z0 = 3L/π²:

| Field | δ(1/g²) |
|---|---|
| electron, 16 parts, charge 1 | (1/(3π²)) [ln(16/m²) + 6L] |
| charged scalar | (1/(48π²)) [ln(16/m²) − 6L] |
| gluons of SU(n) | −(11n/(48π²)) ln(16/m²) − (7n/8) L/π² − n/16 + 1/(8n) |

- The coefficients of the logarithm are exact, as the fractions 1/3 (scalar) and −22/3 (SU(2)) in units of
  1/(16π²). Both were written in the script before the run. The gluon's sign is opposite to the electron's.
- The long wave of SU(2) is one integral: δ = ∫ exp(−σm²) h(σ) dσ, with F_n = exp(−2σ) I_n(2σ) and
  h = 2 [¼ F0³F1 − ¾ F0⁴] + 2σ [−F0²F1² − 2 F0³F1 − F0⁴] + σ² [−2 F0²F1F2 + 2 F0³F1] + (σ³/3) [−4 F0²F2² + 8 F0³F2 − 4 F0⁴].
- The constants: c0(SU(2)) = −0.2816337143847037316325424704737966527756 = −1/16 − (7/12) Z0 − (11/6) ln 2/π²,
  residue 4 × 10⁻⁴⁷; c0(scalar) = −Z0/24 + ln 2/(12π²), residue 9 × 10⁻⁴⁹. The searches held c0, 1, Z0, Z1,
  1/π², ln 2/π². Z1 does not enter.
- Reference. Lüscher and Weisz (hep-lat/9502001, equations 2.1 and 2.3) give the relation of the mesh's 1/g² to
  the MS-bar scheme through one number, k1 = 2.135730074078457(2). With the mass used here,
  k1 = 4π (1/32 − 1/(48π²) − c0(SU(2))/2) = 2.13573007407845757087107650295: agreement to all 16 published digits.
  The ratio of scales follows: 19.8231594623 for SU(2) and 28.8093381395 for SU(3), against the published
  28.80934(1). The term −1/(48π²) is the constant of the continuum calculation with the same mass. It is taken
  from outside and was worked by hand.
- So k1 = 4π [1/16 − 1/(48π²) + (7/8) L(6.4.a.a, 2)/π² + (11/12) ln 2/π²]. The letter prints k1 as a number; its
  companion paper (hep-lat/9505011) was not read, and may give it through the constants P1 and P2.

What this is not. It is one loop. The constant belongs to this mesh, this cost of a face and this mass. The
running with the coefficient 11n/3 is the part measured in the laboratory.

Next. Quarks (the electron's result times 1/2 for each flavour, to be checked with SU(3) turns on the rotor), the
two gears of SU(2) × U(1) with a scalar on the vertices, and the uniform gear of N teeth on the cell of N sites.

## The First Level of SL(3, Z/N), on a Loop and on Faces (2026-12-21, `sl3_gap.py`)

The question. The guess for the mass gap in the language of the ladder: the first level stays above zero up the
ladder for the group of the gluons and falls for the circle. SL(3, Z/N) is taken as SU(3) modulo N, as in the
earlier counts. Three operators are built from the group alone.

- A. The group as a mesh: an edge joins g to g a, g a⁻¹, g b, g b⁻¹, with a = e_12 and b the turn of the three axes.
- B. The states on a loop: functions of the class of the turn F, with the electric cost of an edge
  L = 1 − (mean over the class Γ of a of the shift F → F s). On the state of a representation ρ its level is
  1 − χ_ρ(a)/χ_ρ(1), in the place of the Casimir (x² + xy + y²)/3 − 1 of SU(3).
- C. Faces: one face has H = 4L + λ V(F), with V = 1 − (fix(F) − 1)/(P − 1), fix(F) the number of points of the
  plane over Z/N that F leaves in place. Two faces that share an edge have
  H = 3L_1 + 3L_2 + L_shared + λ (V(F_1) + V(F_2)).

By hand, N = 2: the plane over Z/2 has 7 points and a fixes 3, so the state of 6 parts has χ(a) = 2 and level
1 − 2/6 = 2/3. The six states have levels 0, 2/3, 1, 8/7, 4/3, 4/3 (measured).

| N | Order | Classes | A: mesh level | Circle, 1 − cos(2π/N) | B: first level on a loop | Lowest new level |
|---|---|---|---|---|---|---|
| 2 | 168 | 6 | 0.042893 | 2.000000 | 2/3 | |
| 3 | 5,616 | 12 | 0.034045 | 1.500000 | 9/13 | |
| 4 | 43,008 | 30 | 0.038414 | 1.000000 | 2/3 | 16/21 |
| 5 | 372,000 | 30 | 0.041154 | 0.690983 | 25/31 | |
| 7 | 5,630,688 | 64 | 0.041674 | 0.376510 | 49/57 | |
| 8 | 11,010,048 | 134 | 0.038414 | 0.292893 | 2/3 | 6/7 |

- A. The mesh level of SL(3, Z/N) lies between 0.034 and 0.043 at 6 of 6 values of N, and the circle's falls from
  2 to 0.29. That it stays above zero for every N is a known theorem (the property (T) of SL(3, Z), Kazhdan 1967;
  quoted from memory). This closes the open step after `group_gap.py`.
- B. At a prime p ≥ 3 the first level is p²/(p² + p + 1) (3 of 3), from a state of p² + p + 1 parts with
  χ(a) = p + 1. On the ladder of 2 it is 2/3 on every rung, carried by the state of 6 parts of the first rung, and
  the lowest level of the states that are new on a rung rises: 16/21, then 6/7.
- The levels crowd toward 1 as N grows. No state of SL(3, Z/N) is cheap, and no element is near 1: the cost of a
  face at a is 0.67 to 0.87. The Casimir of SU(3) has small steps, and SL(3, Z/N) has none.

One face, the gap between the two lowest states (of F up to the centre), along λ:

| Group | λ = 0 | 2 | 3 | 4 | 5 | 6 | 16 | Smallest, and where | × √(order/centre) |
|---|---|---|---|---|---|---|---|---|---|
| SL(3, Z/2) | 2.6667 | 1.6587 | 1.0627 | 0.9012 | 1.4105 | 2.1537 | 9.566 | 0.867667 at 3.72 | 11.2 |
| SL(3, Z/3) | 2.7692 | 1.8608 | 0.9473 | 0.1466 | 0.9827 | 1.9246 | 9.862 | 0.145621 at 3.98 | 10.9 |
| SL(3, Z/4) | 2.6667 | 1.9615 | 0.9878 | 0.0579 | 0.9768 | 1.9403 | 7.075 | 0.057942 at 4.00 | 12.0 |
| SL(3, Z/5) | 3.2258 | 1.9860 | 0.9937 | 0.0162 | 0.9963 | 1.9908 | 11.822 | 0.016231 at 4.00 | 9.9 |
| SL(3, Z/7) | 3.4386 | 1.9967 | 0.9985 | 0.0068 | 0.9990 | 1.9977 | 11.971 | 0.006790 at 4.00 | 9.3 |
| SL(3, Z/8) | 2.6667 | 1.9985 | 0.9996 | 0.0029 | 0.9984 | 1.9971 | 6.917 | 0.002934 at 4.00 | 9.7 |
| circle Z/8 | 1.1716 | 1.8489 | 2.2386 | 2.5813 | 2.8883 | 3.1713 | 5.711 | 1.171573 at 0 | |

- The face of SL(3, Z/N) has two phases. Below λ = 4 the ground state is spread over the group and the gap is
  4 − λ; above, the face is flat and the gap is λ − 4. Where they meet the gap closes as 1/√order: the product is
  between 9.3 and 12.0 at 6 of 6 groups.
- Two faces that share an edge (197 states for N = 2, 5,809 for N = 3): at λ = 0 the gap is 4 times the first level
  of B (2 of 2); the phases meet near λ = 3.5, and the smallest gap is 0.613 and 0.033, smaller than for one face.
- The centre. At N = 7 the group has a centre of 3 elements (7 splits in Q(√−3)), the cost V does not see it, and
  with the centre's states kept the flat face comes three times: the gap at λ = 16 is 0 to 5 digits. At the other
  five N the centre is 1. This agrees with the earlier counts, where the centre term appears at the primes that
  split.

What this means for the guess. In the form stated, it is not a test of the mass gap. SL(3, Z/N) keeps a gap
everywhere except at one coupling, for a reason that SU(3) does not share: it has no elements near 1, so a face is
either spread over the group or flat, and refinement never happens. The circle's falling level, on its side, is
the step 2π/N shrinking, and the photon is massless because of the volume and not because of N. The mass gap
needs a stand-in for SU(3) with small steps, and a volume. Two candidates: costs that follow the distance from 1
along the ladder (the elements equal to 1 modulo ℓⁿ⁻¹ are the near ones), and the points of SU(3) with entries in
Z[ω] and a power of one prime below, which are dense in SU(3) and whose electric term is a Hecke operator.

## The Stencil of the Gluon Field: F = dA + A∧A, Its Constraints, and What A∧A Does (2026-12-21, `su3_stencil.py`)

The task (user): SU(3) A and F = DA on the mesh, the stencil and the constraints, with three copies of the spinor
woven as they go round loops. The user's guess during the run: "SU(3) flux is recursive. I imagine the components
of A as little rotors, with F = dA + A∧A built accordingly."

**The stencil.** A step is T_μ = U_μ(x) (shift along μ), with the turn U in SU(3) a rotor that mixes the three
copies. The gear of a face is the 3 × 3 array F with T_μ T_ν = F_μν T_ν T_μ. With A = U − 1 on every edge,

    T_μ T_ν − T_ν T_μ = (F − 1) T_ν T_μ = (dA + A∧A) (shift along μ and ν)

    (dA)_μν  = A_ν(x + μ) − A_ν(x) − A_μ(x + ν) + A_μ(x)          4 terms, one for each edge of the face
    (A∧A)_μν = A_μ(x) A_ν(x + μ) − A_ν(x) A_μ(x + ν)              2 terms, one for each path round the face

The six terms are exact at any size of the turns (error 9 × 10⁻¹⁶ at turns of size 1; U(1), SU(2) and SU(3)).
Entry (a, c) of A∧A is a sum over the copy b at the middle corner: copy a leaves x and arrives as copy c at the
far corner, having been copy b on the way. That is 2 paths × 3 copies = 6 products for each of the 9 entries. The
turn has 8 free numbers of 18: A + A⁺ + A A⁺ = 0 and det(1 + A) = 1.

By hand. The clock C = diag(1, w, w²) and the shift S, the same on every edge of two directions: dA = 0 and
A∧A = SC − CS = (w² − 1) CS, so F = w² on the face. A constant field carries a gear of 3 teeth, from A∧A alone.
For SU(2) the turns i and j give ij = −ji, a half-turn gear.

The 8 parts for small turns U = exp(i ε a): Φ = −i log F is ε da to first order and ε da + (i ε²/2) Σ [X_i, X_j]
to second (remainders 5.3 to 5.5 ε² and 6.9 to 7.1 ε³ at ε = 0.08, 0.04, 0.02). The pairs of parts that feed a
third: 0 for U(1), 1 for SU(2), 9 for SU(3).

**The constraints, cell by cell** (8 numbers per cell: 8, 32, 48, 32, 8 per site; errors at turns of size 1).

| Cell | Constraint | Error | Without the carrying |
|---|---|---|---|
| Vertex | Change of frame g(x): U → g(x) U g(x + μ)⁻¹, F → g F g⁻¹, the cost unchanged. | 3 × 10⁻¹⁵ | |
| Vertex | The current has no divergence when each term is carried to the vertex by its turn. For the gluon's side of the source law this holds at every field; for the quark, on a solution. | 5 × 10⁻¹⁵, 2 × 10⁻¹⁶ | 6.4 |
| Edge | The source law: Σ over ν of [P F_μν(x) − U_ν(x − ν)⁻¹ P F_μν(x − ν) U_ν(x − ν)] = J_μ(x), with P F the hermitian traceless part of F/i (the sine of the gear). Checked against the cost with one turn changed by hand. | 1 × 10⁻⁹ | |
| Face | F is the gear of the two steps. | 3 × 10⁻¹⁵ | |
| Cube | The two ways to reorder three steps agree: F_μν (T_ν F_μρ T_ν⁻¹) F_νρ = (T_μ F_νρ T_μ⁻¹) F_μρ (T_ρ F_μν T_ρ⁻¹). For the photon this is the product of the six faces. | 7 × 10⁻¹⁵ | 1.8 |
| Hypercube | The gears of two faces at a vertex do not commute: F₀₁ F₂₃ − F₂₃ F₀₁ has size 1.6 for SU(3) and 0 for the photon. | | |

The quark is three copies of the 16 parts with the full mesh derivative. Its square is the hopping plus, for every
plane, the bivector of the plane times the failure of the two steps to commute, which is dA + A∧A (error 4 × 10⁻¹⁵
on 2⁴ sites with turns of size 1; the flux part has size 1.8). This is the identity of `mining/strong-su3` on a
general field.

**Flux turns flux (the user's guess).** A gear carried round a face comes back turned by that face's gear. Level 1
is the gears of the faces at a vertex, and level k + 1 is the gears between pairs of gears of level k.

| Group | Turns of size | Level 1 | Level 2 | Level 3 | Level 4 |
|---|---|---|---|---|---|
| U(1) | 0.1 | 0.159 | 0 | 0 | 0 |
| SU(2) | 0.1 | 0.142 | 0.032 | 0.0016 | 4.6 × 10⁻⁶ |
| SU(3) | 0.1 | 0.195 | 0.057 | 0.0051 | 4.0 × 10⁻⁵ |
| SU(3) | 0.3 | 0.562 | 0.448 | 0.307 | 0.138 |

The photon stops at level 1. For SU(2) and SU(3) every level is about the square of the one before: at small
turns the first level is the whole field (8 photons), and at turns of size 0.3 four levels are of one size.

**What A∧A does: three measurements.**

a. The constant wave costs. The number of independent F, up to a change of frame, on the mesh of 2⁴ sites
(predicted before the run):

| Group | At A = 0 | General field | Constant field in one torus |
|---|---|---|---|
| U(1) | 45 | 45 | |
| SU(2) | 135 | 144 | 141 |
| SU(3) | 360 = 8 × 45 | 384 = 24 × 16 | 378 |

The photon has 4 constant waves with no field, and 8 photons have 32 less the 8 frames. At a general field of
SU(3) none is left: the raw count is 512, of which 128 are changes of frame. The first version of the count did
not take the frames out and gave 512.

b. A gluon in a uniform gear. The lowest level of the second-order cost around a uniform gear of N teeth on one
plane (gear angle φ = 2π/N for charge 1), for a scalar, the electron and the gluon of charge 1 (the root 13 of
SU(3), with the gear along diag(1, −1, 0)). Predicted from Landau levels: φ (1 − 2 spin).

| N | Scalar / φ | Electron / φ | Gluon, charge 1 / φ | Gluon, charge 2 / 2φ | Top of the gluon's band M |
|---|---|---|---|---|---|
| 4 | +0.7458 | +0.1764 | −0.7924 | −1.2401 | 11.896 |
| 8 | +0.9032 | +0.0977 | −0.9987 | −1.1322 | 9.779 |
| 16 | +0.9516 | +0.0490 | −1.0248 | −1.0811 | 8.849 |
| 32 | +0.9756 | +0.0245 | −1.0186 | −1.0449 | 8.410 |
| 64 | +0.9878 | +0.0123 | −1.0108 | −1.0235 | 8.201 |

- The scalar is φ − φ²/8 and the electron is φ²/8 (at N = 64: −0.001200 and +0.001205 against φ²/8 = 0.001205).
  The electron's spin term cancels the scalar's level to first order. The half-turn gear by hand: 4 − 2√2 and
  4 − 2√3, the value of `flux_full.py`.
- The gluon's level is negative at 9 of 9 values of N from 4 to 64. Its spin term is twice the electron's. The top
  of the gluon's band lies above the massless value M = 8, where the electron's lies below. A uniform gear is
  therefore not a stable field for the gluons, and it is one for the photon.
- The neutral parts have no negative level, and the blocks of the group do not mix (0 to rounding).

c. The number of negative levels on the mesh of N × L₁ × 1 × 1 sites with a gear of k turns is 8 k L₁ at 10 of 10
cases: the number of flux quanta through the plane, k L₁, times the sum of the charges of the six roots,
2 + 2 + 1 + 1 + 1 + 1.

**Reading for the mass gap.** One term, A∧A, does four things: it gives the constant wave a cost, it turns the
pair of gluon changes on a face (the spin term, twice the electron's), it makes the long gear wave unstable, and
it gave −11n/3 in `asymptotic_freedom.py`. The photon has none of the four. A guess, stated once: the gap is the
wavelength at which the second term of F overtakes the first, which is where the levels of the recursion are of
one size. This is not derived.

Literature, from memory and not searched: the unstable level is that of Nielsen and Olesen (1978) for the uniform
field of Savvidy, and the count of flux quanta is the size of a Landau level. The six-term form with A = U − 1 and
the cube identity as two reorderings are the mesh's own statements; no search was made for them.

Next. The gluon's equation in a gear of 2 or 3 teeth as a whole-number equation with its count modulo p, beside
the electron's (M − u₃ − u₄)² = u₁² + u₂² + 4; the cost of a uniform gear of N teeth to first order in g², whose
lowest point along N is a number of teeth for the gap; and the centre gear w, which the quark feels and the gluon
does not.

**The gap's scale in terms of an L-value (2026-12-21).** The gap is m = c Λ, with Λ the scale at which 1/g² runs
out. The closed form of k1 above gives the ratio of the laboratory's scale to the mesh's as

    Λ_MS-bar / Λ_mesh = 4 exp[(21/11) L(6.4.a.a, 2) + (3π²/22)(1 − 2/n²) − 1/22],

which is 19.8231594623 for SU(2) and 28.8093381395 for SU(3), the values recorded above (40 digits against the
form through k1; the published value is 28.80934(1)). The gap in units of the mesh at a coupling g is therefore
c times this ratio times the two-loop function of g², and the L-value sits in the exponent with the coefficient
21/11 = (7n/8)/(11n/24). The pure number c is not tied to anything: the literature's value from Monte Carlo is
about 7 with an error of several per cent (from memory), which is too few digits to test against any L-value.

## A Guess for the Number in Front of the Gap: The Lowest Point of a Uniform Gear (2026-12-21, `gear_cost.py`)

The user asked for a wild guess and a way to calculate it. The guess: a uniform gear is unstable for the gluons,
its cost to first order in g² has a lowest point at a field B*, and the gap is √B*. This is a guess. The
literature's number from Monte Carlo is about 4 to 5 times larger (from memory).

**By hand, in the continuum** (imported as a guide: the levels (2n + 1 + 2s) B + k² with s = ±1, summed with the
zeta function; the gluon has 4 − 2ε parts in the MS-bar scheme). For SU(2), with Λ the MS-bar scale:

    cost(B) = (11 B²/(48π²)) [ln(B/Λ²) − K],        K = 12/11 + (2/11) ln 2 + (12/11) ζ′(−1) = 1.03647642152

    B* = Λ² exp(K − 1/2) = Λ² 2^(2/11) e^(15/22) / A^(12/11) = 1.70997101746 Λ²,      √B* = 1.3077 Λ

with A Glaisher's constant, ln A = 1/12 − ζ′(−1). For SU(3) the roots of charge 1, 1/2, 1/2 give one more factor
2^(1/3): B* = 2.1544 Λ² and √B* = 1.4678 Λ (not tested on the mesh).

**The test on the mesh.** With the ratio of scales 19.8231594623 of SU(2), which holds L(6.4.a.a, 2), the cost of a
gear of angle φ = 4π/N on the mesh must be Γ₁ = (11φ²/(48π²)) [ln φ − K_mesh] with

    K_mesh = K + 2 ln(19.8231594623) = 7.010178269        (written before the run)

The mesh side has a form of its own. The directions without a gear enter every level as e_j + k₂² + k₃², so

    Γ₁ = (1/N) Σ over the levels e_j of the gear of m(4 + e_j),      m(k) = mean of log |k − x − 1/x − y − 1/y|,

the mean of log |P| of the square net at energy 4 + e_j. The unstable level enters with |·|, and its imaginary part
is left out, as in the continuum formula.

| N | φ | Γ₁ | K_mesh(N) |
|---|---|---|---|
| 16 | 0.78540 | −0.1035904691 | 6.990934 |
| 32 | 0.39270 | −0.0284225305 | 7.002926 |
| 64 | 0.19635 | −0.0077299672 | 7.007217 |
| 128 | 0.09817 | −0.0020879866 | 7.008877 |
| 256 | 0.04909 | −0.0005608165 | 7.009576 |
| 384 | 0.03272 | −0.0002593394 | 7.009788 |

The limit of many teeth, from the last 5, 6 and 7 gears with terms φ and φ ln φ: 7.01009, 7.01004, 7.00998; with φ
alone: 7.01029, 7.01036, 7.01045. The prediction 7.010178 lies between the two fits at 3 of 3, and the agreement
is 1 part in 10⁴. Checks: m(k) against its two hypergeometric forms at 11 values (10⁻¹⁴); the flat mesh
1.9997076445173125602 by two routes; the levels at k₂, k₃ against the levels of the plane plus k₂² + k₃² (10⁻¹⁴).

So the constant of the uniform gear on the mesh is made of ζ′(−1), ln 2 and L(6.4.a.a, 2), with elevenths from the
running. The identification rests on 4 digits; the mesh sum was not carried to the precision of a search.
The number √B*/Λ is exact within its own definition and is not the measured gap.

**The geometric derivative (user's question, 2026-12-21).** With D = ∇ + A and A a vector whose components are
generators of rotors, the full product is ∇A + A² and it splits by grade. The scalar part ∇·A + A·A belongs to the
hopping: on the mesh it is inside Σ (T + T⁻¹ − 2) = −Σ (T − 1)⁺(T − 1). The bivector part ∇∧A + A∧A is F. For the
photon A² is a scalar; for SU(3) the components do not commute and A² has a bivector part, which is the new term
of F. The mesh statement is the identity of `su3_stencil.py`: the square of the derivative is the hopping plus the
bivector of each plane times dA + A∧A (error 4 × 10⁻¹⁵).

## Gear Counting With the Full Derivative: The Equation in the Labels, Its Field and Its L-Function (2026-12-21, `gear_extensions.py`)

The question (user): the gear counting with the full geometric covariant derivative, an L-function, and the
extensions and constants that come out.

**The system.** A rotor of 4 parts (1, e₀, e₁, e₀e₁) on a plane whose steps obey T₀T₁ = z T₁T₀, z an N-th root of
1: a gear of N teeth. The steps are arrays of N rows, T₀ = X₁ (shift), T₁ = X₂ diag(zˣ), and the labels are
Y_i = X_i^N. The derivative is ∇ = Σ wedge_i (T_i − 1) + contract_i (1 − 1/T_i) of `ga.py`, and the equation is
∇²ψ = (s − 4)ψ, with s the energy left for the plane (s = M − u₃ − u₄ on the 4D mesh). With no gear it is
s = u₁ + u₂. With 3 teeth and the clock and shift of SU(3) as the arrays it is the quark in the gear of the centre,
which A∧A builds from constant turns; the condition reproduces the equation of `mining/strong-su3` (10⁻¹⁰⁰).

**The equation.** The labels enter through τ = Y₁ + 1/Y₁ + Y₂ + 1/Y₂ alone, and the condition for a solution is

    [(τ − a_N(s))² − d_N(s)]² = 0,        d_N(s) = (2 sin(2π/N))² (16 − s²) h_N(s)²,

with a_N and h_N polynomials over Q(cos(2π/N)), the real field of the N-th roots of 1 (N = 2 to 9, 8 of 8; the
form to 10⁻⁸⁹ and the square to 10⁻⁸⁶ or better). With hopping alone the condition is (τ − a_N^hop(s))⁴ = 0 and
d = 0 (8 of 8).

| N | a_N, hopping alone | a_N, full derivative | h_N |
|---|---|---|---|
| 2 | s² − 4 | s² − 8 | 0 |
| 3 | s³ − 6s | s³ − 21s/2 | 3/2 |
| 4 | s⁴ − 8s² + 4 | s⁴ − 12s² | 2s |
| 5 | s⁵ − 10s³ + 15s − 5cs | s⁵ − 15s³ + 30s + (5c/2)(s³ − 15s) | (5/2)(s² − 3 + 4c) |
| 6 | s⁶ − 12s⁴ + 24s² − 4 | s⁶ − 15s⁴ + 39s²/2 + 4 | 3s(s² − 3/2) |

Here c = 2 cos(2π/N); the forms for N = 7, 8, 9 are in `gear_extensions.json`.

**The extension.** The full derivative adds one square root to the field of the teeth:

    K(N, s) = Q(cos(2π/N)) ( sin(2π/N) √(16 − s²) ).

- At s = ±4, the massless value of the plane, the root vanishes and the curve is over the field of the teeth.
- Where s² − 16 is a square, K is the full field of the N-th roots of 1: at s = 5, Q(√−3) for 3 and 6 teeth and
  Q(i) for 4 teeth (3 of 3).
- The half-turn gear has sin π = 0 and no extension; this is the equation of `flux_full.py`.
- Along N = ℓⁿ the field of the teeth is the cyclotomic tower, the ladder of the user's conjecture, and the spin
  term adds one quadratic step to it at every rung.

**The L-function (top row of the gear count).** For each τ the labels lie on the square net
x + 1/x + y + 1/y = τ, the elliptic curve E_τ: y² = x (x² + (τ²/4 − 2) x + 1). The gear's equation is this curve
at τ = a_N ± √d_N: one elliptic curve over K(N, s), with 4 numbers for each prime when K is quadratic. The count
of label pairs modulo p equals 2(p − 3) − a_P − a_P′ at the primes that split and 0 at the others, for p < 200.

| N | s | K | τ | Conductor (norm) | LMFDB | Count |
|---|---|---|---|---|---|---|
| 3 | 0 | Q(√3) | ±6√3 | 12696 | beyond its range (5000) | 43 of 43 |
| 3 | 1 | Q(√5) | −19/2 ± (9/2)√5 | 7029 | beyond its range (4999) | 41 of 41 |
| 3 | 2 | Q | −22, −4 | 3432 | 3432.a4 | 42 of 42 |
| 3 | 3 | Q(√21) | −9/2 ± (3/2)√21 | 705 | 2.2.21.1-705.2-a2 | 41 of 41 |
| 3 | 4 | Q | 22 twice | 3432 | 3432.a4 | 42 of 42 |
| 3 | 5 | Q(√−3) | 145/2 ± (9/2)√−3 | 790,643,217 | beyond its range | 40 of 40 |
| 3 | 8 | Q(i) | 428 ± 18i | 1.7 × 10¹³ | beyond its range | 42 of 42 |
| 4 | 2 | Q(√3) | −32 ± 16√3 | 33 | 2.2.12.1-33.1-b3 | 43 of 43 |
| 4 | 4 | Q | 64 twice | 510 | 510.e2 | 42 of 42 |
| 4 | 5 | Q(i) | 325 ± 60i | 7.7 × 10¹³ | beyond its range | 40 of 40 |
| 6 | 4 | Q | 572 twice | 487344 | 487344.i1 | 41 of 41 |

All 22 cases tried pass (3 teeth at s = 0 to 8, 4 teeth at s = 1 to 8, 6 teeth at s = 1 to 5); the rest are in the
JSON. Primes that divide h_N(s) are left out, because there the two values of τ coincide modulo p; the first run
kept them and one case gave 38 of 39. Six curves are in the LMFDB and sixteen lie beyond its range for their
field. At s = 1 the gears of 3 and 6 teeth give one curve (τ and −τ).

**Constants.** At the massless value s = 4 the mean of log |P| over the labels is 2 m(τ), and it is a whole
fraction of the slope of the curve's L-function at 0:

| Teeth | τ | Curve | L′(E, 0) / m(τ) |
|---|---|---|---|
| 3 | 22 | 3432.a | 24 |
| 4 | 64 | 510.e | 4 |
| 6 | 572 | 487344.i | 1584 |

Each ratio is a whole number to 37 digits or more. Relations of this kind for the square net are Boyd's (1998,
from memory); the three values of τ come from the gears.

Next. The same count over the field of 5, 7, 8, 9 teeth, where the L-function has 2φ(N) numbers for each prime;
the 4D mesh, where s = M − u₃ − u₄ runs over a second square net and the count is a sum of products of two a_p; the
second row of the ladder (which labels admit arrays); and a gear that is not in the centre of SU(3).

**A first look at the gluon's own equation in a gear (2026-12-21, not a script in the repo).** The second-order
cost of `su3_stencil.py` for the gluon of charge 1 (root 13 of SU(3)) on the plane of a gear of N teeth, with
H + G Gᵀ in place of ∇². The condition for a solution depends on the labels through τ alone and has degree 4 in τ
(to 10⁻¹⁵ at N = 3, 4, 6). It is not the square of a quadratic, as the quark's is. The frame part (τ − a_N^hop(s))²
divides it (to 10⁻⁷ at N = 3 and 10⁻⁵ at N = 4, in double precision), and what is left is a quadratic in τ for the
physical gluon. Its centre and its square root were not identified: the fits in double precision did not close.
The exact build is the next section: the quadratic is the square of one line, counted once for each sign of the charge.

## The Gluon's Own Equation in a Gear, in Exact Form (2026-12-21, `gluon_gear.py`)

**The system.** The charged gluon of SU(3) (the root 13, charge 1) on the plane of a uniform gear along
diag(1, −1, 0), gear angle θ = 2π/N. With w₁..w₄ the W of the four edges of a face carried to its corner and
signs e = + + − −, the second-order cost of a face is

    ((1 + cos θ)/2) |w₁ + w₂ − w₃ − w₄|²  +  sin θ Σ_{i<j} e_i e_j Im(w̄_i w_j).

The first term is the curl weighed by the gear, and the second is A∧A: the gear turning the pair of changes on its
own face. On the cell of N sites this is an array H of 2N rows over Q(z, X₁, X₂). It agrees with the second-order
cost of `asymptotic_freedom.py` (2 × 10⁻¹⁵), and with no gear its levels are 0 and 4 − u₁ − u₂.

**The equation.** H has N zero levels, the changes of frame. The other N are the physical gluon, and the condition
det(λ − H)/λᴺ = 0 with λ = 4 − s is one line in the labels,

    τ = a_N(s),        τ = Y₁ + 1/Y₁ + Y₂ + 1/Y₂,

with a_N of degree N over Q(cos θ), for N = 3 to 12 (9 of 9; the fit to 10⁻⁹² or better). Of the 9 monomials
Y₁ᵃY₂ᵇ allowed, 5 appear, and the four with a label share the coefficient ± cos(θ/2)ᴺ (10⁻⁹⁷).

    a₃ = −2 (2s − 3)(2s² − 15s + 24),     a₄ = −4 (s − 1)(s³ − 7s² + 9s + 1),
    a₆ = −(4/27)(s − 1)(2s + 1)(8s⁴ − 44s³ − 6s² + 139s − 43)

| Field on the plane of the gear | Equation in the labels | Field of the equation |
|---|---|---|
| scalar (hopping alone) | τ = a_N^hop(s) | Q(cos θ) |
| physical gluon | τ = a_N(s) | Q(cos θ) |
| quark (full derivative, 4 parts) | (τ − a)² = (2 sin θ)² (16 − s²) h² | Q(cos θ) with one square root |

The gluon needs no square root. The square root is the quark's alone.

**At s = 4.** The gluon's τ equals the scalar's at every N from 3 to 9 (7 of 7, to 10⁻⁹²): 40, 132, 444 − 20c,
1404, … The quark's is 22, 64, 190.18…, 572. By hand at 3 teeth: a₃(4) = −2 · 5 · (−4) = 40 and 4³ − 6 · 4 = 40.

**The top of the band.** The largest s with |a_N(s)| ≤ 4, where the lowest level of `su3_stencil.py` sits. At 3
teeth it is 7/2 + √3, from a₃ + 4 = −2 (s − 2)(4s² − 28s + 37).

| N | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 12 |
|---|---|---|---|---|---|---|---|---|---|
| (top − 4)/θ | 0.588 | 0.803 | 0.902 | 0.953 | 0.982 | 0.9988 | 1.009 | 1.015 | 1.022 |

The values at 8 and 12 teeth are those of `su3_stencil.py` (0.9987, 1.0219); at 4 teeth the exact top, 0.803,
lies above the 0.792 found there at three momenta. The top is above the massless value at every N. It moves
smoothly, and no rung stands out: the test for a change of character along the ladder, at the level of one gear,
gives none.

**The L-functions.** At whole s the labels of the physical gluon lie on the square net at a whole τ, an elliptic
curve over Q for 3 and 4 teeth, and the mean of log |P| over the labels is m(τ), a whole fraction of the slope
L′(E, 0).

| Teeth | s | τ | Curve | \|L′(E, 0)\| / m(τ) |
|---|---|---|---|---|
| 3 | 0 | 144 | 3885.c2 | 16 |
| 3 | 1 | 22 | 3432.a4 | 24 |
| 3 | 3 | 18 | 1848.g4 | 16 |
| 3 | 4 | 40 | 1320.f1 | 8 |
| 3 | 5 | 14 | 840.f4 | 8 |
| 3 | 6 | −108 | 4368.p1 | 24 |
| 4 | 3, 5 | 64 | 510.e2 | 4 |
| 4 | 4 | 132 | 8976.w1 | 48 |
| 4 | 6 | −380 | 214320.s1 | 816 |

Each ratio is a whole number to 37 digits or more (10 of 10 with a curve of conductor below 10⁶; the two largest,
at s = 7, are beyond the LMFDB). At 3 teeth s = 2, and at 4 teeth s = 0, 1, 2, the value of τ is an edge of the
square net (0 or ±4) and there is no curve. The gluon at 3 teeth and s = 1 has the quark's curve at s = 4, and so
does the gluon at 4 teeth and s = 3, 5.

**Reading.** The physical gluon in a fixed gear is, on the plane, a member of the square net's family over the
field of the teeth, with whole-number relations between its mean of log |P| and the slopes of named curves. The
difference from the photon is not in this equation's field. It is in the top of the band, which lies above 4 for
the gluon at every N. Asymptotic freedom and the gap are statements about the sum over all the levels and all four
directions: the cost of the gear is the mean of log |τ − a_N(8 − u₃ − u₄)| over the four step factors
(`gear_cost.py` computes it as a sum). That mean belongs to a variety of 3 dimensions, fibred in products of two
square nets, and its L-function is the next target. An estimate, not a result: the sum of products of the two a_p
over s has mean square p³ × 1.0 at 3 and 4 teeth (76 primes), the size of one piece with two numbers of size p^(3/2).

## Group Elements on the Edges: The Gell-Mann Elements as Rotors, and a Count of Rotors by Size (2026-12-21, `rotor_count.py`)

**What the earlier counts left out (the user's objection, 2026-12-21).** `su3_stencil.py` builds F and its
constraints from group elements on the edges, and the cube law, which is the d of F = dA + A², holds for them. Every
count after it (`gear_extensions.py`, `gluon_gear.py`) fixed the edges to one gear along the diagonal and counted
the labels of a small wave on top, written in plain numbers. No count so far has a group element as its unknown,
and the part of A² between two changing components is in none of them.

**The model.** Three planes with unit vectors (e_k, f_k), k = 1, 2, 3, and the bivector J = e₁f₁ + e₂f₂ + e₃f₃,
which turns every plane by the same angle. Of the 15 bivectors, 9 commute with J: J itself and

    e_j f_k − f_j e_k,   e_j e_k + f_j f_k   (j < k),     e₁f₁ − e₂f₂,     (e₁f₁ + e₂f₂ − 2 e₃f₃)/√3.

Acting on the vectors by x → (Bx − xB)/2, read on z_k = x_k + i y_k, these eight are the eight Gell-Mann elements
(8 of 8, exact), with the same products (64 of 64). A group element on an edge is the rotor exp(−B/2), acting on
shapes by R x R̃ (unitary with determinant 1 to 10⁻¹⁶). The six of the first kind turn two planes into each other;
the last two turn the planes against each other. The gear of the earlier sections is the rotor of e₁f₁ − e₂f₂.

**The count.** A rotor has whole-number parts over a size n when it is M/√n with

| Group | M | Condition | By hand |
|---|---|---|---|
| U(1) | a + b i | a² + b² = n | 3 + 4i, n = 25 |
| SU(2) | a + b i + c j + d k | a² + b² + c² + d² = n | 1 + 2 e₁e₂, n = 5: turns e₁ to (−3e₁ − 4e₂)/5 |
| SU(3) | 3 × 3 array over Z[i] | M M⁺ = n | rows (1, 1, 0), (1, −1, 0), (0, 0, 1 + i), n = 2 |

It acts on shapes by M x M⁻¹, a rotation whose entries are fractions over n. For SU(3) the array is unitary after
division by √n, and its determinant is a phase that M x M⁻¹ does not see. The units (n = 1) number 4, 8 and 384.

| n | 1 | 2 | 3 | 4 | 5 | 7 | 8 | 9 | 10 | 13 | 16 | 17 | 18 | 20 | 25 | 26 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SU(2), ÷ 8 | 1 | 3 | 4 | 3 | 6 | 8 | 3 | 13 | 18 | 14 | 3 | 18 | 39 | 18 | 31 | 42 |
| SU(3), ÷ 384 | 1 | 7 | 0 | 31 | 64 | 0 | 127 | 85 | 448 | 368 | 511 | 616 | 595 | 1984 | 2607 | 2576 |

SU(2) is the sum of the divisors of n (of its odd part, times 3, for even n): 17 of 17. The SU(3) count is a product
over the primes of n, and the piece of a prime depends on how the prime splits in Z[i]:

| Prime | Piece at p | Piece at p² |
|---|---|---|
| p = 1 mod 4 (p = a² + b²) | 2 (p² + p + 2) | 2 p⁴ + 3 p³ + 6 p² + 5 p + 7 (2607 at p = 5) |
| p = 3 mod 4 | 0 | p⁴ + p + 1 |
| p = 2 | 2^(2k+1) − 1 at 2^k | |

The rule was fitted on n ≤ 13 and predicted the counts at 16, 17, 18, 20, 25, 26: 6 of 6. The piece at p² for a
split prime was computed beforehand from the lattices between Z[i]³ and p² Z[i]³.

**The face.** Steps of size p along one direction and q along the other, p ≠ q. A face without flux is one rotor of
size pq split in the two orders, U_p U_q = U_q′ U_p′.

| Group | p, q | Rotors of size pq | Each is a product, in both orders, in | Faces without flux |
|---|---|---|---|---|
| SU(2) | 3, 5 | 192 | 8 ways | 12,288 of 2,359,296 |
| SU(2) | 3, 7 | 256 | 8 ways | 16,384 of 4,194,304 |
| SU(2) | 5, 7 | 384 | 8 ways | 24,576 of 9,437,184 |
| SU(3) | 2, 5 | 172,032 | 384 ways | 25,367,150,592 of 4,363,961,650,642,944 |

The number of ways is the number of units, which is a change of frame at the corner between the two steps. The two
edges at one corner of a face therefore fix the other two: 4 of 4 cases. With p = q = 3 in SU(2) this fails for the
8 rotors 3 × unit, which split in 32 ways.

**Reading.** A rotor of prime size is a step of prime size in the group, and the count per prime is the number of
such steps. A face without flux is the statement that steps of different prime sizes can be reordered in exactly
one way. Flux is the failure of two such splittings to agree, and it is again a rotor with whole-number parts, of
size dividing (pq)².

**Literature (from memory, not searched).** The eight bivectors of three planes are in Doran, Hestenes, Sommen and
Van Acker (1993). The SU(2) count is Jacobi's, the unique splitting is Hurwitz's, and the walk on rotors of prime
size is that of Lubotzky, Phillips and Sarnak. The SU(3) pieces are degrees of Hecke operators of a unitary group.
A gauge field on a mesh with these rotors on its edges and one prime per direction was not found.

**Next targets.** (1) The faces with flux, counted by their cost: for SU(2) the cost of a face is 1 − γ·δ/(pq) for
two whole-number vectors γ, δ of length² pq, so the count by cost is the number of pairs with a given inner product.
(2) The characteristic equation of the flux of a face and its field: quadratic for SU(2), cubic over Q(i) for SU(3).
(3) The cube with three primes, and the 4D cell with four. (4) The Eisenstein integers in place of Z[i]: the centre
of SU(3), the gear of 3 teeth, consists of units there.

**A triplet around a loop (`triplet_loops.py`).** A fermion's full step is S_μ = e_μ T_μ, and S_μ S_ν = −F S_ν S_μ:
the sign from the vectors times the flux, which turns the three copies by three angles that sum to zero. For the
216 unit rotors of determinant 1 over the Eisenstein integers, the 46,656 pairs of steps sort by the turns of F as
(0, 0, 0): 4,104; (0, ½, ½): 4,536; (⅓, ⅓, ⅓) and (⅔, ⅔, ⅔): 864 each; (0, ⅓, ⅔): 27,216; (0, ⅙, ⅚): 3,888;
(⅓, ⅚, ⅚) and (⅙, ⅙, ⅔): 2,592 each. Over Z[i] (96 units, 9,216 pairs): (0, 0, 0): 960; (0, ½, ½): 960;
(0, ⅓, ⅔): 4,608; (0, ¼, ¾): 1,920; (½, ¾, ¾) and (¼, ¼, ½): 384 each. A half turn on exactly one copy does not
occur, since the turns sum to zero.

## Gluon Field Solutions Among the Unit Fields (2026-12-21, `unit_solutions.py`)

**The system.** Each of the four directions of the mesh carries one unit rotor T_μ of SU(3) over the Eisenstein
integers (216 of them), the same on every site. The flux of a plane is F = T_μ T_ν T_μ⁻¹ T_ν⁻¹ and the cost is the sum
over the six planes of 3 − Re tr F. A solution has the traceless antihermitian part of
E_μ = Σ_ν [F(μ, ν) + F(μ, ν⁻¹)] equal to zero for all four μ. The equation agrees with a finite difference of the
cost (5 × 10⁻¹⁰), and commuting steps give E = 0.

**One plane.** 10,368 of the 46,656 pairs are solutions: the flux is flat (4,104), a half turn on two copies
(4,536), or a third turn on all three (864 + 864). The mixed kinds, (0, ⅓, ⅔) among them, are never solutions on
one plane.

**Four directions.** 18,569,088 of the 216⁴ = 2,176,782,336 fields are solutions (0.853%). In 17,076,096 every
plane is a solution by itself. In 1,492,992 no plane is, and the pulls of the planes cancel: 559,872 of these have
the flux (0, ⅓, ⅔) on all six planes, at cost 18.

| Cost | 0 | 4 | 8 | 12 | 16 | 18 | 20 | 24 | 27 |
|---|---|---|---|---|---|---|---|---|---|
| Solutions | 2,107,296 | 559,872 | 1,469,664 | 1,656,288 | 839,808 | 746,496 | 2,449,440 | 653,184 | 124,416 |

The table holds the whole-number costs with the most solutions; the 22 values of the cost are in
`unit_solutions.json`. The commonest pattern is one flat plane with five half turns (2,449,440, cost 20), then all
flat (2,107,296). The top, cost 27, is a third turn on every plane.

**Next targets.** The count per change of frame; which solutions are stable (the levels of the second-order cost
around each); the same count with steps of prime size in place of units.

**The pieces at a solution (`solution_pieces.py`).** The covariant step along μ carries the neighbour's value back
along the edge, turned by the edge's group element, and multiplies it by the step factor X_μ: X_μ T_μ on the triplet
and X_μ R(T_μ) on the eight components of the field, R the rotation of the eight that T induces. The characteristic
equation of the sum of the steps splits into one piece for each set of components the steps cannot separate.

| Solution (the six planes) | The triplet splits as | The eight split as |
|---|---|---|
| all flat | 1 + 1 + 1 | eight of 1 |
| a third turn on every plane | 3 | eight of 1 |
| one flat, five half turns | 3 | 1 + 1 + 3 + 3 |
| the weave (0, ⅓, ⅔) on every plane | 3 | 2 + 2 + 2 + 2 |

One representative of each. With a third turn on every plane the triplet's equation is
s³ − 12 s = Σ_μ (X_μ³ + X_μ⁻³) + 3 × (eight products of three different steps, with coefficients 1, w, w²), and on
one plane with the clock and the shift it is s³ − 6s = X₁³ + X₁⁻³ + X₂³ + X₂⁻³ (`mining/strong-su3`). Next: the
pieces of size 2 and 3 of the eight, as equations, and their counts modulo p.

## The Woven Pieces as Equations, Their Top, and Their Count Modulo p (2026-12-21, `woven_pieces.py`)

**The system.** The solution with the flux (0, ⅓, ⅔) on all six planes: three steps swap two copies and the fourth
cycles the three. The operator is M = Σ_μ (X_μ R_μ + R_μ⁻¹/X_μ) on the eight components of the field, with levels s;
8 − M is the covariant second difference. With all steps equal to 1 every component obeys the free
s = Σ_μ (X_μ + 1/X_μ).

**The equations.** With a_i = X_i + 1/X_i for the three swapping directions, b = X₄ + 1/X₄ for the cycling one, and
q = a₁² + a₂² + a₃² − a₁a₂ − a₁a₃ − a₂a₃:

| Piece | Equation |
|---|---|
| A (twice) | s² + b s + b² − 3 = q |
| B | s² + b s + b² − 3 = (a₁ + a₂ + a₃)² |
| C | (s − b)² = q |

All 1,600 levels at 200 random step factors lie on one of the three (5 × 10⁻¹⁴). The coefficients are whole numbers.
By hand at X = 1: a_i = b = 2 and q = 0, so A gives s = −1, B gives s = 5 or −7, C gives s = 2. Both sides are norms
of the Eisenstein integers: s² + b s + b² = |s − w b|² and q = |a₁ + w a₂ + w² a₃|².

**The top.** The largest level over step factors of unit size is 7 on the weave, and 8 on the free mesh, on the
solution with a third turn on every plane, and on the one with five half turns. By hand: B at b = −2 and
a₁ + a₂ + a₃ = ±6 gives (s − 1)² = 36. The lowest level of 8 − M on the weave is therefore 1. The rule: a level 8
needs one component that every step returns to itself, which is a piece of size 1, and the weave has none. This is
the covariant second difference of the eight components; the full wave operator, with the term in which the flux
turns the wave, is the next target.

**The count.** N(s) is the number of (X₁, …, X₄) modulo p on a piece (the fast count agrees with the plain one at
23 of 23 cases). On the free mesh the level is shared between the directions on a line, t = s − b. On piece B it is
shared on a conic, t² = b² + s b + s² − 3 with t = a₁ + a₂ + a₃, and with b = X₄ + 1/X₄ this is the elliptic curve
y² = X⁴ + s X³ + (s² − 1) X² + s X + 1.

| s | 0 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|
| Curve of piece B | 24.a4 | 240.a3 | 360.a2 | 1008.d3 | 210.a2 | 720.c6 |

The number of points (X₄, t) is p − 3 − a_p at 258 of 258 good primes below 200, and
N_B = (p − 3 − a_p)(p − 1)³/p + a remainder between −1.8 p² and +1.7 p². At s = 1 and s = 2 the conic touches or
splits and there is no curve. Pieces A and C have no such term: (N − p³)/p² stays between −6.4 and +1.5 at all
46 primes and 8 values of s. The remainders, of size p², are not identified.

## Group Elements With Entries Modulo p: Two Steps on a Face, Counted by Flux (2026-12-21, `group_mod_p.py`)

**The question (user).** The counting of SU(3) field solutions is stuck in its formulation. For QED the roots of
unity were counted modulo p; the case that does not commute has not been cracked.

**What each earlier count had as its unknown.**

| Script | Unknown | Equation | Where p enters |
|---|---|---|---|
| `sl3_gap.py` | the group modulo N | none (energy levels) | no count is made |
| `gear_extensions.py`, `gluon_gear.py`, `woven_pieces.py` | the step factors of a wave, with the gluon field frozen | the wave's equation | the step factors, which is the commuting part |
| `rotor_count.py` | group elements with whole-number parts of size n | a flat face | n is a size and not a modulus |
| `unit_solutions.py` | group elements, the 216 units | the field equation | nowhere |

In QED the roots of unity did two jobs: they were the values of the photon's turns modulo p, and they were the
tool of the count. For SU(3) the two jobs separate, and no count above has a group element with entries modulo p
as its unknown. `unit_solutions.py` has the right unknown and the right equation over a ring with no prime in it.

**The formulation.** The equations of `su3_stencil.py` and `unit_solutions.py` are polynomial identities in the
entries of the group elements, and they are kept as they are. The entries are read modulo p, so every edge ranges
over the group modulo p.

| Group | Modulo p | Number of elements |
|---|---|---|
| U(1) | a + b i with a² + b² = 1 | p − 1 for p = 1 mod 4, p + 1 for p = 3 mod 4 (14 of 14 primes from 3 to 47) |
| SU(2) | rotors with a² + b² + c² + d² = 1 | p³ − p (5 of 5) |
| SU(3) | SL(3, F_p) at the primes that split in the ring of the entries; the unitary group over the field of p² elements at the others | p³ (p² − 1)(p³ − 1) for SL(3, F_p) |

By hand, U(1) at p = 3: (±1, 0) and (0, ±1), which is p + 1 = 4. The gear of the photon modulo p therefore has
p − 1 or p + 1 teeth, by how p splits in Z[i]. The gears of SL(3, F_p) have (p − 1)², p² − 1 and p² + p + 1 teeth:
the three copies fixed, two swapped, and three cycled. The orders of the elements that are prime to p divide
p² − 1 or p² + p + 1 at p = 2, 3, 5 (3 of 3), and the largest are 7, 13 and 31.

This is not the stand-in of `sl3_gap.py` again. That script asked the group modulo N for energy levels, which
need elements near 1. A count of solutions needs none: the units modulo p are not near the circle either.

**The counting tool.** A character of a group is the diagonal sum of its elements written as arrays that do not
split into smaller blocks, and its value at 1 is the size of the array.

| | Commuting (the photon) | Not commuting (the gluon) |
|---|---|---|
| Group | a gear of N teeth | G, for example SU(3) modulo p |
| Characters | χ_k(g) = zᵏᵍ, the roots of unity | one for each kind of array |
| Size χ(1) | 1 | differs from one character to the next |
| The test for g = 1 | (1/N) Σ χ_k(g) | (1/\|G\|) Σ χ(1) χ(g) |
| Pairs with A B = F B A | N² if F = 1, none otherwise | \|G\| Σ χ(F)/χ(1) (Frobenius, 1896) |

The division by χ(1) comes from one step: the mean of B A⁻¹ B⁻¹ over all B, inside an array that does not split,
is a multiple of 1, and the multiple is χ(A⁻¹)/χ(1).

By hand, the eight quaternions ±1, ±i, ±j, ±k. Four characters have size 1 and the value 1 at both 1 and −1; one
has size 2, the quaternions as rotors, with the values 2 and −2. Pairs with flux 1: 8 × (4 + 2/2) = 40. Pairs with
flux −1: 8 × (4 − 2/2) = 24, which is 6 × 4, since each of ±i, ±j, ±k anticommutes with four others. The direct
count gives 40 and 24 of the 64 pairs. The characters of size 1 see only the commuting part and give the same sum
at both fluxes; the character of size 2 separates them. A gear of N teeth, the clock and the shift, is a
character of size N.

**Measured: SU(2).** Two constant steps A, B, the flux F = A B A⁻¹ B⁻¹, and counts per frame (pairs divided by the
order of the group).

| p | Rotors | Flat (rule p + 4) | Flux −1 | Flux with 2⟨F⟩ = k against the surface | Field equation on one plane |
|---|---|---|---|---|---|
| 3 | 24 | 7 | 1 | 2 of 2 | 8 |
| 5 | 120 | 9 | 1 | 4 of 4 | 10 |
| 7 | 336 | 11 | 1 | 6 of 6 | 12 |
| 11 | 1,320 | 15 | 1 | 10 of 10 | 16 |
| 13 | 2,184 | 17 | 1 | 12 of 12 | 18 |

- The surface. With x, y, z twice the scalar parts of A, B and AB, twice the scalar part of F is
  x² + y² + z² − xyz − 2. For k ≠ 2 the pairs with 2⟨F⟩ = k number the order of the group times the points modulo
  p of x² + y² + z² − xyz − 2 = k (34 of 34 values of k). The three numbers are the form of u = X + 1/X for steps
  that do not commute, and k = 2 holds the commuting steps of QED.
- The rule. The surface has p² + [3 (k − 2 | p) + (k² − 4 | p)] p + 1 points, with (a | p) equal to +1 when a is a
  square modulo p, −1 when it is not, and 0 when p divides a: 312 of 312 cases, p < 48, k ≠ 2. A first guess with
  (k + 2 | p) in the place of (k² − 4 | p) passed 15 of 29 cases and was dropped.
- The fields. The turn λ of the flux solves λ² − kλ + 1 = 0, whose discriminant is k² − 4, so (k² − 4 | p) is +1
  when the turn lies in the gear of p − 1 teeth and −1 when it lies in the gear of p + 1 teeth. k − 2 is the square
  of λ^½ − λ^−½, the same for the half turn. For a gear of N teeth, k = 2 cos(2π/N), these are the fields of the
  roots of 1 of order N and 2N.
- By hand at p = 3. The 24 rotors are the unit quaternions with whole or half-whole parts. Flux −1 is k = 1 modulo
  3, the surface has the single point (0, 0, 0), and the rule gives 9 − 9 + 1 = 1.
- The field equation holds only for flat flux and for flux −1: p + 5 per frame at 5 of 5 primes.

**Measured: SU(3) as SL(3, F_p).**

| p | Order | Flat | Rule | Flux a multiple of 1, not 1 | F² = 1, F ≠ 1 | Field equation: all | Of a kind the real group lacks |
|---|---|---|---|---|---|---|---|
| 2 | 168 | 6 | 6 | 0 | 11 | 20 | 3 |
| 3 | 5,616 | 12 | 12 | 0 | 130 | | |
| 5 | 372,000 | 30 | 30 | 0 | 856 | 892 | 6 |
| 7 | 5,630,688 | 64 | 64 | 2 | 3,438 | 3,576 | 72 |

- Flat settings per frame are p² + p, and 8 more when p = 1 mod 3: 4 of 4 primes. This is the number of classes,
  the column "Classes" of the table of `sl3_gap.py`, read as a count of solutions.
- The centre gear of 3 teeth exists at p = 7, where the two elements w of the centre have one setting per frame
  each, as predicted before the run. At p = 2, 3, 5 SL(3, F_p) has no centre.
- The field equation on one plane is: P(F) commutes with A and with B, with P(F) = F − F⁻¹ less the mean of its
  diagonal. The direct form of `unit_solutions.py` gives the same number of solutions (3,360 at p = 2 and
  331,824,000 at p = 5). It is not counted at p = 3, where the mean of the diagonal has no meaning.
- Every solution has flat flux, flux in the centre, or F² = 1, as among the units of `unit_solutions.py`, except
  for the last column. There all three turns of F equal 1, F is not 1, and P(F)² = 0 (a separate run at p = 5 and
  7). The real group has no such element.
- At p = 2 the half turn −1 equals 1, and the column F² = 1 holds elements of another kind.

**Reading.** The group modulo p is the range of an edge, the characters are the tool, and the roots of unity
return one level up: the characters of the group modulo p are labelled by a gear of one of the three kinds and a
root-of-unity character of that gear (the standard theory of Green and of Deligne and Lusztig, quoted and not
recomputed). The flat and centre counts are polynomials in p that depend on p modulo 3, so their L-function is
made of shifted zeta functions and the character of Q(√−3), the field of the centre's three teeth. A flux that is
not in the centre gives a surface with square roots of its own.

**Literature (searched 21 December 2026).** The gears with flux in the centre are the twist eaters of the twisted
Eguchi–Kawai model (González-Arroyo and Okawa, 1983): known. The flat and centre counts by Frobenius's formula are
those of Hausel and Rodriguez-Villegas (2008) and Mereb: known. The count of the surface is known (Carlitz for
k = −2; de Courcy-Ireland and Lee). The field equation with flux, counted with group elements modulo p, was not
found in two searches.

**Next targets.** (1) Four directions with entries modulo p, the form of `unit_solutions.py`: the solutions that
balance across planes, the weave among them, as families with a count for each prime. (2) The unitary group over
the field of p² elements at the primes that do not split, where the centre gear exists for p = 2 mod 3. (3) The
count by flux from the characters, whose sizes are polynomials in p. (4) The quark's and the gluon's pieces on
each family; `woven_pieces.py` is this on one member.

## The SU(2) Field on a Surface, Summed Modulo p: Tooth-Number Kloosterman Sums on Two Gears, and the Nets Inside (2026-12-21, `kloosterman_faces.py`)

**The question (user).** Whether the Kloosterman sum has a generalization for groups that do not commute, and a
trial of it: the SU(2) form of `tooth_count.py`.

**The system.** A torus cut into n faces: the plane mesh of n sites in a row, closed in both directions, with a
rotor of SU(2) modulo p on each of its 2n edges. A face with flux F has the weight e(β · 2⟨F⟩/p), the photon's
weight χ(x (g + 1/g)) with a group element in the place of the turn: 2⟨F⟩ is the sum of the two turns of F. Two
faces are the two-site cell on one plane. The sum over all fields is

    Z_n(β) = Σ over s of fields_n(s) e(β s/p),      fields_n(s) = the number of fields whose faces have total 2⟨F⟩ = s.

What is not in it: the quark, and the two-site cell of the 4D mesh, where three planes share an edge and the faces
of the other three planes carry A_j A_k A_j⁻¹ A_k⁻¹. On a surface every edge lies in two faces.

**The coefficients are the photon's sums in tooth numbers, on two gears.** The face weight is a sum over the
characters, w = Σ c_χ χ. The group has p + 4 characters, and for every one of them

    (p² − 1) c_χ / χ(1) =  K_k(β) = Σ over the gear of p − 1 teeth of wᵏ e(β (x + 1/x)/p),   or
                          −K′_k(β), the same sum over the gear of p + 1 teeth,

with k the tooth number of the character: 3,788 of 3,788 cases (p = 3 to 31, every character, every β ≠ 0). The
gear of p + 1 teeth is the elements of unit norm in the field of p² elements. The plain sum on it is minus the
Kloosterman sum, K′₀ = −K₀ (10⁻¹⁴). K_k is the sum that `tooth_count.py` attaches to the tooth number k of a photon
gear; SU(2) uses the same sums and adds the second gear.

By hand at p = 3. K(1) = e(2/3) + e(1/3) = −1. The 24 rotors have scalar part 0 (six: ±i, ±j, ±k), 1 (nine) and −1
(nine), so the weight summed over the group is 6 + 9 (e(2/3) + e(1/3)) = −3 = p K.

**A surface is summed exactly.** Z_n = |G|²ⁿ Σ over χ of (c_χ/χ(1))ⁿ, which is the form of Migdal's sum. Against
the direct sum over all fields, with no characters: n = 1 to 4 at p = 3, 5, 7, 11 and every β, 104 of 104 values, to
10⁻¹⁶ of the largest.

**The nets inside.** Read as a count by action, the sum is made of counts on meshes:

    2 (p² − 1)ⁿ fields_n(s)/|G|²ⁿ = 2 M_n(s) + (p − 1) N_n(s) + (−1)ⁿ (p + 1) N′_n(s) + 3 (signed counts) + a constant in s

| Piece | What it counts | From which characters |
|---|---|---|
| M_n(s) | step factors x₁, …, x_n modulo p with Σ (x + 1/x) = s: the free mesh of n directions at energy s | the trivial character and the one of size p |
| N_n(s) | the same with the product of the step factors equal to 1 | the characters of the gear of p − 1 teeth |
| N′_n(s) | the same on the gear of p + 1 teeth | the characters of the gear of p + 1 teeth |
| signed counts | each step factor with the sign of its tooth, the product free | the four characters of half size |

50 of 50 cases, p = 3 to 31 and n = 1 to 5. Each face brings one step factor, the turn of its flux. The signed
counts are powers of a Gauss sum and hold only Legendre symbols.

| Faces | Free mesh M_n | Net with product 1 |
|---|---|---|
| 2 | the square net | 2 (x + 1/x) = s, no curve |
| 3 | the simple cubic mesh | the triangular net x + 1/x + y + 1/y + xy + 1/(xy) = s |
| 4 | the 4D mesh | four step factors of product 1, the net with 8 neighbours (the body-centred cubic) |

**The curves.** At a whole energy s the square net and the triangular net are elliptic curves, the entries of the
knowledge base (`semiconductor/square`, `semiconductor/triangular`).

| s | −6 | −5 | −4 | −3 | −2 | −1 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Square net | 120.b5 | 15.a6 | | 21.a6 | 24.a5 | 15.a7 | | 15.a7 | 24.a5 | 21.a6 | | 15.a6 | 120.b5 | 231.a4 |
| Triangular net | 36.a2 | 66.a3 | 20.a3 | | | 14.a5 | 36.a4 | 30.a8 | 20.a4 | 90.a4 | 84.b4 | 14.a6 | | 30.a6 |

- On the gear of p − 1 teeth the square net has p − 3 − a_p points and the triangular net p − 5 − a_p; on the gear
  of p + 1 teeth both have p + 1 − a_p. All 21 curves pass at every good prime from 5 to 31 (7 to 9 primes each,
  on both gears).
- Two faces: fields₂(s) = −p⁴ (p² − 1)² a_p(square net at energy s) + terms in Legendre symbols. The SU(2) field
  on the two-site cell of one plane, counted by its action, carries the square net's curve: 15.a at s = ±1 and ±5.
- Three faces: the two gears combine to ½ (p − 1)(−a_p) − ½ (p + 1)(−a_p) = +a_p, so
  fields₃(s) = p⁶ (p² − 1)³ [M₃(s) + a_p(triangular net at energy s)] + terms in p and Legendre symbols.
- Four faces hold the count of the 4D mesh at energy s, the mesh of the free electron and photon, whose special
  values carry 6.4.a.a.

**SU(3).** The face weight e(β (tr g + tr g⁻¹)/p) summed over SL(3, F_p) is the triangular net's sum on the three
gears,

    Σ over g = |G| [ Tri₁/(6 (p − 1)²) + Tri₂/(2 (p² − 1)) + Tri₃/(3 (p² + p + 1)) ],

with Tri the sum of the same weight over the gear of (p − 1)², p² − 1 and p² + p + 1 teeth: 12 of 12 values of β at
p = 3, 5, 7 (−15,636.077 at p = 5, β = 1, both ways). On the first gear the turns are x, y, 1/(xy), and
tr g + tr g⁻¹ is the left side of the triangular net's equation. The numbers 6, 2, 3 are the sizes of the three
kinds of reordering of three copies. The Kloosterman sum of SU(2) is the chain x + 1/x; that of SU(3) is the
triangular net.

**Reading.** A gauge field on a surface, summed modulo p, is a combination of free meshes: one direction for each
face, with the product of the step factors tied to 1 by the characters of each gear and left free by the trivial
character. The group sets the net of one face (the chain for SU(2), the triangular net for SU(3)), and the number
of faces sets the number of copies. The L-functions are those of nets already in the knowledge base, so a row of a
gauge field on a surface is read from rows of materials. This is the surface only; where faces share edges three
at a time the sum does not reduce this way.

**Literature (searched 21 December 2026).** The sum over characters on a surface is Migdal's (1975), the
characters of SL(2, F_p) are classical, and the sum of an additive character of the trace over GL(n, F_p) is known
(Kim 1998; Erdélyi and Tóth 2024). A gauge field on a surface summed modulo p, with the nets inside, was not found
in one search.

**Next targets.** (1) SU(3) on a surface of n faces: the prediction is the triangular net taken n times, with the
turns tied by the characters of the three gears. (2) Three faces round a shared edge, the first cell that is not a
surface, by the same characters with the rule for three characters meeting on an edge. (3) The quark's weight in
characters on the two-site cell of one plane. (4) The count at a special value of the 4D mesh for four faces, and
whether the gauge sum has a zero or a constant there.

## A Covariant Derivative With the Symmetry SU(3) and No Mesh: Its Variety, Its Sums Modulo p, and the L-Functions by Representation (2026-12-21, `kloosterman_su3.py`)

**The question (user).** Whether the mesh can be skipped: from a covariant derivative, find its variety, the
Kloosterman sums, the L-functions and the characters, and read constants from them. The trial is a derivative with
the symmetry SU(3), with asymptotic freedom and the mass gap in view.

**The derivative.** On the line of one coupling t,

    D = d + (N + t E) dt/t,      N = e₁₂ + e₂₃ (one step up the three copies),   E = e₃₁ (the step that closes the ring).

The field N + tE lies in the algebra of SL(3). A flat section is (f, θf, θ²f) with θ = t d/dt, and it obeys
θ³ f = t f, so f = Σ tⁿ/n!³. For two copies the same construction gives θ² f = t f and f = I₀(2√t), the photon's
face of `tooth_count.py`.

**The variety.** f is the mean of exp(x + y + t/(xy)) over the two turns x, y: the term without x and y in the
expansion is Σ tⁿ/n!³. The variety is x + y + z = s with xyz = t. It is the weight exp(β tr U) of one face on the
three turns of U in SU(3), with t = β³: the weight of `su3_three_faces.py` (tr U alone). The derivative in the
coupling and the count by action are the two transforms of one object.

**Modulo p.** The sum of e((x + y + t/(xy))/p) over the units x, y is the Kloosterman sum Kl₃(t). For each t it is
α₁ + α₂ + α₃ with |α| = p and α₁α₂α₃ = p³ (Deligne), so the numbers α/p are a class θ_t of SU(3). Each prime gives
p − 1 classes in the compact group itself, with three numbers per prime and per t. The group of the family is
SU(3) (Katz).

**The sums by representation.** B(a, b; p) = p^(a+b) Σ over t of χ_(a,b)(θ_t), exactly, for the 15 representations
with a + b ≤ 6 and a ≥ b, at the 76 primes from 5 to 397. The arithmetic is done modulo three primes ℓ = 1 mod p,
where a p-th root of 1 exists, and joined by the Chinese remainder theorem.

By hand. B(1,0) = Σ Kl₃(t) is the cube of the sum of e(x/p) over the units, (−1)³ = −1. From Gauss sums,
Σ |Kl₃(t)|² = (1 + (p − 2) p³)/(p − 1) = p³ − p² − p − 1, so B(1,1) = −(p + 1); at p = 5 this is 94 − 100 = −6.
Both hold at 76 of 76 primes, with B(2,0) = −1 − p².

**The split.** −B = (the end t = 0) + (the end t = ∞) + (a pure part).

| End | What it contributes | Source |
|---|---|---|
| t = 0, strong coupling | p^(a+b−j) for each piece of spin j of the representation under the rotations SO(3) inside SU(3) | N is one chain through the three copies |
| t = ∞, weak coupling | p^(a+b) times a sign, for each vector of weight zero fixed by the turn of the three copies | the three solutions exp(3ωʲ t^(1/3)), one for each element of the centre |
| pure part | rank = (dimension − zero weights)/3 − pieces under SO(3) − fixed vectors | |

| (a, b) | Dimension | Rank of the pure part | Result | Cases |
|---|---|---|---|---|
| (1,0), (1,1), (2,0) | 3, 8, 6 | 0 | −B = 1, p + 1, p² + 1 | 76 of 76 each |
| (3,0) | 10 | 0 | −B = 1 + p² + χ₋₃(p) p³ | 76 of 76 |
| (2,1) | 15 | 2 | p³ a_p(14.2.a.a) | 75 of 75 |
| (4,0) | 15 | 2 | p³ a_p(14.4.a.b) | 75 of 75 |
| (2,2) | 27 | 2 | p³ a_p(6.4.a.a), end at ∞ equal to p⁴ | 76 of 76 |
| (3,1) | 24 | 4 | p³ c_p, c_p = −9, −27, −12, 15, 6, −59, … at p = 5, 7, 11, … | no form found |
| (5,0) | 21 | 4 | p³ c_p, c_p = 35, 81, 588, 645, 582, −356, … | no form found |
| (6,0), (4,1), (3,2), (3,3) | 28, 35, 42, 64 | 4, 6, 8, 10 | counted, not split | |

- The three forms are forms of this repository: 14.a is the curve of the triangular net at energies −1 and 5,
  6.4.a.a is the form of the constants of the 4D mesh and of the constant of asymptotic freedom, and both arrive
  here from one derivative with no mesh and no gauge field summed.
- The end at ∞ of (3,0) is the character of Q(√−3), the field of the centre of SU(3).
- The primes of the level divide the norms of the weights of the representation, m₁ + m₂ω + m₃ω²: 2 and 7 for
  (2,1) and (4,0), 2 and 3 for (2,2); 3 of 3. The norms are the energies of the states on a loop (the lattice of the
  triangular net, norms 3 and 7 lowest). Prediction: the primes 2, 7, 13 for (3,1) and 2, 5, 7, 13 for (5,0).
- The pieces of rank 4: c_p is not a_p(f) + p a_p(g) with f, g rational forms of level up to 3000, and not the
  trace of a pair of conjugate forms of level up to 4000 (weights 2, 4, 6). They are candidates for L-functions of
  degree 4 with no counterpart among the cards.

**Literature (searched 21 December 2026).** The derivative is Frenkel and Gross (2009); the sums for a general
group are Heinloth, Ngô and Yun (2013). The three forms of rank 2 are Theorem 1.7 of Y. Qin, "L-functions of
Kloosterman sheaves" (arXiv 2305.04882), read in the paper itself: Sym⁴ Kl₃ with 14.4.a.b, Kl₃^(2,1) with
14.2.a.a, Kl₃^(2,2) with 6.4.a.a. The count here is independent and reproduces it. The same paper notes that
6.4.a.a is also the form of the sixth moment of Kl₂ and asks for a geometric reason (its Conjecture 5.19). The
pieces of rank 4 are not in that theorem.

**Reading: the route without a mesh.** For a group with one face the route is: derivative in the coupling, its
equation, its variety, sums modulo p, classes of the group, L-functions by representation. The row is filled with no
enumeration: three numbers per prime of size p, the group SU(3), the transitions t = 0 and t = ∞. The mesh returns
when faces share edges, because the derivative then has one coupling line for each way the faces are tied.

**Reading: the two ends.** At t = 0 the solutions are series in t, the expansion in characters, and the end
contributes powers of p. At t = ∞ they are exp(3ωʲβ) times series in 1/β, the expansion around the three elements
of the centre, and the end contributes the character of Q(√−3). One face has no running; the running of
`asymptotic_freedom.py` belongs to the volume of the 4D mesh, and its form 6.4.a.a comes from the free mesh for
every SU(n). The classes θ_t are a stand-in for SU(3) with small steps, which `sl3_gap.py` lacked: p − 1 classes
of the compact group, spread by Haar measure with error √p/p in every representation. Classes serve a surface,
where only characters enter.

**The count by action (user and Claude, 21 December 2026).** The square of the mesh derivative is
D² = D·D + D∧D: the hopping, and the flux F on a face, which is the amount by which two steps fail to commute. The
weight sees only the class of F, so the variety of a field with a force lies in the turns of its faces. The sum
over one edge is a Kloosterman sum in the class of what the edge touches. The object to count is the number of
fields with action s. For one face of SU(2), s = 2⟨F⟩:

    real numbers:  ρ(s) = √(4 − s²)/2π          ∫ ρ(s) e^(βs) ds = I₁(2β)/β
    modulo p:      N(s) = p² + p χ(s² − 4)       Σ N(s) e(βs/p) = p K(β)

At p = 3 the count is 6, 9, 9 at s = 0, 1, −1 (the 24 rotors), and at p = 5 the total is 125 − 5 = 120. The square
root is the Legendre symbol, and both obey one equation in s. The method for a cell: count N(s) at several primes
with the edges summed out one at a time, read ρ(s), and take the mean of the action at a real β as one integral.

**Next targets.** (1) The pieces of rank 4, (3,1) and (5,0): the sums over the field of p² elements give the full
factor for each prime, and the prediction of the primes 2, 7, 13 and 2, 5, 7, 13 is tested. (2) Qin's conjecture in
the language of the mesh: the sixth moment of Kl₂ is the free mesh of six directions at energy 0, and Kl₃^(2,2)
lies in two faces and two reversed faces of SU(3); the identity of surfaces and meshes of `kloosterman_faces.py`
is the tool. (3) The usual action tr U + tr U⁻¹, a derivative on two coupling lines. (4) Three faces round an edge.

## The Count by Action Where Three Faces Share an Edge: Two Sites Joined by k Edges, and the Crystal Inside (2026-12-21, `two_site_edges.py`)

**The question (user).** Whether a count modulo p can serve the mean values of a gauge field at a real coupling.
The trial is the count by action on the first cell that is not a surface.

**The cell.** Two sites, k edges from the first to the second with rotors g₁ … g_k of SU(2), and a face for every
pair of edges, with flux F_ij = g_i g_j⁻¹. Each edge lies in k − 1 faces: one face for k = 2, a closed surface for
k = 3, three faces round every edge for k = 4, and six for k = 7, as on the 4D mesh. The action is

    s = Σ over i < j of 2⟨g_i g_j⁻¹⟩ = |g₁ + … + g_k|² − k,        m = s + k = the norm of the sum of the rotors.

Source: 2⟨g h⁻¹⟩ is twice the inner product of g and h as vectors of four parts. Limit: k = 2 is one face.

**The count.** The sum over one edge depends only on the norm of what the edge touches, so the fields are followed
through the p + 1 classes of the sum (zero, norm zero, norm 1 to p − 1), exactly, for k = 1 to 7 and p = 3 to 31.
Every field at p = 3, k = 3 gives 5400, 4536, 3888 at m = 0, 1, 2, as counted. With K(u) the Kloosterman sum,

    N_k(m) = p⁻⁴ [ |G|^(k+1) + p^(k+1) ( (−1)^(k+1) (p² − 1)(p + 1) + (p³ − p) Σ over u of K(u)^k K(mu) ) ]

at 1,036 of 1,036 values. One face: N₂(m) = |G| (p² + p χ(m(m − 4))) at 148 of 148.

**The crystal inside.** With A_k(m) the number of step factors x₁ … x_(k−1) modulo p with
(1 + x₁ + … + x_(k−1))(1 + 1/x₁ + … + 1/x_(k−1)) = m,

    N_k(m) = p^k (p² − 1) A_k(m) + R_k(p),      R_k a polynomial in p with no character,

at every m ≠ 0: 146 of 146 for k = 2, 3 and 4 (p = 5 to 31), 48 of 48 for k = 5 and 10 of 10 for k = 6.

| Edges | Faces at an edge | Crystal | Row |
|---|---|---|---|
| 2 | 1 | the chain, (1 + x)(1 + 1/x) = m | χ(m(m − 4)) |
| 3 | 2 | honeycomb at E² = m, the triangular net at energy m − 3 | `semiconductor/triangular`: 14.a, 36.a, 20.a, 90.a, 84.b, 14.a, 30.a at m = 2, 3, 5, 6, 7, 8, 10 (7 of 7 against the table of `kloosterman_faces.py`) |
| 4 | 3 | diamond at E² = m, the face-centred cubic net at energy m − 4 | the rows fcu and dia of `mining/crystals-3d`, three numbers per prime |
| 5, 6 | 4, 5 | the same equation with 4 and 5 step factors | |

The cell where three faces meet at every edge is the crystal of silicon. The transitions are m = 0, 4 and 16, the
edges and the break of the band of the face-centred cubic net.

**Over the real numbers.** ρ_k(m) is the density of m for rotors spread evenly over SU(2), and D_k(m) is the
density of states of the crystal. Their moments are whole numbers: 1, 4, 28, 256, 2716 (the closed paths of
diamond) and 1, 4, 22, 148, 1144 for k = 4. The densities are tied by an operator with polynomial coefficients,

    k = 2:   ρ = ½ m (4 − m) D
    k = 3:   ρ = (1/12) m (m − 1)(m − 9) [ D + (m + 3) D′ ]
    k = 4:   ρ = −(1/288) [ m (m³ + 6m² − 72m − 256) D + m (3m⁴ + 50m³ − 1344m² + 1920m + 4096) D′
                            + m² (m − 4)(m − 16)(m² + 40m + 64) D″ ]

found from 10, 18 and 30 moments and exact on 140, 132 and 120 further moments. The leading coefficient vanishes
at the transitions of the count modulo p: 0, 4 for k = 2; 0, 1, 9 for k = 3; 0, 4, 16 for k = 4. The square root of
one face and its Legendre symbol are the case k = 2.

**The mean of the action at a real coupling.** For 4 edges and the weight exp(βs), the mean of s follows from the
closed paths of diamond through the operator. It is compared with one integral over a radius,
Z = 2 ∫ r³ exp(−r²) (I₁(2√β r)/(√β r))⁴ dr, which is the real form of the sum over u of K(u)⁴ K(mu).

| β | Mean of s from the paths of diamond | Bessel integral | Sample of 2,000,000 fields |
|---|---|---|---|
| 0.1 | 0.6614045598387936 | the same 16 digits | 0.6632 |
| 0.25 | 1.87755471839504 | the same | 1.8777 |
| 0.5 | 4.21342840779707 | the same | 4.2024 |
| 1 | 7.550441627930718 | the same | 7.5128 |
| 2 | 9.75323172321468 | the same | 9.7118 |

The mean of one face is the sixth part. The sample is reweighted from β = 0, and its effective size falls from
1,860,548 to 630 along the table.

**Reading.** On this cell the whole route runs: the count modulo p names the crystal, the crystal's closed paths
give the density of the action, and one sum gives the mean at any real coupling. The gauge field with three faces
at every edge is a crystal of ordinary matter seen through a differential operator.

**Literature (searched 21 December 2026).** The sum of k unit vectors in four dimensions is a random walk, and its
moments are known (Borwein, Straub and Vignat 2016; the sequence 1, 4, 22, 148 is A253095). The reading as a gauge
cell, the count modulo p with the crystal inside, and the operator from the crystal's density were not found in
one search.

**Next targets.** (1) SU(3) on the same cell: the sum of k elements of SU(3) is a 3 × 3 array, and the sum over
one edge depends on its class. (2) The cell of 7 edges, six faces at every edge as on the 4D mesh, and its card.
(3) The periodic cell of the 4D mesh with two sites, where the faces of the other planes carry
g_i g_j g_i⁻¹ g_j⁻¹. (4) The operator for every k, and the constant of the count at m = 0.

## The Two Ends of the Derivative of SU(n): The Gap as the Sharp Pole, the Constants Between the Ends, and the Sources With a Closed Formula (2026-12-22, `gap_two_ends.py`)

**The picture (user).** The covariant derivative itself carries what is needed to count. Cauchy's integral formula
extends to a field with a group, with residues that are elements of the group. Asymptotic freedom and the mass gap
are connected, the gap is a special pole, and Kloosterman sums, Frobenius, characters and varieties are the tools
for a closed formula. The trial is the derivative of `kloosterman_su3.py`, with no mesh:

    D = d + (N + t E) dt/t,      θⁿ f = t f,   θ = t d/dt

**The two ends.**

| End | The connection there | One turn round it | The solutions |
|---|---|---|---|
| t = 0, mild | a simple pole with residue N | exp(2πi N), one block: (T − 1)ⁿ = 0 | polynomials of degree n − 1 in log t |
| t = ∞, sharp | a double pole; the characteristic equation of N + tE is λⁿ = t | the n roots λ = ζʲ t^(1/n) move one place round | exp(n λ) |

The whole number n is read at both ends: the size of the block at the mild end and the root t^(1/n) at the sharp
end. The scale is Λ = t^(1/n), the exponents are n ζʲ Λ, and the distance between two of them is n |1 − ζᵏ| Λ =
2n sin(πk/n) Λ: 4 for SU(2), 3√3 for SU(3), in the field of the centre. For n = 2 the equation is θ² f = t f and
the solution is K₀(2√t).

**Cauchy's formula for this derivative.**

    real numbers:  K_n(t) = (1/2πi) ∫ Γ(s)ⁿ t^(−s) ds          modulo p:  Kl_n(t) = (1/(p − 1)) Σ_a g(a)ⁿ χ_a(t)⁻¹

Γ(s) has its pole at s = 0. The Gauss sum g(a) has size √p at every tooth number but a = 0, where it is −1
(76 of 76 primes from 5 to 397).

**A. The constants between the ends.** K_n is the solution that decays at the sharp end, and its mild end is the
residue of Γ(s)ⁿ t^(−s) at s = 0. With A = log t + nγ:

| n | Mild end | Sharp end |
|---|---|---|
| 2 | −A | √π t^(−1/4) e^(−2√t) |
| 3 | A²/2 + π²/4 | (2π/√3) t^(−1/3) e^(−3 t^(1/3)) |
| 4 | −A³/6 − 2ζ(2) A − (4/3) ζ(3) | (2π)^(3/2)/2 · t^(−3/8) e^(−4 t^(1/4)) |

Both ends agree with the integral: the difference at the mild end falls with t (10⁻¹⁰ at t = 10⁻¹² for n = 3), and
the ratio at the sharp end is 0.9986 at x = 240 for n = 3 and rises to 1 as 1 − c/x; 3 of 3 values of n. In the
distance x = n t^(1/n), where the decay is e^(−x), A = n log(x e^γ / n). The gap in units of the scale of the
logarithm is n e^(−γ): 1.1229 for SU(2), which is the constant log 2 − γ of K₀, and 1.6844 for SU(3). SU(3) adds
ζ(2) and SU(4) adds ζ(3): the constants are γ and ζ(2), …, ζ(n − 1).

**C. The source with a closed formula.** Keep the sharp end and change the mild source to the class with
eigenvalues the n-th roots of 1: the tooth numbers 0, (p − 1)/n, …, (n − 1)(p − 1)/n on the n turns. Then

    Σ over x₁⋯x_n = t of χ₁(x₁)⋯χ_n(x_n) e((x₁ + … + x_n)/p)  =  C_n · Σ over u with uⁿ = t of e(n u/p)

with C_n = g(ψ) g(ψ²) ⋯ g(ψⁿ⁻¹), at every t: 76, 37, 37, 17 and 37 primes of 76, 37, 37, 17 and 37 for n = 2, 3,
4, 5, 6. The right side is the n exponentials exp(nλ), λⁿ = t, read modulo p. Over the real numbers the same
source gives θ(θ − 1/n)⋯(θ − (n − 1)/n) f = t f, with the solutions exp(n ζʲ t^(1/n)) and no logarithm.

By hand at p = 7, n = 3. The cube roots of 1 are 1, 2, 4, and C₃ = 7. At t = 1 the sum is
7 (e(3/7) + e(6/7) + e(5/7)) = 7 (−1 − √−7)/2. At t = 2, 3, 4, 5, which are not cubes, it is 0. Against this,
Kl₃(1)/7 = 0.143 + 0.378 i has no such form.

**D. The five mild sources of SU(3).** The mean over t of |trace|², |trace|⁴, |trace|⁶ of the class, over the
primes from 200 to 397:

| Mild source | Order | Moments | Reads as |
|---|---|---|---|
| {1, 1, 1} | 1 | 1.000, 1.991, 5.903 | SU(3): 1, 2, 6 |
| {1, −1, −1} | 2 | 0.997, 1.978, 5.825 | SU(3) |
| {1, i, −i} | 4 | 0.993, 1.953, 5.750 | SU(3) |
| {1, ζ₆, ζ₆⁻¹} | 6 | 0.993, 1.955, 5.753 | SU(3) |
| {1, ω, ω²} | 3 | 0.993, 4.925, 30.276 | three phases of product 1 where t is a cube, 0 elsewhere: 1, 5, 31 |

Four sources spread their classes over SU(3) and one, the class of the centre's field, has the closed formula.

**Reading.** In this derivative the gap is the sharp pole, and it is the same pole for all five sources and for
every n. The running is the block at the mild end. The closed formula for each prime belongs to the one source with
no logarithm; with the logarithm the numbers for each prime are classes of SU(3), and the closed formula moves to
the constants between the ends: γ and values of ζ over the real numbers, Gauss sums modulo p. The identity of C is
the twin of Gauss's multiplication formula for Γ, which is also what turns Γ(s)ⁿ into exp(−n t^(1/n)).

**A clue from known gaps (literature, as a guide).** The distances between the exponents, 2n sin(πk/n) Λ, are the
pattern m_k = m sin(πk/n)/sin(π/n) of the levels of the SU(n) fields in 2D whose gap is known exactly, and the
known gap there is m/Λ = √(8π/e) sin(π/n)/(π/n) = √(2/πe) · n |1 − ζ_n| (Balog, Naik, Niedermayer and Weisz 1992):
a constant with e and π times the distance between two neighbouring roots of λⁿ = t.

**What this is not.** The derivative has one coupling line. It is not the gap of the 4D field. In the variable
t = exp(−8π²/g²) the 4D field of SU(n) has the scale Λ = μ t^(3/11n) to leading order, from c(1) = 11/3: the whole
number in the place of n is 11n/3, which is 11 for SU(3) and is whole only when 3 divides n.

**Literature (from memory, not searched again on this date).** C is the product formula of Hasse and Davenport,
and n = 2 is the Salié sum; in Katz, "Exponential Sums and Differential Equations", the source {1, ω, ω²} is the
case induced from a root, and the others have the full group. The constants of A are the Gamma class of the
projective plane (Galkin, Golyshev and Iritani). The equation θ³ f = t f is also that of the supersymmetric sigma
model on the projective plane (Cecotti and Vafa), whose masses are the distances 3 |1 − ω| Λ.

**Next targets.** (1) The 2D field of SU(n) with the known gap: its equation in this language, and whether the
factor √(2/πe) is the constant between two ends. (2) The sums by representation for the sources of order 2, 4 and
6, as `kloosterman_su3.py` did for {1, 1, 1}: new L-functions with the same sharp end. (3) The twin modulo p of
n e^(−γ): the Gauss sums as values of the p-adic Γ. (4) A derivative with 11 in the place of n for SU(3).

## The Masses at the Sharp End Lie on the Lattice of Q(√−3), and Frobenius Reads Them: A Prime Is Bad Where a State Is Massless (2026-12-22, `mass_lattice.py`)

**The question (user).** The two ends of `gap_two_ends.py` are too simple a link between the derivative and the
gap. The clue should involve Frobenius, varieties and characters.

**The masses.** At the sharp end of D = d + (N + tE) dt/t the characteristic equation is λ³ = t, with roots λ, ωλ,
ω²λ. A state of a representation is a weight (m₁, m₂, m₃): how many times each of the three copies is used. Its
solution goes as

    exp(3 (m₁ + m₂ω + m₃ω²) λ),      mass = 3 |m₁ + m₂ω + m₃ω²| Λ,      mass²/9Λ² = norm = ½ Σ (mᵢ − mⱼ)²

The mass of a state is a whole number of Q(√−3), and the norms are the numbers a² + ab + b²: 1, 3, 4, 7, 9, 12, 13, …
For SU(2) the same construction gives the whole numbers 2 |m₁ − m₂|.

| Representation | States by norm |
|---|---|
| (1,0), the three copies | 1: 3 states. These are the three solutions of θ³ f = t f. |
| (1,1), the eight | 0: 2, 3: 6 |
| (2,1) | 1: 6, 4: 3, 7: 6 |
| (4,0) | 1: 3, 4: 3, 7: 6, 16: 3 |
| (3,1) | 1: 6, 4: 6, 7: 6, 13: 6 |
| (5,0) | 1: 3, 4: 3, 7: 6, 13: 6, 25: 3 |

**Modulo p.** A state is massless modulo p where p divides m₁ + m₂ω + m₃ω². By hand: (2,1) has the state (1, 3, 0),
with norm 1 + 9 − 3 = 7. Modulo 7 the cube root of 1 is ω = 2, and 1 + 3·2 = 7 = 0. The state and its two turns,
(3, 0, 1) and (0, 1, 3), are massless modulo 7 and at no other prime.

**The prediction.** At a prime where no state of the representation is massless, the pure part of its numbers of
Frobenius has full rank. At a prime where one triple of states is massless, one pair of numbers is replaced by a
single number of smaller size.

**The count.** B(a, b; q) exactly for q = p, p² (13 primes from 5 to 47) and q = p³ (5 primes from 5 to 17): the
sums of the first, second and third powers of the numbers of Frobenius. With the ends at t = 0 removed, S₁ and S₂
fix the pure part and S₃ is predicted with nothing left to fit.

| Representation | Rank | Primes with a massless state | Found there | Other primes |
|---|---|---|---|---|
| (2,1) | 2 | 7 | the single number 1 | a full pair, 12 of 12 |
| (4,0) | 2 | 7 | the single number 7 | a full pair, 12 of 12 |
| (3,1) | 4 | 7, 13 | a pair and the number 7; a pair and the number 13 | two full pairs, 11 of 11 |
| (5,0) | 4 | 5, 7, 13 | a pair and −25; a pair and 49; a pair and 169 | two full pairs, 10 of 10 |

Prediction and count agree at 52 of 52 cases. The third power was counted at 20 of them, all 7 massless cases
among them. At the 16 cases of rank 4 with p from 19 to 47 the test is that the four numbers fitted from S₁ and S₂
have the size p^(w/2), which they do.

- The primes 7 and 13 for (3,1) and 5, 7 and 13 for (5,0) were predicted on 21 December from the norms, before the
  count.
- A massless triple gives the number ±p^(a+b), the same as a triple of states of weight zero. The end at ∞
  therefore counts the states that are massless at that prime, and the states of weight zero are massless at every
  prime. The sign is − at p = 5 for (5,0), where 5 does not split in Q(√−3) and the state is (5, 0, 0).
- The conductor of the L-function of a representation is made of the masses of its states: 14 = 2 · 7 for (2,1)
  and (4,0), from the norms 4 and 7.
- The pieces of rank 4 now have their full factor at each prime: 1 − c₁T + c₂T² − p^w c₁T³ + p^(2w)T⁴ with
  (c₁, c₂) = (−9, −20), (−12, −1496), (6, 3706), (−59, 798) at p = 5, 11, 17, 19 for (3,1), w = 3. They remain
  unidentified.

**Reading: the gap.** The states split by their charge under the centre. A state with charge has a norm that is 1
modulo 3, and the lightest has norm 1. A state without charge, as a gluon is, has the form (1 − ω) z, and its norm
is 3 times a norm: 3, 9, 12, 21, … The lightest is 3, the mass 3√3 Λ, and it is massless only at the prime 3, where
ω = 1 and the three roots of λ³ = t coincide. The centre of SU(3) is the whole numbers of Q(√−3) modulo 1 − ω.
The prime 3 is outside the range counted.

**Literature (from memory, not searched on this date).** The local factors of the L-functions of symmetric powers
of Kloosterman sums at the primes below the power are in Fu and Wan (2005) and in Yun (2015) for SU(2), where the
rule gives the odd primes up to k for Sym^k; the three forms of rank 2 are Qin (2023). The reading as masses of
states is this repository's.

**Next targets.** (1) The L-functions of (3,1) and (5,0), of degree 4 and conductor from 2, 7, 13 and 2, 5, 7, 13.
(2) The prime 3 and the prime 2, where the gap of the states without charge closes. (3) The same test for the four
other mild sources, which share the sharp end and so the masses. (4) A derivative with two coupling lines, where
the masses depend on a ratio.

## The Mass Gap From Lattice Simulations, in Units of the Pole of the Running (2026-12-22, `gap_lattice_targets.py`)

**The picture under test (user).** The derivative is the limit of a boundary sum divided by the volume, as the
boundary shrinks. For SU(n) the boundary sum round a source depends on the size of the boundary, which is the
running, and the gap is the size where the sum has its pole. The user's proposal: set the arithmetic of this
repository against the gap that large simulations have computed, and look for matches. The user calls the picture
a speculation.

**The pole is already in closed form.** The running on the 4D mesh with its constant is the result of
`asymptotic_freedom.py`. The scale Λ of the pole, in the units of the mesh and in the convention of the continuum:

    Λ_MSbar / Λ_mesh = 4 exp( 3π²/22 − 1/22 + (21/11) L(6.4.a.a, 2) − 3π²/(11 n²) )

It is 19.8231594623 for SU(2), 28.8093381395 for SU(3) (published: 28.80934(1)) and 38.8527359123 at large n. The
term −1/22 is the constant of the continuum calculation and is taken from outside.

**The gap, from outside.** Athenodorou and Teper (arXiv:2106.00364, first version, read in its Tables 17, 44, 45
and 47 and equation 20): the lightest state in units of the string tension, m/√σ, and Λ_MSbar/√σ, for n = 2 to 12
in the continuum limit. The gap in units of the pole is the quotient. The bracket is the paper's systematic error
of Λ, which is shared between the values of n.

| n | m/√σ | Λ_MSbar/√σ | Gap / pole, m/Λ_MSbar | In units of the mesh |
|---|---|---|---|---|
| 2 | 3.781(23) | 0.5806 | 6.51(5)[64] | 129.1 |
| 3 | 3.405(21) | 0.5424 | 6.28(4)[21] | 180.9 |
| 4 | 3.271(27) | 0.5222 | 6.26(5)[28] | 205.7 |
| 5 | 3.156(31) | 0.5174 | 6.10(6)[29] | 212.8 |
| 6 | 3.102(32) | 0.5158 | 6.01(6)[29] | 216.8 |
| 8 | 3.099(26) | 0.5115 | 6.06(6)[30] | 225.7 |
| 10 | 3.102(37) | 0.5044 | 6.15(8)[33] | 232.6 |
| 12 | 3.151(33) | 0.5071 | 6.21(7)[33] | 237.0 |
| ∞ | 3.072(14) | 0.5055 | 6.08(3)[30] | 236.1 |

**Measured.**

- The gap in units of the pole is close to one number for every SU(n). In the fit a (1 + c/n²) with statistical
  errors, c = 0.28(4) for m/Λ_MSbar against c = 0.93(4) for m/√σ: three times flatter. In the units of the mesh
  c = −1.78(2); the convention of the continuum is the flat one.
- At SU(3) the value is 6.278(42)[214]. Two constants were written down before the comparison: 2π = 6.283 lies at
  0.03 of the total error, and 6 at 1.27. The error is 3.5 percent, so this separates the two weakly, and it is
  one match among two candidates.

**Failed, recorded in `TRIED.md`.**

- The dependence on n of `gap_two_ends.py`, sin(π/n)/(π/n), against m(n)/m(∞): 0 of 8 within two errors. The
  candidate rises with n and the measured gap falls.
- The masses without charge of `mass_lattice.py`, 1 : √3 : 2 : √7 : 3, against the ratios of the seven lowest
  states of SU(3) to the lightest: 2 of 7 within two errors, and the two lowest states, at 1.437(11) and
  1.549(16), have no candidate.

Both candidates come from the derivative on one coupling line, which is not the 4D field. They are ruled out as
descriptions of its gap.

**Reading.** The first half of the picture has a closed form in this repository: the size of the boundary where
the running has its pole, with a value of an L-function in the exponent. The second half is one number, the gap
in units of that size, 6.28(4)[21] for SU(3), and the simulations say it is nearly the same number for every n.
A formula for the gap has to produce that number from the pole alone.

**Without a mesh (user, later on 22 December 2026).** The mesh is left out of this thread. The gap in units of
the pole, m/Λ_MSbar, is a number of the continuum and stands as it is. The closed form above converts the pole to
the units of a mesh and is not needed.

**Next targets.** (1) The boundary as a sphere. In 4D the boundary of a region round a point is a 3-sphere, which
is the group SU(2): modulo p the sphere x·x = 1 has p³ − p points, the 24 unit rotors at p = 3. A boundary sum in
4D is a sum over the group. (2) The solutions of D F = 0 in 4D sorted by the whole number that the boundary sphere
carries, counted modulo p, and the series of the counts in the coupling, with its poles. (3) The second state: the
ratio 1.437(11) of the 2++ to the 0++ at SU(3) and 1.497(8) at large n, as a second number for any candidate.

## One Loop of SU(3) Counted by Its Residue: The Three Characters of the Permutations of the Eigenvalues, and What SU(2) Does Not Have (2026-12-22, `loop_class_count.py`)

**The question (user).** A gauge loop is a residue, an element of the group, and the reasoning is done on the
variety with Frobenius and characters. The user's feeling: SU(3) knots up on itself in a way that other gauge
groups do not.

**The object.** One loop returns an element U. What survives a change of frame is its class: for SU(2) the number
s = tr U, and for SU(3) the pair (a, b) = (tr U, tr U⁻¹). The class is the equation of the eigenvalues,

    SU(2):  x² − s x + 1 = 0            SU(3):  x³ − a x² + b x − 1 = 0

Frobenius acts on a class by permuting the roots of its equation. Two roots are swapped or not. Three roots are
permuted, and the permutations of three things do not commute.

**The count.** N is the number of elements of the group modulo p with a given class, by enumeration.

    SU(2):  N(s)    = p² + p · sgn
    SU(3):  N(a, b) = p⁶ + (p⁵ + p⁴)(r − 1) + p³ · sgn

r is the number of distinct roots modulo p, and sgn is the sign of the permutation that Frobenius makes of the
roots, or 0 where two roots coincide. 41 of 41 classes of SU(2) at p = 2 to 13, and 87 of 87 classes of SU(3) at
p = 2, 3, 5, 7. The three terms of SU(3) are the three characters of the permutations of three things: the trivial
one, the plane (r − 1), and the sign.

By hand at p = 2, where the group has 168 elements. x³ + 1 = (x + 1)(x² + x + 1) has one root and a swap:
64 − 8 = 56. x³ + x + 1 and x³ + x² + 1 have no root: 64 − 32 − 16 + 8 = 24 each. (x + 1)³ has all roots equal: 64.
The total is 56 + 24 + 24 + 64 = 168.

**What SU(2) does not have.** The sign of SU(2) follows a rule in p modulo a fixed number: for s = 3 it is + at
p = 1, 4 modulo 5 and − at p = 2, 3. The term r − 1 of SU(3) follows no such rule. For the class (a, b) = (0, −1),
with the equation x³ − x − 1, the primes 13 and 59 are equal modulo 23, and the equation has no root modulo 13 and
the three roots 4, 13, 42 modulo 59; 11 of the residues modulo 23 carry both cases. Over the primes r − 1 is the
coefficient of q^p in q Π (1 − qⁿ)(1 − q^(23n)), the modular form 23.1.b.a of weight 1: 302 of 302 primes below
2000.

**Reading: the knot.** The residue of a loop of SU(3) has three eigenvalues, and a loop on the classes carries
them round one another. The classes where two eigenvalues coincide form a curve, sgn = 0, with three sharp points
at the three elements of the centre, where all three coincide. A loop round a sharp point braids the three
eigenvalues, and a braid of three strands that does not commute is the pattern of the trefoil knot. For SU(2) the
classes are a line, two eigenvalues coincide at the two points s = ±2, and a loop round such a point swaps two
strands, which commutes with itself. The statement holds for every SU(n) from n = 3 on, and SU(3) is the first.
The count shows the same thing through Frobenius: a sign for SU(2), and for SU(3) a permutation of three roots
that needs a modular form.

**The class as a curve.** The equation of a class of SU(3) is a cubic, and y² = x³ − a x² + b x − 1 is an elliptic
curve, which has loops and numbers of Frobenius of its own. For SU(2) the same construction gives a conic, which
has none. At the three elements of the centre the curve acquires a sharp point.

**Next targets.** (1) The sum Σ N(a, b) e((βa + γb)/p), the loop with the usual weight tr U + tr U⁻¹: the term
with sgn is a sum over the surface w² = a²b² − 4a³ − 4b³ + 18ab − 27. (2) The loop round a sharp point: what it does
to the two cycles of the curve of the class, as an element of a group, and its count modulo p. (3) The curve of the
class at the classes of Frobenius θ_t of the derivative. (4) SU(4), where the permutations of four roots add a
character of dimension 3 and one of dimension 2.

## The Loop Round a Sharp Point of the Classes of SU(3): The Element It Returns and the Count There (2026-12-22, `sharp_point.py`)

**The question (user).** The candidate for the special pole of SU(3) is the sharp point of the classes at an
element of the centre (`loop_class_count.py`). The residue at a pole is what a loop round it returns, and it is to
be an element of a group.

**The loop.** A small loop in the plane of the classes (a, b) is followed, and the three eigenvalues with it. The
loop acts on the eigenvalues by a permutation, and on the two cycles of the curve of the class,
y² = x³ − a x² + b x − 1, by an element of SL(2, Z).

| Loop | Eigenvalues | Element on the Cycles | Order |
|---|---|---|---|
| SU(3), round the sharp point (3, 3), along a general line | a turn of all three | [[0, −1], [1, 1]], trace 1 | 6 |
| SU(3), round the sharp point, along the line of symmetry a = b | a swap of two | [[0, −1], [1, 0]], trace 0 | 4 |
| SU(3), round an ordinary point where two eigenvalues are equal | a swap of two | [[1, 0], [1, 1]], trace 2 | none: a shear |
| SU(2), round s = 2 | a swap of two | no curve | 2 |

The residue at the sharp point is an element of finite order, 6, and it turns the three eigenvalues. At an ordinary
point of equal eigenvalues the loop returns a shear, which has no finite order, and for SU(2) a sign. The element
of order 6 has the eigenvalues ζ₆ and ζ₆⁻¹, which lie in Q(√−3).

**The class of the residue.** A turn of three eigenvalues is an element with eigenvalues 1, ω, ω²: the class
(a, b) = (0, 0), with the equation x³ = 1 and trace zero. It is the one class that multiplication by the centre
leaves fixed. Its count follows a rule in p modulo 3: N(0, 0) = p⁶ + 2(p⁵ + p⁴) + p³ for p = 1 modulo 3 and
p⁶ − p³ for p = 2 modulo 3 (4 of 4 primes, with p⁶ at p = 3). At this class the permutation of the roots commutes
and no modular form is needed.

**The count at the sharp point.** The elements modulo p with all three eigenvalues equal to 1 number p⁶, in three
layers by the rank of U − 1:

    1,     (p³ − 1)(p + 1),     p (p² − 1)(p³ − 1)          at p = 2:  1 + 21 + 42 = 64

4 of 4 primes (2, 3, 5, 7). For SU(2) the layers are two, 1 and p² − 1. The three layers of SU(3) are as many as
the characters of the permutations of three roots, and at the sharp point the two terms of the count with r − 1
and with the sign vanish.

**At the prime 3.** Modulo 3 the sharp point (3, 3) and the class of its residue (0, 0) are one class, and the
three sharp points coincide. For SU(2) the same happens modulo 2, where s = 2 and s = 0 coincide.

**Reading.** The sharp point is a pole whose residue is a clean element of a group: of order 6 on the curve of
the class, and the turn of the three copies on the eigenvalues. Its class in SU(3) is the class of trace zero. The
link to the mass gap is not shown.

**Next targets.** (1) Cauchy's theorem on the plane of classes: the sum over all classes of the numbers of
Frobenius of their curves, and of the powers of those numbers, against terms that sit at the sharp points and on
the curve of equal eigenvalues. (2) The sum over all loops with the weight e((β tr U + γ tr U⁻¹)/p), split into the
three layers. (3) The same loop for SU(4), where four eigenvalues meet at a point of the centre.

## Cauchy's Theorem on the Plane of the Classes of SU(3): The Sum Over All Classes Reduces to the Class of the Residue (2026-12-22, `class_plane_sums.py`)

**The question (user).** A quantity that needs a sum over everything is to be read as a residue at a special pole.
`sharp_point.py` found the pole, the sharp point of the classes at the centre, and its residue, the class
(a, b) = (0, 0) with the equation x³ = 1. The test here is the first sum over all loops that reduces to it.

**The objects.** Every class (a, b) of SU(3) has a curve, y² = x³ − a x² + b x − 1, and the curve has its own number
of Frobenius, t(a, b) = −Σ_x χ(x³ − a x² + b x − 1), so that it has p + 1 − t points. The sum over all p² classes is
taken with each of the three characters of the permutations of the eigenvalues:

    A_k = Σ t^k            B_k = Σ (r − 1) t^k            C_k = Σ sgn · t^k

with r the number of roots of the class modulo p and sgn the sign of Frobenius on them.

**The class of the residue.** t₀ = t(0, 0) is the number of the curve y² = x³ − 1. Its Frobenius has two numbers of
sum t₀ and product p, and m times round gives T_m, the sum of their m-th powers: T₂ = t₀² − 2p, T₃ = t₀³ − 3p t₀.

**The result.** With s = 1 for p = 1 modulo 3 and 0 otherwise, X = χ(−1), and f₆, f₈ the coefficients of q^p in
η(2z)¹² (the form 4.6.a.a) and in (η(z) η(2z))⁸ (the form 2.8.a.a):

| Piece | k = 0 | k = 1 | k = 2 | k = 3 | k = 4 |
|---|---|---|---|---|---|
| sign, C_k | 1 | T₃ | p + 1 + s T₄ | X f₆ + s (T₅ + 2p T₃) | 2p² + 3p + 1 + (1 − p) f₆ + s (3p T₄ + 2 f₆) |
| trivial, A_k | p² | −X p² | p³ − p² + p | −X (2p³ − 3p) + s 2p T₁ | 2p⁴ − 2p³ − p² + 6p + s (6p + p T₄) |
| plane, B_k | −p | X p | −2p² + 2p + 1 + s (2p + p T₂) | X (2p² + 3p) at p = 2 modulo 3 | −4p³ + p² + 9p + 1 + f₆ at p = 2 modulo 3 |

    A_5 = X (−5p⁴ + 9p² + 5p) + s (p T₅ + 5p² T₁ + 4p T₁)
    A_6 = 5p⁵ − 5p⁴ − 4p³ + 13p² + 10p + f₈ + s (18p² + 10p + 5p² T₄ + p T₆)

Every formula holds at 112 of 112 primes from 5 to 619, and the two for p = 2 modulo 3 at 58 of 58. The formulas
were found by exact fits to the counts and are then checked prime by prime.

**The first case by hand.** The sum over all classes of sgn · t is the number of the class of the residue taken
three times round, C₁ = t₀³ − 3p t₀, with no other term:

| p | t₀ | t₀³ − 3p t₀ | Σ sgn · t, counted over the p² classes |
|---|---|---|---|
| 7 | 4 | 64 − 84 = −20 | −20 |
| 13 | 2 | 8 − 78 = −70 | −70 |
| 19 | −8 | −512 + 456 = −56 | −56 |
| 5, 11, 17 | 0 | 0 | 0 |

As a function of p, X · C₁ is the coefficient of q^p in η(3z)⁸, the form 9.4.a.a.

**What each sum is made of.**

- Powers of p. These are the plain terms.
- The class of the residue, m times round: T_m. These terms are present where p = 1 modulo 3, the primes at which
  the three elements of the centre and the three sharp points exist modulo p.
- From k = 3 in the sign piece, and k = 6 in the trivial piece, one modular form that belongs to no single class:
  η(2z)¹² with the sign, and (η(z) η(2z))⁸ without. η(2z)¹² is a square root of the discriminant form, and sgn is
  the sign of the square root of the discriminant of the class.

**Open.** B₃ and B₄ at the primes p = 1 modulo 3 fit none of: powers of p, T_m, and the forms 4.6.a.a, 2.8.a.a,
3.6.a.a, 9.4.a.a, 8.4.a.a. The sum with r is a sum over classes with one marked eigenvalue, and it returns to the
same family: Σ r t^k is the sum over classes (A, B) of r(A, B) times the k-th power of the number of
y² = x (x² + A x + B).

**Reading.** In the sign piece the sum over the whole plane of classes equals one value at the class of the
residue: Cauchy's theorem in the user's sense, with the loop taken three times round for the three eigenvalues.
The power of Frobenius is the length of the loop, as in the dictionary of the README. No physical number is read
from it yet.

**Literature.** Not searched. Sums of powers of the numbers of Frobenius over a family of curves are given in
general by a trace formula, with terms of this kind; the formulas here are this repository's counts.

**Next targets.** (1) The same sums over the elements of the group, Σ N(a, b) · t^k, which combine the three pieces
with the weights p⁶, p⁵ + p⁴, p³. (2) The plane piece at p = 1 modulo 3. (3) The weight e((β a + γ b)/p) on the
sign piece: the loop with the usual action, summed with the knot's sign. (4) SU(4), where the curve of a class is
y² = a quartic and four eigenvalues meet at the centre.

## A Power of t Inside the Sum of the SU(3) Derivative: Only the Powers With Values in the Centre Leave an Exact Number (2026-12-22, `centre_character.py`)

**The frame (user).** Only the equation of the derivative, sums over the nonzero numbers modulo p, the terms those
sums pick out, and characters. Cauchy's formula picks a term with a power of z inside the integral; here a power
of t goes inside a sum.

**The sums.** The derivative of SU(n) has the variety x₁ ⋯ x_n = t with the weight e((x₁ + ⋯ + x_n)/p). K(t) is
the sum of the weight over the nonzero x₁ … x_(n−1), and S_k is the sum over the nonzero t of t^k K(t), with t^k
written as a root of 1 (at p = 7 and k = 2, the values 1, 2, 4 of t² are written 1, ω, ω²).

**A. The powers that leave an exact number.** The weight e(x/p) uses one p-th root of 1, and any other would serve.
S_k is free of that choice exactly when n k is divisible by p − 1, that is when the values of t^k lie in the centre
of SU(n): 76 of 76 primes from 5 to 400 for SU(2), and 76 of 76 for SU(3). By hand: another root replaces every x_i
by c x_i, so t by cⁿ t, and S_k is multiplied by c^(−nk).

**B. What they leave.**

| Power inside | SU(2) | SU(3) |
|---|---|---|
| none | 1 | −1 |
| the centre's | χ(−1) p (76 of 76 primes) | p (a + bω) with a² − ab + b² = p (37 of 37 primes with p = 1 modulo 3) |

SU(3): −1 − 3ω at p = 7, −4 − 3ω at 13, 2 − 3ω at 19, 5 + 6ω at 31.

**C. The totals over the classes of the centre.** The power t^((p−1)/n) sorts the nonzero t into n classes. One
K(t) is a number with no closed form. The total of K over one class is a whole number:

| | Totals |
|---|---|
| SU(2) | (1 + χ(−1) p)/2 and (1 − χ(−1) p)/2 (76 of 76 primes) |
| SU(3) | (−1 + p T_j)/3, with T₁ + T₂ + T₃ = 0 and 4p − T_j² equal to three times a square (37 of 37 primes) |

By hand at p = 7. The six values of K(t)/7 are 0.143 + 0.378i, 0.643 − 0.567i, −0.857 + 1.134i and their
conjugates. The classes are {1, 6}, {3, 4}, {2, 5} (where t² is 1, 2, 4), and the totals of K are 2, −12, 9,
which are (−1 + 7·1)/3, (−1 − 7·5)/3, (−1 + 7·4)/3. The checks: 1 − 5 + 4 = 0, and 28 − 1 = 27, 28 − 25 = 3,
28 − 16 = 12.

One of the three numbers T_j is −χ(−1) t₀, with t₀ the number of the class (0, 0) in `class_plane_sums.py`: 37 of
37 primes. The first guess, t₀ itself, holds at 20 of 37, and the sign was read from the misses.

**Reading.** For SU(2) the totals are the same two expressions at every prime, and no new number appears. For
SU(3) each prime gives three whole numbers T_j, which are the three ways of writing 4p as a square plus three
times a square. The centre is the only place where the sum leaves a number free of an arbitrary choice.

**Literature.** S_k is the n-th power of a Gauss sum, and the SU(3) value is a classical identity for the cube of
the cubic Gauss sum. The facts are known; their use as the residue that separates SU(3) from SU(2) is this
thread's. No physical number is read from them yet.

**Next targets.** (1) SU(4) and SU(5): the centre has 4 and 5 elements, and the numbers left are those of the
fourth and fifth roots of 1. (2) The same totals over the larger fields with p², p³ elements, where the centre
exists at every prime for p² ≡ 1 modulo 3. (3) The loop of the derivative at t and the class of the centre of t
together: whether the class θ_t of `kloosterman_su3.py` has a pattern within one class of the centre.

## The Centre's Number From SU(2) to SU(6): It Starts at SU(3) and Goes On (2026-12-22, `centre_ladder.py`)

**The question.** `centre_character.py` found that the centre's power inside the sum of the derivative leaves a
number that is new at each prime for SU(3), and none for SU(2). The test here is whether that belongs to SU(3)
alone.

**The result.** It does not. At the primes p = 1 modulo n below 400:

| Group | Primes | The sum with the centre's power inside | Whole numbers that are new at each prime |
|---|---|---|---|
| SU(2) | 76 | ±p | none |
| SU(3) | 37 | p (a + bω), a² − ab + b² = p | 2 |
| SU(4) | 37 | ±p (a + bi)², a² + b² = p | 2 |
| SU(5) | 17 | p × (a number on the fifth roots of 1, of size squared p³) | 4 |
| SU(6) | 37 | p × (a number on the sixth roots of 1, of size squared p⁴) | 2 |

For every group, three statements hold at every prime tried: the sum is free of the choice of the p-th root of 1
exactly at the centre's powers; it is p times a number with whole coordinates and size squared p^(n−2); and the
totals of K(t) over the n classes of the centre are whole numbers that add to (−1)ⁿ.

**By hand, SU(4) at p = 5.** 5 = 1² + 2², and (1 + 2i)² = −3 + 4i, the number counted. The four totals are
(1 + 25 ± 2·5·3)/4 = 14, −1 and (1 − 25 ± 4·5·2)/4 = 4, −16, as counted. At p = 5 each class holds one t, so the
four sums K(1) … K(4) are themselves these whole numbers.

**Reading.** SU(2) is the one group here whose centre leaves only p and a sign. From SU(3) on, the centre leaves
a number that depends on the arithmetic of p in the n-th roots of 1. SU(3) is the first, and its number is the
smallest: one factor of p, where SU(4) has the square of one. The mark separates SU(2) from the rest and does not
single out SU(3) (recorded in `TRIED.md`).

**Next targets.** (1) What does single out SU(3) so far is `sharp_point.py`: three eigenvalues meet at the
centre, and the turn there has order 6 and returns the class x³ = 1. The matching statement for SU(4), four
eigenvalues meeting, is not computed. (2) The size squared p^(n−2) of the number: for SU(3) it is p, the size of
one Frobenius number of a curve; for SU(4) it is p², of a surface. Which variety carries the number for each n is
read from the equation x₁ ⋯ x_n = t with the centre's power.

## A Wave Summed Over the Group: Stretches, Turns, and the Route to a Real Number (2026-12-22, `wave_leftover.py`)

**The aim (user).** Mass is a wave that the residue of a loop does not let through, and expectation values come
back to the real world through the residues at the primes (agreed with the user, 22 December 2026).

**Two kinds of loop.** A wave through a loop is multiplied by an eigenvalue x of the loop's residue. For SU(2), x
solves x² − s x + 1 = 0, and modulo p the equation has a root or none.

| Kind | Modulo p | Over the real numbers |
|---|---|---|
| stretch | x = gᵐ is a number modulo p, s = gᵐ + g⁻ᵐ, and m is a whole number modulo p − 1 | x = eᵐ, s = 2 cosh m: the wave grows or dies at the rate m |
| turn | no root modulo p; x lies in the field of p² numbers, x^(p+1) = 1, a whole angle modulo p + 1 | x = e^(iθ), s = 2 cos θ: the wave turns |

The stretch number m is the mass of the loop in this language. Modulo 7, with g = 3: s = 3 + 5 = 1 has m = 1 and
s = 2 + 4 = 6 has m = 2 (two stretch classes); s = 0, 3, 4 are turns; s = ±2 is the centre. An earlier reply
called a loop with a root "passed" and one without "blocked"; the real case fixes the names the other way, since
a real eigenvalue is the one that makes the wave die.

For SU(3) the cubic x³ − a x² + b x − 1 has three roots, one root, or none. With none, the eigenvalues lie in the
field of p³ numbers and x^(p²+p+1) = 1: a turn of three. A cubic with real coefficients always has a real root,
so this third kind has no counterpart over the real numbers. It exists at every prime: 48 of 168 elements at
p = 2, and a share of 0.3077, 0.3226, 0.3158 of the group at p = 3, 5, 7 (the limit is 1/3).

**The wave.** W_G is the sum of e(β tr U/p) over the group, and W_T the same sum over the eigenvalues alone. Every
element of the group is counted.

| Group | Result | Cases |
|---|---|---|
| SU(2), p = 3 to 31 | W_G = p (stretch classes − turn classes) = p W_T | 148 of 148 waves |
| SU(3), p = 2 to 11, wave in tr U or in tr U⁻¹ alone | W_G = p³ W_T | 46 of 46 |
| SU(3), p = 2 to 11, wave e((β tr U + γ tr U⁻¹)/p) | W_G = p³ W_T + p⁴ (p − 1)(p + 2) e(−(β³ + γ³)/(βγ p)) | 157 of 157 |

- The plain term of the count, p² or p⁶, cancels. The whole sum is the term with the sign: stretches minus turns.
- That difference equals p times the sum over the stretch numbers alone, W_T = Σ_m e(β (gᵐ + g⁻ᵐ)/p). The wave
  over all loops is a sum over masses m. The real form of the same sum is ∫ e^(−2β cosh m) dm.
- The mean of the wave over the group is the mean over the stretches divided by p + 1 for SU(2) and by
  (p + 1)(p² + p + 1) for SU(3): the numbers of angles of the turns. This ratio is a whole-number formula in p. It
  does not settle to a constant, and it is not the 6.51 and 6.28 of the simulations.
- SU(3) has a term that SU(2) lacks: one pure wave of size p⁶, where the rest is of size p⁴. It is carried by the
  loops with the eigenvalue x₀ = −β/γ, on which β tr U + γ tr U⁻¹ is constant. SU(2) has tr U⁻¹ = tr U and no such
  term. By hand at p = 2, β = γ = 1: 64 + 56 − 24 − 24 = 72 = 8 · 1 + 16 · 1 · 4.

**From the primes to a real number.** K(t) = Σ_x e((x + t/x)/p) is the leftover of SU(2) at the prime p. Summed
over the waves t, at the primes from 5 to 400:

    Σ K² = p² − p − 1                                   76 of 76
    Σ K⁴ = 2p³ − 3p² − 3p − 1                           76 of 76
    Σ K⁶ = 5p⁴ − 10p³ − 9p² − 5p − 1 − p² a_p           76 of 76

with a_p = −2, −3, 6, −16, 12, 38 at p = 2 to 13, the numbers of the form 6.4.a.a. The chain to a published number
is then complete, with each link measured in this repository:

| Link | Statement |
|---|---|
| a wave over the loops of SU(2) modulo p | p K(t) |
| six leftovers together, summed over the waves | the number a_p |
| the numbers a_p at all primes | the L-function f = 6.4.a.a |
| its value at s = 2 | Z0 = 3 L(f, 2)/π² = 0.1549333902, the constant of the 4D mesh (70 digits) |
| the pole of the running of SU(3) | Λ_MS/Λ_mesh = 28.8093381395 from L(f, 2); published 28.80934(1) (`gap_lattice_targets.py`) |

For SU(3) the leftovers Kl₃ taken two and two reversed give the same form 6.4.a.a (`kloosterman_su3.py`).

**Reading.** The scale against which the gap is measured, the pole, is a value of an L-function built from the
leftovers at the primes. The gap itself is the number still to be read this way: 6.28 for SU(3), 6.51 for SU(2).
The sixth power sum has the form of the 4D mesh because six leftovers multiplied together are a sum over six
numbers and their inverses, which is the free mesh of six directions.

**Literature.** The power sums of K with their forms are known (Evans; the sixth with 6.4.a.a). The sum of a wave
over a group modulo p as p^(n(n−1)/2) times a Kloosterman sum is known for tr U alone. The term
p⁴ (p − 1)(p + 2) e(…) with tr U and tr U⁻¹ together was not searched.

**Next targets.** (1) The pure wave of SU(3): its sum over the waves, and the L-function it enters. (2) The turn of
three as the place of the gap: sums of a wave over the loops with no root, whose angles are whole numbers modulo
p² + p + 1. (3) The stretch numbers of SU(3): two whole numbers (m₁, m₂) modulo p − 1, and the wave as a sum over
them. (4) The eighth power sum of K and the power sums of the leftover of SU(3) beyond (2,2).

## The Three Kinds of Loop of SU(3) Under One Wave, and the L-Functions of Its Leftovers (2026-12-22, `three_kinds.py`)

**The question.** `wave_leftover.py` left two things that only SU(3) has: the loops whose three eigenvalues are
turned by Frobenius, and one pure wave. Each is summed here on its own and over all waves.

**The three sums.** The wave is e((β tr U + γ tr U⁻¹)/p), written on the eigenvalues x, y, z of product 1.

| Sum | Eigenvalues | Terms |
|---|---|---|
| A, the stretches | three numbers modulo p | (p − 1)² |
| B, one stretch and one turn | one number modulo p, two in the field of p² numbers | p² − 1 |
| C, the turn of three | three in the field of p³ numbers | p² + p + 1 |

**The result.** With φ = e(−(β³ + γ³)/(βγ p)), the pure wave:

    C = A − 3p φ          B = −A + 2p φ          7704 of 7704 waves, p = 5 to 43

With β or γ zero the pure wave is absent, and C = A, B = −A (528 of 528). For SU(2), with two kinds, the turn is
minus the stretch (264 of 264). By hand at p = 2 with β = γ = 1: A = 1, B = 3, C = −5, φ = 1.

- The pure wave is the difference between the stretches and the turn of three, divided by 3p. SU(2) has no room
  for such a term: its two sums are opposite.
- Summed over all waves, the pure wave holds one number, the count of cube roots of 1 modulo p (23 of 23 primes).
  That is the centre.
- All the arithmetic of the three kinds is in the one sum A.

**The levels of the action.** For the usual action, β = γ, the sum A is over the levels
x + y + z + 1/x + 1/y + 1/z = E, which is (1 + x)(1 + y)(1 + z) = E + 2. The number n_E of stretches at the level
E is p − 5 − a_p(E), with a_p(E) the number of Frobenius of a curve (an earlier section). The level E = −2, an
eigenvalue −1, is the one where the curve breaks into three lines, n = 3p − 6 (64 of 64 primes), and it is the
level of the pure wave. The turn of three has n_E + 6 loops at every other level and none at E = −2.

By hand at p = 5: the levels E = 0, 1, 2, 3, 4 hold 0, 1, 6, 9, 0 stretches, 16 in all, and 9 = 3·5 − 6 at
E = 3 = −2.

**The leftovers at the primes put together.** Sums of powers of n_E over the levels, at the primes from 5 to 317,
with s = 1 for p = 1 modulo 3 and 0 otherwise:

    Σ n²  = p³ + 2p² − (8 + 4s) p − 11 − a                                               64 of 64
    Σ n³  = p⁴ + 21p³ − (126 + 18s) p² + (151 + 68s) p + 91 + (15 − 3p) a + s c           64 of 64
    Σ n⁴  = p⁵ + 81p⁴ − (658 + 56s) p³ + (1774 + 392s) p² − (1457 + 768s) p − 671
            + (−150 + 57p − 6p²) a − b − 2d + s (4p − 20) c                               64 of 64

a, b, d are the coefficients of q^p in the forms 6.4.a.a, 6.6.a.a and 3.6.a.a, and c is that of 6.5.b.a added to
its conjugate. At p = 5: 1 + 36 + 81 = 118 = 125 + 50 − 40 − 11 − 6. Multiplied by p, these are sums over the
waves: Σ_β |A|² = p Σ n², and so on.

| Group | Leftovers taken together to reach 6.4.a.a |
|---|---|
| SU(2) | six (`wave_leftover.py`) |
| SU(3) | two |

Both groups reach the L-function f of the 4D mesh, whose value at s = 2 gives Z0 and the pole of the running.
Three and four leftovers of SU(3) bring three further forms, 6.5.b.a, 6.6.a.a and 3.6.a.a, all of level 6 or 3.
Their values are the candidates for real numbers of SU(3) that do not come from f.

**Literature.** The levels (1 + x)(1 + y)(1 + z) = E + 2 are the family of curves with a point of order 6, and
sums of powers of the numbers of Frobenius over such a family are given in general by a trace formula with forms
of level 6. The formulas here are this repository's counts; the relation of the three kinds with the pure wave
was not searched.

**Next targets.** (1) The values L(6.5.b.a, s), L(6.6.a.a, s) and L(3.6.a.a, s) at whole s against the measured
numbers of SU(3): the gap over the pole 6.28, and the ratios of the masses of the lowest states. (2) The real
form of Σ n²: the mean of the product of two loops of SU(3), as a number with 3 L(f, 2)/π² in it. (3) The same
power sums for SU(2) with one more leftover, eight, and its form 6.6.a.a, to see where the two groups part.

## The Values at Whole s of the Forms of the Leftovers of SU(3), Set Against the Gap and the Mass Ratios (2026-12-22, `leftover_values.py`)

**The question.** `three_kinds.py` left three forms that the leftovers of SU(3) build beyond the form f = 6.4.a.a
of the pole: 6.5.b.a from three leftovers, and 6.6.a.a and 3.6.a.a from four. Their values at whole s are computed
here and searched for the gap over the pole and for the ratios of the masses of the lowest states.

**Check of the limit.** L(6.4.a.a, 2) = 0.509710423366722 = π² Z0/3, with Z0 from its integral (15 digits).

**The values.** Inside the strip, to 12 digits (30 in `leftover_values.json`, with s up to 8):

| s | 6.4.a.a | 6.5.b.a | 6.6.a.a | 3.6.a.a |
|---|---|---|---|---|
| 1 | 0.221623915591 | 0.329413141079 − 0.082108090167 i | 0.603295608752 | 0.117852472515 |
| 2 | 0.509710423367 | 0.667694490591 − 0.132731577019 i | 1.036316412375 | 0.335130289985 |
| 3 | 0.729113457567 | 0.864120848879 − 0.124951518496 i | 1.157778415751 | 0.560038691049 |
| 4 | | 0.950615738010 − 0.091117331722 i | 1.136448113833 | 0.735022974438 |
| 5 | | | 1.088268090246 | 0.850363127686 |

**Patterns in s.**

- The mirror s → k − s has the sign + for 6.4.a.a, 6.6.a.a and 3.6.a.a (60 digits), and the number
  (2√2 − i)/3 of size 1 for 6.5.b.a. None of the three forms with a centre at a whole s vanishes there:
  0.5097 at s = 2, and 1.1578 and 0.5600 at s = 3.
- Two steps in s are a rational number times π² (7 of 7 relations, 25 digits):

| Form | L(s + 2) / (π² L(s)) at s = 1, 2, 3 |
|---|---|
| 6.4.a.a | 1/3 |
| 6.6.a.a | 7/36, 1/9, 2/21 |
| 3.6.a.a | 13/27, 2/9, 2/13 |
| 6.5.b.a | 7/27 + (1/54) √−2, 14/99 + (1/99) √−2 |

  A form therefore holds two independent real numbers, L(g, 1) and L(g, 2), and 6.5.b.a two complex ones. By hand:
  0.6032956 × 7 × 9.8696044 / 36 = 1.1577784 = L(6.6.a.a, 3).

**The search.** The candidate sets were fixed before the comparison, from the values inside the strip of 6.5.b.a
(its size, twice its real part, twice its imaginary part), 6.6.a.a and 3.6.a.a.

| Tier | Candidates | Number |
|---|---|---|
| 0 | a value, the completed value, their inverses, the ratio of two values of one form | 232 |
| 1 | q πʲ v and q πʲ/v, with q or 1/q in {1, 2, 3, 4, 6, 8, 9, 12} and j from −3 to 3 | 4558 |
| 2 | q πʲ v/v′ for two values of any two of the forms | 46347 |

The targets are the gap over the pole at SU(3), SU(2) and large n, 6.278(218), 6.512(641) and 6.077(302) with the
total error, and the seven ratios of SU(3), M/m(0++) from 1.437(11) to 2.135(38). A match lies within two errors.
The chance count is the mean number of matches at 2000 false targets between half and twice the true one.

| Target | Tier 0: found / chance | Tier 1 | Tier 2 |
|---|---|---|---|
| gap / pole, SU(3), 6.278 | 4 / 4.0 | 61 / 67.2 | 679 / 662.9 |
| gap / pole, SU(2), 6.512 | 17 / 11.5 | 194 / 191.0 | 1918 / 1894.0 |
| gap / pole, large n, 6.077 | 7 / 5.9 | 88 / 97.2 | 975 / 954.2 |
| 2++, 1.437 | 3 / 2.2 | 21 / 16.7 | 169 / 166.9 |
| 0−+, 1.549 | 4 / 2.9 | 18 / 23.1 | 233 / 229.3 |
| 0++ excited, 1.720 | 2 / 2.5 | 22 / 20.7 | 196 / 202.3 |
| 1+−, 1.781 | 3 / 2.3 | 17 / 20.1 | 200 / 195.4 |
| 2−+, 1.856 | 5 / 3.9 | 41 / 34.4 | 341 / 335.4 |
| 2++ excited, 1.994 | 5 / 2.0 | 13 / 18.6 | 190 / 183.7 |
| 3+−, 2.135 | 3 / 4.0 | 43 / 38.2 | 394 / 378.1 |
| all ten | 53 / 41.1 | 518 / 527.1 | 5295 / 5202.3 |

With all ten targets moved by one common factor, the totals of the false sets have the spread 12.6, 34.7 and 269,
and 17, 55 and 49 percent of the false sets have as many matches as the true one.

**Result.** The values match the gap and the mass ratios at the rate of chance in every tier. The search does not
single out a value. The closest of tier 0 at the gap of SU(3) are L(3.6.a.a, 4)/L(3.6.a.a, 1) = 6.237 and the
inverse of the completed L(6.6.a.a, 2), 6.349, among four matches where chance gives four.

**Reading.** The gap of SU(3) is known to 3.5 percent, and a set of 232 numbers already lands on it four times by
chance. A number of that accuracy is confirmed by one candidate named in advance, and not by a search. The pole
was such a candidate: its formula with L(f, 2) was derived from the running and then agreed with the published
28.80934(1) to seven digits. The gap needs the same: the form, the s and the factor fixed by the sum over the
loops before the comparison. The mass ratios, known to 1 percent, are the sharper targets for a derived candidate.

**Literature.** The relations between the values of one form inside the strip are Manin's theorem on the periods
of a form; the rational numbers above are computed here and were not looked up.

**Next targets.** (1) The s at which each form is read, from the power sums of `three_kinds.py`: a coefficient
multiplied by pʲ is the same L-function read at s − j, so Σ n³ and Σ n⁴ fix which values of 6.5.b.a, 6.6.a.a and
3.6.a.a a product of three and of four loops holds. (2) The real form of Σ n²: the mean of the product of two
loops of SU(3) as a real number with L(f, 2) in it, the first expectation value of SU(3) from the leftovers.
(3) The two candidates this gives for the ratio 2++/0++ = 1.437(11), each named before the comparison.

## One and Two Loops of SU(3) With a Character of the Level Inside: The Swap of the Levels, the Field of √−2, and a New L-Function of Degree 4 (2026-12-22, `two_loop_character.py`)

**The question.** In Cauchy's formula the power z⁻ᵏ inside the integral picks the term. `three_kinds.py` sorted the
stretches of SU(3) by the level of the action, t = (1 + x)(1 + y)(1 + z) = E + 2, with n_t stretches at the level
t, and two loops together, Σ n_t², gave the form 6.4.a.a. Here a character χ of the level goes inside the sums of
one loop and of two loops.

**Checks before counting.** At every level but t = 0, 8, −1 the count is n_t = p − 5 − a_t, with a_t the number of
Frobenius of the curve with a point of order 6, y² + (1 − c) x y − b y = x³ − b x², c = −1/(t + 1), b = c + c²
(4090 of 4090 levels, p = 5 to 199). Without a character the sums are those of `three_kinds.py`.

**The swap.** n_t = n_(−8/t) at every level (4090 of 4090). The swap exchanges the special levels in pairs: 0 with
∞ and 8 with −1. By hand at p = 7: n_t = 1, 6, 6, 0, 0, 8 at t = 1 to 6, and −8/t exchanges 2 with 3 and 4 with 5.

**The rule that follows.** With P(χ) = Σ_t χ(t) (a_t² − p), the swap gives P(χ) = χ(−8) times the conjugate of
P(χ): 145 of 145 cases for the characters of order 2, 3, 4 and 6, p below 300. For the square character η this
reads P = η(−2) P, so the sum is 0 at every prime where −2 is not a square (33 of 33 primes p = 5, 7 modulo 8).
By hand at p = 7, one loop: a_t = −4, −4, 2, 2 at t = 2, 3, 4, 5 and η = +, −, +, −, so Σ η(t) a_t = 0. The swap
pairs equal counts with opposite characters. For the character of order 3 the sum P is a whole number.

**One loop with the square character.** Σ_t η(t) a_t = −η(−1) c_p, with c_p the coefficient of 8.3.d.a (166 of
166 primes from 5 to 997). The number of Frobenius is η(−1) c_p, which is the form 32.3.d.a, of weight 3, with
the symmetry of √−2: c_p = 0 unless p = a² + 2b².

**Two loops with the square character.** The sums over the fields of p and of p² numbers give four numbers of
Frobenius of size p^(3/2) at each prime, and the sum over p³ numbers, predicted from them, is found at p = 11 and
17 (2 of 2: −50904 and 476388).

| p | Trace | Second coefficient | The two whole sums |
|---|---|---|---|
| 5 | 0 | −74 | |
| 7 | 0 | −146 | |
| 11 | 24 | 2230 | 36, −12 |
| 13 | 0 | 2374 | |
| 17 | 36 | 934 | 114, −78 |
| 19 | 104 | 11238 | 124, −20 |
| 41 | 564 | 208150 | 378, 186 |
| 43 | −40 | 154230 | 52, −92 |

- Where −2 is a square the four numbers are two pairs, each with product p³ and a whole sum, A and B (80 of 80
  primes below 1000), and A − B is a multiple of 48 (80 of 80). By hand at p = 11:
  1 − 24T + 2230T² − … = (1 − 36T + 1331T²)(1 + 12T + 1331T²).
- A and B differ in size, and at p = 7 the factor 1 − 146T² + 7⁶T⁴ would need a coefficient 8√13. The four numbers
  are therefore not those of two forms with whole coefficients. They are the numbers of one object of degree 2
  over the field Q(√−2): at a prime p = a² + 2b², which has two primes above it in that field, A belongs to one
  and B to the other.
- The LMFDB holds no L-function of degree 4 and weight 3 with these factors, at 5, 7, 11, 13 or at 5 and 7 alone.

**The L-function.** The factor at 3 comes from counts over 3, 9, …, 729 numbers: the sums are xᵏ + yᵏ + 3ᵏ with
x + y = −4 and x y = 27 (6 of 6), the factor (1 + 4T + 27T²)(1 − 3T). The factor at 2 is 1. With the factors at
the primes to 997 the mirror symmetry s → 4 − s holds for the conductor 3072 = 2¹⁰ · 3 and for no other 2ᵃ 3ᵇ
tried (32 bits against 8 for the next at low precision; 61 bits at high precision). The sign is +.

    L(V, 1) = 7.878013854216353      L(V, 2) = 1.619851670987847 (the centre)      L(V, 3) = 0.999205948818350

| Entry | Value |
|---|---|
| family | two loops of SU(3) at one level t, with the square character of t |
| degree and size | 4 numbers per prime, of size p^(3/2) |
| group | the swap t → −8/t with the character: the field Q(√−2) |
| conductor | 3072 = 2¹⁰ · 3 |
| mirror sign, value at the centre | +, 1.6199; no zero |
| in the LMFDB | no: recorded as new |

**A character of the eigenvalues.** With the square character of one eigenvalue in place of the level, Σ_t n_t(χ)²
is 5, 41, 157, 201, 405, 657 at p = 5 to 19, the same for the three square characters (15 of 15 primes), and near
1.9 p². Its pieces were not separated.

**The comparison.** The candidates were named before the values were computed: the two loops with the character
at the centre and at s = 3, alone and over the plain two loops (6.4.a.a at the same s), and the one loop at
s = 1 and 2, each with its inverse.

| Candidate | Value | From 6.278(218) | From 1.437(11) |
|---|---|---|---|
| L(V, 2) | 1.619852 | 21 errors | 17 errors |
| L(V, 3) | 0.999206 | 24 | 40 |
| L(V, 2) / L(f, 2) | 3.177984 | 14 | 102 |
| L(V, 3) / L(f, 3) | 1.370440 | 23 | 6.1 |
| L(32.3.d.a, 1) | 1.009837 | 24 | 39 |
| L(32.3.d.a, 2) | 1.121647 | 24 | 29 |

Matches within two errors: 0 of 24. The square character of the level does not give the gap over the pole or the
ratio 2++/0++.

**Reading.** The plain sums of SU(3) hold one field, Q(√−3), the field of the centre. A character of the level
brings a second, Q(√−2), through the swap of the levels: the swap multiplies the character by η(−2), so the sum
lives where −2 is a square. One loop then leaves a form with that symmetry, and two loops leave an object over
that field which is not in the tables. In the terms of the search this is a candidate new element.

**The swap as a duality.** The level of the identity is (1 + 1)³ = 8 and the level of the three elements of the
centre is (1 + ω)³ = −1, and 8 × (−1) = −8: the swap exchanges the identity with the centre. Its fixed levels,
t² = −8, are not real numbers. The free square net x + 1/x + y + 1/y = E has the same kind of swap, E → 16/E (4090
of 4090 levels, p = 5 to 199), and its fixed levels are E = ±4, the points where the free field is massless.

| System | Swap | Exchanges | Fixed levels |
|---|---|---|---|
| free field, square net | E → 16/E | 0 with ∞ | E = ±4, real: the massless points |
| SU(3), one loop | t → −8/t | 0 with ∞, the identity with the centre | t = ±2√−2, not real |

Two further swaps hold up to a sign (p = 11 to 199): t → (8 − t)/(1 + t) gives a → (−3/p) a, and so does its
product with the first, t → 8(t + 1)/(t − 8): 8168 of 8168 cases in size and 7408 of 7408 in sign. The first exchanges ∞ with the centre's level −1 and 0 with the identity's level 8,
and its fixed levels are t = 2 and −4, which are real. The three swaps move the four special levels 0, ∞, 8, −1 in
every possible pairing. The point of order 6 on the level curve is a point of order 2 and one of order 3: the swap
with −8 divides by the first, and the swap with the sign (−3/p) divides by the second, the order of the centre.

**Literature (one search on this date).** Forms on the covers of the curve of the family with a point of order 6
are studied as forms of groups that are not congruence groups, with pieces of degree 4 that split over a quadratic
field (Atkin, Li, Long and Yang; Fang, Hoffman, Linowitz, Rupinski and Verrill, in weight 3). The case here, the
double cover in weight 4 with Q(√−2) and the conductor 3072, was not found.

**Next targets.** (1) The characters of order 3, 4 and 6 of the level: their factors, fields and L-functions, by
the same route. (2) The object over Q(√−2) named as a form over that field: its level there, of norm 48, and
A − B as a sum over the levels with t^(p+1) = −8. (3) A character that is forced by the loop and not chosen: the
character of the centre on the eigenvalues, with the level left free. (4) Three loops with the square character.

## The Closed Word a b a⁻¹ b⁻¹ and the Series of the Dimensions of the Solutions: 1/d² per Closed Word, and Zero for SU(3) at s = −1 (2026-12-22, `closed_word_series.py`)

**Source of the equations.** With the step taken in the group, D f = 0 reads f(gx) = ρ(g) f(x), which for
x d/dx − k is Euler's relation, so the solutions are the representations and D⁻¹(0) is the list of the characters.
Frobenius's formula for the closed words is N_h(c) = |G|^(2h − 1) Σ_χ χ(c)/χ(1)^(2h − 1), the number of h-fold
products of closed words equal to c. Sign and limit: for a commuting group every χ(1) is 1 and the formula gives
|G|^(2h) at the identity, every case; for the permutations of three at h = 1 it gives 18, 9, 9 and 0, as counted.

**The closed word, measured.**

| Group | Case | Measured | Formula |
|---|---|---|---|
| gear modulo 7 | closed words of all 36 pairs | 1 in every case | 1 |
| permutations of three | one closed word, character of dimension 2 | sum 18 over 36 pairs | 36/2 |
| permutations of three | two closed words, the same character | sum 162 over 1296 cases | 1296/8 |
| permutations of three | two closed words equal to the identity | 486, and 486/216 = 9/4 | 1 + 1 + 1/4 |
| SU(3), 4,000,000 random pairs | one closed word, the three | 0.33409(42) | 1/3 |
| SU(3) | one closed word, the eight | 0.12436(61) | 1/8 |
| SU(3) | two closed words, the three | 0.03716(36) | 1/27 = 0.03704 |
| SU(3) | two closed words, the eight | 0.00202(50) | 1/512 = 0.00195 |

Each further closed word multiplies the mean of a character of dimension d by 1/d²: the rate is 2 log d, which
is 0 for the vacuum and for every solution of a commuting group, log 9 for the three and log 64 for the eight.

**The series.** Z(s) = Σ_χ χ(1)^(−s), with s = 2h − 2 for h closed words that multiply to the identity. For SU(2)
it is ζ(s). For SU(3) it is Σ (ab(a + b)/2)^(−s) over a, b ≥ 1: 1.3564574160 at s = 2 by the direct sum to
a, b = 6000, against 4π⁶/2835 = 1.3564574160, and 1.0892073980 at s = 3.

**The continuation in s.** ω(s) = Σ (ab(a + b))^(−s) = Z(s)/2ˢ is the contour integral of
Γ(s + z) Γ(−z)/Γ(s) · ζ(s − z) ζ(2s + z). The contour is moved to the line Re z = 8.5 across the poles at
z = 0, …, 8 and at z = s − 1, and the values at whole s are means over a circle of radius 0.1 round the point,
16 points.

| Check | Formula | Reference |
|---|---|---|
| ω(1) | 2.40411383 | 2 ζ(3) = 2.40411381 |
| ω(2) | 0.3391143539948164 | π⁶/2835 = 0.3391143539948164 |
| ω(3) | 0.136150924754 | direct sum 0.136150924754 |

| s | ζ(s) | Z of SU(3) |
|---|---|---|
| 0 | −0.5 | 0.33333333335 |
| −1 | −0.0833333 | 7 × 10⁻¹⁵ |
| −2 | 0 | 3 × 10⁻¹⁶ |
| −3 | 0.0083333 | 4 × 10⁻¹⁹ |

| Pole of Z of SU(3) | Residue | Closed Form |
|---|---|---|
| s = 2/3 | 2.80436421 | 2^(2/3) Γ(1/3)³/(2π√3), 8 digits |
| s = 1/2 | −2.06525315 | √2 ζ(1/2), 8 digits |
| s = −1/2 | −0.00075280 | (1/√2) · (−⅛) ζ(−5/2), by hand to 3 digits |
| s = −3/2 | −0.0000221368 | not named |

By hand at s = 0: ζ(0)² + 2 · (−½) ζ(−1) = 1/4 + 1/24 + 1/24 = 1/3. At s = −1 the terms are ζ(−1) ζ(−2) twice and
ζ(−4)/12 twice, all zero.

**The closed word of SU(2) by class.** Σ_d χ_d(θ)/d = (π − θ)/(2 sin θ); at θ = π/2 it is Leibniz's series,
0.7853957 after 200,000 terms against π/4 = 0.7853982. The density of the angle of the closed word is
(π − θ) sin θ/π. Over 2,000,000 random pairs the mean angle is 1.27330(44) against 4/π = 1.27324, and the
eight equal bins of θ lie at 0.89, 0.78, −0.50, −1.25, −0.99, 0.76, 1.11 and 1.46 errors from the formula
(8 of 8 within two).

**The target that failed.** The series of SU(3) at s = −1 was to show the 4 and the 3 of the running. It is zero
there. The −1/3 of 11/3 = 4 − 1/3 is 4 ζ(−1) = −2 ζ(2)/π² in the series of SU(2), the group of the spin, and the
colour group enters the running as the factor 3 of the eight. The entry is in `TRIED.md`.

**Next targets.** (1) The weight e(trace/p) inside each closed word, character by character: the factor 3 of the
eight is of the second order in the weight. (2) Z(s) for the groups modulo p, assembled over the primes. (3) The
closed word of SU(3) by class, as a polynomial in the two angles.

## Whether the Characters Fix the Solutions of D f = 0, and the Closed Word Class by Class (2026-12-22, `solutions_by_character.py`)

**The question (user).** Whether the solutions of D⁻¹(0) of the geometric covariant derivative for SU(3) are
determined by its characters.

**Source of the equations.** With the step taken in the group, D f = 0 reads f(gx) = ρ(g) f(x), and its
solutions are the d² entries of ρ, with d the dimension. The character χ is the sum of the diagonal entries. The
sum (P_χ f)(x) = χ(1)/|G| Σ_g χ(g) f(g⁻¹x) uses the character alone. Sign and limit: for the gear modulo p it is
the Fourier coefficient of f at the charge k, and for the vacuum it is the mean of f.

**The group of 168 inside SU(3).** The arrays of three rows with entries modulo 2 and determinant 1 form a
group of 168 elements that sits inside SU(3). Its characters were found from the products of its classes alone.

| Class (Order) | Size | 1 | 3 | 3 Mirror | 6 | 7 | 8 | Closed Words Counted | From the Characters |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 1 | 1 | 3 | 3 | 6 | 7 | 8 | 1008 | 1008 |
| 2 | 21 | 1 | −1 | −1 | 2 | −1 | 0 | 88 | 88 |
| 3 | 56 | 1 | 0 | 0 | 0 | 1 | −1 | 171 | 171 |
| 4 | 42 | 1 | 1 | 1 | 0 | −1 | 0 | 256 | 256 |
| 7 | 24 | 1 | (−1 + √−7)/2 | (−1 − √−7)/2 | −1 | 0 | 1 | 105 | 105 |
| 7, mirror | 24 | 1 | (−1 − √−7)/2 | (−1 + √−7)/2 | −1 | 0 | 1 | 105 | 105 |

The sum P_χ is a projector for each character (error 4 × 10⁻¹⁶), its block holds 1, 9, 9, 36, 49 and 64
functions, and the six blocks add to the identity on all 168 functions (6 of 6). The number of pairs (a, b)
with a b a⁻¹ b⁻¹ equal to a given element, counted over all 28,224 pairs, equals 168 Σ_χ χ(c)/χ(1) on every class
(6 of 6). By hand at the turn of seven: 168 (1 − 1/6 − 1/6 − 1/6 + 0 + 1/8) = 105. The three and its mirror have
the same character on four classes and differ on the two turns of seven.

**SU(3).** The function g₁₁ g₂₂ was split at three random elements, with 4,000,000 random elements in each sum.
The character of the six returns (g₁₁g₂₂ + g₁₂g₂₁)/2, the character of the mirror three returns
(g₁₁g₂₂ − g₁₂g₂₁)/2, and the characters of the three and of the eight return zero (12 of 12 within 1.2 errors).

**What the character fixes.** It fixes the block of d² solutions and every count that does not depend on the
gauge. It does not fix which function inside the block: ρ and h ρ h⁻¹ have the same character, and that freedom
is the choice of gauge.

**The closed word of SU(3) class by class.** For the class with eigenvalues e(x₁), e(x₂), e(x₃), x₁ + x₂ + x₃ = 0,
u = x₁, v = x₁ + x₂, and {·} the fractional part,

    Σ_χ χ(c)/χ(1)  =  2π³ R(u, v) / Π sin π(xᵢ − xⱼ)
    R  =  B₁({u − v}) (B₂({v}) − B₂({u}))/2 + (B₃({u}) + B₃({v}))/6

with B₁, B₂, B₃ the Bernoulli polynomials and the product over the pairs 12, 23, 13. R is the sum of two
residues at the origin,

    R  =  Res_{z₂ = 0} Res_{z₁ = 0}  (e^({u − v} z₁ + {v} z₂) + e^({v − u} z₁ + {u} z₂)) / (z₁ z₂ (z₂ − z₁)(e^(z₁) − 1)(e^(z₂) − 1))

checked exactly at three classes (3 of 3). The factors z₁, z₂ and z₂ − z₁ are the three factors of the dimension
ab(a + b)/2, and the zeros of e^z − 1 are the characters. For SU(2) the same statement is
Σ_d sin(dθ)/d = −π Res_{z = 0} e^(xz)/(z(e^z − 1)) at θ = 2πx: at the turn of four the residue is −1/4 and the sum
is Leibniz's π/4.

| Check | Result |
|---|---|
| coefficients of (2πi)³ R against 1/(mn(m + n)), 12 pairs (m, n), three of them with coefficient 0 | 12 of 12, to 6 digits |
| mean of the density over the group | 0.99992, against 1 |
| 4,000,000 random pairs, nine bins of the real part of the trace of the closed word | 8 of 9 within two errors, the ninth at 2.13 |
| direct sum over the characters with three closed words, five classes | 5 of 5, to 12 digits |

**Classes of finite order.** A class of order N is a cocharacter t ↦ (tᵐ, tⁿ, t^(−m−n)) read at a number t of
order N.

| Class | One Closed Word, Σ χ(c)/χ(1) | Value |
|---|---|---|
| SU(2), (i, −i) | L(1, χ₋₄) | π/4 |
| SU(2), (ω, ω²) | L(1, χ₋₃) | π/(3√3) |
| SU(3), turn of three (1, ω, ω²) | (4/3) L(3, χ₋₃) | 16π³/(243√3) = 1.178698 |
| SU(3), (1, i, −i) | 2 L(3, χ₋₄) | π³/16 = 1.937892 |
| SU(3), (1, t, 1/t) with t of order 6 | 5 L(3, χ₋₃) | 4.420119 |
| SU(3), turn of seven (t, t², t⁴) | (1/2) L(3, χ₋₇) | 16π³/(343√7) = 0.546672 |
| SU(3), near the centre element (ω, ω, ω) | 1/3 | 0.33333356 at distance 10⁻⁴ |

By hand at the turn of three: the character is 1 where a ≡ b ≡ 1 modulo 3, −1 where a ≡ b ≡ 2, and 0 otherwise,
so the sum is 1 − 1/8 + 2/10 − 2/35 + 2/28 + 1/64 − ⋯; it is 1.17664 summed to a + b = 400, against 1.17870.

For SU(2) the series in the number of closed words is a Dirichlet L-function: Σ_d χ_d(c) d^(−s) is L(s, χ₋₄) at
the turn of four and L(s, χ₋₃) at the turn of three. For SU(3) it is not: with three closed words the ratio to
L(9, χ) is 2432/2427, 1488/1385, 7625/6472 and 8424/8831 at the four classes above. The series of SU(3) has no
product over primes: the dimensions 3 and 10 occur twice each and the dimension 30 does not occur.

**Reference.** The count by class is Witten's volume of the flat connections on a torus with one hole (1991),
and its evaluation by residues is due to Szenes (1998). The L-values at the classes of finite order follow from
it; they were not searched for in the literature.

**Next targets.** (1) The weight e(trace/p) inside each closed word, now a sum over the classes with the density
above. (2) The two-variable residue with the weight inside, to see which pole the weight adds. (3) The same
table for the group of arrays modulo 3 and modulo 5, where the cocharacters are whole numbers modulo p − 1.

## The Weight e(trace/p) Inside the Closed Word: the Factor of Each Character, and the Whole Numbers 3 and 8 in the Vacuum's (2026-12-22, `closed_word_weight.py`)

**Source of the equations.** The groups are the arrays of n rows with entries modulo p and determinant 1, n = 2
for SU(2) and n = 3 for SU(3), as in `group_mod_p.py`. The sum over all pairs (a, b) of w(c) ρ(c), with
c = a b a⁻¹ b⁻¹ and w = e(β trace/p), is a number on each solution ρ:

    λ_χ(β) = 1/(χ(1) |G|²) Σ_c N(c) w(c) χ(c),        N(c) = the number of pairs with closed word c

Sign and limit: with the weight removed λ_χ is 1/χ(1)², to 4 × 10⁻¹⁵ in all 14 groups. The classes are the orbits
of g → h g h⁻¹, N(c) is a direct count, and the characters come from the products of the classes: Σ d² = |G| and
the closed word from the characters equals the count on every class, in all 14 groups (SU(2) at ten primes from 5
to 37, SU(3) at 2, 3, 5 and 7; the last has 5,630,688 elements and 64 classes).

**One wave.** τ_χ = 1/χ(1) Σ_g e(β trace(g)/p) χ(g) is the wave summed over the group with the solution inside. For
SU(2) the vacuum's is p times the Kloosterman sum K(β) = Σ_x e(β(x + 1/x)/p), and the solution of dimension p
has the same τ as the vacuum. For SU(3) the solutions of dimension p² + p and p³ have the same τ as the vacuum.

**The closed word with the weight.** Every factor is of one size: |G| λ_χ is of the order p^(3/2) for SU(2) and p⁴
for SU(3), for every character, where without the weight it is |G|/d². The vacuum's factor is the sum over the
levels, |G| λ₀ = Σ_t e(βt/p) n(t), with n(t) the number of pairs whose closed word has trace t, divided by |G|.

SU(2), ten primes, with (·/p) the square character and g the Gauss sum Σ (x/p) e(x/p):

    n(t) = p² + 1 + p [3 ((t − 2)/p) + ((t² − 4)/p)] − p [t = 2]
    |G| λ₀ = p K(β) + 3 p (β/p) g e(2β/p) − p e(2β/p)                    (182 of 182 waves)

By hand at p = 5, β = 1: K = 2 + 2 cos 144° = 0.382 and g = √5, so |G| λ₀ = 1.91 + (15√5 − 5) e(2/5) =
−21.18 + 16.78 i, as counted over the 14,400 pairs. The solution of dimension 5 has the same one-wave sum 1.91
and the closed-word factor −7.49 − 1.00 i.

SU(3), with m(t) the number of elements of trace t, so that τ of the vacuum is Σ_t e(βt/p) m(t):

    n(t) − m(t) = p² [(p − 2) + p(p − 1) (((t − 1)² − 4)/p) + p [t = 3] + c p (p [t = 3] − 1)]
    |G| λ₀ = τ₀ + p³(p − 1) e(β/p) K(β) + p³(1 + c p) e(3β/p)
    c = 8 where p = 1 modulo 3, and 0 elsewhere

The levels were counted in one pass over the group at p = 5, 7, 11 and 13 (372,000 to 810,534,816 elements):
36 of 36 levels match, and the one-pass count agrees with the count over the classes at p = 5 and 7. K is the
Kloosterman sum of SU(2), which enters through the classes with eigenvalues (1, x, 1/x).

**The sizes.** Mean over the waves β of |G λ_χ|², in units of p³ for SU(2) and p⁸ for SU(3).

| Group | Vacuum | The Other Characters | Cases With a Character Above the Vacuum |
|---|---|---|---|
| SU(2), p = 37 | 9.83 | 0.98 to 1.03; 2.02 and 2.04 for the four of half dimension | 6 of 1440 |
| SU(2), ten primes | 8.30 at p = 5 rising to 9.83 | | 38 of 5068 |
| SU(3), p = 5 | 5.86 | 0.64 to 1.47 | 42 of 116 |
| SU(3), p = 7 | 70.18 | 0.15 to 3.44 | 0 of 378 |

For SU(2) the vacuum's mean square tends to 1 + 3² = 10 and the others' to 1. For SU(3) at p = 7 it is 8² and
smaller terms. The mean over the waves of log |λ₀/λ_χ| is 1.46 for the characters of dimension p ± 1 of SU(2) at
p = 37 (1.32 at p = 11), and for SU(3) at p = 7 it runs from 1.62 (dimension 96) to 3.53 (dimension 56).

**What the numbers are.** The term with 3 for SU(2) and the term with 8 for SU(3) carry the phase of the wave at
the identity, e(2β/p) and e(3β/p). For SU(3) the term is present where the group modulo p has its centre of three
elements, and 8 is the number of classes the group gains there (p² + p + 8 against p² + p). The numbers 3 and 8
are also the numbers of directions of SU(2) and SU(3). No other character has such a term: their factors stay
within a few percent of the one-wave sums in the mean square.

**What fails.** At the primes where SU(3) modulo p has no centre the term with 8 is absent, and the vacuum stands
above the others only by the Kloosterman term of SU(2): at p = 5 a character exceeds the vacuum in 42 of 116
cases. The sizes are pure numbers and carry no scale.

**Reference.** The count n(t) for SU(2) is the count of points of x² + y² + z² − xyz − 2 = t found in
`group_mod_p.py`. The formula for SU(3) was not searched for in the literature.

**Next targets.** (1) The levels of SU(3) at p = 17, 19 and 23, to test the formula on more primes of both kinds.
(2) The same count for arrays of four rows, where the prediction is 15 at the primes that are 1 modulo 4.
(3) Two closed words multiplied: λ₀² against λ_χ², and the L-function that the vacuum's extra term builds over the
primes. (4) The ratios of log |λ₀/λ_χ| between the characters of SU(3) at a second prime with the centre, p = 13.

## The Characters of SU(3) as the Whole Numbers of Q(ω): The Norm as the Value of D², and the Entries of Two L-Functions (2026-12-22, `character_field.py`)

**The question (user).** The clues and the machinery of the gauge thread had become untidy, and the user asked for
the essence. The statement tried: the characters of SU(3) are the whole numbers of the field Q(ω), and the size
of a character is its norm, not its dimension.

**Where the field comes from.** A solution of D f = 0 is a sum of terms x^m₁ y^m₂ z^m₃. Since x y z = 1 the
exponents count up to the addition of (1, 1, 1), and since 1 + ω + ω² = 0 the number m₁ + m₂ω + m₃ω² ignores that
addition. The label (a, b), a, b ≥ 1, is the number a + b (1 + ω), of norm a² + ab + b², taken up to the six
units. The numbers with b = 0 are the plain whole numbers and are the walls, where no solution lies.

**Measured.**

| Statement | Test |
|---|---|
| D² on a term gives 2/3 of the norm | 2197 of 2197 terms with exponents from −6 to 6 |
| the Casimir number of (a, b) is the norm over 3, less 1 | 1600 of 1600 labels up to 40 |
| Σ (a² + ab + b²)⁻ˢ = ζ(s) L(s, χ₋₃) − ζ(2s) | 30 digits at s = 2, 3, 4: 0.2028677217730112 at s = 2 |
| the solutions without charge: 3⁻ˢ ζ(s) L(s, χ₋₃) − 9⁻ˢ ζ(2s) | 9, 16 and 23 digits at s = 2, 3, 4 (the direct sum converges slowly at s = 2) |
| the number of solutions of norm n is Σ over d dividing n of χ₋₃(d), less 1 at a square | 3000 of 3000 |
| the number of solutions of norm up to 10⁶ | 603,593, against L(1, χ₋₃) · 10⁶ = 604,600; the difference is the walls |
| x² + x + 1 has a root modulo p, p = 1 modulo 3, and a solution of norm p exists: the three agree | 166 of 166 primes from 5 to 997 |
| the entry of y² = x³ − 1 at p = A² + 3B², A = 1 modulo 3, is χ₋₄(p) 2A | 80 of 80 primes |
| the coefficient of η(3z)⁸ at p is 2(A³ − 9AB²), the cube of A + B√−3 plus the cube of its mirror | 80 of 80 |
| coefficient² + 108 d² = 4p³, with d the dimension of the solution of norm p | 80 of 80 |
| both entries are zero at p = 2 modulo 3 | 86 of 86 |

| p | Solution of Norm p | Dimension | A | Entry of y² = x³ − 1 | Coefficient of η(3z)⁸ |
|---|---|---|---|---|---|
| 7 | (2, 1) | 3 | −2 | 4 | 20 |
| 13 | (3, 1) | 6 | 1 | 2 | −70 |
| 19 | (3, 2) | 15 | 4 | −8 | 56 |
| 31 | (5, 1) | 15 | −2 | 4 | 308 |
| 37 | (4, 3) | 42 | −5 | −10 | 110 |

**By hand.** The vacuum (1, 1) is √−3 up to a unit, of norm 3 and Casimir number 0. The three (2, 1) is −2 + √−3,
of norm 7 and Casimir number 4/3. The eight (2, 2) is 2√−3, of norm 12 and Casimir number 3. At p = 7 the curve
y² = x³ − 1 has the points x = 1, 2, 4 with y = 0 and the point at infinity, so the entry is 7 + 1 − 4 = 4, and
400 + 108 · 9 = 1372 = 4 · 7³.

**Reading.** The dimension of a solution does not multiply and the norm does, so the series by norm has an Euler
product and the primes of SU(3) in this sense are the primes of Q(ω). Frobenius z → zᵖ leaves ω where
p = 1 modulo 3 and swaps ω and ω² where p = 2 modulo 3, with the characteristic equations (1 − T)² and 1 − T² of
the permutation of the two roots. The dimension and the form η(3z)⁸ are the difference and the sum of one cube.
The sign χ₋₄(p) in the entry of the curve is Frobenius on the unit I. The product of two solutions as numbers is
not the product of two representations, and its meaning for the system is open.

**Literature (from memory, not searched on this date).** The series of the norms is the zeta function of Q(ω),
and the two entries are the L-functions of characters of Q(ω) with complex multiplication, which are classical.
The reading of the labels of SU(3) as these numbers, with the dimension as half of a cube, was not searched for.

**Next targets.** (1) The side of the classes: Frobenius on the eigenvalues of a class with whole a and b, its
L-function, and the mass as the logarithm of a stretch. (2) The meaning of the product of two solutions as
numbers. (3) The same reading for the spin group of 4D, whose labels are the whole numbers of Q(I).

## The Side of the Classes: Frobenius on the Eigenvalues of a Whole Class, Its L-Function, and a Mass With a Gap (2026-12-22, `class_field_mass.py`)

**The question (user).** Whether a mass comes out of the whole numbers, conductors and poles of the field
extension, and whether an L-function comes out of this side from Frobenius and the characteristic equation.

**The objects.** A class of arrays of three rows with whole entries and eigenvalues of product 1 has the
characteristic equation x³ − a x² + b x − 1, with a the trace and b the trace of the inverse. Its eigenvalues
generate a field extension, of discriminant D. In the vocabulary of this thread a stretch is an eigenvalue e^m,
and the mass of the class is the sum of log |x| over the eigenvalues larger than 1. Frobenius at p leaves the
three eigenvalues, swaps two or turns all three, according to 3, 1 or 0 roots modulo p, with the characteristic
equations (1 − T)³, (1 − T)(1 − T²) and 1 − T³. With the factor 1 − T of ζ(s) removed and T = p⁻ˢ, the product
over the primes is the L-function L of the class.

**Measured, on the 3721 classes with a and b from −30 to 30.**

- Five classes have mass 0: (3, 3), (−1, −1), (0, 0), (1, 1) and (2, 2), of order 1, 2, 3, 4 and 6. These are the
  five mild sources of `gap_two_ends.py`. Mass 0 and finite order agree at 3721 of 3721 classes.
- The smallest mass above 0 is 0.2811995743, at (0, −1) and its inverse (−1, 0), with the equation x³ − x − 1 and
  the eigenvalue 1.3247. No class has a mass between 0 and 0.2812.

**Measured, on the 164 classes with mass and a, b from −6 to 6.**

| Statement | Test |
|---|---|
| L(1), computed from the mirror symmetry of L, equals the class number formula | 164 of 164 to 9 digits |
| the mass is a whole multiple k of the regulator R, for the classes with one independent mass | 102 of 102 |
| mass = k √\|D\| L(1)/(2π h) with a turn, and k √D L(1)/(2h) for two rows with two stretches | 102 of 102 |
| the product of the factors of Frobenius over the primes below 10⁶ gives L(1) | 5 of 5 classes, relative difference from 1.2 · 10⁻⁶ to 1.5 · 10⁻⁴ |
| the bad primes of L lie among the primes at which eigenvalues coincide | 164 of 164 |
| the two sets of primes are equal | 153 of 164 |
| the entries of the class (0, −1), the number of roots modulo p less 1, are the coefficients of η(z) η(23z) | 429 of 429 primes below 3000 |

Here h is the class number. The 62 classes with three stretches have two independent masses, and for them L(1)
is 4hR/√D with R the area that the logarithms of the units span.

| Class | Equation | Mass | D | k | L(1) |
|---|---|---|---|---|---|
| (0, −1) | x³ − x − 1 | 0.28120 | −23 | 1 | 0.36841 |
| (1, 0) | x³ − x² − 1 | 0.38225 | −31 | 1 | 0.43136 |
| (−2, 0) | (x + 1)(x² + x − 1) | 0.48121 | 5 | 1 | 0.43041 |
| (2, 1) | x³ − 2x² + x − 1 | 0.56240 | −23 | 2 | 0.36841 |
| (−1, 1) | x³ + x² + x − 1 | 0.60938 | −44 | 1 | 0.57722 |
| (−2, 1) | x³ + 2x² + x − 1 | 0.76449 | −31 | 2 | 0.43136 |
| (0, 2) | x³ + 2x − 1 | 0.79099 | −59 | 1 | 0.64703 |
| (−1, −2) | x³ + x² − 2x − 1 | 0.80959 | 49 | two masses | 0.30026 |

**By hand.** The class (4, 4) has the equation (x − 1)(x² − 3x + 1), the eigenvalue (3 + √5)/2 and the mass
0.9624. Its L-function is L(s, χ₅), and 1 − 1/2 − 1/3 + 1/4 + 1/6 − 1/7 − ⋯ = 0.4304. The conductor is 5, and
√5 × 0.4304 = 0.9624 (k = 2, h = 1). For (0, −1): √23 × 0.36841/(2π) = 0.28120.

**Reading.** On the side of the classes the mass is a real number and it has a gap: a whole class is of finite
order, with turns alone and mass 0, or it has a stretch of mass at least 0.2812. The mass is read from the
L-function that Frobenius builds: it is the value at s = 1 in the unit √|D|, the square root of the conductor,
times a ratio of whole numbers, with the factor 2π where the class has a turn. The masses 0.5624 and 0.7645 are
twice 0.2812 and 0.3822: a class that is the square of another has twice its mass and the same L-function. A
class of SU(3) itself has turns alone, so its whole classes are the five of mass 0; the mass sits in the
stretches. The norm of `character_field.py` is the size on the side of the characters and comes in whole steps;
the mass here is the size on the side of the classes.

**What this is not.** It is the group with whole entries and no wave, so it is not the gap of the 4D field, and
the number 6.28(4) of the simulations is not compared. The factor 2π of the turn is the constant named on
22 December as a candidate for the gap over the pole; no link is shown.

**Reference, used as a check.** L(1) is Dirichlet's class number formula. Mass 0 means finite order by
Kronecker's theorem (1857), and 0.2812 is the smallest mass of an equation that is not its own mirror by Smyth's
theorem (1971). For arrays of more rows the existence of a smallest mass is Lehmer's question, which is open.
The identification with η(z) η(23z) is classical. The reading as the mass of a class of a gauge group, with the
square root of the conductor as its unit, is this repository's.

**Next targets.** (1) The eleven classes where a prime of coinciding eigenvalues is not a bad prime. (2) The
classes with a and b whole numbers of Q(ω), the field of the characters, where the two sides meet. (3) The wave
e(β trace/p) summed over the whole classes, with the mass in the exponent. (4) Arrays of two rows, where the
masses are the logarithms of the units of the fields of √D and the primitive classes are counted by their mass.

## Where the Two Sides Meet: The Classes of the Form of SU(3) With the Trace in Q(ω), and the Gap as a Quotient of Two Values at s = 1 (2026-12-22, `class_field_omega.py`)

**The question.** The characters of SU(3) are the whole numbers of Q(ω) (`character_field.py`), and a whole class
has a mass that is read from the L-function of Frobenius on its eigenvalues (`class_field_mass.py`). Here the
trace of the class, which is the character of the three at the class, is itself a whole number of Q(ω).

**The objects.** A class of SU(3) has the equation x³ − a x² + ā x − 1, with ā the mirror of the trace a. For
a = m + nω the equation times its mirror has whole coefficients and degree 6. Its eigenvalues are x, a number u
of size 1, and 1/x̄: one stretch, its mirror and one turn. The mass is log |x|.

**Measured, on the 625 traces with m and n from −12 to 12.**

- Thirteen classes have mass 0: the traces 0; 1, ω, ω²; −1, −ω, −ω²; 2, 2ω, 2ω²; 3, 3ω, 3ω². They are the five
  classes of order 3, 4, 2, 6 and 1 multiplied by the centre, and they are the whole traces inside the curve of
  equal eigenvalues, the classes of SU(3) itself. Mass 0 and finite order agree at 625 of 625.
- The smallest mass above 0 is 0.673688674164692, at the six traces of norm 3: √−3 times a unit, the number of
  the vacuum.

| Mass | Norm of the Trace | Traces |
|---|---|---|
| 0.67369 | 3 | 6 |
| 0.93396 | 7 | 6 |
| 0.96242 | 4 and 16 | 6 |
| 1.14622 | 13 | 6 |
| 1.15670 | 7 | 6 |
| 1.31696 | 9 and 25 | 6 |
| 1.31812 | 12 | 6 |
| 1.34738 | 21 | 6 |

The level 1.34738 is twice the first: the square of the lightest class has the trace −3 + 2√−3 of norm 21, the
number of the vacuum times the number of the three.

**The lightest class.** With a = √−3 the equation times its mirror is x⁶ + 3x⁴ + 4x³ + 3x² + 1, and its field is
Q(ω, ∛2), the field of the three cube roots of 2. Frobenius permutes the three cube roots: it leaves them, swaps
two or turns all three (68, 221 and 139 of the 428 primes from 5 to 3000). The three characters of the
permutations of three give the three L-functions ζ(s), L(s, χ₋₃) for the sign, and L(s, ρ) for the character of
dimension 2, whose entry at p is the number of roots of x³ = 2 modulo p, less 1.

| Statement | Test |
|---|---|
| the entries of L(s, ρ) are the coefficients of η(6z) η(18z) | 428 of 428 primes |
| mass = ½ log(1 + ∛2 + ∛4) | 15 digits |
| mass = L(1, ρ)/(2 L(1, χ₋₃)) = 0.814624059261/(2 × 0.604599788078) | 15 digits |
| the same quotient from the factors of Frobenius counted at the primes below 10⁶ | 0.67364 against 0.67369 |

By hand: 3³ = 27 = 2 modulo 5, one root, entry 0; 2 is not a cube modulo 7, entry −1; 4³ = 64 = 2 modulo 31,
three roots, entry 2.

**The mass of the other classes.** For the 48 traces with m, n from −4 to 4 whose equation of degree 6 does not
factor, with L the field of the eigenvalues, F the field of x + 1/x inside it and L(s) = ζ_L(s)/ζ_F(s):

    mass = k (3/4π²) (h_F/h_L) √(D_L/D_F) L(1)

with 2k a whole number at 48 of 48: k = 1 at 40 classes and k = 1/2 at 8 (six traces of norm 7 and two of
norm 48).

**Reading.** The whole classes of SU(3) itself are the thirteen of mass 0. The first whole class beyond the curve
of equal eigenvalues has the trace of the vacuum's number, and its mass is a quotient of two values at s = 1:
the L-function of the character of dimension 2 of the permutations of the eigenvalues over that of the sign.
These are two of the three characters of `loop_class_count.py`. The comparison with the other groups:

| Group | Field of the Characters | Classes of Mass 0 | Smallest Mass | As Values at s = 1 |
|---|---|---|---|---|
| photon | Q | all: the units are ±1 | none | |
| SU(2) | Q | traces −2 to 2 | 0.96242 at trace ±3 | √5 L(1, χ₅) |
| SU(3) | Q(ω) | thirteen | 0.67369 at trace √−3 | L(1, ρ)/(2 L(1, χ₋₃)) |

**Literature (from memory, not searched on this date).** The fundamental unit of Q(∛2) is 1 + ∛2 + ∛4, and
η(6z) η(18z) is the form of x³ = 2. The classes are those of the group of the form of signature (2, 1) over
Q(ω). The reading as the gap of the classes of a gauge group over the field of its characters was not searched
for.

**Next targets.** (1) The series of the classes by mass, Σ e^(−s · mass) over the classes that are not powers of
another, and its poles, which the exchange of the two sides sets at the values of D². (2) The same for SU(2)
over Q(I), the field of the spin group. (3) The eight classes with k = 1/2. (4) The classes of four rows over
Q(I).

## The Series of the Classes by Mass and the Values of D²: Ten Values for SU(2) Over Q From Sums of L(1) (2026-12-22, `classes_by_mass.py`)

**The question.** The classes carry masses and the characters carry values of D². The step tests the exchange of
the two sides: whether the series of the classes by mass has its poles at the values of D². It is done for SU(2)
over Q, the arrays of two rows with whole entries, where the number of classes of each trace is known.

**The class side.** A class of trace t ≥ 3 has the stretch x = (t + √(t² − 4))/2 and the mass log x. For each way
of writing t² − 4 = d u², with d equal to 0 or 1 modulo 4, there are h⁺(d) classes of trace t, each a power of a
class of stretch ε_d that is not itself a power. The weight of the trace in the series is

    W(t) = Σ over (d, u) of h⁺(d) 2 log ε_d / √(t² − 4) = 2 Σ over (d, u) of L(1, χ_d)/u

by the formula mass = k √D L(1)/(2h) of `class_field_mass.py`. The class side is a sum of values at s = 1.
W(3) = 2 L(1, χ₅) = 0.86082, and the mean of W over the traces from 3 to 30,000 is 1.9993.

**The exchange.** For a test function h(r) with Fourier transform g(u),

    Σ over the values r_j of h(r_j) = Σ over t of W(t) g(2 log x_t) + the smooth terms

where D² has the value 1/4 + r_j². The smooth terms are the term of the volume, r tanh(πr)/6, and the terms of
the band of values from 1/4 upward, which are made of the logarithmic derivatives of Γ and of ζ on the line
1 + 2ir. The function h is a bell of width 0.3 at r₀, so the left side counts the values of D² near r₀.

**Measured, with the traces up to 30,000.**

- The vacuum: Σ W(t) √(t² − 4) over t ≤ T, divided by T², is 0.99995. The count of the classes by mass grows as
  e^(2 · mass), and the rate 2 is the vacuum's pole.
- The count of values is below 0.003 for every r₀ from 4 to 8.5.
- Bells of height 1 fitted to the scan from 4 to 20.3 (largest residual 0.003) give ten values:

| r | D² = 1/4 + r² | Tabulated r |
|---|---|---|
| 9.5337 | 91.14 | 9.53369526 |
| 12.1730 | 148.43 | 12.17300832 |
| 13.7798 | 190.13 | 13.77975135 |
| 14.3585 | 206.42 | 14.35850952 |
| 16.1381 | 260.69 | 16.13807317 |
| 16.6443 | 277.28 | 16.64425920 |
| 17.7386 | 314.91 | 17.73856338 |
| 18.1809 | 330.80 | 18.18091783 |
| 19.4235 | 377.52 | 19.42348147 |
| 19.4848 | 379.91 | 19.48471385 |

Each lies within 0.0001 of the tabulated value (10 of 10). The count of values up to r = 21 is 11.2.

**Reading.** The values of D² of the system are read from the masses of its classes, and each mass enters as a
value L(1) of an L-function built by Frobenius. D² has the vacuum at 0, a band from 1/4 upward, and separate
values that begin at 91.14. Each separate value is a character of the system with an L-function of its own.

**Reference, used as a check.** The exchange is Selberg's trace formula, and the tabulated values are those of
Hejhal and of Then for this group, quoted from memory.

**Next targets.** (1) The same exchange for the form of SU(3) over Q(ω): the weights of the traces are the values
L(1) of `class_field_omega.py` with the numbers of classes of each equation, and the first separate value of D²
is the gap of SU(3) in this frame. (2) The L-function of the character at r = 9.5337 from its own entries.
(3) SU(2) over Q(I) and Q(ω).

## The Gap of D² Above the Vacuum Is the Norm of the Vacuum's Number: Photon 0, SU(2) 1/4, SU(3) 1 (2026-12-22, `vacuum_gap.py`)

**The question (user).** The exchange of `classes_by_mass.py` for SU(3).

**The band of SU(3).** A solution with the label (a, b) has the Casimir number norm/3 − 1, and the − 1 is the
norm 3 of the vacuum's number divided by 3. The formula is a polynomial in the label. A solution on the turns
has a whole label. A solution on the stretches is a wave in the mass, and its label is i (α, β) with α and β
real. For it the norm changes sign and the vacuum's term does not:

    D² = 1 + (α² + αβ + β²)/3

(500 of 500 random labels against the formula in the top exponents). D² is 0 for the vacuum and at least 1 for
every wave on the stretches.

**The vacuum's number.** It is half the sum of the numbers of the field's own states of positive charge. For the
eight these are x/y, y/z and x/z, the numbers 1 − ω, ω − ω² and 1 − ω², each of norm 3. Their sum is 2 − 2ω², and
half of it is 1 − ω², of norm (1 − ω²)(1 − ω) = 3. For SU(2) the one state x/y gives the half 1/2 and the gap
1/4. The photon's field has no state of its own with charge, its vacuum's number is 0, and D² = r² starts at 0.

| Group | States of the Field With Positive Charge | Vacuum's Number | D² of the Waves on the Stretches |
|---|---|---|---|
| photon | none | 0 | r², from 0 |
| SU(2) | one | 1/2 | 1/4 + r², from 1/4 |
| SU(3) | three | 1 − ω², of norm 3 | 1 + (α² + αβ + β²)/3, from 1 |

By hand for SU(2): the number of elements at the stretch m grows as e^m, a wave spread over them is e^((−1/2 + ir) m),
and (−1/2 + ir)² + (−1/2 + ir) = −(1/4 + r²) (200 of 200).

**Measured for SU(2) over Q.** The sum over the classes of trace up to T of twice the mass of the class that is
not a power is T² plus a remainder:

| T | Sum | Remainder | log \|Remainder\| / log T |
|---|---|---|---|
| 1,000 | 999,143 | −857 | 0.98 |
| 3,000 | 9,001,849 | 1,849 | 0.94 |
| 10,000 | 99,982,855 | −17,145 | 1.06 |
| 30,000 | 899,958,521 | −41,479 | 1.03 |

A value of D² between 0 and 1/4 would add a term with an exponent between 1 and 2. The remainder has the exponent
1, and the ten separate values of `classes_by_mass.py` are all above 1/4, the smallest at 91.14.

**The separate values of SU(3).** They were not obtained. The classes of SU(3) over Q(ω) number e^(4 · mass)
against e^(2 · mass) for SU(2), and a bell of width 0.3 needs 10⁴³ traces where SU(2) needed the traces up to
45,800. The number of classes of each equation is also not computed.

**Reading.** The gap is the norm of the vacuum's number, and the vacuum's number is made of the field's own
charged states. A field that carries the charge of its own group has a vacuum that is not the zero label, and
every wave of it starts a fixed step above the vacuum.

**Reference.** The step from the vacuum to the band is the half-sum of the positive roots in the Casimir
operator. That SL₃ of the whole numbers has no value between 0 and 1 is a theorem of Miller (2001), quoted from
memory.

**Next targets.** (1) The remainder of the count of the classes of SU(3) over Q(ω) after the vacuum's term
e^(4 · mass): a value of D² between 0 and 1 would show as a second exponent, and the test needs the number of
classes of each equation and no bell. (2) The exchange with Kloosterman sums in the place of the classes, where
the sums of SU(3) of `kloosterman_su3.py` enter.

## The L-Functions of SU(3) Over Q From Their Mirror Symmetry: Fifteen of Degree 3, the First at D² = 240.31 (2026-12-22, `lfunction_search.py`)

**The question (user).** The exchange of `classes_by_mass.py` for SU(3). The bell needs 10⁴³ traces
(`vacuum_gap.py`), so the separate values of D² are taken from the L-functions themselves.

**The method.** A wave on the stretches with the parameters μ₁, μ₂, μ₃ (sum 0) has an L-function
L(s) = Σ a_n n^(−s). Completed by γ(s) = Γ_R(s + iμ₁) Γ_R(s + iμ₂) Γ_R(s + iμ₃), it has the mirror symmetry
Λ(s) = Λ̃(1 − s), where Λ̃ has the conjugate entries. Cauchy's formula on ∫ Λ(s + z) g(z) dz/z between the lines
Re z = 1 and Re z = −1, with the mirror symmetry on the left line, gives for every g with g(0) = 1

    Λ(s) = Σ a_n n^(−s) F₁(n) + Σ conj(a_n) n^(s−1) F₂(n),   F₁(n) = (1/2πi) ∫ γ(s + z) g(z) n^(−z) dz/z,

and F₂ the same with the conjugate parameters at 1 − s and g(−z). The left side does not depend on g. With
g(z) = e^(ibz) at seven values of b and six values of s, the differences are 72 linear equations in a₂, …, a₁₀
(a₁ = 1). They have a solution only at the parameters of an L-function. The residual of the least-squares
solution is scanned over the parameters and each minimum is refined. The typical residual is 0.19, and at an
L-function it is below 2 × 10⁻⁸. The entries are free in the search, so the product rule of the entries is an
independent test.

**Sign and limit: SU(2).** With γ(s) = Γ_R(s + k + ir) Γ_R(s + k − ir), k = 0 for the even waves and k = 1 with
the sign −1 for the odd ones, the search returns eleven values of r up to 20.3. The ten values of
`classes_by_mass.py` agree within 0.0001 (10 of 10), and a₄ = a₂² − 1 holds within 0.011 (11 of 11).

| r From the Symmetry | r From the Classes | Kind | a₂ | a₃ |
|---|---|---|---|---|
| 9.53370 | 9.5337 | odd | -1.0683 | -0.4560 |
| 12.17301 | 12.1730 | odd | 0.2893 | -1.2018 |
| 13.77975 | 13.7798 | even | 1.5493 | 0.2469 |
| 14.35851 | 14.3585 | odd | -0.2309 | 0.6956 |
| 16.13807 | 16.1381 | odd | 1.1619 | -1.2820 |
| 16.64426 | 16.6443 | odd | -1.5402 | 0.9775 |
| 17.73856 | 17.7386 | even | -0.7655 | -0.9778 |
| 18.18092 | 18.1809 | odd | 0.3741 | 0.1020 |
| 19.42348 | 19.4235 | even | -0.6928 | 1.5624 |
| 19.48471 | 19.4848 | odd | -1.7001 | -0.6147 |

The eleventh value is 20.10670, odd, with a₂ = 0.8588 and a₃ = 0.1873.

**SU(3).** The parameters are (p, q, −p − q) with p ≥ q ≥ 0; the other order is the conjugate L-function. The
scan covers p + q ≤ 22 at the step 0.05 (48,565 points). The value of D² is 1 + p² + pq + q², which is
1 + (α² + αβ + β²)/3 of `vacuum_gap.py` at the label (α, β) = (p − q, p + 2q), and p² + pq + q² is the norm of
p − qω.

| p | q | D² | a₂ | a₃ |
|---|---|---|---|---|
| 14.14164 | 2.38039 | 240.31 | −0.1052 + 0.7507i | 1.2360 − 0.0391i |
| 16.40312 | 0.17112 | 272.90 | −0.4217 + 1.0680i | −0.7680 − 1.3133i |
| 13.59658 | 4.76468 | 273.35 | 1.0485 − 0.3752i | −0.4990 − 0.2790i |
| 16.05436 | 1.98365 | 294.52 | −0.8522 + 0.4180i | 0.6743 − 0.3315i |
| 15.31863 | 4.19173 | 317.44 | 0.3354 + 0.3459i | −0.2726 − 0.9728i |
| 18.19482 | 0.49255 | 341.26 | −1.1544 + 1.9098i | 0.3367 − 0.1075i |
| 17.50093 | 1.90553 | 344.26 | −0.2845 + 0.0117i | 0.4242 + 0.4622i |
| 19.06739 | 0.00000 | 364.57 | 0.1413 + 0.0000i | −0.7919 + 0.0000i |
| 16.75957 | 4.03941 | 365.90 | 0.4348 − 0.6441i | 0.6780 − 0.2702i |
| 18.80117 | 1.64028 | 388.01 | −0.9052 + 0.3779i | −0.7398 − 0.4106i |
| 18.93481 | 2.03103 | 402.11 | 0.8325 + 0.3226i | 0.3942 + 0.3309i |
| 20.04495 | 0.31271 | 409.17 | −0.5811 + 1.1455i | 0.2035 + 0.2259i |
| 18.36248 | 3.77090 | 421.64 | 0.6797 − 0.3458i | −0.0856 + 0.4870i |
| 19.94423 | 1.60031 | 433.25 | −0.5668 − 0.5828i | 0.2766 + 0.8723i |
| 21.25492 | 0.64042 | 466.79 | −1.0175 + 1.4616i | −0.8335 + 1.1414i |

The list is complete for D² up to 364, which holds seven L-functions. The first separate value of D² is 240.31,
against the band from 1 and the vacuum at 0.

**Checks.**

| Check | Passed |
|---|---|
| a₄ = a₂² − conj(a₂), within 10⁻⁵ | 15 of 15 |
| a₆ = a₂ a₃, within 6 × 10⁻⁵ | 15 of 15 |
| the three roots of x³ − a_p x² + conj(a_p) x − 1 on the unit circle, p = 2, 3, 5 | 45 of 45 |
| the point moves by less than 2 × 10⁻⁶ with twelve entries in the place of ten | 15 of 15 |
| the sign −1 in the place of +1: points kept | 0 of 60 refined minima |

**By hand.** The first value of SU(2) is r = 9.5337 with a₂ = −1.0683 and a₃ = −0.4560. Its square as an
L-function of SU(3) has the parameters (2r, 0, −2r) and the entries a_p² − 1: the point (19.0674, 0) with
a₂ = 0.1413 and a₃ = −0.7921. The search returns (19.06739, 0.00000) with a₂ = 0.1413 and a₃ = −0.7919.

**Frobenius.** The characteristic equation at the prime p is x³ − a_p x² + conj(a_p) x − 1. It is the equation
of a class of SU(3) with its trace a_p, the same form as the classes of `class_field_omega.py`, and here every
class is a turn: Frobenius at p is a turn of SU(3) and the entry a_p is the character of the three on it. For
the first L-function at p = 2 the turn has the angles 29.57°, 105.49° and −135.06°, which add to 0.

**Points Without the Product Rule.** Twenty points have a residual below 10⁻⁵ after the first refinement. Five of them lie
on the line q = 0, fail the product rules and are not L-functions with a characteristic equation at each prime.

| p (q = 0) | Residual | Error of the Rule for a₄ | Moved With Twelve Entries |
|---|---|---|---|
| 16.45312 | 8e-07 | 1.1 | 1e-05 |
| 19.62145 | 1e-04 | 4.1 | 1e-03 |
| 20.44520 | 6e-06 | 0.4 | 7e-05 |
| 21.61174 | 9e-07 | 0.3 | 3e-04 |
| 21.99717 | 9e-07 | 0.4 | 4e-04 |

**Reference.** The values (16.40312, 0.17112) and 14.1416 agree with the tables of Farmer, Koutsoliotas and
Lemurell for SL₃ of the whole numbers and with the LMFDB, quoted from memory. The method of test functions is
theirs. The reading of the entries as characters of turns of SU(3) and of D² − 1 as the norm of p − qω is this
thread's.

**Next targets.** (1) The entries at more primes, and the spread of the turns of Frobenius over SU(3) for the
first L-function. (2) The exchange read backwards: the seven values below 364 against the sums of L(1) over the
whole classes of `class_field_mass.py`, which fixes the number of classes of each equation. (3) The same search
for the form over Q(ω), an L-function of degree 6 over Q whose conductor is a power of 3. (4) The five points on
the line q = 0.

## A Search for the L-Functions of SU(3) Over Q(ω): Two Candidate Values of D², 44.92 and 51.02 (2026-12-22, `picard_search.py`)

**Standing.** This is a check with tools from outside the thread's frame (user, 2026-12-22: "This feels like
importing tools again"). It is recorded as a check and is not a step of the frame.

**The setup.** The group is that of the form of signature (2, 1) over the whole numbers of Q(ω), the classes
x³ − a x² + ā x − 1 of `class_field_omega.py`. It has one stretch, so a wave has one parameter t and D² = 1 + t².
Its L-function over Q(ω) has the parameters (it, 0, −it) and is its own mirror image under the swap of ω and ω².
Over Q it has degree 6 and real entries b_n, which vanish unless n is a norm of Q(ω), and

    Λ(s) = 27^(s/2) Γ_C(s + it) Γ_C(s) Γ_C(s − it) L(s) = ± Λ(1 − s).

The conductor 27 = 3³ is that of an L-function of degree 3 over Q(ω) with no bad prime of its own. Sign and
limit: Γ_C(s) = Γ_R(s) Γ_R(s + 1), and at t = i the parameters (1, 0, −1) are those of the vacuum, D² = 0.

**Literature.** The spectra computed under the name "Picard group" (Then; Aurich, Steiner and Then) are those of
SL₂ over the whole numbers of Q(I) on hyperbolic space of three dimensions, a different group. Three searches
returned no computed values for the group here.

**Free entries.** With the entries on the norms up to 40 and up to 52 free, the residual is small at every t
(10⁻⁶ to 10⁻¹³): the equations do not fix the entries, and the test of `lfunction_search.py` does not carry
over. Two dips common to both sets of entries remain, at t = 6.62 and 7.07, for the conductor 27 and the sign +1;
there is none for the sign −1 or for the conductors 81 and 243.

**The Euler product imposed.** The unknowns are the entries at the primes (thirteen numbers for the norms up to
64), each inside the bounds of a turn, and the entries at the other norms follow from the product rule. The scan
is over t from 5 to 8.4 at the step 0.004.

| | Sign +1 | Sign −1 |
|---|---|---|
| median residual | 0.0009 | 7.9 |
| points with residual below 2 × 10⁻⁹ | 49 of 851 | 0 of 851 |

The 49 points lie in four windows: at 6.628; from 7.068 to 7.080; and from 7.956 to 8.104 and from 8.120 to
8.172, where the entries drift steadily with t and the method no longer separates values.

| t | D² | Residual | Entries on a Bound | b₃ | b₄ | b₉ Found | b₉ From b₃² − b₃ |
|---|---|---|---|---|---|---|---|
| 7.0725 | 51.02 | 1 × 10⁻¹¹ | 0 | −1.000 | −0.820 | 2.04 | 2.00 |
| 6.627 | 44.92 | 2 × 10⁻¹⁰ | 2 | −2.869 | 1.608 | 4.64 | 11.10 |

The rule for b₉ is not imposed. It holds at the first row and fails at the second. The entries at the primes
from 7 on change by more than their size across each window and are not determined.

**Result.** Two candidate values, t = 7.0725 and t = 6.627. Neither is confirmed by a second method, and the
method does not see past t = 7.95.

**Next targets.** (1) A second route to the same values: the classes of `class_field_omega.py` with the number
of classes of each equation. (2) Entries on the norms past 64 in higher precision, to fix the entries at 7, 13
and 19 and test the product rule on its own.

## A Turn at Every Prime, on the Side of the Kloosterman Sums: No Growth, and the Values of D² as Oscillations (2026-12-22, `kloosterman_turns.py`)

**The question (user).** The conjecture of Ramanujan and Selberg: a solution is a stretch at every prime or a
turn at every prime, the real prime included.

**The statement on the sums.** The Kloosterman sum S(c) = Σ e((x + 1/x)/c), over the x prime to c, is the
boundary sum of the derivative's weight modulo c. The series Z(s) = Σ S(c) c^(−2s) has a pole at s = 1/2 + ir
for each separate value D² = 1/4 + r², and at a real s = 1/2 + σ for a value inside the gap, D² = 1/4 − σ². On
the sum of S(c)/c over c up to X the two cases read as follows.

| At the Real Prime | Term in the Sum of S(c)/c up to X |
|---|---|
| a turn, D² = 1/4 + r² | X^(2ir), an oscillation in log X of frequency 2r |
| a stretch, D² = 1/4 − σ² | X^(2σ), a growth |

Sign and limit: S(1) = 1, S(2) = 1, S(3) = 2 cos(4π/3) = −1. By hand, S(5) = e(2/5) + 1 + 1 + e(3/5) =
2 + 2 cos(4π/5) = 0.38197, against the bound 2√5 = 4.47.

**A turn at each prime.** \|S(p)\| ≤ 2√p at 9,592 of 9,592 primes below 100,000; the largest ratio is 0.9992.
Each S(p) is 2√p cos θ, the trace of a turn by θ.

**No growth.**

| X | Sum of S(c)/c | Sum of \|S(c)\|/c |
|---|---|---|
| 1,000 | 2.012 | 42.2 |
| 3,000 | 1.972 | 71.7 |
| 10,000 | 2.025 | 129.6 |
| 30,000 | 2.049 | 220.6 |
| 100,000 | 1.945 | 394.3 |

The largest size of the sum up to 100,000 is 2.38. The sum of the sizes grows as X^0.485, which is what turns at
each prime give with no cancellation between the moduli. The sum itself does not grow: the turns at different
moduli cancel.

**The oscillations.** The spectrum Σ S(c)/c W(log c) c^(−iτ), with a bell W over log c from 4 to log 100,000,
has the resolution 1.2 in τ. Its first two peaks are at τ = 19.07 and 24.35, and 2r for the first two values of
`lfunction_search.py` is 19.07 and 24.35: r = 9.535 and 12.175 from the Kloosterman sums alone. The third peak,
at 28.75, holds the two values 2r = 27.56 and 28.72, which the resolution does not separate, and the later peaks
are merged in the same way. Below τ = 15 the spectrum is at most 0.10, against 3.17 at the first peak.

**The moduli divisible by a level N.** This is the case in which the statement is open. The sums are the same
S(c), taken over the c divisible by N up to 100,000.

| N | Largest Sum Over the First Tenth of the Moduli | Largest Sum Over All | Sum of the Sizes | First Peak of the Spectrum, τ |
|---|---|---|---|---|
| 2 | 2.180 | 2.195 | 171.0 | 10.84 |
| 3 | 0.567 | 0.567 | 115.3 | 8.88 |
| 5 | 0.746 | 0.746 | 66.5 | 6.06 |
| 7 | 0.623 | 0.623 | 54.9 | 3.82 |
| 11 | 0.589 | 0.589 | 30.8 | 4.24 |
| 13 | 0.611 | 0.611 | 26.3 | 1.94 |
| 17 | 0.472 | 0.472 | 21.7 | 3.38 |
| 23 | 0.388 | 0.465 | 14.6 | 3.14 |
| 37 | 0.266 | 0.266 | 9.2 | 3.06 |
| 53 | 0.269 | 0.278 | 6.5 | 6.96 |

The sum over all the moduli is no larger than 1.2 times its largest size over the first tenth at 10 of 10
levels: no growth. The first peak is at a real frequency at each level; at N = 5 it gives r = 3.03.

**The size of an oscillation.** With the weight m x + 1/x in the place of x + 1/x each oscillation keeps its
frequency, and its size is multiplied by the entry a_m of the L-function of that value. The frequency carries
the real prime (Selberg) and the size carries the ordinary primes (Ramanujan).

| r | m | Size Relative to m = 1 | Size of the Entry a_m From `lfunction_search.py` |
|---|---|---|---|
| 9.5337 | 2 | 1.066 | 1.0683 |
| 9.5337 | 3 | 0.454 | 0.4560 |
| 12.1730 | 2 | 0.280 | 0.2893 |
| 12.1730 | 3 | 1.200 | 1.2018 |

The two agree within 0.02 at 4 of 4, and every size is inside the bound 2 of a turn.

**Reading.** The values of D² are read here from the sums of the derivative's weight modulo c alone: a third
route beside the classes and the mirror symmetry. The gap is the statement that the sum over the moduli holds
oscillations and no growth. A turn at each prime alone gives the growth X^(1/2) at most; the gap needs the
cancellation between the primes.

**Reference.** The poles of the series are Selberg's and Kuznetsov's; the conjecture on the sum is Linnik's and
Selberg's. For SU(2) over Q with no level the absence of a value in the gap is a theorem. It is open for the sums
restricted to the moduli divisible by a level.

**Next targets.** (1) The Kloosterman sums of SU(3), whose spectrum in the logarithms of their two moduli
should hold the fifteen pairs (p, q) of `lfunction_search.py`. (2) The reason for the cancellation between the
moduli, sought in the frame: the relation between S(c) at two moduli under Frobenius.

## A Solution as One Object Seen From Every Prime: The Size of a Number, and a Field With D² = 1 Exactly (2026-12-23, `one_object.py`)

**The question (user).** A wave or a solution is a turn at every prime or a stretch at every prime, and the
reason sought is a product formula.

**The statement.** Two kinds of solution satisfy it by algebra alone, because each is one object read at every
prime.

| Solution | The One Object | At an Ordinary Prime p | At the Real Prime | D² |
|---|---|---|---|---|
| the vacuum | the size of a number | the stretch (p, 1, 1/p) | the stretch (1, 0, −1) | 0 |
| a solution of a field | a polynomial f; Frobenius permutes its roots | a permutation, of finite order: a turn | complex conjugation, of order 1 or 2: a sign and no size | 1 exactly |
| a wave | not known | a turn of no finite order | a turn (p, q) | above 1 |

Sign and limit: 12 = 2² · 3 has the sizes 1/4 at 2, 1/3 at 3 and 12 at the real prime, with product 1. The
polynomial x⁴ − x³ − 7x² + 2x + 9 modulo 2 is (x + 1)(x³ + x + 1): one root and a cycle of three, so the entry
is 1 − 1 = 0 and the class is the turn (1, ω, ω²).

**The vacuum.** The product formula holds at 999 of 999 whole numbers from 2 to 1000. The character of the three
on the class (p, 1, 1/p) is 3.5, 4.33, 6.2 and 8.14 at p = 2, 3, 5 and 7, above the bound 3 of a turn at each.
The exponent is the same at every prime, the real prime included.

**A field, for SU(3).** f = x⁴ − x³ − 7x² + 2x + 9 has four real roots, the group of the twelve even permutations
of four roots, and the discriminant 163². The entry a_p is the number of roots of f modulo p less 1, and the
class at p has the equation x³ − a_p x² + a_p x − 1.

| Frobenius on the Four Roots | Class | Entry | Primes Below 20,000 | Share Expected |
|---|---|---|---|---|
| leaves all four | the identity | 3 | 186 | 1/12 |
| two swaps | (1, −1, −1) | −1 | 569 | 3/12 |
| a cycle of three | (1, ω, ω²) | 0 | 1,506 | 8/12 |

The class is a turn at 2,261 of 2,261 primes. At the real prime Frobenius is complex conjugation, which leaves
four real roots in place: the label is (0, 0) and D² = 1 + 0 = 1, the lower edge of the waves.

**The real prime is fixed by the ordinary primes.** The mirror symmetry of the L-function of these entries, with
the conductor 163², was tried with other classes at the real prime (bits to which the symmetry holds).

| Class at the Real Prime | Size 0 | 0.1 | 0.25 | 0.5 | 1 |
|---|---|---|---|---|---|
| a stretch (σ, 0, −σ) | 42 | 10 | 7 | 5 | |
| a turn (it, 0, −it) | 42 | 10 | 7 | 5 | 2 |

The symmetry holds to 42 bits at the label 0 and fails in the third digit at 0.1 on either side.

**SU(2) with its mirror images.** f = x³ − 4x − 1 has three real roots, all six permutations and the discriminant
229. The classes have order 1, 2 and 3 with entries 2, 0 and −1 at 360, 1,148 and 753 primes (shares 1/6, 3/6,
2/6), turns at 2,261 of 2,261. The mirror symmetry holds to 39 bits at the label 0, D² = 1/4, and to 10 bits or
fewer at the seven other labels tried.

**Reading.** A solution on which the primes permute roots is a turn at every ordinary prime because a
permutation has finite order, and it sits at the edge D² = 1 because the real prime's Frobenius has order at
most 2. The edge of the gap is where the solutions with a Frobenius of a field lie. The mirror symmetry plays for
a solution the part that the product formula plays for a number: the classes at the ordinary primes fix the class
at the real prime.

**Reference, used as a check.** The L-functions are Artin's; the mirror symmetry is a theorem for both fields.

**Next targets.** (1) The first object whose classes are turns of no finite order: a number of a real field such
as Q(√5) read at each prime, where the label at the real prime is fixed by the unit of the field. (2) The object
behind a wave with no source, such as the first of the fifteen.

## Frobenius on the Generators of the Waves: The Charge of the Centre Times p, and the Eight as the Lightest Term at the Prime 3 (2026-12-23, `frobenius_on_generators.py`)

**The question (user).** The characters are the generators of the waves. What the primes and Frobenius do to
the waves and to the mass is to be found.

**The statement.** Frobenius is x → xᵖ on the eigenvalues. It sends the character χ(x, y, z) to χ(xᵖ, yᵖ, zᵖ),
which is a whole combination of characters with counts of either sign. Sign and limit: the vacuum goes to the
vacuum. By hand at p = 3, the three x + y + z goes to x³ + y³ + z³ = the ten − the eight + the vacuum, of
dimension 10 − 8 + 1 = 3. The cube of the three as a product is the ten + 2 eights + the vacuum, and the counts
differ by 0, 3 and 0.

| Fact | Cases |
|---|---|
| Frobenius of a character and its p-th power agree modulo p, count by count. | 42 of 42 (p = 2, 3, 5) |
| Every term of Frobenius of (a, b) has a′ − b′ = p (a − b) modulo 3: the charge of the centre is multiplied by p, as ω is. | 80 of 80 (p = 2, 3, 5, 7, 11) |
| At p = 3 every term has residue 0 and a norm divisible by 3. | 16 of 16 |
| Frobenius of the character of the number z, times the character of p times the vacuum's number, is the character of p z. | 45 of 45 |
| The vacuum is the one character that Frobenius leaves in place. | p = 2, 3, 5, labels up to (4, 4) |

**The terms.**

| p | Frobenius of the Three | Lightest Term Above the Vacuum, With D² |
|---|---|---|
| 2 | the six − the mirror three | the mirror three, 4/3 |
| 3 | the ten − the eight + the vacuum | the eight, 3 |
| 5 | (6, 1) − (4, 2) + the six | the six, 10/3 |

At p = 3 the lightest term above the vacuum is the eight at 15 of 15 characters with labels up to (4, 4). At
p = 2, 5 and 7 it varies: three kinds at 5 and at 7, six kinds at 2.

**Reading.** The three actions of Frobenius on ω are its three actions on the kinds of confinement: p = 1 modulo
3 keeps the kind, p = 2 modulo 3 swaps the kind of the three with that of its mirror, and 3 sends every
generator to the kind of the vacuum. The candidate rule for the allowed combinations, residue 0 modulo √−3, is
what Frobenius at 3 produces, and its lightest term above the vacuum is the eight with D² = 3.

**Reference.** The map is the Adams operation of the characters, and the first fact is its known congruence.

**Next targets.** (1) The unit: whether the factor p on the number, norm times p², read along 3, 9, 27 gives
the logarithm of the running. (2) The square root of Frobenius at 3, multiplication by √−3 itself, which sends
the vacuum's number to 3 on the wall.

## The Ladder 3, 9, 27: Powers on One Generator, and a Logarithm Over All Generators With the Coefficient L(1, χ₋₃) (2026-12-23, `frobenius_ladder.py`)

**The lead under test.** Frobenius multiplies the number of a generator by p and its norm by p². The running is
a logarithm whose coefficient for SU(3) is the whole number 11. The test is whether Frobenius at 3, repeated,
gives that logarithm.

**One generator.** A logarithm would be a quantity that grows by a fixed amount at each step.

| Generator | Frobenius at | Terms | Count of the Vacuum | Norm of the Lightest Term Above the Vacuum | Norm of the Top Term |
|---|---|---|---|---|---|
| the three | 3, 9, 27 | 3, 3, 3 | 1, 0, 0 | 12, 57, 651 | 21, 111, 813 |
| the eight | 3, 9, 27 | 7, 7, 7 | 2, 2, 2 | 12, 192, 2028 | 48, 300, 2352 |
| the six | 3, 9, 27 | 6, 6, 6 | 1, 0, 0 | 12, 57, 651 | 57, 381, 3081 |

The sum of count × dimension × D² over the terms is 9ᵏ times that of the generator, exactly (9 of 9). Every size
grows by the factor 9 a step and every count settles: powers, and no logarithm.

**All generators.** Sign and limit: the generators of norm up to 9 are (1, 1), (1, 2) and (2, 1), and
1/3 + 1/7 + 1/7 = 0.6190.

| k | Sum of 1/Norm up to 9ᵏ | Growth From the Step Before |
|---|---|---|
| 1 | 0.61905 | |
| 3 | 2.95032 | 1.24681 |
| 5 | 5.57296 | 1.31985 |
| 7 | 8.22626 | 1.32754 |

The growth tends to 2 log 3 × L(1, χ₋₃) = 1.32844, and each kind of confinement holds a third of it (0.44254,
0.44250, 0.44250 at k = 7). The sum is a logarithm of the norm with the coefficient L(1, χ₋₃) = π/(3√3) =
0.60460. The coefficient is the product over the primes of the factor of Frobenius on ω: 1/(1 − 1/p) where
Frobenius leaves ω, 1/(1 + 1/p) where it swaps ω and ω², and 1 at 3. The primes below 10⁶ give 0.60467.

**Result.** The lead fails as stated: 3, 9, 27 on a generator give powers, and the whole number 11 does not
appear. A logarithm belongs to a sum over all the generators, and its coefficient is built prime by prime from
Frobenius.

**Reference.** The coefficient is the class number formula for Q(ω). The 11 is (11/3) × 3, where 3 is D² of
the eight and 11/3 is the same for SU(2).

**Next targets.** (1) The 11/3 on the other half of the derivative: the volume element I, a root of x² + 1,
with the field Q(i) and the prime 2. (2) The sum over the generators with the weight of the eight inside.

## Langlands' Recipe With the Derivative's Own Class at Each Prime: Turns of SU(3), No Pole, and No Mirror Symmetry (2026-12-23, `derivative_product.py`)

**The question (user).** Where products over the primes, the L-functions, are found. Langlands' recipe takes a
class of the group at each prime and a generator to read it. The class tried here is the derivative's own.

**The statement.** K(p) = Σ e((x + y + z)/p) over x y z = 1 modulo p, a_p = K(p)/p, and the class at p has the
equation x³ − a_p x² + conj(a_p) x − 1. The product read by the three is Π 1/(1 − a_p T + conj(a_p) T² − T³),
T = p⁻ˢ. Sign and limit: K(2) = e(3/2) = −1, and K(3) = 1 + 3ω² = −0.5 − 2.598 i by hand and by the script.
K(p) is computed as the mean of the cubes of the Gauss sums modulo p.

| Check | Result |
|---|---|
| The class is a turn of SU(3) | 9,592 of 9,592 primes below 100,000; the largest size of a_p is 2.86 |
| Mean reading of the three, the eight, the six, the ten | 0.009 − 0.022 i, −0.001, −0.015 + 0.012 i, 0.001 + 0.010 i, against 0.010 for chance |
| Mean square of the three | 0.9991, against 1 |

The product has no pole for any of the four generators.

**The mirror symmetry.** Every prime gives a class, so an L-function would have the conductor 1, and the sum
S(X) = Σ a_n e^(−n/X) of an L-function of conductor 1 settles to a constant as X grows.

| X | Derivative | Classes Drawn at Random | Square of Ramanujan's Form (a True L-Function) | √(X/2) |
|---|---|---|---|---|
| 125 | 3.67 | 6.83 | 0.352 | 7.9 |
| 500 | 8.36 | 7.94 | 0.352 | 15.8 |
| 2,000 | 18.65 | 22.11 | 0.352 | 31.6 |
| 4,000 | 27.78 | 24.43 | 0.352 | 44.7 |

The derivative's sum grows as X^0.58 and does not settle. The product is not an L-function: the classes at
different primes are not tied to each other.

**A drift.** The sum of a_p over the primes below 100,000 is 82 − 206 i, against 69 for chance in each part. The
imaginary part is −119 over the first half of the primes and −87 over the second, and −67 and −138 over the
primes that are 1 and 2 modulo 3. It is three times the size of chance and is not settled at this number of
primes.

**Reading.** A sum modulo p at one strength of the wave gives a class at p with nothing that ties p to another
prime. Frobenius on the roots of one polynomial is tied, because one polynomial is read at every prime. The sums
of `three_kinds.py`, taken over all strengths of the wave, are counts on one equation, and their entries are
those of the forms 6.4.a.a, 6.6.a.a, 3.6.a.a and 6.5.b.a, which are L-functions.

**Reference.** The classes are those of Deligne and Katz; whether their product over the primes is an
L-function was asked by Katz for SU(2).

**Next targets.** (1) The drift with the primes up to 10⁶. (2) The product from the counts over all strengths,
read by the eight.

## The Swap of Generators and Classes as the Tie Between the Primes: Three Checks (2026-12-23, `poisson_swap.py`)

**The guess.** The tie between the primes is Poisson summation on the whole numbers of Q(ω), which exchanges
the lattice of the generators with its dual. The two differ by the vacuum's number √−3.

**The measure.** A generator z has the size norm(z)/3, the measure of D². In it the generators are the lattice
P of all whole numbers of Q(ω), and the kind of the vacuum, residue 0 modulo √−3, is Q = √−3 P.

**Check 1, the swap.** With res z = a − b modulo 3,

    Σ over P of ω^(j res z) e^(−2πt norm(z)/3)  =  (√3/t) Σ over the kind j of e^(−2π norm(z)/(3t))

| t | j = 0 | j = 1 and 2 | Digits |
|---|---|---|---|
| 0.5 | 3.46417409818748756 | 0.15759590208995867 | 38 |
| 1 | 1.75145790952349681 | 0.64107808854478673 | 38 |
| 1.7 | 1.17069420864753054 | 0.91485960635193188 | 38 |

It holds at 9 of 9 cases. The three characters of the centre on one side are the three kinds on the other. With
j = 0, all the generators are exchanged with the kind of the vacuum.

**Check 2, the tie.** Frobenius's factors on ω multiply to ζ(s) L(s, χ₋₃). The function
(√q/2π)^s Γ(s) ζ(s) L(s, χ₋₃) is unchanged under s → 1 − s to 38 digits with q = 3 and to 0 digits with
q = 1, 2, 4 and 9, at three values of s. The 3 is the norm of √−3.

**Check 3, a wave.** Each prime π of Q(ω) is given the turn of its number cubed, ψ(π) = ε(π) π³, with ε the sign
of the residue modulo √−3. ψ is 1 on the six units (6 of 6), so it depends on the prime and not on the choice of
its number. The entry at p = π π̄ is (ψ + ψ̄)/p^(3/2); π and π̄ are different primes, so π/π̄ is not a root of 1
and the turn has no finite order. At p = 2 modulo 3 the class is a quarter turn, and at 3 the factor is 1. Sign
and limit: at p = 7, π = 2 + 3ω has ε = −1 and π³ = −19 − 18ω, whose sum with its mirror is −20, and the entry
is 20.

| Test | Result |
|---|---|
| Entries against those of η(3z)⁸ | 1,124 of 1,124 primes that are 1 modulo 3 below 20,000; 0 at 1,137 of 1,137 that are 2 modulo 3 |
| Mirror symmetry, by conductor | 62 bits at 9; 0, 1 and 2 bits at 1, 3 and 27 |
| S(X) = Σ a_n e^(−n/X) at X = 125, 500, 2,000, 4,000 | 0.6128, 0.6140, 0.6143, 0.6143 |
| The same turns dealt to the primes in another order | 0.59, −0.18, −3.27, −4.62 |

The sum settles, where the derivative's sum of `derivative_product.py` grew to 27.8. The conductor 9 is 3 from
the field and 3 from ε, both from √−3.

**Reading.** A turn of no finite order at each prime is tied across the primes when it is one number of Q(ω)
read at every prime, here by its cube. The swap gives the mirror symmetry, and the vacuum's number sets the
conductor. For SU(2) the mismatch with the dual is 2 and the vacuum's number is 1.

**Reference.** Check 1 is Poisson's formula for the two lattices of SU(3), check 2 is Hecke's, and the wave is
the form 9.4.a.a.

**Next targets.** (1) The class of SU(3) at each prime from the same number, read by the eight. (2) The unit.

## A Wave of SU(3) Tied Across the Primes: One Number of the Field of ∛2, With the Label at the Real Prime Fixed by the Unit (2026-12-23, `cubic_field_wave.py`)

**The question (user).** The tie of `poisson_swap.py`, one number of a field read at every prime, carried to
SU(3), with three numbers per prime.

**The field.** K = Q(θ), θ³ = 2, has unique factoring and the units ±εᵏ, ε = 1 + θ + θ² = 1/(θ − 1). A whole
number x of K has two sizes, |x_r| at the real root and |x_c|² at the complex pair, with product |norm x|.

**The turn.** A prime P of K with the number x and the norm p^f is given the turn

    ψ(P) = exp(−i a λ(P)),      λ(P) = (3/2) log |x_r| − (f/2) log p.

The number of P is fixed up to a unit, and λ(ε) = (3/2) log ε. The turn depends on P alone exactly when

    a (3/2) log ε = 2πn,      a = 2πn/(3m),      m = ½ log ε = 0.673688674,

and m is the smallest mass on the side of the classes (`class_field_omega.py`). By hand at n = 1:
3.108847 · 1.5 · 1.347377 = 6.28319. Sign and limit: at a = 0 every turn is 1. At p = 5 the number 1 + θ² has the
norm 1 + 4 = 5 and x_r = 2.5874, so λ = 0.6213.

| How p Factors in K | Class at p, With the Sign χ₋₃(p) |
|---|---|
| three primes | (ψ(P₁), ψ(P₂), ψ(P₃)) |
| one prime | (1, ω, ω²) |
| two primes, f = 1 and 2 | χ₋₃(p) (ψ(P₁), ±√ψ(P₂)) |

The label at the real prime is (a, −a/2, −a/2), and D² = 1 + 3a²/4 = 1 + π²n²/(3m²).

| | n = 1 | n = 2 | Label Moved to 1.1 a |
|---|---|---|---|
| a | 3.108847 | 6.217694 | 3.419732 |
| D² | 8.2487 | 29.9948 | |
| A turn of SU(3), primes below 200,000 | 17,982 of 17,982 | 17,982 of 17,982 | 17,016 of 17,982 |
| Mirror symmetry at the conductor 324, bits | 229 | 215 | 9 |
| The same at 36, 108, 972, 2916 | 5, 5, 5, 6 | 6, 5, 7, 5 | 7, 5, 5, 5 |
| Σ a_n e^(−n/X) at X = 200, 400, 800, 1,200 | 2.130, 2.206, 2.244, 2.256 | 4.33, 5.25, 5.79, 5.98 | 2.09, 2.51, 3.08, 3.43 |

The mirror symmetry was tested with the entries built at 77 digits.

**No stretch.** A stretch at the real prime is the label a = iσ, for which the unit would be read as
exp(σ (3/2) log ε), and this is 1 only for σ = 0. The unit has the size 1 at every ordinary prime, and the tie
requires the real prime to read it as 1 also. For the waves of this kind the statement "a turn at every prime"
follows from the unit not being 1.

**The eight.** Its reading of the class is |a_p|² − 1. At the primes that do not split in three it is the entry
of L(s, ρ), the number of roots of x³ = 2 modulo p less 1, at 14,995 of 14,995. At the 2,987 primes that split
in three its mean is 2.0002, against the entry 2. The value L(1, ρ) is the one in m = L(1, ρ)/(2 L(1, χ₋₃)), so
D² − 1 = (4π²/3) (L(1, χ₋₃)/L(1, ρ))² at n = 1.

**Reading.** The frequency of the wave times the mass of the class is a whole multiple of 2π/3. A wave of SU(3)
with turns of no finite order is tied across the primes by one number of a field of three numbers per prime, and
its label at the real prime is fixed by the field's unit.

**Reference.** The wave is a character of Hecke of the cubic field, carried to three numbers per prime over Q.
It has a source: the conductor 324 = 108 · 3.

**Next targets.** (1) The same for other cubic fields: D² − 1 = π²/(3m²) falls as the unit grows and stays
above 0. (2) A wave with no source, such as the first of the fifteen at D² = 240.31, for which no field is
known.

## The Wave of a Cubic Field on Four Fields: the Floor D² = 1, and the Label n Modulo 3 (2026-12-23, `cubic_field_floor.py`)

**The question.** Next target (1) of the last section, and a guess named before the run: n modulo 3 is a charge
of order 3 that shows in the conductor at the prime 3, with n = 3 the first wave of the vacuum's kind.

**The setup.** The fields of θ³ = d for d = 2, 3, 5, 6, each with class number 1, one real root and one complex
pair. The turn, the label a = 2πn/(3m) with m = ½ log ε, and the class at p are those of `cubic_field_wave.py`.
Sign and limit: at a = 0 every turn is 1.

| Field | Discriminant | m | D² at n = 1, 2, 3 | Frequency × Mass at n = 1 | Conductor | Bits at n = 1, 2, 3 | Sign at n = 1, 2, 3 |
|---|---|---|---|---|---|---|---|
| ∛2 | −108 | 0.673688674 | 8.2487, 29.9948, 66.2383 | 2.09440 | 324 | 229, 215, 198 | ω², ω, 1 |
| ∛3 | −243 | 1.262340702 | 3.0645, 9.2582, 19.5809 | 2.09440 | 729 | 242, 231, 220 | 1, 1, 1 |
| ∛5 | −675 | 2.405993270 | 1.5683, 3.2733, 6.1148 | 2.09440 | 2025 | 241, 238, 236 | ω, ω², 1 |
| ∛6 | −972 | 2.894966071 | 1.3925, 2.5702, 4.5329 | 2.09440 | 2916 | 242, 242, 236 | ω², ω, 1 |

On ∛2 the run continues to n = 6: the conductor is 324, the bits are 182, 166, 149 and the signs are ω², ω, 1.
At the four other conductors tried for each field (the discriminant times 1/3, 1, 9, 27) the mirror symmetry
holds to 9 bits or fewer. The entries were built at 77 digits from the primes below 30,000. The class at n = 1
is a turn of SU(3) at 3,243, 3,244, 3,243 and 3,243 primes below 30,000, all that do not divide 3d.

**Measured.**

- D² at n = 1 falls toward 1 as the unit grows: 8.2487, 3.0645, 1.5683, 1.3925. The wave of ∛2 is not the
  lightest of its kind, and D² − 1 = π²/(3m²) is above 0 for every unit.
- Frequency × mass is 2π/3 at n = 1 in 4 of 4 fields, and 2π = 6.28319 at n = 3.
- The conductor is 3 × the discriminant at 15 of 15 waves and does not depend on n. The guess fails as named.
- The sign of the mirror symmetry is a cube root of 1 that follows n modulo 3 and is 1 where 3 divides n, at 12
  of 12 waves on ∛2, ∛5, ∛6. By hand on ∛2: the prime over 3 has the number 1 + θ, and (1 + θ)³ = 3ε, so its
  turn is e^(−2πin/3). On ∛3 the number is θ, θ³ = 3 with no unit, and the sign is 1 at n = 1, 2, 3.

**Reading.** The floor of these waves is D² = 1, approached and not reached. The label n modulo 3 is a charge
of order 3 read at the prime over 3 where the cube of that prime's number holds the unit. Nothing here forces
n = 3, so the value 2π of frequency × mass has no rule behind it.

**Reference.** Known mathematics: characters of Hecke of cubic fields and their root numbers.

**Next targets.** (1) The count of the classes with whole entries by mass, the other side of the swap: the
vacuum's growing term and what remains. (2) The 11 of asymptotic freedom in the terms of the field.

## The States as the Whole Numbers That Are Not Rational, and the Vacuum at the Prime That Ramifies (2026-12-23, `vacuum_ramified_prime.py`)

**The question (user).** A quantum field theory and a mass gap from D's characters alone, with the gauge
choices as numbers built from primes, "simple and elegant".

**The setup.** The label (a, b) of a character of SU(3) is the number a + b(1 + ω) of Q(ω)
(`character_field.py`), and the vacuum (1, 1) is v = 2 + ω = −ω √−3, the prime over 3. For the rotors of 4D the
group is SU(2) × SU(2), the label (m, n) of the two dimensions is the number m + ni of Q(i), and the vacuum
(1, 1) is 1 + i, the prime over 2. D² is computed from the highest weight, apart from the numbers. Sign and
limit: the three is 3 + ω, norm 7, D² = 4/3; the eight is 2v, D² = 3; the vector is 2(1 + i), D² = 3/2; the
bivector is (1 + i)(2 − i), D² = 2.

| Check | SU(3), Q(ω) | Rotors of 4D, Q(i) |
|---|---|---|
| The walls are the units times the rational numbers | 3,720 of 3,720 | 3,720 of 3,720 |
| The centre does not act exactly where the vacuum's number divides | 8,100 of 8,100 | 8,100 of 8,100 |
| D² of such a state, vacuum × β | norm(β) − 1: 2,700 of 2,700 | (norm(β) − 1)/2: 4,050 of 4,050 |
| States of norm N = ways to build N from the primes, less 1 at a square, N to 3,000 | 3,000 of 3,000 | 3,000 of 3,000 |

| Norm of β in Q(ω) | 1 | 3 | 4 | 7 | 9 | 12 | 13 | 16 |
|---|---|---|---|---|---|---|---|---|
| State | (1, 1) | gauge | (2, 2) | (4, 1), (1, 4) | (3, 3) | gauge | (5, 2), (2, 5) | (4, 4) |
| D² | 0 | | 3 | 6 | 8 | | 12 | 15 |

| Norm of γ in Q(i) | 1 | 2 | 4 | 5 | 8 | 9 | 10 | 13 |
|---|---|---|---|---|---|---|---|---|
| State | (1, 1) | gauge | (2, 2) | (3, 1), (1, 3) | gauge | (3, 3) | (4, 2), (2, 4) | (5, 1), (1, 5) |
| D² | 0 | | 3/2 | 2 | | 4 | 9/2 | 6 |

**Reading.** A state is a whole number that is not rational, the rational numbers are the gauge, and the vacuum
is the prime that ramifies. The gap of SU(3) is 3: no number of Q(ω) has norm 2, since Frobenius at 2 swaps ω
and ω², and the number of norm 3 times the vacuum is rational. The gluon is the prime 2 times the vacuum on the
side of SU(3) and (1 + i)(2 − i) on the side of the rotors. The photon's field is Q, where every number is
gauge. The partition function ζ(s) L(s, χ₋₃) − ζ(2s) is a free gas of the primes of Q(ω) less the gauge states.

**Next targets.** (1) The partition function of the pair, in the field of the 12th roots of 1, and its values
at whole s. (2) The running read from the pair.

## The Pair of D Over 4D With SU(3): the Function of D², the Four Characters of the 12th Roots of 1, and the Unit 2 + √3 (2026-12-23, `pair_partition.py`)

**The question (user: "Go for it").** The partition function of the pair of the last section and its values at
whole s.

**The setup.** A label of the pair is (α, β), α = m + ni for the rotors of 4D and β = a + b(1 + ω) for SU(3).
D² adds over the two groups:

    D² = (N(α) − 2)/4 + (N(β) − 3)/3,        12 D² + 18 = 3 N(α) + 4 N(β) = n.

Sign and limit: the vacuum (1 + i, 2 + ω) has n = 6 + 12 = 18 and D² = 0. Among all pairs of whole numbers,
n = 3 holds the four units of Q(i) with β = 0, and n = 4 the six units of Q(ω) with α = 0.

**The function of D².** The count R(n) of all pairs of whole numbers with 3 N(α) + 4 N(β) = n is

    R(n) = Σ over d | n of d [ χ₁₂(n/d) − χ₁₂(d) + χ₋₄(n/d) χ₋₃(d) − χ₋₃(n/d) χ₋₄(d) ]

at 20,000 of 20,000 values of n, and its series is

    Σ R(n) n⁻ˢ = ζ(s−1) L(s, χ₁₂) − ζ(s) L(s−1, χ₁₂) + L(s, χ₋₄) L(s−1, χ₋₃) − L(s, χ₋₃) L(s−1, χ₋₄).

By hand at n = 7 = 3 + 4: the four units times the six units give 24, and the formula gives −4 at d = 1 and
7 · 4 = 28 at d = 7. The four characters 1, χ₋₄, χ₋₃, χ₁₂ are those of the field of the 12th roots of 1, and
each term pairs two whose product is χ₁₂. The space of weight 2, level 12 and character χ₁₂ has dimension 4,
all of it Eisenstein, so no cusp form enters.

| s | 3 | 4 | 5 | 6 |
|---|---|---|---|---|
| Value | 0.434257922646 | 0.0916118124599 | 0.0246839507298 | 0.00727668795837 |

The value at s = 3 agrees with the direct sum to 10 digits. The pole is at s = 2, with the residue
L(2, χ₁₂) = π²/(6√3) = 0.949703126, and the term ζ(s) L(s−1, χ₁₂) is 1.250719032 there, which is
(π²/6) log(2 + √3)/√3.

**The states.** The states are the pairs off the walls, counted once: 24 S(n) = R(n) less the gauge terms, at
60,000 of 60,000 values of n.

| D² | 0 | 3/2 | 2 | 3 | 4 | 9/2 | 9/2 | 5 |
|---|---|---|---|---|---|---|---|---|
| Rotors | vacuum | vector | bivector | vacuum | (3, 3) | vector | (4, 2) | bivector |
| SU(3) | vacuum | vacuum | vacuum | eight | vacuum | eight | vacuum | eight |

These are the states on which neither centre acts. The gluon, the bivector with the eight, is at D² = 5.

**The unit.**

| Field | Roots of 1 | Units of Infinite Order | log of the Unit |
|---|---|---|---|
| Q(i) | 4 | 0 | |
| Q(ω) | 6 | 0 | |
| The 12th roots of 1 | 12 | 1 | 1.316957896924 |

The unit is (1 + √3)/(1 + i), with √3 = −i √−3, and its size squared is 2 + √3. By hand,
(2 + √3)(2 − √3) = 1. At the prime 2 the vacuum of the rotors, 1 + i, and the number 1 + √3 are the same prime
of the pair, and the unit is their quotient. L(1, χ₁₂) = log(2 + √3)/√3 = 0.760345996300946 (15 digits), and
the zeta function of the field has the residue (π/4)(π/(3√3)) L(1, χ₁₂) = π² log(2 + √3)/36 = 0.361051484876
at s = 1 (15 digits, and from PARI).

**Reading.** The function of D² for the pair is built from the four characters of the 12th roots of 1. The
character χ₁₂ belongs to neither part: it is the character of Q(√3), and it brings a unit of infinite order,
which neither part has. The pair has a scale, log(2 + √3) = 1.3170, and the parts have none.

**Next targets.** (1) The gap in units of this scale, against 6.28(4)[21]. (2) The running read from the
value at s = 1 of χ₁₂.

## The First Wave of the Pair Tied by Its Unit, and the Gap in Units of the Scale (2026-12-23, `pair_unit_wave.py`)

**The question (user).** The gap in units of the scale.

**The setup.** The field K of the 12th roots of 1 has two sides, z → e^(2πi/12) and z → e^(2πi·5/12). A whole
number x has a size at each, |x₁|² and |x₂|², with product |norm x|. The unit u = (1 + √3)/(1 + i) has the
sizes 2 + √3 and 2 − √3, and the roots of 1 have the size 1 at both. A prime P with the number x is given the
turn

    ψ(P) = exp(−i a λ(P)),      λ(P) = ½ log(|x₁|²/|x₂|²).

The number of P is fixed up to a unit, a unit is a gauge choice, and λ(u) = log(2 + √3) = R. The turn depends on
P alone exactly when

    a R = 2πk:      frequency × scale = 2πk.

The class at p holds the turns of the primes of K over p, four numbers per prime, and D² = ¼ + a²/4. Sign and
limit: at a = 0 the product is the zeta function of K. By hand at p = 13 = (4 + √3)(4 − √3):
λ = ½ log((4 + √3)/(4 − √3)) = 0.4636, and the four primes over 13 have ±0.4636 in two pairs.

| | k = 1 | k = 2 | k = 3 | Frequency Moved to 1.1 a |
|---|---|---|---|---|
| a | 4.770984 | 9.541968 | 14.312953 | 5.248083 |
| Frequency × scale | 6.283185 | 12.566371 | 18.849556 | 6.911504 |
| D² | 5.9406 | 23.0123 | 51.4652 | |
| Mirror symmetry at the conductor 144, four numbers per prime, bits | 131 | 120 | 100 | 3 |
| The same at 36, 72, 288, 432 | 2, 3, 3, 3 | 2, 0, 1, 0 | 1, 0, 1, 0 | 2, 4, 2, 2 |
| Mirror symmetry over Q(√3) at the conductor 12, two numbers per prime, bits | 221 | 203 | 193 | 4 |
| The same at 3, 4, 36, 48 | 1, 2, 2, 2 | 4, 4, 4, 3 | 2, 4, 5, 2 | 1, 2, 2, 1 |
| Σ a_n e^(−n/X) at X = 200, 800, 3,200 | 2.168, 2.196, 2.204 | 8.95, 10.16, 10.51 | 17.9, 25.9, 29.3 | −1.9, −11.4, −44.3 |

Over K the entries were built at 115 digits and tested at 38 digits (126 bits); over Q(√3) both at 77 digits.
The wave is read through the norm from K to Q(√3), which is why it also has a product with two numbers per
prime, at the conductor 12 and with the character χ₁₂: the level and the character of the function of D² in
`pair_partition.py`.

**Measured.** The wave exists exactly at frequency × scale = 2πk (3 of 3 values of k, and not at 1.1 a). The
gap in units of the scale is the first of these, 2π = 6.283185. The gap over the pole in the simulations is
6.28(4)[21].

**Next targets.** (1) The states above the first: the ratios of the masses of the seven lowest states of
SU(3) in the simulations. (2) The same construction for the other groups with two labels, where the lattice is
the square or the hexagon.

**Failed, recorded in `TRIED.md`.** The ratios of the next states. With the rule fixed before the comparison
(states = the waves at k = 1, 2, 3, mass = frequency) the second and third over the first are 2 and 3, against
1.437(11) and 1.549(16): 0 of 2. The three are one wave and its overtones, with no rotor label. The field allows
a wave to carry rotor labels (n₁, n₂) at its two sides where n₁ + 5 n₂ is divisible by 12; by hand, the unit has
the angles −π/4 and 3π/4 at the two sides, so the labels (2, 2) have frequency × scale = π modulo 2π. The mass of
a wave that carries rotor labels is the definition still to be fixed.


## The Rotor of D as an Exponential: Stretch and Turn (2026-12-23, by hand)

**The picture (user).** "The rotors themselves will pick up SU(3) characters along with usual DSTA bivectors
and be exponentials."

**Reading.** In the field of the 12th roots of 1, i and ω lie in one plane. With i as the volume element I, ω is
exp(2πI/3), the 12th root of 1 is exp(Iπ/6) (2π/3 − π/2 = π/6), and a whole number x is exp(stretch + I · turn)
at each side. The unit (1 + √3)/(1 + i) is exp(0.658479 − Iπ/4) at one side and exp(−0.658479 + 3Iπ/4) at the
other; the prime 2 − i is exp(0.804719 − 0.463648 I). A wave of `pair_unit_wave.py`, with rotor labels allowed,
is exp(i (frequency × stretch + label × turn)): the frequency pairs with the stretch and the labels with the
turn. Exponents add under products, so for a combination the stretches add and the turns add, and the mass is
the stretch, the logarithm of the size, as in the first definition of this thread.

**Next target.** The lowest combinations with no colour under this rule, beside the seven lowest states of
SU(3) in the simulations, with the rule fixed before the comparison and the count of chance beside any match.


## The Wave of the Pair as Three Whole Numbers, and the Rule of the Unit (2026-12-23, `pair_wave_labels.py`)

**The question (user).** "My guess is the harmonic side of Langlands might encode both 4D and SU(3) in its
waves," with the waves as exponentials whose frequency components come from the 12 roots of 1.

**The setup.** The field K of the 12th roots of 1 has two sides, and a number x has log x_j = s_j + i θ_j at
each. K has three subfields of degree 2 and x has a norm down to each: y = x x̄ in Q(√3), γ = x σ₅(x) in Q(i),
β = x σ₇(x) in Q(ω), where σ_k sends a root of 1 to its k-th power (σ₅ keeps i, σ₇ keeps ω, σ₁₁ is the
conjugation). The three parts of the logarithm are

| Part | Formula | Field |
|---|---|---|
| Stretch | s₁ − s₂ = ½ log(y₁/y₂) | Q(√3) |
| Turn of 4D | θ₁ + θ₂ = the angle of γ | Q(i) |
| Turn of colour | θ₁ − θ₂ = the angle of β | Q(ω) |

and x² · norm(x) = y γ β. The fourth part, s₁ + s₂ = log of the norm, pairs with s. A wave gives the prime P
with the number x the turn exp(i (a (s₁ − s₂) + n₁θ₁ + n₂θ₂)) with n₁ = 2j₄ + 3j₃ and n₂ = 2j₄ − 3j₃, so j₄
pairs with the turn of 4D and j₃ with the turn of colour. Sign and limit: with a = 0 and no labels the product
is the zeta function of K. By hand on the unit u = (1 + √3)/(1 + i): u ū = (1 + √3)²/2 = 2 + √3,
u σ₅(u) = (1 + √3)(1 − √3)/(1 + i)² = i, u σ₇(u) = (1 + √3)(1 − √3)/2 = −1, and
u² = (4 + 2√3)/(2i) = −i (2 + √3).

**The rule.** The units are the gauge choices. The 12 roots of 1 are read as 1 exactly when n₁ + 5n₂ is
divisible by 12, which is the form above with j₄ and j₃ whole. The unit has the stretch R = log(2 + √3), the
turn of 4D π/2 and the turn of colour −π, so the wave reads exp(iπ(N + j₄ + j₃)) on it, with a R = πN:

    N + j₄ + j₃ even.

| Check | Passed of Tried |
|---|---|
| x² · norm(x) = y γ β on the unit, i, ω and the numbers of the primes over p < 300 | 149 of 149 |
| σ₁₁ keeps the stretch and flips both turns | 149 of 149 |
| σ₅ keeps the turn of 4D and flips the other two | 149 of 149 |
| σ₇ keeps the turn of colour and flips the other two | 149 of 149 |
| Mirror symmetry at the conductor 144 present (100 bits or more) exactly where the rule gives a wave | 44 of 44 |

| (j₄, j₃) | (n₁, n₂) | Bits at N = 0 | N = 1 | N = 2 |
|---|---|---|---|---|
| (0, 0) | (0, 0) | the zeta function of K | 2 | 131 |
| (1, 0) | (2, 2) | 4 | 129 | 2 |
| (0, 1) | (3, −3) | 4 | 128 | 3 |
| (2, 0) | (4, 4) | 128 | 6 | 125 |
| (1, 1) | (5, −1) | 129 | 5 | 126 |
| (0, 2) | (6, −6) | 123 | 9 | 121 |
| (−1, 1) | (1, −5) | 129 | 4 | 127 |
| (1, −1) | (−1, 5) | 129 | 4 | 127 |
| (2, −1) | (1, 7) | 4 | 126 | 3 |
| (2, 1) | (7, 1) | 4 | 126 | 3 |
| (3, 0) | (6, 6) | 5 | 119 | 6 |
| (3, −2) | (0, 12) | 5 | 127 | 6 |
| not allowed | (1, 1) | 2 | 3 | 3 |
| not allowed | (2, −2) | 3 | 6 | 2 |
| not allowed | (3, 3) | 6 | 6 | 3 |

The entries were built at 77 digits to n = 40,000 and tested at 38 digits (126 bits). The Γ factors are
Γ_C(s + |n₁|/2 ± ia/2) Γ_C(s + |n₂|/2 ∓ ia/2), with both signs tried.

**Measured.** The waves of the pair are the triples (N, j₄, j₃) of whole numbers with an even sum. The step of
the frequency is π/R, and its parity is set by the labels. A wave with j₄ + j₃ odd has no state at frequency 0;
its floor is π/R = 2.385492. The ladder at 2πk of `pair_unit_wave.py` is the row with no labels. The waves at
N = 0 with labels, for example (1, 1) and (2, 0), have no frequency and their entries are algebraic numbers.

**Next target.** D² of a wave as a function of (N, j₄, j₃), fixed before the comparison with the seven lowest
states of SU(3) in the simulations.


## The Galois Side of the Waves of the Pair: D's Own Sums at the Special Class (2026-12-23, `pair_eta_sides.py`)

**The question.** The rule N + j₄ + j₃ even leaves a wave with one odd label no state at frequency 0. What does
the Galois side, the sums over the nonzero numbers modulo p, give at the odd labels, and how does it join the
waves of `pair_wave_labels.py`?

**The setup.** The labels and D² are those of `vacuum_ramified_prime.py`. For the rotors of 4D a label is a pair
(m, n) of dimensions of the two halves, with norm(γ) = (m² + n²)/2 and D² = (norm(γ) − 1)/2; the special class
is the quarter turn, the class of I, with the numbers (i, −i) in each half. For SU(3) a label is (a, b) with
dimension ab(a + b)/2, norm(β) = (a² + ab + b²)/3 and D² = norm(β) − 1; the special class is the turn of three,
with the numbers (1, ω, ω²). D's own sum for a group is

    F(q) = Σ over the labels of (dimension) × (character at the special class) × q^norm.

Sign and limit: the vacuum (1, 1) has dimension 1, character 1 and norm 1, so both sums begin with q. By hand:
the bivector, (3, 1) and (1, 3), has character i² + 1 + i⁻² = −1 and norm 5, entry −6; the eight, (2, 2), has
character |1 + ω + ω²|² − 1 = −1 and norm 4, entry −8.

| Check | Passed of Tried |
|---|---|
| F of the rotors = η(4z)⁶, term by term to q^2500 | 2,500 of 2,500 |
| F of SU(3) = η(3z)⁸, term by term to q^2500 | 2,500 of 2,500 |
| The character at the turn of three is 0 where the centre acts on the label | 2,962 of 2,962 |
| Entry of η(4z)⁶ at p ≡ 1 mod 4 = g₄⁴/p + its mirror, g₄ the Gauss sum of a character of order 4 | 180 of 180 |
| Entry of η(3z)⁸ at p ≡ 1 mod 3 = −(g₃⁹/p³ + its mirror), g₃ the Gauss sum of a character of order 3 | 178 of 178 |
| S(p) = ½ × (entry of η(12z)²) × (entry of η(4z)⁶) × (entry of η(3z)⁸), primes 5 ≤ p < 2500 | 365 of 365 |

S(p) is the sum of γ²β³ over the primes of the field of the 12th roots of 1 over p, the entry of the wave
(N, j₄, j₃) = (0, 1, 1) times p^(5/2). Both sides are 0 at the 279 primes that are 5, 7 or 11 modulo 12 and not
0 at the 86 that are 1. By hand at 13: the entries are −2, 10, −70 and S = ½ (−2)(10)(−70) = 700; at 37 they
are 2, −70, 110 and S = −7,700.

The first terms are q − 6q⁵ + 9q⁹ + 10q¹³ − 30q¹⁷ for the rotors and q − 8q⁴ + 20q⁷ − 70q¹³ + 64q¹⁶ for SU(3).
The two identities for the sums are Jacobi's (the cube of η, twice) and Macdonald's for SU(3); the exponents 6
and 8 are the dimensions of the two groups. The entry of η(12z)² at p ≡ 1 modulo 12 is 2 where −3 is a fourth
power modulo p and −2 where it is not: it is the form of the field of the 12th roots of 1 with a square root of
the vacuum's number √−3.

**Measured.** At an odd label the Galois side is D's own sum, and it is tied to the vacuum of its group:
η(4z)⁶ has the level 16, a power of the prime under 1 + i, and η(3z)⁸ has the level 9, a power of the prime
under √−3. Neither is a wave of the pair with no source: under the unit, whose norms are i in Q(i) and −1 in
Q(ω), γ² and β³ each change sign. Their product does not, and with the sign η(12z)² it is the wave (0, 1, 1)
with no source at the conductor 144 = 16 × 9. A wave with one odd label and no source has no object on the
Galois side, and its floor is the frequency π/log(2 + √3).

**Next target.** D² of the wave at the floor from its factor at the real prime, set beside the D² = norm − 1 of
the sums.


## The Test of the Unit on SU(2), and D's Own Sum as a Power of η (2026-12-23, `own_sum_powers.py`)

**The question.** Is the unit of the field of the 12th roots of 1 the mechanism of the gap, or special to
SU(3)? The same construction is applied to SU(2).

**The setup.** With the gluon of each group at 1 (c = D²/2 for SU(2) and for each half of the rotors, D²/3 for
SU(3)), D's own sum is Σ dimension × character at the special class × q^c = Π (1 − qⁿ)^dim, with dim the
dimension of the group: 3 for SU(2) (400 of 400 terms; by hand 1 − 3q + 5q³ − 7q⁶), 6 for the rotors, 8 for
SU(3). Every sum begins 1 − dim · q: the vacuum, then the gluon. There are two ways to join two groups.

| Join | Rotors with SU(3) | Rotors with SU(2) |
|---|---|---|
| Prime by prime: the entries multiply | the field of the 12th roots of 1, with the unit (1 + √3)/(1 + i) | the entry of SU(2) at p is p χ₋₄(p), rational, and the join stays in Q(i): no unit |
| By adding D²: the own sum of the product group, the sums multiply | η(12z)¹⁴: not 0 at 1,024 of 1,667 terms, all of them norms of Q(ω) (0 off the norms), and 1,024 off the norms of Q(i) | η(8z)⁹: not 0 at 2,500 of 2,500 terms, with no field |

Also by adding D²: SU(2) with SU(3) gives η¹¹ (833 of 833 terms not 0) and all three give η¹⁷ (833 of 833).
The entries of η(12z)¹⁴ sit at the primes that are 7 modulo 12, where Frobenius keeps ω and flips I: 1 at 7,
−14 at 19, 77 at 31, −182 at 43.

**Measured.** SU(2) gets no unit under either join: 0 of 1. The unit of the 12th roots of 1 belongs to SU(3)
with 4D and to the join prime by prime. Inside the rotors the two halves were joined by adding D² (η³ twice
gives η⁶ and the field Q(i)), and between the rotors and SU(3) the join was prime by prime: the two joins are
different operations, the sum of the lattices of labels and their product. D's own sum for a product of groups
is the first. Under it the pair's sum is a sum over the whole numbers of Q(ω) alone, and SU(3) is the one
group of the three whose sum with 4D stays a sum over the whole numbers of a field: 6 + 8 = 14.

**By hand.** For SU(3) the weight of η⁸ is 4 and its leading power is 1/3, and 4 − 1/3 = 11/3, the coefficient
of the running. In general these are dim/2 and dim/24, so the equality holds at dimension 8 alone.

**Recorded in `TRIED.md`.** The unit as the mechanism of the gap for every group.

## D Defines a Fourier Analysis, and the Rule for Multiplying Two Waves (2026-12-23, `wave_product_rule.py`)

The user's idea (2026-12-23): "D generates a specific, generalized Fourier analysis." The waves are the
characters, the frequencies are the whole numbers of the extension, and the Fourier analysis of a circle is the
case that ∇ generates alone. The partition function of SU(3), ζ(s) L(s, χ₋₃) − ζ(2s), is the sum over the whole
numbers of Q(ω) less the sum over the rational ones, and ζ(2s) is the same sum for the circle. The gauge part is
the ordinary Fourier analysis.

**The rule for a product.** Each term of a character is a whole number of the extension.

| Wave | Terms |
|---|---|
| quark state (2, 1) | 1, ω, ω² |
| mirror quark state (1, 2) | −1, −ω, −ω² |
| gluon state (2, 2) | 0 twice, and six numbers of norm 3 |
| spinors of 4D, (2, 1) and (1, 2) | ±1 and ±i |
| vector of 4D, (2, 2) | ±1 ± i, four numbers of norm 2 |

The product of the wave with the number L by a wave with the terms t is the sum of the waves with the numbers
L + t; a number on a wall drops out, and a number beyond a wall is reflected back with a minus sign.

| Check | Result |
|---|---|
| The rule against the product of the two characters taken apart from its top term downward, labels of SU(3) up to 5 | 625 of 625 pairs |
| Terms that dropped on a wall, and terms that were reflected, in those pairs | 3,744 and 4,723 |
| The top term of a product has the sum of the two numbers less the vacuum's, once | 625 of 625 pairs |
| The same rule for the rotors of 4D, labels up to 6 | 1,296 of 1,296 pairs |
| Times the vacuum occurs in a product of 1, 2, 3, 4 gluon waves | 0, 1, 2, 8 |

**By hand.** The quark state 3 + ω shifted by −1, −ω, −ω² gives 2 + ω (the vacuum), 3 (rational, dropped) and
4 + 2ω (the gluon state): 3 × 3 = 8 + 1. The gluon state times itself gives the labels (3, 3), (4, 1), (1, 4),
(2, 2) twice and (1, 1): 64 = 27 + 10 + 10 + 8 + 8 + 1.

**Status.** The rule is the known rule for the product of two characters, written in the whole numbers of the
extension. The next target is the mass of a state with no colour from the rotor labels of its product.


## Two Rotors of SU(2): the Commutator Holds the Field (23 December 2026)

`two_rotors.py`. One point of space with two directions carries a field (X, Y), and the step T acts on its gauge
classes. A class has the coordinates x, y, z, the scalar parts of X, Y and XY. The sum over all fields is uniform in
(x, y, z) on the region V² = 1 − x² − y² − z² + 2xyz ≥ 0, and the scalar part of the closed word is 1 − 2V².

| States | −log(λ₁/λ₀) as g → 0 | Evidence |
|---|---|---|
| Neutral (even under X → −X and Y → −Y) | 1.2442 g^(2/3) | local power 0.541, 0.589, 0.618, 0.636, 0.647 from g = 0.25 down to 0.045 (grids of 64 and 96 angles) |
| The same states with the weight of the closed word removed | g² | I₃(4/g²)/I₁(4/g²), exact |
| One rotation of the circle (the photon) | g²/2 | I₁(1/g²)/I₀(1/g²), exact |
| Odd under X → −X | faster than any power tested | local power 4, 6, 11, 18, 26; 8.6e-11 at g = 0.25 |

By hand, X = exp(g^(2/3) x/2) turns T into exp(−g^(2/3) H) with H = p²/2 + |x × y|²/2 on six variables. The gap of H,
computed in oscillator states, is 1.24415. The values of T extrapolate to 1.2446 with corrections in g^(4/3). The first
neutral level is a pair in the limit, and the third gap is 1.4961. The odd states are the lowest of all: the field has
four equal minima, X = ±1 and Y = ±1, and they are the differences between them. The law g^(2/3) at one point is known
(Lüscher; Simon). The next target is two points of space with the wave number k.

## Fields With F = IF and Their Volume (23 December 2026)

`self_dual_volume.py`, SU(2), by hand and checked by quadrature. The simplest solution is fixed by eight numbers: its
position x (4) and a scaled rotor y = s R (4), with s the size and R the turn of its frame. The squared length of a
move is 8π²(dx² + 2 dy²)/g², so the space of solutions is flat and its volume element is d⁴x · 2π² s³ ds up to a
constant. Its action is 8π²/g².

| Statement | Value |
|---|---|
| Directions of the volume, SU(n) | 4n: 8 for SU(2), 12 for SU(3) |
| The other waves | −n/3 |
| Power of (s/L) in the weight | 4n − n/3 = 11n/3: 22/3 for SU(2), 12 − 1 = 11 for SU(3) |
| Weight of the sizes, SU(2) | d⁴x ds s⁻⁵ (s/L)^(22/3) |

The weight grows with s and has no end, so the one-solution sum holds only for s below L. The correlator of the action
density in one solution falls as 1/x⁸, which is the power of a massless field: solutions taken one at a time give no
gap. The results are known ('t Hooft; Callan, Dashen and Gross). The next target is the field of many solutions.

**Two solutions** (`two_solutions.py`). With scaled rotors v, w, distance d = 2|τ| and relative turn φ, the two are tied
by a quaternion q of size |v||w| sin φ/d. The volume over that of two separate solutions is
J = N (|τ|² − |q|²)/(4|τ|⁴), N = |v|² + |w|² + 4|τ|² + 4|q|² (500 of 500 random pairs, to 7e-11), with the metric taken
from Osborn. Far apart J = 1 + (|v|² + |w|²)/d² + …, with no dependence on the turn at that order: by hand the tie gives
+3 and the shared turn of the pair −1, and half of 2 is 1. J falls to 0 at d² = 2|v||w| sin φ. The action is 16π²/g² at every distance.
The factor of the other waves is not included. The next target is that factor at order 1/d², then many solutions of
both kinds, F = IF and F = −IF.

**The other waves, by hand.** Where F = IF the gluon's operator has the levels of −D² four times over, apart from zero.
The waves give det(−D²)^(−4/2) and the sum over gauges gives det(−D²)^(+1), so det(−D²)^(−1) is left. A slow scalar
wave of the gluon's colour in one solution is r²/(r² + s²) → 1 − s²/r², so one solution scatters it with the strength
4π²s². Two solutions then change log det(−D²) at the order |v|²|w|²/d⁴ (the s-wave part is −3|v|²|w|²/d⁴; the other
parts of that order are not computed).

**The 1/d² term is a matter of labels** (`mirror_pair.py`). The size and turn that the first solution shows near its
own centre are y = v (1 + |w|²/(2d²)) − w (w·v)/d². For equal frames this is the size s²/(1 + s'²/d²) of 't Hooft's
solutions. In y the volume has no term in 1/d²: (volume − 1) d² falls to 0.031, 0.002, 0.006, 0.021, 0.005 at d = 40 in
5 of 5 random pairs, where the labels v, w leave 3.0 to 15.6. Two solutions of one kind therefore act on each other
from the order 1/d⁴ on.

**The mirror pair, F = IF with F = −IF.** The action of the sum differs from the two actions by
(32π²/g²)(s²s'²/d⁴)(1 − 4(u·e)²), with u the relative rotor and e the direction of d (5 of 5 rotors, within 6 percent
or 0.01 at d = 16; the rule is known). The same sum for one kind gives 0 at this order. The mean over the rotors is 0.
This is the law of two dipoles in 4D, and dipoles do not screen: separate solutions of the two kinds give no gap.

## T on Every Point of Space, From Strong Coupling (23 December 2026)

`many_points.py`. T = exp(−H) on the whole mesh of 3 space directions, first level above the vacuum at wave number
k = 0, by hand to second order, in units of g²/2:

| | Level | Pieces |
|---|---|---|
| SU(2), even state of one face, x = 4/g⁴ | 3 − (71/105) x² | own 7/15; 12 neighbours and 12 hops, −1/21 each |
| Photon, odd state of one face, y = 1/g⁴ | 4 − (35/12) y² | own 2/3; turn-over −1/4; 12 neighbours −1/6 each; 4 hops −1/3 each |

The pieces are checked on two faces with a common step solved exactly: 2 of 2 levels of SU(2) and 4 of 4 of the photon.
The two terms reach 0 at 1/g² = 0.726 for SU(2) and 1.082 for the photon. The slope of the logarithm of the top of
SU(2) passes the value of the ladder, −12π²/11 = −10.77, between 1/g² = 0.60 and 0.65. The method is that of Kogut and
Susskind. The next target is more orders: the level of the photon has to reach 0 and that of SU(2) has to join
exp(−(12π²/11)/g²).

## The Step Times the Size, From One End to the Other (23 December 2026)

`step_times_size.py`. f = L E₁ is a pure number and does not use g. A gap means d log L = df/f at large f, and no zero of
df/d log L on the way. The case tried is n rotors on a line, n → ∞, which has a double pole in the running and a gap m.
Its equation is known. The two sides of Poisson summation are

| Side | log(mL) |
|---|---|
| Windings | log f − 2 Σ K₀(nf), n ≥ 1 |
| Waves | −π/f + log 4π − γ − Σ [2π/√((2πj)² + f²) − 1/j], j ≥ 1 |

They agree at 6 of 6 values of f to 12 digits, and with the condition solved directly under a cut-off to 1 part in 10⁸.
The pole at f = 0 is π/f², with residue 0. The slope is d log L/df = 1/f + 2 Σ n K₁(nf), a sum of positive terms, so a second
zero is excluded for every f > 0. The other singular points are f = ±2πi j, where f² + (2πj)² = 0: they lie on the
imaginary line. For the gluon neither the weights of the windings nor their sign at every f is known.

## Mass as Ramification: The Numbers of the Geometric D (24 December 2026)

`mass_ramification.py`, `lean/Ramification.lean`. D = Σ eᵢ(∂ᵢ + Aᵢ) in space with Aᵢ = a times the group direction i of SU(2).
On a wave k, D gives i times

| Colour | d and A add | d and A mix |
|---|---|---|
| Doublet | a ± k | −a ± √(k² + (2a)²) |
| Gluon | a ± k | (−a ± √((2k ± a)² + 8a²))/2 |

The mixed numbers are never 0 for real k and a ≠ 0: this would need k² + 3a² = 0 or k² ± ak + 2a² = 0. The numbers a ± k are 0 at
k = a in size. With a = 1 the doublet at k = 1 has √5, and the gluon at k = 1, 2, 3 has √17, √33, √57. The doublet is proved in Lean
for a wave in any direction; the gluon is by computer algebra along one axis, with k = (1, 2, 2) as a check of the direction.

`nth_root_place.py`. For D = d + A(x) with A the shift of n rows and x in the corner, the derivative drops out of Dᵖ modulo p. The
characteristic equation is λⁿ = xᵖ in 21 of 25 cases (n = 2 to 6, p = 3 to 13), λⁿ = xᵖ + 1 in the 3 with p = n + 1, and has an
extra −λ for n = 5, p = 3. Where the roots meet, the matrix is not 0 and its n-th power is 0 in 21 of 21 cases with p ≥ n. In the 18
of these that meet at x = 0, Aᵖ alone is 0 there, so the matrix comes from the mixing of d and A.
