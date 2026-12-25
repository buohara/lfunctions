# Results in Detail

This page holds the detailed tables behind the results in the [README](../README.md): the knowledge base, the
equations on the mesh, and the earlier results in the plane and in 4D. The dated record of every measurement
is in [NOTES.md](../experiments/mesh_lfunction/NOTES.md). Two earlier threads, the reading of an L-function as
a gas and the counts for Feynman diagrams, are in [the archive](../archive/docs/lfunction_threads.md).

## The Route and the Knowledge Base

Each system goes through six stages, and the result is an entry in
[kb](../kb/). The entries are written by `python3 -m route build` and are not edited by hand.

| Stage | What happens |
|---|---|
| 1. Cells | The lattice is taken as vertices, edges and faces, from a dataset where one exists. |
| 2. Equation | The field and the operator are placed on the cells. Step factors X, Y turn this into one whole-number equation with a parameter (energy, temperature or screening length). |
| 3. Family | The equation is a curve for each value of the parameter. The values where the curve degenerates are found. |
| 4. Frobenius | Solutions are counted modulo p and compared with the curve's number a_p at each prime. |
| 5. Identify | The curve is looked up in the LMFDB, the public database of L-functions. |
| 6. Read | Direct sums on the mesh are compared with the curve's periods and L-values. |

The systems are classified by physics area. The table gives the state of the knowledge base on 18 December 2026.

| Area | System | Entries | L-functions with an LMFDB label |
|---|---|---|---|
| QED | none yet: taken on the 4D mesh only | 0 | 0 |
| Electroweak | none yet: taken on the 4D mesh only | 0 | 0 |
| Strong | none yet | 0 | 0 |
| Nuclear | none yet | 0 | 0 |
| Ising models | the Ising magnet on the square, triangular, honeycomb and Lieb nets | 4 | 15 |
| Semiconductor | an electron hopping on a plane net: five built-in nets, the square net in a magnetic field, and 57 nets from the RCSR database | 63 | 74 |
| Plasmas | a screened charge on a plane net: five built-in nets and 42 RCSR nets | 47 | 56 |

The route handles two step factors so far, which is a plane mesh. The 4D results further down this page were
made before the route existed and are not entries yet.

Two equations serve 21 of the 114 systems. The other 93 equations each belong to one net, and 15 of those are
curves of genus one, which is the case the later stages handle.

```
square family        X + 1/X + Y + 1/Y = t                       special values t = -4, 0, 4
triangular family    X + 1/X + Y + 1/Y + X Y + 1/(X Y) = t       special values t = -3, -2, 6
```

| System | Family | Map |
|---|---|---|
| electron on the square net | square | t = E |
| electron on the honeycomb net (graphene) | triangular | t = E² − 3 |
| electron on the kagome net | triangular | t = E² − 2E − 2, and a flat band at E = −2 |
| electron on the square net with half a unit of flux per face | square | t = E² − 4 |
| screened charge on the square net | square | t = K + 4, with K the inverse square of the screening length |
| Ising magnet on the square net | square | t = (v² + 1)² / (v (1 − v²)), with v = tanh(J/kT) |

The special values are the band edges and saddle energies of the electron, the point E = 0 where the two bands of
graphene touch, and the critical temperature of the magnet. The magnet reaches t = 4 exactly at v = √2 − 1, and
the same calculation gives 2 − √3 on the triangular net and 1/√3 on the honeycomb net. These three values are
the known ones.

The build computed the curve at 240 parameter values, which gave 200 different curves. The measured results are
the following.

| Check or reading | Result |
|---|---|
| direct count of solutions modulo p against a_p, primes below 100 | agrees at all 202 values where the points at infinity could be counted; at the other 38 those points were not counted independently |
| LMFDB label | found at 179 values, which carry 128 different L-functions; at the other 61 the conductor is above the database's range |
| one L-function in more than one physics area | 15 cases |
| energy inside a band: density of states | a simple fraction times (real period)/4π², at all 17 curves of the two shared families |
| energy outside the band: Green function at the origin | a simple fraction times (imaginary period)/2π, at all 79 curves |
| energy outside the band: free energy | a simple fraction times L′(0), at all 54 whole-number t, and at none of the 25 fractional t |

One curve can be followed by hand. The electron on the square net at E = 5 has the curve 15.a6 of the LMFDB. The
average of 1/(5 − X − 1/X − Y − 1/Y) over the waves is 0.254049840024, which is the curve's imaginary period
divided by 2π. The average of the logarithm is 1.50798260228, which is 6 L′(0). The same L-function, 15.a,
belongs to the screened charge on the square net at K = 1 and to the electron in a magnetic field of half a unit
of flux per face at E = ±3. [kb/README.md](../kb/README.md) describes the entries.

## The Equations

On the mesh, ∇ = ∇∧ + ∇· acts on cells of every dimension. ∇∧ (interior sum): a k-cell
to the (k+1)-cells around it. ∇· (boundary sum): a k-cell to the (k−1)-cells on its boundary. Each grade of a field
sits on cells of that dimension; the equation holds on every cell it reaches. Step factors yᵢ turn it into one
polynomial, counted modulo p (d = dimension, a = step, (ma)² a whole number).

```
continuous equation  ->  sum over mesh cells (whole-number coefficients)  ->  polynomial in step factors yᵢ  ->  count solutions mod p
```

| Model | Continuous | Cells | Sum on the mesh | Whole-number equation |
|---|---|---|---|---|
| field without mass | ∇·∇∧φ = 0 | φ: vertices; ∇∧φ: edges | Σ over edges e at n of [φ(end of e) − φ(n)] = 0 | Σᵢ (yᵢ + 1/yᵢ) = 2d |
| field with mass m | ∇·∇∧φ = m²φ | same | Σ over edges e at n of [φ(end of e) − φ(n)] = (ma)² φ(n) | Σᵢ (yᵢ + 1/yᵢ) = 2d + (ma)² |
| charged field, magnetic field | (∇ − ieA)²φ = m²φ | φ: vertices; A: rotors R on edges | Σ over edges e at n of [R_e φ(end of e) − φ(n)] = (ma)² φ(n) | small matrix in the yᵢ |
| Ising magnet | energy −J Σ s s′ | spins: vertices; coupling: edges | Σ over spins of Π over edges e^(K s s′) | reduces to a free field |
| electron | ∇ψ = mψT, T = γ₀γ₁γ₂ | ψ: vertices, faces, 4-volumes; ∇ψ: edges, 3-volumes | Σᵢ γᵢ [ψ(n + ½eᵢ) − ψ(n − ½eᵢ)] = m ψ(n) T | Σ σᵢ(uᵢ − 2) = −m², uᵢ = yᵢ² + 1/yᵢ² |

Worked example (M = 12, mass from counts): [mass note](lfunction/mass_note.pdf).

Every result below is checked against an independent value. Results: [NOTES.md](../experiments/mesh_lfunction/NOTES.md);
tried and failed: [TRIED.md](../experiments/mesh_lfunction/TRIED.md); status: [STATUS.md](../experiments/mesh_lfunction/STATUS.md).

## 2D (the Plane)

| Model | Quantity | L-function → result | Compared against |
|---|---|---|---|
| field without mass | growth of spanning trees | (4/π) L(2) = 1.1662 | classical (Catalan's constant) |
| field with mass | free energy | elliptic curve: (45/2π²) L(2) = 1.5080 | direct sum on the mesh |
| Ising magnet | free energy | same kind of curve: log 2 + (45/4π²) L(2) = 1.4471 | Onsager's exact solution |
| charged field in a magnetic field | free energy, masses 0, 1, 2 | elliptic curves: (rational) × L(2)/π² | direct sum, 15 digits |
| single loop (tadpole) | loop value | twisted curve, L(1) | direct sum (one factor fitted) |

## 4D (Spacetime)

| Model | Quantity | L-function → result | Compared against |
|---|---|---|---|
| field without mass | one-loop tadpole Z0 | modular form f: (3/π²) L(f, 2) = 0.154933390 | the published decimals ([Capitani](https://arxiv.org/abs/hep-lat/0211036)); Laporta gives the same constant through one integral ([arXiv:0803.1007](https://arxiv.org/abs/0803.1007), equation 80) |
| field without mass | growth of spanning trees | (162/π⁴) L(f, 4) + (14/3π²) ζ(3) = 1.99971 | direct sum |
| random walk | chance of never returning | 1 − π²/(24 L(f, 2)) = 0.1932 | known value |
| free massive field, M = 32 (symmetry sign +) | cross-product of two loop integrals | degree 4: −(π²/32) × cross-product = L(2), 114 digits. An instance of Deligne's conjecture (known phenomenon); this family's identity not found in the literature | direct sum |
| free massive field, M = 18, 21 (sign −) | loop integrals | degree 4; **no value yet** | direct sum |
| electron (Dirac, Hestenes form) | counts of solutions | partly: some pieces are elliptic curves, two pieces unknown | — |

## Electron and Electromagnetism in 4D (Open)

Where each piece sits on the mesh
([note with pictures](lfunction/hestenes_mesh.pdf)):

| Piece | Mesh cells |
|---|---|
| electron wave ψ | vertices, faces, 4-volumes |
| the equation | edges, 3-volumes |
| electromagnetic potential A | edges: one turn per edge, used at every step along it |
| mass | ψ times T = γ0γ1γ2, the 3-volume of time and the spin plane |

With these placements the free electron gives the relation of energy, momentum and mass.

## Mass as the Limit of a Ratio (Line Case Checked)

On the wire with constant c = 3, the voltages along the
line are 0, 1, 3, 8, 21, 55, 144, …, and their ratios converge:

```
3/1   8/3    21/8   55/21  144/55
3.0   2.667  2.625  2.619  2.618  →  x = 2.618 (the golden ratio squared)
```

The mass is log x = 0.9624, the rate at which a disturbance dies off per step: the limit of a ratio of whole
numbers produced by the constraint. Refining the mesh changes the constant (renormalization):

| mesh | constant that gives the same physical mass |
|---|---|
| steps N times coarser | x^N + x^−N = 3, 7, 18, 47, 123 for N = 1…5 |
| steps 2 times finer | √5 = 2.236 (no longer a whole number) |

Modulo a prime p, the constant on the mesh p times coarser is the original one again (p = 5: 123 = 24·5 + 3;
p = 7: 843 = 120·7 + 3; Fermat's trick), so under prime refinement the mass is a fixed point modulo p. Going finer
needs roots of x, and only special masses stay whole numbers. Open: the same for the 4D mass term, for charge
(edge rotor R → R^N), and for renormalization in other theories.

## From Curves to Higher Dimensions

The script is [free_ladder.py](../experiments/mesh_lfunction/free_ladder.py). On a plane
mesh the equation has two step factors and is a curve. On a mesh of n dimensions it has n step factors. The free
field with mass has the equation u₁ + … + uₙ = M with uᵢ = Xᵢ + 1/Xᵢ, and the count over fields of p, p², p³, …
elements shows how many numbers each prime gives.

| Mesh | Shape of the equation | Numbers per prime | Size of each | Cases that pass |
|---|---|---|---|---|
| 2D, the plane | curve | 2 | √p | 74 of 74 |
| 3D | surface | 3 | p | 48 of 48 |
| 4D, spacetime | threefold | 4 | p√p | 16 of 16 |
| 5D, the mesh of the conformal algebra | fourfold | 5 | p² | 6 of 6 |

A case is one prime and one mass. It passes when the n numbers solve one equation with whole coefficients, all
have the stated size, and predict the next count. No case passes with n − 1 numbers.

## The Results Table of the README up to 20 December 2026

The README carried this table until 20 December 2026, when it was shortened. The rows are kept here as they stood.

| Result | Evidence |
|---|---|
| Three constants enter every first-order calculation for a massless field on the 4D mesh. All three are determined by the L-function 6.4.a.a, written f, and by its partner F, the form with the same symmetry and one pole: F = 1/q + 55q + 736q² + … The constants are Z0 = 3 L(f, 2)/π², Z1 = 1/4 − 1/(3π²) − L(F, 2)/(12π²) and F0 = γ + 4 ln 2 + 2 L(f, 2). Z0 and Z1 are the values at s = 2 of the card and of its partner. | Each identity holds to 70 digits or more. The formulas for Z0 and Z1 are those that Laporta found in 2008 through two integrals ([arXiv:0803.1007](https://arxiv.org/abs/0803.1007)), and the two integrals are here identified as the two values at s = 2, at 80 digits. The formula for F0 is not in that paper, and three searches found no source for it. It reduces the three constants to two. |
| The growth rate of the number of spanning trees of the 4D mesh equals 12 L′(6.4.a.a, 0) + (14/3) ζ(3)/π² = 1.99970764… | 60 digits |
| A free field on a mesh of n directions contributes n numbers per prime, each of size p^((n−1)/2). | For n = 2, 3, 4, 5: 74 of 74, 48 of 48, 16 of 16 and 6 of 6 cases. A case is one prime and one mass. |
| The rows of the meshes of 7 and 9 directions were predicted from the smaller meshes and then counted. A mesh of n = 2h + 1 directions contributes n numbers of size p^h per prime, and n − 1 at the special values M = 2(n − 2j). One of the n is ±p^h, with the sign given by the special values. The n numbers are those of a rotation in n directions, and the 2^h numbers of its rotor lie behind them. | For 7 directions: 87 of 87 cases off the special values, 56 of 56 on them, and the rotor rule in 82 of 82. For 9 directions: 73 of 73, 70 of 70 and 68 of 68. The primes are 11 to 31, and the counts are exact, over fields of up to 893,871,739 elements. |
| With the group SU(3) switched on, a step is a group element and enters the equation through tr U + tr U⁻¹, which is the equation of the triangular net in the eigenvalues of U. One face carries the card of the triangular net multiplied by p³. The states of the field on a loop are the points of the lattice of that net, and sums over them are L-functions of the field Q(√−3): ζ(s) L(χ₋₃, s) − ζ(2s), and with the weights of the surface of a cube the modular form 3.7.b.a. The lowest two states have norms 3 and 7, which gives the gap 4/3 on a loop. | The count over SL(3, Z/p) in 26 of 26 cases, p = 3, 5, 7, 11. The two sums term by term at 3000 of 3000 and 100 of 100 values of the norm. |
| The average of 1/(8 − tr U₁ − … − tr U₄) over four independent elements of SU(2) is a rational combination of the constants of the 4D mesh: 1575 H₄ = 183552 Z0 + 301632 Z1 + 82624/π² − 69108, with H₄ = 0.13472272… The corresponding averages over two and three elements are 2 − 16/(3π) and a combination of the two constants of the 3D mesh. | 3 of 3 cases predicted and then found, at 100 digits. In the case of four elements no relation exists with Z0, Z1 or 1/π² left out. |
| A gauge field on a closed surface of the mesh is a free field on another mesh. The product of the F faces of the surface is 1, and the number of fields at a given value of the action equals the count of the mesh whose F step factors multiply to 1, summed over the permutations of the eigenvalues. Three faces give the triangular net, four give the body-centred cubic mesh, and the cube of the 4D mesh gives a mesh of 5 dimensions. | For SL(2, Z/p): 540 of 540 values of the action, at the primes 3 to 23 and 1 to 6 faces. For SL(3, Z/p) at the primes 5 and 7, with the equation in tr U alone: 50 of 50, at 1 to 5 faces. With tr U + tr U⁻¹ the statement holds at 2 and 3 faces (20 of 20) and fails at 4 and 5 faces (8 of 10 and 1 of 10). A tetrahedron was enumerated field by field. |
| Where three surfaces of the mesh meet along a curve, SU(2) and the circle group differ. Both have the mesh in which one flux runs through the curve and is shared by the three surfaces. SU(2) has one more term, in which the flux is held at an element of its centre, 1 or −1, and the three surfaces close separately. The term is absent when one of the surfaces is a single face, as for two cubes that share a face. | For SL(2, Z/p) at the primes 3 to 23: 720 of 720 values of the action with the term and 193 of 720 without it, on eight complexes; 540 of 540 on six complexes with a wall of one face, the two cubes included. Eight small complexes were enumerated field by field. |
| For SL(3, Z/p) the term from the centre runs over the cube roots of 1 in Z/p, as predicted before the count: three at p = 7 and one at p = 5. A second term sits where two of the three eigenvalues are equal. Both hold for the equation with tr U alone. For the equation with tr U + tr U⁻¹, the usual action, the formula fails, because tr U + tr U⁻¹ + 2 = (1 + X)(1 + Y)(1 + Z) on the eigenvalues, and every element with an eigenvalue −1 has the value −2. | With tr U alone: 80 of 80 values of the action on eight complexes, 36 of 80 without the centre term, and at p = 7 with the root 1 alone 30 of 48. With tr U + tr U⁻¹: 0 of 80. The counter was checked on 168⁴ enumerated fields of SL(3, Z/2) and on 88 of 88 classes counted directly. |
| The closed surface of three faces for SU(3), with the equation in tr U alone, is a named family. Its mesh has 4 dimensions and 9 neighbours and is the product of two meshes of one face: with x_ij = u_(i+j) v_(i−j), the sum of the nine entries is (u₁ + u₂ + u₃)(v₁ + v₂ + v₃). The mesh folded by the permutations of the eigenvalues is the hypergeometric family with parameters 1/3, 1/3, 2/3, 2/3 at M³/729, with four numbers per prime, and the other two pieces of the count are polynomials in p. The family degenerates at M = 0 and at M = 9, 9ω, 9ω², the centre of the group. There the cards are 27.3.b.a, with multiplication by Q(√−3), and 27.4.a.a, which has a zero at the centre. The return sum of the mesh at the top value, 1.0921819135…, is not yet named. | The family at 4092 of 4092 pairs of a prime and a value of M, for the 44 primes from 5 to 199. The two polynomial pieces at 4222 of 4222. Each special card at 44 of 44 primes. The product form of the count at 1156 of 1156. |
| The same surface with the usual action, tr U + tr U⁻¹ on every face, is a second family with four numbers per prime, on a mesh of 4 dimensions with 18 neighbours. Its special values are M = 18, where every face is 1, M = −9, where every face is an element ω of the centre, and M = −6 and M = 2, where faces have an eigenvalue −1. The cards there are 114.4.a.d, 33.4.a.b, 54.4.a.d and 22.4.a.c. The card has a zero at the centre exactly at the values where every face sits in the centre of the group. The return sum of the mesh at the top value, 1.1255647722…, is not yet named. | The count over the whole group SL(3, Z/p) at 32 of 32 values of M, p = 5 to 13. The count against the series of closed walks modulo p at 4178 of 4178 pairs. Each card matched modulo p at 43 or 44 primes, and alone among 4020 forms. The zero at the centre in 3 of 3 cases, and its absence in 2 of 2. |
| At the top value of a three-face surface the recurrence of the closed walks gives four numbers, and the card there fixes all but one. With the usual action and the card 114.4.a.d: Y1 = L(1)/2, the combination 7 Y2 + π² Y0 is −(228/13) π² times a period of the card, and 21 Y3 = 3π² Y1 + 4 ζ(3) Y0. The free number is the return sum Y0. With tr U alone and 27.4.a.a the relations are Y1 = 9 L(1), Y2 + π² Y0 = 162 π² times a period, and Y3 = π² Y1 + 16 ζ(3) Y0. A guess that the return sum is unnamed because the card has a zero at the centre was tested on the fourteen hypergeometric families and fails. | Each number to more than 140 digits, and each relation found at 45 digits with coefficients up to 228. No relation for Y0, with coefficients up to 10⁴. The guess: 1 of 6 families without a zero has a named return sum. |
| The integral over the group, with the weight of the group on each face, is a different number from the return sum and from the other three. For tr U alone it is 1.00731766299…, a hypergeometric sum, and it equals a rational combination of the return sum, 1/π² and two further sums of the same series. For the usual action it is 1.02216289579…, and its moments obey a recurrence of degree 6 where the walks have degree 4, with the same special values 18, 2, −6, −9 and the roots of M² + 9M + 27. At M = −6 the second piece of the count over the finite group carries the curves 54.a and 54.b. | Values to 140 and 125 digits. Recurrence: 409 of 409 terms. Special values shared: 5 of 5. No relation with the four numbers in either family, with coefficients up to 10⁴. Curves: 43 of 43 primes. |
| A closed surface of three faces for the group of the Standard Model, the pairs (A, B) of unitary matrices of 3 and 2 dimensions with det A · det B = 1, is a free field on the mesh of five eigenvalues: an array of 3 rows and 5 columns in which every row and every column has product 1, with 8 dimensions and 30 neighbours. Every split of ten directions has this mesh, and the group enters through the permutations of the columns that it allows. The special values are predicted from the critical points of the action: 13 whole numbers, among them 30, 14, 3 and −13 where every face sits at one of the six elements that the group divides out, and four numbers in Q(√5) from the fifth roots of 1. The six elements leave the integral over the group unchanged, and they change the count over Z/p through the sixth powers of the determinants. The recurrence of this mesh is the next target. | The count over the group at p = 5 and 7 equals p⁸ times six forms of the mesh plus a constant at 24 of 24 values of M, and block by block at 1328 of 1328 entries. On the meshes of 2, 3 and 4 eigenvalues the recurrences have degree 2, 4 and 10, and their whole-number special values are critical values in 14 of 14 cases. No recurrence was found in 2600 walk numbers of the mesh of five eigenvalues. |
| Adding a face to a closed gluon surface multiplies. The transform over the group turns the tie between the faces, a product equal to 1, into a power: the count on F faces is a sum over the characters of the group of the F-th powers of one-face sums. Each one-face sum is a sum over the eigenvalues of a single face, and is built from Kloosterman sums with a twist. The free field obeys the same rule with no twist, and there the exponent is the number of directions. The mesh of eigenvalues used before is the rule with the characters of equal labels left out, which is why it failed from 4 faces on. | For SL(3, Z/p) at p = 5 and 7: equal to the direct count at 144 of 144 values of M, for 1 to 6 faces and both actions, with exact arithmetic. For the free field: 104 of 104, for 1 to 4 directions at p = 3 to 11. The rule was fixed on 1 to 5 faces and holds at 6 faces, the surface of a cube. |
| The partner of a card does not name the return sum. The return sum at the top value of a gluon surface is not a period of its card or of any quadratic twist of the card, and the same holds at the special point of 13 of the 14 hypergeometric families. The literature on those families assigns the partner to two other numbers at the special point and the return sum to a third object, an integral of the form of the card between two points inside the upper half-plane. | 16416 trials for each gluon card and none found; 1 of 14 families, 8.4.a.a. The partners of 27.4.a.a and 114.4.a.d were not built. |
| A system can be written as a formula of blocks, and its cards generated from the formula. A block is one mesh direction, one square direction, the eigenvalues of one face of SU(3), SU(4) or SU(5) with one of three actions (tr U + tr U⁻¹, tr U alone, |tr U|²), or the closed surface of three faces of SU(3). The blocks are tied by one sum, the count is the convolution of their histograms, and the cards are matched against the LMFDB with no step by hand. The special values of a cell are the sums of critical values of its blocks. A cell made of one kind of block has as many numbers per prime as its weight, and at weight 4 it carries a card at its special values. A cell that mixes two kinds of block has six numbers per prime at weight 4 and carries a card only where two special values coincide. The scan names a fifth card of the three-face gluon surface, 108.4.a.b at M = 0, and the 4D mesh shares its three cards with the face-centred cubic cell with a square direction. | 32 cells of weight 2 to 4, at the 32 primes from 11 to 151. Cards known before and named again: 11 of 11. Degree equal to weight: 22 of 22 cells of one kind of block; above it for 10 of 10 mixed cells. Weight 4 and degree 4: a card at 38 of 39 special values. Weight 4 and degree 6: 0 of 35 special values reached in one way, 2 of 2 reached in two ways. Forms new to the repository: 21 of weight 4 and 14 of weight 3, all entries of the LMFDB. |
| The sum over one edge of a gauge mesh is a Kloosterman sum. For the rotors of 3D, which are the group SU(2), the number of rotors R with twice the scalar part of XR equal to m is p·k_n(m) + p² − p, where n is the norm of X and k_n(m) counts the x with x + n/x = m. Applied three times, the rule reduces the tetrahedron with a rotor on each edge to one equation in three step factors, a square net with unequal steps. That equation carries the cards of the closed surface of four faces, which was counted before from its faces. | The rule: 181,226 of 181,226 values of m, over every X at p = 3, 5, 7, 11. The tetrahedron: every field at p = 3 (3 of 3), and the reduction against the count at 39 of 39 values of M, p = 3 to 13. Cards: the same at 18 of 18 values of M. |
| The return sum was computed at all 39 points where the generator found a card, by continuing the series of each cell with its differential equation, and each part was tested against the values of the card. At the 20 special values that lie inside the range of the action, a part of the return sum is a value of the card in every case. At the 18 outermost special values it is a value of the card in 3 cases, and those 3 are multiples of the one number Z0 of the 4D mesh. The gluon surface has three such values: the real part of its return sum is (11/8) L(22.4.a.c, 2)/π² at M = 2 and −(9/8) L(54.4.a.d, 2)/π² at M = −6, and the imaginary part is −(1/4) L(108.4.a.b, 1)/π at M = 0. The rule that the return sum has a name exactly when L(card, 2) is not zero holds at 27 of 39 points. | Values to 46 digits or more, matches to 40 digits. Checks: Z0 to 39 digits, and the two known values of the 4D mesh at M = 4 and M = 0. Interior points 20 of 20, edges 3 of 18, the point that is not special 1 of 1. At the edges, L(card, 2) = 0 goes with no name at 10 of 10, and L(card, 2) ≠ 0 with a name at 3 of 8. |
| The name of a constant is decided by the rank of a group. A special value has singular points, each a cone over a quadratic form, and the determinant of the form gives a quadratic character χ. Every part of the return sum is a value of the card exactly when the card twisted by χ has rank 0, which means that its L-function does not vanish at s = 2. The underlying idea, proposed by the author, is that a constant has a name exactly when a point of a group has finite order. For one system, the quintic family, this mechanism is in the thesis of W. Yang (Oxford, 2018). The 4D mesh at M = 8 has the trivial character and a card of rank 0, and Z0 has a name. The gluon surface at its top value has a card of rank 1, and its return sum has none. Two constants without a name that share a twisted card of rank 1 are tied by whole numbers: 20 W(f3², 6) + 5√3 Im W(S33, −6) = 324 R for 54.4.a.a, and 3 W(f3², −3) + 2 W(three faces, tr U alone) = 243 R for 27.4.a.a, with R a period of the card. Both relations involve a gluon surface. | The rule: 29 of 29 special values with nodes over Q (rank 0 at 7, rank 1 at 22). Characters by counting at 12 primes, against the determinant by hand at 15 of 15 edges. Ranks from the LMFDB. The ties: 2 of 2 pairs, to 44 digits. A product over the primes up to 200,000 of the sizes of the group modulo p separates rank 0 from rank 1 at 19 of 19 twisted cards. |
| The cell R5 is the four-loop banana diagram, a Feynman diagram of two points joined by five lines of equal mass in two dimensions. The action of the cell is the denominator of the diagram, and the threshold of the diagram is the top value M = 25 of the cell. At M = 1 the diagram equals π⁴/6 times Z0, the constant of the 4D mesh, since both systems reach the card 6.4.a.a. At the threshold the twisted card has rank 1, so the node rule gives no closed form there in values of the card. | The moments of the diagram obey the recurrence of R5 at 7 of 7 orders. The value at M = 1 to 44 digits; it is known in the literature. A value at M = 25 was not found in three searches. A closed form for the diagram at 1 of 4 special values. |
| The node rule holds on the 14 hypergeometric families. Each family is a cell whose blocks are tied by a product, and its top value is the hypergeometric series ₄F₃ at 1. The character of the singular point is that of the product of the block sums and the weights. The rule predicts one named top value of 14, and one is named: 16 L(8.4.a.a, 2)/π² for the family (1/2, 1/2, 1/2, 1/2), which is the 4D body-centred lattice. The card without the twist predicts six. The top values without a name are tied to the constants of the earlier cells with the same twisted card. One tie gives the part without a name of the 4D mesh at M = 4 in closed form: (54 L(36.4.a.a, 2)/π² − 4 ₄F₃(1/3, 1/2, 1/2, 2/3; 1, 1, 1; 1))/(3√3) = 0.714713…. | The rule: 14 of 14, and 10 of 10 on the families not seen before; 9 of 14 without the twist. Characters by counting at 20 primes against the determinant by hand: 14 of 14. The count against PARI: 336 of 336. Ties: 3 of 3 pairs, to 44 digits. Top values to 55 digits. The one name is known in the literature. |
| The constants of the nets of two and three dimensions have names. The same scan was run on the 13 cells of two and three variables, which include the square, triangular, cubic and diamond nets, at their 36 special values. In two variables every constant is a logarithm of whole numbers over π (9 of 9). In three variables every part of the return sum is a whole-number multiple of L(card, 1)/π with one square root, at 20 of 20 special values with a known card; the simple cubic net gives 3√6 L(24.3.h.a, 1)/π = 1.5163860591…, the constant of Watson. The numbers without a name are specific to four variables. The triangular net stacked along a line has five special values whose piece is on no card of the deck. | [NOTES.md](../experiments/mesh_lfunction/NOTES.md), [low_dimension_scan.py](../experiments/mesh_lfunction/low_dimension_scan.py) |
| The return sum gives the measured curve of a net. Its imaginary part over π is the number of states per unit of energy, which photoemission and tunnelling measure. For eight nets the curve was computed from the recurrence of the cell and agrees with a direct count at 18 of 18 energies. Each special value is a feature of the curve (a step, a peak or a corner) with a closed form (15 of 15); in three dimensions the height at a corner is a card value, for example 6 L(8.3.d.a, 1)/π² for the simple cubic net. At every whole-number energy with a card between the special values the return sum is a value of that card (116 of 116). | [NOTES.md](../experiments/mesh_lfunction/NOTES.md), [states_per_energy.py](../experiments/mesh_lfunction/states_per_energy.py) |
| The special values of real hopping models are the energies that spectra quote. The models of graphene, silicon, copper and Fe3Sn2 from the JARVIS-WTB dataset have 12 to 104 states in the cell and step strengths that are not whole numbers. Their special energies (touching points, saddles, bottoms) were computed and compared with 14 measured energies: within 0.3 eV at 6 and within 1.0 eV at 14. The model equals the calculation it was fitted to at 12 of 13, so the differences are those of that calculation. The lowest band of silicon is the diamond net to 2.5% of its width. No L-function enters this comparison. | [NOTES.md](../experiments/mesh_lfunction/NOTES.md), [hopping_models.py](../experiments/mesh_lfunction/hopping_models.py) |
| The slope of the twisted card is computed from the constants of the system. Where the node rule says a constant has no formula, the twisted card vanishes at its centre and the next number is its slope L′(g, 2). A formula stated for the quintic alone (Bönisch, Golyshev and Klemm) writes the slope as a combination of four constants of the family. It holds at 12 of 12 hypergeometric families of rank 1 to 49 digits, each with its own fraction and logarithms; 11 of these were not found in the literature. At rank 0 the combination is −3 log 2 with no slope, and at rank 2 no relation with the second derivative exists. The same formula, built from the recurrence of a cell alone, holds at the top value of 6 of 6 cells of rank 1: the gluon surface (L′(114.4.a.d, 2) = 2.3345731040 from four constants of the surface, predicted before the run), the four-loop banana diagram and four more. In total it holds at 18 of 18 systems of rank 1 and covers 11 of the 15 twisted cards of rank 1 in the mesh scan. In units without a convention (the Petersson norm of the card) the fraction of every system is 1 over a whole number made of 2, 3 and the primes of its levels, at 17 of 18; the gluon surface has 5 over such a number. No simple rule gives that whole number. | [NOTES.md](../experiments/mesh_lfunction/NOTES.md), [slope_formula.py](../experiments/mesh_lfunction/slope_formula.py), [slope_cells.py](../experiments/mesh_lfunction/slope_cells.py), [slope_fractions.py](../experiments/mesh_lfunction/slope_fractions.py) |
| The bad primes of an L-function are the primes that divide the distance from the parameter to a special value. | 108 of 108 curves of the two shared planar families, 117 of 132 curves that belong to a single net, 94 of 94 cases in 3D and 38 of 38 cases in 4D |
| At the massless point M = 2n the L-function has fewer numbers per prime, and its bad primes are exactly the primes up to n. | 5 of 5 cases: n = 3, 4, 5, 6, 8 |
| In the plane, the density of states and the response at the origin are rational multiples of a period of the curve, and the free energy is a rational multiple of L′(0). | 17 of 17, 79 of 79 and 54 of 54 curves. The rule for the free energy fails at all 25 fractional parameters, and all three rules fail for the 15 curves that belong to a single net. |
| A single L-function occurs in several systems. | 15 L-functions occur in more than one area of physics. The triangular and honeycomb Ising magnets at dual temperatures have equal L-functions. |
| A zero of the L-function at the centre of its strip corresponds to exact waves with rational step factors. | On curved meshes: 33 of 33 cases with a zero, and 0 of 44 cases without |
| A pair of particles on a mesh of n directions is a free field on 2n directions. For n = 4 its L-function decomposes into pieces with multiplicities 1, 7, 20, 28 and 14. | 1240 of 1240 counts |
| On a curved mesh, a level that lies in a number field of degree d contributes 2d numbers per prime. | 178 of 178 counts for d = 1 and 2, and 27 of 27 counts for d = 3 |

The last three rows are results of the agent runs recorded in [mining](../mining/). Six independent checks of these
results were made, and all six agreed. The pieces of L-functions found to date are listed in
[mining/CARDS.md](../mining/CARDS.md). There are 663 pieces, of which 233 have a label in the LMFDB and 34 occur in
readings at more than one energy scale. The detailed tables are in [docs/RESULTS.md](RESULTS.md). The dated
record of every measurement is in [NOTES.md](../experiments/mesh_lfunction/NOTES.md), and the approaches that failed
are in [TRIED.md](../experiments/mesh_lfunction/TRIED.md).

## The Eight Parts of the Conjecture With Their Evidence, 20 December 2026

| Conjecture | Statement | Status |
|---|---|---|
| Degree | The number of numbers per prime is determined by the geometry. For a free field it equals the dimension of the mesh. | Confirmed for 2 to 5 directions in 144 of 144 cases, for 7 directions in 87 of 87 cases, and for 9 directions in 73 of 73 cases. |
| Transitions | A transition of a system is a value of the parameter at which its equation degenerates. | Confirmed for band edges, saddle energies, touching bands and the Ising critical temperatures, all of which were known beforehand. |
| Conductor | The primes of the conductor are the primes at which the parameter meets a transition. | Confirmed for 225 of 240 planar curves, 94 of 94 cases in 3D and 38 of 38 cases in 4D. |
| Fingerprint | Two systems with the same L-function share their exact quantities up to rational factors, and a duality appears as an equality of L-functions. | Confirmed in 15 cases. Systems with the same twisted card of rank 1 share a constant that has no name, in 4 of 4 pairs. |
| Values | The values and derivatives of the L-function at integers s are physical quantities of the system. | Confirmed in the plane at integer parameters and for the constants of the 4D mesh. It fails at fractional parameters. For the 11 cells of weight 4 the return sum at a special value is a value of the card exactly when the card twisted by the character of the singular point has rank 0, in 29 of 29 cases. The same rule holds for the top values of the 14 hypergeometric families, in 14 of 14 cases. |
| Rank | A zero at the centre corresponds to exact waves with rational step factors. | Confirmed on curved meshes, in 33 of 33 cases. |
| Group | The group of the L-function is the symmetry group of the system, and for a gauge field the gauge group appears in it. | Open. The group is orthogonal for an odd number of directions and symplectic for an even number. |
| Prediction | A row of the table predicts a transition or a property that had not been computed or measured. | Confirmed for properties in two tests. The rows of the meshes of 7 and 9 directions were written from the smaller meshes and then counted, and each holds in 143 of 143 cases. The row of 9 directions was published before any count on that mesh. The node rule predicted which one of 14 hypergeometric top values has a name, and that constants without a name are tied between systems, found in 4 of 4 pairs. No transition has been predicted. |

## The Results of the README up to 23 December 2026

The README carried these results until 23 December 2026, when it was shortened. They are kept here as they stood.

**The running of the couplings from the geometry and the arithmetic (21 December 2026).** Two inputs give the
first universal numbers of quantum electrodynamics and of the strong force. The geometry gives the steps of the
mesh with a turn on every edge and a gear on every face: for the electron the mesh derivative
D = Σ_μ wedge_μ (T_μ − 1) + contract_μ (1 − 1/T_μ) with the rule {wedge_μ, contract_ν} = δ_μν, and for the gauge
field the cost 2 (n − Re tr F) of a face with gear F in SU(n). The arithmetic gives the L-function of the mesh at
its massless point: the count modulo p of the free equation at M = 8 is the form 6.4.a.a. A weak wave of the
gauge field is put on the mesh, the weight of the other field is taken to second order in the wave, and the
result is the change of 1/g². For a long wave and a light mass m, with L = L(6.4.a.a, 2):

| Field | Change of 1/g² | Coefficient of the Logarithm |
|---|---|---|
| electron, 16 parts, charge 1 | (1/(3π²)) [ln(16/m²) + 6L] | 1/(12π²) for each of the 4 electrons in the 16 parts |
| charged scalar | (1/(48π²)) [ln(16/m²) − 6L] | 1/(48π²) |
| gluons of SU(n) | −(11n/(48π²)) ln(16/m²) − (7n/8) L/π² − n/16 + 1/(8n) | −11n/(48π²) |

- The coefficients of the logarithm are the running of the couplings at one loop. They come out exactly, as the
  fractions 2/3, 1/3 and −22/3 of an expansion, and each was written in its script before the run. The gluons carry
  the opposite sign to the electron, which is asymptotic freedom.
- The group enters through its roots. Every pair of roots sees the wave with its own charge, the squares of the
  charges sum to n, and the result for SU(3) equals the sum over roots of the result for SU(2) at 3 of 3 directions
  in the group.
- The constants belong to the mesh, and all three are built from one value of one L-function. Each was found by a
  search for a whole-number relation, to 47 digits or more.
- The gluon's constant reproduces a published number. Lüscher and Weisz (1995) give the relation between the
  coupling of the mesh and the MS-bar scheme as k1 = 2.135730074078457(2). The mesh gives
  k1 = 4π [1/16 − 1/(48π²) + (7/8) L/π² + (11/12) ln 2/π²] = 2.13573007407845757…, and the ratio of scales
  28.8093381 for SU(3) against the published 28.80934(1).
- No rule of perturbation theory was taken from outside. Each formula is the second-order change of a determinant,
  checked against the determinant itself on finite meshes, and the gluon's second-order cost is checked against the
  cost of the faces themselves.

Three limits are stated once. The results are of one loop. The link of each constant to the L-function is an
identity of numbers, and the count modulo p is that of the free mesh. The comparison with k1 takes one constant
of the continuum calculation, −1/(48π²), from outside. The scripts are
[vacuum_polarization.py](../experiments/mesh_lfunction/vacuum_polarization.py) and
[asymptotic_freedom.py](../experiments/mesh_lfunction/asymptotic_freedom.py).

**The free energy in a fixed gear (21 December 2026).** A cell with its step factors left free is the whole mesh,
so the electron's free energy in a fixed gear is the mean of the logarithm of the cell's equation P over a torus.
In the two cases where the L-function of P = 0 is known, the mean is a value of that L-function. On the square
net with 2 teeth on every face at energy 3, the count modulo p gives the curve 15.a and the mean is 6 L'(15.a, 0).
On the flat 4D mesh the mean is 12 L'(6.4.a.a, 0) + (14/3) ζ(3)/π² for each of its two copies. The curvature of
the mean in the gear is the vacuum polarization, to 8 digits. The 4D mesh with a gear of 2 teeth gives a new
number, 3.9124443414966574754…, whose L-function is the next target. The script is
[mahler_check.py](../experiments/mesh_lfunction/mahler_check.py).

| Result | Evidence |
|---|---|
| The three constants of first-order calculations on the 4D mesh are values of one L-function, 6.4.a.a, written f, and of its partner F: Z0 = 3 L(f, 2)/π², Z1 = 1/4 − 1/(3π²) − L(F, 2)/(12π²) and F0 = γ + 4 ln 2 + 2 L(f, 2). | 70 digits or more. The formula for F0 was not found in the literature. |
| A free field on a mesh of n directions contributes n numbers per prime, each of size p^((n−1)/2). The rows for 7 and 9 directions were written from the smaller meshes and then counted. | 144 of 144 cases for n = 2 to 5, and 143 of 143 for each of n = 7 and 9. |
| A gauge field on a closed surface of the mesh is a free field on another mesh. The count on F faces is a sum of F-th powers of one-face sums, each built from Kloosterman sums. | 540 of 540 values for SL(2, Z/p) and 144 of 144 for SL(3, Z/p). |
| The closed surface of three faces of SU(3) is a family with four numbers per prime. Its special values M = 18, 2, 0, −6, −9 carry the L-functions 114.4.a.d, 22.4.a.c, 108.4.a.b, 54.4.a.d and 33.4.a.b, and three of its constants are values of these. | The count over the whole group at 32 of 32 values of M. The constants to 40 digits. |
| The node rule states in advance whether a constant has a formula. The singular points of a special value give a quadratic character χ, and the constant is a value of the L-function exactly when the L-function twisted by χ does not vanish at its centre. | 29 of 29 special values in four variables, and 14 of 14 hypergeometric families. |
| Two systems that share a twisted L-function with one zero share their new constant, up to whole numbers. | 4 of 4 pairs, to 44 digits. |
| The slope formula: where the twisted L-function g vanishes at its centre, its slope L′(g, 2) is a fixed combination of four constants of the system. It was known for one family as a conjecture of Bönisch, Golyshev and Klemm. For the gluon surface, L′(114.4.a.d, 2) = 2.3345731040 was predicted and then computed from the surface. In units without a convention the fraction of each system is 1 over a whole number made of 2, 3 and the primes of its level. | 18 of 18 systems with one zero, to 49 digits, the four-loop Feynman diagram among them. The fraction at 17 of 18. |
| The constants of the nets of two and three dimensions of the first scan all have formulas. The simple cubic net gives 3√6 L(24.3.h.a, 1)/π = 1.5163860591…, the constant of Watson. The imaginary part of the return sum over π is the number of states per unit of energy, the curve that photoemission measures. | 29 of 29 special values, and 116 of 116 whole-number energies on eight nets. |
| The special energies of the hopping models of graphene, silicon and copper are the energies that measured spectra quote. The lowest band of silicon, germanium and tin is the diamond net. | 14 of 14 measured energies within 1.0 eV, and 4 of 4 models within 2% of the width of the band. |
| Crystal nets of the RCSR database. The L-function of a net at a special value belongs to one of 65 number fields Q(√D), and the nets counted occupy 10 of them: D = −3, −4, −7, −8, −11, −15, −20, −24, −40, −120. The body-centred net with 14 neighbours gives (7/2)√2 L(40.3.e.a, 1)/π = 1.3058903769…. Hexagonal close packing has the walk numbers of the face-centred net, and hexagonal diamond those of diamond. Six constants have an L-function and no formula, among them the top values of the NbO net, 1.7504108599…, and of fluorite, 1.5285877184…. | 21 of 25 nets gave an equation, and the constants are known to 50 digits. Every net with an equation of order 3 has formulas throughout; the six constants belong to nets of order 4 or more. |
| The field of an L-function of the 4D mesh. In four variables each prime ℓ has a field of its own. For 8.4.a.a, at the centre of the mesh, and ℓ = 11 it is the field of the roots of x⁴ − 2x³ − 4x² − 6x − 2: the way this polynomial factors modulo p gives a_p²/p³ modulo 11. | 428 of 428 primes below 3000. |
| The electron is the photon with four square roots. The square of the Dirac operator of the mesh is the photon's equation in the variables Xᵢ², because (X − 1/X)² = X² + 1/X² − 2. Its 16 zeros lie at the special values M = 8, 4, 0, −4, −8 of the 4D mesh in groups of 1, 4, 6, 4, 1, the grades of the geometric algebra of four dimensions. | Exact algebra. |
| The photon value with the full mesh derivative. The square of the derivative holds, beside the hopping, one term for each plane: the amount by which the two steps fail to commute, between a basis k-vector and its product with the bivector of the plane. For the half-turn value on one plane the equation is (M − u₃ − u₄)² = u₁² + u₂² + 4 on all 32 parts, where the hopping alone gives u₁² + u₂². The term acts as a mass: no state of the plane lies between −2 and 2, the special values gain √3, and the top value is 4 + 2√3. A special value carries 8 or 10 numbers per prime and a general M carries 12. The return sum at the top value is 1.5463998199…, and the number of states per unit of energy at the centre is 0.0947237. | Two identities of arrays of 32 rows. M = 2 at 7 of 7 primes; the constants to 45 digits. No form with two numbers per prime at 0 of 5 whole values of M. |
| Interacting QED on a cell of the 4D mesh. The action is the electron's term ψbar (D + m) ψ, with the full mesh derivative and a photon turn on every edge, and the sum over faces of 2 − F − 1/F. The electron has a solution only on a hypersurface P = 0 in the turns, and the solutions of the coupled equations are the critical points of the face sum on that hypersurface; the charge drops out of the list of solutions. On the cell of two sites the equation is (μ − S_A)(μ − S_B) = (h + 1/h + 2) + Σ ±(2 − g − 1/g) on all 32 parts: the spin term of the electron is half the photon's face sum. At a general mass the cell has 344 solutions, in polynomials of degree 1 to 4. From four sites on, P has degree 8 for each site. | The equation at 20 of 20 random turns; the field equations with ψ at 20 of 20 solutions; 81 of 81 solutions of an independent search on the list. Full symmetric group at 74 of 84 polynomials of degree above 2. |
| Asymptotic freedom on the 4D mesh. The gears of SU(n) do not commute, and the same method gives the change of 1/g² for a long wave: −(11n/(48π²)) ln(16/m²) − (7n/8) L(6.4.a.a, 2)/π² − n/16 + 1/(8n). The sign is opposite to the electron's. The group enters through its roots: SU(3) equals the sum over roots of the SU(2) result. A charged scalar gives (1/(48π²)) [ln(16/m²) − 6 L(6.4.a.a, 2)]. | The coefficients −11n/3 and 1/3 exactly, as fractions. The constants to 47 digits. The constant reproduces the published number k1 = 2.135730074078457 of Lüscher and Weisz to all 16 digits, and the ratio of scales 28.80934 for SU(3). The cost of a face to second order against the cost itself for SU(2) and SU(3); SU(3) against the roots at 3 of 3 directions. One loop. |
| The first level of SL(3, Z/N), taken as SU(3) modulo N, for N = 2, 3, 4, 5, 7, 8. As a mesh it stays between 0.034 and 0.043 while the circle's falls. On a loop it is p²/(p² + p + 1) at a prime. A face with a coupling has two phases that meet at one value, where the gap closes as 1/√order. The group has no elements near 1, so this stand-in does not test the mass gap. | 6 of 6 groups for each statement; the hand case 2/3 on the plane of 7 points. The centre of 3 elements appears at N = 7, the prime that splits in Q(√−3). Recorded in `TRIED.md`. |
| The stencil of the gluon field of SU(3) on the 4D mesh. With A = U − 1 on every edge, the failure of two steps to commute is (F − 1) T_ν T_μ = dA + A∧A: four terms for the edges of the face and two for the paths round it, with the three copies of the quark woven through the middle corner. The constraints sit on the cells: change of frame and conservation on vertices, the source law on edges, the two reorderings of three steps on cubes. The gears of two faces do not commute, so flux turns flux, and each level of gears between gears is about the square of the one before; the photon stops at the first. The term A∧A gives the constant wave a cost and makes a uniform gear unstable: the gluon's lowest level in a gear of angle φ is −φ, where the electron's is φ²/8 and a scalar's φ − φ²/8. | The six terms and every constraint to 10⁻⁹ or better at turns of size 1. Independent F on 2⁴ sites: 360 at A = 0 and 384 at a general field, as predicted. The gluon's level negative at 9 of 9 gears from 4 to 64 teeth; the number of negative levels 8 k L₁ at 10 of 10 cases. The gap itself is not derived. |
| Gear counting with the full mesh derivative. On a plane with a gear of N teeth the labels (the N-th powers of the steps) enter through τ = Y₁ + 1/Y₁ + Y₂ + 1/Y₂, and the equation is (τ − a_N(s))² = (2 sin(2π/N))² (16 − s²) h_N(s)², with coefficients in the real field of the N-th roots of 1. Hopping alone gives τ = a_N(s) with no square root, so the spin term adds exactly one quadratic step to the field of the teeth. The labels lie on one elliptic curve over that field. With 3 teeth this is the quark in the centre gear of SU(3): at s = 4 the curve is 3432.a4 and the mean of log P is L′(E, 0)/12; at s = 5 the field is Q(√−3), the field of the gear itself. | The form at N = 2 to 9 (8 of 8). The count of labels modulo p against the curve at 22 of 22 cases, p < 200. Six curves found in the LMFDB; sixteen lie beyond its range. L′(E, 0)/m(τ) = 24, 4, 1584 for 3, 4, 6 teeth, to 37 digits. |
| The gluon's own equation in a gear. For the charged gluon of SU(3) around a uniform gear of N teeth, the changes of frame are N zero levels and the physical gluon obeys one line in the labels, τ = a_N(s), over the real field of the N-th roots of 1. The gluon needs no square root; the quark's square root is its own. At s = 4 the gluon's τ equals the scalar's. The top of the gluon's band is above the massless value at every N, and no rung of the ladder stands out. At whole s with 3 and 4 teeth the labels lie on named curves over Q (3432.a4, 1320.f1, 840.f4, 510.e2, …), and the mean of log P is a whole fraction of L′(E, 0). | The line at N = 3 to 12 (9 of 9, to 10⁻⁹²). The array against the earlier numerical one to 10⁻¹⁵. Scalar and gluon at s = 4: 7 of 7. Whole ratios 4 to 816 at 10 of 10 curves, to 37 digits. Asymptotic freedom and the gap are not in this equation; they are in the cost summed over the four directions. |
| Group elements on the edges of the 4D mesh, counted. With one unit element of SU(3) on each direction, 18,569,088 of 216⁴ fields solve the gluon field equation, and in 1,492,992 of them no plane is a solution alone. On the solution whose flux turns the three copies by 0, ⅓ and ⅔ on every plane, the eight components of the field obey three equations in the level s and the four step factors. Their top level is 7 against 8 on the free mesh. One of the three shares the level between directions on an elliptic curve, where the free mesh has a line: 24.a4 at s = 0, then 240.a3, 360.a2, 1008.d3, 210.a2, 720.c6. | The field equation against a finite difference (5 × 10⁻¹⁰). The three equations at 1,600 levels (5 × 10⁻¹⁴). The curve's points at 258 of 258 primes. The operator is the covariant second difference of the eight components; the full wave operator is the next target. |
| Group elements with entries modulo p, counted on one face. In QED the roots of unity are both the values of the photon's turns modulo p and the tool of the count; for a group that does not commute the first becomes the group itself modulo p and the second becomes its characters. Two constant steps A, B have the flux F = A B A⁻¹ B⁻¹, and Frobenius's formula gives the pairs with flux F as \|G\| Σ χ(F)/χ(1). SU(2) modulo p is the rotors with a² + b² + c² + d² = 1. Per frame it has p + 4 flat settings, 1 with flux −1, and for a flux of scalar part k/2 the points of the surface x² + y² + z² − xyz − 2 = k, which number p² + [3 (k − 2 \| p) + (k² − 4 \| p)] p + 1. Here x, y, z are twice the scalar parts of A, B and AB, the form of X + 1/X for steps that do not commute, and the two square roots are the fields of the flux's turn and of its half. SU(3) modulo a prime that splits is SL(3, F_p): p² + p flat settings per frame, 8 more when p = 1 mod 3, and one for each element of the centre. The gluon field equation on one plane is counted with the same unknowns. | SU(2) at 5 of 5 primes from 3 to 13 for each count; the surface at 34 of 34 fluxes and its rule at 312 of 312 cases, p < 48. SU(3) flat at 4 of 4 primes (2, 3, 5, 7); the centre at p = 7, predicted before the run. The field equation: p + 5 solutions per frame for SU(2), flat and flux −1 only; 892 at p = 5 and 3,576 at p = 7 for SU(3). The hand case is the eight quaternions: 40 commuting pairs and 24 with flux −1. The flat and centre counts and the surface rule are known; the count with flux was not found in the literature. The unitary form at the primes that do not split is the next target. |
| A gauge field on a surface, summed modulo p. A torus of n faces carries a rotor of SU(2) modulo p on every edge, and a face with flux F has the weight e(β · 2⟨F⟩/p), the photon's Kloosterman weight with a group element in the place of the turn. The coefficients of the weight in the characters are the photon's Kloosterman sums in tooth numbers, on two gears: the units modulo p, with p − 1 teeth, and the elements of unit norm in the field of p² elements, with p + 1 teeth. The surface is then summed exactly. Counted by action s, the fields are made of free meshes with one direction for each face: the free mesh of n directions at energy s, and the net whose n step factors have product 1. Two faces carry the square net's curve at energy s (15.a at s = ±1, ±5), three faces the triangular net's (14.a, 20.a, 30.a, 36.a, …) beside the simple cubic mesh, and four faces the 4D mesh. For SU(3) the face weight summed over the group is the triangular net's sum on the three gears of (p − 1)², p² − 1 and p² + p + 1 teeth. | The coefficients at 3,788 of 3,788 cases, p = 3 to 31. The sum over characters against the direct sum over all fields at 104 of 104 values (n = 1 to 4; p = 3, 5, 7, 11). The decomposition into nets at 50 of 50 cases (n = 1 to 5). The 21 curves at every good prime from 5 to 31 on both gears, with labels that are those of the knowledge base's square and triangular nets. SU(3) at 12 of 12 values, p = 3, 5, 7. A surface only: the quark and the cells where three faces share an edge are the next targets. The parts are known; the nets inside the sum were not found in the literature. |
| A covariant derivative with the symmetry SU(3) and no mesh. On the line of one coupling t the derivative D = d + (N + tE) dt/t, with N one step up the three copies and E the step that closes the ring, has the equation θ³f = t f, θ = t d/dt, and the variety x + y + t/(xy), the weight of one face on the turns of SU(3). Its sums modulo p are the Kloosterman sums Kl₃(t), and each t gives a class of SU(3). The sums of the characters over the classes split by representation: (2,1) carries 14.2.a.a, (4,0) carries 14.4.a.b and (2,2) carries 6.4.a.a, and the weak end of (3,0) carries the character of Q(√−3). The primes of each level divide the norms of the weights of the representation. The pieces (3,1) and (5,0) have four numbers per prime and no label. | 75 or 76 primes of 75 or 76 from 5 to 397 for each form, an independent count that reproduces a theorem of Qin (arXiv 2305.04882). 3 of 3 levels for the rule of the norms. |
| The masses of the states of SU(3) and Frobenius. At the end t = ∞ of the same derivative the characteristic equation is λ³ = t, and a state (m₁, m₂, m₃) of a representation has the solution exp(3 (m₁ + m₂ω + m₃ω²) λ). Its mass is a whole number of Q(√−3), with mass²/9 among 1, 3, 4, 7, 9, 12, 13, …, and the state is massless modulo p where p divides that number. Where no state of a representation is massless, the pure part of its numbers of Frobenius has full rank; where a triple of states is massless, a pair of numbers is replaced by ±p^(a+b). The pieces (3,1) and (5,0) have their full factor at each prime. | 52 of 52 cases over (2,1), (4,0), (3,1) and (5,0) at 13 primes, counted over the fields of p, p² and p³ elements. The primes 7, 13 and 5, 7, 13 of the two pieces of rank 4 were predicted from the masses before the count. |
| The two ends of the derivative of SU(n), and the sources with a closed formula. The solution that decays at t = ∞ is (1/2πi) ∫ Γ(s)ⁿ t^(−s) ds, and its expansion at t = 0 carries γ, ζ(2), …, ζ(n − 1). Modulo p the source at t = 0 with eigenvalues the n-th roots of 1 has the closed formula C_n Σ e(nu/p) over uⁿ = t, the n exponentials of λⁿ = t read modulo p. Of the five sources of SU(3) with rational data, four spread their classes over SU(3) and the source {1, ω, ω²} has the closed formula. | Both ends against the integral for n = 2, 3, 4. The closed formula at 204 of 204 primes over n = 2 to 6. Moments of the trace 1, 2, 6 for four sources and 1, 5, 31 for the fifth. |
| The mass gap from lattice simulations, in units of the pole of the running. The gap of SU(n) in 4D, from Athenodorou and Teper (arXiv 2106.00364), divided by the scale Λ at which the running coupling has its pole, is 6.28(4)[21] for SU(3) and lies between 6.0 and 6.5 for n = 2 to 12. Its term in 1/n² is 0.28(4), against 0.93(4) for the gap in units of the string tension. 2π lies at 0.03 of the error and 6 at 1.27. The two candidates from the derivative on one coupling line fail: its dependence on n, and its ratios of masses against the lowest states of SU(3). | Eight values of n and the limit of large n, from the paper's tables. Dependence on n: 0 of 8. Ratios of masses: 2 of 7. Recorded in `TRIED.md`. |
| One loop of SU(3) counted by its residue. The number of elements of the group modulo p whose eigenvalues obey x³ − a x² + b x − 1 = 0 is N(a, b) = p⁶ + (p⁵ + p⁴)(r − 1) + p³ sgn, with r the number of roots modulo p and sgn the sign of the permutation that Frobenius makes of them: the three characters of the permutations of three roots. For SU(2) the count is p² + p sgn. The sign follows a rule in p modulo a fixed number, and the term r − 1 does not: for the class (a, b) = (0, −1) it is the modular form 23.1.b.a of weight 1, and the equation has no root modulo 13 and three modulo 59, two primes that are equal modulo 23. | 87 of 87 classes of SU(3) at p = 2, 3, 5, 7 and 41 of 41 classes of SU(2) at p = 2 to 13, by enumeration. By hand at p = 2: 56 + 24 + 24 + 64 = 168. The form at 302 of 302 primes below 2000. |
| A wave summed over the group modulo p. For SU(2) the sum of e(β tr U/p) over the group is p times the stretch classes minus the turn classes, and equals p times the sum over the eigenvalues alone; the mean over the group is the mean over the stretches divided by p + 1. For SU(3) it is p³ times the sum over the eigenvalues, and with tr U and tr U⁻¹ together one more term, the pure wave p⁴ (p − 1)(p + 2) e(−(β³ + γ³)/(βγ p)), carried by the loops with the eigenvalue −β/γ. The leftovers K of SU(2) summed over the waves are Σ K² = p² − p − 1, Σ K⁴ = 2p³ − 3p² − 3p − 1 and Σ K⁶ = 5p⁴ − 10p³ − 9p² − 5p − 1 − p² a_p, with a_p the numbers of 6.4.a.a. The ratio of the two means is a formula in p and is not the gap of the simulations. | Every element counted: 148 of 148 waves for SU(2) at p = 3 to 31; 46 of 46 and 157 of 157 for SU(3) at p = 2 to 11. By hand at p = 2: 64 + 56 − 24 − 24 = 72. The power sums at 76 of 76 primes each. The power sums are known. |
| The three kinds of loop of SU(3) under one wave, and the L-functions of its leftovers. With A the sum of the wave over the loops whose three eigenvalues are numbers modulo p, C over those whose eigenvalues Frobenius turns one place, and B over the mixed kind: C = A − 3p φ and B = −A + 2p φ, with φ the pure wave. For SU(2) the turn is minus the stretch. For the usual action the numbers n_E of stretches at each level E obey Σ n² = p³ + 2p² − (8 + 4s) p − 11 − a_p(6.4.a.a), with s = 1 for p = 1 modulo 3; the sums of cubes and fourth powers bring the forms 6.5.b.a, 6.6.a.a and 3.6.a.a. Two leftovers of SU(3) reach the form of the 4D mesh, where SU(2) needs six. | 7704 of 7704 waves at p = 5 to 43, and 264 of 264 for SU(2). The three power sums at 64 of 64 primes each. By hand at p = 5: 1 + 36 + 81 = 118. |
| One and two loops of SU(3) with a character of the level inside. The levels t and −8/t hold the same number of loops, so the sum with a character χ equals χ(−8) times its conjugate, and with the square character it vanishes at every prime where −2 is not a square. One loop leaves the form 32.3.d.a, which has the symmetry of √−2. Two loops leave four numbers of size p^(3/2) at each prime, in two pairs with whole sums where −2 is a square, 36 and −12 at p = 11: an L-function of degree 4 over Q and degree 2 over Q(√−2), with conductor 3072 = 2¹⁰ · 3, mirror sign +, and L(2) = 1.6199 at the centre. The LMFDB does not hold it, and it is recorded as a candidate new element. | The swap at 4090 of 4090 levels; the rule at 145 of 145 cases; one loop at 166 of 166 primes to 997; whole pairs at 80 of 80; the count over p³ numbers at 2 of 2; mirror symmetry to 61 bits. Six candidates named in advance against 6.28 and 1.437: 0 of 24 matches. |
| The values of the forms of the leftovers of SU(3). The forms 6.6.a.a and 3.6.a.a have the mirror sign + and do not vanish at the centre, s = 3: 1.1578 and 0.5600. Two steps in s are a rational number times π², for example L(6.6.a.a, 3) = (7/36) π² L(6.6.a.a, 1), so each form holds two independent real numbers. Set against the gap over the pole at SU(3), SU(2) and large n and against seven mass ratios of SU(3), the values with their inverses, ratios, powers of π and small whole factors match at the rate of chance. | 7 of 7 relations to 25 digits. Matches found against chance: 53 against 41.1 among 232 candidates, 518 against 527.1 among 4558, 5295 against 5202.3 among 46347. |
| Sums over all classes of SU(3), and the centre. Each class (a, b) has the curve y² = x³ − a x² + b x − 1 with a number of Frobenius t, and Σ sgn · t over all classes equals t₀³ − 3p t₀, the number of the class x³ = 1 taken three times round. A power of t inside the sum of the derivative leaves a number free of the choice of root exactly for the powers with values in the centre; SU(2) leaves ±p, and SU(3) to SU(6) leave a number that is new at each prime, for SU(3) p (a + bω) with a² − ab + b² = p. The loop round a sharp point of the classes turns the three eigenvalues one place, has order 6 on the curve of the class and returns the class x³ = 1. | 17 formulas for the sums over classes, at 112 of 112 primes (two at 58 of 58); −20 at p = 7. The centre at 76, 37, 37, 17, 37 primes for n = 2 to 6, all passing. The number of the centre is a classical identity and does not single out SU(3). |
| The count by action where three faces share an edge. Two sites are joined by k edges with a rotor of SU(2) on each, and every pair of edges is a face; with 4 edges, three faces meet at every edge, which is the incidence of the vectors and bivectors of a 4D algebra. The action is the norm of the sum of the rotors, m = s + k. Modulo p the count is N_k(m) = p^k (p² − 1) A_k(m) plus a polynomial in p, with A_k the count of the crystal (1 + Σx)(1 + Σ1/x) = m: the triangular net for 3 edges, and diamond at E² = m, the face-centred cubic net, for 4. Over the real numbers the density of the action is a differential operator with polynomial coefficients applied to the crystal's density of states, ρ = ½ m(4 − m) D for one face. The mean of the action at a real coupling follows from the closed paths of diamond. | 496 of 496 values of m for k = 2 to 6. 392 of 392 moments beyond those used for the operators. The mean against a Bessel integral: 16 digits at 5 of 5 couplings. |
| The mean of log P over the electron's step factors is a value of the L-function of P = 0. On the square net with 2 teeth on every face at E = 3 it is 6 L'(15.a, 0), and the count modulo p gives 15.a. On the flat 4D mesh it is the slope of 6.4.a.a. Its curvature in the gear is the vacuum polarization. | Ratio 6 to 30 digits and a_p at 8 of 8 primes. The 4D mesh with a gear of 2 teeth gives 3.9124443414966574754…, with no relation to the flat numbers in 4 searches. |
| The running of the charge on the 4D mesh. The electron stiffens a photon gear of wavelength N by δβ(N, m), computed from the second-order change of det(D + m). For a long wave and a light electron the change of 1/e² is (1/(3π²)) [ln(16/m²) + 6 L(6.4.a.a, 2)]. The logarithm has the textbook coefficient of QED, 1/(12π²) for each of the 4 electrons in the 16 parts, and the constant of the mesh is a value of the same L-function as the three first-order constants. | The coefficient of the logarithm exactly, as the fraction 2/3. The constant to 48 digits. The formula against the determinant on 3 of 3 finite meshes. One loop; the constant was not found in the literature. |
| Interacting QED on the two-site cell of the 4D mesh, in tooth numbers. The electron's weight is P⁸, and its mean over the turns outside the photon's weight is a table over whole numbers k on the three gears, the number of teeth by which the electron's walks turn each gear. One table gives the sum with Bessel functions (the laboratory), with N teeth, and with Kloosterman sums (modulo p). At m² = 1 and stiffness 1 the mean gear of a face rises from 0.6977746580 without the electron to 0.8023291987 on the plane with time and 0.8381557587 on the planes of space. | The table exactly at 5 of 5 random points modulo a prime, and against the direct sum over 18⁷ settings at 5,832 of 5,832 gear settings. One cell; three of the six planes carry a gear. |
| The same cell on the ladder of 2, 4, 8, 16 teeth. The field of the electron's levels is the real part of the roots of 1 with square roots of rank 5, 11, 174 and 16,822, the largest the primes that occur allow. It commutes at 2 and 4 teeth and not at 8 and 16, where pieces with 2 and with 4 numbers per prime appear (196 and 11,002). For one gear with 2ⁿ teeth the power of 2 in the product of the electron's polynomial rises by 2 at every rung, the growth law of Iwasawa with λ = 2, the double zero of the curvature at the flat gear. | Ranks exact by factorisation. 40 of 40 steps of the one-gear ladder; 12 of 12 odd masses give no power of 2. The orders 8 and 128 predicted for a cell of N sites are not tested by this cell. |
| The six rows that follow were computed with the hopping alone, without the plane term. They describe a particle with charge and no spin, and they are kept as results on that equation. In the row on the group of a family this concerns the photon values and not the cells. | [TRIED.md](../experiments/mesh_lfunction/TRIED.md) |
| A photon value q on one plane of the 4D mesh makes the two steps of the plane fail to commute: X₁X₂ = qX₂X₁. With q an N-th root of 1, the special values lie in fields of roots of 1 for N = 2, 3 and 4, and from N = 5 on their groups do not commute. | 8 of 8 factors for N = 2, 3, 4; N = 1 to 12 computed. |
| With q = −1 the L-functions of two numbers per prime are gone. Each special value carries one piece of 6 or 8 numbers per prime (two of 4 at M = 0), and adjoining roots of 1 does not split it. A general M carries 10, the order of the differential equation of the return sum. | 7 special values at the primes 11 to 31. The method returns 12.4.a.a exactly on the plain mesh, at 7 of 7 primes. |
| The constants of the mesh with q = −1. The return sum at the seven special values is known to 45 digits or more: 1.3978079061… at the top value M = 4 + 2√2, against 1.2394671218… without q. The number of states per unit of energy at the centre falls from 0.1436737 to 0.1146606. None of the constants is a combination of values of the forms of weight 4 of level 2^a 3^b up to 200. | 0 of 12 constants with a formula; 3 of 3 formulas recovered on the plain mesh in the same run. |
| The group of a family does not follow the force group. The spread of the numbers per prime over M has the moments 1, 3, 15 of the full symplectic group for the mesh with a photon value of order 2, 3 and 4 (10, 18 and 26 numbers per prime) and for cells that carry SU(2), SU(3), SU(4) and SU(5). The plain 4D mesh at any M is one piece of 4 numbers and the square-net curve at the same M, times p. | 10 of 10 systems; 39,000 values of M at primes from 2003 to 8009 for the photon values. The gluon surface is not among them. |
| The electron and a free photon value g, counted together on the smallest cell, with c the strength of the photon's own term. The photon value becomes one more direction of a net, which at c = 0 is the net cds. The special values are exact functions of c, and two kinds exist only with the force on: M = −2c − 1/(4c) + {2, 0, −2}, and the roots of a polynomial of degree 4 with group S4, x⁴ − 12x³ + 40x² + 96x − 688 at c = 1. The new levels are born and merge at three strengths: c = √2/8, 1/4 and (1 + √5)/8. | Formulas: 38 of 38 special values found by a direct search. Thresholds: 10 of 10 strengths. S4: 8 of 8 strengths. One cell with one photon value. |
| The electron and three free photon values on a two-site cell of the 4D mesh, one value for each plane through the direction of the two sites. The cell is solved exactly: each plane sits at one point of its cubic or at a corner, with one parameter shared by the planes. The special values are roots of polynomials of degree 1, 2, 3, 4, 5 and 10. Every polynomial of degree above 2 has the full symmetric group, up to S10, and the square roots are √2, √5 and √10. | 59 of 59 polynomials over four strengths. 60 of 60 special values found by a direct search are on the list. The three remaining planes carry no value on this cell. |
| The knowledge base holds 114 planar systems with 128 distinct L-functions of the LMFDB, and 15 of these occur in more than one area of physics. | [kb/INDEX.md](../kb/INDEX.md) |

The pieces of L-functions found to date are listed in [mining/CARDS.md](../mining/CARDS.md): 663 pieces, of which
233 have a label in the LMFDB. The full table of results is in [docs/RESULTS.md](RESULTS.md), the dated
record of every measurement is in [NOTES.md](../experiments/mesh_lfunction/NOTES.md), and the approaches that failed
are in [TRIED.md](../experiments/mesh_lfunction/TRIED.md).

## The Sections of the README on the Characters, the Fields and SU(3), up to 23 December 2026

The README carried these dated sections until 23 December 2026, when it was shortened. They are kept here as they stood. The reading of the unit of the field of the 12th roots of 1 as the scale of the gap was tested on SU(2) on that day and is recorded in [TRIED.md](../experiments/mesh_lfunction/TRIED.md).

**Characters, Source and Primes (22 December 2026).** The user restated how an L-function is attached to a
system: the first object to find for a system is its list of characters; the L-function is shaped by the source
terms; and the primes are tied to the residues of the differential operator. For SU(2) the three statements hold
in one example. The solutions of D f = 0, with D the geometric covariant derivative and the step taken in the
group, have the dimensions d = 1, 2, 3, …, and each has one character.

| Source | Series over the Solutions | L-Function |
|---|---|---|
| none | 1 + 1/2ˢ + 1/3ˢ + 1/4ˢ + 1/5ˢ + ⋯ | ζ(s) |
| the closed word a b a⁻¹ b⁻¹ held at the turn of four, with eigenvalues i and −i | 1 + 0 − 1/3ˢ + 0 + 1/5ˢ − ⋯ | L(s, χ₋₄) |
| the closed word held at the turn of three | 1 − 1/2ˢ + 0 + 1/4ˢ − 1/5ˢ + ⋯ | L(s, χ₋₃) |

The terms of the series are the solutions, one for each character. The source places the value of each
character at the source in front of its term, and so selects the L-function. In the residue formula of D the
poles lie at the characters, the series is the sum of their residues, and the primes are the poles of prime
dimension, which build the others: the term at 15 is the term at 3 times the term at 5. The step of Frobenius,
x → xᵖ on the eigenvalues, gives the factor of the prime p: i³ = −i and i⁵ = i, which are χ₋₄(3) = −1 and
χ₋₄(5) = 1.

An entry of the table is then read in four steps.

| Step | Content |
|---|---|
| 1 | The derivative D of the system and its group. |
| 2 | The characters, which are the solutions of D f = 0. |
| 3 | The source, which selects the L-function. |
| 4 | The primes: the poles of D from which the others are built. |

For SU(3) a solution has two labels (a, b), which are exponents of the eigenvalues, and the dimension
ab(a + b)/2. Frobenius multiplies both labels by p and the dimension by p³, so the labels lie on rays from the
origin, and on each ray SU(3) repeats the pattern of SU(2) with 3s in the place of s. On the ray of the labels
(n, n), with dimension n³, the character at the turn of three is χ₋₃(n), so this ray gives L(3s, χ₋₃); the same
holds with χ₋₄ at the class (1, i, −i) and with χ₋₇ at the turn of seven (120 of 120 labels). The series without
a source is ζ(3s) times the sum over the first labels of the rays, the pairs (a, b) without a common factor
(10 digits at s = 2). The dimensions of different rays do not multiply: 3 and 10 occur and 30 does not. The open
part of step 4 for SU(3) is the list of the rays and how they combine. With one closed word at the turn of three
the whole series is 4/3 of its ray (n, n).

The unit I of Cauchy's formula, with I² = −1, is in this frame a root of x² + 1, and Frobenius moves it:
Iᵖ = χ₋₄(p) I, so I³ = −I and I⁵ = I, and 2² = −1 modulo 5. A group brings roots of its own through the eigenvalues
of its classes: the centre of SU(3) brings ω, a root of x² + x + 1, on which Frobenius gives χ₋₃(p), and the turn
of seven brings a root of x² + x + 2, with χ₋₇(p) (68 of 68 cases for the three roots at the primes from 5 to
97). The character of the L-function is Frobenius acting on the root that the source brings. In Langlands'
form: at each prime the system leaves a class in its group, and each character of the group applied to those
classes gives one L-function. The term with 8 in the vacuum's factor of SU(3), described below, is present at
the primes where Frobenius fixes ω.

**The Characters as the Whole Numbers of a Field (22 December 2026).** The user asked for the essence behind the
clues collected so far. The statement that follows is offered as that essence. Its checks are in
`experiments/mesh_lfunction/character_field.py`.

A solution of D f = 0 on SU(3) is a sum of terms x^m₁ y^m₂ z^m₃ in the eigenvalues. The condition x y z = 1 makes
the exponents count only up to the addition of (1, 1, 1), and the number m₁ + m₂ω + m₃ω² ignores exactly that
addition, since 1 + ω + ω² = 0. A term of a solution is therefore a whole number of the field Q(ω), and the field
comes from the condition on the group of D. The three is x + y + z, and its terms are the numbers 1, ω and ω². A
turn of the three eigenvalues multiplies the number by ω, and a swap of two exchanges ω and ω², which is the
Galois group of the field. The label (a, b) of a solution is the number a + b (1 + ω).

| Group | Condition | Relation | Numbers of the Solutions |
|---|---|---|---|
| photon | none | none | the whole numbers |
| SU(2) | x y = 1 | 1 + (−1) = 0 | the whole numbers |
| SU(3) | x y z = 1 | 1 + ω + ω² = 0 | the whole numbers of Q(ω) |

The size of a solution in this picture is its norm, the number times its mirror, which is a² + ab + b². The norm
is what D² reads: on a term, D² gives 2/3 of the norm (2197 of 2197 terms), as it gives m² on the term xᵐ of the
photon, and on a solution the Casimir number is the norm divided by 3, less 1 (1600 of 1600 labels).

| Solution | Number | Norm | Casimir Number |
|---|---|---|---|
| vacuum, (1, 1) | √−3 | 3 | 0 |
| the three, (2, 1) | −2 + √−3 | 7 | 4/3 |
| the eight, (2, 2) | 2√−3 | 12 | 3 |

The dimension of a solution does not multiply, and the norm does. The series of the norms over the solutions is
an Euler product less the numbers on the walls:

    Σ over a, b ≥ 1 of (a² + ab + b²)⁻ˢ  =  ζ(s) L(s, χ₋₃) − ζ(2s)

It holds to 30 digits at s = 2, 3 and 4. The number of solutions of norm n is the sum of χ₋₃(d) over the divisors
d of n, less 1 where n is a square (3000 of 3000), and the number of solutions of norm up to X is L(1, χ₋₃) X to
leading order: 603,593 at X = 10⁶ against π/(3√3) = 0.6046. The primes of SU(3) in this sense are the primes of
Q(ω). By hand, 21 = 3 · 7: the vacuum times the three is the number −3 − 2√−3 of norm 21, the solution (1, 4) of
dimension 10. Each number is taken up to the six units ±1, ±ω, ±ω². The product of two solutions as numbers is not the product of two representations, which adds the
top exponents; its meaning for the system is open.

Frobenius is z → zᵖ on these numbers, read modulo p. It leaves the plain whole numbers and moves ω.

| Prime | ωᵖ | Frobenius | Solutions of Norm p | Characteristic Equation in T = p⁻ˢ |
|---|---|---|---|---|
| p = 1 modulo 3 | ω | leaves both roots | two, a solution and its mirror | (1 − T)² |
| p = 2 modulo 3 | ω² | swaps them | none | 1 − T² |
| p = 3 | ω = 1 modulo 3 | the roots coincide | the vacuum | 1 − T |

The three columns agree at 166 of 166 primes from 5 to 997. The product over the primes of the inverses of the
last column is ζ(s) L(s, χ₋₃). This is the Galois side of the L-function: it is built from Frobenius on the roots
of the extension alone. For three roots, the eigenvalues of a class with the equation x³ − a x² + b x − 1,
Frobenius leaves all three, swaps two or turns all three, with the equations (1 − T)³, (1 − T)(1 − T²) and
1 − T³.

The solutions also supply the entries of L-functions with two numbers per prime. At a prime p = 1 modulo 3 the
solution of norm p has the number A + B√−3 with A = 1 modulo 3.

| L-Function | Entry at p | At p = 7, Where A + B√−3 = −2 + √−3 | Test |
|---|---|---|---|
| the curve y² = x³ − 1 | χ₋₄(p) times the number plus its mirror | 4; the curve has 4 points modulo 7 | 80 of 80 primes |
| η(3z)⁸, the form 9.4.a.a | the cube of the number plus the cube of its mirror | 20 | 80 of 80 |

At the primes that are 2 modulo 3 both entries are zero (86 of 86). The cube also holds the dimension d of the
solution, as the difference of the two cubes divided by 6√−3 and taken without its sign, so that

    (entry of η(3z)⁸ at p)² + 108 d² = 4p³

at 80 of 80 primes: 400 + 108 · 9 = 1372 = 4 · 7³ for the three, and 4900 + 108 · 36 = 8788 = 4 · 13³ for the six.
The sign χ₋₄(p) in the first row is Frobenius on the unit I.

A state with the number z is massless modulo p where p divides the norm of z, and a whole number is zero exactly
when it is zero modulo every prime. The photon's own solution has the number 0 and is massless modulo every
prime. The six states of the eight that carry colour have norm 3 and are massless modulo 3 alone, the prime at
which ω = 1 and the roots coincide. The primes at which a state of a solution is massless are the bad primes of
the L-function of the sums of the derivative in that solution, at 52 of 52 cases counted (`mass_lattice.py`):
one solution of that count has states of norm 1, 4 and 7 and the conductor 14 = 2 · 7. A pole of the derivative
corresponds on this side to a prime at which roots coincide.

On the side of the classes the mass is a real number. A class with the equation x³ − a x² + ā x − 1 and the trace
a a whole number of Q(ω) has a stretch x, and its mass is log |x|. Of the 625 traces counted, thirteen have mass
0: the five classes of order 1, 2, 3, 4 and 6 times the centre, which are the whole classes of SU(3) itself. The
smallest mass above 0 is 0.67369, at the trace √−3, the number of the vacuum
(`experiments/mesh_lfunction/class_field_omega.py`). Its field is that of the three cube roots of 2, which
Frobenius permutes, and the three characters of that permutation group give ζ(s), L(s, χ₋₃) and L(s, ρ), the
last with the entries of η(6z) η(18z) (428 of 428 primes). The gap is a quotient of two of them:

    0.673688674165  =  ½ log(1 + ∛2 + ∛4)  =  L(1, ρ) / (2 L(1, χ₋₃))

to 15 digits, and 0.67364 from Frobenius counted at the primes below 10⁶. By hand, the entry of L(s, ρ) at p is
the number of roots of x³ = 2 modulo p, less 1: 0 at 5, where 3³ = 2; −1 at 7, where 2 is not a cube; and 2 at 31,
where 4³ = 2.

| Group | Field of the Characters | Classes of Mass 0 | Smallest Mass | As Values at s = 1 |
|---|---|---|---|---|
| photon | Q | all | none | |
| SU(2) | Q | the traces from −2 to 2 | 0.96242 at the trace 3 | √5 L(1, χ₅) |
| SU(3) | Q(ω) | thirteen | 0.67369 at the trace √−3 | L(1, ρ) / (2 L(1, χ₋₃)) |

The mass of every class counted is read in the same way from the L-function that Frobenius builds on its
eigenvalues: it is the value at s = 1, in a unit made of the square roots of the conductors, times a whole
number or half of one. For a class with whole a and b, x³ − a x² + b x − 1, the mass is k √|D| L(1)/(2π h), with
D the conductor and k and h whole numbers (102 of 102 classes, `class_field_mass.py`); among the 3721 such
classes with a and b from −30 to 30, five have mass 0 and the smallest mass above 0 is 0.28120, at x³ − x − 1,
whose L-function has the entries of η(z) η(23z) (429 of 429 primes). For the classes of SU(3) over Q(ω) whose
equation of degree 6 does not factor, the formula holds at 48 of 48.

The two sides are exchanged by a sum over the classes weighted by a bell in the mass. For SU(2) over Q the
weight of the trace t is a sum of values L(1, χ_d) over the conductors d with d u² = t² − 4; at the trace 3 it is
2 L(1, χ₅) = 0.86082. Summed over the traces up to 30,000, the vacuum's term is 0.99995, no value of D² lies at
r from 4 to 8.5, and ten separate values of D² = 1/4 + r² follow, the first at r = 9.5337, D² = 91.14
(`experiments/mesh_lfunction/classes_by_mass.py`).

The value of D² on a solution with the label (a, b) is norm/3 − 1, and the 1 is the norm 3 of the vacuum's
number divided by 3. A wave on the stretches has the label i (α, β) with α and β real, for which the norm changes
sign and the vacuum's term does not: D² = 1 + (α² + αβ + β²)/3 (500 of 500 labels,
`experiments/mesh_lfunction/vacuum_gap.py`). The vacuum's number is half the sum of the numbers of the field's own
states of positive charge. For SU(3) these are 1 − ω, ω − ω² and 1 − ω²; half their sum is 1 − ω², of norm 3.

| Group | The Field's Own States With Positive Charge | Vacuum's Number | D² of the Vacuum | D² of the Waves Starts At | First Separate Value of D² |
|---|---|---|---|---|---|
| photon | none | 0 | 0 | 0 | |
| SU(2) | one | 1/2 | 0 | 1/4 | 91.14 |
| SU(3) | three, each of norm 3 | 1 − ω², of norm 3 | 0 | 1 | 240.31 |

The separate values of SU(3) over Q are found from the mirror symmetry of their L-functions alone
(`experiments/mesh_lfunction/lfunction_search.py`). The symmetry Λ(s) = Λ̃(1 − s), written with several test
functions, gives linear equations in the entries a₂, …, a₁₀, and these have a solution only at the parameters of
an L-function. For SU(2) the search returns the ten values of the classes within 0.0001 (10 of 10). For SU(3) the
parameters are (p, q, −p − q) and D² = 1 + p² + pq + q², the norm of p − qω plus 1. With p + q up to 22 the search
returns fifteen L-functions of degree 3 and conductor 1, seven of them with D² below 364, where the list is
complete.

| p | q | D² | a₂ | a₃ |
|---|---|---|---|---|
| 14.14164 | 2.38039 | 240.31 | −0.1052 + 0.7507i | 1.2360 − 0.0391i |
| 16.40312 | 0.17112 | 272.90 | −0.4217 + 1.0680i | −0.7680 − 1.3133i |
| 13.59658 | 4.76468 | 273.35 | 1.0485 − 0.3752i | −0.4990 − 0.2790i |
| 16.05436 | 1.98365 | 294.52 | −0.8522 + 0.4180i | 0.6743 − 0.3315i |
| 15.31863 | 4.19173 | 317.44 | 0.3354 + 0.3459i | −0.2726 − 0.9728i |
| 18.19482 | 0.49255 | 341.26 | −1.1544 + 1.9098i | 0.3367 − 0.1075i |
| 17.50093 | 1.90553 | 344.26 | −0.2845 + 0.0117i | 0.4242 + 0.4622i |

The entries are free in the search, and the product rules a₄ = a₂² − conj(a₂) and a₆ = a₂ a₃ hold at 15 of 15.
The characteristic equation at a prime p is x³ − a_p x² + conj(a_p) x − 1, the equation of a class of SU(3), and
its three roots lie on the unit circle at 45 of 45 cases (p = 2, 3, 5): Frobenius at p is a turn of SU(3), and
the entry is the character of the three on it. For the first L-function at p = 2 the turn has the angles 29.57°,
105.49° and −135.06°. By hand, the first value of SU(2), r = 9.5337 with a₂ = −1.0683, gives as its square the
point (19.0674, 0) with a₂ = 0.1413, and the search returns (19.06739, 0) with a₂ = 0.1413. The fifteen
L-functions are those of the tables of Farmer, Koutsoliotas and Lemurell for SL₃ of the whole numbers; the step
of 1 is a property of the group, and its relation to the mass gap of the field over space and time is open.

The same search was run for the form of SU(3) over Q(ω), whose waves have one parameter t and D² = 1 + t²
(`experiments/mesh_lfunction/picard_search.py`). Its L-function has degree 6 over Q, real entries on the norms of
Q(ω), and the conductor 27. No computed values for this group were found in the literature. With free entries the
equations do not fix the entries. With the product rule imposed and every entry inside the bounds of a turn, the
residual over t from 5 to 8.4 falls below 2 × 10⁻⁹ at 49 of 851 points for the sign +1, against a median of
0.0009, and at 0 of 851 for the sign −1. Two candidate values follow: t = 7.0725, D² = 51.02, where the entry at 3
is −1.000 and the entry at 9 is 2.04 against 2.00 from a rule that was not imposed; and t = 6.627, D² = 44.92,
where that rule fails. Neither is confirmed by a second method, and the search does not separate values above
t = 7.95.

These searches use tools from outside the frame of this section, and they are recorded as checks. Within the
frame the step above the vacuum is one line: D² of a solution is its norm less the norm of the vacuum's number,
divided by 3. The vacuum's number √−3 = ω − ω² is the Gauss sum of the character χ₋₃ at the prime 3, the one prime
at which the roots of ω coincide.

The mass gap then has the following statement. At each prime a solution gives a class of SU(3), which is a turn
or a stretch, and the real numbers count as one more prime, where the class is the pair (p, q). A solution is a
stretch at every prime or a turn at every prime.

| Solution | At the Prime 2 | At the Real Prime | D² |
|---|---|---|---|
| the vacuum | a stretch: the character of the three is 2 + 1 + 1/2 = 3.5, above the bound 3 of a turn | a stretch of size 1 | 1 − 1² = 0 |
| the first separate value | a turn with the angles 29.57°, 105.49° and −135.06° | a turn | 240.31 |
| a value inside the gap | a turn | a stretch of size σ between 0 and 1 | 1 − σ² |

The third row is what the statement excludes. The fifteen L-functions of SU(3) over Q are turns at the primes 2,
3 and 5 (45 of 45) and at the real prime (15 of 15). The statement is the conjecture of Ramanujan and Selberg,
which is proved in some cases and open in general; a derivation shows that the mirror symmetry, which ties the
classes at all the primes into one L-function, excludes a mixed solution.

On the side of the sums the statement was measured for SU(2) (`experiments/mesh_lfunction/kloosterman_turns.py`).
The Kloosterman sum S(c) = Σ e((x + 1/x)/c) is the trace of a turn at each prime (9,592 of 9,592 primes below
100,000). The sum of S(c)/c over the moduli up to X stays between 1.95 and 2.05 from X = 1,000 to 100,000 and
holds oscillations in log X whose first two frequencies, 19.07 and 24.35, are twice the first two values
r = 9.5337 and 12.1730. The frequency of an oscillation carries the real prime, and its size carries the ordinary
primes: with the weight m x + 1/x the size is multiplied by the entry a_m (4 of 4 within 0.02). A turn at each
prime alone allows the growth X^(1/2); the absence of growth is the cancellation between the primes.

**The Mass Gap From One Field (23 December 2026).** The user asked for the simplest account of what a proof of
the mass gap would state and how: the characters of the derivative, the field of algebraic numbers in which its
solutions exist, and the primes permuting those solutions, with mass, confinement and asymptotic freedom read
from that. The account is recorded here as a conjecture in four lines.

| Step | Statement | By Hand |
|---|---|---|
| Characters | The solutions of D f = 0 are the characters of the group, and the labels (a, b) are their frequencies. | the vacuum (1, 1), the three (2, 1), the eight (2, 2) |
| Field | A label is a whole number of Q(ω), where ω is a root of x² + x + 1, and its size is its norm a² + ab + b². | the vacuum has norm 3, the three 7, the eight 12 |
| Primes | Frobenius x → xᵖ permutes the two roots ω and ω², and the solutions move with the roots. | 7 leaves the roots, 5 swaps them, and at 3 they coincide: x² + x + 1 = (x − 1)² modulo 3 |
| Gap | The two roots differ by ω − ω² = √−3, of norm 3, which is the vacuum's number up to a unit. D² of a solution is (norm − 3)/3. | the vacuum 0, the three 4/3, the eight 3 |

The gap is then the discriminant of the field: the two roots that Frobenius permutes are a finite step apart.
The field of the photon is Q, which has one root and no difference, and its step is 0.

| Property | Statement in the Field | State |
|---|---|---|
| Mass | the norm of a solution less the norm of the vacuum's number | measured: 500 of 500 labels |
| Confinement | the residue of a solution modulo √−3, which is a − b modulo 3 and is the charge of the centre {1, ω, ω²}: 0 for the vacuum and the eight, 1 for the three, 2 for its mirror | a reading, checked by hand on these four |
| Asymptotic freedom | none yet; the target is the whole number 11 of 11/3 | open |

Mass and confinement come from the same number in this account: √−3 sets the step, and division by √−3 sorts the
solutions into three kinds. The prime 3 is the one prime at which Frobenius does not separate ω from ω².

The four lines give the step for the characters. For the waves built from them, the step is the statement above
that a solution is a turn at every prime or a stretch at every prime, and the conjectured reason is a product
formula: a solution is one object seen from every prime at once, as the number 2 has the size 2 at the real prime
and 1/2 at the prime 2, with product 1. The vacuum is that case exactly, the size of a number read at each prime.
The part to be proved is that no wave is a stretch at the real prime alone.

**The Characters as the Generators of the Waves (23 December 2026).** The user's picture: the characters are
the generators of the waves, a solution is a whole combination of characters, and the waves are built from
these. A whole combination is a sum of characters with whole-number counts, and every product of characters is
one. By hand, the three times its mirror is the vacuum plus the eight: (2, 1) × (1, 2) = (1, 1) + (2, 2), with
the dimensions 3 · 3 = 1 + 8. D² is read term by term, and the mass of a wave is the D² of its lightest term. The
norms of the characters run 3, 7, 12, 13, and no norm lies between 3 and 7, so no D² lies between 0 and 4/3.

Three items are open.

| Open Item | What Is Missing |
|---|---|
| Which combinations are waves | The step from 3 to 7 holds for single characters. No rule yet states which whole combinations the field allows, so the lightest allowed term is not fixed: the three gives 4/3 and the eight gives 3. |
| The unit | D² is a pure number here. The measured gap has a unit, set by the running, and asymptotic freedom has no statement yet. |
| What the primes add | The step from 3 to 7 needs only that the norms are whole numbers. Frobenius has not yet been used for the mass itself. |

A candidate for the first item is confinement, the residue 0 modulo √−3. It removes the three and leaves the norms
divisible by 3: the vacuum at 3 and then the eight at 12, which gives the step D² = 3. SU(2) has a step of the
same kind, from 0 to 3/4, so the step alone does not single out SU(3). The conjecture is that the difference lies
in the third item: SU(3) is the first group in which Frobenius has something to move.

| | SU(2) | SU(3) |
|---|---|---|
| Field of the characters | Q | Q(ω) |
| Frobenius | moves nothing | permutes ω and ω² |
| The vacuum's number | 1, which has no prime in it | √−3, the prime over 3 |
| Prime at which the roots coincide | none | 3 |
| Confinement reads modulo | 2, which is not the vacuum's number | √−3, the vacuum's number |

For SU(3) the vacuum lies on a prime, and that one prime sets both the step and the sorting by confinement. The
conjecture is that the first two open items, the allowed combinations and the unit, are both read at the prime 3.

**Frobenius on the Generators, and the Tie Between the Primes (23 December 2026).** Frobenius is x → xᵖ on the
eigenvalues of a character, and the result is a whole combination of characters
(`experiments/mesh_lfunction/frobenius_on_generators.py`). By hand at p = 3, the three x + y + z goes to
x³ + y³ + z³ = the ten − the eight + the vacuum. Frobenius of a character agrees with its p-th power modulo p,
count by count (42 of 42), and it multiplies the charge of the centre by p, as it does ω (80 of 80).

| Prime | Frobenius on ω | Frobenius on a Generator |
|---|---|---|
| p = 1 modulo 3 | leaves it | keeps its kind |
| p = 2 modulo 3 | swaps ω and ω² | swaps the kind of the three with that of its mirror |
| p = 3 | the roots coincide | sends every generator to the kind of the vacuum |

At p = 3 every term has a norm divisible by 3 (16 of 16), and the lightest term above the vacuum is the eight,
D² = 3, at 15 of 15 generators. The vacuum is the one generator that Frobenius leaves in place. The candidate
rule for the allowed combinations, residue 0 modulo √−3, is what Frobenius at 3 produces.

A measured mass is a real number, and a real number comes from the factors of all the primes multiplied
together, as π/(3√3) = (2/3)(5/6)(7/6)(11/12)(13/12) ⋯ comes from Frobenius on ω. The missing piece is the law
that ties the primes into one product for a wave. Langlands' recipe for a product takes a class of the group at
each prime and a generator to read it.

| Source of the Class at p | One Object Read at Every Prime | L-Function |
|---|---|---|
| Frobenius on the roots of a polynomial | the polynomial | yes |
| the derivative's sum at one strength of the wave, Σ e((x + y + z)/p) over x y z = 1 | none | no |
| the derivative's sums over all strengths of the wave | one equation | yes: 6.4.a.a, 6.6.a.a, 3.6.a.a, 6.5.b.a |

The second row was tested (`experiments/mesh_lfunction/derivative_product.py`). The class is a turn of SU(3) at
9,592 of 9,592 primes below 100,000 and the product has no pole, but the sum Σ a_n e^(−n/X) grows from 3.7 to
27.8 over X from 125 to 4,000, as it does for classes drawn at random, where a true L-function of conductor 1
stays at 0.352. Two leads for the unit failed and are recorded in `TRIED.md`: Frobenius at 3 repeated on one
generator gives powers and no logarithm (`frobenius_ladder.py`), and this product.

The conjecture for the tie is the swap of generators and classes, which is Poisson summation on the whole
numbers of Q(ω). In the measure of D², norm/3, the generators are the lattice of all whole numbers and the kind
of the vacuum is that lattice times √−3. The vacuum's number is the mismatch between SU(3) and its dual group,
which is SU(3) with its centre removed, and the mass gap is conjectured to be that mismatch. Three checks pass
(`experiments/mesh_lfunction/poisson_swap.py`).

| Check | Result |
|---|---|
| The swap | The sum of e^(−2πt · norm/3) over all generators with the j-th character of the centre equals √3/t times the same sum at 1/t over the kind j: 38 digits at 9 of 9 cases. The three characters of the centre are exchanged with the three kinds. |
| The tie | The mirror symmetry of ζ(s) L(s, χ₋₃) holds to 38 digits with the 3 of √−3 and to 0 digits with 1, 2, 4 or 9. |
| A wave | Each prime π of Q(ω) is turned by the cube of its number, with the sign of its residue modulo √−3. The sum Σ a_n e^(−n/X) settles at 0.6143, the mirror symmetry holds to 62 bits at the conductor 9, and the same turns dealt to the primes in another order wander to −4.6. |

By hand at p = 7, the prime 2 + 3ω has the cube −19 − 18ω and the entry 20. A turn of no finite order is tied
across the primes when one number of the field is read at every prime. The wave of the third check is the form
9.4.a.a, with two numbers per prime. For SU(2) the mismatch with the dual is 2 and the vacuum's number is 1, so
the conjecture is special to SU(3). The unit remains open.

**A Wave of SU(3) Tied by One Number of a Field, and the Mass Gap as One Claim (23 December 2026).** The tie was
carried to SU(3) with the field K of a cube root of 2, which has three numbers per prime
(`experiments/mesh_lfunction/cubic_field_wave.py`). A whole number x of K has two sizes, |x_r| at the real root
and |x_c|² at the complex pair. A prime P of K with the number x and the norm p^f is turned by exp(−i a λ), with
λ = (3/2) log |x_r| − (f/2) log p, and the class of SU(3) at p is made of the turns of the primes of K over p.

| Check | Result |
|---|---|
| The class is a turn of SU(3) | 17,982 of 17,982 primes below 200,000 |
| Mirror symmetry of the product read by the three | 229 bits at the conductor 324; 7 bits or fewer at 36, 108, 972 and 2916 |
| The label at the real prime moved by a tenth | 9 bits, and the sum Σ a_n e^(−n/X) grows from 1.65 to 3.43 where the fixed label settles at 2.26 |
| The reading of the eight | the entry of L(s, ρ) at 14,995 of 14,995 primes that do not split in three |

The number of a prime is fixed only up to the unit ε = 1 + ∛2 + ∛4 of K, and the turn must not depend on that
choice. This fixes the label a at the real prime:

    a · (3/2) log ε = 2πn,       frequency × mass = (2π/3) n,       m = ½ log ε = 0.67369.

The mass m is the smallest mass on the side of the classes, found above as L(1, ρ)/(2 L(1, χ₋₃)). The first wave
has a = 3.1088 and D² = 1 + 3a²/4 = 1 + π²/(3m²) = 8.2487. By hand, 3.1088 · 1.5 · 1.3474 = 6.2832 = 2π.

A stretch at the real prime is the label a = iσ, which reads the unit as exp(σ (3/2) log ε), and this is 1 only
for σ = 0. The unit has the size 1 at every ordinary prime, and the tie requires the real prime to read it as 1
also. For the waves of this kind, the statement that a solution is a turn at every prime follows from the unit
not being 1, with no estimate.

| Piece | Statement |
|---|---|
| The gap | A wave tied by a number of a field is not a stretch, because it does not see the field's unit. |
| The swap | The frequency of the wave times the mass of the class is a whole multiple of 2π/3. |
| The value | D² − 1 = π²/(3m²), and m is a quotient of two products over the primes read at s = 1. |

The conjecture is then one claim: every wave of SU(3) has an object behind it that all the primes read, as a
number of a field is read here, and the mass gap follows from that object in the way it follows from the unit.
The claim is Langlands' conjecture for these waves, so the question of the gap is reduced to it and is not
proved. Three items remain open.

| Open Item | State |
|---|---|
| Every wave | The argument needs a field behind the wave. For a wave with no source, such as the first of the fifteen at D² = 240.31, no field is known. |
| The gap of the gluon field | The wave here has D² = 8.2487 and a source, the conductor 324. It is not shown to be the lightest state of the field. |
| The measured scale | D² is a pure number. |

The wave is a character of Hecke of a cubic field carried to three numbers per prime, which is known
mathematics read in the terms of this section.

**The Points as the Primes: A Gauge Choice as a Number Generated by Primes (23 December 2026).** The user takes
the derivative D as the definition of the states, with a group element at every point implicit in it, and stated
two intuitions: every gauge choice is a number generated by primes, and the characters are "the categories of
oscillations". The conjecture built on them is that the points of the field are the primes.

| | Field | Gauge Choice | Unchanged by It |
|---|---|---|---|
| Photon | a number at every prime | one rational number, 2^a 3^b 5^c ⋯, applied at all of them | the product of the sizes |
| SU(3) | a group element at every prime | one group element with rational entries | the waves on the group with whole entries |

By hand, the gauge choice 6 = 2 · 3 has the size 6 at the real prime, 1/2 at the prime 2, 1/3 at the prime 3 and
1 elsewhere. The product is 1, so the choice is invisible, and that is gauge invariance. A character is a
category of oscillation, and its label is the frequency. The category is what no gauge choice changes; inside a
category the gauge moves the oscillations among themselves, in one block of d² per character
(168 = 1 + 9 + 9 + 36 + 49 + 64 on the group of 168). The unit ε of a field is the gauge choice that no prime
generates, since its size is 1 at every ordinary prime, and the result of the last section came from it: the
turn must not depend on the choice of ε.

With this framing the states of the gluon field are the waves, sorted by character at each prime, and the mass
gap is one claim: every wave is a turn at the real prime. A turn there is a real label a, and D² = 1 + 3a²/4 is
at least 1, so nothing lies between the vacuum at 0 and the floor at 1, which is the vacuum's own norm divided
by 3. The form of a proof is taken from the oldest gap in arithmetic, that a whole number other than 0 has size
at least 1.

| | A Whole Number of Q(ω) | A Wave |
|---|---|---|
| Read at each ordinary prime | its size there, at most 1 | a class of SU(3), a turn, of size exactly 1 |
| Read at the real prime | its norm | its mass |
| The tie | the sizes at all the primes multiply to 1 | one object behind the wave that every prime reads |
| The gap | the norm is at least 1 | the mass is at least the floor |

By hand, 2 + 3ω has the norm 4 − 6 + 9 = 7: the size 7 at the real prime, 1/7 at the prime over 7 and 1
elsewhere. The tie is Langlands' step, and it is taken for all the waves at once by Poisson summation, which
equates a sum over the waves with the vacuum's term plus a sum over the classes with whole entries. Such a class
has an equation x³ − a x² + b x − 1, so it is a unit of a cubic field, and its mass is the logarithm of the
unit. On the line of one unit the swap is the relation frequency × mass = 2πn/3. A stretch among the waves is a
second growing term in the count of the whole classes by mass, beside the vacuum's, and the mass gap is the
claim that the count has the vacuum's term and oscillations alone.

The wave of the last section was carried to four fields (`experiments/mesh_lfunction/cubic_field_floor.py`).

| Field | m = ½ log ε | D² at n = 1 | Frequency × Mass | Mirror Symmetry, Bits | Conductor | Sign at n = 1, 2, 3 |
|---|---|---|---|---|---|---|
| ∛2 | 0.67369 | 8.2487 | 2.09440 | 229 | 324 | ω², ω, 1 |
| ∛3 | 1.26234 | 3.0645 | 2.09440 | 242 | 729 | 1, 1, 1 |
| ∛5 | 2.40599 | 1.5683 | 2.09440 | 241 | 2025 | ω, ω², 1 |
| ∛6 | 2.89497 | 1.3925 | 2.09440 | 242 | 2916 | ω², ω, 1 |

The class is a turn of SU(3) at 12,973 of 12,973 primes below 30,000 over the four fields, and the conductor is
three times the discriminant at 15 of 15 waves. The wave at 8.2487 is not the lightest of its kind: D² falls
toward the floor 1 as the unit grows, and no wave of this kind is the lightest. Frequency × mass is 2π/3 at
n = 1 in 4 of 4 fields and 2π at n = 3. A guess named before the run, that n modulo 3 shows in the conductor at
the prime 3, failed: the conductor is 324 at n = 1 to 6. The label n modulo 3 shows in the sign of the mirror
symmetry, which is a cube root of 1 and is 1 where 3 divides n, at 12 of 12 waves on ∛2, ∛5 and ∛6. By hand on
∛2, the prime over 3 has the number 1 + θ, and (1 + θ)³ = 3ε, so its turn is e^(−2πin/3). On ∛3 that number is
θ itself, θ³ = 3 with no unit, and the sign is 1 at every n.

| Open Item | State |
|---|---|
| The points as the primes | The framing is taken and not derived from D. |
| The count | That the whole classes have one growing term, the vacuum's, is the gap restated. It is Selberg's kind of conjecture and is proved for almost all the waves with no source (Miller, 2001). |
| The scale | In this framing a size is a logarithm: log p at a prime and log ε for a unit. The rational numbers have the units ±1 alone, so they carry no scale, as the equation carries none. The candidate for a measured pure number is frequency × mass, which does not depend on the field; it is 2π at n = 3, against 6.28(4)[21] for the gap over the pole in the simulations, and the field of ∛3 shows that the sign does not single out n = 3. The 11 of asymptotic freedom has no statement. |

**The States as the Whole Numbers That Are Not Rational, and the Vacuum at the Prime That Ramifies
(23 December 2026).** The user's angle is that D is the whole definition: its characters are the kinds of
oscillation, its gauge choices are numbers built from primes, so D carries its own L-function, the sum over the
oscillations factored over the primes, and the mass gap is read from that function directly. The user asked for
a quantum field theory and a mass gap from this, "simple and elegant". The theory is built from the characters
of D alone (`experiments/mesh_lfunction/vacuum_ramified_prime.py`).

| Piece | In Q(ω) | By Hand |
|---|---|---|
| A label (a, b) | the whole number a + b(1 + ω), of norm a² + ab + b² | the three (2, 1) is 3 + ω, of norm 7 |
| Gauge | the rational numbers times the units | the numbers with a = 0, b = 0 or a + b = 0, where the character vanishes: 3,720 of 3,720 |
| A state | a whole number that is not rational | Frobenius has something to move |
| The vacuum | the one prime that ramifies, √−3 up to a unit | (1, 1) is 2 + ω, of norm 3 |
| A neutral state | the vacuum's number times a whole number β, with D² = norm(β) − 1 | the eight (2, 2) is 2 times the vacuum: D² = 4 − 1 = 3 |
| The partition function | ζ(s) L(s, χ₋₃) − ζ(2s) | a free gas with one particle for each prime of Q(ω), less the gauge states |

The centre does not act on a label exactly where its number is divisible by the vacuum's number (8,100 of 8,100
labels), and D² = norm(β) − 1 holds at 2,700 of 2,700 of those. The number of states of norm N is the number
of ways to build N from the primes of Q(ω), less 1 where N is a square, at 3,000 of 3,000 values of N.

The mass gap is 3. The norms of β run 1, 3, 4, 7, 9, 12, 13.

| Norm of β | State | D² | Reason |
|---|---|---|---|
| 1 | the vacuum | 0 | |
| 2 | none | | Frobenius at 2 swaps ω and ω², so no number has norm 2 |
| 3 | gauge | | the vacuum's number times itself is 3 times a unit, which is rational |
| 4 | the eight | 3 | the prime 2 times the vacuum |
| 7 | the ten and its mirror | 6 | a prime over 7 times the vacuum |

The gluon is the prime 2 times the vacuum. The photon has no gap because its field is Q: every number is
rational, so every number is gauge. Mass is what the rational numbers do not reach.

The rotors of 4D give the same structure in Q(i). The group is SU(2) × SU(2), a label (m, n) is the whole number
m + ni of norm m² + n², the walls are the rational numbers times the units (3,720 of 3,720), and the vacuum
(1, 1) is 1 + i, the prime that ramifies. A label on which the centre does not act is the vacuum's number times
γ (8,100 of 8,100), with D² = (norm(γ) − 1)/2 (4,050 of 4,050), and the count of states by norm is that of the
gas of the primes of Q(i) less the gauge states (3,000 of 3,000).

| Norm of γ | State | D² |
|---|---|---|
| 1 | the vacuum | 0 |
| 2 | gauge: (1 + i)² = 2i | |
| 4 | the vector, 2 (1 + i) | 3/2 |
| 5 | the bivector, (1 + i)(2 − i), and its mirror | 2 |

The bivector F has D² = 2, which is spin 1. The derivative D over 4D with SU(3) therefore lives in Q(i) and Q(ω)
together, the field of the 12th roots of 1, with the vacuum at the two primes that ramify, 2 and 3. The gluon is
the pair of the bivector and the eight.

| | Rotors of 4D | SU(3) |
|---|---|---|
| Field | Q(i) | Q(ω) |
| The vacuum | 1 + i, over 2 | √−3, over 3 |
| Gauge | the rational numbers | the rational numbers |
| D² of a neutral state | (norm − 1)/2 | norm − 1 |
| First state | the vector, 3/2 | the eight, 3 |
| The gluon | (1 + i)(2 − i), D² = 2 | 2 √−3, D² = 3 |

**The Pair Has a Scale: the Four Characters of the 12th Roots of 1 and the Unit 2 + √3 (23 December 2026).**
A label of the pair is (α, β), with α in Q(i) for the rotors of 4D and β in Q(ω) for SU(3), and D² adds over
the two groups (`experiments/mesh_lfunction/pair_partition.py`):

    D² = (norm(α) − 2)/4 + (norm(β) − 3)/3,        12 D² + 18 = 3 norm(α) + 4 norm(β) = n.

The function of D² for the pair is the sum of n⁻ˢ over all the pairs of whole numbers,

    ζ(s−1) L(s, χ₁₂) − ζ(s) L(s−1, χ₁₂) + L(s, χ₋₄) L(s−1, χ₋₃) − L(s, χ₋₃) L(s−1, χ₋₄),

at 20,000 of 20,000 values of n. The four characters 1, χ₋₄, χ₋₃ and χ₁₂ are those of the field of the 12th
roots of 1, each term pairs two whose product is χ₁₂, and no other function enters. By hand at n = 7 = 3 + 4,
the four units of Q(i) times the six units of Q(ω) give 24, and the formula gives −4 at the divisor 1 and 28 at
the divisor 7. The states are these pairs less the gauge terms, counted once (60,000 of 60,000).

| s | Value | Reading |
|---|---|---|
| 1, of χ₁₂ | log(2 + √3)/√3 = 0.760345996 | the scale |
| 2 | a pole, with the residue π²/(6√3) | |
| 3 | 0.434257922646 | 10 digits against the direct sum |

The character χ₁₂ belongs to neither part. It is the character of Q(√3), since √3 = −i √−3, and it brings a
unit of infinite order.

| Field | Roots of 1 | Units of Infinite Order | Logarithm of the Unit |
|---|---|---|---|
| Q(i), the rotors of 4D | 4 | none | |
| Q(ω), SU(3) | 6 | none | |
| The 12th roots of 1, the pair | 12 | one, of size² 2 + √3 | 1.316957897 |

By hand, (2 + √3)(2 − √3) = 1. The unit is (1 + √3)/(1 + i): at the prime 2 the vacuum of the rotors, 1 + i,
and the number 1 + √3 are the same prime of the pair, and the unit is their quotient. The zeta function of the
field has the residue π² log(2 + √3)/36 = 0.361051485 at s = 1.

| System | Gap | Scale |
|---|---|---|
| The photon, Q | none | none |
| The rotors of 4D alone, Q(i) | 3/2 | none |
| SU(3) alone, Q(ω) | 3 | none |
| D over 4D with SU(3), the 12th roots of 1 | the states below | log(2 + √3) |

The lowest states of the pair on which neither centre acts are the vector at D² = 3/2, the bivector at 2, the
eight at 3, and the gluon, the bivector with the eight, at 5.

**The Gap in Units of the Scale (23 December 2026).** A unit is a gauge choice, so the turn of a prime must not
depend on it (`experiments/mesh_lfunction/pair_unit_wave.py`). The field of the 12th roots of 1 has two sides,
and a whole number x has a size at each, |x₁|² and |x₂|². A prime P with the number x is given the turn
exp(−i a λ), with λ = ½ log(|x₁|²/|x₂|²), the size on one side against the size on the other. The unit has
λ = log(2 + √3), so the wave exists exactly where

    frequency × scale = 2πk.

| | k = 1 | k = 2 | k = 3 | Frequency Moved by a Tenth |
|---|---|---|---|---|
| Frequency | 4.770984 | 9.541968 | 14.312953 | 5.248083 |
| Frequency × scale | 6.283185 | 12.566371 | 18.849556 | 6.911504 |
| Mirror symmetry at the conductor 144, four numbers per prime, bits | 131 | 120 | 100 | 3 |
| Mirror symmetry over Q(√3) at the conductor 12, two numbers per prime, bits | 221 | 203 | 193 | 4 |

At the four other conductors tried on each side the mirror symmetry holds to 5 bits or fewer. With the
frequency moved by a tenth the sum Σ a_n e^(−n/X) runs from −1.9 to −44.3, and at k = 1 it settles at 2.20. By
hand at p = 13 = (4 + √3)(4 − √3), the prime 4 + √3 reads ½ log((4 + √3)/(4 − √3)) = 0.4636. Read over Q(√3)
the wave has the conductor 12 and the character χ₁₂, the level and the character of the function of D². The gap
in units of the scale is 2π = 6.2832, and the gap over the pole in the simulations is 6.28(4)[21]. The first
wave on a circle of any length has this product, so the number tests the reading of the gap as the frequency and
of the pole as the scale, and no other part of the theory.

The ratios of the next states are the test that depends on the particulars, and the first attempt failed. With
the rule fixed before the comparison, that the states are the waves at k = 1, 2, 3 and the mass is the
frequency, the second and third over the first are 2 and 3, against 1.437(11) and 1.549(16) in the simulations:
0 of 2. The three are one wave and its overtones and carry no rotor label, where the measured states differ in
spin and in mirror symmetry. The field allows a wave to carry rotor labels (n₁, n₂) at its two sides where
n₁ + 5 n₂ is divisible by 12, and by hand the unit's turns, −π/4 and 3π/4, place the labels (2, 2) at
frequency × scale = π. A second rule, the mass as the norm of the label, places that tensor below the scalar,
against the order of the simulations (by hand, not run).

**The Rotor of D as an Exponential (23 December 2026).** The user's picture: "the rotors themselves will pick
up SU(3) characters along with usual DSTA bivectors and be exponentials." In the field of the pair, i and ω lie
in one plane. With i as the volume element I of the algebra, ω is the exponential exp(2πI/3), and every whole
number of the pair is an exponential with a stretch and a turn.

| Number of the Pair | As exp(stretch + I · turn), at One Side |
|---|---|
| i | exp(I π/2), a quarter turn: the volume element |
| ω | exp(2πI/3), a third of a turn: the centre of SU(3) |
| the 12th root of 1 | exp(I π/6): by hand, 2π/3 − π/2 = π/6 |
| the unit (1 + √3)/(1 + i) | exp(0.6585 − I π/4): a stretch and a turn, with no prime in it |
| the prime 2 − i | exp(0.8047 − 0.4636 I): the stretch is ½ log 5 |

A rotor of D is then the exponential of a bivector times stretch + I · turn. The stretch is the boost, and the
turn holds the characters of SU(3) beside the ordinary rotation.

| Statement | Content |
|---|---|
| A wave reads a rotor through its exponent | The wave is exp(i (frequency × stretch + label × turn)). The frequency pairs with the stretch, and the rotor and colour labels pair with the turn. Every wave built in these sections has this form. |
| Exponents add | For a combination of two states the stretches add and the turns add. A state with no colour is one whose colour turns cancel. The mass is the stretch, the logarithm of the size. |

The second statement is the rule for the mass of a combination, which the theory lacked. The next target is the
list of the lowest combinations with no colour under this rule, set beside the seven lowest states of SU(3) in
the simulations.

**The Wave as Three Whole Numbers (23 December 2026).** The user's guess: "the harmonic side of Langlands might
encode both 4D and SU(3) in its waves." It does (`experiments/mesh_lfunction/pair_wave_labels.py`). The field of
the 12th roots of 1 has three subfields of degree 2, and a number x of the field has a norm down to each:
y in Q(√3), γ in Q(i) and β in Q(ω), with x² · norm(x) = y γ β (149 of 149 numbers). The logarithm of x has one
part from each, and a wave is the exponential exp(i α·θ) of the three parts θ with three whole numbers α.

| Part of θ | Field | Whole Number in α | Frobenius Keeps It Where |
|---|---|---|---|
| The stretch, ½ log(y₁/y₂) | Q(√3) | N, with frequency × scale = πN | p ≡ 11 modulo 12 |
| The turn of 4D, the angle of γ | Q(i) | j₄ | p ≡ 5 |
| The turn of colour, the angle of β | Q(ω) | j₃ | p ≡ 7 |

Frobenius at p is p modulo 12, which is the pair (p modulo 4, p modulo 3): what it does to I and what it does to
ω. It keeps the part of the field it fixes and flips the other two (149 of 149 for each of the three), and at
p ≡ 1 it keeps all three.

The gauge choices are the units of the field: the 12 roots of 1 and the unit u = (1 + √3)/(1 + i). The roots of
1 make j₄ and j₃ whole. The unit stretches and turns, and by hand u² = (2 + √3) · i · (−1): one step of
stretch, a quarter turn in Q(i) and a half turn in Q(ω). The wave reads exp(iπ(N + j₄ + j₃)) on the unit, so
the waves of the pair are the triples with

    N + j₄ + j₃ even.

The rule was tested on the mirror symmetry of the product of each wave at the conductor 144, for 12 pairs
(j₄, j₃) and 3 pairs of labels that the roots of 1 do not allow, each at N = 0, 1, 2. The symmetry holds to
119 bits or more exactly where the rule gives a wave and to 9 bits or fewer elsewhere: 44 of 44.

| Labels (j₄, j₃) | Lowest Frequency × Scale |
|---|---|
| (0, 0) | 0, the vacuum, and then 2π |
| (1, 0) and (0, 1) | π, with no wave at 0 |
| (1, 1) and (2, 0) | 0 |

The step of the frequency is π over the scale, and its parity is set by the labels. The ladder at 2πk of the
section above is the row with no labels. A wave with j₄ + j₃ odd has no state at frequency 0, and its floor,
π/log(2 + √3) = 2.3855, comes from the unit alone. The next target is D² of a wave as a function of
(N, j₄, j₃), fixed before the comparison with the seven lowest states of SU(3) in the simulations.

## The README From "From D to a Whole Number" to the Results, as It Stood on 23 December 2026

The README carried these sections until the evening of 23 December 2026, when it was reduced to the general chain, the
comparison of a mesh with a gauge field, and the table of systems. They are kept here as they stood: the worked case of
the gauge field of SU(3), the table of entries, the example of the square net, the conjectures and the results.

#### From D to a Whole Number

For the gauge field of SU(3) the chain runs from D to a whole number and its wave in six steps, once for each of
its two groups of rotations.

| Step | What Happens | Rotations of Spacetime, From ∇ | Rotations of SU(3), From A |
|---|---|---|---|
| D | D = ∇ + A carries two groups of rotations. | the rotors of four dimensions, generated by the bivectors | the elements of SU(3), which rotate colour |
| Rotations | The eigenvalues of a rotation are turns. A character, a solution of D f = 0, is a sum of products of whole powers of the eigenvalues. | a quarter turn has the eigenvalues i and −i | terms x^m₁ y^m₂ z^m₃, with x y z = 1 |
| Field extension | The exponents count turns, and a relation among the turns makes them one number of an extension. | I² = −1, so the labels (m, n) are read as m + ni in Q(i) | 1 + ω + ω² = 0, so (m₁, m₂, m₃) is m₁ + m₂ω + m₃ω² in Q(ω) |
| Frobenius | x → xᵖ permutes the roots, which decides how p factors in the extension. | i⁵ = i, and 5 = (2 + i)(2 − i); i³ = −i, and 3 stays prime | ω⁷ = ω, and 7 = (3 + ω)(3 + ω²); ω² replaces ω at 2, and 2 stays prime |
| Whole number | A state is a whole number of the extension, a product of those prime factors, and its norm gives D². | Z[i]: the bivector is (1 + i)(2 − i), with D² = (5 − 1)/2 = 2 | Z[ω]: the gluon state is 2 times √−3, with D² = 4 − 1 = 3 |
| Rotor wave | A whole number is an exponential, exp(stretch + I · turn), which is the form of a rotor. A wave has whole numbers as its frequencies, which count turns. | 2 − i = exp(0.8047 − 0.4636 I) | ω = exp(2πI/3) |

For the gluon both sets of labels apply. The bivector with the gluon state has D² = 2 + 3 = 5, and the two
extensions together are Q(i, ω).

#### Langlands: The Numbers and the Waves

| Side | Object | For SU(3) in Four Dimensions |
|---|---|---|
| Galois side | the factor of each prime, from Frobenius on the roots | (1 − T)² or 1 − T² with T = p⁻ˢ, and the entries of η(4z)⁶ and η(3z)⁸ |
| Harmonic side | a wave on the numbers of the extension, with whole numbers as frequencies | wave(x) with the frequencies (j₄, j₃, N) in Q(i, ω) |

Langlands' correspondence states that the two sides give one L-function: each record of Frobenius is the
spectrum of a wave. This is measured here at 365 of 365 primes, and the rule for the frequencies at 44 of 44
cases. The conjecture is that the wave of the harmonic side is the physical one: the Hestenes wave of the gluon
field, F = f exp(I k·x) with a character of SU(3) in the exponent, has the frequencies (j₄, j₃, N).

### The Extended Periodic Table

An entry of the table is a system with its extension and its L-function. The periodic table orders the elements
by the shells, which are representations of the rotation group, and the standard model orders the particles by
the representations of its gauge groups. An L-function is likewise attached to a representation, so the same
format continues into regimes the known tables do not cover: gluon fields, Feynman diagrams, and meshes of four
and more dimensions. The table is ordered by the geometry of a system and by its group.

| Entry | Extension | L-Function |
|---|---|---|
| SU(2) with no source | Q | ζ(s) |
| SU(2) with a source held at a quarter turn | Q(i) | L(s, χ₋₄) |
| SU(2) with a source held at a third of a turn | Q(ω) | L(s, χ₋₃) |
| An electron on the square net at energy 5 | the points of a curve of genus one | 15.a |
| A crystal net of three dimensions at a special value | one field Q(√D), among 65 possible, of which the nets counted occupy 10 | for the simple cubic net, 24.3.h.a |
| The mesh of four dimensions at its top value | a field for each prime ℓ | 6.4.a.a |
| The electron on the mesh of four dimensions | the photon's extension with four more square roots | the photon's, in the squares of the step factors |
| The gauge field of SU(3) | Q(ω) | ζ(s) L(s, χ₋₃), and the form η(3z)⁸ |
| The gauge field of SU(3) in four dimensions | Q(i, ω) | the waves with three frequencies |

By hand, the solutions of D f = 0 on SU(2) have the dimensions 1, 2, 3, …, and with no source their series is
1 + 1/2ˢ + 1/3ˢ + ⋯ = ζ(s). A source held at a quarter turn has the eigenvalues i and −i, and it puts the value
of each character in front of its term: 1 − 1/3ˢ + 1/5ˢ − ⋯ = L(s, χ₋₄). Frobenius gives the signs: i³ = −i and
i⁵ = i.

The table has three columns so far, by the number of zeros of the L-function at its centre.

| Zeros at the Centre | Constants of the System | Systems |
|---|---|---|
| 0 | Every constant is a value of the L-function. | The 4D mesh at its top value; the nets of two and three dimensions (29 of 29). |
| 1 | One new constant, tied to the slope of the L-function at its centre. | 18 systems, among them the gluon surface and the four-loop Feynman diagram. |
| 2 | Two new constants are expected. | One family, with the L-function 864.4.a.a. |

The new constants occur only in four variables. This is the first measured structure that the regimes beyond
ordinary matter have and ordinary crystals do not.

### Example

The simplest entry is an electron on the square net. It shows the chain on a mesh.

An electron on the square net gains the factor X for each step in one direction and Y in the other, and its
energy is E = X + 1/X + Y + 1/Y. At energy 5 the equation is

```
X + 1/X + Y + 1/Y = 5
```

| Stage | At Energy 5 |
|---|---|
| Count modulo a prime | Modulo 7 the values of X + 1/X for X = 1, …, 6 are 2, 6, 1, 6, 1, 5. Two of them sum to 5 only as 6 + 6, which occurs for 4 pairs (X, Y). These are the solutions that Frobenius leaves in place. |
| Number at each prime | The equation is a curve of genus one, and its count modulo a good prime p is p − 3 − a_p. Hence a_7 = 0. The count is 12 modulo 11 and modulo 13, so a_11 = −4 and a_13 = −2. |
| L-function | These numbers are those of the L-function 15.a in the LMFDB. |
| Physical value | The average of 1/(5 − X − 1/X − Y − 1/Y) over all waves is 0.254049840024. It is the response of the net at the point where it is driven, and it equals a period of the curve divided by 2π. |
| Conductor | The equation degenerates at E = −4, 0 and 4, the edges and the middle of the band. The distances from 5 are 9, 5 and 1, with prime factors 3 and 5, and the conductor is 15. |

The same L-function occurs for a screened charge on the square net, and for the electron in a magnetic field of
half a unit of flux per face at E = ±3.

### The Gauge Field of SU(3)

The main entry is the gauge field of SU(3). Here the chain is read from D itself, with no mesh. The parts below
follow it: the numbers and Frobenius first, then the waves, then the Fourier analysis as a whole.

#### Characters as Algebraic Numbers

A solution of D f = 0 on SU(3) is a sum of terms x^m₁ y^m₂ z^m₃ in the eigenvalues. Since x y z = 1, the
exponents count only up to adding (1, 1, 1). The number m₁ + m₂ω + m₃ω² ignores exactly that, since
1 + ω + ω² = 0. A term is therefore a whole number of Q(ω), and the field comes from the group.

| Group | Condition | Relation | Numbers of the Solutions |
|---|---|---|---|
| photon | none | none | the whole numbers |
| SU(2) | x y = 1 | 1 + (−1) = 0 | the whole numbers |
| SU(3) | x y z = 1 | 1 + ω + ω² = 0 | the whole numbers of Q(ω) |

| Piece | In Q(ω) | By Hand |
|---|---|---|
| A label (a, b) | the number a + b(1 + ω), with norm a² + ab + b² | the quark state (2, 1) is 3 + ω, norm 7 |
| Gauge | the rational numbers times the units | 3,720 of 3,720 |
| A state | a whole number that is not rational | |
| The vacuum | the prime that ramifies, √−3 | (1, 1) is 2 + ω, norm 3 |
| A state the centre leaves alone | the vacuum times a whole number β, with D² = norm(β) − 1 | the gluon state (2, 2) is 2 times the vacuum: D² = 4 − 1 = 3 |

The centre leaves a label alone exactly where its number is divisible by √−3 (8,100 of 8,100), and
D² = norm(β) − 1 holds at 2,700 of 2,700 of those.

#### Frobenius and the Primes

Frobenius is z → zᵖ on these numbers, read modulo p. It leaves the plain whole numbers and moves ω.

| Prime | ωᵖ | States of Norm p | Factor in T = p⁻ˢ |
|---|---|---|---|
| p = 1 modulo 3 | ω | two, a state and its mirror | (1 − T)² |
| p = 2 modulo 3 | ω² | none | 1 − T² |
| p = 3 | the two roots coincide | the vacuum | 1 − T |

The columns agree at 166 of 166 primes from 5 to 997. The product of the inverse factors is ζ(s) L(s, χ₋₃): the
L-function is built from Frobenius on the roots alone. The states are counted by the same primes. The number of
states of norm N is the number of ways to build N from the primes of Q(ω), less 1 at a square (3,000 of 3,000),
and the partition function is ζ(s) L(s, χ₋₃) − ζ(2s): one particle for each prime of Q(ω), less the gauge states.

The primes also generate the gauge choices.

| | Field | Gauge Choice | Unchanged by It |
|---|---|---|---|
| Photon | a number at every prime | one rational number, 2^a 3^b 5^c ⋯, applied at all of them | the product of the sizes |
| SU(3) | a group element at every prime | one group element with rational entries | the waves |

By hand, the number 6 = 2 · 3 has the size 6 among the real numbers, 1/2 at the prime 2, 1/3 at the prime 3 and
1 at every other prime. The product is 1, so the choice is invisible.

#### The Lowest States

The norms of β run 1, 3, 4, 7, 9, 12, 13.

| Norm of β | State | D² | Reason |
|---|---|---|---|
| 1 | the vacuum | 0 | |
| 2 | none | | Frobenius at 2 swaps ω and ω², so no number has norm 2 |
| 3 | gauge | | √−3 squared is 3 times a unit, which is rational |
| 4 | the gluon state, of dimension 8 | 3 | 2 times the vacuum |
| 7 | two states of dimension 10 | 6 | a prime over 7 times the vacuum |

The lowest D² above the vacuum, among the states the centre leaves alone, is 3. This is a statement about D on
one copy of the group. For the photon the extension is Q itself: every number is rational, so every number is
gauge, and no state lies above the vacuum. The gap of the field in four dimensions is a separate question,
outside the conjecture.

The rotors of four dimensions give the same structure in Q(i), the field of I.

| | Rotors of 4D | SU(3) |
|---|---|---|
| Field | Q(i) | Q(ω) |
| The vacuum | 1 + i, the prime over 2 | √−3, the prime over 3 |
| Gauge | the rational numbers | the rational numbers |
| D² of the vacuum times a number of norm n | (n − 1)/2 | n − 1 |
| First states | the vector at 3/2, the bivector at 2 | the gluon state at 3 |

With both sets of labels, the bivector with the gluon state has D² = 2 + 3 = 5.

#### The Sums of D Over Its States

For each group, the sum over its states of dimension × character at one special class × q^norm is a modular
form with a product formula (`experiments/mesh_lfunction/pair_eta_sides.py`).

| Group | Special Class | Sum | First Terms | Level |
|---|---|---|---|---|
| Rotors of 4D | a quarter turn, the class of I | η(4z)⁶ | q − 6q⁵ + 9q⁹ | 16 |
| SU(3) | a third of a turn, the class of ω | η(3z)⁸ | q − 8q⁴ + 20q⁷ | 9 |

Both hold at 2,500 of 2,500 terms. The −6 is the bivector and the −8 is the gluon state. The exponents 6 and 8
are the dimensions of the two groups, and the levels are powers of the primes under the two vacuums. The entries
at the primes are Frobenius numbers.

| Form | Entry at p | Test |
|---|---|---|
| η(4z)⁶ | the square of the number of norm p in Q(i), plus its mirror | 180 of 180 primes |
| η(3z)⁸ | the cube of the number of norm p in Q(ω), plus its mirror | 178 of 178 primes |

#### Bivectors and the Volume Element

The field of the photon is one bivector F with the equation ∇F = 0. A wave is a constant bivector times an
exponential in the volume element I:

    F = f exp(I k·x),        ∇F = k f I exp(I k·x).

The equation leaves one condition, k f = 0. Multiplying by k again gives k² f = 0, so k² = 0. The photon is
massless because the condition forces it.

| Role of I | Content |
|---|---|
| Duality | Multiplying by I turns the electric part of F into the magnetic part. I sends grade k to grade 4 − k, so a bivector stays a bivector in four dimensions only. |
| The wave | exp(I k·x) is the oscillation. I commutes with bivectors and squares to −1. |
| The arithmetic | I is a root of x² + 1, the i of Q(i). Frobenius moves it: I stays at p = 1 modulo 4 and goes to −I at p = 3 modulo 4. |

The gluon wave has the same parts, and the group adds its characters to the exponent.

| Part | Photon | Gluon |
|---|---|---|
| The constant piece | a bivector | a bivector with a colour state of SU(3) |
| The exponent | I k·x | I k·x with a character of SU(3) |
| The condition | k f = 0, from ∇ | the same line with D in place of ∇ |
| What it gives | k² = 0 | an open target |

The condition for the gluon, with D in place of ∇, is the next step of this part.

#### Rotors and the Frequencies of the Wave

A rotor of spacetime is exp(b (stretch + I · turn)/2), with b a unit bivector. The stretch is the boost and the
turn is the rotation. The two extensions of the gluon field together are Q(i, ω), the field of the 12th roots
of 1, and every number of it has this form.

```
                      Q(i, ω)                         the gluon wave
                    /    |    \
                Q(i)   Q(√3)   Q(ω)
           rotations   stretch   characters
        of four dimensions       of SU(3)
                    \    |    /
                         Q                            the gauge choices
```

The extension Q(i, ω)/Q has degree 4, and it holds a number that neither Q(i) nor Q(ω) has: √3 = −i · √−3, with
√−3 = 2ω + 1.

| Number | Extension | As exp(stretch + I · turn) |
|---|---|---|
| i | Q(i) | exp(Iπ/2): a quarter turn, the volume element |
| ω | Q(ω) | exp(2πI/3): a third of a turn, from SU(3) |
| ω/i | Q(i, ω) | exp(Iπ/6): a 12th of a turn, since 2π/3 − π/2 = π/6 |
| the prime 2 − i | Q(i) | exp(0.8047 − 0.4636 I): the stretch is ½ log 5 |
| the unit (1 + √3)/(1 + i) | Q(i, ω) | exp(0.6585 − Iπ/4): a stretch and a turn, with no prime in it |

A number x of Q(i, ω) has a norm down to each middle field: γ in Q(i), β in Q(ω) and y in Q(√3). The turn of
four dimensions θ₄ is the angle of γ, the turn of colour θ₃ is the angle of β, and the stretch t is
½ log(y/y′), with y′ the mirror of y under √3 → −√3. A wave is an exponential in these three, with three whole
numbers as its frequencies
(`experiments/mesh_lfunction/pair_wave_labels.py`):

    wave(x) = exp(I (2 j₄ θ₄ + 3 j₃ θ₃ + N π t / log(2 + √3))).

| Frequency | Counts | Extension | Kept by Frobenius at |
|---|---|---|---|
| j₄ | turns of four dimensions | Q(i)/Q | p = 5 modulo 12 |
| j₃ | turns of SU(3), its characters | Q(ω)/Q | p = 7 modulo 12 |
| N | the stretch, which only the two together have | Q(√3)/Q | p = 11 modulo 12 |

The factors 2 and 3 make the roots of 1 invisible. By hand, i has γ = −1, a half turn, and twice that is a full
turn; ω has β = ω², and three times its angle is two full turns. Frobenius at p is p modulo 12, which is the
pair (p modulo 4, p modulo 3): what it does to i and what it does to ω. It keeps one frequency and flips the
other two (149 of 149 for each), and at p = 1 modulo 12 it keeps all three.

The unit (1 + √3)/(1 + i) is a gauge choice that no prime generates. By hand its square is
(2 + √3) · i · (−1): a stretch, a quarter turn in Q(i) and a half turn in Q(ω). A wave must not see it, so the
frequencies of the waves of Q(i, ω) are the triples with

    N + j₄ + j₃ even,

which holds at 44 of 44 cases. The frequencies of four dimensions and of SU(3) are therefore tied: a wave that
turns an odd number of times in one must turn or stretch in another.

#### The Two Sides Agree

The sums of the Galois side join into one wave of the harmonic side. With S(p) the entry of the wave
(N, j₄, j₃) = (0, 1, 1) at p, times p^(5/2),

    S(p) = ½ × (entry of η(12z)²) × (entry of η(4z)⁶) × (entry of η(3z)⁸)

at 365 of 365 primes below 2,500. By hand, S(13) = ½ (−2)(10)(−70) = 700. The same construction for SU(2) stays
in Q(i), so the extension Q(i, ω) belongs to SU(3) with four dimensions (`TRIED.md`).

#### The Fourier Analysis That D Defines

D is not transformed by a Fourier analysis from outside. It generates one, as ∇ generates the ordinary one.

| Fourier Analysis | Generated by ∇ on a Circle | Generated by D on SU(3) |
|---|---|---|
| Waves | exp(I k x) | the characters (a, b) |
| Frequencies | the whole numbers k | the whole numbers of Q(ω) |
| D² on a wave | k² | norm/3 − 1 |
| Lowest D² above 0, among the states the centre leaves alone | 1 | 3, the gluon state |
| Sum over the waves with the weight norm⁻ˢ | ζ(2s) | ζ(s) L(s, χ₋₃) − ζ(2s) |
| Sum over the waves at one point with the weight q^norm | the theta function, Σ q^(k²) | η(3z)⁸, at a third of a turn |
| Poisson summation | the theta function at 1/t against t | the mirror symmetry of the L-function |
| An equation with a source, D² F = J | k² F̂ = Ĵ, solved by division | (norm/3 − 1) F̂ = Ĵ, solved by division |
| Product of two waves | the frequencies add | the frequency of one is shifted by each term of the other |

In its own analysis the equation of D is algebraic, and solving it is division. By hand, the whole numbers of
Q(ω) with the weight norm⁻ˢ sum to ζ(s) L(s, χ₋₃). The rational ones among them are the numbers n, of norm n²,
and they sum to ζ(2s), which is the entry of the circle in the same row. The partition function of SU(3) is
therefore the analysis of Q(ω) less the ordinary Fourier analysis: the gauge part is the Fourier analysis of the
circle, and the states are what D adds to it. The first norms show it: 1 is rational, 3 is the vacuum, 4 is
rational, 7 gives the quark state and its mirror, 9 is rational, and 12 is the gluon state.

#### The Product of Two Waves

A wave of ∇ has one term, so a product adds the two frequencies. A character has several terms, and each term
is a whole number of the extension (`experiments/mesh_lfunction/wave_product_rule.py`).

| Wave | Its Terms |
|---|---|
| The quark state of SU(3) | 1, ω, ω²: the three cube roots of 1 |
| Its mirror | −1, −ω, −ω² |
| The gluon state of SU(3) | 0 twice, and the six numbers of norm 3: the vacuum's number √−3 times the six units |
| The two spinors of four dimensions | 1, −1 and i, −i: the four units of Q(i) |
| The vector of four dimensions | the four numbers of norm 2: the vacuum's number 1 + i times the four units |

The rule: the product of the wave with the number L by a wave with the terms t is the sum of the waves with the
numbers L + t. A number that is gauge drops out, and a number beyond a wall is reflected back and enters with a
minus sign. The rule equals the product taken apart term by term at 625 of 625 pairs of labels of SU(3) and at
1,296 of 1,296 pairs of labels of the rotors. Measured from the vacuum, the numbers add in the top term of every
product (625 of 625), as the frequencies do for ∇. The terms below the top are what D adds.

By hand, the quark state is 3 + ω, and its mirror shifts it by −1, −ω and −ω². The three results are 2 + ω,
which is the vacuum; 3, which is rational and drops out; and 4 + 2ω, which is the gluon state. So the quark
state times its mirror is the gluon state plus the vacuum, and the dimensions agree: 3 × 3 = 8 + 1.

A state with no colour is a vacuum term in a product of gluon waves. One gluon wave holds none, a product of
two holds one, a product of three holds two, and a product of four holds eight.

### Conjectures

#### The Chain

The five links are stated at the head of this page. Their evidence for SU(3) is as follows.

| Link | Evidence for SU(3) |
|---|---|
| 1. Fourier analysis | The rule for the product of two waves, at 625 of 625 pairs of labels. |
| 2. Algebraic numbers | Exact algebra: x y z = 1 with 1 + ω + ω² = 0 gives Q(ω). |
| 3. Frobenius and the L-function | 166 of 166 primes, with the product ζ(s) L(s, χ₋₃). |
| 4. Rotor waves | The three frequencies and their rule, at 44 of 44 cases. |
| 5. The harmonic side | The two sides agree at 365 of 365 primes. |

#### The Eight Parts of the Table

The L-functions of physical systems form a table that classifies those systems, and the constants and
transitions of each system are read from its L-functions. An entry is a family: an equation or a derivative with
its parameter. The conjecture has eight parts.

| Part | Statement | State |
|---|---|---|
| Degree | The geometry sets the number of numbers per prime. | 144 of 144 cases for 2 to 5 directions, 87 of 87 for 7, 73 of 73 for 9. |
| Transitions | A transition is a value of the parameter where the equation degenerates. | Band edges, saddle energies, touching bands, Ising critical temperatures. |
| Conductor | The primes of the conductor are those where the parameter meets a transition. | 225 of 240 planar curves, 94 of 94 in 3D, 38 of 38 in 4D. |
| Fingerprint | Two systems with the same L-function share their exact quantities. | 15 shared L-functions; 4 of 4 pairs of constants without a formula. |
| Values | The values of the L-function at whole numbers s are constants of the system. | 29 of 29 special values and 14 of 14 families. |
| Rank | The zeros of the L-function at its centre count the new constants of the system. | 18 of 18 systems with one zero. |
| Group | The group of the L-function is the symmetry group of the system. | Holds for the geometry. Fails for the force: the group is the full symplectic group in 10 of 10 systems, whatever the force. The force appears in the field of the special values. |
| Prediction | A row of the table predicts a property before it is computed. | Three confirmed: the rows of 7 and 9 directions, one named constant among 14 families, the slope for the gluon surface. |

#### Field Extensions

A free field carries a small extension of Q, and an interaction stacks further extensions on it. The gauge
choices are the numbers of Q, the states are the numbers outside Q, and the mass of a state is read from its
norm. The entries above are the cases so far: Q for the photon, Q(√D) for a crystal net, Q(ω) for SU(3) and
Q(i, ω) for SU(3) in four dimensions.

### Results

The results on the gauge field are in its section above. The table below holds further entries of the table and
the constants read from them.

| Result | Evidence |
|---|---|
| The three constants of first-order calculations on the 4D mesh are values of one L-function, 6.4.a.a, and its partner. One of them is F0 = γ + 4 ln 2 + 2 L(6.4.a.a, 2). | 70 digits. The formula for F0 was not found in the literature. |
| A free field on a mesh of n directions gives n numbers per prime. The rows for 7 and 9 directions were written before they were counted. | 144 of 144 cases for n = 2 to 5, 87 of 87 for 7, 73 of 73 for 9. |
| The running of the couplings at one loop comes out of the mesh exactly: 2/3 for the electron, 1/3 for a charged scalar, −11n/3 for the gluons of SU(n). The constants are built from L(6.4.a.a, 2). | The gluon's constant reproduces the published k1 = 2.135730074078457 of Lüscher and Weisz to 16 digits. |
| A gauge field on a closed surface of the mesh is a free field on another mesh. | 540 of 540 values for SL(2, Z/p), 144 of 144 for SL(3, Z/p). |
| The node rule states in advance whether a constant has a formula. | 29 of 29 special values, 14 of 14 families. |
| The slope formula ties the slope of an L-function at its centre to four constants of the system. For the gluon surface the slope 2.3345731040 was predicted and then computed. | 18 of 18 systems, to 49 digits. |
| The constants of the first nets all have formulas. The simple cubic net gives 3√6 L(24.3.h.a, 1)/π = 1.5163860591…, the constant of Watson. | 29 of 29 special values. |
| Crystal nets of the RCSR database belong to 10 of the 65 possible fields Q(√D). Six constants have an L-function and no formula. | 21 of 25 nets gave an equation; constants to 50 digits. |
| The special energies of the hopping models of graphene, silicon and copper are the energies that measured spectra quote. | 14 of 14 within 1.0 eV. |
| The electron is the photon with four square roots. Its 16 zeros lie at the special values of the 4D mesh in groups of 1, 4, 6, 4, 1, the grades of the algebra. | Exact algebra. |
| With the full mesh derivative, a half-turn photon value on one plane acts as a mass and brings √3 into the special values. | The constants to 45 digits. |
| Interacting QED on a cell of two sites of the 4D mesh is solved: 344 solutions at a general mass. | 81 of 81 solutions of an independent search. |
| The sums of the derivative of SU(3) modulo p carry the forms 14.2.a.a, 14.4.a.b, 6.4.a.a, 6.5.b.a, 6.6.a.a and 3.6.a.a. One further L-function, of degree 4 and conductor 3072, is not in the LMFDB. | 64 or more primes for each form; mirror symmetry of the new one to 61 bits. |
| The knowledge base holds 114 planar systems with 128 L-functions of the LMFDB, 15 of them shared between areas of physics. 663 pieces are listed, 233 with a label. | [kb/INDEX.md](../kb/INDEX.md), [mining/CARDS.md](../mining/CARDS.md) |

The full tables are in [docs/RESULTS.md](RESULTS.md), every measurement is in
[NOTES.md](../experiments/mesh_lfunction/NOTES.md), and the approaches that failed are in
[TRIED.md](../experiments/mesh_lfunction/TRIED.md).

## The Chain From the Action, as the README Carried It Until 24 December 2026

The README stated the chain in this form until the evening of 24 December 2026, when it was replaced by the chain from (G, d) of [CHAIN.md](CHAIN.md).
The tables of computed systems were made with it. It is kept here as it stood.

This repository attaches L-functions to physical systems. The method is constructive: it starts from the action
of a system and proceeds along one chain.

```
action ─► derivative D ─► characters ─► algebraic numbers ─► Frobenius at each prime ─► L-function
```

| Step | Content |
|---|---|
| 1. Action | A physical system is given by its action. |
| 2. Derivative | The equation of the system follows from the action. It has the form D f = 0, and D is the derivative of the system, an algebraic and geometric object. |
| 3. Characters | D induces a Fourier analysis, and its waves are its characters. |
| 4. Algebraic numbers | The characters produce algebraic numbers, in a field extension of the rational numbers Q. |
| 5. Frobenius | The map x → xᵖ permutes those numbers at each prime p. |
| 6. L-function | The permutations generate an L-function, and its values are set against the known constants of the system. |

The conjecture is that the chain can be carried out for a physical system given by its action, and that the
whole numbers of the extension are the frequencies of its waves, written as rotors in the sense of Hestenes. In
Langlands' correspondence Frobenius is the Galois side and these waves are the harmonic side. The conjecture
concerns one system at a time, and it makes no claim that systems or forces are unified.

The work is numerical. Each identity is reported with its digits, and each rule with the cases tested.

### The Motivating Example

The motivating example is a gauge field. Its derivative is the geometric covariant derivative, D = ∇ + A. Here
∇ is the geometric derivative of spacetime in the sense of Hestenes, and A is the gauge field, a vector of
spacetime with values in the generators of the group. The square of the derivative, acting on A, is

    D² = ∇A + A².

The product is geometric, so this holds a scalar part, ∇·A + A·A, and a bivector part. The field F is the bivector
part:

    F = ∇∧A + A∧A.

The scalar part depends on the gauge choice, and F is the part that transforms as a field. For the photon with
∇·A = 0, the linear part ∇A is the F = ∇A of Hestenes. On a wave f the square of D is
D² f = (∇² + 2A·∇) f + (∇·A + A·A) f + F f. The action is the scalar part of F² over spacetime, and the equation that
follows from it is D F = J, which is the equation of the photon, ∇F = J, with D in place of ∇.

D carries two groups of rotations: the rotations of spacetime, from ∇, and the rotations of the gauge group,
from A. Each has its characters, and the chain has the same steps for this field as for an electron on a crystal
net.

| Step | On a Mesh | For a Gauge Field |
|---|---|---|
| Action | A sum over the cells of the mesh of the field against its derivative, with a parameter M that is an energy, a mass or a temperature. | The scalar part of F² over spacetime, with F the bivector part of D². |
| Derivative | The derivative of the mesh. | The geometric covariant derivative D = ∇ + A: the geometric derivative of spacetime with the gauge field. |
| Characters | The step factors: a wave is multiplied by X for each step along a direction. They are the characters of the translations. | The characters of the group, with labels such as (a, b) for SU(3). |
| Numbers | The solutions of one equation in the step factors, (X₁ + 1/X₁) + … + (Xₙ + 1/Xₙ) = M, with M an energy or a mass. | The whole numbers of an extension: Q(i) for the rotations of four dimensions, Q(ω) for SU(3). |
| Frobenius | The count of the solutions modulo p, which is the number of solutions that Frobenius leaves in place. | The permutation of the roots: i goes to ±i, and ω to ω or ω². |
| L-function | Identified in the LMFDB, the public database, by a label such as 15.a. One that is absent is recorded as new. | Built from the factors that Frobenius gives, such as ζ(s) L(s, χ₋₃). |
| Constants | Values of the L-function at whole numbers s, compared with direct sums on the mesh. | D² on each character, a pure number. |

By hand, for the gauge group SU(3): a character is a sum of terms x^m₁ y^m₂ z^m₃ in the eigenvalues, with
x y z = 1. The number m₁ + m₂ω + m₃ω², with ω a root of x² + x + 1, ignores exactly the freedom that x y z = 1
leaves, since 1 + ω + ω² = 0. A term is therefore a whole number of the extension Q(ω). Frobenius at 7 leaves ω
in place, since ω⁷ = ω, and 7 = (3 + ω)(3 + ω²). Frobenius at 2 sends ω to ω², and 2 stays prime. The factors
of the primes multiply to the L-function ζ(s) L(s, χ₋₃).

The steps for each system are taken in this order.

| Pass | Column | Content |
|---|---|---|
| First | Action | the action of the system, with its source |
| First | Derivative | D read from the action and written out, with its sign and one limit checked |
| First | Fourier analysis | the group, and the characters that are its waves |
| First | Algebraic numbers | the equation in the characters, and its extension of Q |
| First | Energy from D² | how the energy of the system is read from D² on a character |
| First | First match | the spectrum from the characters alone, against the known levels and numbers of states |
| Second | Frobenius | the factor at one small prime by hand, then at the primes below 100 |
| Second | L-function | its label, or a record that it is new |
| Second | Second match | a known constant as a value of the L-function, with its digits |
| Later | Rotor waves | the whole numbers as exponentials, and the harmonic side |
| Later | Partition function | the partition function and the expectation values, built from the factors of the primes |

## The Table of Computed Systems Until 24 December 2026

The README carried this table until it was replaced by one card for each system. The round on G
([ROUND_G.md](../mining/ROUND_G.md)) corrected five rows: the checkerboard has a changed factor at 2, the group of rock salt is that of the cube with the steps,
the crystal in a field needs Q(cos 2π/q) for its curve, the third of a turn carries the factor 1 + 2^(−2s), and the curve of the universe is a twist of 36.a.

| # | System | Characters | Extension | L-Function | Computed Values | Compared With |
|---|---|---|---|---|---|---|
| 1 | Ring of N masses | X with X^N = 1 | Q(ζ_N), ζ_N a root of 1 of order N | the zeta functions of Q(ζ_m), m dividing N | squared frequencies (1 − X)(1 − 1/X) = 2 − 2cos(2πk/N), 59 of 59 rings; their product N², 199 of 199 rings | direct solution; [Miezaki and Tamura](https://arxiv.org/abs/2605.09229) |
| 2 | Square drum | exp(I k·x), k = m + ni | Q(i) | ζ(s)L(s, χ₋₄) − ζ(2s) | squared frequencies m² + n², 16 of 16 levels with their numbers of modes | direct solution with Bessel functions |
| 3 | Triangular drum | exp(I k·x), k = a + b(1 + ω) | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) | squared frequencies 3, 7, 12, 13, 19, 21, …, 16 of 16 levels | [Bérard and Helffer](https://arxiv.org/abs/1503.00117) |
| 4 | Heat in a ring, the problem of Fourier | exp(Ikx), k whole | Q | 2ζ(2s) | the transformation θ(t) = √(π/t) θ(π²/t) of the temperature at a point source, 40 of 40 times to 35 digits; θ(π) = π^(1/4)/Γ(3/4) = 1.0864348112 | [DLMF 20.7.32](https://dlmf.nist.gov/20.7) |
| 5 | Grid of resistors, square | the translations, x = χ(1) and y = χ(i) | Q(i) | L(s, χ₋₄) | 1/2 between neighbours; 1/(2L(1, χ₋₄)) = 2/π = 0.6366197724 across a diagonal | [Cserti](https://arxiv.org/abs/cond-mat/9909120) |
| 5 | Grid of resistors, triangular | the translations, x = χ(1) and y = χ(ω) | Q(ω) | L(s, χ₋₃) | 1/3 between neighbours; 8/3 − 4√3/π = 0.4613510850 at two steps | [Cserti](https://arxiv.org/abs/cond-mat/9909120) |
| 6 | Checkerboard of charges | exp(2πI k·x), with the sign (−1)^(m+n) | Q(i) | ζ(s)L(s, χ₋₄) | energy 4(√2 − 1)ζ(½)L(½, χ₋₄) = −1.6155426267 | direct sum over the charges, 9 digits |
| 6 | Rock salt | the null vectors (1, x, x²) of the conformal algebra, and the characters k of the translations | Q(√−m) for the ions at squared distance m = k², one field for each m | for each k, L(s − 1, χ₋ₘ)/(ζ(s)ζ(2s − 2)), the Fourier coefficient of the Eisenstein series of the integer conformal rotors | the constant of Madelung, 1.7475645946331821906 | [Borwein, Borwein and Pinner](https://doi.org/10.1090/S0002-9947-98-02228-X), 1.74756459 |
| 7 | Vortex lattice of a superconductor, square and triangular | the translations that commute with D = ∇ + A | Q(i), Q(ω) | ζ(s)L(s, χ₋₄), ζ(s)L(s, χ₋₃) | the constants of Abrikosov: √(2/π) exp(L′(0, χ₋₄)) = 1.1803405990 for the square and 1.1595952670 for the triangle | [published values](https://arxiv.org/abs/2206.01227) 1.1803 and 1.1596; a direct numerical state, 16 digits |
| 8 | Slow flow past a cubic array of spheres | the same as for rock salt | the same | the same | the constant of Hasimoto, 2.8372974794806194767, and the drag coefficient 2.83729748 × (3/4π)^(1/3) = 1.7601 | Hasimoto, J. Fluid Mech. 5, 317 (1959); a direct sum over cubes, 9 digits |
| 9 | Electron in a square crystal | the translations X, Y, with X + 1/X + Y + 1/Y = E; outside the band X turns and Y decays | Q(i), from the turning X of norm 1; the characters form an elliptic curve, 15.a at energy 5 | the L-function of the curve twisted by χ₋₄ for the response; of the curve itself for the density of states | response at energy 5: L(15.a ⊗ χ₋₄, 1)/2π = 0.2540498400, 36 of 36 energies through the period of the curve; density of states at energy 1: 4L(1)/π² = 0.1419107581, 3 of 3 energies | the classical elliptic integrals 2K(4/E)/πE and K(√(1 − E²/16))/2π²; direct integration |
| 10 | Graphene, where the bands touch | (ω, ω²) and (ω², ω) | Q(ω) | ζ(s)L(s, χ₋₃) | the bands touch at energy 0; the mean of log\|E\| is 3√3 L(2, χ₋₃)/(4π) = 0.3230659472 | [Castro Neto et al.](https://arxiv.org/abs/0709.1163); [Wu](https://arxiv.org/abs/cond-mat/0303251) |
| 12 | Square crystal in a magnetic field | the translations that commute with D = ∇ + A, over q atoms for a field of 1/q unit | the same, at the energy P(E) of the crystal without a field; P(E) = E² − 4 at half a unit | the same | response at half a unit of field and energy 3: 3 L(15.a ⊗ χ₋₄, 1)/2π = 0.7621495201, 4 of 4 cases through the period of the curve; the bands, 6 of 6 fields | direct solution of the q × q equation, 10 digits |
| 14 | The three cubic crystals: simple, body-centred, face-centred | the translations X, Y, Z, on the surface where the energy is the band edge | Q(√−6), Q(i), Q(ω) | the forms 24.3.h.a, 16.3.c.a, 12.3.c.a of the LMFDB | the constants of Watson: 3√6 L(1)/π = 1.5163860592, 8 L(1)/π = 1.3932039297, 6√3 L(1)/π = 1.3446611832 | [Guttmann](https://arxiv.org/abs/1004.1435) |
| 16 | Particle on a ring, with a constant A = 1/5 | exp(Ikθ) | Q(√5) | ζ(2s) and L(2s, χ₅) | response Σ 1/(k + 1/5)² = 12 ζ(2) + (25/2) L(2, χ₅) = 28.5668513429 | direct solution, 30 digits |
| 17 | Molecule at a half, a third and a quarter of a turn | sin(mα/2)/sin(α/2), m = 2j + 1 | Q(i), Q(ω), Q(√−2) | L(2s, χ₋₄), L(2s, χ₋₃), L(2s, χ₋₈) | the characters are χ₋₄(m), χ₋₃(m), χ₋₈(m), 200 of 200 each; from the half turn, the share of para-hydrogen is 99.82%, 50.62% and 25.07% at 20, 77 and 300 K | [published shares](https://arxiv.org/abs/quant-ph/0509046) 99.81%, 50.47% and 25.06% |
| 23 | SU(3), with D on the group | the labels (a, b) | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) | D² = 4/3 for the quark state and 3 for the gluon state, 13 of 13 characters; the quark state times its mirror is 8 + 1 | [Particle Data Group](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-qcd.pdf) |
| 24 | Rock salt in four dimensions | exp(2πI k·x), k a quaternion, with an alternating sign | the quaternions of Hamilton, an algebra in place of a field | ζ(s)ζ(s − 1), with a changed factor at 2 | the constant of Madelung: 4 ln 2 = 2.7725887222 for the potential 1/r², and 8(5 − 3√2)ζ(½)ζ(−½) = 1.8393990840 for 1/r | direct sum, 31 digits; the closed form of Borwein and Borwein ([Lattice Sum](https://mathworld.wolfram.com/LatticeSum.html)) |
| 25 | Caesium chloride | the same as for rock salt, with the ions of one kind moved by ½(1, 1, 1) | the same | the same | the constant of Madelung, 1.7626747730709883979 | the published 1.762675 |
| 26 | Gravity: orbits about a Schwarzschild mass | the energy E and the angular momentum L of a test body, which v·D v = 0 conserves, with D = h(∇) + Ω | the orbit equation is an elliptic curve over Q; circular orbits carry Q(√(r(6M − r))): Q(√2) at 4M, Q(i) at 8M, Q(ω) at 9M and 24M | that of the curve; 57.c for the orbit between 13M and 5M | precession 2√65 L(57.c, 1) − 2π = 11.2167880005 per orbit; the ratio to L(E, 1) is rational at 65 of 65 orbits of rank 0; Mercury, 42.98″ per century, through the period of the curve | the formula of Darwin, Proc. R. Soc. A 249, 180 (1959); Nobili and Will, Nature 320, 39 (1986) |
| 27 | Expanding universe of matter and a constant Λ | exp(I k·x), with the phase of light k(x − η) and η = ∫du/Y the conformal time | Q(ω), from the symmetry u → ωu of Y² = Ωₘu³ + Ω_Λ, u = 1 + z | that of the curve 36.a | conformal time from the big bang to the infinite future: 4 L(36.a, 1) Ωₘ^(−1/3) Ω_Λ^(−1/6), 39 of 39 densities; the age, 13.80 billion years at the densities of Planck | the Γ-function formula of [Coquereaux](https://arxiv.org/abs/1411.2192); [Planck](https://arxiv.org/abs/1807.06209), 13.797 ± 0.023 |
