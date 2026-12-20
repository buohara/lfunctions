# lfunctions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902116.svg)](https://doi.org/10.5281/zenodo.24902116)

This repository studies the L-functions of physical systems. A system is placed on a mesh, on which its equation
has integer coefficients. The solutions of the equation are counted modulo each prime, and the counts determine an
L-function. Physical quantities of the system are then compared with values of that L-function. The principal
conjecture is that these L-functions form a table that classifies physical systems, as the periodic table
classifies the elements. The purpose is to find and classify the L-functions of physical systems in support of
materials research.

The work is numerical. Each identity is reported with the number of digits to which it was verified, and each
rule is reported with the number of cases on which it was tested.

## Background

A statistical model has a partition function, which is the sum over its states of e^(−energy/temperature). The
model changes phase where that function diverges or vanishes. For some model systems the partition function is a
zeta function or an L-function, and s is the inverse temperature.

| System | Partition Function | Phase Change |
|---|---|---|
| The states are the positive integers n, with energy log n (Bost and Connes). | ζ(s) | at s = 1 |
| A chain of spins has energies taken from the integers (Knauf). | ζ(s − 1)/ζ(s) | at s = 2 |

The free energies of several planar models (dimers, spanning trees, the Ising magnet at certain temperatures) are
values of L-functions. Kapustin and Witten derived the geometric form of the Langlands programme from a
four-dimensional gauge theory. Ben-Zvi, Sakellaridis and Venkatesh extend that picture to number theory, where
L-functions are treated as partition functions. This work takes that picture as its guide. A literature search on
18 December 2026 found no prior use of L-functions for the classification of materials or their phases.

In this work the transitions of a system occur along the parameter of its equation, which is an energy, a mass or
a temperature. The values of the L-function at integers s give physical constants of the system.

## Example

The example is an electron on the square net. A wave acquires the factor X for each step in the first direction
and the factor Y for each step in the second, and its energy is E = X + 1/X + Y + 1/Y. At energy 5 the equation of
the system is

```
X + 1/X + Y + 1/Y = 5
```

| Stage | At Energy 5 |
|---|---|
| Count modulo a prime | Modulo 7 the values of X + 1/X for X = 1, …, 6 are 2, 6, 1, 6, 1, 5. Two of these values sum to 5 only as 6 + 6, which occurs for 4 pairs (X, Y). |
| Number at each prime | The equation defines a curve of genus one, and its count modulo a good prime p is p − 3 − a_p. Hence a_7 = 0. The count is 12 modulo 11 and modulo 13, which gives a_11 = −4 and a_13 = −2. |
| L-function | The numbers a_p are those of the L-function with the label 15.a in the LMFDB, the public database of L-functions. |
| Physical value | The average of 1/(5 − X − 1/X − Y − 1/Y) over all waves with \|X\| = \|Y\| = 1 is 0.254049840024. It is the response of the net at the point where it is driven, and it equals a period of the curve divided by 2π. |
| Conductor | The equation degenerates at E = −4, 0 and 4, which are the edges and the middle of the band. The distances from 5 are 9, 5 and 1. Their prime factors are 3 and 5, and the conductor of the L-function is 15. |

The same L-function occurs for a screened charge on the square net, and for the electron in a magnetic field of
half a unit of flux per face at E = ±3.

## Conjectures

The principal conjecture is that the L-functions of physical systems form a table that classifies those systems,
as the periodic table classifies the elements and the standard model classifies the particles, and that the phase
diagram of each system is determined by its L-functions. The motivation is that all three are tables of
representations. The periodic table orders the elements by the representations of the rotation group, which are
the shells. The standard model orders the particles by the representations of its gauge groups. An L-function is
likewise attached to a representation.

The known tables describe ordinary matter. The conjecture extends the same format to plasmas, nuclear matter, the
electroweak and strong fields, gravity, and model theories on a five-dimensional mesh. The aim is to identify
structures in those regimes that the known tables do not contain.

The table is ordered by the geometry of a system and by its group. The dimension of the mesh determines the number
of numbers that each prime contributes, and their size. The parity of the dimension determines the type of the
group and whether a zero at the centre can occur. The special values of the parameter are the points at which
every step factor equals 1 or −1. A group together with one of its representations determines an equation: the
trace of an element of SU(2) is the step X + 1/X of the meshes used here, and the corresponding trace for SU(3)
gives the triangular net. The energy scales of physics indicate where systems are sought, and they are not an axis
of the table. A scale is a label for the reading of a system: the equation of the square net describes an electron
at room temperature and a screened charge in a plasma.

An entry of the table is a family, which is an equation together with its parameter. The L-function at a single
value of the parameter depends on the arithmetic of that value. The square net has conductor 15 at energy 5 and
conductor 450,590,150,010 at energy 5.001, and the physics is the same at both.

The principal conjecture is divided into eight parts, which are tested separately.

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

A part that fails for a system is recorded as a result for that system.

## Results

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
| The constants of the nets of two and three dimensions have names. The same scan was run on the 13 cells of two and three variables, which include the square, triangular, cubic and diamond nets, at their 36 special values. In two variables every constant is a logarithm of whole numbers over π (9 of 9). In three variables every part of the return sum is a whole-number multiple of L(card, 1)/π with one square root, at 20 of 20 special values with a known card; the simple cubic net gives 3√6 L(24.3.h.a, 1)/π = 1.5163860591…, the constant of Watson. The numbers without a name are specific to four variables. The triangular net stacked along a line has five special values whose piece is on no card of the deck. | [NOTES.md](experiments/mesh_lfunction/NOTES.md), [low_dimension_scan.py](experiments/mesh_lfunction/low_dimension_scan.py) |
| The return sum gives the measured curve of a net. Its imaginary part over π is the number of states per unit of energy, which photoemission and tunnelling measure. For eight nets the curve was computed from the recurrence of the cell and agrees with a direct count at 18 of 18 energies. Each special value is a feature of the curve (a step, a peak or a corner) with a closed form (15 of 15); in three dimensions the height at a corner is a card value, for example 6 L(8.3.d.a, 1)/π² for the simple cubic net. At every whole-number energy with a card between the special values the return sum is a value of that card (116 of 116). | [NOTES.md](experiments/mesh_lfunction/NOTES.md), [states_per_energy.py](experiments/mesh_lfunction/states_per_energy.py) |
| The special values of real hopping models are the energies that spectra quote. The models of graphene, silicon, copper and Fe3Sn2 from the JARVIS-WTB dataset have 12 to 104 states in the cell and step strengths that are not whole numbers. Their special energies (touching points, saddles, bottoms) were computed and compared with 14 measured energies: within 0.3 eV at 6 and within 1.0 eV at 14. The model equals the calculation it was fitted to at 12 of 13, so the differences are those of that calculation. The lowest band of silicon is the diamond net to 2.5% of its width. No L-function enters this comparison. | [NOTES.md](experiments/mesh_lfunction/NOTES.md), [hopping_models.py](experiments/mesh_lfunction/hopping_models.py) |
| The slope of the twisted card is computed from the constants of the system. Where the node rule says a constant has no formula, the twisted card vanishes at its centre and the next number is its slope L′(g, 2). A formula stated for the quintic alone (Bönisch, Golyshev and Klemm) writes the slope as a combination of four constants of the family. It holds at 12 of 12 hypergeometric families of rank 1 to 49 digits, each with its own fraction and logarithms; 11 of these were not found in the literature. At rank 0 the combination is −3 log 2 with no slope, and at rank 2 no relation with the second derivative exists. The same formula, built from the recurrence of a cell alone, holds at the top value of 6 of 6 cells of rank 1: the gluon surface (L′(114.4.a.d, 2) = 2.3345731040 from four constants of the surface, predicted before the run), the four-loop banana diagram and four more. In total it holds at 18 of 18 systems of rank 1 and covers 11 of the 15 twisted cards of rank 1 in the mesh scan. In units without a convention (the Petersson norm of the card) the fraction of every system is 1 over a whole number made of 2, 3 and the primes of its levels, at 17 of 18; the gluon surface has 5 over such a number. No simple rule gives that whole number. | [NOTES.md](experiments/mesh_lfunction/NOTES.md), [slope_formula.py](experiments/mesh_lfunction/slope_formula.py), [slope_cells.py](experiments/mesh_lfunction/slope_cells.py), [slope_fractions.py](experiments/mesh_lfunction/slope_fractions.py) |
| The bad primes of an L-function are the primes that divide the distance from the parameter to a special value. | 108 of 108 curves of the two shared planar families, 117 of 132 curves that belong to a single net, 94 of 94 cases in 3D and 38 of 38 cases in 4D |
| At the massless point M = 2n the L-function has fewer numbers per prime, and its bad primes are exactly the primes up to n. | 5 of 5 cases: n = 3, 4, 5, 6, 8 |
| In the plane, the density of states and the response at the origin are rational multiples of a period of the curve, and the free energy is a rational multiple of L′(0). | 17 of 17, 79 of 79 and 54 of 54 curves. The rule for the free energy fails at all 25 fractional parameters, and all three rules fail for the 15 curves that belong to a single net. |
| A single L-function occurs in several systems. | 15 L-functions occur in more than one area of physics. The triangular and honeycomb Ising magnets at dual temperatures have equal L-functions. |
| A zero of the L-function at the centre of its strip corresponds to exact waves with rational step factors. | On curved meshes: 33 of 33 cases with a zero, and 0 of 44 cases without |
| A pair of particles on a mesh of n directions is a free field on 2n directions. For n = 4 its L-function decomposes into pieces with multiplicities 1, 7, 20, 28 and 14. | 1240 of 1240 counts |
| On a curved mesh, a level that lies in a number field of degree d contributes 2d numbers per prime. | 178 of 178 counts for d = 1 and 2, and 27 of 27 counts for d = 3 |

The last three rows are results of the agent runs recorded in [mining](mining/). Six independent checks of these
results were made, and all six agreed. The pieces of L-functions found to date are listed in
[mining/CARDS.md](mining/CARDS.md). There are 663 pieces, of which 233 have a label in the LMFDB and 34 occur in
readings at more than one energy scale. The detailed tables are in [docs/RESULTS.md](docs/RESULTS.md). The dated
record of every measurement is in [NOTES.md](experiments/mesh_lfunction/NOTES.md), and the approaches that failed
are in [TRIED.md](experiments/mesh_lfunction/TRIED.md).

## Exploration Directions

The directions are listed in order of priority, as ranked on 19 December 2026. Directions 8, 9 and 10 were added
after the ranking.

1. The constant Z1 was named on 19 December 2026 as a value of the partner of the card at s = 2, and the result
   is reported under Results. Two parts remain: a rule for the rational factors, which were fitted, and a test of
   the same reading on a second mesh, where the card and its partner are different forms.
2. The gluon field of SU(3) on the 4D mesh is a sum over closed surfaces of faces, and each surface contributes an
   L-function of the field Q(√−3). Three counts were made on 19 December 2026 and are reported under Results. A
   closed surface does not separate the circle group from SU(2), and a guess about the mass gap failed there. A
   curve where three surfaces meet does separate them, through the centre of the group. For SU(3) the centre term
   runs over the cube roots of 1 in Z/p, which number three only at the primes that split in Q(√−3). This holds for
   the equation with tr U alone and the formula fails for tr U + tr U⁻¹. The closed surface of three faces was
   then identified as a named family of four numbers per prime, with the cards 27.4.a.a and 27.3.b.a at its
   special values. With the usual action the same surface is a second family, with four cards of weight 4 at its
   special values. At the top value three of the four numbers of each family are tied to the card, and the return
   sum is the free one. The integral over the group has the special values of the mesh and is a further new
   number at the top value. The next targets are the two factors of the equation of the group integral, the
   family of curves in the second piece of the count, names for the new sums from the partner of the card, the
   surface of four faces, the terms of the equation with both traces from faces held at an eigenvalue −1, the
   curve where five discs meet, and the card of the mesh of the cube.
3. The constants of the 4D mesh and the group were joined by one test, which was run on 19 December 2026 and is
   reported under Results. Group elements that do not share an edge produce no new constants, so new numbers can
   enter the gluon field only where faces share edges. This sharpens direction 2.
4. The formula for F0 requires a proof. It is one instance of a rule satisfied by five related integrals: at the
   massless point, the derivative of each integral with respect to M equals −1/24 of the integral plus an
   elementary number.
5. The constants of lattice field theory with quarks are candidates for closed forms of the same kind. The quark
   field has its own equation on the 4D mesh, and its card is counted first.
6. The rotor numbers of the odd meshes are candidates for L-functions of their own: 2, 4, 8 and 16 numbers
   behind the meshes of 3, 5, 7 and 9 directions. The case of 3 directions should be a curve of genus one, which
   the LMFDB can confirm.
7. Three longer-standing items remain: the extension of the knowledge base from two step factors to four, the
   matching of the nets to materials through JARVIS-WTB and the OPTIMADE providers, and a counted row for the
   ordinary periodic table.
8. An interaction can be written as a product rule: the lines that meet at a point of the 4D mesh have step
   factors that multiply to 1, direction by direction. This is the condition that ties the faces of a gluon
   surface, so the same count applies to QED and to the electroweak fields. For one photon the equations reduce by
   hand to the 3D mesh at two energies fixed by a quadratic equation, and the prediction is that the family
   carries the cards of the 3D mesh. The steps are one photon, two photons, the W, Z and Higgs on the same lines,
   and one closed surface for the group of the Standard Model. The fourth step is counted and is listed under
   Results. The first three are not yet counted. The mesh of four eigenvalues, which belongs to the group
   SU(3) × U(1) that remains at everyday energies, has a recurrence of degree 10 and is the next row.
9. The generator of cells was run on 20 December 2026 for weight 2 to 4 and is listed under Results. The next
   steps are the new cards entered in the deck, the scan at weight 5 and 6 and for arrays of 3 × 4 eigenvalues,
   blocks with unequal coupling, the six numbers per prime of a mixed cell, and the change of variables behind the
   shared cards of the 4D mesh and the face-centred cubic cell.
10. The node rule of 20 December 2026 states in advance whether a constant has a name: the card is twisted by the
    character of the singular point, and the rank of the twisted card decides. It is listed under Results. Its next
    steps are steps 1 to 4 of the table below.

### Proposed Steps of 20 December 2026

The following steps were proposed by the author on 20 December 2026. Steps 1 and 2 were run on the same day and are listed
under Results. The others have not been started. The order is a recommendation, and the costs are estimates of
working time.

| Order | Step | Group | Cost (estimate) | Reason for the place |
|---|---|---|---|---|
| 1 | A check that the cell R5 is the four-loop banana diagram, a Feynman diagram of two points joined by five lines of equal mass in two dimensions, and whether its value at M = 25 is known. Other diagrams are then written as cells. | Feynman diagrams | 30 minutes | The check uses numbers that are already computed. If the value at M = 25 is open, the node rule gives the reason: the twisted card there has rank 1. |
| 2 | The 14 hypergeometric families as an independent test of the node rule. The rule must select the one top value with a name out of 14, from characters and ranks alone. | Node rule | 1 to 2 hours | This test makes the rule solid. Four of the 14 families were already in hand: the cells f5, Q f4 and Q F4, and the gluon surface with tr U alone. |
| 3 | A comparison of L′(card ⊗ χ, 2) with the constants without a name, for each twisted card of rank 1. | Node rule | 30 minutes | The derivative measures the height of a point, which is quadratic, and the constants are logarithms, which are linear. No linear relation is expected, and the test is cheap. |
| 4 | The density of states, the number of states per unit of energy, as the bridge to materials: the imaginary part of the return sum is π times it. The known case is 4 L(8.4.a.a, 1)/π² at the centre of the 4D mesh. | Materials | 1 hour | The imaginary parts are in the scan. The work is the same scan for the cells of the 3D lattices and a comparison with published lattice integrals. |
| 5 | A simpler cell that reaches the card 114.4.a.d, from which the top-value constant of the gluon surface can be read. | Node rule | 1 to 2 hours, uncertain | Such a cell ties the gluon constant to a simpler system, as happened for 54.4.a.a. It does not name the constant. |
| 6 | One point exhibited explicitly: the 4D mesh at M = 4, where the part without a name is 0.7147… and the twisted card is 48.4.a.a of rank 1, built from the curves of the square net. | Node rule | Half a day or more, uncertain | It makes the point concrete. The construction is research in its own right. |
| 7 | Hopping models of real materials from JARVIS-WTB: their special energies and cards, checked against published spectra for a few well-studied materials. | Materials | One day, with agents | Hopping strengths of real materials are not whole numbers, so a rule for rounding is needed first. Step 4 is the inexpensive first stage. |
| 8 | Sizes and classes: specific heat and susceptibility from the density of states, and whether materials with the same card behave alike. | Materials | After step 7 | It depends on step 7. |
| 9 | Hot gluon matter: temperature as one short closed direction of the mesh, on the gluon cells already counted. The guess is that the melting point is a special value. | Exotic regimes | 2 to 3 hours after a definition | The short closed direction must be written as a cell before a count is possible. |
| 10 | Neutron star matter and black holes. | Exotic regimes | Not estimated | Nothing is set up. |

The three gaps on the way to materials are real materials, interactions and measured properties. Two statements
behind these steps were verified in step 1: R5 is the banana diagram, and the moments of Bessel functions of
Broadhurst give its value at M = 1. A third is from memory and is to be verified in step 10: that modular forms
count the states of black holes.

Step 2 gave the constant of step 6 a closed form in a hypergeometric value and showed that a second system, the
family X3,2,2, shares it. The point itself is still to be exhibited.

A reading of the literature on 20 December changes steps 3 and 6. For the quintic family the point of step 6 is
constructed in the thesis of W. Yang (Oxford, 2018), as the exceptional curve of a small resolution of the node, and
the construction applies to any node. A relation of the kind of step 3 is conjectured for the quintic by Bönisch,
Golyshev and Klemm (arXiv:2510.03939). It is quadratic in the constants, and step 3 becomes a test of that relation
on the cards of the table.

### The Practical Direction (20 December 2026)

A second list was proposed by the author on 20 December 2026, with the aim of a system that is useful for real
materials. A useful table needs three things, and the steps are grouped by the one they supply.

| What a useful table needs | State | Steps that supply it |
|---|---|---|
| A label computed from the system | Done for idealised nets in four variables | Step 3 extends it to two and three dimensions, where materials are |
| The label predicts a measured quantity | Open. The label predicts which constants have closed forms and which systems share them | Step 4 gives the number of states per unit of energy, which is measured |
| It holds on real materials | Open | Step 1 compares the special energies of ideal nets with measured spectra, and step 2 tests whether materials with one label behave alike |

The steps are numbered as in the proposal. The order is the recommendation that was accepted, and the costs are
estimates of working time.

| Order | Step | Cost (estimate) | Reason for the place |
|---|---|---|---|
| Done | 3. The node rule on the cells of two and three variables. The generator lists 13 such cells with 36 special values. Every constant with a known card has a name (9 of 9 and 20 of 20), and the result is listed under Results. | 2 hours | These cells are the idealised nets of real materials: the square and triangular nets, the honeycomb of graphene, the three cubic nets and diamond. |
| Done | 4. The return sum along M between the special values. It gives the curve for eight nets, the feature at each special energy in closed form, and card values at whole-number energies (116 of 116). | 1 hour | Its imaginary part is π times the number of states per unit of energy, the curve that step 1 compares with measurements. |
| Done | 1. The special energies of three or four well-studied materials from the hopping models of JARVIS-WTB, against measured peaks in published spectra. Graphene, silicon and copper agree with 14 measured energies to within 1.0 eV, the error of the calculation behind the models. | 2 to 3 hours and one download | It calibrates the bridge. It uses no L-function and holds for any hopping strengths. |
| Next | 2. The L-function label on real materials, and whether materials with one label share measured behaviour. A first measurement is in hand. The label of a band is the cell whose action its energy is a function of. The lowest band of silicon, germanium and tin is the diamond cell to 2% of its width (4 of 4 models), and the cubic metals do not fit their nets (3 of 31 within 5%). The test of a class against a measured curve is the remaining part. | One day | It depends on step 1. Real hopping strengths are not whole numbers, so a rounding rule comes first: the net with equal hoppings, then small whole-number ratios. |
| Parked | 7. The conjectured quadratic formula for L′. | 2 to 3 hours | It would name combinations of the new numbers. It brings no material closer. |
| Parked | 5. The seven special values with singular points over Q(√−3). | 1 to 2 hours | It needs a point where both twists have rank 0. The 8 cells of four variables and degree 6 are the place to look. |
| Parked | 6. Rank 2: whether 864.4.a.a gives two independent new numbers. | 1 hour for the counting test | The test for two numbers needs a second system on that card. |
| Parked | 8. Shared edges: the edge rule for SU(3), then meshes with shared edges. | Half a day or more | It is the direction of interactions, which real materials need, and it has no setup yet. |

The guess for step 3, stated before the run, was that every constant in two and three dimensions has a name. In three variables the centre
of the L-function is 3/2, which is not a whole number, so the rank of the node rule has nothing to act on. In two
variables the curve at a special value degenerates, and the numbers are logarithms and π.

Further counts of the free field at new energies or on larger meshes are not planned, because the row of the free
field is now a rule. The full plan of the search is in [docs/SEARCH.md](docs/SEARCH.md).

## Method

| Stage | Description |
|---|---|
| 1. Cells | The lattice is represented by its vertices, edges, faces and volumes, taken from a dataset where one exists. |
| 2. Equation | The field and the operator are placed on the cells. Step factors reduce the problem to a single equation with integer coefficients and one parameter: an energy, a mass or a temperature. |
| 3. Family | The equation is studied as a function of the parameter, and the values at which it degenerates are determined. |
| 4. Counting (Frobenius) | The solutions are counted modulo p. Each prime contributes a fixed set of numbers. |
| 5. Identification | The numbers are compared with the LMFDB. An L-function that is absent from the database is recorded as new. |
| 6. Reading | Values of the L-function are compared with direct sums on the mesh. |

The knowledge base in [kb](kb/) contains 114 systems that have passed through all six stages: 4 Ising magnets, 63
electron systems and 47 screened charges, all on planar nets. They carry 128 distinct L-functions with a label in
the LMFDB. The results in 3D, 4D and 5D were obtained with separate scripts and with the agent runs in
[mining](mining/).

## Terminology

| Term | Meaning |
|---|---|
| Step factor | The number X by which a wave is multiplied for one step along a direction of the mesh. The equation contains u = X + 1/X. |
| Equation of a system | For a free field on a mesh of n directions, u₁ + … + uₙ = M with M = 2n + m², where m is the mass. |
| Numbers per prime | The counts of solutions modulo p, p², p³, … determine a fixed set of numbers for each prime, and a_p is their sum. |
| L-function | The product over all primes formed from those numbers. A label such as 15.a or 6.4.a.a identifies its entry in the LMFDB. |
| Bad primes, conductor | The primes at which the equation degenerates modulo p, and the integer formed from them. |
| Family, special value | The equation together with its parameter, and a value of the parameter at which the equation degenerates. |
| Card | One piece of an L-function that does not decompose further, recorded with its count, size, bad primes and group. |

## Repository Layout

| Folder | Contents |
|---|---|
| [kb](kb/) | The knowledge base: systems by area of physics ([INDEX.md](kb/INDEX.md)) and by L-function ([LFUNCTIONS.md](kb/LFUNCTIONS.md)), and the counting techniques ([COUNTING.md](kb/COUNTING.md)). |
| [route](route/) | The code for the six stages, which writes the knowledge base. |
| [mining](mining/) | One folder for each agent run, and the list of pieces found to date ([CARDS.md](mining/CARDS.md)). |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | Scripts ([index](experiments/mesh_lfunction/INDEX.md)), measured results ([NOTES.md](experiments/mesh_lfunction/NOTES.md)), and the approaches that failed ([TRIED.md](experiments/mesh_lfunction/TRIED.md)). |
| [docs](docs/) | The plan of the search ([SEARCH.md](docs/SEARCH.md)), the detailed tables ([RESULTS.md](docs/RESULTS.md)), and the article [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) with an [interactive figure](docs/lfunction/waves.html). |
| [archive](archive/) | Earlier work: hardware from algebras, integer rotors, a learning-cell chip, and two [earlier threads](archive/docs/lfunction_threads.md) of the L-function work. |

```sh
pip install -r requirements.txt       # numpy, scipy, mpmath, sympy, cypari, psycopg2-binary, numba
python3 -m route fetch                # download the RCSR files into data/rcsr (not kept in git)
python3 -m route build                # run every system through the six stages and rewrite kb/ (about 3 minutes)
python3 -m route check                # rebuild in a scratch folder and report every entry that differs
```

## Citation and Licence

The article is [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf), DOI
[10.5281/zenodo.24902116](https://doi.org/10.5281/zenodo.24902116). It describes the method. The citation is in
[CITATION.cff](CITATION.cff). The licence is MIT, in [LICENSE](LICENSE).
