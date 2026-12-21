# The Search for a Table of L-Functions

This page holds the plan of the search: the axes of the table, the pieces of L-functions as candidate elements,
the ways to attach an L-function to a system, the places to look, and the open directions. It is a starting point
and not a set of rules. The measured results are in the [README](../README.md) and in
[NOTES.md](../experiments/mesh_lfunction/NOTES.md), and every piece found so far is in
[mining/CARDS.md](../mining/CARDS.md).

## The Aim

The aim, in the user's words (18 December 2026): "let's find L-functions for physical systems (I'm especially
thinking nuclear in 4D, possibly 5D CGA), try to identify new 'elements'. I'm guessing symmetry breaking by energy
level splits regions. The normal periodic table is room temperature standard QM. Maybe really cold is like another
region for superconductors with a different periodic table. Then really high energies get into exotic things like
plasmas and gravity."

The task, in the user's words (18 December 2026): "find L function and s patterns with the toolbox of Frobenius,
Galois, characteristic equations, differential operator stencils from GA/GC, etc. along the energy ladder. Take a
crack at gravity, 5D CGA if they want."

The objective, in the user's words (18 December 2026): "the idea is to use system symmetries and the
Langlands/Galois/Frobenius etc toolbox to discover a generalized periodic table." An agent names the symmetry
group of its system and labels each piece of an L-function by how it transforms under that group. A piece with no
counterpart among the pieces already found is a candidate new element.

## The Axes of the Table

The table is ordered by the geometry of a system and by its group. This order replaced an order by energy scale
on 19 December 2026, because every regularity measured so far is geometric. The system is
u₁ + … + uₙ = M with uᵢ = Xᵢ + 1/Xᵢ, on a mesh of n directions.

| Geometry | What it fixes on the card | Measured |
|---|---|---|
| the dimension n | n numbers per prime, each of size p^((n-1)/2) | n = 2 to 9; for n = 7 and 9 predicted first, then 87 of 87 and 73 of 73 |
| n odd or even | the group is orthogonal for odd n and symplectic for even n | 3D, 5D, 7D, 9D against 2D, 4D, 8D; one number is ±p^((n−1)/2) in 87 of 87 cases in 7D and 73 of 73 in 9D |
| the same parity | a zero at the centre occurs only for even n | 2D: 83 of 169 with a zero. 4D: sign − at 20 of 49. 5D: sign + and no zero at 32 of 32. 3D is not determined. |
| the corners, where every X_i = ±1 | the special values M = 2(n − 2k); the number of corners at each is the number of basis k-vectors, C(n, k) | every n |
| the distance from M to those values | the bad primes are the primes dividing M − 2(n − 2k) | 94 of 94 in 3D, 38 of 38 in 4D; a number is lost at 56 of 56 such primes in 7D and 70 of 70 in 9D, and at none of the others |
| the symmetry group of a corner, of order j! (n − j)! for j directions at −1 | the class of the rotor numbers at that special value, up to squares | 3D, 5D; 82 of 82 in 7D; 68 of 68 in 9D |
| M at the top corner, M = 2n | the card has n − 1 numbers for odd n and n − 2 for even n, and its bad primes are exactly the primes up to n | n = 3, 4, 5, 6, 8: 5 of 5, with conductors 24, 6, 120, 1440, 10080. For n = 7 and 9: n − 1 numbers at 7 of 7 primes from 11 to 31, and not at 3, 5, 7. For odd n the product of the numbers has the sign ((−1)^((n−1)/2) n! / p): 28 of 28 for n = 3, 5, 7, 9. |
| a curved mesh with a symmetry group | a level in a number field of degree d gives 2d numbers per prime | d = 1, 2 (178 of 178 counts), 3 (27 of 27) |
| a pair of particles, 2n directions | the piece with 2n − 2k active directions enters C(2n, k) − C(2n, k−1) times | n = 4: 1, 7, 20, 28, 14; 1240 of 1240 counts |

The rows of the table are groups. A group and one of its representations give a stencil, which is the trace of the
representation written in the eigenvalues, and with it a net and a family of L-functions. An element of SU(2) with
eigenvalues X and 1/X has the trace u = X + 1/X, which is the step of the meshes of this project. For SU(3) the
trace of U plus the trace of its inverse is the equation of the triangular net. The special values of a family are
the values at the special elements of its group.

The entry of the table is a family, which is an equation with its parameter. The L-function at one value of the
parameter depends on the arithmetic of that value. The square net has conductor 15 at energy 5 and conductor
450,590,150,010 at energy 5.001, and the physics is the same at both. The search therefore counts at about ten
values of the parameter for each family.

A row of the table is one system. It holds the degree, the group, and a strip along the system's parameter that
shows the transitions and the L-function between them. The strip for the electron on the square net is the
following.

```
energy E:    1      2      3      4      5      6       7       10
           15.a   24.a   21.a   edge   15.a   120.b   231.a   840.d (rank 1)
           └── inside the band ──┘      └────── outside the band ──────┘
```

## The Energy Scales: Where Systems Are Looked For

The energy scales of physics are the list of places where systems are looked for. They are not an axis of the
table. A scale is a label of how a system is read, and one equation can be read at several scales. The equation of
the square net is an electron at room temperature and a screened charge in a plasma. The deck records the scale of
each reading in its column "rung", and its count of 34 pieces on more than one rung includes such double readings.

Physics already has a table on several rungs of the energy scale. The guess is that these
tables are instances of one format, that the dividers between rungs are places where a symmetry breaks or a
binding gives way, and that the same format finds elements on the rungs that have no table.

| Rung | Elements | The table physics has | Its labels |
|---|---|---|---|
| very cold | pairs and collective excitations: superconductors, superfluids, quantum Hall states | ten symmetry classes of electron phases, with a pattern that repeats in the dimension; Hall states labelled by fractions | which symmetries survive, the dimension, a fraction |
| room temperature | atoms | the periodic table, with shells of 2, 8, 18, 32 | n, l, m and spin |
| hot | ions and free electrons: plasmas | none | |
| nuclear | nuclei | the chart of nuclei, with closed shells at 2, 8, 20, 28, 50, 82, 126 | shell, spin, isospin |
| hadronic | protons, neutrons, mesons | families of 8 and 10, which predicted a missing particle | representations of SU(3) |
| electroweak | quarks, leptons, W, Z, Higgs | the standard model | representations of the gauge groups |
| beyond | unknown; gravity | none | |

Two rungs can be written in the format by hand. The atom gives 2 ζ(s − 2). The simplest nuclear shell model, a
particle in an oscillator well, has shells of 2, 6, 12, 20 states. That is n(n + 1) = n² + n, so its series is
ζ(s − 2) + ζ(s − 1), and the two rungs share the piece ζ(s − 2). The filled shells give the closed-shell numbers
2, 8, 20. Real nuclei continue with 28, 50, 82, 126 because spin and orbit are coupled, and that is not in this
simple series.

The ordinary periodic table has no counted row yet. It enters only through the series 2 ζ(s − 2), written by hand.

## Building Blocks

An L-function is a sum over levels n, and it is also a product with one factor for each prime.
Hydrogen is the plainest case. Shell n holds 2n² electrons, which gives 2, 8, 18, 32, and the series of these
numbers is

```
2/1^s + 8/2^s + 18/3^s + 32/4^s + …  =  2 ζ(s − 2)  =  2 × product over primes of 1/(1 − p²/p^s)
```

Shell 6 has 36 orbitals, which is the product of the 4 and the 9 of shells 2 and 3. Inside one L-function the
primes are the building blocks, and a level that is a product of primes is built from them.

Between L-functions there is a second kind of building block. The L-function of a system splits into pieces that
do not split further, and the same pieces recur in different systems. These pieces are the candidate elements of
the table, and a system is a compound with a formula. The photon on the 4D mesh is one copy of a modular form
(6.4.a.a), three copies of an elliptic curve (24.a) and plain powers of p. The formula was checked at p = 5, 7, 11
and 13.

```
count modulo p = p³ − 4p² + 3p − 7 − a_p(form) − 3p a_p(curve)
p = 7:           343 − 196 + 21 − 7 + 16 − 0 = 177
```

The curve 24.a also occurs in the electron on the square net at E = 2.

## The Variable s

The level n enters with the weight n^(−s), so s works as an inverse temperature for the levels.
It is not the temperature of the model, which is the parameter along the strip of each row. The last column is
measured on the square net at E = 5.

| s | What happens | True value, and the product over the primes below 10 |
|---|---|---|
| large | Only the lowest levels count, and each prime's factor stands alone. This is the cold side. | s = 3: 0.8381 and 0.8407 |
| the edge of the strip | The number of levels grows as fast as their weight falls. | s = 1.5: 0.5229 and 0.5629 |
| the critical strip | The value exists only for all primes together. The zeros and the mirror symmetry of s live here. | s = 1: 0.3502 and 0.4102; the primes below 1000 give 0.2980 and the product does not settle |

## Three Ways to Attach an L-Function to a Model

| Way | What supplies the numbers | When it works |
|---|---|---|
| by states | the number of states at level n | when the level counts multiply |
| by equation | the solutions of the model's whole-number equation modulo each prime | when the model reduces to such an equation; this is the route of the knowledge base |
| by value | an exact quantity recognised as the L-function at a whole number | as a check that ties the other two to something measured |

A particle on a square with periodic edges shows the first way. Its levels are E = m² + n². Level 5 has 8 states,
level 13 has 8, and level 65 = 5 × 13 has 16. Levels 3, 7 and 21 have none. Divided by 4 the counts multiply, and
the series of counts is 4 ζ(s) L(s), where L gives +1 to primes of the form 4k + 1 and −1 to primes of the form
4k + 3. In suitable units the partition function at temperature T and at 1/T differ by the factor T, and that is
the mirror symmetry of this L-function. The second way meets the first here: the circle x² + y² = 1 has p − 1 or
p + 1 points modulo p by the same rule on primes.

## The Toolbox

The tools below are called the L-function toolbox. Agents use any of it, and they are free to go outside it.

| Tool | What it does here |
|---|---|
| stencils of differential operators, from geometric algebra and geometric calculus | They place the field and the operator on the cells of the mesh and give the model's whole-number equation. |
| Langlands | It matches an L-function that comes from counting with one that comes from a function with many symmetries, such as a modular form. A label such as 6.4.a.a names such a function. |
| Frobenius | The solutions are counted modulo p and over larger fields. The counts give the numbers at each prime. |
| characteristic equations | Each prime has one equation whose roots are its numbers. Its degree, its sizes and its bad primes go on the card. |
| Galois groups | They give the symmetry of the solutions: how an L-function splits into pieces, and the group of each piece. |
| counting techniques | [kb/COUNTING.md](../kb/COUNTING.md) lists the ways to count without plain enumeration. |
| the LMFDB | It is the catalogue against which every piece is looked up. |
| direct sums on the mesh | They give the physical quantities that are compared with the values at whole-number s. |

A pattern in s is a regularity in how these L-functions behave along s as the rung changes: the values at whole
numbers, the zeros at the centre, the sign of the mirror symmetry, and where the strip lies.

Gravity and theories on the 5D mesh of the conformal algebra are open to any agent that wants to try them. No
setup is prescribed for either.

## The Method

It is the method by which the periodic table was found.

| Step | What is done | State |
|---|---|---|
| 1. Calibrate | The tables that physics already has are written in the format. | two by hand, the atom and the oscillator well |
| 2. Collect | Systems are run at every energy scale with the toolbox. | the plane nets of the knowledge base and nine mining folders |
| 3. Split | Each L-function is broken into pieces that do not break further. | done for every system counted |
| 4. Card | Each piece gets a card with a few numbers on it. | 663 cards |
| 5. Sort | The cards are laid out in different orders until a regularity shows. | the order by geometry shows the regularities of the table above |
| 6. Predict | A gap in the layout names a piece not yet seen, and a system that contains it is searched for. | the rows of the meshes of 7 and 9 directions were predicted and then counted (143 of 143 cases each) |
| 7. Combine | Each system is written as a formula in its pieces. | the photon on the 4D mesh, and a pair of particles |

## The Card

A card is one piece of an L-function that does not split further.

| On the card | Plain meaning | What fixes it |
|---|---|---|
| count | how many numbers each prime gives | the dimension n of the mesh; 2d on a curved mesh with a level in a number field of degree d |
| size | how large its numbers are at each prime | the dimension: p^((n−1)/2) |
| bad primes, conductor | the primes where it misbehaves | the distances from the parameter to the special values |
| group | how its numbers are spread over the primes | orthogonal for odd n, symplectic for even n |
| centre | whether it has a zero at the centre of the strip, and its sign | a zero occurs only for even n |
| symmetry label | how it transforms under the symmetry of the system | it gives the number of times the piece enters a compound |
| scale and way | the energy scale at which the system was read, and how the L-function was attached | they are labels of the reading |

For a free field the count and the size both follow from the dimension. A layout of the cards by size and by
count is therefore one axis and not two.

A card is a list of numbers over the primes, and a system is a place where the list occurs. The smallest case can
be checked by hand. The equation x² = −1 has 1 + χ(p) solutions modulo p, where χ(p) is +1 when p leaves
remainder 1 on division by 4 and −1 when it leaves 3. The circle x² + y² = 1 has p − χ(p) solutions. Both counts
contain the one list χ, so the card of χ names both equations. In the same way the card 24.a occurs once in the
electron on the square net at energy 2, where the count is p − 3 − a, and three times in the photon on the 4D
mesh, where the count is p³ − 4p² + 3p − 7 − b − 3p·a with b the number of the card 6.4.a.a (4 of 4 primes for
each formula).

The conductor of a card is one whole number built from its bad primes, each raised to a power that says how
badly the card misbehaves there. For χ it is 4, because the list repeats with period 4. For 24.a it is
24 = 2³ × 3, and for 15.a it is 15 = 3 × 5. It is the first number of a label, and the catalogue is sorted by it.
It measures how heavy a card is.

The deck holds 663 cards, 233 with a label in the LMFDB and 430 without. The LMFDB is a catalogue of possible
pieces, sorted by the same numbers. The search runs from systems to the catalogue and from the catalogue to
systems.

## Directions

The directions were ranked on 19 December 2026. Promise and novelty are estimates. The literature was searched for
the formula for F0 only. Directions 8 and 9 were added after the ranking.

| # | Direction | Promise | Novelty | Cost |
|---|---|---|---|---|
| 1 | A rule for the value of s and the rational factors, which names the constant Z1. Done in part on 19 December 2026: Z1 = 1/4 − 1/(3π²) − L(F, 2)/(12π²), with F the partner of the card, and the unnamed number P1″ is the value of F at s = 3 ([partner_card.py](../experiments/mesh_lfunction/partner_card.py)). The formula for Z1 is Laporta's of 2008 in other terms. The rational factors are still fitted. | High. One unnamed number, the second derivative P1″, stood between the product relation and a closed form. | Lower than estimated. The closed form of Z1 through two integrals is in the literature, and the reading as values of the card and its partner at s = 2 was not found. | Thought and fitting |
| 2 | SU(3) on the 4D mesh as a sum over closed surfaces, each an L-function of Q(√−3). Three steps done on 19 December 2026: the count on a closed surface is the count of a mesh whose step factors multiply to 1 ([gluon_surface.py](../experiments/mesh_lfunction/gluon_surface.py)); where three surfaces meet along a curve, SU(2) adds a term from its centre that the circle group does not have ([gluon_junction.py](../experiments/mesh_lfunction/gluon_junction.py)); for SL(3, Z/p) the centre term runs over the cube roots of 1 when the equation uses tr U alone, and the formula fails for tr U + tr U⁻¹ ([gluon_junction_su3.py](../experiments/mesh_lfunction/gluon_junction_su3.py)). | High, with longer odds. The mass gap becomes a statement about one number field. | High. The case of a loop is classical, and the assembly on the 4D mesh in this form is not. | One script for SU(2); a method by characters for SU(3) |
| 3 | The bridge test: the average of 1/(8 − Σ tr Uᵢ) over four elements of SU(2) against 1, Z0, Z1 and 1/π². Done on 19 December 2026: the relation holds at 100 digits, and so do the cases of two and three elements (3 of 3, [group_average.py](../experiments/mesh_lfunction/group_average.py)). | Medium. It joins the constants to the group. | Medium | Minutes |
| 4 | A proof of the formula for F0 | Certain. 70 digits become a theorem. | The formula is the novelty, and the proof secures it. | Writing |
| 5 | The quark card on the 4D mesh, then the constants with quarks | Medium. More formulas of the same kind. | Medium | One or two agent runs |
| 6 | The rotor numbers of the odd meshes | Unknown | Unknown | Minutes for 3 directions |
| 7 | More free meshes, more energies, names for the 430 unnamed cards | Spent. The row of the free field is a rule, and the LMFDB has no tables for most of the unnamed sizes. | Low | Not planned |
| 8 | Interaction as a product rule: the lines that meet at a point have step factors that multiply to 1, direction by direction. Proposed on 19 December 2026. Step 4 is counted, and steps 1 to 3 are not. The steps are in the section [Interaction as a Product Rule](#interaction-as-a-product-rule). | High for QED and electroweak, which have no L-function with an interaction in it. | Unknown. The literature is searched before the first count. | Minutes for one photon; one agent run for two |
| 9 | The generator of cells: a system as a formula of blocks, counted by convolution and matched against the LMFDB. Run on 20 December 2026 for 32 cells of weight 2 to 4 ([cell_generator.py](../experiments/mesh_lfunction/cell_generator.py)). Next: weight 5 and 6, arrays of 3 × 4 eigenvalues, unequal coupling, the six numbers of a mixed cell. | High. It writes rows of the table before they are counted. | The blocks and the forms are known objects. The table and the rule for mixed cells were not found in the literature. | Minutes per scan, no agents |

Directions 1 and 4 together make a complete account of the constants of the 4D mesh. Direction 2 is the most
original of the seven. Direction 3 was run first. Its result is that group elements which do not share an edge produce no new constants, so the new numbers of direction 2
can enter only where faces share edges.

### Further Open Items in the Deck

1. The catalogue has 92 curves with conductor below 100, and the deck holds 27 of them. The 65 without a system
   include 11.a, the lightest of all, and 37.a, the lightest with a zero at the centre. Each is a card that exists
   and has no system yet. A guess is that nets with faces of five or seven sides hold some of them.
2. A whole-number mass on the hypercubic mesh never gives a card that is good at 3 and at 5, because the bad
   primes divide M(M² − 16)(M² − 64) in 4D and the five factors cover every remainder modulo 3 and modulo 5.
   Masses that are fractions, and meshes with other steps, reach the rest of the catalogue.
3. The rows of the meshes of 7 and 9 directions were predicted and then counted, and each holds in 143 of 143
   cases. The row of an odd mesh now has one form, written in
   [NOTES.md](../experiments/mesh_lfunction/NOTES.md). The rotor numbers are the open part: 2^((n−1)/2) numbers
   behind the n numbers of an odd mesh, which are candidates for cards of their own.
4. Three kinds of system are not counted: plane nets whose curves have genus three or more (78 equations of the
   RCSR nets), 3D nets with larger cells, and the electron with flux in both planes.
5. The centre is not determined for the 94 cards of the 3D crystals.
6. The pieces of the SU(2) and SU(3) backgrounds were counted at few masses. Comparing them with the free field
   along the mass is the first test of a shared ingredient between forces.
7. The ordinary periodic table is to be given a counted row, so that the known table calibrates the new one.

## Interaction as a Product Rule

Proposed on 19 December 2026. Step 4 is counted, and steps 1 to 3 are not. Themes: GA (lines meeting at a vertex of
the mesh), Fourier (step factors), Langlands (the cards of the result).

**The rule.** When an electron emits a photon, the step factors multiply direction by direction:

```
X_before = X_after · X_photon        in each of the four directions
```

The faces of a closed gluon surface obey a condition of the same kind, a product equal to 1. The count for
surfaces is a product-convolution of the counts of the single faces, and the same tool applies to lines that meet
on the 4D mesh. QED, electroweak and the gluon surfaces then use one operation.

**A case by hand.** The electron before has the step factor P in one direction and 1 in the other three. It emits
a photon and takes it back. The photon has the step factors x, x₁, x₂, x₃, and the electron in between has P/x,
1/x₁, 1/x₂, 1/x₃. With uᵢ = xᵢ + 1/xᵢ, which is the same for xᵢ and 1/xᵢ:

```
photon:             (x + 1/x)   + u₁ + u₂ + u₃ = 8        8 is the top value of the 4D mesh, the photon has no mass
electron between:   (P/x + x/P) + u₁ + u₂ + u₃ = M
difference:         (1 − P) x² − P (M − 8) x + P (P − 1) = 0
```

The difference is a quadratic in x. It leaves two values of x, and the other three directions satisfy the equation
of the 3D mesh at the energy E = 8 − x − 1/x. One limit: for P = 1 the quadratic has no solution unless M = 8,
where the two equations are the same equation.

**The prediction, written before any count.** The one-photon family carries the cards of the 3D mesh, taken at the
two energies E. Its special values are the M where E meets a special value of the 3D mesh (6, 2, −2, −6) and the M
where the two values of x meet. The discriminant of the quadratic is P² (M − 8)² + 4P (P − 1)². For an electron
that satisfies its own equation before the emission, P + 1/P + 6 = M, it equals P² (M − 8)(M − 4), so the two
values of x meet at M = 8 and M = 4. Both are special values of the 4D mesh.

**The steps.**

| Step | Count | Reason |
|---|---|---|
| 1 | One photon on the 4D mesh, against the prediction above | The first L-function with an interaction in it, at the cost of counts already in the deck |
| 2 | Two photons, where three lines meet | A guess: cards appear here that no mesh without interaction has |
| 3 | The W, the Z and the Higgs on the same lines | A decay should appear as a special value where the masses add up |
| 4 | One closed surface for the group of the Standard Model, SU(3) × SU(2) × U(1) with six elements divided out | The count on a surface has a term from the centre of the group, so the six elements should show in it |

**Step 4, counted on 19 December 2026**
([standard_model_surface.py](../experiments/mesh_lfunction/standard_model_surface.py)). The group is the pairs
(A, B) of a 3 × 3 and a 2 × 2 matrix with det A · det B = 1, which are the rotors of ten directions that commute
with J and keep a split 6 + 4. Three faces with product 1 give the mesh of five eigenvalues: 3 rows and 5 columns,
every row and column with product 1, 8 dimensions and 30 neighbours.

| Question | Answer |
|---|---|
| Is the count over the group the count of a mesh? | Yes. It is p⁸ times six forms of the mesh plus a constant, at 24 of 24 values of M (p = 5, 7). |
| Where does the group enter? | Through the fold. Every split of ten directions has the same mesh, and the split fixes which columns may be permuted: 12 permutations here, 120 for the unsplit SU(5). |
| Do the six elements show? | In the special values 30, 14, 3 and −13, where every face sits at one of the six. In the count over Z/p, through the sixth powers of the determinants. Not in the integral over the group. |
| What are the special values? | Predicted from the critical points of the action: 13 whole numbers and 5 ± 5√5, (−15 ± 5√5)/2. The method gives the known special values of the smaller meshes in 14 of 14 cases. |
| What is the family? | Not found in 2600 walk numbers. The meshes of 2, 3 and 4 eigenvalues have recurrences of degree 2, 4 and 10. |

The next row is the mesh of four eigenvalues, 3 rows and 4 columns. It belongs to the pairs (A, b) with
det A · b = 1 on a split 6 + 2 of eight directions, which is SU(3) × U(1) with three elements divided out, the
group that remains at everyday energies. Its recurrence is found modulo one prime, and its special values are 24,
8, 6, −3, −8, −10 and −12.

**The tie as a power (19 December 2026,
[face_power_rule.py](../experiments/mesh_lfunction/face_power_rule.py)).** A tie by a product becomes a power after
the transform over the group. The count on a closed surface of F faces is the sum, over the characters of the
group, of the F-th powers of one-face sums, at 144 of 144 values of M for 1 to 6 faces of SL(3, Z/p). The free
field is the same statement for a tie by a sum, with the Kloosterman sum K(t) raised to the number of directions.
The one-face sums of the gauge field are products of the same sum with twists. The open piece is the 4D mesh,
where each face lies on four cubes and the cubes are not separate surfaces.

**The generator (20 December 2026,
[cell_generator.py](../experiments/mesh_lfunction/cell_generator.py)).** A tie by a sum makes a system a list of
blocks, written as a formula: K⁴ is the 4D mesh, and F3² is two faces of SU(3) that are not tied. The count of a
cell is the convolution of the histograms of its blocks, and the special values of a cell are the sums of critical
values of its blocks. Two rules were measured on 32 cells of weight 2 to 4.

| Cell | Numbers Per Prime | Cards at Weight 4 |
|---|---|---|
| One kind of block, with or without a square direction | equal to the weight, 22 of 22 | at 38 of 39 special values |
| Two kinds of block | above the weight, 10 of 10: 4 at weight 3 and 6 at weight 4 | at 0 of 35 special values reached in one way, and at 2 of 2 reached in two ways |

A card recurs across cells: 6.4.a.a lies in K⁴, R5, Q R4 and K R4, and the three cards of K⁴ are the three cards
of Q R4 under M → (M/2)². The tables of all 32 cells are in the notes.

**The rule for one edge (20 December 2026,
[edge_rule.py](../experiments/mesh_lfunction/edge_rule.py)).** On the mesh the unknowns sit on edges, and an edge
is shared by several faces. For the rotors of 3D the sum over one edge rotor R of ψ(t·2⟨XR⟩) is p times the
Kloosterman sum Σ ψ(t(x + n/x)), with n the norm of X, where X collects what the edge touches (181,226 of 181,226
values). Three such steps reduce the tetrahedron to one equation in three step factors, with the cards of the
four-face surface (18 of 18). The rule needs no tie between faces, so it applies where faces share edges in any
pattern. The rule for SU(3) and a mesh that is not one closed surface are the next two steps.

**The return sum by place (20 December 2026,
[return_sum_scan.py](../experiments/mesh_lfunction/return_sum_scan.py)).** The return sum of a cell is one function
of M, given by a series from M = ∞ and followed inward with the differential equation of the cell. It was computed
at the 39 points where the generator found a card. At an interior special value a part of it is a value of the card
at 20 of 20 points. At an edge, the outermost special value on its side, it is a value of the card at 3 of 18, and
those 3 are multiples of Z0. The step from a card to a constant therefore works at interior special values with no further
input, and the open problem is confined to the edges. The gluon surface has three named values, at M = 2, −6 and 0.
A rule proposed by the user, a name exactly when L(card, 2) is not zero, holds at 27 of 39 points; at the edges
its half 'L(card, 2) = 0 gives no name' holds at 10 of 10.

**The node rule (20 December 2026, [node_rule.py](../experiments/mesh_lfunction/node_rule.py)).** A special value
has singular points, each a cone over a quadratic form Q in the four variables of the cell. The determinant of Q
gives a quadratic character χ, found by counting modulo p. Every part of the return sum is a value of the card
exactly when the card twisted by χ has rank 0, at 29 of 29 special values with nodes over Q. The idea that a
constant has a name exactly when a point of a group has finite order is the user's, and the group is that of the
twisted card. A constant without a name is the logarithm of a point of infinite order, and two systems with the
same twisted card of rank 1 share it up to whole numbers and a period (4 of 4 pairs, two with a gluon surface).

| Step for a new system | What it gives |
|---|---|
| Count the critical points at a special value modulo p, with the symbol of the quadratic form | the character χ of the node |
| Twist the card by χ and read its rank, from the LMFDB or from the product over primes | rank 0: the constant is a value of the card; rank 1: it is not |
| Look for another system with the same twisted card | the constant is tied to that system's constant by whole numbers |

The table of constants therefore has two kinds of entry: the values of cards of rank 0, and one new number for each
twisted card of rank 1.

**Feynman diagrams as cells (20 December 2026, [banana_r5.py](../experiments/mesh_lfunction/banana_r5.py)).** A
Feynman diagram in two dimensions is an integral over one positive parameter for each line, and its denominator is
an action minus the squared momentum t. For two points joined by five lines of equal mass the action is that of the
cell R5, with M = t (7 of 7 moments). The cell gives the integral over the closed torus, and the diagram is the
integral over the positive part, which obeys the same equation with a term on the right-hand side. The threshold of
the diagram is the top value of the cell. A diagram is therefore a cell with one further number at each special
value. At M = 1 the diagram is π⁴/6 times the constant Z0 of the 4D mesh.

**The rule on the 14 hypergeometric families (20 December 2026,
[hypergeometric_test.py](../experiments/mesh_lfunction/hypergeometric_test.py)).** A hypergeometric family is a cell
whose blocks are tied by a product in place of a sum. A block with weights w of sum d is y₁ + … + y_k = 1, and the
tie is Π y_i^(w_i) = z. The character of the node at the top value is that of (product of d)(product of w), by hand
and by counting at 14 of 14. The rule predicts one named top value of 14 and one is named (14 of 14; 9 of 14 without
the twist). The top values without a name are the numbers of the earlier cells with the same twisted card: the same
number at three cards and a whole-number tie at 3 of 3 others. The steps for a new system in the table above
therefore apply to cells tied by a product, and the count for such a cell is a sum of Gauss sums.

**The nets of two and three dimensions (20 December 2026,
[low_dimension_scan.py](../experiments/mesh_lfunction/low_dimension_scan.py)).** The scan of special values was run
on the 13 cells of two and three variables. The constants are logarithms over π in two variables (9 of 9) and
L(card, 1)/π in three (20 of 20 with a known card), so the numbers without a name belong to four variables, where
the centre of the L-function is a whole number. The geometry axis of the table therefore separates the meshes by
the parity of the dimension once more: odd dimension, no rank and no unnamed constant. The triangular net stacked
along a line has five special values with a piece that is on no card.

**The measured curve (20 December 2026,
[states_per_energy.py](../experiments/mesh_lfunction/states_per_energy.py)).** The imaginary part of the return sum
over π is the number of states per unit of energy of a net, the curve that photoemission and tunnelling measure.
The special values of the cell are the features of that curve, and the constants at the special values are their
sizes (15 of 15 closed forms). At whole-number energies between them the curve is a value of the card at that
energy (116 of 116). This is the first reading of a row as a measured curve: the row gives the values, and the
special values give the shape.

**Real hopping models (20 December 2026,
[hopping_models.py](../experiments/mesh_lfunction/hopping_models.py)).** The special values of the hopping models
of graphene, silicon and copper are the energies that spectra quote (14 of 14 within 1.0 eV, limited by the
calculation behind the models). A real material has many states in the cell, and one net with equal steps
describes one band at best. The label of a band is therefore taken as the cell whose level sets the band shares:
graphene keeps the cell F3 when a second strength is added, because its energy stays a function of F3, and the
lowest band of silicon is the diamond cell R4 to 2.5% of its width. Over the 35 models of elements with a cubic or diamond net
([net_labels.py](../experiments/mesh_lfunction/net_labels.py)) the rule separates them: silicon, germanium and tin
form a class on the diamond cell (2% of the width, 4 of 4 models), and the cubic metals do not fit their nets (3 of
31 within 5%).

**The slope formula (20 December 2026,
[slope_formula.py](../experiments/mesh_lfunction/slope_formula.py)).** A constant without a formula belongs to a
twisted card that vanishes at its centre, and the slope of the card there is a combination of four constants of
the system: 12 of 12 hypergeometric families of rank 1. The three ranks 0, 1 and 2 behave in three ways. The
formula also holds at the top value of six cells that are not hypergeometric
([slope_cells.py](../experiments/mesh_lfunction/slope_cells.py)), the gluon surface among them: 18 of 18 systems of
rank 1. The rank of the twisted card is therefore a label of a system that counts its new constants. The
fraction of each system, in units without a convention, is 1 over a whole number of the primes 2, 3 and those of
the level ([slope_fractions.py](../experiments/mesh_lfunction/slope_fractions.py), 17 of 18), and that number is
arithmetic data of the card with no simple rule.

**Literature.** Not searched for steps 1 to 3. The search comes before the count of step 1. For step 4 the
verdicts are in the notes: the group as a quotient is known, and so are counts of triples with product 1 in fixed
classes. The count with a condition on the action and its mesh were not found.

## The Mass Gap in the Language of the Cards

The equation of a field on the mesh of n directions is
u₁ + … + uₙ = M with M = 2n + m². The table states the mass gap of a gauge field in these terms. The last row but
one is a guess, and the rest is measured or done by hand.

| Statement | In the language of the cards | State |
|---|---|---|
| The field is massless. | M = 2n. The constant wave, with every step factor equal to 1, solves the equation, and the card has lost numbers. | measured for n = 3, 4, 5, 6, 8 |
| A step is a trace. | An element of SU(2) with eigenvalues X and 1/X has trace u = X + 1/X. For SU(3), tr U + tr U⁻¹ is the equation of the triangular net. The elements of SL(3, Z/p) with tr U + tr U⁻¹ = M number p⁷ − 2p⁵ − 3p⁴ + 4p³ + p³ T(M), with T(M) the count of the triangular net. | measured: 26 of 26 cases ([su3_face.py](../experiments/mesh_lfunction/su3_face.py)) |
| The states of the group form a lattice. | The states of the gluon field of SU(3) on a loop are the points (x, y), x, y ≥ 1, of the lattice of the triangular net, with energy (x² + xy + y²)/3 − 1. The lowest have norms 3 and 7, and the gap on a loop is 4/3. Sums over the states are L-functions of Q(√−3). | measured term by term: 3000 of 3000 and 100 of 100 |
| The quotients of the group organise the counts. | The count at one cubic is a sum over the three characters of the permutations of the eigenvalues. The centre of 3 elements is the prime 3: it divides the norm exactly on the states where the centre acts trivially. | measured: 26 of 26 and 3000 of 3000 |
| The special values are the special elements. | The triangular family has the special values 6, −3 and −2. They are the values at U = 1, at the two other elements of the centre, and at the three elements with eigenvalues 1, −1, −1. | by hand |
| m = 0 needs a continuous family of elements that commute with all others. | The constant wave changes a face by g₁g₂g₁⁻¹g₂⁻¹. On the circle every element commutes with every other. In SU(3) only three isolated elements do. | by hand |
| A closed surface of F faces is a mesh. | The product of the faces of a closed surface is 1, and the count of the gauge field is the count of a free field on the mesh whose F step factors multiply to 1: the triangular net for 3 faces, the body-centred cubic mesh for 4, a mesh of 5 dimensions for the cube of the 4D mesh. | measured: 540 of 540 values of M for SL(2, Z/p) ([gluon_surface.py](../experiments/mesh_lfunction/gluon_surface.py)). For SL(3, Z/p) with tr U alone: 50 of 50, at 1 to 5 faces. With tr U + tr U⁻¹: 20 of 20 at 2 and 3 faces, then 8 of 10 at 4 faces and 1 of 10 at 5 ([gluon_junction_su3.py](../experiments/mesh_lfunction/gluon_junction_su3.py)) |
| The centre of the group appears where three surfaces meet. | At a curve shared by three surfaces of two or more faces each, the count for SU(2) is the mesh of the circle group, in its two forms, and one more term: the flux through the curve is held at 1 or −1 and the three surfaces close separately. The circle group has the first term alone. With a wall of one face, as for two cubes that share a face, the extra term is absent. | measured for SL(2, Z/p), p = 3 to 23: 720 of 720 values of M with the term, 193 of 720 without it, 540 of 540 for walls of one face ([gluon_junction.py](../experiments/mesh_lfunction/gluon_junction.py)). For SL(3, Z/p) with tr U alone, p = 5 and 7: the centre term runs over the cube roots of 1 in Z/p, three at p = 7 and one at p = 5, and a wall term sits where two eigenvalues are equal; 80 of 80 values of M, 36 of 80 without the centre term, and 30 of 48 at p = 7 with the root 1 alone ([gluon_junction_su3.py](../experiments/mesh_lfunction/gluon_junction_su3.py)) |
| A closed surface of SU(3) is a named family. | Three faces with tr U alone give a mesh of 4 dimensions that is the product of two meshes of one face. The folded mesh is the hypergeometric family 1/3, 1/3, 2/3, 2/3 at M³/729. It degenerates at M = 0 and at M = 9, 9ω, 9ω², three faces at an element of the centre, where the cards are 27.3.b.a and 27.4.a.a. | measured: 4092 of 4092 pairs (p, M), p = 5 to 199, and 44 of 44 primes at each special value ([su3_three_faces.py](../experiments/mesh_lfunction/su3_three_faces.py)) |
| The zero at the centre follows the centre of the group. | With the usual action the three-face surface has special values M = 18, 2, −6, −9. At M = 18 and M = −9 every face sits at an element of the centre, and the cards 114.4.a.d and 33.4.a.b have sign −1 and rank 1, as 27.4.a.a does for tr U alone. At M = 2 and M = −6 faces have an eigenvalue −1, and the cards 22.4.a.c and 54.4.a.d have sign +1. | measured: 3 of 3 with a zero, 2 of 2 without; the cards matched modulo p at 43 or 44 primes each ([su3_three_faces_action.py](../experiments/mesh_lfunction/su3_three_faces_action.py)) |
| Nothing holds a gauge field of SU(2) or SU(3) at M = 2n. | A card that has lost numbers needs a symmetry that keeps M at the special value. | tested, and it fails in the reading by equation: the top value is the massless point of the mesh of the surface and is reached by the fields with every face equal to 1, for the circle group and for SU(2) alike |
| A gap survives refinement for one copy of the group. | The first level of a circle of N points falls to 0 as N grows. The first level of the mesh with group PSL(2, Z/N) stays above 0.16 at 12 of 12 values of N up to 53. | measured ([group_gap.py](../experiments/mesh_lfunction/group_gap.py)); a lower bound for every N is a known theorem, whose proof uses the size 2√p of a card |

Three steps are open: the same
first level for SL(3, Z/N), two copies of a group joined by a face, and a gauge field on the 4D mesh. The last is
direction 2 of the ranked list: the field on the 4D mesh is a sum over closed surfaces of faces, a surface in the
shape of a torus contributes ζ(s) L(χ₋₃, s) − ζ(2s), and one in the shape of a sphere contributes
(ζ(s − 3) L(χ₋₃, s − 3) − L(3.7.b.a, s))/54. The assignment of the sums to surfaces was done by hand. The count
with shared edges was made on 19 December 2026 for closed surfaces and for three surfaces that meet along a curve.
A closed surface does not separate the circle group from SU(2), and neither do two cubes that share one face.
Three surfaces of two or more faces each do: SU(2) has one more term, in which the flux through the curve is held
at an element of the centre, 1 or −1. The same count for SL(3, Z/p) was made at p = 5 and p = 7. With the
equation in tr U alone the centre term runs over the cube roots of 1 in Z/p, which are three elements only at the
primes that split in Q(√−3), as predicted. With tr U + tr U⁻¹, the usual action, the formula fails, because every
element with an eigenvalue −1 has the value −2. The closed surface of three faces for SU(3) with tr U alone was
then identified ([su3_three_faces.py](../experiments/mesh_lfunction/su3_three_faces.py)): its mesh is the product
of two meshes of one face, the folded mesh is the hypergeometric family 1/3, 1/3, 2/3, 2/3 at M³/729 (4092 of 4092
pairs of a prime and a value of M), and the special values M = 9 and M = 0 carry the cards 27.4.a.a and 27.3.b.a
(44 of 44 primes each). The card at the top value has a zero at the centre. With the usual action, tr U + tr U⁻¹,
the same surface is a second family of four numbers per prime
([su3_three_faces_action.py](../experiments/mesh_lfunction/su3_three_faces_action.py)), with the cards 114.4.a.d,
22.4.a.c, 54.4.a.d and 33.4.a.b at M = 18, 2, −6 and −9, each matched modulo p at 43 or 44 primes. The card has a
zero at the centre at the three values where every face sits in the centre of the group, and at neither of the
other two. At the top value the recurrence of the walks gives four numbers, and the card fixes all but the return
sum ([top_value_numbers.py](../experiments/mesh_lfunction/top_value_numbers.py)): with the usual action,
Y1 = L(114.4.a.d, 1)/2, the combination 7 Y2 + π² Y0 is a period of the card, and 21 Y3 = 3π² Y1 + 4 ζ(3) Y0. The
integral over the group ([group_integral.py](../experiments/mesh_lfunction/group_integral.py)) has the special
values of the mesh at 5 of 5 factors, and at the top value it is a new number in both families: a hypergeometric
sum for tr U alone, and a solution of an equation of degree 6 for the usual action. At M = −6 the second piece of
the count carries the curves 54.a and 54.b. The next targets are the two factors of the equation of degree 6, the
family of curves in the second piece of the count, names for the new sums from the partner of the card, the
surface of four faces, the terms from faces held at an eigenvalue −1, the curve where five discs meet, the card of
the mesh of the cube, and the first level by states on the 4D mesh.

## Closed Forms for the Constants of the 4D Mesh

The constants Z0, Z1 and F0 of the massless field on the 4D mesh are read from the card 6.4.a.a, written f, and from
its partner F, the form with the same symmetry and one pole.

| Constant | Formula | Source |
|---|---|---|
| Z0 | 3 L(f, 2)/π² | Laporta (2008) through an integral C, which is (8π/√3) L(f, 2) |
| Z1 | 1/4 − 1/(3π²) − L(F, 2)/(12π²) | Laporta (2008) through two integrals C and E; here 3C + 7E = (5π/(3√3)) L(F, 2) |
| F0 | γ + 4 ln 2 + 2 L(f, 2) | this repository; no source found |

The rule on s is that the constants are values at s = 2, of the card and of its partner, and that the twin numbers
are their values at s = 1 and s = 3. The measurements are in the sections of
[NOTES.md](../experiments/mesh_lfunction/NOTES.md) dated 19 December 2026. The next targets are a proof of the
formula for F0, a rule for the rational factors, and the same reading on a second mesh.

## The Tower Conjecture for Forces (20 December 2026)

The user's question: given the symmetries of a mesh and its force group, what are the Galois group and the
extension field of the system? The answer below is a conjecture. The measured parts are marked.

**The principle (the user's).** The Galois group of the solutions is as large as the symmetries of the equation
allow, and every drop to a smaller group is caused by a symmetry. It fits the three cases in hand: the crystal
nets at special values have an extra multiplication and a commuting group (the 65 fields); the 4D mesh has none
and the full symplectic group (10 of 10); the new special values of the joint cell have none and S4 (8 of 8).
Hand case: X² + XY + Y² = m carries the sixth roots of 1, and its count is p − 1 for p = 1 mod 3 and p + 1
otherwise.

**The recipe for a stencil with a force.**

1. The stencil: matter on the vertices, a group element on each edge, the hopping equation with M.
2. The symmetry at every site is divided out. Only traces of closed loops remain, and their identities define a
   surface. For U(1) the surface is s² + r² + d² − s r d = 4. For SU(2) it gains the variable t, the trace of the
   commutator: s² + r² + d² − s r d = t + 2. For SU(3) a pair of loops has 8 variables.
3. The hopping equation restricted to that surface is the theory.
4. The symmetries left over are listed: swaps, shifts of the cell, M → −M, and the centre of the force group.
5. The group is predicted: each leftover symmetry gives a small commuting layer, and the rest is the largest
   group possible.
6. The count modulo p checks it.

**The four sources of symmetry on the 4D mesh.**

| Source | What it does to the field |
|---|---|
| Spin: the 16 basis k-vectors of the 4D algebra | Four square roots, group (Z/2)⁴. Exact. |
| The mesh: the 384 symmetries of the 4D cube | The count splits into pieces. Measured: the plain mesh is a piece of 4 numbers and a piece of 2. |
| The centre of the force group | A layer of roots of 1. Measured: N-th roots for a photon value of order N; cube roots for SU(3) at 8 of 9 special values; fifth roots for SU(5) at 3 of 5. |
| The rest of the force group | It is used up in step 2. It sets the number of loop variables (1, 3, 8 for a pair of loops of U(1), SU(2), SU(3)), and the group on them is the largest possible. |

**The predicted entries.** Each theory has two fields. The first is the field of the special values, a tower of
three layers:

| Layer | QED, U(1) | Electroweak, SU(2) × U(1) | QCD, SU(3) |
|---|---|---|---|
| Roots of 1 | 4N-th roots for a cell of N sites (measured for a fixed photon value, N = 2, 3, 4) | the same, with i always present | cube roots, √−3 (measured, 8 of 9) |
| Square roots stacked on them | permuted by the roots of 1 (measured: groups of order 8 and 24) | the same, with different square roots for the left and right halves of the electron | the same |
| Top layer | S4 for each free photon value (measured on one cell) | a product of two symmetric groups, one for each half | one symmetric group over Q(√−3), larger again |

For the two-site QED cell at c = 1 the field is √2 joined with the roots of x⁴ − 12x³ + 40x² + 96x − 688, with
group S4 × Z/2 of order 48.

The second is the field behind the L-function, one for each prime ℓ. The prediction is the full symplectic group
modulo ℓ for every theory, of a size that grows with the force group. Measured: 4 rows, with a 2-by-2 piece
beside it, for the free field; 10, 18 and 26 rows for a fixed photon value of order 2, 3 and 4.

**What refutes it.** A top layer smaller than the symmetric group with no symmetry that explains it. A root of 1
that is in neither the centre of the force group nor the size of the cell. A group of the L-function that is not
symplectic.

**The first test (20 December 2026, `joint_4d.py`).** The 4D cell of two sites with a free photon value on each
of the three planes through the direction of the two sites. The top layer is a full symmetric group at 59 of 59
polynomials of degree above 2 (S3, S4, S5 and S10), which supports the principle. Two details of the QED row are
corrected: the degree of the top layer is 3, 4, 5 or 10 and not 4 for each photon value, and the square roots are
√2, √5, √10, which are 2√(1 + m²) for m planes at a corner, and not roots of 1 of the size of the cell.

**The next tests.** Cells of 3 and 4 sites, the rotor on the link, and a cell with free values on all six planes.

## Three Proposals With Wide Reach (20 December 2026)

Three proposals were made on 20 December 2026 in answer to the question of what would be understood outside the
field. The first rests on a measured result. The second and third are guesses, and each has a first step that
decides it.

### The Strong Force on a Breadboard

A gauge field on a closed surface of the mesh is a free field on another mesh (540 of 540 values for SL(2, Z/p)
and 144 of 144 for SL(3, Z/p)). A free field on a mesh is a network of identical components wired in the pattern
of the mesh, and the impedance at a node of such a network is its return sum, with the drive frequency in the
place of M. The closed surface of three faces of SU(3) is therefore a wiring diagram: a mesh of 4 dimensions with
18 neighbours. Its constant at the top value, 1.12556477…, is a number that a meter reads. Lattices of four
dimensions have been built as electrical circuits. The statement covers one small surface and not the full theory.

The first step is the list of connections of that mesh in a form a circuit can use, and the component values that
place the top value at a convenient frequency.

### A Time Direction Gives a Crystal New Constants

The table so far has new constants only in four variables: the nets of two and three dimensions have none (29 of
29 special values), and the cells of four variables have one where the twisted card vanishes at its centre (18 of
18). The article treats time as one more direction of the mesh. A field on a net of three dimensions that is
updated in steps of time obeys

```
(T + 1/T) + (X₁ + 1/X₁) + (X₂ + 1/X₂) + (X₃ + 1/X₃) = M
```

with T the factor for one step of time. This is the wave equation with the second difference in time,
φ(t + 1) + φ(t − 1) + (the sum over the neighbours) = M φ, and for the simple cubic net it is the equation of the
4D mesh. One limit: a field that does not change in time has T = 1, and the equation is that of the net at M − 2.

The guess is that a crystal driven in steps shows the constants of four variables: 3 L(6.4.a.a, 2)/π² at the top
value of the driven simple cubic net, and the constants without a formula at the inner special values, the same
numbers that occur on gluon surfaces and in Feynman diagrams. A static crystal has none of these.

The first step is on paper: a net of three dimensions from the RCSR with a time direction added, run through the
scan, and the rank of its twisted cards read off. The second is the drive that realises the second difference in
time. A crystal under a periodic pulse follows this equation only for a suitable pulse, and finding that pulse is
part of the proposal.

Literature, one search on 20 December 2026: physics of four dimensions has been measured in systems of two
dimensions by a slow periodic change of the lattice (Lohse and others, and Zilberberg and others, Nature 2018), and
with internal states of atoms as extra directions (arXiv:2210.06322). Those experiments measure a response that
comes in whole numbers. A constant of the mesh as the measured quantity was not found.

### The Second Page of the Periodic Table

Eighteen systems carry one new constant each, and one constant occurs in several systems: a gluon surface, a
Feynman diagram and a mesh of four dimensions. The proposal is a drawn table with one named entry for each twisted
card of rank 1, its number, and the systems that share it, beside the rows of rank 0 and rank 2. It adds no
measurement. It makes the first two proposals easy to state.

## The Directions of the README up to 20 December 2026

The README carried these lists until 20 December 2026, when it was shortened. They are kept here as a dated record. Step 7 of the second list, the formula for L′, was run on 20 December and holds at 18 of 18 systems.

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

### Proposed Steps of 20 December 2026 (Record)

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

### The Practical Direction of 20 December 2026 (Record)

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
field is now a rule. 
