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
| The massless wave of the gluons is not stable in a gear. | Around a uniform gear of N teeth the top of the gluon's band lies above M = 2n, and the electron's lies below. The lowest levels are φ − φ²/8 for a scalar, φ²/8 for the electron and −φ for the gluon, φ = 2π/N. | measured: 9 of 9 gears from 4 to 64 teeth, and the number of negative levels 8 k L₁ at 10 of 10 ([su3_stencil.py](../experiments/mesh_lfunction/su3_stencil.py)) |
| The constant wave costs. | F = dA + A∧A, exact in six terms with A = U − 1. For a constant field dA = 0 and F comes from A∧A alone. On 2⁴ sites the independent F number 360 at A = 0 and 384 at a general field; the photon has 45 at both. | measured, as predicted |
| Flux turns flux (the user's guess, 21 December 2026). | The gears of two faces at a vertex do not commute. The gears between gears form levels, each about the square of the one before; the photon stops at level 1. | measured for U(1), SU(2), SU(3) |

The first level of SL(3, Z/N), and one and two faces of it, were measured on 21 December 2026
([sl3_gap.py](../experiments/mesh_lfunction/sl3_gap.py)): the level stays between 0.034 and 0.043 as a mesh, and a face has two
phases that meet at one coupling, where the gap closes as 1/√order. SL(3, Z/N) has no elements near 1, so it does not refine
toward SU(3), and the pair with the circle does not separate a massless force from a gapped one. The stencil of the field itself was then written with the real group
([su3_stencil.py](../experiments/mesh_lfunction/su3_stencil.py)): the last three rows of the table. Two steps are open: a
stand-in for SU(3) with small steps (costs that follow the distance from 1 along the ladder, or the points of SU(3) over
Z[ω] with a power of one prime below), and a gauge field on the 4D mesh. The last is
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

## The Gear Form and the Ladder Conjecture (21 December 2026)

This section records the picture agreed with the user on 21 December 2026. It extends the tower conjecture above
from the fields of the special values to the counting itself.

**The problem.** A free system has steps that commute. A solution is one number for each step, the system is one
polynomial in those numbers, and its points modulo p give Frobenius, the Galois group and the L-function. Every
row of the table was filled this way. With a force the steps do not commute,

    T_μ T_ν = F_μν T_ν T_μ,        D² ψ = m² ψ,

and no set of numbers obeys the first relation when F ≠ 1: for F = −1, t₁ t₂ = −t₂ t₁ forces t₁ t₂ = 0. The
classification needs a form for algebras that do not commute. Every force and gravity stand behind this step.

**The gear form (the user's).** The photon F is a gear on every face, and the electron is a rotor with parts on
the vertex, the faces and the hypervolume. A gear with N teeth is F equal to an N-th root of 1. The object counted
is the set of gear settings that work on a cell.

**A cell is the steps written as arrays.** For a gear with 2 teeth on one plane:

    T₁ = [ a   0 ]      T₂ = [ 0  1 ]        T₁ T₂ = −T₂ T₁,    T₁² = a² = A,    T₂² = b = B
         [ 0  −a ]           [ b  0 ]

This is the cell of two sites: the electron's step factor is a at one site and −a at the next. With N teeth the
arrays have N rows, so the number of teeth, the size of the cell and the wavelength of the photon are one number.
The N-th powers of the steps commute with everything. They are the labels of the solution, here (A, B).

**The three rows.**

| Row | Unknowns | Equation | Where the photon appears |
|---|---|---|---|
| Top | the labels, the N-th powers of the steps | the electron's equation as one polynomial, counted modulo p | its value is in the polynomial, and N decides which powers are labels |
| Second, for each label | the entries of the arrays | an equation for the arrays to exist, over the field with a root of the label | the gear relation is the equation |
| Third, for N = ℓⁿ | the same for the smaller gear inside | one more ℓ-th root for each rung | the teeth refined along a prime |

The top row for a fixed photon value is measured (`flux_plane.py`, `flux_full.py`): P_N(M − u₃ − u₄) = w₁ + w₂
with w = Y + 1/Y and Y = X^N, and with the full derivative at N = 2, (M − u₃ − u₄)² = u₁² + u₂² + 4. The two
steps of the plane enter as N-th powers, and the 4 is 2 − F − 1/F at F = −1.

The second row by hand, N = 2. When A has no square root the arrays are

    T₁ = [ 0  1 ]      T₂ = [  x    y ]        and they exist exactly when   x² − A y² = B
         [ A  0 ]           [ −Ay  −x ]

has a solution. Modulo p it always has one. Over the whole numbers it can fail: A = −1, B = 3 needs x² + y² = 3,
which has no solution in fractions, and the failure shows modulo 4 and modulo 9. The second row is therefore
silent at most primes and speaks at a short list of primes for each label.

**The recursion.** A gear holds a smaller gear: with T₁ T₂ = i T₂ T₁, the pair T₁², T₂ obeys T₁² T₂ = −T₂ T₁², a
gear with 2 teeth. With ℓⁿ teeth, T₁^ℓ and T₂ form a gear with ℓⁿ⁻¹ teeth. Each level is an ordinary polynomial
over a field one layer larger than the last. The problem that does not commute unrolls into commuting equations
over a tower of fields.

**Counting as tooth counting.** Every unit modulo p is a power of one generator, so it is a tooth position on a
gear with p − 1 teeth. Hand case: t + 1/t = 3 at p = 11 with generator 2 reads 2ᵏ + 2⁻ᵏ = 3 and holds at k = 4
and k = 6. The coefficient is a_p = settings − 1, which is +1 when 5 is a square modulo p and −1 when it is not.

| Count | Teeth on each gear | What it gives |
|---|---|---|
| modulo p | p − 1 | a_p |
| in the field of pⁿ elements | pⁿ − 1 | the other numbers per prime at p |
| modulo pⁿ | pⁿ⁻¹ (p − 1) | nothing new at most primes; the exceptional primes of the second row |

**Gears and the generators of the groups.** A gear is the exponential of a generator of the force group, and the
tooth position is the amount turned.

| Force | Generators | A gear on a face | Teeth |
|---|---|---|---|
| U(1) | 1 | exp(2πi k/N), k the tooth position | the N-th roots of 1; positions add |
| SU(2) | 3, the bivectors of a space of 3 dimensions | a rotor exp(θ B/2) | a finite set of rotors; positions do not add, since turns about different axes do not commute |
| SU(3) | 8 | the same with 8 directions | the same |

The face gives the plane of spacetime and the force group gives the generator. The photon has one number on each
face, F_μν, and SU(2) has three. Hand case: the gear with 2 teeth, F = −1, is the generator of U(1) turned half
way, exp(iπ).

In the predicted ladder below, the Galois group has one generator for each step and one for each plane, and the
generator of a plane turns the gear of that plane by one tooth: it multiplies the ℓⁿ-th root by a root of 1. The
conjecture therefore says that the Galois group is a copy of the group that the steps and the gears generate. At
2 teeth this is the group of 8 elements, the symmetries of a square, whose centre is the half turn, the gear −1.
The centre of the force group is the part of the gears that commutes with everything, and it appears as roots of
1: every order for U(1), −1 for SU(2), cube roots for SU(3) (measured at 8 of 9 special values).

**The gear is the curvature.** The interaction is that each step of the electron carries a turn,
T_μ = (turn U_μ) × (step). Round one face the turns multiply to the gear, F = exp(i e × flux through the face),
which is the relation T_μ T_ν = F T_ν T_μ. In the continuum it is the statement that the covariant derivatives do
not commute and that their commutator is the field strength. F = 1 is a flat face, and the cost 2 − F − 1/F is the
square of the curvature for a small turn.

**Where the number of teeth comes from.** N is the denominator of the field strength on a face in flux quanta: a
flux of k/N of a quantum gives F = exp(2πi k/N).

| Setting | Source of N |
|---|---|
| A fixed field | the strength of the field: the flux through a face is k/N of a quantum |
| A closed periodic cell | the cell: the flux through a closed surface is a whole number of quanta, so a uniform field on a plane of L faces has k/L on each |
| A photon that fluctuates | a choice: the gear runs over the whole circle, N teeth approximate it, and the ladder ℓ, ℓ², ℓ³ fills the circle |
| Counting modulo p | none needed: every unit modulo p is a (p − 1)-th root of 1 |

Hand case: 1/3 of a flux quantum on every face. The electron gains a cube root of 1 round a face, its wave repeats
after 3 faces, and the cell has 3 sites. The roots of 1 enter because the group of the photon is the circle and
the roots of 1 are its finite subgroups. The sum over all gear settings, each with the cost 2 − F − 1/F on a face,
is quantum electrodynamics, and the ladder does that sum on finer gears.

**Roots and coroots.** The photon has none: its group is one circle. For SU(2) and SU(3) they separate the two
roles of a gear.

| | What it describes | In gear terms |
|---|---|---|
| Coroots | where a gear can sit | the tooth positions are the points of the coroot lattice divided by N |
| Roots and weights | how a particle responds | the number of teeth a particle is turned by is the pairing of its root or weight with the tooth position |

Hand case, SU(2) with 4 teeth: the gear is the diagonal array with entries i and −i, one tooth along the coroot. A
doublet (pairing 1) is turned by one tooth, the factor i. The field of the force itself (pairing 2) is turned by
two teeth, the factor −1. For SU(3) the coroot lattice is the triangular lattice of a plane, and a gear has two
tooth numbers (k₁, k₂) and N² positions.

Three consequences. The centre of the group is the set of positions that turn every root by a whole number of
turns: the force field does not see them, and they turn a quark by a cube root of 1 (the cube roots measured for
SU(3)). One gear can always be rotated onto the coroot lattice, and the gears of different faces cannot all be
rotated there together, which is where gears that do not commute come from. The exchange of roots and coroots is
the Langlands dual group, to which L-functions are attached, and in physics it is the exchange of electric charge
and magnetic flux; this is known mathematics, and its use on the mesh is not tested.

**The conjecture (the user's).** The fields of the gear counting form a ladder of the kind Iwasawa studied: the
rungs are the gears with ℓ, ℓ², ℓ³ teeth, and one object governs every rung, as one power series governs the class
numbers of the fields of ℓⁿ-th roots of 1. That object is the entry of the table for an interacting theory.

**The predicted ladders.** These are predictions and are not measured, except where marked.

For a photon gear with ℓⁿ teeth on one plane, three layers:

| Layer | Field added | Group | Status |
|---|---|---|---|
| Roots of 1 | the ℓⁿ-th roots of 1 | the units modulo ℓⁿ, commuting | measured for N = 2, 3, 4 |
| Roots of the labels | an ℓⁿ-th root of each of the two labels | one generator for each step, Z/ℓⁿ each | measured as square roots permuted by the roots of 1 (orders 8 and 24, N = 5 to 12) |
| The gear | an ℓⁿ-th root of a solution of the second row | Z/ℓⁿ, generated by the commutator of the two generators above | predicted |

The second and third layers together repeat the gear relation: two generators, one for each step, whose commutator
is a third that commutes with both. This is the group of the steps themselves, read modulo ℓⁿ. With the roots of
1 its order is ℓ³ⁿ × ℓⁿ⁻¹ (ℓ − 1):

| ℓ | n = 1 | n = 2 | n = 3 |
|---|---|---|---|
| 2 | 8 | 128 | 2,048 |
| 3 | 54 | 4,374 | 354,294 |

On the 4D mesh the ladder has one generator for each of the 4 step directions and one for each of the 6 planes:
the vectors and the bivectors of the algebra, with the commutator of two vectors the bivector of their plane. The
closing condition on cubes, ∇∧F = 0, is what stops the ladder at the bivectors. The order at rung n is
ℓ¹⁰ⁿ × ℓⁿ⁻¹ (ℓ − 1).

For SU(2) and SU(3) the gears themselves do not commute. The commutators then continue onto the cubes and the
hypercube, and the prediction is a ladder that does not stop at the bivectors, above the layer of roots of 1 that
the centre of the group gives (cube roots for SU(3), measured at 8 of 9 special values).

For interacting QED the positions of the gears are unknowns, tied to the electron by ∇·F = J. The field of the
gear values at the solutions lies below the ladder. It is measured on the cell of two sites (`qed4d.py`): a full
symmetric group at 74 of 84 polynomials of degree above 2. The 10 exceptions have the group of 8 elements, which
is the group of the ladder at ℓ = 2, n = 1. Their labels are measured: at m² = 1 the pairs (A, B) are (−1, 17)
and (39, −2415); at m² = 4, (6, −15); at m² = 1/4, two pairs with larger numbers. For (−1, 17) the second row is
x² + y² = 17, solved by (1, 4), and for (6, −15) it is x² − 6y² = −15, solved by (3, 2). Whether these 10 are the bottom rung of the ladder is the first thing to test.

The growth along the ladder. The numbers per prime for a fixed photon value on one plane are 10, 18, 26 at
N = 2, 3, 4 with the hopping alone, which is 8N − 6 (12 at N = 2 with the full derivative). An estimate from that
line: 58 at 8 teeth and 122 at 16.

**What refutes it.** A rung whose group has no commutator layer, so that the roots of the labels commute. A group
larger than the orders above with no symmetry that explains it. Numbers per prime at 8 teeth far from the line.
A ladder for SU(2) that stops at the bivectors.

**What is established and what is open.** The top row and the tooth form of the count are established, and they
are the method of the whole repository. The second row is the classical theory of algebras that do not commute
over a field; its use here is the session's proposal. The unrolling of the coupling ∇·F = J, and the object that
governs all rungs, are open.

**A count that is empty (`gear_count.py`).** With the electron's step factors free, every face-gear setting of one
photon wavelength admits a rotor solution: 72,544 of 72,544 settings over ten primes. A count on the top row
alone, with the photon's gears as free units modulo p, does not see the ladder.

**The top row with the full derivative (21 December 2026).** On a plane with a gear of N teeth the equation in the labels is
(τ − a_N(s))² = (2 sin(2π/N))² (16 − s²) h_N(s)², with a_N and h_N over Q(cos(2π/N)) (N = 2 to 9;
[gear_extensions.py](../experiments/mesh_lfunction/gear_extensions.py)). The field of the equation is the real field of the
N-th roots of 1 with one square root added by the spin term, and along N = ℓⁿ it is the cyclotomic tower with one
quadratic step at every rung. The labels lie on one elliptic curve over that field, and the count modulo p agrees at 22 of
22 cases. The measured part of the ladder conjecture is this field; the second row and the gears outside the centre are open.

**The group modulo p (21 December 2026).** The counts for SU(3) up to this date froze the gluon field and counted a wave on
it, or counted group elements over a ring with no prime in it. In QED the roots of unity are both the values of the turns
modulo p and the tool of the count. For a group that does not commute the two separate
([group_mod_p.py](../experiments/mesh_lfunction/group_mod_p.py)).

| Job of the roots of unity in QED | For a group that does not commute |
|---|---|
| The values of a turn modulo p: a gear of p − 1 teeth | The group itself with entries modulo p. U(1) is a² + b² = 1, with p − 1 or p + 1 elements; SU(2) is the rotors with a² + b² + c² + d² = 1; SU(3) is SL(3, F_p) at the primes that split, with gears of (p − 1)², p² − 1 and p² + p + 1 teeth |
| The tool of the count: sums of roots of unity | The characters of the group. Pairs of steps with flux F number \|G\| Σ χ(F)/χ(1) (Frobenius). A gear of N teeth is a character of size N |
| The step factor u = X + 1/X | Twice the scalar parts of the steps and of their products |

One face is counted. For SU(2) the settings with a flux of scalar part k/2 are the points of the surface
x² + y² + z² − xyz − 2 = k, with p² + [3 (k − 2 | p) + (k² − 4 | p)] p + 1 points (312 of 312 cases); the two square roots
are the fields of the flux's turn and of its half, which for a gear of N teeth are the fields of the roots of 1 of order N
and 2N. For SU(3) the flat settings per frame are p² + p, and 8 more when p = 1 mod 3 (4 of 4 primes), and each element of
the centre has one setting at p = 7. On the question of the teeth: the photon's gear in the form a² + b² = 1 has p − 1 teeth
where p splits in Z[i], which is the gear of the units modulo p, and p + 1 teeth where it does not. The next steps are four directions with entries modulo p, the unitary form at the
primes that do not split, and the pieces of the quark and the gluon on each family of solutions.

## A Ladder by Hand (21 December 2026)

Two ladders that can be checked with pencil. The first commutes and the second does not.

**The ladder of a gear alone: teeth 2, 4, 8, 16.** The fields are the rationals with the N-th roots of 1 added,
N = 2, 4, 8, 16. The count at a prime p is the number of tooth positions of the N-tooth gear that exist modulo p,
the solutions of x^N = 1. It equals the largest common divisor of N and p − 1.

| p | 2 teeth | 4 teeth | 8 teeth | 16 teeth |
|---|---|---|---|---|
| 3 | 2 | 2 | 2 | 2 |
| 5 | 2 | 4 | 4 | 4 |
| 7 | 2 | 2 | 2 | 2 |
| 17 | 2 | 4 | 8 | 16 |
| 41 | 2 | 4 | 8 | 8 |

A prime climbs the ladder to a rung and stays there. The rung is the power of 2 in p − 1. The prime acts on the
gear by multiplying every tooth position by p, and a position is counted when that leaves it where it was.

One rung by hand, 4 teeth. The positions are 1, i, −1, −i. Modulo 5 the fourth powers of 1, 2, 3, 4 are 1, 16, 81,
256, all equal to 1, so all 4 positions exist, and 2 is i since 2² = 4 = −1. Modulo 7 only 1 and 6 work: no number
squares to −1, so i does not exist there. The count is 4 where i exists and 2 where it does not, and the record of
that answer over all primes, +1 or −1, is the L-function of the rung.

Each rung asks one more question of the prime:

| Teeth | New number needed | Modulo 5 | Modulo 17 |
|---|---|---|---|
| 2 | −1 | exists | exists |
| 4 | i, a square root of −1 | exists: 2 | exists: 4 |
| 8 | a square root of i | does not exist | exists: 2, since 2² = 4 |
| 16 | a square root of that | does not exist | exists: 6, since 6² = 36 = 2 |

The extension ladder is the list of new numbers, each field the one below with one more square root. The
L-functions are the records of the answers, one new record for each rung. In full a record holds a root of 1 for
every prime and not only yes or no.

The L-functions. At N teeth the count splits into N/2 L-functions, each with one number per prime, and that number
is a root of 1 that depends only on p modulo N. A rung keeps the L-functions of the rung below and adds new ones.
At 4 teeth the new one has a_p = +1 for p = 1 modulo 4 and −1 for p = 3 modulo 4, and its value at s = 1 is
1 − 1/3 + 1/5 − 1/7 + ... = π/4. Iwasawa's result is that one power series gives the values of all the
L-functions of the ladder.

**The first rung that does not commute: the fourth roots of 2.** The field is the rationals with i and the fourth
root of 2. Its group has 8 elements, the symmetries of a square: one generator turns the root by i (one tooth of
a 4-tooth gear), and one swaps i and −i. It is the group measured at the ten quartics of `qed4d.py` and at the
special values of a fixed photon value (N = 5, 6, 8, 12). The count is the number of solutions of x⁴ = 2 modulo p.

| p | Solutions of x⁴ = 2 | p modulo 8 | a_p of the new L-function | How p acts on the square |
|---|---|---|---|---|
| 3 | 0 | 3 | 0 | a quarter turn |
| 5 | 0 | 5 | 0 | a quarter turn |
| 7 | 2 (x = 2, 5) | 7 | 0 | a flip |
| 17 | 0 | 1 | −2 | the half turn |
| 73 | 4 (x = 18, 25, 48, 55) | 1 | +2 | nothing |

The count is 1 + c_p + a_p, with c_p = +1 for p = ±1 modulo 8 and −1 otherwise (the L-function of √2, from the
rung below). The new L-function has two numbers per prime, and a_p is their sum, one of 2, 0, −2. It is not a
product of L-functions with one number per prime. The value −2 occurs exactly when p acts as the half turn, the
centre of the group, which is the gear −1.

**What this says for the gear form (a prediction).** The commuting rungs give L-functions with one number per
prime. A rung that does not commute gives L-functions with several numbers per prime, as many as the rows of the
arrays: N for a gear with N teeth on one plane. The L-function of a system with a force is then the L-function of
its top row, with these pieces of the ladder attached to it.

## The Strategy for the Gear Count, the Classification and the Walks (21 December 2026)

**One weight in three forms.** The sum over the settings of one photon gear gives a weight for its face.

| Where | The weight of one face | Closed walks of 4 turns |
|---|---|---|
| The laboratory, real numbers | a Bessel function: the mean of exp(β (F + 1/F)) over the circle | 6 |
| Modulo p | a Kloosterman sum: the same mean over the units modulo p | 6 modulo p |
| N teeth | the same mean over the N-th roots of 1 | 8 at N = 4, where two walks go all the way round |

For one face alone the three forms agree on the number 2: F + 1/F has 2 critical points, F = ±1; the Kloosterman
sum has 2 numbers per prime; the equation of the Bessel function has order 2.

**The three tracks.**

| Track | Object | Method |
|---|---|---|
| Count | Z_p(β, m²) = Σ over gear settings of χ(β × face sum) × (number of rotor solutions) | a multiplier t makes it one character sum of χ(β S + t P) over all the gears; on the cell of two sites it is Σ_g χ(β S(g)) n(g) with n(g) of `gear_count.py` |
| Classify | the degree, the extension field, the L-function, the ladder | the degree is the number of critical points of β S + t P, which are the classical field equations; the extension field is the field of the critical values; the ladder is the same sum with the gears kept to ℓ, ℓ², ℓ³ teeth |
| Walks | Z(β, m) over the real numbers | the expansion in β (the turns of a gear) and in 1/m (the closed walks of the rotor) gives whole numbers; their recurrence has the order of the degree; the constants are values of its solution at the physical β |

**The variables.** The force group, the teeth, the cell, β and m². The cost follows the number of critical points:
2 for one face and 344 for the QED cell of two sites at a general mass. An L-function with 344 numbers per prime
is not determined by counts at small primes.

**The order of work.**

1. One plane with two sites and the rotor: the smallest interacting cell, where the whole L-function and the
   recurrence can be determined.
2. The 4D cell of two sites: the degree against 344, and the group against the measured fields.
3. The ladder at 2, 4, 8 teeth on the cell of step 1.
4. SU(2), where the gears are rotors.

**First results, on the 4D cell of two sites (21 December 2026, `tooth_count.py`, `tooth_ladder.py`).** The count in
tooth numbers is done for the 4D cell of two sites with the weight P⁸ of the rotor. A whole number k on each gear
counts the teeth by which the electron's walks turn it, and one table T_k(m²) serves the sum with Bessel functions,
with N teeth and with Kloosterman sums. On the ladder of 2, 4, 8, 16 teeth the level field has rank 5, 11, 174,
16,822, the group stops commuting at 8 teeth, and one gear follows the growth law of Iwasawa with λ = 2. The
object that governs every rung of one gear is the electron's polynomial written around the flat gear, in T = g − 1.
The orders 8 and 128 of the predicted ladder belong to a uniform gear on a cell of N sites and are not tested by
the cell of two sites. The numbers are in `experiments/mesh_lfunction/NOTES.md`.

**Constants measured in the laboratory.**

| Constant | Status |
|---|---|
| The Hall numbers of a gear (whole numbers; at 3 teeth the two gaps carry 1 and −1) | known physics, a calibration of the tooth counts |
| The running of the charge: the amount the electron adds to 1/e² for a long photon wave | measured (`vacuum_polarization.py`): (1/(3π²)) [ln(16/m²) + 6 L(6.4.a.a, 2)], with the textbook coefficient of the logarithm, exact |
| Asymptotic freedom: the amount the gluons of SU(n) add to 1/g² for a long wave | measured (`asymptotic_freedom.py`): −(11n/(48π²)) ln(16/m²) − (7n/8) L(6.4.a.a, 2)/π² − n/16 + 1/(8n); the published constant k1 of the mesh to 16 digits |
| The electron's free energy in a fixed gear: 4 × the mean of log P per site | measured (`mahler_check.py`): a value of the L-function of P = 0 in the 2 cases where that L-function is known; a new number at 2 teeth on the 4D mesh |
| The mesh constants of QED of the repository (values at s = 2) | measured; step 1 adds one exchanged gear |
| The correction to the magnetic moment of the electron | needs the limit of large cells |

**The literature (searched 21 December 2026).**

| Point | Verdict |
|---|---|
| Bessel functions, Kloosterman sums and values of L-functions | known and proven in part (Fresán, Sabbah, Yu, 2023, after Broadhurst and Roberts) |
| The degree of the L-function of a character sum | known: it is a volume (Adolphson, Sperber, 1987). That the volume counts critical points is Kouchnirenko's theorem, stated from memory and not confirmed by the search |
| Iwasawa ladders for towers of covers of a graph | known: the number of spanning trees follows the growth law with μ, λ, ν (Vallières and others). No tower with a gauge field was found |
| The partition sum of a gauge field as a character sum modulo p | nothing found |

## The Derivative Without a Mesh (22 December 2026)

The user's proposal: physics need not be attached to a mesh. The geometric covariant derivative, with its
connection and the signature of its space, determines the variety, the Kloosterman sums and the characters.

**The mesh is a lattice.** A step is T_μ = exp(D_μ). The square D² is a quadratic form Q over the rational
numbers, fixed by its dimension, its discriminant and one sign at every prime; the signature is the sign at the
infinite prime. The signs multiply to +1 over all primes, so a change of signature is paid for at a finite prime.
The null cone Q = 0 in four variables has p³ + χ(det Q)(p² − p) points: 33 at p = 3 for a² + b² + c² + d², and 21
for t² − x² − y² − z², whose determinant is −1. The two forms differ at the primes that are 3 modulo 4, the
character of Q(i).

| What D Carries | Arithmetic |
|---|---|
| the rotors of a plane with bivector B | the elements of norm 1 of a quadratic field; modulo p they number p − χ(p), the factor of L(χ, 1). For the circle the product over p of p/(p − χ₋₄(p)) is π/4. |
| the mass shell uv = m² of a plane | u and v are a step factor and its inverse, and the sum of e((u + v)/p) over the shell is the Kloosterman sum |
| the dimension n | the transform of the quadric Q = m² is a Kloosterman sum for even n and a Salié sum, with a closed form, for odd n; over the real numbers these are Bessel functions of whole and of half-whole order |
| the group | #SL₂(F_p) = p³(1 − p⁻²), and the product of p³/# over the primes is ζ(2) = π²/6; for SL₃ it is ζ(2) ζ(3) |
| the characters of the group modulo p | a torus and a character of it: a gear and a tooth number |
| the part that does not commute | a class of the group at each prime, whose trace is the Kloosterman sum |

**A solution is what one turn round its source does.**

    D = d − ½ dt/t        D f = 0  gives  f = √t        one turn round t = 0:  exp(∮ ½ dt/t) = −1

This is Cauchy's integral of a simple pole, and Stokes's theorem says the same: the integral of the connection round
a loop is the flux inside. Modulo 7 the squares are 1, 2 and 4, and the solution is the row

    t      1   2   3   4   5   6
    √t     +   +   −   +   −   −

Across the primes, √5 has the sign + at 11 and 19 (4² = 5 modulo 11, 9² = 5 modulo 19) and − at 3, 7 and 13. The
source is the bad prime.

**Two kinds of source.**

    mild:    D = d − a dt/t     f = t^a     modulo p: a character χ(t), a tooth number
    sharp:   D = d − dt         f = e^t     modulo p: e(t/p)

The form dt has a double pole at ∞ with residue zero, so Cauchy's integral does not see a sharp source. With both
kinds, ∫ t^a e^(−t) dt/t is the Gamma function and Σ χ(t) e(t/p) is the Gauss sum. Cauchy's formula for a
coefficient becomes a sum over the gear of p − 1 teeth:

    I_k(2β) = (1/2πi) ∮ e^(β(z + 1/z)) z^(−k) dz/z            K_k(β) = Σ over x ≠ 0 of e(β(x + 1/x)/p) x^(−k)

A Kloosterman sum is Cauchy's integral formula on the gear, and the tooth number k is the power of z that is
picked out.

**For a group.** One turn round a source gives an element of the group, and its class survives a change of frame.
For SU(3) the class is three numbers of product 1. The translation of D F = J:

| D F = J | Arithmetic |
|---|---|
| a solution with F = 0 away from the sources | a representation into the group |
| one turn round a source | the class of a prime |
| its trace in a representation V | the number of that prime, a Kloosterman sum for the 3 of SU(3) |
| the places of J | the bad primes |
| J = 0 everywhere | unramified everywhere, which over the rational numbers leaves only the trivial case (Minkowski) |

A solution that its sources fix completely is called rigid, and the rigid solutions are the candidates for the
elements of the table. The smallest for SU(3) is d + (N + tE) dt/t, with a mild source at 0 and a sharp source at
∞. The mild sources with rational data have eigenvalues that are roots of 1, closed under conjugation, of product
1: {1, 1, 1}, {1, −1, −1}, {1, ω, ω²}, {1, i, −i}, {1, ζ₆, ζ₆⁻¹}. A class at 0, a class at ∞ and one simple
source at a third point give a hypergeometric equation of order 3, whose numbers per prime are products of Gauss
sums.

**Solutions with flux.** In 4D the equation D F = 0 has the first-order form F = ±F I, with I the unit 4-volume,
which needs I² = +1: over the rational numbers for Euclid's signature, and after adjoining i for Minkowski's. The
action of such a solution is a whole number k, the solutions of action k form a variety cut out by quadratic
equations in arrays, and the count by action is a series in q^k in which the coupling is the variable of a modular
form.

**The running and the gap.** K₀(x), the solution of θ² f = x² f, is −log x + (log 2 − γ) near 0 and
√(π/2x) e^(−x) far away. The coefficient of a logarithm is a residue: c(s) = (2s)² − 1/3 = 4 B₂(s + ½) for a
charge of spin s, with (2s)² from D∧D and −1/3 = 4 ζ(−1) from D·D. A gap is a sharp end at long distance, and its
value in units of the scale of the running is the constant that connects the two ends.

## Cauchy, Fourier and the Characters of a Group (22 December 2026)

Cauchy's formula is Fourier analysis on the circle, and the classes and characters of a group are the same
analysis on the group. This section holds the dictionary, the duality behind it, and the plan for the mass that
follows from it.

**The duality.** Poisson summation states that a sum over a lattice equals the sum of the Fourier transform over
the dual lattice. For θ(t) = Σ e^(−π n² t) over the whole numbers n it reads θ(1/t) = √t θ(t). By hand at t = 4:
θ(1/4) = 1 + 2 (0.4559 + 0.0432 + 0.0009) = 2.0000 and √4 θ(4) = 2 (1 + 2 e^(−4π)) = 2.0000; both are
2.000013949. The swap t → 1/t exchanges the two ends of one function. At large t the sum is 1 plus a term that
dies at the rate π, a gap. At small t it grows as the power 1/√t. The gap at one end is the first point of the
dual lattice at the other.

| Guise of the Duality | The Fourier Transform Is Taken On |
|---|---|
| hot and cold in the Ising model | the two values of a spin, Z/2 |
| the mirror s → k − s of an L-function | the whole numbers, through θ |
| the swap of the levels of SU(3), t → −8/t | a point of order 2 on the curve of the level |
| the swap t → (8 − t)/(1 + t), with the sign (−3/p) | a point of order 3, the order of the centre |

**The dictionary.**

| Cauchy | On a Group, Modulo p |
|---|---|
| a point z on the contour | the class of the element of a loop |
| the power z⁻ᵏ inside the integral | a character χ inside the sum |
| the coefficient it picks, aₖ | λ_χ = (1/\|G\|) Σ_U w(U) χ̄(U), for a wave w |
| ∮ zᵏ dz = 0 unless k = −1 | Σ_U χ(U) = 0 unless χ is trivial |
| the residue | the term of the trivial character, the mean over the group |
| a product of two series | two loops multiplied together |

The table of characters is the Fourier transform of the group. Its rows are the characters, its columns are the
classes, and there are equally many of each.

**A case by hand.** The permutations of three eigenvalues have three classes and three characters, the three that
appear in the count of one loop of SU(3).

| | identity (1) | swaps (3) | turns of three (2) |
|---|---|---|---|
| trivial | 1 | 1 | 1 |
| sign | 1 | −1 | 1 |
| the third | 2 | 0 | −1 |

Frobenius's formula counts the ways two loops multiply into a third class:

    N(C₁, C₂ → C₃) = (|C₁| |C₂| / |G|) Σ_χ χ(C₁) χ(C₂) χ̄(C₃) / χ(1)

For two swaps and a given turn of three it gives (3 · 3 / 6)(1 + 1 + 0) = 3, and the three products (12)(13),
(13)(23) and (23)(12) are that turn. The multiplication of loops is a sum on the side of the classes and a plain
product, term by term, on the side of the characters.

**Where the pieces of the problem sit.**

| Piece | Side | Statement |
|---|---|---|
| the residue | characters | the term of the trivial character; a sum over the whole group removes every other |
| the mass | characters | a wave carried by χ passes one loop with the factor λ_χ/λ₀ and dies at the rate m_χ = −log \|λ_χ/λ₀\| |
| the running | classes | the wave gathers at the identity as the coupling weakens, and the rate falls to the Casimir number of χ times g² |
| the centre | both | a centre element multiplies χ by a cube root of 1, the charge of χ; the sum over the centre keeps the characters of charge 0 |

By hand for SU(2), with the wave e^(β tr U) and β = 1/g²: the factor is I₂(2β)/I₁(2β) for the character of
dimension 2 and I₃(2β)/I₁(2β) for dimension 3. At β = 20 the rates are 0.03797 and 0.10123, against the Casimir
numbers over β, 0.0375 and 0.1. Their ratio is 2.666, and the ratio of the Casimir numbers is 8/3.

**What t is.** In Cauchy's formula a function is a series Σ aₖ zᵏ, and z⁻ᵏ inside the integral picks aₖ. The sum
of the derivative has the same form:

    Kl(t) = Σ over x₁ ⋯ xₙ = t of e((x₁ + … + xₙ)/p) = (1/(p − 1)) Σ_a g(a)ⁿ χ_a(t)⁻¹

| Cauchy | The Sum of the Derivative |
|---|---|
| the point z | t |
| the power k | the tooth number a of the character χ_a |
| the coefficient aₖ | the Gauss sum g(a)ⁿ |

Concretely t is the n-th power of the strength β of the wave. For a loop of SU(3) with eigenvalues x y z = 1, the
substitution x′ = βx turns Σ e(β (x + y + z)/p) into the sum of e((x′ + y′ + z′)/p) over x′ y′ z′ = β³. The
variable t is not a length and not an energy.

**What t does to the masses.** A stretch has eigenvalues e^m, and m is its mass. Over the real numbers the wave
summed over the stretches of SU(2) is ∫ e^(−β (e^m + e^(−m))) dm = 2 K₀(2β). A stretch passes when
2β cosh m < 1, which is |m| < log(1/β), a range of length 2 log(1/β), and the sum is 2 log(1/β) − 2γ for a weak
wave: 17.26625 against 17.26625 at β = 10⁻⁴. For SU(3) the stretches that pass fill the triangle m₁ < L,
m₂ < L, −m₁ − m₂ < L with L = log(1/β), of area 9L²/2 = (log t)²/2, and the sum is A²/2 + π²/4 with
A = log t + 3γ: 791.10343 against 791.10343 at β = 10⁻⁶.

| End of the Line of t | The Wave | What the Sum Holds |
|---|---|---|
| t → 0 | weak | the volume of the masses that pass: a polynomial in log t, with γ and ζ(2) at its edge |
| t → ∞ | strong | only the stretches near m = 0 pass; the exponents n ζʲ t^(1/n) = β tr(ζʲ · 1) are the wave at the identity and at the elements of the centre |

The logarithm at the mild end counts masses, and the strength of the wave sets the heaviest mass that passes,
L = (1/n) log(1/t).

**The terms.**

| Term | Definition | For SU(3), with eigenvalues x y z = 1 |
|---|---|---|
| class | the set of all a b a⁻¹ for one element b; it is labelled by the characteristic equation | x³ − a x² + b x − 1 = 0: a is the trace, b the trace of the inverse, and the last coefficient, the determinant, is 1 |
| representation | a way of letting each element act on a space of dimension d, with products going to products | the three, the eight, … |
| character | the trace of that action, the sum of its eigenvalues; a function of the class, with χ(1) = d | x + y + z for the three; (x + y + z)(1/x + 1/y + 1/z) − 1 for the eight |
| charge | the cube root of 1 by which a centre element multiplies a character | 1 for the three (3ω at ω), 0 for the eight (8 at ω) |
| wave | the phase w(U) = e(β trace(U)/p) attached to an element; β is its strength | e(β (x + y + z)/p) |
| a wave summed over a set | Σ w(U) over the set, the stand-in for Cauchy's integral; what survives the cancelling is the leftover | over the group, over the stretches, or over the closed words |

The labels a and b of a class are themselves characters, of the three and of its mirror, and every other
character is a formula in them. Where eigenvalues coincide one equation holds several classes: (x − 1)³ = 0 holds
the identity and elements that are not the identity.

By hand for SU(2) modulo 7 with β = 1: the stretches x = 1, …, 6 have x + 1/x = 2, 6, 1, 6, 1, 5, and the wave
summed over them is 2 cos(4π/7) + 4 cos(2π/7) = 2.049. Summed over the whole group, 336 elements, it is
14.342 = 7 × 2.049.

**Kloosterman and Gamma.**

| | Modulo p | Over the Real Numbers |
|---|---|---|
| the wave on one number | e(x/p) | e^(−x) |
| the wave with a character inside, summed | the Gauss sum g(χ) = Σ χ(x) e(x/p) | Γ(s) = ∫ xˢ e^(−x) dx/x |
| the wave summed over the stretches of SU(2) | the Kloosterman sum Σ e((x + t/x)/p) | 2 K₀(2√t) = ∫ e^(−(x + t/x)) dx/x |
| the same for SU(3) | Σ over x y z = t of e((x + y + z)/p) | the solution of θ³ f = t f |

**Poisson summation for the subgroup with product 1.** The formula that builds the Kloosterman sum from Gauss
sums is Poisson summation. The group is the pairs (x₁, x₂) of nonzero numbers modulo p, the subgroup is
x₁ x₂ = 1, shifted to x₁ x₂ = t, the function is the wave e((x₁ + x₂)/p), and its transform is g(χ₁) g(χ₂). The
dual sum runs over the pairs of characters that equal 1 on the subgroup, which is χ₁ = χ₂, and this is why the
Gauss sum appears squared, and cubed for SU(3):

    Σ over x of e((x + t/x)/p)  =  (1/(p − 1)) Σ_χ g(χ)² χ̄(t)          2 K₀(2√t) = (1/2πi) ∫ Γ(s)² t⁻ˢ ds

The left side is a sum over the eigenvalues, the masses; the right side is a sum over the characters. By hand at
p = 3: the trivial character has g = −1 and the sign has g = i√3, g² = −3. At t = 1 both sides are −1:
e(2/3) + e(1/3) and ½ (1 − 3). At t = 2 both are 2: 1 + 1 and ½ (1 + 3).

**Cauchy's zero and the closed word (the user's guess, 22 December 2026).** The user: residues are related but are
not quite the object; in the complex plane the closed integral is zero, and in SU(3) it is not. In the calculus,
Cauchy's zero is ∂∧∂ = 0: two derivatives commute. With a gauge field D∧D = F, which is not zero. For the photon
F is a number, and two such integrals add. For SU(3) F is an element of the group. With no integral, the simplest
closed word of a group is a b a⁻¹ b⁻¹: it is the identity for every a and b in a commuting group and almost never
in SU(3). Frobenius's formula counts the pairs (a, b) whose closed word is a given element c:

    N(c) = |G| Σ_χ χ(c)/χ(1)

By hand for the permutations of three eigenvalues, 36 pairs: 6 (1 + 1 + 1) = 18 for the identity, 6 (1 + 1 − ½) = 9
for each turn of three, and 6 (1 − 1 + 0) = 0 for a swap; 18 + 9 + 9 = 36 (counted directly as well). For SU(3)
modulo p about one pair in p⁶ gives the identity. The part of the derivative that makes Cauchy's zero fail, D∧D,
is the part that gives the 4 in the residue 11/3 = 4 − 1/3 of the running.

**The aim: the solutions of D F = 0 have a mass (the user, 22 December 2026).** The mass gap states that the
gluon field has a finite step Δ above the vacuum. The user's form of it: apply the inverse of the geometric
covariant derivative to the vacuum, D⁻¹(0), which is the set of all solutions of D F = 0, and the only solution
that works has a mass. Δ here is the gap, not the delta function.

The derivative on one line shows the statement in a case that is checked by hand. A solution works when the loop
round t = 0 returns it unchanged.

| Derivative | Equation of a Solution | The Solutions Unchanged by the Loop | At the Far End |
|---|---|---|---|
| d + N dt/t, without the step that closes the ring | θⁿ f = 0 | the constant; the others are powers of log t | no rate: no mass |
| d + (N + tE) dt/t | θⁿ f = t f | f = Σ tᵏ/k!ⁿ, alone; the others carry log t | exp(n t^(1/n)): the rate n |

For n = 2 the solution is Σ tᵏ/k!² = I₀(2√t), which is 2815.72 at t = 25, and log f divided by √t is 1.59 there
and 1.86 at t = 400, rising to 2. For n = 3, log f divided by t^(1/3) is 2.53 at t = 1000 and 2.81 at t = 27000,
rising to 3. With the closing step E in the derivative, the one solution that the loop leaves unchanged has a
rate, and without it the one such solution is the constant. The task is this statement for the full derivative
of SU(3), with the rate as the gap.

**A related form (not the user's statement).** On a group the delta function at the identity is the sum of all
the characters with their dimensions, δ(U) = (1/|G|) Σ_χ χ(1) χ(U): (1 + 1 + 4)/6 = 1 at the identity of the
permutations of three, (1 − 1 + 0)/6 = 0 at a swap, (1 + 1 − 2)/6 = 0 at a turn of three. An operator D built
from the group is a number λ_χ on each character, so D F = 0 has a solution in the character χ exactly where
λ_χ = 0, and these are the places where (E − D)⁻¹ has its poles, with residues the projectors of the characters.
A first version of this passage read the user's Δ as the delta function, which was a misreading.

**Withdrawn.** Two wordings of this passage were given on 22 December 2026 and taken back the same day. The first
used the size of a loop and a loop made of smaller loops, the block-and-rescale picture of lattice physics, which
is imported. The second read t as exp(−8π²/g²) and asked for a variety with 11 in place of 3; that mixed two
variables, since t here is βⁿ.

**The next step (user, end of 22 December 2026).** The line of t as the frame was set aside as imported; the
passages on t above stand as a worked case on one line. The next step starts from the inverse of the geometric
covariant derivative applied to the vacuum, with these ingredients: character and cocharacter, Cauchy, the
geometric covariant derivative, Kloosterman sums, Poisson summation, and L-functions and their values as clues.

**A plan proposed on 22 December 2026 and not adopted.**

| Step | Content | Test |
|---|---|---|
| 1 | The factor λ_χ/λ₀ of one loop of SU(3), written as a sum over characters and as a sum over windings, over the real numbers and modulo p | the weak-coupling end gives the Casimir numbers 4/3 and 3 |
| 2 | The wave summed over the closed word a b a⁻¹ b⁻¹ for SU(2) and SU(3) modulo p, character by character | Frobenius's formula at β = 0; the commuting case gives the plain sum |
| 3 | The solutions of D F = 0 that the loop leaves unchanged, for a derivative of SU(3) with the part D∧D in it, and their rate | the two cases on one line above; the triangle of masses at the weak end |
| 4 | The place of the running in this frame: which sum has 11/3 as the coefficient of its logarithm | 11/3 = 4 − 1/3, with the 4 from D∧D |

## The Closed Word and the Series of the Dimensions (22 December 2026)

This section starts from the inverse of the geometric covariant derivative applied to the vacuum, with the
ingredients the user named. The user judged the direction to be the right one on the same day. The script is
`experiments/mesh_lfunction/closed_word_series.py`.

**D⁻¹(0) is the list of the characters of the group.** With the step taken in the group itself, D f = 0 reads
f(gx) = ρ(g) f(x): a step by g acts on f through the connection ρ. For x d/dx − k this is Euler's relation
f(gx) = gᵏ f(x). The solution is ρ itself, its trace is the character, and the vacuum is the trivial character,
f = 1.

| | Photon | SU(3) |
|---|---|---|
| the group | the gear: the nonzero numbers modulo p | arrays with eigenvalues x y z = 1 |
| D⁻¹(0) | xᵏ, one for each charge k, all of dimension 1 | the three, its mirror, the six, the eight, …; dimension 1 occurs only for the vacuum |
| the field's own character | k = 0, since g x g⁻¹ = x | the eight |
| the closed word a b a⁻¹ b⁻¹ | 1 for every a and b | almost never 1 |

By hand for the photon at p = 7 and k = 2: the solution is x² = 1, 4, 2, 2, 4, 1 for x = 1, …, 6, and
f(3x) = 3² f(x) = 2 f(x) holds, since f(6) = 1 and 2 f(2) = 8 = 1. The closed word of a = 3 and b = 5 is
3 · 5 · 5 · 3 = 225 = 1, because 1/3 = 5 and 1/5 = 3. Cauchy's zero holds on every solution.

By hand for SU(3): a swaps the first two eigenvalues and b swaps the first and the third, each with the sign −1
so that the determinant is 1. Their closed word is a turn of three, and the four signs cancel. Its trace is 0 in
the three, against 3 for the identity, and −1 in the eight, against 8.

**Each closed word divides a solution of dimension d by d².** Frobenius's formula gives the mean of a character χ
over h closed words multiplied together as χ(1)^(1 − 2h).

| Solution | d | One Closed Word | Two Multiplied | Rate per Closed Word |
|---|---|---|---|---|
| every solution of the photon | 1 | 1 | 1 | 0 |
| the vacuum of SU(3) | 1 | 1 | 1 | 0 |
| the three | 3 | 0.3341(4), against 1/3 | 0.0372(4), against 1/27 | log 9 |
| the eight, the field's own | 8 | 0.1244(6), against 1/8 | 0.0020(5), against 1/512 | log 64 |

The measured columns are means over 4,000,000 random pairs of SU(3). In the sense of mass used in this search, a
wave that does not pass, the vacuum passes and every other solution of SU(3) dies at the rate 2 log d. The step
above the vacuum is finite because no dimension lies between 1 and 3, and every solution of the photon has the
rate 0. These sums give every element of the group equal weight, so the rate is a statement in whole numbers and
is not yet the gap in the units of a laboratory.

By hand on the permutations of three, for the character of dimension 2: one closed word is the identity for 18
of the 36 pairs and each turn of three for 9, and the mean of the character is 2 · ½ − ¼ − ¼ = ½. Two closed
words multiplied give the identity with weight ¼ + 1/16 + 1/16 = 3/8 and each turn with 5/16, and the mean is
6/8 − 5/8 = 1/8 = ½ · ¼ (162 of 1296 by direct count).

**What "works" means** in the user's statement of the aim is the user's to say. One reading that these objects
allow is that a solution works when the closed word leaves it unchanged; it has not been adopted.

**The number of closed words is the variable s of a series over D⁻¹(0).** The count of h closed words that
multiply to the identity, divided by |G|^(2h − 1), is

    Z(s) = Σ over the solutions χ of χ(1)^(−s),        s = 2h − 2

Frobenius's formula gives the series at s = 0, 2, 4, …; its reading at other s is a choice made here.

| Group | Dimensions | Z(s) | Two Closed Words, s = 2 |
|---|---|---|---|
| photon | 1, 1, 1, … | the number of charges, for every s | no dependence on s |
| permutations of three | 1, 1, 2 | 2 + 2^(−s) | 9/4 = 486/216 |
| SU(2) | 1, 2, 3, … | ζ(s), Riemann's | π²/6 |
| SU(3) | 1, 3, 3, 6, 6, 8, … | Σ over a, b ≥ 1 of (ab(a + b)/2)^(−s) | 1.3564574160 = 4π⁶/2835 |

The series is known as Witten's series of a group (1991), where it counts the solutions without flux on a
surface; it is used here as a reference.

**The clue for the running.** The −1/3 of 11/3 = 4 − 1/3 is 4 ζ(−1), the series of SU(2) at s = −1. The mirror of
ζ, which is Poisson summation, ties it to two closed words: 4 ζ(−1) = −2 ζ(2)/π² = −1/3.

**Poisson for the closed word of SU(2).** With a class inside, the sum over the characters is a polynomial in the
angle θ of the class, whose eigenvalues are e^(±iθ):

    Σ_d χ_d(θ)/d  =  (1/sin θ) Σ_d sin(dθ)/d  =  (π − θ)/(2 sin θ)

The left side is a sum over the characters and the right side is a function of the class. By hand at θ = π/2,
the class with eigenvalues ±i, it is Leibniz's series 1 − 1/3 + 1/5 − ⋯ = π/4. The closed word of SU(2) therefore
lands at the angle θ with the density (π − θ) sin θ/π. Over 2,000,000 random pairs the mean angle is 1.2733(4)
against 4/π = 1.2732, where an element drawn evenly has π/2, and the eight bins of θ agree within two errors
(8 of 8).

**The series of SU(3) below s = 0 (step 1 of the plan of that day).** The factor (a + b)^(−s) is split by a
contour integral, and the contour is moved across its poles, which is Cauchy's formula:

    Σ (ab(a + b))^(−s)  =  Γ(2s − 1) Γ(1 − s)/Γ(s) · ζ(3s − 1)  +  Σ_k C(−s, k) ζ(s − k) ζ(2s + k)  +  a remainder with the factor 1/Γ(s)

The formula returns 4 ζ(3) at s = 1, 4π⁶/2835 at s = 2 and the direct sum at s = 3, to 8, 16 and 12 digits
(3 of 3 checks).

| s | SU(2): ζ(s) | SU(3): Z(s) |
|---|---|---|
| 0 | −1/2 | 1/3 (10 digits) |
| −1 | −1/12 | 0 (below 10⁻¹⁴) |
| −2 | 0 | 0 (below 10⁻¹⁵) |
| −3 | 1/120 | 0 (below 10⁻¹⁸) |

By hand at s = 0: the plain product ζ(0)² = 1/4, and two terms from the poles, each −½ ζ(−1) = 1/24, give
1/4 + 1/24 + 1/24 = 1/3. At s = −1 every term holds ζ(−2) or ζ(−4), which are zero. The poles of the series of
SU(3) are at s = 2/3, with residue 2.80436 = 2^(2/3) Γ(1/3)³/(2π√3), at s = 1/2, with residue
−2.06525 = √2 ζ(1/2), and at s = −1/2 and −3/2, with residues −0.00075 and −0.000022.

The target of the step was that the 4 and the 3 of the running of SU(3) appear at s = −1. They do not: the
series of SU(3) is zero there. The target mixed two groups. The number 11/3 = 4 − 1/3 belongs to the spin of the
field, whose group is SU(2), where the series gives −1/12, and the colour group enters the running as the factor
3 of the eight. The series of the colour group holds whole-number facts: 1/3 at s = 0, zero at every negative
whole s that was computed, and a pole at 2/3.

**Next targets.**

| Target | Content | Test |
|---|---|---|
| the weight inside each closed word | the derivative's own weight e(trace/p) on each closed word, character by character; the factor 3 of the eight is a number of the second order in the weight and cannot come from equal weights | with the weight removed it returns 1/d² |
| the series modulo p | Z(s) for the groups modulo p, where the dimensions are polynomials in p, assembled over the primes | the count of the classes at s = 0; the L-function it builds |
| the closed word of SU(3) by class | the sum over the characters with a class inside, as a polynomial in the two angles of the class | SU(2) returns (π − θ)/(2 sin θ) |

The user agreed on the same day that the weight inside each closed word is the next step.

**Whether the characters fix the solutions (user's question, 22 December 2026).** The script is
`experiments/mesh_lfunction/solutions_by_character.py`. The character fixes the block of d² solutions that
belong to it, through the sum (P_χ f)(x) = χ(1)/|G| Σ_g χ(g) f(g⁻¹x), and it does not fix the function inside the
block: ρ and h ρ h⁻¹ have the same character, and that freedom is the choice of gauge.

| Group | Functions | Blocks, One per Character | Test |
|---|---|---|---|
| permutations of three | 6 | 1 + 1 + 4 | by hand |
| the 168 arrays modulo 2, inside SU(3) | 168 | 1 + 9 + 9 + 36 + 49 + 64 | 6 of 6 projectors |
| SU(3) | g₁₁g₂₂ | (g₁₁g₂₂ + g₁₂g₂₁)/2 in the six, (g₁₁g₂₂ − g₁₂g₂₁)/2 in the mirror three | 12 of 12 within 1.2 errors |

Every count that does not depend on the gauge is then a sum over the characters. On the group of 168 the number
of pairs with a b a⁻¹ b⁻¹ equal to a turn of seven is 168 (1 − 1/6 − 1/6 − 1/6 + 0 + 1/8) = 105, as counted over
all 28,224 pairs (6 of 6 classes). On SU(3) the same sum at a class is a cubic polynomial in the angles of the
class and the sum of two residues at the origin, whose denominator holds the three factors of the dimension
and the factors e^z − 1, with zeros at the characters. For SU(2) at the turn of four the residue is −1/4 and
the sum is Leibniz's π/4. A class of finite order N is a cocharacter t ↦ (tᵐ, tⁿ, t^(−m−n)) read at a number of
order N, and there the sum is a Dirichlet L-value: (4/3) L(3, χ₋₃) at the turn of three, 2 L(3, χ₋₄) at (1, i, −i)
and (1/2) L(3, χ₋₇) at the turn of seven. The formulas and checks are in `NOTES.md`.

**The weight inside the closed word (22 December 2026).** The script is
`experiments/mesh_lfunction/closed_word_weight.py`, on the arrays of two and of three rows modulo p. With the
weight e(β trace/p) on the closed word the factor 1/d² is replaced by factors of one size for every character,
and the vacuum's factor has a term that no other character has, with the phase of the wave at the identity.

| Group | The Vacuum's Factor Times \|G\| | Tested | Mean Square, Vacuum Against the Others |
|---|---|---|---|
| SU(2) | p K(β) + 3 p (β/p) g e(2β/p) − p e(2β/p) | 182 of 182 waves, ten primes | 9.83 against 1 at p = 37, tending to 1 + 3² |
| SU(3) | τ₀ + p³(p − 1) e(β/p) K(β) + p³(1 + c p) e(3β/p), c = 8 where p = 1 modulo 3 and 0 elsewhere | 36 of 36 levels, p = 5, 7, 11, 13 | 70.2 against 0.15 to 3.4 at p = 7 |

K is the Kloosterman sum of SU(2), g the Gauss sum of the square character, and τ₀ the wave summed over the
group. The whole numbers 3 and 8 are the numbers of directions of the two groups, and 8 is also the number of
classes that SU(3) modulo p gains where it has its centre. At p = 7 no character exceeds the vacuum (0 of 378
cases); at p = 5, where the centre is absent, 42 of 116 do. The sizes are pure numbers and carry no scale. The
tables are in `NOTES.md`.

## An Idea: The Ladder of Closed Words (22 December 2026)

This section records an idea. It has not been adopted as the plan. The user judged on the same day that it
drifts back to mesh and loop thinking; the frame of this thread is Langlands, characters, Frobenius and field
extensions.

The entries of the table so far are of two kinds. In the nets the steps commute, every character has dimension
1, the characters are the step factors X and Y, and the source is the energy, as in X + 1/X + Y + 1/Y = E. For
SU(3) the group was studied alone, without steps. A physical system has steps that carry a group, and its
characters have not been found. The idea is to reach SU(3) by a ladder, with the closed word of two steps as the
rung.

| Rung | The Closed Word of Two Steps | Characters | State |
|---|---|---|---|
| 1 | always 1 | the step factors, of dimension 1 | the nets of the knowledge base |
| 2 | a fixed number c | dimension 1 where c acts as 1, and dimension N where c has order N | one check, below |
| 3 | an element of SU(2) | open | |
| 4 | an element of SU(3) | open | |

Rung 2 is the photon in a constant field. It is the smallest system with a closed word that is not 1, and its
gap is exact. In the character of dimension N the step a is the clock, b is the shift, and the top level of
a + 1/a + b + 1/b stops short of the value 4 that it has in a character of dimension 1. The script is
`experiments/mesh_lfunction/two_step_closed_word.py`.

| N | Shortfall of the Top Level | φ − φ²/8, with φ = 2π/N the Angle of c |
|---|---|---|
| 3 | 1.26795 | 1.54608 |
| 7 | 0.79670 | 0.79689 |
| 23 | 0.26395 | 0.26385 |
| 101 | 0.06173 | 0.06173 |

By hand at N = 3 the levels are the roots of E³ − 6E − 4, which are −2 and 1 ± √3, so the top level is 2.732.
The expression φ − φ²/8 is the lowest level of the scalar in a uniform gear found in `su3_stencil.py`.

On this rung the dimension of a character says whether a frame is obstructed, and the angle of the closed word
says by how much: the gap is the angle. The full entry for rung 2 would hold its characters, its source, its
L-function and this rule. Rungs 3 and 4 then ask what replaces the angle when the closed word is an element of a
group. The guess is the angles of its class, which are the coordinates on the side of the cocharacters. Rung 2
is known physics and would serve as the calibration; the new work begins at rung 3.

## The Volume Element as a Field Extension (22 December 2026)

The user's question: Cauchy's formula and the derivative depend on a volume element, the unit I with I² = −1;
does it change with a gauge field? A first answer used closed circuits, planes and their duals, and the user
judged it imported. The answer in the frame of this thread follows. The script is
`experiments/mesh_lfunction/frobenius_on_roots.py`.

**I is a field extension.** I² = −1 says that I is a root of x² + 1. Whether the root is a number modulo p depends
on the prime, and Frobenius, x → xᵖ, is what moves it: Iᵖ = χ₋₄(p) I.

| p | Iᵖ | I Modulo p |
|---|---|---|
| 3 | −I | not a number modulo 3; it lies in the field of 9 numbers |
| 5 | I | 2, since 2² = 4 = −1 |
| 7 | −I | not a number modulo 7 |
| 13 | I | 5, since 5² = 25 = −1 |

The record of the sign over all the primes is the character χ₋₄, and its L-function is L(s, χ₋₄). In this frame
I does change, and Frobenius is what changes it.

**A group brings roots of its own**, through the eigenvalues of its classes.

| Root | Equation | Frobenius Gives | Where It Appeared | Roots Modulo p Against the Character |
|---|---|---|---|---|
| I | x² + 1 | χ₋₄(p) | SU(2), the class (i, −i): the series is L(s, χ₋₄) | 23 of 23 primes from 5 to 97 |
| ω, the centre of SU(3) | x² + x + 1 | χ₋₃(p) | the turn of three: (4/3) L(3, χ₋₃) | 23 of 23 |
| (−1 + √−7)/2, the trace of the turn of seven | x² + x + 2 | χ₋₇(p) | the turn of seven: (1/2) L(3, χ₋₇) | 22 of 22 |

For SU(3) the root ω has the part that I has for the plain derivative.

**Two results of the same day read this way.** The term with 8 in the vacuum's factor of SU(3) is present at
p = 7 and 13 and absent at p = 5 and 11: it is present where Frobenius fixes ω (ω⁷ = ω, and ω⁵ = ω²). The term
with 3 in the vacuum's factor of SU(2) carries the Gauss sum g of the square character, and g² = χ₋₄(p) p
(23 of 23 primes), so g holds I at the primes where I is not a number modulo p. By hand at p = 3:
g = e(1/3) − e(2/3) = I√3 and g² = −3.

**The reading, offered once.** The part that the volume element has in Cauchy's formula is taken here by the
root that the group brings and by its Gauss sum, and Frobenius acting on that root is the character of the
L-function. In Langlands' form, the entry of a system is this: at each prime the system leaves a class in its
group, and each character of the group applied to those classes gives one L-function.

**Open.** Whether the whole numbers 3 and 8 of the vacuum's factor are numbers of this kind (counts of roots
that Frobenius fixes); the root that SU(4) brings is I itself, at the primes that are 1 modulo 4.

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

## The Forms Under Test and the Directions of the README up to 23 December 2026

The README carried this text until 23 December 2026, when it was shortened. It is kept here as a dated record.

A further conjecture, the author's, concerns the number fields behind the L-functions: a free field carries a small
extension of the rational numbers, and an interaction stacks further extensions on it. A crystal net carries one
field of square roots. The electron is the photon with four more square roots. A photon value q on one plane, which
is the amount by which two steps fail to commute, brings roots of 1 into the special values and enlarges the group
of the L-function. The rows of the Results on the RCSR nets, the field of the 4D mesh, the electron and the photon value bear
on it. Two tests of 20 December 2026 locate the extension. The group of the numbers per prime is the same large
group for every force tried, so the extension of a force is not there. It is in the special values: with the
electron and a free photon value counted together, the special values generate a field built in three layers, a
square root, a cube root and a square root, where the free systems have one layer of square roots.

The working form of this conjecture is a tower. The Galois group of a system is as large as the symmetries of its
equation allow. The spin of the electron gives four square roots. The centre of the force group gives a layer of
roots of 1: every order for U(1), cube roots for SU(3). The rest of the force group fixes the number of loop
variables, and the group on them is a full symmetric group for the special values and a full symplectic group for
the numbers per prime. The predicted towers for QED, the electroweak theory and QCD, and what would refute them,
are in [docs/SEARCH.md](SEARCH.md).

For a system with a force the steps do not commute, T_μ T_ν = F_μν T_ν T_μ, and the count needs a new form. The
form under test is the gear form: the photon is a gear on every face, a gear with N teeth is an N-th root of 1,
and a cell of N sites is the steps written as arrays of N rows. The problem unrolls into ordinary polynomials over
a tower of fields, one layer for each rung ℓ, ℓ², ℓ³ of teeth. The conjecture is that this ladder is of the kind
Iwasawa studied and that one object governs every rung. The predicted ladders and what would refute them are in
[docs/SEARCH.md](SEARCH.md).

A second form under test is the count by action. The square of the mesh derivative has two parts,
D² = D·D + D∧D. The inner part is the hopping, which gives the equation of the free mesh. The outer part is the
flux F on a face, the amount by which two steps fail to commute. The weight of a face depends only on the class of
F, and the class is commuting data: its turns, x and 1/x for SU(2), and x, y and 1/(xy) for SU(3). The variety of
a field with a force therefore lies in the turns of its faces, tied where faces share an edge. The sum over one
edge is a Kloosterman sum that depends only on the class of what the edge touches. The object that is counted is
the number of fields with action s, which is a density ρ(s) over the real numbers and a count N(s) modulo p. For
one face of SU(2), with s twice the scalar part of F:

| | Real Numbers | Modulo p |
|---|---|---|
| Fields with action s | ρ(s) = √(4 − s²)/2π | N(s) = p² + p χ(s² − 4), with χ the Legendre symbol |
| Sum with a weight | ∫ ρ(s) e^(βs) ds = I₁(2β)/β | Σ N(s) e(βs/p) = p K(β), with K the Kloosterman sum |

The square root over the real numbers is the Legendre symbol modulo p, and both obey one equation in s. At p = 3
the count is 6, 9 and 9 at s = 0, 1 and −1, which are the 24 rotors. The conjecture is that the same holds for a
cell of the 4D mesh: the counts N(s) over the primes determine ρ(s), and the mean of the action at a real coupling
β is ∫ s ρ(s) e^(βs) ds divided by ∫ ρ(s) e^(βs) ds. Two faces give the curve of the square net. The first cells
with an unknown answer are those in which three faces share an edge.

A third form under test reads the derivative itself, without a mesh. A step of a mesh is T_μ = exp(D_μ), so a mesh
is a choice of lattice inside a quadratic form, and the arithmetic belongs to the form and to the group. An
L-function is a product over the primes together with one factor at the infinite prime, which is made of Gamma
functions. The conjecture is that D is the source of that factor, and that its Kloosterman sums are the same object
at a finite prime.

| At the Infinite Prime | At the Prime p |
|---|---|
| e^(−x) | e(x/p) |
| Γ(s) = ∫ x^s e^(−x) dx/x | the Gauss sum g(χ) = Σ χ(x) e(x/p) |
| Γ(s) Γ(1 − s) = π/sin πs | g(χ) g(χ̄) = χ(−1) p |
| the Bessel function, from Γ(s)² | the Kloosterman sum, from g(χ)² |
| the equation θⁿ f = t f with θ = t d/dt, from Γ(s)ⁿ | Kl_n, from g(χ)ⁿ |
| Cauchy's integral round a circle: (1/2πi) ∮ zᵏ dz/z is 1 for k = 0 and 0 otherwise | the sum of xᵏ over the nonzero x, which is −1 modulo p when p − 1 divides k and 0 otherwise |
| the signature of D² | the discriminant character and one sign at each prime |

A solution of D F = J is then read as an L-function, and J is its label. The simplest case is D = d − ½ dt/t, whose
solution is √t. The field vanishes away from t = 0, and one turn round the source multiplies √t by
exp(∮ ½ dt/t) = −1, which is Cauchy's integral of a simple pole. Modulo 7 the same solution is the row of signs
+ + − + − − at t = 1, …, 6, which states whether t is a square. Read across the primes, √5 has the sign + at 11
and 19 and − at 3, 7 and 13, and the source appears as the bad prime 5. A mild source is a simple pole, t^a, and
its twin modulo p is a character χ(t) with a tooth number. A sharp source is a pole of higher order, e^t, and its
twin is e(t/p). For a group, one turn round a source gives a class of the group. For SU(3) the class is three
numbers of product 1, and the derivative d + (N + tE) dt/t of the Results, with a mild source at 0 and a sharp
source at ∞, gives three numbers at each t whose sum is Kl₃(t). The mild sources of SU(3) with rational data are
five classes, with eigenvalues {1, 1, 1}, {1, −1, −1}, {1, ω, ω²}, {1, i, −i} and {1, ζ₆, ζ₆⁻¹}, of orders 1, 2, 3,
4 and 6. A solution that its sources fix completely is the candidate for an element of the table.

The two ends of one equation carry the running of a coupling and the mass gap. The Kloosterman equation
θ² f = x² f has the solution K₀(x), which is −log x + (log 2 − γ) near x = 0 and √(π/2x) e^(−x) far away: a
logarithm at the mild end and an exponential decay at the sharp end.

| Statement | In This Language | State |
|---|---|---|
| The coupling runs with a logarithm. | The coefficient of a logarithm is a residue, a fraction. For a charge of spin s it is c(s) = (2s)² − 1/3 = 4 B₂(s + ½), with B₂(x) = x² − x + 1/6: −1/3, 2/3 and 11/3 for spin 0, ½ and 1. The term (2s)² is the flux turning the spin, from the outer part D∧D, and −1/3 = 4 ζ(−1) is the hopping, from the inner part D·D. Asymptotic freedom is (2s)² > 1/3 for a boson. | The formula is known. The fractions measured on the 4D mesh are 1/3 for the scalar, 4/3 for the electron with its two spin states, and 22/3 for the gluons of SU(2). |
| The field has a mass gap. | The end at long distance is sharp: e^(−mr) in place of r^(−a). The mass m is the leading coefficient of a double pole, as a is the residue of a simple pole. In arithmetic the two cases are tame and wild, and the measure of wildness is a whole number, which is 1 for Kl₂ and Kl₃. | A reading. |
| The gap has a value. | One equation with a logarithm at one end and an exponential at the other has a constant that connects them, log 2 − γ for K₀. The gap in units of the scale of the running is a constant of this kind, built from γ, logarithms and values of L-functions, as F0 = γ + 4 ln 2 + 2 L(f, 2) is on the free 4D mesh. | A conjecture. The target is the equation of the gluon field in the distance and the constant between its two ends. |

The worked examples of this form are in [docs/SEARCH.md](SEARCH.md).

A fourth form, proposed by the user on 22 December 2026, reads a gauge loop as a residue. The derivative is the
limit of a boundary sum divided by the volume as the boundary shrinks, which is Cauchy's integral in the form that
Hestenes gave it. With a gauge field the sum round a loop does not vanish, and what the loop returns is an element
of the group. The proposal is that this loop reasoning is carried out on the variety of the covariant derivative
alone, with Frobenius, Kloosterman sums and characters, and that neither a mesh nor a continuum is the frame. The
user states it as a speculation to be tested by experiment. For the derivative of SU(3) above, the terms are these.

| Gauge Loop | On the Variety of the Derivative |
|---|---|
| a loop at a point | Frobenius at that point |
| its residue | a class of SU(3): three numbers of product 1 |
| the boundary sum | the Kloosterman sum, which is the trace of that class |
| the loop in a representation | the character of the class |
| Cauchy's theorem | the sum over all loops equals the numbers of Frobenius of the whole variety |
| a longer loop | a power of Frobenius, counted over the fields of p², p³, … elements |

The first five rows are established mathematics and are counted in this repository. The reading as gauge loops and
the last row are the conjecture. At p = 7 there are six points and six loops, with the traces 0.14 + 0.38i,
0.64 − 0.57i, −0.86 + 1.13i and their conjugates. Their sum is exactly −1/7, and in the representation (2,1) the
sum over all loops is a coefficient of the modular form 14.2.a.a together with powers of p.

| Statement | In This Language | State |
|---|---|---|
| Asymptotic freedom and the mass gap are connected. | For the photon the sum round a charge is the same for every loop. For SU(3) it depends on the size of the loop, which is the running, and the gap is the size at which the sum has its pole. | A speculation. Lattice simulations give the gap in units of the pole of the running as 6.28(4)[21] for SU(3), and nearly the same number for every SU(n). |
| The gap is read from the loops. | The mean of a loop over all points falls as the loop lengthens, and the rate of the fall is the gap. | A guess. For the representations counted, the leading rate is half a power of p for each step. What takes the place of the pole of the running is not identified. |

The user's further guess (22 December 2026) is that SU(3) knots up on itself in a way that the other gauge groups
do not. This has an exact form. The residue of a loop is fixed by its eigenvalues, the roots of x² − s x + 1 for
SU(2) and of x³ − a x² + b x − 1 for SU(3), and Frobenius permutes the roots. Two roots are swapped or not, which is
a sign with a rule in p modulo a fixed number. Three roots are permuted, the permutations do not commute, and the
count of the loops acquires a term that follows no such rule and is the coefficient of a modular form. The classes
where two eigenvalues coincide form a curve with three sharp points, one at each element of the centre, and a loop
round a sharp point braids the three eigenvalues in the pattern of the trefoil knot. For SU(2) the same classes are
two points and there is no knot. The sharp point at the centre is the candidate for the special pole of the mass
gap; the link to the gap is not shown.

The user's reading of mass (22 December 2026) is that a wave does not pass through the residue of a loop, and the
expectation values return to the real world through the residues at the primes. A wave through a loop is
multiplied by an eigenvalue x of the residue. For SU(2) the eigenvalue either is a number modulo p, x = gᵐ, or is
not. The first kind is a stretch: over the real numbers it is x = eᵐ, the wave dies at the rate m, and m is the
mass of the loop. The second kind is a turn: over the real numbers it is x = e^(iθ). SU(3) has a third kind, three
eigenvalues that Frobenius turns one place, and it has no counterpart over the real numbers, because a cubic with
real coefficients always has a real root. The sum of a wave over the whole group modulo p is p times the stretches
minus the turns, and it equals p times a sum over the masses m alone. These leftovers at the primes build an
L-function, and its value is a real number: six leftovers of SU(2) together give the form 6.4.a.a, whose value at
s = 2 is the constant Z0 of the 4D mesh and enters the pole of the running of SU(3). Two leftovers of SU(3)
together give the same form. The sum of a wave over the turn of three equals the sum over the stretches less 3p
times one pure wave, and for SU(2) the turn is minus the stretch with nothing between. Three and four leftovers of
SU(3) bring three further forms, 6.5.b.a, 6.6.a.a and 3.6.a.a. The gap in units of the pole is the number still to
be read in this way. A search among the values of these three forms at whole s matches the gap and the mass ratios
of the lowest states at the rate of chance, so the gap needs a candidate derived from the sum over the loops, as
the pole was derived from the running. A character of the level of the action inside the sums brings a second
field beside that of the centre: the levels t and −8/t hold the same number of loops, so with the square
character the sums vanish wherever −2 is not a square. One loop then leaves the form 32.3.d.a, and two loops leave
an L-function of degree 4 over Q(√−2), of conductor 3072, that the LMFDB does not hold. Its values do not give
the gap or the ratio of the two lowest masses.

The aim in the user's words (22 December 2026): the mass gap is a finite step Δ of the gluon field above the
vacuum, and the inverse of the geometric covariant derivative applied to the vacuum, which is the set of
solutions of D F = 0, holds only solutions with a mass. The user's guess is that the residue is related to this
and is not quite the object: Cauchy's closed integral is zero because derivatives commute, and for SU(3) it is
not zero. The user named the ingredients for the next steps.

| Ingredient | What Is in Hand |
|---|---|
| Cauchy | Cauchy's formula is Fourier analysis on the circle. A character inside a sum over a group picks a term as z⁻ᵏ does, and the term of the trivial character is the residue. |
| characters and cocharacters | The classes and the characters of a group are the two sides of its Fourier transform, and the multiplication of loops is a plain product on the side of the characters. A cocharacter t ↦ (tᵐ, tⁿ, t^(−m−n)) read at a number of order N gives a class of order N, and the closed word counted there is a Dirichlet L-value. |
| the geometric covariant derivative | D∧D = F is not zero. In a group the closed word a b a⁻¹ b⁻¹ is the identity when the group commutes, and Frobenius's formula N(c) = \|G\| Σ_χ χ(c)/χ(1) counts where it lands otherwise: 18, 9 and 9 of the 36 pairs for the permutations of three. |
| Kloosterman sums | A wave e(β trace(U)/p) summed over the stretches of a group. For SU(2) at p = 7 it is 2.049, and over the whole group, 336 elements, 7 × 2.049. |
| Poisson summation | The formula that builds a Kloosterman sum from Gauss sums: a sum over the eigenvalues with product 1 equals a sum over the characters. At p = 3 both sides are −1 at t = 1 and 2 at t = 2. |
| L-functions and their values | Clues. The pole of the running is a value of 6.4.a.a, and the sums of SU(3) bring 6.5.b.a, 6.6.a.a, 3.6.a.a and the new L-function over Q(√−2). |

[docs/SEARCH.md](SEARCH.md) holds the dictionary and the cases by hand. A reading of these sums on one
coupling line, with the running at one end and the mass at the other, was tried on the same day and set aside as
imported.

The first step from that aim: with the step taken in the group, D f = 0 reads f(gx) = ρ(g) f(x), so the inverse
of the derivative applied to the vacuum is the list of the characters of the group. For the photon they are xᵏ,
all of dimension 1, and the closed word a b a⁻¹ b⁻¹ is 1 on each: at p = 7 the closed word of 3 and 5 is
3 · 5 · 5 · 3 = 225 = 1. For SU(3) only the vacuum has dimension 1, and each closed word divides a solution of
dimension d by d².

| Solution | d | One Closed Word | Two Multiplied | Rate per Closed Word |
|---|---|---|---|---|
| every solution of the photon, and the vacuum of SU(3) | 1 | 1 | 1 | 0 |
| the three | 3 | 0.3341(4), against 1/3 | 0.0372(4), against 1/27 | log 9 |
| the eight, the field's own | 8 | 0.1244(6), against 1/8 | 0.0020(5), against 1/512 | log 64 |

The step above the vacuum is finite because no dimension lies between 1 and 3. The number of closed words is the
variable s of the series Z(s) = Σ_χ χ(1)^(−s), which is ζ(s) for SU(2) and 4π⁶/2835 for SU(3) at two closed
words. The −1/3 of the running 11/3 = 4 − 1/3 is 4 ζ(−1) = −2 ζ(2)/π² in the series of SU(2), the group of the
spin. The series of the colour group SU(3), continued in s by Cauchy's contour, is 1/3 at s = 0 and zero at
s = −1, −2 and −3, so the running of SU(3) is not read there. These sums give every element equal weight.

The characters fix the solutions up to the choice of gauge. A character of dimension d cuts out a block of d²
solutions by a sum that uses the character alone: 168 = 1 + 9 + 9 + 36 + 49 + 64 on the group of 168 elements
inside SU(3) (6 of 6), and on SU(3) the function g₁₁g₂₂ splits into a solution of the six and one of the mirror
three (12 of 12). Every count that does not depend on the gauge is then a sum over the characters. The count of
the closed word at a class of SU(3) is the sum of two residues at the origin, in a formula whose poles are the
characters, and at a class of finite order it is a Dirichlet L-value: (4/3) L(3, χ₋₃) at the turn of three,
2 L(3, χ₋₄) at (1, i, −i) and (1/2) L(3, χ₋₇) at the turn of seven.

With the derivative's own weight e(β trace/p) on the closed word, for the groups with entries modulo p, the factor
1/d² is replaced by factors of one size, and the vacuum's factor alone has a further term with the phase of the
wave at the identity. Its whole number is 3 for SU(2) (182 of 182 waves, ten primes) and 8 for SU(3) at the
primes that are 1 modulo 3 (36 of 36 levels at p = 5, 7, 11 and 13). The mean square of the vacuum's factor is
10 times that of the others for SU(2), and 70 against 0.15 to 3.4 for SU(3) at p = 7. At p = 5, where SU(3)
modulo p has no centre, the term is absent and a character exceeds the vacuum in 42 of 116 cases. These sizes are
pure numbers and carry no scale. The formulas are in [NOTES.md](../experiments/mesh_lfunction/NOTES.md).

1. Interacting QED on the 4D mesh. The action, the electron's hypersurface and the field equations are set up
   on a periodic cell, and the cell of two sites is solved. The next cases are the cell of four sites, the first
   with a face of four different edges, where the electron's equation has degree 32; the partition sum modulo p
   on the cell of two sites and its numbers per prime; and the same construction with a rotor on every edge.
2. Real crystal nets. Twenty nets of the RCSR database have been scanned, and 235 more have at most four vertices
   in the cell. The prediction that every constant has a formula failed for nets whose equation has order 4 or
   more. The next targets are a formula of a second kind for those six constants, and the 55 fields that no net
   has reached.
3. The stacked triangular net. Five of its special values belong to no L-function of the kinds found so far, which
   makes it the first candidate for a new entry of the table in three dimensions.
4. The slope formula. The next cases are the special values inside the range of the parameter, the family with
   two zeros, and the whole number in the fraction of each system.
5. Gluons and exotic regimes. The gluon surface closed on an element of the centre of SU(3), a mesh with a cone
   of curvature, and surfaces for other groups each give a new row of the table. The running of the couplings is
   measured for the electron, a charged scalar and the gluons of SU(n). The next cases are quarks as SU(3) turns
   on the rotor, the two gears of SU(2) × U(1) with a scalar on the vertices, and the variety of a gear of 2 teeth
   on the 4D mesh, which is two square nets tied by one equation.
6. Gauge fields counted with group elements modulo p. The field equation of the gluons is a polynomial identity
   in the entries of the group elements on the edges. It is counted with every edge ranging over the group modulo
   p, and the characters of that group take the place that the roots of unity have in QED. One face is counted,
   and a surface of n faces is summed exactly with Kloosterman weights: it is a combination of free meshes, the
   square, triangular and 4D meshes among them. The next cases are SU(3) on a surface; three faces round a shared
   edge, the first cell that is not a surface; the quark's weight in characters; four directions with entries
   modulo p, where the solutions that balance across planes form families with a count for each prime; the
   unitary form of SU(3) at the primes that do not split; the count by flux from the characters, whose sizes are
   polynomials in p; and the pieces of the quark and the gluon on each family. The card of a gauge field is then
   a family of solutions, with its count and its field, together with the pieces of the waves on it.
   The count by action is the method for these cells: the edges are summed out one at a time, the counts over
   the primes give the density of the action, and one integral gives the mean of a face at a real coupling.
7. A time direction. A net of three dimensions with a step of time is a mesh of four variables, where the new
   constants occur. The guess is that a crystal driven in steps shows constants that no static crystal has. A
   gluon surface is likewise a wiring diagram, and its constant can be read on a circuit.
8. Real materials. A band of a material carries the label of the net whose equation it follows. The test is
   whether materials with one label share a measured curve.
9. The derivative without a mesh. The card of a derivative is read from its signature, its group and its
   representation. The next cases are the solutions of SU(3) fixed by two mild sources, one class at 0 and one at
   ∞ among the five rational classes, compared with the hypergeometric families already counted; the derivative at
   one point of a 4D space, with a face for each bivector, in the signs of Euclid and of Minkowski; SU(3) on the
   cell of two sites; and the equation of the gluon field in the distance, with the constant between its two ends.
10. The gauge loop as a residue. The loop at a point of the variety is Frobenius, its residue is a class of the
    group, and the mass gap is sought as a statement about loops, with the gap of the simulations in units of the
    pole, 6.28(4)[21], as the number to match. The first case is the loop round a sharp point of the classes of
    SU(3), at an element of the centre: the element of a group that it returns, and its count modulo p. A second
    case is the loop with charge k under the centre of SU(n).
    The reading of mass is the stretch number m of a loop, with s = gᵐ + g⁻ᵐ modulo p in place of 2 cosh m, and
    the wave over all loops is a sum over m. The loops with no root, whose turn of three exists at every prime
    and not over the real numbers, differ from the stretches by one pure wave. The values at whole s of the
    forms 6.5.b.a, 6.6.a.a and 3.6.a.a, built from three and four leftovers of SU(3), were searched for the gap
    over the pole and the mass ratios, and the matches are at the rate of chance. A character of the level inside
    the sums of one and two loops picks a term as z⁻ᵏ does for Cauchy; the square character gives the field
    Q(√−2) and a new L-function of degree 4, and six candidates named in advance do not match the gap. The next
    cases are the characters of order 3, 4 and 6 of the level, and a character forced by the loop: the character
    of the centre on the eigenvalues. The levels of SU(3) have three swaps, which are Fourier transforms on the
    points of order 2 and 3 of the curve of the level. The inverse of the geometric covariant derivative applied
    to the vacuum is the list of the characters of the group; the closed word a b a⁻¹ b⁻¹ divides a character of
    dimension d by d², and the count of closed words is the s of the series Σ χ(1)^(−s). With the weight e(trace/p) inside the
    closed word the vacuum's factor has a term of its own, with the whole numbers 3 for SU(2) and 8 for SU(3).
    The next case is step 4 of the entry for SU(3): the rays of the labels, on each of which Frobenius gives the
    primes of SU(2) at 3s, and the rule by which the rays combine.
    Two laws of the arithmetic apply to it: the distances between the roots of λⁿ = t give
    sin(πk/n)/sin(π/n), and the Casimir of the character gives k(n − k)/(n − 1). The simulations have the same
    ratio for n = 4 to 12 and k = 2, 3, 4.

## The Conjectures on the Gauge Field of the README up to 23 December 2026, Before the Scope Was Narrowed

After an external review the conjecture of the README was kept to one chain: D, its Fourier analysis, its characters as
algebraic numbers, Frobenius and the L-function, and the rotor waves as the spectrum of the harmonic side. The rows
below stood in the README until then. They are kept here as a dated record and are outside the conjecture.

| Conjecture | Statement | Support |
|---|---|---|
| The points | The points of the field are the primes: a field is a number at every prime, and a gauge choice is one number built from primes, read at all of them. | The product of the sizes of a rational number is 1. |
| The wave | Every gluon wave is a rotor, a constant piece times an exponential in I and ω, and one number of Q(i, ω) stands behind it at every prime. | The rule for the three parts (44 of 44); the join of the two sums (365 of 365). |
| The mass | The square of the mass of a wave is D² of its state. | The gap at 3. The seven measured ratios are the test. |
| Confinement | The centre leaves a state alone exactly where its number is divisible by the vacuum's number √−3. | 8,100 of 8,100 labels. |
| Asymptotic freedom | The running and the gap come from one function. For SU(3), η(3z)⁸ has weight 4 and leading power 1/3, and 4 − 1/3 = 11/3, the coefficient of the running. | The equality holds at dimension 8 alone. |
| Gravity | The connection of gravity is a field of bivectors, so its group is the rotor group, with labels in Q(i). A boost that keeps whole numbers is a unit of a real field: (x, y) → (2x + 3y, x + 2y) keeps x² − 3y². | The sum η(4z)⁶. The graviton has no gap, which the boosts must explain. |


## The Double Root, the Double Pole and the Vacuum (23 December 2026)

This section records a discussion. Statements marked "by hand" were derived; the others are conjectures.

| Statement | Status |
|---|---|
| D²ψ = −λψ over a region gives −λ = (boundary sum of Dψ)/(volume sum of ψ). For ψ = 2 cos θ on SU(2) the ratio is −3 at every θ | by hand |
| The sum of the characters of SU(2) over n² − ν² is (π/2) sin ν(π − θ)/(sin θ sin πν): the poles are the numbers, the residues the waves | by hand |
| The class volume of SU(2) is 4π sin²θ = π(4 − t²), the discriminant of x² − t x + 1 up to sign: it vanishes at the double root | by hand |
| For one copy of SU(3) the vacuum is √−3, the label of Δ = (x − y)(y − z)(z − x). A state is β/√−3, and it has no colour when √−3 divides β. At 1, ω, ω² the square of Δ is −27 | by hand |
| The sum of 1/N(β)ˢ over Q(ω) has the residue 2π/√3 on both sides, area over cell and 6 L(1, χ₋₃) | by hand |
| With z = c g², d log(top) = (1/z² − (51/121)/z) dz. The double pole and the residue do not change when g is redefined; L is multiplied by a constant | by hand, from the known running |
| Curvature of the space of fields modulo gauge: K(a, b) = 3⟨[a, b], (−D²)⁻¹[a, b]⟩ for unit a, b with D·a = D·b = 0; 0 for the photon | known (Singer; Babelon and Viallet); checked by hand on a cone |
| gap ≥ h²/4, with h the smallest boundary over volume | theorem of Cheeger; h is not known for the field |
| D alone holds no g and no mass; g enters through [E, A] = g² | by hand |

**The picture.** The curl of a wave made with D is a number ±k that depends on A. Its zeros are double roots, k² = 0. Near
one the energy ½|b| of the other wave is a V, which holds the field with a step of g^(2/3)/ℓ, for waves of size ℓ below L. For slower
waves the jitter g²/ℓ passes the height 1/ℓ of the V. The closed group then gives steps of the order g²/ℓ. These are estimates of size.

**Open.** Whether the energy step stays above 0 as ℓ grows. It is to be asked of the energy itself, since g beyond L depends on
its definition. The pole and the residue do not fix the number m L.

## Mass as Ramification (24 December 2026)

The gap is expected for every compact simple group and not for U(1). Its cause uses nothing special to SU(3): ω, √−3 and the two
eights sort the states of SU(3) and belong to the table. What the groups share is that the commutator is not 0.

**The conjecture.** The numbers of D form an extension of the field of k². Mass is where that extension ramifies.

| | Equation of the number λ | Extension | Ramified at |
|---|---|---|---|
| Light | λ² = k² | adjoin √(k²) | k² = 0 |
| A with a commutator | λ² = k² + m² | adjoin √(k² + m²) | k² = −m² |

The gap reads: the extension made by the gluon's D is not ramified at k² = 0.

**The worked case.** D = Σ eᵢ(∂ᵢ + Aᵢ) in space, with Aᵢ = a σᵢ in SU(2). On a wave k the characteristic equation is

((λ − a)² − k²) ((λ + a)² − (k² + (2a)²)) = 0,

so m = 2a, and m = 0 exactly when the parts of A commute. At k² = −m² the mixed block is not 0 and its square is 0: d and A mix and
no rotation is left. Frobenius at p multiplies the root by the sign of k² + m² at p, and the double root is at the primes that divide
k² + m². This is proved in [lean/Ramification.lean](../lean/Ramification.lean).

**Next target.** The field A was chosen here, and the first factor, a ± |k|, is still ramified at k² = 0 and reaches the number 0 at
k² = a². The gluon makes its own A. The question is why the first extension drops out when it does.

## Stretch Only (24 December 2026)

Let D = d + A in any number of directions, with A constant and in a compact group G, and D·D = −Σ (kᵢ + Aᵢ)² on the wave
exp(i k·x) v. A real k is a turn and an imaginary k is a stretch.

| Statement | Status |
|---|---|
| Every solution of D·D = 0 has a stretch exactly when the parts Aᵢ share no eigenvector | proved |
| The stretch is then at least one m > 0, the same for all waves | proved |
| In a further direction where A is 0, the number is a stretch only, for every real wave along the field | proved |

The proofs are in [lean/Stretch.lean](../lean/Stretch.lean). The condition is stronger than G being non-abelian: the parts Aᵢ
themselves must share no direction, which takes at least two of them. For A in U(1) the direction is always shared, and there is a
wave that only turns.

**The worked case.** SU(2) with a = 1, all three parts of A present:

| | Along the field | In a further direction, at k = 0 |
|---|---|---|
| Doublet, Aᵢ = σᵢ | ±1 ± √−2 | ±√−3 |
| Adjoint, Aᵢ = Tᵢ | ±√−2 and ±1 ± √−1 | ±√−2 |

Along the field the number turns and stretches together. In the further direction the turn is gone.

**Next target.** The geometric square is D² = D·D + F, and F can cancel m²: the numbers a ± |k| of the previous section are the
case. The question is for which A the least value stays above 0 when F is kept, and for an A that varies from point to point.

## With the Curvature Kept (24 December 2026)

The geometric square is D² = D·D + F. The previous section left the question of which A keep its least value above 0. For constant
A the answer is none, in any number of directions and for any G.

| Statement | Status |
|---|---|
| In the plane, every constant A has a real wave k with Dψ = 0 | proved in [lean/Stretch.lean](../lean/Stretch.lean) (`plane_zero_wave`); 200 of 200 random A |
| The same in space | argument below; 100 of 100 random A, n = 2 to 6, and the forms of SU(2) of dimension 2 to 5 |
| The same in 4D | argument below; 60 of 60 random A, n = 2 to 4 |
| The same for a smooth periodic A that varies from point to point | argument below; 6 of 6 samples in space at the cutoff N = 2, 5 of 6 at N = 1 |

**By hand, in the plane.** D joins its two halves by z + B, with z = k₁ + i k₂ and B = A₁ + i A₂. The matrix −B has an eigenvalue
z, and its eigenvector is a wave with the number 0. The curvature is what makes the two directions into one complex number.

**In space.** At large k, D is close to Σ eᵢkᵢ, and the n solutions with positive numbers turn with the direction of k. Around the
sphere of directions they wind n times. If D were never 0, these solutions would continue to the inside of the ball, where
the winding must be 0. As n is not 0, D is 0 at some real k. In other dimensions the winding is that of Σ eᵢkᵢ on its sphere (Bott).

**For A that varies.** The family index of D over all k has the top term n, the number of components, whatever A is (Atiyah and Singer).
A family with no zero has index 0. The method of an index that forbids a gap for every A is that of Vafa and Witten (1984).

**What follows.** D·D alone has a least value above 0 at 100 of the same 100 fields in space, so F removes the m² each time. In a
further direction where A is 0, w² = −λ², so the number w is a stretch only or 0, and 0 is reached. A mass for D cannot come from one field A,
constant or periodic.

## Which Commutators Move the Ramified Point (24 December 2026)

D with the curvature kept is read on waves of one pure grade, where |Da|² = |D∧a|² + |D·a|². On scalars this is D·D.

| Wave | Least value on real k is above 0 | Cases |
|---|---|---|
| Scalar | for every constant A whose parts share no eigenvector | proved; 26 of 26 fields of SU(2) with a commutator, 84 of 84 random |
| Vector, SU(2) in space | never | 28 of 28, doublet and adjoint |
| Vector, random A in space | n = 2: never; n = 3 and 4: always | 0 of 12; 24 of 24 |
| Vector, SU(3) in its own eight, in space | always | 10 of 10 |
| All grades together | never | previous section |
| The field's own waves, with the commutator counted twice | below 0 for every field with a commutator | 26 of 26 for SU(2), 84 of 84 random, 10 of 10 for SU(3) |

**By hand, the scalar of SU(2).** Rotations bring any constant A in space to Aᵢ = aᵢTᵢ with a₁ ≥ a₂ ≥ a₃ ≥ 0. For the doublet
Σ(kᵢ + Aᵢ)² = k² + (a₁² + a₂² + a₃²)/4 + Σ kᵢaᵢσᵢ, whose lower number is least along the first direction:

m² = (a₂² + a₃²)/4, at k = (a₁ ± √−(a₂² + a₃²))/2 when the number is 0.

The largest part a₁ is a turn. The two parts that do not commute with it are the stretch. For whole aᵢ the field is that of
√−(a₂² + a₃²), Frobenius flips the stretch and keeps the turn, and the odd primes of ramification divide a₂² + a₃².

**What follows.** The commutator adds m² once in the scalar part, and the curvature takes it away in proportion to the spin of the wave: for
A = T of spin j the aligned value is j(1 − 2s), which is j, 0 and −j for s = 0, 1/2 and 1. The own waves of the field have s = 1. A value
below 0 is a wave that grows, so a constant A with a commutator is not at rest.

**Next target.** The field A held fixed is ruled out as the source of the gap for the field's own waves. A has to move under its own D: the energy of a
constant A(t) is |∂A|² + |[A, A]|², where each part of A gives the others the scalar m² above.

## Gauge Is Galois, and the Residue Is the Commutator (24 December 2026)

The user's statement: D = d + A is one object read twice, gauge symmetries are the permutations of the roots on the algebraic side, and when
the group does not commute something is always left behind that looks like a residue. The roots are the solutions of Dψ = 0.

| | Boundary Side | Number Side |
|---|---|---|
| the solutions of Dψ = 0 | waves | roots of an algebraic equation over the smaller field K |
| a constant change of frame | gauge | a permutation in the Galois group |
| no curvature | the boundary sum of a face is 1 | no ramification at the point |
| the residue | the element g of G returned by the boundary | the generator of the ramification at the point |

**Statement.** X is a closed complex curve, G a finite group, and A a field in G defined away from one point p.

1. The solutions of Dψ = 0 are algebraic functions on X. When A reaches all of G they generate a Galois extension with the group G.
2. The boundary sum round p is an element g of G, and the extension is ramified at p exactly when g ≠ 1.
3. When X has two independent cycles, carrying a and b, g = a b a⁻¹ b⁻¹ up to orientation. The residue is 1 exactly when a and b commute.

| Part | Status |
|---|---|
| Galois acts on a full set of solutions by constant changes of frame, one for each permutation; any number of directions, any size of A | proved, `gauge_is_galois` in [lean/GaugeIsGalois.lean](../lean/GaugeIsGalois.lean) |
| Every finite Galois extension L of K comes from a D over K whose solutions are (1, θ, θ², …), one for each root θ, and Galois permutes them | proved, `roots_are_solutions` |
| A full set of solutions leaves dA + A∧A = 0 | proved, `flat` |
| When G commutes, the residues on a closed surface cancel, and a single one is 1 | proved, `cauchy` and `single_residue` in [lean/OneResidue.lean](../lean/OneResidue.lean) |
| G commutes exactly when no closed surface carries a single residue different from 1 | proved, `commutes_iff` |
| Over all pairs (a, b), the character χ of dimension d reads the mean 1/d in the residue | proved, `mean_residue`; the pairs with the residue 1 number \|G\| times the classes, `card_without_residue` |
| The step from the surface cut into faces to the ramification of the curve (parts 1 and 2 above) | classical, Riemann's existence theorem; not in Lean |

**By hand, the quaternions.** Let q = u⁴ + 2λu²v² + v⁴ with λ² ≠ 1, and take the curve q(u, v) = 1. The quaternions act on the doublet (u, v) by
i: (u, v) → (iu, −iv) and j: (u, v) → (v, −u), and q does not change.

| Object | Formula |
|---|---|
| what the quaternions leave fixed | s = u²v² and w = uv(u⁴ − v⁴) |
| the lower curve | w² = s (1 − 2(λ + 1)s)(1 − 2(λ − 1)s), a cubic, so it has two cycles |
| the derivative | u′ = ∂q/∂v and v′ = −∂q/∂u, which commutes with the group; u v′ − v u′ = −4 and s′ = −8w |
| D² on the doublet | ψ″ + (16λ + 48(1 − λ²)s) ψ = 0 for ψ = u and ψ = v |

The solutions of this one equation over the lower curve are the doublet, and its gauge group is the quaternions inside SU(2). The four points of the
upper curve at infinity, where q = 0, lie over the one point s = ∞, and −1 fixes each of them. The residue there is i j i⁻¹ j⁻¹ = −1. The formulas are
checked by [quaternion_curve.py](../experiments/mesh_lfunction/quaternion_curve.py), 16 of 16 identities, and are not yet in Lean.

**A related formula for the numbers of D.** For steps that generate a finite group Γ, the mean of 1/(z − hDh⁻¹) over the frames h in Γ is
Σ_χ e_χ (1/d) Σᵢ 1/(z − λᵢ), with λ₁ … λ_d the numbers of D in χ. Each number has the residue m/d, with m its multiplicity. A change of frame leaves
these λ in place; the roots that gauge permutes are the solutions, not the λ.

**Literature.** The covers of a curve with two cycles that are ramified over at most one point are known as origamis. The quaternion case is that of
Herrlich and Schmithüsen, y⁴ = x³ + Ax + B, studied over the rationals by Davis and Goins (arXiv 1805.04046). The equation for ψ has the form of
Lamé's with n = 1/2, whose finite groups are the subject of Brioschi and Halphen and of Beukers and van der Waall. The reading of these as one statement on D = d + A is the user's.

**Next target.** The quaternion case in Lean: the group, the lower curve, the one ramified point, and the doublet as the solutions of D.

## The Conductor Is 0 or at Least 2 (24 December 2026)

This section gives the condition for a gap with G, its characters and the extension alone. The setting is that of the previous section: L is the Galois
extension of K made by the solutions of Dψ = 0, with the group G, ramified at one point p, and the residue is g = a b a⁻¹ b⁻¹, where a and b generate G.

**The conductor.** In a character χ of dimension d, Dψ = 0 has d independent solutions. The boundary sum round p sends each of them to g times itself.
The conductor c(χ) is the number of independent solutions that do not come back the same.

| Solutions Near p, in a Local Variable x | After the Boundary Sum | c |
|---|---|---|
| x | x | 0 |
| √x | −√x | 1 |
| the doublet (u, v) of the quaternions | (−u, −v) | 2 |

It is the conductor of L-functions: 15 = 3 · 5 for the square net has c = 1 at the primes 3 and 5, and c = 0 at the others. The point p has the part of a prime.

**Theorem.** Let χ be irreducible. If d = 1 then c(χ) = 0, and if d ≥ 2 then c(χ) ≥ 2. The value 1 does not occur.

**Proof.** Let A and B be the matrices of a and b. As g − 1 = (ab − ba) a⁻¹b⁻¹, c is the rank of C = AB − BA. For d = 1 it is 0. If C = 0, A and B commute and keep no
subspace in common, so d = 1. Suppose that the rank is 1. Subtracting a number from A does not change C, so A may be taken with a kernel that is not 0.

- If C is 0 on the kernel of A, then ABx = BAx = 0 for x in the kernel, so A and B both keep the kernel.
- If Cx ≠ 0 for some x in the kernel, then Cx = ABx lies in the range of A. The range of C is the line of Cx, so BAy = ABy − Cy lies in the range of A for
  every y, and A and B both keep the range.

Either subspace is neither 0 nor the whole, which contradicts that χ is irreducible. The proof uses no finite group, no length and no average.

**Why it is a gap.** The element g has no smallest distance from 1 in a continuous group. The conductor is a whole number, and it goes from 0 to 2 with nothing between.
√x has c = 1 because it is ramified at two points, 0 and ∞.

**The condition on G.** The theorem holds for any G. The trivial character is separated from all the others when G satisfies any one of these, which are
equivalent for a finite G:

- the commutators generate G;
- the trivial character is the only one of dimension 1;
- L contains no extension of K with a commuting Galois group, other than K.

| G | Dimensions | Condition |
|---|---|---|
| commuting | all 1 | fails: every c is 0 |
| the quaternions | 1, 1, 1, 1, 2 | fails: three characters besides the trivial one have c = 0; they live on the unramified map P → 2P |
| A₅, the smallest finite group that satisfies it | 1, 3, 3, 4, 5 | holds: c ≥ 2 for the last four |
| SU(2), SU(3), G₂ | the trivial one, then from 2, 3 and 7 | holds: every element is a commutator |

**Continuous G.** Two elements never generate all of SU(2): the words in a, b and their inverses can be listed, and the elements of SU(2) cannot. On a circle,
the multiples of a turn by an irrational fraction miss most angles and come as close as one likes to each of them. The words of a pair in SU(2) can do the same,
and then they are dense. This is enough:

1. A subspace kept by a and b is kept by every word in them.
2. Every element of G is a limit of words. The character is continuous and a subspace of finite dimension is closed, so every element of G keeps the subspace.
3. χ is irreducible, so the subspace is 0 or the whole, and the proof above applies.

The pair has to be dense. When the residue has the eigenvalues x and 1/x, the character of SU(2) of dimension d has the eigenvalues x^(d−1), x^(d−3), …, x^(1−d), and c is
the number of those that are not 1.

| Pair in SU(2) | Its Words | Residue | c for d = 1 to 7 |
|---|---|---|---|
| i, j | the 8 quaternions | −1 | 0, 2, 0, 4, 0, 6, 0 |
| random | dense for almost every pair | not 1 or −1 | 0, 2, 2, 4, 4, 6, 6 (200 of 200 pairs) |

In the first row the character of dimension 3 is not irreducible on the quaternions: it splits into the three of dimension 1 besides the trivial one, each with c = 0
([su2_conductor.py](../experiments/mesh_lfunction/su2_conductor.py)).

**A₅.** For the dimensions 1, 3, 3, 4, 5 the conductors are 0, 2, 2, 2, 4 when the residue has order 3, and 0, 2, 2, 4, 4 when it has order 5: 2,280 of 2,280 generating
pairs ([a5_conductor.py](../experiments/mesh_lfunction/a5_conductor.py)). Galois swaps the two characters of dimension 3 through √5.

**Check by hand.** Σ d c(χ) equals 2 · genus − 2 for the upper curve. For the quaternions it is 2 · 2 = 4, and the genus of the curve u⁴ + 2λu²v² + v⁴ = 1 is 3.

| Part | Status |
|---|---|
| The theorem, for any group | proved, `gap` in [lean/Conductor.lean](../lean/Conductor.lean), with `rank_ne_one` for the rank |
| Every character except the trivial one has c ≥ 2 when the commutators generate G | proved, `gap_of_commutators` |
| The limit step, and the theorem for a continuous G with a and b whose words are dense | proved, `kept_in_the_limit` and `gap_of_dense` |
| The same with the condition on G: the products of commutators are dense in G | proved, `gap_of_commutators_of_dense` |
| Almost every pair in a compact connected group has dense words | classical (Auerbach 1934; Schreier and Ulam); not in Lean |
| The equivalent forms of the condition | proved, `commutators_generate_iff` for finite G and `no_commuting_part` for a finite Galois extension |
| Any number of cycles: c is never 1 for a residue of finite order | proved, `never_one` |
| c = 2 for the doublet of the quaternions | proved, `quaternion_doublet` |
| c is the power of p in the conductor of the L-function of χ, and the formula for the genus | classical (Artin, Hurwitz); not in Lean |

With four cycles or more, the residue is a product of commutators and can be 1 although G does not commute. The value c = 0 is then possible for d ≥ 2, and 1 is still excluded.

**Literature.** The statement on the rank of AB − BA is that of Guralnick (Linear and Multilinear Algebra 8, 1979) and Laffey (6, 1978). Its reading as a gap in the
conductor at a single ramified point is from this search.

## The Rule That Fixes the Size (24 December 2026)

The conductor counts the solutions that change and does not say how much they change. This section gives a rule under which A has a smallest size. A₁, A₂, A₃ are symmetric
matrices of dimension d, and D·D is Σ(kᵢ + Aᵢ)² on real waves k, without the curvature.

**The count does not notice the scale.** With A₁ = aT₁, A₂ = aT₂ and A₃ = 0 in the doublet of SU(2):

| a | Rank of [A₁, A₂] | m, with m² the Least Value of D·D |
|---|---|---|
| 1 | 2 | 0.5 |
| 0.1 | 2 | 0.05 |
| 0.01 | 2 | 0.005 |
| 0 | 0 | 0 |

Each A that does not commute has its own m > 0, and there is no smallest one.

**The rule.** [A₁, A₂] = iA₃, in cyclic order. When A is scaled by t, the left side grows as t² and the right side as t. For A ≠ 0 the rule holds for tA only when t² = t, so t
is 0 or 1.

**Theorem.** Let A satisfy the rule and keep no subspace besides 0 and the whole. Then the least value of D·D over all real waves is

m² = (d − 1)/2.

For every d there is one such A, up to a change of frame.

| d | Rank of [A₁, A₂] | m² |
|---|---|---|
| 1 | 0 | 0 |
| 2 | 2 | 1/2 |
| 3 | 2 | 1 |
| 4 | 4 | 3/2 |
| 5 | 4 | 2 |

Count and size are 0 together at d = 1. From d = 2 the count is at least 2 and m² at least 1/2.

**Proof.**

1. A₁ + iA₂ raises the number of A₃ by 1, and A₁ − iA₂ lowers it by 1. The numbers are finitely many, so there is a highest one, μ, and the string below it stops after a whole
   number n of steps, with n = 2μ. The string spans the space, so d = n + 1 and μ = (d − 1)/2. The matrices are fixed by n. This is where the whole numbers come from.
2. ΣAᵢ² commutes with every Aᵢ and is the number μ(μ + 1).
3. T = σ·A, the constant part of the geometric D, satisfies T² + T = ΣAᵢ² by the rule. So T is at most μ, and therefore u·A is at most μ for every unit direction u.
4. The value of D·D on a unit vector is at least |k|² − 2μ|k| + μ² + μ = (|k| − μ)² + μ. The least is μ, reached at |k| = μ on the highest vector.

**By hand for d = 2.** With Aᵢ = σᵢ/2 the sum of the squares is 3/4. The best k removes 1/4, the square of the part of A along one direction, and 1/2 is left.

**Every solution.** An A that satisfies the rule and keeps some subspace is a sum of the pieces above. If no vector is sent to 0 by all three Aᵢ, then D·D ≥ 1/2 on every real wave.
The vectors sent to 0 are the pieces with d = 1.

| Part | Status |
|---|---|
| The rank does not change with the scale, D·D scales as t², and the rule holds for t = 0 and 1 alone | proved, `rank_scale`, `DD_scale` and `rule_scale` in [lean/Size.lean](../lean/Size.lean) |
| m² = (d − 1)/2, and it is reached | proved, `size` |
| Either d = 1 and A = 0, or the rank is at least 2 and D·D ≥ 1/2 | proved, `count_and_size` |
| Every solution, with or without a kept subspace | proved, `gap_of_rule` |
| One A for each d | proved, `exists_solution` and `unique` |
| Direct minimisation | (d − 1)/2 to 9 decimals for d = 1 to 8, and 100 of 100 sums of pieces in a random frame ([size_of_rule.py](../experiments/mesh_lfunction/size_of_rule.py)) |

**Literature.** The least value is the theorem of Delbourgo and Fox (1970) that the highest vectors have the smallest total variance. For any compact group it is the pairing of the
highest weight with the sum of the positive roots, which is (d − 1)/2 for SU(2). The list of solutions is the classical one of the representations of SU(2). The joint reading of count and size as one gap
is from this search.

**Next target.** The rule is put in by hand here. It is linear in A on one side and quadratic on the other, as is the curvature dA + A∧A of D. The question is when D itself makes the two
sides balance. With the curvature kept, D² reaches 0 for a constant A, so the balance has to come with an A that varies.

## One D for One Group (24 December 2026)

Space and gauge are not two things here. There is one group W, and D is one element built from it: one e for each direction of W, and one term in which three directions meet.
The metric is the one W makes from its own double commutators [X,[Y, · ]]. For a compact simple W it is definite.

**The curvature appears with the split.** In SU(2) there is only [A₁, A₂] = iA₃. When 1 and 2 are called space and 3 is called gauge, the commutator of two space directions falls
outside space. Read on space it is the curvature of a sphere, and read on the gauge side it is the field strength on that sphere. It is one number. Another choice of G in the same W
gives another space: SU(3) leaves 4 directions outside U(2), 5 outside SO(3) and 6 outside U(1) × U(1).

**SU(2) by hand.** The three-direction term is the pseudoscalar, with the value 1/2:

D = e₁A₁ + e₂A₂ + e₃A₃ + 1/2, D² = A₁² + A₂² + A₃² + 1/4 = d²/4.

**Roots, residues and the gap are algebra.** Whenever D² = r² with r ≠ 0:

| Idea | In the algebra |
|---|---|
| Roots | r and −r, the solutions of z² = D² |
| Residues | e₊ = ½(1 + D/r) and e₋ = ½(1 − D/r). Each squares to itself, their sum is 1, their product is 0, and r → −r swaps them |
| Kernel | 1/(z − D) = e₊/(z − r) + e₋/(z + r) |
| Gap | D has an inverse, D/r² |

For SU(2) r = d/2, and the residues have dimension d + 1 and d − 1. Their difference is 2 for every d. For every solution of the rule, ‖Dψ‖² = Σ‖Aᵢψ‖² + ¼‖ψ‖², so ‖Dψ‖ ≥ ½‖ψ‖. For
three commuting directions D² = k·k, and D has an inverse only when k ≠ 0.

**Other groups.** On every character D² is one number, ΣX² + (dimension of W)/24 in W's own metric. In this metric SU(2) has d²/8. With only the directions of W outside a subgroup G, the
solutions of Dψ = 0 form a fixed number of characters of G. For SU(N) and G = U(N − 1) there are N, one for each root of the equation of degree N of a general element of W.

| W | D² for d = 1 | G | Characters of G in the solutions |
|---|---|---|---|
| SU(2) | 1/8 | U(1) | 2 |
| SU(3) | 1/3 | U(2) | 3 |
| SU(4) | 5/8 | U(3) | 4 |
| G₂ | 7/12 | SU(3) | 2 |

**Mixed signature.** Directions of space that commute with each other have length 0 in the metric of a simple W, so they need both signs. W = SO(n + 1, 1) contains n such directions, the
turns G = SO(n), and the stretch x → tx. The number ν of the stretch says how ψ answers to it. On the characters with real ν

D² = (number of G) − ν²,

and D has no inverse exactly when ν² is the number of G.

| W | G | Roots ν | Smallest |
|---|---|---|---|
| SO(2,1) | none | 0 | 0 |
| SO(3,1) | U(1), charge m | ±m | 0 |
| SO(4,1), the 5D conformal algebra | SU(2), dimension d | ±d/2 | 1/2 |
| SO(5,1) | SU(2) × SU(2), dimensions d₁ and d₂ | ν² = (d₁² + d₂²)/2 | 1 |

The smallest root is 0 when G commutes and is not 0 when it does not. The gap is then a statement about the roots of Dψ = 0.

**What kind of number.** ν is an exponent: under x → 2x the solution x^(iν) is multiplied by 2^(iν), whatever unit x is measured in. The algebra contains only its own commutators, and every number
read from it is of this kind.

| Part | Status |
|---|---|
| Roots, residues, kernel and inverse in any algebra | proved, `root`, `residue_square`, `residues_mul`, `kernel`, `invertible_iff` in [lean/OneD.lean](../lean/OneD.lean) |
| D² = ΣAᵢ² + 1/4, and d²/4 on the irreducible character of dimension d | proved, `D_square`, `D_number` |
| ‖Dψ‖ ≥ ½‖ψ‖ for every solution of the rule, in any dimension | proved, `D_norm`, `gap` |
| Residues of dimension d + 1 and d − 1 | proved, `residues` |
| Commuting directions: an inverse only for k ≠ 0 | proved, `flat_invertible_iff` |
| D² and the solutions for SU(2), SU(3), SU(4), G₂ | 12 of 12 characters, by [one_d.py](../experiments/mesh_lfunction/one_d.py) |
| D² = (number of G) − ν² | 10 of 10 cases for SO(n + 1, 1), n = 1 to 4, with explicit generators; ΣX² + (ρ, ρ) is computed and Kostant's formula gives D² |

**Literature.** The square of D is Kostant's formula for the cubic Dirac operator, and the fixed number of characters is the theorem of Gross, Kostant, Ramond and Sternberg. The numbers
on characters with real ν are those of Harish-Chandra. The reading of the smallest root as the gap is from this search.

**Next targets.** The 5D conformal case in Lean, with the roots ±d/2. Then the table of the simple W with one stretch direction, which are three infinite families and one exceptional case: G, the
roots and the smallest root for each. By hand SU(4,1) has G = U(3) and smallest root 2, for the stretch
x → tx of its six directions, under which the seventh goes as t².

## W from Words and Boundaries (24 December 2026)

W is built from G by words alone. No metric, no derivative and no choice of A enters.

**Boundary and coboundary.** There is one letter (g) for each element of G. The boundary of a pair is the word ∂(g, h) = (g)(h)(gh)⁻¹, which multiplies out to 1 in G. A word that
multiplies out to 1 is called closed, and the boundaries generate all the closed words. For A with a group element on each letter, d is A read on the boundary:

(dA)(g, h) = A(∂(g, h)) = A(g)A(h)A(gh)⁻¹.

It is 1 everywhere exactly when A is a representation. The product contains both dA and A∧A, so there is no sum d + A to split.

**W** is the group of all words with one rule: closed words commute with everything. A gauge change rescales each letter, (g) → c(g)(g), with c(g) commuting with everything. It changes the
boundaries and leaves every commutator as it was. What survives every gauge change is the closed words made of commutators, which is H₂(G), the closed words that are not boundaries.

| G | What survives in W |
|---|---|
| The powers of one element | nothing |
| Two commuting swaps | z² = 1, and (a)(b) = −(b)(a): the e's of geometric algebra |
| Two commuting elements of order 3 | z³ = 1 |
| Two commuting steps x, y | z of infinite order |
| The six permutations of 3 things | nothing |
| The 60 rotations of the icosahedron | z² = 1 |

By hand for the two swaps: z = (a)(b)(a)⁻¹(b)⁻¹ is closed, so (a)(b) = z(b)(a). The word (a)² is closed as well and commutes with (b), and moving (b) past (a) twice gives z² = 1.

**Two ways of not commuting.** One is visible in G: two swaps of three things have a commutator that moves the things. The other is hidden from G: the half-turns about x and y commute as
rotations, and their letters are the quaternions i and j with i j i⁻¹ j⁻¹ = −1. What survives is what W remembers and G forgets.

**Space is the part G sees, and W adds area.** For the steps x and y the word x y x⁻¹ y⁻¹ goes around a unit square. G returns 1, since the walk is back at its start, and W returns z. A closed path
is z to the power of the area it encloses, with sign.

| In the picture | In W |
|---|---|
| Points of flat space | the elements of G, whose steps commute |
| dx, dy | the letters x and y |
| dx dy | the hidden element z, one for each pair of directions |
| Curvature | the value A(x)A(y)A(x)⁻¹A(y)⁻¹ that A gives to z |

**Algebraic numbers and the characters of D.** In an irreducible character of finite dimension z is one number ζ, and x y x⁻¹ = ζy. If λ is a number of y, so is ζλ. The list is finite, so ζⁿ = 1,
and the numbers of y are the n roots of Tⁿ = c, which x permutes. With D = s x + t y, xⁿ = b and yⁿ = c,

Dⁿ = b sⁿ + c tⁿ.

The cross terms cancel because ζ ≠ 1. The numbers of D are the n roots of this value, and conjugation by x y⁻¹ multiplies D by ζ, so it permutes them. For n = 2 this is conjugation by dx dy, which
sends D to −D. By hand, b = c = s = t = 1 gives D² = 2, and dx dy swaps √2 and −√2. A gauge change alters b and c, which say what field is started from, and never ζ, which says how the roots extend
it. In this sense gauge is Galois: conjugation by an element of W permutes the roots of D.

**Mass comes from G.** Let D have a letter for each direction of G as well as for each direction of space. For SU(2), with e₁, e₂, e₃ anticommuting with x and y and x² = y² = 1,

D = s x + t y + Σ eₐXₐ − (i/2)e₁e₂e₃, D² = s² + t² + (d/2)².

Space gives s² + t², which is 0 for the constant function. The part of G has two pieces, the sum of the squares of its X's and a constant from its commutators. The mass is what D² keeps when the space part
is 0, and the least mass is read on the trivial character, where every X is 0 and only the constant is left.

| G | Sum of squares | Constant | Total | Least mass |
|---|---|---|---|---|
| Circle, charge q | q² | 0 | q² | 0 |
| SU(2), dimension d | (d² − 1)/4 | 1/4 | (d/2)² | 1/2 |

The two ways of not commuting have different work. The hidden one makes the cross terms cancel, so that D² is a number with the roots ±√(s² + t² + m²). The visible one, [X₁, X₂] = iX₃, gives the term
in which three directions meet. That term adds 1/4 to (d² − 1)/4 and completes the square, and it keeps the two roots apart. For every compact G the constant is Σf²/24 in terms of the commutators
f, and it is 0 only when G commutes.

| Part | Status |
|---|---|
| What survives for the powers of one element, two and three commuting swaps, two commuting elements of order 3, and the permutations of 3 things | computed from the integer boundary maps, 6 of 6 groups as stated ([words_w.py](../experiments/mesh_lfunction/words_w.py)) |
| A closed path is z to the power of its area | 1,000 of 1,000 random closed paths |
| Dⁿ = b sⁿ + c tⁿ, n different roots, permuted by x y⁻¹ | 70 of 70 random cases, n = 2 to 8 |
| D² = s² + t² + (d/2)² for SU(2), and s² + t² + q² for the circle | 35 of 35 for d = 1 to 7, and 5 of 5 |
| The part of G is never 0 for a compact G that does not commute | proved, `square`, `constant_zero_iff` and `gap` in [lean/EveryW.lean](../lean/EveryW.lean) |

**Literature.** The closed words that are not boundaries are Schur's multiplier (1904), and their description by words is Hopf's formula (1942). The value for the icosahedron is Schur's. The algebra
xⁿ = b, yⁿ = c, x y = ζ y x is the cyclic algebra of class field theory. The square of the part of G is Kostant's formula.

## The Mass Is There for Every A (24 December 2026)

**Theorem.** Let D have a letter for each direction of space and of a compact G, and let A be any function of any number of variables that acts on everything G turns, the vector and the letters of G. Then

‖Dψ‖² = ‖(space part) ψ‖² + Σ‖X_a ψ‖² + m²‖ψ‖², m² = Σf²/24,

where f are the commutators of G. So D² ≥ m² for every A, and m is 0 exactly when G commutes.

**Proof.** D = S + M, where S = Σ dxᵢ(−i∂ᵢ + Aᵢ) is the space part and M is the part of G. The letters of space anticommute with those of G, and M does not change when G turns everything, so S M + M S = 0.
Then D² = S² + M², with S² ≥ 0 and M² = ΣX² + m². The curvature of A is inside S² and nothing is asked of it.

**A acts on the letters of G.** A gauge change turns the directions of G among themselves, so A acts on their letters as well as on the vector. When A acts on the vector alone, S and M no longer anticommute and
D² can reach 0. This is the exact form in which space and G are one object.

| Part | Status |
|---|---|
| S M + M S = 0, D² = S² + M², the length of Dψ, D² ≥ m², and m = 0 exactly when G commutes | proved for any compact G, any number of variables and any A, `anti`, `square`, `norm_D`, `mass_le` and `mass_zero_iff` in [lean/AnyField.lean](../lean/AnyField.lean) |
| A a random function of x, y, z, SU(2) | D² ≥ d²/4 in 8 of 8, d = 1 and 2 ([words_w.py](../experiments/mesh_lfunction/words_w.py)) |
| Least D² found over constant A, SU(2), d = 1, 2, 3 | 1/4, 1, 9/4 with A on everything; 1/4, 0, 0 with A on the vector alone |

In Lean −i∂ᵢ and Aᵢ enter as symmetric operators that commute with the letters and with the X's. Smooth functions that vanish outside a bounded set are a space on which they have these properties.

**Given and unknown.** In this theorem A is given and ψ is the unknown. The prize problem on Yang–Mills has A as the unknown: the solutions are functions Ψ(A) on the space of all A, the operator differentiates in A, and
the question is the distance between its two lowest numbers.

**Next target.** A as the unknown, in the smallest case, A constant. The operator is −∂²/∂A² + Σ|[Aᵢ, Aⱼ]|² on functions of the matrices Aᵢ.

## The Constants as Coefficients of a Group Element (25 December 2026)

This is a line of thought in progress, and the README does not use it yet. The user's aim is a computational method: a person who studies a system names its group and its constants, and the measured expectation values
follow. The user's principle is that the best mathematics has the fewest variables that explain the different systems.

**The picture.**

```
W + constants ─► element a ─► 1/a, with Δ underneath ─► ln Δ  = L-values
                                                        slope = expectation values
```

| Ingredient | Role |
|---|---|
| W | the group of words in the letters of G. It supplies the words and the rule for multiplying them. |
| constants | the coefficients of the words. They pick one element a. |
| Δ | the plain number left underneath when a is inverted |
| ln Δ | its slope in one constant is an expectation value, and the logarithms of its factors give L-values |

**An inverse by hand.** Let X³ = 1 and a = 2 + X. Then (2 + X)(4 − 2X + X²) = 8 + X³ = 9, so 1/a = (4 − 2X + X²)/9 and Δ = 9. For a = x + yX + wX² the number is Δ = x³ + y³ + w³ − 3xyw, which has one factor for each
dimension in which G acts: x + y + w for d = 1, and s² − st + t² for d = 2, with s = x − w and t = y − w.

**The slope by hand.** The coefficient of 1 in 1/a is (x² − yw)/Δ, and this is one third of the slope of ln Δ in x. Three masses in a triangle with springs K have a = K(2 − X − X²). On d = 2 this is 3K, so Δ = (3K)² and the slope of
ln Δ in K is 2/K. Divided among three springs and multiplied by kT, it is the average squared stretch of one spring, 2kT/(3K). Three resistors R have the same element with 1/R in place of K, and the resistance between two corners is 2R/3.

**The L-function by hand.** Five equal masses in a ring have X⁵ = 1 and a = K(2 − X − 1/X), with the values K(5 ± √5)/2 in Q(√5). Frobenius sends X to Xᵖ. It keeps the two values for p = 1 and 4 modulo 5 and swaps them for p = 2 and 3, which gives
L(s, χ₅). The logarithm of the ratio of the two values is √5 L(1, χ₅), and K cancels. For graphene the average of ln|1 + x + y| over the characters is 3√3 L(2, χ₋₃)/(4π).

### Groups, Units and Coefficients

The user's guess is that placing the constants is an exercise in balancing units, with length and mass as the two units that matter. The words of a group carry no units of mass, so every term of a has to come out in the same unit, and this decides
which constant stands on which letter. Let λ be the letter for the rate of change in time.

| Letter | Unit of the Letter | Spring: Constant, Unit | Circuit: Constant |
|---|---|---|---|
| λ² | 1/time² | M, mass | L |
| λ | 1/time | b, mass/time | R |
| 1 | none | K, mass/time² | 1/C |

Every term then has the unit mass/time², and a = Mλ² + bλ + K. Time is one of the directions, so its unit is a length, and two units are left. They have different roles.

| Unit | Role |
|---|---|
| mass | a common factor of the whole element. It scales Δ and does not move its zeros. |
| length | attached to the letters. A change of the unit by c sends λ to λ/c, M to c²M and b to cb, and a stays the same. |

A change of units is itself a group that acts on the constants. What it leaves unchanged are the pure numbers, here b²/(MK), and only these can change the extension field: b²/(MK) = 0 gives Q(i), 1 gives Q(ω), 4 gives a double root, and 9 gives
Q(√5).

| Object | What It Is |
|---|---|
| group | the letters and their multiplication |
| units | a second group, the changes of scale, which acts on the letters and on the constants at once |
| coefficients | the constants on the letters, up to a change of units. What is left is the pure numbers. |

### SU(3) in Four Dimensions

G is one group with twelve letters: four translations and the eight turns X₁, …, X₈ of SU(3). The question is how many different coefficients the element a can have.

**Two coefficients.** G keeps one squared length for each part of its letters that it does not split. It does not split the four translations, and it does not split the eight turns. All four translations therefore carry one coefficient and all eight
turns carry one coefficient, μ. No other choice is left unchanged by G.

**Units.** The turns obey [X₁, X₂] = iX₃. If every letter is multiplied by c, the left side takes c² and the right side c, so c = 1: a letter that does not commute has its size fixed by its own rule and has no unit. A translation has the unit 1/length. The terms
of a balance only when **μ has the unit 1/length**, a whole power. It sets the size, as K/M does for the spring. Reading it as a mass takes one conversion that is the same for every system, ħ/c = 3.518 × 10⁻⁴³ kg·m: the mass is
μ times ħ/c.

**The square.** The letters of the translations anticommute with those of SU(3), so the cross terms cancel, and

(element)² = (part of the translations) + μ² (a² + ab + b²)/3, with whole numbers a, b ≥ 1 that label the states of SU(3).

| State | (a, b) | a² + ab + b² | Square of the SU(3) Part |
|---|---|---|---|
| dimension 1 | (1, 1) | 3 | μ² |
| dimension 3 | (2, 1) | 7 | 7μ²/3 |
| dimension 8 | (2, 2) | 12 | 4μ² |

The whole numbers 3, 7, 12, 13, 19, 21, … are norms of Q(ω) and the levels of the triangular drum, with the L-function ζ(s)L(s, χ₋₃) − ζ(2s). SU(3) fixes all of them, and μ is the one number to be supplied.

**The thirds.** The fraction is in the pure numbers and not in the unit. Since a² + ab + b² = (a − b)² + 3ab, the square is a whole number exactly when 3 divides a − b. By hand, (2, 1) gives 7/3 and (2, 2) gives 4. The states with thirds are the
ones that the centre of SU(3) multiplies by ω or ω².

**The rule for the size of A.** With A = μX the rule reads [A₁, A₂] = iμA₃, and both sides have the unit 1/length². The rule [A₁, A₂] = iA₃ of 24 December is the case μ = 1. The group fixes the ratios, and μ sets the size. The conjecture of the README that D itself
fixes the scale of A would need a reason for the value of μ.

**Against data.** The comparison of 24 December ([w-sun-data](../mining/w-sun-data/FINDINGS.md)) used masses from published simulations. The part that depends on the state, 4/3 and 3 above the state of dimension 1, is seen to a few percent in d = 4. The constant 1 of the state of
dimension 1 is not the lowest mass of the gauge field. What the lab measures at μ itself is open.

| Part | Checked |
|---|---|
| one coefficient for 8 letters, one for 4, two for all 12 | computed, [su3_element.py](../experiments/mesh_lfunction/su3_element.py) |
| the squares 1, 7/3 and 4 | computed on the states of dimension 1, 3 and 8, the same script |
| the cross terms cancel | proved in [AnyField.lean](../lean/AnyField.lean) |

### The Value of s

For a field that spreads freely from its source the potential falls as 1/r^(d−2), with d the dimension the field fills, so s = (d − 2)/2. Six of the six cards with such a field agree: s = 0, read through the slope, for the vortex lattice; ½ for rock
salt, caesium chloride, the flow past spheres and the checkerboard of charges; and 1 for rock salt in four dimensions. The charges of the checkerboard lie in d = 2, which gives Q(i), and their field fills d = 3, which gives s = ½. The repulsion of
touching ions in salt does not spread. It falls as about 1/r⁸, and its power has to be supplied.

### Status

| Statement | State |
|---|---|
| the inverse, Δ and its factors; the slope rule for three turns; the balance of units for the spring | exact, by hand |
| the slope as an expectation value | exact for linear systems in equilibrium: springs, circuits, electrons that ignore each other |
| ln Δ gives L-values | two systems: the ring of five masses and graphene |
| s = (d − 2)/2 | 6 of 6 cards with a freely spreading field |
| SU(3) in d = 4 has two coefficients, one for the translations and one, μ, with the unit 1/length, for the eight turns | exact |
| the same picture for systems that interact strongly | a guess |

### Open

1. The name W. Step 3 of the chain calls W the Cauchy formula, and the cards call W the group of words. The proposal is to keep W for the group and to write 1/a for the Cauchy formula.
2. The three cubic crystals have the same turns, the same d and three different fields. Either their full groups or their elements a differ in a way that is not yet written down.
3. Whether length and mass can both be letters of the group, so that the constants are not a separate input. For the letters of SU(3) the answer is no, since their rule fixes their size.
4. Δ when the letters of W do not commute, where a factor of degree 2 or more is left.
5. ln Δ for the other cards.
6. The value of μ, the coefficient of SU(3) in d = 4, and the measured quantity that shows it.

## The Metric, the Volume Element and the Cauchy Condition From Group Elements (25 December 2026)

This section fills in the link from (G, d) to the inverse, in the user's reading: G is the generators with their commutators, the commutators create the metric, a movement is a difference of group elements, and the volume element is the product
of such differences. No space, no points and no derivatives enter.

**The commutators create the metric.** Take a turn J and two translations with [J, P₁] = iP₂, [J, P₂] = −iP₁ and [P₁, P₂] = iκJ. The squared length of a generator is what it gives back when it acts twice on the others. P₁ returns κ on J and κ on P₂, so
the metric is 2κ(p₁² + p₂²) + 2j². The number κ has the unit 1/length² and is the curvature: positive for the sphere, 0 for flat space, negative for the saddle. The two translations have equal lengths for every κ, so the shape p₁² + p₂² remains when κ goes to 0 and only the size is lost.

**A letter is a difference (g − h).** Let g₁² = g₂² = 1, and let z be the commutator, with g₂g₁ = z g₁g₂ and z² = 1. Take h = z g, so e = ½(g − z g). Then

(g₁ − h₁)(g₂ − h₂) = g₁g₂ − h₁g₂ − g₁h₂ + h₁h₂ = 2(g₁g₂ − z g₁g₂), and I = e₁e₂ = ½(g₁g₂ − z g₁g₂).

In the other order g₂g₁ = z g₁g₂, so e₂e₁ = ½(z g₁g₂ − g₁g₂) = −I. What acts as 1 on the letters is ½(1 − z), and e₁² is equal to it. Since (g₁g₂)² = z, I² = ½(z − 1) = −1.

| Property | Comes From |
|---|---|
| length of a letter | the square of g |
| e₁e₂ = −e₂e₁ | the commutator z |
| volume element I | the product of the differences |
| I² = −1, and with it Q(i) | (g₁g₂)² = z |

| d | Group Elements | I² | I Commutes With Every Letter |
|---|---|---|---|
| 2 | 8 | −1 | no |
| 3 | 16 | −1 | yes |
| 4 | 32 | 1 | no |
| 5 | 64 | 1 | yes |

**Two choices of h.** A letter uses h = z g, and a movement uses h = 1. For translations x and y the movements are x − 1 and y − 1, and

(x − 1)(y − 1) − (y − 1)(x − 1) = xy − yx = (z − 1) yx, with z the commutator of x and y.

**The derivative.** A letter acts on f in two ways, e f = e ∧ f + e · f. The exterior part goes with x − 1 and the interior part with 1 − x⁻¹:

D f = Σ eᵢ ∧ (xᵢ − 1)f + eᵢ · (1 − xᵢ⁻¹)f.

When the translations commute, −D² = Σ|1 − xᵢ|² for perpendicular letters, which is the metric read on the differences and the operator of the crystals and the grids of resistors. For small translations D is the geometric derivative. When they do not commute, the
exterior part applied twice to a scalar f gives e₁ ∧ e₂ (z − 1) yx f: the pair of letters and the commutator of the same pair of translations appear together.

**A form that fails.** With x − 1 in both parts, D² = (x − 1)² + (y − 1)² + I (z − 1) yx. This is an exact identity, and for commuting translations it is also 0 at x = i, y = −i, where −Σ|1 − xᵢ|² is −4. It has a wave that the system does not have.

**The Cauchy condition** is D f = 0, with f a sum of group elements. For f = u + I w, read with x − 1 in both parts, it is (x − 1)u = (y − 1)w and (y − 1)u = −(x − 1)w. With M = (x − 1)² + (y − 1)² these give M u = (z − 1) yx w and M w = −(z − 1) yx u. When x and y commute, u and w
separate. When they do not, the commutator ties them together.

Everything in the two tables and the identity for D² is checked by [group_letters.py](../experiments/mesh_lfunction/group_letters.py), the letters in whole-number arithmetic for d = 1 to 5.

### Interior and Exterior Parts

For f = e₁u + e₂v, with u and v sums of group elements, the one product D f contains both parts:

D f = [(1 − x⁻¹)u + (1 − y⁻¹)v] + I [(x − 1)v − (y − 1)u].

The first bracket is the interior part and the second is the exterior part. On a scalar u the exterior part taken twice gives (x − 1)(y − 1)u − (y − 1)(x − 1)u = (z − 1) yx u, which is 0 for every u exactly when the translations commute.

### What I² = −1 Forces

**The commutator is a sign.** Let g₁² be a number. It commutes with g₂, and carrying g₂ past g₁ twice gives z², so z² = 1.

**The signs of the lengths.** Let each g square to 1 or to z, which gives e² = 1 or e² = −1. Reordering (g₁…g_d)² takes d(d − 1)/2 swaps, each with one z, and every letter that squares to z adds one more. I² = −1 exactly when the total is odd.

| d | Swaps | (Letters With e² = 1, Letters With e² = −1) |
|---|---|---|
| 2 | 1 | (2, 0), (0, 2) |
| 3 | 3 | (3, 0), (1, 2) |
| 4 | 6 | (3, 1), (1, 3) |
| 5 | 10 | (4, 1), (2, 3), (0, 5) |

In d = 4 the only choices are three letters of one sign and one of the other, the signs of spacetime. In d = 5 the first choice is that of the conformal algebra. The parity rule is known for geometric algebras; here it comes from counting the commutators.

**The size.** For perpendicular letters of squared lengths q₁, …, q_d, I² = ± q₁ ⋯ q_d. I² = −1 therefore fixes the volume of one cell and no single length. When G does not split the directions, all lengths are equal and the length is fixed too. This is the size that flat space
leaves open, and setting it is a choice of unit.

**The angle.** Two letters at 120 degrees have e₁² = e₂² = 1 and e₁e₂ + e₂e₁ = −1. Then w = e₁e₂ obeys w² + w + 1 = 0, so w is ω, and I = ½(e₁e₂ − e₂e₁) = ω + ½ has I² = −3/4. To make it −1 the metric has to be multiplied by 2/√3, and √3 is not in Q(ω). I² is therefore
read and not set: its sign gives the signs of the lengths, its size gives the volume, and the root of it gives the field, Q(i) for −1 and Q(ω) for −3/4.

Checked by [group_volume.py](../experiments/mesh_lfunction/group_volume.py): the parity rule in 62 of 62 choices of signs for d = 1 to 5 in whole-number arithmetic, the case of 120 degrees, and the interior and exterior parts.

### Points as Group Elements

Here the points themselves are elements of G, and no separate letters are supplied. The pseudoscalar of two points x and y is the exterior product of the differences x − 1 and y − 1,

I = ½[(x − 1)(y − 1) − (y − 1)(x − 1)] = ½(xy − yx).

**Points that commute** have I = 0. Flat space has no pseudoscalar made of its own points, and the letters e have to be supplied beside them.

**SU(2).** For two points at the angles α and β from 1, whose axes are at the angle φ,

I² = −(sin α sin β sin φ)².

The value depends on the pair, and its largest size is 1.

**What I² = −1 forces.** Let G act by turns, which keep the length of a state, and let I be the average of the signed products of d differences ½(gᵢ − hᵢ). If I² = −1, then hᵢ = −gᵢ and gᵢgⱼ = −gⱼgᵢ for every pair.
Proof: each product has size at most 1, so their average has size at most 1. I² = −1 makes I keep every length, and an average of vectors of length at most 1 has length 1 only when they are all equal and of length 1. So all the signed products are equal to I, each ½(gᵢ − hᵢ) keeps every length, and the
same argument gives hᵢ = −gᵢ. Cancelling the common factors leaves gᵢgⱼ = −gⱼgᵢ.
The letters of the last section are therefore points of G, with their commutator z = −1, and one z serves both.

**SU(3) cannot reach −1.** The commutator would be −1, and the elements of SU(3) that commute with everything are 1, ω and ω². The largest size of I that every state of the triplet sees is √3/2, and it is reached exactly when xy = ω^(±1) yx:

| Group | Largest Size of I | Reached For | Power of I That Is a Number |
|---|---|---|---|
| commuting | 0 | always | |
| SU(n), n even | 1 | z = −1 | I², when x² and y² are numbers |
| SU(n), n odd | cos(90°/n) | z of order n nearest to −1 | Iⁿ |
| SU(3) | √3/2 | z = ω or ω² | I³ = (√3/2)³ i, for x³ = y³ = 1 and z = ω |

Proof of the bound for odd n: the n angles of a commutator add to a whole number of full turns. If all of them were within 180°/n of 180°, their sum would lie strictly between two neighbouring multiples of 360°. So one of them is at least 180°/n away from 180°, and its size is at most cos(90°/n).

The number 3/4 = (√3/2)² is also the size of I² for the three turns of the plane, where e₁e₂ = ω. Both come from ω.

**The value of I².** It is computed for each space and not set.

| Space | I² |
|---|---|
| flat, two perpendicular letters | −1 |
| flat, two letters at 120 degrees | −3/4 |
| SU(2), two points | −(sin α sin β sin φ)², from 0 to −1 |

Two flat cases differ, so the angle of the letters enters as well as the curvature.

Checked by [group_points.py](../experiments/mesh_lfunction/group_points.py): the formula in SU(2) as I² = −(size)² for 2,000 of 2,000 random pairs, the largest sizes for n = 2 to 7 reached and not passed by 20,000 random pairs each, and I³. The derivative and the case of Q(ω), which is the first example of the README, are checked by
[group_derivative.py](../experiments/mesh_lfunction/group_derivative.py).

**Open.** The inverse of D when the translations do not commute; and the squares of the g from the commutators of G, in place of 1 or z by hand.

## D Without A, and the Cauchy Condition (25 December 2026)

The user's statement: "I think this geometric derivative over groups in different directions and the Cauchy/Ramification condition is the crux of it." Here D is the group geometric derivative of [CHAIN.md](CHAIN.md), made of d group
elements xᵢ that do not commute. No A is put in. The question is where D² = 0, because D⁻¹ = D/D² fails there.

**D contains the field.** D² on a scalar has two parts.

| Part of D² | Value |
|---|---|
| grade 0, called D·D | −Σ \|1 − xᵢ\|² |
| grade 2, the field | xᵢxⱼ − xⱼxᵢ |

D acting on the field leaves Σᵢ (2xⱼ − xᵢxⱼxᵢ⁻¹ − xᵢ⁻¹xⱼxᵢ), which is −D·D acting on xⱼ by conjugation. Conjugation is the gauge change, and this is the user's line D²A = m²A with the part of xⱼ that turns in the place of A.

**By hand.** Let x₁ = (1 + 2i)/√5, x₂ = (1 + 2j)/√5 and x₃ = (1 + 2k)/√5 in SU(2). Each is a turn by θ with cos θ = −3/5. Conjugating x₂ by x₁ and by x₁⁻¹, and adding, multiplies its part in j by 2 cos θ. The same holds for x₃, so

m² = 4(1 − cos θ) = 32/5.

When the x's commute, m² = 0.

**The condition.** For light D² = 0 where every xᵢ acts as 1. For any two elements

xy − yx = (x − 1)(y − 1) − (y − 1)(x − 1),

so a ψ on which both differences vanish is one on which the commutator vanishes. If the commutators leave no ψ alone, the differences cannot all vanish together, and the ramified point of light is gone. The 1 in x − 1 is the identity of G, so there is no
stretch of x that would change the size of the difference.

**The commutator is read on the character.** For x = i and y = j the commutator element is −1. In dimensions 5, 7 and 9 it acts as 1, so x and y commute there, and D² = 0 on some ψ.

**Ramification.** With 2d = p + 1, let −D·D = p + 1 − λ and λ = y + p/y. The equation y² − λy + p = 0 has a double root at λ = ±2√p.

| Character | y | −D·D |
|---|---|---|
| trivial | 1 or p | 0 |
| double root | √p | p + 1 − 2√p = (√p − 1)² |
| the others, when \|y\| = √p | on the circle of radius √p | at least (√p − 1)² |

The gap is then the distance from the trivial character to the ramified point.

| Elements | p | Least −D·D, dimensions 2 to 121 | (√p − 1)² | λ between ±2√p |
|---|---|---|---|---|
| d = 3, (1 + 2i)/√5 and the same with j, k | 5 | 1.548 | 1.528 | 120 of 120 |
| d = 4, (2 + i + j + k)/√7, (2 + i − j − k)/√7, (2 − i + j − k)/√7, (2 − i − j + k)/√7 | 7 | 1.953 | 2.708 | 116 of 120, not in dimensions 2, 18, 92, 108 |
| three commuting turns | | 0.0056 among the first 10,000 characters, and falling | | |

For d = 4 all 60 odd dimensions pass. These are the ones that conjugation sees.

**With waves.** Each xᵢ is multiplied by a translation e^(ikᵢ) that commutes with everything. If (1 − e^(ik)g)ψ is small, then so is (1 − g)(ψψ†), where g acts by conjugation, k cancels, and at most 1/n of ψψ† in squared length lies on the trivial character. This gives

−D·D ≥ ¼(√p − 1)²(1 − 1/n) for every k and every dimension n ≥ 2,

wherever the odd dimensions obey the bound of the table. The least values found over all k in dimensions 2 to 12 are 1.25 for d = 3 and 1.24 for d = 4, and 22 of 22 are above this bound.

**The whole D².** With every grade kept, no k with D = 0 was found. The six searches in each case agree to 14 digits.

| Least −D² over all k | n = 2 | n = 3 | n = 4 | n = 5 | n = 6 |
|---|---|---|---|---|---|
| d = 3 | 0.301 | 0.626 | 0.568 | 0.425 | 0.352 |
| d = 4 | 0.096 | 0.386 | 0.691 | | |

At k = 0 the least values are 0.464 for d = 3 in dimensions 2 to 60, and 0.810 for d = 4 in dimensions 2 to 30. So D⁻¹ = D/D² exists on every character tested other than the trivial one.

**The size of the turn sets the gap.** For d = 3 and dimension 2, with all three turns set to the angle t:

| t | −D·D | −D·D / t² | whole −D² | whole −D² / t⁴ |
|---|---|---|---|---|
| 126.87° (√5) | 1.901 | 0.388 | 0.301 | 0.0125 |
| 60° | 0.523 | 0.477 | 0.0228 | 0.0189 |
| 15° | 0.0342 | 0.4986 | 0.0000973 | 0.0207 |
| 5° | 0.00381 | 0.4998 | 0.00000121 | 0.0208 |

The constant A of 24 December is the limit of small turns. −D·D/t² tends to (n − 1)/2, the theorem on the size of the rule. The whole −D² falls as t⁴, so −D²/t² tends to 0. This is the zero found on
24 December for a constant A, and group elements of a fixed size lift it. In dimension 3 and for d = 4 the powers are the same.

**Small differences and gauge waves.** For small differences P the leftover of D on the field is −Σᵢ [Pᵢ,[Pᵢ,Pⱼ]], and setting it to 0 gives waves with no A. For SU(2) with Pᵢ = f(t)Jᵢ and [J₁, J₂] = J₃ it is f″ = −2f³, so f′² = a⁴ − f⁴. The period is
(8/a) L(E, 1) = 5.24411510858424/a, with E: y² = x³ + 4x of conductor 32. For light it is f″ = 0. The equation keeps its form under P → sP, so a is free and these waves have no smallest frequency. The stretch belongs to the P's and not to the x's.

**Next targets.**

| Target | Content |
|---|---|
| What fixes the turn | (G, d) has not fixed it: the x's were chosen. A guess: the x's are all the whole-number elements of one prime size p up to units. There are p + 1 of them, so 2d = p + 1, which gives p = 5 for d = 3 and p = 7 for d = 4. The turn then cannot shrink, since cos(θ/2) is 1/√5 or 2/√7. |
| The four misses | dimensions 2, 18, 92 and 108 for d = 4 |
| The sign of time | all signs are plus here |
| The x's as the unknown | the x's are given here, and are not solved for as waves of the field |
| Every k and every dimension | proved in the next section: least −D² ≥ (least −D·D)²/4d |

Checked by [cauchy_condition.py](../experiments/mesh_lfunction/cauchy_condition.py) in about 20 seconds.

**Literature (from memory, not searched).** The bound for d = 3 is the theorem of Lubotzky, Phillips and Sarnak. A gap for elements of SU(2) with algebraic entries whose words fill the group is the theorem of Bourgain and Gamburd. The wave f″ = −2f³ is that of Matinyan and Savvidy
(1979). The bound with waves, the whole D² and 2d = p + 1 as a rule for the turn have not been looked up.

## The Proof of the Cauchy Condition (25 December 2026)

The user's statement: for a given G and its commutators, D exists, and if the commutators of the generators are not 0, a gap exists. The section uses G, its generators x₁ … x_d, one letter eᵢ of length 1 for each, perpendicular to the others,
and the characters of G. On a character every xᵢ keeps lengths. All squares of letters are plus.

**D exists.** D = Σ eᵢ ∧ (xᵢ − 1) + eᵢ · (1 − xᵢ⁻¹) is a finite sum of group elements times letters, so it is defined for every G.

**The numbers cᵢ.** Multiplying xᵢ by a number cᵢ of size 1 changes no commutator element xyx⁻¹y⁻¹. A statement about commutators therefore has to hold for every choice of the cᵢ, and below each xᵢ stands for cᵢxᵢ.

### The Identity

Let E = Σ (eᵢ∧ − eᵢ·). It is the part of D that contains no element of G. Two outer products anticommute, two inner products anticommute, and eᵢ∧ eⱼ· + eⱼ· eᵢ∧ = eᵢ·eⱼ. Multiplying out,

E D + D E = Σ (1 − xᵢ⁻¹) − (xᵢ − 1) = Σ (2 − xᵢ − xᵢ⁻¹) = Σ |1 − xᵢ|² = −D·D.

D² contains the commutators, and E D + D E contains none. The same line with 0 in the place of every xᵢ has D = −E and gives E² = −d.

By hand for d = 1, on the pair (f, g e₁): D(f, g) = ((1 − x⁻¹)g, (x − 1)f) and E(f, g) = (−g, f). Then ED + DE multiplies both f and g by 2 − x − x⁻¹.

### The Whole D² With Every Grade

Let λ be the least value of −D·D. The mirror of D is −D and the mirror of E is −E, so for every ψ

λ|ψ|² ≤ ⟨ψ, (E D + D E)ψ⟩ ≤ 2 |Eψ| |Dψ| = 2√d |ψ| |Dψ|.

On a ψ of grade 0, |Dψ|² = Σ |(xᵢ − 1)ψ|². Together,

**λ²/4d ≤ least −D² ≤ λ.**

So Dψ = 0 exactly when every xᵢ leaves ψ alone. The higher grades can lower the gap from λ to λ²/4d and cannot close it.

### One Character

**The condition.** On a character of finite dimension with no smaller part, D⁻¹ = D/D² exists with one least size for every choice of the cᵢ, exactly when some commutator is not 0.

1. If −D·D is 0 on ψ, every generator multiplies ψ by a number. The multiples of ψ are then kept by G, so they are the whole character, and every commutator is 0.
2. The cᵢ and the ψ of length 1 form a closed and bounded set, so when a commutator is not 0 there is a least value λ > 0.
3. If every commutator is 0, the character has dimension 1 and xᵢ = bᵢ. The choice cᵢ = 1/bᵢ gives D = 0.

**By hand.** For x² = y² = 1 and xy = −yx, the least −D·D is 4 − 2√2 = 1.1716 and the least −D² is 4 − 2√3 = (√3 − 1)² = 0.5359. The commutator 2xy adds a third square under the root.

**The table of the last section is explained.** In dimension 2 the lower bound is reached. In dimension 3 it is not.

| d, dimension | least −D·D | λ²/4d | least −D² |
|---|---|---|---|
| 3, 2 | 1.90122 | 0.30122 | 0.30122 |
| 4, 2 | 1.23877 | 0.09591 | 0.09591 |
| 3, 3 | 1.60000 | 0.21333 | 0.62642 |
| 4, 3 | 2.26148 | 0.31964 | 0.38591 |

For small turns λ = t²/2 at d = 3, so λ²/4d = t⁴/48 = 0.0208 t⁴, the number found there by search.

### All Characters at Once

**When one bound holds.** Let the commutators of G generate a finite subgroup G′. Each element of G′ is a word in the xᵢ whose powers of every xᵢ add to 0, so the cᵢ cancel in it. Let ℓ be the greatest length needed. Then on every character
with no smaller part on which some commutator is not 0, of any dimension,

−D·D ≥ 2/ℓ² and −D² ≥ 1/(d ℓ⁴).

1. The states that G′ leaves alone are kept by G, so they are 0 or the whole character. They are not the whole, since a commutator is not 0. So the sum of gψ over G′ is 0.
2. The mean of |gψ − ψ|² over G′ is then 2 for |ψ| = 1, so some g in G′ has |gψ − ψ|² ≥ 2.
3. A word of length ℓ moves ψ by at most ℓ times the largest move of a generator. So some generator has |xᵢψ − ψ|² ≥ 2/ℓ².

| Rule on x and y | One bound for all characters |
|---|---|
| xy = z yx with z of order m, z commuting with both | yes: ℓ = 4, 4, 6, 8, 8, 10 for m = 2, 3, 4, 6, 8, 12, and the least −D·D is above 2/ℓ² in 6 of 6 |
| xy = z yx with z of infinite order | no: 1.034, 0.580, 0.302, 0.154 in dimensions 5, 10, 20, 40 |
| no rule | no: turns by t about two axes give 8 sin²(t/4), which goes to 0 with t while xy ≠ yx |

So commutators that are not 0 give a gap on each character for every G. One gap for all characters needs a rule in G that keeps the commutators from becoming small, and a finite G′ is one such rule.

**Next targets.**

| Target | Content |
|---|---|
| The exact rule | Which G with infinite G′ have one bound. A first part: if each xᵢ is a product of at most L commutators of conjugates of the generators, then the largest size ε of xᵢ − 1 obeys ε ≤ 2Lε², because uv − vu = (u − 1)(v − 1) − (v − 1)(u − 1). So ε is 0 or at least 1/2L, and the turns cannot shrink. This bounds the largest move and not yet the least. |
| Signs | With a letter of square −1 the identity still holds, with E = v∧ − v· and v · eᵢ = 1. The mirror of D is no longer −D, so the size needs a new argument. |

**Evidence.** The identity, the bound, the condition on one character and the bound for all characters with G′ finite are proved in [CauchyCondition.lean](../lean/CauchyCondition.lean), with the letters built on all 2ᵈ grades. The constant in Lean for the last one is
smaller than 2/ℓ². [cauchy_proof.py](../experiments/mesh_lfunction/cauchy_proof.py) checks the identity in 80 of 80 random cases with letters at any angle, the two-sided bound in 80 of 80, and every number of this section, in about 10 seconds.

**Literature.** Two web searches on 25 December 2026 did not find the identity. For G with no cᵢ, one bound for all characters is Kazhdan's property (T).
