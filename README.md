# lfunctions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902116.svg)](https://doi.org/10.5281/zenodo.24902116)

This repository studies the L-functions of physical systems. It has two themes.

The first is an extended periodic table. The L-functions of physical systems classify those systems, as the
shells classify the elements and the gauge groups classify the particles, and the table continues into regimes
that the known tables do not cover, such as gluon fields, Feynman diagrams and meshes of four and more
dimensions. The purpose is to find and classify these L-functions in support of materials research.

The second is that the table is organised by field extensions. The states of a system are algebraic numbers,
Frobenius permutes them at each prime, and the L-function is the record of those permutations. A crystal net of
three dimensions at a special value of its parameter belongs to one field Q(√D) with D negative. A theorem of
Schütt lists the 65 fields that can carry such an L-function, and the nets counted so far occupy 10 of them.
The gauge field of SU(3) is the case studied most closely. A wave of the gluon field is a constant piece times
an exponential, and its exponent holds two numbers: the volume element I of four dimensions, a root of x² + 1,
and the number ω of the centre of SU(3), a root of x² + x + 1. The characters of the field are whole numbers of
Q(ω), the vacuum is the prime that ramifies, and the first state above the vacuum is the eight.

[![The extended table so far: one tile for each L-function, with the systems that carry it](docs/table.png)](docs/table.html)

The work is numerical. Each identity is reported with the number of digits to which it was verified, and each
rule with the number of cases on which it was tested.

## Background

A statistical model has a partition function, the sum over its states of e^(−energy/temperature), and the model
changes phase where that function diverges or vanishes. For some model systems the partition function is a zeta
function or an L-function, with s the inverse temperature: ζ(s) for the system of Bost and Connes, with a phase
change at s = 1, and ζ(s − 1)/ζ(s) for the spin chain of Knauf, at s = 2. The free energies of several planar
models (dimers, spanning trees, the Ising magnet) are values of L-functions. Kapustin and Witten derived the
geometric form of the Langlands programme from a gauge theory of four dimensions, and Ben-Zvi, Sakellaridis and
Venkatesh treat L-functions as partition functions. This work takes that picture as its guide. A literature
search on 18 December 2026 found no prior use of L-functions to classify materials or their phases.

## Method

| Stage | Description |
|---|---|
| 1. Geometry | The system is placed on a mesh of vertices, edges, faces and volumes, and the field and its operator are attached to the cells. A wave is multiplied by a step factor X for each step along a direction. This reduces the system to one equation with whole-number coefficients and one parameter M, which is an energy, a mass or a temperature. For a free field on n directions the equation is (X₁ + 1/X₁) + … + (Xₙ + 1/Xₙ) = M. |
| 2. Counting | The solutions are counted modulo each prime p. The count for one direction is the number of x with x + 1/x = m, and its transform is a Kloosterman sum. The count for n directions, or for a gauge field on a surface of n faces, is built from the n-th power of that sum. Each prime contributes a fixed set of numbers. |
| 3. Identification | The numbers of the primes define an L-function, which is looked up in the LMFDB, the public database of L-functions, and receives a label such as 6.4.a.a. An L-function that is absent from the database is recorded as new. |
| 4. Constants | The constants of the mesh are computed directly and compared with values of the L-function at whole numbers s. The principal constant is the return sum, the average of 1/(M − X₁ − 1/X₁ − … − Xₙ − 1/Xₙ) over all waves, which is the weighted count of the walks that return to their start. |

For a gauge field the same four stages are read from the derivative itself: the characters of its group take
the place of the step factors, and Frobenius on the numbers of those characters takes the place of the count.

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
| L-function | The numbers a_p are those of the L-function with the label 15.a in the LMFDB. |
| Physical value | The average of 1/(5 − X − 1/X − Y − 1/Y) over all waves with \|X\| = \|Y\| = 1 is 0.254049840024. It is the response of the net at the point where it is driven, and it equals a period of the curve divided by 2π. |
| Conductor | The equation degenerates at E = −4, 0 and 4, which are the edges and the middle of the band. The distances from 5 are 9, 5 and 1. Their prime factors are 3 and 5, and the conductor of the L-function is 15. |

The same L-function occurs for a screened charge on the square net, and for the electron in a magnetic field of
half a unit of flux per face at E = ±3.

## Conjectures

### The Extended Periodic Table

The principal conjecture is that the L-functions of physical systems form a table that classifies those systems,
and that the constants and transitions of each system are read from its L-functions. The periodic table orders
the elements by the representations of the rotation group, which are the shells. The standard model orders the
particles by the representations of its gauge groups. An L-function is likewise attached to a representation, and
the conjecture extends the same format to plasmas, nuclear matter, the electroweak and strong fields, gravity and
model theories on a mesh of five dimensions.

The table is ordered by the geometry of a system and by its group. The dimension of the mesh determines how many
numbers each prime contributes, and a group with one of its representations determines an equation: the trace of
an element of SU(2) is the step X + 1/X of the meshes used here. An entry of the table is a family, which is an
equation together with its parameter. The conjecture has eight parts, which are tested separately.

| Part | Statement | State |
|---|---|---|
| Degree | The geometry determines the number of numbers per prime. | 144 of 144 cases for 2 to 5 directions, 87 of 87 for 7 and 73 of 73 for 9. |
| Transitions | A transition is a value of the parameter at which the equation degenerates. | Holds for band edges, saddle energies, touching bands and the Ising critical temperatures. |
| Conductor | The primes of the conductor are those at which the parameter meets a transition. | 225 of 240 planar curves, 94 of 94 cases in 3D and 38 of 38 in 4D. |
| Fingerprint | Two systems with the same L-function share their exact quantities. | 15 shared L-functions, and 4 of 4 pairs of constants without a formula. |
| Values | The values of the L-function at whole numbers s are constants of the system. | The node rule: 29 of 29 special values and 14 of 14 families. |
| Rank | The zeros of the L-function at its centre count the new constants of the system. | The slope formula: 18 of 18 systems with one zero. |
| Group | The group of the L-function is the symmetry group of the system. | Orthogonal for an odd number of directions, symplectic for an even number. The part fails for the force group: the group is the full symplectic group of its size in 10 of 10 systems of four variables, whatever the force. The force appears in the field of the special values. |
| Prediction | A row of the table predicts a property before it is computed. | Three confirmed: the rows of 7 and 9 directions, the one named constant among 14 families, and the slope for the gluon surface. |

The table has three columns so far, read from the L-function of a system at a special value of its parameter.

| Zeros at the Centre | Constants of the System | Systems |
|---|---|---|
| 0 | Every constant is a value of the L-function. | The 4D mesh at its top value, and the nets of two and three dimensions of the first scan (29 of 29 special values). |
| 1 | One new constant, tied to the slope of the L-function at its centre. | 18 systems: the gluon surface, the four-loop Feynman diagram, 12 hypergeometric families and 4 further cells. |
| 2 | Two new constants are expected. | One family, with the L-function 864.4.a.a. |

The new constants tied to a zero occur only in four variables. This is the first measured structure of the kind
the conjecture describes: one that the regimes beyond ordinary matter have and the nets of ordinary crystals do
not.

### Field Extensions

The second conjecture concerns the number fields behind the L-functions. A free field carries a small extension
of the rational numbers, and an interaction stacks further extensions on it.

| System | Extension |
|---|---|
| A crystal net at a special value | one field Q(√D) of square roots |
| The 4D mesh at a general value | a field for each prime ℓ, with a group of 2-by-2 matrices |
| The electron on the 4D mesh | the photon with four more square roots |
| A photon value on one plane | roots of 1 in the special values, with 8 and 10 numbers per prime |
| The electron with a free photon value | three layers: a square root, a cube root and a square root |
| The gauge field of SU(3) over four dimensions | Q(i) from the volume element and Q(ω) from the centre, together the field of the 12th roots of 1 |

An entry of the table is read in Langlands' form: at each prime the system leaves a class in its group, and
each character of the group applied to those classes gives one L-function.

| Step | Content |
|---|---|
| 1 | The derivative D of the system and its group. |
| 2 | The characters, which are the solutions of D f = 0. |
| 3 | The source, which selects the L-function. |
| 4 | The primes, which come from Frobenius on the numbers of the characters. |

For SU(2) the four steps fit in one example. The solutions of D f = 0 have the dimensions d = 1, 2, 3, …, each
with one character, and the source places the value of each character in front of its term.

| Source | Series over the Solutions | L-Function |
|---|---|---|
| none | 1 + 1/2ˢ + 1/3ˢ + 1/4ˢ + 1/5ˢ + ⋯ | ζ(s) |
| a closed word held at the turn of four, with eigenvalues i and −i | 1 + 0 − 1/3ˢ + 0 + 1/5ˢ − ⋯ | L(s, χ₋₄) |
| a closed word held at the turn of three | 1 − 1/2ˢ + 0 + 1/4ˢ − 1/5ˢ + ⋯ | L(s, χ₋₃) |

The step of Frobenius, x → xᵖ on the eigenvalues, gives the factor of the prime p: i³ = −i and i⁵ = i, which
are χ₋₄(3) = −1 and χ₋₄(5) = 1. The character of the L-function is Frobenius acting on the root that the source
brings.

## The Gauge Field of SU(3)

The geometric covariant derivative D over four dimensions with the connection of SU(3) is taken as the whole
definition of the field. Its characters are the kinds of oscillation, its gauge choices are numbers built from
primes, and D carries its own L-function, the sum over the oscillations factored over the primes.

### The Wave as an Exponential

In the geometric algebra of spacetime the field of the photon is one bivector F with the equation ∇F = 0. A
wave is a constant bivector times an exponential whose generator is the volume element I:

    F = f exp(I k·x),        ∇F = k f I exp(I k·x).

The equation leaves one algebraic condition, k f = 0. Multiplied by k again it gives k² f = 0, so k² = 0: the
photon is massless because the condition forces it. The volume element does three things in this wave.

| Role of I | Content | Tie to Four Dimensions and to the Primes |
|---|---|---|
| Duality | Multiplication by I turns the electric part of F into the magnetic part. | I sends grade k to grade 4 − k, so a bivector stays a bivector in four dimensions and in no other. |
| The wave | exp(I k·x) is the oscillation of the photon. | I commutes with bivectors and squares to −1. |
| The arithmetic | I is a root of x² + 1, the i of Q(i). | Frobenius moves it: Iᵖ = χ₋₄(p) I, so I stays at p = 1 modulo 4 and goes to −I at p = 3 modulo 4. |

The wave of the gluon has the same three parts, and the group adds its characters to the exponent.

| Part | Photon | Gluon |
|---|---|---|
| The constant piece | a bivector f | a bivector with the eight of SU(3) |
| The exponent | I k·x | I k·x together with a character of SU(3) |
| The condition | k f = 0, from ∇ | the same line with D in place of ∇ |
| What the condition gives | k² = 0 | k² = D² of the label |

The last entry is the conjecture for the mass: D differs from ∇ by the action of the group on the constant
piece, and the square of that action is D² of the label, which is 0 for the photon and 3 for the eight. The
exponent of the gluon's wave then holds I and ω and no other number.

### The Characters as Algebraic Numbers

A solution of D f = 0 on SU(3) is a sum of terms x^m₁ y^m₂ z^m₃ in the eigenvalues. The condition x y z = 1
makes the exponents count only up to the addition of (1, 1, 1), and the number m₁ + m₂ω + m₃ω² ignores exactly
that addition, since 1 + ω + ω² = 0. A term of a solution is therefore a whole number of the field Q(ω), and
the field comes from the condition on the group.

| Group | Condition | Relation | Numbers of the Solutions |
|---|---|---|---|
| photon | none | none | the whole numbers |
| SU(2) | x y = 1 | 1 + (−1) = 0 | the whole numbers |
| SU(3) | x y z = 1 | 1 + ω + ω² = 0 | the whole numbers of Q(ω) |

| Piece | In Q(ω) | By Hand |
|---|---|---|
| A label (a, b) | the whole number a + b(1 + ω), of norm a² + ab + b² | the three (2, 1) is 3 + ω, of norm 7 |
| Gauge | the rational numbers times the units | the numbers where the character vanishes: 3,720 of 3,720 |
| A state | a whole number that is not rational | Frobenius has something to move |
| The vacuum | the one prime that ramifies, √−3 up to a unit | (1, 1) is 2 + ω, of norm 3 |
| A state with no charge of the centre | the vacuum's number times a whole number β, with D² = norm(β) − 1 | the eight (2, 2) is 2 times the vacuum: D² = 4 − 1 = 3 |
| The partition function | ζ(s) L(s, χ₋₃) − ζ(2s) | a free gas with one particle for each prime of Q(ω), less the gauge states |

The centre does not act on a label exactly where its number is divisible by the vacuum's number (8,100 of 8,100
labels), and D² = norm(β) − 1 holds at 2,700 of 2,700 of those. The number of states of norm N is the number of
ways to build N from the primes of Q(ω), less 1 where N is a square (3,000 of 3,000). The series of the norms
equals the partition function above to 30 digits at s = 2, 3 and 4. The charge of the centre, a − b modulo 3,
is the residue of the number modulo √−3, so the same prime sets the step above the vacuum and sorts the states
by confinement.

### Frobenius on the Numbers

Frobenius is z → zᵖ on these numbers, read modulo p. It leaves the plain whole numbers and moves ω.

| Prime | ωᵖ | Frobenius | States of Norm p | Characteristic Equation in T = p⁻ˢ |
|---|---|---|---|---|
| p = 1 modulo 3 | ω | leaves both roots | two, a state and its mirror | (1 − T)² |
| p = 2 modulo 3 | ω² | swaps them | none | 1 − T² |
| p = 3 | ω = 1 modulo 3 | the roots coincide | the vacuum | 1 − T |

The three columns agree at 166 of 166 primes from 5 to 997, and the product over the primes of the inverses of
the last column is ζ(s) L(s, χ₋₃). This is the Galois side of the L-function, built from Frobenius on the roots
of the extension alone. Frobenius of a character is a whole combination of characters: by hand at p = 3, the
three x + y + z goes to x³ + y³ + z³ = the ten − the eight + the vacuum. It multiplies the charge of the centre
by p, as it does ω (80 of 80).

### The Mass Gap

The mass gap of D on SU(3) is 3. The norms of β run 1, 3, 4, 7, 9, 12, 13.

| Norm of β | State | D² | Reason |
|---|---|---|---|
| 1 | the vacuum | 0 | |
| 2 | none | | Frobenius at 2 swaps ω and ω², so no number has norm 2 |
| 3 | gauge | | the vacuum's number times itself is 3 times a unit, which is rational |
| 4 | the eight | 3 | the prime 2 times the vacuum |
| 7 | the ten and its mirror | 6 | a prime over 7 times the vacuum |

The gluon is the prime 2 times the vacuum. The photon has no gap because its field is Q: every number is
rational, so every number is gauge. Mass is what the rational numbers do not reach. The statement has the form
of the oldest gap in arithmetic, that a whole number other than 0 has size at least 1.

The rotors of four dimensions give the same structure in Q(i), the field of I.

| | Rotors of 4D | SU(3) |
|---|---|---|
| Field | Q(i) | Q(ω) |
| A label | (m, n), the number m + ni | (a, b), the number a + b(1 + ω) |
| The vacuum | 1 + i, the prime over 2 | √−3, the prime over 3 |
| Gauge | the rational numbers | the rational numbers |
| D² of a state with no charge of the centre | (norm − 1)/2 | norm − 1 |
| First states | the vector at 3/2, the bivector (1 + i)(2 − i) at 2 | the eight at 3 |

The counts for the rotors are 3,720 of 3,720 for the walls, 8,100 of 8,100 for the centre and 4,050 of 4,050
for D². The gluon is the pair of the bivector and the eight, at D² = 5.

D² is a pure number. As with the lines of hydrogen, the whole numbers give the ratios and one unit is taken
from measurement. Simulations of the gluon field (Athenodorou and Teper, 2021) give the gap as 3.405(21) in
units of the square root of the string tension, and the seven states above it at 1.437, 1.549, 1.720, 1.781,
1.856, 1.994 and 2.135 times the gap. These ratios are the test of the picture.

### The Sums of D Over the Characters

For each group the sum of D over its characters, with each label weighted by its dimension and by its character
at one special class, is a modular form with a product formula
(`experiments/mesh_lfunction/pair_eta_sides.py`, `own_sum_powers.py`).

| Group | Special Class | Sum of Dimension × Character × q^Norm | First Terms | Level |
|---|---|---|---|---|
| Rotors of 4D | the quarter turn, the class of I | η(4z)⁶ | q − 6q⁵ + 9q⁹ | 16, a power of the prime under 1 + i |
| SU(3) | the turn of three, the class of ω | η(3z)⁸ | q − 8q⁴ + 20q⁷ | 9, a power of the prime under √−3 |

Both hold term by term at 2,500 of 2,500 terms. By hand, the −6 is the bivector and the −8 is the eight. The
exponents 6 and 8 are the dimensions of the two groups, and with the gluon of a group placed at 1 the sum is
Π (1 − qⁿ)^dim for every group, beginning 1 − dim · q: the vacuum, then the gluon. The entries at the primes
are Frobenius numbers.

| Form | Entry at p | As a Sum Over the Nonzero Numbers Modulo p | Test |
|---|---|---|---|
| η(4z)⁶ | the square of the number of norm p in Q(i), plus its mirror | g₄⁴/p plus its mirror, with g₄ the Gauss sum of a character of order 4 | 180 of 180 primes |
| η(3z)⁸ | the cube of the number of norm p in Q(ω), plus its mirror | −(g₃⁹/p³ plus its mirror), with g₃ the Gauss sum of a character of order 3 | 178 of 178 primes |

The cube also holds the dimension d of the state of norm p, so that (entry of η(3z)⁸ at p)² + 108 d² = 4p³ at
80 of 80 primes: 400 + 108 · 9 = 4 · 7³ for the three.

### The Waves of Four Dimensions With SU(3)

Joined prime by prime, the two fields give the field of the 12th roots of 1, in which i and ω lie in one plane
(`experiments/mesh_lfunction/pair_wave_labels.py`). A number x of this field has a norm down to each of its
three subfields: y in Q(√3), γ in Q(i) and β in Q(ω), with x² · norm(x) = y γ β (149 of 149 numbers). The
logarithm of x has one part from each, and a wave is the exponential exp(i α·θ) of the three parts θ with three
whole numbers α.

| Part of θ | Field | Whole Number in α | Frobenius Keeps It Where |
|---|---|---|---|
| The stretch, ½ log(y₁/y₂) | Q(√3) | N, with frequency × log(2 + √3) = πN | p = 11 modulo 12 |
| The turn of 4D, the angle of γ | Q(i) | j₄ | p = 5 modulo 12 |
| The turn of colour, the angle of β | Q(ω) | j₃ | p = 7 modulo 12 |

Frobenius at p is p modulo 12, which is the pair (p modulo 4, p modulo 3): what it does to I and what it does to
ω. It keeps the part of the field it fixes and flips the other two (149 of 149 for each of the three), and at
p = 1 modulo 12 it keeps all three. The gauge choices are the units of the field, the 12 roots of 1 and the
unit u = (1 + √3)/(1 + i). By hand u² = (2 + √3) · i · (−1): one step of stretch, a quarter turn in Q(i) and a
half turn in Q(ω). The waves of the field are therefore the triples with

    N + j₄ + j₃ even,

which holds on the mirror symmetry of the product of each wave at 44 of 44 cases: 119 bits or more where the
rule gives a wave and 9 bits or fewer elsewhere. The two sums of the last section join into one of these waves.
With S(p) the sum of γ²β³ over the primes of the field above p, the wave (N, j₄, j₃) = (0, 1, 1),

    S(p) = ½ × (entry of η(12z)²) × (entry of η(4z)⁶) × (entry of η(3z)⁸)

at 365 of 365 primes below 2,500; by hand S(13) = ½ (−2)(10)(−70) = 700. The form η(12z)² has the entry 2 where
−3 is a fourth power modulo p and −2 where it is not: it belongs to the field with a square root of the
vacuum's number √−3. Each sum alone changes sign under the unit, and the pair does not. The same construction
applied to SU(2) stays in Q(i), so the field of the 12th roots of 1 belongs to SU(3) with four dimensions
(`TRIED.md`).

### Conjectures on the Gauge Field

| Conjecture | Statement | Support |
|---|---|---|
| The wave | Every wave of the gluon field is a constant piece times an exponential whose exponent holds I and ω, and it has one object behind it that every prime reads: a number of the field of the 12th roots of 1. | The three parts of the exponent and their rule (44 of 44); the join of the two sums (365 of 365). |
| The mass | The square of the mass of a wave is D² of its label, and the masses of the states with no colour are ratios of such numbers. | The gap at 3 for the eight. The seven measured ratios are the test. |
| Confinement | A state is free of the centre exactly where its number is divisible by the vacuum's number √−3. | 8,100 of 8,100 labels. |
| Asymptotic freedom | The running and the gap are read from one function. The running is measured on the 4D mesh as −11n/3 for SU(n); for SU(3) the weight of η(3z)⁸ is 4 and its leading power is 1/3, and 4 − 1/3 = 11/3. | The equality holds at dimension 8 alone. |
| Gravity | The connection of gravity takes its values in the bivectors, so its group is the rotor group of four dimensions, with labels in Q(i). A boost that keeps whole numbers is a unit of a real field: (x, y) → (2x + 3y, x + 2y) keeps x² − 3y², and it is 2 + √3. | The sum η(4z)⁶ of the rotors. The graviton has no gap, which the boosts must account for. |

## Results

The results on the gauge field of SU(3) are stated in the section above. The table below holds the principal
results of the rest of the search.

| Result | Evidence |
|---|---|
| The three constants of first-order calculations on the 4D mesh are values of one L-function, 6.4.a.a, written f, and of its partner F: Z0 = 3 L(f, 2)/π², Z1 = 1/4 − 1/(3π²) − L(F, 2)/(12π²) and F0 = γ + 4 ln 2 + 2 L(f, 2). | 70 digits or more. The formula for F0 was not found in the literature. |
| A free field on a mesh of n directions contributes n numbers per prime, each of size p^((n−1)/2). The rows for 7 and 9 directions were written from the smaller meshes and then counted. | 144 of 144 cases for n = 2 to 5, 87 of 87 for n = 7 and 73 of 73 for n = 9. |
| The running of the couplings at one loop, from the mesh derivative and the L-function of the mesh. The coefficients of the logarithm come out exactly: 2/3 for the electron, 1/3 for a charged scalar and −11n/3 for the gluons of SU(n), with the opposite sign, which is asymptotic freedom. The constants are built from L(6.4.a.a, 2). | The constants to 47 digits. The gluon's constant reproduces k1 = 2.135730074078457 of Lüscher and Weisz to all 16 digits, and the ratio of scales 28.80934 for SU(3). One constant of the continuum calculation is taken from outside. |
| A gauge field on a closed surface of the mesh is a free field on another mesh. The count on F faces is a sum of F-th powers of one-face sums, each built from Kloosterman sums. The closed surface of three faces of SU(3) carries 114.4.a.d, 22.4.a.c, 108.4.a.b, 54.4.a.d and 33.4.a.b at its special values. | 540 of 540 values for SL(2, Z/p), 144 of 144 for SL(3, Z/p), and the count over the whole group at 32 of 32 values of M. |
| The node rule states in advance whether a constant has a formula. The singular points of a special value give a quadratic character χ, and the constant is a value of the L-function exactly when the L-function twisted by χ does not vanish at its centre. | 29 of 29 special values in four variables, and 14 of 14 hypergeometric families. |
| The slope formula: where the twisted L-function g vanishes at its centre, its slope L′(g, 2) is a fixed combination of four constants of the system. For the gluon surface, L′(114.4.a.d, 2) = 2.3345731040 was predicted and then computed from the surface. | 18 of 18 systems with one zero, to 49 digits, the four-loop Feynman diagram among them. |
| Two systems that share a twisted L-function with one zero share their new constant, up to whole numbers. | 4 of 4 pairs, to 44 digits. |
| The constants of the nets of two and three dimensions of the first scan all have formulas. The simple cubic net gives 3√6 L(24.3.h.a, 1)/π = 1.5163860591…, the constant of Watson. The imaginary part of the return sum over π is the number of states per unit of energy, the curve that photoemission measures. | 29 of 29 special values, and 116 of 116 whole-number energies on eight nets. |
| Crystal nets of the RCSR database. The L-function of a net at a special value belongs to one of 65 fields Q(√D), and the nets counted occupy 10 of them: D = −3, −4, −7, −8, −11, −15, −20, −24, −40, −120. The body-centred net with 14 neighbours gives (7/2)√2 L(40.3.e.a, 1)/π = 1.3058903769…. Six constants have an L-function and no formula. | 21 of 25 nets gave an equation, and the constants are known to 50 digits. |
| The special energies of the hopping models of graphene, silicon and copper are the energies that measured spectra quote. The lowest band of silicon, germanium and tin is the diamond net. | 14 of 14 measured energies within 1.0 eV, and 4 of 4 models within 2% of the width of the band. |
| The electron is the photon with four square roots. The square of the Dirac operator of the mesh is the photon's equation in the variables Xᵢ². Its 16 zeros lie at the special values M = 8, 4, 0, −4, −8 of the 4D mesh in groups of 1, 4, 6, 4, 1, the grades of the geometric algebra of four dimensions. | Exact algebra. |
| A photon value with the full mesh derivative. The square of the derivative holds one term for each plane, the amount by which the two steps fail to commute. For the half-turn value on one plane the term acts as a mass: no state of the plane lies between −2 and 2, the special values gain √3, and a special value carries 8 or 10 numbers per prime. | Two identities of arrays of 32 rows; M = 2 at 7 of 7 primes; the constants to 45 digits. |
| Interacting QED on a cell of the 4D mesh. The electron has a solution only on a hypersurface in the photon's turns, and the solutions of the coupled equations are the critical points of the face sum on it. At a general mass the cell of two sites has 344 solutions, in polynomials of degree 1 to 4. | The field equations at 20 of 20 solutions; 81 of 81 solutions of an independent search; the full symmetric group at 74 of 84 polynomials of degree above 2. |
| The sums of the derivative of SU(3) modulo p, sorted by representation, carry the forms 14.2.a.a, 14.4.a.b and 6.4.a.a, and the power sums of a wave over the group carry 6.5.b.a, 6.6.a.a and 3.6.a.a. With a character of the level inside, two closed loops leave an L-function of degree 4 and conductor 3072 that the LMFDB does not hold, a candidate new element. | 75 or 76 primes of 75 or 76 for each form; 64 of 64 primes for each power sum; the mirror symmetry of the new L-function to 61 bits. |
| On the side of the classes of SU(3) the smallest mass above 0 is a quotient of two L-values: 0.673688674165 = ½ log(1 + ∛2 + ∛4) = L(1, ρ)/(2 L(1, χ₋₃)), with ρ the character of the three cube roots of 2 that Frobenius permutes. | 15 digits; 428 of 428 primes for the entries of L(s, ρ). |
| The knowledge base holds 114 planar systems with 128 distinct L-functions of the LMFDB, and 15 of these occur in more than one area of physics. The pieces found to date number 663, of which 233 have a label. | [kb/INDEX.md](kb/INDEX.md), [mining/CARDS.md](mining/CARDS.md) |

The full tables are in [docs/RESULTS.md](docs/RESULTS.md), the dated record of every measurement is in
[NOTES.md](experiments/mesh_lfunction/NOTES.md), and the approaches that failed are in
[TRIED.md](experiments/mesh_lfunction/TRIED.md).

## Exploration Directions

1. The ratios of the gluon's states. The states with no colour are combinations of gluons, told apart by their
   rotor labels. Their values of D² are set against the seven ratios of the simulations, with one unit taken
   from the simulations.
2. The combination of two waves. The field sits inside D, so the waves of the gluon do not add as the photon's
   do. The rule for D² of a combination is the content of the mass conjecture.
3. Gravity. The connection of gravity is a field of bivectors and its group is the rotor group. The target is
   the wave of that connection in the same form, with the boosts as the units of real fields and no gap.
4. The fields of other groups. The labels of SU(3) and of the rotors are the whole numbers of a field, and those
   of SU(2) are not. The target is the rule that gives a group its field, and the groups whose sum with four
   dimensions is again a sum over the whole numbers of a field.
5. Interacting QED on the 4D mesh. The cell of two sites is solved. The next cases are the cell of four sites,
   where the electron's equation has degree 32, and the partition sum modulo p on the cell of two sites.
6. Real crystal nets. Twenty nets of the RCSR database have been scanned, and 235 more have at most four vertices
   in the cell. The targets are a formula of a second kind for the six constants without one, the 55 fields that
   no net has reached, and the stacked triangular net, five of whose special values belong to no L-function of
   the kinds found so far.
7. The slope formula. The next cases are the special values inside the range of the parameter and the family
   with two zeros.
8. Real materials and a time direction. A band of a material carries the label of the net whose equation it
   follows, and the test is whether materials with one label share a measured curve. A net of three dimensions
   with a step of time is a mesh of four variables, where the new constants occur.

The plan of the search and the dated lists of earlier steps are in [docs/SEARCH.md](docs/SEARCH.md).

## Terminology

| Term | Meaning |
|---|---|
| Step factor | The number X by which a wave is multiplied for one step along a direction of the mesh. The equation contains X + 1/X. |
| L-function | The counts of solutions modulo p, p², p³, … determine a fixed set of numbers for each prime, and the L-function is the product over all primes formed from them. A label such as 15.a or 6.4.a.a identifies its entry in the LMFDB. |
| Frobenius | The map x → xᵖ, read modulo p. It permutes the roots of a polynomial, and the permutation at each prime gives the factor of that prime in the L-function. |
| Character | The diagonal sum of a group element written as an array that does not split into smaller blocks. Its value at 1 is the dimension. For a group that commutes the characters are the roots of unity. |
| Label, norm | The whole numbers that name a character, read as one whole number of a field, and that number times its mirror. |
| Vacuum, ramified prime | The character of dimension 1. Its number is the prime of the field at which the two roots coincide: √−3 in Q(ω) and 1 + i in Q(i). |
| D² | The square of the derivative on a character, a pure number: the norm of the label less the norm of the vacuum, divided by 3 for SU(3) and by 4 for the rotors of 4D. |
| Stretch, turn | The two parts of the logarithm of a number: the logarithm of its size and its angle. |
| Kloosterman sum, Gauss sum | The sum of e^(2πi(ax + b/x)/p), and the sum of a character times e^(2πix/p), over the nonzero x modulo p. |
| Special value, top value | A value of the parameter M at which the equation degenerates, and the largest of them. |
| Return sum | The average of 1/(M − the left side of the equation) over all waves. Its value at a special value is a constant of the system. |
| Zeros at the centre | The order to which an L-function vanishes at the middle of its strip, also called its rank. |
| Conductor | The whole number formed from the primes at which the equation degenerates modulo p. |

## Repository Layout

| Folder | Contents |
|---|---|
| [kb](kb/) | The knowledge base: systems by area of physics ([INDEX.md](kb/INDEX.md)) and by L-function ([LFUNCTIONS.md](kb/LFUNCTIONS.md)), and the counting techniques ([COUNTING.md](kb/COUNTING.md)). |
| [route](route/) | The code that takes a planar system through the method and writes the knowledge base. |
| [mining](mining/) | One folder for each agent run, and the list of pieces found to date ([CARDS.md](mining/CARDS.md)). |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | Scripts ([index](experiments/mesh_lfunction/INDEX.md)), measured results ([NOTES.md](experiments/mesh_lfunction/NOTES.md)), and the approaches that failed ([TRIED.md](experiments/mesh_lfunction/TRIED.md)). |
| [docs](docs/) | The plan of the search ([SEARCH.md](docs/SEARCH.md)), the detailed tables and the earlier sections of this page ([RESULTS.md](docs/RESULTS.md)), and the article [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) with an [interactive figure](docs/lfunction/waves.html). A separate note, [The Intelligence Net](docs/intelligence_net/README.md), treats a model written into matter as a code with costs. |
| [archive](archive/) | Earlier work: hardware from algebras, integer rotors, a learning-cell chip, and two [earlier threads](archive/docs/lfunction_threads.md) of the L-function work. |

```sh
pip install -r requirements.txt       # numpy, scipy, mpmath, sympy, cypari, psycopg2-binary, numba, ase
python3 -m route fetch                # download the RCSR files into data/rcsr (not kept in git)
python3 -m route build                # run every system through the method and rewrite kb/ (about 3 minutes)
python3 -m route check                # rebuild in a scratch folder and report every entry that differs
```

## Citation and Licence

The article is [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf), DOI
[10.5281/zenodo.24902116](https://doi.org/10.5281/zenodo.24902116). It describes the method. The citation is in
[CITATION.cff](CITATION.cff). The licence is MIT, in [LICENSE](LICENSE).
