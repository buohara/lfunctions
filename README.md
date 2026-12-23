# lfunctions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902116.svg)](https://doi.org/10.5281/zenodo.24902116)

This repository studies the L-functions of physical systems. The guiding conjecture is an extended periodic
table: the L-functions of physical systems classify those systems, as the shells classify the elements and the
gauge groups classify the particles, and the table continues into regimes that the known tables do not cover,
such as gluon fields, Feynman diagrams and meshes of four and more dimensions. The purpose is to find and classify
these L-functions in support of materials research.

The table has a first structure. At a special value of its parameter, a crystal net of three dimensions belongs
to one number field Q(√D) with D negative, and its L-function is built from the arithmetic of that field. The
simple cubic net belongs to Q(√−2) at M = 2 and to Q(√−6) at M = 6. A theorem of Schütt lists the fields that can
carry an L-function of this kind with whole-number coefficients: there are 65. The nets counted so far occupy 10
of them. In four variables no single field remains. Each prime ℓ brings a field of its own, with a group of 2-by-2
matrices, and a half-turn photon value on one plane of the 4D mesh raises this to matrices of 8 and 10 rows.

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
and that the constants and transitions of each system are read from its L-functions. The periodic table orders
the elements by the representations of the rotation group, which are the shells. The standard model orders the
particles by the representations of its gauge groups. An L-function is likewise attached to a representation, and
the conjecture extends the same format to plasmas, nuclear matter, the electroweak and strong fields, gravity and
model theories on a mesh of five dimensions.

The table is ordered by the geometry of a system and by its group. The dimension of the mesh determines how many
numbers each prime contributes, and a group with one of its representations determines an equation: the trace of
an element of SU(2) is the step X + 1/X of the meshes used here. An entry of the table is a family, which is an
equation together with its parameter.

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

The conjecture has eight parts, which are tested separately. The evidence for each part is given in full in
[docs/RESULTS.md](docs/RESULTS.md).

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

The table has three columns so far, all read from the L-function of a system at a special value of its parameter.

| Zeros at the centre | Constants of the system | Systems |
|---|---|---|
| 0 | Every constant is a value of the L-function. | The 4D mesh at its top value, and the nets of two and three dimensions of the first scan (29 of 29 special values). |
| 1 | One new constant, tied to the slope of the L-function at its centre. | 18 systems: the gluon surface, the four-loop Feynman diagram, 12 hypergeometric families and 4 further cells. |
| 2 | Two new constants are expected. One derivative does not give them. | One family, with the L-function 864.4.a.a. |

The new constants tied to a zero occur only in four variables. This is the first measured structure of the kind
the conjecture describes: one that the regimes beyond ordinary matter have and the nets of ordinary crystals do not.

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
are in [docs/SEARCH.md](docs/SEARCH.md).

For a system with a force the steps do not commute, T_μ T_ν = F_μν T_ν T_μ, and the count needs a new form. The
form under test is the gear form: the photon is a gear on every face, a gear with N teeth is an N-th root of 1,
and a cell of N sites is the steps written as arrays of N rows. The problem unrolls into ordinary polynomials over
a tower of fields, one layer for each rung ℓ, ℓ², ℓ³ of teeth. The conjecture is that this ladder is of the kind
Iwasawa studied and that one object governs every rung. The predicted ladders and what would refute them are in
[docs/SEARCH.md](docs/SEARCH.md).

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

The worked examples of this form are in [docs/SEARCH.md](docs/SEARCH.md).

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

[docs/SEARCH.md](docs/SEARCH.md) holds the dictionary and the cases by hand. A reading of these sums on one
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
pure numbers and carry no scale. The formulas are in [NOTES.md](experiments/mesh_lfunction/NOTES.md).

## Results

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
[vacuum_polarization.py](experiments/mesh_lfunction/vacuum_polarization.py) and
[asymptotic_freedom.py](experiments/mesh_lfunction/asymptotic_freedom.py).

**The free energy in a fixed gear (21 December 2026).** A cell with its step factors left free is the whole mesh,
so the electron's free energy in a fixed gear is the mean of the logarithm of the cell's equation P over a torus.
In the two cases where the L-function of P = 0 is known, the mean is a value of that L-function. On the square
net with 2 teeth on every face at energy 3, the count modulo p gives the curve 15.a and the mean is 6 L'(15.a, 0).
On the flat 4D mesh the mean is 12 L'(6.4.a.a, 0) + (14/3) ζ(3)/π² for each of its two copies. The curvature of
the mean in the gear is the vacuum polarization, to 8 digits. The 4D mesh with a gear of 2 teeth gives a new
number, 3.9124443414966574754…, whose L-function is the next target. The script is
[mahler_check.py](experiments/mesh_lfunction/mahler_check.py).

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
| The six rows that follow were computed with the hopping alone, without the plane term. They describe a particle with charge and no spin, and they are kept as results on that equation. In the row on the group of a family this concerns the photon values and not the cells. | [TRIED.md](experiments/mesh_lfunction/TRIED.md) |
| A photon value q on one plane of the 4D mesh makes the two steps of the plane fail to commute: X₁X₂ = qX₂X₁. With q an N-th root of 1, the special values lie in fields of roots of 1 for N = 2, 3 and 4, and from N = 5 on their groups do not commute. | 8 of 8 factors for N = 2, 3, 4; N = 1 to 12 computed. |
| With q = −1 the L-functions of two numbers per prime are gone. Each special value carries one piece of 6 or 8 numbers per prime (two of 4 at M = 0), and adjoining roots of 1 does not split it. A general M carries 10, the order of the differential equation of the return sum. | 7 special values at the primes 11 to 31. The method returns 12.4.a.a exactly on the plain mesh, at 7 of 7 primes. |
| The constants of the mesh with q = −1. The return sum at the seven special values is known to 45 digits or more: 1.3978079061… at the top value M = 4 + 2√2, against 1.2394671218… without q. The number of states per unit of energy at the centre falls from 0.1436737 to 0.1146606. None of the constants is a combination of values of the forms of weight 4 of level 2^a 3^b up to 200. | 0 of 12 constants with a formula; 3 of 3 formulas recovered on the plain mesh in the same run. |
| The group of a family does not follow the force group. The spread of the numbers per prime over M has the moments 1, 3, 15 of the full symplectic group for the mesh with a photon value of order 2, 3 and 4 (10, 18 and 26 numbers per prime) and for cells that carry SU(2), SU(3), SU(4) and SU(5). The plain 4D mesh at any M is one piece of 4 numbers and the square-net curve at the same M, times p. | 10 of 10 systems; 39,000 values of M at primes from 2003 to 8009 for the photon values. The gluon surface is not among them. |
| The electron and a free photon value g, counted together on the smallest cell, with c the strength of the photon's own term. The photon value becomes one more direction of a net, which at c = 0 is the net cds. The special values are exact functions of c, and two kinds exist only with the force on: M = −2c − 1/(4c) + {2, 0, −2}, and the roots of a polynomial of degree 4 with group S4, x⁴ − 12x³ + 40x² + 96x − 688 at c = 1. The new levels are born and merge at three strengths: c = √2/8, 1/4 and (1 + √5)/8. | Formulas: 38 of 38 special values found by a direct search. Thresholds: 10 of 10 strengths. S4: 8 of 8 strengths. One cell with one photon value. |
| The electron and three free photon values on a two-site cell of the 4D mesh, one value for each plane through the direction of the two sites. The cell is solved exactly: each plane sits at one point of its cubic or at a corner, with one parameter shared by the planes. The special values are roots of polynomials of degree 1, 2, 3, 4, 5 and 10. Every polynomial of degree above 2 has the full symmetric group, up to S10, and the square roots are √2, √5 and √10. | 59 of 59 polynomials over four strengths. 60 of 60 special values found by a direct search are on the list. The three remaining planes carry no value on this cell. |
| The knowledge base holds 114 planar systems with 128 distinct L-functions of the LMFDB, and 15 of these occur in more than one area of physics. | [kb/INDEX.md](kb/INDEX.md) |

The pieces of L-functions found to date are listed in [mining/CARDS.md](mining/CARDS.md): 663 pieces, of which
233 have a label in the LMFDB. The full table of results is in [docs/RESULTS.md](docs/RESULTS.md), the dated
record of every measurement is in [NOTES.md](experiments/mesh_lfunction/NOTES.md), and the approaches that failed
are in [TRIED.md](experiments/mesh_lfunction/TRIED.md).

## Exploration Directions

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

The plan of the search and the dated lists of earlier steps are in [docs/SEARCH.md](docs/SEARCH.md).

## Terminology

| Term | Meaning |
|---|---|
| Step factor | The number X by which a wave is multiplied for one step along a direction of the mesh. The equation contains X + 1/X. |
| L-function | The counts of solutions modulo p, p², p³, … determine a fixed set of numbers for each prime, and the L-function is the product over all primes formed from them. A label such as 15.a or 6.4.a.a identifies its entry in the LMFDB. |
| Kloosterman sum | The sum of e^(2πi(ax + b/x)/p) over the nonzero x modulo p. It is the transform of the count for one direction of the mesh. |
| Special value, top value | A value of the parameter M at which the equation degenerates, and the largest of them. |
| Return sum | The average of 1/(M − the left side of the equation) over all waves. Its value at a special value is a constant of the system. |
| Card, twisted card | One piece of an L-function that does not decompose further, and the same piece multiplied prime by prime by the character of a singular point. |
| Zeros at the centre | The order to which an L-function vanishes at the middle of its strip, also called its rank. |
| Conductor | The whole number formed from the primes at which the equation degenerates modulo p. |
| Frame, per frame | A change of frame replaces every constant step A by g A g⁻¹. A count per frame is the number of settings divided by the number of elements of the group. |
| Character | The diagonal sum of a group element written as an array that does not split into smaller blocks. Its value at 1 is the size of the array. For a group that commutes the characters are the roots of unity. |

## Repository Layout

| Folder | Contents |
|---|---|
| [kb](kb/) | The knowledge base: systems by area of physics ([INDEX.md](kb/INDEX.md)) and by L-function ([LFUNCTIONS.md](kb/LFUNCTIONS.md)), and the counting techniques ([COUNTING.md](kb/COUNTING.md)). |
| [route](route/) | The code that takes a planar system through the method and writes the knowledge base. |
| [mining](mining/) | One folder for each agent run, and the list of pieces found to date ([CARDS.md](mining/CARDS.md)). |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | Scripts ([index](experiments/mesh_lfunction/INDEX.md)), measured results ([NOTES.md](experiments/mesh_lfunction/NOTES.md)), and the approaches that failed ([TRIED.md](experiments/mesh_lfunction/TRIED.md)). |
| [docs](docs/) | The plan of the search ([SEARCH.md](docs/SEARCH.md)), the detailed tables ([RESULTS.md](docs/RESULTS.md)), and the article [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) with an [interactive figure](docs/lfunction/waves.html). A separate note, [The Intelligence Net](docs/intelligence_net/README.md), treats a model written into matter as a code with costs. |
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
