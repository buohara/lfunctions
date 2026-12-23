# lfunctions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902116.svg)](https://doi.org/10.5281/zenodo.24902116)

This repository attaches L-functions to physical systems and arranges the systems in an extended periodic table.
One chain runs through all of it.

```
system ─► derivative D ─► characters ─► numbers of an extension of Q ─► Frobenius at each prime ─► L-function ─► entry of the table
```

A system is defined by its derivative D. The solutions of D f = 0 are its characters, which are its kinds of
oscillation. The characters are algebraic numbers, and they lie in a field extension of the rational numbers Q.
Frobenius, x → xᵖ, permutes those numbers at each prime p, and the L-function is the record of the permutations.
The extension and the L-function place the system in the table, as the shells place an element, and the
constants of the system are read from them.

The main entry is the gauge field of SU(3) in four dimensions. Its waves are exponentials whose frequencies are
built from the rotations of four dimensions and the characters of SU(3) taken together, and they lie in the
extension Q(i, ω).

The work is numerical. Each identity is reported with its digits, and each rule with the cases tested.

## The Central Picture

The chain has the same steps for an electron on a crystal net and for a gauge field.

| Step | On a Mesh | For a Gauge Field |
|---|---|---|
| Derivative | The derivative of the mesh. | The geometric covariant derivative: the derivative of spacetime with the connection of the group. |
| Characters | The step factors: a wave is multiplied by X for each step along a direction. They are the characters of the translations. | The characters of the group, with labels such as (a, b) for SU(3). |
| Numbers | The solutions of one equation in the step factors, (X₁ + 1/X₁) + … + (Xₙ + 1/Xₙ) = M, with M an energy or a mass. | The whole numbers of an extension: Q(i) for the rotations of four dimensions, Q(ω) for SU(3). |
| Frobenius | The count of the solutions modulo p, which is the number of solutions that Frobenius leaves in place. | The permutation of the roots: i goes to ±i, and ω to ω or ω². |
| L-function | Identified in the LMFDB, the public database, by a label such as 15.a. One that is absent is recorded as new. | Built from the factors that Frobenius gives, such as ζ(s) L(s, χ₋₃). |
| Constants | Values of the L-function at whole numbers s, compared with direct sums on the mesh. | D² of each state, a pure number, and the ratios of the masses. |

A gauge field brings two further pieces: the bivectors of spacetime, and the rotors that the numbers generate.
The four pieces together are the account of a gauge field.

| Piece | Content | For SU(3) in Four Dimensions |
|---|---|---|
| Characters | The solutions of D f = 0 on the group. They are the kinds of oscillation, and every wave is built from them. | The labels (a, b): the vacuum (1, 1), the quark state (2, 1), the gluon state (2, 2). |
| Bivectors of spacetime | The generators of rotations and boosts. The volume element I turns a bivector into its dual and squares to −1, so it is the "i" of a wave. | The photon wave is F = f exp(I k·x). |
| Algebraic numbers | Each character is a whole number of a field extension of Q. Frobenius, x → xᵖ, permutes the roots of the extension at each prime. The gauge choices are the numbers built from primes, which are the numbers of Q. The states are the numbers outside Q. | The rotations of four dimensions give Q(i), with i = I a root of x² + 1. The characters of SU(3) give Q(ω), with ω a root of x² + x + 1. |
| Rotors | A number of the extension is an exponential, exp(stretch + I · turn), which is the form of a rotor. A wave is a rotor, and its frequencies are whole numbers that count turns. | The gluon wave lives in Q(i, ω) and has three frequencies: one for the turns of four dimensions, one for the turns of SU(3), and one for a stretch that appears only when the two are taken together. |

```
                      Q(i, ω)                         the gluon wave
                    /    |    \
                Q(i)   Q(√3)   Q(ω)
           rotations   stretch   characters
        of four dimensions       of SU(3)
                    \    |    /
                         Q                            the gauge choices
```

The extension Q(i, ω)/Q is the field of the 12th roots of 1. It has degree 4, and it holds a number that neither Q(i) nor Q(ω) has: √3 = −i · √−3,
with √−3 = 2ω + 1. Its Galois group is {1, 5, 7, 11} under multiplication modulo 12, and Frobenius at a prime p
is p modulo 12. Each of the three middle fields is the part that one element keeps: 5 keeps Q(i), 7 keeps Q(ω)
and 11 keeps Q(√3). Each step of the chain has a case that can be checked by hand.

| Statement | By Hand |
|---|---|
| A gauge choice is invisible. | The number 6 = 2 · 3 has the size 6 among the real numbers, 1/2 at the prime 2, 1/3 at the prime 3 and 1 at every other prime. The product is 1. |
| Frobenius permutes the roots. | Modulo 5, 2² = −1, so I is a number and stays. Modulo 3 no number squares to −1, and I goes to −I. Modulo 7, 2³ = 1, so ω is a number and stays. Modulo 5 it is not, and ω goes to ω². |
| A number is a rotor. | 2 − i = exp(0.8047 − 0.4636 I): the stretch is ½ log 5 and the turn is −0.4636. |
| A state has a mass. | A state the centre leaves alone is the vacuum times a number β, and its D² is norm(β) − 1. No number of Q(ω) has norm 2, because Frobenius at 2 swaps ω and ω². The first state above the vacuum is the gluon state, at D² = 3. |

## The Extended Periodic Table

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

[![The extended table so far: one tile for each L-function, with the systems that carry it](docs/table.png)](docs/table.html)

The table has three columns so far, by the number of zeros of the L-function at its centre.

| Zeros at the Centre | Constants of the System | Systems |
|---|---|---|
| 0 | Every constant is a value of the L-function. | The 4D mesh at its top value; the nets of two and three dimensions (29 of 29). |
| 1 | One new constant, tied to the slope of the L-function at its centre. | 18 systems, among them the gluon surface and the four-loop Feynman diagram. |
| 2 | Two new constants are expected. | One family, with the L-function 864.4.a.a. |

The new constants occur only in four variables. This is the first measured structure that the regimes beyond
ordinary matter have and ordinary crystals do not.

## Example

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

## The Gauge Field of SU(3)

The main entry is the gauge field of SU(3). Here the chain is read from D itself, with no mesh, and each of the
four pieces has its own part below.

### Characters as Algebraic Numbers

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

### Frobenius and the Primes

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

The primes also generate the gauge choices, with the primes as the points of the field.

| | Field | Gauge Choice | Unchanged by It |
|---|---|---|---|
| Photon | a number at every prime | one rational number, 2^a 3^b 5^c ⋯, applied at all of them | the product of the sizes |
| SU(3) | a group element at every prime | one group element with rational entries | the waves |

### Bivectors and the Volume Element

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
| What it gives | k² = 0 | k² = D² of the colour state |

The last entry is the conjecture for the mass.

### Rotors and the Frequencies of the Wave

A rotor of spacetime is exp(b (stretch + I · turn)/2), with b a unit bivector. The stretch is the boost and the
turn is the rotation. Every number of Q(i, ω) has this form.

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

### The Mass Gap

The norms of β run 1, 3, 4, 7, 9, 12, 13.

| Norm of β | State | D² | Reason |
|---|---|---|---|
| 1 | the vacuum | 0 | |
| 2 | none | | Frobenius at 2 swaps ω and ω², so no number has norm 2 |
| 3 | gauge | | √−3 squared is 3 times a unit, which is rational |
| 4 | the gluon state, of dimension 8 | 3 | 2 times the vacuum |
| 7 | two states of dimension 10 | 6 | a prime over 7 times the vacuum |

The mass gap of D on SU(3) is 3. The photon has no gap because its field is Q: every number is rational, so
every number is gauge. Mass is what the rational numbers do not reach.

The rotors of four dimensions give the same structure in Q(i), the field of I.

| | Rotors of 4D | SU(3) |
|---|---|---|
| Field | Q(i) | Q(ω) |
| The vacuum | 1 + i, the prime over 2 | √−3, the prime over 3 |
| Gauge | the rational numbers | the rational numbers |
| D² of the vacuum times a number of norm n | (n − 1)/2 | n − 1 |
| First states | the vector at 3/2, the bivector at 2 | the gluon state at 3 |

In four dimensions the gluon is the bivector with the gluon state of SU(3), at D² = 2 + 3 = 5.

D² is a pure number. As with the lines of hydrogen, the whole numbers give the ratios and one unit comes from
measurement. Simulations of the gluon field (Athenodorou and Teper, 2021) give seven states above the gap, at
1.437, 1.549, 1.720, 1.781, 1.856, 1.994 and 2.135 times the gap. These ratios are the test.

### The Sums of D Over Its States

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

The two sums join into one wave of Q(i, ω). With S(p) the entry of the wave (N, j₄, j₃) = (0, 1, 1)
at p, times p^(5/2),

    S(p) = ½ × (entry of η(12z)²) × (entry of η(4z)⁶) × (entry of η(3z)⁸)

at 365 of 365 primes below 2,500. By hand, S(13) = ½ (−2)(10)(−70) = 700. The same construction for SU(2) stays
in Q(i), so the extension Q(i, ω) belongs to SU(3) with four dimensions (`TRIED.md`).

## Conjectures

### The Extended Periodic Table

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

### Field Extensions

A free field carries a small extension of Q, and an interaction stacks further extensions on it. The gauge
choices are the numbers of Q, the states are the numbers outside Q, and the mass of a state is read from its
norm. The entries above are the cases so far: Q for the photon, Q(√D) for a crystal net, Q(ω) for SU(3) and
Q(i, ω) for SU(3) in four dimensions.

### The Gauge Field

| Conjecture | Statement | Support |
|---|---|---|
| The points | The points of the field are the primes: a field is a number at every prime, and a gauge choice is one number built from primes, read at all of them. | The product of the sizes of a rational number is 1. |
| The wave | Every gluon wave is a rotor, a constant piece times an exponential in I and ω, and one number of Q(i, ω) stands behind it at every prime. | The rule for the three parts (44 of 44); the join of the two sums (365 of 365). |
| The mass | The square of the mass of a wave is D² of its state. | The gap at 3. The seven measured ratios are the test. |
| Confinement | The centre leaves a state alone exactly where its number is divisible by the vacuum's number √−3. | 8,100 of 8,100 labels. |
| Asymptotic freedom | The running and the gap come from one function. For SU(3), η(3z)⁸ has weight 4 and leading power 1/3, and 4 − 1/3 = 11/3, the coefficient of the running. | The equality holds at dimension 8 alone. |
| Gravity | The connection of gravity is a field of bivectors, so its group is the rotor group, with labels in Q(i). A boost that keeps whole numbers is a unit of a real field: (x, y) → (2x + 3y, x + 2y) keeps x² − 3y². | The sum η(4z)⁶. The graviton has no gap, which the boosts must explain. |

## Results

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
| The knowledge base holds 114 planar systems with 128 L-functions of the LMFDB, 15 of them shared between areas of physics. 663 pieces are listed, 233 with a label. | [kb/INDEX.md](kb/INDEX.md), [mining/CARDS.md](mining/CARDS.md) |

The full tables are in [docs/RESULTS.md](docs/RESULTS.md), every measurement is in
[NOTES.md](experiments/mesh_lfunction/NOTES.md), and the approaches that failed are in
[TRIED.md](experiments/mesh_lfunction/TRIED.md).

## Exploration Directions

1. The ratios of the gluon's states. The states with no colour are combinations of gluons, told apart by their
   rotor labels. Their D² is set against the seven measured ratios.
2. The combination of two waves. The field sits inside D, so gluon waves do not add as photon waves do.
3. Gravity. The target is the wave of the connection in the same form, with boosts as units of real fields and
   no gap.
4. The fields of other groups. SU(3) and the rotors have a field, and SU(2) does not. The target is the rule.
5. Interacting QED on a cell of four sites of the 4D mesh.
6. Crystal nets: the 55 fields no net has reached, and the six constants without a formula.
7. The slope formula for the family with two zeros.
8. Real materials: whether materials with one label share a measured curve.

The plan of the search is in [docs/SEARCH.md](docs/SEARCH.md).

## Background

A statistical model has a partition function, and the model changes phase where that function diverges or
vanishes. For some models the partition function is a zeta function or an L-function, with s as the inverse
temperature: ζ(s) for the system of Bost and Connes, and ζ(s − 1)/ζ(s) for the spin chain of Knauf. The free
energies of several planar models are values of L-functions. Kapustin and Witten derived the geometric Langlands
programme from a gauge theory of four dimensions. A literature search on 18 December 2026 found no prior use of
L-functions to classify materials or their phases.

## Terminology

| Term | Meaning |
|---|---|
| Character | The trace of a group element in one of its representations. Its value at 1 is the dimension. |
| Bivector, volume element | A bivector is a directed plane, the generator of a rotation or a boost. The volume element I is the product of the four directions of spacetime. |
| Rotor | The exponential of a bivector. It rotates or boosts what it acts on. |
| Frobenius | The map x → xᵖ, read modulo p. It permutes the roots of a polynomial, and the permutation gives the factor of the prime. |
| L-function | The product over all primes of the factors that Frobenius gives. A label such as 15.a identifies its entry in the LMFDB. |
| Field extension | A field made from Q by adding the roots of a polynomial: Q(i) adds a root of x² + 1, Q(ω) a root of x² + x + 1, and Q(i, ω) both. |
| Label, norm | The whole numbers that name a state, read as one number of a field, and that number times its mirror. |
| Vacuum | The state of dimension 1. Its number is the prime where the two roots coincide: √−3 in Q(ω), 1 + i in Q(i). |
| Quark state, gluon state | The states of SU(3) of dimension 3 and 8, with the labels (2, 1) and (2, 2). |
| D² | The square of the derivative on a state, a pure number. |
| Stretch, turn | The two parts of the logarithm of a number: the logarithm of its size and its angle. |
| Frequency | A whole number in the exponent of a wave, which counts turns or stretches. |
| Step factor | The number X by which a wave is multiplied for one step along a direction of a mesh. |
| Special value | A value of the parameter M at which the equation of a mesh degenerates. |
| Conductor | The whole number formed from the primes at which the equation degenerates modulo p. |

## Repository Layout

| Folder | Contents |
|---|---|
| [kb](kb/) | The knowledge base: systems by area of physics ([INDEX.md](kb/INDEX.md)) and by L-function ([LFUNCTIONS.md](kb/LFUNCTIONS.md)), and the counting techniques ([COUNTING.md](kb/COUNTING.md)). |
| [route](route/) | The code that takes a planar system through the chain and writes the knowledge base. |
| [mining](mining/) | One folder for each agent run, and the list of pieces found to date ([CARDS.md](mining/CARDS.md)). |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | Scripts ([index](experiments/mesh_lfunction/INDEX.md)), measured results ([NOTES.md](experiments/mesh_lfunction/NOTES.md)), and the approaches that failed ([TRIED.md](experiments/mesh_lfunction/TRIED.md)). |
| [docs](docs/) | The plan of the search ([SEARCH.md](docs/SEARCH.md)), the detailed tables and the earlier sections of this page ([RESULTS.md](docs/RESULTS.md)), and the article [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) with an [interactive figure](docs/lfunction/waves.html). A separate note, [The Intelligence Net](docs/intelligence_net/README.md), treats a model written into matter as a code with costs. |
| [archive](archive/) | Earlier work: hardware from algebras, integer rotors, a learning-cell chip, and two [earlier threads](archive/docs/lfunction_threads.md) of the L-function work. |

```sh
pip install -r requirements.txt       # numpy, scipy, mpmath, sympy, cypari, psycopg2-binary, numba, ase
python3 -m route fetch                # download the RCSR files into data/rcsr (not kept in git)
python3 -m route build                # run every system through the chain and rewrite kb/ (about 3 minutes)
python3 -m route check                # rebuild in a scratch folder and report every entry that differs
```

## Citation and Licence

The article is [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf), and the article and the code are
archived together on Zenodo. Version 1.2, of 23 December 2026, has the DOI
[10.5281/zenodo.25581588](https://doi.org/10.5281/zenodo.25581588). The DOI
[10.5281/zenodo.24902116](https://doi.org/10.5281/zenodo.24902116) covers all versions and resolves to the
latest. The citation is in [CITATION.cff](CITATION.cff). The licence is MIT, in [LICENSE](LICENSE).
