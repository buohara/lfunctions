# lfunctions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902116.svg)](https://doi.org/10.5281/zenodo.24902116)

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

## The Motivating Example

The motivating example is a gauge field. Its derivative is the geometric covariant derivative, D = ∇ + A. Here
∇ is the geometric derivative of spacetime in the sense of Hestenes, and A is the gauge field, a vector of
spacetime with values in the generators of the group. The field is the square of the derivative, F = D², with
the derivative acting on A:

    F = D² = ∇A + A².

For the photon this is the F = ∇A of Hestenes. The product is geometric, so F holds a scalar part, ∇·A + A·A,
and a bivector part, ∇∧A + A∧A. On a wave f the square of D is D² f = (∇² + 2A·∇) f + F f, so F is the part of
D² that multiplies the wave. The action is the scalar part of F² over spacetime, and the equation that follows
from it is D F = J, which is the equation of the photon, ∇F = J, with D in place of ∇.

D carries two groups of rotations: the rotations of spacetime, from ∇, and the rotations of the gauge group,
from A. Each has its characters, and the chain has the same steps for this field as for an electron on a crystal
net.

| Step | On a Mesh | For a Gauge Field |
|---|---|---|
| Action | A sum over the cells of the mesh of the field against its derivative, with a parameter M that is an energy, a mass or a temperature. | The scalar part of F² over spacetime, with F = D². |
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

## The Table of Systems

The chain is applied to a list of illustrative physical systems. For each one the action is stated, the
derivative D is written out, and the outcome is set against a known computation. The systems run from textbook
cases to lattice materials, quantum mechanics and field theory.

| # | Area | System | Operator D | Known Result to Match | State |
|---|---|---|---|---|---|
| 1 | Mechanics | Ring of N masses and springs | the step along the ring | squared frequencies 2 − 2cos(2πk/N), whose product over the moving modes is N² | reproduced, below |
| 2 | Mechanics | Square drum | ∇ on a square | squared frequencies m² + n², and the number of modes at each | reproduced, below |
| 3 | Mechanics | Triangular drum, after Lamé | ∇ on an equilateral triangle | squared frequencies a² + ab + b²: 3, 7, 12, 13, 19, 21 | reproduced, below |
| 4 | Heat | Heat in a ring, the problem of Fourier | ∇ on a circle | the theta function and its transformation | to run |
| 5 | Electromagnetism | Grid of equal resistors | the derivative of the square net | resistance 1/2 between neighbours and 2/π across a diagonal | reproduced, below |
| 6 | Electromagnetism | Checkerboard of charges, and rock salt | the same, with alternating sign | the closed form of the plane in ζ and L(χ₋₄); the constant of Madelung, 1.7475645946 | the plane reproduced, below |
| 7 | Fluids | Vortex lattice of a superfluid or a superconductor | ∇ + A with constant flux | the constants of Abrikosov, 1.1803 for the square lattice and 1.1596 for the triangular | to run |
| 8 | Fluids | Slow flow past a cubic array of spheres | ∇ on the cubic net | the constant of Hasimoto, 2.837297 | to run |
| 9 | Materials | Electron on the square net | the derivative of the mesh | the band from −4 to 4, and the response at the driven point | in the repository |
| 10 | Materials | Graphene, the honeycomb net | the same, with two sites in the cell | touching bands at 0 and saddle energies at ±1 | the touching bands reproduced, below |
| 11 | Materials | Kagome net | the same, with three sites in the cell | the flat band | in the repository |
| 12 | Materials | Square net in a magnetic field | ∇ + A with constant flux per face | the spectrum of Hofstadter at simple fluxes | half a unit of flux in the repository |
| 13 | Materials | Ising magnet on the square net | the transfer step | the critical temperature of Onsager | in the repository |
| 14 | Materials | The three cubic nets | the derivative of the mesh | the constants of Watson: 1.5163860592, 1.3932039297, 1.3446611832 | in the repository, 3 of 3 to 49 digits |
| 15 | Materials | Silicon, the diamond net | the same | the measured band energies | in the repository |
| 16 | Quantum mechanics | Particle on a ring | ∇ on a circle | levels k², and the sum ζ(2s) | reproduced, below |
| 17 | Quantum mechanics | Rotating molecule | D on SU(2) | levels j(j + 1) with 2j + 1 states | reproduced, below |
| 18 | Quantum mechanics | Hydrogen atom | D on the rotors of four dimensions, after Fock | levels −1/2n² with n² states | to run |
| 19 | Quantum mechanics | Oscillator in three dimensions | D on SU(3) | 1, 3, 6, 10 states per level, and the rotational bands of light nuclei after Elliott | to run |
| 20 | Field theory | Photon | ∇ in four dimensions | k² = 0 | exact algebra |
| 21 | Field theory | Gauge field on a surface | D on SU(2) and SU(3) | the exact partition function as a sum over characters | partly in the repository |
| 22 | Field theory | Gluon field at one loop | D on the mesh of four dimensions | −11n/3, and the constant of Lüscher and Weisz | in the repository |
| 23 | Field theory | Gauge field of SU(3) | D = ∇ + A | D² = 4/3 and 3 on its first characters, and the product of the quark state with its mirror, 8 + 1 | reproduced on the group, below |

The entries marked as in the repository are recorded in [docs/RESULTS.md](docs/RESULTS.md) and in
[NOTES.md](experiments/mesh_lfunction/NOTES.md), and the approaches that failed are in
[TRIED.md](experiments/mesh_lfunction/TRIED.md). The worked case of the gauge field of SU(3) is in the last
section of [docs/RESULTS.md](docs/RESULTS.md).

### Systems Carried Through the Chain

In the following systems the extension and the L-function came out of the characters, and the computed values agree
with the known ones.

| # | System | Characters | Extension | L-Function | Computed Values | Compared With |
|---|---|---|---|---|---|---|
| 1 | Ring of N masses | X with X^N = 1 | Q(ζ_N), ζ_N a root of 1 of order N | the zeta functions of Q(ζ_m), m dividing N | squared frequencies (1 − X)(1 − 1/X) = 2 − 2cos(2πk/N), 59 of 59 rings; their product N², 199 of 199 rings | direct solution; [Miezaki and Tamura](https://arxiv.org/abs/2605.09229) |
| 2 | Square drum | exp(I k·x), k = m + ni | Q(i) | ζ(s)L(s, χ₋₄) − ζ(2s) | squared frequencies m² + n², 16 of 16 levels with their numbers of modes | direct solution with Bessel functions |
| 3 | Triangular drum | exp(I k·x), k = a + b(1 + ω) | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) | squared frequencies 3, 7, 12, 13, 19, 21, …, 16 of 16 levels | [Bérard and Helffer](https://arxiv.org/abs/1503.00117) |
| 5 | Grid of resistors, square | the translations, x = χ(1) and y = χ(i) | Q(i) | L(s, χ₋₄) | 1/2 between neighbours; 1/(2L(1, χ₋₄)) = 2/π = 0.6366197724 across a diagonal | [Cserti](https://arxiv.org/abs/cond-mat/9909120) |
| 5 | Grid of resistors, triangular | the translations, x = χ(1) and y = χ(ω) | Q(ω) | L(s, χ₋₃) | 1/3 between neighbours; 8/3 − 4√3/π = 0.4613510850 at two steps | [Cserti](https://arxiv.org/abs/cond-mat/9909120) |
| 6 | Checkerboard of charges | exp(2πI k·x), with the sign (−1)^(m+n) | Q(i) | ζ(s)L(s, χ₋₄) | energy 4(√2 − 1)ζ(½)L(½, χ₋₄) = −1.6155426267 | direct sum over the charges, 9 digits |
| 10 | Graphene, where the bands touch | (ω, ω²) and (ω², ω) | Q(ω) | ζ(s)L(s, χ₋₃) | the bands touch at energy 0; the mean of log\|E\| is 3√3 L(2, χ₋₃)/(4π) = 0.3230659472 | [Castro Neto et al.](https://arxiv.org/abs/0709.1163); [Wu](https://arxiv.org/abs/cond-mat/0303251) |
| 16 | Particle on a ring, with a constant A = 1/5 | exp(Ikθ) | Q(√5) | ζ(2s) and L(2s, χ₅) | response Σ 1/(k + 1/5)² = 12 ζ(2) + (25/2) L(2, χ₅) = 28.5668513429 | direct solution, 30 digits |
| 17 | Molecule at a half, a third and a quarter of a turn | sin(mα/2)/sin(α/2), m = 2j + 1 | Q(i), Q(ω), Q(√−2) | L(2s, χ₋₄), L(2s, χ₋₃), L(2s, χ₋₈) | the characters are χ₋₄(m), χ₋₃(m), χ₋₈(m), 200 of 200 each; from the half turn, the share of para-hydrogen is 99.82%, 50.62% and 25.07% at 20, 77 and 300 K | [published shares](https://arxiv.org/abs/quant-ph/0509046) 99.81%, 50.47% and 25.06% |
| 23 | SU(3), with D on the group | the labels (a, b) | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) | D² = 4/3 for the quark state and 3 for the gluon state, 13 of 13 characters; the quark state times its mirror is 8 + 1 | [Particle Data Group](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-qcd.pdf) |

The triangular grid of resistors was a prediction. The chain gave Q(ω) in place of Q(i) before the resistances were
computed, and 20 of 20 of them followed it. The share of para-hydrogen also uses the measured rotational constant and
the nuclear weights 1 and 3. The mean of log|E| in graphene is taken with hopping between nearest atoms. The full
record of the 23 systems, with the cases that have a gap or stopped, is in [mining/SYSTEMS.md](mining/SYSTEMS.md).

Two rows share an extension. The squared frequencies 3, 7, 12, 13 of the triangular drum are the norms
a² + ab + b² that label the characters of SU(3), so the two systems share the whole numbers of Q(ω). Each mode of
the drum divided by the lowest mode is the character of SU(3) with the same label, 64 of 64 labels. The
oscillator in three dimensions has SU(3) as its group, with (N + 1)(N + 2)/2 states at level N.

The extensions form a ladder. A free field carries a small extension of Q, and an interaction stacks further
extensions on it: Q for the photon, one field Q(√D) for a crystal net at a special value of its parameter, Q(i)
for the rotations of spacetime and Q(ω) for the rotations of SU(3).

The columns are filled in this order.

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

## Exploration Directions

1. The table of systems above, one pass of its columns at a time.
2. The partition function and the expectation values of a system, built from the factors of the primes.
3. The gauge field of SU(3) and its extension ladder, described below.
4. Crystal nets: the 55 fields Q(√D) that no net has reached, and the six constants without a formula.
5. Interacting QED on a cell of four sites of the mesh of four dimensions.
6. Real materials: whether materials with one L-function share a measured curve.

The plan of the search is in [docs/SEARCH.md](docs/SEARCH.md).

### The Gauge Field of SU(3) and Its Extension Ladder

The gauge field of SU(3) was the first system explored, and the chain has been carried furthest on it. Its two
groups of rotations give two extensions of Q, and the two together give a third.

```
                      Q(i, ω)                 the 12th roots of 1: both rotations together
                    /    |    \
                Q(i)   Q(√3)   Q(ω)
           rotations   stretch   rotations
          of spacetime            of SU(3)
                    \    |    /
                         Q                    the gauge choices
```

The results below are measured on one copy of the group.

| Result | Evidence |
|---|---|
| Each character of SU(3) is a whole number of Q(ω). The label (a, b) is the number a + b(1 + ω), with norm a² + ab + b². The character of dimension 1, the vacuum, is √−3, the prime at which the two roots coincide. | exact algebra |
| Frobenius at p leaves ω in place where p = 1 modulo 3 and sends it to ω² where p = 2 modulo 3. The factors of the primes multiply to ζ(s) L(s, χ₋₃). | 166 of 166 primes |
| The gauge choices are the rational numbers times the units, where the character vanishes. The states are the whole numbers that are not rational. | 3,720 of 3,720 |
| A possible mass gap. The characters that the centre of the group leaves alone are √−3 times a whole number β, and on them D² = norm(β) − 1. The norms run 1, 3, 4, 7. No number has norm 2, because 2 stays prime in Q(ω), and the number of norm 3 is rational and so gauge. The first state above the vacuum is the character of dimension 8, which is the gluon's, at D² = 3. | 8,100 of 8,100 labels for the centre; 2,700 of 2,700 for D² |
| The rotations of spacetime give the same structure in Q(i). The vacuum is 1 + i, D² = (norm − 1)/2, and the bivector lies at D² = 2. | 4,050 of 4,050 |
| The two extensions together are Q(i, ω), the field of the 12th roots of 1, which holds √3 = −i · √−3. A wave on its numbers has three whole numbers as frequencies: j₄ for the turns of spacetime, j₃ for the turns of SU(3), and N for a stretch. Frobenius at p is p modulo 12, and the waves are the triples with N + j₄ + j₃ even. | 149 of 149 numbers; 44 of 44 cases |
| The sums of D over its characters at one class are the forms η(4z)⁶ for the rotations of spacetime and η(3z)⁸ for SU(3). Their entries at each prime multiply into one wave of Q(i, ω). | 2,500 of 2,500 terms for each; 365 of 365 primes |
| The product of two characters shifts the whole number of one by each term of the other. The terms of the character of dimension 3 are 1, ω and ω². | 625 of 625 pairs of labels |

By hand, the gap: the vacuum is √−3 times 1, with D² = 1 − 1 = 0, and the gluon's character is √−3 times 2,
with D² = 4 − 1 = 3. Between them no whole number of Q(ω) has norm 2, and the number of norm 3 gives √−3 times
√−3 = −3, which is rational and so gauge.

The gap of 3 is a statement about D on one copy of the group. Whether it is the gap of the field in four
dimensions is open. The test is the seven ratios of states measured in simulations of the gluon field. The full
record is in the last section of [docs/RESULTS.md](docs/RESULTS.md).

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
