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

## Computed Systems

The chain is applied to illustrative physical systems, from textbook cases to materials, quantum mechanics and field
theory. In the systems below the extension and the L-function came out of the characters, and the computed values
agree with the known ones. The numbers are those of the full record, [mining/SYSTEMS.md](mining/SYSTEMS.md).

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
| 10 | Graphene, where the bands touch | (ω, ω²) and (ω², ω) | Q(ω) | ζ(s)L(s, χ₋₃) | the bands touch at energy 0; the mean of log\|E\| is 3√3 L(2, χ₋₃)/(4π) = 0.3230659472 | [Castro Neto et al.](https://arxiv.org/abs/0709.1163); [Wu](https://arxiv.org/abs/cond-mat/0303251) |
| 14 | The three cubic crystals: simple, body-centred, face-centred | the translations X, Y, Z, on the surface where the energy is the band edge | Q(√−6), Q(i), Q(ω) | the forms 24.3.h.a, 16.3.c.a, 12.3.c.a of the LMFDB | the constants of Watson: 3√6 L(1)/π = 1.5163860592, 8 L(1)/π = 1.3932039297, 6√3 L(1)/π = 1.3446611832 | [Guttmann](https://arxiv.org/abs/1004.1435) |
| 16 | Particle on a ring, with a constant A = 1/5 | exp(Ikθ) | Q(√5) | ζ(2s) and L(2s, χ₅) | response Σ 1/(k + 1/5)² = 12 ζ(2) + (25/2) L(2, χ₅) = 28.5668513429 | direct solution, 30 digits |
| 17 | Molecule at a half, a third and a quarter of a turn | sin(mα/2)/sin(α/2), m = 2j + 1 | Q(i), Q(ω), Q(√−2) | L(2s, χ₋₄), L(2s, χ₋₃), L(2s, χ₋₈) | the characters are χ₋₄(m), χ₋₃(m), χ₋₈(m), 200 of 200 each; from the half turn, the share of para-hydrogen is 99.82%, 50.62% and 25.07% at 20, 77 and 300 K | [published shares](https://arxiv.org/abs/quant-ph/0509046) 99.81%, 50.47% and 25.06% |
| 23 | SU(3), with D on the group | the labels (a, b) | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) | D² = 4/3 for the quark state and 3 for the gluon state, 13 of 13 characters; the quark state times its mirror is 8 + 1 | [Particle Data Group](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-qcd.pdf) |
| 24 | Rock salt in four dimensions | exp(2πI k·x), k a quaternion, with an alternating sign | the quaternions of Hamilton, an algebra in place of a field | ζ(s)ζ(s − 1), with a changed factor at 2 | the constant of Madelung: 4 ln 2 = 2.7725887222 for the potential 1/r², and 8(5 − 3√2)ζ(½)ζ(−½) = 1.8393990840 for 1/r | direct sum, 31 digits; the closed form of Borwein and Borwein ([Lattice Sum](https://mathworld.wolfram.com/LatticeSum.html)) |
| 25 | Caesium chloride | the same as for rock salt, with the ions of one kind moved by ½(1, 1, 1) | the same | the same | the constant of Madelung, 1.7626747730709883979 | the published 1.762675 |

The triangular grid of resistors was a prediction. The chain gave Q(ω) in place of Q(i) before the resistances were
computed, and 20 of 20 of them followed it. The share of para-hydrogen also uses the measured rotational constant and
the nuclear weights 1 and 3. The mean of log|E| in graphene and the three cubic crystals are taken with hopping
between nearest atoms, as part of the model. The vortex lattice is taken at one unit of field for each vortex.

The fields of the cubic crystals have one explanation. At a fixed energy the characters form a surface, which carries
a pair of elliptic curves. At the band edge the two curves coincide, and the extra symmetry of that curve is the
extension. For the body-centred crystal the pair follows from the characters and an identity of Clausen, and for the
other two it is taken from known theory. The rule predicted the extension at three further energies, 3 of 3: Q(√−2)
for the simple crystal at energy 2, Q(ω) for the face-centred at 0, and Q(√−7) for the body-centred at 64.

Rock salt, the flow past spheres and caesium chloride are taken through the conformal algebra of three dimensions.
A point x is the null vector (1, x, x²), the integer conformal rotors act on these vectors, and their Eisenstein
series has one Fourier coefficient for each character k, with the field Q(√−m) of its shell: 44 of 44 cases. In the
plane the same construction gives the one field Q(i), and in four dimensions a trivial character. In three dimensions
the field changes from shell to shell. The mirror s → 3/2 − s of these sums is Poisson summation over the characters,
the mirror of the Fourier analysis that D defines. It is also the step that gives the transformation of θ in the heat
in a ring, whose action needs a second field, the backward solution, to give the heat equation.

The vortex lattice also carries larger extensions. A rectangle with sides 1 : √2 gives Q(√−2), and its constant is
1.2458150115. The shapes of discriminant −23 give the roots of x³ − x − 1, which Frobenius permutes at 430 of 430
primes, and the group of these permutations does not commute.

The triangular drum and SU(3) share the whole numbers of Q(ω). The squared frequencies of the drum are the norms
a² + ab + b² that label the characters of SU(3), and each mode of the drum divided by the lowest mode is the
character with the same label, 64 of 64 labels.

The extensions form a ladder. A free field carries a small extension of Q, and an interaction stacks further
extensions on it: Q for the photon, one field Q(√D) for a crystal net at a special value of its parameter, Q(i)
for the rotations of spacetime and Q(ω) for the rotations of SU(3).

## Systems Under Test

In these systems one or more steps of the chain are open. Known values that were already reproduced are stated.

| # | System | Derivative D | Known Result to Match | Reached So Far | Open Step |
|---|---|---|---|---|---|
| 9 | Electron in a square crystal | ∇ with the wells of the atoms | the response at energy 5, 0.2540498400 | at each energy the characters form an elliptic curve, 15.a at energy 5, and its L-function twisted by χ₋₄ gives the value | the twist by χ₋₄, read from the value and not yet derived |
| 11 | Kagome crystal | the same | the flat band | the band, with Q(ω); an elliptic curve at a general energy | a published constant at a general energy |
| 12 | Square crystal in a magnetic field | ∇ + A with a constant field | the spectrum of Hofstadter | 6 of 6 fields, with Q(i) where the bands touch; at a general energy the curve of the square crystal | the same as for the square crystal |
| 13 | Ising magnet | the characters of the group Z/2 at each atom | the critical temperature of Onsager, 2.2691853142 | T_c = √2/L(1, χ₈), 25 digits, with Q(√2) | that the transition is unique |
| 15 | Silicon | ∇ with the wells of the atoms | the measured band energies | the numbers of states | the energies |
| 18 | Hydrogen atom | ∇ + A on a spinor, in the form of Hestenes | levels −1/2n² with n² states; the fine structure | both; 21 of 21 [published energies](https://arxiv.org/abs/1506.01885) from Z = 1 to 110, which contain √((j + ½)² − α²) | an L-function for the energies |
| 19 | Oscillator in three dimensions, and bands of light nuclei | D on SU(3) | 1, 3, 6, 10 states per level; the band of ²⁰Ne | the levels, 7 of 7; Q(√2), Q(√5) and Q(√3) at a quarter, a fifth and a sixth of a turn; the spins of the band, 5 of 5 | a published value at a turn; the spacing of the band, 0 of 3 |
| 20 | Photon | ∇ in four dimensions | k² = 0 with two states | both, from the action | a constant to compare with its L-function |
| 21 | Gauge field on a surface | D on SU(2) and SU(3) | the exact partition function as a sum over characters | ζ(2g − 2) for SU(2) with g handles, 20 digits | the surface, which comes from topology |
| 22 | Running of the gluon coupling | ∇ + A | −11n/3 for SU(n) | 11n/3 as a coefficient of D², 7 of 7 groups | the sum over all fields |
| 26 | Gravity: orbits about a Schwarzschild mass | h(∇) + Ω, the derivative of gauge theory gravity in the Painlevé–Gullstrand gauge | the precession of Mercury, 42.98″ per century; the bending of light at the edge of the Sun, 1.75″; the orbits at 3M, 4M and 6M | the orbit equation is an elliptic curve with an L-function: for whole-number turning radii the precession is 2√(r₁r₂) L(E, 1)/q − 2π, q rational, 275 of 275 curves of rank 0; the circular orbits carry the fields Q(√(r(6M − r))), with Q(√2) at 4M, Q(i) at 8M and Q(ω) at 9M and 24M; an orbit with periastron at 6M has complex multiplication by Z[i] | the step from D to the orbits, through waves of short wavelength; measured orbits are matched through the period of the curve and not through an L-value |

A system moves to the first table when its extension and L-function come from the characters and a known value is
matched with no step open. Earlier results on some of these systems, obtained by counting on a mesh, are in
[docs/RESULTS.md](docs/RESULTS.md) and [NOTES.md](experiments/mesh_lfunction/NOTES.md), and the approaches that failed
are in [TRIED.md](experiments/mesh_lfunction/TRIED.md).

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

## Exploration Directions

1. The systems under test, one open step at a time.
2. The partition function and the expectation values of a system, built from the factors of the primes.
3. The gauge field of SU(3) and its extension ladder, described below.
4. Gravity: the spinning (Kerr) mass, whose innermost stable orbit has a Galois group S₄ containing Q(ω), and the derivative of the Kerr field itself.
5. Crystal nets: the 55 fields Q(√D) that no net has reached, and the six constants without a formula.
6. Interacting QED on a cell of four sites of the mesh of four dimensions.
7. Real materials: whether materials with one L-function share a measured curve.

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
archived together on Zenodo. Version 1.3, of 24 December 2026, has the DOI
[10.5281/zenodo.25586002](https://doi.org/10.5281/zenodo.25586002). The DOI
[10.5281/zenodo.24902116](https://doi.org/10.5281/zenodo.24902116) covers all versions and resolves to the
latest. The citation is in [CITATION.cff](CITATION.cff). The licence is MIT, in [LICENSE](LICENSE).
