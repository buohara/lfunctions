# lfunctions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24902116.svg)](https://doi.org/10.5281/zenodo.24902116)

This repository attaches L-functions to physical systems. The method is constructive: it starts from the group of a
system and the number of directions the group acts on, and proceeds along one chain.

```
(G, d) ─► metric ─► W, its Cauchy formula ─► Frobenius ─► L-function ─► constant
```

| Step | Content |
|---|---|
| 1. (G, d) | G is the group of the system, and d is the number of directions it acts on. |
| 2. Metric | The squared length of d directions that G leaves unchanged. When G does not split the directions there is exactly one, up to scale. |
| 3. W | The Cauchy formula of that metric, in the geometric product of Hestenes. The metric is its denominator. Its boundary gives the waves of the system, and its residues give algebraic numbers. |
| 4. Frobenius | The map x → xᵖ permutes those numbers at each prime p. |
| 5. L-function | The permutations generate an L-function. |
| 6. Constant | The values of W and of the L-function are set against the known constants of the system. |

The conjecture is that the chain can be carried out for a physical system given by its group and its dimension. In
Langlands' correspondence Frobenius is the Galois side and the waves are the harmonic side. The conjecture concerns
one system at a time, and it makes no claim that systems or forces are unified.

The work is numerical. Each identity is reported with its digits, and each rule with the cases tested. The chain is
described in full, with the way a standard equation is translated into it, in [docs/CHAIN.md](docs/CHAIN.md).

## Example: Rotations in Three Dimensions and the Spherical Harmonics

This case runs through every step by hand. The inputs are three directions and their rotations. The full derivation is
in [docs/CHAIN.md](docs/CHAIN.md), and it is the model for the write-up of every system.

**1. (G, d).** G is all the rotations about one centre, and d = 3, with coordinates (s, t, u). Two of its motions are a
quarter turn, (s, t, u) → (−t, s, u), and a third of a turn, (s, t, u) → (u, s, t).

**2. Metric.** A squared length is a sum of the products s², t², u², st, tu and su. The quarter turn done twice changes
the sign of tu and su, so they are absent. The third of a turn carries tu to st, so st is absent, and it moves s², t² and
u² in a cycle, so they have equal weight. The metric is s² + t² + u².

**3. W.** The letters e₁, e₂, e₃ of the three directions are defined by v² = s² + t² + u² for v = se₁ + te₂ + ue₃. This
gives e₁e₂ = −e₂e₁, and I = e₁e₂e₃ has I² = −1. The Cauchy formula is v⁻¹ = v/v², which in space is W = x/|x|³. Its
residues sit where the metric is 0, and there (s + It)(s − It) = −u². Replacing each such pair by −u² leaves 2l + 1
products in degree l. They are the spherical harmonics.

| l | Products Left on the Residues | How Many |
|---|---|---|
| 0 | 1 | 1 |
| 1 | s + It, u, s − It | 3 |
| 2 | (s + It)², (s + It)u, u², (s − It)u, (s − It)² | 5 |

**4. Frobenius.** A turn by the angle θ about u multiplies the harmonics of degree l by powers of a root of 1. With
y = cos(θ/2) + I sin(θ/2) and m = 2l + 1, they add to (yᵐ − y⁻ᵐ)/(y − y⁻¹). When m is a prime p, the numerator is the
denominator after y → yᵖ. The harmonics of dimension p therefore record what Frobenius at p does to y − y⁻¹. For a half
turn this is 2I: the three harmonics of degree 1 add to −1, and I³ = −I; the five of degree 2 add to 1, and I⁵ = I.

**5. L-function.** On the unit sphere W multiplies the harmonics of dimension m by 2π/m. Applied s times under a half
turn, it gives (2π)ˢ (1 − 1/3ˢ + 1/5ˢ − 1/7ˢ + …) = (2π)ˢ L(s, χ₋₄). The variable s is the number of times W is applied.

**6. Constant.** For s = 1 the same number is the sum over the sphere of 1/(2|x − x′|), with x′ the image of x under the
turn. For a half turn a point at the angle a from the axis moves by 2 sin a, and the sum is π²/2. So L(1, χ₋₄) = π/4.

| Turn | y − y⁻¹ | Extension | Sum Over the Sphere | L-Value |
|---|---|---|---|---|
| half | 2I | Q(i) | π²/2 = 4.9348022005 | L(1, χ₋₄) = π/4 |
| third | I√3 | Q(ω) | π²/√3 = 5.6982187578, with the prime 2 left out | L(1, χ₋₃) = π/(3√3) |
| quarter | I√2 | Q(√−2) | π²/√2 = 6.9788641996 | L(1, χ₋₈) = π/(2√2) |

The three sums agree with the L-values to 20 digits, and the sums over the harmonics with the characters in 200 of 200
cases for each turn ([metric_of_g.py](experiments/mesh_lfunction/metric_of_g.py)). The harmonics and the values are
classical. The same signs separate the two kinds of hydrogen molecule, row 17 below.

## A Shorter Example: Three Turns of the Plane

The group G is the three turns of the plane by 0, 120 and 240 degrees, and d = 2.

1. On whole coordinates one turn is (s, t) → (−t, s − t), and the next gives (t − s, −s).
2. The square of the first coordinate, summed over the three turns, is s² + t² + (t − s)² = 2(s² − st + t²). The
   metric is s² − st + t².
3. The Cauchy formula of a vector v is v⁻¹ = v/v². Its denominator is s² − st + t² = (s + tω)(s + tω²), with ω a root
   of x² + x + 1, so the numbers lie in the extension Q(ω).
4. Frobenius at 7 leaves ω in place, since ω⁷ = ω, and the denominator splits modulo 7. Frobenius at 5 swaps ω and
   ω², and it does not split.
5. The factors of the primes multiply to the L-function ζ(s)L(s, χ₋₃).

## The Table by Group and Dimension

The square of the volume element I of the metric gives the extension. For even d it is Q(√I²), and G alone fixes it. For
d = 3 it changes with the squared length m.

| G | d | Metric | I² | Extension | L-Function | Systems |
|---|---|---|---|---|---|---|
| quarter turn | 2 | s² + t² | −1 | Q(i) | ζ(s)L(s, χ₋₄) | square drum, checkerboard of charges, square vortex lattice |
| three turns | 2 | s² − st + t² | −3/4 | Q(ω) | ζ(s)L(s, χ₋₃) | triangular drum, triangular vortex lattice, graphene, SU(3) |
| turns of the cube | 3 | s² + t² + u² | −1 | Q(√−m) | one for each m | rock salt, caesium chloride, slow flow past spheres |
| quaternions | 4 | s² + t² + u² + w² | 1 | Q | ζ(s)ζ(s − 1), with a changed factor at 2 | rock salt in four dimensions |

The L-functions are those of the number of whole vectors of each squared length. The rule at the primes holds in 302
of 302, 301 of 301, 91 of 91 and 24 of 24 cases
([metric_of_g.py](experiments/mesh_lfunction/metric_of_g.py)). In a crystal G also contains the steps, the energy
enters the denominator of W, and the denominator becomes a curve or a surface with an L-function of its own.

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

| Systems | Assumptions and Outside Inputs |
|---|---|
| 9, 10, 12, 14 | hopping between nearest atoms; for the simple and face-centred crystals, the pair of elliptic curves from known theory |
| 7 | one unit of field for each vortex |
| 17 | the measured rotational constant and the nuclear weights 1 and 3 |
| 4, 6, 8, 25 | Poisson summation over the characters, the mirror of the Fourier analysis that D defines |
| 27 | flat space, and the measured densities Ωₘ and Ω_Λ |

| Prediction Made Before Its Check | Cases |
|---|---|
| Q(ω) for the triangular grid of resistors | 20 of 20 resistances |
| the fields of the cubic crystals at three further energies: Q(√−2), Q(ω), Q(√−7) | 3 of 3 |
| no twist in the density of states of the square crystal, where both characters turn | 3 of 3 energies |

The whole numbers of six of the fields are drawn below, with the primes coloured by Frobenius. The horizontal line
holds the rational numbers, and the swap of the two roots is the reflection in it.

![Whole numbers of six extension fields, coloured by Frobenius](docs/figures/extension_fields.svg)

## Systems Under Test

In these systems one or more steps of the chain are open. Known values that were already reproduced are stated.

| # | System | Derivative D | Known Result to Match | Reached So Far | Open Step |
|---|---|---|---|---|---|
| 11 | Kagome crystal | the same | the flat band | the band, with Q(ω); an elliptic curve at a general energy | a published constant at a general energy |
| 13 | Ising magnet | the characters of the group Z/2 at each atom | the critical temperature of Onsager, 2.2691853142 | T_c = √2/L(1, χ₈), 25 digits, with Q(√2) | that the transition is unique |
| 15 | Silicon | ∇ with the wells of the atoms | the measured band energies | the numbers of states | the energies |
| 18 | Hydrogen atom | ∇ + A on a spinor, in the form of Hestenes | levels −1/2n² with n² states; the fine structure | both; 21 of 21 [published energies](https://arxiv.org/abs/1506.01885) from Z = 1 to 110, which contain √((j + ½)² − α²) | an L-function for the energies |
| 19 | Oscillator in three dimensions, and bands of light nuclei | D on SU(3) | 1, 3, 6, 10 states per level; the band of ²⁰Ne | the levels, 7 of 7; Q(√2), Q(√5) and Q(√3) at a quarter, a fifth and a sixth of a turn; the spins of the band, 5 of 5 | a published value at a turn; the spacing of the band, 0 of 3 |
| 20 | Photon | ∇ in four dimensions | k² = 0 with two states | both, from the action | a constant to compare with its L-function |
| 21 | Gauge field on a surface | D on SU(2) and SU(3) | the exact partition function as a sum over characters | ζ(2g − 2) for SU(2) with g handles, 20 digits | the surface, which comes from topology |
| 22 | Running of the gluon coupling | ∇ + A | −11n/3 for SU(n) | 11n/3 as a coefficient of D², 7 of 7 groups | the sum over all fields |

A system moves to the first table when its extension and L-function come from the characters and a known value is
matched with no step open. Earlier results on some of these systems, obtained by counting on a mesh, are in
[docs/RESULTS.md](docs/RESULTS.md) and [NOTES.md](experiments/mesh_lfunction/NOTES.md), and the approaches that failed
are in [TRIED.md](experiments/mesh_lfunction/TRIED.md).

The steps for each system are those of [docs/CHAIN.md](docs/CHAIN.md). The predicted extension is recorded before
anything is counted. The two tables were computed through an earlier form of the chain, which started from the action
and its derivative D, and their columns keep its terms. That form is kept in the last section of
[docs/RESULTS.md](docs/RESULTS.md).

## Exploration Directions

1. The systems under test, one open step at a time.
2. The partition function and the expectation values of a system, built from the factors of the primes.
3. The gauge field of SU(3) and its extension ladder, described below.
4. Gravity: the orbits of the spinning (Kerr) mass, whose innermost stable orbit has a Galois group S₄ containing Q(ω), and the derivative of the Kerr field itself.
5. Crystal nets: the 55 fields Q(√D) that no net has reached, and the six constants without a formula.
6. Interacting QED on a cell of four sites of the mesh of four dimensions.
7. Real materials: whether materials with one L-function share a measured curve.

8. The systems of the first table and the materials of the round of 24 December 2026, taken again through (G, d).

The plan of the search is in [docs/SEARCH.md](docs/SEARCH.md).

### The Gauge Field of SU(3) and Its Extension Ladder

The rotations of spacetime and the rotations of SU(3) each give an extension of Q, and the two together give a third.

```
                      Q(i, ω)                 the 12th roots of 1: both rotations together
                    /    |    \
                Q(i)   Q(√3)   Q(ω)
           rotations   stretch   rotations
          of spacetime            of SU(3)
                    \    |    /
                         Q                    the gauge choices
```

![The primes modulo 12, coloured by the field in which they split](docs/figures/clock12.svg)

The results are for one copy of the group. The full record is in the last section of [docs/RESULTS.md](docs/RESULTS.md).

| Object | Rotations of SU(3), Q(ω) | Rotations of Spacetime, Q(i) | Cases, SU(3); Spacetime |
|---|---|---|---|
| Vacuum | √−3, the prime where the two roots coincide | 1 + i, the same | exact |
| Gauge choices | rational numbers times the units | the same | 3,720 of 3,720 for each |
| Energy D² | norm(β) − 1, for the character √−3 β | (norm − 1)/2 | 2,700 of 2,700; 4,050 of 4,050 |
| First state above the vacuum | the gluon's character, D² = 3 | the bivector, D² = 2 | |
| Sum of D over one class of characters | η(3z)⁸ | η(4z)⁶ | 2,500 of 2,500 terms each |

| Further Result | Cases |
|---|---|
| Frobenius at p keeps ω for p = 1 and swaps it for p = 2 modulo 3, which gives ζ(s)L(s, χ₋₃) | 166 of 166 primes |
| A wave on Q(i, ω) has three frequencies: j₄ (spacetime), j₃ (SU(3)) and N (stretch), with N + j₄ + j₃ even | 44 of 44 |
| The two sums of D multiply, prime by prime, into one wave of Q(i, ω) | 365 of 365 primes |
| The product of two characters shifts the whole number of one by the terms of the other | 625 of 625 pairs |

**A possible mass gap, by hand.** The vacuum is √−3 times 1, with D² = 1 − 1 = 0, and the gluon's character is √−3
times 2, with D² = 4 − 1 = 3. Nothing lies between: no number of Q(ω) has norm 2, and norm 3 gives √−3 · √−3 = −3,
which is rational and so gauge. Whether this is the gap of the field in four dimensions is open. The test is the
seven ratios of states measured in simulations of the gluon field.

## Repository Layout

| Folder | Contents |
|---|---|
| [kb](kb/) | The knowledge base: systems by area of physics ([INDEX.md](kb/INDEX.md)) and by L-function ([LFUNCTIONS.md](kb/LFUNCTIONS.md)), and the counting techniques ([COUNTING.md](kb/COUNTING.md)). |
| [route](route/) | The code that takes a planar system through the chain and writes the knowledge base. |
| [mining](mining/) | One folder for each agent run, and the list of pieces found to date ([CARDS.md](mining/CARDS.md)). |
| [experiments/mesh_lfunction](experiments/mesh_lfunction/) | Scripts ([index](experiments/mesh_lfunction/INDEX.md)), measured results ([NOTES.md](experiments/mesh_lfunction/NOTES.md)), and the approaches that failed ([TRIED.md](experiments/mesh_lfunction/TRIED.md)). |
| [docs](docs/) | The chain and the translation of a standard equation into it ([CHAIN.md](docs/CHAIN.md)), the plan of the search ([SEARCH.md](docs/SEARCH.md)), the detailed tables and the earlier sections of this page ([RESULTS.md](docs/RESULTS.md)), and the article [Meshes, Duals and Primes](docs/lfunction/lfunction2.pdf) with an [interactive figure](docs/lfunction/waves.html). A separate note, [The Intelligence Net](docs/intelligence_net/README.md), treats a model written into matter as a code with costs. |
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
