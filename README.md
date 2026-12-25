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

In the table ω is a root of x² + x + 1. The three sums agree with the L-values to 20 digits, and the sums over the
harmonics with the characters in 200 of 200 cases for each turn
([metric_of_g.py](experiments/mesh_lfunction/metric_of_g.py)). The harmonics and the values are
classical. The same signs separate the two kinds of hydrogen molecule, on its card below.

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

Each card is one physical system: the number d of directions, the group G, the group W of words in its letters, the
extension field and the L-function. The picture shows the system, labelled by what its L-function or its partition
function says. Beside it are the whole numbers of the field.

The second table of a card holds the governing equation in its standard form, its constants and its source, and the value
of s at which the L-function gives the constant of the system.

Z² and Z³ are the steps of a crystal, Cₙ is the turns of order n, Dₙ adds the reflections, and A ⋊ B means that B turns
A. W is the same as G when every closed word has the value 1. The full record, with digits and cases, is
[mining/SYSTEMS.md](mining/SYSTEMS.md), and the groups were named and checked in [mining/ROUND_G.md](mining/ROUND_G.md).

**Reading a field.** Each point is a whole number of the field, coloured by Frobenius when it belongs to a prime. The
horizontal line holds the rational numbers, and the swap of the two roots is the reflection in it. A hollow point is a
prime that splits or ramifies although no whole number of the field has it as norm.

![Whole numbers of six extension fields, coloured by Frobenius](docs/figures/extension_fields.svg)

### Vibrations and Heat

#### Ring of N Masses

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 1 | D_N, the turns and reflections of N places | the same as G | Q(ζ_N) | the product of the zeta functions of Q(ζ_m), m dividing N |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| q̈ₙ = qₙ₊₁ − 2qₙ + qₙ₋₁ | mass 1, spring 1 | none | 1 |

<img src="docs/figures/cards/ring.svg" width="68%" alt="Ring of N Masses"> <img src="docs/figures/cards/field_12.svg" width="30%" alt="The field of the 12th roots of 1">

**Each factor of the L-function is one family of motions.** Compared with the direct solution, 199 of 199 rings, and [Miezaki and Tamura](https://arxiv.org/abs/2605.09229).

#### Square Drum

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ D₄: steps, quarter turn, reflections | the same as G | Q(i) | ζ(s)L(s, χ₋₄) − ζ(2s) |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| ∂²u/∂t² = ∇²u, with u = 0 on the edge | speed 1 | none | 1, ½ and 0: area, edge, corners |

<img src="docs/figures/cards/drum_square.svg" width="68%" alt="Square Drum"> <img src="docs/figures/cards/field_i_drum.svg" width="30%" alt="Q(i)">

**The notes know the area, the edge and the corners.** Compared with the direct solution with Bessel functions, 16 of 16 levels.

#### Triangular Drum

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ S₃: steps and the reflections of the edges | the same as G | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| ∂²u/∂t² = ∇²u, with u = 0 on the edge | speed 1 | none | 1, ½ and 0: area, edge, corners |

<img src="docs/figures/cards/drum_triangle.svg" width="68%" alt="Triangular Drum"> <img src="docs/figures/cards/field_w_drum.svg" width="30%" alt="Q(ω)">

**Three sharper corners give 1/3 in place of 1/4.** Compared with [Bérard and Helffer](https://arxiv.org/abs/1503.00117), 16 of 16 levels.

#### Heat in a Ring, the Problem of Fourier

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 1 | O(2) | the same as G | none: Q | 2ζ(2s) |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| ∂u/∂t = ∂²u/∂x² | conductivity 1 | one point of heat at t = 0 | 1: the excess heat at that point, added over all time, is π²/3 |

<img src="docs/figures/cards/heat.svg" width="100%" alt="Heat in a Ring, the Problem of Fourier">

**Early and late are mirror images, and they meet at t = π.** Compared with [DLMF 20.7.32](https://dlmf.nist.gov/20.7), 40 of 40 times.

### Materials in Two Dimensions

#### Electron in a Square Crystal

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ D₄ | the same as G | Q(i) | inside the band, that of the curve, 15.a at energy 1; outside, its twist 15.a ⊗ χ₋₄ at energy 5 |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −∇²ψ + Vψ = Eψ | V, a deep well on each atom; E = 5 in units of the coupling of neighbours | one point, for the response | 1 |

<img src="docs/figures/cards/electron.svg" width="68%" alt="Electron in a Square Crystal"> <img src="docs/figures/cards/field_i.svg" width="30%" alt="Q(i)">

**Inside the band the wave travels, and outside it dies out.** Compared with the classical elliptic integrals, 36 of 36 energies.

#### Square Crystal in a Magnetic Field

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ C₄ | the Heisenberg group ⋊ C₄: the two steps commute up to a root of 1 | Q(i); at a fifth of a unit the curve also needs Q(√5) | as without the field, at the energy P(E) |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −(∇ − IA)²ψ + Vψ = Eψ | as above, with half a unit of field; E = 3 | one point, for the response | 1 |

<img src="docs/figures/cards/magnetic.svg" width="68%" alt="Square Crystal in a Magnetic Field"> <img src="docs/figures/cards/field_i.svg" width="30%" alt="Q(i)">

**Half a unit of field makes energy 3 act as energy 5.** Compared with the direct solution, 10 digits.

#### Graphene

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ D₆ | the same as G | Q(ω) | ζ(s)L(s, χ₋₃) |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −∇²ψ + Vψ = Eψ | V, a deep well on each atom; E = 0 where the bands touch | none | 2 |

<img src="docs/figures/cards/graphene.svg" width="68%" alt="Graphene"> <img src="docs/figures/cards/field_w_graphene.svg" width="30%" alt="Q(ω)">

**The bands touch at the two roots ω and ω².** Compared with [Castro Neto et al.](https://arxiv.org/abs/0709.1163) and [Wu](https://arxiv.org/abs/cond-mat/0303251).

#### Vortex Lattice of a Superconductor

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | the steps and turns of the plane, with the field; C₄ for the square | the Heisenberg group of the plane; Z² on the vortices | Q(i) | ζ(s)L(s, χ₋₄) |
| 2 | the same, with C₆ for the triangle | the same | Q(ω) | ζ(s)L(s, χ₋₃) |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −(∇ − IA)²ψ = αψ − b\|ψ\|²ψ | α and b; one unit of field for each vortex | the condensate itself, through \|ψ\|² | 0, through the slope of L(s, χ) |

<img src="docs/figures/cards/vortex.svg" width="79%" alt="Vortex Lattice of a Superconductor"> <img src="docs/figures/cards/field_i_w.svg" width="19%" alt="Q(i) and Q(ω)">

**The triangle is the pattern that wins.** Compared with the [published values](https://arxiv.org/abs/2206.01227) 1.1803 and 1.1596.

### Materials in Three Dimensions

#### Rock Salt

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 3 | Z³ ⋊ O_h, each step changing the sign: the 48 turns and reflections of the cube | the same as G | Q(√−m) at distance √m | one for each m, L(s, χ) of Q(√−m) |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −∇²φ = 4πρ | unit charge | ρ, charges ±1 that alternate | ½, since the potential is 1/r |

<img src="docs/figures/cards/rocksalt.svg" width="68%" alt="Rock Salt"> <img src="docs/figures/cards/field_rocksalt.svg" width="30%" alt="Q(i), Q(√−2), Q(ω), Q(√−5)">

**Each distance brings its field.** Compared with [Borwein, Borwein and Pinner](https://doi.org/10.1090/S0002-9947-98-02228-X): 1.7475645946.

#### Caesium Chloride

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 3 | Z³ ⋊ O_h, with a half step ½(1, 1, 1) that changes the sign | the same as G | Q(√−m) | one for each m, as for rock salt |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −∇²φ = 4πρ | unit charge | ρ, charges ±1 at the centres and the corners | ½ |

<img src="docs/figures/cards/caesium.svg" width="68%" alt="Caesium Chloride"> <img src="docs/figures/cards/field_caesium.svg" width="30%" alt="Q(ω), Q(i), Q(√−2), Q(√−11)">

**A half step moves the charges to other distances and other fields.** Compared with the published 1.762675.

#### The Three Cubic Crystals

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 3 | simple: Z³ ⋊ O_h, 6 steps | the same as G | Q(√−6) | 24.3.h.a |
| 3 | body-centred: Z³ ⋊ O_h, 8 steps | the same as G | Q(i) | 16.3.c.a |
| 3 | face-centred: Z³ ⋊ O_h, 12 steps | the same as G | Q(ω) | 12.3.c.a |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −∇²ψ + Vψ = Eψ | V, a deep well on each atom; E at the edge of the band | one point, for the response | 1 |

<img src="docs/figures/cards/cubic.svg" width="100%" alt="The Three Cubic Crystals">

**A random walker returns to its start with these chances.** Compared with [Guttmann](https://arxiv.org/abs/1004.1435). The turns are the same three times and the fields are not, and how G decides the field is the next target.

### Electromagnetism

#### Checkerboard of Charges

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | Z² ⋊ D₄, each step changing the sign of the charge | the same as G | Q(i) | ζ(s)L(s, χ₋₄), changed at the prime 2 |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −∇²φ = 4πρ, in space of three dimensions | unit charge | ρ, charges ±1 that alternate on a plane | ½, since the potential is 1/r |

<img src="docs/figures/cards/charges.svg" width="68%" alt="Checkerboard of Charges"> <img src="docs/figures/cards/field_i.svg" width="30%" alt="Q(i)">

**The L-function adds up every push and pull on one charge.** Compared with a direct sum over the charges, 9 digits.

#### Rock Salt in Four Dimensions

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 4 | Z⁴ ⋊ W(B₄), of order 384, each step changing the sign | the same as G | none: Q, with letters in the quaternions of Hamilton | ζ(s)ζ(s − 1), changed at the prime 2 |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −∇²φ = 4π²ρ | unit charge | ρ, charges ±1 that alternate | 1, since the potential is 1/r² |

<img src="docs/figures/cards/rocksalt4.svg" width="100%" alt="Rock Salt in Four Dimensions">

**In four dimensions the sum closes.** Compared with a direct sum, 31 digits, and the closed form of Borwein and Borwein ([Lattice Sum](https://mathworld.wolfram.com/LatticeSum.html)).

#### Grids of Resistors

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 2 | square: Z² ⋊ D₄ | the same as G | Q(i) | L(s, χ₋₄) |
| 2 | triangular: Z² ⋊ D₆ | the same as G | Q(ω) | L(s, χ₋₃) |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −∇²V = J, with differences between neighbours for ∇² | resistance 1 | J, a current in at one point and out at another | 1 |

<img src="docs/figures/cards/resistors.svg" width="79%" alt="Grids of Resistors"> <img src="docs/figures/cards/field_i_w.svg" width="19%" alt="Q(i) and Q(ω)">

**Each number is the resistance to the black point.** Compared with [Cserti](https://arxiv.org/abs/cond-mat/9909120).

#### Particle on a Ring, with A = 1/5

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 1 | SO(2) | the full turn of the ring is e^(2πI/5) | Q(√5) | ζ(2s) and L(2s, χ₅) |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −(d/dθ − IA)²ψ = Eψ | A = 1/5 | one point, for the response | 1 |

<img src="docs/figures/cards/ring_a.svg" width="68%" alt="Particle on a Ring, with A = 1/5"> <img src="docs/figures/cards/field_5.svg" width="30%" alt="Q(√5)">

**The character χ₅ tells the ring with 1/5 from the ring with 2/5.** Compared with the direct solution, 30 digits.

### Fluids

#### Slow Flow Past a Cubic Array of Spheres

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 3 | Z³ ⋊ O_h | the same as G | Q(√−m), as for rock salt | as for rock salt, with every sign + |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| μ∇²u = ∇p − f, with ∇·u = 0 | viscosity μ | f, the same force at each sphere | ½ |

<img src="docs/figures/cards/flow.svg" width="68%" alt="Slow Flow Past a Cubic Array of Spheres"> <img src="docs/figures/cards/field_rocksalt.svg" width="30%" alt="Q(i), Q(√−2), Q(ω), Q(√−5)">

**Spheres that fall together fall slower.** Compared with Hasimoto, J. Fluid Mech. 5, 317 (1959): 1.7601, from 2.8372974795.

### Molecules

#### Molecule at a Half, a Third and a Quarter of a Turn

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 3 | SO(3), at a half turn | SU(2) | Q(i) | L(2s, χ₋₄) |
| 3 | at a third of a turn | SU(2) | Q(ω) | (1 + 2^(−2s)) L(2s, χ₋₃) |
| 3 | at a quarter of a turn | SU(2) | Q(√−2) | L(2s, χ₋₈) |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −(ħ²/2J) ∇²ψ = Eψ on the rotations | moment of inertia J | none | 0, −1, −2, … for a warm gas |

<img src="docs/figures/cards/molecule.svg" width="68%" alt="Molecule at a Half, a Third and a Quarter of a Turn"> <img src="docs/figures/cards/field_turns.svg" width="30%" alt="Q(i), Q(ω), Q(√−2)">

**The signs of χ₋₄ sort hydrogen gas into two kinds.** Compared with [published shares](https://arxiv.org/abs/quant-ph/0509046) 99.81%, 50.47% and 25.06%; computed 99.82%, 50.62% and 25.07%.

### Nuclear

#### SU(3)

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 8 | SU(3) | the same as G, with centre Z/3 | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| −∇²ψ = Cψ on the group | none | none | none: 4/3 and 3 are levels C |

<img src="docs/figures/cards/su3.svg" width="68%" alt="SU(3)"> <img src="docs/figures/cards/field_w_su3.svg" width="30%" alt="Q(ω)">

**The states of SU(3) have the L-function of the triangular drum.** Compared with the [Particle Data Group](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-qcd.pdf): 4/3 and 3.

**The residue is not 1 when G does not commute.** Take a closed surface with two independent cycles that carry a and b in G, and one point left out. The Cauchy formula leaves a single residue at that point,

a b a⁻¹ b⁻¹,

which is 1 exactly when a and b commute. The conductor counts the independent solutions that the residue changes. It is 0 for the trivial character and at least 2 for every other irreducible character of SU(3), when the words in a and b are dense in SU(3). The residue and the conductor are proved in [OneResidue.lean](lean/OneResidue.lean) and [Conductor.lean](lean/Conductor.lean). For a finite G, a residue that is not 1 means that the extension made by the solutions of Dψ = 0 is ramified at the point, by Riemann's existence theorem. The same reading for SU(3) is a conjecture ([details](docs/SEARCH.md#gauge-is-galois-and-the-residue-is-the-commutator-24-december-2026)).

**The rank drops from 2 to 0 at once.** Take A₁ = aT₁ and A₂ = aT₂ in the doublet of SU(2), which SU(3) contains. Here m² is the least value of D·D, without the curvature.

| a | Rank of [A₁, A₂] | m |
|---|---|---|
| 1 | 2 | 0.5 |
| 0.1 | 2 | 0.05 |
| 0.01 | 2 | 0.005 |
| 0 | 0 | 0 |

The mass m = a/2 decreases with a and is 0 only at a = 0, where A₁ and A₂ commute. The rank does not decrease with a. It stays at 2 for every a ≠ 0 and is 0 at a = 0.

The rule [A₁, A₂] = iA₃, in cyclic order, fixes the scale, because it holds for tA only at t = 0 and t = 1. The mass then jumps as well: m² = (d − 1)/2 for the irreducible solution of dimension d, which is 0 for d = 1 and at least 1/2 for every other d. This is proved in [Size.lean](lean/Size.lean), with the rule as an input ([details](docs/SEARCH.md#the-rule-that-fixes-the-size-24-december-2026)).

**Conjecture.** For SU(3), D itself fixes the scale of A, and the mass is not 0 because the residue is not 1.

### Gravity

#### Orbit About a Black Hole

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 4 | the steps of time × O(3) × the reversal of time | the same as G | none for this orbit | that of the orbit curve, 57.c between 13M and 5M |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| d²u/dφ² + u = M/L² + 3Mu², with u = 1/r | mass M, angular momentum L | the mass, M/L² | 1 |

<img src="docs/figures/cards/orbit.svg" width="100%" alt="Orbit About a Black Hole">

**The L-function gives the angle of one lap.** Compared with the formula of Darwin, Proc. R. Soc. A 249, 180 (1959), and for Mercury, 42.98″ per century, Nobili and Will, Nature 320, 39 (1986).

#### Expanding Universe of Matter and a Constant Λ

| d | G | W | Extension Field | L-Function |
|---|---|---|---|---|
| 4 | E(3), the motions of flat space | the same as G | Q(ω) | that of y² = x³ + Ωₘ²Ω_Λ, a twist of 36.a |

| Governing Equation | Constants | Source | s |
|---|---|---|---|
| (da/dt)² = H₀²(Ωₘ/a + Ω_Λ a²) | H₀, Ωₘ, Ω_Λ | matter and Λ | 1 |

<img src="docs/figures/cards/universe.svg" width="68%" alt="Expanding Universe of Matter and a Constant Λ"> <img src="docs/figures/cards/field_w.svg" width="30%" alt="Q(ω)">

**Light can cross only so much space, ever.** Compared with the formula of [Coquereaux](https://arxiv.org/abs/1411.2192), and for the age [Planck](https://arxiv.org/abs/1807.06209), 13.797 ± 0.023 billion years.

### What Follows From G

| Follows From (G, d) | Systems |
|---|---|
| field and L-function | the ring of masses, both drums, heat, both grids of resistors, graphene, the ring with A = 1/5, the molecule, SU(3) |
| field; the L-function is from the earlier record and agrees | the checkerboard, rock salt in three and four dimensions, caesium chloride, the flow past spheres, the electron with and without a field |
| neither; both are from the earlier record and agree | the vortex lattice |
| neither, and no step is known yet | the three cubic crystals, the orbit, the universe |

| Systems | Assumptions and Outside Inputs |
|---|---|
| electron, graphene, the crystals | steps between nearest atoms only; for the simple and face-centred crystals, the pair of elliptic curves from known theory |
| vortex lattice | one unit of field for each vortex |
| molecule | the measured rotational constant and the nuclear weights 1 and 3 |
| heat, rock salt, caesium chloride, flow | Poisson summation over the characters |
| orbit, universe | Einstein's equation; for the universe also flat space, no radiation, and the measured Ωₘ, Ω_Λ and H₀ |

| Prediction Made Before Its Check | Cases |
|---|---|
| Q(ω) for the triangular grid of resistors | 20 of 20 resistances |
| the fields of the cubic crystals at three further energies: Q(√−2), Q(ω), Q(√−7) | 3 of 3 |
| no twist in the density of states of the square crystal, where both characters turn | 3 of 3 energies |

## Systems Under Test

In these systems one or more steps of the chain are open. Known values that were already reproduced are stated.
The groups are those of the computed systems.

| # | System | Derivative D | Known Result to Match | Reached So Far | Open Step |
|---|---|---|---|---|---|
| | **Materials in Two Dimensions** | | | | |
| 11 | Kagome crystal | ∇ with the wells of the atoms | the flat band | the band, with Q(ω); an elliptic curve at a general energy | a published constant at a general energy |
| 13 | Ising magnet | the characters of the group Z/2 at each atom | the critical temperature of Onsager, 2.2691853142 | T_c = √2/L(1, χ₈), 25 digits, with Q(√2) | that the transition is unique |
| | **Materials in Three Dimensions** | | | | |
| 15 | Silicon | ∇ with the wells of the atoms | the measured band energies | the numbers of states | the energies |
| | **Electromagnetism** | | | | |
| 18 | Hydrogen atom | ∇ + A on a spinor, in the form of Hestenes | levels −1/2n² with n² states; the fine structure | both; 21 of 21 [published energies](https://arxiv.org/abs/1506.01885) from Z = 1 to 110, which contain √((j + ½)² − α²) | an L-function for the energies |
| 20 | Photon | ∇ in four dimensions | k² = 0 with two states | both, from the action | a constant to compare with its L-function |
| | **Nuclear** | | | | |
| 19 | Oscillator in three dimensions, and bands of light nuclei | D on SU(3) | 1, 3, 6, 10 states per level; the band of ²⁰Ne | the levels, 7 of 7; Q(√2), Q(√5) and Q(√3) at a quarter, a fifth and a sixth of a turn; the spins of the band, 5 of 5 | a published value at a turn; the spacing of the band, 0 of 3 |
| 21 | Gauge field on a surface | D on SU(2) and SU(3) | the exact partition function as a sum over characters | ζ(2g − 2) for SU(2) with g handles, 20 digits | the surface, which comes from topology |
| 22 | Running of the gluon coupling | ∇ + A | −11n/3 for SU(n) | 11n/3 as a coefficient of D², 7 of 7 groups | the sum over all fields |

A system moves to the cards above when its extension and L-function come from the characters and a known value is
matched with no step open. Earlier results on some of these systems, obtained by counting on a mesh, are in
[docs/RESULTS.md](docs/RESULTS.md) and [NOTES.md](experiments/mesh_lfunction/NOTES.md), and the approaches that failed
are in [TRIED.md](experiments/mesh_lfunction/TRIED.md).

The steps for each system are those of [docs/CHAIN.md](docs/CHAIN.md). The predicted extension is recorded before
anything is counted. The systems were computed through an earlier form of the chain, which started from the action and
its derivative D, and the table of systems under test keeps its terms. That form, with the earlier table of the
computed systems, is kept at the end of [docs/RESULTS.md](docs/RESULTS.md).

## Exploration Directions

1. The systems under test, one open step at a time.
2. The partition function and the expectation values of a system, built from the factors of the primes.
3. The gauge field of SU(3) and its extension ladder, described below.
4. Gravity: the orbits of the spinning (Kerr) mass, whose innermost stable orbit has a Galois group S₄ containing Q(ω), and the derivative of the Kerr field itself.
5. Crystal nets: the 55 fields Q(√D) that no net has reached, and the six constants without a formula.
6. Interacting QED on a cell of four sites of the mesh of four dimensions.
7. Real materials: whether materials with one L-function share a measured curve.
8. The step from G to the field for the three cubic crystals, which have the same turns and three different fields.
9. The materials of the round of 24 December 2026, taken again through (G, d).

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
