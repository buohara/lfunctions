# The Table of Systems, 23 December 2026

The first round is recorded below as it stood. The [second round](#second-round) closed or changed several rows, and
where the two differ the second round holds.

Five agents applied the chain of the [README](../README.md) to its 23 systems: action, derivative D, characters,
algebraic numbers, Frobenius, L-function, comparison. Their full records are in
[systems-mechanics](systems-mechanics/FINDINGS.md) (rows 1 to 4), [systems-em-fluids](systems-em-fluids/FINDINGS.md)
(5 to 8), [systems-materials](systems-materials/FINDINGS.md) (9 to 15), [systems-qm](systems-qm/FINDINGS.md)
(16 to 19) and [systems-fields](systems-fields/FINDINGS.md) (20 to 23).

## Cases That Ran Cleanly

In these cases the extension and the L-function came out of the characters, and Frobenius had numbers to move.

| Row | System | D Used | Characters | Extension | L-Function |
|---|---|---|---|---|---|
| 1 | Ring of N masses | e_t d/dt + e_r (R − 1), R the turn by one mass | X with X^N = 1 | Q(ζ_N) | product of the zeta functions of Q(ζ_m), m dividing N |
| 2 | Square drum | e_t ∂_t + ∇ | exp(I k·x), k = m + ni, summed over 4 reflections | Q(i), from the product of two edge normals | ζ(s)L(s, χ₋₄) − ζ(2s) |
| 3 | Triangular drum | e_t ∂_t + ∇ | exp(I k·x), k = a + b(1 + ω), summed over 6 reflections | Q(ω), from the product of two edge normals | ζ(s)L(s, χ₋₃) − ζ(2s) |
| 5 | Resistor grid, square and triangular | the scalar operator Σ_u (V(z) − V(z + u)) | χ(1) = x, χ(i) = y, of size 1 | Q(i); Q(ω) for the triangular grid | L(s, χ₋₄); L(s, χ₋₃) |
| 6 | Checkerboard of charges in the plane | ∇, through the scalar ∇² | exp(2πi k·x), and the sign (−1)^(m+n) | Q(i) | ζ(s)L(s, χ₋₄), with a changed factor at 2 |
| 10 | Graphene, where the bands touch | scalar ∇² − V | the two characters (ω, ω²) and (ω², ω) | Q(ω) | ζ(s)L(s, χ₋₃) |
| 16 | Particle on a ring with a constant A = 1/5 | u(∂ + ia) | exp(ikθ) | Q(√5) | ζ(2s) and L(2s, χ₅) |
| 17 | Molecule evaluated at a turn | Σ B ∂_B over the unit bivectors | sin(mα/2)/sin(α/2), m = 2j + 1 | half turn Q(i), third Q(ω), quarter Q(√−2) | L(2s, χ₋₄), L(2s, χ₋₃), L(2s, χ₋₈) |
| 23 | SU(3), on the group | e_a E_a − ½T, T the trivector of the group | the labels (a, b) | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) |

| Row | Result Matched | Agreement | Reference, and How It Was Read |
|---|---|---|---|
| 1 | squared frequencies 2 − 2cos(2πk/N) | 59 of 59 rings | a direct solution of the equations |
| 1 | product N² | 199 of 199 rings | Miezaki and Tamura, arXiv:2605.09229, Lemma 4.3; read |
| 2 | numbers of modes at each level | 16 of 16 levels, and 20,000 of 20,000 norms against the count | Fu, Heimrath and Hsiao; and a separate Bessel solution |
| 2 | zero-point energy of a square cylinder, 0.00483155 | all published digits | Abalo, Milton and Kaplan, arXiv:1008.4778 |
| 3 | levels 3, 7, 12, 13, 19, 21, … | 16 of 16 levels | Bérard and Helffer, arXiv:1503.00117, section 5; and a separate Bessel solution, 14 of 14 |
| 3 | zero-point energy of a triangular cylinder, 0.017789138469130117062 | 20 digits | Abalo, Milton and Kaplan, arXiv:1008.4778 |
| 5 | resistances 1/2 and 2/π; triangular 1/3 and 8/3 − 4√3/π | 50 digits; 40 digits | Cserti, arXiv:cond-mat/9909120; Kirchhoff on a finite grid, 7 digits |
| 6 | Madelung constant of the plane, −1.6155426267 = 4(√2 − 1)ζ(½)L(½, χ₋₄) | 40 digits against the sum | Borwein, Borwein and Taylor (1985); found but not read. Direct sum, 9 digits |
| 10 | bands touch at 0 | 5 of 5 strengths of the wells | Castro Neto et al., arXiv:0709.1163; read |
| 10 | entropy per dimer of the honeycomb, 0.323065947 = 3√3 L(2, χ₋₃)/(4π) | 25 digits | Wu, arXiv:cond-mat/0303251; read through a summary. Uses Kasteleyn's theorem |
| 16 | response with A = 1/5 and 2/5 | 30 digits | no published source; a separate solution of the equation |
| 17 | partition function at high temperature | 5 of 5 coefficients | Mangum and Shirley, arXiv:1501.01703, eq. 52; it tests the levels and not the turns |
| 17 | share of para-hydrogen, from the half turn | within 0.15 points at 20, 77 and 300 K | arXiv:quant-ph/0509046, Table 2.2; the constant 85.3 K and nuclear weights are measured inputs |
| 23 | 4/3 and 3, and 3 × mirror 3 = 8 + 1 | 13 of 13 characters | Particle Data Group, reviews of QCD (2024) and of the quark model (2021, through a summary) |

**Notes.**

- Rows 2 and 3 subtract ζ(2s), the modes removed by the edges, so the difference has no product over the primes.
- Rows 3 and 23 are one structure: each mode of the triangular drum divided by the lowest mode is the character of
  SU(3) with the same label (64 of 64). This follows from Weyl's character formula.
- Row 5 carried a prediction made before it was computed: Q(ω) for the triangular grid, 20 of 20 resistances.
- Row 23 uses the derivative on the group. D = ∇ + A on spacetime does not by itself give 4/3 or 3.
- The rows with a wave of quantum mechanics take momentum = −iħ∇ from outside.

## Cases That Ran With a Named Gap

| Row | System | Extension and L-Function | Gap |
|---|---|---|---|
| 7 | Vortex lattice, 1.180340599 and 1.159595267, 40 digits | Q(i), Q(ω); ζ(s)L(s, χ₋₄), ζ(s)L(s, χ₋₃) | the Gaussian coefficients of the density were measured, not derived |
| 11 | Kagome | Q(ω); ζ(s)L(s, χ₋₃) | hopping to the nearest atoms only is put in by hand |
| 12 | Magnetic field, half a unit | Q(i); ζ(s)L(s, χ₋₄) | the same; a strong-field derivation is untested |
| 13 | Ising magnet, T_c = √2/L(1, χ₈), 25 digits | Q(√2); ζ(s)L(s, χ₈) | the uniqueness of the transition comes from Kramers and Wannier |
| 20 | Photon, k² = 0 with two states | Q(i); ζ(s)ζ(s−1)L(s−1, χ₋₄)ζ(s−2) | whole-number k is a choice |
| 21 | Gauge field on a surface, SU(2) | ζ(2g−2), 20 digits; L(2g−1, χ₋₄) at a source | handles as commutators come from topology |

## Known Results Reproduced Without Work for Frobenius

Heat in a ring (4), the ring without A (16), hydrogen (18) and the levels of the oscillator (19) are reproduced. Their
energies depend on ordinary whole numbers, and Frobenius moves nothing.

## Cases Reported as Stopped, and the Derivative Used

A stop is a statement about the setup that was run. The user's reading (23 December 2026) is that the derivative may
not have been taken in the sense of Hestenes, nor its characters worked out. The records bear on this as follows.

| Row | System | D That Was Used | What a Geometric Derivative Would Change |
|---|---|---|---|
| 6, 8 | Rock salt; flow past spheres | scalar ∇² only | The characters are vectors k, and I k is a pure quaternion. Only commuting extensions were tested. See below. |
| 9, 14, 15 | Square and cubic crystals; silicon | scalar ∇² − V, the equation of Schrödinger | The electron's first-order ∇ on a spinor field was not tried. |
| 19 | Bands of nuclei | the SU(3) generators with an outside force | The nucleon's own derivative and spin were not tried. |
| 22 | Gluon coupling | D² in a constant field | The sum over fields is missing, and that is not a question of D. |

**Rock salt, reopened** ([quaternion_check.py](systems-em-fluids/quaternion_check.py)). The record says that Frobenius
does nothing in three dimensions, because the number r₃(m) of vectors k with k² = m does not multiply over coprime m.
That is the test for a commuting extension. Vectors of three dimensions multiply as quaternions, and there a prime p
takes k² = m to m p². For squarefree m and odd p not dividing m,

    r₃(m p²) = (p + 1 − χ(p)) r₃(m),    χ(p) = (−m / p),

in 1,315 of 1,315 cases, 216 of them with both sides 0. By hand at m = 1: r₃(1) = 6, r₃(9) = 6 · 5 = 30 and
r₃(25) = 6 · 5 = 30, with χ₋₄(3) = −1 and χ₋₄(5) = 1. Frobenius therefore acts on √−m, and each m carries its own
product over the primes, ζ(s)ζ(s − 1)/L(s, χ₋ₘ) apart from the factors at the primes dividing 2m. The rule is a
classical theorem on sums of three squares. The Madelung constant is still a sum over all m, and it is not yet tied to
one L-function.

## Second Round

Three agents took up systems under test: [round2-spinors](round2-spinors/FINDINGS.md) (rows 7, 18, 19),
[round2-crystals](round2-crystals/FINDINGS.md) (9, 11, 12, 14) and
[round2-quaternions](round2-quaternions/FINDINGS.md) (6, 8). Two rules changed. Frobenius permuting the solutions of an
equation in the characters is part of the chain, and the first round was wrongly told otherwise. The extensions may be
of any kind that the properties of the characters suggest.

**Moved to the computed systems.**

| Row | System | What Closed It | Taken From Outside |
|---|---|---|---|
| 7 | Vortex lattice | D commutes with its partner translations, and exp(I k·x) splits into a part in each. The Gaussian coefficients follow, 338 of 338 on eight shapes. | one unit of field per vortex; the shape; the formula of Kronecker, to read the constant |
| 14 | Three cubic crystals | At the band edge the two elliptic curves carried by the surface of characters coincide. The rule predicted 3 of 3 further energies: 8.3.d.a, 12.3.c.a and 7.3.b.a. At energy 64 the body-centred value is 16 L(7.3.b.a, 1)/π = 1.0019661173. | hopping between nearest atoms; Clausen's identity (body-centred); the pairs of curves for the other two, from the record of 18 December; modularity |
| 24, new | Rock salt in four dimensions | The norm of the quaternions is a² + b² + c² + d². The L-function ζ(s)ζ(s − 1), with a changed factor at 2, was predicted and agrees to 31 digits at 5 of 5 values of s. The closed form is that of Borwein and Borwein. | unique factorisation of Hurwitz quaternions |

**Still under test.**

| Row | System | Reached | Open |
|---|---|---|---|
| 6, 8 | Rock salt; flow past spheres | The rule r₃(p²m) = (p + 1 − χ(p)) r₃(m) is derived from k → q k q̃. Each squarefree m has its own field Q(√−m) and L-function. | the sum over m as a computed value; so far it is read from the constants |
| 9, 12 | Square crystal, without and with a field | The characters at a fixed energy form an elliptic curve, 22 of 22 primes at energy 5. The response is a rational multiple of L(1)/2π of the curve twisted by χ₋₄, at 6 of 6 energies outside the band. | the twist, which is read from the values |
| 11 | Kagome | an elliptic curve at a general energy | a published constant |
| 18 | Hydrogen | The spinor equation of Hestenes gives 21 of 21 published energies, Z = 1 to 110. The energies have degree 4 over Q(α), and the +2 of the first round disappears. | an L-function for the energies; the extension is formal for ordinary Z |
| 19 | Oscillator at a turn | Q(√2), Q(√5), Q(√3) | a published value |

**Further results.** The waves of hydrogen at a class of finite order give the vacuum energy of a scalar field on the
3-sphere divided by a finite group: −3761/8640, −11321/17280 and −43553/43200, 3 of 3 against Dowker, hep-th/0404093.
The agent knew these values beforehand. A first-order derivative with half-angle rotors as characters has the
nearest-atom operator, shifted, as its square; it does not derive that operator from the action.

**What failed.** The first rule for the mean of log|E| with Q(√−2) failed, and the revised rule is a case of the theorem
of Boyd and Rodriguez Villegas. No L-value was found for the simple crystal at energy 2.

**Recomputed separately.** The constant of the rectangle 1 : √2, the ratios of the vortex constants at discriminants −20
and −23, and the body-centred value at energy 64 were recomputed outside the agents' scripts and agree.

## Third Round: The Conformal Algebra

The agent [round3-cga](round3-cga/FINDINGS.md) took rock salt and the flow past spheres through the conformal algebra
of three dimensions, at the user's suggestion. It ran as Opus 5.5.

| Result | Cases |
|---|---|
| The Eisenstein series of the integer conformal rotors has, at the character k, a Fourier coefficient with the field Q(√−m), m = k², local factor (1 − X)(1 + χ₋ₘ(p) p X) | 44 of 44 |
| The same construction gives Q(i) in the plane and a trivial character in four dimensions | 40 of 40; 56 of 56 |
| Madelung's constant of rock salt, Hasimoto's constant, caesium chloride, from the shell L-functions without counting vectors | 32 digits each |
| The open number of round 2, D_e(½) = 2M/ln 2 = 5.042405548620847085, now computed | |

**Decision.** The mirror of these sums comes from Poisson summation over the characters, not from a conformal rotor.
The user decided on 23 December 2026 that Poisson summation over the characters is part of the chain, as the mirror of
the Fourier analysis that D defines. Rock salt, the flow past spheres and heat in a ring therefore moved to the
computed systems, and caesium chloride was added there.

**Open.** The prediction that the coefficient at k has the stated factors for every k fails when the components of k
share a factor d > 1, where an extra factor at the primes of d appears. The constant term, at k = 0, is not in closed
form. Eisenstein series of the Vahlen group with explicit Fourier coefficients are known (Constales, Krausshar and
Ryan, math/0602500); the quadratic character of the coefficient at k was not found stated there.

## Gravity: The Schwarzschild Mass

The agent [gravity-schwarzschild](gravity-schwarzschild/FINDINGS.md) took the derivative of gauge theory gravity,
D = h(∇) + Ω in the Painlevé–Gullstrand gauge, and the orbits about a Schwarzschild mass. It ran as Opus 5.5. The
earlier attempt in [gravity](gravity/FINDINGS.md) used a mesh and Regge's angles; its method was not reused.

**The characters of the connection.** D commutes with time translations and rotations, so a wave is exp(−iEt) times
a character of SU(2), and Ω leaves E and j unchanged. The commutators of D have the eigenvalues −2M/r³ on two
bivectors and M/r³ on four, in Q; the vacuum equation and the Newtonian limit were checked symbolically. The
interesting characters come from the orbit curve that D gives.

| Result | Field | Cases |
|---|---|---|
| (du/dφ)² = 2M(u − u₁)(u − u₂)(u − u₃) is the curve Y² = (X − 2r₂)(X − 2r₁)(X − (r₁r₂ − 2r₁ − 2r₂)), torsion Z/2 × Z/2 | Q | 624 of 624 |
| Precession per orbit = 2√(r₁r₂) ω − 2π, ω the real period, against direct integration | | 624 of 624, 35 digits |
| L(E, 1)/ω rational (rank 0); L′(E, 1)/(ω · height) rational (rank 1) | | 275 of 275; 291 of 291 |
| The circular orbits are nodes of the curve, with the character of Q(√(r(6M − r))): Q at 3M, Q(√2) at 4M, a cusp at 6M, Q(i) at 8M, Q(ω) at 9M and 24M | as stated | 11 of 11 radii |
| Periastron at 6M: complex multiplication by Z[i], and precession 2πG√(3r₁/(r₁ − 6)) − 2π, G the constant of Gauss | Q(i) | 294 of 294 |
| Spinning mass, equator: the photon cubic is cyclic exactly when 1 − a² = 3t², else S₃; the innermost stable orbit has a quartic with group S₄ and discriminant −6912a²(1 − a²)², so Q(ω) is in its splitting field | Q(ω) | 10 of 10; 9 of 10 (D₄ at a = 13/14) |
| Light bending = 2ω − 4z(P) − π, with P = (0, 1/b) a rational point of infinite order | | 5 of 5, 16 digits; 1.7511976″ at the Sun's edge |
| Quasinormal mode l = 2, Mω = 0.37367 − 0.08896i: no algebraic relation of degree up to 4 | | stops at step 4 |

By hand: the orbit between 13M and 5M has the curve of conductor 57 with a₅ = −2, and its precession is
2√65 L(E, 1) − 2π = 11.21678800049. This value and the closed form at 6M were recomputed outside the agent's scripts.

**Measured orbits.** Mercury, 42.9805″ per century (Nobili and Will 1986), and the bending of light, 1.75″, are matched
through the period of the curve; for Mercury the exact correction is 1.2 × 10⁻⁷ of the effect. The pulsar B1913+16,
4.226598° per year (Weisberg, Nice and Taylor 2010), is circular, since its mass is fitted from the advance.

**Open.** The step from D to the orbit curve uses waves of short wavelength (the mass shell and the group velocity),
which is not derived. The Kerr derivative was not derived: Ψ₂ = −M/(r − I a cos θ)³ and the equations of Bardeen, Press
and Teukolsky were taken as known. The system is under test.

**Already known.** The solutions of Hagihara and Darwin, the rationality of L(E, 1)/Ω at rank 0, Gross–Zagier at rank
1, and the radii 3M, 4M and 6M. No source was found for the fields of the circular orbits, for complex multiplication at
periastron 6M, for the discriminant of the Kerr quartic, or for light bending as an elliptic logarithm.

## Two Open Steps Closed

Recorded in [open-steps](open-steps/FINDINGS.md), 23 December 2026.

- **The twist by χ₋₄ (rows 9 and 12).** In the response one character turns and the other decays. The turning one has
  norm 1 in Q(i), and this gives the twist: 471 of 471 counts, and 36 of 36 energies outside the band. The derivation
  predicted the untwisted curve for the density of states inside the band, 3 of 3.
- **The orbit from D (row 26).** The action of a test body gives v·D v = 0, and the orbit curve follows exactly, without
  waves of short wavelength. The precession from L(E, 1) agrees with Darwin's formula at 65 of 65 orbits of rank 0.

Rows 9, 12 and 26 moved to the computed systems in the README on 23 December 2026, by decision of the user.

## The Expanding Universe

Row 27, recorded in [universe](universe/FINDINGS.md), 23 December 2026. The conformal time of a flat universe of matter
and Λ is an integral on Y² = Ωₘu³ + Ω_Λ, which has complex multiplication by Z[ω] (known: gr-qc/0105022,
arXiv:1411.2192). Its total is 4 L(36.a, 1) Ωₘ^(−1/3) Ω_Λ^(−1/6), 39 of 39. Against DESI DR2, 3 of 6 distances agree within 1σ
at the densities of Planck, and the largest difference is 2.8σ.

## For the Next Round

The user asked (23 December 2026) that agents try the conformal geometric algebra in five dimensions, Cl(4,1), on
their systems. The third round used it for rock salt: a point x is the null vector (1, x, x²), and the integer
conformal rotors and their Eisenstein series carried the field of each shell. Each agent states what the conformal
algebra predicts for its system before computing, and reports whether it changes the characters, the extension or the
L-function. The earlier folders `cga-5d` and `cga-5d-2` used a mesh in five dimensions; their method is not reused.
Candidates: the square crystal and its twist by χ₋₄, hydrogen (whose symmetry of four-dimensional rotations sits inside
the conformal group), the Schwarzschild orbits and the spinning mass, and the systems still under test.

## Corrections Made to the README

1. The field is the bivector part of D² = ∇A + A², which is ∇∧A + A∧A. The scalar part ∇·A + A·A depends on the gauge
   choice ([field_square.py](systems-fields/field_square.py)).
2. The product of the quark state and its mirror is 8 + 1. The product 3 × 3 is 6 + mirror 3.
