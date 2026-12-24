# Round 2: Vortex Lattice (7), Hydrogen (18), Oscillator (19)

| Row | State |
|---|---|
| 7 | The open step is closed. The Fourier coefficients of the density follow from D and the characters, 338 of 338 on eight shapes. New shapes give Q(√−2), a class field, and a group that does not commute. |
| 18 | The spinor equation gives the fine structure, 21 of 21 published values. The levels have degree 4 over Q(α), with a group that does not commute. At a class in one factor of the rotors the waves give L(s, χ₋₄), L(s, χ₋₃), L(s, χ₋₈), and the published vacuum energies on three divided spheres, 3 of 3. |
| 19 | At a class the oscillator gives L(s, χ₈) and L(s, χ₁₂), with real extensions. No published value was read for it. |

| Script | Content | Run Time |
|---|---|---|
| `vortex.py` | row 7 | 3 s |
| `dirac_hydrogen.py` | row 18, the spinor equation | 13 s |
| `classes.py` | rows 18 and 19 at classes of finite order | 10 s |

## Predictions Written First

| # | Reason, from the characters | Prediction | Test |
|---|---|---|---|
| P1 | D commutes with the partner translations, and I k·x is a sum of a part in D and a part in the partner, so exp(I k·x) splits exactly | ρ_k/ρ₀ = exp(−π\|k\|²/2) times the character of the translation Jk, a phase included, J the quarter turn | sizes and phases on round 1's two states and on new ones |
| P2 | the same split on level n | the factor is exp(−π\|k\|²/2) Lₙ(π\|k\|²), Lₙ the polynomial of Laguerre | a state of level 1 |
| P3 | sides 1 : √2; the products of the vectors k are the norms m² + 2n² | Q(√−2), 2ζ(s)L(s, χ₋₈); β = √((1 + √2)/π) · 2^a · exp(L′(0, χ₋₈)/2) with a rational, about 1.246 | numerical state; 40 digits |
| P4 | norms with 20 = −discriminant: two shapes, m² + 5n² and 2m² + 2mn + 3n², in two classes | the class field Q(i, √5); one shape alone has no product over primes; ratio of the two β algebraic, degree at most 4 | 60 digits |
| P5 | discriminant −23: three classes, Frobenius acts on the roots of x³ − x − 1, group S₃, not commuting | difference of the two partition functions is twice one L-function of degree 2, conductor 23; ratio of the two β lies in the cubic field of x³ − x − 1 | primes; 100 digits |
| P6 | the spinor equation of hydrogen: the turning part K of ∇ anticommutes with the direction r̂, and the field adds α r̂ | label κ becomes γ with γ² = κ² − α²; γ + Iα = κ exp(Iθ), a rotor; E/m = cos arg(n′ + γ + Iα) | equation at points; separate radial solution |
| P7 | the same | E has degree 4 over Q(α) with group D₄ in general; the extension over Q(α) branches at α = κ | factoring |
| P8 | spin in one of the two factors | labels (n + 1, n) and (n − 1, n), 2n² states; a first-order operator with value ±n whose square is −1/2E | exact operators |
| P9 | molecule's characters are odd in m, so imaginary fields. Those of the oscillator at a turn of order q > 2 are even in M = 2N + 3; those of hydrogen at a space turn are squares | real fields: oscillator Q(√2) at a quarter, Q(√3) at a sixth; hydrogen Q at a half, third and quarter, Q(√5) at a fifth | direct traces |
| P10 | hydrogen's waves are the waves on the rotors of four dimensions; a turn in one factor has the character χₙ(turn), n = 1, 2, 3, … | traces Σ n^a χₙ are values of L(s, χ₋₄), L(s, χ₋₃), L(s, χ₋₈), and of the two characters of order 4 modulo 5 at a fifth of a turn; averaged over a finite group they give the vacuum energies of a scalar field on the sphere divided by that group | direct sums; published energies |
| P11 | the number of level-j states that a finite group leaves alone is an average of characters | (m + 9χ₋₄(m) + 8χ₋₃(m) + 6χ₋₈(m))/24 for the rotations of a cube, m = 2j + 1 | explicit rotations; published tables |

P1 to P11 passed as stated. Within P3 the rational number left open came out as a = 1/4. The identities behind P3, P9
and P10 were known to the author in outline when the predictions were written, so these test the chain and are not
discoveries.

## What Failed

- The first numerical state for row 7 had the wrong spacing of its waves in one direction and matched only the square. The state was corrected, and the rule was not changed.
- Looking for an L-function in the energies of hydrogen: Q(i) is idle there, with spin as without.
- Three of 24 radial solutions first missed 10⁻⁸ because the integration started too far from the nucleus (γ = 0.44). A closer start gives 24 of 24.

## Row 7: Vortex Lattice

**The derivation.** Write D for the derivative and P for its partner, the generator of the translations that commute
with D: [D₁, D₂] = B I, [P₁, P₂] = −B I, and every Dᵢ commutes with every Pⱼ. Their difference is the position,

    I k·x = (k₁D₂ − k₂D₁)/B − (k₁P₂ − k₂P₁)/B.

The two parts commute, so exp(I k·x) is a product of two factors.

1. The factor in P is a translation by u = (k₂, −k₁)/B, the vector k turned by a quarter. At one unit of field per unit of the group,
   u belongs to the group when k is one of its characters. The state is a character of the group, so this factor is a number of size 1.
2. The factor in D is exp((αa₊ + βa₋)/B), with a± = D₁ ± I D₂, αβ = |k|²/4 and [a₊, a₋] = 2B. It splits as
   exp(αa₊/B) exp(βa₋/B) exp(−|k|²/4B). On the lowest level a₋ψ = 0, and a₊ is minus the partner of a₋ under the mean, so the
   first two factors give 1.

With B = 2π and k in units of 2π, |k|²/4B is π|k|²/2. Hence ρ_k/ρ₀ = exp(−π|k|²/2) χ(k) with |χ(k)| = 1.
The phase is fixed as well: T_uT_v = −T_{u+v} for two generators, so χ(k) = (−1)^(jl) times a character, for k = (j, l).
On level n the same split gives the factor exp(−π|k|²/2) Lₙ(π|k|²).

By hand, the square group and k = (1, 0): exp(−π/2) = 0.2079, and β = 1 + 4 exp(−π) + 4 exp(−2π) + … = 1.1803.

**Tests.** Eight shapes: the square, the triangle, five new ones, and one without symmetry.

| Rule | Cases |
|---|---|
| size of ρ_k on the lowest level | 338 of 338, largest relative deviation 1.1·10⁻⁸ |
| sign (−1)^(jl) up to a character | 338 of 338 |
| size on level 1 | 338 of 338 |

**New shapes.** β is computed from the characters, and separately from the state, with agreement to 5·10⁻¹⁶.

| Shape, by its norm | β | Extension | L-function |
|---|---|---|---|
| m² + 2n² (sides 1 : √2) | 1.2458150114850067 | Q(√−2); β also uses Q(√2) | 2ζ(s)L(s, χ₋₈), 1,000 of 1,000 norms |
| m² + 5n² | 1.5006741583147900 | Q(i, √5), the class field of Q(√−5) | ζ(s)L(s, χ₋₂₀) + L(s, χ₋₄)L(s, χ₅) |
| 2m² + 2mn + 3n² | 1.1797570571241337 | the same | ζ(s)L(s, χ₋₂₀) − L(s, χ₋₄)L(s, χ₅) |
| m² + mn + 6n² | 1.5518324666037982 | the roots of x³ − x − 1 with √−23, group S₃ | (2/3)[ζ(s)L(s, χ₋₂₃) + 2L(s, 23.1.b.a)] |
| 2m² + mn + 3n² | 1.1962758484723108 | the same | (2/3)[ζ(s)L(s, χ₋₂₃) − L(s, 23.1.b.a)] |

- Sides 1 : √2, 110 digits:
  β = 2^(1/4) √((1 + √2)/π) exp(½L′(0, χ₋₈)) = √(1 + √2) Γ(1/8)Γ(3/8)/(4π^(3/2)), and log(1 + √2) = L′(0, χ₈).
- Discriminant −20: the ratio of the two β is √φ with φ = (1 + √5)/2, a root of x⁴ − x² − 1, found at 90 digits. Its group is D₄.
- Discriminant −23: the ratio of the two β is 1.29721959077…, a root of 11x³ − 13x² + 13x − 19, found at 90 digits. Its field is that of x³ − x − 1.
- One shape alone in these classes has no product over the primes: 393 and 366 of 435 coprime pairs multiply. The difference of the two has one.

**Frobenius by hand at discriminant −23.** At p = 2 the cubic x³ − x − 1 has no root, Frobenius turns its three roots in a
cycle, and 2 = 2·1² is a norm of the second shape only. At p = 59 it has three roots, and 59 is a norm of the first
shape only (4 vectors). The rule (r₁(p) − r₂(p))/2 = (number of roots) − 1 holds at 430 of 430 primes below 3,000, and the
difference is the product η(z)η(23z) at 3,000 of 3,000 norms. The partition functions of the two vortex lattices
therefore differ by one L-function of degree 2 with a group that does not commute.

**What is physical.** The shapes other than the triangle are choices. The triangle has the least β of the eight, and the
square and the triangle are the two with extra turns. The Gaussian size of the coefficients is standard in the literature on
the lowest level; the derivation here is the chain's own route to it. The algebraic ratios follow from the classical theory of theta functions with
complex multiplication. No source was found that states them for vortex lattices, after one search.

## Row 18: Hydrogen With the Spinor Equation

**Equation.** ∇ψ S + (α/r) t ψ = m ψ t, with ψ an even multivector, t the named time direction and S the bivector of the
spin plane, S² = −1. No separate imaginary unit is used. For a state of energy E, with ψ̂ = tψt,

    ∇ψ = ((E + α/r)ψ − mψ̂) S      in the three directions of space.

Sign and limit: α > 0 attracts, and at α → 0 the binding is −α²/2n². This is the published equation of Hestenes. It was taken as
the start and not derived from another action.

**Characters.** ∇ = r̂(∂_r + (K + 1)/r) with K = x∧∇ − 1, the turning part. K has the whole-number values κ = ±1, ±2, …, with 2|κ|
states (counted at 4 of 4 degrees), and |κ| = j + ½. K anticommutes with r̂ (6 of 6 random fields). Two operators carry the problem:

    M = K − α r̂( · )S,        M² = κ² − α²         near the nucleus
    W = r̂(E · − m ·̂ )S,       W² = m² − E²         far from it
    MW + WM = 2Eα.

M² has no mixed term because K anticommutes with r̂. The field therefore turns the label κ into γ = √(κ² − α²). Matching the powers
of r at both ends gives Eα/√(m² − E²) = n′ + γ, with n′ = 0, 1, 2, …, and

    E/m = (n′ + γ)/√((n′ + γ)² + α²).

At n′ = 0 one sign of κ survives, which gives 2n² states at n = 1 to 6 (6 of 6). A separate integration of the radial equations agrees to 10⁻⁸ in 24 of
24 states, at α = 0.3, 0.6 and 0.9.

**Published values.** [Yerokhin and Shabaev, Table III](https://arxiv.org/abs/1506.01885), rows "DIRAC", at their α:

| Z | 1s, Rydberg | 2s − 1s | 2p₃/₂ − 2p₁/₂ |
|---|---|---|---|
| 1 | −1.0000133131931 | 0.7500091528147 | 0.000003328320432 |
| 54 | −3038.9467 | 2271.3664 | 31.364584 |
| 92 | −9722.396 | 7207.604 | 335.5689 |

All printed digits agree in 21 of 21 values, for Z = 1, 2, 5, 54, 82, 92 and 110. The full splitting of the 2p level in the same table is
0.000003334215341. The difference from the equation, 0.2 %, is the recoil of the nucleus and the Lamb shift, which are not in it.

**The rotor.** γ² + α² = κ², so γ + Iα = κ exp(Iθ) with sin θ = α/κ. The field turns the label by a rotor. With z = n′ + κ exp(Iθ),

    E/m = cos(arg z),    |z|² = κ² + n′² + 2n′γ.

By hand at α = 3/5: γ = 4/5, the lowest level is E = 4/5, and the 2s level is 9/√90 = 3/√10. This is the published formula rewritten. It is a relabelling.

**The extension.** Over Q(α) a level lies in the tower Q(α) ⊂ Q(α, γ) ⊂ Q(α, γ, |z|).

| Level | Degree | Group | Cases, 5 rational α, n′ and κ up to 6 |
|---|---|---|---|
| n′ = 0 | 2 | exchange of γ and −γ | by the formula |
| n′ = \|κ\|, such as 2s | 4 | two commuting exchanges | 29 of 30; one smaller |
| others | 4 | D₄, not commuting | 140 of 150; ten exceptions at particular α, five of them of smaller degree |

At α = 1/137 there is no exception (36 of 36). The case n′ = |κ| is special because the norm of |z|² is (n′² − κ²)² + 4n′²α², which is then a square.

**What Frobenius moves, and whether it is physical.**

- γ → −γ exchanges the solution that behaves as r^(γ−1) at the nucleus with the one that behaves as r^(−γ−1). |z| → −|z| exchanges the decaying and the
  growing solution far away, with E → −E. The group of the extension permutes the four choices of behaviour at the two ends.
- For γ > ½ the second solution cannot be normalised, and the exchange is formal. For γ < ½, which is Z > 118.7 for a point nucleus, both can be, and the choice becomes a condition that
  the physics of the nucleus must supply. In that range the exchange has a physical meaning.
- With α as a parameter the extension branches at α = ±κ, where the two solutions coincide. This is the coupling at which the level of a point nucleus
  ceases to exist (Z = 137 for κ = 1). It is also the radius of convergence of the levels as series in α: 6 of 6 levels, from 400 terms.
- At one rational α, primes and L-functions can be written down. α is a measured number and no value is singled out, so this part is formal. No known constant
  was tied to such an L-function.

**Spin and the two factors.** Without spin the labels are (n, n). Spin placed in the first factor gives (n + 1, n) with n(n + 1) states and (n − 1, n) with
n(n − 1), which is 2n² in all. The first-order operator is

    𝒟 = 1 + 4 S·K₁ = (1 + 2S·L) + 2S·A′,    𝒟² = n² = −1/2E,

with K₁ the first factor and A′ the vector of the axis, scaled as in round 1. Its values are +n on (n + 1, n) and −n on (n − 1, n). The two parts anticommute, and the squares
are κ² and n² − κ² (n = 1 to 6, 6 of 6). The gain of the first-order form is real: the constant +2 of round 1 disappears, and the energy is the square of a first-order operator with
no correction.

**Q(i).** For a label z = a + bi the square is z² = (a² − b²) + 2ab i. Here ab is the number of states and (a² − b²)/2 = 𝒟 + ½ is the first-order derivative of a spinor on the rotors.
The labels n + 1 + ni are no longer multiples of one number, and conjugation exchanges the two factors, which reverses the orientation of four
dimensions and sends 𝒟 + ½ to its negative. It does not preserve the energy: (n + 1, n) goes to (n, n + 1), which belongs to level n + 1. The labels are one line and are not closed under
products, and the energies stay in Q. Q(i) has a meaning here and gives no L-function. For the energies it is a relabelling.

## Rows 18 and 19 at a Class

**Hydrogen.** The character at a turn a in one factor and b in the other is χₙ(a)χₙ(b), with χₙ(a) = sin(na/2)/sin(a/2) and every whole n ≥ 1.

| Turn | Character of level n | Extension | L-function | Cases |
|---|---|---|---|---|
| of space, a = b: half, third, quarter | squares: 1, 0 / 1, 1, 0 / 1, 2, 1, 0 | Q | factors of ζ only | exact |
| of space, a fifth | (1 + φ²)/2 away from 5, plus (1 − φ²)/2 · χ₅(n) | Q(√5) | ζ, L(s, χ₅) | 200 of 200 |
| half in one factor | n χ₋₄(n) | Q(i) | L(s, χ₋₄) | 200 of 200 |
| two thirds in one factor | n χ₋₃(n) | Q(ω) | L(s, χ₋₃) | 200 of 200 |
| half in one, two thirds in the other | χ₁₂(n) | Q(√3) | L(s, χ₁₂) | 200 of 200 |
| half in one, quarter in the other | χ₈(n) | Q(√2) | L(s, χ₈) | 200 of 200 |

An ordinary turn of space gives squares, and the imaginary fields cancel. They appear only for turns that mix L and the axis A, which are symmetries of 1/r alone.
With E = −1/2n², the trace of the energy over all bound states with a half turn in one factor is

    −½ L(1, χ₋₄) = −π/8,

and with a half turn in one factor and two thirds in the other it is −½ L(2, χ₁₂) = −π²/(12√3) (each to 25 digits). The first sum converges only in order of n.
No published source was looked for.

**The published quantity.** The waves of hydrogen are the waves on the rotors of four dimensions, which form a sphere. A free scalar field on that sphere, with the conformal
operator, has the same waves with energy n in place of −1/2n². Dividing the sphere by a finite group G of rotors keeps the average of the characters over G, so the
vacuum energy ½ΣE, continued in s, is

    (1/2|G|) · Σ over G of Σₙ n² χₙ(turn).

The inner sums are ζ(−3) = 1/120 at no turn, −1/8 at a full turn, L(−2, χ₋₄) = −1/2 at a half turn, and values of L(−2, ·) for χ₋₃ and χ₋₈ and for the two characters of order 4 modulo 5 at the others.

| Group | Computed | [Dowker, equation 53](https://arxiv.org/pdf/hep-th/0404093) |
|---|---|---|
| none | 1/240 | |
| tetrahedron, 24 rotors | −3761/8640 | −3761/8640 |
| cube, 48 rotors | −11321/17280 | −11321/17280 |
| icosahedron, 120 rotors | −43553/43200 | −43553/43200 |

The three published fractions were in the author's memory before the computation, so this is a check and not a blind prediction. The first run gave −859/5760 for
the cube. Its sum used a period of 40 in n, which is not a multiple of 3 as the third turns require. With the period 120 the value is −11321/17280.

By hand for the group of four turns: (1/120 − 1/8 − ½ − ½)/8 = −67/480.

Frobenius has work here. At one fifth turn the sum lies in Q(√5), such as −13.708…, and x → xᵖ exchanges the classes of fifth turns. The group contains
all of them equally often, so the total is fixed by Frobenius and is rational: the four sums add to −76/5. Dowker remarks that the rational results arise from irrational terms and gives a
geometric reason. This is an arithmetic one. The match concerns a field on the sphere and not the energy of the atom.

**Invariant states.** A level j in the field of a cube keeps (m + 9χ₋₄(m) + 8χ₋₃(m) + 6χ₋₈(m))/24 states without splitting partners, m = 2j + 1. This agrees with (1 + x⁹)/((1 − x⁴)(1 − x⁶)) at
100 of 100 levels, and with explicit polynomials for j = 0 to 10. By hand at j = 4: (9 + 9 + 0 + 6)/24 = 1. The generating functions for the
tetrahedron and icosahedron agree at 100 of 100 each. They are standard results, entered from memory and not read in a source.

**Oscillator.** At a turn a of space level N has the character of (N + 1, 1) of SU(3), with M = 2N + 3 = 2E:

| Turn | Character | Extension | Sum over states of E⁻ˢ |
|---|---|---|---|
| half | (1 − M χ₋₄(M))/4 | Q(i) | 2ˢ⁻² [(1 − 2⁻ˢ)ζ(s) − L(s − 1, χ₋₄)] |
| third | 1 if 3 divides M, else 0 | Q | ζ only |
| quarter | (1 − χ₈(M))/2 | Q(√2) | 2ˢ⁻¹ [(1 − 2⁻ˢ)ζ(s) − L(s, χ₈)] |
| fifth | (1 − χ₅(M))/2, plus (√5/2) where 5 divides M | Q(√5) | ζ and L(s, χ₅) |
| sixth | 1 − χ₁₂(M) | Q(√3) | 2ˢ [(1 − 2⁻ˢ)ζ(s) − L(s, χ₁₂)] |

Each rule holds at 60 of 60 levels. The integral of the partition function 1/[2 sinh(t/2)(2 cosh t − 2 cos a)] against tˢ⁻¹ agrees with the half, quarter and sixth forms to 38 digits
at s = 2, 3, 4. By hand at the quarter turn: N = 0 to 7 gives 1, 1, 0, 0, 1, 1, 0, 0. The molecule has imaginary fields at a turn because its characters are odd in m; those of the
oscillator at a turn of order above 2 are even in M, and the fields are real. As in round 1, each is a difference of two L-functions, and there is no single product over
primes. The energies themselves remain in Q. The numbers of states left alone by the cube agree with (1 + x⁹)/((1 − x²)(1 − x⁴)(1 − x⁶)) at 13 of 13 levels.

## Outside Ingredients

- Row 7: one unit of field per unit of the group, and the shape. The step from β to L′(0) is the formula of Kronecker, found by integer relation.
- Row 18: the equation of Hestenes, the point nucleus, α and the mass from measurement. The rule that a state is normalised selects γ > 0.
- Vacuum energies: the energy n on the sphere (the conformal operator), and ½ΣE continued in s.
- Row 19: Planck's rule, as in round 1.

No mesh, spacing or closed path enters.

## Open

- Row 7: whether a crystal is known whose field selects one of the shapes of discriminant −20 or −23.
- Row 18: a constant for the extension of degree 4, if one exists.
- Row 19: a published trace of the oscillator at a turn, read in a source. The spacing of the band of ²⁰Ne was not treated in this round.
