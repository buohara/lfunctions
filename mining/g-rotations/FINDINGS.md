# Findings: the Round on G, Rows 1, 2, 3, 4, 10, 16, 17 and 23

Agent `g-rotations`, 24 December 2026. Brief: [ROUND_G.md](../ROUND_G.md). Every line marked "checked" is reproduced by
[checks.py](checks.py), whose output is [checks.txt](checks.txt) (about half a minute). Predictions were posted as board
messages 93 and 94 before the script was run, and all six held.

## Summary

| Row | d | G (whole symmetry; part that fixes the metric) | W: closed words allowed, value here | Field | L-Function | Marks W / Field / L |
|---|---|---|---|---|---|---|
| 1 | 1 | D_N, order 2N; the step R with R^N = 1 | H₂ = 0 (N odd), Z/2 (N even); value 1, W = G | Q(ζ_N); frequencies in Q(ζ_N)⁺ | ζ of Q[C_N] = ∏_{m\|N} ζ_{Q(ζ_m)}(s) | derived / derived / derived |
| 2 | 2 | Z² ⋊ D₄ (p4m), D₄ order 8; C₄ fixes the metric | flux z, forced to ±1 by the reflections; spin word of H₂(D₄) = Z/2; both 1 | Q(i) | ζ(s)L(s, χ₋₄) − ζ(2s) | derived / derived / derived |
| 3 | 2 | Z² ⋊ D₆ (p6m) for the tiling; edge reflections S₃ = D₃, order 6 | flux z = ±1; H₂(S₃) = 0, H₂(D₆) = Z/2; all 1 | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) | derived / derived / derived |
| 4 | 1 | O(2) = SO(2) ⋊ reflection | none; W = G | Q | 2ζ(2s) | derived / derived / derived |
| 10 | 2 | Z² ⋊ D₆ (p6m), two atoms; C₃ fixes the metric | flux z = ±1 (−1 is Kitaev's flux); H₂(D₆) = Z/2; all 1 | Q(ω) | ζ(s)L(s, χ₋₃), the zeta of the two touching points | consistent / derived / derived |
| 16 | 1 | SO(2) × {reflection∘conjugation} | the full turn of the ring is a central word of the cover R; value z = e^(2πI/5) | z in Q(ζ₅); values in Q(√5) = Q(ζ₅)⁺ | 5^(2s)·½[(1 − 5^(−2s))ζ(2s) + L(2s, χ₅)] | derived / derived / derived |
| 17 | 3 | SO(3); W = SU(2) | −1 (spinor); value 1 on whole j | Q(i), Q(ω), Q(√−2) at the half, third, quarter turn | L(s, χ) in powers of W; L(2s, χ) in powers of (m/2)²; third turn (1 + 2^(−2s))L(2s, χ₋₃) | derived / derived / derived |
| 23 | 8 on the group, split 2 + 6 by the torus; the field from d = 2 | SU(3); Weyl group S₃, order 6, on the weights | centre Z/3 = {1, ω, ω²} over PSU(3); ω on the 3, ω² on 3̄, 1 on the 8 | Q(ω), from the Weyl turns and from the centre | ζ(s)L(s, χ₋₃) − ζ(2s) | derived / derived / derived |

## The Groups (checked)

| Generators | Order | Squared Lengths Kept | Metric, I² | H₂ (closed words allowed) |
|---|---|---|---|---|
| D₅ on 5 masses (turn, reflection) | 10 | | | 0 |
| D₄ on 4 masses | 8 | | | Z/2 |
| edge reflections of the square, x → −x, y → −y | 4 | 2 | not fixed | Z/2 |
| D₄: quarter turn and edge reflection | 8 | 1 | s² + t², I² = −1 | Z/2 |
| edge reflections of the triangle (affine A₂, point part S₃) | 6 | 1 | e₁·e₂ = −½, I² = −3/4 | 0 |
| D₆: sixth turn and reflection | 12 | 1 | e₁·e₂ = −½, I² = −3/4 | Z/2 |
| Weyl group of SU(3) on the fundamental weights | 6 | 1 | e₁·e₂ = +½ (norm a² + ab + b²), I² = −3/4 | 0 |

A reflection y → 1/y sends the closed word z = x y x⁻¹ y⁻¹ to 1/z (7 of 7 values of q, clock and shift matrices; by hand,
x y = z y x gives x y⁻¹ = z⁻¹ y⁻¹ x). A group with a reflection therefore allows only z = ±1.

## Row 1. Ring of N Masses

- **(G, d).** One step R, the turn by one mass, with R^N = 1, and the reflection j → −j: G = D_N, order 2N. d = 1.
- **Metric.** On the step, |1 − X|² = (1 − X)(1 − 1/X) = 2 − X − 1/X, kept by the reflection X → 1/X.
- **W.** 1/(E − |1 − R|²), E the squared frequency. The standard equation q̈_j = q_(j+1) + q_(j−1) − 2q_j gives the same
  denominator. H₂(D_N) is 0 for odd N and Z/2 for even N; the masses are scalars, so the value is 1 and W = G.
- **Field.** The denominator of 1/Σ a_k R^k is the product over X^N = 1, which splits over Q into one factor Φ_m for each
  m dividing N. The field is Q(ζ_N); the squared frequencies lie in the real part Q(ζ_N)⁺, degree φ(N)/2, which the
  reflection fixes (28 of 28, N = 3 to 30).
- **Frobenius and L-function.** Frobenius at p sends X to X^p. Its cycles are the degrees of the factors of X^N − 1 modulo p
  (450 of 450, N ≤ 30, p < 60). The record is the zeta function of the algebra Q[C_N] = ∏ Q(ζ_m), that is
  ∏_{m|N} ζ_{Q(ζ_m)}(s). The README's "the zeta functions of Q(ζ_m)" means this product.
- **Constant.** ∏ over the N − 1 moving modes of 2 − 2cos(2πk/N) = N², 199 of 199 (N ≤ 200). Unchanged.

## Rows 2 and 3. The Square and the Triangular Drum

- **(G, d).** The reflections in the edges generate the steps (two parallel reflections make a step of twice the
  width) and a finite point part. Square: Z² ⋊ (Z/2)², and with the drum's own diagonal mirror Z² ⋊ D₄ = p4m. Triangle:
  the edge reflections give Z² ⋊ S₃ (the affine Weyl group of A₂, p3m1), and with the triangle's own mirrors the
  tiling group Z² ⋊ D₆ = p6m. d = 2.
- **Metric.** The edge reflections of the square keep two squared lengths, a s² + b t² (a rectangle); the quarter turn
  (diagonal mirror times edge mirror) fixes one, s² + t², I² = −1. The three edge reflections of the triangle already fix
  one, with I² = −3/4. Checked.
- **W.** 1/(E − |k|²) on the waves exp(I k·x); k runs over the characters of the steps, Z[i] or Z[ω]. Closed words
  allowed: z = ±1 and the spin word of H₂ = Z/2 (square, D₆); value 1.
- **Field.** Q(√I²): Q(i) and Q(ω). Derived.
- **L-function, first term.** Labels of norm N number 4 Σ_{d|N} χ₋₄(d) and 6 Σ χ₋₃(d) (20,000 of 20,000 each). Frobenius at
  p decides the prime levels; multiplicativity comes from unique factorisation, which follows from the metric by hand:
  every point of the plane is within √(1/2) of Z[i] and √(1/3) of Z[ω], both below 1, so division with remainder holds.
- **The subtracted ζ(2s) (point to settle).** It comes from the **edge reflections**, through the sign −1 that an edge at rest
  puts on each. A label on an edge mirror is fixed by that reflection, so its signed sum is 0 (sin(m x) sin(0·y) = 0).
  Each orbit of the turns of norm N contains one such label exactly when N is a square, a whole number times a unit, and
  modes = Σ χ(d) − [N is a square], 20,000 of 20,000 for each drum. ζ(2s) is the series of a mirror line: d = 1, norm m².
  The square's diagonal mirror is not an edge, puts no sign, and removes nothing: at norm 50 the mode (5, 5) on the
  diagonal is kept. Free edges put the sign +1, and the term is +ζ(2s).
- **Constant.** The first 16 levels: square 2, 5, 8, 10, 13, 17, 18, 20, 25, 26, 29, 32, 34, 37, 40, 41 with 1 or 2
  modes; triangle 3, 7, 12, 13, 19, 21, 27, 28, … . Unchanged.

## Row 4. Heat in a Ring

- **(G, d).** The turns of the ring and its reflection, O(2). d = 1, metric s², I = e₁, I² = 1.
- **W.** 1/(E − k²) on exp(Ikθ), E the rate of decay; the heat equation u_t = u_xx gives the same denominator. The full turn
  is 1, so k is whole. No closed words; W = G.
- **Field.** Q, from I² = 1; for odd d the field is Q(√(I² m)) and here m = k² is a square.
- **L-function.** The reflection pairs k and −k, and the norm is k²: Σ_{k≠0} (k²)^(−s) = 2ζ(2s). Checked at s = 2.
- **Constant.** θ(π) = π^(1/4)/Γ(3/4) = 1.0864348112133080146, 20 digits; the mirror θ(t) = √(π/t)θ(π²/t) at 40 of 40
  times. Unchanged. The mirror is Poisson summation, an outside input.

## Row 10. Graphene Where the Bands Touch

- **(G, d).** The honeycomb: Z² ⋊ D₆ = p6m, two atoms per cell. The half turn σ swaps the atoms and inverts the steps,
  σ x σ = 1/x. C₃ fixes the metric, I² = −3/4. d = 2.
- **W.** D = σ(1 + x + y), the sum of one bond letter over C₃. Then D² = (1 + 1/x + 1/y)(1 + x + y) = P (checked, an exact
  identity), the d = 1 piece of C₃ on (1, x, y) in docs/CHAIN.md. Closed words: z = ±1 (−1 is Kitaev's flux in
  docs/CHAIN.md) and H₂(D₆) = Z/2; value 1. Mark "consistent": the choice of the shortest bond orbit is the README's
  "nearest atoms" and is not forced by G.
- **Field.** At touching, 1 + X + Y = 0 = 1 + 1/X + 1/Y forces XY = 1 and X² + X + 1 = 0: X = ω. Q(ω).
- **L-function.** Solutions mod p: 1 + χ₋₃(p), 45 of 45 primes below 200. The two points form one orbit of Frobenius, and
  their zeta function is that of Q(ω), ζ(s)L(s, χ₋₃).
- **Constant.** The mean of log|E| is 0.32306594721945051409 = 3√3 L(2, χ₋₃)/(4π), 20 digits. Unchanged. That this mean is
  L(2, χ₋₃) (Smyth) and that it is the entropy of dimers (Kasteleyn) are outside inputs.

## Row 16. Particle on a Ring With A = 1/5 (point to settle)

- **What A = 1/5 is.** A gauge choice is not an object. The object is the value of one closed word: the full turn of the
  ring, a central word of the cover R of the turns SO(2), with the value z = e^(2πI·A) = e^(2πI/5). The waves of W with
  this value are exp(I(k + 1/5)θ). A → A + 1 leaves z, and the response, unchanged (checked to 10⁻²⁹).
- **(G, d).** d = 1. The turns SO(2) stay. The reflection θ → −θ sends z to 1/z and so maps the system to A = −1/5; it is
  a symmetry only together with complex conjugation, z → z̄. G = SO(2) × {reflection∘conjugation}.
- **Field.** z lies in Q(ζ₅), degree 4. The surviving symmetry is the Galois element z → z̄, whose fixed field is
  Q(ζ₅)⁺ = Q(√5). Derived.
- **W and the constant.** The response is 4π²/|1 − z|², the metric of the ring of row 1 read on the closed word:
  28.566851342925479362, the same as Σ 1/(k + 1/5)² and as 12ζ(2) + (25/2)L(2, χ₅), 20 digits. Unchanged. The closed form
  π²/sin²(πA) is classical and is an outside input.
- **Frobenius.** z → z^p is the system at A = p/5. Its response is π²(2 + 2χ₅(p)/√5), 24 of 24 primes below 100; at p = 2
  the values 1/5 and 2/5 are exchanged.
- **L-function.** The labels are |5k + 1|/5, the whole numbers ≡ ±1 mod 5. Only the even characters mod 5 survive, the
  trivial one and χ₅: 5^(2s)·½[(1 − 5^(−2s))ζ(2s) + L(2s, χ₅)], checked at s = 1, 2, 3. The README's "ζ(2s) and
  L(2s, χ₅)" names the two pieces without the factor at 5.

## Row 17. Molecule at a Turn (checked against docs/CHAIN.md)

- **(G, d), W, field.** As in docs/CHAIN.md: SO(3), d = 3, metric s² + t² + u², W = x/|x|³ with the spinor word −1
  (value 1 on whole j), characters (yᵐ − y⁻ᵐ)/(y − y⁻¹) = sin(mα/2)/sin(α/2), fields Q(i), Q(ω), Q(√−2) from (y − y⁻¹)².
  The README row agrees.
- **The argument 2s against s.** docs/CHAIN.md weights the harmonics of dimension m by W, which gives 1/m and L(s, χ). The
  README sums over the energies, with weight exp(−j(j + 1)t) and j(j + 1) + ¼ = (m/2)², which gives L(2s, χ). The two
  agree: the energy is the square of the first-order operator 2D − 1 = m. The README should say "in powers of (m/2)²".
- **Correction: the factor at 2.** Whole j gives odd m only. For χ₋₄ and χ₋₈, χ(2) = 0 and nothing changes. For the third
  turn χ₋₃(2) = −1, and Σ_{m odd} χ₋₃(m)/m^(2s) = (1 + 2^(−2s))L(2s, χ₋₃): 0.97662801612060787108 against
  L(2, χ₋₃) = 0.78130241289648629687 at s = 1, 20 digits. docs/CHAIN.md states it as "the prime 2 left out".
- **The nuclear weights 1 and 3 from G.** Two spins of dimension 2 give 4 states; the swap has trace 2, so 3 are symmetric
  and 1 antisymmetric (checked). That protons change sign under the swap (spin and statistics) and the rotational
  constant 85.3 K remain outside inputs.
- **Constant.** Shares of para-hydrogen 99.82 %, 50.62 %, 25.07 % at 20, 77, 300 K. Unchanged.

## Row 23. SU(3) (point to settle)

- **d.** D = e_a E_a − ½T acts on the 8 directions of the group, which SU(3) does not split. The metric there is
  f_acd f_bcd = 3δ_ab, and for d = 8 positive, I² = (−1)^28 · det = +1: the field of d = 8 is Q. The labels (a, b) are the
  characters of the torus, d = 2, the 2 of the split 8 = 2 + 6, and the field comes from there.
- **G on the labels.** The Weyl group S₃ of order 6, generated by two reflections of the weights, keeps one metric,
  a² + ab + b², with I² = −3/4 (checked). Its three turns give Q(ω), as for the triangular drum.
- **W.** SU(3) is the cover of the adjoint group PSU(3), and its closed words are the centre Z/3 = {1, ω, ω²}: ω·1 has
  determinant 1 (checked). The value is ω^(a−b): ω on the 3 = (2, 1), ω² on 3̄, 1 on the 8 = (2, 2). So Q(ω) arises twice,
  from the Weyl turns that fix the metric and from the value of the central word.
- **L-function and the subtracted ζ(2s).** Labels a, b ≥ 1 counted by a² + ab + b² give ζ(s)L(s, χ₋₃) − ζ(2s), the count of
  row 3 (20,000 of 20,000). The −ζ(2s) is the sign character of the Weyl reflections in Weyl's alternating sum: a label on a
  Weyl mirror gives 0, as an edge at rest does. Rows 3 and 23 are one structure.
- **Constant.** Casimirs from the Gell-Mann matrices: 4/3 on the 3 and 3 on the 8, equal to (a² + ab + b² − 3)/3;
  dimensions ab(a + b)/2 = 3 and 8; the trace of the adjoint on the torus is |χ₃|² − 1, so 3 ⊗ 3̄ = 8 + 1 (20 of 20 points).
- **Correction.** The README writes "D² = 4/3 … and 3". These are the Casimir C, the scalar part of (e_a E_a)². The D of
  the row, with −½T, has D² = (a² + ab + b²)/3 = 7/3 and 4, which is C + 1, the 1 being the vacuum (1, 1)
  (systems-fields). The scale f f = 3 is a choice of length on the group; the ratio 4 : 9 is from G.

## Not Derived

| Row | Item | What Is Missing |
|---|---|---|
| 4 | the mirror θ(t) = √(π/t)θ(π²/t) | Poisson summation |
| 10 | D as the shortest C₃ orbit of a bond | a reason in G for the shortest orbit (the README's "nearest atoms") |
| 10 | mean of log\|E\| = L(2, χ₋₃) value; entropy of dimers | Smyth's evaluation; Kasteleyn's theorem |
| 16 | Σ 1/(k + a)² = π²/sin²(πa) | the partial fractions of the cotangent |
| 17 | the swap sign of protons; 85.3 K | spin and statistics; measurement |
| 23 | the absolute scale of 4/3 and 3 | the length f f = 3 on the group |
