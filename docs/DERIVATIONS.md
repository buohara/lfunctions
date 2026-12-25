# Derivations of the Computed Systems

Each computed system of the [README](../README.md) is derived here from its generators and their commutators. The order is the same every time: the commutators, the products of the letters (the blades), the pseudoscalar I, and D⁻¹ in closed form.
A constant is given when it follows from D⁻¹. The Frobenius step is not used, and it is treated as open in the last section.

The document is written so that a reader can refute it. Every claim has a number, and the script tests each number:

```sh
python3 experiments/mesh_lfunction/derivations.py          # 105 claims, about 6 seconds; the exit code is the number that failed
python3 experiments/mesh_lfunction/derivations.py 5 6      # systems 5 and 6 only
python3 experiments/mesh_lfunction/derivations.py break    # 8 copies with one ingredient changed in each
```

The script needs numpy and mpmath. It reads nothing from this repository and takes no published value as an input.

| Mark | Meaning | How It Is Refuted |
|---|---|---|
| exact | whole-number or fraction arithmetic in the group algebra, with D built from its definition | one coefficient that differs |
| two ways | the closed form against a separate sum or integral | a difference beyond the digits shown |
| compared | the value agrees with a known closed form that is not derived here | it is not counted as a derivation |
| control | a wrong statement that has to fail | the control passes |

The last command changes one ingredient at a time: x − 1 in both parts of D, a wrong product of letters, a missing sign in the outer product, xy = yx in place of xy = −yx, a wrong I², and three others. Each of the 8 changed copies fails at claims that use the ingredient.
The algebra written out in the text and not covered by a claim number is meant to be checked by hand.

## 1. What Is Assumed

| # | Assumption |
|---|---|
| A1 | G is given by generators and relations. The generators are translations x, y, … and turns r. |
| A2 | Each letter e multiplies by the geometric product, in which the square of a vector is a number. Then eᵢ∧ and eᵢ· obey eᵢ∧ eⱼ· + eⱼ· eᵢ∧ = eᵢ·eⱼ, and two of the same kind anticommute. |
| A3 | D f = Σ eᵢ ∧ (xᵢ − 1)f + eᵢ · (1 − xᵢ⁻¹)f, one letter for each of d elements xᵢ. |
| A4 | G keeps D². The turns carry the generator x to a set S of elements, its orbit, with u and u⁻¹ counted once. The number part (grade 0) of −D² is the sum of \|1 − u\|² over S, where \|1 − u\|² = (1 − u)(1 − u⁻¹) = 2 − u − u⁻¹. The factor 1 in front fixes the scale. |
| A5 | On the characters used, every element of G keeps lengths. |
| A6 | Where the translations can be as small as one likes, D is the limit of small x − 1, and xᵢ − 1 becomes a rate of change Xᵢ. |

**The number i.** It is not put in. On a character with x ≠ x⁻¹, the element J = (x − x⁻¹)/|x − x⁻¹| commutes with the translations, and J² = −1 because (x − x⁻¹)² = x² + x⁻² − 2 = −|x − x⁻¹|². It is written i below. I is the product of the letters and is a different object.

## 2. Lemmas

### L1. D² for Commuting Translations

The terms eᵢ∧ eⱼ∧ and eᵢ· eⱼ· cancel in pairs, because the letters anticommute and the translations commute. The mixed terms give

D² = −Σ (eᵢ·eⱼ)(1 − xᵢ)(1 − xⱼ⁻¹).

It is a number on every character and the same on all 2ᵈ grades (L1, exact, for letters with arbitrary products).

### L2. The Commutator Terms

When the translations do not commute, four terms are added:

D² = −Σ (eᵢ·eⱼ)(1 − xⱼ⁻¹)(1 − xᵢ) + Σ_{i<j} eᵢ∧eⱼ∧ [xᵢ, xⱼ] + Σ_{i<j} eᵢ·eⱼ· [xᵢ⁻¹, xⱼ⁻¹] + Σ_{i≠j} eᵢ∧ eⱼ· [xⱼ⁻¹, xᵢ].

This holds for xy = z yx with z free (L2, exact).

### L3. The Blades Are Forced by the Orbit

For two elements u and v, (1 − u)(1 − v⁻¹) + (1 − v)(1 − u⁻¹) = |1 − u|² + |1 − v|² − |u − v|². Put into L1, this gives

−D² = Σ aᵢ |1 − uᵢ|² + Σ_{i<j} bᵢⱼ |uᵢ − uⱼ|², with bᵢⱼ = −eᵢ·eⱼ and aᵢ = Σⱼ eᵢ·eⱼ.

The elements |1 − u|² for different u are independent, so A4 leaves no freedom:

- eᵢ·eⱼ = −1 when uᵢuⱼ⁻¹ is in S, and 0 otherwise;
- eᵢ² = the number of elements among 1 and the other uⱼ that differ from uᵢ by an element of S.

The uᵢ are independent, so the elements uᵢ and uᵢuⱼ⁻¹ in the sum are all different, and the list of them has to hold the whole orbit. All such choices of d elements were enumerated, and I² does not depend on the choice.

| Turns; Orbit S of x | d | Elements With Letters | Blades | I² | Choices With the Same I² |
|---|---|---|---|---|---|
| quarter turn: x, y | 2 | x, y | e₁² = e₂² = 1, e₁·e₂ = 0 | −1 | 12 of 12 |
| three turns: x, y, xy | 2 | x, xy | e₁² = e₂² = 2, e₁·e₂ = −1 | −3 | 6 of 6 |
| cube: x, y, w, the edges | 3 | x, y, w | squares 1, products 0 | −1 | 128 of 128 |
| cube: v₁, v₂, v₃, v₄, the diagonals, with v₁v₂v₃v₄ = 1 | 3 | v₁, v₁v₂, v₁v₂v₃ | squares 2; e₁·e₂ = e₂·e₃ = −1, e₁·e₃ = 0 | −4 | 24 of 24 |
| cube: the 6 diagonals of the faces | 3 | xy, xw, yw | squares 3, products −1 | −16 | 8 of 8 |

I = e₁ ∧ … ∧ e_d. For d = 2, I² = (e₁·e₂)² − e₁²e₂². In general I² = (−1)^(d(d−1)/2) times the determinant of the table of products eᵢ·eⱼ. For three turns, dividing every letter by √2 gives e₁² = e₂² = 1, e₁·e₂ = −1/2 and I² = −3/4, the scale used in [CHAIN.md](CHAIN.md).

Two wrong choices are kept as controls. Perpendicular letters on x and xy give a D² that the third of a turn changes. Letters on x and y at 120 degrees give the list x, y, xy⁻¹, which does not hold the orbit.

### L4. The Inverse

D² commutes with D, so D⁻¹ = D/D² wherever D² is not 0. With a number m, (D − m)⁻¹ = (D + m)/(D² − m²). The places where D² = 0 are the residues.

For commuting translations −D² is 0 only on the character 1. Statements about D⁻¹ there are made on the other characters, and D⁻¹ is set to 0 on the character 1.

### L5. The Inverse for Small Translations

A4 gives D² = Σ Xᵢ² in perpendicular letters of length 1. All rotations of the d directions keep it, so its inverse at a distance v from the source is K = v f(|v|). Then D K = d·f + |v| f′, which is 0 away from the source only for f = c/|v|ᵈ. The factor c is fixed by one unit of source:

**K = v/(S_d |v|ᵈ)**, with S_d the area of the unit sphere: 2, 2π, 4π, 2π² for d = 1, 2, 3, 4.

The inverse of −D² is −ln|v|/2π for d = 2, 1/(4π|v|) for d = 3 and 1/(4π²|v|²) for d = 4.

### L6. A Subgroup That Acts by a Sign

If a subgroup W of G acts on the states by numbers χ(g), the inverse on those states is Σ χ(g) K(v − g v₀) over g in W.

### L7. Two Means

**One character.** Let λ + λ⁻¹ = A with 0 < λ < 1. Then 1/(A − y − y⁻¹) = Σ λ^|n| yⁿ/(λ⁻¹ − λ), so the coefficient of 1 is 1/√(A² − 4).

**Two factors.** Let agm(a, b) be the common limit of the arithmetic and the geometric mean. For J(a, b) = ∫ dt/√((t² + a²)(t² + b²)) over the line, the substitution t → (t − ab/t)/2 gives J(a, b) = J((a + b)/2, √(ab)). At a = b = m the integral is π/m, so J(a, b) = π/agm(a, b). With t = tan(β/2),

**mean over β of 1/√((A − B cos β)(C − D cos β)) = 1/agm(√((A − B)(C + D)), √((A + B)(C − D)))**.

### L8. A Sum Over Elements Cut in Two

On a circle the sum over the elements of a Gaussian equals the sum over the characters of a Gaussian, since both solve ∂f/∂t = X²f from the same source. Writing |g|^(−2s) as an integral over t and cutting it at t = 1 gives, for χ(g) = ±1 on whole vectors g of d directions,

π^(−s)Γ(s) Σ χ(g)/|g|^(2s) = Σ_{g≠0} χ(g) Γ(s, π|g|²)/(π|g|²)ˢ + Σ_{k≠0} Γ(d/2 − s, π|k|²)/(π|k|²)^(d/2−s) − 1/s − [1/(d/2 − s) if χ = 1].

Here k runs over the characters: whole vectors for χ = 1, and vectors with every entry half an odd number for χ(g) = (−1)^(sum of g). Both sums fall as exp(−π|g|²).

## 3. The Systems

### 1. Ring of N Masses

**Commutators.** One translation x with xᴺ = 1. A mirror carries x to x⁻¹. d = 1.

**Blades and I.** The orbit is x alone, so e² = 1 and I = e, I² = 1.

**D².** −D² = 2 − x − x⁻¹.

**D⁻¹.** Let K = Σ (n/N − (N − 1)/2N) xⁿ, n = 0 to N − 1. In (x − 1) Σ n xⁿ every coefficient is −1 except that of 1, which is N − 1. So (x − 1)K = 1 − (1/N)Σ xⁿ, which is 1 on every character other than 1. Hence

**D⁻¹ = e·K + e∧ xK.** The coefficients are the places n/N on the ring, less their mean.

**Constants.** The coefficient of xⁿ in 1/(−D²) is (N² − 1)/12N − n(N − n)/2N. The product of −D² over the characters other than 1 is N², since ∏(t − ζᵏ) = 1 + t + … + t^(N−1) is N at t = 1.

**Not from G.** Nothing. Mass and spring set the scale. *Claims 1.1 to 1.3, exact.*

### 2. Square Drum

**Commutators.** Small translations X, Y with [X, Y] = 0. A quarter turn carries X to Y and Y to −X. The four walls are mirrors. Two parallel mirrors make a translation by twice the side, 2π for the side π. d = 2.

**Blades and I.** e₁² = e₂² = 1, e₁·e₂ = 0, I = e₁e₂, I² = −1. A vector is v = s e₁ + t e₂ = e₁z = z̄e₁, with z = s + tI and z̄ = s − tI its mirror. Since |v|² = zz̄, the inverse of L5 is v/(2π|v|²) = (1/(2πz)) e₁.

**D⁻¹.** The state is 0 on a wall, so each mirror acts as −1. By L6 the inverse is the sum of 1/(2π(z − g w)) over the translations and the four images w, −w (sign +), w̄, −w̄ (sign −). Let P(z) = 1/z² + Σ (1/(z − λ)² − 1/λ²) over the translations λ ≠ 0. It is the sum over the translations of the rate of change
of 1/z, with the sign changed. Then

**(−D²)⁻¹ = −(1/2π) ln |(P(z) − P(w))/(P(z) − P(w̄))|**, and D⁻¹ = −D(−D²)⁻¹.

Proof. P takes each value twice in a cell, so the numerator is 0 only at ±w and the denominator only at ±w̄, which are the four images. On a wall, z and its mirror image differ by a translation or a sign, so P(z) is its own mirror, and real, there, the ratio has size 1, and the logarithm is 0.

**Not from G.** That the walls act as −1. *Claim 2.1 exact; 2.2 to 2.4 two ways, against the images and against the sum over m² + n², 12 digits.*

### 3. Triangular Drum

**Commutators.** Small translations X, Y with [X, Y] = 0, and a third of a turn r with r X r⁻¹ = Y, r Y r⁻¹ = −X − Y. The three walls are mirrors, at a triangle with side 1. d = 2.

**Blades and I.** From L3, e₁² = e₂² = 2 and e₁·e₂ = −1 on x and xy, so I² = −3. On the character (m, n) of the drum, −D² is m² + mn + n² up to scale.

**D⁻¹.** The mirrors make the translations Λ = I√3 · {a + bω}, with ω a third of a turn. The images of w are w, ωw, ω²w (sign +) and w̄, ωw̄, ω²w̄ (sign −). The rate of change P′ of the function P of Λ satisfies P′(ωz) = P′(z) and takes each value three times. By the argument of system 2,

**(−D²)⁻¹ = −(1/2π) ln |(P′(z) − P′(w))/(P′(z) − P′(w̄))|**.

**Not from G.** That the walls act as −1. *Claim 3.1 exact; 3.2 and 3.3 two ways, 11 digits.*

### 4. Heat in a Ring

**Commutators.** Small translations x(t) with x(s)x(t) = x(s + t) and x(2π) = 1. d = 1.

**Blades and I.** e² = 1, I = e.

**D⁻¹.** D = eX. The inverse rises by 1 at the source and falls evenly elsewhere, because the character 1 is removed:

**D⁻¹ = e(1/2 − t/2π)** for 0 < t < 2π, the limit of system 1.

Its value on the character k is e/(ik). Integrating once more with mean 0, (−D²)⁻¹ = π/6 − t/2 + t²/4π.

**Constant.** 2π(−D²)⁻¹ at the source is **π²/3**. It is the sum of 1/k² over k ≠ 0, which is the excess heat at the source added over all time.

**Not from G.** Nothing. The conductivity sets the scale. *Claims 4.1 and 4.2, two ways.*

### 5. Electron in a Square Crystal

**Commutators.** xyx⁻¹y⁻¹ = 1, r x r⁻¹ = y, r y r⁻¹ = x⁻¹. d = 2.

**Blades and I.** e₁² = e₂² = 1, e₁·e₂ = 0, I² = −1.

**D².** −D² = 4 − x − x⁻¹ − y − y⁻¹.

**D⁻¹.** Let E − 4 = m². By L4, 1/(E − 4 − D²) is the inverse of −D² with the energy added. L7 is used for y and then for x: the first gives 1/√((E − 2 − 2cos θ)(E + 2 − 2cos θ)), and the second gives

**coefficient of 1 = 1/agm(E, √(E² − 16))** for every E > 4.

**Constant.** At E = 5 it is 1/agm(5, 3) = 0.25404984002426.

**Not from G.** The energy E. *Claims 5.1 and 5.2 exact; 5.3 two ways at E = 5, 6 and 9, against Σ C(2n, n)²/E^(2n+1), 14 digits.*

### 6. Square Crystal in Half a Unit of Field

**Commutators.** xyx⁻¹y⁻¹ = −1, with the same quarter turn. X = x² and Y = y² commute with everything. d = 2.

**Blades and I.** The grade 0 part of D² is that of system 5, so e₁² = e₂² = 1, e₁·e₂ = 0, I² = −1.

**D².** Write −D² = 4 − s + c, with s = x + x⁻¹ + y + y⁻¹ and c the commutator terms of L2. Every element in c is x^(±1)y^(±1) up to a sign, and it anticommutes with x and with y, so sc = −cs. Also c² = 4, and s² = 4 + T with T = X + X⁻¹ + Y + Y⁻¹. Therefore

(−D² − 4)² = 8 + T on all four grades.

**D⁻¹.** With Q = −D² this reads Q(8 − Q) = 8 − T, so

**D⁻¹ = −D(8 + D²)/(8 − T)**.

T is the sum of the neighbours of a square crystal with the translations X, Y, and 8 plays the part of E in system 5. The coefficient of 1 in 8 + D² is 4. Hence

**coefficient of 1 in (−D²)⁻¹ = 4/agm(8, 4√3) = 0.536591003575**.

No energy is put in. The inverse exists because the least −D² is 4 − 2√3, by the [proof of the gap](SEARCH.md#the-proof-of-the-cauchy-condition-25-december-2026).

**The number on the card.** It uses grade 0 alone, where s² = 4 + T. Then 1/(E − s) = (E + s)/(E² − 4 − T), and the coefficient of 1 is E/agm(E² − 4, √((E² − 4)² − 16)). At E = 3 it is 3/agm(5, 3) = 0.762149520073.

**Not from G.** Nothing for the first number. For the second, E = 3 and the choice of grade 0. *Claims 6.1 and 6.2 exact; 6.3 to 6.5 two ways.*

### 7. Graphene

**Commutators.** The atoms are the elements of a group. Each atom has three neighbours, reached by the half turns h₁, h₂, h₃ about the middles of its three bonds:

h₁² = h₂² = h₃² = 1, (h₁h₂h₃)² = 1, and a third of a turn carries h₁ → h₂ → h₃ → h₁.

The half turns do not commute: h₁h₂h₁h₂ is the square of the translation h₁h₂. d = 2.

**Blades and I.** The orbit has three elements and there are two directions. The third of a turn makes the three letters equal in length, with one common product c. In two directions e₁∧e₂∧e₃ = 0, so 1 − 3c² + 2c³ = (1 − c)²(1 + 2c) = 0. The root c = 1 has all the letters on one line. So c = −1/2, and e₁ + e₂ + e₃ = 0.
I = e₁∧e₂ and I² = −3/4.

**D.** Since h⁻¹ = h, D = Σ Eᵢ(hᵢ − 1) with Eᵢ = eᵢ∧ − eᵢ·. The sum of the Eᵢ is 0, so D = E₁h₁ + E₂h₂ + E₃h₃. The rules of the letters give Eᵢ² = −1 and E₁E₂ + E₂E₁ = 1. Let ω = (E₁E₂)². Then ω² + ω + 1 = 0, E₁⁻¹E₂ = ω², E₁⁻¹E₃ = ω, and

**D = E₁(h₁ + ω²h₂ + ωh₃).**

**D².** With translations x and y of the crystal, −D² = |1 + ωx + ω²y|² on one half of the grades, and the same with ω and ω² exchanged on the other half. The number part alone is (9 − H²)/2, with H = h₁ + h₂ + h₃.

**D⁻¹.** D⁻¹ = D/D² with this D². The residues sit where 1 + ωx + ω²y = 0. That happens at x = y = 1 and at x = ω, y = ω², which are the two places where the bands of graphene touch. They are zeros of D², with no energy put in.

**Constant.** The standard equation has the values |H| = |1 + x + y|. The change x → ωx, y → ω²y carries one into the other, so every mean over the characters is the same. The mean over y of ln|a + y| is ln max(|a|, 1), so

**mean of ½ ln(−D²) = (1/π)∫₀^(2π/3) ln(2cos(a/2)) da = (1/π) Σ (−1)^(n+1) sin(2πn/3)/n² = 0.323065947219**.

**Not from G.** Nothing for the number. Its reading as the entropy of dimers on the honeycomb is a theorem from outside. *Claims 7.1 to 7.4 exact; 7.5 on 100 of 100 characters; 7.6 two ways.*

### 8. Vortex Lattice of a Superconductor

**Commutators.** Small translations with [X, Y] = Z, and Z commutes with both. By A5 the elements exp(tZ) keep lengths, so on a character Z² = −B² with B a real number, taken greater than 0. d = 2.

**Blades and I.** e₁² = e₂² = 1, e₁·e₂ = 0 for the quarter turn, I = e₁e₂, I² = −1. For three turns the metric of system 3 is used.

**D².** D² = X² + Y² + IZ. The element IZ/B squares to (−1)(−1) = 1, so it is ±1 on two halves of the grades. Let J = Z/B, with J² = −1, a = X − JY and a† = −X − JY. Then a†a = −(X² + Y²) − B and aa† − a†a = 2B, so a†a has the values 2Bn, n = 0, 1, 2, …. On the two halves −D² = 2Bn and 2B(n + 1).

**D⁻¹.** D⁻¹ = −D/2Bn for n ≥ 1. At n = 0 there is a residue: the states with **aψ = 0**, which is Dψ = 0. The projection on them is the sum over all translations g of exp(−B|g|²/4) g, times B/2π.

**Constant.** Let the translations of a lattice Λ with area 2π/B commute and act on ψ by numbers of size 1. There is one such ψ. A wave exp(ik·v) restricted to the states with aψ = 0 is exp(−|k|²/4B) times the translation by |k|/B across k. For k in the dual of Λ that translation is in Λ. So the waves in |ψ|² have the sizes exp(−B|g|²/4), and

**mean of |ψ|⁴ / (mean of |ψ|²)² = Σ exp(−π|g|²/area)** over g in Λ: 1.180340599016 for the quarter turn and 1.159595266964 for three turns.

**Not from G.** The equation of the superconductor, which makes this ratio the quantity to be least, and one unit of field for each cell. *Claim 8.1 exact; 8.2 and 8.3 two ways, with ψ built on a grid.*

### 9. Rock Salt

**Commutators.** Small translations X, Y, W of space, all commuting, and the 48 turns and mirrors of the cube. d = 3.

**Blades and I.** Squares 1, products 0. I = e₁e₂e₃ and I² = −1.

**D⁻¹.** **K = v/(4π|v|³)**, and (−D²)⁻¹ = 1/(4π|v|).

**Constant.** The translations of the crystal along the edges change the sign of the charge, so χ(g) = (−1)^(sum of g). By L6 the potential at one charge is Σ χ(g)/|g|, and by L8 with s = 1/2 it is −1.747564594633.

This is a sum of the closed form over the crystal. No closed form for the sum follows from this derivation.

**Not from G.** The charges ±1. *Claim 9.1 exact; 9.2 and 9.3 two ways, against cubes of charges, 6 digits.*

### 10. Caesium Chloride

**Commutators.** The translations of space as in system 9. The crystal is generated by the four half translations v₁, …, v₄ along the diagonals of the cube, with v₁v₂v₃v₄ = 1. Each changes the sign of the charge, and four signs multiply to 1, as the relation requires. d = 3.

**Blades and I.** For the finite translations L3 gives squares 2, products −1, 0, −1 and I² = −4. For the small translations of space, squares 1, products 0 and I² = −1.

**D⁻¹.** K = v/(4π|v|³), as in system 9.

**Constant.** The sum of ±1/|g| over the crystal, in units of the nearest distance √3/2, is −1.762674773071 by L8. No closed form for the sum follows from this derivation.

**Not from G.** The charges ±1. *Claim 10.1 exact; 10.2 two ways, 5 digits. The cells of the comparison have the second moment 3/4, which shifts the potential inside by −(2π/3)(3/4) = −π/2, and this is taken off.*

### 11. The Three Cubic Crystals

**Commutators.** Three commuting translations and the turns of the cube. The turns act on the generator in three ways, with the orbits of L3: the edges, the diagonals of the cube, and the diagonals of the faces. d = 3.

**Blades and I.** From L3: I² = −1, −4 and −16.

**D².** −D² = 6 − Σ, 8 − Σ and 12 − Σ, with Σ the sum of the neighbours. With p, q, r = 2cos α, 2cos β, 2cos γ, Σ is p + q + r, pqr and pq + qr + rp.

**D⁻¹.** L7 is used twice in each case. It leaves one mean over an angle t:

| Crystal | Coefficient of 1 in E/(−D²) | Value |
|---|---|---|
| simple, E = 6 | mean of 6/agm(10 − 2cos t, 2 − 2cos t) | 1.51638606 |
| body-centred, E = 8 | mean of 1/agm(1, sin t) | 1.39320393 |
| face-centred, E = 12 | mean of 12/agm(16, 8 sin t) | 1.34466118 |

For the face-centred crystal the mean over r is 1/√((12 − pq)² − 4(p + q)²). Its two factors are (12 − 2p) − q(p + 2) and (12 + 2p) − q(p − 2), and L7 gives 1/agm(16, 8|sin α|).

**Not from G.** Nothing. The value of E is where the inverse is taken without an added energy. The forms of these numbers in gamma functions are due to Watson (1939) and are not derived here. *Claims 11.1 to 11.3 exact; 11.4 to 11.6 two ways, 5 digits; 11.7 compared.*

### 12. Checkerboard of Charges

**Commutators.** The small translations of space as in system 9. The charges are moved by the translations x and y of a plane, which commute and are carried into each other by a quarter turn. d = 3 for D, and 2 for the charges.

**Blades and I.** As in system 9 for D, and as in system 5 for the plane.

**D⁻¹.** K = v/(4π|v|³).

**Constant.** Σ (−1)^(s+t)/√(s² + t²) = −1.615542626713 by L8 with d = 2, s = 1/2. Its closed form needs the count of whole vectors of each length, which belongs to the Frobenius step.

**Not from G.** The charges ±1. *Claims 12.1 and 12.2 two ways, 6 digits.*

### 13. Rock Salt in Four Dimensions

**Commutators.** Four commuting small translations and the quarter turns that carry each direction to any other. d = 4.

**Blades and I.** Squares 1, products 0. I = e₁e₂e₃e₄ and I² = 1.

**D⁻¹.** **K = v/(2π²|v|⁴)**, and (−D²)⁻¹ = 1/(4π²|v|²).

**Constant.** Σ (−1)^(sum of g)/|g|² = −2.772588722240 by L8 with s = 1. It equals −4 ln 2, and the proof needs the count of whole vectors of each length.

**Not from G.** The charges ±1. *Claim 13.1 exact; 13.2 and 13.3 two ways, 5 digits; 13.4 compared.*

### 14. Grids of Resistors

**Commutators.** Those of system 5 for the square. For the triangle, xy = yx, r x r⁻¹ = y, r y r⁻¹ = (xy)⁻¹. d = 2.

**Blades and I.** Square: squares 1, product 0, I² = −1. Triangle: squares 2, product −1, I² = −3.

**D².** −D² = 4 − Σ and 6 − Σ.

**D⁻¹.** The resistance between 1 and g is the coefficient of 1 in (2 − g − g⁻¹)/(−D²). From the equation (−D²)G = 1, the sum of R(gu) − R(g) over the neighbours u is 2 at g = 1 and 0 elsewhere.

**Constants.**

| Resistance To | Derivation | Value |
|---|---|---|
| x, square | the four neighbours are carried into each other, and 4R = 2 | 1/2 |
| xy, square | with xy = u² and xy⁻¹ = v², −D² = 4 − 4cos α cos β and 2 − u² − u⁻² = 4sin²α. The mean over β is 4sin²α/√(16 − 16cos²α) = \|sin α\| | 2/π |
| x, triangle | six neighbours, and 6R = 2 | 1/3 |
| x²y, triangle | with c = cos φ, the mean over the second angle leaves the mean over φ of (2 − c² − \|sin φ\|√(4 − c²))/c², whose antiderivative is 2tan φ − φ − √(4 − c²)/c − arcsin(c/2) | 2√3/π − 2/3 |
| x², triangle | the rule at g = x: 0 + R(x²) + 2R(x) + 2R(x²y) = 6R(x) | 8/3 − 4√3/π |

**Not from G.** Nothing. The resistance of one bond sets the scale. *Claims 14.1 and 14.2 exact; 14.3 to 14.7 two ways, 10 digits.*

### 15. Particle on a Ring, With a Full Turn of Value c

**Commutators.** Small translations x(t) with x(2π) = c, a number of size 1. d = 1.

**Blades and I.** e² = 1, I = e.

**D⁻¹.** D = eX. The inverse is constant away from the source and rises by 1 there. After a full turn it is multiplied by c, so a constant κ has κ − κ/c = 1, and

**D⁻¹ = e/(1 − c⁻¹)**, one number at every place.

**Constant.** (−D²)⁻¹ is a straight line α + βt with β(1 − c⁻¹) = −1 and α + 2πβ = cα. So α = 2π/|1 − c|², and

**2π(−D²)⁻¹ at the source = 4π²/|1 − c|²**, the sum of 1/(k + a)² over whole k for c = exp(2πia).

For c⁵ = 1, |1 − c|² = 2 − c − c⁻¹ is a root of u² − 5u + 5 = 0, which is (5 − √5)/2 or (5 + √5)/2.

**Not from G.** The value c of the full turn, 1/5 of a unit on the card. *Claims 15.1 to 15.3, two ways, 12 digits.*

### 16. Slow Flow Past a Cubic Array of Spheres

**Commutators.** Those of system 9. d = 3.

**Blades and I.** Squares 1, products 0, I² = −1.

**D⁻¹.** The flow u and the force f are vectors, with −D²u + Dp = f and D·u = 0. Taking D· gives p = D⁻²(D·f). Since f = D⁻¹(D·f + D∧f), what is left is f − Dp = D⁻¹(D∧f), and

**u = −D⁻³(D∧f)**.

With (−D²)⁻¹ = 1/(4πr) and (−D²)⁻² = −r/8π, this is u = (f/r + v(v·f)/r³)/8π.

**Constant.** The turns of the cube average v(v·f)/r³ to f/(3r), so each sphere acts as f/(6πr). The sum over the array, less its mean, is 1/a − ξ for a small sphere of radius a, in units of the spacing, with ξ = 2.837297479481 by L8. No closed form for the sum follows from this derivation.

**Not from G.** The condition D·u = 0, the equal forces, and the spheres. *Claims 16.1 to 16.4, two ways; the last to 5 digits, with the shift −π/3 of the comparison cells taken off.*

### 17. Rotations of a Molecule

**Commutators.** Three small rotations with [X₁, X₂] = X₃, [X₂, X₃] = X₁, [X₃, X₁] = X₂. d = 3.

**Blades and I.** Conjugation by X₃ carries X₁ to X₂ and X₂ to −X₁, so the squares are equal and the products are 0. The scale is 1. I = e₁e₂e₃, I² = −1, and I commutes with every letter. X₁² + X₂² + X₃² commutes with the rotations, and it is −C on an irreducible character.

**D².** For small rotations the outer and inner parts join, and D = Σ eᵢXᵢ. The cross terms are e₁e₂[X₁, X₂] and its cycles. With e₁e₂ = I e₃ they add to I D. So

D² − I D + C = 0.

**D⁻¹.** The equation gives it at once:

**D⁻¹ = (I − D)/C.**

**The levels.** (D − I/2)² = −(C + 1/4). On the character with top number l, the values of iX₃ run from −l to l. The top state ψ has (iX₁ − X₂)ψ = 0, which gives C = l² + l. So C + 1/4 = (l + 1/2)², the values of D are −lI and (l + 1)I, and −D² is l² or (l + 1)². The two values of D differ by (2l + 1)I, and 2l + 1 is the number of states.

**Not from G.** The moment of inertia, the temperature and the weights 1 and 3 of the nuclei. The shares of the two kinds of hydrogen on the card use all three, so they are not derived here. *Claims 17.1 and 17.2 exact, with a control; 17.3 to 17.5 two ways, l = 0 to 8.*

### 18. SU(3)

**Commutators.** Let E_ij, i, j = 1, 2, 3, have [E_ij, E_kl] = E_il when j = k, less E_kj when i = l. The combinations with ΣE_ii = 0 are the 8 small motions X_a, with [X_a, X_b] = Σ f_abc X_c. d = 8.

**Blades and I.** Exactly one squared length on the 8 directions is kept by G, so 8 letters can be taken perpendicular and of length 1. I is the product of the 8 letters, and I² = (−1)²⁸ = 1.

**The scale and C.** Let C = ½(Σ E_ij E_ji − ⅓(Σ E_ii)²). On three states Σ E_ij E_ji is 3, so C = ½(3 − ⅓) = 4/3. On the 8 motions themselves, Σ [E_ij, [E_ji, E₁₃]] = 6E₁₃, so C = 3. The factor ½ is the choice of scale.

**D².** The products S_c = −¼ Σ f_cab e_a e_b turn the letters as X_c turns the motions, and they have the value C = 3. The cross terms of D² are −2 Σ S_c X_c. Completing the square with X + S, which has the value C_T,

**−D² = 2C + 3 − C_T.**

**D⁻¹.** D⁻¹ = D/D², one number on each part T of the states and letters taken together:

| Character | C | C_T | −D² |
|---|---|---|---|
| 1 | 0 | 3 | 0 |
| 3 | 4/3 | 4/3, 10/3, 16/3 | 13/3, 7/3, 1/3 |
| 8 | 3 | 0, 3, 6, 8 | 9, 6, 3, 1 |

D⁻¹ exists on the characters 3 and 8, and not on the character 1, where every motion is 0.

**The numbers on the card.** 4/3 and 3 are C, the number part of −D².

**Not from G.** Nothing, apart from the scale. *Claims 18.1 and 18.3 exact; 18.2 and 18.4 two ways.*

## 4. What Is Not Derived

| Item | State |
|---|---|
| Orbit about a black hole; expanding universe | Both start from Einstein's equation. No G and commutators are known here that give a D for them, so they have no derivation. |
| Which generator x is taken | The orbit of x decides the neighbours. It is part of A1. For a material, that only the nearest atoms matter is an assumption. |
| The scale | One factor for each system, set by A4. |
| Energies, charges, the full turn c, walls, the moment of inertia, the temperature | They are listed under each system as not from G. |
| The sums 1.747564594633, 1.762674773071 and 2.837297479481 | They follow as sums of D⁻¹ over a crystal. No closed form is claimed. |
| The gamma-function forms for the cubic crystals | Compared, not derived. |

**Comparison with the record.** The cards rest on 30 recorded values ([cards_from_d.py](../experiments/mesh_lfunction/cards_from_d.py)). Of these, 23 are derived here, and 23 of 23 agree.
The other seven are the count of levels of the square drum, the corner numbers 1/4 and 1/3 of the two drums, an identity for graphene, and the three shares of hydrogen. New here are 0.536591003575 for the whole D of system 6 and the values of −D² of system 18.

**Where another D is in use.** The script cards_from_d.py takes the translations x and y of the triangular grid for graphene, with −D² = 9 − |1 + x + y|². The derivation and the card take the half turns, which carry an atom to its neighbours, and the touching points become the zeros of D². Both give 0.323065947219.
The constants on the cards of systems 6, 17 and 18 use the number part of D² alone, and the derivations give the whole D².

## 5. The Frobenius Step (Open)

The step from D⁻¹ to an L-function is not settled. Five facts are checked, and they are a starting point.

1. **Frobenius moves the elements.** On the ring of system 1, x → xᵖ carries the coefficient of xⁿ in K to that of x^(pn). A sum of the coefficients against a character χ of the numbers modulo N is then multiplied by χ(p) (F.3, exact).
2. **D⁻¹ holds an L-value.** For the real odd characters χ of N = 3, 4, 7, 8, the sum −Σ χ(n)[xⁿ]K times π/√N is L(1, χ) (F.1, two ways). By hand for N = 3: the coefficients of x and x² differ by 1/3, and π/(3√3) = 0.6046.
3. **Modulo p, Frobenius is the p-th power.** (x − 1)ᵖ = xᵖ − 1 modulo p, so the difference in D is carried to its own p-th power (F.2, exact).
4. **The even characters are in D⁻².** For χ(−1) = 1 the sum against K is 0, and the coefficients of 1/(−D²) take its place: the sum of χ(n) times the coefficient of xⁿ, multiplied by 2π²/N^(3/2), is L(2, χ) for N = 5, 8, 12 (F.6, two ways). By hand for N = 5: the sum is 2/5.
5. **Frobenius gives a sign to I.** Iᵖ = (I²)^((p−1)/2) I. Modulo p this is χ₋₄(p) I for I² = −1 and χ₋₃(p) I for I² = −3 (F.4, exact).

Facts 1, 2 and 4 cover d = 1. For d = 2 and more, Frobenius acts on the translations by fact 1 and on the letters by fact 5. One rule that carries D as a whole, and gives the counts behind systems 2, 3, 12 and 13, is the open question.
