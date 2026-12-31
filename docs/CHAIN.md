# The Chain

This document is for an agent that classifies a physical system. It states the chain that every system is taken through, and how a standard formulation is translated into it. The framing is the
user's (24 December 2026; the field K and the three branches, 30 December 2026).

**The goal** is to port standard results into the language of groups and numbers. The reasoning is group theory. Meshes, lattices and the standard methods are left behind: a standard result says what has to come out, and the
chain says why it does.

```
(G, d) ─► field K ─► geometric algebra over K ─► D ─► D² ─┬─► D⁻¹ ─► constant
                                                          ├─► coins ─► Z ─► expectation value
                                                          └─► Frobenius ─► L-function ─► constant
```

| Step | Content |
|---|---|
| 1. (G, d) | G is the symmetry group of the system, given by its generators and their commutators, and d is the number of directions it acts on. They are the only inputs. |
| 2. Field K | A character of G replaces its elements by numbers, with c(gh) = c(g)c(h). These numbers and the fractions generate the field K, in which differences and division are defined. Where the elements do not commute, the numbers go on the class sums. |
| 3. Geometric algebra over K | One letter eᵢ for each direction, with coefficients in K. The products eᵢeⱼ + eⱼeᵢ are the metric, the squared length of the d directions that G leaves unchanged. The pseudoscalar I is the outer product of the letters. I² is computed from the metric and is not set to −1. |
| 4. Group geometric derivative, D and D² | D = Σ eᵢ ∧ (xᵢ − 1) + eᵢ · (1 − xᵢ⁻¹), an element of the algebra, with one letter eᵢ for each translation xᵢ, written for its number in K. The products eᵢeⱼ + eⱼeᵢ are fixed by the condition that G leaves D² unchanged. On a character D² is a number of K, and −D² is the value of the character. D² holds the neighbours of each element and, where G does not commute, the commutators of G. |
| 5. Cauchy formula | D⁻¹ = D/D². The division is defined because K is a field. Its boundary gives the waves, and its residues sit where D² is 0. |
| 6. Coins and Z | Each character is a coin with the factor 1 + qᵛ for its value v, or 1/(1 − qᵛ) when it can be taken any number of times. The partition function Z is the product of the coins, and an expectation value is a sum over them. |
| 7. Frobenius | The symmetry of K that raises every root of 1 to the power p. Modulo p it is the map x → xᵖ. At each prime p it permutes the characters with a given value of D², or the numbers that factor D². |
| 8. L-function | The record of those permutations over all the primes, for one value of D², or for all values as the sum of (−D²)⁻ˢ over the characters. |
| 9. Constant | A coefficient or a value of D⁻¹, an expectation value from Z, or a value of the L-function, set against a known or measured number. |

**The three branches.** Steps 1 to 4 lead to D². Step 5 goes on to a constant and needs neither the coins nor Frobenius. Step 6 goes from the values of D² to the partition function. Steps 7 and 8 go from D² to the L-function, and a
constant of the first branch can be one of its values. The README takes steps 2 to 8 by hand on x³ = 1 and x⁶ = 1, from [The Field of G](../README.md#the-field-of-g) to
[Frobenius and the L-Function](../README.md#frobenius-and-the-l-function). The sign χ(p) in an L-function describes the permutation at p. It is not a character of G.

**The two fields.** K is the field of the characters of G, and it holds the coefficients of D. The field of a count, which the cards call the extension field and the sections below call the field, is the fractions together
with the numbers that solve D² = v or factor D². For even d it is Q(√I²). For a turn in the plane the two agree: Q(ω) for the three turns and Q(i) for the quarter turn.

**The two differences.** The exterior part uses xᵢ − 1 and the interior part uses 1 − xᵢ⁻¹. For commuting translations this gives D² = −Σ (eᵢ · eⱼ)(xᵢ − 1)(xⱼ⁻¹ − 1), the metric read on the differences, with the
sign that makes D the geometric derivative for small translations and perpendicular letters. With xᵢ − 1 in both parts, D² for two perpendicular letters is (x − 1)² + (y − 1)², which is also 0 at x = i, y = −i. When the translations do not commute, the exterior part taken twice is e₁ ∧ e₂ (xy − yx).
Checked by [group_derivative.py](../experiments/mesh_lfunction/group_derivative.py).

**Notation.** In the sections below, written on 24 December 2026, W is the Cauchy formula, and "the denominator of W" is −D², with the energy added where there is one. On the cards of the README W is the group of words in the letters of G.

There is no separate space to supply: space is the directions that G moves. The product is the geometric product of Hestenes throughout.

**The standard of detail.** The case of the rotations in three dimensions, worked below, is the model for every system. Each step of the chain has its own heading and is derived from the step before it, with a line that can be
checked by hand. A formula, a group or a constant that is quoted and not derived is an import. It is left out, or it is listed at the end under outside inputs. Standard names and sources come after the derivation, for comparison.

Every identity and count below marked "checked" is reproduced by [metric_of_g.py](../experiments/mesh_lfunction/metric_of_g.py) in a few seconds.

## A Case by Hand: Three Turns

**G and d.** G is the three turns of the plane by 0, 120 and 240 degrees, and d = 2. On whole coordinates one turn is (s, t) → (−t, s − t), and the next gives (t − s, −s).

**The field K.** The turn done three times is no turn, so a character sends it to 1, ω or ω², with ω² + ω + 1 = 0, and K = Q(ω).

**The metric.** Any squared length, averaged over G, is left unchanged by G. Starting from s², the three turns give

s² + t² + (t − s)² = 2(s² − st + t²).

The metric is s² − st + t², up to scale. In terms of the two directions, e₁² = e₂² = 1 and e₁·e₂ = −1/2.

**I.** The volume element is I = e₁∧e₂, and I² = (e₁·e₂)² − e₁²e₂² = 1/4 − 1 = −3/4. The field Q(√I²) = Q(√−3) is K again.

**W.** For v = s e₁ + t e₂ the Cauchy formula is v⁻¹ = v/v², with the denominator s² − st + t² = (s + tω)(s + tω²).

**Frobenius.** At 7 the root ω is a number, 2, since 4 + 2 + 1 = 7. The denominator splits, and 6 · 2 = 12 whole vectors have squared length 7. At 5 there is no such number, and no whole vector has squared length 5.

**L-function.** ζ(s)L(s, χ₋₃).

**ω by hand.** The letters satisfy e₁² = e₂² = 1 and e₁e₂ + e₂e₁ = −1. Let ω = e₁e₂. Then ω² = e₁(e₂e₁)e₂ = e₁(−1 − e₁e₂)e₂ = −ω − 1, so ω² + ω + 1 = 0, and I = ½(e₁e₂ − e₂e₁) = ω + ½.

**The derivative.** With the translations, G has the generators x, y and r, where xy = yx, r x r⁻¹ = y and r y r⁻¹ = (xy)⁻¹. The neighbours of 1 are x, y, xy and their inverses. D is written with one letter for x and one for xy, both of length 1, and e₁e₂ + e₂e₁ = 2c. With
|g − h|² = (g − h)(g⁻¹ − h⁻¹),

D² = −(1 + c)|1 − x|² − (1 + c)|1 − xy|² + c|x − xy|².

The turn r carries the three terms into each other, since |x − xy|² = |1 − y|². So G leaves D² unchanged only when 1 + c = −c. This gives c = −1/2, which is the angle of 120 degrees and the equation of ω, and

D² = ½(x + x⁻¹ + y + y⁻¹ + xy + (xy)⁻¹ − 6).

For the quarter turn, with one letter for x and one for y, the same condition gives c = 0.

**The constant.** On the triangular grid of unit resistors, the resistance between 1 and g is the coefficient of 1 in (2 − g − g⁻¹)/(6 − the sum of the six neighbours), and the denominator is −2D².

| g | Resistance | Reason |
|---|---|---|
| x | 1/3 | the terms for x, y and (xy)⁻¹ add to 1, and r carries them into each other |
| x² | 8/3 − 4/(3 L(1, χ₋₃)) = 0.4613510850 | L(1, χ₋₃) = 1 − 1/2 + 1/4 − 1/5 + … = π/(3√3); compared with the direct integral, 18 digits |

Both are checked by [group_derivative.py](../experiments/mesh_lfunction/group_derivative.py).

**The same case from the letters alone.** With X³ = 1 and one free number for each letter,

1/(x + yX + wX²) = [(x² − yw) + (w² − xy)X + (y² − xw)X²] / (x³ + y³ + w³ − 3xyw),

and the denominator is (x + y + w)(s² − st + t²) with s = x − w and t = y − w (checked). The first factor is G acting on d = 1 direction, and the second is G acting on d = 2.

## The Whole Chain by Hand: Rotations in Three Dimensions

Every step is derived from the one before it. Nothing is taken from a textbook until the last paragraph, which compares. Step 6, the coins and Z, is not taken in this case; the README takes it for x⁶ = 1.

### Step 1. The Group and the Dimension

There are three directions, with coordinates (s, t, u), so d = 3. G is all the rotations about one centre, and no metric is assumed yet. Two of its motions are enough to begin:

q: (s, t, u) → (−t, s, u), a quarter turn that keeps u, and r: (s, t, u) → (u, s, t), a third of a turn that moves the three directions in a cycle.

The words in q and r are 24 motions, the turns of the cube. They are a small part of G, and they are enough for the metric of step 3, because whatever G keeps, these 24 keep as well.

### Step 2. The Field

The turns about one axis commute, and a turn of order n among them becomes an n-th root of 1. The quarter turn q has q⁴ = 1 and becomes 1, i, −1 or −i, and the third of a turn r becomes 1, ω or ω². G has a turn of every order, so K
holds every root of 1, and each turn below uses the part that its own characters generate. Step 3 finds that a turn written as a word in the letters has twice the order, because the closed word is −1.

### Step 3. The Metric and the Letters

A squared length is a sum of the six products s², t², u², st, tu, su with six numbers in front. G keeps it, so q and r keep it.

1. q done twice is (s, t, u) → (−s, −t, u). It changes the sign of tu and su, so their numbers are 0.
2. r carries tu to st, so the number of st is 0 as well.
3. r carries s² to u², u² to t² and t² to s², so the other three numbers are equal.

The metric is s² + t² + u², up to scale. The rotations are now all the motions that keep this metric and can be reached from the motion that does nothing.

**The letters.** Each direction has a letter, and a vector is v = s e₁ + t e₂ + u e₃. The one rule is that v v is the metric. Multiplying out v v and comparing with s² + t² + u² gives

- e₁² = e₂² = e₃² = 1, from s², t², u²;
- e₁e₂ = −e₂e₁, and the same for the other pairs, because st, tu and su are absent.

**The number I.** Let I = e₁e₂e₃. Moving e₁ past two other letters changes the sign twice, so I commutes with every letter. Then I² = e₁e₂e₃e₁e₂e₃ = e₁e₁ · e₂e₃e₂e₃ = −1. The metric has supplied a number whose square is −1. It is the number i of K, and it is the only
one used below.

**The turns.** The word e₃ v e₃ is −s e₁ − t e₂ + u e₃, the half turn about e₃. In the same way every vector n of length 1 gives the half turn v → n v n. Two half turns in a row, about m and then n, give v → (nm) v (nm)⁻¹, a turn by twice the
angle from m to n. For m = e₁ and n = (e₁ + e₂)/√2 this is q. So every rotation is a product of two letters.

**What W knows and G does not.** The half turns about e₁ and e₂ commute as motions, since both only change signs. Their letters do not: e₁e₂e₁⁻¹e₂⁻¹ = −1. The closed word is −1. A half turn written as a word, such as e₁e₂, has the square −1 and the order 4, so its characters are the powers of i.

### Steps 4 and 5. The Derivative and the Cauchy Formula

**The formula.** For a vector v the inverse is v⁻¹ = v/v². This is W on the waves. In space W is the function F that G keeps, with D F = 0 away from the centre, where D = e₁∂ₛ + e₂∂ₜ + e₃∂ᵤ is v with each coordinate replaced by the rate of
change along it. G keeps F = x f(|x|), and D(x f) = 3f + |x|f′. This is 0 for f = 1/|x|³, so W = x/|x|³. In d dimensions the 3 is d.

**The residue side.** The residues of W sit where its denominator is 0, on s² + t² + u² = 0. Polynomials in s, t, u are read there, which means that s² + t² + u² may be replaced by 0.

1. Let z₊ = s + It and z₋ = s − It. Then z₊z₋ = s² + t² = −u².
2. In a product of z₊, z₋ and u, each pair z₊z₋ is replaced by −u². What is left has only one of the two, z₊ᵃu^(l−a) or z₋ᵃu^(l−a).
3. For degree l there are l of the first kind, l of the second, and u^l. That is 2l + 1.

For l = 1 they are z₊, u, z₋. For l = 2 they are z₊², z₊u, u², z₋u, z₋². These are the spherical harmonics, read on the residues.

**The spinor.** The equation z₊ · (−z₋) = u² says that a product is a square, so each factor is taken as a square: z₊ = α², −z₋ = β², u = αβ. The 2l + 1 harmonics become α^(2l), α^(2l−1)β, …, β^(2l), all the products of degree 2l. The pairs
(α, β) and (−α, −β) give the same (s, t, u), and this is the closed word −1 again.

**The boundary side.** Each class of polynomials that agree on the residues holds exactly one with D² = 0. For u² it is u² − (s² + t² + u²)/3 = (2u² − s² − t²)/3. The expansion of 1/|y − x| about the centre, for y = e₃, is

1 + u + (2u² − s² − t²)/2 + …,

and its term of degree 2 is the same harmonic. So the boundary and the residues of W give the same list.

**No smaller pieces.** The turns that keep u multiply each of the products by a different number, so a part that G keeps is made of whole products. The replacement α → cα + kβ, β → −kα + cβ with c² + k² = 1 is a rotation: it turns s and u into each other by twice the angle and keeps t. It takes any one of the products of degree 2l to a sum that contains α^(2l), and
α^(2l) to a sum that contains all of them. So G does not split the 2l + 1 harmonics of degree l.

### Step 7. The Characters of a Turn and Frobenius

**The numbers.** The turn by an angle θ that keeps u multiplies z₊ by cos θ + I sin θ and z₋ by the inverse. It therefore multiplies α by y and β by 1/y, with y = cos(θ/2) + I sin(θ/2). The harmonics are multiplied by y^(2l), y^(2l−2), …, y^(−2l). With
m = 2l + 1 their sum is

y^(m−1) + y^(m−3) + … + y^(−(m−1)) = (yᵐ − y⁻ᵐ)/(y − y⁻¹),

since multiplying the left side by y − y⁻¹ cancels every term but two. This sum is the number of the turn on the 2l + 1 harmonics, which is the character of G for the degree l.

**The map.** For a fraction of a full turn y is a root of 1 in K, and Frobenius at p, the symmetry of K that raises every root of 1 to the power p, sends y to yᵖ. For m = p the numerator is the denominator after Frobenius. **The sum over the harmonics of dimension p is what Frobenius at p does to y − y⁻¹.**

| Turn | y − y⁻¹ | Its Square | Field | Value at m = 3, 5, 7, 11 |
|---|---|---|---|---|
| half | 2I | −4 | Q(√−1) | −1, 1, −1, −1 |
| third | I√3 | −3 | Q(√−3) | 0, −1, 1, −1 |
| quarter | I√2 | −2 | Q(√−2) | 1, −1, −1, 1 |

By hand for the half turn, y = I. The three harmonics of degree 1 give −1 + 1 − 1 = −1, and I³ = −I. The five of degree 2 give 1 − 1 + 1 − 1 + 1 = 1, and I⁵ = I. The value is 0 where p divides the square, as for the third of a turn at 3.

### Step 8. The L-Function

**The signs multiply.** Let χ(m) be the value at m. Since yᵐⁿ is (yⁿ)ᵐ, and yⁿ is y or y⁻¹ up to a sign that cancels, χ(mn) = χ(m)χ(n). When χ(n) is 0, both sides are 0. By hand for the half turn, χ(3)χ(5) = −1 · 1 = −1, and
χ(15) = −1.

**The weight 1/m comes from W.** On the unit sphere the scalar part of W(y − x) y is (1 − x·y)/|y − x|³ = 1/(2|y − x|), because |y − x|² = 2(1 − x·y). Summed over the sphere against a harmonic of degree l, it returns the same harmonic times 2π/(2l + 1). By hand
for l = 0 and 1, with w = |y − x| running from 0 to 2 and x·y = 1 − w²/2:

- l = 0: π · 2 = 2π;
- l = 1: π · (2 − 8/6) = 2π/3.

So W multiplies the harmonics of dimension m by 2π/m, and W applied s times multiplies them by (2π/m)ˢ.

**The series.** The sum over all the harmonics of the turn with W applied s times is

(2π)ˢ Σ χ(m)/mˢ = (2π)ˢ ∏ 1/(1 − χ(p)/pˢ).

For the half turn this is (2π)ˢ L(s, χ₋₄). The variable s is the number of times W is applied. The third of a turn gives L(s, χ₋₃) with the prime 2 left out, and the quarter gives L(s, χ₋₈).

**The prime 2.** G has only odd m, since 2l + 1 is odd. W also has the products of α and β of odd degree, which have even m. For the third of a turn the letter whose cube is 1 gives χ₋₃(m) for every m, even and odd, and the prime 2 is back.

### Step 9. The Constant

With s = 1 the same number is found directly, without harmonics. It is the sum over the sphere of 1/(2|x − x′|), with x′ the image of x under the turn. For the half turn a point at the angle a from the axis is moved by 2 sin a, and the circle at that angle has the length 2π sin a. So
the sum is

∫ 2π sin a · 1/(4 sin a) da = π/2 · π = π²/2, for a from 0 to π.

Therefore 2π L(1, χ₋₄) = π²/2, and L(1, χ₋₄) = 1 − 1/3 + 1/5 − 1/7 + … = π/4.

| Turn | Sum Over the Sphere | L(1, χ) |
|---|---|---|
| half | π²/2 = 4.9348022005 | π/4 = 0.7853981634 |
| third | π²/√3 = 5.6982187578, with the prime 2 left out | π/(3√3) = 0.6045997881 |
| quarter | π²/√2 = 6.9788641996 | π/(2√2) = 1.1107207345 |

The inputs were three directions, the rotations, and nothing else.

### What Is Compared Afterwards

| Item | Standard Name or Source |
|---|---|
| G; the letters nm of the turns | SO(3); its double cover SU(2), or Spin(3) |
| the harmonics, the spinor, the numbers 2π/m, the values π/4, π/(3√3), π/(2√2) | classical |
| the signs χ₋₄(2l + 1) in hydrogen molecules | row 17 of the README. It uses the measured rotational constant and the nuclear weights 1 and 3, which are outside inputs |
| the 24 turns of the cube in place of G | the harmonics of degree 2 split into 2 + 3, the splitting of the d levels of an atom in a cubic crystal |

| Part | Checked |
|---|---|
| the metric from q and r; the letters; I; the half turn and the quarter turn as words; D F = 0 | exact |
| 2l + 1 products on the residues, and one polynomial with D² = 0 in each class | l = 0 to 6 |
| the sum over the harmonics as (yᵐ − y⁻ᵐ)/(y − y⁻¹) and as χ(2l + 1) | every degree: both sides repeat, with the period 4, 6 and 8 in m |
| χ₋₃(m) for every m, with the letter whose cube is 1 | every m: both sides repeat after 3 |
| W multiplies degree l by 2π/(2l + 1) | l = 0 to 10, exact |
| the three constants | 20 digits |

## Why There Is One Formula

A letter a acts on X by a X = a·X + a∧X. The first part lowers the grade, which is boundary, and the second raises it, which is coboundary. Each part done twice gives 0, so neither has an inverse.
Together they give a·(a∧X) + a∧(a·X) = a²X. The metric is what is left when the two are joined, and it is what gives the inverse.

W is read in two ways. On the waves it is v⁻¹ = v/v². In space it is x/|x|^d, up to the area of the unit sphere, which is Cauchy's 1/z for d = 2. The boundary side gives waves and the residue side gives numbers.

**When letters commute and when they do not.** For a finite G the denominator has one factor of degree n for each character of dimension n. It splits completely when G commutes. Otherwise a factor of
degree 2 or more is left. By hand, for two swaps with a² = b² = 1 and a b = −b a,

1/(x + sa + tb + u ab) = (x − sa − tb − u ab)/(x² − s² − t² + u²),

and this denominator does not split over any field in which 2 is not 0. The + sign of u² comes from the area, (ab)² = −1. Both inverses are checked.

## Translating a Standard Formulation

A system usually arrives as an equation, an action or a Hamiltonian. It is used to find G and d and to check the result. It is not carried along the chain.

| Order | Step | Content |
|---|---|---|
| 1 | Source | The standard equation is written once, with its source, its sign and one simple limit checked. |
| 2 | Letters of G | Everything that leaves the equation unchanged or turns its state: turns, steps, and closed words with their values. |
| 3 | d | The directions that G moves are counted. If they split into parts that G does not mix, each part is taken alone. |
| 4 | Field K | The characters of the generators are written down, with the field that their numbers generate. |
| 5 | Metric | One squared length is averaged over G. |
| 6 | Prediction | I² is computed and the extension field is stated. It is posted to the board before anything is counted. |
| 7 | W | The denominator is written with the number E added. |
| 8 | Translation back | The denominator is compared with the standard equation of step 1. They agree as an exact identity in the letters, or the translation has failed. |

The dictionary:

| In a Standard Formulation | In the Chain |
|---|---|
| space | the d directions that G moves |
| lattice, translations of a crystal | commuting letters x, y, … of G, called steps |
| rotations of a crystal | the turns in G, which fix the metric |
| gauge potential | nothing: a gauge change leaves W as it is |
| field strength, magnetic flux | the value z of the closed word x y x⁻¹ y⁻¹ |
| spin | letters that anticommute, as vectors of Hestenes |
| derivative, Dirac operator, Hamiltonian | the denominator of W |
| energy, mass, temperature | the number E in the denominator |
| Green function, response | W |
| spectrum | the numbers E at which the denominator can be 0 |
| gap | a range of E in which the denominator is never 0 |
| average over all momenta | the coefficient of the letter 1 |

G holds the steps as well as the turns. The words "hopping", "wave function", "covariant derivative", "lattice", "momentum" and "all choices of A" have no place in a translated system. The field is never written as
dA + A∧A: the geometric square is kept whole.

### Steps by Hand: the Square and the Triangular Crystal

A step enters W through 1 − x, the difference between a letter and 1. The metric of the turns is read on these differences, with |1 − x|² = (1 − x)(1 − 1/x) = 2 − x − 1/x.

| Crystal | Turns, d | Metric | Read on the Steps |
|---|---|---|---|
| square | quarter turn, 2 | s² + t² | \|1 − x\|² + \|1 − y\|² = 4 − (x + 1/x + y + 1/y) |
| triangular | three turns, 2 | s² + t² + (s − t)² | \|1 − x\|² + \|1 − y\|² + \|x − y\|² = 6 − (x + 1/x + y + 1/y + x/y + y/x) |

Both identities are checked. The standard equation of the square crystal is x + 1/x + y + 1/y = E, so

W = 1/(E − 4 + |1 − x|² + |1 − y|²).

At E = 4 only the metric is left. At other E the denominator is a curve, 15.a at E = 5, and the coefficient of 1 in W is the response, 0.2540498400.

### A Closed Word by Hand: Half a Unit of Magnetic Field

The closed word is x y x⁻¹ y⁻¹ = −1. The cross terms of D = x + 1/x + y + 1/y cancel, and D² = 4 + x² + x⁻² + y² + y⁻². The letters x² and y² commute with everything. The denominator is therefore the one of
the crystal without a field, with E² − 4 in place of E. This is the rule of row 12 of the README. The coefficient of 1 in D⁴ is 20, against 36 when x y = y x. Both are checked.

## The Rules

| Rule | Evidence |
|---|---|
| G keeps exactly one squared length, up to scale, when it does not split the d directions over the real numbers. | proved below |
| For even d the field is Q(√I²), and G alone fixes it. | proved below for the scale; counts at the primes in the table |
| For d = 3 the field moves with the squared length m, and is Q(√(I²m)). | (Ik)² = I²k², shown below; compared with the counts in the table |

| G | d | Metric | I² | Field | L-Function of the Count | Compared With Direct Counts |
|---|---|---|---|---|---|---|
| quarter turn | 2 | s² + t² | −1 | Q(i) | ζ(s)L(s, χ₋₄) | odd primes to 2,000 |
| three turns | 2 | s² − st + t² | −3/4 | Q(ω) | ζ(s)L(s, χ₋₃) | primes from 5 to 2,000 |
| turns of the cube | 3 | s² + t² + u² | −1 | Q(√−m) for each squarefree m | one for each m | squared lengths to 900 |
| quaternions | 4 | s² + t² + u² + w² | 1 | Q | ζ(s)ζ(s − 1), with a changed factor at 2 | odd primes to 100 |
| even permutations of 5 things | 4 | e_i² = 1, neighbours −1/2 | 5/16 | Q(√5) | a sum of two, L(s, χ₅)ζ(s − 1) and ζ(s)L(s − 1, χ₅) | odd primes to 100 |

**One squared length.** Let two squared lengths be kept by G, the first of them positive. The second, compared with the first, has directions in which it is largest. G carries those directions into each other, so they form a
part that G keeps. If G does not split the directions, they are all of them, and the second is a multiple of the first.

**The scale.** A change of the metric by a factor c multiplies I² by c^d. For even d this is a square, and the field does not move. For odd d it is c times a square, so the scale matters. For d = 3,
I commutes with every vector k, and (Ik)² = I²k².

**Limits of the rules.**

- When G splits the directions there is a squared length for each part, and G does not relate them. Three turns that move 3 axes keep two, for d = 1 + 2. Five turns on 4 directions keep two, although
  no whole-number direction shows the split. Both are checked.
- Steps alone do not fix a metric. The turns do.
- The count for d = 4 can be a sum of several L-functions, as in the last row. They share the field.
- For spacetime the metric has the signs (1, 3), and I² = −1.
- When the denominator holds E, its solutions form a curve or a surface with an L-function of its own. The field of the metric does not name that L-function; it is identified by counting.

## The Table by (G, d)

The systems below are placed by their turns and their recorded fields. Their constants were obtained through the earlier form of the chain ([SYSTEMS.md](../mining/SYSTEMS.md)) and computed again from D, as described after the table.

| G | d | Systems | Constants |
|---|---|---|---|
| quarter turn | 2 | square drum; checkerboard of charges; square vortex lattice | −1.6155426267; 1.1803405990 |
| three turns | 2 | triangular drum; triangular vortex lattice; graphene where its bands touch; SU(3) | 1.1595952670; 0.3230659472; 4/3 and 3 |
| all rotations, SO(3) | 3 | W on the sphere; molecule at a half, a third and a quarter of a turn | π²/2, π²/√3, π²/√2; para-hydrogen 99.82%, 50.62%, 25.07% |
| turns of the cube | 3 | rock salt; caesium chloride; slow flow past spheres | 1.7475645946; 1.7626747731; 2.8372974795 |
| quaternions | 4 | rock salt in four dimensions | 4 ln 2 |
| even permutations of 5 things | 4 | none yet | |
| quarter turn and steps | 2 | grid of resistors, at E = 4; square crystal | 2/π; 0.2540498400 at E = 5 |
| the same, closed word −1 | 2 | square crystal in half a unit of field | 0.7621495201 at E = 3 |
| three turns and steps | 2 | triangular grid of resistors; triangular crystal; the magnets below | 8/3 − 4√3/π |

A system that fits no row opens a new one.

### The Cards of the README Read From D

The 20 cards of the README were reviewed on 25 December 2026. They fall into four kinds.

| Kind | Cards | How the Constant Follows |
|---|---|---|
| finite translations | ring of masses; square crystal; graphene; three cubic crystals; grids of resistors | D² follows from G, and the constant is a coefficient of 1/(E − D²) or a mean over the characters |
| small translations | both drums; heat; rock salt in three and four dimensions; caesium chloride; checkerboard; ring with A = 1/5; flow past spheres | D is the limit of small x − 1, and the constant is a sum of a power of 1/(−D²) over the characters, or of its value over the elements |
| commutators not 0 | square crystal in a field; molecule; SU(3); vortex lattice | the first three use grade 0 of D² alone; the vortex pattern solves Dψ = 0 for the whole D |
| equation from outside | orbit; universe | D is not known from G |

The constants of the first three kinds agree with the record ([cards_from_d.py](../experiments/mesh_lfunction/cards_from_d.py)). Each system is derived from its commutators to D⁻¹ in [DERIVATIONS.md](DERIVATIONS.md) by one program, [derive.py](../experiments/mesh_lfunction/derive.py).

**The three cubic crystals.** The same 48 turns act on the translations in three ways, so the three groups have different commutators r x r⁻¹ x⁻¹. Each −D² is written with three letters, one for each of the elements u, v, w. With v₁, …, v₄ the
diagonals of the cube, v₁ + v₂ + v₃ + v₄ = 0:

| Crystal | u, v, w | Squares of the Letters; Products e₁·e₂, e₁·e₃, e₂·e₃ | −D² | I² | Field on Record |
|---|---|---|---|---|---|
| simple | the three edges | 1; 0, 0, 0 | 6 − Σ | −1 | Q(√−6) |
| body-centred | v₁, v₁ + v₂, v₁ + v₂ + v₃ | 1; −1/2, 0, −1/2 | ½(8 − Σ) | −1/2 | Q(i) |
| face-centred | (1, 1, 0), (1, 0, 1), (0, 1, 1) | 1; −1/3, −1/3, −1/3 | ⅓(12 − Σ) | −16/27 | Q(ω) |

Each identity is exact ([derivation 11](DERIVATIONS.md#11-the-three-cubic-crystals)). With E the constant term of −D², which is 6, 4 or 4, Q(√(I²E)) is the field on record for the simple and the face-centred crystal and not for the body-centred one, as found by
[g-crystals](../mining/g-crystals/FINDINGS.md).

**The part with the commutators.** For small translations with the commutator B, the least −D·D is B and the least −D² is 0. The first is an electron without spin and the second an electron with spin and g = 2. The card of the square crystal in a
field uses the first. For the same translations of finite size, xy = −yx, the two band edges are 4 − 2√2 and 4 − 2√3 ([proof](SEARCH.md#the-proof-of-the-cauchy-condition-25-december-2026)).

### Two Pieces of Three Turns: the Magnets and Kitaev's Model

Three turns act on the three letters (1, x, y), and these split into a part with d = 1 and a part with d = 2. The squared lengths of the parts, times 3, are

P = |1 + x + y|² and 9 − P = |1 − x|² + |1 − y|² + |x − y|²,

and they add to 9 (checked). The second is the metric of the triangular crystal. The equations of the round on W are made of these two pieces.

| Denominator | Systems | L-Function | Counted In |
|---|---|---|---|
| P | graphene; Kitaev's model without flux | field Q(ω), constants in Γ(1/3) | [w-kitaev](../mining/w-kitaev/FINDINGS.md) |
| 9 − P | honeycomb antiferromagnet; triangular magnet with spins in the plane (XY); Kitaev's model with −1 on every hexagon | 24.3.h.a, field Q(√−6), also that of the simple cubic crystal | the same, at the primes from 5 to 97 |
| P(9 − P) | triangular antiferromagnet with 120° order | 8.3.d.a twisted by (3/·), field Q(√−2) | [w-spinwaves](../mining/w-spinwaves/FINDINGS.md), at the primes from 5 to 109; 18 coefficients were fitted, and the other 9 primes are the test |
| (3 + P)(9 − P) | the same magnet at half anisotropy | no field: the count is not 0 modulo p at any prime from 5 to 109 but one | the same |

Kitaev's surface is t² = 9 − |1 − u − v|², and u → −u, v → −v turns it into that of the honeycomb magnet. In the last row 3 + P is not a piece of G, and the field is lost. These products came from the
standard spin-wave calculation. Their derivation from (G, d), with the spin turn as a letter of G, is open.

## What Is Recorded

| Entry | Content |
|---|---|
| (G, d) | the letters, the closed words with their values, the number of directions and how they split |
| Field K | the characters of the generators, and the field that their numbers generate |
| Metric | the squared length and I² |
| Prediction | the extension field, with the number of its board message, posted before the count |
| W | the denominator, and the identity that translates it back into the standard equation |
| Values | the value of D² on each character |
| Z | the coins and an expectation value, where one is compared |
| Frobenius | one small prime by hand, then the primes below 100 |
| L-function | its label, or a record that it is new |
| Constant | its digits, its closed form if one is known, and the number it is compared with |
| Row | the row of the table by (G, d), or a new row |

A prediction that fails is recorded as a failure. An input that G and d did not supply is named as an outside input. A step that does not translate is the most useful thing an agent can report, since it shows where the
chain has to grow. A better framing is welcome when it is stated and tested.

## Open Targets

1. The spin turn as a letter of G, and the products P and P(9 − P) from (G, d).
2. The Ising magnet from swaps. Its critical temperature is √2/L(1, χ₈), with the field Q(√2).
3. The total width of the bands for the triangular and honeycomb crystals in a field with z a root of 1 of order q. For the square crystal, q times the width approaches 32 L(2, χ₋₄)/π for large q, with the
   field of its quarter turn.
4. A crystal with spin–orbit coupling, whose steps carry letters that do not commute. With i and j on the two steps the closed word is −1, which is the case by hand above.
5. A physical system for the even permutations of 5 things in d = 4, with the field Q(√5).
6. The magic values of twisted bilayer graphene and the number a = 0.96606746690278 of the triangular magnet, which have no closed form so far.
