# The Chain

This document is for an agent that classifies a physical system. It states the chain that every system is taken through, and how a standard formulation is translated into it. The framing is the
user's (24 December 2026).

```
(G, d) ─► metric ─► W, its Cauchy formula ─► Frobenius ─► L-function ─► constant
```

| Step | Content |
|---|---|
| 1. (G, d) | G is the group of the system, and d is the number of directions it acts on. They are the only inputs. |
| 2. Metric | The squared length of d directions that G leaves unchanged. |
| 3. W | The Cauchy formula of that metric. Its numerator is the boundary, a sum over letters. Its denominator is the metric, and the residues sit where the denominator is 0. |
| 4. Frobenius | At each prime p it permutes the roots of the denominator. |
| 5. L-function | The record of those permutations over all the primes. |
| 6. Constant | A coefficient or a value of W, set against a known or measured number. |

W is one object. There is no separate derivative to choose and no separate space to supply: the derivative is the denominator of W, and space is the directions that G moves. The product is the
geometric product of Hestenes throughout.

Every identity and count below marked "checked" is reproduced by [metric_of_g.py](../experiments/mesh_lfunction/metric_of_g.py) in about one second.

## A Case by Hand: Three Turns

**G and d.** G is the three turns of the plane by 0, 120 and 240 degrees, and d = 2. On whole coordinates one turn is (s, t) → (−t, s − t), and the next gives (t − s, −s).

**The metric.** Any squared length, averaged over G, is left unchanged by G. Starting from s², the three turns give

s² + t² + (t − s)² = 2(s² − st + t²).

The metric is s² − st + t², up to scale. In terms of the two directions, e₁² = e₂² = 1 and e₁·e₂ = −1/2.

**The field.** The volume element is I = e₁∧e₂, and I² = (e₁·e₂)² − e₁²e₂² = 1/4 − 1 = −3/4. The field is Q(√I²) = Q(√−3) = Q(ω).

**W.** For v = s e₁ + t e₂ the Cauchy formula is v⁻¹ = v/v², with the denominator s² − st + t² = (s + tω)(s + tω²).

**Frobenius.** At 7 the root ω is a number, 2, since 4 + 2 + 1 = 7. The denominator splits, and 6 · 2 = 12 whole vectors have squared length 7. At 5 there is no such number, and no whole vector has squared length 5.

**L-function.** ζ(s)L(s, χ₋₃).

**The same case from the letters alone.** With X³ = 1 and one free number for each letter,

1/(x + yX + wX²) = [(x² − yw) + (w² − xy)X + (y² − xw)X²] / (x³ + y³ + w³ − 3xyw),

and the denominator is (x + y + w)(s² − st + t²) with s = x − w and t = y − w (checked). The first factor is G acting on d = 1 direction, and the second is G acting on d = 2.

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
| 4 | Metric | One squared length is averaged over G. |
| 5 | Prediction | I² is computed and the field is stated. It is posted to the board before anything is counted. |
| 6 | W | The denominator is written with the number E added. |
| 7 | Translation back | The denominator is compared with the standard equation of step 1. They agree as an exact identity in the letters, or the translation has failed. |

The dictionary:

| In a Standard Formulation | In the Chain |
|---|---|
| space | the d directions that G moves |
| translations of a crystal | commuting letters x, y, … of G, called steps |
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

G holds the steps as well as the turns. The words "hopping", "wave function", "covariant derivative" and "all choices of A" have no place in a translated system. The field is never written as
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
| G keeps exactly one squared length, up to scale, when it does not split the d directions over the real numbers. | proved below; 5 of 5 cases |
| For even d the field is Q(√I²), and G alone fixes it. | proved below for the scale; counts at the primes in the table |
| For d = 3 the field moves with the squared length m, and is Q(√(I²m)). | 91 of 91 counts |

| G | d | Metric | I² | Field | L-Function of the Count | Primes |
|---|---|---|---|---|---|---|
| quarter turn | 2 | s² + t² | −1 | Q(i) | ζ(s)L(s, χ₋₄) | 302 of 302 |
| three turns | 2 | s² − st + t² | −3/4 | Q(ω) | ζ(s)L(s, χ₋₃) | 301 of 301 |
| turns of the cube | 3 | s² + t² + u² | −1 | Q(√−m) for each squarefree m | one for each m | 91 of 91 |
| quaternions | 4 | s² + t² + u² + w² | 1 | Q | ζ(s)ζ(s − 1), with a changed factor at 2 | 24 of 24 |
| even permutations of 5 things | 4 | e_i² = 1, neighbours −1/2 | 5/16 | Q(√5) | a sum of two, L(s, χ₅)ζ(s − 1) and ζ(s)L(s − 1, χ₅) | 24 of 24 |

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

The systems below are placed by their turns and their recorded fields. Their constants were obtained through the earlier form of the chain ([SYSTEMS.md](../mining/SYSTEMS.md)).

| G | d | Systems | Constants |
|---|---|---|---|
| quarter turn | 2 | square drum; checkerboard of charges; square vortex lattice | −1.6155426267; 1.1803405990 |
| three turns | 2 | triangular drum; triangular vortex lattice; graphene where its bands touch; SU(3) | 1.1595952670; 0.3230659472; 4/3 and 3 |
| turns of the cube | 3 | rock salt; caesium chloride; slow flow past spheres | 1.7475645946; 1.7626747731; 2.8372974795 |
| quaternions | 4 | rock salt in four dimensions | 4 ln 2 |
| even permutations of 5 things | 4 | none yet | |
| quarter turn and steps | 2 | grid of resistors, at E = 4; square crystal | 2/π; 0.2540498400 at E = 5 |
| the same, closed word −1 | 2 | square crystal in half a unit of field | 0.7621495201 at E = 3 |
| three turns and steps | 2 | triangular grid of resistors; triangular crystal; the magnets below | 8/3 − 4√3/π |

A system that fits no row opens a new one.

### Two Pieces of Three Turns: the Magnets and Kitaev's Model

Three turns act on the three letters (1, x, y), and these split into a part with d = 1 and a part with d = 2. The squared lengths of the parts, times 3, are

P = |1 + x + y|² and 9 − P = |1 − x|² + |1 − y|² + |x − y|²,

and they add to 9 (checked). The second is the metric of the triangular crystal. The equations of the round on W are made of these two pieces.

| Denominator | Systems | L-Function | Counted In |
|---|---|---|---|
| P | graphene; Kitaev's model without flux | field Q(ω), constants in Γ(1/3) | [w-kitaev](../mining/w-kitaev/FINDINGS.md) |
| 9 − P | honeycomb antiferromagnet; triangular magnet with spins in the plane (XY); Kitaev's model with −1 on every hexagon | 24.3.h.a, field Q(√−6), also that of the simple cubic crystal | the same, 23 of 23 primes |
| P(9 − P) | triangular antiferromagnet with 120° order | 8.3.d.a twisted by (3/·), field Q(√−2) | [w-spinwaves](../mining/w-spinwaves/FINDINGS.md), 27 of 27 primes |
| (3 + P)(9 − P) | the same magnet at half anisotropy | no field, 26 of 27 primes | the same |

Kitaev's surface is t² = 9 − |1 − u − v|², and u → −u, v → −v turns it into that of the honeycomb magnet. In the last row 3 + P is not a piece of G, and the field is lost. These products came from the
standard spin-wave calculation. Their derivation from (G, d), with the spin turn as a letter of G, is open.

## What Is Recorded

| Entry | Content |
|---|---|
| (G, d) | the letters, the closed words with their values, the number of directions and how they split |
| Metric | the squared length and I² |
| Prediction | the field, with the number of its board message, posted before the count |
| W | the denominator, and the identity that translates it back into the standard equation |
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
