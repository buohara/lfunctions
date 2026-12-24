# systems-fields: Rows 20 to 23 of the Table of Systems

| Row | System | Extension | L-function | Verdict |
|---|---|---|---|---|
| 20 | Photon | Q for the wave k; Q(i) for its null directions | ζ(s) ζ(s−1) L(s−1, χ₋₄) ζ(s−2), for the null directions | reproduced; no constant to match in the second pass |
| 21 | Gauge field on a closed surface | SU(2): Q, and Q(i) or Q(ω) at a source; SU(3): Q(ω) | ζ, L(χ₋₄), L(χ₋₃); for SU(3) at g = 0 also 3.7.b.a | partly: the sums are reproduced; the surface and the energy weight come from outside |
| 22 | Gluon field, −11n/3 and the constant of Lüscher and Weisz | Q | (1 − 2^(−s)) ζ(s), for the levels of D² | partly: 11n/3 is reached as a coefficient of D²; the chain stops at the sum over fields, before the constant |
| 23 | Gauge field of SU(3) | Q(ω) | ζ(s) L(s, χ₋₃) − ζ(2s) | reproduced, from the group alone |

A source in these rows is a class of the group at which a character is evaluated. No step uses a mesh or a spacing.

## The Square of D: the README's Statement

`field_square.py`, exact on random polynomial fields of SU(2), signature + − − −.

| Statement | Result |
|---|---|
| D² f = (∇² + 2A·∇) f + (S + F) f, with S = ∇·A + A·A and F = ∇∧A + A∧A | holds |
| D² − D·D = F, the commutator of the components: F_mn = [D_m, D_n] | holds |
| Under a gauge choice g, F becomes g F g⁻¹ | 6 of 6 components |
| Under a gauge choice g, S becomes g S g⁻¹ | fails; S becomes g (D·D g⁻¹) |
| The scalar part of F², F the bivector, gives D·F = J | 12 of 12 components |
| D∧F = 0 for every A | 4 of 4 |
| S² in the action adds 2(−∇S + AS + SA) to the equation | 12 of 12 |
| That addition is the ∇S + [A, S] that D(S + F) = J would need | 0 of 12 |

The README's expansion of D² is correct as algebra. Its naming of the whole of ∇A + A² as the field is not, in
four ways.

1. The scalar part S depends on the gauge choice. By hand, for the photon: A = −ik with k constant is a pure gauge
   choice, F = 0, and S = A·A = −k².
2. With S included the action is not invariant, and it gains the term S². For the photon that term holds (A·A)²,
   so the photon would act on itself.
3. The equation D(S + F) = J is not the equation of the action with S included.
4. The remark that the photon has F = ∇A holds only with ∇·A = 0 and without A·A. In general it is F = ∇∧A.

The checked form is

    D² = D·D + D∧D,   F = D∧D = ∇∧A + A∧A,   action = scalar part of F²,   D·F = J,   D∧F = 0.

D F = J is then correct, with F the bivector alone and D acting on F by the commutator in the group. For D² = 4/3
and 3 in row 23 the relevant part is D·D and not F.

## Row 20: Photon

**Chain.** The action is the scalar part of F², F = ∇∧a. Its equation is ∇·(∇∧a) = 0. The group is the
translations of spacetime, with the characters exp(−I k·x). On a character ∇² = −k², and the equation reads
k² a = k (k·a).

**First match.** Two cases follow, and k² = 0 is derived and not assumed (`light_cone.py`).

| | Solutions a | Field F = k∧a |
|---|---|---|
| k² ≠ 0 | a = c k only | 0, a gauge choice (20 of 20) |
| k² = 0 | k·a = 0, three numbers, one of them a = c k | two states (5 of 5) |

By hand: k = (1, 0, 0, 1) gives a₀ = a₃, so a = (c, a₁, a₂, c), and F depends on a₁ and a₂.

**Frobenius.** The action does not force k to be rational; whole-number k is a choice. The null directions of such
k are pairs (z₁, z₂) of Q(i) up to scale: k₀ + k₃ = z₁z₁*, k₀ − k₃ = z₂z₂*, k₁ + ik₂ = z₁z₂*. Frobenius at p fixes
p² + p(1 + χ₋₄(p)) + 1 of them (24 of 24 odd primes below 100). By hand at p = 3 it moves i, and 9 + 1 = 10 remain.
The L-function is ζ(s) ζ(s−1) L(s−1, χ₋₄) ζ(s−2). The null k at whole energy n number 6, 6, 30, 30 at n = 1, 2, 3, 5,
the coefficients of 6(1 − 2^(1−s)) ζ(s) ζ(s−1)/L(s, χ₋₄) (200 of 200). That second form was recognised, not produced.

**Reference.** Comparison (a), a spectrum. The Particle Data Group lists the photon mass below 1 × 10⁻¹⁸ eV
([listing 2024](https://pdg.lbl.gov/2024/listings/rpp2024-list-photon.pdf)). No source was read for the two states.

## Row 21: Gauge Field on a Closed Surface

**Chain.** In two dimensions F = I E, with E one element of the group's algebra, and D·F = 0 says that E is
constant under D. The characters of the group are the waves. From the characters alone (averages over the group):

    average over a of χ(a y a⁻¹ z) = χ(y) χ(z)/d,      average over a, b of χ(y a b a⁻¹ b⁻¹) = χ(y)/d².

So the number of ways to write a class element x as a product of g commutators, relative to an even spread, is
Σ d^(2−2g) χ(x)/d. Counting on the finite groups SL(2, 3) and SL(3, 2) agrees at g = 1, 2, 3 (6 of 6). By hand:
SL(2, 3) has 24 elements and 7 characters, and 24 · 7 = 168 pairs commute.

**Gap 1.** That g commutators stand for a surface with g handles is topology from outside. The exponent 2 − 2g
is derived here only as an exponent of commutators.

**Gap 2.** The weight exp(−t D²) needs E to be read as the derivative on the group. That is the rule of quantum
mechanics, and not a step of the chain.

### Weight d^(2−2g): Pure Power of the Dimension, Zero Area

| Group and Source | Sum | Digits |
|---|---|---|
| SU(2), none | ζ(2g−2): π²/6 at g = 2 | 20, at g = 2, 3, 4 |
| SU(2), the centre element −1 | (1 − 2^(3−2g)) ζ(2g−2) | 20, at g = 2, 3, 4 |
| SU(2), quarter turn (i, −i) | L(2g−1, χ₋₄): π³/32 at g = 2 | 20, at g = 2, 3, 4 |
| SU(2), third of a turn (ω, ω²) | L(2g−1, χ₋₃) | 20, at g = 2, 3, 4 |
| SU(3), none, g = 2 | 4π⁶/2835 = 1.35645741597926552 | 18 |
| SU(3), none, g = 3 | 304 π¹²/273648375 = 1.02678421234222843 | 18 |
| SU(3), third of a turn (1, ω, ω²), g = 1 | (4/3) L(3, χ₋₃) = 1.17869841566677314 | 18 |

At g = 0 and g = 1 the sum without a source diverges.

**References.** Comparison (c), an L-value equal to a partition function. The source at −1 is equation 4.49 of
[Witten, hep-th/9204083](https://arxiv.org/abs/hep-th/9204083), at ε = 0 and up to its prefactor. The SU(3) values are
ω(2) = π⁶/2835 and ω(4) = 19π¹²/273648375 of [Romik, 1503.03776](https://arxiv.org/abs/1503.03776), times 2^s.
Direct sums over the labels agree to 9 digits at s = 2 and 13 at s = 4. The two L-values at a third and a quarter of
a turn were also recorded in NOTES.md on 22 December; no published statement of them was read.

### Does a Class Act as Frobenius Does?

For SU(2) the character is χ_m(x) = (zᵐ − z⁻ᵐ)/v with v = z − 1/z. For a prime p that does not divide the order of
x this is σ_p(v)/v, with σ_p the map z → zᵖ. So the value at p is what Frobenius does to v. At the quarter turn
v = 2i, and the factor of ζ at p changes from 1/(1 − p^(−s)) to 1/(1 − χ₋₄(p) p^(−s)). At the third of a turn
v = √−3 and χ₋₃ appears. The answer is yes for SU(2) at every prime, as an identity.

It gives a product over the primes only when Frobenius multiplies v by ±1: of the orders 3 to 60, only 3, 4 and 6.
At order 6 the factor at 2 differs from that of L(s, χ₋₃).

The orders are those of the element z in SU(2): the element (i, −i) has order 4 and turns a vector by half a turn.
`systems-qm` names it by the turn of the vector. Over odd m alone, as it takes them, order 8 also gives a product.

For SU(3) Frobenius at p sends the label (a, b) to (pa, pb), with the same identity (2592 of 2592 cases). It acts
along a ray of labels and not on the whole sum.

### SU(3): No Product Over the Primes

The number r(d) of characters of dimension d has r(3) = 2, r(5) = 0 and r(15) = 4, the labels (1, 5), (5, 1),
(2, 3), (3, 2). A product over the primes needs r(15) = r(3) r(5) = 0. The rule fails at 41 of 43 pairs tried. Romik's
theorem adds a pole at s = 2/3 and poles at s = 1/2 − k. Along the ray kβ the dimension is k³ dim β, so

    Σ d^(−s) = ζ(3s) × (sum over labels a, b with no common factor),

and at the third of a turn ζ(3s) becomes L(3s, χ₋₃) (14 digits at s = 3). The remaining factor has no product.

### Weight exp(−t D²): Finite Area

This is the partition function Σ d^(2−2g) exp(−t D²), equation 1.2 of
[Gross and Taylor, hep-th/9303046](https://arxiv.org/abs/hep-th/9303046), with C₂ in the place of D². Comparison (b). The
D² of row 23 exceeds C₂ by the constant 1 (1/4 for SU(2)), which multiplies Z by one exponential.

For SU(3) at g = 0 the dimension is itself a number of Q(ω): β³ − β̄³ = 6√−3 d. Hence d² = (2N³ − 2 Re β⁶)/108 and

    Σ d² N^(−s) = (ζ(s−3) L(s−3, χ₋₃) − L(3.7.b.a, s))/54,

term by term at 1000 of 1000 norms. The formula was recorded earlier from 100 norms; the derivation from β³ is new to
the record. By hand at N = 7: two labels of dimension 3 give 18, and (686 + 286)/54 = 18. At s = 6 the integral of
t⁵ Z(t) over Γ(6) is 1.1539122 against 1.1539121837 from the two L-functions, and the direct sum gives 1.1539121837.
So the finite-area sum at g = 0 is two products over the primes, while the pure power is none.

### Expectation Value of a Source

Comparison (d), for SU(2) at g = 2 and the quarter turn: the ratio of the sum with χ(x)/d to the sum without.

| t, in the weight d⁻² exp(−t D²) | 0 | 0.01 | 0.1 | 1 | 10 |
|---|---|---|---|---|---|
| ratio | 0.589049 | 0.620831 | 0.689313 | 0.876888 | 0.999862 |

L(3, χ₋₄)/ζ(2) = 3π/16 = 0.589049 is the value at t = 0, the pure power, and not the value at finite area.

## Row 22: Gluon Field

**From D² alone** (`gluon_square.py`). The field is constant in one plane, along one commuting direction H.

| Step | Result |
|---|---|
| 1. The change of D·F under a small change a of the field | D·D a − D(D·a) + 2[F, a], 4 of 4 |
| 2. Characters: a splits into parts of charge α, the differences of the weights of the three | exact |
| 3. The components of D have the constant commutator iαB, so −(D₁² + D₂²) has the levels b(2k + 1), b = \|αB\| | exact |
| 4. The term 2[F, a] moves the two parts in the plane by ±2b | exact |
| 5. Σ exp(−t D²) over levels and parts, against no field | 2x cosh(2x)/sinh(x), x = tb |
| 6. Its second-order term, in units of x²/2 | 2(4 − 1/3) = 22/3 |
| 7. Sum over the positive charges of SU(n), with Σ α(H)² = n/2 | 11n/3, for n = 2 to 8 (7 of 7) |

By hand: x/sinh x = 1 − x²/6 + …, which is −1/3 in units of x²/2, and cosh 2x = 1 + 2x² + …, which is 4. The −1/3
is 4ζ(−1), a value of the L-function of the levels, Σ (2k + 1)^(−s) = (1 − 2^(−s)) ζ(s). The 4 is the square of
the 2 in 2[F, a]. The scalar has −1/3 and, for F f with two spin parts, 2(1 − 1/3) = 4/3.

**Two ingredients inside the table.** The other two parts of a are removed by k·a = 0 and a = ck, which row 20
derives with no field present; here they are removed in the presence of F. The split 4 − 1/3 was known to the author
beforehand, so step 5 was the expected place to look.

**Where the chain stops.** Three things are missing.

1. The coefficient becomes a running of 1/g² only through a sum over all fields with the weight exp(−action). The
   chain has no such step. The sign of the running comes from there too.
2. The integral over t is then a logarithm, and the action contains no unit of length to set its argument.
3. 2.135730074078457 compares two choices of that unit, one of them a mesh. It has no meaning without a mesh, so no
   chain without one can reach it.

The lowest D² of the gluon is −b, so Σ exp(−t D²) grows at large t. Only its small-t term is used.

**References.** 33 − 2n_f, hence 11 C_A/3, is in the
[Particle Data Group's review of QCD](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-qcd.pdf). The same expansion, with
(γs)² − 1/3, is equation 4.13 of [hep-ph/9601259](https://arxiv.org/abs/hep-ph/9601259), which cites Nielsen (1981).
The constant 2.135730074078457(2) is equation 2.3 of
[Lüscher and Weisz, hep-lat/9502001](https://arxiv.org/abs/hep-lat/9502001); it was not recomputed.

## Row 23: Gauge Field of SU(3)

**Which D has the square 4/3.** ∇ + A on spacetime does not give 4/3 on a character. The D that does is the
derivative along the group's own directions E_a, with [E_a, E_b] = f_abc E_c. With orthonormal vectors e_a and the
trivector T = (1/6) f_abc e_a e_b e_c (`group_square.py`):

| Derivative | Its Square on the Character (a, b) |
|---|---|
| e_a E_a | the scalar part −C, C = 0, 4/3, 3 on dimensions 1, 3, 8, and a bivector part ½ f_abc e_a∧e_b E_c |
| e_a E_a − ½T | the scalar −(a² + ab + b²)/3, with no other part: 13 of 13 characters |

The coefficient −½ is the one that removes the bivector part; it was not fitted to 4/3. The square is then the norm of
β = (a + b(1 + ω))/√−3 itself: 1 for the vacuum, 7/3 for the three, 4 for the eight. The README's "norm − 1" is the
distance from the vacuum, and T² gives the vacuum's 1. For SU(2) the same derivative gives −(m/2)² (12 of 12), and
j(j + 1) = (m/2)² − 1/4. Frobenius at p then multiplies D² by exactly p². The formula is Kostant's cubic operator; it
was checked here on arrays and not taken as an input. The search summary gave the general formula, and the paper itself
([math/0208048](https://arxiv.org/abs/math/0208048)) was not read.

By hand for SU(2), m = 2: C = 3/4, T² = −1, and D² = −3/4 − 1/4 = −1 = −(2/2)².

**What uses what.**

| Result | Group Alone | Action | Spacetime |
|---|---|---|---|
| Characters, dimensions, Q(ω), Frobenius, ζ(s) L(s, χ₋₃) | yes | no | no |
| C = 4/3 and 3, and D² = 7/3 and 4 | yes, once a length on the group is chosen | no | no |
| 3 × mirror 3 = 8 + 1 | yes | no | no |
| Kinds under the centre, and the step from 0 to 3 | yes | no | no |
| D² on a character read as an energy | no | yes, with the rule of quantum mechanics | yes, two dimensions |

4/3 and 3 separately depend on the length convention f_acd f_bcd = 3; the ratio 4 : 9 does not. The invariance of the
action permits that length and does not fix its size, which is the coupling. The README writes 3 × 3 = 8 + 1; the
product is the three with its mirror. The three with itself is 6 + 3̄.

**L-function.** The count of labels by norm is ζ(s) L(s, χ₋₃) − ζ(2s), recorded earlier. By hand at 7: Frobenius
leaves ω in place, 7 = (3 + ω)(3 + ω²), and the labels of norm 7 are (1, 2) and (2, 1), the three and its mirror.

**References.** Comparison (a). C_F = 4/3 and C_A = 3 are in the Particle Data Group's review of QCD above, and
3 ⊗ 3̄ = 8 ⊕ 1 in its [review of the quark model](https://pdg.lbl.gov/2021/reviews/rpp2021-rev-quark-model.pdf) (read
through a search summary).

These results are on one copy of the group.

## What Failed

- F = ∇A + A² with its scalar part, as the field: not covariant, and D F = J is not its equation.
- A product over the primes for the SU(3) sum over dimensions, with or without a source.
- Classes of SU(2) of order other than 3, 4 and 6, as a source of a single product over the primes.
- The constant of Lüscher and Weisz.

## Open

1. A derivation from the action that E acts as the derivative on the group, without the rule of quantum mechanics.
2. A weight over fields built from the characters, which row 22 needs after its step 7.

## Scripts

`field_square.py` (2 minutes), `light_cone.py` (1 s), `class_sums.py` (15 s), `gluon_square.py` (1 s),
`group_square.py` (20 s). Each writes a JSON file of the same name.
