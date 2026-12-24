# Findings: Rows 1 to 4, Mechanics and Heat

Agent `systems-mechanics`, 2026-12-23. Every number comes from the scripts named in each section.

| Row | Extension | L-Function | Known Result | Match | Verdict |
|---|---|---|---|---|---|
| 1. Ring of N masses | Q(ζ_N), frequencies in its real part | product over m dividing N of the zeta function of Q(ζ_m) | 2 − 2cos(2πk/N), product N² | 59 of 59 rings; 199 of 199 rings | reproduced |
| 2. Square drum | Q(i) | ζ(s)L(s, χ₋₄) − ζ(2s) | m² + n², modes at each | 20,000 of 20,000 norms; 16 of 16 levels solved apart | reproduced |
| 3. Triangular drum | Q(ω) | ζ(s)L(s, χ₋₃) − ζ(2s) | 3, 7, 12, 13, 19, 21 | 20,000 of 20,000 norms; 14 of 14 levels solved apart; 81 of 81 characters of SU(3) | reproduced |
| 4. Heat in a ring | Q | 2ζ(2s) | theta function and its mirror | transform 5 of 5 values of s; mirror 40 of 40 times, 35 digits | partly: the action needs a second field, and the mirror comes from Poisson summation |

The kinds of comparison are (a) a spectrum with its numbers of states, (b) a partition function Σ exp(−tE), (c) one
value of the L-function, (d) an expectation value with its weight.

## Row 1. Ring of N Masses and Springs (`row1_ring.py`, 18 s; `row1_reference.py`, 5 s)

| Step | Content |
|---|---|
| Action | Σ_j ½ q̇_j² − ½ (q_(j+1) − q_j)², at unit mass and spring constant |
| D | e_t d/dt + e_r (R − 1), with R the turn of the ring by one mass, e_t² = 1, e_r² = −1. The square of the vector D q is a scalar and is twice the action's density. One displaced mass feels the force −2; a rigid turn feels none. |
| Characters | The group is the N turns. R → X with X^N = 1. |
| Numbers | X in Q(ζ_N). The squared frequency is (1 − X)(1 − 1/X), derived from the action. |
| First match (a) | 59 of 59 rings, N = 2 to 60, against a direct solution of the equations |
| Frobenius | X → X^p is k → pk. Its cycle lengths are the degrees of the factors of X^N − 1 modulo p: 682 of 682 pairs (N, p). On the squared frequencies, k → ±pk: 587 of 587. |
| L-function | The cycles multiply to the product over m dividing N of the zeta function of Q(ζ_m): 1,636 of 1,636 terms prime to N. |

By hand, N = 5: at p = 2 the modes go 1 → 2 → 4 → 3 → 1, one cycle of four, with factor 1/(1 − 2^(−4s)). At p = 19
they go 1 ↔ 4 and 2 ↔ 3, so each squared frequency stays in place. At p = 5 all four moving modes go to k = 0.

**The source of N².** (X^N − 1)/(X − 1) at X = 1 is N, and it is the product of 1 − X over the moving modes. The
second factor, 1 − 1/X, gives N again. The modes of exact order m contribute p² when m is a power of a prime p, and 1
otherwise (399 of 399 orders). N² therefore sits at the primes dividing N, where Frobenius does not permute the modes.
The number of modes that Frobenius at p, repeated, carries to the rigid turn is the full power of p in N, and the
product of these numbers is N (199 of 199). N² is not a value of the L-function.

**Second match.**

| Kind | Statement | Cases |
|---|---|---|
| (c) s = 1 | L(1, χ) = −(τ(χ)/N) Σ conj χ(a) log(frequency of mode a), τ the Gauss sum | 160 of 160 even χ, 38 digits |
| (d) weight exp(−H/T) | The correlations ⟨u₀u_j⟩/T, projected on an even χ, are Σ χ(a)/ω_a² = (N²/2π²) L(2, χ) | 37 of 37 for prime N from 5 to 23, 14 digits |
| (d) weight exp(−H/T) | ⟨u₀²⟩/T = (N² − 1)/(12N), the rigid turn held fixed | 59 of 59 |

For N = 5 the ratio of the two frequencies is (1 + √5)/2, and 2 log(ratio)/√5 = L(1, χ₅) = 0.430408940964.
The two statements in L(1, χ) and L(2, χ) were recognised as classical formulas and then checked; the chain does not
derive them.

**Source.** The product N² is Lemma 4.3 of Miezaki and Tamura, arXiv:2605.09229, read in the paper. No published source
was looked up for the L(1, χ) and L(2, χ) statements.

## Rows 2 and 3. The Square and the Triangular Drum (`rows23_chain.py`, 30 s; `rows23_reference.py`, 20 s; `row3_su3_modes.py`, 1 s)

| Step | Square, Side π | Triangle, Side 4π/3 |
|---|---|---|
| Action | ½⟨(Dq)²⟩ over the drum, edges at rest | the same |
| D | e_t ∂_t + ∇, with D² = ∂_t² − ∇², a scalar; it equals the equation of the action | the same |
| Geometry | the product of two edge normals is e₁e₂ = i | the product of two edge normals is −½ − (√3/2)e₁e₂, a cube root of 1, ω |
| Characters | exp(I k·x). An edge at rest makes the wave odd under the reflection x → −n x n + 2cn. The products of reflections that are shifts leave exactly k = m + n i. | the same, leaving exactly k = a + b(1 + ω) |
| Mode | signed sum over 4 images of k | signed sum over 6 images of k |
| Energy | D² = 0 gives squared frequency k² = m² + n² | k² = a² + ab + b² |

The extension comes out of the geometry of the edges. The side fixes the unit of frequency only. The modes satisfy the
equation and the edges in 6 of 6 cases for each drum.

**What is subtracted.** The signed sum vanishes exactly when a mirror through the corner holds k, which means that k is a
whole number times a unit: 169 of 169 labels for each drum. At norm N this removes one mode when N is a square and none
otherwise:

    modes at N = (labels of norm N)/(units) − [N is a square] = Σ_{d | N} χ(d) − [N is a square],

20,000 of 20,000 norms for each drum, with 4 units for Q(i) and 6 for Q(ω). With free edges the sign is plus, in
20,000 of 20,000 cases for each drum.

**Frobenius decides the first term and the second is ζ(2s).** At a prime level the number of modes is 1 + χ(p): two when
Frobenius leaves i (or ω) in place and none when it exchanges the roots, 25 of 25 primes below 100 for each drum. The
difference ζ(s)L(s, χ) − ζ(2s) has no product over primes. The numbers of modes fail to multiply at 82 of 870 coprime
pairs for the square and 80 of 870 for the triangle. The drum gives a difference of two L-functions, one for the waves
of the plane and one for the edges.

By hand, the triangle: 7 = (3 + ω)(3 + ω²) and ω⁷ = ω, so level 7 has two modes, (1, 2) and (2, 1). ω² replaces ω at 2,
so there is no level 2. Norm 4 has the six labels 2 × unit; the formula gives 1 − 1 = 0, and there is no level 4.
Norm 49 has 3 − 1 = 2 modes, (3, 5) and (5, 3); the third label is 7. For the square, 50 has 3 modes: (1, 7), (7, 1), (5, 5).

**The README's statement on SU(3).** It holds, with the numbers of states. The generators of SU(3) were built as explicit
matrices for the 81 characters with labels up to 9. D² computed from them satisfies 3D² + 3 = a² + ab + b² in 81 of 81
cases. The levels of the triangle, solved with Bessel functions and no labels, carry as many modes as SU(3) has
characters at that norm: 14 of 14 levels up to 49, with no character left over. The tie is an identity of waves: the
mode (a, b) divided by the lowest mode is the character (a, b), 64 of 64 labels at 5 points each. The lowest mode, norm 3,
is the vacuum, and the norms 1 and 4 are absent from both lists because their labels are whole numbers times a unit.

**References.** F(s) = ζ(s)L(s, χ) − ζ(2s).

| Kind | Target and Source | Square | Triangle |
|---|---|---|---|
| (a) | spectrum solved apart from Bessel functions about one corner | 16 of 16 levels and mode numbers, error below 6e−7 | 14 of 14, error below 8e−7 |
| (a) | published | Fu, Heimrath and Hsiao, Multiplicities of Eigenvalues for the Laplace Operator on a Square: r₂(k)/4, or (r₂(k) − 4)/4 at squares | Bérard and Helffer, arXiv:1503.00117, table of section 5: 3, 7, 12, 13, 19, …, 57, agrees at 16 of 16 levels |
| (b) | Z(t) = area/4πt − perimeter/(8√(πt)) + Σ(π² − θ²)/(24πθ), Mazzeo and Rowlett, arXiv:0901.0019 | the three terms are L(1, χ₋₄) = π/4, the pole of ζ(2s), and F(0) = 1/4 | L(1, χ₋₃) = 0.6045997881, the same pole, and F(0) = 1/3 |
| (c) near s = −1 | zero-point energy per length of a cylinder of this cross-section, F′(−1)/8π; Abalo, Milton and Kaplan, arXiv:1008.4778 | 0.0048315457 per side², published 0.00483155 | 0.017789138469130117062 per height², published 0.017789138469130117062 |
| (c) s = −1/2 | zero-point energy of the flat drum, F(−1/2)/2 in units of 1/side | 0.0410405973; direct cut-off sum agrees to 8 digits | 0.1013602747; 7 digits |

Z(t) minus the three terms is below 1e−20 at t = 0.05, 0.1 and 0.2. Equation (3.18) of Abalo, Milton and Kaplan
contains the same combination ζ(s)L₃(s) − ζ(2s), so the series of the triangle is known. Free edges add 2ζ(2s), which
changes the energy by 4ζ′(−2)/(8π) · 4π²/3 = −ζ(3)/(6π) per height², their equation (3.7a), by hand from
ζ′(−2) = −ζ(3)/(4π²). No published number was found for
the flat drum at s = −1/2.

## Row 4. Heat in a Ring (`row4_heat.py`, 5 s)

| Step | Content |
|---|---|
| Action | The heat equation follows from no real action of the temperature u alone. The action used is ∫⟨v D²u⟩ with a second field v, which obeys the reversed equation v_t = −v_xx. This field is an outside ingredient. |
| D | e ∂_x + n ∂_t + n′, with n² = n′² = 0 and nn′ + n′n = −1. Then D² = ∂_x² − ∂_t. The value −1 is chosen so that heat spreads forward in time; +1 gives the reversed equation. |
| Characters | exp(I k x), with k whole because a full turn of the ring changes nothing |
| Numbers | k in Z. The extension is Q itself. |
| First match (a), (b) | D² = 0 gives the decay exp(−k²t), and the temperature at a point source is θ(t) = Σ exp(−k²t) |
| Frobenius | It has one root to act on and leaves it in place. Each prime gives 1/(1 − p^(−2s)), and the product is ζ(2s). |
| L-function | ∫ t^(s−1)(θ(t) − 1) dt = 2Γ(s)ζ(2s): 5 of 5 values of s, 20 digits |

By hand: the norm k² = 36 has the two states k = ±6, and 36 = 2²·3² is one product of primes, so its coefficient in
ζ(2s) is 1.

**The mirror.** θ(t) = √(π/t) θ(π²/t) holds at 40 of 40 times to 35 digits. The factors of Frobenius do not give it. The
step that gives it is a second description of the same solution: the wave on the line, a Gaussian, is summed over
all full turns of the ring. This sum solves D² = 0 with the same start, and its component along exp(I k x) is the
integral of one Gaussian over the whole line, which is exp(−k²t). That calculation is Poisson summation for the group of
full turns. It uses D and the group (steps 2 and 3), and it also needs the Gaussian on the line and the uniqueness of
the solution. The mirror symmetry of ζ is therefore on the wave side of the chain, before Frobenius. The primes must
all be present: with the factor of 2, 3 or 5 removed, the sum still grows as 1/√t at small t while its mirror
image vanishes as exp(−b/t), so no mirror of this form remains (3 of 3).

**The mirrors of the drums.** ζ(s)L(s, χ) has its mirror at s → 1 − s and ζ(2s) at s → ½ − s, so the series of a drum has
none of its own.

**Second match.**

| Kind | Target | Digits |
|---|---|---|
| (b) | θ₃ transformation, DLMF 20.7.32 | 35 |
| (c) s = 1 | time-integrated excess temperature at the source, 2ζ(2) = π²/3; the steady problem solved directly gives π²/3 exactly | exact |
| value of θ | θ(π) = π^(1/4)/Γ(3/4) = 1.0864348112133080, Fungrim entry d15f11 | 30 |

## Gaps

| Link | Ingredient From Outside | Rows |
|---|---|---|
| Action | edges at rest, given as part of the system; the second field for heat | 2, 3; 4 |
| Characters | Fourier's theorem that the waves found are all the solutions. The Bessel solution supports it independently up to norms 41 and 49. | 2, 3, 4 |
| Numbers to Frobenius | In row 1 Frobenius acts on the values X of the characters. In rows 2 and 3 it acts on i and ω, in the ring of labels k. Counting labels of a given norm from Frobenius uses unique factorisation in Z[i] and Z[ω], a theorem of number theory that the action does not supply. Row 4 uses it in Z. | 2, 3, 4 |
| Mirror | Poisson summation | 4 |
| Comparison | zero-point energy ½ω per mode; the temperature weight | 2, 3; 1 |

## What Failed

- The first formula for the matrices of SU(3) had a shift error. The commutators failed and 1 of 81 cases agreed. The
  corrected formula passes the commutators and 81 of 81.
- The first comparison of the triangular cylinder was off by 3/4, because the published energy is quoted per height².

## Open

- Whether a polygon with a corner that gives no root of 1 of order 3, 4 or 6 leaves a chain at all: its reflections
  generate infinitely many images of k, and step 4 has no finite extension.
