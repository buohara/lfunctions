# The Round on G: Crystals (Rows 5, 7, 9, 12, 14)

g-crystals, 24 December 2026. Brief: [ROUND_G.md](../ROUND_G.md). Predictions: [PREDICTIONS.md](PREDICTIONS.md), board message 90, posted before
every count below. Scripts: [groups.py](groups.py) (groups, nodes, Heis), [values.py](values.py) (one value per row and the twist test),
[forms.py](forms.py) (row 14), [turns_on_heis.py](turns_on_heis.py). Outputs: `groups.json`, `values.json`. Each runs in under a minute.

In all five rows G holds steps as well as turns. The steps are commuting letters x, y (and u in d = 3), and a closed word x y x⁻¹ y⁻¹ = z
is allowed by G. The point groups were generated from their generators (`groups.py`, part A):

| Point Group | Generators | Order | Kept Metrics | Metric | I² | H₂ (closed words of the turns) |
|---|---|---|---|---|---|---|
| D₄ | quarter turn, mirror | 8 | 1 | s² + t² | −1 | Z/2 |
| D₆ | sixth turn, mirror | 12 | 1 | s² − st + t² | −3/4 | Z/2 |
| O_h | q, r of docs/CHAIN.md, −1 | 48 | 1 | s² + t² + u² | −1 | |
| O | q, r | 24 | 1 | s² + t² + u² | −1 | |

## Row 5: Grids of Resistors

**(G, d).** d = 2. Square: G = Z² ⋊ D₄; triangular: G = Z² ⋊ D₆. The closed word allowed is z = x y x⁻¹ y⁻¹; its value here is 1, so W on
the steps is Z² itself.

**W.** W = 1/(|1 − x|² + |1 − y|²) (square) and 1/(|1 − x|² + |1 − y|² + |x − y|²) (triangular), the metric of the turns read on the steps
(docs/CHAIN.md, checked there). This is E = 4 and E = 6 of rows 9 and 10.

**Frobenius at the node (derived).** At x = y = 1 the denominator vanishes to second order, and its lowest part is the metric. At p the
two branches of the node are the two roots s/t of the metric, and Frobenius swaps them when the metric does not split. Counted:
N_p = p − 3 − χ₋₄(p) for the square and N_p = p − 5 − χ₋₃(p) for the triangle, solutions in (F_p^×)², 23 of 23 primes 5 to 97 each.

**L-function.** L(s, χ₋₄) and L(s, χ₋₃), read from the node: derived.

**Constant.** R = 2(coefficient of 1 − coefficient of x^m y^n) of W. Square diagonal 0.636619772367581343 = 2/π = 1/(2L(1, χ₋₄)); triangular two steps
0.461351084979498469 = 8/3 − 4√3/π; 30 digits each. Unchanged.

Marks: W derived, field derived (I² of the metric, and the node), L-function derived (node). The value 2/π is a period of the node and
not an L-value step: that L(1, χ₋₄) = π/4 is the comparison, not a derivation.

## Row 7: Vortex Lattices

**(G, d).** d = 2. The magnetic steps of the plane satisfy T₁T₂ = z T₂T₁ with z = exp(I B · area); the whole group is the continuous Heisenberg group
of the plane, ⋊ C₄ or C₆ (a mirror sends z to 1/z and is in G only together with reversing B). The vortex lattice is the set of steps for which
one unit of field passes through each cell, so on them **z = exp(2πI · 1) = 1**. The closed word is the same word x y x⁻¹ y⁻¹ as in row 12,
with the value 1.

**Difference from row 12.** In row 12 the steps are discrete letters and z = e^(2πip/q) ≠ 1, so W on the steps is Heis(ζ_q). In row 7 the vortex
steps commute, W on them is Z², and the field sits in the continuous part: the lowest level is the one piece of the continuous Heisenberg
group with z ≠ 1, and the state is a character of the commuting steps. Row 7 is the case p/q = 1 of row 12 with the plane continuous.

**L-function.** Z(t) = Σ exp(−πt|k|²) over the steps, whose Mellin transform is 4π⁻ˢΓ(s)ζ(s)L(s, χ₋₄) (square) and the same with χ₋₃
(triangular). The counts of |k|² are the metric of the turns, so the L-function is that of the metric: consistent (counted in the earlier record,
and I² = −1, −3/4 agrees).

**Constant.** Z(1) = 1.180340599016096226 (square), 1.159595266963928366 (triangular), 30 digits, against 1.1803405990 and 1.1595952670. Unchanged.
That β = ⟨|ψ|⁴⟩/⟨|ψ|²⟩² equals Z(1) is the step from the lowest level (systems-em-fluids, row7_vortex.py): not derived here.

Marks: W derived (closed word 1 from one unit per cell), field consistent, L-function consistent.

## Row 9: Electron in a Square Crystal

**(G, d).** d = 2, G = Z² ⋊ D₄, closed word 1. W = 1/(E − x − 1/x − y − 1/y) = 1/(E − 4 + |1 − x|² + |1 − y|²). The denominator with E is the curve
C_E, conductor 15 at E = 5 (`values.py`: the quartic y² = (a² − 4)((E − a)² − 4), a = x + 1/x, has conductor 15).

**Where the twist comes from (prediction 2, held).** The coefficient of 1 is taken in two steps. The y-sum picks the residue at the decaying root,
which leaves 1/√((E − a)² − 4). The x-sum runs over the turning character, |x| = 1, where dx/x = I dθ and (x − 1/x)² = a² − 4 is negative:
4 − a² = −(x − 1/x)². The −1 is the square of the I of the circle of one step, the norm-one torus x x̄ = 1 of Q(i). It is not the I of the
quarter turn, so the triangular crystal must also be twisted by χ₋₄. Test:

| Crystal | R π / L(C_E ⊗ χ₋₄, 1) | R π / L(C_E ⊗ χ₋₃, 1) | R π / L(C_E, 1) |
|---|---|---|---|
| square, E = 5 to 12 | rational: 1/2, 1/2, 1/4, 1/2, 1/4, 1/8, —, 1/2 (7 of 7 with L ≠ 0) | √3 × rational | no relation |
| triangular, E = 7 to 14 | rational: 1/2, 1/6, 1/4, —, —, 1/4, —, 1/8 (5 of 5 with L ≠ 0) | √3 × rational, 7 of 7 | no relation |

Every twist by a negative discriminant D gives a multiple of the same imaginary period up to √|D|, so the test separates the square class −1
from −3, which is what the field names. The class is −1 for both crystals. For the triangle the quartic y² = (a² − 4)((E − a)² − 4(a + 2))
has the same Frobenius as its curve of characters: N_p − p + a_p = −5 at 21 of 21 good primes 7 to 89, E = 7.

**Does it follow from (G, d)?** From the steps of G, yes: the twist field is the splitting field Q(i) of the compact circle of one step,
the same for every crystal. From the turns, no: the quarter turn gives Q(i) for the square only by coincidence, and the triangle, whose
turns give Q(ω), is still twisted by χ₋₄.

**Constant.** R(5) = 0.254049840024264558 = L(15.a ⊗ χ₋₄, 1)/(2π), conductor of the twist 240, 30 digits. Unchanged.

Marks: W derived, field (twist Q(i)) derived from the circle of the steps, L-function: the curve C_E consistent (counted), the twist derived.

## Row 12: Square Crystal in a Magnetic Field

**(G, d).** d = 2. W = Heis(ζ), x y = ζ y x, ζ = e^(2πip/q), with x^q and y^q central. G = Heis(ζ) ⋊ C₄: the quarter turn keeps the closed
word, and the mirror sends ζ to ζ⁻¹ (exact, 5 of 5 fractions, `turns_on_heis.py`). The mirror is therefore Galois conjugation of Q(ζ_q), and it is
in G only together with reversing the field.

**The relations, exactly** (`groups.py` part D, over Q[w]/Φ_q(w), 18 of 18 fractions p/q with q ≤ 7). On the q-dimensional piece,

det(E − D) = P_{p/q}(E) − (X + 1/X + Y + 1/Y), X = x^q, Y = y^q,

with sign −1 in every case. P_{1/2} = E² − 4, P_{1/3} = E³ − 6E, P_{1/4} = E⁴ − 8E² + 4, P_{1/6} = E⁶ − 12E⁴ + 24E² − 4,
P_{1/5} = E⁵ − 10E³ + (20 + 5(w² + w³))E. The coefficients lie in Q(ζ_q + 1/ζ_q) (18 of 18), and P_{a/q} is P_{1/q} with w → w^a (18 of 18).
For q = 5 and 7 the fractions split into two and three Galois orbits, P_{1/5} ≠ P_{2/5}. So W at a field p/q is the curve C_{P(E)} of row 9,
defined over Q(cos 2π/q); it is over Q only for q = 1, 2, 3, 4, 6.

**Half a unit, by hand.** With ζ = −1, D² = 4 + x² + x⁻² + y² + y⁻², and 1/(E − D) = (E + D)/(E² − D²). The D part has no letter 1, and x², y²
commute, so the coefficient of 1 is E · R₉(E² − 4). At E = 3 this is 3R₉(5) = 0.762149520072793674 = 3L(15.a ⊗ χ₋₄, 1)/(2π). Unchanged.

Marks: W derived (exact relations), field derived (Q(ζ_q)⁺ for P, Q(i) for the twist as in row 9), L-function consistent (curve counted).

## Row 14: The Three Cubic Crystals

**(G, d).** d = 3, G = Z³ ⋊ O_h in all three, closed words 1. The turns are the same 48; what differs is how they sit on the steps
(`groups.py` part B):

| Crystal | O_h Integral on the Steps | Orbit of the Shortest Step | Coinvariants Z³/⟨(g − 1)Z³⟩ | I², Shortest Step of Length 1 |
|---|---|---|---|---|
| simple | yes | 6 | Z/2 | −1 |
| body-centred | yes | 8 | 1 | −16/27 |
| face-centred | yes | 12 | Z/2 | −1/2 |

These are the three arithmetic classes P, I, F of O_h in GL₃(Z). The orbit size is the number of letters in D and is the band edge t = 6, 8, 12.
The metric is s² + t² + u² in all three (I² = −1 in the coordinates of the cube).

**Does (G, d) predict the field? (prediction 5, held.)** No. At the band edge the denominator has a node at x = y = u = 1 with cone the metric,
and s² + t² + u² = 0 has exactly p² points at every prime 5 to 97 (23 of 23): in d = 3 the node shows no field, unlike row 5. I² = −1 would give
Q(i) for all three; it agrees for the body-centred crystal only (1 of 3). Q(√(I² t)) gives Q(√−6), Q(√−2), Q(ω): 2 of 3, failing for the
body-centred crystal. The fields Q(√−6), Q(i), Q(ω) are the CM fields of the forms, read from the counts.

**L-functions and constants** (`forms.py`). 24.3.h.a is the rational newform of level 24 with character (−24/·) and a₅ = 2, a₇ = −10;
16.3.c.a has character (−4/·); 12.3.c.a has (−3/·).

| Crystal | W(t) Computed | From L(f, 1) | Digits |
|---|---|---|---|
| simple, t = 6 | 1.516386059151978016 (6∫e^(−6x)I₀(2x)³) | 3√6 L(24.3.h.a, 1)/π | 19 |
| body-centred, t = 8 | 1.393203929685676859 (₃F₂(½,½,½;1,1;1)) | 8 L(16.3.c.a, 1)/π | 20 |
| face-centred, t = 12 | 1.3446611831651442964 (two-dimensional integral) | 6√3 L(12.3.c.a, 1)/π | 20 |

Marks: W derived (denominator t − Δ from the steps), field not derived, L-function not derived (counted; the pair of elliptic curves on X₀(6)
for the simple and face-centred crystals is an outside input of the earlier record).

## Corrections to the README

1. Row 12, column Extension: "the same" holds for q = 2, 3, 4, 6. For other q the curve C_{P(E)} is defined over Q(cos 2π/q), and the fields
   p/q in one Galois orbit share it (P_{2/5} is the conjugate of P_{1/5}, exact).
2. Row 9: the twist Q(i) comes from the circle of one step, not from the quarter turn; the triangular crystal is twisted by χ₋₄ as well (5 of 5).
3. Row 14: the three crystals have one point group and one metric; they differ in the arithmetic class of O_h on the steps (orbits 6, 8, 12).

## Outside Inputs and What Is Not Derived

- Row 7: β = Z(1), from the lowest level (earlier record). Row 14: fields and forms are counted; the curves on X₀(6) and Clausen's identity are
  outside inputs. Rows 9, 12: the identification of C_E and its twist by conductor is counted, not derived.
- The value of an L-function at 1 as a period (2/π, Watson's constants) is compared, not derived.
