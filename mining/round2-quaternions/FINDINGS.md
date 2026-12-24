# Rows 6 and 8 in Three and Four Dimensions: the Characters as Quaternions

Agent round2-quaternions, 2026-12-23. Rows: rock salt (row 6) and slow flow past a cubic array of spheres (row 8).
Sections are added as each part is finished.

## Predictions Written Before Computing (Part 4)

Written 2026-12-23 before `four_dim.py` and `cubic_crystals.py` were run.

1. Four dimensions. A character of Z⁴ is a whole quaternion k = a + b i + c j + d k, and |k|² is the norm k k̃,
   which multiplies: N(q k) = N(q) N(k). The Hurwitz order has unique factorisation up to units, so the number of
   whole quaternions of norm N is multiplicative up to the factor at 2: r₄(N) = 8σ(N) for N odd and 24σ(odd part
   of N) for N even. Prediction: Σ_{n≠0} |n|^{−2s} = 8(1 − 4^{1−s}) ζ(s) ζ(s−1), and with the charge
   (−1)^{n₁+n₂+n₃+n₄}, S₄(s) = −8(1 − 2^{1−s})(1 − 2^{2−s}) ζ(s) ζ(s−1): one L-function, ζ(s)ζ(s−1), whose
   Frobenius eigenvalues 1 and p are the two rulings of the quadric a²+b²+c²+d² = 0 modulo p ((p+1)² points).
   Madelung analogue with 1/r: −S₄(½) = 8(5 − 3√2) ζ(½) ζ(−½) ≈ 1.8394. With the Coulomb law of four
   dimensions, 1/r²: −S₄(1) = 4 ln 2 ≈ 2.7726.
2. The Hurwitz lattice Z⁴ ∪ (Z⁴ + ½(1,1,1,1)) with charge +1 on Z⁴ and −1 on the other coset (a four-dimensional
   caesium chloride): the coset holds 16σ(N) vectors of each odd norm N and none of even norm, so its signed shell
   counts equal those of S₄. Prediction: the same function S₄(s) for every s.
3. Caesium chloride and zinc blende in three dimensions. The quaternion arithmetic gives the Hecke rule along squares
   but no product over all primes, as for rock salt. Prediction: no single L-function; each constant is a
   combination of the same pieces Σ_{N ≡ a mod 8} r₃(N) N^{−s} at s = ½ (CsCl: Z(s) − 4^s Σ_{N≡3 mod 8});
   the signed shell counts of CsCl are not multiplicative; the values agree with the published constants as group
   sums.

| Script | Content | Run time |
|---|---|---|
| `hecke_quaternion.py` | the rule along squares from k → q k q̃, Frobenius on √−m, the series along squares, the class-number link | 1 min |
| `first_order.py` | the first-order ∇ on one character: k⁻¹ = k/k², covariance under q, the Stokes rejection | 2 s |
| `cubic_crystals.py` | NaCl, CsCl, ZnS, CaF₂ and the four-dimensional sums from the group sum continued in s | 8 s |
| `assemble.py` | Z, S₃ and the class 3 mod 8 assembled from the shells m; the constants at s = ½ as D(½) | 2.5 min |

## 1. The Rule Along Squares from the Geometric Product

**Characters as quaternions.** A character of Z³ is a whole vector k with k² = m. Times the pseudoscalar I it is
the bivector I k, a pure quaternion, and (I k)² = −m. So each character generates, inside Hamilton's algebra, the
commuting field Q(I k) ≅ Q(√−m). This is the extension the characters carry: one quadratic field per shell, not one
for the whole sum. It is derived from the geometric product alone.

**The non-commuting step.** Whole quaternions q of norm q q̃ = p act by k → q k q̃: a rotation of k times p, a rotor
up to scale. The norm goes from m to p²m. This map is a correspondence (Hecke operator), not an automorphism.

**Frobenius.** It does not act on q or on k (x → x^p is not a map of the quaternions). It acts on the commuting
pieces, in two places:

| Piece | What Frobenius sees at an odd prime p | Count |
|---|---|---|
| the conic a² + b² + c² = 0 mod p, whose p + 1 points are the p + 1 classes of q of norm p (q ~ u q) | eigenvalues 1 and p | 16 of 16 primes 3..59; images of each class mod p lie on one point of the conic, 16 of 16 |
| the field Q(I k) = Q(√−m) of one character | √−m ↦ ±√−m, χ(p) = (−m/p) | the number of classes with q k q̃ ≡ 0 mod p is 1 + χ(p): 19,712 of 19,712 vectors k (m squarefree < 100, p < 24) |

**Derivation.** The 8(p + 1) quaternions of norm p and the r₃(m) vectors k give 8(p + 1) r₃(m) products q k q̃. Of
them 8(1 + χ) r₃(m) are p times a vector of norm m, and every other vector of norm p²m arises from exactly 8 pairs
(q u, ũ k u): 432 of 432 pairs (m, p). Hence r₃(p²m) − r₃(m) = (p − χ) r₃(m), that is

  r₃(p²m) = (p + 1 − χ(p)) r₃(m),  432 of 432.

By hand, m = 1, p = 3, χ = (−1/3) = −1: the 4 classes of norm 3 are represented by −1 − i − j, −1 − i − k,
−1 − i + k, −1 − i + j, and they send e₁ to (1, ±2, ±2). None is 0 mod 3 (1 + χ = 0). Over the 6 unit vectors that
gives 24 vectors of norm 9, plus the 6 vectors 3e: r₃(9) = 30 = (3 + 1 + 1)·6.

**The L-function of each shell m** (m squarefree), tested on 8,767 of 8,767 coefficients (m < 400, mn² ≤ 200,000),
including the factors at 2 and at the primes dividing m:

  Σₙ r₃(mn²) n^{−s} = r₃(m) · ζ(s) ζ(s−1) (1 − 2^{1−s}) / L₂(s, χ_{−m}),

with L₂ the Dirichlet L-function of Q(√−m) without its factor at 2. At 2 the factor is 1/(1 − 2^{−s}), because
r₃(4N) = r₃(N). The numerator ζ(s)ζ(s−1) is the L-function of the conic (Frobenius eigenvalues 1, p); it is the
L-function of the Shimura lift of θ³, a weight-2 Eisenstein series. The denominator is Frobenius on √−m.
The first coefficient is the class number: r₃(m) = c₂ √m L₂(1, χ_{−m})/π with c₂ = 24, 16, 0 for m ≡ {1,2,5,6},
3, 7 mod 8, 1,824 of 1,824 squarefree m < 3000.

Literature: the rule is the Hecke relation for θ³ of weight 3/2, r₃(p²n) = (p + 1 − (−n/p)) r₃(n) − p r₃(n/p²)
(Hirschhorn and Sellers, Discrete Math. 199 (1999); restated in arXiv:0907.1725). The quaternion proof by conjugation
is in the tradition of Venkov's proof of Gauss's theorem; the derivation above was not checked against it line by line.

## 2. The First-Order Derivative

The field of the charges is the vector E, with ∇E = 4πρ (scalar part ∇·E = 4πρ, bivector part ∇∧E = 0). On a
character ∇ is 2πi k, so E_k ∝ k⁻¹ = k/k² (`first_order.py`: 200 of 200).

| | What changes |
|---|---|
| the value | nothing. The energy per character is the scalar part of E_k E_k†, which is (k⁻¹)² = 1/k², the scalar Coulomb term |
| the structure | the character is the vector k, an element of the algebra, not only the number k². Under q: (q k q̃)⁻¹ = q k⁻¹ q̃/p² (200 of 200), so the field of the shell p²m is the rotated, scaled field of the shell m. The scalar ∇² sees only the norm, whose counts have no Euler product (round 1); the vector sees the quaternion action that produces the rule of part 1 and the field Q(I k) |
| slow flow (row 8) | u_k ∝ k⁻¹(k∧f)/k², the rejection of the force from k, a geometric product (200 of 200); its average over the 48 symmetries of the cube is (2/3) f/k². The sum is again the scalar series Z(s), so row 8 has the same structure as row 6 |

## 3. Assembling the Constants

Every N is mn² with m squarefree, so part 1 gives (`assemble.py`)

  Z(s) = Σ r₃(N) N^{−s} = ζ(2s) ζ(2s−1) (1 − 2^{1−2s}) Σ_m r₃(m) m^{−s} / L₂(2s, χ_{−m}),

and with r₃(m) = c₂√m L₂(1, χ_{−m})/π this is a double Dirichlet series, Σ_m c₂(m) m^{½−s} L₂(1, χ_{−m})/L₂(2s, χ_{−m}),
times the L-function of the conic at 2s. Checked at s = 4 to 11 digits for Z, S₃ and the class 3 mod 8, and at s = 3
to 6 to 7 digits (the truncation m ≤ 40,000 leaves a tail of about 4·10⁻⁷).

With D_a(s) the inner sum over m in a class (a = e: m even; 1, 3, 5: m odd ≡ a mod 8), the factor of the rock salt
sign at 2 is −(1 − 2·4^{−s})/(1 − 4^{−s}) for odd m and 1/(1 − 4^{−s}) for even m. At s = ½ the prefactor is −ln 2/4
and 1 − 2·4^{−½} = 0, so the odd shells drop out of rock salt:

| Constant | Exact statement | D(½) |
|---|---|---|
| rock salt M = 1.747564594633182 | (ln 2/2) D_e(½) | D_e = 5.04240554862084708 |
| Hasimoto ξ = 2.837297479480619 | (ln 2/2) (D_e + D₁ + D₃ + D₅)(½) | D₃ = 2.31389809413982169 |
| CsCl M = 1.762674773070988 | (√3/2)(ln 2/2)(D_e + D₁ + D₅)(½) | D₁ + D₅ = 0.83040636358622148 |
| zinc blende M = 1.638055053388789 | √3 (ln 2/8)(2D_e + D₁ + D₅)(½) | predicted from the three above |

The D(½) here are read from the constants, not computed from the continued double series; computing them directly is
the open step. The zinc blende line, predicted from NaCl and CsCl, agrees to 25 digits; it is the linear relation
M_ZnS = (√3/4) M_NaCl + ½ M_CsCl, which follows from the cosets alone and is known in kind (linear relations among
the cubic Madelung constants, "Madelung Constants of Some Cubic Crystals", indexed on scilit.net).

**What the constants are.** Σ (−1)^N r₃(N) N^{−s} and Σ r₃(N) N^{−s} are Mellin transforms of θ³ (with z or z + ½),
a holomorphic modular form of weight 3/2 that is an Eisenstein series: the genus of a² + b² + c² has one class. It has
no single Euler product (round 1: 428 of 2054 coprime pairs). Its Euler structure lives along square classes, as
above. The Madelung constant of rock salt and Hasimoto's ξ are values at s = ½ of this weight-3/2 series, equivalently
of the double Dirichlet series in (m, 2s) built from ζ(s)ζ(s−1) and the L(s, χ_{−m}), one per shell. They are not
values of one L-function, of a GL(3) form, or of the Shimura lift alone. The decomposition of Epstein zeta functions
of sums of squares over discriminants with L-function ratios is in the literature (arXiv:1602.02326, proved there for
k ≥ 4 squares); the rock salt identity M = (ln 2/2) D_e(½), in which only the even shells survive, was not found in the
search and follows in two lines from the factor at 2.

## 4. Four Dimensions and the Cubic Ionic Crystals

All predictions in the section above were written before computing (`cubic_crystals.py`).

| Test | Prediction | Computed (group sum continued in s) | Agreement |
|---|---|---|---|
| r₄(N) = 8σ(N), N odd ≤ 3000 | from unique factorisation of whole quaternions | — | 1500 of 1500 |
| quadric a²+b²+c²+d² = 0 mod p | (p+1)² points, two rulings fixed by Frobenius | — | 11 of 11 primes < 40 |
| S₄(s), Z⁴ with (−1)^{Σn} | −8(1 − 2^{1−s})(1 − 2^{2−s}) ζ(s) ζ(s−1) | s = ½, 1, 3/2, 5/2, 3 | 5 of 5, to 31 digits |
| four-dimensional Madelung, 1/r | 8(5 − 3√2) ζ(½) ζ(−½) = 1.839399084045047066247305 | 1.839399084045047066247305 | 31 digits |
| four-dimensional Madelung, 1/r² (Coulomb in 4D) | 4 ln 2 = 2.772588722239781 | 2.772588722239781 | 31 digits |
| Hurwitz lattice with ± on its two Lipschitz cosets | the same S₄(s) for all s | equal at the 5 values of s | 5 of 5, 31 digits |
| NaCl | no single L-function; group sum | 1.747564594633182190636212 | published 1.747565 |
| CsCl | the same | 1.762674773070988397935673 | published 1.762675 |
| zinc blende | the same | 1.638055053388789423750035 | published 1.638055 |
| fluorite CaF₂ (per formula unit, ÷ z₊z₋ = 2) | the same | 2.519392439924283622717871 | published 2.51939 |
| signed CsCl counts multiplicative | no | — | 48 of 146 coprime pairs, so no |

In four dimensions the characters are full quaternions, the norm multiplies, and the chain closes: one L-function,
ζ(s)ζ(s−1), whose Frobenius eigenvalues 1 and p are the two rulings of the quadric, with the sign changing only the
factor at 2. The closed form is the known b₄ = −8η(s)η(s−1) of Borwein and Borwein ("A Note on Alternating Series in
Several Dimensions", Amer. Math. Monthly 1986; MathWorld, "Lattice Sum"). In three dimensions the pure quaternions
are not closed under products, only under conjugation, and that is why the Euler product exists only along squares.

References for the crystals: Wikipedia, "Madelung constant" (table of NaCl, CsCl, ZnS, CaF₂), and the URI and Oregon
State course tables (1.76267, 1.63806, 2.51939; 5.03878 for CaF₂ in the other convention). Digits shared with the
published values: 7, 7, 7, 6.

## Verdicts

| Row | Extension | L-function | Known result | Match | Verdict |
|---|---|---|---|---|---|
| 6 rock salt | Q(√−m) = Q(I k) per shell, and the conic | ζ(s)ζ(s−1)/L(s, χ_{−m}) per shell (8,767 of 8,767); the sum is a weight-3/2 Eisenstein series, a double Dirichlet series | 1.7475645946 | group sum, all digits; M = (ln 2/2) D_e(½) exact, D_e(½) not yet computed from the series | partly: stops at the value of the double series at s = ½ |
| 8 Hasimoto | the same | the same, Z(s) | 2.837297 | group sum, all digits | partly: the same step |
| 4D rock salt | the quadric's two rulings | ζ(s)ζ(s−1), factor at 2 changed by the sign | b₄ = −8η(s)η(s−1) | 31 digits at 5 values of s, predicted first | reproduced |
| CsCl, ZnS, CaF₂ | as row 6 | as row 6 | 1.762675, 1.638055, 2.51939 | 7, 7, 6 digits; ZnS from NaCl and CsCl to 25 digits | partly: the same step as row 6 |

By the README's rule only the four-dimensional sum would move to the systems that went through, as a new row, not as
row 6 or 8. Rows 6 and 8 now pass steps 3 to 5 for each shell, and stay under test until D(½) is computed from the
continued double series. No step used a mesh, spacing or limit.

## What Failed

- With classes of q taken modulo right units (q ~ q u), the count of classes killing k was 1 + χ for only 27,794
  of 30,274 vectors; whether q k q̃ vanishes mod p depends on the class modulo left units. The statement in part 1
  uses left classes (30,274 of 30,274 with p < 30 before the range was reduced; 19,712 of 19,712 in the final run).
- The quaternion idea gives no Euler product in three dimensions for CsCl (48 of 146) or rock salt, as predicted.

## Ideas Tried

| Idea | Test that could fail | Result |
|---|---|---|
| the extension of a shell is Q(I k) | 1 + χ(p) killing classes per k | passed, 19,712 of 19,712 |
| the p + 1 of the conic is the Hecke eigenvalue | the series along squares, factors at 2 and at p ∣ m | passed, 8,767 of 8,767 |
| full quaternions close the chain in 4D | S₄(s) predicted before computing | passed, 5 of 5 values of s, 31 digits |
| the Hurwitz coset sum equals S₄ | equal at 5 values of s | passed |
| the shells' bookkeeping predicts zinc blende | 25 digits | passed (known relation in kind) |
