# Antiferromagnets in Linear Spin-Wave Theory (w-spinwaves, Round on W)

## 1. The Model

**W for the 120° order of the triangular magnet.** The letters are the two steps t₁, t₂ of the triangular lattice and the spin turn R, a turn by 120° about the axis normal to the spin plane. The symmetry of the ordered state is the
combined step T̃ᵢ = tᵢR. G is the group of spin turns about that axis, so it commutes, and the closed words are those that return the walk to its start. T̃₁T̃₂T̃₁⁻¹T̃₂⁻¹ = 1, since the turns commute; the word that closes
the elementary triangle, T̃₁T̃₂(T̃₁T̃₂)⁻¹, is 1 as well. The new closed word is T̃₁³ = t₁³R³, with R³ = 1 for the classical spin (and −1 for a spinor, which first-order spin-wave theory does not see). A character of W
gives each closed word one number. A wave with eigenvalues x, y of t₁, t₂ is shifted by the turn into x ζ, y ζ with ζ³ = 1. The ordering wave number is the character of R, x = ω, y = ω² (ω = e^{2πi/3}).

**D.** The spin-wave operator in the turned frame (derived in `xxz_tri.py`, checked against the literature dispersion at Δ = 1):

H = (3JS/2) Σ_k [(1 − γ)|x_k|² + (1 + 2Δγ)|y_k|²], γ = (x + 1/x + y + 1/y + x/y + y/x)/6,

where x_k is the in-plane and y_k the out-of-plane fluctuation and Δ is the XXZ anisotropy. With P = |1 + x + y|² = 3 + 6γ, the frequency is ω = 3JS √((1 − γ)(1 + 2Δγ)), and at Δ = 1 it is
ω² ∝ P(9 − P). Sign check: ω² ≥ 0 on the whole torus for 0 ≤ Δ ≤ 1. Limit check: ω = 0 at the step character x = y = 1 (P = 9, the Goldstone mode) and at the character of the turn x = ω, y = ω² (P = 0).

**What W fixes.** The branch points of w² are the values of P at the trivial character (P = 9) and at the character of the spin turn (P = 0, since 1 + ω + ω² = 0). The plain translation characters give P and its range but not
which values of P become branch points: that is set by the order of the turn. The collinear orders (turn of 180°) put the second branch point at the character x = −1 instead.

**Hand case.** At x = ω, y = ω²: P = |1 + ω + ω²|² = 0, so ω_k = 0. At x = y = 1: γ = 1, P = 9, ω_k = 0. At x = −1, y = 1 (the M point): γ = −1/3, P = 1, ω² ∝ 1·8, the saddle of P, which is the van Hove fibre I₃.

**Square and honeycomb.** Square, collinear (turn of 180° per step): w² = 1 − γ², γ = (cos k₁ + cos k₂)/2. The lost moment is ½(⟨1/√(1 − γ²)⟩ − 1) and ⟨1/√(1 − γ²)⟩ = Σ C(2n,n)³/64ⁿ = W_bcc, Watson's
constant for the bcc lattice, because C(2n,n)·C(2n,n)² counts the closed bcc walks. Honeycomb, collinear: w² = 9 − P with P = |1 + x + y|², and ⟨3/√(9 − P)⟩ = Σ C(2n,n) hₙ/36ⁿ with hₙ = ⟨Pⁿ⟩ = 1, 3, 15, 93, … .
**Proof** that this is Watson's simple cubic constant W_sc: the closed simple cubic walks of length 2n number Σ_{i+j+k=n} (2n)!/(i!j!k!)² = C(2n,n) Σ_{i+j+k=n} (n!/(i!j!k!))², and the last sum is ⟨|1 + x + y|^{2n}⟩ = hₙ
(the multinomial expansion of (1 + x + y)ⁿ(1 + 1/x + 1/y)ⁿ, constant term). By hand: 2·3 = 6, 6·15 = 90, 20·93 = 1860 are the simple cubic numbers. Hence ⟨3/√(9 − P)⟩ = Σ sc₂ₙ/6²ⁿ = W_sc and the honeycomb
lost moment is (W_sc − 1)/2 = 0.258193029576.

## 2. The Row (Triangular, Δ = 1)

| | |
|---|---|
| Family | w² = P(t − P) on the torus, t = 9 for the Heisenberg magnet |
| Elliptic fibration | the fibres P = const are the curves of Γ₁(6), singular fibres I₂ (P = 0), I₃ (P = 1), I₁ (P = 9), I₆ (P = ∞, the hexagon of the six monomials of P) |
| Surface | the double cover branched at P = 0 and P = 9; fibres I₄, I₂, 2 I₃, 2 I₆; Euler number 24, Picard number 2 + 3 + 1 + 2·2 + 2·5 = 20: a singular K3 |
| Counts | S(p) = Σ_{x,y ∈ F_p^*} χ(P(9 − P)) = (3/p)·a_p(8.3.d.a) − (−1/p)·p + 2(2/p)·p + 6(−1/p), 27 of 27 primes 5 ≤ p ≤ 109 (18 coefficients fitted, 9 checks) |
| L-function | f = η(z)²η(2z)η(4z)η(8z)² = 8.3.d.a twisted by (3/·): level 288, root number +1, functional equation checked to 10⁻¹⁰⁸⁰ (`lvals.py`) |
| Field | CM by Q(√−2) |
| The constant 6(−1/p) | the two hexagons over P = ∞, where w = ±iP; they are conjugate over Q(i), hence the character (−1/p); six components each. This is the term of size 6 left unexplained in the brief |

Critical values: L(f,1) = πA/192 and L(f ⊗ (3/·), 1) = √6 πA/24 (110 digits, `search_a2.py`), with A = Γ(1/8)²Γ(3/8)²/π³.

## 3. The Number a = ⟨r/√(9 − r²)⟩

a = 0.96606746690278044318798568559079888521… (300 digits in `tri_values.txt`, `tri_values.py`; the companion b = ⟨1/(r√(9 − r²))⟩ agrees with √3A/48 to 10⁻³⁰³).


**Result: no closed form in the predicted span, a established as a period of third kind of the open surface.** The prediction posted before the search (board 67) was that a lies in the span over Q(√2, √3) of A, 1/(π²A), 1/π
and 1. It failed: no integer relation at 300 digits with coefficients up to 10¹² (13 to 16 elements, `search_a.py`) or 10¹⁵ (`search_a2.py`, `search_a3.py`). Chance would give coefficients near 10^(290/16) ≈ 10¹⁸, so the
searches exclude relations whose coefficients are below that size.

| Basis added to {A√k, √k/(π²A), 1}, k = 1, 2, 3, 6 | Digits | Result |
|---|---|---|
| √k/π (algebraic classes) | 300 | none |
| log 2, log 3, √2 log(1+√2), √3 log(2+√3), over π | 300 | none |
| L(f,3)/πʲ and L(f⊗(3/·),3)/πʲ, j = 1, 2, 3 (the non-critical values, f = 8.3.d.a) | 300 | none |
| Eisenstein values G, √2 L(χ₋₈,2), √3 L(χ₋₃,2), √6 L(χ₋₂₄,2), over π or π² | 300 | none |
| periods of the three-step walk 2^{1/3}Γ(1/3)⁶/π⁴, 2^{2/3}Γ(2/3)⁶/π⁴ | 300 | none |

**Structure.** The surface is the elliptic modular surface of an index-2 subgroup of Γ₁(6): ρ(P), the density of P, is a weight-1 form, b = ∫ρ dP/w is the integral of the cusp form f between the cusps P = 0 and P = 9, hence
L(f,1) up to algebraic factors. The integrand of a is P·f, a weakly holomorphic form of weight 3 with poles at the two cusps over P = ∞. On the surface it is the form P dx dy/(x y w), whose only poles are logarithmic, along
the two hexagons over P = ∞, with residue ∓i d log y on each side of a hexagon. So a is a period of H²(X − D∞), a mixed structure whose top piece Q(−2) comes from the twelve corners of the hexagons. In the
counts the same piece is the term 6(−1/p): the residue ∓i is the root w = ±iP at infinity, and the character (−1/p) is the Galois group of Q(i) that swaps the two hexagons. The searches above exclude the cases in which
this extension splits through the algebraic classes, through logarithms, through Eisenstein values or through L(f,3). What remains is the extension class of Q(−2)·(−1/p) by the transcendental part. a is recorded as a
candidate new period of that kind: an Eichler integral of a weakly holomorphic weight-3 CM form between cusps, not reduced to known constants.

The lost moment and energy in terms of a, exact (130 and 300 digits):

m = (√2/8)(a + 9b) − ½ = (√2/8) a + 9√6 A/384 − ½ = 0.261303266613165108215…, ⟨w⟩/√18 = 1 + 2m − 9√6 A/256 + 6√6/(π²A).

## 4. Predictions From W (posted on the board before computing, message 74)

The W-rule used: the branch points of w² are the values of P at the trivial character and at the character of the spin turn. The surface is CM when both sit on singular fibres (cusps) of the Γ₁(6) fibration, and
generic (Picard number 19) otherwise: a branch point on a smooth fibre adds nothing to the Picard number 2 + Σ(m_v − 1) = 19.

| Prediction | Computed | Held |
|---|---|---|
| P1. Triangular XXZ, 120° in plane, Δ = 0: branch points P = 9 and P = ∞ (the cusp I₆), field Q(√−6), constants in W_sc | m_XY = 19√6 W_sc/144 + 3√6/(8π² W_sc) − ½ = 0.0514665909782240317562…, agreement 10⁻⁵⁸ (`xxz_tri.py`) | yes |
| P2. Δ = ½: branch point P = −3 on a smooth fibre, no CM | S(p) − 6(−1/p) is nonzero mod p at 26 of 27 primes 5–109; at Δ = 1 it is 0 mod p at every inert prime, so no field has inert primes here; m(½) = 0.101602750239377865620 | yes |
| P3. bcc collinear: 4F3(½,½,½,½;1,1,1;1), weight-4 form of level 8 | ⟨1/√(1 − γ²)⟩ = 16 L(8.4.a.a, 2)/π², 100 digits (`bcc.py`); bcc lost moment (16L(f,2)/π² − 1)/2 = 0.0593181935820935341748 | yes (the identity is Golyshev–Zagier's; its reading as the bcc lost moment is the new link) |
| P4. sc collinear: counts of w² = 36 − U² on the 3-torus are a weight-4 newform of level 2ᵃ3ᵇ | no weight-4 newform of level ≤ 144 in {6,…,144} with a twist by χ_D fits; best leaves 26 of 32 primes; the fit shows a term −(−1/p)p² and a remainder of size p^{3/2} (`sc_counts.py`, `sc_fit.py`) | no |

Summary: 3 of 4 predictions held.

**What W contributed.** The translation characters give P and the torus. The turn of W says which characters are zeros of ω: for 120° the cube roots of 1, where P = 0, the I₂ fibre; for 180° the point −1. Whether the second zero sits on a
cusp decides CM (Δ = 1 and Δ = 0) or not (Δ = ½); this was predicted before the counts and held in 3 of 3 triangular cases.

## 5. Literature (searched with the digits)

| Search | Result |
|---|---|
| "0.2613032" triangular spin wave | arXiv:1508.06254, 0901.4803 as decimals; no closed form |
| "0.966067" | nothing |
| Γ(1/8), elliptic integral, triangular sublattice magnetization | nothing |
| 4F3(½⁴;1³;1) = 16L(f,2)/π² | known: Golyshev–Zagier, via Zudilin and Rogers–Wan–Zucker |
| "0.0593" bcc spin-wave reduction; "0.0515" triangular XY | nothing with these digits. arXiv:1901.08198 quotes a 56.3% reduction for the triangular XY magnet, which my m_XY = 0.0515 (10% of ½) does not match; the definition there has to be checked |

New against these searches: b = √3A/48 and the CM by Q(√−2) of the triangular magnet (from the seed), the exact counts with the boundary term 6(−1/p) and its source, m_XY in W_sc, and the bcc lost moment as 16L(f,2)/π².

## 6. What Failed

- The prediction that a lies in the span of A, 1/(π²A), 1/π and 1 over Q(√2, √3): no relation at 300 digits.
- L(f,3), Eisenstein values L(χ,2), logarithms and the Γ(1/3) periods added to that span: no relation.
- P4, the sc magnet as a weight-4 newform of small level: no match.

## 7. Open

1. a as the extension class: build the weakly holomorphic decomposition of P·f on the index-2 subgroup of Γ₁(6) explicitly (P as Hauptmodul, f as the eta product), which splits a into a cusp part, a D² part and the extension.
2. The sc collinear magnet: find the rank of H³ of w² = 36 − U² from counts over F_{p²}, then the form.
3. Check the 56.3% reduction quoted for the triangular XY magnet against m_XY = 0.0515.

## 8. Tricks

- The counts of a double cover of the torus are fitted by a_p times a character plus characters times p and 1 (`fit_counts.py`). The constant term reads the boundary at P = ∞, and the term −(−1/p)p + 2(2/p)p reads the
  algebraic classes. 27 primes and 18 unknowns gave an exact fit with integer coefficients.
- CM test without the form: at an inert prime of a CM field, S(p) minus the boundary constant is 0 mod p. One nonzero residue at most primes rules out every field.
