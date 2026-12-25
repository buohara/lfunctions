# The Triangular Antiferromagnet Through the Chain (chain-magnet)

The standard result to be ported is w² ∝ P(9 − P), with x, y commuting letters of size 1 and P = |1 + x + y|². It came from spin-wave theory ([w-spinwaves](../w-spinwaves/FINDINGS.md)). Here it is
derived from (G, d), one step of the chain at a time, following the model of rotations in three dimensions in [docs/CHAIN.md](../../docs/CHAIN.md). No Hamiltonian is diagonalised and no momentum or
lattice appears; the standard forms are used only at the end of each case, as the thing that has to come out.

## Step 1. The Group and the Dimension

**The letters.** G has three kinds of letter.

| Letter | Acts on | Content |
|---|---|---|
| x, y | the corners | two steps that commute; x/y is the third. A corner carries a monomial in x, y. |
| g | the corners | the three turns of the plane about the centre of a triangle of corners. It moves the corner letters (1, x, y) in a cycle. |
| spin turns | the spin directions (s, t, n), d_s = 3 | all rotations, with the metric s² + t² + n² of docs/CHAIN.md, step 2. For spins that interact differently along n (the XXZ case) only the turns about n and the half turns about axes in the plane. |

**The order is a turn joined to each step.** Let R be the spin turn by 120° about n. The ordered state is kept by the joined letters X = xR and Y = yR², and by gR. The three corners (1, x, y) of a triangle
carry the spin turns (1, R, R²).

**The closed words.**

| Word | Value | Reading |
|---|---|---|
| X Y X⁻¹ Y⁻¹ | 1 | the steps commute and R commutes with itself |
| the three edges of a triangle, x · (y/x) · (1/y), with their turns R · R · R | R³ = 1 (−1 on a spinor) | the turn closes around the triangle. A half turn on each edge would give R_π³ = R_π ≠ 1: the triangle forbids the collinear order |
| X³ | x³ | the third step returns the spin |
| T_n T_u T_n⁻¹ T_u⁻¹ for two small turns about the two directions n, u at right angles to the ordered spin s₀, by the angle ε | the turn about s₀ by ε², i.e. [T_n, T_u] = T_s | the two transverse turns do not commute. On the ordered state T_s has the value S, the length of the spin |

**d and the splitting.** Two sets of directions are moved by G, and each splits into 1 + 2.

| Directions | Split by | Parts |
|---|---|---|
| the three corner letters (1, x, y) | g | d = 1: 1 + x + y. d = 2: the rest. |
| the three spin directions | R (and, for XXZ, by the spin group itself) | d = 1: n, fixed by R. d = 2: the plane of s and t, turned by R. |

The directions at right angles to the ordered spin s₀ (which lies in the plane) are n and one direction u of the plane, u ⊥ s₀. **The transverse pair takes one direction from each part of the spin split.** This is the
fact that decides the product below.

## Step 2. The Metric

**On the spins.** By the rule of docs/CHAIN.md ("one squared length when G does not split"), all rotations keep exactly s² + t² + n². The XXZ group splits the directions into 1 + 2, and then there is one squared
length for each part with no relation between them: ⟨S, S⟩_Δ = s² + t² + Δ n². Δ is the free ratio left by the split. It is not an input of the model; it is the one number that the smaller G leaves open.

**On the corners.** The three turns g keep two squared lengths of the corner letters, one for each part (docs/CHAIN.md, the two pieces of three turns): P = |1 + x + y|² and 9 − P, which add to 9.

**The two joined.** A squared length of the spins at the three corners S_A, S_B, S_C that both the spin turns and g keep is a sum α Σ ⟨S_i, S_i⟩ + β Σ_{i<j} ⟨S_i, S_j⟩, because g makes the coefficients a circulant. With
⟨S_i, S_i⟩ fixed the first term is a constant, so up to a constant and a scale

E = ½ Σ over triangles ⟨S_A + S_B + S_C, S_A + S_B + S_C⟩_Δ − ½ Σ over triangles Σ over corners ⟨S_i, S_i⟩_Δ.

The sign of β (β > 0, the d = 1 piece costs) is the antiferromagnet; β < 0 is the ferromagnet. This sign is an outside input. Each pair of corners lies in exactly one triangle of g, so E is the sum of ⟨S_i, S_j⟩_Δ over
those pairs, which is the XXZ exchange: it is translated back, not assumed.

**The order is the zero of the metric.** For Δ = 1 the first term is a squared length, least when S_A + S_B + S_C = 0. Three spins of equal length with sum 0 lie in a plane at 120°: exactly the corners turned by
(1, R, R²). So the turn R of order 3 is the zero of the d = 1 piece, and the closed word R³ = 1 is what lets it close.

**The metric at the order.** Write the spin at corner j as S_j = R^j (√(1 − a_j² − b_j²) s₀ + a_j n + b_j u), with a_j, b_j the two transverse amplitudes. Then to second order:

1. Σ_j R^j s₀ = 0, so the second-order change of the s₀ part of the corner sum drops out of the first term.
2. The first term is ⟨Σ_j R^j(a_j n + b_j u), the same⟩_Δ. Since R n = n, the n part is Δ|a_A + a_B + a_C|². The vectors u, Ru, R²u are three unit vectors at 120°, with ⟨R^i u, R^j u⟩ = −½ for i ≠ j: the
   metric of the three turns of docs/CHAIN.md. So the u part is (3/2)Σ|b_j|² − ½|b_A + b_B + b_C|².
3. ⟨S_j, S_j⟩_Δ = 1 − (1 − Δ)a_j². Each corner lies in 3 triangles, so the second term adds (3/2)(1 − Δ)Σ a_j².

**Read on the letters.** A wave of G gives the corners the amplitudes (1, x, y) times one number, with x, y of size 1. Per corner,

E₂ = ½ [Q_n |a|² + Q_u |b|²], Q_n = Δ P + 3(1 − Δ), Q_u = (3/2)·3 − ½P = (9 − P)/2.

The out-of-plane direction n is fixed by R and reads the d = 1 piece P. The in-plane direction u is turned by R and reads the d = 2 piece 9 − P, through the Gram −½ of the three turns, which supplies the ½.

## Step 3. W

**The pair.** The transverse amplitudes a and b are the turns T_n and T_u. Their closed word gives [a, b] = iS (step 1). The energy acts on the pair by the commutator, M(·) = [E₂, ·], and from [a, b] = iS:

M a = −iS J Q_u b,   M b = +iS J Q_n a.

**The formula.** M sends a to b and b to a. Its square is a number on the pair, M² = (JS)² Q_n Q_u, in the way that v² is a number for a vector v. So, exactly as v⁻¹ = v/v²,

W = 1/(E − M) = (E + M)/(E² − (JS)² Q_n Q_u).

The denominator is the rule. In units of JS:

**w² = Q_n Q_u = (ΔP + 3(1 − Δ)) (9 − P)/2, and at Δ = 1, w² = P(9 − P)/2.**

**Why the product.** Q_n and Q_u enter as a product, not a sum, because the two transverse turns do not commute: their closed word is the turn about the spin, of value S. If the two directions commuted, M would
be 0 on them and W would have no residues at E ≠ 0. The product is P(9 − P) because the transverse pair takes one direction from each part of the spin split (n fixed by R, u turned by R), and each reads the
part of the corners of the same kind.

**Hand case.**

| Character | P | Q_n, Q_u | w² | Standard (3JS)²(1 − γ)(1 + 2γ), γ = (P − 3)/6 |
|---|---|---|---|---|
| x = y = 1 | 9 | 9, 0 | 0 | 0 (turn of all spins in the plane) |
| x = ω, y = ω², the character of R | 0 | 0, 9/2 | 0 | 0 (turn about an axis in the plane) |
| x = −1, y = 1 | 1 | 1, 4 | 4 | 9 · (4/3) · (1/3) = 4 |

The translation back is the identity Q_n Q_u = 9(1 − γ)(1 + 2Δγ) with γ = (P − 3)/6, exact in the letters (checked below).

## The Rule

**In one line.** Each corner j of an orbit of G carries a step letter x_j and a spin turn R_j; for a transverse direction e, Q_e = Σ over orbits ⟨Σ_j x_j R_j e, the same⟩_Δ + (orbits per corner)(1 − Δ)|e_n|²,
and w² = Q_n Q_u (a product of forms when the corners carry more than one kind of site), because [T_n, T_u] = T_s.

What changes from case to case is only G or its action: the orbit (a triangle of g, or a pair of a half turn), the turn R joined to a step or to a corner, and the spin group (Δ = 1 for all rotations, Δ free when it
splits 3 = 1 + 2). The condition that makes the rule exact is that the order sends every orbit's corner sum Σ_j R_j s₀ to 0; then the metric at the order is the plain metric of the corner sums.

| Case | Orbit and turn | Q_n | Q_u | w² by the rule | Standard (w-spinwaves §1, §4) |
|---|---|---|---|---|---|
| triangular, Δ = 1 | triangle (1, x, y), turns (1, R, R²), R of order 3 about n | P | (9 − P)/2 | P(9 − P)/2 | 9(1 − γ)(1 + 2γ) |
| triangular, Δ = 0 | the same, spin group splits | 3 | (9 − P)/2 | 3(9 − P)/2 | 9(1 − γ) |
| triangular, Δ = ½ | the same | (3 + P)/2 | (9 − P)/2 | (3 + P)(9 − P)/4 | 9(1 − γ)(1 + γ) |
| square, Δ = 1 | pairs (1, x) and (1, y), turns (1, R_π), R_π the half turn about n | \|1 + x\|² + \|1 + y\|² = 4 + J | \|1 − x\|² + \|1 − y\|² = 4 − J | 16 − J², J = x + 1/x + y + 1/y | 16(1 − γ²), γ = J/4 |
| honeycomb, Δ = 1 | pairs (A, B), (A, Bx), (A, By), turns (1, R_π) | 3 + F | 3 − F | (3 + F)(3 − F) = 9 − F² = 9 − P | 9(1 − \|γ\|²), γ = (1 + x + y)/3 |

For the honeycomb the corners carry two kinds of site A and B, and Q_n, Q_u are 2 × 2 forms: Q_n = 3 + F, Q_u = 3 − F with F = [[0, f], [f̄, 0]], f = 1 + x + y, F² = P. The product is the Cauchy formula of 3 + F,
(3 + F)⁻¹ = (3 − F)/(9 − P), and the two waves have the same w² = 9 − P. For the square, the half turn fixes n and reverses u, so n reads the d = 1 piece |1 + x|² of the pair and u reads the d = 2 piece |1 − x|².

**Checked** (`rule_check.py`, `rule_check.txt`, exact in sympy): the rule built mechanically from the orbits and turns gives the standard form in 5 of 5 cases of the brief (triangular at Δ = 1, 0, ½; square;
honeycomb), and also the triangular form at general Δ and the square XXZ form 16(1 − γ)(1 + Δγ) (8 of 8 identities). The second-order expansion of the metric on one triangle (step 2, items 1 to 3) is exact. The
same rule against standard linear spin-wave theory on a 6 × 6 torus (`lswt_check.py`, a check only): triangular at Δ = 1, ½, 0.3, 0, all 36 modes, agreement 10⁻⁷.

## The Prediction (Board 86, Held: Board 87)

**The magnet.** The kagome antiferromagnet in its q = 0 order with XXZ exchange. Its equation is not in the repository.

**G changed.** The orbits of g are both triangles of corners, the up triangle with letters (1, 1, 1) and the down triangle with (1, x, y). The turn R is joined to the kind of corner (A, B, C carry 1, R, R²) and not to the
steps. Each corner lies in 2 triangles. The forms on (A, B, C) are Q_n = ΔN + 2(1 − Δ) and Q_u = 3 − N/2, with N = v_up v_up* + v_dn v_dn*. They commute. N has the eigenvalues 0 and 3 ± r, r = |1 + x + y|,
since v_up* v_dn = 1 + x + y.

**Predicted equation** (posted before any count or check), s = w²/(JS)²:

(s − 6(1 − Δ)) (s² − (6 + 3Δ − ΔP) s + ((2 + Δ)² − Δ²P)(9 − P)/4) = 0.

At Δ = 1: a flat wave s = 0 and s = (9 − P)/2 twice, the honeycomb surface; predicted field Q(√−6) and mean frequency ⟨w⟩/JS = √2 (7W/18 + 3/(π²W)) over the three waves, W Watson's simple cubic constant. At Δ = 0:
s = 6 flat, and s = 3 ± r.

| Test | Result |
|---|---|
| the polynomial from the rule against the hand form (`rule_check.py`) | exact at Δ = 1, 0 and general Δ |
| standard linear spin-wave theory, 6 × 6 torus, 108 modes (`lswt_check.py`, named check) | agreement 10⁻⁷ at Δ = 1, ½, 0.3, 0 |
| counts of det(w² − Q_nQ_u) = 0 over F_p at Δ = 1, the matrix built from the rule (`counts.py`) | N(p) − 2(p − 1)² + #{P = 9} = (2/p) a_p(24.3.h.a) + (2/p)p + 2p, 27 of 27 primes 5 to 109 |
| ⟨w⟩/JS at Δ = 1 (`constants.py`) | 1.117452590905424692241937157780, equal to the prediction to 39 digits |

The prediction held in every part. The flat wave at Δ = 1 is the known zero mode of the kagome magnet. At Δ = 0 the waves w² = 3 ± r are the same square roots √(3 ± r) of the three-step walk that w-kitaev found
for the honeycomb with −1 on every hexagon (board 69); the field of this case was not predicted and is a next target. It is the base change of the P-fibration along P = (3 − w²)², with Euler number 48 by the
count of its singular fibres, not a K3 (an estimate from the fibres, not counted).

## Step 4. Frobenius

The denominator of W is E² − Q_nQ_u = E² − P(9 − P)/2 in units of JS. At a prime p and a pair of letters x, y in F_p*, Frobenius fixes the two roots E = ±√(P(9 − P)/2) when P(9 − P)/2 is a square mod p and swaps
them when it is not. Their record is S(p) = Σ_{x,y} χ_p(P(9 − P)/2).

**By hand at p = 5.** The 16 pairs give P = 1 nine times, P = 0 six times and P = 4 ≡ 9 once. With ½ ≡ 3, P = 1 gives 1 · 8 · 3 ≡ 4, a square; the other values give 0. So S(5) = 9.

**What W says about the roots.**

- E = 0 where Q_n = 0, i.e. P = 0, at the character of R. Such letters exist in F_p exactly when ω does, p ≡ 1 mod 3: the field of the three turns.
- E = 0 where Q_u = 0, i.e. P = 9, at the trivial character x = y = 1, at every p.
- For large P the denominator is E² + P²/2, so E/P = ±√(−1/2): the two roots at infinity lie in Q(√−2). The ½ is the Gram −½ of the three turns. Frobenius fixes them exactly when (−2/p) = 1.

**The count** (`counts.py`, 27 of 27 primes 5 to 109): in the normalisation of W,

S(p) = χ₋₃(p) a_p(f) + p (2 − χ₋₈(p)) + 6 χ₋₈(p), f = 8.3.d.a, χ₋₈ = (−2/·).

It agrees with w-spinwaves (normalisation w² = P(9 − P)) times (2/p). In W's normalisation every character is one that W names: χ₋₃ from the three turns, χ₋₈ from the roots at infinity. The term 6χ₋₈(p) is
the two hexagons at P = ∞ over Q(√−2), where w-spinwaves had (−1/p) over Q(i) in its normalisation.

## Step 5. The L-Function

The form is f ⊗ χ₋₃ = 72.3.b.a, CM by Q(√−2) (the LMFDB copy, `label.py`, traces at 23 of 23 primes 5 to 97; the only one of 10 newforms of level 72 and weight 3). In w-spinwaves' normalisation it is the twist by (3/·)
at level 288. The other pieces of the count are of size p and 1: 2p and −χ₋₈(p)p (algebraic classes), and 6χ₋₈(p) (the boundary at P = ∞).

**What follows from W and what does not.** W names both characters of the count and the field Q(√−2) of the roots at infinity. That the transcendental part has CM by the same field Q(√−2) is measured and not
derived: W does not say why the form of the surface is a CM form at all.

## Step 6. The Constant

**From the residues of W.** The pair a, b has [a, b] = iS and energy ½J(Q_n a² + Q_u b²). In its lowest state ⟨a²⟩ = (S/2)√(Q_u/Q_n) and ⟨b²⟩ = (S/2)√(Q_n/Q_u); these are the residues of W at E = w,
(E + M)/(2E). The length of the spin is fixed (the closed word of the spin turns), so the moment along s₀ is lowered by (a² + b²)/(2S) − ½, the ½ being the order of a and b in the product. The average over all letters
is the coefficient of 1 (the dictionary of docs/CHAIN.md). So

m = ¼ ⟨√(Q_n/Q_u) + √(Q_u/Q_n)⟩ − ½ = ¼ ⟨√(2P/(9 − P)) + √((9 − P)/(2P))⟩ − ½,

which is (√2/8)(a + 9b) − ½ of w-spinwaves with a = ⟨r/√(9 − r²)⟩, b = ⟨1/(r√(9 − r²))⟩.

| Constant | Value | Agreement |
|---|---|---|
| m from W (`constants.py`) | 0.261303266613165108215296389279 | with w-spinwaves to 3 · 10⁻²² (its 21 digits) |
| b | √3A/48, A = Γ(1/8)²Γ(3/8)²/π³ (w-spinwaves): the integral of f between the zeros P = 0 and P = 9 of W's denominator | quoted |
| a | 0.96606746690278…, no closed form (w-spinwaves, 300 digits) | not searched again |

W gives m as the average of a ratio of its two pieces, and b as the L-value of the form of step 5. It does not give a.

## Outside Inputs

1. **Which corners interact**: the orbit of g is the triangle (1, x, y), i.e. the coupling is between nearest corners only. G allows any orbit; the triangle is chosen.
2. **The sign of the coupling**: the d = 1 piece costs (antiferromagnet). G gives two squared lengths and not their signs.
3. **The law of motion**: the energy acts on the transverse letters by the commutator, and its eigenvalues E are the frequencies. This is the one dynamical input. The rest of step 3 is algebra in the letters.
4. **The value of the closed word**: [T_n, T_u] = T_s is taken at its value S on the order, as a number. This is the linear order. It is exact for the classical spin and is the first term for a quantum spin.
5. **For step 6**: the lowest state of the pair and the product order, which give the −½.
6. **For step 5**: the label 72.3.b.a and the CM, identified from counts, not derived.

## Weakest Step

Step 3, the passage from the closed word [T_n, T_u] = T_s to the number S. Everything else follows from G with the inputs above, but this replaces a letter (T_s) by its value on one state, which is the linear order of the
standard calculation in the language of letters. A W that kept T_s as a letter would give the interacting waves; this one does not.

## Remarks on docs/CHAIN.md for This System

1. The chain assumes that W is the Cauchy formula of one metric. Here the denominator is a product of two metrics, Q_n Q_u, and the reason is a closed word of the spin turns, not of the steps. The chain needs a
   line saying that when the letters of G include turns that do not commute, the denominator is the square of their commutator action, M², and that this is a product of the metrics read on the turned directions.
2. "d" is ambiguous here: there are the corner letters (1 + 2 under g), the spin directions (1 + 2 under R), and the transverse pair (one from each). The table of what is recorded should ask for each set of
   directions and its split, and for which part each transverse direction comes from.
3. The rule "steps alone do not fix a metric, the turns do" holds, and here one more thing is needed: the order is the zero of the d = 1 piece, so the corner sum vanishes at the order. This is what makes the metric
   at the order the plain metric. A frustrated order where no orbit sum vanishes would need the constraint term in general; the rule as written covers it (the (1 − Δ) term) only for XXZ.
4. The dictionary has no entry for the law of motion (outside input 3). For magnets it is the commutator with the energy; it should be stated as an input or as part of the definition of W when letters do not
   commute.
5. The normalisation matters for the labels: W fixes the scale ½ through the Gram of the three turns, and in that scale the count has only the characters χ₋₃ and χ₋₈ and the form is 72.3.b.a, not the twist at level
   288. docs/CHAIN.md's table lists "8.3.d.a twisted by (3/·)" for P(9 − P); in W's normalisation it is 72.3.b.a.

## Row

| G, d | (steps x, y) ⋊ three turns g, with the spin turn R joined; corners 1 + 2, spins 1 + 2, transverse pair n ⊕ u |
|---|---|
| Rule | w² = Q_n Q_u, the commutator [T_n, T_u] = T_s |
| Equation | w² = (ΔP + 3(1 − Δ))(9 − P)/2 |
| Field, form | Q(√−2) at the boundary of W and as CM; 72.3.b.a; twist χ₋₃ |
| Constant | m = 0.261303266613165108215 |
| Prediction | kagome q = 0 XXZ, board 86, held (board 87) |

## Files

| File | Content |
|---|---|
| `rule_check.py` | the rule for the five cases, the triangle expansion and the kagome polynomial, exact |
| `lswt_check.py` | standard linear spin-wave theory on a torus, as a check |
| `counts.py` | kagome counts at Δ = 1 and the triangular counts in W's normalisation |
| `label.py` | the rewriting with χ₋₃ and the label 72.3.b.a |
| `constants.py` | the kagome mean frequency and the triangular lost moment |
