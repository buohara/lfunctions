# Round 2: Square and Cubic Crystals (Rows 9, 11, 12, 14)

Agent `round2-crystals`, 23 December 2026. Sections are added as each row is done.

Nearest-atom hopping is part of the model throughout: the operator is Δ = Σ T_u over the shortest translations u.
Round 1 showed that the action gives it only in the limit of deep wells (`systems-materials/action.py`).

## Prediction Written Before the Test (Aim 4)

Two-band crystal with two atoms per translation and hopping f(X, Y) = p(X) + q(X)Y between them, so E = ±|f|. The
bands touch at the characters where f = 0 with |X| = |Y| = 1. Prediction: if every touching character has X and Y
of order 8 (and the support of f is not a polynomial in X^k), Frobenius permutes them through (Z/8)^×, whose odd
characters are χ₋₄ and χ₋₈, and the mean of log|E| is r₈ d₈ + r₄ d₄ with r₈, r₄ rational and
d_N = N^(3/2) L(2, χ₋N)/(4π). Fails if a PSLQ fit at 30 digits needs any other constant, or if r₈ = 0 everywhere.

**Result of the first test.** The search finds two crystals. One, f = −(1 + X²) + X(X² − 1)Y, is a polynomial in X²
after a monomial change and gives 2G/π (χ₋₄ only). The other, f = (X³ − X² − X − 1) + (X³ + X² − X − 1)Y, has
mean log|E| = 0.762029930246092676, and PSLQ finds no relation with d₈, d₄, d₃ and log 2: the prediction **fails**
there. Its p has a real root 1.839 that is not a root of 1; in the formula of Boyd and Rodriguez Villegas (I) the
roots of p and q enter as well as the touching points. Revised prediction, written before the second test: when p and q
are products of cyclotomic polynomials and the touching characters have order 8, the value is r₈ d₈ + r₄ d₄.

**Result of the second test** (`touch8_cyclo.py`). There are 7 distinct crystals with p and q products of Φ₁, Φ₂, Φ₃,
Φ₄, Φ₆, Φ₈ (degree at most 4) and a touching character of order 8. The 5 whose touching orders lie in {1, 2, 4, 8} all
fit r₈ d₈ + r₄ d₄, which is 5 of 5. In 2 of the 5, r₈ ≠ 0:

| Hopping f | Touching orders | Mean of log\|E\| | Digits |
|---|---|---|---|
| (1 + X) + (X³ − 1) Y | 1, 4, 8 | (d₈ − d₄)/3 = 0.44469109501977216717 | 40 (`touch8_cyclo.py`, checked again by hand) |
| (1 + X + X³ + X⁴) + (1 − X − X³ + X⁴) Y | 1, 2, 4, 8 | 2(d₈ − d₄)/3 | 30 |

In the other 3, r₈ = 0: there the touching points of order 8 are cancelled by the roots of p and q. The crystal with
order 3 among its touching orders gives d₃ (as graphene does). The one with order 10 fits nothing in the basis, which
lacks the L-values of conductor 5 and 20; that case was not tested.
By hand, the first crystal: f = 0 on |X| = |Y| = 1 needs |1 + X| = |X³ − 1|. This holds at X = −1 (f = 0 for every Y),
at X = ±i, and at X = e^(±iπ/4) and e^(±3iπ/4). Frobenius permutes the 8th roots through (Z/8)^×.
**Literature.** The formula of Boyd and Rodriguez Villegas (*Mahler's measure and the dilogarithm I*, Canad. J. Math.
2002) covers every f = p(X) + q(X)Y with cyclotomic p, q. Polynomials with measure L′(χ₋₈, −1) are known
(Boyd and Rodriguez Villegas; Ray; listed in arXiv:2109.12972). These identities are therefore instances of a known
theorem. What this round adds is the reading in the crystal: the orders of the touching characters, through
Frobenius, name the L-values.

## Row 9: Square Crystal at a General Energy (`row9.py`)

**Chain.** The model is nearest-atom hopping, Δ = X + 1/X + Y + 1/Y. The curve of characters at energy E is
C_E: X + 1/X + Y + 1/Y = E, with j(E) = (E⁴ − 16E² + 16)³/(E²(E² − 16)). Frobenius acts on its solutions in F_p. Three
routes give the same a_p, at 22 of 22 primes for E = 5, 3 and 6 and 21 of 21 for E = 7: p − 3 − (number of solutions),
the scalar part of (E − Δ)^(p−1) mod p, and PARI's a_p of the curve.

| E | 3 | 5 | 6 | 7 |
|---|---|---|---|---|
| L-function | 21.a | 15.a | 120.b | 231.a |

By hand at E = 5, p = 7: the scalar part of Δ^(2m) is C(2m, m)², so the scalar part of (5 − Δ)⁶ mod 7 is
5⁶ + 15·5⁴·4 + 15·5²·36 + 400 = 67025 ≡ 1 + 1 + 4 + 1 ≡ 0 (mod 7), and a₇ = 0.

**Value.** Outside the band the response R(E) = ⟨1/(E − Δ)⟩ equals r L(C_E ⊗ χ₋₄, 1)/(2π) with r = 1, 1, 1/2, 1/2,
1/4 and 1 at E = 5, 6, 7, 9, 10 and 12, which is 6 of 6 at a working precision of 40 digits (`row9_values.py`). At E = 3,
inside the band, L(C₃ ⊗ χ₋₄, 1) = 0 and this reading fails. The twist by χ₋₄ is read from the values. It is not
derived.

**Special energies (aim 3).** The curve degenerates at E = 0 and ±4, where the discriminant E²(E² − 16) vanishes. At
E = 0 it splits into two lines, (X + Y)(1 + XY) = 0. The curve has complex multiplication at E² = 8 (j = 1728) and
E² = 32 (j = 287496), both by Q(i). No rational E has complex multiplication; all 13 class-number-one j were solved.
Frobenius at both energies, at the primes where √2 lies in F_p: a_p = 0 at p ≡ 7 (mod 8), and a_p = ±2a with
p = a² + b² at p ≡ 1 (mod 8), 35 of 35 primes each. The two energies are fixed points of the two involutions
16/E² ↔ 1 − 16/E² and 16/E² ↔ (16/E²)/(16/E² − 1) of the family, which relate curves by isogeny. Physically, at
E = 4√2 the response is Γ(1/4)²/(8√2 π^(3/2)) = 0.2086567104185182965703574, 25 digits against a direct double integral.
This is the Chowla–Selberg value of Q(i). The evaluation of the square-crystal Green function at the singular modulus
1/√2 is classical. The energy 5 of round 1 is not singled out.

## Rows 12 and 11 at a General Energy (`rows11_12.py`)

**Row 12.** With flux 1/q the central characters obey P_q(E₀) = U + 1/U + V + 1/V, so the curve at E₀ is
C_{P_q(E₀)} of row 9, and Frobenius gives its L-function. The response is (P_q′(E₀)/q) R(P_q(E₀)). This follows
because the sum over bands of 1/(E₀ − E) is the logarithmic derivative of P_q(E) − Δ_c. It agrees with
diagonalisation of the q × q Harper array to 10 digits at 4 of 4 cases (q, E₀) = (2, 3), (2, 5), (3, 4), (4, 3).
At the first three the value is a rational multiple of L(C ⊗ χ₋₄, 1)/(2π): r = 1, 1/8, 1/16. At (4, 3), C₁₃
(conductor 663) has L(C ⊗ χ₋₄, 1) = 0. Round 1's factors 3 and −1 are P_q′/q.

**Row 11.** The dispersive bands of kagome obey (E₀ − 1)² = (1 + X + Y)(1 + 1/X + 1/Y), the hexagonal curve H_c at
c = (E₀ − 1)². Its j is (c − 3)³(c³ − 9c² + 3c − 3)³/((c − 9)(c − 1)³c²). Frobenius on its solutions agrees with the
curve: p − count − a_p = 5 at every prime below 100, at E₀ = 3 (conductor 30) and E₀ = 5 (conductor 210). The special
energies are c = 0 (E₀ = 1, touching, Q(ω)), c = 1 (saddles at 0 and 2) and c = 9 (E₀ = 4, and E₀ = −2 on the flat
band). Complex multiplication occurs at c = 3 (j = 0, Q(ω)), that is at E₀ = 1 ± √3 inside the band: a_p = 0 at 23 of
23 primes p ≡ 2 (mod 3). No published constant at a general energy was matched, so row 11 is partly done.

## Row 14: The Three Cubic Crystals (`row14.py`, `row14_values.py`)

**Frobenius from the characters.** With a = X + 1/X and so on, Δ is a + b + c (simple), abc (body-centred) or
ab + bc + ca (face-centred). The scalar part of a^i is C(i, i/2). Hence the scalar parts c_n of Δ^n come from the
characters, and for the body-centred crystal c_{2n} = C(2n, n)³, because scalar parts of independent axes multiply.
The trace S_p(t) = scalar part of (t − Δ)^(p−1) mod p is the number N of solutions of Δ = t in (F_p^×)³ up to a
constant: N − S_p ≡ 5 (simple), 13 + 12χ₋₄(p) (body-centred) or 17 or 25 (face-centred), at 11 of 11 primes each.
At the body-centred energy t = 10, S_p = ±a_p(40.a)², 76 of 76 primes.

**Why Q(√−6), Q(i), Q(ω).** These three fields have one explanation. The surface Δ = t is attached to a pair of
elliptic curves (E_h, E_h′), and h runs over a modular curve. For the body-centred crystal this follows from the
characters: c_{2n} = C(2n,n)³ gives Σ c_n t^(−n) = ₃F₂(½,½,½; 1,1; 64/t²). By Clausen's identity (outside ingredient)
this is ₂F₁(½,½;1;λ)², with 4λ(1 − λ) = 64/t², so the pair is the Legendre curves at λ and 1 − λ. For the simple and
face-centred crystals the map t(h) on the curve X₀(6), with j(h) = (h+6)³(h³+18h²+84h+24)³/(h(h+8)³(h+9)²), is taken
from the record of 18 December (crystals-3d, an outside guide tested there at primes below 200). The **claim**: the
special energies are the branch points of t(h), where the two curves of the pair coincide. A branch point is the fixed
point of the involution that swaps them, and the fixed points of such involutions are CM points.

| Crystal | Branch point t | h there | j(h) | Field |
|---|---|---|---|---|
| simple | 6 (edge) | ±6√2 | 2417472 ± 1707264√2 | Q(√−6) |
| simple | 2 (saddle) | −8 ± 2√−2 | 8000 | Q(√−2) |
| simple | 0 | −6, −12 | 0, 54000 | Q(ω) |
| face-centred | 12 (edge) | −12 | 54000 | Q(ω) |
| face-centred | 0 (saddle) | −6 | 0 | Q(ω) |
| body-centred | 8 (edge) | λ = ½ | 1728 | Q(i) |

**Tests on cases not used to find it.** The table names a field at each branch point. A field is confirmed when
S_p = 0 at every prime inert in it and at no split prime.

| Case | Status | Inert primes with S_p = 0 | Split primes with S_p = 0 | Newform with a_p = ε S_p mod p, p < 200 |
|---|---|---|---|---|
| simple t = 6 | found in round 1 | 40 of 40 | 0 of 36 | 24.3.h, ε = χ₈ |
| body-centred t = 8 | round 1 | 39 of 39 | 0 of 37 | 16.3.c.a |
| face-centred t = 12 | round 1 | 39 of 39 | 0 of 37 | 12.3.c.a |
| **simple t = 2, saddle** | **predicted** | 42 of 42 | 0 of 34 | **8.3.d.a**, Q(√−2) |
| **face-centred t = 0** | **predicted** | 39 of 39 | 0 of 37 | 12.3.c.a |
| **body-centred t = 64** | **predicted** (Weber: kk′ = 1/16 at τ = √−7) | 40 of 40 | 0 of 35 | **7.3.b.a**, ε = χ₋₄ |
| body-centred t = 16, 4, 1 | the record (36.a, 36.a, 49.a) | 39/39, 39/39, 40/40 | 0 | 12.3.c.a at 16 |
| simple t = 0 | the record (36.a) | 39 of 39 | 0 of 37 | 12.3.c.a, ε = χ₋₄ |
| controls: simple 7, body 10, face 16 | | | zeros at 7, 4 and 3 of 76 primes | |

That is 3 of 3 predictions. The body-centred energies other than the edge are CM points rather than branch points.
They come from Weber's singular moduli: kk′ = ½, ¼ and 1/16 at τ = i, √−3 and √−7 give t = 8, 16 and 64.

**Values.** W(t) = t⟨1/(t − Δ)⟩, the integral through I₀(2x)³ for the simple crystal and ₃F₂ for the body-centred one:

| Case | W | (Wπ/L(f, 1))² | Digits |
|---|---|---|---|
| simple t = 6 | 1.516386059151978018 | 27 | 19 |
| body-centred t = 8 | 1.393203929685676859 | 64 | 19 |
| body-centred t = 16 | 1.035120661425648981 | 64 | 17 |
| **body-centred t = 64** | 1.001966117251223671 | **256**, so W = 16 L(7.3.b.a, 1)/π | 19 |

These are Watson's constants (Guttmann, arXiv:1004.1435) and two new energies. At t = 64 the sum is
Σ C(2n,n)³/4096ⁿ, the series behind Ramanujan's 1/π series of level 7. That L-values of weight-3 CM forms equal such
moments is the subject of Rogers, Wan and Zucker (arXiv:1303.2259); whether t = 64 is in their list was not checked.
At the simple saddle, πρ(2) = 0.453954588614726 and Re G(2) = 0.320817258606575 (`quadosc`, about 9 digits). PSLQ
against L(8.3.d.a, 1)/π, √2 times it, 1 and √2 finds no relation. (πρπ/L)² = 35.9000000631 is not taken as a match.
That value is open.

**Literature.** Watson, Glasser–Zucker and Joyce reduce the three constants to squares of elliptic integrals at
singular moduli. A source that names level 6 with the Fricke point i/√6 for the simple crystal was not found in one
search; arXiv:1211.6645 describes Atkin involutions for the diamond crystal. The saddle prediction (8.3.d.a) and its
use of branch points were not found.

## Aim 2: The First-Order Derivative (`first_order.py`)

D = e₁(S₁ − 1/S₁) + e₂(S₂ − 1/S₂), where S_i is the translation by half a step (S_i² = T_i) and e₁, e₂ anticommute.
Then D² = Σ(s_i − 1/s_i)² = Δ − 2n (checked symbolically): the cross terms cancel because the vectors anticommute and
the translations commute. The derivative therefore gives the nearest-atom form, shifted, as the only scalar square of
a first-order operator whose parts are the smallest odd functions of the half-step characters. It does not derive the
truncation from the action. On a character, s_i = exp(I k_i/2) is a rotor of half the angle, z_i = s_i − 1/s_i and
w_i = s_i + 1/s_i.

| What D changes | Result |
|---|---|
| Energy | D² = E − 2n: the band edge is the zero mode of D, and Watson's W = −2n⟨D⁻²⟩ |
| Special energies | the circle z₁² + z₂² = E − 4 meets the branch points z_i² ∈ {0, −4} at E = 4, 0, −4, which are row 9's 3 of 3; in three dimensions E = ±6, ±2, which are the simple crystal's 4 of 4 |
| Extension | the characters of D live on a quadric, D² = const, as for a free particle. The genus of C_E comes entirely from the square roots w_i = √(z_i² + 4) needed to return to the translations |
| L-function | the curve of D's characters, {s, Y : s² + s⁻² + Y + 1/Y = E}, has genus 3 and three quotients: C_E, E₊ (w fixed) and E₋ (z fixed). Σ over C_E of χ(X) = −a_p(E₊) − a_p(E₋), at every prime tested for 4 of 4 energies. At E = 5, E₊ = 120.b and E₋ = 40.a. D adds these curves; the nearest-atom L-function is the part even under s → −s |

For the electron's own spinor derivative the Pauli form (σ·∇)² = ∇² leaves the bands unchanged: each is doubled, and
nothing changes without spin–orbit coupling. This is reasoning and was not computed. The body-centred and
face-centred crystals have no first-order form of this kind tested.

## What Failed

- The first Mahler prediction, at f = (X³ − X² − X − 1) + (X³ + X² − X − 1)Y. Non-cyclotomic p and q bring in other
  numbers.
- r₈ ≠ 0 at only 2 of 5 crystals with touching of order 8.
- Row 9's reading of the response through L(C ⊗ χ₋₄, 1) inside the band (E = 3), where that value is 0.
- No value at the simple saddle.
